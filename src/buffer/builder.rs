//! Buffer geometry builder (`geos::operation::buffer::BufferBuilder`) matching GEOS 3.15.1
//! (`include/geos/operation/buffer/BufferBuilder.h`,
//! `src/operation/buffer/BufferBuilder.cpp`).

use crate::algorithm::LineIntersector;
use crate::core::{
    CoordinateSequence, Dimension, GeosError, GeosResult, Location, Position, PrecisionModel,
};
use crate::geom::{Geometry, GeometryFactory, GeometryRef, LineString, RepeatedPointRemover};
use crate::noding::geomgraph::{Edge, EdgeList, GraphComponent, Label, PlanarGraph};
use crate::noding::{
    ContextData, IntersectionAdder, MCIndexNoder, NodedSegmentString, Noder, PathString,
    SegmentString,
};
use crate::overlay::{OverlayNG, OverlayOpCode, SnapOverlayOp, UnaryUnionOp};
use crate::planargraph::LineMerger;
use crate::polygonize::Polygonizer;

use crate::buffer::curve_set_builder::BufferCurveSetBuilder;
use crate::buffer::depth_locater::SubgraphDepthLocater;
use crate::buffer::node_factory::BufferNodeFactory;
use crate::buffer::offset_curve_builder::OffsetCurveBuilder;
use crate::buffer::parameters::{BufferParameters, EndCapStyle};
use crate::buffer::polygon_builder::PolygonBuilder;
use crate::buffer::subgraph::BufferSubgraph;

/// Builds the buffer geometry for a given input [`Geometry`] and [`PrecisionModel`]
/// (`geos::operation::buffer::BufferBuilder`).
///
/// Allows configuring the [`BufferParameters`], working [`PrecisionModel`], custom [`Noder`],
/// and inverted input ring orientation (used by `BufferOp::buffer_by_zero`).
pub struct BufferBuilder<'a> {
    buf_params: BufferParameters,
    working_precision_model: Option<PrecisionModel>,
    working_noder: Option<&'a mut dyn Noder>,
    edge_list: EdgeList,
    is_invert_orientation: bool,
}

impl<'a> BufferBuilder<'a> {
    /// Creates a new `BufferBuilder` with the specified `buf_params`.
    #[inline]
    pub fn new(buf_params: BufferParameters) -> Self {
        Self {
            buf_params,
            working_precision_model: None,
            working_noder: None,
            edge_list: EdgeList::new(),
            is_invert_orientation: false,
        }
    }

    /// Sets the [`PrecisionModel`] to use during curve computation and noding
    /// (`BufferBuilder::setWorkingPrecisionModel`).
    #[inline]
    pub fn set_working_precision_model(&mut self, pm: PrecisionModel) {
        self.working_precision_model = Some(pm);
    }

    /// Sets the [`Noder`] to use during noding (`BufferBuilder::setNoder`).
    #[inline]
    pub fn set_noder(&mut self, noder: &'a mut dyn Noder) {
        self.working_noder = Some(noder);
    }

    /// Sets whether the offset curve is generated using the inverted orientation of input rings
    /// (`BufferBuilder::setInvertOrientation`).
    #[inline]
    pub fn set_invert_orientation(&mut self, is_invert_orientation: bool) {
        self.is_invert_orientation = is_invert_orientation;
    }

    /// Computes the buffer of `g` at `distance` (`BufferBuilder::buffer`).
    pub fn buffer(&mut self, g: &Geometry, distance: f64) -> GeosResult<Geometry> {
        self.buffer_ref(g.as_ref(), distance)
    }

    /// Computes the buffer of borrowed geometry reference `g` at `distance`.
    pub fn buffer_ref(&mut self, g: GeometryRef<'_>, distance: f64) -> GeosResult<Geometry> {
        let geom_fact = g.factory();

        // Single-sided buffer only works on single geometries, so buffer each element
        // individually and union the results.
        if self.buf_params.is_single_sided() && g.num_geometries() > 1 {
            let mut sub_buffers = Vec::with_capacity(g.num_geometries());
            for i in 0..g.num_geometries() {
                if let Some(subgeom) = g.geometry_n(i) {
                    let mut subbuilder = BufferBuilder::new(self.buf_params);
                    let subbuf = subbuilder.buffer_ref(subgeom, distance)?;
                    sub_buffers.push(subbuf);
                }
            }
            return UnaryUnionOp::union_geometries_with_factory(sub_buffers.iter(), geom_fact);
        }

        let precision_model = self
            .working_precision_model
            .unwrap_or_else(|| *g.precision_model());

        self.edge_list.clear();

        {
            let mut curve_set_builder =
                BufferCurveSetBuilder::new(g, distance, precision_model, self.buf_params);
            curve_set_builder.set_invert_orientation(self.is_invert_orientation);

            let buffer_seg_str_list = curve_set_builder.into_curves()?;

            // Short-circuit test
            if buffer_seg_str_list.is_empty() {
                return Ok(Self::create_empty_result_geometry(&geom_fact));
            }

            self.compute_noded_edges(buffer_seg_str_list, precision_model)?;
        }

        let mut graph = PlanarGraph::with_factory(BufferNodeFactory::instance());
        let edges = std::mem::take(&mut self.edge_list).into_edges();
        graph.add_edges(edges)?;

        let subgraph_list = Self::create_subgraphs(&mut graph)?;

        let mut poly_builder = PolygonBuilder::new(geom_fact);
        Self::build_subgraphs(&subgraph_list, &mut graph, &mut poly_builder)?;
        let mut result_poly_list = poly_builder.get_polygons()?;

        if result_poly_list.is_empty() {
            return Ok(Self::create_empty_result_geometry(&geom_fact));
        }

        // Heuristic to remove artifacts caused by topology robustness problems
        // or buffer curve generation anomalies.
        // For distance > 0, single-element inputs must create single-element buffers.
        if distance > 0.0 && g.num_geometries() == 1 && result_poly_list.len() > 1 {
            Self::keep_largest_area(&mut result_poly_list);
        }

        let result_geom = geom_fact.build_geometry(result_poly_list)?;

        // Cleanup single-sided buffer artifacts, if needed.
        if self.buf_params.is_single_sided() {
            let input_line_geom = if g.dimension() == Dimension::A {
                g.boundary()?
            } else {
                g.to_owned_geometry()
            };
            let buffer_boundary = result_geom.boundary()?;

            let noded_linework =
                OverlayNG::overlay(&input_line_geom, &buffer_boundary, OverlayOpCode::Union)?;

            let mut plgnzr = Polygonizer::new();
            plgnzr.add(&noded_linework)?;
            let polys = plgnzr.get_polygons()?;

            if polys.len() > 1 {
                let mut biggest_idx: Option<usize> = None;
                let mut max_area = 0.0_f64;
                for (i, poly) in polys.iter().enumerate() {
                    let area = poly.area();
                    if area > max_area {
                        max_area = area;
                        biggest_idx = Some(i);
                    }
                }
                if let Some(idx) = biggest_idx {
                    let mut polys = polys;
                    return Ok(Geometry::Polygon(polys.swap_remove(idx)));
                }
            }
        }

        Ok(result_geom)
    }

    /// Generates an offset curve for a linear geometry (`BufferBuilder::bufferLineSingleSided`).
    ///
    /// Note: This is a GEOS extension (not in JTS). `BufferParameters::is_single_sided`
    /// is ignored by this routine and end cap style is forced to flat.
    pub fn buffer_line_single_sided(
        &mut self,
        g: &Geometry,
        distance: f64,
        left_side: bool,
    ) -> GeosResult<Geometry> {
        self.buffer_line_single_sided_ref(g.as_ref(), distance, left_side)
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::buffer_line_single_sided`].
    pub fn buffer_line_single_sided_ref(
        &mut self,
        g: GeometryRef<'_>,
        distance: f64,
        left_side: bool,
    ) -> GeosResult<Geometry> {
        // Input requirement: Must be a LineString (or LinearRing, which subclasses LineString in GEOS).
        let line: &LineString = match g {
            GeometryRef::LineString(l) => l,
            GeometryRef::LinearRing(lr) => lr.as_line_string(),
            _ => {
                return Err(GeosError::illegal_argument(
                    "BufferBuilder::bufferLineSingleSided only accept linestrings",
                ));
            }
        };

        // Nothing to do for a distance of zero.
        if distance == 0.0 {
            return Ok(g.to_owned_geometry());
        }

        let geom_fact = line.factory();
        let precision_model = self
            .working_precision_model
            .unwrap_or_else(|| *line.precision_model());

        if line.is_empty() {
            return Ok(geom_fact.create_empty_line_string(false, false).into());
        }

        // First, generate the two-sided buffer using a flat (butt) cap.
        let mut mod_params = self.buf_params;
        mod_params.set_end_cap_style(EndCapStyle::CapFlat);
        mod_params.set_single_sided(false);

        let mut tmp_bb = BufferBuilder::new(mod_params);
        let buf = tmp_bb.buffer_ref(GeometryRef::LineString(line), distance)?;
        let buf_line_string = buf.boundary()?;

        // Get the raw (unnoded) single-sided offset curve.
        let mut curve_builder = OffsetCurveBuilder::new(precision_model, mod_params);
        let mut line_list = Vec::new();
        let coords = line.coordinates_ro();
        curve_builder.get_single_sided_line_curve(
            coords,
            distance,
            &mut line_list,
            left_side,
            !left_side,
        )?;

        // Create SegmentStrings from these coordinates.
        let curve_list: Vec<NodedSegmentString> = line_list
            .into_iter()
            .map(|seq| {
                let has_z = seq.has_z();
                let has_m = seq.has_m();
                NodedSegmentString::from_sequence(seq, has_z, has_m, ContextData::None)
            })
            .collect();

        // Node these SegmentStrings.
        let noded_edges = self.run_noder(curve_list, precision_model)?;

        let mut single_sided_noded_edges = Vec::with_capacity(noded_edges.len());
        for ss in noded_edges {
            let ls = geom_fact.create_line_string((**ss.coordinates()).clone())?;
            single_sided_noded_edges.push(ls);
        }

        let single_sided: Geometry = geom_fact
            .create_multi_line_string(single_sided_noded_edges)
            .into();

        // Intersect using SnapOverlayOp to obtain segments lying on both the flat-cap buffer
        // boundary and the single-sided offset curve.
        let intersected_lines = SnapOverlayOp::overlay_op(
            &single_sided,
            &buf_line_string,
            OverlayOpCode::Intersection,
        )?;

        // Merge result lines together.
        let mut line_merge = LineMerger::new();
        line_merge.add(&intersected_lines);
        let mut merged_lines = line_merge.get_merged_line_strings()?;

        let start_point = coords.get_xy(0);
        let end_point = coords.get_xy(coords.len() - 1);
        let line_length = line.length();
        let pt_dist_allowance = (distance - line_length * 0.1).max(distance * 0.98);
        let seg_length_allowance = 1.02 * distance;

        let mut merged_lines_geom: Vec<LineString> = Vec::new();
        while let Some(merged_line) = merged_lines.pop() {
            let m_coords = merged_line.coordinates_ro();
            if m_coords.is_empty() {
                continue;
            }

            let mut front = 0usize;
            let mut back = m_coords.len() - 1;
            let mut sz = back - front + 1;

            // Clean up the front of the list.
            while sz > 1 && m_coords.get_xy(front).distance(&start_point) < pt_dist_allowance {
                let seg_len = m_coords.get_xy(front).distance(&m_coords.get_xy(front + 1));
                if seg_len > seg_length_allowance {
                    break;
                }
                front += 1;
                sz -= 1;
            }
            while sz > 1 && m_coords.get_xy(front).distance(&end_point) < pt_dist_allowance {
                let seg_len = m_coords.get_xy(front).distance(&m_coords.get_xy(front + 1));
                if seg_len > seg_length_allowance {
                    break;
                }
                front += 1;
                sz -= 1;
            }

            // Clean up the back of the list.
            while sz > 1 && m_coords.get_xy(back).distance(&start_point) < pt_dist_allowance {
                let seg_len = m_coords.get_xy(back).distance(&m_coords.get_xy(back - 1));
                if seg_len > seg_length_allowance {
                    break;
                }
                back -= 1;
                sz -= 1;
            }
            while sz > 1 && m_coords.get_xy(back).distance(&end_point) < pt_dist_allowance {
                let seg_len = m_coords.get_xy(back).distance(&m_coords.get_xy(back - 1));
                if seg_len > seg_length_allowance {
                    break;
                }
                back -= 1;
                sz -= 1;
            }

            if sz > 1 {
                if sz < m_coords.len() {
                    let mut new_seq = CoordinateSequence::with_zm_capacity(
                        sz,
                        m_coords.has_z(),
                        m_coords.has_m(),
                    );
                    for i in 0..sz {
                        new_seq.push(m_coords.get_xyzm(i + front));
                    }
                    merged_lines_geom.push(geom_fact.create_line_string(new_seq)?);
                } else {
                    merged_lines_geom.push(merged_line);
                }
            }
        }

        if merged_lines_geom.len() > 1 {
            Ok(geom_fact.create_multi_line_string(merged_lines_geom).into())
        } else if merged_lines_geom.len() == 1 {
            Ok(merged_lines_geom.pop().expect("len == 1").into())
        } else {
            Ok(geom_fact.create_empty_line_string(false, false).into())
        }
    }

    /// Computes the change in depth as an edge is crossed from R to L
    /// (`BufferBuilder::depthDelta`).
    #[inline]
    fn depth_delta(label: &Label) -> i32 {
        let l_loc = label.get_location(0, Position::Left);
        let r_loc = label.get_location(0, Position::Right);
        if l_loc == Location::Interior && r_loc == Location::Exterior {
            1
        } else if l_loc == Location::Exterior && r_loc == Location::Interior {
            -1
        } else {
            0
        }
    }

    fn run_noder(
        &mut self,
        seg_strings: Vec<NodedSegmentString>,
        precision_model: PrecisionModel,
    ) -> GeosResult<Vec<NodedSegmentString>> {
        if let Some(noder) = self.working_noder.as_deref_mut() {
            noder.compute_nodes(seg_strings)?;
            noder.get_noded_substrings()
        } else {
            let li = LineIntersector::with_precision_model(precision_model);
            let ia = IntersectionAdder::new(li);
            let mut noder = MCIndexNoder::with_intersector(ia);
            noder.compute_nodes(seg_strings)?;
            Ok(noder.get_noded_substrings())
        }
    }

    fn compute_noded_edges(
        &mut self,
        buffer_seg_str_list: Vec<NodedSegmentString>,
        precision_model: PrecisionModel,
    ) -> GeosResult<()> {
        let noded_seg_strings = self.run_noder(buffer_seg_str_list, precision_model)?;

        for seg_str in noded_seg_strings {
            let old_label = seg_str
                .data()
                .downcast_ref::<Label>()
                .copied()
                .ok_or_else(|| {
                    GeosError::illegal_state("Buffer segment string missing Label context data")
                })?;

            let cs = RepeatedPointRemover::remove_repeated_points_seq(seg_str.coordinates(), 0.0);
            if cs.len() < 2 {
                // Don't insert collapsed edges.
                continue;
            }

            let edge = Edge::from_sequence(cs, old_label);
            self.insert_unique_edge(edge);
        }

        Ok(())
    }

    fn insert_unique_edge(&mut self, mut e: Edge) {
        if let Some(existing_id) = self.edge_list.find_equal_edge(&e) {
            let existing_edge = self
                .edge_list
                .get_mut(existing_id)
                .expect("EdgeId returned by find_equal_edge is valid");
            let mut label_to_merge = *e.label();

            // Check if new edge is in reverse direction to existing edge;
            // if so, flip the label before merging it.
            if !existing_edge.is_pointwise_equal(&e) {
                label_to_merge.flip();
            }

            existing_edge.label_mut().merge(&label_to_merge);

            let merge_delta = Self::depth_delta(&label_to_merge);
            let existing_delta = existing_edge.depth_delta();
            existing_edge.set_depth_delta(existing_delta + merge_delta);
        } else {
            let delta = Self::depth_delta(e.label());
            e.set_depth_delta(delta);
            self.edge_list.add(e);
        }
    }

    fn create_subgraphs(graph: &mut PlanarGraph) -> GeosResult<Vec<BufferSubgraph>> {
        let mut subgraph_list = Vec::new();
        let nodes = graph.get_nodes();
        for node_id in nodes {
            let visited = graph
                .node_map()
                .get(node_id)
                .is_some_and(GraphComponent::is_visited);
            if !visited {
                let mut subgraph = BufferSubgraph::new();
                subgraph.create(node_id, graph)?;
                subgraph_list.push(subgraph);
            }
        }

        // Sort subgraphs in descending order of rightmost X coordinate so shells are
        // guaranteed to be built before any holes they contain.
        subgraph_list.sort_by(BufferSubgraph::cmp_descending);
        Ok(subgraph_list)
    }

    fn build_subgraphs(
        subgraph_list: &[BufferSubgraph],
        graph: &mut PlanarGraph,
        poly_builder: &mut PolygonBuilder,
    ) -> GeosResult<()> {
        for i in 0..subgraph_list.len() {
            let subgraph = &subgraph_list[i];
            let p = subgraph.rightmost_coordinate().ok_or_else(|| {
                GeosError::topology("BufferSubgraph missing rightmost coordinate")
            })?;

            let locater = SubgraphDepthLocater::new(&subgraph_list[..i]);
            let outside_depth = locater.get_depth(&p, graph);

            subgraph.compute_depth(outside_depth, graph)?;
            subgraph.find_result_edges(graph);

            poly_builder.add(subgraph.directed_edges(), subgraph.nodes(), graph)?;
        }
        Ok(())
    }

    fn keep_largest_area(poly_list: &mut Vec<Geometry>) {
        if poly_list.len() <= 1 {
            return;
        }
        let mut max_area_geom = 0usize;
        let mut max_area = poly_list[0].area();
        for (i, poly) in poly_list.iter().enumerate().skip(1) {
            let area = poly.area();
            if area > max_area {
                max_area = area;
                max_area_geom = i;
            }
        }
        if max_area_geom > 0 {
            poly_list.swap(0, max_area_geom);
        }
        poly_list.truncate(1);
    }

    #[inline]
    fn create_empty_result_geometry(geom_fact: &GeometryFactory) -> Geometry {
        Geometry::Polygon(geom_fact.create_empty_polygon(false, false))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;
    use crate::geom::GeometryTypeId;

    #[test]
    fn buffer_builder_point_line_polygon_and_single_sided() {
        let gf = GeometryFactory::new();

        // Point buffer approximates circle area pi * r^2
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        let mut bb = BufferBuilder::new(BufferParameters::new());
        let circle = bb.buffer(&pt, 10.0).unwrap();
        assert_eq!(circle.geometry_type_id(), GeometryTypeId::Polygon);
        let expected_area = std::f64::consts::PI * 100.0;
        assert!((circle.area() - expected_area).abs() < 4.0);

        // Flat-cap horizontal line of length 10 buffered by 2 => exact 10x4 = 40 rectangle
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap()
            .into();
        let mut flat_params = BufferParameters::new();
        flat_params.set_end_cap_style(EndCapStyle::CapFlat);
        let mut bb_flat = BufferBuilder::new(flat_params);
        let rect = bb_flat.buffer(&line, 2.0).unwrap();
        assert!((rect.area() - 40.0).abs() < 1e-9);

        // Square-cap horizontal line of length 10 buffered by 2 => 14x4 = 56
        let mut sq_params = BufferParameters::new();
        sq_params.set_end_cap_style(EndCapStyle::CapSquare);
        let mut bb_sq = BufferBuilder::new(sq_params);
        let sq_rect = bb_sq.buffer(&line, 2.0).unwrap();
        assert!((sq_rect.area() - 56.0).abs() < 1e-9);

        // Single-sided buffer on left (+2) => area 10x2 = 20, y in [0, 2]
        let mut ss_params = BufferParameters::new();
        ss_params.set_single_sided(true);
        let mut bb_ss = BufferBuilder::new(ss_params);
        let left_buf = bb_ss.buffer(&line, 2.0).unwrap();
        assert!((left_buf.area() - 20.0).abs() < 1e-9);
        assert!(left_buf.envelope_internal().min_y() >= -1e-9);
        assert!((left_buf.envelope_internal().max_y() - 2.0).abs() < 1e-9);

        // buffer_line_single_sided (GEOS extension) on line returns offset LineString at y = +2 or -2
        let mut bb_line_ss = BufferBuilder::new(BufferParameters::new());
        let left_curve = bb_line_ss
            .buffer_line_single_sided(&line, 2.0, true)
            .unwrap();
        assert_eq!(left_curve.geometry_type_id(), GeometryTypeId::LineString);
        assert!((left_curve.length() - 10.0).abs() < 1e-6);
        assert!((left_curve.envelope_internal().min_y() - 2.0).abs() < 1e-6);

        let right_curve = bb_line_ss
            .buffer_line_single_sided(&line, 2.0, false)
            .unwrap();
        assert_eq!(right_curve.geometry_type_id(), GeometryTypeId::LineString);
        assert!((right_curve.length() - 10.0).abs() < 1e-6);
        assert!((right_curve.envelope_internal().min_y() - (-2.0)).abs() < 1e-6);

        // Non-linestring rejected by buffer_line_single_sided
        assert!(bb_line_ss.buffer_line_single_sided(&pt, 2.0, true).is_err());
    }
}
