//! OverlayNG result line extraction and merging
//! (`include/geos/operation/overlayng/LineBuilder.h`,
//! `src/operation/overlayng/LineBuilder.cpp`).

use crate::core::{CoordinateSequence, GeosResult, Location};
use crate::geom::{Curve, CurveBuilder, GeometryFactory};

use super::engine::OverlayNG;
use super::graph::{OverlayEdgeId, OverlayGraph};
use super::input::InputGeometry;
use super::label::{OverlayLabel, OverlayOpCode};

/// Extracts and merges linear/curved result components from a labelled
/// [`OverlayGraph`] (`geos::operation::overlayng::LineBuilder`).
///
/// Output linework is fully noded and merged into maximal node-to-node curves
/// (or closed rings when all vertices along a component have line degree 2).
pub struct LineBuilder<'a> {
    graph: &'a mut OverlayGraph,
    op_code: OverlayOpCode,
    geometry_factory: GeometryFactory,
    has_result_area: bool,
    input_area_index: i8,
    lines: Vec<Curve>,
    is_allow_mixed_result: bool,
    is_allow_collapse_lines: bool,
}

impl<'a> LineBuilder<'a> {
    /// Creates a `LineBuilder` for `graph` and `op_code`.
    #[inline]
    pub fn new(
        input_geom: &InputGeometry<'_>,
        graph: &'a mut OverlayGraph,
        has_result_area: bool,
        op_code: OverlayOpCode,
        geom_fact: &GeometryFactory,
    ) -> Self {
        Self {
            graph,
            op_code,
            geometry_factory: *geom_fact,
            has_result_area,
            input_area_index: input_geom.get_area_index() as i8,
            lines: Vec::new(),
            is_allow_mixed_result: !OverlayNG::STRICT_MODE_DEFAULT,
            is_allow_collapse_lines: !OverlayNG::STRICT_MODE_DEFAULT,
        }
    }

    /// Configures strict result mode (`LineBuilder::setStrictMode`).
    #[inline]
    pub fn set_strict_mode(&mut self, is_strict_result_mode: bool) {
        self.is_allow_collapse_lines = !is_strict_result_mode;
        self.is_allow_mixed_result = !is_strict_result_mode;
    }

    /// Marks result line edges and builds merged result [`Curve`]s
    /// (`LineBuilder::getLines`).
    pub fn get_lines(&mut self) -> GeosResult<Vec<Curve>> {
        self.mark_result_lines();
        self.add_result_lines_merged()?;
        Ok(std::mem::take(&mut self.lines))
    }

    fn mark_result_lines(&mut self) {
        let num_edges = self.graph.num_edges();
        for idx in 0..num_edges {
            let edge_id = OverlayEdgeId(idx);
            if self.graph.is_in_result_either(edge_id) {
                continue;
            }
            if self.is_result_line(self.graph.edge_label(edge_id)) {
                self.graph.mark_in_result_line(edge_id);
            }
        }
    }

    fn is_result_line(&self, lbl: &OverlayLabel) -> bool {
        // Short-circuit: boundary of a single geometry is only included if part of a result area
        if lbl.is_boundary_singleton() {
            return false;
        }

        // Omit collapsed boundary edges when collapse lines are disallowed
        if !self.is_allow_collapse_lines && lbl.is_boundary_collapse() {
            return false;
        }

        // Omit collapsed edges interior to their parent area (e.g. narrow gores / hole spikes)
        if lbl.is_interior_collapse() {
            return false;
        }

        // For ops other than Intersection, omit line edges interior to the other area
        if self.op_code != OverlayOpCode::Intersection {
            if lbl.is_collapse_and_not_part_interior() {
                return false;
            }
            if self.has_result_area
                && self.input_area_index >= 0
                && lbl.is_line_in_area(self.input_area_index as u8)
            {
                return false;
            }
        }

        // Include touching area boundaries in non-strict Intersection mode
        if self.is_allow_mixed_result
            && self.op_code == OverlayOpCode::Intersection
            && lbl.is_boundary_touch()
        {
            return true;
        }

        let a_loc = Self::effective_location(lbl, 0);
        let b_loc = Self::effective_location(lbl, 1);
        self.op_code.is_result_of_op(a_loc, b_loc)
    }

    #[inline]
    fn effective_location(lbl: &OverlayLabel, geom_index: u8) -> Location {
        if lbl.is_collapse(geom_index) || lbl.is_line(geom_index) {
            Location::Interior
        } else {
            lbl.get_line_location(geom_index)
        }
    }

    fn add_result_lines_merged(&mut self) -> GeosResult<()> {
        self.add_result_lines_for_nodes()?;
        self.add_result_lines_rings()?;
        Ok(())
    }

    /// Unmerged line builder retained for parity with `LineBuilder::addResultLines`.
    #[allow(dead_code)]
    fn add_result_lines(&mut self) -> GeosResult<()> {
        let num_edges = self.graph.num_edges();
        for idx in 0..num_edges {
            let edge_id = OverlayEdgeId(idx);
            let edge = self.graph.edge(edge_id);
            if !edge.is_in_result_line() || edge.is_visited() {
                continue;
            }
            let curve = self.to_line(edge_id)?;
            self.lines.push(curve);
            self.graph.mark_visited_both(edge_id);
        }
        Ok(())
    }

    #[allow(dead_code)]
    fn to_line(&self, edge_id: OverlayEdgeId) -> GeosResult<Curve> {
        let edge = self.graph.edge(edge_id);
        let edge_pts = edge.coordinates_ro();

        let mut pts = CoordinateSequence::with_zm_capacity(
            edge_pts.len(),
            edge_pts.has_z(),
            edge_pts.has_m(),
        );
        pts.push_unique(*edge.orig(), false);
        edge.add_coordinates(&mut pts);

        debug_assert_eq!(pts.len(), edge_pts.len());

        if edge.is_curved() {
            Ok(Curve::CircularString(
                self.geometry_factory.create_circular_string(pts)?,
            ))
        } else {
            Ok(Curve::LineString(
                self.geometry_factory.create_line_string(pts)?,
            ))
        }
    }

    fn add_result_lines_for_nodes(&mut self) -> GeosResult<()> {
        let num_edges = self.graph.num_edges();
        for idx in 0..num_edges {
            let edge_id = OverlayEdgeId(idx);
            let edge = self.graph.edge(edge_id);
            if !edge.is_in_result_line() || edge.is_visited() {
                continue;
            }
            if Self::degree_of_lines(self.graph, edge_id) != 2 {
                let line = self.build_line(edge_id)?;
                self.lines.push(line);
            }
        }
        Ok(())
    }

    fn add_result_lines_rings(&mut self) -> GeosResult<()> {
        let num_edges = self.graph.num_edges();
        for idx in 0..num_edges {
            let edge_id = OverlayEdgeId(idx);
            let edge = self.graph.edge(edge_id);
            if !edge.is_in_result_line() || edge.is_visited() {
                continue;
            }
            let line = self.build_line(edge_id)?;
            self.lines.push(line);
        }
        Ok(())
    }

    fn build_line(&mut self, node: OverlayEdgeId) -> GeosResult<Curve> {
        let first_edge = self.graph.edge(node);
        let construct_z = first_edge.coordinates_ro().has_z();
        let construct_m = first_edge.coordinates_ro().has_m();
        let is_node_forward = first_edge.is_forward();

        let mut cb = CurveBuilder::new(self.geometry_factory, construct_z, construct_m);
        cb.set_output_linear_ring(false);

        let mut curr = Some(node);
        while let Some(e) = curr {
            self.graph.mark_visited_both(e);
            let is_curved = self.graph.edge(e).is_curved();
            let pts = cb.get_seq(is_curved);
            self.graph.edge(e).add_coordinates(pts);

            let sym = self.graph.sym(e);
            if Self::degree_of_lines(self.graph, sym) != 2 {
                break;
            }
            curr = Self::next_line_edge_unvisited(self.graph, sym);
        }

        let geom = cb.get_geometry()?;
        if !is_node_forward {
            return Ok(geom.reverse());
        }
        Ok(geom)
    }

    fn next_line_edge_unvisited(
        graph: &OverlayGraph,
        node: OverlayEdgeId,
    ) -> Option<OverlayEdgeId> {
        let mut e = node;
        loop {
            e = graph.o_next(e);
            let oe = graph.edge(e);
            if !oe.is_visited() && oe.is_in_result_line() {
                return Some(e);
            }
            if e == node {
                break;
            }
        }
        None
    }

    fn degree_of_lines(graph: &OverlayGraph, node: OverlayEdgeId) -> usize {
        let mut degree = 0usize;
        let mut e = node;
        loop {
            if graph.edge(e).is_in_result_line() {
                degree += 1;
            }
            e = graph.o_next(e);
            if e == node {
                break;
            }
        }
        degree
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;
    use crate::geom::Geometry;
    use crate::overlay::overlayng::edge::EdgeNodingBuilder;
    use crate::overlay::overlayng::graph::OverlayLabeller;

    #[test]
    fn line_builder_merges_line_crossing_polygon_intersection_and_difference() {
        let gf = GeometryFactory::new();
        let poly: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-5.0, 5.0),
                CoordinateXY::new(15.0, 5.0),
            ]))
            .unwrap()
            .into();

        let mut nb = EdgeNodingBuilder::new(None, None);
        let edges = nb.build(&line, Some(&poly)).unwrap();
        let mut graph = OverlayGraph::with_capacity(edges.len());
        for e in edges {
            graph.add_edge(e).unwrap();
        }
        let ig = InputGeometry::new(&line, Some(&poly));

        // Intersection: single segment (0,5)-(10,5) of length 10
        let mut g_int = graph.clone();
        {
            let mut lab = OverlayLabeller::new(&mut g_int, &ig);
            lab.compute_labelling().unwrap();
            lab.mark_result_area_edges(OverlayOpCode::Intersection);
            lab.unmark_duplicate_edges_from_result_area();
        }
        let mut lb_int = LineBuilder::new(&ig, &mut g_int, false, OverlayOpCode::Intersection, &gf);
        let int_lines = lb_int.get_lines().unwrap();
        assert_eq!(int_lines.len(), 1);
        assert!((int_lines[0].length() - 10.0).abs() < 1e-12);

        // Difference (line - poly): two segments (-5,5)-(0,5) and (10,5)-(15,5)
        let mut g_diff = graph;
        {
            let mut lab = OverlayLabeller::new(&mut g_diff, &ig);
            lab.compute_labelling().unwrap();
            lab.mark_result_area_edges(OverlayOpCode::Difference);
            lab.unmark_duplicate_edges_from_result_area();
        }
        let mut lb_diff = LineBuilder::new(&ig, &mut g_diff, false, OverlayOpCode::Difference, &gf);
        let diff_lines = lb_diff.get_lines().unwrap();
        assert_eq!(diff_lines.len(), 2);
        let total_len: f64 = diff_lines.iter().map(Curve::length).sum();
        assert!((total_len - 10.0).abs() < 1e-12);
    }
}
