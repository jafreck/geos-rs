//! Geometry-level noder (`geos::noding::GeometryNoder`) matching GEOS 3.15.1
//! (`include/geos/noding/GeometryNoder.h`, `src/noding/GeometryNoder.cpp`).

use std::collections::BTreeSet;
use std::sync::Arc;

use crate::algorithm::CircularArcIntersector;
use crate::core::fxhash::{fx_hash_map, fx_hash_set, FxHashMap};
use crate::core::{Assert, CoordKey2D, GeosError, GeosResult};
use crate::geom::{
    CompoundCurve, Curve, FnGeometryComponentFilter, Geometry, GeometryFactory, GeometryRef,
    GeometryTypeId, SimpleCurve,
};

use crate::noding::arc_noder::{ArcIntersectionAdder, ArcNoder, NodablePathItem};
use crate::noding::arc_string::{ArcString, DirectionIndependentArcString, NodableArcString};
use crate::noding::noders::{IteratedNoder, Noder, SimpleNoder};
use crate::noding::segment_string::{
    ContextData, NodedSegmentString, OrientedCoordinateArray, PathString, SegmentString,
};

/// Nodes all linear and curved components of one or two [`Geometry`] objects into a
/// non-overlapping noded network (`geos::noding::GeometryNoder`).
///
/// - For purely linear inputs, uses [`IteratedNoder`] with `geom1`'s [`crate::core::PrecisionModel`].
/// - For curved inputs (`CircularString`, `CompoundCurve`, `CurvePolygon`, `MultiCurve`,
///   `MultiSurface`), uses [`SimpleNoder`] with [`ArcIntersectionAdder`] and
///   [`CircularArcIntersector`].
/// - Supports filtering to edges originating from the first geometry
///   ([`Self::set_only_first_geom_edges`]) and reconstructing unbroken [`CompoundCurve`]s
///   ([`Self::set_preserve_compound_curves`]).
#[derive(Debug)]
pub struct GeometryNoder<'a> {
    arg_geom1: &'a Geometry,
    arg_geom2: Option<&'a Geometry>,
    arg_geom_has_curves: bool,
    arg_geom_has_compound_curves: bool,
    only_first_geom_edges: bool,
    preserve_compound_curves: bool,
}

impl<'a> GeometryNoder<'a> {
    /// Convenience method noding a single [`Geometry`].
    pub fn node(geom: &'a Geometry) -> GeosResult<Geometry> {
        let mut noder = Self::new(geom);
        noder.get_noded()
    }

    /// Convenience method noding two [`Geometry`] objects together.
    pub fn node_pair(geom1: &'a Geometry, geom2: &'a Geometry) -> GeosResult<Geometry> {
        let mut noder = Self::with_second(geom1, geom2);
        noder.get_noded()
    }

    /// Creates a `GeometryNoder` for a single geometry.
    #[inline]
    pub fn new(geom: &'a Geometry) -> Self {
        Self {
            arg_geom1: geom,
            arg_geom2: None,
            arg_geom_has_curves: geom.has_curved_components(),
            arg_geom_has_compound_curves: false,
            only_first_geom_edges: false,
            preserve_compound_curves: false,
        }
    }

    /// Creates a `GeometryNoder` for two geometries.
    #[inline]
    pub fn with_second(geom1: &'a Geometry, geom2: &'a Geometry) -> Self {
        Self {
            arg_geom1: geom1,
            arg_geom2: Some(geom2),
            arg_geom_has_curves: geom1.has_curved_components() || geom2.has_curved_components(),
            arg_geom_has_compound_curves: false,
            only_first_geom_edges: false,
            preserve_compound_curves: false,
        }
    }

    /// Configures whether the output includes only edges originating from the first geometry.
    #[inline]
    pub fn set_only_first_geom_edges(&mut self, only_first: bool) {
        self.only_first_geom_edges = only_first;
    }

    /// Configures whether unsplit [`CompoundCurve`] sections from the first geometry are
    /// reconstructed in the output (requires [`Self::set_only_first_geom_edges`] to be `true`).
    #[inline]
    pub fn set_preserve_compound_curves(&mut self, preserve: bool) {
        self.preserve_compound_curves = preserve;
    }

    #[inline]
    fn is_in_result(&self, ps: &NodablePathItem) -> bool {
        !self.only_first_geom_edges || !ps.data().is_none()
    }

    /// Executes noding and builds the resulting [`Geometry`].
    pub fn get_noded(&mut self) -> GeosResult<Geometry> {
        if self.arg_geom1.is_empty() && self.arg_geom2.map_or(true, Geometry::is_empty) {
            return Ok(self.arg_geom1.clone());
        }

        let mut line_list: Vec<NodablePathItem> = Vec::new();
        let mut next_component_id: usize = 0;

        self.extract_path_strings(self.arg_geom1, true, &mut next_component_id, &mut line_list);

        if let Some(g2) = self.arg_geom2 {
            let mut dummy_id = 0usize;
            self.extract_path_strings(g2, false, &mut dummy_id, &mut line_list);
        }

        let pm = *self.arg_geom1.precision_model();
        let noded_edges = if self.arg_geom_has_curves {
            let cai = CircularArcIntersector::with_precision_model(pm);
            let aia = ArcIntersectionAdder::new(cai);
            let mut noder = SimpleNoder::with_intersector(aia);
            ArcNoder::compute_path_nodes(&mut noder, line_list)?;
            ArcNoder::get_noded_paths(&mut noder)?
        } else {
            let mut noder = IteratedNoder::with_precision_model(pm);
            noder.compute_path_nodes(line_list)?;
            noder.get_noded_paths()?
        };

        self.to_geometry(noded_edges)
    }

    fn extract_path_strings(
        &mut self,
        geom: &Geometry,
        tag_components: bool,
        next_id: &mut usize,
        to: &mut Vec<NodablePathItem>,
    ) {
        let construct_z = geom.has_z();
        let construct_m = geom.has_m();
        let mut found_compound = false;

        let extract_leaf = |g: GeometryRef<'_>| {
            extract_path_from_ref(
                g,
                construct_z,
                construct_m,
                tag_components,
                next_id,
                &mut found_compound,
                to,
            );
        };

        let mut filter = FnGeometryComponentFilter::new(extract_leaf);
        geom.apply_component_filter_ro(&mut filter);
        self.arg_geom_has_compound_curves |= found_compound;
    }

    fn to_geometry(&self, noded_edges: Vec<NodablePathItem>) -> GeosResult<Geometry> {
        let factory = self.arg_geom1.factory();

        let mut ocas: BTreeSet<OrientedCoordinateArray> = BTreeSet::new();
        #[allow(clippy::mutable_key_type)]
        let mut arc_strings = fx_hash_set::<DirectionIndependentArcString<ArcString>>();

        let mut kept_indices: Vec<usize> = Vec::with_capacity(noded_edges.len());

        for (idx, path) in noded_edges.iter().enumerate() {
            if !self.is_in_result(path) {
                continue;
            }

            match path {
                NodablePathItem::Arc(nas) => {
                    let key = DirectionIndependentArcString::new(nas.as_arc_string().clone());
                    if arc_strings.insert(key) {
                        kept_indices.push(idx);
                    }
                }
                NodablePathItem::Segment(nss) => {
                    let oca = OrientedCoordinateArray::new(Arc::clone(nss.coordinates()));
                    if ocas.insert(oca) {
                        kept_indices.push(idx);
                    }
                }
            }
        }

        if self.preserve_compound_curves && self.arg_geom_has_compound_curves {
            Assert::is_true(self.only_first_geom_edges)?;

            let mut rebuilder = CurveRebuilder::new(self.arg_geom1, &noded_edges);
            for &idx in &kept_indices {
                rebuilder.add(idx);
            }

            // Any edge beginning at a start/end point of a geom2 edge is not eligible for merging
            for path in &noded_edges {
                if !self.is_in_result(path) {
                    rebuilder.disable_nodes(path);
                }
            }

            return rebuilder.get_geometry();
        }

        let mut result_arcs = false;
        let mut curves: Vec<Curve> = Vec::with_capacity(kept_indices.len());

        for &idx in &kept_indices {
            match &noded_edges[idx] {
                NodablePathItem::Segment(nss) => {
                    let ls = factory.create_line_string_shared(Arc::clone(nss.coordinates()))?;
                    curves.push(Curve::LineString(ls));
                }
                NodablePathItem::Arc(nas) => {
                    result_arcs = true;
                    let coords = nas.path_coordinates().ok_or_else(|| {
                        GeosError::illegal_state("NodableArcString missing coordinates")
                    })?;
                    let cs = factory.create_circular_string_shared(Arc::clone(coords))?;
                    curves.push(Curve::CircularString(cs));
                }
            }
        }

        if result_arcs {
            Ok(Geometry::MultiCurve(factory.create_multi_curve(curves)))
        } else {
            let lines = curves
                .into_iter()
                .map(|c| match c {
                    Curve::LineString(ls) => ls,
                    _ => unreachable!("result_arcs is false"),
                })
                .collect();
            Ok(Geometry::MultiLineString(
                factory.create_multi_line_string(lines),
            ))
        }
    }
}

fn extract_path_from_ref(
    g: GeometryRef<'_>,
    construct_z: bool,
    construct_m: bool,
    tag_components: bool,
    next_id: &mut usize,
    found_compound: &mut bool,
    to: &mut Vec<NodablePathItem>,
) {
    if g.is_empty() {
        return;
    }

    let make_context = |next_id: &mut usize| -> ContextData {
        if tag_components {
            let id = *next_id;
            *next_id += 1;
            ContextData::index(id)
        } else {
            ContextData::None
        }
    };

    match g {
        GeometryRef::LineString(ls) => {
            let ctx = make_context(next_id);
            to.push(NodablePathItem::Segment(NodedSegmentString::new(
                Arc::clone(ls.shared_coordinates()),
                construct_z,
                construct_m,
                ctx,
            )));
        }
        GeometryRef::LinearRing(lr) => {
            let ctx = make_context(next_id);
            to.push(NodablePathItem::Segment(NodedSegmentString::new(
                Arc::clone(lr.shared_coordinates()),
                construct_z,
                construct_m,
                ctx,
            )));
        }
        GeometryRef::CircularString(cs) => {
            let ctx = make_context(next_id);
            let coords = Arc::clone(cs.shared_coordinates());
            let arcs = cs.arcs().to_vec();
            to.push(NodablePathItem::Arc(NodableArcString::new(
                arcs,
                Some(coords),
                construct_z,
                construct_m,
                ctx,
            )));
        }
        GeometryRef::CompoundCurve(cc) => {
            *found_compound = true;
            for section in cc.curves() {
                let sec_ref = match section {
                    SimpleCurve::LineString(ls) => GeometryRef::LineString(ls),
                    SimpleCurve::LinearRing(lr) => GeometryRef::LinearRing(lr),
                    SimpleCurve::CircularString(cs) => GeometryRef::CircularString(cs),
                };
                extract_path_from_ref(
                    sec_ref,
                    construct_z,
                    construct_m,
                    tag_components,
                    next_id,
                    found_compound,
                    to,
                );
            }
        }
        _ => {}
    }
}

// ============================================================================
// CurveRebuilder
// ============================================================================

/// Reconstructs [`CompoundCurve`]s from noded [`NodablePathItem`]s given the original
/// source geometry, without raw pointers (`CurveRebuilder` in `GeometryNoder.cpp`).
struct CurveRebuilder<'a> {
    src_geom: &'a Geometry,
    paths: &'a [NodablePathItem],
    consumed: Vec<bool>,
    path_for_start_point: FxHashMap<CoordKey2D, Vec<usize>>,
    path_for_context: FxHashMap<usize, Vec<usize>>,
    result_geoms: Vec<Geometry>,
    next_id: usize,
}

impl<'a> CurveRebuilder<'a> {
    fn new(src_geom: &'a Geometry, paths: &'a [NodablePathItem]) -> Self {
        Self {
            src_geom,
            paths,
            consumed: vec![false; paths.len()],
            path_for_start_point: fx_hash_map(),
            path_for_context: fx_hash_map(),
            result_geoms: Vec::new(),
            next_id: 0,
        }
    }

    fn add(&mut self, path_idx: usize) {
        let path = &self.paths[path_idx];
        if let Some(coords) = path.path_coordinates() {
            if let Some(front) = coords.front_xy() {
                self.path_for_start_point
                    .entry(CoordKey2D::from_coord(&front))
                    .or_default()
                    .push(path_idx);
            }
        }
        if let Some(ctx_id) = path.data().as_index() {
            self.path_for_context
                .entry(ctx_id)
                .or_default()
                .push(path_idx);
        }
    }

    fn disable_nodes(&mut self, path: &NodablePathItem) {
        if let Some(coords) = path.path_coordinates() {
            if let Some(start) = coords.front_xy() {
                self.path_for_start_point
                    .remove(&CoordKey2D::from_coord(&start));
            }
            if let Some(end) = coords.back_xy() {
                self.path_for_start_point
                    .remove(&CoordKey2D::from_coord(&end));
            }
        }
    }

    fn get_geometry(mut self) -> GeosResult<Geometry> {
        self.collect_geoms(self.src_geom.as_ref())?;
        self.factory().build_geometry(self.result_geoms)
    }

    #[inline]
    fn factory(&self) -> GeometryFactory {
        self.src_geom.factory()
    }

    fn collect_geoms(&mut self, g: GeometryRef<'_>) -> GeosResult<()> {
        if g.is_collection() {
            for i in 0..g.num_geometries() {
                if let Some(sub) = g.geometry_n(i) {
                    self.collect_geoms(sub)?;
                }
            }
            return Ok(());
        }

        if g.is_empty() {
            return Ok(());
        }

        match g.geometry_type_id() {
            GeometryTypeId::LineString | GeometryTypeId::LinearRing => {
                let id = self.next_id;
                self.next_id += 1;
                let path_indices = self.path_for_context.get(&id).cloned();
                Assert::is_true(path_indices.is_some())?;
                if let Some(indices) = path_indices {
                    for path_idx in indices {
                        let coords = self.paths[path_idx].path_coordinates().ok_or_else(|| {
                            GeosError::illegal_state("PathString missing coordinates")
                        })?;
                        let ls = self
                            .factory()
                            .create_line_string_shared(Arc::clone(coords))?;
                        self.result_geoms.push(Geometry::LineString(ls));
                    }
                }
                Ok(())
            }
            GeometryTypeId::CircularString => {
                let id = self.next_id;
                self.next_id += 1;
                let path_indices = self.path_for_context.get(&id).cloned();
                Assert::is_true(path_indices.is_some())?;
                if let Some(indices) = path_indices {
                    for path_idx in indices {
                        let coords = self.paths[path_idx].path_coordinates().ok_or_else(|| {
                            GeosError::illegal_state("PathString missing coordinates")
                        })?;
                        let cs = self
                            .factory()
                            .create_circular_string_shared(Arc::clone(coords))?;
                        self.result_geoms.push(Geometry::CircularString(cs));
                    }
                }
                Ok(())
            }
            GeometryTypeId::CompoundCurve => {
                let GeometryRef::CompoundCurve(cc) = g else {
                    unreachable!()
                };
                self.collect_compound_curve_geoms(cc)
            }
            _ => Err(GeosError::unsupported_operation(format!(
                "Unsupported geometry type: {}",
                g.geometry_type()
            ))),
        }
    }

    fn collect_compound_curve_geoms(&mut self, cc: &CompoundCurve) -> GeosResult<()> {
        let num_curves = cc.num_curves();
        // Assign component IDs in the exact same order as PathStringExtractor
        let mut section_ids: Vec<Option<usize>> = Vec::with_capacity(num_curves);
        for section in cc.curves() {
            if section.is_empty() {
                section_ids.push(None);
            } else {
                let id = self.next_id;
                self.next_id += 1;
                section_ids.push(Some(id));
            }
        }

        for i in 0..num_curves {
            let Some(sec_id) = section_ids[i] else {
                continue;
            };
            let sc = &cc.curves()[i];
            let original_end_point = sc
                .coordinates_ro()
                .back_xy()
                .ok_or_else(|| GeosError::illegal_state("Empty section in CompoundCurve"))?;

            let paths_for_curve = self.path_for_context.get(&sec_id).cloned();
            Assert::is_true(paths_for_curve.is_some())?;
            let paths_for_curve = paths_for_curve.unwrap_or_default();

            let mut curves: Vec<SimpleCurve> = Vec::new();

            for path_idx in paths_for_curve {
                if self.consumed[path_idx] {
                    continue;
                }
                self.consumed[path_idx] = true;

                let path = &self.paths[path_idx];
                let end_point = path
                    .path_coordinates()
                    .and_then(|c| c.back_xy())
                    .ok_or_else(|| GeosError::illegal_state("Empty path in CurveRebuilder"))?;
                let geom = self.get_path_geometry(path)?;

                if end_point == original_end_point {
                    curves.push(geom);
                } else {
                    self.result_geoms.push(geom.into());
                }
            }

            if !curves.is_empty() {
                let mut current_end_key = Some(CoordKey2D::from_coord(&original_end_point));
                while let Some(key) = current_end_key {
                    current_end_key = None;
                    if let Some(next_candidates) = self.path_for_start_point.get(&key) {
                        if next_candidates.len() == 1 {
                            let next_path_idx = next_candidates[0];
                            let next_index = i + curves.len();
                            if next_index < num_curves
                                && !self.consumed[next_path_idx]
                                && self.paths[next_path_idx].data().as_index()
                                    == section_ids[next_index]
                            {
                                let next_path = &self.paths[next_path_idx];
                                curves.push(self.get_path_geometry(next_path)?);
                                self.consumed[next_path_idx] = true;

                                if let Some(end_pt) =
                                    next_path.path_coordinates().and_then(|c| c.back_xy())
                                {
                                    current_end_key = Some(CoordKey2D::from_coord(&end_pt));
                                }
                            }
                        }
                    }
                }

                if curves.len() == 1 {
                    let single = curves.pop().expect("len == 1");
                    self.result_geoms.push(single.into());
                } else {
                    let rebuilt_cc = self.factory().create_compound_curve(curves)?;
                    self.result_geoms.push(Geometry::CompoundCurve(rebuilt_cc));
                }
            }
        }

        Ok(())
    }

    fn get_path_geometry(&self, path: &NodablePathItem) -> GeosResult<SimpleCurve> {
        let coords = path
            .path_coordinates()
            .ok_or_else(|| GeosError::illegal_state("PathString missing coordinates"))?;
        match path {
            NodablePathItem::Segment(_) => Ok(SimpleCurve::LineString(
                self.factory()
                    .create_line_string_shared(Arc::clone(coords))?,
            )),
            NodablePathItem::Arc(_) => Ok(SimpleCurve::CircularString(
                self.factory()
                    .create_circular_string_shared(Arc::clone(coords))?,
            )),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};

    fn ls(gf: &GeometryFactory, coords: &[(f64, f64)]) -> Geometry {
        let pts: Vec<CoordinateXY> = coords
            .iter()
            .map(|&(x, y)| CoordinateXY::new(x, y))
            .collect();
        gf.create_line_string(CoordinateSequence::from_xy(&pts))
            .unwrap()
            .into()
    }

    #[test]
    fn geometry_noder_nodes_crossing_lines_and_deduplicates() {
        let gf = GeometryFactory::new();
        let l1 = ls(&gf, &[(0.0, 0.0), (10.0, 10.0)]);
        let l2 = ls(&gf, &[(0.0, 10.0), (10.0, 0.0)]);
        let l3_dup = ls(&gf, &[(10.0, 0.0), (0.0, 10.0)]); // reversed duplicate of l2

        let mls: Geometry = gf
            .create_multi_line_string_from_geometries(vec![l1, l2, l3_dup])
            .unwrap()
            .into();

        let noded = GeometryNoder::node(&mls).unwrap();
        assert_eq!(noded.geometry_type_id(), GeometryTypeId::MultiLineString);
        // 4 unique noded segments (duplicate reversed l3 deduplicated by OrientedCoordinateArray)
        assert_eq!(noded.num_geometries(), 4);
    }

    #[test]
    fn geometry_noder_only_first_geom_edges_and_empty_handling() {
        let gf = GeometryFactory::new();
        let empty: Geometry = gf.create_empty_line_string(false, false).into();
        let noded_empty = GeometryNoder::node(&empty).unwrap();
        assert!(noded_empty.is_empty());

        let g1 = ls(&gf, &[(0.0, 0.0), (10.0, 0.0)]);
        let g2 = ls(&gf, &[(5.0, -5.0), (5.0, 5.0)]);
        let mut noder = GeometryNoder::with_second(&g1, &g2);
        noder.set_only_first_geom_edges(true);
        let noded = noder.get_noded().unwrap();
        assert_eq!(noded.geometry_type_id(), GeometryTypeId::MultiLineString);
        assert_eq!(noded.num_geometries(), 2);
        assert!((noded.length() - 10.0).abs() < 1e-12);
    }

    #[test]
    fn geometry_noder_nodes_curved_and_preserves_compound_curve() {
        let gf = GeometryFactory::new();
        // CompoundCurve: line (-2, 0) -> (0, 0) followed by semicircle (0, 0) -> (1, 1) -> (2, 0)
        // followed by line (2, 0) -> (4, 0)
        let s0 = SimpleCurve::LineString(
            gf.create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-2.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap(),
        );
        let s1 = SimpleCurve::CircularString(
            gf.create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap(),
        );
        let s2 = SimpleCurve::LineString(
            gf.create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(4.0, 0.0),
            ]))
            .unwrap(),
        );
        let cc: Geometry = gf.create_compound_curve(vec![s0, s1, s2]).unwrap().into();

        // Vertical blade splitting the semicircle at (1, 1)
        let blade = ls(&gf, &[(1.0, -2.0), (1.0, 3.0)]);

        let mut noder = GeometryNoder::with_second(&cc, &blade);
        noder.set_only_first_geom_edges(true);
        noder.set_preserve_compound_curves(true);
        let noded = noder.get_noded().unwrap();

        // Should produce two CompoundCurves:
        // 1) LineString (-2,0)->(0,0) + quarter-circle (0,0)->(1,1)
        // 2) quarter-circle (1,1)->(2,0) + LineString (2,0)->(4,0)
        assert_eq!(noded.geometry_type_id(), GeometryTypeId::MultiCurve);
        assert_eq!(noded.num_geometries(), 2);
        assert_eq!(
            noded.geometry_n(0).unwrap().geometry_type_id(),
            GeometryTypeId::CompoundCurve
        );
        assert_eq!(
            noded.geometry_n(1).unwrap().geometry_type_id(),
            GeometryTypeId::CompoundCurve
        );
    }

    #[test]
    fn geometry_noder_nodes_two_crossing_circular_strings() {
        let gf = GeometryFactory::new();
        let c1: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(0.0, 1.0),
                CoordinateXY::new(-1.0, 0.0),
            ]))
            .unwrap()
            .into();
        let line = ls(&gf, &[(0.0, -2.0), (0.0, 2.0)]);

        let noded = GeometryNoder::node_pair(&c1, &line).unwrap();
        assert_eq!(noded.geometry_type_id(), GeometryTypeId::MultiCurve);
        // 2 quarter-circles + 2 line halves = 4 curves
        assert_eq!(noded.num_geometries(), 4);
    }

    #[test]
    fn geometry_noder_nodes_polygon_rings_and_disables_compound_merge_at_geom2_touch() {
        let gf = GeometryFactory::new();
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon_shell(shell).unwrap().into();
        let cut = ls(&gf, &[(5.0, -2.0), (5.0, 12.0)]);

        let noded = GeometryNoder::node_pair(&poly, &cut).unwrap();
        assert_eq!(noded.geometry_type_id(), GeometryTypeId::MultiLineString);
        // Ring split at (5,0) and (5,10) into 3 parts + cut split into 3 parts = 6 edges
        assert_eq!(noded.num_geometries(), 6);

        // CompoundCurve with geom2 touching the section junction (0, 0):
        // disable_nodes must prevent re-merging across (0, 0).
        let s0 = SimpleCurve::LineString(
            gf.create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-2.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap(),
        );
        let s1 = SimpleCurve::CircularString(
            gf.create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap(),
        );
        let cc: Geometry = gf.create_compound_curve(vec![s0, s1]).unwrap().into();
        let touch_junction = ls(&gf, &[(0.0, -2.0), (0.0, 0.0)]);

        // preserve_compound_curves without only_first_geom_edges fails assertion cleanly
        let mut bad = GeometryNoder::with_second(&cc, &touch_junction);
        bad.set_preserve_compound_curves(true);
        assert!(matches!(
            bad.get_noded().unwrap_err(),
            GeosError::AssertionFailed(_)
        ));

        let mut split_at_junction = GeometryNoder::with_second(&cc, &touch_junction);
        split_at_junction.set_only_first_geom_edges(true);
        split_at_junction.set_preserve_compound_curves(true);
        let res = split_at_junction.get_noded().unwrap();
        assert_eq!(res.geometry_type_id(), GeometryTypeId::MultiCurve);
        assert_eq!(res.num_geometries(), 2);
        assert_eq!(
            res.geometry_n(0).unwrap().geometry_type_id(),
            GeometryTypeId::LineString
        );
        assert_eq!(
            res.geometry_n(1).unwrap().geometry_type_id(),
            GeometryTypeId::CircularString
        );
    }
}
