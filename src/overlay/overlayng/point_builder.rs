//! OverlayNG point result builders and puntal overlay fast paths:
//! - [`IntersectionPointBuilder`] (`IntersectionPointBuilder.h` / `IntersectionPointBuilder.cpp`)
//! - [`OverlayPoints`] (`OverlayPoints.h` / `OverlayPoints.cpp`)
//! - [`OverlayMixedPoints`] (`OverlayMixedPoints.h` / `OverlayMixedPoints.cpp`)

use std::collections::BTreeMap;

use crate::algorithm::{
    IndexedPointInAreaLocator, PointOnGeometryLocator, SimplePointInAreaLocator,
};
use crate::core::{
    Coord, CoordKey2D, Coordinate, CoordinateSequence, CoordinateType, CoordinateXY, CoordinateXYM,
    CoordinateXYZM, Dimension, GeosResult, Location, PrecisionModel,
};
use crate::geom::{
    Curve, Geometry, GeometryFactory, GeometryRef, Point, RepeatedPointRemover, Surface,
};
use crate::noding::Noder;

use super::engine::OverlayNG;
use super::graph::{OverlayEdgeId, OverlayGraph};
use super::input::IndexedPointOnLineLocator;
use super::label::{OverlayLabel, OverlayOpCode};
use super::util::OverlayUtil;

// ============================================================================
// IntersectionPointBuilder
// ============================================================================

/// Extracts [`Point`] resultants from an [`OverlayGraph`] created by an
/// `Intersection` operation between non-point inputs
/// (`geos::operation::overlayng::IntersectionPointBuilder`).
pub struct IntersectionPointBuilder<'a> {
    graph: &'a OverlayGraph,
    geometry_factory: GeometryFactory,
    is_allow_collapse_lines: bool,
}

impl<'a> IntersectionPointBuilder<'a> {
    /// Creates an `IntersectionPointBuilder` for `graph`.
    #[inline]
    pub const fn new(graph: &'a OverlayGraph, geom_fact: &GeometryFactory) -> Self {
        Self {
            graph,
            geometry_factory: *geom_fact,
            is_allow_collapse_lines: !OverlayNG::STRICT_MODE_DEFAULT,
        }
    }

    /// Configures strict mode (`IntersectionPointBuilder::setStrictMode`).
    #[inline]
    pub fn set_strict_mode(&mut self, is_strict_mode: bool) {
        self.is_allow_collapse_lines = !is_strict_mode;
    }

    /// Extracts all isolated intersection [`Point`]s (`IntersectionPointBuilder::getPoints`).
    pub fn get_points(&self) -> Vec<Point> {
        let mut points = Vec::new();
        for &node_edge in self.graph.node_edges() {
            if self.is_result_point(node_edge) {
                points.push(
                    self.geometry_factory
                        .create_point_xyzm(*self.graph.orig(node_edge)),
                );
            }
        }
        points
    }

    fn is_result_point(&self, node_edge: OverlayEdgeId) -> bool {
        let mut is_edge_of_a = false;
        let mut is_edge_of_b = false;

        let mut edge = node_edge;
        loop {
            if self.graph.edge(edge).is_in_result() {
                return false;
            }
            let label = self.graph.edge_label(edge);
            is_edge_of_a |= self.is_edge_of(label, 0);
            is_edge_of_b |= self.is_edge_of(label, 1);
            edge = self.graph.o_next(edge);
            if edge == node_edge {
                break;
            }
        }

        is_edge_of_a && is_edge_of_b
    }

    #[inline]
    fn is_edge_of(&self, label: &OverlayLabel, i: u8) -> bool {
        if !self.is_allow_collapse_lines && label.is_boundary_collapse() {
            return false;
        }
        label.is_boundary(i) || label.is_line(i)
    }
}

// ============================================================================
// OverlayPoints
// ============================================================================

/// Performs an overlay operation when both inputs are puntal (`Point` / `MultiPoint`)
/// (`geos::operation::overlayng::OverlayPoints`).
///
/// Semantics:
/// - Coordinates are rounded to `pm` if non-floating.
/// - Points with identical 2D XY values are merged (keeping the first occurrence
///   and its extended Z/M ordinates).
/// - Empty results return `POINT EMPTY` with the combined result coordinate dimension.
pub struct OverlayPoints<'a> {
    op_code: OverlayOpCode,
    geom0: &'a Geometry,
    geom1: &'a Geometry,
    pm: Option<PrecisionModel>,
    geometry_factory: GeometryFactory,
}

impl<'a> OverlayPoints<'a> {
    /// Creates an `OverlayPoints` operation on puntal inputs `geom0` and `geom1`.
    #[inline]
    pub fn new(
        op_code: OverlayOpCode,
        geom0: &'a Geometry,
        geom1: &'a Geometry,
        pm: Option<&PrecisionModel>,
    ) -> Self {
        Self {
            op_code,
            geom0,
            geom1,
            pm: pm.copied(),
            geometry_factory: geom0.factory(),
        }
    }

    /// Executes a puntal overlay operation (`OverlayPoints::overlay`).
    #[inline]
    pub fn overlay(
        op_code: OverlayOpCode,
        geom0: &Geometry,
        geom1: &Geometry,
        pm: Option<&PrecisionModel>,
    ) -> GeosResult<Geometry> {
        OverlayPoints::new(op_code, geom0, geom1, pm).get_result()
    }

    /// Computes and returns the overlay result (`OverlayPoints::getResult`).
    pub fn get_result(&self) -> GeosResult<Geometry> {
        let mut map0 = self.build_point_map(self.geom0);
        let mut map1 = self.build_point_map(self.geom1);

        let mut result_list = Vec::new();
        match self.op_code {
            OverlayOpCode::Intersection => {
                Self::compute_intersection(&mut map0, &map1, &mut result_list);
            }
            OverlayOpCode::Union => {
                Self::compute_union(&mut map0, &mut map1, &mut result_list);
            }
            OverlayOpCode::Difference => {
                Self::compute_difference(&mut map0, &map1, &mut result_list);
            }
            OverlayOpCode::SymDifference => {
                Self::compute_difference_cloned(&map0, &map1, &mut result_list);
                Self::compute_difference(&mut map1, &map0, &mut result_list);
            }
        }

        if result_list.is_empty() {
            let coord_dim = OverlayUtil::result_coordinate_dimension(
                self.geom0.coordinate_dimension(),
                self.geom1.coordinate_dimension(),
            );
            return OverlayUtil::create_empty_result(0, coord_dim as usize, &self.geometry_factory);
        }

        Ok(self
            .geometry_factory
            .build_geometry_from_points(result_list))
    }

    fn compute_intersection(
        map0: &mut BTreeMap<CoordKey2D, Point>,
        map1: &BTreeMap<CoordKey2D, Point>,
        result_list: &mut Vec<Point>,
    ) {
        let keys: Vec<CoordKey2D> = map0
            .keys()
            .filter(|k| map1.contains_key(k))
            .copied()
            .collect();
        for key in keys {
            if let Some(pt) = map0.remove(&key) {
                result_list.push(pt);
            }
        }
    }

    fn compute_difference(
        map0: &mut BTreeMap<CoordKey2D, Point>,
        map1: &BTreeMap<CoordKey2D, Point>,
        result_list: &mut Vec<Point>,
    ) {
        let keys: Vec<CoordKey2D> = map0
            .keys()
            .filter(|k| !map1.contains_key(k))
            .copied()
            .collect();
        for key in keys {
            if let Some(pt) = map0.remove(&key) {
                result_list.push(pt);
            }
        }
    }

    fn compute_difference_cloned(
        map0: &BTreeMap<CoordKey2D, Point>,
        map1: &BTreeMap<CoordKey2D, Point>,
        result_list: &mut Vec<Point>,
    ) {
        for (key, pt) in map0 {
            if !map1.contains_key(key) {
                result_list.push(pt.clone());
            }
        }
    }

    fn compute_union(
        map0: &mut BTreeMap<CoordKey2D, Point>,
        map1: &mut BTreeMap<CoordKey2D, Point>,
        result_list: &mut Vec<Point>,
    ) {
        let keys0: Vec<CoordKey2D> = map0.keys().copied().collect();
        let keys1: Vec<CoordKey2D> = map1
            .keys()
            .filter(|k| !map0.contains_key(k))
            .copied()
            .collect();

        for key in keys0 {
            if let Some(pt) = map0.remove(&key) {
                result_list.push(pt);
            }
        }
        for key in keys1 {
            if let Some(pt) = map1.remove(&key) {
                result_list.push(pt);
            }
        }
    }

    fn build_point_map(&self, geom: &Geometry) -> BTreeMap<CoordKey2D, Point> {
        let mut map = BTreeMap::new();
        Self::extract_points(geom.as_ref(), self.pm.as_ref(), &mut map);
        map
    }

    fn extract_points(
        geom: GeometryRef<'_>,
        pm: Option<&PrecisionModel>,
        pt_map: &mut BTreeMap<CoordKey2D, Point>,
    ) {
        match geom {
            GeometryRef::Point(pt) => {
                if pt.is_empty() {
                    return;
                }
                let seq = pt.coordinates_ro();
                let gf = pt.factory();
                let is_floating = OverlayUtil::is_floating(pm);

                match seq.coordinate_type() {
                    CoordinateType::XY => {
                        for mut c in seq.iter_xy() {
                            if !is_floating {
                                pm.expect("non-floating pm").make_precise_coord(&mut c);
                            }
                            let key = CoordKey2D::from_coord(&c);
                            pt_map.entry(key).or_insert_with(|| gf.create_point_xy(c));
                        }
                    }
                    CoordinateType::XYZ => {
                        for mut c in seq.iter_xyz() {
                            if !is_floating {
                                pm.expect("non-floating pm").make_precise_coord(&mut c);
                            }
                            let key = CoordKey2D::from_coord(&c);
                            pt_map.entry(key).or_insert_with(|| gf.create_point_xyz(c));
                        }
                    }
                    CoordinateType::XYM => {
                        for mut c in seq.iter_xym() {
                            if !is_floating {
                                pm.expect("non-floating pm").make_precise_coord(&mut c);
                            }
                            let key = CoordKey2D::from_coord(&c);
                            pt_map.entry(key).or_insert_with(|| gf.create_point_xym(c));
                        }
                    }
                    CoordinateType::XYZM => {
                        for mut c in seq.iter_xyzm() {
                            if !is_floating {
                                pm.expect("non-floating pm").make_precise_coord(&mut c);
                            }
                            let key = CoordKey2D::from_coord(&c);
                            pt_map.entry(key).or_insert_with(|| gf.create_point_xyzm(c));
                        }
                    }
                }
            }
            _ if geom.is_collection() => {
                for i in 0..geom.num_geometries() {
                    if let Some(sub) = geom.geometry_n(i) {
                        Self::extract_points(sub, pm, pt_map);
                    }
                }
            }
            _ => {}
        }
    }
}

// ============================================================================
// OverlayMixedPoints
// ============================================================================

enum MixedLocator<'a> {
    AreaSimple(SimplePointInAreaLocator<'a>),
    AreaIndexed(IndexedPointInAreaLocator),
    Line(IndexedPointOnLineLocator<'a>),
}

impl PointOnGeometryLocator for MixedLocator<'_> {
    #[inline]
    fn locate(&self, p: &CoordinateXY) -> Location {
        match self {
            Self::AreaSimple(l) => l.locate(p),
            Self::AreaIndexed(l) => l.locate(p),
            Self::Line(l) => l.locate(p),
        }
    }
}

/// Computes an overlay where one input is puntal (dimension 0) and the other is
/// non-puntal (`geos::operation::overlayng::OverlayMixedPoints`).
pub struct OverlayMixedPoints<'a> {
    op_code: OverlayOpCode,
    pm: &'a PrecisionModel,
    geom_point: &'a Geometry,
    geom_non_point_input: &'a Geometry,
    geometry_factory: GeometryFactory,
    is_point_rhs: bool,
    noder: Option<&'a mut (dyn Noder + 'a)>,
    result_dim: i32,
}

impl<'a> OverlayMixedPoints<'a> {
    /// Creates an `OverlayMixedPoints` operation for `geom0` and `geom1`.
    pub fn new(
        op_code: OverlayOpCode,
        geom0: &'a Geometry,
        geom1: &'a Geometry,
        pm: Option<&'a PrecisionModel>,
        noder: Option<&'a mut (dyn Noder + 'a)>,
    ) -> Self {
        let pm = pm.unwrap_or_else(|| geom0.precision_model());
        let geometry_factory = geom0.factory();
        let result_dim = OverlayUtil::result_dimension(
            op_code,
            geom0.dimension().as_i32(),
            geom1.dimension().as_i32(),
        );

        let (geom_point, geom_non_point_input, is_point_rhs) = if geom0.dimension() == Dimension::P
        {
            (geom0, geom1, false)
        } else {
            (geom1, geom0, true)
        };

        Self {
            op_code,
            pm,
            geom_point,
            geom_non_point_input,
            geometry_factory,
            is_point_rhs,
            noder,
            result_dim,
        }
    }

    /// Executes a mixed point/non-point overlay (`OverlayMixedPoints::overlay`).
    #[inline]
    pub fn overlay<'b>(
        op_code: OverlayOpCode,
        geom0: &'b Geometry,
        geom1: &'b Geometry,
        pm: Option<&'b PrecisionModel>,
        noder: Option<&'b mut (dyn Noder + 'b)>,
    ) -> GeosResult<Geometry> {
        OverlayMixedPoints::new(op_code, geom0, geom1, pm, noder).get_result()
    }

    /// Computes and returns the overlay result (`OverlayMixedPoints::getResult`).
    pub fn get_result(&mut self) -> GeosResult<Geometry> {
        let geom_non_point = self.prepare_non_point()?;
        if self.op_code == OverlayOpCode::Difference && self.is_point_rhs {
            return Ok(geom_non_point);
        }

        let geom_non_point_dim = geom_non_point.dimension().as_i32();
        let locator = Self::create_locator(&geom_non_point, geom_non_point_dim);

        let coords = Self::extract_coordinates(self.geom_point, self.pm);

        match self.op_code {
            OverlayOpCode::Intersection => self.compute_intersection(&locator, &coords),
            OverlayOpCode::Union | OverlayOpCode::SymDifference => {
                self.compute_union(&geom_non_point, geom_non_point_dim, &locator, &coords)
            }
            OverlayOpCode::Difference => self.compute_difference(&locator, &coords),
        }
    }

    fn create_locator(geom_non_point: &Geometry, geom_non_point_dim: i32) -> MixedLocator<'_> {
        if geom_non_point_dim == 2 {
            if geom_non_point.has_curved_components() || geom_non_point.has_curved_types() {
                MixedLocator::AreaSimple(SimplePointInAreaLocator::new(geom_non_point))
            } else {
                match IndexedPointInAreaLocator::new(geom_non_point) {
                    Ok(indexed) => MixedLocator::AreaIndexed(indexed),
                    Err(_) => {
                        MixedLocator::AreaSimple(SimplePointInAreaLocator::new(geom_non_point))
                    }
                }
            }
        } else {
            MixedLocator::Line(IndexedPointOnLineLocator::new(geom_non_point))
        }
    }

    fn prepare_non_point(&mut self) -> GeosResult<Geometry> {
        // If non-point is not in the output, no need to node or round it
        if self.result_dim == 0 {
            return Ok(self.geom_non_point_input.clone());
        }
        OverlayNG::geom_union_with_noder(
            self.geom_non_point_input,
            Some(self.pm),
            self.noder.take(),
        )
    }

    fn compute_intersection(
        &self,
        locator: &MixedLocator<'_>,
        coords: &CoordinateSequence,
    ) -> GeosResult<Geometry> {
        let points = self.find_points(true, locator, coords);
        self.create_point_result(points)
    }

    fn compute_union(
        &self,
        geom_non_point: &Geometry,
        geom_non_point_dim: i32,
        locator: &MixedLocator<'_>,
        coords: &CoordinateSequence,
    ) -> GeosResult<Geometry> {
        let result_point_list = self.find_points(false, locator, coords);
        let result_line_list = if geom_non_point_dim == 1 {
            Self::extract_lines(geom_non_point)
        } else {
            Vec::new()
        };
        let result_poly_list = if geom_non_point_dim == 2 {
            Self::extract_polygons(geom_non_point)
        } else {
            Vec::new()
        };

        OverlayUtil::create_result_geometry(
            result_poly_list,
            result_line_list,
            result_point_list,
            &self.geometry_factory,
        )
    }

    fn compute_difference(
        &self,
        locator: &MixedLocator<'_>,
        coords: &CoordinateSequence,
    ) -> GeosResult<Geometry> {
        let points = self.find_points(false, locator, coords);
        self.create_point_result(points)
    }

    fn create_point_result(&self, mut points: Vec<Point>) -> GeosResult<Geometry> {
        match points.len() {
            0 => self.geometry_factory.create_empty_by_dimension(0),
            1 => Ok(Geometry::Point(points.pop().expect("len == 1"))),
            _ => Ok(Geometry::MultiPoint(
                self.geometry_factory.create_multi_point(points),
            )),
        }
    }

    fn find_points(
        &self,
        is_covered: bool,
        locator: &MixedLocator<'_>,
        coords: &CoordinateSequence,
    ) -> Vec<Point> {
        let mut result_coords = CoordinateSequence::with_zm(0, coords.has_z(), coords.has_m());

        match coords.coordinate_type() {
            CoordinateType::XY => {
                for c in coords.iter_xy() {
                    if Self::has_location(is_covered, locator, &c) {
                        result_coords.push(c);
                    }
                }
            }
            CoordinateType::XYZ => {
                for c in coords.iter_xyz() {
                    if Self::has_location(is_covered, locator, &c.to_xy()) {
                        result_coords.push(c);
                    }
                }
            }
            CoordinateType::XYM => {
                for c in coords.iter_xym() {
                    if Self::has_location(is_covered, locator, &c.to_xy()) {
                        result_coords.push(c);
                    }
                }
            }
            CoordinateType::XYZM => {
                for c in coords.iter_xyzm() {
                    if Self::has_location(is_covered, locator, &c.to_xy()) {
                        result_coords.push(c);
                    }
                }
            }
        }

        result_coords.sort();
        if result_coords.has_repeated_points() {
            result_coords = RepeatedPointRemover::remove_repeated_points_seq(&result_coords, 0.0);
        }

        self.create_points(&result_coords)
    }

    fn create_points(&self, coords: &CoordinateSequence) -> Vec<Point> {
        let mut points = Vec::with_capacity(coords.len());
        match coords.coordinate_type() {
            CoordinateType::XY => {
                for c in coords.iter_xy() {
                    points.push(self.geometry_factory.create_point_xy(c));
                }
            }
            CoordinateType::XYZ => {
                for c in coords.iter_xyz() {
                    points.push(self.geometry_factory.create_point_xyz(c));
                }
            }
            CoordinateType::XYM => {
                for c in coords.iter_xym() {
                    points.push(self.geometry_factory.create_point_xym(c));
                }
            }
            CoordinateType::XYZM => {
                for c in coords.iter_xyzm() {
                    points.push(self.geometry_factory.create_point_xyzm(c));
                }
            }
        }
        points
    }

    #[inline]
    fn has_location(is_covered: bool, locator: &MixedLocator<'_>, coord: &CoordinateXY) -> bool {
        let is_exterior = locator.locate(coord) == Location::Exterior;
        if is_covered {
            !is_exterior
        } else {
            is_exterior
        }
    }

    fn extract_coordinates(points: &Geometry, pm: &PrecisionModel) -> CoordinateSequence {
        let mut coords = CoordinateSequence::with_zm_capacity(
            points.num_points(),
            points.has_z(),
            points.has_m(),
        );
        Self::collect_point_coords(points.as_ref(), pm, &mut coords);
        coords
    }

    fn collect_point_coords(
        geom: GeometryRef<'_>,
        pm: &PrecisionModel,
        out: &mut CoordinateSequence,
    ) {
        match geom {
            GeometryRef::Point(pt) => {
                if pt.is_empty() {
                    return;
                }
                let seq = pt.coordinates_ro();
                match (out.has_z(), out.has_m()) {
                    (false, false) => {
                        for mut c in seq.iter_xy() {
                            pm.make_precise_coord(&mut c);
                            out.push(c);
                        }
                    }
                    (true, false) => {
                        for i in 0..seq.len() {
                            let mut c: Coordinate = seq.get_xyz(i);
                            pm.make_precise_coord(&mut c);
                            out.push(c);
                        }
                    }
                    (false, true) => {
                        for i in 0..seq.len() {
                            let mut c: CoordinateXYM = seq.get_xym(i);
                            pm.make_precise_coord(&mut c);
                            out.push(c);
                        }
                    }
                    (true, true) => {
                        for i in 0..seq.len() {
                            let mut c: CoordinateXYZM = seq.get_xyzm(i);
                            pm.make_precise_coord(&mut c);
                            out.push(c);
                        }
                    }
                }
            }
            _ if geom.is_collection() => {
                for i in 0..geom.num_geometries() {
                    if let Some(sub) = geom.geometry_n(i) {
                        Self::collect_point_coords(sub, pm, out);
                    }
                }
            }
            _ => {}
        }
    }

    fn extract_polygons(geom: &Geometry) -> Vec<Surface> {
        let mut list = Vec::new();
        Self::extract_polygons_rec(geom.as_ref(), &mut list);
        list
    }

    fn extract_polygons_rec(geom: GeometryRef<'_>, list: &mut Vec<Surface>) {
        match geom {
            GeometryRef::Polygon(p) if !p.is_empty() => list.push(Surface::Polygon(p.clone())),
            GeometryRef::CurvePolygon(cp) if !cp.is_empty() => {
                list.push(Surface::CurvePolygon(cp.clone()));
            }
            _ if geom.is_collection() => {
                for i in 0..geom.num_geometries() {
                    if let Some(sub) = geom.geometry_n(i) {
                        Self::extract_polygons_rec(sub, list);
                    }
                }
            }
            _ => {}
        }
    }

    fn extract_lines(geom: &Geometry) -> Vec<Curve> {
        let mut list = Vec::new();
        Self::extract_lines_rec(geom.as_ref(), &mut list);
        list
    }

    fn extract_lines_rec(geom: GeometryRef<'_>, list: &mut Vec<Curve>) {
        match geom {
            GeometryRef::LineString(ls) if !ls.is_empty() => {
                list.push(Curve::LineString(ls.clone()));
            }
            GeometryRef::LinearRing(lr) if !lr.is_empty() => {
                list.push(Curve::LinearRing(lr.clone()));
            }
            GeometryRef::CircularString(cs) if !cs.is_empty() => {
                list.push(Curve::CircularString(cs.clone()));
            }
            GeometryRef::CompoundCurve(cc) if !cc.is_empty() => {
                list.push(Curve::CompoundCurve(cc.clone()));
            }
            _ if geom.is_collection() => {
                for i in 0..geom.num_geometries() {
                    if let Some(sub) = geom.geometry_n(i) {
                        Self::extract_lines_rec(sub, list);
                    }
                }
            }
            _ => {}
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::GeometryTypeId;

    #[test]
    fn overlay_points_set_operations_and_precision_merging() {
        let gf = GeometryFactory::new();
        let mp0: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xyz(Coordinate::new_xyz(0.1, 0.1, 10.0)),
                gf.create_point_xyz(Coordinate::new_xyz(1.0, 1.0, 20.0)),
                gf.create_point_xyz(Coordinate::new_xyz(2.0, 2.0, 30.0)),
            ])
            .into();
        let mp1: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xyz(Coordinate::new_xyz(0.2, 0.2, 99.0)),
                gf.create_point_xyz(Coordinate::new_xyz(2.0, 2.0, 88.0)),
                gf.create_point_xyz(Coordinate::new_xyz(5.0, 5.0, 50.0)),
            ])
            .into();

        // Fixed scale 1.0 snaps (0.1,0.1) and (0.2,0.2) to (0,0), preserving first Z (10.0)
        let pm = PrecisionModel::fixed(1.0);
        let inter =
            OverlayPoints::overlay(OverlayOpCode::Intersection, &mp0, &mp1, Some(&pm)).unwrap();
        assert_eq!(inter.geometry_type_id(), GeometryTypeId::MultiPoint);
        assert_eq!(inter.num_geometries(), 2);
        let seq = inter.coordinates();
        assert_eq!(seq.get_xy(0), CoordinateXY::new(0.0, 0.0));
        assert_eq!(seq.get_z(0), 10.0);

        let diff =
            OverlayPoints::overlay(OverlayOpCode::Difference, &mp0, &mp1, Some(&pm)).unwrap();
        assert_eq!(diff.geometry_type_id(), GeometryTypeId::Point);
        assert_eq!(diff.coordinate(), Some(CoordinateXY::new(1.0, 1.0)));

        let sym =
            OverlayPoints::overlay(OverlayOpCode::SymDifference, &mp0, &mp1, Some(&pm)).unwrap();
        assert_eq!(sym.num_geometries(), 2);

        let union = OverlayPoints::overlay(OverlayOpCode::Union, &mp0, &mp1, Some(&pm)).unwrap();
        assert_eq!(union.num_geometries(), 4);
    }

    #[test]
    fn overlay_mixed_points_with_polygon() {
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
        let pts: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(5.0, 5.0)),
                gf.create_point_xy(CoordinateXY::new(0.0, 5.0)),
                gf.create_point_xy(CoordinateXY::new(20.0, 5.0)),
                gf.create_point_xy(CoordinateXY::new(5.0, 5.0)),
            ])
            .into();

        // Intersection keeps interior & boundary points, deduplicated => 2 points
        let inter =
            OverlayMixedPoints::overlay(OverlayOpCode::Intersection, &pts, &poly, None, None)
                .unwrap();
        assert_eq!(inter.geometry_type_id(), GeometryTypeId::MultiPoint);
        assert_eq!(inter.num_geometries(), 2);

        // Difference (pts - poly) keeps only exterior point (20,5)
        let diff = OverlayMixedPoints::overlay(OverlayOpCode::Difference, &pts, &poly, None, None)
            .unwrap();
        assert_eq!(diff.geometry_type_id(), GeometryTypeId::Point);
        assert_eq!(diff.coordinate(), Some(CoordinateXY::new(20.0, 5.0)));

        // Difference (poly - pts) keeps polygon intact
        let diff_rhs =
            OverlayMixedPoints::overlay(OverlayOpCode::Difference, &poly, &pts, None, None)
                .unwrap();
        assert_eq!(diff_rhs.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((diff_rhs.area() - 100.0).abs() < 1e-12);

        // Union keeps polygon + exterior point (20,5) in GeometryCollection
        let union =
            OverlayMixedPoints::overlay(OverlayOpCode::Union, &poly, &pts, None, None).unwrap();
        assert_eq!(union.geometry_type_id(), GeometryTypeId::GeometryCollection);
        assert_eq!(union.num_geometries(), 2);
    }
}
