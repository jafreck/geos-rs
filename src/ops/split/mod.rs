//! Geometry splitting operations (`SplitLinealAtPoint` and `GeometrySplitter`)
//! matching GEOS 3.15.1 (`include/geos/operation/split/SplitLinealAtPoint.h`,
//! `src/operation/split/SplitLinealAtPoint.cpp`,
//! `include/geos/operation/split/GeometrySplitter.h`, and
//! `src/operation/split/GeometrySplitter.cpp`).

use std::sync::Arc;

use crate::algorithm::{DistanceOp, InteriorPoint, RandomPointsBuilder, SimplePointInAreaLocator};
use crate::core::{
    CircularArcs, CoordinateSequence, CoordinateSequenceFilter, CoordinateXY, CoordinateXYZM,
    Dimension, GeosError, GeosResult, Interpolate,
};
use crate::geom::{
    CircularArc, CircularString, CompoundCurve, Curve, CurveRef, Geometry, GeometryCombiner,
    GeometryFactory, GeometryRef, GeometryTypeId, LineString, LinealExtracter, Point,
    PointExtracter, SimpleCurve, SimpleCurveRef,
};
use crate::noding::GeometryNoder;
use crate::overlay::{heuristic_overlay_binary, OverlayOpCode};
use crate::polygonize::Polygonizer;
use crate::relate::PreparedGeometryFactory;
use crate::valid::IsSimpleOp;

// ============================================================================
// SplitLinealAtPoint
// ============================================================================

/// Splits linear and curved 1-dimensional geometries (`LineString`, `LinearRing`,
/// `CircularString`, `CompoundCurve`) into two sections at a specified vertex
/// or arbitrary point along a section
/// (`geos::operation::split::SplitLinealAtPoint`).
#[derive(Debug, Clone, Copy, Default)]
pub struct SplitLinealAtPoint;

impl SplitLinealAtPoint {
    /// Splits a [`SimpleCurve`] into two sections at vertex index `i`
    /// (`SplitLinealAtPoint::splitSimpleCurveAtVertex`).
    ///
    /// If `i` is the first or last vertex, one of the returned curves is empty.
    /// For `CircularString`, `i` must be an even index (arc endpoint).
    pub fn split_simple_curve_at_vertex(
        sc: SimpleCurveRef<'_>,
        i: usize,
    ) -> GeosResult<(SimpleCurve, SimpleCurve)> {
        match sc {
            SimpleCurveRef::CircularString(cs) => {
                let (c1, c2) = Self::split_circular_string_at_vertex(cs, i)?;
                Ok((
                    SimpleCurve::CircularString(c1),
                    SimpleCurve::CircularString(c2),
                ))
            }
            SimpleCurveRef::LineString(ls) => {
                let (l1, l2) = Self::split_line_string_at_vertex(ls, i)?;
                Ok((SimpleCurve::LineString(l1), SimpleCurve::LineString(l2)))
            }
            SimpleCurveRef::LinearRing(lr) => {
                let (l1, l2) = Self::split_line_string_at_vertex(lr.as_line_string(), i)?;
                Ok((SimpleCurve::LineString(l1), SimpleCurve::LineString(l2)))
            }
        }
    }

    /// Splits a [`SimpleCurve`] into two sections at an arbitrary point `pt`
    /// lying on section (segment or arc) starting at vertex index `i`
    /// (`SplitLinealAtPoint::splitSimpleCurveAtPoint`).
    pub fn split_simple_curve_at_point(
        sc: SimpleCurveRef<'_>,
        i: usize,
        pt: &CoordinateXY,
    ) -> GeosResult<(SimpleCurve, SimpleCurve)> {
        match sc {
            SimpleCurveRef::CircularString(cs) => {
                let (c1, c2) = Self::split_circular_string_at_point(cs, i, pt)?;
                Ok((
                    SimpleCurve::CircularString(c1),
                    SimpleCurve::CircularString(c2),
                ))
            }
            SimpleCurveRef::LineString(ls) => {
                let (l1, l2) = Self::split_line_string_at_point(ls, i, pt)?;
                Ok((SimpleCurve::LineString(l1), SimpleCurve::LineString(l2)))
            }
            SimpleCurveRef::LinearRing(lr) => {
                let (l1, l2) = Self::split_line_string_at_point(lr.as_line_string(), i, pt)?;
                Ok((SimpleCurve::LineString(l1), SimpleCurve::LineString(l2)))
            }
        }
    }

    /// Splits a [`CompoundCurve`] into two sections at point `pt` lying on
    /// `component`-th child curve, `section`-th vertex/arc
    /// (`SplitLinealAtPoint::splitCompoundCurveAtPoint`).
    pub fn split_compound_curve_at_point(
        cc: &CompoundCurve,
        component: usize,
        section: usize,
        pt: &CoordinateXY,
    ) -> GeosResult<(Curve, Curve)> {
        if component >= cc.num_curves() {
            return Err(GeosError::illegal_argument(
                "CompoundCurve component index out of bounds",
            ));
        }

        let gfact = cc.factory();
        let mut first_curves: Vec<SimpleCurve> = Vec::new();
        let mut second_curves: Vec<SimpleCurve> = Vec::new();

        for (i, sc) in cc.curves().iter().enumerate() {
            if i < component {
                first_curves.push(sc.clone());
            } else if i == component {
                let (first, second) = Self::split_simple_curve_at_point(sc.as_ref(), section, pt)?;
                first_curves.push(first);
                second_curves.push(second);
            } else {
                second_curves.push(sc.clone());
            }
        }

        let first = make_curve(&gfact, first_curves)?;
        let second = make_curve(&gfact, second_curves)?;
        Ok((first, second))
    }

    /// Splits a [`CircularString`] into two sections at point `pt` on arc
    /// starting at vertex index `i`
    /// (`SplitLinealAtPoint::splitCircularStringAtPoint`).
    pub fn split_circular_string_at_point(
        cs: &CircularString,
        i: usize,
        pt: &CoordinateXY,
    ) -> GeosResult<(CircularString, CircularString)> {
        let gf = cs.factory();
        let pts = cs.coordinates_ro();

        if i % 2 != 0 {
            return Err(GeosError::illegal_argument(
                "Section index must be the start of an arc",
            ));
        }

        if i >= pts.len() {
            return Err(GeosError::illegal_argument(
                "Cannot split CircularString at arc beyond end",
            ));
        }

        if pt.equals_2d(&pts.get_xy(i)) {
            return Self::split_circular_string_at_vertex(cs, i);
        }

        if i + 2 >= pts.len() {
            return Err(GeosError::illegal_argument(
                "Cannot split CircularString at arc beyond end",
            ));
        }

        let arc = CircularArc::try_new(Arc::clone(cs.shared_coordinates()), i)?;

        if pt.equals_2d(&arc.p2()) {
            return Self::split_circular_string_at_vertex(cs, i + 2);
        }

        let has_z = pts.has_z();
        let has_m = pts.has_m();
        let mut pts1 = CoordinateSequence::with_zm(0, has_z, has_m);
        let mut pts2 = CoordinateSequence::with_zm(0, has_z, has_m);

        let center = arc.center();
        let radius = arc.radius();
        let is_ccw = arc.is_ccw();

        let mut split_point_zm = CoordinateXYZM::new_xy(pt.x, pt.y);
        if has_z || has_m {
            let (z, m) = CircularArcs::interpolate_zm(pts, i, &center, is_ccw, &split_point_zm);
            split_point_zm.z = z;
            split_point_zm.m = m;
        }

        let sec0_mid_xy =
            CircularArcs::get_midpoint(&pts.get_xy(i), &split_point_zm, &center, radius, is_ccw);
        let mut sec0_midpoint = CoordinateXYZM::new_xy(sec0_mid_xy.x, sec0_mid_xy.y);
        if has_z || has_m {
            let (z, m) = CircularArcs::interpolate_zm(pts, i, &center, is_ccw, &sec0_midpoint);
            sec0_midpoint.z = z;
            sec0_midpoint.m = m;
        }
        pts1.append_range(pts, 0, i);
        pts1.push(sec0_midpoint);
        pts1.push(split_point_zm);

        let sec1_mid_xy = CircularArcs::get_midpoint(
            &split_point_zm,
            &pts.get_xy(i + 2),
            &center,
            radius,
            is_ccw,
        );
        let mut sec1_midpoint = CoordinateXYZM::new_xy(sec1_mid_xy.x, sec1_mid_xy.y);
        if has_z || has_m {
            let (z, m) = CircularArcs::interpolate_zm(pts, i, &center, is_ccw, &sec1_midpoint);
            sec1_midpoint.z = z;
            sec1_midpoint.m = m;
        }
        pts2.push(split_point_zm);
        pts2.push(sec1_midpoint);
        pts2.append_range(pts, i + 2, pts.len() - 1);

        Ok((
            gf.create_circular_string(pts1)?,
            gf.create_circular_string(pts2)?,
        ))
    }

    /// Splits a [`CircularString`] into two sections at vertex index `i`
    /// (`SplitLinealAtPoint::splitCircularStringAtVertex`).
    ///
    /// `i` must be an even index (arc endpoint).
    pub fn split_circular_string_at_vertex(
        cs: &CircularString,
        i: usize,
    ) -> GeosResult<(CircularString, CircularString)> {
        let gf = cs.factory();
        let pts = cs.coordinates_ro();

        if i % 2 != 0 {
            return Err(GeosError::illegal_argument(
                "Cannot split CircularString at arc control point",
            ));
        }

        if i >= pts.len() {
            return Err(GeosError::illegal_argument(
                "Cannot split CircularString at vertex beyond end",
            ));
        }

        let mut pts1 = CoordinateSequence::with_zm(0, pts.has_z(), pts.has_m());
        let mut pts2 = CoordinateSequence::with_zm(0, pts.has_z(), pts.has_m());

        if i > 0 {
            pts1.append_range(pts, 0, i);
        }
        if i + 1 < pts.len() {
            pts2.append_range(pts, i, pts.len() - 1);
        }

        Ok((
            gf.create_circular_string(pts1)?,
            gf.create_circular_string(pts2)?,
        ))
    }

    /// Splits a [`LineString`] into two sections at point `pt` on segment `i`
    /// (`SplitLinealAtPoint::splitLineStringAtPoint`).
    pub fn split_line_string_at_point(
        ls: &LineString,
        i: usize,
        pt: &CoordinateXY,
    ) -> GeosResult<(LineString, LineString)> {
        let gf = ls.factory();
        let pts = ls.coordinates_ro();

        if i >= pts.len() {
            return Err(GeosError::illegal_argument(
                "Cannot split LineString at point beyond end",
            ));
        }

        if pt.equals_2d(&pts.get_xy(i)) {
            return Self::split_line_string_at_vertex(ls, i);
        }

        if i + 1 >= pts.len() {
            return Err(GeosError::illegal_argument(
                "Cannot split LineString at point beyond end",
            ));
        }

        if pt.equals_2d(&pts.get_xy(i + 1)) {
            return Self::split_line_string_at_vertex(ls, i + 1);
        }

        let has_z = pts.has_z();
        let has_m = pts.has_m();
        let mut pts1 = CoordinateSequence::with_zm(0, has_z, has_m);
        let mut pts2 = CoordinateSequence::with_zm(0, has_z, has_m);

        let mut pt_zm = CoordinateXYZM::new_xy(pt.x, pt.y);
        if has_z || has_m {
            let prev = pts.get_xyzm(i);
            let next = pts.get_xyzm(i + 1);
            pt_zm.z = Interpolate::z_get_or_interpolate(pt, &prev, &next);
            pt_zm.m = Interpolate::m_get_or_interpolate(pt, &prev, &next);
        }

        pts1.append_range(pts, 0, i);
        pts1.push(pt_zm);

        pts2.push(pt_zm);
        pts2.append_range(pts, i + 1, pts.len() - 1);

        Ok((gf.create_line_string(pts1)?, gf.create_line_string(pts2)?))
    }

    /// Splits a [`LineString`] into two sections at vertex index `i`
    /// (`SplitLinealAtPoint::splitLineStringAtVertex`).
    pub fn split_line_string_at_vertex(
        ls: &LineString,
        i: usize,
    ) -> GeosResult<(LineString, LineString)> {
        let gf = ls.factory();
        let pts = ls.coordinates_ro();

        if i >= pts.len() {
            return Err(GeosError::illegal_argument(
                "Cannot split LineString at vertex beyond end",
            ));
        }

        let mut pts1 = CoordinateSequence::with_zm(0, pts.has_z(), pts.has_m());
        let mut pts2 = CoordinateSequence::with_zm(0, pts.has_z(), pts.has_m());

        if i > 0 {
            pts1.append_range(pts, 0, i);
        }
        if i + 1 < pts.len() {
            pts2.append_range(pts, i, pts.len() - 1);
        }

        Ok((gf.create_line_string(pts1)?, gf.create_line_string(pts2)?))
    }
}

fn make_curve(gfact: &GeometryFactory, mut curves: Vec<SimpleCurve>) -> GeosResult<Curve> {
    if curves.len() == 1 {
        return Ok(Curve::from(curves.pop().expect("len == 1")));
    }

    curves.retain(|c| !c.is_empty());

    if curves.len() == 1 {
        return Ok(Curve::from(curves.pop().expect("len == 1")));
    }

    Ok(Curve::CompoundCurve(gfact.create_compound_curve(curves)?))
}

// ============================================================================
// GeometrySplitter
// ============================================================================

/// Splits linear, polygonal, curved, or mixed-dimension geometries by a blade
/// geometry consisting of points, lines, curves, and/or polygons
/// (`geos::operation::split::GeometrySplitter`).
#[derive(Debug, Clone, Copy, Default)]
pub struct GeometrySplitter;

impl GeometrySplitter {
    /// Maximum distance between a splitting point and a curve for the point to
    /// split the curve (`GeometrySplitter::POINT_TO_LINE_TOLERANCE`).
    pub const POINT_TO_LINE_TOLERANCE: f64 = 1e-10;

    /// Splits `geom` using `split_geom` as the blade, returning a
    /// `GeometryCollection` containing the resulting split parts
    /// (`GeometrySplitter::split`).
    ///
    /// - `geom` must contain only 1-dimensional (linear/curved) and/or
    ///   2-dimensional (polygonal/surface) elements; puntal inputs return
    ///   [`GeosError::IllegalArgument`].
    /// - `split_geom` may contain any combination of puntal, lineal, and
    ///   polygonal elements; splitting polygonal inputs with puntal blades
    ///   returns [`GeosError::IllegalArgument`].
    /// - Z and M ordinates on `split_geom` are stripped prior to splitting so
    ///   interpolated Z/M values derive solely from `geom`.
    pub fn split(geom: &Geometry, split_geom: &Geometry) -> GeosResult<Geometry> {
        if geom.has_dimension(Dimension::P) {
            return Err(GeosError::illegal_argument(
                "Input geometry must be linear or polygonal.",
            ));
        }

        if geom.is_empty() || split_geom.is_empty() {
            return Ok(geom
                .factory()
                .create_geometry_collection(vec![geom.clone()])
                .into());
        }

        // Strip Z/M from split_geom once so blade coordinates do not contaminate
        // Z/M interpolation on geom.
        let stripped_blade;
        let blade = if split_geom.has_z() || split_geom.has_m() {
            let mut blade_2d = split_geom.clone();
            let mut xform = RemoveCoordinateZM;
            blade_2d.apply_sequence_rw(&mut xform);
            stripped_blade = blade_2d;
            &stripped_blade
        } else {
            split_geom
        };

        Self::split_with_2d_blade(geom, blade)
    }

    fn split_with_2d_blade(geom: &Geometry, split_geom: &Geometry) -> GeosResult<Geometry> {
        let split_by_points_result;
        let to_split = if split_geom.has_dimension(Dimension::P) {
            let res = Self::split_at_points(geom, split_geom)?;
            if split_geom.is_dimension_strict(Dimension::P) {
                return Ok(res);
            }
            split_by_points_result = res;
            &split_by_points_result
        } else {
            geom
        };

        // If our input has mixed areas and lines, split them separately, then recombine.
        if to_split.has_dimension(Dimension::A) && to_split.has_dimension(Dimension::L) {
            let lines: Vec<Geometry> = LinealExtracter::extract(to_split.as_ref())
                .into_iter()
                .map(GeometryRef::to_owned_geometry)
                .collect();
            let linear_input: Geometry = geom.factory().create_geometry_collection(lines).into();
            let linear_output = Self::split_lineal_with_edge(&linear_input, split_geom)?;

            let mut polys = Vec::new();
            extract_areal_geometries(to_split.as_ref(), &mut polys);
            let polygonal_input: Geometry = geom.factory().create_geometry_collection(polys).into();
            let polygonal_output = Self::split_polygonal_with_edge(&polygonal_input, split_geom)?;

            return GeometryCombiner::combine2(linear_output, polygonal_output);
        }

        if to_split.has_dimension(Dimension::A) {
            return Self::split_polygonal_with_edge(to_split, split_geom);
        }

        Self::split_lineal_with_edge(to_split, split_geom)
    }

    fn split_at_points(geom: &Geometry, split_points: &Geometry) -> GeosResult<Geometry> {
        let points = PointExtracter::extract(split_points.as_ref());
        if points.is_empty() {
            return Ok(geom
                .factory()
                .create_geometry_collection(vec![geom.clone()])
                .into());
        }

        let mut current: Option<Geometry> = None;
        for pt in points {
            let src = current.as_ref().unwrap_or(geom);
            current = Some(Self::split_geom_with_point(src.as_ref(), pt)?);
        }

        Ok(current.expect("points is non-empty"))
    }

    fn split_geom_with_point(geom: GeometryRef<'_>, pt: &Point) -> GeosResult<Geometry> {
        match geom {
            GeometryRef::LineString(ls) => {
                Self::split_curve_with_point(CurveRef::LineString(ls), pt)
            }
            GeometryRef::LinearRing(lr) => {
                Self::split_curve_with_point(CurveRef::LinearRing(lr), pt)
            }
            GeometryRef::CircularString(cs) => {
                Self::split_curve_with_point(CurveRef::CircularString(cs), pt)
            }
            GeometryRef::CompoundCurve(cc) => {
                Self::split_curve_with_point(CurveRef::CompoundCurve(cc), pt)
            }
            GeometryRef::Polygon(_) | GeometryRef::MultiPolygon(_) => Err(
                GeosError::illegal_argument("Splitting a Polygon with a point is not supported."),
            ),
            GeometryRef::CurvePolygon(_) => Err(GeosError::illegal_argument(
                "Splitting a CurvePolygon with a point is not supported.",
            )),
            GeometryRef::MultiSurface(ms) => {
                for surface in ms.geometries() {
                    let _ = Self::split_geom_with_point(surface.as_ref().as_geometry_ref(), pt)?;
                }
                Ok(ms.factory().create_empty_geometry_collection().into())
            }
            GeometryRef::MultiLineString(mls) => {
                let mut geoms = Vec::new();
                for ls in mls.geometries() {
                    let transformed = Self::split_curve_with_point(CurveRef::LineString(ls), pt)?;
                    append_non_empty_parts(transformed, &mut geoms);
                }
                Ok(mls.factory().create_geometry_collection(geoms).into())
            }
            GeometryRef::MultiCurve(mc) => {
                let mut geoms = Vec::new();
                for curve in mc.geometries() {
                    let transformed = Self::split_curve_with_point(curve.as_ref(), pt)?;
                    append_non_empty_parts(transformed, &mut geoms);
                }
                Ok(mc.factory().create_geometry_collection(geoms).into())
            }
            GeometryRef::GeometryCollection(gc) => {
                let mut geoms = Vec::new();
                for sub in gc.geometries() {
                    let transformed = Self::split_geom_with_point(sub.as_ref(), pt)?;
                    append_non_empty_parts(transformed, &mut geoms);
                }
                Ok(gc.factory().create_geometry_collection(geoms).into())
            }
            GeometryRef::Point(_) | GeometryRef::MultiPoint(_) => Err(GeosError::illegal_argument(
                "Input geometry must be linear or polygonal.",
            )),
        }
    }

    fn split_curve_with_point(g: CurveRef<'_>, point: &Point) -> GeosResult<Geometry> {
        let factory = g.factory();
        if g.is_empty() {
            return Ok(factory
                .create_geometry_collection(vec![g.as_geometry_ref().to_owned_geometry()])
                .into());
        }

        let mut distance = DistanceOp::from_refs(g.as_geometry_ref(), GeometryRef::Point(point));
        if distance.distance() > Self::POINT_TO_LINE_TOLERANCE {
            return Ok(factory
                .create_geometry_collection(vec![g.as_geometry_ref().to_owned_geometry()])
                .into());
        }

        let nearest_locs = distance.nearest_locations().ok_or_else(|| {
            GeosError::illegal_state("DistanceOp produced no nearest locations for curve/point")
        })?;
        let nearest_loc = nearest_locs[0];
        let seg_idx = nearest_loc.segment_index().ok_or_else(|| {
            GeosError::illegal_state("Nearest location on curve is missing segment index")
        })?;
        let coord = nearest_loc.coordinate();

        let (first, second): (Curve, Curve) = match g {
            CurveRef::CompoundCurve(cc) => {
                let mut split_res = None;
                let target_comp = nearest_loc.geometry_component();
                for (i, sc) in cc.curves().iter().enumerate() {
                    if simple_curve_ref_ptr_eq(sc.as_ref(), target_comp) {
                        split_res = Some(SplitLinealAtPoint::split_compound_curve_at_point(
                            cc, i, seg_idx, &coord,
                        )?);
                        break;
                    }
                }
                split_res.ok_or_else(|| {
                    GeosError::illegal_state(
                        "Nearest component not found in CompoundCurve during point split",
                    )
                })?
            }
            CurveRef::LineString(ls) => {
                let (c1, c2) = SplitLinealAtPoint::split_line_string_at_point(ls, seg_idx, &coord)?;
                (Curve::LineString(c1), Curve::LineString(c2))
            }
            CurveRef::LinearRing(lr) => {
                let (c1, c2) = SplitLinealAtPoint::split_line_string_at_point(
                    lr.as_line_string(),
                    seg_idx,
                    &coord,
                )?;
                (Curve::LineString(c1), Curve::LineString(c2))
            }
            CurveRef::CircularString(cs) => {
                let (c1, c2) =
                    SplitLinealAtPoint::split_circular_string_at_point(cs, seg_idx, &coord)?;
                (Curve::CircularString(c1), Curve::CircularString(c2))
            }
        };

        let mut geoms: Vec<Geometry> = Vec::with_capacity(2);
        if !first.is_empty() {
            geoms.push(first.into());
        }
        if !second.is_empty() {
            geoms.push(second.into());
        }

        Ok(factory.create_geometry_collection(geoms).into())
    }

    fn split_lineal_with_edge(geom: &Geometry, edge: &Geometry) -> GeosResult<Geometry> {
        if !geom.is_dimension_strict(Dimension::L) {
            return Err(GeosError::illegal_argument(
                "Input geometry must be linear or polygonal.",
            ));
        }

        if geom.is_empty() {
            return Ok(geom
                .factory()
                .create_geometry_collection(vec![geom.clone()])
                .into());
        }

        if !geom.has_curved_types() && !edge.has_curved_types() && !IsSimpleOp::check_simple(geom)?
        {
            let inter = heuristic_overlay_binary(geom, edge, OverlayOpCode::Intersection)?;
            let split_points = inter.coordinates();
            if split_points.is_empty() {
                return Ok(geom
                    .factory()
                    .create_geometry_collection(vec![geom.clone()])
                    .into());
            }
            let split_points_geom: Geometry = geom
                .factory()
                .create_multi_point_from_sequence(&split_points)
                .into();
            return Self::split_at_points(geom, &split_points_geom);
        }

        let mut noder = GeometryNoder::with_second(geom, edge);
        noder.set_only_first_geom_edges(true);
        noder.set_preserve_compound_curves(true);

        let noded = noder.get_noded()?;

        // Already a collection type? Convert to a generic GeometryCollection and return.
        let parts = into_collection_elements(noded);
        Ok(geom.factory().create_geometry_collection(parts).into())
    }

    fn split_polygonal_with_edge(geom: &Geometry, edge: &Geometry) -> GeosResult<Geometry> {
        if !geom.is_dimension_strict(Dimension::A) {
            return Err(GeosError::illegal_argument(
                "Input geometry must be polygonal.",
            ));
        }

        let noded = GeometryNoder::node_pair(geom, edge)?;

        let mut polygonizer = Polygonizer::new();
        polygonizer.add(&noded)?;
        let surfaces = polygonizer.get_surfaces()?;

        let use_prepared = !geom.has_curved_types() && !edge.has_curved_types();
        let mut keep: Vec<Geometry> = Vec::new();

        if use_prepared {
            let prep_geom = PreparedGeometryFactory::prepare(geom)?;
            for surface in surfaces {
                let surface_geom: Geometry = surface.into();
                let test_point: Geometry = InteriorPoint::get_interior_point(&surface_geom)?.into();
                if prep_geom.intersects(&test_point)? {
                    keep.push(surface_geom);
                }
            }
        } else {
            for surface in surfaces {
                let surface_geom: Geometry = surface.into();
                let test_point = get_surface_interior_point(&surface_geom)?;
                if let Some(coord) = test_point.coordinate() {
                    if SimplePointInAreaLocator::is_contained(&coord, geom) {
                        keep.push(surface_geom);
                    }
                }
            }
        }

        if keep.is_empty() {
            return geom.factory().create_empty_geometry(
                GeometryTypeId::GeometryCollection,
                geom.has_z(),
                geom.has_m(),
            );
        }

        let result: Geometry = geom.factory().create_geometry_collection(keep).into();

        let input_area = geom.area();
        let result_area = result.area();
        if input_area > 0.0 && (input_area - result_area).abs() / input_area > 1e-6 {
            return Err(GeosError::Generic(
                "Splitting polygonal geometry failed to preserve area".to_string(),
            ));
        }

        Ok(result)
    }
}

// ============================================================================
// Private helpers
// ============================================================================

struct RemoveCoordinateZM;

impl CoordinateSequenceFilter for RemoveCoordinateZM {
    fn filter_rw(&mut self, seq: &mut CoordinateSequence, i: usize) {
        if i == 0 {
            seq.set_zm(false, false);
        }
    }

    fn is_done(&self) -> bool {
        false
    }

    fn is_geometry_changed(&self) -> bool {
        true
    }
}

fn simple_curve_ref_ptr_eq(sc: SimpleCurveRef<'_>, g: GeometryRef<'_>) -> bool {
    match (sc, g) {
        (SimpleCurveRef::LineString(a), GeometryRef::LineString(b)) => std::ptr::eq(a, b),
        (SimpleCurveRef::LinearRing(a), GeometryRef::LinearRing(b)) => std::ptr::eq(a, b),
        (SimpleCurveRef::CircularString(a), GeometryRef::CircularString(b)) => std::ptr::eq(a, b),
        _ => false,
    }
}

fn append_non_empty_parts(geom: Geometry, out: &mut Vec<Geometry>) {
    match geom {
        Geometry::GeometryCollection(gc) => {
            for g in gc.into_geometries() {
                if !g.is_empty() {
                    out.push(g);
                }
            }
        }
        other => {
            if !other.is_empty() {
                out.push(other);
            }
        }
    }
}

fn into_collection_elements(geom: Geometry) -> Vec<Geometry> {
    match geom {
        Geometry::MultiPoint(mp) => mp.into_geometries().into_iter().map(Into::into).collect(),
        Geometry::MultiLineString(mls) => {
            mls.into_geometries().into_iter().map(Into::into).collect()
        }
        Geometry::MultiPolygon(mp) => mp.into_geometries().into_iter().map(Into::into).collect(),
        Geometry::MultiCurve(mc) => mc.into_geometries().into_iter().map(Into::into).collect(),
        Geometry::MultiSurface(ms) => ms.into_geometries().into_iter().map(Into::into).collect(),
        Geometry::GeometryCollection(gc) => gc.into_geometries(),
        atomic => vec![atomic],
    }
}

fn extract_areal_geometries(geom: GeometryRef<'_>, out: &mut Vec<Geometry>) {
    match geom {
        GeometryRef::Polygon(_)
        | GeometryRef::MultiPolygon(_)
        | GeometryRef::CurvePolygon(_)
        | GeometryRef::MultiSurface(_) => {
            out.push(geom.to_owned_geometry());
        }
        GeometryRef::GeometryCollection(gc) => {
            for sub in gc.geometries() {
                extract_areal_geometries(sub.as_ref(), out);
            }
        }
        _ => {}
    }
}

fn get_surface_interior_point(surface: &Geometry) -> GeosResult<Point> {
    if !surface.has_curved_types() {
        return InteriorPoint::get_interior_point(surface);
    }

    let mut rpb = RandomPointsBuilder::new(surface.factory());
    rpb.set_num_points(1);
    rpb.set_extent_geometry(surface)?;
    let mp = rpb.build_geometry()?;
    match mp {
        Geometry::MultiPoint(multi) => {
            if let Some(pt) = multi.into_geometries().into_iter().next() {
                return Ok(pt);
            }
            Ok(surface
                .factory()
                .create_empty_point(surface.has_z(), surface.has_m()))
        }
        _ => Err(GeosError::illegal_state(
            "RandomPointsBuilder did not return a MultiPoint",
        )),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::constants::MATH_PI;
    use crate::core::Coordinate;
    use crate::geom::CurveBuilder;

    fn xy(x: f64, y: f64) -> CoordinateXY {
        CoordinateXY::new(x, y)
    }

    fn make_line(gf: &GeometryFactory, pts: &[(f64, f64)]) -> LineString {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| xy(x, y)).collect();
        gf.create_line_string(CoordinateSequence::from_xy(&coords))
            .unwrap()
    }

    fn make_square(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Geometry {
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
            xy(x0, y0),
            xy(x1, y0),
            xy(x1, y1),
            xy(x0, y1),
            xy(x0, y0),
        ]))
        .unwrap()
        .into()
    }

    #[test]
    fn split_lineal_at_point_linestring_and_zm_interpolation() {
        let gf = GeometryFactory::with_srid(4326);
        let ls = gf
            .create_line_string(CoordinateSequence::from_xyzm(&[
                CoordinateXYZM::new(0.0, 0.0, 10.0, 100.0),
                CoordinateXYZM::new(10.0, 0.0, 20.0, 200.0),
                CoordinateXYZM::new(20.0, 0.0, 40.0, 400.0),
            ]))
            .unwrap();

        // Split at midpoint of segment 0
        let (a, b) = SplitLinealAtPoint::split_line_string_at_point(&ls, 0, &xy(5.0, 0.0)).unwrap();
        assert_eq!(a.num_points(), 2);
        assert_eq!(b.num_points(), 3);
        assert_eq!(a.srid(), 4326);
        assert!((a.coordinates_ro().get_z(1) - 15.0).abs() < 1e-12);
        assert!((a.coordinates_ro().get_m(1) - 150.0).abs() < 1e-12);
        assert!((b.coordinates_ro().get_z(0) - 15.0).abs() < 1e-12);
        assert!((b.coordinates_ro().get_m(0) - 150.0).abs() < 1e-12);

        // Split at start / end vertices yields one empty curve
        let (s0, s1) = SplitLinealAtPoint::split_line_string_at_vertex(&ls, 0).unwrap();
        assert!(s0.is_empty());
        assert_eq!(s1.num_points(), 3);

        let (e0, e1) = SplitLinealAtPoint::split_line_string_at_vertex(&ls, 2).unwrap();
        assert_eq!(e0.num_points(), 3);
        assert!(e1.is_empty());

        // Split at interior vertex via point match
        let (v0, v1) =
            SplitLinealAtPoint::split_line_string_at_point(&ls, 0, &xy(10.0, 0.0)).unwrap();
        assert_eq!(v0.num_points(), 2);
        assert_eq!(v1.num_points(), 2);

        // Out-of-bounds returns IllegalArgument
        assert!(SplitLinealAtPoint::split_line_string_at_point(&ls, 2, &xy(25.0, 0.0)).is_err());
        assert!(SplitLinealAtPoint::split_line_string_at_vertex(&ls, 3).is_err());
    }

    #[test]
    fn split_lineal_at_point_circular_string_and_compound_curve() {
        let gf = GeometryFactory::new();

        // Upper semicircle (0,0) -> (1,1) -> (2,0) with Z
        let cs = gf
            .create_circular_string(CoordinateSequence::from_xyz_explicit(&[
                Coordinate::new_xyz(0.0, 0.0, 0.0),
                Coordinate::new_xyz(1.0, 1.0, 10.0),
                Coordinate::new_xyz(2.0, 0.0, 20.0),
            ]))
            .unwrap();

        // Odd index rejected
        assert!(SplitLinealAtPoint::split_circular_string_at_vertex(&cs, 1).is_err());
        assert!(SplitLinealAtPoint::split_circular_string_at_point(&cs, 1, &xy(1.0, 1.0)).is_err());

        // Split at apex (1,1): two quarter-circles summing to pi
        let (c1, c2) =
            SplitLinealAtPoint::split_circular_string_at_point(&cs, 0, &xy(1.0, 1.0)).unwrap();
        assert_eq!(c1.num_points(), 3);
        assert_eq!(c2.num_points(), 3);
        assert!((c1.length() - MATH_PI / 2.0).abs() < 1e-10);
        assert!((c2.length() - MATH_PI / 2.0).abs() < 1e-10);
        assert!((c1.coordinates_ro().get_z(2) - 10.0).abs() < 1e-10);
        assert!((c1.coordinates_ro().get_z(1) - 5.0).abs() < 1e-10);
        assert!((c2.coordinates_ro().get_z(1) - 15.0).abs() < 1e-10);

        // CompoundCurve: LineString (-2,0)->(0,0) + semicircle (0,0)->(1,1)->(2,0) + LineString (2,0)->(4,0)
        let cc = gf
            .create_compound_curve(vec![
                SimpleCurve::LineString(make_line(&gf, &[(-2.0, 0.0), (0.0, 0.0)])),
                SimpleCurve::CircularString(
                    gf.create_circular_string(CoordinateSequence::from_xy(&[
                        xy(0.0, 0.0),
                        xy(1.0, 1.0),
                        xy(2.0, 0.0),
                    ]))
                    .unwrap(),
                ),
                SimpleCurve::LineString(make_line(&gf, &[(2.0, 0.0), (4.0, 0.0)])),
            ])
            .unwrap();

        // Split at apex (1,1) on component 1 -> two CompoundCurves
        let (cc1, cc2) =
            SplitLinealAtPoint::split_compound_curve_at_point(&cc, 1, 0, &xy(1.0, 1.0)).unwrap();
        assert_eq!(cc1.geometry_type_id(), GeometryTypeId::CompoundCurve);
        assert_eq!(cc2.geometry_type_id(), GeometryTypeId::CompoundCurve);
        assert!((cc1.length() + cc2.length() - cc.length()).abs() < 1e-10);

        // Split at junction (0,0) on component 0 -> LineString + CompoundCurve
        let (j1, j2) =
            SplitLinealAtPoint::split_compound_curve_at_point(&cc, 0, 0, &xy(0.0, 0.0)).unwrap();
        assert_eq!(j1.geometry_type_id(), GeometryTypeId::LineString);
        assert_eq!(j2.geometry_type_id(), GeometryTypeId::CompoundCurve);
        assert!((j1.length() + j2.length() - cc.length()).abs() < 1e-10);
    }

    #[test]
    fn split_lineal_by_points_lines_non_simple_and_blade_zm_stripping() {
        let gf = GeometryFactory::with_srid(3857);

        // LineString with Z split by 3D point whose Z differs (blade Z must be ignored)
        let line_z: Geometry = gf
            .create_line_string(CoordinateSequence::from_xyz_explicit(&[
                Coordinate::new_xyz(0.0, 0.0, 10.0),
                Coordinate::new_xyz(10.0, 0.0, 30.0),
            ]))
            .unwrap()
            .into();
        let blade_pt_z: Geometry = gf
            .create_point_xyz(Coordinate::new_xyz(5.0, 0.0, 999.0))
            .into();
        let split_z = GeometrySplitter::split(&line_z, &blade_pt_z).unwrap();
        assert_eq!(
            split_z.geometry_type_id(),
            GeometryTypeId::GeometryCollection
        );
        assert_eq!(split_z.num_geometries(), 2);
        assert_eq!(split_z.srid(), 3857);
        let p0 = split_z.geometry_n(0).unwrap();
        assert!((p0.coordinates().get_z(1) - 20.0).abs() < 1e-12);

        // Point within POINT_TO_LINE_TOLERANCE splits; point outside does not
        let line: Geometry = make_line(&gf, &[(0.0, 0.0), (10.0, 0.0)]).into();
        let near_pt: Geometry = gf.create_point_xy(xy(5.0, 1e-11)).into();
        let far_pt: Geometry = gf.create_point_xy(xy(5.0, 1e-6)).into();
        assert_eq!(
            GeometrySplitter::split(&line, &near_pt)
                .unwrap()
                .num_geometries(),
            2
        );
        assert_eq!(
            GeometrySplitter::split(&line, &far_pt)
                .unwrap()
                .num_geometries(),
            1
        );

        // MultiPoint splitting a LineString into 3 parts
        let mp: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(xy(3.0, 0.0)),
                gf.create_point_xy(xy(7.0, 0.0)),
            ])
            .into();
        let split_mp = GeometrySplitter::split(&line, &mp).unwrap();
        assert_eq!(split_mp.num_geometries(), 3);
        assert!((split_mp.length() - 10.0).abs() < 1e-12);

        // Self-intersecting (non-simple) figure-8 LineString split by a vertical line
        // crossing only one arm must NOT split at the self-intersection (5,5)
        let figure8: Geometry =
            make_line(&gf, &[(0.0, 0.0), (10.0, 10.0), (10.0, 0.0), (0.0, 10.0)]).into();
        let blade: Geometry = make_line(&gf, &[(2.0, -5.0), (2.0, 5.0)]).into();
        let split_f8 = GeometrySplitter::split(&figure8, &blade).unwrap();
        assert_eq!(split_f8.num_geometries(), 2);
        assert!((split_f8.length() - figure8.length()).abs() < 1e-10);

        // Non-simple line with disjoint blade returns unchanged 1-element GeometryCollection
        let disjoint_blade: Geometry = make_line(&gf, &[(50.0, 0.0), (50.0, 10.0)]).into();
        let split_disjoint = GeometrySplitter::split(&figure8, &disjoint_blade).unwrap();
        assert_eq!(split_disjoint.num_geometries(), 1);

        // Mixed blade (Point + LineString) splitting a LineString into 3 pieces
        let mixed_blade: Geometry = gf
            .create_geometry_collection(vec![
                gf.create_point_xy(xy(2.0, 0.0)).into(),
                make_line(&gf, &[(7.0, -2.0), (7.0, 2.0)]).into(),
            ])
            .into();
        let split_mixed_blade = GeometrySplitter::split(&line, &mixed_blade).unwrap();
        assert_eq!(split_mixed_blade.num_geometries(), 3);
        assert!((split_mixed_blade.length() - 10.0).abs() < 1e-12);

        // MultiLineString split by Point and by Polygon blade
        let mls: Geometry = gf
            .create_multi_line_string(vec![
                make_line(&gf, &[(0.0, 0.0), (10.0, 0.0)]),
                make_line(&gf, &[(0.0, 5.0), (10.0, 5.0)]),
            ])
            .into();
        let pt_on_first: Geometry = gf.create_point_xy(xy(4.0, 0.0)).into();
        let split_mls_pt = GeometrySplitter::split(&mls, &pt_on_first).unwrap();
        assert_eq!(split_mls_pt.num_geometries(), 3);

        let poly_blade = make_square(&gf, 2.0, -1.0, 8.0, 6.0);
        let split_mls_poly = GeometrySplitter::split(&mls, &poly_blade).unwrap();
        assert_eq!(split_mls_poly.num_geometries(), 6);
        assert!((split_mls_poly.length() - 20.0).abs() < 1e-12);
    }

    #[test]
    fn split_polygonal_with_holes_multipolygon_and_mixed_collection() {
        let gf = GeometryFactory::with_srid(4326);

        // Square with a hole [0,10]^2 minus [3,7]^2 -> area = 100 - 16 = 84
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                xy(0.0, 0.0),
                xy(10.0, 0.0),
                xy(10.0, 10.0),
                xy(0.0, 10.0),
                xy(0.0, 0.0),
            ]))
            .unwrap();
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                xy(3.0, 3.0),
                xy(7.0, 3.0),
                xy(7.0, 7.0),
                xy(3.0, 7.0),
                xy(3.0, 3.0),
            ]))
            .unwrap();
        let donut: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();

        // Vertical blade x = 5 splits donut into two symmetric C-shaped polygons of area 42 each
        let blade: Geometry = make_line(&gf, &[(5.0, -2.0), (5.0, 12.0)]).into();
        let split_donut = GeometrySplitter::split(&donut, &blade).unwrap();
        assert_eq!(
            split_donut.geometry_type_id(),
            GeometryTypeId::GeometryCollection
        );
        assert_eq!(split_donut.num_geometries(), 2);
        assert_eq!(split_donut.srid(), 4326);
        assert!((split_donut.area() - 84.0).abs() < 1e-10);

        // Mixed GeometryCollection (LineString + Polygon) split by vertical blade x = 5
        let sq = make_square(&gf, 0.0, 0.0, 10.0, 10.0);
        let seg: Geometry = make_line(&gf, &[(0.0, 15.0), (10.0, 15.0)]).into();
        let mixed: Geometry = gf.create_geometry_collection(vec![seg, sq]).into();
        let blade_tall: Geometry = make_line(&gf, &[(5.0, -2.0), (5.0, 20.0)]).into();
        let split_mixed = GeometrySplitter::split(&mixed, &blade_tall).unwrap();
        assert_eq!(split_mixed.num_geometries(), 4);
        assert!((split_mixed.area() - 100.0).abs() < 1e-10);
        assert!((split_mixed.length() - (10.0 + 60.0)).abs() < 1e-10);
    }

    #[test]
    fn split_curved_geometries_and_error_cases() {
        let gf = GeometryFactory::new();

        // Split CompoundCurve by Point and by LineString blade
        let cc: Geometry = gf
            .create_compound_curve(vec![
                SimpleCurve::LineString(make_line(&gf, &[(-2.0, 0.0), (0.0, 0.0)])),
                SimpleCurve::CircularString(
                    gf.create_circular_string(CoordinateSequence::from_xy(&[
                        xy(0.0, 0.0),
                        xy(1.0, 1.0),
                        xy(2.0, 0.0),
                    ]))
                    .unwrap(),
                ),
                SimpleCurve::LineString(make_line(&gf, &[(2.0, 0.0), (4.0, 0.0)])),
            ])
            .unwrap()
            .into();

        let pt_apex: Geometry = gf.create_point_xy(xy(1.0, 1.0)).into();
        let split_cc_pt = GeometrySplitter::split(&cc, &pt_apex).unwrap();
        assert_eq!(split_cc_pt.num_geometries(), 2);
        assert!((split_cc_pt.length() - cc.length()).abs() < 1e-10);

        let blade_cc: Geometry = make_line(&gf, &[(1.0, -2.0), (1.0, 3.0)]).into();
        let split_cc_line = GeometrySplitter::split(&cc, &blade_cc).unwrap();
        assert_eq!(split_cc_line.num_geometries(), 2);
        assert!((split_cc_line.length() - cc.length()).abs() < 1e-10);

        // Split D-shaped CurvePolygon (chord (0,0)-(0,2) + semicircle (0,2)-(1,1)-(0,0))
        // by horizontal blade y = 1 into two quarter-circles (total area = pi/2)
        let mut cb = CurveBuilder::new(gf, false, false);
        cb.add_sequence(
            &CoordinateSequence::from_xy(&[xy(0.0, 2.0), xy(1.0, 1.0), xy(0.0, 0.0)]),
            true,
        );
        cb.close_ring();
        let d_poly: Geometry = gf
            .create_curve_polygon_shell(cb.into_geometry().unwrap())
            .unwrap()
            .into();
        let horiz_blade: Geometry = make_line(&gf, &[(-1.0, 1.0), (2.0, 1.0)]).into();
        let split_cp = GeometrySplitter::split(&d_poly, &horiz_blade).unwrap();
        assert_eq!(split_cp.num_geometries(), 2);
        assert!((split_cp.area() - MATH_PI / 2.0).abs() < 1e-9);

        // Empty input or empty blade wraps input unchanged
        let empty_ls: Geometry = gf.create_empty_line_string(false, false).into();
        let res_empty = GeometrySplitter::split(&d_poly, &empty_ls).unwrap();
        assert_eq!(res_empty.num_geometries(), 1);
        assert!((res_empty.area() - MATH_PI / 2.0).abs() < 1e-9);

        // Error cases: puntal input, splitting Polygon/CurvePolygon with a Point
        let pt: Geometry = gf.create_point_xy(xy(0.5, 1.0)).into();
        let sq = make_square(&gf, 0.0, 0.0, 10.0, 10.0);
        assert!(matches!(
            GeometrySplitter::split(&pt, &horiz_blade),
            Err(GeosError::IllegalArgument(_))
        ));
        assert!(matches!(
            GeometrySplitter::split(&sq, &pt),
            Err(GeosError::IllegalArgument(_))
        ));
        assert!(matches!(
            GeometrySplitter::split(&d_poly, &pt),
            Err(GeosError::IllegalArgument(_))
        ));
    }

    #[test]
    fn split_multithreaded_determinism() {
        let gf = GeometryFactory::with_srid(4326);
        let sq = make_square(&gf, 0.0, 0.0, 10.0, 10.0);
        let grid_blade: Geometry = gf
            .create_multi_line_string(vec![
                make_line(&gf, &[(5.0, -1.0), (5.0, 11.0)]),
                make_line(&gf, &[(-1.0, 5.0), (11.0, 5.0)]),
            ])
            .into();

        let run_once = || {
            let mut out = GeometrySplitter::split(&sq, &grid_blade).unwrap();
            out.normalize();
            (out.num_geometries(), out.area(), out.coordinates())
        };

        let baseline = run_once();
        assert_eq!(baseline.0, 4);
        assert!((baseline.1 - 100.0).abs() < 1e-10);

        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run_once)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }
}
