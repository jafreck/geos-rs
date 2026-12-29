//! Robust OverlayNG driver and NG unary union:
//! - [`OverlayNGRobust`] & [`SRUnionStrategy`] (`OverlayNGRobust.h` / `OverlayNGRobust.cpp`)
//! - [`UnaryUnionNG`] & [`NGUnionStrategy`] (`UnaryUnionNG.h` / `UnaryUnionNG.cpp`)

use std::collections::BTreeMap;

use crate::algorithm::PointLocator;
use crate::core::{CoordKey2D, GeosError, GeosResult, Location, PrecisionModel};
use crate::geom::{Geometry, GeometryCombiner, GeometryFactory, GeometryRef, Point, Surface};
use crate::index::TemplateSTRtree;
use crate::noding::SnappingNoder;

use crate::overlay::heuristic::heuristic_overlay_binary;

use super::engine::OverlayNG;
use super::label::OverlayOpCode;
use super::util::{OverlayUtil, PrecisionUtil};

// ============================================================================
// Union strategy trait & NG strategies
// ============================================================================

/// Binary union strategy used by [`OverlayNGRobust::unary_union`] and
/// [`UnaryUnionNG`] (mirrors `geos::operation::geounion::UnionStrategy`).
pub trait OverlayUnionStrategy {
    /// Computes the union of `g0` and `g1`.
    fn union(&self, g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry>;

    /// Returns `true` if this strategy operates in floating (full) precision.
    fn is_floating_precision(&self) -> bool;
}

/// Robust floating-precision union strategy used by [`OverlayNGRobust::unary_union`]
/// (`OverlayNGRobust::SRUnionStrategy`).
#[derive(Debug, Clone, Copy, Default)]
pub struct SRUnionStrategy;

impl OverlayUnionStrategy for SRUnionStrategy {
    #[inline]
    fn union(&self, g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry> {
        OverlayNGRobust::overlay(g0, g1, OverlayOpCode::Union)
    }

    #[inline]
    fn is_floating_precision(&self) -> bool {
        true
    }
}

/// Precision-model-parameterized OverlayNG union strategy used by [`UnaryUnionNG`]
/// (`UnaryUnionNG::NGUnionStrategy`).
#[derive(Debug, Clone, Copy)]
pub struct NGUnionStrategy {
    pm: PrecisionModel,
}

impl NGUnionStrategy {
    /// Creates an `NGUnionStrategy` using `pm`.
    #[inline]
    pub const fn new(pm: PrecisionModel) -> Self {
        Self { pm }
    }

    /// Returns the configured [`PrecisionModel`].
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        &self.pm
    }
}

impl OverlayUnionStrategy for NGUnionStrategy {
    #[inline]
    fn union(&self, g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry> {
        OverlayNG::overlay_with_pm(g0, g1, OverlayOpCode::Union, Some(&self.pm))
    }

    #[inline]
    fn is_floating_precision(&self) -> bool {
        OverlayUtil::is_floating(Some(&self.pm))
    }
}

// ============================================================================
// OverlayNGRobust
// ============================================================================

/// Performs an OverlayNG operation with progressive robustness fallbacks
/// (`geos::operation::overlayng::OverlayNGRobust`):
/// 1. Fixed precision model directly if `geom0` is non-floating.
/// 2. Floating-precision validated [`OverlayNG`].
/// 3. [`SnappingNoder`] with heuristic snap tolerance (plus self-snapping),
///    scaling tolerance by 10x up to [`Self::NUM_SNAP_TRIES`] iterations.
/// 4. Snap-rounding with a safe heuristic scale factor from [`PrecisionUtil::safe_scale`].
pub struct OverlayNGRobust;

impl OverlayNGRobust {
    /// Number of snapping tolerance escalation attempts (`5`).
    pub const NUM_SNAP_TRIES: usize = 5;

    /// Divisor converting coordinate magnitude to initial snap tolerance (`1e12`).
    pub const SNAP_TOL_FACTOR: f64 = 1e12;

    /// Computes robust `Intersection` (`OverlayNGRobust::Intersection`).
    #[inline]
    pub fn intersection(g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry> {
        Self::overlay(g0, g1, OverlayOpCode::Intersection)
    }

    /// Computes robust binary `Union` (`OverlayNGRobust::Union(g0, g1)`).
    #[inline]
    pub fn union(g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry> {
        Self::overlay(g0, g1, OverlayOpCode::Union)
    }

    /// Computes robust `Difference` (`OverlayNGRobust::Difference`).
    #[inline]
    pub fn difference(g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry> {
        Self::overlay(g0, g1, OverlayOpCode::Difference)
    }

    /// Computes robust `SymDifference` (`OverlayNGRobust::SymDifference`).
    #[inline]
    pub fn sym_difference(g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry> {
        Self::overlay(g0, g1, OverlayOpCode::SymDifference)
    }

    /// Computes robust unary union of `geom` (`OverlayNGRobust::Union(const Geometry*)`).
    #[inline]
    pub fn unary_union(geom: &Geometry) -> GeosResult<Geometry> {
        unary_union_with_strategy(geom, &SRUnionStrategy)
    }

    /// Computes a robust overlay operation (`OverlayNGRobust::Overlay`).
    pub fn overlay(
        geom0: &Geometry,
        geom1: &Geometry,
        op_code: OverlayOpCode,
    ) -> GeosResult<Geometry> {
        // Non-floating precision model runs snap-rounding directly
        if !geom0.precision_model().is_floating() {
            return OverlayNG::overlay_with_pm(
                geom0,
                geom1,
                op_code,
                Some(geom0.precision_model()),
            );
        }

        // First try fast floating-precision overlay (with noding validation)
        let pm_float = PrecisionModel::floating();
        let ex_original = match OverlayNG::overlay_with_pm(geom0, geom1, op_code, Some(&pm_float)) {
            Ok(result) => return Ok(result),
            Err(ex) => {
                if geom0.has_curved_components() || geom1.has_curved_components() {
                    // Snapping strategies do not support curved geometries
                    return Err(ex);
                }
                ex
            }
        };

        // Retry using snapping noding with escalating tolerances
        if let Some(result) = Self::overlay_snap_tries(geom0, geom1, op_code)? {
            return Ok(result);
        }

        // Final fallback: snap-rounding with a heuristic safe scale factor
        if let Some(result) = Self::overlay_sr(geom0, geom1, op_code)? {
            return Ok(result);
        }

        Err(ex_original)
    }

    /// Attempts overlay with [`SnappingNoder`] over [`Self::NUM_SNAP_TRIES`]
    /// escalating tolerances (`OverlayNGRobust::overlaySnapTries`).
    pub fn overlay_snap_tries(
        geom0: &Geometry,
        geom1: &Geometry,
        op_code: OverlayOpCode,
    ) -> GeosResult<Option<Geometry>> {
        let mut snap_tol = Self::snap_tolerance(geom0, geom1);

        for _ in 0..Self::NUM_SNAP_TRIES {
            if let Some(result) = Self::overlay_snapping(geom0, geom1, op_code, snap_tol)? {
                return Ok(Some(result));
            }
            if let Some(result) = Self::overlay_snap_both(geom0, geom1, op_code, snap_tol)? {
                return Ok(Some(result));
            }
            snap_tol *= 10.0;
        }

        Ok(None)
    }

    fn overlay_snapping(
        geom0: &Geometry,
        geom1: &Geometry,
        op_code: OverlayOpCode,
        snap_tol: f64,
    ) -> GeosResult<Option<Geometry>> {
        match Self::overlay_snap_tol(geom0, geom1, op_code, snap_tol) {
            Ok(res) => Ok(Some(res)),
            Err(GeosError::Topology { .. }) => Ok(None),
            Err(other) => Err(other),
        }
    }

    fn overlay_snap_both(
        geom0: &Geometry,
        geom1: &Geometry,
        op_code: OverlayOpCode,
        snap_tol: f64,
    ) -> GeosResult<Option<Geometry>> {
        let attempt = || -> GeosResult<Geometry> {
            let snap0 = Self::snap_self(geom0, snap_tol)?;
            let snap1 = Self::snap_self(geom1, snap_tol)?;
            Self::overlay_snap_tol(&snap0, &snap1, op_code, snap_tol)
        };
        match attempt() {
            Ok(res) => Ok(Some(res)),
            Err(GeosError::Topology { .. }) => Ok(None),
            Err(other) => Err(other),
        }
    }

    fn snap_self(geom: &Geometry, snap_tol: f64) -> GeosResult<Geometry> {
        let mut snap_noder = SnappingNoder::new(snap_tol);
        let mut ov = OverlayNG::for_union(geom, None);
        ov.set_noder(&mut snap_noder);
        ov.set_strict_mode(true);
        ov.get_result()
    }

    fn overlay_snap_tol(
        geom0: &Geometry,
        geom1: &Geometry,
        op_code: OverlayOpCode,
        snap_tol: f64,
    ) -> GeosResult<Geometry> {
        let mut snap_noder = SnappingNoder::new(snap_tol);
        OverlayNG::overlay_with_noder(geom0, geom1, op_code, &mut snap_noder)
    }

    /// Computes the heuristic initial snap tolerance for overlaying `geom0` and `geom1`
    /// (`OverlayNGRobust::snapTolerance`).
    #[inline]
    pub fn snap_tolerance(geom0: &Geometry, geom1: &Geometry) -> f64 {
        let tol0 = Self::snap_tolerance_single(geom0);
        let tol1 = Self::snap_tolerance_single(geom1);
        tol0.max(tol1)
    }

    #[inline]
    fn snap_tolerance_single(geom: &Geometry) -> f64 {
        Self::ordinate_magnitude(geom) / Self::SNAP_TOL_FACTOR
    }

    fn ordinate_magnitude(geom: &Geometry) -> f64 {
        if geom.is_empty() {
            return 0.0;
        }
        let env = geom.envelope_internal();
        let mag_max = env.max_x().abs().max(env.max_y().abs());
        let mag_min = env.min_x().abs().max(env.min_y().abs());
        mag_max.max(mag_min)
    }

    fn overlay_sr(
        geom0: &Geometry,
        geom1: &Geometry,
        op_code: OverlayOpCode,
    ) -> GeosResult<Option<Geometry>> {
        let scale_safe = PrecisionUtil::safe_scale(geom0, Some(geom1));
        let pm_safe = PrecisionModel::fixed(scale_safe);
        match OverlayNG::overlay_with_pm(geom0, geom1, op_code, Some(&pm_safe)) {
            Ok(res) => Ok(Some(res)),
            Err(GeosError::Topology { .. }) => Ok(None),
            Err(other) => Err(other),
        }
    }
}

// ============================================================================
// UnaryUnionNG
// ============================================================================

/// Unions a geometry or collection using [`OverlayNG`] with an explicit or
/// automatically determined robust [`PrecisionModel`]
/// (`geos::operation::overlayng::UnaryUnionNG`).
pub struct UnaryUnionNG;

impl UnaryUnionNG {
    /// Unions `geom` using the supplied precision model `pm`
    /// (`UnaryUnionNG::Union(geom, pm)`).
    #[inline]
    pub fn union_with_pm(geom: &Geometry, pm: &PrecisionModel) -> GeosResult<Geometry> {
        let strategy = NGUnionStrategy::new(*pm);
        unary_union_with_strategy(geom, &strategy)
    }

    /// Unions `geom` using a precision model chosen by [`PrecisionUtil::robust_pm`]
    /// (`UnaryUnionNG::Union(geom)`).
    #[inline]
    pub fn union(geom: &Geometry) -> GeosResult<Geometry> {
        let pm = PrecisionUtil::robust_pm(geom, None);
        Self::union_with_pm(geom, &pm)
    }
}

// ============================================================================
// Cascaded / Unary Union Engine (UnaryUnionOp + CascadedPolygonUnion + PointGeometryUnion)
// ============================================================================

pub(crate) fn unary_union_with_strategy(
    geom: &Geometry,
    strategy: &dyn OverlayUnionStrategy,
) -> GeosResult<Geometry> {
    let gf = geom.factory();
    let mut polygons = Vec::new();
    let mut lines = Vec::new();
    let mut points = Vec::new();
    extract_by_dimension(geom.as_ref(), &mut polygons, &mut lines, &mut points);

    let union_points = if !points.is_empty() {
        let pt_geom = gf.build_geometry(points)?;
        let empty: Geometry = gf.create_empty_geometry_collection().into();
        Some(strategy.union(&pt_geom, &empty)?)
    } else {
        None
    };

    let union_lines = if !lines.is_empty() {
        let combined_lines = gf.build_geometry(lines)?;
        let empty: Geometry = gf.create_empty_geometry_collection().into();
        Some(strategy.union(&combined_lines, &empty)?)
    } else {
        None
    };

    let union_polygons = if !polygons.is_empty() {
        cascaded_polygon_union(&polygons, strategy)?
    } else {
        None
    };

    let union_la = match (union_lines, union_polygons) {
        (None, None) => None,
        (Some(l), None) => Some(l),
        (None, Some(p)) => Some(p),
        (Some(l), Some(p)) => Some(heuristic_overlay_binary(&l, &p, OverlayOpCode::Union)?),
    };

    let result = match (union_points, union_la) {
        (None, None) => gf.create_empty_geometry_collection().into(),
        (Some(pts), None) => pts,
        (None, Some(la)) => la,
        (Some(pts), Some(la)) => point_geometry_union(&pts, &la, &gf)?,
    };

    Ok(result)
}

fn extract_by_dimension(
    geom: GeometryRef<'_>,
    polygons: &mut Vec<Geometry>,
    lines: &mut Vec<Geometry>,
    points: &mut Vec<Geometry>,
) {
    match geom {
        GeometryRef::Polygon(p) => polygons.push(Geometry::Polygon(p.clone())),
        GeometryRef::CurvePolygon(cp) => polygons.push(Geometry::CurvePolygon(cp.clone())),
        GeometryRef::LineString(ls) => lines.push(Geometry::LineString(ls.clone())),
        GeometryRef::LinearRing(lr) => lines.push(Geometry::LinearRing(lr.clone())),
        GeometryRef::CircularString(cs) => lines.push(Geometry::CircularString(cs.clone())),
        GeometryRef::CompoundCurve(cc) => lines.push(Geometry::CompoundCurve(cc.clone())),
        GeometryRef::Point(pt) => points.push(Geometry::Point(pt.clone())),
        GeometryRef::MultiPoint(_)
        | GeometryRef::MultiLineString(_)
        | GeometryRef::MultiPolygon(_)
        | GeometryRef::MultiCurve(_)
        | GeometryRef::MultiSurface(_)
        | GeometryRef::GeometryCollection(_) => {
            for i in 0..geom.num_geometries() {
                if let Some(sub) = geom.geometry_n(i) {
                    extract_by_dimension(sub, polygons, lines, points);
                }
            }
        }
    }
}

fn cascaded_polygon_union(
    polygons: &[Geometry],
    strategy: &dyn OverlayUnionStrategy,
) -> GeosResult<Option<Geometry>> {
    if polygons.is_empty() {
        return Ok(None);
    }

    let mut index = TemplateSTRtree::<usize>::with_capacities(10, polygons.len())?;
    for (i, poly) in polygons.iter().enumerate() {
        index.insert(poly.envelope_internal(), i);
    }
    let ordered: Vec<usize> = index.items().copied().collect();
    if ordered.is_empty() {
        return Ok(None);
    }

    binary_union(polygons, &ordered, strategy)
}

fn binary_union(
    polygons: &[Geometry],
    indices: &[usize],
    strategy: &dyn OverlayUnionStrategy,
) -> GeosResult<Option<Geometry>> {
    match indices.len() {
        0 => Ok(None),
        1 => Ok(Some(polygons[indices[0]].clone())),
        2 => {
            let ug = strategy.union(&polygons[indices[0]], &polygons[indices[1]])?;
            Ok(Some(restrict_to_surfaces(ug)?))
        }
        n => {
            let mid = n / 2;
            let g0 = binary_union(polygons, &indices[..mid], strategy)?;
            let g1 = binary_union(polygons, &indices[mid..], strategy)?;
            match (g0, g1) {
                (None, None) => Ok(None),
                (Some(a), None) => Ok(Some(a)),
                (None, Some(b)) => Ok(Some(b)),
                (Some(a), Some(b)) => {
                    let ug = strategy.union(&a, &b)?;
                    Ok(Some(restrict_to_surfaces(ug)?))
                }
            }
        }
    }
}

fn restrict_to_surfaces(g: Geometry) -> GeosResult<Geometry> {
    if g.is_polygonal() {
        return Ok(g);
    }

    let gf = g.factory();
    let coord_dim = g.coordinate_dimension() as usize;

    if let Geometry::GeometryCollection(gc) = g {
        let mut surfaces = Vec::new();
        let mut has_curves = false;
        collect_surfaces(
            GeometryRef::GeometryCollection(&gc),
            &mut surfaces,
            &mut has_curves,
        );

        if has_curves {
            Ok(Geometry::MultiSurface(gf.create_multi_surface(surfaces)))
        } else {
            let polys = surfaces
                .into_iter()
                .filter_map(|s| match s {
                    Surface::Polygon(p) => Some(p),
                    Surface::CurvePolygon(_) => None,
                })
                .collect();
            Ok(Geometry::MultiPolygon(gf.create_multi_polygon(polys)))
        }
    } else {
        Ok(Geometry::Polygon(gf.create_polygon_with_dim(coord_dim)?))
    }
}

fn collect_surfaces(geom: GeometryRef<'_>, out: &mut Vec<Surface>, has_curves: &mut bool) {
    match geom {
        GeometryRef::Polygon(p) => out.push(Surface::Polygon(p.clone())),
        GeometryRef::CurvePolygon(cp) => {
            *has_curves = true;
            out.push(Surface::CurvePolygon(cp.clone()));
        }
        GeometryRef::MultiPolygon(_)
        | GeometryRef::MultiSurface(_)
        | GeometryRef::GeometryCollection(_) => {
            for i in 0..geom.num_geometries() {
                if let Some(sub) = geom.geometry_n(i) {
                    collect_surfaces(sub, out, has_curves);
                }
            }
        }
        _ => {}
    }
}

fn point_geometry_union(
    point_geom: &Geometry,
    other_geom: &Geometry,
    gf: &GeometryFactory,
) -> GeosResult<Geometry> {
    let locator = PointLocator::new();
    let mut exterior_points: BTreeMap<CoordKey2D, Point> = BTreeMap::new();

    for i in 0..point_geom.num_geometries() {
        let Some(GeometryRef::Point(pt)) = point_geom.geometry_n(i) else {
            continue;
        };
        if pt.is_empty() {
            continue;
        }
        if let Some(coord) = pt.coordinate() {
            if locator.locate(&coord, other_geom) == Location::Exterior {
                let key = CoordKey2D::from_coord(&coord);
                exterior_points.entry(key).or_insert_with(|| pt.clone());
            }
        }
    }

    if exterior_points.is_empty() {
        return Ok(other_geom.clone());
    }

    let pts: Vec<Point> = exterior_points.into_values().collect();
    let pt_comp = gf.build_geometry_from_points(pts);
    GeometryCombiner::combine2(pt_comp, other_geom.clone())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::GeometryTypeId;

    fn square(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Geometry {
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
            CoordinateXY::new(x0, y0),
            CoordinateXY::new(x0, y1),
            CoordinateXY::new(x1, y1),
            CoordinateXY::new(x1, y0),
            CoordinateXY::new(x0, y0),
        ]))
        .unwrap()
        .into()
    }

    #[test]
    fn overlay_ng_robust_binary_and_cascaded_unary_union() {
        let gf = GeometryFactory::new();
        let mut polys = Vec::new();
        // 5x5 grid of unit squares => total area 25
        for ix in 0..5 {
            for iy in 0..5 {
                let x = ix as f64;
                let y = iy as f64;
                polys.push(
                    gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                        CoordinateXY::new(x, y),
                        CoordinateXY::new(x, y + 1.0),
                        CoordinateXY::new(x + 1.0, y + 1.0),
                        CoordinateXY::new(x + 1.0, y),
                        CoordinateXY::new(x, y),
                    ]))
                    .unwrap(),
                );
            }
        }
        let mp: Geometry = gf.create_multi_polygon(polys).into();

        let u_robust = OverlayNGRobust::unary_union(&mp).unwrap();
        assert_eq!(u_robust.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((u_robust.area() - 25.0).abs() < 1e-12);

        let u_ng = UnaryUnionNG::union(&mp).unwrap();
        assert_eq!(u_ng.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((u_ng.area() - 25.0).abs() < 1e-12);
    }

    #[test]
    fn overlay_ng_robust_snap_tolerance_and_fixed_pm() {
        let gf = GeometryFactory::new();
        let a = square(&gf, 0.0, 0.0, 1000.0, 1000.0);
        let b = square(&gf, 500.0, 500.0, 1500.0, 1500.0);
        assert!((OverlayNGRobust::snap_tolerance(&a, &b) - 1500.0 / 1e12).abs() < 1e-20);

        let res = OverlayNGRobust::intersection(&a, &b).unwrap();
        assert!((res.area() - 250_000.0).abs() < 1e-9);

        // Non-floating precision model goes straight to snap-rounding
        let pm = PrecisionModel::fixed(1.0);
        let gf_fixed = GeometryFactory::with_precision_model(pm);
        let f0 = square(&gf_fixed, 0.1, 0.1, 10.2, 10.2);
        let f1 = square(&gf_fixed, 5.1, 5.1, 15.2, 15.2);
        let f_inter = OverlayNGRobust::intersection(&f0, &f1).unwrap();
        assert!((f_inter.area() - 25.0).abs() < 1e-12);
    }

    #[test]
    fn unary_union_heterogeneous_collection_merges_points_lines_polygons() {
        let gf = GeometryFactory::new();
        let poly = square(&gf, 0.0, 0.0, 10.0, 10.0);
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 5.0),
                CoordinateXY::new(20.0, 5.0),
            ]))
            .unwrap()
            .into();
        let pt_in: Geometry = gf.create_point_xy(CoordinateXY::new(2.0, 2.0)).into();
        let pt_out: Geometry = gf.create_point_xy(CoordinateXY::new(30.0, 30.0)).into();
        let pt_out_dup: Geometry = gf.create_point_xy(CoordinateXY::new(30.0, 30.0)).into();

        let gc: Geometry = gf
            .create_geometry_collection(vec![poly, line, pt_in, pt_out, pt_out_dup])
            .into();
        let u = OverlayNGRobust::unary_union(&gc).unwrap();
        assert_eq!(u.geometry_type_id(), GeometryTypeId::GeometryCollection);
        // Should contain: exterior point (30,30), exterior line (10,5)-(20,5), polygon [0..10]^2
        assert_eq!(u.num_geometries(), 3);
        assert!((u.area() - 100.0).abs() < 1e-12);
    }

    #[test]
    fn multithreaded_overlayng_robust_determinism() {
        let run = || -> (f64, f64, f64, usize) {
            let gf = GeometryFactory::new();
            let a = square(&gf, 0.0, 0.0, 10.0, 10.0);
            let b = square(&gf, 3.5, 4.5, 14.25, 12.75);
            let inter = OverlayNGRobust::intersection(&a, &b).unwrap();
            let diff = OverlayNGRobust::difference(&a, &b).unwrap();
            let sym = OverlayNGRobust::sym_difference(&a, &b).unwrap();
            let mp: Geometry = gf
                .create_multi_polygon(vec![
                    a.as_polygon().unwrap().clone(),
                    b.as_polygon().unwrap().clone(),
                ])
                .into();
            let u = UnaryUnionNG::union(&mp).unwrap();
            (inter.area(), diff.area(), sym.area(), u.num_points())
        };

        let baseline = run();
        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }
}
