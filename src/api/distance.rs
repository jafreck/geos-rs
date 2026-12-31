//! Distance, nearest points, discrete Hausdorff / Fréchet distance, and linear
//! referencing facades (`GEOSDistance`, `GEOSDistanceWithin`, `GEOSDistanceIndexed`,
//! `GEOSNearestPoints`, `GEOSHausdorffDistance*`, `GEOSFrechetDistance*`,
//! `GEOSProject`, `GEOSProjectNormalized`, `GEOSInterpolate`, `GEOSInterpolateNormalized`,
//! `GEOSLineSubstring`).
//!
//! Mirrors the corresponding C-API (`capi/geos_ts_c.cpp`) and `geos::geom::Geometry`
//! measurement operations in 100% safe, stateless Rust with `Result` error handling.

use crate::core::{Coordinate, CoordinateSequence, CoordinateXY, GeosError, GeosResult};
use crate::geom::Geometry;

use crate::algorithm::{
    DiscreteFrechetDistance, DiscreteHausdorffDistance, DistanceOp, IndexedFacetDistance,
};
use crate::linearref::LengthIndexedLine;

use crate::api::context::GeosContext;

// ============================================================================
// Distance, DistanceWithin, IndexedDistance, NearestPoints
// ============================================================================

/// Result of discrete Hausdorff distance with witness point coordinates
/// (`GEOSHausdorffDistanceWithPoints_r` / `GEOSHausdorffDistanceDensifyWithPoints_r`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HausdorffDistanceResult {
    /// Symmetric discrete Hausdorff distance (`f64::NAN` if either input is empty).
    pub distance: f64,
    /// First witness coordinate attaining `distance`.
    pub p1: CoordinateXY,
    /// Second witness coordinate attaining `distance`.
    pub p2: CoordinateXY,
}

/// Computes the minimum Euclidean distance between `g1` and `g2` (`GEOSDistance_r`).
///
/// Returns `f64::INFINITY` if either geometry is empty, matching GEOS 3.15.1
/// `DistanceOp::distance`. Supports curved geometries natively.
#[inline]
#[must_use]
pub fn distance(g1: &Geometry, g2: &Geometry) -> f64 {
    DistanceOp::distance_between(g1, g2)
}

/// Context-aware variant of [`distance`], applying optional curve linearization if
/// configured on `ctx`.
pub fn distance_with_context(ctx: &GeosContext, g1: &Geometry, g2: &Geometry) -> GeosResult<f64> {
    let input1 = ctx.convert_to_line_if_needed(g1)?;
    let input2 = ctx.convert_to_line_if_needed(g2)?;
    Ok(distance(&input1, &input2))
}

/// Tests whether `g1` and `g2` lie within Euclidean distance `<= dist`
/// (`GEOSDistanceWithin_r` / `Geometry::isWithinDistance`).
///
/// Returns `false` if either geometry is empty.
#[inline]
#[must_use]
pub fn distance_within(g1: &Geometry, g2: &Geometry, dist: f64) -> bool {
    DistanceOp::is_within_distance(g1, g2, dist)
}

/// Context-aware variant of [`distance_within`], applying optional curve linearization if
/// configured on `ctx`.
pub fn distance_within_with_context(
    ctx: &GeosContext,
    g1: &Geometry,
    g2: &Geometry,
    dist: f64,
) -> GeosResult<bool> {
    let input1 = ctx.convert_to_line_if_needed(g1)?;
    let input2 = ctx.convert_to_line_if_needed(g2)?;
    Ok(distance_within(&input1, &input2, dist))
}

/// Computes the distance between `g1` and `g2` using branch-and-bound R-tree facet
/// indexing (`GEOSDistanceIndexed_r` / `IndexedFacetDistance::distance`).
///
/// Returns an error if either geometry is empty or contains curved geometry types.
#[inline]
pub fn distance_indexed(g1: &Geometry, g2: &Geometry) -> GeosResult<f64> {
    IndexedFacetDistance::distance_between(g1, g2)
}

/// Context-aware variant of [`distance_indexed`] (`GEOSDistanceIndexed_r`), linearizing
/// curved inputs first if configured on `ctx`.
pub fn distance_indexed_with_context(
    ctx: &GeosContext,
    g1: &Geometry,
    g2: &Geometry,
) -> GeosResult<f64> {
    let input1 = ctx.convert_to_line_if_needed(g1)?;
    let input2 = ctx.convert_to_line_if_needed(g2)?;
    distance_indexed(&input1, &input2)
}

/// Computes the nearest pair of points between `g1` and `g2` (`GEOSNearestPoints_r`),
/// returning a 2-point [`CoordinateSequence`] `[p_on_g1, p_on_g2]`, or `None` if
/// either geometry is empty.
#[inline]
#[must_use]
pub fn nearest_points(g1: &Geometry, g2: &Geometry) -> Option<CoordinateSequence> {
    if g1.is_empty() || g2.is_empty() {
        return None;
    }
    DistanceOp::nearest_points_between(g1, g2)
}

/// Context-aware variant of [`nearest_points`] (`GEOSNearestPoints_r`).
pub fn nearest_points_with_context(
    ctx: &GeosContext,
    g1: &Geometry,
    g2: &Geometry,
) -> GeosResult<Option<CoordinateSequence>> {
    if g1.is_empty() || g2.is_empty() {
        return Ok(None);
    }
    let input1 = ctx.convert_to_line_if_needed(g1)?;
    let input2 = ctx.convert_to_line_if_needed(g2)?;
    Ok(DistanceOp::nearest_points_between(&input1, &input2))
}

// ============================================================================
// Discrete Hausdorff Distance
// ============================================================================

/// Computes the symmetric discrete Hausdorff distance between `g1` and `g2`
/// (`GEOSHausdorffDistance_r`).
///
/// Returns `Ok(f64::NAN)` if either geometry is empty and an error for curved types.
#[inline]
pub fn hausdorff_distance(g1: &Geometry, g2: &Geometry) -> GeosResult<f64> {
    DiscreteHausdorffDistance::distance_between(g1, g2)
}

/// Context-aware variant of [`hausdorff_distance`] (`GEOSHausdorffDistance_r`).
pub fn hausdorff_distance_with_context(
    ctx: &GeosContext,
    g1: &Geometry,
    g2: &Geometry,
) -> GeosResult<f64> {
    let input1 = ctx.convert_to_line_if_needed(g1)?;
    let input2 = ctx.convert_to_line_if_needed(g2)?;
    hausdorff_distance(&input1, &input2)
}

/// Computes the symmetric discrete Hausdorff distance between `g1` and `g2` with segment
/// densification fraction `densify_frac` in `(0.0, 1.0]` (`GEOSHausdorffDistanceDensify_r`).
#[inline]
pub fn hausdorff_distance_densify(
    g1: &Geometry,
    g2: &Geometry,
    densify_frac: f64,
) -> GeosResult<f64> {
    DiscreteHausdorffDistance::distance_between_densify(g1, g2, densify_frac)
}

/// Context-aware variant of [`hausdorff_distance_densify`] (`GEOSHausdorffDistanceDensify_r`).
pub fn hausdorff_distance_densify_with_context(
    ctx: &GeosContext,
    g1: &Geometry,
    g2: &Geometry,
    densify_frac: f64,
) -> GeosResult<f64> {
    let input1 = ctx.convert_to_line_if_needed(g1)?;
    let input2 = ctx.convert_to_line_if_needed(g2)?;
    hausdorff_distance_densify(&input1, &input2, densify_frac)
}

/// Computes the symmetric discrete Hausdorff distance and witness coordinates `[p1, p2]`
/// between `g1` and `g2` (`GEOSHausdorffDistanceWithPoints_r`).
pub fn hausdorff_distance_with_points(
    g1: &Geometry,
    g2: &Geometry,
) -> GeosResult<HausdorffDistanceResult> {
    let mut dhd = DiscreteHausdorffDistance::new(g1, g2);
    let distance = dhd.distance()?;
    let pts = *dhd.coordinates();
    Ok(HausdorffDistanceResult {
        distance,
        p1: pts[0],
        p2: pts[1],
    })
}

/// Context-aware variant of [`hausdorff_distance_with_points`].
pub fn hausdorff_distance_with_points_with_context(
    ctx: &GeosContext,
    g1: &Geometry,
    g2: &Geometry,
) -> GeosResult<HausdorffDistanceResult> {
    let input1 = ctx.convert_to_line_if_needed(g1)?;
    let input2 = ctx.convert_to_line_if_needed(g2)?;
    hausdorff_distance_with_points(&input1, &input2)
}

/// Computes the densified discrete Hausdorff distance and witness coordinates `[p1, p2]`
/// between `g1` and `g2` (`GEOSHausdorffDistanceDensifyWithPoints_r`).
pub fn hausdorff_distance_densify_with_points(
    g1: &Geometry,
    g2: &Geometry,
    densify_frac: f64,
) -> GeosResult<HausdorffDistanceResult> {
    let mut dhd = DiscreteHausdorffDistance::new(g1, g2);
    dhd.set_densify_fraction(densify_frac)?;
    let distance = dhd.distance()?;
    let pts = *dhd.coordinates();
    Ok(HausdorffDistanceResult {
        distance,
        p1: pts[0],
        p2: pts[1],
    })
}

/// Context-aware variant of [`hausdorff_distance_densify_with_points`].
pub fn hausdorff_distance_densify_with_points_with_context(
    ctx: &GeosContext,
    g1: &Geometry,
    g2: &Geometry,
    densify_frac: f64,
) -> GeosResult<HausdorffDistanceResult> {
    let input1 = ctx.convert_to_line_if_needed(g1)?;
    let input2 = ctx.convert_to_line_if_needed(g2)?;
    hausdorff_distance_densify_with_points(&input1, &input2, densify_frac)
}

// ============================================================================
// Discrete Fréchet Distance
// ============================================================================

/// Computes the discrete Fréchet distance between `g1` and `g2`
/// (`GEOSFrechetDistance_r`).
#[inline]
pub fn frechet_distance(g1: &Geometry, g2: &Geometry) -> GeosResult<f64> {
    DiscreteFrechetDistance::distance_between(g1, g2)
}

/// Context-aware variant of [`frechet_distance`] (`GEOSFrechetDistance_r`).
pub fn frechet_distance_with_context(
    ctx: &GeosContext,
    g1: &Geometry,
    g2: &Geometry,
) -> GeosResult<f64> {
    let input1 = ctx.convert_to_line_if_needed(g1)?;
    let input2 = ctx.convert_to_line_if_needed(g2)?;
    frechet_distance(&input1, &input2)
}

/// Computes the discrete Fréchet distance between `g1` and `g2` with edge densification
/// fraction `densify_frac` in `(0.001, 1.0]` (`GEOSFrechetDistanceDensify_r`).
#[inline]
pub fn frechet_distance_densify(
    g1: &Geometry,
    g2: &Geometry,
    densify_frac: f64,
) -> GeosResult<f64> {
    DiscreteFrechetDistance::distance_between_densify(g1, g2, densify_frac)
}

/// Context-aware variant of [`frechet_distance_densify`] (`GEOSFrechetDistanceDensify_r`).
pub fn frechet_distance_densify_with_context(
    ctx: &GeosContext,
    g1: &Geometry,
    g2: &Geometry,
    densify_frac: f64,
) -> GeosResult<f64> {
    let input1 = ctx.convert_to_line_if_needed(g1)?;
    let input2 = ctx.convert_to_line_if_needed(g2)?;
    frechet_distance_densify(&input1, &input2, densify_frac)
}

// ============================================================================
// Linear Referencing (Project / Interpolate / LineSubstring)
// ============================================================================

/// Zero-copy [`GeometryRef`] variant of [`project`].
pub(crate) fn project_ref(line: &Geometry, p: crate::geom::GeometryRef<'_>) -> GeosResult<f64> {
    let crate::geom::GeometryRef::Point(pt) = p else {
        return Err(GeosError::illegal_argument(
            "third argument of GEOSProject_r must be non-empty Point",
        ));
    };
    if pt.is_empty() {
        return Err(GeosError::illegal_argument(
            "third argument of GEOSProject_r must be non-empty Point",
        ));
    }
    let coord = pt.coordinates_ro().get_xyz(0);
    LengthIndexedLine::new(line).project(&Coordinate::new_xyz(coord.x, coord.y, coord.z))
}

/// Projects a non-empty `Point` geometry `p` onto a linear geometry `line`, returning
/// the cumulative distance from the start of `line` to the closest point (`GEOSProject_r`).
///
/// Returns [`GeosError::IllegalArgument`] if `p` is not a non-empty `Point` or if `line`
/// is not lineal. Returns `-1.0` if `line` has no segments (e.g. `LINESTRING EMPTY`),
/// matching GEOS 3.15.1.
#[inline]
pub fn project(line: &Geometry, p: &Geometry) -> GeosResult<f64> {
    project_ref(line, p.as_ref())
}

/// Context-aware variant of [`project`] (`GEOSProject_r`), linearizing `line` if
/// configured on `ctx`.
pub fn project_with_context(ctx: &GeosContext, line: &Geometry, p: &Geometry) -> GeosResult<f64> {
    let input_line = ctx.convert_to_line_if_needed(line)?;
    project(&input_line, p)
}

/// Zero-copy [`GeometryRef`] variant of [`project_normalized`].
pub(crate) fn project_normalized_ref(
    line: &Geometry,
    p: crate::geom::GeometryRef<'_>,
) -> GeosResult<f64> {
    let length = line.length();
    let dist = project_ref(line, p)?;

    if dist == 0.0 && length == 0.0 {
        return Ok(0.0);
    }
    if dist < 0.0 || !dist.is_finite() || length == 0.0 {
        return Ok(-1.0);
    }
    Ok(dist / length)
}

/// Projects a non-empty `Point` geometry `p` onto a linear geometry `line`, returning
/// the normalized fraction in `[0.0, 1.0]` along `line` (`GEOSProjectNormalized_r`).
///
/// Matches GEOS 3.15.1 semantics:
/// - Returns `0.0` when `distance == 0.0 && length == 0.0` (e.g. zero-length `LINESTRING (0 0, 0 0)`).
/// - Returns `-1.0` if `distance < 0.0 || !distance.is_finite() || length == 0.0`.
#[inline]
pub fn project_normalized(line: &Geometry, p: &Geometry) -> GeosResult<f64> {
    project_normalized_ref(line, p.as_ref())
}

/// Context-aware variant of [`project_normalized`] (`GEOSProjectNormalized_r`).
pub fn project_normalized_with_context(
    ctx: &GeosContext,
    line: &Geometry,
    p: &Geometry,
) -> GeosResult<f64> {
    let input_line = ctx.convert_to_line_if_needed(line)?;
    project_normalized(&input_line, p)
}

/// Interpolates a `Point` along a linear geometry `line` at distance `d` from the start
/// (`GEOSInterpolate_r`).
///
/// Negative distances measure backward from the end of `line`; out-of-range distances clamp
/// to endpoints. Preserves the input's Z/M flags and SRID.
pub(crate) fn interpolate_point(line: &Geometry, d: f64) -> GeosResult<crate::geom::Point> {
    let lil = LengthIndexedLine::new(line);
    let coord = lil.extract_point(d)?;
    let factory = line.factory();

    let mut point = if coord.is_null() {
        factory.create_empty_point(line.has_z(), line.has_m())
    } else {
        let mut seq = CoordinateSequence::with_zm(1, line.has_z(), line.has_m());
        seq.set_at(0, coord);
        factory.create_point_from_sequence(seq)?
    };

    point.set_srid(line.srid());
    Ok(point)
}

pub(crate) fn interpolate_normalized_point(
    line: &Geometry,
    fraction: f64,
) -> GeosResult<crate::geom::Point> {
    let length = line.length();
    interpolate_point(line, fraction * length)
}

/// Interpolates a `Point` along a linear geometry `line` at distance `d` from the start
/// (`GEOSInterpolate`).
pub fn interpolate(line: &Geometry, d: f64) -> GeosResult<Geometry> {
    Ok(Geometry::Point(interpolate_point(line, d)?))
}

/// Context-aware variant of [`interpolate`] (`GEOSInterpolate_r`).
pub fn interpolate_with_context(
    ctx: &GeosContext,
    line: &Geometry,
    d: f64,
) -> GeosResult<Geometry> {
    let input_line = ctx.convert_to_line_if_needed(line)?;
    let mut pt = interpolate(&input_line, d)?;
    pt.set_srid(line.srid());
    Ok(pt)
}

/// Interpolates a `Point` along a linear geometry `line` at normalized fraction `fraction`
/// (`GEOSInterpolateNormalized_r`).
///
/// Equivalent to `interpolate(line, fraction * line.length())`.
#[inline]
pub fn interpolate_normalized(line: &Geometry, fraction: f64) -> GeosResult<Geometry> {
    let length = line.length();
    interpolate(line, fraction * length)
}

/// Context-aware variant of [`interpolate_normalized`] (`GEOSInterpolateNormalized_r`).
pub fn interpolate_normalized_with_context(
    ctx: &GeosContext,
    line: &Geometry,
    fraction: f64,
) -> GeosResult<Geometry> {
    let input_line = ctx.convert_to_line_if_needed(line)?;
    let length = input_line.length();
    let mut pt = interpolate(&input_line, fraction * length)?;
    pt.set_srid(line.srid());
    Ok(pt)
}

/// Extracts the sub-line between normalized fractions `start_fraction` and `end_fraction`
/// in `[0.0, 1.0]` along a linear geometry `line` (`GEOSLineSubstring_r`).
///
/// If `end_fraction < start_fraction`, the extracted sub-line is reversed. Preserves input SRID.
pub fn line_substring(
    line: &Geometry,
    start_fraction: f64,
    end_fraction: f64,
) -> GeosResult<Geometry> {
    if start_fraction < 0.0 || end_fraction < 0.0 {
        return Err(GeosError::illegal_argument("start fraction must be >= 0"));
    }
    if start_fraction > 1.0 || end_fraction > 1.0 {
        return Err(GeosError::illegal_argument("end fraction must be <= 1"));
    }
    if start_fraction.is_nan() || end_fraction.is_nan() {
        return Err(GeosError::illegal_argument("fraction must not be NaN"));
    }

    let lil = LengthIndexedLine::new(line);
    let length = line.length();
    let mut out = lil.extract_line(start_fraction * length, end_fraction * length)?;
    out.set_srid(line.srid());
    Ok(out)
}

/// Context-aware variant of [`line_substring`], linearizing curved inputs first if
/// configured on `ctx`.
pub fn line_substring_with_context(
    ctx: &GeosContext,
    line: &Geometry,
    start_fraction: f64,
    end_fraction: f64,
) -> GeosResult<Geometry> {
    let input_line = ctx.convert_to_line_if_needed(line)?;
    let mut out = line_substring(&input_line, start_fraction, end_fraction)?;
    out.set_srid(line.srid());
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateXYZM, CurveToLineParams};
    use crate::geom::{GeometryFactory, GeometryTypeId};
    use crate::io::WktReader;

    fn read_wkt(wkt: &str) -> Geometry {
        WktReader::new().read(wkt).unwrap()
    }

    #[test]
    fn distance_within_indexed_and_nearest_points() {
        let a = read_wkt("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))");
        let b = read_wkt("POINT (15 5)");
        let empty = read_wkt("POINT EMPTY");

        assert!((distance(&a, &b) - 5.0).abs() < 1e-12);
        assert!(distance(&a, &empty).is_infinite());

        assert!(distance_within(&a, &b, 5.0));
        assert!(!distance_within(&a, &b, 4.999));
        assert!(!distance_within(&a, &empty, 100.0));

        assert!((distance_indexed(&a, &b).unwrap() - 5.0).abs() < 1e-12);
        assert!(distance_indexed(&a, &empty).is_err());

        let np = nearest_points(&a, &b).unwrap();
        assert_eq!(np.len(), 2);
        assert_eq!(np.get_xy(0), CoordinateXY::new(10.0, 5.0));
        assert_eq!(np.get_xy(1), CoordinateXY::new(15.0, 5.0));

        assert!(nearest_points(&a, &empty).is_none());
    }

    #[test]
    fn hausdorff_and_frechet_with_points_and_densify() {
        let l1 = read_wkt("LINESTRING (0 0, 10 0)");
        let l2 = read_wkt("LINESTRING (0 2, 10 5)");

        let hd = hausdorff_distance(&l1, &l2).unwrap();
        assert!((hd - 5.0).abs() < 1e-12);

        let hd_pts = hausdorff_distance_with_points(&l1, &l2).unwrap();
        assert!((hd_pts.distance - 5.0).abs() < 1e-12);
        assert!((hd_pts.p1.distance(&hd_pts.p2) - 5.0).abs() < 1e-12);

        let hd_dens = hausdorff_distance_densify(&l1, &l2, 0.25).unwrap();
        let hd_dens_pts = hausdorff_distance_densify_with_points(&l1, &l2, 0.25).unwrap();
        assert!((hd_dens - hd_dens_pts.distance).abs() < 1e-12);
        assert!(hausdorff_distance_densify(&l1, &l2, 0.0).is_err());
        assert!(hausdorff_distance_densify(&l1, &l2, 1.5).is_err());

        let fd = frechet_distance(&l1, &l2).unwrap();
        assert!((fd - 5.0).abs() < 1e-12);
        let fd_dens = frechet_distance_densify(&l1, &l2, 0.5).unwrap();
        assert!((fd_dens - 5.0).abs() < 1e-12);
        assert!(frechet_distance_densify(&l1, &l2, 0.0005).is_err());

        // Empty behavior matches GEOS 3.15.1
        let empty = read_wkt("LINESTRING EMPTY");
        assert!(hausdorff_distance(&l1, &empty).unwrap().is_nan());
        assert!(frechet_distance(&l1, &empty).is_err());
    }

    #[test]
    fn linear_referencing_project_interpolate_and_line_substring() {
        let gf = GeometryFactory::with_srid(4326);
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xyzm(&[
                CoordinateXYZM::new(0.0, 0.0, 10.0, 100.0),
                CoordinateXYZM::new(10.0, 0.0, 20.0, 200.0),
                CoordinateXYZM::new(10.0, 10.0, 30.0, 300.0),
            ]))
            .unwrap()
            .into();
        let pt = read_wkt("POINT (5 3)");

        assert!((project(&line, &pt).unwrap() - 5.0).abs() < 1e-12);
        assert!((project_normalized(&line, &pt).unwrap() - 0.25).abs() < 1e-12);

        // Non-point or empty point rejected
        assert!(project(&line, &read_wkt("POINT EMPTY")).is_err());
        assert!(project(&line, &read_wkt("LINESTRING (0 0, 1 1)")).is_err());

        // Zero-length line returns 0.0 for project_normalized
        let zero_line = read_wkt("LINESTRING (2 2, 2 2)");
        assert_eq!(project(&zero_line, &pt).unwrap(), 0.0);
        assert_eq!(project_normalized(&zero_line, &pt).unwrap(), 0.0);

        // Interpolate preserves Z, M, and SRID
        let interp = interpolate(&line, 15.0).unwrap();
        assert_eq!(interp.geometry_type_id(), GeometryTypeId::Point);
        assert_eq!(interp.srid(), 4326);
        assert!(interp.has_z());
        assert!(interp.has_m());
        let c = interp.as_point().unwrap().coordinates_ro().get_xyzm(0);
        assert!((c.x - 10.0).abs() < 1e-12);
        assert!((c.y - 5.0).abs() < 1e-12);
        assert!((c.z - 25.0).abs() < 1e-12);
        assert!((c.m - 250.0).abs() < 1e-12);

        let interp_norm = interpolate_normalized(&line, 0.75).unwrap();
        assert!(interp.equals_identical(&interp_norm));

        // Empty line interpolates to empty point preserving SRID
        let mut empty_line = read_wkt("LINESTRING EMPTY");
        empty_line.set_srid(3857);
        let empty_interp = interpolate(&empty_line, 1.0).unwrap();
        assert!(empty_interp.is_empty());
        assert_eq!(empty_interp.geometry_type_id(), GeometryTypeId::Point);
        assert_eq!(empty_interp.srid(), 3857);

        // LineSubstring forward, reversed, and bounds checks
        let sub = line_substring(&line, 0.25, 0.75).unwrap();
        assert_eq!(sub.srid(), 4326);
        assert!((sub.length() - 10.0).abs() < 1e-12);

        let rev_sub = line_substring(&line, 0.75, 0.25).unwrap();
        assert_eq!(rev_sub.srid(), 4326);
        assert!((rev_sub.length() - 10.0).abs() < 1e-12);
        assert!(rev_sub
            .as_line_string()
            .unwrap()
            .coordinates_ro()
            .get_xy(0)
            .equals_2d(&CoordinateXY::new(10.0, 5.0)));

        assert!(line_substring(&line, -0.1, 0.5).is_err());
        assert!(line_substring(&line, 0.0, 1.1).is_err());
        assert!(line_substring(&line, f64::NAN, 0.5).is_err());
    }

    #[test]
    fn context_curve_linearization_and_multithreaded_determinism() {
        let arc = read_wkt("CIRCULARSTRING (0 0, 1 1, 2 0)");
        let pt = read_wkt("POINT (1 3)");

        // Indexed distance rejects raw curves, succeeds with curve_to_line_params configured
        assert!(distance_indexed(&arc, &pt).is_err());
        let mut ctx = GeosContext::new();
        ctx.set_curve_to_line_params(Some(
            CurveToLineParams::from_step_size_degrees(5.0).unwrap(),
        ));
        let d_idx = distance_indexed_with_context(&ctx, &arc, &pt).unwrap();
        assert!((d_idx - 2.0).abs() < 1e-2);
        let d_hd = hausdorff_distance_with_context(&ctx, &arc, &pt).unwrap();
        assert!(d_hd > 2.0);
        let d_fd = frechet_distance_with_context(&ctx, &arc, &pt).unwrap();
        assert!(d_fd > 2.0);
        let proj = project_normalized_with_context(&ctx, &arc, &pt).unwrap();
        assert!((proj - 0.5).abs() < 1e-2);

        let l1 = read_wkt("LINESTRING (0 0, 10 0, 10 10)");
        let l2 = read_wkt("LINESTRING (0 1, 8 1, 8 12)");
        let run = || {
            (
                distance(&l1, &l2).to_bits(),
                distance_indexed(&l1, &l2).unwrap().to_bits(),
                hausdorff_distance(&l1, &l2).unwrap().to_bits(),
                frechet_distance(&l1, &l2).unwrap().to_bits(),
                project(&l1, &pt).unwrap().to_bits(),
            )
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
