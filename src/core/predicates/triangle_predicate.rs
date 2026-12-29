//! Triangle in-circle predicates matching GEOS 3.15.1
//! (`include/geos/triangulate/quadedge/TrianglePredicate.h` and
//! `src/triangulate/quadedge/TrianglePredicate.cpp`), plus a 106-bit `DD` in-circle kernel.

use crate::core::coord::Coord;
use crate::core::dd::DD;
use crate::core::topology::Location;

/// Algorithms for computing predicates associated with triangles
/// (`geos::triangulate::quadedge::TrianglePredicate`).
pub struct TrianglePredicate;

impl TrianglePredicate {
    /// Error bound coefficient for [`Self::is_in_circle_robust`] matching GEOS 3.15.1
    /// (`https://doi.org/10.1007/s10543-023-00975-x`).
    const INCIRCLE_ERR_BOUND: f64 = 9.992_007_198_230_23e-16;

    /// Maps `(det > threshold) - (det < -threshold) + 1` to [`Location`]
    /// (`0 -> Interior`, `1 -> Boundary`, `2 -> Exterior`).
    #[inline]
    fn det_to_location(det: f64, threshold: f64) -> Location {
        let code = i32::from(det > threshold) - i32::from(det < -threshold) + 1;
        match code {
            0 => Location::Interior,
            1 => Location::Boundary,
            2 => Location::Exterior,
            _ => unreachable!(),
        }
    }

    /// Tests whether point `t` lies inside, on, or outside the circumcircle of the
    /// counter-clockwise triangle `(a, b, c)` using fast non-robust double precision
    /// (`TrianglePredicate::isInCircleNonRobust`).
    #[inline]
    pub fn is_in_circle_non_robust(
        a: &impl Coord,
        b: &impl Coord,
        c: &impl Coord,
        t: &impl Coord,
    ) -> Location {
        // Using q = a, p = b, r = c matches the sign convention of isInCircleRobust:
        // det < 0 => Interior, det == 0 => Boundary, det > 0 => Exterior for CCW (a, b, c).
        let qpx = a.x() - b.x();
        let qpy = a.y() - b.y();
        let rpx = c.x() - b.x();
        let rpy = c.y() - b.y();
        let tpx = t.x() - b.x();
        let tpy = t.y() - b.y();
        let tqx = t.x() - a.x();
        let tqy = t.y() - a.y();
        let rqx = c.x() - a.x();
        let rqy = c.y() - a.y();

        let qpxtpy = qpx * tpy;
        let qpytpx = qpy * tpx;
        let tpxtqx = tpx * tqx;
        let tpytqy = tpy * tqy;
        let qpxrpy = qpx * rpy;
        let qpyrpx = qpy * rpx;
        let rpxrqx = rpx * rqx;
        let rpyrqy = rpy * rqy;

        let det = (qpxtpy - qpytpx) * (rpxrqx + rpyrqy) - (qpxrpy - qpyrpx) * (tpxtqx + tpytqy);
        Self::det_to_location(det, 0.0)
    }

    /// Tests whether point `p` lies inside, on, or outside the circumcircle of the
    /// counter-clockwise triangle `(a, b, c)` using origin-shifted coordinates
    /// (`TrianglePredicate::isInCircleNormalized`).
    pub fn is_in_circle_normalized(
        a: &impl Coord,
        b: &impl Coord,
        c: &impl Coord,
        p: &impl Coord,
    ) -> Location {
        let adx = a.x() - p.x();
        let ady = a.y() - p.y();
        let bdx = b.x() - p.x();
        let bdy = b.y() - p.y();
        let cdx = c.x() - p.x();
        let cdy = c.y() - p.y();

        let bdxcdy = bdx * cdy;
        let cdxbdy = cdx * bdy;
        let alift = adx * adx + ady * ady;

        let cdxady = cdx * ady;
        let adxcdy = adx * cdy;
        let blift = bdx * bdx + bdy * bdy;

        let adxbdy = adx * bdy;
        let bdxady = bdx * ady;
        let clift = cdx * cdx + cdy * cdy;

        let lhs = alift * bdxcdy + blift * cdxady + clift * adxbdy;
        let rhs = alift * cdxbdy + blift * adxcdy + clift * bdxady;

        if lhs < rhs {
            Location::Exterior
        } else if lhs == rhs {
            Location::Boundary
        } else {
            Location::Interior
        }
    }

    /// Tests whether point `t` lies inside, on, or outside the circumcircle of the
    /// counter-clockwise triangle `(a, b, c)` using GEOS 3.15.1's error-bounded filter
    /// (`TrianglePredicate::isInCircleRobust`).
    ///
    /// Defaults to [`Location::Boundary`] when floating-point round-off or overflow makes the
    /// determinant sign uncertain (matching GEOS PR #1162).
    #[inline]
    pub fn is_in_circle_robust(
        a: &impl Coord,
        b: &impl Coord,
        c: &impl Coord,
        t: &impl Coord,
    ) -> Location {
        // Exact port of GEOS TrianglePredicate::isInCircleRobust(q=a, p=b, r=c, t)
        let qpx = a.x() - b.x();
        let qpy = a.y() - b.y();
        let rpx = c.x() - b.x();
        let rpy = c.y() - b.y();
        let tpx = t.x() - b.x();
        let tpy = t.y() - b.y();
        let tqx = t.x() - a.x();
        let tqy = t.y() - a.y();
        let rqx = c.x() - a.x();
        let rqy = c.y() - a.y();

        let qpxtpy = qpx * tpy;
        let qpytpx = qpy * tpx;
        let tpxtqx = tpx * tqx;
        let tpytqy = tpy * tqy;
        let qpxrpy = qpx * rpy;
        let qpyrpx = qpy * rpx;
        let rpxrqx = rpx * rqx;
        let rpyrqy = rpy * rqy;

        let det = (qpxtpy - qpytpx) * (rpxrqx + rpyrqy) - (qpxrpy - qpyrpx) * (tpxtqx + tpytqy);
        let det_error = ((qpxtpy.abs() + qpytpx.abs()) * (rpxrqx.abs() + rpyrqy.abs())
            + (qpxrpy.abs() + qpyrpx.abs()) * (tpxtqx.abs() + tpytqy.abs()))
            * Self::INCIRCLE_ERR_BOUND;

        Self::det_to_location(det, det_error)
    }

    /// Tests whether point `p` lies inside, on, or outside the circumcircle of the
    /// counter-clockwise triangle `(a, b, c)` using 106-bit [`DD`] extended-precision arithmetic.
    pub fn is_in_circle_dd(
        a: &impl Coord,
        b: &impl Coord,
        c: &impl Coord,
        p: &impl Coord,
    ) -> Location {
        let adx = DD::from_f64(a.x()) - DD::from_f64(p.x());
        let ady = DD::from_f64(a.y()) - DD::from_f64(p.y());
        let bdx = DD::from_f64(b.x()) - DD::from_f64(p.x());
        let bdy = DD::from_f64(b.y()) - DD::from_f64(p.y());
        let cdx = DD::from_f64(c.x()) - DD::from_f64(p.x());
        let cdy = DD::from_f64(c.y()) - DD::from_f64(p.y());

        let ab_det = (adx * bdy) - (bdx * ady);
        let bc_det = (bdx * cdy) - (cdx * bdy);
        let ca_det = (cdx * ady) - (adx * cdy);

        let a_lift = (adx * adx) + (ady * ady);
        let b_lift = (bdx * bdx) + (bdy * bdy);
        let c_lift = (cdx * cdx) + (cdy * cdy);

        let disc = (a_lift * bc_det) + (b_lift * ca_det) + (c_lift * ab_det);
        if disc.is_positive() {
            Location::Interior
        } else if disc.is_negative() {
            Location::Exterior
        } else {
            Location::Boundary
        }
    }

    /// Computes twice the signed area of oriented triangle `(a, b, c)`
    /// (`TrianglePredicate::triArea`). Positive when counter-clockwise.
    #[inline]
    pub fn tri_area(a: &impl Coord, b: &impl Coord, c: &impl Coord) -> f64 {
        (b.x() - a.x()) * (c.y() - a.y()) - (b.y() - a.y()) * (c.x() - a.x())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::coord::CoordinateXY;

    #[test]
    fn in_circle_predicates_agree_on_standard_cases() {
        // CCW right triangle with circumcircle centered at (0.5, 0.5), radius sqrt(0.5)
        let a = CoordinateXY::new(0.0, 0.0);
        let b = CoordinateXY::new(1.0, 0.0);
        let c = CoordinateXY::new(0.0, 1.0);

        let inside = CoordinateXY::new(0.5, 0.5);
        let on_circle = CoordinateXY::new(1.0, 1.0);
        let outside = CoordinateXY::new(2.0, 2.0);

        assert_eq!(
            TrianglePredicate::is_in_circle_non_robust(&a, &b, &c, &inside),
            Location::Interior
        );
        assert_eq!(
            TrianglePredicate::is_in_circle_normalized(&a, &b, &c, &inside),
            Location::Interior
        );
        assert_eq!(
            TrianglePredicate::is_in_circle_robust(&a, &b, &c, &inside),
            Location::Interior
        );
        assert_eq!(
            TrianglePredicate::is_in_circle_dd(&a, &b, &c, &inside),
            Location::Interior
        );

        assert_eq!(
            TrianglePredicate::is_in_circle_non_robust(&a, &b, &c, &on_circle),
            Location::Boundary
        );
        assert_eq!(
            TrianglePredicate::is_in_circle_normalized(&a, &b, &c, &on_circle),
            Location::Boundary
        );
        assert_eq!(
            TrianglePredicate::is_in_circle_robust(&a, &b, &c, &on_circle),
            Location::Boundary
        );
        assert_eq!(
            TrianglePredicate::is_in_circle_dd(&a, &b, &c, &on_circle),
            Location::Boundary
        );

        assert_eq!(
            TrianglePredicate::is_in_circle_non_robust(&a, &b, &c, &outside),
            Location::Exterior
        );
        assert_eq!(
            TrianglePredicate::is_in_circle_normalized(&a, &b, &c, &outside),
            Location::Exterior
        );
        assert_eq!(
            TrianglePredicate::is_in_circle_robust(&a, &b, &c, &outside),
            Location::Exterior
        );
        assert_eq!(
            TrianglePredicate::is_in_circle_dd(&a, &b, &c, &outside),
            Location::Exterior
        );

        assert_eq!(TrianglePredicate::tri_area(&a, &b, &c), 1.0);
        assert_eq!(TrianglePredicate::tri_area(&a, &c, &b), -1.0);
    }

    #[test]
    fn robust_filter_uncertainty_and_dd_precision() {
        let a = CoordinateXY::new(0.0, 0.0);
        let b = CoordinateXY::new(1.0, 0.0);
        let c = CoordinateXY::new(0.0, 1.0);

        // Perturbation below robust error bound (~1e-16) classifies as Boundary in is_in_circle_robust
        let near_on = CoordinateXY::new(1.0 + 1e-16, 1.0);
        assert_eq!(
            TrianglePredicate::is_in_circle_robust(&a, &b, &c, &near_on),
            Location::Boundary
        );

        // Large-coordinate shifted triangle where DD resolves fine inside/outside distinction
        let off = 1e6;
        let la = CoordinateXY::new(off, off);
        let lb = CoordinateXY::new(off + 1.0, off);
        let lc = CoordinateXY::new(off, off + 1.0);
        assert_eq!(
            TrianglePredicate::is_in_circle_dd(
                &la,
                &lb,
                &lc,
                &CoordinateXY::new(off + 1.0, off + 1.0)
            ),
            Location::Boundary
        );
        assert_eq!(
            TrianglePredicate::is_in_circle_dd(
                &la,
                &lb,
                &lc,
                &CoordinateXY::new(off + 1.0 - 1e-9, off + 1.0),
            ),
            Location::Interior
        );
        assert_eq!(
            TrianglePredicate::is_in_circle_dd(
                &la,
                &lb,
                &lc,
                &CoordinateXY::new(off + 1.0 + 1e-9, off + 1.0),
            ),
            Location::Exterior
        );
    }
}
