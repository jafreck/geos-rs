//! Extended-precision (106-bit `DD`) computational geometry predicates matching GEOS 3.15.1
//! (`include/geos/algorithm/CGAlgorithmsDD.h` and `src/algorithm/CGAlgorithmsDD.cpp`).

use crate::core::coord::{Coord, CoordinateXY};
use crate::core::dd::DD;
use crate::core::error::{GeosError, GeosResult};

/// Basic computational geometry algorithms using 106-bit [`DD`] arithmetic
/// (`geos::algorithm::CGAlgorithmsDD`).
pub struct CGAlgorithmsDD;

impl CGAlgorithmsDD {
    /// Clockwise turn (`-1`).
    pub const CLOCKWISE: i32 = -1;
    /// Collinear / straight (`0`).
    pub const COLLINEAR: i32 = 0;
    /// Counter-clockwise turn (`1`).
    pub const COUNTERCLOCKWISE: i32 = 1;

    /// Turn to the right (`-1`).
    pub const RIGHT: i32 = -1;
    /// Turn to the left (`1`).
    pub const LEFT: i32 = 1;
    /// Straight ahead (`0`).
    pub const STRAIGHT: i32 = 0;
    /// Filter failure sentinel requiring exact `DD` evaluation (`2`).
    pub const FAILURE: i32 = 2;

    /// Ozaki et al. floating-point error bound coefficient for 2D orientation filter.
    const DP_SAFE_EPSILON: f64 = 3.330_669_062_177_372_4e-16;

    /// Fast floating-point filter for the orientation index of three points
    /// (`CGAlgorithmsDD::orientationIndexFilter`).
    ///
    /// Returns `-1` (`RIGHT`/`CLOCKWISE`), `0` (`STRAIGHT`/`COLLINEAR`), `1` (`LEFT`/`COUNTERCLOCKWISE`),
    /// or [`Self::FAILURE`] (`2`) when double precision cannot guarantee the exact sign.
    #[inline]
    pub fn orientation_index_filter(
        pax: f64,
        pay: f64,
        pbx: f64,
        pby: f64,
        pcx: f64,
        pcy: f64,
    ) -> i32 {
        let detleft = (pax - pcx) * (pby - pcy);
        let detright = (pay - pcy) * (pbx - pcx);
        let det = detleft - detright;
        let error = (detleft + detright).abs() * Self::DP_SAFE_EPSILON;
        if det.abs() >= error {
            return i32::from(det > 0.0) - i32::from(det < 0.0);
        }
        Self::FAILURE
    }

    /// Maps a scalar determinant value to `RIGHT` (`-1`), `LEFT` (`1`), or `STRAIGHT` (`0`).
    #[inline]
    pub fn orientation(x: f64) -> i32 {
        if x < 0.0 {
            return Self::RIGHT;
        }
        if x > 0.0 {
            return Self::LEFT;
        }
        Self::STRAIGHT
    }

    #[inline]
    fn orientation_dd(dd: DD) -> i32 {
        if dd < DD::ZERO {
            return Self::RIGHT;
        }
        if dd > DD::ZERO {
            return Self::LEFT;
        }
        Self::STRAIGHT
    }

    /// Computes the orientation index of `q` relative to the directed line `p1 -> p2`
    /// using an Ozaki et al. filter with 106-bit `DD` fallback.
    ///
    /// Returns `1` (CCW / LEFT), `-1` (CW / RIGHT), `0` (COLLINEAR / STRAIGHT), or
    /// `Err(GeosError::IllegalArgument)` if `qx` or `qy` is non-finite.
    pub fn orientation_index_xy(
        p1x: f64,
        p1y: f64,
        p2x: f64,
        p2y: f64,
        qx: f64,
        qy: f64,
    ) -> GeosResult<i32> {
        if !qx.is_finite() || !qy.is_finite() {
            return Err(GeosError::illegal_argument(
                "CGAlgorithmsDD::orientationIndex encountered NaN/Inf numbers",
            ));
        }

        Ok(Self::orientation_index_xy_unchecked(
            p1x, p1y, p2x, p2y, qx, qy,
        ))
    }

    /// Infallible variant of [`Self::orientation_index_xy`] for callers with validated finite inputs
    /// (e.g., sorting comparators). Non-finite inputs safely yield `0` without panicking.
    #[inline]
    pub fn orientation_index_xy_unchecked(
        p1x: f64,
        p1y: f64,
        p2x: f64,
        p2y: f64,
        qx: f64,
        qy: f64,
    ) -> i32 {
        let index = Self::orientation_index_filter(p1x, p1y, p2x, p2y, qx, qy);
        if index <= 1 {
            return index;
        }

        // Normalize coordinates in DD precision
        let dx1 = DD::from_f64(p2x) + DD::from_f64(-p1x);
        let dy1 = DD::from_f64(p2y) + DD::from_f64(-p1y);
        let dx2 = DD::from_f64(qx) + DD::from_f64(-p2x);
        let dy2 = DD::from_f64(qy) + DD::from_f64(-p2y);

        let mx1y2 = dx1 * dy2;
        let my1x2 = dy1 * dx2;
        let d = mx1y2 - my1x2;
        Self::orientation_dd(d)
    }

    /// Computes the orientation index of coordinate `q` relative to `p1 -> p2`.
    #[inline]
    pub fn orientation_index(p1: &impl Coord, p2: &impl Coord, q: &impl Coord) -> GeosResult<i32> {
        Self::orientation_index_xy(p1.x(), p1.y(), p2.x(), p2.y(), q.x(), q.y())
    }

    /// Computes the sign of the 2x2 determinant `x1 * y2 - y1 * x2` using [`DD`] values.
    #[inline]
    pub fn sign_of_det2x2_dd(x1: DD, y1: DD, x2: DD, y2: DD) -> i32 {
        let mx1y2 = x1 * y2;
        let my1x2 = y1 * x2;
        let d = mx1y2 - my1x2;
        Self::orientation_dd(d)
    }

    /// Computes the sign of the 2x2 determinant `dx1 * dy2 - dy1 * dx2` in 106-bit `DD` precision.
    ///
    /// Returns `Err(GeosError::IllegalArgument)` if any input is `NaN` or infinite.
    pub fn sign_of_det2x2(dx1: f64, dy1: f64, dx2: f64, dy2: f64) -> GeosResult<i32> {
        if !dx1.is_finite() || !dy1.is_finite() || !dx2.is_finite() || !dy2.is_finite() {
            return Err(GeosError::illegal_argument(
                "CGAlgorithmsDD::signOfDet2x2 encountered NaN/Inf numbers",
            ));
        }
        Ok(Self::sign_of_det2x2_dd(
            DD::from_f64(dx1),
            DD::from_f64(dy1),
            DD::from_f64(dx2),
            DD::from_f64(dy2),
        ))
    }

    /// Computes the 2x2 determinant `x1 * y2 - y1 * x2` in 106-bit `DD` precision.
    #[inline]
    pub fn det_dd(x1: f64, y1: f64, x2: f64, y2: f64) -> DD {
        Self::det_dd_values(
            DD::from_f64(x1),
            DD::from_f64(y1),
            DD::from_f64(x2),
            DD::from_f64(y2),
        )
    }

    /// Computes the 2x2 determinant `x1 * y2 - y1 * x2` for [`DD`] operands.
    #[inline]
    pub fn det_dd_values(x1: DD, y1: DD, x2: DD, y2: DD) -> DD {
        (x1 * y2) - (y1 * x2)
    }

    /// Computes the intersection point of the infinite lines `p1-p2` and `q1-q2` in 106-bit `DD`
    /// precision (`CGAlgorithmsDD::intersection`).
    ///
    /// Returns `None` if the lines are parallel or collinear (`w == 0`).
    pub fn intersection(
        p1: &impl Coord,
        p2: &impl Coord,
        q1: &impl Coord,
        q2: &impl Coord,
    ) -> Option<CoordinateXY> {
        let q1x = DD::from_f64(q1.x());
        let q1y = DD::from_f64(q1.y());
        let q2x = DD::from_f64(q2.x());
        let q2y = DD::from_f64(q2.y());

        let p1x = DD::from_f64(p1.x());
        let p1y = DD::from_f64(p1.y());
        let p2x = DD::from_f64(p2.x());
        let p2y = DD::from_f64(p2.y());

        let px = p1y - p2y;
        let py = p2x - p1x;
        let pw = (p1x * p2y) - (p2x * p1y);

        let qx = q1y - q2y;
        let qy = q2x - q1x;
        let qw = (q1x * q2y) - (q2x * q1y);

        let x = (py * qw) - (qy * pw);
        let y = (qx * pw) - (px * qw);
        let w = (px * qy) - (qx * py);

        if w.is_zero() {
            return None;
        }

        let x_int = (x / w).to_double();
        let y_int = (y / w).to_double();
        let pt = CoordinateXY::new(x_int, y_int);
        if pt.is_null() {
            None
        } else {
            Some(pt)
        }
    }

    /// Computes the circumcentre of triangle `(a, b, c)` using 106-bit `DD` arithmetic
    /// (`CGAlgorithmsDD::circumcentreDD`).
    pub fn circumcentre_dd(a: &impl Coord, b: &impl Coord, c: &impl Coord) -> CoordinateXY {
        if a.equals_2d(b) && a.equals_2d(c) {
            return a.to_xy();
        }
        let ax = DD::from_f64(a.x()) - DD::from_f64(c.x());
        let ay = DD::from_f64(a.y()) - DD::from_f64(c.y());
        let bx = DD::from_f64(b.x()) - DD::from_f64(c.x());
        let by = DD::from_f64(b.y()) - DD::from_f64(c.y());

        let denom = DD::from_f64(2.0) * Self::det_dd_values(ax, ay, bx, by);
        let asqr = (ax * ax) + (ay * ay);
        let bsqr = (bx * bx) + (by * by);
        let numx = Self::det_dd_values(ay, asqr, by, bsqr);
        let numy = Self::det_dd_values(ax, asqr, bx, bsqr);
        let ccx = (DD::from_f64(c.x()) - (numx / denom)).to_double();
        let ccy = (DD::from_f64(c.y()) + (numy / denom)).to_double();
        CoordinateXY::new(ccx, ccy)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn orientation_index_standard_and_near_collinear() {
        let p0 = CoordinateXY::new(0.0, 0.0);
        let p1 = CoordinateXY::new(10.0, 0.0);
        assert_eq!(
            CGAlgorithmsDD::orientation_index(&p0, &p1, &CoordinateXY::new(5.0, 1.0)).unwrap(),
            CGAlgorithmsDD::COUNTERCLOCKWISE
        );
        assert_eq!(
            CGAlgorithmsDD::orientation_index(&p0, &p1, &CoordinateXY::new(5.0, -1.0)).unwrap(),
            CGAlgorithmsDD::CLOCKWISE
        );
        assert_eq!(
            CGAlgorithmsDD::orientation_index(&p0, &p1, &CoordinateXY::new(5.0, 0.0)).unwrap(),
            CGAlgorithmsDD::COLLINEAR
        );

        // Near-collinear case where standard f64 determinant loses precision
        let a = CoordinateXY::new(0.0, 0.0);
        let b = CoordinateXY::new(1e8, 1e8);
        let left = CoordinateXY::new(1e8 + 1.0, 1e8 + 1.0 + 1e-7);
        let right = CoordinateXY::new(1e8 + 1.0, 1e8 + 1.0 - 1e-7);
        let on = CoordinateXY::new(2e8, 2e8);
        assert_eq!(
            CGAlgorithmsDD::orientation_index(&a, &b, &left).unwrap(),
            CGAlgorithmsDD::LEFT
        );
        assert_eq!(
            CGAlgorithmsDD::orientation_index(&a, &b, &right).unwrap(),
            CGAlgorithmsDD::RIGHT
        );
        assert_eq!(
            CGAlgorithmsDD::orientation_index(&a, &b, &on).unwrap(),
            CGAlgorithmsDD::COLLINEAR
        );

        // Filter triggers FAILURE when cancellation happens
        let f = CGAlgorithmsDD::orientation_index_filter(
            0.0,
            0.0,
            1e8,
            1e8,
            1e8 + 1.0,
            1e8 + 1.0 + 1e-12,
        );
        assert_eq!(f, CGAlgorithmsDD::FAILURE);

        // Non-finite q returns error
        assert!(CGAlgorithmsDD::orientation_index_xy(0.0, 0.0, 1.0, 1.0, f64::NAN, 0.0).is_err());
        assert!(
            CGAlgorithmsDD::orientation_index_xy(0.0, 0.0, 1.0, 1.0, 0.0, f64::INFINITY).is_err()
        );
    }

    #[test]
    fn det_and_sign_of_det2x2() {
        let base = 1e15_f64;
        assert_eq!(
            CGAlgorithmsDD::sign_of_det2x2(base + 1.0, base + 2.0, base + 3.0, base + 4.0).unwrap(),
            -1
        );
        assert_eq!(
            CGAlgorithmsDD::det_dd(base + 1.0, base + 2.0, base + 3.0, base + 4.0).to_double(),
            -2.0
        );
        assert!(CGAlgorithmsDD::sign_of_det2x2(f64::NAN, 1.0, 2.0, 3.0).is_err());
        assert!(CGAlgorithmsDD::sign_of_det2x2(1.0, 2.0, 3.0, f64::INFINITY).is_err());
    }

    #[test]
    fn dd_intersection_and_circumcentre() {
        let pt = CGAlgorithmsDD::intersection(
            &CoordinateXY::new(0.0, 0.0),
            &CoordinateXY::new(10.0, 10.0),
            &CoordinateXY::new(0.0, 10.0),
            &CoordinateXY::new(10.0, 0.0),
        )
        .unwrap();
        assert_eq!(pt, CoordinateXY::new(5.0, 5.0));

        // Parallel lines return None
        assert!(CGAlgorithmsDD::intersection(
            &CoordinateXY::new(0.0, 0.0),
            &CoordinateXY::new(10.0, 0.0),
            &CoordinateXY::new(0.0, 5.0),
            &CoordinateXY::new(10.0, 5.0),
        )
        .is_none());

        // High-precision circumcentre at large offset
        let off = 1e8;
        let cc = CGAlgorithmsDD::circumcentre_dd(
            &CoordinateXY::new(off, off),
            &CoordinateXY::new(off + 6.0, off),
            &CoordinateXY::new(off, off + 8.0),
        );
        assert!((cc.x - (off + 3.0)).abs() < 1e-9);
        assert!((cc.y - (off + 4.0)).abs() < 1e-9);

        // Degenerate identical vertices returns vertex
        let p = CoordinateXY::new(4.0, 7.0);
        assert_eq!(CGAlgorithmsDD::circumcentre_dd(&p, &p, &p), p);
    }
}
