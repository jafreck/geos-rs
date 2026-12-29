//! Planar angle utilities matching GEOS 3.15.1
//! (`include/geos/algorithm/Angle.h` and `src/algorithm/Angle.cpp`).

use crate::core::constants::MATH_PI;
use crate::core::coord::{Coord, CoordinateXY};
use crate::core::predicates::orientation::Orientation;

/// Utility functions for working with planar angles in radians (`geos::algorithm::Angle`).
pub struct Angle;

impl Angle {
    /// `2 * PI`.
    pub const PI_TIMES_2: f64 = 2.0 * MATH_PI;
    /// `PI / 2`.
    pub const PI_OVER_2: f64 = MATH_PI / 2.0;
    /// `PI / 4`.
    pub const PI_OVER_4: f64 = MATH_PI / 4.0;

    /// Counter-clockwise orientation constant (`1`).
    pub const COUNTERCLOCKWISE: i32 = Orientation::COUNTERCLOCKWISE;
    /// Clockwise orientation constant (`-1`).
    pub const CLOCKWISE: i32 = Orientation::CLOCKWISE;
    /// No orientation / collinear constant (`0`).
    pub const NONE: i32 = Orientation::COLLINEAR;

    /// Converts from radians to degrees (`Angle::toDegrees`).
    #[inline]
    pub fn to_degrees(radians: f64) -> f64 {
        (radians * 180.0) / MATH_PI
    }

    /// Converts from degrees to radians (`Angle::toRadians`).
    #[inline]
    pub fn to_radians(angle_degrees: f64) -> f64 {
        (angle_degrees * MATH_PI) / 180.0
    }

    /// Returns the angle in `[-Pi, Pi]` of the vector from `p0` to `p1` relative to the
    /// positive X-axis (`Angle::angle(p0, p1)`).
    #[inline]
    pub fn angle(p0: &impl Coord, p1: &impl Coord) -> f64 {
        let dx = p1.x() - p0.x();
        let dy = p1.y() - p0.y();
        dy.atan2(dx)
    }

    /// Returns the angle in `(-Pi, Pi]` of the vector from `(0, 0)` to `p` relative to the
    /// positive X-axis (`Angle::angle(p)`).
    #[inline]
    pub fn angle_from_origin(p: &impl Coord) -> f64 {
        p.y().atan2(p.x())
    }

    /// Tests whether the angle `p0-p1-p2` is strictly acute (`< 90°`).
    #[inline]
    pub fn is_acute(p0: &impl Coord, p1: &impl Coord, p2: &impl Coord) -> bool {
        let dx0 = p0.x() - p1.x();
        let dy0 = p0.y() - p1.y();
        let dx1 = p2.x() - p1.x();
        let dy1 = p2.y() - p1.y();
        let dotprod = dx0 * dx1 + dy0 * dy1;
        dotprod > 0.0
    }

    /// Tests whether the angle `p0-p1-p2` is strictly obtuse (`> 90°`).
    #[inline]
    pub fn is_obtuse(p0: &impl Coord, p1: &impl Coord, p2: &impl Coord) -> bool {
        let dx0 = p0.x() - p1.x();
        let dy0 = p0.y() - p1.y();
        let dx1 = p2.x() - p1.x();
        let dy1 = p2.y() - p1.y();
        let dotprod = dx0 * dx1 + dy0 * dy1;
        dotprod < 0.0
    }

    /// Returns the unoriented smallest angle in `[0, Pi]` between `tail->tip1` and `tail->tip2`.
    #[inline]
    pub fn angle_between(tip1: &impl Coord, tail: &impl Coord, tip2: &impl Coord) -> f64 {
        let a1 = Self::angle(tail, tip1);
        let a2 = Self::angle(tail, tip2);
        Self::diff(a1, a2)
    }

    /// Returns the oriented smallest angle in `(-Pi, Pi]` from `tail->tip1` to `tail->tip2`.
    ///
    /// Positive for CCW rotation, negative for CW rotation.
    #[inline]
    pub fn angle_between_oriented(tip1: &impl Coord, tail: &impl Coord, tip2: &impl Coord) -> f64 {
        let a1 = Self::angle(tail, tip1);
        let a2 = Self::angle(tail, tip2);
        let ang_del = a2 - a1;

        if ang_del <= -MATH_PI {
            return ang_del + Self::PI_TIMES_2;
        }
        if ang_del > MATH_PI {
            return ang_del - Self::PI_TIMES_2;
        }
        ang_del
    }

    /// Computes the angle in `(-Pi, Pi]` of the unoriented bisector of the smallest angle
    /// between `tail->tip1` and `tail->tip2`.
    #[inline]
    pub fn bisector(tip1: &impl Coord, tail: &impl Coord, tip2: &impl Coord) -> f64 {
        let ang_del = Self::angle_between_oriented(tip1, tail, tip2);
        let ang_bi = Self::angle(tail, tip1) + ang_del / 2.0;
        Self::normalize(ang_bi)
    }

    /// Computes the interior angle in `[0, 2*Pi)` at vertex `p1` of a clockwise ring `p0-p1-p2`.
    #[inline]
    pub fn interior_angle(p0: &impl Coord, p1: &impl Coord, p2: &impl Coord) -> f64 {
        let angle_prev = Self::angle(p1, p0);
        let angle_next = Self::angle(p1, p2);
        Self::normalize_positive(angle_next - angle_prev)
    }

    /// Returns whether `ang1` must turn `COUNTERCLOCKWISE`, `CLOCKWISE`, or `NONE`
    /// to overlap `ang2`.
    #[inline]
    pub fn get_turn(ang1: f64, ang2: f64) -> i32 {
        let crossproduct = (ang2 - ang1).sin();
        if crossproduct > 0.0 {
            return Self::COUNTERCLOCKWISE;
        }
        if crossproduct < 0.0 {
            return Self::CLOCKWISE;
        }
        Self::NONE
    }

    /// Normalizes `angle` into the range `(-Pi, Pi]` (`Angle::normalize`).
    #[inline]
    pub fn normalize(mut angle: f64) -> f64 {
        if !angle.is_finite() {
            return angle;
        }
        if angle.abs() > 1e6 {
            angle %= Self::PI_TIMES_2;
        }
        while angle > MATH_PI {
            angle -= Self::PI_TIMES_2;
        }
        while angle <= -MATH_PI {
            angle += Self::PI_TIMES_2;
        }
        angle
    }

    /// Normalizes `angle` into the range `[0, 2*Pi)` (`Angle::normalizePositive`).
    #[inline]
    pub fn normalize_positive(mut angle: f64) -> f64 {
        if !angle.is_finite() {
            return angle;
        }
        if angle.abs() > 1e6 {
            angle %= Self::PI_TIMES_2;
        }
        if angle < 0.0 {
            while angle < 0.0 {
                angle += Self::PI_TIMES_2;
            }
            // In case round-off error bumps the value over
            if angle >= Self::PI_TIMES_2 {
                angle = 0.0;
            }
        } else {
            while angle >= Self::PI_TIMES_2 {
                angle -= Self::PI_TIMES_2;
            }
            // In case round-off error bumps the value under
            if angle < 0.0 {
                angle = 0.0;
            }
        }
        angle
    }

    /// Returns `true` if `angle` lies within the counter-clockwise arc from `from` to `to`
    /// (`Angle::isWithinCCW`).
    #[inline]
    pub fn is_within_ccw(angle: f64, from: f64, to: f64) -> bool {
        if to > from {
            angle >= from && angle <= to
        } else {
            angle >= from || angle <= to
        }
    }

    /// Returns whichever of `a` or `b` is encountered first moving counter-clockwise from `from`
    /// (`Angle::nextCCW`).
    #[inline]
    pub fn next_ccw(from: f64, a: f64, b: f64) -> f64 {
        if Self::normalize_positive(a - from) < Self::normalize_positive(b - from) {
            a
        } else {
            b
        }
    }

    /// Returns the fraction of angle `x` within the counter-clockwise span `[a, b]`
    /// (`Angle::fractionCCW`).
    #[inline]
    pub fn fraction_ccw(mut x: f64, a: f64, mut b: f64) -> f64 {
        if x < a {
            x += 2.0 * MATH_PI;
        }
        if b < a {
            b += 2.0 * MATH_PI;
        }
        (x - a) / (b - a)
    }

    /// Computes the unoriented smallest difference in `[0, Pi]` between two angles in `[-Pi, Pi]`
    /// (`Angle::diff`).
    #[inline]
    pub fn diff(ang1: f64, ang2: f64) -> f64 {
        let mut del_angle = if ang1 < ang2 {
            ang2 - ang1
        } else {
            ang1 - ang2
        };
        if del_angle > MATH_PI {
            del_angle = Self::PI_TIMES_2 - del_angle;
        }
        del_angle
    }

    /// Computes `(sin(ang), cos(ang))`, snapping near-zero values (`|v| < 5e-16`) to exact `0.0`
    /// (`Angle::sinCosSnap`).
    #[inline]
    pub fn sin_cos_snap(ang: f64) -> (f64, f64) {
        let mut r_sin = ang.sin();
        let mut r_cos = ang.cos();
        if r_sin.abs() < 5e-16 {
            r_sin = 0.0;
        }
        if r_cos.abs() < 5e-16 {
            r_cos = 0.0;
        }
        (r_sin, r_cos)
    }

    /// Projects point `p` by `dist` along `angle` (in radians) using snapped `sin`/`cos`
    /// (`Angle::project`).
    #[inline]
    pub fn project(p: &impl Coord, angle: f64, dist: f64) -> CoordinateXY {
        let (sin_snap, cos_snap) = Self::sin_cos_snap(angle);
        CoordinateXY::new(p.x() + dist * cos_snap, p.y() + dist * sin_snap)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn degrees_radians_and_basic_angles() {
        assert!((Angle::to_degrees(MATH_PI) - 180.0).abs() < 1e-12);
        assert!((Angle::to_radians(90.0) - Angle::PI_OVER_2).abs() < 1e-12);

        let o = CoordinateXY::new(0.0, 0.0);
        let e = CoordinateXY::new(1.0, 0.0);
        let n = CoordinateXY::new(0.0, 1.0);
        let w = CoordinateXY::new(-1.0, 0.0);
        let s = CoordinateXY::new(0.0, -1.0);

        assert_eq!(Angle::angle(&o, &e), 0.0);
        assert!((Angle::angle(&o, &n) - Angle::PI_OVER_2).abs() < 1e-12);
        assert!((Angle::angle_from_origin(&w) - MATH_PI).abs() < 1e-12);
        assert!((Angle::angle(&o, &s) + Angle::PI_OVER_2).abs() < 1e-12);

        assert!(Angle::is_acute(&e, &o, &CoordinateXY::new(1.0, 1.0)));
        assert!(!Angle::is_acute(&e, &o, &n));
        assert!(!Angle::is_obtuse(&e, &o, &n));
        assert!(Angle::is_obtuse(&e, &o, &CoordinateXY::new(-1.0, 1.0)));
    }

    #[test]
    fn between_bisector_interior_and_turn() {
        let o = CoordinateXY::new(0.0, 0.0);
        let e = CoordinateXY::new(1.0, 0.0);
        let n = CoordinateXY::new(0.0, 1.0);
        let s = CoordinateXY::new(0.0, -1.0);

        assert!((Angle::angle_between(&e, &o, &n) - Angle::PI_OVER_2).abs() < 1e-12);
        assert!((Angle::angle_between_oriented(&e, &o, &n) - Angle::PI_OVER_2).abs() < 1e-12);
        assert!((Angle::angle_between_oriented(&n, &o, &e) + Angle::PI_OVER_2).abs() < 1e-12);
        assert!((Angle::bisector(&e, &o, &n) - Angle::PI_OVER_4).abs() < 1e-12);
        assert!((Angle::bisector(&n, &o, &s) - MATH_PI).abs() < 1e-12);
        assert!((Angle::bisector(&s, &o, &n) - 0.0).abs() < 1e-12);

        // CW ring corner (0,0)-(0,1)-(1,1) has interior angle 90 degrees (pi/2)
        let interior = Angle::interior_angle(
            &CoordinateXY::new(0.0, 0.0),
            &CoordinateXY::new(0.0, 1.0),
            &CoordinateXY::new(1.0, 1.0),
        );
        assert!((interior - Angle::PI_OVER_2).abs() < 1e-12);

        assert_eq!(
            Angle::get_turn(0.0, Angle::PI_OVER_2),
            Angle::COUNTERCLOCKWISE
        );
        assert_eq!(Angle::get_turn(Angle::PI_OVER_2, 0.0), Angle::CLOCKWISE);
        assert_eq!(Angle::get_turn(0.0, 0.0), Angle::NONE);
    }

    #[test]
    fn normalization_ccw_and_snap_project() {
        assert!((Angle::normalize(-MATH_PI) - MATH_PI).abs() < 1e-12);
        assert!((Angle::normalize(3.0 * MATH_PI) - MATH_PI).abs() < 1e-12);
        assert_eq!(Angle::normalize_positive(0.0), 0.0);
        assert!((Angle::normalize_positive(-MATH_PI) - MATH_PI).abs() < 1e-12);
        assert_eq!(Angle::normalize_positive(Angle::PI_TIMES_2), 0.0);
        assert_eq!(Angle::normalize_positive(-Angle::PI_TIMES_2), 0.0);
        assert!(Angle::normalize(f64::INFINITY).is_infinite());
        assert!(Angle::normalize_positive(f64::NAN).is_nan());

        assert!(Angle::is_within_ccw(0.5, 0.0, 1.0));
        assert!(!Angle::is_within_ccw(1.5, 0.0, 1.0));
        assert!(Angle::is_within_ccw(0.1, 5.0, 1.0));
        assert_eq!(Angle::next_ccw(0.0, 1.0, 2.0), 1.0);
        assert_eq!(Angle::next_ccw(1.5, 1.0, 2.0), 2.0);
        assert!((Angle::fraction_ccw(Angle::PI_OVER_2, 0.0, MATH_PI) - 0.5).abs() < 1e-12);
        assert!((Angle::diff(-MATH_PI + 0.1, MATH_PI - 0.1) - 0.2).abs() < 1e-12);

        // sinCosSnap snaps sin(pi) and cos(pi/2) to exact 0.0
        let (s_pi, c_pi) = Angle::sin_cos_snap(MATH_PI);
        assert_eq!(s_pi, 0.0);
        assert_eq!(c_pi, -1.0);
        let (s_hpi, c_hpi) = Angle::sin_cos_snap(Angle::PI_OVER_2);
        assert_eq!(s_hpi, 1.0);
        assert_eq!(c_hpi, 0.0);

        let proj = Angle::project(&CoordinateXY::new(1.0, 2.0), Angle::PI_OVER_2, 5.0);
        assert_eq!(proj, CoordinateXY::new(1.0, 7.0));
    }
}
