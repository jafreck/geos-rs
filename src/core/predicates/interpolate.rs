//! Z and M ordinate interpolation utilities matching GEOS 3.15.1
//! (`include/geos/algorithm/Interpolate.h`).

use crate::core::coord::{Coord, Ordinate};

/// Functions for interpolating Z and M ordinate values along segments
/// (`geos::algorithm::Interpolate`).
pub struct Interpolate;

impl Interpolate {
    /// Interpolates the specified `ord` (`Z` or `M`) at point `p` along segment `p1-p2`.
    pub fn interpolate_ord(ord: Ordinate, p: &impl Coord, p1: &impl Coord, p2: &impl Coord) -> f64 {
        let p1z = p1.get(ord);
        let p2z = p2.get(ord);

        if p1z.is_nan() {
            return p2z;
        }
        if p2z.is_nan() {
            return p1z;
        }
        if p.equals_2d(p1) {
            return p1z;
        }
        if p.equals_2d(p2) {
            return p2z;
        }
        let dz = p2z - p1z;
        if dz == 0.0 {
            return p1z;
        }

        // Interpolate from distance of p along p1-p2
        let dx = p2.x() - p1.x();
        let dy = p2.y() - p1.y();
        let seglen = dx * dx + dy * dy;
        let xoff = p.x() - p1.x();
        let yoff = p.y() - p1.y();
        let plen = xoff * xoff + yoff * yoff;
        let frac = (plen / seglen).sqrt();
        let zoff = dz * frac;
        p1z + zoff
    }

    /// Computes the average interpolated `ord` value at `p` from two intersecting segments
    /// `p1-p2` and `q1-q2`.
    pub fn interpolate_ord_segments(
        ord: Ordinate,
        p: &impl Coord,
        p1: &impl Coord,
        p2: &impl Coord,
        q1: &impl Coord,
        q2: &impl Coord,
    ) -> f64 {
        let zp = Self::interpolate_ord(ord, p, p1, p2);
        let zq = Self::interpolate_ord(ord, p, q1, q2);

        if zp.is_nan() {
            return zq;
        }
        if zq.is_nan() {
            return zp;
        }
        (zp + zq) / 2.0
    }

    /// Returns the first non-`NaN` value of `ord` from `p` or `q`.
    #[inline]
    pub fn get_ord(ord: Ordinate, p: &impl Coord, q: &impl Coord) -> f64 {
        let a = p.get(ord);
        let b = q.get(ord);
        if a.is_nan() {
            return b;
        }
        a
    }

    /// Returns `p`'s non-`NaN` `ord` value, or interpolates it along `p1-p2` if `NaN`.
    #[inline]
    pub fn get_or_interpolate_ord(
        ord: Ordinate,
        p: &impl Coord,
        p1: &impl Coord,
        p2: &impl Coord,
    ) -> f64 {
        let z = p.get(ord);
        if !z.is_nan() {
            return z;
        }
        Self::interpolate_ord(ord, p, p1, p2)
    }

    /// Interpolates a Z value for `p` from `p1` and `p2` (`Interpolate::zInterpolate`).
    #[inline]
    pub fn z_interpolate(p: &impl Coord, p1: &impl Coord, p2: &impl Coord) -> f64 {
        Self::interpolate_ord(Ordinate::Z, p, p1, p2)
    }

    /// Calculates an average interpolated Z value at `p` from `p1-p2` and `q1-q2`.
    #[inline]
    pub fn z_interpolate_segments(
        p: &impl Coord,
        p1: &impl Coord,
        p2: &impl Coord,
        q1: &impl Coord,
        q2: &impl Coord,
    ) -> f64 {
        Self::interpolate_ord_segments(Ordinate::Z, p, p1, p2, q1, q2)
    }

    /// Interpolates an M value for `p` from `p1` and `p2` (`Interpolate::mInterpolate`).
    #[inline]
    pub fn m_interpolate(p: &impl Coord, p1: &impl Coord, p2: &impl Coord) -> f64 {
        Self::interpolate_ord(Ordinate::M, p, p1, p2)
    }

    /// Calculates an average interpolated M value at `p` from `p1-p2` and `q1-q2`.
    #[inline]
    pub fn m_interpolate_segments(
        p: &impl Coord,
        p1: &impl Coord,
        p2: &impl Coord,
        q1: &impl Coord,
        q2: &impl Coord,
    ) -> f64 {
        Self::interpolate_ord_segments(Ordinate::M, p, p1, p2, q1, q2)
    }

    /// Returns the first non-`NaN` Z value from `p` or `q`, or `NaN` if both are `NaN`.
    #[inline]
    pub fn z_get(p: &impl Coord, q: &impl Coord) -> f64 {
        Self::get_ord(Ordinate::Z, p, q)
    }

    /// Returns the first non-`NaN` M value from `p` or `q`, or `NaN` if both are `NaN`.
    #[inline]
    pub fn m_get(p: &impl Coord, q: &impl Coord) -> f64 {
        Self::get_ord(Ordinate::M, p, q)
    }

    /// Returns `p`'s non-`NaN` Z value, or interpolates it along `p1-p2` if `NaN`.
    #[inline]
    pub fn z_get_or_interpolate(p: &impl Coord, p1: &impl Coord, p2: &impl Coord) -> f64 {
        Self::get_or_interpolate_ord(Ordinate::Z, p, p1, p2)
    }

    /// Returns `p`'s non-`NaN` M value, or interpolates it along `p1-p2` if `NaN`.
    #[inline]
    pub fn m_get_or_interpolate(p: &impl Coord, p1: &impl Coord, p2: &impl Coord) -> f64 {
        Self::get_or_interpolate_ord(Ordinate::M, p, p1, p2)
    }

    /// Returns the average of `a` and `b` if both are non-`NaN`, or whichever is non-`NaN`
    /// (`Interpolate::getOrAverage`).
    #[inline]
    pub fn get_or_average(a: f64, b: f64) -> f64 {
        if a.is_nan() {
            return b;
        }
        if b.is_nan() {
            return a;
        }
        0.5 * (a + b)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::coord::{Coordinate, CoordinateXY, CoordinateXYM, CoordinateXYZM};

    #[test]
    fn z_and_m_interpolation_semantics() {
        let p1 = Coordinate::new_xyz(0.0, 0.0, 10.0);
        let p2 = Coordinate::new_xyz(10.0, 0.0, 20.0);
        let mid = CoordinateXY::new(2.5, 0.0);
        assert!((Interpolate::z_interpolate(&mid, &p1, &p2) - 12.5).abs() < 1e-12);
        assert_eq!(Interpolate::z_interpolate(&p1, &p1, &p2), 10.0);
        assert_eq!(Interpolate::z_interpolate(&p2, &p1, &p2), 20.0);

        // One endpoint NaN falls back to the other
        let p_nan = Coordinate::new(0.0, 0.0);
        assert_eq!(Interpolate::z_interpolate(&mid, &p_nan, &p2), 20.0);
        assert_eq!(Interpolate::z_interpolate(&mid, &p1, &p_nan), 10.0);
        assert!(Interpolate::z_interpolate(&mid, &p_nan, &p_nan).is_nan());

        // Average across two segments
        let q1 = Coordinate::new_xyz(2.5, -5.0, 0.0);
        let q2 = Coordinate::new_xyz(2.5, 5.0, 20.0);
        // zp = 12.5, zq = 10.0 -> avg = 11.25
        assert!(
            (Interpolate::z_interpolate_segments(&mid, &p1, &p2, &q1, &q2) - 11.25).abs() < 1e-12
        );
        // If one segment is 2D (NaN Z), uses the other segment's value
        assert!(
            (Interpolate::z_interpolate_segments(
                &mid,
                &p1,
                &p2,
                &CoordinateXY::new(2.5, -5.0),
                &CoordinateXY::new(2.5, 5.0),
            ) - 12.5)
                .abs()
                < 1e-12
        );

        // M interpolation and get_or_interpolate
        let m1 = CoordinateXYM::new(0.0, 0.0, 100.0);
        let m2 = CoordinateXYM::new(0.0, 10.0, 200.0);
        let pm_unset = CoordinateXYZM::new(0.0, 5.0, 7.0, f64::NAN);
        assert_eq!(Interpolate::z_get_or_interpolate(&pm_unset, &p1, &p2), 7.0);
        assert!((Interpolate::m_get_or_interpolate(&pm_unset, &m1, &m2) - 150.0).abs() < 1e-12);

        // z_get / m_get / get_or_average
        assert_eq!(Interpolate::z_get(&p_nan, &p2), 20.0);
        assert_eq!(Interpolate::z_get(&p1, &p2), 10.0);
        assert_eq!(Interpolate::m_get(&pm_unset, &m1), 100.0);
        assert_eq!(Interpolate::get_or_average(f64::NAN, 4.0), 4.0);
        assert_eq!(Interpolate::get_or_average(4.0, f64::NAN), 4.0);
        assert_eq!(Interpolate::get_or_average(4.0, 6.0), 5.0);
        assert!(Interpolate::get_or_average(f64::NAN, f64::NAN).is_nan());
    }
}
