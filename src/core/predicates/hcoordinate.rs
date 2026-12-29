//! Homogeneous 2D coordinates (`geos::algorithm::HCoordinate`) matching GEOS 3.15.1
//! (`include/geos/algorithm/HCoordinate.h` and `src/algorithm/HCoordinate.cpp`).

use std::fmt;

use crate::core::coord::{Coord, Coordinate, CoordinateXY};
use crate::core::error::{GeosError, GeosResult};

/// Homogeneous coordinate `(x, y, w)` in 2D projective space (`geos::algorithm::HCoordinate`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HCoordinate {
    /// Homogeneous X component.
    pub x: f64,
    /// Homogeneous Y component.
    pub y: f64,
    /// Homogeneous weight component.
    pub w: f64,
}

impl HCoordinate {
    /// Creates a homogeneous coordinate `(x, y, w)`.
    #[inline]
    pub const fn new(x: f64, y: f64, w: f64) -> Self {
        Self { x, y, w }
    }

    /// Creates a homogeneous coordinate `(p.x, p.y, 1.0)` from a Cartesian coordinate.
    #[inline]
    pub fn from_coord(p: &impl Coord) -> Self {
        Self {
            x: p.x(),
            y: p.y(),
            w: 1.0,
        }
    }

    /// Constructs the homogeneous line representation through two Cartesian points `p1` and `p2`.
    #[inline]
    pub fn from_line(p1: &impl Coord, p2: &impl Coord) -> Self {
        Self {
            x: p1.y() - p2.y(),
            y: p2.x() - p1.x(),
            w: p1.x() * p2.y() - p2.x() * p1.y(),
        }
    }

    /// Constructs the homogeneous intersection of the lines `p1-p2` and `q1-q2`.
    #[inline]
    pub fn from_two_lines(
        p1: &impl Coord,
        p2: &impl Coord,
        q1: &impl Coord,
        q2: &impl Coord,
    ) -> Self {
        let px = p1.y() - p2.y();
        let py = p2.x() - p1.x();
        let pw = p1.x() * p2.y() - p2.x() * p1.y();

        let qx = q1.y() - q2.y();
        let qy = q2.x() - q1.x();
        let qw = q1.x() * q2.y() - q2.x() * q1.y();

        Self {
            x: py * qw - qy * pw,
            y: qx * pw - px * qw,
            w: px * qy - qx * py,
        }
    }

    /// Constructs the cross product of two homogeneous coordinates (`HCoordinate(p1, p2)`).
    #[inline]
    pub fn from_hcoords(p1: &Self, p2: &Self) -> Self {
        Self {
            x: p1.y * p2.w - p2.y * p1.w,
            y: p2.x * p1.w - p1.x * p2.w,
            w: p1.x * p2.y - p2.x * p1.y,
        }
    }

    /// Computes the approximate intersection of lines `p1-p2` and `q1-q2` using homogeneous
    /// coordinates (`HCoordinate::intersection`).
    ///
    /// Returns `Err(GeosError::NotRepresentable)` if the lines are parallel, collinear, or
    /// produce non-finite coordinates.
    pub fn intersection(
        p1: &impl Coord,
        p2: &impl Coord,
        q1: &impl Coord,
        q2: &impl Coord,
    ) -> GeosResult<Coordinate> {
        let px = p1.y() - p2.y();
        let py = p2.x() - p1.x();
        let pw = p1.x() * p2.y() - p2.x() * p1.y();

        let qx = q1.y() - q2.y();
        let qy = q2.x() - q1.x();
        let qw = q1.x() * q2.y() - q2.x() * q1.y();

        let x = py * qw - qy * pw;
        let y = qx * pw - px * qw;
        let w = px * qy - qx * py;

        let x_int = x / w;
        let y_int = y / w;

        if !x_int.is_finite() || !y_int.is_finite() {
            return Err(GeosError::not_representable());
        }

        Ok(Coordinate::new(x_int, y_int))
    }

    /// Returns the Cartesian X ordinate `x / w`, or `Err(GeosError::NotRepresentable)` if non-finite.
    #[inline]
    pub fn get_x(&self) -> GeosResult<f64> {
        let a = self.x / self.w;
        if !a.is_finite() {
            return Err(GeosError::not_representable());
        }
        Ok(a)
    }

    /// Returns the Cartesian Y ordinate `y / w`, or `Err(GeosError::NotRepresentable)` if non-finite.
    #[inline]
    pub fn get_y(&self) -> GeosResult<f64> {
        let a = self.y / self.w;
        if !a.is_finite() {
            return Err(GeosError::not_representable());
        }
        Ok(a)
    }

    /// Converts this homogeneous coordinate into a Cartesian [`Coordinate`].
    #[inline]
    pub fn get_coordinate(&self) -> GeosResult<Coordinate> {
        Ok(Coordinate::new(self.get_x()?, self.get_y()?))
    }

    /// Converts this homogeneous coordinate into a 2D [`CoordinateXY`].
    #[inline]
    pub fn get_coordinate_xy(&self) -> GeosResult<CoordinateXY> {
        Ok(CoordinateXY::new(self.get_x()?, self.get_y()?))
    }
}

impl Default for HCoordinate {
    #[inline]
    fn default() -> Self {
        Self {
            x: 0.0,
            y: 0.0,
            w: 1.0,
        }
    }
}

impl fmt::Display for HCoordinate {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "({}, {}) [w: {}]", self.x, self.y, self.w)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn intersection_and_constructors() {
        let p1 = Coordinate::new(0.0, 0.0);
        let p2 = Coordinate::new(10.0, 10.0);
        let q1 = Coordinate::new(0.0, 10.0);
        let q2 = Coordinate::new(10.0, 0.0);

        let pt = HCoordinate::intersection(&p1, &p2, &q1, &q2).unwrap();
        assert_eq!(pt, Coordinate::new(5.0, 5.0));

        let hc = HCoordinate::from_two_lines(&p1, &p2, &q1, &q2);
        assert_eq!(hc.get_coordinate().unwrap(), Coordinate::new(5.0, 5.0));
        assert_eq!(hc.get_coordinate_xy().unwrap(), CoordinateXY::new(5.0, 5.0));

        let l1 = HCoordinate::from_line(&p1, &p2);
        let l2 = HCoordinate::from_line(&q1, &q2);
        let cross = HCoordinate::from_hcoords(&l1, &l2);
        assert_eq!(cross.get_coordinate().unwrap(), Coordinate::new(5.0, 5.0));

        let def = HCoordinate::default();
        assert_eq!(def.get_coordinate().unwrap(), Coordinate::new(0.0, 0.0));
        assert_eq!(def.to_string(), "(0, 0) [w: 1]");

        let from_p = HCoordinate::from_coord(&CoordinateXY::new(3.0, 4.0));
        assert_eq!(from_p.get_x().unwrap(), 3.0);
        assert_eq!(from_p.get_y().unwrap(), 4.0);
    }

    #[test]
    fn parallel_and_zero_weight_not_representable() {
        let p1 = Coordinate::new(0.0, 0.0);
        let p2 = Coordinate::new(10.0, 0.0);
        let q1 = Coordinate::new(0.0, 5.0);
        let q2 = Coordinate::new(10.0, 5.0);
        let err = HCoordinate::intersection(&p1, &p2, &q1, &q2).unwrap_err();
        assert_eq!(err, GeosError::not_representable());

        let inf_pt = HCoordinate::new(1.0, 2.0, 0.0);
        assert_eq!(inf_pt.get_x().unwrap_err(), GeosError::not_representable());
        assert_eq!(inf_pt.get_y().unwrap_err(), GeosError::not_representable());
        assert_eq!(
            inf_pt.get_coordinate().unwrap_err(),
            GeosError::not_representable()
        );
    }
}
