//! Octant classification (`geos::noding::Octant`) and octant-based point ordering
//! (`geos::noding::SegmentPointComparator`) matching GEOS 3.15.1
//! (`include/geos/noding/Octant.h`, `src/noding/Octant.cpp`,
//! `include/geos/noding/SegmentPointComparator.h`).

use std::cmp::Ordering;

use crate::core::{Coord, GeosError, GeosResult};

/// Methods for computing and working with octants of the Cartesian plane (`geos::noding::Octant`).
///
/// Octants are numbered as follows:
/// ```text
///   \2|1/
/// 3 \|/ 0
/// ---+--
/// 4 /|\ 7
///  /5|6\
/// ```
///
/// If line segments lie along a coordinate axis, the octant follows GEOS/JTS convention
/// (`dx >= 0, dy >= 0` -> `0`/`1`, etc.).
pub struct Octant;

impl Octant {
    /// Returns the octant (`0..=7`) of a directed line segment specified as `(dx, dy)`
    /// displacements, which cannot both be zero (`Octant::octant(double, double)`).
    ///
    /// Returns [`GeosError::IllegalArgument`] when `dx == 0.0 && dy == 0.0`.
    pub fn octant(dx: f64, dy: f64) -> GeosResult<i32> {
        if dx == 0.0 && dy == 0.0 {
            return Err(GeosError::illegal_argument(format!(
                "Cannot compute the octant for point ( {dx}, {dy} )"
            )));
        }

        let adx = dx.abs();
        let ady = dy.abs();

        if dx >= 0.0 {
            if dy >= 0.0 {
                if adx >= ady {
                    Ok(0)
                } else {
                    Ok(1)
                }
            } else if adx >= ady {
                Ok(7)
            } else {
                Ok(6)
            }
        } else if dy >= 0.0 {
            if adx >= ady {
                Ok(3)
            } else {
                Ok(2)
            }
        } else if adx >= ady {
            Ok(4)
        } else {
            Ok(5)
        }
    }

    /// Returns the octant (`0..=7`) of the directed line segment from `p0` to `p1`
    /// (`Octant::octant(const CoordinateXY&, const CoordinateXY&)`).
    ///
    /// Returns [`GeosError::IllegalArgument`] if `p0` and `p1` have identical 2D coordinates.
    #[inline]
    pub fn octant_coords(p0: &impl Coord, p1: &impl Coord) -> GeosResult<i32> {
        let dx = p1.x() - p0.x();
        let dy = p1.y() - p0.y();
        Self::octant(dx, dy)
    }

    /// Returns the octant of the directed line segment from `p0` to `p1`, returning `0`
    /// for zero-length (2D-equal) segments (`SegmentString::safeOctant`).
    #[inline]
    pub fn safe_octant(p0: &impl Coord, p1: &impl Coord) -> i32 {
        if p0.equals_2d(p1) {
            return 0;
        }
        Self::octant_coords(p0, p1).unwrap_or(0)
    }
}

/// Implements a robust method of comparing the relative position of two points along the
/// same segment lying in a given octant (`geos::noding::SegmentPointComparator`).
///
/// The coordinates are assumed to lie "near" the segment (same precision / rounded values
/// of exact coordinates lying on the segment).
pub struct SegmentPointComparator;

impl SegmentPointComparator {
    /// Compares two coordinates for their relative position along a segment lying in the
    /// specified `octant` (`0..=7`).
    ///
    /// Returns:
    /// - `-1` if `p0` occurs before `p1`
    /// - `0` if `p0` and `p1` are 2D-equal
    /// - `1` if `p1` occurs before `p0`
    pub fn compare(octant: i32, p0: &impl Coord, p1: &impl Coord) -> i32 {
        // Nodes can only be equal if their coordinates are equal
        if p0.equals_2d(p1) {
            return 0;
        }

        let x_sign = Self::relative_sign(p0.x(), p1.x());
        let y_sign = Self::relative_sign(p0.y(), p1.y());

        match octant {
            0 => Self::compare_value(x_sign, y_sign),
            1 => Self::compare_value(y_sign, x_sign),
            2 => Self::compare_value(y_sign, -x_sign),
            3 => Self::compare_value(-x_sign, y_sign),
            4 => Self::compare_value(-x_sign, -y_sign),
            5 => Self::compare_value(-y_sign, -x_sign),
            6 => Self::compare_value(-y_sign, x_sign),
            7 => Self::compare_value(x_sign, -y_sign),
            _ => {
                debug_assert!(false, "invalid octant value: {octant}");
                0
            }
        }
    }

    /// Ordering wrapper around [`Self::compare`].
    #[inline]
    pub fn cmp(octant: i32, p0: &impl Coord, p1: &impl Coord) -> Ordering {
        match Self::compare(octant, p0, p1) {
            ..=-1 => Ordering::Less,
            0 => Ordering::Equal,
            1.. => Ordering::Greater,
        }
    }

    /// Returns `-1` if `x0 < x1`, `1` if `x0 > x1`, and `0` otherwise.
    #[inline]
    pub fn relative_sign(x0: f64, x1: f64) -> i32 {
        if x0 < x1 {
            return -1;
        }
        if x0 > x1 {
            return 1;
        }
        0
    }

    /// Lexicographically combines primary and secondary sign comparisons.
    #[inline]
    pub fn compare_value(compare_sign0: i32, compare_sign1: i32) -> i32 {
        if compare_sign0 < 0 {
            return -1;
        }
        if compare_sign0 > 0 {
            return 1;
        }
        if compare_sign1 < 0 {
            return -1;
        }
        if compare_sign1 > 0 {
            return 1;
        }
        0
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;

    #[test]
    fn octant_all_eight_sectors_and_axes() {
        // Interior of each octant
        assert_eq!(Octant::octant(2.0, 1.0).unwrap(), 0);
        assert_eq!(Octant::octant(1.0, 2.0).unwrap(), 1);
        assert_eq!(Octant::octant(-1.0, 2.0).unwrap(), 2);
        assert_eq!(Octant::octant(-2.0, 1.0).unwrap(), 3);
        assert_eq!(Octant::octant(-2.0, -1.0).unwrap(), 4);
        assert_eq!(Octant::octant(-1.0, -2.0).unwrap(), 5);
        assert_eq!(Octant::octant(1.0, -2.0).unwrap(), 6);
        assert_eq!(Octant::octant(2.0, -1.0).unwrap(), 7);

        // Coordinate axes and 45-degree diagonals (exact GEOS boundary semantics)
        assert_eq!(Octant::octant(1.0, 0.0).unwrap(), 0);
        assert_eq!(Octant::octant(1.0, 1.0).unwrap(), 0);
        assert_eq!(Octant::octant(0.0, 1.0).unwrap(), 1);
        assert_eq!(Octant::octant(-1.0, 1.0).unwrap(), 3);
        assert_eq!(Octant::octant(-1.0, 0.0).unwrap(), 3);
        assert_eq!(Octant::octant(-1.0, -1.0).unwrap(), 4);
        assert_eq!(Octant::octant(0.0, -1.0).unwrap(), 6);
        assert_eq!(Octant::octant(1.0, -1.0).unwrap(), 7);

        // Degenerate zero displacement errors in octant(), returns 0 in safe_octant()
        assert!(Octant::octant(0.0, 0.0).is_err());
        let p = CoordinateXY::new(5.0, -3.0);
        assert!(Octant::octant_coords(&p, &p).is_err());
        assert_eq!(Octant::safe_octant(&p, &p), 0);
        assert_eq!(
            Octant::octant_coords(&CoordinateXY::new(1.0, 1.0), &CoordinateXY::new(3.0, 2.0))
                .unwrap(),
            0
        );
    }

    #[test]
    fn segment_point_comparator_all_octants() {
        let directions = [
            (2.0, 1.0, 0),
            (1.0, 2.0, 1),
            (-1.0, 2.0, 2),
            (-2.0, 1.0, 3),
            (-2.0, -1.0, 4),
            (-1.0, -2.0, 5),
            (1.0, -2.0, 6),
            (2.0, -1.0, 7),
        ];

        for (dx, dy, expected_octant) in directions {
            assert_eq!(Octant::octant(dx, dy).unwrap(), expected_octant);
            let p0 = CoordinateXY::new(0.0, 0.0);
            let p1 = CoordinateXY::new(dx * 0.25, dy * 0.25);
            let p2 = CoordinateXY::new(dx * 0.75, dy * 0.75);
            let p3 = CoordinateXY::new(dx, dy);

            assert_eq!(
                SegmentPointComparator::compare(expected_octant, &p1, &p1),
                0
            );
            assert_eq!(
                SegmentPointComparator::compare(expected_octant, &p0, &p1),
                -1
            );
            assert_eq!(
                SegmentPointComparator::compare(expected_octant, &p1, &p2),
                -1
            );
            assert_eq!(
                SegmentPointComparator::compare(expected_octant, &p2, &p3),
                -1
            );
            assert_eq!(
                SegmentPointComparator::compare(expected_octant, &p3, &p0),
                1
            );
            assert_eq!(
                SegmentPointComparator::cmp(expected_octant, &p1, &p2),
                Ordering::Less
            );
        }

        // Tie-breaking along secondary axis in octant 0 (x equal, y increasing)
        assert_eq!(
            SegmentPointComparator::compare(
                0,
                &CoordinateXY::new(1.0, 0.0),
                &CoordinateXY::new(1.0, 1.0)
            ),
            -1
        );
        // Tie-breaking in octant 7 (x equal, y decreasing)
        assert_eq!(
            SegmentPointComparator::compare(
                7,
                &CoordinateXY::new(1.0, 0.0),
                &CoordinateXY::new(1.0, -1.0)
            ),
            -1
        );
    }
}
