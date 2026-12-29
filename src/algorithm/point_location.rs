//! Point location helpers for segments, lines, and rings (`geos::algorithm::PointLocation`)
//! matching GEOS 3.15.1 (`include/geos/algorithm/PointLocation.h` and
//! `src/algorithm/PointLocation.cpp`).

use crate::core::{Coord, CoordinateSequence, Envelope, Location, Orientation};
use crate::geom::CurveRef;

use crate::algorithm::ray_crossing::RayCrossingCounter;

/// Functions for locating points within basic geometric structures such as segments,
/// lines, and rings (`geos::algorithm::PointLocation`).
pub struct PointLocation;

impl PointLocation {
    /// Tests whether point `p` lies on the closed line segment `p0-p1`
    /// (`PointLocation::isOnSegment`).
    #[inline]
    pub fn is_on_segment(p: &impl Coord, p0: &impl Coord, p1: &impl Coord) -> bool {
        // Test envelope first since it is faster
        if !Envelope::intersects_point_bounds(p0, p1, p) {
            return false;
        }
        // Handle zero-length segments
        if p.equals_2d(p0) {
            return true;
        }
        Orientation::index(p0, p1, p) == Orientation::COLLINEAR
    }

    /// Tests whether point `p` lies on the polyline defined by `line`
    /// (`PointLocation::isOnLine`).
    pub fn is_on_line(p: &impl Coord, line: &CoordinateSequence) -> bool {
        let ptsize = line.len();
        if ptsize == 0 {
            return false;
        }
        for i in 1..ptsize {
            if Self::is_on_segment(p, &line.get_xy(i - 1), &line.get_xy(i)) {
                return true;
            }
        }
        false
    }

    /// Tests whether point `p` lies on the polyline defined by a slice of coordinates.
    pub fn is_on_line_coords<C: Coord>(p: &impl Coord, line: &[C]) -> bool {
        if line.is_empty() {
            return false;
        }
        for i in 1..line.len() {
            if Self::is_on_segment(p, &line[i - 1], &line[i]) {
                return true;
            }
        }
        false
    }

    /// Tests whether point `p` lies inside or on a closed ring (`Location != Exterior`)
    /// (`PointLocation::isInRing`).
    #[inline]
    pub fn is_in_ring(p: &impl Coord, ring: &CoordinateSequence) -> bool {
        Self::locate_in_ring(p, ring) != Location::Exterior
    }

    /// Tests whether point `p` lies inside or on a closed ring represented as a slice.
    #[inline]
    pub fn is_in_ring_coords<C: Coord>(p: &impl Coord, ring: &[C]) -> bool {
        Self::locate_in_ring_coords(p, ring) != Location::Exterior
    }

    /// Tests whether point `p` lies inside or on a closed [`CurveRef`] ring.
    #[inline]
    pub fn is_in_ring_curve(p: &impl Coord, ring: CurveRef<'_>) -> bool {
        Self::locate_in_ring_curve(p, ring) != Location::Exterior
    }

    /// Determines the [`Location`] (`Interior`, `Boundary`, or `Exterior`) of point `p`
    /// relative to a closed ring [`CoordinateSequence`] (`PointLocation::locateInRing`).
    #[inline]
    pub fn locate_in_ring(p: &impl Coord, ring: &CoordinateSequence) -> Location {
        RayCrossingCounter::locate_point_in_ring(p, ring)
    }

    /// Determines the [`Location`] of point `p` relative to a closed ring coordinate slice.
    #[inline]
    pub fn locate_in_ring_coords<C: Coord>(p: &impl Coord, ring: &[C]) -> Location {
        RayCrossingCounter::locate_point_in_ring_coords(p, ring)
    }

    /// Determines the [`Location`] of point `p` relative to a closed [`CurveRef`] ring.
    #[inline]
    pub fn locate_in_ring_curve(p: &impl Coord, ring: CurveRef<'_>) -> Location {
        RayCrossingCounter::locate_point_in_ring_curve(p, ring)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;

    #[test]
    fn segment_line_and_ring_location() {
        let a = CoordinateXY::new(0.0, 0.0);
        let b = CoordinateXY::new(10.0, 10.0);

        assert!(PointLocation::is_on_segment(&a, &a, &b));
        assert!(PointLocation::is_on_segment(&b, &a, &b));
        assert!(PointLocation::is_on_segment(
            &CoordinateXY::new(5.0, 5.0),
            &a,
            &b
        ));
        assert!(!PointLocation::is_on_segment(
            &CoordinateXY::new(15.0, 15.0),
            &a,
            &b
        ));
        assert!(!PointLocation::is_on_segment(
            &CoordinateXY::new(5.0, 5.1),
            &a,
            &b
        ));
        // Zero-length segment
        assert!(PointLocation::is_on_segment(&a, &a, &a));
        assert!(!PointLocation::is_on_segment(&b, &a, &a));

        let line = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(5.0, 0.0),
            CoordinateXY::new(5.0, 5.0),
        ]);
        assert!(PointLocation::is_on_line(
            &CoordinateXY::new(2.5, 0.0),
            &line
        ));
        assert!(PointLocation::is_on_line(
            &CoordinateXY::new(5.0, 2.5),
            &line
        ));
        assert!(!PointLocation::is_on_line(
            &CoordinateXY::new(2.5, 2.5),
            &line
        ));
        assert!(!PointLocation::is_on_line(
            &CoordinateXY::new(0.0, 0.0),
            &CoordinateSequence::xy(0)
        ));

        let square = [
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(4.0, 0.0),
            CoordinateXY::new(4.0, 4.0),
            CoordinateXY::new(0.0, 4.0),
            CoordinateXY::new(0.0, 0.0),
        ];
        assert!(PointLocation::is_in_ring_coords(
            &CoordinateXY::new(2.0, 2.0),
            &square
        ));
        assert!(PointLocation::is_in_ring_coords(
            &CoordinateXY::new(0.0, 2.0),
            &square
        ));
        assert!(!PointLocation::is_in_ring_coords(
            &CoordinateXY::new(5.0, 2.0),
            &square
        ));
    }
}
