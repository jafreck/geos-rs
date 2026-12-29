//! Line and line-segment intersection helpers matching GEOS 3.15.1
//! (`include/geos/algorithm/Intersection.h` and `src/algorithm/Intersection.cpp`).

use crate::core::coord::{Coord, CoordinateXY};
use crate::core::predicates::cg_algorithms_dd::CGAlgorithmsDD;
use crate::core::predicates::distance::Distance;
use crate::core::predicates::orientation::Orientation;

/// Functions to compute intersection points between infinite lines and line segments
/// (`geos::algorithm::Intersection`).
pub struct Intersection;

impl Intersection {
    /// Computes the intersection point of two infinite lines `p1-p2` and `q1-q2` using
    /// 106-bit `DD` arithmetic (`Intersection::intersection`).
    ///
    /// Returns `None` if the lines are parallel or collinear.
    #[inline]
    pub fn intersection(
        p1: &impl Coord,
        p2: &impl Coord,
        q1: &impl Coord,
        q2: &impl Coord,
    ) -> Option<CoordinateXY> {
        CGAlgorithmsDD::intersection(p1, p2, q1, q2)
    }

    /// Computes the intersection point of an infinite line (`line1-line2`) and a line segment
    /// (`seg1-seg2`), returning `None` if they do not intersect (`Intersection::intersectionLineSegment`).
    ///
    /// If the segment is collinear with the line, `seg1` is returned.
    pub fn intersection_line_segment(
        line1: &impl Coord,
        line2: &impl Coord,
        seg1: &impl Coord,
        seg2: &impl Coord,
    ) -> Option<CoordinateXY> {
        let orient_s1 = Orientation::index(line1, line2, seg1);
        if orient_s1 == 0 {
            return Some(seg1.to_xy());
        }

        let orient_s2 = Orientation::index(line1, line2, seg2);
        if orient_s2 == 0 {
            return Some(seg2.to_xy());
        }

        // If segment lies completely on one side of the line, it does not intersect
        if (orient_s1 > 0 && orient_s2 > 0) || (orient_s1 < 0 && orient_s2 < 0) {
            return None;
        }

        // Segment crosses the line: compute full line-line intersection
        if let Some(int_pt) = Self::intersection(line1, line2, seg1, seg2) {
            return Some(int_pt);
        }

        // Robustness fallback: choose the segment endpoint closest to the line
        let dist1 = Distance::point_to_line_perpendicular(seg1, line1, line2);
        let dist2 = Distance::point_to_line_perpendicular(seg2, line1, line2);
        if dist1 < dist2 {
            Some(seg1.to_xy())
        } else {
            Some(seg2.to_xy())
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn line_and_line_segment_intersections() {
        let l1 = CoordinateXY::new(0.0, 0.0);
        let l2 = CoordinateXY::new(10.0, 0.0);

        // Crossing segment
        assert_eq!(
            Intersection::intersection_line_segment(
                &l1,
                &l2,
                &CoordinateXY::new(3.0, -5.0),
                &CoordinateXY::new(3.0, 5.0),
            ),
            Some(CoordinateXY::new(3.0, 0.0))
        );

        // Crossing outside line1..line2 still intersects the infinite line
        assert_eq!(
            Intersection::intersection_line_segment(
                &l1,
                &l2,
                &CoordinateXY::new(100.0, -2.0),
                &CoordinateXY::new(100.0, 2.0),
            ),
            Some(CoordinateXY::new(100.0, 0.0))
        );

        // Disjoint segment on one side
        assert_eq!(
            Intersection::intersection_line_segment(
                &l1,
                &l2,
                &CoordinateXY::new(1.0, 1.0),
                &CoordinateXY::new(5.0, 3.0),
            ),
            None
        );

        // Endpoint on line
        assert_eq!(
            Intersection::intersection_line_segment(
                &l1,
                &l2,
                &CoordinateXY::new(4.0, 0.0),
                &CoordinateXY::new(4.0, 7.0),
            ),
            Some(CoordinateXY::new(4.0, 0.0))
        );
        assert_eq!(
            Intersection::intersection_line_segment(
                &l1,
                &l2,
                &CoordinateXY::new(4.0, 7.0),
                &CoordinateXY::new(4.0, 0.0),
            ),
            Some(CoordinateXY::new(4.0, 0.0))
        );

        // Collinear segment returns seg1
        assert_eq!(
            Intersection::intersection_line_segment(
                &l1,
                &l2,
                &CoordinateXY::new(2.0, 0.0),
                &CoordinateXY::new(8.0, 0.0),
            ),
            Some(CoordinateXY::new(2.0, 0.0))
        );
    }
}
