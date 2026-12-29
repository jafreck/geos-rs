//! Coordinate-level distance functions matching GEOS 3.15.1
//! (`include/geos/algorithm/Distance.h` and `src/algorithm/Distance.cpp`).

use crate::core::coord::Coord;
use crate::core::coord_seq::CoordinateSequence;
use crate::core::envelope::Envelope;
use crate::core::error::{GeosError, GeosResult};

#[inline]
fn cpp_min(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

/// Functions to compute distances between basic geometric primitives
/// (`geos::algorithm::Distance`).
pub struct Distance;

impl Distance {
    /// Computes the Euclidean distance from point `p` to line segment `a-b`
    /// (`Distance::pointToSegment`).
    pub fn point_to_segment(p: &impl Coord, a: &impl Coord, b: &impl Coord) -> f64 {
        if a.equals_2d(b) {
            return p.distance(a);
        }

        let bx_ax = b.x() - a.x();
        let by_ay = b.y() - a.y();
        let len2 = bx_ax * bx_ax + by_ay * by_ay;

        let r = ((p.x() - a.x()) * bx_ax + (p.y() - a.y()) * by_ay) / len2;

        if r <= 0.0 {
            return p.distance(a);
        }
        if r >= 1.0 {
            return p.distance(b);
        }

        let s = ((a.y() - p.y()) * bx_ax - (a.x() - p.x()) * by_ay) / len2;
        s.abs() * len2.sqrt()
    }

    /// Computes the perpendicular distance from point `p` to the infinite line containing `a-b`
    /// (`Distance::pointToLinePerpendicular`).
    #[inline]
    pub fn point_to_line_perpendicular(p: &impl Coord, a: &impl Coord, b: &impl Coord) -> f64 {
        let bx_ax = b.x() - a.x();
        let by_ay = b.y() - a.y();
        let len2 = bx_ax * bx_ax + by_ay * by_ay;
        let s = ((a.y() - p.y()) * bx_ax - (a.x() - p.x()) * by_ay) / len2;
        s.abs() * len2.sqrt()
    }

    /// Computes the signed perpendicular distance from point `p` to the directed infinite line `a->b`
    /// (`Distance::pointToLinePerpendicularSigned`).
    #[inline]
    pub fn point_to_line_perpendicular_signed(
        p: &impl Coord,
        a: &impl Coord,
        b: &impl Coord,
    ) -> f64 {
        let bx_ax = b.x() - a.x();
        let by_ay = b.y() - a.y();
        let len2 = bx_ax * bx_ax + by_ay * by_ay;
        let s = ((a.y() - p.y()) * bx_ax - (a.x() - p.x()) * by_ay) / len2;
        s * len2.sqrt()
    }

    /// Computes the distance between line segment `a-b` and line segment `c-d`
    /// (`Distance::segmentToSegment`).
    pub fn segment_to_segment(
        a: &impl Coord,
        b: &impl Coord,
        c: &impl Coord,
        d: &impl Coord,
    ) -> f64 {
        // Check for zero-length segments
        if a.equals_2d(b) {
            return Self::point_to_segment(a, c, d);
        }
        if c.equals_2d(d) {
            return Self::point_to_segment(d, a, b);
        }

        let mut no_intersection = false;

        if !Envelope::intersects_bounds(a, b, c, d) {
            no_intersection = true;
        } else {
            let denom = (b.x() - a.x()) * (d.y() - c.y()) - (b.y() - a.y()) * (d.x() - c.x());

            if denom == 0.0 {
                no_intersection = true;
            } else {
                let r_num = (a.y() - c.y()) * (d.x() - c.x()) - (a.x() - c.x()) * (d.y() - c.y());
                let s_num = (a.y() - c.y()) * (b.x() - a.x()) - (a.x() - c.x()) * (b.y() - a.y());

                let s = s_num / denom;
                let r = r_num / denom;

                if r < 0.0 || r > 1.0 || s < 0.0 || s > 1.0 {
                    no_intersection = true;
                }
            }
        }

        if no_intersection {
            return cpp_min(
                Self::point_to_segment(a, c, d),
                cpp_min(
                    Self::point_to_segment(b, c, d),
                    cpp_min(
                        Self::point_to_segment(c, a, b),
                        Self::point_to_segment(d, a, b),
                    ),
                ),
            );
        }

        0.0
    }

    /// Computes the minimum distance from point `p` to a contiguous sequence of line segments
    /// (`Distance::pointToSegmentString`).
    ///
    /// Returns `Err(GeosError::IllegalArgument)` if `seq` is empty.
    pub fn point_to_segment_string(p: &impl Coord, seq: &CoordinateSequence) -> GeosResult<f64> {
        if seq.is_empty() {
            return Err(GeosError::illegal_argument(
                "Line array must contain at least one vertex",
            ));
        }

        let mut min_distance = p.distance(&seq.get_xy(0));
        for i in 0..(seq.len() - 1) {
            let si = seq.get_xy(i);
            let si1 = seq.get_xy(i + 1);
            let dist = Self::point_to_segment(p, &si, &si1);
            if dist < min_distance {
                min_distance = dist;
            }
        }
        Ok(min_distance)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::coord::CoordinateXY;

    #[test]
    fn point_to_segment_and_line() {
        let a = CoordinateXY::new(0.0, 0.0);
        let b = CoordinateXY::new(10.0, 0.0);

        // Interior projection
        assert_eq!(
            Distance::point_to_segment(&CoordinateXY::new(5.0, 3.0), &a, &b),
            3.0
        );
        // Before start endpoint
        assert_eq!(
            Distance::point_to_segment(&CoordinateXY::new(-3.0, 4.0), &a, &b),
            5.0
        );
        // Past end endpoint
        assert_eq!(
            Distance::point_to_segment(&CoordinateXY::new(13.0, 4.0), &a, &b),
            5.0
        );
        // Zero-length segment
        assert_eq!(
            Distance::point_to_segment(&CoordinateXY::new(3.0, 4.0), &a, &a),
            5.0
        );

        // Perpendicular distances
        assert_eq!(
            Distance::point_to_line_perpendicular(&CoordinateXY::new(50.0, 4.0), &a, &b),
            4.0
        );
        assert_eq!(
            Distance::point_to_line_perpendicular_signed(&CoordinateXY::new(5.0, 4.0), &a, &b),
            -4.0
        );
        assert_eq!(
            Distance::point_to_line_perpendicular_signed(&CoordinateXY::new(5.0, -4.0), &a, &b),
            4.0
        );
    }

    #[test]
    fn segment_to_segment_and_string() {
        let a = CoordinateXY::new(0.0, 0.0);
        let b = CoordinateXY::new(10.0, 10.0);
        let c = CoordinateXY::new(0.0, 10.0);
        let d = CoordinateXY::new(10.0, 0.0);
        // Intersecting segments
        assert_eq!(Distance::segment_to_segment(&a, &b, &c, &d), 0.0);

        // Parallel segments
        assert_eq!(
            Distance::segment_to_segment(
                &CoordinateXY::new(0.0, 0.0),
                &CoordinateXY::new(10.0, 0.0),
                &CoordinateXY::new(0.0, 5.0),
                &CoordinateXY::new(10.0, 5.0),
            ),
            5.0
        );

        // Disjoint non-parallel segments
        assert_eq!(
            Distance::segment_to_segment(
                &CoordinateXY::new(0.0, 0.0),
                &CoordinateXY::new(1.0, 0.0),
                &CoordinateXY::new(4.0, 4.0),
                &CoordinateXY::new(4.0, 8.0),
            ),
            5.0
        );

        // Degenerate zero-length segment
        assert_eq!(
            Distance::segment_to_segment(
                &a,
                &a,
                &CoordinateXY::new(3.0, 4.0),
                &CoordinateXY::new(3.0, 10.0)
            ),
            5.0
        );

        // Segment string
        let empty = CoordinateSequence::xy(0);
        assert!(Distance::point_to_segment_string(&a, &empty).is_err());

        let single = CoordinateSequence::from_xy(&[CoordinateXY::new(3.0, 4.0)]);
        assert_eq!(Distance::point_to_segment_string(&a, &single).unwrap(), 5.0);

        let poly = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(10.0, 10.0),
        ]);
        assert_eq!(
            Distance::point_to_segment_string(&CoordinateXY::new(8.0, 5.0), &poly).unwrap(),
            2.0
        );
    }
}
