//! Topological predicates for polygonal ring intersection nodes
//! (`geos::algorithm::PolygonNodeTopology`) matching GEOS 3.15.1
//! (`include/geos/algorithm/PolygonNodeTopology.h` and
//! `src/algorithm/PolygonNodeTopology.cpp`).

use crate::core::{Coord, Orientation, Quadrant};

/// Functions to compute topological information about nodes (ring intersections)
/// in polygonal geometry (`geos::algorithm::PolygonNodeTopology`).
pub struct PolygonNodeTopology;

impl PolygonNodeTopology {
    /// Checks whether the segments at a node between two rings (or one ring) cross
    /// (`PolygonNodeTopology::isCrossing`).
    ///
    /// The node is topologically valid if the rings do not cross.
    /// Assumes segments are non-collinear (returns `false` if collinear).
    pub fn is_crossing(
        node_pt: &impl Coord,
        a0: &impl Coord,
        a1: &impl Coord,
        b0: &impl Coord,
        b1: &impl Coord,
    ) -> bool {
        let a0_xy = a0.to_xy();
        let a1_xy = a1.to_xy();
        let (a_lo, a_hi) = if Self::is_angle_greater(node_pt, &a0_xy, &a1_xy) {
            (&a1_xy, &a0_xy)
        } else {
            (&a0_xy, &a1_xy)
        };

        let comp_between0 = Self::compare_between(node_pt, b0, a_lo, a_hi);
        if comp_between0 == 0 {
            return false;
        }
        let comp_between1 = Self::compare_between(node_pt, b1, a_lo, a_hi);
        if comp_between1 == 0 {
            return false;
        }

        comp_between0 != comp_between1
    }

    /// Tests whether segment `node_pt -> b` lies in the interior of a ring corner formed by
    /// `a0 -> node_pt -> a1` (`PolygonNodeTopology::isInteriorSegment`).
    ///
    /// The ring interior is assumed to lie on the right of the corner (a CW shell or CCW hole).
    /// The test segment must not be collinear with the corner segments.
    pub fn is_interior_segment(
        node_pt: &impl Coord,
        a0: &impl Coord,
        a1: &impl Coord,
        b: &impl Coord,
    ) -> bool {
        let a0_xy = a0.to_xy();
        let a1_xy = a1.to_xy();
        let (a_lo, a_hi, is_interior_between) = if Self::is_angle_greater(node_pt, &a0_xy, &a1_xy) {
            (&a1_xy, &a0_xy, false)
        } else {
            (&a0_xy, &a1_xy, true)
        };

        let b_between = Self::is_between(node_pt, b, a_lo, a_hi);
        (b_between && is_interior_between) || (!b_between && !is_interior_between)
    }

    /// Compares the angles of vectors `origin -> p` and `origin -> q` relative to the
    /// positive X-axis at `origin`, with angles increasing CCW (`PolygonNodeTopology::compareAngle`).
    ///
    /// Returns `-1`, `0`, or `1` as `angle(p) <, ==, > angle(q)`.
    pub fn compare_angle(origin: &impl Coord, p: &impl Coord, q: &impl Coord) -> i32 {
        let quadrant_p = Self::quadrant(origin, p);
        let quadrant_q = Self::quadrant(origin, q);

        if quadrant_p > quadrant_q {
            return 1;
        }
        if quadrant_p < quadrant_q {
            return -1;
        }

        // Same quadrant: P > Q if P is CCW of Q around origin
        match Orientation::index(origin, q, p) {
            Orientation::COUNTERCLOCKWISE => 1,
            Orientation::CLOCKWISE => -1,
            _ => 0,
        }
    }

    // ------------------------------------------------------------------------
    // Private helpers
    // ------------------------------------------------------------------------

    fn is_between(origin: &impl Coord, p: &impl Coord, e0: &impl Coord, e1: &impl Coord) -> bool {
        if !Self::is_angle_greater(origin, p, e0) {
            return false;
        }
        !Self::is_angle_greater(origin, p, e1)
    }

    fn compare_between(
        origin: &impl Coord,
        p: &impl Coord,
        e0: &impl Coord,
        e1: &impl Coord,
    ) -> i32 {
        let comp0 = Self::compare_angle(origin, p, e0);
        if comp0 == 0 {
            return 0;
        }
        let comp1 = Self::compare_angle(origin, p, e1);
        if comp1 == 0 {
            return 0;
        }
        if comp0 > 0 && comp1 < 0 {
            return 1;
        }
        -1
    }

    fn is_angle_greater(origin: &impl Coord, p: &impl Coord, q: &impl Coord) -> bool {
        let quadrant_p = Self::quadrant(origin, p);
        let quadrant_q = Self::quadrant(origin, q);

        if quadrant_p > quadrant_q {
            return true;
        }
        if quadrant_p < quadrant_q {
            return false;
        }

        Orientation::index(origin, q, p) == Orientation::COUNTERCLOCKWISE
    }

    #[inline]
    fn quadrant(origin: &impl Coord, p: &impl Coord) -> i32 {
        let dx = p.x() - origin.x();
        let dy = p.y() - origin.y();
        Quadrant::from_deltas(dx, dy)
            .map(Quadrant::as_i32)
            .unwrap_or(0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;

    #[test]
    fn compare_angle_ordering_around_circle() {
        let o = CoordinateXY::new(5.0, 5.0);
        let pts = [
            CoordinateXY::new(6.0, 5.0), // 0 deg (NE)
            CoordinateXY::new(6.0, 6.0), // 45 deg (NE)
            CoordinateXY::new(5.0, 6.0), // 90 deg (NE)
            CoordinateXY::new(4.0, 6.0), // 135 deg (NW)
            CoordinateXY::new(4.0, 5.0), // 180 deg (NW)
            CoordinateXY::new(4.0, 4.0), // 225 deg (SW)
            CoordinateXY::new(5.0, 4.0), // 270 deg (SE)
            CoordinateXY::new(6.0, 4.0), // 315 deg (SE)
        ];

        for i in 0..pts.len() {
            assert_eq!(PolygonNodeTopology::compare_angle(&o, &pts[i], &pts[i]), 0);
            for j in (i + 1)..pts.len() {
                assert_eq!(PolygonNodeTopology::compare_angle(&o, &pts[i], &pts[j]), -1);
                assert_eq!(PolygonNodeTopology::compare_angle(&o, &pts[j], &pts[i]), 1);
            }
        }
    }

    #[test]
    fn crossing_and_non_crossing_nodes() {
        let n = CoordinateXY::new(5.0, 5.0);
        let north = CoordinateXY::new(5.0, 9.0);
        let south = CoordinateXY::new(5.0, 1.0);
        let east = CoordinateXY::new(9.0, 5.0);
        let west = CoordinateXY::new(1.0, 5.0);
        let ne = CoordinateXY::new(8.0, 8.0);
        let nw = CoordinateXY::new(2.0, 8.0);

        // N-S and E-W cross
        assert!(PolygonNodeTopology::is_crossing(
            &n, &south, &north, &west, &east
        ));
        // N-E and S-W do not cross
        assert!(!PolygonNodeTopology::is_crossing(
            &n, &north, &east, &south, &west
        ));
        // N-W and NE-E do not cross
        assert!(!PolygonNodeTopology::is_crossing(
            &n, &north, &west, &ne, &east
        ));
        // NW-E and N-S cross
        assert!(PolygonNodeTopology::is_crossing(
            &n, &nw, &east, &north, &south
        ));
        // Collinear edge returns false
        assert!(!PolygonNodeTopology::is_crossing(
            &n, &south, &north, &north, &east
        ));
    }

    #[test]
    fn interior_segment_cw_corner() {
        // CW shell corner: a0=(5,1) -> node=(5,5) -> a1=(9,5); interior is on the right (SE quadrant)
        let n = CoordinateXY::new(5.0, 5.0);
        let a0 = CoordinateXY::new(5.0, 1.0);
        let a1 = CoordinateXY::new(9.0, 5.0);

        // SE is interior to this CW corner
        assert!(PolygonNodeTopology::is_interior_segment(
            &n,
            &a0,
            &a1,
            &CoordinateXY::new(8.0, 2.0)
        ));
        // NW is exterior
        assert!(!PolygonNodeTopology::is_interior_segment(
            &n,
            &a0,
            &a1,
            &CoordinateXY::new(2.0, 8.0)
        ));
        // NE is exterior
        assert!(!PolygonNodeTopology::is_interior_segment(
            &n,
            &a0,
            &a1,
            &CoordinateXY::new(8.0, 8.0)
        ));

        // Reflex CW corner wrapping across +X axis: a0=(9,5) -> node=(5,5) -> a1=(5,1)
        // Interior is the 270-degree side (NE, NW, SW), exterior is SE
        assert!(PolygonNodeTopology::is_interior_segment(
            &n,
            &a1,
            &a0,
            &CoordinateXY::new(2.0, 8.0)
        ));
        assert!(!PolygonNodeTopology::is_interior_segment(
            &n,
            &a1,
            &a0,
            &CoordinateXY::new(8.0, 2.0)
        ));
    }
}
