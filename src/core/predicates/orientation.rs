//! Orientation predicates for point triplets and rings matching GEOS 3.15.1
//! (`include/geos/algorithm/Orientation.h` and `src/algorithm/Orientation.cpp`).

use crate::core::coord::{Coord, CoordinateXY};
use crate::core::coord_seq::CoordinateSequence;
use crate::core::error::GeosResult;
use crate::core::predicates::cg_algorithms_dd::CGAlgorithmsDD;

/// Functions to compute the orientation of point triplets and rings
/// (`geos::algorithm::Orientation`).
pub struct Orientation;

impl Orientation {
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

    /// Returns the orientation index of `q` relative to the directed line `p1 -> p2`:
    /// - [`Self::COUNTERCLOCKWISE`] / [`Self::LEFT`] (`1`)
    /// - [`Self::CLOCKWISE`] / [`Self::RIGHT`] (`-1`)
    /// - [`Self::COLLINEAR`] / [`Self::STRAIGHT`] (`0`)
    ///
    /// Infallible variant for validated finite coordinates (returns `0` on non-finite input).
    /// Use [`Self::try_index`] when non-finite `q` must return [`crate::core::GeosError::IllegalArgument`].
    #[inline]
    pub fn index(p1: &impl Coord, p2: &impl Coord, q: &impl Coord) -> i32 {
        CGAlgorithmsDD::orientation_index_xy_unchecked(p1.x(), p1.y(), p2.x(), p2.y(), q.x(), q.y())
    }

    /// Checked variant of [`Self::index`] matching C++ `Orientation::index`, returning
    /// `Err(GeosError::IllegalArgument)` if `q` has non-finite ordinates.
    #[inline]
    pub fn try_index(p1: &impl Coord, p2: &impl Coord, q: &impl Coord) -> GeosResult<i32> {
        CGAlgorithmsDD::orientation_index(p1, p2, q)
    }

    /// Checked scalar variant of [`Self::index`].
    #[inline]
    pub fn try_index_xy(
        p1x: f64,
        p1y: f64,
        p2x: f64,
        p2y: f64,
        qx: f64,
        qy: f64,
    ) -> GeosResult<i32> {
        CGAlgorithmsDD::orientation_index_xy(p1x, p1y, p2x, p2y, qx, qy)
    }

    /// Computes whether a closed ring defined by `ring` is oriented counter-clockwise
    /// (`Orientation::isCCW`).
    ///
    /// Assumes the first and last points are equal. Handles repeated points and collapsed
    /// flat segments along the top of the ring. Returns `false` if fewer than 4 points or flat.
    pub fn is_ccw(ring: &CoordinateSequence) -> bool {
        // # of points without closing endpoint
        if ring.len() < 4 {
            return false;
        }
        let n_pts = ring.len() - 1;

        // Find first highest point after a lower point (a rising segment).
        let mut up_hi_pt = ring.get_xy(0);
        let mut up_low_pt = CoordinateXY::NULL;

        let mut prev_y = up_hi_pt.y;
        let mut i_up_hi = 0usize;
        for i in 1..=n_pts {
            let py = ring.get_y(i);
            if py > prev_y && py >= up_hi_pt.y {
                i_up_hi = i;
                up_hi_pt = ring.get_xy(i);
                up_low_pt = ring.get_xy(i - 1);
            }
            prev_y = py;
        }

        // Check if ring is flat and return default value if so
        if i_up_hi == 0 {
            return false;
        }

        // Find the next lower point after the high point (a falling segment)
        let mut i_down_low = i_up_hi;
        loop {
            i_down_low = (i_down_low + 1) % n_pts;
            if i_down_low == i_up_hi || ring.get_y(i_down_low) != up_hi_pt.y {
                break;
            }
        }

        let down_low_pt = ring.get_xy(i_down_low);
        let i_down_hi = if i_down_low > 0 {
            i_down_low - 1
        } else {
            n_pts - 1
        };
        let down_hi_pt = ring.get_xy(i_down_hi);

        if up_hi_pt.equals_2d(&down_hi_pt) {
            // Pointed cap: check for degenerate A-B-A cap
            if up_low_pt.equals_2d(&up_hi_pt)
                || down_low_pt.equals_2d(&up_hi_pt)
                || up_low_pt.equals_2d(&down_low_pt)
            {
                return false;
            }

            let orient = Self::index(&up_low_pt, &up_hi_pt, &down_low_pt);
            orient == Self::COUNTERCLOCKWISE
        } else {
            // Flat cap: direction of flat top determines orientation
            let del_x = down_hi_pt.x - up_hi_pt.x;
            del_x < 0.0
        }
    }

    /// Computes whether a closed ring slice is oriented counter-clockwise.
    pub fn is_ccw_slice<C: Coord>(ring: &[C]) -> bool {
        if ring.len() < 4 {
            return false;
        }
        let n_pts = ring.len() - 1;

        let mut up_hi_pt = ring[0].to_xy();
        let mut up_low_pt = CoordinateXY::NULL;

        let mut prev_y = up_hi_pt.y;
        let mut i_up_hi = 0usize;
        for i in 1..=n_pts {
            let py = ring[i].y();
            if py > prev_y && py >= up_hi_pt.y {
                i_up_hi = i;
                up_hi_pt = ring[i].to_xy();
                up_low_pt = ring[i - 1].to_xy();
            }
            prev_y = py;
        }

        if i_up_hi == 0 {
            return false;
        }

        let mut i_down_low = i_up_hi;
        loop {
            i_down_low = (i_down_low + 1) % n_pts;
            if i_down_low == i_up_hi || ring[i_down_low].y() != up_hi_pt.y {
                break;
            }
        }

        let down_low_pt = ring[i_down_low].to_xy();
        let i_down_hi = if i_down_low > 0 {
            i_down_low - 1
        } else {
            n_pts - 1
        };
        let down_hi_pt = ring[i_down_hi].to_xy();

        if up_hi_pt.equals_2d(&down_hi_pt) {
            if up_low_pt.equals_2d(&up_hi_pt)
                || down_low_pt.equals_2d(&up_hi_pt)
                || up_low_pt.equals_2d(&down_low_pt)
            {
                return false;
            }
            Self::index(&up_low_pt, &up_hi_pt, &down_low_pt) == Self::COUNTERCLOCKWISE
        } else {
            (down_hi_pt.x - up_hi_pt.x) < 0.0
        }
    }

    /// Tests whether a ring defined by `ring` is oriented counter-clockwise using the signed
    /// Shoelace area (`Orientation::isCCWArea`, matching `Area::ofRingSigned(ring) < 0`).
    pub fn is_ccw_area(ring: &CoordinateSequence) -> bool {
        let n = ring.len();
        if n < 3 {
            return false;
        }
        let mut p1 = ring.get_xy(0);
        let mut p2 = ring.get_xy(1);
        let x0 = p1.x;
        p2.x -= x0;
        let mut sum = 0.0;
        for i in 1..(n - 1) {
            let p0_y = p1.y;
            p1.x = p2.x;
            p1.y = p2.y;
            p2 = ring.get_xy(i + 1);
            p2.x -= x0;
            sum += p1.x * (p0_y - p2.y);
        }
        (sum / 2.0) < 0.0
    }

    /// Slice variant of [`Self::is_ccw_area`].
    pub fn is_ccw_area_slice<C: Coord>(ring: &[C]) -> bool {
        let n = ring.len();
        if n < 3 {
            return false;
        }
        let x0 = ring[0].x();
        let mut sum = 0.0;
        for i in 1..(n - 1) {
            let x = ring[i].x() - x0;
            let y1 = ring[i + 1].y();
            let y2 = ring[i - 1].y();
            sum += x * (y2 - y1);
        }
        (sum / 2.0) < 0.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn orientation_index_and_try_index() {
        let a = CoordinateXY::new(0.0, 0.0);
        let b = CoordinateXY::new(1.0, 1.0);
        assert_eq!(
            Orientation::index(&a, &b, &CoordinateXY::new(0.0, 1.0)),
            Orientation::COUNTERCLOCKWISE
        );
        assert_eq!(
            Orientation::index(&a, &b, &CoordinateXY::new(1.0, 0.0)),
            Orientation::CLOCKWISE
        );
        assert_eq!(
            Orientation::index(&a, &b, &CoordinateXY::new(2.0, 2.0)),
            Orientation::COLLINEAR
        );
        assert_eq!(
            Orientation::try_index(&a, &b, &CoordinateXY::new(0.0, 1.0)).unwrap(),
            Orientation::LEFT
        );
        assert!(Orientation::try_index(&a, &b, &CoordinateXY::new(f64::NAN, 0.0)).is_err());
    }

    #[test]
    fn is_ccw_pointed_flat_repeated_and_degenerate() {
        // CCW square (flat top)
        let ccw_sq = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(10.0, 10.0),
            CoordinateXY::new(0.0, 10.0),
            CoordinateXY::new(0.0, 0.0),
        ]);
        assert!(Orientation::is_ccw(&ccw_sq));
        assert!(Orientation::is_ccw_area(&ccw_sq));

        // CW square (flat top)
        let cw_sq = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(0.0, 10.0),
            CoordinateXY::new(10.0, 10.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(0.0, 0.0),
        ]);
        assert!(!Orientation::is_ccw(&cw_sq));
        assert!(!Orientation::is_ccw_area(&cw_sq));

        // Pointed top diamond CCW starting at top vertex (tests wrap-around)
        let ccw_diamond = CoordinateSequence::from_xy(&[
            CoordinateXY::new(5.0, 10.0),
            CoordinateXY::new(0.0, 5.0),
            CoordinateXY::new(5.0, 0.0),
            CoordinateXY::new(10.0, 5.0),
            CoordinateXY::new(5.0, 10.0),
        ]);
        assert!(Orientation::is_ccw(&ccw_diamond));
        assert!(Orientation::is_ccw_area(&ccw_diamond));

        // Repeated points along top
        let ccw_rep = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(10.0, 10.0),
            CoordinateXY::new(10.0, 10.0),
            CoordinateXY::new(0.0, 10.0),
            CoordinateXY::new(0.0, 0.0),
        ]);
        assert!(Orientation::is_ccw(&ccw_rep));
        assert!(Orientation::is_ccw_slice(&ccw_rep.to_vec_xy()));
        assert!(Orientation::is_ccw_area_slice(&ccw_rep.to_vec_xy()));

        // Too few points
        let short = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(0.0, 0.0),
        ]);
        assert!(!Orientation::is_ccw(&short));

        // Flat / collinear ring
        let flat = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 5.0),
            CoordinateXY::new(5.0, 5.0),
            CoordinateXY::new(10.0, 5.0),
            CoordinateXY::new(0.0, 5.0),
        ]);
        assert!(!Orientation::is_ccw(&flat));
        assert!(!Orientation::is_ccw_area(&flat));

        // Spike at top (A-B-A cap)
        let spike = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(5.0, 10.0),
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(0.0, 0.0),
        ]);
        assert!(!Orientation::is_ccw(&spike));
    }

    #[test]
    fn is_ccw_area_self_intersecting_bowtie() {
        // Bowtie where larger loop is CCW and smaller loop is CW
        let bowtie = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(10.0, 10.0),
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(-1.0, 0.0),
            CoordinateXY::new(-1.0, -1.0),
            CoordinateXY::new(0.0, 0.0),
        ]);
        assert!(Orientation::is_ccw_area(&bowtie));
    }
}
