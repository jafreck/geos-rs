//! Planar triangle primitive (`geos::geom::Triangle`) matching GEOS 3.15.1
//! (`include/geos/geom/Triangle.h` and `src/geom/Triangle.cpp`).

use crate::core::coord::{Coord, CoordinateXY};
use crate::core::dd::DD;
use crate::core::line_segment::orientation_index_xy;

#[inline]
fn det(m00: f64, m01: f64, m10: f64, m11: f64) -> f64 {
    m00 * m11 - m01 * m10
}

#[inline]
fn det_dd(x1: DD, y1: DD, x2: DD, y2: DD) -> DD {
    (x1 * y2) - (y1 * x2)
}

#[inline]
fn angle_is_acute(p0: &CoordinateXY, p1: &CoordinateXY, p2: &CoordinateXY) -> bool {
    let dx0 = p0.x - p1.x;
    let dy0 = p0.y - p1.y;
    let dx1 = p2.x - p1.x;
    let dy1 = p2.y - p1.y;
    (dx0 * dx1 + dy0 * dy1) > 0.0
}

/// Represents a planar triangle defined by three 2D vertices (`geos::geom::Triangle`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Triangle {
    /// First triangle vertex.
    pub p0: CoordinateXY,
    /// Second triangle vertex.
    pub p1: CoordinateXY,
    /// Third triangle vertex.
    pub p2: CoordinateXY,
}

impl Triangle {
    /// Creates a new `Triangle` from three [`CoordinateXY`] vertices.
    #[inline]
    pub const fn new(p0: CoordinateXY, p1: CoordinateXY, p2: CoordinateXY) -> Self {
        Self { p0, p1, p2 }
    }

    /// Creates a new `Triangle` from any three [`Coord`] vertices.
    #[inline]
    pub fn from_coords(p0: &impl Coord, p1: &impl Coord, p2: &impl Coord) -> Self {
        Self {
            p0: p0.to_xy(),
            p1: p1.to_xy(),
            p2: p2.to_xy(),
        }
    }

    /// Computes the incentre of this triangle (point equidistant from all three sides).
    #[inline]
    pub fn in_centre(&self) -> CoordinateXY {
        Self::in_centre_of(&self.p0, &self.p1, &self.p2)
    }

    /// Computes the incentre of the triangle `(p0, p1, p2)`.
    pub fn in_centre_of(p0: &CoordinateXY, p1: &CoordinateXY, p2: &CoordinateXY) -> CoordinateXY {
        let len0 = p1.distance(p2);
        let len1 = p0.distance(p2);
        let len2 = p0.distance(p1);
        let circum = len0 + len1 + len2;
        let in_centre_x = (len0 * p0.x + len1 * p1.x + len2 * p2.x) / circum;
        let in_centre_y = (len0 * p0.y + len1 * p1.y + len2 * p2.y) / circum;
        CoordinateXY::new(in_centre_x, in_centre_y)
    }

    /// Computes the circumcentre of this triangle using Shewchuk's origin-shifted formula.
    #[inline]
    pub fn circumcentre(&self) -> CoordinateXY {
        Self::circumcentre_of(&self.p0, &self.p1, &self.p2)
    }

    /// Computes the circumcentre of triangle `(p0, p1, p2)` in standard `f64` precision.
    pub fn circumcentre_of(
        p0: &CoordinateXY,
        p1: &CoordinateXY,
        p2: &CoordinateXY,
    ) -> CoordinateXY {
        let cx = p2.x;
        let cy = p2.y;
        let ax = p0.x - cx;
        let ay = p0.y - cy;
        let bx = p1.x - cx;
        let by = p1.y - cy;

        let denom = 2.0 * det(ax, ay, bx, by);
        let numx = det(ay, ax * ax + ay * ay, by, bx * bx + by * by);
        let numy = det(ax, ax * ax + ay * ay, bx, bx * bx + by * by);

        let ccx = cx - numx / denom;
        let ccy = cy + numy / denom;
        CoordinateXY::new(ccx, ccy)
    }

    /// Computes the circumcentre of this triangle using 106-bit [`DD`] arithmetic
    /// (`Triangle::circumcentreDD` / `CGAlgorithmsDD::circumcentreDD`).
    #[inline]
    pub fn circumcentre_dd(&self) -> CoordinateXY {
        Self::circumcentre_dd_of(&self.p0, &self.p1, &self.p2)
    }

    /// Computes the circumcentre of triangle `(a, b, c)` using 106-bit [`DD`] arithmetic.
    pub fn circumcentre_dd_of(
        a: &CoordinateXY,
        b: &CoordinateXY,
        c: &CoordinateXY,
    ) -> CoordinateXY {
        if a == b && a == c {
            return *a;
        }
        let ax = DD::from_f64(a.x) - DD::from_f64(c.x);
        let ay = DD::from_f64(a.y) - DD::from_f64(c.y);
        let bx = DD::from_f64(b.x) - DD::from_f64(c.x);
        let by = DD::from_f64(b.y) - DD::from_f64(c.y);

        let denom = DD::from_f64(2.0) * det_dd(ax, ay, bx, by);
        let asqr = (ax * ax) + (ay * ay);
        let bsqr = (bx * bx) + (by * by);
        let numx = det_dd(ay, asqr, by, bsqr);
        let numy = det_dd(ax, asqr, bx, bsqr);
        let ccx = (DD::from_f64(c.x) - (numx / denom)).to_double();
        let ccy = (DD::from_f64(c.y) + (numy / denom)).to_double();
        CoordinateXY::new(ccx, ccy)
    }

    /// Computes the circumradius of this triangle (`f64::INFINITY` if degenerate).
    #[inline]
    pub fn circumradius(&self) -> f64 {
        Self::circumradius_of(&self.p0, &self.p1, &self.p2)
    }

    /// Computes the circumradius of triangle `(a, b, c)` (`f64::INFINITY` if area is `0.0`).
    pub fn circumradius_of(a: &CoordinateXY, b: &CoordinateXY, c: &CoordinateXY) -> f64 {
        let side_a = a.distance(b);
        let side_b = b.distance(c);
        let side_c = c.distance(a);
        let tri_area = Self::area_of(a, b, c);
        if tri_area == 0.0 {
            return f64::INFINITY;
        }
        (side_a * side_b * side_c) / (4.0 * tri_area)
    }

    /// Tests whether this triangle has at least two equal-length sides (`Triangle::isIsoceles`).
    pub fn is_isosceles(&self) -> bool {
        let len0 = self.p1.distance(&self.p2);
        let len1 = self.p0.distance(&self.p2);
        let len2 = self.p0.distance(&self.p1);
        len0 == len1 || len1 == len2 || len2 == len0
    }

    /// Tests whether all three interior angles of this triangle are strictly acute.
    #[inline]
    pub fn is_acute(&self) -> bool {
        Self::is_acute_of(&self.p0, &self.p1, &self.p2)
    }

    /// Tests whether all three interior angles of triangle `(a, b, c)` are strictly acute.
    pub fn is_acute_of(a: &CoordinateXY, b: &CoordinateXY, c: &CoordinateXY) -> bool {
        angle_is_acute(a, b, c) && angle_is_acute(b, c, a) && angle_is_acute(c, a, b)
    }

    /// Tests whether this triangle is oriented counter-clockwise.
    #[inline]
    pub fn is_ccw(&self) -> bool {
        Self::is_ccw_of(&self.p0, &self.p1, &self.p2)
    }

    /// Tests whether triangle `(a, b, c)` is oriented counter-clockwise.
    #[inline]
    pub fn is_ccw_of(a: &CoordinateXY, b: &CoordinateXY, c: &CoordinateXY) -> bool {
        orientation_index_xy(a.x, a.y, b.x, b.y, c.x, c.y) == 1
    }

    /// Tests whether point `p` intersects (lies inside or on the boundary of) this triangle.
    #[inline]
    pub fn intersects(&self, p: &CoordinateXY) -> bool {
        Self::intersects_of(&self.p0, &self.p1, &self.p2, p)
    }

    /// Tests whether point `p` intersects triangle `(a, b, c)`.
    pub fn intersects_of(
        a: &CoordinateXY,
        b: &CoordinateXY,
        c: &CoordinateXY,
        p: &CoordinateXY,
    ) -> bool {
        let exterior_index = if Self::is_ccw_of(a, b, c) { -1 } else { 1 };
        if exterior_index == orientation_index_xy(a.x, a.y, b.x, b.y, p.x, p.y) {
            return false;
        }
        if exterior_index == orientation_index_xy(b.x, b.y, c.x, c.y, p.x, p.y) {
            return false;
        }
        if exterior_index == orientation_index_xy(c.x, c.y, a.x, a.y, p.x, p.y) {
            return false;
        }
        true
    }

    /// Computes the length of the longest side of this triangle.
    #[inline]
    pub fn longest_side_length(&self) -> f64 {
        Self::longest_side_length_of(&self.p0, &self.p1, &self.p2)
    }

    /// Computes the length of the longest side of triangle `(a, b, c)`.
    pub fn longest_side_length_of(a: &CoordinateXY, b: &CoordinateXY, c: &CoordinateXY) -> f64 {
        let len_ab = a.distance(b);
        let len_bc = b.distance(c);
        let len_ca = c.distance(a);
        let mut max_len = len_ab;
        if len_bc > max_len {
            max_len = len_bc;
        }
        if len_ca > max_len {
            max_len = len_ca;
        }
        max_len
    }

    /// Computes the perimeter length of this triangle.
    #[inline]
    pub fn length(&self) -> f64 {
        Self::length_of(&self.p0, &self.p1, &self.p2)
    }

    /// Computes the perimeter length of triangle `(a, b, c)`.
    #[inline]
    pub fn length_of(a: &CoordinateXY, b: &CoordinateXY, c: &CoordinateXY) -> f64 {
        a.distance(b) + b.distance(c) + c.distance(a)
    }

    /// Computes the non-negative 2D area of this triangle.
    #[inline]
    pub fn area(&self) -> f64 {
        Self::area_of(&self.p0, &self.p1, &self.p2)
    }

    /// Computes the non-negative 2D area of triangle `(a, b, c)`.
    #[inline]
    pub fn area_of(a: &CoordinateXY, b: &CoordinateXY, c: &CoordinateXY) -> f64 {
        (((c.x - a.x) * (b.y - a.y) - (b.x - a.x) * (c.y - a.y)) / 2.0).abs()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn right_triangle_properties() {
        let tri = Triangle::new(
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(3.0, 0.0),
            CoordinateXY::new(0.0, 4.0),
        );
        assert!(tri.is_ccw());
        assert!(!tri.is_acute());
        assert!(!tri.is_isosceles());
        assert!((tri.area() - 6.0).abs() < 1e-12);
        assert!((tri.length() - 12.0).abs() < 1e-12);
        assert!((tri.longest_side_length() - 5.0).abs() < 1e-12);
        assert!((tri.circumradius() - 2.5).abs() < 1e-12);

        let cc = tri.circumcentre();
        let cc_dd = tri.circumcentre_dd();
        assert!((cc.x - 1.5).abs() < 1e-12 && (cc.y - 2.0).abs() < 1e-12);
        assert!((cc_dd.x - 1.5).abs() < 1e-12 && (cc_dd.y - 2.0).abs() < 1e-12);

        // Incentre of 3-4-5 right triangle is (1, 1)
        let ic = tri.in_centre();
        assert!((ic.x - 1.0).abs() < 1e-12 && (ic.y - 1.0).abs() < 1e-12);

        assert!(tri.intersects(&CoordinateXY::new(1.0, 1.0)));
        assert!(tri.intersects(&CoordinateXY::new(0.0, 0.0)));
        assert!(tri.intersects(&CoordinateXY::new(1.5, 2.0)));
        assert!(!tri.intersects(&CoordinateXY::new(2.0, 2.0)));
    }

    #[test]
    fn acute_isosceles_cw_and_degenerate() {
        let eq = Triangle::new(
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(2.0, 0.0),
            CoordinateXY::new(1.0, 3.0_f64.sqrt()),
        );
        assert!(eq.is_acute());
        assert!(eq.is_isosceles());
        assert!(eq.is_ccw());

        // CW orientation still intersects interior points
        let cw = Triangle::new(
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(0.0, 4.0),
            CoordinateXY::new(4.0, 0.0),
        );
        assert!(!cw.is_ccw());
        assert!(cw.is_isosceles());
        assert!(cw.intersects(&CoordinateXY::new(1.0, 1.0)));
        assert!(!cw.intersects(&CoordinateXY::new(3.0, 3.0)));

        // Degenerate (collinear) triangle has infinite circumradius
        let deg = Triangle::new(
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(1.0, 1.0),
            CoordinateXY::new(2.0, 2.0),
        );
        assert_eq!(deg.area(), 0.0);
        assert!(deg.circumradius().is_infinite());

        // Identical vertices in circumcentre_dd returns the point
        let pt = CoordinateXY::new(7.0, 9.0);
        assert_eq!(Triangle::circumcentre_dd_of(&pt, &pt, &pt), pt);

        // Large-coordinate triangle where DD maintains circumcentre accuracy
        let off = 1e7;
        let large = Triangle::new(
            CoordinateXY::new(off, off),
            CoordinateXY::new(off + 10.0, off),
            CoordinateXY::new(off, off + 10.0),
        );
        let cc_dd = large.circumcentre_dd();
        assert!((cc_dd.x - (off + 5.0)).abs() < 1e-9);
        assert!((cc_dd.y - (off + 5.0)).abs() < 1e-9);
    }
}
