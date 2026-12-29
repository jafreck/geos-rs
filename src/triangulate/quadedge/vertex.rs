//! Subdivision site vertex (`geos::triangulate::quadedge::Vertex`) matching GEOS 3.15.1
//! (`include/geos/triangulate/quadedge/Vertex.h` and `src/triangulate/quadedge/Vertex.cpp`).

use std::cmp::Ordering;
use std::fmt;

use crate::core::{
    Coord, CoordKey2D, Coordinate, CoordinateXY, HCoordinate, Location, TrianglePredicate,
};

use crate::triangulate::quadedge::quad_edge::{QuadEdgeArena, QuadEdgeId};

/// Classification of a [`Vertex`] relative to a directed segment `p0 -> p1`
/// (matching `Vertex::LEFT` .. `Vertex::DESTINATION`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(i32)]
pub enum VertexClassification {
    /// Strictly to the left of directed line `p0 -> p1`.
    Left = 0,
    /// Strictly to the right of directed line `p0 -> p1`.
    Right = 1,
    /// Collinear with `p0 -> p1`, beyond `p1`.
    Beyond = 2,
    /// Collinear with `p0 -> p1`, behind `p0`.
    Behind = 3,
    /// Collinear with `p0 -> p1`, strictly between `p0` and `p1`.
    Between = 4,
    /// Coincident with `p0`.
    Origin = 5,
    /// Coincident with `p1`.
    Destination = 6,
}

/// Models a site (node) in a [`crate::triangulate::quadedge::QuadEdgeSubdivision`].
///
/// Mirrors `geos::triangulate::quadedge::Vertex` as a lightweight `Copy` value
/// wrapping [`Coordinate`] (`x`, `y`, and optional `z`).
#[derive(Debug, Clone, Copy, Default)]
pub struct Vertex {
    p: Coordinate,
}

impl Vertex {
    /// Numeric constant for [`VertexClassification::Left`].
    pub const LEFT: i32 = VertexClassification::Left as i32;
    /// Numeric constant for [`VertexClassification::Right`].
    pub const RIGHT: i32 = VertexClassification::Right as i32;
    /// Numeric constant for [`VertexClassification::Beyond`].
    pub const BEYOND: i32 = VertexClassification::Beyond as i32;
    /// Numeric constant for [`VertexClassification::Behind`].
    pub const BEHIND: i32 = VertexClassification::Behind as i32;
    /// Numeric constant for [`VertexClassification::Between`].
    pub const BETWEEN: i32 = VertexClassification::Between as i32;
    /// Numeric constant for [`VertexClassification::Origin`].
    pub const ORIGIN: i32 = VertexClassification::Origin as i32;
    /// Numeric constant for [`VertexClassification::Destination`].
    pub const DESTINATION: i32 = VertexClassification::Destination as i32;

    /// Creates a 2D vertex `(x, y)` (with `z = NaN`).
    #[inline]
    pub const fn new(x: f64, y: f64) -> Self {
        Self {
            p: Coordinate::new(x, y),
        }
    }

    /// Creates a 3D vertex `(x, y, z)`.
    #[inline]
    pub const fn new_xyz(x: f64, y: f64, z: f64) -> Self {
        Self {
            p: Coordinate::new_xyz(x, y, z),
        }
    }

    /// Creates a vertex from a [`Coordinate`].
    #[inline]
    pub const fn from_coordinate(p: Coordinate) -> Self {
        Self { p }
    }

    /// Creates a vertex from any [`Coord`] implementation.
    #[inline]
    pub fn from_coord(p: &impl Coord) -> Self {
        Self { p: p.to_xyz() }
    }

    /// Returns the X ordinate (`Vertex::getX`).
    #[inline]
    pub const fn x(&self) -> f64 {
        self.p.x
    }

    /// Returns the Y ordinate (`Vertex::getY`).
    #[inline]
    pub const fn y(&self) -> f64 {
        self.p.y
    }

    /// Returns the Z ordinate (`Vertex::getZ`).
    #[inline]
    pub const fn z(&self) -> f64 {
        self.p.z
    }

    /// Sets the Z ordinate (`Vertex::setZ`).
    #[inline]
    pub fn set_z(&mut self, z: f64) {
        self.p.z = z;
    }

    /// Returns the underlying [`Coordinate`] (`Vertex::getCoordinate`).
    #[inline]
    pub const fn coordinate(&self) -> &Coordinate {
        &self.p
    }

    /// Returns the 2D projection of this vertex as a [`CoordinateXY`].
    #[inline]
    pub const fn coordinate_xy(&self) -> CoordinateXY {
        CoordinateXY::new(self.p.x, self.p.y)
    }

    /// Returns a total-ordered, hashable 2D key suitable for `BTreeSet`/`HashSet`.
    #[inline]
    pub fn key_2d(&self) -> CoordKey2D {
        self.p.key_2d()
    }

    /// Lexicographic 2D comparison matching `Coordinate::compareTo`.
    #[inline]
    pub fn cmp_2d(&self, other: &Self) -> Ordering {
        self.p.cmp_2d(&other.p)
    }

    /// Tests exact 2D equality (`Vertex::equals(const Vertex&)`).
    #[inline]
    pub fn equals(&self, other: &Self) -> bool {
        self.p.equals_2d(&other.p)
    }

    /// Tests 2D proximity within strictly less than `tolerance`
    /// (`Vertex::equals(const Vertex&, double tolerance)`).
    #[inline]
    pub fn equals_with_tolerance(&self, other: &Self, tolerance: f64) -> bool {
        self.p.distance(&other.p) < tolerance
    }

    /// Classifies this vertex relative to the directed segment `p0 -> p1` (`Vertex::classify`).
    pub fn classify(&self, p0: &Self, p1: &Self) -> VertexClassification {
        let a = p1.sub(p0);
        let b = self.sub(p0);
        let sa = a.cross_product(&b);

        if sa > 0.0 {
            return VertexClassification::Left;
        }
        if sa < 0.0 {
            return VertexClassification::Right;
        }
        if (a.x() * b.x() < 0.0) || (a.y() * b.y() < 0.0) {
            return VertexClassification::Behind;
        }
        if a.magn() < b.magn() {
            return VertexClassification::Beyond;
        }
        if p0.equals(self) {
            return VertexClassification::Origin;
        }
        if p1.equals(self) {
            return VertexClassification::Destination;
        }
        VertexClassification::Between
    }

    /// Computes the 2D cross product `self.x * v.y - self.y * v.x` (`Vertex::crossProduct`).
    #[inline]
    pub fn cross_product(&self, v: &Self) -> f64 {
        self.p.x * v.p.y - self.p.y * v.p.x
    }

    /// Computes the 2D dot product `self.x * v.x + self.y * v.y` (`Vertex::dot`).
    #[inline]
    pub fn dot(&self, v: &Self) -> f64 {
        self.p.x * v.p.x + self.p.y * v.p.y
    }

    /// Computes the scalar product `c * self` (`Vertex::times`).
    #[inline]
    pub fn times(&self, c: f64) -> Self {
        Self::new(c * self.p.x, c * self.p.y)
    }

    /// Computes 2D vector addition `self + v` (`Vertex::sum`).
    #[inline]
    pub fn sum(&self, v: &Self) -> Self {
        Self::new(self.p.x + v.p.x, self.p.y + v.p.y)
    }

    /// Computes 2D vector subtraction `self - v` (`Vertex::sub`).
    #[inline]
    pub fn sub(&self, v: &Self) -> Self {
        Self::new(self.p.x - v.p.x, self.p.y - v.p.y)
    }

    /// Computes the 2D Euclidean norm of this vertex as a vector (`Vertex::magn`).
    #[inline]
    pub fn magn(&self) -> f64 {
        (self.p.x * self.p.x + self.p.y * self.p.y).sqrt()
    }

    /// Returns `k × self = (y, -x)`, perpendicular to `self` (`Vertex::cross`).
    #[inline]
    pub fn cross(&self) -> Self {
        Self::new(self.p.y, -self.p.x)
    }

    // ------------------------------------------------------------------------
    // Geometric primitives
    // ------------------------------------------------------------------------

    /// Tests if this vertex lies strictly inside the circumcircle of the counter-clockwise
    /// triangle `(a, b, c)` (`Vertex::isInCircle`).
    #[inline]
    pub fn is_in_circle(&self, a: &Self, b: &Self, c: &Self) -> bool {
        TrianglePredicate::is_in_circle_robust(&a.p, &b.p, &c.p, &self.p) == Location::Interior
    }

    /// Tests whether the triangle `(self, b, c)` is oriented counter-clockwise (`Vertex::isCCW`).
    #[inline]
    pub fn is_ccw(&self, b: &Self, c: &Self) -> bool {
        (b.p.x - self.p.x) * (c.p.y - self.p.y) > (b.p.y - self.p.y) * (c.p.x - self.p.x)
    }

    /// Tests whether this vertex lies strictly to the right of directed quad-edge `e`
    /// (`Vertex::rightOf`).
    #[inline]
    pub fn right_of(&self, e: QuadEdgeId, arena: &QuadEdgeArena) -> bool {
        self.is_ccw(arena.dest(e), arena.orig(e))
    }

    /// Tests whether this vertex lies strictly to the left of directed quad-edge `e`
    /// (`Vertex::leftOf`).
    #[inline]
    pub fn left_of(&self, e: QuadEdgeId, arena: &QuadEdgeArena) -> bool {
        self.is_ccw(arena.orig(e), arena.dest(e))
    }

    /// Tests whether this vertex lies strictly to the right of segment `orig -> dest`.
    #[inline]
    pub fn right_of_segment(&self, orig: &Self, dest: &Self) -> bool {
        self.is_ccw(dest, orig)
    }

    /// Tests whether this vertex lies strictly to the left of segment `orig -> dest`.
    #[inline]
    pub fn left_of_segment(&self, orig: &Self, dest: &Self) -> bool {
        self.is_ccw(orig, dest)
    }

    /// Computes the perpendicular bisector of segment `a -> b` as a homogeneous line
    /// (`Vertex::bisector`).
    pub fn bisector(a: &Self, b: &Self) -> HCoordinate {
        let dx = b.x() - a.x();
        let dy = b.y() - a.y();
        let l1 = HCoordinate::new(a.x() + dx / 2.0, a.y() + dy / 2.0, 1.0);
        let l2 = HCoordinate::new(a.x() - dy + dx / 2.0, a.y() + dx + dy / 2.0, 1.0);
        HCoordinate::from_hcoords(&l1, &l2)
    }

    /// Computes the 2D Euclidean distance between this vertex and `other`.
    #[inline]
    pub fn distance(&self, other: &Self) -> f64 {
        self.p.distance(&other.p)
    }

    /// Computes the ratio of circumradius to shortest edge length for triangle `(self, b, c)`,
    /// or `None` if the circumcenter is not representable (`Vertex::circumRadiusRatio`).
    pub fn circum_radius_ratio(&self, b: &Self, c: &Self) -> Option<f64> {
        let center = self.circle_center(b, c)?;
        let radius = center.distance(b);
        let mut edge_length = self.distance(b);
        let el = b.distance(c);
        if el < edge_length {
            edge_length = el;
        }
        let el = c.distance(self);
        if el < edge_length {
            edge_length = el;
        }
        Some(radius / edge_length)
    }

    /// Returns the midpoint between `self` and `a` (averaging X, Y, and Z) (`Vertex::midPoint`).
    #[inline]
    pub fn mid_point(&self, a: &Self) -> Self {
        Self::new_xyz(
            (self.p.x + a.p.x) / 2.0,
            (self.p.y + a.p.y) / 2.0,
            (self.p.z + a.p.z) / 2.0,
        )
    }

    /// Computes the center of the circumcircle passing through `(self, b, c)`,
    /// or `None` if collinear/non-representable (`Vertex::circleCenter`).
    pub fn circle_center(&self, b: &Self, c: &Self) -> Option<Self> {
        let a = Self::new(self.x(), self.y());
        let cab = Self::bisector(&a, b);
        let cbc = Self::bisector(b, c);
        let hcc = HCoordinate::from_hcoords(&cab, &cbc);
        let x = hcc.get_x().ok()?;
        let y = hcc.get_y().ok()?;
        Some(Self::new(x, y))
    }

    /// Interpolates a Z value for `self` enclosed in triangle `(v0, v1, v2)`
    /// (`Vertex::interpolateZValue`).
    pub fn interpolate_z_value(&self, v0: &Self, v1: &Self, v2: &Self) -> f64 {
        Self::interpolate_z_triangle(&self.p, &v0.p, &v1.p, &v2.p)
    }

    /// Interpolates the Z value of point `p` enclosed in non-degenerate triangle `(v0, v1, v2)`
    /// (`Vertex::interpolateZ(p, v0, v1, v2)`).
    pub fn interpolate_z_triangle(
        p: &Coordinate,
        v0: &Coordinate,
        v1: &Coordinate,
        v2: &Coordinate,
    ) -> f64 {
        let x0 = v0.x;
        let y0 = v0.y;
        let a = v1.x - x0;
        let b = v2.x - x0;
        let c = v1.y - y0;
        let d = v2.y - y0;
        let det = a * d - b * c;
        let dx = p.x - x0;
        let dy = p.y - y0;
        let t = (d * dx - b * dy) / det;
        let u = (-c * dx + a * dy) / det;
        v0.z + t * (v1.z - v0.z) + u * (v2.z - v0.z)
    }

    /// Interpolates the Z value of point `p` lying on segment `p0 -> p1`
    /// (`Vertex::interpolateZ(p, p0, p1)`).
    pub fn interpolate_z_segment(p: &Coordinate, p0: &Coordinate, p1: &Coordinate) -> f64 {
        let seg_len = p0.distance(p1);
        let pt_len = p.distance(p0);
        let dz = p1.z - p0.z;
        p0.z + dz * (pt_len / seg_len)
    }
}

impl From<Coordinate> for Vertex {
    #[inline]
    fn from(p: Coordinate) -> Self {
        Self { p }
    }
}

impl From<CoordinateXY> for Vertex {
    #[inline]
    fn from(p: CoordinateXY) -> Self {
        Self::new(p.x, p.y)
    }
}

impl PartialEq for Vertex {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.p == other.p
    }
}

impl PartialOrd for Vertex {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        self.p.partial_cmp(&other.p)
    }
}

impl fmt::Display for Vertex {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.p)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn constructors_accessors_and_equality() {
        let v2 = Vertex::new(1.5, 2.5);
        assert_eq!(v2.x(), 1.5);
        assert_eq!(v2.y(), 2.5);
        assert!(v2.z().is_nan());

        let mut v3 = Vertex::new_xyz(1.5, 2.5, 10.0);
        assert_eq!(v3.z(), 10.0);
        v3.set_z(20.0);
        assert_eq!(v3.z(), 20.0);

        // 2D equality ignores Z
        assert!(v2.equals(&v3));
        assert_eq!(v2, v3);

        let nearby = Vertex::new(1.5 + 0.05, 2.5);
        assert!(v2.equals_with_tolerance(&nearby, 0.1));
        assert!(!v2.equals_with_tolerance(&nearby, 0.05));
        assert!(!v2.equals_with_tolerance(&v2, 0.0));
    }

    #[test]
    fn vector_ops_and_classification() {
        let p0 = Vertex::new(0.0, 0.0);
        let p1 = Vertex::new(10.0, 0.0);

        assert_eq!(
            Vertex::new(5.0, 1.0).classify(&p0, &p1),
            VertexClassification::Left
        );
        assert_eq!(
            Vertex::new(5.0, -1.0).classify(&p0, &p1),
            VertexClassification::Right
        );
        assert_eq!(
            Vertex::new(-2.0, 0.0).classify(&p0, &p1),
            VertexClassification::Behind
        );
        assert_eq!(
            Vertex::new(12.0, 0.0).classify(&p0, &p1),
            VertexClassification::Beyond
        );
        assert_eq!(
            Vertex::new(0.0, 0.0).classify(&p0, &p1),
            VertexClassification::Origin
        );
        assert_eq!(
            Vertex::new(10.0, 0.0).classify(&p0, &p1),
            VertexClassification::Destination
        );
        assert_eq!(
            Vertex::new(5.0, 0.0).classify(&p0, &p1),
            VertexClassification::Between
        );

        let u = Vertex::new(3.0, 4.0);
        let v = Vertex::new(1.0, 2.0);
        assert_eq!(u.cross_product(&v), 2.0);
        assert_eq!(u.dot(&v), 11.0);
        assert_eq!(u.times(2.0), Vertex::new(6.0, 8.0));
        assert_eq!(u.sum(&v), Vertex::new(4.0, 6.0));
        assert_eq!(u.sub(&v), Vertex::new(2.0, 2.0));
        assert_eq!(u.magn(), 5.0);
        assert_eq!(u.cross(), Vertex::new(4.0, -3.0));
    }

    #[test]
    fn geometric_primitives_circumcenter_and_z_interpolation() {
        let a = Vertex::new(0.0, 0.0);
        let b = Vertex::new(1.0, 0.0);
        let c = Vertex::new(0.0, 1.0);

        assert!(a.is_ccw(&b, &c));
        assert!(!a.is_ccw(&c, &b));

        assert!(Vertex::new(0.5, 0.5).is_in_circle(&a, &b, &c));
        assert!(!Vertex::new(1.0, 1.0).is_in_circle(&a, &b, &c));
        assert!(!Vertex::new(2.0, 2.0).is_in_circle(&a, &b, &c));

        let center = a.circle_center(&b, &c).unwrap();
        assert!((center.x() - 0.5).abs() < 1e-12);
        assert!((center.y() - 0.5).abs() < 1e-12);

        // Collinear points have no representable circumcenter
        assert!(a.circle_center(&b, &Vertex::new(2.0, 0.0)).is_none());

        // Equilateral triangle circumradius/shortestEdge = 1/sqrt(3) ≈ 0.577350269
        let eq_c = Vertex::new(0.5, 3.0_f64.sqrt() / 2.0);
        let ratio = a.circum_radius_ratio(&b, &eq_c).unwrap();
        assert!((ratio - 1.0 / 3.0_f64.sqrt()).abs() < 1e-12);

        // Midpoint and Z interpolation
        let v0 = Vertex::new_xyz(0.0, 0.0, 0.0);
        let v1 = Vertex::new_xyz(10.0, 0.0, 10.0);
        let v2 = Vertex::new_xyz(0.0, 10.0, 20.0);
        let mid = v0.mid_point(&v1);
        assert_eq!(mid.x(), 5.0);
        assert_eq!(mid.y(), 0.0);
        assert_eq!(mid.z(), 5.0);

        let interior = Vertex::new(2.0, 3.0);
        let z = interior.interpolate_z_value(&v0, &v1, &v2);
        assert!((z - 8.0).abs() < 1e-12);

        let seg_z = Vertex::interpolate_z_segment(
            &Coordinate::new(2.5, 0.0),
            v0.coordinate(),
            v1.coordinate(),
        );
        assert!((seg_z - 2.5).abs() < 1e-12);
    }
}
