//! Axis-aligned 2D bounding box (`geos::geom::Envelope`) matching GEOS 3.15.1
//! (`include/geos/geom/Envelope.h` and `src/geom/Envelope.cpp`).

use std::cmp::Ordering;
use std::fmt;
use std::hash::{Hash, Hasher};
use std::str::FromStr;

use crate::core::constants::{quiet_nan, DOUBLE_NOT_A_NUMBER};
use crate::core::coord::{Coord, CoordinateXY};
use crate::core::error::{GeosError, GeosResult};

#[inline]
fn cpp_min(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

#[inline]
fn cpp_max(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

#[inline]
fn normalize_hash_f64(v: f64) -> u64 {
    if v.is_nan() {
        quiet_nan().to_bits()
    } else if v == 0.0 {
        0.0_f64.to_bits()
    } else {
        v.to_bits()
    }
}

/// An axis-aligned rectangular region of the 2D coordinate plane.
///
/// Null (empty) envelopes store `NaN` for all four ordinates, matching GEOS C++.
/// Infinite and half-infinite regions are represented using `f64::INFINITY` and
/// `f64::NEG_INFINITY`.
#[derive(Debug, Clone, Copy)]
pub struct Envelope {
    minx: f64,
    maxx: f64,
    miny: f64,
    maxy: f64,
}

impl Envelope {
    /// Canonical null (empty) envelope.
    pub const NULL: Self = Self {
        minx: DOUBLE_NOT_A_NUMBER,
        maxx: DOUBLE_NOT_A_NUMBER,
        miny: DOUBLE_NOT_A_NUMBER,
        maxy: DOUBLE_NOT_A_NUMBER,
    };

    /// Creates a null (empty) `Envelope`.
    #[inline]
    pub const fn new() -> Self {
        Self::NULL
    }

    /// Creates an `Envelope` for a region defined by `(x1, x2, y1, y2)`.
    ///
    /// Automatically sorts `x1`/`x2` and `y1`/`y2` into min/max order.
    #[inline]
    pub fn from_xy(x1: f64, x2: f64, y1: f64, y2: f64) -> Self {
        let mut env = Self::NULL;
        env.init_xy(x1, x2, y1, y2);
        env
    }

    /// Creates an `Envelope` for a region defined by two coordinates.
    #[inline]
    pub fn from_coords(p1: &impl Coord, p2: &impl Coord) -> Self {
        Self::from_xy(p1.x(), p2.x(), p1.y(), p2.y())
    }

    /// Creates a point `Envelope` containing a single coordinate.
    #[inline]
    pub fn from_coord(p: &impl Coord) -> Self {
        let x = p.x();
        let y = p.y();
        Self {
            minx: x,
            maxx: x,
            miny: y,
            maxy: y,
        }
    }

    /// Parses an `Envelope` from its string representation `"Env[minx:maxx,miny:maxy]"`.
    pub fn parse(s: &str) -> GeosResult<Self> {
        let start = s
            .find('[')
            .ok_or_else(|| GeosError::parse(format!("Invalid Envelope string: '{s}'")))?;
        let end = s
            .rfind(']')
            .filter(|&e| e > start)
            .ok_or_else(|| GeosError::parse(format!("Invalid Envelope string: '{s}'")))?;
        let inner = &s[start + 1..end];
        let parts: Vec<&str> = inner
            .split([':', ','])
            .filter(|part| !part.is_empty())
            .collect();
        if parts.len() != 4 {
            return Err(GeosError::parse(format!(
                "Invalid Envelope string (expected 4 ordinates): '{s}'"
            )));
        }
        let parse_ord = |part: &str| -> GeosResult<f64> {
            part.trim()
                .parse::<f64>()
                .map_err(|_| GeosError::parse(format!("Invalid Envelope ordinate: '{part}'")))
        };
        let x1 = parse_ord(parts[0])?;
        let x2 = parse_ord(parts[1])?;
        let y1 = parse_ord(parts[2])?;
        let y2 = parse_ord(parts[3])?;
        if x1.is_nan() && x2.is_nan() && y1.is_nan() && y2.is_nan() {
            return Ok(Self::NULL);
        }
        Ok(Self::from_xy(x1, x2, y1, y2))
    }

    /// Tests whether point `q` intersects the envelope defined by `p1` and `p2`.
    ///
    /// Mirrors `Envelope::intersects(p1, p2, q)`.
    #[inline]
    pub fn intersects_point_bounds(p1: &impl Coord, p2: &impl Coord, q: &impl Coord) -> bool {
        let (min_x, max_x) = if p1.x() < p2.x() {
            (p1.x(), p2.x())
        } else {
            (p2.x(), p1.x())
        };
        let (min_y, max_y) = if p1.y() < p2.y() {
            (p1.y(), p2.y())
        } else {
            (p2.y(), p1.y())
        };
        q.x() >= min_x && q.x() <= max_x && q.y() >= min_y && q.y() <= max_y
    }

    /// Tests whether the envelope defined by `p1-p2` intersects the envelope defined by `q1-q2`.
    ///
    /// Mirrors `Envelope::intersects(p1, p2, q1, q2)`.
    #[inline]
    pub fn intersects_bounds(
        p1: &impl Coord,
        p2: &impl Coord,
        q1: &impl Coord,
        q2: &impl Coord,
    ) -> bool {
        let minq_x = cpp_min(q1.x(), q2.x());
        let maxq_x = cpp_max(q1.x(), q2.x());
        let minp_x = cpp_min(p1.x(), p2.x());
        let maxp_x = cpp_max(p1.x(), p2.x());
        if minp_x > maxq_x || maxp_x < minq_x {
            return false;
        }
        let minq_y = cpp_min(q1.y(), q2.y());
        let maxq_y = cpp_max(q1.y(), q2.y());
        let minp_y = cpp_min(p1.y(), p2.y());
        let maxp_y = cpp_max(p1.y(), p2.y());
        !(minp_y > maxq_y || maxp_y < minq_y)
    }

    /// Checks whether the extent defined by `a` and `b` intersects this envelope.
    ///
    /// Mirrors `Envelope::intersects(a, b) const`.
    #[inline]
    pub fn intersects_segment_bounds(&self, a: &impl Coord, b: &impl Coord) -> bool {
        let env_min_x = if a.x() < b.x() { a.x() } else { b.x() };
        if self.maxx < env_min_x || self.maxx.is_nan() || env_min_x.is_nan() {
            return false;
        }

        let env_max_x = if a.x() > b.x() { a.x() } else { b.x() };
        if env_max_x < self.minx {
            return false;
        }

        let env_min_y = if a.y() < b.y() { a.y() } else { b.y() };
        if env_min_y > self.maxy {
            return false;
        }

        let env_max_y = if a.y() > b.y() { a.y() } else { b.y() };
        env_max_y.partial_cmp(&self.miny) != Some(Ordering::Less)
    }

    /// Resets this envelope to a null envelope.
    #[inline]
    pub fn init(&mut self) {
        self.set_to_null();
    }

    /// Initializes this envelope from `(x1, x2, y1, y2)`, sorting min/max ordinates.
    #[inline]
    pub fn init_xy(&mut self, x1: f64, x2: f64, y1: f64, y2: f64) {
        if x1 < x2 {
            self.minx = x1;
            self.maxx = x2;
        } else {
            self.minx = x2;
            self.maxx = x1;
        }
        if y1 < y2 {
            self.miny = y1;
            self.maxy = y2;
        } else {
            self.miny = y2;
            self.maxy = y1;
        }
    }

    /// Initializes this envelope to the region defined by two coordinates.
    #[inline]
    pub fn init_coords(&mut self, p1: &impl Coord, p2: &impl Coord) {
        self.init_xy(p1.x(), p2.x(), p1.y(), p2.y());
    }

    /// Initializes this envelope to a single coordinate.
    #[inline]
    pub fn init_coord(&mut self, p: &impl Coord) {
        self.init_xy(p.x(), p.x(), p.y(), p.y());
    }

    /// Makes this envelope a null (empty) envelope.
    #[inline]
    pub fn set_to_null(&mut self) {
        self.minx = DOUBLE_NOT_A_NUMBER;
        self.maxx = DOUBLE_NOT_A_NUMBER;
        self.miny = DOUBLE_NOT_A_NUMBER;
        self.maxy = DOUBLE_NOT_A_NUMBER;
    }

    /// Returns `true` if this envelope is null (empty).
    #[inline]
    pub fn is_null(&self) -> bool {
        self.maxx.is_nan()
    }

    /// Returns `maxx - minx`, or `0.0` if null.
    #[inline]
    pub fn width(&self) -> f64 {
        if self.is_null() {
            0.0
        } else {
            self.maxx - self.minx
        }
    }

    /// Returns `maxy - miny`, or `0.0` if null.
    #[inline]
    pub fn height(&self) -> f64 {
        if self.is_null() {
            0.0
        } else {
            self.maxy - self.miny
        }
    }

    /// Returns `width() * height()`, or `0.0` if null.
    #[inline]
    pub fn area(&self) -> f64 {
        self.width() * self.height()
    }

    /// Returns `2 * width() + 2 * height()`, or `0.0` if null.
    #[inline]
    pub fn perimeter(&self) -> f64 {
        2.0 * self.width() + 2.0 * self.height()
    }

    /// Returns `true` if the area of this envelope is finite (`Envelope::isFinite()`).
    ///
    /// Note: matches GEOS C++ where a null envelope has area `0.0` and therefore returns `true`.
    #[inline]
    pub fn has_finite_area(&self) -> bool {
        self.area().is_finite()
    }

    /// Returns `true` if all four extents are finite (`Envelope::isfinite()`).
    ///
    /// Returns `false` for null envelopes (`NaN`) or envelopes with infinite bounds.
    #[inline]
    pub fn is_finite(&self) -> bool {
        self.minx.is_finite()
            && self.maxx.is_finite()
            && self.miny.is_finite()
            && self.maxy.is_finite()
    }

    /// Returns the minimum X ordinate (`NaN` if null).
    #[inline]
    pub const fn min_x(&self) -> f64 {
        self.minx
    }

    /// Returns the maximum X ordinate (`NaN` if null).
    #[inline]
    pub const fn max_x(&self) -> f64 {
        self.maxx
    }

    /// Returns the minimum Y ordinate (`NaN` if null).
    #[inline]
    pub const fn min_y(&self) -> f64 {
        self.miny
    }

    /// Returns the maximum Y ordinate (`NaN` if null).
    #[inline]
    pub const fn max_y(&self) -> f64 {
        self.maxy
    }

    /// Returns the diagonal length of the envelope, or `0.0` if null.
    #[inline]
    pub fn diameter(&self) -> f64 {
        if self.is_null() {
            return 0.0;
        }
        let w = self.width();
        let h = self.height();
        (w * w + h * h).sqrt()
    }

    /// Returns the centre coordinate of this envelope, or `None` if null.
    #[inline]
    pub fn centre(&self) -> Option<CoordinateXY> {
        if self.is_null() {
            return None;
        }
        Some(CoordinateXY::new(
            (self.minx + self.maxx) / 2.0,
            (self.miny + self.maxy) / 2.0,
        ))
    }

    /// Alias for [`Envelope::centre`].
    #[inline]
    pub fn center(&self) -> Option<CoordinateXY> {
        self.centre()
    }

    /// Computes the intersection of two envelopes, returning a null envelope if either
    /// is null or they do not intersect.
    pub fn intersection(&self, other: &Self) -> Self {
        self.intersection_opt(other).unwrap_or(Self::NULL)
    }

    /// Computes the intersection of two envelopes, returning `None` if either is null
    /// or they do not intersect.
    pub fn intersection_opt(&self, other: &Self) -> Option<Self> {
        if self.is_null() || other.is_null() || !self.intersects(other) {
            return None;
        }
        let int_min_x = if self.minx > other.minx {
            self.minx
        } else {
            other.minx
        };
        let int_min_y = if self.miny > other.miny {
            self.miny
        } else {
            other.miny
        };
        let int_max_x = if self.maxx < other.maxx {
            self.maxx
        } else {
            other.maxx
        };
        let int_max_y = if self.maxy < other.maxy {
            self.maxy
        } else {
            other.maxy
        };
        Some(Self::from_xy(int_min_x, int_max_x, int_min_y, int_max_y))
    }

    /// Translates this envelope by `(trans_x, trans_y)`. No-op if null.
    pub fn translate(&mut self, trans_x: f64, trans_y: f64) {
        if self.is_null() {
            return;
        }
        self.init_xy(
            self.minx + trans_x,
            self.maxx + trans_x,
            self.miny + trans_y,
            self.maxy + trans_y,
        );
    }

    /// Expands this envelope by `delta_x` in X and `delta_y` in Y on both sides.
    ///
    /// Negative deltas shrink the envelope; if the resulting bounds invert, it becomes null.
    pub fn expand_by(&mut self, delta_x: f64, delta_y: f64) {
        self.minx -= delta_x;
        self.maxx += delta_x;
        self.miny -= delta_y;
        self.maxy += delta_y;

        if self.minx > self.maxx || self.miny > self.maxy {
            self.set_to_null();
        }
    }

    /// Expands this envelope uniformly by `distance` in all directions.
    #[inline]
    pub fn expand_by_distance(&mut self, distance: f64) {
        self.expand_by(distance, distance);
    }

    /// Enlarges this envelope to include `(x, y)`.
    #[inline]
    pub fn expand_to_include_xy(&mut self, x: f64, y: f64) {
        if self.is_null() {
            self.minx = x;
            self.maxx = x;
            self.miny = y;
            self.maxy = y;
        } else {
            if x < self.minx {
                self.minx = x;
            }
            if x > self.maxx {
                self.maxx = x;
            }
            if y < self.miny {
                self.miny = y;
            }
            if y > self.maxy {
                self.maxy = y;
            }
        }
    }

    /// Enlarges this envelope to include coordinate `p`.
    #[inline]
    pub fn expand_to_include_coord(&mut self, p: &impl Coord) {
        self.expand_to_include_xy(p.x(), p.y());
    }

    /// Enlarges this envelope to include `other`.
    ///
    /// If `other` is null, this envelope is unchanged. If `self` is null, it adopts `other`.
    #[inline]
    pub fn expand_to_include_envelope(&mut self, other: &Self) {
        if self.is_null() {
            *self = *other;
        } else {
            if other.minx < self.minx {
                self.minx = other.minx;
            }
            if other.maxx > self.maxx {
                self.maxx = other.maxx;
            }
            if other.miny < self.miny {
                self.miny = other.miny;
            }
            if other.maxy > self.maxy {
                self.maxy = other.maxy;
            }
        }
    }

    /// Tests if `other` lies wholly inside this envelope (inclusive of boundary).
    ///
    /// Mirrors `Envelope::contains(const Envelope&)`.
    #[inline]
    pub fn contains(&self, other: &Self) -> bool {
        self.covers(other)
    }

    /// Tests if coordinate `p` lies in or on this envelope.
    #[inline]
    pub fn contains_coord(&self, p: &impl Coord) -> bool {
        self.covers_xy(p.x(), p.y())
    }

    /// Tests if `(x, y)` lies in or on this envelope.
    #[inline]
    pub fn contains_xy(&self, x: f64, y: f64) -> bool {
        self.covers_xy(x, y)
    }

    /// Tests if coordinate `p` lies strictly in the interior of this envelope.
    #[inline]
    pub fn contains_properly_coord(&self, p: &impl Coord) -> bool {
        p.x() < self.maxx && p.x() > self.minx && p.y() < self.maxy && p.y() > self.miny
    }

    /// Tests if `other` is covered by this envelope and not equal to it.
    ///
    /// Mirrors `Envelope::containsProperly(const Envelope&)`.
    #[inline]
    pub fn contains_properly(&self, other: &Self) -> bool {
        if self == other {
            return false;
        }
        self.covers(other)
    }

    /// Tests if `(x, y)` intersects (lies inside or on the boundary of) this envelope.
    #[inline]
    pub fn intersects_xy(&self, x: f64, y: f64) -> bool {
        x <= self.maxx && x >= self.minx && y <= self.maxy && y >= self.miny
    }

    /// Tests if coordinate `p` intersects this envelope.
    #[inline]
    pub fn intersects_coord(&self, p: &impl Coord) -> bool {
        self.intersects_xy(p.x(), p.y())
    }

    /// Tests if `other` intersects this envelope.
    #[inline]
    pub fn intersects(&self, other: &Self) -> bool {
        other.minx <= self.maxx
            && other.maxx >= self.minx
            && other.miny <= self.maxy
            && other.maxy >= self.miny
    }

    /// Tests if `other` is disjoint from this envelope.
    #[inline]
    pub fn disjoint(&self, other: &Self) -> bool {
        !self.intersects(other)
    }

    /// Tests if `(x, y)` lies in or on this envelope.
    #[inline]
    pub fn covers_xy(&self, x: f64, y: f64) -> bool {
        x >= self.minx && x <= self.maxx && y >= self.miny && y <= self.maxy
    }

    /// Tests if coordinate `p` lies in or on this envelope.
    #[inline]
    pub fn covers_coord(&self, p: &impl Coord) -> bool {
        self.covers_xy(p.x(), p.y())
    }

    /// Tests if `other` lies wholly inside this envelope (inclusive of boundary).
    #[inline]
    pub fn covers(&self, other: &Self) -> bool {
        other.minx >= self.minx
            && other.maxx <= self.maxx
            && other.miny >= self.miny
            && other.maxy <= self.maxy
    }

    /// Computes the Euclidean distance between this envelope and `other`.
    ///
    /// Overlapping envelopes have distance `0.0`.
    #[inline]
    pub fn distance(&self, other: &Self) -> f64 {
        self.distance_squared(other).sqrt()
    }

    /// Computes the squared Euclidean distance between this envelope and `other`.
    #[inline]
    pub fn distance_squared(&self, other: &Self) -> f64 {
        let dx = cpp_max(0.0, cpp_max(self.minx - other.maxx, other.minx - self.maxx));
        let dy = cpp_max(0.0, cpp_max(self.miny - other.maxy, other.miny - self.maxy));
        dx * dx + dy * dy
    }

    /// Computes the maximum distance between any point in `self` and any point in `other`.
    #[inline]
    pub fn max_distance(&self, other: &Self) -> f64 {
        let p = CoordinateXY::new(
            cpp_min(self.minx, other.minx),
            cpp_min(self.miny, other.miny),
        );
        let q = CoordinateXY::new(
            cpp_max(self.maxx, other.maxx),
            cpp_max(self.maxy, other.maxy),
        );
        p.distance(&q)
    }

    /// Computes the distance from `c` to the envelope defined by `p0` and `p1`.
    #[inline]
    pub fn distance_to_coordinate(c: &impl Coord, p0: &impl Coord, p1: &impl Coord) -> f64 {
        Self::distance_squared_to_coordinate(c, p0, p1).sqrt()
    }

    /// Computes the squared distance from `c` to the envelope defined by `p0` and `p1`.
    #[inline]
    pub fn distance_squared_to_coordinate(c: &impl Coord, p0: &impl Coord, p1: &impl Coord) -> f64 {
        let xa = c.x() - p0.x();
        let xb = c.x() - p1.x();
        let ya = c.y() - p0.y();
        let yb = c.y() - p1.y();

        let dx = if xa.is_sign_negative() == xb.is_sign_negative() {
            cpp_min(xa.abs(), xb.abs())
        } else {
            0.0
        };
        let dy = if ya.is_sign_negative() == yb.is_sign_negative() {
            cpp_min(ya.abs(), yb.abs())
        } else {
            0.0
        };

        dx * dx + dy * dy
    }
}

impl Default for Envelope {
    #[inline]
    fn default() -> Self {
        Self::NULL
    }
}

impl PartialEq for Envelope {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        if self.is_null() {
            return other.is_null();
        }
        other.minx == self.minx
            && other.maxx == self.maxx
            && other.miny == self.miny
            && other.maxy == self.maxy
    }
}

impl PartialOrd for Envelope {
    /// Lexicographic ordering matching GEOS C++ `operator<` / JTS `compareTo`.
    ///
    /// Null envelopes are strictly less than all non-null envelopes; non-null envelopes
    /// compare `(minx, miny, maxx, maxy)` in that exact order.
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        if self.is_null() {
            return Some(if other.is_null() {
                Ordering::Equal
            } else {
                Ordering::Less
            });
        }
        if other.is_null() {
            return Some(Ordering::Greater);
        }
        match self.minx.partial_cmp(&other.minx)? {
            Ordering::Equal => {}
            ord => return Some(ord),
        }
        match self.miny.partial_cmp(&other.miny)? {
            Ordering::Equal => {}
            ord => return Some(ord),
        }
        match self.maxx.partial_cmp(&other.maxx)? {
            Ordering::Equal => {}
            ord => return Some(ord),
        }
        self.maxy.partial_cmp(&other.maxy)
    }
}

impl Hash for Envelope {
    fn hash<H: Hasher>(&self, state: &mut H) {
        if self.is_null() {
            0u8.hash(state);
        } else {
            1u8.hash(state);
            normalize_hash_f64(self.minx).hash(state);
            normalize_hash_f64(self.maxx).hash(state);
            normalize_hash_f64(self.miny).hash(state);
            normalize_hash_f64(self.maxy).hash(state);
        }
    }
}

impl fmt::Display for Envelope {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "Env[{}:{},{}:{}]",
            self.minx, self.maxx, self.miny, self.maxy
        )
    }
}

impl FromStr for Envelope {
    type Err = GeosError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Self::parse(s)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::hash_map::DefaultHasher;

    fn hash_of(e: &Envelope) -> u64 {
        let mut h = DefaultHasher::new();
        e.hash(&mut h);
        h.finish()
    }

    #[test]
    fn null_and_construction_semantics() {
        let empty = Envelope::new();
        assert!(empty.is_null());
        assert_eq!(empty.width(), 0.0);
        assert_eq!(empty.height(), 0.0);
        assert_eq!(empty.area(), 0.0);
        assert_eq!(empty.perimeter(), 0.0);
        assert_eq!(empty.diameter(), 0.0);
        assert_eq!(empty.centre(), None);
        assert!(!empty.is_finite());
        assert!(empty.has_finite_area());
        assert_eq!(empty, Envelope::default());
        assert_eq!(hash_of(&empty), hash_of(&Envelope::NULL));

        // Unsorted bounds get sorted automatically
        let env = Envelope::from_xy(10.0, 2.0, 20.0, 5.0);
        assert!(!env.is_null());
        assert_eq!(env.min_x(), 2.0);
        assert_eq!(env.max_x(), 10.0);
        assert_eq!(env.min_y(), 5.0);
        assert_eq!(env.max_y(), 20.0);
        assert_eq!(env.width(), 8.0);
        assert_eq!(env.height(), 15.0);
        assert_eq!(env.area(), 120.0);
        assert_eq!(env.perimeter(), 46.0);
        assert!((env.diameter() - 17.0).abs() < 1e-12);
        assert_eq!(env.centre(), Some(CoordinateXY::new(6.0, 12.5)));
        assert!(env.is_finite());
        assert!(env.has_finite_area());
    }

    #[test]
    fn parse_and_display_roundtrip() {
        let env = Envelope::from_xy(7.2, 2.3, 7.1, 8.2);
        let s = env.to_string();
        assert_eq!(s, "Env[2.3:7.2,7.1:8.2]");
        let parsed: Envelope = s.parse().unwrap();
        assert_eq!(parsed, env);

        let parsed_unsorted = Envelope::parse("Env[7.2:2.3,8.2:7.1]").unwrap();
        assert_eq!(parsed_unsorted, env);

        assert!(Envelope::parse("bad").is_err());
        assert!(Envelope::parse("Env[1:2,3]").is_err());
        assert!(Envelope::parse("Env[1:a,3:4]").is_err());
    }

    #[test]
    fn predicates_and_null_interactions() {
        let a = Envelope::from_xy(0.0, 10.0, 0.0, 10.0);
        let b = Envelope::from_xy(2.0, 8.0, 2.0, 8.0);
        let c = Envelope::from_xy(10.0, 20.0, 0.0, 10.0);
        let d = Envelope::from_xy(11.0, 20.0, 0.0, 10.0);
        let null = Envelope::new();

        assert!(a.contains(&b));
        assert!(a.covers(&b));
        assert!(a.contains_properly(&b));
        assert!(!a.contains_properly(&a));
        assert!(a.contains_coord(&CoordinateXY::new(0.0, 0.0)));
        assert!(!a.contains_properly_coord(&CoordinateXY::new(0.0, 0.0)));
        assert!(a.contains_properly_coord(&CoordinateXY::new(5.0, 5.0)));

        assert!(a.intersects(&c));
        assert!(!a.disjoint(&c));
        assert!(!a.intersects(&d));
        assert!(a.disjoint(&d));

        // Null interactions must return false
        assert!(!a.intersects(&null));
        assert!(!null.intersects(&a));
        assert!(!null.intersects(&null));
        assert!(!a.covers(&null));
        assert!(!null.covers(&a));
        assert!(!null.contains_xy(0.0, 0.0));
        assert!(!null
            .intersects_segment_bounds(&CoordinateXY::new(0.0, 0.0), &CoordinateXY::new(1.0, 1.0)));

        // Segment bounds intersection
        assert!(a.intersects_segment_bounds(
            &CoordinateXY::new(15.0, 5.0),
            &CoordinateXY::new(5.0, 15.0)
        ));
        assert!(!a.intersects_segment_bounds(
            &CoordinateXY::new(11.0, 11.0),
            &CoordinateXY::new(15.0, 15.0)
        ));
        assert!(Envelope::intersects_point_bounds(
            &CoordinateXY::new(0.0, 10.0),
            &CoordinateXY::new(10.0, 0.0),
            &CoordinateXY::new(5.0, 5.0),
        ));
        assert!(Envelope::intersects_bounds(
            &CoordinateXY::new(0.0, 0.0),
            &CoordinateXY::new(5.0, 5.0),
            &CoordinateXY::new(5.0, 5.0),
            &CoordinateXY::new(10.0, 10.0),
        ));
    }

    #[test]
    fn mutation_intersection_and_distances() {
        let mut e = Envelope::new();
        e.expand_to_include_xy(1.0, 2.0);
        assert_eq!(e, Envelope::from_xy(1.0, 1.0, 2.0, 2.0));
        e.expand_to_include_envelope(&Envelope::new());
        assert_eq!(e, Envelope::from_xy(1.0, 1.0, 2.0, 2.0));
        e.expand_to_include_xy(4.0, 6.0);
        assert_eq!(e, Envelope::from_xy(1.0, 4.0, 2.0, 6.0));

        e.translate(10.0, -2.0);
        assert_eq!(e, Envelope::from_xy(11.0, 14.0, 0.0, 4.0));

        e.expand_by(1.0, 2.0);
        assert_eq!(e, Envelope::from_xy(10.0, 15.0, -2.0, 6.0));

        // Shrinking past zero turns envelope null
        let mut shrink = Envelope::from_xy(0.0, 2.0, 0.0, 2.0);
        shrink.expand_by_distance(-2.0);
        assert!(shrink.is_null());

        let a = Envelope::from_xy(0.0, 10.0, 0.0, 10.0);
        let b = Envelope::from_xy(5.0, 15.0, 5.0, 15.0);
        assert_eq!(a.intersection(&b), Envelope::from_xy(5.0, 10.0, 5.0, 10.0));
        assert!(a
            .intersection(&Envelope::from_xy(20.0, 30.0, 0.0, 10.0))
            .is_null());

        // Distances
        let d1 = Envelope::from_xy(0.0, 1.0, 0.0, 1.0);
        let d2 = Envelope::from_xy(4.0, 5.0, 5.0, 6.0);
        assert!((d1.distance(&d2) - 5.0).abs() < 1e-12);
        assert_eq!(d1.distance_squared(&d2), 25.0);
        assert_eq!(d1.distance(&Envelope::from_xy(1.0, 2.0, 0.0, 1.0)), 0.0);
        assert!((d1.max_distance(&d2) - (5.0_f64.hypot(6.0))).abs() < 1e-12);

        let dist_pt = Envelope::distance_to_coordinate(
            &CoordinateXY::new(4.0, 5.0),
            &CoordinateXY::new(0.0, 0.0),
            &CoordinateXY::new(1.0, 1.0),
        );
        assert!((dist_pt - 5.0).abs() < 1e-12);
        let dist_inside = Envelope::distance_to_coordinate(
            &CoordinateXY::new(0.5, 0.5),
            &CoordinateXY::new(0.0, 0.0),
            &CoordinateXY::new(1.0, 1.0),
        );
        assert_eq!(dist_inside, 0.0);
    }

    #[test]
    fn ordering_matches_geos_cpp() {
        let null = Envelope::new();
        let a = Envelope::from_xy(0.0, 10.0, 1.0, 5.0);
        let b = Envelope::from_xy(0.0, 5.0, 2.0, 5.0);
        // miny is compared before maxx in GEOS operator<
        assert!(null < a);
        assert!(a < b);
        assert_eq!(null.partial_cmp(&Envelope::new()), Some(Ordering::Equal));
    }

    #[test]
    fn infinite_envelopes() {
        let inf = Envelope::from_xy(0.0, f64::INFINITY, 0.0, 10.0);
        assert!(!inf.is_null());
        assert!(!inf.is_finite());
        assert!(!inf.has_finite_area());
        assert!(inf.contains_xy(1e300, 5.0));
    }
}
