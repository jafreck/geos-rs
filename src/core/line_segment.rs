//! Line segment primitive (`geos::geom::LineSegment`) and oriented bounding rectangle
//! helper (`geos::algorithm::Rectangle`) matching GEOS 3.15.1
//! (`LineSegment.h/.cpp` and `Rectangle.h/.cpp`).

use std::cmp::Ordering;
use std::fmt;
use std::hash::{Hash, Hasher};

use crate::core::coord::{Coord, Coordinate, CoordinateXY, CoordinateXYM, CoordinateXYZM};
use crate::core::coord_seq::CoordinateSequence;
use crate::core::dd::DD;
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

#[inline]
fn cpp_max(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

/// Fast Ozaki et al. filter + 106-bit `DD` fallback orientation index
/// matching `CGAlgorithmsDD::orientationIndex`.
///
/// Returns `1` (CCW / LEFT), `-1` (CW / RIGHT), or `0` (COLLINEAR / STRAIGHT).
#[inline]
pub(crate) fn orientation_index_xy(
    p1x: f64,
    p1y: f64,
    p2x: f64,
    p2y: f64,
    qx: f64,
    qy: f64,
) -> i32 {
    let detleft = (p1x - qx) * (p2y - qy);
    let detright = (p1y - qy) * (p2x - qx);
    let det = detleft - detright;
    let error = (detleft + detright).abs() * 3.330_669_062_177_372_4e-16;
    if det.abs() >= error {
        return i32::from(det > 0.0) - i32::from(det < 0.0);
    }

    let dx1 = DD::from_f64(p2x) + DD::from_f64(-p1x);
    let dy1 = DD::from_f64(p2y) + DD::from_f64(-p1y);
    let dx2 = DD::from_f64(qx) + DD::from_f64(-p2x);
    let dy2 = DD::from_f64(qy) + DD::from_f64(-p2y);

    let mx1y2 = dx1 * dy2;
    let my1x2 = dy1 * dx2;
    let d = mx1y2 - my1x2;
    d.signum()
}

/// Exact 106-bit `DD` line-line intersection matching `CGAlgorithmsDD::intersection`.
pub(crate) fn dd_line_intersection(
    p1: &CoordinateXY,
    p2: &CoordinateXY,
    q1: &CoordinateXY,
    q2: &CoordinateXY,
) -> Option<CoordinateXY> {
    let q1x = DD::from_f64(q1.x);
    let q1y = DD::from_f64(q1.y);
    let q2x = DD::from_f64(q2.x);
    let q2y = DD::from_f64(q2.y);

    let p1x = DD::from_f64(p1.x);
    let p1y = DD::from_f64(p1.y);
    let p2x = DD::from_f64(p2.x);
    let p2y = DD::from_f64(p2.y);

    let px = p1y - p2y;
    let py = p2x - p1x;
    let pw = (p1x * p2y) - (p2x * p1y);

    let qx = q1y - q2y;
    let qy = q2x - q1x;
    let qw = (q1x * q2y) - (q2x * q1y);

    let x = (py * qw) - (qy * pw);
    let y = (qx * pw) - (px * qw);
    let w = (px * qy) - (qx * py);

    if w.is_zero() {
        return None;
    }

    let x_int = (x / w).to_double();
    let y_int = (y / w).to_double();
    if x_int.is_nan() || y_int.is_nan() {
        return None;
    }
    Some(CoordinateXY::new(x_int, y_int))
}

#[inline]
fn point_to_segment_distance(p: &CoordinateXY, a: &CoordinateXY, b: &CoordinateXY) -> f64 {
    if a == b {
        return p.distance(a);
    }
    let dx = b.x - a.x;
    let dy = b.y - a.y;
    let len2 = dx * dx + dy * dy;
    let r = ((p.x - a.x) * dx + (p.y - a.y) * dy) / len2;
    if r <= 0.0 {
        return p.distance(a);
    }
    if r >= 1.0 {
        return p.distance(b);
    }
    let s = ((a.y - p.y) * dx - (a.x - p.x) * dy) / len2;
    s.abs() * len2.sqrt()
}

#[inline]
fn point_to_line_perpendicular(p: &CoordinateXY, a: &CoordinateXY, b: &CoordinateXY) -> f64 {
    let dx = b.x - a.x;
    let dy = b.y - a.y;
    let len2 = dx * dx + dy * dy;
    let s = ((a.y - p.y) * dx - (a.x - p.x) * dy) / len2;
    s.abs() * len2.sqrt()
}

fn segment_to_segment_distance(
    a: &CoordinateXY,
    b: &CoordinateXY,
    c: &CoordinateXY,
    d: &CoordinateXY,
) -> f64 {
    if a == b {
        return point_to_segment_distance(a, c, d);
    }
    if c == d {
        return point_to_segment_distance(d, a, b);
    }

    let mut no_intersection = false;
    if !Envelope::intersects_bounds(a, b, c, d) {
        no_intersection = true;
    } else {
        let denom = (b.x - a.x) * (d.y - c.y) - (b.y - a.y) * (d.x - c.x);
        if denom == 0.0 {
            no_intersection = true;
        } else {
            let r_num = (a.y - c.y) * (d.x - c.x) - (a.x - c.x) * (d.y - c.y);
            let s_num = (a.y - c.y) * (b.x - a.x) - (a.x - c.x) * (b.y - a.y);
            let s = s_num / denom;
            let r = r_num / denom;
            if r < 0.0 || r > 1.0 || s < 0.0 || s > 1.0 {
                no_intersection = true;
            }
        }
    }

    if no_intersection {
        cpp_min(
            point_to_segment_distance(a, c, d),
            cpp_min(
                point_to_segment_distance(b, c, d),
                cpp_min(
                    point_to_segment_distance(c, a, b),
                    point_to_segment_distance(d, a, b),
                ),
            ),
        )
    } else {
        0.0
    }
}

#[inline]
fn z_get(p: &Coordinate, q: &Coordinate) -> f64 {
    if p.z.is_nan() {
        q.z
    } else {
        p.z
    }
}

#[inline]
fn z_interpolate_seg(p: &CoordinateXY, p1: &Coordinate, p2: &Coordinate) -> f64 {
    if p1.z.is_nan() {
        return p2.z;
    }
    if p2.z.is_nan() {
        return p1.z;
    }
    if p.equals_2d(p1) {
        return p1.z;
    }
    if p.equals_2d(p2) {
        return p2.z;
    }
    let dz = p2.z - p1.z;
    if dz == 0.0 {
        return p1.z;
    }
    let dx = p2.x - p1.x;
    let dy = p2.y - p1.y;
    let seglen = dx * dx + dy * dy;
    let xoff = p.x - p1.x;
    let yoff = p.y - p1.y;
    let plen = xoff * xoff + yoff * yoff;
    let frac = (plen / seglen).sqrt();
    p1.z + dz * frac
}

#[inline]
fn z_get_or_interpolate(p: &Coordinate, p1: &Coordinate, p2: &Coordinate) -> f64 {
    if !p.z.is_nan() {
        return p.z;
    }
    z_interpolate_seg(&p.to_xy(), p1, p2)
}

#[inline]
fn z_interpolate_pair(
    p: &CoordinateXY,
    p1: &Coordinate,
    p2: &Coordinate,
    q1: &Coordinate,
    q2: &Coordinate,
) -> f64 {
    let zp = z_interpolate_seg(p, p1, p2);
    let zq = z_interpolate_seg(p, q1, q2);
    if zp.is_nan() {
        return zq;
    }
    if zq.is_nan() {
        return zp;
    }
    (zp + zq) / 2.0
}

fn nearest_endpoint(
    p1: &CoordinateXY,
    p2: &CoordinateXY,
    q1: &CoordinateXY,
    q2: &CoordinateXY,
) -> CoordinateXY {
    let mut nearest = *p1;
    let mut min_dist = point_to_segment_distance(p1, q1, q2);

    let dist = point_to_segment_distance(p2, q1, q2);
    if dist < min_dist {
        min_dist = dist;
        nearest = *p2;
    }
    let dist = point_to_segment_distance(q1, p1, p2);
    if dist < min_dist {
        min_dist = dist;
        nearest = *q1;
    }
    let dist = point_to_segment_distance(q2, p1, p2);
    if dist < min_dist {
        nearest = *q2;
    }
    nearest
}

/// Computes the primary intersection point of two segments (matching `LineIntersector::computeIntersect`
/// returning `getIntersection(0)`), including Z interpolation and robustness fallback.
fn compute_segment_intersection(
    p1: &Coordinate,
    p2: &Coordinate,
    q1: &Coordinate,
    q2: &Coordinate,
) -> Option<Coordinate> {
    if !Envelope::intersects_bounds(p1, p2, q1, q2) {
        return None;
    }

    let pq1 = orientation_index_xy(p1.x, p1.y, p2.x, p2.y, q1.x, q1.y);
    let pq2 = orientation_index_xy(p1.x, p1.y, p2.x, p2.y, q2.x, q2.y);
    if (pq1 > 0 && pq2 > 0) || (pq1 < 0 && pq2 < 0) {
        return None;
    }

    let qp1 = orientation_index_xy(q1.x, q1.y, q2.x, q2.y, p1.x, p1.y);
    let qp2 = orientation_index_xy(q1.x, q1.y, q2.x, q2.y, p2.x, p2.y);
    if (qp1 > 0 && qp2 > 0) || (qp1 < 0 && qp2 < 0) {
        return None;
    }

    let collinear = pq1 == 0 && pq2 == 0 && qp1 == 0 && qp2 == 0;
    if collinear {
        let q1_in_p = Envelope::intersects_point_bounds(p1, p2, q1);
        let q2_in_p = Envelope::intersects_point_bounds(p1, p2, q2);
        let p1_in_q = Envelope::intersects_point_bounds(q1, q2, p1);
        let p2_in_q = Envelope::intersects_point_bounds(q1, q2, p2);

        if q1_in_p && q2_in_p {
            return Some(Coordinate::new_xyz(
                q1.x,
                q1.y,
                z_get_or_interpolate(q1, p1, p2),
            ));
        }
        if p1_in_q && p2_in_q {
            return Some(Coordinate::new_xyz(
                p1.x,
                p1.y,
                z_get_or_interpolate(p1, q1, q2),
            ));
        }
        if q1_in_p && p1_in_q {
            return Some(Coordinate::new_xyz(
                q1.x,
                q1.y,
                z_get_or_interpolate(q1, p1, p2),
            ));
        }
        if q1_in_p && p2_in_q {
            return Some(Coordinate::new_xyz(
                q1.x,
                q1.y,
                z_get_or_interpolate(q1, p1, p2),
            ));
        }
        if q2_in_p && p1_in_q {
            return Some(Coordinate::new_xyz(
                q2.x,
                q2.y,
                z_get_or_interpolate(q2, p1, p2),
            ));
        }
        if q2_in_p && p2_in_q {
            return Some(Coordinate::new_xyz(
                q2.x,
                q2.y,
                z_get_or_interpolate(q2, p1, p2),
            ));
        }
        return None;
    }

    if pq1 == 0 || pq2 == 0 || qp1 == 0 || qp2 == 0 {
        if p1.equals_2d(q1) {
            return Some(Coordinate::new_xyz(p1.x, p1.y, z_get(p1, q1)));
        }
        if p1.equals_2d(q2) {
            return Some(Coordinate::new_xyz(p1.x, p1.y, z_get(p1, q2)));
        }
        if p2.equals_2d(q1) {
            return Some(Coordinate::new_xyz(p2.x, p2.y, z_get(p2, q1)));
        }
        if p2.equals_2d(q2) {
            return Some(Coordinate::new_xyz(p2.x, p2.y, z_get(p2, q2)));
        }
        if pq1 == 0 {
            return Some(Coordinate::new_xyz(
                q1.x,
                q1.y,
                z_get_or_interpolate(q1, p1, p2),
            ));
        }
        if pq2 == 0 {
            return Some(Coordinate::new_xyz(
                q2.x,
                q2.y,
                z_get_or_interpolate(q2, p1, p2),
            ));
        }
        if qp1 == 0 {
            return Some(Coordinate::new_xyz(
                p1.x,
                p1.y,
                z_get_or_interpolate(p1, q1, q2),
            ));
        }
        return Some(Coordinate::new_xyz(
            p2.x,
            p2.y,
            z_get_or_interpolate(p2, q1, q2),
        ));
    }

    let p1_xy = p1.to_xy();
    let p2_xy = p2.to_xy();
    let q1_xy = q1.to_xy();
    let q2_xy = q2.to_xy();

    let mut pt = dd_line_intersection(&p1_xy, &p2_xy, &q1_xy, &q2_xy)
        .unwrap_or_else(|| nearest_endpoint(&p1_xy, &p2_xy, &q1_xy, &q2_xy));

    let env0 = Envelope::from_coords(&p1_xy, &p2_xy);
    let env1 = Envelope::from_coords(&q1_xy, &q2_xy);
    if !(env0.contains_coord(&pt) && env1.contains_coord(&pt)) {
        pt = nearest_endpoint(&p1_xy, &p2_xy, &q1_xy, &q2_xy);
    }

    let z = z_interpolate_pair(&pt, p1, p2, q1, q2);
    Some(Coordinate::new_xyz(pt.x, pt.y, z))
}

// ============================================================================
// LineSegment
// ============================================================================

/// A directed line segment defined by two [`Coordinate`] endpoints (`geos::geom::LineSegment`).
#[derive(Debug, Clone, Copy, Default)]
pub struct LineSegment {
    /// Segment start point.
    pub p0: Coordinate,
    /// Segment end point.
    pub p1: Coordinate,
}

impl LineSegment {
    /// Creates a new `LineSegment` from two [`Coordinate`] endpoints.
    #[inline]
    pub const fn new(p0: Coordinate, p1: Coordinate) -> Self {
        Self { p0, p1 }
    }

    /// Creates a new 2D `LineSegment` from `(x0, y0)` to `(x1, y1)`.
    #[inline]
    pub const fn from_xy(x0: f64, y0: f64, x1: f64, y1: f64) -> Self {
        Self {
            p0: Coordinate::new(x0, y0),
            p1: Coordinate::new(x1, y1),
        }
    }

    /// Creates a new `LineSegment` from any two [`Coord`] values.
    #[inline]
    pub fn from_coords(p0: &impl Coord, p1: &impl Coord) -> Self {
        Self {
            p0: p0.to_xyz(),
            p1: p1.to_xyz(),
        }
    }

    /// Replaces both endpoints of this segment.
    #[inline]
    pub fn set_coordinates(&mut self, p0: Coordinate, p1: Coordinate) {
        self.p0 = p0;
        self.p1 = p1;
    }

    /// Copies endpoints from `other`.
    #[inline]
    pub fn set_from(&mut self, other: &Self) {
        self.p0 = other.p0;
        self.p1 = other.p1;
    }

    /// Returns endpoint `0` or `1`, or `None` for out-of-range indices.
    #[inline]
    pub const fn get(&self, index: usize) -> Option<&Coordinate> {
        match index {
            0 => Some(&self.p0),
            1 => Some(&self.p1),
            _ => None,
        }
    }

    /// Returns mutable endpoint `0` or `1`, or `None` for out-of-range indices.
    #[inline]
    pub fn get_mut(&mut self, index: usize) -> Option<&mut Coordinate> {
        match index {
            0 => Some(&mut self.p0),
            1 => Some(&mut self.p1),
            _ => None,
        }
    }

    /// Returns the minimum X ordinate of this segment.
    #[inline]
    pub fn min_x(&self) -> f64 {
        cpp_min(self.p0.x, self.p1.x)
    }

    /// Returns the maximum X ordinate of this segment.
    #[inline]
    pub fn max_x(&self) -> f64 {
        cpp_max(self.p0.x, self.p1.x)
    }

    /// Returns the minimum Y ordinate of this segment.
    #[inline]
    pub fn min_y(&self) -> f64 {
        cpp_min(self.p0.y, self.p1.y)
    }

    /// Returns the maximum Y ordinate of this segment.
    #[inline]
    pub fn max_y(&self) -> f64 {
        cpp_max(self.p0.y, self.p1.y)
    }

    /// Returns the bounding [`Envelope`] of this segment.
    #[inline]
    pub fn envelope(&self) -> Envelope {
        Envelope::from_coords(&self.p0, &self.p1)
    }

    /// Computes the 2D Euclidean length of this line segment.
    #[inline]
    pub fn length(&self) -> f64 {
        self.p0.distance(&self.p1)
    }

    /// Returns `true` if this segment is horizontal (`p0.y == p1.y`).
    #[inline]
    pub fn is_horizontal(&self) -> bool {
        self.p0.y == self.p1.y
    }

    /// Returns `true` if this segment is vertical (`p0.x == p1.x`).
    #[inline]
    pub fn is_vertical(&self) -> bool {
        self.p0.x == self.p1.x
    }

    /// Determines the orientation of `seg` relative to `self`:
    /// `1` if wholly to the left, `-1` if wholly to the right, `0` if collinear or crossing.
    pub fn orientation_index_segment(&self, seg: &Self) -> i32 {
        let orient0 = orientation_index_xy(
            self.p0.x, self.p0.y, self.p1.x, self.p1.y, seg.p0.x, seg.p0.y,
        );
        let orient1 = orientation_index_xy(
            self.p0.x, self.p0.y, self.p1.x, self.p1.y, seg.p1.x, seg.p1.y,
        );
        if orient0 >= 0 && orient1 >= 0 {
            return orient0.max(orient1);
        }
        if orient0 <= 0 && orient1 <= 0 {
            return orient0.min(orient1);
        }
        0
    }

    /// Determines the orientation index of coordinate `p` relative to `self`:
    /// `1` (LEFT/CCW), `-1` (RIGHT/CW), or `0` (COLLINEAR).
    #[inline]
    pub fn orientation_index(&self, p: &impl Coord) -> i32 {
        orientation_index_xy(self.p0.x, self.p0.y, self.p1.x, self.p1.y, p.x(), p.y())
    }

    /// Reverses the direction of this segment in place.
    #[inline]
    pub fn reverse(&mut self) {
        std::mem::swap(&mut self.p0, &mut self.p1);
    }

    /// Returns a reversed copy of this segment.
    #[inline]
    pub const fn reversed(&self) -> Self {
        Self {
            p0: self.p1,
            p1: self.p0,
        }
    }

    /// Normalizes this segment so `p0 <= p1` lexicographically.
    #[inline]
    pub fn normalize(&mut self) {
        if self.p1.compare_to(&self.p0) < 0 {
            self.reverse();
        }
    }

    /// Returns a normalized copy of this segment.
    #[inline]
    pub fn normalized(&self) -> Self {
        let mut copy = *self;
        copy.normalize();
        copy
    }

    /// Returns the angle this segment makes with the positive X axis in radians (`atan2`).
    #[inline]
    pub fn angle(&self) -> f64 {
        (self.p1.y - self.p0.y).atan2(self.p1.x - self.p0.x)
    }

    /// Computes the 2D midpoint of this segment.
    #[inline]
    pub fn mid_point(&self) -> CoordinateXY {
        Self::mid_point_of(&self.p0, &self.p1)
    }

    /// Computes the 2D midpoint between `pt0` and `pt1`.
    #[inline]
    pub fn mid_point_of(pt0: &impl Coord, pt1: &impl Coord) -> CoordinateXY {
        CoordinateXY::new((pt0.x() + pt1.x()) / 2.0, (pt0.y() + pt1.y()) / 2.0)
    }

    /// Computes the minimum Euclidean distance between this segment and `ls`.
    #[inline]
    pub fn distance_segment(&self, ls: &Self) -> f64 {
        segment_to_segment_distance(
            &self.p0.to_xy(),
            &self.p1.to_xy(),
            &ls.p0.to_xy(),
            &ls.p1.to_xy(),
        )
    }

    /// Computes the minimum Euclidean distance between this segment and point `p`.
    #[inline]
    pub fn distance_point(&self, p: &impl Coord) -> f64 {
        point_to_segment_distance(&p.to_xy(), &self.p0.to_xy(), &self.p1.to_xy())
    }

    /// Computes the perpendicular distance between the infinite line of this segment and `p`.
    ///
    /// If the segment has zero length, returns the Euclidean distance from `p0` to `p`.
    #[inline]
    pub fn distance_perpendicular(&self, p: &impl Coord) -> f64 {
        if self.p0.equals_2d(&self.p1) {
            return self.p0.distance(p);
        }
        point_to_line_perpendicular(&p.to_xy(), &self.p0.to_xy(), &self.p1.to_xy())
    }

    /// Computes the signed perpendicular distance from the infinite line of this segment to `p`:
    /// positive on the left, negative on the right.
    #[inline]
    pub fn distance_perpendicular_oriented(&self, p: &impl Coord) -> f64 {
        if self.p0.equals_2d(&self.p1) {
            return self.p0.distance(p);
        }
        let dist = self.distance_perpendicular(p);
        if self.orientation_index(p) < 0 {
            -dist
        } else {
            dist
        }
    }

    /// Computes the interpolated coordinate at `segment_length_fraction` along this segment.
    #[inline]
    pub fn point_along(&self, segment_length_fraction: f64) -> Coordinate {
        Self::point_along_xyz(segment_length_fraction, &self.p0, &self.p1)
    }

    /// Computes the 2D coordinate at `fraction` along `p0..p1`.
    #[inline]
    pub fn point_along_xy(fraction: f64, p0: &CoordinateXY, p1: &CoordinateXY) -> CoordinateXY {
        CoordinateXY::new(
            p0.x + fraction * (p1.x - p0.x),
            p0.y + fraction * (p1.y - p0.y),
        )
    }

    /// Computes the XYZ coordinate at `fraction` along `p0..p1`.
    #[inline]
    pub fn point_along_xyz(fraction: f64, p0: &Coordinate, p1: &Coordinate) -> Coordinate {
        Coordinate::new_xyz(
            p0.x + fraction * (p1.x - p0.x),
            p0.y + fraction * (p1.y - p0.y),
            p0.z + fraction * (p1.z - p0.z),
        )
    }

    /// Computes the XYM coordinate at `fraction` along `p0..p1`.
    #[inline]
    pub fn point_along_xym(fraction: f64, p0: &CoordinateXYM, p1: &CoordinateXYM) -> CoordinateXYM {
        CoordinateXYM::new(
            p0.x + fraction * (p1.x - p0.x),
            p0.y + fraction * (p1.y - p0.y),
            p0.m + fraction * (p1.m - p0.m),
        )
    }

    /// Computes the XYZM coordinate at `fraction` along `p0..p1`.
    #[inline]
    pub fn point_along_xyzm(
        fraction: f64,
        p0: &CoordinateXYZM,
        p1: &CoordinateXYZM,
    ) -> CoordinateXYZM {
        CoordinateXYZM::new(
            p0.x + fraction * (p1.x - p0.x),
            p0.y + fraction * (p1.y - p0.y),
            p0.z + fraction * (p1.z - p0.z),
            p0.m + fraction * (p1.m - p0.m),
        )
    }

    /// Computes the coordinate at `segment_length_fraction` offset perpendicularly by
    /// `offset_distance` (positive to the left, negative to the right).
    ///
    /// Returns `Err(GeosError::IllegalState)` if the segment has zero length and
    /// `offset_distance != 0.0`.
    pub fn point_along_offset(
        &self,
        segment_length_fraction: f64,
        offset_distance: f64,
    ) -> GeosResult<Coordinate> {
        let segx = self.p0.x + segment_length_fraction * (self.p1.x - self.p0.x);
        let segy = self.p0.y + segment_length_fraction * (self.p1.y - self.p0.y);

        let dx = self.p1.x - self.p0.x;
        let dy = self.p1.y - self.p0.y;
        let len = (dx * dx + dy * dy).sqrt();

        let mut ux = 0.0;
        let mut uy = 0.0;
        if offset_distance != 0.0 {
            if len <= 0.0 {
                return Err(GeosError::illegal_state(
                    "Cannot compute offset from zero-length line segment",
                ));
            }
            ux = offset_distance * dx / len;
            uy = offset_distance * dy / len;
        }

        let offsetx = segx - uy;
        let offsety = segy + ux;
        Ok(Coordinate::new(offsetx, offsety))
    }

    /// Computes a parallel line segment offset by `offset_distance`
    /// (positive to the left, negative to the right).
    pub fn offset(&self, offset_distance: f64) -> GeosResult<Self> {
        let offset0 = self.point_along_offset(0.0, offset_distance)?;
        let offset1 = self.point_along_offset(1.0, offset_distance)?;
        Ok(Self::new(offset0, offset1))
    }

    /// Computes the projection factor `r` of point `p` onto the infinite line of this segment.
    #[inline]
    pub fn projection_factor(&self, p: &impl Coord) -> f64 {
        Self::projection_factor_of(&self.p0, &self.p1, p)
    }

    /// Computes the projection factor `r` of point `q` onto the infinite line `p0..p1`.
    pub fn projection_factor_of(p0: &impl Coord, p1: &impl Coord, q: &impl Coord) -> f64 {
        if q.equals_2d(p0) {
            return 0.0;
        }
        if q.equals_2d(p1) {
            return 1.0;
        }
        if p0.equals_2d(p1) {
            return 0.0;
        }
        let dx = p1.x() - p0.x();
        let dy = p1.y() - p0.y();
        let len2 = dx * dx + dy * dy;
        ((q.x() - p0.x()) * dx + (q.y() - p0.y()) * dy) / len2
    }

    /// Computes the clamped projection fraction in `[0.0, 1.0]` of `input_pt` along this segment.
    #[inline]
    pub fn segment_fraction(&self, input_pt: &impl Coord) -> f64 {
        self.projection_factor(input_pt).clamp(0.0, 1.0)
    }

    /// Projects point `p` onto the infinite line of this segment.
    #[inline]
    pub fn project_point(&self, p: &impl Coord) -> CoordinateXY {
        Self::project_point_of(&self.p0, &self.p1, p)
    }

    /// Projects [`Coordinate`] `p` onto the infinite line of this segment, preserving `p`
    /// verbatim if it equals `p0` or `p1` (matching `LineSegment::project(const Coordinate&, Coordinate&)`).
    pub fn project_coord(&self, p: &Coordinate) -> Coordinate {
        if p.equals_2d(&self.p0) || p.equals_2d(&self.p1) {
            return *p;
        }
        let r = self.projection_factor(p);
        Coordinate::new(
            self.p0.x + r * (self.p1.x - self.p0.x),
            self.p0.y + r * (self.p1.y - self.p0.y),
        )
    }

    /// Projects point `q` onto the infinite line `p0..p1`.
    pub fn project_point_of(p0: &impl Coord, p1: &impl Coord, q: &impl Coord) -> CoordinateXY {
        if q.equals_2d(p0) || q.equals_2d(p1) {
            return q.to_xy();
        }
        let r = Self::projection_factor_of(p0, p1, q);
        CoordinateXY::new(
            p0.x() + r * (p1.x() - p0.x()),
            p0.y() + r * (p1.y() - p0.y()),
        )
    }

    #[inline]
    fn project_by_factor(p0: &CoordinateXY, p1: &CoordinateXY, factor: f64) -> CoordinateXY {
        if factor == 1.0 {
            return *p1;
        }
        CoordinateXY::new(p0.x + factor * (p1.x - p0.x), p0.y + factor * (p1.y - p0.y))
    }

    /// Projects `seg` onto this line segment, returning the projected sub-segment or `None`
    /// if the projection does not overlap `(0.0, 1.0)`.
    pub fn project_segment(&self, seg: &Self) -> Option<Self> {
        let pf0 = self.projection_factor(&seg.p0);
        let pf1 = self.projection_factor(&seg.p1);

        if pf0 >= 1.0 && pf1 >= 1.0 {
            return None;
        }
        if pf0 <= 0.0 && pf1 <= 0.0 {
            return None;
        }

        let p0_xy = self.p0.to_xy();
        let p1_xy = self.p1.to_xy();

        let new_p0 = if pf0 < 0.0 {
            self.p0
        } else if pf0 > 1.0 {
            self.p1
        } else {
            Self::project_by_factor(&p0_xy, &p1_xy, pf0).into()
        };

        let new_p1 = if pf1 < 0.0 {
            self.p0
        } else if pf1 > 1.0 {
            self.p1
        } else {
            Self::project_by_factor(&p0_xy, &p1_xy, pf1).into()
        };

        Some(Self::new(new_p0, new_p1))
    }

    /// Computes the closest point on this segment to `p`.
    #[inline]
    pub fn closest_point(&self, p: &impl Coord) -> CoordinateXY {
        Self::closest_point_of(&self.p0, &self.p1, p)
    }

    /// Computes the closest point on segment `p0..p1` to `q`.
    pub fn closest_point_of(p0: &impl Coord, p1: &impl Coord, q: &impl Coord) -> CoordinateXY {
        let factor = Self::projection_factor_of(p0, p1, q);
        if factor > 0.0 && factor < 1.0 {
            return Self::project_by_factor(&p0.to_xy(), &p1.to_xy(), factor);
        }
        let dist0 = p0.distance(q);
        let dist1 = p1.distance(q);
        if dist0 < dist1 {
            p0.to_xy()
        } else {
            p1.to_xy()
        }
    }

    /// Returns `true` if `other` is topologically equal to `self` (ignoring direction).
    #[inline]
    pub fn equals_topo(&self, other: &Self) -> bool {
        (self.p0 == other.p0 && self.p1 == other.p1) || (self.p0 == other.p1 && self.p1 == other.p0)
    }

    /// Computes the closest pair of points `[pt_on_self, pt_on_line]` between two segments.
    pub fn closest_points(&self, line: &Self) -> [Coordinate; 2] {
        if let Some(int_pt) = self.intersection(line) {
            return [int_pt, int_pt];
        }

        let close00: Coordinate = self.closest_point(&line.p0).into();
        let mut min_dist = close00.distance(&line.p0);
        let mut closest_pt = [close00, line.p0];

        let close01: Coordinate = self.closest_point(&line.p1).into();
        let dist = close01.distance(&line.p1);
        if dist < min_dist {
            min_dist = dist;
            closest_pt = [close01, line.p1];
        }

        let close10: Coordinate = line.closest_point(&self.p0).into();
        let dist = close10.distance(&self.p0);
        if dist < min_dist {
            min_dist = dist;
            closest_pt = [self.p0, close10];
        }

        let close11: Coordinate = line.closest_point(&self.p1).into();
        let dist = close11.distance(&self.p1);
        if dist < min_dist {
            closest_pt = [self.p1, close11];
        }

        closest_pt
    }

    /// Computes the closest pair of 2D points between segments `p0..p1` and `q0..q1`.
    pub fn closest_points_of(
        p0: &CoordinateXY,
        p1: &CoordinateXY,
        q0: &CoordinateXY,
        q1: &CoordinateXY,
    ) -> [CoordinateXY; 2] {
        let c_p0: Coordinate = (*p0).into();
        let c_p1: Coordinate = (*p1).into();
        let c_q0: Coordinate = (*q0).into();
        let c_q1: Coordinate = (*q1).into();
        if let Some(int_pt) = compute_segment_intersection(&c_p0, &c_p1, &c_q0, &c_q1) {
            let xy = int_pt.to_xy();
            return [xy, xy];
        }

        let close00 = Self::closest_point_of(p0, p1, q0);
        let mut min_dist = close00.distance(q0);
        let mut closest_pt = [close00, *q0];

        let close01 = Self::closest_point_of(p0, p1, q1);
        let dist = close01.distance(q1);
        if dist < min_dist {
            min_dist = dist;
            closest_pt = [close01, *q1];
        }

        let close10 = Self::closest_point_of(q0, q1, p0);
        let dist = close10.distance(p0);
        if dist < min_dist {
            min_dist = dist;
            closest_pt = [*p0, close10];
        }

        let close11 = Self::closest_point_of(q0, q1, p1);
        let dist = close11.distance(p1);
        if dist < min_dist {
            closest_pt = [*p1, close11];
        }

        closest_pt
    }

    /// Computes an intersection point between this segment and `line`, or `None` if disjoint.
    #[inline]
    pub fn intersection(&self, line: &Self) -> Option<Coordinate> {
        compute_segment_intersection(&self.p0, &self.p1, &line.p0, &line.p1)
    }

    /// Computes the intersection point of the infinite lines defined by `self` and `line`,
    /// or `None` if parallel/collinear.
    #[inline]
    pub fn line_intersection(&self, line: &Self) -> Option<CoordinateXY> {
        dd_line_intersection(
            &self.p0.to_xy(),
            &self.p1.to_xy(),
            &line.p0.to_xy(),
            &line.p1.to_xy(),
        )
    }

    /// Converts this segment into a 2-point [`CoordinateSequence`].
    #[allow(clippy::wrong_self_convention)]
    #[inline]
    pub fn to_coordinate_sequence(&self) -> CoordinateSequence {
        CoordinateSequence::from_xyz(&[self.p0, self.p1])
    }

    /// Lexicographic 2D comparison (`-1`, `0`, `1`), matching `LineSegment::compareTo`.
    #[inline]
    pub fn compare_to(&self, other: &Self) -> i32 {
        let comp0 = self.p0.compare_to(&other.p0);
        if comp0 != 0 {
            return comp0;
        }
        self.p1.compare_to(&other.p1)
    }
}

impl PartialEq for LineSegment {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.compare_to(other) == 0
    }
}

impl PartialOrd for LineSegment {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        match self.p0.partial_cmp(&other.p0) {
            Some(Ordering::Equal) => self.p1.partial_cmp(&other.p1),
            ord => ord,
        }
    }
}

impl Hash for LineSegment {
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.p0.key_2d().hash(state);
        self.p1.key_2d().hash(state);
    }
}

impl fmt::Display for LineSegment {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "LINESEGMENT({} {},{} {})",
            self.p0.x, self.p0.y, self.p1.x, self.p1.y
        )
    }
}

// ============================================================================
// Rectangle (geos::algorithm::Rectangle)
// ============================================================================

/// Constructs an oriented rectangle from a base segment and three side points
/// (`geos::algorithm::Rectangle` in `include/geos/algorithm/Rectangle.h` and `src/algorithm/Rectangle.cpp`).
pub struct Rectangle;

impl Rectangle {
    /// Computes the four CW corner coordinates `[p0, p1, p2, p3]` of the rectangle defined by
    /// a base segment (`base_right_pt -> base_left_pt`) and points lying on the opposite, left,
    /// and right sides.
    ///
    /// Mirrors `Rectangle::createFromSidePts` up to ring assembly.
    pub fn corners_from_side_pts(
        base_right_pt: &CoordinateXY,
        base_left_pt: &CoordinateXY,
        opposite_pt: &CoordinateXY,
        left_side_pt: &CoordinateXY,
        right_side_pt: &CoordinateXY,
    ) -> [CoordinateXY; 4] {
        let dx = base_left_pt.x - base_right_pt.x;
        let dy = base_left_pt.y - base_right_pt.y;

        let base_c = Self::compute_line_equation_c(dx, dy, base_right_pt);
        let opp_c = Self::compute_line_equation_c(dx, dy, opposite_pt);
        let left_c = Self::compute_line_equation_c(-dy, dx, left_side_pt);
        let right_c = Self::compute_line_equation_c(-dy, dx, right_side_pt);

        let base_line = Self::create_line_for_standard_equation(-dy, dx, base_c);
        let opp_line = Self::create_line_for_standard_equation(-dy, dx, opp_c);
        let left_line = Self::create_line_for_standard_equation(-dx, -dy, left_c);
        let right_line = Self::create_line_for_standard_equation(-dx, -dy, right_c);

        let p0 = if right_side_pt.equals_2d(base_right_pt) {
            *base_right_pt
        } else {
            base_line
                .line_intersection(&right_line)
                .unwrap_or(CoordinateXY::NULL)
        };
        let p1 = if left_side_pt.equals_2d(base_left_pt) {
            *base_left_pt
        } else {
            base_line
                .line_intersection(&left_line)
                .unwrap_or(CoordinateXY::NULL)
        };
        let p2 = if left_side_pt.equals_2d(opposite_pt) {
            *opposite_pt
        } else {
            opp_line
                .line_intersection(&left_line)
                .unwrap_or(CoordinateXY::NULL)
        };
        let p3 = if right_side_pt.equals_2d(opposite_pt) {
            *opposite_pt
        } else {
            opp_line
                .line_intersection(&right_line)
                .unwrap_or(CoordinateXY::NULL)
        };

        [p0, p1, p2, p3]
    }

    /// Computes the closed 5-vertex exterior ring [`CoordinateSequence`] `[p0, p1, p2, p3, p0]`
    /// of the rectangle defined by the base segment and three side points.
    pub fn ring_from_side_pts(
        base_right_pt: &CoordinateXY,
        base_left_pt: &CoordinateXY,
        opposite_pt: &CoordinateXY,
        left_side_pt: &CoordinateXY,
        right_side_pt: &CoordinateXY,
    ) -> CoordinateSequence {
        let [p0, p1, p2, p3] = Self::corners_from_side_pts(
            base_right_pt,
            base_left_pt,
            opposite_pt,
            left_side_pt,
            right_side_pt,
        );
        CoordinateSequence::from_xy(&[p0, p1, p2, p3, p0])
    }

    /// Computes constant `C = a * p.y - b * p.x` (`Rectangle::computeLineEquationC`).
    #[inline]
    pub fn compute_line_equation_c(a: f64, b: f64, p: &CoordinateXY) -> f64 {
        a * p.y - b * p.x
    }

    /// Creates a [`LineSegment`] representing the line `a * x + b * y = c`
    /// (`Rectangle::createLineForStandardEquation`).
    pub fn create_line_for_standard_equation(a: f64, b: f64, c: f64) -> LineSegment {
        if b.abs() > a.abs() {
            LineSegment::new(
                Coordinate::new(0.0, c / b),
                Coordinate::new(1.0, c / b - a / b),
            )
        } else {
            LineSegment::new(
                Coordinate::new(c / a, 0.0),
                Coordinate::new(c / a - b / a, 1.0),
            )
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn basic_properties_normalize_and_display() {
        let mut ls = LineSegment::from_xy(3.0, 4.0, 0.0, 0.0);
        assert!((ls.length() - 5.0).abs() < 1e-12);
        assert_eq!(ls.min_x(), 0.0);
        assert_eq!(ls.max_x(), 3.0);
        assert_eq!(ls.min_y(), 0.0);
        assert_eq!(ls.max_y(), 4.0);
        assert!(!ls.is_horizontal());
        assert!(!ls.is_vertical());
        assert_eq!(ls.mid_point(), CoordinateXY::new(1.5, 2.0));
        assert_eq!(ls.to_string(), "LINESEGMENT(3 4,0 0)");

        let rev = ls.reversed();
        assert!(ls.equals_topo(&rev));
        assert_ne!(ls, rev);
        ls.normalize();
        assert_eq!(ls, rev);
        assert_eq!(ls.to_coordinate_sequence().len(), 2);

        let horiz = LineSegment::from_xy(0.0, 5.0, 10.0, 5.0);
        assert!(horiz.is_horizontal());
        assert!(!horiz.is_vertical());
        assert_eq!(horiz.angle(), 0.0);

        let vert = LineSegment::from_xy(2.0, 0.0, 2.0, 7.0);
        assert!(vert.is_vertical());
        assert!(!vert.is_horizontal());
    }

    #[test]
    fn orientation_projection_and_offset() {
        let ls = LineSegment::from_xy(0.0, 0.0, 10.0, 0.0);
        assert_eq!(ls.orientation_index(&CoordinateXY::new(5.0, 2.0)), 1);
        assert_eq!(ls.orientation_index(&CoordinateXY::new(5.0, -2.0)), -1);
        assert_eq!(ls.orientation_index(&CoordinateXY::new(5.0, 0.0)), 0);

        assert_eq!(
            ls.orientation_index_segment(&LineSegment::from_xy(1.0, 1.0, 9.0, 3.0)),
            1
        );
        assert_eq!(
            ls.orientation_index_segment(&LineSegment::from_xy(1.0, -1.0, 9.0, 0.0)),
            -1
        );
        assert_eq!(
            ls.orientation_index_segment(&LineSegment::from_xy(5.0, -1.0, 5.0, 1.0)),
            0
        );

        assert_eq!(
            ls.distance_perpendicular(&CoordinateXY::new(20.0, 3.0)),
            3.0
        );
        assert_eq!(
            ls.distance_perpendicular_oriented(&CoordinateXY::new(20.0, -3.0)),
            -3.0
        );
        assert_eq!(
            ls.distance_perpendicular_oriented(&CoordinateXY::new(20.0, 3.0)),
            3.0
        );

        assert_eq!(ls.projection_factor(&CoordinateXY::new(5.0, 7.0)), 0.5);
        assert_eq!(ls.projection_factor(&CoordinateXY::new(-5.0, 7.0)), -0.5);
        assert_eq!(ls.segment_fraction(&CoordinateXY::new(-5.0, 7.0)), 0.0);
        assert_eq!(ls.segment_fraction(&CoordinateXY::new(15.0, 7.0)), 1.0);
        assert_eq!(
            ls.project_point(&CoordinateXY::new(5.0, 7.0)),
            CoordinateXY::new(5.0, 0.0)
        );
        assert_eq!(
            ls.closest_point(&CoordinateXY::new(15.0, 7.0)),
            CoordinateXY::new(10.0, 0.0)
        );

        let proj = ls
            .project_segment(&LineSegment::from_xy(-2.0, 3.0, 4.0, 3.0))
            .unwrap();
        assert_eq!(proj, LineSegment::from_xy(0.0, 0.0, 4.0, 0.0));
        assert!(ls
            .project_segment(&LineSegment::from_xy(12.0, 1.0, 20.0, 1.0))
            .is_none());

        // Offset to left (+2) and right (-2)
        let off = ls.offset(2.0).unwrap();
        assert_eq!(off, LineSegment::from_xy(0.0, 2.0, 10.0, 2.0));
        let off_pt = ls.point_along_offset(0.5, -3.0).unwrap();
        assert_eq!(off_pt, Coordinate::new(5.0, -3.0));

        // Zero-length offset errors if offset != 0
        let zero = LineSegment::from_xy(1.0, 1.0, 1.0, 1.0);
        assert!(zero.offset(1.0).is_err());
        assert_eq!(
            zero.point_along_offset(0.5, 0.0).unwrap(),
            Coordinate::new(1.0, 1.0)
        );
    }

    #[test]
    fn intersections_and_closest_points() {
        let a = LineSegment::new(
            Coordinate::new_xyz(0.0, 0.0, 0.0),
            Coordinate::new_xyz(10.0, 10.0, 10.0),
        );
        let b = LineSegment::new(
            Coordinate::new_xyz(0.0, 10.0, 20.0),
            Coordinate::new_xyz(10.0, 0.0, 0.0),
        );
        let hit = a.intersection(&b).unwrap();
        assert_eq!(hit.x, 5.0);
        assert_eq!(hit.y, 5.0);
        // Z interpolated: 5.0 on a, 10.0 on b -> avg 7.5
        assert!((hit.z - 7.5).abs() < 1e-12);

        let parallel1 = LineSegment::from_xy(0.0, 0.0, 10.0, 0.0);
        let parallel2 = LineSegment::from_xy(0.0, 5.0, 10.0, 5.0);
        assert!(parallel1.intersection(&parallel2).is_none());
        assert!(parallel1.line_intersection(&parallel2).is_none());
        assert_eq!(parallel1.distance_segment(&parallel2), 5.0);

        // Non-intersecting segments whose infinite lines intersect
        let s1 = LineSegment::from_xy(0.0, 0.0, 2.0, 0.0);
        let s2 = LineSegment::from_xy(5.0, 1.0, 5.0, 3.0);
        assert!(s1.intersection(&s2).is_none());
        assert_eq!(s1.line_intersection(&s2), Some(CoordinateXY::new(5.0, 0.0)));
        let cp = s1.closest_points(&s2);
        assert_eq!(cp[0], Coordinate::new(2.0, 0.0));
        assert_eq!(cp[1], Coordinate::new(5.0, 1.0));

        // Collinear overlapping segments & shared endpoints
        let col1 = LineSegment::from_xy(0.0, 0.0, 10.0, 0.0);
        let col2 = LineSegment::from_xy(4.0, 0.0, 12.0, 0.0);
        assert_eq!(col1.intersection(&col2), Some(Coordinate::new(4.0, 0.0)));
        let col3 = LineSegment::from_xy(10.0, 0.0, 20.0, 0.0);
        assert_eq!(col1.intersection(&col3), Some(Coordinate::new(10.0, 0.0)));
        let col_disjoint = LineSegment::from_xy(11.0, 0.0, 20.0, 0.0);
        assert!(col1.intersection(&col_disjoint).is_none());

        // Endpoint-on-interior T-junction
        let horiz = LineSegment::new(
            Coordinate::new_xyz(0.0, 0.0, 0.0),
            Coordinate::new_xyz(10.0, 0.0, 10.0),
        );
        let tee = LineSegment::from_xy(5.0, 0.0, 5.0, 5.0);
        let tee_hit = horiz.intersection(&tee).unwrap();
        assert_eq!(tee_hit.x, 5.0);
        assert_eq!(tee_hit.y, 0.0);
        assert!((tee_hit.z - 5.0).abs() < 1e-12);

        // Near-collinear DD orientation precision (exceeds f64 cancellation)
        let big = LineSegment::from_xy(0.0, 0.0, 1e8, 1e8);
        assert_eq!(
            big.orientation_index(&CoordinateXY::new(1e8 + 1.0, 1e8 + 1.0 - 1e-7)),
            -1
        );
        assert_eq!(
            big.orientation_index(&CoordinateXY::new(1e8 + 1.0, 1e8 + 1.0 + 1e-7)),
            1
        );
    }

    #[test]
    fn rectangle_from_side_pts_axis_aligned_and_rotated() {
        // Axis-aligned square [0,10] x [0,10] with CW base along top/bottom
        // Base from right (10,0) to left (0,0), opposite at (5,10), left at (0,5), right at (10,5)
        let corners = Rectangle::corners_from_side_pts(
            &CoordinateXY::new(10.0, 0.0),
            &CoordinateXY::new(0.0, 0.0),
            &CoordinateXY::new(5.0, 10.0),
            &CoordinateXY::new(0.0, 5.0),
            &CoordinateXY::new(10.0, 5.0),
        );
        assert_eq!(corners[0], CoordinateXY::new(10.0, 0.0));
        assert_eq!(corners[1], CoordinateXY::new(0.0, 0.0));
        assert_eq!(corners[2], CoordinateXY::new(0.0, 10.0));
        assert_eq!(corners[3], CoordinateXY::new(10.0, 10.0));

        let ring = Rectangle::ring_from_side_pts(
            &CoordinateXY::new(10.0, 0.0),
            &CoordinateXY::new(0.0, 0.0),
            &CoordinateXY::new(5.0, 10.0),
            &CoordinateXY::new(0.0, 5.0),
            &CoordinateXY::new(10.0, 5.0),
        );
        assert_eq!(ring.len(), 5);
        assert_eq!(ring.get_xy(0), ring.get_xy(4));

        // 45-degree rotated rectangle
        let rot = Rectangle::corners_from_side_pts(
            &CoordinateXY::new(1.0, 0.0),
            &CoordinateXY::new(0.0, 1.0),
            &CoordinateXY::new(2.0, 3.0),
            &CoordinateXY::new(0.0, 1.0),
            &CoordinateXY::new(3.0, 2.0),
        );
        // Check orthogonality and side lengths
        let d01 = rot[0].distance(&rot[1]);
        let d23 = rot[2].distance(&rot[3]);
        let d12 = rot[1].distance(&rot[2]);
        let d30 = rot[3].distance(&rot[0]);
        assert!((d01 - d23).abs() < 1e-12);
        assert!((d12 - d30).abs() < 1e-12);
    }
}
