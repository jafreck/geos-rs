//! Circular arc geometric kernels matching GEOS 3.15.1
//! (`include/geos/algorithm/CircularArcs.h` and `src/algorithm/CircularArcs.cpp`).

use crate::core::constants::MATH_PI;
use crate::core::coord::{Coord, CoordinateXY};
use crate::core::coord_seq::CoordinateSequence;
use crate::core::envelope::Envelope;
use crate::core::line_segment::LineSegment;
use crate::core::predicates::angle::Angle;
use crate::core::predicates::orientation::Orientation;
use crate::core::topology::Quadrant;
use crate::core::util;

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
fn interpolate_value(a1: f64, a2: f64, frac: f64) -> f64 {
    let frac = util::clamp(frac, 0.0, 1.0);
    if a1.is_nan() {
        return a2;
    }
    if a2.is_nan() {
        return a1;
    }
    a1 + frac * (a2 - a1)
}

/// Pure coordinate-level circular arc calculations (`geos::algorithm::CircularArcs`).
pub struct CircularArcs;

impl CircularArcs {
    /// Returns the circle center of a circular arc defined by three points `p0`, `p1`, `p2`
    /// (`CircularArcs::getCenter`).
    ///
    /// For closed circles (`p0 == p2`), returns the midpoint of `p0` and `p1`.
    /// For collinear points, returns a coordinate with non-finite ordinates.
    pub fn get_center(p0: &impl Coord, p1: &impl Coord, p2: &impl Coord) -> CoordinateXY {
        if p0.equals_2d(p2) {
            // Closed circle
            return CoordinateXY::new(0.5 * (p0.x() + p1.x()), 0.5 * (p0.y() + p1.y()));
        }

        // Circumcenter formulas from Graphics Gems III
        let p0x = p0.x();
        let p0y = p0.y();
        let p1x = p1.x();
        let p1y = p1.y();
        let p2x = p2.x();
        let p2y = p2.y();

        let ax = p1x - p2x;
        let ay = p1y - p2y;
        let bx = p2x - p0x;
        let by = p2y - p0y;
        let cx = p0x - p1x;
        let cy = p0y - p1y;

        let d1 = -(bx * cx + by * cy);
        let d2 = -(cx * ax + cy * ay);
        let d3 = -(ax * bx + ay * by);

        let e1 = d2 * d3;
        let e2 = d3 * d1;
        let e3 = d1 * d2;
        let e = e1 + e2 + e3;

        let g3x = p0x + p1x + p2x;
        let g3y = p0y + p1y + p2y;
        let hx = (e1 * p0x + e2 * p1x + e3 * p2x) / e;
        let hy = (e1 * p0y + e2 * p1y + e3 * p2y) / e;

        let rx = 0.5 * (g3x - hx);
        let ry = 0.5 * (g3y - hy);
        CoordinateXY::new(rx, ry)
    }

    /// Returns the polar angle of `pt` relative to `center` in `[-Pi, Pi]`
    /// (`CircularArcs::getAngle`).
    #[inline]
    pub fn get_angle(pt: &impl Coord, center: &impl Coord) -> f64 {
        (pt.y() - center.y()).atan2(pt.x() - center.x())
    }

    /// Computes a direction point slightly nudged into the arc from the tangent at `theta`
    /// (`CircularArcs::getDirectionPoint`).
    #[inline]
    pub fn get_direction_point(
        center: &impl Coord,
        radius: f64,
        theta: f64,
        is_ccw: bool,
    ) -> CoordinateXY {
        let dt = MATH_PI / 4.0 * if is_ccw { 1.0 } else { -1.0 };
        Self::create_point(center, radius * 2.0_f64.sqrt() * (1.0 - 1e-6), theta + dt)
    }

    /// Computes the midpoint angle between `theta0` and `theta2` in the given orientation
    /// (`CircularArcs::getMidpointAngle`).
    pub fn get_midpoint_angle(theta0: f64, theta2: f64, is_ccw: bool) -> f64 {
        if !is_ccw {
            return Self::get_midpoint_angle(theta2, theta0, true);
        }

        if theta0 == theta2 {
            // Full circle
            return theta0 + MATH_PI;
        }

        let mut mid = (theta0 + theta2) / 2.0;
        if !Angle::is_within_ccw(mid, theta0, theta2) {
            mid += MATH_PI;
        }
        mid
    }

    /// Computes the midpoint coordinate of the circular arc from `p0` to `p2`
    /// (`CircularArcs::getMidpoint`).
    #[inline]
    pub fn get_midpoint(
        p0: &impl Coord,
        p2: &impl Coord,
        center: &impl Coord,
        radius: f64,
        is_ccw: bool,
    ) -> CoordinateXY {
        let start = Self::get_angle(p0, center);
        let stop = Self::get_angle(p2, center);
        let mid = Self::get_midpoint_angle(start, stop, is_ccw);
        Self::create_point(center, radius, mid)
    }

    /// Returns the point on a circle at `(center, radius, theta)` (`CircularArcs::createPoint`).
    #[inline]
    pub fn create_point(center: &impl Coord, radius: f64, theta: f64) -> CoordinateXY {
        CoordinateXY::new(
            center.x() + radius * theta.cos(),
            center.y() + radius * theta.sin(),
        )
    }

    /// Expands `e` to include the circular arc defined by `p0`, `p1`, `p2`
    /// (`CircularArcs::expandEnvelope`).
    pub fn expand_envelope(e: &mut Envelope, p0: &impl Coord, p1: &impl Coord, p2: &impl Coord) {
        e.expand_to_include_coord(p0);
        e.expand_to_include_coord(p1);
        e.expand_to_include_coord(p2);

        let center = Self::get_center(p0, p1, p2);

        // Zero-length arc
        if center.equals_2d(p0) || center.equals_2d(p1) {
            return;
        }

        // Collinear
        if !center.x.is_finite() || !center.y.is_finite() {
            return;
        }

        let pa0 = Quadrant::pseudo_angle(&center, p0);
        let pa1 = Quadrant::pseudo_angle(&center, p1);
        let pa2 = Quadrant::pseudo_angle(&center, p2);

        let mut q0 = pa0 as i32;
        let mut q2 = pa2 as i32;
        let r = center.distance(p1);

        if q0 == q2 {
            // Start and end quadrants are the same: either crosses all axes or none
            let is_between = pa1 > cpp_min(pa0, pa2) && pa1 < cpp_max(pa0, pa2);
            if !is_between {
                e.expand_to_include_xy(center.x, center.y + r);
                e.expand_to_include_xy(center.x - r, center.y);
                e.expand_to_include_xy(center.x, center.y - r);
                e.expand_to_include_xy(center.x + r, center.y);
            }
            return;
        }

        let orientation = Orientation::index(p0, p1, p2);
        if orientation == Orientation::CLOCKWISE {
            std::mem::swap(&mut q0, &mut q2);
        }

        let mut q = q0 + 1;
        while (q % 4) != ((q2 + 1) % 4) {
            match q % 4 {
                1 => e.expand_to_include_xy(center.x, center.y + r), // NW
                2 => e.expand_to_include_xy(center.x - r, center.y), // SW
                3 => e.expand_to_include_xy(center.x, center.y - r), // SE
                0 => e.expand_to_include_xy(center.x + r, center.y), // NE
                _ => unreachable!(),
            }
            q += 1;
        }
    }

    /// Interpolates `(z, m)` ordinates for point `pt` on the arc stored at `seq[i0..=i0+2]`
    /// (`CircularArcs::interpolateZM`).
    pub fn interpolate_zm(
        seq: &CoordinateSequence,
        i0: usize,
        center: &impl Coord,
        is_ccw: bool,
        pt: &impl Coord,
    ) -> (f64, f64) {
        let p0 = seq.get_xy(i0);
        let p1 = seq.get_xy(i0 + 1);
        let p2 = seq.get_xy(i0 + 2);

        let z1 = seq.get_z(i0 + 1);
        let m1 = seq.get_m(i0 + 1);
        if p1.equals_2d(pt) {
            return (z1, m1);
        }

        let mut z0 = seq.get_z(i0);
        let mut m0 = seq.get_m(i0);
        if p0.equals_2d(pt) {
            return (z0, m0);
        }

        let mut z2 = seq.get_z(i0 + 2);
        let mut m2 = seq.get_m(i0 + 2);
        if p2.equals_2d(pt) {
            return (z2, m2);
        }

        let mut theta0 = Self::get_angle(&p0, center);
        let theta1 = Self::get_angle(&p1, center);
        let mut theta2 = Self::get_angle(&p2, center);
        let theta = Self::get_angle(pt, center);

        if !is_ccw {
            std::mem::swap(&mut theta0, &mut theta2);
            std::mem::swap(&mut z0, &mut z2);
            std::mem::swap(&mut m0, &mut m2);
        }

        let z = if z1.is_nan() {
            let frac = Angle::fraction_ccw(theta, theta0, theta2);
            interpolate_value(z0, z2, frac)
        } else if Angle::is_within_ccw(theta, theta0, theta1) {
            let frac = Angle::fraction_ccw(theta, theta0, theta1);
            interpolate_value(z0, z1, frac)
        } else {
            let frac = Angle::fraction_ccw(theta, theta1, theta2);
            interpolate_value(z1, z2, frac)
        };

        let m = if m1.is_nan() {
            let frac = Angle::fraction_ccw(theta, theta0, theta2);
            interpolate_value(m0, m2, frac)
        } else if Angle::is_within_ccw(theta, theta0, theta1) {
            let frac = Angle::fraction_ccw(theta, theta0, theta1);
            interpolate_value(m0, m1, frac)
        } else {
            let frac = Angle::fraction_ccw(theta, theta1, theta2);
            interpolate_value(m1, m2, frac)
        };

        (z, m)
    }

    /// Computes the intersection points between a circle `(center, r)` and infinite line `p0-p1`
    /// (`CircularArcs::circleIntersectsLine`).
    ///
    /// Returns `(points, count)` where `count` is `0`, `1`, or `2` and the first `count`
    /// elements of `points` hold the intersections.
    pub fn circle_intersects_line(
        center: &impl Coord,
        r: f64,
        p0: &impl Coord,
        p1: &impl Coord,
    ) -> ([CoordinateXY; 2], usize) {
        let mut out = [CoordinateXY::NULL; 2];
        let x0 = center.x();
        let y0 = center.y();

        if p1.x() == p0.x() {
            // Vertical line
            let x = p1.x();

            if x > x0 + r || x < x0 - r {
                return (out, 0);
            }

            if x == x0 + r || x == x0 - r {
                out[0] = CoordinateXY::new(x, y0);
                return (out, 1);
            }

            let a = 1.0;
            let b = -2.0 * y0;
            let c = x * x - 2.0 * x * x0 + x0 * x0 + y0 * y0 - r * r;

            let d = (b * b - 4.0 * a * c).sqrt();
            let y1 = (-b + d) / (2.0 * a);
            let y2 = (-b - d) / (2.0 * a);

            out[0] = CoordinateXY::new(x, y1);
            out[1] = CoordinateXY::new(x, y2);
            return (out, 2);
        }

        let m = (p1.y() - p0.y()) / (p1.x() - p0.x());
        let b_line = p1.y() - p1.x() * m;

        // Substitute y = m*x + b_line into (x - x0)^2 + (y - y0)^2 = r^2
        let a = 1.0 + m * m;
        let b = -2.0 * x0 + 2.0 * m * b_line - 2.0 * m * y0;
        let c = x0 * x0 + b_line * b_line - 2.0 * b_line * y0 + y0 * y0 - r * r;

        let dd = b * b - 4.0 * a * c;
        if dd < 0.0 {
            return (out, 0);
        }

        let d = dd.sqrt();
        let x1 = (-b + d) / (2.0 * a);
        let x2 = (-b - d) / (2.0 * a);

        out[0] = CoordinateXY::new(x1, m * x1 + b_line);
        if d == 0.0 {
            return (out, 1);
        }

        out[1] = CoordinateXY::new(x2, m * x2 + b_line);
        (out, 2)
    }

    /// Computes the intersection points between a circle `(center, r)` and line segment `p0-p1`
    /// (`CircularArcs::circleIntersectsSegment`).
    pub fn circle_intersects_segment(
        center: &impl Coord,
        r: f64,
        p0: &impl Coord,
        p1: &impl Coord,
    ) -> ([CoordinateXY; 2], usize) {
        let mut out = [CoordinateXY::NULL; 2];
        let (isects, n) = Self::circle_intersects_line(center, r, p0, p1);
        if n == 0 {
            return (out, 0);
        }

        let seg_env = Envelope::from_coords(p0, p1);
        if seg_env.intersects_coord(&isects[0]) {
            out[0] = isects[0];
            if n > 1 && seg_env.intersects_coord(&isects[1]) {
                out[1] = isects[1];
                return (out, 2);
            }
            return (out, 1);
        }

        if n > 1 && seg_env.intersects_coord(&isects[1]) {
            out[0] = isects[1];
            return (out, 1);
        }

        (out, 0)
    }

    /// Returns whether `theta` lies within the arc from `t0` to `t2` in the given orientation
    /// (`CircularArcs::containsAngle`).
    ///
    /// Equal `t0` and `t2` represent a full circle.
    #[inline]
    pub fn contains_angle(mut t0: f64, mut t2: f64, is_ccw: bool, theta: f64) -> bool {
        if is_ccw {
            std::mem::swap(&mut t0, &mut t2);
        }

        t2 -= t0;
        let theta = theta - t0;

        let norm = Angle::normalize_positive(theta);
        norm == 0.0 || norm >= Angle::normalize_positive(t2)
    }

    /// Returns whether point `q` (assumed to lie on the circle) falls between arc endpoints
    /// `p0` and `p2` (`CircularArcs::containsPointOnCircle`).
    #[inline]
    pub fn contains_point_on_circle(
        center: &impl Coord,
        p0: &impl Coord,
        p2: &impl Coord,
        is_ccw: bool,
        q: &impl Coord,
    ) -> bool {
        if p0.equals_2d(p2) {
            return true;
        }
        let t0 = Self::get_angle(p0, center);
        let t2 = Self::get_angle(p2, center);
        let theta = Self::get_angle(q, center);
        Self::contains_angle(t0, t2, is_ccw, theta)
    }

    /// Returns the closest point on the arc `(c, r, p0, p2, is_ccw)` to point `q`
    /// (`CircularArcs::closestPointArcPoint`).
    pub fn closest_point_arc_point(
        c: &impl Coord,
        r: f64,
        p0: &impl Coord,
        p2: &impl Coord,
        is_ccw: bool,
        q: &impl Coord,
    ) -> CoordinateXY {
        if !r.is_finite() {
            return LineSegment::closest_point_of(p0, p2, q);
        }

        let distance_to_center = q.distance(c);
        if distance_to_center == 0.0 {
            return p0.to_xy();
        }

        let i = CoordinateXY::new(
            c.x() + (q.x() - c.x()) * (r / distance_to_center),
            c.y() + (q.y() - c.y()) * (r / distance_to_center),
        );

        if i.equals_2d(p0)
            || i.equals_2d(p2)
            || Self::contains_point_on_circle(c, p0, p2, is_ccw, &i)
        {
            return i;
        }

        if q.distance(p0) < q.distance(p2) {
            p0.to_xy()
        } else {
            p2.to_xy()
        }
    }

    /// Computes the distance between an arc and point `q` (`CircularArcs::distanceArcPoint`).
    #[inline]
    pub fn distance_arc_point(
        c: &impl Coord,
        r: f64,
        p0: &impl Coord,
        p2: &impl Coord,
        is_ccw: bool,
        q: &impl Coord,
    ) -> f64 {
        let p = Self::closest_point_arc_point(c, r, p0, p2, is_ccw, q);
        p.distance(q)
    }

    /// Computes the pair of closest points `[pt_on_arc, pt_on_segment]` between an arc and
    /// line segment `q0-q1` (`CircularArcs::closestPointsArcSegment`).
    pub fn closest_points_arc_segment(
        c: &impl Coord,
        r: f64,
        p0: &impl Coord,
        p2: &impl Coord,
        is_ccw: bool,
        q0: &impl Coord,
        q1: &impl Coord,
    ) -> [CoordinateXY; 2] {
        let p0_xy = p0.to_xy();
        let p2_xy = p2.to_xy();
        let q0_xy = q0.to_xy();
        let q1_xy = q1.to_xy();

        if !r.is_finite() {
            return LineSegment::closest_points_of(&p0_xy, &p2_xy, &q0_xy, &q1_xy);
        }

        let d = LineSegment::closest_point_of(q0, q1, c);
        let dist_cd = d.distance(c);

        if dist_cd <= r {
            let (isects, n) = Self::circle_intersects_segment(c, r, q0, q1);
            if n > 0 && Self::contains_point_on_circle(c, p0, p2, is_ccw, &isects[0]) {
                return [isects[0], isects[0]];
            }
            if n > 1 && Self::contains_point_on_circle(c, p0, p2, is_ccw, &isects[1]) {
                return [isects[1], isects[1]];
            }

            let candidates = [
                [
                    Self::closest_point_arc_point(c, r, p0, p2, is_ccw, q0),
                    q0_xy,
                ],
                [
                    Self::closest_point_arc_point(c, r, p0, p2, is_ccw, q1),
                    q1_xy,
                ],
                [p0_xy, LineSegment::closest_point_of(q0, q1, p0)],
                [p2_xy, LineSegment::closest_point_of(q0, q1, p2)],
                [Self::closest_point_arc_point(c, r, p0, p2, is_ccw, &d), d],
            ];

            let mut best = candidates[0];
            let mut best_dist = best[0].distance(&best[1]);
            for cand in &candidates[1..] {
                let dist = cand[0].distance(&cand[1]);
                if dist < best_dist {
                    best_dist = dist;
                    best = *cand;
                }
            }
            return best;
        }

        let g = CoordinateXY::new(
            c.x() + (d.x - c.x()) * (r / dist_cd),
            c.y() + (d.y - c.y()) * (r / dist_cd),
        );

        if Self::contains_point_on_circle(c, p0, p2, is_ccw, &g) {
            return [g, d];
        }

        let e0 = LineSegment::closest_point_of(q0, q1, p0);
        let e1 = LineSegment::closest_point_of(q0, q1, p2);
        if e0.distance(p0) < e1.distance(p2) {
            [p0_xy, e0]
        } else {
            [p2_xy, e1]
        }
    }

    /// Computes the distance between an arc and line segment `q0-q1`
    /// (`CircularArcs::distanceArcSegment`).
    #[inline]
    pub fn distance_arc_segment(
        c: &impl Coord,
        r: f64,
        p0: &impl Coord,
        p2: &impl Coord,
        is_ccw: bool,
        q0: &impl Coord,
        q1: &impl Coord,
    ) -> f64 {
        let pts = Self::closest_points_arc_segment(c, r, p0, p2, is_ccw, q0, q1);
        pts[0].distance(&pts[1])
    }

    /// Computes the pair of closest points `[pt_on_a, pt_on_b]` between two circular arcs
    /// (`CircularArcs::closestPointsArcArc`).
    #[allow(clippy::too_many_arguments)]
    pub fn closest_points_arc_arc(
        ca: &impl Coord,
        ra: f64,
        a0: &impl Coord,
        a2: &impl Coord,
        a_ccw: bool,
        cb: &impl Coord,
        rb: f64,
        b0: &impl Coord,
        b2: &impl Coord,
        b_ccw: bool,
    ) -> [CoordinateXY; 2] {
        let a0_xy = a0.to_xy();
        let a2_xy = a2.to_xy();
        let b0_xy = b0.to_xy();
        let b2_xy = b2.to_xy();

        if !ra.is_finite() {
            if !rb.is_finite() {
                return LineSegment::closest_points_of(&a0_xy, &a2_xy, &b0_xy, &b2_xy);
            }
            let [pb, pa] = Self::closest_points_arc_segment(cb, rb, b0, b2, b_ccw, a0, a2);
            return [pa, pb];
        } else if !rb.is_finite() {
            return Self::closest_points_arc_segment(ca, ra, a0, a2, a_ccw, b0, b2);
        }

        let d = ca.distance(cb);

        let disjoint = d > (ra + rb);
        let contained = d < (ra - rb).abs();
        let concentric = d == 0.0;
        let cocircular = concentric && (ra == rb);
        let overlapping = !(disjoint || contained || concentric);

        let mut pts_a = Vec::with_capacity(6);
        pts_a.push(a0_xy);
        pts_a.push(a2_xy);
        let mut pts_b = Vec::with_capacity(6);
        pts_b.push(b0_xy);
        pts_b.push(b2_xy);

        if overlapping || cocircular {
            if let Some(isect) =
                Self::arc_intersection_point(ca, ra, a0, a2, a_ccw, cb, rb, b0, b2, b_ccw)
            {
                return [isect, isect];
            }
        }

        if !concentric {
            // Points on A and B intersecting the line between ca and cb
            {
                let theta = Self::get_angle(cb, ca);
                let at0 = Self::get_angle(a0, ca);
                let at2 = Self::get_angle(a2, ca);

                if Self::contains_angle(at0, at2, a_ccw, theta) {
                    pts_a.push(Self::create_point(ca, ra, theta));
                }
                if Self::contains_angle(at0, at2, a_ccw, theta + MATH_PI) {
                    pts_a.push(Self::create_point(ca, ra, theta + MATH_PI));
                }
            }

            {
                let theta = Self::get_angle(ca, cb);
                let bt0 = Self::get_angle(b0, cb);
                let bt2 = Self::get_angle(b2, cb);

                if Self::contains_angle(bt0, bt2, b_ccw, theta) {
                    pts_b.push(Self::create_point(cb, rb, theta));
                }
                if Self::contains_angle(bt0, bt2, b_ccw, theta + MATH_PI) {
                    pts_b.push(Self::create_point(cb, rb, theta + MATH_PI));
                }
            }
        }

        // Points on A intersecting line from ca to b0 / b2
        if Self::contains_point_on_circle(ca, a0, a2, a_ccw, b0) {
            pts_a.push(Self::create_point(ca, ra, Self::get_angle(b0, ca)));
        }
        if Self::contains_point_on_circle(ca, a0, a2, a_ccw, b2) {
            pts_a.push(Self::create_point(ca, ra, Self::get_angle(b2, ca)));
        }

        // Points on B intersecting line from cb to a0 / a2
        if Self::contains_point_on_circle(cb, b0, b2, b_ccw, a0) {
            pts_b.push(Self::create_point(cb, rb, Self::get_angle(a0, cb)));
        }
        if Self::contains_point_on_circle(cb, b0, b2, b_ccw, a2) {
            pts_b.push(Self::create_point(cb, rb, Self::get_angle(a2, cb)));
        }

        let mut min_dist = f64::INFINITY;
        let mut ret = [a0_xy, b0_xy];
        for pa in &pts_a {
            for pb in &pts_b {
                let dist = pa.distance(pb);
                if dist < min_dist {
                    min_dist = dist;
                    ret[0] = *pa;
                    ret[1] = *pb;
                }
            }
        }
        ret
    }

    /// Computes the distance between two circular arcs (`CircularArcs::distanceArcArc`).
    #[allow(clippy::too_many_arguments)]
    #[inline]
    pub fn distance_arc_arc(
        ca: &impl Coord,
        ra: f64,
        a0: &impl Coord,
        a2: &impl Coord,
        a_ccw: bool,
        cb: &impl Coord,
        rb: f64,
        b0: &impl Coord,
        b2: &impl Coord,
        b_ccw: bool,
    ) -> f64 {
        let pts = Self::closest_points_arc_arc(ca, ra, a0, a2, a_ccw, cb, rb, b0, b2, b_ccw);
        pts[0].distance(&pts[1])
    }

    /// Returns a single XY intersection point between two cocircular arcs, if one exists
    /// (`CircularArcs::cocircularArcsIntersectionPoint`).
    #[allow(clippy::too_many_arguments)]
    pub fn cocircular_arcs_intersection_point(
        center: &impl Coord,
        radius: f64,
        a0: &impl Coord,
        a2: &impl Coord,
        a_ccw: bool,
        b0: &impl Coord,
        b2: &impl Coord,
        b_ccw: bool,
    ) -> Option<CoordinateXY> {
        let ap0 = Angle::normalize_positive(if a_ccw {
            Self::get_angle(a0, center)
        } else {
            Self::get_angle(a2, center)
        });
        let ap1 = Angle::normalize_positive(if a_ccw {
            Self::get_angle(a2, center)
        } else {
            Self::get_angle(a0, center)
        });
        let bp0 = Angle::normalize_positive(if b_ccw {
            Self::get_angle(b0, center)
        } else {
            Self::get_angle(b2, center)
        });
        let bp1 = Angle::normalize_positive(if b_ccw {
            Self::get_angle(b2, center)
        } else {
            Self::get_angle(b0, center)
        });

        if Angle::is_within_ccw(bp0, ap0, ap1) {
            return Some(Self::create_point(center, radius, bp0));
        }
        if Angle::is_within_ccw(bp1, ap0, ap1) {
            return Some(Self::create_point(center, radius, bp1));
        }
        if Angle::is_within_ccw(ap0, bp0, bp1) {
            return Some(Self::create_point(center, radius, ap0));
        }
        None
    }

    /// Returns a single XY intersection point between two circular arcs, if one exists
    /// (`CircularArcs::arcIntersectionPoint`).
    #[allow(clippy::too_many_arguments)]
    pub fn arc_intersection_point(
        ca: &impl Coord,
        ra: f64,
        a0: &impl Coord,
        a2: &impl Coord,
        a_ccw: bool,
        cb: &impl Coord,
        rb: f64,
        b0: &impl Coord,
        b2: &impl Coord,
        b_ccw: bool,
    ) -> Option<CoordinateXY> {
        let d = ca.distance(cb);

        if d > ra + rb {
            return None;
        }
        if d < (ra - rb).abs() {
            return None;
        }

        // Matches explicit std::fma(ra - rb, (ra + rb) / (d + d), d * 0.5) in GEOS CircularArcs.cpp
        let a = (ra - rb).mul_add((ra + rb) / (d + d), d * 0.5);

        if a == 0.0 || (d == 0.0 && ra == rb) {
            return Self::cocircular_arcs_intersection_point(ca, ra, a0, a2, a_ccw, b0, b2, b_ccw);
        }

        // Explicitly check endpoint intersections
        if a0.equals_2d(b0) || a0.equals_2d(b2) {
            return Some(a0.to_xy());
        }
        if a2.equals_2d(b0) || a2.equals_2d(b2) {
            return Some(a2.to_xy());
        }

        let dx = cb.x() - ca.x();
        let dy = cb.y() - ca.y();

        let p = CoordinateXY::new(ca.x() + a * dx / d, ca.y() + a * dy / d);
        let h = (ra * ra - a * a).sqrt();

        let isect0 = CoordinateXY::new(p.x + h * dy / d, p.y - h * dx / d);
        let isect1 = CoordinateXY::new(p.x - h * dy / d, p.y + h * dx / d);

        if Self::contains_point_on_circle(ca, a0, a2, a_ccw, &isect0)
            && Self::contains_point_on_circle(cb, b0, b2, b_ccw, &isect0)
        {
            return Some(isect0);
        }

        if Self::contains_point_on_circle(ca, a0, a2, a_ccw, &isect1)
            && Self::contains_point_on_circle(cb, b0, b2, b_ccw, &isect1)
        {
            return Some(isect1);
        }

        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::coord::CoordinateXYZM;

    #[test]
    fn center_midpoint_and_envelope() {
        let p0 = CoordinateXY::new(1.0, 0.0);
        let p1 = CoordinateXY::new(0.0, 1.0);
        let p2 = CoordinateXY::new(-1.0, 0.0);

        let c = CircularArcs::get_center(&p0, &p1, &p2);
        assert!(c.x.abs() < 1e-12 && c.y.abs() < 1e-12);

        // Closed circle
        let closed_c = CircularArcs::get_center(&p0, &p2, &p0);
        assert!(closed_c.x.abs() < 1e-12 && closed_c.y.abs() < 1e-12);

        // Midpoint of upper semicircle CCW is (0, 1)
        let mid = CircularArcs::get_midpoint(&p0, &p2, &c, 1.0, true);
        assert!(mid.x.abs() < 1e-12 && (mid.y - 1.0).abs() < 1e-12);
        // CW midpoint of same endpoints is (0, -1)
        let mid_cw = CircularArcs::get_midpoint(&p0, &p2, &c, 1.0, false);
        assert!(mid_cw.x.abs() < 1e-12 && (mid_cw.y + 1.0).abs() < 1e-12);

        // Envelope of 270-degree CCW arc from (1,0) through (0,1) to (0,-1)
        let mut env = Envelope::new();
        CircularArcs::expand_envelope(
            &mut env,
            &CoordinateXY::new(1.0, 0.0),
            &CoordinateXY::new(0.0, 1.0),
            &CoordinateXY::new(0.0, -1.0),
        );
        assert!((env.min_x() + 1.0).abs() < 1e-12);
        assert!((env.max_x() - 1.0).abs() < 1e-12);
        assert!((env.min_y() + 1.0).abs() < 1e-12);
        assert!((env.max_y() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn circle_line_and_segment_intersections() {
        let c = CoordinateXY::new(0.0, 0.0);

        // Horizontal line through center
        let (pts, n) = CircularArcs::circle_intersects_line(
            &c,
            5.0,
            &CoordinateXY::new(-10.0, 0.0),
            &CoordinateXY::new(10.0, 0.0),
        );
        assert_eq!(n, 2);
        assert!((pts[0].x - 5.0).abs() < 1e-12 && pts[0].y.abs() < 1e-12);
        assert!((pts[1].x + 5.0).abs() < 1e-12 && pts[1].y.abs() < 1e-12);

        // Vertical tangent line
        let (pts_v, nv) = CircularArcs::circle_intersects_line(
            &c,
            5.0,
            &CoordinateXY::new(5.0, -10.0),
            &CoordinateXY::new(5.0, 10.0),
        );
        assert_eq!(nv, 1);
        assert_eq!(pts_v[0], CoordinateXY::new(5.0, 0.0));

        // Segment intersecting only one side
        let (pts_s, ns) = CircularArcs::circle_intersects_segment(
            &c,
            5.0,
            &CoordinateXY::new(0.0, 0.0),
            &CoordinateXY::new(10.0, 0.0),
        );
        assert_eq!(ns, 1);
        assert!((pts_s[0].x - 5.0).abs() < 1e-12);
    }

    #[test]
    fn arc_distances_intersections_and_interpolate_zm() {
        let ca = CoordinateXY::new(0.0, 0.0);
        let a0 = CoordinateXY::new(1.0, 0.0);
        let a2 = CoordinateXY::new(-1.0, 0.0);

        // Distance from (0, 3) to upper unit semicircle is 2
        let dist_pt = CircularArcs::distance_arc_point(
            &ca,
            1.0,
            &a0,
            &a2,
            true,
            &CoordinateXY::new(0.0, 3.0),
        );
        assert!((dist_pt - 2.0).abs() < 1e-12);

        // Distance from (0, -3) to upper unit semicircle is distance to (1,0) or (-1,0) = sqrt(10)
        let dist_below = CircularArcs::distance_arc_point(
            &ca,
            1.0,
            &a0,
            &a2,
            true,
            &CoordinateXY::new(0.0, -3.0),
        );
        assert!((dist_below - 10.0_f64.sqrt()).abs() < 1e-12);

        // Distance from upper unit semicircle to horizontal segment y = 3
        let dist_seg = CircularArcs::distance_arc_segment(
            &ca,
            1.0,
            &a0,
            &a2,
            true,
            &CoordinateXY::new(-5.0, 3.0),
            &CoordinateXY::new(5.0, 3.0),
        );
        assert!((dist_seg - 2.0).abs() < 1e-12);

        // Intersecting arcs
        let cb = CoordinateXY::new(1.0, 0.0);
        let b0 = CoordinateXY::new(2.0, 0.0);
        let b2 = CoordinateXY::new(0.0, 0.0);
        let isect = CircularArcs::arc_intersection_point(
            &ca, 1.0, &a0, &a2, true, &cb, 1.0, &b0, &b2, true,
        )
        .unwrap();
        assert!((isect.x - 0.5).abs() < 1e-12);
        assert!((isect.y - (3.0_f64.sqrt() / 2.0)).abs() < 1e-12);
        assert_eq!(
            CircularArcs::distance_arc_arc(&ca, 1.0, &a0, &a2, true, &cb, 1.0, &b0, &b2, true),
            0.0
        );

        // Disjoint arcs
        let cb_far = CoordinateXY::new(4.0, 0.0);
        let dist_aa = CircularArcs::distance_arc_arc(
            &ca,
            1.0,
            &a0,
            &a2,
            true,
            &cb_far,
            1.0,
            &CoordinateXY::new(5.0, 0.0),
            &CoordinateXY::new(3.0, 0.0),
            true,
        );
        assert!((dist_aa - 2.0).abs() < 1e-12);

        // Interpolate ZM along upper unit semicircle
        let seq = CoordinateSequence::from_xyzm(&[
            CoordinateXYZM::new(1.0, 0.0, 0.0, 10.0),
            CoordinateXYZM::new(0.0, 1.0, 10.0, 20.0),
            CoordinateXYZM::new(-1.0, 0.0, 20.0, 30.0),
        ]);
        let pt45 = CircularArcs::create_point(&ca, 1.0, Angle::PI_OVER_4);
        let (z, m) = CircularArcs::interpolate_zm(&seq, 0, &ca, true, &pt45);
        assert!((z - 5.0).abs() < 1e-12);
        assert!((m - 15.0).abs() < 1e-12);
    }
}
