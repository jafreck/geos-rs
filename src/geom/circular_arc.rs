//! Circular arc representation (`geos::geom::CircularArc`) matching GEOS 3.15.1
//! (`include/geos/geom/CircularArc.h` and `src/geom/CircularArc.cpp`).

use std::fmt;
use std::sync::{Arc, OnceLock};

use crate::core::constants::MATH_PI;
use crate::core::{
    CircularArcs, Coord, CoordinateSequence, CoordinateType, CoordinateXY, CoordinateXYZM,
    CurveToLineParams, Distance, Envelope, GeosError, GeosResult, Location, Orientation,
    TrianglePredicate,
};

/// A reference to three consecutive points `(p0, p1, p2)` in a [`CoordinateSequence`]
/// defining a circular arc, with lazy cached calculation of center, radius, and orientation.
///
/// Mirrors `geos::geom::CircularArc` safely without raw pointers using `Arc<CoordinateSequence>`
/// and `OnceLock` caches (`Send + Sync`, zero `unsafe`).
#[derive(Debug, Clone)]
pub struct CircularArc {
    seq: Arc<CoordinateSequence>,
    pos: usize,
    center: OnceLock<CoordinateXY>,
    radius: OnceLock<f64>,
    orientation: OnceLock<i32>,
}

impl CircularArc {
    /// Creates a `CircularArc` referencing `seq[pos..=pos + 2]`.
    ///
    /// # Panics
    /// Panics if `pos + 2 >= seq.len()`. Use [`Self::try_new`] for fallible construction.
    pub fn new(seq: Arc<CoordinateSequence>, pos: usize) -> Self {
        assert!(
            pos.checked_add(2).is_some_and(|end| end < seq.len()),
            "CircularArc requires at least 3 coordinates starting at pos"
        );
        Self {
            seq,
            pos,
            center: OnceLock::new(),
            radius: OnceLock::new(),
            orientation: OnceLock::new(),
        }
    }

    /// Fallibly creates a `CircularArc` referencing `seq[pos..=pos + 2]`.
    ///
    /// Returns [`GeosError::IllegalArgument`] if `pos + 2 >= seq.len()`.
    pub fn try_new(seq: Arc<CoordinateSequence>, pos: usize) -> GeosResult<Self> {
        if !pos.checked_add(2).is_some_and(|end| end < seq.len()) {
            return Err(GeosError::illegal_argument(
                "CircularArc requires at least 3 coordinates starting at pos",
            ));
        }
        Ok(Self {
            seq,
            pos,
            center: OnceLock::new(),
            radius: OnceLock::new(),
            orientation: OnceLock::new(),
        })
    }

    /// Creates a `CircularArc` referencing `seq[pos..=pos + 2]` with precomputed
    /// `center`, `radius`, and `orientation` (not checked for consistency with coordinates,
    /// matching GEOS `CircularArc(seq, pos, center, radius, orientation)`).
    ///
    /// # Panics
    /// Panics if `pos + 2 >= seq.len()`.
    pub fn with_params(
        seq: Arc<CoordinateSequence>,
        pos: usize,
        center: CoordinateXY,
        radius: f64,
        orientation: i32,
    ) -> Self {
        assert!(
            pos.checked_add(2).is_some_and(|end| end < seq.len()),
            "CircularArc requires at least 3 coordinates starting at pos"
        );
        let center_lock = OnceLock::new();
        let _ = center_lock.set(center);
        let radius_lock = OnceLock::new();
        let _ = radius_lock.set(radius);
        let orientation_lock = OnceLock::new();
        let _ = orientation_lock.set(orientation);
        Self {
            seq,
            pos,
            center: center_lock,
            radius: radius_lock,
            orientation: orientation_lock,
        }
    }

    /// Creates a `CircularArc` from three coordinates of any concrete [`Coord`] type,
    /// allocating a 3-point [`CoordinateSequence`] (`CircularArc::create(p0, p1, p2)`).
    pub fn from_coords<C: Coord>(p0: C, p1: C, p2: C) -> Self {
        let mut seq = CoordinateSequence::with_zm_capacity(3, C::HAS_Z, C::HAS_M);
        seq.push(p0);
        seq.push(p1);
        seq.push(p2);
        Self::new(Arc::new(seq), 0)
    }

    /// Creates a `CircularArc` from endpoints `p0` and `p2`, circle `center`, `radius`,
    /// and `orientation`, computing the midpoint `p1` (and averaging Z/M if present),
    /// matching `CircularArc::create(p0, p2, center, radius, orientation)`.
    pub fn from_endpoints_and_circle<C: Coord>(
        p0: C,
        p2: C,
        center: CoordinateXY,
        radius: f64,
        orientation: i32,
    ) -> Self {
        let mut seq = CoordinateSequence::with_zm_capacity(3, C::HAS_Z, C::HAS_M);
        let mid_xy = CircularArcs::get_midpoint(
            &p0,
            &p2,
            &center,
            radius,
            orientation == Orientation::COUNTERCLOCKWISE,
        );
        let mut mid = CoordinateXYZM::new_xy(mid_xy.x, mid_xy.y);
        if C::HAS_Z {
            mid.z = 0.5 * (p0.z() + p2.z());
        }
        if C::HAS_M {
            mid.m = 0.5 * (p0.m() + p2.m());
        }
        seq.push(p0);
        seq.push(mid);
        seq.push(p2);
        Self::new(Arc::new(seq), 0)
    }

    /// Returns a read-only reference to the backing [`CoordinateSequence`].
    #[inline]
    pub fn coordinate_sequence(&self) -> &CoordinateSequence {
        &self.seq
    }

    /// Returns the shared `Arc<CoordinateSequence>` backing this arc.
    #[inline]
    pub fn shared_coordinate_sequence(&self) -> &Arc<CoordinateSequence> {
        &self.seq
    }

    /// Returns the starting index of this arc inside its backing [`CoordinateSequence`].
    #[inline]
    pub const fn coordinate_position(&self) -> usize {
        self.pos
    }

    /// Returns the start point `p0` as a 2D [`CoordinateXY`].
    #[inline]
    pub fn p0(&self) -> CoordinateXY {
        self.seq.get_xy(self.pos)
    }

    /// Returns the control/midpoint `p1` as a 2D [`CoordinateXY`].
    #[inline]
    pub fn p1(&self) -> CoordinateXY {
        self.seq.get_xy(self.pos + 1)
    }

    /// Returns the end point `p2` as a 2D [`CoordinateXY`].
    #[inline]
    pub fn p2(&self) -> CoordinateXY {
        self.seq.get_xy(self.pos + 2)
    }

    /// Returns `p0` converted to coordinate type `C`.
    #[inline]
    pub fn p0_as<C: Coord>(&self) -> C {
        self.seq.get::<C>(self.pos)
    }

    /// Returns `p1` converted to coordinate type `C`.
    #[inline]
    pub fn p1_as<C: Coord>(&self) -> C {
        self.seq.get::<C>(self.pos + 1)
    }

    /// Returns `p2` converted to coordinate type `C`.
    #[inline]
    pub fn p2_as<C: Coord>(&self) -> C {
        self.seq.get::<C>(self.pos + 2)
    }

    /// Returns the three 2D control points `[p0, p1, p2]`.
    #[inline]
    pub fn points(&self) -> [CoordinateXY; 3] {
        [self.p0(), self.p1(), self.p2()]
    }

    /// Returns an iterator over the 3 control points `p0`, `p1`, `p2` as [`CoordinateXY`].
    #[inline]
    pub fn iter(&self) -> std::array::IntoIter<CoordinateXY, 3> {
        self.points().into_iter()
    }

    /// Returns the orientation of the arc (`Orientation::CLOCKWISE`,
    /// `Orientation::COUNTERCLOCKWISE`, or `Orientation::COLLINEAR`).
    #[inline]
    pub fn orientation(&self) -> i32 {
        *self
            .orientation
            .get_or_init(|| Orientation::index(&self.p0(), &self.p1(), &self.p2()))
    }

    /// Returns `true` if this arc is oriented counter-clockwise.
    #[inline]
    pub fn is_ccw(&self) -> bool {
        self.orientation() == Orientation::COUNTERCLOCKWISE
    }

    /// Returns `true` if this arc forms a complete circle (`p0 == p2` in 2D).
    #[inline]
    pub fn is_circle(&self) -> bool {
        self.p0() == self.p2()
    }

    /// Returns the center point of the circle associated with this arc.
    #[inline]
    pub fn center(&self) -> CoordinateXY {
        *self.center.get_or_init(|| {
            if self.is_ccw() {
                CircularArcs::get_center(&self.p0(), &self.p1(), &self.p2())
            } else {
                CircularArcs::get_center(&self.p2(), &self.p1(), &self.p0())
            }
        })
    }

    /// Returns the radius of the circle associated with this arc (non-finite if linear).
    #[inline]
    pub fn radius(&self) -> f64 {
        *self.radius.get_or_init(|| {
            let center = self.center();
            if self.is_ccw() {
                center.distance(&self.p0())
            } else {
                center.distance(&self.p2())
            }
        })
    }

    /// Returns `true` if this arc forms a straight line (`!radius.is_finite()`).
    #[inline]
    pub fn is_linear(&self) -> bool {
        !self.radius().is_finite()
    }

    /// Returns the sagitta (distance from arc midpoint to chord `p0-p2`).
    pub fn sagitta(&self) -> f64 {
        let p0 = self.p0();
        let p2 = self.p2();
        let midpoint =
            CircularArcs::get_midpoint(&p0, &p2, &self.center(), self.radius(), self.is_ccw());
        Distance::point_to_segment(&midpoint, &p0, &p2)
    }

    /// Returns the polar angle of `p0` relative to `center` in `[-Pi, Pi]`.
    #[inline]
    pub fn theta0(&self) -> f64 {
        CircularArcs::get_angle(&self.p0(), &self.center())
    }

    /// Returns the polar angle of `p1` relative to `center` in `[-Pi, Pi]`.
    #[inline]
    pub fn theta1(&self) -> f64 {
        CircularArcs::get_angle(&self.p1(), &self.center())
    }

    /// Returns the polar angle of `p2` relative to `center` in `[-Pi, Pi]`.
    #[inline]
    pub fn theta2(&self) -> f64 {
        CircularArcs::get_angle(&self.p2(), &self.center())
    }

    /// Returns the inner angle (in radians, `[0, 2*Pi]`) of the sector associated with this arc.
    pub fn angle(&self) -> f64 {
        if self.is_circle() {
            return 2.0 * MATH_PI;
        }

        let mut t0 = self.theta0();
        let mut t2 = self.theta2();

        if self.orientation() == Orientation::COUNTERCLOCKWISE {
            std::mem::swap(&mut t0, &mut t2);
        }

        if t0 < t2 {
            t0 += 2.0 * MATH_PI;
        }

        t0 - t2
    }

    /// Returns the area enclosed by the arc `p0-p1-p2` and the chord `p2-p0`.
    pub fn area(&self) -> f64 {
        if self.is_linear() {
            return 0.0;
        }

        let r = self.radius();
        let theta = self.angle();
        r * r / 2.0 * (theta - theta.sin())
    }

    /// Returns the arc length (or chord length if linear).
    pub fn length(&self) -> f64 {
        if self.is_linear() {
            return self.p0().distance(&self.p2());
        }

        self.angle() * self.radius()
    }

    /// Returns the exact bounding [`Envelope`] of this arc (including cardinal extrema).
    pub fn envelope(&self) -> Envelope {
        let mut env = Envelope::NULL;
        CircularArcs::expand_envelope(&mut env, &self.p0(), &self.p1(), &self.p2());
        env
    }

    /// Computes a direction point suitable for ordering arcs with the same origin point.
    pub fn direction_point(&self) -> CoordinateXY {
        if self.is_linear() {
            return self.p2();
        }

        CircularArcs::get_direction_point(
            &self.center(),
            self.radius(),
            self.theta0(),
            self.is_ccw(),
        )
    }

    /// Computes a direction point at the end of the arc pointing backwards along the arc.
    pub fn reverse_direction_point(&self) -> CoordinateXY {
        if self.is_linear() {
            return self.p0();
        }

        CircularArcs::get_direction_point(
            &self.center(),
            self.radius(),
            self.theta2(),
            !self.is_ccw(),
        )
    }

    /// Checks whether polar angle `theta` lies on this arc.
    pub fn contains_angle(&self, theta: f64) -> bool {
        CircularArcs::contains_angle(self.theta0(), self.theta2(), self.is_ccw(), theta)
    }

    /// Checks whether point `q` (assumed to lie on the supporting circle) lies on this arc.
    pub fn contains_point_on_circle(&self, q: &impl Coord) -> bool {
        let center = self.center();
        let theta = (q.y() - center.y).atan2(q.x() - center.x);
        self.contains_angle(theta)
    }

    /// Checks whether point `q` lies on this arc (testing both circle membership and angle).
    pub fn contains_point(&self, q: &impl Coord) -> bool {
        let q_xy = q.to_xy();
        let p0 = self.p0();
        let p1 = self.p1();
        let p2 = self.p2();
        if q_xy == p0 || q_xy == p1 || q_xy == p2 {
            return true;
        }

        if TrianglePredicate::is_in_circle_robust(&p0, &p1, &p2, &q_xy) != Location::Boundary {
            return false;
        }

        self.contains_point_on_circle(&q_xy)
    }

    /// Returns the closest point on this arc to point `q`.
    pub fn closest_point(&self, q: &impl Coord) -> CoordinateXY {
        CircularArcs::closest_point_arc_point(
            &self.center(),
            self.radius(),
            &self.p0(),
            &self.p2(),
            self.is_ccw(),
            q,
        )
    }

    /// Returns `[pt_on_arc, pt_on_segment]` for the closest pair between this arc and segment `q0-q1`.
    pub fn closest_points_segment(&self, q0: &impl Coord, q1: &impl Coord) -> [CoordinateXY; 2] {
        CircularArcs::closest_points_arc_segment(
            &self.center(),
            self.radius(),
            &self.p0(),
            &self.p2(),
            self.is_ccw(),
            q0,
            q1,
        )
    }

    /// Returns `[pt_on_self, pt_on_other]` for the closest pair between this arc and `other`.
    pub fn closest_points_arc(&self, other: &CircularArc) -> [CoordinateXY; 2] {
        CircularArcs::closest_points_arc_arc(
            &self.center(),
            self.radius(),
            &self.p0(),
            &self.p2(),
            self.is_ccw(),
            &other.center(),
            other.radius(),
            &other.p0(),
            &other.p2(),
            other.is_ccw(),
        )
    }

    /// Returns the distance from this arc to point `q`.
    pub fn distance_point(&self, q: &impl Coord) -> f64 {
        CircularArcs::distance_arc_point(
            &self.center(),
            self.radius(),
            &self.p0(),
            &self.p2(),
            self.is_ccw(),
            q,
        )
    }

    /// Returns the distance from this arc to line segment `q0-q1`.
    pub fn distance_segment(&self, q0: &impl Coord, q1: &impl Coord) -> f64 {
        CircularArcs::distance_arc_segment(
            &self.center(),
            self.radius(),
            &self.p0(),
            &self.p2(),
            self.is_ccw(),
            q0,
            q1,
        )
    }

    /// Returns the distance from this arc to `other`.
    pub fn distance_arc(&self, other: &CircularArc) -> f64 {
        CircularArcs::distance_arc_arc(
            &self.center(),
            self.radius(),
            &self.p0(),
            &self.p2(),
            self.is_ccw(),
            &other.center(),
            other.radius(),
            &other.p0(),
            &other.p2(),
            other.is_ccw(),
        )
    }

    /// Appends linearized points representing this arc to `seq` (matching GEOS
    /// `CircularArc::addLinearizedPoints`). The origin point `p0` of the arc is NOT added.
    pub fn add_linearized_points(&self, seq: &mut CoordinateSequence, params: &CurveToLineParams) {
        if self.is_linear() {
            seq.append_range(&self.seq, self.pos + 1, self.pos + 2);
            return;
        }

        let radius = self.radius();
        let step_degrees = params.step_size_degrees_for_radius(radius);

        let angle = self.angle();
        let is_ccw = self.is_ccw();
        let step_rad = step_degrees * MATH_PI / 180.0;
        let raw_segments = (angle / step_rad).ceil();
        let n_segments = if raw_segments.is_finite() && raw_segments >= 2.0 {
            raw_segments as usize
        } else {
            2
        };

        let adj_step_rad = angle / (n_segments as f64);

        let center = self.center();

        // Process the arc in CCW order regardless of original orientation so the
        // linearized vertex locations are identical (just reversed) for reversed arcs.
        let start_angle = if is_ccw { self.theta0() } else { self.theta2() };

        let has_z = self.seq.has_z();
        let has_m = self.seq.has_m();

        for i in 1..n_segments {
            let j = if is_ccw { i } else { n_segments - i };
            let theta = start_angle + (j as f64) * adj_step_rad;

            let xy = CircularArcs::create_point(&center, radius, theta);
            let mut pt = CoordinateXYZM::new_xy(xy.x, xy.y);

            if has_z || has_m {
                let (z, m) =
                    CircularArcs::interpolate_zm(&self.seq, self.pos, &center, is_ccw, &xy);
                pt.z = z;
                pt.m = m;
            }

            seq.push(pt);
        }

        seq.append_range(&self.seq, self.pos + 2, self.pos + 2);
    }

    /// Returns a new `CircularArc` with reversed orientation (`p2, p1, p0`),
    /// preserving any already-cached center, radius, and negated orientation.
    pub fn reverse(&self) -> Self {
        let mut seq = CoordinateSequence::with_zm_capacity(3, self.seq.has_z(), self.seq.has_m());
        match self.seq.coordinate_type() {
            CoordinateType::XY => {
                seq.push(self.seq.get_xy(self.pos + 2));
                seq.push(self.seq.get_xy(self.pos + 1));
                seq.push(self.seq.get_xy(self.pos));
            }
            CoordinateType::XYZ => {
                seq.push(self.seq.get_xyz(self.pos + 2));
                seq.push(self.seq.get_xyz(self.pos + 1));
                seq.push(self.seq.get_xyz(self.pos));
            }
            CoordinateType::XYM => {
                seq.push(self.seq.get_xym(self.pos + 2));
                seq.push(self.seq.get_xym(self.pos + 1));
                seq.push(self.seq.get_xym(self.pos));
            }
            CoordinateType::XYZM => {
                seq.push(self.seq.get_xyzm(self.pos + 2));
                seq.push(self.seq.get_xyzm(self.pos + 1));
                seq.push(self.seq.get_xyzm(self.pos));
            }
        }

        let center = OnceLock::new();
        if let Some(&c) = self.center.get() {
            let _ = center.set(c);
        }
        let radius = OnceLock::new();
        if let Some(&r) = self.radius.get() {
            let _ = radius.set(r);
        }
        let orientation = OnceLock::new();
        if let Some(&o) = self.orientation.get() {
            let rev_o = if o == Orientation::COUNTERCLOCKWISE {
                Orientation::CLOCKWISE
            } else if o == Orientation::CLOCKWISE {
                Orientation::COUNTERCLOCKWISE
            } else {
                Orientation::COLLINEAR
            };
            let _ = orientation.set(rev_o);
        }

        Self {
            seq: Arc::new(seq),
            pos: 0,
            center,
            radius,
            orientation,
        }
    }

    /// Tests geometric equality with `other` within tolerance `tol`, matching
    /// GEOS `CircularArc::equals(other, tol)`.
    pub fn equals(&self, other: &CircularArc, tol: f64) -> bool {
        if self.seq.has_z() != other.seq.has_z() {
            return false;
        }
        if self.seq.has_m() != other.seq.has_m() {
            return false;
        }
        if self.center().distance(&other.center()) > tol {
            return false;
        }
        if (self.radius() - other.radius()).abs() > tol {
            return false;
        }
        if self.orientation() != other.orientation() {
            return false;
        }

        let a = self.seq.get_xyzm(self.pos);
        let b = other.seq.get_xyzm(other.pos);

        if a.distance(&b) > tol {
            return false;
        }
        let dz = (a.z - b.z).abs();
        if (!a.z.is_nan() || !b.z.is_nan()) && (dz.is_nan() || dz > tol) {
            return false;
        }
        let dm = (a.m - b.m).abs();
        (a.m.is_nan() && b.m.is_nan()) || (!dm.is_nan() && dm <= tol)
    }
}

impl fmt::Display for CircularArc {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("CIRCULARSTRING ")?;
        if self.seq.has_z() {
            f.write_str("Z")?;
        }
        if self.seq.has_m() {
            f.write_str("M")?;
        }
        if self.seq.has_z() || self.seq.has_m() {
            f.write_str(" ")?;
        }
        f.write_str("(")?;
        for idx in 0..3 {
            if idx > 0 {
                f.write_str(", ")?;
            }
            let pos = self.pos + idx;
            match self.seq.coordinate_type() {
                CoordinateType::XY => write!(f, "{}", self.seq.get_xy(pos))?,
                CoordinateType::XYZ => write!(f, "{}", self.seq.get_xyz(pos))?,
                CoordinateType::XYM => write!(f, "{}", self.seq.get_xym(pos))?,
                CoordinateType::XYZM => write!(f, "{}", self.seq.get_xyzm(pos))?,
            }
        }
        f.write_str(")")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::Coordinate;

    #[test]
    fn circular_arc_geometry_properties_and_envelope() {
        // Upper unit semicircle CCW: (1, 0) -> (0, 1) -> (-1, 0)
        let arc = CircularArc::from_coords(
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(0.0, 1.0),
            CoordinateXY::new(-1.0, 0.0),
        );

        assert!(arc.is_ccw());
        assert!(!arc.is_circle());
        assert!(!arc.is_linear());
        assert_eq!(arc.orientation(), Orientation::COUNTERCLOCKWISE);

        let c = arc.center();
        assert!(c.x.abs() < 1e-12);
        assert!(c.y.abs() < 1e-12);
        assert!((arc.radius() - 1.0).abs() < 1e-12);
        assert!((arc.angle() - MATH_PI).abs() < 1e-12);
        assert!((arc.length() - MATH_PI).abs() < 1e-12);
        assert!((arc.area() - MATH_PI / 2.0).abs() < 1e-12);
        assert!((arc.sagitta() - 1.0).abs() < 1e-12);

        let env = arc.envelope();
        assert!((env.min_x() - (-1.0)).abs() < 1e-12);
        assert!((env.max_x() - 1.0).abs() < 1e-12);
        assert!(env.min_y().abs() < 1e-12);
        assert!((env.max_y() - 1.0).abs() < 1e-12);

        // Point containment & distance
        let top_right = CoordinateXY::new(
            std::f64::consts::FRAC_1_SQRT_2,
            std::f64::consts::FRAC_1_SQRT_2,
        );
        assert!(arc.contains_point(&top_right));
        assert!(!arc.contains_point(&CoordinateXY::new(0.0, -1.0)));
        assert!((arc.distance_point(&CoordinateXY::new(0.0, 2.0)) - 1.0).abs() < 1e-12);

        // Reverse preserves center and radius, flips orientation
        let rev = arc.reverse();
        assert!(!rev.is_ccw());
        assert_eq!(rev.orientation(), Orientation::CLOCKWISE);
        assert!((rev.radius() - 1.0).abs() < 1e-12);
        assert!((rev.length() - MATH_PI).abs() < 1e-12);
        assert!((rev.area() - MATH_PI / 2.0).abs() < 1e-12);
        assert_eq!(rev.p0(), CoordinateXY::new(-1.0, 0.0));
        assert_eq!(rev.p2(), CoordinateXY::new(1.0, 0.0));
    }

    #[test]
    fn circular_arc_full_circle_and_collinear_linear_arc() {
        // Complete circle centered at (1, 0), radius 1: (0,0) -> (2,0) -> (0,0)
        let circle = CircularArc::from_coords(
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(2.0, 0.0),
            CoordinateXY::new(0.0, 0.0),
        );
        assert!(circle.is_circle());
        assert!(!circle.is_linear());
        assert_eq!(circle.center(), CoordinateXY::new(1.0, 0.0));
        assert!((circle.radius() - 1.0).abs() < 1e-12);
        assert!((circle.angle() - 2.0 * MATH_PI).abs() < 1e-12);
        assert!((circle.length() - 2.0 * MATH_PI).abs() < 1e-12);
        assert!((circle.area() - MATH_PI).abs() < 1e-12);
        assert_eq!(circle.envelope(), Envelope::from_xy(0.0, 2.0, -1.0, 1.0));

        // Collinear arc is linear
        let lin = CircularArc::from_coords(
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(3.0, 4.0),
            CoordinateXY::new(6.0, 8.0),
        );
        assert!(lin.is_linear());
        assert_eq!(lin.orientation(), Orientation::COLLINEAR);
        assert!((lin.length() - 10.0).abs() < 1e-12);
        assert_eq!(lin.area(), 0.0);
        assert_eq!(lin.direction_point(), CoordinateXY::new(6.0, 8.0));
        assert_eq!(lin.reverse_direction_point(), CoordinateXY::new(0.0, 0.0));
    }

    #[test]
    fn circular_arc_linearization_symmetry_and_zm_interpolation() {
        let p0 = CoordinateXYZM::new(1.0, 0.0, 0.0, 10.0);
        let p1 = CoordinateXYZM::new(0.0, 1.0, 5.0, 20.0);
        let p2 = CoordinateXYZM::new(-1.0, 0.0, 10.0, 30.0);
        let arc = CircularArc::from_coords(p0, p1, p2);
        let rev = arc.reverse();

        let params = CurveToLineParams::from_step_size_degrees(45.0).unwrap();

        let mut seq_fwd = CoordinateSequence::with_zm(0, true, true);
        seq_fwd.push(p0);
        arc.add_linearized_points(&mut seq_fwd, &params);

        let mut seq_rev = CoordinateSequence::with_zm(0, true, true);
        seq_rev.push(p2);
        rev.add_linearized_points(&mut seq_rev, &params);

        // 180 deg / 45 deg = 4 segments => 5 points
        assert_eq!(seq_fwd.len(), 5);
        assert_eq!(seq_rev.len(), 5);

        // Forward and reversed linearized coordinates must match in reverse order
        for i in 0..5 {
            let a = seq_fwd.get_xyzm(i);
            let b = seq_rev.get_xyzm(4 - i);
            assert!(a.distance(&b) < 1e-12);
            assert!((a.z - b.z).abs() < 1e-12);
            assert!((a.m - b.m).abs() < 1e-12);
        }

        // Check midpoint Z and M
        assert!((seq_fwd.get_z(2) - 5.0).abs() < 1e-12);
        assert!((seq_fwd.get_m(2) - 20.0).abs() < 1e-12);
    }

    #[test]
    fn circular_arc_from_endpoints_and_equals() {
        let a = CircularArc::from_endpoints_and_circle(
            Coordinate::new_xyz(1.0, 0.0, 2.0),
            Coordinate::new_xyz(0.0, 1.0, 6.0),
            CoordinateXY::new(0.0, 0.0),
            1.0,
            Orientation::COUNTERCLOCKWISE,
        );
        assert!((a.p1_as::<Coordinate>().z - 4.0).abs() < 1e-12);
        assert!(a.equals(&a, 1e-12));

        let b = CircularArc::from_coords(
            Coordinate::new_xyz(1.0, 0.0, 2.0),
            Coordinate::new_xyz(
                std::f64::consts::FRAC_1_SQRT_2,
                std::f64::consts::FRAC_1_SQRT_2,
                4.0,
            ),
            Coordinate::new_xyz(0.0, 1.0, 6.0),
        );
        assert!(a.equals(&b, 1e-12));
        assert!(!a.equals(&a.reverse(), 1e-12));
    }

    #[test]
    fn circular_arc_display_max_deviation_and_distances() {
        let arc = CircularArc::from_coords(
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(0.0, 1.0),
            CoordinateXY::new(-1.0, 0.0),
        );
        assert!(arc.to_string().starts_with("CIRCULARSTRING ("));

        // Max deviation linearization: chord deviation must be <= max_dev
        let max_dev = 0.01;
        let params = CurveToLineParams::from_max_deviation(max_dev).unwrap();
        let mut seq = CoordinateSequence::xy(0);
        seq.push(arc.p0());
        arc.add_linearized_points(&mut seq, &params);
        assert!(seq.len() >= 4);
        for i in 1..seq.len() {
            let a = seq.get_xy(i - 1);
            let b = seq.get_xy(i);
            let mid = CoordinateXY::new(0.5 * (a.x + b.x), 0.5 * (a.y + b.y));
            // For unit circle centered at origin, sagitta = 1 - |mid|
            let dev = 1.0 - mid.distance(&CoordinateXY::new(0.0, 0.0));
            assert!(dev <= max_dev + 1e-12, "deviation {dev} exceeded {max_dev}");
        }

        // Linear/collinear arc linearization appends p1 and p2
        let lin = CircularArc::from_coords(
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(2.0, 0.0),
        );
        let mut lin_seq = CoordinateSequence::xy(0);
        lin_seq.push(lin.p0());
        lin.add_linearized_points(&mut lin_seq, &params);
        assert_eq!(lin_seq.len(), 3);

        // Segment and arc-to-arc distances
        let seg_dist =
            arc.distance_segment(&CoordinateXY::new(-2.0, 3.0), &CoordinateXY::new(2.0, 3.0));
        assert!((seg_dist - 2.0).abs() < 1e-12);

        let other = CircularArc::from_coords(
            CoordinateXY::new(5.0, 0.0),
            CoordinateXY::new(4.0, 1.0),
            CoordinateXY::new(3.0, 0.0),
        );
        assert!((arc.distance_arc(&other) - 2.0).abs() < 1e-12);
    }
}
