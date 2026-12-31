//! Circular arc and line-segment intersector (`geos::algorithm::CircularArcIntersector`)
//! matching GEOS 3.15.1 (`include/geos/algorithm/CircularArcIntersector.h` and
//! `src/algorithm/CircularArcIntersector.cpp`).

use std::sync::Arc;

use crate::core::{
    Angle, CircularArcs, Coord, CoordinateSequence, CoordinateXY, CoordinateXYZM, Envelope,
    Interpolate, Orientation, PrecisionModel,
};
use crate::geom::CircularArc;

use crate::algorithm::line_intersector::LineIntersector;

/// Classification of the intersection computed by [`CircularArcIntersector`]
/// (`CircularArcIntersector::intersection_type`).
#[allow(clippy::enum_variant_names)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(u8)]
pub enum CircularArcIntersectionType {
    /// No intersection (`NO_INTERSECTION = 0`).
    #[default]
    NoIntersection = 0,
    /// Intersects in a single point (`ONE_POINT_INTERSECTION = 1`).
    OnePointIntersection = 1,
    /// Intersects in two points (`TWO_POINT_INTERSECTION = 2`).
    TwoPointIntersection = 2,
    /// Two circular arcs share one or more cocircular sub-arcs (`COCIRCULAR_INTERSECTION = 3`).
    CocircularIntersection = 3,
}

/// Computes exact intersections between circular arcs and line segments (and pairs of each),
/// including cocircular arc overlaps and Z/M ordinate interpolation.
///
/// Mirrors `geos::algorithm::CircularArcIntersector`.
#[derive(Debug, Clone)]
pub struct CircularArcIntersector {
    int_pt: [CoordinateXYZM; 2],
    int_arc: [Option<CircularArc>; 2],
    precision_model: Option<PrecisionModel>,
    result: CircularArcIntersectionType,
    n_pt: u8,
    n_arc: u8,
}

impl Default for CircularArcIntersector {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl CircularArcIntersector {
    /// Creates a new `CircularArcIntersector` without a rounding precision model.
    #[inline]
    pub const fn new() -> Self {
        Self {
            int_pt: [CoordinateXYZM::NULL, CoordinateXYZM::NULL],
            int_arc: [None, None],
            precision_model: None,
            result: CircularArcIntersectionType::NoIntersection,
            n_pt: 0,
            n_arc: 0,
        }
    }

    /// Creates a new `CircularArcIntersector` that rounds computed intersection points/arcs
    /// using `precision_model`.
    #[inline]
    pub const fn with_precision_model(precision_model: PrecisionModel) -> Self {
        Self {
            int_pt: [CoordinateXYZM::NULL, CoordinateXYZM::NULL],
            int_arc: [None, None],
            precision_model: Some(precision_model),
            result: CircularArcIntersectionType::NoIntersection,
            n_pt: 0,
            n_arc: 0,
        }
    }

    /// Returns the intersection result classification (`getResult`).
    #[inline]
    pub const fn result(&self) -> CircularArcIntersectionType {
        self.result
    }

    /// Returns the `i`-th computed intersection point (`0` or `1`, `getPoint`).
    #[inline]
    pub const fn point(&self, i: u8) -> &CoordinateXYZM {
        &self.int_pt[i as usize]
    }

    /// Returns the slice of computed intersection points.
    #[inline]
    pub fn points(&self) -> &[CoordinateXYZM] {
        &self.int_pt[..self.n_pt as usize]
    }

    /// Returns the `i`-th computed cocircular intersection arc (`0` or `1`, `getArc`).
    ///
    /// # Panics
    /// Panics if `i >= self.num_arcs()`.
    #[inline]
    pub fn arc(&self, i: u8) -> &CircularArc {
        self.int_arc[i as usize]
            .as_ref()
            .expect("intersection arc index out of bounds")
    }

    /// Checked variant of [`Self::arc`].
    #[inline]
    pub fn try_arc(&self, i: u8) -> Option<&CircularArc> {
        self.int_arc.get(i as usize).and_then(Option::as_ref)
    }

    /// Returns the number of intersection points found (`getNumPoints`).
    #[inline]
    pub const fn num_points(&self) -> u8 {
        self.n_pt
    }

    /// Returns the number of cocircular intersection arcs found (`getNumArcs`).
    #[inline]
    pub const fn num_arcs(&self) -> u8 {
        self.n_arc
    }

    /// Checks whether `p` has already been recorded as an intersection point (`hasIntersection`).
    pub fn has_intersection(&self, p: &impl Coord) -> bool {
        match self.n_pt {
            2 => self.int_pt[1].equals_2d(p) || self.int_pt[0].equals_2d(p),
            1 => self.int_pt[0].equals_2d(p),
            0 => false,
            _ => unreachable!("n_pt cannot exceed 2"),
        }
    }

    /// Determines whether and where a circular arc intersects line segment `seq[seg_pos0..seg_pos1]`.
    pub fn intersects_arc_segment(
        &mut self,
        arc: &CircularArc,
        seq: &CoordinateSequence,
        seg_pos0: usize,
        seg_pos1: usize,
        use_seg_endpoints: bool,
    ) {
        if arc.is_linear() {
            let arc_pos0 = arc.coordinate_position();
            self.intersects_segments(
                arc.coordinate_sequence(),
                arc_pos0,
                arc_pos0 + 2,
                seq,
                seg_pos0,
                seg_pos1,
            );
            return;
        }

        self.reset();

        let c = arc.center();
        let r = arc.radius();
        let bp0 = seq.get_xy(seg_pos0);
        let bp1 = seq.get_xy(seg_pos1);

        let (mut isects, n_points_intersecting_line) =
            CircularArcs::circle_intersects_line(&c, r, &bp0, &bp1);

        if n_points_intersecting_line == 0 {
            self.result = CircularArcIntersectionType::NoIntersection;
            return;
        }

        // Check if an endpoint or control point of the arc is exactly on the line.
        // If found, replace the computed intersection point with the exact control point.
        let ap0 = arc.p0();
        let ap1 = arc.p1();
        let ap2 = arc.p2();

        if Orientation::index(&bp0, &bp1, &ap0) == Orientation::COLLINEAR {
            *closest_point(&mut isects, n_points_intersecting_line, &ap0) = ap0;
        }
        if Orientation::index(&bp0, &bp1, &ap1) == Orientation::COLLINEAR {
            *closest_point(&mut isects, n_points_intersecting_line, &ap1) = ap1;
        }
        if Orientation::index(&bp0, &bp1, &ap2) == Orientation::COLLINEAR {
            *closest_point(&mut isects, n_points_intersecting_line, &ap2) = ap2;
        }

        let seg_env = Envelope::from_coords(&bp0, &bp1);

        if n_points_intersecting_line > 0
            && seg_env.contains_coord(&isects[0])
            && arc.contains_point_on_circle(&isects[0])
        {
            self.add_arc_segment_intersection_point(
                isects[0],
                arc,
                seq,
                seg_pos0,
                seg_pos1,
                use_seg_endpoints,
            );
        }

        if n_points_intersecting_line > 1
            && seg_env.contains_coord(&isects[1])
            && arc.contains_point_on_circle(&isects[1])
        {
            self.add_arc_segment_intersection_point(
                isects[1],
                arc,
                seq,
                seg_pos0,
                seg_pos1,
                use_seg_endpoints,
            );
        }

        self.result = match self.n_pt {
            2 => CircularArcIntersectionType::TwoPointIntersection,
            1 => CircularArcIntersectionType::OnePointIntersection,
            _ => CircularArcIntersectionType::NoIntersection,
        };
    }

    /// Determines whether and where two circular arcs intersect.
    pub fn intersects_arcs(&mut self, arc1: &CircularArc, arc2: &CircularArc) {
        // Handle cases where one or both arcs are degenerate (linear)
        if arc1.is_linear() {
            if arc2.is_linear() {
                let arc1_pos = arc1.coordinate_position();
                let arc2_pos = arc2.coordinate_position();
                self.intersects_segments(
                    arc1.coordinate_sequence(),
                    arc1_pos,
                    arc1_pos + 2,
                    arc2.coordinate_sequence(),
                    arc2_pos,
                    arc2_pos + 2,
                );
                return;
            } else {
                let arc1_pos = arc1.coordinate_position();
                self.intersects_arc_segment(
                    arc2,
                    arc1.coordinate_sequence(),
                    arc1_pos,
                    arc1_pos + 2,
                    true,
                );
                return;
            }
        } else if arc2.is_linear() {
            let arc2_pos = arc2.coordinate_position();
            self.intersects_arc_segment(
                arc1,
                arc2.coordinate_sequence(),
                arc2_pos,
                arc2_pos + 2,
                false,
            );
            return;
        }

        self.reset();

        // Normalize arguments such that the computed intersection points do not depend
        // on the order of the input arcs.
        let swap_args = arc1.center().compare_to(&arc2.center()) > 0;

        let c1 = if swap_args {
            arc2.center()
        } else {
            arc1.center()
        };
        let c2 = if swap_args {
            arc1.center()
        } else {
            arc2.center()
        };

        let r1 = if swap_args {
            arc2.radius()
        } else {
            arc1.radius()
        };
        let r2 = if swap_args {
            arc1.radius()
        } else {
            arc2.radius()
        };

        let d = c1.distance(&c2);
        let common_points = get_common_points(arc1, arc2);

        if common_points.is_empty() {
            if d > r1 + r2 {
                // Circles are disjoint
                self.result = CircularArcIntersectionType::NoIntersection;
                return;
            }
            if d < (r1 - r2).abs() {
                // One circle contained within the other; arcs cannot intersect
                self.result = CircularArcIntersectionType::NoIntersection;
                return;
            }
        }

        if d == 0.0 && r1 == r2 {
            self.compute_cocircular_intersection(arc1, arc2);
        } else {
            // Distance from c1 to the radical line connecting the two intersection points
            // Matches C++ explicit std::fma(r1 - r2, (r1 + r2) / (d + d), d * 0.5)
            let a = (r1 - r2).mul_add((r1 + r2) / (d + d), d * 0.5);

            let dx = c2.x - c1.x;
            let dy = c2.y - c1.y;

            // Point where the line between the two circle centers intersects the radical line
            let p = CoordinateXY::new(c1.x + a * dx / d, c1.y + a * dy / d);

            // Distance from p to the intersection points
            let h = (r1 * r1 - a * a).sqrt();

            let mut isects = [
                CoordinateXY::new(p.x + h * dy / d, p.y - h * dx / d),
                CoordinateXY::new(p.x - h * dy / d, p.y + h * dx / d),
            ];

            for pt in &common_points {
                *closest_point(&mut isects, 2, pt) = *pt;
            }

            if arc1.contains_point_on_circle(&isects[0])
                && arc2.contains_point_on_circle(&isects[0])
            {
                self.add_arc_arc_intersection_point(isects[0], arc1, arc2);
            }

            if isects[1] != isects[0]
                && arc1.contains_point_on_circle(&isects[1])
                && arc2.contains_point_on_circle(&isects[1])
            {
                self.add_arc_arc_intersection_point(isects[1], arc1, arc2);
            }
        }

        if self.n_arc > 0 {
            self.result = CircularArcIntersectionType::CocircularIntersection;
        } else {
            self.result = match self.n_pt {
                2 => CircularArcIntersectionType::TwoPointIntersection,
                1 => CircularArcIntersectionType::OnePointIntersection,
                0 => CircularArcIntersectionType::NoIntersection,
                _ => unreachable!("n_pt cannot exceed 2"),
            };
        }
    }

    /// Determines whether and where two line segments intersect (`intersects(p, p0, p1, q, q0, q1)`).
    pub fn intersects_segments(
        &mut self,
        p: &CoordinateSequence,
        p0: usize,
        p1: usize,
        q: &CoordinateSequence,
        q0: usize,
        q1: usize,
    ) {
        self.reset();

        let mut li = match self.precision_model {
            Some(pm) => LineIntersector::with_precision_model(pm),
            None => LineIntersector::new(),
        };
        li.compute_intersection_seq_indices(p, p0, p1, q, q0, q1);

        if li.get_intersection_num() == 2 {
            self.int_pt[0] = *li.get_intersection(0);
            self.int_pt[1] = *li.get_intersection(1);
            self.n_pt = 2;
            self.result = CircularArcIntersectionType::TwoPointIntersection;
        } else if li.get_intersection_num() == 1 {
            self.int_pt[0] = *li.get_intersection(0);
            self.n_pt = 1;
            self.result = CircularArcIntersectionType::OnePointIntersection;
        } else {
            self.result = CircularArcIntersectionType::NoIntersection;
        }
    }

    // ------------------------------------------------------------------------
    // Internal helpers
    // ------------------------------------------------------------------------

    fn reset(&mut self) {
        self.n_pt = 0;
        self.n_arc = 0;
        self.int_arc[0] = None;
        self.int_arc[1] = None;
    }

    fn compute_cocircular_intersection(&mut self, arc1: &CircularArc, arc2: &CircularArc) {
        let center = arc1.center();
        let radius = arc1.radius();

        let mut ap0 = arc1.theta0();
        let mut ap1 = arc1.theta2();
        let mut bp0 = arc2.theta0();
        let mut bp1 = arc2.theta2();

        // Orientation of the result matches the first input
        let mut result_arc_is_ccw = true;

        // Make both inputs counter-clockwise for the purpose of determining intersections
        if arc1.orientation() != Orientation::COUNTERCLOCKWISE {
            std::mem::swap(&mut ap0, &mut ap1);
            result_arc_is_ccw = false;
        }
        if arc2.orientation() != Orientation::COUNTERCLOCKWISE {
            std::mem::swap(&mut bp0, &mut bp1);
        }
        ap0 = Angle::normalize_positive(ap0);
        ap1 = Angle::normalize_positive(ap1);
        bp0 = Angle::normalize_positive(bp0);
        bp1 = Angle::normalize_positive(bp1);

        let mut check_bp1_in_a = true;
        let mut check_a_contained = true;

        // Check start of B within A
        if Angle::is_within_ccw(bp0, ap0, ap1) {
            check_a_contained = false;
            let start = bp0;
            let end = Angle::next_ccw(start, bp1, ap1);

            if end == bp1 {
                check_bp1_in_a = false;
            }

            if start == end {
                let computed_int_pt = CircularArcs::create_point(&center, radius, start);
                self.add_arc_arc_intersection_point(computed_int_pt, arc1, arc2);
            } else if result_arc_is_ccw {
                self.add_cocircular_intersection(
                    start,
                    end,
                    Orientation::COUNTERCLOCKWISE,
                    arc1,
                    arc2,
                );
            } else {
                self.add_cocircular_intersection(end, start, Orientation::CLOCKWISE, arc1, arc2);
            }
        }

        // Check end of B within A
        if check_bp1_in_a && Angle::is_within_ccw(bp1, ap0, ap1) {
            check_a_contained = false;

            let start = ap0;
            let end = bp1;
            if start == end {
                let computed_int_pt = CircularArcs::create_point(&center, radius, start);
                self.add_arc_arc_intersection_point(computed_int_pt, arc1, arc2);
            } else if result_arc_is_ccw {
                self.add_cocircular_intersection(
                    start,
                    end,
                    Orientation::COUNTERCLOCKWISE,
                    arc1,
                    arc2,
                );
            } else {
                self.add_cocircular_intersection(end, start, Orientation::CLOCKWISE, arc1, arc2);
            }
        }

        // Check A strictly contained within B
        if check_a_contained
            && Angle::is_within_ccw(ap0, bp0, bp1)
            && ap0 != bp0
            && ap0 != bp1
            && Angle::is_within_ccw(ap1, bp0, bp1)
            && ap1 != bp1
            && ap1 != bp0
        {
            if result_arc_is_ccw {
                self.add_cocircular_intersection(
                    ap0,
                    ap1,
                    Orientation::COUNTERCLOCKWISE,
                    arc1,
                    arc2,
                );
            } else {
                self.add_cocircular_intersection(ap1, ap0, Orientation::CLOCKWISE, arc1, arc2);
            }
        }
    }

    fn add_cocircular_intersection(
        &mut self,
        start_angle: f64,
        end_angle: f64,
        orientation: i32,
        arc1: &CircularArc,
        arc2: &CircularArc,
    ) {
        let theta1 = CircularArcs::get_midpoint_angle(
            start_angle,
            end_angle,
            orientation == Orientation::COUNTERCLOCKWISE,
        );
        let center = arc1.center();
        let radius = arc1.radius();

        let construct_z = arc1.coordinate_sequence().has_z() || arc2.coordinate_sequence().has_z();
        let construct_m = arc1.coordinate_sequence().has_m() || arc2.coordinate_sequence().has_m();

        let mut computed_start_pt =
            CircularArcs::create_point(&center, radius, start_angle).to_xyzm();
        let mut computed_mid_pt = CircularArcs::create_point(&center, radius, theta1).to_xyzm();
        let mut computed_end_pt = CircularArcs::create_point(&center, radius, end_angle).to_xyzm();

        // Check if endpoints match either input arc's endpoints using angles
        let a1_t0 = Angle::normalize_positive(arc1.theta0());
        let a1_t2 = Angle::normalize_positive(arc1.theta2());
        let a2_t0 = Angle::normalize_positive(arc2.theta0());
        let a2_t2 = Angle::normalize_positive(arc2.theta2());

        if start_angle == a1_t0 {
            computed_start_pt = arc1.p0().to_xyzm();
            set_from_endpoint(&mut computed_start_pt, arc1, 0);
        } else if start_angle == a1_t2 {
            computed_start_pt = arc1.p2().to_xyzm();
            set_from_endpoint(&mut computed_start_pt, arc1, 2);
        } else if start_angle == a2_t0 {
            computed_start_pt = arc2.p0().to_xyzm();
            set_from_endpoint(&mut computed_start_pt, arc2, 0);
        } else if start_angle == a2_t2 {
            computed_start_pt = arc2.p2().to_xyzm();
            set_from_endpoint(&mut computed_start_pt, arc2, 2);
        }

        if end_angle == a1_t0 {
            computed_end_pt = arc1.p0().to_xyzm();
            set_from_endpoint(&mut computed_end_pt, arc1, 0);
        } else if end_angle == a1_t2 {
            computed_end_pt = arc1.p2().to_xyzm();
            set_from_endpoint(&mut computed_end_pt, arc1, 2);
        } else if end_angle == a2_t0 {
            computed_end_pt = arc2.p0().to_xyzm();
            set_from_endpoint(&mut computed_end_pt, arc2, 0);
        } else if end_angle == a2_t2 {
            computed_end_pt = arc2.p2().to_xyzm();
            set_from_endpoint(&mut computed_end_pt, arc2, 2);
        }

        interpolate_zm_arc_arc(arc1, arc2, &mut computed_start_pt);
        interpolate_zm_arc_arc(arc1, arc2, &mut computed_mid_pt);
        interpolate_zm_arc_arc(arc1, arc2, &mut computed_end_pt);

        if let Some(pm) = &self.precision_model {
            pm.make_precise_coord(&mut computed_start_pt);
            pm.make_precise_coord(&mut computed_mid_pt);
            pm.make_precise_coord(&mut computed_end_pt);
        }

        let mut seq = CoordinateSequence::with_zm_capacity(3, construct_z, construct_m);
        seq.push(computed_start_pt);
        seq.push(computed_mid_pt);
        seq.push(computed_end_pt);

        let idx = self.n_arc as usize;
        self.n_arc += 1;
        self.int_arc[idx] = Some(CircularArc::with_params(
            Arc::new(seq),
            0,
            center,
            radius,
            orientation,
        ));
    }

    fn add_arc_arc_intersection_point(
        &mut self,
        computed_int_pt: CoordinateXY,
        arc1: &CircularArc,
        arc2: &CircularArc,
    ) {
        let idx = self.n_pt as usize;
        self.n_pt += 1;
        let new_int_pt = &mut self.int_pt[idx];
        *new_int_pt = computed_int_pt.to_xyzm();

        if let Some(pm) = &self.precision_model {
            pm.make_precise_coord(new_int_pt);
        }

        if computed_int_pt.equals_2d(&arc1.p0()) {
            let ep = arc1.p0_as::<CoordinateXYZM>();
            new_int_pt.z = Interpolate::z_get(new_int_pt, &ep);
            new_int_pt.m = Interpolate::m_get(new_int_pt, &ep);
        } else if computed_int_pt.equals_2d(&arc1.p2()) {
            let ep = arc1.p2_as::<CoordinateXYZM>();
            new_int_pt.z = Interpolate::z_get(new_int_pt, &ep);
            new_int_pt.m = Interpolate::m_get(new_int_pt, &ep);
        }

        interpolate_zm_arc_arc(arc1, arc2, new_int_pt);
    }

    fn add_arc_segment_intersection_point(
        &mut self,
        computed_int_pt: CoordinateXY,
        arc1: &CircularArc,
        seq: &CoordinateSequence,
        pos0: usize,
        pos1: usize,
        mut use_seg_endpoints: bool,
    ) {
        let idx = self.n_pt as usize;
        self.n_pt += 1;
        let new_int_pt = &mut self.int_pt[idx];
        *new_int_pt = computed_int_pt.to_xyzm();

        if let Some(pm) = &self.precision_model {
            pm.make_precise_coord(new_int_pt);
        }

        for _ in 0..2 {
            if use_seg_endpoints {
                if computed_int_pt.equals_2d(&seq.get_xy(pos0)) {
                    let ep = seq.get_xyzm(pos0);
                    new_int_pt.z = Interpolate::z_get(new_int_pt, &ep);
                    new_int_pt.m = Interpolate::m_get(new_int_pt, &ep);
                }
                if computed_int_pt.equals_2d(&seq.get_xy(pos1)) {
                    let ep = seq.get_xyzm(pos1);
                    new_int_pt.z = Interpolate::z_get(new_int_pt, &ep);
                    new_int_pt.m = Interpolate::m_get(new_int_pt, &ep);
                }
            } else {
                if computed_int_pt.equals_2d(&arc1.p0()) {
                    let ep = arc1.p0_as::<CoordinateXYZM>();
                    new_int_pt.z = Interpolate::z_get(new_int_pt, &ep);
                    new_int_pt.m = Interpolate::m_get(new_int_pt, &ep);
                }
                if computed_int_pt.equals_2d(&arc1.p2()) {
                    let ep = arc1.p2_as::<CoordinateXYZM>();
                    new_int_pt.z = Interpolate::z_get(new_int_pt, &ep);
                    new_int_pt.m = Interpolate::m_get(new_int_pt, &ep);
                }
            }

            use_seg_endpoints = !use_seg_endpoints;
        }

        interpolate_zm_arc_segment(arc1, seq, pos0, pos1, new_int_pt);
    }
}

// ----------------------------------------------------------------------------
// Module-private helpers
// ----------------------------------------------------------------------------

fn closest_point<'a>(
    pts: &'a mut [CoordinateXY; 2],
    n: usize,
    q: &CoordinateXY,
) -> &'a mut CoordinateXY {
    if n < 2 {
        return &mut pts[0];
    }
    let d0 = pts[0].distance(q);
    let d1 = pts[1].distance(q);
    if d0 < d1 {
        &mut pts[0]
    } else {
        &mut pts[1]
    }
}

fn get_common_points(arc1: &CircularArc, arc2: &CircularArc) -> Vec<CoordinateXY> {
    let mut ret = Vec::with_capacity(3);
    let ap0 = arc1.p0();
    let ap1 = arc1.p1();
    let ap2 = arc1.p2();
    let bp0 = arc2.p0();
    let bp1 = arc2.p1();
    let bp2 = arc2.p2();

    if ap0 == bp0 || ap0 == bp1 || ap0 == bp2 {
        ret.push(ap0);
    }
    if ap1 == bp0 || ap1 == bp1 || ap1 == bp2 {
        ret.push(ap1);
    }
    if ap2 == bp0 || ap2 == bp1 || ap2 == bp2 {
        ret.push(ap2);
    }
    ret
}

fn set_from_endpoint(pt: &mut CoordinateXYZM, arc: &CircularArc, index: usize) {
    let ep = arc
        .coordinate_sequence()
        .get_xyzm(arc.coordinate_position() + index);
    pt.x = ep.x;
    pt.y = ep.y;
    pt.z = Interpolate::z_get(pt, &ep);
    pt.m = Interpolate::m_get(pt, &ep);
}

fn interpolate_segment_zm(
    seq: &CoordinateSequence,
    ind0: usize,
    ind1: usize,
    pt: &CoordinateXYZM,
) -> (f64, f64) {
    let p0 = seq.get_xyzm(ind0);
    let p1 = seq.get_xyzm(ind1);
    let z = Interpolate::z_get_or_interpolate(pt, &p0, &p1);
    let m = Interpolate::m_get_or_interpolate(pt, &p0, &p1);
    (z, m)
}

fn interpolate_zm_arc_arc(arc0: &CircularArc, arc1: &CircularArc, pt: &mut CoordinateXYZM) {
    if !pt.z.is_nan() && !pt.m.is_nan() {
        return;
    }

    let (z0, m0) = CircularArcs::interpolate_zm(
        arc0.coordinate_sequence(),
        arc0.coordinate_position(),
        &arc0.center(),
        arc0.is_ccw(),
        pt,
    );
    let (z1, m1) = CircularArcs::interpolate_zm(
        arc1.coordinate_sequence(),
        arc1.coordinate_position(),
        &arc1.center(),
        arc1.is_ccw(),
        pt,
    );

    if pt.z.is_nan() {
        pt.z = Interpolate::get_or_average(z0, z1);
    }
    if pt.m.is_nan() {
        pt.m = Interpolate::get_or_average(m0, m1);
    }
}

fn interpolate_zm_arc_segment(
    arc0: &CircularArc,
    seq: &CoordinateSequence,
    ind0: usize,
    ind1: usize,
    pt: &mut CoordinateXYZM,
) {
    if !pt.z.is_nan() && !pt.m.is_nan() {
        return;
    }

    let (z0, m0) = CircularArcs::interpolate_zm(
        arc0.coordinate_sequence(),
        arc0.coordinate_position(),
        &arc0.center(),
        arc0.is_ccw(),
        pt,
    );
    let (z1, m1) = interpolate_segment_zm(seq, ind0, ind1, pt);

    if pt.z.is_nan() {
        pt.z = Interpolate::get_or_average(z0, z1);
    }
    if pt.m.is_nan() {
        pt.m = Interpolate::get_or_average(m0, m1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn arc_segment_intersections_and_zm_priority() {
        // Upper unit semicircle CCW: (1,0) -> (0,1) -> (-1,0) with Z=0..10..20
        let arc = CircularArc::from_coords(
            CoordinateXYZM::new(1.0, 0.0, 0.0, 100.0),
            CoordinateXYZM::new(0.0, 1.0, 10.0, 200.0),
            CoordinateXYZM::new(-1.0, 0.0, 20.0, 300.0),
        );

        let mut cai = CircularArcIntersector::new();

        // Horizontal secant at y = 0.5 -> 2 points at (+/- sqrt(0.75), 0.5)
        let secant = CoordinateSequence::from_xy(&[
            CoordinateXY::new(-2.0, 0.5),
            CoordinateXY::new(2.0, 0.5),
        ]);
        cai.intersects_arc_segment(&arc, &secant, 0, 1, false);
        assert_eq!(
            cai.result(),
            CircularArcIntersectionType::TwoPointIntersection
        );
        assert_eq!(cai.num_points(), 2);
        let expected_x = (0.75_f64).sqrt();
        for p in cai.points() {
            assert!((p.x.abs() - expected_x).abs() < 1e-12);
            assert!((p.y - 0.5).abs() < 1e-12);
            assert!(p.z.is_finite());
            assert!(p.m.is_finite());
        }

        // Tangent line at y = 1.0 touching control point (0, 1)
        let tangent = CoordinateSequence::from_xy(&[
            CoordinateXY::new(-1.0, 1.0),
            CoordinateXY::new(1.0, 1.0),
        ]);
        cai.intersects_arc_segment(&arc, &tangent, 0, 1, false);
        assert_eq!(
            cai.result(),
            CircularArcIntersectionType::OnePointIntersection
        );
        assert_eq!(cai.num_points(), 1);
        assert!(cai.point(0).equals_2d(&CoordinateXY::new(0.0, 1.0)));
        assert!((cai.point(0).z - 10.0).abs() < 1e-12);

        // Endpoint touch with Z priority controlled by use_seg_endpoints
        let seg_ep = CoordinateSequence::from_xyzm(&[
            CoordinateXYZM::new(1.0, 0.0, 99.0, 999.0),
            CoordinateXYZM::new(2.0, 0.0, 99.0, 999.0),
        ]);
        cai.intersects_arc_segment(&arc, &seg_ep, 0, 1, false);
        assert_eq!(
            cai.result(),
            CircularArcIntersectionType::OnePointIntersection
        );
        assert_eq!(cai.point(0).z, 0.0); // arc endpoint wins

        cai.intersects_arc_segment(&arc, &seg_ep, 0, 1, true);
        assert_eq!(
            cai.result(),
            CircularArcIntersectionType::OnePointIntersection
        );
        assert_eq!(cai.point(0).z, 99.0); // segment endpoint wins

        // Disjoint segment
        let disjoint = CoordinateSequence::from_xy(&[
            CoordinateXY::new(-2.0, 2.0),
            CoordinateXY::new(2.0, 2.0),
        ]);
        cai.intersects_arc_segment(&arc, &disjoint, 0, 1, false);
        assert_eq!(cai.result(), CircularArcIntersectionType::NoIntersection);
        assert_eq!(cai.num_points(), 0);
    }

    #[test]
    fn arc_arc_crossing_tangent_and_order_independence() {
        // Circle 1 centered at (0,0) r=1 (upper semicircle), Circle 2 centered at (1,0) r=1 (upper semicircle)
        let arc1 = CircularArc::from_coords(
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(0.0, 1.0),
            CoordinateXY::new(-1.0, 0.0),
        );
        let arc2 = CircularArc::from_coords(
            CoordinateXY::new(2.0, 0.0),
            CoordinateXY::new(1.0, 1.0),
            CoordinateXY::new(0.0, 0.0),
        );

        let mut cai12 = CircularArcIntersector::new();
        cai12.intersects_arcs(&arc1, &arc2);
        assert_eq!(
            cai12.result(),
            CircularArcIntersectionType::OnePointIntersection
        );
        assert_eq!(cai12.num_points(), 1);
        let expected = CoordinateXY::new(0.5, (0.75_f64).sqrt());
        assert!(cai12.point(0).distance(&expected) < 1e-12);

        // Order independence
        let mut cai21 = CircularArcIntersector::new();
        cai21.intersects_arcs(&arc2, &arc1);
        assert_eq!(
            cai21.result(),
            CircularArcIntersectionType::OnePointIntersection
        );
        assert_eq!(cai12.point(0).to_xy(), cai21.point(0).to_xy());

        // Full circles centered at (0,0) and (1,0) intersect at 2 points
        let full1 = CircularArc::from_coords(
            CoordinateXY::new(-1.0, 0.0),
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(-1.0, 0.0),
        );
        let full2 = CircularArc::from_coords(
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(2.0, 0.0),
            CoordinateXY::new(0.0, 0.0),
        );
        cai12.intersects_arcs(&full1, &full2);
        assert_eq!(
            cai12.result(),
            CircularArcIntersectionType::TwoPointIntersection
        );
        assert_eq!(cai12.num_points(), 2);

        // Concentric different radii -> disjoint
        let inner = CircularArc::from_coords(
            CoordinateXY::new(-0.5, 0.0),
            CoordinateXY::new(0.5, 0.0),
            CoordinateXY::new(-0.5, 0.0),
        );
        cai12.intersects_arcs(&full1, &inner);
        assert_eq!(cai12.result(), CircularArcIntersectionType::NoIntersection);
    }

    #[test]
    fn cocircular_overlapping_contained_and_touching_arcs() {
        // Unit circle centered at (0,0)
        let upper = CircularArc::from_coords(
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(0.0, 1.0),
            CoordinateXY::new(-1.0, 0.0),
        );
        let right = CircularArc::from_coords(
            CoordinateXY::new(0.0, -1.0),
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(0.0, 1.0),
        );

        let mut cai = CircularArcIntersector::new();
        // Overlap is first quadrant CCW: (1,0) -> (0,1)
        cai.intersects_arcs(&upper, &right);
        assert_eq!(
            cai.result(),
            CircularArcIntersectionType::CocircularIntersection
        );
        assert_eq!(cai.num_arcs(), 1);
        let ov = cai.arc(0);
        assert_eq!(ov.orientation(), Orientation::COUNTERCLOCKWISE);
        assert!(ov.p0().equals_2d(&CoordinateXY::new(1.0, 0.0)));
        assert!(ov.p2().equals_2d(&CoordinateXY::new(0.0, 1.0)));
        // Midpoint must lie in the first quadrant (+, +)
        assert!(ov.p1().x > 0.0 && ov.p1().y > 0.0);

        // Two arcs touching only at endpoint (-1, 0) and (1, 0) -> 2 point intersections
        let lower = CircularArc::from_coords(
            CoordinateXY::new(-1.0, 0.0),
            CoordinateXY::new(0.0, -1.0),
            CoordinateXY::new(1.0, 0.0),
        );
        cai.intersects_arcs(&upper, &lower);
        assert_eq!(
            cai.result(),
            CircularArcIntersectionType::TwoPointIntersection
        );
        assert_eq!(cai.num_points(), 2);
        assert!(cai.has_intersection(&CoordinateXY::new(1.0, 0.0)));
        assert!(cai
            .points()
            .iter()
            .any(|p| p.distance(&CoordinateXY::new(-1.0, 0.0)) < 1e-12));
        assert!(cai.has_intersection(cai.point(0)));
        assert!(cai.has_intersection(cai.point(1)));

        // Linear (collinear) degenerate arcs delegate to LineIntersector
        let lin1 = CircularArc::from_coords(
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(5.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
        );
        let lin2 = CircularArc::from_coords(
            CoordinateXY::new(5.0, -5.0),
            CoordinateXY::new(5.0, 0.0),
            CoordinateXY::new(5.0, 5.0),
        );
        cai.intersects_arcs(&lin1, &lin2);
        assert_eq!(
            cai.result(),
            CircularArcIntersectionType::OnePointIntersection
        );
        assert_eq!(cai.num_points(), 1);
        assert!(cai.point(0).equals_2d(&CoordinateXY::new(5.0, 0.0)));
    }
}
