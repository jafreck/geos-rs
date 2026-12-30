//! Robust line-segment intersector (`geos::algorithm::LineIntersector`) matching GEOS 3.15.1
//! (`include/geos/algorithm/LineIntersector.h` and `src/algorithm/LineIntersector.cpp`).

use std::fmt;

use crate::core::constants::DOUBLE_NOT_A_NUMBER;
use crate::core::{
    Coord, CoordinateSequence, CoordinateXY, CoordinateXYZM, Distance, Envelope, Interpolate,
    Intersection, Orientation, PrecisionModel,
};

/// Classification of the intersection between two line segments
/// (`LineIntersector::intersection_type`).
#[allow(clippy::enum_variant_names)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(u8)]
pub enum IntersectionType {
    /// Line segments do not intersect (`NO_INTERSECTION = 0`).
    #[default]
    NoIntersection = 0,
    /// Line segments intersect in a single point (`POINT_INTERSECTION = 1`).
    PointIntersection = 1,
    /// Line segments intersect in a collinear segment (`COLLINEAR_INTERSECTION = 2`).
    CollinearIntersection = 2,
}

impl IntersectionType {
    /// Returns the number of intersection points (`0`, `1`, or `2`).
    #[inline]
    pub const fn as_usize(self) -> usize {
        self as usize
    }
}

/// Computes whether two line segments intersect and determines the intersection point(s),
/// with exact 2D robustness (via 106-bit `DD` orientation & intersection) and Z/M interpolation.
///
/// Mirrors `geos::algorithm::LineIntersector` without raw pointers.
#[derive(Debug, Clone)]
pub struct LineIntersector {
    precision_model: Option<PrecisionModel>,
    result: IntersectionType,
    input_lines: [[Option<CoordinateXY>; 2]; 2],
    int_pt: [CoordinateXYZM; 2],
    is_proper: bool,
}

impl Default for LineIntersector {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl LineIntersector {
    /// Indicates that line segments do not intersect (`0`).
    pub const NO_INTERSECTION: usize = 0;
    /// Indicates that line segments intersect in a single point (`1`).
    pub const POINT_INTERSECTION: usize = 1;
    /// Indicates that line segments intersect in a collinear line segment (`2`).
    pub const COLLINEAR_INTERSECTION: usize = 2;

    /// Creates a new `LineIntersector` with no rounding precision model.
    #[inline]
    pub const fn new() -> Self {
        Self {
            precision_model: None,
            result: IntersectionType::NoIntersection,
            input_lines: [[None, None], [None, None]],
            int_pt: [CoordinateXYZM::NULL, CoordinateXYZM::NULL],
            is_proper: false,
        }
    }

    /// Creates a new `LineIntersector` that rounds proper intersections using `precision_model`.
    #[inline]
    pub const fn with_precision_model(precision_model: PrecisionModel) -> Self {
        Self {
            precision_model: Some(precision_model),
            result: IntersectionType::NoIntersection,
            input_lines: [[None, None], [None, None]],
            int_pt: [CoordinateXYZM::NULL, CoordinateXYZM::NULL],
            is_proper: false,
        }
    }

    /// Sets or clears the [`PrecisionModel`] used to round computed proper intersection points.
    #[inline]
    pub fn set_precision_model(&mut self, precision_model: Option<PrecisionModel>) {
        self.precision_model = precision_model;
    }

    /// Returns the configured [`PrecisionModel`], if any.
    #[inline]
    pub const fn precision_model(&self) -> Option<&PrecisionModel> {
        self.precision_model.as_ref()
    }

    /// Computes the "edge distance" of an intersection point `p` along the directed segment
    /// `p0 -> p1` (`LineIntersector::computeEdgeDistance`).
    ///
    /// This metric is monotonic along the segment using the dominant axis (`|dx| > |dy|`)
    /// rather than Euclidean distance.
    pub fn compute_edge_distance(p: &impl Coord, p0: &impl Coord, p1: &impl Coord) -> f64 {
        let dx = (p1.x() - p0.x()).abs();
        let dy = (p1.y() - p0.y()).abs();
        let mut dist;
        if p.equals_2d(p0) {
            dist = 0.0;
        } else if p.equals_2d(p1) {
            dist = if dx > dy { dx } else { dy };
        } else {
            let pdx = (p.x() - p0.x()).abs();
            let pdy = (p.y() - p0.y()).abs();
            dist = if dx > dy { pdx } else { pdy };
            // <FIX> hack to ensure that non-endpoints always have a non-zero distance
            if dist == 0.0 {
                dist = if pdx > pdy { pdx } else { pdy };
            }
        }
        debug_assert!(!(dist == 0.0 && !p.equals_2d(p0)));
        dist
    }

    /// Returns `true` if `a` and `b` are both strictly positive or both strictly negative
    /// (`LineIntersector::isSameSignAndNonZero`).
    #[inline]
    pub fn is_same_sign_and_non_zero(a: f64, b: f64) -> bool {
        if a == 0.0 || b == 0.0 {
            return false;
        }
        (a < 0.0 && b < 0.0) || (a > 0.0 && b > 0.0)
    }

    /// Computes the intersection of line segments `p1-p2` and `q1-q2`.
    pub fn compute_intersection<C1: Coord, C2: Coord>(
        &mut self,
        p1: &C1,
        p2: &C1,
        q1: &C2,
        q2: &C2,
    ) {
        self.input_lines[0][0] = Some(p1.to_xy());
        self.input_lines[0][1] = Some(p2.to_xy());
        self.input_lines[1][0] = Some(q1.to_xy());
        self.input_lines[1][1] = Some(q2.to_xy());
        self.result = self.compute_intersect(p1, p2, q1, q2);
    }

    /// Computes the intersection between segment `(p[p0], p[p0 + 1])` and `(q[q0], q[q0 + 1])`.
    #[inline]
    pub fn compute_intersection_seq(
        &mut self,
        p: &CoordinateSequence,
        p0: usize,
        q: &CoordinateSequence,
        q0: usize,
    ) {
        self.compute_intersection_seq_indices(p, p0, p0 + 1, q, q0, q0 + 1);
    }

    /// Computes the intersection between segment `(p[p0], p[p1])` and `(q[q0], q[q1])`.
    pub fn compute_intersection_seq_indices(
        &mut self,
        p: &CoordinateSequence,
        p0: usize,
        p1: usize,
        q: &CoordinateSequence,
        q0: usize,
        q1: usize,
    ) {
        let p00 = p.get_xyzm(p0);
        let p01 = p.get_xyzm(p1);
        let q00 = q.get_xyzm(q0);
        let q01 = q.get_xyzm(q1);
        self.compute_intersection(&p00, &p01, &q00, &q01);
    }

    /// Returns the intersection classification (`NoIntersection`, `PointIntersection`,
    /// or `CollinearIntersection`).
    #[inline]
    pub const fn result_type(&self) -> IntersectionType {
        self.result
    }

    /// Returns `true` if the two input segments intersect.
    #[inline]
    pub const fn has_intersection(&self) -> bool {
        !matches!(self.result, IntersectionType::NoIntersection)
    }

    /// Returns the number of intersection points found (`0`, `1`, or `2`).
    #[inline]
    pub const fn get_intersection_num(&self) -> usize {
        self.result.as_usize()
    }

    /// Returns the `int_index`-th intersection point (`0` or `1`).
    #[inline]
    pub const fn get_intersection(&self, int_index: usize) -> &CoordinateXYZM {
        &self.int_pt[int_index]
    }

    /// Returns the specified endpoint of input segment `segment_index` (`0` or `1`),
    /// endpoint `pt_index` (`0` or `1`).
    #[inline]
    pub const fn get_endpoint(
        &self,
        segment_index: usize,
        pt_index: usize,
    ) -> Option<CoordinateXY> {
        self.input_lines[segment_index][pt_index]
    }

    /// Returns `true` if the intersection is proper (a single point strictly in the interior
    /// of both input segments).
    #[inline]
    pub const fn is_proper(&self) -> bool {
        self.has_intersection() && self.is_proper
    }

    /// Returns `true` if the intersection is a collinear overlap segment.
    #[inline]
    pub const fn is_collinear(&self) -> bool {
        matches!(self.result, IntersectionType::CollinearIntersection)
    }

    /// Returns `true` if the segments intersect non-properly (at an endpoint or collinearly).
    #[inline]
    pub const fn is_end_point(&self) -> bool {
        self.has_intersection() && !self.is_proper
    }

    /// Tests whether `pt` is 2D-equal to one of the computed intersection points.
    pub fn is_intersection(&self, pt: &impl Coord) -> bool {
        let count = self.get_intersection_num();
        self.int_pt.iter().take(count).any(|ip| ip.equals_2d(pt))
    }

    /// Tests whether any intersection point lies in the interior of either input segment.
    #[inline]
    pub fn is_interior_intersection(&self) -> bool {
        self.is_interior_intersection_for(0) || self.is_interior_intersection_for(1)
    }

    /// Tests whether any intersection point lies in the interior of input segment
    /// `input_line_index` (`0` or `1`).
    pub fn is_interior_intersection_for(&self, input_line_index: usize) -> bool {
        let (Some(e0), Some(e1)) = (
            self.input_lines[input_line_index][0],
            self.input_lines[input_line_index][1],
        ) else {
            return false;
        };
        let count = self.get_intersection_num();
        self.int_pt
            .iter()
            .take(count)
            .any(|ip| !(ip.equals_2d(&e0) || ip.equals_2d(&e1)))
    }

    /// Computes the index (`0` or `1`) of the `int_index`-th intersection point ordered
    /// along input segment `segment_index` (`0` or `1`), matching GEOS
    /// `LineIntersector::getIndexAlongSegment`.
    pub fn get_index_along_segment(&self, segment_index: usize, int_index: usize) -> usize {
        let dist0 = self.get_edge_distance(segment_index, 0);
        let dist1 = self.get_edge_distance(segment_index, 1);
        let order = if dist0 > dist1 { [0, 1] } else { [1, 0] };
        order[int_index]
    }

    /// Returns the `int_index`-th intersection point ordered along input segment
    /// `segment_index` (`0` or `1`), matching GEOS `LineIntersector::getIntersectionAlongSegment`.
    pub fn get_intersection_along_segment(
        &self,
        segment_index: usize,
        int_index: usize,
    ) -> &CoordinateXYZM {
        let idx = self.get_index_along_segment(segment_index, int_index);
        &self.int_pt[idx]
    }

    /// Computes the edge distance of intersection point `int_index` (`0` or `1`) along
    /// input segment `segment_index` (`0` or `1`).
    pub fn get_edge_distance(&self, segment_index: usize, int_index: usize) -> f64 {
        let p0 = self.input_lines[segment_index][0].expect("input segment endpoint 0 not set");
        let p1 = self.input_lines[segment_index][1].expect("input segment endpoint 1 not set");
        Self::compute_edge_distance(&self.int_pt[int_index], &p0, &p1)
    }

    // ------------------------------------------------------------------------
    // Internal intersection kernels
    // ------------------------------------------------------------------------

    fn compute_intersect<C1: Coord, C2: Coord>(
        &mut self,
        p1: &C1,
        p2: &C1,
        q1: &C2,
        q2: &C2,
    ) -> IntersectionType {
        self.is_proper = false;

        // Fast bounding-box rejection
        if !Envelope::intersects_bounds(p1, p2, q1, q2) {
            return IntersectionType::NoIntersection;
        }

        // For each endpoint, compute which side of the other segment it lies on
        let pq1 = Orientation::index(p1, p2, q1);
        let pq2 = Orientation::index(p1, p2, q2);

        if (pq1 > 0 && pq2 > 0) || (pq1 < 0 && pq2 < 0) {
            return IntersectionType::NoIntersection;
        }

        let qp1 = Orientation::index(q1, q2, p1);
        let qp2 = Orientation::index(q1, q2, p2);

        if (qp1 > 0 && qp2 > 0) || (qp1 < 0 && qp2 < 0) {
            return IntersectionType::NoIntersection;
        }

        // Intersection is collinear if every endpoint lies on the other line
        let collinear = pq1 == 0 && pq2 == 0 && qp1 == 0 && qp2 == 0;
        if collinear {
            return self.compute_collinear_intersection(p1, p2, q1, q2);
        }

        // At this point there is a single intersection point (lines are not collinear)
        let mut p = CoordinateXYZM::NULL;
        let mut z = DOUBLE_NOT_A_NUMBER;
        let mut m = DOUBLE_NOT_A_NUMBER;

        if pq1 == 0 || pq2 == 0 || qp1 == 0 || qp2 == 0 {
            self.is_proper = false;

            // Check explicitly for two equal endpoints first for robustness
            if p1.equals_2d(q1) {
                p = p1.to_xyzm();
                z = Interpolate::z_get(p1, q1);
                m = Interpolate::m_get(p1, q1);
            } else if p1.equals_2d(q2) {
                p = p1.to_xyzm();
                z = Interpolate::z_get(p1, q2);
                m = Interpolate::m_get(p1, q2);
            } else if p2.equals_2d(q1) {
                p = p2.to_xyzm();
                z = Interpolate::z_get(p2, q1);
                m = Interpolate::m_get(p2, q1);
            } else if p2.equals_2d(q2) {
                p = p2.to_xyzm();
                z = Interpolate::z_get(p2, q2);
                m = Interpolate::m_get(p2, q2);
            }
            // Otherwise an endpoint lies in the interior of the other segment
            else if pq1 == 0 {
                p = q1.to_xyzm();
                z = Interpolate::z_get_or_interpolate(q1, p1, p2);
                m = Interpolate::m_get_or_interpolate(q1, p1, p2);
            } else if pq2 == 0 {
                p = q2.to_xyzm();
                z = Interpolate::z_get_or_interpolate(q2, p1, p2);
                m = Interpolate::m_get_or_interpolate(q2, p1, p2);
            } else if qp1 == 0 {
                p = p1.to_xyzm();
                z = Interpolate::z_get_or_interpolate(p1, q1, q2);
                m = Interpolate::m_get_or_interpolate(p1, q1, q2);
            } else if qp2 == 0 {
                p = p2.to_xyzm();
                z = Interpolate::z_get_or_interpolate(p2, q1, q2);
                m = Interpolate::m_get_or_interpolate(p2, q1, q2);
            }
        } else {
            self.is_proper = true;
            p = self.intersection(p1, p2, q1, q2);
            z = Interpolate::z_interpolate_segments(&p, p1, p2, q1, q2);
            m = Interpolate::m_interpolate_segments(&p, p1, p2, q1, q2);
        }

        self.int_pt[0] = CoordinateXYZM::new(p.x, p.y, z, m);
        IntersectionType::PointIntersection
    }

    fn compute_collinear_intersection<C1: Coord, C2: Coord>(
        &mut self,
        p1: &C1,
        p2: &C1,
        q1: &C2,
        q2: &C2,
    ) -> IntersectionType {
        let q1_in_p = Envelope::intersects_point_bounds(p1, p2, q1);
        let q2_in_p = Envelope::intersects_point_bounds(p1, p2, q2);
        let p1_in_q = Envelope::intersects_point_bounds(q1, q2, p1);
        let p2_in_q = Envelope::intersects_point_bounds(q1, q2, p2);

        if q1_in_p && q2_in_p {
            self.int_pt[0] = Self::zm_get_or_interpolate_copy(q1, p1, p2);
            self.int_pt[1] = Self::zm_get_or_interpolate_copy(q2, p1, p2);
            return IntersectionType::CollinearIntersection;
        }
        if p1_in_q && p2_in_q {
            self.int_pt[0] = Self::zm_get_or_interpolate_copy(p1, q1, q2);
            self.int_pt[1] = Self::zm_get_or_interpolate_copy(p2, q1, q2);
            return IntersectionType::CollinearIntersection;
        }
        if q1_in_p && p1_in_q {
            self.int_pt[0] = Self::zm_get_or_interpolate_copy(q1, p1, p2);
            self.int_pt[1] = Self::zm_get_or_interpolate_copy(p1, q1, q2);
            return if q1.equals_2d(p1) && !q2_in_p && !p2_in_q {
                IntersectionType::PointIntersection
            } else {
                IntersectionType::CollinearIntersection
            };
        }
        if q1_in_p && p2_in_q {
            self.int_pt[0] = Self::zm_get_or_interpolate_copy(q1, p1, p2);
            self.int_pt[1] = Self::zm_get_or_interpolate_copy(p2, q1, q2);
            return if q1.equals_2d(p2) && !q2_in_p && !p1_in_q {
                IntersectionType::PointIntersection
            } else {
                IntersectionType::CollinearIntersection
            };
        }
        if q2_in_p && p1_in_q {
            self.int_pt[0] = Self::zm_get_or_interpolate_copy(q2, p1, p2);
            self.int_pt[1] = Self::zm_get_or_interpolate_copy(p1, q1, q2);
            return if q2.equals_2d(p1) && !q1_in_p && !p2_in_q {
                IntersectionType::PointIntersection
            } else {
                IntersectionType::CollinearIntersection
            };
        }
        if q2_in_p && p2_in_q {
            self.int_pt[0] = Self::zm_get_or_interpolate_copy(q2, p1, p2);
            self.int_pt[1] = Self::zm_get_or_interpolate_copy(p2, q1, q2);
            return if q2.equals_2d(p2) && !q1_in_p && !p1_in_q {
                IntersectionType::PointIntersection
            } else {
                IntersectionType::CollinearIntersection
            };
        }
        IntersectionType::NoIntersection
    }

    fn intersection<C1: Coord, C2: Coord>(
        &self,
        p1: &C1,
        p2: &C1,
        q1: &C2,
        q2: &C2,
    ) -> CoordinateXYZM {
        let mut int_pt_out = Self::intersection_safe(p1, p2, q1, q2);

        if !self.is_in_segment_envelopes(&int_pt_out) {
            int_pt_out = Self::nearest_endpoint(p1, p2, q1, q2);
        }

        if let Some(pm) = &self.precision_model {
            pm.make_precise_coord(&mut int_pt_out);
        }

        int_pt_out
    }

    fn is_in_segment_envelopes(&self, pt: &impl Coord) -> bool {
        let (Some(p0), Some(p1), Some(q0), Some(q1)) = (
            self.input_lines[0][0],
            self.input_lines[0][1],
            self.input_lines[1][0],
            self.input_lines[1][1],
        ) else {
            return false;
        };
        let env0 = Envelope::from_coords(&p0, &p1);
        let env1 = Envelope::from_coords(&q0, &q1);
        env0.contains_coord(pt) && env1.contains_coord(pt)
    }

    fn intersection_safe<C1: Coord, C2: Coord>(
        p1: &C1,
        p2: &C1,
        q1: &C2,
        q2: &C2,
    ) -> CoordinateXYZM {
        match Intersection::intersection(p1, p2, q1, q2) {
            Some(pt) if !pt.is_null() => pt.to_xyzm(),
            _ => Self::nearest_endpoint(p1, p2, q1, q2),
        }
    }

    fn nearest_endpoint<C1: Coord, C2: Coord>(
        p1: &C1,
        p2: &C1,
        q1: &C2,
        q2: &C2,
    ) -> CoordinateXYZM {
        let mut nearest = p1.to_xyzm();
        let mut min_dist = Distance::point_to_segment(p1, q1, q2);

        let dist = Distance::point_to_segment(p2, q1, q2);
        if dist < min_dist {
            min_dist = dist;
            nearest = p2.to_xyzm();
        }
        let dist = Distance::point_to_segment(q1, p1, p2);
        if dist < min_dist {
            min_dist = dist;
            nearest = q1.to_xyzm();
        }
        let dist = Distance::point_to_segment(q2, p1, p2);
        if dist < min_dist {
            nearest = q2.to_xyzm();
        }
        nearest
    }

    #[inline]
    fn zm_get_or_interpolate_copy<C1: Coord, C2: Coord>(
        p: &C1,
        p1: &C2,
        p2: &C2,
    ) -> CoordinateXYZM {
        let mut copy = p.to_xyzm();
        copy.z = Interpolate::z_get_or_interpolate(p, p1, p2);
        copy.m = Interpolate::m_get_or_interpolate(p, p1, p2);
        copy
    }
}

impl fmt::Display for LineIntersector {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let fmt_coord = |c: Option<CoordinateXY>| -> String {
            c.map_or_else(|| "<none>".to_string(), |pt| pt.to_string())
        };
        write!(
            f,
            "{}_{} {}_{} : ",
            fmt_coord(self.input_lines[0][0]),
            fmt_coord(self.input_lines[0][1]),
            fmt_coord(self.input_lines[1][0]),
            fmt_coord(self.input_lines[1][1]),
        )?;
        if self.is_end_point() {
            f.write_str(" endpoint")?;
        }
        if self.is_proper {
            f.write_str(" proper")?;
        }
        if self.is_collinear() {
            f.write_str(" collinear")?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::Coordinate;

    #[test]
    fn proper_and_disjoint_intersections() {
        let mut li = LineIntersector::new();
        li.compute_intersection(
            &CoordinateXY::new(0.0, 0.0),
            &CoordinateXY::new(10.0, 10.0),
            &CoordinateXY::new(0.0, 10.0),
            &CoordinateXY::new(10.0, 0.0),
        );
        assert!(li.has_intersection());
        assert!(li.is_proper());
        assert!(!li.is_collinear());
        assert!(!li.is_end_point());
        assert_eq!(li.result_type(), IntersectionType::PointIntersection);
        assert_eq!(li.get_intersection_num(), 1);
        assert!(li
            .get_intersection(0)
            .equals_2d(&CoordinateXY::new(5.0, 5.0)));
        assert!(li.is_interior_intersection());
        assert!(li.is_interior_intersection_for(0));
        assert!(li.is_interior_intersection_for(1));
        assert!(li.is_intersection(&CoordinateXY::new(5.0, 5.0)));
        assert!(!li.is_intersection(&CoordinateXY::new(0.0, 0.0)));

        // Disjoint
        li.compute_intersection(
            &CoordinateXY::new(0.0, 0.0),
            &CoordinateXY::new(2.0, 0.0),
            &CoordinateXY::new(0.0, 1.0),
            &CoordinateXY::new(2.0, 1.0),
        );
        assert!(!li.has_intersection());
        assert!(!li.is_proper());
        assert_eq!(li.get_intersection_num(), 0);
        assert!(!li.is_interior_intersection());
    }

    #[test]
    fn endpoint_t_junction_and_robust_shared_endpoint() {
        let mut li = LineIntersector::new();

        // T-junction: q1 lies in interior of p1-p2
        li.compute_intersection(
            &Coordinate::new_xyz(0.0, 0.0, 10.0),
            &Coordinate::new_xyz(10.0, 0.0, 20.0),
            &Coordinate::new_xyz(5.0, 0.0, f64::NAN),
            &Coordinate::new_xyz(5.0, 5.0, 30.0),
        );
        assert!(li.has_intersection());
        assert!(!li.is_proper());
        assert!(li.is_end_point());
        assert_eq!(li.get_intersection_num(), 1);
        assert!(li.is_interior_intersection_for(0));
        assert!(!li.is_interior_intersection_for(1));
        assert_eq!(li.get_intersection(0).x, 5.0);
        assert_eq!(li.get_intersection(0).y, 0.0);
        assert!((li.get_intersection(0).z - 15.0).abs() < 1e-12);

        // Classic GEOS shared-endpoint robustness case from LineIntersector.h
        let a0 = CoordinateXY::new(19.850257749638203, 46.29709338043669);
        let a1 = CoordinateXY::new(20.31970698357233, 46.76654261437082);
        let b0 = CoordinateXY::new(-48.51001596420236, -22.063180333403878);
        let b1 = CoordinateXY::new(19.850257749638203, 46.29709338043669);
        li.compute_intersection(&a0, &a1, &b0, &b1);
        assert!(li.has_intersection());
        assert!(!li.is_proper());
        assert_eq!(li.get_intersection_num(), 1);
        assert!(li.get_intersection(0).equals_2d(&a0));
    }

    #[test]
    fn collinear_overlap_touch_and_edge_distance() {
        let mut li = LineIntersector::new();

        // Partial overlap: (0,0)-(10,0) and (4,0)-(14,0) -> [4,0] and [10,0]
        li.compute_intersection(
            &CoordinateXY::new(0.0, 0.0),
            &CoordinateXY::new(10.0, 0.0),
            &CoordinateXY::new(4.0, 0.0),
            &CoordinateXY::new(14.0, 0.0),
        );
        assert!(li.has_intersection());
        assert!(li.is_collinear());
        assert!(!li.is_proper());
        assert_eq!(li.get_intersection_num(), 2);
        assert!(li.is_intersection(&CoordinateXY::new(4.0, 0.0)));
        assert!(li.is_intersection(&CoordinateXY::new(10.0, 0.0)));
        assert_eq!(li.get_edge_distance(0, 0), 4.0);
        assert_eq!(li.get_edge_distance(0, 1), 10.0);
        // GEOS computeIntLineIndex orders by descending edge distance
        assert!(li
            .get_intersection_along_segment(0, 0)
            .equals_2d(&CoordinateXY::new(10.0, 0.0)));
        assert!(li
            .get_intersection_along_segment(0, 1)
            .equals_2d(&CoordinateXY::new(4.0, 0.0)));

        // Collinear touching at a single endpoint
        li.compute_intersection(
            &CoordinateXY::new(0.0, 0.0),
            &CoordinateXY::new(5.0, 0.0),
            &CoordinateXY::new(5.0, 0.0),
            &CoordinateXY::new(10.0, 0.0),
        );
        assert_eq!(li.result_type(), IntersectionType::PointIntersection);
        assert_eq!(li.get_intersection_num(), 1);
        assert!(li
            .get_intersection(0)
            .equals_2d(&CoordinateXY::new(5.0, 0.0)));

        // Collinear disjoint
        li.compute_intersection(
            &CoordinateXY::new(0.0, 0.0),
            &CoordinateXY::new(3.0, 0.0),
            &CoordinateXY::new(5.0, 0.0),
            &CoordinateXY::new(10.0, 0.0),
        );
        assert_eq!(li.result_type(), IntersectionType::NoIntersection);

        // Edge distance helper
        assert_eq!(
            LineIntersector::compute_edge_distance(
                &CoordinateXY::new(0.0, 0.0),
                &CoordinateXY::new(0.0, 0.0),
                &CoordinateXY::new(10.0, 5.0),
            ),
            0.0
        );
        assert_eq!(
            LineIntersector::compute_edge_distance(
                &CoordinateXY::new(10.0, 5.0),
                &CoordinateXY::new(0.0, 0.0),
                &CoordinateXY::new(10.0, 5.0),
            ),
            10.0
        );
        assert!(LineIntersector::is_same_sign_and_non_zero(2.0, 5.0));
        assert!(LineIntersector::is_same_sign_and_non_zero(-1.0, -3.0));
        assert!(!LineIntersector::is_same_sign_and_non_zero(0.0, 1.0));
        assert!(!LineIntersector::is_same_sign_and_non_zero(-1.0, 1.0));
    }

    #[test]
    fn zm_interpolation_and_precision_model_and_sequences() {
        let pm = PrecisionModel::fixed(10.0);
        let mut li = LineIntersector::with_precision_model(pm);

        let seq_p = CoordinateSequence::from_xyzm(&[
            CoordinateXYZM::new(0.0, 0.0, 0.0, 100.0),
            CoordinateXYZM::new(3.0, 3.0, 30.0, 200.0),
        ]);
        let seq_q = CoordinateSequence::from_xyzm(&[
            CoordinateXYZM::new(0.0, 2.0, 10.0, 300.0),
            CoordinateXYZM::new(3.0, 0.0, 40.0, 400.0),
        ]);
        li.compute_intersection_seq(&seq_p, 0, &seq_q, 0);
        assert!(li.is_proper());
        let pt = li.get_intersection(0);
        // Exact intersection is (1.2, 1.2)
        assert_eq!(pt.x, 1.2);
        assert_eq!(pt.y, 1.2);
        // On p: frac = 0.4 => z=12, m=140. On q: frac = 0.4 => z=22, m=340. Avg => z=17, m=240.
        assert!((pt.z - 17.0).abs() < 1e-10);
        assert!((pt.m - 240.0).abs() < 1e-10);
        assert!(li.to_string().contains("proper"));

        // Nearly parallel envelope check case from LineIntersector.h
        #[allow(clippy::excessive_precision)]
        let (p1, p2, q1, q2) = (
            CoordinateXY::new(2089426.5233462777, 1180182.3877339689),
            CoordinateXY::new(2085646.6891757075, 1195618.7333999649),
            CoordinateXY::new(1889281.8148903656, 1997547.0560044837),
            CoordinateXY::new(2259977.3672235999, 483675.17050843034),
        );
        let mut li_float = LineIntersector::new();
        li_float.compute_intersection(&p1, &p2, &q1, &q2);
        if li_float.has_intersection() {
            let ip = li_float.get_intersection(0);
            assert!(Envelope::from_coords(&p1, &p2).contains_coord(ip));
            assert!(Envelope::from_coords(&q1, &q2).contains_coord(ip));
        }
    }
}
