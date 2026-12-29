//! Offset segment generator (`geos::operation::buffer::OffsetSegmentGenerator`) matching GEOS 3.15.1
//! (`include/geos/operation/buffer/OffsetSegmentGenerator.h`,
//! `src/operation/buffer/OffsetSegmentGenerator.cpp`).

use crate::algorithm::LineIntersector;
use crate::core::constants::MATH_PI;
use crate::core::{
    Angle, CGAlgorithmsDD, Coord, Coordinate, CoordinateSequence, Distance, Intersection,
    LineSegment, Orientation, Position, PrecisionModel,
};

use crate::buffer::offset_segment_string::OffsetSegmentString;
use crate::buffer::parameters::{BufferParameters, EndCapStyle, JoinStyle};

/// Generates segments which form a raw offset curve.
///
/// Supports all end cap and join options provided for buffering and implements GEOS
/// heuristics (closing segments, vertex snapping, mitre limits) for robust offset curves.
pub struct OffsetSegmentGenerator {
    max_curve_segment_error: f64,
    fillet_angle_quantum: f64,
    closing_seg_length_factor: i32,
    seg_list: OffsetSegmentString,
    distance: f64,
    precision_model: PrecisionModel,
    buf_params: BufferParameters,
    li: LineIntersector,
    s0: Coordinate,
    s1: Coordinate,
    s2: Coordinate,
    seg0: LineSegment,
    seg1: LineSegment,
    offset0: LineSegment,
    offset1: LineSegment,
    side: Position,
    has_narrow_concave_angle: bool,
}

impl OffsetSegmentGenerator {
    /// Factor which controls how close offset segments can be to skip adding a fillet or mitre.
    const OFFSET_SEGMENT_SEPARATION_FACTOR: f64 = 1.0e-3;

    /// Factor which controls how close curve vertices on inside turns can be to be snapped.
    const INSIDE_TURN_VERTEX_SNAP_DISTANCE_FACTOR: f64 = 1.0e-3;

    /// Factor which controls how close curve vertices can be to be snapped.
    ///
    /// Matches `OffsetSegmentGenerator.cpp` (`1.0E-4`).
    const CURVE_VERTEX_SNAP_DISTANCE_FACTOR: f64 = 1.0e-4;

    /// Factor which determines how short closing segments can be for round buffers.
    const MAX_CLOSING_SEG_LEN_FACTOR: i32 = 80;

    /// Creates a new `OffsetSegmentGenerator`.
    pub fn new(
        precision_model: PrecisionModel,
        buf_params: BufferParameters,
        distance: f64,
    ) -> Self {
        let mut quad_segs = buf_params.quadrant_segments();
        if quad_segs < 1 {
            quad_segs = 1;
        }
        let fillet_angle_quantum = Angle::PI_OVER_2 / f64::from(quad_segs);

        // Non-round joins cause issues with short closing segments, so don't use them.
        let closing_seg_length_factor = if buf_params.quadrant_segments() >= 8
            && buf_params.join_style() == JoinStyle::JoinRound
        {
            Self::MAX_CLOSING_SEG_LEN_FACTOR
        } else {
            1
        };

        let mut gen = Self {
            max_curve_segment_error: 0.0,
            fillet_angle_quantum,
            closing_seg_length_factor,
            seg_list: OffsetSegmentString::new(),
            distance,
            precision_model,
            buf_params,
            li: LineIntersector::new(),
            s0: Coordinate::default(),
            s1: Coordinate::default(),
            s2: Coordinate::default(),
            seg0: LineSegment::default(),
            seg1: LineSegment::default(),
            offset0: LineSegment::default(),
            offset1: LineSegment::default(),
            side: Position::On,
            has_narrow_concave_angle: false,
        };
        gen.init(distance);
        gen
    }

    fn init(&mut self, new_distance: f64) {
        self.distance = new_distance;
        self.max_curve_segment_error =
            self.distance * (1.0 - (self.fillet_angle_quantum / 2.0).cos());

        self.seg_list.reset();
        self.seg_list.set_precision_model(self.precision_model);
        self.seg_list
            .set_minimum_vertex_distance(self.distance * Self::CURVE_VERTEX_SNAP_DISTANCE_FACTOR);
    }

    /// Returns the maximum curve discretization error for the configured distance and quadrant segments.
    #[inline]
    pub const fn max_curve_segment_error(&self) -> f64 {
        self.max_curve_segment_error
    }

    /// Tests whether the input had a narrow concave angle relative to the offset distance.
    #[inline]
    pub const fn has_narrow_concave_angle(&self) -> bool {
        self.has_narrow_concave_angle
    }

    /// Initializes the first segment `(n_s1, n_s2)` on side `n_side`.
    pub fn init_side_segments(&mut self, n_s1: Coordinate, n_s2: Coordinate, n_side: Position) {
        self.s1 = n_s1;
        self.s2 = n_s2;
        self.side = n_side;
        self.seg1.set_coordinates(self.s1, self.s2);
        Self::compute_offset_segment(&self.seg1, self.side, self.distance, &mut self.offset1);
    }

    /// Takes the generated coordinates (closing the ring) and pushes them onto `to`.
    #[inline]
    pub fn append_coordinates(&mut self, to: &mut Vec<CoordinateSequence>) {
        to.push(self.seg_list.get_coordinates());
    }

    /// Takes the generated coordinates (closing the ring).
    #[inline]
    pub fn get_coordinates(&mut self) -> CoordinateSequence {
        self.seg_list.get_coordinates()
    }

    /// Closes the current segment list into a ring.
    #[inline]
    pub fn close_ring(&mut self) {
        self.seg_list.close_ring();
    }

    /// Adds a CW circle around point `p` with radius `distance`.
    pub fn create_circle(&mut self, p: Coordinate, distance: f64) {
        let pt = Coordinate::new(p.x + distance, p.y);
        self.seg_list.add_pt(pt);
        self.add_directed_fillet_angles(
            p,
            0.0,
            Angle::PI_TIMES_2,
            Orientation::CLOCKWISE,
            distance,
        );
        self.seg_list.close_ring();
    }

    /// Adds a CW square around point `p` with half-width `distance`.
    pub fn create_square(&mut self, p: Coordinate, distance: f64) {
        self.seg_list
            .add_pt(Coordinate::new(p.x + distance, p.y + distance));
        self.seg_list
            .add_pt(Coordinate::new(p.x + distance, p.y - distance));
        self.seg_list
            .add_pt(Coordinate::new(p.x - distance, p.y - distance));
        self.seg_list
            .add_pt(Coordinate::new(p.x - distance, p.y + distance));
        self.seg_list.close_ring();
    }

    /// Adds the first offset point (`offset1.p0`).
    #[inline]
    pub fn add_first_segment(&mut self) {
        self.seg_list.add_pt(self.offset1.p0);
    }

    /// Adds the last offset point (`offset1.p1`).
    #[inline]
    pub fn add_last_segment(&mut self) {
        self.seg_list.add_pt(self.offset1.p1);
    }

    /// Advances the sliding two-segment window to include `p` and emits the offset join.
    pub fn add_next_segment(&mut self, p: Coordinate, add_start_point: bool) {
        // Do nothing if points are equal (2D)
        if self.s2.equals_2d(&p) {
            return;
        }

        // s0-s1-s2 are the coordinates of the previous segment and the current one
        self.s0 = self.s1;
        self.s1 = self.s2;
        self.s2 = p;
        self.seg0.set_coordinates(self.s0, self.s1);
        Self::compute_offset_segment(&self.seg0, self.side, self.distance, &mut self.offset0);
        self.seg1.set_coordinates(self.s1, self.s2);
        Self::compute_offset_segment(&self.seg1, self.side, self.distance, &mut self.offset1);

        let orientation = Orientation::index(&self.s0, &self.s1, &self.s2);
        let outside_turn = (orientation == Orientation::CLOCKWISE && self.side == Position::Left)
            || (orientation == Orientation::COUNTERCLOCKWISE && self.side == Position::Right);

        if orientation == 0 {
            self.add_collinear(add_start_point);
        } else if outside_turn {
            self.add_outside_turn(orientation, add_start_point);
        } else {
            self.add_inside_turn(orientation, add_start_point);
        }
    }

    /// Adds an end cap around point `p1`, terminating a left-side segment coming from `p0`
    /// and a right-side segment coming from `p2`.
    pub fn add_line_end_cap(&mut self, p0: Coordinate, p1: Coordinate, p2: Coordinate) {
        let seg_l = LineSegment::new(p0, p1);
        let seg_r = LineSegment::new(p2, p1);

        let mut offset_l = LineSegment::default();
        Self::compute_offset_segment(&seg_l, Position::Left, self.distance, &mut offset_l);
        let mut offset_r = LineSegment::default();
        Self::compute_offset_segment(&seg_r, Position::Right, self.distance, &mut offset_r);

        match self.buf_params.end_cap_style() {
            EndCapStyle::CapRound => {
                self.seg_list.add_pt(offset_l.p1);
                self.add_directed_fillet_points(
                    p1,
                    offset_l.p1,
                    offset_r.p1,
                    Orientation::CLOCKWISE,
                    self.distance,
                );
                self.seg_list.add_pt(offset_r.p1);
            }
            EndCapStyle::CapFlat => {
                self.seg_list.add_pt(offset_l.p1);
                self.seg_list.add_pt(offset_r.p1);
            }
            EndCapStyle::CapSquare => {
                // Take average in case angles of left and right sides differ
                let dx = p1.x - p0.x / 2.0 - p2.x / 2.0;
                let dy = p1.y - p0.y / 2.0 - p2.y / 2.0;
                let angle = dy.atan2(dx);
                let (sin_angle, cos_angle) = Angle::sin_cos_snap(angle);
                let side_offset_x = self.distance.abs() * cos_angle;
                let side_offset_y = self.distance.abs() * sin_angle;

                let square_cap_l =
                    Coordinate::new(offset_l.p1.x + side_offset_x, offset_l.p1.y + side_offset_y);
                let square_cap_r =
                    Coordinate::new(offset_r.p1.x + side_offset_x, offset_r.p1.y + side_offset_y);
                self.seg_list.add_pt(square_cap_l);
                self.seg_list.add_pt(square_cap_r);
            }
        }
    }

    /// Adds all points from `pts` in forward or reverse order.
    #[inline]
    pub fn add_segments(&mut self, pts: &CoordinateSequence, is_forward: bool) {
        self.seg_list.add_pts(pts, is_forward);
    }

    /// Computes an offset segment for `seg` on `side` at `distance` in full double precision.
    pub fn compute_offset_segment(
        seg: &LineSegment,
        side: Position,
        distance: f64,
        offset: &mut LineSegment,
    ) {
        let side_sign = if side == Position::Left { 1.0 } else { -1.0 };
        let dx = seg.p1.x - seg.p0.x;
        let dy = seg.p1.y - seg.p0.y;
        let len = (dx * dx + dy * dy).sqrt();
        // u is the vector that is the length of the offset, in the direction of the segment
        let ux = side_sign * distance * dx / len;
        let uy = side_sign * distance * dy / len;
        offset.p0 = Coordinate::new(seg.p0.x - uy, seg.p0.y + ux);
        offset.p1 = Coordinate::new(seg.p1.x - uy, seg.p1.y + ux);
    }

    fn add_directed_fillet_points(
        &mut self,
        p: Coordinate,
        p0: Coordinate,
        p1: Coordinate,
        direction: i32,
        radius: f64,
    ) {
        let dx0 = p0.x - p.x;
        let dy0 = p0.y - p.y;
        let mut start_angle = dy0.atan2(dx0);
        let dx1 = p1.x - p.x;
        let dy1 = p1.y - p.y;
        let end_angle = dy1.atan2(dx1);

        if direction == Orientation::CLOCKWISE {
            if start_angle <= end_angle {
                start_angle += Angle::PI_TIMES_2;
            }
        } else if start_angle >= end_angle {
            start_angle -= Angle::PI_TIMES_2;
        }

        self.seg_list.add_pt(p0);
        self.add_directed_fillet_angles(p, start_angle, end_angle, direction, radius);
        self.seg_list.add_pt(p1);
    }

    fn add_directed_fillet_angles(
        &mut self,
        p: Coordinate,
        start_angle: f64,
        end_angle: f64,
        direction: i32,
        radius: f64,
    ) {
        let direction_factor = if direction == Orientation::CLOCKWISE {
            -1.0
        } else {
            1.0
        };

        let total_angle = (start_angle - end_angle).abs();
        let n_segs = (total_angle / self.fillet_angle_quantum + 0.5) as i32;

        // No segments because angle is less than increment - nothing to do
        if n_segs < 1 {
            return;
        }

        let angle_inc = total_angle / f64::from(n_segs);
        for i in 0..n_segs {
            let (sin_angle, cos_angle) =
                Angle::sin_cos_snap(start_angle + direction_factor * f64::from(i) * angle_inc);
            let pt = Coordinate::new(p.x + radius * cos_angle, p.y + radius * sin_angle);
            self.seg_list.add_pt(pt);
        }
    }

    fn add_collinear(&mut self, add_start_point: bool) {
        self.li
            .compute_intersection(&self.s0, &self.s1, &self.s1, &self.s2);
        let num_int = self.li.get_intersection_num();

        // If num_int < 2, segments are parallel and in the same direction (ignore).
        // If num_int >= 2, segments are collinear and reversing: add a 180-degree turnaround.
        if num_int >= 2 {
            if self.buf_params.join_style() == JoinStyle::JoinBevel
                || self.buf_params.join_style() == JoinStyle::JoinMitre
            {
                if add_start_point {
                    self.seg_list.add_pt(self.offset0.p1);
                }
                self.seg_list.add_pt(self.offset1.p0);
            } else {
                self.add_directed_fillet_points(
                    self.s1,
                    self.offset0.p1,
                    self.offset1.p0,
                    Orientation::CLOCKWISE,
                    self.distance,
                );
            }
        }
    }

    fn add_outside_turn(&mut self, orientation: i32, add_start_point: bool) {
        // Heuristic: if offset endpoints are very close together, just use one of them
        // as the corner vertex to avoid unstable mitre intersections.
        if self.offset0.p1.distance(&self.offset1.p0)
            < self.distance * Self::OFFSET_SEGMENT_SEPARATION_FACTOR
        {
            self.seg_list.add_pt(self.offset0.p1);
            return;
        }

        match self.buf_params.join_style() {
            JoinStyle::JoinMitre => {
                self.add_mitre_join(self.s1, self.offset0, self.offset1, self.distance);
            }
            JoinStyle::JoinBevel => {
                self.add_bevel_join(self.offset0, self.offset1);
            }
            JoinStyle::JoinRound => {
                if add_start_point {
                    self.seg_list.add_pt(self.offset0.p1);
                }
                self.add_directed_fillet_points(
                    self.s1,
                    self.offset0.p1,
                    self.offset1.p0,
                    orientation,
                    self.distance,
                );
                self.seg_list.add_pt(self.offset1.p0);
            }
        }
    }

    fn add_inside_turn(&mut self, _orientation: i32, _add_start_point: bool) {
        self.li.compute_intersection(
            &self.offset0.p0,
            &self.offset0.p1,
            &self.offset1.p0,
            &self.offset1.p1,
        );
        if self.li.has_intersection() {
            self.seg_list.add_pt(self.li.get_intersection(0).to_xyz());
            return;
        }

        // If offset endpoints are very close, snap rather than emitting closing segments.
        if self.offset0.p1.distance(&self.offset1.p0)
            < self.distance * Self::INSIDE_TURN_VERTEX_SNAP_DISTANCE_FACTOR
        {
            self.seg_list.add_pt(self.offset0.p1);
        } else {
            self.seg_list.add_pt(self.offset0.p1);

            if self.closing_seg_length_factor > 0 {
                let factor = f64::from(self.closing_seg_length_factor);
                let denom = f64::from(self.closing_seg_length_factor + 1);

                let mid0 = Coordinate::new(
                    (factor * self.offset0.p1.x + self.s1.x) / denom,
                    (factor * self.offset0.p1.y + self.s1.y) / denom,
                );
                self.seg_list.add_pt(mid0);

                let mid1 = Coordinate::new(
                    (factor * self.offset1.p0.x + self.s1.x) / denom,
                    (factor * self.offset1.p0.y + self.s1.y) / denom,
                );
                self.seg_list.add_pt(mid1);
            } else {
                self.seg_list.add_pt(self.s1);
            }

            self.seg_list.add_pt(self.offset1.p0);
        }
    }

    fn add_mitre_join(
        &mut self,
        corner_pt: Coordinate,
        offset0: LineSegment,
        offset1: LineSegment,
        distance: f64,
    ) {
        let mitre_limit_distance = self.buf_params.mitre_limit() * distance;

        // First try a non-beveled join via 106-bit DD line-line intersection.
        if let Some(int_pt) =
            CGAlgorithmsDD::intersection(&offset0.p0, &offset0.p1, &offset1.p0, &offset1.p1)
        {
            if int_pt.distance(&corner_pt) <= mitre_limit_distance {
                self.seg_list.add_pt(int_pt.to_xyz());
                return;
            }
        }

        // In case the mitre limit is very small, try a plain bevel if it is further than the limit.
        let bevel_dist = Distance::point_to_segment(&corner_pt, &offset0.p1, &offset1.p0);
        if bevel_dist >= mitre_limit_distance {
            self.add_bevel_join(offset0, offset1);
            return;
        }

        // Construct a limited mitre bevel.
        self.add_limited_mitre_join(offset0, offset1, distance, mitre_limit_distance);
    }

    fn add_limited_mitre_join(
        &mut self,
        offset0: LineSegment,
        offset1: LineSegment,
        distance: f64,
        mitre_limit_distance: f64,
    ) {
        let corner_pt = self.seg0.p1;

        // Oriented angle of the corner formed by segments
        let ang_interior = Angle::angle_between_oriented(&self.seg0.p0, &corner_pt, &self.seg1.p1);
        let ang_interior2 = ang_interior / 2.0;

        // Direction of bisector of the interior angle between the segments
        let dir0 = Angle::angle(&corner_pt, &self.seg0.p0);
        let dir_bisector = Angle::normalize(dir0 + ang_interior2);
        // Rotating by PI gives the bisector of the outside angle
        let dir_bisector_out = Angle::normalize(dir_bisector + MATH_PI);

        // Compute the midpoint of the bevel segment
        let bevel_mid_pt = Self::project(&corner_pt, mitre_limit_distance, dir_bisector_out);

        // Slope angle of bevel segment
        let dir_bevel = Angle::normalize(dir_bisector_out + Angle::PI_OVER_2);

        // Candidate bevel segment by projecting both sides of the midpoint
        let bevel0 = Self::project(&bevel_mid_pt, distance, dir_bevel);
        let bevel1 = Self::project(&bevel_mid_pt, distance, dir_bevel + MATH_PI);

        let bevel_int0 =
            Intersection::intersection_line_segment(&offset0.p0, &offset0.p1, &bevel0, &bevel1);
        let bevel_int1 =
            Intersection::intersection_line_segment(&offset1.p0, &offset1.p1, &bevel0, &bevel1);

        if let (Some(i0), Some(i1)) = (bevel_int0, bevel_int1) {
            self.seg_list.add_pt(i0.to_xyz());
            self.seg_list.add_pt(i1.to_xyz());
            return;
        }

        self.add_bevel_join(offset0, offset1);
    }

    #[inline]
    fn project(pt: &Coordinate, d: f64, dir: f64) -> Coordinate {
        let (sin_dir, cos_dir) = Angle::sin_cos_snap(dir);
        Coordinate::new(pt.x + d * cos_dir, pt.y + d * sin_dir)
    }

    #[inline]
    fn add_bevel_join(&mut self, offset0: LineSegment, offset1: LineSegment) {
        self.seg_list.add_pt(offset0.p1);
        self.seg_list.add_pt(offset1.p0);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;

    #[test]
    fn compute_offset_segment_left_and_right() {
        let seg = LineSegment::from_xy(0.0, 0.0, 10.0, 0.0);
        let mut left = LineSegment::default();
        OffsetSegmentGenerator::compute_offset_segment(&seg, Position::Left, 2.0, &mut left);
        assert_eq!(left.p0.to_xy(), CoordinateXY::new(0.0, 2.0));
        assert_eq!(left.p1.to_xy(), CoordinateXY::new(10.0, 2.0));

        let mut right = LineSegment::default();
        OffsetSegmentGenerator::compute_offset_segment(&seg, Position::Right, 2.0, &mut right);
        assert_eq!(right.p0.to_xy(), CoordinateXY::new(0.0, -2.0));
        assert_eq!(right.p1.to_xy(), CoordinateXY::new(10.0, -2.0));
    }

    #[test]
    fn create_circle_and_square_for_point() {
        let mut gen_circle = OffsetSegmentGenerator::new(
            PrecisionModel::floating(),
            BufferParameters::with_quadrant_segments(8),
            5.0,
        );
        gen_circle.create_circle(Coordinate::new(1.0, 2.0), 5.0);
        let circle = gen_circle.get_coordinates();
        // 4 quadrants * 8 segments + closing vertex = 33
        assert_eq!(circle.len(), 33);
        assert_eq!(circle.get_xy(0), circle.get_xy(circle.len() - 1));
        assert!(!Orientation::is_ccw(&circle)); // CW
        for c in circle.iter_xy() {
            assert!((c.distance(&CoordinateXY::new(1.0, 2.0)) - 5.0).abs() < 1e-12);
        }

        let mut gen_sq = OffsetSegmentGenerator::new(
            PrecisionModel::floating(),
            BufferParameters::with_quadrant_segments_and_cap(8, EndCapStyle::CapSquare),
            3.0,
        );
        gen_sq.create_square(Coordinate::new(10.0, 20.0), 3.0);
        let sq = gen_sq.get_coordinates();
        assert_eq!(sq.len(), 5);
        assert_eq!(sq.get_xy(0), CoordinateXY::new(13.0, 23.0));
        assert_eq!(sq.get_xy(1), CoordinateXY::new(13.0, 17.0));
        assert_eq!(sq.get_xy(2), CoordinateXY::new(7.0, 17.0));
        assert_eq!(sq.get_xy(3), CoordinateXY::new(7.0, 23.0));
        assert_eq!(sq.get_xy(4), CoordinateXY::new(13.0, 23.0));
    }

    #[test]
    fn outside_turn_mitre_limited_mitre_and_bevel_joins() {
        // 90-degree CW corner: (0,0) -> (0,10) -> (10,10), offset LEFT by 2
        // Expected exact mitre apex at (-2, 12) (distance sqrt(8) ~= 2.828 <= 5*2=10)
        let mitre_params =
            BufferParameters::with_params(8, EndCapStyle::CapRound, JoinStyle::JoinMitre, 5.0);
        let mut gen = OffsetSegmentGenerator::new(PrecisionModel::floating(), mitre_params, 2.0);
        gen.init_side_segments(
            Coordinate::new(0.0, 0.0),
            Coordinate::new(0.0, 10.0),
            Position::Left,
        );
        gen.add_first_segment();
        gen.add_next_segment(Coordinate::new(10.0, 10.0), true);
        gen.add_last_segment();
        let coords = gen.get_coordinates();
        assert_eq!(coords.get_xy(0), CoordinateXY::new(-2.0, 0.0));
        assert!((coords.get_xy(1).x - (-2.0)).abs() < 1e-12);
        assert!((coords.get_xy(1).y - 12.0).abs() < 1e-12);
        assert_eq!(coords.get_xy(2), CoordinateXY::new(10.0, 12.0));

        // Sharp hairpin CW corner where mitre exceeds limit => limited mitre bevel (2 bevel pts)
        let lim_params =
            BufferParameters::with_params(8, EndCapStyle::CapRound, JoinStyle::JoinMitre, 2.0);
        let mut gen_lim = OffsetSegmentGenerator::new(PrecisionModel::floating(), lim_params, 1.0);
        gen_lim.init_side_segments(
            Coordinate::new(0.0, 0.0),
            Coordinate::new(0.0, 10.0),
            Position::Left,
        );
        gen_lim.add_first_segment();
        gen_lim.add_next_segment(Coordinate::new(1.0, 0.0), true);
        gen_lim.add_last_segment();
        let lim_coords = gen_lim.get_coordinates();
        // Should emit 2 limited bevel vertices at distance ~2 from corner (0, 10)
        assert_eq!(lim_coords.len(), 5); // first + 2 bevel + last + closing
        let p_b0 = lim_coords.get_xy(1);
        let p_b1 = lim_coords.get_xy(2);
        let mid = LineSegment::mid_point_of(&p_b0, &p_b1);
        assert!((mid.distance(&CoordinateXY::new(0.0, 10.0)) - 2.0).abs() < 1e-9);

        // Bevel join emits exact offset endpoints (-2, 10) and (0, 12)
        let bevel_params =
            BufferParameters::with_params(8, EndCapStyle::CapRound, JoinStyle::JoinBevel, 5.0);
        let mut gen_bevel =
            OffsetSegmentGenerator::new(PrecisionModel::floating(), bevel_params, 2.0);
        gen_bevel.init_side_segments(
            Coordinate::new(0.0, 0.0),
            Coordinate::new(0.0, 10.0),
            Position::Left,
        );
        gen_bevel.add_first_segment();
        gen_bevel.add_next_segment(Coordinate::new(10.0, 10.0), true);
        gen_bevel.add_last_segment();
        let bcoords = gen_bevel.get_coordinates();
        assert_eq!(bcoords.get_xy(1), CoordinateXY::new(-2.0, 10.0));
        assert_eq!(bcoords.get_xy(2), CoordinateXY::new(0.0, 12.0));
    }

    #[test]
    fn inside_turn_intersection_and_closing_segment() {
        // Inside 90-degree CCW turn: (0,0) -> (10,0) -> (10,10), LEFT offset by 2
        // Offsets intersect at (8, 2)
        let mut gen =
            OffsetSegmentGenerator::new(PrecisionModel::floating(), BufferParameters::new(), 2.0);
        gen.init_side_segments(
            Coordinate::new(0.0, 0.0),
            Coordinate::new(10.0, 0.0),
            Position::Left,
        );
        gen.add_first_segment();
        gen.add_next_segment(Coordinate::new(10.0, 10.0), true);
        gen.add_last_segment();
        let coords = gen.get_coordinates();
        assert!((coords.get_xy(1).x - 8.0).abs() < 1e-12);
        assert!((coords.get_xy(1).y - 2.0).abs() < 1e-12);

        // Large offset where inside offsets do not intersect => emits closing segment (mid0, mid1)
        let mut gen_big =
            OffsetSegmentGenerator::new(PrecisionModel::floating(), BufferParameters::new(), 20.0);
        gen_big.init_side_segments(
            Coordinate::new(0.0, 0.0),
            Coordinate::new(10.0, 0.0),
            Position::Left,
        );
        gen_big.add_first_segment();
        gen_big.add_next_segment(Coordinate::new(10.0, 10.0), true);
        gen_big.add_last_segment();
        let big_coords = gen_big.get_coordinates();
        // first + offset0.p1 + mid0 + mid1 + offset1.p0 + last + closing = 7
        assert_eq!(big_coords.len(), 7);
    }

    #[test]
    fn line_end_caps_round_flat_square() {
        let p0 = Coordinate::new(0.0, 0.0);
        let p1 = Coordinate::new(10.0, 0.0);

        // Flat cap
        let flat_params = BufferParameters::with_quadrant_segments_and_cap(8, EndCapStyle::CapFlat);
        let mut gen_flat =
            OffsetSegmentGenerator::new(PrecisionModel::floating(), flat_params, 2.0);
        gen_flat.add_line_end_cap(p0, p1, p0);
        let flat = gen_flat.get_coordinates();
        assert_eq!(flat.get_xy(0), CoordinateXY::new(10.0, 2.0));
        assert_eq!(flat.get_xy(1), CoordinateXY::new(10.0, -2.0));

        // Square cap
        let sq_params = BufferParameters::with_quadrant_segments_and_cap(8, EndCapStyle::CapSquare);
        let mut gen_sq = OffsetSegmentGenerator::new(PrecisionModel::floating(), sq_params, 2.0);
        gen_sq.add_line_end_cap(p0, p1, p0);
        let sq = gen_sq.get_coordinates();
        assert_eq!(sq.get_xy(0), CoordinateXY::new(12.0, 2.0));
        assert_eq!(sq.get_xy(1), CoordinateXY::new(12.0, -2.0));

        // Round cap
        let round_params =
            BufferParameters::with_quadrant_segments_and_cap(4, EndCapStyle::CapRound);
        let mut gen_round =
            OffsetSegmentGenerator::new(PrecisionModel::floating(), round_params, 2.0);
        gen_round.add_line_end_cap(p0, p1, p0);
        let round = gen_round.get_coordinates();
        // Semicircle with QS=4 => 9 points along arc + 1 closing vertex = 10
        assert_eq!(round.len(), 10);
        for c in round.iter_xy() {
            assert!((c.distance(&CoordinateXY::new(10.0, 0.0)) - 2.0).abs() < 1e-12);
        }
    }

    #[test]
    fn collinear_same_direction_and_reversal() {
        // Collinear forward: (0,0) -> (5,0) -> (10,0) emits no intermediate vertex
        let mut gen_fwd =
            OffsetSegmentGenerator::new(PrecisionModel::floating(), BufferParameters::new(), 2.0);
        gen_fwd.init_side_segments(
            Coordinate::new(0.0, 0.0),
            Coordinate::new(5.0, 0.0),
            Position::Left,
        );
        gen_fwd.add_first_segment();
        gen_fwd.add_next_segment(Coordinate::new(10.0, 0.0), true);
        gen_fwd.add_last_segment();
        let fwd = gen_fwd.get_coordinates();
        assert_eq!(fwd.len(), 3); // (0,2), (10,2), closing (0,2)

        // Collinear reversal: (0,0) -> (10,0) -> (0,0) with bevel join emits (10,2) and (10,-2)
        let bevel =
            BufferParameters::with_params(8, EndCapStyle::CapRound, JoinStyle::JoinBevel, 5.0);
        let mut gen_rev = OffsetSegmentGenerator::new(PrecisionModel::floating(), bevel, 2.0);
        gen_rev.init_side_segments(
            Coordinate::new(0.0, 0.0),
            Coordinate::new(10.0, 0.0),
            Position::Left,
        );
        gen_rev.add_first_segment();
        gen_rev.add_next_segment(Coordinate::new(0.0, 0.0), true);
        gen_rev.add_last_segment();
        let rev = gen_rev.get_coordinates();
        assert_eq!(rev.get_xy(0), CoordinateXY::new(0.0, 2.0));
        assert_eq!(rev.get_xy(1), CoordinateXY::new(10.0, 2.0));
        assert_eq!(rev.get_xy(2), CoordinateXY::new(10.0, -2.0));
        assert_eq!(rev.get_xy(3), CoordinateXY::new(0.0, -2.0));

        // Collinear reversal with round join emits a 180-degree fillet
        let round = BufferParameters::with_quadrant_segments(4);
        let mut gen_round = OffsetSegmentGenerator::new(PrecisionModel::floating(), round, 2.0);
        gen_round.init_side_segments(
            Coordinate::new(0.0, 0.0),
            Coordinate::new(10.0, 0.0),
            Position::Left,
        );
        gen_round.add_first_segment();
        gen_round.add_next_segment(Coordinate::new(0.0, 0.0), true);
        gen_round.add_last_segment();
        let rev_round = gen_round.get_coordinates();
        assert!(rev_round.len() >= 11);
    }
}
