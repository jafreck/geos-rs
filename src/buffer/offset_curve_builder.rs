//! Raw offset curve builder (`geos::operation::buffer::OffsetCurveBuilder`) matching GEOS 3.15.1
//! (`include/geos/operation/buffer/OffsetCurveBuilder.h`,
//! `src/operation/buffer/OffsetCurveBuilder.cpp`).

use crate::core::{
    Coordinate, CoordinateSequence, GeosError, GeosResult, Position, PrecisionModel,
};

use crate::buffer::input_simplifier::BufferInputLineSimplifier;
use crate::buffer::offset_segment_generator::OffsetSegmentGenerator;
use crate::buffer::parameters::{BufferParameters, EndCapStyle};

/// Computes the raw offset curve for a single geometry component (ring, line, or point).
///
/// A raw offset curve is not noded and may contain self-intersections. Points in the
/// raw curve are rounded to the configured [`PrecisionModel`].
pub struct OffsetCurveBuilder {
    distance: f64,
    precision_model: PrecisionModel,
    buf_params: BufferParameters,
}

impl OffsetCurveBuilder {
    /// Use a value which results in a potential distance error significantly less than
    /// the error due to quadrant segment discretization.
    const SIMPLIFY_FACTOR: f64 = 100.0;

    /// Creates a new `OffsetCurveBuilder` with the given `precision_model` and `buf_params`.
    #[inline]
    pub const fn new(precision_model: PrecisionModel, buf_params: BufferParameters) -> Self {
        Self {
            distance: 0.0,
            precision_model,
            buf_params,
        }
    }

    /// Gets the [`BufferParameters`] being used to generate offset curves.
    #[inline]
    pub const fn buffer_parameters(&self) -> &BufferParameters {
        &self.buf_params
    }

    /// Tests whether the offset curve for line or point geometries at `distance` is empty.
    ///
    /// Returns `true` if `distance == 0.0`, or if `distance < 0.0` and single-sided buffering
    /// is not enabled.
    #[inline]
    pub fn is_line_offset_empty(&self, distance: f64) -> bool {
        if distance == 0.0 {
            return true;
        }
        if distance < 0.0 && !self.buf_params.is_single_sided() {
            return true;
        }
        false
    }

    /// Computes the raw offset curve for a line or point and pushes it onto `line_list`.
    ///
    /// Lines are assumed not to be closed (closed rings should use [`Self::get_ring_curve_into`]).
    pub fn get_line_curve_into(
        &mut self,
        input_pts: &CoordinateSequence,
        distance: f64,
        line_list: &mut Vec<CoordinateSequence>,
    ) {
        self.distance = distance;

        if self.is_line_offset_empty(distance) || input_pts.is_empty() {
            return;
        }

        let pos_distance = distance.abs();
        let mut seg_gen =
            OffsetSegmentGenerator::new(self.precision_model, self.buf_params, pos_distance);
        if input_pts.len() <= 1 {
            self.compute_point_curve(input_pts.get_xyz(0), &mut seg_gen);
        } else if self.buf_params.is_single_sided() {
            let is_right_side = distance < 0.0;
            self.compute_single_sided_buffer_curve(input_pts, is_right_side, &mut seg_gen);
        } else {
            self.compute_line_buffer_curve(input_pts, &mut seg_gen);
        }

        seg_gen.append_coordinates(line_list);
    }

    /// Computes the raw offset curve for a line or point, returning `None` if empty.
    pub fn get_line_curve(
        &mut self,
        input_pts: &CoordinateSequence,
        distance: f64,
    ) -> Option<CoordinateSequence> {
        self.distance = distance;

        if self.is_line_offset_empty(distance) || input_pts.is_empty() {
            return None;
        }

        let pos_distance = distance.abs();
        let mut seg_gen =
            OffsetSegmentGenerator::new(self.precision_model, self.buf_params, pos_distance);
        if input_pts.len() <= 1 {
            self.compute_point_curve(input_pts.get_xyz(0), &mut seg_gen);
        } else if self.buf_params.is_single_sided() {
            let is_right_side = distance < 0.0;
            self.compute_single_sided_buffer_curve(input_pts, is_right_side, &mut seg_gen);
        } else {
            self.compute_line_buffer_curve(input_pts, &mut seg_gen);
        }

        Some(seg_gen.get_coordinates())
    }

    /// Computes a single-sided offset curve (GEOS extension used by
    /// `BufferBuilder::bufferLineSingleSided`) and appends it to `line_list`.
    pub fn get_single_sided_line_curve(
        &mut self,
        input_pts: &CoordinateSequence,
        distance: f64,
        line_list: &mut Vec<CoordinateSequence>,
        left_side: bool,
        right_side: bool,
    ) -> GeosResult<()> {
        // A zero or negative width buffer of a line/point is empty.
        if distance <= 0.0 {
            return Ok(());
        }

        if input_pts.len() < 2 {
            // No cap, so just return.
            return Ok(());
        }

        let dist_tol = self.simplify_tolerance(distance);
        let mut seg_gen =
            OffsetSegmentGenerator::new(self.precision_model, self.buf_params, distance);

        if left_side {
            let simp1 = BufferInputLineSimplifier::simplify(input_pts, dist_tol);
            if simp1.len() < 2 {
                return Err(GeosError::illegal_argument(
                    "Cannot get offset of single-vertex line",
                ));
            }
            let n1 = simp1.len() - 1;
            seg_gen.init_side_segments(simp1.get_xyz(0), simp1.get_xyz(1), Position::Left);
            seg_gen.add_first_segment();
            for i in 2..=n1 {
                seg_gen.add_next_segment(simp1.get_xyz(i), true);
            }
            seg_gen.add_last_segment();
        }

        if right_side {
            let simp2 = BufferInputLineSimplifier::simplify(input_pts, -dist_tol);
            if simp2.len() < 2 {
                return Err(GeosError::illegal_argument(
                    "Cannot get offset of single-vertex line",
                ));
            }
            let n2 = simp2.len() - 1;
            seg_gen.init_side_segments(simp2.get_xyz(n2), simp2.get_xyz(n2 - 1), Position::Left);
            seg_gen.add_first_segment();
            for i in (1..n2).rev() {
                seg_gen.add_next_segment(simp2.get_xyz(i - 1), true);
            }
            seg_gen.add_last_segment();
        }

        seg_gen.append_coordinates(line_list);
        Ok(())
    }

    /// Computes the raw offset curve for a ring on `side` at `distance` and pushes it onto `line_list`.
    pub fn get_ring_curve_into(
        &mut self,
        input_pts: &CoordinateSequence,
        side: Position,
        distance: f64,
        line_list: &mut Vec<CoordinateSequence>,
    ) {
        self.distance = distance;

        // Optimize creating ring for zero distance
        if distance == 0.0 {
            line_list.push(input_pts.clone());
            return;
        }

        if input_pts.len() <= 2 {
            self.get_line_curve_into(input_pts, distance, line_list);
            return;
        }

        let mut seg_gen =
            OffsetSegmentGenerator::new(self.precision_model, self.buf_params, distance.abs());
        self.compute_ring_buffer_curve(input_pts, side, &mut seg_gen);
        seg_gen.append_coordinates(line_list);
    }

    /// Computes the raw offset curve for a ring on `side` at `distance`, returning `None` if empty.
    pub fn get_ring_curve(
        &mut self,
        input_pts: &CoordinateSequence,
        side: Position,
        distance: f64,
    ) -> Option<CoordinateSequence> {
        self.distance = distance;
        if input_pts.len() <= 2 {
            return self.get_line_curve(input_pts, distance);
        }

        // Optimize creating ring for zero distance
        if distance == 0.0 {
            return Some(input_pts.clone());
        }

        let mut seg_gen =
            OffsetSegmentGenerator::new(self.precision_model, self.buf_params, distance.abs());
        self.compute_ring_buffer_curve(input_pts, side, &mut seg_gen);
        Some(seg_gen.get_coordinates())
    }

    /// Computes the single-sided buffer offset curve (including the original line) and pushes
    /// it onto `line_list`, matching `OffsetCurveBuilder::getOffsetCurve(..., lineList)`.
    pub fn get_offset_curve_into(
        &mut self,
        input_pts: &CoordinateSequence,
        distance: f64,
        line_list: &mut Vec<CoordinateSequence>,
    ) {
        self.distance = distance;

        // A zero width offset curve is empty
        if distance == 0.0 || input_pts.is_empty() {
            return;
        }
        let is_right_side = distance < 0.0;

        let pos_distance = distance.abs();
        let mut seg_gen =
            OffsetSegmentGenerator::new(self.precision_model, self.buf_params, pos_distance);
        if input_pts.len() <= 1 {
            self.compute_point_curve(input_pts.get_xyz(0), &mut seg_gen);
        } else {
            self.compute_single_sided_buffer_curve(input_pts, is_right_side, &mut seg_gen);
        }

        seg_gen.append_coordinates(line_list);

        // For right side, line is traversed in reverse direction, so reverse generated line
        if is_right_side {
            for cs in line_list.iter_mut() {
                cs.reverse();
            }
        }
    }

    /// Computes the raw one-sided offset curve (without the original line) used by `OffsetCurve`,
    /// returning `Ok(None)` when `distance == 0.0` or `input_pts` is empty.
    pub fn get_offset_curve(
        &mut self,
        input_pts: &CoordinateSequence,
        distance: f64,
    ) -> GeosResult<Option<CoordinateSequence>> {
        self.distance = distance;

        // A zero width offset curve is empty
        if distance == 0.0 || input_pts.is_empty() {
            return Ok(None);
        }

        let is_right_side = distance < 0.0;
        let pos_distance = distance.abs();
        let mut seg_gen =
            OffsetSegmentGenerator::new(self.precision_model, self.buf_params, pos_distance);
        if input_pts.len() <= 1 {
            self.compute_point_curve(input_pts.get_xyz(0), &mut seg_gen);
        } else {
            self.compute_offset_curve(input_pts, is_right_side, &mut seg_gen)?;
        }

        let mut curve_pts = seg_gen.get_coordinates();
        // For right side, line is traversed in reverse direction, so reverse generated line
        if is_right_side {
            curve_pts.reverse();
        }
        Ok(Some(curve_pts))
    }

    #[inline]
    fn simplify_tolerance(&self, buf_distance: f64) -> f64 {
        buf_distance / Self::SIMPLIFY_FACTOR
    }

    fn compute_offset_curve(
        &self,
        input_pts: &CoordinateSequence,
        is_right_side: bool,
        seg_gen: &mut OffsetSegmentGenerator,
    ) -> GeosResult<()> {
        let dist_tol = self.simplify_tolerance(self.distance.abs());

        if is_right_side {
            let simp2 = BufferInputLineSimplifier::simplify(input_pts, -dist_tol);
            if simp2.len() < 2 {
                return Err(GeosError::illegal_argument(
                    "Cannot get offset of single-vertex line",
                ));
            }
            let n2 = simp2.len() - 1;
            // Traversing in opposite order, so offset position is still LEFT
            seg_gen.init_side_segments(simp2.get_xyz(n2), simp2.get_xyz(n2 - 1), Position::Left);
            seg_gen.add_first_segment();
            for i in (1..n2).rev() {
                seg_gen.add_next_segment(simp2.get_xyz(i - 1), true);
            }
        } else {
            let simp1 = BufferInputLineSimplifier::simplify(input_pts, dist_tol);
            if simp1.len() < 2 {
                return Err(GeosError::illegal_argument(
                    "Cannot get offset of single-vertex line",
                ));
            }
            let n1 = simp1.len() - 1;
            seg_gen.init_side_segments(simp1.get_xyz(0), simp1.get_xyz(1), Position::Left);
            seg_gen.add_first_segment();
            for i in 2..=n1 {
                seg_gen.add_next_segment(simp1.get_xyz(i), true);
            }
        }
        seg_gen.add_last_segment();
        Ok(())
    }

    fn compute_point_curve(&self, pt: Coordinate, seg_gen: &mut OffsetSegmentGenerator) {
        match self.buf_params.end_cap_style() {
            EndCapStyle::CapRound => seg_gen.create_circle(pt, self.distance),
            EndCapStyle::CapSquare => seg_gen.create_square(pt, self.distance),
            EndCapStyle::CapFlat => {
                // Otherwise curve is empty (e.g. for a butt/flat cap)
            }
        }
    }

    fn compute_line_buffer_curve(
        &self,
        input_pts: &CoordinateSequence,
        seg_gen: &mut OffsetSegmentGenerator,
    ) {
        let dist_tol = self.simplify_tolerance(self.distance);

        // Compute points for left side of line
        let simp1 = BufferInputLineSimplifier::simplify(input_pts, dist_tol);
        if simp1.len() < 2 {
            if let Some(pt) = simp1.front_xyz() {
                self.compute_point_curve(pt, seg_gen);
            }
            return;
        }
        let n1 = simp1.len() - 1;
        seg_gen.init_side_segments(simp1.get_xyz(0), simp1.get_xyz(1), Position::Left);
        for i in 2..=n1 {
            seg_gen.add_next_segment(simp1.get_xyz(i), true);
        }
        seg_gen.add_last_segment();

        // Compute points for right side of line
        let simp2 = BufferInputLineSimplifier::simplify(input_pts, -dist_tol);
        if simp2.len() < 2 {
            return;
        }
        let n2 = simp2.len() - 1;

        // Add line cap for return of line
        seg_gen.add_line_end_cap(
            simp1.get_xyz(n1 - 1),
            simp1.get_xyz(n1),
            simp2.get_xyz(n2 - 1),
        );

        seg_gen.init_side_segments(simp2.get_xyz(n2), simp2.get_xyz(n2 - 1), Position::Left);
        for i in (1..n2).rev() {
            seg_gen.add_next_segment(simp2.get_xyz(i - 1), true);
        }
        seg_gen.add_last_segment();

        // Add line cap for start of line
        seg_gen.add_line_end_cap(simp2.get_xyz(1), simp2.get_xyz(0), simp1.get_xyz(1));

        seg_gen.close_ring();
    }

    fn compute_ring_buffer_curve(
        &self,
        input_pts: &CoordinateSequence,
        side: Position,
        seg_gen: &mut OffsetSegmentGenerator,
    ) {
        // Simplify input line to improve performance
        let mut dist_tol = self.simplify_tolerance(self.distance);
        // Ensure that correct side is simplified
        if side == Position::Right {
            dist_tol = -dist_tol;
        }
        let simp = BufferInputLineSimplifier::simplify(input_pts, dist_tol);
        if simp.len() < 2 {
            return;
        }

        let n = simp.len() - 1;
        seg_gen.init_side_segments(simp.get_xyz(n - 1), simp.get_xyz(0), side);
        for i in 1..=n {
            let add_start_point = i != 1;
            seg_gen.add_next_segment(simp.get_xyz(i), add_start_point);
        }
        seg_gen.close_ring();
    }

    fn compute_single_sided_buffer_curve(
        &self,
        input_pts: &CoordinateSequence,
        is_right_side: bool,
        seg_gen: &mut OffsetSegmentGenerator,
    ) {
        let dist_tol = self.simplify_tolerance(self.distance.abs());

        if is_right_side {
            // Add original line
            seg_gen.add_segments(input_pts, true);

            // Compute points for right side of line
            let simp2 = BufferInputLineSimplifier::simplify(input_pts, -dist_tol);
            if simp2.len() < 2 {
                return;
            }
            let n2 = simp2.len() - 1;
            seg_gen.init_side_segments(simp2.get_xyz(n2), simp2.get_xyz(n2 - 1), Position::Left);
            seg_gen.add_first_segment();
            for i in (1..n2).rev() {
                seg_gen.add_next_segment(simp2.get_xyz(i - 1), true);
            }
        } else {
            // Add original line in reverse
            seg_gen.add_segments(input_pts, false);

            // Compute points for left side of line
            let simp1 = BufferInputLineSimplifier::simplify(input_pts, dist_tol);
            if simp1.len() < 2 {
                return;
            }
            let n1 = simp1.len() - 1;
            seg_gen.init_side_segments(simp1.get_xyz(0), simp1.get_xyz(1), Position::Left);
            seg_gen.add_first_segment();
            for i in 2..=n1 {
                seg_gen.add_next_segment(simp1.get_xyz(i), true);
            }
        }

        seg_gen.add_last_segment();
        seg_gen.close_ring();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::buffer::parameters::JoinStyle;
    use crate::core::{CoordinateXY, Envelope};

    #[test]
    fn line_offset_empty_rules() {
        let b = OffsetCurveBuilder::new(PrecisionModel::floating(), BufferParameters::new());
        assert!(b.is_line_offset_empty(0.0));
        assert!(b.is_line_offset_empty(-1.0));
        assert!(!b.is_line_offset_empty(1.0));

        let mut ss_params = BufferParameters::new();
        ss_params.set_single_sided(true);
        let b_ss = OffsetCurveBuilder::new(PrecisionModel::floating(), ss_params);
        assert!(b_ss.is_line_offset_empty(0.0));
        assert!(!b_ss.is_line_offset_empty(-1.0));
        assert!(!b_ss.is_line_offset_empty(1.0));
    }

    #[test]
    fn line_curve_flat_and_square_caps() {
        let line = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
        ]);

        let flat_params = BufferParameters::with_quadrant_segments_and_cap(8, EndCapStyle::CapFlat);
        let mut ocb = OffsetCurveBuilder::new(PrecisionModel::floating(), flat_params);
        let curve = ocb.get_line_curve(&line, 2.0).unwrap();
        assert_eq!(curve.len(), 5);
        assert_eq!(curve.get_xy(0), curve.get_xy(curve.len() - 1));
        let mut env = Envelope::new();
        for c in curve.iter_xy() {
            env.expand_to_include_coord(&c);
        }
        assert_eq!(env, Envelope::from_xy(0.0, 10.0, -2.0, 2.0));

        let sq_params = BufferParameters::with_quadrant_segments_and_cap(8, EndCapStyle::CapSquare);
        let mut ocb_sq = OffsetCurveBuilder::new(PrecisionModel::floating(), sq_params);
        let sq_curve = ocb_sq.get_line_curve(&line, 2.0).unwrap();
        let mut sq_env = Envelope::new();
        for c in sq_curve.iter_xy() {
            sq_env.expand_to_include_coord(&c);
        }
        assert_eq!(sq_env, Envelope::from_xy(-2.0, 12.0, -2.0, 2.0));
    }

    #[test]
    fn ring_curve_zero_and_positive_distance() {
        // CW square (0,0)-(0,10)-(10,10)-(10,0)-(0,0)
        let ring = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(0.0, 10.0),
            CoordinateXY::new(10.0, 10.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(0.0, 0.0),
        ]);
        let params =
            BufferParameters::with_params(8, EndCapStyle::CapRound, JoinStyle::JoinMitre, 5.0);
        let mut ocb = OffsetCurveBuilder::new(PrecisionModel::floating(), params);

        let zero = ocb.get_ring_curve(&ring, Position::Left, 0.0).unwrap();
        assert!(zero.equals_2d(&ring));

        // Expanding CW square on LEFT by 2 with mitre joins => [-2, 12] x [-2, 12]
        let expanded = ocb.get_ring_curve(&ring, Position::Left, 2.0).unwrap();
        let mut env = Envelope::new();
        for c in expanded.iter_xy() {
            env.expand_to_include_coord(&c);
        }
        assert!((env.min_x() - (-2.0)).abs() < 1e-12);
        assert!((env.max_x() - 12.0).abs() < 1e-12);
        assert!((env.min_y() - (-2.0)).abs() < 1e-12);
        assert!((env.max_y() - 12.0).abs() < 1e-12);

        // Eroding CW square on RIGHT by 2 => [2, 8] x [2, 8]
        let eroded = ocb.get_ring_curve(&ring, Position::Right, 2.0).unwrap();
        let mut env_e = Envelope::new();
        for c in eroded.iter_xy() {
            env_e.expand_to_include_coord(&c);
        }
        assert!((env_e.min_x() - 2.0).abs() < 1e-12);
        assert!((env_e.max_x() - 8.0).abs() < 1e-12);
        assert!((env_e.min_y() - 2.0).abs() < 1e-12);
        assert!((env_e.max_y() - 8.0).abs() < 1e-12);
    }

    #[test]
    fn offset_curve_left_right_and_single_vertex_error() {
        let line = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
        ]);
        let mut ocb = OffsetCurveBuilder::new(PrecisionModel::floating(), BufferParameters::new());

        assert!(ocb.get_offset_curve(&line, 0.0).unwrap().is_none());

        let left = ocb.get_offset_curve(&line, 3.0).unwrap().unwrap();
        assert_eq!(left.get_xy(0), CoordinateXY::new(0.0, 3.0));
        assert_eq!(left.get_xy(1), CoordinateXY::new(10.0, 3.0));

        // Negative distance offsets to right and reverses so direction matches input (0 -> 10)
        let right = ocb.get_offset_curve(&line, -3.0).unwrap().unwrap();
        // Last two before closing (reversed from closing ring): starts at (0,-3) or closes back
        assert!(right.iter_xy().any(|c| c == CoordinateXY::new(0.0, -3.0)));
        assert!(right.iter_xy().any(|c| c == CoordinateXY::new(10.0, -3.0)));

        // Repeated identical points collapse to 1 vertex => IllegalArgument error
        let collapsed = CoordinateSequence::from_xy(&[
            CoordinateXY::new(5.0, 5.0),
            CoordinateXY::new(5.0, 5.0),
        ]);
        assert!(ocb.get_offset_curve(&collapsed, 1.0).is_err());

        let mut list = Vec::new();
        assert!(ocb
            .get_single_sided_line_curve(&collapsed, 1.0, &mut list, true, false)
            .is_err());
    }

    #[test]
    fn single_sided_buffer_curve_left_and_right() {
        let line = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
        ]);
        let mut params = BufferParameters::new();
        params.set_single_sided(true);
        let mut ocb = OffsetCurveBuilder::new(PrecisionModel::floating(), params);

        let left = ocb.get_line_curve(&line, 2.0).unwrap();
        let mut env_l = Envelope::new();
        for c in left.iter_xy() {
            env_l.expand_to_include_coord(&c);
        }
        assert_eq!(env_l, Envelope::from_xy(0.0, 10.0, 0.0, 2.0));

        let right = ocb.get_line_curve(&line, -2.0).unwrap();
        let mut env_r = Envelope::new();
        for c in right.iter_xy() {
            env_r.expand_to_include_coord(&c);
        }
        assert_eq!(env_r, Envelope::from_xy(0.0, 10.0, -2.0, 0.0));
    }
}
