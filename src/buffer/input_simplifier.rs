//! Buffer input line simplifier (`geos::operation::buffer::BufferInputLineSimplifier`) matching
//! GEOS 3.15.1 (`include/geos/operation/buffer/BufferInputLineSimplifier.h`,
//! `src/operation/buffer/BufferInputLineSimplifier.cpp`).

use crate::core::{CoordinateSequence, CoordinateXY, Distance, Orientation};

/// Simplifies a buffer input line to remove concavities with shallow depth.
///
/// Affects inside (concave or inward) corners only while preserving convex (outward)
/// corners and the start segment so that end caps and buffer distances remain faithful.
pub struct BufferInputLineSimplifier<'a> {
    input_line: &'a CoordinateSequence,
    distance_tol: f64,
    is_deleted: Vec<u8>,
    angle_orientation: i32,
}

impl<'a> BufferInputLineSimplifier<'a> {
    const NUM_PTS_TO_CHECK: usize = 10;
    const INIT: u8 = 0;
    const DELETE: u8 = 1;

    /// Simplifies `input_line` using `distance_tol`.
    ///
    /// If `distance_tol` is positive, concavities on the LEFT side of the line are simplified.
    /// If `distance_tol` is negative, concavities on the RIGHT side of the line are simplified.
    pub fn simplify(input_line: &CoordinateSequence, distance_tol: f64) -> CoordinateSequence {
        let mut simp = BufferInputLineSimplifier::new(input_line);
        simp.simplify_with_tolerance(distance_tol)
    }

    /// Creates a new simplifier operating on `input_line`.
    #[inline]
    pub fn new(input_line: &'a CoordinateSequence) -> Self {
        Self {
            input_line,
            distance_tol: 0.0,
            is_deleted: Vec::new(),
            angle_orientation: Orientation::COUNTERCLOCKWISE,
        }
    }

    /// Simplifies the input coordinate sequence with the supplied `distance_tol`.
    ///
    /// Positive `distance_tol` simplifies concavities on the LEFT side;
    /// negative `distance_tol` simplifies concavities on the RIGHT side.
    pub fn simplify_with_tolerance(&mut self, distance_tol: f64) -> CoordinateSequence {
        self.distance_tol = distance_tol.abs();
        self.angle_orientation = if distance_tol < 0.0 {
            Orientation::CLOCKWISE
        } else {
            Orientation::COUNTERCLOCKWISE
        };

        self.is_deleted.clear();
        self.is_deleted.resize(self.input_line.len(), Self::INIT);

        while self.delete_shallow_concavities() {}

        self.collapse_line()
    }

    /// Uses a sliding window containing 3 vertices to detect shallow concave angles
    /// whose middle vertex can be deleted.
    fn delete_shallow_concavities(&mut self) -> bool {
        // Do not simplify end line segments of the line string.
        // This ensures that end caps are generated consistently.
        let mut index = 1usize;

        let mut mid_index = self.find_next_non_deleted_index(index);
        let mut last_index = self.find_next_non_deleted_index(mid_index);

        let mut is_changed = false;
        let len = self.input_line.len();
        while last_index < len {
            let mut is_middle_vertex_deleted = false;
            if self.is_deletable(index, mid_index, last_index, self.distance_tol) {
                self.is_deleted[mid_index] = Self::DELETE;
                is_middle_vertex_deleted = true;
                is_changed = true;
            }

            // Move simplification window forward
            if is_middle_vertex_deleted {
                index = last_index;
            } else {
                index = mid_index;
            }

            mid_index = self.find_next_non_deleted_index(index);
            last_index = self.find_next_non_deleted_index(mid_index);
        }
        is_changed
    }

    /// Finds the next non-deleted index after `index`, or `input_line.len()` if none.
    #[inline]
    fn find_next_non_deleted_index(&self, index: usize) -> usize {
        let mut next = index + 1;
        let len = self.input_line.len();
        while next < len && self.is_deleted[next] == Self::DELETE {
            next += 1;
        }
        next
    }

    fn collapse_line(&self) -> CoordinateSequence {
        let mut coord_list = CoordinateSequence::new();
        for i in 0..self.input_line.len() {
            if self.is_deleted[i] != Self::DELETE {
                coord_list.push_unique(self.input_line.get_xyz(i), false);
            }
        }
        coord_list
    }

    fn is_deletable(&self, i0: usize, i1: usize, i2: usize, distance_tol: f64) -> bool {
        let p0 = self.input_line.get_xy(i0);
        let p1 = self.input_line.get_xy(i1);
        let p2 = self.input_line.get_xy(i2);

        if !self.is_concave(&p0, &p1, &p2) {
            return false;
        }
        if !Self::is_shallow(&p0, &p1, &p2, distance_tol) {
            return false;
        }

        // Matches GEOS 3.15.1 / JTS-1.12 verbatim: passes (p0, p1, i0, i2, distance_tol).
        self.is_shallow_sampled(&p0, &p1, i0, i2, distance_tol)
    }

    fn is_shallow_sampled(
        &self,
        p0: &CoordinateXY,
        p2: &CoordinateXY,
        i0: usize,
        i2: usize,
        distance_tol: f64,
    ) -> bool {
        let mut inc = (i2 - i0) / Self::NUM_PTS_TO_CHECK;
        if inc == 0 {
            inc = 1;
        }

        let mut i = i0;
        while i < i2 {
            let pt = self.input_line.get_xy(i);
            if !Self::is_shallow(p0, p2, &pt, distance_tol) {
                return false;
            }
            i += inc;
        }
        true
    }

    #[inline]
    fn is_shallow(
        p0: &CoordinateXY,
        p1: &CoordinateXY,
        p2: &CoordinateXY,
        distance_tol: f64,
    ) -> bool {
        let dist = Distance::point_to_segment(p1, p0, p2);
        dist < distance_tol
    }

    #[inline]
    fn is_concave(&self, p0: &CoordinateXY, p1: &CoordinateXY, p2: &CoordinateXY) -> bool {
        let orientation = Orientation::index(p0, p1, p2);
        orientation == self.angle_orientation
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_and_short_lines_are_safe() {
        let empty = CoordinateSequence::xy(0);
        assert_eq!(BufferInputLineSimplifier::simplify(&empty, 1.0).len(), 0);

        let one = CoordinateSequence::from_xy(&[CoordinateXY::new(1.0, 2.0)]);
        assert_eq!(BufferInputLineSimplifier::simplify(&one, 1.0).len(), 1);

        let two = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
        ]);
        assert_eq!(BufferInputLineSimplifier::simplify(&two, 1.0).len(), 2);

        let three = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(5.0, 0.1),
            CoordinateXY::new(10.0, 0.0),
        ]);
        // Start segment (0-1) is never simplified, so 3-point line stays 3 points
        assert_eq!(BufferInputLineSimplifier::simplify(&three, 1.0).len(), 3);
    }

    #[test]
    fn simplifies_shallow_left_concavity_only() {
        // p0->p1 is preserved; p1(1,0) -> p2(1.2,-0.1) -> p3(10,0) turns CCW (concave on LEFT)
        // and has p2 within distance_tol of p1 (matching GEOS 3.15.1 isShallowSampled semantics)
        let seq = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(1.2, -0.1),
            CoordinateXY::new(10.0, 0.0),
        ]);

        // Positive tolerance simplifies LEFT (CCW) concavities
        let simp_left = BufferInputLineSimplifier::simplify(&seq, 0.5);
        assert_eq!(simp_left.len(), 3);
        assert_eq!(simp_left.get_xy(0), CoordinateXY::new(0.0, 0.0));
        assert_eq!(simp_left.get_xy(1), CoordinateXY::new(1.0, 0.0));
        assert_eq!(simp_left.get_xy(2), CoordinateXY::new(10.0, 0.0));

        // Negative tolerance simplifies RIGHT (CW) concavities, so this CCW corner is preserved
        let simp_right = BufferInputLineSimplifier::simplify(&seq, -0.5);
        assert_eq!(simp_right.len(), 4);

        // Tighter tolerance preserves vertex because distance ~0.099 >= 0.05
        let simp_tight = BufferInputLineSimplifier::simplify(&seq, 0.05);
        assert_eq!(simp_tight.len(), 4);

        // Matches GEOS 3.15.1 isShallowSampled(p0, p1, i0, i2, tol): distant p1 is kept
        let far_mid = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(5.0, -0.1),
            CoordinateXY::new(10.0, 0.0),
        ]);
        assert_eq!(BufferInputLineSimplifier::simplify(&far_mid, 0.5).len(), 4);
    }

    #[test]
    fn simplifies_shallow_right_concavity_with_negative_tolerance() {
        // p1(1,0) -> p2(1.2,0.1) -> p3(10,0) turns CW (concave on RIGHT)
        let seq = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(1.2, 0.1),
            CoordinateXY::new(10.0, 0.0),
        ]);

        let simp_right = BufferInputLineSimplifier::simplify(&seq, -0.5);
        assert_eq!(simp_right.len(), 3);

        let simp_left = BufferInputLineSimplifier::simplify(&seq, 0.5);
        assert_eq!(simp_left.len(), 4);
    }

    #[test]
    fn collapses_consecutive_duplicate_points() {
        let seq = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(5.0, 0.0),
        ]);
        let simp = BufferInputLineSimplifier::simplify(&seq, 0.1);
        assert_eq!(simp.len(), 2);
        assert!(!simp.has_z());
    }
}
