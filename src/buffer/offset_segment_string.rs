//! Dynamic list of vertices in a constructed offset curve
//! (`geos::operation::buffer::OffsetSegmentString`) matching GEOS 3.15.1
//! (`include/geos/operation/buffer/OffsetSegmentString.h`).

use std::fmt;

use crate::core::{Coordinate, CoordinateSequence, PrecisionModel};

/// A dynamic list of the vertices in a constructed offset curve.
///
/// Automatically rounds inserted points to a [`PrecisionModel`] and removes adjacent
/// vertices that are closer than `minimum_vertex_distance`.
#[derive(Debug, Clone)]
pub struct OffsetSegmentString {
    pt_list: CoordinateSequence,
    precision_model: Option<PrecisionModel>,
    minimum_vertex_distance: f64,
}

impl Default for OffsetSegmentString {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl OffsetSegmentString {
    /// Creates an empty `OffsetSegmentString`.
    #[inline]
    pub fn new() -> Self {
        Self {
            pt_list: CoordinateSequence::new(),
            precision_model: None,
            minimum_vertex_distance: 0.0,
        }
    }

    /// Clears all vertices and resets precision model and minimum vertex distance.
    #[inline]
    pub fn reset(&mut self) {
        self.pt_list.clear();
        self.precision_model = None;
        self.minimum_vertex_distance = 0.0;
    }

    /// Sets the [`PrecisionModel`] used to round added vertices.
    #[inline]
    pub fn set_precision_model(&mut self, precision_model: PrecisionModel) {
        self.precision_model = Some(precision_model);
    }

    /// Sets the distance below which adjacent vertices are treated as redundant.
    #[inline]
    pub fn set_minimum_vertex_distance(&mut self, min_vertex_distance: f64) {
        self.minimum_vertex_distance = min_vertex_distance;
    }

    /// Tests whether `pt` is redundant relative to the previous point in the list.
    #[inline]
    fn is_redundant(&self, pt: &Coordinate) -> bool {
        if let Some(last_pt) = self.pt_list.back_xy() {
            let pt_dist = pt.distance(&last_pt);
            if pt_dist < self.minimum_vertex_distance {
                return true;
            }
        }
        false
    }

    /// Rounds `pt` to the configured [`PrecisionModel`] and appends it unless redundant.
    #[inline]
    pub fn add_pt(&mut self, mut pt: Coordinate) {
        if let Some(pm) = &self.precision_model {
            pm.make_precise_coord(&mut pt);
        }
        if self.is_redundant(&pt) {
            return;
        }
        self.pt_list.push(pt);
    }

    /// Appends all points from `pts` in forward (`is_forward == true`) or reverse order.
    pub fn add_pts(&mut self, pts: &CoordinateSequence, is_forward: bool) {
        if is_forward {
            for i in 0..pts.len() {
                self.add_pt(pts.get_xyz(i));
            }
        } else {
            for i in (0..pts.len()).rev() {
                self.add_pt(pts.get_xyz(i));
            }
        }
    }

    /// Closes the vertex list into a ring by repeating the start point if not already closed.
    pub fn close_ring(&mut self) {
        if self.pt_list.is_empty() {
            return;
        }
        let start_pt = self.pt_list.get_xyz(0);
        let last_pt = self.pt_list.get_xyz(self.pt_list.len() - 1);
        if start_pt.equals_2d(&last_pt) {
            return;
        }
        self.pt_list.push(start_pt);
    }

    /// Closes the ring and takes ownership of the constructed [`CoordinateSequence`],
    /// leaving this `OffsetSegmentString` empty.
    #[inline]
    pub fn get_coordinates(&mut self) -> CoordinateSequence {
        self.close_ring();
        std::mem::take(&mut self.pt_list)
    }

    /// Returns the number of vertices currently stored.
    #[inline]
    pub fn len(&self) -> usize {
        self.pt_list.len()
    }

    /// Returns `true` if no vertices are currently stored.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.pt_list.is_empty()
    }
}

impl fmt::Display for OffsetSegmentString {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.pt_list)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;

    #[test]
    fn rounds_filters_redundant_and_closes_ring() {
        let mut oss = OffsetSegmentString::new();
        oss.set_precision_model(PrecisionModel::fixed(10.0));
        oss.set_minimum_vertex_distance(0.25);

        oss.add_pt(Coordinate::new(0.01, 0.02));
        // Rounds to (0.1, 0.0): distance 0.1 < 0.25 => skipped
        oss.add_pt(Coordinate::new(0.09, 0.0));
        oss.add_pt(Coordinate::new(1.04, 0.0));
        oss.add_pt(Coordinate::new(1.0, 1.04));

        assert_eq!(oss.len(), 3);
        let seq = oss.get_coordinates();
        assert_eq!(seq.len(), 4);
        assert_eq!(seq.get_xy(0), CoordinateXY::new(0.0, 0.0));
        assert_eq!(seq.get_xy(1), CoordinateXY::new(1.0, 0.0));
        assert_eq!(seq.get_xy(2), CoordinateXY::new(1.0, 1.0));
        assert_eq!(seq.get_xy(3), CoordinateXY::new(0.0, 0.0));
        assert!(oss.is_empty());
    }

    #[test]
    fn add_pts_forward_and_reverse() {
        let input = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(2.0, 0.0),
            CoordinateXY::new(2.0, 2.0),
        ]);
        let mut oss = OffsetSegmentString::new();
        oss.set_precision_model(PrecisionModel::floating());
        oss.set_minimum_vertex_distance(1e-6);
        oss.add_pts(&input, false);
        assert_eq!(oss.len(), 3);
        let seq = oss.get_coordinates();
        assert_eq!(seq.get_xy(0), CoordinateXY::new(2.0, 2.0));
        assert_eq!(seq.get_xy(1), CoordinateXY::new(2.0, 0.0));
        assert_eq!(seq.get_xy(2), CoordinateXY::new(0.0, 0.0));
        assert_eq!(seq.get_xy(3), CoordinateXY::new(2.0, 2.0));
    }
}
