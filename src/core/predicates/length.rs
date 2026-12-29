//! Line length calculation matching GEOS 3.15.1
//! (`include/geos/algorithm/Length.h` and `src/algorithm/Length.cpp`).

use crate::core::coord::Coord;
use crate::core::coord_seq::CoordinateSequence;

/// Functions for computing the 2D Euclidean length of coordinate sequences
/// (`geos::algorithm::Length`).
pub struct Length;

impl Length {
    /// Computes the 2D Euclidean length of a linestring specified by `pts`
    /// (`Length::ofLine(const CoordinateSequence*)`).
    pub fn of_line(pts: &CoordinateSequence) -> f64 {
        let n = pts.len();
        if n <= 1 {
            return 0.0;
        }

        let mut len = 0.0;
        for i in 1..n {
            let dx = pts.get_x(i) - pts.get_x(i - 1);
            let dy = pts.get_y(i) - pts.get_y(i - 1);
            len += (dx * dx + dy * dy).sqrt();
        }
        len
    }

    /// Computes the 2D Euclidean length of a linestring specified by a coordinate slice
    /// (`Length::ofLine(const std::vector<CoordinateXY>&)`).
    pub fn of_line_slice<C: Coord>(pts: &[C]) -> f64 {
        if pts.len() < 2 {
            return 0.0;
        }

        let mut len = 0.0;
        for i in 1..pts.len() {
            let dx = pts[i].x() - pts[i - 1].x();
            let dy = pts[i].y() - pts[i - 1].y();
            len += (dx * dx + dy * dy).sqrt();
        }
        len
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::coord::{Coordinate, CoordinateXY};

    #[test]
    fn length_of_line_sequence_and_slice() {
        assert_eq!(Length::of_line(&CoordinateSequence::xy(0)), 0.0);
        assert_eq!(
            Length::of_line(&CoordinateSequence::from_xy(&[CoordinateXY::new(1.0, 2.0)])),
            0.0
        );
        assert_eq!(Length::of_line_slice::<CoordinateXY>(&[]), 0.0);
        assert_eq!(Length::of_line_slice(&[CoordinateXY::new(1.0, 2.0)]), 0.0);

        let pts = [
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(3.0, 4.0),
            CoordinateXY::new(3.0, 14.0),
        ];
        let seq = CoordinateSequence::from_xy(&pts);
        assert!((Length::of_line(&seq) - 15.0).abs() < 1e-12);
        assert!((Length::of_line_slice(&pts) - 15.0).abs() < 1e-12);

        // Z ordinates are ignored in 2D planar length
        let pts_z = [
            Coordinate::new_xyz(0.0, 0.0, 0.0),
            Coordinate::new_xyz(3.0, 4.0, 100.0),
        ];
        assert!((Length::of_line_slice(&pts_z) - 5.0).abs() < 1e-12);
    }
}
