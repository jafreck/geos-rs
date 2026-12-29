//! Ring and closed-curve area calculation (`geos::algorithm::Area`) matching GEOS 3.15.1
//! (`include/geos/algorithm/Area.h` and `src/algorithm/Area.cpp`).

use crate::core::{Coord, CoordinateSequence, GeosResult};
use crate::geom::{closed_curve_area, Curve, CurveRef};

/// Computes unsigned and signed planar areas of linear rings and closed curves
/// (`geos::algorithm::Area`).
pub struct Area;

impl Area {
    /// Computes the exact unsigned 2D area enclosed by a closed [`CurveRef`]
    /// (`LineString`, `LinearRing`, `CircularString`, or `CompoundCurve`)
    /// (`Area::ofClosedCurve`).
    ///
    /// Returns [`crate::core::GeosError::IllegalArgument`] if `ring` is not closed.
    #[inline]
    pub fn of_closed_curve(ring: CurveRef<'_>) -> GeosResult<f64> {
        closed_curve_area(ring)
    }

    /// Computes the exact unsigned 2D area enclosed by an owned closed [`Curve`].
    #[inline]
    pub fn of_closed_curve_owned(ring: &Curve) -> GeosResult<f64> {
        closed_curve_area(ring.as_ref())
    }

    /// Computes the unsigned 2D area for a ring represented by a [`CoordinateSequence`]
    /// (`Area::ofRing(const CoordinateSequence*)`).
    #[inline]
    pub fn of_ring(ring: &CoordinateSequence) -> f64 {
        Self::of_ring_signed(ring).abs()
    }

    /// Computes the unsigned 2D area for a ring represented by a coordinate slice
    /// (`Area::ofRing(const std::vector<Coordinate>&)` / `CoordinateXY`).
    #[inline]
    pub fn of_ring_coords<C: Coord>(ring: &[C]) -> f64 {
        Self::of_ring_signed_coords(ring).abs()
    }

    /// Computes the signed 2D area for a ring represented by a [`CoordinateSequence`]
    /// (`Area::ofRingSigned(const CoordinateSequence*)`).
    ///
    /// Positive if oriented clockwise (CW), negative if oriented counter-clockwise (CCW),
    /// and `0.0` if degenerate or flat.
    pub fn of_ring_signed(ring: &CoordinateSequence) -> f64 {
        let n = ring.len();
        if n < 3 {
            return 0.0;
        }
        // Shoelace formula shifted by x0 for floating-point stability
        let mut p1 = ring.get_xy(0);
        let mut p2 = ring.get_xy(1);
        let x0 = p1.x;
        p2.x -= x0;
        let mut sum = 0.0;
        for i in 1..(n - 1) {
            let p0_y = p1.y;
            p1.x = p2.x;
            p1.y = p2.y;
            p2 = ring.get_xy(i + 1);
            p2.x -= x0;
            sum += p1.x * (p0_y - p2.y);
        }
        sum / 2.0
    }

    /// Computes the signed 2D area for a ring represented by a coordinate slice
    /// (`Area::ofRingSigned(const std::vector<Coordinate>&)`).
    ///
    /// Positive if oriented clockwise (CW), negative if oriented counter-clockwise (CCW),
    /// and `0.0` if degenerate or flat.
    pub fn of_ring_signed_coords<C: Coord>(ring: &[C]) -> f64 {
        let rlen = ring.len();
        if rlen < 3 {
            return 0.0;
        }
        let mut sum = 0.0;
        let x0 = ring[0].x();
        for i in 1..(rlen - 1) {
            let x = ring[i].x() - x0;
            let y1 = ring[i + 1].y();
            let y2 = ring[i - 1].y();
            sum += x * (y2 - y1);
        }
        sum / 2.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::constants::MATH_PI;
    use crate::core::{Coordinate, CoordinateXY};
    use crate::geom::{CurveBuilder, GeometryFactory};

    #[test]
    fn linear_ring_signed_and_unsigned_areas() {
        // CW square [0,4] x [0,3] -> signed area = +12.0
        let cw_coords = [
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(0.0, 3.0),
            CoordinateXY::new(4.0, 3.0),
            CoordinateXY::new(4.0, 0.0),
            CoordinateXY::new(0.0, 0.0),
        ];
        let cw_seq = CoordinateSequence::from_xy(&cw_coords);
        assert_eq!(Area::of_ring_signed(&cw_seq), 12.0);
        assert_eq!(Area::of_ring(&cw_seq), 12.0);
        assert_eq!(Area::of_ring_signed_coords(&cw_coords), 12.0);
        assert_eq!(Area::of_ring_coords(&cw_coords), 12.0);

        // CCW square -> signed area = -12.0
        let mut ccw_coords = cw_coords;
        ccw_coords.reverse();
        let ccw_seq = CoordinateSequence::from_xy(&ccw_coords);
        assert_eq!(Area::of_ring_signed(&ccw_seq), -12.0);
        assert_eq!(Area::of_ring(&ccw_seq), 12.0);

        // Coordinate (XYZ) slice with large X shift
        let shifted = [
            Coordinate::new_xyz(1e7, 0.0, 5.0),
            Coordinate::new_xyz(1e7, 2.0, 5.0),
            Coordinate::new_xyz(1e7 + 5.0, 2.0, 5.0),
            Coordinate::new_xyz(1e7 + 5.0, 0.0, 5.0),
            Coordinate::new_xyz(1e7, 0.0, 5.0),
        ];
        assert!((Area::of_ring_signed_coords(&shifted) - 10.0).abs() < 1e-12);

        // Degenerate / too few points
        assert_eq!(Area::of_ring(&CoordinateSequence::xy(0)), 0.0);
        assert_eq!(
            Area::of_ring_coords(&[CoordinateXY::new(0.0, 0.0), CoordinateXY::new(1.0, 1.0)]),
            0.0
        );
        assert_eq!(
            Area::of_ring_coords(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 5.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]),
            0.0
        );
    }

    #[test]
    fn closed_curve_area_for_circle_d_shape_and_open_curve_error() {
        let gf = GeometryFactory::new();

        // Complete circle radius 2 -> area = 4*pi
        let circle = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(4.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let a = Area::of_closed_curve(CurveRef::CircularString(&circle)).unwrap();
        assert!((a - 4.0 * MATH_PI).abs() < 1e-12);

        // CompoundCurve D-shape: semicircle radius 1 + closing diameter -> area = pi/2
        let mut cb = CurveBuilder::new(gf, false, false);
        cb.add_sequence(
            &CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 2.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(0.0, 0.0),
            ]),
            true,
        );
        cb.close_ring();
        let d_curve = cb.into_geometry().unwrap();
        assert!((Area::of_closed_curve_owned(&d_curve).unwrap() - MATH_PI / 2.0).abs() < 1e-12);

        // Open curve fails cleanly
        let open = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap();
        assert!(Area::of_closed_curve(CurveRef::LineString(&open)).is_err());
    }
}
