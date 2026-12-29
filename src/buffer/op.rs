//! High-level buffer operation with precision-reduction and snap-rounding fallbacks
//! (`geos::operation::buffer::BufferOp`) matching GEOS 3.15.1
//! (`include/geos/operation/buffer/BufferOp.h`, `src/operation/buffer/BufferOp.cpp`).

use crate::core::{GeosError, GeosResult, PrecisionModel, PrecisionModelType};
use crate::geom::{Geometry, GeometryRef, Polygon};
use crate::noding::{ScaledNoder, SnapRoundingNoder};

use crate::buffer::builder::BufferBuilder;
use crate::buffer::parameters::{BufferParameters, EndCapStyle, JoinStyle};

/// Computes the buffer of a [`Geometry`] for positive, zero, and negative distances,
/// automatically falling back to reduced-precision snap rounding on topology exceptions
/// (`geos::operation::buffer::BufferOp`).
pub struct BufferOp<'a> {
    arg_geom: GeometryRef<'a>,
    save_exception: Option<GeosError>,
    distance: f64,
    buf_params: BufferParameters,
    result_geometry: Option<Geometry>,
    is_invert_orientation: bool,
}

impl<'a> BufferOp<'a> {
    /// Maximum precision digits leaving computational headroom below double precision (16).
    const MAX_PRECISION_DIGITS: i32 = 12;

    /// Minimum precision digits tried before bailing (matches GEOS ticket #605).
    const MIN_PRECISION_DIGITS: i32 = 6;

    /// Round line buffer end cap style (`BufferOp::CAP_ROUND`).
    pub const CAP_ROUND: EndCapStyle = EndCapStyle::CapRound;

    /// Flat (butt) line buffer end cap style (`BufferOp::CAP_BUTT`).
    pub const CAP_BUTT: EndCapStyle = EndCapStyle::CapFlat;

    /// Square line buffer end cap style (`BufferOp::CAP_SQUARE`).
    pub const CAP_SQUARE: EndCapStyle = EndCapStyle::CapSquare;

    /// Computes the buffer of `g` at `distance` using default [`BufferParameters`].
    pub fn buffer_op(g: &Geometry, distance: f64) -> GeosResult<Geometry> {
        let mut op = BufferOp::new(g);
        op.get_result_geometry(distance)
    }

    /// Computes the buffer of `g` at `distance` with custom `quadrant_segments` and
    /// `end_cap_style` (`BufferOp::bufferOp(g, dist, quadrantSegments, endCapStyle)`).
    pub fn buffer_op_with_quad_segs(
        g: &Geometry,
        distance: f64,
        quadrant_segments: i32,
        end_cap_style: EndCapStyle,
    ) -> GeosResult<Geometry> {
        let mut op = BufferOp::new(g);
        op.set_quadrant_segments(quadrant_segments);
        op.set_end_cap_style(end_cap_style);
        op.get_result_geometry(distance)
    }

    /// Computes the buffer of `g` at `distance` with explicit [`BufferParameters`]
    /// (`BufferOp::bufferOp(g, dist, bufParms)`).
    pub fn buffer_op_with_params(
        g: &Geometry,
        distance: f64,
        params: BufferParameters,
    ) -> GeosResult<Geometry> {
        let mut op = BufferOp::with_params(g, params);
        op.get_result_geometry(distance)
    }

    /// Initializes a `BufferOp` for `g` with default [`BufferParameters`].
    #[inline]
    pub const fn new(g: &'a Geometry) -> Self {
        Self::from_ref(g.as_ref(), BufferParameters::new())
    }

    /// Initializes a `BufferOp` for `g` with the given `params`.
    #[inline]
    pub const fn with_params(g: &'a Geometry, params: BufferParameters) -> Self {
        Self::from_ref(g.as_ref(), params)
    }

    /// Initializes a `BufferOp` from a borrowed [`GeometryRef`] and `params`.
    #[inline]
    pub const fn from_ref(g: GeometryRef<'a>, params: BufferParameters) -> Self {
        Self {
            arg_geom: g,
            save_exception: None,
            distance: 0.0,
            buf_params: params,
            result_geometry: None,
            is_invert_orientation: false,
        }
    }

    /// Specifies the end cap style of the generated buffer (`BufferOp::setEndCapStyle`).
    #[inline]
    pub fn set_end_cap_style(&mut self, style: EndCapStyle) {
        self.buf_params.set_end_cap_style(style);
    }

    /// Sets the number of segments used to approximate a quarter-circle fillet
    /// (`BufferOp::setQuadrantSegments`).
    #[inline]
    pub fn set_quadrant_segments(&mut self, quadrant_segments: i32) {
        self.buf_params.set_quadrant_segments(quadrant_segments);
    }

    /// Sets the join style for outside corners.
    #[inline]
    pub fn set_join_style(&mut self, style: JoinStyle) {
        self.buf_params.set_join_style(style);
    }

    /// Sets the mitre ratio limit for sharp corners.
    #[inline]
    pub fn set_mitre_limit(&mut self, limit: f64) {
        self.buf_params.set_mitre_limit(limit);
    }

    /// Sets whether the computed buffer should be single-sided (`BufferOp::setSingleSided`).
    #[inline]
    pub fn set_single_sided(&mut self, is_single_sided: bool) {
        self.buf_params.set_single_sided(is_single_sided);
    }

    /// Returns the buffer computed for the input geometry at `n_distance`
    /// (`BufferOp::getResultGeometry`).
    pub fn get_result_geometry(&mut self, n_distance: f64) -> GeosResult<Geometry> {
        if !n_distance.is_finite() {
            return Err(GeosError::illegal_argument(
                "BufferOp::getResultGeometry distance must be a finite value",
            ));
        }
        self.distance = n_distance;
        self.result_geometry = None;
        self.save_exception = None;
        self.compute_geometry()?;

        self.result_geometry.take().ok_or_else(|| {
            GeosError::topology("BufferOp::getResultGeometry produced no result geometry")
        })
    }

    /// Buffers a geometry with distance zero using either the maximum-signed-area orientation
    /// or combining both orientations (`BufferOp::bufferByZero`).
    ///
    /// Used internally to fix invalid polygonal geometries (e.g. self-crossing rings / bowties).
    pub fn buffer_by_zero(geom: &Geometry, is_both_orientations: bool) -> GeosResult<Geometry> {
        // Compute buffer using maximum signed-area orientation.
        let buf0 = BufferOp::buffer_op(geom, 0.0)?;
        if !is_both_orientations {
            return Ok(buf0);
        }

        // Compute buffer using minimum signed-area orientation.
        let mut op = BufferOp::new(geom);
        op.is_invert_orientation = true;
        let buf0_inv = op.get_result_geometry(0.0)?;

        // The buffer results should be non-adjacent, so combining is safe.
        if buf0.is_empty() {
            return Ok(buf0_inv);
        }
        if buf0_inv.is_empty() {
            return Ok(buf0);
        }

        let mut polys: Vec<Polygon> = Vec::new();
        Self::extract_polygons(buf0, &mut polys);
        Self::extract_polygons(buf0_inv, &mut polys);

        let gf = geom.factory();
        if polys.len() == 1 {
            Ok(Geometry::Polygon(polys.pop().expect("len == 1")))
        } else if polys.is_empty() {
            Ok(Geometry::MultiPolygon(gf.create_empty_multi_polygon()))
        } else {
            Ok(Geometry::MultiPolygon(gf.create_multi_polygon(polys)))
        }
    }

    /// Computes a heuristic scale factor limiting precision to `max_precision_digits`
    /// for `g` and `distance` (`BufferOp::precisionScaleFactor`).
    pub fn precision_scale_factor(
        g: GeometryRef<'_>,
        distance: f64,
        max_precision_digits: i32,
    ) -> f64 {
        let env = g.envelope_internal();
        let env_max = env
            .max_x()
            .abs()
            .max(env.min_x().abs())
            .max(env.max_y().abs().max(env.min_y().abs()));

        let expand_by_distance = if distance > 0.0 { distance } else { 0.0 };
        let buf_env_max = env_max + 2.0 * expand_by_distance;

        if !buf_env_max.is_finite() || buf_env_max <= 0.0 {
            return 10.0_f64.powi(max_precision_digits);
        }

        // The smallest power of 10 greater than the buffer envelope.
        let buf_env_precision_digits = (buf_env_max.ln() / 10.0_f64.ln() + 1.0) as i32;
        let min_unit_log10 = max_precision_digits.saturating_sub(buf_env_precision_digits);

        10.0_f64.powi(min_unit_log10)
    }

    fn compute_geometry(&mut self) -> GeosResult<()> {
        self.buffer_original_precision()?;

        if self.result_geometry.is_some() {
            return Ok(());
        }

        let arg_pm = *self.arg_geom.precision_model();
        if arg_pm.model_type() == PrecisionModelType::Fixed {
            self.buffer_fixed_precision(arg_pm)?;
        } else {
            self.buffer_reduced_precision()?;
        }

        Ok(())
    }

    fn buffer_original_precision(&mut self) -> GeosResult<()> {
        let mut buf_builder = BufferBuilder::new(self.buf_params);
        buf_builder.set_invert_orientation(self.is_invert_orientation);

        match buf_builder.buffer_ref(self.arg_geom, self.distance) {
            Ok(geom) => {
                self.result_geometry = Some(geom);
                Ok(())
            }
            Err(err @ GeosError::Topology { .. }) => {
                // Save exception and allow precision-reduction fallback.
                self.save_exception = Some(err);
                Ok(())
            }
            Err(err) => Err(err),
        }
    }

    fn buffer_reduced_precision(&mut self) -> GeosResult<()> {
        // Try decreasing precision down to MIN_PRECISION_DIGITS (6).
        for prec_digits in (Self::MIN_PRECISION_DIGITS..=Self::MAX_PRECISION_DIGITS).rev() {
            match self.buffer_reduced_precision_digits(prec_digits) {
                Ok(()) => {
                    if self.result_geometry.is_some() {
                        return Ok(());
                    }
                }
                Err(err @ GeosError::Topology { .. }) => {
                    self.save_exception = Some(err);
                }
                Err(err) => return Err(err),
            }
        }

        // Tried everything - propagate saved TopologyException.
        Err(self
            .save_exception
            .take()
            .unwrap_or_else(|| GeosError::topology("BufferOp failed at all precision levels")))
    }

    fn buffer_reduced_precision_digits(&mut self, precision_digits: i32) -> GeosResult<()> {
        let size_based_scale_factor =
            Self::precision_scale_factor(self.arg_geom, self.distance, precision_digits);

        if !(size_based_scale_factor > 0.0 && size_based_scale_factor.is_finite()) {
            return Err(GeosError::topology(
                "Invalid precision scale factor in BufferOp::bufferReducedPrecision",
            ));
        }

        let fixed_pm = PrecisionModel::fixed(size_based_scale_factor);
        self.buffer_fixed_precision(fixed_pm)
    }

    fn buffer_fixed_precision(&mut self, fixed_pm: PrecisionModel) -> GeosResult<()> {
        let pm = PrecisionModel::fixed(1.0);
        let inoder = SnapRoundingNoder::new(pm);
        let mut noder = ScaledNoder::new(inoder, fixed_pm.scale());

        let mut buf_builder = BufferBuilder::new(self.buf_params);
        buf_builder.set_working_precision_model(fixed_pm);
        buf_builder.set_noder(&mut noder);
        buf_builder.set_invert_orientation(self.is_invert_orientation);

        let geom = buf_builder.buffer_ref(self.arg_geom, self.distance)?;
        self.result_geometry = Some(geom);
        Ok(())
    }

    fn extract_polygons(geom: Geometry, polys: &mut Vec<Polygon>) {
        match geom {
            Geometry::Polygon(p) => polys.push(p),
            Geometry::MultiPolygon(mp) => {
                polys.extend(mp.into_geometries());
            }
            _ => {}
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::{GeometryFactory, GeometryTypeId};

    fn make_square(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Geometry {
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
            CoordinateXY::new(x0, y0),
            CoordinateXY::new(x1, y0),
            CoordinateXY::new(x1, y1),
            CoordinateXY::new(x0, y1),
            CoordinateXY::new(x0, y0),
        ]))
        .unwrap()
        .into()
    }

    #[test]
    fn buffer_op_dilation_erosion_joins_and_caps() {
        let gf = GeometryFactory::new();
        let sq = make_square(&gf, 0.0, 0.0, 10.0, 10.0);

        // Positive buffer with mitre join on 10x10 square by 2 => exact 14x14 = 196
        let mut mitre_params = BufferParameters::new();
        mitre_params.set_join_style(JoinStyle::JoinMitre);
        let dilated_mitre = BufferOp::buffer_op_with_params(&sq, 2.0, mitre_params).unwrap();
        assert!((dilated_mitre.area() - 196.0).abs() < 1e-8);

        // Positive buffer with bevel join on 10x10 square by 2 => 196 - 4*(0.5*2*2) = 188
        let mut bevel_params = BufferParameters::new();
        bevel_params.set_join_style(JoinStyle::JoinBevel);
        let dilated_bevel = BufferOp::buffer_op_with_params(&sq, 2.0, bevel_params).unwrap();
        assert!((dilated_bevel.area() - 188.0).abs() < 1e-8);

        // Negative buffer (erosion) on 10x10 square by -2 => 6x6 = 36
        let eroded = BufferOp::buffer_op(&sq, -2.0).unwrap();
        assert!((eroded.area() - 36.0).abs() < 1e-8);

        // Negative buffer exceeding half-width => empty polygon
        let vanished = BufferOp::buffer_op(&sq, -6.0).unwrap();
        assert!(vanished.is_empty());
        assert_eq!(vanished.geometry_type_id(), GeometryTypeId::Polygon);

        // Non-finite distances must return IllegalArgument error without panicking
        assert!(matches!(
            BufferOp::buffer_op(&sq, f64::NAN),
            Err(GeosError::IllegalArgument(_))
        ));
        assert!(matches!(
            BufferOp::buffer_op(&sq, f64::INFINITY),
            Err(GeosError::IllegalArgument(_))
        ));
        assert!(matches!(
            BufferOp::buffer_op(&sq, f64::NEG_INFINITY),
            Err(GeosError::IllegalArgument(_))
        ));
    }

    #[test]
    fn buffer_op_buffer_by_zero_both_orientations_fixes_bowtie() {
        let gf = GeometryFactory::new();
        // Self-crossing bowtie with two equal-sized triangles:
        // Left lobe: (0,0)-(5,5)-(0,10)-(0,0) (area 25)
        // Right lobe: (5,5)-(10,0)-(10,10)-(5,5) (area 25, opposite winding)
        let bowtie: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();

        // Single orientation keeps one lobe (area 25); both orientations keep both lobes (area 50)
        let single = BufferOp::buffer_by_zero(&bowtie, false).unwrap();
        assert!((single.area() - 25.0).abs() < 1e-9);

        let both = BufferOp::buffer_by_zero(&bowtie, true).unwrap();
        assert_eq!(both.geometry_type_id(), GeometryTypeId::MultiPolygon);
        assert_eq!(both.num_geometries(), 2);
        assert!((both.area() - 50.0).abs() < 1e-9);
    }

    #[test]
    fn buffer_op_precision_scale_factor_and_fixed_precision_fallback() {
        let gf = GeometryFactory::with_precision_model(PrecisionModel::fixed(100.0));
        let sq = make_square(&gf, 0.0, 0.0, 10.0, 10.0);

        let scale = BufferOp::precision_scale_factor(sq.as_ref(), 2.0, 12);
        // bufEnvMax = 10 + 4 = 14 => digits = 2 => 10^(12-2) = 1e10
        assert!((scale - 1e10).abs() < 1.0);

        // Fixed precision buffer exercises snap-rounding path cleanly
        let mut op = BufferOp::new(&sq);
        op.distance = 1.0;
        op.buffer_fixed_precision(PrecisionModel::fixed(100.0))
            .unwrap();
        let fixed_res = op.result_geometry.unwrap();
        // Area of 10x10 square buffered by 1 with round corners: 100 + 40 + pi ~ 143.14
        assert!((fixed_res.area() - (140.0 + std::f64::consts::PI)).abs() < 0.2);

        // Multi-polygon merge via buffer
        let mp: Geometry = gf
            .create_multi_polygon(vec![
                gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                    CoordinateXY::new(0.0, 0.0),
                    CoordinateXY::new(4.0, 0.0),
                    CoordinateXY::new(4.0, 4.0),
                    CoordinateXY::new(0.0, 4.0),
                    CoordinateXY::new(0.0, 0.0),
                ]))
                .unwrap(),
                gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                    CoordinateXY::new(6.0, 0.0),
                    CoordinateXY::new(10.0, 0.0),
                    CoordinateXY::new(10.0, 4.0),
                    CoordinateXY::new(6.0, 4.0),
                    CoordinateXY::new(6.0, 0.0),
                ]))
                .unwrap(),
            ])
            .into();
        let merged = BufferOp::buffer_op_with_params(
            &mp,
            1.5,
            BufferParameters::with_params(8, EndCapStyle::CapRound, JoinStyle::JoinMitre, 5.0),
        )
        .unwrap();
        assert_eq!(merged.geometry_type_id(), GeometryTypeId::Polygon);
        // Combined width 13 x height 7 = 91
        assert!((merged.area() - 91.0).abs() < 1e-6);
    }

    #[test]
    fn buffer_op_holes_erosion_split_closed_ring_single_sided_multi_and_threads() {
        let gf = GeometryFactory::new();

        // 1. Closed ring buffered positively creates a donut (1 hole) at small distance,
        //    and a solid polygon (0 holes) at large distance.
        let ring: Geometry = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(20.0, 0.0),
                CoordinateXY::new(20.0, 20.0),
                CoordinateXY::new(0.0, 20.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let mut mitre_params = BufferParameters::new();
        mitre_params.set_join_style(JoinStyle::JoinMitre);

        let donut = BufferOp::buffer_op_with_params(&ring, 2.0, mitre_params).unwrap();
        assert_eq!(donut.geometry_type_id(), GeometryTypeId::Polygon);
        assert_eq!(donut.as_polygon().unwrap().num_interior_rings(), 1);
        // Outer 24x24 = 576, inner hole 16x16 = 256 => area = 320
        assert!((donut.area() - 320.0).abs() < 1e-6);

        let filled = BufferOp::buffer_op_with_params(&ring, 12.0, mitre_params).unwrap();
        assert_eq!(filled.geometry_type_id(), GeometryTypeId::Polygon);
        assert_eq!(filled.as_polygon().unwrap().num_interior_rings(), 0);
        // Outer 44x44 = 1936
        assert!((filled.area() - 1936.0).abs() < 1e-6);

        // 2. Dumbbell polygon eroded across its thin neck splits into a 2-component MultiPolygon.
        let dumbbell: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 4.5),
                CoordinateXY::new(20.0, 4.5),
                CoordinateXY::new(20.0, 0.0),
                CoordinateXY::new(30.0, 0.0),
                CoordinateXY::new(30.0, 10.0),
                CoordinateXY::new(20.0, 10.0),
                CoordinateXY::new(20.0, 5.5),
                CoordinateXY::new(10.0, 5.5),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let split_eroded = BufferOp::buffer_op(&dumbbell, -1.0).unwrap();
        assert_eq!(
            split_eroded.geometry_type_id(),
            GeometryTypeId::MultiPolygon
        );
        assert_eq!(split_eroded.num_geometries(), 2);
        // Each 10x10 lobe erodes to an 8x8 square (64) plus a small concave cusp (~0.09)
        // facing the 1.0-wide neck opening where distance to (10,4.5)/(10,5.5) exceeds 1.0.
        assert!(
            split_eroded.area() > 128.0 && split_eroded.area() < 128.5,
            "unexpected eroded dumbbell area: {}",
            split_eroded.area()
        );

        // 3. Single-sided buffer on MultiLineString (left & right)
        let mls: Geometry = gf
            .create_multi_line_string(vec![
                gf.create_line_string(CoordinateSequence::from_xy(&[
                    CoordinateXY::new(0.0, 0.0),
                    CoordinateXY::new(10.0, 0.0),
                ]))
                .unwrap(),
                gf.create_line_string(CoordinateSequence::from_xy(&[
                    CoordinateXY::new(0.0, 5.0),
                    CoordinateXY::new(10.0, 5.0),
                ]))
                .unwrap(),
            ])
            .into();
        let mut ss_params = BufferParameters::new();
        ss_params.set_single_sided(true);
        let ss_multi = BufferOp::buffer_op_with_params(&mls, 2.0, ss_params).unwrap();
        assert!((ss_multi.area() - 40.0).abs() < 1e-6);

        // 4. Empty geometries return empty Polygon
        let empty_pt: Geometry = gf.create_empty_point(false, false).into();
        let empty_buf = BufferOp::buffer_op(&empty_pt, 5.0).unwrap();
        assert!(empty_buf.is_empty());
        assert_eq!(empty_buf.geometry_type_id(), GeometryTypeId::Polygon);

        // 5. Multithreaded determinism check (4 threads produce identical normalized results)
        let run = || {
            let mut g = BufferOp::buffer_op(&dumbbell, 1.5).unwrap();
            g.normalize();
            (g.area(), g.num_points(), g.coordinates())
        };
        let baseline = run();
        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }
}
