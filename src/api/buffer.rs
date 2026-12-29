//! Safe-Rust API facades for `BufferOp`, `BufferParameters`, single-sided buffers
//! (`BufferBuilder::buffer_line_single_sided` and `BufferParameters::set_single_sided`),
//! and `OffsetCurve`.
//!
//! Mirrors the GEOS 3.15.1 C-API buffer surface from `capi/geos_ts_c.cpp` (`GEOSBuffer`,
//! `GEOSBufferWithStyle`, `GEOSBufferParams_*`, `GEOSBufferWithParams`,
//! `GEOSSingleSidedBuffer`, `GEOSOffsetCurve`) and XMLTester (`buffer`, `buffermitredjoin`,
//! `buffersinglesided`) in 100% safe, stateless Rust with SRID preservation and `Result`
//! error handling.

pub use crate::buffer::{
    BufferBuilder, BufferOp, BufferParameters, EndCapStyle, JoinStyle, OffsetCurve,
};
use crate::core::{GeosError, GeosResult};
use crate::geom::Geometry;

use crate::api::context::GeosContext;

// ============================================================================
// C-API EndCapStyle & JoinStyle Constants & Conversions
// ============================================================================

/// Round end cap style (`GEOSBUF_CAP_ROUND = 1`).
pub const GEOSBUF_CAP_ROUND: i32 = 1;

/// Flat (butt) end cap style (`GEOSBUF_CAP_FLAT = 2`).
pub const GEOSBUF_CAP_FLAT: i32 = 2;

/// Square end cap style (`GEOSBUF_CAP_SQUARE = 3`).
pub const GEOSBUF_CAP_SQUARE: i32 = 3;

/// Round join style (`GEOSBUF_JOIN_ROUND = 1`).
pub const GEOSBUF_JOIN_ROUND: i32 = 1;

/// Mitre join style (`GEOSBUF_JOIN_MITRE = 2`).
pub const GEOSBUF_JOIN_MITRE: i32 = 2;

/// Bevel join style (`GEOSBUF_JOIN_BEVEL = 3`).
pub const GEOSBUF_JOIN_BEVEL: i32 = 3;

/// Converts a GEOS C-API end cap style integer (`1..=3`) into an [`EndCapStyle`].
pub fn end_cap_style_from_i32(style: i32) -> GeosResult<EndCapStyle> {
    EndCapStyle::from_i32(style)
        .ok_or_else(|| GeosError::illegal_argument("Invalid buffer endCap style"))
}

/// Converts a GEOS C-API join style integer (`1..=3`) into a [`JoinStyle`].
pub fn join_style_from_i32(style: i32) -> GeosResult<JoinStyle> {
    JoinStyle::from_i32(style)
        .ok_or_else(|| GeosError::illegal_argument("Invalid buffer join style"))
}

#[inline]
fn with_srid(mut geom: Geometry, srid: i32) -> Geometry {
    geom.set_srid(srid);
    geom
}

// ============================================================================
// BufferParameters Helpers (mirroring `GEOSBufferParams_*`)
// ============================================================================

/// Creates a default [`BufferParameters`] (`GEOSBufferParams_create`).
#[inline]
pub const fn buffer_params_create() -> BufferParameters {
    BufferParameters::new()
}

/// Sets the end cap style on `params` from a C-API integer (`1..=3`)
/// (`GEOSBufferParams_setEndCapStyle`).
pub fn buffer_params_set_end_cap_style(
    params: &mut BufferParameters,
    style: i32,
) -> GeosResult<()> {
    params.set_end_cap_style(end_cap_style_from_i32(style)?);
    Ok(())
}

/// Sets the join style on `params` from a C-API integer (`1..=3`)
/// (`GEOSBufferParams_setJoinStyle`).
pub fn buffer_params_set_join_style(params: &mut BufferParameters, style: i32) -> GeosResult<()> {
    params.set_join_style(join_style_from_i32(style)?);
    Ok(())
}

/// Sets the mitre ratio limit on `params` (`GEOSBufferParams_setMitreLimit`).
#[inline]
pub fn buffer_params_set_mitre_limit(params: &mut BufferParameters, limit: f64) {
    params.set_mitre_limit(limit);
}

/// Sets the quadrant segments count on `params` (`GEOSBufferParams_setQuadrantSegments`).
#[inline]
pub fn buffer_params_set_quadrant_segments(params: &mut BufferParameters, segs: i32) {
    params.set_quadrant_segments(segs);
}

/// Sets whether `params` generates a single-sided buffer (`GEOSBufferParams_setSingleSided`).
#[inline]
pub fn buffer_params_set_single_sided(params: &mut BufferParameters, single_sided: bool) {
    params.set_single_sided(single_sided);
}

// ============================================================================
// Buffer Operations
// ============================================================================

/// Computes the buffer of `g` at distance `width` using `quadrant_segments` per quarter-circle
/// and round end caps/joins (`GEOSBuffer`), preserving `g.srid()`.
pub fn buffer(g: &Geometry, width: f64, quadrant_segments: i32) -> GeosResult<Geometry> {
    let params = BufferParameters::with_quadrant_segments(quadrant_segments);
    buffer_with_params(g, &params, width)
}

/// Computes the buffer of `g` at distance `width` using default [`BufferParameters`]
/// (`quadrant_segments = 8`, round caps/joins), preserving `g.srid()`.
pub fn buffer_default(g: &Geometry, width: f64) -> GeosResult<Geometry> {
    let res = BufferOp::buffer_op(g, width)?;
    Ok(with_srid(res, g.srid()))
}

/// Context-aware [`buffer`] applying [`GeosContext::convert_to_line_if_needed`]
/// (`GEOSBuffer_r`), preserving `g.srid()`.
pub fn buffer_with_context(
    ctx: &GeosContext,
    g: &Geometry,
    width: f64,
    quadrant_segments: i32,
) -> GeosResult<Geometry> {
    let input = ctx.convert_to_line_if_needed(g)?;
    let params = BufferParameters::with_quadrant_segments(quadrant_segments);
    let res = BufferOp::buffer_op_with_params(&input, width, params)?;
    Ok(with_srid(res, g.srid()))
}

/// Computes the buffer of `g` at distance `width` with explicit styling parameters
/// (`GEOSBufferWithStyle`), preserving `g.srid()`.
pub fn buffer_with_style(
    g: &Geometry,
    width: f64,
    quad_segs: i32,
    end_cap_style: EndCapStyle,
    join_style: JoinStyle,
    mitre_limit: f64,
) -> GeosResult<Geometry> {
    let params = BufferParameters::with_params(quad_segs, end_cap_style, join_style, mitre_limit);
    buffer_with_params(g, &params, width)
}

/// Computes the buffer of `g` using C-API integer style codes (`1..=3`) for `end_cap_style`
/// and `join_style` (`GEOSBufferWithStyle`), preserving `g.srid()`.
pub fn buffer_with_style_codes(
    g: &Geometry,
    width: f64,
    quad_segs: i32,
    end_cap_style: i32,
    join_style: i32,
    mitre_limit: f64,
) -> GeosResult<Geometry> {
    let cap = end_cap_style_from_i32(end_cap_style)?;
    let join = join_style_from_i32(join_style)?;
    buffer_with_style(g, width, quad_segs, cap, join, mitre_limit)
}

/// Context-aware [`buffer_with_style`] applying [`GeosContext::convert_to_line_if_needed`]
/// (`GEOSBufferWithStyle_r`), preserving `g.srid()`.
pub fn buffer_with_style_with_context(
    ctx: &GeosContext,
    g: &Geometry,
    width: f64,
    quad_segs: i32,
    end_cap_style: EndCapStyle,
    join_style: JoinStyle,
    mitre_limit: f64,
) -> GeosResult<Geometry> {
    let input = ctx.convert_to_line_if_needed(g)?;
    let params = BufferParameters::with_params(quad_segs, end_cap_style, join_style, mitre_limit);
    let res = BufferOp::buffer_op_with_params(&input, width, params)?;
    Ok(with_srid(res, g.srid()))
}

/// Computes the buffer of `g` at distance `width` using explicit [`BufferParameters`]
/// (`GEOSBufferWithParams`), preserving `g.srid()`.
pub fn buffer_with_params(
    g: &Geometry,
    params: &BufferParameters,
    width: f64,
) -> GeosResult<Geometry> {
    let res = BufferOp::buffer_op_with_params(g, width, *params)?;
    Ok(with_srid(res, g.srid()))
}

/// Context-aware [`buffer_with_params`] applying [`GeosContext::convert_to_line_if_needed`]
/// (`GEOSBufferWithParams_r`), preserving `g.srid()`.
pub fn buffer_with_params_with_context(
    ctx: &GeosContext,
    g: &Geometry,
    params: &BufferParameters,
    width: f64,
) -> GeosResult<Geometry> {
    let input = ctx.convert_to_line_if_needed(g)?;
    let res = BufferOp::buffer_op_with_params(&input, width, *params)?;
    Ok(with_srid(res, g.srid()))
}

/// Computes a buffer using mitred joins and `quad_segs` quadrant segments (XMLTester
/// `buffermitredjoin`), preserving `g.srid()`.
pub fn buffer_mitred_join(g: &Geometry, width: f64, quad_segs: i32) -> GeosResult<Geometry> {
    let mut params = BufferParameters::new();
    params.set_join_style(JoinStyle::JoinMitre);
    params.set_quadrant_segments(quad_segs);
    buffer_with_params(g, &params, width)
}

// ============================================================================
// Single-Sided Line Buffer & OffsetCurve
// ============================================================================

/// Computes a legacy single-sided offset line via `BufferBuilder::buffer_line_single_sided`
/// (`GEOSSingleSidedBuffer`), using flat end caps and preserving `g.srid()`.
///
/// For single-sided *polygonal* buffers, configure `params.set_single_sided(true)` and call
/// [`buffer_with_params`].
pub fn single_sided_buffer(
    g: &Geometry,
    width: f64,
    quad_segs: i32,
    join_style: JoinStyle,
    mitre_limit: f64,
    left_side: bool,
) -> GeosResult<Geometry> {
    if !width.is_finite() {
        return Err(GeosError::illegal_argument(
            "Single-sided buffer width must be a finite value",
        ));
    }
    let mut params = BufferParameters::new();
    params.set_end_cap_style(EndCapStyle::CapFlat);
    params.set_quadrant_segments(quad_segs);
    params.set_join_style(join_style);
    params.set_mitre_limit(mitre_limit);

    let mut builder = BufferBuilder::new(params);
    let res = builder.buffer_line_single_sided(g, width, left_side)?;
    Ok(with_srid(res, g.srid()))
}

/// C-API integer code variant of [`single_sided_buffer`] (`GEOSSingleSidedBuffer_r`).
pub fn single_sided_buffer_codes(
    g: &Geometry,
    width: f64,
    quad_segs: i32,
    join_style: i32,
    mitre_limit: f64,
    left_side: bool,
) -> GeosResult<Geometry> {
    let join = join_style_from_i32(join_style)?;
    single_sided_buffer(g, width, quad_segs, join, mitre_limit, left_side)
}

/// Computes a single-sided line buffer with round joins via
/// `BufferBuilder::buffer_line_single_sided` (XMLTester `buffersinglesided`), preserving
/// `g.srid()`.
pub fn buffer_line_single_sided(
    g: &Geometry,
    width: f64,
    quad_segs: i32,
    left_side: bool,
) -> GeosResult<Geometry> {
    if !width.is_finite() {
        return Err(GeosError::illegal_argument(
            "Single-sided buffer width must be a finite value",
        ));
    }
    let mut params = BufferParameters::new();
    params.set_join_style(JoinStyle::JoinRound);
    params.set_quadrant_segments(quad_segs);

    let mut builder = BufferBuilder::new(params);
    let res = builder.buffer_line_single_sided(g, width, left_side)?;
    Ok(with_srid(res, g.srid()))
}

/// Computes an offset curve for `g` at signed distance `width` (`+` left, `-` right)
/// (`GEOSOffsetCurve`), preserving `g.srid()`.
pub fn offset_curve(
    g: &Geometry,
    width: f64,
    quad_segs: i32,
    join_style: JoinStyle,
    mitre_limit: f64,
) -> GeosResult<Geometry> {
    let mut params = BufferParameters::new();
    params.set_quadrant_segments(quad_segs);
    params.set_join_style(join_style);
    params.set_mitre_limit(mitre_limit);
    offset_curve_with_params(g, width, &params)
}

/// C-API integer code variant of [`offset_curve`] (`GEOSOffsetCurve_r`).
pub fn offset_curve_codes(
    g: &Geometry,
    width: f64,
    quad_segs: i32,
    join_style: i32,
    mitre_limit: f64,
) -> GeosResult<Geometry> {
    let join = join_style_from_i32(join_style)?;
    offset_curve(g, width, quad_segs, join, mitre_limit)
}

/// Computes an offset curve for `g` at signed distance `width` using explicit
/// [`BufferParameters`], preserving `g.srid()`.
pub fn offset_curve_with_params(
    g: &Geometry,
    width: f64,
    params: &BufferParameters,
) -> GeosResult<Geometry> {
    let oc = OffsetCurve::with_params(g, width, *params)?;
    let res = oc.get_curve()?;
    Ok(with_srid(res, g.srid()))
}

/// Context-aware [`offset_curve`] applying [`GeosContext::convert_to_line_if_needed`]
/// (`GEOSOffsetCurve_r`), preserving `g.srid()`.
pub fn offset_curve_with_context(
    ctx: &GeosContext,
    g: &Geometry,
    width: f64,
    quad_segs: i32,
    join_style: JoinStyle,
    mitre_limit: f64,
) -> GeosResult<Geometry> {
    let input = ctx.convert_to_line_if_needed(g)?;
    let res = offset_curve(&input, width, quad_segs, join_style, mitre_limit)?;
    Ok(with_srid(res, g.srid()))
}

/// Computes a joined offset curve for `g` at signed distance `width`
/// (`OffsetCurve::get_curve_joined`), preserving `g.srid()`.
pub fn offset_curve_joined(g: &Geometry, width: f64) -> GeosResult<Geometry> {
    let res = OffsetCurve::get_curve_joined(g, width)?;
    Ok(with_srid(res, g.srid()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CurveToLineParams;
    use crate::geom::GeometryTypeId;
    use crate::io::WKTReader;
    use crate::valid::IsValidOp;

    fn wkt_srid(s: &str, srid: i32) -> Geometry {
        let mut g = WKTReader::new().read(s).unwrap();
        g.set_srid(srid);
        g
    }

    #[test]
    fn buffer_default_styled_params_and_mitred_join() {
        let pt = wkt_srid("POINT (0 0)", 4326);
        let b_pt = buffer_default(&pt, 10.0).unwrap();
        assert_eq!(b_pt.srid(), 4326);
        assert_eq!(b_pt.geometry_type_id(), GeometryTypeId::Polygon);
        assert!(IsValidOp::check_valid(&b_pt).unwrap());
        // Circle of radius 10 approximated with 8 quadsegs => area near 100*pi (~314.16)
        assert!(b_pt.area() > 305.0 && b_pt.area() < 315.0);

        let line = wkt_srid("LINESTRING (0 0, 10 0)", 3857);
        let b_flat = buffer_with_style(
            &line,
            2.0,
            8,
            EndCapStyle::CapFlat,
            JoinStyle::JoinRound,
            5.0,
        )
        .unwrap();
        assert_eq!(b_flat.srid(), 3857);
        assert!((b_flat.area() - 40.0).abs() < 1e-6);

        let b_square =
            buffer_with_style_codes(&line, 2.0, 8, GEOSBUF_CAP_SQUARE, GEOSBUF_JOIN_BEVEL, 5.0)
                .unwrap();
        assert_eq!(b_square.srid(), 3857);
        // 14 x 4 = 56
        assert!((b_square.area() - 56.0).abs() < 1e-6);

        // Invalid style codes & non-finite widths error cleanly
        assert!(buffer_with_style_codes(&line, 2.0, 8, 99, GEOSBUF_JOIN_ROUND, 5.0).is_err());
        assert!(buffer_with_style_codes(&line, 2.0, 8, GEOSBUF_CAP_ROUND, 99, 5.0).is_err());
        assert!(buffer(&line, f64::NAN, 8).is_err());
        assert!(buffer(&line, f64::INFINITY, 8).is_err());

        // Single-sided polygon buffer via BufferParameters
        let mut params = buffer_params_create();
        buffer_params_set_end_cap_style(&mut params, GEOSBUF_CAP_FLAT).unwrap();
        buffer_params_set_join_style(&mut params, GEOSBUF_JOIN_MITRE).unwrap();
        buffer_params_set_mitre_limit(&mut params, 5.0);
        buffer_params_set_quadrant_segments(&mut params, 8);
        buffer_params_set_single_sided(&mut params, true);

        let ss_poly = buffer_with_params(&line, &params, 2.0).unwrap();
        assert_eq!(ss_poly.srid(), 3857);
        assert_eq!(ss_poly.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((ss_poly.area() - 20.0).abs() < 1e-6);

        // XMLTester buffermitredjoin on L-shape
        let l_shape = wkt_srid("LINESTRING (0 0, 10 0, 10 10)", 4326);
        let mitred = buffer_mitred_join(&l_shape, 1.0, 8).unwrap();
        assert_eq!(mitred.srid(), 4326);
        assert!(IsValidOp::check_valid(&mitred).unwrap());
        assert!(mitred.area() > 40.0);
    }

    #[test]
    fn single_sided_line_buffer_offset_curve_and_context() {
        let l_shape = wkt_srid("LINESTRING (0 0, 10 0, 10 10)", 4326);

        // GEOSSingleSidedBuffer (returns offset line)
        let ss_left =
            single_sided_buffer_codes(&l_shape, 1.0, 8, GEOSBUF_JOIN_MITRE, 5.0, true).unwrap();
        assert_eq!(ss_left.srid(), 4326);
        assert_eq!(ss_left.geometry_type_id(), GeometryTypeId::LineString);
        assert!((ss_left.length() - 18.0).abs() < 1e-5);

        let ss_right = buffer_line_single_sided(&l_shape, 1.0, 8, false).unwrap();
        assert_eq!(ss_right.srid(), 4326);
        assert_eq!(ss_right.geometry_type_id(), GeometryTypeId::LineString);
        assert!(ss_right.length() > 21.0);

        assert!(
            single_sided_buffer(&l_shape, f64::NAN, 8, JoinStyle::JoinRound, 5.0, true).is_err()
        );
        assert!(single_sided_buffer_codes(&l_shape, 1.0, 8, 99, 5.0, true).is_err());

        // GEOSOffsetCurve (+1 left = inside L-corner length 18; -1 right = outside length > 21)
        let oc_left = offset_curve(&l_shape, 1.0, 8, JoinStyle::JoinMitre, 5.0).unwrap();
        assert_eq!(oc_left.srid(), 4326);
        assert_eq!(oc_left.geometry_type_id(), GeometryTypeId::LineString);
        assert!((oc_left.length() - 18.0).abs() < 1e-5);

        let oc_right = offset_curve_codes(&l_shape, -1.0, 8, GEOSBUF_JOIN_ROUND, 5.0).unwrap();
        assert_eq!(oc_right.srid(), 4326);
        assert!(oc_right.length() > 21.0);

        let oc_joined = offset_curve_joined(&l_shape, 1.0).unwrap();
        assert_eq!(oc_joined.srid(), 4326);
        assert!((oc_joined.length() - 18.0).abs() < 1e-5);
        assert!(offset_curve(&l_shape, f64::NAN, 8, JoinStyle::JoinRound, 5.0).is_err());

        // Context linearization for curved inputs
        let arc = wkt_srid("CIRCULARSTRING (0 0, 1 1, 2 0)", 4326);
        let mut ctx = GeosContext::new();
        assert!(buffer_with_context(&ctx, &arc, 0.5, 8).is_err());
        ctx.set_curve_to_line_params(Some(
            CurveToLineParams::from_step_size_degrees(15.0).unwrap(),
        ));
        let b_arc = buffer_with_context(&ctx, &arc, 0.5, 8).unwrap();
        assert_eq!(b_arc.srid(), 4326);
        assert!(IsValidOp::check_valid(&b_arc).unwrap());
        assert!(b_arc.area() > 3.0);

        let oc_arc =
            offset_curve_with_context(&ctx, &arc, 0.25, 8, JoinStyle::JoinRound, 5.0).unwrap();
        assert_eq!(oc_arc.srid(), 4326);
        assert!(!oc_arc.is_empty());
    }
}
