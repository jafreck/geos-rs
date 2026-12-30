//! Validity, simplicity, geometry repair (`MakeValid`), simplification
//! (`DouglasPeucker`, `TopologyPreserving`, `PolygonHull`), hulls (`ConvexHull`,
//! `ConcaveHull`, `ConcaveHullOfPolygons`), minimum enclosing geometries
//! (`MinimumRotatedRectangle`, `MinimumBoundingCircle`, `MinimumWidth`),
//! inscribed/empty circles (`MaximumInscribedCircle`, `LargestEmptyCircle`),
//! and minimum clearance (`MinimumClearance`, `MinimumClearanceLine`).
//!
//! Mirrors the corresponding C-API (`capi/geos_ts_c.cpp`) operations in 100% safe,
//! stateless Rust with `Result` error handling and exact GEOS 3.15.1 semantics.

use crate::buffer::BufferOp;
use crate::core::{CoordinateXY, Dimension, GeosError, GeosResult};
use crate::geom::{Geometry, Point};

pub use crate::algorithm::{
    ConvexHull, ExactMaxInscribedCircle, LargestEmptyCircle, MaximumInscribedCircle,
    MinimumAreaRectangle, MinimumBoundingCircle, MinimumClearance, MinimumDiameter,
};
pub use crate::ops::{
    ConcaveHull, ConcaveHullOfPolygons, GeometryFixer, MakeValid, MakeValidMethod, MakeValidParams,
};
pub use crate::simplify::{
    DouglasPeuckerSimplifier, PolygonHullSimplifier, TopologyPreservingSimplifier,
};
pub use crate::valid::{
    IsSimpleOp, IsValidOp, TopologyValidationError, TopologyValidationErrorType,
};

use crate::api::context::GeosContext;

// ============================================================================
// Constants & Parameter Enums
// ============================================================================

/// Flag for [`is_valid_detail_flags`] allowing self-touching polygon rings to form holes
/// (ESRI SDE validity model), matching `GEOSVALID_ALLOW_SELFTOUCHING_RING_FORMING_HOLE = 1`.
pub const GEOSVALID_ALLOW_SELFTOUCHING_RING_FORMING_HOLE: u32 = 1;

/// C-API constant for linework `MakeValid` method (`GEOS_MAKE_VALID_LINEWORK = 0`).
pub const GEOS_MAKE_VALID_LINEWORK: i32 = 0;

/// C-API constant for structured `MakeValid` method (`GEOS_MAKE_VALID_STRUCTURE = 1`).
pub const GEOS_MAKE_VALID_STRUCTURE: i32 = 1;

/// Parameterization mode for [`polygon_hull_simplify_mode`] matching
/// `enum GEOSPolygonHullParameterModes` in `capi/geos_c.h.in`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(i32)]
pub enum PolygonHullParameterMode {
    /// Fraction of input vertices retained (`GEOSHULL_PARAM_VERTEX_RATIO = 1`).
    VertexRatio = 1,
    /// Ratio of simplified hull area delta to input area (`GEOSHULL_PARAM_AREA_RATIO = 2`).
    AreaRatio = 2,
}

impl PolygonHullParameterMode {
    /// Parses a C-API integer parameter mode (`1` = `VertexRatio`, `2` = `AreaRatio`).
    pub fn from_i32(mode: i32) -> GeosResult<Self> {
        match mode {
            1 => Ok(Self::VertexRatio),
            2 => Ok(Self::AreaRatio),
            _ => Err(GeosError::illegal_argument(
                "GEOSPolygonHullSimplifyMode_r: Unknown parameterMode",
            )),
        }
    }

    /// Returns the C-API integer code (`1` or `2`).
    #[inline]
    pub const fn as_i32(self) -> i32 {
        self as i32
    }
}

/// Converts a C-API integer method code (`0` = `Linework`, `1` = `Structure`) to
/// [`MakeValidMethod`].
pub fn make_valid_method_from_i32(method: i32) -> GeosResult<MakeValidMethod> {
    match method {
        GEOS_MAKE_VALID_LINEWORK => Ok(MakeValidMethod::Linework),
        GEOS_MAKE_VALID_STRUCTURE => Ok(MakeValidMethod::Structure),
        _ => Err(GeosError::illegal_argument(
            "Unknown method in GEOSMakeValidParams",
        )),
    }
}

// ============================================================================
// Structured Result Types
// ============================================================================

/// Options controlling geometry validity checks.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct IsValidOptions {
    /// When `true`, self-touching polygon rings forming holes (ESRI SDE validity model)
    /// are accepted as valid (`GEOSVALID_ALLOW_SELFTOUCHING_RING_FORMING_HOLE`).
    pub allow_self_touching_ring_forming_hole: bool,
}

impl IsValidOptions {
    /// Creates default OGC SFS validity options (`allow_self_touching_ring_forming_hole = false`).
    #[inline]
    #[must_use]
    pub const fn new() -> Self {
        Self {
            allow_self_touching_ring_forming_hole: false,
        }
    }

    /// Builder-style setter for `allow_self_touching_ring_forming_hole`.
    #[inline]
    #[must_use]
    pub const fn with_allow_self_touching_ring_forming_hole(mut self, allow: bool) -> Self {
        self.allow_self_touching_ring_forming_hole = allow;
        self
    }
}

/// Idiomatic validity result making invalid/valid states mutually exclusive.
#[derive(Debug, Clone)]
pub enum Validity {
    /// The geometry is topologically valid.
    Valid,
    /// The geometry is invalid with a human-readable `reason` and optional witness `location`.
    Invalid {
        /// Validation error message without coordinates.
        reason: String,
        /// Witness [`Point`] at the error location, if available.
        location: Option<Point>,
    },
}

impl Validity {
    /// Returns `true` if `self` is [`Validity::Valid`].
    #[inline]
    #[must_use]
    pub const fn is_valid(&self) -> bool {
        matches!(self, Self::Valid)
    }

    /// Returns the validation error reason if invalid, or `None` if valid.
    #[inline]
    #[must_use]
    pub fn reason(&self) -> Option<&str> {
        match self {
            Self::Valid => None,
            Self::Invalid { reason, .. } => Some(reason.as_str()),
        }
    }

    /// Returns the witness error [`Point`] if invalid, or `None` if valid.
    #[inline]
    #[must_use]
    pub const fn location(&self) -> Option<&Point> {
        match self {
            Self::Valid => None,
            Self::Invalid { location, .. } => location.as_ref(),
        }
    }
}

/// Idiomatic simplicity result making simple/non-simple states mutually exclusive.
#[derive(Debug, Clone)]
pub enum Simplicity {
    /// The geometry is simple.
    Simple,
    /// The geometry is not simple, with optional witness `Point` or `MultiPoint` location(s).
    NonSimple {
        /// Witness `Point` (single location) or `MultiPoint` (all locations), if available.
        location: Option<Geometry>,
    },
}

impl Simplicity {
    /// Returns `true` if `self` is [`Simplicity::Simple`].
    #[inline]
    #[must_use]
    pub const fn is_simple(&self) -> bool {
        matches!(self, Self::Simple)
    }

    /// Returns the witness non-simple location geometry, or `None` if simple.
    #[inline]
    #[must_use]
    pub const fn location(&self) -> Option<&Geometry> {
        match self {
            Self::Simple => None,
            Self::NonSimple { location } => location.as_ref(),
        }
    }
}

/// Typed options for [`Geometry::concave_hull_of_polygons`], replacing adjacent booleans.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ConcaveHullOfPolygonsOptions {
    /// Edge length ratio in `[0.0, 1.0]`.
    pub length_ratio: f64,
    /// When `true`, constrain the hull tightly around the input polygons.
    pub tight: bool,
    /// When `true`, allow holes inside the resulting hull.
    pub allow_holes: bool,
}

impl ConcaveHullOfPolygonsOptions {
    /// Creates options with the given `length_ratio` (`tight = false`, `allow_holes = false`).
    #[inline]
    #[must_use]
    pub const fn new(length_ratio: f64) -> Self {
        Self {
            length_ratio,
            tight: false,
            allow_holes: false,
        }
    }

    /// Builder-style setter for `tight`.
    #[inline]
    #[must_use]
    pub const fn with_tight(mut self, tight: bool) -> Self {
        self.tight = tight;
        self
    }

    /// Builder-style setter for `allow_holes`.
    #[inline]
    #[must_use]
    pub const fn with_allow_holes(mut self, allow_holes: bool) -> Self {
        self.allow_holes = allow_holes;
        self
    }
}

/// Detailed geometry validity result matching `GEOSisValidDetail_r`.
#[derive(Debug, Clone)]
pub struct ValidDetail {
    /// `true` if the geometry is valid.
    pub valid: bool,
    /// Validation error message without coordinates when invalid, or `None` when valid.
    pub reason: Option<String>,
    /// Witness `Point` geometry at the error location when invalid, or `None` when valid.
    pub location: Option<Geometry>,
}

/// Detailed geometry simplicity result matching `GEOSisSimpleDetail_r`.
#[derive(Debug, Clone)]
pub struct SimpleDetail {
    /// `true` if the geometry is simple.
    pub simple: bool,
    /// Non-simple witness `Point` (when 1 location or `find_all_locations == false`) or
    /// `MultiPoint` (when >1 locations and `find_all_locations == true`), or `None` when simple.
    pub location: Option<Geometry>,
}

/// Minimum Bounding Circle result matching `GEOSMinimumBoundingCircle_r`.
#[derive(Debug, Clone)]
pub struct MinimumBoundingCircleResult {
    /// Radius of the minimum bounding circle (`0.0` for empty or single-point input).
    pub radius: f64,
    /// Center [`Point`] geometry (`POINT EMPTY` for empty input).
    pub center: Point,
    /// Circle geometry (`Polygon`, `Point` when radius is 0, or `POLYGON EMPTY` when empty).
    pub circle: Geometry,
}

// ============================================================================
// Internal Formatting & Point Helpers
// ============================================================================

/// Formats an `f64` matching C++ `std::ostringstream` with `precision(15)` (`%.15g`).
fn format_cpp_general_15(v: f64) -> String {
    if v.is_nan() {
        return "nan".to_owned();
    }
    if v.is_infinite() {
        return if v.is_sign_negative() {
            "-inf".to_owned()
        } else {
            "inf".to_owned()
        };
    }
    if v == 0.0 {
        return if v.is_sign_negative() {
            "-0".to_owned()
        } else {
            "0".to_owned()
        };
    }

    let neg = v.is_sign_negative();
    let abs_v = v.abs();
    // Format with 14 fractional digits in scientific notation = 15 significant digits total.
    let sci = format!("{abs_v:.14e}");
    let (mantissa, exp_str) = sci
        .split_once('e')
        .expect("scientific notation contains 'e'");
    let exp: i32 = exp_str.parse().expect("valid exponent");

    // Extract the 15 significant digits (strip decimal point).
    let mut digits = String::with_capacity(16);
    for ch in mantissa.chars() {
        if ch != '.' {
            digits.push(ch);
        }
    }
    // Trim trailing zeros for `%g` semantics.
    while digits.ends_with('0') && digits.len() > 1 {
        digits.pop();
    }

    let sign = if neg { "-" } else { "" };

    // C++ `% .15g` uses scientific notation if exp < -4 or exp >= 15.
    if !(-4..15).contains(&exp) {
        let exp_sign = if exp < 0 { '-' } else { '+' };
        let exp_abs = exp.unsigned_abs();
        if digits.len() == 1 {
            format!("{sign}{digits}e{exp_sign}{exp_abs:02}")
        } else {
            format!(
                "{sign}{}.{}e{exp_sign}{exp_abs:02}",
                &digits[..1],
                &digits[1..]
            )
        }
    } else if exp < 0 {
        // 0.000...digits
        let leading_zeros = (-exp - 1) as usize;
        format!("{sign}0.{}{digits}", "0".repeat(leading_zeros))
    } else {
        let int_digits = (exp + 1) as usize;
        if int_digits >= digits.len() {
            let trailing_zeros = int_digits - digits.len();
            format!("{sign}{digits}{}", "0".repeat(trailing_zeros))
        } else {
            format!("{sign}{}.{}", &digits[..int_digits], &digits[int_digits..])
        }
    }
}

#[inline]
fn create_point_or_empty(geom: &Geometry, coord: CoordinateXY) -> Geometry {
    let factory = geom.factory();
    if coord.is_null() {
        Geometry::Point(factory.create_empty_point(false, false))
    } else {
        Geometry::Point(factory.create_point_xy(coord))
    }
}

// ============================================================================
// IsValid / IsValidReason / IsValidDetail
// ============================================================================

/// Tests whether `geom` is topologically valid under OGC SFS rules (`GEOSisValid_r`).
#[inline]
pub fn is_valid(geom: &Geometry) -> GeosResult<bool> {
    IsValidOp::check_valid(geom)
}

/// Context-aware variant of [`is_valid`] (`GEOSisValid_r`).
pub fn is_valid_with_context(ctx: &GeosContext, geom: &Geometry) -> GeosResult<bool> {
    let input = ctx.convert_to_line_if_needed(geom)?;
    is_valid(&input)
}

/// Returns `"Valid Geometry"` if `geom` is valid, or `"<reason>[<x> <y>]"` matching
/// `GEOSisValidReason_r` (formatted with C++ `precision(15)`).
pub fn is_valid_reason(geom: &Geometry) -> GeosResult<String> {
    let mut ivo = IsValidOp::from_geometry(geom);
    if let Some(err) = ivo.validation_error()? {
        let c = err.coordinate();
        Ok(format!(
            "{}[{} {}]",
            err.message(),
            format_cpp_general_15(c.x),
            format_cpp_general_15(c.y)
        ))
    } else {
        Ok("Valid Geometry".to_owned())
    }
}

/// Context-aware variant of [`is_valid_reason`] (`GEOSisValidReason_r`).
pub fn is_valid_reason_with_context(ctx: &GeosContext, geom: &Geometry) -> GeosResult<String> {
    let input = ctx.convert_to_line_if_needed(geom)?;
    is_valid_reason(&input)
}

/// Validates `geom` and returns an idiomatic [`Validity`] enum.
pub fn validity_with_options(geom: &Geometry, options: IsValidOptions) -> GeosResult<Validity> {
    let mut ivo = IsValidOp::from_geometry(geom)
        .with_self_touching_ring_forming_hole_valid(options.allow_self_touching_ring_forming_hole);
    if let Some(err) = ivo.validation_error()? {
        let factory = geom.factory();
        let coord = *err.coordinate();
        let location = (!coord.is_null()).then(|| factory.create_point_xy(coord));
        Ok(Validity::Invalid {
            reason: err.message().to_owned(),
            location,
        })
    } else {
        Ok(Validity::Valid)
    }
}

/// Validates `geom` and returns structured [`ValidDetail`] (`GEOSisValidDetail_r`).
///
/// When `allow_self_touching_ring_forming_hole` is `true`, self-touching polygon rings
/// forming holes (ESRI SDE model) are accepted as valid.
pub fn is_valid_detail(
    geom: &Geometry,
    allow_self_touching_ring_forming_hole: bool,
) -> GeosResult<ValidDetail> {
    let mut ivo = IsValidOp::from_geometry(geom)
        .with_self_touching_ring_forming_hole_valid(allow_self_touching_ring_forming_hole);
    if let Some(err) = ivo.validation_error()? {
        let location = create_point_or_empty(geom, *err.coordinate());
        Ok(ValidDetail {
            valid: false,
            reason: Some(err.message().to_owned()),
            location: Some(location),
        })
    } else {
        Ok(ValidDetail {
            valid: true,
            reason: None,
            location: None,
        })
    }
}

/// C-API bitmask flag variant of [`is_valid_detail`] (`GEOSisValidDetail_r`).
#[inline]
pub fn is_valid_detail_flags(geom: &Geometry, flags: u32) -> GeosResult<ValidDetail> {
    is_valid_detail(
        geom,
        (flags & GEOSVALID_ALLOW_SELFTOUCHING_RING_FORMING_HOLE) != 0,
    )
}

/// Context-aware variant of [`is_valid_detail`] (`GEOSisValidDetail_r`).
pub fn is_valid_detail_with_context(
    ctx: &GeosContext,
    geom: &Geometry,
    allow_self_touching_ring_forming_hole: bool,
) -> GeosResult<ValidDetail> {
    let input = ctx.convert_to_line_if_needed(geom)?;
    is_valid_detail(&input, allow_self_touching_ring_forming_hole)
}

// ============================================================================
// IsSimple / IsSimpleDetail
// ============================================================================

/// Tests whether `geom` is simple under OGC SFS rules (`GEOSisSimple_r`).
#[inline]
pub fn is_simple(geom: &Geometry) -> GeosResult<bool> {
    IsSimpleOp::check_simple(geom)
}

/// Context-aware variant of [`is_simple`] (`GEOSisSimple_r`).
pub fn is_simple_with_context(ctx: &GeosContext, geom: &Geometry) -> GeosResult<bool> {
    let input = ctx.convert_to_line_if_needed(geom)?;
    is_simple(&input)
}

/// Tests simplicity of `geom` and returns witness non-simple locations
/// (`GEOSisSimpleDetail_r`).
///
/// When non-simple:
/// - If there is a single location or `find_all_locations == false`, `location` is a `Point`.
/// - Otherwise `location` is a `MultiPoint` of all non-simple locations.
pub fn is_simple_detail(geom: &Geometry, find_all_locations: bool) -> GeosResult<SimpleDetail> {
    let mut iso = IsSimpleOp::from_geometry(geom).with_find_all_locations(find_all_locations);
    let simple = iso.is_simple()?;
    if simple {
        return Ok(SimpleDetail {
            simple: true,
            location: None,
        });
    }

    let locations = iso.non_simple_locations()?;
    let factory = geom.factory();
    let location = if locations.is_empty() {
        None
    } else if locations.len() == 1 || !find_all_locations {
        Some(Geometry::Point(factory.create_point_xy(locations[0])))
    } else {
        let pts = locations
            .iter()
            .map(|&c| factory.create_point_xy(c))
            .collect();
        Some(Geometry::MultiPoint(factory.create_multi_point(pts)))
    };

    Ok(SimpleDetail {
        simple: false,
        location,
    })
}

/// Context-aware variant of [`is_simple_detail`] (`GEOSisSimpleDetail_r`).
pub fn is_simple_detail_with_context(
    ctx: &GeosContext,
    geom: &Geometry,
    find_all_locations: bool,
) -> GeosResult<SimpleDetail> {
    let input = ctx.convert_to_line_if_needed(geom)?;
    is_simple_detail(&input, find_all_locations)
}

// ============================================================================
// MakeValid
// ============================================================================

/// Repairs an invalid geometry using the default GEOS linework algorithm
/// (`GEOSMakeValid_r`), preserving input SRID.
pub fn make_valid(geom: &Geometry) -> GeosResult<Geometry> {
    let mut out = MakeValid::make_valid(geom)?;
    out.set_srid(geom.srid());
    Ok(out)
}

/// Repairs an invalid geometry using parameterized `MakeValid` (`GEOSMakeValidWithParams_r`),
/// supporting both [`MakeValidMethod::Linework`] and [`MakeValidMethod::Structure`] with
/// `keep_collapsed`, preserving input SRID.
pub fn make_valid_with_params(geom: &Geometry, params: MakeValidParams) -> GeosResult<Geometry> {
    let mut out = MakeValid::make_valid_with_params(geom, params)?;
    out.set_srid(geom.srid());
    Ok(out)
}

/// Context-aware variant of [`make_valid_with_params`] (`GEOSMakeValidWithParams_r`),
/// mirroring C-API `convertCurvesAndExecute`.
pub fn make_valid_with_context(
    ctx: &GeosContext,
    geom: &Geometry,
    params: MakeValidParams,
) -> GeosResult<Geometry> {
    let input = ctx.convert_to_line_if_needed(geom)?;
    let was_linearized = matches!(input, std::borrow::Cow::Owned(_));
    let mut out = MakeValid::make_valid_with_params(&input, params)?;
    if was_linearized {
        out = ctx.convert_to_curve_if_needed(out)?;
    }
    out.set_srid(geom.srid());
    Ok(out)
}

// ============================================================================
// Simplification (Douglas-Peucker, Topology-Preserving, PolygonHull)
// ============================================================================

/// Simplifies `geom` using the Douglas-Peucker algorithm (`GEOSSimplify_r`), matching
/// GEOS 3.15.1 `DPTransformer::createValidArea` (repairing invalid simplified polygons
/// via `BufferOp::buffer_op(&rough, 0.0)`) and preserving input SRID.
pub fn simplify(geom: &Geometry, tolerance: f64) -> GeosResult<Geometry> {
    let mut out = DouglasPeuckerSimplifier::simplify_with_area_fixer(geom, tolerance, |rough| {
        let is_valid_area = rough.dimension() == Dimension::A && IsValidOp::check_valid(&rough)?;
        if is_valid_area {
            Ok(rough)
        } else {
            BufferOp::buffer_op(&rough, 0.0)
        }
    })?;
    out.set_srid(geom.srid());
    Ok(out)
}

/// Simplifies `geom` while preserving topology and validity
/// (`GEOSTopologyPreserveSimplify_r`), preserving input SRID.
pub fn topology_preserve_simplify(geom: &Geometry, tolerance: f64) -> GeosResult<Geometry> {
    let mut out = TopologyPreservingSimplifier::simplify(geom, tolerance)?;
    out.set_srid(geom.srid());
    Ok(out)
}

/// Computes a topology-preserving outer or inner simplified polygonal hull controlled by
/// vertex count fraction (`GEOSPolygonHullSimplify_r`), preserving input SRID.
pub fn polygon_hull_simplify(
    geom: &Geometry,
    is_outer: bool,
    vertex_num_fraction: f64,
) -> GeosResult<Geometry> {
    let mut out = PolygonHullSimplifier::hull(geom, is_outer, vertex_num_fraction)?;
    out.set_srid(geom.srid());
    Ok(out)
}

/// Context-aware variant of [`polygon_hull_simplify`] (`GEOSPolygonHullSimplify_r`).
pub fn polygon_hull_simplify_with_context(
    ctx: &GeosContext,
    geom: &Geometry,
    is_outer: bool,
    vertex_num_fraction: f64,
) -> GeosResult<Geometry> {
    let input = ctx.convert_to_line_if_needed(geom)?;
    let was_linearized = matches!(input, std::borrow::Cow::Owned(_));
    let mut out = PolygonHullSimplifier::hull(&input, is_outer, vertex_num_fraction)?;
    if was_linearized {
        out = ctx.convert_to_curve_if_needed(out)?;
    }
    out.set_srid(geom.srid());
    Ok(out)
}

/// Computes a topology-preserving outer or inner simplified polygonal hull using
/// [`PolygonHullParameterMode`] (`GEOSPolygonHullSimplifyMode_r`), preserving input SRID.
pub fn polygon_hull_simplify_mode(
    geom: &Geometry,
    is_outer: bool,
    mode: PolygonHullParameterMode,
    parameter: f64,
) -> GeosResult<Geometry> {
    let mut out = match mode {
        PolygonHullParameterMode::VertexRatio => {
            PolygonHullSimplifier::hull(geom, is_outer, parameter)?
        }
        PolygonHullParameterMode::AreaRatio => {
            PolygonHullSimplifier::hull_by_area_delta(geom, is_outer, parameter)?
        }
    };
    out.set_srid(geom.srid());
    Ok(out)
}

/// C-API integer parameter-mode variant of [`polygon_hull_simplify_mode`].
#[inline]
pub fn polygon_hull_simplify_mode_i32(
    geom: &Geometry,
    is_outer: bool,
    parameter_mode: i32,
    parameter: f64,
) -> GeosResult<Geometry> {
    let mode = PolygonHullParameterMode::from_i32(parameter_mode)?;
    polygon_hull_simplify_mode(geom, is_outer, mode, parameter)
}

/// Context-aware variant of [`polygon_hull_simplify_mode`] (`GEOSPolygonHullSimplifyMode_r`).
pub fn polygon_hull_simplify_mode_with_context(
    ctx: &GeosContext,
    geom: &Geometry,
    is_outer: bool,
    mode: PolygonHullParameterMode,
    parameter: f64,
) -> GeosResult<Geometry> {
    let input = ctx.convert_to_line_if_needed(geom)?;
    let was_linearized = matches!(input, std::borrow::Cow::Owned(_));
    let mut out = polygon_hull_simplify_mode(&input, is_outer, mode, parameter)?;
    if was_linearized {
        out = ctx.convert_to_curve_if_needed(out)?;
    }
    out.set_srid(geom.srid());
    Ok(out)
}

// ============================================================================
// Hulls (Convex, Concave, ConcaveByLength, ConcaveOfPolygons)
// ============================================================================

/// Computes the convex hull of `geom` (`GEOSConvexHull_r`), preserving input SRID.
pub fn convex_hull(geom: &Geometry) -> GeosResult<Geometry> {
    let mut out = ConvexHull::compute(geom)?;
    out.set_srid(geom.srid());
    Ok(out)
}

/// Context-aware variant of [`convex_hull`] (`GEOSConvexHull_r`).
pub fn convex_hull_with_context(ctx: &GeosContext, geom: &Geometry) -> GeosResult<Geometry> {
    let input = ctx.convert_to_line_if_needed(geom)?;
    let mut out = ConvexHull::compute(&input)?;
    out.set_srid(geom.srid());
    Ok(out)
}

/// Computes the concave hull of `geom` parameterized by edge length ratio in `[0.0, 1.0]`
/// (`GEOSConcaveHull_r`), preserving input SRID.
pub fn concave_hull(geom: &Geometry, ratio: f64, allow_holes: bool) -> GeosResult<Geometry> {
    let mut out = ConcaveHull::concave_hull_by_length_ratio_with_holes(geom, ratio, allow_holes)?;
    out.set_srid(geom.srid());
    Ok(out)
}

/// Context-aware variant of [`concave_hull`] (`GEOSConcaveHull_r`).
pub fn concave_hull_with_context(
    ctx: &GeosContext,
    geom: &Geometry,
    ratio: f64,
    allow_holes: bool,
) -> GeosResult<Geometry> {
    let input = ctx.convert_to_line_if_needed(geom)?;
    let mut out = ConcaveHull::concave_hull_by_length_ratio_with_holes(&input, ratio, allow_holes)?;
    out.set_srid(geom.srid());
    Ok(out)
}

/// Computes the concave hull of `geom` parameterized by maximum edge `length`
/// (`GEOSConcaveHullByLength_r`), preserving input SRID.
pub fn concave_hull_by_length(
    geom: &Geometry,
    length: f64,
    allow_holes: bool,
) -> GeosResult<Geometry> {
    let mut out = ConcaveHull::concave_hull_by_length_with_holes(geom, length, allow_holes)?;
    out.set_srid(geom.srid());
    Ok(out)
}

/// Context-aware variant of [`concave_hull_by_length`] (`GEOSConcaveHullByLength_r`).
pub fn concave_hull_by_length_with_context(
    ctx: &GeosContext,
    geom: &Geometry,
    length: f64,
    allow_holes: bool,
) -> GeosResult<Geometry> {
    let input = ctx.convert_to_line_if_needed(geom)?;
    let mut out = ConcaveHull::concave_hull_by_length_with_holes(&input, length, allow_holes)?;
    out.set_srid(geom.srid());
    Ok(out)
}

/// Computes the concave hull of a set of polygons (`GEOSConcaveHullOfPolygons_r`),
/// preserving input SRID.
pub fn concave_hull_of_polygons(
    geom: &Geometry,
    length_ratio: f64,
    is_tight: bool,
    is_holes_allowed: bool,
) -> GeosResult<Geometry> {
    let mut out = ConcaveHullOfPolygons::concave_hull_by_length_ratio_with_options(
        geom,
        length_ratio,
        is_tight,
        is_holes_allowed,
    )?;
    out.set_srid(geom.srid());
    Ok(out)
}

/// Context-aware variant of [`concave_hull_of_polygons`] (`GEOSConcaveHullOfPolygons_r`).
pub fn concave_hull_of_polygons_with_context(
    ctx: &GeosContext,
    geom: &Geometry,
    length_ratio: f64,
    is_tight: bool,
    is_holes_allowed: bool,
) -> GeosResult<Geometry> {
    let input = ctx.convert_to_line_if_needed(geom)?;
    let mut out = ConcaveHullOfPolygons::concave_hull_by_length_ratio_with_options(
        &input,
        length_ratio,
        is_tight,
        is_holes_allowed,
    )?;
    out.set_srid(geom.srid());
    Ok(out)
}

// ============================================================================
// MRR, MBC, MinimumWidth, MIC, LEC, MinimumClearance
// ============================================================================

/// Computes the minimum-area enclosing rotated rectangle of `geom`
/// (`GEOSMinimumRotatedRectangle_r`), preserving input SRID.
pub fn minimum_rotated_rectangle(geom: &Geometry) -> GeosResult<Geometry> {
    let mut out = MinimumAreaRectangle::new(geom).get_minimum_rectangle()?;
    out.set_srid(geom.srid());
    Ok(out)
}

/// Context-aware variant of [`minimum_rotated_rectangle`] (`GEOSMinimumRotatedRectangle_r`).
pub fn minimum_rotated_rectangle_with_context(
    ctx: &GeosContext,
    geom: &Geometry,
) -> GeosResult<Geometry> {
    let input = ctx.convert_to_line_if_needed(geom)?;
    let mut out = MinimumAreaRectangle::new(&input).get_minimum_rectangle()?;
    out.set_srid(geom.srid());
    Ok(out)
}

/// Computes the Minimum Bounding Circle of `geom` (`GEOSMinimumBoundingCircle_r`),
/// returning the circle geometry, center `Point`, and radius.
pub fn minimum_bounding_circle(geom: &Geometry) -> GeosResult<MinimumBoundingCircleResult> {
    let mut mbc = MinimumBoundingCircle::new(geom);
    let mut circle = mbc.get_circle()?;
    let radius = mbc.get_radius()?;
    let factory = geom.factory();
    let center = match mbc.get_centre()? {
        Some(c) => factory.create_point_xy(c),
        None => factory.create_empty_point(false, false),
    };
    circle.set_srid(geom.srid());
    Ok(MinimumBoundingCircleResult {
        radius,
        center,
        circle,
    })
}

/// Context-aware variant of [`minimum_bounding_circle`] (`GEOSMinimumBoundingCircle_r`).
pub fn minimum_bounding_circle_with_context(
    ctx: &GeosContext,
    geom: &Geometry,
) -> GeosResult<MinimumBoundingCircleResult> {
    let input = ctx.convert_to_line_if_needed(geom)?;
    let mut res = minimum_bounding_circle(&input)?;
    res.circle.set_srid(geom.srid());
    Ok(res)
}

/// Computes the minimum width (minimum diameter) `LineString` of `geom`
/// (`GEOSMinimumWidth_r`), preserving input SRID.
pub fn minimum_width(geom: &Geometry) -> GeosResult<Geometry> {
    let mut out: Geometry = MinimumDiameter::get_minimum_diameter_of(geom)?.into();
    out.set_srid(geom.srid());
    Ok(out)
}

/// Context-aware variant of [`minimum_width`] (`GEOSMinimumWidth_r`).
pub fn minimum_width_with_context(ctx: &GeosContext, geom: &Geometry) -> GeosResult<Geometry> {
    let input = ctx.convert_to_line_if_needed(geom)?;
    let mut out: Geometry = MinimumDiameter::get_minimum_diameter_of(&input)?.into();
    out.set_srid(geom.srid());
    Ok(out)
}

/// Computes the radius `LineString` `[center, nearest_boundary_point]` of the Maximum
/// Inscribed Circle of polygonal `geom` up to `tolerance` (`GEOSMaximumInscribedCircle_r`),
/// preserving input SRID.
pub fn maximum_inscribed_circle(geom: &Geometry, tolerance: f64) -> GeosResult<Geometry> {
    let mut out: Geometry = MaximumInscribedCircle::get_radius_line_of(geom, tolerance)?.into();
    out.set_srid(geom.srid());
    Ok(out)
}

/// Context-aware variant of [`maximum_inscribed_circle`] (`GEOSMaximumInscribedCircle_r`).
pub fn maximum_inscribed_circle_with_context(
    ctx: &GeosContext,
    geom: &Geometry,
    tolerance: f64,
) -> GeosResult<Geometry> {
    let input = ctx.convert_to_line_if_needed(geom)?;
    let mut out: Geometry = MaximumInscribedCircle::get_radius_line_of(&input, tolerance)?.into();
    out.set_srid(geom.srid());
    Ok(out)
}

/// Computes the radius `LineString` `[center, nearest_obstacle_point]` of the Largest
/// Empty Circle for `obstacles` constrained to an optional polygonal `boundary` up to
/// `tolerance` (`GEOSLargestEmptyCircle_r`), preserving `obstacles`' SRID.
pub fn largest_empty_circle(
    obstacles: &Geometry,
    boundary: Option<&Geometry>,
    tolerance: f64,
) -> GeosResult<Geometry> {
    let mut out: Geometry =
        LargestEmptyCircle::get_radius_line_with_boundary(obstacles, boundary, tolerance)?.into();
    out.set_srid(obstacles.srid());
    Ok(out)
}

/// Context-aware variant of [`largest_empty_circle`] (`GEOSLargestEmptyCircle_r`).
pub fn largest_empty_circle_with_context(
    ctx: &GeosContext,
    obstacles: &Geometry,
    boundary: Option<&Geometry>,
    tolerance: f64,
) -> GeosResult<Geometry> {
    let obs = ctx.convert_to_line_if_needed(obstacles)?;
    let bnd = match boundary {
        Some(b) => Some(ctx.convert_to_line_if_needed(b)?),
        None => None,
    };
    let mut out: Geometry =
        LargestEmptyCircle::get_radius_line_with_boundary(&obs, bnd.as_deref(), tolerance)?.into();
    out.set_srid(obstacles.srid());
    Ok(out)
}

/// Computes the Minimum Clearance distance of `geom` (`GEOSMinimumClearance_r`),
/// returning `f64::INFINITY` if no minimum clearance exists.
#[inline]
pub fn minimum_clearance(geom: &Geometry) -> GeosResult<f64> {
    MinimumClearance::distance(geom)
}

/// Context-aware variant of [`minimum_clearance`] (`GEOSMinimumClearance_r`).
pub fn minimum_clearance_with_context(ctx: &GeosContext, geom: &Geometry) -> GeosResult<f64> {
    let input = ctx.convert_to_line_if_needed(geom)?;
    minimum_clearance(&input)
}

/// Computes the 2-point `LineString` realizing the Minimum Clearance of `geom`
/// (`GEOSMinimumClearanceLine_r`), or `LINESTRING EMPTY` if undefined, preserving SRID.
pub fn minimum_clearance_line(geom: &Geometry) -> GeosResult<Geometry> {
    let mut out: Geometry = MinimumClearance::line(geom)?.into();
    out.set_srid(geom.srid());
    Ok(out)
}

/// Context-aware variant of [`minimum_clearance_line`] (`GEOSMinimumClearanceLine_r`).
pub fn minimum_clearance_line_with_context(
    ctx: &GeosContext,
    geom: &Geometry,
) -> GeosResult<Geometry> {
    let input = ctx.convert_to_line_if_needed(geom)?;
    let mut out: Geometry = MinimumClearance::line(&input)?.into();
    out.set_srid(geom.srid());
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CurveToLineParams};
    use crate::geom::{GeometryFactory, GeometryTypeId};
    use crate::io::WktReader;

    fn read_wkt(wkt: &str) -> Geometry {
        WktReader::new().read(wkt).unwrap()
    }

    #[test]
    fn validity_reason_and_detail_including_esri_flag() {
        let valid_poly = read_wkt("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))");
        assert!(is_valid(&valid_poly).unwrap());
        assert_eq!(is_valid_reason(&valid_poly).unwrap(), "Valid Geometry");
        let vd = is_valid_detail(&valid_poly, false).unwrap();
        assert!(vd.valid);
        assert!(vd.reason.is_none());
        assert!(vd.location.is_none());

        // Bowtie self-intersection at (5, 5)
        let bowtie = read_wkt("POLYGON ((0 0, 10 10, 10 0, 0 10, 0 0))");
        assert!(!is_valid(&bowtie).unwrap());
        assert_eq!(is_valid_reason(&bowtie).unwrap(), "Self-intersection[5 5]");
        let vd_bad = is_valid_detail(&bowtie, false).unwrap();
        assert!(!vd_bad.valid);
        assert_eq!(vd_bad.reason.as_deref(), Some("Self-intersection"));
        assert_eq!(
            vd_bad.location.as_ref().unwrap().coordinate(),
            Some(CoordinateXY::new(5.0, 5.0))
        );

        // Inverted self-touching ring forming hole: invalid under OGC, valid with ESRI flag
        let self_touch = read_wkt("POLYGON ((0 0, 5 0, 3 4, 7 4, 5 0, 10 0, 10 10, 0 10, 0 0))");
        assert!(!is_valid_detail(&self_touch, false).unwrap().valid);
        assert!(is_valid_detail(&self_touch, true).unwrap().valid);
        assert!(
            is_valid_detail_flags(&self_touch, GEOSVALID_ALLOW_SELFTOUCHING_RING_FORMING_HOLE)
                .unwrap()
                .valid
        );

        // Formatting check for 15-significant-digit general format
        assert_eq!(format_cpp_general_15(0.0), "0");
        assert_eq!(format_cpp_general_15(5.0), "5");
        assert_eq!(format_cpp_general_15(1.0 / 3.0), "0.333333333333333");
        assert_eq!(format_cpp_general_15(0.0001), "0.0001");
        assert_eq!(format_cpp_general_15(0.00009), "9e-05");
        assert_eq!(format_cpp_general_15(1e15), "1e+15");
    }

    #[test]
    fn simplicity_and_simple_detail() {
        let simple_line = read_wkt("LINESTRING (0 0, 10 0, 10 10)");
        assert!(is_simple(&simple_line).unwrap());
        let sd_ok = is_simple_detail(&simple_line, true).unwrap();
        assert!(sd_ok.simple);
        assert!(sd_ok.location.is_none());

        // MultiLineString with two interior crossings at (5, 5) and (15, 5)
        let mls = read_wkt("MULTILINESTRING ((0 5, 20 5), (5 0, 5 10), (15 0, 15 10))");
        assert!(!is_simple(&mls).unwrap());
        let sd_one = is_simple_detail(&mls, false).unwrap();
        assert!(!sd_one.simple);
        assert_eq!(
            sd_one.location.as_ref().unwrap().geometry_type_id(),
            GeometryTypeId::Point
        );
        let sd_all = is_simple_detail(&mls, true).unwrap();
        assert!(!sd_all.simple);
        assert_eq!(
            sd_all.location.as_ref().unwrap().geometry_type_id(),
            GeometryTypeId::MultiPoint
        );
        assert_eq!(sd_all.location.as_ref().unwrap().num_geometries(), 2);
    }

    #[test]
    fn make_valid_linework_and_structure_with_keep_collapsed() {
        let mut bowtie = read_wkt("POLYGON ((0 0, 10 10, 10 0, 0 10, 0 0))");
        bowtie.set_srid(4326);

        let mv_lw = make_valid(&bowtie).unwrap();
        assert_eq!(mv_lw.srid(), 4326);
        assert!(is_valid(&mv_lw).unwrap());
        assert!((mv_lw.area() - 50.0).abs() < 1e-9);

        let params_struct = MakeValidParams::new()
            .with_method(make_valid_method_from_i32(GEOS_MAKE_VALID_STRUCTURE).unwrap())
            .with_keep_collapsed(false);
        let mv_st = make_valid_with_params(&bowtie, params_struct).unwrap();
        assert_eq!(mv_st.srid(), 4326);
        assert!(is_valid(&mv_st).unwrap());
        assert!((mv_st.area() - 50.0).abs() < 1e-9);

        // Collapsed line: structure keep_collapsed=false -> empty, true -> Point
        let collapsed = read_wkt("LINESTRING (5 5, 5 5)");
        let drop_res = make_valid_with_params(
            &collapsed,
            MakeValidParams::new()
                .with_method(MakeValidMethod::Structure)
                .with_keep_collapsed(false),
        )
        .unwrap();
        let keep_res = make_valid_with_params(
            &collapsed,
            MakeValidParams::new()
                .with_method(MakeValidMethod::Structure)
                .with_keep_collapsed(true),
        )
        .unwrap();
        assert!(drop_res.is_empty());
        assert_eq!(keep_res.geometry_type_id(), GeometryTypeId::Point);
        assert!(make_valid_method_from_i32(99).is_err());
    }

    #[test]
    fn simplify_dp_with_area_repair_tp_and_polygon_hull() {
        // Pinch-prone C-shaped polygon: DP with large tolerance can self-intersect,
        // and createValidArea (BufferOp::buffer_op(0.0)) must repair it into a valid polygon!
        let mut c_poly = read_wkt("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 6, 8 6, 8 4, 0 4, 0 0))");
        c_poly.set_srid(3857);

        let dp = simplify(&c_poly, 3.0).unwrap();
        assert_eq!(dp.srid(), 3857);
        assert!(is_valid(&dp).unwrap());

        let tp = topology_preserve_simplify(&c_poly, 3.0).unwrap();
        assert_eq!(tp.srid(), 3857);
        assert!(is_valid(&tp).unwrap());

        // PolygonHullSimplifier in both vertex-ratio and area-ratio modes
        let outer_v = polygon_hull_simplify(&c_poly, true, 0.5).unwrap();
        assert_eq!(outer_v.srid(), 3857);
        assert!(is_valid(&outer_v).unwrap());
        assert!(outer_v.area() >= c_poly.area() - 1e-9);

        let outer_a = polygon_hull_simplify_mode_i32(&c_poly, true, 2, 0.5).unwrap();
        assert_eq!(outer_a.srid(), 3857);
        assert!(is_valid(&outer_a).unwrap());
        assert!(polygon_hull_simplify_mode_i32(&c_poly, true, 99, 0.5).is_err());
    }

    #[test]
    fn hulls_and_minimum_geometries_and_clearance() {
        let mut sq = read_wkt("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))");
        sq.set_srid(4326);

        // ConvexHull
        let ch = convex_hull(&sq).unwrap();
        assert_eq!(ch.srid(), 4326);
        assert!((ch.area() - 100.0).abs() < 1e-12);

        // ConcaveHull (ratio and length)
        let mut pts = read_wkt("MULTIPOINT ((0 0), (10 0), (10 10), (0 10), (5 2))");
        pts.set_srid(4326);
        let conc_r = concave_hull(&pts, 0.5, false).unwrap();
        let conc_l = concave_hull_by_length(&pts, 8.0, false).unwrap();
        assert_eq!(conc_r.srid(), 4326);
        assert_eq!(conc_l.srid(), 4326);
        assert!(is_valid(&conc_r).unwrap());
        assert!(is_valid(&conc_l).unwrap());

        // ConcaveHullOfPolygons
        let mut mp = read_wkt(
            "MULTIPOLYGON (((0 0, 2 0, 2 2, 0 2, 0 0)), ((4 0, 6 0, 6 2, 4 2, 4 0)), ((2 4, 4 4, 4 6, 2 6, 2 4)))",
        );
        mp.set_srid(4326);
        let chp = concave_hull_of_polygons(&mp, 0.5, false, false).unwrap();
        assert_eq!(chp.srid(), 4326);
        assert!(is_valid(&chp).unwrap());

        // MRR
        let mrr = minimum_rotated_rectangle(&sq).unwrap();
        assert_eq!(mrr.srid(), 4326);
        assert!((mrr.area() - 100.0).abs() < 1e-12);

        // MBC (non-empty and empty)
        let mbc = minimum_bounding_circle(&sq).unwrap();
        assert_eq!(mbc.circle.srid(), 4326);
        assert!((mbc.radius - 50.0_f64.sqrt()).abs() < 1e-12);
        assert_eq!(mbc.center.coordinate(), Some(CoordinateXY::new(5.0, 5.0)));

        let empty_poly = read_wkt("POLYGON EMPTY");
        let mbc_empty = minimum_bounding_circle(&empty_poly).unwrap();
        assert_eq!(mbc_empty.radius, 0.0);
        assert!(mbc_empty.center.is_empty());
        assert!(mbc_empty.circle.is_empty());

        // MinimumWidth
        let mw = minimum_width(&sq).unwrap();
        assert_eq!(mw.srid(), 4326);
        assert!((mw.length() - 10.0).abs() < 1e-12);

        // MIC
        let mic = maximum_inscribed_circle(&sq, 0.01).unwrap();
        assert_eq!(mic.srid(), 4326);
        assert!((mic.length() - 5.0).abs() < 1e-12);

        // LEC (with and without explicit boundary)
        let mut obs = read_wkt("MULTIPOINT ((0 0), (10 0), (10 10), (0 10))");
        obs.set_srid(4326);
        let lec = largest_empty_circle(&obs, None, 0.01).unwrap();
        assert_eq!(lec.srid(), 4326);
        assert!((lec.length() - 50.0_f64.sqrt()).abs() <= 0.02);
        let lec_bnd = largest_empty_circle(&obs, Some(&sq), 0.01).unwrap();
        assert!((lec_bnd.length() - 50.0_f64.sqrt()).abs() <= 0.02);

        // MinimumClearance & MinimumClearanceLine
        assert!((minimum_clearance(&sq).unwrap() - 10.0).abs() < 1e-12);
        let mcl = minimum_clearance_line(&sq).unwrap();
        assert_eq!(mcl.srid(), 4326);
        assert!((mcl.length() - 10.0).abs() < 1e-12);

        let single_pt = read_wkt("POINT (3 4)");
        assert!(minimum_clearance(&single_pt).unwrap().is_infinite());
        assert!(minimum_clearance_line(&single_pt).unwrap().is_empty());

        // Context linearization smoke check on curved input
        let mut ctx = GeosContext::new();
        ctx.set_curve_to_line_params(Some(
            CurveToLineParams::from_step_size_degrees(15.0).unwrap(),
        ));
        let arc = read_wkt("CIRCULARSTRING (0 0, 1 1, 2 0)");
        assert!(is_valid_with_context(&ctx, &arc).unwrap());
        assert!(is_simple_with_context(&ctx, &arc).unwrap());
        assert!(convex_hull_with_context(&ctx, &arc).unwrap().area() > 0.0);

        // Verify unused import cleanliness via GeometryFactory
        let gf = GeometryFactory::new();
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
            ]))
            .unwrap()
            .into();
        assert!(is_simple(&line).unwrap());
    }
}
