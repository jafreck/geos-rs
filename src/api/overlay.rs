//! Safe-Rust API facades for OverlayNG (floating/precision/robust/snap-rounding), union
//! operations (unary, cascaded, disjoint-subset, coverage), precision reduction
//! (`set_precision`), snapping (`snap`), noding (`node`), rectangle clipping (`clip_by_rect`),
//! grid subdivision and intersection fractions (`subdivide_by_grid`,
//! `grid_intersection_fractions`), shared paths, line merge/dissolve, polygonization (all
//! modes), `build_area`, and `split`.
//!
//! Mirrors the corresponding GEOS 3.15.1 C-API (`capi/geos_ts_c.cpp`) and XMLTester overlay
//! operations in 100% safe, stateless Rust with SRID preservation and `Result` error handling.

use crate::core::{Envelope, GeosError, GeosResult, PrecisionModel};
use crate::geom::{Geometry, GeometryFactory, GeometryTypeId, Polygon, Surface};
use crate::noding::GeometryNoder;
use crate::ops::{BuildArea, GeometryFixer, GeometrySplitter, SharedPathsOp};
pub use crate::overlay::Matrix;
use crate::overlay::{
    heuristic_overlay_binary, BoundedGrid, DisjointSubsetUnion, GeometryPrecisionReducer,
    GeometrySnapper, GridIntersection, OverlayNG, OverlayNGRobust, OverlayOpCode, Rectangle,
    RectangleIntersection, UnaryUnionNG, UnaryUnionOp,
};
use crate::planargraph::{LineDissolver, LineMerger};
use crate::polygonize::Polygonizer;

use crate::api::context::GeosContext;

// ============================================================================
// C-API Precision Reduction Flags (`GEOS_PREC_*`)
// ============================================================================

/// Default valid-output precision reduction mode (`GEOS_PREC_VALID_OUTPUT = 0`).
pub const GEOS_PREC_VALID_OUTPUT: u32 = 0;

/// Pointwise precision reduction without topological repair (`GEOS_PREC_NO_TOPO = 1`).
///
/// Takes precedence over [`GEOS_PREC_KEEP_COLLAPSED`], matching GEOS 3.15.1.
pub const GEOS_PREC_NO_TOPO: u32 = 1;

/// Retain collapsed components during precision reduction (`GEOS_PREC_KEEP_COLLAPSED = 2`).
pub const GEOS_PREC_KEEP_COLLAPSED: u32 = 2;

/// Typed options controlling [`set_precision`] / [`Geometry::set_precision`], replacing raw
/// `GEOS_PREC_*` bitmask flags.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub struct PrecisionOptions {
    /// Repair polygonal topology via snap-rounding (`true`, default). Setting `false` selects
    /// pointwise rounding (`GEOS_PREC_NO_TOPO`), which takes precedence over `keep_collapsed`.
    pub preserve_topology: bool,
    /// Retain collapsed linear/polygonal components (`GEOS_PREC_KEEP_COLLAPSED`).
    pub keep_collapsed: bool,
}

impl Default for PrecisionOptions {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl PrecisionOptions {
    /// Creates default options (`preserve_topology = true`, `keep_collapsed = false`).
    #[inline]
    #[must_use]
    pub const fn new() -> Self {
        Self {
            preserve_topology: true,
            keep_collapsed: false,
        }
    }

    /// Builder-style setter for `preserve_topology`.
    #[inline]
    #[must_use]
    pub const fn with_preserve_topology(mut self, preserve_topology: bool) -> Self {
        self.preserve_topology = preserve_topology;
        self
    }

    /// Builder-style setter for `keep_collapsed`.
    #[inline]
    #[must_use]
    pub const fn with_keep_collapsed(mut self, keep_collapsed: bool) -> Self {
        self.keep_collapsed = keep_collapsed;
        self
    }

    /// Converts C-API `GEOS_PREC_*` bitmask flags into [`PrecisionOptions`].
    #[inline]
    #[must_use]
    pub const fn from_flags(flags: u32) -> Self {
        Self {
            preserve_topology: (flags & GEOS_PREC_NO_TOPO) == 0,
            keep_collapsed: (flags & GEOS_PREC_KEEP_COLLAPSED) != 0,
        }
    }

    /// Converts these options into C-API `GEOS_PREC_*` bitmask flags.
    #[inline]
    #[must_use]
    pub const fn to_flags(self) -> u32 {
        let mut flags = GEOS_PREC_VALID_OUTPUT;
        if !self.preserve_topology {
            flags |= GEOS_PREC_NO_TOPO;
        }
        if self.keep_collapsed {
            flags |= GEOS_PREC_KEEP_COLLAPSED;
        }
        flags
    }
}

// ============================================================================
// Internal Helpers
// ============================================================================

#[inline]
fn with_srid(mut geom: Geometry, srid: i32) -> Geometry {
    geom.set_srid(srid);
    geom
}

fn overlay_precision_model(grid_size: f64) -> GeosResult<PrecisionModel> {
    if !grid_size.is_finite() {
        return Err(GeosError::illegal_argument(
            "grid_size must be a finite number",
        ));
    }
    if grid_size == 0.0 {
        return Ok(PrecisionModel::floating());
    }
    let scale = 1.0 / grid_size;
    if !scale.is_finite() {
        return Err(GeosError::illegal_argument(
            "grid_size produces non-finite precision scale",
        ));
    }
    Ok(PrecisionModel::fixed(scale))
}

fn set_precision_model(grid_size: f64) -> GeosResult<PrecisionModel> {
    if !grid_size.is_finite() {
        return Err(GeosError::illegal_argument(
            "grid_size must be a finite number",
        ));
    }
    if grid_size == 0.0 {
        return Ok(PrecisionModel::floating());
    }
    let scale = 1.0 / grid_size.abs();
    if !scale.is_finite() {
        return Err(GeosError::illegal_argument(
            "grid_size produces non-finite precision scale",
        ));
    }
    Ok(PrecisionModel::fixed(scale))
}

fn validate_scale(scale: f64) -> GeosResult<()> {
    if !scale.is_finite() || scale == 0.0 {
        return Err(GeosError::illegal_argument(
            "precision scale must be finite and non-zero",
        ));
    }
    Ok(())
}

fn build_bounded_grid(
    xmin: f64,
    ymin: f64,
    xmax: f64,
    ymax: f64,
    nx: usize,
    ny: usize,
) -> GeosResult<BoundedGrid> {
    if !(xmin.is_finite() && ymin.is_finite() && xmax.is_finite() && ymax.is_finite()) {
        return Err(GeosError::illegal_argument(
            "Grid extent coordinates must be finite",
        ));
    }
    if nx == 0 || ny == 0 {
        return Err(GeosError::illegal_argument(
            "Grid dimensions nx and ny must be greater than 0",
        ));
    }
    let env = Envelope::from_xy(xmin, xmax, ymin, ymax);
    let dx = env.width() / (nx as f64);
    let dy = env.height() / (ny as f64);
    BoundedGrid::new(env, dx, dy)
}

fn overlay_with_grid_size(
    g1: &Geometry,
    g2: &Geometry,
    op_code: OverlayOpCode,
    grid_size: f64,
) -> GeosResult<Geometry> {
    let pm = overlay_precision_model(grid_size)?;
    let res = if !pm.is_floating() {
        OverlayNG::overlay_with_pm(g1, g2, op_code, Some(&pm))?
    } else {
        OverlayNGRobust::overlay(g1, g2, op_code)?
    };
    Ok(with_srid(res, g1.srid()))
}

fn overlay_sr(
    g1: &Geometry,
    g2: &Geometry,
    op_code: OverlayOpCode,
    scale: f64,
) -> GeosResult<Geometry> {
    validate_scale(scale)?;
    let pm = PrecisionModel::fixed(scale);
    let res = OverlayNG::overlay_with_pm(g1, g2, op_code, Some(&pm))?;
    Ok(with_srid(res, g1.srid()))
}

// ============================================================================
// Set-Theoretic Overlay Operations (HeuristicOverlay / OverlayNG / SR)
// ============================================================================

/// Computes the set-theoretic intersection of `g1` and `g2` (`GEOSIntersection`),
/// preserving `g1.srid()`.
pub fn intersection(g1: &Geometry, g2: &Geometry) -> GeosResult<Geometry> {
    let res = heuristic_overlay_binary(g1, g2, OverlayOpCode::Intersection)?;
    Ok(with_srid(res, g1.srid()))
}

/// Computes the intersection of `g1` and `g2` at fixed precision `grid_size` (or robust
/// floating precision when `grid_size == 0.0`), preserving `g1.srid()`
/// (`GEOSIntersectionPrec`).
pub fn intersection_prec(g1: &Geometry, g2: &Geometry, grid_size: f64) -> GeosResult<Geometry> {
    overlay_with_grid_size(g1, g2, OverlayOpCode::Intersection, grid_size)
}

/// Computes the snap-rounded intersection of `g1` and `g2` using fixed-precision `scale`
/// (XMLTester `intersectionsr`), preserving `g1.srid()`.
pub fn intersection_sr(g1: &Geometry, g2: &Geometry, scale: f64) -> GeosResult<Geometry> {
    overlay_sr(g1, g2, OverlayOpCode::Intersection, scale)
}

/// Computes the set-theoretic union of `g1` and `g2` (`GEOSUnion`), preserving `g1.srid()`.
pub fn union(g1: &Geometry, g2: &Geometry) -> GeosResult<Geometry> {
    let res = heuristic_overlay_binary(g1, g2, OverlayOpCode::Union)?;
    Ok(with_srid(res, g1.srid()))
}

/// Computes the union of `g1` and `g2` at fixed precision `grid_size` (or robust floating
/// precision when `grid_size == 0.0`), preserving `g1.srid()` (`GEOSUnionPrec`).
pub fn union_prec(g1: &Geometry, g2: &Geometry, grid_size: f64) -> GeosResult<Geometry> {
    overlay_with_grid_size(g1, g2, OverlayOpCode::Union, grid_size)
}

/// Computes the snap-rounded binary union of `g1` and `g2` using fixed-precision `scale`
/// (XMLTester `unionsr`), preserving `g1.srid()`.
pub fn union_sr(g1: &Geometry, g2: &Geometry, scale: f64) -> GeosResult<Geometry> {
    overlay_sr(g1, g2, OverlayOpCode::Union, scale)
}

/// Computes the unary union of all components in `g` (`GEOSUnaryUnion`), preserving
/// `g.srid()`.
pub fn unary_union(g: &Geometry) -> GeosResult<Geometry> {
    let res = UnaryUnionOp::union_geometry(g)?;
    Ok(with_srid(res, g.srid()))
}

/// Computes the robust OverlayNG unary union of `g` (`OverlayNGRobust::unary_union`),
/// preserving `g.srid()`.
pub fn unary_union_ng(g: &Geometry) -> GeosResult<Geometry> {
    let res = OverlayNGRobust::unary_union(g)?;
    Ok(with_srid(res, g.srid()))
}

/// Computes the unary union of `g` at fixed precision `grid_size` (or robust floating
/// precision when `grid_size == 0.0`), preserving `g.srid()` (`GEOSUnaryUnionPrec`).
pub fn unary_union_prec(g: &Geometry, grid_size: f64) -> GeosResult<Geometry> {
    let pm = overlay_precision_model(grid_size)?;
    let res = if !pm.is_floating() {
        UnaryUnionNG::union_with_pm(g, &pm)?
    } else {
        OverlayNGRobust::unary_union(g)?
    };
    Ok(with_srid(res, g.srid()))
}

/// Computes the snap-rounded unary union of `g` using fixed-precision `scale`
/// (XMLTester unary `unionsr`), preserving `g.srid()`.
pub fn unary_union_sr(g: &Geometry, scale: f64) -> GeosResult<Geometry> {
    validate_scale(scale)?;
    let pm = PrecisionModel::fixed(scale);
    let res = UnaryUnionNG::union_with_pm(g, &pm)?;
    Ok(with_srid(res, g.srid()))
}

/// Computes the set-theoretic difference `g1 - g2` (`GEOSDifference`), preserving
/// `g1.srid()`.
pub fn difference(g1: &Geometry, g2: &Geometry) -> GeosResult<Geometry> {
    let res = heuristic_overlay_binary(g1, g2, OverlayOpCode::Difference)?;
    Ok(with_srid(res, g1.srid()))
}

/// Computes the difference `g1 - g2` at fixed precision `grid_size` (or robust floating
/// precision when `grid_size == 0.0`), preserving `g1.srid()` (`GEOSDifferencePrec`).
pub fn difference_prec(g1: &Geometry, g2: &Geometry, grid_size: f64) -> GeosResult<Geometry> {
    overlay_with_grid_size(g1, g2, OverlayOpCode::Difference, grid_size)
}

/// Computes the snap-rounded difference `g1 - g2` using fixed-precision `scale`
/// (XMLTester `differencesr`), preserving `g1.srid()`.
pub fn difference_sr(g1: &Geometry, g2: &Geometry, scale: f64) -> GeosResult<Geometry> {
    overlay_sr(g1, g2, OverlayOpCode::Difference, scale)
}

/// Computes the symmetric difference `(g1 - g2) ∪ (g2 - g1)` (`GEOSSymDifference`),
/// preserving `g1.srid()`.
pub fn sym_difference(g1: &Geometry, g2: &Geometry) -> GeosResult<Geometry> {
    let res = heuristic_overlay_binary(g1, g2, OverlayOpCode::SymDifference)?;
    Ok(with_srid(res, g1.srid()))
}

/// Computes the symmetric difference of `g1` and `g2` at fixed precision `grid_size` (or
/// robust floating precision when `grid_size == 0.0`), preserving `g1.srid()`
/// (`GEOSSymDifferencePrec`).
pub fn sym_difference_prec(g1: &Geometry, g2: &Geometry, grid_size: f64) -> GeosResult<Geometry> {
    overlay_with_grid_size(g1, g2, OverlayOpCode::SymDifference, grid_size)
}

/// Computes the snap-rounded symmetric difference of `g1` and `g2` using fixed-precision
/// `scale` (XMLTester `symdifferencesr`), preserving `g1.srid()`.
pub fn sym_difference_sr(g1: &Geometry, g2: &Geometry, scale: f64) -> GeosResult<Geometry> {
    overlay_sr(g1, g2, OverlayOpCode::SymDifference, scale)
}

/// Computes the cascaded union of a `MultiPolygon` (`GEOSUnionCascaded`), preserving
/// `g.srid()`.
///
/// Mirrors C-API `GEOSUnionCascaded_r`: returns [`GeosError::IllegalArgument`] if `g` is not
/// a `MultiPolygon`, then delegates to [`unary_union`].
pub fn union_cascaded(g: &Geometry) -> GeosResult<Geometry> {
    if g.geometry_type_id() != GeometryTypeId::MultiPolygon {
        return Err(GeosError::illegal_argument(
            "Invalid argument (must be a MultiPolygon)",
        ));
    }
    unary_union(g)
}

/// Computes the union of disjoint connected subsets of `g` (`GEOSDisjointSubsetUnion`),
/// preserving `g.srid()`.
pub fn disjoint_subset_union(g: &Geometry) -> GeosResult<Geometry> {
    let res = DisjointSubsetUnion::union(g)?;
    Ok(with_srid(res, g.srid()))
}

/// Context-aware [`disjoint_subset_union`] applying curve linearization / reconstruction
/// (`GEOSDisjointSubsetUnion_r`).
pub fn disjoint_subset_union_with_context(ctx: &GeosContext, g: &Geometry) -> GeosResult<Geometry> {
    let input = ctx.convert_to_line_if_needed(g)?;
    let mut res = DisjointSubsetUnion::union(&input)?;
    if matches!(input, std::borrow::Cow::Owned(_)) {
        res = ctx.convert_to_curve_if_needed(res)?;
    }
    Ok(with_srid(res, g.srid()))
}

// ============================================================================
// Precision Reduction, Snapping, and Noding
// ============================================================================

/// Changes the precision model of `g` to `grid_size` (with `0.0` meaning floating precision)
/// and reduces coordinates accordingly (`GEOSGeom_setPrecision`).
///
/// `flags` is a bitmask of:
/// - [`GEOS_PREC_VALID_OUTPUT`] (`0`): valid polygonal topology via snap-rounding, removing
///   collapsed components.
/// - [`GEOS_PREC_NO_TOPO`] (`1`): pointwise rounding without topology repair (takes precedence
///   over `GEOS_PREC_KEEP_COLLAPSED`).
/// - [`GEOS_PREC_KEEP_COLLAPSED`] (`2`): retain collapsed linear/polygonal components.
pub fn set_precision(g: &Geometry, grid_size: f64, flags: u32) -> GeosResult<Geometry> {
    let new_pm = set_precision_model(grid_size)?;

    let cur_pm = g.precision_model();
    let cur_size = if cur_pm.is_floating() {
        0.0
    } else {
        1.0 / cur_pm.scale()
    };

    let gf = GeometryFactory::with_precision_and_srid(new_pm, g.srid());
    if !new_pm.is_floating() && cur_size != grid_size {
        let no_topo = (flags & GEOS_PREC_NO_TOPO) != 0;
        let keep_collapsed = (flags & GEOS_PREC_KEEP_COLLAPSED) != 0;

        let mut reducer = GeometryPrecisionReducer::with_factory(&gf);
        reducer.set_change_precision_model(true);
        reducer.set_use_area_reducer(!no_topo);
        reducer.set_pointwise(no_topo);
        reducer.set_remove_collapsed_components(!keep_collapsed);
        let res = reducer.reduce(g)?;
        Ok(with_srid(res, g.srid()))
    } else {
        Ok(gf.create_geometry(g))
    }
}

/// Snaps the vertices and segments of `g1` to the vertices of `g2` within `tolerance`
/// (`GEOSSnap`), preserving `g1.srid()`.
pub fn snap(g1: &Geometry, g2: &Geometry, tolerance: f64) -> GeosResult<Geometry> {
    if !tolerance.is_finite() {
        return Err(GeosError::illegal_argument(
            "Snap tolerance must be a finite number",
        ));
    }
    let snapper = GeometrySnapper::new(g1)?;
    let res = snapper.snap_to(g2, tolerance)?;
    Ok(with_srid(res, g1.srid()))
}

/// Fully nodes all linear and curved components of `g` into a non-overlapping edge network
/// (`GEOSNode`), preserving `g.srid()`.
pub fn node(g: &Geometry) -> GeosResult<Geometry> {
    let res = GeometryNoder::node(g)?;
    Ok(with_srid(res, g.srid()))
}

// ============================================================================
// Rectangle Clipping & Grid Subdivision / Intersection Fractions
// ============================================================================

/// Fast clipping of `g` by the axis-aligned rectangle `[xmin, xmax] x [ymin, ymax]`
/// (`GEOSClipByRect`), preserving `g.srid()`.
pub fn clip_by_rect(
    g: &Geometry,
    xmin: f64,
    ymin: f64,
    xmax: f64,
    ymax: f64,
) -> GeosResult<Geometry> {
    let rect = Rectangle::new(xmin, ymin, xmax, ymax)?;
    let res = RectangleIntersection::clip(g, &rect)?;
    Ok(with_srid(res, g.srid()))
}

/// Context-aware [`clip_by_rect`] applying curve linearization / reconstruction
/// (`GEOSClipByRect_r`).
pub fn clip_by_rect_with_context(
    ctx: &GeosContext,
    g: &Geometry,
    xmin: f64,
    ymin: f64,
    xmax: f64,
    ymax: f64,
) -> GeosResult<Geometry> {
    let input = ctx.convert_to_line_if_needed(g)?;
    let rect = Rectangle::new(xmin, ymin, xmax, ymax)?;
    let mut res = RectangleIntersection::clip(&input, &rect)?;
    if matches!(input, std::borrow::Cow::Owned(_)) {
        res = ctx.convert_to_curve_if_needed(res)?;
    }
    Ok(with_srid(res, g.srid()))
}

/// Subdivides a polygonal geometry `g` against an `nx` by `ny` regular grid over
/// `[xmin, xmax] x [ymin, ymax]` (`GEOSSubdivideByGrid`), preserving `g.srid()`.
///
/// When `include_exterior` is `true`, portions of `g` lying outside the grid extent are also
/// included in the returned `GeometryCollection`.
#[allow(clippy::too_many_arguments)]
pub fn subdivide_by_grid(
    g: &Geometry,
    xmin: f64,
    ymin: f64,
    xmax: f64,
    ymax: f64,
    nx: usize,
    ny: usize,
    include_exterior: bool,
) -> GeosResult<Geometry> {
    let grid = build_bounded_grid(xmin, ymin, xmax, ymax, nx, ny)?;
    let mut fixer = |geom: Geometry| GeometryFixer::fix(&geom);
    let res = GridIntersection::subdivide_polygon_with_fixer(
        &grid,
        g,
        include_exterior,
        Some(&mut fixer),
    )?;
    Ok(with_srid(res, g.srid()))
}

/// Context-aware [`subdivide_by_grid`] applying curve linearization / reconstruction
/// (`GEOSSubdivideByGrid_r`).
#[allow(clippy::too_many_arguments)]
pub fn subdivide_by_grid_with_context(
    ctx: &GeosContext,
    g: &Geometry,
    xmin: f64,
    ymin: f64,
    xmax: f64,
    ymax: f64,
    nx: usize,
    ny: usize,
    include_exterior: bool,
) -> GeosResult<Geometry> {
    let input = ctx.convert_to_line_if_needed(g)?;
    let grid = build_bounded_grid(xmin, ymin, xmax, ymax, nx, ny)?;
    let mut fixer = |geom: Geometry| GeometryFixer::fix(&geom);
    let mut res = GridIntersection::subdivide_polygon_with_fixer(
        &grid,
        &input,
        include_exterior,
        Some(&mut fixer),
    )?;
    if matches!(input, std::borrow::Cow::Owned(_)) {
        res = ctx.convert_to_curve_if_needed(res)?;
    }
    Ok(with_srid(res, g.srid()))
}

/// Computes the `ny` x `nx` row-major matrix of cell coverage fractions (for polygonal inputs)
/// or intersection lengths (for linear inputs) of `g` over `[xmin, xmax] x [ymin, ymax]`
/// (`GEOSGridIntersectionFractions`).
pub fn grid_intersection_fractions(
    g: &Geometry,
    xmin: f64,
    ymin: f64,
    xmax: f64,
    ymax: f64,
    nx: usize,
    ny: usize,
) -> GeosResult<Matrix<f32>> {
    let grid = build_bounded_grid(xmin, ymin, xmax, ymax, nx, ny)?;
    GridIntersection::get_intersection_fractions(&grid, g)
}

/// Convenience variant of [`grid_intersection_fractions`] returning the flat row-major
/// `Vec<f32>` of length `ny * nx`.
pub fn grid_intersection_fractions_vec(
    g: &Geometry,
    xmin: f64,
    ymin: f64,
    xmax: f64,
    ymax: f64,
    nx: usize,
    ny: usize,
) -> GeosResult<Vec<f32>> {
    Ok(grid_intersection_fractions(g, xmin, ymin, xmax, ymax, nx, ny)?.into_vec())
}

/// Context-aware [`grid_intersection_fractions`] applying
/// [`GeosContext::convert_to_line_if_needed`] (`GEOSGridIntersectionFractions_r`).
#[allow(clippy::too_many_arguments)]
pub fn grid_intersection_fractions_with_context(
    ctx: &GeosContext,
    g: &Geometry,
    xmin: f64,
    ymin: f64,
    xmax: f64,
    ymax: f64,
    nx: usize,
    ny: usize,
) -> GeosResult<Matrix<f32>> {
    let input = ctx.convert_to_line_if_needed(g)?;
    grid_intersection_fractions(&input, xmin, ymin, xmax, ymax, nx, ny)
}

// ============================================================================
// Linear Topology: SharedPaths, LineMerge, LineDissolve, Split
// ============================================================================

/// Finds paths shared between two lineal geometries (`GEOSSharedPaths`), returning a
/// 2-element `GeometryCollection` of `[same_direction_multi_line, opposite_direction_multi_line]`
/// preserving `g1.srid()`.
pub fn shared_paths(g1: &Geometry, g2: &Geometry) -> GeosResult<Geometry> {
    let res = SharedPathsOp::shared_paths_geometry(g1, g2)?;
    Ok(with_srid(res, g1.srid()))
}

/// Context-aware [`shared_paths`] applying [`GeosContext::convert_to_line_if_needed`]
/// (`GEOSSharedPaths_r`).
pub fn shared_paths_with_context(
    ctx: &GeosContext,
    g1: &Geometry,
    g2: &Geometry,
) -> GeosResult<Geometry> {
    let l1 = ctx.convert_to_line_if_needed(g1)?;
    let l2 = ctx.convert_to_line_if_needed(g2)?;
    let res = SharedPathsOp::shared_paths_geometry(&l1, &l2)?;
    Ok(with_srid(res, g1.srid()))
}

/// Merges connected linear/curved components of `g` ignoring line direction (`GEOSLineMerge`),
/// preserving `g.srid()`.
pub fn line_merge(g: &Geometry) -> GeosResult<Geometry> {
    LineMerger::merge_geometry(g, false)
}

/// Merges connected linear/curved components of `g` preserving line direction (head-to-tail
/// only) (`GEOSLineMergeDirected`), preserving `g.srid()`.
pub fn line_merge_directed(g: &Geometry) -> GeosResult<Geometry> {
    LineMerger::merge_geometry(g, true)
}

/// Dissolves a set of linear components into a set of maximal-length, non-duplicate
/// `LineString`s (`LineDissolver::dissolve`), preserving `g.srid()`.
pub fn line_dissolve(g: &Geometry) -> Geometry {
    let res = LineDissolver::dissolve(g);
    with_srid(res, g.srid())
}

/// Splits `g` using `blade` (`GEOSSplit` / `GeometrySplitter::split`), preserving `g.srid()`.
pub fn split(g: &Geometry, blade: &Geometry) -> GeosResult<Geometry> {
    let res = GeometrySplitter::split(g, blade)?;
    Ok(with_srid(res, g.srid()))
}

// ============================================================================
// Polygonization (All Modes) & BuildArea
// ============================================================================

/// Full polygonization output returned by [`polygonize_full`], matching
/// `GEOSPolygonize_full_r`.
#[derive(Debug, Clone)]
pub struct PolygonizeFullResult {
    /// `GeometryCollection` of all polygons/surfaces formed.
    pub polygons: Geometry,
    /// `GeometryCollection` of cut edges (connected at both ends, not bounding any polygon).
    pub cuts: Geometry,
    /// `GeometryCollection` of dangling lines.
    pub dangles: Geometry,
    /// `GeometryCollection` of lines forming invalid rings.
    pub invalid_rings: Geometry,
}

fn first_non_zero_srid(geoms: &[&Geometry]) -> i32 {
    geoms
        .iter()
        .map(|g| g.srid())
        .find(|&s| s != 0)
        .unwrap_or(0)
}

/// Polygonizes a slice of geometries (`GEOSPolygonize`), returning a `GeometryCollection` of
/// all formed surfaces (`Polygon` or `CurvePolygon`) with the first non-zero input SRID.
pub fn polygonize(geoms: &[&Geometry]) -> GeosResult<Geometry> {
    polygonize_iter(geoms.iter().copied())
}

/// Streaming zero-copy polygonizer accepting any iterator of [`AsGeometryRef`] items.
pub(crate) fn polygonize_iter<G: crate::geom::AsGeometryRef>(
    geoms: impl IntoIterator<Item = G>,
) -> GeosResult<Geometry> {
    let mut plgnzr = Polygonizer::new();
    let mut srid = 0;
    let mut factory: Option<GeometryFactory> = None;
    for g in geoms {
        let g_ref = g.as_geometry_ref();
        if factory.is_none() {
            factory = Some(g_ref.factory());
        }
        if srid == 0 && g_ref.srid() != 0 {
            srid = g_ref.srid();
        }
        plgnzr.add_ref(g_ref)?;
    }
    let factory = factory.unwrap_or_default();
    let surfaces: Vec<Geometry> = plgnzr.get_surfaces()?.into_iter().map(Into::into).collect();
    let out: Geometry = factory.create_geometry_collection(surfaces).into();
    Ok(with_srid(out, srid))
}

/// Convenience wrapper for [`polygonize`] accepting a single [`Geometry`] (e.g. a
/// `MultiLineString` or `GeometryCollection`).
pub fn polygonize_geometry(g: &Geometry) -> GeosResult<Geometry> {
    polygonize(&[g])
}

/// Polygonizes a slice of geometries into a single valid polygonal geometry
/// (`GEOSPolygonize_valid`), extracting only an edge-disjoint polygonal subset
/// (`extractOnlyPolygonal = true`).
///
/// Mirrors `GEOSPolygonize_valid_r`:
/// - `0` surfaces => empty `GeometryCollection`
/// - `1` surface => that `Polygon` or `CurvePolygon`
/// - `>1` surfaces => `MultiSurface` if any surface has curved components, else `MultiPolygon`
pub fn polygonize_valid(geoms: &[&Geometry]) -> GeosResult<Geometry> {
    let mut plgnzr = Polygonizer::only_polygonal();
    for g in geoms {
        plgnzr.add(g)?;
    }
    let srid = first_non_zero_srid(geoms);
    let factory = geoms
        .first()
        .map_or_else(GeometryFactory::new, |g| g.factory());

    let mut surfaces = plgnzr.get_surfaces()?;
    let out: Geometry = if surfaces.is_empty() {
        factory.create_empty_geometry_collection().into()
    } else if surfaces.len() == 1 {
        surfaces.pop().expect("len == 1").into()
    } else if surfaces.iter().any(Surface::has_curved_components) {
        factory.create_multi_surface(surfaces).into()
    } else {
        let mut polys: Vec<Polygon> = Vec::with_capacity(surfaces.len());
        for s in surfaces {
            match s {
                Surface::Polygon(p) => polys.push(p),
                Surface::CurvePolygon(_) => {
                    return Err(GeosError::topology(
                        "Unexpected CurvePolygon in non-curved polygonize_valid result",
                    ));
                }
            }
        }
        factory.create_multi_polygon(polys).into()
    };

    Ok(with_srid(out, srid))
}

/// Convenience wrapper for [`polygonize_valid`] accepting a single [`Geometry`].
pub fn polygonize_valid_geometry(g: &Geometry) -> GeosResult<Geometry> {
    polygonize_valid(&[g])
}

/// Extracts cut edges found during polygonization of `geoms` (`GEOSPolygonizer_getCutEdges`),
/// returning a `GeometryCollection` preserving the first non-zero input SRID.
pub fn polygonizer_get_cut_edges(geoms: &[&Geometry]) -> GeosResult<Geometry> {
    let mut plgnzr = Polygonizer::new();
    for g in geoms {
        plgnzr.add(g)?;
    }
    let srid = first_non_zero_srid(geoms);
    let factory = geoms
        .first()
        .map_or_else(GeometryFactory::new, |g| g.factory());
    let cut_geoms: Vec<Geometry> = plgnzr
        .get_cut_edges()?
        .iter()
        .cloned()
        .map(Into::into)
        .collect();
    let out: Geometry = factory.create_geometry_collection(cut_geoms).into();
    Ok(with_srid(out, srid))
}

/// Convenience wrapper for [`polygonizer_get_cut_edges`] accepting a single [`Geometry`].
pub fn polygonizer_get_cut_edges_geometry(g: &Geometry) -> GeosResult<Geometry> {
    polygonizer_get_cut_edges(&[g])
}

/// Performs full polygonization of `g` (`GEOSPolygonize_full`), returning formed polygons,
/// cut edges, dangles, and invalid ring lines as four `GeometryCollection`s all preserving
/// `g.srid()`.
pub fn polygonize_full(g: &Geometry) -> GeosResult<PolygonizeFullResult> {
    let mut plgnzr = Polygonizer::new();
    for i in 0..g.num_geometries() {
        if let Some(sub) = g.geometry_n(i) {
            plgnzr.add_ref(sub)?;
        }
    }

    let srid = g.srid();
    let factory = g.factory();

    let cuts_vec: Vec<Geometry> = plgnzr
        .get_cut_edges()?
        .iter()
        .cloned()
        .map(Into::into)
        .collect();
    let dangles_vec: Vec<Geometry> = plgnzr
        .get_dangles()?
        .iter()
        .cloned()
        .map(Into::into)
        .collect();
    let invalid_vec: Vec<Geometry> = plgnzr
        .get_invalid_ring_lines()?
        .iter()
        .cloned()
        .map(Into::into)
        .collect();
    let polys_vec: Vec<Geometry> = plgnzr.get_surfaces()?.into_iter().map(Into::into).collect();

    Ok(PolygonizeFullResult {
        polygons: with_srid(factory.create_geometry_collection(polys_vec).into(), srid),
        cuts: with_srid(factory.create_geometry_collection(cuts_vec).into(), srid),
        dangles: with_srid(factory.create_geometry_collection(dangles_vec).into(), srid),
        invalid_rings: with_srid(factory.create_geometry_collection(invalid_vec).into(), srid),
    })
}

/// Builds an areal geometry (`Polygon` or `MultiPolygon`) from nested linework using
/// even-odd nesting semantics (`GEOSBuildArea`), preserving `g.srid()`.
pub fn build_area(g: &Geometry) -> GeosResult<Geometry> {
    let res = BuildArea::build_area(g)?;
    Ok(with_srid(res, g.srid()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateXY, PrecisionModelType};
    use crate::io::WktReader;
    use crate::valid::IsValidOp;

    fn wkt(s: &str) -> Geometry {
        WktReader::new().read(s).unwrap()
    }

    fn wkt_srid(s: &str, srid: i32) -> Geometry {
        let mut g = wkt(s);
        g.set_srid(srid);
        g
    }

    #[test]
    fn overlay_boolean_precision_sr_and_union_families() {
        let a = wkt_srid("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))", 4326);
        let b = wkt_srid("POLYGON ((5 5, 15 5, 15 15, 5 15, 5 5))", 3857);

        let inter = intersection(&a, &b).unwrap();
        let uni = union(&a, &b).unwrap();
        let diff = difference(&a, &b).unwrap();
        let sym = sym_difference(&a, &b).unwrap();

        assert_eq!(inter.srid(), 4326);
        assert_eq!(uni.srid(), 4326);
        assert_eq!(diff.srid(), 4326);
        assert_eq!(sym.srid(), 4326);
        assert!((inter.area() - 25.0).abs() < 1e-10);
        assert!((uni.area() - 175.0).abs() < 1e-10);
        assert!((diff.area() - 75.0).abs() < 1e-10);
        assert!((sym.area() - 150.0).abs() < 1e-10);

        // Precision overlays (grid_size = 0.0 and grid_size = 1.0)
        let a_frac = wkt_srid(
            "POLYGON ((0.1 0.1, 10.1 0.1, 10.1 10.1, 0.1 10.1, 0.1 0.1))",
            4326,
        );
        let b_frac = wkt_srid(
            "POLYGON ((4.9 4.9, 14.9 4.9, 14.9 14.9, 4.9 14.9, 4.9 4.9))",
            4326,
        );

        let inter_p0 = intersection_prec(&a_frac, &b_frac, 0.0).unwrap();
        let inter_p1 = intersection_prec(&a_frac, &b_frac, 1.0).unwrap();
        let uni_p1 = union_prec(&a_frac, &b_frac, 1.0).unwrap();
        let diff_p1 = difference_prec(&a_frac, &b_frac, 1.0).unwrap();
        let sym_p1 = sym_difference_prec(&a_frac, &b_frac, 1.0).unwrap();
        assert_eq!(inter_p0.srid(), 4326);
        assert!((inter_p1.area() - 25.0).abs() < 1e-10);
        assert!((uni_p1.area() - 175.0).abs() < 1e-10);
        assert!((diff_p1.area() - 75.0).abs() < 1e-10);
        assert!((sym_p1.area() - 150.0).abs() < 1e-10);
        assert!(intersection_prec(&a, &b, f64::NAN).is_err());

        // Snap-rounding overlays (XMLTester *sr)
        assert!((intersection_sr(&a_frac, &b_frac, 1.0).unwrap().area() - 25.0).abs() < 1e-10);
        assert!((union_sr(&a_frac, &b_frac, 1.0).unwrap().area() - 175.0).abs() < 1e-10);
        assert!((difference_sr(&a_frac, &b_frac, 1.0).unwrap().area() - 75.0).abs() < 1e-10);
        assert!((sym_difference_sr(&a_frac, &b_frac, 1.0).unwrap().area() - 150.0).abs() < 1e-10);
        assert!(intersection_sr(&a, &b, 0.0).is_err());

        // Unary / Cascaded / DisjointSubset unions
        let mp = wkt_srid(
            "MULTIPOLYGON (((0 0, 6 0, 6 6, 0 6, 0 0)), ((4 0, 10 0, 10 6, 4 6, 4 0)), ((30 0, 34 0, 34 4, 30 4, 30 0)))",
            4326,
        );
        let u1 = unary_union(&mp).unwrap();
        let u2 = unary_union_ng(&mp).unwrap();
        let u3 = unary_union_prec(&mp, 0.5).unwrap();
        let u4 = unary_union_sr(&mp, 1.0).unwrap();
        let u5 = union_cascaded(&mp).unwrap();
        let u6 = disjoint_subset_union(&mp).unwrap();
        for g in [&u1, &u2, &u3, &u4, &u5, &u6] {
            assert_eq!(g.srid(), 4326);
            assert!((g.area() - 76.0).abs() < 1e-10);
            assert!(IsValidOp::check_valid(g).unwrap());
        }

        // union_cascaded rejects non-MultiPolygon
        assert!(union_cascaded(&a).is_err());
    }

    #[test]
    fn set_precision_snap_node_clip_and_grid() {
        // set_precision modes: VALID_OUTPUT, KEEP_COLLAPSED, NO_TOPO, grid_size = 0
        let tiny_line = wkt_srid("LINESTRING (1.1 2.1, 1.2 2.2)", 4326);
        let removed = set_precision(&tiny_line, 1.0, GEOS_PREC_VALID_OUTPUT).unwrap();
        assert!(removed.is_empty());
        assert_eq!(removed.srid(), 4326);
        assert_eq!(
            removed.precision_model().model_type(),
            PrecisionModelType::Fixed
        );

        let kept = set_precision(&tiny_line, 1.0, GEOS_PREC_KEEP_COLLAPSED).unwrap();
        assert!(!kept.is_empty());
        assert_eq!(kept.num_points(), 2);

        let pointwise = set_precision(&tiny_line, 1.0, GEOS_PREC_NO_TOPO).unwrap();
        assert_eq!(pointwise.num_points(), 2);
        assert_eq!(
            pointwise.coordinates().get_xy(0),
            CoordinateXY::new(1.0, 2.0)
        );

        let reset_float = set_precision(&pointwise, 0.0, GEOS_PREC_VALID_OUTPUT).unwrap();
        assert!(reset_float.precision_model().is_floating());
        assert_eq!(reset_float.srid(), 4326);
        assert!(set_precision(&tiny_line, f64::INFINITY, 0).is_err());

        // snap
        let l1 = wkt_srid("LINESTRING (0 0, 10 0)", 4326);
        let l2 = wkt("POINT (5 0.2)");
        let snapped = snap(&l1, &l2, 0.5).unwrap();
        assert_eq!(snapped.srid(), 4326);
        assert_eq!(snapped.num_points(), 3);
        assert!(snap(&l1, &l2, f64::NAN).is_err());

        // node
        let x_lines = wkt_srid("MULTILINESTRING ((0 0, 10 10), (0 10, 10 0))", 4326);
        let noded = node(&x_lines).unwrap();
        assert_eq!(noded.srid(), 4326);
        assert_eq!(noded.num_geometries(), 4);

        // clip_by_rect
        let sq = wkt_srid("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))", 4326);
        let clipped = clip_by_rect(&sq, 2.0, 2.0, 8.0, 8.0).unwrap();
        assert_eq!(clipped.srid(), 4326);
        assert!((clipped.area() - 36.0).abs() < 1e-10);
        assert!(clip_by_rect(&sq, 5.0, 0.0, 5.0, 10.0).is_err());

        // subdivide_by_grid & grid_intersection_fractions
        let sub = subdivide_by_grid(&sq, 0.0, 0.0, 10.0, 10.0, 2, 2, false).unwrap();
        assert_eq!(sub.srid(), 4326);
        assert_eq!(sub.num_geometries(), 4);
        assert!((sub.area() - 100.0).abs() < 1e-10);

        let fracs = grid_intersection_fractions(&sq, 0.0, 0.0, 20.0, 10.0, 2, 1).unwrap();
        assert_eq!(fracs.num_rows(), 1);
        assert_eq!(fracs.num_cols(), 2);
        assert!((fracs[(0, 0)] - 1.0).abs() < 1e-5);
        assert!(fracs[(0, 1)].abs() < 1e-5);

        let fracs_vec = grid_intersection_fractions_vec(&sq, 0.0, 0.0, 20.0, 10.0, 2, 1).unwrap();
        assert_eq!(fracs_vec.len(), 2);
        assert!(subdivide_by_grid(&sq, 0.0, 0.0, 10.0, 10.0, 0, 2, false).is_err());
        assert!(grid_intersection_fractions(&sq, 0.0, 0.0, 10.0, 10.0, 2, 0).is_err());
    }

    #[test]
    fn shared_paths_line_merge_dissolve_split_polygonize_and_build_area() {
        // shared_paths
        let a = wkt_srid("LINESTRING (0 0, 10 0)", 4326);
        let b = wkt("MULTILINESTRING ((2 0, 5 0), (9 0, 6 0))");
        let sp = shared_paths(&a, &b).unwrap();
        assert_eq!(sp.srid(), 4326);
        assert_eq!(sp.num_geometries(), 2);
        assert!((sp.geometry_n(0).unwrap().length() - 3.0).abs() < 1e-10);
        assert!((sp.geometry_n(1).unwrap().length() - 3.0).abs() < 1e-10);

        // line_merge vs line_merge_directed
        let opposing = wkt_srid("MULTILINESTRING ((0 0, 1 0), (2 0, 1 0))", 4326);
        let merged = line_merge(&opposing).unwrap();
        let merged_dir = line_merge_directed(&opposing).unwrap();
        assert_eq!(merged.srid(), 4326);
        assert_eq!(merged_dir.srid(), 4326);
        assert_eq!(merged.num_geometries(), 1);
        assert_eq!(merged_dir.num_geometries(), 2);

        // line_dissolve
        let dup_edges = wkt_srid(
            "GEOMETRYCOLLECTION (POLYGON ((0 0, 1 0, 1 1, 0 1, 0 0)), POLYGON ((1 0, 2 0, 2 1, 1 1, 1 0)))",
            4326,
        );
        let dissolved = line_dissolve(&dup_edges);
        assert_eq!(dissolved.srid(), 4326);
        assert_eq!(dissolved.num_geometries(), 3);

        // split
        let poly = wkt_srid("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))", 4326);
        let blade = wkt("LINESTRING (5 -1, 5 11)");
        let split_res = split(&poly, &blade).unwrap();
        assert_eq!(split_res.srid(), 4326);
        assert_eq!(split_res.num_geometries(), 2);
        assert!((split_res.area() - 100.0).abs() < 1e-10);

        // polygonize (all modes) + build_area
        // Two properly noded squares joined by a cut-edge bridge (4,2)-(6,2) plus a dangle (10,4)-(12,6)
        let lines = wkt_srid(
            "MULTILINESTRING (
                (4 2, 4 4, 0 4, 0 0, 4 0, 4 2),
                (4 2, 6 2),
                (6 2, 6 0, 10 0, 10 4),
                (10 4, 6 4, 6 2),
                (10 4, 12 6)
            )",
            4326,
        );
        let p_all = polygonize_geometry(&lines).unwrap();
        assert_eq!(p_all.srid(), 4326);
        assert_eq!(p_all.geometry_type_id(), GeometryTypeId::GeometryCollection);
        assert_eq!(p_all.num_geometries(), 2);
        assert!((p_all.area() - 32.0).abs() < 1e-10);

        let p_valid = polygonize_valid_geometry(&lines).unwrap();
        assert_eq!(p_valid.srid(), 4326);
        assert_eq!(p_valid.geometry_type_id(), GeometryTypeId::MultiPolygon);
        assert!((p_valid.area() - 32.0).abs() < 1e-10);

        let cuts = polygonizer_get_cut_edges_geometry(&lines).unwrap();
        assert_eq!(cuts.srid(), 4326);
        assert_eq!(cuts.num_geometries(), 1);

        let full = polygonize_full(&lines).unwrap();
        assert_eq!(full.polygons.srid(), 4326);
        assert_eq!(full.polygons.num_geometries(), 2);
        assert_eq!(full.cuts.num_geometries(), 1);
        assert_eq!(full.dangles.num_geometries(), 1);
        assert_eq!(full.invalid_rings.num_geometries(), 0);

        // build_area on donut linework
        let donut_lines = wkt_srid(
            "MULTILINESTRING ((0 0, 10 0, 10 10, 0 10, 0 0), (3 3, 7 3, 7 7, 3 7, 3 3))",
            4326,
        );
        let area_geom = build_area(&donut_lines).unwrap();
        assert_eq!(area_geom.srid(), 4326);
        assert_eq!(area_geom.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((area_geom.area() - 84.0).abs() < 1e-10);
    }
}
