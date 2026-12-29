//! DE-9IM spatial predicates (`RelateNG`, all 4 `BoundaryNodeRule`s, pattern matching),
//! equality / distance predicates, and [`PreparedGeometry`] facades (predicates, distance,
//! `nearest_points`, XY fast paths, suite & batch helpers).
//!
//! Mirrors the C-API predicate and prepared-geometry surface from `capi/geos_ts_c.cpp`
//! (`GEOSDisjoint`, `GEOSTouches`, `GEOSIntersects`, `GEOSCrosses`, `GEOSWithin`,
//! `GEOSContains`, `GEOSOverlaps`, `GEOSCovers`, `GEOSCoveredBy`, `GEOSEquals`,
//! `GEOSEqualsExact`, `GEOSEqualsIdentical`, `GEOSDistanceWithin`, `GEOSRelate`,
//! `GEOSRelatePattern`, `GEOSRelatePatternMatch`, `GEOSRelateBoundaryNodeRule`,
//! `GEOSPrepare`, and all `GEOSPrepared*` operations) in 100% safe, stateless Rust.

use crate::algorithm::{DistanceOp, SimplePointInAreaLocator};
pub use crate::core::{
    BoundaryNodeRule, CoordinateSequence, Dimension, GeosError, GeosResult, IntersectionMatrix,
};
use crate::geom::Geometry;
pub use crate::relate::{
    PreparedGeometry, PreparedGeometryFactory, PreparedGeometryOps, PreparedRelateNG, RelateNG,
    RelateOp, RelatePredicate, TopologyPredicate,
};

use crate::api::context::GeosContext;

// ============================================================================
// C-API BoundaryNodeRule Constants & Conversions
// ============================================================================

/// Mod-2 boundary node rule (`GEOSRELATE_BNR_MOD2 = 1`).
pub const GEOSRELATE_BNR_MOD2: i32 = 1;

/// OGC SFS boundary node rule, identical to Mod-2 (`GEOSRELATE_BNR_OGC = 1`).
pub const GEOSRELATE_BNR_OGC: i32 = 1;

/// Endpoint boundary node rule (`GEOSRELATE_BNR_ENDPOINT = 2`).
pub const GEOSRELATE_BNR_ENDPOINT: i32 = 2;

/// Multivalent endpoint boundary node rule (`GEOSRELATE_BNR_MULTIVALENT_ENDPOINT = 3`).
pub const GEOSRELATE_BNR_MULTIVALENT_ENDPOINT: i32 = 3;

/// Monovalent endpoint boundary node rule (`GEOSRELATE_BNR_MONOVALENT_ENDPOINT = 4`).
pub const GEOSRELATE_BNR_MONOVALENT_ENDPOINT: i32 = 4;

/// Converts a GEOS C-API `GEOSRelateBoundaryNodeRules` integer code (`1..=4`) into a
/// [`BoundaryNodeRule`].
#[inline]
pub fn boundary_node_rule_from_i32(rule: i32) -> GeosResult<BoundaryNodeRule> {
    BoundaryNodeRule::from_code(rule)
}

// ============================================================================
// Named Spatial Predicates (RelateNG, Mod-2 / OGC SFS)
// ============================================================================

/// Tests whether `g1` and `g2` are disjoint (`GEOSDisjoint`).
///
/// Mirrors C++ `Geometry::disjoint`: when either geometry contains curved types, delegates to
/// `!intersects(g1, g2)` so envelope-disjoint curved pairs and puntal-vs-areal curved pairs
/// match GEOS 3.15.1 semantics.
#[inline]
pub fn disjoint(g1: &Geometry, g2: &Geometry) -> GeosResult<bool> {
    if g1.has_curved_types() || g2.has_curved_types() {
        return Ok(!intersects(g1, g2)?);
    }
    RelateNG::disjoint(g1, g2)
}

/// Context-aware [`disjoint`] applying [`GeosContext::convert_to_line_if_needed`]
/// (`GEOSDisjoint_r`).
pub fn disjoint_with_context(ctx: &GeosContext, g1: &Geometry, g2: &Geometry) -> GeosResult<bool> {
    let l1 = ctx.convert_to_line_if_needed(g1)?;
    let l2 = ctx.convert_to_line_if_needed(g2)?;
    disjoint(&l1, &l2)
}

/// Tests whether `g1` touches `g2` (`GEOSTouches`).
#[inline]
pub fn touches(g1: &Geometry, g2: &Geometry) -> GeosResult<bool> {
    RelateNG::touches(g1, g2)
}

/// Context-aware [`touches`] applying [`GeosContext::convert_to_line_if_needed`]
/// (`GEOSTouches_r`).
pub fn touches_with_context(ctx: &GeosContext, g1: &Geometry, g2: &Geometry) -> GeosResult<bool> {
    let l1 = ctx.convert_to_line_if_needed(g1)?;
    let l2 = ctx.convert_to_line_if_needed(g2)?;
    RelateNG::touches(&l1, &l2)
}

/// Tests whether `g1` intersects `g2` (`GEOSIntersects`).
///
/// Mirrors C++ `Geometry::intersects`: short-circuits on disjoint envelopes and evaluates
/// strictly areal vs. puntal curved-geometry pairs directly via
/// [`SimplePointInAreaLocator::is_any_point_contained`].
pub fn intersects(g1: &Geometry, g2: &Geometry) -> GeosResult<bool> {
    if !g1.envelope_internal().intersects(g2.envelope_internal()) {
        return Ok(false);
    }
    if g1.has_curved_types() || g2.has_curved_types() {
        if g1.is_dimension_strict(Dimension::A) && g2.dimension() == Dimension::P {
            return Ok(SimplePointInAreaLocator::is_any_point_contained(g2, g1));
        }
        if g2.is_dimension_strict(Dimension::A) && g1.dimension() == Dimension::P {
            return Ok(SimplePointInAreaLocator::is_any_point_contained(g1, g2));
        }
    }
    RelateNG::intersects(g1, g2)
}

/// Context-aware [`intersects`] applying [`GeosContext::convert_to_line_if_needed`]
/// (`GEOSIntersects_r`).
pub fn intersects_with_context(
    ctx: &GeosContext,
    g1: &Geometry,
    g2: &Geometry,
) -> GeosResult<bool> {
    let l1 = ctx.convert_to_line_if_needed(g1)?;
    let l2 = ctx.convert_to_line_if_needed(g2)?;
    intersects(&l1, &l2)
}

/// Tests whether `g1` crosses `g2` (`GEOSCrosses`).
#[inline]
pub fn crosses(g1: &Geometry, g2: &Geometry) -> GeosResult<bool> {
    RelateNG::crosses(g1, g2)
}

/// Context-aware [`crosses`] applying [`GeosContext::convert_to_line_if_needed`]
/// (`GEOSCrosses_r`).
pub fn crosses_with_context(ctx: &GeosContext, g1: &Geometry, g2: &Geometry) -> GeosResult<bool> {
    let l1 = ctx.convert_to_line_if_needed(g1)?;
    let l2 = ctx.convert_to_line_if_needed(g2)?;
    RelateNG::crosses(&l1, &l2)
}

/// Tests whether `g1` is within `g2` (`GEOSWithin`).
#[inline]
pub fn within(g1: &Geometry, g2: &Geometry) -> GeosResult<bool> {
    RelateNG::within(g1, g2)
}

/// Context-aware [`within`] applying [`GeosContext::convert_to_line_if_needed`]
/// (`GEOSWithin_r`).
pub fn within_with_context(ctx: &GeosContext, g1: &Geometry, g2: &Geometry) -> GeosResult<bool> {
    let l1 = ctx.convert_to_line_if_needed(g1)?;
    let l2 = ctx.convert_to_line_if_needed(g2)?;
    RelateNG::within(&l1, &l2)
}

/// Tests whether `g1` contains `g2` (`GEOSContains`).
#[inline]
pub fn contains(g1: &Geometry, g2: &Geometry) -> GeosResult<bool> {
    RelateNG::contains(g1, g2)
}

/// Context-aware [`contains`] applying [`GeosContext::convert_to_line_if_needed`]
/// (`GEOSContains_r`).
pub fn contains_with_context(ctx: &GeosContext, g1: &Geometry, g2: &Geometry) -> GeosResult<bool> {
    let l1 = ctx.convert_to_line_if_needed(g1)?;
    let l2 = ctx.convert_to_line_if_needed(g2)?;
    RelateNG::contains(&l1, &l2)
}

/// Tests whether `g1` overlaps `g2` (`GEOSOverlaps`).
#[inline]
pub fn overlaps(g1: &Geometry, g2: &Geometry) -> GeosResult<bool> {
    RelateNG::overlaps(g1, g2)
}

/// Context-aware [`overlaps`] applying [`GeosContext::convert_to_line_if_needed`]
/// (`GEOSOverlaps_r`).
pub fn overlaps_with_context(ctx: &GeosContext, g1: &Geometry, g2: &Geometry) -> GeosResult<bool> {
    let l1 = ctx.convert_to_line_if_needed(g1)?;
    let l2 = ctx.convert_to_line_if_needed(g2)?;
    RelateNG::overlaps(&l1, &l2)
}

/// Tests whether `g1` covers `g2` (`GEOSCovers`).
#[inline]
pub fn covers(g1: &Geometry, g2: &Geometry) -> GeosResult<bool> {
    RelateNG::covers(g1, g2)
}

/// Context-aware [`covers`] applying [`GeosContext::convert_to_line_if_needed`]
/// (`GEOSCovers_r`).
pub fn covers_with_context(ctx: &GeosContext, g1: &Geometry, g2: &Geometry) -> GeosResult<bool> {
    let l1 = ctx.convert_to_line_if_needed(g1)?;
    let l2 = ctx.convert_to_line_if_needed(g2)?;
    RelateNG::covers(&l1, &l2)
}

/// Tests whether `g1` is covered by `g2` (`GEOSCoveredBy`).
#[inline]
pub fn covered_by(g1: &Geometry, g2: &Geometry) -> GeosResult<bool> {
    RelateNG::covered_by(g1, g2)
}

/// Context-aware [`covered_by`] applying [`GeosContext::convert_to_line_if_needed`]
/// (`GEOSCoveredBy_r`).
pub fn covered_by_with_context(
    ctx: &GeosContext,
    g1: &Geometry,
    g2: &Geometry,
) -> GeosResult<bool> {
    let l1 = ctx.convert_to_line_if_needed(g1)?;
    let l2 = ctx.convert_to_line_if_needed(g2)?;
    RelateNG::covered_by(&l1, &l2)
}

/// Tests whether `g1` and `g2` are topologically equal (`GEOSEquals` / `equalsTopo`).
#[inline]
pub fn equals(g1: &Geometry, g2: &Geometry) -> GeosResult<bool> {
    RelateNG::equals_topo(g1, g2)
}

/// Alias for [`equals`] matching JTS / XMLTester `equalstopo`.
#[inline]
pub fn equals_topo(g1: &Geometry, g2: &Geometry) -> GeosResult<bool> {
    RelateNG::equals_topo(g1, g2)
}

/// Context-aware [`equals`] applying [`GeosContext::convert_to_line_if_needed`]
/// (`GEOSEquals_r`).
pub fn equals_with_context(ctx: &GeosContext, g1: &Geometry, g2: &Geometry) -> GeosResult<bool> {
    let l1 = ctx.convert_to_line_if_needed(g1)?;
    let l2 = ctx.convert_to_line_if_needed(g2)?;
    RelateNG::equals_topo(&l1, &l2)
}

// ============================================================================
// Structural Equality & Distance-Within Predicates
// ============================================================================

/// Tests whether `g1` and `g2` have identical structure and vertex coordinates within
/// `tolerance` (`GEOSEqualsExact`).
#[inline]
pub fn equals_exact(g1: &Geometry, g2: &Geometry, tolerance: f64) -> bool {
    g1.equals_exact(g2, tolerance)
}

/// Tests whether `g1` and `g2` are structurally and coordinate-wise identical across all
/// dimensions including Z/M and `NaN` bit equivalence (`GEOSEqualsIdentical`).
#[inline]
pub fn equals_identical(g1: &Geometry, g2: &Geometry) -> bool {
    g1.equals_identical(g2)
}

/// Tests whether normalized copies of `g1` and `g2` are exactly equal (matching XMLTester
/// `equalsnorm`).
#[inline]
pub fn equals_norm(g1: &Geometry, g2: &Geometry) -> bool {
    g1.normalized().equals_exact_zero(&g2.normalized())
}

/// Tests whether the minimum Euclidean distance between `g1` and `g2` is less than or equal
/// to `distance` (`GEOSDistanceWithin` / XMLTester `iswithindistance`).
///
/// Returns `false` if either geometry is empty.
#[inline]
pub fn distance_within(g1: &Geometry, g2: &Geometry, distance: f64) -> bool {
    DistanceOp::is_within_distance(g1, g2, distance)
}

// ============================================================================
// Low-Level RelateNG & DE-9IM Pattern Matching
// ============================================================================

/// Computes the full DE-9IM [`IntersectionMatrix`] for `g1` and `g2` under the default Mod-2
/// boundary node rule (`GEOSRelate`).
#[inline]
pub fn relate(g1: &Geometry, g2: &Geometry) -> GeosResult<IntersectionMatrix> {
    RelateNG::relate(g1, g2)
}

/// Computes the 9-character DE-9IM string for `g1` and `g2` under the default Mod-2 rule
/// (`GEOSRelate` string result).
#[inline]
pub fn relate_string(g1: &Geometry, g2: &Geometry) -> GeosResult<String> {
    Ok(RelateNG::relate(g1, g2)?.to_string())
}

/// Context-aware [`relate`] applying [`GeosContext::convert_to_line_if_needed`]
/// (`GEOSRelate_r`).
pub fn relate_with_context(
    ctx: &GeosContext,
    g1: &Geometry,
    g2: &Geometry,
) -> GeosResult<IntersectionMatrix> {
    let l1 = ctx.convert_to_line_if_needed(g1)?;
    let l2 = ctx.convert_to_line_if_needed(g2)?;
    RelateNG::relate(&l1, &l2)
}

/// Tests whether the DE-9IM relationship between `g1` and `g2` matches `im_pattern` under
/// the default Mod-2 rule (`GEOSRelatePattern`).
#[inline]
pub fn relate_pattern(g1: &Geometry, g2: &Geometry, im_pattern: &str) -> GeosResult<bool> {
    RelateNG::relate_pattern(g1, g2, im_pattern)
}

/// Context-aware [`relate_pattern`] applying [`GeosContext::convert_to_line_if_needed`]
/// (`GEOSRelatePattern_r`).
pub fn relate_pattern_with_context(
    ctx: &GeosContext,
    g1: &Geometry,
    g2: &Geometry,
    im_pattern: &str,
) -> GeosResult<bool> {
    let l1 = ctx.convert_to_line_if_needed(g1)?;
    let l2 = ctx.convert_to_line_if_needed(g2)?;
    RelateNG::relate_pattern(&l1, &l2, im_pattern)
}

/// Tests whether the 9-character intersection matrix `int_matrix` matches `im_pattern`
/// (`GEOSRelatePatternMatch`).
#[inline]
pub fn relate_pattern_match(int_matrix: &str, im_pattern: &str) -> GeosResult<bool> {
    let im = IntersectionMatrix::parse(int_matrix)?;
    im.matches(im_pattern)
}

/// Computes the DE-9IM [`IntersectionMatrix`] for `g1` and `g2` under the specified
/// [`BoundaryNodeRule`] (`GEOSRelateBoundaryNodeRule`).
#[inline]
pub fn relate_boundary_node_rule(
    g1: &Geometry,
    g2: &Geometry,
    rule: BoundaryNodeRule,
) -> GeosResult<IntersectionMatrix> {
    RelateNG::relate_with_rule(g1, g2, rule)
}

/// Computes the 9-character DE-9IM string for `g1` and `g2` under `rule`.
#[inline]
pub fn relate_boundary_node_rule_string(
    g1: &Geometry,
    g2: &Geometry,
    rule: BoundaryNodeRule,
) -> GeosResult<String> {
    Ok(RelateNG::relate_with_rule(g1, g2, rule)?.to_string())
}

/// Computes the DE-9IM [`IntersectionMatrix`] for `g1` and `g2` using a C-API
/// `GEOSRelateBoundaryNodeRules` integer code (`1..=4`).
pub fn relate_boundary_node_rule_code(
    g1: &Geometry,
    g2: &Geometry,
    bnr: i32,
) -> GeosResult<IntersectionMatrix> {
    let rule = boundary_node_rule_from_i32(bnr)?;
    RelateNG::relate_with_rule(g1, g2, rule)
}

/// Context-aware [`relate_boundary_node_rule`] applying
/// [`GeosContext::convert_to_line_if_needed`] (`GEOSRelateBoundaryNodeRule_r`).
pub fn relate_boundary_node_rule_with_context(
    ctx: &GeosContext,
    g1: &Geometry,
    g2: &Geometry,
    rule: BoundaryNodeRule,
) -> GeosResult<IntersectionMatrix> {
    let l1 = ctx.convert_to_line_if_needed(g1)?;
    let l2 = ctx.convert_to_line_if_needed(g2)?;
    RelateNG::relate_with_rule(&l1, &l2, rule)
}

/// Tests whether the DE-9IM relationship between `g1` and `g2` matches `im_pattern` under
/// the specified [`BoundaryNodeRule`].
#[inline]
pub fn relate_pattern_with_rule(
    g1: &Geometry,
    g2: &Geometry,
    im_pattern: &str,
    rule: BoundaryNodeRule,
) -> GeosResult<bool> {
    RelateNG::relate_pattern_with_rule(g1, g2, im_pattern, rule)
}

// ============================================================================
// PreparedGeometry Safe-Rust C-API Facade
// ============================================================================

/// Creates a [`PreparedGeometry`] borrowing `g` for fast repeated spatial queries
/// (`GEOSPrepare`).
#[inline]
pub fn prepare(g: &Geometry) -> GeosResult<PreparedGeometry<'_>> {
    PreparedGeometryFactory::prepare(g)
}

/// Tests `contains(pg, g)` (`GEOSPreparedContains`).
#[inline]
pub fn prepared_contains(pg: &PreparedGeometry<'_>, g: &Geometry) -> GeosResult<bool> {
    pg.contains(g)
}

/// Context-aware [`prepared_contains`] (`GEOSPreparedContains_r`).
pub fn prepared_contains_with_context(
    ctx: &GeosContext,
    pg: &PreparedGeometry<'_>,
    g: &Geometry,
) -> GeosResult<bool> {
    let lg = ctx.convert_to_line_if_needed(g)?;
    pg.contains(&lg)
}

/// Fast path testing `contains(pg, Point(x, y))` (`GEOSPreparedContainsXY`).
#[inline]
pub fn prepared_contains_xy(pg: &PreparedGeometry<'_>, x: f64, y: f64) -> GeosResult<bool> {
    pg.contains_xy(x, y)
}

/// Tests `containsProperly(pg, g)` (`GEOSPreparedContainsProperly`).
#[inline]
pub fn prepared_contains_properly(pg: &PreparedGeometry<'_>, g: &Geometry) -> GeosResult<bool> {
    pg.contains_properly(g)
}

/// Context-aware [`prepared_contains_properly`] (`GEOSPreparedContainsProperly_r`).
pub fn prepared_contains_properly_with_context(
    ctx: &GeosContext,
    pg: &PreparedGeometry<'_>,
    g: &Geometry,
) -> GeosResult<bool> {
    let lg = ctx.convert_to_line_if_needed(g)?;
    pg.contains_properly(&lg)
}

/// Tests `coveredBy(pg, g)` (`GEOSPreparedCoveredBy`).
#[inline]
pub fn prepared_covered_by(pg: &PreparedGeometry<'_>, g: &Geometry) -> GeosResult<bool> {
    pg.covered_by(g)
}

/// Context-aware [`prepared_covered_by`] (`GEOSPreparedCoveredBy_r`).
pub fn prepared_covered_by_with_context(
    ctx: &GeosContext,
    pg: &PreparedGeometry<'_>,
    g: &Geometry,
) -> GeosResult<bool> {
    let lg = ctx.convert_to_line_if_needed(g)?;
    pg.covered_by(&lg)
}

/// Tests `covers(pg, g)` (`GEOSPreparedCovers`).
#[inline]
pub fn prepared_covers(pg: &PreparedGeometry<'_>, g: &Geometry) -> GeosResult<bool> {
    pg.covers(g)
}

/// Context-aware [`prepared_covers`] (`GEOSPreparedCovers_r`).
pub fn prepared_covers_with_context(
    ctx: &GeosContext,
    pg: &PreparedGeometry<'_>,
    g: &Geometry,
) -> GeosResult<bool> {
    let lg = ctx.convert_to_line_if_needed(g)?;
    pg.covers(&lg)
}

/// Tests `crosses(pg, g)` (`GEOSPreparedCrosses`).
#[inline]
pub fn prepared_crosses(pg: &PreparedGeometry<'_>, g: &Geometry) -> GeosResult<bool> {
    pg.crosses(g)
}

/// Context-aware [`prepared_crosses`] (`GEOSPreparedCrosses_r`).
pub fn prepared_crosses_with_context(
    ctx: &GeosContext,
    pg: &PreparedGeometry<'_>,
    g: &Geometry,
) -> GeosResult<bool> {
    let lg = ctx.convert_to_line_if_needed(g)?;
    pg.crosses(&lg)
}

/// Tests `disjoint(pg, g)` (`GEOSPreparedDisjoint`).
#[inline]
pub fn prepared_disjoint(pg: &PreparedGeometry<'_>, g: &Geometry) -> GeosResult<bool> {
    pg.disjoint(g)
}

/// Context-aware [`prepared_disjoint`] (`GEOSPreparedDisjoint_r`).
pub fn prepared_disjoint_with_context(
    ctx: &GeosContext,
    pg: &PreparedGeometry<'_>,
    g: &Geometry,
) -> GeosResult<bool> {
    let lg = ctx.convert_to_line_if_needed(g)?;
    pg.disjoint(&lg)
}

/// Tests `intersects(pg, g)` (`GEOSPreparedIntersects`).
#[inline]
pub fn prepared_intersects(pg: &PreparedGeometry<'_>, g: &Geometry) -> GeosResult<bool> {
    pg.intersects(g)
}

/// Context-aware [`prepared_intersects`] (`GEOSPreparedIntersects_r`).
pub fn prepared_intersects_with_context(
    ctx: &GeosContext,
    pg: &PreparedGeometry<'_>,
    g: &Geometry,
) -> GeosResult<bool> {
    let lg = ctx.convert_to_line_if_needed(g)?;
    pg.intersects(&lg)
}

/// Fast path testing `intersects(pg, Point(x, y))` (`GEOSPreparedIntersectsXY`).
#[inline]
pub fn prepared_intersects_xy(pg: &PreparedGeometry<'_>, x: f64, y: f64) -> GeosResult<bool> {
    pg.intersects_xy(x, y)
}

/// Tests `overlaps(pg, g)` (`GEOSPreparedOverlaps`).
#[inline]
pub fn prepared_overlaps(pg: &PreparedGeometry<'_>, g: &Geometry) -> GeosResult<bool> {
    pg.overlaps(g)
}

/// Context-aware [`prepared_overlaps`] (`GEOSPreparedOverlaps_r`).
pub fn prepared_overlaps_with_context(
    ctx: &GeosContext,
    pg: &PreparedGeometry<'_>,
    g: &Geometry,
) -> GeosResult<bool> {
    let lg = ctx.convert_to_line_if_needed(g)?;
    pg.overlaps(&lg)
}

/// Tests `touches(pg, g)` (`GEOSPreparedTouches`).
#[inline]
pub fn prepared_touches(pg: &PreparedGeometry<'_>, g: &Geometry) -> GeosResult<bool> {
    pg.touches(g)
}

/// Context-aware [`prepared_touches`] (`GEOSPreparedTouches_r`).
pub fn prepared_touches_with_context(
    ctx: &GeosContext,
    pg: &PreparedGeometry<'_>,
    g: &Geometry,
) -> GeosResult<bool> {
    let lg = ctx.convert_to_line_if_needed(g)?;
    pg.touches(&lg)
}

/// Tests `within(pg, g)` (`GEOSPreparedWithin`).
#[inline]
pub fn prepared_within(pg: &PreparedGeometry<'_>, g: &Geometry) -> GeosResult<bool> {
    pg.within(g)
}

/// Context-aware [`prepared_within`] (`GEOSPreparedWithin_r`).
pub fn prepared_within_with_context(
    ctx: &GeosContext,
    pg: &PreparedGeometry<'_>,
    g: &Geometry,
) -> GeosResult<bool> {
    let lg = ctx.convert_to_line_if_needed(g)?;
    pg.within(&lg)
}

/// Computes the full DE-9IM [`IntersectionMatrix`] for `(pg, g)` (`GEOSPreparedRelate`).
#[inline]
pub fn prepared_relate(pg: &PreparedGeometry<'_>, g: &Geometry) -> GeosResult<IntersectionMatrix> {
    pg.relate(g)
}

/// Computes the 9-character DE-9IM string for `(pg, g)` (`GEOSPreparedRelate` string result).
#[inline]
pub fn prepared_relate_string(pg: &PreparedGeometry<'_>, g: &Geometry) -> GeosResult<String> {
    Ok(pg.relate(g)?.to_string())
}

/// Context-aware [`prepared_relate`] (`GEOSPreparedRelate_r`).
pub fn prepared_relate_with_context(
    ctx: &GeosContext,
    pg: &PreparedGeometry<'_>,
    g: &Geometry,
) -> GeosResult<IntersectionMatrix> {
    let lg = ctx.convert_to_line_if_needed(g)?;
    pg.relate(&lg)
}

/// Tests whether the DE-9IM matrix for `(pg, g)` matches `im_pattern`
/// (`GEOSPreparedRelatePattern`).
#[inline]
pub fn prepared_relate_pattern(
    pg: &PreparedGeometry<'_>,
    g: &Geometry,
    im_pattern: &str,
) -> GeosResult<bool> {
    pg.relate_pattern(g, im_pattern)
}

/// Context-aware [`prepared_relate_pattern`] (`GEOSPreparedRelatePattern_r`).
pub fn prepared_relate_pattern_with_context(
    ctx: &GeosContext,
    pg: &PreparedGeometry<'_>,
    g: &Geometry,
    im_pattern: &str,
) -> GeosResult<bool> {
    let lg = ctx.convert_to_line_if_needed(g)?;
    pg.relate_pattern(&lg, im_pattern)
}

/// Computes the nearest pair of points between `pg` and `g`, returning `Ok(None)` if either
/// geometry is empty (`GEOSPreparedNearestPoints`).
///
/// Mirrors C-API `GEOSPreparedNearestPoints_r`: falls back to `DistanceOp` when `g` has
/// curved types (including curved container types composed of linear segments).
pub fn prepared_nearest_points(
    pg: &PreparedGeometry<'_>,
    g: &Geometry,
) -> GeosResult<Option<CoordinateSequence>> {
    if pg.geometry().is_empty() || g.is_empty() {
        return Ok(None);
    }
    if g.has_curved_types() {
        return Ok(DistanceOp::nearest_points_between_refs(
            pg.geometry(),
            g.as_ref(),
        ));
    }
    pg.nearest_points(g)
}

/// Computes the minimum Euclidean distance between `pg` and `g` (`GEOSPreparedDistance`).
///
/// Mirrors C-API `GEOSPreparedDistance_r`: falls back to `DistanceOp` when `g` has curved
/// types (including curved container types composed of linear segments).
pub fn prepared_distance(pg: &PreparedGeometry<'_>, g: &Geometry) -> GeosResult<f64> {
    if g.has_curved_types() {
        return Ok(DistanceOp::distance_between_refs(pg.geometry(), g.as_ref()));
    }
    pg.distance(g)
}

/// Tests whether the minimum Euclidean distance between `pg` and `g` is less than or equal
/// to `dist` (`GEOSPreparedDistanceWithin`).
///
/// Mirrors C-API `GEOSPreparedDistanceWithin_r`: falls back to `DistanceOp` when `g` has
/// curved types (including curved container types composed of linear segments).
pub fn prepared_distance_within(
    pg: &PreparedGeometry<'_>,
    g: &Geometry,
    dist: f64,
) -> GeosResult<bool> {
    if g.has_curved_types() {
        return Ok(DistanceOp::is_within_distance_refs(
            pg.geometry(),
            g.as_ref(),
            dist,
        ));
    }
    pg.is_within_distance(g, dist)
}

// ============================================================================
// Prepared Suite & Batch Helpers
// ============================================================================

/// Result of running the full prepared-geometry operation suite against a pair `(a, b)`
/// (and optional `(x, y)` probe point), mirroring the `prepared_suite` contract.
#[derive(Debug, Clone, PartialEq)]
pub struct PreparedSuiteResult {
    /// `contains(a, b)`
    pub contains: bool,
    /// `containsProperly(a, b)`
    pub contains_properly: bool,
    /// `coveredBy(a, b)`
    pub covered_by: bool,
    /// `covers(a, b)`
    pub covers: bool,
    /// `crosses(a, b)`
    pub crosses: bool,
    /// `disjoint(a, b)`
    pub disjoint: bool,
    /// `intersects(a, b)`
    pub intersects: bool,
    /// `overlaps(a, b)`
    pub overlaps: bool,
    /// `touches(a, b)`
    pub touches: bool,
    /// `within(a, b)`
    pub within: bool,
    /// 9-character DE-9IM matrix string (`relate(a, b)`).
    pub relate: String,
    /// Pattern match against `pattern` (if provided) or the computed `relate` string.
    pub relate_pattern: bool,
    /// Minimum Euclidean distance (`distance(a, b)`).
    pub distance: f64,
    /// Whether `distance(a, b) <= threshold` (`distanceWithin`).
    pub distance_within: bool,
    /// Nearest point coordinates `[x0, y0, x1, y1]`, or `None` if either geometry is empty.
    pub nearest_points: Option<[f64; 4]>,
    /// Optional fast-path `containsXY(a, x, y)`.
    pub contains_xy: Option<bool>,
    /// Optional fast-path `intersectsXY(a, x, y)`.
    pub intersects_xy: Option<bool>,
}

/// Prepares `g1` once and evaluates all prepared predicates, DE-9IM relation, distance,
/// `distance_within`, `nearest_points`, and optional `(x, y)` fast-path queries against `g2`.
pub fn prepared_suite(
    g1: &Geometry,
    g2: &Geometry,
    distance_threshold: f64,
    pattern: Option<&str>,
    xy: Option<(f64, f64)>,
) -> GeosResult<PreparedSuiteResult> {
    let pg = prepare(g1)?;

    let contains = prepared_contains(&pg, g2)?;
    let contains_properly = prepared_contains_properly(&pg, g2)?;
    let covered_by = prepared_covered_by(&pg, g2)?;
    let covers = prepared_covers(&pg, g2)?;
    let crosses = prepared_crosses(&pg, g2)?;
    let disjoint = prepared_disjoint(&pg, g2)?;
    let intersects = prepared_intersects(&pg, g2)?;
    let overlaps = prepared_overlaps(&pg, g2)?;
    let touches = prepared_touches(&pg, g2)?;
    let within = prepared_within(&pg, g2)?;
    let relate_str = prepared_relate_string(&pg, g2)?;
    let pat = pattern.unwrap_or(&relate_str);
    let relate_pattern = prepared_relate_pattern(&pg, g2, pat)?;
    let distance = prepared_distance(&pg, g2)?;
    let distance_within = prepared_distance_within(&pg, g2, distance_threshold)?;
    let nearest_points = prepared_nearest_points(&pg, g2)?.and_then(|seq| {
        if seq.len() >= 2 {
            let p0 = seq.get_xy(0);
            let p1 = seq.get_xy(1);
            Some([p0.x, p0.y, p1.x, p1.y])
        } else {
            None
        }
    });
    let (contains_xy, intersects_xy) = match xy {
        Some((x, y)) => (
            Some(prepared_contains_xy(&pg, x, y)?),
            Some(prepared_intersects_xy(&pg, x, y)?),
        ),
        None => (None, None),
    };

    Ok(PreparedSuiteResult {
        contains,
        contains_properly,
        covered_by,
        covers,
        crosses,
        disjoint,
        intersects,
        overlaps,
        touches,
        within,
        relate: relate_str,
        relate_pattern,
        distance,
        distance_within,
        nearest_points,
        contains_xy,
        intersects_xy,
    })
}

/// Result of evaluating a batch of geometry and/or `(x, y)` queries against a single
/// [`PreparedGeometry`], mirroring the `prepared_batch` contract.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct PreparedBatchResult {
    /// Per-query `intersects(base, q)` results.
    pub intersects: Vec<bool>,
    /// Per-query `contains(base, q)` results.
    pub contains: Vec<bool>,
    /// Per-query `covers(base, q)` results.
    pub covers: Vec<bool>,
    /// Per-query `disjoint(base, q)` results.
    pub disjoint: Vec<bool>,
    /// Per-point `containsXY(base, x, y)` results (empty if `xy_queries` is empty).
    pub contains_xy: Vec<bool>,
    /// Per-point `intersectsXY(base, x, y)` results (empty if `xy_queries` is empty).
    pub intersects_xy: Vec<bool>,
}

/// Prepares `base` once and evaluates `queries` and `xy_queries` against the prepared spatial
/// index.
pub fn prepared_batch(
    base: &Geometry,
    queries: &[Geometry],
    xy_queries: &[(f64, f64)],
) -> GeosResult<PreparedBatchResult> {
    let pg = prepare(base)?;

    let mut intersects_vec = Vec::with_capacity(queries.len());
    let mut contains_vec = Vec::with_capacity(queries.len());
    let mut covers_vec = Vec::with_capacity(queries.len());
    let mut disjoint_vec = Vec::with_capacity(queries.len());

    for q in queries {
        intersects_vec.push(pg.intersects(q)?);
        contains_vec.push(pg.contains(q)?);
        covers_vec.push(pg.covers(q)?);
        disjoint_vec.push(pg.disjoint(q)?);
    }

    let mut contains_xy_vec = Vec::with_capacity(xy_queries.len());
    let mut intersects_xy_vec = Vec::with_capacity(xy_queries.len());
    for &(x, y) in xy_queries {
        contains_xy_vec.push(pg.contains_xy(x, y)?);
        intersects_xy_vec.push(pg.intersects_xy(x, y)?);
    }

    Ok(PreparedBatchResult {
        intersects: intersects_vec,
        contains: contains_vec,
        covers: covers_vec,
        disjoint: disjoint_vec,
        contains_xy: contains_xy_vec,
        intersects_xy: intersects_xy_vec,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{Coordinate, CoordinateSequence, CoordinateXY, CurveToLineParams};
    use crate::geom::GeometryFactory;
    use crate::io::WKTReader;

    fn wkt(s: &str) -> Geometry {
        WKTReader::new().read(s).unwrap()
    }

    #[test]
    fn named_predicates_and_equality_variants() {
        let poly = wkt("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))");
        let poly_shifted_ring = wkt("POLYGON ((10 0, 10 10, 0 10, 0 0, 10 0))");
        let poly_overlap = wkt("POLYGON ((5 5, 15 5, 15 15, 5 15, 5 5))");
        let poly_touch = wkt("POLYGON ((10 0, 20 0, 20 10, 10 10, 10 0))");
        let poly_far = wkt("POLYGON ((50 50, 60 50, 60 60, 50 60, 50 50))");
        let inner_pt = wkt("POINT (5 5)");
        let bnd_pt = wkt("POINT (0 5)");
        let cross_line = wkt("LINESTRING (-5 5, 15 5)");

        assert!(contains(&poly, &inner_pt).unwrap());
        assert!(!contains(&poly, &bnd_pt).unwrap());
        assert!(covers(&poly, &bnd_pt).unwrap());
        assert!(covered_by(&bnd_pt, &poly).unwrap());
        assert!(within(&inner_pt, &poly).unwrap());
        assert!(crosses(&cross_line, &poly).unwrap());
        assert!(overlaps(&poly, &poly_overlap).unwrap());
        assert!(touches(&poly, &poly_touch).unwrap());
        assert!(disjoint(&poly, &poly_far).unwrap());
        assert!(intersects(&poly, &poly_touch).unwrap());
        assert!(!intersects(&poly, &poly_far).unwrap());

        // Topological vs structural vs normalized equality
        assert!(equals(&poly, &poly_shifted_ring).unwrap());
        assert!(equals_topo(&poly, &poly_shifted_ring).unwrap());
        assert!(!equals_exact(&poly, &poly_shifted_ring, 0.0));
        assert!(!equals_identical(&poly, &poly_shifted_ring));
        assert!(equals_norm(&poly, &poly_shifted_ring));
        assert!(equals_identical(&poly, &poly.clone()));

        // Tolerance in equals_exact
        let p1 = wkt("POINT (1.0 2.0)");
        let p2 = wkt("POINT (1.005 2.0)");
        assert!(!equals_exact(&p1, &p2, 0.001));
        assert!(equals_exact(&p1, &p2, 0.01));

        // distance_within
        assert!(distance_within(&p1, &wkt("POINT (4 6)"), 5.0));
        assert!(!distance_within(&p1, &wkt("POINT (4 6)"), 4.99));
        assert!(!distance_within(&p1, &wkt("POINT EMPTY"), 100.0));
    }

    #[test]
    fn relate_ng_all_four_boundary_node_rules_and_pattern_match() {
        // Two-component MultiLineString meeting at (5, 0) (valence 2) and a third line meeting at (5, 0)
        // Under Mod-2: (5,0) has boundary count 2 (even => Interior).
        // Under EndPoint: (5,0) has boundary count 2 (>0 => Boundary).
        // Under MultiValentEndPoint: (5,0) has boundary count 2 (>1 => Boundary), endpoints (0,0) & (10,0) are Interior.
        // Under MonoValentEndPoint: (5,0) has boundary count 2 (!=1 => Interior), endpoints (0,0) & (10,0) are Boundary.
        let mls = wkt("MULTILINESTRING ((0 0, 5 0), (5 0, 10 0))");
        let y_junction = wkt("MULTILINESTRING ((0 0, 5 0), (5 0, 10 0), (5 0, 5 5))");
        let pt_mid = wkt("POINT (5 0)");

        let im_mod2 = relate_boundary_node_rule(&mls, &pt_mid, BoundaryNodeRule::Mod2).unwrap();
        let im_end = relate_boundary_node_rule(&mls, &pt_mid, BoundaryNodeRule::EndPoint).unwrap();
        let im_multi =
            relate_boundary_node_rule(&mls, &pt_mid, BoundaryNodeRule::MultiValentEndPoint)
                .unwrap();
        let im_mono =
            relate_boundary_node_rule(&mls, &pt_mid, BoundaryNodeRule::MonoValentEndPoint).unwrap();

        // Degree-2 node (5,0): Interior under Mod2 & MonoValent, Boundary under EndPoint & MultiValent
        assert_eq!(im_mod2.to_string(), "0F1FF0FF2");
        assert_eq!(im_end.to_string(), "FF10F0FF2");
        assert_eq!(im_multi.to_string(), "FF10FFFF2");
        assert_eq!(im_mono.to_string(), "0F1FF0FF2");

        // Degree-3 Y-junction at (5,0): distinguishes Mod2 (Boundary) from MonoValent (Interior)
        assert_eq!(
            relate_boundary_node_rule_string(&y_junction, &pt_mid, BoundaryNodeRule::Mod2).unwrap(),
            "FF10F0FF2"
        );
        assert_eq!(
            relate_boundary_node_rule_string(
                &y_junction,
                &pt_mid,
                BoundaryNodeRule::MonoValentEndPoint
            )
            .unwrap(),
            "0F1FF0FF2"
        );
        assert_eq!(
            relate_boundary_node_rule_string(
                &y_junction,
                &pt_mid,
                BoundaryNodeRule::MultiValentEndPoint
            )
            .unwrap(),
            "FF10FFFF2"
        );

        // Integer code conversion & invalid code error
        assert_eq!(
            relate_boundary_node_rule_code(&mls, &pt_mid, GEOSRELATE_BNR_ENDPOINT)
                .unwrap()
                .to_string(),
            im_end.to_string()
        );
        assert!(relate_boundary_node_rule_code(&mls, &pt_mid, 99).is_err());

        // Pattern matching
        assert!(relate_pattern(&mls, &pt_mid, "0********").unwrap());
        assert!(
            relate_pattern_with_rule(&mls, &pt_mid, "FF*0*****", BoundaryNodeRule::EndPoint)
                .unwrap()
        );
        assert!(relate_pattern_match("0F1FF0FF2", "T********").unwrap());
        assert!(!relate_pattern_match("0F1FF0FF2", "F********").unwrap());
        assert!(relate_pattern_match("BAD", "*********").is_err());
    }

    #[test]
    fn prepared_geometry_suite_batch_and_curved_fallback() {
        let poly = wkt("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0), (3 3, 7 3, 7 7, 3 7, 3 3))");
        let inner = wkt("POINT (1 1)");
        let hole_pt = wkt("POINT (5 5)");
        let bnd_pt = wkt("POINT (0 5)");
        let far_pt = wkt("POINT (20 5)");

        let suite =
            prepared_suite(&poly, &inner, 1.0, Some("0F2FF1FF2"), Some((1.0, 1.0))).unwrap();
        assert!(suite.contains);
        assert!(suite.contains_properly);
        assert!(!suite.covered_by);
        assert!(suite.covers);
        assert!(!suite.crosses);
        assert!(!suite.disjoint);
        assert!(suite.intersects);
        assert!(!suite.overlaps);
        assert!(!suite.touches);
        assert!(!suite.within);
        assert_eq!(suite.relate, "0F2FF1FF2");
        assert!(suite.relate_pattern);
        assert_eq!(suite.distance, 0.0);
        assert!(suite.distance_within);
        assert_eq!(suite.nearest_points, Some([1.0, 1.0, 1.0, 1.0]));
        assert_eq!(suite.contains_xy, Some(true));
        assert_eq!(suite.intersects_xy, Some(true));

        // Batch queries
        let batch = prepared_batch(
            &poly,
            &[
                inner.clone(),
                hole_pt.clone(),
                bnd_pt.clone(),
                far_pt.clone(),
            ],
            &[(1.0, 1.0), (5.0, 5.0), (0.0, 5.0), (20.0, 5.0)],
        )
        .unwrap();
        assert_eq!(batch.intersects, vec![true, false, true, false]);
        assert_eq!(batch.contains, vec![true, false, false, false]);
        assert_eq!(batch.covers, vec![true, false, true, false]);
        assert_eq!(batch.disjoint, vec![false, true, false, true]);
        assert_eq!(batch.contains_xy, vec![true, false, false, false]);
        assert_eq!(batch.intersects_xy, vec![true, false, true, false]);

        // Distance / nearestPoints against a disjoint geometry and empty geometry
        let pg = prepare(&poly).unwrap();
        assert!((prepared_distance(&pg, &far_pt).unwrap() - 10.0).abs() < 1e-12);
        assert!(prepared_distance_within(&pg, &far_pt, 10.0).unwrap());
        assert!(!prepared_distance_within(&pg, &far_pt, 9.9).unwrap());
        let np = prepared_nearest_points(&pg, &far_pt).unwrap().unwrap();
        assert_eq!(np.get_xy(0), CoordinateXY::new(10.0, 5.0));
        assert_eq!(np.get_xy(1), CoordinateXY::new(20.0, 5.0));
        assert!(prepared_nearest_points(&pg, &wkt("POINT EMPTY"))
            .unwrap()
            .is_none());

        // Curved query fallback in prepared distance / nearest_points / distance_within
        let arc = wkt("CIRCULARSTRING (15 0, 14 5, 15 10)");
        let d_arc = prepared_distance(&pg, &arc).unwrap();
        assert!(d_arc > 3.9 && d_arc < 4.1);
        assert!(prepared_distance_within(&pg, &arc, 4.5).unwrap());
        assert!(prepared_nearest_points(&pg, &arc).unwrap().is_some());

        // Context linearization for curved predicates (overlapping envelope triggers curved check)
        let overlap_arc = wkt("CIRCULARSTRING (1 0, 2 5, 1 10)");
        let mut ctx = GeosContext::new();
        assert!(intersects_with_context(&ctx, &poly, &overlap_arc).is_err());
        assert!(disjoint_with_context(&ctx, &poly, &overlap_arc).is_err());
        ctx.set_curve_to_line_params(Some(
            CurveToLineParams::from_step_size_degrees(15.0).unwrap(),
        ));
        assert!(intersects_with_context(&ctx, &poly, &overlap_arc).unwrap());
        assert!(prepared_intersects_with_context(&ctx, &pg, &overlap_arc).unwrap());
        assert!(!intersects_with_context(&ctx, &poly, &arc).unwrap());
        assert!(!prepared_intersects_with_context(&ctx, &pg, &arc).unwrap());
    }

    #[test]
    fn curved_intersects_and_disjoint_native_parity() {
        // Circle of radius 5 centered at (5, 5) with circular hole of radius 1 centered at (5, 5)
        let circle = wkt("CURVEPOLYGON (CIRCULARSTRING (0 5, 5 10, 10 5, 5 0, 0 5), \
             CIRCULARSTRING (4 5, 5 6, 6 5, 5 4, 4 5))");
        let multi_surface =
            wkt("MULTISURFACE (CURVEPOLYGON (CIRCULARSTRING (0 5, 5 10, 10 5, 5 0, 0 5)))");
        let pt_inside = wkt("POINT (2 5)");
        let pt_boundary = wkt("POINT (0 5)");
        let pt_hole = wkt("POINT (5 5)");
        let pt_corner_outside = wkt("POINT (0.5 0.5)"); // inside envelope [0,10]^2, outside circle
        let pt_far = wkt("POINT (50 50)");
        let mp_hit = wkt("MULTIPOINT ((50 50), (2 5))");
        let mp_miss = wkt("MULTIPOINT ((0.5 0.5), (9.5 9.5))");
        let far_line = wkt("LINESTRING (50 0, 60 10)");
        let overlap_line = wkt("LINESTRING (0 5, 10 5)");
        let empty_cp = wkt("CURVEPOLYGON EMPTY");
        let ctx = GeosContext::new(); // no curve_to_line_params configured

        // Strictly areal curved geometry vs puntal (both argument orders, with & without context)
        for (a, b, expected_intersects) in [
            (&circle, &pt_inside, true),
            (&pt_inside, &circle, true),
            (&circle, &pt_boundary, true),
            (&pt_boundary, &circle, true),
            (&circle, &pt_hole, false),
            (&pt_hole, &circle, false),
            (&circle, &pt_corner_outside, false),
            (&pt_corner_outside, &circle, false),
            (&circle, &pt_far, false),
            (&circle, &mp_hit, true),
            (&mp_hit, &circle, true),
            (&circle, &mp_miss, false),
            (&multi_surface, &pt_inside, true),
            (&pt_inside, &multi_surface, true),
            (&multi_surface, &pt_corner_outside, false),
            (&empty_cp, &pt_inside, false),
        ] {
            assert_eq!(intersects(a, b).unwrap(), expected_intersects);
            assert_eq!(
                intersects_with_context(&ctx, a, b).unwrap(),
                expected_intersects
            );
            assert_eq!(disjoint(a, b).unwrap(), !expected_intersects);
            assert_eq!(
                disjoint_with_context(&ctx, a, b).unwrap(),
                !expected_intersects
            );
        }

        // Disjoint envelopes with non-puntal curved pairs short-circuit cleanly
        assert!(!intersects(&circle, &far_line).unwrap());
        assert!(disjoint(&circle, &far_line).unwrap());
        assert!(!intersects_with_context(&ctx, &circle, &far_line).unwrap());
        assert!(disjoint_with_context(&ctx, &circle, &far_line).unwrap());

        let arc = wkt("CIRCULARSTRING (0 0, 1 1, 2 0)");
        let far_poly = wkt("POLYGON ((20 20, 30 20, 30 30, 20 30, 20 20))");
        assert!(!intersects(&arc, &far_poly).unwrap());
        assert!(disjoint(&arc, &far_poly).unwrap());

        // Overlapping envelopes with non-puntal curved pairs still error without linearization
        assert!(intersects(&circle, &overlap_line).is_err());
        assert!(disjoint(&circle, &overlap_line).is_err());
        assert!(intersects_with_context(&ctx, &circle, &overlap_line).is_err());
        assert!(disjoint_with_context(&ctx, &circle, &overlap_line).is_err());
    }

    #[test]
    fn prepared_distance_fallback_for_linear_curved_types() {
        let poly = wkt("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))");
        let line = wkt("LINESTRING (0 0, 10 0)");
        let pg_poly = prepare(&poly).unwrap();
        let pg_line = prepare(&line).unwrap();

        // Curved geometry types composed solely of linear segments:
        // has_curved_types() == true, has_curved_components() == false
        let linear_curved_geoms = [
            wkt("CURVEPOLYGON ((20 0, 30 0, 30 10, 20 10, 20 0))"),
            wkt("COMPOUNDCURVE ((20 0, 20 10))"),
            wkt("MULTICURVE ((20 0, 20 10))"),
            wkt("MULTISURFACE (((20 0, 30 0, 30 10, 20 10, 20 0)))"),
        ];

        for g in &linear_curved_geoms {
            assert!(g.has_curved_types());
            assert!(!g.has_curved_components());

            for pg in [&pg_poly, &pg_line] {
                let d = prepared_distance(pg, g).unwrap();
                assert!((d - 10.0).abs() < 1e-12);
                assert!(prepared_distance_within(pg, g, 10.0).unwrap());
                assert!(!prepared_distance_within(pg, g, 9.9).unwrap());
                let np = prepared_nearest_points(pg, g).unwrap().unwrap();
                assert_eq!(np.len(), 2);
                assert!((np.get_xy(0).distance(&np.get_xy(1)) - 10.0).abs() < 1e-12);
            }
        }

        // Empty curved types behave consistently
        let empty_cp = wkt("CURVEPOLYGON EMPTY");
        assert!(empty_cp.has_curved_types());
        assert!(!empty_cp.has_curved_components());
        assert!(prepared_distance(&pg_poly, &empty_cp)
            .unwrap()
            .is_infinite());
        assert!(!prepared_distance_within(&pg_poly, &empty_cp, 100.0).unwrap());
        assert!(prepared_nearest_points(&pg_poly, &empty_cp)
            .unwrap()
            .is_none());
    }

    #[test]
    fn predicates_multithreaded_determinism() {
        let gf = GeometryFactory::new();
        let poly: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xyz(&[
                Coordinate::new_xyz(0.0, 0.0, 1.0),
                Coordinate::new_xyz(10.0, 0.0, 1.0),
                Coordinate::new_xyz(10.0, 10.0, 2.0),
                Coordinate::new_xyz(0.0, 10.0, 2.0),
                Coordinate::new_xyz(0.0, 0.0, 1.0),
            ]))
            .unwrap()
            .into();
        let line = wkt("LINESTRING (-2 5, 12 5)");

        let run = || {
            let im = relate_string(&poly, &line).unwrap();
            let suite = prepared_suite(&poly, &line, 0.5, None, Some((5.0, 5.0))).unwrap();
            (im, suite)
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
