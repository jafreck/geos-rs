//! Implementation of all 52 XMLTester operations for the `geos-oracle-v1` NDJSON protocol.
//!
//! Mirrors `tests/xmltester/XMLTester.cpp` in GEOS 3.15.1 while conforming to the
//! `geos-oracle-v1` wire contract (canonical WKT formatting, normalization, `prepared`
//! predicate dispatch, `checkValidOutput` reporting, and `"NaN"`/`"Inf"`/`"-Inf"`/`0.0`
//! floating-point encoding).

use geos_api::{
    self, BufferBuilder, BufferParameters, GeosError, GeosResult, JoinStyle, LineMerger,
    OverlayNGRobust,
};
use geos_geom::Geometry;
use geos_io::json::{JsonObject, JsonValue};

use crate::format::{check_output_valid, encode_f64, geometry_response};
use crate::protocol::{Request, Response};

/// Canonical list of all 52 XMLTester operation names handled by this module.
#[allow(dead_code)] // Referenced by dispatch and tests.
pub const XMLTESTER_OPS: [&str; 52] = [
    "relate",
    "isvalid",
    "issimple",
    "intersects",
    "contains",
    "overlaps",
    "within",
    "touches",
    "crosses",
    "disjoint",
    "covers",
    "coveredby",
    "equalstopo",
    "equalsexact",
    "equalsnorm",
    "iswithindistance",
    "intersection",
    "intersectionng",
    "intersectionsin",
    "union",
    "unionng",
    "difference",
    "differenceng",
    "symdifference",
    "symdifferenceng",
    "intersectionsr",
    "unionsr",
    "differencesr",
    "symdifferencesr",
    "densify",
    "getboundary",
    "getcentroid",
    "getinteriorpoint",
    "convexhull",
    "buffer",
    "buffermitredjoin",
    "buffersinglesided",
    "polygonize",
    "linemerge",
    "line_dissolve",
    "buildarea",
    "makevalid",
    "simplifydp",
    "simplifytp",
    "split",
    "distance",
    "minclearance",
    "minclearanceline",
    "unionlength",
    "unionarea",
    "overlayareatest",
    "areatest",
];

/// Dispatches an XMLTester operation request, returning `None` if `req.op` is not one of
/// the 52 XMLTester operations.
///
/// Any operation or argument error is converted into a clean `ok:false` [`Response`].
#[allow(dead_code)] // Wired by dispatch.rs.
pub fn execute(req: &Request) -> Option<Response> {
    match try_execute(req)? {
        Ok(resp) => Some(resp),
        Err(err) => Some(Response::error(req.id.clone(), err.to_string())),
    }
}

/// Fallible inner dispatcher for all 52 XMLTester operations.
///
/// Returns `None` if `req.op` is not an XMLTester operation.
#[allow(dead_code)] // Wired by dispatch.rs.
pub fn try_execute(req: &Request) -> Option<GeosResult<Response>> {
    let result = match req.op.as_str() {
        // Relate & validity/simplicity
        "relate" => op_relate(req),
        "isvalid" => op_isvalid(req),
        "issimple" => op_issimple(req),

        // Spatial predicates (honoring `req.prepared`)
        "intersects" => op_predicate(req, PredicateKind::Intersects),
        "contains" => op_predicate(req, PredicateKind::Contains),
        "overlaps" => op_predicate(req, PredicateKind::Overlaps),
        "within" => op_predicate(req, PredicateKind::Within),
        "touches" => op_predicate(req, PredicateKind::Touches),
        "crosses" => op_predicate(req, PredicateKind::Crosses),
        "disjoint" => op_predicate(req, PredicateKind::Disjoint),
        "covers" => op_predicate(req, PredicateKind::Covers),
        "coveredby" => op_predicate(req, PredicateKind::CoveredBy),

        // Equality & distance predicates
        "equalstopo" => op_equalstopo(req),
        "equalsexact" => op_equalsexact(req),
        "equalsnorm" => op_equalsnorm(req),
        "iswithindistance" => op_iswithindistance(req),

        // Standard OverlayNG operations
        "intersection" | "intersectionng" | "intersectionsin" => op_intersection(req),
        "union" | "unionng" => op_union(req),
        "difference" | "differenceng" => op_difference(req),
        "symdifference" | "symdifferenceng" => op_symdifference(req),

        // Snap-rounding OverlayNG operations
        "intersectionsr" => op_intersection_sr(req),
        "unionsr" => op_union_sr(req),
        "differencesr" => op_difference_sr(req),
        "symdifferencesr" => op_symdifference_sr(req),

        // Constructive / derived geometry operations
        "densify" => op_densify(req),
        "getboundary" => op_getboundary(req),
        "getcentroid" => op_getcentroid(req),
        "getinteriorpoint" => op_getinteriorpoint(req),
        "convexhull" => op_convexhull(req),

        // Buffer operations
        "buffer" => op_buffer(req, false),
        "buffermitredjoin" => op_buffer(req, true),
        "buffersinglesided" => op_buffer_single_sided(req),

        // Polygonize, linear topology, repair, simplification, split
        "polygonize" => op_polygonize(req),
        "linemerge" => op_linemerge(req),
        "line_dissolve" => op_line_dissolve(req),
        "buildarea" => op_buildarea(req),
        "makevalid" => op_makevalid(req),
        "simplifydp" => op_simplifydp(req),
        "simplifytp" => op_simplifytp(req),
        "split" => op_split(req),

        // Measurements & union metrics
        "distance" => op_distance(req),
        "minclearance" => op_minclearance(req),
        "minclearanceline" => op_minclearanceline(req),
        "unionlength" => op_unionlength(req),
        "unionarea" => op_unionarea(req),

        // Area consistency tests
        "overlayareatest" => op_overlayareatest(req),
        "areatest" => op_areatest(req),

        _ => return None,
    };
    Some(result)
}

#[derive(Debug, Clone, Copy)]
enum PredicateKind {
    Intersects,
    Contains,
    Overlaps,
    Within,
    Touches,
    Crosses,
    Disjoint,
    Covers,
    CoveredBy,
}

// ============================================================================
// Relate, Validity, Simplicity, Spatial Predicates
// ============================================================================

fn op_relate(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let pattern = req.require_param_str("pattern")?;
    let matched = if req.prepared {
        geos_api::prepare(&a)?.relate_pattern(&b, pattern)?
    } else {
        geos_api::relate_pattern(&a, &b, pattern)?
    };
    Ok(Response::bool(req.id.clone(), matched))
}

fn op_isvalid(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let valid = geos_api::is_valid(&a)?;
    Ok(Response::bool(req.id.clone(), valid))
}

fn op_issimple(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let simple = geos_api::is_simple(&a)?;
    Ok(Response::bool(req.id.clone(), simple))
}

fn op_predicate(req: &Request, kind: PredicateKind) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let value = if req.prepared {
        let pg = geos_api::prepare(&a)?;
        match kind {
            PredicateKind::Intersects => pg.intersects(&b)?,
            PredicateKind::Contains => pg.contains(&b)?,
            PredicateKind::Overlaps => pg.overlaps(&b)?,
            PredicateKind::Within => pg.within(&b)?,
            PredicateKind::Touches => pg.touches(&b)?,
            PredicateKind::Crosses => pg.crosses(&b)?,
            PredicateKind::Disjoint => pg.disjoint(&b)?,
            PredicateKind::Covers => pg.covers(&b)?,
            PredicateKind::CoveredBy => pg.covered_by(&b)?,
        }
    } else {
        match kind {
            PredicateKind::Intersects => geos_api::intersects(&a, &b)?,
            PredicateKind::Contains => geos_api::contains(&a, &b)?,
            PredicateKind::Overlaps => geos_api::overlaps(&a, &b)?,
            PredicateKind::Within => geos_api::within(&a, &b)?,
            PredicateKind::Touches => geos_api::touches(&a, &b)?,
            PredicateKind::Crosses => geos_api::crosses(&a, &b)?,
            PredicateKind::Disjoint => geos_api::disjoint(&a, &b)?,
            PredicateKind::Covers => geos_api::covers(&a, &b)?,
            PredicateKind::CoveredBy => geos_api::covered_by(&a, &b)?,
        }
    };
    Ok(Response::bool(req.id.clone(), value))
}

fn op_equalstopo(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let equal = geos_api::equals_topo(&a, &b)?;
    Ok(Response::bool(req.id.clone(), equal))
}

fn op_equalsexact(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let tol = req.param_f64_or("tolerance", 0.0)?;
    Ok(Response::bool(
        req.id.clone(),
        geos_api::equals_exact(&a, &b, tol),
    ))
}

fn op_equalsnorm(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    Ok(Response::bool(
        req.id.clone(),
        geos_api::equals_norm(&a, &b),
    ))
}

fn op_iswithindistance(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let dist = req.require_param_f64("distance")?;
    let within = geos_api::distance_within(&a, &b, dist)?;
    Ok(Response::bool(req.id.clone(), within))
}

// ============================================================================
// Overlay & Snap-Rounding Operations
// ============================================================================

fn op_intersection(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let res = geos_api::intersection(&a, &b)?;
    Ok(geometry_response(req, &res))
}

fn op_union(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let res = match req.parse_geom_b_opt()? {
        Some(b) => geos_api::union(&a, &b)?,
        None => geos_api::unary_union(&a)?,
    };
    Ok(geometry_response(req, &res))
}

fn op_difference(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let res = geos_api::difference(&a, &b)?;
    Ok(geometry_response(req, &res))
}

fn op_symdifference(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let res = geos_api::sym_difference(&a, &b)?;
    Ok(geometry_response(req, &res))
}

fn op_intersection_sr(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let scale = req.param_f64_or("scale", 1.0)?;
    let res = geos_api::intersection_sr(&a, &b, scale)?;
    Ok(geometry_response(req, &res))
}

fn op_union_sr(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let scale = req.param_f64_or("scale", 1.0)?;
    let res = match req.parse_geom_b_opt()? {
        Some(b) => geos_api::union_sr(&a, &b, scale)?,
        None => geos_api::unary_union_sr(&a, scale)?,
    };
    Ok(geometry_response(req, &res))
}

fn op_difference_sr(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let scale = req.param_f64_or("scale", 1.0)?;
    let res = geos_api::difference_sr(&a, &b, scale)?;
    Ok(geometry_response(req, &res))
}

fn op_symdifference_sr(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let scale = req.param_f64_or("scale", 1.0)?;
    let res = geos_api::sym_difference_sr(&a, &b, scale)?;
    Ok(geometry_response(req, &res))
}

// ============================================================================
// Densify, Boundary, Centroid, InteriorPoint, ConvexHull
// ============================================================================

fn op_densify(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let tolerance = req.require_param_f64("tolerance")?;
    let res = geos_api::densify(&a, tolerance)?;
    Ok(geometry_response(req, &res))
}

fn op_getboundary(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let res = geos_api::boundary(&a)?;
    Ok(geometry_response(req, &res))
}

fn op_getcentroid(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let res = geos_api::get_centroid(&a)?;
    Ok(geometry_response(req, &res))
}

fn op_getinteriorpoint(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let res = geos_api::interior_point(&a)?;
    Ok(geometry_response(req, &res))
}

fn op_convexhull(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let res = geos_api::convex_hull(&a)?;
    Ok(geometry_response(req, &res))
}

// ============================================================================
// Buffer Operations
// ============================================================================

fn op_buffer(req: &Request, mitred_join: bool) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let dist = req.require_param_f64("distance")?;
    let mut bp = BufferParameters::new();
    if mitred_join {
        bp.set_join_style(JoinStyle::JoinMitre);
    }
    if let Some(qs) = req.param_i32("quadrantSegments")? {
        bp.set_quadrant_segments(qs);
    }
    let res = geos_api::buffer_with_params(&a, &bp, dist)?;
    Ok(geometry_response(req, &res))
}

fn op_buffer_single_sided(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let dist = req.require_param_f64("distance")?;
    if !dist.is_finite() {
        return Err(GeosError::illegal_argument(
            "Single-sided buffer distance must be finite",
        ));
    }
    let left_side = req.param_bool_or("leftSide", true)?;
    let mut bp = BufferParameters::new();
    bp.set_join_style(JoinStyle::JoinRound);
    if let Some(qs) = req.param_i32("quadrantSegments")? {
        bp.set_quadrant_segments(qs);
    }
    let mut builder = BufferBuilder::new(bp);
    let mut res = builder.buffer_line_single_sided(&a, dist, left_side)?;
    res.set_srid(a.srid());
    Ok(geometry_response(req, &res))
}

// ============================================================================
// Polygonize, LineMerge, LineDissolve, BuildArea, MakeValid, Simplify, Split
// ============================================================================

fn op_polygonize(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let res = geos_api::polygonize_geometry(&a)?;
    Ok(geometry_response(req, &res))
}

/// Mirrors `XMLTester.cpp` `linemerge`: runs `LineMerger::getMergedLineStrings()` and wraps
/// the merged lines in a `GeometryCollection`.
fn op_linemerge(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let mut merger = LineMerger::new();
    merger.add(&a);
    let lines: Vec<Geometry> = merger
        .get_merged_line_strings()?
        .into_iter()
        .map(Into::into)
        .collect();
    let mut res: Geometry = a.factory().create_geometry_collection(lines).into();
    res.set_srid(a.srid());
    Ok(geometry_response(req, &res))
}

fn op_line_dissolve(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let res = geos_api::line_dissolve(&a);
    Ok(geometry_response(req, &res))
}

fn op_buildarea(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let res = geos_api::build_area(&a)?;
    Ok(geometry_response(req, &res))
}

fn op_makevalid(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let res = geos_api::make_valid(&a)?;
    Ok(geometry_response(req, &res))
}

fn op_simplifydp(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let tolerance = req.require_param_f64("tolerance")?;
    let res = geos_api::simplify(&a, tolerance)?;
    Ok(geometry_response(req, &res))
}

fn op_simplifytp(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let tolerance = req.require_param_f64("tolerance")?;
    let res = geos_api::topology_preserve_simplify(&a, tolerance)?;
    Ok(geometry_response(req, &res))
}

fn op_split(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let res = geos_api::split(&a, &b)?;
    Ok(geometry_response(req, &res))
}

// ============================================================================
// Distance, MinimumClearance, UnionLength, UnionArea
// ============================================================================

fn op_distance(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let dist = geos_api::distance(&a, &b)?;
    Ok(Response::number(req.id.clone(), dist))
}

fn op_minclearance(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let dist = geos_api::minimum_clearance(&a)?;
    Ok(Response::number(req.id.clone(), dist))
}

fn op_minclearanceline(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let res = geos_api::minimum_clearance_line(&a)?;
    Ok(geometry_response(req, &res))
}

fn op_unionlength(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let len = geos_api::unary_union_ng(&a)?.length();
    Ok(Response::number(req.id.clone(), len))
}

fn op_unionarea(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let area = geos_api::unary_union_ng(&a)?.area();
    Ok(Response::number(req.id.clone(), area))
}

// ============================================================================
// Overlay Area Consistency Tests (`overlayareatest` & `areatest`)
// ============================================================================

/// Mirrors `XMLTester.cpp` `overlayareatest` (`Test::areaDelta`):
/// evaluates all 5 `OverlayNGRobust` binary operations, computes the normalized maximum
/// identity discrepancy `score = maxDelta / (areaA + areaB)` (`0.0` if either input has zero
/// area), reports `valid = score < 1e-6`, and attaches `outputValid` when
/// `checkValidOutput=true`.
fn op_overlayareatest(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;

    let area_a = a.area();
    let area_b = b.area();

    // Mirrors XMLTester.cpp Test::areaDelta: if either input has zero area
    // (non-polygonal or empty), short-circuit with zero delta and zero areas.
    if area_a == 0.0 || area_b == 0.0 {
        let mut obj = JsonObject::with_capacity(7);
        obj.insert("valid", JsonValue::Bool(true));
        obj.insert("score", encode_f64(0.0));
        obj.insert("areaU", encode_f64(0.0));
        obj.insert("areaI", encode_f64(0.0));
        obj.insert("areaDab", encode_f64(0.0));
        obj.insert("areaDba", encode_f64(0.0));
        obj.insert("areaSD", encode_f64(0.0));
        let output_valid = req.check_valid_output.then_some(true);
        return Ok(
            Response::json(req.id.clone(), JsonValue::Object(obj)).with_output_valid(output_valid)
        );
    }

    let g_u = OverlayNGRobust::union(&a, &b)?;
    let g_i = OverlayNGRobust::intersection(&a, &b)?;
    let g_dab = OverlayNGRobust::difference(&a, &b)?;
    let g_dba = OverlayNGRobust::difference(&b, &a)?;
    let g_sd = OverlayNGRobust::sym_difference(&a, &b)?;

    let area_u = g_u.area();
    let area_i = g_i.area();
    let area_dab = g_dab.area();
    let area_dba = g_dba.area();
    let area_sd = g_sd.area();

    let mut max_delta = 0.0_f64;
    for delta in [
        (area_a - area_i - area_dab).abs(),
        (area_b - area_i - area_dba).abs(),
        (area_dab + area_dba - area_sd).abs(),
        (area_i + area_sd - area_u).abs(),
        (area_u - area_i - area_dab - area_dba).abs(),
    ] {
        if delta > max_delta {
            max_delta = delta;
        }
    }
    let score = max_delta / (area_a + area_b);
    let valid = score < 1e-6;

    let mut obj = JsonObject::with_capacity(7);
    obj.insert("valid", JsonValue::Bool(valid));
    obj.insert("score", encode_f64(score));
    obj.insert("areaU", encode_f64(area_u));
    obj.insert("areaI", encode_f64(area_i));
    obj.insert("areaDab", encode_f64(area_dab));
    obj.insert("areaDba", encode_f64(area_dba));
    obj.insert("areaSD", encode_f64(area_sd));

    let output_valid = req.check_valid_output.then(|| {
        check_output_valid(&g_u)
            && check_output_valid(&g_i)
            && check_output_valid(&g_dab)
            && check_output_valid(&g_dba)
            && check_output_valid(&g_sd)
    });

    Ok(Response::json(req.id.clone(), JsonValue::Object(obj)).with_output_valid(output_valid))
}

/// Mirrors `XMLTester.cpp` `areatest`:
/// evaluates all 5 overlay operations (`intersection`, `difference(a,b)`, `difference(b,a)`,
/// `symDifference`, `union`), computes the unnormalized maximum discrepancy across the 4 area
/// identities (`score`), and attaches `outputValid` when `checkValidOutput=true`.
fn op_areatest(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    // Validate `toleratedDiff` if supplied by the caller.
    let _tolerated_diff = req.param_f64("toleratedDiff")?;

    let g_i = geos_api::intersection(&a, &b)?;
    let g_dab = geos_api::difference(&a, &b)?;
    let g_dba = geos_api::difference(&b, &a)?;
    let g_sd = geos_api::sym_difference(&a, &b)?;
    let g_u = geos_api::union(&a, &b)?;

    let area_a = a.area();
    let area_b = b.area();
    let area_i = g_i.area();
    let area_dab = g_dab.area();
    let area_dba = g_dba.area();
    let area_sd = g_sd.area();
    let area_u = g_u.area();

    let mut score = 0.0_f64;
    for diff in [
        (area_a - area_i - area_dab).abs(),
        (area_b - area_i - area_dba).abs(),
        (area_dab + area_dba - area_sd).abs(),
        (area_i + area_sd - area_u).abs(),
    ] {
        if diff > score {
            score = diff;
        }
    }

    let mut obj = JsonObject::with_capacity(6);
    obj.insert("score", encode_f64(score));
    obj.insert("areaU", encode_f64(area_u));
    obj.insert("areaI", encode_f64(area_i));
    obj.insert("areaDab", encode_f64(area_dab));
    obj.insert("areaDba", encode_f64(area_dba));
    obj.insert("areaSD", encode_f64(area_sd));

    let output_valid = req.check_valid_output.then(|| {
        check_output_valid(&g_i)
            && check_output_valid(&g_dab)
            && check_output_valid(&g_dba)
            && check_output_valid(&g_sd)
            && check_output_valid(&g_u)
    });

    Ok(Response::json(req.id.clone(), JsonValue::Object(obj)).with_output_valid(output_valid))
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeSet;

    use geos_io::json::JsonValue;
    use geos_io::{WKBWriter, WKTReader};

    use super::*;
    use crate::protocol::parse_request_line;

    fn run_json(line: &str) -> JsonValue {
        let req = parse_request_line(line).expect("valid request JSON");
        execute(&req)
            .expect("op should be handled by xmltester_ops")
            .to_json_value()
    }

    fn assert_ok_bool(resp: &JsonValue, expected: bool) {
        assert_eq!(resp.get("ok").and_then(JsonValue::as_bool), Some(true));
        assert_eq!(resp.get("kind").and_then(JsonValue::as_str), Some("bool"));
        assert_eq!(
            resp.get("value").and_then(JsonValue::as_bool),
            Some(expected)
        );
    }

    fn assert_ok_geom(resp: &JsonValue) -> &str {
        assert_eq!(
            resp.get("ok").and_then(JsonValue::as_bool),
            Some(true),
            "expected ok=true, got {resp}"
        );
        assert_eq!(
            resp.get("kind").and_then(JsonValue::as_str),
            Some("geometry")
        );
        resp.get("wkt")
            .and_then(JsonValue::as_str)
            .expect("geometry response must have wkt")
    }

    fn assert_ok_number(resp: &JsonValue) -> f64 {
        assert_eq!(
            resp.get("ok").and_then(JsonValue::as_bool),
            Some(true),
            "expected ok=true, got {resp}"
        );
        assert_eq!(resp.get("kind").and_then(JsonValue::as_str), Some("number"));
        resp.get("value")
            .and_then(JsonValue::as_f64)
            .expect("finite number response")
    }

    #[test]
    fn op_table_has_52_unique_ops_and_unknown_returns_none() {
        assert_eq!(XMLTESTER_OPS.len(), 52);
        let unique: BTreeSet<&str> = XMLTESTER_OPS.into_iter().collect();
        assert_eq!(unique.len(), 52);

        let unknown = parse_request_line(r#"{"id":1,"op":"not_an_xmltester_op"}"#).unwrap();
        assert!(execute(&unknown).is_none());

        // C-API op names must not be claimed by xmltester_ops
        for capi_op in [
            "wkt_roundtrip",
            "buffer_params",
            "equals_exact",
            "distance_within",
            "polygonize_capi",
            "line_merge_directed",
        ] {
            let line = format!(r#"{{"id":"c","op":"{capi_op}"}}"#);
            let req = parse_request_line(&line).unwrap();
            assert!(
                execute(&req).is_none(),
                "xmltester_ops must not claim C-API op `{capi_op}`"
            );
        }
    }

    #[test]
    fn predicates_relate_validity_simplicity_and_prepared_parity() {
        let poly_a = "POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))";
        let poly_overlap = "POLYGON ((5 5, 15 5, 15 15, 5 15, 5 5))";
        let poly_inside = "POLYGON ((2 2, 8 2, 8 8, 2 8, 2 2))";
        let poly_touch = "POLYGON ((10 0, 20 0, 20 10, 10 10, 10 0))";
        let poly_disjoint = "POLYGON ((20 20, 30 20, 30 30, 20 30, 20 20))";
        let line_cross = "LINESTRING (-2 5, 12 5)";

        // relate, isvalid, issimple
        assert_ok_bool(
            &run_json(&format!(
                r#"{{"id":1,"op":"relate","a":"{poly_a}","b":"{poly_inside}","params":{{"pattern":"T*****FF*"}}}}"#
            )),
            true,
        );
        assert_ok_bool(
            &run_json(&format!(
                r#"{{"id":2,"op":"relate","a":"{poly_a}","b":"{poly_inside}","prepared":true,"params":{{"pattern":"212FF1FF2"}}}}"#
            )),
            true,
        );
        assert_ok_bool(
            &run_json(&format!(r#"{{"id":3,"op":"isvalid","a":"{poly_a}"}}"#)),
            true,
        );
        assert_ok_bool(
            &run_json(r#"{"id":4,"op":"isvalid","a":"POLYGON ((0 0, 10 10, 10 0, 0 10, 0 0))"}"#),
            false,
        );
        assert_ok_bool(
            &run_json(r#"{"id":5,"op":"issimple","a":"LINESTRING (0 0, 5 5, 10 0)"}"#),
            true,
        );
        assert_ok_bool(
            &run_json(r#"{"id":6,"op":"issimple","a":"LINESTRING (0 0, 10 10, 10 0, 0 10)"}"#),
            false,
        );

        // All 9 prepared-capable spatial predicates tested both unprepared & prepared
        let cases: &[(&str, &str, &str, bool)] = &[
            ("intersects", poly_a, poly_overlap, true),
            ("intersects", poly_a, poly_disjoint, false),
            ("contains", poly_a, poly_inside, true),
            ("contains", poly_inside, poly_a, false),
            ("overlaps", poly_a, poly_overlap, true),
            ("overlaps", poly_a, poly_inside, false),
            ("within", poly_inside, poly_a, true),
            ("within", poly_a, poly_inside, false),
            ("touches", poly_a, poly_touch, true),
            ("touches", poly_a, poly_overlap, false),
            ("crosses", line_cross, poly_a, true),
            ("crosses", poly_a, poly_overlap, false),
            ("disjoint", poly_a, poly_disjoint, true),
            ("disjoint", poly_a, poly_touch, false),
            ("covers", poly_a, poly_inside, true),
            ("covers", poly_inside, poly_a, false),
            ("coveredby", poly_inside, poly_a, true),
            ("coveredby", poly_a, poly_inside, false),
        ];
        for &(op, a, b, expected) in cases {
            for prepared in [false, true] {
                let line = format!(
                    r#"{{"id":"{op}-{prepared}","op":"{op}","a":"{a}","b":"{b}","prepared":{prepared}}}"#
                );
                assert_ok_bool(&run_json(&line), expected);
            }
        }

        // equalstopo, equalsexact, equalsnorm, iswithindistance
        assert_ok_bool(
            &run_json(
                r#"{"id":10,"op":"equalstopo","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","b":"POLYGON ((10 0, 10 10, 0 10, 0 0, 10 0))"}"#,
            ),
            true,
        );
        assert_ok_bool(
            &run_json(
                r#"{"id":11,"op":"equalsexact","a":"POINT (1 2)","b":"POINT (1.05 2)","params":{"tolerance":0.1}}"#,
            ),
            true,
        );
        assert_ok_bool(
            &run_json(r#"{"id":12,"op":"equalsexact","a":"POINT (1 2)","b":"POINT (1.05 2)"}"#),
            false,
        );
        assert_ok_bool(
            &run_json(
                r#"{"id":13,"op":"equalsnorm","a":"LINESTRING (2 2, 0 0)","b":"LINESTRING (0 0, 2 2)"}"#,
            ),
            true,
        );
        assert_ok_bool(
            &run_json(
                r#"{"id":14,"op":"iswithindistance","a":"POINT (0 0)","b":"POINT (3 4)","params":{"distance":5.0}}"#,
            ),
            true,
        );
        assert_ok_bool(
            &run_json(
                r#"{"id":15,"op":"iswithindistance","a":"POINT (0 0)","b":"POINT (3 4)","params":{"distance":4.9}}"#,
            ),
            false,
        );
    }

    #[test]
    fn overlay_and_snap_rounding_ops_cover_all_variants() {
        let a = "POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))";
        let b = "POLYGON ((5 5, 15 5, 15 15, 5 15, 5 5))";
        let reader = WKTReader::new();

        for op in ["intersection", "intersectionng", "intersectionsin"] {
            let resp = run_json(&format!(
                r#"{{"id":"{op}","op":"{op}","a":"{a}","b":"{b}","checkValidOutput":true}}"#
            ));
            let wkt = assert_ok_geom(&resp);
            assert_eq!(
                resp.get("outputValid").and_then(JsonValue::as_bool),
                Some(true)
            );
            assert!((reader.read(wkt).unwrap().area() - 25.0).abs() < 1e-10);
        }

        for op in ["union", "unionng"] {
            let resp_bin = run_json(&format!(
                r#"{{"id":"{op}-bin","op":"{op}","a":"{a}","b":"{b}"}}"#
            ));
            let wkt_bin = assert_ok_geom(&resp_bin);
            assert!((reader.read(wkt_bin).unwrap().area() - 175.0).abs() < 1e-10);

            // Unary union when `b` is omitted
            let mp = "MULTIPOLYGON (((0 0, 6 0, 6 6, 0 6, 0 0)), ((4 0, 10 0, 10 6, 4 6, 4 0)))";
            let resp_unary = run_json(&format!(r#"{{"id":"{op}-unary","op":"{op}","a":"{mp}"}}"#));
            let wkt_unary = assert_ok_geom(&resp_unary);
            assert!((reader.read(wkt_unary).unwrap().area() - 60.0).abs() < 1e-10);
        }

        for op in ["difference", "differenceng"] {
            let resp = run_json(&format!(
                r#"{{"id":"{op}","op":"{op}","a":"{a}","b":"{b}"}}"#
            ));
            let wkt = assert_ok_geom(&resp);
            assert!((reader.read(wkt).unwrap().area() - 75.0).abs() < 1e-10);
        }

        for op in ["symdifference", "symdifferenceng"] {
            let resp = run_json(&format!(
                r#"{{"id":"{op}","op":"{op}","a":"{a}","b":"{b}"}}"#
            ));
            let wkt = assert_ok_geom(&resp);
            assert!((reader.read(wkt).unwrap().area() - 150.0).abs() < 1e-10);
        }

        // Snap-rounding ops (default scale=1 and explicit scale=10)
        let fa = "POLYGON ((0.1 0.1, 10.1 0.1, 10.1 10.1, 0.1 10.1, 0.1 0.1))";
        let fb = "POLYGON ((4.9 4.9, 14.9 4.9, 14.9 14.9, 4.9 14.9, 4.9 4.9))";
        let sr_inter = run_json(&format!(
            r#"{{"id":"isr","op":"intersectionsr","a":"{fa}","b":"{fb}"}}"#
        ));
        assert!((reader.read(assert_ok_geom(&sr_inter)).unwrap().area() - 25.0).abs() < 1e-10);

        let sr_union_bin = run_json(&format!(
            r#"{{"id":"usr-b","op":"unionsr","a":"{fa}","b":"{fb}","params":{{"scale":1}}}}"#
        ));
        assert!((reader.read(assert_ok_geom(&sr_union_bin)).unwrap().area() - 175.0).abs() < 1e-10);

        let sr_mp = "MULTIPOLYGON (((0.1 0.1, 5.1 0.1, 5.1 5.1, 0.1 5.1, 0.1 0.1)), ((4.9 0.1, 10.1 0.1, 10.1 5.1, 4.9 5.1, 4.9 0.1)))";
        let sr_union_unary = run_json(&format!(
            r#"{{"id":"usr-u","op":"unionsr","a":"{sr_mp}","params":{{"scale":1}}}}"#
        ));
        assert!(
            (reader.read(assert_ok_geom(&sr_union_unary)).unwrap().area() - 50.0).abs() < 1e-10
        );

        let sr_diff = run_json(&format!(
            r#"{{"id":"dsr","op":"differencesr","a":"{fa}","b":"{fb}","params":{{"scale":1}}}}"#
        ));
        assert!((reader.read(assert_ok_geom(&sr_diff)).unwrap().area() - 75.0).abs() < 1e-10);

        let sr_sym = run_json(&format!(
            r#"{{"id":"sdsr","op":"symdifferencesr","a":"{fa}","b":"{fb}","params":{{"scale":1}}}}"#
        ));
        assert!((reader.read(assert_ok_geom(&sr_sym)).unwrap().area() - 150.0).abs() < 1e-10);
    }

    #[test]
    fn constructive_buffer_linear_repair_simplify_and_split_ops() {
        let reader = WKTReader::new();

        // densify
        let dens = run_json(
            r#"{"id":1,"op":"densify","a":"LINESTRING (0 0, 10 0)","params":{"tolerance":2.5}}"#,
        );
        assert_eq!(reader.read(assert_ok_geom(&dens)).unwrap().num_points(), 5);

        // getboundary, getcentroid, getinteriorpoint, convexhull
        let bnd = run_json(
            r#"{"id":2,"op":"getboundary","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))"}"#,
        );
        assert!((reader.read(assert_ok_geom(&bnd)).unwrap().length() - 40.0).abs() < 1e-10);

        let ctr = run_json(
            r#"{"id":3,"op":"getcentroid","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))"}"#,
        );
        assert_eq!(assert_ok_geom(&ctr), "POINT (5 5)");

        let ip = run_json(
            r#"{"id":4,"op":"getinteriorpoint","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))"}"#,
        );
        assert_eq!(assert_ok_geom(&ip), "POINT (5 5)");
        let ip_empty = run_json(r#"{"id":41,"op":"getinteriorpoint","a":"POLYGON EMPTY"}"#);
        assert_eq!(assert_ok_geom(&ip_empty), "POINT EMPTY");

        let ch = run_json(
            r#"{"id":5,"op":"convexhull","a":"MULTIPOINT ((0 0), (10 0), (5 5), (0 10), (10 10))"}"#,
        );
        assert!((reader.read(assert_ok_geom(&ch)).unwrap().area() - 100.0).abs() < 1e-10);

        // buffer, buffermitredjoin, buffersinglesided
        let buf = run_json(
            r#"{"id":6,"op":"buffer","a":"POINT (0 0)","params":{"distance":5,"quadrantSegments":8},"checkValidOutput":true}"#,
        );
        let buf_area = reader.read(assert_ok_geom(&buf)).unwrap().area();
        assert!(buf_area > 76.0 && buf_area < 79.0);
        assert_eq!(
            buf.get("outputValid").and_then(JsonValue::as_bool),
            Some(true)
        );

        let buf_mitre = run_json(
            r#"{"id":7,"op":"buffermitredjoin","a":"LINESTRING (0 0, 10 0, 10 10)","params":{"distance":1,"quadrantSegments":4}}"#,
        );
        assert!(reader.read(assert_ok_geom(&buf_mitre)).unwrap().area() > 40.0);

        let buf_ss_left = run_json(
            r#"{"id":8,"op":"buffersinglesided","a":"LINESTRING (0 0, 10 0, 10 10)","params":{"distance":1,"quadrantSegments":8,"leftSide":true}}"#,
        );
        let buf_ss_right = run_json(
            r#"{"id":9,"op":"buffersinglesided","a":"LINESTRING (0 0, 10 0, 10 10)","params":{"distance":1,"quadrantSegments":8,"leftSide":false}}"#,
        );
        let left_len = reader.read(assert_ok_geom(&buf_ss_left)).unwrap().length();
        let right_len = reader.read(assert_ok_geom(&buf_ss_right)).unwrap().length();
        assert!(left_len > 17.0 && left_len < 19.0);
        assert!(right_len > 21.0);

        // polygonize
        let polyz = run_json(
            r#"{"id":10,"op":"polygonize","a":"MULTILINESTRING ((0 0, 10 0), (10 0, 10 10), (10 10, 0 10), (0 10, 0 0))"}"#,
        );
        let polyz_wkt = assert_ok_geom(&polyz);
        assert!(polyz_wkt.starts_with("GEOMETRYCOLLECTION"));
        assert!((reader.read(polyz_wkt).unwrap().area() - 100.0).abs() < 1e-10);

        // linemerge (must return GEOMETRYCOLLECTION matching XMLTester.cpp)
        let lm = run_json(
            r#"{"id":11,"op":"linemerge","a":"MULTILINESTRING ((0 0, 5 0), (5 0, 10 0))"}"#,
        );
        let lm_wkt = assert_ok_geom(&lm);
        assert_eq!(lm_wkt, "GEOMETRYCOLLECTION (LINESTRING (0 0, 5 0, 10 0))");

        // line_dissolve
        let ld = run_json(
            r#"{"id":12,"op":"line_dissolve","a":"MULTILINESTRING ((0 0, 5 0, 10 0), (5 0, 10 0))"}"#,
        );
        assert!((reader.read(assert_ok_geom(&ld)).unwrap().length() - 10.0).abs() < 1e-10);

        // buildarea
        let ba = run_json(
            r#"{"id":13,"op":"buildarea","a":"MULTILINESTRING ((0 0, 10 0, 10 10, 0 10, 0 0), (3 3, 7 3, 7 7, 3 7, 3 3))"}"#,
        );
        assert!((reader.read(assert_ok_geom(&ba)).unwrap().area() - 84.0).abs() < 1e-10);

        // makevalid
        let mv = run_json(
            r#"{"id":14,"op":"makevalid","a":"POLYGON ((0 0, 10 10, 10 0, 0 10, 0 0))","checkValidOutput":true}"#,
        );
        assert!((reader.read(assert_ok_geom(&mv)).unwrap().area() - 50.0).abs() < 1e-10);
        assert_eq!(
            mv.get("outputValid").and_then(JsonValue::as_bool),
            Some(true)
        );

        // simplifydp & simplifytp
        let sdp = run_json(
            r#"{"id":15,"op":"simplifydp","a":"LINESTRING (0 0, 5 0.1, 10 0)","params":{"tolerance":0.5}}"#,
        );
        assert_eq!(assert_ok_geom(&sdp), "LINESTRING (0 0, 10 0)");

        let stp = run_json(
            r#"{"id":16,"op":"simplifytp","a":"LINESTRING (0 0, 5 0.1, 10 0)","params":{"tolerance":0.5}}"#,
        );
        assert_eq!(assert_ok_geom(&stp), "LINESTRING (0 0, 10 0)");

        // split
        let sp = run_json(
            r#"{"id":17,"op":"split","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","b":"LINESTRING (5 -1, 5 11)"}"#,
        );
        let sp_geom = reader.read(assert_ok_geom(&sp)).unwrap();
        assert_eq!(sp_geom.num_geometries(), 2);
        assert!((sp_geom.area() - 100.0).abs() < 1e-10);
    }

    #[test]
    fn measurements_minclearance_union_metrics_and_area_tests() {
        let reader = WKTReader::new();

        // distance (finite and empty -> "Inf")
        let d = run_json(r#"{"id":1,"op":"distance","a":"POINT (0 0)","b":"POINT (3 4)"}"#);
        assert!((assert_ok_number(&d) - 5.0).abs() < 1e-12);

        let d_empty = run_json(r#"{"id":2,"op":"distance","a":"POINT (0 0)","b":"POINT EMPTY"}"#);
        assert_eq!(
            d_empty.get("kind").and_then(JsonValue::as_str),
            Some("number")
        );
        assert_eq!(
            d_empty.get("value").and_then(JsonValue::as_str),
            Some("Inf")
        );

        // minclearance & minclearanceline
        let mc = run_json(
            r#"{"id":3,"op":"minclearance","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))"}"#,
        );
        assert!((assert_ok_number(&mc) - 10.0).abs() < 1e-10);

        let mc_inf = run_json(r#"{"id":4,"op":"minclearance","a":"POINT (1 2)"}"#);
        assert_eq!(mc_inf.get("value").and_then(JsonValue::as_str), Some("Inf"));

        let mcl = run_json(
            r#"{"id":5,"op":"minclearanceline","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))"}"#,
        );
        assert!((reader.read(assert_ok_geom(&mcl)).unwrap().length() - 10.0).abs() < 1e-10);

        // unionlength & unionarea
        let ul = run_json(
            r#"{"id":6,"op":"unionlength","a":"MULTILINESTRING ((0 0, 10 0), (5 0, 15 0))"}"#,
        );
        assert!((assert_ok_number(&ul) - 15.0).abs() < 1e-10);

        let ua = run_json(
            r#"{"id":7,"op":"unionarea","a":"MULTIPOLYGON (((0 0, 6 0, 6 6, 0 6, 0 0)), ((4 0, 10 0, 10 6, 4 6, 4 0)))"}"#,
        );
        assert!((assert_ok_number(&ua) - 60.0).abs() < 1e-10);

        // overlayareatest (with and without checkValidOutput)
        let oat = run_json(
            r#"{"id":8,"op":"overlayareatest","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","b":"POLYGON ((5 5, 15 5, 15 15, 5 15, 5 5))","checkValidOutput":true}"#,
        );
        assert_eq!(oat.get("ok").and_then(JsonValue::as_bool), Some(true));
        assert_eq!(oat.get("kind").and_then(JsonValue::as_str), Some("json"));
        assert_eq!(
            oat.get("outputValid").and_then(JsonValue::as_bool),
            Some(true)
        );
        let oat_val = oat.get("value").unwrap();
        assert_eq!(
            oat_val.get("valid").and_then(JsonValue::as_bool),
            Some(true)
        );
        assert!(oat_val.get("score").and_then(JsonValue::as_f64).unwrap() < 1e-12);
        assert!((oat_val.get("areaU").and_then(JsonValue::as_f64).unwrap() - 175.0).abs() < 1e-10);
        assert!((oat_val.get("areaI").and_then(JsonValue::as_f64).unwrap() - 25.0).abs() < 1e-10);
        assert!((oat_val.get("areaDab").and_then(JsonValue::as_f64).unwrap() - 75.0).abs() < 1e-10);
        assert!((oat_val.get("areaDba").and_then(JsonValue::as_f64).unwrap() - 75.0).abs() < 1e-10);
        assert!((oat_val.get("areaSD").and_then(JsonValue::as_f64).unwrap() - 150.0).abs() < 1e-10);

        // overlayareatest with empty B (zero area guard -> score 0.0, valid true)
        let oat_empty = run_json(
            r#"{"id":81,"op":"overlayareatest","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","b":"POLYGON EMPTY"}"#,
        );
        assert!(oat_empty.get("outputValid").is_none());
        let oat_empty_val = oat_empty.get("value").unwrap();
        assert_eq!(
            oat_empty_val.get("valid").and_then(JsonValue::as_bool),
            Some(true)
        );
        assert_eq!(
            oat_empty_val.get("score").and_then(JsonValue::as_f64),
            Some(0.0)
        );

        // areatest (with checkValidOutput)
        let at = run_json(
            r#"{"id":9,"op":"areatest","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","b":"POLYGON ((5 5, 15 5, 15 15, 5 15, 5 5))","params":{"toleratedDiff":1e-6},"checkValidOutput":true}"#,
        );
        assert_eq!(at.get("ok").and_then(JsonValue::as_bool), Some(true));
        assert_eq!(at.get("kind").and_then(JsonValue::as_str), Some("json"));
        assert_eq!(
            at.get("outputValid").and_then(JsonValue::as_bool),
            Some(true)
        );
        let at_val = at.get("value").unwrap();
        assert!(at_val.get("valid").is_none());
        assert!(at_val.get("score").and_then(JsonValue::as_f64).unwrap() < 1e-12);
        assert!((at_val.get("areaU").and_then(JsonValue::as_f64).unwrap() - 175.0).abs() < 1e-10);
        assert!((at_val.get("areaI").and_then(JsonValue::as_f64).unwrap() - 25.0).abs() < 1e-10);
        assert!((at_val.get("areaDab").and_then(JsonValue::as_f64).unwrap() - 75.0).abs() < 1e-10);
        assert!((at_val.get("areaDba").and_then(JsonValue::as_f64).unwrap() - 75.0).abs() < 1e-10);
        assert!((at_val.get("areaSD").and_then(JsonValue::as_f64).unwrap() - 150.0).abs() < 1e-10);
    }

    #[test]
    fn hexwkb_precision_model_and_error_handling() {
        let reader = WKTReader::new();
        let poly = reader
            .read("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))")
            .unwrap();
        let hex = WKBWriter::new().write_hex(&poly).unwrap();

        // Auto-detected HEXWKB input
        let resp = run_json(&format!(r#"{{"id":"hex","op":"getcentroid","a":"{hex}"}}"#));
        assert_eq!(assert_ok_geom(&resp), "POINT (5 5)");

        // Explicit FIXED precision model applied to overlay
        let fixed_resp = run_json(
            r#"{"id":"fix","op":"intersection","a":"POLYGON ((0.12 0.12, 10.12 0.12, 10.12 10.12, 0.12 10.12, 0.12 0.12))","b":"POLYGON ((4.88 4.88, 14.88 4.88, 14.88 14.88, 4.88 14.88, 4.88 4.88))","precision":{"type":"FIXED","scale":1.0}}"#,
        );
        assert!((reader.read(assert_ok_geom(&fixed_resp)).unwrap().area() - 25.0).abs() < 1e-10);

        // Malformed inputs / missing params produce clean ok=false error JSON
        for bad in [
            r#"{"id":"e1","op":"isvalid"}"#,
            r#"{"id":"e2","op":"intersection","a":"POINT (0 0)"}"#,
            r#"{"id":"e3","op":"relate","a":"POINT (0 0)","b":"POINT (0 0)"}"#,
            r#"{"id":"e4","op":"relate","a":"POINT (0 0)","b":"POINT (0 0)","params":{"pattern":"BAD"}}"#,
            r#"{"id":"e5","op":"buffer","a":"POINT (0 0)","params":{"distance":"NaN"}}"#,
            r#"{"id":"e6","op":"buffersinglesided","a":"LINESTRING (0 0, 1 1)","params":{"distance":"Inf"}}"#,
            r#"{"id":"e7","op":"intersectionsr","a":"POINT (0 0)","b":"POINT (0 0)","params":{"scale":0}}"#,
            r#"{"id":"e8","op":"isvalid","a":"NOT A VALID WKT"}"#,
            r#"{"id":"e9","op":"densify","a":"LINESTRING (0 0, 1 1)"}"#,
            r#"{"id":"e10","op":"areatest","a":"POINT (0 0)","b":"POINT (0 0)","params":{"toleratedDiff":"bad"}}"#,
        ] {
            let resp = run_json(bad);
            assert_eq!(
                resp.get("ok").and_then(JsonValue::as_bool),
                Some(false),
                "expected ok=false for `{bad}`, got {resp}"
            );
            assert!(resp.get("error").and_then(JsonValue::as_str).is_some());
        }
    }

    #[test]
    fn all_52_ops_are_deterministic_across_threads() {
        let a_poly = "POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))";
        let b_poly = "POLYGON ((5 5, 15 5, 15 15, 5 15, 5 5))";
        let line_a = "LINESTRING (0 0, 5 0, 10 0)";
        let mls = "MULTILINESTRING ((0 0, 10 0), (10 0, 10 10), (10 10, 0 10), (0 10, 0 0))";
        let requests: Vec<String> = vec![
            format!(
                r#"{{"id":1,"op":"relate","a":"{a_poly}","b":"{b_poly}","params":{{"pattern":"212101212"}}}}"#
            ),
            format!(r#"{{"id":2,"op":"isvalid","a":"{a_poly}"}}"#),
            format!(r#"{{"id":3,"op":"issimple","a":"{line_a}"}}"#),
            format!(r#"{{"id":4,"op":"intersects","a":"{a_poly}","b":"{b_poly}"}}"#),
            format!(r#"{{"id":5,"op":"contains","a":"{a_poly}","b":"{b_poly}"}}"#),
            format!(r#"{{"id":6,"op":"overlaps","a":"{a_poly}","b":"{b_poly}"}}"#),
            format!(r#"{{"id":7,"op":"within","a":"{a_poly}","b":"{b_poly}"}}"#),
            format!(r#"{{"id":8,"op":"touches","a":"{a_poly}","b":"{b_poly}"}}"#),
            format!(r#"{{"id":9,"op":"crosses","a":"{line_a}","b":"{b_poly}"}}"#),
            format!(r#"{{"id":10,"op":"disjoint","a":"{a_poly}","b":"{b_poly}"}}"#),
            format!(r#"{{"id":11,"op":"covers","a":"{a_poly}","b":"{b_poly}"}}"#),
            format!(r#"{{"id":12,"op":"coveredby","a":"{a_poly}","b":"{b_poly}"}}"#),
            format!(r#"{{"id":13,"op":"equalstopo","a":"{a_poly}","b":"{a_poly}"}}"#),
            format!(r#"{{"id":14,"op":"equalsexact","a":"{a_poly}","b":"{a_poly}"}}"#),
            format!(r#"{{"id":15,"op":"equalsnorm","a":"{a_poly}","b":"{a_poly}"}}"#),
            format!(
                r#"{{"id":16,"op":"iswithindistance","a":"{a_poly}","b":"{b_poly}","params":{{"distance":1.0}}}}"#
            ),
            format!(r#"{{"id":17,"op":"intersection","a":"{a_poly}","b":"{b_poly}"}}"#),
            format!(r#"{{"id":18,"op":"intersectionng","a":"{a_poly}","b":"{b_poly}"}}"#),
            format!(r#"{{"id":19,"op":"intersectionsin","a":"{a_poly}","b":"{b_poly}"}}"#),
            format!(r#"{{"id":20,"op":"union","a":"{a_poly}","b":"{b_poly}"}}"#),
            format!(r#"{{"id":21,"op":"unionng","a":"{a_poly}","b":"{b_poly}"}}"#),
            format!(r#"{{"id":22,"op":"difference","a":"{a_poly}","b":"{b_poly}"}}"#),
            format!(r#"{{"id":23,"op":"differenceng","a":"{a_poly}","b":"{b_poly}"}}"#),
            format!(r#"{{"id":24,"op":"symdifference","a":"{a_poly}","b":"{b_poly}"}}"#),
            format!(r#"{{"id":25,"op":"symdifferenceng","a":"{a_poly}","b":"{b_poly}"}}"#),
            format!(
                r#"{{"id":26,"op":"intersectionsr","a":"{a_poly}","b":"{b_poly}","params":{{"scale":1}}}}"#
            ),
            format!(
                r#"{{"id":27,"op":"unionsr","a":"{a_poly}","b":"{b_poly}","params":{{"scale":1}}}}"#
            ),
            format!(
                r#"{{"id":28,"op":"differencesr","a":"{a_poly}","b":"{b_poly}","params":{{"scale":1}}}}"#
            ),
            format!(
                r#"{{"id":29,"op":"symdifferencesr","a":"{a_poly}","b":"{b_poly}","params":{{"scale":1}}}}"#
            ),
            format!(r#"{{"id":30,"op":"densify","a":"{line_a}","params":{{"tolerance":2.5}}}}"#),
            format!(r#"{{"id":31,"op":"getboundary","a":"{a_poly}"}}"#),
            format!(r#"{{"id":32,"op":"getcentroid","a":"{a_poly}"}}"#),
            format!(r#"{{"id":33,"op":"getinteriorpoint","a":"{a_poly}"}}"#),
            format!(r#"{{"id":34,"op":"convexhull","a":"{a_poly}"}}"#),
            format!(
                r#"{{"id":35,"op":"buffer","a":"{line_a}","params":{{"distance":1.0,"quadrantSegments":4}}}}"#
            ),
            format!(
                r#"{{"id":36,"op":"buffermitredjoin","a":"{line_a}","params":{{"distance":1.0,"quadrantSegments":4}}}}"#
            ),
            format!(
                r#"{{"id":37,"op":"buffersinglesided","a":"{line_a}","params":{{"distance":1.0,"quadrantSegments":4,"leftSide":true}}}}"#
            ),
            format!(r#"{{"id":38,"op":"polygonize","a":"{mls}"}}"#),
            format!(r#"{{"id":39,"op":"linemerge","a":"{mls}"}}"#),
            format!(r#"{{"id":40,"op":"line_dissolve","a":"{mls}"}}"#),
            format!(r#"{{"id":41,"op":"buildarea","a":"{mls}"}}"#),
            format!(r#"{{"id":42,"op":"makevalid","a":"{a_poly}"}}"#),
            format!(r#"{{"id":43,"op":"simplifydp","a":"{line_a}","params":{{"tolerance":0.1}}}}"#),
            format!(r#"{{"id":44,"op":"simplifytp","a":"{line_a}","params":{{"tolerance":0.1}}}}"#),
            format!(r#"{{"id":45,"op":"split","a":"{a_poly}","b":"LINESTRING (5 -1, 5 11)"}}"#),
            format!(r#"{{"id":46,"op":"distance","a":"{a_poly}","b":"{b_poly}"}}"#),
            format!(r#"{{"id":47,"op":"minclearance","a":"{a_poly}"}}"#),
            format!(r#"{{"id":48,"op":"minclearanceline","a":"{a_poly}"}}"#),
            format!(r#"{{"id":49,"op":"unionlength","a":"{mls}"}}"#),
            format!(r#"{{"id":50,"op":"unionarea","a":"{a_poly}"}}"#),
            format!(
                r#"{{"id":51,"op":"overlayareatest","a":"{a_poly}","b":"{b_poly}","checkValidOutput":true}}"#
            ),
            format!(
                r#"{{"id":52,"op":"areatest","a":"{a_poly}","b":"{b_poly}","params":{{"toleratedDiff":1e-6}},"checkValidOutput":true}}"#
            ),
        ];
        assert_eq!(requests.len(), 52);

        let run_all = || -> Vec<String> {
            requests
                .iter()
                .map(|line| {
                    let req = parse_request_line(line).unwrap();
                    let resp = execute(&req).unwrap();
                    let val = resp.to_json_value();
                    assert_eq!(
                        val.get("ok").and_then(JsonValue::as_bool),
                        Some(true),
                        "op `{}` failed: {val}",
                        req.op
                    );
                    resp.to_json_line()
                })
                .collect()
        };

        let baseline = run_all();
        std::thread::scope(|scope| {
            let handles: Vec<_> = (0..4).map(|_| scope.spawn(run_all)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }
}
