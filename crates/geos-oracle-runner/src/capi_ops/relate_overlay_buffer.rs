//! C-API relate, prepared geometry, precision overlay, union, noding, clipping, grid,
//! linear topology, polygonization, buffer, and offset curve operations (26 ops):
//!
//! `relate_matrix`, `relate_boundary_node_rule`, `relate_pattern_match`, `prepared_suite`,
//! `prepared_batch`, `intersection_prec`, `union_prec`, `unary_union_prec`,
//! `difference_prec`, `symdifference_prec`, `union_cascaded`, `disjoint_subset_union`,
//! `set_precision`, `snap`, `node`, `clip_by_rect`, `subdivide_by_grid`,
//! `grid_intersection_fractions`, `shared_paths`, `line_merge_directed`, `polygonize_capi`,
//! `polygonizer_get_cut_edges`, `polygonize_valid`, `polygonize_full`, `buffer_params`,
//! `offset_curve`.

use geos_rs::core::{GeosError, GeosResult};
use geos_rs::geom::Geometry;
use geos_rs::io::json::{JsonObject, JsonValue};
use geos_rs::{
    self, boundary_node_rule_from_i32, end_cap_style_from_i32, join_style_from_i32,
    BoundaryNodeRule, BufferParameters, EndCapStyle, JoinStyle, GEOS_PREC_KEEP_COLLAPSED,
    GEOS_PREC_NO_TOPO, GEOS_PREC_VALID_OUTPUT,
};

use crate::format::{encode_f64, encode_f64_array, format_wkt_normalized, geometry_response};
use crate::helpers::{prepared_batch, prepared_suite};
use crate::protocol::{InputFormat, Request, Response};

/// Upper bound on total grid cells (`nx * ny`) to guard against OOM-bomb requests.
const MAX_GRID_CELLS: usize = 10_000_000;

/// Dispatches a relate, prepared, overlay, polygonize, or buffer C-API operation if `req.op` matches.
pub fn try_execute(req: &Request) -> Option<GeosResult<Response>> {
    let res = match req.op.as_str() {
        "relate_matrix" => op_relate_matrix(req),
        "relate_boundary_node_rule" => op_relate_boundary_node_rule(req),
        "relate_pattern_match" => op_relate_pattern_match(req),
        "prepared_suite" => op_prepared_suite(req),
        "prepared_batch" => op_prepared_batch(req),
        "intersection_prec" => op_intersection_prec(req),
        "union_prec" => op_union_prec(req),
        "unary_union_prec" => op_unary_union_prec(req),
        "difference_prec" => op_difference_prec(req),
        "symdifference_prec" => op_symdifference_prec(req),
        "union_cascaded" => op_union_cascaded(req),
        "disjoint_subset_union" => op_disjoint_subset_union(req),
        "set_precision" => op_set_precision(req),
        "snap" => op_snap(req),
        "node" => op_node(req),
        "clip_by_rect" => op_clip_by_rect(req),
        "subdivide_by_grid" => op_subdivide_by_grid(req),
        "grid_intersection_fractions" => op_grid_intersection_fractions(req),
        "shared_paths" => op_shared_paths(req),
        "line_merge_directed" => op_line_merge_directed(req),
        "polygonize_capi" => op_polygonize_capi(req),
        "polygonizer_get_cut_edges" => op_polygonizer_get_cut_edges(req),
        "polygonize_valid" => op_polygonize_valid(req),
        "polygonize_full" => op_polygonize_full(req),
        "buffer_params" => op_buffer_params(req),
        "offset_curve" => op_offset_curve(req),
        _ => return None,
    };
    Some(res)
}

fn parse_boundary_node_rule(req: &Request) -> GeosResult<BoundaryNodeRule> {
    match req.param("rule") {
        None | Some(JsonValue::Null) => Ok(BoundaryNodeRule::Mod2),
        Some(JsonValue::String(s)) => {
            if s.eq_ignore_ascii_case("mod2") || s.eq_ignore_ascii_case("ogc") {
                Ok(BoundaryNodeRule::Mod2)
            } else if s.eq_ignore_ascii_case("endpoint") {
                Ok(BoundaryNodeRule::EndPoint)
            } else if s.eq_ignore_ascii_case("multivalent")
                || s.eq_ignore_ascii_case("multivalent_endpoint")
            {
                Ok(BoundaryNodeRule::MultiValentEndPoint)
            } else if s.eq_ignore_ascii_case("monovalent")
                || s.eq_ignore_ascii_case("monovalent_endpoint")
            {
                Ok(BoundaryNodeRule::MonoValentEndPoint)
            } else {
                Err(GeosError::illegal_argument(format!(
                    "unsupported boundary node rule `{s}`"
                )))
            }
        }
        Some(v) => {
            let code = v.as_i64().ok_or_else(|| {
                GeosError::illegal_argument("param `rule` must be an integer (1..=4) or rule name")
            })?;
            let code_i32 = i32::try_from(code)
                .map_err(|_| GeosError::illegal_argument("param `rule` out of range"))?;
            boundary_node_rule_from_i32(code_i32)
        }
    }
}

fn parse_optional_cap_style(req: &Request) -> GeosResult<Option<EndCapStyle>> {
    match req.param("capStyle") {
        None | Some(JsonValue::Null) => Ok(None),
        Some(JsonValue::String(s)) => {
            if s.eq_ignore_ascii_case("round") {
                Ok(Some(EndCapStyle::CapRound))
            } else if s.eq_ignore_ascii_case("flat") || s.eq_ignore_ascii_case("butt") {
                Ok(Some(EndCapStyle::CapFlat))
            } else if s.eq_ignore_ascii_case("square") {
                Ok(Some(EndCapStyle::CapSquare))
            } else {
                Err(GeosError::illegal_argument(format!(
                    "unsupported param `capStyle` `{s}`"
                )))
            }
        }
        Some(v) => {
            let code = v.as_i64().ok_or_else(|| {
                GeosError::illegal_argument("param `capStyle` must be an integer (1..=3) or name")
            })?;
            let code_i32 = i32::try_from(code)
                .map_err(|_| GeosError::illegal_argument("param `capStyle` out of range"))?;
            Ok(Some(end_cap_style_from_i32(code_i32)?))
        }
    }
}

fn parse_optional_join_style(req: &Request) -> GeosResult<Option<JoinStyle>> {
    match req.param("joinStyle") {
        None | Some(JsonValue::Null) => Ok(None),
        Some(JsonValue::String(s)) => {
            if s.eq_ignore_ascii_case("round") {
                Ok(Some(JoinStyle::JoinRound))
            } else if s.eq_ignore_ascii_case("mitre") || s.eq_ignore_ascii_case("miter") {
                Ok(Some(JoinStyle::JoinMitre))
            } else if s.eq_ignore_ascii_case("bevel") {
                Ok(Some(JoinStyle::JoinBevel))
            } else {
                Err(GeosError::illegal_argument(format!(
                    "unsupported param `joinStyle` `{s}`"
                )))
            }
        }
        Some(v) => {
            let code = v.as_i64().ok_or_else(|| {
                GeosError::illegal_argument("param `joinStyle` must be an integer (1..=3) or name")
            })?;
            let code_i32 = i32::try_from(code)
                .map_err(|_| GeosError::illegal_argument("param `joinStyle` out of range"))?;
            Ok(Some(join_style_from_i32(code_i32)?))
        }
    }
}

fn bools_to_json(vals: Vec<bool>) -> JsonValue {
    JsonValue::Array(vals.into_iter().map(JsonValue::Bool).collect())
}

fn parse_xy_pair(val: &JsonValue, idx: usize) -> GeosResult<(f64, f64)> {
    match val {
        JsonValue::Array(pair) if pair.len() == 2 => {
            let x = pair[0].as_f64().ok_or_else(|| {
                GeosError::illegal_argument(format!("`xyQueries[{idx}][0]` must be a number"))
            })?;
            let y = pair[1].as_f64().ok_or_else(|| {
                GeosError::illegal_argument(format!("`xyQueries[{idx}][1]` must be a number"))
            })?;
            Ok((x, y))
        }
        JsonValue::Object(obj) => {
            let x = obj.get("x").and_then(JsonValue::as_f64).ok_or_else(|| {
                GeosError::illegal_argument(format!("`xyQueries[{idx}].x` must be a number"))
            })?;
            let y = obj.get("y").and_then(JsonValue::as_f64).ok_or_else(|| {
                GeosError::illegal_argument(format!("`xyQueries[{idx}].y` must be a number"))
            })?;
            Ok((x, y))
        }
        _ => Err(GeosError::illegal_argument(format!(
            "`xyQueries[{idx}]` must be a [x, y] coordinate pair"
        ))),
    }
}

fn check_grid_bounds(nx: usize, ny: usize) -> GeosResult<()> {
    if nx == 0 || ny == 0 {
        return Err(GeosError::illegal_argument(
            "grid dimensions `nx` and `ny` must be >= 1",
        ));
    }
    let total = nx
        .checked_mul(ny)
        .ok_or_else(|| GeosError::illegal_argument("grid cell count overflows usize"))?;
    if total > MAX_GRID_CELLS {
        return Err(GeosError::illegal_argument(format!(
            "grid cell count {total} exceeds safety limit {MAX_GRID_CELLS}"
        )));
    }
    Ok(())
}

/// Parses input linework from either `geoms` (C-API array) or `a` (single geometry/collection).
fn parse_polygonize_inputs(req: &Request) -> GeosResult<Vec<Geometry>> {
    if req.geoms.is_some() {
        req.parse_geoms()
    } else {
        Ok(vec![req.parse_geom_a()?])
    }
}

fn op_relate_matrix(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let mat = geos_rs::relate_string(&a, &b)?;
    Ok(Response::string(req.id.clone(), mat))
}

fn op_relate_boundary_node_rule(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let rule = parse_boundary_node_rule(req)?;
    let mat = geos_rs::relate_boundary_node_rule_string(&a, &b, rule)?;
    Ok(Response::string(req.id.clone(), mat))
}

fn op_relate_pattern_match(req: &Request) -> GeosResult<Response> {
    let mat = req.require_param_str("mat")?;
    let pat = req.require_param_str("pat")?;
    let matched = geos_rs::relate_pattern_match(mat, pat)?;
    Ok(Response::bool(req.id.clone(), matched))
}

fn op_prepared_suite(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let dist = req.param_f64_or("distance", 1.0)?;
    let pattern = req.param_str("pattern")?;
    let x = req.param_f64("x")?;
    let y = req.param_f64("y")?;
    let xy = match (x, y) {
        (Some(xv), Some(yv)) => Some((xv, yv)),
        (None, None) => None,
        _ => {
            return Err(GeosError::illegal_argument(
                "params `x` and `y` must both be provided together",
            ));
        }
    };

    let suite = prepared_suite(&a, &b, dist, pattern, xy)?;

    let mut obj = JsonObject::with_capacity(17);
    obj.insert("contains", JsonValue::Bool(suite.contains));
    obj.insert("containsProperly", JsonValue::Bool(suite.contains_properly));
    obj.insert("coveredBy", JsonValue::Bool(suite.covered_by));
    obj.insert("covers", JsonValue::Bool(suite.covers));
    obj.insert("crosses", JsonValue::Bool(suite.crosses));
    obj.insert("disjoint", JsonValue::Bool(suite.disjoint));
    obj.insert("intersects", JsonValue::Bool(suite.intersects));
    obj.insert("overlaps", JsonValue::Bool(suite.overlaps));
    obj.insert("touches", JsonValue::Bool(suite.touches));
    obj.insert("within", JsonValue::Bool(suite.within));
    obj.insert("relate", JsonValue::String(suite.relate));
    obj.insert("relatePattern", JsonValue::Bool(suite.relate_pattern));
    obj.insert("distance", encode_f64(suite.distance));
    obj.insert("distanceWithin", JsonValue::Bool(suite.distance_within));
    obj.insert(
        "nearestPoints",
        match suite.nearest_points {
            Some(pts) => encode_f64_array(&pts),
            None => JsonValue::Null,
        },
    );
    if let Some(v) = suite.contains_xy {
        obj.insert("containsXY", JsonValue::Bool(v));
    }
    if let Some(v) = suite.intersects_xy {
        obj.insert("intersectsXY", JsonValue::Bool(v));
    }
    Ok(Response::json(req.id.clone(), JsonValue::Object(obj)))
}

fn op_prepared_batch(req: &Request) -> GeosResult<Response> {
    let base = req.parse_geom_a()?;

    let queries = if let Some(raw_queries) = req.param_array("queries")? {
        let mut parsed = Vec::with_capacity(raw_queries.len());
        for (idx, item) in raw_queries.iter().enumerate() {
            let text = item.as_str().ok_or_else(|| {
                GeosError::illegal_argument(format!("`queries[{idx}]` must be a geometry string"))
            })?;
            parsed.push(req.parse_geometry_str(text, InputFormat::Auto)?);
        }
        parsed
    } else if req.geoms.is_some() {
        req.parse_geoms()?
    } else {
        Vec::new()
    };

    let (has_xy, xy_queries) = match req.param_array("xyQueries")? {
        Some(raw_xy) => {
            let mut pairs = Vec::with_capacity(raw_xy.len());
            for (idx, item) in raw_xy.iter().enumerate() {
                pairs.push(parse_xy_pair(item, idx)?);
            }
            (true, pairs)
        }
        None => (false, Vec::new()),
    };

    let batch = prepared_batch(&base, &queries, &xy_queries)?;

    let mut obj = JsonObject::with_capacity(6);
    obj.insert("intersects", bools_to_json(batch.intersects));
    obj.insert("contains", bools_to_json(batch.contains));
    obj.insert("covers", bools_to_json(batch.covers));
    obj.insert("disjoint", bools_to_json(batch.disjoint));
    if has_xy {
        obj.insert("containsXY", bools_to_json(batch.contains_xy));
        obj.insert("intersectsXY", bools_to_json(batch.intersects_xy));
    }
    Ok(Response::json(req.id.clone(), JsonValue::Object(obj)))
}

fn op_intersection_prec(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let grid_size = req.require_param_f64("gridSize")?;
    let out = geos_rs::intersection_prec(&a, &b, grid_size)?;
    Ok(geometry_response(req, &out))
}

fn op_union_prec(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let grid_size = req.require_param_f64("gridSize")?;
    let out = geos_rs::union_prec(&a, &b, grid_size)?;
    Ok(geometry_response(req, &out))
}

fn op_unary_union_prec(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let grid_size = req.require_param_f64("gridSize")?;
    let out = geos_rs::unary_union_prec(&a, grid_size)?;
    Ok(geometry_response(req, &out))
}

fn op_difference_prec(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let grid_size = req.require_param_f64("gridSize")?;
    let out = geos_rs::difference_prec(&a, &b, grid_size)?;
    Ok(geometry_response(req, &out))
}

fn op_symdifference_prec(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let grid_size = req.require_param_f64("gridSize")?;
    let out = geos_rs::sym_difference_prec(&a, &b, grid_size)?;
    Ok(geometry_response(req, &out))
}

fn op_union_cascaded(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let out = geos_rs::union_cascaded(&a)?;
    Ok(geometry_response(req, &out))
}

fn op_disjoint_subset_union(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let out = geos_rs::disjoint_subset_union(&a)?;
    Ok(geometry_response(req, &out))
}

fn parse_precision_flags(req: &Request) -> GeosResult<u32> {
    match req.param("flags") {
        None | Some(JsonValue::Null) => Ok(GEOS_PREC_VALID_OUTPUT),
        Some(JsonValue::String(s)) => {
            let mut flags = 0u32;
            for part in s.split(['|', ',']) {
                let tok = part.trim();
                if tok.is_empty() {
                    continue;
                }
                if tok.eq_ignore_ascii_case("valid_output")
                    || tok.eq_ignore_ascii_case("validoutput")
                    || tok.eq_ignore_ascii_case("valid")
                    || tok.eq_ignore_ascii_case("default")
                {
                    flags |= GEOS_PREC_VALID_OUTPUT;
                } else if tok.eq_ignore_ascii_case("no_topo")
                    || tok.eq_ignore_ascii_case("notopo")
                    || tok.eq_ignore_ascii_case("pointwise")
                {
                    flags |= GEOS_PREC_NO_TOPO;
                } else if tok.eq_ignore_ascii_case("keep_collapsed")
                    || tok.eq_ignore_ascii_case("keepcollapsed")
                {
                    flags |= GEOS_PREC_KEEP_COLLAPSED;
                } else {
                    return Err(GeosError::illegal_argument(format!(
                        "unsupported param `flags` `{s}` (expected integer or valid_output/no_topo/keep_collapsed)"
                    )));
                }
            }
            Ok(flags)
        }
        Some(v) => {
            let u = v.as_u64().ok_or_else(|| {
                GeosError::illegal_argument(
                    "param `flags` must be a non-negative integer or flag name",
                )
            })?;
            u32::try_from(u)
                .map_err(|_| GeosError::illegal_argument("param `flags` out of u32 range"))
        }
    }
}

fn op_set_precision(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let grid_size = req.require_param_f64("gridSize")?;
    let flags = parse_precision_flags(req)?;
    let out = geos_rs::set_precision(&a, grid_size, flags)?;
    Ok(geometry_response(req, &out))
}

fn op_snap(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let tolerance = req.require_param_f64("tolerance")?;
    let out = geos_rs::snap(&a, &b, tolerance)?;
    Ok(geometry_response(req, &out))
}

fn op_node(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let out = geos_rs::node(&a)?;
    Ok(geometry_response(req, &out))
}

fn op_clip_by_rect(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let xmin = req.require_param_f64("xmin")?;
    let ymin = req.require_param_f64("ymin")?;
    let xmax = req.require_param_f64("xmax")?;
    let ymax = req.require_param_f64("ymax")?;
    let out = geos_rs::clip_by_rect(&a, xmin, ymin, xmax, ymax)?;
    Ok(geometry_response(req, &out))
}

fn op_subdivide_by_grid(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let xmin = req.require_param_f64("xmin")?;
    let ymin = req.require_param_f64("ymin")?;
    let xmax = req.require_param_f64("xmax")?;
    let ymax = req.require_param_f64("ymax")?;
    let nx = req.require_param_u32("nx")? as usize;
    let ny = req.require_param_u32("ny")? as usize;
    check_grid_bounds(nx, ny)?;
    let include_exterior = req.param_bool_or("includeExterior", false)?;
    let out = geos_rs::subdivide_by_grid(&a, xmin, ymin, xmax, ymax, nx, ny, include_exterior)?;
    Ok(geometry_response(req, &out))
}

fn op_grid_intersection_fractions(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let xmin = req.require_param_f64("xmin")?;
    let ymin = req.require_param_f64("ymin")?;
    let xmax = req.require_param_f64("xmax")?;
    let ymax = req.require_param_f64("ymax")?;
    let nx = req.require_param_u32("nx")? as usize;
    let ny = req.require_param_u32("ny")? as usize;
    check_grid_bounds(nx, ny)?;
    let fracs = geos_rs::grid_intersection_fractions_vec(&a, xmin, ymin, xmax, ymax, nx, ny)?;
    let vals: Vec<f64> = fracs.into_iter().map(f64::from).collect();
    Ok(Response::number_array(req.id.clone(), &vals))
}

fn op_shared_paths(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let out = geos_rs::shared_paths(&a, &b)?;
    Ok(geometry_response(req, &out))
}

fn op_line_merge_directed(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let out = geos_rs::line_merge_directed(&a)?;
    Ok(geometry_response(req, &out))
}

fn op_polygonize_capi(req: &Request) -> GeosResult<Response> {
    let geoms = parse_polygonize_inputs(req)?;
    let refs: Vec<&Geometry> = geoms.iter().collect();
    let out = geos_rs::polygonize(&refs)?;
    Ok(geometry_response(req, &out))
}

fn op_polygonizer_get_cut_edges(req: &Request) -> GeosResult<Response> {
    let geoms = parse_polygonize_inputs(req)?;
    let refs: Vec<&Geometry> = geoms.iter().collect();
    let out = geos_rs::polygonizer_get_cut_edges(&refs)?;
    Ok(geometry_response(req, &out))
}

fn op_polygonize_valid(req: &Request) -> GeosResult<Response> {
    let geoms = parse_polygonize_inputs(req)?;
    let refs: Vec<&Geometry> = geoms.iter().collect();
    let out = geos_rs::polygonize_valid(&refs)?;
    Ok(geometry_response(req, &out))
}

fn op_polygonize_full(req: &Request) -> GeosResult<Response> {
    let input = if req.a.is_some() {
        req.parse_geom_a()?
    } else {
        let geoms = req.parse_geoms()?;
        req.geometry_factory()
            .create_geometry_collection(geoms)
            .into()
    };
    let full = geos_rs::polygonize_full(&input)?;

    let mut obj = JsonObject::with_capacity(4);
    obj.insert(
        "polygons",
        JsonValue::String(format_wkt_normalized(&full.polygons)),
    );
    obj.insert("cuts", JsonValue::String(format_wkt_normalized(&full.cuts)));
    obj.insert(
        "dangles",
        JsonValue::String(format_wkt_normalized(&full.dangles)),
    );
    obj.insert(
        "invalidRings",
        JsonValue::String(format_wkt_normalized(&full.invalid_rings)),
    );
    Ok(Response::json(req.id.clone(), JsonValue::Object(obj)))
}

fn op_buffer_params(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let distance = req.require_param_f64("distance")?;
    let mut params = BufferParameters::new();
    if let Some(cap) = parse_optional_cap_style(req)? {
        params.set_end_cap_style(cap);
    }
    if let Some(join) = parse_optional_join_style(req)? {
        params.set_join_style(join);
    }
    if let Some(limit) = req.param_f64("mitreLimit")? {
        params.set_mitre_limit(limit);
    }
    if let Some(quads) = req.param_i32("quadrantSegments")? {
        params.set_quadrant_segments(quads);
    }
    if let Some(ss) = req.param_bool("singleSided")? {
        params.set_single_sided(ss);
    }
    let out = geos_rs::buffer_with_params(&a, &params, distance)?;
    Ok(geometry_response(req, &out))
}

fn op_offset_curve(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let width = req.require_param_f64("width")?;
    let quad_segs = req.param_i32_or("quadrantSegments", 8)?;
    let join_style = parse_optional_join_style(req)?.unwrap_or(JoinStyle::JoinRound);
    let mitre_limit = req.param_f64_or("mitreLimit", 5.0)?;
    let out = geos_rs::offset_curve(&a, width, quad_segs, join_style, mitre_limit)?;
    Ok(geometry_response(req, &out))
}

#[cfg(test)]
mod tests {
    use geos_rs::io::json::JsonValue;

    use crate::capi_ops::try_dispatch;
    use crate::protocol::parse_request_line;

    fn exec(line: &str) -> JsonValue {
        let req = parse_request_line(line).unwrap();
        try_dispatch(&req).unwrap().to_json_value()
    }

    #[test]
    fn relate_and_prepared_suite_and_batch() {
        let rm = exec(
            r#"{"id":"rm1","op":"relate_matrix","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","b":"POINT (5 5)"}"#,
        );
        assert_eq!(rm.get("kind").and_then(JsonValue::as_str), Some("string"));
        assert_eq!(
            rm.get("value").and_then(JsonValue::as_str),
            Some("0F2FF1FF2")
        );

        // Boundary node rule: EndPoint (2) vs Mod2 (1) on degree-2 junction
        let r_mod2 = exec(
            r#"{"id":"rb1","op":"relate_boundary_node_rule","a":"MULTILINESTRING ((0 0, 5 0), (5 0, 10 0))","b":"POINT (5 0)","params":{"rule":1}}"#,
        );
        let r_end = exec(
            r#"{"id":"rb2","op":"relate_boundary_node_rule","a":"MULTILINESTRING ((0 0, 5 0), (5 0, 10 0))","b":"POINT (5 0)","params":{"rule":2}}"#,
        );
        assert_eq!(
            r_mod2.get("value").and_then(JsonValue::as_str),
            Some("0F1FF0FF2")
        );
        assert_eq!(
            r_end.get("value").and_then(JsonValue::as_str),
            Some("FF10F0FF2")
        );

        let rpm = exec(
            r#"{"id":"rp1","op":"relate_pattern_match","params":{"mat":"0F1FF0FF2","pat":"T********"}}"#,
        );
        assert_eq!(rpm.get("value").and_then(JsonValue::as_bool), Some(true));

        // prepared_suite without x/y omits containsXY & intersectsXY
        let ps = exec(
            r#"{"id":"ps1","op":"prepared_suite","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","b":"POINT (5 5)","params":{"distance":2.0,"pattern":"0F2FF1FF2"}}"#,
        );
        let psv = ps.get("value").unwrap();
        assert_eq!(psv.get("contains").and_then(JsonValue::as_bool), Some(true));
        assert_eq!(
            psv.get("containsProperly").and_then(JsonValue::as_bool),
            Some(true)
        );
        assert_eq!(
            psv.get("relatePattern").and_then(JsonValue::as_bool),
            Some(true)
        );
        assert_eq!(psv.get("distance").and_then(JsonValue::as_f64), Some(0.0));
        assert!(psv.get("containsXY").is_none());
        assert!(psv.get("intersectsXY").is_none());

        // prepared_suite with x/y includes containsXY & intersectsXY
        let ps_xy = exec(
            r#"{"id":"ps2","op":"prepared_suite","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","b":"POINT (15 5)","params":{"distance":4.0,"x":0,"y":5}}"#,
        );
        let psv2 = ps_xy.get("value").unwrap();
        assert_eq!(
            psv2.get("distanceWithin").and_then(JsonValue::as_bool),
            Some(false)
        );
        assert_eq!(
            psv2.get("containsXY").and_then(JsonValue::as_bool),
            Some(false)
        );
        assert_eq!(
            psv2.get("intersectsXY").and_then(JsonValue::as_bool),
            Some(true)
        );

        // prepared_suite against empty geometry encodes Inf distance and null nearestPoints
        let ps_empty = exec(
            r#"{"id":"ps3","op":"prepared_suite","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","b":"POINT EMPTY"}"#,
        );
        let psv3 = ps_empty.get("value").unwrap();
        assert_eq!(
            psv3.get("distance").and_then(JsonValue::as_str),
            Some("Inf")
        );
        assert!(psv3.get("nearestPoints").unwrap().is_null());

        // prepared_batch with geometry queries and xyQueries
        let pb = exec(
            r#"{"id":"pb1","op":"prepared_batch","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","params":{"queries":["POINT (5 5)","POINT (0 5)","POINT (20 20)"],"xyQueries":[[5,5],[0,5],[20,20]]}}"#,
        );
        let pbv = pb.get("value").unwrap();
        assert_eq!(
            pbv.get("contains").unwrap().to_json_string(),
            "[true,false,false]"
        );
        assert_eq!(
            pbv.get("covers").unwrap().to_json_string(),
            "[true,true,false]"
        );
        assert_eq!(
            pbv.get("disjoint").unwrap().to_json_string(),
            "[false,false,true]"
        );
        assert_eq!(
            pbv.get("containsXY").unwrap().to_json_string(),
            "[true,false,false]"
        );
        assert_eq!(
            pbv.get("intersectsXY").unwrap().to_json_string(),
            "[true,true,false]"
        );
    }

    #[test]
    fn overlay_prec_union_snap_node_clip_grid_polygonize_and_buffers() {
        let a = "POLYGON ((0.1 0.1, 10.1 0.1, 10.1 10.1, 0.1 10.1, 0.1 0.1))";
        let b = "POLYGON ((4.9 4.9, 14.9 4.9, 14.9 14.9, 4.9 14.9, 4.9 4.9))";
        for op in [
            "intersection_prec",
            "union_prec",
            "difference_prec",
            "symdifference_prec",
        ] {
            let r = exec(&format!(
                r#"{{"id":"{op}","op":"{op}","a":"{a}","b":"{b}","params":{{"gridSize":1.0}},"checkValidOutput":true}}"#
            ));
            assert_eq!(r.get("ok").and_then(JsonValue::as_bool), Some(true));
            assert_eq!(
                r.get("outputValid").and_then(JsonValue::as_bool),
                Some(true)
            );
        }

        let mp = "MULTIPOLYGON (((0 0, 6 0, 6 6, 0 6, 0 0)), ((4 0, 10 0, 10 6, 4 6, 4 0)), ((20 0, 24 0, 24 4, 20 4, 20 0)))";
        let uu = exec(&format!(
            r#"{{"id":"uu","op":"unary_union_prec","a":"{mp}","params":{{"gridSize":1.0}}}}"#
        ));
        assert_eq!(uu.get("ok").and_then(JsonValue::as_bool), Some(true));

        let uc = exec(&format!(
            r#"{{"id":"uc","op":"union_cascaded","a":"{mp}"}}"#
        ));
        assert_eq!(uc.get("ok").and_then(JsonValue::as_bool), Some(true));

        let dsu = exec(&format!(
            r#"{{"id":"dsu","op":"disjoint_subset_union","a":"{mp}"}}"#
        ));
        assert_eq!(dsu.get("ok").and_then(JsonValue::as_bool), Some(true));

        let sp = exec(
            r#"{"id":"sp","op":"set_precision","a":"LINESTRING (1.1 2.1, 1.2 2.2)","params":{"gridSize":1.0,"flags":2}}"#,
        );
        assert_eq!(sp.get("ok").and_then(JsonValue::as_bool), Some(true));
        assert_eq!(
            sp.get("wkt").and_then(JsonValue::as_str),
            Some("LINESTRING (1 2, 1 2)")
        );

        let sp_str_valid = exec(
            r#"{"id":"sp_v","op":"set_precision","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0), (5 5, 5.1 5, 5.1 5.1, 5 5.1, 5 5))","params":{"gridSize":1,"flags":"valid_output"},"checkValidOutput":true}"#,
        );
        assert_eq!(
            sp_str_valid.get("wkt").and_then(JsonValue::as_str),
            Some("POLYGON ((0 0, 0 10, 10 10, 10 0, 0 0))")
        );
        let sp_str_notopo = exec(
            r#"{"id":"sp_nt","op":"set_precision","a":"LINESTRING (0.1 0.2, 1.4 1.6, 1.49 1.51)","params":{"gridSize":1,"flags":"no_topo"}}"#,
        );
        assert_eq!(
            sp_str_notopo.get("wkt").and_then(JsonValue::as_str),
            Some("LINESTRING (0 0, 1 2, 1 2)")
        );
        let sp_str_keep = exec(
            r#"{"id":"sp_kc","op":"set_precision","a":"LINESTRING (0.1 0.1, 0.2 0.2)","params":{"gridSize":1,"flags":"keep_collapsed"}}"#,
        );
        assert_eq!(
            sp_str_keep.get("wkt").and_then(JsonValue::as_str),
            Some("LINESTRING (0 0, 0 0)")
        );

        let snapped = exec(
            r#"{"id":"sn","op":"snap","a":"LINESTRING (0 0, 10 0)","b":"POINT (5 0.2)","params":{"tolerance":0.5}}"#,
        );
        assert_eq!(
            snapped.get("wkt").and_then(JsonValue::as_str),
            Some("LINESTRING (0 0, 5 0.2, 10 0)")
        );

        let noded =
            exec(r#"{"id":"nd","op":"node","a":"MULTILINESTRING ((0 0, 10 10), (0 10, 10 0))"}"#);
        assert_eq!(noded.get("ok").and_then(JsonValue::as_bool), Some(true));

        let clipped = exec(
            r#"{"id":"cl","op":"clip_by_rect","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","params":{"xmin":2,"ymin":2,"xmax":8,"ymax":8}}"#,
        );
        assert_eq!(
            clipped.get("wkt").and_then(JsonValue::as_str),
            Some("POLYGON ((2 2, 2 8, 8 8, 8 2, 2 2))")
        );

        let sub = exec(
            r#"{"id":"sg","op":"subdivide_by_grid","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","params":{"xmin":0,"ymin":0,"xmax":10,"ymax":10,"nx":2,"ny":2,"includeExterior":false}}"#,
        );
        assert_eq!(sub.get("ok").and_then(JsonValue::as_bool), Some(true));

        let fracs = exec(
            r#"{"id":"gf","op":"grid_intersection_fractions","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","params":{"xmin":0,"ymin":0,"xmax":20,"ymax":10,"nx":2,"ny":1}}"#,
        );
        assert_eq!(
            fracs.get("kind").and_then(JsonValue::as_str),
            Some("number_array")
        );
        let arr = fracs.get("value").and_then(JsonValue::as_array).unwrap();
        assert_eq!(arr.len(), 2);
        assert!((arr[0].as_f64().unwrap() - 1.0).abs() < 1e-5);
        assert!(arr[1].as_f64().unwrap().abs() < 1e-5);

        // OOM-bomb grid rejected cleanly
        let oom_grid = exec(
            r#"{"id":"gf_oom","op":"grid_intersection_fractions","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","params":{"xmin":0,"ymin":0,"xmax":10,"ymax":10,"nx":100000,"ny":100000}}"#,
        );
        assert_eq!(oom_grid.get("ok").and_then(JsonValue::as_bool), Some(false));

        // shared_paths (not normalized, preserves [same_dir, opp_dir])
        let shp = exec(
            r#"{"id":"shp","op":"shared_paths","a":"LINESTRING (0 0, 10 0)","b":"MULTILINESTRING ((2 0, 5 0), (9 0, 6 0))"}"#,
        );
        assert_eq!(
            shp.get("wkt").and_then(JsonValue::as_str),
            Some("GEOMETRYCOLLECTION (MULTILINESTRING ((2 0, 5 0)), MULTILINESTRING ((6 0, 9 0)))")
        );

        let lmd = exec(
            r#"{"id":"lmd","op":"line_merge_directed","a":"MULTILINESTRING ((0 0, 1 0), (2 0, 1 0))"}"#,
        );
        assert_eq!(lmd.get("ok").and_then(JsonValue::as_bool), Some(true));

        // polygonize family
        let lines = "MULTILINESTRING ((4 2, 4 4, 0 4, 0 0, 4 0, 4 2), (4 2, 6 2), (6 2, 6 0, 10 0, 10 4), (10 4, 6 4, 6 2), (10 4, 12 6))";
        for op in [
            "polygonize_capi",
            "polygonizer_get_cut_edges",
            "polygonize_valid",
        ] {
            let r = exec(&format!(r#"{{"id":"{op}","op":"{op}","a":"{lines}"}}"#));
            assert_eq!(r.get("ok").and_then(JsonValue::as_bool), Some(true));
        }
        let pf = exec(&format!(
            r#"{{"id":"pf","op":"polygonize_full","a":"{lines}"}}"#
        ));
        let pfv = pf.get("value").unwrap();
        assert!(pfv.get("polygons").and_then(JsonValue::as_str).is_some());
        assert!(pfv.get("cuts").and_then(JsonValue::as_str).is_some());
        assert!(pfv.get("dangles").and_then(JsonValue::as_str).is_some());
        assert!(pfv
            .get("invalidRings")
            .and_then(JsonValue::as_str)
            .is_some());

        // buffer_params & offset_curve
        let bp = exec(
            r#"{"id":"bp","op":"buffer_params","a":"LINESTRING (0 0, 10 0)","params":{"distance":2,"capStyle":2,"joinStyle":2,"mitreLimit":5,"quadrantSegments":4,"singleSided":true},"checkValidOutput":true}"#,
        );
        assert_eq!(bp.get("ok").and_then(JsonValue::as_bool), Some(true));
        assert_eq!(
            bp.get("outputValid").and_then(JsonValue::as_bool),
            Some(true)
        );

        let oc = exec(
            r#"{"id":"oc","op":"offset_curve","a":"LINESTRING (0 0, 10 0)","params":{"width":2,"quadrantSegments":8,"joinStyle":1,"mitreLimit":5}}"#,
        );
        assert_eq!(oc.get("ok").and_then(JsonValue::as_bool), Some(true));
    }
}
