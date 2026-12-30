//! C-API distance, linear referencing, validation/simplicity, repair, hulls, enclosing
//! geometry, space-filling curves, MST, triangulation, polygonal coverage, spatial
//! clustering, and `STRtree` scenario operations (43 ops):
//!
//! `distance_indexed`, `nearest_points`, `hausdorff_distance`, `frechet_distance`,
//! `hausdorff_distance_densify`, `frechet_distance_densify`,
//! `hausdorff_distance_with_points`, `hausdorff_distance_densify_with_points`,
//! `project`, `project_normalized`, `interpolate`, `interpolate_normalized`,
//! `line_substring`, `is_valid_reason`, `is_valid_detail`, `is_simple_detail`,
//! `make_valid_params`, `concave_hull`, `concave_hull_by_length`,
//! `concave_hull_of_polygons`, `polygon_hull_simplify`, `minimum_rotated_rectangle`,
//! `minimum_bounding_circle`, `minimum_width`, `maximum_inscribed_circle`,
//! `largest_empty_circle`, `hilbert_code`, `morton_code`, `minimum_spanning_tree`,
//! `delaunay_triangulation`, `constrained_delaunay_triangulation`, `voronoi_diagram`,
//! `coverage_is_valid`, `coverage_union`, `coverage_simplify_vw`, `coverage_edges`,
//! `coverage_clean`, `cluster_dbscan`, `cluster_geometry_intersects`,
//! `cluster_geometry_distance`, `cluster_envelope_intersects`,
//! `cluster_envelope_distance`, `strtree_scenario`.

use geos_rs::core::{GeosError, GeosResult};
use geos_rs::geom::Geometry;
use geos_rs::io::json::{JsonObject, JsonValue};
use geos_rs::{
    self, make_valid_method_from_i32, ClusterInfo, CoverageCleanParams, CoverageEdgeType,
    HausdorffDistanceResult, MakeValidMethod, MakeValidParams, OverlapMergeStrategy,
    PolygonHullParameterMode,
};

use crate::format::{
    encode_f64, encode_f64_array, format_wkt_normalized, format_wkt_raw, geometry_response,
};
use crate::helpers::minimum_spanning_tree_summary;
use crate::helpers::strtree_scenario;
use crate::protocol::{InputFormat, Request, Response};

/// Dispatches a measurement, construction, coverage, clustering, or STRtree C-API operation.
pub fn try_execute(req: &Request) -> Option<GeosResult<Response>> {
    let res = match req.op.as_str() {
        "distance_indexed" => op_distance_indexed(req),
        "nearest_points" => op_nearest_points(req),
        "hausdorff_distance" => op_hausdorff_distance(req),
        "frechet_distance" => op_frechet_distance(req),
        "hausdorff_distance_densify" => op_hausdorff_distance_densify(req),
        "frechet_distance_densify" => op_frechet_distance_densify(req),
        "hausdorff_distance_with_points" => op_hausdorff_distance_with_points(req),
        "hausdorff_distance_densify_with_points" => op_hausdorff_distance_densify_with_points(req),
        "project" => op_project(req),
        "project_normalized" => op_project_normalized(req),
        "interpolate" => op_interpolate(req),
        "interpolate_normalized" => op_interpolate_normalized(req),
        "line_substring" => op_line_substring(req),
        "is_valid_reason" => op_is_valid_reason(req),
        "is_valid_detail" => op_is_valid_detail(req),
        "is_simple_detail" => op_is_simple_detail(req),
        "make_valid_params" => op_make_valid_params(req),
        "concave_hull" => op_concave_hull(req),
        "concave_hull_by_length" => op_concave_hull_by_length(req),
        "concave_hull_of_polygons" => op_concave_hull_of_polygons(req),
        "polygon_hull_simplify" => op_polygon_hull_simplify(req),
        "minimum_rotated_rectangle" => op_minimum_rotated_rectangle(req),
        "minimum_bounding_circle" => op_minimum_bounding_circle(req),
        "minimum_width" => op_minimum_width(req),
        "maximum_inscribed_circle" => op_maximum_inscribed_circle(req),
        "largest_empty_circle" => op_largest_empty_circle(req),
        "hilbert_code" => op_hilbert_code(req),
        "morton_code" => op_morton_code(req),
        "minimum_spanning_tree" => op_minimum_spanning_tree(req),
        "delaunay_triangulation" => op_delaunay_triangulation(req),
        "constrained_delaunay_triangulation" => op_constrained_delaunay_triangulation(req),
        "voronoi_diagram" => op_voronoi_diagram(req),
        "coverage_is_valid" => op_coverage_is_valid(req),
        "coverage_union" => op_coverage_union(req),
        "coverage_simplify_vw" => op_coverage_simplify_vw(req),
        "coverage_edges" => op_coverage_edges(req),
        "coverage_clean" => op_coverage_clean(req),
        "cluster_dbscan" => op_cluster_dbscan(req),
        "cluster_geometry_intersects" => op_cluster_geometry_intersects(req),
        "cluster_geometry_distance" => op_cluster_geometry_distance(req),
        "cluster_envelope_intersects" => op_cluster_envelope_intersects(req),
        "cluster_envelope_distance" => op_cluster_envelope_distance(req),
        "strtree_scenario" => op_strtree_scenario(req),
        _ => return None,
    };
    Some(res)
}

fn format_hausdorff_with_points(req: &Request, res: HausdorffDistanceResult) -> Response {
    let mut obj = JsonObject::with_capacity(3);
    obj.insert("distance", encode_f64(res.distance));
    obj.insert("p1", encode_f64_array(&[res.p1.x, res.p1.y]));
    obj.insert("p2", encode_f64_array(&[res.p2.x, res.p2.y]));
    Response::json(req.id.clone(), JsonValue::Object(obj))
}

fn format_cluster_info(req: &Request, info: &ClusterInfo) -> Response {
    let assignments = JsonValue::Array(
        info.clusters_for_inputs()
            .into_iter()
            .map(|opt| match opt {
                Some(cid) => JsonValue::from(cid as u64),
                None => JsonValue::from(-1_i64),
            })
            .collect(),
    );
    let clusters = JsonValue::Array(
        info.cluster_groups()
            .into_iter()
            .map(|group| {
                JsonValue::Array(
                    group
                        .into_iter()
                        .map(|i| JsonValue::from(i as u64))
                        .collect(),
                )
            })
            .collect(),
    );

    let mut obj = JsonObject::with_capacity(3);
    obj.insert("numClusters", JsonValue::from(info.num_clusters() as u64));
    obj.insert("assignments", assignments);
    obj.insert("clusters", clusters);
    Response::json(req.id.clone(), JsonValue::Object(obj))
}

fn parse_make_valid_method(req: &Request) -> GeosResult<MakeValidMethod> {
    match req.param("method") {
        None | Some(JsonValue::Null) => Ok(MakeValidMethod::Linework),
        Some(JsonValue::String(s)) => {
            if s.eq_ignore_ascii_case("linework") {
                Ok(MakeValidMethod::Linework)
            } else if s.eq_ignore_ascii_case("structure") {
                Ok(MakeValidMethod::Structure)
            } else {
                Err(GeosError::illegal_argument(format!(
                    "unsupported param `method` `{s}` (expected 0/linework or 1/structure)"
                )))
            }
        }
        Some(v) => {
            let code = v.as_i64().ok_or_else(|| {
                GeosError::illegal_argument("param `method` must be an integer (0 or 1) or name")
            })?;
            let code_i32 = i32::try_from(code)
                .map_err(|_| GeosError::illegal_argument("param `method` out of range"))?;
            make_valid_method_from_i32(code_i32)
        }
    }
}

fn parse_optional_polygon_hull_mode(req: &Request) -> GeosResult<Option<PolygonHullParameterMode>> {
    match req.param("mode") {
        None | Some(JsonValue::Null) => Ok(None),
        Some(JsonValue::String(s)) => {
            if s.eq_ignore_ascii_case("vertex")
                || s.eq_ignore_ascii_case("vertex_ratio")
                || s.eq_ignore_ascii_case("vertexratio")
            {
                Ok(Some(PolygonHullParameterMode::VertexRatio))
            } else if s.eq_ignore_ascii_case("area")
                || s.eq_ignore_ascii_case("area_ratio")
                || s.eq_ignore_ascii_case("arearatio")
            {
                Ok(Some(PolygonHullParameterMode::AreaRatio))
            } else {
                Err(GeosError::illegal_argument(format!(
                    "unsupported polygon hull `mode` `{s}`"
                )))
            }
        }
        Some(v) => {
            let code = v.as_i64().ok_or_else(|| {
                GeosError::illegal_argument("param `mode` must be an integer (1 or 2) or name")
            })?;
            let code_i32 = i32::try_from(code)
                .map_err(|_| GeosError::illegal_argument("param `mode` out of range"))?;
            Ok(Some(PolygonHullParameterMode::from_i32(code_i32)?))
        }
    }
}

fn parse_preserve_boundary(req: &Request) -> GeosResult<bool> {
    match req.param("preserveBoundary") {
        None | Some(JsonValue::Null) => Ok(false),
        Some(JsonValue::Bool(b)) => Ok(*b),
        Some(v) => match v.as_i64() {
            Some(0) => Ok(false),
            Some(1) => Ok(true),
            _ => Err(GeosError::illegal_argument(
                "param `preserveBoundary` must be a boolean or 0/1",
            )),
        },
    }
}

fn parse_coverage_edge_type(req: &Request) -> GeosResult<CoverageEdgeType> {
    match req.param("edgeType") {
        None | Some(JsonValue::Null) => Ok(CoverageEdgeType::All),
        Some(JsonValue::String(s)) => {
            if s.eq_ignore_ascii_case("all") {
                Ok(CoverageEdgeType::All)
            } else if s.eq_ignore_ascii_case("exterior") {
                Ok(CoverageEdgeType::Exterior)
            } else if s.eq_ignore_ascii_case("interior") {
                Ok(CoverageEdgeType::Interior)
            } else {
                Err(GeosError::illegal_argument(format!(
                    "unsupported param `edgeType` `{s}` (expected 0/all, 1/exterior, or 2/interior)"
                )))
            }
        }
        Some(v) => {
            let code = v.as_i64().ok_or_else(|| {
                GeosError::illegal_argument("param `edgeType` must be an integer (0, 1, or 2)")
            })?;
            let code_i32 = i32::try_from(code)
                .map_err(|_| GeosError::illegal_argument("param `edgeType` out of range"))?;
            CoverageEdgeType::from_i32(code_i32)
        }
    }
}

fn parse_optional_overlap_merge_strategy(
    req: &Request,
) -> GeosResult<Option<OverlapMergeStrategy>> {
    match req.param("overlapMergeStrategy") {
        None | Some(JsonValue::Null) => Ok(None),
        Some(JsonValue::String(s)) => {
            if s.eq_ignore_ascii_case("longest_border")
                || s.eq_ignore_ascii_case("longestborder")
                || s.eq_ignore_ascii_case("merge_longest_border")
            {
                Ok(Some(OverlapMergeStrategy::MergeLongestBorder))
            } else if s.eq_ignore_ascii_case("max_area")
                || s.eq_ignore_ascii_case("maxarea")
                || s.eq_ignore_ascii_case("merge_max_area")
            {
                Ok(Some(OverlapMergeStrategy::MergeMaxArea))
            } else if s.eq_ignore_ascii_case("min_area")
                || s.eq_ignore_ascii_case("minarea")
                || s.eq_ignore_ascii_case("merge_min_area")
            {
                Ok(Some(OverlapMergeStrategy::MergeMinArea))
            } else if s.eq_ignore_ascii_case("min_index")
                || s.eq_ignore_ascii_case("minindex")
                || s.eq_ignore_ascii_case("merge_min_index")
            {
                Ok(Some(OverlapMergeStrategy::MergeMinIndex))
            } else {
                Err(GeosError::illegal_argument(format!(
                    "unsupported param `overlapMergeStrategy` `{s}`"
                )))
            }
        }
        Some(v) => {
            let code = v.as_i64().ok_or_else(|| {
                GeosError::illegal_argument(
                    "param `overlapMergeStrategy` must be an integer (0..=3) or strategy name",
                )
            })?;
            let code_i32 = i32::try_from(code).map_err(|_| {
                GeosError::illegal_argument("param `overlapMergeStrategy` out of range")
            })?;
            Ok(Some(OverlapMergeStrategy::from_i32(code_i32)?))
        }
    }
}

fn parse_geom_string_array_param(req: &Request, key: &str) -> GeosResult<Vec<Geometry>> {
    match req.param_array(key)? {
        None => Ok(Vec::new()),
        Some(items) => {
            let mut out = Vec::with_capacity(items.len());
            for (idx, item) in items.iter().enumerate() {
                let text = item.as_str().ok_or_else(|| {
                    GeosError::illegal_argument(format!("`{key}[{idx}]` must be a geometry string"))
                })?;
                out.push(req.parse_geometry_str(text, InputFormat::Auto)?);
            }
            Ok(out)
        }
    }
}

fn parse_usize_array_param(req: &Request, key: &str) -> GeosResult<Vec<usize>> {
    match req.param_array(key)? {
        None => Ok(Vec::new()),
        Some(items) => {
            let mut out = Vec::with_capacity(items.len());
            for (idx, item) in items.iter().enumerate() {
                let u = item.as_u64().ok_or_else(|| {
                    GeosError::illegal_argument(format!(
                        "`{key}[{idx}]` must be a non-negative integer"
                    ))
                })?;
                let val = usize::try_from(u).map_err(|_| {
                    GeosError::illegal_argument(format!("`{key}[{idx}]` out of usize range"))
                })?;
                out.push(val);
            }
            Ok(out)
        }
    }
}

fn op_distance_indexed(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let d = geos_rs::distance_indexed(&a, &b)?;
    Ok(Response::number(req.id.clone(), d))
}

fn op_nearest_points(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let coords = geos_rs::nearest_points(&a, &b)?.and_then(|seq| {
        (seq.len() >= 2).then(|| {
            let p0 = seq.get_xy(0);
            let p1 = seq.get_xy(1);
            [p0.x, p0.y, p1.x, p1.y]
        })
    });
    Ok(Response::nullable_number_array(
        req.id.clone(),
        coords.as_ref().map(|c| c.as_slice()),
    ))
}

fn op_hausdorff_distance(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let d = geos_rs::hausdorff_distance(&a, &b)?;
    Ok(Response::number(req.id.clone(), d))
}

fn op_frechet_distance(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let d = geos_rs::frechet_distance(&a, &b)?;
    Ok(Response::number(req.id.clone(), d))
}

fn op_hausdorff_distance_densify(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let frac = req.require_param_f64("densifyFrac")?;
    let d = geos_rs::hausdorff_distance_densify(&a, &b, frac)?;
    Ok(Response::number(req.id.clone(), d))
}

fn op_frechet_distance_densify(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let frac = req.require_param_f64("densifyFrac")?;
    let d = geos_rs::frechet_distance_densify(&a, &b, frac)?;
    Ok(Response::number(req.id.clone(), d))
}

fn op_hausdorff_distance_with_points(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let res = geos_rs::hausdorff_distance_with_points(&a, &b)?;
    Ok(format_hausdorff_with_points(req, res))
}

fn op_hausdorff_distance_densify_with_points(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let res = match req.param_f64("densifyFrac")? {
        Some(frac) => geos_rs::hausdorff_distance_densify_with_points(&a, &b, frac)?,
        None => geos_rs::hausdorff_distance_with_points(&a, &b)?,
    };
    Ok(format_hausdorff_with_points(req, res))
}

fn op_project(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let d = geos_rs::project(&a, &b)?;
    Ok(Response::number(req.id.clone(), d))
}

fn op_project_normalized(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let d = geos_rs::project_normalized(&a, &b)?;
    Ok(Response::number(req.id.clone(), d))
}

fn op_interpolate(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let distance = req.require_param_f64("distance")?;
    let out = geos_rs::interpolate(&a, distance)?;
    Ok(geometry_response(req, &out))
}

fn op_interpolate_normalized(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let fraction = req.require_param_f64("fraction")?;
    let out = geos_rs::interpolate_normalized(&a, fraction)?;
    Ok(geometry_response(req, &out))
}

fn op_line_substring(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let start_fraction = req.require_param_f64("startFraction")?;
    let end_fraction = req.require_param_f64("endFraction")?;
    let out = geos_rs::line_substring(&a, start_fraction, end_fraction)?;
    Ok(geometry_response(req, &out))
}

fn op_is_valid_reason(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let reason = geos_rs::is_valid_reason(&a)?;
    Ok(Response::string(req.id.clone(), reason))
}

fn op_is_valid_detail(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let allow = req.param_bool_or("allowSelfTouchingRingFormingHole", false)?;
    let detail = geos_rs::is_valid_detail(&a, allow)?;

    let mut obj = JsonObject::with_capacity(3);
    obj.insert("valid", JsonValue::Bool(detail.valid));
    obj.insert(
        "reason",
        match detail.reason {
            Some(r) => JsonValue::String(r),
            None => JsonValue::Null,
        },
    );
    obj.insert(
        "location",
        match detail.location {
            Some(loc) => JsonValue::String(format_wkt_normalized(&loc)),
            None => JsonValue::Null,
        },
    );
    Ok(Response::json(req.id.clone(), JsonValue::Object(obj)))
}

fn op_is_simple_detail(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let find_all = req.param_bool_or("findAllLocations", true)?;
    let detail = geos_rs::is_simple_detail(&a, find_all)?;

    let mut obj = JsonObject::with_capacity(2);
    obj.insert("simple", JsonValue::Bool(detail.simple));
    obj.insert(
        "location",
        match detail.location {
            Some(loc) => JsonValue::String(format_wkt_normalized(&loc)),
            None => JsonValue::Null,
        },
    );
    Ok(Response::json(req.id.clone(), JsonValue::Object(obj)))
}

fn op_make_valid_params(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let method = parse_make_valid_method(req)?;
    let keep_collapsed = req.param_bool_or("keepCollapsed", false)?;
    let params = MakeValidParams::new()
        .with_method(method)
        .with_keep_collapsed(keep_collapsed);
    let out = geos_rs::make_valid_with_params(&a, params)?;
    Ok(geometry_response(req, &out))
}

fn op_concave_hull(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let ratio = req.require_param_f64("ratio")?;
    let allow_holes = req.param_bool_or("allowHoles", false)?;
    let out = geos_rs::concave_hull(&a, ratio, allow_holes)?;
    Ok(geometry_response(req, &out))
}

fn op_concave_hull_by_length(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let length = req.require_param_f64("length")?;
    let allow_holes = req.param_bool_or("allowHoles", false)?;
    let out = geos_rs::concave_hull_by_length(&a, length, allow_holes)?;
    Ok(geometry_response(req, &out))
}

fn op_concave_hull_of_polygons(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let length_ratio = req.require_param_f64("lengthRatio")?;
    let is_tight = req.param_bool_or("isTight", false)?;
    let is_holes_allowed = req.param_bool_or("isHolesAllowed", false)?;
    let out = geos_rs::concave_hull_of_polygons(&a, length_ratio, is_tight, is_holes_allowed)?;
    Ok(geometry_response(req, &out))
}

fn op_polygon_hull_simplify(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let is_outer = req.param_bool_or("isOuter", true)?;
    let mode = parse_optional_polygon_hull_mode(req)?;
    let param = req.require_param_f64("param")?;
    let out = match mode {
        Some(m) => geos_rs::polygon_hull_simplify_mode(&a, is_outer, m, param)?,
        None => geos_rs::polygon_hull_simplify(&a, is_outer, param)?,
    };
    Ok(geometry_response(req, &out))
}

fn op_minimum_rotated_rectangle(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let out = geos_rs::minimum_rotated_rectangle(&a)?;
    Ok(geometry_response(req, &out))
}

fn op_minimum_bounding_circle(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let mbc = geos_rs::minimum_bounding_circle(&a)?;

    let mut obj = JsonObject::with_capacity(3);
    obj.insert("radius", encode_f64(mbc.radius));
    obj.insert(
        "center",
        JsonValue::String(format_wkt_normalized(&mbc.center.into())),
    );
    obj.insert(
        "circle",
        JsonValue::String(format_wkt_normalized(&mbc.circle)),
    );
    Ok(Response::json(req.id.clone(), JsonValue::Object(obj)))
}

fn op_minimum_width(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let out = geos_rs::minimum_width(&a)?;
    Ok(geometry_response(req, &out))
}

fn op_maximum_inscribed_circle(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let tolerance = req.require_param_f64("tolerance")?;
    let out = geos_rs::maximum_inscribed_circle(&a, tolerance)?;
    Ok(geometry_response(req, &out))
}

fn op_largest_empty_circle(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b_opt()?;
    let tolerance = req.require_param_f64("tolerance")?;
    let out = geos_rs::largest_empty_circle(&a, b.as_ref(), tolerance)?;
    Ok(geometry_response(req, &out))
}

fn op_hilbert_code(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let level = req.param_u32_or("level", 16)?;
    let code = geos_rs::hilbert_code(&a, &b, level)?;
    Ok(Response::uint(req.id.clone(), u64::from(code)))
}

fn op_morton_code(req: &Request) -> GeosResult<Response> {
    let x = req.require_param_u32("x")?;
    let y = req.require_param_u32("y")?;
    let code = geos_rs::morton_encode(x as i32, y as i32);
    let decoded = geos_rs::morton_decode(code);

    let mut obj = JsonObject::with_capacity(3);
    obj.insert("code", JsonValue::from(u64::from(code)));
    obj.insert("x", JsonValue::from(u64::from(decoded.x as u32)));
    obj.insert("y", JsonValue::from(u64::from(decoded.y as u32)));
    Ok(Response::json(req.id.clone(), JsonValue::Object(obj)))
}

fn op_minimum_spanning_tree(req: &Request) -> GeosResult<Response> {
    let geoms = if req.geoms.is_some() {
        req.parse_geoms()?
    } else {
        let a = req.parse_geom_a()?;
        let mut items = Vec::with_capacity(a.num_geometries());
        for i in 0..a.num_geometries() {
            if let Some(sub) = a.geometry_n(i) {
                items.push(sub.to_owned_geometry());
            }
        }
        items
    };
    let summary = minimum_spanning_tree_summary(&geoms);

    let selected = JsonValue::Array(
        summary
            .selected
            .into_iter()
            .map(|i| JsonValue::from(i as u64))
            .collect(),
    );
    let component_groups = JsonValue::Array(
        summary
            .component_groups
            .into_iter()
            .map(|grp| {
                JsonValue::Array(grp.into_iter().map(|i| JsonValue::from(i as u64)).collect())
            })
            .collect(),
    );

    let mut obj = JsonObject::with_capacity(4);
    obj.insert(
        "selectedCount",
        JsonValue::from(summary.selected_count as u64),
    );
    obj.insert("selected", selected);
    obj.insert("componentGroups", component_groups);
    obj.insert("totalLength", encode_f64(summary.total_length));
    Ok(Response::json(req.id.clone(), JsonValue::Object(obj)))
}

fn op_delaunay_triangulation(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let tolerance = req.param_f64_or("tolerance", 0.0)?;
    let only_edges = req.param_bool_or("onlyEdges", false)?;
    let out = geos_rs::delaunay_triangulation(&a, tolerance, only_edges)?;
    Ok(geometry_response(req, &out))
}

fn op_constrained_delaunay_triangulation(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let out = geos_rs::constrained_delaunay_triangulation(&a)?;
    Ok(geometry_response(req, &out))
}

fn op_voronoi_diagram(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b_opt()?;
    let tolerance = req.param_f64_or("tolerance", 0.0)?;
    let only_edges = req.param_bool_or("onlyEdges", false)?;
    let preserve_order = req.param_bool_or("preserveOrder", false)?;
    let out = geos_rs::voronoi_diagram(&a, b.as_ref(), tolerance, only_edges, preserve_order)?;
    Ok(geometry_response(req, &out))
}

fn op_coverage_is_valid(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let gap_width = req.param_f64_or("gapWidth", 0.0)?;
    let res = geos_rs::coverage_is_valid(&a, gap_width)?;

    let mut obj = JsonObject::with_capacity(2);
    obj.insert("valid", JsonValue::Bool(res.valid));
    obj.insert(
        "invalidEdges",
        JsonValue::String(format_wkt_raw(&res.invalid_edges)),
    );
    Ok(Response::json(req.id.clone(), JsonValue::Object(obj)))
}

fn op_coverage_union(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let out = geos_rs::coverage_union(&a)?;
    Ok(geometry_response(req, &out))
}

fn op_coverage_simplify_vw(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let tolerance = req.require_param_f64("tolerance")?;
    let preserve_boundary = parse_preserve_boundary(req)?;
    let out = geos_rs::coverage_simplify_vw(&a, tolerance, preserve_boundary)?;
    Ok(geometry_response(req, &out))
}

fn op_coverage_edges(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let edge_type = parse_coverage_edge_type(req)?;
    let out = geos_rs::coverage_edges(&a, edge_type)?;
    Ok(geometry_response(req, &out))
}

fn op_coverage_clean(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let mut params = CoverageCleanParams::new();
    if let Some(snap) = req.param_f64("snappingDistance")? {
        params.set_snapping_distance(snap)?;
    }
    if let Some(gap) = req.param_f64("gapMaximumWidth")? {
        params.set_gap_maximum_width(gap)?;
    }
    if let Some(strategy) = parse_optional_overlap_merge_strategy(req)? {
        params.set_overlap_merge_strategy(strategy);
    }
    let out = geos_rs::coverage_clean_with_params(&a, &params)?;
    Ok(geometry_response(req, &out))
}

fn op_cluster_dbscan(req: &Request) -> GeosResult<Response> {
    let eps = req.require_param_f64("eps")?;
    let min_points = req.require_param_u32("minPoints")? as usize;
    let info = if req.a.is_some() {
        let a = req.parse_geom_a()?;
        geos_rs::cluster_dbscan(&a, eps, min_points)?
    } else {
        let geoms = req.parse_geoms()?;
        geos_rs::cluster_dbscan_slice(&geoms, eps, min_points)?
    };
    Ok(format_cluster_info(req, &info))
}

fn op_cluster_geometry_intersects(req: &Request) -> GeosResult<Response> {
    let info = if req.a.is_some() {
        let a = req.parse_geom_a()?;
        geos_rs::cluster_geometry_intersects(&a)?
    } else {
        let geoms = req.parse_geoms()?;
        geos_rs::cluster_geometry_intersects_slice(&geoms)?
    };
    Ok(format_cluster_info(req, &info))
}

fn op_cluster_geometry_distance(req: &Request) -> GeosResult<Response> {
    let tolerance = match req.param_f64("tolerance")? {
        Some(v) => v,
        None => req.require_param_f64("distance")?,
    };
    let info = if req.a.is_some() {
        let a = req.parse_geom_a()?;
        geos_rs::cluster_geometry_distance(&a, tolerance)?
    } else {
        let geoms = req.parse_geoms()?;
        geos_rs::cluster_geometry_distance_slice(&geoms, tolerance)?
    };
    Ok(format_cluster_info(req, &info))
}

fn op_cluster_envelope_intersects(req: &Request) -> GeosResult<Response> {
    let info = if req.a.is_some() {
        let a = req.parse_geom_a()?;
        geos_rs::cluster_envelope_intersects(&a)?
    } else {
        let geoms = req.parse_geoms()?;
        geos_rs::cluster_envelope_intersects_slice(&geoms)?
    };
    Ok(format_cluster_info(req, &info))
}

fn op_cluster_envelope_distance(req: &Request) -> GeosResult<Response> {
    let tolerance = match req.param_f64("tolerance")? {
        Some(v) => v,
        None => req.require_param_f64("distance")?,
    };
    let info = if req.a.is_some() {
        let a = req.parse_geom_a()?;
        geos_rs::cluster_envelope_distance(&a, tolerance)?
    } else {
        let geoms = req.parse_geoms()?;
        geos_rs::cluster_envelope_distance_slice(&geoms, tolerance)?
    };
    Ok(format_cluster_info(req, &info))
}

fn op_strtree_scenario(req: &Request) -> GeosResult<Response> {
    let geoms = req.parse_geoms()?;
    let node_capacity = req.param_usize("nodeCapacity")?.unwrap_or(10);
    let use_simple_nearest = req.param_bool_or("useSimpleNearest", false)?;
    let removes = parse_usize_array_param(req, "removes")?;
    let queries = parse_geom_string_array_param(req, "queries")?;
    let nearest_queries = parse_geom_string_array_param(req, "nearestQueries")?;

    let res = strtree_scenario(
        &geoms,
        node_capacity,
        use_simple_nearest,
        &removes,
        &queries,
        &nearest_queries,
    )?;

    let removed = JsonValue::Array(res.removed.into_iter().map(JsonValue::Bool).collect());
    let query_hits = JsonValue::Array(
        res.queries
            .into_iter()
            .map(|hits| {
                JsonValue::Array(
                    hits.into_iter()
                        .map(|i| JsonValue::from(i as u64))
                        .collect(),
                )
            })
            .collect(),
    );
    let nearest = JsonValue::Array(
        res.nearest
            .into_iter()
            .map(|opt| match opt {
                Some(idx) => JsonValue::from(idx as u64),
                None => JsonValue::Null,
            })
            .collect(),
    );
    let remaining = JsonValue::Array(
        res.remaining
            .into_iter()
            .map(|i| JsonValue::from(i as u64))
            .collect(),
    );

    let mut obj = JsonObject::with_capacity(4);
    obj.insert("removed", removed);
    obj.insert("queries", query_hits);
    obj.insert("nearest", nearest);
    obj.insert("remaining", remaining);
    Ok(Response::json(req.id.clone(), JsonValue::Object(obj)))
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
    fn distance_hausdorff_frechet_and_linear_referencing() {
        let di = exec(
            r#"{"id":"di1","op":"distance_indexed","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","b":"POINT (15 5)"}"#,
        );
        assert_eq!(di.get("kind").and_then(JsonValue::as_str), Some("number"));
        assert!((di.get("value").and_then(JsonValue::as_f64).unwrap() - 5.0).abs() < 1e-12);

        let np = exec(
            r#"{"id":"np1","op":"nearest_points","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","b":"POINT (15 5)"}"#,
        );
        assert_eq!(
            np.get("kind").and_then(JsonValue::as_str),
            Some("number_array")
        );
        assert_eq!(
            np.get("value").unwrap().to_json_string(),
            "[10.0,5.0,15.0,5.0]"
        );

        let np_empty =
            exec(r#"{"id":"np2","op":"nearest_points","a":"POINT (0 0)","b":"POINT EMPTY"}"#);
        assert!(np_empty.get("value").unwrap().is_null());

        let hd = exec(
            r#"{"id":"hd1","op":"hausdorff_distance","a":"LINESTRING (0 0, 10 0)","b":"LINESTRING (0 2, 10 5)"}"#,
        );
        assert!((hd.get("value").and_then(JsonValue::as_f64).unwrap() - 5.0).abs() < 1e-12);

        let hd_nan = exec(
            r#"{"id":"hd2","op":"hausdorff_distance","a":"LINESTRING (0 0, 10 0)","b":"LINESTRING EMPTY"}"#,
        );
        assert_eq!(hd_nan.get("value").and_then(JsonValue::as_str), Some("NaN"));

        let hdd = exec(
            r#"{"id":"hdd","op":"hausdorff_distance_densify","a":"LINESTRING (0 0, 10 0)","b":"LINESTRING (0 2, 10 5)","params":{"densifyFrac":0.25}}"#,
        );
        assert!((hdd.get("value").and_then(JsonValue::as_f64).unwrap() - 5.0).abs() < 1e-12);

        let hdp = exec(
            r#"{"id":"hdp","op":"hausdorff_distance_with_points","a":"LINESTRING (0 0, 10 0)","b":"LINESTRING (0 2, 10 5)"}"#,
        );
        let hdpv = hdp.get("value").unwrap();
        assert!((hdpv.get("distance").and_then(JsonValue::as_f64).unwrap() - 5.0).abs() < 1e-12);
        assert_eq!(
            hdpv.get("p1").and_then(JsonValue::as_array).unwrap().len(),
            2
        );
        assert_eq!(
            hdpv.get("p2").and_then(JsonValue::as_array).unwrap().len(),
            2
        );

        let hddp = exec(
            r#"{"id":"hddp","op":"hausdorff_distance_densify_with_points","a":"LINESTRING (0 0, 10 0)","b":"LINESTRING (0 2, 10 5)","params":{"densifyFrac":0.5}}"#,
        );
        assert_eq!(hddp.get("ok").and_then(JsonValue::as_bool), Some(true));

        let fd = exec(
            r#"{"id":"fd1","op":"frechet_distance","a":"LINESTRING (0 0, 10 0)","b":"LINESTRING (0 2, 10 5)"}"#,
        );
        assert!((fd.get("value").and_then(JsonValue::as_f64).unwrap() - 5.0).abs() < 1e-12);

        let fdd = exec(
            r#"{"id":"fdd","op":"frechet_distance_densify","a":"LINESTRING (0 0, 10 0)","b":"LINESTRING (0 2, 10 5)","params":{"densifyFrac":0.5}}"#,
        );
        assert!((fdd.get("value").and_then(JsonValue::as_f64).unwrap() - 5.0).abs() < 1e-12);

        // Linear referencing
        let pr = exec(
            r#"{"id":"pr","op":"project","a":"LINESTRING (0 0, 10 0, 10 10)","b":"POINT (5 3)"}"#,
        );
        assert!((pr.get("value").and_then(JsonValue::as_f64).unwrap() - 5.0).abs() < 1e-12);

        let prn = exec(
            r#"{"id":"prn","op":"project_normalized","a":"LINESTRING (0 0, 10 0, 10 10)","b":"POINT (5 3)"}"#,
        );
        assert!((prn.get("value").and_then(JsonValue::as_f64).unwrap() - 0.25).abs() < 1e-12);

        let ip = exec(
            r#"{"id":"ip","op":"interpolate","a":"LINESTRING (0 0, 10 0, 10 10)","params":{"distance":15}}"#,
        );
        assert_eq!(
            ip.get("wkt").and_then(JsonValue::as_str),
            Some("POINT (10 5)")
        );

        let ipn = exec(
            r#"{"id":"ipn","op":"interpolate_normalized","a":"LINESTRING (0 0, 10 0, 10 10)","params":{"fraction":0.75}}"#,
        );
        assert_eq!(
            ipn.get("wkt").and_then(JsonValue::as_str),
            Some("POINT (10 5)")
        );

        // line_substring preserves reversed direction (not normalized)
        let ls = exec(
            r#"{"id":"ls","op":"line_substring","a":"LINESTRING (0 0, 10 0)","params":{"startFraction":0.8,"endFraction":0.2}}"#,
        );
        assert_eq!(
            ls.get("wkt").and_then(JsonValue::as_str),
            Some("LINESTRING (8 0, 2 0)")
        );
    }

    #[test]
    fn valid_simple_make_valid_hulls_and_enclosing_shapes() {
        let valid_r = exec(
            r#"{"id":"vr1","op":"is_valid_reason","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))"}"#,
        );
        assert_eq!(
            valid_r.get("value").and_then(JsonValue::as_str),
            Some("Valid Geometry")
        );

        let invalid_d = exec(
            r#"{"id":"vd1","op":"is_valid_detail","a":"POLYGON ((0 0, 10 10, 10 0, 0 10, 0 0))"}"#,
        );
        let vdv = invalid_d.get("value").unwrap();
        assert_eq!(vdv.get("valid").and_then(JsonValue::as_bool), Some(false));
        assert!(vdv.get("reason").and_then(JsonValue::as_str).is_some());
        assert_eq!(
            vdv.get("location").and_then(JsonValue::as_str),
            Some("POINT (5 5)")
        );

        let simple_d = exec(
            r#"{"id":"sd1","op":"is_simple_detail","a":"LINESTRING (0 0, 10 10, 10 0, 0 10)","params":{"findAllLocations":true}}"#,
        );
        let sdv = simple_d.get("value").unwrap();
        assert_eq!(sdv.get("simple").and_then(JsonValue::as_bool), Some(false));
        assert_eq!(
            sdv.get("location").and_then(JsonValue::as_str),
            Some("POINT (5 5)")
        );

        let mv = exec(
            r#"{"id":"mv1","op":"make_valid_params","a":"POLYGON ((0 0, 10 10, 10 0, 0 10, 0 0))","params":{"method":1,"keepCollapsed":false},"checkValidOutput":true}"#,
        );
        assert_eq!(mv.get("ok").and_then(JsonValue::as_bool), Some(true));
        assert_eq!(
            mv.get("outputValid").and_then(JsonValue::as_bool),
            Some(true)
        );

        let ch = exec(
            r#"{"id":"ch1","op":"concave_hull","a":"MULTIPOINT ((0 0), (10 0), (10 10), (0 10), (5 2))","params":{"ratio":0.5,"allowHoles":false}}"#,
        );
        assert_eq!(ch.get("ok").and_then(JsonValue::as_bool), Some(true));

        let chbl = exec(
            r#"{"id":"ch2","op":"concave_hull_by_length","a":"MULTIPOINT ((0 0), (10 0), (10 10), (0 10), (5 2))","params":{"length":12.0}}"#,
        );
        assert_eq!(chbl.get("ok").and_then(JsonValue::as_bool), Some(true));

        let chop = exec(
            r#"{"id":"ch3","op":"concave_hull_of_polygons","a":"MULTIPOLYGON (((0 0, 2 0, 2 2, 0 2, 0 0)), ((4 0, 6 0, 6 2, 4 2, 4 0)))","params":{"lengthRatio":0.5,"isTight":false,"isHolesAllowed":false}}"#,
        );
        assert_eq!(chop.get("ok").and_then(JsonValue::as_bool), Some(true));

        let phs = exec(
            r#"{"id":"phs","op":"polygon_hull_simplify","a":"POLYGON ((0 0, 5 0.5, 10 0, 10 10, 5 9.5, 0 10, 0 0))","params":{"isOuter":true,"mode":1,"param":0.7}}"#,
        );
        assert_eq!(phs.get("ok").and_then(JsonValue::as_bool), Some(true));

        let mrr = exec(
            r#"{"id":"mrr","op":"minimum_rotated_rectangle","a":"POLYGON ((0 0, 4 0, 4 2, 0 2, 0 0))"}"#,
        );
        assert_eq!(mrr.get("ok").and_then(JsonValue::as_bool), Some(true));

        let mbc = exec(
            r#"{"id":"mbc","op":"minimum_bounding_circle","a":"POLYGON ((0 0, 2 0, 2 2, 0 2, 0 0))"}"#,
        );
        let mbcv = mbc.get("value").unwrap();
        assert!(
            (mbcv.get("radius").and_then(JsonValue::as_f64).unwrap() - 2.0_f64.sqrt()).abs() < 1e-9
        );
        assert_eq!(
            mbcv.get("center").and_then(JsonValue::as_str),
            Some("POINT (1 1)")
        );
        assert!(mbcv
            .get("circle")
            .and_then(JsonValue::as_str)
            .unwrap()
            .starts_with("POLYGON"));

        let mw =
            exec(r#"{"id":"mw","op":"minimum_width","a":"POLYGON ((0 0, 10 0, 10 4, 0 4, 0 0))"}"#);
        assert_eq!(mw.get("ok").and_then(JsonValue::as_bool), Some(true));

        let mic = exec(
            r#"{"id":"mic","op":"maximum_inscribed_circle","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","params":{"tolerance":0.01}}"#,
        );
        assert_eq!(mic.get("ok").and_then(JsonValue::as_bool), Some(true));

        let lec = exec(
            r#"{"id":"lec","op":"largest_empty_circle","a":"MULTIPOINT ((0 0), (10 0), (10 10), (0 10))","b":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","params":{"tolerance":0.01}}"#,
        );
        assert_eq!(lec.get("ok").and_then(JsonValue::as_bool), Some(true));
    }

    #[test]
    fn space_filling_mst_triangulate_coverage_cluster_and_strtree() {
        let hc = exec(
            r#"{"id":"hc","op":"hilbert_code","a":"POINT (0.5 0.5)","b":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","params":{"level":8}}"#,
        );
        assert_eq!(hc.get("kind").and_then(JsonValue::as_str), Some("int"));
        assert!(hc.get("value").and_then(JsonValue::as_u64).is_some());

        let mc = exec(r#"{"id":"mc","op":"morton_code","params":{"x":5,"y":9}}"#);
        let mcv = mc.get("value").unwrap();
        assert_eq!(mcv.get("x").and_then(JsonValue::as_u64), Some(5));
        assert_eq!(mcv.get("y").and_then(JsonValue::as_u64), Some(9));
        assert!(mcv.get("code").and_then(JsonValue::as_u64).unwrap() > 0);

        let mst = exec(
            r#"{"id":"mst","op":"minimum_spanning_tree","geoms":["LINESTRING (0 0, 3 4)","LINESTRING (0 0, 3 0)","LINESTRING (3 0, 3 4)","LINESTRING (10 0, 11 0)"]}"#,
        );
        let mstv = mst.get("value").unwrap();
        assert_eq!(
            mstv.get("selectedCount").and_then(JsonValue::as_u64),
            Some(3)
        );
        assert_eq!(mstv.get("selected").unwrap().to_json_string(), "[1,2,3]");
        assert_eq!(
            mstv.get("componentGroups").unwrap().to_json_string(),
            "[[3],[1,2]]"
        );
        assert!((mstv.get("totalLength").and_then(JsonValue::as_f64).unwrap() - 8.0).abs() < 1e-12);

        // Delaunay, CDT, Voronoi
        let dt = exec(
            r#"{"id":"dt","op":"delaunay_triangulation","a":"MULTIPOINT ((0 0), (10 0), (10 10), (0 10), (5 5))","params":{"onlyEdges":true}}"#,
        );
        assert_eq!(dt.get("ok").and_then(JsonValue::as_bool), Some(true));

        let cdt = exec(
            r#"{"id":"cdt","op":"constrained_delaunay_triangulation","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))"}"#,
        );
        assert_eq!(cdt.get("ok").and_then(JsonValue::as_bool), Some(true));

        let vor = exec(
            r#"{"id":"vor","op":"voronoi_diagram","a":"MULTIPOINT ((0 0), (10 0), (10 10), (0 10), (5 5))","params":{"preserveOrder":true}}"#,
        );
        assert_eq!(vor.get("ok").and_then(JsonValue::as_bool), Some(true));

        // Coverage operations
        let dirty_cov = "GEOMETRYCOLLECTION (POLYGON ((0 0, 10.5 0, 10.5 10, 0 10, 0 0)), POLYGON ((10 0, 20 0, 20 10, 10 10, 10 0)))";
        let cv = exec(&format!(
            r#"{{"id":"cv","op":"coverage_is_valid","a":"{dirty_cov}","params":{{"gapWidth":0}}}}"#
        ));
        assert_eq!(
            cv.get("value")
                .unwrap()
                .get("valid")
                .and_then(JsonValue::as_bool),
            Some(false)
        );

        let cc = exec(&format!(
            r#"{{"id":"cc","op":"coverage_clean","a":"{dirty_cov}","params":{{"snappingDistance":0,"gapMaximumWidth":0,"overlapMergeStrategy":0}}}}"#
        ));
        assert_eq!(cc.get("ok").and_then(JsonValue::as_bool), Some(true));
        let clean_wkt = cc.get("wkt").and_then(JsonValue::as_str).unwrap();

        let cu = exec(&format!(
            r#"{{"id":"cu","op":"coverage_union","a":"{clean_wkt}"}}"#
        ));
        assert_eq!(cu.get("ok").and_then(JsonValue::as_bool), Some(true));

        let cs = exec(&format!(
            r#"{{"id":"cs","op":"coverage_simplify_vw","a":"{clean_wkt}","params":{{"tolerance":0.1,"preserveBoundary":true}}}}"#
        ));
        assert_eq!(cs.get("ok").and_then(JsonValue::as_bool), Some(true));

        let ce = exec(&format!(
            r#"{{"id":"ce","op":"coverage_edges","a":"{clean_wkt}","params":{{"edgeType":2}}}}"#
        ));
        assert_eq!(ce.get("ok").and_then(JsonValue::as_bool), Some(true));

        // Clustering (all 5)
        let pts = "GEOMETRYCOLLECTION (POINT (0 0), POINT (1 0), POINT (0 1), POINT (20 0), POINT (21 0), POINT (20 1), POINT (100 100))";
        let db = exec(&format!(
            r#"{{"id":"db","op":"cluster_dbscan","a":"{pts}","params":{{"eps":1.5,"minPoints":3}}}}"#
        ));
        let dbv = db.get("value").unwrap();
        assert_eq!(dbv.get("numClusters").and_then(JsonValue::as_u64), Some(2));
        assert_eq!(
            dbv.get("assignments").unwrap().to_json_string(),
            "[0,0,0,1,1,1,-1]"
        );
        assert_eq!(
            dbv.get("clusters").unwrap().to_json_string(),
            "[[0,1,2],[3,4,5]]"
        );

        let diags = "GEOMETRYCOLLECTION (LINESTRING (0 0, 10 10), LINESTRING (0 2, 8 10))";
        let cgi = exec(&format!(
            r#"{{"id":"cgi","op":"cluster_geometry_intersects","a":"{diags}"}}"#
        ));
        assert_eq!(
            cgi.get("value")
                .unwrap()
                .get("numClusters")
                .and_then(JsonValue::as_u64),
            Some(2)
        );
        let cgd = exec(&format!(
            r#"{{"id":"cgd","op":"cluster_geometry_distance","a":"{diags}","params":{{"tolerance":1.5}}}}"#
        ));
        assert_eq!(
            cgd.get("value")
                .unwrap()
                .get("numClusters")
                .and_then(JsonValue::as_u64),
            Some(1)
        );
        let cei = exec(&format!(
            r#"{{"id":"cei","op":"cluster_envelope_intersects","a":"{diags}"}}"#
        ));
        assert_eq!(
            cei.get("value")
                .unwrap()
                .get("numClusters")
                .and_then(JsonValue::as_u64),
            Some(1)
        );
        let ced = exec(&format!(
            r#"{{"id":"ced","op":"cluster_envelope_distance","a":"{diags}","params":{{"tolerance":0.5}}}}"#
        ));
        assert_eq!(
            ced.get("value")
                .unwrap()
                .get("numClusters")
                .and_then(JsonValue::as_u64),
            Some(1)
        );

        // STRtree scenario (generic, simple nearest, empty tree, and invalid nodeCapacity)
        let st = exec(
            r#"{"id":"st","op":"strtree_scenario","geoms":["POINT (0 0)","POINT (2 0)","POINT (4 0)","POINT (6 0)"],"params":{"nodeCapacity":2,"useSimpleNearest":false,"removes":[1,99],"queries":["POLYGON ((1 -1, 5 -1, 5 1, 1 1, 1 -1))"],"nearestQueries":["POINT (2.1 0)"]}}"#,
        );
        let stv = st.get("value").unwrap();
        assert_eq!(stv.get("removed").unwrap().to_json_string(), "[true,false]");
        assert_eq!(stv.get("queries").unwrap().to_json_string(), "[[2]]");
        assert_eq!(stv.get("nearest").unwrap().to_json_string(), "[2]");
        assert_eq!(stv.get("remaining").unwrap().to_json_string(), "[0,2,3]");

        let st_simple = exec(
            r#"{"id":"st2","op":"strtree_scenario","geoms":["POINT (0 0)","POINT (2 0)","POINT (4 0)","POINT (6 0)"],"params":{"nodeCapacity":2,"useSimpleNearest":true,"removes":[1,99],"queries":["POLYGON ((1 -1, 5 -1, 5 1, 1 1, 1 -1))"],"nearestQueries":["POINT (2.1 0)"]}}"#,
        );
        assert_eq!(st_simple.get("value"), st.get("value"));

        let st_empty = exec(
            r#"{"id":"st3","op":"strtree_scenario","geoms":[],"params":{"queries":["POINT (0 0)"],"nearestQueries":["POINT (0 0)"]}}"#,
        );
        let ste = st_empty.get("value").unwrap();
        assert_eq!(ste.get("queries").unwrap().to_json_string(), "[[]]");
        assert_eq!(ste.get("nearest").unwrap().to_json_string(), "[null]");

        let st_bad = exec(
            r#"{"id":"st4","op":"strtree_scenario","geoms":["POINT (0 0)"],"params":{"nodeCapacity":1}}"#,
        );
        assert_eq!(st_bad.get("ok").and_then(JsonValue::as_bool), Some(false));

        // Additional edge cases: valid/simple null details, LEC without boundary, invalid Hilbert level
        let vd_ok = exec(
            r#"{"id":"vd_ok","op":"is_valid_detail","a":"POLYGON ((0 0, 4 0, 4 4, 0 4, 0 0))"}"#,
        );
        assert_eq!(
            vd_ok
                .get("value")
                .unwrap()
                .get("valid")
                .and_then(JsonValue::as_bool),
            Some(true)
        );
        assert!(vd_ok.get("value").unwrap().get("reason").unwrap().is_null());
        assert!(vd_ok
            .get("value")
            .unwrap()
            .get("location")
            .unwrap()
            .is_null());

        let sd_ok = exec(r#"{"id":"sd_ok","op":"is_simple_detail","a":"LINESTRING (0 0, 10 0)"}"#);
        assert_eq!(
            sd_ok
                .get("value")
                .unwrap()
                .get("simple")
                .and_then(JsonValue::as_bool),
            Some(true)
        );
        assert!(sd_ok
            .get("value")
            .unwrap()
            .get("location")
            .unwrap()
            .is_null());

        let lec_nobnd = exec(
            r#"{"id":"lec2","op":"largest_empty_circle","a":"MULTIPOINT ((0 0), (10 0), (10 10), (0 10))","params":{"tolerance":0.05}}"#,
        );
        assert_eq!(lec_nobnd.get("ok").and_then(JsonValue::as_bool), Some(true));

        let hc_bad = exec(
            r#"{"id":"hc_bad","op":"hilbert_code","a":"POINT (0.5 0.5)","b":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","params":{"level":17}}"#,
        );
        assert_eq!(hc_bad.get("ok").and_then(JsonValue::as_bool), Some(false));
    }
}
