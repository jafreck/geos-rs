//! Unified dispatcher for all 142 `geos-oracle-v1` operations (52 XMLTester + 90 C-API)
//! with panic-free error catching.

use std::any::Any;
use std::panic::{catch_unwind, AssertUnwindSafe};

use geos_rs::io::json::JsonValue;

use crate::capi_ops::{self, CAPI_OP_NAMES};
use crate::protocol::{parse_request_line, Request, Response};
use crate::xmltester_ops::{self, XMLTESTER_OPS};

/// Number of XMLTester operations wired into the dispatcher.
pub const XMLTESTER_OP_COUNT: usize = XMLTESTER_OPS.len();

/// Number of C-API operations wired into the dispatcher.
pub const CAPI_OP_COUNT: usize = CAPI_OP_NAMES.len();

/// Total number of `geos-oracle-v1` operations (52 XMLTester + 90 C-API = 142).
pub const TOTAL_OP_COUNT: usize = XMLTESTER_OP_COUNT + CAPI_OP_COUNT;

/// Returns `true` if `op` is one of the 142 supported `geos-oracle-v1` operations.
#[allow(dead_code)] // Used by tests and diagnostics.
pub fn is_supported_op(op: &str) -> bool {
    XMLTESTER_OPS.contains(&op) || capi_ops::is_capi_op(op)
}

/// Returns all 142 supported operation names (52 XMLTester followed by 90 C-API).
#[allow(dead_code)] // Used by tests and diagnostics.
pub fn all_op_names() -> Vec<&'static str> {
    let mut names = Vec::with_capacity(TOTAL_OP_COUNT);
    names.extend_from_slice(&XMLTESTER_OPS);
    names.extend_from_slice(CAPI_OP_NAMES);
    names
}

/// Extracts a concise human-readable message from a caught panic payload.
pub fn panic_payload_message(payload: Box<dyn Any + Send>) -> String {
    if let Some(s) = payload.downcast_ref::<&str>() {
        format!("internal panic: {s}")
    } else if let Some(s) = payload.downcast_ref::<String>() {
        format!("internal panic: {s}")
    } else {
        "internal panic".to_owned()
    }
}

/// Executes `f` inside a panic boundary, converting any panic into an `ok:false`
/// [`Response`] carrying `id`.
pub fn catch_panic_as_response<F>(id: JsonValue, f: F) -> Response
where
    F: FnOnce() -> Response,
{
    match catch_unwind(AssertUnwindSafe(f)) {
        Ok(resp) => resp,
        Err(payload) => Response::error(id, panic_payload_message(payload)),
    }
}

/// Dispatches a parsed [`Request`] across all 142 `geos-oracle-v1` operations (52 XMLTester
/// and 90 C-API) inside a panic-free boundary.
///
/// Unknown operations, invalid inputs, and unexpected internal panics all return a clean
/// `ok:false` [`Response`] preserving `req.id`.
pub fn dispatch_request(req: &Request) -> Response {
    catch_panic_as_response(req.id.clone(), || {
        if let Some(resp) = xmltester_ops::execute(req) {
            return resp;
        }
        if let Some(resp) = capi_ops::try_dispatch(req) {
            return resp;
        }
        Response::error(req.id.clone(), format!("unknown op: {}", req.op))
    })
}

/// Parses and dispatches a single NDJSON request line inside a panic-free boundary.
pub fn process_ndjson_line(line: &str) -> Response {
    catch_panic_as_response(JsonValue::Null, || match parse_request_line(line) {
        Ok(req) => dispatch_request(&req),
        Err(err) => err.into_response(),
    })
}

/// Parses, dispatches, and serializes a single NDJSON request line to a compact JSON line
/// inside a panic-free boundary.
pub fn process_ndjson_line_to_json(line: &str) -> String {
    match catch_unwind(AssertUnwindSafe(|| {
        process_ndjson_line(line).to_json_line()
    })) {
        Ok(json_line) => json_line,
        Err(payload) => {
            Response::error(JsonValue::Null, panic_payload_message(payload)).to_json_line()
        }
    }
}

#[cfg(test)]
pub(crate) mod test_vectors {
    /// Builds 142 valid NDJSON request lines—one for each of the 52 XMLTester operations
    /// and 90 C-API operations—suitable for end-to-end dispatch and thread-parity tests.
    pub fn build_all_142_valid_requests() -> Vec<String> {
        let poly_a = "POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))";
        let poly_b = "POLYGON ((5 5, 15 5, 15 15, 5 15, 5 5))";
        let line_a = "LINESTRING (0 0, 5 0, 10 0)";
        let line_b = "LINESTRING (0 2, 5 2, 10 5)";
        let mls_box = "MULTILINESTRING ((0 0, 10 0), (10 0, 10 10), (10 10, 0 10), (0 10, 0 0))";
        let mls_poly = "MULTILINESTRING ((4 2, 4 4, 0 4, 0 0, 4 0, 4 2), (4 2, 6 2), (6 2, 6 0, 10 0, 10 4), (10 4, 6 4, 6 2), (10 4, 12 6))";
        let mpt_square = "MULTIPOINT ((0 0), (10 0), (10 10), (0 10), (5 5))";
        let cov_clean = "GEOMETRYCOLLECTION (POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0)), POLYGON ((10 0, 20 0, 20 10, 10 10, 10 0)))";
        let cov_dirty = "GEOMETRYCOLLECTION (POLYGON ((0 0, 10.5 0, 10.5 10, 0 10, 0 0)), POLYGON ((10 0, 20 0, 20 10, 10 10, 10 0)))";
        let pts_cluster = "GEOMETRYCOLLECTION (POINT (0 0), POINT (1 0), POINT (0 1), POINT (20 0), POINT (21 0), POINT (20 1))";
        let arc_lin = "LINESTRING (1 0, 0.9238795325112867 0.3826834323650898, 0.7071067811865476 0.7071067811865476, 0.3826834323650898 0.9238795325112867, 0 1, -0.3826834323650898 0.9238795325112867, -0.7071067811865476 0.7071067811865476, -0.9238795325112867 0.3826834323650898, -1 0)";

        vec![
            // ==================== 52 XMLTester operations ====================
            format!(r#"{{"id":"x01","op":"relate","a":"{poly_a}","b":"{poly_b}","params":{{"pattern":"212101212"}}}}"#),
            format!(r#"{{"id":"x02","op":"isvalid","a":"{poly_a}"}}"#),
            format!(r#"{{"id":"x03","op":"issimple","a":"{line_a}"}}"#),
            format!(r#"{{"id":"x04","op":"intersects","a":"{poly_a}","b":"{poly_b}"}}"#),
            format!(r#"{{"id":"x05","op":"contains","a":"{poly_a}","b":"POINT (5 5)","prepared":true}}"#),
            format!(r#"{{"id":"x06","op":"overlaps","a":"{poly_a}","b":"{poly_b}"}}"#),
            format!(r#"{{"id":"x07","op":"within","a":"POINT (5 5)","b":"{poly_a}"}}"#),
            format!(r#"{{"id":"x08","op":"touches","a":"{poly_a}","b":"POLYGON ((10 0, 20 0, 20 10, 10 10, 10 0))"}}"#),
            format!(r#"{{"id":"x09","op":"crosses","a":"LINESTRING (-2 5, 12 5)","b":"{poly_a}"}}"#),
            format!(r#"{{"id":"x10","op":"disjoint","a":"{poly_a}","b":"POINT (50 50)"}}"#),
            format!(r#"{{"id":"x11","op":"covers","a":"{poly_a}","b":"POINT (0 0)","prepared":true}}"#),
            format!(r#"{{"id":"x12","op":"coveredby","a":"POINT (0 0)","b":"{poly_a}"}}"#),
            format!(r#"{{"id":"x13","op":"equalstopo","a":"{poly_a}","b":"{poly_a}"}}"#),
            format!(r#"{{"id":"x14","op":"equalsexact","a":"{poly_a}","b":"{poly_a}","params":{{"tolerance":1e-9}}}}"#),
            format!(r#"{{"id":"x15","op":"equalsnorm","a":"{poly_a}","b":"{poly_a}"}}"#),
            r#"{"id":"x16","op":"iswithindistance","a":"POINT (0 0)","b":"POINT (3 4)","params":{"distance":5.0}}"#.to_owned(),
            format!(r#"{{"id":"x17","op":"intersection","a":"{poly_a}","b":"{poly_b}","checkValidOutput":true}}"#),
            format!(r#"{{"id":"x18","op":"intersectionng","a":"{poly_a}","b":"{poly_b}"}}"#),
            format!(r#"{{"id":"x19","op":"intersectionsin","a":"{poly_a}","b":"{poly_b}"}}"#),
            format!(r#"{{"id":"x20","op":"union","a":"{poly_a}","b":"{poly_b}","checkValidOutput":true}}"#),
            format!(r#"{{"id":"x21","op":"unionng","a":"{poly_a}"}}"#),
            format!(r#"{{"id":"x22","op":"difference","a":"{poly_a}","b":"{poly_b}"}}"#),
            format!(r#"{{"id":"x23","op":"differenceng","a":"{poly_a}","b":"{poly_b}"}}"#),
            format!(r#"{{"id":"x24","op":"symdifference","a":"{poly_a}","b":"{poly_b}"}}"#),
            format!(r#"{{"id":"x25","op":"symdifferenceng","a":"{poly_a}","b":"{poly_b}"}}"#),
            format!(r#"{{"id":"x26","op":"intersectionsr","a":"{poly_a}","b":"{poly_b}","params":{{"scale":1}}}}"#),
            format!(r#"{{"id":"x27","op":"unionsr","a":"{poly_a}","b":"{poly_b}","params":{{"scale":1}}}}"#),
            format!(r#"{{"id":"x28","op":"differencesr","a":"{poly_a}","b":"{poly_b}","params":{{"scale":1}}}}"#),
            format!(r#"{{"id":"x29","op":"symdifferencesr","a":"{poly_a}","b":"{poly_b}","params":{{"scale":1}}}}"#),
            format!(r#"{{"id":"x30","op":"densify","a":"{line_a}","params":{{"tolerance":2.5}}}}"#),
            format!(r#"{{"id":"x31","op":"getboundary","a":"{poly_a}"}}"#),
            format!(r#"{{"id":"x32","op":"getcentroid","a":"{poly_a}"}}"#),
            format!(r#"{{"id":"x33","op":"getinteriorpoint","a":"{poly_a}"}}"#),
            format!(r#"{{"id":"x34","op":"convexhull","a":"{mpt_square}"}}"#),
            format!(r#"{{"id":"x35","op":"buffer","a":"{line_a}","params":{{"distance":1.0,"quadrantSegments":4}},"checkValidOutput":true}}"#),
            format!(r#"{{"id":"x36","op":"buffermitredjoin","a":"{line_a}","params":{{"distance":1.0,"quadrantSegments":4}}}}"#),
            format!(r#"{{"id":"x37","op":"buffersinglesided","a":"{line_a}","params":{{"distance":1.0,"quadrantSegments":4,"leftSide":true}}}}"#),
            format!(r#"{{"id":"x38","op":"polygonize","a":"{mls_box}"}}"#),
            format!(r#"{{"id":"x39","op":"linemerge","a":"{mls_box}"}}"#),
            format!(r#"{{"id":"x40","op":"line_dissolve","a":"{mls_box}"}}"#),
            format!(r#"{{"id":"x41","op":"buildarea","a":"{mls_box}"}}"#),
            r#"{"id":"x42","op":"makevalid","a":"POLYGON ((0 0, 10 10, 10 0, 0 10, 0 0))","checkValidOutput":true}"#.to_owned(),
            format!(r#"{{"id":"x43","op":"simplifydp","a":"{line_a}","params":{{"tolerance":0.1}}}}"#),
            format!(r#"{{"id":"x44","op":"simplifytp","a":"{line_a}","params":{{"tolerance":0.1}}}}"#),
            format!(r#"{{"id":"x45","op":"split","a":"{poly_a}","b":"LINESTRING (5 -1, 5 11)"}}"#),
            r#"{"id":"x46","op":"distance","a":"POINT (0 0)","b":"POINT (3 4)"}"#.to_owned(),
            format!(r#"{{"id":"x47","op":"minclearance","a":"{poly_a}"}}"#),
            format!(r#"{{"id":"x48","op":"minclearanceline","a":"{poly_a}"}}"#),
            format!(r#"{{"id":"x49","op":"unionlength","a":"{mls_box}"}}"#),
            format!(r#"{{"id":"x50","op":"unionarea","a":"{poly_a}"}}"#),
            format!(r#"{{"id":"x51","op":"overlayareatest","a":"{poly_a}","b":"{poly_b}","checkValidOutput":true}}"#),
            format!(r#"{{"id":"x52","op":"areatest","a":"{poly_a}","b":"{poly_b}","params":{{"toleratedDiff":1e-6}},"checkValidOutput":true}}"#),
            // ==================== 90 C-API operations ====================
            // io_geom (21)
            r#"{"id":"c01","op":"wkt_roundtrip","a":"POLYGON ((0 0, 4 0, 4 4, 0 4))","params":{"fixStructure":true}}"#.to_owned(),
            r#"{"id":"c02","op":"wkb_roundtrip","a":"POINT ZM (1.5 2.5 3.5 4.5)","params":{"srid":4326,"includeSrid":true,"byteOrder":1,"flavor":1}}"#.to_owned(),
            r#"{"id":"c03","op":"geojson_roundtrip","a":"LINESTRING (0 0, 5 5)","params":{"indent":2}}"#.to_owned(),
            format!(r#"{{"id":"c04","op":"geom_info","a":"{poly_a}","params":{{"sridA":4326}}}}"#),
            format!(r#"{{"id":"c05","op":"envelope","a":"{line_b}"}}"#),
            r#"{"id":"c06","op":"normalize","a":"LINESTRING (2 2, 0 0)"}"#.to_owned(),
            r#"{"id":"c07","op":"reverse","a":"LINESTRING (0 0, 2 2)"}"#.to_owned(),
            format!(r#"{{"id":"c08","op":"orient_polygons","a":"{poly_a}","params":{{"exteriorCw":true}}}}"#),
            format!(r#"{{"id":"c09","op":"extract_unique_points","a":"{poly_a}"}}"#),
            r#"{"id":"c10","op":"remove_repeated_points","a":"LINESTRING (0 0, 0 0, 1 0, 5 0)","params":{"tolerance":0.01}}"#.to_owned(),
            r#"{"id":"c11","op":"transform_xy","a":"LINESTRING (2 3, 0 0)","params":{"ax":2,"bx":1,"cy":3,"dy":-1}}"#.to_owned(),
            r#"{"id":"c12","op":"transform_xyz","a":"POINT Z (2 3 4)","params":{"ax":1,"bx":1,"cy":1,"dy":2,"ez":2,"fz":3}}"#.to_owned(),
            r#"{"id":"c13","op":"equals_exact","a":"POINT (1 2)","b":"POINT (1.001 2)","params":{"tolerance":0.01}}"#.to_owned(),
            r#"{"id":"c14","op":"equals_identical","a":"POINT Z (1 2 3)","b":"POINT Z (1 2 3)"}"#.to_owned(),
            r#"{"id":"c15","op":"distance_within","a":"POINT (0 0)","b":"POINT (3 4)","params":{"distance":5.0}}"#.to_owned(),
            r#"{"id":"c16","op":"create_rectangle","params":{"xmin":1,"ymin":2,"xmax":5,"ymax":6}}"#.to_owned(),
            r#"{"id":"c17","op":"geom_get_precision","a":"POINT (1.23 4.56)","params":{"gridSize":0.25}}"#.to_owned(),
            r#"{"id":"c18","op":"curve_to_line","a":"CIRCULARSTRING (1 0, 0 1, -1 0)","params":{"maxStepDegrees":15}}"#.to_owned(),
            format!(r#"{{"id":"c19","op":"line_to_curve","a":"{arc_lin}","checkValidOutput":true}}"#),
            r#"{"id":"c20","op":"orientation_index","params":{"ax":0,"ay":0,"bx":1,"by":1,"px":0,"py":1}}"#.to_owned(),
            r#"{"id":"c21","op":"segment_intersection","params":{"ax0":0,"ay0":0,"ax1":2,"ay1":2,"bx0":0,"by0":2,"bx1":2,"by1":0}}"#.to_owned(),
            // relate_overlay_buffer (26)
            format!(r#"{{"id":"c22","op":"relate_matrix","a":"{poly_a}","b":"{poly_b}"}}"#),
            format!(r#"{{"id":"c23","op":"relate_boundary_node_rule","a":"{line_a}","b":"POINT (0 0)","params":{{"rule":2}}}}"#),
            r#"{"id":"c24","op":"relate_pattern_match","params":{"mat":"212101212","pat":"2********"}}"#.to_owned(),
            format!(r#"{{"id":"c25","op":"prepared_suite","a":"{poly_a}","b":"POINT (5 5)","params":{{"distance":1.0,"pattern":"0********","x":5,"y":5}}}}"#),
            format!(r#"{{"id":"c26","op":"prepared_batch","a":"{poly_a}","params":{{"queries":["POINT (5 5)","POINT (20 20)"],"xyQueries":[[5,5],[20,20]]}}}}"#),
            format!(r#"{{"id":"c27","op":"intersection_prec","a":"{poly_a}","b":"{poly_b}","params":{{"gridSize":1.0}}}}"#),
            format!(r#"{{"id":"c28","op":"union_prec","a":"{poly_a}","b":"{poly_b}","params":{{"gridSize":1.0}}}}"#),
            format!(r#"{{"id":"c29","op":"unary_union_prec","a":"{cov_clean}","params":{{"gridSize":1.0}}}}"#),
            format!(r#"{{"id":"c30","op":"difference_prec","a":"{poly_a}","b":"{poly_b}","params":{{"gridSize":1.0}}}}"#),
            format!(r#"{{"id":"c31","op":"symdifference_prec","a":"{poly_a}","b":"{poly_b}","params":{{"gridSize":1.0}}}}"#),
            r#"{"id":"c32","op":"union_cascaded","a":"MULTIPOLYGON (((0 0, 10 0, 10 10, 0 10, 0 0)), ((5 5, 15 5, 15 15, 5 15, 5 5)))"}"#.to_owned(),
            format!(r#"{{"id":"c33","op":"disjoint_subset_union","a":"{cov_clean}"}}"#),
            r#"{"id":"c34","op":"set_precision","a":"POLYGON ((0.12 0.12, 10.12 0.12, 10.12 10.12, 0.12 10.12, 0.12 0.12))","params":{"gridSize":1.0}}"#.to_owned(),
            format!(r#"{{"id":"c35","op":"snap","a":"{poly_a}","b":"POLYGON ((0.05 0.05, 10 0, 10 10, 0 10, 0.05 0.05))","params":{{"tolerance":0.2}}}}"#),
            r#"{"id":"c36","op":"node","a":"MULTILINESTRING ((0 0, 10 10), (0 10, 10 0))"}"#.to_owned(),
            format!(r#"{{"id":"c37","op":"clip_by_rect","a":"{poly_a}","params":{{"xmin":2,"ymin":2,"xmax":8,"ymax":8}}}}"#),
            format!(r#"{{"id":"c38","op":"subdivide_by_grid","a":"{poly_a}","params":{{"xmin":0,"ymin":0,"xmax":10,"ymax":10,"nx":2,"ny":2,"includeExterior":false}}}}"#),
            format!(r#"{{"id":"c39","op":"grid_intersection_fractions","a":"{poly_a}","params":{{"xmin":0,"ymin":0,"xmax":20,"ymax":10,"nx":2,"ny":1}}}}"#),
            r#"{"id":"c40","op":"shared_paths","a":"LINESTRING (0 0, 10 0)","b":"MULTILINESTRING ((2 0, 5 0), (9 0, 6 0))"}"#.to_owned(),
            r#"{"id":"c41","op":"line_merge_directed","a":"MULTILINESTRING ((0 0, 1 0), (1 0, 2 0))"}"#.to_owned(),
            format!(r#"{{"id":"c42","op":"polygonize_capi","a":"{mls_poly}"}}"#),
            format!(r#"{{"id":"c43","op":"polygonizer_get_cut_edges","a":"{mls_poly}"}}"#),
            format!(r#"{{"id":"c44","op":"polygonize_valid","a":"{mls_poly}"}}"#),
            format!(r#"{{"id":"c45","op":"polygonize_full","a":"{mls_poly}"}}"#),
            format!(r#"{{"id":"c46","op":"buffer_params","a":"{line_a}","params":{{"distance":2,"capStyle":2,"joinStyle":2,"mitreLimit":5,"quadrantSegments":4,"singleSided":false}}}}"#),
            format!(r#"{{"id":"c47","op":"offset_curve","a":"{line_a}","params":{{"width":2,"quadrantSegments":8,"joinStyle":1,"mitreLimit":5}}}}"#),
            // measure_construct_cov_cluster (43)
            format!(r#"{{"id":"c48","op":"distance_indexed","a":"{poly_a}","b":"POINT (20 0)"}}"#),
            format!(r#"{{"id":"c49","op":"nearest_points","a":"{poly_a}","b":"POINT (20 5)"}}"#),
            format!(r#"{{"id":"c50","op":"hausdorff_distance","a":"{line_a}","b":"{line_b}"}}"#),
            format!(r#"{{"id":"c51","op":"frechet_distance","a":"{line_a}","b":"{line_b}"}}"#),
            format!(r#"{{"id":"c52","op":"hausdorff_distance_densify","a":"{line_a}","b":"{line_b}","params":{{"densifyFrac":0.5}}}}"#),
            format!(r#"{{"id":"c53","op":"frechet_distance_densify","a":"{line_a}","b":"{line_b}","params":{{"densifyFrac":0.5}}}}"#),
            format!(r#"{{"id":"c54","op":"hausdorff_distance_with_points","a":"{line_a}","b":"{line_b}"}}"#),
            format!(r#"{{"id":"c55","op":"hausdorff_distance_densify_with_points","a":"{line_a}","b":"{line_b}","params":{{"densifyFrac":0.5}}}}"#),
            format!(r#"{{"id":"c56","op":"project","a":"{line_a}","b":"POINT (3 4)"}}"#),
            format!(r#"{{"id":"c57","op":"project_normalized","a":"{line_a}","b":"POINT (3 4)"}}"#),
            format!(r#"{{"id":"c58","op":"interpolate","a":"{line_a}","params":{{"distance":4.0}}}}"#),
            format!(r#"{{"id":"c59","op":"interpolate_normalized","a":"{line_a}","params":{{"fraction":0.25}}}}"#),
            format!(r#"{{"id":"c60","op":"line_substring","a":"{line_a}","params":{{"startFraction":0.2,"endFraction":0.8}}}}"#),
            format!(r#"{{"id":"c61","op":"is_valid_reason","a":"{poly_a}"}}"#),
            format!(r#"{{"id":"c62","op":"is_valid_detail","a":"{poly_a}","params":{{"allowSelfTouchingRingFormingHole":false}}}}"#),
            format!(r#"{{"id":"c63","op":"is_simple_detail","a":"{line_a}","params":{{"findAllLocations":true}}}}"#),
            r#"{"id":"c64","op":"make_valid_params","a":"POLYGON ((0 0, 10 10, 10 0, 0 10, 0 0))","params":{"method":1,"keepCollapsed":false}}"#.to_owned(),
            format!(r#"{{"id":"c65","op":"concave_hull","a":"{mpt_square}","params":{{"ratio":0.5,"allowHoles":false}}}}"#),
            format!(r#"{{"id":"c66","op":"concave_hull_by_length","a":"{mpt_square}","params":{{"length":12.0,"allowHoles":false}}}}"#),
            r#"{"id":"c67","op":"concave_hull_of_polygons","a":"MULTIPOLYGON (((0 0, 4 0, 4 4, 0 4, 0 0)), ((6 0, 10 0, 10 4, 6 4, 6 0)))","params":{"lengthRatio":0.5,"isTight":false,"isHolesAllowed":false}}"#.to_owned(),
            format!(r#"{{"id":"c68","op":"polygon_hull_simplify","a":"{poly_a}","params":{{"isOuter":true,"mode":1,"param":0.5}}}}"#),
            format!(r#"{{"id":"c69","op":"minimum_rotated_rectangle","a":"{poly_a}"}}"#),
            format!(r#"{{"id":"c70","op":"minimum_bounding_circle","a":"{poly_a}"}}"#),
            format!(r#"{{"id":"c71","op":"minimum_width","a":"{poly_a}"}}"#),
            format!(r#"{{"id":"c72","op":"maximum_inscribed_circle","a":"{poly_a}","params":{{"tolerance":0.1}}}}"#),
            format!(r#"{{"id":"c73","op":"largest_empty_circle","a":"{mpt_square}","b":"{poly_a}","params":{{"tolerance":0.1}}}}"#),
            format!(r#"{{"id":"c74","op":"hilbert_code","a":"POINT (5 5)","b":"{poly_a}","params":{{"level":8}}}}"#),
            r#"{"id":"c75","op":"morton_code","params":{"x":12,"y":34}}"#.to_owned(),
            r#"{"id":"c76","op":"minimum_spanning_tree","geoms":["POINT (0 0)","POINT (1 0)","POINT (5 0)"]}"#.to_owned(),
            format!(r#"{{"id":"c77","op":"delaunay_triangulation","a":"{mpt_square}","params":{{"tolerance":0,"onlyEdges":false}}}}"#),
            format!(r#"{{"id":"c78","op":"constrained_delaunay_triangulation","a":"{poly_a}"}}"#),
            format!(r#"{{"id":"c79","op":"voronoi_diagram","a":"{mpt_square}","params":{{"tolerance":0,"onlyEdges":false,"preserveOrder":true}}}}"#),
            format!(r#"{{"id":"c80","op":"coverage_is_valid","a":"{cov_clean}","params":{{"gapWidth":0.0}}}}"#),
            format!(r#"{{"id":"c81","op":"coverage_union","a":"{cov_clean}"}}"#),
            format!(r#"{{"id":"c82","op":"coverage_simplify_vw","a":"{cov_clean}","params":{{"tolerance":0.1,"preserveBoundary":false}}}}"#),
            format!(r#"{{"id":"c83","op":"coverage_edges","a":"{cov_clean}","params":{{"edgeType":2}}}}"#),
            format!(r#"{{"id":"c84","op":"coverage_clean","a":"{cov_dirty}"}}"#),
            format!(r#"{{"id":"c85","op":"cluster_dbscan","a":"{pts_cluster}","params":{{"eps":1.5,"minPoints":3}}}}"#),
            format!(r#"{{"id":"c86","op":"cluster_geometry_intersects","a":"{pts_cluster}"}}"#),
            format!(r#"{{"id":"c87","op":"cluster_geometry_distance","a":"{pts_cluster}","params":{{"tolerance":1.5}}}}"#),
            format!(r#"{{"id":"c88","op":"cluster_envelope_intersects","a":"{pts_cluster}"}}"#),
            format!(r#"{{"id":"c89","op":"cluster_envelope_distance","a":"{pts_cluster}","params":{{"tolerance":1.5}}}}"#),
            r#"{"id":"c90","op":"strtree_scenario","geoms":["POINT (0 0)","POINT (2 0)","POINT (4 0)"],"params":{"nodeCapacity":4,"removes":[1],"queries":["POLYGON ((-1 -1, 5 -1, 5 1, -1 1, -1 -1))"],"nearestQueries":["POINT (2.2 0)"]}}"#.to_owned(),
        ]
    }
}

#[cfg(test)]
mod tests {
    use std::collections::HashSet;

    use geos_rs::io::json::parse_json;

    use super::*;

    #[test]
    fn all_142_operations_are_unique_disjoint_and_registered() {
        assert_eq!(XMLTESTER_OP_COUNT, 52);
        assert_eq!(CAPI_OP_COUNT, 90);
        assert_eq!(TOTAL_OP_COUNT, 142);

        let xml_set: HashSet<&str> = XMLTESTER_OPS.iter().copied().collect();
        let capi_set: HashSet<&str> = CAPI_OP_NAMES.iter().copied().collect();
        assert_eq!(xml_set.len(), 52);
        assert_eq!(capi_set.len(), 90);
        assert!(
            xml_set.is_disjoint(&capi_set),
            "XMLTester and C-API op sets must be disjoint"
        );

        let all = all_op_names();
        assert_eq!(all.len(), 142);
        for op in &all {
            assert!(is_supported_op(op), "op `{op}` should be supported");
            let probe = format!(r#"{{"id":"probe-{op}","op":"{op}"}}"#);
            let resp = process_ndjson_line(&probe).to_json_value();
            if resp.get("ok").and_then(JsonValue::as_bool) == Some(false) {
                let err = resp
                    .get("error")
                    .and_then(JsonValue::as_str)
                    .unwrap_or_default();
                assert!(
                    !err.starts_with("unknown op:"),
                    "op `{op}` fell through to unknown op: {err}"
                );
            }
        }

        assert!(!is_supported_op("totally_unknown_op"));
        let unknown = process_ndjson_line(r#"{"id":"u1","op":"totally_unknown_op"}"#);
        let uval = unknown.to_json_value();
        assert_eq!(uval.get("id").and_then(JsonValue::as_str), Some("u1"));
        assert_eq!(uval.get("ok").and_then(JsonValue::as_bool), Some(false));
        assert_eq!(
            uval.get("error").and_then(JsonValue::as_str),
            Some("unknown op: totally_unknown_op")
        );
    }

    #[test]
    fn all_142_operations_execute_end_to_end_via_dispatch() {
        let requests = test_vectors::build_all_142_valid_requests();
        assert_eq!(requests.len(), TOTAL_OP_COUNT);

        let mut covered = HashSet::with_capacity(TOTAL_OP_COUNT);
        for line in &requests {
            let req = parse_request_line(line).unwrap();
            assert!(
                covered.insert(req.op.clone()),
                "duplicate op in 142-op test vector: {}",
                req.op
            );
            let resp_str = process_ndjson_line_to_json(line);
            let resp_val = parse_json(&resp_str).unwrap();
            assert_eq!(
                resp_val.get("ok").and_then(JsonValue::as_bool),
                Some(true),
                "op `{}` failed end-to-end: {resp_str}",
                req.op
            );
            assert_eq!(resp_val.get("id"), Some(&req.id));
            let kind = resp_val
                .get("kind")
                .and_then(JsonValue::as_str)
                .expect("ok response must include `kind`");
            if kind == "geometry" {
                assert!(
                    resp_val.get("wkt").and_then(JsonValue::as_str).is_some(),
                    "geometry op `{}` missing `wkt`",
                    req.op
                );
            } else {
                assert!(
                    resp_val.get("value").is_some(),
                    "non-geometry op `{}` missing `value`",
                    req.op
                );
            }
        }

        for &op in &all_op_names() {
            assert!(
                covered.contains(op),
                "op `{op}` missing from 142-op end-to-end test vector"
            );
        }
    }

    #[test]
    fn panic_guard_converts_all_panic_payloads_to_clean_error_responses() {
        assert_eq!(
            panic_payload_message(Box::new("boom")),
            "internal panic: boom"
        );
        assert_eq!(
            panic_payload_message(Box::new("kaboom".to_owned())),
            "internal panic: kaboom"
        );
        assert_eq!(panic_payload_message(Box::new(42_u64)), "internal panic");

        let ok_resp = catch_panic_as_response(JsonValue::from(1_i64), || {
            Response::bool(JsonValue::from(1_i64), true)
        });
        assert_eq!(
            ok_resp.to_json_line(),
            r#"{"id":1,"ok":true,"kind":"bool","value":true}"#
        );

        let err_str = catch_panic_as_response(JsonValue::from("p1"), || -> Response {
            panic!("synthetic str panic");
        });
        let v1 = err_str.to_json_value();
        assert_eq!(v1.get("id").and_then(JsonValue::as_str), Some("p1"));
        assert_eq!(v1.get("ok").and_then(JsonValue::as_bool), Some(false));
        assert_eq!(
            v1.get("error").and_then(JsonValue::as_str),
            Some("internal panic: synthetic str panic")
        );

        let err_string = catch_panic_as_response(JsonValue::from("p2"), || -> Response {
            panic!("{}", "synthetic formatted panic");
        });
        let v2 = err_string.to_json_value();
        assert_eq!(v2.get("id").and_then(JsonValue::as_str), Some("p2"));
        assert_eq!(v2.get("ok").and_then(JsonValue::as_bool), Some(false));
        assert_eq!(
            v2.get("error").and_then(JsonValue::as_str),
            Some("internal panic: synthetic formatted panic")
        );

        let err_other = catch_panic_as_response(JsonValue::from("p3"), || -> Response {
            std::panic::panic_any(99_usize);
        });
        let v3 = err_other.to_json_value();
        assert_eq!(v3.get("id").and_then(JsonValue::as_str), Some("p3"));
        assert_eq!(v3.get("ok").and_then(JsonValue::as_bool), Some(false));
        assert_eq!(
            v3.get("error").and_then(JsonValue::as_str),
            Some("internal panic")
        );
    }

    #[test]
    fn wire_contract_special_floats_normalization_and_output_valid_through_dispatch() {
        // minclearance on single point encodes "Inf"
        let inf_resp = process_ndjson_line(r#"{"id":"inf","op":"minclearance","a":"POINT (1 2)"}"#)
            .to_json_value();
        assert_eq!(inf_resp.get("ok").and_then(JsonValue::as_bool), Some(true));
        assert_eq!(
            inf_resp.get("kind").and_then(JsonValue::as_str),
            Some("number")
        );
        assert_eq!(
            inf_resp.get("value").and_then(JsonValue::as_str),
            Some("Inf")
        );

        // transform_xy producing -0.0 normalizes cleanly in WKT/JSON
        let rev = process_ndjson_line(r#"{"id":"rev","op":"reverse","a":"LINESTRING (0 0, 5 5)"}"#)
            .to_json_value();
        assert_eq!(
            rev.get("wkt").and_then(JsonValue::as_str),
            Some("LINESTRING (5 5, 0 0)")
        );

        // checkValidOutput on curved geometry reports true
        let curved = process_ndjson_line(
            r#"{"id":"cv","op":"envelope","a":"CIRCULARSTRING (0 0, 1 1, 2 0)","checkValidOutput":true}"#,
        )
        .to_json_value();
        assert_eq!(
            curved.get("outputValid").and_then(JsonValue::as_bool),
            Some(true)
        );
    }
}
