//! Dispatcher for all 90 `geos-oracle-v1` C-API operations.
//!
//! Splits operation handlers across three cohesive submodules:
//! - [`io_geom`]: WKT/WKB/GeoJSON roundtrips, `geom_info`, geometry inspection/transforms,
//!   equality/distance predicates, curve conversion, and low-level coordinate predicates (21 ops).
//! - [`relate_overlay_buffer`]: DE-9IM / `RelateNG`, `PreparedGeometry` suite & batch,
//!   precision overlays, union variants, precision reduction, snapping, noding, clipping,
//!   grid subdivision/fractions, shared paths, directed line merge, polygonization, buffers,
//!   and offset curves (26 ops).
//! - [`measure_construct_cov_cluster`]: indexed distance, nearest points, Hausdorff/Fréchet
//!   distances, linear referencing, validation/simplicity details, `MakeValid`, hulls,
//!   enclosing shapes, MIC/LEC, Hilbert/Morton/MST, Delaunay/CDT/Voronoi, polygonal coverage
//!   operations, spatial clustering, and `STRtree` scenarios (43 ops).

mod io_geom;
mod measure_construct_cov_cluster;
mod relate_overlay_buffer;

use geos_rs::core::GeosResult;

use crate::protocol::{Request, Response};

/// Complete list of all 90 `geos-oracle-v1` C-API operation names.
#[allow(dead_code)] // Consumed by dispatch wiring and unit tests.
pub const CAPI_OP_NAMES: &[&str] = &[
    // io_geom (21)
    "wkt_roundtrip",
    "wkb_roundtrip",
    "geojson_roundtrip",
    "geom_info",
    "envelope",
    "normalize",
    "reverse",
    "orient_polygons",
    "extract_unique_points",
    "remove_repeated_points",
    "transform_xy",
    "transform_xyz",
    "equals_exact",
    "equals_identical",
    "distance_within",
    "create_rectangle",
    "geom_get_precision",
    "curve_to_line",
    "line_to_curve",
    "orientation_index",
    "segment_intersection",
    // relate_overlay_buffer (26)
    "relate_matrix",
    "relate_boundary_node_rule",
    "relate_pattern_match",
    "prepared_suite",
    "prepared_batch",
    "intersection_prec",
    "union_prec",
    "unary_union_prec",
    "difference_prec",
    "symdifference_prec",
    "union_cascaded",
    "disjoint_subset_union",
    "set_precision",
    "snap",
    "node",
    "clip_by_rect",
    "subdivide_by_grid",
    "grid_intersection_fractions",
    "shared_paths",
    "line_merge_directed",
    "polygonize_capi",
    "polygonizer_get_cut_edges",
    "polygonize_valid",
    "polygonize_full",
    "buffer_params",
    "offset_curve",
    // measure_construct_cov_cluster (43)
    "distance_indexed",
    "nearest_points",
    "hausdorff_distance",
    "frechet_distance",
    "hausdorff_distance_densify",
    "frechet_distance_densify",
    "hausdorff_distance_with_points",
    "hausdorff_distance_densify_with_points",
    "project",
    "project_normalized",
    "interpolate",
    "interpolate_normalized",
    "line_substring",
    "is_valid_reason",
    "is_valid_detail",
    "is_simple_detail",
    "make_valid_params",
    "concave_hull",
    "concave_hull_by_length",
    "concave_hull_of_polygons",
    "polygon_hull_simplify",
    "minimum_rotated_rectangle",
    "minimum_bounding_circle",
    "minimum_width",
    "maximum_inscribed_circle",
    "largest_empty_circle",
    "hilbert_code",
    "morton_code",
    "minimum_spanning_tree",
    "delaunay_triangulation",
    "constrained_delaunay_triangulation",
    "voronoi_diagram",
    "coverage_is_valid",
    "coverage_union",
    "coverage_simplify_vw",
    "coverage_edges",
    "coverage_clean",
    "cluster_dbscan",
    "cluster_geometry_intersects",
    "cluster_geometry_distance",
    "cluster_envelope_intersects",
    "cluster_envelope_distance",
    "strtree_scenario",
];

/// Returns `true` if `op` is one of the 90 `geos-oracle-v1` C-API operations.
#[allow(dead_code)] // Consumed by dispatch wiring and unit tests.
pub fn is_capi_op(op: &str) -> bool {
    CAPI_OP_NAMES.contains(&op)
}

/// Attempts to dispatch `req` as a C-API operation.
///
/// Returns `Some(Response)` when `req.op` matches one of the 90 C-API operations
/// (mapping any [`geos_rs::core::GeosError`] cleanly into an `ok: false` [`Response`]),
/// or `None` when `req.op` is not a C-API operation.
#[allow(dead_code)] // Wired into `dispatch` when the dispatcher task lands.
pub fn try_dispatch(req: &Request) -> Option<Response> {
    let result: GeosResult<Response> = io_geom::try_execute(req)
        .or_else(|| relate_overlay_buffer::try_execute(req))
        .or_else(|| measure_construct_cov_cluster::try_execute(req))?;

    Some(match result {
        Ok(resp) => resp,
        Err(err) => Response::error(req.id.clone(), err.to_string()),
    })
}

#[cfg(test)]
mod tests {
    use std::collections::HashSet;

    use geos_rs::io::json::JsonValue;

    use super::*;
    use crate::protocol::parse_request_line;

    #[test]
    fn capi_op_table_has_all_90_unique_operations() {
        assert_eq!(CAPI_OP_NAMES.len(), 90);
        let unique: HashSet<&str> = CAPI_OP_NAMES.iter().copied().collect();
        assert_eq!(unique.len(), 90);

        for &op in CAPI_OP_NAMES {
            assert!(is_capi_op(op));
            let line = format!(r#"{{"id":"probe-{op}","op":"{op}"}}"#);
            let req = parse_request_line(&line).unwrap();
            // Every listed C-API op must be recognized by `try_dispatch` (even if it returns
            // a clean ok=false error for missing required inputs/params).
            let resp = try_dispatch(&req);
            assert!(
                resp.is_some(),
                "C-API op `{op}` was not handled by try_dispatch"
            );
        }

        // Non-C-API op returns None so XMLTester / fallback dispatch can handle it.
        let unknown = parse_request_line(r#"{"id":"u","op":"not_a_capi_op"}"#).unwrap();
        assert!(try_dispatch(&unknown).is_none());
        assert!(!is_capi_op("not_a_capi_op"));
    }

    #[test]
    fn multithreaded_dispatch_is_deterministic_across_4_threads() {
        let requests = [
            r#"{"id":"1","op":"wkt_roundtrip","a":"POLYGON ((0 0, 4 0, 4 4, 0 4))","params":{"fixStructure":true}}"#,
            r#"{"id":"2","op":"wkb_roundtrip","a":"POINT ZM (1.5 2.5 3.5 4.5)","params":{"srid":4326,"includeSrid":true,"byteOrder":1,"flavor":1}}"#,
            r#"{"id":"3","op":"geojson_roundtrip","a":"LINESTRING (0 0, 5 5)","params":{"indent":2}}"#,
            r#"{"id":"4","op":"prepared_suite","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","b":"POINT (5 5)","params":{"x":5,"y":5}}"#,
            r#"{"id":"5","op":"buffer_params","a":"LINESTRING (0 0, 10 0)","params":{"distance":2,"capStyle":2,"joinStyle":2,"mitreLimit":5,"quadrantSegments":4}}"#,
            r#"{"id":"6","op":"hausdorff_distance_with_points","a":"LINESTRING (0 0, 10 0)","b":"LINESTRING (0 2, 10 5)"}"#,
            r#"{"id":"7","op":"voronoi_diagram","a":"MULTIPOINT ((0 0), (10 0), (10 10), (0 10), (5 5))","params":{"preserveOrder":true}}"#,
            r#"{"id":"8","op":"coverage_clean","a":"GEOMETRYCOLLECTION (POLYGON ((0 0, 10.5 0, 10.5 10, 0 10, 0 0)), POLYGON ((10 0, 20 0, 20 10, 10 10, 10 0)))"}"#,
            r#"{"id":"9","op":"cluster_dbscan","a":"GEOMETRYCOLLECTION (POINT (0 0), POINT (1 0), POINT (0 1), POINT (20 20))","params":{"eps":1.5,"minPoints":2}}"#,
            r#"{"id":"10","op":"strtree_scenario","geoms":["POINT (0 0)","POINT (2 0)","POINT (4 0)"],"params":{"nodeCapacity":4,"removes":[1],"queries":["POLYGON ((-1 -1, 5 -1, 5 1, -1 1, -1 -1))"],"nearestQueries":["POINT (2.2 0)"]}}"#,
        ];

        let run_batch = || -> Vec<String> {
            requests
                .iter()
                .map(|line| {
                    let req = parse_request_line(line).unwrap();
                    let resp = try_dispatch(&req).unwrap();
                    let val = resp.to_json_value();
                    assert_eq!(
                        val.get("ok").and_then(JsonValue::as_bool),
                        Some(true),
                        "expected ok:true for {}: {}",
                        req.op,
                        resp.to_json_line()
                    );
                    resp.to_json_line()
                })
                .collect()
        };

        let baseline = run_batch();
        std::thread::scope(|scope| {
            let handles: Vec<_> = (0..4).map(|_| scope.spawn(run_batch)).collect();
            for handle in handles {
                assert_eq!(handle.join().unwrap(), baseline);
            }
        });
    }
}
