//! Wire formatting, numeric encoding, canonical WKT serialization, and output validity
//! checks for the `geos-oracle-v1` NDJSON protocol.

use geos_rs::geom::Geometry;
use geos_rs::io::json::{JsonNumber, JsonObject, JsonValue};
use geos_rs::io::WKTWriter;
use geos_rs::valid::IsValidOp;

use crate::protocol::{Request, Response};

/// Canonical WKT rounding precision required by the `geos-oracle-v1` contract.
pub const WKT_ROUNDING_PRECISION: i32 = 16;

/// Canonical WKT output coordinate dimension required by the `geos-oracle-v1` contract.
pub const WKT_OUTPUT_DIMENSION: u8 = 4;

/// Normalizes IEEE-754 `-0.0` to `+0.0`, leaving all other values unchanged.
#[inline]
pub fn normalize_zero(v: f64) -> f64 {
    if v == 0.0 {
        0.0
    } else {
        v
    }
}

/// Encodes an IEEE-754 `f64` according to the `geos-oracle-v1` wire contract:
/// - `NaN` -> `"NaN"`
/// - `+Inf` -> `"Inf"`
/// - `-Inf` -> `"-Inf"`
/// - `-0.0` -> `0.0`
/// - finite values -> JSON number
#[inline]
pub fn encode_f64(v: f64) -> JsonValue {
    if v.is_nan() {
        JsonValue::String("NaN".to_owned())
    } else if v.is_infinite() {
        if v.is_sign_positive() {
            JsonValue::String("Inf".to_owned())
        } else {
            JsonValue::String("-Inf".to_owned())
        }
    } else {
        JsonValue::Number(JsonNumber::Float(normalize_zero(v)))
    }
}

/// Encodes a slice of `f64` values into a JSON array using [`encode_f64`].
#[allow(dead_code)] // Used by xmltester_ops and capi_ops modules.
pub fn encode_f64_array(values: &[f64]) -> JsonValue {
    JsonValue::Array(values.iter().copied().map(encode_f64).collect())
}

/// Iteratively sanitizes every floating-point number in `value` so that `NaN`/`Inf`/`-Inf`
/// become `"NaN"`/`"Inf"`/`"-Inf"` and `-0.0` becomes `0.0`.
///
/// Uses an explicit work stack so arbitrarily nested JSON values never overflow the call stack.
pub fn sanitize_json_value(mut root: JsonValue) -> JsonValue {
    sanitize_json_value_mut(&mut root);
    root
}

/// Safe iterative in-place sanitizer for floating-point numbers inside a [`JsonValue`].
fn sanitize_json_value_mut(root: &mut JsonValue) {
    let mut work: Vec<&mut JsonValue> = vec![root];
    while let Some(node) = work.pop() {
        match node {
            JsonValue::Number(JsonNumber::Float(v)) => {
                *node = encode_f64(*v);
            }
            JsonValue::Array(items) => {
                for item in items.iter_mut() {
                    work.push(item);
                }
            }
            JsonValue::Object(obj) => {
                for (_, val) in obj.iter_mut() {
                    work.push(val);
                }
            }
            JsonValue::Null
            | JsonValue::Bool(_)
            | JsonValue::Number(JsonNumber::Int(_) | JsonNumber::Uint(_))
            | JsonValue::String(_) => {}
        }
    }
}

/// Returns whether a geometry result for `op` with `params` must be normalized before
/// formatting to WKT according to the `geos-oracle-v1` contract.
///
/// All geometry-returning operations are normalized **except**:
/// `normalize`, `reverse`, `orient_polygons`, `transform_xy`, `transform_xyz`,
/// `line_substring`, `curve_to_line`, `line_to_curve`, `maximum_inscribed_circle`,
/// `largest_empty_circle`, `shared_paths`, `coverage_clean`, `coverage_simplify_vw`,
/// and `voronoi_diagram` when `params.preserveOrder == true`.
#[allow(dead_code)] // Used by xmltester_ops and capi_ops modules.
pub fn should_normalize_output(op: &str, params: &JsonObject) -> bool {
    match op {
        "normalize"
        | "reverse"
        | "orient_polygons"
        | "transform_xy"
        | "transform_xyz"
        | "line_substring"
        | "curve_to_line"
        | "line_to_curve"
        | "maximum_inscribed_circle"
        | "largest_empty_circle"
        | "shared_paths"
        | "coverage_clean"
        | "coverage_simplify_vw" => false,
        "voronoi_diagram" => !params
            .get("preserveOrder")
            .and_then(JsonValue::as_bool)
            .unwrap_or(false),
        _ => true,
    }
}

/// Builds a [`WKTWriter`] configured with the `geos-oracle-v1` canonical defaults:
/// `roundingPrecision = 16`, `trim = true`, `outputDim = 4`.
#[allow(dead_code)] // Used by xmltester_ops and capi_ops modules.
pub fn canonical_wkt_writer() -> WKTWriter {
    let mut writer = WKTWriter::new();
    writer.set_rounding_precision(WKT_ROUNDING_PRECISION);
    writer.set_trim(true);
    let _ = writer.set_output_dimension(WKT_OUTPUT_DIMENSION);
    writer
}

/// Formats `geom` to canonical WKT (`roundingPrecision=16`, `trim=true`, `outputDim=4`)
/// without normalizing it.
#[allow(dead_code)] // Used by xmltester_ops and capi_ops modules.
pub fn format_wkt_raw(geom: &Geometry) -> String {
    canonical_wkt_writer().write(geom)
}

/// Normalizes a clone of `geom` and formats it to canonical WKT
/// (`roundingPrecision=16`, `trim=true`, `outputDim=4`).
#[allow(dead_code)] // Used by xmltester_ops and capi_ops modules.
pub fn format_wkt_normalized(geom: &Geometry) -> String {
    let normalized = geom.normalized();
    canonical_wkt_writer().write(&normalized)
}

/// Formats `geom` according to `geos-oracle-v1` canonical WKT and op-specific
/// normalization rules.
#[allow(dead_code)] // Used by xmltester_ops and capi_ops modules.
pub fn format_output_wkt(geom: &Geometry, op: &str, params: &JsonObject) -> String {
    if should_normalize_output(op, params) {
        format_wkt_normalized(geom)
    } else {
        format_wkt_raw(geom)
    }
}

/// Evaluates `outputValid` for `checkValidOutput=true` via [`IsValidOp`].
///
/// Curved geometries (or collections containing curved geometry types) report `true`,
/// matching the `geos-oracle-v1` contract.
#[allow(dead_code)] // Used by xmltester_ops and capi_ops modules.
pub fn check_output_valid(geom: &Geometry) -> bool {
    if geom.has_curved_types() {
        return true;
    }
    IsValidOp::check_valid(geom).unwrap_or(false)
}

/// Builds a `kind: "geometry"` [`Response`] for `req` and `geom`, applying op-specific
/// normalization, canonical WKT formatting, and optional `checkValidOutput` validation.
#[allow(dead_code)] // Used by xmltester_ops and capi_ops modules.
pub fn geometry_response(req: &Request, geom: &Geometry) -> Response {
    let wkt = format_output_wkt(geom, &req.op, &req.params);
    let output_valid = if req.check_valid_output {
        Some(check_output_valid(geom))
    } else {
        None
    };
    Response::geometry(req.id.clone(), wkt, output_valid)
}

#[cfg(test)]
mod tests {
    use geos_rs::core::CoordinateXY;
    use geos_rs::geom::GeometryFactory;
    use geos_rs::io::WKTReader;

    use super::*;
    use crate::protocol::parse_request_line;

    #[test]
    fn encode_f64_handles_special_values_and_negative_zero() {
        assert_eq!(encode_f64(f64::NAN), JsonValue::String("NaN".to_owned()));
        assert_eq!(
            encode_f64(f64::INFINITY),
            JsonValue::String("Inf".to_owned())
        );
        assert_eq!(
            encode_f64(f64::NEG_INFINITY),
            JsonValue::String("-Inf".to_owned())
        );

        let neg_zero = encode_f64(-0.0);
        assert_eq!(neg_zero.to_json_string(), "0.0");
        assert!(!neg_zero.as_f64().unwrap().is_sign_negative());

        let pos_zero = encode_f64(0.0);
        assert_eq!(pos_zero.to_json_string(), "0.0");

        let finite = encode_f64(-12.5);
        assert_eq!(finite.to_json_string(), "-12.5");
    }

    #[test]
    fn sanitize_json_value_rewrites_nested_floats_and_preserves_ints() {
        let mut obj = JsonObject::new();
        obj.insert("nan", JsonValue::from(f64::NAN));
        obj.insert("inf", JsonValue::from(f64::INFINITY));
        obj.insert("ninf", JsonValue::from(f64::NEG_INFINITY));
        obj.insert("neg_zero", JsonValue::from(-0.0_f64));
        obj.insert("int_zero", JsonValue::from(0_i64));
        obj.insert(
            "arr",
            JsonValue::Array(vec![
                JsonValue::from(-0.0_f64),
                JsonValue::from(f64::INFINITY),
                JsonValue::from(3.25_f64),
            ]),
        );

        let sanitized = sanitize_json_value(JsonValue::Object(obj));
        assert_eq!(
            sanitized.to_json_string(),
            r#"{"nan":"NaN","inf":"Inf","ninf":"-Inf","neg_zero":0.0,"int_zero":0,"arr":[0.0,"Inf",3.25]}"#
        );
    }

    #[test]
    fn encode_f64_array_encodes_all_elements() {
        let arr = encode_f64_array(&[-0.0, 1.5, f64::NAN, f64::INFINITY, f64::NEG_INFINITY]);
        assert_eq!(arr.to_json_string(), r#"[0.0,1.5,"NaN","Inf","-Inf"]"#);
    }

    #[test]
    fn normalization_rules_match_geos_oracle_v1_contract() {
        let empty = JsonObject::new();
        let non_normalizing = [
            "normalize",
            "reverse",
            "orient_polygons",
            "transform_xy",
            "transform_xyz",
            "line_substring",
            "curve_to_line",
            "line_to_curve",
            "maximum_inscribed_circle",
            "largest_empty_circle",
            "shared_paths",
            "coverage_clean",
            "coverage_simplify_vw",
        ];
        for op in non_normalizing {
            assert!(
                !should_normalize_output(op, &empty),
                "expected `{op}` NOT to normalize"
            );
        }

        // voronoi_diagram normalizes unless preserveOrder=true
        assert!(should_normalize_output("voronoi_diagram", &empty));
        let mut preserve_false = JsonObject::new();
        preserve_false.insert("preserveOrder", JsonValue::Bool(false));
        assert!(should_normalize_output("voronoi_diagram", &preserve_false));
        let mut preserve_true = JsonObject::new();
        preserve_true.insert("preserveOrder", JsonValue::Bool(true));
        assert!(!should_normalize_output("voronoi_diagram", &preserve_true));

        // Standard ops normalize
        for op in [
            "buffer",
            "intersection",
            "union",
            "difference",
            "convexhull",
            "delaunay_triangulation",
            "make_valid_params",
        ] {
            assert!(
                should_normalize_output(op, &empty),
                "expected `{op}` to normalize"
            );
        }
    }

    #[test]
    fn format_output_wkt_respects_normalization_and_dimensions() {
        let reader = WKTReader::new();
        // LineString oriented backwards from canonical form
        let ls = reader.read("LINESTRING (2 2, 0 0)").unwrap();
        let empty = JsonObject::new();
        assert_eq!(
            format_output_wkt(&ls, "union", &empty),
            "LINESTRING (0 0, 2 2)"
        );
        assert_eq!(
            format_output_wkt(&ls, "reverse", &empty),
            "LINESTRING (2 2, 0 0)"
        );

        // 4D ZM coordinates preserved with outputDim=4, trim=true, roundingPrecision=16
        let pt_zm = reader.read("POINT ZM (1.5000 -0.0 3.25 4.0)").unwrap();
        assert_eq!(
            format_output_wkt(&pt_zm, "envelope", &empty),
            "POINT ZM (1.5 0 3.25 4)"
        );
    }

    #[test]
    fn check_output_valid_handles_valid_invalid_and_curved_geometries() {
        let reader = WKTReader::new();
        let valid_poly = reader
            .read("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))")
            .unwrap();
        assert!(check_output_valid(&valid_poly));

        // Self-intersecting bowtie polygon
        let invalid_poly = reader
            .read("POLYGON ((0 0, 10 10, 10 0, 0 10, 0 0))")
            .unwrap();
        assert!(!check_output_valid(&invalid_poly));

        // Curved geometries must report true
        let curved_cases = [
            "CIRCULARSTRING (0 0, 1 1, 2 0)",
            "COMPOUNDCURVE (CIRCULARSTRING (0 0, 1 1, 2 0), (2 0, 4 0))",
            "CURVEPOLYGON (CIRCULARSTRING (0 0, 4 0, 4 4, 0 4, 0 0))",
            "MULTICURVE (CIRCULARSTRING (0 0, 1 1, 2 0))",
            "MULTISURFACE (CURVEPOLYGON (CIRCULARSTRING (0 0, 4 0, 4 4, 0 4, 0 0)))",
            "GEOMETRYCOLLECTION (POINT (1 2), CIRCULARSTRING (0 0, 1 1, 2 0))",
        ];
        for wkt in curved_cases {
            let g = reader.read(wkt).unwrap();
            assert!(
                check_output_valid(&g),
                "expected curved geometry `{wkt}` to report outputValid=true"
            );
        }

        // Non-finite coordinate fails IsValidOp
        let gf = GeometryFactory::new();
        let bad_pt: Geometry = gf.create_point_xy(CoordinateXY::new(f64::NAN, 1.0)).into();
        assert!(!check_output_valid(&bad_pt));
    }

    #[test]
    fn geometry_response_attaches_output_valid_only_when_requested() {
        let reader = WKTReader::new();
        let valid_poly = reader
            .read("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))")
            .unwrap();
        let invalid_poly = reader
            .read("POLYGON ((0 0, 10 10, 10 0, 0 10, 0 0))")
            .unwrap();

        let req_no_check = parse_request_line(r#"{"id":"1","op":"union"}"#).unwrap();
        let resp1 = geometry_response(&req_no_check, &valid_poly).to_json_value();
        assert!(resp1.get("outputValid").is_none());
        assert_eq!(
            resp1.get("kind").and_then(JsonValue::as_str),
            Some("geometry")
        );

        let req_check =
            parse_request_line(r#"{"id":"2","op":"union","checkValidOutput":true}"#).unwrap();
        let resp2 = geometry_response(&req_check, &valid_poly).to_json_value();
        assert_eq!(
            resp2.get("outputValid").and_then(JsonValue::as_bool),
            Some(true)
        );
        let resp3 = geometry_response(&req_check, &invalid_poly).to_json_value();
        assert_eq!(
            resp3.get("outputValid").and_then(JsonValue::as_bool),
            Some(false)
        );
    }
}
