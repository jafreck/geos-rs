//! C-API I/O, geometry inspection, transformation, equality/distance predicate, curve
//! conversion, and coordinate-level predicate operations (21 ops):
//!
//! `wkt_roundtrip`, `wkb_roundtrip`, `geojson_roundtrip`, `geom_info`, `envelope`,
//! `normalize`, `reverse`, `orient_polygons`, `extract_unique_points`,
//! `remove_repeated_points`, `transform_xy`, `transform_xyz`, `equals_exact`,
//! `equals_identical`, `distance_within`, `create_rectangle`, `geom_get_precision`,
//! `curve_to_line`, `line_to_curve`, `orientation_index`, `segment_intersection`.

use geos_rs::core::{GeosError, GeosResult};
use geos_rs::io::json::{parse_json, JsonObject, JsonValue};
use geos_rs::{
    self, byte_order_from_i32, wkb_flavor_from_i32, ByteOrder, CurveToLineParams,
    LineToCurveParams, WkbFlavor,
};

use crate::format::{encode_f64, encode_f64_array, geometry_response};
use crate::helpers::{
    geojson_roundtrip_with_factory, geom_info, wkb_roundtrip_with_factory, GeoJsonRoundtripOptions,
    WkbRoundtripOptions, WktRoundtripOptions,
};
use crate::protocol::{InputFormat, Request, Response};

/// Dispatches an I/O or geometry-inspection/transform C-API operation if `req.op` matches.
pub fn try_execute(req: &Request) -> Option<GeosResult<Response>> {
    let res = match req.op.as_str() {
        "wkt_roundtrip" => op_wkt_roundtrip(req),
        "wkb_roundtrip" => op_wkb_roundtrip(req),
        "geojson_roundtrip" => op_geojson_roundtrip(req),
        "geom_info" => op_geom_info(req),
        "envelope" => op_envelope(req),
        "normalize" => op_normalize(req),
        "reverse" => op_reverse(req),
        "orient_polygons" => op_orient_polygons(req),
        "extract_unique_points" => op_extract_unique_points(req),
        "remove_repeated_points" => op_remove_repeated_points(req),
        "transform_xy" => op_transform_xy(req),
        "transform_xyz" => op_transform_xyz(req),
        "equals_exact" => op_equals_exact(req),
        "equals_identical" => op_equals_identical(req),
        "distance_within" => op_distance_within(req),
        "create_rectangle" => op_create_rectangle(req),
        "geom_get_precision" => op_geom_get_precision(req),
        "curve_to_line" => op_curve_to_line(req),
        "line_to_curve" => op_line_to_curve(req),
        "orientation_index" => op_orientation_index(req),
        "segment_intersection" => op_segment_intersection(req),
        _ => return None,
    };
    Some(res)
}

fn parse_optional_output_dim(req: &Request, max_dim: i32) -> GeosResult<Option<u8>> {
    match req.param_i32("outputDim")? {
        None => Ok(None),
        Some(dim) if (2..=max_dim).contains(&dim) => Ok(Some(dim as u8)),
        Some(dim) => Err(GeosError::illegal_argument(format!(
            "param `outputDim` must be between 2 and {max_dim} (got {dim})"
        ))),
    }
}

fn parse_optional_byte_order(req: &Request) -> GeosResult<Option<ByteOrder>> {
    match req.param("byteOrder") {
        None | Some(JsonValue::Null) => Ok(None),
        Some(JsonValue::String(s)) => {
            if s.eq_ignore_ascii_case("xdr") || s.eq_ignore_ascii_case("big") {
                Ok(Some(ByteOrder::BigEndian))
            } else if s.eq_ignore_ascii_case("ndr") || s.eq_ignore_ascii_case("little") {
                Ok(Some(ByteOrder::LittleEndian))
            } else {
                Err(GeosError::illegal_argument(format!(
                    "unsupported param `byteOrder` `{s}` (expected 0/XDR or 1/NDR)"
                )))
            }
        }
        Some(v) => {
            let code = v.as_i64().ok_or_else(|| {
                GeosError::illegal_argument("param `byteOrder` must be an integer (0 or 1)")
            })?;
            let code_i32 = i32::try_from(code)
                .map_err(|_| GeosError::illegal_argument("param `byteOrder` out of range"))?;
            Ok(Some(byte_order_from_i32(code_i32)?))
        }
    }
}

fn parse_optional_wkb_flavor(req: &Request) -> GeosResult<Option<WkbFlavor>> {
    match req.param("flavor") {
        None | Some(JsonValue::Null) => Ok(None),
        Some(JsonValue::String(s)) => {
            if s.eq_ignore_ascii_case("extended") {
                Ok(Some(WkbFlavor::Extended))
            } else if s.eq_ignore_ascii_case("iso") {
                Ok(Some(WkbFlavor::Iso))
            } else {
                Err(GeosError::illegal_argument(format!(
                    "unsupported param `flavor` `{s}` (expected 1/extended or 2/iso)"
                )))
            }
        }
        Some(v) => {
            let code = v.as_i64().ok_or_else(|| {
                GeosError::illegal_argument("param `flavor` must be an integer (1 or 2)")
            })?;
            let code_i32 = i32::try_from(code)
                .map_err(|_| GeosError::illegal_argument("param `flavor` out of range"))?;
            Ok(Some(wkb_flavor_from_i32(code_i32)?))
        }
    }
}

fn op_wkt_roundtrip(req: &Request) -> GeosResult<Response> {
    let raw_a = req.require_a()?;
    let fix_structure = req.param_bool_or("fixStructure", false)?;
    let output_dim = parse_optional_output_dim(req, 4)?;
    let old_3d = req.param_bool("old3d")?;
    let rounding_precision = req.param_i32("roundingPrecision")?;
    let trim = req.param_bool("trim")?;

    let opts = WktRoundtripOptions {
        fix_structure,
        output_dim,
        old_3d,
        rounding_precision,
        trim,
    };

    let geom = match req.format_a {
        InputFormat::Auto | InputFormat::Wkt => {
            opts.build_reader(req.geometry_factory()).read(raw_a)?
        }
        InputFormat::HexWkb | InputFormat::GeoJson => req.parse_geom_a()?,
    };
    let writer = opts.build_writer()?;
    let out = writer.write(&geom);
    Ok(Response::string(req.id.clone(), out))
}

fn op_wkb_roundtrip(req: &Request) -> GeosResult<Response> {
    let raw_a = req.require_a()?;
    let fix_structure = req.param_bool_or("fixStructure", false)?;
    let srid = req.param_i32("srid")?;
    let byte_order = parse_optional_byte_order(req)?;
    let flavor = parse_optional_wkb_flavor(req)?;
    let include_srid = req.param_bool("includeSrid")?;
    let output_dim = parse_optional_output_dim(req, 4)?;

    let opts = WkbRoundtripOptions {
        fix_structure,
        srid,
        byte_order,
        flavor,
        include_srid,
        output_dim,
    };

    let factory = req.geometry_factory();
    let is_hex_input = matches!(req.format_a, InputFormat::HexWkb)
        || (matches!(req.format_a, InputFormat::Auto) && raw_a.trim_start().starts_with('0'));

    let geom = if is_hex_input {
        opts.build_reader(factory).read_hex(raw_a.trim())?
    } else {
        req.parse_geom_a()?
    };

    let res = wkb_roundtrip_with_factory(&geom, factory, &opts)?;

    let mut obj = JsonObject::with_capacity(6);
    obj.insert("hexwkb", JsonValue::String(res.hexwkb));
    obj.insert("srid", JsonValue::from(i64::from(res.srid)));
    obj.insert("hasZ", JsonValue::Bool(res.has_z));
    obj.insert("hasM", JsonValue::Bool(res.has_m));
    obj.insert("coordDim", JsonValue::from(i64::from(res.coord_dim)));
    obj.insert("wkt", JsonValue::String(res.wkt));
    Ok(Response::json(req.id.clone(), JsonValue::Object(obj)))
}

fn op_geojson_roundtrip(req: &Request) -> GeosResult<Response> {
    let geom = req.parse_geom_a()?;
    let output_dim = parse_optional_output_dim(req, 3)?;
    let indent = req.param_i32_or("indent", -1)?;

    let opts = GeoJsonRoundtripOptions { output_dim, indent };

    let res = geojson_roundtrip_with_factory(&geom, req.geometry_factory(), &opts)?;
    let parsed_geojson = parse_json(&res.geojson)?;

    let mut obj = JsonObject::with_capacity(3);
    obj.insert("geojson", parsed_geojson);
    obj.insert("wkt", JsonValue::String(res.wkt));
    if indent >= 0 {
        obj.insert("raw", JsonValue::String(res.geojson));
    }
    Ok(Response::json(req.id.clone(), JsonValue::Object(obj)))
}

fn op_geom_info(req: &Request) -> GeosResult<Response> {
    let geom = req.parse_geom_a()?;
    let srid_a = req.param_i32("sridA")?;
    let info = geom_info(&geom, srid_a);

    let mut obj = JsonObject::with_capacity(17);
    obj.insert("typeId", JsonValue::from(i64::from(info.type_id.as_i32())));
    obj.insert("typeName", JsonValue::String(info.type_name.to_owned()));
    obj.insert("dim", JsonValue::from(i64::from(info.dim)));
    obj.insert("coordDim", JsonValue::from(i64::from(info.coord_dim)));
    obj.insert("hasZ", JsonValue::Bool(info.has_z));
    obj.insert("hasM", JsonValue::Bool(info.has_m));
    obj.insert("isEmpty", JsonValue::Bool(info.is_empty));
    obj.insert("numCoords", JsonValue::from(info.num_coords as u64));
    obj.insert("numGeometries", JsonValue::from(info.num_geometries as u64));
    obj.insert("srid", JsonValue::from(i64::from(info.srid)));
    obj.insert("area", encode_f64(info.area));
    obj.insert("length", encode_f64(info.length));
    obj.insert(
        "extent",
        match info.extent {
            Some(ext) => encode_f64_array(&ext),
            None => JsonValue::Null,
        },
    );
    if let Some(v) = info.is_closed {
        obj.insert("isClosed", JsonValue::Bool(v));
    }
    if let Some(v) = info.is_ring {
        obj.insert("isRing", JsonValue::Bool(v));
    }
    if let Some(v) = info.is_ccw {
        obj.insert("isCcw", JsonValue::Bool(v));
    }
    if let Some(v) = info.num_interior_rings {
        obj.insert("numInteriorRings", JsonValue::from(v as u64));
    }
    Ok(Response::json(req.id.clone(), JsonValue::Object(obj)))
}

fn op_envelope(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let out = geos_rs::envelope(&a);
    Ok(geometry_response(req, &out))
}

fn op_normalize(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let out = geos_rs::normalized(&a);
    Ok(geometry_response(req, &out))
}

fn op_reverse(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let out = geos_rs::reverse(&a);
    Ok(geometry_response(req, &out))
}

fn op_orient_polygons(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let exterior_cw = req.param_bool_or("exteriorCw", false)?;
    let out = geos_rs::oriented_polygons(&a, exterior_cw)?;
    Ok(geometry_response(req, &out))
}

fn op_extract_unique_points(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let out = geos_rs::extract_unique_points(&a);
    Ok(geometry_response(req, &out))
}

fn op_remove_repeated_points(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let tolerance = req.param_f64_or("tolerance", 0.0)?;
    let out = geos_rs::remove_repeated_points(&a, tolerance)?;
    Ok(geometry_response(req, &out))
}

fn op_transform_xy(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let ax = req.param_f64_or("ax", 1.0)?;
    let bx = req.param_f64_or("bx", 0.0)?;
    let cy = req.param_f64_or("cy", 1.0)?;
    let dy = req.param_f64_or("dy", 0.0)?;
    let out = geos_rs::transform_xy(&a, |x, y| {
        *x = ax * *x + bx;
        *y = cy * *y + dy;
        Ok(())
    })?;
    Ok(geometry_response(req, &out))
}

fn op_transform_xyz(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let ax = req.param_f64_or("ax", 1.0)?;
    let bx = req.param_f64_or("bx", 0.0)?;
    let cy = req.param_f64_or("cy", 1.0)?;
    let dy = req.param_f64_or("dy", 0.0)?;
    let ez = req.param_f64_or("ez", 1.0)?;
    let fz = req.param_f64_or("fz", 0.0)?;
    let out = geos_rs::transform_xyz(&a, |x, y, z| {
        *x = ax * *x + bx;
        *y = cy * *y + dy;
        *z = ez * *z + fz;
        Ok(())
    })?;
    Ok(geometry_response(req, &out))
}

fn op_equals_exact(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let tolerance = req.param_f64_or("tolerance", 0.0)?;
    Ok(Response::bool(
        req.id.clone(),
        geos_rs::equals_exact(&a, &b, tolerance),
    ))
}

fn op_equals_identical(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    Ok(Response::bool(
        req.id.clone(),
        geos_rs::equals_identical(&a, &b),
    ))
}

fn op_distance_within(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let b = req.parse_geom_b()?;
    let dist = req.require_param_f64("distance")?;
    let res = geos_rs::distance_within(&a, &b, dist)?;
    Ok(Response::bool(req.id.clone(), res))
}

fn op_create_rectangle(req: &Request) -> GeosResult<Response> {
    let xmin = req.require_param_f64("xmin")?;
    let ymin = req.require_param_f64("ymin")?;
    let xmax = req.require_param_f64("xmax")?;
    let ymax = req.require_param_f64("ymax")?;
    let out =
        geos_rs::create_rectangle_with_factory(xmin, ymin, xmax, ymax, &req.geometry_factory());
    Ok(geometry_response(req, &out))
}

fn op_geom_get_precision(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let target = match req.param_f64("gridSize")? {
        Some(grid_size) => geos_rs::set_precision(&a, grid_size, 0)?,
        None => a,
    };
    let prec = geos_rs::geom_get_precision(&target);
    Ok(Response::number(req.id.clone(), prec))
}

fn op_curve_to_line(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let mut params = CurveToLineParams::new();
    if let Some(step) = req.param_f64("maxStepDegrees")? {
        params.set_max_step_degrees(step)?;
    }
    if let Some(dev) = req.param_f64("maxDeviation")? {
        params.set_max_deviation(dev)?;
    }
    let out = geos_rs::curve_to_line(&a, &params)?;
    Ok(geometry_response(req, &out))
}

fn op_line_to_curve(req: &Request) -> GeosResult<Response> {
    let a = req.parse_geom_a()?;
    let mut params = LineToCurveParams::new();
    if let Some(tol) = req.param_f64("radiusTolerance")? {
        params.set_radius_tolerance(tol)?;
    }
    if let Some(step) = req.param_f64("maxStepDegrees")? {
        params.set_max_step_degrees(step)?;
    }
    if let Some(diff) = req
        .param_f64("maxAngleDifference")?
        .or(req.param_f64("maxAngleDifferenceDegrees")?)
    {
        params.set_max_angle_difference_degrees(diff)?;
    }
    let out = geos_rs::line_to_curve(&a, &params)?;
    Ok(geometry_response(req, &out))
}

fn op_orientation_index(req: &Request) -> GeosResult<Response> {
    let ax = req.require_param_f64("ax")?;
    let ay = req.require_param_f64("ay")?;
    let bx = req.require_param_f64("bx")?;
    let by = req.require_param_f64("by")?;
    let px = req.require_param_f64("px")?;
    let py = req.require_param_f64("py")?;
    let idx = geos_rs::orientation_index(ax, ay, bx, by, px, py)?;
    Ok(Response::int(req.id.clone(), i64::from(idx)))
}

fn op_segment_intersection(req: &Request) -> GeosResult<Response> {
    let ax0 = req.require_param_f64("ax0")?;
    let ay0 = req.require_param_f64("ay0")?;
    let ax1 = req.require_param_f64("ax1")?;
    let ay1 = req.require_param_f64("ay1")?;
    let bx0 = req.require_param_f64("bx0")?;
    let by0 = req.require_param_f64("by0")?;
    let bx1 = req.require_param_f64("bx1")?;
    let by1 = req.require_param_f64("by1")?;

    let mut obj = JsonObject::with_capacity(3);
    if let Some(pt) = geos_rs::segment_intersection(ax0, ay0, ax1, ay1, bx0, by0, bx1, by1) {
        obj.insert("intersects", JsonValue::Bool(true));
        obj.insert("x", encode_f64(pt.x));
        obj.insert("y", encode_f64(pt.y));
    } else {
        obj.insert("intersects", JsonValue::Bool(false));
    }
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
    fn io_roundtrips_wkt_wkb_and_geojson() {
        // WKT roundtrip with fixStructure, old3d, roundingPrecision, trim
        let r = exec(
            r#"{"id":"wkt1","op":"wkt_roundtrip","a":"POLYGON ((0 0, 4 0, 4 4, 0 4))","params":{"fixStructure":true,"roundingPrecision":2,"trim":false,"outputDim":2}}"#,
        );
        assert_eq!(r.get("ok").and_then(JsonValue::as_bool), Some(true));
        assert_eq!(r.get("kind").and_then(JsonValue::as_str), Some("string"));
        assert_eq!(
            r.get("value").and_then(JsonValue::as_str),
            Some("POLYGON ((0.00 0.00, 4.00 0.00, 4.00 4.00, 0.00 4.00, 0.00 0.00))")
        );

        let r_old3d = exec(
            r#"{"id":"wkt2","op":"wkt_roundtrip","a":"POINT ZM (1 2 3 4)","params":{"outputDim":3,"old3d":true,"trim":true}}"#,
        );
        assert_eq!(
            r_old3d.get("value").and_then(JsonValue::as_str),
            Some("POINT (1 2 3)")
        );

        // Invalid outputDim fails cleanly
        let r_bad = exec(
            r#"{"id":"wkt3","op":"wkt_roundtrip","a":"POINT (1 2)","params":{"outputDim":5}}"#,
        );
        assert_eq!(r_bad.get("ok").and_then(JsonValue::as_bool), Some(false));

        // WKB roundtrip with SRID, NDR, Extended, 4D ZM
        let r_wkb = exec(
            r#"{"id":"wkb1","op":"wkb_roundtrip","a":"POINT ZM (1.5 2.5 3.5 4.5)","params":{"srid":4326,"byteOrder":1,"flavor":1,"includeSrid":true,"outputDim":4}}"#,
        );
        assert_eq!(r_wkb.get("ok").and_then(JsonValue::as_bool), Some(true));
        assert_eq!(r_wkb.get("kind").and_then(JsonValue::as_str), Some("json"));
        let v = r_wkb.get("value").unwrap();
        assert_eq!(v.get("srid").and_then(JsonValue::as_i64), Some(4326));
        assert_eq!(v.get("hasZ").and_then(JsonValue::as_bool), Some(true));
        assert_eq!(v.get("hasM").and_then(JsonValue::as_bool), Some(true));
        assert_eq!(v.get("coordDim").and_then(JsonValue::as_i64), Some(4));
        assert_eq!(
            v.get("wkt").and_then(JsonValue::as_str),
            Some("POINT ZM (1.5 2.5 3.5 4.5)")
        );
        let hex = v.get("hexwkb").and_then(JsonValue::as_str).unwrap();
        assert!(hex.starts_with("01"));

        // WKB roundtrip reading HEXWKB directly with ISO flavor and XDR byte order
        let r_wkb_iso = exec(&format!(
            r#"{{"id":"wkb2","op":"wkb_roundtrip","a":"{hex}","formatA":"auto","params":{{"byteOrder":0,"flavor":2,"outputDim":3}}}}"#
        ));
        let v2 = r_wkb_iso.get("value").unwrap();
        assert_eq!(v2.get("srid").and_then(JsonValue::as_i64), Some(0));
        assert_eq!(v2.get("hasZ").and_then(JsonValue::as_bool), Some(true));
        assert_eq!(v2.get("hasM").and_then(JsonValue::as_bool), Some(false));
        assert_eq!(v2.get("coordDim").and_then(JsonValue::as_i64), Some(3));
        assert!(v2
            .get("hexwkb")
            .and_then(JsonValue::as_str)
            .unwrap()
            .starts_with("00"));

        // WKB roundtrip for POINT EMPTY produces canonical quiet NaN (0x7ff8000000000000)
        let r_pt_empty = exec(
            r#"{"id":"wkb_empty","op":"wkb_roundtrip","a":"POINT EMPTY","params":{"byteOrder":0,"flavor":2}}"#,
        );
        let pe = r_pt_empty.get("value").unwrap();
        assert_eq!(
            pe.get("hexwkb").and_then(JsonValue::as_str),
            Some("00000000017FF80000000000007FF8000000000000")
        );
        assert_eq!(
            pe.get("wkt").and_then(JsonValue::as_str),
            Some("POINT EMPTY")
        );

        // GeoJSON roundtrip compact (no `raw`) vs indented (includes `raw`)
        let r_gj_compact =
            exec(r#"{"id":"gj1","op":"geojson_roundtrip","a":"POINT Z (10 20 30)"}"#);
        assert_eq!(
            r_gj_compact.get("ok").and_then(JsonValue::as_bool),
            Some(true)
        );
        let gjv = r_gj_compact.get("value").unwrap();
        assert!(gjv.get("raw").is_none());
        assert_eq!(
            gjv.get("wkt").and_then(JsonValue::as_str),
            Some("POINT Z (10 20 30)")
        );
        assert_eq!(
            gjv.get("geojson")
                .and_then(|g| g.get("type"))
                .and_then(JsonValue::as_str),
            Some("Point")
        );

        let r_gj_pretty = exec(
            r#"{"id":"gj2","op":"geojson_roundtrip","a":"POINT Z (10 20 30)","params":{"outputDim":2,"indent":2}}"#,
        );
        let gjv2 = r_gj_pretty.get("value").unwrap();
        assert!(gjv2
            .get("raw")
            .and_then(JsonValue::as_str)
            .unwrap()
            .contains('\n'));
        assert_eq!(
            gjv2.get("wkt").and_then(JsonValue::as_str),
            Some("POINT (10 20)")
        );
    }

    #[test]
    fn geom_info_transforms_predicates_curves_and_low_level_ops() {
        let info = exec(
            r#"{"id":"gi1","op":"geom_info","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0), (2 2, 2 4, 4 4, 4 2, 2 2))","params":{"sridA":4326}}"#,
        );
        let v = info.get("value").unwrap();
        assert_eq!(v.get("typeId").and_then(JsonValue::as_i64), Some(3));
        assert_eq!(
            v.get("typeName").and_then(JsonValue::as_str),
            Some("Polygon")
        );
        assert_eq!(v.get("dim").and_then(JsonValue::as_i64), Some(2));
        assert_eq!(v.get("coordDim").and_then(JsonValue::as_i64), Some(2));
        assert_eq!(v.get("srid").and_then(JsonValue::as_i64), Some(4326));
        assert_eq!(
            v.get("numInteriorRings").and_then(JsonValue::as_i64),
            Some(1)
        );
        assert!(v.get("isCcw").is_none());
        assert!(v.get("isClosed").is_none());
        assert!(v.get("isRing").is_none());

        // Empty point has null extent
        let empty_info = exec(r#"{"id":"gi2","op":"geom_info","a":"POINT EMPTY"}"#);
        assert!(empty_info
            .get("value")
            .unwrap()
            .get("extent")
            .unwrap()
            .is_null());

        // Closed CCW line string & open line string exercise curve branches (isClosed, isRing, isCcw)
        let ccw_ring =
            exec(r#"{"id":"gi3","op":"geom_info","a":"LINESTRING (0 0, 10 0, 10 10, 0 10, 0 0)"}"#);
        let v3 = ccw_ring.get("value").unwrap();
        assert_eq!(v3.get("isClosed").and_then(JsonValue::as_bool), Some(true));
        assert_eq!(v3.get("isRing").and_then(JsonValue::as_bool), Some(true));
        assert_eq!(v3.get("isCcw").and_then(JsonValue::as_bool), Some(true));

        let cw_ring =
            exec(r#"{"id":"gi4","op":"geom_info","a":"LINEARRING (0 0, 0 10, 10 10, 10 0, 0 0)"}"#);
        let v4 = cw_ring.get("value").unwrap();
        assert_eq!(v4.get("isClosed").and_then(JsonValue::as_bool), Some(true));
        assert_eq!(v4.get("isRing").and_then(JsonValue::as_bool), Some(true));
        assert_eq!(v4.get("isCcw").and_then(JsonValue::as_bool), Some(false));

        let open_line = exec(r#"{"id":"gi5","op":"geom_info","a":"LINESTRING (0 0, 5 5)"}"#);
        let v5 = open_line.get("value").unwrap();
        assert_eq!(v5.get("isClosed").and_then(JsonValue::as_bool), Some(false));
        assert_eq!(v5.get("isRing").and_then(JsonValue::as_bool), Some(false));
        assert!(v5.get("isCcw").is_none());

        // envelope, normalize, reverse, orient_polygons, extract_unique_points, remove_repeated_points
        let env = exec(r#"{"id":"e1","op":"envelope","a":"LINESTRING (0 0, 3 4)"}"#);
        assert_eq!(
            env.get("wkt").and_then(JsonValue::as_str),
            Some("POLYGON ((0 0, 0 4, 3 4, 3 0, 0 0))")
        );

        let rev = exec(r#"{"id":"r1","op":"reverse","a":"LINESTRING (0 0, 1 2, 3 4)"}"#);
        assert_eq!(
            rev.get("wkt").and_then(JsonValue::as_str),
            Some("LINESTRING (3 4, 1 2, 0 0)")
        );

        let norm = exec(r#"{"id":"n1","op":"normalize","a":"LINESTRING (3 4, 1 2, 0 0)"}"#);
        assert_eq!(
            norm.get("wkt").and_then(JsonValue::as_str),
            Some("LINESTRING (0 0, 1 2, 3 4)")
        );

        let orient = exec(
            r#"{"id":"o1","op":"orient_polygons","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","params":{"exteriorCw":true}}"#,
        );
        assert_eq!(
            orient.get("wkt").and_then(JsonValue::as_str),
            Some("POLYGON ((0 0, 0 10, 10 10, 10 0, 0 0))")
        );

        let uniq = exec(
            r#"{"id":"u1","op":"extract_unique_points","a":"POLYGON ((0 0, 4 0, 4 4, 0 4, 0 0))"}"#,
        );
        assert_eq!(uniq.get("ok").and_then(JsonValue::as_bool), Some(true));
        assert!(uniq
            .get("wkt")
            .and_then(JsonValue::as_str)
            .unwrap()
            .starts_with("MULTIPOINT"));

        let dedup = exec(
            r#"{"id":"d1","op":"remove_repeated_points","a":"LINESTRING (0 0, 0 0, 1 0, 1.05 0, 5 0)","params":{"tolerance":0.1}}"#,
        );
        assert_eq!(
            dedup.get("wkt").and_then(JsonValue::as_str),
            Some("LINESTRING (0 0, 1 0, 5 0)")
        );

        // transform_xy & transform_xyz preserve order (not normalized)
        let txy = exec(
            r#"{"id":"t1","op":"transform_xy","a":"LINESTRING (2 3, 0 0)","params":{"ax":2,"bx":10,"cy":3,"dy":-1}}"#,
        );
        assert_eq!(
            txy.get("wkt").and_then(JsonValue::as_str),
            Some("LINESTRING (14 8, 10 -1)")
        );

        let txyz = exec(
            r#"{"id":"t2","op":"transform_xyz","a":"POINT ZM (2 3 4 99)","params":{"ax":2,"bx":1,"cy":3,"dy":2,"ez":10,"fz":5}}"#,
        );
        assert_eq!(
            txyz.get("wkt").and_then(JsonValue::as_str),
            Some("POINT ZM (5 11 45 99)")
        );

        // equals_exact, equals_identical, distance_within, create_rectangle, geom_get_precision
        let eq_ex = exec(
            r#"{"id":"eq1","op":"equals_exact","a":"POINT (1 2)","b":"POINT (1.005 2)","params":{"tolerance":0.01}}"#,
        );
        assert_eq!(eq_ex.get("value").and_then(JsonValue::as_bool), Some(true));

        let eq_id = exec(
            r#"{"id":"eq2","op":"equals_identical","a":"POINT Z (1 2 3)","b":"POINT Z (1 2 3)"}"#,
        );
        assert_eq!(eq_id.get("value").and_then(JsonValue::as_bool), Some(true));

        let dw = exec(
            r#"{"id":"dw1","op":"distance_within","a":"POINT (0 0)","b":"POINT (3 4)","params":{"distance":5.0}}"#,
        );
        assert_eq!(dw.get("value").and_then(JsonValue::as_bool), Some(true));

        let rect = exec(
            r#"{"id":"rc1","op":"create_rectangle","params":{"xmin":1,"ymin":2,"xmax":5,"ymax":6},"checkValidOutput":true}"#,
        );
        assert_eq!(
            rect.get("outputValid").and_then(JsonValue::as_bool),
            Some(true)
        );
        assert_eq!(
            rect.get("wkt").and_then(JsonValue::as_str),
            Some("POLYGON ((1 2, 1 6, 5 6, 5 2, 1 2))")
        );

        let gp = exec(
            r#"{"id":"gp1","op":"geom_get_precision","a":"POINT (1.23 4.56)","params":{"gridSize":0.25}}"#,
        );
        assert_eq!(gp.get("kind").and_then(JsonValue::as_str), Some("number"));
        assert!((gp.get("value").and_then(JsonValue::as_f64).unwrap() - 0.25).abs() < 1e-12);

        // curve_to_line & line_to_curve
        let ctl = exec(
            r#"{"id":"c1","op":"curve_to_line","a":"CIRCULARSTRING (1 0, 0 1, -1 0)","params":{"maxStepDegrees":10},"checkValidOutput":true}"#,
        );
        assert_eq!(ctl.get("ok").and_then(JsonValue::as_bool), Some(true));
        let lin_wkt = ctl.get("wkt").and_then(JsonValue::as_str).unwrap();
        assert!(lin_wkt.starts_with("LINESTRING"));

        let ltc = exec(&format!(
            r#"{{"id":"c2","op":"line_to_curve","a":"{lin_wkt}","checkValidOutput":true}}"#
        ));
        assert_eq!(ltc.get("ok").and_then(JsonValue::as_bool), Some(true));
        assert_eq!(
            ltc.get("outputValid").and_then(JsonValue::as_bool),
            Some(true)
        );
        assert!(ltc
            .get("wkt")
            .and_then(JsonValue::as_str)
            .unwrap()
            .starts_with("CIRCULARSTRING"));

        // orientation_index & segment_intersection
        let oi = exec(
            r#"{"id":"oi1","op":"orientation_index","params":{"ax":0,"ay":0,"bx":1,"by":1,"px":0,"py":1}}"#,
        );
        assert_eq!(oi.get("value").and_then(JsonValue::as_i64), Some(1));

        let si_hit = exec(
            r#"{"id":"si1","op":"segment_intersection","params":{"ax0":0,"ay0":0,"ax1":2,"ay1":2,"bx0":0,"by0":2,"bx1":2,"by1":0}}"#,
        );
        let siv = si_hit.get("value").unwrap();
        assert_eq!(
            siv.get("intersects").and_then(JsonValue::as_bool),
            Some(true)
        );
        assert_eq!(siv.get("x").and_then(JsonValue::as_f64), Some(1.0));
        assert_eq!(siv.get("y").and_then(JsonValue::as_f64), Some(1.0));

        let si_miss = exec(
            r#"{"id":"si2","op":"segment_intersection","params":{"ax0":0,"ay0":0,"ax1":1,"ay1":0,"bx0":0,"by0":1,"bx1":1,"by1":1}}"#,
        );
        let sim = si_miss.get("value").unwrap();
        assert_eq!(
            sim.get("intersects").and_then(JsonValue::as_bool),
            Some(false)
        );
        assert!(sim.get("x").is_none());
        assert!(sim.get("y").is_none());
    }
}
