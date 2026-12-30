//! NDJSON request/response codecs, `formatA`/`formatB` auto-detection, precision model
//! parsing, and typed parameter extraction for the `geos-oracle-v1` wire protocol.

use std::fmt;

use geos_rs::coord::{PrecisionModel, PrecisionModelType};
use geos_rs::geom::{Geometry, GeometryFactory};
use geos_rs::io::{GeoJsonReader, WkbReader, WktReader};
use geos_rs::{GeosError, GeosResult};

use crate::format::{encode_f64, encode_f64_array, sanitize_json_value};
use crate::json::{parse_json, JsonNumber, JsonObject, JsonValue};

/// Input serialization format selector for `geos-oracle-v1` requests.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum InputFormat {
    /// Automatic detection: leading `'0'` (after trimming whitespace) is parsed as HEXWKB;
    /// otherwise parsed as WKT.
    #[default]
    Auto,
    /// Well-Known Text (WKT).
    Wkt,
    /// Hexadecimal Well-Known Binary (HEXWKB).
    HexWkb,
    /// RFC 7946 GeoJSON (Geometry, Feature, or FeatureCollection).
    GeoJson,
}

/// Protocol version identifier reported by `--version`.
pub const ORACLE_PROTOCOL_VERSION: &str = "geos-oracle-v1";

/// Parsed `geos-oracle-v1` NDJSON request.
#[derive(Debug, Clone)]
#[allow(dead_code)] // Fields are consumed by xmltester_ops, capi_ops, and dispatch modules.
pub struct Request {
    /// Request identifier echoed verbatim in the response (`null` if absent).
    pub id: JsonValue,
    /// Operation name (XMLTester or C-API op).
    pub op: String,
    /// Optional primary geometry payload (`a`).
    pub a: Option<String>,
    /// Optional secondary geometry payload (`b`).
    pub b: Option<String>,
    /// Optional list of WKT/geometry strings (`geoms`).
    pub geoms: Option<Vec<String>>,
    /// Input format for `a` (`auto`, `wkt`, `hexwkb`, `geojson`).
    pub format_a: InputFormat,
    /// Input format for `b` (`auto`, `wkt`, `hexwkb`, `geojson`).
    pub format_b: InputFormat,
    /// Optional explicit precision model (`FLOATING`, `FLOATING_SINGLE`, `FIXED`).
    pub precision: Option<PrecisionModel>,
    /// Whether XMLTester predicate operations should run through `PreparedGeometry`.
    pub prepared: bool,
    /// Whether `outputValid` should be computed and attached to geometry/area-test results.
    pub check_valid_output: bool,
    /// Operation-specific parameters object (empty if omitted or `null`).
    pub params: JsonObject,
}

/// Error returned while parsing an NDJSON request line, preserving `id` whenever it could
/// be extracted from the incoming JSON object.
#[derive(Debug, Clone)]
pub struct RequestParseError {
    /// Extracted request `id` if present, otherwise [`JsonValue::Null`].
    pub id: JsonValue,
    /// Human-readable error message.
    pub message: String,
}

impl RequestParseError {
    /// Creates a new parse error with the given `id` and message.
    #[inline]
    pub fn new(id: JsonValue, message: impl Into<String>) -> Self {
        Self {
            id,
            message: message.into(),
        }
    }

    /// Converts this parse error into a `geos-oracle-v1` error [`Response`].
    #[inline]
    pub fn into_response(self) -> Response {
        Response::error(self.id, self.message)
    }
}

impl fmt::Display for RequestParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.message)
    }
}

/// Parses an input format name (`auto`, `wkt`, `hexwkb`, `geojson`, ASCII case-insensitive).
pub fn parse_input_format(s: &str) -> GeosResult<InputFormat> {
    if s.eq_ignore_ascii_case("auto") {
        Ok(InputFormat::Auto)
    } else if s.eq_ignore_ascii_case("wkt") {
        Ok(InputFormat::Wkt)
    } else if s.eq_ignore_ascii_case("hexwkb") {
        Ok(InputFormat::HexWkb)
    } else if s.eq_ignore_ascii_case("geojson") {
        Ok(InputFormat::GeoJson)
    } else {
        Err(GeosError::illegal_argument(format!(
            "unsupported input format `{s}` (expected auto, wkt, hexwkb, or geojson)"
        )))
    }
}

/// Parses a `precision` JSON object (`{type: FLOATING|FLOATING_SINGLE|FIXED, scale?, offsetX?, offsetY?}`)
/// into a [`PrecisionModel`].
pub fn parse_precision_model(val: &JsonValue) -> GeosResult<PrecisionModel> {
    let obj = val
        .as_object()
        .ok_or_else(|| GeosError::illegal_argument("`precision` must be a JSON object"))?;

    let type_str = match obj.get("type") {
        None | Some(JsonValue::Null) => None,
        Some(JsonValue::String(s)) => Some(s.as_str()),
        Some(_) => {
            return Err(GeosError::illegal_argument(
                "`precision.type` must be a string",
            ));
        }
    };

    let scale = parse_optional_f64_field(obj, "scale", "precision.scale")?;
    let offset_x = parse_optional_f64_field(obj, "offsetX", "precision.offsetX")?
        .or(parse_optional_f64_field(
            obj,
            "offsetx",
            "precision.offsetx",
        )?)
        .unwrap_or(0.0);
    let offset_y = parse_optional_f64_field(obj, "offsetY", "precision.offsetY")?
        .or(parse_optional_f64_field(
            obj,
            "offsety",
            "precision.offsety",
        )?)
        .unwrap_or(0.0);

    match type_str {
        Some(t) if t.eq_ignore_ascii_case("FLOATING") => Ok(PrecisionModel::floating()),
        Some(t) if t.eq_ignore_ascii_case("FLOATING_SINGLE") => {
            Ok(PrecisionModel::floating_single())
        }
        Some(t) if t.eq_ignore_ascii_case("FIXED") => match scale {
            Some(s) => Ok(PrecisionModel::fixed_with_offsets(s, offset_x, offset_y)),
            None => Ok(PrecisionModel::from_type(PrecisionModelType::Fixed)),
        },
        Some(other) => Err(GeosError::illegal_argument(format!(
            "unsupported precision.type `{other}` (expected FLOATING, FLOATING_SINGLE, or FIXED)"
        ))),
        None => match scale {
            Some(s) => Ok(PrecisionModel::fixed_with_offsets(s, offset_x, offset_y)),
            None => Ok(PrecisionModel::floating()),
        },
    }
}

fn parse_optional_f64_field(obj: &JsonObject, key: &str, label: &str) -> GeosResult<Option<f64>> {
    match obj.get(key) {
        None | Some(JsonValue::Null) => Ok(None),
        Some(v) => {
            let n = json_to_f64(v).ok_or_else(|| {
                GeosError::illegal_argument(format!("`{label}` must be a finite number"))
            })?;
            if !n.is_finite() {
                return Err(GeosError::illegal_argument(format!(
                    "`{label}` must be a finite number"
                )));
            }
            Ok(Some(n))
        }
    }
}

/// Parses a geometry string according to `format` and `factory`.
///
/// Under [`InputFormat::Auto`], leading `'0'` (after leading whitespace) selects HEXWKB;
/// any other leading character selects WKT.
#[allow(dead_code)] // Used by xmltester_ops and capi_ops modules.
pub fn read_geometry_with_format(
    input: &str,
    format: InputFormat,
    factory: GeometryFactory,
) -> GeosResult<Geometry> {
    match format {
        InputFormat::Auto => {
            if input.trim_start().starts_with('0') {
                WkbReader::with_factory(factory).read_hex(input.trim())
            } else {
                WktReader::with_factory(factory).read(input)
            }
        }
        InputFormat::Wkt => WktReader::with_factory(factory).read(input),
        InputFormat::HexWkb => WkbReader::with_factory(factory).read_hex(input.trim()),
        InputFormat::GeoJson => GeoJsonReader::with_factory(factory).read(input),
    }
}

/// Parses a single NDJSON request line using `geos-io::json` (enforcing strict RFC 8259
/// JSON and nesting depth `<= 500`).
pub fn parse_request_line(line: &str) -> Result<Request, RequestParseError> {
    let mut value =
        parse_json(line).map_err(|e| RequestParseError::new(JsonValue::Null, e.to_string()))?;

    let JsonValue::Object(ref mut obj) = value else {
        return Err(RequestParseError::new(
            JsonValue::Null,
            "request must be a JSON object",
        ));
    };

    // Extract `id` first so any subsequent field validation error preserves it.
    let id = obj.remove("id").unwrap_or(JsonValue::Null);

    let op = match obj.remove("op") {
        Some(JsonValue::String(ref mut s)) if !s.is_empty() => std::mem::take(s),
        Some(JsonValue::String(_)) => {
            return Err(RequestParseError::new(id, "`op` must not be empty"));
        }
        Some(_) => {
            return Err(RequestParseError::new(id, "`op` must be a string"));
        }
        None => {
            return Err(RequestParseError::new(id, "missing required field `op`"));
        }
    };

    let a = extract_optional_string(obj, "a", &id)?;
    let b = extract_optional_string(obj, "b", &id)?;

    let geoms = match obj.remove("geoms") {
        None | Some(JsonValue::Null) => None,
        Some(JsonValue::Array(ref mut items)) => {
            let mut out = Vec::with_capacity(items.len());
            for (idx, item) in items.iter_mut().enumerate() {
                match item {
                    JsonValue::String(ref mut s) => out.push(std::mem::take(s)),
                    _ => {
                        return Err(RequestParseError::new(
                            id,
                            format!("`geoms[{idx}]` must be a string"),
                        ));
                    }
                }
            }
            Some(out)
        }
        Some(_) => {
            return Err(RequestParseError::new(
                id,
                "`geoms` must be an array of strings",
            ));
        }
    };

    let format_a = match extract_optional_string(obj, "formatA", &id)? {
        Some(s) => {
            parse_input_format(&s).map_err(|e| RequestParseError::new(id.clone(), e.to_string()))?
        }
        None => InputFormat::Auto,
    };

    let format_b = match extract_optional_string(obj, "formatB", &id)? {
        Some(s) => {
            parse_input_format(&s).map_err(|e| RequestParseError::new(id.clone(), e.to_string()))?
        }
        None => InputFormat::Auto,
    };

    let precision = match obj.remove("precision") {
        None | Some(JsonValue::Null) => None,
        Some(v) => Some(
            parse_precision_model(&v)
                .map_err(|e| RequestParseError::new(id.clone(), e.to_string()))?,
        ),
    };

    let prepared = extract_optional_bool(obj, "prepared", &id)?.unwrap_or(false);
    let check_valid_output = extract_optional_bool(obj, "checkValidOutput", &id)?.unwrap_or(false);

    let params = match obj.remove("params") {
        None | Some(JsonValue::Null) => JsonObject::new(),
        Some(JsonValue::Object(ref mut map)) => std::mem::take(map),
        Some(_) => {
            return Err(RequestParseError::new(id, "`params` must be a JSON object"));
        }
    };

    Ok(Request {
        id,
        op,
        a,
        b,
        geoms,
        format_a,
        format_b,
        precision,
        prepared,
        check_valid_output,
        params,
    })
}

fn extract_optional_string(
    obj: &mut JsonObject,
    key: &str,
    id: &JsonValue,
) -> Result<Option<String>, RequestParseError> {
    match obj.remove(key) {
        None | Some(JsonValue::Null) => Ok(None),
        Some(JsonValue::String(ref mut s)) => Ok(Some(std::mem::take(s))),
        Some(_) => Err(RequestParseError::new(
            id.clone(),
            format!("`{key}` must be a string"),
        )),
    }
}

fn extract_optional_bool(
    obj: &mut JsonObject,
    key: &str,
    id: &JsonValue,
) -> Result<Option<bool>, RequestParseError> {
    match obj.remove(key) {
        None | Some(JsonValue::Null) => Ok(None),
        Some(JsonValue::Bool(b)) => Ok(Some(b)),
        Some(_) => Err(RequestParseError::new(
            id.clone(),
            format!("`{key}` must be a boolean"),
        )),
    }
}

/// Converts a JSON value to `f64`, accepting JSON numbers as well as `"NaN"`, `"Inf"`, `"-Inf"`.
fn json_to_f64(val: &JsonValue) -> Option<f64> {
    match val {
        JsonValue::Number(n) => Some(n.as_f64()),
        JsonValue::String(s) => match s.as_str() {
            "NaN" => Some(f64::NAN),
            "Inf" | "+Inf" | "Infinity" => Some(f64::INFINITY),
            "-Inf" | "-Infinity" => Some(f64::NEG_INFINITY),
            _ => None,
        },
        _ => None,
    }
}

#[allow(dead_code)] // Helper methods consumed by xmltester_ops, capi_ops, and dispatch modules.
impl Request {
    /// Returns the effective [`PrecisionModel`] for this request (defaults to `FLOATING`).
    #[inline]
    pub fn precision_model(&self) -> PrecisionModel {
        self.precision.unwrap_or_else(PrecisionModel::floating)
    }

    /// Returns a [`GeometryFactory`] configured with this request's [`PrecisionModel`].
    #[inline]
    pub fn geometry_factory(&self) -> GeometryFactory {
        GeometryFactory::with_precision_model(self.precision_model())
    }

    /// Returns the required raw string `a`, or an error if absent.
    pub fn require_a(&self) -> GeosResult<&str> {
        self.a
            .as_deref()
            .ok_or_else(|| GeosError::illegal_argument("missing required geometry field `a`"))
    }

    /// Returns the required raw string `b`, or an error if absent.
    pub fn require_b(&self) -> GeosResult<&str> {
        self.b
            .as_deref()
            .ok_or_else(|| GeosError::illegal_argument("missing required geometry field `b`"))
    }

    /// Returns the required `geoms` slice, or an error if absent.
    pub fn require_geoms(&self) -> GeosResult<&[String]> {
        self.geoms
            .as_deref()
            .ok_or_else(|| GeosError::illegal_argument("missing required field `geoms`"))
    }

    /// Parses an arbitrary geometry string using `format` and this request's [`GeometryFactory`].
    #[inline]
    pub fn parse_geometry_str(&self, text: &str, format: InputFormat) -> GeosResult<Geometry> {
        read_geometry_with_format(text, format, self.geometry_factory())
    }

    /// Parses required geometry `a` using `format_a` and this request's [`GeometryFactory`].
    pub fn parse_geom_a(&self) -> GeosResult<Geometry> {
        let raw = self.require_a()?;
        self.parse_geometry_str(raw, self.format_a)
    }

    /// Parses required geometry `b` using `format_b` and this request's [`GeometryFactory`].
    pub fn parse_geom_b(&self) -> GeosResult<Geometry> {
        let raw = self.require_b()?;
        self.parse_geometry_str(raw, self.format_b)
    }

    /// Parses optional geometry `b` using `format_b` and this request's [`GeometryFactory`].
    pub fn parse_geom_b_opt(&self) -> GeosResult<Option<Geometry>> {
        match self.b.as_deref() {
            Some(raw) => Ok(Some(self.parse_geometry_str(raw, self.format_b)?)),
            None => Ok(None),
        }
    }

    /// Parses every entry in required `geoms` using [`InputFormat::Auto`] and this request's
    /// [`GeometryFactory`].
    pub fn parse_geoms(&self) -> GeosResult<Vec<Geometry>> {
        let items = self.require_geoms()?;
        let factory = self.geometry_factory();
        let mut out = Vec::with_capacity(items.len());
        for text in items {
            out.push(read_geometry_with_format(text, InputFormat::Auto, factory)?);
        }
        Ok(out)
    }

    /// Looks up a raw parameter value in `self.params`.
    #[inline]
    pub fn param(&self, key: &str) -> Option<&JsonValue> {
        self.params.get(key)
    }

    /// Reads an optional boolean parameter (`null` is treated as absent).
    pub fn param_bool(&self, key: &str) -> GeosResult<Option<bool>> {
        match self.params.get(key) {
            None | Some(JsonValue::Null) => Ok(None),
            Some(JsonValue::Bool(b)) => Ok(Some(*b)),
            Some(_) => Err(GeosError::illegal_argument(format!(
                "param `{key}` must be a boolean"
            ))),
        }
    }

    /// Reads an optional boolean parameter with a default value.
    #[inline]
    pub fn param_bool_or(&self, key: &str, default: bool) -> GeosResult<bool> {
        Ok(self.param_bool(key)?.unwrap_or(default))
    }

    /// Reads an optional `i64` parameter (`null` is treated as absent).
    pub fn param_i64(&self, key: &str) -> GeosResult<Option<i64>> {
        match self.params.get(key) {
            None | Some(JsonValue::Null) => Ok(None),
            Some(v) => v.as_i64().map(Some).ok_or_else(|| {
                GeosError::illegal_argument(format!("param `{key}` must be an integer"))
            }),
        }
    }

    /// Reads an optional `i32` parameter (`null` is treated as absent).
    pub fn param_i32(&self, key: &str) -> GeosResult<Option<i32>> {
        match self.param_i64(key)? {
            None => Ok(None),
            Some(v) => i32::try_from(v).map(Some).map_err(|_| {
                GeosError::illegal_argument(format!("param `{key}` is out of i32 range"))
            }),
        }
    }

    /// Reads an optional `i32` parameter with a default value.
    #[inline]
    pub fn param_i32_or(&self, key: &str, default: i32) -> GeosResult<i32> {
        Ok(self.param_i32(key)?.unwrap_or(default))
    }

    /// Reads a required `i32` parameter.
    pub fn require_param_i32(&self, key: &str) -> GeosResult<i32> {
        self.param_i32(key)?
            .ok_or_else(|| GeosError::illegal_argument(format!("missing required param `{key}`")))
    }

    /// Reads an optional `u32` parameter (`null` is treated as absent).
    pub fn param_u32(&self, key: &str) -> GeosResult<Option<u32>> {
        match self.params.get(key) {
            None | Some(JsonValue::Null) => Ok(None),
            Some(v) => {
                let u = v.as_u64().ok_or_else(|| {
                    GeosError::illegal_argument(format!(
                        "param `{key}` must be a non-negative integer"
                    ))
                })?;
                u32::try_from(u).map(Some).map_err(|_| {
                    GeosError::illegal_argument(format!("param `{key}` is out of u32 range"))
                })
            }
        }
    }

    /// Reads an optional `u32` parameter with a default value.
    #[inline]
    pub fn param_u32_or(&self, key: &str, default: u32) -> GeosResult<u32> {
        Ok(self.param_u32(key)?.unwrap_or(default))
    }

    /// Reads a required `u32` parameter.
    pub fn require_param_u32(&self, key: &str) -> GeosResult<u32> {
        self.param_u32(key)?
            .ok_or_else(|| GeosError::illegal_argument(format!("missing required param `{key}`")))
    }

    /// Reads an optional `usize` parameter (`null` is treated as absent).
    pub fn param_usize(&self, key: &str) -> GeosResult<Option<usize>> {
        match self.params.get(key) {
            None | Some(JsonValue::Null) => Ok(None),
            Some(v) => {
                let u = v.as_u64().ok_or_else(|| {
                    GeosError::illegal_argument(format!(
                        "param `{key}` must be a non-negative integer"
                    ))
                })?;
                usize::try_from(u).map(Some).map_err(|_| {
                    GeosError::illegal_argument(format!("param `{key}` is out of usize range"))
                })
            }
        }
    }

    /// Reads an optional `f64` parameter (`null` is treated as absent; also accepts `"NaN"`, `"Inf"`, `"-Inf"`).
    pub fn param_f64(&self, key: &str) -> GeosResult<Option<f64>> {
        match self.params.get(key) {
            None | Some(JsonValue::Null) => Ok(None),
            Some(v) => json_to_f64(v).map(Some).ok_or_else(|| {
                GeosError::illegal_argument(format!("param `{key}` must be a number"))
            }),
        }
    }

    /// Reads an optional `f64` parameter with a default value.
    #[inline]
    pub fn param_f64_or(&self, key: &str, default: f64) -> GeosResult<f64> {
        Ok(self.param_f64(key)?.unwrap_or(default))
    }

    /// Reads a required `f64` parameter.
    pub fn require_param_f64(&self, key: &str) -> GeosResult<f64> {
        self.param_f64(key)?
            .ok_or_else(|| GeosError::illegal_argument(format!("missing required param `{key}`")))
    }

    /// Reads an optional string parameter (`null` is treated as absent).
    pub fn param_str(&self, key: &str) -> GeosResult<Option<&str>> {
        match self.params.get(key) {
            None | Some(JsonValue::Null) => Ok(None),
            Some(JsonValue::String(s)) => Ok(Some(s.as_str())),
            Some(_) => Err(GeosError::illegal_argument(format!(
                "param `{key}` must be a string"
            ))),
        }
    }

    /// Reads a required string parameter.
    pub fn require_param_str(&self, key: &str) -> GeosResult<&str> {
        self.param_str(key)?
            .ok_or_else(|| GeosError::illegal_argument(format!("missing required param `{key}`")))
    }

    /// Reads an optional array parameter (`null` is treated as absent).
    pub fn param_array(&self, key: &str) -> GeosResult<Option<&[JsonValue]>> {
        match self.params.get(key) {
            None | Some(JsonValue::Null) => Ok(None),
            Some(JsonValue::Array(arr)) => Ok(Some(arr.as_slice())),
            Some(_) => Err(GeosError::illegal_argument(format!(
                "param `{key}` must be an array"
            ))),
        }
    }
}

/// Wire `kind` discriminator for successful `geos-oracle-v1` responses.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[allow(dead_code)] // Variants are used across xmltester_ops and capi_ops modules.
pub enum ResponseKind {
    /// Geometry serialized to canonical WKT in the `"wkt"` field.
    Geometry,
    /// Boolean value in `"value"`.
    Bool,
    /// Integer value in `"value"`.
    Int,
    /// Floating-point value in `"value"` (with `"NaN"`, `"Inf"`, `"-Inf"`, and `0.0`).
    Number,
    /// String value in `"value"`.
    String,
    /// Array of numbers (or `null` for empty `nearest_points`) in `"value"`.
    NumberArray,
    /// Arbitrary structured JSON payload in `"value"`.
    Json,
}

impl ResponseKind {
    /// Returns the wire string representation of this kind.
    #[inline]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Geometry => "geometry",
            Self::Bool => "bool",
            Self::Int => "int",
            Self::Number => "number",
            Self::String => "string",
            Self::NumberArray => "number_array",
            Self::Json => "json",
        }
    }
}

/// Success or error NDJSON response conforming to the `geos-oracle-v1` wire contract.
#[derive(Debug, Clone, PartialEq)]
#[allow(dead_code)] // Variants and constructors are used across xmltester_ops and capi_ops.
pub enum Response {
    /// Successful response: `{id, ok:true, kind, wkt|value, outputValid?}`.
    Ok {
        /// Echoed request identifier.
        id: JsonValue,
        /// Result kind tag.
        kind: ResponseKind,
        /// Payload value (`JsonValue::String` for `Geometry` emitted under `"wkt"`, otherwise `"value"`).
        payload: JsonValue,
        /// Optional `IsValidOp` validity flag when `checkValidOutput=true`.
        output_valid: Option<bool>,
    },
    /// Error response: `{id, ok:false, error}`.
    Err {
        /// Echoed request identifier (`null` if unparseable).
        id: JsonValue,
        /// Error description.
        error: String,
    },
}

#[allow(dead_code)] // Constructors are used across xmltester_ops and capi_ops.
impl Response {
    /// Creates a `kind: "geometry"` response with `"wkt"` and optional `"outputValid"`.
    #[inline]
    pub fn geometry(id: JsonValue, wkt: String, output_valid: Option<bool>) -> Self {
        Self::Ok {
            id,
            kind: ResponseKind::Geometry,
            payload: JsonValue::String(wkt),
            output_valid,
        }
    }

    /// Creates a `kind: "bool"` response.
    #[inline]
    pub fn bool(id: JsonValue, value: bool) -> Self {
        Self::Ok {
            id,
            kind: ResponseKind::Bool,
            payload: JsonValue::Bool(value),
            output_valid: None,
        }
    }

    /// Creates a `kind: "int"` response from a signed 64-bit integer.
    #[inline]
    pub fn int(id: JsonValue, value: i64) -> Self {
        Self::Ok {
            id,
            kind: ResponseKind::Int,
            payload: JsonValue::Number(JsonNumber::Int(value)),
            output_valid: None,
        }
    }

    /// Creates a `kind: "int"` response from an unsigned 64-bit integer.
    #[inline]
    pub fn uint(id: JsonValue, value: u64) -> Self {
        Self::Ok {
            id,
            kind: ResponseKind::Int,
            payload: JsonValue::from(value),
            output_valid: None,
        }
    }

    /// Creates a `kind: "number"` response, encoding `NaN`/`Inf`/`-Inf`/`-0.0`.
    #[inline]
    pub fn number(id: JsonValue, value: f64) -> Self {
        Self::Ok {
            id,
            kind: ResponseKind::Number,
            payload: encode_f64(value),
            output_valid: None,
        }
    }

    /// Creates a `kind: "string"` response.
    #[inline]
    pub fn string(id: JsonValue, value: impl Into<String>) -> Self {
        Self::Ok {
            id,
            kind: ResponseKind::String,
            payload: JsonValue::String(value.into()),
            output_valid: None,
        }
    }

    /// Creates a `kind: "number_array"` response, encoding every element via [`encode_f64`].
    #[inline]
    pub fn number_array(id: JsonValue, values: &[f64]) -> Self {
        Self::Ok {
            id,
            kind: ResponseKind::NumberArray,
            payload: encode_f64_array(values),
            output_valid: None,
        }
    }

    /// Creates a `kind: "number_array"` response whose value is either a number array or `null`.
    #[inline]
    pub fn nullable_number_array(id: JsonValue, values: Option<&[f64]>) -> Self {
        let payload = match values {
            Some(vs) => encode_f64_array(vs),
            None => JsonValue::Null,
        };
        Self::Ok {
            id,
            kind: ResponseKind::NumberArray,
            payload,
            output_valid: None,
        }
    }

    /// Creates a `kind: "json"` response, recursively sanitizing all floats in `value`.
    #[inline]
    pub fn json(id: JsonValue, value: JsonValue) -> Self {
        Self::Ok {
            id,
            kind: ResponseKind::Json,
            payload: sanitize_json_value(value),
            output_valid: None,
        }
    }

    /// Attaches an optional `outputValid` field to a successful response (used by geometry,
    /// `overlayareatest`, and `areatest`).
    #[inline]
    pub fn with_output_valid(mut self, valid: Option<bool>) -> Self {
        if let Self::Ok { output_valid, .. } = &mut self {
            *output_valid = valid;
        }
        self
    }

    /// Creates an error response `{id, ok:false, error}`.
    #[inline]
    pub fn error(id: JsonValue, error: impl Into<String>) -> Self {
        Self::Err {
            id,
            error: error.into(),
        }
    }

    /// Converts this response into its wire [`JsonValue`] object representation.
    pub fn to_json_value(&self) -> JsonValue {
        let mut obj = JsonObject::with_capacity(5);
        match self {
            Self::Ok {
                id,
                kind,
                payload,
                output_valid,
            } => {
                obj.insert("id", id.clone());
                obj.insert("ok", JsonValue::Bool(true));
                obj.insert("kind", JsonValue::String(kind.as_str().to_owned()));
                if *kind == ResponseKind::Geometry {
                    obj.insert("wkt", payload.clone());
                } else {
                    obj.insert("value", sanitize_json_value(payload.clone()));
                }
                if let Some(valid) = *output_valid {
                    obj.insert("outputValid", JsonValue::Bool(valid));
                }
            }
            Self::Err { id, error } => {
                obj.insert("id", id.clone());
                obj.insert("ok", JsonValue::Bool(false));
                obj.insert("error", JsonValue::String(error.clone()));
            }
        }
        JsonValue::Object(obj)
    }

    /// Serializes this response to a single compact RFC 8259 JSON line (with no trailing newline).
    pub fn to_json_line(&self) -> String {
        self.to_json_value().to_json_string()
    }
}

#[cfg(test)]
mod tests {
    use geos_rs::geom::GeometryTypeId;
    use geos_rs::io::WkbWriter;

    use super::*;

    #[test]
    fn parse_request_all_fields_and_defaults() {
        let line = r#"{
            "id": "req-1",
            "op": "buffer_params",
            "a": "POINT (1 2)",
            "b": "POINT (3 4)",
            "geoms": ["POINT (0 0)", "POINT (1 1)"],
            "formatA": "wkt",
            "formatB": "geojson",
            "precision": {"type": "FIXED", "scale": 100.0, "offsetX": 1.0, "offsetY": 2.0},
            "prepared": true,
            "checkValidOutput": true,
            "params": {"distance": 2.5, "quadrantSegments": 8, "singleSided": false, "name": "cap"}
        }"#;

        let req = parse_request_line(line).unwrap();
        assert_eq!(req.id, JsonValue::String("req-1".to_owned()));
        assert_eq!(req.op, "buffer_params");
        assert_eq!(req.a.as_deref(), Some("POINT (1 2)"));
        assert_eq!(req.b.as_deref(), Some("POINT (3 4)"));
        assert_eq!(req.geoms.as_ref().unwrap().len(), 2);
        assert_eq!(req.format_a, InputFormat::Wkt);
        assert_eq!(req.format_b, InputFormat::GeoJson);
        assert_eq!(
            req.precision_model().model_type(),
            PrecisionModelType::Fixed
        );
        assert_eq!(req.precision_model().scale(), 100.0);
        assert!(req.prepared);
        assert!(req.check_valid_output);
        assert_eq!(req.require_param_f64("distance").unwrap(), 2.5);
        assert_eq!(req.require_param_i32("quadrantSegments").unwrap(), 8);
        assert!(!req.param_bool_or("singleSided", true).unwrap());
        assert_eq!(req.require_param_str("name").unwrap(), "cap");

        // Defaults and explicit nulls
        let minimal = r#"{"id": 42, "op": "isvalid", "b": null, "geoms": null, "formatA": null, "precision": null, "params": null}"#;
        let req2 = parse_request_line(minimal).unwrap();
        assert_eq!(req2.id, JsonValue::Number(JsonNumber::Int(42)));
        assert_eq!(req2.format_a, InputFormat::Auto);
        assert_eq!(req2.format_b, InputFormat::Auto);
        assert_eq!(
            req2.precision_model().model_type(),
            PrecisionModelType::Floating
        );
        assert!(!req2.prepared);
        assert!(!req2.check_valid_output);
        assert!(req2.params.is_empty());
    }

    #[test]
    fn parse_precision_models_all_variants() {
        let pm_float =
            parse_precision_model(&parse_json(r#"{"type":"FLOATING"}"#).unwrap()).unwrap();
        assert_eq!(pm_float.model_type(), PrecisionModelType::Floating);

        let pm_single =
            parse_precision_model(&parse_json(r#"{"type":"FLOATING_SINGLE"}"#).unwrap()).unwrap();
        assert_eq!(pm_single.model_type(), PrecisionModelType::FloatingSingle);

        let pm_fixed =
            parse_precision_model(&parse_json(r#"{"type":"FIXED","scale":10}"#).unwrap()).unwrap();
        assert_eq!(pm_fixed.model_type(), PrecisionModelType::Fixed);
        assert_eq!(pm_fixed.scale(), 10.0);

        let pm_fixed_default =
            parse_precision_model(&parse_json(r#"{"type":"FIXED"}"#).unwrap()).unwrap();
        assert_eq!(pm_fixed_default.model_type(), PrecisionModelType::Fixed);
        assert_eq!(pm_fixed_default.scale(), 1.0);

        let pm_scale_only =
            parse_precision_model(&parse_json(r#"{"scale":1000}"#).unwrap()).unwrap();
        assert_eq!(pm_scale_only.model_type(), PrecisionModelType::Fixed);
        assert_eq!(pm_scale_only.scale(), 1000.0);

        assert!(parse_precision_model(&parse_json(r#"{"type":"UNKNOWN"}"#).unwrap()).is_err());
        assert!(parse_precision_model(&parse_json(r#""FIXED""#).unwrap()).is_err());
    }

    #[test]
    fn format_auto_detection_distinguishes_leading_zero_hexwkb_from_wkt() {
        let factory = GeometryFactory::new();
        let wkt_geom =
            read_geometry_with_format("POINT (1 2)", InputFormat::Auto, factory).unwrap();
        assert_eq!(wkt_geom.geometry_type_id(), GeometryTypeId::Point);

        // Little-endian (01...) and big-endian (00...) HEXWKB both start with '0'
        let mut wkb_le = WkbWriter::new();
        wkb_le.set_byte_order(geos_rs::io::ByteOrder::LittleEndian);
        let hex_le = wkb_le.write_hex(&wkt_geom).unwrap();
        assert!(hex_le.starts_with('0'));

        let mut wkb_be = WkbWriter::new();
        wkb_be.set_byte_order(geos_rs::io::ByteOrder::BigEndian);
        let hex_be = wkb_be.write_hex(&wkt_geom).unwrap();
        assert!(hex_be.starts_with('0'));

        // Leading whitespace before '0' also auto-detects HEXWKB
        let parsed_le =
            read_geometry_with_format(&format!("  {hex_le}  "), InputFormat::Auto, factory)
                .unwrap();
        let parsed_be = read_geometry_with_format(&hex_be, InputFormat::Auto, factory).unwrap();
        assert!(parsed_le.equals_exact(&wkt_geom, 0.0));
        assert!(parsed_be.equals_exact(&wkt_geom, 0.0));

        // Explicit GeoJSON format
        let gj = r#"{"type":"Point","coordinates":[1.0,2.0]}"#;
        let parsed_gj = read_geometry_with_format(gj, InputFormat::GeoJson, factory).unwrap();
        assert!(parsed_gj.equals_exact(&wkt_geom, 0.0));
    }

    #[test]
    fn parse_request_preserves_id_on_validation_errors() {
        let err1 =
            parse_request_line(r#"{"id":"bad-1","op":"buffer","formatA":"xml"}"#).unwrap_err();
        assert_eq!(err1.id, JsonValue::String("bad-1".to_owned()));
        let line1 = err1.into_response().to_json_line();
        assert!(line1.contains(r#""id":"bad-1""#));
        assert!(line1.contains(r#""ok":false"#));

        let err2 = parse_request_line(r#"{"id":7}"#).unwrap_err();
        assert_eq!(err2.id, JsonValue::Number(JsonNumber::Int(7)));

        let err3 = parse_request_line("{not valid json").unwrap_err();
        assert_eq!(err3.id, JsonValue::Null);
    }

    #[test]
    fn malformed_oom_and_deep_nesting_return_clean_errors_without_panicking() {
        let factory = GeometryFactory::new();

        // Malformed WKT
        assert!(read_geometry_with_format("POINT (1", InputFormat::Wkt, factory).is_err());

        // OOM-bomb HEXWKB: NDR LineString claiming 0xFFFFFFFF (4.29 billion) points
        assert!(
            read_geometry_with_format("0102000000FFFFFFFF", InputFormat::HexWkb, factory).is_err()
        );

        // Nesting > 100 in WKT
        let deep_wkt = format!(
            "{}POINT (0 0){}",
            "GEOMETRYCOLLECTION (".repeat(105),
            ")".repeat(105)
        );
        assert!(read_geometry_with_format(&deep_wkt, InputFormat::Wkt, factory).is_err());

        // Nesting > 100 in HEXWKB (105 nested GeometryCollections containing POINT (0 0))
        let mut deep_hex = String::new();
        for _ in 0..105 {
            // NDR byte order (01), GeometryCollection type (07000000), numGeoms=1 (01000000)
            deep_hex.push_str("010700000001000000");
        }
        // NDR Point (0, 0)
        deep_hex.push_str("010100000000000000000000000000000000000000");
        assert!(read_geometry_with_format(&deep_hex, InputFormat::HexWkb, factory).is_err());

        // Nesting > 500 in GeoJSON
        let deep_gj = format!("{}{}", "[".repeat(505), "]".repeat(505));
        assert!(read_geometry_with_format(&deep_gj, InputFormat::GeoJson, factory).is_err());

        // Nesting > 500 in NDJSON request itself
        let deep_req = format!(
            "{{\"id\":\"deep\",\"op\":\"isvalid\",\"params\":{{\"x\":{}{}}}}}",
            "[".repeat(505),
            "]".repeat(505)
        );
        assert!(parse_request_line(&deep_req).is_err());
    }

    #[test]
    fn response_serialization_matches_all_wire_kinds() {
        let id = JsonValue::String("k".to_owned());

        assert_eq!(
            Response::geometry(id.clone(), "POINT (1 2)".to_owned(), None).to_json_line(),
            r#"{"id":"k","ok":true,"kind":"geometry","wkt":"POINT (1 2)"}"#
        );
        assert_eq!(
            Response::geometry(id.clone(), "POINT (1 2)".to_owned(), Some(true)).to_json_line(),
            r#"{"id":"k","ok":true,"kind":"geometry","wkt":"POINT (1 2)","outputValid":true}"#
        );
        assert_eq!(
            Response::bool(id.clone(), true).to_json_line(),
            r#"{"id":"k","ok":true,"kind":"bool","value":true}"#
        );
        assert_eq!(
            Response::int(id.clone(), -42).to_json_line(),
            r#"{"id":"k","ok":true,"kind":"int","value":-42}"#
        );
        assert_eq!(
            Response::number(id.clone(), f64::INFINITY).to_json_line(),
            r#"{"id":"k","ok":true,"kind":"number","value":"Inf"}"#
        );
        assert_eq!(
            Response::number(id.clone(), -0.0).to_json_line(),
            r#"{"id":"k","ok":true,"kind":"number","value":0.0}"#
        );
        assert_eq!(
            Response::string(id.clone(), "Valid Geometry").to_json_line(),
            r#"{"id":"k","ok":true,"kind":"string","value":"Valid Geometry"}"#
        );
        assert_eq!(
            Response::number_array(id.clone(), &[-0.0, f64::NAN, 1.5]).to_json_line(),
            r#"{"id":"k","ok":true,"kind":"number_array","value":[0.0,"NaN",1.5]}"#
        );
        assert_eq!(
            Response::nullable_number_array(id.clone(), None).to_json_line(),
            r#"{"id":"k","ok":true,"kind":"number_array","value":null}"#
        );

        let mut payload = JsonObject::new();
        payload.insert("score", JsonValue::from(-0.0_f64));
        payload.insert("valid", JsonValue::Bool(true));
        assert_eq!(
            Response::json(id.clone(), JsonValue::Object(payload))
                .with_output_valid(Some(true))
                .to_json_line(),
            r#"{"id":"k","ok":true,"kind":"json","value":{"score":0.0,"valid":true},"outputValid":true}"#
        );

        assert_eq!(
            Response::error(id, "boom\nline2").to_json_line(),
            r#"{"id":"k","ok":false,"error":"boom\nline2"}"#
        );
    }
}
