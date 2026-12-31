//! Zero-dependency, 100% safe-Rust strict RFC 8259 JSON AST, iterative parser, and serializer.
//!
//! Enforces strict container nesting depth `<= MAX_JSON_DEPTH` (500) during parsing and
//! serialization, preserves object key insertion order (matching `geos_nlohmann::ordered_json`),
//! and uses iterative parsing, serialization, and dropping so deeply nested inputs can never
//! overflow the call stack.

#![allow(dead_code)]

use std::collections::BTreeMap;
use std::fmt::{self, Write as _};

use geos_rs::{GeosError, GeosResult};

/// Maximum permitted container (`[` / `{`) nesting depth for strict JSON parsing and writing.
pub const MAX_JSON_DEPTH: usize = 500;

/// Threshold above which [`JsonObject`] builds an auxiliary key index to avoid O(n^2) lookups.
const OBJECT_INDEX_THRESHOLD: usize = 16;

/// Numeric value stored in a [`JsonValue`].
#[derive(Debug, Clone, Copy)]
pub enum JsonNumber {
    /// Signed 64-bit integer.
    Int(i64),
    /// Unsigned 64-bit integer (used for values exceeding `i64::MAX`).
    Uint(u64),
    /// Finite IEEE-754 double-precision floating-point number.
    Float(f64),
}

impl JsonNumber {
    /// Returns this number as an `i64` if it is an integer fitting in `i64`.
    #[inline]
    pub fn as_i64(self) -> Option<i64> {
        match self {
            Self::Int(v) => Some(v),
            Self::Uint(v) => i64::try_from(v).ok(),
            Self::Float(_) => None,
        }
    }

    /// Returns this number as a `u64` if it is a non-negative integer fitting in `u64`.
    #[inline]
    pub fn as_u64(self) -> Option<u64> {
        match self {
            Self::Uint(v) => Some(v),
            Self::Int(v) => u64::try_from(v).ok(),
            Self::Float(_) => None,
        }
    }

    /// Returns this number widened to `f64`.
    #[inline]
    pub fn as_f64(self) -> f64 {
        match self {
            Self::Int(v) => v as f64,
            Self::Uint(v) => v as f64,
            Self::Float(v) => v,
        }
    }

    /// Returns `true` if this number is stored as a floating-point value.
    #[inline]
    pub const fn is_float(self) -> bool {
        matches!(self, Self::Float(_))
    }

    /// Returns `true` if this number is finite (always `true` for integers).
    #[inline]
    pub fn is_finite(self) -> bool {
        match self {
            Self::Int(_) | Self::Uint(_) => true,
            Self::Float(v) => v.is_finite(),
        }
    }
}

impl PartialEq for JsonNumber {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        match (*self, *other) {
            (Self::Int(a), Self::Int(b)) => a == b,
            (Self::Uint(a), Self::Uint(b)) => a == b,
            (Self::Int(a), Self::Uint(b)) => a >= 0 && (a as u64) == b,
            (Self::Uint(a), Self::Int(b)) => b >= 0 && a == (b as u64),
            (Self::Float(a), Self::Float(b)) => a == b,
            _ => false,
        }
    }
}

impl fmt::Display for JsonNumber {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::Int(v) => write!(f, "{v}"),
            Self::Uint(v) => write!(f, "{v}"),
            Self::Float(v) => {
                if v.is_finite() {
                    write!(f, "{v:?}")
                } else {
                    f.write_str("null")
                }
            }
        }
    }
}

/// Insertion-order-preserving JSON object map matching `geos_nlohmann::ordered_json`.
///
/// Uses a flat `Vec<(String, JsonValue)>` with zero extra allocations for small objects and
/// automatically builds a `BTreeMap<String, usize>` index once size reaches 16 entries so large
/// objects remain O(n log n).
#[derive(Debug, Clone, Default)]
pub struct JsonObject {
    entries: Vec<(String, JsonValue)>,
    index: Option<BTreeMap<String, usize>>,
}

impl JsonObject {
    /// Creates an empty JSON object.
    #[inline]
    pub const fn new() -> Self {
        Self {
            entries: Vec::new(),
            index: None,
        }
    }

    /// Creates an empty JSON object with space pre-allocated for `capacity` entries.
    #[inline]
    pub fn with_capacity(capacity: usize) -> Self {
        Self {
            entries: Vec::with_capacity(capacity),
            index: None,
        }
    }

    /// Returns the number of key-value entries.
    #[inline]
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    /// Returns `true` if the object contains no entries.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    #[inline]
    fn find_index(&self, key: &str) -> Option<usize> {
        if let Some(ref map) = self.index {
            map.get(key).copied()
        } else {
            self.entries.iter().position(|(k, _)| k == key)
        }
    }

    fn ensure_index(&mut self) {
        if self.index.is_none() && self.entries.len() >= OBJECT_INDEX_THRESHOLD {
            let mut map = BTreeMap::new();
            for (idx, (k, _)) in self.entries.iter().enumerate() {
                map.insert(k.clone(), idx);
            }
            self.index = Some(map);
        }
    }

    /// Inserts or replaces a key-value entry, preserving original insertion position on replacement.
    pub fn insert(&mut self, key: impl Into<String>, value: JsonValue) -> Option<JsonValue> {
        let key = key.into();
        if let Some(idx) = self.find_index(&key) {
            return Some(std::mem::replace(&mut self.entries[idx].1, value));
        }
        let idx = self.entries.len();
        if let Some(ref mut map) = self.index {
            map.insert(key.clone(), idx);
        }
        self.entries.push((key, value));
        self.ensure_index();
        None
    }

    /// Looks up a value by key.
    #[inline]
    pub fn get(&self, key: &str) -> Option<&JsonValue> {
        self.find_index(key).map(|i| &self.entries[i].1)
    }

    /// Looks up a mutable value reference by key.
    #[inline]
    pub fn get_mut(&mut self, key: &str) -> Option<&mut JsonValue> {
        let idx = self.find_index(key)?;
        Some(&mut self.entries[idx].1)
    }

    /// Returns `true` if `key` is present.
    #[inline]
    pub fn contains_key(&self, key: &str) -> bool {
        self.find_index(key).is_some()
    }

    /// Removes a key while preserving the relative order of remaining entries.
    pub fn remove(&mut self, key: &str) -> Option<JsonValue> {
        let idx = self.find_index(key)?;
        let (_, val) = self.entries.remove(idx);
        if let Some(ref mut map) = self.index {
            map.clear();
            if self.entries.len() >= OBJECT_INDEX_THRESHOLD {
                for (i, (k, _)) in self.entries.iter().enumerate() {
                    map.insert(k.clone(), i);
                }
            } else {
                self.index = None;
            }
        }
        Some(val)
    }

    /// Iterates over `(key, value)` pairs in insertion order.
    #[inline]
    pub fn iter(&self) -> std::slice::Iter<'_, (String, JsonValue)> {
        self.entries.iter()
    }

    /// Mutably iterates over `(key, value)` pairs in insertion order.
    #[inline]
    pub fn iter_mut(&mut self) -> std::slice::IterMut<'_, (String, JsonValue)> {
        self.entries.iter_mut()
    }

    /// Returns the underlying slice of `(key, value)` pairs in insertion order.
    #[inline]
    pub fn as_slice(&self) -> &[(String, JsonValue)] {
        &self.entries
    }

    fn drain_values(&mut self) -> Vec<JsonValue> {
        self.index = None;
        std::mem::take(&mut self.entries)
            .into_iter()
            .map(|(_, v)| v)
            .collect()
    }
}

impl PartialEq for JsonObject {
    fn eq(&self, other: &Self) -> bool {
        if self.len() != other.len() {
            return false;
        }
        self.entries
            .iter()
            .all(|(k, v)| other.get(k).is_some_and(|ov| ov == v))
    }
}

impl IntoIterator for JsonObject {
    type Item = (String, JsonValue);
    type IntoIter = std::vec::IntoIter<(String, JsonValue)>;

    #[inline]
    fn into_iter(mut self) -> Self::IntoIter {
        self.index = None;
        std::mem::take(&mut self.entries).into_iter()
    }
}

impl<'a> IntoIterator for &'a JsonObject {
    type Item = &'a (String, JsonValue);
    type IntoIter = std::slice::Iter<'a, (String, JsonValue)>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.entries.iter()
    }
}

impl<'a> IntoIterator for &'a mut JsonObject {
    type Item = &'a mut (String, JsonValue);
    type IntoIter = std::slice::IterMut<'a, (String, JsonValue)>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.entries.iter_mut()
    }
}

impl FromIterator<(String, JsonValue)> for JsonObject {
    fn from_iter<T: IntoIterator<Item = (String, JsonValue)>>(iter: T) -> Self {
        let mut obj = Self::new();
        for (k, v) in iter {
            obj.insert(k, v);
        }
        obj
    }
}

/// Safe-Rust JSON AST node.
#[derive(Debug, Clone, PartialEq)]
pub enum JsonValue {
    /// JSON `null`.
    Null,
    /// JSON `true` or `false`.
    Bool(bool),
    /// JSON number (integer or finite `f64`).
    Number(JsonNumber),
    /// JSON string.
    String(String),
    /// JSON array.
    Array(Vec<JsonValue>),
    /// JSON object preserving key insertion order.
    Object(JsonObject),
}

impl Drop for JsonValue {
    fn drop(&mut self) {
        let mut stack: Vec<JsonValue> = match self {
            Self::Array(arr) => std::mem::take(arr),
            Self::Object(obj) => obj.drain_values(),
            _ => return,
        };
        while let Some(mut val) = stack.pop() {
            match &mut val {
                Self::Array(arr) => stack.extend(std::mem::take(arr)),
                Self::Object(obj) => stack.extend(obj.drain_values()),
                _ => {}
            }
        }
    }
}

impl JsonValue {
    /// Parses a strict RFC 8259 JSON document with nesting depth `<= MAX_JSON_DEPTH` (500).
    #[inline]
    pub fn parse(input: &str) -> GeosResult<Self> {
        parse_json(input)
    }

    /// Parses a strict RFC 8259 JSON document with a custom maximum container nesting depth.
    #[inline]
    pub fn parse_with_max_depth(input: &str, max_depth: usize) -> GeosResult<Self> {
        parse_json_with_max_depth(input, max_depth)
    }

    /// Returns `true` if this value is [`JsonValue::Null`].
    #[inline]
    pub const fn is_null(&self) -> bool {
        matches!(self, Self::Null)
    }

    /// Returns `true` if this value is [`JsonValue::Bool`].
    #[inline]
    pub const fn is_bool(&self) -> bool {
        matches!(self, Self::Bool(_))
    }

    /// Returns `true` if this value is [`JsonValue::Number`].
    #[inline]
    pub const fn is_number(&self) -> bool {
        matches!(self, Self::Number(_))
    }

    /// Returns `true` if this value is [`JsonValue::String`].
    #[inline]
    pub const fn is_string(&self) -> bool {
        matches!(self, Self::String(_))
    }

    /// Returns `true` if this value is [`JsonValue::Array`].
    #[inline]
    pub const fn is_array(&self) -> bool {
        matches!(self, Self::Array(_))
    }

    /// Returns `true` if this value is [`JsonValue::Object`].
    #[inline]
    pub const fn is_object(&self) -> bool {
        matches!(self, Self::Object(_))
    }

    /// Returns the boolean value if this is [`JsonValue::Bool`].
    #[inline]
    pub const fn as_bool(&self) -> Option<bool> {
        match *self {
            Self::Bool(b) => Some(b),
            _ => None,
        }
    }

    /// Returns the [`JsonNumber`] if this is [`JsonValue::Number`].
    #[inline]
    pub const fn as_number(&self) -> Option<JsonNumber> {
        match *self {
            Self::Number(n) => Some(n),
            _ => None,
        }
    }

    /// Returns the value as `i64` if this is an integer fitting in `i64`.
    #[inline]
    pub fn as_i64(&self) -> Option<i64> {
        self.as_number().and_then(JsonNumber::as_i64)
    }

    /// Returns the value as `u64` if this is a non-negative integer fitting in `u64`.
    #[inline]
    pub fn as_u64(&self) -> Option<u64> {
        self.as_number().and_then(JsonNumber::as_u64)
    }

    /// Returns the value as `f64` if this is any [`JsonValue::Number`].
    #[inline]
    pub fn as_f64(&self) -> Option<f64> {
        self.as_number().map(JsonNumber::as_f64)
    }

    /// Returns the string slice if this is [`JsonValue::String`].
    #[inline]
    pub fn as_str(&self) -> Option<&str> {
        match self {
            Self::String(s) => Some(s.as_str()),
            _ => None,
        }
    }

    /// Returns the element slice if this is [`JsonValue::Array`].
    #[inline]
    pub fn as_array(&self) -> Option<&[JsonValue]> {
        match self {
            Self::Array(arr) => Some(arr.as_slice()),
            _ => None,
        }
    }

    /// Returns a mutable `Vec` reference if this is [`JsonValue::Array`].
    #[inline]
    pub fn as_array_mut(&mut self) -> Option<&mut Vec<JsonValue>> {
        match self {
            Self::Array(arr) => Some(arr),
            _ => None,
        }
    }

    /// Returns the [`JsonObject`] reference if this is [`JsonValue::Object`].
    #[inline]
    pub const fn as_object(&self) -> Option<&JsonObject> {
        match self {
            Self::Object(obj) => Some(obj),
            _ => None,
        }
    }

    /// Returns a mutable [`JsonObject`] reference if this is [`JsonValue::Object`].
    #[inline]
    pub fn as_object_mut(&mut self) -> Option<&mut JsonObject> {
        match self {
            Self::Object(obj) => Some(obj),
            _ => None,
        }
    }

    /// Looks up `key` if this value is an object.
    #[inline]
    pub fn get(&self, key: &str) -> Option<&JsonValue> {
        self.as_object().and_then(|o| o.get(key))
    }

    /// Looks up element `idx` if this value is an array.
    #[inline]
    pub fn get_index(&self, idx: usize) -> Option<&JsonValue> {
        self.as_array().and_then(|a| a.get(idx))
    }

    /// Serializes this value as compact JSON (non-finite floats serialize as `null`).
    pub fn to_json_string(&self) -> String {
        serialize_json(self, None, false, usize::MAX).unwrap_or_default()
    }

    /// Serializes this value with pretty indentation (`indent` spaces per nesting level),
    /// matching `nlohmann::json::dump(indent)`.
    pub fn to_json_string_pretty(&self, indent: usize) -> String {
        serialize_json(self, Some(indent), false, usize::MAX).unwrap_or_default()
    }

    /// Serializes matching GEOS/nlohmann `dump(indent)`: negative `indent` produces compact JSON;
    /// `indent >= 0` produces indented JSON with `indent` spaces per level.
    pub fn dump(&self, indent: i32) -> String {
        let indent_opt = if indent < 0 {
            None
        } else {
            Some(indent as usize)
        };
        serialize_json(self, indent_opt, false, usize::MAX).unwrap_or_default()
    }

    /// Strict serialization that enforces nesting depth `<= MAX_JSON_DEPTH` and rejects non-finite floats.
    pub fn try_dump(&self, indent: Option<usize>) -> GeosResult<String> {
        serialize_json(self, indent, true, MAX_JSON_DEPTH)
    }
}

impl fmt::Display for JsonValue {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.to_json_string())
    }
}

impl From<bool> for JsonValue {
    #[inline]
    fn from(v: bool) -> Self {
        Self::Bool(v)
    }
}

impl From<i32> for JsonValue {
    #[inline]
    fn from(v: i32) -> Self {
        Self::Number(JsonNumber::Int(i64::from(v)))
    }
}

impl From<i64> for JsonValue {
    #[inline]
    fn from(v: i64) -> Self {
        Self::Number(JsonNumber::Int(v))
    }
}

impl From<u32> for JsonValue {
    #[inline]
    fn from(v: u32) -> Self {
        Self::Number(JsonNumber::Int(i64::from(v)))
    }
}

impl From<u64> for JsonValue {
    #[inline]
    fn from(v: u64) -> Self {
        match i64::try_from(v) {
            Ok(i) => Self::Number(JsonNumber::Int(i)),
            Err(_) => Self::Number(JsonNumber::Uint(v)),
        }
    }
}

impl From<usize> for JsonValue {
    #[inline]
    fn from(v: usize) -> Self {
        Self::from(v as u64)
    }
}

impl From<f64> for JsonValue {
    #[inline]
    fn from(v: f64) -> Self {
        Self::Number(JsonNumber::Float(v))
    }
}

impl From<&str> for JsonValue {
    #[inline]
    fn from(v: &str) -> Self {
        Self::String(v.to_owned())
    }
}

impl From<String> for JsonValue {
    #[inline]
    fn from(v: String) -> Self {
        Self::String(v)
    }
}

impl From<Vec<JsonValue>> for JsonValue {
    #[inline]
    fn from(v: Vec<JsonValue>) -> Self {
        Self::Array(v)
    }
}

impl From<JsonObject> for JsonValue {
    #[inline]
    fn from(v: JsonObject) -> Self {
        Self::Object(v)
    }
}

/// Parses a strict RFC 8259 JSON string with maximum container nesting depth [`MAX_JSON_DEPTH`] (500).
pub fn parse_json(input: &str) -> GeosResult<JsonValue> {
    parse_json_with_max_depth(input, MAX_JSON_DEPTH)
}

/// Parses a strict RFC 8259 JSON string with a caller-specified maximum container nesting depth.
pub fn parse_json_with_max_depth(input: &str, max_depth: usize) -> GeosResult<JsonValue> {
    let mut parser = JsonParser {
        input,
        bytes: input.as_bytes(),
        pos: 0,
        max_depth,
    };
    parser.parse()
}

enum ParseFrame {
    Array(Vec<JsonValue>),
    Object {
        obj: JsonObject,
        pending_key: String,
    },
}

struct JsonParser<'a> {
    input: &'a str,
    bytes: &'a [u8],
    pos: usize,
    max_depth: usize,
}

impl<'a> JsonParser<'a> {
    #[inline]
    fn skip_ws(&mut self) {
        while self.pos < self.bytes.len()
            && matches!(self.bytes[self.pos], b' ' | b'\t' | b'\n' | b'\r')
        {
            self.pos += 1;
        }
    }

    #[inline]
    fn peek(&self) -> Option<u8> {
        self.bytes.get(self.pos).copied()
    }

    fn err(&self, msg: &str) -> GeosError {
        GeosError::parse(format!("JSON parse error at byte {}: {msg}", self.pos))
    }

    fn parse(&mut self) -> GeosResult<JsonValue> {
        let mut stack: Vec<ParseFrame> = Vec::new();
        let mut completed: Option<JsonValue> = None;

        'main: loop {
            if let Some(mut val) = completed.take() {
                loop {
                    match stack.pop() {
                        None => {
                            self.skip_ws();
                            if self.pos != self.bytes.len() {
                                return Err(self.err("unexpected trailing characters"));
                            }
                            return Ok(val);
                        }
                        Some(ParseFrame::Array(mut arr)) => {
                            arr.push(val);
                            self.skip_ws();
                            match self.peek() {
                                Some(b',') => {
                                    self.pos += 1;
                                    stack.push(ParseFrame::Array(arr));
                                    continue 'main;
                                }
                                Some(b']') => {
                                    self.pos += 1;
                                    val = JsonValue::Array(arr);
                                }
                                _ => return Err(self.err("expected ',' or ']' in array")),
                            }
                        }
                        Some(ParseFrame::Object {
                            mut obj,
                            pending_key,
                        }) => {
                            obj.insert(pending_key, val);
                            self.skip_ws();
                            match self.peek() {
                                Some(b',') => {
                                    self.pos += 1;
                                    self.skip_ws();
                                    let key = self.parse_string()?;
                                    self.skip_ws();
                                    if self.peek() != Some(b':') {
                                        return Err(self.err("expected ':' after object key"));
                                    }
                                    self.pos += 1;
                                    stack.push(ParseFrame::Object {
                                        obj,
                                        pending_key: key,
                                    });
                                    continue 'main;
                                }
                                Some(b'}') => {
                                    self.pos += 1;
                                    val = JsonValue::Object(obj);
                                }
                                _ => return Err(self.err("expected ',' or '}' in object")),
                            }
                        }
                    }
                }
            }

            // Expect a JSON value at the current position
            self.skip_ws();
            let b = self
                .peek()
                .ok_or_else(|| self.err("unexpected end of JSON input"))?;
            match b {
                b'[' => {
                    if stack.len() >= self.max_depth {
                        return Err(GeosError::parse(format!(
                            "JSON nesting depth exceeds maximum of {}",
                            self.max_depth
                        )));
                    }
                    self.pos += 1;
                    self.skip_ws();
                    if self.peek() == Some(b']') {
                        self.pos += 1;
                        completed = Some(JsonValue::Array(Vec::new()));
                    } else {
                        stack.push(ParseFrame::Array(Vec::new()));
                    }
                }
                b'{' => {
                    if stack.len() >= self.max_depth {
                        return Err(GeosError::parse(format!(
                            "JSON nesting depth exceeds maximum of {}",
                            self.max_depth
                        )));
                    }
                    self.pos += 1;
                    self.skip_ws();
                    if self.peek() == Some(b'}') {
                        self.pos += 1;
                        completed = Some(JsonValue::Object(JsonObject::new()));
                    } else {
                        let key = self.parse_string()?;
                        self.skip_ws();
                        if self.peek() != Some(b':') {
                            return Err(self.err("expected ':' after object key"));
                        }
                        self.pos += 1;
                        stack.push(ParseFrame::Object {
                            obj: JsonObject::new(),
                            pending_key: key,
                        });
                    }
                }
                b'"' => {
                    completed = Some(JsonValue::String(self.parse_string()?));
                }
                b't' => {
                    self.expect_bytes(b"true")?;
                    completed = Some(JsonValue::Bool(true));
                }
                b'f' => {
                    self.expect_bytes(b"false")?;
                    completed = Some(JsonValue::Bool(false));
                }
                b'n' => {
                    self.expect_bytes(b"null")?;
                    completed = Some(JsonValue::Null);
                }
                b'-' | b'0'..=b'9' => {
                    completed = Some(JsonValue::Number(self.parse_number()?));
                }
                _ => return Err(self.err("unexpected token")),
            }
        }
    }

    fn expect_bytes(&mut self, expected: &[u8]) -> GeosResult<()> {
        if self.bytes.get(self.pos..self.pos + expected.len()) == Some(expected) {
            self.pos += expected.len();
            Ok(())
        } else {
            Err(self.err("invalid literal"))
        }
    }

    fn parse_string(&mut self) -> GeosResult<String> {
        if self.peek() != Some(b'"') {
            return Err(self.err("expected '\"' to start string"));
        }
        self.pos += 1;

        let mut out = String::new();
        let mut chunk_start = self.pos;

        while self.pos < self.bytes.len() {
            let b = self.bytes[self.pos];
            match b {
                b'"' => {
                    out.push_str(&self.input[chunk_start..self.pos]);
                    self.pos += 1;
                    return Ok(out);
                }
                b'\\' => {
                    out.push_str(&self.input[chunk_start..self.pos]);
                    self.pos += 1;
                    let esc = self
                        .peek()
                        .ok_or_else(|| self.err("unterminated escape sequence"))?;
                    self.pos += 1;
                    match esc {
                        b'"' => out.push('"'),
                        b'\\' => out.push('\\'),
                        b'/' => out.push('/'),
                        b'b' => out.push('\u{0008}'),
                        b'f' => out.push('\u{000C}'),
                        b'n' => out.push('\n'),
                        b'r' => out.push('\r'),
                        b't' => out.push('\t'),
                        b'u' => {
                            let code = self.parse_hex4()?;
                            if (0xD800..=0xDBFF).contains(&code) {
                                // High surrogate: must be followed by \uXXXX low surrogate
                                if self.bytes.get(self.pos..self.pos + 2) != Some(b"\\u") {
                                    return Err(self.err("unpaired UTF-16 high surrogate"));
                                }
                                self.pos += 2;
                                let low = self.parse_hex4()?;
                                if !(0xDC00..=0xDFFF).contains(&low) {
                                    return Err(self.err("invalid UTF-16 low surrogate"));
                                }
                                let scalar = 0x10000
                                    + ((u32::from(code) - 0xD800) << 10)
                                    + (u32::from(low) - 0xDC00);
                                let ch = char::from_u32(scalar)
                                    .ok_or_else(|| self.err("invalid Unicode scalar"))?;
                                out.push(ch);
                            } else if (0xDC00..=0xDFFF).contains(&code) {
                                return Err(self.err("unpaired UTF-16 low surrogate"));
                            } else {
                                let ch = char::from_u32(u32::from(code))
                                    .ok_or_else(|| self.err("invalid Unicode scalar"))?;
                                out.push(ch);
                            }
                        }
                        _ => return Err(self.err("invalid string escape character")),
                    }
                    chunk_start = self.pos;
                }
                0x00..=0x1F => {
                    return Err(self.err("unescaped control character in string"));
                }
                _ => {
                    self.pos += 1;
                }
            }
        }

        Err(self.err("unterminated string"))
    }

    fn parse_hex4(&mut self) -> GeosResult<u16> {
        let slice = self
            .bytes
            .get(self.pos..self.pos + 4)
            .ok_or_else(|| self.err("incomplete \\uXXXX escape"))?;
        let mut acc: u16 = 0;
        for &b in slice {
            let digit = match b {
                b'0'..=b'9' => u16::from(b - b'0'),
                b'a'..=b'f' => u16::from(b - b'a' + 10),
                b'A'..=b'F' => u16::from(b - b'A' + 10),
                _ => return Err(self.err("invalid hex digit in \\uXXXX escape")),
            };
            acc = (acc << 4) | digit;
        }
        self.pos += 4;
        Ok(acc)
    }

    fn parse_number(&mut self) -> GeosResult<JsonNumber> {
        let start = self.pos;
        let negative = if self.peek() == Some(b'-') {
            self.pos += 1;
            true
        } else {
            false
        };

        // Integer part: '0' or [1-9][0-9]*
        match self.peek() {
            Some(b'0') => {
                self.pos += 1;
                if matches!(self.peek(), Some(b'0'..=b'9')) {
                    return Err(self.err("leading zeros are not allowed in JSON numbers"));
                }
            }
            Some(b'1'..=b'9') => {
                self.pos += 1;
                while matches!(self.peek(), Some(b'0'..=b'9')) {
                    self.pos += 1;
                }
            }
            _ => return Err(self.err("invalid JSON number")),
        }

        let mut is_float = false;

        // Fractional part
        if self.peek() == Some(b'.') {
            is_float = true;
            self.pos += 1;
            if !matches!(self.peek(), Some(b'0'..=b'9')) {
                return Err(self.err("expected digit after decimal point"));
            }
            while matches!(self.peek(), Some(b'0'..=b'9')) {
                self.pos += 1;
            }
        }

        // Exponent part
        if matches!(self.peek(), Some(b'e' | b'E')) {
            is_float = true;
            self.pos += 1;
            if matches!(self.peek(), Some(b'+' | b'-')) {
                self.pos += 1;
            }
            if !matches!(self.peek(), Some(b'0'..=b'9')) {
                return Err(self.err("expected digit in exponent"));
            }
            while matches!(self.peek(), Some(b'0'..=b'9')) {
                self.pos += 1;
            }
        }

        let slice = &self.input[start..self.pos];
        if !is_float {
            if negative {
                if let Ok(v) = slice.parse::<i64>() {
                    return Ok(JsonNumber::Int(v));
                }
            } else if let Ok(v) = slice.parse::<i64>() {
                return Ok(JsonNumber::Int(v));
            } else if let Ok(v) = slice.parse::<u64>() {
                return Ok(JsonNumber::Uint(v));
            }
        }

        let f: f64 = slice
            .parse()
            .map_err(|_| self.err("failed to parse JSON number"))?;
        if !f.is_finite() {
            return Err(self.err("JSON number out of IEEE-754 range"));
        }
        Ok(JsonNumber::Float(f))
    }
}

enum SerializeTask<'a> {
    Value(&'a JsonValue, usize),
    ArrayItems(&'a [JsonValue], usize, usize),
    ObjectItems(&'a [(String, JsonValue)], usize, usize),
    CloseContainer { ch: char, level: usize },
}

fn write_indent(out: &mut String, indent: usize, level: usize) {
    let total = indent.saturating_mul(level);
    for _ in 0..total {
        out.push(' ');
    }
}

fn write_escaped_string(out: &mut String, s: &str) {
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\u{0008}' => out.push_str("\\b"),
            '\u{000C}' => out.push_str("\\f"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => {
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out.push('"');
}

fn serialize_json(
    root: &JsonValue,
    indent: Option<usize>,
    strict: bool,
    max_depth: usize,
) -> GeosResult<String> {
    let mut out = String::new();
    let mut stack: Vec<SerializeTask<'_>> = vec![SerializeTask::Value(root, 0)];

    while let Some(task) = stack.pop() {
        match task {
            SerializeTask::CloseContainer { ch, level } => {
                if let Some(ind) = indent {
                    out.push('\n');
                    write_indent(&mut out, ind, level);
                }
                out.push(ch);
            }
            SerializeTask::Value(val, depth) => match val {
                JsonValue::Null => out.push_str("null"),
                JsonValue::Bool(true) => out.push_str("true"),
                JsonValue::Bool(false) => out.push_str("false"),
                JsonValue::Number(n) => match *n {
                    JsonNumber::Int(v) => {
                        let _ = write!(out, "{v}");
                    }
                    JsonNumber::Uint(v) => {
                        let _ = write!(out, "{v}");
                    }
                    JsonNumber::Float(v) => {
                        if v.is_finite() {
                            let _ = write!(out, "{v:?}");
                        } else if strict {
                            return Err(GeosError::illegal_argument(
                                "Cannot serialize non-finite floating-point value to strict JSON",
                            ));
                        } else {
                            out.push_str("null");
                        }
                    }
                },
                JsonValue::String(s) => write_escaped_string(&mut out, s),
                JsonValue::Array(arr) => {
                    if depth >= max_depth {
                        return Err(GeosError::illegal_argument(format!(
                            "JSON nesting depth exceeds maximum of {max_depth}"
                        )));
                    }
                    if arr.is_empty() {
                        out.push_str("[]");
                    } else {
                        out.push('[');
                        stack.push(SerializeTask::CloseContainer {
                            ch: ']',
                            level: depth,
                        });
                        stack.push(SerializeTask::ArrayItems(arr.as_slice(), 0, depth + 1));
                    }
                }
                JsonValue::Object(obj) => {
                    if depth >= max_depth {
                        return Err(GeosError::illegal_argument(format!(
                            "JSON nesting depth exceeds maximum of {max_depth}"
                        )));
                    }
                    if obj.is_empty() {
                        out.push_str("{}");
                    } else {
                        out.push('{');
                        stack.push(SerializeTask::CloseContainer {
                            ch: '}',
                            level: depth,
                        });
                        stack.push(SerializeTask::ObjectItems(obj.as_slice(), 0, depth + 1));
                    }
                }
            },
            SerializeTask::ArrayItems(items, idx, child_depth) => {
                if idx > 0 {
                    out.push(',');
                }
                if let Some(ind) = indent {
                    out.push('\n');
                    write_indent(&mut out, ind, child_depth);
                }
                if idx + 1 < items.len() {
                    stack.push(SerializeTask::ArrayItems(items, idx + 1, child_depth));
                }
                stack.push(SerializeTask::Value(&items[idx], child_depth));
            }
            SerializeTask::ObjectItems(entries, idx, child_depth) => {
                if idx > 0 {
                    out.push(',');
                }
                if let Some(ind) = indent {
                    out.push('\n');
                    write_indent(&mut out, ind, child_depth);
                }
                write_escaped_string(&mut out, &entries[idx].0);
                if indent.is_some() {
                    out.push_str(": ");
                } else {
                    out.push(':');
                }
                if idx + 1 < entries.len() {
                    stack.push(SerializeTask::ObjectItems(entries, idx + 1, child_depth));
                }
                stack.push(SerializeTask::Value(&entries[idx].1, child_depth));
            }
        }
    }

    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_primitives_and_numbers() {
        assert_eq!(parse_json("null").unwrap(), JsonValue::Null);
        assert_eq!(parse_json("true").unwrap(), JsonValue::Bool(true));
        assert_eq!(parse_json("false").unwrap(), JsonValue::Bool(false));
        assert_eq!(parse_json("  42 \n\t ").unwrap().as_i64(), Some(42));
        assert_eq!(parse_json("-42").unwrap().as_i64(), Some(-42));
        assert_eq!(parse_json("0").unwrap().as_i64(), Some(0));
        assert_eq!(parse_json("-0").unwrap().as_i64(), Some(0));
        assert_eq!(
            parse_json("18446744073709551615").unwrap().as_u64(),
            Some(u64::MAX)
        );
        assert_eq!(
            parse_json("-9223372036854775808").unwrap().as_i64(),
            Some(i64::MIN)
        );
        assert_eq!(parse_json("1.5").unwrap().as_f64(), Some(1.5));
        assert_eq!(parse_json("1e10").unwrap().as_f64(), Some(1e10));
        assert_eq!(parse_json("-2.5E-3").unwrap().as_f64(), Some(-0.0025));
        assert_eq!(parse_json("1e+2").unwrap().as_f64(), Some(100.0));
        assert_eq!(
            parse_json("99999999999999999999999999").unwrap().as_f64(),
            Some(1e26)
        );
    }

    #[test]
    fn parse_strings_escapes_and_surrogates() {
        assert_eq!(parse_json(r#""""#).unwrap().as_str(), Some(""));
        assert_eq!(
            parse_json(r#""hello \"world\" \\ \/ \b\f\n\r\t""#)
                .unwrap()
                .as_str(),
            Some("hello \"world\" \\ / \u{0008}\u{000C}\n\r\t")
        );
        // Basic multilingual plane \uXXXX
        assert_eq!(
            parse_json(r#""\u0041\u03B1""#).unwrap().as_str(),
            Some("Aα")
        );
        // UTF-16 surrogate pair for U+1F600 (😀 = D83D DE00)
        assert_eq!(
            parse_json(r#""\uD83D\uDE00""#).unwrap().as_str(),
            Some("😀")
        );
        // Escaped control chars roundtrip
        let ctrl = JsonValue::from("\x00\x01\x08\x0c\n\r\t\"\\");
        let dumped = ctrl.to_json_string();
        assert_eq!(dumped, r#""\u0000\u0001\b\f\n\r\t\"\\""#);
        assert_eq!(parse_json(&dumped).unwrap(), ctrl);
    }

    #[test]
    fn reject_invalid_json_strictly() {
        let invalid_cases = [
            "",
            "   ",
            "tru",
            "fals",
            "nul",
            "True",
            "NaN",
            "Infinity",
            "-Infinity",
            "+1",
            "01",
            "-01",
            ".5",
            "1.",
            "1e",
            "1e+",
            "1e1000",
            "-1e1000",
            "0x10",
            "'single'",
            "\"unterminated",
            "\"raw\nnewline\"",
            "\"raw\x00nul\"",
            "\"bad\\escape\"",
            "\"\\u123\"",
            "\"\\u123G\"",
            "\"\\uD83D\"",        // lone high surrogate
            "\"\\uD83D\\u0041\"", // high surrogate followed by non-low
            "\"\\uDE00\"",        // lone low surrogate
            "[1,]",               // trailing comma
            "[,1]",               // leading comma
            "[1 2]",              // missing comma
            "{\"a\":1,}",         // trailing comma
            "{a:1}",              // unquoted key
            "{\"a\" 1}",          // missing colon
            "{\"a\":}",           // missing value
            "1 2",                // trailing token
            "{} trailing",        // trailing text
            "[1, 2",              // unclosed array
            "{\"a\": 1",          // unclosed object
            "\x0c1",              // non-RFC whitespace (form feed)
        ];

        for case in invalid_cases {
            assert!(
                parse_json(case).is_err(),
                "Expected strict JSON parse error for: {case:?}"
            );
        }
    }

    #[test]
    fn enforce_nesting_depth_500() {
        // Depth 500 arrays: MUST succeed
        let ok_arr = format!(
            "{}{}",
            "[".repeat(MAX_JSON_DEPTH),
            "]".repeat(MAX_JSON_DEPTH)
        );
        let parsed = parse_json(&ok_arr).unwrap();
        assert_eq!(parsed.try_dump(None).unwrap(), ok_arr);

        // Depth 501 arrays: MUST fail
        let bad_arr = format!(
            "{}{}",
            "[".repeat(MAX_JSON_DEPTH + 1),
            "]".repeat(MAX_JSON_DEPTH + 1)
        );
        assert!(parse_json(&bad_arr).is_err());

        // Depth 500 objects: MUST succeed
        let ok_obj = format!(
            "{}1{}",
            "{\"a\":".repeat(MAX_JSON_DEPTH),
            "}".repeat(MAX_JSON_DEPTH)
        );
        let parsed_obj = parse_json(&ok_obj).unwrap();
        assert_eq!(parsed_obj.try_dump(None).unwrap(), ok_obj);

        // Depth 501 objects: MUST fail
        let bad_obj = format!(
            "{}1{}",
            "{\"a\":".repeat(MAX_JSON_DEPTH + 1),
            "}".repeat(MAX_JSON_DEPTH + 1)
        );
        assert!(parse_json(&bad_obj).is_err());

        // Very deep malicious input fails fast without stack overflow
        let huge = "[".repeat(100_000);
        assert!(parse_json(&huge).is_err());

        // Programmatically built deep structure drops cleanly and fails try_dump
        let mut deep = JsonValue::Null;
        for _ in 0..(MAX_JSON_DEPTH + 5) {
            deep = JsonValue::Array(vec![deep]);
        }
        assert!(deep.try_dump(None).is_err());
    }

    #[test]
    fn ordered_object_serialization_and_pretty_indent() {
        let mut obj = JsonObject::new();
        obj.insert("type", JsonValue::from("Point"));
        obj.insert(
            "coordinates",
            JsonValue::Array(vec![JsonValue::from(1.0_f64), JsonValue::from(2.5_f64)]),
        );
        let val = JsonValue::Object(obj);

        assert_eq!(
            val.to_json_string(),
            r#"{"type":"Point","coordinates":[1.0,2.5]}"#
        );
        assert_eq!(val.dump(-1), r#"{"type":"Point","coordinates":[1.0,2.5]}"#);

        let expected_pretty =
            "{\n  \"type\": \"Point\",\n  \"coordinates\": [\n    1.0,\n    2.5\n  ]\n}";
        assert_eq!(val.dump(2), expected_pretty);
        assert_eq!(val.to_json_string_pretty(2), expected_pretty);

        // indent == 0 keeps newlines and ": " without leading spaces
        let expected_indent0 = "{\n\"type\": \"Point\",\n\"coordinates\": [\n1.0,\n2.5\n]\n}";
        assert_eq!(val.dump(0), expected_indent0);

        // Empty containers stay inline even when pretty-printed
        let empty = parse_json(r#"{"a":[],"b":{}}"#).unwrap();
        assert_eq!(empty.dump(2), "{\n  \"a\": [],\n  \"b\": {}\n}");
    }

    #[test]
    fn large_object_index_and_order_preservation() {
        let mut obj = JsonObject::new();
        for i in 0..50 {
            obj.insert(format!("k{i:02}"), JsonValue::from(i as i64));
        }
        // Replace an existing key: preserves position, updates value
        let prev = obj.insert("k05", JsonValue::from(500_i64));
        assert_eq!(prev, Some(JsonValue::from(5_i64)));
        assert_eq!(obj.len(), 50);
        assert_eq!(obj.as_slice()[5].0, "k05");
        assert_eq!(obj.get("k05"), Some(&JsonValue::from(500_i64)));

        // Remove key: preserves relative order and lookup consistency
        assert_eq!(obj.remove("k20"), Some(JsonValue::from(20_i64)));
        assert!(!obj.contains_key("k20"));
        assert_eq!(obj.len(), 49);
        assert_eq!(obj.get("k49"), Some(&JsonValue::from(49_i64)));

        // Roundtrip serialization preserves order
        let json_str = JsonValue::Object(obj.clone()).to_json_string();
        let reparsed = parse_json(&json_str).unwrap();
        assert_eq!(reparsed, JsonValue::Object(obj));
    }

    #[test]
    fn non_finite_float_serialization_modes() {
        let nan_val = JsonValue::from(f64::NAN);
        let inf_val = JsonValue::from(f64::INFINITY);
        assert_eq!(nan_val.to_json_string(), "null");
        assert_eq!(inf_val.to_json_string(), "null");
        assert!(nan_val.try_dump(None).is_err());
        assert!(inf_val.try_dump(None).is_err());
    }
}
