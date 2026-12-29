//! WKT, WKB/HEXWKB, and GeoJSON codecs, configuration wrappers, and roundtrip helpers.
//!
//! Mirrors the C-API reader/writer surface (`GEOSWKTReader_*`, `GEOSWKTWriter_*`,
//! `GEOSWKBReader_*`, `GEOSWKBWriter_*`, `GEOSGeoJSONReader_*`, `GEOSGeoJSONWriter_*`,
//! `GEOSGeomFromWKT`, `GEOSGeomToWKT`, `GEOSGeomFromWKB_buf`, `GEOSGeomToWKB_buf`,
//! `GEOSGeomFromHEX_buf`, `GEOSGeomToHEX_buf`) in safe, stateless Rust with `Result` errors.

use crate::core::{GeosError, GeosResult};
use crate::geom::{Geometry, GeometryFactory};
pub use crate::io::{
    ByteOrder, GeoJSONFeature, GeoJSONFeatureCollection, GeoJSONReader, GeoJSONType, GeoJSONValue,
    GeoJSONWriter, WKBReader, WKBWriter, WKTReader, WKTWriter, WkbFlavor,
};

/// Input serialization format selector for [`read_geometry`].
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

/// Configuration for [`WKTWriter`] formatting and [`wkt_roundtrip`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct WktRoundtripOptions {
    /// Automatically repair structural issues such as unclosed polygon rings when reading WKT.
    pub fix_structure: bool,
    /// Maximum output coordinate dimension (`2`, `3`, or `4`). `None` uses GEOS default (`4`).
    pub output_dim: Option<u8>,
    /// Use legacy 3D/4D formatting (omitting `Z`/`ZM` tags while preserving `M`).
    pub old_3d: Option<bool>,
    /// Explicit rounding precision (`-1` derives precision from the geometry's `PrecisionModel`).
    pub rounding_precision: Option<i32>,
    /// Trim trailing zeros and unnecessary decimal points (default `true`).
    pub trim: Option<bool>,
    /// Remove empty Z/M dimensions containing only `NaN` (default `false`).
    pub remove_empty_dimensions: Option<bool>,
}

impl WktRoundtripOptions {
    /// Creates default WKT roundtrip options matching GEOS 3.15.1 defaults.
    #[inline]
    pub const fn new() -> Self {
        Self {
            fix_structure: false,
            output_dim: None,
            old_3d: None,
            rounding_precision: None,
            trim: None,
            remove_empty_dimensions: None,
        }
    }

    /// Configures a [`WKTWriter`] according to these options.
    pub fn build_writer(&self) -> GeosResult<WKTWriter> {
        let mut writer = WKTWriter::new();
        if let Some(dim) = self.output_dim {
            writer.set_output_dimension(dim)?;
        }
        if let Some(old_3d) = self.old_3d {
            writer.set_old_3d(old_3d);
        }
        if let Some(prec) = self.rounding_precision {
            writer.set_rounding_precision(prec);
        }
        if let Some(trim) = self.trim {
            writer.set_trim(trim);
        }
        if let Some(remove) = self.remove_empty_dimensions {
            writer.set_remove_empty_dimensions(remove);
        }
        Ok(writer)
    }

    /// Configures a [`WKTReader`] using `factory` and `self.fix_structure`.
    #[inline]
    pub fn build_reader(&self, factory: GeometryFactory) -> WKTReader {
        let mut reader = WKTReader::with_factory(factory);
        reader.set_fix_structure(self.fix_structure);
        reader
    }
}

/// Configuration for [`WKBWriter`] / [`WKBReader`] and [`wkb_roundtrip`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct WkbRoundtripOptions {
    /// Automatically repair structural issues such as unclosed rings when reading WKB.
    pub fix_structure: bool,
    /// Optional SRID to assign to the input geometry before serializing to WKB.
    pub srid: Option<i32>,
    /// Output byte order (`BigEndian`/XDR = 0, `LittleEndian`/NDR = 1). `None` uses machine order.
    pub byte_order: Option<ByteOrder>,
    /// Output WKB flavor (`Extended` = 1, `Iso` = 2). `None` uses `WkbFlavor::Extended`.
    pub flavor: Option<WkbFlavor>,
    /// Whether to include SRID in Extended WKB output. `None` uses `false`.
    pub include_srid: Option<bool>,
    /// Maximum output coordinate dimension (`2`, `3`, or `4`). `None` uses GEOS default (`4`).
    pub output_dim: Option<u8>,
}

impl WkbRoundtripOptions {
    /// Creates default WKB roundtrip options matching GEOS 3.15.1 defaults.
    #[inline]
    pub const fn new() -> Self {
        Self {
            fix_structure: false,
            srid: None,
            byte_order: None,
            flavor: None,
            include_srid: None,
            output_dim: None,
        }
    }

    /// Sets `byte_order` from a C-API integer (`0` = BigEndian/XDR, `1` = LittleEndian/NDR).
    pub fn with_byte_order_i32(mut self, byte_order: i32) -> GeosResult<Self> {
        self.byte_order = Some(ByteOrder::from_i32(byte_order)?);
        Ok(self)
    }

    /// Sets `flavor` from a C-API integer (`1` = Extended, `2` = ISO).
    pub fn with_flavor_i32(mut self, flavor: i32) -> GeosResult<Self> {
        self.flavor = Some(WkbFlavor::from_i32(flavor)?);
        Ok(self)
    }

    /// Configures a [`WKBWriter`] according to these options.
    pub fn build_writer(&self) -> GeosResult<WKBWriter> {
        let mut writer = WKBWriter::new();
        if let Some(dim) = self.output_dim {
            writer.set_output_dimension(dim)?;
        }
        if let Some(order) = self.byte_order {
            writer.set_byte_order(order);
        }
        if let Some(flavor) = self.flavor {
            writer.set_flavor(flavor);
        }
        if let Some(include_srid) = self.include_srid {
            writer.set_include_srid(include_srid);
        }
        Ok(writer)
    }

    /// Configures a [`WKBReader`] using `factory` and `self.fix_structure`.
    #[inline]
    pub fn build_reader(&self, factory: GeometryFactory) -> WKBReader {
        let mut reader = WKBReader::with_factory(factory);
        reader.set_fix_structure(self.fix_structure);
        reader
    }
}

/// Result of a WKB/HEXWKB write-and-read-back roundtrip.
#[derive(Debug, Clone)]
pub struct WkbRoundtripResult {
    /// Uppercase HEXWKB encoding of the geometry.
    pub hexwkb: String,
    /// Raw binary WKB bytes.
    pub wkb: Vec<u8>,
    /// Geometry reconstructed by reading back the serialized WKB.
    pub geometry: Geometry,
    /// SRID of the roundtripped geometry.
    pub srid: i32,
    /// Whether the roundtripped geometry carries Z ordinates.
    pub has_z: bool,
    /// Whether the roundtripped geometry carries M ordinates.
    pub has_m: bool,
    /// Coordinate dimension (`2`, `3`, or `4`) of the roundtripped geometry.
    pub coord_dim: u8,
    /// Canonical WKT (`rounding_precision=16, trim=true, output_dim=4`) of the roundtripped geometry.
    pub wkt: String,
}

/// Configuration for [`GeoJSONWriter`] and [`geojson_roundtrip`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GeoJsonRoundtripOptions {
    /// Maximum output coordinate dimension (`2` or `3`). `None` uses GEOS default (`3`).
    pub output_dim: Option<u8>,
    /// Indentation in spaces (`< 0` for compact single-line JSON, `>= 0` for pretty-printed JSON).
    pub indent: i32,
    /// Force RFC 7946 CCW exterior / CW interior ring orientation when writing polygons.
    pub force_ccw: bool,
}

impl Default for GeoJsonRoundtripOptions {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl GeoJsonRoundtripOptions {
    /// Creates default GeoJSON roundtrip options (`output_dim = None`, `indent = -1`, `force_ccw = false`).
    #[inline]
    pub const fn new() -> Self {
        Self {
            output_dim: None,
            indent: -1,
            force_ccw: false,
        }
    }

    /// Configures a [`GeoJSONWriter`] according to these options.
    pub fn build_writer(&self) -> GeosResult<GeoJSONWriter> {
        let mut writer = GeoJSONWriter::new();
        if let Some(dim) = self.output_dim {
            writer.set_output_dimension(dim)?;
        }
        writer.set_force_ccw(self.force_ccw);
        Ok(writer)
    }
}

/// Result of a GeoJSON write-and-read-back roundtrip.
#[derive(Debug, Clone)]
pub struct GeoJsonRoundtripResult {
    /// GeoJSON text formatted with the requested `indent` (`compact` when `indent < 0`).
    pub geojson: String,
    /// Compact single-line GeoJSON text.
    pub compact_geojson: String,
    /// Raw indented GeoJSON string when `indent >= 0`, otherwise `None`.
    pub raw: Option<String>,
    /// Geometry reconstructed by parsing back the emitted GeoJSON.
    pub geometry: Geometry,
    /// Canonical WKT (`rounding_precision=16, trim=true, output_dim=4`) of the roundtripped geometry.
    pub wkt: String,
}

// ============================================================================
// Direct Codec Convenience Functions
// ============================================================================

/// Parses a WKT string using the default [`GeometryFactory`] (`GEOSGeomFromWKT`).
#[inline]
pub fn geom_from_wkt(wkt: &str) -> GeosResult<Geometry> {
    WKTReader::new().read(wkt)
}

/// Parses a WKT string using a custom [`GeometryFactory`].
#[inline]
pub fn geom_from_wkt_with_factory(wkt: &str, factory: GeometryFactory) -> GeosResult<Geometry> {
    WKTReader::with_factory(factory).read(wkt)
}

/// Parses a WKT string using `factory` and `fix_structure`.
#[inline]
pub fn read_wkt_with_options(
    wkt: &str,
    factory: GeometryFactory,
    fix_structure: bool,
) -> GeosResult<Geometry> {
    let mut reader = WKTReader::with_factory(factory);
    reader.set_fix_structure(fix_structure);
    reader.read(wkt)
}

/// Serializes `geom` to compact WKT with GEOS 3.15.1 default writer settings (`GEOSGeomToWKT`).
#[inline]
pub fn geom_to_wkt(geom: &Geometry) -> String {
    WKTWriter::new().write(geom)
}

/// Serializes `geom` to canonical WKT with `rounding_precision = 16`, `trim = true`,
/// and `output_dimension = 4`.
pub fn write_canonical_wkt(geom: &Geometry) -> String {
    let mut writer = WKTWriter::new();
    writer.set_rounding_precision(16);
    writer.set_trim(true);
    let _ = writer.set_output_dimension(4);
    writer.write(geom)
}

/// Serializes `geom` to WKT using the provided [`WktRoundtripOptions`].
pub fn write_wkt_with_options(geom: &Geometry, opts: &WktRoundtripOptions) -> GeosResult<String> {
    let writer = opts.build_writer()?;
    Ok(writer.write(geom))
}

/// Parses binary WKB bytes using the default [`GeometryFactory`] (`GEOSGeomFromWKB_buf`).
#[inline]
pub fn geom_from_wkb(wkb: &[u8]) -> GeosResult<Geometry> {
    WKBReader::new().read(wkb)
}

/// Parses binary WKB bytes using a custom [`GeometryFactory`].
#[inline]
pub fn geom_from_wkb_with_factory(wkb: &[u8], factory: GeometryFactory) -> GeosResult<Geometry> {
    WKBReader::with_factory(factory).read(wkb)
}

/// Serializes `geom` to binary WKB bytes with default writer settings (`GEOSGeomToWKB_buf`).
#[inline]
pub fn geom_to_wkb(geom: &Geometry) -> GeosResult<Vec<u8>> {
    WKBWriter::new().write(geom)
}

/// Parses a HEXWKB string using the default [`GeometryFactory`] (`GEOSGeomFromHEX_buf`).
#[inline]
pub fn geom_from_hex_wkb(hex: &str) -> GeosResult<Geometry> {
    WKBReader::new().read_hex(hex)
}

/// Parses a HEXWKB string using a custom [`GeometryFactory`].
#[inline]
pub fn geom_from_hex_wkb_with_factory(hex: &str, factory: GeometryFactory) -> GeosResult<Geometry> {
    WKBReader::with_factory(factory).read_hex(hex)
}

/// Serializes `geom` to an uppercase HEXWKB string with default writer settings
/// (`GEOSGeomToHEX_buf`).
#[inline]
pub fn geom_to_hex_wkb(geom: &Geometry) -> GeosResult<String> {
    WKBWriter::new().write_hex(geom)
}

/// Parses a GeoJSON string (Geometry, Feature, or FeatureCollection) using the default
/// [`GeometryFactory`] (`GEOSGeoJSONReader_readGeometry`).
#[inline]
pub fn geom_from_geojson(geojson: &str) -> GeosResult<Geometry> {
    GeoJSONReader::new().read(geojson)
}

/// Parses a GeoJSON string using a custom [`GeometryFactory`].
#[inline]
pub fn geom_from_geojson_with_factory(
    geojson: &str,
    factory: GeometryFactory,
) -> GeosResult<Geometry> {
    GeoJSONReader::with_factory(factory).read(geojson)
}

/// Serializes `geom` to compact GeoJSON Geometry text (`GEOSGeoJSONWriter_writeGeometry` with
/// `indent = -1`).
#[inline]
pub fn geom_to_geojson(geom: &Geometry) -> GeosResult<String> {
    GeoJSONWriter::new().write(geom)
}

/// Serializes `geom` to GeoJSON Geometry text with `indent` (`< 0` for compact, `>= 0` for
/// pretty-printed output).
#[inline]
pub fn geom_to_geojson_formatted(geom: &Geometry, indent: i32) -> GeosResult<String> {
    GeoJSONWriter::new().write_formatted(geom, GeoJSONType::Geometry, indent)
}

/// Reads a geometry from text according to `format` (`Auto` treats leading `'0'` as HEXWKB,
/// otherwise WKT).
pub fn read_geometry(
    input: &str,
    format: InputFormat,
    factory: GeometryFactory,
) -> GeosResult<Geometry> {
    match format {
        InputFormat::Auto => {
            if input.trim_start().starts_with('0') {
                WKBReader::with_factory(factory).read_hex(input.trim())
            } else {
                WKTReader::with_factory(factory).read(input)
            }
        }
        InputFormat::Wkt => WKTReader::with_factory(factory).read(input),
        InputFormat::HexWkb => WKBReader::with_factory(factory).read_hex(input.trim()),
        InputFormat::GeoJson => GeoJSONReader::with_factory(factory).read(input),
    }
}

// ============================================================================
// Structured Roundtrip Helpers
// ============================================================================

/// Reads `wkt` and serializes it back to WKT using `opts` and the default [`GeometryFactory`].
#[inline]
pub fn wkt_roundtrip(wkt: &str, opts: &WktRoundtripOptions) -> GeosResult<String> {
    wkt_roundtrip_with_factory(wkt, GeometryFactory::new(), opts)
}

/// Reads `wkt` with `factory` and serializes it back to WKT using `opts`.
pub fn wkt_roundtrip_with_factory(
    wkt: &str,
    factory: GeometryFactory,
    opts: &WktRoundtripOptions,
) -> GeosResult<String> {
    let reader = opts.build_reader(factory);
    let writer = opts.build_writer()?;
    let geom = reader.read(wkt)?;
    Ok(writer.write(&geom))
}

/// Writes `geom` to WKB/HEXWKB according to `opts` and parses it back, returning metadata and
/// canonical WKT.
pub fn wkb_roundtrip(
    geom: &Geometry,
    opts: &WkbRoundtripOptions,
) -> GeosResult<WkbRoundtripResult> {
    wkb_roundtrip_with_factory(geom, geom.factory(), opts)
}

/// Writes `geom` to WKB/HEXWKB according to `opts` and parses it back with `read_factory`.
pub fn wkb_roundtrip_with_factory(
    geom: &Geometry,
    read_factory: GeometryFactory,
    opts: &WkbRoundtripOptions,
) -> GeosResult<WkbRoundtripResult> {
    let writer = opts.build_writer()?;
    let reader = opts.build_reader(read_factory);

    let wkb = if let Some(srid) = opts.srid {
        let mut owned = geom.clone();
        owned.set_srid(srid);
        writer.write(&owned)?
    } else {
        writer.write(geom)?
    };

    let hexwkb = WKBReader::print_hex(&wkb);
    let roundtripped = reader.read_hex(&hexwkb)?;
    let wkt = write_canonical_wkt(&roundtripped);

    Ok(WkbRoundtripResult {
        hexwkb,
        wkb,
        srid: roundtripped.srid(),
        has_z: roundtripped.has_z(),
        has_m: roundtripped.has_m(),
        coord_dim: roundtripped.coordinate_dimension(),
        wkt,
        geometry: roundtripped,
    })
}

/// Reads a HEXWKB string using `opts.fix_structure` and `factory`, then performs a full WKB
/// roundtrip via [`wkb_roundtrip_with_factory`].
pub fn wkb_roundtrip_hex(
    hex: &str,
    factory: GeometryFactory,
    opts: &WkbRoundtripOptions,
) -> GeosResult<WkbRoundtripResult> {
    let reader = opts.build_reader(factory);
    let geom = reader.read_hex(hex.trim())?;
    wkb_roundtrip_with_factory(&geom, factory, opts)
}

/// Writes `geom` to GeoJSON according to `opts` and parses it back, returning the serialized
/// GeoJSON, optional indented `raw` form, reconstructed geometry, and canonical WKT.
pub fn geojson_roundtrip(
    geom: &Geometry,
    opts: &GeoJsonRoundtripOptions,
) -> GeosResult<GeoJsonRoundtripResult> {
    geojson_roundtrip_with_factory(geom, geom.factory(), opts)
}

/// Writes `geom` to GeoJSON according to `opts` and parses it back with `read_factory`.
pub fn geojson_roundtrip_with_factory(
    geom: &Geometry,
    read_factory: GeometryFactory,
    opts: &GeoJsonRoundtripOptions,
) -> GeosResult<GeoJsonRoundtripResult> {
    let writer = opts.build_writer()?;
    let compact_geojson = writer.write_formatted(geom, GeoJSONType::Geometry, -1)?;
    let (geojson, raw) = if opts.indent >= 0 {
        let formatted = writer.write_formatted(geom, GeoJSONType::Geometry, opts.indent)?;
        (formatted.clone(), Some(formatted))
    } else {
        (compact_geojson.clone(), None)
    };

    let reader = GeoJSONReader::with_factory(read_factory);
    let roundtripped = reader.read(&geojson)?;
    let wkt = write_canonical_wkt(&roundtripped);

    Ok(GeoJsonRoundtripResult {
        geojson,
        compact_geojson,
        raw,
        wkt,
        geometry: roundtripped,
    })
}

/// Parses a GeoJSON string with `factory`, then performs a full GeoJSON roundtrip via
/// [`geojson_roundtrip_with_factory`].
pub fn geojson_roundtrip_str(
    geojson_text: &str,
    factory: GeometryFactory,
    opts: &GeoJsonRoundtripOptions,
) -> GeosResult<GeoJsonRoundtripResult> {
    let reader = GeoJSONReader::with_factory(factory);
    let geom = reader.read(geojson_text)?;
    geojson_roundtrip_with_factory(&geom, factory, opts)
}

/// Validates a C-API WKB byte order integer (`0` = BigEndian, `1` = LittleEndian).
#[inline]
pub fn byte_order_from_i32(value: i32) -> GeosResult<ByteOrder> {
    ByteOrder::from_i32(value)
}

/// Validates a C-API WKB flavor integer (`1` = Extended, `2` = ISO).
#[inline]
pub fn wkb_flavor_from_i32(value: i32) -> GeosResult<WkbFlavor> {
    WkbFlavor::from_i32(value)
}

/// Parses an [`InputFormat`] from a case-insensitive string (`"auto"`, `"wkt"`, `"hexwkb"`,
/// `"geojson"`).
pub fn parse_input_format(s: &str) -> GeosResult<InputFormat> {
    match s.to_ascii_lowercase().as_str() {
        "auto" => Ok(InputFormat::Auto),
        "wkt" => Ok(InputFormat::Wkt),
        "hexwkb" | "wkb" => Ok(InputFormat::HexWkb),
        "geojson" => Ok(InputFormat::GeoJson),
        other => Err(GeosError::illegal_argument(format!(
            "Unsupported geometry input format: {other}"
        ))),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::PrecisionModel;
    use crate::geom::GeometryTypeId;

    #[test]
    fn wkt_roundtrip_options_and_fix_structure() {
        let unclosed = "POLYGON ((0 0, 4 0, 4 4, 0 4))";
        assert!(wkt_roundtrip(unclosed, &WktRoundtripOptions::default()).is_err());

        let opts = WktRoundtripOptions {
            fix_structure: true,
            output_dim: Some(2),
            old_3d: Some(false),
            rounding_precision: Some(2),
            trim: Some(false),
            remove_empty_dimensions: None,
        };
        let out = wkt_roundtrip(unclosed, &opts).unwrap();
        assert_eq!(
            out,
            "POLYGON ((0.00 0.00, 4.00 0.00, 4.00 4.00, 0.00 4.00, 0.00 0.00))"
        );

        // Old3D & outputDim clamping
        let zm = "POINT ZM (1 2 3 4)";
        let old3d_opts = WktRoundtripOptions {
            output_dim: Some(3),
            old_3d: Some(true),
            trim: Some(true),
            ..WktRoundtripOptions::default()
        };
        assert_eq!(wkt_roundtrip(zm, &old3d_opts).unwrap(), "POINT (1 2 3)");

        // Invalid output_dim returns clean error
        let bad_opts = WktRoundtripOptions {
            output_dim: Some(5),
            ..WktRoundtripOptions::default()
        };
        assert!(wkt_roundtrip("POINT (1 2)", &bad_opts).is_err());
    }

    #[test]
    fn wkb_roundtrip_srid_byte_orders_flavors_and_dimensions() {
        let pt_zm = geom_from_wkt("POINT ZM (1.5 2.5 3.5 4.5)").unwrap();

        let opts = WkbRoundtripOptions {
            fix_structure: false,
            srid: Some(4326),
            byte_order: Some(ByteOrder::LittleEndian),
            flavor: Some(WkbFlavor::Extended),
            include_srid: Some(true),
            output_dim: Some(4),
        };
        let res = wkb_roundtrip(&pt_zm, &opts).unwrap();
        assert_eq!(res.srid, 4326);
        assert!(res.has_z);
        assert!(res.has_m);
        assert_eq!(res.coord_dim, 4);
        assert_eq!(res.wkt, "POINT ZM (1.5 2.5 3.5 4.5)");
        assert!(res.hexwkb.starts_with("01"));

        // ISO flavor omits SRID; BigEndian starts with "00"; output_dim=3 drops M
        let iso_opts = WkbRoundtripOptions::new()
            .with_byte_order_i32(0)
            .unwrap()
            .with_flavor_i32(2)
            .unwrap();
        let iso_opts = WkbRoundtripOptions {
            srid: Some(4326),
            include_srid: Some(true),
            output_dim: Some(3),
            ..iso_opts
        };
        let iso_res = wkb_roundtrip(&pt_zm, &iso_opts).unwrap();
        assert_eq!(iso_res.srid, 0);
        assert!(iso_res.has_z);
        assert!(!iso_res.has_m);
        assert_eq!(iso_res.coord_dim, 3);
        assert!(iso_res.hexwkb.starts_with("00"));
        assert_eq!(iso_res.wkt, "POINT Z (1.5 2.5 3.5)");

        // Auto-format detection: HEXWKB starts with '0', WKT does not
        let auto_hex =
            read_geometry(&res.hexwkb, InputFormat::Auto, GeometryFactory::new()).unwrap();
        assert_eq!(auto_hex.srid(), 4326);
        assert!(auto_hex.equals_identical(&pt_zm));

        let auto_wkt =
            read_geometry("POINT (7 8)", InputFormat::Auto, GeometryFactory::new()).unwrap();
        assert_eq!(auto_wkt.geometry_type_id(), GeometryTypeId::Point);
    }

    #[test]
    fn geojson_roundtrip_indent_dimensions_and_curved_error() {
        let pt_z = geom_from_wkt("POINT Z (10 20 30)").unwrap();

        let compact = geojson_roundtrip(&pt_z, &GeoJsonRoundtripOptions::default()).unwrap();
        assert!(compact.raw.is_none());
        assert!(!compact.geojson.contains('\n'));
        assert_eq!(compact.wkt, "POINT Z (10 20 30)");

        let pretty = geojson_roundtrip(
            &pt_z,
            &GeoJsonRoundtripOptions {
                output_dim: Some(2),
                indent: 2,
                force_ccw: false,
            },
        )
        .unwrap();
        assert!(pretty.raw.as_ref().unwrap().contains('\n'));
        assert_eq!(pretty.wkt, "POINT (10 20)");
        assert_eq!(
            pretty.compact_geojson,
            r#"{"type":"Point","coordinates":[10.0,20.0]}"#
        );

        // Curved geometries fail cleanly in GeoJSON
        let arc = geom_from_wkt("CIRCULARSTRING (0 0, 1 1, 2 0)").unwrap();
        assert!(geojson_roundtrip(&arc, &GeoJsonRoundtripOptions::default()).is_err());

        // Custom factory preserves PrecisionModel and SRID on GeoJSON read, and rounds WKT read
        let fixed_gf = GeometryFactory::with_precision_and_srid(PrecisionModel::fixed(10.0), 4326);
        let fixed_res = geojson_roundtrip_str(
            r#"{"type":"Point","coordinates":[1.26,3.74]}"#,
            fixed_gf,
            &GeoJsonRoundtripOptions::default(),
        )
        .unwrap();
        assert_eq!(fixed_res.geometry.srid(), 4326);
        assert_eq!(fixed_res.geometry.precision_model().scale(), 10.0);
        assert_eq!(fixed_res.wkt, "POINT (1.26 3.74)");

        let fixed_wkt = wkt_roundtrip_with_factory(
            "POINT (1.26 3.74)",
            fixed_gf,
            &WktRoundtripOptions::default(),
        )
        .unwrap();
        assert_eq!(fixed_wkt, "POINT (1.3 3.7)");
    }

    #[test]
    fn input_format_parsing_and_error_handling() {
        assert_eq!(parse_input_format("auto").unwrap(), InputFormat::Auto);
        assert_eq!(parse_input_format("WKT").unwrap(), InputFormat::Wkt);
        assert_eq!(parse_input_format("hexwkb").unwrap(), InputFormat::HexWkb);
        assert_eq!(parse_input_format("GeoJSON").unwrap(), InputFormat::GeoJson);
        assert!(parse_input_format("shapefile").is_err());

        // Malformed inputs return clean Err (never panic)
        assert!(geom_from_wkt("NOT A GEOMETRY").is_err());
        assert!(geom_from_hex_wkb("0101").is_err());
        assert!(geom_from_geojson("{").is_err());
    }
}
