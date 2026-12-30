//! WKT, WKB/HEXWKB, and GeoJSON codecs and configuration wrappers.
//!
//! Mirrors the C-API reader/writer surface (`GEOSWKTReader_*`, `GEOSWKTWriter_*`,
//! `GEOSWKBReader_*`, `GEOSWKBWriter_*`, `GEOSGeoJSONReader_*`, `GEOSGeoJSONWriter_*`,
//! `GEOSGeomFromWKT`, `GEOSGeomToWKT`, `GEOSGeomFromWKB_buf`, `GEOSGeomToWKB_buf`,
//! `GEOSGeomFromHEX_buf`, `GEOSGeomToHEX_buf`) in safe, stateless Rust with `Result` errors.

use crate::core::GeosResult;
use crate::geom::{Geometry, GeometryFactory};
pub use crate::io::{
    ByteOrder, GeoJsonFeature, GeoJsonFeatureCollection, GeoJsonReader, GeoJsonType, GeoJsonValue,
    GeoJsonWriter, WkbFlavor, WkbReader, WkbWriter, WktReader, WktWriter,
};

// ============================================================================
// Direct Codec Convenience Functions
// ============================================================================

/// Parses a WKT string using the default [`GeometryFactory`] (`GEOSGeomFromWKT`).
#[inline]
pub fn geom_from_wkt(wkt: &str) -> GeosResult<Geometry> {
    WktReader::new().read(wkt)
}

/// Parses a WKT string using a custom [`GeometryFactory`].
#[inline]
pub fn geom_from_wkt_with_factory(wkt: &str, factory: GeometryFactory) -> GeosResult<Geometry> {
    WktReader::with_factory(factory).read(wkt)
}

/// Serializes `geom` to compact WKT with GEOS 3.15.1 default writer settings (`GEOSGeomToWKT`).
#[inline]
pub fn geom_to_wkt(geom: &Geometry) -> String {
    WktWriter::new().write(geom)
}

/// Serializes `geom` to canonical WKT with `rounding_precision = 16`, `trim = true`,
/// and `output_dimension = 4`.
pub fn write_canonical_wkt(geom: &Geometry) -> String {
    let mut writer = WktWriter::new();
    writer.set_rounding_precision(16);
    writer.set_trim(true);
    let _ = writer.set_output_dimension(4);
    writer.write(geom)
}

/// Parses binary WKB bytes using the default [`GeometryFactory`] (`GEOSGeomFromWKB_buf`).
#[inline]
pub fn geom_from_wkb(wkb: &[u8]) -> GeosResult<Geometry> {
    WkbReader::new().read(wkb)
}

/// Parses binary WKB bytes using a custom [`GeometryFactory`].
#[inline]
pub fn geom_from_wkb_with_factory(wkb: &[u8], factory: GeometryFactory) -> GeosResult<Geometry> {
    WkbReader::with_factory(factory).read(wkb)
}

/// Serializes `geom` to binary WKB bytes with default writer settings (`GEOSGeomToWKB_buf`).
#[inline]
pub fn geom_to_wkb(geom: &Geometry) -> GeosResult<Vec<u8>> {
    WkbWriter::new().write(geom)
}

/// Parses a HEXWKB string using the default [`GeometryFactory`] (`GEOSGeomFromHEX_buf`).
#[inline]
pub fn geom_from_hex_wkb(hex: &str) -> GeosResult<Geometry> {
    WkbReader::new().read_hex(hex)
}

/// Parses a HEXWKB string using a custom [`GeometryFactory`].
#[inline]
pub fn geom_from_hex_wkb_with_factory(hex: &str, factory: GeometryFactory) -> GeosResult<Geometry> {
    WkbReader::with_factory(factory).read_hex(hex)
}

/// Serializes `geom` to an uppercase HEXWKB string with default writer settings
/// (`GEOSGeomToHEX_buf`).
#[inline]
pub fn geom_to_hex_wkb(geom: &Geometry) -> GeosResult<String> {
    WkbWriter::new().write_hex(geom)
}

/// Parses a GeoJSON string (Geometry, Feature, or FeatureCollection) using the default
/// [`GeometryFactory`] (`GEOSGeoJSONReader_readGeometry`).
#[inline]
pub fn geom_from_geojson(geojson: &str) -> GeosResult<Geometry> {
    GeoJsonReader::new().read(geojson)
}

/// Parses a GeoJSON string using a custom [`GeometryFactory`].
#[inline]
pub fn geom_from_geojson_with_factory(
    geojson: &str,
    factory: GeometryFactory,
) -> GeosResult<Geometry> {
    GeoJsonReader::with_factory(factory).read(geojson)
}

/// Serializes `geom` to compact GeoJSON Geometry text (`GEOSGeoJSONWriter_writeGeometry` with
/// `indent = -1`).
#[inline]
pub fn geom_to_geojson(geom: &Geometry) -> GeosResult<String> {
    GeoJsonWriter::new().write(geom)
}

/// Serializes `geom` to GeoJSON Geometry text with `indent` (`< 0` for compact, `>= 0` for
/// pretty-printed output).
#[inline]
pub fn geom_to_geojson_formatted(geom: &Geometry, indent: i32) -> GeosResult<String> {
    GeoJsonWriter::new().write_formatted(geom, GeoJsonType::Geometry, indent)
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::PrecisionModel;

    #[test]
    fn wkt_wkb_and_geojson_codecs() {
        let pt_zm = geom_from_wkt("POINT ZM (1.5 2.5 3.5 4.5)").unwrap();
        assert_eq!(write_canonical_wkt(&pt_zm), "POINT ZM (1.5 2.5 3.5 4.5)");

        let wkb = geom_to_wkb(&pt_zm).unwrap();
        let from_wkb = geom_from_wkb(&wkb).unwrap();
        assert!(pt_zm.equals_identical(&from_wkb));

        let hex = geom_to_hex_wkb(&pt_zm).unwrap();
        let from_hex = geom_from_hex_wkb(&hex).unwrap();
        assert!(pt_zm.equals_identical(&from_hex));

        let pt_z = geom_from_wkt("POINT Z (10 20 30)").unwrap();
        let gj = geom_to_geojson(&pt_z).unwrap();
        assert!(!gj.contains('\n'));
        assert!(pt_z.equals_identical(&geom_from_geojson(&gj).unwrap()));

        let pretty = geom_to_geojson_formatted(&pt_z, 2).unwrap();
        assert!(pretty.contains('\n'));

        let fixed_gf = GeometryFactory::with_precision_and_srid(PrecisionModel::fixed(10.0), 4326);
        let fixed_pt = geom_from_wkt_with_factory("POINT (1.26 3.74)", fixed_gf).unwrap();
        assert_eq!(fixed_pt.srid(), 4326);
        assert_eq!(geom_to_wkt(&fixed_pt), "POINT (1.3 3.7)");

        let fixed_from_wkb = geom_from_wkb_with_factory(&wkb, fixed_gf).unwrap();
        assert_eq!(fixed_from_wkb.precision_model().scale(), 10.0);
        let fixed_from_hex = geom_from_hex_wkb_with_factory(&hex, fixed_gf).unwrap();
        assert_eq!(fixed_from_hex.precision_model().scale(), 10.0);
        let fixed_from_gj = geom_from_geojson_with_factory(&gj, fixed_gf).unwrap();
        assert_eq!(fixed_from_gj.srid(), 4326);

        assert_eq!(byte_order_from_i32(0).unwrap(), ByteOrder::BigEndian);
        assert_eq!(byte_order_from_i32(1).unwrap(), ByteOrder::LittleEndian);
        assert!(byte_order_from_i32(2).is_err());

        assert_eq!(wkb_flavor_from_i32(1).unwrap(), WkbFlavor::Extended);
        assert_eq!(wkb_flavor_from_i32(2).unwrap(), WkbFlavor::Iso);
        assert!(wkb_flavor_from_i32(3).is_err());

        // Malformed inputs return clean Err (never panic)
        assert!(geom_from_wkt("NOT A GEOMETRY").is_err());
        assert!(geom_from_hex_wkb("0101").is_err());
        assert!(geom_from_geojson("{").is_err());
    }
}
