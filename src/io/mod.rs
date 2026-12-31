//! WKT, WKB/HEXWKB, and GeoJSON codecs for `geos-rs`.
//!
//! Provides zero-dependency, 100% safe-Rust, wasm32-compatible readers, writers, and stream
//! codecs matching GEOS 3.15.1 semantics:
//! - Well-Known Text ([`WktReader`], [`WktWriter`], [`WktStreamReader`]) with ISO/Old3D
//!   dimensions, `rounding_precision`, `trim`, `output_dimension`, `fix_structure`, and
//!   nesting depth limit `<= 100`.
//! - Well-Known Binary and HEXWKB ([`WkbReader`], [`WkbWriter`], [`WkbStreamReader`]) with
//!   NDR/XDR byte orders, ISO/Extended flavors, SRID support, `fix_structure`, canonical quiet
//!   NaN (`0x7ff8000000000000`) for `POINT EMPTY`, OOM-bomb count checks, and nesting depth
//!   limit `<= 100`.
//! - GeoJSON ([`GeoJsonReader`], [`GeoJsonWriter`], [`GeoJsonFeature`],
//!   [`GeoJsonFeatureCollection`], [`GeoJsonValue`]) backed by a strict iterative RFC 8259
//!   JSON parser/serializer enforcing nesting depth `<= 500`.
//!
//! # Example
//!
//! ```rust
//! use geos_rs::io::{GeoJsonReader, GeoJsonWriter, WkbReader, WkbWriter, WktReader};
//!
//! let geom = WktReader::new().read("POLYGON ((0 0, 4 0, 4 4, 0 4, 0 0))")?;
//! let wkb = WkbWriter::new().write(&geom)?;
//! let from_wkb = WkbReader::new().read(&wkb)?;
//! let geojson = GeoJsonWriter::new().write(&from_wkb)?;
//! let from_geojson = GeoJsonReader::new().read(&geojson)?;
//! assert!(geom.equals_topo(&from_geojson)?);
//! # Ok::<(), geos_rs::GeosError>(())
//! ```

#![forbid(unsafe_code)]

#[allow(dead_code, unused_imports)]
pub(crate) mod byte_order;
pub(crate) mod geojson;
#[allow(dead_code, unused_imports)]
pub(crate) mod json;
#[allow(dead_code, unused_imports)]
pub(crate) mod ordinates;
#[allow(dead_code, unused_imports)]
pub(crate) mod tokenizer;
pub(crate) mod wkb;
pub(crate) mod wkt;
#[allow(dead_code, unused_imports)]
pub(crate) mod writer;

pub use byte_order::{ByteOrder, WkbFlavor};
pub use geojson::{
    GeoJsonFeature, GeoJsonFeatureCollection, GeoJsonReader, GeoJsonType, GeoJsonValue,
    GeoJsonWriter,
};
pub use wkb::{WkbReader, WkbStreamReader, WkbWriter};
pub use wkt::{WktReader, WktStreamReader, WktWriter};

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;
    use std::io::Cursor;

    use crate::core::{CoordinateSequence, CoordinateXY, PrecisionModel};
    use crate::geom::{Geometry, GeometryFactory, GeometryTypeId};

    use super::byte_order::{wkb_constants, WkbType, WKB_QUIET_NAN_BITS};
    use super::geojson::reader::MAX_PARSE_DEPTH as MAX_GEOJSON_PARSE_DEPTH;
    use super::json::{parse_json, MAX_JSON_DEPTH};
    use super::wkb::reader::MAX_PARSE_DEPTH as MAX_WKB_PARSE_DEPTH;
    use super::wkt::reader::MAX_PARSE_DEPTH as MAX_WKT_PARSE_DEPTH;
    use super::*;

    fn assert_send_sync<T: Send + Sync>() {}

    #[test]
    fn codec_types_are_send_and_sync_and_deterministic_across_threads() {
        assert_send_sync::<WktReader>();
        assert_send_sync::<WktWriter>();
        assert_send_sync::<WkbReader>();
        assert_send_sync::<WkbWriter>();
        assert_send_sync::<GeoJsonReader>();
        assert_send_sync::<GeoJsonWriter>();

        let wkt_reader = WktReader::new();
        let wkt_writer = WktWriter::new();
        let wkb_reader = WkbReader::new();
        let wkb_writer = WkbWriter::new();
        let gj_reader = GeoJsonReader::new();
        let gj_writer = GeoJsonWriter::new();

        let sample = "GEOMETRYCOLLECTION (POINT Z (1 2 3), POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0), (2 2, 2 8, 8 8, 8 2, 2 2)), MULTILINESTRING ((0 0, 1 1), (2 2, 3 3)))";
        let baseline_geom = wkt_reader.read(sample).unwrap();
        let baseline_wkt = wkt_writer.write(&baseline_geom);
        let baseline_hex = wkb_writer.write_hex(&baseline_geom).unwrap();
        let baseline_gj = gj_writer.write(&baseline_geom).unwrap();

        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4)
                .map(|_| {
                    s.spawn(|| {
                        let g = wkt_reader.read(sample).unwrap();
                        let hex = wkb_writer.write_hex(&g).unwrap();
                        let g_wkb = wkb_reader.read_hex(&hex).unwrap();
                        let gj = gj_writer.write(&g_wkb).unwrap();
                        let g_gj = gj_reader.read(&gj).unwrap();
                        let wkt = wkt_writer.write(&g_gj);
                        (wkt, hex, gj)
                    })
                })
                .collect();

            for handle in handles {
                let (wkt, hex, gj) = handle.join().unwrap();
                assert_eq!(wkt, baseline_wkt);
                assert_eq!(hex, baseline_hex);
                assert_eq!(gj, baseline_gj);
            }
        });
    }

    #[test]
    fn all_13_geometry_types_cross_codec_roundtrip_2d_z_m_zm_and_empty() {
        let wkt_reader = WktReader::new();
        let wkt_writer = WktWriter::new();
        let wkb_reader = WkbReader::new();

        let cases: &[(&str, GeometryTypeId, bool)] = &[
            // 2D non-empty across all 13 geometry types
            ("POINT (1.5 -2.25)", GeometryTypeId::Point, false),
            (
                "LINESTRING (0 0, 1 2, 3 4)",
                GeometryTypeId::LineString,
                false,
            ),
            (
                "LINEARRING (0 0, 4 0, 4 4, 0 4, 0 0)",
                GeometryTypeId::LinearRing,
                true,
            ),
            (
                "POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0), (2 2, 2 4, 4 4, 4 2, 2 2))",
                GeometryTypeId::Polygon,
                false,
            ),
            (
                "MULTIPOINT ((0 0), (1 1), EMPTY)",
                GeometryTypeId::MultiPoint,
                false,
            ),
            (
                "MULTILINESTRING ((0 0, 1 1), (2 2, 3 3))",
                GeometryTypeId::MultiLineString,
                false,
            ),
            (
                "MULTIPOLYGON (((0 0, 4 0, 4 4, 0 4, 0 0)), ((10 10, 12 10, 12 12, 10 12, 10 10)))",
                GeometryTypeId::MultiPolygon,
                false,
            ),
            (
                "GEOMETRYCOLLECTION (POINT (1 2), LINESTRING (0 0, 1 1), CIRCULARSTRING (0 0, 1 1, 2 0))",
                GeometryTypeId::GeometryCollection,
                false,
            ),
            (
                "CIRCULARSTRING (0 0, 1 1, 2 0)",
                GeometryTypeId::CircularString,
                false,
            ),
            (
                "COMPOUNDCURVE (CIRCULARSTRING (0 0, 1 1, 2 0), (2 0, 4 0))",
                GeometryTypeId::CompoundCurve,
                false,
            ),
            (
                "CURVEPOLYGON (COMPOUNDCURVE (CIRCULARSTRING (0 0, 4 4, 8 0), (8 0, 0 0)), (2 0.5, 3 1.5, 4 0.5, 2 0.5))",
                GeometryTypeId::CurvePolygon,
                false,
            ),
            (
                "MULTICURVE ((0 0, 5 5), CIRCULARSTRING (4 0, 4 4, 8 4))",
                GeometryTypeId::MultiCurve,
                false,
            ),
            (
                "MULTISURFACE (((0 0, 4 0, 4 4, 0 4, 0 0)), CURVEPOLYGON (CIRCULARSTRING (10 10, 14 14, 18 10, 14 6, 10 10)))",
                GeometryTypeId::MultiSurface,
                false,
            ),
            // Z, M, ZM variants
            ("POINT Z (1 2 3)", GeometryTypeId::Point, false),
            ("POINT M (1 2 4)", GeometryTypeId::Point, false),
            ("POINT ZM (1 2 3 4)", GeometryTypeId::Point, false),
            (
                "LINESTRING Z (0 0 1, 2 3 4)",
                GeometryTypeId::LineString,
                false,
            ),
            (
                "LINESTRING M (0 0 10, 2 3 20)",
                GeometryTypeId::LineString,
                false,
            ),
            (
                "LINESTRING ZM (0 0 1 10, 2 3 4 20)",
                GeometryTypeId::LineString,
                false,
            ),
            (
                "CIRCULARSTRING ZM (0 0 1 10, 1 1 2 20, 2 0 3 30)",
                GeometryTypeId::CircularString,
                false,
            ),
            (
                "POLYGON ZM ((0 0 1 10, 4 0 1 10, 4 4 1 10, 0 4 1 10, 0 0 1 10))",
                GeometryTypeId::Polygon,
                false,
            ),
            // EMPTY across all 13 types + Z/M/ZM empty
            ("POINT EMPTY", GeometryTypeId::Point, false),
            ("POINT Z EMPTY", GeometryTypeId::Point, false),
            ("POINT M EMPTY", GeometryTypeId::Point, false),
            ("POINT ZM EMPTY", GeometryTypeId::Point, false),
            ("LINESTRING EMPTY", GeometryTypeId::LineString, false),
            ("LINESTRING ZM EMPTY", GeometryTypeId::LineString, false),
            ("LINEARRING EMPTY", GeometryTypeId::LinearRing, true),
            ("POLYGON EMPTY", GeometryTypeId::Polygon, false),
            ("MULTIPOINT EMPTY", GeometryTypeId::MultiPoint, false),
            (
                "MULTILINESTRING EMPTY",
                GeometryTypeId::MultiLineString,
                false,
            ),
            ("MULTIPOLYGON EMPTY", GeometryTypeId::MultiPolygon, false),
            (
                "GEOMETRYCOLLECTION EMPTY",
                GeometryTypeId::GeometryCollection,
                false,
            ),
            (
                "CIRCULARSTRING EMPTY",
                GeometryTypeId::CircularString,
                false,
            ),
            ("COMPOUNDCURVE EMPTY", GeometryTypeId::CompoundCurve, false),
            ("CURVEPOLYGON EMPTY", GeometryTypeId::CurvePolygon, false),
            ("MULTICURVE EMPTY", GeometryTypeId::MultiCurve, false),
            ("MULTISURFACE EMPTY", GeometryTypeId::MultiSurface, false),
        ];

        let configs = [
            (ByteOrder::LittleEndian, WkbFlavor::Extended),
            (ByteOrder::BigEndian, WkbFlavor::Extended),
            (ByteOrder::LittleEndian, WkbFlavor::Iso),
            (ByteOrder::BigEndian, WkbFlavor::Iso),
        ];

        for &(wkt, expected_type, is_linear_ring) in cases {
            let geom = wkt_reader
                .read(wkt)
                .unwrap_or_else(|e| panic!("WktReader failed on `{wkt}`: {e}"));
            assert_eq!(geom.geometry_type_id(), expected_type);

            // WKT roundtrip
            let written_wkt = wkt_writer.write(&geom);
            let reparsed_wkt = wkt_reader
                .read(&written_wkt)
                .unwrap_or_else(|e| panic!("WKT re-parse failed on `{written_wkt}`: {e}"));
            assert!(
                geom.equals_identical(&reparsed_wkt),
                "WKT roundtrip mismatch for `{wkt}` -> `{written_wkt}`"
            );

            // WKB and HEXWKB roundtrip across all byte orders and flavors
            for &(order, flavor) in &configs {
                let writer = WkbWriter::with_options(4, order, false, flavor).unwrap();
                let bytes = writer.write(&geom).unwrap();
                let hex = writer.write_hex(&geom).unwrap();
                assert_eq!(hex, WkbReader::print_hex(&bytes));

                let from_bin = wkb_reader.read(&bytes).unwrap_or_else(|e| {
                    panic!("WKB read failed for `{wkt}` ({order:?}/{flavor:?}): {e}")
                });
                let from_hex = wkb_reader.read_hex(&hex).unwrap_or_else(|e| {
                    panic!("HEXWKB read failed for `{wkt}` ({order:?}/{flavor:?}): {e}")
                });

                assert!(from_bin.equals_identical(&from_hex));
                if is_linear_ring {
                    // Per WKB spec & GEOS, LinearRing serializes as LineString (type 2).
                    assert_eq!(from_bin.geometry_type_id(), GeometryTypeId::LineString);
                    assert_eq!(from_bin.num_points(), geom.num_points());
                } else {
                    assert!(
                        geom.equals_identical(&from_bin),
                        "WKB roundtrip mismatch for `{wkt}` ({order:?}/{flavor:?}): got `{}`",
                        wkt_writer.write(&from_bin)
                    );
                }
            }
        }
    }

    #[test]
    fn point_empty_wkb_writes_exact_quiet_nan_bits_in_all_dimensions_and_byte_orders() {
        let wkt_reader = WktReader::new();
        let wkb_reader = WkbReader::new();

        for (wkt, expected_dims) in [
            ("POINT EMPTY", 2usize),
            ("POINT Z EMPTY", 3usize),
            ("POINT M EMPTY", 3usize),
            ("POINT ZM EMPTY", 4usize),
        ] {
            let geom = wkt_reader.read(wkt).unwrap();
            for order in [ByteOrder::LittleEndian, ByteOrder::BigEndian] {
                for flavor in [WkbFlavor::Extended, WkbFlavor::Iso] {
                    let writer = WkbWriter::with_options(4, order, false, flavor).unwrap();
                    let bytes = writer.write(&geom).unwrap();
                    assert_eq!(bytes.len(), 1 + 4 + expected_dims * 8);

                    for d in 0..expected_dims {
                        let start = 5 + d * 8;
                        let chunk: [u8; 8] = bytes[start..start + 8].try_into().unwrap();
                        let bits = match order {
                            ByteOrder::LittleEndian => u64::from_le_bytes(chunk),
                            ByteOrder::BigEndian => u64::from_be_bytes(chunk),
                        };
                        assert_eq!(
                            bits, WKB_QUIET_NAN_BITS,
                            "Non-canonical NaN bits for `{wkt}` ({order:?}/{flavor:?}) ordinate {d}"
                        );
                    }

                    let parsed = wkb_reader.read(&bytes).unwrap();
                    assert!(parsed.is_empty());
                    assert_eq!(parsed.has_z(), geom.has_z());
                    assert_eq!(parsed.has_m(), geom.has_m());
                }
            }
        }
    }

    #[test]
    fn geojson_cross_codec_roundtrip_features_indent_and_curved_rejection() {
        let wkt_reader = WktReader::new();
        let wkt_writer = WktWriter::new();
        let gj_reader = GeoJsonReader::new();
        let gj_writer = GeoJsonWriter::new();

        let standard_wkts = [
            "POINT (1.5 -2.5)",
            "POINT Z (1 2 3)",
            "POINT EMPTY",
            "LINESTRING (0 0, 1 1, 2 0)",
            "LINESTRING Z (0 0 1, 1 1 2)",
            "LINESTRING EMPTY",
            "POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0), (2 2, 2 4, 4 4, 4 2, 2 2))",
            "POLYGON EMPTY",
            "MULTIPOINT ((0 0), (3 4))",
            "MULTIPOINT EMPTY",
            "MULTILINESTRING ((0 0, 1 1), (2 2, 3 3))",
            "MULTILINESTRING EMPTY",
            "MULTIPOLYGON (((0 0, 4 0, 4 4, 0 4, 0 0)), ((6 6, 8 6, 8 8, 6 8, 6 6)))",
            "MULTIPOLYGON EMPTY",
            "GEOMETRYCOLLECTION (POINT (1 2), LINESTRING (0 0, 2 2))",
            "GEOMETRYCOLLECTION EMPTY",
        ];

        for wkt in standard_wkts {
            let geom = wkt_reader.read(wkt).unwrap();
            for indent in [-1, 0, 2] {
                let json = gj_writer
                    .write_formatted(&geom, GeoJsonType::Geometry, indent)
                    .unwrap();
                if indent >= 0 {
                    assert!(json.contains('\n'));
                } else {
                    assert!(!json.contains('\n'));
                }
                let roundtripped = gj_reader.read(&json).unwrap();
                assert!(
                    geom.equals_identical(&roundtripped),
                    "GeoJSON roundtrip mismatch for `{wkt}` (indent={indent}): `{}` vs `{}`",
                    wkt_writer.write(&geom),
                    wkt_writer.write(&roundtripped)
                );
            }

            // Feature and FeatureCollection wrappers
            let feature_json = gj_writer
                .write_with_type(&geom, GeoJsonType::Feature)
                .unwrap();
            let from_feature = gj_reader.read(&feature_json).unwrap();
            assert!(geom.equals_identical(&from_feature));

            let fc_json = gj_writer
                .write_with_type(&geom, GeoJsonType::FeatureCollection)
                .unwrap();
            let from_fc = gj_reader.read(&fc_json).unwrap();
            assert_eq!(
                from_fc.geometry_type_id(),
                GeometryTypeId::GeometryCollection
            );
            assert_eq!(from_fc.num_geometries(), 1);
            assert!(geom.equals_identical(&from_fc.geometry_n(0).unwrap().to_owned_geometry()));
        }

        // FeatureCollection struct roundtrip with rich properties and indent
        let mut props = BTreeMap::new();
        props.insert(
            "name".to_owned(),
            GeoJsonValue::String("parcel-1".to_owned()),
        );
        props.insert("area".to_owned(), GeoJsonValue::Number(42.5));
        props.insert("active".to_owned(), GeoJsonValue::Boolean(true));
        props.insert("note".to_owned(), GeoJsonValue::Null);
        props.insert(
            "tags".to_owned(),
            GeoJsonValue::Array(vec![
                GeoJsonValue::String("a".to_owned()),
                GeoJsonValue::Number(7.0),
            ]),
        );

        let pt = wkt_reader.read("POINT Z (10 20 30)").unwrap();
        let fc = GeoJsonFeatureCollection::new(vec![GeoJsonFeature::with_id(
            pt.clone(),
            props.clone(),
            "feat-42",
        )]);
        let fc_pretty = gj_writer
            .write_feature_collection_formatted(&fc, 2)
            .unwrap();
        assert!(fc_pretty.contains('\n'));
        let parsed_fc = gj_reader.read_features(&fc_pretty).unwrap();
        assert_eq!(parsed_fc.len(), 1);
        assert_eq!(parsed_fc.features()[0].id(), "feat-42");
        assert_eq!(parsed_fc.features()[0].properties(), &props);
        assert!(parsed_fc.features()[0].geometry().equals_identical(&pt));

        // Output dimension 2 drops Z
        let mut gj_writer_2d = GeoJsonWriter::new();
        gj_writer_2d.set_output_dimension(2).unwrap();
        assert!(gj_writer_2d.set_output_dimension(4).is_err());
        let pt_2d_json = gj_writer_2d.write(&pt).unwrap();
        assert_eq!(pt_2d_json, r#"{"type":"Point","coordinates":[10.0,20.0]}"#);

        // Curved geometries are rejected cleanly by GeoJsonWriter
        for curved_wkt in [
            "CIRCULARSTRING (0 0, 1 1, 2 0)",
            "COMPOUNDCURVE ((0 0, 1 0), CIRCULARSTRING (1 0, 2 1, 3 0))",
            "CURVEPOLYGON (CIRCULARSTRING (0 0, 4 4, 8 0, 4 -4, 0 0))",
            "MULTICURVE (CIRCULARSTRING (0 0, 1 1, 2 0))",
            "MULTISURFACE (CURVEPOLYGON (CIRCULARSTRING (0 0, 4 4, 8 0, 4 -4, 0 0)))",
        ] {
            let g = wkt_reader.read(curved_wkt).unwrap();
            assert!(
                gj_writer.write(&g).is_err(),
                "GeoJsonWriter must reject curved geometry `{curved_wkt}`"
            );
        }
    }

    #[test]
    fn precision_models_wkt_options_and_fix_structure() {
        // FIXED precision model (scale = 10 -> 1 decimal place) rounds X/Y only, preserving Z/M
        let fixed_factory =
            GeometryFactory::with_precision_and_srid(PrecisionModel::fixed(10.0), 4326);
        let wkt_reader = WktReader::with_factory(fixed_factory);
        let wkb_reader = WkbReader::with_factory(fixed_factory);

        let g_wkt = wkt_reader.read("POINT ZM (1.26 3.74 5.555 9.999)").unwrap();
        assert_eq!(g_wkt.srid(), 4326);
        let c = g_wkt.as_point().unwrap().coordinates().get_xyzm(0);
        assert_eq!(c.x, 1.3);
        assert_eq!(c.y, 3.7);
        assert_eq!(c.z, 5.555);
        assert_eq!(c.m, 9.999);

        // WkbReader with the same fixed PrecisionModel produces identical rounding on XY only
        let full_geom = WktReader::new()
            .read("POINT ZM (1.26 3.74 5.555 9.999)")
            .unwrap();
        let raw_wkb = WkbWriter::new().write(&full_geom).unwrap();
        let g_wkb = wkb_reader.read(&raw_wkb).unwrap();
        assert!(g_wkt.equals_identical(&g_wkb));

        // FLOATING_SINGLE precision model rounds XY to f32 precision
        let single_factory =
            GeometryFactory::with_precision_model(PrecisionModel::floating_single());
        let single_reader = WktReader::with_factory(single_factory);
        let g_single = single_reader
            .read("POINT (1.123456789012345 2.987654321098765)")
            .unwrap();
        let cs = g_single.as_point().unwrap().coordinate().unwrap();
        assert_eq!(cs.x, (1.123456789012345_f64 as f32) as f64);
        assert_eq!(cs.y, (2.987654321098765_f64 as f32) as f64);

        // WktWriter precision, trim, old3d, outputDim, and -0.0 normalization
        let mut wkt_writer = WktWriter::new();
        wkt_writer.set_rounding_precision(Some(2));
        wkt_writer.set_trim(false);
        let pt_neg_zero = WktReader::new().read("POINT (-0.0 1.5)").unwrap();
        assert_eq!(wkt_writer.write(&pt_neg_zero), "POINT (0.00 1.50)");

        wkt_writer.set_trim(true);
        assert_eq!(wkt_writer.write(&pt_neg_zero), "POINT (0 1.5)");

        // Old3D vs ISO tags
        let pt_z = WktReader::new().read("POINT Z (1 2 3)").unwrap();
        let pt_m = WktReader::new().read("POINT M (1 2 4)").unwrap();
        let mut old3d_writer = WktWriter::new();
        old3d_writer.set_old_3d(true);
        assert_eq!(old3d_writer.write(&pt_z), "POINT (1 2 3)");
        assert_eq!(old3d_writer.write(&pt_m), "POINT M (1 2 4)");

        // output_dimension clamps ZM -> XYZ -> XY
        let pt_zm = WktReader::new().read("POINT ZM (1 2 3 4)").unwrap();
        let mut dim_writer = WktWriter::new();
        dim_writer.set_output_dimension(3).unwrap();
        assert_eq!(dim_writer.write(&pt_zm), "POINT Z (1 2 3)");
        dim_writer.set_output_dimension(2).unwrap();
        assert_eq!(dim_writer.write(&pt_zm), "POINT (1 2)");
        assert!(dim_writer.set_output_dimension(1).is_err());
        assert!(dim_writer.set_output_dimension(5).is_err());

        // fix_structure in WktReader
        let unclosed_wkt = "POLYGON ((0 0, 4 0, 4 4, 0 4))";
        let mut wkt_r = WktReader::new();
        assert!(wkt_r.read(unclosed_wkt).is_err());
        wkt_r.set_fix_structure(true);
        let fixed_poly = wkt_r.read(unclosed_wkt).unwrap();
        assert_eq!(fixed_poly.geometry_type_id(), GeometryTypeId::Polygon);
        assert_eq!(fixed_poly.num_points(), 5);

        // fix_structure in WkbReader for unclosed polygon ring
        let mut unclosed_wkb = Vec::new();
        unclosed_wkb.push(wkb_constants::WKB_NDR);
        unclosed_wkb.extend_from_slice(&3u32.to_le_bytes()); // Polygon
        unclosed_wkb.extend_from_slice(&1u32.to_le_bytes()); // 1 ring
        unclosed_wkb.extend_from_slice(&4u32.to_le_bytes()); // 4 coords (unclosed)
        for (x, y) in [(0.0_f64, 0.0_f64), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0)] {
            unclosed_wkb.extend_from_slice(&x.to_le_bytes());
            unclosed_wkb.extend_from_slice(&y.to_le_bytes());
        }
        let mut wkb_r = WkbReader::new();
        assert!(wkb_r.read(&unclosed_wkb).is_err());
        wkb_r.set_fix_structure(true);
        let fixed_wkb_poly = wkb_r.read(&unclosed_wkb).unwrap();
        assert!(fixed_wkb_poly.equals_identical(&fixed_poly));
    }

    #[test]
    fn wkb_srid_flavors_output_dim_and_stream_readers() {
        let gf = GeometryFactory::with_srid(3857);
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(100.0, 200.0)).into();
        let ls: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 5.0),
            ]))
            .unwrap()
            .into();

        // Extended WKB with include_srid = true preserves SRID; ISO omits SRID
        let ewkb_writer =
            WkbWriter::with_options(4, ByteOrder::LittleEndian, true, WkbFlavor::Extended).unwrap();
        let iso_writer =
            WkbWriter::with_options(4, ByteOrder::BigEndian, true, WkbFlavor::Iso).unwrap();

        let ewkb_bytes = ewkb_writer.write(&pt).unwrap();
        let iso_bytes = iso_writer.write(&pt).unwrap();
        let wkb_reader = WkbReader::new();

        let parsed_ewkb = wkb_reader.read(&ewkb_bytes).unwrap();
        assert_eq!(parsed_ewkb.srid(), 3857);
        let parsed_iso = wkb_reader.read(&iso_bytes).unwrap();
        assert_eq!(parsed_iso.srid(), 0);

        // WkbWriter output_dimension drops M before Z
        let pt_zm = WktReader::new().read("POINT ZM (1 2 3 4)").unwrap();
        let wkb_3d =
            WkbWriter::with_options(3, ByteOrder::LittleEndian, false, WkbFlavor::Iso).unwrap();
        let parsed_3d = wkb_reader.read(&wkb_3d.write(&pt_zm).unwrap()).unwrap();
        assert!(parsed_3d.has_z());
        assert!(!parsed_3d.has_m());
        assert_eq!(WktWriter::new().write(&parsed_3d), "POINT Z (1 2 3)");

        // WkbStreamReader reads newline-delimited HEXWKB stream
        let hex_stream = format!(
            "{}\n{}\n",
            ewkb_writer.write_hex(&pt).unwrap(),
            ewkb_writer.write_hex(&ls).unwrap()
        );
        let wkb_geoms: Vec<Geometry> = WkbStreamReader::new(Cursor::new(hex_stream))
            .collect::<Result<Vec<_>, _>>()
            .unwrap();
        assert_eq!(wkb_geoms.len(), 2);
        assert!(wkb_geoms[0].equals_identical(&pt));
        assert!(wkb_geoms[1].equals_identical(&ls));

        // WktStreamReader reads formatted multi-line WKT and EMPTY geometries
        let wkt_writer = WktWriter::new();
        let poly = WktReader::new()
            .read("POLYGON ((0 0, 4 0, 4 4, 0 4, 0 0))")
            .unwrap();
        let wkt_stream = format!(
            "{}\n\nPOINT EMPTY\n{}\n",
            wkt_writer.write_formatted(&poly),
            wkt_writer.write(&ls)
        );
        let mut sr = WktStreamReader::new(Cursor::new(wkt_stream));
        let g1 = sr.next_geometry().unwrap().unwrap();
        let g2 = sr.next_geometry().unwrap().unwrap();
        let g3 = sr.next_geometry().unwrap().unwrap();
        assert!(sr.next_geometry().unwrap().is_none());
        assert!(g1.equals_identical(&poly));
        assert!(g2.is_empty() && g2.geometry_type_id() == GeometryTypeId::Point);
        assert!(g3.equals_identical(&ls));
    }

    #[test]
    fn oom_bomb_counts_and_truncated_wkb_rejected_cleanly() {
        let wkb_reader = WkbReader::new();

        // Craft minimal OOM-bomb payloads claiming u32::MAX elements for every counted WKB type
        let counted_types = [
            WkbType::LineString,
            WkbType::Polygon,
            WkbType::MultiPoint,
            WkbType::MultiLineString,
            WkbType::MultiPolygon,
            WkbType::GeometryCollection,
            WkbType::CircularString,
            WkbType::CompoundCurve,
            WkbType::CurvePolygon,
            WkbType::MultiCurve,
            WkbType::MultiSurface,
        ];

        for wkb_type in counted_types {
            for order in [ByteOrder::LittleEndian, ByteOrder::BigEndian] {
                let mut payload = Vec::with_capacity(9);
                payload.push(order.as_u8());
                let code = wkb_type.as_u32();
                match order {
                    ByteOrder::LittleEndian => {
                        payload.extend_from_slice(&code.to_le_bytes());
                        payload.extend_from_slice(&u32::MAX.to_le_bytes());
                    }
                    ByteOrder::BigEndian => {
                        payload.extend_from_slice(&code.to_be_bytes());
                        payload.extend_from_slice(&u32::MAX.to_be_bytes());
                    }
                }
                assert!(
                    wkb_reader.read(&payload).is_err(),
                    "OOM bomb accepted for {wkb_type:?} ({order:?})"
                );
                let hex = WkbReader::print_hex(&payload);
                assert!(
                    wkb_reader.read_hex(&hex).is_err(),
                    "HEX OOM bomb accepted for {wkb_type:?} ({order:?})"
                );
            }
        }

        // Polygon claiming 1 ring with u32::MAX vertices
        let mut poly_ring_bomb = Vec::new();
        poly_ring_bomb.push(wkb_constants::WKB_NDR);
        poly_ring_bomb.extend_from_slice(&WkbType::Polygon.as_u32().to_le_bytes());
        poly_ring_bomb.extend_from_slice(&1u32.to_le_bytes());
        poly_ring_bomb.extend_from_slice(&u32::MAX.to_le_bytes());
        assert!(wkb_reader.read(&poly_ring_bomb).is_err());

        // Truncation fuzzing: every strict prefix of a valid complex WKB must return Err without panic
        let complex = WktReader::new()
            .read("GEOMETRYCOLLECTION (POINT (1 2), POLYGON ((0 0, 2 0, 2 2, 0 2, 0 0)), CURVEPOLYGON (CIRCULARSTRING (0 0, 2 2, 4 0, 2 -2, 0 0)))")
            .unwrap();
        let full_wkb = WkbWriter::new().write(&complex).unwrap();
        for prefix_len in 0..full_wkb.len() {
            assert!(
                wkb_reader.read(&full_wkb[..prefix_len]).is_err(),
                "Truncated WKB of length {prefix_len}/{} unexpectedly succeeded",
                full_wkb.len()
            );
        }

        // Odd-length / invalid HEXWKB and malformed WKT
        assert!(wkb_reader.read_hex("010100000").is_err());
        assert!(wkb_reader.read_hex("ZZZZ").is_err());
        assert!(WktReader::new().read("POINT (1 2) EXTRA").is_err());
        assert!(WktReader::new().read("POINT (1)").is_err());
        assert!(WktReader::new().read("UNKNOWN (0 0)").is_err());
    }

    #[test]
    fn nesting_depth_limits_enforced_across_wkt_wkb_and_geojson() {
        assert_eq!(MAX_WKT_PARSE_DEPTH, 100);
        assert_eq!(MAX_WKB_PARSE_DEPTH, 100);
        assert_eq!(MAX_GEOJSON_PARSE_DEPTH, 100);
        assert_eq!(MAX_JSON_DEPTH, 500);

        // 1. WKT: depth 100 allowed, depth 101 rejected
        let wkt_reader = WktReader::new();
        let make_nested_wkt = |depth: usize| -> String {
            let mut s = String::new();
            for _ in 0..(depth - 1) {
                s.push_str("GEOMETRYCOLLECTION (");
            }
            s.push_str("POINT (0 0)");
            for _ in 0..(depth - 1) {
                s.push(')');
            }
            s
        };
        assert!(wkt_reader
            .read(&make_nested_wkt(MAX_WKT_PARSE_DEPTH))
            .is_ok());
        assert!(wkt_reader
            .read(&make_nested_wkt(MAX_WKT_PARSE_DEPTH + 1))
            .is_err());

        // 2. WKB and HEXWKB (both NDR and XDR): depth 100 allowed, depth 101 rejected
        let wkb_reader = WkbReader::new();
        let make_nested_wkb = |depth: usize, order: ByteOrder| -> Vec<u8> {
            let mut buf = Vec::new();
            for _ in 0..(depth - 1) {
                buf.push(order.as_u8());
                let gc_code = WkbType::GeometryCollection.as_u32();
                match order {
                    ByteOrder::LittleEndian => {
                        buf.extend_from_slice(&gc_code.to_le_bytes());
                        buf.extend_from_slice(&1u32.to_le_bytes());
                    }
                    ByteOrder::BigEndian => {
                        buf.extend_from_slice(&gc_code.to_be_bytes());
                        buf.extend_from_slice(&1u32.to_be_bytes());
                    }
                }
            }
            // Innermost Point (0, 0)
            buf.push(order.as_u8());
            let pt_code = WkbType::Point.as_u32();
            match order {
                ByteOrder::LittleEndian => {
                    buf.extend_from_slice(&pt_code.to_le_bytes());
                    buf.extend_from_slice(&0.0_f64.to_le_bytes());
                    buf.extend_from_slice(&0.0_f64.to_le_bytes());
                }
                ByteOrder::BigEndian => {
                    buf.extend_from_slice(&pt_code.to_be_bytes());
                    buf.extend_from_slice(&0.0_f64.to_be_bytes());
                    buf.extend_from_slice(&0.0_f64.to_be_bytes());
                }
            }
            buf
        };

        for order in [ByteOrder::LittleEndian, ByteOrder::BigEndian] {
            let ok_wkb = make_nested_wkb(MAX_WKB_PARSE_DEPTH, order);
            let bad_wkb = make_nested_wkb(MAX_WKB_PARSE_DEPTH + 1, order);
            assert!(wkb_reader.read(&ok_wkb).is_ok());
            assert!(wkb_reader.read(&bad_wkb).is_err());
            assert!(wkb_reader.read_hex(&WkbReader::print_hex(&ok_wkb)).is_ok());
            assert!(wkb_reader
                .read_hex(&WkbReader::print_hex(&bad_wkb))
                .is_err());
        }

        // 3. GeoJSON geometry recursion: depth 100 allowed, depth 101 rejected
        let gj_reader = GeoJsonReader::new();
        let make_nested_gj = |depth: usize| -> String {
            let prefix = r#"{"type":"GeometryCollection","geometries":["#;
            let suffix = "]}";
            format!(
                "{}{}{}",
                prefix.repeat(depth - 1),
                r#"{"type":"Point","coordinates":[0,0]}"#,
                suffix.repeat(depth - 1)
            )
        };
        assert!(gj_reader
            .read(&make_nested_gj(MAX_GEOJSON_PARSE_DEPTH))
            .is_ok());
        assert!(gj_reader
            .read(&make_nested_gj(MAX_GEOJSON_PARSE_DEPTH + 1))
            .is_err());

        // 4. Strict JSON nesting limit: depth 500 allowed, depth 501 rejected
        let ok_json = format!(
            "{}{}",
            "[".repeat(MAX_JSON_DEPTH),
            "]".repeat(MAX_JSON_DEPTH)
        );
        let bad_json = format!(
            "{}{}",
            "[".repeat(MAX_JSON_DEPTH + 1),
            "]".repeat(MAX_JSON_DEPTH + 1)
        );
        assert!(parse_json(&ok_json).is_ok());
        assert!(parse_json(&bad_json).is_err());

        // GeoJSON with deeply nested foreign member hits the 500 JSON container ceiling
        let ok_gj_extra = format!(
            r#"{{"type":"Point","coordinates":[0,0],"meta":{}{}}}"#,
            "[".repeat(MAX_JSON_DEPTH - 1),
            "]".repeat(MAX_JSON_DEPTH - 1)
        );
        let bad_gj_extra = format!(
            r#"{{"type":"Point","coordinates":[0,0],"meta":{}{}}}"#,
            "[".repeat(MAX_JSON_DEPTH),
            "]".repeat(MAX_JSON_DEPTH)
        );
        assert!(gj_reader.read(&ok_gj_extra).is_ok());
        assert!(gj_reader.read(&bad_gj_extra).is_err());
    }
}
