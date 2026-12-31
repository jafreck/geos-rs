//! External integration tests compiled strictly against `geos_rs`'s public API.
//!
//! Because integration tests live outside the `geos_rs` crate, they cannot access `pub(crate)`
//! items and verify that all public signatures, return types, iterators, builders, and module
//! re-exports are usable by downstream callers without visibility leaks.

#![forbid(unsafe_code)]

use std::collections::BTreeMap;

use geos_rs::buffer::{BufferParameters, EndCapStyle, JoinStyle};
use geos_rs::capi;
use geos_rs::cluster::{ClusterInfo, ClustersIter, CLUSTER_NONE};
use geos_rs::context::{crate_version, geos_version, version_info, GeosContext};
use geos_rs::coord::{
    BoundaryNodeRule, CoordinateArrays, CoordinateSequence, CoordinateSequenceIter,
    CoordinateSequenceSegments, CoordinateXY, CoordinateXYZM, CurveToLineParams, Dimension,
    Location, PrecisionModel,
};
use geos_rs::coverage::{CoverageCleanParams, OverlapMergeStrategy, SnappingDistance};
use geos_rs::error::{GeosError, GeosResult};
use geos_rs::geom::{
    AsGeometryRef, CircularString, CompoundCurve, Curve, CurveMut, CurvePolygon, CurveRef,
    Geometry, GeometryCollection, GeometryFactory, GeometryIter, GeometryMut, GeometryRef,
    GeometryTypeId, LineString, LinearRing, MultiCurve, MultiLineString, MultiPoint, MultiPolygon,
    MultiSurface, Point, Polygon, SimpleCurve, SimpleCurveMut, SimpleCurveRef, Surface, SurfaceMut,
    SurfaceRef,
};
use geos_rs::index::{StrTree, StrTreeIter};
use geos_rs::io::{
    ByteOrder, GeoJsonFeature, GeoJsonFeatureCollection, GeoJsonReader, GeoJsonType, GeoJsonValue,
    GeoJsonWriter, WkbFlavor, WkbReader, WkbWriter, WktReader, WktWriter,
};
use geos_rs::prep::{OwnedPreparedGeometry, PreparedGeometry};
use geos_rs::{
    ConcaveHullOfPolygonsOptions, IsValidOptions, MakeValidMethod, MakeValidParams,
    MinimumBoundingCircleResult, PrecisionOptions, Simplicity, Validity, VoronoiOptions,
};

fn assert_send_sync_static<T: Send + Sync + 'static>() {}

fn parse(wkt: &str) -> Geometry {
    wkt.parse().expect("valid WKT")
}

#[test]
fn public_surface_traits_types_and_send_sync_bounds() {
    assert_send_sync_static::<Geometry>();
    assert_send_sync_static::<OwnedPreparedGeometry>();
    assert_send_sync_static::<CoordinateSequence>();
    assert_send_sync_static::<GeosContext>();
    assert_send_sync_static::<WktReader>();
    assert_send_sync_static::<WktWriter>();
    assert_send_sync_static::<WkbReader>();
    assert_send_sync_static::<WkbWriter>();
    assert_send_sync_static::<GeoJsonReader>();
    assert_send_sync_static::<GeoJsonWriter>();
    assert_send_sync_static::<StrTree<usize>>();

    assert!(!crate_version().is_empty());
    assert!(!geos_version().is_empty());
    assert_eq!(version_info().crate_version, crate_version());
    assert_eq!(CLUSTER_NONE, usize::MAX);

    // Exercise *Ref / *Mut view types from crate root & geom module
    let mut poly = Geometry::rectangle(0.0, 0.0, 4.0, 4.0);
    let _: GeometryRef<'_> = poly.as_ref();
    let _: GeometryMut<'_> = poly.as_mut();
    let mut line = parse("LINESTRING (0 0, 2 2)");
    if let Geometry::LineString(ref mut ls) = line {
        let mut sc: SimpleCurve = ls.clone().into();
        let _: SimpleCurveRef<'_> = sc.as_ref();
        let _: SimpleCurveMut<'_> = sc.as_mut();
        let mut c: Curve = ls.clone().into();
        let _: CurveRef<'_> = c.as_ref();
        let _: CurveMut<'_> = c.as_mut();
    }
    if let Geometry::Polygon(ref p) = poly {
        let mut s: Surface = p.clone().into();
        let _: SurfaceRef<'_> = s.as_ref();
        let _: SurfaceMut<'_> = s.as_mut();
    }

    // Verify #[non_exhaustive] GeosError matches cleanly with wildcard
    let err: GeosError = Geometry::from_wkt("NOT A WKT").unwrap_err();
    let is_parse = matches!(err, GeosError::Parse(_) | _);
    assert!(is_parse);

    // Verify public iterators
    let gc = parse("GEOMETRYCOLLECTION (POINT (0 0), LINESTRING (0 0, 1 1))");
    let iter: GeometryIter<'_> = gc.geometries();
    assert_eq!(iter.len(), 2);

    let seq = CoordinateSequence::from_xy(&[
        CoordinateXY::new(0.0, 0.0),
        CoordinateXY::new(4.0, 0.0),
        CoordinateXY::new(4.0, 4.0),
        CoordinateXY::new(0.0, 4.0),
        CoordinateXY::new(0.0, 0.0),
    ]);
    assert!(seq.is_ccw());
    let _: CoordinateSequenceIter<'_, CoordinateXY> = seq.iter_xy();
    let _: CoordinateSequenceSegments<'_, CoordinateXY> = seq.segments();

    let mut tree: StrTree<usize> = StrTree::new();
    tree.insert(&poly, 1).unwrap();
    tree.build();
    let tree_iter: StrTreeIter<'_, usize> = tree.iter();
    assert_eq!(tree_iter.count(), 1);

    let pts = parse("MULTIPOINT ((0 0), (0.5 0), (10 10), (10.5 10))");
    let clusters: ClusterInfo = pts.cluster_dbscan(1.0, 2).unwrap();
    let clusters_iter: ClustersIter<'_> = (&clusters).into_iter();
    assert_eq!(clusters_iter.count(), 2);

    // Verify DE-9IM Location & Dimension public accessibility
    let im = poly
        .relate(&Geometry::rectangle(2.0, 2.0, 6.0, 6.0))
        .unwrap();
    assert_eq!(im.get(Location::Interior, Location::Interior), Dimension::A);
}

#[test]
fn display_from_str_and_try_from_across_all_13_types_and_dimensions() {
    let cases = [
        ("POINT (1 2)", GeometryTypeId::Point),
        ("POINT Z (1 2 3)", GeometryTypeId::Point),
        ("POINT M (1 2 4)", GeometryTypeId::Point),
        ("POINT ZM (1 2 3 4)", GeometryTypeId::Point),
        ("POINT EMPTY", GeometryTypeId::Point),
        ("POINT ZM EMPTY", GeometryTypeId::Point),
        ("LINESTRING (0 0, 1 1, 2 0)", GeometryTypeId::LineString),
        ("LINESTRING EMPTY", GeometryTypeId::LineString),
        ("LINEARRING (0 0, 1 0, 1 1, 0 0)", GeometryTypeId::LinearRing),
        (
            "POLYGON ((0 0, 4 0, 4 4, 0 4, 0 0))",
            GeometryTypeId::Polygon,
        ),
        ("POLYGON EMPTY", GeometryTypeId::Polygon),
        ("MULTIPOINT ((0 0), (1 1))", GeometryTypeId::MultiPoint),
        (
            "MULTILINESTRING ((0 0, 1 1), (2 2, 3 3))",
            GeometryTypeId::MultiLineString,
        ),
        (
            "MULTIPOLYGON (((0 0, 2 0, 2 2, 0 2, 0 0)))",
            GeometryTypeId::MultiPolygon,
        ),
        (
            "GEOMETRYCOLLECTION (POINT (1 2), LINESTRING (0 0, 1 1))",
            GeometryTypeId::GeometryCollection,
        ),
        ("CIRCULARSTRING (0 0, 1 1, 2 0)", GeometryTypeId::CircularString),
        (
            "COMPOUNDCURVE ((0 0, 1 0), CIRCULARSTRING (1 0, 2 1, 3 0))",
            GeometryTypeId::CompoundCurve,
        ),
        (
            "CURVEPOLYGON (CIRCULARSTRING (0 0, 2 2, 4 0, 2 -2, 0 0))",
            GeometryTypeId::CurvePolygon,
        ),
        (
            "MULTICURVE ((0 0, 1 1), CIRCULARSTRING (2 0, 3 1, 4 0))",
            GeometryTypeId::MultiCurve,
        ),
        (
            "MULTISURFACE (((0 0, 2 0, 2 2, 0 2, 0 0)), CURVEPOLYGON (CIRCULARSTRING (5 0, 6 1, 7 0, 6 -1, 5 0)))",
            GeometryTypeId::MultiSurface,
        ),
    ];

    for (wkt, expected_tid) in cases {
        let g: Geometry = wkt.parse().unwrap();
        assert_eq!(g.geometry_type_id(), expected_tid);
        let formatted = g.to_string();
        let reparsed: Geometry = formatted.parse().unwrap();
        assert!(g.equals_identical(&reparsed), "round-trip failed for {wkt}");
    }

    // Concrete TryFrom<Geometry> round-trips across all 13 leaf types
    let _: Point = parse("POINT (1 2)").try_into().unwrap();
    let _: LineString = parse("LINESTRING (0 0, 1 1)").try_into().unwrap();
    let _: LinearRing = parse("LINEARRING (0 0, 1 0, 1 1, 0 0)").try_into().unwrap();
    let _: Polygon = parse("POLYGON ((0 0, 2 0, 2 2, 0 2, 0 0))")
        .try_into()
        .unwrap();
    let _: MultiPoint = parse("MULTIPOINT ((0 0))").try_into().unwrap();
    let _: MultiLineString = parse("MULTILINESTRING ((0 0, 1 1))").try_into().unwrap();
    let _: MultiPolygon = parse("MULTIPOLYGON (((0 0, 2 0, 2 2, 0 2, 0 0)))")
        .try_into()
        .unwrap();
    let _: GeometryCollection = parse("GEOMETRYCOLLECTION (POINT (0 0))")
        .try_into()
        .unwrap();
    let _: CircularString = parse("CIRCULARSTRING (0 0, 1 1, 2 0)").try_into().unwrap();
    let _: CompoundCurve = parse("COMPOUNDCURVE ((0 0, 1 0))").try_into().unwrap();
    let _: CurvePolygon = parse("CURVEPOLYGON (CIRCULARSTRING (0 0, 2 2, 4 0, 2 -2, 0 0))")
        .try_into()
        .unwrap();
    let _: MultiCurve = parse("MULTICURVE ((0 0, 1 1))").try_into().unwrap();
    let _: MultiSurface = parse("MULTISURFACE (((0 0, 2 0, 2 2, 0 2, 0 0)))")
        .try_into()
        .unwrap();
}

#[test]
fn curved_disjoint_matches_capi_and_negated_intersects() {
    let arc = parse("CIRCULARSTRING (0 0, 1 1, 2 0)");
    let disk = parse("CURVEPOLYGON (CIRCULARSTRING (0 0, 2 2, 4 0, 2 -2, 0 0))");
    let inside = Geometry::point(2.0, 0.0);
    let outside = Geometry::point(100.0, 100.0);
    let concrete_outside: Point = outside.clone().try_into().unwrap();

    for (a, b, expected_disjoint) in [
        (&arc, &outside, true),
        (&disk, &inside, false),
        (&disk, &outside, true),
    ] {
        assert_eq!(a.disjoint(b).unwrap(), expected_disjoint);
        assert_eq!(capi::disjoint(a, b).unwrap(), expected_disjoint);
        assert_eq!(!a.intersects(b).unwrap(), expected_disjoint);
    }

    // AsGeometryRef works with concrete &Point too
    assert!(arc.disjoint(&concrete_outside).unwrap());
    assert!(disk.disjoint(&concrete_outside).unwrap());

    // GeosContext linearization + capi::*_with_context
    let ctx = GeosContext::new()
        .with_curve_to_line_params(CurveToLineParams::from_step_size_degrees(15.0).unwrap());
    let chord = parse("LINESTRING (0 0, 2 0)");
    let linear_arc = ctx.convert_to_line_if_needed(&arc).unwrap();
    assert!(linear_arc.touches(&chord).unwrap());
    assert!(capi::touches_with_context(&ctx, &arc, &chord).unwrap());
}

#[test]
fn concrete_return_types_handle_valid_empty_and_degenerate_inputs() {
    let square = Geometry::rectangle(0.0, 0.0, 10.0, 10.0);
    let empty_poly = parse("POLYGON EMPTY");
    let empty_line = parse("LINESTRING EMPTY");
    let zero_line = parse("LINESTRING (3 4, 3 4)");

    // Point-returning methods
    let c: Point = square.centroid().unwrap();
    assert_eq!(c.coordinate(), Some(CoordinateXY::new(5.0, 5.0)));
    assert!(empty_poly.centroid().unwrap().is_empty());
    assert!(empty_poly.point_on_surface().unwrap().is_empty());
    assert!(empty_poly.interior_point().unwrap().is_empty());
    assert!(empty_line.interpolate(1.0).unwrap().is_empty());
    assert!(empty_line.interpolate_normalized(0.5).unwrap().is_empty());
    assert_eq!(
        zero_line.interpolate(0.0).unwrap().coordinate(),
        Some(CoordinateXY::new(3.0, 4.0))
    );

    // MultiPoint-returning method
    let unique: MultiPoint = square.extract_unique_points();
    assert_eq!(unique.num_geometries(), 4);
    assert!(parse("POINT EMPTY").extract_unique_points().is_empty());

    // LineString-returning methods (non-empty and empty)
    let mw: LineString = square.minimum_width().unwrap();
    assert!((mw.length() - 10.0).abs() < 1e-10);
    assert!(empty_poly.minimum_width().unwrap().is_empty());

    let mc: LineString = square.minimum_clearance_line().unwrap();
    assert!((mc.length() - 10.0).abs() < 1e-10);
    assert!(empty_poly.minimum_clearance_line().unwrap().is_empty());

    let mic: LineString = square.maximum_inscribed_circle(0.1).unwrap();
    assert!((mic.length() - 5.0).abs() < 0.2);
    assert!(empty_poly.maximum_inscribed_circle(0.1).is_err());

    let pts = parse("MULTIPOINT ((0 0), (10 0), (10 10), (0 10), (5 5))");
    let lec: LineString = pts.largest_empty_circle(Some(&square), 0.1).unwrap();
    assert!(lec.length() > 2.0);
    let lec_default_boundary: LineString = pts.largest_empty_circle(None, 0.1).unwrap();
    assert!(lec_default_boundary.length() > 2.0);
    assert!(parse("MULTIPOINT EMPTY")
        .largest_empty_circle(None, 0.1)
        .is_err());

    let mbc: MinimumBoundingCircleResult = square.minimum_bounding_circle().unwrap();
    assert_eq!(mbc.center.coordinate(), Some(CoordinateXY::new(5.0, 5.0)));
    assert!((mbc.radius - 50.0_f64.sqrt()).abs() < 1e-10);
}

#[test]
fn opaque_prepared_geometry_and_owned_prepared_geometry_interop() {
    let gc = parse(
        "GEOMETRYCOLLECTION (POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0)), POLYGON ((10 0, 20 0, 20 10, 10 10, 10 0)))",
    );
    let shared_edge_pt = Geometry::point(10.0, 5.0);
    let boundary_pt = Geometry::point(0.0, 5.0);
    let far_pt = Geometry::point(100.0, 100.0);

    let borrowed: PreparedGeometry<'_> = gc.prepare().unwrap();
    assert!(borrowed.contains(&shared_edge_pt).unwrap());
    assert!(borrowed.touches(&boundary_pt).unwrap());
    assert!(borrowed.disjoint(&far_pt).unwrap());

    let owned: OwnedPreparedGeometry = borrowed.to_owned_prepared();
    assert!(owned.contains(&shared_edge_pt).unwrap());
    assert!(owned.touches(&boundary_pt).unwrap());
    assert!(!owned.touches(&far_pt).unwrap());
    assert!(owned.disjoint(&far_pt).unwrap());
    assert!(owned.as_prepared().contains(&shared_edge_pt).unwrap());

    // Thread-safety across concurrent queries on OwnedPreparedGeometry
    std::thread::scope(|s| {
        for _ in 0..4 {
            s.spawn(|| {
                assert!(owned.contains(&shared_edge_pt).unwrap());
                assert!(owned.disjoint(&far_pt).unwrap());
                assert!(!owned.touches(&far_pt).unwrap());
            });
        }
    });
}

#[test]
fn options_builders_codecs_soa_and_polygonize_all_public_contracts() -> GeosResult<()> {
    // Undeclared-dimension SoA round-trip preserves has_z() == false
    let mut seq = CoordinateSequence::with_dim(2, 0)?;
    seq.set_x(0, 1.0);
    seq.set_y(0, 2.0);
    seq.set_x(1, 3.0);
    seq.set_y(1, 4.0);
    assert!(!seq.has_z());
    let arrays: CoordinateArrays = seq.to_arrays();
    assert_eq!(arrays.xs, vec![1.0, 3.0]);
    assert_eq!(arrays.ys, vec![2.0, 4.0]);
    assert!(arrays.zs.is_none());
    assert!(arrays.ms.is_none());
    let rebuilt = CoordinateSequence::from_arrays(&arrays.xs, &arrays.ys, None, None)?;
    assert!(!rebuilt.has_z());

    // Typed options built through #[non_exhaustive] fluent builders
    let poly = Geometry::rectangle(0.0, 0.0, 10.0, 10.0);
    let _ = poly.set_precision(
        0.5,
        PrecisionOptions::new()
            .with_preserve_topology(true)
            .with_keep_collapsed(false),
    )?;
    let _ = poly.voronoi_diagram(
        None,
        VoronoiOptions::new()
            .with_tolerance(0.0)
            .with_only_edges(false)
            .with_preserve_order(false),
    )?;
    let _ = poly.concave_hull_of_polygons(
        ConcaveHullOfPolygonsOptions::new(0.5)
            .with_tight(false)
            .with_allow_holes(false),
    )?;
    assert!(matches!(
        poly.validity_with_options(
            IsValidOptions::new().with_allow_self_touching_ring_forming_hole(true)
        )?,
        Validity::Valid
    ));
    assert!(matches!(poly.simplicity(false)?, Simplicity::Simple));
    let _ = poly.make_valid_with_params(
        MakeValidParams::new()
            .with_method(MakeValidMethod::Structure)
            .with_keep_collapsed(false),
    )?;

    // CoverageCleanParams invariants
    let mut clean = CoverageCleanParams::new()
        .with_snapping(SnappingDistance::Disabled)?
        .with_gap_maximum_width(0.5)?
        .with_overlap_merge_strategy(OverlapMergeStrategy::MaxArea);
    assert_eq!(clean.snapping(), SnappingDistance::Disabled);
    assert_eq!(clean.gap_maximum_width(), 0.5);
    assert_eq!(
        clean.overlap_merge_strategy(),
        OverlapMergeStrategy::MaxArea
    );
    assert!(clean
        .set_snapping(SnappingDistance::Distance(f64::NAN))
        .is_err());
    assert!(clean.set_gap_maximum_width(f64::INFINITY).is_err());

    // WktWriter Option<u32> precision + OOM clamp + WkbWriter + GeoJsonWriter pretty APIs
    let pt = Geometry::point(1.5, 2.25);
    let mut wkt_writer = WktWriter::new()
        .with_rounding_precision(Some(u32::MAX))
        .with_trim(false);
    assert_eq!(wkt_writer.rounding_precision(), Some(u32::MAX));
    let clamped = wkt_writer.write(&pt);
    assert!(clamped.starts_with("POINT (1.500"));
    assert!(clamped.len() < 1024);
    wkt_writer.set_rounding_precision(None);
    assert_eq!(wkt_writer.rounding_precision(), None);

    let wkb = WkbWriter::new()
        .with_byte_order(ByteOrder::LittleEndian)
        .with_flavor(WkbFlavor::Iso)
        .write(&pt)?;
    let pt_back = WkbReader::with_factory(GeometryFactory::with_precision_model(
        PrecisionModel::floating(),
    ))
    .read(&wkb)?;
    assert!(pt.equals_identical(&pt_back));

    let mut props = BTreeMap::new();
    props.insert("name".to_owned(), GeoJsonValue::from("demo"));
    let feat = GeoJsonFeature::with_id(pt.clone(), props, "id-1");
    let fc = GeoJsonFeatureCollection::new(vec![feat.clone()]);
    let gjw = GeoJsonWriter::new();
    assert!(gjw
        .write_pretty(&pt, GeoJsonType::Geometry, Some(2))?
        .contains('\n'));
    assert!(gjw.write_feature_pretty(&feat, Some(2))?.contains('\n'));
    assert!(gjw
        .write_feature_collection_pretty(&fc, Some(2))?
        .contains('\n'));

    // Buffer, polygonize_all, hausdorff_distance_densify_with_points, and zero-copy project
    let buffered = poly.buffer_with_params(
        1.0,
        BufferParameters::new()
            .with_quadrant_segments(4)
            .with_end_cap_style(EndCapStyle::Flat)
            .with_join_style(JoinStyle::Bevel),
    )?;
    assert!(buffered.area() > poly.area());

    let edges = [
        parse("LINESTRING (0 0, 5 0)"),
        parse("LINESTRING (5 0, 5 5)"),
        parse("LINESTRING (5 5, 0 5)"),
        parse("LINESTRING (0 5, 0 0)"),
    ];
    assert!((Geometry::polygonize_all(&edges)?.area() - 25.0).abs() < 1e-10);

    let l1 = parse("LINESTRING (0 0, 10 0)");
    let l2 = parse("LINESTRING (0 2, 10 2)");
    let hd = l1.hausdorff_distance_densify_with_points(&l2, 0.5)?;
    assert!((hd.distance - 2.0).abs() < 1e-12);

    let concrete_pt = Point::from_xy(CoordinateXY::new(4.0, 0.0), &GeometryFactory::new());
    assert!((l1.project(&concrete_pt)? - 4.0).abs() < 1e-12);
    assert!((l1.project_normalized(&concrete_pt)? - 0.4).abs() < 1e-12);
    let _ = l1.hilbert_code(&poly, 8)?;
    assert!(
        (poly.distance_indexed(&Geometry::rectangle(15.0, 0.0, 20.0, 10.0))? - 5.0).abs() < 1e-12
    );

    // Ensure CoordinateXYZM is usable through public coord module
    let _ = CoordinateXYZM::new(1.0, 2.0, 3.0, 4.0);
    let _ = BoundaryNodeRule::Mod2;
    let _ = AsGeometryRef::as_geometry_ref(&concrete_pt);
    Ok(())
}

#[test]
fn curved_intersects_and_disjoint_handle_nested_puntal_collections() -> GeosResult<()> {
    let disk = parse("CURVEPOLYGON (CIRCULARSTRING (0 0, 2 2, 4 0, 2 -2, 0 0))");

    // Single-element GeometryCollection wrapping MultiPoint / nested GeometryCollection
    let gc_mp = parse("GEOMETRYCOLLECTION (MULTIPOINT ((100 100), (2 0)))");
    let gc_nested = parse("GEOMETRYCOLLECTION (GEOMETRYCOLLECTION (POINT (100 100), POINT (2 0)))");
    for pt_coll in [&gc_mp, &gc_nested] {
        assert!(disk.intersects(pt_coll)?);
        assert!(pt_coll.intersects(&disk)?);
        assert!(!disk.disjoint(pt_coll)?);
        assert!(!pt_coll.disjoint(&disk)?);
        assert!(capi::intersects(&disk, pt_coll)?);
        assert!(!capi::disjoint(&disk, pt_coll)?);
    }

    // Puntal GeometryCollection containing an empty GeometryCollection child:
    // (0, 2) lies inside disk's bounding box [0,4]x[-2,2] but outside the radius-2 circle.
    let gc_with_empty = parse("GEOMETRYCOLLECTION (POINT (0 2), GEOMETRYCOLLECTION EMPTY)");
    assert!(!disk.intersects(&gc_with_empty)?);
    assert!(!gc_with_empty.intersects(&disk)?);
    assert!(disk.disjoint(&gc_with_empty)?);
    assert!(gc_with_empty.disjoint(&disk)?);
    Ok(())
}

#[test]
fn prepared_distance_within_thresholds_and_curved_parity_across_all_variants() -> GeosResult<()> {
    let pt = Geometry::point(5.0, 5.0);
    let line = parse("LINESTRING (0 5, 10 5)");
    let poly = Geometry::rectangle(0.0, 0.0, 10.0, 10.0);
    let gc = parse(
        "GEOMETRYCOLLECTION (POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0)), LINESTRING (0 5, 10 5))",
    );

    let probe_inside = Geometry::point(5.0, 5.0);
    let probe_far = Geometry::point(25.0, 5.0);
    let enclosing_poly = Geometry::rectangle(-5.0, -5.0, 15.0, 15.0);
    let inside_arc = parse("CIRCULARSTRING (2 2, 5 8, 8 2)");
    let enclosing_arc = parse("CIRCULARSTRING (-20 -20, 5 30, 30 -20)");
    let far_arc = parse("CIRCULARSTRING (20 0, 19 5, 20 10)");
    let empty_arc = parse("CIRCULARSTRING EMPTY");
    let empty_pt = parse("POINT EMPTY");

    for (idx, base) in [&pt, &line, &poly, &gc].into_iter().enumerate() {
        let is_basic_gc = idx == 3;
        let borrowed = base.prepare()?;
        let owned = base.clone().into_prepared()?;

        // Geometry::distance_within (DistanceOp) boundary thresholds
        for target in [&probe_inside, &enclosing_poly] {
            assert!(!base.distance_within(target, -1.0));
            assert!(!base.distance_within(target, f64::NEG_INFINITY));
            assert!(!base.distance_within(target, f64::NAN));
            assert!(base.distance_within(target, -0.0));
            assert!(base.distance_within(target, 0.0));
            assert!(base.distance_within(target, f64::INFINITY));
        }
        assert!(borrowed.is_within_distance(&probe_inside, -0.0)?);
        assert!(borrowed.is_within_distance(&probe_inside, 0.0)?);
        assert!(borrowed.is_within_distance(&probe_far, f64::INFINITY)?);
        assert!(!borrowed.is_within_distance(&probe_far, -1.0)?);
        assert!(!borrowed.is_within_distance(&probe_far, f64::NEG_INFINITY)?);
        assert!(!borrowed.is_within_distance(&probe_far, f64::NAN)?);
        assert!(owned.is_within_distance(&probe_far, f64::INFINITY)?);
        assert!(!owned.is_within_distance(&probe_far, f64::NAN)?);

        // Upstream GEOS 3.15.1 parity: PreparedPolygonDistance & PreparedLineStringDistance
        // clamp negative max_distance to 0.0 in IndexedFacetDistance and short-circuit containment,
        // whereas DistanceOp-backed variants (Point, Basic) return false for negative/NaN thresholds.
        let expected_neg_inside = matches!(idx, 1 | 2);
        assert_eq!(
            borrowed.is_within_distance(&probe_inside, -1.0)?,
            expected_neg_inside
        );
        assert_eq!(
            owned.is_within_distance(&probe_inside, -1.0)?,
            expected_neg_inside
        );

        // Curved distance / nearest_points / is_within_distance fall back to DistanceOp
        // uniformly across all opaque PreparedGeometry specializations (matching C-API).
        let expected_d = base.distance(&far_arc);
        assert!((borrowed.distance(&far_arc)? - expected_d).abs() < 1e-12);
        assert!((owned.distance(&far_arc)? - expected_d).abs() < 1e-12);
        assert!((capi::prepared_distance(&borrowed, &far_arc)? - expected_d).abs() < 1e-12);

        assert!(borrowed.is_within_distance(&far_arc, expected_d + 1e-6)?);
        assert!(!borrowed.is_within_distance(&far_arc, expected_d - 1e-3)?);
        assert!(!borrowed.is_within_distance(&far_arc, -1.0)?);
        assert!(!borrowed.is_within_distance(&far_arc, f64::NAN)?);
        assert!(borrowed.is_within_distance(&far_arc, f64::INFINITY)?);
        assert!(owned.is_within_distance(&far_arc, expected_d + 1e-6)?);
        assert!(borrowed.nearest_points(&far_arc)?.is_some());
        assert!(owned.nearest_points(&far_arc)?.is_some());

        // Empty + curved combinations on PreparedGeometry / OwnedPreparedGeometry
        for empty in [&empty_arc, &empty_pt] {
            assert!(borrowed.distance(empty)?.is_infinite());
            assert!(owned.distance(empty)?.is_infinite());
            assert!(borrowed.nearest_points(empty)?.is_none());
            assert!(owned.nearest_points(empty)?.is_none());
            assert!(!borrowed.is_within_distance(empty, f64::INFINITY)?);
            assert!(!owned.is_within_distance(empty, f64::INFINITY)?);
        }

        // Curved predicates matching upstream GEOS 3.15.1:
        // - Overlapping envelopes: intersects/disjoint/touches/relate error; within errors when
        //   the curved geometry's envelope covers the base geometry's envelope.
        assert!(borrowed.intersects(&inside_arc).is_err());
        assert!(borrowed.disjoint(&inside_arc).is_err());
        assert!(borrowed.touches(&inside_arc).is_err());
        assert!(borrowed.within(&enclosing_arc).is_err());
        assert!(borrowed.relate(&inside_arc).is_err());
        assert!(owned.intersects(&inside_arc).is_err());
        assert!(owned.disjoint(&inside_arc).is_err());
        if idx == 0 {
            assert!(borrowed.within(&inside_arc).is_err());
        } else {
            assert!(!borrowed.within(&inside_arc)?);
        }

        // - Disjoint envelopes:
        //   * disjoint & relate always error (RelateNG does not require envelope interaction).
        //   * contains / covers / contains_properly short-circuit false on disjoint envelopes.
        //   * PreparedPoint/LineString/Polygon::intersects reject curved upfront; BasicPreparedGeometry
        //     delegates to RelateNG::intersects which short-circuits false on disjoint envelopes.
        assert!(borrowed.disjoint(&far_arc).is_err());
        assert!(owned.disjoint(&far_arc).is_err());
        assert!(borrowed.relate(&far_arc).is_err());
        assert!(!borrowed.contains(&far_arc)?);
        assert!(!borrowed.covers(&far_arc)?);
        assert!(!borrowed.contains_properly(&far_arc)?);
        assert!(!borrowed.touches(&far_arc)?);
        assert!(!borrowed.within(&far_arc)?);
        if is_basic_gc {
            assert!(!borrowed.intersects(&far_arc)?);
            assert!(!owned.intersects(&far_arc)?);
        } else {
            assert!(borrowed.intersects(&far_arc).is_err());
            assert!(owned.intersects(&far_arc).is_err());
        }
    }

    // Covered curved geometry on PreparedPolygon rejects contains/covers/contains_properly
    let prep_poly = poly.prepare()?;
    assert!(prep_poly.contains(&inside_arc).is_err());
    assert!(prep_poly.covers(&inside_arc).is_err());
    assert!(prep_poly.contains_properly(&inside_arc).is_err());

    // Empty prepared geometry vs curved geometry
    let prep_empty = empty_pt.prepare()?;
    assert!(prep_empty.distance(&far_arc)?.is_infinite());
    assert!(prep_empty.nearest_points(&far_arc)?.is_none());
    assert!(!prep_empty.is_within_distance(&far_arc, f64::INFINITY)?);
    Ok(())
}

#[test]
fn precision_grid_size_validation_and_unbuilt_strtree_nearest() -> GeosResult<()> {
    let a = Geometry::rectangle(0.0, 0.0, 10.0, 10.0);
    let b = Geometry::rectangle(5.0, 5.0, 15.0, 15.0);
    let mp = parse("MULTIPOLYGON (((0 0, 2 0, 2 2, 0 2, 0 0)), ((2 0, 4 0, 4 2, 2 2, 2 0)))");

    // Non-finite and subnormal-overflowing grid sizes must return Err
    for bad_grid in [1e-320, -1e-320, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(a.intersection_prec(&b, bad_grid).is_err());
        assert!(a.union_prec(&b, bad_grid).is_err());
        assert!(a.difference_prec(&b, bad_grid).is_err());
        assert!(a.sym_difference_prec(&b, bad_grid).is_err());
        assert!(mp.unary_union_prec(bad_grid).is_err());
        assert!(a
            .set_precision(bad_grid, PrecisionOptions::default())
            .is_err());
    }

    // Upstream GEOS 3.15.1 parity: GEOSGeom_setPrecision_r uses 1.0 / abs(gridSize)
    let frac_pt = Geometry::point(1.26, 2.74);
    let neg_prec = frac_pt.set_precision(-0.5, PrecisionOptions::default())?;
    let pos_prec = frac_pt.set_precision(0.5, PrecisionOptions::default())?;
    assert!(neg_prec.equals_identical(&pos_prec));
    assert_eq!(neg_prec.coordinate(), Some(CoordinateXY::new(1.5, 2.5)));

    // Upstream GEOS 3.15.1 parity: *_prec passes 1.0 / gridSize to PrecisionModel(scale)
    assert!((a.intersection_prec(&b, -1.0)?.area() - 25.0).abs() < 1e-10);
    assert!((mp.unary_union_prec(-1.0)?.area() - 8.0).abs() < 1e-10);

    // PrecisionModel::from_grid_size safely falls back to Floating for degenerate inputs
    for degenerate in [0.0, -0.0, -1.0, 1e-320, f64::NAN, f64::INFINITY] {
        assert!(PrecisionModel::from_grid_size(degenerate).is_floating());
    }

    // Both +0.0 and -0.0 select floating precision cleanly
    for zero in [0.0, -0.0] {
        assert!((a.intersection_prec(&b, zero)?.area() - 25.0).abs() < 1e-10);
        assert!((mp.unary_union_prec(zero)?.area() - 8.0).abs() < 1e-10);
        assert!(a
            .set_precision(zero, PrecisionOptions::default())?
            .precision_model()
            .is_floating());
    }

    // Unbuilt StrTree edge cases: empty tree, empty query, zero-distance early exit, and NaN callback
    let empty_tree = StrTree::<Geometry>::new();
    let probe = Geometry::point(9.0, 0.0);
    let empty_pt = parse("POINT EMPTY");
    assert!(empty_tree.nearest_built(&probe).is_none());

    let p0 = Geometry::point(0.0, 0.0);
    let p1 = Geometry::point(10.0, 0.0);
    let p_exact = Geometry::point(9.0, 0.0);

    let mut gtree = StrTree::<Geometry>::new();
    gtree.insert_geometry(p0.clone())?;
    gtree.insert_geometry(p1.clone())?;
    assert!(gtree.nearest_built(&empty_pt).is_none());
    assert_eq!(
        gtree.nearest_built(&probe).and_then(Geometry::coordinate),
        Some(CoordinateXY::new(10.0, 0.0))
    );
    gtree.insert_geometry(p_exact)?;
    assert_eq!(
        gtree.nearest_built(&probe).and_then(Geometry::coordinate),
        Some(CoordinateXY::new(9.0, 0.0))
    );

    // NaN distance callback must not poison nearest-neighbor search (both unbuilt and built)
    let mut nan_tree = StrTree::<usize>::new();
    nan_tree.insert(&p0, 0)?;
    nan_tree.insert(&p1, 1)?;
    let nan_dist = |&lhs: &usize, &_rhs: &usize| -> f64 {
        if lhs == 0 {
            f64::NAN
        } else {
            1.0
        }
    };
    assert_eq!(
        nan_tree
            .nearest_generic_built(&probe, &usize::MAX, nan_dist)
            .copied(),
        Some(1)
    );
    nan_tree.build();
    assert_eq!(
        nan_tree
            .nearest_generic_built(&probe, &usize::MAX, nan_dist)
            .copied(),
        Some(1)
    );

    // Zero-copy polygonize_all over concrete LineString references, collections, and non-zero SRID
    let concrete_edges: Vec<LineString> = [
        "LINESTRING (0 0, 4 0)",
        "LINESTRING (4 0, 4 4)",
        "LINESTRING (4 4, 0 4)",
        "LINESTRING (0 4, 0 0)",
    ]
    .into_iter()
    .map(|w| parse(w).try_into().unwrap())
    .collect();
    assert!((Geometry::polygonize_all(&concrete_edges)?.area() - 16.0).abs() < 1e-10);

    let mut mls = parse("MULTILINESTRING ((0 0, 4 0), (4 0, 4 4), (4 4, 0 4), (0 4, 0 0))");
    mls.set_srid(4326);
    let poly_from_mls = Geometry::polygonize_all([&mls])?;
    assert_eq!(poly_from_mls.srid(), 4326);
    assert!((poly_from_mls.area() - 16.0).abs() < 1e-10);
    Ok(())
}
