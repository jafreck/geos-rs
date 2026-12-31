//! Zero-dependency, 100% safe-Rust port of GEOS 3.15.1 (C-API 1.21.2 / JTS 1.20.0) with `Result`
//! error handling, zero `extern "C"` exports, zero raw pointers, zero shared mutable global state,
//! and full `wasm32` compatibility.
//!
//! # API Overview
//!
//! - **Geometry operations**: Call predicates, overlays, buffers, distances, simplification,
//!   validation, triangulation, coverage ops, and clustering directly as inherent methods on
//!   [`Geometry`].
//! - **Prepared geometries**: Use [`Geometry::prepare`] (borrowed [`PreparedGeometry`]) or
//!   [`Geometry::into_prepared`] (owned, `'static + Send + Sync` [`OwnedPreparedGeometry`]) for
//!   repeated predicate queries against the same geometry.
//! - **Spatial indexing**: Build an in-memory R-tree with [`StrTree`] ([`index`]).
//! - **Execution context**: Configure curve auto-linearization and default factory / WKB
//!   settings via [`GeosContext`] ([`context`]).
//! - **I/O codecs**: Parse and serialize WKT, WKB/HEXWKB, and GeoJSON via [`WktReader`],
//!   [`WktWriter`], [`WkbReader`], [`WkbWriter`], [`GeoJsonReader`], and [`GeoJsonWriter`]
//!   ([`io`]).
//! - **C-API compatibility**: For callers mechanically porting C/C++ GEOS code, 1:1 C-API free
//!   functions and `GEOS*` integer constants are available under [`capi`].
//!
//! # Quickstart
//!
//! ```rust
//! use geos_rs::{BufferParameters, EndCapStyle, Geometry};
//!
//! let a: Geometry = "POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))".parse()?;
//! let b = Geometry::rectangle(5.0, 5.0, 15.0, 15.0);
//!
//! let intersection = a.intersection(&b)?;
//! let buffered = intersection.buffer_with_params(
//!     1.0,
//!     BufferParameters::new().with_end_cap_style(EndCapStyle::Flat),
//! )?;
//! let prepared = a.into_prepared()?;
//!
//! assert!(prepared.intersects(&b)?);
//! assert!((intersection.area() - 25.0).abs() < 1e-12);
//! assert!(!buffered.to_string().is_empty());
//! # Ok::<(), geos_rs::GeosError>(())
//! ```

#![forbid(unsafe_code)]

#[allow(dead_code, unused_imports)]
pub(crate) mod algorithm;
pub(crate) mod api;
pub mod buffer;
#[allow(dead_code, unused_imports)]
pub(crate) mod core;
pub mod geom;
pub mod index;
pub mod io;
#[allow(dead_code, unused_imports)]
pub(crate) mod linearref;
#[allow(dead_code, unused_imports)]
pub(crate) mod noding;
#[allow(dead_code, unused_imports)]
pub(crate) mod ops;
#[allow(dead_code, unused_imports)]
pub(crate) mod overlay;
#[allow(dead_code, unused_imports)]
pub(crate) mod planargraph;
#[allow(dead_code, unused_imports)]
pub(crate) mod polygonize;
#[allow(dead_code, unused_imports)]
pub(crate) mod relate;
#[allow(dead_code, unused_imports)]
pub(crate) mod simplify;
#[allow(dead_code, unused_imports)]
pub(crate) mod triangulate;
#[allow(dead_code, unused_imports)]
pub(crate) mod valid;

pub use api::capi;

#[doc(hidden)]
#[cfg(feature = "__internal_json")]
pub mod _internal_json {
    pub use crate::io::json::*;
}

/// Coordinate types, sequences, envelopes, precision models, and DE-9IM topology primitives.
pub mod coord {
    pub use crate::core::{
        BoundaryNodeRule, Coord, Coordinate, CoordinateArrays, CoordinateSequence,
        CoordinateSequenceIter, CoordinateSequenceSegments, CoordinateType, CoordinateXY,
        CoordinateXYM, CoordinateXYZM, CurveToLineParams, Dimension, Envelope, IntersectionMatrix,
        LineToCurveParams, Location, Ordinate, PrecisionModel, PrecisionModelType,
    };
}

/// Execution context and version metadata.
pub mod context {
    pub use crate::api::context::{
        crate_version, geos_jts_port, geos_library_version, geos_version, version_info,
        GeosContext, VersionInfo,
    };
}

/// Prepared geometries for fast repeated spatial predicates and distance queries.
pub mod prep {
    pub use crate::api::predicates::{
        OwnedPreparedGeometry, PreparedGeometry, PreparedGeometryOps,
    };
}

/// Polygonal coverage validation, union, simplification, and cleaning configuration types.
pub mod coverage {
    pub use crate::api::triangulate_coverage_cluster::{
        CoverageCleanParams, CoverageEdgeType, CoverageValidationResult, OverlapMergeStrategy,
        SnappingDistance,
    };
}

/// Spatial clustering result types.
pub mod cluster {
    pub use crate::api::triangulate_coverage_cluster::{ClusterInfo, CLUSTER_NONE};
    pub use crate::ops::ClustersIter;
}

/// Error and result types.
pub mod error {
    pub use crate::core::{ErrorCoord, GeosError, GeosResult};
}

// ============================================================================
// Curated Crate Root Re-exports
// ============================================================================

pub use crate::buffer::{BufferParameters, EndCapStyle, JoinStyle};
pub use crate::cluster::ClusterInfo;
pub use crate::context::{
    crate_version, geos_jts_port, geos_library_version, geos_version, version_info, GeosContext,
    VersionInfo,
};
pub use crate::coord::{
    BoundaryNodeRule, Coordinate, CoordinateArrays, CoordinateSequence, CoordinateXY,
    CoordinateXYM, CoordinateXYZM, CurveToLineParams, Dimension, Envelope, IntersectionMatrix,
    LineToCurveParams, Location, PrecisionModel, PrecisionModelType,
};
pub use crate::coverage::{
    CoverageCleanParams, CoverageEdgeType, CoverageValidationResult, OverlapMergeStrategy,
    SnappingDistance,
};
pub use crate::error::{GeosError, GeosResult};
pub use crate::geom::{
    AsGeometryRef, CircularString, CompoundCurve, Curve, CurvePolygon, CurveRef, Geometry,
    GeometryCollection, GeometryFactory, GeometryIter, GeometryMut, GeometryRef, GeometryTypeId,
    LineString, LinearRing, MultiCurve, MultiLineString, MultiPoint, MultiPolygon, MultiSurface,
    Point, Polygon, SimpleCurve, SimpleCurveRef, Surface, SurfaceRef,
};
pub use crate::index::{StrTree, StrTreeIter};
pub use crate::io::{
    ByteOrder, GeoJsonFeature, GeoJsonFeatureCollection, GeoJsonReader, GeoJsonType, GeoJsonValue,
    GeoJsonWriter, WkbFlavor, WkbReader, WkbStreamReader, WkbWriter, WktReader, WktStreamReader,
    WktWriter,
};
pub use crate::prep::{OwnedPreparedGeometry, PreparedGeometry, PreparedGeometryOps};

pub use crate::api::distance::HausdorffDistanceResult;
pub use crate::api::overlay::{Matrix, PolygonizeFullResult, PrecisionOptions};
pub use crate::api::triangulate_coverage_cluster::VoronoiOptions;
pub use crate::api::valid_simplify::{
    ConcaveHullOfPolygonsOptions, IsValidOptions, MakeValidMethod, MakeValidParams,
    MinimumBoundingCircleResult, PolygonHullParameterMode, Simplicity, Validity,
};

#[cfg(test)]
mod tests {
    use super::capi::*;
    use super::*;

    fn wkt(s: &str) -> Geometry {
        Geometry::from_wkt(s).unwrap()
    }

    fn wkt_srid(s: &str, srid: i32) -> Geometry {
        let mut g = wkt(s);
        g.set_srid(srid);
        g
    }

    #[test]
    fn top_level_boundary_centroid_and_interior_point_preserve_srid_and_context() {
        let poly = wkt_srid("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))", 4326);

        let bnd = boundary(&poly).unwrap();
        assert_eq!(bnd.srid(), 4326);
        assert_eq!(bnd.geometry_type_id(), GeometryTypeId::LineString);
        assert!((bnd.length() - 40.0).abs() < 1e-12);

        // MultiLineString boundary differs between Mod2 and EndPoint rules
        let mls = wkt_srid("MULTILINESTRING ((0 0, 5 0), (5 0, 10 0))", 3857);
        let bnd_mod2 = boundary_with_rule(&mls, BoundaryNodeRule::Mod2).unwrap();
        let bnd_ep = boundary_with_rule(&mls, BoundaryNodeRule::EndPoint).unwrap();
        assert_eq!(bnd_mod2.srid(), 3857);
        assert_eq!(bnd_ep.srid(), 3857);
        assert_eq!(bnd_mod2.num_points(), 2);
        assert_eq!(bnd_ep.num_points(), 3);

        // Centroid & interior point return concrete Point preserving SRID
        let donut = wkt_srid(
            "POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0), (2 2, 2 8, 8 8, 8 2, 2 2))",
            4326,
        );
        let c: Point = donut.centroid().unwrap();
        assert_eq!(c.srid(), 4326);
        assert_eq!(c.coordinate(), Some(CoordinateXY::new(5.0, 5.0)));

        let ip: Point = donut.point_on_surface().unwrap();
        assert_eq!(ip.srid(), 4326);
        // Zero-copy AsGeometryRef accepts concrete &Point directly
        assert!(donut.contains(&ip).unwrap());
        assert!(ip.equals_identical(&donut.interior_point().unwrap()));

        // Empty geometries return POINT EMPTY with preserved SRID
        let empty = wkt_srid("POLYGON EMPTY", 4326);
        let c_empty = centroid(&empty).unwrap();
        let ip_empty = point_on_surface(&empty).unwrap();
        assert!(c_empty.is_empty());
        assert!(ip_empty.is_empty());
        assert_eq!(c_empty.srid(), 4326);
        assert_eq!(ip_empty.srid(), 4326);

        // Context linearization for curved inputs
        let arc = wkt_srid("CIRCULARSTRING (0 0, 1 1, 2 0)", 4326);
        assert!(get_centroid(&arc).is_err());
        assert!(point_on_surface(&arc).is_err());

        let mut ctx = GeosContext::new();
        ctx.set_curve_to_line_params(Some(
            CurveToLineParams::from_step_size_degrees(10.0).unwrap(),
        ));
        let arc_c = get_centroid_with_context(&ctx, &arc).unwrap();
        let arc_ip = point_on_surface_with_context(&ctx, &arc).unwrap();
        assert_eq!(arc_c.srid(), 4326);
        assert_eq!(arc_ip.srid(), 4326);
        assert!(!arc_c.is_empty());
        assert!(!arc_ip.is_empty());
        assert!((arc_c.coordinate().unwrap().x - 1.0).abs() < 1e-3);
    }

    #[test]
    fn ergonomic_traits_iterators_as_geometry_ref_and_owned_prepared() {
        fn assert_send_sync<T: Send + Sync + 'static>() {}
        assert_send_sync::<OwnedPreparedGeometry>();

        // Display & FromStr (Geometry, GeometryRef, and concrete geometry types)
        let parsed: Geometry = "POINT (3 4)".parse().unwrap();
        assert_eq!(parsed.to_string(), "POINT (3 4)");
        assert_eq!(parsed.as_ref().to_string(), "POINT (3 4)");

        // TryFrom & into_* downcasts
        let pt: Point = parsed.clone().try_into().unwrap();
        assert_eq!(pt.to_string(), "POINT (3 4)");
        assert_eq!(pt.x().unwrap(), 3.0);
        assert!(Polygon::try_from(parsed.clone()).is_err());
        let recovered = parsed.into_polygon().unwrap_err();
        assert!(recovered.into_point().is_ok());

        // Associated constructors (2D/XYZ/XYM/XYZM, rectangle, empty)
        let p_xyzm = Geometry::point_xyzm(1.0, 2.0, 3.0, 4.0);
        assert!(p_xyzm.has_z() && p_xyzm.has_m());
        let p_xym = Geometry::point_xym(1.0, 2.0, 5.0);
        assert!(!p_xym.has_z() && p_xym.has_m());
        let empty_z = Geometry::empty_with_zm(GeometryTypeId::Point, true, false);
        assert!(empty_z.is_empty() && empty_z.has_z());

        // Sub-geometry iterator (including empty atomic vs empty collection edge cases)
        let mp = wkt("MULTIPOINT ((0 0), (5 5), (10 10))");
        let refs: Vec<_> = mp.geometries().collect();
        assert_eq!(refs.len(), 3);
        let rev_first = mp.geometries().next_back().unwrap();
        assert_eq!(rev_first.coordinate(), Some(CoordinateXY::new(10.0, 10.0)));
        assert_eq!(Geometry::empty(GeometryTypeId::Point).geometries().len(), 1);
        assert_eq!(
            Geometry::empty(GeometryTypeId::MultiPoint)
                .geometries()
                .len(),
            0
        );

        // IntoIterator on concrete collections & CompoundCurve
        let mp_concrete: MultiPoint = mp.clone().try_into().unwrap();
        assert_eq!((&mp_concrete).into_iter().count(), 3);
        assert_eq!(mp_concrete.into_iter().count(), 3);
        let cc: CompoundCurve = wkt("COMPOUNDCURVE ((0 0, 2 0), CIRCULARSTRING (2 0, 3 1, 4 0))")
            .try_into()
            .unwrap();
        assert_eq!((&cc).into_iter().count(), 2);
        assert_eq!(cc.into_iter().count(), 2);

        // Zero-copy AsGeometryRef with &GeometryRef, &Point, &&Geometry, equals_identical/cmp_geom
        let rect = Geometry::rectangle(0.0, 0.0, 8.0, 8.0);
        assert!(rect.contains(&mp.geometry_n(1).unwrap()).unwrap());
        assert!(!rect.contains(&rev_first).unwrap());
        assert!(rect.contains(&pt).unwrap());
        let rect_ref: &Geometry = &rect;
        assert!(rect.contains(&rect_ref).unwrap());
        assert!(Geometry::point(3.0, 4.0).equals_identical(&pt));
        assert_eq!(
            Geometry::point(3.0, 4.0).cmp_geom(&pt),
            std::cmp::Ordering::Equal
        );
        assert_eq!(rect.centroid().unwrap().to_string(), "POINT (4 4)");

        // OwnedPreparedGeometry stored in a Vec (no lifetime parameter)
        let owned_pg = rect.clone().into_prepared().unwrap();
        let store: Vec<OwnedPreparedGeometry> = vec![owned_pg];
        assert!(store[0].contains(&pt).unwrap());
        assert!(store[0].contains(&mp.geometry_n(1).unwrap()).unwrap());
        assert!(store[0].contains_xy(4.0, 4.0).unwrap());
        assert!(!store[0].contains_xy(9.0, 9.0).unwrap());
        assert_eq!(store[0].geometry().area(), 64.0);

        // Borrowed PreparedGeometry promoted to OwnedPreparedGeometry
        let borrowed = rect.prepare().unwrap();
        assert!(borrowed.contains(&pt).unwrap());
        let promoted = borrowed.to_owned_prepared();
        assert!(promoted.contains(&pt).unwrap());

        // ClusterInfo IntoIterator & StrTree::iter / &StrTree IntoIterator
        let cluster_pts = wkt("MULTIPOINT ((0 0), (0.5 0), (10 10), (10.5 10))");
        let clusters = cluster_pts.cluster_dbscan(1.0, 2).unwrap();
        let borrowed_groups: Vec<&[usize]> = (&clusters).into_iter().collect();
        assert_eq!(borrowed_groups.len(), 2);
        let owned_groups: Vec<Vec<usize>> = clusters.into_iter().collect();
        assert_eq!(owned_groups.len(), 2);

        let mut tree = StrTree::new();
        tree.insert(&pt, 42usize).unwrap();
        tree.build();
        assert_eq!(tree.iter().copied().collect::<Vec<_>>(), vec![42]);
        assert_eq!((&tree).into_iter().copied().collect::<Vec<_>>(), vec![42]);
    }

    #[test]
    fn geometry_io_predicates_prepared_and_overlay_workflow() {
        assert_eq!(crate_version(), env!("CARGO_PKG_VERSION"));
        assert_eq!(geos_version(), "3.15.1-CAPI-1.21.2");
        assert_eq!(geos_jts_port(), "1.20.0");

        let a = Geometry::rectangle(0.0, 0.0, 10.0, 10.0);
        let b = Geometry::rectangle(5.0, 5.0, 15.0, 15.0);

        // IO roundtrips
        let hex = a.to_hex_wkb().unwrap();
        let from_hex = Geometry::from_hex_wkb(&hex).unwrap();
        assert!(a.equals_identical(&from_hex));

        let wkb = a.to_wkb().unwrap();
        assert!(a.equals_identical(&Geometry::from_wkb(&wkb).unwrap()));

        let gj = a.to_geojson().unwrap();
        assert!(a
            .equals_topo(&Geometry::from_geojson(&gj).unwrap())
            .unwrap());
        let gj_pretty = a.to_geojson_pretty(Some(2)).unwrap();
        assert!(gj_pretty.contains('\n'));
        assert!(a.to_canonical_wkt().starts_with("POLYGON"));
        assert!(a.to_wkt().starts_with("POLYGON"));

        // Predicates & RelateNG
        assert!(a.intersects(&b).unwrap());
        assert!(a.overlaps(&b).unwrap());
        assert!(!a.disjoint(&b).unwrap());
        assert!(!a.contains(&b).unwrap());
        assert!(!a.within(&b).unwrap());
        assert!(!a.touches(&b).unwrap());
        assert!(!a.crosses(&b).unwrap());
        assert!(!a.covers(&b).unwrap());
        assert!(!a.covered_by(&b).unwrap());
        assert!(a.relate_pattern(&b, "212101212").unwrap());
        assert_eq!(a.relate_string(&b).unwrap(), "212101212");
        assert!(relate_pattern_match(&a.relate(&b).unwrap().to_string(), "T********").unwrap());

        // PreparedGeometry
        let pg = a.prepare().unwrap();
        assert!(pg.intersects(&b).unwrap());
        assert!(pg.overlaps(&b).unwrap());
        assert!(pg.relate_pattern(&b, "212101212").unwrap());
        assert!(pg.contains_xy(5.0, 5.0).unwrap());
        assert!(!pg.contains_xy(15.0, 15.0).unwrap());

        // Overlay, precision, snap, node, clip, grid, split, line ops, polygonize, build_area
        let inter = a.intersection(&b).unwrap();
        let uni = a.union(&b).unwrap();
        let diff = a.difference(&b).unwrap();
        let sym = a.sym_difference(&b).unwrap();
        assert!((inter.area() - 25.0).abs() < 1e-10);
        assert!((uni.area() - 175.0).abs() < 1e-10);
        assert!((diff.area() - 75.0).abs() < 1e-10);
        assert!((sym.area() - 150.0).abs() < 1e-10);

        let inter_p = a.intersection_prec(&b, 1.0).unwrap();
        assert!((inter_p.area() - 25.0).abs() < 1e-10);
        assert!((a.union_prec(&b, 1.0).unwrap().area() - 175.0).abs() < 1e-10);
        assert!((a.difference_prec(&b, 1.0).unwrap().area() - 75.0).abs() < 1e-10);
        assert!((a.sym_difference_prec(&b, 1.0).unwrap().area() - 150.0).abs() < 1e-10);

        let mp = wkt("MULTIPOLYGON (((0 0, 2 0, 2 2, 0 2, 0 0)), ((2 0, 4 0, 4 2, 2 2, 2 0)))");
        assert!((mp.unary_union().unwrap().area() - 8.0).abs() < 1e-10);
        assert!((mp.unary_union_prec(0.5).unwrap().area() - 8.0).abs() < 1e-10);
        assert!((mp.union_cascaded().unwrap().area() - 8.0).abs() < 1e-10);
        assert!((mp.disjoint_subset_union().unwrap().area() - 8.0).abs() < 1e-10);

        let reduced = wkt("POINT (1.234 5.678)")
            .set_precision(0.1, PrecisionOptions::default())
            .unwrap();
        assert!((geom_get_x(&reduced).unwrap() - 1.2).abs() < 1e-12);
        assert!((geom_get_precision(&reduced) - 0.1).abs() < 1e-12);

        let snapped = wkt("LINESTRING (0 0, 10 0)")
            .snap(&wkt("POINT (5 0.05)"), 0.2)
            .unwrap();
        assert_eq!(snapped.num_points(), 3);

        let noded = wkt("MULTILINESTRING ((0 5, 10 5), (5 0, 5 10))")
            .node()
            .unwrap();
        assert_eq!(noded.num_geometries(), 4);

        let clipped = a.clip_by_rect(2.0, 2.0, 8.0, 8.0).unwrap();
        assert!((clipped.area() - 36.0).abs() < 1e-10);

        let subdiv = a
            .subdivide_by_grid(0.0, 0.0, 10.0, 10.0, 2, 2, false)
            .unwrap();
        assert_eq!(subdiv.num_geometries(), 4);
        assert!((subdiv.area() - 100.0).abs() < 1e-10);

        let fracs = a
            .grid_intersection_fractions(0.0, 0.0, 10.0, 10.0, 2, 2)
            .unwrap();
        assert_eq!(fracs.num_rows(), 2);
        assert_eq!(fracs.num_cols(), 2);
        assert!(fracs.into_vec().iter().all(|&v| (v - 1.0).abs() < 1e-6));

        let sp = wkt("LINESTRING (0 0, 10 0)")
            .shared_paths(&wkt("LINESTRING (2 0, 8 0)"))
            .unwrap();
        assert_eq!(sp.num_geometries(), 2);

        let lines = wkt("MULTILINESTRING ((0 0, 5 0), (5 0, 10 0))");
        assert_eq!(
            lines.line_merge().unwrap().geometry_type_id(),
            GeometryTypeId::LineString
        );
        assert_eq!(
            lines.line_merge_directed().unwrap().geometry_type_id(),
            GeometryTypeId::LineString
        );
        assert_eq!(lines.line_dissolve().length(), 10.0);

        let split_res = a.split(&wkt("LINESTRING (5 -1, 5 11)")).unwrap();
        assert_eq!(split_res.num_geometries(), 2);
        assert!((split_res.area() - 100.0).abs() < 1e-10);

        let square_edges =
            wkt("MULTILINESTRING ((0 0, 10 0), (10 0, 10 10), (10 10, 0 10), (0 10, 0 0))");
        assert!((square_edges.polygonize().unwrap().area() - 100.0).abs() < 1e-10);
        assert!((square_edges.polygonize_valid().unwrap().area() - 100.0).abs() < 1e-10);
        let full = square_edges.polygonize_full().unwrap();
        assert!((full.polygons.area() - 100.0).abs() < 1e-10);
        assert!(full.dangles.is_empty());
        assert!((square_edges.build_area().unwrap().area() - 100.0).abs() < 1e-10);
    }

    #[test]
    fn geometry_buffer_distance_valid_simplify_hulls_triangulate_coverage_cluster() {
        let line = wkt("LINESTRING (0 0, 10 0, 10 10)");

        // Buffer & OffsetCurve
        let buf = line.buffer(1.0, 8).unwrap();
        assert!(buf.is_valid().unwrap());
        assert!(buf.area() > 35.0);
        assert!(line.buffer_default(1.0).unwrap().is_valid().unwrap());

        let flat_buf = line
            .buffer_with_style(1.0, 8, EndCapStyle::Flat, JoinStyle::Bevel, 5.0)
            .unwrap();
        assert!(flat_buf.is_valid().unwrap());

        let bp = BufferParameters::new().with_end_cap_style(EndCapStyle::Square);
        assert!(line
            .buffer_with_params(1.0, bp)
            .unwrap()
            .is_valid()
            .unwrap());

        let ss = line
            .single_sided_buffer(1.0, 8, JoinStyle::Mitre, 5.0, true)
            .unwrap();
        assert!((ss.length() - 18.0).abs() < 1e-5);
        let oc = line.offset_curve(1.0, 8, JoinStyle::Mitre, 5.0).unwrap();
        assert!((oc.length() - 18.0).abs() < 1e-5);
        let oc2 = line
            .offset_curve_with_params(
                1.0,
                BufferParameters::new().with_join_style(JoinStyle::Mitre),
            )
            .unwrap();
        assert!((oc2.length() - 18.0).abs() < 1e-5);

        // Distance, Hausdorff, Fréchet, linear referencing
        let pt = wkt("POINT (5 4)");
        assert!((line.distance(&pt) - 4.0).abs() < 1e-12);
        assert!(line.distance_within(&pt, 4.0));
        assert!(!line.distance_within(&pt, 3.9));
        assert!((line.distance_indexed(&pt).unwrap() - 4.0).abs() < 1e-12);
        let np = line.nearest_points(&pt).unwrap();
        assert_eq!(np.get_xy(0), CoordinateXY::new(5.0, 0.0));
        assert_eq!(np.get_xy(1), CoordinateXY::new(5.0, 4.0));
        assert_eq!(
            line.nearest_points_pair(&pt),
            Some((CoordinateXY::new(5.0, 0.0), CoordinateXY::new(5.0, 4.0)))
        );

        let line2 = wkt("LINESTRING (0 1, 10 1, 10 11)");
        assert!(line.hausdorff_distance(&line2).unwrap() > 0.0);
        assert!(line.hausdorff_distance_densify(&line2, 0.5).unwrap() > 0.0);
        let hd_pts = line.hausdorff_distance_with_points(&line2).unwrap();
        assert!(hd_pts.distance > 0.0);
        assert!(line.frechet_distance(&line2).unwrap() > 0.0);
        assert!(line.frechet_distance_densify(&line2, 0.5).unwrap() > 0.0);

        assert!((line.project(&pt).unwrap() - 5.0).abs() < 1e-12);
        assert!((line.project_normalized(&pt).unwrap() - 0.25).abs() < 1e-12);
        let interp_pt: Point = line.interpolate(15.0).unwrap();
        assert_eq!(interp_pt.coordinate(), Some(CoordinateXY::new(10.0, 5.0)));
        assert_eq!(
            line.interpolate_normalized(0.5).unwrap().coordinate(),
            Some(CoordinateXY::new(10.0, 0.0))
        );
        assert!((line.line_substring(0.25, 0.75).unwrap().length() - 10.0).abs() < 1e-12);

        // Orientation, unique/repeated points, densify, transforms, curves, Hilbert
        let sq = Geometry::rectangle(0.0, 0.0, 10.0, 10.0);
        let oriented = sq.oriented_polygons(false).unwrap();
        assert!(oriented.equals_norm(&sq));
        let uniq: MultiPoint = sq.extract_unique_points();
        assert_eq!(uniq.num_points(), 4);
        assert_eq!(
            wkt("LINESTRING (0 0, 0 0, 10 0)")
                .remove_repeated_points(0.0)
                .unwrap()
                .num_points(),
            2
        );
        assert!(
            wkt("LINESTRING (0 0, 10 0)")
                .densify(2.0)
                .unwrap()
                .num_points()
                >= 6
        );

        let shifted = wkt("POINT (1 2)")
            .transform_xy(|x, y| {
                *x += 10.0;
                *y += 20.0;
                Ok(())
            })
            .unwrap();
        assert_eq!(shifted.coordinate(), Some(CoordinateXY::new(11.0, 22.0)));
        let shifted_z = wkt("POINT Z (1 2 3)")
            .transform_xyz(|_x, _y, z| {
                *z += 5.0;
                Ok(())
            })
            .unwrap();
        assert_eq!(geom_get_z(&shifted_z).unwrap(), 8.0);

        let arc = wkt("CIRCULARSTRING (0 0, 1 1, 2 0)");
        let lin = arc
            .curve_to_line(CurveToLineParams::from_step_size_degrees(15.0).unwrap())
            .unwrap();
        assert_eq!(lin.geometry_type_id(), GeometryTypeId::LineString);
        let recurved = lin.line_to_curve(LineToCurveParams::default()).unwrap();
        assert_eq!(recurved.geometry_type_id(), GeometryTypeId::CircularString);
        let _hcode = wkt("POINT (5 5)").hilbert_code(&sq, 8).unwrap();

        // Validity, simplicity, MakeValid, simplification, hulls, enclosing shapes, clearance
        let bowtie = wkt("POLYGON ((0 0, 10 10, 10 0, 0 10, 0 0))");
        assert!(!bowtie.is_valid().unwrap());
        assert_eq!(bowtie.is_valid_reason().unwrap(), "Self-intersection[5 5]");
        let validity = bowtie.validity().unwrap();
        assert!(!validity.is_valid());
        assert_eq!(validity.reason(), Some("Self-intersection"));
        assert!(validity.location().is_some());
        assert!(bowtie.make_valid().unwrap().is_valid().unwrap());
        let mv_struct = bowtie
            .make_valid_with_params(
                MakeValidParams::new()
                    .with_method(MakeValidMethod::Structure)
                    .with_keep_collapsed(false),
            )
            .unwrap();
        assert!(mv_struct.is_valid().unwrap());

        let crossing_line = wkt("LINESTRING (0 0, 10 10, 10 0, 0 10)");
        assert!(!crossing_line.is_simple().unwrap());
        let simp = crossing_line.simplicity(true).unwrap();
        assert!(!simp.is_simple());
        assert!(simp.location().is_some());

        let dense = wkt("LINESTRING (0 0, 2 0.1, 4 0, 6 -0.1, 10 0)");
        assert_eq!(dense.simplify(0.5).unwrap().num_points(), 2);
        assert_eq!(
            dense.topology_preserve_simplify(0.5).unwrap().num_points(),
            2
        );

        let oct = wkt("POLYGON ((2 0, 8 0, 10 2, 10 8, 8 10, 2 10, 0 8, 0 2, 2 0))");
        assert!(oct
            .polygon_hull_simplify(true, 0.5)
            .unwrap()
            .is_valid()
            .unwrap());
        assert!(oct
            .polygon_hull_simplify_mode(true, PolygonHullParameterMode::AreaRatio, 0.2)
            .unwrap()
            .is_valid()
            .unwrap());

        let pts = wkt("MULTIPOINT ((0 0), (10 0), (10 10), (0 10), (5 5))");
        assert!((pts.convex_hull().unwrap().area() - 100.0).abs() < 1e-10);
        assert!(pts.concave_hull(0.5, false).unwrap().is_valid().unwrap());
        assert!(pts
            .concave_hull_by_length(15.0, false)
            .unwrap()
            .is_valid()
            .unwrap());
        assert!(sq
            .concave_hull_of_polygons(ConcaveHullOfPolygonsOptions::new(0.5))
            .unwrap()
            .is_valid()
            .unwrap());
        assert!((sq.minimum_rotated_rectangle().unwrap().area() - 100.0).abs() < 1e-8);
        let mbc = sq.minimum_bounding_circle().unwrap();
        assert!((mbc.radius - 50.0_f64.sqrt()).abs() < 1e-6);
        assert_eq!(mbc.center.coordinate(), Some(CoordinateXY::new(5.0, 5.0)));
        let mw: LineString = sq.minimum_width().unwrap();
        assert!((mw.length() - 10.0).abs() < 1e-8);
        let mic: LineString = sq.maximum_inscribed_circle(0.01).unwrap();
        assert!((mic.length() - 5.0).abs() < 0.05);
        let lec: LineString = pts.largest_empty_circle(Some(&sq), 0.05).unwrap();
        assert!(lec.length() > 2.0);
        assert!((sq.minimum_clearance().unwrap() - 10.0).abs() < 1e-8);
        let mc_line: LineString = sq.minimum_clearance_line().unwrap();
        assert!((mc_line.length() - 10.0).abs() < 1e-8);

        // Triangulation, coverage, clustering, STRtree
        let del = pts.delaunay_triangulation(0.0, false).unwrap();
        assert_eq!(del.num_geometries(), 4);
        assert_eq!(
            sq.constrained_delaunay_triangulation()
                .unwrap()
                .num_geometries(),
            2
        );
        let vor = pts
            .voronoi_diagram(Some(&sq), VoronoiOptions::default())
            .unwrap();
        assert_eq!(vor.num_geometries(), 5);

        let cov = wkt(
            "GEOMETRYCOLLECTION (POLYGON ((0 0, 5 0, 5 5, 0 5, 0 0)), POLYGON ((5 0, 10 0, 10 5, 5 5, 5 0)))",
        );
        assert!(cov.coverage_is_valid(0.0).unwrap().valid);
        assert!((cov.coverage_union().unwrap().area() - 50.0).abs() < 1e-10);
        assert!(
            cov.coverage_simplify_vw(0.1, false)
                .unwrap()
                .num_geometries()
                == 2
        );
        assert!(!cov
            .coverage_edges(CoverageEdgeType::Exterior)
            .unwrap()
            .is_empty());
        assert!(cov.coverage_clean().unwrap().num_geometries() == 2);
        assert!(
            cov.coverage_clean_with_params(
                CoverageCleanParams::new()
                    .with_snapping(SnappingDistance::Auto)
                    .unwrap()
            )
            .unwrap()
            .num_geometries()
                == 2
        );

        let cluster_pts = wkt("MULTIPOINT ((0 0), (0.5 0), (10 10), (10.5 10))");
        assert_eq!(
            cluster_pts.cluster_dbscan(1.0, 2).unwrap().num_clusters(),
            2
        );
        assert_eq!(
            cluster_pts
                .cluster_geometry_distance(1.0)
                .unwrap()
                .num_clusters(),
            2
        );
        assert_eq!(
            cluster_pts
                .cluster_envelope_distance(1.0)
                .unwrap()
                .num_clusters(),
            2
        );
        let touching = wkt(
            "GEOMETRYCOLLECTION (POLYGON ((0 0, 2 0, 2 2, 0 2, 0 0)), POLYGON ((1 1, 3 1, 3 3, 1 3, 1 1)), POINT (20 20))",
        );
        assert_eq!(
            touching
                .cluster_geometry_intersects()
                .unwrap()
                .num_clusters(),
            2
        );
        assert_eq!(
            touching
                .cluster_envelope_intersects()
                .unwrap()
                .num_clusters(),
            2
        );

        let mut tree = StrTree::new();
        tree.insert(&wkt("POINT (0 0)"), 0usize).unwrap();
        tree.insert(&wkt("POINT (10 10)"), 1usize).unwrap();
        tree.build();
        assert_eq!(tree.query_built_to_vec(&wkt("POINT (0 0)")), vec![&0]);
    }

    #[test]
    fn error_handling_and_multithreaded_determinism_across_4_threads() {
        // Malformed inputs return clean Err values without panicking
        assert!(Geometry::from_wkt("NOT_WKT (1 2)").is_err());
        assert!(Geometry::from_hex_wkb("ZZZZ").is_err());
        assert!(Geometry::from_geojson("{not json").is_err());
        assert!(relate_pattern_match("INVALID", "T********").is_err());

        let poly_a = wkt("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))");
        let poly_b = wkt("POLYGON ((5 5, 15 5, 15 15, 5 15, 5 5))");
        let pts = wkt("MULTIPOINT ((0 0), (10 0), (10 10), (0 10), (5 3), (3 7))");

        let run_pipeline = || -> (String, String, String, String, u64, usize) {
            let inter_wkt = poly_a
                .intersection(&poly_b)
                .unwrap()
                .normalized()
                .to_canonical_wkt();
            let buf_wkt = poly_a
                .buffer(1.5, 8)
                .unwrap()
                .normalized()
                .to_canonical_wkt();
            let cent_wkt = Geometry::from(poly_a.centroid().unwrap()).to_canonical_wkt();
            let vor_wkt = pts
                .voronoi_diagram(Some(&poly_a), VoronoiOptions::default())
                .unwrap()
                .normalized()
                .to_canonical_wkt();
            let dist_bits = poly_a.hausdorff_distance(&poly_b).unwrap().to_bits();
            let clusters = pts.cluster_dbscan(4.0, 2).unwrap().num_clusters();
            (inter_wkt, buf_wkt, cent_wkt, vor_wkt, dist_bits, clusters)
        };

        let baseline = run_pipeline();
        std::thread::scope(|scope| {
            let handles: Vec<_> = (0..4).map(|_| scope.spawn(run_pipeline)).collect();
            for handle in handles {
                assert_eq!(handle.join().unwrap(), baseline);
            }
        });
    }

    #[test]
    fn soa_coordinate_arrays_typed_options_and_fluent_builders() {
        fn assert_copy_eq<T: Copy + PartialEq>() {}
        assert_copy_eq::<GeosContext>();

        // CoordinateSequence SoA roundtrips across XY, XYZ, XYM, XYZM, empty, and mismatches
        let empty_seq = CoordinateSequence::from_arrays(&[], &[], None, None).unwrap();
        assert!(empty_seq.is_empty());
        assert!(empty_seq.to_arrays().xs.is_empty());

        let xs = [1.0, 2.0, 3.0];
        let ys = [4.0, 5.0, 6.0];
        let zs = [7.0, 8.0, 9.0];
        let ms = [10.0, 20.0, 30.0];

        // XY sequence: copy_to_arrays fills absent Z/M buffers with NaN
        let seq_xy = CoordinateSequence::from_arrays(&xs, &ys, None, None).unwrap();
        assert!(!seq_xy.has_z() && !seq_xy.has_m());
        let arr_xy = seq_xy.to_arrays();
        assert_eq!(arr_xy.xs, xs);
        assert!(arr_xy.zs.is_none() && arr_xy.ms.is_none());
        let (mut ox, mut oy, mut oz, mut om) = ([0.0; 3], [0.0; 3], [0.0; 3], [0.0; 3]);
        seq_xy
            .copy_to_arrays(&mut ox, &mut oy, Some(&mut oz), Some(&mut om))
            .unwrap();
        assert_eq!(ox, xs);
        assert_eq!(oy, ys);
        assert!(oz.iter().all(|v| v.is_nan()));
        assert!(om.iter().all(|v| v.is_nan()));

        // XYZ & XYM
        let seq_xyz = CoordinateSequence::from_arrays(&xs, &ys, Some(&zs), None).unwrap();
        assert_eq!(seq_xyz.to_arrays().zs.unwrap(), zs);
        assert!(seq_xyz.to_arrays().ms.is_none());
        let seq_xym = CoordinateSequence::from_arrays(&xs, &ys, None, Some(&ms)).unwrap();
        assert!(seq_xym.to_arrays().zs.is_none());
        assert_eq!(seq_xym.to_arrays().ms.unwrap(), ms);

        // XYZM
        let seq = CoordinateSequence::from_arrays(&xs, &ys, Some(&zs), Some(&ms)).unwrap();
        assert_eq!(seq.len(), 3);
        assert!(seq.has_z() && seq.has_m());
        let arrays = seq.to_arrays();
        assert_eq!(arrays.xs, xs);
        assert_eq!(arrays.ys, ys);
        assert_eq!(arrays.zs.unwrap(), zs);
        assert_eq!(arrays.ms.unwrap(), ms);
        seq.copy_to_arrays(&mut ox, &mut oy, Some(&mut oz), Some(&mut om))
            .unwrap();
        assert_eq!(oz, zs);
        assert_eq!(om, ms);
        // Mismatched lengths & undersized output slices return Err
        assert!(CoordinateSequence::from_arrays(&xs, &[1.0], None, None).is_err());
        assert!(CoordinateSequence::from_arrays(&xs, &ys, Some(&[1.0]), None).is_err());
        assert!(CoordinateSequence::from_arrays(&xs, &ys, None, Some(&[1.0])).is_err());
        assert!(seq
            .copy_to_arrays(&mut [0.0; 2], &mut oy, None, None)
            .is_err());
        assert!(seq
            .copy_to_arrays(&mut ox, &mut oy, Some(&mut [0.0; 2]), None)
            .is_err());

        // SnappingDistance edge cases: NaN, ±inf, 0.0, -0.0, positive, negative
        assert_eq!(
            SnappingDistance::from_raw(-1.0).unwrap(),
            SnappingDistance::Auto
        );
        assert_eq!(
            SnappingDistance::from_raw(0.0).unwrap(),
            SnappingDistance::Disabled
        );
        assert_eq!(
            SnappingDistance::from_raw(-0.0).unwrap(),
            SnappingDistance::Disabled
        );
        assert_eq!(
            SnappingDistance::from_raw(0.5).unwrap(),
            SnappingDistance::Distance(0.5)
        );
        assert!(SnappingDistance::from_raw(f64::NAN).is_err());
        assert!(SnappingDistance::from_raw(f64::INFINITY).is_err());
        assert!(SnappingDistance::from_raw(f64::NEG_INFINITY).is_err());
        assert!(SnappingDistance::Distance(0.0).to_raw().is_err());
        assert!(SnappingDistance::Distance(-1.0).to_raw().is_err());
        assert!(SnappingDistance::Distance(f64::INFINITY).to_raw().is_err());
        assert!(SnappingDistance::Distance(f64::NAN).to_raw().is_err());
        assert_eq!(SnappingDistance::Distance(0.25).to_raw().unwrap(), 0.25);

        // Validity / IsValidOptions (ESRI self-touching ring forming hole)
        let self_touch = wkt("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0), (5 0, 2 5, 8 5, 5 0))");
        assert!(self_touch.validity().unwrap().is_valid());
        let esri_ring = wkt("POLYGON ((0 0, 5 0, 3 4, 7 4, 5 0, 10 0, 10 10, 0 10, 0 0))");
        assert!(!esri_ring.validity().unwrap().is_valid());
        assert!(esri_ring
            .validity_with_options(
                IsValidOptions::new().with_allow_self_touching_ring_forming_hole(true)
            )
            .unwrap()
            .is_valid());

        // PrecisionOptions & distance_within edge cases (negative / NaN thresholds)
        let a = Geometry::rectangle(0.0, 0.0, 10.0, 10.0);
        let b = Geometry::rectangle(5.0, 5.0, 15.0, 15.0);
        assert!(!a.distance_within(&b, -1.0));
        assert!(!a.distance_within(&b, f64::NAN));
        let reduced = wkt("LINESTRING (0 0, 0.01 0)")
            .set_precision(1.0, PrecisionOptions::new().with_keep_collapsed(true))
            .unwrap();
        assert!(!reduced.is_empty());

        // Fluent I/O & buffer builders
        let bp = BufferParameters::new()
            .with_quadrant_segments(4)
            .with_end_cap_style(EndCapStyle::Flat);
        assert_eq!(bp.quadrant_segments(), 4);
        let wkt_str = WktWriter::new()
            .with_rounding_precision(Some(1))
            .with_trim(false)
            .write(&Geometry::point(1.25, 3.75));
        assert_eq!(wkt_str, "POINT (1.2 3.8)");
        let gj_compact = a.to_geojson_pretty(None).unwrap();
        assert!(!gj_compact.contains('\n'));
        let gj_indented = a.to_geojson_pretty(Some(2)).unwrap();
        assert!(gj_indented.contains('\n'));

        // GeoJsonWriter pretty formatting across Feature and FeatureCollection
        let feat = io::GeoJsonFeature::with_id(
            Geometry::point(1.0, 2.0),
            std::collections::BTreeMap::new(),
            "f1",
        );
        let fc = io::GeoJsonFeatureCollection::new(vec![feat.clone()]);
        let gjw = GeoJsonWriter::new();
        assert!(!gjw
            .write_feature_pretty(&feat, None)
            .unwrap()
            .contains('\n'));
        assert!(gjw
            .write_feature_pretty(&feat, Some(2))
            .unwrap()
            .contains('\n'));
        assert!(!gjw
            .write_feature_collection_pretty(&fc, None)
            .unwrap()
            .contains('\n'));
        assert!(gjw
            .write_feature_collection_pretty(&fc, Some(2))
            .unwrap()
            .contains('\n'));

        // Undeclared-dimension CoordinateSequence SoA roundtrip preserves has_z() == false
        let mut undeclared = CoordinateSequence::with_dim(2, 0).unwrap();
        undeclared.set_x(0, 1.0);
        undeclared.set_y(0, 2.0);
        undeclared.set_x(1, 3.0);
        undeclared.set_y(1, 4.0);
        assert!(!undeclared.has_z());
        let arrays = undeclared.to_arrays();
        assert_eq!(arrays.xs, vec![1.0, 3.0]);
        assert_eq!(arrays.ys, vec![2.0, 4.0]);
        assert!(arrays.zs.is_none());
        assert!(arrays.ms.is_none());
        let rt = CoordinateSequence::from_arrays(
            &arrays.xs,
            &arrays.ys,
            arrays.zs.as_deref(),
            arrays.ms.as_deref(),
        )
        .unwrap();
        assert!(!rt.has_z());
        let mut ox2 = [0.0_f64; 2];
        let mut oy2 = [0.0_f64; 2];
        let mut oz2 = [0.0_f64; 2];
        undeclared
            .copy_to_arrays(&mut ox2, &mut oy2, Some(&mut oz2), None)
            .unwrap();
        assert_eq!(ox2, [1.0, 3.0]);
        assert_eq!(oy2, [2.0, 4.0]);
        assert!(oz2.iter().all(|v| v.is_nan()));

        // CoverageCleanParams invariants (finite gap width, typed snapping setter/getter)
        let mut clean_params = CoverageCleanParams::new();
        assert_eq!(clean_params.snapping(), SnappingDistance::Auto);
        clean_params
            .set_snapping(SnappingDistance::Distance(0.25))
            .unwrap();
        assert_eq!(clean_params.snapping(), SnappingDistance::Distance(0.25));
        assert!(clean_params
            .set_snapping(SnappingDistance::Distance(f64::NAN))
            .is_err());
        assert!(clean_params.set_gap_maximum_width(f64::INFINITY).is_err());

        // Curved Geometry::disjoint matches !intersects (envelope-disjoint and CurvePolygon vs Point)
        let arc = wkt("CIRCULARSTRING (0 0, 1 1, 2 0)");
        let far_pt = Geometry::point(100.0, 100.0);
        assert!(arc.disjoint(&far_pt).unwrap());
        assert!(!arc.intersects(&far_pt).unwrap());
        let disk = wkt("CURVEPOLYGON (CIRCULARSTRING (0 0, 2 2, 4 0, 2 -2, 0 0))");
        let inside_pt = Geometry::point(2.0, 0.0);
        assert!(!disk.disjoint(&inside_pt).unwrap());
        assert!(disk.intersects(&inside_pt).unwrap());
        assert!(disk.disjoint(&far_pt).unwrap());

        // Zero-copy distance_indexed, hilbert_code, and project/project_normalized with concrete Point
        assert!(
            (Geometry::rectangle(0.0, 0.0, 2.0, 2.0)
                .distance_indexed(&Geometry::rectangle(5.0, 0.0, 7.0, 2.0))
                .unwrap()
                - 3.0)
                .abs()
                < 1e-12
        );
        let concrete_pt = Point::from_xy(CoordinateXY::new(5.0, 0.0), &GeometryFactory::new());
        let seg = wkt("LINESTRING (0 0, 10 0)");
        assert!((seg.project(&concrete_pt).unwrap() - 5.0).abs() < 1e-12);
        assert!((seg.project_normalized(&concrete_pt).unwrap() - 0.5).abs() < 1e-12);
        let _ = seg
            .hilbert_code(&Geometry::rectangle(0.0, 0.0, 10.0, 10.0), 8)
            .unwrap();

        // OwnedPreparedGeometry GeometryCollection RelateNG cache round-trip (adjacent polygons + lazy hydration)
        let gc = wkt(
            "GEOMETRYCOLLECTION (POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0)), POLYGON ((10 0, 20 0, 20 10, 10 10, 10 0)))",
        );
        let owned_gc = gc.into_prepared().unwrap();
        // Shared edge midpoint (10, 5) is interior under RelateNG union semantics
        assert!(owned_gc.contains(&Geometry::point(10.0, 5.0)).unwrap());
        assert!(owned_gc.touches(&Geometry::point(0.0, 5.0)).unwrap());
        assert!(!owned_gc.touches(&Geometry::point(100.0, 100.0)).unwrap());
        assert!(owned_gc.disjoint(&Geometry::point(100.0, 100.0)).unwrap());
        assert_eq!(
            owned_gc
                .relate(&Geometry::point(10.0, 5.0))
                .unwrap()
                .to_string(),
            "0F2FF1FF2"
        );
    }

    #[test]
    fn geos_context_methods_capi_polygonize_all_is_ccw_and_public_exports() {
        // Verify newly exported iterator & topology types are reachable from public modules
        let im = Geometry::rectangle(0.0, 0.0, 10.0, 10.0)
            .relate(&Geometry::rectangle(5.0, 5.0, 15.0, 15.0))
            .unwrap();
        assert_eq!(
            im.get(coord::Location::Interior, coord::Location::Interior),
            Dimension::A
        );

        let ccw_ring = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(4.0, 0.0),
            CoordinateXY::new(4.0, 4.0),
            CoordinateXY::new(0.0, 4.0),
            CoordinateXY::new(0.0, 0.0),
        ]);
        let cw_ring = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(0.0, 4.0),
            CoordinateXY::new(4.0, 4.0),
            CoordinateXY::new(4.0, 0.0),
            CoordinateXY::new(0.0, 0.0),
        ]);
        assert!(ccw_ring.is_ccw());
        assert!(!cw_ring.is_ccw());
        let _: coord::CoordinateSequenceIter<'_, CoordinateXY> = ccw_ring.iter_xy();
        let _: coord::CoordinateSequenceSegments<'_, CoordinateXY> = ccw_ring.segments();

        // Geometry::polygonize_all across both &[Geometry] and &[&Geometry]
        let edges = [
            wkt("LINESTRING (0 0, 10 0)"),
            wkt("LINESTRING (10 0, 10 10)"),
            wkt("LINESTRING (10 10, 0 10)"),
            wkt("LINESTRING (0 10, 0 0)"),
        ];
        assert!((Geometry::polygonize_all(&edges).unwrap().area() - 100.0).abs() < 1e-10);
        let edge_refs: Vec<&Geometry> = edges.iter().collect();
        assert!((Geometry::polygonize_all(&edge_refs).unwrap().area() - 100.0).abs() < 1e-10);

        // GeosContext inherent methods with curve auto-linearization
        let ctx = GeosContext::new()
            .with_curve_to_line_params(CurveToLineParams::from_step_size_degrees(15.0).unwrap());

        let arc = wkt_srid("CIRCULARSTRING (0 0, 2 2, 4 0)", 4326);
        let chord = wkt_srid("LINESTRING (0 0, 4 0)", 4326);
        let disk = wkt_srid(
            "CURVEPOLYGON (CIRCULARSTRING (0 0, 2 2, 4 0, 2 -2, 0 0))",
            4326,
        );
        let rect = Geometry::rectangle(0.0, 0.0, 10.0, 10.0);
        let rect2 = Geometry::rectangle(5.0, 5.0, 15.0, 15.0);
        let pt: Point = Geometry::point(2.0, 0.5).try_into().unwrap();

        // Predicates & DE-9IM on curved inputs + concrete &Point via AsGeometryRef
        assert!(ctx.intersects(&arc, &chord).unwrap());
        assert!(!ctx.disjoint(&arc, &chord).unwrap());
        assert!(ctx.touches(&arc, &chord).unwrap());
        assert!(ctx.contains(&disk, &pt).unwrap());
        assert!(ctx.covers(&disk, &pt).unwrap());
        assert!(ctx.within(&pt, &disk).unwrap());
        assert!(ctx.covered_by(&pt, &disk).unwrap());
        assert!(ctx.equals_topo(&arc, &arc).unwrap());
        assert!(ctx.overlaps(&rect, &rect2).unwrap());
        assert!(!ctx.crosses(&rect, &rect2).unwrap());
        assert!(ctx.relate(&disk, &pt).unwrap().is_contains());
        assert!(ctx.relate_pattern(&disk, &pt, "0********").unwrap());
        assert!(ctx
            .relate_with_rule(&arc, &chord, BoundaryNodeRule::Mod2)
            .unwrap()
            .is_intersects());

        // PreparedGeometry predicates via GeosContext with curved query geometry
        let pg = rect.prepare().unwrap();
        assert!(ctx.prepared_intersects(&pg, &arc).unwrap());
        assert!(!ctx.prepared_disjoint(&pg, &arc).unwrap());
        assert!(ctx.prepared_contains(&pg, &arc).unwrap());
        assert!(!ctx.prepared_contains_properly(&pg, &arc).unwrap());
        assert!(ctx.prepared_covers(&pg, &arc).unwrap());
        assert!(!ctx.prepared_covered_by(&pg, &arc).unwrap());
        assert!(!ctx.prepared_crosses(&pg, &arc).unwrap());
        assert!(!ctx.prepared_overlaps(&pg, &arc).unwrap());
        assert!(!ctx.prepared_touches(&pg, &arc).unwrap());
        assert!(!ctx.prepared_within(&pg, &arc).unwrap());
        assert!(ctx.prepared_relate(&pg, &arc).unwrap().is_contains());
        assert!(ctx.prepared_relate_pattern(&pg, &arc, "1********").unwrap());

        // Buffer & offset curve
        assert!(ctx.buffer(&arc, 0.5, 4).unwrap().area() > 0.0);
        assert!(
            ctx.buffer_with_style(&arc, 0.5, 4, EndCapStyle::Flat, JoinStyle::Bevel, 5.0)
                .unwrap()
                .area()
                > 0.0
        );
        assert!(
            ctx.buffer_with_params(
                &arc,
                0.5,
                BufferParameters::new().with_end_cap_style(EndCapStyle::Square),
            )
            .unwrap()
            .area()
                > 0.0
        );
        assert!(
            ctx.offset_curve(&arc, 0.5, 4, JoinStyle::Round, 5.0)
                .unwrap()
                .length()
                > 0.0
        );

        // Core overlay & grid operations
        let inter = ctx.intersection(&disk, &rect).unwrap();
        assert_eq!(inter.srid(), 4326);
        assert!(inter.area() > 5.0);
        assert!(ctx.union(&disk, &rect).unwrap().area() > 100.0);
        assert!(ctx.difference(&disk, &rect).unwrap().area() > 5.0);
        assert!((ctx.sym_difference(&disk, &rect).unwrap().area() - 100.0).abs() < 0.5);
        assert!(ctx.unary_union(&disk).unwrap().area() > 10.0);
        assert!(ctx.disjoint_subset_union(&disk).unwrap().area() > 10.0);
        assert!(ctx.clip_by_rect(&disk, 0.0, 0.0, 4.0, 4.0).unwrap().area() > 5.0);
        assert!(
            ctx.subdivide_by_grid(&disk, 0.0, -2.0, 4.0, 2.0, 2, 2, false)
                .unwrap()
                .area()
                > 10.0
        );
        let fracs = ctx
            .grid_intersection_fractions(&disk, 0.0, -2.0, 4.0, 2.0, 2, 2)
            .unwrap();
        assert_eq!(fracs.num_rows(), 2);
        assert!(ctx.shared_paths(&chord, &chord).unwrap().num_geometries() == 2);

        // Distance, Hausdorff, Fréchet, linear referencing
        assert!(ctx.distance(&arc, &pt).unwrap() > 0.0);
        assert!(ctx.distance_within(&arc, &pt, 5.0).unwrap());
        assert!(ctx.distance_indexed(&arc, &pt).unwrap() > 0.0);
        assert!(ctx.nearest_points(&arc, &pt).unwrap().is_some());
        assert!(ctx.hausdorff_distance(&arc, &chord).unwrap() > 1.5);
        assert!(ctx.hausdorff_distance_densify(&arc, &chord, 0.5).unwrap() > 1.5);
        assert!(
            ctx.hausdorff_distance_with_points(&arc, &chord)
                .unwrap()
                .distance
                > 1.5
        );
        assert!(
            ctx.hausdorff_distance_densify_with_points(&arc, &chord, 0.5)
                .unwrap()
                .distance
                > 1.5
        );
        assert!(ctx.frechet_distance(&arc, &chord).unwrap() > 1.5);
        assert!(ctx.frechet_distance_densify(&arc, &chord, 0.5).unwrap() > 1.5);
        assert!(ctx.project(&arc, &pt).unwrap() > 0.0);
        let pn = ctx.project_normalized(&arc, &pt).unwrap();
        assert!((0.0..=1.0).contains(&pn));
        let ip: Point = ctx.interpolate(&arc, 1.0).unwrap();
        assert_eq!(ip.srid(), 4326);
        let ipn: Point = ctx.interpolate_normalized(&arc, 0.5).unwrap();
        assert_eq!(ipn.srid(), 4326);
        assert!(ctx.line_substring(&arc, 0.25, 0.75).unwrap().length() > 0.0);

        // Boundary, centroid, interior point
        let bnd = ctx.boundary(&disk).unwrap();
        assert_eq!(bnd.srid(), 4326);
        assert!(!bnd.is_empty());
        assert!(!ctx
            .boundary_with_rule(&arc, BoundaryNodeRule::EndPoint)
            .unwrap()
            .is_empty());
        assert_eq!(ctx.centroid(&disk).unwrap().srid(), 4326);
        assert_eq!(ctx.point_on_surface(&disk).unwrap().srid(), 4326);

        // Validity, simplicity, make_valid, simplify, hulls, enclosing shapes
        assert!(ctx.is_valid(&disk).unwrap());
        assert_eq!(ctx.is_valid_reason(&disk).unwrap(), "Valid Geometry");
        assert!(ctx.validity(&disk).unwrap().is_valid());
        assert!(ctx
            .validity_with_options(&disk, IsValidOptions::default())
            .unwrap()
            .is_valid());
        assert!(ctx.is_simple(&arc).unwrap());
        assert!(ctx.simplicity(&arc, false).unwrap().is_simple());
        assert!(ctx.make_valid(&disk).unwrap().is_valid().unwrap());
        assert!(ctx
            .make_valid_with_params(
                &disk,
                MakeValidParams::new().with_method(MakeValidMethod::Structure)
            )
            .unwrap()
            .is_valid()
            .unwrap());
        assert!(!ctx.simplify(&arc, 0.1).unwrap().is_empty());
        assert!(!ctx
            .topology_preserve_simplify(&arc, 0.1)
            .unwrap()
            .is_empty());
        assert!(ctx.polygon_hull_simplify(&disk, true, 0.5).unwrap().area() > 0.0);
        assert!(
            ctx.polygon_hull_simplify_mode(&disk, true, PolygonHullParameterMode::AreaRatio, 0.2)
                .unwrap()
                .area()
                > 0.0
        );
        assert!(ctx.convex_hull(&arc).unwrap().area() > 0.0);
        assert!(ctx.concave_hull(&arc, 0.5, false).unwrap().area() > 0.0);
        assert!(
            ctx.concave_hull_by_length(&arc, 10.0, false)
                .unwrap()
                .area()
                > 0.0
        );
        assert!(
            ctx.concave_hull_of_polygons(&disk, ConcaveHullOfPolygonsOptions::new(0.5))
                .unwrap()
                .area()
                > 0.0
        );
        assert!(ctx.minimum_rotated_rectangle(&disk).unwrap().area() > 12.0);
        assert!(ctx.minimum_bounding_circle(&disk).unwrap().radius > 1.9);
        let mw: LineString = ctx.minimum_width(&disk).unwrap();
        assert_eq!(mw.srid(), 4326);
        assert!(mw.length() > 3.5);
        let mic: LineString = ctx.maximum_inscribed_circle(&disk, 0.1).unwrap();
        assert_eq!(mic.srid(), 4326);
        assert!(mic.length() > 1.8);
        // Verify None infers cleanly without turbofish on largest_empty_circle
        let pts = wkt("MULTIPOINT ((0 0), (10 0), (10 10), (0 10), (5 5))");
        let lec_none: LineString = ctx.largest_empty_circle(&pts, None, 0.1).unwrap();
        assert!(lec_none.length() > 2.0);
        let lec_bnd: LineString = ctx.largest_empty_circle(&pts, Some(&rect), 0.1).unwrap();
        assert!(lec_bnd.length() > 2.0);
        assert!(ctx.minimum_clearance(&disk).unwrap() > 0.0);
        let mc: LineString = ctx.minimum_clearance_line(&disk).unwrap();
        assert_eq!(mc.srid(), 4326);
        assert!(!mc.is_empty());

        // Triangulation, coverages & clustering via GeosContext
        assert!(
            ctx.constrained_delaunay_triangulation(&disk)
                .unwrap()
                .num_geometries()
                > 0
        );
        let cov = wkt(
            "GEOMETRYCOLLECTION (POLYGON ((0 0, 5 0, 5 5, 0 5, 0 0)), POLYGON ((5 0, 10 0, 10 5, 5 5, 5 0)))",
        );
        assert!(ctx.coverage_is_valid(&cov, 0.0).unwrap().valid);
        assert!((ctx.coverage_union(&cov).unwrap().area() - 50.0).abs() < 1e-10);
        assert_eq!(
            ctx.coverage_simplify_vw(&cov, 0.1, false)
                .unwrap()
                .num_geometries(),
            2
        );
        assert_eq!(ctx.coverage_clean(&cov).unwrap().num_geometries(), 2);
        assert_eq!(
            ctx.coverage_clean_with_params(&cov, CoverageCleanParams::new())
                .unwrap()
                .num_geometries(),
            2
        );
        let cluster_pts = wkt("MULTIPOINT ((0 0), (0.5 0), (10 10), (10.5 10))");
        let db = ctx.cluster_dbscan(&cluster_pts, 1.0, 2).unwrap();
        let _: cluster::ClustersIter<'_> = (&db).into_iter();
        assert_eq!(db.num_clusters(), 2);
        assert_eq!(
            ctx.cluster_geometry_distance(&cluster_pts, 1.0)
                .unwrap()
                .num_clusters(),
            2
        );
        assert_eq!(
            ctx.cluster_geometry_intersects(&cov)
                .unwrap()
                .num_clusters(),
            1
        );

        // Verify geos_rs::capi 1:1 C-API surface & constants
        assert_eq!(capi::GEOSBUF_CAP_FLAT, 2);
        assert!(capi::intersects(&rect, &rect2).unwrap());
        assert!((capi::intersection(&rect, &rect2).unwrap().area() - 25.0).abs() < 1e-10);
        let _: index::StrTreeIter<'_, usize> = StrTree::<usize>::new().iter();
    }
}
