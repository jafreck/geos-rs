//! Zero-dependency, 100% safe-Rust port of GEOS 3.15.1 (C-API 1.21.2 / JTS 1.20.0) with `Result`
//! error handling, zero `extern "C"` exports, zero raw pointers, zero shared mutable global state,
//! and full `wasm32` compatibility.
//!
//! This crate re-exports the complete safe-Rust C-API parity surface at the crate root
//! alongside the [`GeometryExt`] extension trait for ergonomic method-call workflows on
//! [`Geometry`], topic facade submodules under [`api`] (`api::context`, `api::io`,
//! `api::geom_ops`, `api::predicates`, `api::overlay`, `api::buffer`, `api::distance`,
//! `api::valid_simplify`, and `api::triangulate_coverage_cluster`), and the internal
//! subsystem modules ([`core`], [`geom`], [`io`], [`overlay`], etc.).
//!
//! # Quickstart
//!
//! ```rust
//! use geos_rs::{geom_from_wkt, GeometryExt};
//!
//! let a = geom_from_wkt("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))")?;
//! let b = geom_from_wkt("POLYGON ((5 5, 15 5, 15 15, 5 15, 5 5))")?;
//!
//! let intersection = a.intersection(&b)?;
//! let buffered = intersection.buffer(1.0, 8)?;
//! let prepared = a.prepare()?;
//!
//! assert!(prepared.intersects(&b)?);
//! assert!((intersection.area() - 25.0).abs() < 1e-12);
//! assert!(!buffered.to_wkt().is_empty());
//! # Ok::<(), geos_rs::GeosError>(())
//! ```

#![forbid(unsafe_code)]

pub mod algorithm;
pub mod api;
pub mod buffer;
pub mod core;
pub mod geom;
pub mod index;
pub mod io;
pub mod linearref;
pub mod noding;
pub mod ops;
pub mod overlay;
pub mod planargraph;
pub mod polygonize;
pub mod relate;
pub mod simplify;
pub mod triangulate;
pub mod valid;

pub use crate::algorithm::{BoundaryOp, Centroid, InteriorPoint};
pub use crate::core::{
    BoundaryNodeRule, Coordinate, CoordinateSequence, CoordinateXY, CoordinateXYM, CoordinateXYZM,
    CurveToLineParams, Dimension, Envelope, GeosError, GeosResult, IntersectionMatrix,
    LineToCurveParams, PrecisionModel, PrecisionModelType,
};
pub use crate::geom::{
    CircularString, CompoundCurve, Curve, CurvePolygon, CurveRef, Geometry, GeometryCollection,
    GeometryFactory, GeometryRef, GeometryTypeId, LineString, LinearRing, MultiCurve,
    MultiLineString, MultiPoint, MultiPolygon, MultiSurface, Point, Polygon, SimpleCurve,
    SimpleCurveRef, Surface, SurfaceRef,
};
pub use crate::index::TemplateSTRtree;
pub use api::buffer::{
    buffer, buffer_default, buffer_line_single_sided, buffer_mitred_join, buffer_params_create,
    buffer_params_set_end_cap_style, buffer_params_set_join_style, buffer_params_set_mitre_limit,
    buffer_params_set_quadrant_segments, buffer_params_set_single_sided, buffer_with_context,
    buffer_with_params, buffer_with_params_with_context, buffer_with_style,
    buffer_with_style_codes, buffer_with_style_with_context, end_cap_style_from_i32,
    join_style_from_i32, offset_curve, offset_curve_codes, offset_curve_joined,
    offset_curve_with_context, offset_curve_with_params, single_sided_buffer,
    single_sided_buffer_codes, BufferBuilder, BufferOp, BufferParameters, EndCapStyle, JoinStyle,
    OffsetCurve, GEOSBUF_CAP_FLAT, GEOSBUF_CAP_ROUND, GEOSBUF_CAP_SQUARE, GEOSBUF_JOIN_BEVEL,
    GEOSBUF_JOIN_MITRE, GEOSBUF_JOIN_ROUND,
};
pub use api::context::{
    crate_version, geos_jts_port, geos_library_version, geos_version, version_info, GeosContext,
    VersionInfo, CRATE_VERSION, GEOS_CAPI_FIRST_INTERFACE, GEOS_CAPI_LAST_INTERFACE,
    GEOS_CAPI_VERSION, GEOS_CAPI_VERSION_MAJOR, GEOS_CAPI_VERSION_MINOR, GEOS_CAPI_VERSION_PATCH,
    GEOS_JTS_PORT, GEOS_VERSION, GEOS_VERSION_MAJOR, GEOS_VERSION_MINOR, GEOS_VERSION_PATCH,
};
pub use api::distance::{
    distance, distance_indexed, distance_indexed_with_context, distance_with_context,
    distance_within, distance_within_with_context, frechet_distance, frechet_distance_densify,
    frechet_distance_densify_with_context, frechet_distance_with_context, hausdorff_distance,
    hausdorff_distance_densify, hausdorff_distance_densify_with_context,
    hausdorff_distance_densify_with_points, hausdorff_distance_densify_with_points_with_context,
    hausdorff_distance_with_context, hausdorff_distance_with_points,
    hausdorff_distance_with_points_with_context, interpolate, interpolate_normalized,
    interpolate_normalized_with_context, interpolate_with_context, line_substring,
    line_substring_with_context, nearest_points, nearest_points_coords,
    nearest_points_with_context, project, project_normalized, project_normalized_with_context,
    project_with_context, DiscreteFrechetDistance, DiscreteHausdorffDistance, DistanceOp,
    HausdorffDistanceResult, IndexedFacetDistance, LengthIndexedLine, LinearLocation,
    LocationIndexedLine,
};
pub use api::geom_ops::{
    area, clone_geom, coord_seq_is_ccw, create_circular_string, create_collection,
    create_collection_with_factory, create_compound_curve, create_curve_polygon,
    create_empty_circular_string, create_empty_collection, create_empty_compound_curve,
    create_empty_curve_polygon, create_empty_line_string, create_empty_linear_ring,
    create_empty_point, create_empty_polygon, create_line_string, create_linear_ring, create_point,
    create_point_from_xy, create_point_from_xyz, create_point_with_factory, create_polygon,
    create_rectangle, create_rectangle_with_factory, curve_to_line, curve_to_line_default, densify,
    envelope, extract_unique_points, geom_get_coord_seq, geom_get_coordinate_dimension,
    geom_get_dimensions, geom_get_end_point, geom_get_extent, geom_get_m, geom_get_num_points,
    geom_get_point_n, geom_get_precision, geom_get_start_point, geom_get_x, geom_get_xmax,
    geom_get_xmin, geom_get_y, geom_get_ymax, geom_get_ymin, geom_get_z, geom_info, geom_type,
    geom_type_id, get_curve_n, get_exterior_ring, get_geometry_n, get_interior_ring_n,
    get_num_coordinates, get_num_curves, get_num_geometries, get_num_interior_rings, get_srid,
    has_m, has_z, hilbert_code, hilbert_decode, hilbert_encode, is_closed, is_empty, is_ring,
    length, line_to_curve, line_to_curve_default, minimum_spanning_tree,
    minimum_spanning_tree_summary, morton_code, morton_decode, morton_encode, normalize,
    normalized, orient_polygons, orientation_index, oriented_polygons, release_collection,
    remove_repeated_points, reverse, segment_intersection, segment_intersection_coords, set_srid,
    transform_xy, transform_xy_affine, transform_xyz, transform_xyz_affine, GeometryInfo,
    MinimumSpanningTreeResult, MortonCodeResult,
};
pub use api::io::{
    byte_order_from_i32, geojson_roundtrip, geojson_roundtrip_str, geojson_roundtrip_with_factory,
    geom_from_geojson, geom_from_geojson_with_factory, geom_from_hex_wkb,
    geom_from_hex_wkb_with_factory, geom_from_wkb, geom_from_wkb_with_factory, geom_from_wkt,
    geom_from_wkt_with_factory, geom_to_geojson, geom_to_geojson_formatted, geom_to_hex_wkb,
    geom_to_wkb, geom_to_wkt, parse_input_format, read_geometry, read_wkt_with_options,
    wkb_flavor_from_i32, wkb_roundtrip, wkb_roundtrip_hex, wkb_roundtrip_with_factory,
    wkt_roundtrip, wkt_roundtrip_with_factory, write_canonical_wkt, write_wkt_with_options,
    ByteOrder, GeoJSONFeature, GeoJSONFeatureCollection, GeoJSONReader, GeoJSONType, GeoJSONValue,
    GeoJSONWriter, GeoJsonRoundtripOptions, GeoJsonRoundtripResult, InputFormat, WKBReader,
    WKBWriter, WKTReader, WKTWriter, WkbFlavor, WkbRoundtripOptions, WkbRoundtripResult,
    WktRoundtripOptions,
};
pub use api::overlay::{
    build_area, clip_by_rect, clip_by_rect_with_context, difference, difference_prec,
    difference_sr, disjoint_subset_union, disjoint_subset_union_with_context,
    grid_intersection_fractions, grid_intersection_fractions_vec,
    grid_intersection_fractions_with_context, heuristic_overlay, heuristic_overlay_binary,
    intersection, intersection_prec, intersection_sr, line_dissolve, line_merge,
    line_merge_directed, node, overlay_area_stats, polygonize, polygonize_full,
    polygonize_geometry, polygonize_valid, polygonize_valid_geometry, polygonizer_get_cut_edges,
    polygonizer_get_cut_edges_geometry, set_precision, shared_paths, shared_paths_with_context,
    snap, split, subdivide_by_grid, subdivide_by_grid_with_context, sym_difference,
    sym_difference_prec, sym_difference_sr, unary_union, unary_union_ng, unary_union_prec,
    unary_union_sr, union, union_cascaded, union_prec, union_sr, BoundedGrid, BuildArea,
    CascadedPolygonUnion, CommonBitsOp, DisjointSubsetUnion, EnhancedPrecisionOp, GeometryFixer,
    GeometryNoder, GeometryPrecisionReducer, GeometrySnapper, GeometrySplitter, GridIntersection,
    LineDissolver, LineMerger, LineSequencer, Matrix, OverlapUnion, OverlayAreaStats, OverlayNG,
    OverlayNGRobust, OverlayOpCode, OverlayResultValidator, PolygonizeFullResult, Polygonizer,
    PrecisionReducer, Rectangle, RectangleIntersection, SharedPathsOp, SnapOverlayOp, UnaryUnionNG,
    UnaryUnionOp, GEOS_PREC_KEEP_COLLAPSED, GEOS_PREC_NO_TOPO, GEOS_PREC_VALID_OUTPUT,
};
pub use api::predicates::{
    boundary_node_rule_from_i32, contains, contains_with_context, covered_by,
    covered_by_with_context, covers, covers_with_context, crosses, crosses_with_context, disjoint,
    disjoint_with_context, equals, equals_exact, equals_identical, equals_norm, equals_topo,
    equals_with_context, intersects, intersects_with_context, overlaps, overlaps_with_context,
    prepare, prepared_batch, prepared_contains, prepared_contains_properly,
    prepared_contains_properly_with_context, prepared_contains_with_context, prepared_contains_xy,
    prepared_covered_by, prepared_covered_by_with_context, prepared_covers,
    prepared_covers_with_context, prepared_crosses, prepared_crosses_with_context,
    prepared_disjoint, prepared_disjoint_with_context, prepared_distance, prepared_distance_within,
    prepared_intersects, prepared_intersects_with_context, prepared_intersects_xy,
    prepared_nearest_points, prepared_overlaps, prepared_overlaps_with_context, prepared_relate,
    prepared_relate_pattern, prepared_relate_pattern_with_context, prepared_relate_string,
    prepared_relate_with_context, prepared_suite, prepared_touches, prepared_touches_with_context,
    prepared_within, prepared_within_with_context, relate, relate_boundary_node_rule,
    relate_boundary_node_rule_code, relate_boundary_node_rule_string,
    relate_boundary_node_rule_with_context, relate_pattern, relate_pattern_match,
    relate_pattern_with_context, relate_pattern_with_rule, relate_string, relate_with_context,
    touches, touches_with_context, within, within_with_context, PreparedBatchResult,
    PreparedGeometry, PreparedGeometryFactory, PreparedGeometryOps, PreparedRelateNG,
    PreparedSuiteResult, RelateNG, RelateOp, RelatePredicate, TopologyPredicate,
    GEOSRELATE_BNR_ENDPOINT, GEOSRELATE_BNR_MOD2, GEOSRELATE_BNR_MONOVALENT_ENDPOINT,
    GEOSRELATE_BNR_MULTIVALENT_ENDPOINT, GEOSRELATE_BNR_OGC,
};
pub use api::triangulate_coverage_cluster::{
    cluster_dbscan, cluster_dbscan_slice, cluster_dbscan_with_context, cluster_envelope_distance,
    cluster_envelope_distance_slice, cluster_envelope_intersects,
    cluster_envelope_intersects_slice, cluster_geometry_distance, cluster_geometry_distance_slice,
    cluster_geometry_distance_with_context, cluster_geometry_intersects,
    cluster_geometry_intersects_slice, cluster_geometry_intersects_with_context,
    constrained_delaunay_triangulation, constrained_delaunay_triangulation_with_context,
    coverage_clean, coverage_clean_with_context, coverage_clean_with_params, coverage_edges,
    coverage_edges_i32, coverage_is_valid, coverage_is_valid_with_context, coverage_simplify_vw,
    coverage_simplify_vw_i32, coverage_simplify_vw_with_context, coverage_union,
    coverage_union_with_context, delaunay_triangulation, strtree_scenario, voronoi_diagram,
    voronoi_diagram_flags, voronoi_diagram_with_options, AbstractClusterFinder, ClusterInfo,
    Clusters, ConstrainedDelaunayTriangulator, CoverageCleanParams, CoverageCleaner,
    CoverageEdgeType, CoverageEdges, CoverageSimplifier, CoverageUnion, CoverageValidationResult,
    CoverageValidator, DBSCANClusterFinder, DelaunayTriangulationBuilder,
    EnvelopeDistanceClusterFinder, EnvelopeIntersectsClusterFinder, GeometryDistanceClusterFinder,
    GeometryIntersectsClusterFinder, OverlapMergeStrategy, StrTree, StrTreeScenarioResult,
    VoronoiDiagramBuilder, VoronoiOptions, CLUSTER_NONE, GEOS_VORONOI_ONLY_EDGES,
    GEOS_VORONOI_PRESERVE_ORDER,
};
pub use api::valid_simplify::{
    concave_hull, concave_hull_by_length, concave_hull_by_length_with_context,
    concave_hull_of_polygons, concave_hull_of_polygons_with_context, concave_hull_with_context,
    convex_hull, convex_hull_with_context, is_simple, is_simple_detail,
    is_simple_detail_with_context, is_simple_with_context, is_valid, is_valid_detail,
    is_valid_detail_flags, is_valid_detail_with_context, is_valid_reason,
    is_valid_reason_with_context, is_valid_with_context, largest_empty_circle,
    largest_empty_circle_with_context, make_valid, make_valid_method_from_i32,
    make_valid_with_context, make_valid_with_params, maximum_inscribed_circle,
    maximum_inscribed_circle_with_context, minimum_bounding_circle,
    minimum_bounding_circle_with_context, minimum_clearance, minimum_clearance_line,
    minimum_clearance_line_with_context, minimum_clearance_with_context, minimum_rotated_rectangle,
    minimum_rotated_rectangle_with_context, minimum_width, minimum_width_with_context,
    polygon_hull_simplify, polygon_hull_simplify_mode, polygon_hull_simplify_mode_i32,
    polygon_hull_simplify_mode_with_context, polygon_hull_simplify_with_context, simplify,
    topology_preserve_simplify, ConcaveHull, ConcaveHullOfPolygons, ConvexHull,
    DouglasPeuckerSimplifier, ExactMaxInscribedCircle, IsSimpleOp, IsValidOp, LargestEmptyCircle,
    MakeValid, MakeValidMethod, MakeValidParams, MaximumInscribedCircle, MinimumAreaRectangle,
    MinimumBoundingCircle, MinimumBoundingCircleResult, MinimumClearance, MinimumDiameter,
    PolygonHullParameterMode, PolygonHullSimplifier, SimpleDetail, TopologyPreservingSimplifier,
    TopologyValidationError, TopologyValidationErrorType, ValidDetail,
    GEOSVALID_ALLOW_SELFTOUCHING_RING_FORMING_HOLE, GEOS_MAKE_VALID_LINEWORK,
    GEOS_MAKE_VALID_STRUCTURE,
};

// ============================================================================
// Top-Level Boundary, Centroid, and Interior Point Facades
// ============================================================================

/// Computes the topological boundary of `g` under the default OGC SFS (Mod-2) rule
/// (`GEOSBoundary_r`), preserving `g.srid()`.
pub fn boundary(g: &Geometry) -> GeosResult<Geometry> {
    let mut out = BoundaryOp::get_boundary_default(g)?;
    out.set_srid(g.srid());
    Ok(out)
}

/// Computes the topological boundary of `g` under an explicit [`BoundaryNodeRule`],
/// preserving `g.srid()`.
pub fn boundary_with_rule(g: &Geometry, rule: BoundaryNodeRule) -> GeosResult<Geometry> {
    let mut out = BoundaryOp::get_boundary_with_rule(g, rule)?;
    out.set_srid(g.srid());
    Ok(out)
}

/// Computes the centroid `Point` of `g` (`GEOSGetCentroid_r`), returning `POINT EMPTY`
/// for empty geometries and preserving `g.srid()`.
pub fn get_centroid(g: &Geometry) -> GeosResult<Geometry> {
    let mut pt: Geometry = Centroid::geometry_centroid_point(g)?.into();
    pt.set_srid(g.srid());
    Ok(pt)
}

/// Idiomatic alias for [`get_centroid`].
#[inline]
pub fn centroid(g: &Geometry) -> GeosResult<Geometry> {
    get_centroid(g)
}

/// Context-aware variant of [`get_centroid`] (`GEOSGetCentroid_r`), linearizing curved
/// inputs when configured on `ctx` and preserving `g.srid()`.
pub fn get_centroid_with_context(ctx: &GeosContext, g: &Geometry) -> GeosResult<Geometry> {
    let input = ctx.convert_to_line_if_needed(g)?;
    let mut pt: Geometry = Centroid::geometry_centroid_point(&input)?.into();
    pt.set_srid(g.srid());
    Ok(pt)
}

/// Computes a point guaranteed to lie in the interior of `g` (`GEOSPointOnSurface_r` /
/// `Geometry::getInteriorPoint()`), returning `POINT EMPTY` for empty geometries and
/// preserving `g.srid()`.
pub fn point_on_surface(g: &Geometry) -> GeosResult<Geometry> {
    let mut pt: Geometry = InteriorPoint::get_interior_point(g)?.into();
    pt.set_srid(g.srid());
    Ok(pt)
}

/// Idiomatic alias for [`point_on_surface`] matching `Geometry::getInteriorPoint()`.
#[inline]
pub fn interior_point(g: &Geometry) -> GeosResult<Geometry> {
    point_on_surface(g)
}

/// Context-aware variant of [`point_on_surface`] (`GEOSPointOnSurface_r`), linearizing
/// curved inputs when configured on `ctx` and preserving `g.srid()`.
pub fn point_on_surface_with_context(ctx: &GeosContext, g: &Geometry) -> GeosResult<Geometry> {
    let input = ctx.convert_to_line_if_needed(g)?;
    let mut pt: Geometry = InteriorPoint::get_interior_point(&input)?.into();
    pt.set_srid(g.srid());
    Ok(pt)
}

// ============================================================================
// High-Level GeometryExt Convenience Trait
// ============================================================================

mod sealed {
    pub trait Sealed {}
    impl Sealed for crate::geom::Geometry {}
}

/// High-level safe-Rust extension methods on [`Geometry`] exposing the full GEOS 3.15.1
/// operation suite (serialization, spatial predicates, prepared geometry, overlay, buffer,
/// distance, linear referencing, validation, repair, simplification, hulls, enclosing
/// shapes, triangulation, polygonal coverage, and spatial clustering).
///
/// Pure layer-1 properties (`envelope`, `boundary`, `area`, `length`, `normalize`,
/// `normalized`, `reverse`, `equals_exact`, `equals_identical`, `srid`, `is_empty`, etc.)
/// are inherent methods on [`Geometry`] itself.
pub trait GeometryExt: sealed::Sealed {
    // -- Serialization & inspection ------------------------------------------

    /// Serializes this geometry to WKT with default GEOS 3.15.1 formatting.
    fn to_wkt(&self) -> String;

    /// Serializes this geometry to canonical WKT (`rounding_precision=16`, `trim=true`, `output_dim=4`).
    fn to_canonical_wkt(&self) -> String;

    /// Serializes this geometry to binary WKB bytes.
    fn to_wkb(&self) -> GeosResult<Vec<u8>>;

    /// Serializes this geometry to uppercase HEXWKB.
    fn to_hex_wkb(&self) -> GeosResult<String>;

    /// Serializes this geometry to compact RFC 7946 GeoJSON.
    fn to_geojson(&self) -> GeosResult<String>;

    /// Serializes this geometry to GeoJSON with indentation (`indent < 0` for compact).
    fn to_geojson_formatted(&self, indent: i32) -> GeosResult<String>;

    /// Returns comprehensive [`GeometryInfo`] metadata for this geometry.
    fn info(&self) -> GeometryInfo;

    // -- Spatial predicates & DE-9IM -----------------------------------------

    /// Tests whether `self` and `other` are disjoint (`RelateNG`).
    fn disjoint(&self, other: &Geometry) -> GeosResult<bool>;

    /// Tests whether `self` touches `other` (`RelateNG`).
    fn touches(&self, other: &Geometry) -> GeosResult<bool>;

    /// Tests whether `self` intersects `other` (`RelateNG`).
    fn intersects(&self, other: &Geometry) -> GeosResult<bool>;

    /// Tests whether `self` crosses `other` (`RelateNG`).
    fn crosses(&self, other: &Geometry) -> GeosResult<bool>;

    /// Tests whether `self` is within `other` (`RelateNG`).
    fn within(&self, other: &Geometry) -> GeosResult<bool>;

    /// Tests whether `self` contains `other` (`RelateNG`).
    fn contains(&self, other: &Geometry) -> GeosResult<bool>;

    /// Tests whether `self` overlaps `other` (`RelateNG`).
    fn overlaps(&self, other: &Geometry) -> GeosResult<bool>;

    /// Tests whether `self` covers `other` (`RelateNG`).
    fn covers(&self, other: &Geometry) -> GeosResult<bool>;

    /// Tests whether `self` is covered by `other` (`RelateNG`).
    fn covered_by(&self, other: &Geometry) -> GeosResult<bool>;

    /// Tests whether `self` and `other` are topologically equal (`RelateNG`).
    fn equals_topo(&self, other: &Geometry) -> GeosResult<bool>;

    /// Tests whether normalized copies of `self` and `other` are exactly equal.
    fn equals_norm(&self, other: &Geometry) -> bool;

    /// Computes the DE-9IM [`IntersectionMatrix`] under the default Mod-2 rule.
    fn relate(&self, other: &Geometry) -> GeosResult<IntersectionMatrix>;

    /// Computes the 9-character DE-9IM matrix string under the default Mod-2 rule.
    fn relate_string(&self, other: &Geometry) -> GeosResult<String>;

    /// Tests whether the DE-9IM matrix for `(self, other)` matches `im_pattern`.
    fn relate_pattern(&self, other: &Geometry, im_pattern: &str) -> GeosResult<bool>;

    /// Computes the DE-9IM [`IntersectionMatrix`] under an explicit [`BoundaryNodeRule`].
    fn relate_with_rule(
        &self,
        other: &Geometry,
        rule: BoundaryNodeRule,
    ) -> GeosResult<IntersectionMatrix>;

    /// Builds a [`PreparedGeometry`] borrowing `self` for fast repeated spatial queries.
    fn prepare(&self) -> GeosResult<PreparedGeometry<'_>>;

    // -- Overlay, union, precision, snap, node, clip, grid, linear, polygonize

    /// Computes the set-theoretic intersection `self ∩ other`.
    fn intersection(&self, other: &Geometry) -> GeosResult<Geometry>;

    /// Computes the intersection `self ∩ other` at fixed precision `grid_size`.
    fn intersection_prec(&self, other: &Geometry, grid_size: f64) -> GeosResult<Geometry>;

    /// Computes the set-theoretic union `self ∪ other`.
    fn union(&self, other: &Geometry) -> GeosResult<Geometry>;

    /// Computes the union `self ∪ other` at fixed precision `grid_size`.
    fn union_prec(&self, other: &Geometry, grid_size: f64) -> GeosResult<Geometry>;

    /// Computes the unary union of all components of `self`.
    fn unary_union(&self) -> GeosResult<Geometry>;

    /// Computes the unary union of `self` at fixed precision `grid_size`.
    fn unary_union_prec(&self, grid_size: f64) -> GeosResult<Geometry>;

    /// Computes the set-theoretic difference `self \ other`.
    fn difference(&self, other: &Geometry) -> GeosResult<Geometry>;

    /// Computes the difference `self \ other` at fixed precision `grid_size`.
    fn difference_prec(&self, other: &Geometry, grid_size: f64) -> GeosResult<Geometry>;

    /// Computes the symmetric difference `(self \ other) ∪ (other \ self)`.
    fn sym_difference(&self, other: &Geometry) -> GeosResult<Geometry>;

    /// Computes the symmetric difference at fixed precision `grid_size`.
    fn sym_difference_prec(&self, other: &Geometry, grid_size: f64) -> GeosResult<Geometry>;

    /// Computes the cascaded union of a `MultiPolygon`.
    fn union_cascaded(&self) -> GeosResult<Geometry>;

    /// Computes the union of disjoint connected subsets of `self`.
    fn disjoint_subset_union(&self) -> GeosResult<Geometry>;

    /// Reduces coordinates of `self` to precision `grid_size` using `GEOS_PREC_*` `flags`.
    fn set_precision(&self, grid_size: f64, flags: u32) -> GeosResult<Geometry>;

    /// Snaps vertices and segments of `self` to `reference` within `tolerance`.
    fn snap(&self, reference: &Geometry, tolerance: f64) -> GeosResult<Geometry>;

    /// Fully nodes all linear and curved components of `self`.
    fn node(&self) -> GeosResult<Geometry>;

    /// Clips `self` by the axis-aligned rectangle `[xmin, xmax] x [ymin, ymax]`.
    fn clip_by_rect(&self, xmin: f64, ymin: f64, xmax: f64, ymax: f64) -> GeosResult<Geometry>;

    /// Subdivides polygonal `self` across an `nx` by `ny` grid over `[xmin, xmax] x [ymin, ymax]`.
    #[allow(clippy::too_many_arguments)]
    fn subdivide_by_grid(
        &self,
        xmin: f64,
        ymin: f64,
        xmax: f64,
        ymax: f64,
        nx: usize,
        ny: usize,
        include_exterior: bool,
    ) -> GeosResult<Geometry>;

    /// Computes the `ny` x `nx` cell intersection fraction matrix over `[xmin, xmax] x [ymin, ymax]`.
    fn grid_intersection_fractions(
        &self,
        xmin: f64,
        ymin: f64,
        xmax: f64,
        ymax: f64,
        nx: usize,
        ny: usize,
    ) -> GeosResult<Matrix<f32>>;

    /// Finds shared lineal paths between `self` and `other`.
    fn shared_paths(&self, other: &Geometry) -> GeosResult<Geometry>;

    /// Merges connected linear/curved components ignoring direction.
    fn line_merge(&self) -> GeosResult<Geometry>;

    /// Merges connected linear/curved components preserving direction.
    fn line_merge_directed(&self) -> GeosResult<Geometry>;

    /// Dissolves linear components into maximal non-duplicate `LineString`s.
    fn line_dissolve(&self) -> Geometry;

    /// Splits `self` with `blade`.
    fn split(&self, blade: &Geometry) -> GeosResult<Geometry>;

    /// Polygonizes the linework of `self` into a `GeometryCollection` of surfaces.
    fn polygonize(&self) -> GeosResult<Geometry>;

    /// Polygonizes the linework of `self` into a single valid polygonal geometry.
    fn polygonize_valid(&self) -> GeosResult<Geometry>;

    /// Performs full polygonization returning polygons, cuts, dangles, and invalid rings.
    fn polygonize_full(&self) -> GeosResult<PolygonizeFullResult>;

    /// Builds an areal geometry from nested linework using even-odd nesting semantics.
    fn build_area(&self) -> GeosResult<Geometry>;

    // -- Buffer & offset curve -----------------------------------------------

    /// Computes the buffer of `self` at `width` with `quadrant_segments`.
    fn buffer(&self, width: f64, quadrant_segments: i32) -> GeosResult<Geometry>;

    /// Computes the buffer of `self` at `width` using default parameters.
    fn buffer_default(&self, width: f64) -> GeosResult<Geometry>;

    /// Computes the buffer of `self` with explicit end-cap, join, and mitre-limit styling.
    fn buffer_with_style(
        &self,
        width: f64,
        quad_segs: i32,
        end_cap_style: EndCapStyle,
        join_style: JoinStyle,
        mitre_limit: f64,
    ) -> GeosResult<Geometry>;

    /// Computes the buffer of `self` with explicit [`BufferParameters`].
    fn buffer_with_params(&self, params: &BufferParameters, width: f64) -> GeosResult<Geometry>;

    /// Computes a legacy single-sided line buffer via `BufferBuilder::buffer_line_single_sided`.
    fn single_sided_buffer(
        &self,
        width: f64,
        quad_segs: i32,
        join_style: JoinStyle,
        mitre_limit: f64,
        left_side: bool,
    ) -> GeosResult<Geometry>;

    /// Computes an offset curve at signed distance `width` (`+` left, `-` right).
    fn offset_curve(
        &self,
        width: f64,
        quad_segs: i32,
        join_style: JoinStyle,
        mitre_limit: f64,
    ) -> GeosResult<Geometry>;

    // -- Distance, Hausdorff, Fréchet, linear referencing --------------------

    /// Computes the minimum Euclidean distance between `self` and `other`.
    fn distance(&self, other: &Geometry) -> GeosResult<f64>;

    /// Tests whether `self` and `other` lie within Euclidean distance `<= dist`.
    fn distance_within(&self, other: &Geometry, dist: f64) -> GeosResult<bool>;

    /// Computes the branch-and-bound indexed facet distance between `self` and `other`.
    fn distance_indexed(&self, other: &Geometry) -> GeosResult<f64>;

    /// Computes the nearest pair of points `[p_on_self, p_on_other]`, or `None` if empty.
    fn nearest_points(&self, other: &Geometry) -> GeosResult<Option<CoordinateSequence>>;

    /// Computes the discrete Hausdorff distance between `self` and `other`.
    fn hausdorff_distance(&self, other: &Geometry) -> GeosResult<f64>;

    /// Computes the densified discrete Hausdorff distance between `self` and `other`.
    fn hausdorff_distance_densify(&self, other: &Geometry, densify_frac: f64) -> GeosResult<f64>;

    /// Computes the discrete Hausdorff distance and witness points between `self` and `other`.
    fn hausdorff_distance_with_points(
        &self,
        other: &Geometry,
    ) -> GeosResult<HausdorffDistanceResult>;

    /// Computes the discrete Fréchet distance between `self` and `other`.
    fn frechet_distance(&self, other: &Geometry) -> GeosResult<f64>;

    /// Computes the densified discrete Fréchet distance between `self` and `other`.
    fn frechet_distance_densify(&self, other: &Geometry, densify_frac: f64) -> GeosResult<f64>;

    /// Projects a non-empty `Point` onto linear `self`, returning distance from start.
    fn project(&self, point: &Geometry) -> GeosResult<f64>;

    /// Projects a non-empty `Point` onto linear `self`, returning normalized fraction in `[0, 1]`.
    fn project_normalized(&self, point: &Geometry) -> GeosResult<f64>;

    /// Interpolates a `Point` along linear `self` at distance `d`.
    fn interpolate(&self, d: f64) -> GeosResult<Geometry>;

    /// Interpolates a `Point` along linear `self` at normalized `fraction`.
    fn interpolate_normalized(&self, fraction: f64) -> GeosResult<Geometry>;

    /// Extracts the sub-line of `self` between normalized fractions `[start_fraction, end_fraction]`.
    fn line_substring(&self, start_fraction: f64, end_fraction: f64) -> GeosResult<Geometry>;

    // -- Centroid, interior point, orientation, transforms, curves -----------

    /// Computes the centroid `Point` of `self`.
    fn centroid(&self) -> GeosResult<Geometry>;

    /// Computes a point guaranteed to lie on the surface / interior of `self`.
    fn point_on_surface(&self) -> GeosResult<Geometry>;

    /// Alias for [`Self::point_on_surface`] (`Geometry::getInteriorPoint`).
    fn interior_point(&self) -> GeosResult<Geometry>;

    /// Returns a copy of `self` with polygon rings oriented (`exterior_cw = false` => CCW shell / CW holes).
    fn oriented_polygons(&self, exterior_cw: bool) -> GeosResult<Geometry>;

    /// Extracts all unique vertex coordinates as a `MultiPoint`.
    fn extract_unique_points(&self) -> Geometry;

    /// Removes consecutive repeated points within `tolerance`.
    fn remove_repeated_points(&self, tolerance: f64) -> GeosResult<Geometry>;

    /// Densifies segments so no segment exceeds `tolerance` in length.
    fn densify(&self, tolerance: f64) -> GeosResult<Geometry>;

    /// Converts curved components of `self` to linearized segments using `params`.
    fn curve_to_line(&self, params: &CurveToLineParams) -> GeosResult<Geometry>;

    /// Fits circular arcs to linear segments of `self` using `params`.
    fn line_to_curve(&self, params: &LineToCurveParams) -> GeosResult<Geometry>;

    /// Transforms every `(x, y)` coordinate in-place using `callback`, returning a new [`Geometry`].
    fn transform_xy<F>(&self, callback: F) -> GeosResult<Geometry>
    where
        F: FnMut(&mut f64, &mut f64) -> GeosResult<()>;

    /// Transforms every `(x, y, z)` coordinate in-place using `callback`, returning a new [`Geometry`].
    fn transform_xyz<F>(&self, callback: F) -> GeosResult<Geometry>
    where
        F: FnMut(&mut f64, &mut f64, &mut f64) -> GeosResult<()>;

    /// Computes the Hilbert curve index of `self` within `extent` at recursion `level`.
    fn hilbert_code(&self, extent: &Geometry, level: u32) -> GeosResult<u32>;

    // -- Validity, simplicity, MakeValid, simplification, hulls, enclosing ---

    /// Tests whether `self` is topologically valid under OGC SFS rules.
    fn is_valid(&self) -> GeosResult<bool>;

    /// Returns `"Valid Geometry"` or `"<reason>[<x> <y>]"`.
    fn is_valid_reason(&self) -> GeosResult<String>;

    /// Returns structured validity diagnostics ([`ValidDetail`]).
    fn is_valid_detail(
        &self,
        allow_self_touching_ring_forming_hole: bool,
    ) -> GeosResult<ValidDetail>;

    /// Tests whether `self` is simple under OGC SFS rules.
    fn is_simple(&self) -> GeosResult<bool>;

    /// Returns structured simplicity diagnostics ([`SimpleDetail`]).
    fn is_simple_detail(&self, find_all_locations: bool) -> GeosResult<SimpleDetail>;

    /// Repairs invalid geometry using the default linework `MakeValid` algorithm.
    fn make_valid(&self) -> GeosResult<Geometry>;

    /// Repairs invalid geometry using explicit [`MakeValidParams`].
    fn make_valid_with_params(&self, params: MakeValidParams) -> GeosResult<Geometry>;

    /// Simplifies `self` using Douglas-Peucker with `tolerance`.
    fn simplify(&self, tolerance: f64) -> GeosResult<Geometry>;

    /// Simplifies `self` while preserving topology with `tolerance`.
    fn topology_preserve_simplify(&self, tolerance: f64) -> GeosResult<Geometry>;

    /// Computes an outer or inner topology-preserving simplified polygonal hull by vertex ratio.
    fn polygon_hull_simplify(
        &self,
        is_outer: bool,
        vertex_num_fraction: f64,
    ) -> GeosResult<Geometry>;

    /// Computes an outer or inner simplified polygonal hull using [`PolygonHullParameterMode`].
    fn polygon_hull_simplify_mode(
        &self,
        is_outer: bool,
        mode: PolygonHullParameterMode,
        parameter: f64,
    ) -> GeosResult<Geometry>;

    /// Computes the convex hull of `self`.
    fn convex_hull(&self) -> GeosResult<Geometry>;

    /// Computes the concave hull of `self` by edge length `ratio`.
    fn concave_hull(&self, ratio: f64, allow_holes: bool) -> GeosResult<Geometry>;

    /// Computes the concave hull of `self` by maximum edge `length`.
    fn concave_hull_by_length(&self, length: f64, allow_holes: bool) -> GeosResult<Geometry>;

    /// Computes the concave hull of a polygonal collection.
    fn concave_hull_of_polygons(
        &self,
        length_ratio: f64,
        is_tight: bool,
        is_holes_allowed: bool,
    ) -> GeosResult<Geometry>;

    /// Computes the minimum-area enclosing rotated rectangle of `self`.
    fn minimum_rotated_rectangle(&self) -> GeosResult<Geometry>;

    /// Computes the minimum bounding circle, center, and radius of `self`.
    fn minimum_bounding_circle(&self) -> GeosResult<MinimumBoundingCircleResult>;

    /// Computes the minimum width (minimum diameter) `LineString` of `self`.
    fn minimum_width(&self) -> GeosResult<Geometry>;

    /// Computes the radius `LineString` of the Maximum Inscribed Circle within `tolerance`.
    fn maximum_inscribed_circle(&self, tolerance: f64) -> GeosResult<Geometry>;

    /// Computes the radius `LineString` of the Largest Empty Circle within `tolerance`.
    fn largest_empty_circle(
        &self,
        boundary: Option<&Geometry>,
        tolerance: f64,
    ) -> GeosResult<Geometry>;

    /// Computes the Minimum Clearance distance of `self`.
    fn minimum_clearance(&self) -> GeosResult<f64>;

    /// Computes the 2-point Minimum Clearance `LineString` of `self`.
    fn minimum_clearance_line(&self) -> GeosResult<Geometry>;

    // -- Triangulation, coverage, clustering ---------------------------------

    /// Computes the Delaunay triangulation of all vertices in `self`.
    fn delaunay_triangulation(&self, tolerance: f64, only_edges: bool) -> GeosResult<Geometry>;

    /// Computes the Constrained Delaunay Triangulation (CDT) of polygonal `self`.
    fn constrained_delaunay_triangulation(&self) -> GeosResult<Geometry>;

    /// Computes the Voronoi diagram of all vertices in `self`.
    fn voronoi_diagram(
        &self,
        env: Option<&Geometry>,
        tolerance: f64,
        only_edges: bool,
        preserve_order: bool,
    ) -> GeosResult<Geometry>;

    /// Validates a polygonal coverage collection with `gap_width`.
    fn coverage_is_valid(&self, gap_width: f64) -> GeosResult<CoverageValidationResult>;

    /// Performs fast union of a valid polygonal coverage.
    fn coverage_union(&self) -> GeosResult<Geometry>;

    /// Simplifies a polygonal coverage using topology-preserving Visvalingam-Whyatt.
    fn coverage_simplify_vw(&self, tolerance: f64, preserve_boundary: bool)
        -> GeosResult<Geometry>;

    /// Extracts edges of a polygonal coverage according to [`CoverageEdgeType`].
    fn coverage_edges(&self, edge_type: CoverageEdgeType) -> GeosResult<Geometry>;

    /// Cleans a polygonal coverage using default [`CoverageCleanParams`].
    fn coverage_clean(&self) -> GeosResult<Geometry>;

    /// Cleans a polygonal coverage using explicit [`CoverageCleanParams`].
    fn coverage_clean_with_params(&self, params: &CoverageCleanParams) -> GeosResult<Geometry>;

    /// Clusters sub-geometries using DBSCAN (`eps`, `min_points`).
    fn cluster_dbscan(&self, eps: f64, min_points: usize) -> GeosResult<ClusterInfo>;

    /// Clusters sub-geometries whose geometries intersect.
    fn cluster_geometry_intersects(&self) -> GeosResult<ClusterInfo>;

    /// Clusters sub-geometries within Euclidean geometry distance `<= distance`.
    fn cluster_geometry_distance(&self, distance: f64) -> GeosResult<ClusterInfo>;

    /// Clusters sub-geometries whose bounding envelopes intersect.
    fn cluster_envelope_intersects(&self) -> GeosResult<ClusterInfo>;

    /// Clusters sub-geometries whose bounding envelopes lie within `<= distance`.
    fn cluster_envelope_distance(&self, distance: f64) -> GeosResult<ClusterInfo>;
}

impl GeometryExt for Geometry {
    #[inline]
    fn to_wkt(&self) -> String {
        geom_to_wkt(self)
    }

    #[inline]
    fn to_canonical_wkt(&self) -> String {
        write_canonical_wkt(self)
    }

    #[inline]
    fn to_wkb(&self) -> GeosResult<Vec<u8>> {
        geom_to_wkb(self)
    }

    #[inline]
    fn to_hex_wkb(&self) -> GeosResult<String> {
        geom_to_hex_wkb(self)
    }

    #[inline]
    fn to_geojson(&self) -> GeosResult<String> {
        geom_to_geojson(self)
    }

    #[inline]
    fn to_geojson_formatted(&self, indent: i32) -> GeosResult<String> {
        geom_to_geojson_formatted(self, indent)
    }

    #[inline]
    fn info(&self) -> GeometryInfo {
        geom_info(self, None)
    }

    #[inline]
    fn disjoint(&self, other: &Geometry) -> GeosResult<bool> {
        disjoint(self, other)
    }

    #[inline]
    fn touches(&self, other: &Geometry) -> GeosResult<bool> {
        touches(self, other)
    }

    #[inline]
    fn intersects(&self, other: &Geometry) -> GeosResult<bool> {
        intersects(self, other)
    }

    #[inline]
    fn crosses(&self, other: &Geometry) -> GeosResult<bool> {
        crosses(self, other)
    }

    #[inline]
    fn within(&self, other: &Geometry) -> GeosResult<bool> {
        within(self, other)
    }

    #[inline]
    fn contains(&self, other: &Geometry) -> GeosResult<bool> {
        contains(self, other)
    }

    #[inline]
    fn overlaps(&self, other: &Geometry) -> GeosResult<bool> {
        overlaps(self, other)
    }

    #[inline]
    fn covers(&self, other: &Geometry) -> GeosResult<bool> {
        covers(self, other)
    }

    #[inline]
    fn covered_by(&self, other: &Geometry) -> GeosResult<bool> {
        covered_by(self, other)
    }

    #[inline]
    fn equals_topo(&self, other: &Geometry) -> GeosResult<bool> {
        equals_topo(self, other)
    }

    #[inline]
    fn equals_norm(&self, other: &Geometry) -> bool {
        equals_norm(self, other)
    }

    #[inline]
    fn relate(&self, other: &Geometry) -> GeosResult<IntersectionMatrix> {
        relate(self, other)
    }

    #[inline]
    fn relate_string(&self, other: &Geometry) -> GeosResult<String> {
        relate_string(self, other)
    }

    #[inline]
    fn relate_pattern(&self, other: &Geometry, im_pattern: &str) -> GeosResult<bool> {
        relate_pattern(self, other, im_pattern)
    }

    #[inline]
    fn relate_with_rule(
        &self,
        other: &Geometry,
        rule: BoundaryNodeRule,
    ) -> GeosResult<IntersectionMatrix> {
        relate_boundary_node_rule(self, other, rule)
    }

    #[inline]
    fn prepare(&self) -> GeosResult<PreparedGeometry<'_>> {
        prepare(self)
    }

    #[inline]
    fn intersection(&self, other: &Geometry) -> GeosResult<Geometry> {
        intersection(self, other)
    }

    #[inline]
    fn intersection_prec(&self, other: &Geometry, grid_size: f64) -> GeosResult<Geometry> {
        intersection_prec(self, other, grid_size)
    }

    #[inline]
    fn union(&self, other: &Geometry) -> GeosResult<Geometry> {
        union(self, other)
    }

    #[inline]
    fn union_prec(&self, other: &Geometry, grid_size: f64) -> GeosResult<Geometry> {
        union_prec(self, other, grid_size)
    }

    #[inline]
    fn unary_union(&self) -> GeosResult<Geometry> {
        unary_union(self)
    }

    #[inline]
    fn unary_union_prec(&self, grid_size: f64) -> GeosResult<Geometry> {
        unary_union_prec(self, grid_size)
    }

    #[inline]
    fn difference(&self, other: &Geometry) -> GeosResult<Geometry> {
        difference(self, other)
    }

    #[inline]
    fn difference_prec(&self, other: &Geometry, grid_size: f64) -> GeosResult<Geometry> {
        difference_prec(self, other, grid_size)
    }

    #[inline]
    fn sym_difference(&self, other: &Geometry) -> GeosResult<Geometry> {
        sym_difference(self, other)
    }

    #[inline]
    fn sym_difference_prec(&self, other: &Geometry, grid_size: f64) -> GeosResult<Geometry> {
        sym_difference_prec(self, other, grid_size)
    }

    #[inline]
    fn union_cascaded(&self) -> GeosResult<Geometry> {
        union_cascaded(self)
    }

    #[inline]
    fn disjoint_subset_union(&self) -> GeosResult<Geometry> {
        disjoint_subset_union(self)
    }

    #[inline]
    fn set_precision(&self, grid_size: f64, flags: u32) -> GeosResult<Geometry> {
        set_precision(self, grid_size, flags)
    }

    #[inline]
    fn snap(&self, reference: &Geometry, tolerance: f64) -> GeosResult<Geometry> {
        snap(self, reference, tolerance)
    }

    #[inline]
    fn node(&self) -> GeosResult<Geometry> {
        node(self)
    }

    #[inline]
    fn clip_by_rect(&self, xmin: f64, ymin: f64, xmax: f64, ymax: f64) -> GeosResult<Geometry> {
        clip_by_rect(self, xmin, ymin, xmax, ymax)
    }

    #[inline]
    fn subdivide_by_grid(
        &self,
        xmin: f64,
        ymin: f64,
        xmax: f64,
        ymax: f64,
        nx: usize,
        ny: usize,
        include_exterior: bool,
    ) -> GeosResult<Geometry> {
        subdivide_by_grid(self, xmin, ymin, xmax, ymax, nx, ny, include_exterior)
    }

    #[inline]
    fn grid_intersection_fractions(
        &self,
        xmin: f64,
        ymin: f64,
        xmax: f64,
        ymax: f64,
        nx: usize,
        ny: usize,
    ) -> GeosResult<Matrix<f32>> {
        grid_intersection_fractions(self, xmin, ymin, xmax, ymax, nx, ny)
    }

    #[inline]
    fn shared_paths(&self, other: &Geometry) -> GeosResult<Geometry> {
        shared_paths(self, other)
    }

    #[inline]
    fn line_merge(&self) -> GeosResult<Geometry> {
        line_merge(self)
    }

    #[inline]
    fn line_merge_directed(&self) -> GeosResult<Geometry> {
        line_merge_directed(self)
    }

    #[inline]
    fn line_dissolve(&self) -> Geometry {
        line_dissolve(self)
    }

    #[inline]
    fn split(&self, blade: &Geometry) -> GeosResult<Geometry> {
        split(self, blade)
    }

    #[inline]
    fn polygonize(&self) -> GeosResult<Geometry> {
        polygonize_geometry(self)
    }

    #[inline]
    fn polygonize_valid(&self) -> GeosResult<Geometry> {
        polygonize_valid_geometry(self)
    }

    #[inline]
    fn polygonize_full(&self) -> GeosResult<PolygonizeFullResult> {
        polygonize_full(self)
    }

    #[inline]
    fn build_area(&self) -> GeosResult<Geometry> {
        build_area(self)
    }

    #[inline]
    fn buffer(&self, width: f64, quadrant_segments: i32) -> GeosResult<Geometry> {
        buffer(self, width, quadrant_segments)
    }

    #[inline]
    fn buffer_default(&self, width: f64) -> GeosResult<Geometry> {
        buffer_default(self, width)
    }

    #[inline]
    fn buffer_with_style(
        &self,
        width: f64,
        quad_segs: i32,
        end_cap_style: EndCapStyle,
        join_style: JoinStyle,
        mitre_limit: f64,
    ) -> GeosResult<Geometry> {
        buffer_with_style(
            self,
            width,
            quad_segs,
            end_cap_style,
            join_style,
            mitre_limit,
        )
    }

    #[inline]
    fn buffer_with_params(&self, params: &BufferParameters, width: f64) -> GeosResult<Geometry> {
        buffer_with_params(self, params, width)
    }

    #[inline]
    fn single_sided_buffer(
        &self,
        width: f64,
        quad_segs: i32,
        join_style: JoinStyle,
        mitre_limit: f64,
        left_side: bool,
    ) -> GeosResult<Geometry> {
        single_sided_buffer(self, width, quad_segs, join_style, mitre_limit, left_side)
    }

    #[inline]
    fn offset_curve(
        &self,
        width: f64,
        quad_segs: i32,
        join_style: JoinStyle,
        mitre_limit: f64,
    ) -> GeosResult<Geometry> {
        offset_curve(self, width, quad_segs, join_style, mitre_limit)
    }

    #[inline]
    fn distance(&self, other: &Geometry) -> GeosResult<f64> {
        distance(self, other)
    }

    #[inline]
    fn distance_within(&self, other: &Geometry, dist: f64) -> GeosResult<bool> {
        distance_within(self, other, dist)
    }

    #[inline]
    fn distance_indexed(&self, other: &Geometry) -> GeosResult<f64> {
        distance_indexed(self, other)
    }

    #[inline]
    fn nearest_points(&self, other: &Geometry) -> GeosResult<Option<CoordinateSequence>> {
        nearest_points(self, other)
    }

    #[inline]
    fn hausdorff_distance(&self, other: &Geometry) -> GeosResult<f64> {
        hausdorff_distance(self, other)
    }

    #[inline]
    fn hausdorff_distance_densify(&self, other: &Geometry, densify_frac: f64) -> GeosResult<f64> {
        hausdorff_distance_densify(self, other, densify_frac)
    }

    #[inline]
    fn hausdorff_distance_with_points(
        &self,
        other: &Geometry,
    ) -> GeosResult<HausdorffDistanceResult> {
        hausdorff_distance_with_points(self, other)
    }

    #[inline]
    fn frechet_distance(&self, other: &Geometry) -> GeosResult<f64> {
        frechet_distance(self, other)
    }

    #[inline]
    fn frechet_distance_densify(&self, other: &Geometry, densify_frac: f64) -> GeosResult<f64> {
        frechet_distance_densify(self, other, densify_frac)
    }

    #[inline]
    fn project(&self, point: &Geometry) -> GeosResult<f64> {
        project(self, point)
    }

    #[inline]
    fn project_normalized(&self, point: &Geometry) -> GeosResult<f64> {
        project_normalized(self, point)
    }

    #[inline]
    fn interpolate(&self, d: f64) -> GeosResult<Geometry> {
        interpolate(self, d)
    }

    #[inline]
    fn interpolate_normalized(&self, fraction: f64) -> GeosResult<Geometry> {
        interpolate_normalized(self, fraction)
    }

    #[inline]
    fn line_substring(&self, start_fraction: f64, end_fraction: f64) -> GeosResult<Geometry> {
        line_substring(self, start_fraction, end_fraction)
    }

    #[inline]
    fn centroid(&self) -> GeosResult<Geometry> {
        get_centroid(self)
    }

    #[inline]
    fn point_on_surface(&self) -> GeosResult<Geometry> {
        point_on_surface(self)
    }

    #[inline]
    fn interior_point(&self) -> GeosResult<Geometry> {
        interior_point(self)
    }

    #[inline]
    fn oriented_polygons(&self, exterior_cw: bool) -> GeosResult<Geometry> {
        oriented_polygons(self, exterior_cw)
    }

    #[inline]
    fn extract_unique_points(&self) -> Geometry {
        extract_unique_points(self)
    }

    #[inline]
    fn remove_repeated_points(&self, tolerance: f64) -> GeosResult<Geometry> {
        remove_repeated_points(self, tolerance)
    }

    #[inline]
    fn densify(&self, tolerance: f64) -> GeosResult<Geometry> {
        densify(self, tolerance)
    }

    #[inline]
    fn curve_to_line(&self, params: &CurveToLineParams) -> GeosResult<Geometry> {
        curve_to_line(self, params)
    }

    #[inline]
    fn line_to_curve(&self, params: &LineToCurveParams) -> GeosResult<Geometry> {
        line_to_curve(self, params)
    }

    #[inline]
    fn transform_xy<F>(&self, callback: F) -> GeosResult<Geometry>
    where
        F: FnMut(&mut f64, &mut f64) -> GeosResult<()>,
    {
        transform_xy(self, callback)
    }

    #[inline]
    fn transform_xyz<F>(&self, callback: F) -> GeosResult<Geometry>
    where
        F: FnMut(&mut f64, &mut f64, &mut f64) -> GeosResult<()>,
    {
        transform_xyz(self, callback)
    }

    #[inline]
    fn hilbert_code(&self, extent: &Geometry, level: u32) -> GeosResult<u32> {
        hilbert_code(self, extent, level)
    }

    #[inline]
    fn is_valid(&self) -> GeosResult<bool> {
        is_valid(self)
    }

    #[inline]
    fn is_valid_reason(&self) -> GeosResult<String> {
        is_valid_reason(self)
    }

    #[inline]
    fn is_valid_detail(
        &self,
        allow_self_touching_ring_forming_hole: bool,
    ) -> GeosResult<ValidDetail> {
        is_valid_detail(self, allow_self_touching_ring_forming_hole)
    }

    #[inline]
    fn is_simple(&self) -> GeosResult<bool> {
        is_simple(self)
    }

    #[inline]
    fn is_simple_detail(&self, find_all_locations: bool) -> GeosResult<SimpleDetail> {
        is_simple_detail(self, find_all_locations)
    }

    #[inline]
    fn make_valid(&self) -> GeosResult<Geometry> {
        make_valid(self)
    }

    #[inline]
    fn make_valid_with_params(&self, params: MakeValidParams) -> GeosResult<Geometry> {
        make_valid_with_params(self, params)
    }

    #[inline]
    fn simplify(&self, tolerance: f64) -> GeosResult<Geometry> {
        simplify(self, tolerance)
    }

    #[inline]
    fn topology_preserve_simplify(&self, tolerance: f64) -> GeosResult<Geometry> {
        topology_preserve_simplify(self, tolerance)
    }

    #[inline]
    fn polygon_hull_simplify(
        &self,
        is_outer: bool,
        vertex_num_fraction: f64,
    ) -> GeosResult<Geometry> {
        polygon_hull_simplify(self, is_outer, vertex_num_fraction)
    }

    #[inline]
    fn polygon_hull_simplify_mode(
        &self,
        is_outer: bool,
        mode: PolygonHullParameterMode,
        parameter: f64,
    ) -> GeosResult<Geometry> {
        polygon_hull_simplify_mode(self, is_outer, mode, parameter)
    }

    #[inline]
    fn convex_hull(&self) -> GeosResult<Geometry> {
        convex_hull(self)
    }

    #[inline]
    fn concave_hull(&self, ratio: f64, allow_holes: bool) -> GeosResult<Geometry> {
        concave_hull(self, ratio, allow_holes)
    }

    #[inline]
    fn concave_hull_by_length(&self, length: f64, allow_holes: bool) -> GeosResult<Geometry> {
        concave_hull_by_length(self, length, allow_holes)
    }

    #[inline]
    fn concave_hull_of_polygons(
        &self,
        length_ratio: f64,
        is_tight: bool,
        is_holes_allowed: bool,
    ) -> GeosResult<Geometry> {
        concave_hull_of_polygons(self, length_ratio, is_tight, is_holes_allowed)
    }

    #[inline]
    fn minimum_rotated_rectangle(&self) -> GeosResult<Geometry> {
        minimum_rotated_rectangle(self)
    }

    #[inline]
    fn minimum_bounding_circle(&self) -> GeosResult<MinimumBoundingCircleResult> {
        minimum_bounding_circle(self)
    }

    #[inline]
    fn minimum_width(&self) -> GeosResult<Geometry> {
        minimum_width(self)
    }

    #[inline]
    fn maximum_inscribed_circle(&self, tolerance: f64) -> GeosResult<Geometry> {
        maximum_inscribed_circle(self, tolerance)
    }

    #[inline]
    fn largest_empty_circle(
        &self,
        boundary: Option<&Geometry>,
        tolerance: f64,
    ) -> GeosResult<Geometry> {
        largest_empty_circle(self, boundary, tolerance)
    }

    #[inline]
    fn minimum_clearance(&self) -> GeosResult<f64> {
        minimum_clearance(self)
    }

    #[inline]
    fn minimum_clearance_line(&self) -> GeosResult<Geometry> {
        minimum_clearance_line(self)
    }

    #[inline]
    fn delaunay_triangulation(&self, tolerance: f64, only_edges: bool) -> GeosResult<Geometry> {
        delaunay_triangulation(self, tolerance, only_edges)
    }

    #[inline]
    fn constrained_delaunay_triangulation(&self) -> GeosResult<Geometry> {
        constrained_delaunay_triangulation(self)
    }

    #[inline]
    fn voronoi_diagram(
        &self,
        env: Option<&Geometry>,
        tolerance: f64,
        only_edges: bool,
        preserve_order: bool,
    ) -> GeosResult<Geometry> {
        voronoi_diagram(self, env, tolerance, only_edges, preserve_order)
    }

    #[inline]
    fn coverage_is_valid(&self, gap_width: f64) -> GeosResult<CoverageValidationResult> {
        coverage_is_valid(self, gap_width)
    }

    #[inline]
    fn coverage_union(&self) -> GeosResult<Geometry> {
        coverage_union(self)
    }

    #[inline]
    fn coverage_simplify_vw(
        &self,
        tolerance: f64,
        preserve_boundary: bool,
    ) -> GeosResult<Geometry> {
        coverage_simplify_vw(self, tolerance, preserve_boundary)
    }

    #[inline]
    fn coverage_edges(&self, edge_type: CoverageEdgeType) -> GeosResult<Geometry> {
        coverage_edges(self, edge_type)
    }

    #[inline]
    fn coverage_clean(&self) -> GeosResult<Geometry> {
        coverage_clean(self)
    }

    #[inline]
    fn coverage_clean_with_params(&self, params: &CoverageCleanParams) -> GeosResult<Geometry> {
        coverage_clean_with_params(self, params)
    }

    #[inline]
    fn cluster_dbscan(&self, eps: f64, min_points: usize) -> GeosResult<ClusterInfo> {
        cluster_dbscan(self, eps, min_points)
    }

    #[inline]
    fn cluster_geometry_intersects(&self) -> GeosResult<ClusterInfo> {
        cluster_geometry_intersects(self)
    }

    #[inline]
    fn cluster_geometry_distance(&self, distance: f64) -> GeosResult<ClusterInfo> {
        cluster_geometry_distance(self, distance)
    }

    #[inline]
    fn cluster_envelope_intersects(&self) -> GeosResult<ClusterInfo> {
        cluster_envelope_intersects(self)
    }

    #[inline]
    fn cluster_envelope_distance(&self, distance: f64) -> GeosResult<ClusterInfo> {
        cluster_envelope_distance(self, distance)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn wkt(s: &str) -> Geometry {
        geom_from_wkt(s).unwrap()
    }

    fn wkt_srid(s: &str, srid: i32) -> Geometry {
        let mut g = wkt(s);
        set_srid(&mut g, srid);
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

        // Centroid & interior point on polygon with centered hole
        let donut = wkt_srid(
            "POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0), (2 2, 2 8, 8 8, 8 2, 2 2))",
            4326,
        );
        let c = donut.centroid().unwrap();
        assert_eq!(c.srid(), 4326);
        assert_eq!(c.coordinate(), Some(CoordinateXY::new(5.0, 5.0)));

        let ip = donut.point_on_surface().unwrap();
        assert_eq!(ip.srid(), 4326);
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
    fn geometry_ext_io_predicates_prepared_and_overlay_workflow() {
        assert_eq!(crate_version(), env!("CARGO_PKG_VERSION"));
        assert_eq!(geos_version(), "3.15.1-CAPI-1.21.2");
        assert_eq!(geos_jts_port(), "1.20.0");

        let a = create_rectangle(0.0, 0.0, 10.0, 10.0);
        let b = create_rectangle(5.0, 5.0, 15.0, 15.0);

        // IO roundtrips via GeometryExt
        let hex = a.to_hex_wkb().unwrap();
        let from_hex = geom_from_hex_wkb(&hex).unwrap();
        assert!(a.equals_identical(&from_hex));

        let wkb = a.to_wkb().unwrap();
        assert!(a.equals_identical(&geom_from_wkb(&wkb).unwrap()));

        let gj = a.to_geojson().unwrap();
        assert!(a.equals_topo(&geom_from_geojson(&gj).unwrap()).unwrap());
        let gj_pretty = a.to_geojson_formatted(2).unwrap();
        assert!(gj_pretty.contains('\n'));
        assert!(a.to_canonical_wkt().starts_with("POLYGON"));
        assert!(a.to_wkt().starts_with("POLYGON"));

        let info = a.info();
        assert_eq!(info.type_id, GeometryTypeId::Polygon);
        assert_eq!(info.dim, 2);
        assert_eq!(info.extent, Some([0.0, 0.0, 10.0, 10.0]));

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

        // PreparedGeometry via GeometryExt
        let pg = a.prepare().unwrap();
        assert!(pg.intersects(&b).unwrap());
        assert!(pg.contains_xy(5.0, 5.0).unwrap());
        assert!(!pg.contains_xy(15.0, 15.0).unwrap());
        let suite = prepared_suite(&a, &b, 1.0, Some("212101212"), Some((5.0, 5.0))).unwrap();
        assert!(suite.overlaps);
        assert!(suite.relate_pattern);
        assert_eq!(suite.contains_xy, Some(true));

        // Overlay, precision, snap, node, clip, grid, split, line ops, polygonize, build_area
        let inter = a.intersection(&b).unwrap();
        let uni = a.union(&b).unwrap();
        let diff = a.difference(&b).unwrap();
        let sym = a.sym_difference(&b).unwrap();
        assert!((inter.area() - 25.0).abs() < 1e-10);
        assert!((uni.area() - 175.0).abs() < 1e-10);
        assert!((diff.area() - 75.0).abs() < 1e-10);
        assert!((sym.area() - 150.0).abs() < 1e-10);

        let stats = overlay_area_stats(&a, &b).unwrap();
        assert!(stats.max_diff < 1e-10);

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
            .set_precision(0.1, GEOS_PREC_VALID_OUTPUT)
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
    fn geometry_ext_buffer_distance_valid_simplify_hulls_triangulate_coverage_cluster() {
        let line = wkt("LINESTRING (0 0, 10 0, 10 10)");

        // Buffer & OffsetCurve
        let buf = line.buffer(1.0, 8).unwrap();
        assert!(buf.is_valid().unwrap());
        assert!(buf.area() > 35.0);
        assert!(line.buffer_default(1.0).unwrap().is_valid().unwrap());

        let flat_buf = line
            .buffer_with_style(1.0, 8, EndCapStyle::CapFlat, JoinStyle::JoinBevel, 5.0)
            .unwrap();
        assert!(flat_buf.is_valid().unwrap());

        let mut bp = buffer_params_create();
        buffer_params_set_end_cap_style(&mut bp, GEOSBUF_CAP_SQUARE).unwrap();
        assert!(line
            .buffer_with_params(&bp, 1.0)
            .unwrap()
            .is_valid()
            .unwrap());

        let ss = line
            .single_sided_buffer(1.0, 8, JoinStyle::JoinMitre, 5.0, true)
            .unwrap();
        assert!((ss.length() - 18.0).abs() < 1e-5);
        let oc = line
            .offset_curve(1.0, 8, JoinStyle::JoinMitre, 5.0)
            .unwrap();
        assert!((oc.length() - 18.0).abs() < 1e-5);

        // Distance, Hausdorff, Fréchet, linear referencing
        let pt = wkt("POINT (5 4)");
        assert!((line.distance(&pt).unwrap() - 4.0).abs() < 1e-12);
        assert!(line.distance_within(&pt, 4.0).unwrap());
        assert!(!line.distance_within(&pt, 3.9).unwrap());
        assert!((line.distance_indexed(&pt).unwrap() - 4.0).abs() < 1e-12);
        let np = line.nearest_points(&pt).unwrap().unwrap();
        assert_eq!(np.get_xy(0), CoordinateXY::new(5.0, 0.0));
        assert_eq!(np.get_xy(1), CoordinateXY::new(5.0, 4.0));

        let line2 = wkt("LINESTRING (0 1, 10 1, 10 11)");
        assert!(line.hausdorff_distance(&line2).unwrap() > 0.0);
        assert!(line.hausdorff_distance_densify(&line2, 0.5).unwrap() > 0.0);
        let hd_pts = line.hausdorff_distance_with_points(&line2).unwrap();
        assert!(hd_pts.distance > 0.0);
        assert!(line.frechet_distance(&line2).unwrap() > 0.0);
        assert!(line.frechet_distance_densify(&line2, 0.5).unwrap() > 0.0);

        assert!((line.project(&pt).unwrap() - 5.0).abs() < 1e-12);
        assert!((line.project_normalized(&pt).unwrap() - 0.25).abs() < 1e-12);
        assert_eq!(
            line.interpolate(15.0).unwrap().coordinate(),
            Some(CoordinateXY::new(10.0, 5.0))
        );
        assert_eq!(
            line.interpolate_normalized(0.5).unwrap().coordinate(),
            Some(CoordinateXY::new(10.0, 0.0))
        );
        assert!((line.line_substring(0.25, 0.75).unwrap().length() - 10.0).abs() < 1e-12);

        // Orientation, unique/repeated points, densify, transforms, curves, Hilbert/Morton
        let sq = create_rectangle(0.0, 0.0, 10.0, 10.0);
        let oriented = sq.oriented_polygons(false).unwrap();
        assert!(oriented.equals_norm(&sq));
        assert_eq!(sq.extract_unique_points().num_points(), 4);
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
            .curve_to_line(&CurveToLineParams::from_step_size_degrees(15.0).unwrap())
            .unwrap();
        assert_eq!(lin.geometry_type_id(), GeometryTypeId::LineString);
        let recurved = lin.line_to_curve(&LineToCurveParams::default()).unwrap();
        assert_eq!(recurved.geometry_type_id(), GeometryTypeId::CircularString);
        let _hcode = wkt("POINT (5 5)").hilbert_code(&sq, 8).unwrap();

        // Validity, simplicity, MakeValid, simplification, hulls, enclosing shapes, clearance
        let bowtie = wkt("POLYGON ((0 0, 10 10, 10 0, 0 10, 0 0))");
        assert!(!bowtie.is_valid().unwrap());
        assert_eq!(bowtie.is_valid_reason().unwrap(), "Self-intersection[5 5]");
        assert!(!bowtie.is_valid_detail(false).unwrap().valid);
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
        assert!(!crossing_line.is_simple_detail(true).unwrap().simple);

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
            .concave_hull_of_polygons(0.5, false, false)
            .unwrap()
            .is_valid()
            .unwrap());
        assert!((sq.minimum_rotated_rectangle().unwrap().area() - 100.0).abs() < 1e-8);
        let mbc = sq.minimum_bounding_circle().unwrap();
        assert!((mbc.radius - 50.0_f64.sqrt()).abs() < 1e-6);
        assert!((sq.minimum_width().unwrap().length() - 10.0).abs() < 1e-8);
        assert!((sq.maximum_inscribed_circle(0.01).unwrap().length() - 5.0).abs() < 0.05);
        assert!(pts.largest_empty_circle(Some(&sq), 0.05).unwrap().length() > 2.0);
        assert!((sq.minimum_clearance().unwrap() - 10.0).abs() < 1e-8);
        assert!((sq.minimum_clearance_line().unwrap().length() - 10.0).abs() < 1e-8);

        // Triangulation, coverage, clustering, STRtree
        let del = pts.delaunay_triangulation(0.0, false).unwrap();
        assert_eq!(del.num_geometries(), 4);
        assert_eq!(
            sq.constrained_delaunay_triangulation()
                .unwrap()
                .num_geometries(),
            2
        );
        let vor = pts.voronoi_diagram(Some(&sq), 0.0, false, false).unwrap();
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
            cov.coverage_clean_with_params(&CoverageCleanParams::default())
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
        assert!(geom_from_wkt("NOT_WKT (1 2)").is_err());
        assert!(geom_from_hex_wkb("ZZZZ").is_err());
        assert!(geom_from_geojson("{not json").is_err());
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
            let cent_wkt = poly_a.centroid().unwrap().to_canonical_wkt();
            let vor_wkt = pts
                .voronoi_diagram(Some(&poly_a), 0.0, false, false)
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
}
