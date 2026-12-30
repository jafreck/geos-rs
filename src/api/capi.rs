//! 1:1 GEOS C-API (1.21.2) free-function and integer-constant compatibility layer.
//!
//! Most Rust callers should prefer the ergonomic inherent methods on [`Geometry`](crate::Geometry),
//! [`PreparedGeometry`](crate::PreparedGeometry), [`OwnedPreparedGeometry`](crate::OwnedPreparedGeometry),
//! [`GeosContext`](crate::GeosContext), and [`StrTree`](crate::StrTree).
//!
//! This module exists for callers porting C/C++ GEOS code mechanically or interfacing with
//! integer flag constants (`GEOSBUF_CAP_*`, `GEOS_PREC_*`, `GEOSRELATE_BNR_*`, etc.) and
//! free-function `*_with_context` / `*_codes` / `*_i32` shims.

use crate::algorithm::{BoundaryOp, Centroid, InteriorPoint};
use crate::api::context::GeosContext;
use crate::core::{BoundaryNodeRule, GeosResult};
use crate::geom::Geometry;

pub use crate::api::buffer::{
    buffer, buffer_default, buffer_line_single_sided, buffer_mitred_join, buffer_params_create,
    buffer_params_set_end_cap_style, buffer_params_set_join_style, buffer_params_set_mitre_limit,
    buffer_params_set_quadrant_segments, buffer_params_set_single_sided, buffer_with_context,
    buffer_with_params, buffer_with_params_with_context, buffer_with_style,
    buffer_with_style_codes, buffer_with_style_with_context, end_cap_style_from_i32,
    join_style_from_i32, offset_curve, offset_curve_codes, offset_curve_joined,
    offset_curve_with_context, offset_curve_with_params, single_sided_buffer,
    single_sided_buffer_codes, GEOSBUF_CAP_FLAT, GEOSBUF_CAP_ROUND, GEOSBUF_CAP_SQUARE,
    GEOSBUF_JOIN_BEVEL, GEOSBUF_JOIN_MITRE, GEOSBUF_JOIN_ROUND,
};
pub use crate::api::context::{
    crate_version, geos_jts_port, geos_library_version, geos_version, version_info, CRATE_VERSION,
    GEOS_CAPI_FIRST_INTERFACE, GEOS_CAPI_LAST_INTERFACE, GEOS_CAPI_VERSION,
    GEOS_CAPI_VERSION_MAJOR, GEOS_CAPI_VERSION_MINOR, GEOS_CAPI_VERSION_PATCH, GEOS_JTS_PORT,
    GEOS_VERSION, GEOS_VERSION_MAJOR, GEOS_VERSION_MINOR, GEOS_VERSION_PATCH,
};
pub use crate::api::distance::{
    distance, distance_indexed, distance_indexed_with_context, distance_with_context,
    distance_within, distance_within_with_context, frechet_distance, frechet_distance_densify,
    frechet_distance_densify_with_context, frechet_distance_with_context, hausdorff_distance,
    hausdorff_distance_densify, hausdorff_distance_densify_with_context,
    hausdorff_distance_densify_with_points, hausdorff_distance_densify_with_points_with_context,
    hausdorff_distance_with_context, hausdorff_distance_with_points,
    hausdorff_distance_with_points_with_context, interpolate, interpolate_normalized,
    interpolate_normalized_with_context, interpolate_with_context, line_substring,
    line_substring_with_context, nearest_points, nearest_points_with_context, project,
    project_normalized, project_normalized_with_context, project_with_context,
};
pub use crate::api::geom_ops::{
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
    geom_get_xmin, geom_get_y, geom_get_ymax, geom_get_ymin, geom_get_z, geom_type, geom_type_id,
    get_curve_n, get_exterior_ring, get_geometry_n, get_interior_ring_n, get_num_coordinates,
    get_num_curves, get_num_geometries, get_num_interior_rings, get_srid, has_m, has_z,
    hilbert_code, hilbert_decode, hilbert_encode, is_closed, is_empty, is_ring, length,
    line_to_curve, line_to_curve_default, minimum_spanning_tree, morton_decode, morton_encode,
    normalize, normalized, orient_polygons, orientation_index, oriented_polygons,
    release_collection, remove_repeated_points, reverse, segment_intersection,
    segment_intersection_coords, set_srid, transform_xy, transform_xyz,
};
pub use crate::api::io::{
    byte_order_from_i32, geom_from_geojson, geom_from_geojson_with_factory, geom_from_hex_wkb,
    geom_from_hex_wkb_with_factory, geom_from_wkb, geom_from_wkb_with_factory, geom_from_wkt,
    geom_from_wkt_with_factory, geom_to_geojson, geom_to_geojson_formatted, geom_to_hex_wkb,
    geom_to_wkb, geom_to_wkt, wkb_flavor_from_i32, write_canonical_wkt,
};
pub use crate::api::overlay::{
    build_area, clip_by_rect, clip_by_rect_with_context, difference, difference_prec,
    difference_sr, disjoint_subset_union, disjoint_subset_union_with_context,
    grid_intersection_fractions, grid_intersection_fractions_vec,
    grid_intersection_fractions_with_context, intersection, intersection_prec, intersection_sr,
    line_dissolve, line_merge, line_merge_directed, node, polygonize, polygonize_full,
    polygonize_geometry, polygonize_valid, polygonize_valid_geometry, polygonizer_get_cut_edges,
    polygonizer_get_cut_edges_geometry, set_precision, shared_paths, shared_paths_with_context,
    snap, split, subdivide_by_grid, subdivide_by_grid_with_context, sym_difference,
    sym_difference_prec, sym_difference_sr, unary_union, unary_union_ng, unary_union_prec,
    unary_union_sr, union, union_cascaded, union_prec, union_sr, GEOS_PREC_KEEP_COLLAPSED,
    GEOS_PREC_NO_TOPO, GEOS_PREC_VALID_OUTPUT,
};
pub use crate::api::predicates::{
    boundary_node_rule_from_i32, contains, contains_with_context, covered_by,
    covered_by_with_context, covers, covers_with_context, crosses, crosses_with_context, disjoint,
    disjoint_with_context, equals, equals_exact, equals_identical, equals_norm, equals_topo,
    equals_with_context, intersects, intersects_with_context, overlaps, overlaps_with_context,
    prepare, prepared_contains, prepared_contains_properly,
    prepared_contains_properly_with_context, prepared_contains_with_context, prepared_contains_xy,
    prepared_covered_by, prepared_covered_by_with_context, prepared_covers,
    prepared_covers_with_context, prepared_crosses, prepared_crosses_with_context,
    prepared_disjoint, prepared_disjoint_with_context, prepared_distance, prepared_distance_within,
    prepared_intersects, prepared_intersects_with_context, prepared_intersects_xy,
    prepared_nearest_points, prepared_overlaps, prepared_overlaps_with_context, prepared_relate,
    prepared_relate_pattern, prepared_relate_pattern_with_context, prepared_relate_string,
    prepared_relate_with_context, prepared_touches, prepared_touches_with_context, prepared_within,
    prepared_within_with_context, relate, relate_boundary_node_rule,
    relate_boundary_node_rule_code, relate_boundary_node_rule_string,
    relate_boundary_node_rule_with_context, relate_pattern, relate_pattern_match,
    relate_pattern_with_context, relate_pattern_with_rule, relate_string, relate_with_context,
    touches, touches_with_context, within, within_with_context, GEOSRELATE_BNR_ENDPOINT,
    GEOSRELATE_BNR_MOD2, GEOSRELATE_BNR_MONOVALENT_ENDPOINT, GEOSRELATE_BNR_MULTIVALENT_ENDPOINT,
    GEOSRELATE_BNR_OGC,
};
pub use crate::api::triangulate_coverage_cluster::{
    cluster_dbscan, cluster_dbscan_slice, cluster_dbscan_with_context, cluster_envelope_distance,
    cluster_envelope_distance_slice, cluster_envelope_intersects,
    cluster_envelope_intersects_slice, cluster_geometry_distance, cluster_geometry_distance_slice,
    cluster_geometry_distance_with_context, cluster_geometry_intersects,
    cluster_geometry_intersects_slice, cluster_geometry_intersects_with_context,
    constrained_delaunay_triangulation, constrained_delaunay_triangulation_with_context,
    coverage_clean, coverage_clean_with_context, coverage_clean_with_params, coverage_edges,
    coverage_edges_i32, coverage_is_valid, coverage_is_valid_with_context, coverage_simplify_vw,
    coverage_simplify_vw_i32, coverage_simplify_vw_with_context, coverage_union,
    coverage_union_with_context, delaunay_triangulation, voronoi_diagram, voronoi_diagram_flags,
    voronoi_diagram_with_options, CLUSTER_NONE, GEOS_VORONOI_ONLY_EDGES,
    GEOS_VORONOI_PRESERVE_ORDER,
};
pub use crate::api::valid_simplify::{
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
    topology_preserve_simplify, SimpleDetail, ValidDetail,
    GEOSVALID_ALLOW_SELFTOUCHING_RING_FORMING_HOLE, GEOS_MAKE_VALID_LINEWORK,
    GEOS_MAKE_VALID_STRUCTURE,
};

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
