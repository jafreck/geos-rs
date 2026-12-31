//! Ergonomic inherent constructors and operation methods on [`Geometry`].
//!
//! All GEOS 3.15.1 operations—serialization, spatial predicates, prepared geometries,
//! overlay/union, buffering, distance, linear referencing, validation, repair,
//! simplification, hulls, enclosing shapes, triangulation, polygonal coverages, and
//! spatial clustering—are exposed directly as inherent methods on [`Geometry`] without
//! requiring an extension trait import.

use crate::algorithm::{
    Centroid, DistanceOp, IndexedFacetDistance, InteriorPoint, LargestEmptyCircle,
    MaximumInscribedCircle, MinimumClearance, MinimumDiameter,
};
use crate::api::buffer::{
    buffer, buffer_default, buffer_with_params, buffer_with_style, offset_curve,
    offset_curve_with_params, single_sided_buffer, BufferParameters, EndCapStyle, JoinStyle,
};
use crate::api::distance::{
    frechet_distance, frechet_distance_densify, hausdorff_distance, hausdorff_distance_densify,
    hausdorff_distance_densify_with_points, hausdorff_distance_with_points,
    interpolate_normalized_point, interpolate_point, line_substring, project_normalized_ref,
    project_ref, HausdorffDistanceResult,
};
use crate::api::geom_ops::{
    create_circular_string, create_collection, create_compound_curve, create_curve_polygon,
    create_line_string, create_linear_ring, create_point_from_xy, create_point_from_xyz,
    create_polygon, create_rectangle, curve_to_line, densify, extract_unique_points_mp,
    hilbert_code_ref, line_to_curve, oriented_polygons, release_collection, remove_repeated_points,
    transform_xy, transform_xyz,
};
use crate::api::io::{
    geom_from_geojson, geom_from_hex_wkb, geom_from_wkb, geom_from_wkt, geom_to_geojson,
    geom_to_hex_wkb, geom_to_wkb, geom_to_wkt, write_canonical_wkt,
};
use crate::api::overlay::{
    build_area, clip_by_rect, difference, difference_prec, disjoint_subset_union,
    grid_intersection_fractions, intersection, intersection_prec, line_dissolve, line_merge,
    line_merge_directed, node, polygonize_full, polygonize_geometry, polygonize_iter,
    polygonize_valid_geometry, set_precision, shared_paths, snap, split, subdivide_by_grid,
    sym_difference, sym_difference_prec, unary_union, unary_union_prec, union, union_cascaded,
    union_prec, Matrix, PolygonizeFullResult, PrecisionOptions,
};
use crate::api::predicates::{
    disjoint_ref, equals_norm, intersects_ref, prepare, OwnedPreparedGeometry, PreparedGeometry,
};
use crate::api::triangulate_coverage_cluster::{
    cluster_dbscan, cluster_envelope_distance, cluster_envelope_intersects,
    cluster_geometry_distance, cluster_geometry_intersects, constrained_delaunay_triangulation,
    coverage_clean, coverage_clean_with_params, coverage_edges, coverage_is_valid,
    coverage_simplify_vw, coverage_union, delaunay_triangulation, voronoi_diagram_with_options,
    ClusterInfo, CoverageCleanParams, CoverageEdgeType, CoverageValidationResult, VoronoiOptions,
};
use crate::api::valid_simplify::{
    concave_hull, concave_hull_by_length, concave_hull_of_polygons, convex_hull, is_simple,
    is_simple_detail, is_valid, is_valid_reason, make_valid, make_valid_with_params,
    minimum_bounding_circle, minimum_clearance, minimum_rotated_rectangle, polygon_hull_simplify,
    polygon_hull_simplify_mode, simplify, topology_preserve_simplify, validity_with_options,
    ConcaveHullOfPolygonsOptions, IsValidOptions, MakeValidParams, MinimumBoundingCircleResult,
    PolygonHullParameterMode, Simplicity, Validity,
};
use crate::core::{
    BoundaryNodeRule, CoordinateSequence, CoordinateXY, CoordinateXYM, CoordinateXYZM,
    CurveToLineParams, GeosResult, IntersectionMatrix, LineToCurveParams,
};
use crate::geom::{
    AsGeometryRef, Curve, Geometry, GeometryFactory, GeometryTypeId, LineString, LinearRing,
    MultiPoint, Point, SimpleCurve,
};
use crate::io::{GeoJsonType, GeoJsonWriter};
use crate::relate::{RelateNG, RelatePredicate};

impl Geometry {
    // ========================================================================
    // Constructors & Deserialization
    // ========================================================================

    /// Parses a WKT string using the default [`GeometryFactory`].
    #[inline]
    pub fn from_wkt(wkt: &str) -> GeosResult<Self> {
        geom_from_wkt(wkt)
    }

    /// Parses binary WKB bytes using the default [`GeometryFactory`].
    #[inline]
    pub fn from_wkb(wkb: &[u8]) -> GeosResult<Self> {
        geom_from_wkb(wkb)
    }

    /// Parses a HEXWKB string using the default [`GeometryFactory`].
    #[inline]
    pub fn from_hex_wkb(hex: &str) -> GeosResult<Self> {
        geom_from_hex_wkb(hex)
    }

    /// Parses an RFC 7946 GeoJSON string (Geometry, Feature, or FeatureCollection).
    #[inline]
    pub fn from_geojson(geojson: &str) -> GeosResult<Self> {
        geom_from_geojson(geojson)
    }

    /// Creates a 2D `Point` at `(x, y)`.
    #[inline]
    #[must_use]
    pub fn point(x: f64, y: f64) -> Self {
        create_point_from_xy(x, y)
    }

    /// Creates a 3D `Point` at `(x, y, z)`.
    #[inline]
    #[must_use]
    pub fn point_xyz(x: f64, y: f64, z: f64) -> Self {
        create_point_from_xyz(x, y, z)
    }

    /// Creates a 3D measured `Point` at `(x, y, m)`.
    #[inline]
    #[must_use]
    pub fn point_xym(x: f64, y: f64, m: f64) -> Self {
        Self::Point(GeometryFactory::new().create_point_xym(CoordinateXYM::new(x, y, m)))
    }

    /// Creates a 4D `Point` at `(x, y, z, m)`.
    #[inline]
    #[must_use]
    pub fn point_xyzm(x: f64, y: f64, z: f64, m: f64) -> Self {
        Self::Point(GeometryFactory::new().create_point_xyzm(CoordinateXYZM::new(x, y, z, m)))
    }

    /// Creates an axis-aligned rectangular `Polygon` (or degenerate `Point`) over
    /// `[xmin, xmax] x [ymin, ymax]`.
    #[inline]
    #[must_use]
    pub fn rectangle(xmin: f64, ymin: f64, xmax: f64, ymax: f64) -> Self {
        create_rectangle(xmin, ymin, xmax, ymax)
    }

    /// Creates an empty 2D geometry of the specified [`GeometryTypeId`].
    #[inline]
    #[must_use]
    pub fn empty(type_id: GeometryTypeId) -> Self {
        Self::empty_with_zm(type_id, false, false)
    }

    /// Creates an empty geometry of the specified [`GeometryTypeId`] with explicit Z/M flags.
    ///
    /// Note: Z/M flags apply to atomic types (`Point`, `LineString`, `LinearRing`, `Polygon`,
    /// `CircularString`, `CurvePolygon`). Empty collections and `CompoundCurve` carry no
    /// coordinate sequences in GEOS and ignore `has_z`/`has_m`.
    #[must_use]
    pub fn empty_with_zm(type_id: GeometryTypeId, has_z: bool, has_m: bool) -> Self {
        GeometryFactory::new()
            .create_empty_geometry(type_id, has_z, has_m)
            .expect("create_empty_geometry is infallible for all GeometryTypeId variants")
    }

    /// Creates a `LineString` from a [`CoordinateSequence`].
    #[inline]
    pub fn line_string(coords: CoordinateSequence) -> GeosResult<Self> {
        create_line_string(coords)
    }

    /// Creates a closed `LinearRing` from a [`CoordinateSequence`].
    #[inline]
    pub fn linear_ring(coords: CoordinateSequence) -> GeosResult<Self> {
        create_linear_ring(coords)
    }

    /// Creates a `Polygon` from an exterior shell and interior holes.
    #[inline]
    pub fn polygon(shell: LinearRing, holes: Vec<LinearRing>) -> GeosResult<Self> {
        create_polygon(shell, holes)
    }

    /// Creates a `CircularString` from a [`CoordinateSequence`].
    #[inline]
    pub fn circular_string(coords: CoordinateSequence) -> GeosResult<Self> {
        create_circular_string(coords)
    }

    /// Creates a `CompoundCurve` from contiguous [`SimpleCurve`] sections.
    #[inline]
    pub fn compound_curve(curves: Vec<SimpleCurve>) -> GeosResult<Self> {
        create_compound_curve(curves)
    }

    /// Creates a `CurvePolygon` from an exterior [`Curve`] shell and interior holes.
    #[inline]
    pub fn curve_polygon(shell: Curve, holes: Vec<Curve>) -> GeosResult<Self> {
        create_curve_polygon(shell, holes)
    }

    /// Creates a collection or multi-geometry of `type_id` from `geoms`.
    #[inline]
    pub fn collection(type_id: GeometryTypeId, geoms: Vec<Self>) -> GeosResult<Self> {
        create_collection(type_id, geoms)
    }

    /// Consumes a collection or multi-geometry and returns its component geometries.
    ///
    /// Returns [`crate::core::GeosError::IllegalArgument`] if `self` is not a collection type.
    #[inline]
    pub fn into_geometries(self) -> GeosResult<Vec<Self>> {
        release_collection(self)
    }

    // ========================================================================
    // Serialization
    // ========================================================================

    /// Serializes this geometry to WKT with default GEOS 3.15.1 formatting.
    #[inline]
    #[must_use]
    pub fn to_wkt(&self) -> String {
        geom_to_wkt(self)
    }

    /// Serializes this geometry to canonical WKT (`rounding_precision=16`, `trim=true`, `output_dim=4`).
    #[inline]
    #[must_use]
    pub fn to_canonical_wkt(&self) -> String {
        write_canonical_wkt(self)
    }

    /// Serializes this geometry to binary WKB bytes.
    #[inline]
    pub fn to_wkb(&self) -> GeosResult<Vec<u8>> {
        geom_to_wkb(self)
    }

    /// Serializes this geometry to uppercase HEXWKB.
    #[inline]
    pub fn to_hex_wkb(&self) -> GeosResult<String> {
        geom_to_hex_wkb(self)
    }

    /// Serializes this geometry to compact RFC 7946 GeoJSON.
    #[inline]
    pub fn to_geojson(&self) -> GeosResult<String> {
        geom_to_geojson(self)
    }

    /// Serializes this geometry to GeoJSON with optional indentation (`None` for compact,
    /// `Some(spaces)` for pretty-printed JSON).
    #[inline]
    pub fn to_geojson_pretty(&self, indent: Option<usize>) -> GeosResult<String> {
        GeoJsonWriter::new().write_pretty(self, GeoJsonType::Geometry, indent)
    }

    // ========================================================================
    // Spatial Predicates & DE-9IM
    // ========================================================================

    /// Tests whether `self` and `other` are disjoint (`RelateNG`, zero-copy).
    #[inline]
    pub fn disjoint(&self, other: &(impl AsGeometryRef + ?Sized)) -> GeosResult<bool> {
        disjoint_ref(self.as_ref(), other.as_geometry_ref())
    }

    /// Tests whether `self` touches `other` (`RelateNG`, zero-copy).
    #[inline]
    pub fn touches(&self, other: &(impl AsGeometryRef + ?Sized)) -> GeosResult<bool> {
        let mut pred = RelatePredicate::touches();
        RelateNG::relate_predicate_ref(self.as_ref(), other.as_geometry_ref(), &mut pred)
    }

    /// Tests whether `self` intersects `other` (`RelateNG`, zero-copy).
    #[inline]
    pub fn intersects(&self, other: &(impl AsGeometryRef + ?Sized)) -> GeosResult<bool> {
        intersects_ref(self.as_ref(), other.as_geometry_ref())
    }

    /// Tests whether `self` crosses `other` (`RelateNG`, zero-copy).
    #[inline]
    pub fn crosses(&self, other: &(impl AsGeometryRef + ?Sized)) -> GeosResult<bool> {
        let mut pred = RelatePredicate::crosses();
        RelateNG::relate_predicate_ref(self.as_ref(), other.as_geometry_ref(), &mut pred)
    }

    /// Tests whether `self` is within `other` (`RelateNG`, zero-copy).
    #[inline]
    pub fn within(&self, other: &(impl AsGeometryRef + ?Sized)) -> GeosResult<bool> {
        let mut pred = RelatePredicate::within();
        RelateNG::relate_predicate_ref(self.as_ref(), other.as_geometry_ref(), &mut pred)
    }

    /// Tests whether `self` contains `other` (`RelateNG`, zero-copy).
    #[inline]
    pub fn contains(&self, other: &(impl AsGeometryRef + ?Sized)) -> GeosResult<bool> {
        let mut pred = RelatePredicate::contains();
        RelateNG::relate_predicate_ref(self.as_ref(), other.as_geometry_ref(), &mut pred)
    }

    /// Tests whether `self` overlaps `other` (`RelateNG`, zero-copy).
    #[inline]
    pub fn overlaps(&self, other: &(impl AsGeometryRef + ?Sized)) -> GeosResult<bool> {
        let mut pred = RelatePredicate::overlaps();
        RelateNG::relate_predicate_ref(self.as_ref(), other.as_geometry_ref(), &mut pred)
    }

    /// Tests whether `self` covers `other` (`RelateNG`, zero-copy).
    #[inline]
    pub fn covers(&self, other: &(impl AsGeometryRef + ?Sized)) -> GeosResult<bool> {
        let mut pred = RelatePredicate::covers();
        RelateNG::relate_predicate_ref(self.as_ref(), other.as_geometry_ref(), &mut pred)
    }

    /// Tests whether `self` is covered by `other` (`RelateNG`, zero-copy).
    #[inline]
    pub fn covered_by(&self, other: &(impl AsGeometryRef + ?Sized)) -> GeosResult<bool> {
        let mut pred = RelatePredicate::covered_by();
        RelateNG::relate_predicate_ref(self.as_ref(), other.as_geometry_ref(), &mut pred)
    }

    /// Tests whether `self` and `other` are topologically equal (`RelateNG`, zero-copy).
    #[inline]
    pub fn equals_topo(&self, other: &(impl AsGeometryRef + ?Sized)) -> GeosResult<bool> {
        let mut pred = RelatePredicate::equals_topo();
        RelateNG::relate_predicate_ref(self.as_ref(), other.as_geometry_ref(), &mut pred)
    }

    /// Tests whether normalized copies of `self` and `other` are exactly equal.
    #[inline]
    #[must_use]
    pub fn equals_norm(&self, other: &(impl AsGeometryRef + ?Sized)) -> bool {
        let other = other.as_geometry_cow();
        equals_norm(self, &other)
    }

    /// Computes the DE-9IM [`IntersectionMatrix`] under the default Mod-2 rule (zero-copy).
    #[inline]
    pub fn relate(&self, other: &(impl AsGeometryRef + ?Sized)) -> GeosResult<IntersectionMatrix> {
        RelateNG::relate_with_rule_ref(
            self.as_ref(),
            other.as_geometry_ref(),
            BoundaryNodeRule::mod2(),
        )
    }

    /// Computes the 9-character DE-9IM matrix string under the default Mod-2 rule (zero-copy).
    #[inline]
    pub fn relate_string(&self, other: &(impl AsGeometryRef + ?Sized)) -> GeosResult<String> {
        self.relate(other).map(|m| m.to_string())
    }

    /// Tests whether the DE-9IM matrix for `(self, other)` matches `im_pattern` (zero-copy).
    #[inline]
    pub fn relate_pattern(
        &self,
        other: &(impl AsGeometryRef + ?Sized),
        im_pattern: &str,
    ) -> GeosResult<bool> {
        RelateNG::relate_pattern_with_rule_ref(
            self.as_ref(),
            other.as_geometry_ref(),
            im_pattern,
            BoundaryNodeRule::mod2(),
        )
    }

    /// Computes the DE-9IM [`IntersectionMatrix`] under an explicit [`BoundaryNodeRule`] (zero-copy).
    #[inline]
    pub fn relate_with_rule(
        &self,
        other: &(impl AsGeometryRef + ?Sized),
        rule: BoundaryNodeRule,
    ) -> GeosResult<IntersectionMatrix> {
        RelateNG::relate_with_rule_ref(self.as_ref(), other.as_geometry_ref(), rule)
    }

    /// Builds a [`PreparedGeometry`] borrowing `self` for fast repeated spatial queries.
    #[inline]
    pub fn prepare(&self) -> GeosResult<PreparedGeometry<'_>> {
        prepare(self)
    }

    /// Consumes `self` and builds an owned, `'static` [`OwnedPreparedGeometry`] suitable for
    /// storage in structs, caches, or `HashMap`s.
    #[inline]
    pub fn into_prepared(self) -> GeosResult<OwnedPreparedGeometry> {
        OwnedPreparedGeometry::new(self)
    }

    // ========================================================================
    // Overlay, Union, Precision, Snap, Node, Clip, Grid, Linear, Polygonize
    // ========================================================================

    /// Computes the set-theoretic intersection `self ∩ other`.
    #[inline]
    pub fn intersection(&self, other: &(impl AsGeometryRef + ?Sized)) -> GeosResult<Self> {
        let other = other.as_geometry_cow();
        intersection(self, &other)
    }

    /// Computes the intersection `self ∩ other` at fixed precision `grid_size`.
    #[inline]
    pub fn intersection_prec(
        &self,
        other: &(impl AsGeometryRef + ?Sized),
        grid_size: f64,
    ) -> GeosResult<Self> {
        let other = other.as_geometry_cow();
        intersection_prec(self, &other, grid_size)
    }

    /// Computes the set-theoretic union `self ∪ other`.
    #[inline]
    pub fn union(&self, other: &(impl AsGeometryRef + ?Sized)) -> GeosResult<Self> {
        let other = other.as_geometry_cow();
        union(self, &other)
    }

    /// Computes the union `self ∪ other` at fixed precision `grid_size`.
    #[inline]
    pub fn union_prec(
        &self,
        other: &(impl AsGeometryRef + ?Sized),
        grid_size: f64,
    ) -> GeosResult<Self> {
        let other = other.as_geometry_cow();
        union_prec(self, &other, grid_size)
    }

    /// Computes the unary union of all components of `self`.
    #[inline]
    pub fn unary_union(&self) -> GeosResult<Self> {
        unary_union(self)
    }

    /// Computes the unary union of `self` at fixed precision `grid_size`.
    #[inline]
    pub fn unary_union_prec(&self, grid_size: f64) -> GeosResult<Self> {
        unary_union_prec(self, grid_size)
    }

    /// Computes the set-theoretic difference `self \ other`.
    #[inline]
    pub fn difference(&self, other: &(impl AsGeometryRef + ?Sized)) -> GeosResult<Self> {
        let other = other.as_geometry_cow();
        difference(self, &other)
    }

    /// Computes the difference `self \ other` at fixed precision `grid_size`.
    #[inline]
    pub fn difference_prec(
        &self,
        other: &(impl AsGeometryRef + ?Sized),
        grid_size: f64,
    ) -> GeosResult<Self> {
        let other = other.as_geometry_cow();
        difference_prec(self, &other, grid_size)
    }

    /// Computes the symmetric difference `(self \ other) ∪ (other \ self)`.
    #[inline]
    pub fn sym_difference(&self, other: &(impl AsGeometryRef + ?Sized)) -> GeosResult<Self> {
        let other = other.as_geometry_cow();
        sym_difference(self, &other)
    }

    /// Computes the symmetric difference at fixed precision `grid_size`.
    #[inline]
    pub fn sym_difference_prec(
        &self,
        other: &(impl AsGeometryRef + ?Sized),
        grid_size: f64,
    ) -> GeosResult<Self> {
        let other = other.as_geometry_cow();
        sym_difference_prec(self, &other, grid_size)
    }

    /// Computes the cascaded union of a `MultiPolygon`.
    #[inline]
    pub fn union_cascaded(&self) -> GeosResult<Self> {
        union_cascaded(self)
    }

    /// Computes the union of disjoint connected subsets of `self`.
    #[inline]
    pub fn disjoint_subset_union(&self) -> GeosResult<Self> {
        disjoint_subset_union(self)
    }

    /// Reduces coordinates of `self` to precision `grid_size` using [`PrecisionOptions`].
    #[inline]
    pub fn set_precision(&self, grid_size: f64, options: PrecisionOptions) -> GeosResult<Self> {
        set_precision(self, grid_size, options.to_flags())
    }

    /// Snaps vertices and segments of `self` to `reference` within `tolerance`.
    #[inline]
    pub fn snap(
        &self,
        reference: &(impl AsGeometryRef + ?Sized),
        tolerance: f64,
    ) -> GeosResult<Self> {
        let reference = reference.as_geometry_cow();
        snap(self, &reference, tolerance)
    }

    /// Fully nodes all linear and curved components of `self`.
    #[inline]
    pub fn node(&self) -> GeosResult<Self> {
        node(self)
    }

    /// Clips `self` by the axis-aligned rectangle `[xmin, xmax] x [ymin, ymax]`.
    #[inline]
    pub fn clip_by_rect(&self, xmin: f64, ymin: f64, xmax: f64, ymax: f64) -> GeosResult<Self> {
        clip_by_rect(self, xmin, ymin, xmax, ymax)
    }

    /// Subdivides polygonal `self` across an `nx` by `ny` grid over `[xmin, xmax] x [ymin, ymax]`.
    #[inline]
    #[allow(clippy::too_many_arguments)]
    pub fn subdivide_by_grid(
        &self,
        xmin: f64,
        ymin: f64,
        xmax: f64,
        ymax: f64,
        nx: usize,
        ny: usize,
        include_exterior: bool,
    ) -> GeosResult<Self> {
        subdivide_by_grid(self, xmin, ymin, xmax, ymax, nx, ny, include_exterior)
    }

    /// Computes the `ny` x `nx` cell intersection fraction matrix over `[xmin, xmax] x [ymin, ymax]`.
    #[inline]
    pub fn grid_intersection_fractions(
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

    /// Finds shared lineal paths between `self` and `other`.
    #[inline]
    pub fn shared_paths(&self, other: &(impl AsGeometryRef + ?Sized)) -> GeosResult<Self> {
        let other = other.as_geometry_cow();
        shared_paths(self, &other)
    }

    /// Merges connected linear/curved components ignoring direction.
    #[inline]
    pub fn line_merge(&self) -> GeosResult<Self> {
        line_merge(self)
    }

    /// Merges connected linear/curved components preserving direction.
    #[inline]
    pub fn line_merge_directed(&self) -> GeosResult<Self> {
        line_merge_directed(self)
    }

    /// Dissolves linear components into maximal non-duplicate `LineString`s.
    #[inline]
    #[must_use]
    pub fn line_dissolve(&self) -> Self {
        line_dissolve(self)
    }

    /// Splits `self` with `blade`.
    #[inline]
    pub fn split(&self, blade: &(impl AsGeometryRef + ?Sized)) -> GeosResult<Self> {
        let blade = blade.as_geometry_cow();
        split(self, &blade)
    }

    /// Polygonizes the linework of `self` into a `GeometryCollection` of surfaces.
    #[inline]
    pub fn polygonize(&self) -> GeosResult<Self> {
        polygonize_geometry(self)
    }

    /// Polygonizes the linework across all geometries yielded by `geoms` into a
    /// `GeometryCollection` of surfaces.
    #[inline]
    pub fn polygonize_all<G: AsGeometryRef>(
        geoms: impl IntoIterator<Item = G>,
    ) -> GeosResult<Self> {
        polygonize_iter(geoms)
    }

    /// Polygonizes the linework of `self` into a single valid polygonal geometry.
    #[inline]
    pub fn polygonize_valid(&self) -> GeosResult<Self> {
        polygonize_valid_geometry(self)
    }

    /// Performs full polygonization returning polygons, cuts, dangles, and invalid rings.
    #[inline]
    pub fn polygonize_full(&self) -> GeosResult<PolygonizeFullResult> {
        polygonize_full(self)
    }

    /// Builds an areal geometry from nested linework using even-odd nesting semantics.
    #[inline]
    pub fn build_area(&self) -> GeosResult<Self> {
        build_area(self)
    }

    // ========================================================================
    // Buffer & Offset Curve
    // ========================================================================

    /// Computes the buffer of `self` at `width` with `quadrant_segments`.
    #[inline]
    pub fn buffer(&self, width: f64, quadrant_segments: i32) -> GeosResult<Self> {
        buffer(self, width, quadrant_segments)
    }

    /// Computes the buffer of `self` at `width` using default parameters.
    #[inline]
    pub fn buffer_default(&self, width: f64) -> GeosResult<Self> {
        buffer_default(self, width)
    }

    /// Computes the buffer of `self` with explicit end-cap, join, and mitre-limit styling.
    #[inline]
    pub fn buffer_with_style(
        &self,
        width: f64,
        quad_segs: i32,
        end_cap_style: EndCapStyle,
        join_style: JoinStyle,
        mitre_limit: f64,
    ) -> GeosResult<Self> {
        buffer_with_style(
            self,
            width,
            quad_segs,
            end_cap_style,
            join_style,
            mitre_limit,
        )
    }

    /// Computes the buffer of `self` at `width` with explicit [`BufferParameters`].
    #[inline]
    pub fn buffer_with_params(&self, width: f64, params: BufferParameters) -> GeosResult<Self> {
        buffer_with_params(self, width, &params)
    }

    /// Computes a legacy single-sided line buffer via `BufferBuilder::buffer_line_single_sided`.
    #[inline]
    pub fn single_sided_buffer(
        &self,
        width: f64,
        quad_segs: i32,
        join_style: JoinStyle,
        mitre_limit: f64,
        left_side: bool,
    ) -> GeosResult<Self> {
        single_sided_buffer(self, width, quad_segs, join_style, mitre_limit, left_side)
    }

    /// Computes an offset curve at signed distance `width` (`+` left, `-` right).
    #[inline]
    pub fn offset_curve(
        &self,
        width: f64,
        quad_segs: i32,
        join_style: JoinStyle,
        mitre_limit: f64,
    ) -> GeosResult<Self> {
        offset_curve(self, width, quad_segs, join_style, mitre_limit)
    }

    /// Computes an offset curve at signed distance `width` using explicit [`BufferParameters`].
    #[inline]
    pub fn offset_curve_with_params(
        &self,
        width: f64,
        params: BufferParameters,
    ) -> GeosResult<Self> {
        offset_curve_with_params(self, width, &params)
    }

    // ========================================================================
    // Distance, Hausdorff, Fréchet, Linear Referencing
    // ========================================================================

    /// Computes the minimum Euclidean distance between `self` and `other`
    /// (`f64::INFINITY` if either geometry is empty, zero-copy).
    #[inline]
    #[must_use]
    pub fn distance(&self, other: &(impl AsGeometryRef + ?Sized)) -> f64 {
        DistanceOp::distance_between_refs(self.as_ref(), other.as_geometry_ref())
    }

    /// Tests whether `self` and `other` lie within Euclidean distance `<= dist` (zero-copy).
    #[inline]
    #[must_use]
    pub fn distance_within(&self, other: &(impl AsGeometryRef + ?Sized), dist: f64) -> bool {
        DistanceOp::is_within_distance_refs(self.as_ref(), other.as_geometry_ref(), dist)
    }

    /// Computes the branch-and-bound indexed facet distance between `self` and `other` (zero-copy).
    #[inline]
    pub fn distance_indexed(&self, other: &(impl AsGeometryRef + ?Sized)) -> GeosResult<f64> {
        IndexedFacetDistance::distance_between_refs(self.as_ref(), other.as_geometry_ref())
    }

    /// Computes the nearest pair of points `[p_on_self, p_on_other]`, or `None` if empty (zero-copy).
    #[inline]
    #[must_use]
    pub fn nearest_points(
        &self,
        other: &(impl AsGeometryRef + ?Sized),
    ) -> Option<CoordinateSequence> {
        DistanceOp::nearest_points_between_refs(self.as_ref(), other.as_geometry_ref())
    }

    /// Convenience helper returning the nearest 2D coordinate pair `(p_on_self, p_on_other)`,
    /// or `None` if either geometry is empty (zero-copy).
    #[inline]
    #[must_use]
    pub fn nearest_points_pair(
        &self,
        other: &(impl AsGeometryRef + ?Sized),
    ) -> Option<(CoordinateXY, CoordinateXY)> {
        let seq = self.nearest_points(other)?;
        (seq.len() >= 2).then(|| (seq.get_xy(0), seq.get_xy(1)))
    }

    /// Computes the discrete Hausdorff distance between `self` and `other`.
    #[inline]
    pub fn hausdorff_distance(&self, other: &(impl AsGeometryRef + ?Sized)) -> GeosResult<f64> {
        let other = other.as_geometry_cow();
        hausdorff_distance(self, &other)
    }

    /// Computes the densified discrete Hausdorff distance between `self` and `other`.
    #[inline]
    pub fn hausdorff_distance_densify(
        &self,
        other: &(impl AsGeometryRef + ?Sized),
        densify_frac: f64,
    ) -> GeosResult<f64> {
        let other = other.as_geometry_cow();
        hausdorff_distance_densify(self, &other, densify_frac)
    }

    /// Computes the discrete Hausdorff distance and witness points between `self` and `other`.
    #[inline]
    pub fn hausdorff_distance_with_points(
        &self,
        other: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<HausdorffDistanceResult> {
        let other = other.as_geometry_cow();
        hausdorff_distance_with_points(self, &other)
    }

    /// Computes the densified discrete Hausdorff distance and witness points between `self` and `other`.
    #[inline]
    pub fn hausdorff_distance_densify_with_points(
        &self,
        other: &(impl AsGeometryRef + ?Sized),
        densify_frac: f64,
    ) -> GeosResult<HausdorffDistanceResult> {
        let other = other.as_geometry_cow();
        hausdorff_distance_densify_with_points(self, &other, densify_frac)
    }

    /// Computes the discrete Fréchet distance between `self` and `other`.
    #[inline]
    pub fn frechet_distance(&self, other: &(impl AsGeometryRef + ?Sized)) -> GeosResult<f64> {
        let other = other.as_geometry_cow();
        frechet_distance(self, &other)
    }

    /// Computes the densified discrete Fréchet distance between `self` and `other`.
    #[inline]
    pub fn frechet_distance_densify(
        &self,
        other: &(impl AsGeometryRef + ?Sized),
        densify_frac: f64,
    ) -> GeosResult<f64> {
        let other = other.as_geometry_cow();
        frechet_distance_densify(self, &other, densify_frac)
    }

    /// Projects a non-empty `Point` onto linear `self`, returning distance from start (zero-copy).
    #[inline]
    pub fn project(&self, point: &(impl AsGeometryRef + ?Sized)) -> GeosResult<f64> {
        project_ref(self, point.as_geometry_ref())
    }

    /// Projects a non-empty `Point` onto linear `self`, returning normalized fraction in `[0, 1]` (zero-copy).
    #[inline]
    pub fn project_normalized(&self, point: &(impl AsGeometryRef + ?Sized)) -> GeosResult<f64> {
        project_normalized_ref(self, point.as_geometry_ref())
    }

    /// Interpolates a [`Point`] along linear `self` at distance `d`.
    #[inline]
    pub fn interpolate(&self, d: f64) -> GeosResult<Point> {
        interpolate_point(self, d)
    }

    /// Interpolates a [`Point`] along linear `self` at normalized `fraction`.
    #[inline]
    pub fn interpolate_normalized(&self, fraction: f64) -> GeosResult<Point> {
        interpolate_normalized_point(self, fraction)
    }

    /// Extracts the sub-line of `self` between normalized fractions `[start_fraction, end_fraction]`.
    #[inline]
    pub fn line_substring(&self, start_fraction: f64, end_fraction: f64) -> GeosResult<Self> {
        line_substring(self, start_fraction, end_fraction)
    }

    // ========================================================================
    // Centroid, Interior Point, Orientation, Transforms, Curves
    // ========================================================================

    /// Computes the centroid [`Point`] of `self`, preserving `self.srid()`.
    pub fn centroid(&self) -> GeosResult<Point> {
        let mut pt = Centroid::geometry_centroid_point(self)?;
        pt.set_srid(self.srid());
        Ok(pt)
    }

    /// Computes a [`Point`] guaranteed to lie on the surface / interior of `self`,
    /// preserving `self.srid()`.
    pub fn point_on_surface(&self) -> GeosResult<Point> {
        let mut pt = InteriorPoint::get_interior_point(self)?;
        pt.set_srid(self.srid());
        Ok(pt)
    }

    /// Alias for [`Self::point_on_surface`] (`Geometry::getInteriorPoint`).
    #[inline]
    pub fn interior_point(&self) -> GeosResult<Point> {
        self.point_on_surface()
    }

    /// Returns a copy of `self` with polygon rings oriented (`exterior_cw = false` => CCW shell / CW holes).
    #[inline]
    pub fn oriented_polygons(&self, exterior_cw: bool) -> GeosResult<Self> {
        oriented_polygons(self, exterior_cw)
    }

    /// Extracts all unique vertex coordinates as a [`MultiPoint`].
    #[inline]
    #[must_use]
    pub fn extract_unique_points(&self) -> MultiPoint {
        extract_unique_points_mp(self)
    }

    /// Removes consecutive repeated points within `tolerance`.
    #[inline]
    pub fn remove_repeated_points(&self, tolerance: f64) -> GeosResult<Self> {
        remove_repeated_points(self, tolerance)
    }

    /// Densifies segments so no segment exceeds `tolerance` in length.
    #[inline]
    pub fn densify(&self, tolerance: f64) -> GeosResult<Self> {
        densify(self, tolerance)
    }

    /// Converts curved components of `self` to linearized segments using `params`.
    #[inline]
    pub fn curve_to_line(&self, params: CurveToLineParams) -> GeosResult<Self> {
        curve_to_line(self, &params)
    }

    /// Fits circular arcs to linear segments of `self` using `params`.
    #[inline]
    pub fn line_to_curve(&self, params: LineToCurveParams) -> GeosResult<Self> {
        line_to_curve(self, &params)
    }

    /// Transforms every `(x, y)` coordinate in-place using `callback`, returning a new [`Geometry`].
    #[inline]
    pub fn transform_xy<F>(&self, callback: F) -> GeosResult<Self>
    where
        F: FnMut(&mut f64, &mut f64) -> GeosResult<()>,
    {
        transform_xy(self, callback)
    }

    /// Transforms every `(x, y, z)` coordinate in-place using `callback`, returning a new [`Geometry`].
    #[inline]
    pub fn transform_xyz<F>(&self, callback: F) -> GeosResult<Self>
    where
        F: FnMut(&mut f64, &mut f64, &mut f64) -> GeosResult<()>,
    {
        transform_xyz(self, callback)
    }

    /// Computes the Hilbert curve index of `self` within `extent` at recursion `level` (zero-copy).
    #[inline]
    pub fn hilbert_code(
        &self,
        extent: &(impl AsGeometryRef + ?Sized),
        level: u32,
    ) -> GeosResult<u32> {
        hilbert_code_ref(self.as_ref(), extent.as_geometry_ref(), level)
    }

    // ========================================================================
    // Validity, Simplicity, MakeValid, Simplification, Hulls, Enclosing
    // ========================================================================

    /// Tests whether `self` is topologically valid under OGC SFS rules.
    #[inline]
    pub fn is_valid(&self) -> GeosResult<bool> {
        is_valid(self)
    }

    /// Returns `"Valid Geometry"` or `"<reason>[<x> <y>]"`.
    #[inline]
    pub fn is_valid_reason(&self) -> GeosResult<String> {
        is_valid_reason(self)
    }

    /// Returns an idiomatic [`Validity`] enum under default OGC SFS rules.
    #[inline]
    pub fn validity(&self) -> GeosResult<Validity> {
        validity_with_options(self, IsValidOptions::default())
    }

    /// Returns an idiomatic [`Validity`] enum configured with [`IsValidOptions`].
    #[inline]
    pub fn validity_with_options(&self, options: IsValidOptions) -> GeosResult<Validity> {
        validity_with_options(self, options)
    }

    /// Tests whether `self` is simple under OGC SFS rules.
    #[inline]
    pub fn is_simple(&self) -> GeosResult<bool> {
        is_simple(self)
    }

    /// Returns an idiomatic [`Simplicity`] enum with witness non-simple location(s).
    pub fn simplicity(&self, find_all_locations: bool) -> GeosResult<Simplicity> {
        let detail = is_simple_detail(self, find_all_locations)?;
        if detail.simple {
            Ok(Simplicity::Simple)
        } else {
            Ok(Simplicity::NonSimple {
                location: detail.location,
            })
        }
    }

    /// Repairs invalid geometry using the default linework `MakeValid` algorithm.
    #[inline]
    pub fn make_valid(&self) -> GeosResult<Self> {
        make_valid(self)
    }

    /// Repairs invalid geometry using explicit [`MakeValidParams`].
    #[inline]
    pub fn make_valid_with_params(&self, params: MakeValidParams) -> GeosResult<Self> {
        make_valid_with_params(self, params)
    }

    /// Simplifies `self` using Douglas-Peucker with `tolerance`.
    #[inline]
    pub fn simplify(&self, tolerance: f64) -> GeosResult<Self> {
        simplify(self, tolerance)
    }

    /// Simplifies `self` while preserving topology with `tolerance`.
    #[inline]
    pub fn topology_preserve_simplify(&self, tolerance: f64) -> GeosResult<Self> {
        topology_preserve_simplify(self, tolerance)
    }

    /// Computes an outer or inner topology-preserving simplified polygonal hull by vertex ratio.
    #[inline]
    pub fn polygon_hull_simplify(
        &self,
        is_outer: bool,
        vertex_num_fraction: f64,
    ) -> GeosResult<Self> {
        polygon_hull_simplify(self, is_outer, vertex_num_fraction)
    }

    /// Computes an outer or inner simplified polygonal hull using [`PolygonHullParameterMode`].
    #[inline]
    pub fn polygon_hull_simplify_mode(
        &self,
        is_outer: bool,
        mode: PolygonHullParameterMode,
        parameter: f64,
    ) -> GeosResult<Self> {
        polygon_hull_simplify_mode(self, is_outer, mode, parameter)
    }

    /// Computes the convex hull of `self`.
    #[inline]
    pub fn convex_hull(&self) -> GeosResult<Self> {
        convex_hull(self)
    }

    /// Computes the concave hull of `self` by edge length `ratio`.
    #[inline]
    pub fn concave_hull(&self, ratio: f64, allow_holes: bool) -> GeosResult<Self> {
        concave_hull(self, ratio, allow_holes)
    }

    /// Computes the concave hull of `self` by maximum edge `length`.
    #[inline]
    pub fn concave_hull_by_length(&self, length: f64, allow_holes: bool) -> GeosResult<Self> {
        concave_hull_by_length(self, length, allow_holes)
    }

    /// Computes the concave hull of a polygonal collection using [`ConcaveHullOfPolygonsOptions`].
    #[inline]
    pub fn concave_hull_of_polygons(
        &self,
        options: ConcaveHullOfPolygonsOptions,
    ) -> GeosResult<Self> {
        concave_hull_of_polygons(
            self,
            options.length_ratio,
            options.tight,
            options.allow_holes,
        )
    }

    /// Computes the minimum-area enclosing rotated rectangle of `self`.
    #[inline]
    pub fn minimum_rotated_rectangle(&self) -> GeosResult<Self> {
        minimum_rotated_rectangle(self)
    }

    /// Computes the minimum bounding circle, center, and radius of `self`.
    #[inline]
    pub fn minimum_bounding_circle(&self) -> GeosResult<MinimumBoundingCircleResult> {
        minimum_bounding_circle(self)
    }

    /// Computes the minimum width (minimum diameter) [`LineString`] of `self`,
    /// preserving `self.srid()`.
    pub fn minimum_width(&self) -> GeosResult<LineString> {
        let mut out = MinimumDiameter::get_minimum_diameter_of(self)?;
        out.set_srid(self.srid());
        Ok(out)
    }

    /// Computes the radius [`LineString`] of the Maximum Inscribed Circle within `tolerance`,
    /// preserving `self.srid()`.
    pub fn maximum_inscribed_circle(&self, tolerance: f64) -> GeosResult<LineString> {
        let mut out = MaximumInscribedCircle::get_radius_line_of(self, tolerance)?;
        out.set_srid(self.srid());
        Ok(out)
    }

    /// Computes the radius [`LineString`] of the Largest Empty Circle within `tolerance`,
    /// preserving `self.srid()`.
    pub fn largest_empty_circle(
        &self,
        boundary: Option<&Self>,
        tolerance: f64,
    ) -> GeosResult<LineString> {
        let mut out = LargestEmptyCircle::get_radius_line_with_boundary(self, boundary, tolerance)?;
        out.set_srid(self.srid());
        Ok(out)
    }

    /// Computes the Minimum Clearance distance of `self`.
    #[inline]
    pub fn minimum_clearance(&self) -> GeosResult<f64> {
        minimum_clearance(self)
    }

    /// Computes the 2-point Minimum Clearance [`LineString`] of `self`, preserving `self.srid()`.
    pub fn minimum_clearance_line(&self) -> GeosResult<LineString> {
        let mut out = MinimumClearance::line(self)?;
        out.set_srid(self.srid());
        Ok(out)
    }

    // ========================================================================
    // Triangulation, Coverage, Clustering
    // ========================================================================

    /// Computes the Delaunay triangulation of all vertices in `self`.
    #[inline]
    pub fn delaunay_triangulation(&self, tolerance: f64, only_edges: bool) -> GeosResult<Self> {
        delaunay_triangulation(self, tolerance, only_edges)
    }

    /// Computes the Constrained Delaunay Triangulation (CDT) of polygonal `self`.
    #[inline]
    pub fn constrained_delaunay_triangulation(&self) -> GeosResult<Self> {
        constrained_delaunay_triangulation(self)
    }

    /// Computes the Voronoi diagram of all vertices in `self` using [`VoronoiOptions`].
    #[inline]
    pub fn voronoi_diagram(&self, env: Option<&Self>, options: VoronoiOptions) -> GeosResult<Self> {
        voronoi_diagram_with_options(self, env, options)
    }

    /// Validates a polygonal coverage collection with `gap_width`.
    #[inline]
    pub fn coverage_is_valid(&self, gap_width: f64) -> GeosResult<CoverageValidationResult> {
        coverage_is_valid(self, gap_width)
    }

    /// Performs fast union of a valid polygonal coverage.
    #[inline]
    pub fn coverage_union(&self) -> GeosResult<Self> {
        coverage_union(self)
    }

    /// Simplifies a polygonal coverage using topology-preserving Visvalingam-Whyatt.
    #[inline]
    pub fn coverage_simplify_vw(
        &self,
        tolerance: f64,
        preserve_boundary: bool,
    ) -> GeosResult<Self> {
        coverage_simplify_vw(self, tolerance, preserve_boundary)
    }

    /// Extracts edges of a polygonal coverage according to [`CoverageEdgeType`].
    #[inline]
    pub fn coverage_edges(&self, edge_type: CoverageEdgeType) -> GeosResult<Self> {
        coverage_edges(self, edge_type)
    }

    /// Cleans a polygonal coverage using default [`CoverageCleanParams`].
    #[inline]
    pub fn coverage_clean(&self) -> GeosResult<Self> {
        coverage_clean(self)
    }

    /// Cleans a polygonal coverage using explicit [`CoverageCleanParams`].
    #[inline]
    pub fn coverage_clean_with_params(&self, params: CoverageCleanParams) -> GeosResult<Self> {
        coverage_clean_with_params(self, &params)
    }

    /// Clusters sub-geometries using DBSCAN (`eps`, `min_points`).
    #[inline]
    pub fn cluster_dbscan(&self, eps: f64, min_points: usize) -> GeosResult<ClusterInfo> {
        cluster_dbscan(self, eps, min_points)
    }

    /// Clusters sub-geometries whose geometries intersect.
    #[inline]
    pub fn cluster_geometry_intersects(&self) -> GeosResult<ClusterInfo> {
        cluster_geometry_intersects(self)
    }

    /// Clusters sub-geometries within Euclidean geometry distance `<= distance`.
    #[inline]
    pub fn cluster_geometry_distance(&self, distance: f64) -> GeosResult<ClusterInfo> {
        cluster_geometry_distance(self, distance)
    }

    /// Clusters sub-geometries whose bounding envelopes intersect.
    #[inline]
    pub fn cluster_envelope_intersects(&self) -> GeosResult<ClusterInfo> {
        cluster_envelope_intersects(self)
    }

    /// Clusters sub-geometries whose bounding envelopes lie within `<= distance`.
    #[inline]
    pub fn cluster_envelope_distance(&self, distance: f64) -> GeosResult<ClusterInfo> {
        cluster_envelope_distance(self, distance)
    }
}
