//! Context-aware GEOS operations exposed as inherent methods on [`GeosContext`].
//!
//! Each method mirrors its counterpart on [`Geometry`] or [`PreparedGeometryOps`],
//! automatically applying the context's curve-to-line / line-to-curve conversion settings.

use std::borrow::Cow;

use crate::algorithm::{
    BoundaryOp, Centroid, InteriorPoint, LargestEmptyCircle, MaximumInscribedCircle,
    MinimumClearance, MinimumDiameter,
};
use crate::api::buffer::{
    buffer_with_context, buffer_with_params_with_context, buffer_with_style_with_context,
    offset_curve_with_context, BufferParameters, EndCapStyle, JoinStyle,
};
use crate::api::context::GeosContext;
use crate::api::distance::{
    distance_indexed_with_context, distance_with_context, distance_within_with_context,
    frechet_distance_densify_with_context, frechet_distance_with_context,
    hausdorff_distance_densify_with_context, hausdorff_distance_densify_with_points_with_context,
    hausdorff_distance_with_context, hausdorff_distance_with_points_with_context,
    interpolate_normalized_point, interpolate_point, line_substring_with_context,
    nearest_points_with_context, project_normalized_with_context, project_with_context,
    HausdorffDistanceResult,
};
use crate::api::overlay::{
    clip_by_rect_with_context, difference, disjoint_subset_union_with_context,
    grid_intersection_fractions_with_context, intersection, shared_paths_with_context,
    subdivide_by_grid_with_context, sym_difference, unary_union, union, Matrix,
};
use crate::api::predicates::{
    contains_with_context, covered_by_with_context, covers_with_context, crosses_with_context,
    disjoint_with_context, equals_with_context, intersects_with_context, overlaps_with_context,
    relate_boundary_node_rule_with_context, relate_pattern_with_context, relate_with_context,
    touches_with_context, within_with_context, PreparedGeometryOps,
};
use crate::api::triangulate_coverage_cluster::{
    cluster_dbscan_with_context, cluster_geometry_distance_with_context,
    cluster_geometry_intersects_with_context, constrained_delaunay_triangulation_with_context,
    coverage_clean_with_context, coverage_is_valid_with_context, coverage_simplify_vw_with_context,
    coverage_union_with_context, ClusterInfo, CoverageCleanParams, CoverageValidationResult,
};
use crate::api::valid_simplify::{
    concave_hull_by_length_with_context, concave_hull_of_polygons_with_context,
    concave_hull_with_context, convex_hull_with_context, is_simple_detail_with_context,
    is_simple_with_context, is_valid_detail_with_context, is_valid_reason_with_context,
    is_valid_with_context, make_valid_with_context, minimum_bounding_circle_with_context,
    minimum_clearance_with_context, minimum_rotated_rectangle_with_context,
    polygon_hull_simplify_mode_with_context, polygon_hull_simplify_with_context, simplify,
    topology_preserve_simplify, ConcaveHullOfPolygonsOptions, IsValidOptions, MakeValidParams,
    MinimumBoundingCircleResult, PolygonHullParameterMode, Simplicity, Validity,
};
use crate::core::{BoundaryNodeRule, CoordinateSequence, GeosResult, IntersectionMatrix};
use crate::geom::{AsGeometryRef, Geometry, LineString, Point};

impl GeosContext {
    // ========================================================================
    // Spatial Predicates & DE-9IM
    // ========================================================================

    /// Context-aware `disjoint(a, b)` predicate.
    #[inline]
    pub fn disjoint(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<bool> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        disjoint_with_context(self, &a, &b)
    }

    /// Context-aware `touches(a, b)` predicate.
    #[inline]
    pub fn touches(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<bool> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        touches_with_context(self, &a, &b)
    }

    /// Context-aware `intersects(a, b)` predicate.
    #[inline]
    pub fn intersects(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<bool> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        intersects_with_context(self, &a, &b)
    }

    /// Context-aware `crosses(a, b)` predicate.
    #[inline]
    pub fn crosses(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<bool> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        crosses_with_context(self, &a, &b)
    }

    /// Context-aware `within(a, b)` predicate.
    #[inline]
    pub fn within(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<bool> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        within_with_context(self, &a, &b)
    }

    /// Context-aware `contains(a, b)` predicate.
    #[inline]
    pub fn contains(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<bool> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        contains_with_context(self, &a, &b)
    }

    /// Context-aware `overlaps(a, b)` predicate.
    #[inline]
    pub fn overlaps(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<bool> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        overlaps_with_context(self, &a, &b)
    }

    /// Context-aware `covers(a, b)` predicate.
    #[inline]
    pub fn covers(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<bool> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        covers_with_context(self, &a, &b)
    }

    /// Context-aware `covered_by(a, b)` predicate.
    #[inline]
    pub fn covered_by(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<bool> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        covered_by_with_context(self, &a, &b)
    }

    /// Context-aware topological equality `equals_topo(a, b)` predicate.
    #[inline]
    pub fn equals_topo(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<bool> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        equals_with_context(self, &a, &b)
    }

    /// Context-aware DE-9IM [`IntersectionMatrix`].
    #[inline]
    pub fn relate(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<IntersectionMatrix> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        relate_with_context(self, &a, &b)
    }

    /// Context-aware DE-9IM pattern match.
    #[inline]
    pub fn relate_pattern(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
        pattern: &str,
    ) -> GeosResult<bool> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        relate_pattern_with_context(self, &a, &b, pattern)
    }

    /// Context-aware DE-9IM [`IntersectionMatrix`] under an explicit [`BoundaryNodeRule`].
    #[inline]
    pub fn relate_with_rule(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
        rule: BoundaryNodeRule,
    ) -> GeosResult<IntersectionMatrix> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        relate_boundary_node_rule_with_context(self, &a, &b, rule)
    }

    // ========================================================================
    // Prepared Geometry Predicates
    // ========================================================================

    /// Context-aware prepared `contains(pg, other)`.
    pub fn prepared_contains(
        &self,
        pg: &impl PreparedGeometryOps,
        other: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<bool> {
        let other = other.as_geometry_cow();
        let lg = self.convert_to_line_if_needed(&other)?;
        pg.contains(&lg)
    }

    /// Context-aware prepared `contains_properly(pg, other)`.
    pub fn prepared_contains_properly(
        &self,
        pg: &impl PreparedGeometryOps,
        other: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<bool> {
        let other = other.as_geometry_cow();
        let lg = self.convert_to_line_if_needed(&other)?;
        pg.contains_properly(&lg)
    }

    /// Context-aware prepared `covered_by(pg, other)`.
    pub fn prepared_covered_by(
        &self,
        pg: &impl PreparedGeometryOps,
        other: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<bool> {
        let other = other.as_geometry_cow();
        let lg = self.convert_to_line_if_needed(&other)?;
        pg.covered_by(&lg)
    }

    /// Context-aware prepared `covers(pg, other)`.
    pub fn prepared_covers(
        &self,
        pg: &impl PreparedGeometryOps,
        other: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<bool> {
        let other = other.as_geometry_cow();
        let lg = self.convert_to_line_if_needed(&other)?;
        pg.covers(&lg)
    }

    /// Context-aware prepared `crosses(pg, other)`.
    pub fn prepared_crosses(
        &self,
        pg: &impl PreparedGeometryOps,
        other: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<bool> {
        let other = other.as_geometry_cow();
        let lg = self.convert_to_line_if_needed(&other)?;
        pg.crosses(&lg)
    }

    /// Context-aware prepared `disjoint(pg, other)`.
    pub fn prepared_disjoint(
        &self,
        pg: &impl PreparedGeometryOps,
        other: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<bool> {
        let other = other.as_geometry_cow();
        let lg = self.convert_to_line_if_needed(&other)?;
        pg.disjoint(&lg)
    }

    /// Context-aware prepared `intersects(pg, other)`.
    pub fn prepared_intersects(
        &self,
        pg: &impl PreparedGeometryOps,
        other: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<bool> {
        let other = other.as_geometry_cow();
        let lg = self.convert_to_line_if_needed(&other)?;
        pg.intersects(&lg)
    }

    /// Context-aware prepared `overlaps(pg, other)`.
    pub fn prepared_overlaps(
        &self,
        pg: &impl PreparedGeometryOps,
        other: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<bool> {
        let other = other.as_geometry_cow();
        let lg = self.convert_to_line_if_needed(&other)?;
        pg.overlaps(&lg)
    }

    /// Context-aware prepared `touches(pg, other)`.
    pub fn prepared_touches(
        &self,
        pg: &impl PreparedGeometryOps,
        other: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<bool> {
        let other = other.as_geometry_cow();
        let lg = self.convert_to_line_if_needed(&other)?;
        pg.touches(&lg)
    }

    /// Context-aware prepared `within(pg, other)`.
    pub fn prepared_within(
        &self,
        pg: &impl PreparedGeometryOps,
        other: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<bool> {
        let other = other.as_geometry_cow();
        let lg = self.convert_to_line_if_needed(&other)?;
        pg.within(&lg)
    }

    /// Context-aware prepared DE-9IM `relate(pg, other)`.
    pub fn prepared_relate(
        &self,
        pg: &impl PreparedGeometryOps,
        other: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<IntersectionMatrix> {
        let other = other.as_geometry_cow();
        let lg = self.convert_to_line_if_needed(&other)?;
        pg.relate(&lg)
    }

    /// Context-aware prepared DE-9IM `relate_pattern(pg, other, pattern)`.
    pub fn prepared_relate_pattern(
        &self,
        pg: &impl PreparedGeometryOps,
        other: &(impl AsGeometryRef + ?Sized),
        pattern: &str,
    ) -> GeosResult<bool> {
        let other = other.as_geometry_cow();
        let lg = self.convert_to_line_if_needed(&other)?;
        pg.relate_pattern(&lg, pattern)
    }

    // ========================================================================
    // Buffer & Offset Curves
    // ========================================================================

    /// Context-aware buffer with `width` and `quad_segs`.
    #[inline]
    pub fn buffer(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        width: f64,
        quad_segs: i32,
    ) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        buffer_with_context(self, &geom, width, quad_segs)
    }

    /// Context-aware buffer with explicit cap, join, and mitre-limit styling.
    #[inline]
    pub fn buffer_with_style(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        width: f64,
        quad_segs: i32,
        end_cap_style: EndCapStyle,
        join_style: JoinStyle,
        mitre_limit: f64,
    ) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        buffer_with_style_with_context(
            self,
            &geom,
            width,
            quad_segs,
            end_cap_style,
            join_style,
            mitre_limit,
        )
    }

    /// Context-aware buffer with explicit [`BufferParameters`].
    #[inline]
    pub fn buffer_with_params(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        width: f64,
        params: BufferParameters,
    ) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        buffer_with_params_with_context(self, &geom, width, &params)
    }

    /// Context-aware offset curve.
    #[inline]
    pub fn offset_curve(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        width: f64,
        quad_segs: i32,
        join_style: JoinStyle,
        mitre_limit: f64,
    ) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        offset_curve_with_context(self, &geom, width, quad_segs, join_style, mitre_limit)
    }

    // ========================================================================
    // Overlay, Clipping, Grid & Shared Paths
    // ========================================================================

    /// Context-aware overlay intersection `a ∩ b`.
    pub fn intersection(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<Geometry> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        let la = self.convert_to_line_if_needed(&a)?;
        let lb = self.convert_to_line_if_needed(&b)?;
        let was_linearized = matches!(la, Cow::Owned(_)) || matches!(lb, Cow::Owned(_));
        let mut out = intersection(&la, &lb)?;
        if was_linearized {
            out = self.convert_to_curve_if_needed(out)?;
        }
        out.set_srid(a.srid());
        Ok(out)
    }

    /// Context-aware overlay union `a ∪ b`.
    pub fn union(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<Geometry> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        let la = self.convert_to_line_if_needed(&a)?;
        let lb = self.convert_to_line_if_needed(&b)?;
        let was_linearized = matches!(la, Cow::Owned(_)) || matches!(lb, Cow::Owned(_));
        let mut out = union(&la, &lb)?;
        if was_linearized {
            out = self.convert_to_curve_if_needed(out)?;
        }
        out.set_srid(a.srid());
        Ok(out)
    }

    /// Context-aware overlay difference `a \ b`.
    pub fn difference(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<Geometry> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        let la = self.convert_to_line_if_needed(&a)?;
        let lb = self.convert_to_line_if_needed(&b)?;
        let was_linearized = matches!(la, Cow::Owned(_)) || matches!(lb, Cow::Owned(_));
        let mut out = difference(&la, &lb)?;
        if was_linearized {
            out = self.convert_to_curve_if_needed(out)?;
        }
        out.set_srid(a.srid());
        Ok(out)
    }

    /// Context-aware overlay symmetric difference `(a \ b) ∪ (b \ a)`.
    pub fn sym_difference(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<Geometry> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        let la = self.convert_to_line_if_needed(&a)?;
        let lb = self.convert_to_line_if_needed(&b)?;
        let was_linearized = matches!(la, Cow::Owned(_)) || matches!(lb, Cow::Owned(_));
        let mut out = sym_difference(&la, &lb)?;
        if was_linearized {
            out = self.convert_to_curve_if_needed(out)?;
        }
        out.set_srid(a.srid());
        Ok(out)
    }

    /// Context-aware unary union of all components of `geom`.
    pub fn unary_union(&self, geom: &(impl AsGeometryRef + ?Sized)) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        let input = self.convert_to_line_if_needed(&geom)?;
        let was_linearized = matches!(input, Cow::Owned(_));
        let mut out = unary_union(&input)?;
        if was_linearized {
            out = self.convert_to_curve_if_needed(out)?;
        }
        out.set_srid(geom.srid());
        Ok(out)
    }

    /// Context-aware disjoint-subset union.
    #[inline]
    pub fn disjoint_subset_union(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        disjoint_subset_union_with_context(self, &geom)
    }

    /// Context-aware axis-aligned rectangle clip.
    #[inline]
    pub fn clip_by_rect(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        xmin: f64,
        ymin: f64,
        xmax: f64,
        ymax: f64,
    ) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        clip_by_rect_with_context(self, &geom, xmin, ymin, xmax, ymax)
    }

    /// Context-aware grid subdivision.
    #[allow(clippy::too_many_arguments)]
    #[inline]
    pub fn subdivide_by_grid(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        xmin: f64,
        ymin: f64,
        xmax: f64,
        ymax: f64,
        nx: usize,
        ny: usize,
        include_exterior: bool,
    ) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        subdivide_by_grid_with_context(
            self,
            &geom,
            xmin,
            ymin,
            xmax,
            ymax,
            nx,
            ny,
            include_exterior,
        )
    }

    /// Context-aware grid intersection fractions.
    #[allow(clippy::too_many_arguments)]
    #[inline]
    pub fn grid_intersection_fractions(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        xmin: f64,
        ymin: f64,
        xmax: f64,
        ymax: f64,
        nx: usize,
        ny: usize,
    ) -> GeosResult<Matrix<f32>> {
        let geom = geom.as_geometry_cow();
        grid_intersection_fractions_with_context(self, &geom, xmin, ymin, xmax, ymax, nx, ny)
    }

    /// Context-aware shared paths between two linear geometries.
    #[inline]
    pub fn shared_paths(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<Geometry> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        shared_paths_with_context(self, &a, &b)
    }

    // ========================================================================
    // Distance, Hausdorff, Fréchet & Linear Referencing
    // ========================================================================

    /// Context-aware minimum Euclidean 2D distance between `a` and `b`.
    #[inline]
    pub fn distance(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<f64> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        distance_with_context(self, &a, &b)
    }

    /// Context-aware test whether `distance(a, b) <= dist`.
    #[inline]
    pub fn distance_within(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
        dist: f64,
    ) -> GeosResult<bool> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        distance_within_with_context(self, &a, &b, dist)
    }

    /// Context-aware indexed facet distance between `a` and `b`.
    #[inline]
    pub fn distance_indexed(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<f64> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        distance_indexed_with_context(self, &a, &b)
    }

    /// Context-aware closest pair of coordinates between `a` and `b`.
    #[inline]
    pub fn nearest_points(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<Option<CoordinateSequence>> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        nearest_points_with_context(self, &a, &b)
    }

    /// Context-aware discrete Hausdorff distance between `a` and `b`.
    #[inline]
    pub fn hausdorff_distance(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<f64> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        hausdorff_distance_with_context(self, &a, &b)
    }

    /// Context-aware densified discrete Hausdorff distance between `a` and `b`.
    #[inline]
    pub fn hausdorff_distance_densify(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
        densify_frac: f64,
    ) -> GeosResult<f64> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        hausdorff_distance_densify_with_context(self, &a, &b, densify_frac)
    }

    /// Context-aware discrete Hausdorff distance with witness points.
    #[inline]
    pub fn hausdorff_distance_with_points(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<HausdorffDistanceResult> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        hausdorff_distance_with_points_with_context(self, &a, &b)
    }

    /// Context-aware densified discrete Hausdorff distance with witness points.
    #[inline]
    pub fn hausdorff_distance_densify_with_points(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
        densify_frac: f64,
    ) -> GeosResult<HausdorffDistanceResult> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        hausdorff_distance_densify_with_points_with_context(self, &a, &b, densify_frac)
    }

    /// Context-aware discrete Fréchet distance between `a` and `b`.
    #[inline]
    pub fn frechet_distance(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<f64> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        frechet_distance_with_context(self, &a, &b)
    }

    /// Context-aware densified discrete Fréchet distance between `a` and `b`.
    #[inline]
    pub fn frechet_distance_densify(
        &self,
        a: &(impl AsGeometryRef + ?Sized),
        b: &(impl AsGeometryRef + ?Sized),
        densify_frac: f64,
    ) -> GeosResult<f64> {
        let a = a.as_geometry_cow();
        let b = b.as_geometry_cow();
        frechet_distance_densify_with_context(self, &a, &b, densify_frac)
    }

    /// Context-aware distance along `line` to the closest point to `point`.
    #[inline]
    pub fn project(
        &self,
        line: &(impl AsGeometryRef + ?Sized),
        point: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<f64> {
        let line = line.as_geometry_cow();
        let point = point.as_geometry_cow();
        project_with_context(self, &line, &point)
    }

    /// Context-aware normalized distance along `line` in `[0.0, 1.0]` to the closest point to `point`.
    #[inline]
    pub fn project_normalized(
        &self,
        line: &(impl AsGeometryRef + ?Sized),
        point: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<f64> {
        let line = line.as_geometry_cow();
        let point = point.as_geometry_cow();
        project_normalized_with_context(self, &line, &point)
    }

    /// Context-aware point interpolation along `line` at `distance`.
    #[inline]
    pub fn interpolate(
        &self,
        line: &(impl AsGeometryRef + ?Sized),
        distance: f64,
    ) -> GeosResult<Point> {
        let line = line.as_geometry_cow();
        let input = self.convert_to_line_if_needed(&line)?;
        let mut pt = interpolate_point(&input, distance)?;
        pt.set_srid(line.srid());
        Ok(pt)
    }

    /// Context-aware point interpolation along `line` at normalized `proportion`.
    #[inline]
    pub fn interpolate_normalized(
        &self,
        line: &(impl AsGeometryRef + ?Sized),
        proportion: f64,
    ) -> GeosResult<Point> {
        let line = line.as_geometry_cow();
        let input = self.convert_to_line_if_needed(&line)?;
        let mut pt = interpolate_normalized_point(&input, proportion)?;
        pt.set_srid(line.srid());
        Ok(pt)
    }

    /// Context-aware line substring between normalized fractions `[start_fraction, end_fraction]`.
    #[inline]
    pub fn line_substring(
        &self,
        line: &(impl AsGeometryRef + ?Sized),
        start_fraction: f64,
        end_fraction: f64,
    ) -> GeosResult<Geometry> {
        let line = line.as_geometry_cow();
        line_substring_with_context(self, &line, start_fraction, end_fraction)
    }

    // ========================================================================
    // Boundary, Centroid & Interior Point
    // ========================================================================

    /// Context-aware topological boundary under the default OGC SFS (Mod-2) rule, preserving SRID.
    pub fn boundary(&self, geom: &(impl AsGeometryRef + ?Sized)) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        let input = self.convert_to_line_if_needed(&geom)?;
        let was_linearized = matches!(input, Cow::Owned(_));
        let mut out = BoundaryOp::get_boundary_default(&input)?;
        if was_linearized {
            out = self.convert_to_curve_if_needed(out)?;
        }
        out.set_srid(geom.srid());
        Ok(out)
    }

    /// Context-aware topological boundary under an explicit [`BoundaryNodeRule`], preserving SRID.
    pub fn boundary_with_rule(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        rule: BoundaryNodeRule,
    ) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        let input = self.convert_to_line_if_needed(&geom)?;
        let was_linearized = matches!(input, Cow::Owned(_));
        let mut out = BoundaryOp::get_boundary_with_rule(&input, rule)?;
        if was_linearized {
            out = self.convert_to_curve_if_needed(out)?;
        }
        out.set_srid(geom.srid());
        Ok(out)
    }

    /// Context-aware centroid [`Point`] of `geom`, preserving SRID.
    pub fn centroid(&self, geom: &(impl AsGeometryRef + ?Sized)) -> GeosResult<Point> {
        let geom = geom.as_geometry_cow();
        let srid = geom.srid();
        let input = self.convert_to_line_if_needed(&geom)?;
        let mut pt = Centroid::geometry_centroid_point(&input)?;
        pt.set_srid(srid);
        Ok(pt)
    }

    /// Context-aware point guaranteed to lie on the surface/interior of `geom`, preserving SRID.
    pub fn point_on_surface(&self, geom: &(impl AsGeometryRef + ?Sized)) -> GeosResult<Point> {
        let geom = geom.as_geometry_cow();
        let srid = geom.srid();
        let input = self.convert_to_line_if_needed(&geom)?;
        let mut pt = InteriorPoint::get_interior_point(&input)?;
        pt.set_srid(srid);
        Ok(pt)
    }

    // ========================================================================
    // Validation, Simplicity, Repair, Simplification, Hulls & Enclosing Shapes
    // ========================================================================

    /// Context-aware OGC validity check.
    #[inline]
    pub fn is_valid(&self, geom: &(impl AsGeometryRef + ?Sized)) -> GeosResult<bool> {
        let geom = geom.as_geometry_cow();
        is_valid_with_context(self, &geom)
    }

    /// Context-aware OGC validity reason string.
    #[inline]
    pub fn is_valid_reason(&self, geom: &(impl AsGeometryRef + ?Sized)) -> GeosResult<String> {
        let geom = geom.as_geometry_cow();
        is_valid_reason_with_context(self, &geom)
    }

    /// Context-aware typed OGC validity check with default [`IsValidOptions`].
    #[inline]
    pub fn validity(&self, geom: &(impl AsGeometryRef + ?Sized)) -> GeosResult<Validity> {
        self.validity_with_options(geom, IsValidOptions::default())
    }

    /// Context-aware typed OGC validity check with explicit [`IsValidOptions`].
    #[inline]
    pub fn validity_with_options(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        options: IsValidOptions,
    ) -> GeosResult<Validity> {
        let geom = geom.as_geometry_cow();
        let detail = is_valid_detail_with_context(
            self,
            &geom,
            options.allow_self_touching_ring_forming_hole,
        )?;
        Ok(if detail.valid {
            Validity::Valid
        } else {
            Validity::Invalid {
                reason: detail.reason.unwrap_or_default(),
                location: detail.location.and_then(|g| g.into_point().ok()),
            }
        })
    }

    /// Context-aware OGC simplicity check.
    #[inline]
    pub fn is_simple(&self, geom: &(impl AsGeometryRef + ?Sized)) -> GeosResult<bool> {
        let geom = geom.as_geometry_cow();
        is_simple_with_context(self, &geom)
    }

    /// Context-aware typed OGC simplicity check.
    #[inline]
    pub fn simplicity(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        find_all: bool,
    ) -> GeosResult<Simplicity> {
        let geom = geom.as_geometry_cow();
        let detail = is_simple_detail_with_context(self, &geom, find_all)?;
        Ok(if detail.simple {
            Simplicity::Simple
        } else {
            Simplicity::NonSimple {
                location: detail.location,
            }
        })
    }

    /// Context-aware geometry repair with default [`MakeValidParams`].
    #[inline]
    pub fn make_valid(&self, geom: &(impl AsGeometryRef + ?Sized)) -> GeosResult<Geometry> {
        self.make_valid_with_params(geom, MakeValidParams::default())
    }

    /// Context-aware geometry repair with explicit [`MakeValidParams`].
    #[inline]
    pub fn make_valid_with_params(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        params: MakeValidParams,
    ) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        make_valid_with_context(self, &geom, params)
    }

    /// Context-aware Douglas-Peucker simplification.
    pub fn simplify(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        tolerance: f64,
    ) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        let input = self.convert_to_line_if_needed(&geom)?;
        let was_linearized = matches!(input, Cow::Owned(_));
        let mut out = simplify(&input, tolerance)?;
        if was_linearized {
            out = self.convert_to_curve_if_needed(out)?;
        }
        out.set_srid(geom.srid());
        Ok(out)
    }

    /// Context-aware topology-preserving simplification.
    pub fn topology_preserve_simplify(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        tolerance: f64,
    ) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        let input = self.convert_to_line_if_needed(&geom)?;
        let was_linearized = matches!(input, Cow::Owned(_));
        let mut out = topology_preserve_simplify(&input, tolerance)?;
        if was_linearized {
            out = self.convert_to_curve_if_needed(out)?;
        }
        out.set_srid(geom.srid());
        Ok(out)
    }

    /// Context-aware topology-preserving polygon hull simplification.
    #[inline]
    pub fn polygon_hull_simplify(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        is_outer: bool,
        vertex_num_fraction: f64,
    ) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        polygon_hull_simplify_with_context(self, &geom, is_outer, vertex_num_fraction)
    }

    /// Context-aware polygon hull simplification with explicit [`PolygonHullParameterMode`].
    #[inline]
    pub fn polygon_hull_simplify_mode(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        is_outer: bool,
        mode: PolygonHullParameterMode,
        parameter: f64,
    ) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        polygon_hull_simplify_mode_with_context(self, &geom, is_outer, mode, parameter)
    }

    /// Context-aware convex hull.
    #[inline]
    pub fn convex_hull(&self, geom: &(impl AsGeometryRef + ?Sized)) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        convex_hull_with_context(self, &geom)
    }

    /// Context-aware concave hull by edge-length ratio.
    #[inline]
    pub fn concave_hull(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        ratio: f64,
        allow_holes: bool,
    ) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        concave_hull_with_context(self, &geom, ratio, allow_holes)
    }

    /// Context-aware concave hull by maximum edge length.
    #[inline]
    pub fn concave_hull_by_length(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        length: f64,
        allow_holes: bool,
    ) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        concave_hull_by_length_with_context(self, &geom, length, allow_holes)
    }

    /// Context-aware concave hull of polygons with [`ConcaveHullOfPolygonsOptions`].
    #[inline]
    pub fn concave_hull_of_polygons(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        options: ConcaveHullOfPolygonsOptions,
    ) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        concave_hull_of_polygons_with_context(
            self,
            &geom,
            options.length_ratio,
            options.tight,
            options.allow_holes,
        )
    }

    /// Context-aware minimum-area bounding rectangle.
    #[inline]
    pub fn minimum_rotated_rectangle(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        minimum_rotated_rectangle_with_context(self, &geom)
    }

    /// Context-aware minimum bounding circle.
    #[inline]
    pub fn minimum_bounding_circle(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<MinimumBoundingCircleResult> {
        let geom = geom.as_geometry_cow();
        minimum_bounding_circle_with_context(self, &geom)
    }

    /// Context-aware minimum width [`LineString`].
    pub fn minimum_width(&self, geom: &(impl AsGeometryRef + ?Sized)) -> GeosResult<LineString> {
        let geom = geom.as_geometry_cow();
        let input = self.convert_to_line_if_needed(&geom)?;
        let mut ls = MinimumDiameter::get_minimum_diameter_of(&input)?;
        ls.set_srid(geom.srid());
        Ok(ls)
    }

    /// Context-aware maximum inscribed circle radius [`LineString`].
    pub fn maximum_inscribed_circle(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        tolerance: f64,
    ) -> GeosResult<LineString> {
        let geom = geom.as_geometry_cow();
        let input = self.convert_to_line_if_needed(&geom)?;
        let mut ls = MaximumInscribedCircle::get_radius_line_of(&input, tolerance)?;
        ls.set_srid(geom.srid());
        Ok(ls)
    }

    /// Context-aware largest empty circle radius [`LineString`].
    pub fn largest_empty_circle(
        &self,
        obstacles: &(impl AsGeometryRef + ?Sized),
        boundary: Option<&Geometry>,
        tolerance: f64,
    ) -> GeosResult<LineString> {
        let obstacles = obstacles.as_geometry_cow();
        let obs = self.convert_to_line_if_needed(&obstacles)?;
        let bnd = match boundary {
            Some(b) => Some(self.convert_to_line_if_needed(b)?),
            None => None,
        };
        let mut ls =
            LargestEmptyCircle::get_radius_line_with_boundary(&obs, bnd.as_deref(), tolerance)?;
        ls.set_srid(obstacles.srid());
        Ok(ls)
    }

    /// Context-aware minimum clearance distance.
    #[inline]
    pub fn minimum_clearance(&self, geom: &(impl AsGeometryRef + ?Sized)) -> GeosResult<f64> {
        let geom = geom.as_geometry_cow();
        minimum_clearance_with_context(self, &geom)
    }

    /// Context-aware minimum clearance witness [`LineString`].
    pub fn minimum_clearance_line(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<LineString> {
        let geom = geom.as_geometry_cow();
        let input = self.convert_to_line_if_needed(&geom)?;
        let mut ls = MinimumClearance::line(&input)?;
        ls.set_srid(geom.srid());
        Ok(ls)
    }

    // ========================================================================
    // Triangulation, Coverages & Clustering
    // ========================================================================

    /// Context-aware constrained Delaunay triangulation.
    #[inline]
    pub fn constrained_delaunay_triangulation(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        constrained_delaunay_triangulation_with_context(self, &geom)
    }

    /// Context-aware polygonal coverage validation.
    #[inline]
    pub fn coverage_is_valid(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        gap_width: f64,
    ) -> GeosResult<CoverageValidationResult> {
        let geom = geom.as_geometry_cow();
        coverage_is_valid_with_context(self, &geom, gap_width)
    }

    /// Context-aware polygonal coverage union.
    #[inline]
    pub fn coverage_union(&self, geom: &(impl AsGeometryRef + ?Sized)) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        coverage_union_with_context(self, &geom)
    }

    /// Context-aware Visvalingam-Whyatt polygonal coverage simplification.
    #[inline]
    pub fn coverage_simplify_vw(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        tolerance: f64,
        preserve_boundary: bool,
    ) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        coverage_simplify_vw_with_context(self, &geom, tolerance, preserve_boundary)
    }

    /// Context-aware polygonal coverage cleaning with default [`CoverageCleanParams`].
    #[inline]
    pub fn coverage_clean(&self, geom: &(impl AsGeometryRef + ?Sized)) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        coverage_clean_with_context(self, &geom, None)
    }

    /// Context-aware polygonal coverage cleaning with explicit [`CoverageCleanParams`].
    #[inline]
    pub fn coverage_clean_with_params(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        params: CoverageCleanParams,
    ) -> GeosResult<Geometry> {
        let geom = geom.as_geometry_cow();
        coverage_clean_with_context(self, &geom, Some(&params))
    }

    /// Context-aware DBSCAN clustering.
    #[inline]
    pub fn cluster_dbscan(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        eps: f64,
        min_points: usize,
    ) -> GeosResult<ClusterInfo> {
        let geom = geom.as_geometry_cow();
        cluster_dbscan_with_context(self, &geom, eps, min_points)
    }

    /// Context-aware intersection-based clustering.
    #[inline]
    pub fn cluster_geometry_intersects(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
    ) -> GeosResult<ClusterInfo> {
        let geom = geom.as_geometry_cow();
        cluster_geometry_intersects_with_context(self, &geom)
    }

    /// Context-aware distance-based clustering.
    #[inline]
    pub fn cluster_geometry_distance(
        &self,
        geom: &(impl AsGeometryRef + ?Sized),
        tolerance: f64,
    ) -> GeosResult<ClusterInfo> {
        let geom = geom.as_geometry_cow();
        cluster_geometry_distance_with_context(self, &geom, tolerance)
    }
}
