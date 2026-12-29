//! Triangulation (`Delaunay`, `ConstrainedDelaunay`, `Voronoi`), polygonal coverage
//! operations (`CoverageIsValid`, `CoverageUnion`, `CoverageSimplifyVW`, `CoverageEdges`,
//! `CoverageClean`), spatial clustering (`DBSCAN`, `Geometry/Envelope Intersects & Distance`),
//! and safe `STRtree` handle API (`StrTree<T>`).
//!
//! Mirrors the corresponding C-API (`capi/geos_ts_c.cpp`) operations in 100% safe,
//! stateless Rust with `Result` error handling and zero raw pointers.

use std::borrow::Cow;

use crate::algorithm::DistanceOp;
use crate::core::{Envelope, GeosError, GeosResult};
use crate::geom::Geometry;
use crate::index::{FnItemDistance, FnTryItemDistance, TemplateSTRtree};

pub use crate::ops::{
    AbstractClusterFinder, Clusters, CoverageCleanParams, CoverageCleaner, CoverageEdgeType,
    CoverageEdges, CoverageSimplifier, CoverageUnion, CoverageValidator, DBSCANClusterFinder,
    EnvelopeDistanceClusterFinder, EnvelopeIntersectsClusterFinder, GeometryDistanceClusterFinder,
    GeometryIntersectsClusterFinder, OverlapMergeStrategy, CLUSTER_NONE,
};
pub use crate::triangulate::{
    ConstrainedDelaunayTriangulator, DelaunayTriangulationBuilder, VoronoiDiagramBuilder,
};

use crate::api::context::GeosContext;

// ============================================================================
// Triangulation (Delaunay, Constrained Delaunay, Voronoi)
// ============================================================================

/// Voronoi diagram flag requesting edges (`MultiLineString`) instead of polygon cells
/// (`GEOS_VORONOI_ONLY_EDGES = 1`).
pub const GEOS_VORONOI_ONLY_EDGES: u32 = 1;

/// Voronoi diagram flag requesting cells ordered to match input vertices
/// (`GEOS_VORONOI_PRESERVE_ORDER = 2`).
pub const GEOS_VORONOI_PRESERVE_ORDER: u32 = 2;

/// Configuration options for [`voronoi_diagram_with_options`].
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct VoronoiOptions {
    /// Snapping tolerance (`0.0` disables snapping).
    pub tolerance: f64,
    /// If `true`, return deduplicated diagram edges (`MultiLineString`) instead of cells.
    pub only_edges: bool,
    /// If `true`, preserve input site ordering (fails if duplicate or collapsed sites exist).
    pub preserve_order: bool,
}

impl VoronoiOptions {
    /// Creates default Voronoi options (`tolerance = 0.0`, `only_edges = false`,
    /// `preserve_order = false`).
    #[inline]
    pub const fn new() -> Self {
        Self {
            tolerance: 0.0,
            only_edges: false,
            preserve_order: false,
        }
    }

    /// Creates [`VoronoiOptions`] from C-API `tolerance` and bitmask `flags`.
    #[inline]
    pub const fn from_flags(tolerance: f64, flags: u32) -> Self {
        Self {
            tolerance,
            only_edges: (flags & GEOS_VORONOI_ONLY_EDGES) != 0,
            preserve_order: (flags & GEOS_VORONOI_PRESERVE_ORDER) != 0,
        }
    }
}

/// Computes the Delaunay triangulation of all vertices in `geom`
/// (`GEOSDelaunayTriangulation_r`), returning either a `MultiLineString` of edges
/// (`only_edges == true`) or a `GeometryCollection` of triangle `Polygon`s
/// (`only_edges == false`), preserving input SRID.
pub fn delaunay_triangulation(
    geom: &Geometry,
    tolerance: f64,
    only_edges: bool,
) -> GeosResult<Geometry> {
    let mut builder = DelaunayTriangulationBuilder::new();
    builder.set_tolerance(tolerance);
    builder.set_sites(geom);

    let factory = geom.factory();
    let mut out: Geometry = if only_edges {
        builder.get_edges(&factory)?.into()
    } else {
        builder.get_triangles(&factory)?.into()
    };
    out.set_srid(geom.srid());
    Ok(out)
}

/// Computes the Constrained Delaunay Triangulation (CDT) of a polygonal geometry
/// (`GEOSConstrainedDelaunayTriangulation_r`), preserving input SRID.
pub fn constrained_delaunay_triangulation(geom: &Geometry) -> GeosResult<Geometry> {
    let mut out = ConstrainedDelaunayTriangulator::triangulate(geom)?;
    out.set_srid(geom.srid());
    Ok(out)
}

/// Context-aware variant of [`constrained_delaunay_triangulation`]
/// (`GEOSConstrainedDelaunayTriangulation_r`).
pub fn constrained_delaunay_triangulation_with_context(
    ctx: &GeosContext,
    geom: &Geometry,
) -> GeosResult<Geometry> {
    let input = ctx.convert_to_line_if_needed(geom)?;
    let mut out = ConstrainedDelaunayTriangulator::triangulate(&input)?;
    out.set_srid(geom.srid());
    Ok(out)
}

/// Computes the Voronoi diagram of all vertices in `geom`, optionally clipped to the
/// envelope of `env` (`GEOSVoronoiDiagram_r`), preserving input SRID.
pub fn voronoi_diagram(
    geom: &Geometry,
    env: Option<&Geometry>,
    tolerance: f64,
    only_edges: bool,
    preserve_order: bool,
) -> GeosResult<Geometry> {
    voronoi_diagram_with_options(
        geom,
        env,
        VoronoiOptions {
            tolerance,
            only_edges,
            preserve_order,
        },
    )
}

/// C-API bitmask flag variant of [`voronoi_diagram`] (`GEOSVoronoiDiagram_r`).
#[inline]
pub fn voronoi_diagram_flags(
    geom: &Geometry,
    env: Option<&Geometry>,
    tolerance: f64,
    flags: u32,
) -> GeosResult<Geometry> {
    voronoi_diagram_with_options(geom, env, VoronoiOptions::from_flags(tolerance, flags))
}

/// Options-struct variant of [`voronoi_diagram`].
pub fn voronoi_diagram_with_options(
    geom: &Geometry,
    env: Option<&Geometry>,
    options: VoronoiOptions,
) -> GeosResult<Geometry> {
    let mut builder = VoronoiDiagramBuilder::new();
    builder.set_sites(geom);
    builder.set_tolerance(options.tolerance);
    builder.set_ordered(options.preserve_order);
    if let Some(clip_geom) = env {
        builder.set_clip_envelope(Some(*clip_geom.envelope_internal()));
    }

    let factory = geom.factory();
    let mut out: Geometry = if options.only_edges {
        builder.get_diagram_edges(&factory)?.into()
    } else {
        builder.get_diagram(&factory)?.into()
    };
    out.set_srid(geom.srid());
    Ok(out)
}

// ============================================================================
// Polygonal Coverage Operations
// ============================================================================

/// Result of [`coverage_is_valid`] matching `GEOSCoverageIsValid_r`.
#[derive(Debug, Clone)]
pub struct CoverageValidationResult {
    /// `true` if the polygonal coverage is valid.
    pub valid: bool,
    /// `GeometryCollection` of the same length as the input coverage containing invalid
    /// boundary edge geometries per element (or `LINESTRING EMPTY` for valid elements).
    pub invalid_edges: Geometry,
}

/// Validates a polygonal coverage collection (`GEOSCoverageIsValid_r`).
///
/// Expects a collection geometry (`GeometryCollection` or `MultiPolygon`).
pub fn coverage_is_valid(input: &Geometry, gap_width: f64) -> GeosResult<CoverageValidationResult> {
    let (valid, invalid_edges) = CoverageValidator::validate_collection(input, gap_width)?;
    Ok(CoverageValidationResult {
        valid,
        invalid_edges,
    })
}

/// Context-aware variant of [`coverage_is_valid`] (`GEOSCoverageIsValid_r`).
pub fn coverage_is_valid_with_context(
    ctx: &GeosContext,
    input: &Geometry,
    gap_width: f64,
) -> GeosResult<CoverageValidationResult> {
    let linearized = ctx.convert_to_line_if_needed(input)?;
    coverage_is_valid(&linearized, gap_width)
}

/// Performs fast union of a valid polygonal coverage (`GEOSCoverageUnion_r`),
/// preserving input SRID.
#[inline]
pub fn coverage_union(input: &Geometry) -> GeosResult<Geometry> {
    CoverageUnion::union_geometry(input)
}

/// Context-aware variant of [`coverage_union`] (`GEOSCoverageUnion_r`), mirroring
/// C-API `convertCurvesAndExecute`.
pub fn coverage_union_with_context(ctx: &GeosContext, input: &Geometry) -> GeosResult<Geometry> {
    let linearized = ctx.convert_to_line_if_needed(input)?;
    let was_linearized = matches!(linearized, Cow::Owned(_));
    let mut out = CoverageUnion::union_geometry(&linearized)?;
    if was_linearized {
        out = ctx.convert_to_curve_if_needed(out)?;
    }
    out.set_srid(input.srid());
    Ok(out)
}

/// Simplifies a polygonal coverage using topology-preserving Visvalingam-Whyatt
/// (`GEOSCoverageSimplifyVW_r`), preserving input SRID.
#[inline]
pub fn coverage_simplify_vw(
    input: &Geometry,
    tolerance: f64,
    preserve_boundary: bool,
) -> GeosResult<Geometry> {
    CoverageSimplifier::simplify_collection(input, tolerance, preserve_boundary)
}

/// C-API integer-flag variant of [`coverage_simplify_vw`] (`0` = simplify all,
/// `1` = preserve outer boundary).
#[inline]
pub fn coverage_simplify_vw_i32(
    input: &Geometry,
    tolerance: f64,
    preserve_boundary: i32,
) -> GeosResult<Geometry> {
    CoverageSimplifier::simplify_collection_i32(input, tolerance, preserve_boundary)
}

/// Context-aware variant of [`coverage_simplify_vw`] (`GEOSCoverageSimplifyVW_r`).
pub fn coverage_simplify_vw_with_context(
    ctx: &GeosContext,
    input: &Geometry,
    tolerance: f64,
    preserve_boundary: bool,
) -> GeosResult<Geometry> {
    let linearized = ctx.convert_to_line_if_needed(input)?;
    let was_linearized = matches!(linearized, Cow::Owned(_));
    let mut out =
        CoverageSimplifier::simplify_collection(&linearized, tolerance, preserve_boundary)?;
    if was_linearized {
        out = ctx.convert_to_curve_if_needed(out)?;
    }
    out.set_srid(input.srid());
    Ok(out)
}

/// Extracts edges from a polygonal coverage according to [`CoverageEdgeType`]
/// (`GEOSCoverageEdges_r`).
#[inline]
pub fn coverage_edges(input: &Geometry, edge_type: CoverageEdgeType) -> GeosResult<Geometry> {
    CoverageEdges::get_edges(input, edge_type)
}

/// C-API integer edge-type variant of [`coverage_edges`] (`0` = All, `1` = Exterior,
/// `2` = Interior).
#[inline]
pub fn coverage_edges_i32(input: &Geometry, edge_type: i32) -> GeosResult<Geometry> {
    CoverageEdges::get_edges_i32(input, edge_type)
}

/// Cleans a polygonal coverage with default [`CoverageCleanParams`] (`GEOSCoverageClean_r`),
/// preserving input SRID.
#[inline]
pub fn coverage_clean(input: &Geometry) -> GeosResult<Geometry> {
    CoverageCleaner::clean_collection(input, None)
}

/// Cleans a polygonal coverage with explicit [`CoverageCleanParams`]
/// (`GEOSCoverageCleanWithParams_r`), preserving input SRID.
#[inline]
pub fn coverage_clean_with_params(
    input: &Geometry,
    params: &CoverageCleanParams,
) -> GeosResult<Geometry> {
    CoverageCleaner::clean_collection(input, Some(params))
}

/// Context-aware variant of [`coverage_clean_with_params`] (`GEOSCoverageCleanWithParams_r`).
pub fn coverage_clean_with_context(
    ctx: &GeosContext,
    input: &Geometry,
    params: Option<&CoverageCleanParams>,
) -> GeosResult<Geometry> {
    let linearized = ctx.convert_to_line_if_needed(input)?;
    let was_linearized = matches!(linearized, Cow::Owned(_));
    let mut out = CoverageCleaner::clean_collection(&linearized, params)?;
    if was_linearized {
        out = ctx.convert_to_curve_if_needed(out)?;
    }
    out.set_srid(input.srid());
    Ok(out)
}

// ============================================================================
// Spatial Clustering (DBSCAN, Geometry/Envelope Intersects & Distance)
// ============================================================================

/// Safe cluster partition handle mirroring `GEOSClusterInfo` (`GEOSClusterInfo_*`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ClusterInfo {
    clusters: Clusters,
}

impl ClusterInfo {
    /// Wraps a [`Clusters`] partition into a [`ClusterInfo`].
    #[inline]
    pub const fn new(clusters: Clusters) -> Self {
        Self { clusters }
    }

    /// Returns the total number of clusters (`GEOSClusterInfo_getNumClusters_r`).
    #[inline]
    pub fn num_clusters(&self) -> usize {
        self.clusters.num_clusters()
    }

    /// Returns the total number of input geometries that were clustered.
    #[inline]
    pub const fn num_inputs(&self) -> usize {
        self.clusters.num_elems()
    }

    /// Returns the number of input elements in cluster `cluster_index`
    /// (`GEOSClusterInfo_getClusterSize_r`), or [`GeosError::IllegalArgument`] if out of range.
    pub fn cluster_size(&self, cluster_index: usize) -> GeosResult<usize> {
        self.inputs_for_cluster(cluster_index).map(<[usize]>::len)
    }

    /// Returns the slice of input element indices belonging to cluster `cluster_index`
    /// (`GEOSClusterInfo_getInputsForClusterN_r`), or [`GeosError::IllegalArgument`] if out
    /// of range.
    pub fn inputs_for_cluster(&self, cluster_index: usize) -> GeosResult<&[usize]> {
        self.clusters.get_cluster(cluster_index).ok_or_else(|| {
            GeosError::illegal_argument(format!(
                "Cluster index {cluster_index} out of bounds (num_clusters = {})",
                self.clusters.num_clusters()
            ))
        })
    }

    /// Returns per-input cluster assignments as `Option<usize>` (`None` for unclustered /
    /// DBSCAN noise elements), safe-Rust counterpart of `GEOSClusterInfo_getClustersForInputs_r`.
    pub fn clusters_for_inputs(&self) -> Vec<Option<usize>> {
        self.clusters
            .cluster_ids()
            .into_iter()
            .map(|id| if id == CLUSTER_NONE { None } else { Some(id) })
            .collect()
    }

    /// Returns per-input cluster assignments using [`CLUSTER_NONE`] for unclustered elements,
    /// matching raw `GEOSClusterInfo_getClustersForInputs_r`.
    #[inline]
    pub fn clusters_for_inputs_raw(&self) -> Vec<usize> {
        self.clusters.cluster_ids()
    }

    /// Returns all clusters as owned vectors of input element indices in cluster ID order.
    pub fn cluster_groups(&self) -> Vec<Vec<usize>> {
        self.clusters.iter().map(<[usize]>::to_vec).collect()
    }

    /// Returns a reference to the underlying [`Clusters`] partition.
    #[inline]
    pub const fn as_clusters(&self) -> &Clusters {
        &self.clusters
    }

    /// Consumes this wrapper and returns the underlying [`Clusters`] partition.
    #[inline]
    pub fn into_clusters(self) -> Clusters {
        self.clusters
    }
}

impl From<Clusters> for ClusterInfo {
    #[inline]
    fn from(clusters: Clusters) -> Self {
        Self::new(clusters)
    }
}

/// Clusters the sub-geometries of `geom` using DBSCAN (`GEOSClusterDBSCAN_r`).
pub fn cluster_dbscan(geom: &Geometry, eps: f64, min_points: usize) -> GeosResult<ClusterInfo> {
    let finder = DBSCANClusterFinder::new(eps, min_points);
    Ok(ClusterInfo::new(finder.cluster_geometry(geom)?))
}

/// Slice variant of [`cluster_dbscan`] clustering a slice of geometries directly.
pub fn cluster_dbscan_slice(
    geoms: &[Geometry],
    eps: f64,
    min_points: usize,
) -> GeosResult<ClusterInfo> {
    let finder = DBSCANClusterFinder::new(eps, min_points);
    Ok(ClusterInfo::new(finder.cluster_slice(geoms)?))
}

/// Context-aware variant of [`cluster_dbscan`] (`GEOSClusterDBSCAN_r`).
pub fn cluster_dbscan_with_context(
    ctx: &GeosContext,
    geom: &Geometry,
    eps: f64,
    min_points: usize,
) -> GeosResult<ClusterInfo> {
    let input = ctx.convert_to_line_if_needed(geom)?;
    cluster_dbscan(&input, eps, min_points)
}

/// Clusters the sub-geometries of `geom` whose geometries intersect
/// (`GEOSClusterGeometryIntersects_r`).
pub fn cluster_geometry_intersects(geom: &Geometry) -> GeosResult<ClusterInfo> {
    let finder = GeometryIntersectsClusterFinder;
    Ok(ClusterInfo::new(finder.cluster_geometry(geom)?))
}

/// Slice variant of [`cluster_geometry_intersects`].
pub fn cluster_geometry_intersects_slice(geoms: &[Geometry]) -> GeosResult<ClusterInfo> {
    let finder = GeometryIntersectsClusterFinder;
    Ok(ClusterInfo::new(finder.cluster_slice(geoms)?))
}

/// Context-aware variant of [`cluster_geometry_intersects`] (`GEOSClusterGeometryIntersects_r`).
pub fn cluster_geometry_intersects_with_context(
    ctx: &GeosContext,
    geom: &Geometry,
) -> GeosResult<ClusterInfo> {
    let input = ctx.convert_to_line_if_needed(geom)?;
    cluster_geometry_intersects(&input)
}

/// Clusters the sub-geometries of `geom` within Euclidean geometry distance `<= distance`
/// (`GEOSClusterGeometryDistance_r`).
pub fn cluster_geometry_distance(geom: &Geometry, distance: f64) -> GeosResult<ClusterInfo> {
    let finder = GeometryDistanceClusterFinder::new(distance);
    Ok(ClusterInfo::new(finder.cluster_geometry(geom)?))
}

/// Slice variant of [`cluster_geometry_distance`].
pub fn cluster_geometry_distance_slice(
    geoms: &[Geometry],
    distance: f64,
) -> GeosResult<ClusterInfo> {
    let finder = GeometryDistanceClusterFinder::new(distance);
    Ok(ClusterInfo::new(finder.cluster_slice(geoms)?))
}

/// Context-aware variant of [`cluster_geometry_distance`] (`GEOSClusterGeometryDistance_r`).
pub fn cluster_geometry_distance_with_context(
    ctx: &GeosContext,
    geom: &Geometry,
    distance: f64,
) -> GeosResult<ClusterInfo> {
    let input = ctx.convert_to_line_if_needed(geom)?;
    cluster_geometry_distance(&input, distance)
}

/// Clusters the sub-geometries of `geom` whose bounding envelopes intersect
/// (`GEOSClusterEnvelopeIntersects_r`).
pub fn cluster_envelope_intersects(geom: &Geometry) -> GeosResult<ClusterInfo> {
    let finder = EnvelopeIntersectsClusterFinder;
    Ok(ClusterInfo::new(finder.cluster_geometry(geom)?))
}

/// Slice variant of [`cluster_envelope_intersects`].
pub fn cluster_envelope_intersects_slice(geoms: &[Geometry]) -> GeosResult<ClusterInfo> {
    let finder = EnvelopeIntersectsClusterFinder;
    Ok(ClusterInfo::new(finder.cluster_slice(geoms)?))
}

/// Clusters the sub-geometries of `geom` whose bounding envelopes lie within distance
/// `<= distance` (`GEOSClusterEnvelopeDistance_r`).
pub fn cluster_envelope_distance(geom: &Geometry, distance: f64) -> GeosResult<ClusterInfo> {
    let finder = EnvelopeDistanceClusterFinder::new(distance);
    Ok(ClusterInfo::new(finder.cluster_geometry(geom)?))
}

/// Slice variant of [`cluster_envelope_distance`].
pub fn cluster_envelope_distance_slice(
    geoms: &[Geometry],
    distance: f64,
) -> GeosResult<ClusterInfo> {
    let finder = EnvelopeDistanceClusterFinder::new(distance);
    Ok(ClusterInfo::new(finder.cluster_slice(geoms)?))
}

// ============================================================================
// Safe STRtree Handle API (GEOSSTRtree_*)
// ============================================================================

/// Safe, arena-backed 2D Sort-Tile-Recursive R-tree handle mirroring `GEOSSTRtree`
/// (`GEOSSTRtree_create_r`, `GEOSSTRtree_insert_r`, `GEOSSTRtree_build_r`,
/// `GEOSSTRtree_query_r`, `GEOSSTRtree_nearest_r`, `GEOSSTRtree_nearest_generic_r`,
/// `GEOSSTRtree_iterate_r`, `GEOSSTRtree_remove_r`).
///
/// Replaces C-API `void*` payloads with generic safe Rust item type `T`. Once built via
/// [`Self::build`], immutable queries (`query_built`, `query_built_to_vec`,
/// `nearest_generic_built`, `nearest_built`, `iterate`) require only `&self` and are
/// `Send + Sync` when `T: Send + Sync`.
#[derive(Debug, Clone)]
pub struct StrTree<T> {
    inner: TemplateSTRtree<T>,
}

impl<T> Default for StrTree<T> {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl<T> StrTree<T> {
    /// Default maximum number of children per node (`10`).
    pub const DEFAULT_NODE_CAPACITY: usize = TemplateSTRtree::<T>::DEFAULT_NODE_CAPACITY;

    /// Creates a new `StrTree` with the default node capacity (`10`).
    #[inline]
    pub fn new() -> Self {
        Self {
            inner: TemplateSTRtree::new(),
        }
    }

    /// Creates a new `StrTree` with the given `node_capacity` (`>= 2`)
    /// (`GEOSSTRtree_create_r`).
    pub fn with_capacity(node_capacity: usize) -> GeosResult<Self> {
        Ok(Self {
            inner: TemplateSTRtree::with_capacity(node_capacity)?,
        })
    }

    /// Creates a new `StrTree` with pre-reserved leaf capacity `item_capacity`.
    pub fn with_capacities(node_capacity: usize, item_capacity: usize) -> GeosResult<Self> {
        Ok(Self {
            inner: TemplateSTRtree::with_capacities(node_capacity, item_capacity)?,
        })
    }

    /// Returns the number of live (non-removed) items in the tree.
    #[inline]
    pub fn len(&self) -> usize {
        self.inner.len()
    }

    /// Returns `true` if the tree contains no live items.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.inner.is_empty()
    }

    /// Inserts `item` indexed by the bounding envelope of `geom` (`GEOSSTRtree_insert_r`).
    ///
    /// Geometries with empty/null envelopes are ignored, matching GEOS 3.15.1.
    /// Returns [`GeosError::IllegalArgument`] if called after [`Self::build`].
    #[inline]
    pub fn insert(&mut self, geom: &Geometry, item: T) -> GeosResult<()> {
        self.inner.try_insert(geom.envelope_internal(), item)
    }

    /// Inserts `item` indexed by an explicit [`Envelope`].
    ///
    /// Returns [`GeosError::IllegalArgument`] if called after [`Self::build`].
    #[inline]
    pub fn insert_envelope(&mut self, env: &Envelope, item: T) -> GeosResult<()> {
        self.inner.try_insert(env, item)
    }

    /// Explicitly builds the R-tree hierarchy (`GEOSSTRtree_build_r`).
    ///
    /// Calling `build()` before querying enables lock-free `&self` queries across threads.
    #[inline]
    pub fn build(&mut self) {
        self.inner.build();
    }

    /// Queries all items whose bounding envelopes intersect `geom`'s envelope
    /// (`GEOSSTRtree_query_r`), building the tree automatically if needed.
    #[inline]
    pub fn query<F: FnMut(&T)>(&mut self, geom: &Geometry, visitor: F) {
        self.inner.query_with(geom.envelope_internal(), visitor);
    }

    /// Queries all items whose bounding envelopes intersect `env`, building the tree
    /// automatically if needed.
    #[inline]
    pub fn query_envelope<F: FnMut(&T)>(&mut self, env: &Envelope, visitor: F) {
        self.inner.query_with(env, visitor);
    }

    /// Queries all items whose bounding envelopes intersect `geom`'s envelope and collects
    /// references into a `Vec`.
    #[inline]
    pub fn query_to_vec(&mut self, geom: &Geometry) -> Vec<&T> {
        self.inner.query_to_vec(geom.envelope_internal())
    }

    /// Immutable range query on an already-built tree (`&self`), safe for concurrent reads.
    #[inline]
    pub fn query_built<F: FnMut(&T)>(&self, geom: &Geometry, visitor: F) {
        self.inner
            .query_built_with(geom.envelope_internal(), visitor);
    }

    /// Immutable range query on an already-built tree returning a `Vec<&T>`.
    #[inline]
    pub fn query_built_to_vec(&self, geom: &Geometry) -> Vec<&T> {
        self.inner.query_built_to_vec(geom.envelope_internal())
    }

    /// Iterates over all live (non-removed) items currently stored in the tree
    /// (`GEOSSTRtree_iterate_r`).
    #[inline]
    pub fn iterate<F: FnMut(&T)>(&self, visitor: F) {
        self.inner.iterate_with(visitor);
    }

    /// Collects references to all live (non-removed) items currently stored in the tree.
    pub fn items(&self) -> Vec<&T> {
        self.inner.items_built().collect()
    }

    /// Removes the first matching item whose bounds intersect `geom`'s envelope
    /// (`GEOSSTRtree_remove_r`), returning `true` if an item was removed.
    #[inline]
    pub fn remove(&mut self, geom: &Geometry, item: &T) -> bool
    where
        T: PartialEq,
    {
        self.inner.remove(geom.envelope_internal(), item)
    }

    /// Removes the first matching item whose bounds intersect `env`, returning `true` if
    /// an item was removed.
    #[inline]
    pub fn remove_envelope(&mut self, env: &Envelope, item: &T) -> bool
    where
        T: PartialEq,
    {
        self.inner.remove(env, item)
    }

    /// Generic branch-and-bound nearest-neighbor search with a fallible distance callback
    /// (`GEOSSTRtree_nearest_generic_r`), returning `Ok(None)` if the tree or `query_geom`
    /// is empty.
    pub fn nearest_generic<F>(
        &mut self,
        query_geom: &Geometry,
        query_item: &T,
        distance_fn: F,
    ) -> GeosResult<Option<&T>>
    where
        F: FnMut(&T, &T) -> GeosResult<f64>,
    {
        let mut dist = FnTryItemDistance::new(distance_fn);
        self.inner
            .try_nearest_neighbour_item(query_geom.envelope_internal(), query_item, &mut dist)
    }

    /// Generic branch-and-bound nearest-neighbor search with an infallible distance
    /// callback (`GEOSSTRtree_nearest_generic_r`).
    pub fn nearest_generic_infallible<F>(
        &mut self,
        query_geom: &Geometry,
        query_item: &T,
        distance_fn: F,
    ) -> Option<&T>
    where
        F: FnMut(&T, &T) -> f64,
    {
        let mut dist = FnItemDistance::new(distance_fn);
        self.inner
            .nearest_neighbour_item(query_geom.envelope_internal(), query_item, &mut dist)
    }

    /// Immutable generic nearest-neighbor search on an already-built tree.
    pub fn nearest_generic_built<F>(
        &self,
        query_geom: &Geometry,
        query_item: &T,
        distance_fn: F,
    ) -> Option<&T>
    where
        F: FnMut(&T, &T) -> f64,
    {
        let mut dist = FnItemDistance::new(distance_fn);
        self.inner.nearest_neighbour_item_built(
            query_geom.envelope_internal(),
            query_item,
            &mut dist,
        )
    }

    /// Returns a reference to the underlying [`TemplateSTRtree`].
    #[inline]
    pub const fn as_inner(&self) -> &TemplateSTRtree<T> {
        &self.inner
    }
}

impl StrTree<Geometry> {
    /// Convenience method inserting an owned [`Geometry`] using its own bounding envelope.
    #[inline]
    pub fn insert_geometry(&mut self, geom: Geometry) -> GeosResult<()> {
        let env = *geom.envelope_internal();
        self.inner.try_insert(&env, geom)
    }

    /// Finds the nearest geometry in the tree to `query_geom` using exact Euclidean
    /// geometry distance (`GEOSSTRtree_nearest_r`).
    ///
    /// Returns `None` if the tree is empty or `query_geom` is empty.
    pub fn nearest(&mut self, query_geom: &Geometry) -> Option<&Geometry> {
        let mut dist =
            FnItemDistance::new(|a: &Geometry, b: &Geometry| DistanceOp::distance_between(a, b));
        self.inner
            .nearest_neighbour_item(query_geom.envelope_internal(), query_geom, &mut dist)
    }

    /// Immutable variant of [`Self::nearest`] on an already-built tree.
    pub fn nearest_built(&self, query_geom: &Geometry) -> Option<&Geometry> {
        let mut dist =
            FnItemDistance::new(|a: &Geometry, b: &Geometry| DistanceOp::distance_between(a, b));
        self.inner.nearest_neighbour_item_built(
            query_geom.envelope_internal(),
            query_geom,
            &mut dist,
        )
    }
}

/// Output of [`strtree_scenario`] matching the `strtree_scenario` C-API exercise contract.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StrTreeScenarioResult {
    /// Per-removal boolean results in `removes` order.
    pub removed: Vec<bool>,
    /// Per-query sorted matching item indices in `queries` order.
    pub queries: Vec<Vec<usize>>,
    /// Per-nearest-query nearest item index (`None` if tree or query is empty).
    pub nearest: Vec<Option<usize>>,
    /// Sorted indices of all remaining live items after removals.
    pub remaining: Vec<usize>,
}

/// Executes an end-to-end `STRtree` scenario (insert `geoms`, build, execute `removes`,
/// run envelope `queries`, run `nearest_queries`, and collect `remaining` items).
///
/// - When `use_simple_nearest` is `false`, uses [`StrTree::nearest_generic_infallible`]
///   with exact geometry distance (`GEOSSTRtree_nearest_generic_r`).
/// - When `use_simple_nearest` is `true`, exercises direct geometry-payload nearest search
///   (`GEOSSTRtree_nearest_r` semantics) over indexed geometries.
pub fn strtree_scenario(
    geoms: &[Geometry],
    node_capacity: usize,
    use_simple_nearest: bool,
    removes: &[usize],
    queries: &[Geometry],
    nearest_queries: &[Geometry],
) -> GeosResult<StrTreeScenarioResult> {
    if use_simple_nearest {
        #[derive(Clone)]
        struct IndexedGeom {
            idx: usize,
            geom: Geometry,
        }
        impl PartialEq for IndexedGeom {
            fn eq(&self, other: &Self) -> bool {
                self.idx == other.idx
            }
        }

        let mut tree = StrTree::<IndexedGeom>::with_capacities(node_capacity, geoms.len())?;
        for (idx, g) in geoms.iter().enumerate() {
            tree.insert(
                g,
                IndexedGeom {
                    idx,
                    geom: g.clone(),
                },
            )?;
        }
        tree.build();

        let mut removed = Vec::with_capacity(removes.len());
        for &idx in removes {
            if let Some(g) = geoms.get(idx) {
                let probe = IndexedGeom {
                    idx,
                    geom: g.clone(),
                };
                removed.push(tree.remove(g, &probe));
            } else {
                removed.push(false);
            }
        }

        let mut query_results = Vec::with_capacity(queries.len());
        for q in queries {
            let mut hits: Vec<usize> = tree.query_to_vec(q).into_iter().map(|ig| ig.idx).collect();
            hits.sort_unstable();
            query_results.push(hits);
        }

        let mut nearest_results = Vec::with_capacity(nearest_queries.len());
        for q in nearest_queries {
            let probe = IndexedGeom {
                idx: usize::MAX,
                geom: q.clone(),
            };
            let found = tree
                .nearest_generic_infallible(q, &probe, |a, b| {
                    DistanceOp::distance_between(&a.geom, &b.geom)
                })
                .map(|ig| ig.idx);
            nearest_results.push(found);
        }

        let mut remaining: Vec<usize> = tree.items().into_iter().map(|ig| ig.idx).collect();
        remaining.sort_unstable();

        return Ok(StrTreeScenarioResult {
            removed,
            queries: query_results,
            nearest: nearest_results,
            remaining,
        });
    }

    let mut tree = StrTree::<usize>::with_capacities(node_capacity, geoms.len())?;
    for (idx, g) in geoms.iter().enumerate() {
        tree.insert(g, idx)?;
    }
    tree.build();

    let mut removed = Vec::with_capacity(removes.len());
    for &idx in removes {
        if let Some(g) = geoms.get(idx) {
            removed.push(tree.remove(g, &idx));
        } else {
            removed.push(false);
        }
    }

    let mut query_results = Vec::with_capacity(queries.len());
    for q in queries {
        let mut hits: Vec<usize> = tree.query_to_vec(q).into_iter().copied().collect();
        hits.sort_unstable();
        query_results.push(hits);
    }

    let mut nearest_results = Vec::with_capacity(nearest_queries.len());
    for q in nearest_queries {
        let found = tree
            .nearest_generic_infallible(q, &usize::MAX, |&a, &b| {
                let ga = if a == usize::MAX { q } else { &geoms[a] };
                let gb = if b == usize::MAX { q } else { &geoms[b] };
                DistanceOp::distance_between(ga, gb)
            })
            .copied();
        nearest_results.push(found);
    }

    let mut remaining: Vec<usize> = tree.items().into_iter().copied().collect();
    remaining.sort_unstable();

    Ok(StrTreeScenarioResult {
        removed,
        queries: query_results,
        nearest: nearest_results,
        remaining,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;
    use crate::geom::{GeometryFactory, GeometryTypeId};
    use crate::io::WKTReader;

    fn read_wkt(wkt: &str) -> Geometry {
        WKTReader::new().read(wkt).unwrap()
    }

    #[test]
    fn delaunay_cdt_and_voronoi_api() {
        let mut sites = read_wkt("MULTIPOINT ((0 0), (10 0), (10 10), (0 10), (5 5))");
        sites.set_srid(4326);

        let dt_tris = delaunay_triangulation(&sites, 0.0, false).unwrap();
        let dt_edges = delaunay_triangulation(&sites, 0.0, true).unwrap();
        assert_eq!(dt_tris.srid(), 4326);
        assert_eq!(dt_edges.srid(), 4326);
        assert_eq!(dt_tris.num_geometries(), 4);
        assert_eq!(dt_edges.num_geometries(), 8);

        let mut poly =
            read_wkt("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0), (3 3, 7 3, 7 7, 3 7, 3 3))");
        poly.set_srid(3857);
        let cdt = constrained_delaunay_triangulation(&poly).unwrap();
        assert_eq!(cdt.srid(), 3857);
        assert!((cdt.area() - poly.area()).abs() < 1e-9);

        let vor_cells = voronoi_diagram(&sites, None, 0.0, false, true).unwrap();
        let vor_edges = voronoi_diagram_flags(&sites, None, 0.0, GEOS_VORONOI_ONLY_EDGES).unwrap();
        assert_eq!(vor_cells.srid(), 4326);
        assert_eq!(vor_edges.srid(), 4326);
        assert_eq!(vor_cells.num_geometries(), 5);
        assert_eq!(
            vor_edges.geometry_type_id(),
            GeometryTypeId::MultiLineString
        );

        let clip = read_wkt("POLYGON ((-20 -20, 30 -20, 30 30, -20 30, -20 -20))");
        let vor_clipped = voronoi_diagram(&sites, Some(&clip), 0.0, false, false).unwrap();
        assert!(vor_clipped.area() >= clip.area() - 1e-6);
    }

    #[test]
    fn coverage_validate_clean_simplify_edges_and_union() {
        let mut dirty = read_wkt(
            "GEOMETRYCOLLECTION (POLYGON ((0 0, 10.5 0, 10.5 10, 0 10, 0 0)), POLYGON ((10 0, 20 0, 20 10, 10 10, 10 0)))",
        );
        dirty.set_srid(4326);

        let val_before = coverage_is_valid(&dirty, 0.0).unwrap();
        assert!(!val_before.valid);
        assert_eq!(val_before.invalid_edges.num_geometries(), 2);

        let params = CoverageCleanParams::new()
            .with_snapping_distance(0.0)
            .unwrap()
            .with_gap_maximum_width(0.0)
            .unwrap()
            .with_overlap_merge_strategy(OverlapMergeStrategy::MergeLongestBorder);
        let cleaned = coverage_clean_with_params(&dirty, &params).unwrap();
        assert_eq!(cleaned.srid(), 4326);
        assert!(coverage_is_valid(&cleaned, 0.0).unwrap().valid);

        let default_cleaned = coverage_clean(&dirty).unwrap();
        assert!(coverage_is_valid(&default_cleaned, 0.0).unwrap().valid);

        let simp = coverage_simplify_vw(&cleaned, 0.1, true).unwrap();
        assert_eq!(simp.srid(), 4326);
        assert!(coverage_is_valid(&simp, 0.0).unwrap().valid);
        assert!(coverage_simplify_vw_i32(&cleaned, 0.1, 2).is_err());

        let edges_all = coverage_edges(&cleaned, CoverageEdgeType::All).unwrap();
        let edges_ext = coverage_edges_i32(&cleaned, 1).unwrap();
        let edges_int = coverage_edges_i32(&cleaned, 2).unwrap();
        assert!(edges_int.length() > 0.0);
        assert!(((edges_ext.length() + edges_int.length()) - edges_all.length()).abs() < 1e-9);
        assert!(coverage_edges_i32(&cleaned, 9).is_err());

        let merged = coverage_union(&cleaned).unwrap();
        assert_eq!(merged.srid(), 4326);
        assert!((merged.area() - 200.0).abs() < 1e-8);
    }

    #[test]
    fn clustering_dbscan_and_geometry_envelope_finders() {
        let pts = read_wkt(
            "GEOMETRYCOLLECTION (POINT (0 0), POINT (1 0), POINT (0 1), POINT (20 0), POINT (21 0), POINT (20 1), POINT (100 100))",
        );

        let info = cluster_dbscan(&pts, 1.5, 3).unwrap();
        assert_eq!(info.num_clusters(), 2);
        assert_eq!(info.num_inputs(), 7);
        assert_eq!(info.cluster_size(0).unwrap(), 3);
        assert_eq!(info.cluster_size(1).unwrap(), 3);
        assert!(info.cluster_size(2).is_err());
        assert_eq!(info.inputs_for_cluster(0).unwrap(), &[0, 1, 2]);
        assert_eq!(info.inputs_for_cluster(1).unwrap(), &[3, 4, 5]);
        assert_eq!(
            info.clusters_for_inputs(),
            vec![Some(0), Some(0), Some(0), Some(1), Some(1), Some(1), None]
        );
        assert_eq!(info.clusters_for_inputs_raw()[6], CLUSTER_NONE);
        assert_eq!(info.cluster_groups(), vec![vec![0, 1, 2], vec![3, 4, 5]]);

        // Parallel diagonal lines: envelopes intersect, geometries are sqrt(2) apart
        let diags =
            read_wkt("GEOMETRYCOLLECTION (LINESTRING (0 0, 10 10), LINESTRING (0 2, 8 10))");
        assert_eq!(
            cluster_envelope_intersects(&diags).unwrap().num_clusters(),
            1
        );
        assert_eq!(
            cluster_geometry_intersects(&diags).unwrap().num_clusters(),
            2
        );
        assert_eq!(
            cluster_envelope_distance(&diags, 0.5)
                .unwrap()
                .num_clusters(),
            1
        );
        assert_eq!(
            cluster_geometry_distance(&diags, 1.0)
                .unwrap()
                .num_clusters(),
            2
        );
        assert_eq!(
            cluster_geometry_distance(&diags, 1.5)
                .unwrap()
                .num_clusters(),
            1
        );
    }

    #[test]
    fn safe_strtree_handle_and_scenario_api() {
        fn assert_send_sync<T: Send + Sync>() {}
        assert_send_sync::<StrTree<usize>>();
        assert_send_sync::<StrTree<Geometry>>();

        // Invalid node capacity rejected cleanly
        assert!(StrTree::<usize>::with_capacity(1).is_err());

        let gf = GeometryFactory::new();
        let geoms: Vec<Geometry> = (0..20)
            .map(|i| {
                gf.create_point_xy(CoordinateXY::new(i as f64 * 2.0, 0.0))
                    .into()
            })
            .collect();

        // Direct StrTree<Geometry> nearest search
        let mut gtree = StrTree::<Geometry>::with_capacity(4).unwrap();
        for g in &geoms {
            gtree.insert_geometry(g.clone()).unwrap();
        }
        gtree.build();
        // Inserting after build returns error (never panics)
        assert!(gtree.insert_geometry(geoms[0].clone()).is_err());

        let probe = read_wkt("POINT (10.3 0.1)");
        let nearest_g = gtree.nearest(&probe).unwrap();
        assert_eq!(nearest_g.coordinate(), Some(CoordinateXY::new(10.0, 0.0)));
        assert_eq!(
            gtree.nearest_built(&probe).unwrap().coordinate(),
            Some(CoordinateXY::new(10.0, 0.0))
        );

        // Fallible nearest_generic error propagation
        let mut itree = StrTree::<usize>::with_capacity(4).unwrap();
        for (i, g) in geoms.iter().enumerate() {
            itree.insert(g, i).unwrap();
        }
        let err_res = itree.nearest_generic(&probe, &usize::MAX, |_, _| {
            Err(GeosError::generic("distance failure"))
        });
        assert!(err_res.is_err());

        // Scenario parity between generic nearest and simple nearest
        let q_win = read_wkt("POLYGON ((5 -1, 15 -1, 15 1, 5 1, 5 -1))");
        let nq = read_wkt("POINT (10.1 0)");
        let removes = [5, 5, 99]; // valid remove, duplicate remove, out-of-bounds
        let s_generic = strtree_scenario(
            &geoms,
            4,
            false,
            &removes,
            std::slice::from_ref(&q_win),
            std::slice::from_ref(&nq),
        )
        .unwrap();
        let s_simple = strtree_scenario(&geoms, 4, true, &removes, &[q_win], &[nq]).unwrap();

        assert_eq!(s_generic, s_simple);
        assert_eq!(s_generic.removed, vec![true, false, false]);
        // Item 5 at x=10 was removed, so remaining hits in [5, 15] are indices 3,4,6,7 (x=6,8,12,14)
        assert_eq!(s_generic.queries, vec![vec![3, 4, 6, 7]]);
        // Nearest to x=10.1 after removing x=10 is x=12 (index 6, dist=1.9 vs x=8 dist=2.1)
        assert_eq!(s_generic.nearest, vec![Some(6)]);
        assert_eq!(s_generic.remaining.len(), 19);
        assert!(!s_generic.remaining.contains(&5));
    }
}
