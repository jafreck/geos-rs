//! Cluster finder abstractions, concrete envelope/geometry cluster finders,
//! `GeometryFlattener`, and `DisjointOperation` matching GEOS 3.15.1:
//! - `GeometryFlattener` (`GeometryFlattener.h`, `GeometryFlattener.cpp`)
//! - `DisjointOperation` (`DisjointOperation.h`)
//! - `AbstractClusterFinder` (`AbstractClusterFinder.h`, `AbstractClusterFinder.cpp`)
//! - `EnvelopeIntersectsClusterFinder` (`EnvelopeIntersectsClusterFinder.h`)
//! - `EnvelopeDistanceClusterFinder` (`EnvelopeDistanceClusterFinder.h`)
//! - `GeometryIntersectsClusterFinder` (`GeometryIntersectsClusterFinder.h`)
//! - `GeometryDistanceClusterFinder` (`GeometryDistanceClusterFinder.h`)

use crate::core::{Envelope, GeosResult};
use crate::geom::{Geometry, GeometryRef, Point};
use crate::index::TemplateSTRtree;
use crate::relate::{PreparedGeometry, PreparedGeometryFactory};

use crate::ops::cluster::union_find::{Clusters, UnionFind};

// ============================================================================
// GeometryFlattener
// ============================================================================

/// Flattens nested geometry collections into the narrowest non-nested representation
/// (`geos::operation::cluster::GeometryFlattener`).
///
/// For example, nested `GeometryCollection`s containing `MultiPolygon`s are unpacked into
/// a single `Polygon` (if 1), `MultiPolygon` (if >1 homogeneous polygons), or flat
/// `GeometryCollection` (if heterogeneous).
#[derive(Debug, Clone, Copy, Default)]
pub struct GeometryFlattener;

impl GeometryFlattener {
    /// Flattens `g` by recursively unpacking all collection components and rebuilding
    /// with [`crate::geom::GeometryFactory::build_geometry`]
    /// (`GeometryFlattener::flatten`).
    ///
    /// Non-collection geometries and empty geometries are returned unchanged.
    pub fn flatten(g: Geometry) -> GeosResult<Geometry> {
        if !g.is_collection() || g.is_empty() {
            return Ok(g);
        }

        let factory = g.factory();
        let mut components = Vec::new();
        Self::flatten_into(g, &mut components);
        factory.build_geometry(components)
    }

    fn flatten_into(g: Geometry, components: &mut Vec<Geometry>) {
        match g {
            Geometry::MultiPoint(mp) => {
                for pt in mp.into_geometries() {
                    components.push(Geometry::Point(pt));
                }
            }
            Geometry::MultiLineString(mls) => {
                for ls in mls.into_geometries() {
                    components.push(Geometry::LineString(ls));
                }
            }
            Geometry::MultiPolygon(mp) => {
                for poly in mp.into_geometries() {
                    components.push(Geometry::Polygon(poly));
                }
            }
            Geometry::MultiCurve(mc) => {
                for curve in mc.into_geometries() {
                    components.push(curve.into());
                }
            }
            Geometry::MultiSurface(ms) => {
                for surface in ms.into_geometries() {
                    components.push(surface.into());
                }
            }
            Geometry::GeometryCollection(gc) => {
                for sub in gc.into_geometries() {
                    Self::flatten_into(sub, components);
                }
            }
            atomic => components.push(atomic),
        }
    }
}

/// Releases top-level sub-geometries from a collection, or wraps an atomic geometry in a
/// 1-element vector (`AbstractClusterFinder::getComponents`).
pub(crate) fn get_components(g: Geometry) -> Vec<Geometry> {
    match g {
        Geometry::MultiPoint(mp) => mp.into_geometries().into_iter().map(Into::into).collect(),
        Geometry::MultiLineString(mls) => {
            mls.into_geometries().into_iter().map(Into::into).collect()
        }
        Geometry::MultiPolygon(mp) => mp.into_geometries().into_iter().map(Into::into).collect(),
        Geometry::MultiCurve(mc) => mc.into_geometries().into_iter().map(Into::into).collect(),
        Geometry::MultiSurface(ms) => ms.into_geometries().into_iter().map(Into::into).collect(),
        Geometry::GeometryCollection(gc) => gc.into_geometries(),
        atomic => vec![atomic],
    }
}

// ============================================================================
// AbstractClusterFinder
// ============================================================================

/// Common interface for bottom-up spatial-index-accelerated clustering algorithms
/// (`geos::operation::cluster::AbstractClusterFinder`).
///
/// All methods take `&self` and require no interior mutability, so finders are `Send + Sync`
/// and safe to share concurrently across threads.
pub trait AbstractClusterFinder {
    /// Returns the query [`Envelope`] used to find all candidate geometries that could
    /// belong to the same cluster as `a` (`AbstractClusterFinder::queryEnvelope`).
    fn query_envelope(&self, a: GeometryRef<'_>) -> Envelope;

    /// Determines whether geometries `a` and `b` should be merged into the same cluster
    /// (`AbstractClusterFinder::shouldJoin`).
    fn should_join(&self, a: GeometryRef<'_>, b: GeometryRef<'_>) -> GeosResult<bool>;

    /// Executes the core clustering loop over `components` using the pre-built
    /// [`TemplateSTRtree`] and [`UnionFind`] (`AbstractClusterFinder::process`).
    fn process(
        &self,
        components: &[GeometryRef<'_>],
        tree: &TemplateSTRtree<usize>,
        uf: &mut UnionFind,
    ) -> GeosResult<Clusters> {
        let mut hits: Vec<usize> = Vec::new();

        for (i, &gi) in components.iter().enumerate() {
            hits.clear();

            let qenv = self.query_envelope(gi);
            tree.query_built_with(&qenv, |&hit| hits.push(hit));

            // Sort candidates based on envelope area to try and perform simpler
            // intersection tests before complex ones (matching GEOS C++).
            hits.sort_by(|&a, &b| {
                components[a]
                    .envelope_internal()
                    .area()
                    .total_cmp(&components[b].envelope_internal().area())
            });

            let pts_i = gi.num_points();
            for &j in &hits {
                if uf.different(i, j) {
                    let gj = components[j];
                    if pts_i >= gj.num_points() && self.should_join(gi, gj)? {
                        uf.join(i, j);
                    }
                }
            }
        }

        Ok(uf.get_clusters())
    }

    /// Clusters a slice of borrowed [`GeometryRef`]s (`AbstractClusterFinder::cluster`).
    fn cluster_refs(&self, components: &[GeometryRef<'_>]) -> GeosResult<Clusters> {
        let mut tree = TemplateSTRtree::<usize>::with_capacities(
            TemplateSTRtree::<usize>::DEFAULT_NODE_CAPACITY,
            components.len(),
        )?;
        for (i, g) in components.iter().enumerate() {
            tree.insert(g.envelope_internal(), i);
        }
        tree.build();

        let mut uf = UnionFind::new(components.len());
        self.process(components, &tree, &mut uf)
    }

    /// Clusters a slice of geometry references (`AbstractClusterFinder::cluster`).
    fn cluster(&self, components: &[&Geometry]) -> GeosResult<Clusters> {
        let refs: Vec<GeometryRef<'_>> = components.iter().map(|g| g.as_ref()).collect();
        self.cluster_refs(&refs)
    }

    /// Clusters a slice of owned [`Geometry`] values without cloning.
    fn cluster_slice(&self, components: &[Geometry]) -> GeosResult<Clusters> {
        let refs: Vec<GeometryRef<'_>> = components.iter().map(Geometry::as_ref).collect();
        self.cluster_refs(&refs)
    }

    /// Clusters the top-level components (`0..g.num_geometries()`) of `g`, matching the
    /// C-API `capi_clusters` helper.
    fn cluster_geometry(&self, g: &Geometry) -> GeosResult<Clusters> {
        let n = g.num_geometries();
        let mut refs = Vec::with_capacity(n);
        for i in 0..n {
            if let Some(sub) = g.geometry_n(i) {
                refs.push(sub);
            }
        }
        self.cluster_refs(&refs)
    }

    /// Clusters the components of `g` by borrowing, returning one built [`Geometry`] per
    /// cluster (`AbstractClusterFinder::clusterToVector(const Geometry&)`).
    fn cluster_to_vector(&self, g: &Geometry) -> GeosResult<Vec<Geometry>> {
        let gfact = g.factory();
        let clusters = self.cluster_geometry(g)?;

        let mut cluster_geoms = Vec::with_capacity(clusters.num_clusters());
        for cluster in clusters.iter() {
            let mut cluster_component_geoms = Vec::with_capacity(cluster.len());
            for &idx in cluster {
                if let Some(sub) = g.geometry_n(idx) {
                    cluster_component_geoms.push(sub.to_owned_geometry());
                }
            }
            cluster_geoms.push(gfact.build_geometry(cluster_component_geoms)?);
        }
        Ok(cluster_geoms)
    }

    /// Clusters the components of `g` by consuming ownership without cloning components
    /// (`AbstractClusterFinder::clusterToVector(unique_ptr<Geometry>&&)`).
    fn cluster_to_vector_owned(&self, g: Geometry) -> GeosResult<Vec<Geometry>> {
        let gfact = g.factory();
        let clusters = self.cluster_geometry(&g)?;

        let mut component_slots: Vec<Option<Geometry>> =
            get_components(g).into_iter().map(Some).collect();
        let mut cluster_geoms = Vec::with_capacity(clusters.num_clusters());

        for cluster in clusters.iter() {
            let mut cluster_component_geoms = Vec::with_capacity(cluster.len());
            for &idx in cluster {
                if let Some(geom) = component_slots[idx].take() {
                    cluster_component_geoms.push(geom);
                }
            }
            cluster_geoms.push(gfact.build_geometry(cluster_component_geoms)?);
        }
        Ok(cluster_geoms)
    }

    /// Clusters the components of `g` by borrowing, returning a `GeometryCollection`
    /// where each sub-geometry represents a single cluster
    /// (`AbstractClusterFinder::clusterToCollection(const Geometry&)`).
    fn cluster_to_collection(&self, g: &Geometry) -> GeosResult<Geometry> {
        let gfact = g.factory();
        let clusters = self.cluster_to_vector(g)?;
        Ok(gfact.create_geometry_collection(clusters).into())
    }

    /// Clusters the components of `g` by consuming ownership, returning a
    /// `GeometryCollection` where each sub-geometry represents a single cluster
    /// (`AbstractClusterFinder::clusterToCollection(unique_ptr<Geometry>&&)`).
    fn cluster_to_collection_owned(&self, g: Geometry) -> GeosResult<Geometry> {
        let gfact = g.factory();
        let clusters = self.cluster_to_vector_owned(g)?;
        Ok(gfact.create_geometry_collection(clusters).into())
    }
}

/// Shared `process` helper for geometry-predicate finders that lazily cache a
/// [`PreparedGeometry`] for the outer-loop geometry `components[i]` across all candidate
/// hits `j`, matching C++ `GeometryIntersectsClusterFinder` and
/// `GeometryDistanceClusterFinder`.
fn process_with_prepared<FQuery, FPointFast, FPrep>(
    components: &[GeometryRef<'_>],
    tree: &TemplateSTRtree<usize>,
    uf: &mut UnionFind,
    query_env_fn: FQuery,
    point_fast_fn: FPointFast,
    prep_fn: FPrep,
) -> GeosResult<Clusters>
where
    FQuery: Fn(GeometryRef<'_>) -> Envelope,
    FPointFast: Fn(&Point, &Point) -> bool,
    FPrep: Fn(&PreparedGeometry<'_>, GeometryRef<'_>) -> GeosResult<bool>,
{
    let mut hits: Vec<usize> = Vec::new();

    for (i, &gi) in components.iter().enumerate() {
        hits.clear();

        let qenv = query_env_fn(gi);
        tree.query_built_with(&qenv, |&hit| hits.push(hit));

        hits.sort_by(|&a, &b| {
            components[a]
                .envelope_internal()
                .area()
                .total_cmp(&components[b].envelope_internal().area())
        });

        let mut prep: Option<PreparedGeometry<'_>> = None;
        let pts_i = gi.num_points();

        for &j in &hits {
            if uf.different(i, j) {
                let gj = components[j];

                // Only test with the more complex geometry on the LHS, where it becomes
                // the prepared geometry.
                if pts_i >= gj.num_points() {
                    let join = if let (GeometryRef::Point(pa), GeometryRef::Point(pb)) = (gi, gj) {
                        point_fast_fn(pa, pb)
                    } else {
                        let prepared = match prep.as_ref() {
                            Some(p) => p,
                            None => prep.insert(PreparedGeometryFactory::prepare_ref(gi)?),
                        };
                        prep_fn(prepared, gj)?
                    };

                    if join {
                        uf.join(i, j);
                    }
                }
            }
        }
    }

    Ok(uf.get_clusters())
}

// ============================================================================
// EnvelopeIntersectsClusterFinder
// ============================================================================

/// Clusters geometries whose bounding envelopes intersect
/// (`geos::operation::cluster::EnvelopeIntersectsClusterFinder`).
///
/// Supports all 13 geometry types including curved geometries.
#[derive(Debug, Clone, Copy, Default)]
pub struct EnvelopeIntersectsClusterFinder;

impl EnvelopeIntersectsClusterFinder {
    /// Creates a new `EnvelopeIntersectsClusterFinder`.
    #[inline]
    pub const fn new() -> Self {
        Self
    }
}

impl AbstractClusterFinder for EnvelopeIntersectsClusterFinder {
    #[inline]
    fn query_envelope(&self, a: GeometryRef<'_>) -> Envelope {
        *a.envelope_internal()
    }

    #[inline]
    fn should_join(&self, a: GeometryRef<'_>, b: GeometryRef<'_>) -> GeosResult<bool> {
        Ok(a.envelope_internal().intersects(b.envelope_internal()))
    }
}

// ============================================================================
// EnvelopeDistanceClusterFinder
// ============================================================================

/// Clusters geometries whose bounding envelopes lie within a threshold distance `d`
/// (`geos::operation::cluster::EnvelopeDistanceClusterFinder`).
///
/// Supports all 13 geometry types including curved geometries.
#[derive(Debug, Clone, Copy)]
pub struct EnvelopeDistanceClusterFinder {
    distance: f64,
    distance_squared: f64,
}

impl EnvelopeDistanceClusterFinder {
    /// Creates a new `EnvelopeDistanceClusterFinder` with threshold `distance`.
    #[inline]
    pub fn new(distance: f64) -> Self {
        Self {
            distance,
            distance_squared: distance * distance,
        }
    }

    /// Returns the configured envelope distance threshold.
    #[inline]
    pub const fn distance(&self) -> f64 {
        self.distance
    }
}

impl AbstractClusterFinder for EnvelopeDistanceClusterFinder {
    #[inline]
    fn query_envelope(&self, a: GeometryRef<'_>) -> Envelope {
        let mut env = *a.envelope_internal();
        env.expand_by_distance(self.distance);
        env
    }

    #[inline]
    fn should_join(&self, a: GeometryRef<'_>, b: GeometryRef<'_>) -> GeosResult<bool> {
        if self.distance < 0.0 {
            return Ok(false);
        }
        let env_a = a.envelope_internal();
        let env_b = b.envelope_internal();
        if env_a.is_null() || env_b.is_null() {
            return Ok(false);
        }
        Ok(env_a.distance_squared(env_b) <= self.distance_squared)
    }
}

// ============================================================================
// GeometryIntersectsClusterFinder
// ============================================================================

/// Clusters geometries that topologically intersect, accelerated by [`PreparedGeometry`]
/// (`geos::operation::cluster::GeometryIntersectsClusterFinder`).
#[derive(Debug, Clone, Copy, Default)]
pub struct GeometryIntersectsClusterFinder;

impl GeometryIntersectsClusterFinder {
    /// Creates a new `GeometryIntersectsClusterFinder`.
    #[inline]
    pub const fn new() -> Self {
        Self
    }
}

impl AbstractClusterFinder for GeometryIntersectsClusterFinder {
    #[inline]
    fn query_envelope(&self, a: GeometryRef<'_>) -> Envelope {
        *a.envelope_internal()
    }

    #[inline]
    fn should_join(&self, a: GeometryRef<'_>, b: GeometryRef<'_>) -> GeosResult<bool> {
        if let (GeometryRef::Point(pa), GeometryRef::Point(pb)) = (a, b) {
            return Ok(match (pa.coordinate(), pb.coordinate()) {
                (Some(ca), Some(cb)) => ca.equals_2d(&cb),
                _ => false,
            });
        }
        let prep = PreparedGeometryFactory::prepare_ref(a)?;
        prep.intersects_ref(b)
    }

    fn process(
        &self,
        components: &[GeometryRef<'_>],
        tree: &TemplateSTRtree<usize>,
        uf: &mut UnionFind,
    ) -> GeosResult<Clusters> {
        process_with_prepared(
            components,
            tree,
            uf,
            |g| *g.envelope_internal(),
            |pa, pb| match (pa.coordinate(), pb.coordinate()) {
                (Some(ca), Some(cb)) => ca.equals_2d(&cb),
                _ => false,
            },
            |prep, gj| prep.intersects_ref(gj),
        )
    }
}

// ============================================================================
// GeometryDistanceClusterFinder
// ============================================================================

/// Clusters geometries whose minimum Euclidean distance is within a threshold `distance`,
/// accelerated by [`PreparedGeometry`]
/// (`geos::operation::cluster::GeometryDistanceClusterFinder`).
#[derive(Debug, Clone, Copy)]
pub struct GeometryDistanceClusterFinder {
    distance: f64,
}

impl GeometryDistanceClusterFinder {
    /// Creates a new `GeometryDistanceClusterFinder` with threshold `distance`.
    #[inline]
    pub const fn new(distance: f64) -> Self {
        Self { distance }
    }

    /// Returns the configured distance threshold.
    #[inline]
    pub const fn distance(&self) -> f64 {
        self.distance
    }
}

impl AbstractClusterFinder for GeometryDistanceClusterFinder {
    #[inline]
    fn query_envelope(&self, a: GeometryRef<'_>) -> Envelope {
        let mut env = *a.envelope_internal();
        env.expand_by_distance(self.distance);
        env
    }

    #[inline]
    fn should_join(&self, a: GeometryRef<'_>, b: GeometryRef<'_>) -> GeosResult<bool> {
        if let (GeometryRef::Point(pa), GeometryRef::Point(pb)) = (a, b) {
            return Ok(match (pa.coordinate(), pb.coordinate()) {
                (Some(ca), Some(cb)) => ca.distance(&cb) <= self.distance,
                _ => false,
            });
        }
        let prep = PreparedGeometryFactory::prepare_ref(a)?;
        prep.is_within_distance_ref(b, self.distance)
    }

    fn process(
        &self,
        components: &[GeometryRef<'_>],
        tree: &TemplateSTRtree<usize>,
        uf: &mut UnionFind,
    ) -> GeosResult<Clusters> {
        let dist = self.distance;
        process_with_prepared(
            components,
            tree,
            uf,
            |g| {
                let mut env = *g.envelope_internal();
                env.expand_by_distance(dist);
                env
            },
            |pa, pb| match (pa.coordinate(), pb.coordinate()) {
                (Some(ca), Some(cb)) => ca.distance(&cb) <= dist,
                _ => false,
            },
            |prep, gj| prep.is_within_distance_ref(gj, dist),
        )
    }
}

// ============================================================================
// DisjointOperation
// ============================================================================

/// Decomposes a geometry into disjoint subsets using an [`AbstractClusterFinder`],
/// applies an operation to each subset independently, and flattens the combined result
/// (`geos::operation::cluster::DisjointOperation`).
#[derive(Debug)]
pub struct DisjointOperation<'a, F: AbstractClusterFinder + ?Sized> {
    finder: &'a F,
    split_inputs: bool,
}

impl<'a, F: AbstractClusterFinder + ?Sized> DisjointOperation<'a, F> {
    /// Creates a new `DisjointOperation` backed by `finder` with `split_inputs = false`.
    #[inline]
    pub const fn new(finder: &'a F) -> Self {
        Self {
            finder,
            split_inputs: false,
        }
    }

    /// Builder method configuring whether multipart inputs are flattened before
    /// identifying disjoint subsets.
    #[inline]
    pub const fn with_split_inputs(mut self, split: bool) -> Self {
        self.split_inputs = split;
        self
    }

    /// Sets whether multipart geometries are split into their atomic components before
    /// identifying disjoint subsets (`DisjointOperation::setSplitInputs`).
    #[inline]
    pub fn set_split_inputs(&mut self, split: bool) {
        self.split_inputs = split;
    }

    /// Returns whether multipart inputs are split before clustering.
    #[inline]
    pub const fn split_inputs(&self) -> bool {
        self.split_inputs
    }

    /// Clusters `g` into disjoint subsets using the configured finder, applies `f` to
    /// each subset, and returns the flattened combination
    /// (`DisjointOperation::processDisjointSubsets`).
    pub fn process_disjoint_subsets<Op>(&self, g: &Geometry, mut f: Op) -> GeosResult<Geometry>
    where
        Op: FnMut(&Geometry) -> GeosResult<Geometry>,
    {
        if g.num_geometries() == 1 {
            return f(g);
        }

        let input = if self.split_inputs {
            GeometryFlattener::flatten(g.clone())?
        } else {
            g.clone()
        };

        let mut clustered = self.finder.cluster_to_vector_owned(input)?;
        for subset in &mut clustered {
            *subset = f(subset)?;
        }

        let coll: Geometry = g.factory().create_geometry_collection(clustered).into();
        GeometryFlattener::flatten(coll)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::{GeometryFactory, GeometryTypeId, Polygon};
    use crate::overlay::UnaryUnionOp;

    fn make_square(gf: &GeometryFactory, x0: f64, y0: f64, size: f64) -> Polygon {
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
            CoordinateXY::new(x0, y0),
            CoordinateXY::new(x0 + size, y0),
            CoordinateXY::new(x0 + size, y0 + size),
            CoordinateXY::new(x0, y0 + size),
            CoordinateXY::new(x0, y0),
        ]))
        .unwrap()
    }

    fn make_diag_line(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Geometry {
        gf.create_line_string(CoordinateSequence::from_xy(&[
            CoordinateXY::new(x0, y0),
            CoordinateXY::new(x1, y1),
        ]))
        .unwrap()
        .into()
    }

    #[test]
    fn geometry_flattener_flattens_nested_collections_and_preserves_empty() {
        let gf = GeometryFactory::with_srid(4326);

        // Atomic unchanged
        let p0: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        let flat_pt = GeometryFlattener::flatten(p0.clone()).unwrap();
        assert!(flat_pt.equals_identical(&p0));

        // Empty collection unchanged
        let empty_mp: Geometry = gf.create_empty_multi_point().into();
        let flat_empty = GeometryFlattener::flatten(empty_mp.clone()).unwrap();
        assert_eq!(flat_empty.geometry_type_id(), GeometryTypeId::MultiPoint);
        assert!(flat_empty.is_empty());

        // Single polygon inside nested collections narrows to Polygon
        let sq1 = make_square(&gf, 0.0, 0.0, 2.0);
        let nested_single: Geometry = gf
            .create_geometry_collection(vec![gf.create_multi_polygon(vec![sq1.clone()]).into()])
            .into();
        let flat_single = GeometryFlattener::flatten(nested_single).unwrap();
        assert_eq!(flat_single.geometry_type_id(), GeometryTypeId::Polygon);
        assert_eq!(flat_single.srid(), 4326);

        // Multiple polygons inside nested collections narrow to MultiPolygon
        let sq2 = make_square(&gf, 5.0, 0.0, 2.0);
        let nested_multi: Geometry = gf
            .create_geometry_collection(vec![
                gf.create_multi_polygon(vec![sq1.clone()]).into(),
                gf.create_geometry_collection(vec![sq2.into()]).into(),
            ])
            .into();
        let flat_multi = GeometryFlattener::flatten(nested_multi).unwrap();
        assert_eq!(flat_multi.geometry_type_id(), GeometryTypeId::MultiPolygon);
        assert_eq!(flat_multi.num_geometries(), 2);

        // Mixed types flatten to a 1-level GeometryCollection
        let mixed: Geometry = gf
            .create_geometry_collection(vec![
                gf.create_multi_polygon(vec![sq1]).into(),
                gf.create_multi_point(vec![gf.create_point_xy(CoordinateXY::new(9.0, 9.0))])
                    .into(),
            ])
            .into();
        let flat_mixed = GeometryFlattener::flatten(mixed).unwrap();
        assert_eq!(
            flat_mixed.geometry_type_id(),
            GeometryTypeId::GeometryCollection
        );
        assert_eq!(flat_mixed.num_geometries(), 2);
        assert_eq!(
            flat_mixed.geometry_n(0).unwrap().geometry_type_id(),
            GeometryTypeId::Polygon
        );
        assert_eq!(
            flat_mixed.geometry_n(1).unwrap().geometry_type_id(),
            GeometryTypeId::Point
        );
    }

    #[test]
    fn envelope_vs_geometry_intersects_distinguish_disjoint_diagonals() {
        let gf = GeometryFactory::new();
        // Two parallel diagonals whose bounding envelopes [0,10]x[0,10] and [1,11]x[0,10]
        // overlap, but the line segments themselves are disjoint (distance = 1 / sqrt(2)).
        let l1 = make_diag_line(&gf, 0.0, 0.0, 10.0, 10.0);
        let l2 = make_diag_line(&gf, 1.0, 0.0, 11.0, 10.0);
        // A third line crossing l1
        let l3 = make_diag_line(&gf, 0.0, 10.0, 10.0, 0.0);
        // A distant line
        let l4 = make_diag_line(&gf, 50.0, 50.0, 52.0, 52.0);
        let gc: Geometry = gf.create_geometry_collection(vec![l1, l2, l3, l4]).into();

        // Envelope intersects merges l1, l2, l3 into 1 cluster, l4 separate
        let env_clusters = EnvelopeIntersectsClusterFinder::new()
            .cluster_geometry(&gc)
            .unwrap();
        assert_eq!(env_clusters.num_clusters(), 2);
        assert_eq!(env_clusters.cluster_slice(0), &[0, 1, 2]);
        assert_eq!(env_clusters.cluster_slice(1), &[3]);

        // Geometry intersects merges l1 and l3 (crossing), while l2 is actually crossed by l3 too!
        // Let's also check just [l1, l2] directly.
        let pair_gc: Geometry = gf
            .create_geometry_collection(vec![
                make_diag_line(&gf, 0.0, 0.0, 10.0, 10.0),
                make_diag_line(&gf, 1.0, 0.0, 11.0, 10.0),
            ])
            .into();
        let env_pair = EnvelopeIntersectsClusterFinder::new()
            .cluster_geometry(&pair_gc)
            .unwrap();
        assert_eq!(env_pair.num_clusters(), 1);

        let geom_pair = GeometryIntersectsClusterFinder::new()
            .cluster_geometry(&pair_gc)
            .unwrap();
        assert_eq!(geom_pair.num_clusters(), 2);

        // Distance between parallel diagonals is 1 / sqrt(2) ~= 0.70710678.
        let dist_too_small = GeometryDistanceClusterFinder::new(0.7)
            .cluster_geometry(&pair_gc)
            .unwrap();
        assert_eq!(dist_too_small.num_clusters(), 2);

        let dist_enough = GeometryDistanceClusterFinder::new(0.71)
            .cluster_geometry(&pair_gc)
            .unwrap();
        assert_eq!(dist_enough.num_clusters(), 1);
    }

    #[test]
    fn envelope_distance_and_curved_support() {
        let gf = GeometryFactory::new();
        // Three boxes at x=[0,1], x=[3,4] (gap 2), x=[10,11] (gap 6)
        let b0: Geometry = make_square(&gf, 0.0, 0.0, 1.0).into();
        let b1: Geometry = make_square(&gf, 3.0, 0.0, 1.0).into();
        let b2: Geometry = make_square(&gf, 10.0, 0.0, 1.0).into();
        let empty: Geometry = gf.create_empty_polygon(false, false).into();
        let gc: Geometry = gf
            .create_geometry_collection(vec![b0, b1, b2, empty])
            .into();

        // Threshold 1.99: all separate (including empty singleton)
        let c1 = EnvelopeDistanceClusterFinder::new(1.99)
            .cluster_geometry(&gc)
            .unwrap();
        assert_eq!(c1.num_clusters(), 4);

        // Threshold 2.0: b0 and b1 merge; b2 and empty stay separate
        let c2 = EnvelopeDistanceClusterFinder::new(2.0)
            .cluster_geometry(&gc)
            .unwrap();
        assert_eq!(c2.num_clusters(), 3);
        assert_eq!(c2.cluster_ids()[0], c2.cluster_ids()[1]);
        assert_ne!(c2.cluster_ids()[0], c2.cluster_ids()[2]);
        assert_ne!(c2.cluster_ids()[0], c2.cluster_ids()[3]);

        // Negative distance joins nothing
        let c_neg = EnvelopeDistanceClusterFinder::new(-1.0)
            .cluster_geometry(&gc)
            .unwrap();
        assert_eq!(c_neg.num_clusters(), 4);

        // Curved geometries work with envelope finders, rejected cleanly by geometry finders
        let cs1: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        let cs2: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.5, 0.0),
                CoordinateXY::new(2.5, 1.0),
                CoordinateXY::new(3.5, 0.0),
            ]))
            .unwrap()
            .into();
        let curved_gc: Geometry = gf.create_geometry_collection(vec![cs1, cs2]).into();

        let env_curved = EnvelopeIntersectsClusterFinder::new()
            .cluster_geometry(&curved_gc)
            .unwrap();
        assert_eq!(env_curved.num_clusters(), 1);

        assert!(GeometryIntersectsClusterFinder::new()
            .cluster_geometry(&curved_gc)
            .is_err());
        assert!(GeometryDistanceClusterFinder::new(1.0)
            .cluster_geometry(&curved_gc)
            .is_err());
    }

    #[test]
    fn cluster_to_vector_and_collection_and_disjoint_operation() {
        let gf = GeometryFactory::with_srid(3857);
        // Two overlapping squares in cluster A, two overlapping squares in cluster B
        let s1 = make_square(&gf, 0.0, 0.0, 4.0);
        let s2 = make_square(&gf, 2.0, 0.0, 4.0);
        let s3 = make_square(&gf, 20.0, 0.0, 4.0);
        let s4 = make_square(&gf, 22.0, 0.0, 4.0);

        let mp: Geometry = gf
            .create_multi_polygon(vec![s1.clone(), s3.clone(), s2.clone(), s4.clone()])
            .into();

        let finder = GeometryIntersectsClusterFinder::new();
        let vec_borrowed = finder.cluster_to_vector(&mp).unwrap();
        let vec_owned = finder.cluster_to_vector_owned(mp.clone()).unwrap();
        assert_eq!(vec_borrowed.len(), 2);
        assert_eq!(vec_owned.len(), 2);
        for (a, b) in vec_borrowed.iter().zip(vec_owned.iter()) {
            assert!(a.equals_identical(b));
            assert_eq!(a.geometry_type_id(), GeometryTypeId::MultiPolygon);
            assert_eq!(a.srid(), 3857);
        }

        let coll = finder.cluster_to_collection(&mp).unwrap();
        assert_eq!(coll.geometry_type_id(), GeometryTypeId::GeometryCollection);
        assert_eq!(coll.num_geometries(), 2);

        // DisjointOperation union over disjoint subsets (also via dyn AbstractClusterFinder)
        let dyn_finder: &dyn AbstractClusterFinder = &finder;
        let op = DisjointOperation::new(dyn_finder).with_split_inputs(true);
        let mut union_calls = 0usize;
        let unioned = op
            .process_disjoint_subsets(&mp, |subset| {
                union_calls += 1;
                UnaryUnionOp::union_geometry(subset)
            })
            .unwrap();
        assert_eq!(union_calls, 2);
        assert_eq!(unioned.geometry_type_id(), GeometryTypeId::MultiPolygon);
        assert_eq!(unioned.num_geometries(), 2);
        // Each merged cluster is 6x4 = 24 -> total area 48
        assert!((unioned.area() - 48.0).abs() < 1e-10);
    }

    #[test]
    fn geometry_distance_scaling_1500_points_and_multithreaded() {
        let gf = GeometryFactory::new();
        // 30 well-separated clusters of 50 points each = 1,500 points
        let mut pts = Vec::with_capacity(1_500);
        for c in 0..30usize {
            let cx = (c % 6) as f64 * 100.0;
            let cy = (c / 6) as f64 * 100.0;
            for k in 0..50usize {
                let dx = (k % 10) as f64 * 0.5;
                let dy = (k / 10) as f64 * 0.5;
                pts.push(gf.create_point_xy(CoordinateXY::new(cx + dx, cy + dy)));
            }
        }
        let mp: Geometry = gf.create_multi_point(pts).into();

        let finder = GeometryDistanceClusterFinder::new(0.6);
        let baseline = finder.cluster_geometry(&mp).unwrap();
        assert_eq!(baseline.num_clusters(), 30);
        for cluster in baseline.iter() {
            assert_eq!(cluster.len(), 50);
        }

        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4)
                .map(|_| s.spawn(|| finder.cluster_geometry(&mp).unwrap()))
                .collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }

    #[test]
    fn custom_finder_default_process_and_slice_apis() {
        struct AlwaysJoinFinder;
        impl AbstractClusterFinder for AlwaysJoinFinder {
            fn query_envelope(&self, a: GeometryRef<'_>) -> Envelope {
                let mut env = *a.envelope_internal();
                env.expand_by_distance(100.0);
                env
            }
            fn should_join(&self, _a: GeometryRef<'_>, _b: GeometryRef<'_>) -> GeosResult<bool> {
                Ok(true)
            }
        }

        let gf = GeometryFactory::new();
        let g0: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        let g1: Geometry = gf.create_point_xy(CoordinateXY::new(5.0, 0.0)).into();
        let g2: Geometry = gf.create_point_xy(CoordinateXY::new(10.0, 0.0)).into();

        let finder = AlwaysJoinFinder;
        let c_refs = finder.cluster(&[&g0, &g1, &g2]).unwrap();
        let c_slice = finder
            .cluster_slice(&[g0.clone(), g1.clone(), g2.clone()])
            .unwrap();
        assert_eq!(c_refs, c_slice);
        assert_eq!(c_refs.num_clusters(), 1);
        assert_eq!(c_refs.cluster_slice(0), &[0, 1, 2]);

        let gc: Geometry = gf.create_geometry_collection(vec![g0, g1, g2]).into();
        let owned_coll = finder.cluster_to_collection_owned(gc).unwrap();
        assert_eq!(owned_coll.num_geometries(), 1);
        assert_eq!(
            owned_coll.geometry_n(0).unwrap().geometry_type_id(),
            GeometryTypeId::MultiPoint
        );

        // DisjointOperation single-geometry fast path
        let single: Geometry = make_square(&gf, 0.0, 0.0, 2.0).into();
        let geom_finder = GeometryIntersectsClusterFinder::new();
        let op = DisjointOperation::new(&geom_finder);
        let mut called = 0usize;
        let out = op
            .process_disjoint_subsets(&single, |g| {
                called += 1;
                Ok(g.clone())
            })
            .unwrap();
        assert_eq!(called, 1);
        assert!(out.equals_identical(&single));
    }
}
