//! Unary union, point-geometry union, and disjoint-subset union operations
//! matching GEOS 3.15.1:
//! - [`PointGeometryUnion`] (`PointGeometryUnion.h`, `PointGeometryUnion.cpp`)
//! - [`UnaryUnionOp`] (`UnaryUnionOp.h`, `UnaryUnionOp.cpp`)
//! - [`DisjointSubsetUnion`] (`DisjointSubsetUnion.h`)

use std::collections::BTreeMap;

use crate::algorithm::PointLocator;
use crate::core::util::ProgressFn;
use crate::core::{CoordKey2D, CoordinateXYZM, GeosError, GeosResult, Location};
use crate::geom::{Geometry, GeometryCombiner, GeometryFactory, GeometryRef, Point};
use crate::index::TemplateSTRtree;
use crate::relate::{PreparedGeometry, PreparedGeometryFactory};

use crate::overlay::heuristic::heuristic_overlay_binary;
use crate::overlay::overlayng::label::OverlayOpCode;

use super::cascaded::{CascadedPolygonUnion, ClassicUnionStrategy};
use super::UnionStrategy;

// ============================================================================
// PointGeometryUnion
// ============================================================================

/// Computes the union of a puntal geometry (`Point` or `MultiPoint`) with another
/// arbitrary [`Geometry`] (`geos::operation::geounion::PointGeometryUnion`).
///
/// Only points lying in the exterior of `other_geom` are retained (deduplicated
/// by 2D `(x, y)` coordinates) and combined with `other_geom`.
pub struct PointGeometryUnion<'a> {
    point_geom: &'a Geometry,
    other_geom: &'a Geometry,
    geom_fact: GeometryFactory,
}

impl<'a> PointGeometryUnion<'a> {
    /// Creates a [`PointGeometryUnion`] for `point_geom` and `other_geom`.
    #[inline]
    pub fn new(point_geom: &'a Geometry, other_geom: &'a Geometry) -> Self {
        Self {
            point_geom,
            other_geom,
            geom_fact: other_geom.factory(),
        }
    }

    /// Static convenience wrapper (`PointGeometryUnion::Union(pointGeom, otherGeom)`).
    #[inline]
    pub fn union_geoms(point_geom: &Geometry, other_geom: &Geometry) -> GeosResult<Geometry> {
        PointGeometryUnion::new(point_geom, other_geom).union()
    }

    /// Computes the union (`PointGeometryUnion::Union()`).
    pub fn union(&self) -> GeosResult<Geometry> {
        let locator = PointLocator::new();
        // Ordered map keyed by 2D (x, y) eliminates duplicates deterministically,
        // matching C++ std::set<CoordinateXYZM>.
        let mut exterior_coords: BTreeMap<CoordKey2D, CoordinateXYZM> = BTreeMap::new();

        for i in 0..self.point_geom.num_geometries() {
            let Some(GeometryRef::Point(point)) = self.point_geom.geometry_n(i) else {
                return Err(GeosError::illegal_argument(
                    "PointGeometryUnion requires a puntal geometry",
                ));
            };

            if point.is_empty() {
                continue;
            }

            if let Some(coord) = point.coordinate() {
                let loc = locator.locate(&coord, self.other_geom);
                if loc == Location::Exterior {
                    let pt_zm = point.coordinates_ro().get_xyzm(0);
                    exterior_coords
                        .entry(CoordKey2D::from_coord(&coord))
                        .or_insert(pt_zm);
                }
            }
        }

        // If no points lie in the exterior, return a clone of other_geom.
        if exterior_coords.is_empty() {
            return Ok(self.other_geom.clone());
        }

        // Build a Point or MultiPoint using other_geom's GeometryFactory.
        let pts: Vec<Point> = exterior_coords
            .into_values()
            .map(|pt_zm| self.geom_fact.create_point_xyzm(pt_zm))
            .collect();
        let pt_comp = self.geom_fact.build_geometry_from_points(pts);

        GeometryCombiner::combine2(pt_comp, self.other_geom.clone())
    }
}

// ============================================================================
// UnaryUnionOp
// ============================================================================

/// Unions a single [`Geometry`] (which may be a homogeneous or heterogeneous
/// collection) or an arbitrary collection of geometries together
/// (`geos::operation::geounion::UnaryUnionOp`).
///
/// Extracts atomic components by dimension (`Surface`, `Curve`, `Point`), unions
/// polygons via [`CascadedPolygonUnion`], nodes/dissolves linear and puntal
/// linework via the configured [`UnionStrategy`], and combines dimensions in
/// `lines + polygons` followed by [`PointGeometryUnion`].
pub struct UnaryUnionOp<'a> {
    polygons: Vec<Geometry>,
    lines: Vec<Geometry>,
    points: Vec<Geometry>,
    geom_fact: Option<GeometryFactory>,
    union_function: Option<&'a dyn UnionStrategy>,
    default_union_function: ClassicUnionStrategy,
}

impl<'a> UnaryUnionOp<'a> {
    /// Creates a [`UnaryUnionOp`] from a single [`Geometry`].
    pub fn from_geometry(geom: &Geometry) -> Self {
        let mut op = Self {
            polygons: Vec::new(),
            lines: Vec::new(),
            points: Vec::new(),
            geom_fact: Some(geom.factory()),
            union_function: None,
            default_union_function: ClassicUnionStrategy,
        };
        op.extract(geom.as_ref());
        op
    }

    /// Creates a [`UnaryUnionOp`] from an iterator of [`Geometry`] references.
    ///
    /// If the iterator is empty, [`Self::union`] returns `Ok(None)` (matching C++
    /// `UnaryUnionOp::Union(geoms)` returning `nullptr` when no factory is known).
    pub fn from_geometries<'b>(geoms: impl IntoIterator<Item = &'b Geometry>) -> Self {
        let mut op = Self {
            polygons: Vec::new(),
            lines: Vec::new(),
            points: Vec::new(),
            geom_fact: None,
            union_function: None,
            default_union_function: ClassicUnionStrategy,
        };
        for g in geoms {
            op.extract(g.as_ref());
        }
        op
    }

    /// Creates a [`UnaryUnionOp`] from an iterator of [`Geometry`] references
    /// and an explicit [`GeometryFactory`].
    ///
    /// If the iterator is empty, [`Self::union`] returns an empty
    /// `GeometryCollection` constructed with `geom_fact`.
    pub fn from_geometries_with_factory<'b>(
        geoms: impl IntoIterator<Item = &'b Geometry>,
        geom_fact: GeometryFactory,
    ) -> Self {
        let mut op = Self {
            polygons: Vec::new(),
            lines: Vec::new(),
            points: Vec::new(),
            geom_fact: Some(geom_fact),
            union_function: None,
            default_union_function: ClassicUnionStrategy,
        };
        for g in geoms {
            op.extract(g.as_ref());
        }
        op
    }

    /// Sets the [`UnionStrategy`] used for binary and unary overlay steps
    /// (`UnaryUnionOp::setUnionFunction`).
    #[inline]
    pub fn set_union_function(&mut self, union_fun: &'a dyn UnionStrategy) {
        self.union_function = Some(union_fun);
    }

    /// Builder-style setter for the [`UnionStrategy`].
    #[inline]
    pub fn with_union_function(mut self, union_fun: &'a dyn UnionStrategy) -> Self {
        self.union_function = Some(union_fun);
        self
    }

    /// Static convenience wrapper unioning a single [`Geometry`]
    /// (`UnaryUnionOp::Union(const Geometry&, nullptr)`).
    #[inline]
    pub fn union_geometry(geom: &Geometry) -> GeosResult<Geometry> {
        Self::union_geometry_with_progress(geom, None)
    }

    /// Static convenience wrapper unioning a single [`Geometry`] with progress
    /// reporting (`UnaryUnionOp::Union(const Geometry&, ProgressFunction*)`).
    #[inline]
    pub fn union_geometry_with_progress(
        geom: &Geometry,
        progress: Option<ProgressFn<'_>>,
    ) -> GeosResult<Geometry> {
        let res = Self::from_geometry(geom).union_with_progress(progress)?;
        Ok(res.unwrap_or_else(|| geom.factory().create_empty_geometry_collection().into()))
    }

    /// Static convenience wrapper unioning a single [`Geometry`] with a custom
    /// [`UnionStrategy`] and optional progress callback.
    #[inline]
    pub fn union_geometry_with_strategy(
        geom: &Geometry,
        strategy: &dyn UnionStrategy,
        progress: Option<ProgressFn<'_>>,
    ) -> GeosResult<Geometry> {
        let res = UnaryUnionOp::from_geometry(geom)
            .with_union_function(strategy)
            .union_with_progress(progress)?;
        Ok(res.unwrap_or_else(|| geom.factory().create_empty_geometry_collection().into()))
    }

    /// Static convenience wrapper unioning an iterator of [`Geometry`] references
    /// (`UnaryUnionOp::Union(const T& geoms)`).
    ///
    /// Returns `Ok(None)` when `geoms` is empty.
    #[inline]
    pub fn union_geometries<'b>(
        geoms: impl IntoIterator<Item = &'b Geometry>,
    ) -> GeosResult<Option<Geometry>> {
        Self::from_geometries(geoms).union()
    }

    /// Static convenience wrapper unioning an iterator of [`Geometry`] references
    /// with an explicit [`GeometryFactory`] (`UnaryUnionOp::Union(geoms, geomFact)`).
    #[inline]
    pub fn union_geometries_with_factory<'b>(
        geoms: impl IntoIterator<Item = &'b Geometry>,
        geom_fact: GeometryFactory,
    ) -> GeosResult<Geometry> {
        let res = Self::from_geometries_with_factory(geoms, geom_fact).union()?;
        Ok(res.unwrap_or_else(|| geom_fact.create_empty_geometry_collection().into()))
    }

    /// Computes the union of the extracted geometries (`UnaryUnionOp::Union(nullptr)`).
    ///
    /// Returns `Ok(None)` only when constructed from an empty collection with no
    /// [`GeometryFactory`]; otherwise returns `Ok(Some(geom))` (an empty
    /// `GeometryCollection` if no non-empty inputs were present).
    #[inline]
    pub fn union(&self) -> GeosResult<Option<Geometry>> {
        self.union_with_progress(None)
    }

    /// Computes the union of the extracted geometries, reporting progress to
    /// `progress` if supplied (`UnaryUnionOp::Union(ProgressFunction*)`).
    pub fn union_with_progress(
        &self,
        mut progress: Option<ProgressFn<'_>>,
    ) -> GeosResult<Option<Geometry>> {
        let Some(gf) = self.geom_fact else {
            return Ok(None);
        };

        let strategy = self.strategy();
        let mut empty_cache: Option<Geometry> = None;

        // Points and lines each require only a single overlay call because OGC allows
        // self-intersecting MultiPoint and MultiLineString inputs.
        let union_points = if !self.points.is_empty() {
            let pt_geom = gf.build_geometry(self.points.clone())?;
            Some(Self::union_no_opt(
                &pt_geom,
                &gf,
                &mut empty_cache,
                strategy,
            )?)
        } else {
            None
        };

        let union_lines = if !self.lines.is_empty() {
            let combined_lines = gf.build_geometry(self.lines.clone())?;
            Some(Self::union_no_opt(
                &combined_lines,
                &gf,
                &mut empty_cache,
                strategy,
            )?)
        } else {
            None
        };

        let union_polygons = if !self.polygons.is_empty() {
            CascadedPolygonUnion::union_geometries_with_strategy(
                &self.polygons,
                strategy,
                progress.take(),
            )?
        } else {
            None
        };

        // Union lines and polygons first so PointGeometryUnion can locate points
        // efficiently against the combined lineal/areal geometry.
        let union_la = Self::union_with_null(union_lines, union_polygons)?;

        let ret = match (union_points, union_la) {
            (None, None) => gf.create_empty_geometry_collection().into(),
            (Some(pts), None) => pts,
            (None, Some(la)) => la,
            (Some(pts), Some(la)) => PointGeometryUnion::union_geoms(&pts, &la)?,
        };

        if self.polygons.is_empty() {
            if let Some(cb) = progress.as_mut() {
                (*cb)(1.0, Some(""))?;
            }
        }

        Ok(Some(ret))
    }

    #[inline]
    fn strategy(&self) -> &dyn UnionStrategy {
        self.union_function.unwrap_or(&self.default_union_function)
    }

    fn extract(&mut self, geom: GeometryRef<'_>) {
        if self.geom_fact.is_none() {
            self.geom_fact = Some(geom.factory());
        }

        match geom {
            GeometryRef::Polygon(p) => self.polygons.push(Geometry::Polygon(p.clone())),
            GeometryRef::CurvePolygon(cp) => self.polygons.push(Geometry::CurvePolygon(cp.clone())),
            GeometryRef::LineString(ls) => self.lines.push(Geometry::LineString(ls.clone())),
            GeometryRef::LinearRing(lr) => self.lines.push(Geometry::LinearRing(lr.clone())),
            GeometryRef::CircularString(cs) => {
                self.lines.push(Geometry::CircularString(cs.clone()))
            }
            GeometryRef::CompoundCurve(cc) => self.lines.push(Geometry::CompoundCurve(cc.clone())),
            GeometryRef::Point(pt) => self.points.push(Geometry::Point(pt.clone())),
            GeometryRef::MultiPoint(_)
            | GeometryRef::MultiLineString(_)
            | GeometryRef::MultiPolygon(_)
            | GeometryRef::MultiCurve(_)
            | GeometryRef::MultiSurface(_)
            | GeometryRef::GeometryCollection(_) => {
                for i in 0..geom.num_geometries() {
                    if let Some(sub) = geom.geometry_n(i) {
                        self.extract(sub);
                    }
                }
            }
        }
    }

    fn union_no_opt(
        g0: &Geometry,
        gf: &GeometryFactory,
        empty_cache: &mut Option<Geometry>,
        strategy: &dyn UnionStrategy,
    ) -> GeosResult<Geometry> {
        let empty = empty_cache.get_or_insert_with(|| gf.create_empty_geometry_collection().into());
        strategy.union(g0, empty)
    }

    fn union_with_null(g0: Option<Geometry>, g1: Option<Geometry>) -> GeosResult<Option<Geometry>> {
        match (g0, g1) {
            (None, None) => Ok(None),
            (None, Some(b)) => Ok(Some(b)),
            (Some(a), None) => Ok(Some(a)),
            (Some(a), Some(b)) => Ok(Some(heuristic_overlay_binary(
                &a,
                &b,
                OverlayOpCode::Union,
            )?)),
        }
    }
}

// ============================================================================
// DisjointSubsetUnion
// ============================================================================

/// Performs a unary union on a geometry by partitioning its flattened atomic
/// components into spatially disjoint connected subsets (via STRtree-indexed
/// intersection clustering with [`PreparedGeometry`]), unioning each subset
/// independently via [`UnaryUnionOp`], and flattening the disjoint results
/// (`geos::operation::geounion::DisjointSubsetUnion`).
pub struct DisjointSubsetUnion;

impl DisjointSubsetUnion {
    /// Computes the disjoint-subset unary union of `g`
    /// (`DisjointSubsetUnion::Union(const Geometry*)`).
    pub fn union(g: &Geometry) -> GeosResult<Geometry> {
        if g.num_geometries() == 1 {
            return UnaryUnionOp::union_geometry(g);
        }

        let gf = g.factory();
        let flattened = flatten_geometry(g.clone())?;
        let components = extract_top_level_components(flattened);
        if components.is_empty() {
            return Ok(gf.create_empty_geometry_collection().into());
        }

        // Cluster components by exact intersection using STRtree + UnionFind + PreparedGeometry,
        // matching GeometryIntersectsClusterFinder + AbstractClusterFinder + DisjointOperation.
        let clusters = cluster_by_intersects(&components)?;

        // Move components out by index into their respective clusters without extra clones.
        let mut slots: Vec<Option<Geometry>> = components.into_iter().map(Some).collect();
        let mut unioned_subsets = Vec::with_capacity(clusters.len());

        for cluster_indices in clusters {
            let mut subset_geoms = Vec::with_capacity(cluster_indices.len());
            for idx in cluster_indices {
                if let Some(geom) = slots[idx].take() {
                    subset_geoms.push(geom);
                }
            }
            let subset = gf.build_geometry(subset_geoms)?;
            let unioned = UnaryUnionOp::union_geometry(&subset)?;
            unioned_subsets.push(unioned);
        }

        let coll: Geometry = gf.create_geometry_collection(unioned_subsets).into();
        flatten_geometry(coll)
    }
}

/// Flattens nested collections into the narrowest single/multi/collection geometry,
/// matching `geos::operation::cluster::GeometryFlattener::flatten`.
fn flatten_geometry(g: Geometry) -> GeosResult<Geometry> {
    if !g.is_collection() {
        return Ok(g);
    }

    let gf = g.factory();
    if g.is_empty() {
        // Normalize empty collections with nested empty children to a clean empty collection.
        if g.num_geometries() == 0 {
            return Ok(g);
        }
        return Ok(gf.create_empty_geometry_collection().into());
    }

    let mut components = Vec::new();
    flatten_into(g, &mut components);
    gf.build_geometry(components)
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
            for c in mc.into_geometries() {
                components.push(c.into());
            }
        }
        Geometry::MultiSurface(ms) => {
            for s in ms.into_geometries() {
                components.push(s.into());
            }
        }
        Geometry::GeometryCollection(gc) => {
            for sub in gc.into_geometries() {
                flatten_into(sub, components);
            }
        }
        atomic => components.push(atomic),
    }
}

fn extract_top_level_components(g: Geometry) -> Vec<Geometry> {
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

/// Disjoint-set (Union-Find) matching `geos::operation::cluster::UnionFind`.
struct UnionFind {
    parent: Vec<usize>,
    sizes: Vec<usize>,
}

impl UnionFind {
    fn new(n: usize) -> Self {
        Self {
            parent: (0..n).collect(),
            sizes: vec![1; n],
        }
    }

    fn find(&mut self, mut i: usize) -> usize {
        let mut root = i;
        while self.parent[root] != root {
            root = self.parent[root];
        }
        while i != root {
            let next = self.parent[i];
            self.parent[i] = root;
            i = next;
        }
        root
    }

    #[inline]
    fn different(&mut self, i: usize, j: usize) -> bool {
        i != j && self.find(i) != self.find(j)
    }

    fn join(&mut self, i: usize, j: usize) {
        let mut a = self.find(i);
        let mut b = self.find(j);
        if a == b {
            return;
        }
        if self.sizes[b] > self.sizes[a] || (self.sizes[a] == self.sizes[b] && b <= a) {
            std::mem::swap(&mut a, &mut b);
        }
        self.parent[a] = b;
        self.sizes[b] += self.sizes[a];
        self.sizes[a] = 0;
    }

    fn into_clusters(mut self) -> Vec<Vec<usize>> {
        let n = self.parent.len();
        let mut grouped: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for idx in 0..n {
            let root = self.find(idx);
            grouped.entry(root).or_default().push(idx);
        }
        grouped.into_values().collect()
    }
}

/// Clusters `components` by geometric intersection using `TemplateSTRtree`,
/// `PreparedGeometry`, and `UnionFind`, mirroring
/// `AbstractClusterFinder::process` + `GeometryIntersectsClusterFinder`.
fn cluster_by_intersects(components: &[Geometry]) -> GeosResult<Vec<Vec<usize>>> {
    let n = components.len();
    let mut tree = TemplateSTRtree::<usize>::with_capacities(10, n)?;
    for (i, g) in components.iter().enumerate() {
        tree.insert(g.envelope_internal(), i);
    }
    tree.build();

    let mut uf = UnionFind::new(n);
    let mut hits: Vec<&usize> = Vec::new();
    let mut hit_indices: Vec<usize> = Vec::new();

    for (i, gi) in components.iter().enumerate() {
        let env_i = gi.envelope_internal();
        if env_i.is_null() {
            continue;
        }

        hits.clear();
        tree.query_built(env_i, &mut hits);

        hit_indices.clear();
        hit_indices.extend(hits.iter().map(|&&idx| idx));

        // Sort candidates by envelope area so simpler intersection tests run first,
        // matching AbstractClusterFinder::process.
        hit_indices.sort_by(|&a, &b| {
            components[a]
                .envelope_internal()
                .area()
                .total_cmp(&components[b].envelope_internal().area())
        });

        let mut prep_i: Option<PreparedGeometry<'_>> = None;
        let pts_i = gi.num_points();

        for &j in &hit_indices {
            if uf.different(i, j) {
                let gj = &components[j];
                // Only test with the more complex geometry on the LHS so it benefits from preparation.
                if pts_i >= gj.num_points() {
                    let prep = match prep_i.as_ref() {
                        Some(p) => p,
                        None => prep_i.insert(PreparedGeometryFactory::prepare(gi)?),
                    };
                    if prep.intersects(gj)? {
                        uf.join(i, j);
                    }
                }
            }
        }
    }

    Ok(uf.into_clusters())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY, PrecisionModel};
    use crate::geom::{GeometryTypeId, Polygon};

    use crate::overlay::overlayng::robust::NGUnionStrategy;

    fn square(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Geometry {
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
            CoordinateXY::new(x0, y0),
            CoordinateXY::new(x0, y1),
            CoordinateXY::new(x1, y1),
            CoordinateXY::new(x1, y0),
            CoordinateXY::new(x0, y0),
        ]))
        .unwrap()
        .into()
    }

    fn square_poly(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Polygon {
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
            CoordinateXY::new(x0, y0),
            CoordinateXY::new(x0, y1),
            CoordinateXY::new(x1, y1),
            CoordinateXY::new(x1, y0),
            CoordinateXY::new(x0, y0),
        ]))
        .unwrap()
    }

    #[test]
    fn point_geometry_union_deduplicates_filters_and_preserves_zm() {
        let gf = GeometryFactory::with_srid(4326);
        let poly = square(&gf, 0.0, 0.0, 10.0, 10.0);

        let mp: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xyzm(CoordinateXYZM::new(5.0, 5.0, 1.0, 2.0)), // interior -> dropped
                gf.create_point_xyzm(CoordinateXYZM::new(0.0, 5.0, 3.0, 4.0)), // boundary -> dropped
                gf.create_point_xyzm(CoordinateXYZM::new(20.0, 20.0, 7.0, 9.0)), // exterior -> kept
                gf.create_point_xyzm(CoordinateXYZM::new(20.0, 20.0, 99.0, 88.0)), // dup -> dropped
                gf.create_empty_point(true, true),                             // empty -> skipped
            ])
            .into();

        let u = PointGeometryUnion::union_geoms(&mp, &poly).unwrap();
        assert_eq!(u.geometry_type_id(), GeometryTypeId::GeometryCollection);
        assert_eq!(u.num_geometries(), 2);
        assert_eq!(u.srid(), 4326);

        let pt_sub = u.geometry_n(0).unwrap();
        let GeometryRef::Point(pt) = pt_sub else {
            panic!("expected Point component");
        };
        assert_eq!(pt.coordinate(), Some(CoordinateXY::new(20.0, 20.0)));
        assert_eq!(pt.z().unwrap(), 7.0);
        assert_eq!(pt.m().unwrap(), 9.0);

        // All points inside polygon -> returns polygon unchanged
        let inside: Geometry = gf.create_point_xy(CoordinateXY::new(3.0, 3.0)).into();
        let u_inside = PointGeometryUnion::union_geoms(&inside, &poly).unwrap();
        assert_eq!(u_inside.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((u_inside.area() - 100.0).abs() < 1e-12);

        // Non-puntal first argument returns clean IllegalArgument error
        assert!(PointGeometryUnion::union_geoms(&poly, &poly).is_err());
    }

    #[test]
    fn unary_union_op_empty_homogeneous_heterogeneous_and_custom_strategy() {
        let gf = GeometryFactory::new();

        // Empty iterator without factory -> None
        let empty_slice: &[&Geometry] = &[];
        assert!(UnaryUnionOp::union_geometries(empty_slice.iter().copied())
            .unwrap()
            .is_none());

        // Empty iterator with factory -> GEOMETRYCOLLECTION EMPTY
        let empty_gc =
            UnaryUnionOp::union_geometries_with_factory(empty_slice.iter().copied(), gf).unwrap();
        assert_eq!(
            empty_gc.geometry_type_id(),
            GeometryTypeId::GeometryCollection
        );
        assert!(empty_gc.is_empty());

        // Crossing lines get noded & duplicate segments dissolved
        let l1: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap()
            .into();
        let l2: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, -5.0),
                CoordinateXY::new(5.0, 5.0),
            ]))
            .unwrap()
            .into();
        let l3: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
            ]))
            .unwrap()
            .into();

        let mut progress_called = false;
        let mut cb = |ratio: f64, _msg: Option<&str>| -> GeosResult<()> {
            assert!((ratio - 1.0).abs() < 1e-12);
            progress_called = true;
            Ok(())
        };
        let mls: Geometry = gf
            .create_multi_line_string(vec![
                l1.as_line_string().unwrap().clone(),
                l2.as_line_string().unwrap().clone(),
                l3.as_line_string().unwrap().clone(),
            ])
            .into();
        let u_lines = UnaryUnionOp::union_geometry_with_progress(&mls, Some(&mut cb)).unwrap();
        assert!(progress_called);
        assert_eq!(u_lines.num_geometries(), 4);
        assert!((u_lines.length() - 20.0).abs() < 1e-12);

        // Heterogeneous collection with points + lines + polygons
        let poly = square(&gf, 0.0, 0.0, 10.0, 10.0);
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 5.0),
                CoordinateXY::new(20.0, 5.0),
            ]))
            .unwrap()
            .into();
        let pt_in: Geometry = gf.create_point_xy(CoordinateXY::new(2.0, 2.0)).into();
        let pt_out: Geometry = gf.create_point_xy(CoordinateXY::new(30.0, 30.0)).into();
        let gc: Geometry = gf
            .create_geometry_collection(vec![poly, line, pt_in, pt_out])
            .into();
        let u_het = UnaryUnionOp::union_geometry(&gc).unwrap();
        assert_eq!(u_het.geometry_type_id(), GeometryTypeId::GeometryCollection);
        assert_eq!(u_het.num_geometries(), 3);
        assert!((u_het.area() - 100.0).abs() < 1e-12);

        // Custom NGUnionStrategy with fixed PrecisionModel
        let p_a = square(&gf, 0.1, 0.1, 10.1, 10.1);
        let p_b = square(&gf, 5.1, 0.1, 15.1, 10.1);
        let strat = NGUnionStrategy::new(PrecisionModel::fixed(1.0));
        let u_fixed = UnaryUnionOp::union_geometry_with_strategy(
            &gf.create_geometry_collection(vec![p_a, p_b]).into(),
            &strat,
            None,
        )
        .unwrap();
        assert_eq!(u_fixed.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((u_fixed.area() - 150.0).abs() < 1e-12);
    }

    #[test]
    fn disjoint_subset_union_clusters_nested_and_empty_geometries() {
        let gf = GeometryFactory::new();

        // Empty MultiPolygon -> GEOMETRYCOLLECTION EMPTY
        let empty_mp: Geometry = gf.create_empty_multi_polygon().into();
        let u_empty = DisjointSubsetUnion::union(&empty_mp).unwrap();
        assert!(u_empty.is_empty());

        // Single polygon -> Polygon
        let single = square(&gf, 0.0, 0.0, 4.0, 4.0);
        let u_single = DisjointSubsetUnion::union(&single).unwrap();
        assert_eq!(u_single.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((u_single.area() - 16.0).abs() < 1e-12);

        // Three disjoint clusters of overlapping polygons nested inside a GeometryCollection:
        // Cluster 1: [0..10]x[0..10] U [5..15]x[0..10] -> area 150
        // Cluster 2: [50..60]x[50..60] U [55..65]x[55..65] -> area 175
        // Cluster 3: [100..105]x[0..5] (singleton) -> area 25
        let c1: Geometry = gf
            .create_multi_polygon(vec![
                square_poly(&gf, 0.0, 0.0, 10.0, 10.0),
                square_poly(&gf, 5.0, 0.0, 15.0, 10.0),
            ])
            .into();
        let c2_a = square(&gf, 50.0, 50.0, 60.0, 60.0);
        let c2_b = square(&gf, 55.0, 55.0, 65.0, 65.0);
        let c3 = square(&gf, 100.0, 0.0, 105.0, 5.0);

        let nested: Geometry = gf
            .create_geometry_collection(vec![c1, c2_a, c2_b, c3])
            .into();
        let u_disjoint = DisjointSubsetUnion::union(&nested).unwrap();
        assert_eq!(u_disjoint.geometry_type_id(), GeometryTypeId::MultiPolygon);
        assert_eq!(u_disjoint.num_geometries(), 3);
        assert!((u_disjoint.area() - 350.0).abs() < 1e-12);

        // Verify parity with UnaryUnionOp
        let u_unary = UnaryUnionOp::union_geometry(&nested).unwrap();
        assert!((u_disjoint.area() - u_unary.area()).abs() < 1e-12);
        assert_eq!(u_disjoint.num_geometries(), u_unary.num_geometries());
    }

    #[test]
    fn disjoint_subset_union_many_clusters_and_multithreaded_determinism() {
        let run = || -> (usize, f64) {
            let gf = GeometryFactory::new();
            let mut polys = Vec::with_capacity(200);
            // 100 disjoint clusters of 2 overlapping squares each
            for cluster in 0..100 {
                let bx = (cluster % 10) as f64 * 20.0;
                let by = (cluster / 10) as f64 * 20.0;
                polys.push(square_poly(&gf, bx, by, bx + 4.0, by + 4.0));
                polys.push(square_poly(&gf, bx + 2.0, by, bx + 6.0, by + 4.0));
            }
            let mp: Geometry = gf.create_multi_polygon(polys).into();
            let res = DisjointSubsetUnion::union(&mp).unwrap();
            (res.num_geometries(), res.area())
        };

        let baseline = run();
        assert_eq!(baseline.0, 100);
        assert!((baseline.1 - 2400.0).abs() < 1e-10);

        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }
}
