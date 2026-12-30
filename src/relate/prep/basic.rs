//! Base implementation for prepared geometries (`geos::geom::prep::BasicPreparedGeometry`)
//! matching GEOS 3.15.1 (`include/geos/geom/prep/BasicPreparedGeometry.h` and
//! `src/geom/prep/BasicPreparedGeometry.cpp`).

use std::borrow::Cow;
use std::fmt;
use std::sync::Mutex;

use crate::algorithm::{DistanceOp, PointLocator};
use crate::core::{
    BoundaryNodeRule, CoordinateSequence, CoordinateXY, GeosResult, IntersectionMatrix,
};
use crate::geom::{ComponentCoordinateExtracter, Geometry, GeometryFactory, GeometryRef, Point};

use crate::relate::prep::PreparedGeometryOps;
use crate::relate::relateng::engine::{OwnedRelateNGCache, RelateNG};
use crate::relate::relateng::RelatePredicate;

/// Persistent, `'static`, thread-safe cache slot holding a prepared [`RelateNG`] index
/// for [`crate::relate::prep::OwnedPreparedGeometry`].
#[derive(Debug, Default)]
pub(crate) struct BasicPreparedCaches {
    relate_ng: Mutex<Option<OwnedRelateNGCache>>,
}

impl Clone for BasicPreparedCaches {
    fn clone(&self) -> Self {
        let cloned = self
            .relate_ng
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .clone();
        Self {
            relate_ng: Mutex::new(cloned),
        }
    }
}

impl BasicPreparedCaches {
    #[inline]
    pub(crate) fn is_relate_ng_initialized(&self) -> bool {
        self.relate_ng
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .is_some()
    }
}

enum RelateNGSlot<'a> {
    Inline(Mutex<Option<Box<RelateNG<'a>>>>),
    Shared(&'a BasicPreparedCaches),
}

impl Clone for RelateNGSlot<'_> {
    fn clone(&self) -> Self {
        match self {
            Self::Inline(m) => Self::Inline(Mutex::new(
                m.lock().unwrap_or_else(|e| e.into_inner()).clone(),
            )),
            Self::Shared(s) => Self::Shared(s),
        }
    }
}

/// Base implementation for prepared geometries (`geos::geom::prep::BasicPreparedGeometry`).
///
/// Delegates topological predicates to a lazily prepared [`RelateNG`] instance and
/// distance queries to [`DistanceOp`]. Used directly for geometry types without a
/// specialized prepared implementation (such as `GeometryCollection`), and composed
/// inside [`crate::relate::prep::PreparedPoint`], [`crate::relate::prep::PreparedLineString`], and
/// [`crate::relate::prep::PreparedPolygon`].
///
/// Thread-safe (`Send + Sync`) with zero global mutable state.
pub struct BasicPreparedGeometry<'a> {
    base_geom: GeometryRef<'a>,
    representative_pts: Cow<'a, [CoordinateXY]>,
    relate_ng: RelateNGSlot<'a>,
}

impl fmt::Debug for BasicPreparedGeometry<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let relate_ng_ready = match &self.relate_ng {
            RelateNGSlot::Inline(m) => m.lock().unwrap_or_else(|e| e.into_inner()).is_some(),
            RelateNGSlot::Shared(s) => s.is_relate_ng_initialized(),
        };
        f.debug_struct("BasicPreparedGeometry")
            .field("base_geom_type", &self.base_geom.geometry_type_id())
            .field("representative_pts_len", &self.representative_pts.len())
            .field("relate_ng_initialized", &relate_ng_ready)
            .finish()
    }
}

impl Clone for BasicPreparedGeometry<'_> {
    fn clone(&self) -> Self {
        Self {
            base_geom: self.base_geom,
            representative_pts: self.representative_pts.clone(),
            relate_ng: self.relate_ng.clone(),
        }
    }
}

impl<'a> BasicPreparedGeometry<'a> {
    /// Creates a new `BasicPreparedGeometry` wrapping `geom`.
    #[inline]
    pub fn new(geom: &'a Geometry) -> Self {
        Self::from_ref(geom.as_ref())
    }

    /// Creates a new `BasicPreparedGeometry` wrapping a borrowed [`GeometryRef`].
    pub fn from_ref(geom: GeometryRef<'a>) -> Self {
        let representative_pts = ComponentCoordinateExtracter::extract(geom);
        Self {
            base_geom: geom,
            representative_pts: Cow::Owned(representative_pts),
            relate_ng: RelateNGSlot::Inline(Mutex::new(None)),
        }
    }

    /// Creates a `BasicPreparedGeometry` reusing pre-extracted representative points
    /// and a persistent [`BasicPreparedCaches`] slot.
    pub(crate) fn from_ref_with_cache(
        geom: GeometryRef<'a>,
        representative_pts: &'a [CoordinateXY],
        caches: &'a BasicPreparedCaches,
    ) -> Self {
        Self {
            base_geom: geom,
            representative_pts: Cow::Borrowed(representative_pts),
            relate_ng: RelateNGSlot::Shared(caches),
        }
    }

    /// Clones any already-initialized `RelateNG` spatial indexes into an owned cache.
    pub(crate) fn clone_caches(&self) -> BasicPreparedCaches {
        match &self.relate_ng {
            RelateNGSlot::Inline(m) => {
                let guard = m.lock().unwrap_or_else(|e| e.into_inner());
                let cached = guard.as_deref().map(RelateNG::to_owned_cache);
                BasicPreparedCaches {
                    relate_ng: Mutex::new(cached),
                }
            }
            RelateNGSlot::Shared(s) => (*s).clone(),
        }
    }

    /// Returns the original base geometry being prepared (`getGeometry`).
    #[inline]
    pub const fn geometry(&self) -> GeometryRef<'a> {
        self.base_geom
    }

    /// Returns the list of representative points for this geometry: one vertex for
    /// every non-empty component (including every ring of polygonal geometries)
    /// (`getRepresentativePoints`).
    #[inline]
    pub fn representative_points(&self) -> &[CoordinateXY] {
        &self.representative_pts
    }

    /// Determines whether `g`'s envelope intersects the base geometry's envelope
    /// (`envelopesIntersect`).
    #[inline]
    pub fn envelopes_intersect(&self, g: GeometryRef<'_>) -> bool {
        if let GeometryRef::Point(pt) = g {
            return pt
                .coordinate()
                .is_some_and(|c| self.base_geom.envelope_internal().intersects_coord(&c));
        }
        self.base_geom
            .envelope_internal()
            .intersects(g.envelope_internal())
    }

    /// Determines whether the base geometry's envelope covers `g`'s envelope
    /// (`envelopeCovers`).
    #[inline]
    pub fn envelope_covers(&self, g: GeometryRef<'_>) -> bool {
        if let GeometryRef::Point(pt) = g {
            return pt
                .coordinate()
                .is_some_and(|c| self.base_geom.envelope_internal().covers_coord(&c));
        }
        self.base_geom
            .envelope_internal()
            .covers(g.envelope_internal())
    }

    /// Tests whether any representative point of the base geometry intersects `test_geom`
    /// (`isAnyTargetComponentInTest`).
    pub fn is_any_target_component_in_test(&self, test_geom: GeometryRef<'_>) -> bool {
        let locator = PointLocator::new();
        for c in self.representative_pts.iter() {
            if locator.intersects_ref(c, test_geom) {
                return true;
            }
        }
        false
    }

    /// Executes `f` with a mutable reference to the lazily initialized prepared [`RelateNG`].
    pub(crate) fn with_relate_ng<R>(&self, f: impl FnOnce(&mut RelateNG<'a>) -> R) -> R {
        match &self.relate_ng {
            RelateNGSlot::Inline(m) => {
                let mut guard = m.lock().unwrap_or_else(|e| e.into_inner());
                let rng = guard.get_or_insert_with(|| {
                    Box::new(RelateNG::prepare_ref(
                        self.base_geom,
                        BoundaryNodeRule::mod2(),
                    ))
                });
                f(rng)
            }
            RelateNGSlot::Shared(caches) => {
                struct RestoreGuard<'a, 'b> {
                    slot: &'b mut Option<OwnedRelateNGCache>,
                    rng: Option<RelateNG<'a>>,
                }
                impl Drop for RestoreGuard<'_, '_> {
                    fn drop(&mut self) {
                        if let Some(rng) = self.rng.take() {
                            *self.slot = Some(rng.into_owned_cache());
                        }
                    }
                }

                let mut guard = caches.relate_ng.lock().unwrap_or_else(|e| e.into_inner());
                let rng = match guard.take() {
                    Some(cache) => {
                        RelateNG::from_owned_cache(self.base_geom, BoundaryNodeRule::mod2(), cache)
                    }
                    None => RelateNG::prepare_ref(self.base_geom, BoundaryNodeRule::mod2()),
                };
                let mut restore = RestoreGuard {
                    slot: &mut guard,
                    rng: Some(rng),
                };
                f(restore.rng.as_mut().expect("rng initialized"))
            }
        }
    }

    /// Tests `contains(self, g)`.
    #[inline]
    pub fn contains(&self, g: &Geometry) -> GeosResult<bool> {
        self.contains_ref(g.as_ref())
    }

    /// Tests `contains(self, g)` for a borrowed [`GeometryRef`].
    #[inline]
    pub fn contains_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        self.with_relate_ng(|rng| {
            let mut pred = RelatePredicate::contains();
            rng.evaluate_ref(g, &mut pred)
        })
    }

    /// Tests `contains(self, Point(x, y))` with an envelope short-circuit.
    #[inline]
    pub fn contains_xy(&self, x: f64, y: f64) -> GeosResult<bool> {
        if !self.base_geom.envelope_internal().covers_xy(x, y) {
            return Ok(false);
        }
        let gf = GeometryFactory::new();
        let pt = Point::from_xy(CoordinateXY::new(x, y), &gf);
        self.contains_ref(GeometryRef::Point(&pt))
    }

    /// Tests `containsProperly(self, g)` (DE-9IM pattern `"T**FF*FF*"`).
    #[inline]
    pub fn contains_properly(&self, g: &Geometry) -> GeosResult<bool> {
        self.contains_properly_ref(g.as_ref())
    }

    /// Tests `containsProperly(self, g)` for a borrowed [`GeometryRef`].
    #[inline]
    pub fn contains_properly_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        self.with_relate_ng(|rng| rng.evaluate_pattern_ref(g, "T**FF*FF*"))
    }

    /// Tests `coveredBy(self, g)`.
    #[inline]
    pub fn covered_by(&self, g: &Geometry) -> GeosResult<bool> {
        self.covered_by_ref(g.as_ref())
    }

    /// Tests `coveredBy(self, g)` for a borrowed [`GeometryRef`].
    #[inline]
    pub fn covered_by_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        self.with_relate_ng(|rng| {
            let mut pred = RelatePredicate::covered_by();
            rng.evaluate_ref(g, &mut pred)
        })
    }

    /// Tests `covers(self, g)`.
    #[inline]
    pub fn covers(&self, g: &Geometry) -> GeosResult<bool> {
        self.covers_ref(g.as_ref())
    }

    /// Tests `covers(self, g)` for a borrowed [`GeometryRef`].
    #[inline]
    pub fn covers_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        self.with_relate_ng(|rng| {
            let mut pred = RelatePredicate::covers();
            rng.evaluate_ref(g, &mut pred)
        })
    }

    /// Tests `crosses(self, g)`.
    #[inline]
    pub fn crosses(&self, g: &Geometry) -> GeosResult<bool> {
        self.crosses_ref(g.as_ref())
    }

    /// Tests `crosses(self, g)` for a borrowed [`GeometryRef`].
    #[inline]
    pub fn crosses_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        self.with_relate_ng(|rng| {
            let mut pred = RelatePredicate::crosses();
            rng.evaluate_ref(g, &mut pred)
        })
    }

    /// Tests `disjoint(self, g)`.
    #[inline]
    pub fn disjoint(&self, g: &Geometry) -> GeosResult<bool> {
        self.disjoint_ref(g.as_ref())
    }

    /// Tests `disjoint(self, g)` for a borrowed [`GeometryRef`].
    #[inline]
    pub fn disjoint_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        self.with_relate_ng(|rng| {
            let mut pred = RelatePredicate::disjoint();
            rng.evaluate_ref(g, &mut pred)
        })
    }

    /// Tests `intersects(self, g)`.
    #[inline]
    pub fn intersects(&self, g: &Geometry) -> GeosResult<bool> {
        self.intersects_ref(g.as_ref())
    }

    /// Tests `intersects(self, g)` for a borrowed [`GeometryRef`].
    #[inline]
    pub fn intersects_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        self.with_relate_ng(|rng| {
            let mut pred = RelatePredicate::intersects();
            rng.evaluate_ref(g, &mut pred)
        })
    }

    /// Tests `intersects(self, Point(x, y))` with an envelope short-circuit.
    #[inline]
    pub fn intersects_xy(&self, x: f64, y: f64) -> GeosResult<bool> {
        if !self.base_geom.envelope_internal().intersects_xy(x, y) {
            return Ok(false);
        }
        let gf = GeometryFactory::new();
        let pt = Point::from_xy(CoordinateXY::new(x, y), &gf);
        self.intersects_ref(GeometryRef::Point(&pt))
    }

    /// Tests `overlaps(self, g)`.
    #[inline]
    pub fn overlaps(&self, g: &Geometry) -> GeosResult<bool> {
        self.overlaps_ref(g.as_ref())
    }

    /// Tests `overlaps(self, g)` for a borrowed [`GeometryRef`].
    #[inline]
    pub fn overlaps_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        self.with_relate_ng(|rng| {
            let mut pred = RelatePredicate::overlaps();
            rng.evaluate_ref(g, &mut pred)
        })
    }

    /// Tests `touches(self, g)`.
    #[inline]
    pub fn touches(&self, g: &Geometry) -> GeosResult<bool> {
        self.touches_ref(g.as_ref())
    }

    /// Tests `touches(self, g)` for a borrowed [`GeometryRef`].
    #[inline]
    pub fn touches_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        self.with_relate_ng(|rng| {
            let mut pred = RelatePredicate::touches();
            rng.evaluate_ref(g, &mut pred)
        })
    }

    /// Tests `within(self, g)`.
    #[inline]
    pub fn within(&self, g: &Geometry) -> GeosResult<bool> {
        self.within_ref(g.as_ref())
    }

    /// Tests `within(self, g)` for a borrowed [`GeometryRef`].
    #[inline]
    pub fn within_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        self.with_relate_ng(|rng| {
            let mut pred = RelatePredicate::within();
            rng.evaluate_ref(g, &mut pred)
        })
    }

    /// Computes the DE-9IM [`IntersectionMatrix`] against `g`.
    #[inline]
    pub fn relate(&self, g: &Geometry) -> GeosResult<IntersectionMatrix> {
        self.relate_ref(g.as_ref())
    }

    /// Computes the DE-9IM [`IntersectionMatrix`] against borrowed `g`.
    #[inline]
    pub fn relate_ref(&self, g: GeometryRef<'_>) -> GeosResult<IntersectionMatrix> {
        self.with_relate_ng(|rng| rng.evaluate_matrix_ref(g))
    }

    /// Tests whether the DE-9IM relationship against `g` matches `pat`.
    #[inline]
    pub fn relate_pattern(&self, g: &Geometry, pat: &str) -> GeosResult<bool> {
        self.relate_pattern_ref(g.as_ref(), pat)
    }

    /// Tests whether the DE-9IM relationship against borrowed `g` matches `pat`.
    #[inline]
    pub fn relate_pattern_ref(&self, g: GeometryRef<'_>, pat: &str) -> GeosResult<bool> {
        self.with_relate_ng(|rng| rng.evaluate_pattern_ref(g, pat))
    }

    /// Computes the nearest pair of points between the base geometry and `g`,
    /// returning `None` if either geometry is empty.
    #[inline]
    pub fn nearest_points(&self, g: &Geometry) -> GeosResult<Option<CoordinateSequence>> {
        self.nearest_points_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::nearest_points`].
    #[inline]
    pub fn nearest_points_ref(&self, g: GeometryRef<'_>) -> GeosResult<Option<CoordinateSequence>> {
        Ok(DistanceOp::nearest_points_between_refs(self.base_geom, g))
    }

    /// Computes the minimum Euclidean distance between the base geometry and `g`
    /// (`f64::INFINITY` if either geometry is empty).
    #[inline]
    pub fn distance(&self, g: &Geometry) -> GeosResult<f64> {
        self.distance_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::distance`].
    #[inline]
    pub fn distance_ref(&self, g: GeometryRef<'_>) -> GeosResult<f64> {
        let Some(coords) = self.nearest_points_ref(g)? else {
            return Ok(f64::INFINITY);
        };
        Ok(coords.get_xy(0).distance(&coords.get_xy(1)))
    }

    /// Tests whether the base geometry lies within `dist` of `g`.
    #[inline]
    pub fn is_within_distance(&self, g: &Geometry, dist: f64) -> GeosResult<bool> {
        self.is_within_distance_ref(g.as_ref(), dist)
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::is_within_distance`].
    #[inline]
    pub fn is_within_distance_ref(&self, g: GeometryRef<'_>, dist: f64) -> GeosResult<bool> {
        Ok(DistanceOp::is_within_distance_refs(self.base_geom, g, dist))
    }
}

impl PreparedGeometryOps for BasicPreparedGeometry<'_> {
    #[inline]
    fn geometry(&self) -> GeometryRef<'_> {
        self.geometry()
    }

    #[inline]
    fn contains_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        Self::contains_ref(self, g)
    }

    #[inline]
    fn contains_xy(&self, x: f64, y: f64) -> GeosResult<bool> {
        Self::contains_xy(self, x, y)
    }

    #[inline]
    fn contains_properly_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        Self::contains_properly_ref(self, g)
    }

    #[inline]
    fn covered_by_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        Self::covered_by_ref(self, g)
    }

    #[inline]
    fn covers_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        Self::covers_ref(self, g)
    }

    #[inline]
    fn crosses_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        Self::crosses_ref(self, g)
    }

    #[inline]
    fn disjoint_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        Self::disjoint_ref(self, g)
    }

    #[inline]
    fn intersects_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        Self::intersects_ref(self, g)
    }

    #[inline]
    fn intersects_xy(&self, x: f64, y: f64) -> GeosResult<bool> {
        Self::intersects_xy(self, x, y)
    }

    #[inline]
    fn overlaps_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        Self::overlaps_ref(self, g)
    }

    #[inline]
    fn touches_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        Self::touches_ref(self, g)
    }

    #[inline]
    fn within_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        Self::within_ref(self, g)
    }

    #[inline]
    fn relate_ref(&self, g: GeometryRef<'_>) -> GeosResult<IntersectionMatrix> {
        Self::relate_ref(self, g)
    }

    #[inline]
    fn relate_pattern_ref(&self, g: GeometryRef<'_>, pat: &str) -> GeosResult<bool> {
        Self::relate_pattern_ref(self, g, pat)
    }

    #[inline]
    fn nearest_points_ref(&self, g: GeometryRef<'_>) -> GeosResult<Option<CoordinateSequence>> {
        Self::nearest_points_ref(self, g)
    }

    #[inline]
    fn distance_ref(&self, g: GeometryRef<'_>) -> GeosResult<f64> {
        Self::distance_ref(self, g)
    }

    #[inline]
    fn is_within_distance_ref(&self, g: GeometryRef<'_>, dist: f64) -> GeosResult<bool> {
        Self::is_within_distance_ref(self, g, dist)
    }
}
