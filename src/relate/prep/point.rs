//! Prepared puntal geometry (`geos::geom::prep::PreparedPoint`) matching GEOS 3.15.1
//! (`include/geos/geom/prep/PreparedPoint.h` and `src/geom/prep/PreparedPoint.cpp`).

use crate::core::util::ensure_no_curved_types;
use crate::core::{CoordinateSequence, CoordinateXY, GeosResult, IntersectionMatrix};
use crate::geom::{Geometry, GeometryRef};

use crate::relate::prep::basic::{BasicPreparedCaches, BasicPreparedGeometry};
use crate::relate::prep::PreparedGeometryOps;

/// A prepared version of `Point` or `MultiPoint` geometries
/// (`geos::geom::prep::PreparedPoint`).
///
/// Optimizes `intersects` (and `intersects_xy` / `contains_xy`) by avoiding full
/// topology construction on the test geometry.
#[derive(Debug, Clone)]
pub struct PreparedPoint<'a> {
    base: BasicPreparedGeometry<'a>,
}

impl<'a> PreparedPoint<'a> {
    /// Creates a new `PreparedPoint` wrapping `geom`.
    ///
    /// Returns [`crate::core::GeosError::UnsupportedOperation`] if `geom` contains curved types.
    #[inline]
    pub fn new(geom: &'a Geometry) -> GeosResult<Self> {
        Self::from_ref(geom.as_ref())
    }

    /// Creates a new `PreparedPoint` from a borrowed [`GeometryRef`].
    pub fn from_ref(geom: GeometryRef<'a>) -> GeosResult<Self> {
        ensure_no_curved_types(geom.has_curved_types())?;
        Ok(Self {
            base: BasicPreparedGeometry::from_ref(geom),
        })
    }

    pub(crate) fn from_ref_with_cache(
        geom: GeometryRef<'a>,
        representative_pts: &'a [CoordinateXY],
        base_caches: &'a BasicPreparedCaches,
    ) -> Self {
        Self {
            base: BasicPreparedGeometry::from_ref_with_cache(geom, representative_pts, base_caches),
        }
    }

    /// Returns the underlying [`BasicPreparedGeometry`].
    #[inline]
    pub const fn as_basic(&self) -> &BasicPreparedGeometry<'a> {
        &self.base
    }

    /// Returns the original base geometry being prepared.
    #[inline]
    pub const fn geometry(&self) -> GeometryRef<'a> {
        self.base.geometry()
    }

    /// Returns the representative coordinates of this puntal geometry.
    #[inline]
    pub fn representative_points(&self) -> &[CoordinateXY] {
        self.base.representative_points()
    }

    /// Tests whether this puntal geometry intersects `g` (`PreparedPoint::intersects`).
    #[inline]
    pub fn intersects(&self, g: &Geometry) -> GeosResult<bool> {
        self.intersects_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::intersects`].
    pub fn intersects_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        ensure_no_curved_types(g.has_curved_types())?;

        if !self.base.envelopes_intersect(g) {
            return Ok(false);
        }

        // Avoids computing topology for the test geometry
        Ok(self.base.is_any_target_component_in_test(g))
    }

    /// Allocation-free fast path testing `intersects(self, Point(x, y))`.
    #[inline]
    pub fn intersects_xy(&self, x: f64, y: f64) -> GeosResult<bool> {
        if !self.base.geometry().envelope_internal().intersects_xy(x, y) {
            return Ok(false);
        }
        let pt = CoordinateXY::new(x, y);
        Ok(self
            .base
            .representative_points()
            .iter()
            .any(|c| c.equals_2d(&pt)))
    }

    /// Allocation-free fast path testing `contains(self, Point(x, y))`.
    ///
    /// For puntal geometries (`Point` / `MultiPoint`), the boundary is empty, so a single
    /// point is contained iff it intersects (equals) one of the target points.
    #[inline]
    pub fn contains_xy(&self, x: f64, y: f64) -> GeosResult<bool> {
        self.intersects_xy(x, y)
    }

    /// Tests `contains(self, g)`.
    #[inline]
    pub fn contains(&self, g: &Geometry) -> GeosResult<bool> {
        self.base.contains(g)
    }

    /// Tests `contains(self, g)` for a borrowed [`GeometryRef`].
    #[inline]
    pub fn contains_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        self.base.contains_ref(g)
    }

    /// Tests `containsProperly(self, g)`.
    #[inline]
    pub fn contains_properly(&self, g: &Geometry) -> GeosResult<bool> {
        self.base.contains_properly(g)
    }

    /// Tests `containsProperly(self, g)` for a borrowed [`GeometryRef`].
    #[inline]
    pub fn contains_properly_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        self.base.contains_properly_ref(g)
    }

    /// Tests `coveredBy(self, g)`.
    #[inline]
    pub fn covered_by(&self, g: &Geometry) -> GeosResult<bool> {
        self.base.covered_by(g)
    }

    /// Tests `coveredBy(self, g)` for a borrowed [`GeometryRef`].
    #[inline]
    pub fn covered_by_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        self.base.covered_by_ref(g)
    }

    /// Tests `covers(self, g)`.
    #[inline]
    pub fn covers(&self, g: &Geometry) -> GeosResult<bool> {
        self.base.covers(g)
    }

    /// Tests `covers(self, g)` for a borrowed [`GeometryRef`].
    #[inline]
    pub fn covers_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        self.base.covers_ref(g)
    }

    /// Tests `crosses(self, g)`.
    #[inline]
    pub fn crosses(&self, g: &Geometry) -> GeosResult<bool> {
        self.base.crosses(g)
    }

    /// Tests `crosses(self, g)` for a borrowed [`GeometryRef`].
    #[inline]
    pub fn crosses_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        self.base.crosses_ref(g)
    }

    /// Tests `disjoint(self, g)`.
    #[inline]
    pub fn disjoint(&self, g: &Geometry) -> GeosResult<bool> {
        self.disjoint_ref(g.as_ref())
    }

    /// Tests `disjoint(self, g)` for a borrowed [`GeometryRef`].
    #[inline]
    pub fn disjoint_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        Ok(!self.intersects_ref(g)?)
    }

    /// Tests `overlaps(self, g)`.
    #[inline]
    pub fn overlaps(&self, g: &Geometry) -> GeosResult<bool> {
        self.base.overlaps(g)
    }

    /// Tests `overlaps(self, g)` for a borrowed [`GeometryRef`].
    #[inline]
    pub fn overlaps_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        self.base.overlaps_ref(g)
    }

    /// Tests `touches(self, g)`.
    #[inline]
    pub fn touches(&self, g: &Geometry) -> GeosResult<bool> {
        self.base.touches(g)
    }

    /// Tests `touches(self, g)` for a borrowed [`GeometryRef`].
    #[inline]
    pub fn touches_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        self.base.touches_ref(g)
    }

    /// Tests `within(self, g)`.
    #[inline]
    pub fn within(&self, g: &Geometry) -> GeosResult<bool> {
        self.base.within(g)
    }

    /// Tests `within(self, g)` for a borrowed [`GeometryRef`].
    #[inline]
    pub fn within_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        self.base.within_ref(g)
    }

    /// Computes the DE-9IM [`IntersectionMatrix`] against `g`.
    #[inline]
    pub fn relate(&self, g: &Geometry) -> GeosResult<IntersectionMatrix> {
        self.base.relate(g)
    }

    /// Computes the DE-9IM [`IntersectionMatrix`] against borrowed `g`.
    #[inline]
    pub fn relate_ref(&self, g: GeometryRef<'_>) -> GeosResult<IntersectionMatrix> {
        self.base.relate_ref(g)
    }

    /// Tests whether the DE-9IM matrix against `g` matches `pat`.
    #[inline]
    pub fn relate_pattern(&self, g: &Geometry, pat: &str) -> GeosResult<bool> {
        self.base.relate_pattern(g, pat)
    }

    /// Tests whether the DE-9IM matrix against borrowed `g` matches `pat`.
    #[inline]
    pub fn relate_pattern_ref(&self, g: GeometryRef<'_>, pat: &str) -> GeosResult<bool> {
        self.base.relate_pattern_ref(g, pat)
    }

    /// Computes the nearest pair of points between this geometry and `g`.
    #[inline]
    pub fn nearest_points(&self, g: &Geometry) -> GeosResult<Option<CoordinateSequence>> {
        self.base.nearest_points(g)
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::nearest_points`].
    #[inline]
    pub fn nearest_points_ref(&self, g: GeometryRef<'_>) -> GeosResult<Option<CoordinateSequence>> {
        self.base.nearest_points_ref(g)
    }

    /// Computes the minimum Euclidean distance between this geometry and `g`.
    #[inline]
    pub fn distance(&self, g: &Geometry) -> GeosResult<f64> {
        self.base.distance(g)
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::distance`].
    #[inline]
    pub fn distance_ref(&self, g: GeometryRef<'_>) -> GeosResult<f64> {
        self.base.distance_ref(g)
    }

    /// Tests whether this geometry lies within `dist` of `g`.
    #[inline]
    pub fn is_within_distance(&self, g: &Geometry, dist: f64) -> GeosResult<bool> {
        self.base.is_within_distance(g, dist)
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::is_within_distance`].
    #[inline]
    pub fn is_within_distance_ref(&self, g: GeometryRef<'_>, dist: f64) -> GeosResult<bool> {
        self.base.is_within_distance_ref(g, dist)
    }
}

impl PreparedGeometryOps for PreparedPoint<'_> {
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
