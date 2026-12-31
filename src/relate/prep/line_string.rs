//! Prepared lineal geometry (`PreparedLineString`, `PreparedLineStringIntersects`,
//! `PreparedLineStringDistance`, `PreparedLineStringNearestPoints`) matching GEOS 3.15.1
//! (`include/geos/geom/prep/PreparedLineString*.h` and `src/geom/prep/PreparedLineString*.cpp`).

use std::sync::OnceLock;

use crate::algorithm::{IndexedFacetDistance, PointLocator};
use crate::core::util::ensure_no_curved_types;
use crate::core::{CoordinateSequence, CoordinateXY, Dimension, GeosResult, IntersectionMatrix};
use crate::geom::{ComponentCoordinateExtracter, Geometry, GeometryRef};
use crate::noding::{FastSegmentSetIntersectionFinder, SegmentStringUtil};

use crate::relate::prep::basic::{BasicPreparedCaches, BasicPreparedGeometry};
use crate::relate::prep::{CacheSlot, PreparedGeometryOps};

#[derive(Debug, Clone, Default)]
pub(crate) struct PreparedLineStringCaches {
    seg_int_finder: OnceLock<FastSegmentSetIntersectionFinder>,
    indexed_distance: OnceLock<IndexedFacetDistance>,
}

// ============================================================================
// PreparedLineString
// ============================================================================

/// A prepared version of `LinearRing`, `LineString`, or `MultiLineString` geometries
/// (`geos::geom::prep::PreparedLineString`).
///
/// Lazily caches a [`FastSegmentSetIntersectionFinder`] for indexed segment intersection
/// tests and an [`IndexedFacetDistance`] tree for fast repeated distance, within-distance,
/// and nearest-points queries. Both caches use lock-free [`OnceLock`] initialization.
#[derive(Debug, Clone)]
pub struct PreparedLineString<'a> {
    base: BasicPreparedGeometry<'a>,
    caches: CacheSlot<'a, PreparedLineStringCaches>,
}

impl<'a> PreparedLineString<'a> {
    /// Creates a new `PreparedLineString` wrapping `geom`.
    ///
    /// Returns [`crate::core::GeosError::UnsupportedOperation`] if `geom` contains curved types.
    #[inline]
    pub fn new(geom: &'a Geometry) -> GeosResult<Self> {
        Self::from_ref(geom.as_ref())
    }

    /// Creates a new `PreparedLineString` from a borrowed [`GeometryRef`].
    pub fn from_ref(geom: GeometryRef<'a>) -> GeosResult<Self> {
        ensure_no_curved_types(geom.has_curved_types())?;
        Ok(Self {
            base: BasicPreparedGeometry::from_ref(geom),
            caches: CacheSlot::Inline(PreparedLineStringCaches::default()),
        })
    }

    pub(crate) fn from_ref_with_cache(
        geom: GeometryRef<'a>,
        representative_pts: &'a [CoordinateXY],
        base_caches: &'a BasicPreparedCaches,
        caches: &'a PreparedLineStringCaches,
    ) -> Self {
        Self {
            base: BasicPreparedGeometry::from_ref_with_cache(geom, representative_pts, base_caches),
            caches: CacheSlot::Borrowed(caches),
        }
    }

    pub(crate) fn clone_caches(&self) -> PreparedLineStringCaches {
        (*self.caches).clone()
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

    /// Returns the representative coordinates of this lineal geometry.
    #[inline]
    pub fn representative_points(&self) -> &[CoordinateXY] {
        self.base.representative_points()
    }

    /// Tests whether any representative point of this geometry intersects `test_geom`.
    #[inline]
    pub fn is_any_target_component_in_test(&self, test_geom: GeometryRef<'_>) -> bool {
        self.base.is_any_target_component_in_test(test_geom)
    }

    /// Returns the lazily built [`FastSegmentSetIntersectionFinder`] indexing all
    /// segments of this lineal geometry (`getIntersectionFinder`).
    pub fn intersection_finder(&self) -> &FastSegmentSetIntersectionFinder {
        self.caches.seg_int_finder.get_or_init(|| {
            let seg_strings = SegmentStringUtil::extract_segment_strings(self.base.geometry());
            FastSegmentSetIntersectionFinder::from_owned(seg_strings)
        })
    }

    /// Returns the lazily built [`IndexedFacetDistance`] tree indexing all facets of
    /// this lineal geometry (`getIndexedFacetDistance`).
    pub fn indexed_facet_distance(&self) -> GeosResult<&IndexedFacetDistance> {
        if let Some(idf) = self.caches.indexed_distance.get() {
            return Ok(idf);
        }
        let built = IndexedFacetDistance::from_ref(self.base.geometry())?;
        Ok(self.caches.indexed_distance.get_or_init(|| built))
    }

    /// Tests whether this lineal geometry intersects `g` (`PreparedLineString::intersects`).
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

        Ok(PreparedLineStringIntersects::intersects_ref(self, g))
    }

    /// Allocation-free fast path testing `intersects(self, Point(x, y))`.
    #[inline]
    pub fn intersects_xy(&self, x: f64, y: f64) -> GeosResult<bool> {
        if !self.base.geometry().envelope_internal().intersects_xy(x, y) {
            return Ok(false);
        }
        let pt = CoordinateXY::new(x, y);
        Ok(PointLocator::new().intersects_ref(&pt, self.base.geometry()))
    }

    /// Computes the nearest pair of points between this lineal geometry and `g`
    /// (`PreparedLineString::nearestPoints`).
    #[inline]
    pub fn nearest_points(&self, g: &Geometry) -> GeosResult<Option<CoordinateSequence>> {
        self.nearest_points_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::nearest_points`].
    #[inline]
    pub fn nearest_points_ref(&self, g: GeometryRef<'_>) -> GeosResult<Option<CoordinateSequence>> {
        PreparedLineStringNearestPoints::nearest_points_ref(self, g)
    }

    /// Computes the minimum Euclidean distance between this lineal geometry and `g`
    /// (`PreparedLineString::distance`).
    #[inline]
    pub fn distance(&self, g: &Geometry) -> GeosResult<f64> {
        self.distance_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::distance`].
    #[inline]
    pub fn distance_ref(&self, g: GeometryRef<'_>) -> GeosResult<f64> {
        PreparedLineStringDistance::distance_ref(self, g)
    }

    /// Tests whether this lineal geometry lies within `d` of `g`
    /// (`PreparedLineString::isWithinDistance`).
    #[inline]
    pub fn is_within_distance(&self, g: &Geometry, d: f64) -> GeosResult<bool> {
        self.is_within_distance_ref(g.as_ref(), d)
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::is_within_distance`].
    #[inline]
    pub fn is_within_distance_ref(&self, g: GeometryRef<'_>, d: f64) -> GeosResult<bool> {
        PreparedLineStringDistance::new(self).is_within_distance_ref(g, d)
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

    /// Tests `contains(self, Point(x, y))`.
    #[inline]
    pub fn contains_xy(&self, x: f64, y: f64) -> GeosResult<bool> {
        self.base.contains_xy(x, y)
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
}

impl PreparedGeometryOps for PreparedLineString<'_> {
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

// ============================================================================
// PreparedLineStringIntersects
// ============================================================================

/// Computes the `intersects` predicate for a [`PreparedLineString`] using short-circuit
/// tests and segment-set indexing (`geos::geom::prep::PreparedLineStringIntersects`).
#[derive(Debug, Clone, Copy)]
pub struct PreparedLineStringIntersects<'a, 'b> {
    prep_line: &'b PreparedLineString<'a>,
}

impl<'a, 'b> PreparedLineStringIntersects<'a, 'b> {
    /// Creates an evaluator bound to `prep_line`.
    #[inline]
    pub const fn new(prep_line: &'b PreparedLineString<'a>) -> Self {
        Self { prep_line }
    }

    /// Evaluates `intersects` between `prep` and `geom`.
    #[inline]
    pub fn intersects(prep: &'b PreparedLineString<'a>, geom: &Geometry) -> bool {
        Self::intersects_ref(prep, geom.as_ref())
    }

    /// Borrowed-[`GeometryRef`] convenience wrapper.
    #[inline]
    pub fn intersects_ref(prep: &'b PreparedLineString<'a>, geom: GeometryRef<'_>) -> bool {
        Self::new(prep).eval_ref(geom)
    }

    /// Tests whether the prepared line intersects `g`.
    #[inline]
    pub fn eval(&self, g: &Geometry) -> bool {
        self.eval_ref(g.as_ref())
    }

    /// Tests whether the prepared line intersects borrowed `g`.
    pub fn eval_ref(&self, g: GeometryRef<'_>) -> bool {
        // If any segments intersect, obviously intersects = true
        let line_seg_str = SegmentStringUtil::extract_segment_strings(g);
        if self
            .prep_line
            .intersection_finder()
            .intersects(&line_seg_str)
        {
            return true;
        }

        // For L/A case, check for proper inclusion of the target in the test area
        if g.dimension() == Dimension::A && self.prep_line.is_any_target_component_in_test(g) {
            return true;
        }

        // For L/P case, check if any points of test lie on the target line(s)
        if g.has_dimension(Dimension::P) {
            return self.is_any_test_point_in_target(g);
        }

        false
    }

    /// Tests whether any representative point of `test_geom` intersects the target line
    /// (`isAnyTestPointInTarget`).
    pub fn is_any_test_point_in_target(&self, test_geom: GeometryRef<'_>) -> bool {
        let locator = PointLocator::new();
        let coords = ComponentCoordinateExtracter::extract(test_geom);
        for c in &coords {
            if locator.intersects_ref(c, self.prep_line.geometry()) {
                return true;
            }
        }
        false
    }
}

// ============================================================================
// PreparedLineStringDistance
// ============================================================================

/// Computes distance and `is_within_distance` for a [`PreparedLineString`] using its
/// cached [`IndexedFacetDistance`] tree (`geos::geom::prep::PreparedLineStringDistance`).
#[derive(Debug, Clone, Copy)]
pub struct PreparedLineStringDistance<'a, 'b> {
    prep_line: &'b PreparedLineString<'a>,
}

impl<'a, 'b> PreparedLineStringDistance<'a, 'b> {
    /// Creates an evaluator bound to `prep_line`.
    #[inline]
    pub const fn new(prep_line: &'b PreparedLineString<'a>) -> Self {
        Self { prep_line }
    }

    /// Computes the distance between `prep` and `geom`.
    #[inline]
    pub fn distance(prep: &'b PreparedLineString<'a>, geom: &Geometry) -> GeosResult<f64> {
        Self::distance_ref(prep, geom.as_ref())
    }

    /// Borrowed-[`GeometryRef`] convenience wrapper.
    #[inline]
    pub fn distance_ref(
        prep: &'b PreparedLineString<'a>,
        geom: GeometryRef<'_>,
    ) -> GeosResult<f64> {
        Self::new(prep).eval_distance_ref(geom)
    }

    /// Computes the minimum Euclidean distance from the prepared line to `g`
    /// (`f64::INFINITY` if either geometry is empty).
    #[inline]
    pub fn eval_distance(&self, g: &Geometry) -> GeosResult<f64> {
        self.eval_distance_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::eval_distance`].
    pub fn eval_distance_ref(&self, g: GeometryRef<'_>) -> GeosResult<f64> {
        if self.prep_line.geometry().is_empty() || g.is_empty() {
            return Ok(f64::INFINITY);
        }
        ensure_no_curved_types(g.has_curved_types())?;

        // Compute potential distance from facets
        let dist = self.prep_line.indexed_facet_distance()?.distance_ref(g)?;
        if dist == 0.0 {
            return Ok(0.0);
        }

        // If any point from prep_line is contained by areal g, distance is zero.
        // Do this last because this PIP test is not indexed.
        if g.dimension() == Dimension::A && self.prep_line.is_any_target_component_in_test(g) {
            return Ok(0.0);
        }

        Ok(dist)
    }

    /// Tests whether the prepared line lies within distance `d` of `g`.
    #[inline]
    pub fn is_within_distance(&self, g: &Geometry, d: f64) -> GeosResult<bool> {
        self.is_within_distance_ref(g.as_ref(), d)
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::is_within_distance`].
    pub fn is_within_distance_ref(&self, g: GeometryRef<'_>, d: f64) -> GeosResult<bool> {
        if self.prep_line.geometry().is_empty() || g.is_empty() {
            return Ok(false);
        }
        ensure_no_curved_types(g.has_curved_types())?;
        if d < 0.0 || d.is_nan() {
            return Ok(false);
        }

        if self
            .prep_line
            .indexed_facet_distance()?
            .is_within_distance_ref(g, d)?
        {
            return Ok(true);
        }

        // If any point from prep_line is contained by areal g, distance is zero.
        if g.dimension() == Dimension::A {
            return Ok(self.prep_line.is_any_target_component_in_test(g));
        }

        Ok(false)
    }
}

// ============================================================================
// PreparedLineStringNearestPoints
// ============================================================================

/// Computes nearest points for a [`PreparedLineString`] using its cached
/// [`IndexedFacetDistance`] tree (`geos::geom::prep::PreparedLineStringNearestPoints`).
#[derive(Debug, Clone, Copy)]
pub struct PreparedLineStringNearestPoints<'a, 'b> {
    prep_line: &'b PreparedLineString<'a>,
}

impl<'a, 'b> PreparedLineStringNearestPoints<'a, 'b> {
    /// Creates an evaluator bound to `prep_line`.
    #[inline]
    pub const fn new(prep_line: &'b PreparedLineString<'a>) -> Self {
        Self { prep_line }
    }

    /// Computes the nearest pair of points between `prep` and `geom`.
    #[inline]
    pub fn nearest_points(
        prep: &'b PreparedLineString<'a>,
        geom: &Geometry,
    ) -> GeosResult<Option<CoordinateSequence>> {
        Self::nearest_points_ref(prep, geom.as_ref())
    }

    /// Borrowed-[`GeometryRef`] convenience wrapper.
    #[inline]
    pub fn nearest_points_ref(
        prep: &'b PreparedLineString<'a>,
        geom: GeometryRef<'_>,
    ) -> GeosResult<Option<CoordinateSequence>> {
        Self::new(prep).eval_ref(geom)
    }

    /// Computes the nearest pair of points between the prepared line and `g`,
    /// returning `Ok(None)` if either geometry is empty.
    #[inline]
    pub fn eval(&self, g: &Geometry) -> GeosResult<Option<CoordinateSequence>> {
        self.eval_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::eval`].
    pub fn eval_ref(&self, g: GeometryRef<'_>) -> GeosResult<Option<CoordinateSequence>> {
        ensure_no_curved_types(g.has_curved_types())?;
        if self.prep_line.geometry().is_empty() || g.is_empty() {
            return Ok(None);
        }
        self.prep_line
            .indexed_facet_distance()?
            .nearest_points_ref(g)
            .map(Some)
    }
}
