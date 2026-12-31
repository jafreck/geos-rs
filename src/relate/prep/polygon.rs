//! Prepared polygonal geometry (`PreparedPolygon`, `PreparedPolygonPredicate`,
//! `AbstractPreparedPolygonContains`, `PreparedPolygonContains`,
//! `PreparedPolygonContainsProperly`, `PreparedPolygonCovers`,
//! `PreparedPolygonIntersects`, `PreparedPolygonDistance`) matching GEOS 3.15.1
//! (`include/geos/geom/prep/PreparedPolygon*.h`, `AbstractPreparedPolygonContains.h`,
//! and their corresponding `.cpp` implementations).

use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::OnceLock;

use crate::algorithm::{
    IndexedFacetDistance, IndexedPointInAreaLocator, LineIntersector, PointOnGeometryLocator,
    RectangleContains, RectangleIntersects, SimplePointInAreaLocator,
};
use crate::core::util::ensure_no_curved_types;
use crate::core::{
    CoordinateSequence, CoordinateXY, Dimension, GeosResult, IntersectionMatrix, Location,
};
use crate::geom::{Geometry, GeometryComponentFilter, GeometryRef, GeometryTypeId};
use crate::noding::{
    FastSegmentSetIntersectionFinder, SegmentIntersectionDetector, SegmentStringUtil,
};

use crate::relate::prep::basic::{BasicPreparedCaches, BasicPreparedGeometry};
use crate::relate::prep::{CacheSlot, PreparedGeometryOps};

#[derive(Debug, Default)]
pub(crate) struct PreparedPolygonCaches {
    seg_int_finder: OnceLock<FastSegmentSetIntersectionFinder>,
    simple_locator_used: AtomicBool,
    indexed_pt_locator: OnceLock<IndexedPointInAreaLocator>,
    indexed_distance: OnceLock<IndexedFacetDistance>,
}

impl Clone for PreparedPolygonCaches {
    fn clone(&self) -> Self {
        Self {
            seg_int_finder: self.seg_int_finder.clone(),
            simple_locator_used: AtomicBool::new(self.simple_locator_used.load(Ordering::Acquire)),
            indexed_pt_locator: self.indexed_pt_locator.clone(),
            indexed_distance: self.indexed_distance.clone(),
        }
    }
}

// ============================================================================
// PolygonPointLocator (first-use simple, subsequent-use indexed)
// ============================================================================

/// Point-in-area locator returned by [`PreparedPolygon::point_locator`].
///
/// Mirrors GEOS `PreparedPolygon::getPointLocator`: uses a zero-setup
/// [`SimplePointInAreaLocator`] on the first query and transitions to a cached
/// [`IndexedPointInAreaLocator`] once multiple point-location queries occur.
#[derive(Debug, Clone, Copy)]
pub enum PolygonPointLocator<'a> {
    /// Brute-force scan used for the first point-location query.
    Simple(SimplePointInAreaLocator<'a>),
    /// Y-interval STRtree indexed locator reused on all subsequent queries.
    Indexed(&'a IndexedPointInAreaLocator),
}

impl PointOnGeometryLocator for PolygonPointLocator<'_> {
    #[inline]
    fn locate(&self, p: &CoordinateXY) -> Location {
        match self {
            Self::Simple(loc) => loc.locate(p),
            Self::Indexed(loc) => loc.locate(p),
        }
    }
}

// ============================================================================
// PreparedPolygon
// ============================================================================

/// A prepared version of `Polygon` or `MultiPolygon` geometries
/// (`geos::geom::prep::PreparedPolygon`).
///
/// Optimizes `contains`, `contains_properly`, `covers`, `intersects`, `distance`,
/// `is_within_distance`, and XY fast-path queries (`contains_xy`, `intersects_xy`,
/// `covers_xy`, `contains_properly_xy`) using:
/// - axis-aligned rectangle shortcuts ([`RectangleContains`], [`RectangleIntersects`]);
/// - two-tier point-in-area location ([`SimplePointInAreaLocator`] on first use,
///   lock-free [`IndexedPointInAreaLocator`] thereafter);
/// - indexed segment intersection ([`FastSegmentSetIntersectionFinder`]);
/// - indexed branch-and-bound facet distance ([`IndexedFacetDistance`]);
/// - prepared [`crate::relate::relateng::engine::RelateNG`] fallback when boundary topology
///   must be resolved completely.
#[derive(Debug, Clone)]
pub struct PreparedPolygon<'a> {
    base: BasicPreparedGeometry<'a>,
    is_rectangle: bool,
    caches: CacheSlot<'a, PreparedPolygonCaches>,
}

impl<'a> PreparedPolygon<'a> {
    /// Creates a new `PreparedPolygon` wrapping `geom`.
    ///
    /// Returns [`crate::core::GeosError::UnsupportedOperation`] if `geom` contains curved types.
    #[inline]
    pub fn new(geom: &'a Geometry) -> GeosResult<Self> {
        Self::from_ref(geom.as_ref())
    }

    /// Creates a new `PreparedPolygon` from a borrowed [`GeometryRef`].
    pub fn from_ref(geom: GeometryRef<'a>) -> GeosResult<Self> {
        ensure_no_curved_types(geom.has_curved_types())?;
        let is_rectangle = geom.is_rectangle();
        Ok(Self {
            base: BasicPreparedGeometry::from_ref(geom),
            is_rectangle,
            caches: CacheSlot::Inline(PreparedPolygonCaches::default()),
        })
    }

    pub(crate) fn from_ref_with_cache(
        geom: GeometryRef<'a>,
        is_rectangle: bool,
        representative_pts: &'a [CoordinateXY],
        base_caches: &'a BasicPreparedCaches,
        caches: &'a PreparedPolygonCaches,
    ) -> Self {
        Self {
            base: BasicPreparedGeometry::from_ref_with_cache(geom, representative_pts, base_caches),
            is_rectangle,
            caches: CacheSlot::Borrowed(caches),
        }
    }

    pub(crate) fn clone_caches(&self) -> PreparedPolygonCaches {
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

    /// Returns `true` if the prepared geometry is an axis-aligned rectangular polygon.
    #[inline]
    pub const fn is_rectangle(&self) -> bool {
        self.is_rectangle
    }

    /// Returns the representative coordinates of this polygonal geometry.
    #[inline]
    pub fn representative_points(&self) -> &[CoordinateXY] {
        self.base.representative_points()
    }

    /// Returns the lazily built [`FastSegmentSetIntersectionFinder`] indexing all
    /// ring segments of this polygonal geometry (`getIntersectionFinder`).
    pub fn intersection_finder(&self) -> &FastSegmentSetIntersectionFinder {
        self.caches.seg_int_finder.get_or_init(|| {
            let seg_strings = SegmentStringUtil::extract_segment_strings(self.base.geometry());
            FastSegmentSetIntersectionFinder::from_owned(seg_strings)
        })
    }

    /// Returns a point-in-area locator for this polygonal geometry (`getPointLocator`).
    ///
    /// Uses [`SimplePointInAreaLocator`] on the first call and builds/reuses an
    /// [`IndexedPointInAreaLocator`] on the second and all subsequent calls, matching
    /// GEOS `PreparedPolygon::getPointLocator`.
    pub fn point_locator(&self) -> GeosResult<PolygonPointLocator<'_>> {
        if let Some(indexed) = self.caches.indexed_pt_locator.get() {
            return Ok(PolygonPointLocator::Indexed(indexed));
        }
        if !self.caches.simple_locator_used.swap(true, Ordering::AcqRel) {
            return Ok(PolygonPointLocator::Simple(
                SimplePointInAreaLocator::from_ref(self.base.geometry()),
            ));
        }
        let built = IndexedPointInAreaLocator::from_ref(self.base.geometry())?;
        Ok(PolygonPointLocator::Indexed(
            self.caches.indexed_pt_locator.get_or_init(|| built),
        ))
    }

    /// Locates a single 2D coordinate `pt` relative to this polygonal geometry.
    #[inline]
    pub fn locate_point(&self, pt: &CoordinateXY) -> GeosResult<Location> {
        Ok(self.point_locator()?.locate(pt))
    }

    #[inline]
    fn locate_xy_unchecked_env(&self, x: f64, y: f64) -> GeosResult<Location> {
        if let Some(indexed) = self.caches.indexed_pt_locator.get() {
            return Ok(indexed.locate_xy_unchecked_env(x, y));
        }
        Ok(self.point_locator()?.locate(&CoordinateXY::new(x, y)))
    }

    /// Returns the lazily built [`IndexedFacetDistance`] tree indexing all ring facets
    /// of this polygonal geometry (`getIndexedFacetDistance`).
    pub fn indexed_facet_distance(&self) -> GeosResult<&IndexedFacetDistance> {
        if let Some(idf) = self.caches.indexed_distance.get() {
            return Ok(idf);
        }
        let built = IndexedFacetDistance::from_ref(self.base.geometry())?;
        Ok(self.caches.indexed_distance.get_or_init(|| built))
    }

    /// Tests whether this polygon contains `g` (`PreparedPolygon::contains`).
    #[inline]
    pub fn contains(&self, g: &Geometry) -> GeosResult<bool> {
        self.contains_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::contains`].
    pub fn contains_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        if let GeometryRef::Point(pt) = g {
            return match pt.coordinate() {
                Some(c) => self.contains_xy(c.x, c.y),
                None => Ok(false),
            };
        }

        ensure_no_curved_types(g.has_curved_types())?;

        // short-circuit test
        if !self.base.envelope_covers(g) {
            return Ok(false);
        }

        // optimization for rectangles
        if self.is_rectangle {
            if let GeometryRef::Polygon(poly) = self.base.geometry() {
                return RectangleContains::new(poly).contains_ref(g);
            }
        }

        PreparedPolygonContains::contains_ref(self, g)
    }

    /// Allocation-free XY fast path testing `contains(self, Point(x, y))`.
    #[inline]
    pub fn contains_xy(&self, x: f64, y: f64) -> GeosResult<bool> {
        let env = self.base.geometry().envelope_internal();
        if !env.covers_xy(x, y) {
            return Ok(false);
        }
        if self.is_rectangle {
            return Ok(x > env.min_x() && x < env.max_x() && y > env.min_y() && y < env.max_y());
        }
        Ok(self.locate_xy_unchecked_env(x, y)? == Location::Interior)
    }

    /// Tests whether this polygon properly contains `g` (`PreparedPolygon::containsProperly`).
    #[inline]
    pub fn contains_properly(&self, g: &Geometry) -> GeosResult<bool> {
        self.contains_properly_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::contains_properly`].
    pub fn contains_properly_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        if let GeometryRef::Point(pt) = g {
            return match pt.coordinate() {
                Some(c) => self.contains_properly_xy(c.x, c.y),
                None => Ok(false),
            };
        }

        ensure_no_curved_types(g.has_curved_types())?;

        // short-circuit test
        if !self.base.envelope_covers(g) {
            return Ok(false);
        }

        PreparedPolygonContainsProperly::contains_properly_ref(self, g)
    }

    /// Allocation-free XY fast path testing `containsProperly(self, Point(x, y))`.
    #[inline]
    pub fn contains_properly_xy(&self, x: f64, y: f64) -> GeosResult<bool> {
        self.contains_xy(x, y)
    }

    /// Tests whether this polygon covers `g` (`PreparedPolygon::covers`).
    #[inline]
    pub fn covers(&self, g: &Geometry) -> GeosResult<bool> {
        self.covers_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::covers`].
    pub fn covers_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        if let GeometryRef::Point(pt) = g {
            return match pt.coordinate() {
                Some(c) => self.covers_xy(c.x, c.y),
                None => Ok(false),
            };
        }

        ensure_no_curved_types(g.has_curved_types())?;

        // short-circuit test
        if !self.base.envelope_covers(g) {
            return Ok(false);
        }

        // optimization for rectangle arguments
        if self.is_rectangle {
            return Ok(true);
        }

        PreparedPolygonCovers::covers_ref(self, g)
    }

    /// Allocation-free XY fast path testing `covers(self, Point(x, y))`.
    #[inline]
    pub fn covers_xy(&self, x: f64, y: f64) -> GeosResult<bool> {
        let env = self.base.geometry().envelope_internal();
        if !env.covers_xy(x, y) {
            return Ok(false);
        }
        if self.is_rectangle {
            return Ok(true);
        }
        Ok(self.locate_xy_unchecked_env(x, y)? != Location::Exterior)
    }

    /// Tests whether this polygon intersects `g` (`PreparedPolygon::intersects`).
    #[inline]
    pub fn intersects(&self, g: &Geometry) -> GeosResult<bool> {
        self.intersects_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::intersects`].
    pub fn intersects_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        if let GeometryRef::Point(pt) = g {
            return match pt.coordinate() {
                Some(c) => self.intersects_xy(c.x, c.y),
                None => Ok(false),
            };
        }

        ensure_no_curved_types(g.has_curved_types())?;

        // envelope test
        if !self.base.envelopes_intersect(g) {
            return Ok(false);
        }

        // optimization for rectangles
        if self.is_rectangle {
            if let GeometryRef::Polygon(poly) = self.base.geometry() {
                return RectangleIntersects::new(poly).intersects_ref(g);
            }
        }

        PreparedPolygonIntersects::intersects_ref(self, g)
    }

    /// Allocation-free XY fast path testing `intersects(self, Point(x, y))`.
    #[inline]
    pub fn intersects_xy(&self, x: f64, y: f64) -> GeosResult<bool> {
        let env = self.base.geometry().envelope_internal();
        if !env.intersects_xy(x, y) {
            return Ok(false);
        }
        if self.is_rectangle {
            return Ok(true);
        }
        Ok(self.locate_xy_unchecked_env(x, y)? != Location::Exterior)
    }

    /// Computes the minimum Euclidean distance between this polygon and `g`
    /// (`PreparedPolygon::distance`).
    #[inline]
    pub fn distance(&self, g: &Geometry) -> GeosResult<f64> {
        self.distance_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::distance`].
    #[inline]
    pub fn distance_ref(&self, g: GeometryRef<'_>) -> GeosResult<f64> {
        PreparedPolygonDistance::distance_ref(self, g)
    }

    /// Tests whether this polygon lies within distance `d` of `g`
    /// (`PreparedPolygon::isWithinDistance`).
    #[inline]
    pub fn is_within_distance(&self, g: &Geometry, d: f64) -> GeosResult<bool> {
        self.is_within_distance_ref(g.as_ref(), d)
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::is_within_distance`].
    #[inline]
    pub fn is_within_distance_ref(&self, g: GeometryRef<'_>, d: f64) -> GeosResult<bool> {
        PreparedPolygonDistance::new(self).is_within_distance_ref(g, d)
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

    /// Computes the nearest pair of points between this polygon and `g`.
    #[inline]
    pub fn nearest_points(&self, g: &Geometry) -> GeosResult<Option<CoordinateSequence>> {
        self.base.nearest_points(g)
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::nearest_points`].
    #[inline]
    pub fn nearest_points_ref(&self, g: GeometryRef<'_>) -> GeosResult<Option<CoordinateSequence>> {
        self.base.nearest_points_ref(g)
    }
}

impl PreparedGeometryOps for PreparedPolygon<'_> {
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
// PreparedPolygonPredicate
// ============================================================================

struct LocationMatchingFilter<'a> {
    pt_locator: PolygonPointLocator<'a>,
    test_loc: Location,
    found: bool,
}

impl GeometryComponentFilter for LocationMatchingFilter<'_> {
    fn filter_ro(&mut self, g: GeometryRef<'_>) {
        if g.is_empty() {
            return;
        }
        if let Some(pt) = g.coordinate() {
            if self.pt_locator.locate(&pt) == self.test_loc {
                self.found = true;
            }
        }
    }

    #[inline]
    fn is_done(&self) -> bool {
        self.found
    }
}

struct LocationNotMatchingFilter<'a> {
    pt_locator: PolygonPointLocator<'a>,
    test_loc: Location,
    found: bool,
}

impl GeometryComponentFilter for LocationNotMatchingFilter<'_> {
    fn filter_ro(&mut self, g: GeometryRef<'_>) {
        if g.is_empty() {
            return;
        }
        if let Some(pt) = g.coordinate() {
            if self.pt_locator.locate(&pt) != self.test_loc {
                self.found = true;
            }
        }
    }

    #[inline]
    fn is_done(&self) -> bool {
        self.found
    }
}

struct OutermostLocationFilter<'a> {
    pt_locator: PolygonPointLocator<'a>,
    outermost_loc: Location,
    done: bool,
}

impl GeometryComponentFilter for OutermostLocationFilter<'_> {
    fn filter_ro(&mut self, g: GeometryRef<'_>) {
        if g.is_empty() {
            return;
        }
        if let Some(pt) = g.coordinate() {
            let loc = self.pt_locator.locate(&pt);
            if loc == Location::Exterior {
                self.outermost_loc = Location::Exterior;
                self.done = true;
            } else if matches!(self.outermost_loc, Location::None | Location::Interior) {
                self.outermost_loc = loc;
            }
        }
    }

    #[inline]
    fn is_done(&self) -> bool {
        self.done
    }
}

/// Base helper for predicate operations on [`PreparedPolygon`]
/// (`geos::geom::prep::PreparedPolygonPredicate`).
#[derive(Debug, Clone, Copy)]
pub struct PreparedPolygonPredicate<'a, 'b> {
    prep_poly: &'b PreparedPolygon<'a>,
}

impl<'a, 'b> PreparedPolygonPredicate<'a, 'b> {
    /// Creates a `PreparedPolygonPredicate` bound to `prep_poly`.
    #[inline]
    pub const fn new(prep_poly: &'b PreparedPolygon<'a>) -> Self {
        Self { prep_poly }
    }

    /// Returns the bound [`PreparedPolygon`].
    #[inline]
    pub const fn prepared_polygon(&self) -> &'b PreparedPolygon<'a> {
        self.prep_poly
    }

    /// Returns the outermost [`Location`] among a test point from each component of
    /// `test_geom` (`getOutermostTestComponentLocation`).
    pub fn get_outermost_test_component_location(
        &self,
        test_geom: GeometryRef<'_>,
    ) -> GeosResult<Location> {
        let mut filter = OutermostLocationFilter {
            pt_locator: self.prep_poly.point_locator()?,
            outermost_loc: Location::None,
            done: false,
        };
        test_geom.apply_component_filter_ro(&mut filter);
        Ok(filter.outermost_loc)
    }

    /// Tests whether all components of `test_geom` have their test point strictly in
    /// the interior of the target polygon (`isAllTestComponentsInTargetInterior`).
    pub fn is_all_test_components_in_target_interior(
        &self,
        test_geom: GeometryRef<'_>,
    ) -> GeosResult<bool> {
        let mut filter = LocationNotMatchingFilter {
            pt_locator: self.prep_poly.point_locator()?,
            test_loc: Location::Interior,
            found: false,
        };
        test_geom.apply_component_filter_ro(&mut filter);
        Ok(!filter.found)
    }

    /// Tests whether any component of `test_geom` intersects (interior or boundary)
    /// the target polygon (`isAnyTestComponentInTarget`).
    pub fn is_any_test_component_in_target(&self, test_geom: GeometryRef<'_>) -> GeosResult<bool> {
        let mut filter = LocationNotMatchingFilter {
            pt_locator: self.prep_poly.point_locator()?,
            test_loc: Location::Exterior,
            found: false,
        };
        test_geom.apply_component_filter_ro(&mut filter);
        Ok(filter.found)
    }

    /// Tests whether any component of `test_geom` lies strictly in the interior of
    /// the target polygon (`isAnyTestComponentInTargetInterior`).
    pub fn is_any_test_component_in_target_interior(
        &self,
        test_geom: GeometryRef<'_>,
    ) -> GeosResult<bool> {
        let mut filter = LocationMatchingFilter {
            pt_locator: self.prep_poly.point_locator()?,
            test_loc: Location::Interior,
            found: false,
        };
        test_geom.apply_component_filter_ro(&mut filter);
        Ok(filter.found)
    }

    /// Tests whether any representative point of the target geometry lies inside or on
    /// the boundary of areal `test_geom` (`isAnyTargetComponentInAreaTest`).
    pub fn is_any_target_component_in_area_test(
        &self,
        test_geom: GeometryRef<'_>,
        target_rep_pts: &[CoordinateXY],
    ) -> bool {
        let pia_loc = SimplePointInAreaLocator::from_ref(test_geom);
        for pt in target_rep_pts {
            if pia_loc.locate(pt) != Location::Exterior {
                return true;
            }
        }
        false
    }
}

// ============================================================================
// AbstractPreparedPolygonContains
// ============================================================================

/// Shared core logic for evaluating `contains` and `covers` on a [`PreparedPolygon`]
/// (`geos::geom::prep::AbstractPreparedPolygonContains`).
#[derive(Debug, Clone, Copy)]
pub struct AbstractPreparedPolygonContains<'a, 'b> {
    predicate: PreparedPolygonPredicate<'a, 'b>,
    has_segment_intersection: bool,
    has_proper_intersection: bool,
    has_non_proper_intersection: bool,
    require_some_point_in_interior: bool,
}

impl<'a, 'b> AbstractPreparedPolygonContains<'a, 'b> {
    /// Creates an evaluator with `require_some_point_in_interior = true` (for `contains`).
    #[inline]
    pub const fn new(prep_poly: &'b PreparedPolygon<'a>) -> Self {
        Self::with_require_interior(prep_poly, true)
    }

    /// Creates an evaluator configuring whether at least one point must lie in the
    /// interior (`true` for `contains`, `false` for `covers`).
    #[inline]
    pub const fn with_require_interior(
        prep_poly: &'b PreparedPolygon<'a>,
        require_some_point_in_interior: bool,
    ) -> Self {
        Self {
            predicate: PreparedPolygonPredicate::new(prep_poly),
            has_segment_intersection: false,
            has_proper_intersection: false,
            has_non_proper_intersection: false,
            require_some_point_in_interior,
        }
    }

    /// Evaluates `contains` or `covers` for `geom`, invoking `full_topological_predicate`
    /// only when short-circuit tests are inconclusive (`AbstractPreparedPolygonContains::eval`).
    pub fn eval(
        &mut self,
        geom: GeometryRef<'_>,
        full_topological_predicate: impl FnOnce(
            &PreparedPolygon<'a>,
            GeometryRef<'_>,
        ) -> GeosResult<bool>,
    ) -> GeosResult<bool> {
        ensure_no_curved_types(geom.has_curved_types())?;

        // Do point-in-poly tests first, since they are cheaper and may result
        // in a quick negative result.
        let outermost_loc = self.predicate.get_outermost_test_component_location(geom)?;

        if outermost_loc == Location::Exterior {
            return Ok(false);
        }

        // Check point components of the test geometry
        if geom.has_dimension(Dimension::P) {
            if geom.is_dimension_strict(Dimension::P) {
                return self.eval_point_test_geom(geom, outermost_loc);
            }

            // Mixed-dimension collections including points require full topology
            return full_topological_predicate(self.predicate.prepared_polygon(), geom);
        }

        let proper_intersection_implies_not_contained =
            self.is_proper_intersection_implies_not_contained_situation(geom);

        // Find all intersection types which exist
        self.find_and_classify_intersections(geom);

        if proper_intersection_implies_not_contained && self.has_proper_intersection {
            return Ok(false);
        }

        // If all intersections are proper (no non-proper vertex touches occur),
        // the Epsilon-Neighbourhood Exterior Intersection condition implies not contained.
        if self.has_segment_intersection && !self.has_non_proper_intersection {
            return Ok(false);
        }

        // Boundary interactions with non-proper intersections require full topology.
        if self.has_segment_intersection {
            return full_topological_predicate(self.predicate.prepared_polygon(), geom);
        }

        // Check whether a ring of the target lies inside a test polygon
        if matches!(
            geom.geometry_type_id(),
            GeometryTypeId::MultiPolygon | GeometryTypeId::Polygon
        ) {
            let prep_poly = self.predicate.prepared_polygon();
            if self
                .predicate
                .is_any_target_component_in_area_test(geom, prep_poly.representative_points())
            {
                return Ok(false);
            }
        }

        Ok(true)
    }

    fn eval_point_test_geom(
        &self,
        geom: GeometryRef<'_>,
        outermost_loc: Location,
    ) -> GeosResult<bool> {
        if outermost_loc == Location::Exterior {
            return Ok(false);
        }
        if !self.require_some_point_in_interior {
            return Ok(true);
        }
        if outermost_loc == Location::Interior {
            return Ok(true);
        }
        if geom.num_points() <= 1 {
            return Ok(false);
        }
        self.predicate
            .is_any_test_component_in_target_interior(geom)
    }

    fn is_proper_intersection_implies_not_contained_situation(
        &self,
        test_geom: GeometryRef<'_>,
    ) -> bool {
        if matches!(
            test_geom.geometry_type_id(),
            GeometryTypeId::MultiPolygon | GeometryTypeId::Polygon
        ) {
            return true;
        }
        Self::is_single_shell(self.predicate.prepared_polygon().geometry())
    }

    fn is_single_shell(geom: GeometryRef<'_>) -> bool {
        if geom.num_geometries() != 1 {
            return false;
        }
        match geom.geometry_n(0) {
            Some(GeometryRef::Polygon(poly)) => poly.num_interior_rings() == 0,
            _ => false,
        }
    }

    fn find_and_classify_intersections(&mut self, geom: GeometryRef<'_>) {
        let line_seg_str = SegmentStringUtil::extract_segment_strings(geom);
        let mut int_detector = SegmentIntersectionDetector::new(LineIntersector::new());
        int_detector.set_find_all_intersection_types(true);

        self.predicate
            .prepared_polygon()
            .intersection_finder()
            .intersects_with_detector(&line_seg_str, &mut int_detector);

        self.has_segment_intersection = int_detector.has_intersection();
        self.has_proper_intersection = int_detector.has_proper_intersection();
        self.has_non_proper_intersection = int_detector.has_non_proper_intersection();
    }
}

// ============================================================================
// PreparedPolygonContains
// ============================================================================

/// Computes the `contains` spatial relationship predicate for a [`PreparedPolygon`]
/// (`geos::geom::prep::PreparedPolygonContains`).
#[derive(Debug, Clone, Copy)]
pub struct PreparedPolygonContains<'a, 'b> {
    inner: AbstractPreparedPolygonContains<'a, 'b>,
}

impl<'a, 'b> PreparedPolygonContains<'a, 'b> {
    /// Creates an evaluator bound to `prep_poly`.
    #[inline]
    pub const fn new(prep_poly: &'b PreparedPolygon<'a>) -> Self {
        Self {
            inner: AbstractPreparedPolygonContains::new(prep_poly),
        }
    }

    /// Evaluates `contains` between `prep` and `geom`.
    #[inline]
    pub fn contains(prep: &'b PreparedPolygon<'a>, geom: &Geometry) -> GeosResult<bool> {
        Self::contains_ref(prep, geom.as_ref())
    }

    /// Borrowed-[`GeometryRef`] convenience wrapper.
    #[inline]
    pub fn contains_ref(prep: &'b PreparedPolygon<'a>, geom: GeometryRef<'_>) -> GeosResult<bool> {
        let mut op = Self::new(prep);
        op.eval_ref(geom)
    }

    /// Tests whether the prepared polygon contains `geom`.
    #[inline]
    pub fn eval(&mut self, geom: &Geometry) -> GeosResult<bool> {
        self.eval_ref(geom.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::eval`].
    #[inline]
    pub fn eval_ref(&mut self, geom: GeometryRef<'_>) -> GeosResult<bool> {
        self.inner
            .eval(geom, |prep_poly, g| prep_poly.as_basic().contains_ref(g))
    }
}

// ============================================================================
// PreparedPolygonCovers
// ============================================================================

/// Computes the `covers` spatial relationship predicate for a [`PreparedPolygon`]
/// (`geos::geom::prep::PreparedPolygonCovers`).
#[derive(Debug, Clone, Copy)]
pub struct PreparedPolygonCovers<'a, 'b> {
    inner: AbstractPreparedPolygonContains<'a, 'b>,
}

impl<'a, 'b> PreparedPolygonCovers<'a, 'b> {
    /// Creates an evaluator bound to `prep_poly`.
    #[inline]
    pub const fn new(prep_poly: &'b PreparedPolygon<'a>) -> Self {
        Self {
            inner: AbstractPreparedPolygonContains::with_require_interior(prep_poly, false),
        }
    }

    /// Evaluates `covers` between `prep` and `geom`.
    #[inline]
    pub fn covers(prep: &'b PreparedPolygon<'a>, geom: &Geometry) -> GeosResult<bool> {
        Self::covers_ref(prep, geom.as_ref())
    }

    /// Borrowed-[`GeometryRef`] convenience wrapper.
    #[inline]
    pub fn covers_ref(prep: &'b PreparedPolygon<'a>, geom: GeometryRef<'_>) -> GeosResult<bool> {
        let mut op = Self::new(prep);
        op.eval_ref(geom)
    }

    /// Tests whether the prepared polygon covers `geom`.
    #[inline]
    pub fn eval(&mut self, geom: &Geometry) -> GeosResult<bool> {
        self.eval_ref(geom.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::eval`].
    #[inline]
    pub fn eval_ref(&mut self, geom: GeometryRef<'_>) -> GeosResult<bool> {
        self.inner
            .eval(geom, |prep_poly, g| prep_poly.as_basic().covers_ref(g))
    }
}

// ============================================================================
// PreparedPolygonContainsProperly
// ============================================================================

/// Computes the `containsProperly` spatial relationship predicate for a
/// [`PreparedPolygon`] (`geos::geom::prep::PreparedPolygonContainsProperly`).
#[derive(Debug, Clone, Copy)]
pub struct PreparedPolygonContainsProperly<'a, 'b> {
    predicate: PreparedPolygonPredicate<'a, 'b>,
}

impl<'a, 'b> PreparedPolygonContainsProperly<'a, 'b> {
    /// Creates an evaluator bound to `prep_poly`.
    #[inline]
    pub const fn new(prep_poly: &'b PreparedPolygon<'a>) -> Self {
        Self {
            predicate: PreparedPolygonPredicate::new(prep_poly),
        }
    }

    /// Evaluates `containsProperly` between `prep` and `geom`.
    #[inline]
    pub fn contains_properly(prep: &'b PreparedPolygon<'a>, geom: &Geometry) -> GeosResult<bool> {
        Self::contains_properly_ref(prep, geom.as_ref())
    }

    /// Borrowed-[`GeometryRef`] convenience wrapper.
    #[inline]
    pub fn contains_properly_ref(
        prep: &'b PreparedPolygon<'a>,
        geom: GeometryRef<'_>,
    ) -> GeosResult<bool> {
        Self::new(prep).eval_ref(geom)
    }

    /// Tests whether the prepared polygon properly contains `geom`.
    #[inline]
    pub fn eval(&self, geom: &Geometry) -> GeosResult<bool> {
        self.eval_ref(geom.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::eval`].
    pub fn eval_ref(&self, geom: GeometryRef<'_>) -> GeosResult<bool> {
        ensure_no_curved_types(geom.has_curved_types())?;

        // Do point-in-poly tests first, since they are cheaper and may result
        // in a quick negative result.
        if !self
            .predicate
            .is_all_test_components_in_target_interior(geom)?
        {
            return Ok(false);
        }

        // If any segments intersect, result is false
        let prep_poly = self.predicate.prepared_polygon();
        let line_seg_str = SegmentStringUtil::extract_segment_strings(geom);
        if prep_poly.intersection_finder().intersects(&line_seg_str) {
            return Ok(false);
        }

        // Given that no segments intersect, if any vertex of the target is contained
        // in some test polygon component, the test is NOT properly contained.
        if matches!(
            geom.geometry_type_id(),
            GeometryTypeId::MultiPolygon | GeometryTypeId::Polygon
        ) && self
            .predicate
            .is_any_target_component_in_area_test(geom, prep_poly.representative_points())
        {
            return Ok(false);
        }

        Ok(true)
    }
}

// ============================================================================
// PreparedPolygonIntersects
// ============================================================================

/// Computes the `intersects` spatial relationship predicate for a [`PreparedPolygon`]
/// (`geos::geom::prep::PreparedPolygonIntersects`).
#[derive(Debug, Clone, Copy)]
pub struct PreparedPolygonIntersects<'a, 'b> {
    predicate: PreparedPolygonPredicate<'a, 'b>,
}

impl<'a, 'b> PreparedPolygonIntersects<'a, 'b> {
    /// Creates an evaluator bound to `prep_poly`.
    #[inline]
    pub const fn new(prep_poly: &'b PreparedPolygon<'a>) -> Self {
        Self {
            predicate: PreparedPolygonPredicate::new(prep_poly),
        }
    }

    /// Evaluates `intersects` between `prep` and `geom`.
    #[inline]
    pub fn intersects(prep: &'b PreparedPolygon<'a>, geom: &Geometry) -> GeosResult<bool> {
        Self::intersects_ref(prep, geom.as_ref())
    }

    /// Borrowed-[`GeometryRef`] convenience wrapper.
    #[inline]
    pub fn intersects_ref(
        prep: &'b PreparedPolygon<'a>,
        geom: GeometryRef<'_>,
    ) -> GeosResult<bool> {
        Self::new(prep).eval_ref(geom)
    }

    /// Tests whether the prepared polygon intersects `geom`.
    #[inline]
    pub fn eval(&self, geom: &Geometry) -> GeosResult<bool> {
        self.eval_ref(geom.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::eval`].
    pub fn eval_ref(&self, geom: GeometryRef<'_>) -> GeosResult<bool> {
        // Point-in-poly tests first for quick positive result
        if self.predicate.is_any_test_component_in_target(geom)? {
            return Ok(true);
        }

        if geom.is_dimension_strict(Dimension::P) {
            // Point-in-poly failed (including boundary), so no intersection is possible
            return Ok(false);
        }

        // If any segments intersect, result is true
        let prep_poly = self.predicate.prepared_polygon();
        let line_seg_str = SegmentStringUtil::extract_segment_strings(geom);
        if prep_poly.intersection_finder().intersects(&line_seg_str) {
            return Ok(true);
        }

        // For A/A with no intersecting segments, test for proper inclusion of target in test
        if geom.dimension() == Dimension::A
            && self
                .predicate
                .is_any_target_component_in_area_test(geom, prep_poly.representative_points())
        {
            return Ok(true);
        }

        Ok(false)
    }
}

// ============================================================================
// PreparedPolygonDistance
// ============================================================================

/// Computes distance and `is_within_distance` for a [`PreparedPolygon`] using its
/// point-in-area locator and cached [`IndexedFacetDistance`] tree
/// (`geos::geom::prep::PreparedPolygonDistance`).
#[derive(Debug, Clone, Copy)]
pub struct PreparedPolygonDistance<'a, 'b> {
    predicate: PreparedPolygonPredicate<'a, 'b>,
}

impl<'a, 'b> PreparedPolygonDistance<'a, 'b> {
    /// Creates an evaluator bound to `prep_poly`.
    #[inline]
    pub const fn new(prep_poly: &'b PreparedPolygon<'a>) -> Self {
        Self {
            predicate: PreparedPolygonPredicate::new(prep_poly),
        }
    }

    /// Computes the distance between `prep` and `geom`.
    #[inline]
    pub fn distance(prep: &'b PreparedPolygon<'a>, geom: &Geometry) -> GeosResult<f64> {
        Self::distance_ref(prep, geom.as_ref())
    }

    /// Borrowed-[`GeometryRef`] convenience wrapper.
    #[inline]
    pub fn distance_ref(prep: &'b PreparedPolygon<'a>, geom: GeometryRef<'_>) -> GeosResult<f64> {
        Self::new(prep).eval_distance_ref(geom)
    }

    /// Computes the minimum Euclidean distance between the prepared polygon and `g`
    /// (`f64::INFINITY` if either geometry is empty).
    #[inline]
    pub fn eval_distance(&self, g: &Geometry) -> GeosResult<f64> {
        self.eval_distance_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::eval_distance`].
    pub fn eval_distance_ref(&self, g: GeometryRef<'_>) -> GeosResult<f64> {
        let prep_poly = self.predicate.prepared_polygon();
        if prep_poly.geometry().is_empty() || g.is_empty() {
            return Ok(f64::INFINITY);
        }
        ensure_no_curved_types(g.has_curved_types())?;

        // If any point from g is contained by prep_poly, distance is zero
        if self.predicate.is_any_test_component_in_target(g)? {
            return Ok(0.0);
        }

        // Perform indexed facet distance calculation between boundaries
        let dist = prep_poly.indexed_facet_distance()?.distance_ref(g)?;

        // If any point from prep_poly is contained by areal g, distance is zero
        if g.dimension() == Dimension::A
            && dist > 0.0
            && self
                .predicate
                .is_any_target_component_in_area_test(g, prep_poly.representative_points())
        {
            return Ok(0.0);
        }

        Ok(dist)
    }

    /// Tests whether the prepared polygon lies within distance `d` of `g`.
    #[inline]
    pub fn is_within_distance(&self, g: &Geometry, d: f64) -> GeosResult<bool> {
        self.is_within_distance_ref(g.as_ref(), d)
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::is_within_distance`].
    pub fn is_within_distance_ref(&self, g: GeometryRef<'_>, d: f64) -> GeosResult<bool> {
        let prep_poly = self.predicate.prepared_polygon();
        if prep_poly.geometry().is_empty() || g.is_empty() {
            return Ok(false);
        }
        ensure_no_curved_types(g.has_curved_types())?;
        if d < 0.0 || d.is_nan() {
            return Ok(false);
        }

        // If any point from g is contained by prep_poly, distance is zero
        if self.predicate.is_any_test_component_in_target(g)? {
            return Ok(true);
        }

        // Perform indexed facet distance check between boundaries
        let within_distance = prep_poly
            .indexed_facet_distance()?
            .is_within_distance_ref(g, d)?;

        // If any point from prep_poly is contained by areal g, distance is zero
        if g.dimension() == Dimension::A && !within_distance {
            return Ok(self
                .predicate
                .is_any_target_component_in_area_test(g, prep_poly.representative_points()));
        }

        Ok(within_distance)
    }
}
