//! Prepared geometries (`geos::geom::prep`) matching GEOS 3.15.1:
//! - [`PreparedGeometryOps`] trait (`PreparedGeometry.h`)
//! - [`PreparedGeometry`] concrete dispatch enum (`PreparedGeometry.h`)
//! - [`PreparedGeometryFactory`] (`PreparedGeometryFactory.h/.cpp`)
//! - [`BasicPreparedGeometry`] (`BasicPreparedGeometry.h/.cpp`)
//! - [`PreparedPoint`] (`PreparedPoint.h/.cpp`)
//! - [`PreparedLineString`] (`PreparedLineString*.h/.cpp`)
//! - [`PreparedPolygon`] (`PreparedPolygon*.h/.cpp`, `AbstractPreparedPolygonContains.h/.cpp`)

pub mod basic;
pub mod line_string;
pub mod point;
pub mod polygon;

use crate::core::util::ensure_no_curved_types;
use crate::core::{CoordinateSequence, GeosResult, IntersectionMatrix};
use crate::geom::{Geometry, GeometryRef, GeometryTypeId};

pub use basic::BasicPreparedGeometry;
pub use line_string::{
    PreparedLineString, PreparedLineStringDistance, PreparedLineStringIntersects,
    PreparedLineStringNearestPoints,
};
pub use point::PreparedPoint;
pub use polygon::{
    AbstractPreparedPolygonContains, PolygonPointLocator, PreparedPolygon, PreparedPolygonContains,
    PreparedPolygonContainsProperly, PreparedPolygonCovers, PreparedPolygonDistance,
    PreparedPolygonIntersects, PreparedPolygonPredicate,
};

// ============================================================================
// PreparedGeometryOps trait
// ============================================================================

/// Common interface for prepared geometry implementations
/// (`geos::geom::prep::PreparedGeometry`).
///
/// All query methods accept `&self` and are safe to invoke concurrently across threads
/// without external synchronization.
pub trait PreparedGeometryOps {
    /// Returns the original base geometry that has been prepared (`getGeometry`).
    fn geometry(&self) -> GeometryRef<'_>;

    /// Tests whether the base geometry contains `g` (`contains`).
    fn contains_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool>;

    /// Tests whether the base geometry contains `g`.
    #[inline]
    fn contains(&self, g: &Geometry) -> GeosResult<bool> {
        self.contains_ref(g.as_ref())
    }

    /// Fast path testing whether the base geometry contains point `(x, y)` (`containsXY`).
    fn contains_xy(&self, x: f64, y: f64) -> GeosResult<bool>;

    /// Tests whether the base geometry properly contains `g` (`containsProperly`,
    /// DE-9IM `"T**FF*FF*"`).
    fn contains_properly_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool>;

    /// Tests whether the base geometry properly contains `g`.
    #[inline]
    fn contains_properly(&self, g: &Geometry) -> GeosResult<bool> {
        self.contains_properly_ref(g.as_ref())
    }

    /// Tests whether the base geometry is covered by `g` (`coveredBy`).
    fn covered_by_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool>;

    /// Tests whether the base geometry is covered by `g`.
    #[inline]
    fn covered_by(&self, g: &Geometry) -> GeosResult<bool> {
        self.covered_by_ref(g.as_ref())
    }

    /// Tests whether the base geometry covers `g` (`covers`).
    fn covers_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool>;

    /// Tests whether the base geometry covers `g`.
    #[inline]
    fn covers(&self, g: &Geometry) -> GeosResult<bool> {
        self.covers_ref(g.as_ref())
    }

    /// Tests whether the base geometry crosses `g` (`crosses`).
    fn crosses_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool>;

    /// Tests whether the base geometry crosses `g`.
    #[inline]
    fn crosses(&self, g: &Geometry) -> GeosResult<bool> {
        self.crosses_ref(g.as_ref())
    }

    /// Tests whether the base geometry is disjoint from `g` (`disjoint`).
    fn disjoint_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool>;

    /// Tests whether the base geometry is disjoint from `g`.
    #[inline]
    fn disjoint(&self, g: &Geometry) -> GeosResult<bool> {
        self.disjoint_ref(g.as_ref())
    }

    /// Tests whether the base geometry intersects `g` (`intersects`).
    fn intersects_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool>;

    /// Tests whether the base geometry intersects `g`.
    #[inline]
    fn intersects(&self, g: &Geometry) -> GeosResult<bool> {
        self.intersects_ref(g.as_ref())
    }

    /// Fast path testing whether the base geometry intersects point `(x, y)` (`intersectsXY`).
    fn intersects_xy(&self, x: f64, y: f64) -> GeosResult<bool>;

    /// Tests whether the base geometry overlaps `g` (`overlaps`).
    fn overlaps_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool>;

    /// Tests whether the base geometry overlaps `g`.
    #[inline]
    fn overlaps(&self, g: &Geometry) -> GeosResult<bool> {
        self.overlaps_ref(g.as_ref())
    }

    /// Tests whether the base geometry touches `g` (`touches`).
    fn touches_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool>;

    /// Tests whether the base geometry touches `g`.
    #[inline]
    fn touches(&self, g: &Geometry) -> GeosResult<bool> {
        self.touches_ref(g.as_ref())
    }

    /// Tests whether the base geometry is within `g` (`within`).
    fn within_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool>;

    /// Tests whether the base geometry is within `g`.
    #[inline]
    fn within(&self, g: &Geometry) -> GeosResult<bool> {
        self.within_ref(g.as_ref())
    }

    /// Computes the full DE-9IM [`IntersectionMatrix`] against `g` (`relate`).
    fn relate_ref(&self, g: GeometryRef<'_>) -> GeosResult<IntersectionMatrix>;

    /// Computes the full DE-9IM [`IntersectionMatrix`] against `g`.
    #[inline]
    fn relate(&self, g: &Geometry) -> GeosResult<IntersectionMatrix> {
        self.relate_ref(g.as_ref())
    }

    /// Tests whether the DE-9IM matrix against `g` matches `pat` (`relate(g, pat)`).
    fn relate_pattern_ref(&self, g: GeometryRef<'_>, pat: &str) -> GeosResult<bool>;

    /// Tests whether the DE-9IM matrix against `g` matches `pat`.
    #[inline]
    fn relate_pattern(&self, g: &Geometry, pat: &str) -> GeosResult<bool> {
        self.relate_pattern_ref(g.as_ref(), pat)
    }

    /// Computes the nearest pair of points between the base geometry and `g`,
    /// returning `Ok(None)` if either geometry is empty (`nearestPoints`).
    fn nearest_points_ref(&self, g: GeometryRef<'_>) -> GeosResult<Option<CoordinateSequence>>;

    /// Computes the nearest pair of points between the base geometry and `g`.
    #[inline]
    fn nearest_points(&self, g: &Geometry) -> GeosResult<Option<CoordinateSequence>> {
        self.nearest_points_ref(g.as_ref())
    }

    /// Computes the minimum Euclidean distance between the base geometry and `g`,
    /// returning `Ok(f64::INFINITY)` if either geometry is empty (`distance`).
    fn distance_ref(&self, g: GeometryRef<'_>) -> GeosResult<f64>;

    /// Computes the minimum Euclidean distance between the base geometry and `g`.
    #[inline]
    fn distance(&self, g: &Geometry) -> GeosResult<f64> {
        self.distance_ref(g.as_ref())
    }

    /// Tests whether the base geometry lies within `dist` of `g` (`isWithinDistance`).
    fn is_within_distance_ref(&self, g: GeometryRef<'_>, dist: f64) -> GeosResult<bool>;

    /// Tests whether the base geometry lies within `dist` of `g`.
    #[inline]
    fn is_within_distance(&self, g: &Geometry, dist: f64) -> GeosResult<bool> {
        self.is_within_distance_ref(g.as_ref(), dist)
    }
}

// ============================================================================
// PreparedGeometry dispatch enum
// ============================================================================

/// Concrete prepared geometry selected by [`PreparedGeometryFactory`] based on the
/// input geometry's type (`geos::geom::prep::PreparedGeometry`).
///
/// Using an enum instead of heap-allocated trait objects eliminates dynamic dispatch
/// overhead in tight batch loops while keeping the full [`PreparedGeometryOps`] interface
/// available both as inherent methods and via trait bounds.
#[derive(Debug, Clone)]
pub enum PreparedGeometry<'a> {
    /// Prepared `Point` or `MultiPoint`.
    Point(PreparedPoint<'a>),
    /// Prepared `LinearRing`, `LineString`, or `MultiLineString`.
    LineString(PreparedLineString<'a>),
    /// Prepared `Polygon` or `MultiPolygon`.
    Polygon(PreparedPolygon<'a>),
    /// Fallback prepared implementation (e.g., `GeometryCollection`).
    Basic(BasicPreparedGeometry<'a>),
}

macro_rules! dispatch_prep {
    ($self:expr, $method:ident $(, $arg:expr)*) => {
        match $self {
            Self::Point(p) => p.$method($($arg),*),
            Self::LineString(l) => l.$method($($arg),*),
            Self::Polygon(p) => p.$method($($arg),*),
            Self::Basic(b) => b.$method($($arg),*),
        }
    };
}

impl<'a> PreparedGeometry<'a> {
    /// Prepares `geom` using [`PreparedGeometryFactory::prepare`].
    #[inline]
    pub fn prepare(geom: &'a Geometry) -> GeosResult<Self> {
        PreparedGeometryFactory::prepare(geom)
    }

    /// Prepares a borrowed [`GeometryRef`] using [`PreparedGeometryFactory::prepare_ref`].
    #[inline]
    pub fn prepare_ref(geom: GeometryRef<'a>) -> GeosResult<Self> {
        PreparedGeometryFactory::prepare_ref(geom)
    }

    /// Returns the original base geometry that has been prepared.
    #[inline]
    pub const fn geometry(&self) -> GeometryRef<'a> {
        match self {
            Self::Point(p) => p.geometry(),
            Self::LineString(l) => l.geometry(),
            Self::Polygon(p) => p.geometry(),
            Self::Basic(b) => b.geometry(),
        }
    }

    /// Tests `contains(self, g)`.
    #[inline]
    pub fn contains(&self, g: &Geometry) -> GeosResult<bool> {
        self.contains_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::contains`].
    #[inline]
    pub fn contains_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        dispatch_prep!(self, contains_ref, g)
    }

    /// Fast path testing `contains(self, Point(x, y))`.
    #[inline]
    pub fn contains_xy(&self, x: f64, y: f64) -> GeosResult<bool> {
        dispatch_prep!(self, contains_xy, x, y)
    }

    /// Tests `containsProperly(self, g)`.
    #[inline]
    pub fn contains_properly(&self, g: &Geometry) -> GeosResult<bool> {
        self.contains_properly_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::contains_properly`].
    #[inline]
    pub fn contains_properly_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        dispatch_prep!(self, contains_properly_ref, g)
    }

    /// Tests `coveredBy(self, g)`.
    #[inline]
    pub fn covered_by(&self, g: &Geometry) -> GeosResult<bool> {
        self.covered_by_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::covered_by`].
    #[inline]
    pub fn covered_by_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        dispatch_prep!(self, covered_by_ref, g)
    }

    /// Tests `covers(self, g)`.
    #[inline]
    pub fn covers(&self, g: &Geometry) -> GeosResult<bool> {
        self.covers_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::covers`].
    #[inline]
    pub fn covers_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        dispatch_prep!(self, covers_ref, g)
    }

    /// Tests `crosses(self, g)`.
    #[inline]
    pub fn crosses(&self, g: &Geometry) -> GeosResult<bool> {
        self.crosses_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::crosses`].
    #[inline]
    pub fn crosses_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        dispatch_prep!(self, crosses_ref, g)
    }

    /// Tests `disjoint(self, g)`.
    #[inline]
    pub fn disjoint(&self, g: &Geometry) -> GeosResult<bool> {
        self.disjoint_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::disjoint`].
    #[inline]
    pub fn disjoint_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        dispatch_prep!(self, disjoint_ref, g)
    }

    /// Tests `intersects(self, g)`.
    #[inline]
    pub fn intersects(&self, g: &Geometry) -> GeosResult<bool> {
        self.intersects_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::intersects`].
    #[inline]
    pub fn intersects_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        dispatch_prep!(self, intersects_ref, g)
    }

    /// Fast path testing `intersects(self, Point(x, y))`.
    #[inline]
    pub fn intersects_xy(&self, x: f64, y: f64) -> GeosResult<bool> {
        dispatch_prep!(self, intersects_xy, x, y)
    }

    /// Tests `overlaps(self, g)`.
    #[inline]
    pub fn overlaps(&self, g: &Geometry) -> GeosResult<bool> {
        self.overlaps_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::overlaps`].
    #[inline]
    pub fn overlaps_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        dispatch_prep!(self, overlaps_ref, g)
    }

    /// Tests `touches(self, g)`.
    #[inline]
    pub fn touches(&self, g: &Geometry) -> GeosResult<bool> {
        self.touches_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::touches`].
    #[inline]
    pub fn touches_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        dispatch_prep!(self, touches_ref, g)
    }

    /// Tests `within(self, g)`.
    #[inline]
    pub fn within(&self, g: &Geometry) -> GeosResult<bool> {
        self.within_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::within`].
    #[inline]
    pub fn within_ref(&self, g: GeometryRef<'_>) -> GeosResult<bool> {
        dispatch_prep!(self, within_ref, g)
    }

    /// Computes the full DE-9IM [`IntersectionMatrix`] against `g`.
    #[inline]
    pub fn relate(&self, g: &Geometry) -> GeosResult<IntersectionMatrix> {
        self.relate_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::relate`].
    #[inline]
    pub fn relate_ref(&self, g: GeometryRef<'_>) -> GeosResult<IntersectionMatrix> {
        dispatch_prep!(self, relate_ref, g)
    }

    /// Tests whether the DE-9IM matrix against `g` matches `pat`.
    #[inline]
    pub fn relate_pattern(&self, g: &Geometry, pat: &str) -> GeosResult<bool> {
        self.relate_pattern_ref(g.as_ref(), pat)
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::relate_pattern`].
    #[inline]
    pub fn relate_pattern_ref(&self, g: GeometryRef<'_>, pat: &str) -> GeosResult<bool> {
        dispatch_prep!(self, relate_pattern_ref, g, pat)
    }

    /// Computes the nearest pair of points between this geometry and `g`.
    #[inline]
    pub fn nearest_points(&self, g: &Geometry) -> GeosResult<Option<CoordinateSequence>> {
        self.nearest_points_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::nearest_points`].
    #[inline]
    pub fn nearest_points_ref(&self, g: GeometryRef<'_>) -> GeosResult<Option<CoordinateSequence>> {
        dispatch_prep!(self, nearest_points_ref, g)
    }

    /// Computes the minimum Euclidean distance between this geometry and `g`.
    #[inline]
    pub fn distance(&self, g: &Geometry) -> GeosResult<f64> {
        self.distance_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::distance`].
    #[inline]
    pub fn distance_ref(&self, g: GeometryRef<'_>) -> GeosResult<f64> {
        dispatch_prep!(self, distance_ref, g)
    }

    /// Tests whether this geometry lies within `dist` of `g`.
    #[inline]
    pub fn is_within_distance(&self, g: &Geometry, dist: f64) -> GeosResult<bool> {
        self.is_within_distance_ref(g.as_ref(), dist)
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::is_within_distance`].
    #[inline]
    pub fn is_within_distance_ref(&self, g: GeometryRef<'_>, dist: f64) -> GeosResult<bool> {
        dispatch_prep!(self, is_within_distance_ref, g, dist)
    }
}

impl PreparedGeometryOps for PreparedGeometry<'_> {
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
// PreparedGeometryFactory
// ============================================================================

/// Factory constructing the appropriate [`PreparedGeometry`] specialization for an
/// input geometry (`geos::geom::prep::PreparedGeometryFactory`).
#[derive(Debug, Clone, Copy, Default)]
pub struct PreparedGeometryFactory;

impl PreparedGeometryFactory {
    /// Creates a new `PreparedGeometryFactory`.
    #[inline]
    pub const fn new() -> Self {
        Self
    }

    /// Creates a new [`PreparedGeometry`] appropriate for `geom`
    /// (`PreparedGeometryFactory::prepare`).
    ///
    /// Returns [`crate::core::GeosError::UnsupportedOperation`] if `geom` contains curved
    /// geometry types.
    #[inline]
    pub fn prepare(geom: &Geometry) -> GeosResult<PreparedGeometry<'_>> {
        Self::new().create(geom)
    }

    /// Creates a new [`PreparedGeometry`] from a borrowed [`GeometryRef`].
    #[inline]
    pub fn prepare_ref(geom: GeometryRef<'_>) -> GeosResult<PreparedGeometry<'_>> {
        Self::new().create_ref(geom)
    }

    /// Creates a new [`PreparedGeometry`] appropriate for `geom`
    /// (`PreparedGeometryFactory::create`).
    #[inline]
    pub fn create<'a>(&self, geom: &'a Geometry) -> GeosResult<PreparedGeometry<'a>> {
        self.create_ref(geom.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::create`].
    pub fn create_ref<'a>(&self, geom: GeometryRef<'a>) -> GeosResult<PreparedGeometry<'a>> {
        ensure_no_curved_types(geom.has_curved_types())?;

        match geom.geometry_type_id() {
            GeometryTypeId::Point | GeometryTypeId::MultiPoint => {
                Ok(PreparedGeometry::Point(PreparedPoint::from_ref(geom)?))
            }
            GeometryTypeId::LinearRing
            | GeometryTypeId::LineString
            | GeometryTypeId::MultiLineString => Ok(PreparedGeometry::LineString(
                PreparedLineString::from_ref(geom)?,
            )),
            GeometryTypeId::Polygon | GeometryTypeId::MultiPolygon => {
                Ok(PreparedGeometry::Polygon(PreparedPolygon::from_ref(geom)?))
            }
            _ => Ok(PreparedGeometry::Basic(BasicPreparedGeometry::from_ref(
                geom,
            ))),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::algorithm::DistanceOp;
    use crate::core::constants::MATH_PI;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::{GeometryFactory, LinearRing, Polygon};
    use crate::relate::relateng::engine::RelateNG;

    fn make_rect(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Polygon {
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
            CoordinateXY::new(x0, y0),
            CoordinateXY::new(x1, y0),
            CoordinateXY::new(x1, y1),
            CoordinateXY::new(x0, y1),
            CoordinateXY::new(x0, y0),
        ]))
        .unwrap()
    }

    fn make_circle_ring(gf: &GeometryFactory, cx: f64, cy: f64, r: f64, n: usize) -> LinearRing {
        let mut coords = Vec::with_capacity(n + 1);
        for i in 0..n {
            let theta = 2.0 * MATH_PI * (i as f64) / (n as f64);
            coords.push(CoordinateXY::new(
                cx + r * theta.cos(),
                cy + r * theta.sin(),
            ));
        }
        coords.push(coords[0]);
        gf.create_linear_ring(CoordinateSequence::from_xy(&coords))
            .unwrap()
    }

    fn make_2000_vertex_5_hole_polygon(gf: &GeometryFactory) -> Polygon {
        let shell = make_circle_ring(gf, 0.0, 0.0, 100.0, 1500);
        let holes = [
            (-45.0, -45.0, 15.0),
            (45.0, -45.0, 15.0),
            (45.0, 45.0, 15.0),
            (-45.0, 45.0, 15.0),
            (0.0, 0.0, 20.0),
        ]
        .iter()
        .map(|&(cx, cy, r)| make_circle_ring(gf, cx, cy, r, 100))
        .collect();
        gf.create_polygon(shell, holes).unwrap()
    }

    fn assert_full_predicate_parity(a: &Geometry, b: &Geometry) {
        let pg = PreparedGeometryFactory::prepare(a).unwrap();

        assert_eq!(
            pg.contains(b).unwrap(),
            RelateNG::contains(a, b).unwrap(),
            "contains mismatch"
        );
        assert_eq!(
            pg.contains_properly(b).unwrap(),
            RelateNG::relate_pattern(a, b, "T**FF*FF*").unwrap(),
            "contains_properly mismatch"
        );
        assert_eq!(
            pg.covered_by(b).unwrap(),
            RelateNG::covered_by(a, b).unwrap(),
            "covered_by mismatch"
        );
        assert_eq!(
            pg.covers(b).unwrap(),
            RelateNG::covers(a, b).unwrap(),
            "covers mismatch"
        );
        assert_eq!(
            pg.crosses(b).unwrap(),
            RelateNG::crosses(a, b).unwrap(),
            "crosses mismatch"
        );
        assert_eq!(
            pg.disjoint(b).unwrap(),
            RelateNG::disjoint(a, b).unwrap(),
            "disjoint mismatch"
        );
        assert_eq!(
            pg.intersects(b).unwrap(),
            RelateNG::intersects(a, b).unwrap(),
            "intersects mismatch"
        );
        assert_eq!(
            pg.overlaps(b).unwrap(),
            RelateNG::overlaps(a, b).unwrap(),
            "overlaps mismatch"
        );
        assert_eq!(
            pg.touches(b).unwrap(),
            RelateNG::touches(a, b).unwrap(),
            "touches mismatch"
        );
        assert_eq!(
            pg.within(b).unwrap(),
            RelateNG::within(a, b).unwrap(),
            "within mismatch"
        );
        assert_eq!(
            pg.relate(b).unwrap().to_string(),
            RelateNG::relate(a, b).unwrap().to_string(),
            "relate matrix mismatch"
        );
        assert_eq!(
            pg.relate_pattern(b, "T********").unwrap(),
            RelateNG::relate_pattern(a, b, "T********").unwrap(),
            "relate_pattern mismatch"
        );

        let expected_dist = DistanceOp::distance_between(a, b);
        let got_dist = pg.distance(b).unwrap();
        if expected_dist.is_infinite() {
            assert!(got_dist.is_infinite());
        } else {
            assert!(
                (got_dist - expected_dist).abs() < 1e-11,
                "distance mismatch: got {got_dist}, expected {expected_dist}"
            );
            assert_eq!(
                pg.is_within_distance(b, expected_dist + 1e-6).unwrap(),
                DistanceOp::is_within_distance(a, b, expected_dist + 1e-6)
            );
            if expected_dist > 1e-3 {
                assert_eq!(
                    pg.is_within_distance(b, expected_dist - 1e-3).unwrap(),
                    DistanceOp::is_within_distance(a, b, expected_dist - 1e-3)
                );
            }
        }
    }

    #[test]
    fn factory_dispatches_all_types_and_rejects_curved() {
        let gf = GeometryFactory::new();

        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        let mp: Geometry = gf
            .create_multi_point(vec![gf.create_point_xy(CoordinateXY::new(1.0, 2.0))])
            .into();
        let ls: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
            ]))
            .unwrap()
            .into();
        let lr: Geometry = make_rect(&gf, 0.0, 0.0, 5.0, 5.0)
            .exterior_ring()
            .clone()
            .into();
        let mls: Geometry = gf
            .create_multi_line_string(vec![gf
                .create_line_string(CoordinateSequence::from_xy(&[
                    CoordinateXY::new(0.0, 0.0),
                    CoordinateXY::new(5.0, 0.0),
                ]))
                .unwrap()])
            .into();
        let poly: Geometry = make_rect(&gf, 0.0, 0.0, 10.0, 10.0).into();
        let mpoly: Geometry = gf
            .create_multi_polygon(vec![make_rect(&gf, 0.0, 0.0, 10.0, 10.0)])
            .into();
        let gc: Geometry = gf
            .create_geometry_collection(vec![pt.clone(), ls.clone()])
            .into();

        assert!(matches!(
            PreparedGeometryFactory::prepare(&pt).unwrap(),
            PreparedGeometry::Point(_)
        ));
        assert!(matches!(
            PreparedGeometryFactory::prepare(&mp).unwrap(),
            PreparedGeometry::Point(_)
        ));
        assert!(matches!(
            PreparedGeometryFactory::prepare(&ls).unwrap(),
            PreparedGeometry::LineString(_)
        ));
        assert!(matches!(
            PreparedGeometryFactory::prepare(&lr).unwrap(),
            PreparedGeometry::LineString(_)
        ));
        assert!(matches!(
            PreparedGeometryFactory::prepare(&mls).unwrap(),
            PreparedGeometry::LineString(_)
        ));
        assert!(matches!(
            PreparedGeometryFactory::prepare(&poly).unwrap(),
            PreparedGeometry::Polygon(_)
        ));
        assert!(matches!(
            PreparedGeometryFactory::prepare(&mpoly).unwrap(),
            PreparedGeometry::Polygon(_)
        ));
        assert!(matches!(
            PreparedGeometryFactory::prepare(&gc).unwrap(),
            PreparedGeometry::Basic(_)
        ));

        // Curved geometry rejected by factory and by prepared query predicates
        let cs: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert!(PreparedGeometryFactory::prepare(&cs).is_err());

        let prep_poly = PreparedGeometryFactory::prepare(&poly).unwrap();
        assert!(prep_poly.intersects(&cs).is_err());
        assert!(prep_poly.contains(&cs).is_err());
        assert!(prep_poly.covers(&cs).is_err());
        assert!(prep_poly.contains_properly(&cs).is_err());
        assert!(prep_poly.distance(&cs).is_err());
        assert!(prep_poly.is_within_distance(&cs, 10.0).is_err());

        let prep_line = PreparedGeometryFactory::prepare(&ls).unwrap();
        assert!(prep_line.intersects(&cs).is_err());
        assert!(prep_line.distance(&cs).is_err());
        assert!(prep_line.nearest_points(&cs).is_err());

        let prep_pt = PreparedGeometryFactory::prepare(&pt).unwrap();
        assert!(prep_pt.intersects(&cs).is_err());
    }

    #[test]
    fn prepared_point_line_polygon_and_collection_full_parity() {
        let gf = GeometryFactory::new();

        let rect: Geometry = make_rect(&gf, 0.0, 0.0, 10.0, 10.0).into();
        let donut: Geometry = {
            let shell = make_rect(&gf, 0.0, 0.0, 20.0, 20.0).exterior_ring().clone();
            let hole = make_rect(&gf, 5.0, 5.0, 15.0, 15.0).exterior_ring().clone();
            gf.create_polygon(shell, vec![hole]).unwrap().into()
        };
        let two_touching_squares: Geometry = gf
            .create_multi_polygon(vec![
                make_rect(&gf, 0.0, 0.0, 10.0, 10.0),
                make_rect(&gf, 10.0, 10.0, 20.0, 20.0),
            ])
            .into();
        let line_diag: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(18.0, 18.0),
            ]))
            .unwrap()
            .into();
        let line_inside: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(4.0, 4.0),
            ]))
            .unwrap()
            .into();
        let line_bdy: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap()
            .into();
        let pt_in: Geometry = gf.create_point_xy(CoordinateXY::new(2.0, 2.0)).into();
        let pt_bdy: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 5.0)).into();
        let pt_hole: Geometry = gf.create_point_xy(CoordinateXY::new(10.0, 10.0)).into();
        let pt_out: Geometry = gf.create_point_xy(CoordinateXY::new(30.0, 30.0)).into();
        let mp_mixed: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(0.0, 5.0)),
                gf.create_point_xy(CoordinateXY::new(2.0, 2.0)),
            ])
            .into();
        let mp_all_bdy: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(0.0, 5.0)),
                gf.create_point_xy(CoordinateXY::new(10.0, 5.0)),
            ])
            .into();
        let small_poly_in: Geometry = make_rect(&gf, 1.0, 1.0, 4.0, 4.0).into();
        let poly_covering_hole: Geometry = make_rect(&gf, 2.0, 2.0, 18.0, 18.0).into();
        let poly_around: Geometry = make_rect(&gf, -10.0, -10.0, 30.0, 30.0).into();
        let gc_mixed: Geometry = gf
            .create_geometry_collection(vec![pt_in.clone(), line_inside.clone()])
            .into();
        let empty_pt: Geometry = gf.create_empty_point(false, false).into();
        let empty_line: Geometry = gf.create_empty_line_string(false, false).into();
        let empty_poly: Geometry = gf.create_empty_polygon(false, false).into();

        let targets = [
            &rect,
            &donut,
            &two_touching_squares,
            &line_diag,
            &pt_in,
            &mp_mixed,
            &gc_mixed,
            &empty_poly,
        ];
        let queries = [
            &rect,
            &donut,
            &line_diag,
            &line_inside,
            &line_bdy,
            &pt_in,
            &pt_bdy,
            &pt_hole,
            &pt_out,
            &mp_mixed,
            &mp_all_bdy,
            &small_poly_in,
            &poly_covering_hole,
            &poly_around,
            &gc_mixed,
            &empty_pt,
            &empty_line,
            &empty_poly,
        ];

        for a in targets {
            for b in queries {
                assert_full_predicate_parity(a, b);
            }
        }
    }

    #[test]
    fn xy_fast_paths_match_point_geometry_queries_and_handle_nan() {
        let gf = GeometryFactory::new();

        let rect: Geometry = make_rect(&gf, 0.0, 0.0, 10.0, 10.0).into();
        let donut: Geometry = {
            let shell = make_rect(&gf, 0.0, 0.0, 20.0, 20.0).exterior_ring().clone();
            let hole = make_rect(&gf, 5.0, 5.0, 15.0, 15.0).exterior_ring().clone();
            gf.create_polygon(shell, vec![hole]).unwrap().into()
        };
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap()
            .into();
        let mpt: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(0.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(5.0, 5.0)),
            ])
            .into();
        let gc: Geometry = gf
            .create_geometry_collection(vec![rect.clone(), mpt.clone()])
            .into();

        let test_coords = [
            (0.0, 0.0),
            (5.0, 0.0),
            (10.0, 0.0),
            (5.0, 5.0),
            (2.0, 2.0),
            (10.0, 10.0),
            (15.0, 15.0),
            (25.0, 25.0),
        ];

        for g in [&rect, &donut, &line, &mpt, &gc] {
            let pg = PreparedGeometryFactory::prepare(g).unwrap();
            for &(x, y) in &test_coords {
                let pt: Geometry = gf.create_point_xy(CoordinateXY::new(x, y)).into();
                assert_eq!(
                    pg.contains_xy(x, y).unwrap(),
                    pg.contains(&pt).unwrap(),
                    "contains_xy mismatch at ({x}, {y})"
                );
                assert_eq!(
                    pg.intersects_xy(x, y).unwrap(),
                    pg.intersects(&pt).unwrap(),
                    "intersects_xy mismatch at ({x}, {y})"
                );
            }
            // NaN coordinates must never panic and must return false
            assert!(!pg.contains_xy(f64::NAN, 5.0).unwrap());
            assert!(!pg.intersects_xy(5.0, f64::NAN).unwrap());
        }
    }

    #[test]
    fn prepared_line_string_distance_nearest_points_and_empty() {
        let gf = GeometryFactory::new();
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
            ]))
            .unwrap()
            .into();
        let prep = PreparedLineString::new(&line).unwrap();

        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(5.0, 4.0)).into();
        assert!((prep.distance(&pt).unwrap() - 4.0).abs() < 1e-12);
        assert!(prep.is_within_distance(&pt, 4.0).unwrap());
        assert!(!prep.is_within_distance(&pt, 3.9).unwrap());
        let np = prep.nearest_points(&pt).unwrap().unwrap();
        assert_eq!(np.len(), 2);
        assert_eq!(np.get_xy(0), CoordinateXY::new(5.0, 0.0));
        assert_eq!(np.get_xy(1), CoordinateXY::new(5.0, 4.0));

        // Line completely inside polygon -> distance 0 and within distance true
        let enclosing: Geometry = make_rect(&gf, -5.0, -5.0, 20.0, 20.0).into();
        assert_eq!(prep.distance(&enclosing).unwrap(), 0.0);
        assert!(prep.is_within_distance(&enclosing, 0.0).unwrap());

        // Empty query returns Infinity / false / None without error
        let empty: Geometry = gf.create_empty_point(false, false).into();
        assert!(prep.distance(&empty).unwrap().is_infinite());
        assert!(!prep.is_within_distance(&empty, 100.0).unwrap());
        assert!(prep.nearest_points(&empty).unwrap().is_none());
    }

    #[test]
    fn prepared_polygon_2000_vertex_5_hole_1000_queries_parity_and_multithreaded() {
        let gf = GeometryFactory::new();
        let poly: Geometry = make_2000_vertex_5_hole_polygon(&gf).into();
        let prep = PreparedGeometryFactory::prepare(&poly).unwrap();

        // Generate 1,000 deterministic query points covering interior, holes, boundary, exterior
        let mut coords = Vec::with_capacity(1_000);
        coords.push((100.0, 0.0)); // exact shell vertex
        coords.push((20.0, 0.0)); // exact central hole vertex
        coords.push((0.0, 0.0)); // inside central hole
        coords.push((45.0, 45.0)); // inside NE hole
        coords.push((75.0, 0.0)); // inside polygon shell outside holes

        let mut seed: u64 = 0x9e37_79b9_7f4a_7c15;
        while coords.len() < 1_000 {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            let x = (((seed >> 33) % 2400) as f64) * 0.1 - 120.0;
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            let y = (((seed >> 33) % 2400) as f64) * 0.1 - 120.0;
            coords.push((x, y));
        }

        let points: Vec<Geometry> = coords
            .iter()
            .map(|&(x, y)| gf.create_point_xy(CoordinateXY::new(x, y)).into())
            .collect();

        // Run all 1,000 batch queries through PreparedGeometry (exercises Simple -> Indexed promotion)
        let baseline: Vec<(bool, bool, bool, bool, bool, bool)> = coords
            .iter()
            .zip(points.iter())
            .map(|(&(x, y), pt)| {
                let intersects = prep.intersects(pt).unwrap();
                let contains = prep.contains(pt).unwrap();
                let covers = prep.covers(pt).unwrap();
                let disjoint = prep.disjoint(pt).unwrap();
                let contains_xy = prep.contains_xy(x, y).unwrap();
                let intersects_xy = prep.intersects_xy(x, y).unwrap();
                assert_eq!(contains, contains_xy);
                assert_eq!(intersects, intersects_xy);
                assert_eq!(intersects, !disjoint);
                assert_eq!(intersects, covers);
                (
                    intersects,
                    contains,
                    covers,
                    disjoint,
                    contains_xy,
                    intersects_xy,
                )
            })
            .collect();

        // Spot-check exact parity against RelateNG on first 50 queries (including boundary/holes)
        for (i, pt) in points.iter().take(50).enumerate() {
            assert_eq!(baseline[i].0, RelateNG::intersects(&poly, pt).unwrap());
            assert_eq!(baseline[i].1, RelateNG::contains(&poly, pt).unwrap());
            assert_eq!(baseline[i].2, RelateNG::covers(&poly, pt).unwrap());
            assert_eq!(baseline[i].3, RelateNG::disjoint(&poly, pt).unwrap());
        }

        // Verify deterministic concurrent queries across 4 threads sharing the same PreparedGeometry
        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4)
                .map(|_| {
                    let prep_ref = &prep;
                    let coords_ref = &coords;
                    let pts_ref = &points;
                    s.spawn(move || {
                        coords_ref
                            .iter()
                            .zip(pts_ref.iter())
                            .map(|(&(x, y), pt)| {
                                (
                                    prep_ref.intersects(pt).unwrap(),
                                    prep_ref.contains(pt).unwrap(),
                                    prep_ref.covers(pt).unwrap(),
                                    prep_ref.disjoint(pt).unwrap(),
                                    prep_ref.contains_xy(x, y).unwrap(),
                                    prep_ref.intersects_xy(x, y).unwrap(),
                                )
                            })
                            .collect::<Vec<_>>()
                    })
                })
                .collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }

    #[test]
    fn polygon_subtle_topology_hole_containment_touching_shells_and_locator_promotion() {
        let gf = GeometryFactory::new();

        // 1. Two shells touching at vertex (10, 10)
        let two_squares: Geometry = gf
            .create_multi_polygon(vec![
                make_rect(&gf, 0.0, 0.0, 10.0, 10.0),
                make_rect(&gf, 10.0, 10.0, 20.0, 20.0),
            ])
            .into();
        let line_through_touch: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(18.0, 18.0),
            ]))
            .unwrap()
            .into();
        let line_along_boundary: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 5.0),
                CoordinateXY::new(10.0, 5.0),
                CoordinateXY::new(10.0, 15.0),
                CoordinateXY::new(18.0, 15.0),
            ]))
            .unwrap()
            .into();
        let line_exiting: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 5.0),
                CoordinateXY::new(15.0, 5.0),
                CoordinateXY::new(15.0, 15.0),
            ]))
            .unwrap()
            .into();
        assert_full_predicate_parity(&two_squares, &line_through_touch);
        assert_full_predicate_parity(&two_squares, &line_along_boundary);
        assert_full_predicate_parity(&two_squares, &line_exiting);
        let prep_two = PreparedPolygon::new(&two_squares).unwrap();
        assert!(prep_two.contains(&line_through_touch).unwrap());
        assert!(prep_two.covers(&line_through_touch).unwrap());
        assert!(!prep_two.contains_properly(&line_through_touch).unwrap());
        assert!(prep_two.contains(&line_along_boundary).unwrap());
        assert!(!prep_two.contains(&line_exiting).unwrap());

        // 2. Non-rectangle L-shaped polygon: verifies Simple -> Indexed locator promotion
        let l_shape: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 4.0),
                CoordinateXY::new(4.0, 4.0),
                CoordinateXY::new(4.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let prep_l = PreparedPolygon::new(&l_shape).unwrap();
        assert!(!prep_l.is_rectangle());
        assert!(matches!(
            prep_l.point_locator().unwrap(),
            PolygonPointLocator::Simple(_)
        ));
        assert!(matches!(
            prep_l.point_locator().unwrap(),
            PolygonPointLocator::Indexed(_)
        ));
        assert!(matches!(
            prep_l.point_locator().unwrap(),
            PolygonPointLocator::Indexed(_)
        ));
        assert!(prep_l.contains_xy(2.0, 2.0).unwrap());
        assert!(prep_l.contains_properly_xy(2.0, 2.0).unwrap());
        assert!(prep_l.covers_xy(0.0, 5.0).unwrap());
        assert!(!prep_l.contains_xy(0.0, 5.0).unwrap());
        assert!(!prep_l.intersects_xy(8.0, 8.0).unwrap());
        assert!(!prep_l.covers_xy(8.0, 8.0).unwrap());

        // 3. Target polygon completely inside a larger test polygon (disjoint boundaries)
        let inner_tri: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(6.0, 2.0),
                CoordinateXY::new(4.0, 6.0),
                CoordinateXY::new(2.0, 2.0),
            ]))
            .unwrap()
            .into();
        let big_box: Geometry = make_rect(&gf, -10.0, -10.0, 20.0, 20.0).into();
        assert_full_predicate_parity(&inner_tri, &big_box);
        let prep_tri = PreparedPolygon::new(&inner_tri).unwrap();
        assert!(prep_tri.intersects(&big_box).unwrap());
        assert_eq!(prep_tri.distance(&big_box).unwrap(), 0.0);
        assert!(prep_tri.is_within_distance(&big_box, 0.0).unwrap());

        // 4. Target donut vs test polygon covering its hole (no intersecting segments)
        let donut: Geometry = {
            let shell = make_rect(&gf, 0.0, 0.0, 20.0, 20.0).exterior_ring().clone();
            let hole = make_rect(&gf, 6.0, 6.0, 14.0, 14.0).exterior_ring().clone();
            gf.create_polygon(shell, vec![hole]).unwrap().into()
        };
        let covers_hole: Geometry = make_rect(&gf, 2.0, 2.0, 18.0, 18.0).into();
        let prep_donut = PreparedPolygon::new(&donut).unwrap();
        assert!(!prep_donut.contains(&covers_hole).unwrap());
        assert!(!prep_donut.contains_properly(&covers_hole).unwrap());
        assert!(!prep_donut.covers(&covers_hole).unwrap());
        assert!(prep_donut.intersects(&covers_hole).unwrap());
        assert_eq!(prep_donut.distance(&covers_hole).unwrap(), 0.0);
    }

    #[test]
    fn zero_length_lines_mod2_junction_invalid_pattern_and_trait_dispatch() {
        let gf = GeometryFactory::new();

        // MultiLineString with Mod-2 interior junction at (5, 0) and boundary endpoints (0, 0), (10, 0)
        let mls: Geometry = gf
            .create_multi_line_string(vec![
                gf.create_line_string(CoordinateSequence::from_xy(&[
                    CoordinateXY::new(0.0, 0.0),
                    CoordinateXY::new(5.0, 0.0),
                ]))
                .unwrap(),
                gf.create_line_string(CoordinateSequence::from_xy(&[
                    CoordinateXY::new(5.0, 0.0),
                    CoordinateXY::new(10.0, 0.0),
                ]))
                .unwrap(),
            ])
            .into();
        let prep_mls = PreparedLineString::new(&mls).unwrap();
        assert!(prep_mls.contains_xy(5.0, 0.0).unwrap());
        assert!(prep_mls.intersects_xy(5.0, 0.0).unwrap());
        assert!(!prep_mls.contains_xy(0.0, 0.0).unwrap());
        assert!(prep_mls.intersects_xy(0.0, 0.0).unwrap());

        // Zero-length LineString
        let zero_line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 5.0),
                CoordinateXY::new(5.0, 5.0),
            ]))
            .unwrap()
            .into();
        let pt55: Geometry = gf.create_point_xy(CoordinateXY::new(5.0, 5.0)).into();
        assert_full_predicate_parity(&zero_line, &pt55);
        let prep_zero = PreparedLineString::new(&zero_line).unwrap();
        assert!(prep_zero.contains_xy(5.0, 5.0).unwrap());
        assert!(prep_zero.intersects_xy(5.0, 5.0).unwrap());

        // Invalid DE-9IM pattern returns an error cleanly
        assert!(prep_mls.relate_pattern(&pt55, "BAD").is_err());

        // Generic PreparedGeometryOps trait dispatch works across all implementations
        fn check_ops<P: PreparedGeometryOps>(p: &P, q: &Geometry) -> (bool, f64) {
            (p.intersects(q).unwrap(), p.distance(q).unwrap())
        }

        let rect: Geometry = make_rect(&gf, 0.0, 0.0, 10.0, 10.0).into();
        let basic = BasicPreparedGeometry::new(&rect);
        let prep_pt = PreparedPoint::new(&pt55).unwrap();
        let prep_poly = PreparedPolygon::new(&rect).unwrap();
        let prep_enum = PreparedGeometryFactory::prepare(&rect).unwrap();

        assert_eq!(check_ops(&basic, &pt55), (true, 0.0));
        assert_eq!(check_ops(&prep_pt, &rect), (true, 0.0));
        assert_eq!(check_ops(&prep_mls, &rect), (true, 0.0));
        assert_eq!(check_ops(&prep_poly, &pt55), (true, 0.0));
        assert_eq!(check_ops(&prep_enum, &pt55), (true, 0.0));
    }
}
