//! Indexed point-in-polygons locator and indexed distance-to-point helpers matching GEOS 3.15.1:
//! - [`IndexedPointInPolygonsLocator`] (`algorithm/construct/IndexedPointInPolygonsLocator.h/.cpp`)
//! - [`IndexedDistanceToPoint`] (`algorithm/construct/IndexedDistanceToPoint.h/.cpp`)

use crate::core::{Coord, CoordinateSequence, CoordinateXY, Envelope, GeosResult, Location};
use crate::geom::{Geometry, GeometryRef, Point, PolygonalExtracter};
use crate::index::TemplateSTRtree;

use crate::algorithm::distance::IndexedFacetDistance;
use crate::algorithm::locate::{IndexedPointInAreaLocator, PointOnGeometryLocator};

// ============================================================================
// IndexedPointInPolygonsLocator
// ============================================================================

/// Determines the [`Location`] of a point in the polygonal elements (`Polygon` and
/// `MultiPolygon`) of an arbitrary [`Geometry`] using a spatial index
/// (`geos::algorithm::construct::IndexedPointInPolygonsLocator`).
///
/// Each extracted polygonal component owns a lazy-initialized [`IndexedPointInAreaLocator`]
/// stored in a contiguous arena indexed by a packed [`TemplateSTRtree<usize>`], so instances
/// are `'static`, `Clone`, `Send`, and `Sync` with zero raw pointers.
#[derive(Debug, Clone)]
pub struct IndexedPointInPolygonsLocator {
    locators: Vec<IndexedPointInAreaLocator>,
    index: TemplateSTRtree<usize>,
}

impl IndexedPointInPolygonsLocator {
    /// Creates an instance to locate points in the polygonal elements of `geom`.
    ///
    /// Returns [`crate::core::GeosError::UnsupportedOperation`] if a polygonal element
    /// contains curved types.
    #[inline]
    pub fn new(geom: &Geometry) -> GeosResult<Self> {
        Self::from_ref(geom.as_ref())
    }

    /// Borrowed-[`GeometryRef`] constructor.
    pub fn from_ref(geom: GeometryRef<'_>) -> GeosResult<Self> {
        let polys = PolygonalExtracter::extract(geom);
        let mut locators = Vec::with_capacity(polys.len());
        let mut index = TemplateSTRtree::<usize>::with_capacities(10, polys.len())
            .expect("node capacity 10 is always valid");

        for poly in polys {
            let env = poly.envelope_internal();
            if env.is_null() {
                continue;
            }
            let idx = locators.len();
            locators.push(IndexedPointInAreaLocator::from_ref(poly)?);
            index.insert(env, idx);
        }
        index.build();

        Ok(Self { locators, index })
    }

    /// Determines the [`Location`] of any [`Coord`] `p` in the polygonal elements of the
    /// indexed geometry.
    pub fn locate_coord(&self, p: &impl Coord) -> Location {
        if self.locators.is_empty() {
            return Location::Exterior;
        }
        let query_env = Envelope::from_coord(p);
        let mut found = Location::Exterior;
        self.index.query_built_while(&query_env, |&idx| {
            let loc = self.locators[idx].locate_coord(p);
            if loc != Location::Exterior {
                found = loc;
                return false;
            }
            true
        });
        found
    }
}

impl PointOnGeometryLocator for IndexedPointInPolygonsLocator {
    #[inline]
    fn locate(&self, p: &CoordinateXY) -> Location {
        self.locate_coord(p)
    }
}

// ============================================================================
// IndexedDistanceToPoint
// ============================================================================

/// Computes the distance between a [`Point`] and an arbitrary target [`Geometry`]
/// (which may be a collection containing points, lines, and polygons) using spatial indexes
/// (`geos::algorithm::construct::IndexedDistanceToPoint`).
///
/// If the query point lies inside or on the boundary of any polygonal component of the
/// target geometry, [`Self::distance`] immediately returns `0.0`.
#[derive(Debug, Clone)]
pub struct IndexedDistanceToPoint {
    facet_distance: IndexedFacetDistance,
    pt_locator: IndexedPointInPolygonsLocator,
}

impl IndexedDistanceToPoint {
    /// Creates an instance to compute distances from query points to `geom`.
    ///
    /// Returns [`crate::core::GeosError::UnsupportedOperation`] if `geom` contains curved
    /// geometry types.
    #[inline]
    pub fn new(geom: &Geometry) -> GeosResult<Self> {
        Self::from_ref(geom.as_ref())
    }

    /// Borrowed-[`GeometryRef`] constructor.
    pub fn from_ref(geom: GeometryRef<'_>) -> GeosResult<Self> {
        let facet_distance = IndexedFacetDistance::from_ref(geom)?;
        let pt_locator = IndexedPointInPolygonsLocator::from_ref(geom)?;
        Ok(Self {
            facet_distance,
            pt_locator,
        })
    }

    /// Computes the distance from the indexed base geometry to `pt`.
    ///
    /// Returns `0.0` if `pt` lies inside or on the boundary of a polygonal element of the
    /// target geometry; otherwise delegates to [`IndexedFacetDistance::distance_ref`].
    pub fn distance(&self, pt: &Point) -> GeosResult<f64> {
        if self.is_in_area(pt) {
            return Ok(0.0);
        }
        self.facet_distance.distance_ref(GeometryRef::Point(pt))
    }

    /// Computes the nearest point on the target geometry to `pt`.
    ///
    /// The first coordinate in the returned 2-point [`CoordinateSequence`] lies on the
    /// target geometry, and the second coordinate is `pt`.
    #[inline]
    pub fn nearest_points(&self, pt: &Point) -> GeosResult<CoordinateSequence> {
        self.facet_distance
            .nearest_points_ref(GeometryRef::Point(pt))
    }

    #[inline]
    fn is_in_area(&self, pt: &Point) -> bool {
        match pt.coordinate() {
            Some(c) => self.pt_locator.locate_coord(&c) != Location::Exterior,
            None => false,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::GeometryFactory;

    fn make_square(gf: &GeometryFactory, x0: f64, y0: f64, size: f64) -> crate::geom::Polygon {
        let ring = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(x0, y0),
                CoordinateXY::new(x0 + size, y0),
                CoordinateXY::new(x0 + size, y0 + size),
                CoordinateXY::new(x0, y0 + size),
                CoordinateXY::new(x0, y0),
            ]))
            .unwrap();
        gf.create_polygon_shell(ring).unwrap()
    }

    #[test]
    fn indexed_point_in_polygons_locator_mixed_collection_and_holes() {
        let gf = GeometryFactory::new();

        // Polygon with a hole: [0,10]^2 minus [3,7]^2
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(3.0, 3.0),
                CoordinateXY::new(7.0, 3.0),
                CoordinateXY::new(7.0, 7.0),
                CoordinateXY::new(3.0, 7.0),
                CoordinateXY::new(3.0, 3.0),
            ]))
            .unwrap();
        let poly_with_hole: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();

        // Second polygonal component as MultiPolygon at [20,25]^2 and [30,35]^2
        let mpoly: Geometry = gf
            .create_multi_polygon(vec![
                make_square(&gf, 20.0, 20.0, 5.0),
                make_square(&gf, 30.0, 30.0, 5.0),
            ])
            .into();

        // Non-polygonal components (Point and LineString)
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(50.0, 50.0)).into();
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(60.0, 60.0),
                CoordinateXY::new(70.0, 60.0),
            ]))
            .unwrap()
            .into();

        let gc: Geometry = gf
            .create_geometry_collection(vec![poly_with_hole, mpoly, pt, line])
            .into();

        let locator = IndexedPointInPolygonsLocator::new(&gc).unwrap();
        assert_eq!(
            locator.locate(&CoordinateXY::new(1.0, 1.0)),
            Location::Interior
        );
        assert_eq!(
            locator.locate(&CoordinateXY::new(5.0, 5.0)),
            Location::Exterior
        );
        assert_eq!(
            locator.locate(&CoordinateXY::new(3.0, 5.0)),
            Location::Boundary
        );
        assert_eq!(
            locator.locate(&CoordinateXY::new(22.0, 22.0)),
            Location::Interior
        );
        assert_eq!(
            locator.locate(&CoordinateXY::new(35.0, 32.0)),
            Location::Boundary
        );
        // Points on non-polygonal components are Exterior to polygonal elements
        assert_eq!(
            locator.locate(&CoordinateXY::new(50.0, 50.0)),
            Location::Exterior
        );
        assert_eq!(
            locator.locate(&CoordinateXY::new(65.0, 60.0)),
            Location::Exterior
        );
    }

    #[test]
    fn indexed_distance_to_point_handles_interior_exterior_and_empty() {
        let gf = GeometryFactory::new();

        let poly: Geometry = make_square(&gf, 0.0, 0.0, 10.0).into();
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(20.0, 0.0),
                CoordinateXY::new(20.0, 10.0),
            ]))
            .unwrap()
            .into();
        let gc: Geometry = gf.create_geometry_collection(vec![poly, line]).into();

        let dist_op = IndexedDistanceToPoint::new(&gc).unwrap();

        // Point strictly inside polygon -> distance 0.0
        let inside = gf.create_point_xy(CoordinateXY::new(5.0, 5.0));
        assert_eq!(dist_op.distance(&inside).unwrap(), 0.0);

        // Point on polygon boundary -> distance 0.0
        let on_edge = gf.create_point_xy(CoordinateXY::new(10.0, 5.0));
        assert_eq!(dist_op.distance(&on_edge).unwrap(), 0.0);

        // Point between polygon and line, closer to line at x=17
        let mid = gf.create_point_xy(CoordinateXY::new(17.0, 5.0));
        assert!((dist_op.distance(&mid).unwrap() - 3.0).abs() < 1e-12);
        let np = dist_op.nearest_points(&mid).unwrap();
        assert_eq!(np.len(), 2);
        assert_eq!(np.get_xy(0), CoordinateXY::new(20.0, 5.0));
        assert_eq!(np.get_xy(1), CoordinateXY::new(17.0, 5.0));

        // Empty query point -> clean error
        let empty_pt = gf.create_empty_point(false, false);
        assert!(dist_op.distance(&empty_pt).is_err());
        assert!(dist_op.nearest_points(&empty_pt).is_err());

        // Empty target geometry -> clean error on query
        let empty_poly: Geometry = gf.create_empty_polygon(false, false).into();
        let empty_dist = IndexedDistanceToPoint::new(&empty_poly).unwrap();
        assert!(empty_dist.distance(&mid).is_err());
    }
}
