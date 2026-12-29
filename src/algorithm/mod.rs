//! Computational geometry algorithms (intersections, point location, hulls, distance, MIC/LEC)
//! matching GEOS 3.15.1 for `geos-rs`.

#![forbid(unsafe_code)]

pub mod area;
pub mod boundary_op;
pub mod centroid;
pub mod circular_arc_intersector;
pub mod construct;
pub mod convex_hull;
pub mod distance;
pub mod interior_point;
pub mod line_intersector;
pub mod line_to_curve;
pub mod locate;
pub mod minimum_geometry;
pub mod point_location;
pub mod point_locator;
pub mod polygon_node_topology;
pub mod predicate;
pub mod random_points;
pub mod ray_crossing;

pub use area::Area;
pub use boundary_op::BoundaryOp;
pub use centroid::Centroid;
pub use circular_arc_intersector::{CircularArcIntersectionType, CircularArcIntersector};
pub use construct::{
    ExactMaxInscribedCircle, IndexedDistanceToPoint, IndexedPointInPolygonsLocator,
    LargestEmptyCircle, MaximumInscribedCircle,
};
pub use convex_hull::ConvexHull;
pub use distance::{
    ConnectedElementLocationFilter, ConnectedElementPointFilter, CsrMatrix,
    DiscreteFrechetDistance, DiscreteHausdorffDistance, DistanceOp, DistanceToPoint, FacetSequence,
    FacetSequenceTreeBuilder, GeometryLocation, HashMapMatrix, IndexedFacetDistance, MatrixStorage,
    MaxDensifiedByFractionDistanceFilter, MaxPointDistanceFilter, MinimumClearance,
    PointPairDistance, RectMatrix,
};
pub use interior_point::{InteriorPoint, InteriorPointArea, InteriorPointLine, InteriorPointPoint};
pub use line_intersector::{IntersectionType, LineIntersector};
pub use line_to_curve::LineToCurveConverter;
pub use locate::{IndexedPointInAreaLocator, PointOnGeometryLocator, SimplePointInAreaLocator};
pub use minimum_geometry::{MinimumAreaRectangle, MinimumBoundingCircle, MinimumDiameter};
pub use point_location::PointLocation;
pub use point_locator::PointLocator;
pub use polygon_node_topology::PolygonNodeTopology;
pub use predicate::{RectangleContains, RectangleIntersects, SegmentIntersectionTester};
pub use random_points::RandomPointsBuilder;
pub use ray_crossing::RayCrossingCounter;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY, LineToCurveParams, Location};
    use crate::geom::GeometryFactory;

    #[test]
    fn crate_root_exports_smoke_test() {
        let gf = GeometryFactory::new();

        let square_ring = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let square_poly = gf.create_polygon_shell(square_ring.clone()).unwrap();
        let square: crate::geom::Geometry = square_poly.clone().into();

        // Area, Centroid, InteriorPoint, BoundaryOp, ConvexHull
        assert!((Area::of_ring(square_ring.coordinates_ro()) - 100.0).abs() < 1e-12);
        assert_eq!(
            Centroid::centroid_of(&square).unwrap(),
            Some(CoordinateXY::new(5.0, 5.0))
        );
        let ip = InteriorPoint::get_interior_point(&square).unwrap();
        assert_eq!(
            SimplePointInAreaLocator::locate_point(&ip.coordinate().unwrap(), &square),
            Location::Interior
        );
        let bnd = BoundaryOp::get_boundary_default(&square).unwrap();
        assert!(!bnd.is_empty());
        let hull = ConvexHull::compute(&square).unwrap();
        assert!((hull.area() - 100.0).abs() < 1e-12);

        // MinimumBoundingCircle, MinimumDiameter, MinimumAreaRectangle
        let mut mbc = MinimumBoundingCircle::new(&square);
        assert!((mbc.get_radius().unwrap() - 50.0_f64.sqrt()).abs() < 1e-12);
        let md = MinimumDiameter::get_minimum_diameter_of(&square).unwrap();
        assert!((md.length() - 10.0).abs() < 1e-12);
        let mrr = MinimumAreaRectangle::new(&square)
            .get_minimum_rectangle()
            .unwrap();
        assert!((mrr.area() - 100.0).abs() < 1e-12);

        // Rectangle predicates
        let ip_geom: crate::geom::Geometry = ip.into();
        assert!(RectangleContains::new(&square_poly)
            .contains(&ip_geom)
            .unwrap());
        assert!(RectangleIntersects::new(&square_poly)
            .intersects(&ip_geom)
            .unwrap());

        // Distance, IndexedFacetDistance, Hausdorff, Frechet, MinimumClearance
        let far_pt: crate::geom::Geometry = gf.create_point_xy(CoordinateXY::new(15.0, 5.0)).into();
        assert!((DistanceOp::distance_between(&square, &far_pt) - 5.0).abs() < 1e-12);
        assert!(
            (IndexedFacetDistance::distance_between(&square, &far_pt).unwrap() - 5.0).abs() < 1e-12
        );
        assert!(DiscreteHausdorffDistance::distance_between(&square, &square).unwrap() == 0.0);
        assert!(DiscreteFrechetDistance::distance_between(&square, &square).unwrap() == 0.0);
        assert!((MinimumClearance::new(&square).get_distance().unwrap() - 10.0).abs() < 1e-12);

        // Construct: ExactMIC, MIC, LEC, IndexedPointInPolygonsLocator, IndexedDistanceToPoint
        assert!(ExactMaxInscribedCircle::is_supported(&square));
        let (mic_c, mic_r) = ExactMaxInscribedCircle::compute_radius(&square_poly).unwrap();
        assert!((mic_c.distance(&mic_r) - 5.0).abs() < 1e-12);
        let mic_line = MaximumInscribedCircle::get_radius_line_of(&square, 0.01).unwrap();
        assert!((mic_line.length() - 5.0).abs() < 1e-12);
        let lec_line = LargestEmptyCircle::get_radius_line_of(&bnd, 0.01).unwrap();
        assert!((lec_line.length() - 5.0).abs() <= 0.02);
        let pip = IndexedPointInPolygonsLocator::new(&square).unwrap();
        assert_eq!(pip.locate(&CoordinateXY::new(5.0, 5.0)), Location::Interior);
        let idtp = IndexedDistanceToPoint::new(&square).unwrap();
        assert_eq!(
            idtp.distance(&gf.create_point_xy(CoordinateXY::new(5.0, 5.0)))
                .unwrap(),
            0.0
        );

        // LineToCurveConverter & RandomPointsBuilder
        let _curved =
            LineToCurveConverter::get_curved_geometry(&square, &LineToCurveParams::default())
                .unwrap();
        let mut rpb = RandomPointsBuilder::with_seed(gf, 42);
        rpb.set_extent_geometry(&square).unwrap();
        rpb.set_num_points(10);
        assert_eq!(rpb.build_geometry().unwrap().num_geometries(), 10);
    }
}
