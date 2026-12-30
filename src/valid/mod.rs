//! OGC geometry validity and simplicity checking for `geos-rs` matching GEOS 3.15.1.

#![forbid(unsafe_code)]

pub mod error;
pub mod is_simple;
pub mod is_valid;
pub mod nested_testers;
pub mod polygon_ring;
pub mod polygon_topology;

pub(crate) use crate::geom::{RepeatedPointRemover, RepeatedPointTester};
pub use error::{TopologyValidationError, TopologyValidationErrorType, NO_INVALID_INTERSECTION};
pub use is_simple::IsSimpleOp;
pub use is_valid::IsValidOp;
pub use nested_testers::{IndexedNestedHoleTester, IndexedNestedPolygonTester};
pub use polygon_ring::{
    PolygonRing, PolygonRingArena, PolygonRingId, PolygonRingSelfNode, PolygonRingTouch,
};
pub use polygon_topology::{PolygonIntersectionAnalyzer, PolygonTopologyAnalyzer};

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::{GeometryFactory, GeometryRef};

    #[test]
    fn multithreaded_topology_and_nested_testers_determinism() {
        let gf = GeometryFactory::new();

        let make_ring = |pts: &[(f64, f64)]| {
            let coords: Vec<CoordinateXY> =
                pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
            gf.create_linear_ring(CoordinateSequence::from_xy(&coords))
                .unwrap()
        };

        let poly = gf
            .create_polygon(
                make_ring(&[
                    (0.0, 0.0),
                    (10.0, 0.0),
                    (10.0, 10.0),
                    (0.0, 10.0),
                    (0.0, 0.0),
                ]),
                vec![
                    make_ring(&[(5.0, 0.0), (7.0, 2.5), (5.0, 5.0), (3.0, 2.5), (5.0, 0.0)]),
                    make_ring(&[(5.0, 5.0), (7.0, 7.5), (5.0, 10.0), (3.0, 7.5), (5.0, 5.0)]),
                ],
            )
            .unwrap();

        let mp = gf.create_multi_polygon(vec![
            gf.create_polygon_shell(make_ring(&[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ]))
            .unwrap(),
            gf.create_polygon_shell(make_ring(&[
                (2.0, 2.0),
                (4.0, 2.0),
                (4.0, 4.0),
                (2.0, 4.0),
                (2.0, 2.0),
            ]))
            .unwrap(),
        ]);

        let run_once = || {
            let mut ata = PolygonTopologyAnalyzer::new(GeometryRef::Polygon(&poly), false).unwrap();
            let invalid = ata.has_invalid_intersection();
            let disconnected = ata.is_interior_disconnected();
            let disc_pt = *ata.disconnection_location();

            let mut hole_tester = IndexedNestedHoleTester::new(&poly);
            let nested_hole = hole_tester.is_nested();

            let mut poly_tester = IndexedNestedPolygonTester::new(&mp);
            let nested_poly = poly_tester.is_nested();
            let nested_pt = *poly_tester.nested_point();

            (
                invalid,
                disconnected,
                disc_pt,
                nested_hole,
                nested_poly,
                nested_pt,
            )
        };

        let baseline = run_once();
        assert!(!baseline.0);
        assert!(baseline.1);
        assert!(!baseline.3);
        assert!(baseline.4);
        assert_eq!(baseline.5, CoordinateXY::new(2.0, 2.0));

        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run_once)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }

    #[test]
    fn multithreaded_is_valid_and_is_simple_determinism() {
        use crate::core::BoundaryNodeRule;

        let gf = GeometryFactory::new();
        let make_ring = |pts: &[(f64, f64)]| {
            let coords: Vec<CoordinateXY> =
                pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
            gf.create_linear_ring(CoordinateSequence::from_xy(&coords))
                .unwrap()
        };
        let make_line = |pts: &[(f64, f64)]| {
            let coords: Vec<CoordinateXY> =
                pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
            gf.create_line_string(CoordinateSequence::from_xy(&coords))
                .unwrap()
        };

        let inverted = gf
            .create_polygon_shell(make_ring(&[
                (0.0, 0.0),
                (5.0, 0.0),
                (3.0, 4.0),
                (7.0, 4.0),
                (5.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ]))
            .unwrap();
        let mls = gf.create_multi_line_string(vec![
            make_line(&[(0.0, 5.0), (20.0, 5.0)]),
            make_line(&[(5.0, 0.0), (5.0, 10.0)]),
            make_line(&[(15.0, 0.0), (15.0, 10.0)]),
        ]);

        let run_once = || {
            let strict_err = IsValidOp::validate_ref(GeometryRef::Polygon(&inverted)).unwrap();
            let esri_ok = IsValidOp::new(GeometryRef::Polygon(&inverted))
                .with_self_touching_ring_forming_hole_valid(true)
                .is_valid()
                .unwrap();
            let simple_locs = IsSimpleOp::find_non_simple_locations(
                GeometryRef::MultiLineString(&mls),
                BoundaryNodeRule::mod2(),
                true,
            )
            .unwrap();
            (strict_err, esri_ok, simple_locs)
        };

        let baseline = run_once();
        assert_eq!(
            baseline.0.unwrap().error_type(),
            TopologyValidationErrorType::RingSelfIntersection
        );
        assert!(baseline.1);
        assert_eq!(baseline.2.len(), 2);

        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run_once)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }
}
