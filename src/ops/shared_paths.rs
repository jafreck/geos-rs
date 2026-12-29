//! Shared-path extraction between lineal geometries
//! (`geos::operation::sharedpaths::SharedPathsOp`) matching GEOS 3.15.1
//! (`include/geos/operation/sharedpaths/SharedPathsOp.h` and
//! `src/operation/sharedpaths/SharedPathsOp.cpp`).

use crate::core::{GeosError, GeosResult};
use crate::geom::{Geometry, GeometryFactory, GeometryRef, LineString};
use crate::linearref::{LinearLocation, LocationIndexOfPoint};
use crate::overlay::{heuristic_overlay_binary, OverlayOpCode};

/// List of shared linear edges (`SharedPathsOp::PathList`).
pub type PathList = Vec<LineString>;

/// Finds paths shared between two linear [`Geometry`] objects
/// (`geos::operation::sharedpaths::SharedPathsOp`).
///
/// For each shared linear intersection edge, determines whether it runs in the
/// same direction or opposite direction across the two input geometries.
///
/// Both inputs must be linear (`LineString`, `LinearRing`, or
/// `MultiLineString`); any other geometry type returns
/// [`GeosError::IllegalArgument`].
#[derive(Debug, Clone, Copy)]
pub struct SharedPathsOp<'a> {
    g1: &'a Geometry,
    g2: &'a Geometry,
    gf: GeometryFactory,
}

impl SharedPathsOp<'_> {
    /// Finds paths shared between two linear geometries, returning
    /// `(same_direction, opposite_direction)` (`SharedPathsOp::sharedPathsOp`).
    pub fn shared_paths_op(g1: &Geometry, g2: &Geometry) -> GeosResult<(PathList, PathList)> {
        let op = SharedPathsOp::new(g1, g2)?;
        op.get_shared_paths()
    }

    /// Finds shared paths between two linear geometries and packages the result
    /// as a 2-element `GeometryCollection([MultiLineString(same_direction),
    /// MultiLineString(opposite_direction)])` with `g1`'s SRID, matching
    /// C-API `GEOSSharedPaths_r`.
    pub fn shared_paths_geometry(g1: &Geometry, g2: &Geometry) -> GeosResult<Geometry> {
        let (same_dir, opp_dir) = SharedPathsOp::shared_paths_op(g1, g2)?;
        let factory = g1.factory();
        let out1: Geometry = factory.create_multi_line_string(same_dir).into();
        let out2: Geometry = factory.create_multi_line_string(opp_dir).into();
        let mut gc: Geometry = factory.create_geometry_collection(vec![out1, out2]).into();
        gc.set_srid(g1.srid());
        Ok(gc)
    }
}

impl<'a> SharedPathsOp<'a> {
    /// Creates a new [`SharedPathsOp`] after validating that both `g1` and `g2`
    /// are linear (`LineString`, `LinearRing`, or `MultiLineString`).
    pub fn new(g1: &'a Geometry, g2: &'a Geometry) -> GeosResult<Self> {
        Self::check_lineal_input(g1)?;
        Self::check_lineal_input(g2)?;
        Ok(Self {
            g1,
            g2,
            gf: g1.factory(),
        })
    }

    /// Computes shared paths and returns `(same_direction, opposite_direction)`
    /// (`SharedPathsOp::getSharedPaths`).
    pub fn get_shared_paths(&self) -> GeosResult<(PathList, PathList)> {
        let mut forw_dir = Vec::new();
        let mut back_dir = Vec::new();
        self.get_shared_paths_into(&mut forw_dir, &mut back_dir)?;
        Ok((forw_dir, back_dir))
    }

    /// Computes shared paths and appends them to `forw_dir` (same direction)
    /// and `back_dir` (opposite direction) (`SharedPathsOp::getSharedPaths`).
    pub fn get_shared_paths_into(
        &self,
        forw_dir: &mut PathList,
        back_dir: &mut PathList,
    ) -> GeosResult<()> {
        let mut paths = Vec::new();
        self.find_linear_intersections(&mut paths)?;
        for path in paths {
            if self.is_same_direction(&path)? {
                forw_dir.push(path);
            } else {
                back_dir.push(path);
            }
        }
        Ok(())
    }

    fn check_lineal_input(g: &Geometry) -> GeosResult<()> {
        match g {
            Geometry::LineString(_) | Geometry::LinearRing(_) | Geometry::MultiLineString(_) => {
                Ok(())
            }
            _ => Err(GeosError::illegal_argument("Geometry is not lineal")),
        }
    }

    fn find_linear_intersections(&self, to: &mut PathList) -> GeosResult<()> {
        let full = heuristic_overlay_binary(self.g1, self.g2, OverlayOpCode::Intersection)?;

        for i in 0..full.num_geometries() {
            let Some(sub) = full.geometry_n(i) else {
                continue;
            };
            match sub {
                GeometryRef::LineString(path) if !path.is_empty() => {
                    to.push(self.gf.create_line_string(path.coordinates())?);
                }
                GeometryRef::LinearRing(path) if !path.is_empty() => {
                    to.push(self.gf.create_line_string(path.coordinates())?);
                }
                _ => {}
            }
        }

        Ok(())
    }

    fn is_same_direction(&self, edge: &LineString) -> GeosResult<bool> {
        Ok(Self::is_forward(edge, self.g1)? == Self::is_forward(edge, self.g2)?)
    }

    fn is_forward(edge: &LineString, geom: &Geometry) -> GeosResult<bool> {
        let pt1 = edge.coordinate_n(0).ok_or_else(|| {
            GeosError::illegal_state("SharedPathsOp edge has fewer than 2 coordinates")
        })?;
        let pt2 = edge.coordinate_n(1).ok_or_else(|| {
            GeosError::illegal_state("SharedPathsOp edge has fewer than 2 coordinates")
        })?;

        // Nudge points inward along the segment to avoid coinciding with vertices
        // (especially the start/end vertex of a closed lineal geometry).
        let pt1i = LinearLocation::point_along_segment_by_fraction(&pt1, &pt2, 0.1);
        let pt2i = LinearLocation::point_along_segment_by_fraction(&pt1, &pt2, 0.9);

        let l1 = LocationIndexOfPoint::index_of_point(geom, &pt1i)?;
        let l2 = LocationIndexOfPoint::index_of_point(geom, &pt2i)?;

        Ok(l1.compare_to(&l2) < 0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::GeometryTypeId;

    fn make_line(gf: &GeometryFactory, pts: &[(f64, f64)]) -> LineString {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_line_string(CoordinateSequence::from_xy(&coords))
            .unwrap()
    }

    #[test]
    fn shared_paths_same_and_opposite_directions() {
        let gf = GeometryFactory::with_srid(4326);

        // g1: horizontal line (0,0) -> (10,0) -> (10,10)
        let g1: Geometry = make_line(&gf, &[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0)]).into();
        // g2: two segments — one forward on (2,0)->(6,0), one backward on (10,8)->(10,2)
        let g2: Geometry = gf
            .create_multi_line_string(vec![
                make_line(&gf, &[(2.0, 0.0), (6.0, 0.0)]),
                make_line(&gf, &[(10.0, 8.0), (10.0, 2.0)]),
            ])
            .into();

        let (same, opp) = SharedPathsOp::shared_paths_op(&g1, &g2).unwrap();
        assert_eq!(same.len(), 1);
        assert_eq!(opp.len(), 1);
        assert!((same[0].length() - 4.0).abs() < 1e-12);
        assert!((opp[0].length() - 6.0).abs() < 1e-12);

        let gc = SharedPathsOp::shared_paths_geometry(&g1, &g2).unwrap();
        assert_eq!(gc.geometry_type_id(), GeometryTypeId::GeometryCollection);
        assert_eq!(gc.num_geometries(), 2);
        assert_eq!(gc.srid(), 4326);
        assert_eq!(gc.geometry_n(0).unwrap().num_geometries(), 1);
        assert_eq!(gc.geometry_n(1).unwrap().num_geometries(), 1);
    }

    #[test]
    fn shared_paths_closed_line_endpoint_edge_case() {
        let gf = GeometryFactory::new();

        // Closed square ring (0,0) -> (10,0) -> (10,10) -> (0,10) -> (0,0)
        // Edge starting at (0,0) or ending at (0,0) tests the 0.1/0.9 nudging logic.
        let ring: Geometry = make_line(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
        )
        .into();

        // Closing edge (0,10)->(0,0) forward vs reversed, and opening edge (0,0)->(10,0)
        // forward vs reversed — each touches the ring seam vertex (0,0).
        let closing_fwd: Geometry = make_line(&gf, &[(0.0, 10.0), (0.0, 0.0)]).into();
        let closing_rev: Geometry = make_line(&gf, &[(0.0, 0.0), (0.0, 10.0)]).into();
        let opening_fwd: Geometry = make_line(&gf, &[(0.0, 0.0), (10.0, 0.0)]).into();
        let opening_rev: Geometry = make_line(&gf, &[(10.0, 0.0), (0.0, 0.0)]).into();

        let (s, o) = SharedPathsOp::shared_paths_op(&ring, &closing_fwd).unwrap();
        assert_eq!((s.len(), o.len()), (1, 0));
        let (s, o) = SharedPathsOp::shared_paths_op(&ring, &closing_rev).unwrap();
        assert_eq!((s.len(), o.len()), (0, 1));
        let (s, o) = SharedPathsOp::shared_paths_op(&ring, &opening_fwd).unwrap();
        assert_eq!((s.len(), o.len()), (1, 0));
        let (s, o) = SharedPathsOp::shared_paths_op(&ring, &opening_rev).unwrap();
        assert_eq!((s.len(), o.len()), (0, 1));

        // Disjoint MultiLineString probe with one forward edge on the closing seam
        // and one opposite edge on the east side
        let probe: Geometry = gf
            .create_multi_line_string(vec![
                make_line(&gf, &[(0.0, 10.0), (0.0, 0.0)]),
                make_line(&gf, &[(10.0, 10.0), (10.0, 0.0)]),
            ])
            .into();

        let (same, opp) = SharedPathsOp::shared_paths_op(&ring, &probe).unwrap();
        assert_eq!(same.len(), 1);
        assert_eq!(opp.len(), 1);
        assert!((same[0].length() - 10.0).abs() < 1e-12);
        assert!((opp[0].length() - 10.0).abs() < 1e-12);

        // LinearRing input is accepted as lineal (mirrors C++ LinearRing : LineString)
        let lr: Geometry = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let (lr_same, lr_opp) = SharedPathsOp::shared_paths_op(&lr, &probe).unwrap();
        assert_eq!(lr_same.len(), 1);
        assert_eq!(lr_opp.len(), 1);
    }

    #[test]
    fn shared_paths_crossing_disjoint_empty_and_invalid_inputs() {
        let gf = GeometryFactory::new();
        let l1: Geometry = make_line(&gf, &[(0.0, 0.0), (10.0, 10.0)]).into();
        let l2: Geometry = make_line(&gf, &[(0.0, 10.0), (10.0, 0.0)]).into();

        // Crossing only at a single point -> no shared linear paths
        let (same, opp) = SharedPathsOp::shared_paths_op(&l1, &l2).unwrap();
        assert!(same.is_empty());
        assert!(opp.is_empty());

        // Empty lineal input -> empty result
        let empty: Geometry = gf.create_empty_line_string(false, false).into();
        let (same_e, opp_e) = SharedPathsOp::shared_paths_op(&l1, &empty).unwrap();
        assert!(same_e.is_empty());
        assert!(opp_e.is_empty());

        // Non-lineal inputs rejected cleanly
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        let poly: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
                CoordinateXY::new(5.0, 5.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let gc: Geometry = gf.create_geometry_collection(vec![l1.clone()]).into();
        let cs: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();

        for bad in [&pt, &poly, &gc, &cs] {
            assert!(matches!(
                SharedPathsOp::shared_paths_op(&l1, bad),
                Err(GeosError::IllegalArgument(_))
            ));
            assert!(matches!(
                SharedPathsOp::shared_paths_op(bad, &l1),
                Err(GeosError::IllegalArgument(_))
            ));
        }
    }

    #[test]
    fn shared_paths_multithreaded_determinism() {
        let gf = GeometryFactory::with_srid(3857);
        let g1: Geometry = gf
            .create_multi_line_string(vec![
                make_line(&gf, &[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0)]),
                make_line(&gf, &[(20.0, 0.0), (20.0, 10.0)]),
            ])
            .into();
        let g2: Geometry = gf
            .create_multi_line_string(vec![
                make_line(&gf, &[(1.0, 0.0), (9.0, 0.0)]),
                make_line(&gf, &[(10.0, 9.0), (10.0, 1.0)]),
                make_line(&gf, &[(20.0, 8.0), (20.0, 2.0)]),
            ])
            .into();

        let run_once = || {
            let gc = SharedPathsOp::shared_paths_geometry(&g1, &g2).unwrap();
            (
                gc.srid(),
                gc.geometry_n(0).unwrap().coordinates(),
                gc.geometry_n(1).unwrap().coordinates(),
            )
        };

        let baseline = run_once();
        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run_once)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }
}
