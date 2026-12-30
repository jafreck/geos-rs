//! Composite spatial operations (`BuildArea`, `MakeValid`, `GeometryFixer`,
//! `SharedPaths`, `Split`, `Clustering`, `ConcaveHull`, `Coverage`) for `geos-rs`
//! matching GEOS 3.15.1.

#![forbid(unsafe_code)]

pub mod build_area;
pub mod cluster;
pub mod coverage;
pub mod geometry_fixer;
pub mod hull;
pub mod make_valid;
pub mod shared_paths;
pub mod split;

pub use build_area::BuildArea;
pub use cluster::{
    AbstractClusterFinder, Clusters, ClustersIter, DbscanClusterFinder, DisjointOperation,
    EnvelopeDistanceClusterFinder, EnvelopeIntersectsClusterFinder, GeometryDistanceClusterFinder,
    GeometryFlattener, GeometryIntersectsClusterFinder, UnionFind, CLUSTER_NONE,
};
pub use coverage::{
    CornerArea, CoverageCleanParams, CoverageCleaner, CoverageEdge, CoverageEdgeType,
    CoverageEdges, CoveragePolygonValidator, CoverageRingEdges, CoverageSimplifier, CoverageUnion,
    CoverageValidator, OverlapMergeStrategy, SnappingDistance, TPVWSimplifier,
};
pub use geometry_fixer::GeometryFixer;
pub use hull::{
    ConcaveHull, ConcaveHullOfPolygons, HullTri, HullTriangulation, OuterShellsExtracter,
};
pub use make_valid::{MakeValid, MakeValidMethod, MakeValidParams};
pub use shared_paths::{PathList, SharedPathsOp};
pub use split::{GeometrySplitter, SplitLinealAtPoint};

#[cfg(test)]
mod tests {
    use super::*;
    use crate::algorithm::ConvexHull;
    use crate::core::{CoordinateSequence, CoordinateXY, CoordinateXYZM};
    use crate::geom::{Geometry, GeometryFactory, GeometryTypeId, LinearRing, Polygon};
    use crate::valid::IsValidOp;

    fn make_ring(gf: &GeometryFactory, pts: &[(f64, f64)]) -> LinearRing {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_linear_ring(CoordinateSequence::from_xy(&coords))
            .unwrap()
    }

    fn make_poly(gf: &GeometryFactory, pts: &[(f64, f64)]) -> Polygon {
        gf.create_polygon_shell(make_ring(gf, pts)).unwrap()
    }

    fn make_rect(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Polygon {
        make_poly(gf, &[(x0, y0), (x0, y1), (x1, y1), (x1, y0), (x0, y0)])
    }

    fn make_donut(gf: &GeometryFactory, outer: [f64; 4], inner: [f64; 4]) -> Polygon {
        let [x0, y0, x1, y1] = outer;
        let [hx0, hy0, hx1, hy1] = inner;
        let shell = make_ring(gf, &[(x0, y0), (x0, y1), (x1, y1), (x1, y0), (x0, y0)]);
        let hole = make_ring(
            gf,
            &[(hx0, hy0), (hx1, hy0), (hx1, hy1), (hx0, hy1), (hx0, hy0)],
        );
        gf.create_polygon(shell, vec![hole]).unwrap()
    }

    #[test]
    fn root_exports_repair_and_build_area_multithreaded_determinism() {
        let gf = GeometryFactory::with_srid(4326);

        // Bowtie polygon: two triangles meeting at (5, 5), total area = 50.
        let bowtie: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();

        // Concentric outer + inner linework forming a donut (area 100 - 16 = 84).
        let outer = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let inner = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(3.0, 3.0),
                CoordinateXY::new(7.0, 3.0),
                CoordinateXY::new(7.0, 7.0),
                CoordinateXY::new(3.0, 7.0),
                CoordinateXY::new(3.0, 3.0),
            ]))
            .unwrap();
        let donut_lines: Geometry = gf.create_multi_line_string(vec![outer, inner]).into();

        let run_once = || {
            let mut built = BuildArea::build_area(&donut_lines).unwrap();
            built.normalize();
            let mut mv_linework = MakeValid::make_valid(&bowtie).unwrap();
            mv_linework.normalize();
            let mut mv_struct = GeometryFixer::fix(&bowtie).unwrap();
            mv_struct.normalize();
            let mut mv_params = MakeValid::make_valid_with_params(
                &bowtie,
                MakeValidParams::new()
                    .with_method(MakeValidMethod::Structure)
                    .with_keep_collapsed(false),
            )
            .unwrap();
            mv_params.normalize();

            assert!(IsValidOp::check_valid(&built).unwrap());
            assert!(IsValidOp::check_valid(&mv_linework).unwrap());
            assert!(IsValidOp::check_valid(&mv_struct).unwrap());
            assert!(mv_struct.equals_identical(&mv_params));

            (
                built.geometry_type_id(),
                built.srid(),
                built.area(),
                built.coordinates(),
                mv_linework.area(),
                mv_linework.coordinates(),
                mv_struct.area(),
                mv_struct.coordinates(),
            )
        };

        let baseline = run_once();
        assert_eq!(baseline.0, GeometryTypeId::Polygon);
        assert_eq!(baseline.1, 4326);
        assert!((baseline.2 - 84.0).abs() < 1e-10);
        assert!((baseline.4 - 50.0).abs() < 1e-10);
        assert!((baseline.6 - 50.0).abs() < 1e-10);

        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run_once)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }

    #[test]
    fn integration_make_valid_geometry_fixer_and_build_area() {
        let gf = GeometryFactory::with_srid(3857);

        // 1. Polygon with hole completely outside shell:
        //    GeometryFixer promotes exterior hole into an additional shell (area = 100 + 16 = 116).
        let shell = make_ring(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
        );
        let outside_hole = make_ring(
            &gf,
            &[
                (20.0, 0.0),
                (24.0, 0.0),
                (24.0, 4.0),
                (20.0, 4.0),
                (20.0, 0.0),
            ],
        );
        let invalid_poly: Geometry = gf.create_polygon(shell, vec![outside_hole]).unwrap().into();
        assert!(!IsValidOp::check_valid(&invalid_poly).unwrap());

        let fixed_linework = MakeValid::make_valid(&invalid_poly).unwrap();
        let fixed_struct = GeometryFixer::fix(&invalid_poly).unwrap();
        assert!(IsValidOp::check_valid(&fixed_linework).unwrap());
        assert!(IsValidOp::check_valid(&fixed_struct).unwrap());
        assert!((fixed_linework.area() - 116.0).abs() < 1e-9);
        assert!((fixed_struct.area() - 116.0).abs() < 1e-9);

        // 2. Degenerate line collapsed to repeated points:
        //    keep_collapsed = false -> empty LineString; keep_collapsed = true -> Point.
        let collapsed_line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 5.0),
                CoordinateXY::new(5.0, 5.0),
            ]))
            .unwrap()
            .into();
        let drop_collapse = MakeValid::make_valid_with_params(
            &collapsed_line,
            MakeValidParams::new()
                .with_method(MakeValidMethod::Structure)
                .with_keep_collapsed(false),
        )
        .unwrap();
        let keep_collapse = GeometryFixer::fix_with_keep_collapsed(&collapsed_line, true).unwrap();
        assert!(drop_collapse.is_empty());
        assert_eq!(keep_collapse.geometry_type_id(), GeometryTypeId::Point);
        assert!(!keep_collapse.is_empty());

        // 3. Overlapping MultiPolygon repaired to valid single Polygon (area = 150)
        let overlap_mp: Geometry = gf
            .create_multi_polygon(vec![
                make_rect(&gf, 0.0, 0.0, 10.0, 10.0),
                make_rect(&gf, 5.0, 0.0, 15.0, 10.0),
            ])
            .into();
        assert!(!IsValidOp::check_valid(&overlap_mp).unwrap());
        let repaired_mp = MakeValid::make_valid_with_params(
            &overlap_mp,
            MakeValidParams::new().with_method(MakeValidMethod::Structure),
        )
        .unwrap();
        assert!(IsValidOp::check_valid(&repaired_mp).unwrap());
        assert!((repaired_mp.area() - 150.0).abs() < 1e-9);

        // 4. BuildArea on nested 3-ring linework (outer shell + hole + island)
        let r0 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(20.0, 0.0),
                CoordinateXY::new(20.0, 20.0),
                CoordinateXY::new(0.0, 20.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let r1 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(4.0, 4.0),
                CoordinateXY::new(16.0, 4.0),
                CoordinateXY::new(16.0, 16.0),
                CoordinateXY::new(4.0, 16.0),
                CoordinateXY::new(4.0, 4.0),
            ]))
            .unwrap();
        let r2 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(8.0, 8.0),
                CoordinateXY::new(12.0, 8.0),
                CoordinateXY::new(12.0, 12.0),
                CoordinateXY::new(8.0, 12.0),
                CoordinateXY::new(8.0, 8.0),
            ]))
            .unwrap();
        let rings: Geometry = gf.create_multi_line_string(vec![r0, r1, r2]).into();
        let area_geom = BuildArea::build_area(&rings).unwrap();
        assert!(IsValidOp::check_valid(&area_geom).unwrap());
        assert_eq!(area_geom.srid(), 3857);
        // 400 - 144 + 16 = 272
        assert!((area_geom.area() - 272.0).abs() < 1e-9);
    }

    #[test]
    fn integration_split_and_shared_paths_pipeline() {
        let gf = GeometryFactory::with_srid(4326);

        // 1. Split a donut polygon across its center with a horizontal line blade.
        let donut: Geometry = make_donut(&gf, [0.0, 0.0, 10.0, 10.0], [3.0, 3.0, 7.0, 7.0]).into();
        let blade: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-2.0, 5.0),
                CoordinateXY::new(12.0, 5.0),
            ]))
            .unwrap()
            .into();

        let split_result = GeometrySplitter::split(&donut, &blade).unwrap();
        assert_eq!(
            split_result.geometry_type_id(),
            GeometryTypeId::GeometryCollection
        );
        assert_eq!(split_result.num_geometries(), 2);

        let part0 = split_result.geometry_n(0).unwrap().to_owned_geometry();
        let part1 = split_result.geometry_n(1).unwrap().to_owned_geometry();
        assert!(IsValidOp::check_valid(&part0).unwrap());
        assert!(IsValidOp::check_valid(&part1).unwrap());
        assert!((part0.area() + part1.area() - donut.area()).abs() < 1e-9);
        assert!((part0.area() - 42.0).abs() < 1e-9);
        assert!((part1.area() - 42.0).abs() < 1e-9);

        // 2. SharedPathsOp between the two halves' exterior boundaries finds the two cut segments
        //    (0,5)-(3,5) and (7,5)-(10,5), total length = 6.0.
        let b0: Geometry = part0.as_polygon().unwrap().exterior_ring().clone().into();
        let b1: Geometry = part1.as_polygon().unwrap().exterior_ring().clone().into();
        let (same_dir, opp_dir) = SharedPathsOp::shared_paths_op(&b0, &b1).unwrap();
        let total_shared_len: f64 = same_dir
            .iter()
            .chain(opp_dir.iter())
            .map(|ls| ls.length())
            .sum();
        assert!((total_shared_len - 6.0).abs() < 1e-9);

        // 3. Split a 4D (XYZM) LineString at an interior point via both SplitLinealAtPoint
        //    and GeometrySplitter, verifying interpolated Z/M and SharedPaths directionality.
        let line_xyzm = gf
            .create_line_string(CoordinateSequence::from_xyzm(&[
                CoordinateXYZM::new(0.0, 0.0, 10.0, 100.0),
                CoordinateXYZM::new(10.0, 0.0, 20.0, 200.0),
            ]))
            .unwrap();
        let (left_ls, right_ls) = SplitLinealAtPoint::split_line_string_at_point(
            &line_xyzm,
            0,
            &CoordinateXY::new(5.0, 0.0),
        )
        .unwrap();
        assert!((left_ls.length() - 5.0).abs() < 1e-12);
        assert!((right_ls.length() - 5.0).abs() < 1e-12);
        let mid_pt = left_ls.coordinates_ro().get_xyzm(1);
        assert!((mid_pt.z - 15.0).abs() < 1e-12);
        assert!((mid_pt.m - 150.0).abs() < 1e-12);

        let pt_blade: Geometry = gf.create_point_xy(CoordinateXY::new(5.0, 0.0)).into();
        let line_geom: Geometry = line_xyzm.into();
        let split_line = GeometrySplitter::split(&line_geom, &pt_blade).unwrap();
        assert_eq!(split_line.num_geometries(), 2);

        // SharedPathsOp::shared_paths_geometry preserves SRID and distinguishes direction.
        let rev_right: Geometry = right_ls.reverse().into();
        let shared_geom = SharedPathsOp::shared_paths_geometry(&line_geom, &rev_right).unwrap();
        assert_eq!(shared_geom.srid(), 4326);
        assert_eq!(shared_geom.num_geometries(), 2);
        assert!(shared_geom.geometry_n(0).unwrap().is_empty());
        assert!((shared_geom.geometry_n(1).unwrap().length() - 5.0).abs() < 1e-9);
    }

    #[test]
    fn integration_clustering_dbscan_and_spatial_finders() {
        let gf = GeometryFactory::new();

        // 1. DBSCAN: two dense point clusters of 4 points each + 2 noise points
        let pts: Vec<Geometry> = [
            // Cluster A around (0, 0)
            (0.0, 0.0),
            (1.0, 0.0),
            (0.0, 1.0),
            (1.0, 1.0),
            // Cluster B around (20, 0)
            (20.0, 0.0),
            (21.0, 0.0),
            (20.0, 1.0),
            (21.0, 1.0),
            // Noise points far away
            (100.0, 100.0),
            (-50.0, -50.0),
        ]
        .iter()
        .map(|&(x, y)| gf.create_point_xy(CoordinateXY::new(x, y)).into())
        .collect();
        let col: Geometry = gf.create_geometry_collection(pts.clone()).into();

        let dbscan = DbscanClusterFinder::new(1.5, 3);
        let clusters = dbscan.cluster_slice(&pts).unwrap();
        assert_eq!(clusters.num_clusters(), 2);
        let ids = clusters.cluster_ids();
        assert_eq!(ids[0], ids[1]);
        assert_eq!(ids[0], ids[2]);
        assert_eq!(ids[0], ids[3]);
        assert_eq!(ids[4], ids[5]);
        assert_ne!(ids[0], ids[4]);
        assert_eq!(ids[8], CLUSTER_NONE);
        assert_eq!(ids[9], CLUSTER_NONE);

        // Pipe DBSCAN clusters directly into ConcaveHull
        let cluster_geoms = dbscan.cluster_to_vector(&col).unwrap();
        assert_eq!(cluster_geoms.len(), 2);
        for cg in &cluster_geoms {
            let hull = ConcaveHull::concave_hull_by_length_ratio(cg, 1.0).unwrap();
            assert!(IsValidOp::check_valid(&hull).unwrap());
            assert!((hull.area() - 1.0).abs() < 1e-9);
        }

        // 2. Envelope vs Geometry cluster finders distinguish disjoint diagonals with intersecting envelopes
        let diag_a: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
            ]))
            .unwrap()
            .into();
        let diag_b: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 2.0),
                CoordinateXY::new(8.0, 10.0),
            ]))
            .unwrap()
            .into();
        let diags = [diag_a, diag_b];
        // Envelopes [0,10]x[0,10] and [0,8]x[2,10] overlap, but lines are parallel at distance sqrt(2) ~ 1.414
        assert_eq!(
            EnvelopeIntersectsClusterFinder
                .cluster_slice(&diags)
                .unwrap()
                .num_clusters(),
            1
        );
        assert_eq!(
            GeometryIntersectsClusterFinder
                .cluster_slice(&diags)
                .unwrap()
                .num_clusters(),
            2
        );
        assert_eq!(
            EnvelopeDistanceClusterFinder::new(0.5)
                .cluster_slice(&diags)
                .unwrap()
                .num_clusters(),
            1
        );
        assert_eq!(
            GeometryDistanceClusterFinder::new(1.0)
                .cluster_slice(&diags)
                .unwrap()
                .num_clusters(),
            2
        );
        assert_eq!(
            GeometryDistanceClusterFinder::new(1.5)
                .cluster_slice(&diags)
                .unwrap()
                .num_clusters(),
            1
        );

        // 3. GeometryFlattener + DisjointOperation
        let nested: Geometry = gf
            .create_geometry_collection(vec![
                gf.create_multi_polygon(vec![make_rect(&gf, 0.0, 0.0, 2.0, 2.0)])
                    .into(),
                make_rect(&gf, 10.0, 10.0, 12.0, 12.0).into(),
            ])
            .into();
        let flat = GeometryFlattener::flatten(nested).unwrap();
        assert_eq!(flat.num_geometries(), 2);

        let disjoint_op = DisjointOperation::new(&GeometryIntersectsClusterFinder);
        let mapped = disjoint_op
            .process_disjoint_subsets(&flat, |cluster_geom| Ok(cluster_geom.clone()))
            .unwrap();
        assert_eq!(mapped.num_geometries(), 2);
        assert!((mapped.area() - 8.0).abs() < 1e-9);
    }

    #[test]
    fn integration_concave_hull_and_concave_hull_of_polygons() {
        let gf = GeometryFactory::new();

        // 1. Ring-shaped point cloud for ConcaveHull (holes disallowed vs allowed + alpha shape)
        let mut ring_pts = Vec::new();
        let n_ang = 24usize;
        for i in 0..n_ang {
            let theta = 2.0 * std::f64::consts::PI * (i as f64) / (n_ang as f64);
            for &r in &[6.0_f64, 10.0_f64] {
                ring_pts
                    .push(gf.create_point_xy(CoordinateXY::new(r * theta.cos(), r * theta.sin())));
            }
        }
        let ring_mp: Geometry = gf.create_multi_point(ring_pts).into();

        let convex = ConvexHull::compute(&ring_mp).unwrap();
        let hull_no_hole =
            ConcaveHull::concave_hull_by_length_ratio_with_holes(&ring_mp, 0.25, false).unwrap();
        let hull_with_hole =
            ConcaveHull::concave_hull_by_length_ratio_with_holes(&ring_mp, 0.25, true).unwrap();
        let hull_by_len =
            ConcaveHull::concave_hull_by_length_with_holes(&ring_mp, 5.0, true).unwrap();
        let alpha = ConcaveHull::alpha_shape(&ring_mp, 3.0, true).unwrap();
        let uel = ConcaveHull::uniform_edge_length(&ring_mp).unwrap();

        assert!(uel.is_finite() && uel > 0.0);
        assert!(IsValidOp::check_valid(&hull_no_hole).unwrap());
        assert!(IsValidOp::check_valid(&hull_with_hole).unwrap());
        assert!(IsValidOp::check_valid(&hull_by_len).unwrap());
        assert!(IsValidOp::check_valid(&alpha).unwrap());
        assert!(hull_with_hole.area() < hull_no_hole.area());
        assert!(hull_no_hole.area() <= convex.area() + 1e-9);
        assert_eq!(hull_no_hole.as_polygon().unwrap().num_interior_rings(), 0);
        assert!(hull_with_hole.as_polygon().unwrap().num_interior_rings() >= 1);

        // 2. Ring of 8 squares around a central courtyard for ConcaveHullOfPolygons
        let mut squares = Vec::new();
        for ix in 0..3 {
            for iy in 0..3 {
                if ix == 1 && iy == 1 {
                    continue;
                }
                let x = (ix as f64) * 5.0;
                let y = (iy as f64) * 5.0;
                squares.push(make_rect(&gf, x, y, x + 3.0, y + 3.0));
            }
        }
        let mp: Geometry = gf.create_multi_polygon(squares).into();

        let poly_hull_no_hole = ConcaveHullOfPolygons::concave_hull_by_length_ratio_with_options(
            &mp, 0.4, false, false,
        )
        .unwrap();
        let poly_hull_hole =
            ConcaveHullOfPolygons::concave_hull_by_length_ratio_with_options(&mp, 0.4, true, true)
                .unwrap();
        let poly_fill = ConcaveHullOfPolygons::concave_fill_by_length_ratio(&mp, 1.0).unwrap();

        assert!(IsValidOp::check_valid(&poly_hull_no_hole).unwrap());
        assert!(IsValidOp::check_valid(&poly_hull_hole).unwrap());
        assert!(IsValidOp::check_valid(&poly_fill).unwrap());
        assert!(poly_hull_hole.area() >= mp.area() - 1e-9);
        assert!(poly_hull_hole.area() < poly_hull_no_hole.area());
        assert!(poly_fill.area() > 0.0);
    }

    #[test]
    fn integration_coverage_end_to_end_pipeline() {
        let gf = GeometryFactory::with_srid(4326);

        // Construct a dirty 4-polygon coverage with:
        // - overlap between left [0,10.5]x[0,10] and right [10,20]x[0,10]
        // - narrow enclosed gap between left/right and top/bottom
        // - jagged boundary vertices suitable for VW simplification
        let p_left: Geometry = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (0.0, 5.0),
                (-0.1, 7.5),
                (0.0, 10.0),
                (10.5, 10.0),
                (10.5, 0.0),
                (0.0, 0.0),
            ],
        )
        .into();
        let p_right: Geometry = make_poly(
            &gf,
            &[
                (10.0, 0.0),
                (10.0, 10.0),
                (20.0, 10.0),
                (20.1, 5.0),
                (20.0, 0.0),
                (10.0, 0.0),
            ],
        )
        .into();
        let p_bot: Geometry = make_rect(&gf, 0.0, -5.0, 20.0, -0.3).into();
        let p_top: Geometry = make_rect(&gf, 0.0, 10.0, 20.0, 15.0).into();
        let dirty: Geometry = gf
            .create_geometry_collection(vec![p_left, p_right, p_bot, p_top])
            .into();

        // 1. Validate detects invalidity
        let (is_valid_before, inv_edges) =
            CoverageValidator::validate_collection(&dirty, 0.5).unwrap();
        assert!(!is_valid_before);
        assert_eq!(inv_edges.num_geometries(), 4);

        // 2. Clean repairs overlaps and closes the narrow gap (with LongestBorder vs MinArea)
        let clean_params = CoverageCleanParams::new()
            .with_snapping_distance(0.0)
            .unwrap()
            .with_gap_maximum_width(1.0)
            .unwrap()
            .with_overlap_merge_strategy(OverlapMergeStrategy::LongestBorder);
        let cleaned = CoverageCleaner::clean_collection(&dirty, Some(&clean_params)).unwrap();
        assert_eq!(cleaned.srid(), 4326);
        assert_eq!(cleaned.num_geometries(), 4);

        // 3. Validate now succeeds
        let (is_valid_after, _) = CoverageValidator::validate_collection(&cleaned, 0.0).unwrap();
        assert!(is_valid_after);

        // 4. Simplify VW preserves coverage validity and respects preserve_boundary
        let simp_all = CoverageSimplifier::simplify_collection(&cleaned, 1.0, false).unwrap();
        let simp_inner = CoverageSimplifier::simplify_collection(&cleaned, 1.0, true).unwrap();
        assert!(
            CoverageValidator::validate_collection(&simp_all, 0.0)
                .unwrap()
                .0
        );
        assert!(
            CoverageValidator::validate_collection(&simp_inner, 0.0)
                .unwrap()
                .0
        );
        assert!(simp_all.num_points() <= simp_inner.num_points());

        // 5. CoverageEdges extracts All, Exterior, and Interior edges consistently
        let edges_all = CoverageEdges::get_edges(&simp_all, CoverageEdgeType::All).unwrap();
        let edges_ext = CoverageEdges::get_edges(&simp_all, CoverageEdgeType::Exterior).unwrap();
        let edges_int = CoverageEdges::get_edges(&simp_all, CoverageEdgeType::Interior).unwrap();
        assert!(
            ((edges_ext.length() + edges_int.length()) - edges_all.length()).abs() < 1e-9,
            "exterior {} + interior {} != all {}",
            edges_ext.length(),
            edges_int.length(),
            edges_all.length()
        );
        assert!(edges_int.length() > 0.0);

        // 6. CoverageUnion merges the valid coverage cleanly with conserved area
        let unioned = CoverageUnion::union_geometry(&simp_all).unwrap();
        assert!(IsValidOp::check_valid(&unioned).unwrap());
        assert_eq!(unioned.srid(), 4326);
        assert!((unioned.area() - simp_all.area()).abs() < 1e-8);
    }

    #[test]
    fn integration_all_ops_multithreaded_determinism() {
        let gf = GeometryFactory::with_srid(4326);

        let bowtie: Geometry = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 10.0),
                (10.0, 0.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
        )
        .into();
        let sq: Geometry = make_rect(&gf, 0.0, 0.0, 10.0, 10.0).into();
        let blade: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, -1.0),
                CoordinateXY::new(5.0, 11.0),
            ]))
            .unwrap()
            .into();
        let line_a: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap()
            .into();
        let line_b: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(8.0, 0.0),
            ]))
            .unwrap()
            .into();
        let pts: Vec<Geometry> = (0..12)
            .map(|i| {
                let x = if i < 6 {
                    (i as f64) * 0.5
                } else {
                    20.0 + ((i - 6) as f64) * 0.5
                };
                let y = ((i % 3) as f64) * 0.5;
                gf.create_point_xy(CoordinateXY::new(x, y)).into()
            })
            .collect();
        let mp_pts: Geometry = gf
            .create_multi_point(pts.iter().map(|g| g.as_point().unwrap().clone()).collect())
            .into();
        let dirty_cov: Geometry = gf
            .create_geometry_collection(vec![
                make_rect(&gf, 0.0, 0.0, 6.0, 6.0).into(),
                make_rect(&gf, 4.0, 0.0, 10.0, 6.0).into(),
            ])
            .into();

        let run_all = || {
            let mut mv = MakeValid::make_valid(&bowtie).unwrap();
            mv.normalize();
            let mut fx = GeometryFixer::fix(&bowtie).unwrap();
            fx.normalize();
            let sp = GeometrySplitter::split(&sq, &blade).unwrap();
            let sh = SharedPathsOp::shared_paths_geometry(&line_a, &line_b).unwrap();
            let cl = DbscanClusterFinder::new(1.2, 2)
                .cluster_slice(&pts)
                .unwrap();
            let ch = ConcaveHull::concave_hull_by_length_ratio(&mp_pts, 0.5).unwrap();
            let cleaned = CoverageCleaner::clean_collection(&dirty_cov, None).unwrap();
            let simp = CoverageSimplifier::simplify_collection(&cleaned, 0.1, false).unwrap();
            let edges = CoverageEdges::get_edges(&simp, CoverageEdgeType::Interior).unwrap();
            let u = CoverageUnion::union_geometry(&simp).unwrap();

            (
                mv.area().to_bits(),
                fx.area().to_bits(),
                sp.num_geometries(),
                sp.area().to_bits(),
                sh.length().to_bits(),
                cl.cluster_ids(),
                ch.area().to_bits(),
                edges.length().to_bits(),
                u.area().to_bits(),
            )
        };

        let baseline = run_all();
        assert_eq!(baseline.2, 2);

        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run_all)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }
}
