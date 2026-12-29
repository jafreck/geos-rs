//! Complete GEOS 3.15.1 polygonal coverage operations (`geos::coverage`):
//! - [`CoverageValidator`] / [`CoveragePolygonValidator`] (`GEOSCoverageIsValid_r`)
//! - [`CoverageUnion`] (`GEOSCoverageUnion_r`)
//! - [`CoverageEdges`] / [`CoverageEdge`] / [`CoverageRingEdges`] (`GEOSCoverageEdges_r`)
//! - [`CoverageSimplifier`] / [`TPVWSimplifier`] / [`CornerArea`] (`GEOSCoverageSimplifyVW_r`)
//! - [`CoverageCleaner`] / [`CoverageCleanParams`] / [`OverlapMergeStrategy`]
//!   (`GEOSCoverageClean_r`, `GEOSCoverageCleanWithParams_r`)

pub mod cleaner;
pub mod edges;
pub mod simplifier_vw;
pub mod validator;

pub use cleaner::{CoverageCleanParams, CoverageCleaner, OverlapMergeStrategy};
pub use edges::{CoverageEdge, CoverageEdgeType, CoverageEdges, CoverageRingEdges};
pub use simplifier_vw::{CornerArea, CoverageSimplifier, TPVWSimplifier};
pub use validator::{CoveragePolygonValidator, CoverageValidator};

use crate::core::GeosResult;
use crate::geom::{Geometry, GeometryFactory};
use crate::overlay::CoverageUnion as OverlayCoverageUnion;

/// Fast union of a valid polygonal coverage (`geos::coverage::CoverageUnion`,
/// `GEOSCoverageUnion_r`) matching GEOS 3.15.1.
///
/// Delegates to [`crate::overlay::CoverageUnion::geom_union`] (`BoundaryChainNoder`
/// for polygonal coverages, `SegmentExtractingNoder` for linear networks) and
/// preserves the input SRID.
#[derive(Debug, Clone, Copy, Default)]
pub struct CoverageUnion;

impl CoverageUnion {
    /// Unions a valid polygonal coverage geometry (`MultiPolygon`, `GeometryCollection`,
    /// or `Polygon`), returning [`crate::core::GeosError::Topology`] if inputs overlap or
    /// are improperly noded.
    pub fn union_geometry(coverage: &Geometry) -> GeosResult<Geometry> {
        let mut res = OverlayCoverageUnion::geom_union(coverage)?;
        res.set_srid(coverage.srid());
        Ok(res)
    }

    /// Unions a slice of coverage element geometries (`geos::coverage::CoverageUnion::Union`).
    ///
    /// Returns `Ok(None)` if `coverage` is empty.
    pub fn union_slice(coverage: &[&Geometry]) -> GeosResult<Option<Geometry>> {
        if coverage.is_empty() {
            return Ok(None);
        }
        let gf: GeometryFactory = coverage[0].factory();
        let srid = coverage[0].srid();
        let owned: Vec<Geometry> = coverage.iter().map(|&g| g.clone()).collect();
        let mut col: Geometry = gf.create_geometry_collection(owned).into();
        col.set_srid(srid);
        Self::union_geometry(&col).map(Some)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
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

    fn build_grid_collection(gf: &GeometryFactory, nx: usize, ny: usize) -> Geometry {
        let mut polys = Vec::with_capacity(nx * ny);
        for ix in 0..nx {
            for iy in 0..ny {
                let x = ix as f64;
                let y = iy as f64;
                polys.push(make_rect(gf, x, y, x + 1.0, y + 1.0).into());
            }
        }
        gf.create_geometry_collection(polys).into()
    }

    // ------------------------------------------------------------------------
    // CoverageEdges tests
    // ------------------------------------------------------------------------

    #[test]
    fn coverage_edges_all_exterior_interior_and_invalid_type() {
        let gf = GeometryFactory::with_srid(4326);
        let p0: Geometry = make_rect(&gf, 0.0, 0.0, 10.0, 10.0).into();
        let p1: Geometry = make_rect(&gf, 10.0, 0.0, 20.0, 10.0).into();
        let cov: Geometry = gf.create_geometry_collection(vec![p0, p1]).into();

        // Two adjacent 10x10 squares:
        // - Exterior: 2 chains (left/top/bottom of p0 length 30, right/top/bottom of p1 length 30) = total 60
        // - Interior: 1 shared vertical edge (10,0)-(10,10) = length 10
        // - All: 3 unique edges = total length 70
        let all = CoverageEdges::get_edges_i32(&cov, 0).unwrap();
        let ext = CoverageEdges::get_edges_i32(&cov, 1).unwrap();
        let int = CoverageEdges::get_edges_i32(&cov, 2).unwrap();

        assert_eq!(all.geometry_type_id(), GeometryTypeId::MultiLineString);
        assert_eq!(all.srid(), 4326);
        assert_eq!(all.num_geometries(), 3);
        assert!((all.length() - 70.0).abs() < 1e-12);

        assert_eq!(ext.num_geometries(), 2);
        assert!((ext.length() - 60.0).abs() < 1e-12);

        assert_eq!(int.num_geometries(), 1);
        assert!((int.length() - 10.0).abs() < 1e-12);

        // MultiPolygon input also works identically
        let mp: Geometry = gf
            .create_multi_polygon(vec![
                make_rect(&gf, 0.0, 0.0, 10.0, 10.0),
                make_rect(&gf, 10.0, 0.0, 20.0, 10.0),
            ])
            .into();
        let int_mp = CoverageEdges::get_edges(&mp, CoverageEdgeType::Interior).unwrap();
        assert_eq!(int_mp.num_geometries(), 1);
        assert!((int_mp.length() - 10.0).abs() < 1e-12);

        // Invalid edge type returns IllegalArgument
        assert!(CoverageEdges::get_edges_i32(&cov, 3).is_err());
        assert!(CoverageEdges::get_edges_i32(&cov, -1).is_err());
    }

    #[test]
    fn coverage_edges_donut_and_filled_hole_free_rings() {
        let gf = GeometryFactory::new();
        let donut: Geometry = make_donut(&gf, [0.0, 0.0, 10.0, 10.0], [3.0, 3.0, 7.0, 7.0]).into();
        let plug: Geometry = make_rect(&gf, 3.0, 3.0, 7.0, 7.0).into();
        let cov: Geometry = gf.create_geometry_collection(vec![donut, plug]).into();

        // Outer ring [0,10]^2 is exterior (length 40), hole/plug ring [3,7]^2 is interior (length 16)
        let ext = CoverageEdges::get_edges(&cov, CoverageEdgeType::Exterior).unwrap();
        let int = CoverageEdges::get_edges(&cov, CoverageEdgeType::Interior).unwrap();
        assert_eq!(ext.num_geometries(), 1);
        assert!((ext.length() - 40.0).abs() < 1e-12);
        assert_eq!(int.num_geometries(), 1);
        assert!((int.length() - 16.0).abs() < 1e-12);
    }

    // ------------------------------------------------------------------------
    // CoverageValidator tests
    // ------------------------------------------------------------------------

    #[test]
    fn coverage_validator_valid_grid_and_filled_donut_and_touching_corners() {
        let gf = GeometryFactory::with_srid(3857);

        // 2x2 valid grid
        let grid = build_grid_collection(&gf, 2, 2);
        let (valid, invalid_edges) = CoverageValidator::validate_collection(&grid, 0.0).unwrap();
        assert!(valid);
        assert_eq!(
            invalid_edges.geometry_type_id(),
            GeometryTypeId::GeometryCollection
        );
        assert_eq!(invalid_edges.num_geometries(), 4);
        assert_eq!(invalid_edges.srid(), 3857);
        for i in 0..4 {
            let entry = invalid_edges.geometry_n(i).unwrap();
            assert!(entry.is_empty());
            assert_eq!(entry.geometry_type_id(), GeometryTypeId::LineString);
        }

        // Checkerboard polygons touching at a single corner (1,1) -> valid!
        let c0: Geometry = make_rect(&gf, 0.0, 0.0, 1.0, 1.0).into();
        let c1: Geometry = make_rect(&gf, 1.0, 1.0, 2.0, 2.0).into();
        let checker: Geometry = gf.create_geometry_collection(vec![c0, c1]).into();
        let (valid_checker, _) = CoverageValidator::validate_collection(&checker, 0.0).unwrap();
        assert!(valid_checker);

        // Donut with hole validly filled by plug polygon -> valid!
        let donut: Geometry = make_donut(&gf, [0.0, 0.0, 10.0, 10.0], [3.0, 3.0, 7.0, 7.0]).into();
        let plug: Geometry = make_rect(&gf, 3.0, 3.0, 7.0, 7.0).into();
        let filled: Geometry = gf.create_geometry_collection(vec![donut, plug]).into();
        let (valid_filled, _) = CoverageValidator::validate_collection(&filled, 0.5).unwrap();
        assert!(valid_filled);

        // Non-collection input returns IllegalArgument
        let single: Geometry = make_rect(&gf, 0.0, 0.0, 1.0, 1.0).into();
        assert!(CoverageValidator::validate_collection(&single, 0.0).is_err());
    }

    #[test]
    fn coverage_validator_detects_overlaps_unnoded_containment_nonpolygonal_and_gaps() {
        let gf = GeometryFactory::new();

        // 1. Overlapping polygons
        let a: Geometry = make_rect(&gf, 0.0, 0.0, 10.0, 10.0).into();
        let b: Geometry = make_rect(&gf, 5.0, 0.0, 15.0, 10.0).into();
        let overlap_cov: Geometry = gf.create_geometry_collection(vec![a.clone(), b]).into();
        let (valid, inv) = CoverageValidator::validate_collection(&overlap_cov, 0.0).unwrap();
        assert!(!valid);
        assert!(!inv.geometry_n(0).unwrap().is_empty());
        assert!(!inv.geometry_n(1).unwrap().is_empty());

        // 2. Unnoded T-junction (p_left has no vertex at (10,5), p_right1 & p_right2 split at (10,5))
        let p_left: Geometry = make_rect(&gf, 0.0, 0.0, 10.0, 10.0).into();
        let p_r1: Geometry = make_rect(&gf, 10.0, 0.0, 20.0, 5.0).into();
        let p_r2: Geometry = make_rect(&gf, 10.0, 5.0, 20.0, 10.0).into();
        let unnoded: Geometry = gf
            .create_geometry_collection(vec![p_left, p_r1, p_r2])
            .into();
        let (valid_un, inv_un) = CoverageValidator::validate_collection(&unnoded, 0.0).unwrap();
        assert!(!valid_un);
        assert!(!inv_un.geometry_n(0).unwrap().is_empty());

        // 3. Completely contained polygon (no boundary intersections at all!)
        let inner: Geometry = make_rect(&gf, 2.0, 2.0, 8.0, 8.0).into();
        let contained: Geometry = gf.create_geometry_collection(vec![a.clone(), inner]).into();
        let (valid_ct, inv_ct) = CoverageValidator::validate_collection(&contained, 0.0).unwrap();
        assert!(!valid_ct);
        assert!(inv_ct.geometry_n(0).unwrap().is_empty());
        assert!(!inv_ct.geometry_n(1).unwrap().is_empty());

        // 4. Narrow parallel gap of width 0.5
        let g1: Geometry = make_rect(&gf, 0.0, 0.0, 10.0, 10.0).into();
        let g2: Geometry = make_rect(&gf, 10.5, 0.0, 20.0, 10.0).into();
        let gapped: Geometry = gf.create_geometry_collection(vec![g1, g2]).into();
        // With gapWidth=0.0 -> valid (disjoint polygons)
        assert!(
            CoverageValidator::validate_collection(&gapped, 0.0)
                .unwrap()
                .0
        );
        // With gapWidth=0.4 -> valid (0.5 >= 0.4)
        assert!(
            CoverageValidator::validate_collection(&gapped, 0.4)
                .unwrap()
                .0
        );
        // With gapWidth=1.0 -> invalid (0.5 < 1.0)
        let (valid_gap, inv_gap) = CoverageValidator::validate_collection(&gapped, 1.0).unwrap();
        assert!(!valid_gap);
        assert!(!inv_gap.geometry_n(0).unwrap().is_empty());
        assert!(!inv_gap.geometry_n(1).unwrap().is_empty());

        // 5. Non-polygonal member in collection -> invalid
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(50.0, 50.0)).into();
        let mixed: Geometry = gf.create_geometry_collection(vec![a, pt]).into();
        let (valid_mix, inv_mix) = CoverageValidator::validate_collection(&mixed, 0.0).unwrap();
        assert!(!valid_mix);
        assert!(inv_mix.geometry_n(0).unwrap().is_empty());
        assert!(!inv_mix.geometry_n(1).unwrap().is_empty());

        // 6. Narrow acute wedge/gore gap sharing a vertex (0,0) with width ~0.4 at x=10
        let w0: Geometry = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, -5.0),
                (0.0, -5.0),
                (0.0, 0.0),
            ],
        )
        .into();
        let w1: Geometry = make_poly(
            &gf,
            &[(0.0, 0.0), (0.0, 5.0), (10.0, 5.0), (10.0, 0.4), (0.0, 0.0)],
        )
        .into();
        let wedge: Geometry = gf.create_geometry_collection(vec![w0, w1]).into();
        assert!(
            CoverageValidator::validate_collection(&wedge, 0.0)
                .unwrap()
                .0
        );
        assert!(
            !CoverageValidator::validate_collection(&wedge, 1.0)
                .unwrap()
                .0
        );
    }

    // ------------------------------------------------------------------------
    // CoverageSimplifier (VW) tests
    // ------------------------------------------------------------------------

    #[test]
    fn coverage_simplifier_vw_preserves_topology_and_boundary_option() {
        let gf = GeometryFactory::with_srid(4326);

        // Two adjacent polygons with jagged shared interior edge (10,0)-(10.2,2.5)-(9.8,5)-(10.2,7.5)-(10,10)
        // and jagged outer top edges.
        let p0: Geometry = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (0.0, 10.0),
                (5.0, 10.2),
                (10.0, 10.0),
                (10.2, 7.5),
                (9.8, 5.0),
                (10.2, 2.5),
                (10.0, 0.0),
                (0.0, 0.0),
            ],
        )
        .into();
        let p1: Geometry = make_poly(
            &gf,
            &[
                (10.0, 0.0),
                (10.2, 2.5),
                (9.8, 5.0),
                (10.2, 7.5),
                (10.0, 10.0),
                (15.0, 10.2),
                (20.0, 10.0),
                (20.0, 0.0),
                (10.0, 0.0),
            ],
        )
        .into();
        let cov: Geometry = gf.create_geometry_collection(vec![p0, p1]).into();
        assert!(CoverageValidator::validate_collection(&cov, 0.0).unwrap().0);

        // Simplify all (preserveBoundary = 0) with tolerance = 2.0 (area_tol = 4.0)
        let simp_all = CoverageSimplifier::simplify_collection_i32(&cov, 2.0, 0).unwrap();
        assert_eq!(simp_all.srid(), 4326);
        assert_eq!(simp_all.num_geometries(), 2);
        assert!(
            CoverageValidator::validate_collection(&simp_all, 0.0)
                .unwrap()
                .0
        );
        // Both outer bumps (area ~ 1.0 <= 4.0) and inner zigzags (area ~ 1.0 <= 4.0) removed!
        assert!(simp_all.num_points() < cov.num_points());
        assert_eq!(simp_all.geometry_n(0).unwrap().num_points(), 5);
        assert_eq!(simp_all.geometry_n(1).unwrap().num_points(), 5);

        // Simplify inner only (preserveBoundary = 1): outer bumps (5, 10.2) and (15, 10.2) MUST remain!
        let simp_inner = CoverageSimplifier::simplify_collection_i32(&cov, 2.0, 1).unwrap();
        assert!(
            CoverageValidator::validate_collection(&simp_inner, 0.0)
                .unwrap()
                .0
        );
        // Inner edge straightens to 2 vertices, outer retains its bump -> 6 points per polygon!
        assert_eq!(simp_inner.geometry_n(0).unwrap().num_points(), 6);
        assert_eq!(simp_inner.geometry_n(1).unwrap().num_points(), 6);

        // Invalid preserveBoundary flag returns error
        assert!(CoverageSimplifier::simplify_collection_i32(&cov, 1.0, 2).is_err());
    }

    #[test]
    fn coverage_simplifier_vw_never_collapses_polygons_or_crosses_obstacles() {
        let gf = GeometryFactory::new();

        // Large polygon with a small island polygon sitting just outside a concave bay:
        // simplifying with a huge tolerance must NOT cross over the island!
        let bay: Geometry = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (0.0, 10.0),
                (10.0, 10.0),
                (10.0, 8.0),
                (3.0, 5.0),
                (10.0, 2.0),
                (10.0, 0.0),
                (0.0, 0.0),
            ],
        )
        .into();
        let obstacle: Geometry = make_rect(&gf, 6.0, 4.0, 9.0, 6.0).into();
        let cov: Geometry = gf.create_geometry_collection(vec![bay, obstacle]).into();
        assert!(CoverageValidator::validate_collection(&cov, 0.0).unwrap().0);

        let simp = CoverageSimplifier::simplify_collection(&cov, 100.0, false).unwrap();
        assert_eq!(simp.num_geometries(), 2);
        // Must remain a valid non-overlapping coverage!
        assert!(
            CoverageValidator::validate_collection(&simp, 0.0)
                .unwrap()
                .0
        );
        // Obstacle never collapses below a triangle (4 ring coords)
        assert!(simp.geometry_n(1).unwrap().num_points() >= 4);
        assert!(simp.geometry_n(1).unwrap().area() > 0.0);

        // 2. Lens / bigon between two degree-3 nodes (0,0) and (10,0) must not collapse!
        let upper: Geometry = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (5.0, 0.2),
                (10.0, 0.0),
                (10.0, 5.0),
                (0.0, 5.0),
                (0.0, 0.0),
            ],
        )
        .into();
        let lens: Geometry =
            make_poly(&gf, &[(0.0, 0.0), (10.0, 0.0), (5.0, 0.2), (0.0, 0.0)]).into();
        let lower: Geometry = make_rect(&gf, 0.0, -5.0, 10.0, 0.0).into();
        let lens_cov: Geometry = gf
            .create_geometry_collection(vec![upper, lens, lower])
            .into();
        assert!(
            CoverageValidator::validate_collection(&lens_cov, 0.0)
                .unwrap()
                .0
        );
        let lens_simp = CoverageSimplifier::simplify_collection(&lens_cov, 10.0, false).unwrap();
        assert!(
            CoverageValidator::validate_collection(&lens_simp, 0.0)
                .unwrap()
                .0
        );
        assert!(lens_simp.geometry_n(1).unwrap().area() > 0.0);

        // 3. Per-polygon tolerances & smooth weight
        let p_a: Geometry = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (0.0, 10.0),
                (5.0, 10.2),
                (10.0, 10.0),
                (10.0, 0.0),
                (0.0, 0.0),
            ],
        )
        .into();
        let p_b: Geometry = make_poly(
            &gf,
            &[
                (10.0, 0.0),
                (10.0, 10.0),
                (15.0, 10.2),
                (20.0, 10.0),
                (20.0, 0.0),
                (10.0, 0.0),
            ],
        )
        .into();
        let mut simp_tol = CoverageSimplifier::new(&[&p_a, &p_b]);
        simp_tol.set_smooth_weight(0.5).unwrap();
        let res_tol = simp_tol.simplify_with_tolerances(&[0.0, 5.0]).unwrap();
        // p_a has tol 0 -> keeps bump (6 pts); p_b has tol 5 -> removes bump (5 pts)
        assert_eq!(res_tol[0].num_points(), 6);
        assert_eq!(res_tol[1].num_points(), 5);
    }

    // ------------------------------------------------------------------------
    // CoverageCleaner tests
    // ------------------------------------------------------------------------

    #[test]
    fn coverage_cleaner_overlap_merge_strategies_exact_semantics() {
        let gf = GeometryFactory::with_srid(32610);

        // Polygon 0: [0, 10] x [0, 10] (area = 100)
        // Polygon 1: [6, 12] x [2, 8]  (area = 36)
        // Overlap:   [6, 10] x [2, 8]  (area = 24)
        //   - Border with P0's non-overlap part: left (len 6) + top (len 4) + bottom (len 4) = 14!
        //   - Border with P1's non-overlap part: right (len 6) = 6!
        // Total union area = 100 + 36 - 24 = 112.
        let p0: Geometry = make_rect(&gf, 0.0, 0.0, 10.0, 10.0).into();
        let p1: Geometry = make_rect(&gf, 6.0, 2.0, 12.0, 8.0).into();
        let dirty: Geometry = gf.create_geometry_collection(vec![p0, p1]).into();
        assert!(
            !CoverageValidator::validate_collection(&dirty, 0.0)
                .unwrap()
                .0
        );

        // 1. MERGE_LONGEST_BORDER (0): P0 has border 14 > P1 border 6 -> P0 gets overlap (100, 12)
        let c_lb = CoverageCleaner::clean_collection(
            &dirty,
            Some(
                &CoverageCleanParams::new()
                    .with_snapping_distance(0.0)
                    .unwrap()
                    .with_overlap_merge_strategy(OverlapMergeStrategy::MergeLongestBorder),
            ),
        )
        .unwrap();
        assert_eq!(c_lb.srid(), 32610);
        assert!(
            CoverageValidator::validate_collection(&c_lb, 0.0)
                .unwrap()
                .0
        );
        assert!((c_lb.geometry_n(0).unwrap().area() - 100.0).abs() < 1e-9);
        assert!((c_lb.geometry_n(1).unwrap().area() - 12.0).abs() < 1e-9);

        // 2. MERGE_MAX_AREA (1): P0 area 100 > P1 area 36 -> P0 gets overlap (100, 12)
        let c_max = CoverageCleaner::clean_collection(
            &dirty,
            Some(
                &CoverageCleanParams::new()
                    .with_snapping_distance(0.0)
                    .unwrap()
                    .with_overlap_merge_strategy(OverlapMergeStrategy::MergeMaxArea),
            ),
        )
        .unwrap();
        assert!(
            CoverageValidator::validate_collection(&c_max, 0.0)
                .unwrap()
                .0
        );
        assert!((c_max.geometry_n(0).unwrap().area() - 100.0).abs() < 1e-9);
        assert!((c_max.geometry_n(1).unwrap().area() - 12.0).abs() < 1e-9);

        // 3. MERGE_MIN_AREA (2): P1 area 36 < P0 area 100 -> P1 gets overlap (76, 36)
        let c_min = CoverageCleaner::clean_collection(
            &dirty,
            Some(
                &CoverageCleanParams::new()
                    .with_snapping_distance(0.0)
                    .unwrap()
                    .with_overlap_merge_strategy(OverlapMergeStrategy::MergeMinArea),
            ),
        )
        .unwrap();
        assert!(
            CoverageValidator::validate_collection(&c_min, 0.0)
                .unwrap()
                .0
        );
        assert!((c_min.geometry_n(0).unwrap().area() - 76.0).abs() < 1e-9);
        assert!((c_min.geometry_n(1).unwrap().area() - 36.0).abs() < 1e-9);

        // 4. MERGE_MIN_INDEX (3) with reversed order [p1, p0]: index 0 is p1 -> p1 gets overlap (36, 76)
        let dirty_rev: Geometry = gf
            .create_geometry_collection(vec![
                make_rect(&gf, 6.0, 2.0, 12.0, 8.0).into(),
                make_rect(&gf, 0.0, 0.0, 10.0, 10.0).into(),
            ])
            .into();
        let c_idx = CoverageCleaner::clean_collection(
            &dirty_rev,
            Some(
                &CoverageCleanParams::new()
                    .with_snapping_distance(0.0)
                    .unwrap()
                    .with_overlap_merge_strategy(OverlapMergeStrategy::MergeMinIndex),
            ),
        )
        .unwrap();
        assert!(
            CoverageValidator::validate_collection(&c_idx, 0.0)
                .unwrap()
                .0
        );
        assert!((c_idx.geometry_n(0).unwrap().area() - 36.0).abs() < 1e-9);
        assert!((c_idx.geometry_n(1).unwrap().area() - 76.0).abs() < 1e-9);

        // Invalid overlapMergeStrategy returns error
        assert!(OverlapMergeStrategy::from_i32(4).is_err());
        assert!(OverlapMergeStrategy::from_i32(-1).is_err());
    }

    #[test]
    fn coverage_cleaner_gap_merging_snapping_and_collapsed_polygon_empty() {
        let gf = GeometryFactory::new();

        // 1. Enclosed narrow gap (width 0.5, length 10) surrounded by 4 rectangles:
        //    Left [0,10]x[0,10], Right [10.5,20]x[0,10],
        //    Bottom [0,20]x[-5,0], Top [0,20]x[10,15] -> encloses [10,10.5]x[0,10] (MIC diameter = 0.5).
        //    Left and Right each share border length 10; Bottom and Top each share 0.5.
        let p_left: Geometry = make_rect(&gf, 0.0, 0.0, 10.0, 10.0).into();
        let p_right: Geometry = make_rect(&gf, 10.5, 0.0, 20.0, 10.0).into();
        let p_bot: Geometry = make_rect(&gf, 0.0, -5.0, 20.0, 0.0).into();
        let p_top: Geometry = make_rect(&gf, 0.0, 10.0, 20.0, 15.0).into();
        let gapped: Geometry = gf
            .create_geometry_collection(vec![p_left, p_right, p_bot, p_top])
            .into();

        // With gapMaximumWidth = 0.0: gap remains unfilled (total area = 100 + 95 + 100 + 100 = 395)
        let no_gap_fill = CoverageCleaner::clean_collection(
            &gapped,
            Some(
                &CoverageCleanParams::new()
                    .with_snapping_distance(0.0)
                    .unwrap()
                    .with_gap_maximum_width(0.0)
                    .unwrap(),
            ),
        )
        .unwrap();
        assert!((no_gap_fill.area() - 395.0).abs() < 1e-9);

        // With gapMaximumWidth = 1.0: gap (width 0.5 <= 1.0) is merged into Right (longest border 10, matching GEOS 3.15.1)!
        let gap_filled = CoverageCleaner::clean_collection(
            &gapped,
            Some(
                &CoverageCleanParams::new()
                    .with_snapping_distance(0.0)
                    .unwrap()
                    .with_gap_maximum_width(1.0)
                    .unwrap(),
            ),
        )
        .unwrap();
        assert!(
            CoverageValidator::validate_collection(&gap_filled, 1.0)
                .unwrap()
                .0
        );
        assert!((gap_filled.area() - 400.0).abs() < 1e-9);
        assert!((gap_filled.geometry_n(0).unwrap().area() - 100.0).abs() < 1e-9);
        assert!((gap_filled.geometry_n(1).unwrap().area() - 100.0).abs() < 1e-9);

        // 2. Snapping closes tiny 0.02 misalignment between two adjacent squares
        let s0: Geometry = make_rect(&gf, 0.0, 0.0, 10.0, 10.0).into();
        let s1: Geometry = make_rect(&gf, 10.02, 0.0, 20.0, 10.0).into();
        let misaligned: Geometry = gf.create_geometry_collection(vec![s0, s1]).into();
        let snapped = CoverageCleaner::clean_collection(
            &misaligned,
            Some(
                &CoverageCleanParams::new()
                    .with_snapping_distance(0.05)
                    .unwrap(),
            ),
        )
        .unwrap();
        assert!(
            CoverageValidator::validate_collection(&snapped, 0.5)
                .unwrap()
                .0
        );
        let u = CoverageUnion::union_geometry(&snapped).unwrap();
        assert_eq!(u.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((u.area() - 200.0).abs() < 1e-6);

        // 3. Completely subsumed polygon collapses to POLYGON EMPTY (order & count preserved!)
        let big: Geometry = make_rect(&gf, 0.0, 0.0, 10.0, 10.0).into();
        let small: Geometry = make_rect(&gf, 2.0, 2.0, 8.0, 8.0).into();
        let subsumed: Geometry = gf.create_geometry_collection(vec![big, small]).into();
        let cleaned_sub = CoverageCleaner::clean_collection(
            &subsumed,
            Some(
                &CoverageCleanParams::new()
                    .with_snapping_distance(0.0)
                    .unwrap()
                    .with_overlap_merge_strategy(OverlapMergeStrategy::MergeMaxArea),
            ),
        )
        .unwrap();
        assert_eq!(cleaned_sub.num_geometries(), 2);
        assert!((cleaned_sub.geometry_n(0).unwrap().area() - 100.0).abs() < 1e-9);
        assert!(cleaned_sub.geometry_n(1).unwrap().is_empty());
        assert_eq!(
            cleaned_sub.geometry_n(1).unwrap().geometry_type_id(),
            GeometryTypeId::Polygon
        );

        // 4. Empty hole inside polygon is filled when gapMaximumWidth >= hole width;
        //    un-enclosed inlet (U-notch) is NEVER filled!
        let donut: Geometry = make_donut(&gf, [0.0, 0.0, 10.0, 10.0], [4.0, 4.0, 4.6, 8.0]).into();
        let donut_cov: Geometry = gf.create_geometry_collection(vec![donut]).into();
        // Hole is 0.6 x 4.0 -> MIC diameter = 0.6
        let keep_hole = CoverageCleaner::clean_collection(
            &donut_cov,
            Some(
                &CoverageCleanParams::new()
                    .with_gap_maximum_width(0.4)
                    .unwrap(),
            ),
        )
        .unwrap();
        assert!((keep_hole.area() - (100.0 - 2.4)).abs() < 1e-6);
        let fill_hole = CoverageCleaner::clean_collection(
            &donut_cov,
            Some(
                &CoverageCleanParams::new()
                    .with_gap_maximum_width(1.0)
                    .unwrap(),
            ),
        )
        .unwrap();
        assert!((fill_hole.area() - 100.0).abs() < 1e-6);

        // Open U-shaped inlet of width 0.5: NOT enclosed -> NOT filled even with gapMaximumWidth = 2.0
        let inlet: Geometry = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (0.0, 10.0),
                (4.75, 10.0),
                (4.75, 4.0),
                (5.25, 4.0),
                (5.25, 10.0),
                (10.0, 10.0),
                (10.0, 0.0),
                (0.0, 0.0),
            ],
        )
        .into();
        let inlet_cov: Geometry = gf.create_geometry_collection(vec![inlet]).into();
        let inlet_clean = CoverageCleaner::clean_collection(
            &inlet_cov,
            Some(
                &CoverageCleanParams::new()
                    .with_gap_maximum_width(2.0)
                    .unwrap(),
            ),
        )
        .unwrap();
        assert!((inlet_clean.area() - 97.0).abs() < 1e-6);

        // 5. 3-way Venn diagram overlap + default auto-snapping (`params = None`) + bowtie input
        let v0: Geometry = make_rect(&gf, 0.0, 0.0, 6.0, 6.0).into();
        let v1: Geometry = make_rect(&gf, 3.0, 0.0, 9.0, 6.0).into();
        let v2: Geometry = make_rect(&gf, 1.5, 3.0, 7.5, 9.0).into();
        let venn: Geometry = gf.create_geometry_collection(vec![v0, v1, v2]).into();
        let venn_clean = CoverageCleaner::clean_collection(&venn, None).unwrap();
        assert_eq!(venn_clean.num_geometries(), 3);
        assert!(
            CoverageValidator::validate_collection(&venn_clean, 0.0)
                .unwrap()
                .0
        );
        // Union of [0,9]x[0,6] (area 54) + [1.5,7.5]x[6,9] (area 18) = 72
        assert!((venn_clean.area() - 72.0).abs() < 1e-6);

        // Bowtie (self-intersecting) polygon + valid neighbor cleaned via default params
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
        let side: Geometry = make_rect(&gf, 8.0, 0.0, 15.0, 10.0).into();
        let dirty_bowtie: Geometry = gf.create_geometry_collection(vec![bowtie, side]).into();
        let cleaned_bowtie = CoverageCleaner::clean_collection(&dirty_bowtie, None).unwrap();
        assert_eq!(cleaned_bowtie.num_geometries(), 2);
        assert!(
            CoverageValidator::validate_collection(&cleaned_bowtie, 0.0)
                .unwrap()
                .0
        );
    }

    // ------------------------------------------------------------------------
    // CoverageUnion + 400-cell Scaling + Multi-Threaded Determinism
    // ------------------------------------------------------------------------

    #[test]
    fn coverage_400_cell_grid_pipeline_and_multithreaded_determinism() {
        let gf = GeometryFactory::with_srid(4326);
        let grid = build_grid_collection(&gf, 20, 20);

        let run_pipeline = || {
            // 1. Validate 400-cell coverage
            let (valid, inv) = CoverageValidator::validate_collection(&grid, 0.0).unwrap();
            assert!(valid);
            assert_eq!(inv.num_geometries(), 400);

            // 2. Extract edges: 20x20 grid has 4 outer chains (or 80 unit segments merged at degree-3 nodes = 80 exterior + 760 interior = 840 edges)
            let ext = CoverageEdges::get_edges(&grid, CoverageEdgeType::Exterior).unwrap();
            let int = CoverageEdges::get_edges(&grid, CoverageEdgeType::Interior).unwrap();
            let all = CoverageEdges::get_edges(&grid, CoverageEdgeType::All).unwrap();
            assert!((ext.length() - 80.0).abs() < 1e-9);
            assert!((int.length() - 760.0).abs() < 1e-9);
            assert!((all.length() - 840.0).abs() < 1e-9);

            // 3. Simplify VW
            let simp = CoverageSimplifier::simplify_collection(&grid, 0.1, false).unwrap();
            assert_eq!(simp.num_geometries(), 400);
            assert!(
                CoverageValidator::validate_collection(&simp, 0.0)
                    .unwrap()
                    .0
            );

            // 4. CoverageUnion
            let unioned = CoverageUnion::union_geometry(&grid).unwrap();
            assert_eq!(unioned.srid(), 4326);
            assert_eq!(unioned.geometry_type_id(), GeometryTypeId::Polygon);
            assert!((unioned.area() - 400.0).abs() < 1e-9);
            assert!(IsValidOp::check_valid(&unioned).unwrap());

            // 5. CoverageCleaner on a dirty 10x10 overlapping grid (100 cells)
            let mut dirty_cells = Vec::with_capacity(100);
            for ix in 0..10 {
                for iy in 0..10 {
                    let x = ix as f64;
                    let y = iy as f64;
                    dirty_cells.push(make_rect(&gf, x, y, x + 1.1, y + 1.1).into());
                }
            }
            let dirty_grid: Geometry = gf.create_geometry_collection(dirty_cells).into();
            let cleaned = CoverageCleaner::clean_collection(
                &dirty_grid,
                Some(
                    &CoverageCleanParams::new()
                        .with_snapping_distance(0.0)
                        .unwrap(),
                ),
            )
            .unwrap();
            assert_eq!(cleaned.num_geometries(), 100);
            assert!(
                CoverageValidator::validate_collection(&cleaned, 0.0)
                    .unwrap()
                    .0
            );
            let cleaned_union = CoverageUnion::union_geometry(&cleaned).unwrap();
            // [0, 10.1] x [0, 10.1] -> area 102.01
            assert!((cleaned_union.area() - 102.01).abs() < 1e-6);

            (
                all.num_geometries(),
                all.length(),
                unioned.area(),
                cleaned.area(),
                cleaned_union.coordinates(),
            )
        };

        let baseline = run_pipeline();
        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run_pipeline)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }
}
