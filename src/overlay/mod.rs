//! OverlayNG, union operations, geometry snapping, precision reduction, and rectangle/grid intersection for `geos-rs`.

#![forbid(unsafe_code)]

pub mod grid;
pub mod heuristic;
pub mod intersection;
pub mod overlayng;
pub mod precision;
pub mod snap;
pub mod union;
pub mod validate;

pub use grid::{
    fill_values, make_finite, make_infinite, BoundedExtent, BoundedGrid, Cell, Crossing, FloodFill,
    Grid, GridExtent, GridIntersection, InfiniteExtent, InfiniteGrid, Matrix, PerimeterDistance,
    Side, Traversal, TraversalAreas,
};
pub use heuristic::{heuristic_overlay, heuristic_overlay_binary, StructuredCollection};
pub use intersection::{Rectangle, RectangleIntersection, RectanglePosition};
pub use overlayng::coverage_union::CoverageUnion;
pub use overlayng::engine::{OverlayNG, PrecisionReducer};
pub use overlayng::line_builder::LineBuilder;
pub use overlayng::point_builder::{IntersectionPointBuilder, OverlayMixedPoints, OverlayPoints};
pub use overlayng::polygon_builder::{MaximalEdgeRing, OverlayEdgeRing, PolygonBuilder};
pub use overlayng::robust::{
    NGUnionStrategy, OverlayNGRobust, OverlayUnionStrategy, SRUnionStrategy, UnaryUnionNG,
};
pub use overlayng::{
    Edge, EdgeKey, EdgeMerger, EdgeNodingBuilder, EdgeSourceInfo, ElevationModel,
    IndexedPointOnLineLocator, InherentScaleFilter, InputGeometry, LineLimiter, OverlayEdge,
    OverlayEdgeId, OverlayGraph, OverlayLabel, OverlayLabelId, OverlayLabeller, OverlayOpCode,
    OverlayUtil, PrecisionUtil, RingClipper, RobustClipEnvelopeComputer,
};
pub use precision::{
    CommonBits, CommonBitsOp, CommonBitsRemover, EnhancedPrecisionOp, GeometryPrecisionReducer,
    PointwisePrecisionReducerTransformer, PrecisionReducerTransformer,
    SimpleGeometryPrecisionReducer,
};
pub use snap::{GeometrySnapper, LineStringSnapper, SnapOverlayOp};
pub use union::{
    CascadedPolygonUnion, ClassicUnionStrategy, CoverageUnion as SegmentCoverageUnion,
    DisjointSubsetUnion, OverlapUnion, PointGeometryUnion, UnaryUnionOp, UnionStrategy,
};
pub use validate::{FuzzyPointLocator, OffsetPointGenerator, OverlayResultValidator};

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{
        Coordinate, CoordinateSequence, CoordinateXY, Envelope, PrecisionModel, PrecisionModelType,
    };
    use crate::geom::{Geometry, GeometryFactory, GeometryTypeId, Polygon};
    use crate::valid::IsValidOp;

    fn make_square_poly(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Polygon {
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
            CoordinateXY::new(x0, y0),
            CoordinateXY::new(x0, y1),
            CoordinateXY::new(x1, y1),
            CoordinateXY::new(x1, y0),
            CoordinateXY::new(x0, y0),
        ]))
        .unwrap()
    }

    fn make_square(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Geometry {
        make_square_poly(gf, x0, y0, x1, y1).into()
    }

    fn make_donut(gf: &GeometryFactory, outer: [f64; 4], inner: [f64; 4]) -> Geometry {
        let [x0, y0, x1, y1] = outer;
        let [hx0, hy0, hx1, hy1] = inner;
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(x0, y0),
                CoordinateXY::new(x1, y0),
                CoordinateXY::new(x1, y1),
                CoordinateXY::new(x0, y1),
                CoordinateXY::new(x0, y0),
            ]))
            .unwrap();
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(hx0, hy0),
                CoordinateXY::new(hx0, hy1),
                CoordinateXY::new(hx1, hy1),
                CoordinateXY::new(hx1, hy0),
                CoordinateXY::new(hx0, hy0),
            ]))
            .unwrap();
        gf.create_polygon(shell, vec![hole]).unwrap().into()
    }

    #[test]
    fn overlay_boolean_ops_strict_optimized_precision_and_z_interpolation() {
        let gf = GeometryFactory::new();
        let a = make_square(&gf, 0.0, 0.0, 10.0, 10.0);
        let b = make_square(&gf, 5.0, 5.0, 15.0, 15.0);

        let expected_areas = [
            (OverlayOpCode::Intersection, 25.0),
            (OverlayOpCode::Union, 175.0),
            (OverlayOpCode::Difference, 75.0),
            (OverlayOpCode::SymDifference, 150.0),
        ];

        for (op, expected_area) in expected_areas {
            // Optimized vs unoptimized modes produce identical validated results
            let mut ov_opt = OverlayNG::new(&a, Some(&b), op);
            ov_opt.set_optimized(true);
            let res_opt = ov_opt.get_result().unwrap();

            let mut ov_no_opt = OverlayNG::new(&a, Some(&b), op);
            ov_no_opt.set_optimized(false);
            let res_no_opt = ov_no_opt.get_result().unwrap();

            assert!((res_opt.area() - expected_area).abs() < 1e-10);
            assert!((res_no_opt.area() - expected_area).abs() < 1e-10);
            assert!(IsValidOp::check_valid(&res_opt).unwrap());
            assert!(OverlayResultValidator::validate(&a, &b, op, &res_opt).unwrap());

            // OverlayNGRobust and HeuristicOverlay agree
            let res_robust = OverlayNGRobust::overlay(&a, &b, op).unwrap();
            let res_heur = heuristic_overlay(Some(&a), Some(&b), op).unwrap().unwrap();
            assert!((res_robust.area() - expected_area).abs() < 1e-10);
            assert!((res_heur.area() - expected_area).abs() < 1e-10);
        }

        // Strict vs non-strict mode on mixed-dimension intersection (area overlap + boundary touch)
        let mp_b: Geometry = gf
            .create_multi_polygon(vec![
                make_square_poly(&gf, 5.0, 5.0, 15.0, 15.0),
                make_square_poly(&gf, 10.0, 0.0, 15.0, 4.0),
            ])
            .into();

        let mut ov_non_strict = OverlayNG::new(&a, Some(&mp_b), OverlayOpCode::Intersection);
        ov_non_strict.set_strict_mode(false);
        let non_strict_res = ov_non_strict.get_result().unwrap();
        assert_eq!(
            non_strict_res.geometry_type_id(),
            GeometryTypeId::GeometryCollection
        );
        assert!((non_strict_res.area() - 25.0).abs() < 1e-10);

        let mut ov_strict = OverlayNG::new(&a, Some(&mp_b), OverlayOpCode::Intersection);
        ov_strict.set_strict_mode(true);
        let strict_res = ov_strict.get_result().unwrap();
        assert_eq!(strict_res.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((strict_res.area() - 25.0).abs() < 1e-10);

        // Floating-single precision model
        let pm_single = PrecisionModel::floating_single();
        let inter_single =
            OverlayNG::overlay_with_pm(&a, &b, OverlayOpCode::Intersection, Some(&pm_single))
                .unwrap();
        assert!((inter_single.area() - 25.0).abs() < 1e-5);

        // Z interpolation via ElevationModel on 3D polygons
        let poly_z: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xyz(&[
                Coordinate::new_xyz(0.0, 0.0, 10.0),
                Coordinate::new_xyz(10.0, 0.0, 10.0),
                Coordinate::new_xyz(10.0, 10.0, 20.0),
                Coordinate::new_xyz(0.0, 10.0, 20.0),
                Coordinate::new_xyz(0.0, 0.0, 10.0),
            ]))
            .unwrap()
            .into();
        let inter_z = OverlayNG::overlay(&poly_z, &b, OverlayOpCode::Intersection).unwrap();
        assert!(inter_z.has_z());
        assert!((inter_z.area() - 25.0).abs() < 1e-10);
        let z_coords = inter_z.coordinates();
        for i in 0..z_coords.len() {
            let z = z_coords.get_z(i);
            assert!(z.is_finite() && (10.0..=20.0).contains(&z));
        }
    }

    #[test]
    fn snap_rounding_fixed_precision_and_geometry_snapper() {
        let gf = GeometryFactory::new();
        let pm_fixed = PrecisionModel::fixed(1.0);

        // Polygons with fractional coordinates rounded to integer grid via snap-rounding
        let a = make_square(&gf, 0.12, 0.18, 10.22, 10.14);
        let b = make_square(&gf, 4.88, 5.11, 14.92, 15.09);

        let inter_sr =
            OverlayNG::overlay_with_pm(&a, &b, OverlayOpCode::Intersection, Some(&pm_fixed))
                .unwrap();
        assert!(IsValidOp::check_valid(&inter_sr).unwrap());
        assert!((inter_sr.area() - 25.0).abs() < 1e-10);
        let seq = inter_sr.coordinates();
        for i in 0..seq.len() {
            let c = seq.get_xy(i);
            assert_eq!(c.x, c.x.round());
            assert_eq!(c.y, c.y.round());
        }

        let union_sr =
            OverlayNG::overlay_with_pm(&a, &b, OverlayOpCode::Union, Some(&pm_fixed)).unwrap();
        let diff_sr =
            OverlayNG::overlay_with_pm(&a, &b, OverlayOpCode::Difference, Some(&pm_fixed)).unwrap();
        let sym_sr =
            OverlayNG::overlay_with_pm(&a, &b, OverlayOpCode::SymDifference, Some(&pm_fixed))
                .unwrap();
        assert!((union_sr.area() - 175.0).abs() < 1e-10);
        assert!((diff_sr.area() - 75.0).abs() < 1e-10);
        assert!((sym_sr.area() - 150.0).abs() < 1e-10);

        // UnaryUnionNG with fixed precision snap-rounds overlapping inputs cleanly
        let mp: Geometry = gf
            .create_multi_polygon(vec![
                make_square_poly(&gf, 0.1, 0.1, 5.1, 5.1),
                make_square_poly(&gf, 4.9, 0.1, 10.1, 5.1),
            ])
            .into();
        let unary_sr = UnaryUnionNG::union_with_pm(&mp, &pm_fixed).unwrap();
        assert!(IsValidOp::check_valid(&unary_sr).unwrap());
        assert!((unary_sr.area() - 50.0).abs() < 1e-10);

        // GeometrySnapper + SnapOverlayOp + CommonBitsOp + EnhancedPrecisionOp on large-offset geometries
        let far_a = make_square(&gf, 10_000_000.0, 20_000_000.0, 10_000_010.0, 20_000_010.0);
        let far_b = make_square(&gf, 10_000_005.0, 20_000_005.0, 10_000_015.0, 20_000_015.0);

        let (snapped_a, snapped_b) = GeometrySnapper::snap(&far_a, &far_b, 0.01).unwrap();
        assert!((snapped_a.area() - 100.0).abs() < 1e-9);
        assert!((snapped_b.area() - 100.0).abs() < 1e-9);

        let snap_inter = SnapOverlayOp::intersection(&far_a, &far_b).unwrap();
        assert!((snap_inter.area() - 25.0).abs() < 1e-9);

        let mut cbo = CommonBitsOp::new();
        let cb_union = cbo.union(&far_a, &far_b).unwrap();
        assert!((cb_union.area() - 175.0).abs() < 1e-9);

        let ep_diff = EnhancedPrecisionOp::difference(&far_a, &far_b).unwrap();
        assert!((ep_diff.area() - 75.0).abs() < 1e-9);
    }

    #[test]
    fn precision_reduction_modes_and_validity() {
        let gf = GeometryFactory::new();
        let pm = PrecisionModel::fixed(1.0);

        // Sliver-tipped polygon that would self-intersect under naive rounding
        let pinched: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(5.1, 10.0),
                CoordinateXY::new(5.05, 0.2),
                CoordinateXY::new(4.95, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();

        // GeometryPrecisionReducer repairs polygonal topology via snap-rounding
        let mut reducer = GeometryPrecisionReducer::new(&pm);
        reducer.set_change_precision_model(true);
        let reduced = reducer.reduce(&pinched).unwrap();
        assert!(IsValidOp::check_valid(&reduced).unwrap());
        assert_eq!(
            reduced.precision_model().model_type(),
            PrecisionModelType::Fixed
        );
        assert_eq!(reduced.precision_model().scale(), 1.0);

        // OverlayNG PrecisionReducer directly
        let ng_reduced = PrecisionReducer::reduce_precision(&pinched, &pm, true).unwrap();
        assert!(IsValidOp::check_valid(&ng_reduced).unwrap());
        assert!((ng_reduced.area() - reduced.area()).abs() < 1e-10);

        // Short line segment collapsing under fixed scale=1.0
        let tiny_line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.1, 2.1),
                CoordinateXY::new(1.2, 2.2),
            ]))
            .unwrap()
            .into();

        let removed = GeometryPrecisionReducer::reduce_geom(&tiny_line, &pm).unwrap();
        assert!(removed.is_empty());

        let kept = GeometryPrecisionReducer::reduce_keep_collapsed(&tiny_line, &pm).unwrap();
        assert!(!kept.is_empty());
        assert_eq!(kept.num_points(), 2);

        let pointwise = GeometryPrecisionReducer::reduce_pointwise(&tiny_line, &pm).unwrap();
        assert_eq!(pointwise.num_points(), 2);
        assert_eq!(
            pointwise.coordinates().get_xy(0),
            CoordinateXY::new(1.0, 2.0)
        );

        let simple_reducer = SimpleGeometryPrecisionReducer::new(&pm);
        let simple_out = simple_reducer.reduce(&tiny_line).unwrap();
        assert!(simple_out.is_empty());
    }

    #[test]
    fn rectangle_clip_matches_overlay_and_handles_holes_lines_points_and_z() {
        let gf = GeometryFactory::new();
        let rect = Rectangle::new(2.0, 2.0, 12.0, 12.0).unwrap();
        assert!(Rectangle::new(5.0, 0.0, 5.0, 10.0).is_err());

        let rect_poly: Geometry = rect.to_polygon(&gf).unwrap().into();

        // Polygon with hole partially overlapping rectangle
        let donut = make_donut(&gf, [0.0, 0.0, 15.0, 15.0], [4.0, 4.0, 8.0, 8.0]);
        let clipped_donut = RectangleIntersection::clip(&donut, &rect).unwrap();
        let overlay_donut =
            OverlayNG::overlay(&donut, &rect_poly, OverlayOpCode::Intersection).unwrap();
        assert!(IsValidOp::check_valid(&clipped_donut).unwrap());
        assert!((clipped_donut.area() - overlay_donut.area()).abs() < 1e-10);
        // 10x10 clip rectangle minus 4x4 hole = 84
        assert!((clipped_donut.area() - 84.0).abs() < 1e-10);

        // Clip boundary: intact interior hole becomes a Polygon (area 16.0);
        // partially overlapping square becomes a LineString (area 0.0, length 16.0)
        let clipped_donut_bnd = RectangleIntersection::clip_boundary(&donut, &rect).unwrap();
        assert_eq!(
            clipped_donut_bnd.geometry_type_id(),
            GeometryTypeId::Polygon
        );
        assert!((clipped_donut_bnd.area() - 16.0).abs() < 1e-10);

        let sq = make_square(&gf, 0.0, 0.0, 10.0, 10.0);
        let clipped_sq_bnd = RectangleIntersection::clip_boundary(&sq, &rect).unwrap();
        assert_eq!(
            clipped_sq_bnd.geometry_type_id(),
            GeometryTypeId::LineString
        );
        assert_eq!(clipped_sq_bnd.area(), 0.0);
        assert!((clipped_sq_bnd.length() - 16.0).abs() < 1e-10);

        // Line clipping across rectangle
        let diag: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(14.0, 14.0),
            ]))
            .unwrap()
            .into();
        let clipped_line = RectangleIntersection::clip(&diag, &rect).unwrap();
        assert!((clipped_line.length() - (10.0_f64.hypot(10.0))).abs() < 1e-10);

        // Point clipping (strictly inside kept, outside dropped)
        let mp: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(5.0, 5.0)),
                gf.create_point_xy(CoordinateXY::new(25.0, 25.0)),
            ])
            .into();
        let clipped_pts = RectangleIntersection::clip(&mp, &rect).unwrap();
        assert_eq!(clipped_pts.num_geometries(), 1);

        // 3D polygon partially overlapping rectangle interpolates finite Z via ElevationModel
        let poly_z: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xyz(&[
                Coordinate::new_xyz(0.0, 0.0, 5.0),
                Coordinate::new_xyz(10.0, 0.0, 5.0),
                Coordinate::new_xyz(10.0, 10.0, 25.0),
                Coordinate::new_xyz(0.0, 10.0, 25.0),
                Coordinate::new_xyz(0.0, 0.0, 5.0),
            ]))
            .unwrap()
            .into();
        let clipped_z = RectangleIntersection::clip(&poly_z, &rect).unwrap();
        assert!(clipped_z.has_z());
        assert!((clipped_z.area() - 64.0).abs() < 1e-10);
        let z_seq = clipped_z.coordinates();
        for i in 0..z_seq.len() {
            let z = z_seq.get_z(i);
            assert!(z.is_finite() && (5.0..=25.0).contains(&z));
        }
    }

    #[test]
    fn union_family_consistency_across_algorithms() {
        let gf = GeometryFactory::new();

        // Two disjoint clusters of overlapping polygons
        let polys = vec![
            make_square_poly(&gf, 0.0, 0.0, 6.0, 6.0),
            make_square_poly(&gf, 4.0, 0.0, 10.0, 6.0),
            make_square_poly(&gf, 50.0, 50.0, 56.0, 56.0),
            make_square_poly(&gf, 54.0, 50.0, 60.0, 56.0),
        ];
        let mp: Geometry = gf.create_multi_polygon(polys).into();
        // Each cluster is 10x6 = 60, total = 120
        let expected_area = 120.0;

        let u_cascaded = CascadedPolygonUnion::union_multi_polygon(mp.as_multi_polygon().unwrap())
            .unwrap()
            .unwrap();
        let u_unary = UnaryUnionOp::union_geometry(&mp).unwrap();
        let u_disjoint = DisjointSubsetUnion::union(&mp).unwrap();
        let u_ng_robust = OverlayNGRobust::unary_union(&mp).unwrap();
        let u_ng_float = UnaryUnionNG::union_with_pm(&mp, &PrecisionModel::floating()).unwrap();

        for (label, g) in [
            ("CascadedPolygonUnion", &u_cascaded),
            ("UnaryUnionOp", &u_unary),
            ("DisjointSubsetUnion", &u_disjoint),
            ("OverlayNGRobust::unary_union", &u_ng_robust),
            ("UnaryUnionNG", &u_ng_float),
        ] {
            assert!(
                (g.area() - expected_area).abs() < 1e-10,
                "{label} area mismatch: {}",
                g.area()
            );
            assert!(IsValidOp::check_valid(g).unwrap(), "{label} invalid");
            assert_eq!(g.num_geometries(), 2, "{label} component count mismatch");
        }

        // OverlapUnion on two MultiPolygons with one overlapping pair and one disjoint pair
        let mp_a: Geometry = gf
            .create_multi_polygon(vec![
                make_square_poly(&gf, 0.0, 0.0, 10.0, 10.0),
                make_square_poly(&gf, 100.0, 100.0, 110.0, 110.0),
            ])
            .into();
        let mp_b: Geometry = gf
            .create_multi_polygon(vec![
                make_square_poly(&gf, 5.0, 0.0, 15.0, 10.0),
                make_square_poly(&gf, 200.0, 200.0, 210.0, 210.0),
            ])
            .into();
        let overlap_res = OverlapUnion::union(&mp_a, &mp_b).unwrap();
        assert!(IsValidOp::check_valid(&overlap_res).unwrap());
        assert!((overlap_res.area() - 350.0).abs() < 1e-10);
    }

    #[test]
    fn grid_400_cell_scaling_subdivide_fractions_unions_and_determinism() {
        let gf = GeometryFactory::new();

        // 1. 20x20 = 400-cell bounded grid over [0, 20] x [0, 20]
        let grid = BoundedGrid::new(Envelope::from_xy(0.0, 20.0, 0.0, 20.0), 1.0, 1.0).unwrap();
        assert_eq!(grid.num_rows(), 20);
        assert_eq!(grid.num_cols(), 20);
        assert_eq!(grid.size(), 400);

        // Donut polygon extending slightly past the grid on the right (x up to 22)
        // Inside grid [0,20]x[0,20]: [1.5, 20.0] x [1.5, 18.5] minus hole [6.25, 13.75]^2
        let donut = make_donut(&gf, [1.5, 1.5, 22.0, 18.5], [6.25, 6.25, 13.75, 13.75]);
        let expected_inside_area = (20.0 - 1.5) * (18.5 - 1.5) - (7.5 * 7.5);
        let expected_total_area = (22.0 - 1.5) * (18.5 - 1.5) - (7.5 * 7.5);

        // 1a. GridIntersection::get_intersection_fractions across 400 cells
        let fractions = GridIntersection::get_intersection_fractions(&grid, &donut).unwrap();
        assert_eq!(fractions.num_rows(), 20);
        assert_eq!(fractions.num_cols(), 20);
        let area_from_fractions: f64 = fractions.data().iter().map(|&f| f64::from(f)).sum();
        assert!(
            (area_from_fractions - expected_inside_area).abs() < 1e-3,
            "fractions sum {area_from_fractions} != {expected_inside_area}"
        );

        // 1b. GridIntersection::subdivide_polygon without and with exterior
        let sub_inner = GridIntersection::subdivide_polygon(&grid, &donut, false).unwrap();
        assert!((sub_inner.area() - expected_inside_area).abs() < 1e-9);
        assert!(sub_inner.num_geometries() > 200);
        for i in 0..sub_inner.num_geometries() {
            let cell_geom = sub_inner.geometry_n(i).unwrap().to_owned_geometry();
            assert!(IsValidOp::check_valid(&cell_geom).unwrap());
        }
        // Recombining the properly noded subdivision via CoverageUnion recovers exact area
        let recombined = CoverageUnion::geom_union(&sub_inner).unwrap();
        assert!((recombined.area() - expected_inside_area).abs() < 1e-9);
        assert!(IsValidOp::check_valid(&recombined).unwrap());

        let sub_with_ext = GridIntersection::subdivide_polygon(&grid, &donut, true).unwrap();
        assert!((sub_with_ext.area() - expected_total_area).abs() < 1e-9);

        // 1c. Linear grid intersection fractions across 400 cells
        let diag: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(20.0, 20.0),
            ]))
            .unwrap()
            .into();
        let line_lengths = GridIntersection::get_intersection_fractions(&grid, &diag).unwrap();
        let total_len: f64 = line_lengths.data().iter().map(|&v| f64::from(v)).sum();
        assert!((total_len - 20.0_f64.hypot(20.0)).abs() < 1e-4);

        // 2. 400-cell polygonal grid union scaling & multi-threaded determinism
        let run_400_cell_pipeline = || -> (f64, f64, f64, usize) {
            let gf = GeometryFactory::new();
            let mut cells = Vec::with_capacity(400);
            for ix in 0..20 {
                for iy in 0..20 {
                    let x = ix as f64;
                    let y = iy as f64;
                    cells.push(make_square_poly(&gf, x, y, x + 1.0, y + 1.0));
                }
            }
            let mp: Geometry = gf.create_multi_polygon(cells).into();

            let cov_ng = CoverageUnion::geom_union(&mp).unwrap();
            let cov_seg = SegmentCoverageUnion::union(&mp).unwrap();
            let cascaded =
                CascadedPolygonUnion::union_multi_polygon(mp.as_multi_polygon().unwrap())
                    .unwrap()
                    .unwrap();

            assert_eq!(cov_ng.geometry_type_id(), GeometryTypeId::Polygon);
            assert_eq!(cov_seg.geometry_type_id(), GeometryTypeId::Polygon);
            assert_eq!(cascaded.geometry_type_id(), GeometryTypeId::Polygon);

            (
                cov_ng.area(),
                cov_seg.area(),
                cascaded.area(),
                cascaded.num_points(),
            )
        };

        let baseline = run_400_cell_pipeline();
        assert!((baseline.0 - 400.0).abs() < 1e-10);
        assert!((baseline.1 - 400.0).abs() < 1e-10);
        assert!((baseline.2 - 400.0).abs() < 1e-10);

        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run_400_cell_pipeline)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }
}
