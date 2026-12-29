//! Arena-indexed `QuadEdgeSubdivision`, incremental Delaunay triangulation,
//! Voronoi diagrams, triangle meshes, polygon ear-clipping, and Constrained
//! Delaunay Triangulation (CDT) matching GEOS 3.15.1 for `geos-rs`.

#![forbid(unsafe_code)]

pub mod delaunay;
pub mod incremental;
pub mod polygon;
pub mod quadedge;
pub mod tri;
pub mod voronoi;

pub use delaunay::DelaunayTriangulationBuilder;
pub use incremental::IncrementalDelaunayTriangulator;
pub use polygon::{
    ConstrainedDelaunayTriangulator, PolygonEarClipper, PolygonHoleJoiner, PolygonNoder,
    PolygonTriangulator, TriDelaunayImprover,
};
pub use quadedge::{
    FnTriangleVisitor, LastFoundQuadEdgeLocator, QuadEdge, QuadEdgeArena, QuadEdgeId,
    QuadEdgeLocator, QuadEdgeQuartet, QuadEdgeSubdivision, TriangleVisitor, Vertex,
    VertexClassification, VoronoiCell, EDGE_COINCIDENCE_TOL_FACTOR, FRAME_SIZE_FACTOR,
};
pub use tri::{Tri, TriEdge, TriId, TriIndex, TriLike, TriList, TriangulationBuilder};
pub use voronoi::VoronoiDiagramBuilder;

#[cfg(test)]
mod tests {
    use std::collections::HashSet;
    use std::sync::Arc;

    use crate::algorithm::{ConvexHull, PointLocation};
    use crate::core::constants::MATH_PI;
    use crate::core::{
        Coord, CoordKey2D, Coordinate, CoordinateLessThan, CoordinateSequence, CoordinateXY,
        Envelope, Location, Orientation, TrianglePredicate,
    };
    use crate::geom::{Geometry, GeometryFactory, LinearRing, Polygon};

    use super::*;

    /// Generates `count` deterministic pseudo-random 2D points in `[0, scale) x [0, scale)`.
    fn generate_point_cloud(count: usize, seed_init: u64, scale: f64) -> CoordinateSequence {
        let mut state = seed_init;
        let mut next_f64 = || -> f64 {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            ((state >> 11) as f64) * (1.0 / ((1u64 << 53) as f64)) * scale
        };

        let mut seq = CoordinateSequence::xy(0);
        seq.reserve(count);
        for _ in 0..count {
            seq.push(CoordinateXY::new(next_f64(), next_f64()));
        }
        seq
    }

    fn make_ring(gf: &GeometryFactory, pts: &[CoordinateXY]) -> LinearRing {
        gf.create_linear_ring(CoordinateSequence::from_xy(pts))
            .unwrap()
    }

    /// Builds a non-convex multi-hole polygon with `n_shell` shell vertices and
    /// `hole_centers.len()` circular holes of `n_per_hole` vertices each.
    fn make_star_polygon_with_holes(
        gf: &GeometryFactory,
        n_shell: usize,
        n_per_hole: usize,
    ) -> Polygon {
        let mut shell_coords = Vec::with_capacity(n_shell + 1);
        for i in 0..n_shell {
            let theta = 2.0 * MATH_PI * (i as f64) / (n_shell as f64);
            let r = 120.0 + 22.0 * (9.0 * theta).sin() + 8.0 * (5.0 * theta).cos();
            shell_coords.push(CoordinateXY::new(r * theta.cos(), r * theta.sin()));
        }
        shell_coords.push(shell_coords[0]);
        let shell = make_ring(gf, &shell_coords);

        let hole_centers = [
            (-50.0, 0.0),
            (50.0, 0.0),
            (0.0, 50.0),
            (0.0, -50.0),
            (0.0, 0.0),
        ];
        let mut holes = Vec::with_capacity(hole_centers.len());
        for &(cx, cy) in &hole_centers {
            let mut hc = Vec::with_capacity(n_per_hole + 1);
            for j in 0..n_per_hole {
                let theta = -2.0 * MATH_PI * (j as f64) / (n_per_hole as f64);
                let r = 13.0 + 1.5 * (3.0 * theta).cos();
                hc.push(CoordinateXY::new(
                    cx + r * theta.cos(),
                    cy + r * theta.sin(),
                ));
            }
            hc.push(hc[0]);
            holes.push(make_ring(gf, &hc));
        }

        gf.create_polygon(shell, holes).unwrap()
    }

    fn canonical_edge_key(a: CoordinateXY, b: CoordinateXY) -> (CoordKey2D, CoordKey2D) {
        if CoordinateLessThan::total_cmp(&a, &b) == std::cmp::Ordering::Greater {
            (b.key_2d(), a.key_2d())
        } else {
            (a.key_2d(), b.key_2d())
        }
    }

    fn assert_tri_list_is_locally_delaunay(tris: &TriList<Tri>) {
        tris.validate().unwrap();
        for (id, tri) in tris.iter() {
            for edge_idx in 0..3 {
                let Some(adj_id) = tri.get_adjacent(edge_idx) else {
                    continue;
                };
                let adj = tris.get(adj_id);
                let adj_idx = adj.get_index_of_tri(id).unwrap();
                let a0 = tri.get_coordinate(edge_idx);
                let a1 = tri.get_coordinate(Tri::next(edge_idx));
                let o0 = tri.get_coordinate(Tri::opp_vertex(edge_idx));
                let o1 = adj.get_coordinate(Tri::opp_vertex(adj_idx));

                let dir0 = Orientation::index(&o0, &a0, &o1);
                let dir1 = Orientation::index(&o1, &a1, &o0);
                if dir0 == dir1 {
                    assert_ne!(
                        TrianglePredicate::is_in_circle_robust(&a0, &o0, &a1, &o1),
                        Location::Interior,
                        "non-Delaunay interior edge between {id} and {adj_id}"
                    );
                }
            }
        }
    }

    #[test]
    fn crate_root_exports_smoke_and_duality() {
        let gf = GeometryFactory::new();

        // 1. QuadEdgeSubdivision + IncrementalDelaunayTriangulator + FnTriangleVisitor
        let sites = [
            Vertex::new(0.0, 0.0),
            Vertex::new(10.0, 0.0),
            Vertex::new(10.0, 10.0),
            Vertex::new(0.0, 10.0),
            Vertex::new(5.0, 5.0),
        ];
        let env = Envelope::from_xy(0.0, 10.0, 0.0, 10.0);
        let mut subdiv = QuadEdgeSubdivision::new(&env, 0.0).unwrap();
        const _: () = {
            assert!(FRAME_SIZE_FACTOR > 0.0);
            assert!(EDGE_COINCIDENCE_TOL_FACTOR > 0.0);
        };
        subdiv.set_locator(Box::new(LastFoundQuadEdgeLocator::new()));
        {
            let mut inc = IncrementalDelaunayTriangulator::new(&mut subdiv);
            inc.insert_sites(&sites).unwrap();
        }
        let mut visited_tris = 0usize;
        subdiv.visit_triangles(
            &mut FnTriangleVisitor::new(|_arena: &mut QuadEdgeArena, _edges: [QuadEdgeId; 3]| {
                visited_tris += 1;
            }),
            false,
        );
        assert_eq!(visited_tris, 4);

        // 2. DelaunayTriangulationBuilder & VoronoiDiagramBuilder duality
        let site_seq = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(10.0, 10.0),
            CoordinateXY::new(0.0, 10.0),
            CoordinateXY::new(5.0, 5.0),
        ]);
        let mut dtb = DelaunayTriangulationBuilder::new();
        dtb.set_sites_coords(&site_seq);
        let dt_tris = dtb.get_triangles(&gf).unwrap();
        let dt_edges = dtb.get_edges(&gf).unwrap();
        assert_eq!(dt_tris.num_geometries(), 4);
        assert_eq!(dt_edges.num_geometries(), 8);

        let mut vdb = VoronoiDiagramBuilder::new();
        vdb.set_sites_coords(&site_seq);
        vdb.set_ordered(true);
        let vor_cells = vdb.get_diagram(&gf).unwrap();
        let vor_edges = vdb.get_diagram_edges(&gf).unwrap();
        assert_eq!(vor_cells.num_geometries(), 5);
        assert_eq!(vor_edges.num_geometries(), 8);
        assert!((vor_cells.area() - vdb.diagram_envelope().area()).abs() < 1e-8);

        // 3. Tri / TriEdge / TriList / TriangulationBuilder / TriDelaunayImprover
        let mut tri_list = TriList::<Tri>::new();
        let t0 = tri_list.add(
            Coordinate::new(0.0, 5.0),
            Coordinate::new(5.0, 6.0),
            Coordinate::new(10.0, 5.0),
        );
        let t1 = tri_list.add(
            Coordinate::new(10.0, 5.0),
            Coordinate::new(5.0, 4.0),
            Coordinate::new(0.0, 5.0),
        );
        assert_eq!(
            TriEdge::new(Coordinate::new(0.0, 5.0), Coordinate::new(10.0, 5.0)),
            TriEdge::new(Coordinate::new(10.0, 5.0), Coordinate::new(0.0, 5.0))
        );
        TriangulationBuilder::build(&mut tri_list).unwrap();
        TriDelaunayImprover::improve(&mut tri_list).unwrap();
        assert_tri_list_is_locally_delaunay(&tri_list);
        assert!(tri_list.get(t0).is_adjacent(t1));

        // 4. PolygonNoder, PolygonHoleJoiner, PolygonEarClipper, PolygonTriangulator, CDT
        let poly = make_star_polygon_with_holes(&gf, 24, 8);
        let poly_geom: Geometry = poly.clone().into();
        let joined = PolygonHoleJoiner::join(&poly).unwrap();
        let mut ear_tris = TriList::<Tri>::new();
        PolygonEarClipper::triangulate(&joined, &mut ear_tris).unwrap();
        assert!((ear_tris.area() - poly.area()).abs() < 1e-9);

        let fast_tri = PolygonTriangulator::triangulate(&poly_geom).unwrap();
        let cdt_tri = ConstrainedDelaunayTriangulator::triangulate(&poly_geom).unwrap();
        assert_eq!(fast_tri.num_geometries(), cdt_tri.num_geometries());
        assert!((fast_tri.area() - poly.area()).abs() < 1e-9);
        assert!((cdt_tri.area() - poly.area()).abs() < 1e-9);

        // Smoke-check PolygonNoder directly on shell + holes
        let noded_shell = Arc::new(poly.exterior_ring().coordinates_ro().clone());
        let noded_holes: Vec<Arc<CoordinateSequence>> = poly
            .interior_rings()
            .iter()
            .map(|r| Arc::new(r.coordinates_ro().clone()))
            .collect();
        let mut noder = PolygonNoder::new(noded_shell, noded_holes);
        noder.node().unwrap();
        assert!(noder.get_noded_shell().len() >= 25);
    }

    #[test]
    fn stress_1500_point_delaunay_triangulation_euler_hull_area_and_tolerance() {
        const N: usize = 1_500;
        let gf = GeometryFactory::new();
        let seq = generate_point_cloud(N, 0xA1B2_C3D4_E5F6_0718, 1000.0);

        let unique = DelaunayTriangulationBuilder::unique(&seq);
        assert_eq!(unique.len(), N);

        let mut builder = DelaunayTriangulationBuilder::new();
        builder.set_sites_coords(&seq);
        let tris = builder.get_triangles(&gf).unwrap();
        let edges = builder.get_edges(&gf).unwrap();

        let v = unique.len();
        let f = tris.num_geometries();
        let e = edges.num_geometries();

        // Planar triangulation Euler formula: V - E + F = 1
        assert_eq!(
            v + f,
            e + 1,
            "Euler invariant failed for 1,500-point Delaunay: V={v}, E={e}, F={f}"
        );
        assert!(f >= 2_900, "unexpectedly few triangles: {f}");

        // Total area of Delaunay triangles must match the convex hull area of the sites
        let mp: Geometry = gf
            .create_multi_point(unique.iter_xy().map(|c| gf.create_point_xy(c)).collect())
            .into();
        let hull = ConvexHull::compute(&mp).unwrap();
        let hull_area = hull.area();
        let tri_area = tris.area();
        assert!(
            (tri_area - hull_area).abs() / hull_area < 1e-11,
            "Delaunay area {tri_area} differs from convex hull area {hull_area}"
        );

        // Verify Delaunay empty-circumcircle property across 40 strided triangles
        let pts = unique.to_vec_xy();
        let step = (f / 40).max(1);
        for idx in (0..f).step_by(step) {
            let poly = tris.geometry_n(idx).unwrap().as_polygon().unwrap();
            let ring = poly.exterior_ring().coordinates_ro();
            let a = ring.get_xy(0);
            let b = ring.get_xy(1);
            let c = ring.get_xy(2);
            for p in &pts {
                if p.equals_2d(&a) || p.equals_2d(&b) || p.equals_2d(&c) {
                    continue;
                }
                assert_ne!(
                    TrianglePredicate::is_in_circle_robust(&a, &b, &c, p),
                    Location::Interior,
                    "site {p} strictly inside circumcircle of triangle {idx}"
                );
            }
        }

        // Verify snapping tolerance collapses injected near-duplicates while preserving Euler's formula
        let mut xyz_pts = Vec::with_capacity(N + 100);
        for (i, c) in unique.iter_xy().enumerate() {
            xyz_pts.push(Coordinate::new_xyz(c.x, c.y, i as f64 * 0.25));
            if i % 15 == 0 {
                xyz_pts.push(Coordinate::new_xyz(c.x + 1e-3, c.y - 1e-3, i as f64 * 0.25));
            }
        }
        let with_near_dups = CoordinateSequence::from_xyz_explicit(&xyz_pts);
        assert_eq!(with_near_dups.len(), N + 100);

        let mut tol_builder = DelaunayTriangulationBuilder::new();
        tol_builder.set_sites_coords(&with_near_dups);
        tol_builder.set_tolerance(0.05);
        let tol_tris = tol_builder.get_triangles(&gf).unwrap();
        let tol_edges = tol_builder.get_edges(&gf).unwrap();
        assert!(tol_tris.has_z());
        assert!(tol_edges.has_z());

        let mut tol_verts = HashSet::new();
        for ls in tol_edges.geometries() {
            let cs = ls.coordinates_ro();
            tol_verts.insert(cs.get_xy(0).key_2d());
            tol_verts.insert(cs.get_xy(cs.len() - 1).key_2d());
        }
        assert!(
            tol_verts.len() < with_near_dups.len(),
            "tolerance snapping should collapse near-duplicates: got {} vertices from {} inputs",
            tol_verts.len(),
            with_near_dups.len()
        );
        assert_eq!(
            tol_verts.len() + tol_tris.num_geometries(),
            tol_edges.num_geometries() + 1,
            "Euler invariant failed for tolerance-snapped triangulation"
        );
    }

    #[test]
    fn stress_1500_point_voronoi_cells_edges_clip_and_preserve_order() {
        const N: usize = 1_500;
        let gf = GeometryFactory::new();
        let seq = generate_point_cloud(N, 0x0F1E_2D3C_4B5A_6978, 1000.0);

        // 1. Ordered Voronoi diagram (preserveOrder = true) + edges
        let mut builder = VoronoiDiagramBuilder::new();
        builder.set_sites_coords(&seq);
        builder.set_ordered(true);

        let diag = builder.get_diagram(&gf).unwrap();
        assert_eq!(diag.num_geometries(), N);

        let env = *builder.diagram_envelope();
        let env_area = env.area();
        let cell_area_sum = diag.area();
        assert!(
            (cell_area_sum - env_area).abs() / env_area < 1e-11,
            "Voronoi cell area {cell_area_sum} != envelope area {env_area}"
        );

        // Verify preserveOrder: every cell i contains input site i
        for i in (0..N).step_by(7) {
            let site = seq.get_xy(i);
            let poly = diag.geometry_n(i).unwrap().as_polygon().unwrap();
            let loc = PointLocation::locate_in_ring(&site, poly.exterior_ring().coordinates_ro());
            assert_eq!(
                loc,
                Location::Interior,
                "ordered Voronoi cell {i} does not contain site {site}"
            );
        }

        // Verify Voronoi diagram edges: clipped to diagram_envelope and free of duplicate segments
        let edges = builder.get_diagram_edges(&gf).unwrap();
        assert!(
            edges.num_geometries() > 2_500,
            "expected > 2,500 Voronoi edges, got {}",
            edges.num_geometries()
        );
        let mut seen_segments = HashSet::new();
        for ls in edges.geometries() {
            let cs = ls.coordinates_ro();
            for (p0, p1) in cs.segments::<CoordinateXY>() {
                assert!(env.contains_coord(&p0), "edge endpoint {p0} outside {env}");
                assert!(env.contains_coord(&p1), "edge endpoint {p1} outside {env}");
                assert!(
                    seen_segments.insert(canonical_edge_key(p0, p1)),
                    "duplicate Voronoi diagram segment ({p0}, {p1})"
                );
            }
        }

        // 2. Custom larger clip envelope expands diagram_envelope and tiles cleanly
        let custom_clip = Envelope::from_xy(-1500.0, 2500.0, -1500.0, 2500.0);
        builder.set_clip_envelope(Some(custom_clip));
        let clipped_diag = builder.get_diagram(&gf).unwrap();
        assert_eq!(clipped_diag.num_geometries(), N);
        assert!(builder.diagram_envelope().contains(&custom_clip));
        let expanded_area = builder.diagram_envelope().area();
        assert!((clipped_diag.area() - expanded_area).abs() / expanded_area < 1e-11);

        // 3. Tolerance snapping with preserveOrder = false collapses near-duplicates cleanly
        let mut with_close = CoordinateSequence::xy(0);
        for i in 0..N {
            let c = seq.get_xy(i);
            with_close.push(c);
            if i % 30 == 0 {
                with_close.push(CoordinateXY::new(c.x + 1e-3, c.y + 1e-3));
            }
        }
        let mut tol_vdb = VoronoiDiagramBuilder::new();
        tol_vdb.set_sites_coords(&with_close);
        tol_vdb.set_tolerance(0.05);
        tol_vdb.set_ordered(false);
        let tol_diag = tol_vdb.get_diagram(&gf).unwrap();
        assert!(
            tol_diag.num_geometries() < with_close.len(),
            "tolerance snapping should collapse near-duplicates: got {} cells from {} inputs",
            tol_diag.num_geometries(),
            with_close.len()
        );
        let tol_env_area = tol_vdb.diagram_envelope().area();
        assert!((tol_diag.area() - tol_env_area).abs() / tol_env_area < 1e-11);
    }

    #[test]
    fn stress_1500_vertex_cdt_polygon_with_holes_preserves_constraints_and_delaunay() {
        let gf = GeometryFactory::new();

        // 1,300 shell vertices + 5 holes * 40 vertices = 1,500 total polygon vertices
        let n_shell = 1_300usize;
        let n_hole = 40usize;
        let poly = make_star_polygon_with_holes(&gf, n_shell, n_hole);
        let expected_area = poly.area();

        // Collect all constrained boundary edges of the input polygon
        let mut expected_boundary_edges = HashSet::new();
        for (a, b) in poly
            .exterior_ring()
            .coordinates_ro()
            .segments::<CoordinateXY>()
        {
            expected_boundary_edges.insert(canonical_edge_key(a, b));
        }
        for hole in poly.interior_rings() {
            for (a, b) in hole.coordinates_ro().segments::<CoordinateXY>() {
                expected_boundary_edges.insert(canonical_edge_key(a, b));
            }
        }
        assert_eq!(expected_boundary_edges.len(), n_shell + 5 * n_hole);

        // Run CDT into TriList and verify topology, Euler count, area, Delaunay, and constraints
        let mut tri_list = TriList::<Tri>::new();
        ConstrainedDelaunayTriangulator::triangulate_polygon(&poly, &mut tri_list).unwrap();

        let expected_tri_count = (n_shell + 5 * n_hole) + 2 * 5 - 2;
        assert_eq!(tri_list.len(), expected_tri_count);
        assert!(
            (tri_list.area() - expected_area).abs() < 1e-6,
            "CDT area {} != polygon area {expected_area}",
            tri_list.area()
        );
        assert_tri_list_is_locally_delaunay(&tri_list);

        // Every constrained boundary edge must appear as a boundary (unlinked) edge in TriList
        let mut cdt_boundary_edges = HashSet::new();
        for tri in tri_list.iter_tris() {
            for i in 0..3 {
                if tri.is_boundary(i) {
                    let a = tri.get_edge_start(i).to_xy();
                    let b = tri.get_edge_end(i).to_xy();
                    cdt_boundary_edges.insert(canonical_edge_key(a, b));
                }
            }
        }
        assert_eq!(cdt_boundary_edges, expected_boundary_edges);

        // Verify Geometry-level CDT and PolygonTriangulator agree on triangle count and area
        let poly_geom: Geometry = poly.into();
        let cdt_gc = ConstrainedDelaunayTriangulator::triangulate(&poly_geom).unwrap();
        let ear_gc = PolygonTriangulator::triangulate(&poly_geom).unwrap();
        assert_eq!(cdt_gc.num_geometries(), expected_tri_count);
        assert_eq!(ear_gc.num_geometries(), expected_tri_count);
        assert!((cdt_gc.area() - expected_area).abs() < 1e-6);
        assert!((ear_gc.area() - expected_area).abs() < 1e-6);
    }

    #[test]
    fn stress_1500_point_multithreaded_determinism() {
        const N: usize = 1_500;
        let pts = generate_point_cloud(N, 0xFACE_B00C_DEAD_C0DE, 1000.0);
        let gf = GeometryFactory::new();
        let poly = make_star_polygon_with_holes(&gf, 1_300, 40);

        let run_suite = || -> (usize, usize, u64, usize, usize, u64, usize, u64) {
            let gf = GeometryFactory::new();

            // 1,500-point Delaunay
            let mut dtb = DelaunayTriangulationBuilder::new();
            dtb.set_sites_coords(&pts);
            let dt_tris = dtb.get_triangles(&gf).unwrap();
            let dt_edges = dtb.get_edges(&gf).unwrap();

            // 1,500-point Voronoi (ordered cells + edges)
            let mut vdb = VoronoiDiagramBuilder::new();
            vdb.set_sites_coords(&pts);
            vdb.set_ordered(true);
            let vor_cells = vdb.get_diagram(&gf).unwrap();
            let vor_edges = vdb.get_diagram_edges(&gf).unwrap();

            // 1,500-vertex CDT with 5 holes
            let mut cdt_tris = TriList::<Tri>::new();
            ConstrainedDelaunayTriangulator::triangulate_polygon(&poly, &mut cdt_tris).unwrap();

            (
                dt_tris.num_geometries(),
                dt_edges.num_geometries(),
                dt_tris.area().to_bits(),
                vor_cells.num_geometries(),
                vor_edges.num_geometries(),
                vor_edges.length().to_bits(),
                cdt_tris.len(),
                cdt_tris.area().to_bits(),
            )
        };

        let baseline = run_suite();
        assert_eq!(baseline.3, N);
        assert_eq!(baseline.6, 1_508);

        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run_suite)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }
}
