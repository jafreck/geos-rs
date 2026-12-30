//! Polygon triangulation, Delaunay edge-flipping improvement, and Constrained Delaunay
//! Triangulation matching GEOS 3.15.1:
//! - [`PolygonTriangulator`] (`include/geos/triangulate/polygon/PolygonTriangulator.h`,
//!   `src/triangulate/polygon/PolygonTriangulator.cpp`)
//! - [`TriDelaunayImprover`] (`include/geos/triangulate/polygon/TriDelaunayImprover.h`,
//!   `src/triangulate/polygon/TriDelaunayImprover.cpp`)
//! - [`ConstrainedDelaunayTriangulator`] (`include/geos/triangulate/polygon/ConstrainedDelaunayTriangulator.h`,
//!   `src/triangulate/polygon/ConstrainedDelaunayTriangulator.cpp`)

use crate::core::{Coordinate, GeosError, GeosResult, Location, Orientation, TrianglePredicate};
use crate::geom::{Geometry, GeometryFactory, Polygon, PolygonExtracter};

use crate::triangulate::polygon::ear_clipper::PolygonEarClipper;
use crate::triangulate::polygon::hole_joiner::PolygonHoleJoiner;
use crate::triangulate::tri::{Tri, TriId, TriIndex, TriLike, TriList, TriangulationBuilder};

// ============================================================================
// PolygonTriangulator
// ============================================================================

/// Computes a fast ear-clipping triangulation of each [`Polygon`] in a [`Geometry`]
/// (`geos::triangulate::polygon::PolygonTriangulator`).
///
/// The priority is performance rather than triangle aspect-ratio quality; for a
/// Delaunay-optimal triangulation use [`ConstrainedDelaunayTriangulator`].
pub struct PolygonTriangulator<'a> {
    input_geom: &'a Geometry,
    geom_fact: GeometryFactory,
}

impl<'a> PolygonTriangulator<'a> {
    /// Constructs a new [`PolygonTriangulator`] for `input_geom`.
    #[inline]
    pub fn new(input_geom: &'a Geometry) -> Self {
        Self {
            input_geom,
            geom_fact: input_geom.factory(),
        }
    }

    /// Computes a triangulation of each polygon in `geom`, returning a
    /// `GeometryCollection` of triangular [`Polygon`]s (`PolygonTriangulator::triangulate`).
    pub fn triangulate(geom: &Geometry) -> GeosResult<Geometry> {
        let triangulator = PolygonTriangulator::new(geom);
        triangulator.compute()
    }

    /// Computes the ear-clipping triangulation of a single [`Polygon`], appending
    /// its triangles into `tri_list`.
    pub fn triangulate_polygon<T: TriLike>(
        poly: &Polygon,
        tri_list: &mut TriList<T>,
    ) -> GeosResult<()> {
        let poly_shell = PolygonHoleJoiner::join(poly)?;
        PolygonEarClipper::triangulate(&poly_shell, tri_list)
    }

    /// Executes the triangulation and converts the result to a `GeometryCollection`.
    pub fn compute(&self) -> GeosResult<Geometry> {
        if self.input_geom.is_empty() {
            return Ok(Geometry::GeometryCollection(
                self.geom_fact.create_empty_geometry_collection(),
            ));
        }

        let polys = PolygonExtracter::extract(self.input_geom.as_ref());
        let mut tri_list = TriList::<Tri>::new();
        for poly in polys {
            if poly.is_empty() {
                continue;
            }
            Self::triangulate_polygon(poly, &mut tri_list)?;
        }
        tri_list.to_geometry(&self.geom_fact)
    }
}

// ============================================================================
// TriDelaunayImprover
// ============================================================================

/// Improves the quality of a linked [`TriList`] triangulation via iterated Delaunay
/// edge flipping (`geos::triangulate::polygon::TriDelaunayImprover`).
///
/// Produces the Constrained Delaunay Triangulation with the boundary edges of the
/// input triangulation held as fixed constraints.
pub struct TriDelaunayImprover<'a, T: TriLike = Tri> {
    tri_list: &'a mut TriList<T>,
}

impl<'a, T: TriLike + 'a> TriDelaunayImprover<'a, T> {
    /// Maximum number of full triangulation flip passes (`TriDelaunayImprover::MAX_ITERATION`).
    pub const MAX_ITERATION: usize = 200;

    /// Constructs a new [`TriDelaunayImprover`] operating on `tri_list`.
    #[inline]
    pub fn new(tri_list: &'a mut TriList<T>) -> Self {
        Self { tri_list }
    }

    /// Improves the triangulation in `tri_list` via iterated Delaunay flipping
    /// (`TriDelaunayImprover::improve`).
    ///
    /// Triangles in `tri_list` are assumed to be linked via [`TriangulationBuilder::build`].
    pub fn improve(tri_list: &mut TriList<T>) -> GeosResult<()> {
        let mut improver = TriDelaunayImprover::new(tri_list);
        improver.run()
    }

    /// Runs up to [`Self::MAX_ITERATION`] flip passes until convergence.
    pub fn run(&mut self) -> GeosResult<()> {
        for _ in 0..Self::MAX_ITERATION {
            let improve_count = self.improve_scan()?;
            if improve_count == 0 {
                return Ok(());
            }
        }
        Ok(())
    }

    fn improve_scan(&mut self) -> GeosResult<usize> {
        let n = self.tri_list.len();
        if n == 0 {
            return Ok(0);
        }
        let mut improve_count = 0usize;
        for i in 0..(n - 1) {
            let tri_id = self.tri_list.id_at(i);
            for j in 0..3 {
                if self.improve_non_delaunay(tri_id, j)? {
                    improve_count += 1;
                }
            }
        }
        Ok(improve_count)
    }

    fn improve_non_delaunay(&mut self, tri_id: TriId, index: TriIndex) -> GeosResult<bool> {
        let Some(tri1_id) = self.tri_list.get(tri_id).tri().get_adjacent(index) else {
            return Ok(false);
        };

        let index1 = self
            .tri_list
            .get(tri1_id)
            .tri()
            .get_index_of_tri(tri_id)
            .ok_or_else(|| {
                GeosError::illegal_state(
                    "TriDelaunayImprover - inconsistent adjacency between triangles",
                )
            })?;

        let (adj0, adj1, opp0) = {
            let tri = self.tri_list.get(tri_id).tri();
            (
                tri.get_coordinate(index),
                tri.get_coordinate(Tri::next(index)),
                tri.get_coordinate(Tri::opp_vertex(index)),
            )
        };
        let opp1 = self
            .tri_list
            .get(tri1_id)
            .tri()
            .get_coordinate(Tri::opp_vertex(index1));

        // The candidate new edge is opp0 - opp1. Flip only if the quadrilateral is convex.
        if !Self::is_convex(&adj0, &adj1, &opp0, &opp1) {
            return Ok(false);
        }

        // Flip if either opposite vertex lies strictly inside the other triangle's circumcircle.
        if !Self::is_delaunay(&adj0, &adj1, &opp0, &opp1) {
            self.tri_list.flip(tri_id, index)?;
            return Ok(true);
        }
        Ok(false)
    }

    /// Tests whether the quadrilateral formed by two adjacent CW triangles
    /// `(opp0, adj0, adj1)` and `(opp1, adj1, adj0)` is convex.
    #[inline]
    fn is_convex(
        adj0: &Coordinate,
        adj1: &Coordinate,
        opp0: &Coordinate,
        opp1: &Coordinate,
    ) -> bool {
        let dir0 = Orientation::index(opp0, adj0, opp1);
        let dir1 = Orientation::index(opp1, adj1, opp0);
        dir0 == dir1
    }

    /// Tests whether the pair of adjacent CW triangles `(adj0, adj1, opp0)` and
    /// `(adj1, adj0, opp1)` satisfies the Delaunay empty-circumcircle condition.
    #[inline]
    fn is_delaunay(
        adj0: &Coordinate,
        adj1: &Coordinate,
        opp0: &Coordinate,
        opp1: &Coordinate,
    ) -> bool {
        if Self::is_in_circle(adj0, adj1, opp0, opp1) {
            return false;
        }
        if Self::is_in_circle(adj1, adj0, opp1, opp0) {
            return false;
        }
        true
    }

    /// Tests whether point `p` lies strictly inside the circumcircle of the
    /// clockwise triangle `(a, b, c)` (passing CCW `(a, c, b)` to
    /// [`TrianglePredicate::is_in_circle_robust`]).
    #[inline]
    fn is_in_circle(a: &Coordinate, b: &Coordinate, c: &Coordinate, p: &Coordinate) -> bool {
        TrianglePredicate::is_in_circle_robust(a, c, b, p) == Location::Interior
    }
}

// ============================================================================
// ConstrainedDelaunayTriangulator
// ============================================================================

/// Computes the Constrained Delaunay Triangulation (CDT) of polygonal geometries
/// (`geos::triangulate::polygon::ConstrainedDelaunayTriangulator`).
///
/// The CDT of a polygon is a set of triangles covering the polygon whose edges
/// include the polygon's boundary (shell and holes) as constraints while maximizing
/// the minimum interior angle over all valid triangulations.
pub struct ConstrainedDelaunayTriangulator<'a> {
    input_geom: &'a Geometry,
    geom_fact: GeometryFactory,
}

impl<'a> ConstrainedDelaunayTriangulator<'a> {
    /// Constructs a new [`ConstrainedDelaunayTriangulator`] for `input_geom`.
    #[inline]
    pub fn new(input_geom: &'a Geometry) -> Self {
        Self {
            input_geom,
            geom_fact: input_geom.factory(),
        }
    }

    /// Computes the Constrained Delaunay Triangulation of every polygon element in `geom`,
    /// returning a `GeometryCollection` of triangular [`Polygon`]s
    /// (`ConstrainedDelaunayTriangulator::triangulate`).
    pub fn triangulate(geom: &Geometry) -> GeosResult<Geometry> {
        let cdt = ConstrainedDelaunayTriangulator::new(geom);
        cdt.compute()
    }

    /// Computes the Constrained Delaunay Triangulation of a single [`Polygon`] and
    /// populates `tri_list` (`ConstrainedDelaunayTriangulator::triangulatePolygon`).
    pub fn triangulate_polygon<T: TriLike>(
        poly: &Polygon,
        tri_list: &mut TriList<T>,
    ) -> GeosResult<()> {
        let poly_shell = PolygonHoleJoiner::join(poly)?;
        PolygonEarClipper::triangulate(&poly_shell, tri_list)?;
        TriangulationBuilder::build(tri_list)?;
        TriDelaunayImprover::improve(tri_list)
    }

    /// Executes the CDT over `self.input_geom` and returns a `GeometryCollection`.
    pub fn compute(&self) -> GeosResult<Geometry> {
        if self.input_geom.has_curved_types() {
            return Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            ));
        }

        if self.input_geom.is_empty() {
            return Ok(Geometry::GeometryCollection(
                self.geom_fact.create_empty_geometry_collection(),
            ));
        }

        let polys = PolygonExtracter::extract(self.input_geom.as_ref());
        let mut all_tri_lists = Vec::with_capacity(polys.len());
        for poly in polys {
            if poly.is_empty() {
                continue;
            }
            let mut tri_list = TriList::<Tri>::new();
            Self::triangulate_polygon(poly, &mut tri_list)?;
            all_tri_lists.push(tri_list);
        }

        Self::to_geometry(&self.geom_fact, &all_tri_lists)
    }

    fn to_geometry(
        geom_fact: &GeometryFactory,
        all_tri_lists: &[TriList<Tri>],
    ) -> GeosResult<Geometry> {
        let total: usize = all_tri_lists.iter().map(TriList::len).sum();
        let mut geoms = Vec::with_capacity(total);
        for tri_list in all_tri_lists {
            for tri in tri_list.iter_tris() {
                let poly = tri.to_polygon(geom_fact)?;
                geoms.push(Geometry::Polygon(poly));
            }
        }
        Ok(Geometry::GeometryCollection(
            geom_fact.create_geometry_collection(geoms),
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{constants::MATH_PI, CoordinateSequence, CoordinateXY};
    use crate::geom::LinearRing;

    fn make_ring(gf: &GeometryFactory, pts: &[(f64, f64)]) -> LinearRing {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_linear_ring(CoordinateSequence::from_xy(&coords))
            .unwrap()
    }

    fn assert_all_interior_edges_delaunay(tris: &TriList<Tri>) {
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
                        "non-Delaunay interior edge found between {id} and {adj_id}"
                    );
                }
            }
        }
    }

    #[test]
    fn delaunay_improver_flips_long_skinny_diagonal_to_short_diagonal() {
        // Stretched diamond: (0, 5), (5, 6), (10, 5), (5, 4)
        // Bad diagonal connects (0, 5) -- (10, 5) (length 10).
        // Optimal Delaunay diagonal connects (5, 4) -- (5, 6) (length 2).
        let mut tris = TriList::new();
        let t0 = tris.add(
            Coordinate::new(0.0, 5.0),
            Coordinate::new(5.0, 6.0),
            Coordinate::new(10.0, 5.0),
        );
        let t1 = tris.add(
            Coordinate::new(10.0, 5.0),
            Coordinate::new(5.0, 4.0),
            Coordinate::new(0.0, 5.0),
        );

        TriangulationBuilder::build(&mut tris).unwrap();
        TriDelaunayImprover::improve(&mut tris).unwrap();
        assert_all_interior_edges_delaunay(&tris);

        let (e0, e1) = tris.get(t0).get_edge(t1).unwrap();
        let diag_len = e0.distance(&e1);
        assert!(
            (diag_len - 2.0).abs() < 1e-12,
            "expected flipped diagonal length 2.0, got {diag_len}"
        );
    }

    #[test]
    fn cdt_polygon_with_multiple_and_touching_holes() {
        let gf = GeometryFactory::new();
        let shell = make_ring(
            &gf,
            &[
                (0.0, 0.0),
                (30.0, 0.0),
                (30.0, 20.0),
                (0.0, 20.0),
                (0.0, 0.0),
            ],
        );
        // Hole 1: isolated square
        let hole1 = make_ring(
            &gf,
            &[(3.0, 3.0), (3.0, 9.0), (9.0, 9.0), (9.0, 3.0), (3.0, 3.0)],
        );
        // Hole 2: touches shell top edge at (15, 20)
        let hole2 = make_ring(
            &gf,
            &[(15.0, 20.0), (12.0, 12.0), (18.0, 12.0), (15.0, 20.0)],
        );
        // Hole 3: touches hole1 at vertex (9, 9)
        let hole3 = make_ring(&gf, &[(9.0, 9.0), (11.0, 5.0), (15.0, 9.0), (9.0, 9.0)]);
        let poly = gf.create_polygon(shell, vec![hole1, hole2, hole3]).unwrap();
        let expected_area = poly.area();

        let mut tri_list = TriList::<Tri>::new();
        ConstrainedDelaunayTriangulator::triangulate_polygon(&poly, &mut tri_list).unwrap();
        assert_all_interior_edges_delaunay(&tri_list);
        assert!(
            (tri_list.area() - expected_area).abs() < 1e-9,
            "expected area {expected_area}, got {}",
            tri_list.area()
        );

        let poly_geom: Geometry = poly.into();
        let cdt_geom = ConstrainedDelaunayTriangulator::triangulate(&poly_geom).unwrap();
        assert_eq!(cdt_geom.num_geometries(), tri_list.len());
        assert!((cdt_geom.area() - expected_area).abs() < 1e-9);

        let fast_geom = PolygonTriangulator::triangulate(&poly_geom).unwrap();
        assert_eq!(fast_geom.num_geometries(), tri_list.len());
        assert!((fast_geom.area() - expected_area).abs() < 1e-9);
    }

    #[test]
    fn cdt_multipolygon_respects_shared_boundary_constraints_and_empty_and_curved() {
        let gf = GeometryFactory::with_srid(4326);
        // Two touching rectangular polygons sharing edge x = 5
        let p1 = gf
            .create_polygon_shell(make_ring(
                &gf,
                &[(0.0, 0.0), (5.0, 0.0), (5.0, 10.0), (0.0, 10.0), (0.0, 0.0)],
            ))
            .unwrap();
        let p2 = gf
            .create_polygon_shell(make_ring(
                &gf,
                &[
                    (5.0, 0.0),
                    (10.0, 0.0),
                    (10.0, 10.0),
                    (5.0, 10.0),
                    (5.0, 0.0),
                ],
            ))
            .unwrap();
        let mp: Geometry = gf.create_multi_polygon(vec![p1, p2]).into();

        let cdt = ConstrainedDelaunayTriangulator::triangulate(&mp).unwrap();
        assert_eq!(cdt.srid(), 4326);
        assert_eq!(cdt.num_geometries(), 4);
        assert!((cdt.area() - 100.0).abs() < 1e-12);

        // Empty polygon -> empty GeometryCollection
        let empty_poly: Geometry = gf.create_empty_polygon(false, false).into();
        let empty_cdt = ConstrainedDelaunayTriangulator::triangulate(&empty_poly).unwrap();
        assert!(empty_cdt.is_empty());
        assert_eq!(empty_cdt.srid(), 4326);

        // Non-polygonal geometry -> empty GeometryCollection
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        let pt_cdt = ConstrainedDelaunayTriangulator::triangulate(&pt).unwrap();
        assert!(pt_cdt.is_empty());

        // Curved geometry -> UnsupportedOperation error
        let arc: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert!(ConstrainedDelaunayTriangulator::triangulate(&arc).is_err());
    }

    #[test]
    fn cdt_preserves_z_on_holeless_3d_polygon() {
        let gf = GeometryFactory::new();
        let seq = CoordinateSequence::from_xyz_explicit(&[
            Coordinate::new_xyz(0.0, 0.0, 10.0),
            Coordinate::new_xyz(10.0, 0.0, 20.0),
            Coordinate::new_xyz(10.0, 10.0, 30.0),
            Coordinate::new_xyz(0.0, 10.0, 40.0),
            Coordinate::new_xyz(0.0, 0.0, 10.0),
        ]);
        let poly: Geometry = gf
            .create_polygon_shell(gf.create_linear_ring(seq).unwrap())
            .unwrap()
            .into();

        let cdt = ConstrainedDelaunayTriangulator::triangulate(&poly).unwrap();
        assert_eq!(cdt.num_geometries(), 2);
        assert!(cdt.has_z());
    }

    #[test]
    fn cdt_scales_to_1500_vertex_polygon_with_5_holes_deterministically() {
        let gf = GeometryFactory::new();

        // 1,500-vertex sinusoidal star-like exterior shell
        let n_shell = 1_500usize;
        let mut shell_coords = Vec::with_capacity(n_shell + 1);
        for i in 0..n_shell {
            let theta = 2.0 * MATH_PI * (i as f64) / (n_shell as f64);
            let r = 100.0 + 15.0 * (7.0 * theta).sin();
            shell_coords.push(CoordinateXY::new(r * theta.cos(), r * theta.sin()));
        }
        shell_coords.push(shell_coords[0]);
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&shell_coords))
            .unwrap();

        // 5 circular holes with 40 vertices each inside the polygon
        let hole_centers = [
            (-45.0, 0.0),
            (45.0, 0.0),
            (0.0, 45.0),
            (0.0, -45.0),
            (0.0, 0.0),
        ];
        let mut holes = Vec::with_capacity(hole_centers.len());
        for &(cx, cy) in &hole_centers {
            let n_h = 40usize;
            let mut hc = Vec::with_capacity(n_h + 1);
            for j in 0..n_h {
                let theta = -2.0 * MATH_PI * (j as f64) / (n_h as f64);
                hc.push(CoordinateXY::new(
                    cx + 12.0 * theta.cos(),
                    cy + 12.0 * theta.sin(),
                ));
            }
            hc.push(hc[0]);
            holes.push(
                gf.create_linear_ring(CoordinateSequence::from_xy(&hc))
                    .unwrap(),
            );
        }

        let poly = gf.create_polygon(shell, holes).unwrap();
        let expected_area = poly.area();

        let run = || -> (usize, f64) {
            let mut tris = TriList::<Tri>::new();
            ConstrainedDelaunayTriangulator::triangulate_polygon(&poly, &mut tris).unwrap();
            assert_all_interior_edges_delaunay(&tris);
            (tris.len(), tris.area())
        };

        let (count, area) = run();
        // Exact Euler formula for simple polygon with h holes and V total vertices:
        // T = V + 2*h - 2 = (1500 + 5*40) + 2*5 - 2 = 1708 triangles
        assert_eq!(count, n_shell + 5 * 40 + 2 * 5 - 2);
        assert!(
            (area - expected_area).abs() < 1e-6,
            "area mismatch: got {area}, expected {expected_area}"
        );

        // Multi-threaded determinism check
        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run)).collect();
            for h in handles {
                let (c2, a2) = h.join().unwrap();
                assert_eq!(c2, count);
                assert_eq!(a2.to_bits(), area.to_bits());
            }
        });
    }
}
