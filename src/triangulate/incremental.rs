//! Incremental Delaunay triangulator (`geos::triangulate::IncrementalDelaunayTriangulator`)
//! matching GEOS 3.15.1 (`include/geos/triangulate/IncrementalDelaunayTriangulator.h` and
//! `src/triangulate/IncrementalDelaunayTriangulator.cpp`).

use crate::core::{GeosError, GeosResult, Orientation};

use crate::triangulate::quadedge::{QuadEdgeId, QuadEdgeSubdivision, Vertex};

/// Computes a Delaunay triangulation of a set of [`Vertex`] sites using the
/// Guibas–Stolfi incremental insertion algorithm (`geos::triangulate::IncrementalDelaunayTriangulator`).
pub struct IncrementalDelaunayTriangulator<'a> {
    subdiv: &'a mut QuadEdgeSubdivision,
    is_using_tolerance: bool,
    is_force_convex: bool,
}

impl<'a> IncrementalDelaunayTriangulator<'a> {
    /// Creates a new triangulator operating on `subdiv`.
    ///
    /// The triangulator uses `subdiv`'s tolerance and defaults to `force_convex = true`.
    #[inline]
    pub fn new(subdiv: &'a mut QuadEdgeSubdivision) -> Self {
        let is_using_tolerance = subdiv.tolerance() > 0.0;
        Self {
            subdiv,
            is_using_tolerance,
            is_force_convex: true,
        }
    }

    /// Sets whether the triangulation is forced to have a convex boundary
    /// (`IncrementalDelaunayTriangulator::forceConvex`).
    ///
    /// Defaults to `true` (required for Delaunay triangulation / concave hulls).
    /// Disable (`false`) for Voronoi diagram generation so the frame triangulation
    /// remains Delaunay.
    #[inline]
    pub fn force_convex(&mut self, is_force_convex: bool) {
        self.is_force_convex = is_force_convex;
    }

    /// Returns whether convex-boundary forcing is enabled.
    #[inline]
    pub const fn is_force_convex(&self) -> bool {
        self.is_force_convex
    }

    /// Returns whether the underlying subdivision has a positive snapping tolerance.
    #[inline]
    pub const fn is_using_tolerance(&self) -> bool {
        self.is_using_tolerance
    }

    /// Returns a shared reference to the underlying [`QuadEdgeSubdivision`].
    #[inline]
    pub fn subdivision(&self) -> &QuadEdgeSubdivision {
        self.subdiv
    }

    /// Returns a mutable reference to the underlying [`QuadEdgeSubdivision`].
    #[inline]
    pub fn subdivision_mut(&mut self) -> &mut QuadEdgeSubdivision {
        self.subdiv
    }

    /// Inserts all sites in `vertices` into the subdivision
    /// (`IncrementalDelaunayTriangulator::insertSites`).
    ///
    /// The inserted vertices should be unique up to the subdivision's tolerance.
    pub fn insert_sites(&mut self, vertices: &[Vertex]) -> GeosResult<()> {
        for &vertex in vertices {
            self.insert_site(vertex)?;
        }
        Ok(())
    }

    /// Inserts a new site `v` into the subdivision and flips suspect edges to restore
    /// the Delaunay condition (`IncrementalDelaunayTriangulator::insertSite`).
    ///
    /// Returns a [`QuadEdgeId`] incident on the inserted vertex.
    pub fn insert_site(&mut self, v: Vertex) -> GeosResult<QuadEdgeId> {
        /*
         * Based on Guibas and Stolfi (1985), with modifications and a bug fix
         * from Dani Lischinski (Graphics Gems 1993) handling sites lying on an
         * existing edge.
         */
        let mut e = self
            .subdiv
            .locate(&v)?
            .ok_or_else(|| GeosError::locate_failure("Could not locate vertex."))?;

        if self.subdiv.is_vertex_of_edge(e, &v) {
            // Point is already in subdivision.
            return Ok(e);
        } else if self.subdiv.is_on_edge(e, v.coordinate()) {
            // The point lies on an existing edge, so delete the edge; it will be
            // replaced by a pair of edges sharing the inserted vertex.
            e = self.subdiv.arena().o_prev(e);
            let to_remove = self.subdiv.arena().o_next(e);
            self.subdiv.remove(to_remove);
        }

        /*
         * Connect the new point to the vertices of the containing triangle
         * (or quadrilateral, if the new point fell on an existing edge).
         */
        let orig = *self.subdiv.arena().orig(e);
        let mut base = self.subdiv.make_edge(orig, v);

        self.subdiv.splice(base, e);
        let start_edge = base;
        loop {
            base = self.subdiv.connect(e, base.sym());
            e = self.subdiv.arena().o_prev(base);
            if self.subdiv.arena().l_next(e) == start_edge {
                break;
            }
        }

        /*
         * Examine suspect edges to ensure the Delaunay condition is satisfied.
         * If not, flip the edge and continue scanning.
         *
         * Because the frame is finite, edges incident on or adjacent to the frame
         * require special logic when `is_force_convex` is enabled so the inner
         * triangulation maintains a convex boundary.
         */
        loop {
            // General case: flip if vertex lies inside the circumcircle of the opposite triangle
            let t = self.subdiv.arena().o_prev(e);
            let mut do_flip = {
                let arena = self.subdiv.arena();
                let t_dest = arena.dest(t);
                t_dest.right_of(e, arena) && v.is_in_circle(arena.orig(e), t_dest, arena.dest(e))
            };

            if self.is_force_convex {
                if self.is_concave_boundary(e) {
                    // Flip if the triangulation boundary is concave
                    do_flip = true;
                } else if self.is_between_frame_and_inserted(e, &v) {
                    // Do not flip if edge lies between the inserted vertex and a frame vertex
                    do_flip = false;
                }
            }

            if do_flip {
                self.subdiv.swap(e);
                e = self.subdiv.arena().o_prev(e);
                continue;
            }

            let e_onext = self.subdiv.arena().o_next(e);
            if e_onext == start_edge {
                return Ok(base); // No more suspect edges.
            }
            // Check next suspect edge
            e = self.subdiv.arena().l_prev(e_onext);
        }
    }

    fn is_concave_boundary(&self, e: QuadEdgeId) -> bool {
        if self.subdiv.is_frame_vertex(self.subdiv.arena().dest(e)) {
            return self.is_concave_at_origin(e);
        }
        if self.subdiv.is_frame_vertex(self.subdiv.arena().orig(e)) {
            return self.is_concave_at_origin(e.sym());
        }
        false
    }

    fn is_concave_at_origin(&self, e: QuadEdgeId) -> bool {
        let arena = self.subdiv.arena();
        let p = arena.orig(e).coordinate();
        let pp = arena.dest(arena.o_prev(e)).coordinate();
        let pn = arena.dest(arena.o_next(e)).coordinate();
        Orientation::index(pp, pn, p) == Orientation::COUNTERCLOCKWISE
    }

    fn is_between_frame_and_inserted(&self, e: QuadEdgeId, v_insert: &Vertex) -> bool {
        let arena = self.subdiv.arena();
        let v1 = arena.dest(arena.o_next(e));
        let v2 = arena.dest(arena.o_prev(e));
        (v1.coordinate().equals_2d(v_insert.coordinate()) && self.subdiv.is_frame_vertex(v2))
            || (v2.coordinate().equals_2d(v_insert.coordinate()) && self.subdiv.is_frame_vertex(v1))
    }
}

#[cfg(test)]
mod tests {
    use crate::core::{Coordinate, Envelope, Location, TrianglePredicate};
    use crate::geom::GeometryFactory;

    use super::*;

    fn assert_all_triangles_delaunay(subdiv: &mut QuadEdgeSubdivision, sites: &[Vertex]) {
        let tris = subdiv.get_triangle_coordinates(false);
        for tri in &tris {
            let a = tri.get_xyz(0);
            let b = tri.get_xyz(1);
            let c = tri.get_xyz(2);
            for s in sites {
                let p = s.coordinate();
                if p.equals_2d(&a) || p.equals_2d(&b) || p.equals_2d(&c) {
                    continue;
                }
                assert_ne!(
                    TrianglePredicate::is_in_circle_robust(&a, &b, &c, p),
                    Location::Interior,
                    "site {p} lies strictly inside circumcircle of triangle ({a}, {b}, {c})"
                );
            }
        }
    }

    #[test]
    fn flips_non_delaunay_diagonal_in_rectangle() {
        // Stretched rectangle (0,0)-(10,0)-(10,2)-(0,2):
        // The Delaunay diagonal must be the short diagonal or at least satisfy the empty-circle test.
        // For a rectangle all 4 vertices are cocircular; perturbing one vertex inward forces a unique diagonal.
        let sites = [
            Vertex::new(0.0, 0.0),
            Vertex::new(10.0, 0.0),
            Vertex::new(10.0, 2.0),
            Vertex::new(0.0, 2.0),
            Vertex::new(5.0, 1.0),
        ];
        let env = Envelope::from_xy(0.0, 10.0, 0.0, 2.0);
        let mut subdiv = QuadEdgeSubdivision::new(&env, 0.0).unwrap();
        let mut tri = IncrementalDelaunayTriangulator::new(&mut subdiv);
        assert!(tri.is_force_convex());
        assert!(!tri.is_using_tolerance());
        tri.insert_sites(&sites).unwrap();

        assert_all_triangles_delaunay(&mut subdiv, &sites);
        assert_eq!(subdiv.get_triangle_coordinates(false).len(), 4);
    }

    #[test]
    fn skinny_diamond_picks_short_diagonal() {
        // Diamond with vertices (0, 0), (10, 0), (5, 1), (5, -1):
        // The unique Delaunay diagonal is (5, -1) -- (5, 1), NOT (0, 0) -- (10, 0).
        let sites = [
            Vertex::new(0.0, 0.0),
            Vertex::new(5.0, -1.0),
            Vertex::new(5.0, 1.0),
            Vertex::new(10.0, 0.0),
        ];
        let env = Envelope::from_xy(0.0, 10.0, -1.0, 1.0);
        let mut subdiv = QuadEdgeSubdivision::new(&env, 0.0).unwrap();
        {
            let mut tri = IncrementalDelaunayTriangulator::new(&mut subdiv);
            tri.insert_sites(&sites).unwrap();
        }

        assert_all_triangles_delaunay(&mut subdiv, &sites);
        assert!(subdiv
            .locate_edge(&Coordinate::new(5.0, -1.0), &Coordinate::new(5.0, 1.0))
            .unwrap()
            .is_some());
        assert!(subdiv
            .locate_edge(&Coordinate::new(0.0, 0.0), &Coordinate::new(10.0, 0.0))
            .unwrap()
            .is_none());
    }

    #[test]
    fn tolerance_merges_close_sites_and_handles_point_on_edge() {
        let env = Envelope::from_xy(0.0, 10.0, 0.0, 10.0);
        let mut subdiv = QuadEdgeSubdivision::new(&env, 0.1).unwrap();
        let mut tri = IncrementalDelaunayTriangulator::new(&mut subdiv);
        assert!(tri.is_using_tolerance());

        tri.insert_site(Vertex::new(0.0, 0.0)).unwrap();
        tri.insert_site(Vertex::new(10.0, 0.0)).unwrap();
        tri.insert_site(Vertex::new(5.0, 10.0)).unwrap();

        // Duplicate within tolerance (0.05 < 0.1) is ignored
        let edges_before = tri.subdivision().edges().len();
        tri.insert_site(Vertex::new(0.05, 0.0)).unwrap();
        assert_eq!(tri.subdivision().edges().len(), edges_before);

        // Point lying directly on edge (0,0)-(10,0) splits that edge cleanly
        tri.insert_site(Vertex::new(5.0, 0.0)).unwrap();

        let gf = GeometryFactory::new();
        let tris = subdiv.get_triangles(&gf).unwrap();
        assert_eq!(tris.num_geometries(), 2);
        let total_area: f64 = (0..tris.num_geometries())
            .map(|i| tris.geometry_n(i).unwrap().area())
            .sum();
        assert!((total_area - 50.0).abs() < 1e-10);
    }

    #[test]
    fn force_convex_enforces_convex_hull_on_non_convex_point_set() {
        // Long narrow crescent whose outer boundary would become concave without force_convex
        let sites = [
            Vertex::new(0.0, 0.0),
            Vertex::new(50.0, 0.0),
            Vertex::new(100.0, 0.0),
            Vertex::new(50.0, 1.0),
            Vertex::new(0.0, 10.0),
            Vertex::new(100.0, 10.0),
        ];
        let env = Envelope::from_xy(0.0, 100.0, 0.0, 10.0);
        let mut subdiv = QuadEdgeSubdivision::new(&env, 0.0).unwrap();
        {
            let mut tri = IncrementalDelaunayTriangulator::new(&mut subdiv);
            tri.force_convex(true);
            tri.insert_sites(&sites).unwrap();
        }

        let gf = GeometryFactory::new();
        let tris = subdiv.get_triangles(&gf).unwrap();
        let total_area: f64 = (0..tris.num_geometries())
            .map(|i| tris.geometry_n(i).unwrap().area())
            .sum();
        // Convex hull is rectangle [0,100] x [0,10], area = 1000
        assert!((total_area - 1000.0).abs() < 1e-9);
    }

    #[test]
    fn force_convex_false_mode_for_voronoi() {
        let sites = [
            Vertex::new(0.0, 0.0),
            Vertex::new(10.0, 0.0),
            Vertex::new(10.0, 10.0),
            Vertex::new(0.0, 10.0),
            Vertex::new(5.0, 5.0),
        ];
        let env = Envelope::from_xy(-10.0, 20.0, -10.0, 20.0);
        let mut subdiv = QuadEdgeSubdivision::new(&env, 0.0).unwrap();
        {
            let mut tri = IncrementalDelaunayTriangulator::new(&mut subdiv);
            tri.force_convex(false);
            assert!(!tri.is_force_convex());
            tri.insert_sites(&sites).unwrap();
        }
        assert_all_triangles_delaunay(&mut subdiv, &sites);
        assert_eq!(subdiv.get_triangle_coordinates(false).len(), 4);
    }
}
