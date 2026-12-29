//! Arena-indexed planar triangulation subdivision and [`TriangleVisitor`] matching GEOS 3.15.1
//! (`include/geos/triangulate/quadedge/TriangleVisitor.h`,
//! `include/geos/triangulate/quadedge/QuadEdgeSubdivision.h`, and
//! `src/triangulate/quadedge/QuadEdgeSubdivision.cpp`).

use std::collections::HashSet;

use crate::core::{
    CoordKey2D, Coordinate, CoordinateSequence, Envelope, GeosError, GeosResult, LineSegment,
    Triangle,
};
use crate::geom::{Geometry, GeometryCollection, GeometryFactory, LineString, MultiLineString};

use crate::triangulate::quadedge::locator::{LastFoundQuadEdgeLocator, QuadEdgeLocator};
use crate::triangulate::quadedge::quad_edge::{QuadEdgeArena, QuadEdgeId, QuadEdgeQuartet};
use crate::triangulate::quadedge::vertex::Vertex;

/// Divisor applied to subdivision tolerance to compute edge coincidence tolerance.
pub const EDGE_COINCIDENCE_TOL_FACTOR: f64 = 1000.0;

/// Frame size factor for initializing the enclosing subdivision frame triangle.
pub const FRAME_SIZE_FACTOR: f64 = 10.0;

/// Visitor interface for processing triangles in a [`QuadEdgeSubdivision`]
/// (`geos::triangulate::quadedge::TriangleVisitor`).
pub trait TriangleVisitor {
    /// Visits the 3 quad-edges of a triangle in CCW order.
    fn visit(&mut self, arena: &mut QuadEdgeArena, tri_edges: [QuadEdgeId; 3]);
}

/// Closure adapter implementing [`TriangleVisitor`].
pub struct FnTriangleVisitor<F>
where
    F: FnMut(&mut QuadEdgeArena, [QuadEdgeId; 3]),
{
    f: F,
}

impl<F> FnTriangleVisitor<F>
where
    F: FnMut(&mut QuadEdgeArena, [QuadEdgeId; 3]),
{
    /// Wraps a closure as a [`TriangleVisitor`].
    #[inline]
    pub fn new(f: F) -> Self {
        Self { f }
    }
}

impl<F> TriangleVisitor for FnTriangleVisitor<F>
where
    F: FnMut(&mut QuadEdgeArena, [QuadEdgeId; 3]),
{
    #[inline]
    fn visit(&mut self, arena: &mut QuadEdgeArena, tri_edges: [QuadEdgeId; 3]) {
        (self.f)(arena, tri_edges);
    }
}

/// A Voronoi cell polygon paired with its originating site [`Coordinate`].
///
/// Replaces GEOS C++'s `Geometry::setUserData(Coordinate*)` without raw pointers.
#[derive(Debug, Clone)]
pub struct VoronoiCell {
    /// Site coordinate at the center of this Voronoi cell.
    pub site: Coordinate,
    /// Polygonal geometry representing this Voronoi cell.
    pub polygon: Geometry,
}

struct TriangleCoordinatesVisitor<'a> {
    tri_coords: &'a mut Vec<CoordinateSequence>,
}

impl TriangleVisitor for TriangleCoordinatesVisitor<'_> {
    fn visit(&mut self, arena: &mut QuadEdgeArena, tri_edges: [QuadEdgeId; 3]) {
        let c0 = *arena.orig(tri_edges[0]).coordinate();
        let c1 = *arena.orig(tri_edges[1]).coordinate();
        let c2 = *arena.orig(tri_edges[2]).coordinate();
        // Matches C++ CoordinateSequence(4u, 0u): undeclared dim preserving Z when present.
        let coord_seq = CoordinateSequence::from_xyz(&[c0, c1, c2, c0]);
        self.tri_coords.push(coord_seq);
    }
}

struct TriangleCircumcentreVisitor;

impl TriangleVisitor for TriangleCircumcentreVisitor {
    fn visit(&mut self, arena: &mut QuadEdgeArena, tri_edges: [QuadEdgeId; 3]) {
        let tri = Triangle::from_coords(
            arena.orig(tri_edges[0]).coordinate(),
            arena.orig(tri_edges[1]).coordinate(),
            arena.orig(tri_edges[2]).coordinate(),
        );
        let cc = tri.circumcentre_dd();
        let cc_vertex = Vertex::new(cc.x, cc.y);
        for edge in tri_edges {
            arena.set_orig(edge.rot(), cc_vertex);
        }
    }
}

/// A planar subdivision represented by arena-indexed quad-edges modeling a triangulation
/// (`geos::triangulate::quadedge::QuadEdgeSubdivision`).
pub struct QuadEdgeSubdivision {
    arena: QuadEdgeArena,
    starting_edges: [QuadEdgeId; 3],
    tolerance: f64,
    edge_coincidence_tolerance: f64,
    frame_vertex: [Vertex; 3],
    frame_env: Envelope,
    locator: Option<Box<dyn QuadEdgeLocator>>,
    visit_state_clean: bool,
}

impl QuadEdgeSubdivision {
    /// Gets the 3 edges for the triangle to the left of `start_qe`
    /// (`QuadEdgeSubdivision::getTriangleEdges`).
    ///
    /// Returns [`GeosError::IllegalArgument`] if the edges do not form a 3-cycle.
    pub fn get_triangle_edges(
        arena: &QuadEdgeArena,
        start_qe: QuadEdgeId,
    ) -> GeosResult<[QuadEdgeId; 3]> {
        let e0 = start_qe;
        let e1 = arena.l_next(e0);
        let e2 = arena.l_next(e1);
        if arena.l_next(e2) != e0 {
            return Err(GeosError::illegal_argument("Edges do not form a triangle"));
        }
        Ok([e0, e1, e2])
    }

    /// Creates a new [`QuadEdgeSubdivision`] based on a frame triangle enclosing `env`
    /// (`QuadEdgeSubdivision::QuadEdgeSubdivision`).
    ///
    /// Returns [`GeosError::IllegalArgument`] if `env` is null.
    pub fn new(env: &Envelope, tolerance: f64) -> GeosResult<Self> {
        if env.is_null() {
            return Err(GeosError::illegal_argument(
                "Cannot create frame from empty Envelope.",
            ));
        }

        let delta_x = env.width();
        let delta_y = env.height();
        let max_delta = if delta_x < delta_y { delta_y } else { delta_x };
        let offset = max_delta * FRAME_SIZE_FACTOR;

        let frame_vertex = [
            Vertex::new((env.max_x() + env.min_x()) / 2.0, env.max_y() + offset),
            Vertex::new(env.min_x() - offset, env.min_y() - offset),
            Vertex::new(env.max_x() + offset, env.min_y() - offset),
        ];

        let mut frame_env =
            Envelope::from_coords(frame_vertex[0].coordinate(), frame_vertex[1].coordinate());
        frame_env.expand_to_include_coord(frame_vertex[2].coordinate());

        let mut arena = QuadEdgeArena::new();
        let e0 = arena.make_edge(frame_vertex[0], frame_vertex[1]);
        let e1 = arena.make_edge(frame_vertex[1], frame_vertex[2]);
        arena.splice(e0.sym(), e1);

        let e2 = arena.make_edge(frame_vertex[2], frame_vertex[0]);
        arena.splice(e1.sym(), e2);
        arena.splice(e2.sym(), e0);

        Ok(Self {
            arena,
            starting_edges: [e0, e1, e2],
            tolerance,
            edge_coincidence_tolerance: tolerance / EDGE_COINCIDENCE_TOL_FACTOR,
            frame_vertex,
            frame_env,
            locator: Some(Box::new(LastFoundQuadEdgeLocator::new())),
            visit_state_clean: true,
        })
    }

    /// Gets the 3 edges for the triangle to the left of `start_qe` in this subdivision.
    #[inline]
    pub fn triangle_edges(&self, start_qe: QuadEdgeId) -> GeosResult<[QuadEdgeId; 3]> {
        Self::get_triangle_edges(&self.arena, start_qe)
    }

    /// Gets the vertex-equality tolerance value (`QuadEdgeSubdivision::getTolerance`).
    #[inline]
    pub const fn tolerance(&self) -> f64 {
        self.tolerance
    }

    /// Gets the envelope of the subdivision including the frame (`QuadEdgeSubdivision::getEnvelope`).
    #[inline]
    pub const fn envelope(&self) -> &Envelope {
        &self.frame_env
    }

    /// Returns the 3 frame triangle vertices.
    #[inline]
    pub const fn frame_vertices(&self) -> &[Vertex; 3] {
        &self.frame_vertex
    }

    /// Returns the 3 initial frame edge handles.
    #[inline]
    pub const fn starting_edges(&self) -> &[QuadEdgeId; 3] {
        &self.starting_edges
    }

    /// Returns a shared reference to the underlying [`QuadEdgeArena`].
    #[inline]
    pub const fn arena(&self) -> &QuadEdgeArena {
        &self.arena
    }

    /// Returns a mutable reference to the underlying [`QuadEdgeArena`].
    #[inline]
    pub fn arena_mut(&mut self) -> &mut QuadEdgeArena {
        &mut self.arena
    }

    /// Returns a slice of all allocated [`QuadEdgeQuartet`]s (`QuadEdgeSubdivision::getEdges`).
    #[inline]
    pub fn edges(&self) -> &[QuadEdgeQuartet] {
        self.arena.quartets()
    }

    /// Sets the [`QuadEdgeLocator`] strategy (`QuadEdgeSubdivision::setLocator`).
    #[inline]
    pub fn set_locator(&mut self, locator: Box<dyn QuadEdgeLocator>) {
        self.locator = Some(locator);
    }

    /// Creates a new quad-edge from `o` to `d` in this subdivision (`QuadEdgeSubdivision::makeEdge`).
    #[inline]
    pub fn make_edge(&mut self, o: Vertex, d: Vertex) -> QuadEdgeId {
        self.arena.make_edge(o, d)
    }

    /// Connects `dest(a)` to `orig(b)` in this subdivision (`QuadEdgeSubdivision::connect`).
    #[inline]
    pub fn connect(&mut self, a: QuadEdgeId, b: QuadEdgeId) -> QuadEdgeId {
        self.arena.connect(a, b)
    }

    /// Splices two edges in this subdivision (`QuadEdge::splice`).
    #[inline]
    pub fn splice(&mut self, a: QuadEdgeId, b: QuadEdgeId) {
        self.arena.splice(a, b);
    }

    /// Swaps edge `e` inside its enclosing quadrilateral (`QuadEdge::swap`).
    #[inline]
    pub fn swap(&mut self, e: QuadEdgeId) {
        self.arena.swap(e);
    }

    /// Detaches and deletes quad-edge `e` from the subdivision (`QuadEdgeSubdivision::remove`).
    pub fn remove(&mut self, e: QuadEdgeId) {
        let e_oprev = self.arena.o_prev(e);
        self.arena.splice(e, e_oprev);
        let sym_oprev = self.arena.o_prev(e.sym());
        self.arena.splice(e.sym(), sym_oprev);
        self.arena.remove_edge(e);
    }

    /// Locates an edge containing `v` or bounding a triangle containing `v`
    /// (`QuadEdgeSubdivision::locateFromEdge`).
    ///
    /// Matches GEOS 3.15.1 by starting the walk from `starting_edges[0]` and capping
    /// iterations at `quad_edges.len()`, returning [`GeosError::LocateFailure`] if the
    /// walk does not converge.
    pub fn locate_from_edge(&self, v: &Vertex, _start_edge: QuadEdgeId) -> GeosResult<QuadEdgeId> {
        let mut iter: usize = 0;
        let max_iter = self.arena.len();

        let mut e = self.starting_edges[0];

        loop {
            iter += 1;
            if iter > max_iter {
                return Err(GeosError::locate_failure("Could not locate vertex."));
            }

            if v.equals(self.arena.orig(e)) || v.equals(self.arena.dest(e)) {
                break;
            } else if v.right_of(e, &self.arena) {
                e = e.sym();
            } else {
                let onext = self.arena.o_next(e);
                if !v.right_of(onext, &self.arena) {
                    e = onext;
                } else {
                    let dprev = self.arena.d_prev(e);
                    if !v.right_of(dprev, &self.arena) {
                        e = dprev;
                    } else {
                        // on edge or in triangle containing edge
                        break;
                    }
                }
            }
        }
        Ok(e)
    }

    /// Locates a quad-edge of a triangle touching or containing `v`
    /// (`QuadEdgeSubdivision::locate(const Vertex&)`).
    pub fn locate(&mut self, v: &Vertex) -> GeosResult<Option<QuadEdgeId>> {
        if let Some(mut locator) = self.locator.take() {
            let res = locator.locate(self, v);
            self.locator = Some(locator);
            res
        } else {
            Ok(Some(self.locate_from_edge(v, self.starting_edges[0])?))
        }
    }

    /// Locates a quad-edge of a triangle touching or containing coordinate `p`
    /// (`QuadEdgeSubdivision::locate(const Coordinate&)`).
    #[inline]
    pub fn locate_coord(&mut self, p: &Coordinate) -> GeosResult<Option<QuadEdgeId>> {
        self.locate(&Vertex::from_coordinate(*p))
    }

    /// Locates the directed edge from `p0` to `p1`, if present in the subdivision
    /// (`QuadEdgeSubdivision::locate(const Coordinate&, const Coordinate&)`).
    pub fn locate_edge(
        &mut self,
        p0: &Coordinate,
        p1: &Coordinate,
    ) -> GeosResult<Option<QuadEdgeId>> {
        let Some(e) = self.locate(&Vertex::from_coordinate(*p0))? else {
            return Ok(None);
        };

        let mut base = e;
        if self.arena.dest(e).coordinate().equals_2d(p0) {
            base = e.sym();
        }
        if !self.arena.orig(base).coordinate().equals_2d(p0) {
            return Ok(None);
        }

        let mut loc_edge = base;
        loop {
            if self.arena.dest(loc_edge).coordinate().equals_2d(p1) {
                return Ok(Some(loc_edge));
            }
            loc_edge = self.arena.o_next(loc_edge);
            if loc_edge == base {
                break;
            }
        }
        Ok(None)
    }

    /// Inserts a new site `v` into the subdivision without enforcing the Delaunay condition
    /// (`QuadEdgeSubdivision::insertSite`).
    pub fn insert_site(&mut self, v: Vertex) -> GeosResult<QuadEdgeId> {
        let mut e = self
            .locate(&v)?
            .ok_or_else(|| GeosError::locate_failure("Could not locate vertex."))?;

        if v.equals_with_tolerance(self.arena.orig(e), self.tolerance)
            || v.equals_with_tolerance(self.arena.dest(e), self.tolerance)
        {
            return Ok(e);
        }

        let orig = *self.arena.orig(e);
        let mut base = self.make_edge(orig, v);
        self.arena.splice(base, e);
        let start_edge = base;
        loop {
            base = self.connect(e, base.sym());
            e = self.arena.o_prev(base);
            if self.arena.l_next(e) == start_edge {
                break;
            }
        }
        Ok(start_edge)
    }

    /// Tests whether edge `e` is incident on a frame triangle vertex
    /// (`QuadEdgeSubdivision::isFrameEdge`).
    #[inline]
    pub fn is_frame_edge(&self, e: QuadEdgeId) -> bool {
        self.is_frame_vertex(self.arena.orig(e)) || self.is_frame_vertex(self.arena.dest(e))
    }

    /// Tests whether edge `e` borders a frame triangle (`QuadEdgeSubdivision::isFrameBorderEdge`).
    #[inline]
    pub fn is_frame_border_edge(&self, e: QuadEdgeId) -> bool {
        let v_left_tri_other = self.arena.dest(self.arena.l_next(e));
        if self.is_frame_vertex(v_left_tri_other) {
            return true;
        }
        let v_right_tri_other = self.arena.dest(self.arena.l_next(e.sym()));
        self.is_frame_vertex(v_right_tri_other)
    }

    /// Tests whether vertex `v` is one of the 3 outer frame triangle vertices
    /// (`QuadEdgeSubdivision::isFrameVertex`).
    #[inline]
    pub fn is_frame_vertex(&self, v: &Vertex) -> bool {
        v.equals(&self.frame_vertex[0])
            || v.equals(&self.frame_vertex[1])
            || v.equals(&self.frame_vertex[2])
    }

    /// Tests whether coordinate `p` lies on edge `e` within `edge_coincidence_tolerance`
    /// (`QuadEdgeSubdivision::isOnEdge`).
    #[inline]
    pub fn is_on_edge(&self, e: QuadEdgeId, p: &Coordinate) -> bool {
        let seg = LineSegment::new(
            *self.arena.orig(e).coordinate(),
            *self.arena.dest(e).coordinate(),
        );
        seg.distance_point(p) < self.edge_coincidence_tolerance
    }

    /// Tests whether vertex `v` matches an endpoint of edge `e` within `tolerance`
    /// (`QuadEdgeSubdivision::isVertexOfEdge`).
    #[inline]
    pub fn is_vertex_of_edge(&self, e: QuadEdgeId, v: &Vertex) -> bool {
        v.equals_with_tolerance(self.arena.orig(e), self.tolerance)
            || v.equals_with_tolerance(self.arena.dest(e), self.tolerance)
    }

    /// Gets all primary quad-edges in the subdivision (`QuadEdgeSubdivision::getPrimaryEdges`).
    pub fn get_primary_edges(&mut self, include_frame: bool) -> Vec<QuadEdgeId> {
        let mut edges = Vec::new();
        let mut edge_stack = Vec::new();
        edge_stack.push(self.starting_edges[0]);

        self.prepare_visit();

        while let Some(edge) = edge_stack.pop() {
            if !self.arena.is_visited(edge) {
                let pri_qe = self.arena.get_primary(edge);

                if include_frame || !self.is_frame_edge(pri_qe) {
                    edges.push(pri_qe);
                }

                edge_stack.push(self.arena.o_next(edge));
                edge_stack.push(self.arena.o_next(edge.sym()));

                self.arena.set_visited(edge, true);
                self.arena.set_visited(edge.sym(), true);
            }
        }
        edges
    }

    // ------------------------------------------------------------------------
    // Visitors
    // ------------------------------------------------------------------------

    fn prepare_visit(&mut self) {
        if !self.visit_state_clean {
            self.arena.clear_visited();
        }
        self.visit_state_clean = false;
    }

    fn fetch_triangle_to_visit(
        &mut self,
        edge: QuadEdgeId,
        edge_stack: &mut Vec<QuadEdgeId>,
        include_frame: bool,
    ) -> Option<[QuadEdgeId; 3]> {
        let mut curr = edge;
        let mut tri_edges = [edge; 3];
        let mut edge_count: usize = 0;
        let mut is_frame = false;

        loop {
            if edge_count < 3 {
                tri_edges[edge_count] = curr;
            }

            if !include_frame && self.is_frame_edge(curr) {
                is_frame = true;
            }

            let sym = curr.sym();
            if !self.arena.is_visited(sym) {
                edge_stack.push(sym);
            }

            self.arena.set_visited(curr, true);

            edge_count += 1;
            curr = self.arena.l_next(curr);
            if curr == edge || self.arena.is_visited(curr) {
                break;
            }
        }

        if edge_count != 3 || (!include_frame && is_frame) {
            return None;
        }
        Some(tri_edges)
    }

    /// Visits every triangle in the subdivision using `tri_visitor`
    /// (`QuadEdgeSubdivision::visitTriangles`).
    pub fn visit_triangles<V: TriangleVisitor + ?Sized>(
        &mut self,
        tri_visitor: &mut V,
        include_frame: bool,
    ) {
        let mut edge_stack = Vec::new();
        edge_stack.push(self.starting_edges[0]);

        self.prepare_visit();

        while let Some(edge) = edge_stack.pop() {
            if !self.arena.is_visited(edge) {
                if let Some(tri_edges) =
                    self.fetch_triangle_to_visit(edge, &mut edge_stack, include_frame)
                {
                    tri_visitor.visit(&mut self.arena, tri_edges);
                }
            }
        }
    }

    /// Gets the closed 4-point coordinate sequence for each triangle in the subdivision
    /// (`QuadEdgeSubdivision::getTriangleCoordinates`).
    pub fn get_triangle_coordinates(&mut self, include_frame: bool) -> Vec<CoordinateSequence> {
        let mut tri_list = Vec::new();
        let mut visitor = TriangleCoordinatesVisitor {
            tri_coords: &mut tri_list,
        };
        self.visit_triangles(&mut visitor, include_frame);
        tri_list
    }

    // ------------------------------------------------------------------------
    // Geometry extraction (Delaunay & Voronoi)
    // ------------------------------------------------------------------------

    /// Gets all non-frame edges in the subdivision as a [`MultiLineString`]
    /// (`QuadEdgeSubdivision::getEdges(const GeometryFactory&)`).
    pub fn get_edges(&mut self, geom_fact: &GeometryFactory) -> GeosResult<MultiLineString> {
        let primary_edges = self.get_primary_edges(false);
        let mut lines = Vec::with_capacity(primary_edges.len());

        for qe in primary_edges {
            let c0 = *self.arena.orig(qe).coordinate();
            let c1 = *self.arena.dest(qe).coordinate();
            // Matches C++ CoordinateSequence(2u) (undeclared dim preserving Z if present).
            let coord_seq = CoordinateSequence::from_xyz(&[c0, c1]);
            lines.push(geom_fact.create_line_string(coord_seq)?);
        }

        Ok(geom_fact.create_multi_line_string(lines))
    }

    /// Gets all non-frame triangles in the subdivision as a [`GeometryCollection`] of
    /// triangular [`crate::geom::Polygon`]s (`QuadEdgeSubdivision::getTriangles`).
    pub fn get_triangles(&mut self, geom_fact: &GeometryFactory) -> GeosResult<GeometryCollection> {
        let tri_pts_list = self.get_triangle_coordinates(false);
        let mut tris = Vec::with_capacity(tri_pts_list.len());

        for coord_seq in tri_pts_list {
            let ring = geom_fact.create_linear_ring(coord_seq)?;
            let poly = geom_fact.create_polygon_shell(ring)?;
            tris.push(Geometry::Polygon(poly));
        }

        Ok(geom_fact.create_geometry_collection(tris))
    }

    /// Gets one edge per unique vertex in the subdivision (as edge origin)
    /// (`QuadEdgeSubdivision::getVertexUniqueEdges`).
    pub fn get_vertex_unique_edges(&self, include_frame: bool) -> Vec<QuadEdgeId> {
        let mut edges = Vec::new();
        let mut visited_vertices: HashSet<CoordKey2D> = HashSet::new();

        for idx in 0..self.arena.len() {
            let qe = QuadEdgeId::from_quartet(idx);
            if !self.arena.is_live(qe) {
                continue;
            }

            let v = self.arena.orig(qe);
            if visited_vertices.insert(v.key_2d()) && (include_frame || !self.is_frame_vertex(v)) {
                edges.push(qe);
            }

            let qd = qe.sym();
            let vd = self.arena.orig(qd);
            if visited_vertices.insert(vd.key_2d()) && (include_frame || !self.is_frame_vertex(vd))
            {
                edges.push(qd);
            }
        }

        edges
    }

    /// Computes the Voronoi diagram cells as a [`GeometryCollection`] of polygons
    /// (`QuadEdgeSubdivision::getVoronoiDiagram`).
    pub fn get_voronoi_diagram(
        &mut self,
        geom_fact: &GeometryFactory,
    ) -> GeosResult<GeometryCollection> {
        let cells = self.get_voronoi_cell_polygons(geom_fact)?;
        Ok(geom_fact.create_geometry_collection(cells))
    }

    /// Computes the Voronoi diagram cell boundaries as a [`MultiLineString`]
    /// (`QuadEdgeSubdivision::getVoronoiDiagramEdges`).
    pub fn get_voronoi_diagram_edges(
        &mut self,
        geom_fact: &GeometryFactory,
    ) -> GeosResult<MultiLineString> {
        let edges = self.get_voronoi_cell_edges(geom_fact)?;
        Ok(geom_fact.create_multi_line_string(edges))
    }

    /// Computes the Voronoi cell polygons paired with their originating site coordinates
    /// (`QuadEdgeSubdivision::getVoronoiCellPolygons` with safe site metadata).
    pub fn get_voronoi_cell_polygons_with_sites(
        &mut self,
        geom_fact: &GeometryFactory,
    ) -> GeosResult<Vec<VoronoiCell>> {
        let mut tricircum_visitor = TriangleCircumcentreVisitor;
        self.visit_triangles(&mut tricircum_visitor, true);

        let edges = self.get_vertex_unique_edges(false);
        let mut cells = Vec::with_capacity(edges.len());
        for qe in edges {
            cells.push(self.get_voronoi_cell_polygon_with_site(qe, geom_fact)?);
        }
        Ok(cells)
    }

    /// Computes the Voronoi cell polygons (`QuadEdgeSubdivision::getVoronoiCellPolygons`).
    pub fn get_voronoi_cell_polygons(
        &mut self,
        geom_fact: &GeometryFactory,
    ) -> GeosResult<Vec<Geometry>> {
        let cells = self.get_voronoi_cell_polygons_with_sites(geom_fact)?;
        Ok(cells.into_iter().map(|c| c.polygon).collect())
    }

    /// Computes the Voronoi cell boundary [`LineString`]s
    /// (`QuadEdgeSubdivision::getVoronoiCellEdges`).
    pub fn get_voronoi_cell_edges(
        &mut self,
        geom_fact: &GeometryFactory,
    ) -> GeosResult<Vec<LineString>> {
        let mut tricircum_visitor = TriangleCircumcentreVisitor;
        self.visit_triangles(&mut tricircum_visitor, true);

        let edges = self.get_vertex_unique_edges(false);
        let mut cells = Vec::with_capacity(edges.len());
        for qe in edges {
            cells.push(self.get_voronoi_cell_edge(qe, geom_fact)?);
        }
        Ok(cells)
    }

    fn collect_voronoi_cell_coords(&self, start_qe: QuadEdgeId) -> CoordinateSequence {
        let mut cell_pts = CoordinateSequence::new();
        let mut curr = start_qe;
        let max_steps = self.arena.len().saturating_mul(4).max(1);
        let mut steps = 0usize;

        loop {
            let cc = *self.arena.orig(curr.rot()).coordinate();
            if cell_pts.is_empty() || cell_pts.back_xyz() != Some(cc) {
                cell_pts.push(cc);
            }
            curr = self.arena.o_prev(curr);
            steps += 1;
            if curr == start_qe || steps > max_steps {
                break;
            }
        }

        // Close the ring
        if cell_pts.front_xyz() != cell_pts.back_xyz() {
            cell_pts.close_ring(false);
        }
        cell_pts
    }

    /// Gets the Voronoi cell polygon and site coordinate around `orig(qe)`
    /// (`QuadEdgeSubdivision::getVoronoiCellPolygon`).
    ///
    /// Assumes triangle circumcentres have been populated on dual edge origins
    /// (as done by [`Self::get_voronoi_cell_polygons_with_sites`]).
    pub fn get_voronoi_cell_polygon_with_site(
        &self,
        qe: QuadEdgeId,
        geom_fact: &GeometryFactory,
    ) -> GeosResult<VoronoiCell> {
        let mut cell_pts = self.collect_voronoi_cell_coords(qe);
        if cell_pts.len() < 4 {
            if let Some(last) = cell_pts.back_xyz() {
                cell_pts.push(last);
            }
        }
        let ring = geom_fact.create_linear_ring(cell_pts)?;
        let poly = geom_fact.create_polygon_shell(ring)?;
        let site = *self.arena.orig(qe).coordinate();
        Ok(VoronoiCell {
            site,
            polygon: Geometry::Polygon(poly),
        })
    }

    /// Gets the Voronoi cell polygon around `orig(qe)` (`QuadEdgeSubdivision::getVoronoiCellPolygon`).
    pub fn get_voronoi_cell_polygon(
        &self,
        qe: QuadEdgeId,
        geom_fact: &GeometryFactory,
    ) -> GeosResult<Geometry> {
        Ok(self
            .get_voronoi_cell_polygon_with_site(qe, geom_fact)?
            .polygon)
    }

    /// Gets the Voronoi cell boundary [`LineString`] around `orig(qe)`
    /// (`QuadEdgeSubdivision::getVoronoiCellEdge`).
    pub fn get_voronoi_cell_edge(
        &self,
        qe: QuadEdgeId,
        geom_fact: &GeometryFactory,
    ) -> GeosResult<LineString> {
        let cell_pts = self.collect_voronoi_cell_coords(qe);
        geom_fact.create_line_string(cell_pts)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;

    #[test]
    fn null_envelope_rejected() {
        let err = QuadEdgeSubdivision::new(&Envelope::NULL, 0.0)
            .err()
            .unwrap();
        assert!(matches!(err, GeosError::IllegalArgument(_)));
    }

    #[test]
    fn frame_construction_predicates_and_triangle_edges() {
        let env = Envelope::from_xy(0.0, 10.0, 0.0, 10.0);
        let mut subdiv = QuadEdgeSubdivision::new(&env, 0.0).unwrap();

        assert_eq!(subdiv.tolerance(), 0.0);
        assert_eq!(subdiv.edges().len(), 3);
        assert!(subdiv.envelope().contains(&env));

        let start = subdiv.starting_edges()[0];
        let tri = subdiv.triangle_edges(start).unwrap();
        assert_eq!(tri, *subdiv.starting_edges());

        // All 3 frame edges are frame edges and their endpoints are frame vertices
        for &e in subdiv.starting_edges() {
            assert!(subdiv.is_frame_edge(e));
            assert!(subdiv.is_frame_vertex(subdiv.arena().orig(e)));
        }

        // Primary edges: 3 with frame, 0 without frame
        assert_eq!(subdiv.get_primary_edges(true).len(), 3);
        assert_eq!(subdiv.get_primary_edges(false).len(), 0);

        // Triangles: 2 with frame (inner CCW frame triangle + outer CW frame triangle), 0 without
        assert_eq!(subdiv.get_triangle_coordinates(true).len(), 2);
        assert_eq!(subdiv.get_triangle_coordinates(false).len(), 0);
    }

    #[test]
    fn insert_sites_locate_edges_and_extract_geometry() {
        let env = Envelope::from_xy(0.0, 10.0, 0.0, 10.0);
        let mut subdiv = QuadEdgeSubdivision::new(&env, 0.0).unwrap();

        // Insert a triangle of 3 sites + 1 interior site
        let pts = [
            Vertex::new_xyz(0.0, 0.0, 1.0),
            Vertex::new_xyz(10.0, 0.0, 2.0),
            Vertex::new_xyz(5.0, 10.0, 3.0),
            Vertex::new_xyz(5.0, 3.0, 4.0),
        ];
        for v in pts {
            subdiv.insert_site(v).unwrap();
        }

        // Locate each inserted vertex
        for v in pts {
            let e = subdiv.locate(&v).unwrap().unwrap();
            assert!(
                v.equals(subdiv.arena().orig(e)) || v.equals(subdiv.arena().dest(e)),
                "located edge should be incident on {v}"
            );
        }

        // Locate edge between (0,0) and (10,0)
        let e01 = subdiv
            .locate_edge(&Coordinate::new(0.0, 0.0), &Coordinate::new(10.0, 0.0))
            .unwrap();
        assert!(e01.is_some());
        let e01 = e01.unwrap();
        assert!(subdiv.arena().orig(e01).equals(&pts[0]));
        assert!(subdiv.arena().dest(e01).equals(&pts[1]));
        assert!(subdiv.is_frame_border_edge(e01));

        // Non-existent vertex returns None from locate_edge
        assert!(subdiv
            .locate_edge(&Coordinate::new(1.23, 4.56), &Coordinate::new(10.0, 0.0))
            .unwrap()
            .is_none());

        // Non-frame unique vertices == 4, with frame == 7
        assert_eq!(subdiv.get_vertex_unique_edges(false).len(), 4);
        assert_eq!(subdiv.get_vertex_unique_edges(true).len(), 7);

        // Extract edges and triangles (preserving Z values)
        let gf = GeometryFactory::new();
        let mls = subdiv.get_edges(&gf).unwrap();
        assert_eq!(mls.num_geometries(), 6);
        assert!(mls.has_z());

        let tris = subdiv.get_triangles(&gf).unwrap();
        assert_eq!(tris.num_geometries(), 3);
        let total_area: f64 = (0..tris.num_geometries())
            .map(|i| tris.geometry_n(i).unwrap().area())
            .sum();
        assert!((total_area - 50.0).abs() < 1e-10);
    }

    #[test]
    fn voronoi_cells_and_edges_with_sites() {
        // Simple 4-point diamond forming a valid Delaunay configuration around (5, 5)
        let env = Envelope::from_xy(0.0, 10.0, 0.0, 10.0);
        let mut subdiv = QuadEdgeSubdivision::new(&env, 0.0).unwrap();

        let sites = [
            Vertex::new(0.0, 0.0),
            Vertex::new(10.0, 0.0),
            Vertex::new(10.0, 10.0),
            Vertex::new(0.0, 10.0),
            Vertex::new(5.0, 5.0),
        ];
        for v in sites {
            subdiv.insert_site(v).unwrap();
        }

        let gf = GeometryFactory::new();
        let cells = subdiv.get_voronoi_cell_polygons_with_sites(&gf).unwrap();
        assert_eq!(cells.len(), sites.len());

        // Every cell polygon has positive area and matches its site
        for cell in &cells {
            assert!(cell.polygon.area() > 0.0);
            assert!(sites.iter().any(|s| s.coordinate().equals_2d(&cell.site)));
        }

        let diagram = subdiv.get_voronoi_diagram(&gf).unwrap();
        assert_eq!(diagram.num_geometries(), sites.len());

        let edges = subdiv.get_voronoi_diagram_edges(&gf).unwrap();
        assert_eq!(edges.num_geometries(), sites.len());
    }

    #[test]
    fn tolerance_edge_coincidence_remove_and_locate_failure() {
        let env = Envelope::from_xy(0.0, 10.0, 0.0, 10.0);
        let mut subdiv = QuadEdgeSubdivision::new(&env, 0.1).unwrap();

        let a = Vertex::new(0.0, 0.0);
        let b = Vertex::new(10.0, 0.0);
        let c = Vertex::new(5.0, 10.0);
        subdiv.insert_site(a).unwrap();
        subdiv.insert_site(b).unwrap();
        subdiv.insert_site(c).unwrap();

        // Point within tolerance of `a` is recognized as existing vertex
        let near_a = Vertex::new(0.05, 0.0);
        let e_before = subdiv.edges().len();
        let e_dup = subdiv.insert_site(near_a).unwrap();
        assert_eq!(subdiv.edges().len(), e_before);
        assert!(subdiv.is_vertex_of_edge(e_dup, &near_a));

        // Edge coincidence check (`tolerance / 1000 = 1e-4`)
        let ab = subdiv
            .locate_edge(&Coordinate::new(0.0, 0.0), &Coordinate::new(10.0, 0.0))
            .unwrap()
            .unwrap();
        assert!(subdiv.is_on_edge(ab, &Coordinate::new(5.0, 1e-5)));
        assert!(!subdiv.is_on_edge(ab, &Coordinate::new(5.0, 1e-2)));

        // Removing an edge marks it dead and keeps get_vertex_unique_edges returning only live edges
        subdiv.remove(ab);
        assert!(!subdiv.arena().is_live(ab));
        for qe in subdiv.get_vertex_unique_edges(true) {
            assert!(subdiv.arena().is_live(qe));
        }

        // Point far outside the frame triangle returns LocateFailure instead of looping forever
        let far_out = Vertex::new(1e9, 1e9);
        let err = subdiv.locate(&far_out).unwrap_err();
        assert!(matches!(err, GeosError::LocateFailure(_)));
    }

    #[test]
    fn custom_locator_and_fn_triangle_visitor() {
        struct AlwaysStartLocator;
        impl QuadEdgeLocator for AlwaysStartLocator {
            fn locate(
                &mut self,
                subdiv: &QuadEdgeSubdivision,
                v: &Vertex,
            ) -> GeosResult<Option<QuadEdgeId>> {
                Ok(Some(
                    subdiv.locate_from_edge(v, subdiv.starting_edges()[0])?,
                ))
            }
        }

        let env = Envelope::from_xy(0.0, 4.0, 0.0, 4.0);
        let mut subdiv = QuadEdgeSubdivision::new(&env, 0.0).unwrap();
        subdiv.set_locator(Box::new(AlwaysStartLocator));

        subdiv
            .insert_site(Vertex::from(CoordinateXY::new(1.0, 1.0)))
            .unwrap();
        subdiv
            .insert_site(Vertex::from(CoordinateXY::new(3.0, 1.0)))
            .unwrap();
        subdiv
            .insert_site(Vertex::from(CoordinateXY::new(2.0, 3.0)))
            .unwrap();

        let mut count = 0usize;
        let mut visitor = FnTriangleVisitor::new(|arena, tri| {
            assert_eq!(arena.l_next(tri[0]), tri[1]);
            assert_eq!(arena.l_next(tri[1]), tri[2]);
            assert_eq!(arena.l_next(tri[2]), tri[0]);
            count += 1;
        });
        subdiv.visit_triangles(&mut visitor, false);
        assert_eq!(count, 1);

        // Visiting a second time resets visited flags properly
        count = 0;
        let mut visitor2 = FnTriangleVisitor::new(|_, _| count += 1);
        subdiv.visit_triangles(&mut visitor2, false);
        assert_eq!(count, 1);
    }

    #[test]
    fn get_triangle_edges_rejects_non_triangle_face() {
        let mut arena = QuadEdgeArena::new();
        let ab = arena.make_edge(Vertex::new(0.0, 0.0), Vertex::new(1.0, 0.0));
        let bc = arena.make_edge(Vertex::new(1.0, 0.0), Vertex::new(1.0, 1.0));
        let cd = arena.make_edge(Vertex::new(1.0, 1.0), Vertex::new(0.0, 1.0));
        let da = arena.make_edge(Vertex::new(0.0, 1.0), Vertex::new(0.0, 0.0));
        arena.splice(ab.sym(), bc);
        arena.splice(bc.sym(), cd);
        arena.splice(cd.sym(), da);
        arena.splice(da.sym(), ab);

        let err = QuadEdgeSubdivision::get_triangle_edges(&arena, ab).unwrap_err();
        assert!(matches!(err, GeosError::IllegalArgument(_)));
    }
}
