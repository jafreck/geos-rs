//! Safe arena-indexed line dissolution matching GEOS 3.15.1 (`geos::dissolve`):
//! - [`DissolveEdgeData`] and [`DissolveHalfEdge`]
//! - [`DissolveEdgeGraph`]
//! - [`LineDissolver`]

use std::ops::{Deref, DerefMut};

use crate::core::CoordinateSequence;
use crate::geom::util::apply_component_filter_ro;
use crate::geom::{
    FnGeometryComponentFilter, Geometry, GeometryFactory, GeometryRef, LineString, LinearRing,
};

use crate::planargraph::edgegraph::{EdgeGraph, HalfEdge, HalfEdgeId, MarkedEdge};

// ============================================================================
// DissolveHalfEdge & DissolveEdgeGraph
// ============================================================================

/// Payload for [`DissolveHalfEdge`] storing both mark and start-segment flags.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct DissolveEdgeData {
    is_marked: bool,
    is_start: bool,
}

impl DissolveEdgeData {
    /// Creates default unmarked, non-start [`DissolveEdgeData`].
    #[inline]
    pub const fn new() -> Self {
        Self {
            is_marked: false,
            is_start: false,
        }
    }

    /// Returns `true` if this half-edge has been marked during traversal.
    #[inline]
    pub const fn is_marked(&self) -> bool {
        self.is_marked
    }

    /// Marks this half-edge (`is_marked = true`).
    #[inline]
    pub fn mark(&mut self) {
        self.is_marked = true;
    }

    /// Sets the mark flag on this half-edge.
    #[inline]
    pub fn set_mark(&mut self, is_marked: bool) {
        self.is_marked = is_marked;
    }

    /// Tests whether this edge is the starting segment of an input `LineString`
    /// (`DissolveHalfEdge::isStart`).
    #[inline]
    pub const fn is_start(&self) -> bool {
        self.is_start
    }

    /// Marks this edge as the starting segment of an input `LineString`
    /// (`DissolveHalfEdge::setStart`).
    #[inline]
    pub fn set_start(&mut self) {
        self.is_start = true;
    }
}

impl MarkedEdge for DissolveEdgeData {
    #[inline]
    fn is_marked(&self) -> bool {
        self.is_marked
    }

    #[inline]
    fn set_mark(&mut self, is_marked: bool) {
        self.is_marked = is_marked;
    }
}

/// A half-edge used by [`DissolveEdgeGraph`] and [`LineDissolver`]
/// (`geos::dissolve::DissolveHalfEdge`).
pub type DissolveHalfEdge = HalfEdge<DissolveEdgeData>;

impl DissolveHalfEdge {
    /// Tests whether this half-edge is marked.
    #[inline]
    pub const fn is_marked(&self) -> bool {
        self.data().is_marked
    }

    /// Marks this half-edge.
    #[inline]
    pub fn mark(&mut self) {
        self.data_mut().is_marked = true;
    }

    /// Sets the mark flag on this half-edge.
    #[inline]
    pub fn set_mark(&mut self, is_marked: bool) {
        self.data_mut().is_marked = is_marked;
    }

    /// Tests whether this half-edge is the starting segment in a `LineString` being dissolved
    /// (`DissolveHalfEdge::isStart`).
    #[inline]
    pub const fn is_start(&self) -> bool {
        self.data().is_start
    }

    /// Sets this half-edge as the starting segment of an input `LineString`
    /// (`DissolveHalfEdge::setStart`).
    #[inline]
    pub fn set_start(&mut self) {
        self.data_mut().is_start = true;
    }
}

/// An [`EdgeGraph`] specialized with [`DissolveHalfEdge`] elements
/// (`geos::dissolve::DissolveEdgeGraph`).
#[derive(Debug, Clone, Default)]
pub struct DissolveEdgeGraph {
    graph: EdgeGraph<DissolveEdgeData>,
}

impl DissolveEdgeGraph {
    /// Creates an empty [`DissolveEdgeGraph`].
    #[inline]
    pub fn new() -> Self {
        Self {
            graph: EdgeGraph::new(),
        }
    }

    /// Tests whether half-edge `e` is marked as a starting segment.
    #[inline]
    pub fn is_start(&self, e: HalfEdgeId) -> bool {
        self.graph.edge(e).is_start()
    }

    /// Marks half-edge `e` as a starting segment.
    #[inline]
    pub fn set_start(&mut self, e: HalfEdgeId) {
        self.graph.edge_mut(e).set_start();
    }

    /// Returns a shared reference to the underlying [`EdgeGraph`].
    #[inline]
    pub const fn as_graph(&self) -> &EdgeGraph<DissolveEdgeData> {
        &self.graph
    }

    /// Returns a mutable reference to the underlying [`EdgeGraph`].
    #[inline]
    pub fn as_graph_mut(&mut self) -> &mut EdgeGraph<DissolveEdgeData> {
        &mut self.graph
    }

    /// Consumes this wrapper and returns the underlying [`EdgeGraph`].
    #[inline]
    pub fn into_inner(self) -> EdgeGraph<DissolveEdgeData> {
        self.graph
    }
}

impl Deref for DissolveEdgeGraph {
    type Target = EdgeGraph<DissolveEdgeData>;

    #[inline]
    fn deref(&self) -> &Self::Target {
        &self.graph
    }
}

impl DerefMut for DissolveEdgeGraph {
    #[inline]
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.graph
    }
}

// ============================================================================
// LineDissolver
// ============================================================================

/// Dissolves the linear components from one or more [`Geometry`] values into a set of
/// maximal-length [`LineString`]s in which every unique segment appears once only
/// (`geos::dissolve::LineDissolver`).
///
/// Output linestrings run between node vertices (vertices of degree 1 or degree >= 3),
/// or form closed rings for pure isolated degree-2 loops. This algorithm does **not**
/// node crossing segments.
#[derive(Debug, Clone, Default)]
pub struct LineDissolver {
    result: Option<Geometry>,
    factory: Option<GeometryFactory>,
    graph: DissolveEdgeGraph,
    lines: Vec<LineString>,
    node_edge_stack: Vec<HalfEdgeId>,
    ring_start_edge: Option<HalfEdgeId>,
    construct_z: bool,
    construct_m: bool,
}

impl LineDissolver {
    /// Creates a new [`LineDissolver`].
    #[inline]
    pub fn new() -> Self {
        Self::default()
    }

    /// Dissolves the linear components in `geom` (`LineDissolver::dissolve`).
    pub fn dissolve(geom: &Geometry) -> Geometry {
        let mut dissolver = Self::new();
        dissolver.add(geom);
        dissolver.into_result()
    }

    /// Adds a [`Geometry`] to be dissolved (`LineDissolver::add(const Geometry*)`).
    ///
    /// Any dimension of geometry may be added; constituent `LineString` and `LinearRing`
    /// components are extracted (including `Polygon` shells and holes).
    pub fn add(&mut self, geometry: &Geometry) {
        self.add_ref(geometry.as_ref());
    }

    /// Adds a borrowed [`GeometryRef`] to be dissolved.
    pub fn add_ref(&mut self, geometry: GeometryRef<'_>) {
        if self.factory.is_none() {
            self.factory = Some(geometry.factory());
        }

        let mut filter = FnGeometryComponentFilter::new(|g| match g {
            GeometryRef::LineString(ls) => self.add_line_string(ls),
            GeometryRef::LinearRing(lr) => self.add_linear_ring(lr),
            _ => {}
        });
        apply_component_filter_ro(geometry, &mut filter);
    }

    /// Adds multiple geometries to be dissolved (`LineDissolver::add(vector<const Geometry*>)`).
    pub fn add_geometries<'a>(&mut self, geometries: impl IntoIterator<Item = &'a Geometry>) {
        for geom in geometries {
            self.add(geom);
        }
    }

    /// Adds a [`LineString`] to be dissolved (`LineDissolver::add(const LineString*)`).
    pub fn add_line_string(&mut self, line_string: &LineString) {
        if self.factory.is_none() {
            self.factory = Some(line_string.factory());
        }
        self.add_sequence(line_string.coordinates_ro());
    }

    /// Adds a [`LinearRing`] to be dissolved.
    pub fn add_linear_ring(&mut self, linear_ring: &LinearRing) {
        if self.factory.is_none() {
            self.factory = Some(linear_ring.factory());
        }
        self.add_sequence(linear_ring.coordinates_ro());
    }

    fn add_sequence(&mut self, seq: &CoordinateSequence) {
        self.construct_z |= seq.has_z();
        self.construct_m |= seq.has_m();

        let mut done_start = false;
        for i in 1..seq.len() {
            let orig = seq.get_xyzm(i - 1);
            let dest = seq.get_xyzm(i);
            let Some(e) = self.graph.add_edge(orig, dest) else {
                // Skip zero-length edges
                continue;
            };
            // Record source initial segments so isolated rings preserve start vertex and direction.
            if !done_start {
                self.graph.set_start(e);
                done_start = true;
            }
        }
    }

    /// Computes (if not already computed) and returns the dissolved geometry
    /// (`LineDissolver::getResult`).
    pub fn get_result(&mut self) -> Geometry {
        if self.result.is_none() {
            self.compute_result();
        }
        self.result
            .as_ref()
            .expect("compute_result populates self.result")
            .clone()
    }

    /// Consumes this dissolver, computes the dissolved geometry if needed, and returns it
    /// without cloning.
    pub fn into_result(mut self) -> Geometry {
        if self.result.is_none() {
            self.compute_result();
        }
        self.result.expect("compute_result populates self.result")
    }

    fn compute_result(&mut self) {
        let edges = self.graph.get_vertex_edges();
        for e in edges {
            if self.graph.is_marked(e) {
                continue;
            }
            self.process(e);
        }

        let factory = self.factory.unwrap_or_default();
        let lines = std::mem::take(&mut self.lines);
        self.result = Some(factory.build_geometry_from_line_strings(lines));
    }

    fn process(&mut self, e: HalfEdgeId) {
        // If edge is in a pure ring (prev_node == None), start from this edge.
        let e_node = self.graph.prev_node(e).unwrap_or(e);
        self.stack_edges(e_node);
        // Extract lines from node edges on stack.
        self.build_lines();
    }

    /// Pushes all unmarked edges around `node`'s origin onto the stack.
    fn stack_edges(&mut self, node: HalfEdgeId) {
        let mut e = node;
        loop {
            if !self.graph.is_marked(e) {
                self.node_edge_stack.push(e);
            }
            e = self.graph.o_next(e);
            if e == node {
                break;
            }
        }
    }

    /// Extracts lines initiated by each unmarked edge on `node_edge_stack`.
    fn build_lines(&mut self) {
        while let Some(e) = self.node_edge_stack.pop() {
            if self.graph.is_marked(e) {
                continue;
            }
            self.build_line(e);
        }
    }

    /// Updates `ring_start_edge` if `e` (or its symmetric edge) is a start segment with a
    /// lexicographically smaller origin coordinate.
    fn update_ring_start_edge(&mut self, mut e: HalfEdgeId) {
        if !self.graph.is_start(e) {
            e = self.graph.sym(e);
            if !self.graph.is_start(e) {
                return;
            }
        }
        match self.ring_start_edge {
            None => {
                self.ring_start_edge = Some(e);
            }
            Some(current) => {
                if self.graph.orig(e).compare_to(&self.graph.orig(current)) < 0 {
                    self.ring_start_edge = Some(e);
                }
            }
        }
    }

    /// Builds a maximal dissolved line starting from `e_start`, or delegates to
    /// [`Self::build_ring`] if the chain closes back onto `e_start` as a pure ring.
    fn build_line(&mut self, e_start: HalfEdgeId) {
        let mut line = CoordinateSequence::with_zm(0, self.construct_z, self.construct_m);
        let mut e = e_start;
        self.ring_start_edge = None;

        self.graph.mark_both(e);
        line.push_unique(self.graph.orig(e), false);

        // Scan along the degree-2 chain until a node (degree != 2) or loop closure is reached.
        while self.graph.degree(self.graph.sym(e)) == 2 {
            self.update_ring_start_edge(e);
            let e_next = self.graph.next(e);
            // Check if edges form a pure ring.
            if e_next == e_start {
                let start_ring = self.ring_start_edge.unwrap_or(e_start);
                self.build_ring(start_ring);
                return;
            }

            // Add point to line and advance to next edge.
            line.push_unique(self.graph.orig(e_next), false);

            e = e_next;
            self.graph.mark_both(e);
        }

        // Add final node coordinate.
        line.push_unique(self.graph.dest(e), false);

        // Queue up remaining edges incident to the final node.
        let end_node = self.graph.sym(e);
        self.stack_edges(end_node);

        // Store the scanned line.
        self.add_line(line);
    }

    /// Builds a closed dissolved ring starting from `e_start_ring`.
    fn build_ring(&mut self, e_start_ring: HalfEdgeId) {
        let mut line = CoordinateSequence::with_zm(0, self.construct_z, self.construct_m);
        let mut e = e_start_ring;

        line.push_unique(self.graph.orig(e), false);

        while self.graph.degree(self.graph.sym(e)) == 2 {
            let e_next = self.graph.next(e);
            if e_next == e_start_ring {
                break;
            }
            line.push_unique(self.graph.orig(e_next), false);
            e = e_next;
        }

        line.push_unique(self.graph.dest(e), false);
        self.add_line(line);
    }

    fn add_line(&mut self, cs: CoordinateSequence) {
        let factory = self.factory.unwrap_or_default();
        let ls = factory
            .create_line_string(cs)
            .expect("dissolved line always contains at least 2 coordinates");
        self.lines.push(ls);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{Coordinate, CoordinateXY, CoordinateXYM, CoordinateXYZM};
    use crate::geom::GeometryTypeId;

    fn xy(x: f64, y: f64) -> CoordinateXY {
        CoordinateXY::new(x, y)
    }

    fn make_line(gf: &GeometryFactory, pts: &[(f64, f64)]) -> Geometry {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| xy(x, y)).collect();
        gf.create_line_string(CoordinateSequence::from_xy(&coords))
            .unwrap()
            .into()
    }

    fn make_poly(gf: &GeometryFactory, pts: &[(f64, f64)]) -> Geometry {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| xy(x, y)).collect();
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&coords))
            .unwrap()
            .into()
    }

    fn extract_line_coords(geom: &Geometry) -> Vec<Vec<CoordinateXY>> {
        match geom {
            Geometry::LineString(ls) => vec![ls.coordinates_ro().to_vec_xy()],
            Geometry::MultiLineString(mls) => mls
                .geometries()
                .iter()
                .map(|ls| ls.coordinates_ro().to_vec_xy())
                .collect(),
            Geometry::GeometryCollection(gc) if gc.is_empty() => vec![],
            other => panic!("unexpected geometry type: {:?}", other.geometry_type_id()),
        }
    }

    #[test]
    fn dissolve_empty_points_and_zero_length_lines() {
        let gf = GeometryFactory::with_srid(4326);

        // Empty dissolver without adding anything returns empty GeometryCollection
        let mut empty_d = LineDissolver::new();
        let res = empty_d.get_result();
        assert_eq!(res.geometry_type_id(), GeometryTypeId::GeometryCollection);
        assert!(res.is_empty());

        // Point geometry yields empty GeometryCollection preserving factory SRID
        let pt: Geometry = gf.create_point_xy(xy(1.0, 2.0)).into();
        let res_pt = LineDissolver::dissolve(&pt);
        assert_eq!(
            res_pt.geometry_type_id(),
            GeometryTypeId::GeometryCollection
        );
        assert!(res_pt.is_empty());
        assert_eq!(res_pt.srid(), 4326);

        // Zero-length LineString yields empty GeometryCollection
        let zero = make_line(&gf, &[(5.0, 5.0), (5.0, 5.0), (5.0, 5.0)]);
        let res_zero = LineDissolver::dissolve(&zero);
        assert!(res_zero.is_empty());
    }

    #[test]
    fn dissolve_single_and_overlapping_collinear_chains() {
        let gf = GeometryFactory::new();

        // Overlapping forward and reverse segments merge into one maximal chain
        let l1 = make_line(&gf, &[(0.0, 0.0), (1.0, 0.0), (2.0, 0.0)]);
        let mut d = LineDissolver::new();
        d.add(&l1);
        d.add(&make_line(&gf, &[(2.0, 0.0), (1.0, 0.0)]));
        d.add(&make_line(&gf, &[(2.0, 0.0), (3.0, 0.0)]));
        let res = d.into_result().normalized();

        let expected =
            make_line(&gf, &[(0.0, 0.0), (1.0, 0.0), (2.0, 0.0), (3.0, 0.0)]).normalized();
        assert!(res.equals_exact_zero(&expected));

        // Backtrack spike dissolves duplicate reversed segment
        let spike = make_line(&gf, &[(0.0, 0.0), (1.0, 0.0), (0.0, 0.0)]);
        let res_spike = LineDissolver::dissolve(&spike).normalized();
        assert!(
            res_spike.equals_exact_zero(&make_line(&gf, &[(0.0, 0.0), (1.0, 0.0)]).normalized())
        );

        // Leading zero-length segment before a ring still records the first valid segment as start
        let ring_with_dup_start = make_line(
            &gf,
            &[
                (1.0, 1.0),
                (1.0, 1.0),
                (0.0, 1.0),
                (0.0, 0.0),
                (1.0, 0.0),
                (1.0, 1.0),
            ],
        );
        let res_ring = LineDissolver::dissolve(&ring_with_dup_start);
        assert_eq!(
            extract_line_coords(&res_ring),
            vec![vec![
                xy(1.0, 1.0),
                xy(0.0, 1.0),
                xy(0.0, 0.0),
                xy(1.0, 0.0),
                xy(1.0, 1.0),
            ]]
        );
    }

    #[test]
    fn dissolve_figure_eight_and_multiple_disconnected_components() {
        let gf = GeometryFactory::new();

        // Figure-8: two triangles touching at degree-4 vertex (0,0)
        let left = make_line(&gf, &[(0.0, 0.0), (-1.0, 1.0), (-1.0, -1.0), (0.0, 0.0)]);
        let right = make_line(&gf, &[(0.0, 0.0), (1.0, 1.0), (1.0, -1.0), (0.0, 0.0)]);
        // Isolated segment far away
        let isolated = make_line(&gf, &[(10.0, 10.0), (11.0, 10.0)]);

        let mut d = LineDissolver::new();
        d.add_geometries([&left, &right, &isolated]);
        let res = d.into_result();
        assert_eq!(res.geometry_type_id(), GeometryTypeId::MultiLineString);
        assert_eq!(res.num_geometries(), 3);
        let total_segs: usize = extract_line_coords(&res).iter().map(|c| c.len() - 1).sum();
        assert_eq!(total_segs, 7); // 3 + 3 + 1
    }

    #[test]
    fn dissolve_adjacent_polygons_removes_shared_edge_duplication() {
        let gf = GeometryFactory::new();
        let sq1 = make_poly(
            &gf,
            &[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)],
        );
        let sq2 = make_poly(
            &gf,
            &[(1.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0), (1.0, 0.0)],
        );
        let gc: Geometry = gf.create_geometry_collection(vec![sq1, sq2]).into();

        let res = LineDissolver::dissolve(&gc).normalized();
        let expected = Geometry::MultiLineString(gf.create_multi_line_string(vec![
            gf.create_line_string(CoordinateSequence::from_xy(&[
                xy(1.0, 0.0),
                xy(0.0, 0.0),
                xy(0.0, 1.0),
                xy(1.0, 1.0),
            ]))
            .unwrap(),
            gf.create_line_string(CoordinateSequence::from_xy(&[
                xy(1.0, 0.0),
                xy(1.0, 1.0),
            ]))
            .unwrap(),
            gf.create_line_string(CoordinateSequence::from_xy(&[
                xy(1.0, 0.0),
                xy(2.0, 0.0),
                xy(2.0, 1.0),
                xy(1.0, 1.0),
            ]))
            .unwrap(),
        ]))
        .normalized();

        assert!(res.equals_exact_zero(&expected));
        // Total unique segment count = 7 (3 + 1 + 3)
        let segs: usize = extract_line_coords(&res).iter().map(|c| c.len() - 1).sum();
        assert_eq!(segs, 7);
    }

    #[test]
    fn dissolve_isolated_ring_preserves_start_vertex_and_orientation() {
        let gf = GeometryFactory::new();

        // Single ring starting at (1,1) going CW: (1,1)->(0,1)->(0,0)->(1,0)->(1,1)
        let ring = make_line(
            &gf,
            &[(1.0, 1.0), (0.0, 1.0), (0.0, 0.0), (1.0, 0.0), (1.0, 1.0)],
        );
        let res = LineDissolver::dissolve(&ring);
        assert_eq!(res.geometry_type_id(), GeometryTypeId::LineString);
        assert_eq!(
            extract_line_coords(&res),
            vec![vec![
                xy(1.0, 1.0),
                xy(0.0, 1.0),
                xy(0.0, 0.0),
                xy(1.0, 0.0),
                xy(1.0, 1.0),
            ]]
        );

        // Ring built from two halves: canonical start is lowest start origin (0,0)
        let half1 = make_line(&gf, &[(1.0, 1.0), (0.0, 1.0), (0.0, 0.0)]);
        let half2 = make_line(&gf, &[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0)]);
        let mut d = LineDissolver::new();
        d.add_geometries([&half1, &half2]);
        let res2 = d.into_result();
        assert_eq!(res2.geometry_type_id(), GeometryTypeId::LineString);
        assert_eq!(
            extract_line_coords(&res2),
            vec![vec![
                xy(0.0, 0.0),
                xy(1.0, 0.0),
                xy(1.0, 1.0),
                xy(0.0, 1.0),
                xy(0.0, 0.0),
            ]]
        );
    }

    #[test]
    fn dissolve_lollipop_and_y_junction_and_polygon_with_hole() {
        let gf = GeometryFactory::new();

        // Lollipop: tail (0,0)-(1,0) attached to loop (1,0)-(2,0)-(2,1)-(1,1)-(1,0)
        let lollipop = make_line(
            &gf,
            &[
                (0.0, 0.0),
                (1.0, 0.0),
                (2.0, 0.0),
                (2.0, 1.0),
                (1.0, 1.0),
                (1.0, 0.0),
            ],
        );
        let res = LineDissolver::dissolve(&lollipop).normalized();
        let expected = Geometry::MultiLineString(gf.create_multi_line_string(vec![
            gf.create_line_string(CoordinateSequence::from_xy(&[
                xy(0.0, 0.0),
                xy(1.0, 0.0),
            ]))
            .unwrap(),
            gf.create_line_string(CoordinateSequence::from_xy(&[
                xy(1.0, 0.0),
                xy(2.0, 0.0),
                xy(2.0, 1.0),
                xy(1.0, 1.0),
                xy(1.0, 0.0),
            ]))
            .unwrap(),
        ]))
        .normalized();
        assert!(res.equals_exact_zero(&expected));

        // Y-junction: 3 rays meeting at (0,0)
        let mut d = LineDissolver::new();
        d.add(&make_line(&gf, &[(-1.0, 0.0), (0.0, 0.0), (1.0, 1.0)]));
        d.add(&make_line(&gf, &[(0.0, 0.0), (1.0, -1.0)]));
        let y_res = d.into_result();
        assert_eq!(y_res.geometry_type_id(), GeometryTypeId::MultiLineString);
        assert_eq!(y_res.num_geometries(), 3);

        // Polygon with hole yields 2 dissolved rings
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                xy(0.0, 0.0),
                xy(10.0, 0.0),
                xy(10.0, 10.0),
                xy(0.0, 10.0),
                xy(0.0, 0.0),
            ]))
            .unwrap();
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                xy(2.0, 2.0),
                xy(2.0, 8.0),
                xy(8.0, 8.0),
                xy(8.0, 2.0),
                xy(2.0, 2.0),
            ]))
            .unwrap();
        let poly_with_hole: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();
        let poly_res = LineDissolver::dissolve(&poly_with_hole);
        assert_eq!(poly_res.geometry_type_id(), GeometryTypeId::MultiLineString);
        assert_eq!(poly_res.num_geometries(), 2);
    }

    #[test]
    fn dissolve_preserves_z_and_m_dimensions() {
        let gf = GeometryFactory::new();

        // XYZ + XYM -> XYZM output preserving Z and M
        let ls_z = gf
            .create_line_string(CoordinateSequence::from_xyz_explicit(&[
                Coordinate::new_xyz(0.0, 0.0, 10.0),
                Coordinate::new_xyz(1.0, 0.0, 20.0),
            ]))
            .unwrap();
        let ls_m = gf
            .create_line_string(CoordinateSequence::from_xym(&[
                CoordinateXYM::new(1.0, 0.0, 5.0),
                CoordinateXYM::new(2.0, 0.0, 6.0),
            ]))
            .unwrap();

        let mut d = LineDissolver::new();
        d.add_line_string(&ls_z);
        d.add_line_string(&ls_m);
        let res = d.get_result();
        // Calling get_result twice is idempotent
        let res_again = d.get_result();
        assert!(res.equals_identical(&res_again));

        let ls = res.as_line_string().unwrap();
        assert!(ls.has_z());
        assert!(ls.has_m());
        let seq = ls.coordinates_ro();
        assert_eq!(seq.len(), 3);
        assert!(seq
            .get_xyzm(0)
            .equals_4d(&CoordinateXYZM::new(0.0, 0.0, 10.0, f64::NAN)));
        // Middle vertex comes from eNext.orig() (ls_m's start vertex), matching GEOS LineDissolver
        assert!(seq
            .get_xyzm(1)
            .equals_4d(&CoordinateXYZM::new(1.0, 0.0, f64::NAN, 5.0)));
        assert!(seq
            .get_xyzm(2)
            .equals_4d(&CoordinateXYZM::new(2.0, 0.0, f64::NAN, 6.0)));
    }

    #[test]
    fn dissolve_handles_deep_chain_without_recursion() {
        let gf = GeometryFactory::new();
        let n = 5_000usize;
        let mut seq = CoordinateSequence::with_zm_capacity(n + 1, false, false);
        for i in 0..=n {
            seq.push_xy(i as f64, (i % 2) as f64);
        }
        let line: Geometry = gf.create_line_string(seq).unwrap().into();
        let dissolved = LineDissolver::dissolve(&line);
        let out = dissolved.as_line_string().unwrap();
        assert_eq!(out.num_points(), n + 1);
    }
}
