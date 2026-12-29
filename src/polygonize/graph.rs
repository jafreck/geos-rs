//! Polygonization planar graph types matching GEOS 3.15.1 (`geos::operation::polygonize`):
//! - [`EdgeRingId`] (safe arena handle for [`EdgeRing`])
//! - [`PolygonizeEdge`] (`include/geos/operation/polygonize/PolygonizeEdge.h`, `src/operation/polygonize/PolygonizeEdge.cpp`)
//! - [`PolygonizeDirectedEdge`] (`include/geos/operation/polygonize/PolygonizeDirectedEdge.h`, `src/operation/polygonize/PolygonizeDirectedEdge.cpp`)
//! - [`PolygonizeGraph`] (`include/geos/operation/polygonize/PolygonizeGraph.h`, `src/operation/polygonize/PolygonizeGraph.cpp`)

use std::collections::BTreeSet;
use std::fmt;
use std::sync::Arc;

use crate::core::{CoordinateXY, GeosResult};
use crate::geom::{
    CircularArc, CircularString, GeometryFactory, LineString, LinearRing, RepeatedPointRemover,
    SimpleCurve,
};
use crate::planargraph::{DirEdgeId, EdgeId, NodeId, PlanarGraph};

use crate::polygonize::edge_ring::EdgeRing;

// ============================================================================
// EdgeRingId
// ============================================================================

/// Strongly-typed arena index identifying an [`EdgeRing`] produced by [`PolygonizeGraph`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct EdgeRingId(usize);

impl EdgeRingId {
    /// Creates an [`EdgeRingId`] from a raw arena index.
    #[inline]
    pub const fn new(index: usize) -> Self {
        Self(index)
    }

    /// Returns the underlying arena index.
    #[inline]
    pub const fn index(self) -> usize {
        self.0
    }
}

impl fmt::Display for EdgeRingId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "EdgeRingId({})", self.0)
    }
}

// ============================================================================
// PolygonizeEdge
// ============================================================================

/// Payload for an edge of a [`PolygonizeGraph`]
/// (`geos::operation::polygonize::PolygonizeEdge`).
///
/// Stores the original [`SimpleCurve`] (`LineString`, `LinearRing`, or `CircularString`)
/// that formed this edge.
#[derive(Debug, Clone)]
pub struct PolygonizeEdge {
    line: SimpleCurve,
}

impl PolygonizeEdge {
    /// Constructs a [`PolygonizeEdge`] storing `line`.
    #[inline]
    pub const fn new(line: SimpleCurve) -> Self {
        Self { line }
    }

    /// Returns a reference to the [`SimpleCurve`] forming this edge
    /// (`PolygonizeEdge::getLine`).
    #[inline]
    pub const fn line(&self) -> &SimpleCurve {
        &self.line
    }

    /// Alias for [`Self::line`] matching C++ GEOS naming.
    #[inline]
    pub const fn get_line(&self) -> &SimpleCurve {
        &self.line
    }

    /// Consumes this edge payload and returns the underlying [`SimpleCurve`].
    #[inline]
    pub fn into_line(self) -> SimpleCurve {
        self.line
    }
}

// ============================================================================
// PolygonizeDirectedEdge
// ============================================================================

/// Payload attached to a directed edge of a [`PolygonizeGraph`]
/// (`geos::operation::polygonize::PolygonizeDirectedEdge`).
///
/// Tracks the directed edge's assigned [`EdgeRingId`], next [`DirEdgeId`] pointer
/// along its ring, and integer ring label (`-1` when unlabeled).
///
/// Logical deletion is stored on the enclosing `crate::planargraph::DirectedEdge`'s
/// `marked` flag, matching C++ GEOS inheritance from `planargraph::DirectedEdge`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PolygonizeDirectedEdge {
    edge_ring: Option<EdgeRingId>,
    next: Option<DirEdgeId>,
    label: i64,
}

impl Default for PolygonizeDirectedEdge {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl PolygonizeDirectedEdge {
    /// Constructs a new [`PolygonizeDirectedEdge`] with no ring, no `next` edge,
    /// and `label = -1`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            edge_ring: None,
            next: None,
            label: -1,
        }
    }

    /// Returns the identifier label attached to this directed edge (`getLabel`).
    #[inline]
    pub const fn label(&self) -> i64 {
        self.label
    }

    /// Attaches an identifier label to this directed edge (`setLabel`).
    #[inline]
    pub fn set_label(&mut self, label: i64) {
        self.label = label;
    }

    /// Returns the next directed edge in the [`EdgeRing`] that this directed edge
    /// is a member of (`getNext`).
    #[inline]
    pub const fn next(&self) -> Option<DirEdgeId> {
        self.next
    }

    /// Sets the next directed edge in the [`EdgeRing`] that this directed edge
    /// is a member of (`setNext`).
    #[inline]
    pub fn set_next(&mut self, next: Option<DirEdgeId>) {
        self.next = next;
    }

    /// Returns the [`EdgeRingId`] this directed edge is a member of, if assigned (`getRing`).
    #[inline]
    pub const fn ring(&self) -> Option<EdgeRingId> {
        self.edge_ring
    }

    /// Returns `true` if this directed edge has been assigned to an [`EdgeRing`] (`isInRing`).
    #[inline]
    pub const fn is_in_ring(&self) -> bool {
        self.edge_ring.is_some()
    }

    /// Sets the [`EdgeRingId`] that this directed edge is a member of (`setRing`).
    #[inline]
    pub fn set_ring(&mut self, ring: Option<EdgeRingId>) {
        self.edge_ring = ring;
    }
}

// ============================================================================
// PolygonizeGraph
// ============================================================================

/// Planar graph of linear and circular edges used to compute polygonization
/// [`EdgeRing`]s (`geos::operation::polygonize::PolygonizeGraph`).
///
/// The `marked` flag on `DirectedEdge` indicates that a directed edge has been
/// logically deleted from the graph (as a dangle or cut edge).
#[derive(Debug, Clone)]
pub struct PolygonizeGraph {
    factory: GeometryFactory,
    graph: PlanarGraph<PolygonizeEdge, PolygonizeDirectedEdge>,
}

impl PolygonizeGraph {
    /// Creates a new polygonization graph using `factory` for constructed rings and surfaces.
    #[inline]
    pub fn new(factory: GeometryFactory) -> Self {
        Self {
            factory,
            graph: PlanarGraph::new(),
        }
    }

    /// Returns the [`GeometryFactory`] associated with this graph.
    #[inline]
    pub const fn factory(&self) -> GeometryFactory {
        self.factory
    }

    /// Returns a shared reference to the underlying arena-indexed [`PlanarGraph`].
    #[inline]
    pub const fn planar_graph(&self) -> &PlanarGraph<PolygonizeEdge, PolygonizeDirectedEdge> {
        &self.graph
    }

    /// Returns a mutable reference to the underlying arena-indexed [`PlanarGraph`].
    #[inline]
    pub fn planar_graph_mut(&mut self) -> &mut PlanarGraph<PolygonizeEdge, PolygonizeDirectedEdge> {
        &mut self.graph
    }

    /// Deletes (logically marks) all directed edges and their symmetric twins incident to `node`
    /// (`PolygonizeGraph::deleteAllEdges`).
    pub fn delete_all_edges(&mut self, node: NodeId) {
        let out_edges: Vec<DirEdgeId> = self.graph.node_out_edges_raw(node).to_vec();
        for de in out_edges {
            self.graph.dir_edge_mut(de).set_marked(true);
            if let Some(sym) = self.graph.dir_edge(de).sym() {
                self.graph.dir_edge_mut(sym).set_marked(true);
            }
        }
    }

    /// Returns the number of non-deleted (unmarked) outgoing directed edges at `node`
    /// (`PolygonizeGraph::getDegreeNonDeleted`).
    pub fn get_degree_non_deleted(&self, node: NodeId) -> usize {
        self.graph
            .node_out_edges_raw(node)
            .iter()
            .filter(|&&de| !self.graph.dir_edge(de).is_marked())
            .count()
    }

    /// Returns the number of outgoing directed edges at `node` carrying `label`
    /// (`PolygonizeGraph::getDegree`).
    pub fn get_degree_for_label(&self, node: NodeId, label: i64) -> usize {
        self.graph
            .node_out_edges_raw(node)
            .iter()
            .filter(|&&de| self.graph.dir_edge(de).data().label() == label)
            .count()
    }

    /// Adds a [`SimpleCurve`] (`LineString`, `LinearRing`, or `CircularString`) forming an edge
    /// of this polygonization graph.
    ///
    /// Empty curves and degenerate linear curves with fewer than 2 distinct consecutive points
    /// are ignored and return `Ok(None)`.
    pub fn add_edge(&mut self, curve: SimpleCurve) -> GeosResult<Option<EdgeId>> {
        match curve {
            SimpleCurve::CircularString(cs) => self.add_circular_string_owned(cs),
            SimpleCurve::LineString(ls) => self.add_linear_edge(SimpleCurve::LineString(ls)),
            SimpleCurve::LinearRing(lr) => self.add_linear_edge(SimpleCurve::LinearRing(lr)),
        }
    }

    /// Adds a [`LineString`] forming an edge of this polygonization graph
    /// (`PolygonizeGraph::addEdge(const LineString*)`).
    pub fn add_line_string(&mut self, line: &LineString) -> GeosResult<Option<EdgeId>> {
        self.add_linear_edge(SimpleCurve::LineString(line.clone()))
    }

    /// Adds a [`LinearRing`] forming an edge of this polygonization graph.
    pub fn add_linear_ring(&mut self, ring: &LinearRing) -> GeosResult<Option<EdgeId>> {
        self.add_linear_edge(SimpleCurve::LinearRing(ring.clone()))
    }

    /// Adds a [`CircularString`] forming an edge of this polygonization graph
    /// (`PolygonizeGraph::addEdge(const CircularString*)`).
    pub fn add_circular_string(&mut self, geom: &CircularString) -> GeosResult<Option<EdgeId>> {
        self.add_circular_string_owned(geom.clone())
    }

    fn add_linear_edge(&mut self, curve: SimpleCurve) -> GeosResult<Option<EdgeId>> {
        if curve.is_empty() {
            return Ok(None);
        }

        let line_pts =
            RepeatedPointRemover::remove_repeated_points_seq(curve.coordinates_ro(), 0.0);
        // Catch invalid linestrings (containing duplicated points only)
        if line_pts.len() < 2 {
            return Ok(None);
        }

        let start_pt = line_pts.get_xy(0);
        let end_pt = line_pts.get_xy(line_pts.len() - 1);
        let dir_pt0 = line_pts.get_xy(1);
        let dir_pt1 = line_pts.get_xy(line_pts.len() - 2);

        let n_start = self.get_node(start_pt);
        let n_end = self.get_node(end_pt);

        let edge_id = self.graph.add_edge_with_data(
            n_start,
            n_end,
            dir_pt0,
            dir_pt1,
            PolygonizeEdge::new(curve),
            PolygonizeDirectedEdge::new(),
            PolygonizeDirectedEdge::new(),
        )?;
        Ok(Some(edge_id))
    }

    fn add_circular_string_owned(&mut self, geom: CircularString) -> GeosResult<Option<EdgeId>> {
        if geom.is_empty() {
            return Ok(None);
        }

        let line_pts = geom.shared_coordinates();
        let n = line_pts.len();
        if n < 3 {
            return Ok(None);
        }

        let start_pt = line_pts.get_xy(0);
        let end_pt = line_pts.get_xy(n - 1);

        // Forward edge direction point from start arc
        let start_arc = CircularArc::new(Arc::clone(line_pts), 0);
        let dir_pt0 = start_arc.direction_point();

        // Reverse edge direction point from reversed end arc
        let end_arc = CircularArc::new(Arc::clone(line_pts), n - 3).reverse();
        let dir_pt1 = end_arc.direction_point();

        let n_start = self.get_node(start_pt);
        let n_end = self.get_node(end_pt);

        let edge_id = self.graph.add_edge_with_data(
            n_start,
            n_end,
            dir_pt0,
            dir_pt1,
            PolygonizeEdge::new(SimpleCurve::CircularString(geom)),
            PolygonizeDirectedEdge::new(),
            PolygonizeDirectedEdge::new(),
        )?;
        Ok(Some(edge_id))
    }

    #[inline]
    fn get_node(&mut self, pt: CoordinateXY) -> NodeId {
        self.graph.get_or_add_node(pt)
    }

    /// Marks and removes all dangling edges from the graph, returning their source curves
    /// (`PolygonizeGraph::deleteDangles`).
    ///
    /// Dangles are edges incident on a node with degree 1; removal is performed iteratively
    /// with an explicit stack so arbitrarily long dangling chains never overflow the stack.
    pub fn delete_dangles(&mut self) -> Vec<SimpleCurve> {
        let mut dangle_lines = Vec::new();
        self.delete_dangles_into(&mut dangle_lines);
        dangle_lines
    }

    /// Marks and removes all dangling edges from the graph, appending their source curves
    /// to `dangle_lines` (`PolygonizeGraph::deleteDangles`).
    pub fn delete_dangles_into(&mut self, dangle_lines: &mut Vec<SimpleCurve>) {
        let mut node_stack = self.graph.find_nodes_of_degree(1);
        let mut unique_dangles = BTreeSet::new();

        while let Some(node) = node_stack.pop() {
            self.delete_all_edges(node);
            self.graph.sort_node_edges(node);
            let node_out_edges: Vec<DirEdgeId> = self.graph.node_out_edges_raw(node).to_vec();

            for de in node_out_edges {
                // Delete this edge and its sym
                self.graph.dir_edge_mut(de).set_marked(true);
                if let Some(sym) = self.graph.dir_edge(de).sym() {
                    self.graph.dir_edge_mut(sym).set_marked(true);
                }

                // Save the line as a dangle (deduplicated by EdgeId)
                if let Some(edge_id) = self.graph.dir_edge(de).edge() {
                    if unique_dangles.insert(edge_id) {
                        dangle_lines.push(self.graph.edge(edge_id).data().line().clone());
                    }
                }

                let to_node = self.graph.dir_edge(de).to_node();
                // Add the to_node to the stack if it has now become a dangle
                if self.get_degree_non_deleted(to_node) == 1 {
                    node_stack.push(to_node);
                }
            }
        }
    }

    /// Finds and marks all cut edges in the graph, returning their source curves
    /// (`PolygonizeGraph::deleteCutEdges`).
    pub fn delete_cut_edges(&mut self) -> Vec<SimpleCurve> {
        let mut cut_lines = Vec::new();
        self.delete_cut_edges_into(&mut cut_lines);
        cut_lines
    }

    /// Finds and marks all cut edges in the graph, appending their source curves to `cut_lines`
    /// (`PolygonizeGraph::deleteCutEdges`).
    pub fn delete_cut_edges_into(&mut self, cut_lines: &mut Vec<SimpleCurve>) {
        self.compute_next_cw_edges();

        // Reset labels and label the current set of maximal edge rings
        self.label_all(-1);
        let _ring_starts = self.find_labeled_edge_rings();

        // Cut edges are edges where both directed edges have the same ring label.
        // Mark both directed edges and record the underlying curve once.
        let dir_edges: Vec<DirEdgeId> = self.graph.dir_edges().to_vec();
        for de in dir_edges {
            if self.graph.dir_edge(de).is_marked() {
                continue;
            }
            let Some(sym) = self.graph.dir_edge(de).sym() else {
                continue;
            };
            let de_label = self.graph.dir_edge(de).data().label();
            let sym_label = self.graph.dir_edge(sym).data().label();
            if de_label == sym_label {
                self.graph.dir_edge_mut(de).set_marked(true);
                self.graph.dir_edge_mut(sym).set_marked(true);

                if let Some(edge_id) = self.graph.dir_edge(de).edge() {
                    cut_lines.push(self.graph.edge(edge_id).data().line().clone());
                }
            }
        }
    }

    /// Computes all minimal [`EdgeRing`]s formed by the non-deleted edges in this graph
    /// (`PolygonizeGraph::getEdgeRings`).
    ///
    /// Each returned [`EdgeRing`] at index `i` has arena handle `EdgeRingId::new(i)`,
    /// and every directed edge in that ring records `ring() == Some(EdgeRingId::new(i))`.
    pub fn get_edge_rings(&mut self) -> GeosResult<Vec<EdgeRing>> {
        self.compute_next_cw_edges();

        // Clear labels of all edges in graph
        self.label_all(-1);

        let maximal_rings = self.find_labeled_edge_rings();
        self.convert_maximal_to_minimal_edge_rings(&maximal_rings);

        // Find all minimal edge rings
        let mut edge_ring_list = Vec::new();
        let dir_edges: Vec<DirEdgeId> = self.graph.dir_edges().to_vec();
        for de in dir_edges {
            let pde = self.graph.dir_edge(de);
            if pde.is_marked() || pde.data().is_in_ring() {
                continue;
            }
            let ring_id = EdgeRingId::new(edge_ring_list.len());
            let er = self.find_edge_ring(de, ring_id)?;
            edge_ring_list.push(er);
        }

        Ok(edge_ring_list)
    }

    /// Traverses the cycle of directed edges starting at `start_de` via `next` pointers.
    pub fn find_dir_edges_in_ring(&self, start_de: DirEdgeId) -> Vec<DirEdgeId> {
        let mut edges = Vec::new();
        let max_steps = self.graph.num_dir_edges().max(1);
        let mut de = start_de;
        loop {
            edges.push(de);
            let Some(next) = self.graph.dir_edge(de).data().next() else {
                debug_assert!(false, "found unset next DE while traversing ring");
                break;
            };
            de = next;
            if de == start_de || edges.len() >= max_steps {
                break;
            }
        }
        edges
    }

    /// Returns the source [`SimpleCurve`] of the parent edge of `de`, if present.
    #[inline]
    pub fn edge_line(&self, de: DirEdgeId) -> Option<&SimpleCurve> {
        let edge_id = self.graph.dir_edge(de).edge()?;
        Some(self.graph.edge(edge_id).data().line())
    }

    /// Returns the symmetric (opposite) [`DirEdgeId`] of `de`, if present.
    #[inline]
    pub fn sym_dir_edge(&self, de: DirEdgeId) -> Option<DirEdgeId> {
        self.graph.dir_edge(de).sym()
    }

    /// Returns the [`EdgeRingId`] assigned to `de`, if any.
    #[inline]
    pub fn dir_edge_ring(&self, de: DirEdgeId) -> Option<EdgeRingId> {
        self.graph.dir_edge(de).data().ring()
    }

    /// Assigns `ring_id` to `de`.
    #[inline]
    pub fn set_dir_edge_ring(&mut self, de: DirEdgeId, ring_id: Option<EdgeRingId>) {
        self.graph.dir_edge_mut(de).data_mut().set_ring(ring_id);
    }

    /// Returns the [`EdgeRingId`] assigned to the symmetric twin of `de`, if any.
    #[inline]
    pub fn sym_ring(&self, de: DirEdgeId) -> Option<EdgeRingId> {
        let sym = self.graph.dir_edge(de).sym()?;
        self.graph.dir_edge(sym).data().ring()
    }

    /// Returns the `next` [`DirEdgeId`] pointer stored on `de`.
    #[inline]
    pub fn dir_edge_next(&self, de: DirEdgeId) -> Option<DirEdgeId> {
        self.graph.dir_edge(de).data().next()
    }

    /// Returns whether `de` follows the forward direction of its parent edge.
    #[inline]
    pub fn dir_edge_direction(&self, de: DirEdgeId) -> bool {
        self.graph.dir_edge(de).edge_direction()
    }

    // ------------------------------------------------------------------------
    // Internal graph traversal helpers
    // ------------------------------------------------------------------------

    fn compute_next_cw_edges(&mut self) {
        let nodes = self.graph.nodes();
        for node in nodes {
            self.compute_next_cw_edges_at_node(node);
        }
    }

    fn compute_next_cw_edges_at_node(&mut self, node: NodeId) {
        self.graph.sort_node_edges(node);
        let out_edges: Vec<DirEdgeId> = self.graph.node_out_edges_raw(node).to_vec();

        let mut start_de: Option<DirEdgeId> = None;
        let mut prev_de: Option<DirEdgeId> = None;

        // Outgoing edges are stored in ascending CCW order around the star
        for out_de in out_edges {
            if self.graph.dir_edge(out_de).is_marked() {
                continue;
            }
            if start_de.is_none() {
                start_de = Some(out_de);
            }
            if let Some(prev) = prev_de {
                if let Some(sym) = self.graph.dir_edge(prev).sym() {
                    self.graph
                        .dir_edge_mut(sym)
                        .data_mut()
                        .set_next(Some(out_de));
                }
            }
            prev_de = Some(out_de);
        }

        if let Some(prev) = prev_de {
            if let Some(sym) = self.graph.dir_edge(prev).sym() {
                self.graph.dir_edge_mut(sym).data_mut().set_next(start_de);
            }
        }
    }

    fn compute_next_ccw_edges(&mut self, node: NodeId, label: i64) {
        self.graph.sort_node_edges(node);
        let edges: Vec<DirEdgeId> = self.graph.node_out_edges_raw(node).to_vec();

        let mut first_out_de: Option<DirEdgeId> = None;
        let mut prev_in_de: Option<DirEdgeId> = None;

        // Iterate in reverse (CW) around the CCW-sorted star to link incoming edges
        // to the next CCW outgoing edge of the same label.
        for &de in edges.iter().rev() {
            let Some(sym) = self.graph.dir_edge(de).sym() else {
                continue;
            };
            let out_de = (self.graph.dir_edge(de).data().label() == label).then_some(de);
            let in_de = (self.graph.dir_edge(sym).data().label() == label).then_some(sym);

            if out_de.is_none() && in_de.is_none() {
                continue;
            }
            if let Some(in_e) = in_de {
                prev_in_de = Some(in_e);
            }
            if let Some(out_e) = out_de {
                if let Some(prev_in) = prev_in_de.take() {
                    self.graph
                        .dir_edge_mut(prev_in)
                        .data_mut()
                        .set_next(Some(out_e));
                }
                if first_out_de.is_none() {
                    first_out_de = Some(out_e);
                }
            }
        }

        if let Some(prev_in) = prev_in_de {
            debug_assert!(first_out_de.is_some());
            self.graph
                .dir_edge_mut(prev_in)
                .data_mut()
                .set_next(first_out_de);
        }
    }

    fn find_labeled_edge_rings(&mut self) -> Vec<DirEdgeId> {
        let mut edge_ring_starts = Vec::new();
        let mut curr_label: i64 = 1;
        let dir_edges: Vec<DirEdgeId> = self.graph.dir_edges().to_vec();

        for de in dir_edges {
            let pde = self.graph.dir_edge(de);
            if pde.is_marked() || pde.data().label() >= 0 {
                continue;
            }
            edge_ring_starts.push(de);

            let ring_edges = self.find_dir_edges_in_ring(de);
            self.label_edges(&ring_edges, curr_label);
            curr_label += 1;
        }

        edge_ring_starts
    }

    fn convert_maximal_to_minimal_edge_rings(&mut self, ring_edges: &[DirEdgeId]) {
        let mut int_nodes = Vec::new();
        for &de in ring_edges {
            let label = self.graph.dir_edge(de).data().label();
            self.find_intersection_nodes(de, label, &mut int_nodes);

            for &node in &int_nodes {
                self.compute_next_ccw_edges(node, label);
            }
            int_nodes.clear();
        }
    }

    fn find_intersection_nodes(
        &self,
        start_de: DirEdgeId,
        label: i64,
        int_nodes: &mut Vec<NodeId>,
    ) {
        let max_steps = self.graph.num_dir_edges().max(1);
        let mut steps = 0usize;
        let mut de = start_de;
        loop {
            let node = self.graph.dir_edge(de).from_node();
            if self.get_degree_for_label(node, label) > 1 {
                int_nodes.push(node);
            }
            let Some(next) = self.graph.dir_edge(de).data().next() else {
                debug_assert!(false, "found unset next DE in maximal ring");
                break;
            };
            de = next;
            debug_assert!(de == start_de || !self.graph.dir_edge(de).data().is_in_ring());
            steps += 1;
            if de == start_de || steps >= max_steps {
                break;
            }
        }
    }

    fn label_edges(&mut self, dir_edges: &[DirEdgeId], label: i64) {
        for &de in dir_edges {
            self.graph.dir_edge_mut(de).data_mut().set_label(label);
        }
    }

    fn label_all(&mut self, label: i64) {
        let dir_edges: Vec<DirEdgeId> = self.graph.dir_edges().to_vec();
        self.label_edges(&dir_edges, label);
    }

    fn find_edge_ring(&mut self, start_de: DirEdgeId, ring_id: EdgeRingId) -> GeosResult<EdgeRing> {
        let mut er = EdgeRing::new(self.factory);
        er.build(start_de, ring_id, self)?;
        Ok(er)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateSequence;
    use crate::geom::GeometryTypeId;

    fn xy(x: f64, y: f64) -> CoordinateXY {
        CoordinateXY::new(x, y)
    }

    fn line(gf: &GeometryFactory, pts: &[(f64, f64)]) -> LineString {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| xy(x, y)).collect();
        gf.create_line_string(CoordinateSequence::from_xy(&coords))
            .unwrap()
    }

    fn arc(gf: &GeometryFactory, pts: &[(f64, f64)]) -> CircularString {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| xy(x, y)).collect();
        gf.create_circular_string(CoordinateSequence::from_xy(&coords))
            .unwrap()
    }

    #[test]
    fn polygonize_graph_dangles_cut_edges_and_minimal_rings() {
        let gf = GeometryFactory::new();
        let mut graph = PolygonizeGraph::new(gf);

        // Two unit squares [0..1]x[0..1] and [2..3]x[0..1] joined by a cut edge (1,0)-(2,0),
        // plus a 2-segment dangling chain (3,1)-(4,1)-(5,1), plus an isolated dangle (10,10)-(11,10),
        // plus an empty line and a repeated-point degenerate line (both ignored).
        assert!(graph
            .add_line_string(&gf.create_empty_line_string(false, false))
            .unwrap()
            .is_none());
        assert!(graph
            .add_line_string(&line(&gf, &[(7.0, 7.0), (7.0, 7.0)]))
            .unwrap()
            .is_none());

        // Left square
        graph
            .add_line_string(&line(&gf, &[(0.0, 0.0), (1.0, 0.0)]))
            .unwrap();
        graph
            .add_line_string(&line(&gf, &[(1.0, 0.0), (1.0, 1.0)]))
            .unwrap();
        graph
            .add_line_string(&line(&gf, &[(1.0, 1.0), (0.0, 1.0)]))
            .unwrap();
        graph
            .add_line_string(&line(&gf, &[(0.0, 1.0), (0.0, 0.0)]))
            .unwrap();

        // Cut edge bridging the two squares
        graph
            .add_line_string(&line(&gf, &[(1.0, 0.0), (2.0, 0.0)]))
            .unwrap();

        // Right square
        graph
            .add_line_string(&line(&gf, &[(2.0, 0.0), (3.0, 0.0)]))
            .unwrap();
        graph
            .add_line_string(&line(&gf, &[(3.0, 0.0), (3.0, 1.0)]))
            .unwrap();
        graph
            .add_line_string(&line(&gf, &[(3.0, 1.0), (2.0, 1.0)]))
            .unwrap();
        graph
            .add_line_string(&line(&gf, &[(2.0, 1.0), (2.0, 0.0)]))
            .unwrap();

        // Recursive dangle chain
        graph
            .add_line_string(&line(&gf, &[(3.0, 1.0), (4.0, 1.0)]))
            .unwrap();
        graph
            .add_line_string(&line(&gf, &[(4.0, 1.0), (5.0, 1.0)]))
            .unwrap();

        // Isolated dangle (both endpoints degree 1 -> must be recorded only once!)
        graph
            .add_line_string(&line(&gf, &[(10.0, 10.0), (11.0, 10.0)]))
            .unwrap();

        let dangles = graph.delete_dangles();
        assert_eq!(dangles.len(), 3);

        let cut_edges = graph.delete_cut_edges();
        assert_eq!(cut_edges.len(), 1);
        assert_eq!(
            cut_edges[0].coordinates_ro().to_vec_xy(),
            vec![xy(1.0, 0.0), xy(2.0, 0.0)]
        );

        let mut rings = graph.get_edge_rings().unwrap();
        // Each square produces 1 CW shell ring + 1 CCW outer hole ring = 4 rings total
        assert_eq!(rings.len(), 4);
        let mut shells = 0;
        let mut holes = 0;
        for er in &mut rings {
            er.compute_valid();
            assert!(er.is_valid());
            er.compute_hole();
            if er.is_hole() {
                holes += 1;
            } else {
                shells += 1;
            }
        }
        assert_eq!(shells, 2);
        assert_eq!(holes, 2);
    }

    #[test]
    fn polygonize_graph_converts_bowtie_maximal_ring_to_two_minimal_shells() {
        let gf = GeometryFactory::new();
        let mut graph = PolygonizeGraph::new(gf);

        // Two squares sharing only the corner vertex (1,1):
        // [0..1]x[0..1] and [1..2]x[1..2]
        // Their outer boundary is a single figure-8 maximal ring passing through (1,1) twice;
        // convertMaximalToMinimalEdgeRings must split it into two separate minimal outer holes,
        // yielding 2 shells + 2 outer holes = 4 minimal rings.
        let segs = [
            [(0.0, 0.0), (1.0, 0.0)],
            [(1.0, 0.0), (1.0, 1.0)],
            [(1.0, 1.0), (0.0, 1.0)],
            [(0.0, 1.0), (0.0, 0.0)],
            [(1.0, 1.0), (2.0, 1.0)],
            [(2.0, 1.0), (2.0, 2.0)],
            [(2.0, 2.0), (1.0, 2.0)],
            [(1.0, 2.0), (1.0, 1.0)],
        ];
        for s in segs {
            graph.add_line_string(&line(&gf, &s)).unwrap();
        }

        assert!(graph.delete_dangles().is_empty());
        assert!(graph.delete_cut_edges().is_empty());

        let mut rings = graph.get_edge_rings().unwrap();
        assert_eq!(rings.len(), 4);
        for er in &mut rings {
            er.compute_valid();
            assert!(er.is_valid());
            er.compute_hole();
        }
        assert_eq!(rings.iter().filter(|r| !r.is_hole()).count(), 2);
        assert_eq!(rings.iter().filter(|r| r.is_hole()).count(), 2);
    }

    #[test]
    fn polygonize_graph_curved_d_shape_and_full_circle() {
        let gf = GeometryFactory::new();
        let mut graph = PolygonizeGraph::new(gf);

        // D-shape: vertical chord (0,0)-(0,2) + semicircle arc (0,2)-(1,1)-(0,0)
        graph
            .add_line_string(&line(&gf, &[(0.0, 0.0), (0.0, 2.0)]))
            .unwrap();
        graph
            .add_circular_string(&arc(&gf, &[(0.0, 2.0), (1.0, 1.0), (0.0, 0.0)]))
            .unwrap();

        assert!(graph.delete_dangles().is_empty());
        assert!(graph.delete_cut_edges().is_empty());

        let mut rings = graph.get_edge_rings().unwrap();
        assert_eq!(rings.len(), 2);
        for er in &mut rings {
            er.compute_valid();
            assert!(er.is_valid());
            er.compute_hole();
            assert_eq!(
                er.ring().unwrap().geometry_type_id(),
                GeometryTypeId::CompoundCurve
            );
        }
        assert_eq!(rings.iter().filter(|r| !r.is_hole()).count(), 1);
        assert_eq!(rings.iter().filter(|r| r.is_hole()).count(), 1);

        // Two-arc circle made of two CircularStrings
        let mut circle_graph = PolygonizeGraph::new(gf);
        circle_graph
            .add_circular_string(&arc(&gf, &[(0.0, 0.0), (1.0, 1.0), (2.0, 0.0)]))
            .unwrap();
        circle_graph
            .add_circular_string(&arc(&gf, &[(2.0, 0.0), (1.0, -1.0), (0.0, 0.0)]))
            .unwrap();
        let mut circle_rings = circle_graph.get_edge_rings().unwrap();
        assert_eq!(circle_rings.len(), 2);
        for er in &mut circle_rings {
            er.compute_valid();
            assert!(er.is_valid());
            er.compute_hole();
            assert_eq!(
                er.ring().unwrap().geometry_type_id(),
                GeometryTypeId::CircularString
            );
        }
        assert_eq!(circle_rings.iter().filter(|r| !r.is_hole()).count(), 1);
        assert_eq!(circle_rings.iter().filter(|r| r.is_hole()).count(), 1);
    }

    #[test]
    fn polygonize_graph_single_closed_ring_and_three_point_spike() {
        let gf = GeometryFactory::new();

        // Single closed LineString forms 1 shell + 1 outer hole
        let mut g1 = PolygonizeGraph::new(gf);
        g1.add_line_string(&line(
            &gf,
            &[(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0), (0.0, 0.0)],
        ))
        .unwrap();
        assert!(g1.delete_dangles().is_empty());
        assert!(g1.delete_cut_edges().is_empty());
        let mut rings = g1.get_edge_rings().unwrap();
        assert_eq!(rings.len(), 2);
        for er in &mut rings {
            er.compute_valid();
            assert!(er.is_valid());
            er.compute_hole();
        }
        assert_eq!(rings.iter().filter(|r| !r.is_hole()).count(), 1);
        assert_eq!(rings.iter().filter(|r| r.is_hole()).count(), 1);

        // 3-point closed spike A -> B -> A produces invalid rings (<= 3 points)
        let mut g2 = PolygonizeGraph::new(gf);
        g2.add_line_string(&line(&gf, &[(0.0, 0.0), (5.0, 0.0), (0.0, 0.0)]))
            .unwrap();
        assert!(g2.delete_dangles().is_empty());
        assert!(g2.delete_cut_edges().is_empty());
        let mut spike_rings = g2.get_edge_rings().unwrap();
        assert_eq!(spike_rings.len(), 2);
        for er in &mut spike_rings {
            er.compute_valid();
            assert!(!er.is_valid());
            assert_eq!(
                er.ring().unwrap().geometry_type_id(),
                GeometryTypeId::LineString
            );
        }
    }
}
