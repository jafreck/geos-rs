//! Safe arena-indexed OverlayNG planar graph and topological labeller:
//! - [`OverlayEdgeId`], [`OverlayLabelId`]
//! - [`OverlayEdge`] (`OverlayEdge.h` / `OverlayEdge.cpp`, plus `HalfEdge` algebra)
//! - [`OverlayGraph`] (`OverlayGraph.h` / `OverlayGraph.cpp`)
//! - [`OverlayLabeller`] (`OverlayLabeller.h` / `OverlayLabeller.cpp`)

use std::collections::VecDeque;
use std::fmt;
use std::sync::Arc;

use crate::core::fxhash::{fx_hash_map_with_capacity, FxHashMap};

use crate::core::{
    Coord, CoordKey2D, CoordinateSequence, CoordinateXY, CoordinateXYZM, GeosError, GeosResult,
    Location, Orientation, Position, Quadrant,
};

use super::edge::Edge;
use super::input::InputGeometry;
use super::label::{OverlayLabel, OverlayOpCode};
use super::util::OverlayUtil;

// ============================================================================
// Arena Handles
// ============================================================================

/// Arena handle identifying a directed half-edge inside an [`OverlayGraph`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct OverlayEdgeId(pub usize);

/// Arena handle identifying a shared [`OverlayLabel`] inside an [`OverlayGraph`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct OverlayLabelId(pub usize);

// ============================================================================
// OverlayEdge
// ============================================================================

/// A directed half-edge in an [`OverlayGraph`], combining `edgegraph::HalfEdge`
/// topology links with OverlayNG edge metadata (`geos::operation::overlayng::OverlayEdge`).
#[derive(Debug, Clone)]
pub struct OverlayEdge {
    orig: CoordinateXYZM,
    sym: OverlayEdgeId,
    next: OverlayEdgeId,
    pts: Arc<CoordinateSequence>,
    /// `true` if oriented forward along `pts`, `false` if reversed.
    direction: bool,
    is_curved: bool,
    dir_pt: CoordinateXY,
    label: OverlayLabelId,
    is_in_result_area: bool,
    is_in_result_line: bool,
    is_visited: bool,
    next_result_edge: Option<OverlayEdgeId>,
    edge_ring: Option<usize>,
    max_edge_ring: Option<usize>,
    next_result_max_edge: Option<OverlayEdgeId>,
}

impl OverlayEdge {
    /// Returns the origin coordinate of this half-edge (`HalfEdge::orig` / `OverlayEdge::getCoordinate`).
    #[inline]
    pub const fn orig(&self) -> &CoordinateXYZM {
        &self.orig
    }

    /// Alias for [`Self::orig`] matching `OverlayEdge::getCoordinate`.
    #[inline]
    pub const fn coordinate(&self) -> &CoordinateXYZM {
        &self.orig
    }

    /// Returns the arena handle of the symmetric (opposite) half-edge (`OverlayEdge::symOE`).
    #[inline]
    pub const fn sym(&self) -> OverlayEdgeId {
        self.sym
    }

    /// Returns the next half-edge CCW around this half-edge's destination vertex (`HalfEdge::next`).
    #[inline]
    pub const fn next(&self) -> OverlayEdgeId {
        self.next
    }

    /// Returns `true` if this half-edge runs forward along its underlying coordinate sequence.
    #[inline]
    pub const fn is_forward(&self) -> bool {
        self.direction
    }

    /// Returns `true` if this half-edge represents a circular arc string.
    #[inline]
    pub const fn is_curved(&self) -> bool {
        self.is_curved
    }

    /// Returns the direction point used for CCW angular ordering around `orig`
    /// (`OverlayEdge::directionPt`).
    #[inline]
    pub const fn direction_pt(&self) -> &CoordinateXY {
        &self.dir_pt
    }

    /// Returns the X component of the direction vector (`HalfEdge::directionX`).
    #[inline]
    pub fn direction_x(&self) -> f64 {
        self.dir_pt.x - self.orig.x
    }

    /// Returns the Y component of the direction vector (`HalfEdge::directionY`).
    #[inline]
    pub fn direction_y(&self) -> f64 {
        self.dir_pt.y - self.orig.y
    }

    /// Returns the arena handle of the [`OverlayLabel`] shared with `sym()`.
    #[inline]
    pub const fn label_id(&self) -> OverlayLabelId {
        self.label
    }

    /// Returns a read-only reference to the underlying coordinate sequence (in storage order).
    #[inline]
    pub fn coordinates_ro(&self) -> &CoordinateSequence {
        &self.pts
    }

    /// Returns the shared `Arc<CoordinateSequence>` in storage order.
    #[inline]
    pub fn shared_coordinates(&self) -> &Arc<CoordinateSequence> {
        &self.pts
    }

    /// Returns the coordinate sequence oriented in this half-edge's direction
    /// (`OverlayEdge::getCoordinatesOriented`).
    pub fn coordinates_oriented(&self) -> Arc<CoordinateSequence> {
        if self.direction {
            Arc::clone(&self.pts)
        } else {
            let mut copy = (*self.pts).clone();
            copy.reverse();
            Arc::new(copy)
        }
    }

    /// Appends this half-edge's coordinates to `coords` in the half-edge's direction,
    /// omitting duplicate junction points (`OverlayEdge::addCoordinates`).
    pub fn add_coordinates(&self, coords: &mut CoordinateSequence) {
        if self.pts.is_empty() {
            return;
        }
        let is_first_edge = coords.is_empty();
        if self.direction {
            let start_index = if is_first_edge { 0 } else { 1 };
            if start_index < self.pts.len() {
                coords.append_range_unique(&self.pts, start_index, self.pts.len() - 1, false);
            }
        } else {
            let n = self.pts.len();
            let start_index = if is_first_edge {
                n.checked_sub(1)
            } else {
                n.checked_sub(2)
            };
            if let Some(start) = start_index {
                for i in (0..=start).rev() {
                    coords.append_range_unique(&self.pts, i, i, false);
                }
            }
        }
    }

    /// Returns `true` if this directed half-edge is marked as part of a result area boundary.
    #[inline]
    pub const fn is_in_result_area(&self) -> bool {
        self.is_in_result_area
    }

    /// Marks this directed half-edge as part of a result area boundary.
    #[inline]
    pub fn mark_in_result_area(&mut self) {
        self.is_in_result_area = true;
    }

    /// Returns `true` if this edge is marked as part of a result line.
    #[inline]
    pub const fn is_in_result_line(&self) -> bool {
        self.is_in_result_line
    }

    /// Returns `true` if this half-edge is in either the result area or result line.
    #[inline]
    pub const fn is_in_result(&self) -> bool {
        self.is_in_result_area || self.is_in_result_line
    }

    /// Sets the next minimal-ring result edge (`OverlayEdge::setNextResult`).
    #[inline]
    pub fn set_next_result(&mut self, e: Option<OverlayEdgeId>) {
        self.next_result_edge = e;
    }

    /// Returns the next minimal-ring result edge (`OverlayEdge::nextResult`).
    #[inline]
    pub const fn next_result(&self) -> Option<OverlayEdgeId> {
        self.next_result_edge
    }

    /// Returns `true` if `next_result` is set (`OverlayEdge::isResultLinked`).
    #[inline]
    pub const fn is_result_linked(&self) -> bool {
        self.next_result_edge.is_some()
    }

    /// Sets the next maximal-ring result edge (`OverlayEdge::setNextResultMax`).
    #[inline]
    pub fn set_next_result_max(&mut self, e: Option<OverlayEdgeId>) {
        self.next_result_max_edge = e;
    }

    /// Returns the next maximal-ring result edge (`OverlayEdge::nextResultMax`).
    #[inline]
    pub const fn next_result_max(&self) -> Option<OverlayEdgeId> {
        self.next_result_max_edge
    }

    /// Returns `true` if `next_result_max` is set (`OverlayEdge::isResultMaxLinked`).
    #[inline]
    pub const fn is_result_max_linked(&self) -> bool {
        self.next_result_max_edge.is_some()
    }

    /// Returns `true` if this half-edge has been marked visited.
    #[inline]
    pub const fn is_visited(&self) -> bool {
        self.is_visited
    }

    /// Marks this half-edge visited.
    #[inline]
    pub fn mark_visited(&mut self) {
        self.is_visited = true;
    }

    /// Sets the owning minimal `OverlayEdgeRing` arena handle.
    #[inline]
    pub fn set_edge_ring(&mut self, ring_id: Option<usize>) {
        self.edge_ring = ring_id;
    }

    /// Returns the owning minimal `OverlayEdgeRing` arena handle.
    #[inline]
    pub const fn edge_ring(&self) -> Option<usize> {
        self.edge_ring
    }

    /// Sets the owning `MaximalEdgeRing` arena handle.
    #[inline]
    pub fn set_edge_ring_max(&mut self, max_ring_id: Option<usize>) {
        self.max_edge_ring = max_ring_id;
    }

    /// Returns the owning `MaximalEdgeRing` arena handle.
    #[inline]
    pub const fn edge_ring_max(&self) -> Option<usize> {
        self.max_edge_ring
    }

    /// Returns a short diagnostic symbol (`" resA"`, `" resL"`, or `""`)
    /// (`OverlayEdge::resultSymbol`).
    #[inline]
    pub const fn result_symbol(&self) -> &'static str {
        if self.is_in_result_area {
            " resA"
        } else if self.is_in_result_line {
            " resL"
        } else {
            ""
        }
    }
}

// ============================================================================
// OverlayGraph
// ============================================================================

/// Safe arena-indexed planar graph of [`OverlayEdge`] half-edges and shared
/// [`OverlayLabel`]s (`geos::operation::overlayng::OverlayGraph`).
///
/// Node lookup is O(1) via `HashMap<CoordKey2D, OverlayEdgeId>`, while node iteration
/// follows deterministic insertion order via `node_edges: Vec<OverlayEdgeId>`.
#[derive(Debug, Default, Clone)]
pub struct OverlayGraph {
    node_map: FxHashMap<CoordKey2D, OverlayEdgeId>,
    node_edges: Vec<OverlayEdgeId>,
    edges: Vec<OverlayEdge>,
    labels: Vec<OverlayLabel>,
}

impl OverlayGraph {
    /// Creates an empty `OverlayGraph`.
    #[inline]
    pub fn new() -> Self {
        Self::default()
    }

    /// Creates an empty `OverlayGraph` pre-sized for `num_undirected_edges` edges.
    pub fn with_capacity(num_undirected_edges: usize) -> Self {
        Self {
            node_map: fx_hash_map_with_capacity(num_undirected_edges),
            node_edges: Vec::with_capacity(num_undirected_edges),
            edges: Vec::with_capacity(num_undirected_edges * 2),
            labels: Vec::with_capacity(num_undirected_edges),
        }
    }

    /// Returns the total number of directed half-edges in the graph.
    #[inline]
    pub fn num_edges(&self) -> usize {
        self.edges.len()
    }

    /// Returns the number of distinct vertex nodes in the graph.
    #[inline]
    pub fn num_nodes(&self) -> usize {
        self.node_edges.len()
    }

    /// Returns an iterator over all directed [`OverlayEdgeId`]s in insertion order.
    #[inline]
    pub fn edge_ids(&self) -> impl ExactSizeIterator<Item = OverlayEdgeId> {
        (0..self.edges.len()).map(OverlayEdgeId)
    }

    /// Returns the slice of all directed [`OverlayEdge`]s.
    #[inline]
    pub fn edges(&self) -> &[OverlayEdge] {
        &self.edges
    }

    /// Returns a reference to half-edge `id`.
    #[inline]
    pub fn edge(&self, id: OverlayEdgeId) -> &OverlayEdge {
        &self.edges[id.0]
    }

    /// Returns a mutable reference to half-edge `id`.
    #[inline]
    pub fn edge_mut(&mut self, id: OverlayEdgeId) -> &mut OverlayEdge {
        &mut self.edges[id.0]
    }

    /// Returns a reference to [`OverlayLabel`] `id`.
    #[inline]
    pub fn label(&self, id: OverlayLabelId) -> &OverlayLabel {
        &self.labels[id.0]
    }

    /// Returns a mutable reference to [`OverlayLabel`] `id`.
    #[inline]
    pub fn label_mut(&mut self, id: OverlayLabelId) -> &mut OverlayLabel {
        &mut self.labels[id.0]
    }

    /// Returns a reference to the shared [`OverlayLabel`] of half-edge `e`.
    #[inline]
    pub fn edge_label(&self, e: OverlayEdgeId) -> &OverlayLabel {
        let lbl_id = self.edges[e.0].label;
        &self.labels[lbl_id.0]
    }

    /// Returns a mutable reference to the shared [`OverlayLabel`] of half-edge `e`.
    #[inline]
    pub fn edge_label_mut(&mut self, e: OverlayEdgeId) -> &mut OverlayLabel {
        let lbl_id = self.edges[e.0].label;
        &mut self.labels[lbl_id.0]
    }

    /// Returns the oriented location of half-edge `e` for input `geom_index` at `position`
    /// (`OverlayEdge::getLocation`).
    #[inline]
    pub fn edge_location(&self, e: OverlayEdgeId, geom_index: u8, position: Position) -> Location {
        let edge = &self.edges[e.0];
        self.labels[edge.label.0].get_location(geom_index, position, edge.direction)
    }

    /// Returns a deterministic slice containing one representative outgoing half-edge per
    /// graph node (`OverlayGraph::getNodeEdges`).
    #[inline]
    pub fn node_edges(&self) -> &[OverlayEdgeId] {
        &self.node_edges
    }

    /// Looks up a representative half-edge originating at `node_pt` (`OverlayGraph::getNodeEdge`).
    #[inline]
    pub fn get_node_edge(&self, node_pt: &impl Coord) -> Option<OverlayEdgeId> {
        self.node_map.get(&CoordKey2D::from_coord(node_pt)).copied()
    }

    /// Returns all directed half-edges marked as being in the result area
    /// (`OverlayGraph::getResultAreaEdges`).
    pub fn result_area_edges(&self) -> Vec<OverlayEdgeId> {
        self.edge_ids()
            .filter(|&id| self.edges[id.0].is_in_result_area)
            .collect()
    }

    // ------------------------------------------------------------------------
    // HalfEdge topological navigation & mutation helpers
    // ------------------------------------------------------------------------

    /// Returns the symmetric (opposite) half-edge of `e` (`OverlayEdge::symOE`).
    #[inline]
    pub fn sym(&self, e: OverlayEdgeId) -> OverlayEdgeId {
        self.edges[e.0].sym
    }

    /// Returns the origin coordinate of `e` (`HalfEdge::orig`).
    #[inline]
    pub fn orig(&self, e: OverlayEdgeId) -> &CoordinateXYZM {
        &self.edges[e.0].orig
    }

    /// Returns the destination coordinate of `e` (`HalfEdge::dest`).
    #[inline]
    pub fn dest(&self, e: OverlayEdgeId) -> &CoordinateXYZM {
        let sym = self.edges[e.0].sym;
        &self.edges[sym.0].orig
    }

    /// Returns the next half-edge CCW around `dest(e)` (`HalfEdge::next`).
    #[inline]
    pub fn next(&self, e: OverlayEdgeId) -> OverlayEdgeId {
        self.edges[e.0].next
    }

    /// Returns the next half-edge CCW around `orig(e)` (`HalfEdge::oNext` / `OverlayEdge::oNextOE`).
    #[inline]
    pub fn o_next(&self, e: OverlayEdgeId) -> OverlayEdgeId {
        let sym = self.edges[e.0].sym;
        self.edges[sym.0].next
    }

    /// Returns the edge previous to `e` (whose `next` is `e`) (`HalfEdge::prev`).
    pub fn prev(&self, e: OverlayEdgeId) -> OverlayEdgeId {
        let mut curr = e;
        let mut prev;
        loop {
            prev = curr;
            curr = self.o_next(curr);
            if curr == e {
                break;
            }
        }
        self.sym(prev)
    }

    /// Computes the number of half-edges originating at `orig(e)` (`HalfEdge::degree`).
    pub fn degree(&self, e: OverlayEdgeId) -> usize {
        let mut deg = 0usize;
        let mut curr = e;
        loop {
            deg += 1;
            curr = self.o_next(curr);
            if curr == e {
                break;
            }
        }
        deg
    }

    /// Finds the first node (degree != 2) previous to `e`, or `None` if `e` lies on an
    /// isolated ring (`HalfEdge::prevNode`).
    pub fn prev_node(&self, e: OverlayEdgeId) -> Option<OverlayEdgeId> {
        let mut curr = e;
        while self.degree(curr) == 2 {
            curr = self.prev(curr);
            if curr == e {
                return None;
            }
        }
        Some(curr)
    }

    /// Finds the edge originating at `orig(e)` whose destination equals `dest_pt` in 2D
    /// (`HalfEdge::find`).
    pub fn find_edge_to(&self, e: OverlayEdgeId, dest_pt: &impl Coord) -> Option<OverlayEdgeId> {
        let mut curr = e;
        loop {
            if self.dest(curr).equals_2d(dest_pt) {
                return Some(curr);
            }
            curr = self.o_next(curr);
            if curr == e {
                break;
            }
        }
        None
    }

    /// Tests whether both `e` and `sym(e)` are marked in the result area
    /// (`OverlayEdge::isInResultAreaBoth`).
    #[inline]
    pub fn is_in_result_area_both(&self, e: OverlayEdgeId) -> bool {
        let sym = self.edges[e.0].sym;
        self.edges[e.0].is_in_result_area && self.edges[sym.0].is_in_result_area
    }

    /// Tests whether either `e` or `sym(e)` is marked in the result (area or line)
    /// (`OverlayEdge::isInResultEither`).
    #[inline]
    pub fn is_in_result_either(&self, e: OverlayEdgeId) -> bool {
        let sym = self.edges[e.0].sym;
        self.edges[e.0].is_in_result() || self.edges[sym.0].is_in_result()
    }

    /// Marks both `e` and `sym(e)` as in the result area (`OverlayEdge::markInResultAreaBoth`).
    #[inline]
    pub fn mark_in_result_area_both(&mut self, e: OverlayEdgeId) {
        let sym = self.edges[e.0].sym;
        self.edges[e.0].is_in_result_area = true;
        self.edges[sym.0].is_in_result_area = true;
    }

    /// Unmarks both `e` and `sym(e)` from the result area
    /// (`OverlayEdge::unmarkFromResultAreaBoth`).
    #[inline]
    pub fn unmark_from_result_area_both(&mut self, e: OverlayEdgeId) {
        let sym = self.edges[e.0].sym;
        self.edges[e.0].is_in_result_area = false;
        self.edges[sym.0].is_in_result_area = false;
    }

    /// Marks both `e` and `sym(e)` as in the result line (`OverlayEdge::markInResultLine`).
    #[inline]
    pub fn mark_in_result_line(&mut self, e: OverlayEdgeId) {
        let sym = self.edges[e.0].sym;
        self.edges[e.0].is_in_result_line = true;
        self.edges[sym.0].is_in_result_line = true;
    }

    /// Marks both `e` and `sym(e)` as visited (`OverlayEdge::markVisitedBoth`).
    #[inline]
    pub fn mark_visited_both(&mut self, e: OverlayEdgeId) {
        let sym = self.edges[e.0].sym;
        self.edges[e.0].is_visited = true;
        self.edges[sym.0].is_visited = true;
    }

    /// Compares angular directions of two half-edges sharing the same origin
    /// (`HalfEdge::compareAngularDirection`).
    pub fn compare_angular_direction(
        &self,
        e1: OverlayEdgeId,
        e2: OverlayEdgeId,
    ) -> GeosResult<i32> {
        let a = &self.edges[e1.0];
        let b = &self.edges[e2.0];
        debug_assert!(a.orig.equals_2d(&b.orig));

        if a.dir_pt.equals_2d(&b.dir_pt) {
            return Ok(0);
        }

        let q1 = Quadrant::from_deltas(a.direction_x(), a.direction_y())?.as_i32();
        let q2 = Quadrant::from_deltas(b.direction_x(), b.direction_y())?.as_i32();
        if q1 > q2 {
            return Ok(1);
        }
        if q1 < q2 {
            return Ok(-1);
        }

        Ok(Orientation::index(&b.orig, &b.dir_pt, &a.dir_pt))
    }

    /// Tests whether the star of half-edges around `orig(node_edge)` is strictly sorted CCW
    /// (`HalfEdge::isEdgesSorted`).
    pub fn is_edges_sorted(&self, node_edge: OverlayEdgeId) -> GeosResult<bool> {
        let lowest = self.find_lowest(node_edge)?;
        let mut e = lowest;
        loop {
            let e_next = self.o_next(e);
            if e_next == lowest {
                break;
            }
            if self.compare_angular_direction(e_next, e)? <= 0 {
                return Ok(false);
            }
            e = e_next;
            if e == lowest {
                break;
            }
        }
        Ok(true)
    }

    fn find_lowest(&self, start: OverlayEdgeId) -> GeosResult<OverlayEdgeId> {
        let mut lowest = start;
        let mut e = self.o_next(start);
        while e != start {
            if self.compare_angular_direction(e, lowest)? < 0 {
                lowest = e;
            }
            e = self.o_next(e);
        }
        Ok(lowest)
    }

    // ------------------------------------------------------------------------
    // Edge Insertion
    // ------------------------------------------------------------------------

    /// Adds a noded, merged [`Edge`] into the graph as a symmetric pair of
    /// [`OverlayEdge`]s sharing a single [`OverlayLabel`] (`OverlayGraph::addEdge`).
    ///
    /// Returns the forward half-edge's [`OverlayEdgeId`].
    pub fn add_edge(&mut self, edge: Edge) -> GeosResult<OverlayEdgeId> {
        let is_curved = edge.is_curved();
        let label_id = self.create_overlay_label(&edge);
        let pts = edge.into_coordinates();
        if pts.len() < 2 {
            return Err(GeosError::illegal_argument(
                "OverlayGraph edge requires at least 2 coordinates",
            ));
        }
        let (e0, e1) = self.create_edge_pair(pts, label_id, is_curved);
        self.insert_into_node_star(e0)?;
        self.insert_into_node_star(e1)?;
        Ok(e0)
    }

    /// Creates and stores a populated [`OverlayLabel`] from `edge`
    /// (`OverlayGraph::createOverlayLabel`).
    pub fn create_overlay_label(&mut self, edge: &Edge) -> OverlayLabelId {
        let id = OverlayLabelId(self.labels.len());
        self.labels.push(edge.create_label());
        id
    }

    fn create_edge_pair(
        &mut self,
        pts: Arc<CoordinateSequence>,
        label: OverlayLabelId,
        is_curved: bool,
    ) -> (OverlayEdgeId, OverlayEdgeId) {
        let e0_id = OverlayEdgeId(self.edges.len());
        let e1_id = OverlayEdgeId(self.edges.len() + 1);

        let dir_pt0 = OverlayUtil::get_direction_point(&pts, true, is_curved);
        let dir_pt1 = OverlayUtil::get_direction_point(&pts, false, is_curved);
        let orig0 = pts.get_xyzm(0);
        let orig1 = pts.get_xyzm(pts.len() - 1);

        let e0 = OverlayEdge {
            orig: orig0,
            sym: e1_id,
            next: e1_id,
            pts: Arc::clone(&pts),
            direction: true,
            is_curved,
            dir_pt: dir_pt0,
            label,
            is_in_result_area: false,
            is_in_result_line: false,
            is_visited: false,
            next_result_edge: None,
            edge_ring: None,
            max_edge_ring: None,
            next_result_max_edge: None,
        };
        let e1 = OverlayEdge {
            orig: orig1,
            sym: e0_id,
            next: e0_id,
            pts,
            direction: false,
            is_curved,
            dir_pt: dir_pt1,
            label,
            is_in_result_area: false,
            is_in_result_line: false,
            is_visited: false,
            next_result_edge: None,
            edge_ring: None,
            max_edge_ring: None,
            next_result_max_edge: None,
        };

        self.edges.push(e0);
        self.edges.push(e1);
        (e0_id, e1_id)
    }

    fn insert_into_node_star(&mut self, e: OverlayEdgeId) -> GeosResult<()> {
        let key = CoordKey2D::from_coord(&self.edges[e.0].orig);
        if let Some(&node_edge) = self.node_map.get(&key) {
            self.insert_at_star(node_edge, e)?;
        } else {
            self.node_map.insert(key, e);
            self.node_edges.push(e);
        }
        Ok(())
    }

    fn insert_at_star(&mut self, node_edge: OverlayEdgeId, e_add: OverlayEdgeId) -> GeosResult<()> {
        if self.o_next(node_edge) == node_edge {
            self.insert_after(node_edge, e_add);
            return Ok(());
        }
        let e_prev = self.insertion_edge(node_edge, e_add)?;
        self.insert_after(e_prev, e_add);
        Ok(())
    }

    fn insertion_edge(
        &self,
        node_edge: OverlayEdgeId,
        e_add: OverlayEdgeId,
    ) -> GeosResult<OverlayEdgeId> {
        let mut e_prev = node_edge;
        loop {
            let e_next = self.o_next(e_prev);
            let cmp_next_prev = self.compare_angular_direction(e_next, e_prev)?;
            let cmp_add_prev = self.compare_angular_direction(e_add, e_prev)?;
            let cmp_add_next = self.compare_angular_direction(e_add, e_next)?;

            // Case 1: General case (e_next > e_prev)
            if cmp_next_prev > 0 && cmp_add_prev >= 0 && cmp_add_next <= 0 {
                return Ok(e_prev);
            }
            // Case 2: Origin-crossing gap (e_next <= e_prev)
            if cmp_next_prev <= 0 && (cmp_add_next <= 0 || cmp_add_prev >= 0) {
                return Ok(e_prev);
            }

            e_prev = e_next;
            if e_prev == node_edge {
                break;
            }
        }
        Err(GeosError::assertion_failed(
            "HalfEdge::insertionEdge failed to locate angular slot",
        ))
    }

    fn insert_after(&mut self, e_prev: OverlayEdgeId, e_add: OverlayEdgeId) {
        debug_assert!(self.edges[e_prev.0]
            .orig
            .equals_2d(&self.edges[e_add.0].orig));
        let save = self.o_next(e_prev);
        let prev_sym = self.edges[e_prev.0].sym;
        let add_sym = self.edges[e_add.0].sym;
        self.edges[prev_sym.0].next = e_add;
        self.edges[add_sym.0].next = save;
    }

    /// Formats a single half-edge with its label and symmetric half-edge label for debugging.
    pub fn fmt_edge(&self, e: OverlayEdgeId, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let oe = &self.edges[e.0];
        let sym = &self.edges[oe.sym.0];
        write!(f, "OE( {}", oe.orig)?;
        if oe.pts.len() > 2 {
            write!(f, ", {}", oe.dir_pt)?;
        }
        write!(f, " .. {} ) ", sym.orig)?;
        self.labels[oe.label.0].fmt_directed(oe.direction, f)?;
        write!(f, "{} / Sym: ", oe.result_symbol())?;
        self.labels[sym.label.0].fmt_directed(sym.direction, f)?;
        f.write_str(sym.result_symbol())
    }
}

impl fmt::Display for OverlayGraph {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "OGRPH")?;
        write!(f, "NODEMAP [{}]", self.node_edges.len())?;
        for &node_edge in &self.node_edges {
            write!(f, "\n {} ", self.edges[node_edge.0].orig)?;
            self.fmt_edge(node_edge, f)?;
        }
        writeln!(f)?;
        write!(f, "EDGES [{}]", self.edges.len())?;
        for id in self.edge_ids() {
            write!(f, "\n ")?;
            self.fmt_edge(id, f)?;
            write!(f, " ")?;
        }
        writeln!(f)
    }
}

// ============================================================================
// OverlayLabeller
// ============================================================================

/// Computes complete topological labels for all edges in an [`OverlayGraph`] and marks
/// result area boundary edges (`geos::operation::overlayng::OverlayLabeller`).
pub struct OverlayLabeller<'g, 'i> {
    graph: &'g mut OverlayGraph,
    input_geometry: &'g InputGeometry<'i>,
}

impl<'g, 'i> OverlayLabeller<'g, 'i> {
    /// Creates an `OverlayLabeller` operating on `graph` with `input_geometry`.
    #[inline]
    pub fn new(graph: &'g mut OverlayGraph, input_geometry: &'g InputGeometry<'i>) -> Self {
        Self {
            graph,
            input_geometry,
        }
    }

    /// Returns a read-only reference to the underlying [`OverlayGraph`].
    #[inline]
    pub fn graph(&self) -> &OverlayGraph {
        self.graph
    }

    /// Computes complete topological labelling for every edge in the graph
    /// (`OverlayLabeller::computeLabelling`).
    pub fn compute_labelling(&mut self) -> GeosResult<()> {
        let nodes: Vec<OverlayEdgeId> = self.graph.node_edges().to_vec();
        self.label_area_node_edges(&nodes)?;
        self.label_connected_linear_edges();

        // Collapsed edges with still-unknown location are disconnected from boundary edges
        // and can be labelled from their parent ring role (shell -> Exterior, hole -> Interior).
        self.label_collapsed_edges();
        self.label_connected_linear_edges();

        self.label_disconnected_edges();
        Ok(())
    }

    fn label_area_node_edges(&mut self, nodes: &[OverlayEdgeId]) -> GeosResult<()> {
        for &node_edge in nodes {
            self.propagate_area_locations(node_edge, 0)?;
            if self.input_geometry.has_edges(1) {
                self.propagate_area_locations(node_edge, 1)?;
            }
        }
        Ok(())
    }

    /// Scans CCW around `node_edge`, propagating side locations for areal input `geom_index`
    /// to incident non-boundary edges and verifying topological consistency
    /// (`OverlayLabeller::propagateAreaLocations`).
    pub fn propagate_area_locations(
        &mut self,
        node_edge: OverlayEdgeId,
        geom_index: u8,
    ) -> GeosResult<()> {
        if !self.input_geometry.is_area(geom_index) {
            return Ok(());
        }
        if self.graph.degree(node_edge) == 1 {
            return Ok(());
        }

        let Some(e_start) = self.find_propagation_start_edge(node_edge, geom_index)? else {
            return Ok(());
        };

        let mut curr_loc = self
            .graph
            .edge_location(e_start, geom_index, Position::Left);
        let mut e = self.graph.o_next(e_start);

        loop {
            let is_boundary = self.graph.edge_label(e).is_boundary(geom_index);
            if !is_boundary {
                self.graph
                    .edge_label_mut(e)
                    .set_location_line(geom_index, curr_loc);
            } else {
                if !self.graph.edge_label(e).has_sides(geom_index) {
                    return Err(GeosError::assertion_failed(
                        "Boundary edge label missing side locations",
                    ));
                }
                let loc_right = self.graph.edge_location(e, geom_index, Position::Right);
                if loc_right != curr_loc {
                    let orig = *self.graph.orig(e);
                    return Err(GeosError::topology_at_xy(
                        format!(
                            "side location conflict at {orig}. This can occur if the input geometry is invalid."
                        ),
                        orig.x,
                        orig.y,
                    ));
                }
                let loc_left = self.graph.edge_location(e, geom_index, Position::Left);
                if loc_left == Location::None {
                    return Err(GeosError::assertion_failed("found single null side"));
                }
                curr_loc = loc_left;
            }

            e = self.graph.o_next(e);
            if e == e_start {
                break;
            }
        }

        Ok(())
    }

    fn find_propagation_start_edge(
        &self,
        node_edge: OverlayEdgeId,
        geom_index: u8,
    ) -> GeosResult<Option<OverlayEdgeId>> {
        let mut e_start = node_edge;
        loop {
            let lbl = self.graph.edge_label(e_start);
            if lbl.is_boundary(geom_index) {
                if !lbl.has_sides(geom_index) {
                    return Err(GeosError::assertion_failed(
                        "Boundary edge label missing side locations",
                    ));
                }
                return Ok(Some(e_start));
            }
            e_start = self.graph.o_next(e_start);
            if e_start == node_edge {
                break;
            }
        }
        Ok(None)
    }

    fn label_collapsed_edges(&mut self) {
        let num_edges = self.graph.num_edges();
        for idx in 0..num_edges {
            let edge_id = OverlayEdgeId(idx);
            if self.graph.edge_label(edge_id).is_line_location_unknown(0) {
                self.label_collapsed_edge(edge_id, 0);
            }
            if self.graph.edge_label(edge_id).is_line_location_unknown(1) {
                self.label_collapsed_edge(edge_id, 1);
            }
        }
    }

    fn label_collapsed_edge(&mut self, edge_id: OverlayEdgeId, geom_index: u8) {
        let lbl = self.graph.edge_label_mut(edge_id);
        if !lbl.is_collapse(geom_index) {
            return;
        }
        lbl.set_location_collapse(geom_index);
    }

    fn label_connected_linear_edges(&mut self) {
        self.propagate_linear_locations(0);
        if self.input_geometry.has_edges(1) {
            self.propagate_linear_locations(1);
        }
    }

    fn propagate_linear_locations(&mut self, geom_index: u8) {
        let linear_edges = self.find_linear_edges_with_location(geom_index);
        if linear_edges.is_empty() {
            return;
        }

        let mut edge_stack: VecDeque<OverlayEdgeId> = linear_edges.into();
        let is_input_line = self.input_geometry.is_line(geom_index);

        while let Some(line_edge) = edge_stack.pop_front() {
            self.propagate_linear_location_at_node(
                line_edge,
                geom_index,
                is_input_line,
                &mut edge_stack,
            );
        }
    }

    fn propagate_linear_location_at_node(
        &mut self,
        e_node: OverlayEdgeId,
        geom_index: u8,
        is_input_line: bool,
        edge_stack: &mut VecDeque<OverlayEdgeId>,
    ) {
        let line_loc = self.graph.edge_label(e_node).get_line_location(geom_index);
        if is_input_line && line_loc != Location::Exterior {
            return;
        }

        let mut e = self.graph.o_next(e_node);
        loop {
            if self
                .graph
                .edge_label(e)
                .is_line_location_unknown(geom_index)
            {
                self.graph
                    .edge_label_mut(e)
                    .set_location_line(geom_index, line_loc);
                edge_stack.push_front(self.graph.sym(e));
            }
            e = self.graph.o_next(e);
            if e == e_node {
                break;
            }
        }
    }

    fn find_linear_edges_with_location(&self, geom_index: u8) -> Vec<OverlayEdgeId> {
        let mut linear_edges = Vec::new();
        for edge_id in self.graph.edge_ids() {
            let lbl = self.graph.edge_label(edge_id);
            if lbl.is_linear(geom_index) && !lbl.is_line_location_unknown(geom_index) {
                linear_edges.push(edge_id);
            }
        }
        linear_edges
    }

    fn label_disconnected_edges(&mut self) {
        let num_edges = self.graph.num_edges();
        for idx in 0..num_edges {
            let edge_id = OverlayEdgeId(idx);
            if self.graph.edge_label(edge_id).is_line_location_unknown(0) {
                self.label_disconnected_edge(edge_id, 0);
            }
            if self.graph.edge_label(edge_id).is_line_location_unknown(1) {
                self.label_disconnected_edge(edge_id, 1);
            }
        }
    }

    fn label_disconnected_edge(&mut self, edge_id: OverlayEdgeId, geom_index: u8) {
        if !self.input_geometry.is_area(geom_index) {
            self.graph
                .edge_label_mut(edge_id)
                .set_location_all(geom_index, Location::Exterior);
            return;
        }

        let edge_loc = self.locate_edge_both_ends(geom_index, edge_id);
        self.graph
            .edge_label_mut(edge_id)
            .set_location_all(geom_index, edge_loc);
    }

    fn locate_edge_both_ends(&self, geom_index: u8, edge_id: OverlayEdgeId) -> Location {
        let orig = self.graph.orig(edge_id).to_xy();
        let dest = self.graph.dest(edge_id).to_xy();
        let loc_orig = self.input_geometry.locate_point_in_area(geom_index, &orig);
        let loc_dest = self.input_geometry.locate_point_in_area(geom_index, &dest);
        if loc_orig != Location::Exterior && loc_dest != Location::Exterior {
            Location::Interior
        } else {
            Location::Exterior
        }
    }

    /// Marks every directed half-edge whose right-side locations satisfy `op_code`
    /// (`OverlayLabeller::markResultAreaEdges`).
    pub fn mark_result_area_edges(&mut self, op_code: OverlayOpCode) {
        let num_edges = self.graph.num_edges();
        for idx in 0..num_edges {
            Self::mark_in_result_area(self.graph, OverlayEdgeId(idx), op_code);
        }
    }

    /// Marks a single directed half-edge if it belongs to the result area boundary
    /// (`OverlayLabeller::markInResultArea`).
    pub fn mark_in_result_area(graph: &mut OverlayGraph, e: OverlayEdgeId, op_code: OverlayOpCode) {
        let is_forward = graph.edge(e).is_forward();
        let lbl = graph.edge_label(e);
        if lbl.is_boundary_either()
            && op_code.is_result_of_op(
                lbl.get_location_boundary_or_line(0, Position::Right, is_forward),
                lbl.get_location_boundary_or_line(1, Position::Right, is_forward),
            )
        {
            graph.edge_mut(e).mark_in_result_area();
        }
    }

    /// Unmarks symmetric pairs where both half-edges were marked in the result area
    /// (merging edge-adjacent result areas) (`OverlayLabeller::unmarkDuplicateEdgesFromResultArea`).
    pub fn unmark_duplicate_edges_from_result_area(&mut self) {
        let num_edges = self.graph.num_edges();
        for idx in 0..num_edges {
            let edge_id = OverlayEdgeId(idx);
            if self.graph.is_in_result_area_both(edge_id) {
                self.graph.unmark_from_result_area_both(edge_id);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::{Geometry, GeometryFactory};
    use crate::overlay::overlayng::edge::EdgeNodingBuilder;

    fn square(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Geometry {
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
            CoordinateXY::new(x0, y0),
            CoordinateXY::new(x0, y1),
            CoordinateXY::new(x1, y1),
            CoordinateXY::new(x1, y0),
            CoordinateXY::new(x0, y0),
        ]))
        .unwrap()
        .into()
    }

    #[test]
    fn overlay_graph_ccw_star_sorting_and_labeller_end_to_end() {
        let gf = GeometryFactory::new();
        let sq_a = square(&gf, 0.0, 0.0, 10.0, 10.0);
        let sq_b = square(&gf, 5.0, 5.0, 15.0, 15.0);

        let mut builder = EdgeNodingBuilder::new(None, None);
        let edges = builder.build(&sq_a, Some(&sq_b)).unwrap();
        // Each square splits at its start/end vertex plus the two crossings (5,10) and (10,5) => 6 edges
        assert_eq!(edges.len(), 6);

        let mut graph = OverlayGraph::with_capacity(edges.len());
        for e in edges {
            graph.add_edge(e).unwrap();
        }

        // 6 undirected edges => 12 directed half-edges, 4 nodes: (0,0), (5,5), (5,10), (10,5)
        assert_eq!(graph.num_edges(), 12);
        assert_eq!(graph.num_nodes(), 4);

        for &node_edge in graph.node_edges() {
            assert!(graph.is_edges_sorted(node_edge).unwrap());
        }
        assert_eq!(
            graph.degree(graph.get_node_edge(&CoordinateXY::new(5.0, 10.0)).unwrap()),
            4
        );
        assert_eq!(
            graph.degree(graph.get_node_edge(&CoordinateXY::new(10.0, 5.0)).unwrap()),
            4
        );

        let input_geom = InputGeometry::new(&sq_a, Some(&sq_b));

        // Intersection of two overlapping squares: 5x5 square (perimeter 20)
        let mut graph_int = graph.clone();
        {
            let mut labeller = OverlayLabeller::new(&mut graph_int, &input_geom);
            labeller.compute_labelling().unwrap();
            labeller.mark_result_area_edges(OverlayOpCode::Intersection);
            labeller.unmark_duplicate_edges_from_result_area();
        }
        assert_eq!(graph_int.result_area_edges().len(), 3);
        let int_lines = OverlayUtil::to_lines(&graph_int, false, &gf).unwrap();
        assert!((int_lines.length() - 20.0).abs() < 1e-12);

        // Union of two overlapping squares: L-shaped union (perimeter 60)
        let mut graph_union = graph.clone();
        {
            let mut labeller = OverlayLabeller::new(&mut graph_union, &input_geom);
            labeller.compute_labelling().unwrap();
            labeller.mark_result_area_edges(OverlayOpCode::Union);
            labeller.unmark_duplicate_edges_from_result_area();
        }
        assert_eq!(graph_union.result_area_edges().len(), 3);
        let union_lines = OverlayUtil::to_lines(&graph_union, false, &gf).unwrap();
        assert!((union_lines.length() - 60.0).abs() < 1e-12);

        // Difference A - B: L-shape (perimeter 40)
        let mut graph_diff = graph.clone();
        {
            let mut labeller = OverlayLabeller::new(&mut graph_diff, &input_geom);
            labeller.compute_labelling().unwrap();
            labeller.mark_result_area_edges(OverlayOpCode::Difference);
            labeller.unmark_duplicate_edges_from_result_area();
        }
        assert_eq!(graph_diff.result_area_edges().len(), 4);
        let diff_lines = OverlayUtil::to_lines(&graph_diff, false, &gf).unwrap();
        assert!((diff_lines.length() - 40.0).abs() < 1e-12);

        // SymDifference: both L-shapes (perimeter 40 + 40 = 80)
        let mut graph_sym = graph;
        {
            let mut labeller = OverlayLabeller::new(&mut graph_sym, &input_geom);
            labeller.compute_labelling().unwrap();
            labeller.mark_result_area_edges(OverlayOpCode::SymDifference);
            labeller.unmark_duplicate_edges_from_result_area();
        }
        assert_eq!(graph_sym.result_area_edges().len(), 6);
        let sym_lines = OverlayUtil::to_lines(&graph_sym, false, &gf).unwrap();
        assert!((sym_lines.length() - 80.0).abs() < 1e-12);
    }

    #[test]
    fn overlay_labeller_disconnected_contained_ring_and_adjacent_unmark() {
        let gf = GeometryFactory::new();

        // 1. Disconnected inner square B wholly inside A => labelled Interior of A via PIP
        let outer = square(&gf, 0.0, 0.0, 20.0, 20.0);
        let inner = square(&gf, 5.0, 5.0, 15.0, 15.0);
        let mut builder = EdgeNodingBuilder::new(None, None);
        let edges = builder.build(&outer, Some(&inner)).unwrap();
        let mut graph = OverlayGraph::new();
        for e in edges {
            graph.add_edge(e).unwrap();
        }
        let ig = InputGeometry::new(&outer, Some(&inner));
        {
            let mut labeller = OverlayLabeller::new(&mut graph, &ig);
            labeller.compute_labelling().unwrap();
            labeller.mark_result_area_edges(OverlayOpCode::Intersection);
            labeller.unmark_duplicate_edges_from_result_area();
        }
        // Only the inner ring (1 directed edge, perimeter 40) bounds the intersection
        assert_eq!(graph.result_area_edges().len(), 1);
        let inner_lines = OverlayUtil::to_lines(&graph, false, &gf).unwrap();
        assert!((inner_lines.length() - 40.0).abs() < 1e-12);

        // 2. Two edge-adjacent squares under Union => shared edge marked on both sides, then unmarked
        let left = square(&gf, 0.0, 0.0, 10.0, 10.0);
        let right = square(&gf, 10.0, 0.0, 20.0, 10.0);
        let mut b2 = EdgeNodingBuilder::new(None, None);
        let edges2 = b2.build(&left, Some(&right)).unwrap();
        // Left splits into 2 outer + shared seam; right adds 1 outer => 4 merged edges
        assert_eq!(edges2.len(), 4);
        let mut g2 = OverlayGraph::new();
        for e in edges2 {
            g2.add_edge(e).unwrap();
        }
        let ig2 = InputGeometry::new(&left, Some(&right));
        {
            let mut labeller = OverlayLabeller::new(&mut g2, &ig2);
            labeller.compute_labelling().unwrap();
            labeller.mark_result_area_edges(OverlayOpCode::Union);
            // Before unmarking: 3 outer edges + both sides of seam (2) = 5
            assert_eq!(labeller.graph().result_area_edges().len(), 5);
            labeller.unmark_duplicate_edges_from_result_area();
            // After unmarking: only outer perimeter (3 edges, total length 60)
            assert_eq!(labeller.graph().result_area_edges().len(), 3);
        }
        let merged_lines = OverlayUtil::to_lines(&g2, false, &gf).unwrap();
        assert!((merged_lines.length() - 60.0).abs() < 1e-12);
    }
}
