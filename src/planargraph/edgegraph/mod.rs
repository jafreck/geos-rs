//! Safe arena-indexed half-edge graph framework matching GEOS 3.15.1 (`geos::edgegraph`):
//! - [`HalfEdgeId`]
//! - [`HalfEdge`]
//! - [`MarkedEdge`], [`MarkData`], [`MarkHalfEdge`]
//! - [`EdgeGraph`]
//! - [`EdgeGraphBuilder`]

use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::fmt;

use crate::core::{
    Coord, CoordKey2D, CoordinateSequence, CoordinateXY, CoordinateXYZM, GeosResult, Orientation,
    Quadrant,
};
use crate::geom::util::apply_component_filter_ro;
use crate::geom::{
    FnGeometryComponentFilter, Geometry, GeometryCollection, GeometryRef, LineString, LinearRing,
};

// ============================================================================
// Arena handle
// ============================================================================

/// Strongly-typed arena index identifying a [`HalfEdge`] inside an [`EdgeGraph`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct HalfEdgeId(usize);

impl HalfEdgeId {
    /// Creates a [`HalfEdgeId`] from a raw arena index.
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

impl fmt::Display for HalfEdgeId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "HalfEdgeId({})", self.0)
    }
}

// ============================================================================
// HalfEdge & MarkHalfEdge
// ============================================================================

/// A directed component of an edge in an [`EdgeGraph`] (`geos::edgegraph::HalfEdge`).
///
/// Half-edges occur in symmetric pairs linked via [`HalfEdge::sym`] and ordered CCW
/// around each origin vertex via the [`EdgeGraph::o_next`] ring (`sym().next()`).
///
/// Generic parameter `T` carries subclass payload data (default `()` for plain
/// `HalfEdge`, [`MarkData`] for [`MarkHalfEdge`], etc.). An optional direction point
/// override supports multi-vertex edges (such as `OverlayEdge`) whose initial tangent
/// point differs from `dest()`.
#[derive(Debug, Clone, PartialEq)]
pub struct HalfEdge<T = ()> {
    orig: CoordinateXYZM,
    dir_pt: Option<CoordinateXY>,
    sym: Option<HalfEdgeId>,
    next: Option<HalfEdgeId>,
    data: T,
}

impl<T: Default> HalfEdge<T> {
    /// Creates a new unlinked half-edge originating at `orig` with default payload data.
    #[inline]
    pub fn new(orig: CoordinateXYZM) -> Self {
        Self {
            orig,
            dir_pt: None,
            sym: None,
            next: None,
            data: T::default(),
        }
    }
}

impl<T> HalfEdge<T> {
    /// Creates a new unlinked half-edge originating at `orig` with explicit `data`.
    #[inline]
    pub const fn with_data(orig: CoordinateXYZM, data: T) -> Self {
        Self {
            orig,
            dir_pt: None,
            sym: None,
            next: None,
            data,
        }
    }

    /// Creates a new unlinked half-edge originating at `orig` with a custom direction
    /// point `dir_pt` and explicit `data`.
    #[inline]
    pub const fn with_direction_pt(orig: CoordinateXYZM, dir_pt: CoordinateXY, data: T) -> Self {
        Self {
            orig,
            dir_pt: Some(dir_pt),
            sym: None,
            next: None,
            data,
        }
    }

    /// Returns the origin coordinate of this half-edge (`HalfEdge::orig`).
    #[inline]
    pub const fn orig(&self) -> CoordinateXYZM {
        self.orig
    }

    /// Returns the 2D origin coordinate of this half-edge.
    #[inline]
    pub const fn orig_xy(&self) -> CoordinateXY {
        CoordinateXY::new(self.orig.x, self.orig.y)
    }

    /// Returns the optional overridden direction point, if set.
    ///
    /// When `None`, [`EdgeGraph::direction_pt`] defaults to the destination coordinate.
    #[inline]
    pub const fn direction_pt_override(&self) -> Option<CoordinateXY> {
        self.dir_pt
    }

    /// Sets or clears the overridden direction point for angular ordering.
    #[inline]
    pub fn set_direction_pt(&mut self, dir_pt: Option<CoordinateXY>) {
        self.dir_pt = dir_pt;
    }

    /// Returns the handle of the symmetric (opposite) half-edge, if linked (`HalfEdge::sym`).
    #[inline]
    pub const fn sym(&self) -> Option<HalfEdgeId> {
        self.sym
    }

    /// Sets the symmetric (opposite) half-edge handle.
    #[inline]
    pub fn set_sym(&mut self, sym: HalfEdgeId) {
        self.sym = Some(sym);
    }

    /// Returns the handle of the next half-edge CCW around the destination vertex,
    /// if linked (`HalfEdge::next`).
    #[inline]
    pub const fn next(&self) -> Option<HalfEdgeId> {
        self.next
    }

    /// Sets the handle of the next half-edge CCW around the destination vertex (`HalfEdge::setNext`).
    #[inline]
    pub fn set_next(&mut self, next: HalfEdgeId) {
        self.next = Some(next);
    }

    /// Returns a shared reference to this half-edge's payload data.
    #[inline]
    pub const fn data(&self) -> &T {
        &self.data
    }

    /// Returns a mutable reference to this half-edge's payload data.
    #[inline]
    pub fn data_mut(&mut self) -> &mut T {
        &mut self.data
    }
}

/// Trait implemented by half-edge payloads that carry a boolean mark flag
/// (`geos::edgegraph::MarkHalfEdge`).
pub trait MarkedEdge {
    /// Returns `true` if this half-edge is marked.
    fn is_marked(&self) -> bool;

    /// Sets the mark flag on this half-edge.
    fn set_mark(&mut self, is_marked: bool);

    /// Marks this half-edge (`set_mark(true)`).
    #[inline]
    fn mark(&mut self) {
        self.set_mark(true);
    }
}

impl<T: MarkedEdge> MarkedEdge for HalfEdge<T> {
    #[inline]
    fn is_marked(&self) -> bool {
        self.data.is_marked()
    }

    #[inline]
    fn set_mark(&mut self, is_marked: bool) {
        self.data.set_mark(is_marked);
    }
}

/// Payload for [`MarkHalfEdge`] storing a single boolean mark flag.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct MarkData {
    is_marked: bool,
}

impl MarkData {
    /// Creates an unmarked [`MarkData`] (`is_marked = false`).
    #[inline]
    pub const fn new() -> Self {
        Self { is_marked: false }
    }

    /// Returns `true` if marked.
    #[inline]
    pub const fn is_marked(&self) -> bool {
        self.is_marked
    }

    /// Marks this edge (`is_marked = true`).
    #[inline]
    pub fn mark(&mut self) {
        self.is_marked = true;
    }

    /// Sets the mark value.
    #[inline]
    pub fn set_mark(&mut self, is_marked: bool) {
        self.is_marked = is_marked;
    }
}

impl MarkedEdge for MarkData {
    #[inline]
    fn is_marked(&self) -> bool {
        self.is_marked
    }

    #[inline]
    fn set_mark(&mut self, is_marked: bool) {
        self.is_marked = is_marked;
    }
}

/// A [`HalfEdge`] supporting a boolean mark flag (`geos::edgegraph::MarkHalfEdge`).
pub type MarkHalfEdge = HalfEdge<MarkData>;

impl MarkHalfEdge {
    /// Tests whether this half-edge is marked (`MarkHalfEdge::isMarked()`).
    #[inline]
    pub const fn is_marked(&self) -> bool {
        self.data.is_marked
    }

    /// Marks this half-edge (`MarkHalfEdge::mark()`).
    #[inline]
    pub fn mark(&mut self) {
        self.data.is_marked = true;
    }

    /// Sets the mark flag on this half-edge (`MarkHalfEdge::setMark(bool)`).
    #[inline]
    pub fn set_mark(&mut self, is_marked: bool) {
        self.data.is_marked = is_marked;
    }

    /// Tests whether half-edge `e` in `graph` is marked (`MarkHalfEdge::isMarked(HalfEdge*)`).
    #[inline]
    pub fn is_marked_in<T: MarkedEdge>(graph: &EdgeGraph<T>, e: HalfEdgeId) -> bool {
        graph.is_marked(e)
    }

    /// Marks half-edge `e` in `graph` (`MarkHalfEdge::mark(HalfEdge*)`).
    #[inline]
    pub fn mark_in<T: MarkedEdge>(graph: &mut EdgeGraph<T>, e: HalfEdgeId) {
        graph.mark(e);
    }

    /// Sets the mark flag on half-edge `e` in `graph` (`MarkHalfEdge::setMark(HalfEdge*, bool)`).
    #[inline]
    pub fn set_mark_in<T: MarkedEdge>(graph: &mut EdgeGraph<T>, e: HalfEdgeId, is_marked: bool) {
        graph.set_mark(e, is_marked);
    }

    /// Marks both `e` and its symmetric half-edge in `graph` (`MarkHalfEdge::markBoth`).
    #[inline]
    pub fn mark_both_in<T: MarkedEdge>(graph: &mut EdgeGraph<T>, e: HalfEdgeId) {
        graph.mark_both(e);
    }

    /// Sets the mark flag on both `e` and its symmetric half-edge in `graph`
    /// (`MarkHalfEdge::setMarkBoth`).
    #[inline]
    pub fn set_mark_both_in<T: MarkedEdge>(
        graph: &mut EdgeGraph<T>,
        e: HalfEdgeId,
        is_marked: bool,
    ) {
        graph.set_mark_both(e, is_marked);
    }
}

// ============================================================================
// EdgeGraph
// ============================================================================

/// A safe arena-indexed graph of [`HalfEdge`] pairs (`geos::edgegraph::EdgeGraph`).
///
/// Tracks one representative incident half-edge per vertex in a deterministic
/// lexicographically ordered [`BTreeMap`] (matching C++ `std::map<CoordinateXY, HalfEdge*>`),
/// and stores all half-edges in a contiguous arena addressed by [`HalfEdgeId`].
#[derive(Debug, Clone)]
pub struct EdgeGraph<T = ()> {
    edges: Vec<HalfEdge<T>>,
    vertex_map: BTreeMap<CoordKey2D, HalfEdgeId>,
}

impl<T> Default for EdgeGraph<T> {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl<T> EdgeGraph<T> {
    /// Creates an empty [`EdgeGraph`].
    #[inline]
    pub fn new() -> Self {
        Self {
            edges: Vec::new(),
            vertex_map: BTreeMap::new(),
        }
    }

    /// Returns the total number of half-edges stored in this graph.
    #[inline]
    pub fn len(&self) -> usize {
        self.edges.len()
    }

    /// Returns `true` if this graph contains no half-edges.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.edges.is_empty()
    }

    /// Returns the number of distinct vertices indexed in the vertex map.
    #[inline]
    pub fn num_vertices(&self) -> usize {
        self.vertex_map.len()
    }

    /// Returns a slice of all half-edges in arena allocation order.
    #[inline]
    pub fn edges(&self) -> &[HalfEdge<T>] {
        &self.edges
    }

    /// Returns a shared reference to the half-edge identified by `id`.
    ///
    /// # Panics
    /// Panics if `id` is out of bounds for this graph's arena.
    #[inline]
    pub fn edge(&self, id: HalfEdgeId) -> &HalfEdge<T> {
        &self.edges[id.0]
    }

    /// Returns a mutable reference to the half-edge identified by `id`.
    ///
    /// # Panics
    /// Panics if `id` is out of bounds for this graph's arena.
    #[inline]
    pub fn edge_mut(&mut self, id: HalfEdgeId) -> &mut HalfEdge<T> {
        &mut self.edges[id.0]
    }

    /// Checked accessor returning `None` if `id` is out of bounds.
    #[inline]
    pub fn get_edge(&self, id: HalfEdgeId) -> Option<&HalfEdge<T>> {
        self.edges.get(id.0)
    }

    /// Checked mutable accessor returning `None` if `id` is out of bounds.
    #[inline]
    pub fn get_edge_mut(&mut self, id: HalfEdgeId) -> Option<&mut HalfEdge<T>> {
        self.edges.get_mut(id.0)
    }

    /// Tests whether `(orig, dest)` forms a valid non-zero-length edge
    /// (`EdgeGraph::isValidEdge`).
    #[inline]
    pub fn is_valid_edge(orig: &impl Coord, dest: &impl Coord) -> bool {
        dest.compare_to(orig) != 0
    }

    // ------------------------------------------------------------------------
    // Low-level HalfEdge allocation, linking, and star insertion
    // ------------------------------------------------------------------------

    /// Allocates a single unlinked [`HalfEdge`] in the arena with default payload.
    pub fn create_edge(&mut self, orig: CoordinateXYZM) -> HalfEdgeId
    where
        T: Default,
    {
        self.create_edge_with_data(orig, T::default())
    }

    /// Allocates a single unlinked [`HalfEdge`] in the arena with explicit `data`.
    pub fn create_edge_with_data(&mut self, orig: CoordinateXYZM, data: T) -> HalfEdgeId {
        let id = HalfEdgeId(self.edges.len());
        self.edges.push(HalfEdge::with_data(orig, data));
        id
    }

    /// Links two half-edges as a symmetric pair (`HalfEdge::link`).
    ///
    /// Sets `e0.sym = e1`, `e1.sym = e0`, `e0.next = e1`, and `e1.next = e0`,
    /// forming a standalone degree-1 segment at both endpoints.
    #[inline]
    pub fn link(&mut self, e0: HalfEdgeId, e1: HalfEdgeId) {
        self.edges[e0.0].set_sym(e1);
        self.edges[e1.0].set_sym(e0);
        self.edges[e0.0].set_next(e1);
        self.edges[e1.0].set_next(e0);
    }

    /// Allocates and links a symmetric half-edge pair between `p0` and `p1`
    /// without inserting into `vertex_map` (`HalfEdge::create`).
    ///
    /// Returns the half-edge originating at `p0`.
    pub fn create_pair(&mut self, p0: CoordinateXYZM, p1: CoordinateXYZM) -> HalfEdgeId
    where
        T: Default,
    {
        let e0 = self.create_edge(p0);
        let e1 = self.create_edge(p1);
        self.link(e0, e1);
        e0
    }

    /// Allocates and links a symmetric half-edge pair with explicit per-half payloads
    /// without inserting into `vertex_map`.
    ///
    /// Returns the half-edge originating at `p0`.
    pub fn create_pair_with_data(
        &mut self,
        p0: CoordinateXYZM,
        data0: T,
        p1: CoordinateXYZM,
        data1: T,
    ) -> HalfEdgeId {
        let e0 = self.create_edge_with_data(p0, data0);
        let e1 = self.create_edge_with_data(p1, data1);
        self.link(e0, e1);
        e0
    }

    /// Inserts `e_add` into the CCW star of edges around the origin of `e_existing`
    /// (`HalfEdge::insert`).
    ///
    /// Both half-edges must be linked and share the same 2D origin coordinate.
    pub fn insert_around_origin(&mut self, e_existing: HalfEdgeId, e_add: HalfEdgeId) {
        // If `e_existing` is the only edge at this origin, insert directly after it.
        if self.o_next(e_existing) == e_existing {
            self.insert_after(e_existing, e_add);
            return;
        }
        // Scan origin star until the CCW insertion edge is found.
        let e_prev = self.insertion_edge(e_existing, e_add);
        self.insert_after(e_prev, e_add);
    }

    /// Finds the edge in the star around `e_start`'s origin after which `e_add` should be
    /// inserted to keep the star ordered CCW (`HalfEdge::insertionEdge`).
    fn insertion_edge(&self, e_start: HalfEdgeId, e_add: HalfEdgeId) -> HalfEdgeId {
        let mut e_prev = e_start;
        loop {
            let e_next = self.o_next(e_prev);
            let next_vs_prev = self.compare_angular_direction(e_next, e_prev);
            let add_vs_prev = self.compare_angular_direction(e_add, e_prev);
            let add_vs_next = self.compare_angular_direction(e_add, e_next);

            // Case 1: General case, with e_next higher than e_prev.
            // Insert edge here if it lies between e_prev and e_next.
            if next_vs_prev > 0 && add_vs_prev >= 0 && add_vs_next <= 0 {
                return e_prev;
            }
            // Case 2: Origin-crossing case, indicated by e_next <= e_prev.
            // Insert edge here if it lies in the gap between e_prev and e_next across the origin.
            if next_vs_prev <= 0 && (add_vs_next <= 0 || add_vs_prev >= 0) {
                return e_prev;
            }

            e_prev = e_next;
            if e_prev == e_start {
                break;
            }
        }
        debug_assert!(false, "HalfEdge::insertion_edge should never reach here");
        e_start
    }

    /// Inserts `e_add` immediately after `e_prev` in the origin star (`HalfEdge::insertAfter`).
    #[inline]
    fn insert_after(&mut self, e_prev: HalfEdgeId, e_add: HalfEdgeId) {
        debug_assert!(self.orig(e_prev).equals_2d(&self.orig(e_add)));
        let save = self.o_next(e_prev);
        let prev_sym = self.sym(e_prev);
        let add_sym = self.sym(e_add);
        self.edges[prev_sym.0].set_next(e_add);
        self.edges[add_sym.0].set_next(save);
    }

    // ------------------------------------------------------------------------
    // High-level EdgeGraph construction & lookup
    // ------------------------------------------------------------------------

    /// Adds a directed edge from `orig` to `dest` (along with its symmetric half-edge)
    /// if valid and not already present (`EdgeGraph::addEdge`).
    ///
    /// - Returns `None` if `(orig, dest)` is zero-length (`!is_valid_edge`).
    /// - If an edge with the same 2D `(orig, dest)` already exists in the graph
    ///   (including the symmetric half of a previously added `(dest, orig)`), returns
    ///   the existing [`HalfEdgeId`] without duplicating it.
    pub fn add_edge(&mut self, orig: CoordinateXYZM, dest: CoordinateXYZM) -> Option<HalfEdgeId>
    where
        T: Default,
    {
        if !Self::is_valid_edge(&orig, &dest) {
            return None;
        }

        let orig_key = orig.key_2d();
        let e_adj = self.vertex_map.get(&orig_key).copied();

        if let Some(adj) = e_adj {
            if let Some(e_same) = self.find(adj, &dest) {
                return Some(e_same);
            }
        }

        Some(self.insert_edge_pair(orig, dest, e_adj))
    }

    /// Convenience variant of [`Self::add_edge`] accepting 2D coordinates.
    #[inline]
    pub fn add_edge_xy(&mut self, orig: CoordinateXY, dest: CoordinateXY) -> Option<HalfEdgeId>
    where
        T: Default,
    {
        self.add_edge(orig.to_xyzm(), dest.to_xyzm())
    }

    /// Inserts a new edge pair not already present into the graph (`EdgeGraph::insert`).
    fn insert_edge_pair(
        &mut self,
        orig: CoordinateXYZM,
        dest: CoordinateXYZM,
        e_adj: Option<HalfEdgeId>,
    ) -> HalfEdgeId
    where
        T: Default,
    {
        let e = self.create_pair(orig, dest);
        if let Some(adj) = e_adj {
            self.insert_around_origin(adj, e);
        } else {
            self.vertex_map.insert(orig.key_2d(), e);
        }

        let e_sym = self.sym(e);
        let dest_key = dest.key_2d();
        if let Some(adj_dest) = self.vertex_map.get(&dest_key).copied() {
            self.insert_around_origin(adj_dest, e_sym);
        } else {
            self.vertex_map.insert(dest_key, e_sym);
        }

        e
    }

    /// Returns one representative half-edge per vertex in deterministic lexicographic
    /// coordinate order (`EdgeGraph::getVertexEdges`).
    pub fn get_vertex_edges(&self) -> Vec<HalfEdgeId> {
        self.vertex_map.values().copied().collect()
    }

    /// Appends one representative half-edge per vertex in deterministic lexicographic
    /// coordinate order into `out` (`EdgeGraph::getVertexEdges`).
    pub fn collect_vertex_edges(&self, out: &mut Vec<HalfEdgeId>) {
        out.extend(self.vertex_map.values().copied());
    }

    /// Returns the representative half-edge originating at `orig`, if any.
    #[inline]
    pub fn vertex_edge(&self, orig: &impl Coord) -> Option<HalfEdgeId> {
        self.vertex_map.get(&orig.key_2d()).copied()
    }

    /// Finds the half-edge in this graph with 2D origin `orig` and destination `dest`,
    /// if one exists (`EdgeGraph::findEdge`).
    pub fn find_edge(&self, orig: &impl Coord, dest: &impl Coord) -> Option<HalfEdgeId> {
        let e = self.vertex_map.get(&orig.key_2d()).copied()?;
        self.find(e, dest)
    }

    // ------------------------------------------------------------------------
    // HalfEdge navigation & topology algebra
    // ------------------------------------------------------------------------

    /// Returns the origin coordinate of `e` (`HalfEdge::orig`).
    #[inline]
    pub fn orig(&self, e: HalfEdgeId) -> CoordinateXYZM {
        self.edges[e.0].orig
    }

    /// Returns the destination coordinate of `e`, i.e., `sym(e).orig()` (`HalfEdge::dest`).
    #[inline]
    pub fn dest(&self, e: HalfEdgeId) -> CoordinateXYZM {
        let s = self.sym(e);
        self.edges[s.0].orig
    }

    /// Returns the 2D direction point of `e` (`HalfEdge::directionPt`).
    ///
    /// Defaults to `dest(e).to_xy()` unless a custom direction point override was set.
    #[inline]
    pub fn direction_pt(&self, e: HalfEdgeId) -> CoordinateXY {
        self.edges[e.0]
            .dir_pt
            .unwrap_or_else(|| self.dest(e).to_xy())
    }

    /// Returns the X component of the direction vector (`HalfEdge::directionX`).
    #[inline]
    pub fn direction_x(&self, e: HalfEdgeId) -> f64 {
        self.direction_pt(e).x - self.edges[e.0].orig.x
    }

    /// Returns the Y component of the direction vector (`HalfEdge::directionY`).
    #[inline]
    pub fn direction_y(&self, e: HalfEdgeId) -> f64 {
        self.direction_pt(e).y - self.edges[e.0].orig.y
    }

    /// Returns the symmetric (opposite) half-edge of `e` (`HalfEdge::sym`).
    ///
    /// # Panics
    /// Panics if `e` has not been linked.
    #[inline]
    pub fn sym(&self, e: HalfEdgeId) -> HalfEdgeId {
        self.edges[e.0]
            .sym
            .expect("HalfEdge::sym called on unlinked HalfEdge")
    }

    /// Returns the next half-edge CCW around the destination vertex of `e` (`HalfEdge::next`).
    ///
    /// # Panics
    /// Panics if `e` has not been linked.
    #[inline]
    pub fn next(&self, e: HalfEdgeId) -> HalfEdgeId {
        self.edges[e.0]
            .next
            .expect("HalfEdge::next called on unlinked HalfEdge")
    }

    /// Sets the next half-edge CCW around the destination vertex of `e` (`HalfEdge::setNext`).
    #[inline]
    pub fn set_next(&mut self, e: HalfEdgeId, next: HalfEdgeId) {
        self.edges[e.0].set_next(next);
    }

    /// Returns the next half-edge CCW around the origin vertex of `e` (`HalfEdge::oNext`).
    ///
    /// Equivalent to `next(sym(e))`.
    #[inline]
    pub fn o_next(&self, e: HalfEdgeId) -> HalfEdgeId {
        let s = self.sym(e);
        self.next(s)
    }

    /// Returns the half-edge previous to `e` (with `dest == orig(e)` and `next(prev(e)) == e`)
    /// (`HalfEdge::prev`).
    pub fn prev(&self, e: HalfEdgeId) -> HalfEdgeId {
        let mut curr_edge = e;
        let mut prev_edge;
        loop {
            prev_edge = curr_edge;
            curr_edge = self.o_next(curr_edge);
            if curr_edge == e {
                break;
            }
        }
        self.sym(prev_edge)
    }

    /// Searches the star around `start`'s origin for a half-edge with 2D destination `dest`
    /// (`HalfEdge::find`).
    pub fn find(&self, start: HalfEdgeId, dest: &impl Coord) -> Option<HalfEdgeId> {
        let mut o_nxt = start;
        loop {
            if self.dest(o_nxt).equals_2d(dest) {
                return Some(o_nxt);
            }
            let sym = self.edges[o_nxt.0].sym?;
            o_nxt = self.edges[sym.0].next?;
            if o_nxt == start {
                break;
            }
        }
        None
    }

    /// Tests whether `e` has 2D origin `p0` and 2D destination `p1` (`HalfEdge::equals`).
    #[inline]
    pub fn equals(&self, e: HalfEdgeId, p0: &impl Coord, p1: &impl Coord) -> bool {
        self.orig(e).equals_2d(p0) && self.dest(e).equals_2d(p1)
    }

    /// Checked angular direction comparison returning `Err` if either edge has a zero-length
    /// direction vector.
    pub fn try_compare_angular_direction(&self, e1: HalfEdgeId, e2: HalfEdgeId) -> GeosResult<i32> {
        debug_assert!(self.orig(e1).equals_2d(&self.orig(e2)));

        let dir1 = self.direction_pt(e1);
        let dir2 = self.direction_pt(e2);
        if dir1.equals_2d(&dir2) {
            return Ok(0);
        }

        let q1 = Quadrant::from_deltas(self.direction_x(e1), self.direction_y(e1))?;
        let q2 = Quadrant::from_deltas(self.direction_x(e2), self.direction_y(e2))?;

        if q1 > q2 {
            return Ok(1);
        }
        if q1 < q2 {
            return Ok(-1);
        }

        let orig2 = self.orig(e2);
        Ok(Orientation::index(&orig2, &dir2, &dir1))
    }

    /// Compares the angular direction of `e1` relative to `e2` around their shared origin
    /// (`HalfEdge::compareAngularDirection` / `HalfEdge::compareTo`).
    ///
    /// Returns:
    /// - `1` if `e1` has a greater CCW angle from the positive x-axis than `e2`,
    /// - `-1` if `e1` has a smaller CCW angle than `e2`,
    /// - `0` if both edges share the same direction ray.
    pub fn compare_angular_direction(&self, e1: HalfEdgeId, e2: HalfEdgeId) -> i32 {
        debug_assert!(self.orig(e1).equals_2d(&self.orig(e2)));

        let dir1 = self.direction_pt(e1);
        let dir2 = self.direction_pt(e2);
        if dir1.equals_2d(&dir2) {
            return 0;
        }

        let q1 = Quadrant::from_deltas(self.direction_x(e1), self.direction_y(e1))
            .unwrap_or(Quadrant::NE);
        let q2 = Quadrant::from_deltas(self.direction_x(e2), self.direction_y(e2))
            .unwrap_or(Quadrant::NE);

        if q1 > q2 {
            return 1;
        }
        if q1 < q2 {
            return -1;
        }

        let orig2 = self.orig(e2);
        Orientation::index(&orig2, &dir2, &dir1)
    }

    /// Alias for [`Self::compare_angular_direction`] matching `HalfEdge::compareTo`.
    #[inline]
    pub fn compare_to(&self, e1: HalfEdgeId, e2: HalfEdgeId) -> i32 {
        self.compare_angular_direction(e1, e2)
    }

    /// Returns [`Ordering`] for [`Self::compare_angular_direction`].
    #[inline]
    pub fn cmp_angular_direction(&self, e1: HalfEdgeId, e2: HalfEdgeId) -> Ordering {
        match self.compare_angular_direction(e1, e2) {
            ..=-1 => Ordering::Less,
            0 => Ordering::Equal,
            1.. => Ordering::Greater,
        }
    }

    /// Finds the edge with the smallest CCW angle around the origin of `start`
    /// (`HalfEdge::findLowest`).
    fn find_lowest(&self, start: HalfEdgeId) -> HalfEdgeId {
        let mut lowest = start;
        let mut e = self.o_next(start);
        loop {
            if self.compare_to(e, lowest) < 0 {
                lowest = e;
            }
            e = self.o_next(e);
            if e == start {
                break;
            }
        }
        lowest
    }

    /// Tests whether the edges around the origin of `start` are strictly sorted in
    /// CCW angular order (`HalfEdge::isEdgesSorted`).
    pub fn is_edges_sorted(&self, start: HalfEdgeId) -> bool {
        let lowest = self.find_lowest(start);
        let mut e = lowest;
        loop {
            let e_next = self.o_next(e);
            if e_next == lowest {
                break;
            }
            if self.compare_to(e_next, e) <= 0 {
                return false;
            }
            e = e_next;
            if e == lowest {
                break;
            }
        }
        true
    }

    /// Computes the degree (number of outgoing half-edges) of `start`'s origin vertex
    /// (`HalfEdge::degree`).
    pub fn degree(&self, start: HalfEdgeId) -> usize {
        let mut deg = 0usize;
        let mut e = start;
        loop {
            deg += 1;
            e = self.o_next(e);
            if e == start {
                break;
            }
        }
        deg
    }

    /// Finds the first node (vertex with `degree != 2`) previous to `start` along a chain
    /// of degree-2 vertices, returning `None` if `start` belongs to a pure ring
    /// (`HalfEdge::prevNode`).
    pub fn prev_node(&self, start: HalfEdgeId) -> Option<HalfEdgeId> {
        let mut e = start;
        while self.degree(e) == 2 {
            e = self.prev(e);
            if e == start {
                return None;
            }
        }
        Some(e)
    }

    /// Formats a half-edge matching GEOS `operator<<(ostream&, const HalfEdge&)`.
    pub fn format_edge(&self, e: HalfEdgeId) -> String {
        let o = self.orig(e);
        let d = self.dest(e);
        format!("HE({} {}, {} {})", o.x, o.y, d.x, d.y)
    }

    /// Formats a node star matching GEOS `HalfEdge::toStringNode`.
    pub fn format_node(&self, start: HalfEdgeId) -> String {
        let mut out = format!("Node( {} )\n", self.orig(start));
        let mut e = start;
        loop {
            out.push_str("  -> ");
            out.push_str(&self.format_edge(e));
            out.push('\n');
            e = self.o_next(e);
            if e == start {
                break;
            }
        }
        out
    }
}

impl<T: MarkedEdge> EdgeGraph<T> {
    /// Returns `true` if half-edge `e` is marked (`MarkHalfEdge::isMarked`).
    #[inline]
    pub fn is_marked(&self, e: HalfEdgeId) -> bool {
        self.edges[e.0].data.is_marked()
    }

    /// Marks half-edge `e` (`MarkHalfEdge::mark`).
    #[inline]
    pub fn mark(&mut self, e: HalfEdgeId) {
        self.edges[e.0].data.mark();
    }

    /// Sets the mark flag on half-edge `e` (`MarkHalfEdge::setMark`).
    #[inline]
    pub fn set_mark(&mut self, e: HalfEdgeId, is_marked: bool) {
        self.edges[e.0].data.set_mark(is_marked);
    }

    /// Marks both `e` and its symmetric half-edge (`MarkHalfEdge::markBoth`).
    #[inline]
    pub fn mark_both(&mut self, e: HalfEdgeId) {
        let sym = self.sym(e);
        self.edges[e.0].data.mark();
        self.edges[sym.0].data.mark();
    }

    /// Sets the mark flag on both `e` and its symmetric half-edge (`MarkHalfEdge::setMarkBoth`).
    #[inline]
    pub fn set_mark_both(&mut self, e: HalfEdgeId, is_marked: bool) {
        let sym = self.sym(e);
        self.edges[e.0].data.set_mark(is_marked);
        self.edges[sym.0].data.set_mark(is_marked);
    }
}

// ============================================================================
// EdgeGraphBuilder
// ============================================================================

/// Builds an [`EdgeGraph`] from geometries containing linear components
/// (`geos::edgegraph::EdgeGraphBuilder`).
#[derive(Debug, Clone, Default)]
pub struct EdgeGraphBuilder {
    graph: EdgeGraph,
}

impl EdgeGraphBuilder {
    /// Creates a new [`EdgeGraphBuilder`] with an empty [`EdgeGraph`].
    #[inline]
    pub fn new() -> Self {
        Self {
            graph: EdgeGraph::new(),
        }
    }

    /// Builds an [`EdgeGraph`] from all linear components in `geom`.
    pub fn build(geom: &Geometry) -> EdgeGraph {
        let mut builder = Self::new();
        builder.add(geom);
        builder.into_graph()
    }

    /// Builds an [`EdgeGraph`] from a [`GeometryCollection`] (`EdgeGraphBuilder::build`).
    pub fn build_collection(geoms: &GeometryCollection) -> EdgeGraph {
        let mut builder = Self::new();
        builder.add_collection(geoms);
        builder.into_graph()
    }

    /// Builds an [`EdgeGraph`] from an iterator of [`Geometry`] references.
    pub fn build_many<'a>(geoms: impl IntoIterator<Item = &'a Geometry>) -> EdgeGraph {
        let mut builder = Self::new();
        builder.add_geometries(geoms);
        builder.into_graph()
    }

    /// Returns a shared reference to the graph being constructed.
    #[inline]
    pub const fn graph(&self) -> &EdgeGraph {
        &self.graph
    }

    /// Consumes this builder and returns the constructed [`EdgeGraph`].
    #[inline]
    pub fn into_graph(self) -> EdgeGraph {
        self.graph
    }

    /// Alias for [`Self::into_graph`] matching `EdgeGraphBuilder::getGraph`.
    #[inline]
    pub fn get_graph(self) -> EdgeGraph {
        self.graph
    }

    /// Adds all constituent linear edges of `geometry` to the graph (`EdgeGraphBuilder::add`).
    ///
    /// Extracts `LineString` and `LinearRing` components from any geometry dimension
    /// (including `Polygon` exterior/interior rings and collections).
    pub fn add(&mut self, geometry: &Geometry) {
        self.add_ref(geometry.as_ref());
    }

    /// Adds all constituent linear edges of `geometry` reference to the graph.
    pub fn add_ref(&mut self, geometry: GeometryRef<'_>) {
        let mut filter = FnGeometryComponentFilter::new(|g| match g {
            GeometryRef::LineString(ls) => self.add_line_string(ls),
            GeometryRef::LinearRing(lr) => self.add_linear_ring(lr),
            _ => {}
        });
        apply_component_filter_ro(geometry, &mut filter);
    }

    /// Adds all segments of a [`LineString`] to the graph (`EdgeGraphBuilder::add(LineString)`).
    pub fn add_line_string(&mut self, linestring: &LineString) {
        self.add_coordinates(linestring.coordinates_ro());
    }

    /// Adds all segments of a [`LinearRing`] to the graph.
    pub fn add_linear_ring(&mut self, ring: &LinearRing) {
        self.add_coordinates(ring.coordinates_ro());
    }

    /// Adds consecutive coordinate pairs from `seq` as edges in the graph.
    pub fn add_coordinates(&mut self, seq: &CoordinateSequence) {
        for i in 1..seq.len() {
            let p0 = seq.get_xyzm(i - 1);
            let p1 = seq.get_xyzm(i);
            self.graph.add_edge(p0, p1);
        }
    }

    /// Adds all geometries in a [`GeometryCollection`] to the graph
    /// (`EdgeGraphBuilder::add(GeometryCollection)`).
    pub fn add_collection(&mut self, geometries: &GeometryCollection) {
        for geom in geometries.geometries() {
            self.add(geom);
        }
    }

    /// Adds an iterator of geometries to the graph.
    pub fn add_geometries<'a>(&mut self, geometries: impl IntoIterator<Item = &'a Geometry>) {
        for geom in geometries {
            self.add(geom);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::GeometryFactory;

    fn xy(x: f64, y: f64) -> CoordinateXY {
        CoordinateXY::new(x, y)
    }

    fn xyzm(x: f64, y: f64, z: f64, m: f64) -> CoordinateXYZM {
        CoordinateXYZM::new(x, y, z, m)
    }

    #[test]
    fn edge_graph_add_deduplicates_forward_and_reverse_and_skips_zero_length() {
        let mut g: EdgeGraph = EdgeGraph::new();

        // Zero-length edge rejected
        assert!(!EdgeGraph::<()>::is_valid_edge(
            &xy(1.0, 2.0),
            &xy(1.0, 2.0)
        ));
        assert_eq!(g.add_edge_xy(xy(1.0, 2.0), xy(1.0, 2.0)), None);
        assert!(g.is_empty());

        // Add (0,0) -> (1,0)
        let e0 = g
            .add_edge(xyzm(0.0, 0.0, 10.0, 100.0), xyzm(1.0, 0.0, 20.0, 200.0))
            .unwrap();
        assert_eq!(g.len(), 2);
        assert_eq!(g.num_vertices(), 2);
        assert!(g.equals(e0, &xy(0.0, 0.0), &xy(1.0, 0.0)));
        assert_eq!(g.orig(e0).z, 10.0);
        assert_eq!(g.dest(e0).m, 200.0);

        // Duplicate forward returns existing half-edge without allocating
        let e0_dup = g
            .add_edge(xyzm(0.0, 0.0, 99.0, 99.0), xyzm(1.0, 0.0, 88.0, 88.0))
            .unwrap();
        assert_eq!(e0_dup, e0);
        assert_eq!(g.len(), 2);
        assert_eq!(g.orig(e0).z, 10.0);

        // Duplicate reverse returns symmetric half-edge without allocating
        let e0_rev = g.add_edge_xy(xy(1.0, 0.0), xy(0.0, 0.0)).unwrap();
        assert_eq!(e0_rev, g.sym(e0));
        assert_eq!(g.len(), 2);
        assert_eq!(g.find_edge(&xy(0.0, 0.0), &xy(1.0, 0.0)), Some(e0));
        assert_eq!(g.find_edge(&xy(1.0, 0.0), &xy(0.0, 0.0)), Some(e0_rev));
        assert_eq!(g.find_edge(&xy(0.0, 0.0), &xy(2.0, 0.0)), None);
        assert_eq!(g.find_edge(&xy(9.0, 9.0), &xy(0.0, 0.0)), None);
    }

    #[test]
    fn half_edge_ccw_star_ordering_across_all_quadrants() {
        let mut g: EdgeGraph = EdgeGraph::new();
        let origin = xy(0.0, 0.0);

        // Insert 8 rays around origin in scrambled order covering all 4 quadrants & axes
        let dirs = [
            xy(-1.0, -1.0), // SW (225 deg)
            xy(1.0, 0.0),   // NE (0 deg)
            xy(0.0, -1.0),  // SE (270 deg)
            xy(-1.0, 1.0),  // NW (135 deg)
            xy(1.0, 1.0),   // NE (45 deg)
            xy(1.0, -1.0),  // SE (315 deg)
            xy(0.0, 1.0),   // NE (90 deg)
            xy(-1.0, 0.0),  // NW (180 deg)
        ];

        let mut handles = Vec::new();
        for d in dirs {
            handles.push(g.add_edge_xy(origin, d).unwrap());
        }

        let start = g.vertex_edge(&origin).unwrap();
        assert_eq!(g.degree(start), 8);
        assert!(g.is_edges_sorted(start));

        // Walk CCW starting from the 0-degree ray (1, 0)
        let e_east = g.find_edge(&origin, &xy(1.0, 0.0)).unwrap();
        let expected_ccw = [
            xy(1.0, 0.0),
            xy(1.0, 1.0),
            xy(0.0, 1.0),
            xy(-1.0, 1.0),
            xy(-1.0, 0.0),
            xy(-1.0, -1.0),
            xy(0.0, -1.0),
            xy(1.0, -1.0),
        ];

        let mut curr = e_east;
        for exp in expected_ccw {
            assert_eq!(g.dest(curr).to_xy(), exp);
            // Verify prev/next duality: next(e).prev() == e
            let nxt = g.next(curr);
            assert_eq!(g.prev(nxt), curr);
            curr = g.o_next(curr);
        }
        assert_eq!(curr, e_east);
    }

    #[test]
    fn half_edge_prev_node_on_chain_junction_and_pure_ring() {
        let mut g: EdgeGraph = EdgeGraph::new();
        // Open chain: (0,0) -> (1,0) -> (2,0) -> (3,0)
        let e01 = g.add_edge_xy(xy(0.0, 0.0), xy(1.0, 0.0)).unwrap();
        let e12 = g.add_edge_xy(xy(1.0, 0.0), xy(2.0, 0.0)).unwrap();
        let e23 = g.add_edge_xy(xy(2.0, 0.0), xy(3.0, 0.0)).unwrap();

        // At degree-1 origin (0,0), prev_node returns e01 itself
        assert_eq!(g.prev_node(e01), Some(e01));
        // Along interior degree-2 vertices, prev_node walks back to (0,0)
        assert_eq!(g.prev_node(e12), Some(e01));
        assert_eq!(g.prev_node(e23), Some(e01));
        // Walking backward from (2,0)->(1,0) hits (3,0)->(2,0)
        let e21 = g.sym(e12);
        assert_eq!(g.prev_node(e21), Some(g.sym(e23)));

        // Pure triangle ring: all vertices degree 2 -> prev_node returns None
        let mut ring: EdgeGraph = EdgeGraph::new();
        let r0 = ring.add_edge_xy(xy(0.0, 0.0), xy(2.0, 0.0)).unwrap();
        let r1 = ring.add_edge_xy(xy(2.0, 0.0), xy(1.0, 2.0)).unwrap();
        let r2 = ring.add_edge_xy(xy(1.0, 2.0), xy(0.0, 0.0)).unwrap();

        assert_eq!(ring.degree(r0), 2);
        assert_eq!(ring.degree(r1), 2);
        assert_eq!(ring.degree(r2), 2);
        assert_eq!(ring.prev_node(r0), None);
        assert_eq!(ring.prev_node(r1), None);
        assert_eq!(ring.prev_node(r2), None);
        assert_eq!(ring.next(r0), r1);
        assert_eq!(ring.next(r1), r2);
        assert_eq!(ring.next(r2), r0);
    }

    #[test]
    fn half_edge_direction_pt_override_and_formatting() {
        let mut g = EdgeGraph::<()>::new();
        // Two edges sharing the same endpoints (0,0)->(2,0) but curving differently via dir_pt
        let e_top = g.create_pair(
            xyzm(0.0, 0.0, f64::NAN, f64::NAN),
            xyzm(2.0, 0.0, f64::NAN, f64::NAN),
        );
        g.edge_mut(e_top).set_direction_pt(Some(xy(1.0, 1.0)));

        let e_bot = g.create_pair(
            xyzm(0.0, 0.0, f64::NAN, f64::NAN),
            xyzm(2.0, 0.0, f64::NAN, f64::NAN),
        );
        g.edge_mut(e_bot).set_direction_pt(Some(xy(1.0, -1.0)));

        g.insert_around_origin(e_top, e_bot);
        // e_top is NE (quadrant 0), e_bot is SE (quadrant 3) -> e_top < e_bot
        assert_eq!(g.compare_angular_direction(e_top, e_bot), -1);
        assert_eq!(g.compare_angular_direction(e_bot, e_top), 1);
        assert_eq!(g.try_compare_angular_direction(e_top, e_bot).unwrap(), -1);
        assert!(g.is_edges_sorted(e_top));
        assert_eq!(g.format_edge(e_top), "HE(0 0, 2 0)");
        assert!(g.format_node(e_top).contains("Node( 0 0 )"));
    }

    #[test]
    fn mark_half_edge_flags_and_both_helpers() {
        let mut g: EdgeGraph<MarkData> = EdgeGraph::new();
        let e = g.add_edge_xy(xy(0.0, 0.0), xy(1.0, 0.0)).unwrap();
        let s = g.sym(e);

        assert!(!MarkHalfEdge::is_marked_in(&g, e));
        assert!(!MarkHalfEdge::is_marked_in(&g, s));

        MarkHalfEdge::mark_in(&mut g, e);
        assert!(g.edge(e).is_marked());
        assert!(!g.edge(s).is_marked());

        MarkHalfEdge::set_mark_in(&mut g, e, false);
        assert!(!MarkHalfEdge::is_marked_in(&g, e));

        MarkHalfEdge::mark_both_in(&mut g, e);
        assert!(MarkHalfEdge::is_marked_in(&g, e));
        assert!(MarkHalfEdge::is_marked_in(&g, s));

        MarkHalfEdge::set_mark_both_in(&mut g, e, false);
        assert!(!MarkHalfEdge::is_marked_in(&g, e));
        assert!(!MarkHalfEdge::is_marked_in(&g, s));
    }

    #[test]
    fn edge_graph_builder_extracts_lines_rings_polygons_and_collections() {
        let gf = GeometryFactory::new();
        let poly: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                xy(0.0, 0.0),
                xy(2.0, 0.0),
                xy(2.0, 2.0),
                xy(0.0, 2.0),
                xy(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let diag: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[xy(0.0, 0.0), xy(2.0, 2.0)]))
            .unwrap()
            .into();
        let pt: Geometry = gf.create_point_xy(xy(9.0, 9.0)).into();

        let gc = gf.create_geometry_collection(vec![poly, diag, pt]);
        let graph = EdgeGraphBuilder::build_collection(&gc);

        // 4 square edges + 1 diagonal = 5 undirected edges = 10 half-edges, 4 vertices
        assert_eq!(graph.len(), 10);
        assert_eq!(graph.num_vertices(), 4);

        let v0 = graph.vertex_edge(&xy(0.0, 0.0)).unwrap();
        let v1 = graph.vertex_edge(&xy(2.0, 0.0)).unwrap();
        let v2 = graph.vertex_edge(&xy(2.0, 2.0)).unwrap();
        let v3 = graph.vertex_edge(&xy(0.0, 2.0)).unwrap();
        assert_eq!(graph.degree(v0), 3);
        assert_eq!(graph.degree(v1), 2);
        assert_eq!(graph.degree(v2), 3);
        assert_eq!(graph.degree(v3), 2);

        // Vertex edges are returned in deterministic lexicographic order
        let verts: Vec<CoordinateXY> = graph
            .get_vertex_edges()
            .into_iter()
            .map(|e| graph.orig(e).to_xy())
            .collect();
        assert_eq!(
            verts,
            vec![xy(0.0, 0.0), xy(0.0, 2.0), xy(2.0, 0.0), xy(2.0, 2.0)]
        );
    }

    #[test]
    fn half_edge_collinear_edges_detected_unsorted_and_robust_dd_ordering() {
        let mut g: EdgeGraph = EdgeGraph::new();
        let origin = xy(0.0, 0.0);
        // Two collinear rays in same direction -> not strictly sorted
        let e1 = g.add_edge_xy(origin, xy(1.0, 0.0)).unwrap();
        let _e2 = g.add_edge_xy(origin, xy(2.0, 0.0)).unwrap();
        assert!(!g.is_edges_sorted(e1));

        // Nearly-collinear rays requiring 106-bit DD orientation precision
        let mut g2: EdgeGraph = EdgeGraph::new();
        let p0 = xy(0.0, 0.0);
        let e_low = g2.add_edge_xy(p0, xy(1.0, 1.0)).unwrap();
        let e_high = g2.add_edge_xy(p0, xy(1e12, 1e12 + 1.0)).unwrap();
        assert_eq!(g2.compare_angular_direction(e_high, e_low), 1);
        assert_eq!(g2.compare_angular_direction(e_low, e_high), -1);
        assert!(g2.is_edges_sorted(e_low));
        assert_eq!(g2.o_next(e_low), e_high);
    }
}
