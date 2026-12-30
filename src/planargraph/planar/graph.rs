//! Core arena-indexed planar graph types matching GEOS 3.15.1 (`geos::planargraph`):
//! - [`GraphComponent`] and [`GraphComponentFlags`]
//! - [`NodeId`], [`EdgeId`], [`DirEdgeId`]
//! - [`Node`], [`NodeMap`]
//! - [`Edge`]
//! - [`DirectedEdge`], [`DirectedEdgeStar`]
//! - [`PlanarGraph`]

use std::borrow::Cow;
use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::fmt;

use crate::core::{CoordKey2D, CoordinateXY, GeosResult, Orientation, Quadrant};

// ============================================================================
// Arena handles
// ============================================================================

/// Strongly-typed arena index identifying a [`Node`] in a [`PlanarGraph`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct NodeId(usize);

impl NodeId {
    /// Creates a [`NodeId`] from a raw arena index.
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

impl fmt::Display for NodeId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "NodeId({})", self.0)
    }
}

/// Strongly-typed arena index identifying an [`Edge`] in a [`PlanarGraph`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct EdgeId(usize);

impl EdgeId {
    /// Creates an [`EdgeId`] from a raw arena index.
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

impl fmt::Display for EdgeId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "EdgeId({})", self.0)
    }
}

/// Strongly-typed arena index identifying a [`DirectedEdge`] in a [`PlanarGraph`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct DirEdgeId(usize);

impl DirEdgeId {
    /// Creates a [`DirEdgeId`] from a raw arena index.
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

impl fmt::Display for DirEdgeId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "DirEdgeId({})", self.0)
    }
}

// ============================================================================
// GraphComponent
// ============================================================================

/// Common trait for graph components maintaining `marked` and `visited` flags.
pub trait GraphComponentFlags {
    /// Returns `true` if this component has been visited by the current algorithm.
    fn is_visited(&self) -> bool;

    /// Sets the `visited` flag for this component.
    fn set_visited(&mut self, is_visited: bool);

    /// Returns `true` if this component has been marked.
    fn is_marked(&self) -> bool;

    /// Sets the `marked` flag for this component.
    fn set_marked(&mut self, is_marked: bool);
}

/// Base state for all planar graph components (`geos::planargraph::GraphComponent`).
///
/// Maintains two boolean flags:
/// - `marked`: typically indicates state persisting over the graph's lifetime (e.g. logical deletion).
/// - `visited`: typically indicates traversal state within a single graph algorithm.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct GraphComponent {
    marked: bool,
    visited: bool,
}

impl GraphComponent {
    /// Creates a new [`GraphComponent`] with both `marked` and `visited` initialized to `false`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            marked: false,
            visited: false,
        }
    }

    /// Returns `true` if this component has been visited.
    #[inline]
    pub const fn is_visited(&self) -> bool {
        self.visited
    }

    /// Sets the `visited` flag for this component.
    #[inline]
    pub fn set_visited(&mut self, is_visited: bool) {
        self.visited = is_visited;
    }

    /// Returns `true` if this component has been marked.
    #[inline]
    pub const fn is_marked(&self) -> bool {
        self.marked
    }

    /// Sets the `marked` flag for this component.
    #[inline]
    pub fn set_marked(&mut self, is_marked: bool) {
        self.marked = is_marked;
    }

    /// Sets the `visited` flag on every component yielded by `items`.
    pub fn set_visited_all<'a, T: GraphComponentFlags + 'a>(
        items: impl IntoIterator<Item = &'a mut T>,
        visited: bool,
    ) {
        for item in items {
            item.set_visited(visited);
        }
    }

    /// Sets the `marked` flag on every component yielded by `items`.
    pub fn set_marked_all<'a, T: GraphComponentFlags + 'a>(
        items: impl IntoIterator<Item = &'a mut T>,
        marked: bool,
    ) {
        for item in items {
            item.set_marked(marked);
        }
    }
}

impl GraphComponentFlags for GraphComponent {
    #[inline]
    fn is_visited(&self) -> bool {
        self.visited
    }

    #[inline]
    fn set_visited(&mut self, is_visited: bool) {
        self.visited = is_visited;
    }

    #[inline]
    fn is_marked(&self) -> bool {
        self.marked
    }

    #[inline]
    fn set_marked(&mut self, is_marked: bool) {
        self.marked = is_marked;
    }
}

// ============================================================================
// DirectedEdge
// ============================================================================

/// A directed edge in a [`PlanarGraph`] (`geos::planargraph::DirectedEdge`).
///
/// Connects a `from` [`Node`] to a `to` [`Node`], with orientation defined by the ray
/// from `from`'s coordinate (`p0`) through `direction_pt` (`p1`). Optionally carries
/// application-specific payload data `D` (defaulting to `()`).
#[derive(Debug, Clone)]
pub struct DirectedEdge<D = ()> {
    component: GraphComponent,
    parent_edge: Option<EdgeId>,
    from: NodeId,
    to: NodeId,
    p0: CoordinateXY,
    p1: CoordinateXY,
    sym: Option<DirEdgeId>,
    edge_direction: bool,
    quadrant: Quadrant,
    angle: f64,
    data: D,
}

impl<D: Default> DirectedEdge<D> {
    /// Constructs a [`DirectedEdge`] with default payload data.
    ///
    /// Returns `Err(GeosError::IllegalArgument)` if `direction_pt` has the same 2D
    /// coordinates as `from_coord` (matching GEOS `Quadrant::quadrant`).
    pub fn new(
        from: NodeId,
        to: NodeId,
        from_coord: CoordinateXY,
        direction_pt: CoordinateXY,
        edge_direction: bool,
    ) -> GeosResult<Self> {
        Self::with_data(
            from,
            to,
            from_coord,
            direction_pt,
            edge_direction,
            D::default(),
        )
    }
}

impl<D> DirectedEdge<D> {
    /// Constructs a [`DirectedEdge`] with application-specific payload `data`.
    ///
    /// Returns `Err(GeosError::IllegalArgument)` if `direction_pt` has the same 2D
    /// coordinates as `from_coord` (matching GEOS `Quadrant::quadrant`).
    pub fn with_data(
        from: NodeId,
        to: NodeId,
        from_coord: CoordinateXY,
        direction_pt: CoordinateXY,
        edge_direction: bool,
        data: D,
    ) -> GeosResult<Self> {
        let dx = direction_pt.x - from_coord.x;
        let dy = direction_pt.y - from_coord.y;
        let quadrant = Quadrant::from_deltas(dx, dy)?;
        let angle = dy.atan2(dx);
        Ok(Self {
            component: GraphComponent::new(),
            parent_edge: None,
            from,
            to,
            p0: from_coord,
            p1: direction_pt,
            sym: None,
            edge_direction,
            quadrant,
            angle,
            data,
        })
    }

    /// Returns a reference to the underlying [`GraphComponent`] flags.
    #[inline]
    pub const fn component(&self) -> &GraphComponent {
        &self.component
    }

    /// Returns a mutable reference to the underlying [`GraphComponent`] flags.
    #[inline]
    pub fn component_mut(&mut self) -> &mut GraphComponent {
        &mut self.component
    }

    /// Returns `true` if this directed edge has been visited.
    #[inline]
    pub const fn is_visited(&self) -> bool {
        self.component.is_visited()
    }

    /// Sets the `visited` flag for this directed edge.
    #[inline]
    pub fn set_visited(&mut self, is_visited: bool) {
        self.component.set_visited(is_visited);
    }

    /// Returns `true` if this directed edge has been marked.
    #[inline]
    pub const fn is_marked(&self) -> bool {
        self.component.is_marked()
    }

    /// Sets the `marked` flag for this directed edge.
    #[inline]
    pub fn set_marked(&mut self, is_marked: bool) {
        self.component.set_marked(is_marked);
    }

    /// Returns the parent [`EdgeId`], or `None` if this directed edge has no parent edge.
    #[inline]
    pub const fn edge(&self) -> Option<EdgeId> {
        self.parent_edge
    }

    /// Associates this directed edge with a parent [`EdgeId`] (or `None`).
    #[inline]
    pub fn set_edge(&mut self, parent_edge: Option<EdgeId>) {
        self.parent_edge = parent_edge;
    }

    /// Returns the [`Quadrant`] in which this directed edge's orientation lies.
    #[inline]
    pub const fn quadrant(&self) -> Quadrant {
        self.quadrant
    }

    /// Returns the integer quadrant code (`0..=3`) matching GEOS `DirectedEdge::getQuadrant`.
    #[inline]
    pub const fn quadrant_i32(&self) -> i32 {
        self.quadrant.as_i32()
    }

    /// Returns the direction point (`p1`) defining this directed edge's outgoing orientation.
    #[inline]
    pub const fn direction_pt(&self) -> CoordinateXY {
        self.p1
    }

    /// Returns whether this directed edge has the same direction as its parent [`Edge`].
    #[inline]
    pub const fn edge_direction(&self) -> bool {
        self.edge_direction
    }

    /// Returns the [`NodeId`] from which this directed edge leaves.
    #[allow(clippy::wrong_self_convention)]
    #[inline]
    pub const fn from_node(&self) -> NodeId {
        self.from
    }

    /// Returns the [`NodeId`] to which this directed edge goes.
    #[inline]
    pub const fn to_node(&self) -> NodeId {
        self.to
    }

    /// Returns the coordinate of the `from` node (`p0`).
    #[inline]
    pub const fn coordinate(&self) -> CoordinateXY {
        self.p0
    }

    /// Returns the angle in radians that this directed edge makes with the positive x-axis.
    #[inline]
    pub const fn angle(&self) -> f64 {
        self.angle
    }

    /// Returns the symmetric (opposite) [`DirEdgeId`], or `None` if unset.
    #[inline]
    pub const fn sym(&self) -> Option<DirEdgeId> {
        self.sym
    }

    /// Sets the symmetric (opposite) [`DirEdgeId`].
    #[inline]
    pub fn set_sym(&mut self, sym: Option<DirEdgeId>) {
        self.sym = sym;
    }

    /// Returns a reference to the application-specific payload data.
    #[inline]
    pub const fn data(&self) -> &D {
        &self.data
    }

    /// Returns a mutable reference to the application-specific payload data.
    #[inline]
    pub fn data_mut(&mut self) -> &mut D {
        &mut self.data
    }

    /// Compares this directed edge's angle against `other` (`DirectedEdge::compareTo`).
    ///
    /// Returns `1` if `self` has a greater CCW angle with the positive x-axis than `other`,
    /// `0` if collinear, and `-1` otherwise.
    #[inline]
    pub fn compare_to<D2>(&self, other: &DirectedEdge<D2>) -> i32 {
        self.compare_direction(other)
    }

    /// Robust angular comparison matching `DirectedEdge::compareDirection`:
    /// compares quadrants first, then falls back to exact `Orientation::index(other.p0, other.p1, self.p1)`.
    #[inline]
    pub fn compare_direction<D2>(&self, other: &DirectedEdge<D2>) -> i32 {
        if self.quadrant > other.quadrant {
            return 1;
        }
        if self.quadrant < other.quadrant {
            return -1;
        }
        Orientation::index(&other.p0, &other.p1, &self.p1)
    }

    /// Returns the [`Ordering`] corresponding to [`Self::compare_direction`].
    #[inline]
    pub fn cmp_direction<D2>(&self, other: &DirectedEdge<D2>) -> Ordering {
        match self.compare_direction(other) {
            ..=-1 => Ordering::Less,
            0 => Ordering::Equal,
            1.. => Ordering::Greater,
        }
    }

    /// Returns a formatted string representation matching `DirectedEdge::print`.
    pub fn print(&self) -> String {
        self.to_string()
    }
}

impl<D> GraphComponentFlags for DirectedEdge<D> {
    #[inline]
    fn is_visited(&self) -> bool {
        self.component.is_visited()
    }

    #[inline]
    fn set_visited(&mut self, is_visited: bool) {
        self.component.set_visited(is_visited);
    }

    #[inline]
    fn is_marked(&self) -> bool {
        self.component.is_marked()
    }

    #[inline]
    fn set_marked(&mut self, is_marked: bool) {
        self.component.set_marked(is_marked);
    }
}

impl<D> fmt::Display for DirectedEdge<D> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "DirectedEdge: {} - {} {}:{}",
            self.p0,
            self.p1,
            self.quadrant.as_i32(),
            self.angle
        )
    }
}

// ============================================================================
// DirectedEdgeStar
// ============================================================================

/// A sorted collection of outgoing [`DirectedEdge`] handles leaving a [`Node`]
/// (`geos::planargraph::DirectedEdgeStar`).
///
/// Edges are sorted lazily in ascending counter-clockwise order by angle with the
/// positive x-axis using [`DirectedEdge::cmp_direction`].
#[derive(Debug, Clone)]
pub struct DirectedEdgeStar {
    out_edges: Vec<DirEdgeId>,
    sorted: bool,
}

impl Default for DirectedEdgeStar {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl DirectedEdgeStar {
    /// Constructs an empty [`DirectedEdgeStar`].
    #[inline]
    pub fn new() -> Self {
        Self {
            out_edges: Vec::new(),
            sorted: true,
        }
    }

    /// Adds a [`DirEdgeId`] to this star.
    #[inline]
    pub fn add(&mut self, de: DirEdgeId) {
        self.out_edges.push(de);
        if self.out_edges.len() > 1 {
            self.sorted = false;
        }
    }

    /// Removes all occurrences of `de` from this star, preserving sorted order if already sorted.
    #[inline]
    pub fn remove(&mut self, de: DirEdgeId) {
        self.out_edges.retain(|&e| e != de);
        if self.out_edges.len() <= 1 {
            self.sorted = true;
        }
    }

    /// Removes all directed edges from this star.
    #[inline]
    pub fn clear(&mut self) {
        self.out_edges.clear();
        self.sorted = true;
    }

    /// Returns the number of outgoing directed edges in this star (`getDegree`).
    #[inline]
    pub fn degree(&self) -> usize {
        self.out_edges.len()
    }

    /// Returns `true` if this star contains no outgoing directed edges.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.out_edges.is_empty()
    }

    /// Returns `true` if the internal edge list is currently sorted in CCW angular order.
    #[inline]
    pub fn is_sorted(&self) -> bool {
        self.sorted || self.out_edges.len() <= 1
    }

    /// Returns the underlying outgoing [`DirEdgeId`] slice in its current (possibly unsorted) order.
    #[inline]
    pub fn raw_edges(&self) -> &[DirEdgeId] {
        &self.out_edges
    }

    /// Sorts the outgoing edges in place by ascending CCW angle if not already sorted.
    pub fn sort_edges<D>(&mut self, dir_edges: &[DirectedEdge<D>]) {
        if !self.sorted {
            self.out_edges
                .sort_by(|&a, &b| dir_edges[a.0].cmp_direction(&dir_edges[b.0]));
            self.sorted = true;
        }
    }

    /// Ensures the star is sorted in place and returns the sorted outgoing edge slice.
    #[inline]
    pub fn edges_sorted_mut<D>(&mut self, dir_edges: &[DirectedEdge<D>]) -> &[DirEdgeId] {
        self.sort_edges(dir_edges);
        &self.out_edges
    }

    /// Returns the outgoing edges in ascending CCW order without mutating `self`.
    ///
    /// Borrows directly with zero allocation if the star is already sorted; otherwise
    /// returns an owned sorted vector.
    pub fn edges_sorted<D>(&self, dir_edges: &[DirectedEdge<D>]) -> Cow<'_, [DirEdgeId]> {
        if self.is_sorted() {
            Cow::Borrowed(&self.out_edges)
        } else {
            let mut sorted = self.out_edges.clone();
            sorted.sort_by(|&a, &b| dir_edges[a.0].cmp_direction(&dir_edges[b.0]));
            Cow::Owned(sorted)
        }
    }

    /// Returns the coordinate for the node at which this star is based, or [`CoordinateXY::NULL`]
    /// if the star is empty (`DirectedEdgeStar::getCoordinate`).
    #[inline]
    pub fn coordinate<D>(&self, dir_edges: &[DirectedEdge<D>]) -> CoordinateXY {
        match self.out_edges.first() {
            Some(&de) => dir_edges[de.0].coordinate(),
            None => CoordinateXY::NULL,
        }
    }

    /// Returns the zero-based index of the first outgoing directed edge belonging to `edge`
    /// after sorting in ascending CCW order, or `None` if absent (`DirectedEdgeStar::getIndex(const Edge*)`).
    pub fn index_of_edge<D>(&self, edge: EdgeId, dir_edges: &[DirectedEdge<D>]) -> Option<usize> {
        let edges = self.edges_sorted(dir_edges);
        edges
            .iter()
            .position(|&de| dir_edges[de.0].edge() == Some(edge))
    }

    /// Returns the zero-based index of `dir_edge` after sorting in ascending CCW order,
    /// or `None` if absent (`DirectedEdgeStar::getIndex(const DirectedEdge*)`).
    pub fn index_of_dir_edge<D>(
        &self,
        dir_edge: DirEdgeId,
        dir_edges: &[DirectedEdge<D>],
    ) -> Option<usize> {
        let edges = self.edges_sorted(dir_edges);
        edges.iter().position(|&de| de == dir_edge)
    }

    /// Returns the non-negative remainder of `i` modulo `self.degree()`, matching
    /// `DirectedEdgeStar::getIndex(int i)`, or `None` if the star is empty.
    #[inline]
    pub fn wrapped_index(&self, i: isize) -> Option<usize> {
        if self.out_edges.is_empty() {
            None
        } else {
            Some(i.rem_euclid(self.out_edges.len() as isize) as usize)
        }
    }

    /// Returns the [`DirEdgeId`] immediately CCW (on the left-hand side) of `dir_edge`
    /// in this star, or `None` if `dir_edge` is not a member of this star
    /// (`DirectedEdgeStar::getNextEdge`).
    pub fn next_edge<D>(
        &self,
        dir_edge: DirEdgeId,
        dir_edges: &[DirectedEdge<D>],
    ) -> Option<DirEdgeId> {
        let edges = self.edges_sorted(dir_edges);
        let idx = edges.iter().position(|&de| de == dir_edge)?;
        let next_idx = (idx + 1) % edges.len();
        Some(edges[next_idx])
    }
}

// ============================================================================
// Node
// ============================================================================

/// A node in a [`PlanarGraph`] (`geos::planargraph::Node`), located at a 2D coordinate
/// with a [`DirectedEdgeStar`] of outgoing edges and optional payload data `N`.
#[derive(Debug, Clone)]
pub struct Node<N = ()> {
    component: GraphComponent,
    pt: CoordinateXY,
    de_star: DirectedEdgeStar,
    data: N,
}

impl<N: Default> Node<N> {
    /// Constructs a [`Node`] at `pt` with default payload data.
    #[inline]
    pub fn new(pt: CoordinateXY) -> Self {
        Self::with_data(pt, N::default())
    }
}

impl<N> Node<N> {
    /// Constructs a [`Node`] at `pt` with application-specific payload `data`.
    #[inline]
    pub fn with_data(pt: CoordinateXY, data: N) -> Self {
        Self {
            component: GraphComponent::new(),
            pt,
            de_star: DirectedEdgeStar::new(),
            data,
        }
    }

    /// Returns a reference to the underlying [`GraphComponent`] flags.
    #[inline]
    pub const fn component(&self) -> &GraphComponent {
        &self.component
    }

    /// Returns a mutable reference to the underlying [`GraphComponent`] flags.
    #[inline]
    pub fn component_mut(&mut self) -> &mut GraphComponent {
        &mut self.component
    }

    /// Returns `true` if this node has been visited.
    #[inline]
    pub const fn is_visited(&self) -> bool {
        self.component.is_visited()
    }

    /// Sets the `visited` flag for this node.
    #[inline]
    pub fn set_visited(&mut self, is_visited: bool) {
        self.component.set_visited(is_visited);
    }

    /// Returns `true` if this node has been marked.
    #[inline]
    pub const fn is_marked(&self) -> bool {
        self.component.is_marked()
    }

    /// Sets the `marked` flag for this node.
    #[inline]
    pub fn set_marked(&mut self, is_marked: bool) {
        self.component.set_marked(is_marked);
    }

    /// Returns the 2D coordinate of this node (`Node::getCoordinate`).
    #[inline]
    pub const fn coordinate(&self) -> CoordinateXY {
        self.pt
    }

    /// Adds an outgoing [`DirEdgeId`] to this node's [`DirectedEdgeStar`].
    #[inline]
    pub fn add_out_edge(&mut self, de: DirEdgeId) {
        self.de_star.add(de);
    }

    /// Returns a reference to this node's [`DirectedEdgeStar`] (`Node::getOutEdges`).
    #[inline]
    pub const fn out_edges(&self) -> &DirectedEdgeStar {
        &self.de_star
    }

    /// Returns a mutable reference to this node's [`DirectedEdgeStar`].
    #[inline]
    pub fn out_edges_mut(&mut self) -> &mut DirectedEdgeStar {
        &mut self.de_star
    }

    /// Returns the number of outgoing edges incident to this node (`Node::getDegree`).
    #[inline]
    pub fn degree(&self) -> usize {
        self.de_star.degree()
    }

    /// Returns a reference to the application-specific payload data.
    #[inline]
    pub const fn data(&self) -> &N {
        &self.data
    }

    /// Returns a mutable reference to the application-specific payload data.
    #[inline]
    pub fn data_mut(&mut self) -> &mut N {
        &mut self.data
    }
}

impl<N> GraphComponentFlags for Node<N> {
    #[inline]
    fn is_visited(&self) -> bool {
        self.component.is_visited()
    }

    #[inline]
    fn set_visited(&mut self, is_visited: bool) {
        self.component.set_visited(is_visited);
    }

    #[inline]
    fn is_marked(&self) -> bool {
        self.component.is_marked()
    }

    #[inline]
    fn set_marked(&mut self, is_marked: bool) {
        self.component.set_marked(is_marked);
    }
}

impl<N> fmt::Display for Node<N> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Node {} with degree {}", self.pt, self.degree())?;
        if self.is_marked() {
            f.write_str(" Marked ")?;
        }
        if self.is_visited() {
            f.write_str(" Visited ")?;
        }
        Ok(())
    }
}

// ============================================================================
// Edge
// ============================================================================

/// An undirected edge in a [`PlanarGraph`] (`geos::planargraph::Edge`), acting as a
/// central reference for two opposite [`DirectedEdge`] handles and optional payload data `E`.
#[derive(Debug, Clone)]
pub struct Edge<E = ()> {
    component: GraphComponent,
    dir_edges: [Option<DirEdgeId>; 2],
    data: E,
}

impl<E: Default> Default for Edge<E> {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl<E: Default> Edge<E> {
    /// Constructs an [`Edge`] whose directed edges are not yet set, with default payload data.
    #[inline]
    pub fn new() -> Self {
        Self::with_data(E::default())
    }
}

impl<E> Edge<E> {
    /// Constructs an [`Edge`] with application-specific payload `data` and unset directed edges.
    #[inline]
    pub fn with_data(data: E) -> Self {
        Self {
            component: GraphComponent::new(),
            dir_edges: [None, None],
            data,
        }
    }

    /// Returns a reference to the underlying [`GraphComponent`] flags.
    #[inline]
    pub const fn component(&self) -> &GraphComponent {
        &self.component
    }

    /// Returns a mutable reference to the underlying [`GraphComponent`] flags.
    #[inline]
    pub fn component_mut(&mut self) -> &mut GraphComponent {
        &mut self.component
    }

    /// Returns `true` if this edge has been visited.
    #[inline]
    pub const fn is_visited(&self) -> bool {
        self.component.is_visited()
    }

    /// Sets the `visited` flag for this edge.
    #[inline]
    pub fn set_visited(&mut self, is_visited: bool) {
        self.component.set_visited(is_visited);
    }

    /// Returns `true` if this edge has been marked.
    #[inline]
    pub const fn is_marked(&self) -> bool {
        self.component.is_marked()
    }

    /// Sets the `marked` flag for this edge.
    #[inline]
    pub fn set_marked(&mut self, is_marked: bool) {
        self.component.set_marked(is_marked);
    }

    /// Sets the two [`DirEdgeId`] slots stored directly on this edge.
    ///
    /// To also wire `parent_edge`, `sym`, and node stars, use [`PlanarGraph::link_edge_with_data`]
    /// or [`PlanarGraph::add_edge_with_data`].
    #[inline]
    pub fn set_dir_edges(&mut self, de0: DirEdgeId, de1: DirEdgeId) {
        self.dir_edges = [Some(de0), Some(de1)];
    }

    /// Returns one of the two [`DirEdgeId`] handles associated with this edge (`i` in `0..=1`).
    #[inline]
    pub const fn dir_edge(&self, i: usize) -> Option<DirEdgeId> {
        match i {
            0 => self.dir_edges[0],
            1 => self.dir_edges[1],
            _ => None,
        }
    }

    /// Returns both [`DirEdgeId`] slots `[de0, de1]`.
    #[inline]
    pub const fn dir_edges(&self) -> [Option<DirEdgeId>; 2] {
        self.dir_edges
    }

    /// Returns a reference to the application-specific payload data.
    #[inline]
    pub const fn data(&self) -> &E {
        &self.data
    }

    /// Returns a mutable reference to the application-specific payload data.
    #[inline]
    pub fn data_mut(&mut self) -> &mut E {
        &mut self.data
    }
}

impl<E> GraphComponentFlags for Edge<E> {
    #[inline]
    fn is_visited(&self) -> bool {
        self.component.is_visited()
    }

    #[inline]
    fn set_visited(&mut self, is_visited: bool) {
        self.component.set_visited(is_visited);
    }

    #[inline]
    fn is_marked(&self) -> bool {
        self.component.is_marked()
    }

    #[inline]
    fn set_marked(&mut self, is_marked: bool) {
        self.component.set_marked(is_marked);
    }
}

impl<E> fmt::Display for Edge<E> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("Edge ")?;
        if self.is_marked() {
            f.write_str(" Marked ")?;
        }
        if self.is_visited() {
            f.write_str(" Visited ")?;
        }
        Ok(())
    }
}

// ============================================================================
// NodeMap
// ============================================================================

/// A deterministic map of [`NodeId`] handles indexed by 2D coordinate (`geos::planargraph::NodeMap`).
///
/// Entries are stored in ascending 2D lexicographic `(x, y)` order via [`CoordKey2D`],
/// matching GEOS `std::map<CoordinateXY, Node*, CoordinateLessThan>`.
#[derive(Debug, Clone, Default)]
pub struct NodeMap {
    nodes: BTreeMap<CoordKey2D, NodeId>,
}

impl NodeMap {
    /// Constructs an empty [`NodeMap`].
    #[inline]
    pub fn new() -> Self {
        Self {
            nodes: BTreeMap::new(),
        }
    }

    /// Inserts `node` at `coord`, replacing any node already stored at that location.
    ///
    /// Returns the previously stored [`NodeId`], if any.
    #[inline]
    pub fn add(&mut self, coord: CoordinateXY, node: NodeId) -> Option<NodeId> {
        self.nodes.insert(CoordKey2D::from_coord(&coord), node)
    }

    /// Removes and returns the [`NodeId`] at `coord`, or `None` if no node was present.
    #[inline]
    pub fn remove(&mut self, coord: &CoordinateXY) -> Option<NodeId> {
        self.nodes.remove(&CoordKey2D::from_coord(coord))
    }

    /// Finds the [`NodeId`] at `coord`, or `None` if no node is present.
    #[inline]
    pub fn find(&self, coord: &CoordinateXY) -> Option<NodeId> {
        self.nodes.get(&CoordKey2D::from_coord(coord)).copied()
    }

    /// Returns `true` if a node is stored at `coord`.
    #[inline]
    pub fn contains(&self, coord: &CoordinateXY) -> bool {
        self.nodes.contains_key(&CoordKey2D::from_coord(coord))
    }

    /// Returns the number of nodes in this map.
    #[inline]
    pub fn len(&self) -> usize {
        self.nodes.len()
    }

    /// Returns `true` if this map contains no nodes.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }

    /// Removes all entries from this map.
    #[inline]
    pub fn clear(&mut self) {
        self.nodes.clear();
    }

    /// Iterates `(coordinate, node_id)` pairs in ascending 2D lexicographic coordinate order.
    #[inline]
    pub fn iter(&self) -> impl Iterator<Item = (CoordinateXY, NodeId)> + '_ {
        self.nodes.iter().map(|(&k, &v)| (k.to_xy(), v))
    }

    /// Iterates [`NodeId`] handles in ascending 2D lexicographic coordinate order.
    #[inline]
    pub fn node_ids(&self) -> impl Iterator<Item = NodeId> + '_ {
        self.nodes.values().copied()
    }

    /// Appends all [`NodeId`] handles in ascending coordinate order to `out` (`NodeMap::getNodes`).
    pub fn get_nodes(&self, out: &mut Vec<NodeId>) {
        out.extend(self.nodes.values().copied());
    }

    /// Returns all [`NodeId`] handles in ascending coordinate order.
    pub fn nodes(&self) -> Vec<NodeId> {
        self.nodes.values().copied().collect()
    }

    /// Returns a reference to the underlying `BTreeMap`.
    #[inline]
    pub fn as_map(&self) -> &BTreeMap<CoordKey2D, NodeId> {
        &self.nodes
    }
}

// ============================================================================
// PlanarGraph
// ============================================================================

/// Safe arena-indexed directed planar graph (`geos::planargraph::PlanarGraph`).
///
/// Replaces C++ raw-pointer webs and subclassing with arena-owned [`Node`], [`Edge`],
/// and [`DirectedEdge`] vectors addressed by [`NodeId`], [`EdgeId`], and [`DirEdgeId`],
/// and generic optional payload types `(E, D, N)` defaulting to `()`.
#[derive(Debug, Clone)]
pub struct PlanarGraph<E = (), D = (), N = ()> {
    nodes: Vec<Node<N>>,
    edges: Vec<Edge<E>>,
    dir_edges: Vec<DirectedEdge<D>>,
    node_map: NodeMap,
    active_edges: Vec<EdgeId>,
    active_dir_edges: Vec<DirEdgeId>,
}

impl<E, D, N> Default for PlanarGraph<E, D, N> {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl<E, D, N> PlanarGraph<E, D, N> {
    /// Constructs an empty [`PlanarGraph`].
    #[inline]
    pub fn new() -> Self {
        Self {
            nodes: Vec::new(),
            edges: Vec::new(),
            dir_edges: Vec::new(),
            node_map: NodeMap::new(),
            active_edges: Vec::new(),
            active_dir_edges: Vec::new(),
        }
    }

    // ------------------------------------------------------------------------
    // Nodes
    // ------------------------------------------------------------------------

    /// Allocates a new [`Node`] at `pt` with default payload data and inserts it into the
    /// graph's [`NodeMap`], replacing any existing node at `pt`.
    pub fn add_node(&mut self, pt: CoordinateXY) -> NodeId
    where
        N: Default,
    {
        self.add_node_with_data(pt, N::default())
    }

    /// Allocates a new [`Node`] at `pt` with `data` and inserts it into the graph's [`NodeMap`],
    /// replacing any existing node at `pt`.
    pub fn add_node_with_data(&mut self, pt: CoordinateXY, data: N) -> NodeId {
        let id = NodeId(self.nodes.len());
        self.nodes.push(Node::with_data(pt, data));
        self.node_map.add(pt, id);
        id
    }

    /// Returns the existing [`NodeId`] at `pt` if present, or creates and adds a new node
    /// with default payload data.
    pub fn get_or_add_node(&mut self, pt: CoordinateXY) -> NodeId
    where
        N: Default,
    {
        self.get_or_add_node_with(pt, N::default)
    }

    /// Returns the existing [`NodeId`] at `pt` if present, or creates and adds a new node
    /// whose payload is produced by `f`.
    pub fn get_or_add_node_with(&mut self, pt: CoordinateXY, f: impl FnOnce() -> N) -> NodeId {
        if let Some(existing) = self.node_map.find(&pt) {
            existing
        } else {
            self.add_node_with_data(pt, f())
        }
    }

    /// Returns the [`NodeId`] at `pt`, or `None` if no node exists there (`PlanarGraph::findNode`).
    #[inline]
    pub fn find_node(&self, pt: &CoordinateXY) -> Option<NodeId> {
        self.node_map.find(pt)
    }

    /// Returns a reference to the [`Node`] identified by `id`.
    ///
    /// # Panics
    /// Panics if `id` is out of bounds for this graph's node arena.
    #[inline]
    pub fn node(&self, id: NodeId) -> &Node<N> {
        &self.nodes[id.0]
    }

    /// Returns a reference to the [`Node`] identified by `id`, or `None` if out of bounds.
    #[inline]
    pub fn get_node(&self, id: NodeId) -> Option<&Node<N>> {
        self.nodes.get(id.0)
    }

    /// Returns a mutable reference to the [`Node`] identified by `id`.
    ///
    /// # Panics
    /// Panics if `id` is out of bounds for this graph's node arena.
    #[inline]
    pub fn node_mut(&mut self, id: NodeId) -> &mut Node<N> {
        &mut self.nodes[id.0]
    }

    /// Returns a mutable reference to the [`Node`] identified by `id`, or `None` if out of bounds.
    #[inline]
    pub fn get_node_mut(&mut self, id: NodeId) -> Option<&mut Node<N>> {
        self.nodes.get_mut(id.0)
    }

    /// Returns a reference to the graph's [`NodeMap`].
    #[inline]
    pub fn node_map(&self) -> &NodeMap {
        &self.node_map
    }

    /// Iterates active [`NodeId`] handles in ascending 2D coordinate order.
    #[inline]
    pub fn node_ids(&self) -> impl Iterator<Item = NodeId> + '_ {
        self.node_map.node_ids()
    }

    /// Appends all active [`NodeId`] handles in ascending coordinate order to `out`
    /// (`PlanarGraph::getNodes`).
    pub fn get_nodes(&self, out: &mut Vec<NodeId>) {
        self.node_map.get_nodes(out);
    }

    /// Returns all active [`NodeId`] handles in ascending coordinate order.
    pub fn nodes(&self) -> Vec<NodeId> {
        self.node_map.nodes()
    }

    /// Returns the number of active nodes in this graph.
    #[inline]
    pub fn num_nodes(&self) -> usize {
        self.node_map.len()
    }

    /// Returns all active nodes whose outgoing degree equals `degree`
    /// (`PlanarGraph::findNodesOfDegree`).
    pub fn find_nodes_of_degree(&self, degree: usize) -> Vec<NodeId> {
        let mut out = Vec::new();
        self.find_nodes_of_degree_into(degree, &mut out);
        out
    }

    /// Appends all active nodes whose outgoing degree equals `degree` to `out`.
    pub fn find_nodes_of_degree_into(&self, degree: usize, out: &mut Vec<NodeId>) {
        for node_id in self.node_map.node_ids() {
            if self.nodes[node_id.0].degree() == degree {
                out.push(node_id);
            }
        }
    }

    /// Returns all [`EdgeId`] handles connecting `node0` and `node1` (`Node::getEdgesBetween`).
    ///
    /// Matches C++ `Node::getEdgesBetween`: extracts parent edges of outgoing directed edges
    /// at both nodes, sorts both lists, and computes their set intersection.
    pub fn edges_between(&self, node0: NodeId, node1: NodeId) -> Vec<EdgeId> {
        let mut edges0: Vec<EdgeId> = self.nodes[node0.0]
            .out_edges()
            .raw_edges()
            .iter()
            .filter_map(|&de| self.dir_edges[de.0].edge())
            .collect();
        let mut edges1: Vec<EdgeId> = self.nodes[node1.0]
            .out_edges()
            .raw_edges()
            .iter()
            .filter_map(|&de| self.dir_edges[de.0].edge())
            .collect();

        edges0.sort_unstable();
        edges1.sort_unstable();

        let mut common = Vec::new();
        let (mut i, mut j) = (0, 0);
        while i < edges0.len() && j < edges1.len() {
            match edges0[i].cmp(&edges1[j]) {
                Ordering::Less => i += 1,
                Ordering::Greater => j += 1,
                Ordering::Equal => {
                    common.push(edges0[i]);
                    i += 1;
                    j += 1;
                }
            }
        }
        common
    }

    // ------------------------------------------------------------------------
    // Edges & DirectedEdges creation
    // ------------------------------------------------------------------------

    /// Adds an undirected [`Edge`] between `from` and `to` along with its two opposite
    /// [`DirectedEdge`]s (`de0` from `from -> to` toward `dir_pt0` with `edge_direction = true`,
    /// `de1` from `to -> from` toward `dir_pt1` with `edge_direction = false`), using default payloads.
    ///
    /// Atomic on error: if either direction point coincides with its origin node coordinate,
    /// returns `Err(GeosError::IllegalArgument)` without mutating the graph.
    pub fn add_edge(
        &mut self,
        from: NodeId,
        to: NodeId,
        dir_pt0: CoordinateXY,
        dir_pt1: CoordinateXY,
    ) -> GeosResult<EdgeId>
    where
        E: Default,
        D: Default,
    {
        self.add_edge_with_data(
            from,
            to,
            dir_pt0,
            dir_pt1,
            E::default(),
            D::default(),
            D::default(),
        )
    }

    /// Adds an undirected [`Edge`] with explicit payloads for the edge and its two directed edges.
    ///
    /// Mirrors creating `de0`, `de1`, `edge`, calling `edge->setDirectedEdges(de0, de1)`,
    /// and calling `PlanarGraph::add(edge)`.
    ///
    /// Atomic on error: returns `Err(GeosError::IllegalArgument)` without mutating the graph
    /// if `dir_pt0 == from.coordinate()` or `dir_pt1 == to.coordinate()`.
    #[allow(clippy::too_many_arguments)]
    pub fn add_edge_with_data(
        &mut self,
        from: NodeId,
        to: NodeId,
        dir_pt0: CoordinateXY,
        dir_pt1: CoordinateXY,
        edge_data: E,
        de0_data: D,
        de1_data: D,
    ) -> GeosResult<EdgeId> {
        let from_coord = self.nodes[from.0].coordinate();
        let to_coord = self.nodes[to.0].coordinate();

        // Validate both directed edges before mutating any graph state.
        let mut de0 = DirectedEdge::with_data(from, to, from_coord, dir_pt0, true, de0_data)?;
        let mut de1 = DirectedEdge::with_data(to, from, to_coord, dir_pt1, false, de1_data)?;

        let edge_id = EdgeId(self.edges.len());
        let de0_id = DirEdgeId(self.dir_edges.len());
        let de1_id = DirEdgeId(self.dir_edges.len() + 1);

        de0.set_edge(Some(edge_id));
        de1.set_edge(Some(edge_id));
        de0.set_sym(Some(de1_id));
        de1.set_sym(Some(de0_id));

        let mut edge = Edge::with_data(edge_data);
        edge.set_dir_edges(de0_id, de1_id);

        self.dir_edges.push(de0);
        self.dir_edges.push(de1);
        self.edges.push(edge);

        self.nodes[from.0].add_out_edge(de0_id);
        self.nodes[to.0].add_out_edge(de1_id);

        self.active_edges.push(edge_id);
        self.active_dir_edges.push(de0_id);
        self.active_dir_edges.push(de1_id);

        Ok(edge_id)
    }

    /// Adds a standalone [`DirectedEdge`] (without a parent [`Edge`]) with default payload data,
    /// registering it in `from`'s [`DirectedEdgeStar`] and the graph's active directed-edge list.
    pub fn add_directed_edge(
        &mut self,
        from: NodeId,
        to: NodeId,
        direction_pt: CoordinateXY,
        edge_direction: bool,
    ) -> GeosResult<DirEdgeId>
    where
        D: Default,
    {
        self.add_directed_edge_with_data(from, to, direction_pt, edge_direction, D::default())
    }

    /// Adds a standalone [`DirectedEdge`] with payload `data`, registering it in `from`'s
    /// [`DirectedEdgeStar`] and the graph's active directed-edge list.
    pub fn add_directed_edge_with_data(
        &mut self,
        from: NodeId,
        to: NodeId,
        direction_pt: CoordinateXY,
        edge_direction: bool,
        data: D,
    ) -> GeosResult<DirEdgeId> {
        let from_coord = self.nodes[from.0].coordinate();
        let de = DirectedEdge::with_data(from, to, from_coord, direction_pt, edge_direction, data)?;
        let de_id = DirEdgeId(self.dir_edges.len());
        self.dir_edges.push(de);
        self.nodes[from.0].add_out_edge(de_id);
        self.active_dir_edges.push(de_id);
        Ok(de_id)
    }

    /// Links two existing [`DirEdgeId`] handles into a new parent [`Edge`] with default payload,
    /// wiring `parent_edge`, `sym`, and `dir_edges` (mirroring `Edge::setDirectedEdges` + `PlanarGraph::add`).
    pub fn link_edge(&mut self, de0: DirEdgeId, de1: DirEdgeId) -> EdgeId
    where
        E: Default,
    {
        self.link_edge_with_data(de0, de1, E::default())
    }

    /// Links two existing [`DirEdgeId`] handles into a new parent [`Edge`] with payload `data`,
    /// wiring `parent_edge`, `sym`, and `dir_edges`.
    pub fn link_edge_with_data(&mut self, de0: DirEdgeId, de1: DirEdgeId, data: E) -> EdgeId {
        let edge_id = EdgeId(self.edges.len());
        let mut edge = Edge::with_data(data);
        edge.set_dir_edges(de0, de1);
        self.edges.push(edge);

        self.dir_edges[de0.0].set_edge(Some(edge_id));
        self.dir_edges[de1.0].set_edge(Some(edge_id));
        self.dir_edges[de0.0].set_sym(Some(de1));
        self.dir_edges[de1.0].set_sym(Some(de0));

        let from0 = self.dir_edges[de0.0].from_node();
        let from1 = self.dir_edges[de1.0].from_node();
        if !self.nodes[from0.0].out_edges().raw_edges().contains(&de0) {
            self.nodes[from0.0].add_out_edge(de0);
        }
        if !self.nodes[from1.0].out_edges().raw_edges().contains(&de1) {
            self.nodes[from1.0].add_out_edge(de1);
        }

        if !self.active_dir_edges.contains(&de0) {
            self.active_dir_edges.push(de0);
        }
        if !self.active_dir_edges.contains(&de1) {
            self.active_dir_edges.push(de1);
        }
        self.active_edges.push(edge_id);

        edge_id
    }

    // ------------------------------------------------------------------------
    // Edges & DirectedEdges access
    // ------------------------------------------------------------------------

    /// Returns a reference to the [`Edge`] identified by `id`.
    ///
    /// # Panics
    /// Panics if `id` is out of bounds for this graph's edge arena.
    #[inline]
    pub fn edge(&self, id: EdgeId) -> &Edge<E> {
        &self.edges[id.0]
    }

    /// Returns a reference to the [`Edge`] identified by `id`, or `None` if out of bounds.
    #[inline]
    pub fn get_edge(&self, id: EdgeId) -> Option<&Edge<E>> {
        self.edges.get(id.0)
    }

    /// Returns a mutable reference to the [`Edge`] identified by `id`.
    ///
    /// # Panics
    /// Panics if `id` is out of bounds for this graph's edge arena.
    #[inline]
    pub fn edge_mut(&mut self, id: EdgeId) -> &mut Edge<E> {
        &mut self.edges[id.0]
    }

    /// Returns a mutable reference to the [`Edge`] identified by `id`, or `None` if out of bounds.
    #[inline]
    pub fn get_edge_mut(&mut self, id: EdgeId) -> Option<&mut Edge<E>> {
        self.edges.get_mut(id.0)
    }

    /// Returns all active [`EdgeId`] handles in insertion order (`PlanarGraph::getEdges`).
    #[inline]
    pub fn edges(&self) -> &[EdgeId] {
        &self.active_edges
    }

    /// Returns the number of active edges in this graph.
    #[inline]
    pub fn num_edges(&self) -> usize {
        self.active_edges.len()
    }

    /// Returns a reference to the [`DirectedEdge`] identified by `id`.
    ///
    /// # Panics
    /// Panics if `id` is out of bounds for this graph's directed-edge arena.
    #[inline]
    pub fn dir_edge(&self, id: DirEdgeId) -> &DirectedEdge<D> {
        &self.dir_edges[id.0]
    }

    /// Returns a reference to the [`DirectedEdge`] identified by `id`, or `None` if out of bounds.
    #[inline]
    pub fn get_dir_edge(&self, id: DirEdgeId) -> Option<&DirectedEdge<D>> {
        self.dir_edges.get(id.0)
    }

    /// Returns a mutable reference to the [`DirectedEdge`] identified by `id`.
    ///
    /// # Panics
    /// Panics if `id` is out of bounds for this graph's directed-edge arena.
    #[inline]
    pub fn dir_edge_mut(&mut self, id: DirEdgeId) -> &mut DirectedEdge<D> {
        &mut self.dir_edges[id.0]
    }

    /// Returns a mutable reference to the [`DirectedEdge`] identified by `id`, or `None` if out of bounds.
    #[inline]
    pub fn get_dir_edge_mut(&mut self, id: DirEdgeId) -> Option<&mut DirectedEdge<D>> {
        self.dir_edges.get_mut(id.0)
    }

    /// Returns all active [`DirEdgeId`] handles in insertion order.
    #[inline]
    pub fn dir_edges(&self) -> &[DirEdgeId] {
        &self.active_dir_edges
    }

    /// Returns the number of active directed edges in this graph.
    #[inline]
    pub fn num_dir_edges(&self) -> usize {
        self.active_dir_edges.len()
    }

    /// Returns the `i`-th (`0` or `1`) [`DirEdgeId`] of `edge_id` (`Edge::getDirEdge(int)`).
    #[inline]
    pub fn edge_dir_edge(&self, edge_id: EdgeId, i: usize) -> Option<DirEdgeId> {
        self.edges[edge_id.0].dir_edge(i)
    }

    /// Returns the [`DirEdgeId`] of `edge_id` that starts at `from_node`, or `None` if
    /// `from_node` is not one of the edge's endpoints (`Edge::getDirEdge(Node*)`).
    pub fn edge_dir_edge_from_node(&self, edge_id: EdgeId, from_node: NodeId) -> Option<DirEdgeId> {
        let [de0, de1] = self.edges[edge_id.0].dir_edges();
        if let Some(de) = de0 {
            if self.dir_edges[de.0].from_node() == from_node {
                return Some(de);
            }
        }
        if let Some(de) = de1 {
            if self.dir_edges[de.0].from_node() == from_node {
                return Some(de);
            }
        }
        None
    }

    /// If `node_id` is one of the endpoints of `edge_id`, returns the opposite [`NodeId`];
    /// otherwise returns `None` (`Edge::getOppositeNode`).
    pub fn edge_opposite_node(&self, edge_id: EdgeId, node_id: NodeId) -> Option<NodeId> {
        let [de0, de1] = self.edges[edge_id.0].dir_edges();
        if let Some(de) = de0 {
            if self.dir_edges[de.0].from_node() == node_id {
                return Some(self.dir_edges[de.0].to_node());
            }
        }
        if let Some(de) = de1 {
            if self.dir_edges[de.0].from_node() == node_id {
                return Some(self.dir_edges[de.0].to_node());
            }
        }
        None
    }

    /// Maps each [`DirEdgeId`] in `dir_edges` to its parent [`EdgeId`] (possibly `None`),
    /// mirroring `DirectedEdge::toEdges`.
    pub fn to_edges(&self, dir_edges: &[DirEdgeId]) -> Vec<Option<EdgeId>> {
        dir_edges
            .iter()
            .map(|&de| self.dir_edges[de.0].edge())
            .collect()
    }

    // ------------------------------------------------------------------------
    // DirectedEdgeStar sorting & queries
    // ------------------------------------------------------------------------

    /// Sorts the [`DirectedEdgeStar`] of `node_id` in place in ascending CCW angular order.
    #[inline]
    pub fn sort_node_edges(&mut self, node_id: NodeId) {
        self.nodes[node_id.0]
            .out_edges_mut()
            .sort_edges(&self.dir_edges);
    }

    /// Sorts the [`DirectedEdgeStar`] of every active node in place.
    pub fn sort_all_edges(&mut self) {
        let node_ids: Vec<NodeId> = self.node_map.node_ids().collect();
        for node_id in node_ids {
            self.nodes[node_id.0]
                .out_edges_mut()
                .sort_edges(&self.dir_edges);
        }
    }

    /// Returns the outgoing [`DirEdgeId`]s of `node_id` sorted in ascending CCW angular order.
    ///
    /// Borrows without allocation if the node's star is already sorted.
    #[inline]
    pub fn node_out_edges(&self, node_id: NodeId) -> Cow<'_, [DirEdgeId]> {
        self.nodes[node_id.0]
            .out_edges()
            .edges_sorted(&self.dir_edges)
    }

    /// Sorts `node_id`'s [`DirectedEdgeStar`] in place if needed and returns the sorted slice.
    #[inline]
    pub fn node_out_edges_mut_sorted(&mut self, node_id: NodeId) -> &[DirEdgeId] {
        self.nodes[node_id.0]
            .out_edges_mut()
            .edges_sorted_mut(&self.dir_edges)
    }

    /// Returns the outgoing [`DirEdgeId`]s of `node_id` without sorting.
    #[inline]
    pub fn node_out_edges_raw(&self, node_id: NodeId) -> &[DirEdgeId] {
        self.nodes[node_id.0].out_edges().raw_edges()
    }

    /// Returns the zero-based index of `edge_id` around `node_id` in ascending CCW order
    /// (`Node::getIndex(Edge*)`).
    #[inline]
    pub fn node_index_of_edge(&self, node_id: NodeId, edge_id: EdgeId) -> Option<usize> {
        self.nodes[node_id.0]
            .out_edges()
            .index_of_edge(edge_id, &self.dir_edges)
    }

    /// Returns the zero-based index of `dir_edge_id` around `node_id` in ascending CCW order
    /// (`DirectedEdgeStar::getIndex(DirectedEdge*)`).
    #[inline]
    pub fn node_index_of_dir_edge(&self, node_id: NodeId, dir_edge_id: DirEdgeId) -> Option<usize> {
        self.nodes[node_id.0]
            .out_edges()
            .index_of_dir_edge(dir_edge_id, &self.dir_edges)
    }

    /// Returns the [`DirEdgeId`] immediately CCW (on the left-hand side) of `dir_edge_id`
    /// around its `from` node (`DirectedEdgeStar::getNextEdge`).
    #[inline]
    pub fn next_dir_edge(&self, dir_edge_id: DirEdgeId) -> Option<DirEdgeId> {
        let from = self.dir_edges[dir_edge_id.0].from_node();
        self.nodes[from.0]
            .out_edges()
            .next_edge(dir_edge_id, &self.dir_edges)
    }

    // ------------------------------------------------------------------------
    // Removal operations
    // ------------------------------------------------------------------------

    /// Removes `de_id` from its `from` node's star and from this graph, clearing its
    /// symmetric edge's `sym` link (`PlanarGraph::remove(DirectedEdge*)`).
    ///
    /// Does not remove associated nodes even if their degree drops to zero.
    pub fn remove_dir_edge(&mut self, de_id: DirEdgeId) {
        if let Some(sym_id) = self.dir_edges[de_id.0].sym() {
            self.dir_edges[sym_id.0].set_sym(None);
        }
        let from_node = self.dir_edges[de_id.0].from_node();
        self.nodes[from_node.0].out_edges_mut().remove(de_id);
        self.active_dir_edges.retain(|&id| id != de_id);
    }

    /// Removes `edge_id` and both of its [`DirectedEdge`]s from their `from` nodes and from
    /// this graph (`PlanarGraph::remove(Edge*)`).
    ///
    /// Does not remove associated nodes even if their degree drops to zero.
    pub fn remove_edge(&mut self, edge_id: EdgeId) {
        let [de0, de1] = self.edges[edge_id.0].dir_edges();
        if let Some(de) = de0 {
            self.remove_dir_edge(de);
        }
        if let Some(de) = de1 {
            self.remove_dir_edge(de);
        }
        self.active_edges.retain(|&id| id != edge_id);
    }

    /// Removes `node_id` from this graph along with all incident [`DirectedEdge`]s and [`Edge`]s
    /// (`PlanarGraph::remove(Node*)`).
    pub fn remove_node(&mut self, node_id: NodeId) {
        let out_edges: Vec<DirEdgeId> = self.nodes[node_id.0].out_edges().raw_edges().to_vec();
        for de_id in out_edges {
            if let Some(sym_id) = self.dir_edges[de_id.0].sym() {
                self.remove_dir_edge(sym_id);
            }
            self.active_dir_edges.retain(|&id| id != de_id);
            if let Some(edge_id) = self.dir_edges[de_id.0].edge() {
                self.active_edges.retain(|&id| id != edge_id);
            }
        }
        self.nodes[node_id.0].out_edges_mut().clear();
        let coord = self.nodes[node_id.0].coordinate();
        if self.node_map.find(&coord) == Some(node_id) {
            self.node_map.remove(&coord);
        }
    }

    // ------------------------------------------------------------------------
    // Batch flag helpers
    // ------------------------------------------------------------------------

    /// Sets the `visited` flag on all active nodes in this graph.
    pub fn set_nodes_visited(&mut self, visited: bool) {
        let ids: Vec<NodeId> = self.node_map.node_ids().collect();
        self.set_nodes_visited_iter(ids, visited);
    }

    /// Sets the `marked` flag on all active nodes in this graph.
    pub fn set_nodes_marked(&mut self, marked: bool) {
        let ids: Vec<NodeId> = self.node_map.node_ids().collect();
        self.set_nodes_marked_iter(ids, marked);
    }

    /// Sets the `visited` flag on all active edges in this graph.
    pub fn set_edges_visited(&mut self, visited: bool) {
        for &id in &self.active_edges {
            self.edges[id.0].set_visited(visited);
        }
    }

    /// Sets the `marked` flag on all active edges in this graph.
    pub fn set_edges_marked(&mut self, marked: bool) {
        for &id in &self.active_edges {
            self.edges[id.0].set_marked(marked);
        }
    }

    /// Sets the `visited` flag on all active directed edges in this graph.
    pub fn set_dir_edges_visited(&mut self, visited: bool) {
        for &id in &self.active_dir_edges {
            self.dir_edges[id.0].set_visited(visited);
        }
    }

    /// Sets the `marked` flag on all active directed edges in this graph.
    pub fn set_dir_edges_marked(&mut self, marked: bool) {
        for &id in &self.active_dir_edges {
            self.dir_edges[id.0].set_marked(marked);
        }
    }

    /// Sets the `visited` flag on the nodes yielded by `ids`.
    pub fn set_nodes_visited_iter(&mut self, ids: impl IntoIterator<Item = NodeId>, visited: bool) {
        for id in ids {
            self.nodes[id.0].set_visited(visited);
        }
    }

    /// Sets the `marked` flag on the nodes yielded by `ids`.
    pub fn set_nodes_marked_iter(&mut self, ids: impl IntoIterator<Item = NodeId>, marked: bool) {
        for id in ids {
            self.nodes[id.0].set_marked(marked);
        }
    }

    /// Sets the `visited` flag on the edges yielded by `ids`.
    pub fn set_edges_visited_iter(&mut self, ids: impl IntoIterator<Item = EdgeId>, visited: bool) {
        for id in ids {
            self.edges[id.0].set_visited(visited);
        }
    }

    /// Sets the `marked` flag on the edges yielded by `ids`.
    pub fn set_edges_marked_iter(&mut self, ids: impl IntoIterator<Item = EdgeId>, marked: bool) {
        for id in ids {
            self.edges[id.0].set_marked(marked);
        }
    }

    /// Sets the `visited` flag on the directed edges yielded by `ids`.
    pub fn set_dir_edges_visited_iter(
        &mut self,
        ids: impl IntoIterator<Item = DirEdgeId>,
        visited: bool,
    ) {
        for id in ids {
            self.dir_edges[id.0].set_visited(visited);
        }
    }

    /// Sets the `marked` flag on the directed edges yielded by `ids`.
    pub fn set_dir_edges_marked_iter(
        &mut self,
        ids: impl IntoIterator<Item = DirEdgeId>,
        marked: bool,
    ) {
        for id in ids {
            self.dir_edges[id.0].set_marked(marked);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::constants::MATH_PI;

    #[test]
    fn graph_component_flags_and_batch_helpers() {
        let mut c = GraphComponent::new();
        assert!(!c.is_marked());
        assert!(!c.is_visited());
        c.set_marked(true);
        c.set_visited(true);
        assert!(c.is_marked());
        assert!(c.is_visited());

        let mut comps = [GraphComponent::new(), GraphComponent::new()];
        GraphComponent::set_visited_all(comps.iter_mut(), true);
        GraphComponent::set_marked_all(comps.iter_mut(), true);
        assert!(comps.iter().all(|x| x.is_visited() && x.is_marked()));
        GraphComponent::set_visited_all(comps.iter_mut(), false);
        assert!(comps.iter().all(|x| !x.is_visited() && x.is_marked()));
    }

    #[test]
    fn node_map_lexicographic_order_and_crud() {
        let mut map = NodeMap::new();
        assert!(map.is_empty());

        let p0 = CoordinateXY::new(2.0, 1.0);
        let p1 = CoordinateXY::new(0.0, 5.0);
        let p2 = CoordinateXY::new(0.0, 1.0);
        let p3 = CoordinateXY::new(-1.0, 0.0);

        assert_eq!(map.add(p0, NodeId::new(0)), None);
        assert_eq!(map.add(p1, NodeId::new(1)), None);
        assert_eq!(map.add(p2, NodeId::new(2)), None);
        assert_eq!(map.add(p3, NodeId::new(3)), None);
        assert_eq!(map.len(), 4);

        // Ascending (x, y) order: (-1,0), (0,1), (0,5), (2,1)
        assert_eq!(
            map.nodes(),
            vec![
                NodeId::new(3),
                NodeId::new(2),
                NodeId::new(1),
                NodeId::new(0)
            ]
        );

        // Replacing an existing entry returns the previous NodeId
        assert_eq!(map.add(p2, NodeId::new(99)), Some(NodeId::new(2)));
        assert_eq!(map.find(&p2), Some(NodeId::new(99)));

        // -0.0 and +0.0 map to the same key
        let neg_zero = CoordinateXY::new(-0.0, 1.0);
        assert_eq!(map.find(&neg_zero), Some(NodeId::new(99)));

        assert_eq!(map.remove(&p2), Some(NodeId::new(99)));
        assert_eq!(map.find(&p2), None);
        assert_eq!(map.len(), 3);
    }

    #[test]
    fn directed_edge_quadrants_angles_and_star_ccw_sorting() {
        let mut g: PlanarGraph = PlanarGraph::new();
        let origin = g.add_node(CoordinateXY::new(0.0, 0.0));

        // Add spokes in scrambled order covering all 4 quadrants + axes
        let targets = [
            ("SE_1", CoordinateXY::new(1.0, -2.0)),  // ~ -63.4 deg
            ("NW_1", CoordinateXY::new(-1.0, 1.0)),  // 135 deg
            ("E", CoordinateXY::new(1.0, 0.0)),      // 0 deg
            ("SW_1", CoordinateXY::new(-1.0, -1.0)), // 225 deg
            ("NE_2", CoordinateXY::new(1.0, 2.0)),   // ~ 63.4 deg
            ("N", CoordinateXY::new(0.0, 1.0)),      // 90 deg
            ("W", CoordinateXY::new(-1.0, 0.0)),     // 180 deg
            ("S", CoordinateXY::new(0.0, -1.0)),     // 270 deg
            ("NE_1", CoordinateXY::new(2.0, 1.0)),   // ~ 26.6 deg
            ("SE_2", CoordinateXY::new(2.0, -1.0)),  // ~ -26.6 deg
        ];

        let mut name_by_de = BTreeMap::new();
        for (name, pt) in targets {
            let n = g.add_node(pt);
            let e = g
                .add_edge(origin, n, pt, CoordinateXY::new(0.0, 0.0))
                .unwrap();
            let de0 = g.edge_dir_edge(e, 0).unwrap();
            name_by_de.insert(de0, name);
        }

        // Before sorting, immutable query still returns sorted CCW order via Cow::Owned
        let sorted_cow = g.node_out_edges(origin);
        assert!(matches!(sorted_cow, Cow::Owned(_)));
        let names_cow: Vec<&str> = sorted_cow.iter().map(|de| name_by_de[de]).collect();
        let expected = vec![
            "E", "NE_1", "NE_2", "N", "NW_1", "W", "SW_1", "S", "SE_1", "SE_2",
        ];
        assert_eq!(names_cow, expected);

        // Sort in place, then immutable query borrows without allocating
        g.sort_node_edges(origin);
        let sorted_borrowed = g.node_out_edges(origin);
        assert!(matches!(sorted_borrowed, Cow::Borrowed(_)));
        let names_borrowed: Vec<&str> = sorted_borrowed.iter().map(|de| name_by_de[de]).collect();
        assert_eq!(names_borrowed, expected);

        // Verify next_dir_edge wraps around CCW
        let first = sorted_borrowed[0];
        let last = *sorted_borrowed.last().unwrap();
        assert_eq!(g.next_dir_edge(first), Some(sorted_borrowed[1]));
        assert_eq!(g.next_dir_edge(last), Some(first));

        // Verify wrapped_index handles negative and out-of-range indices
        let star = g.node(origin).out_edges();
        assert_eq!(star.wrapped_index(-1), Some(9));
        assert_eq!(star.wrapped_index(-11), Some(9));
        assert_eq!(star.wrapped_index(10), Some(0));
        assert_eq!(star.wrapped_index(13), Some(3));

        // Verify angle and quadrant of E and W
        assert_eq!(g.dir_edge(first).quadrant(), Quadrant::NE);
        assert!((g.dir_edge(first).angle() - 0.0).abs() < 1e-15);
        let west = sorted_borrowed[5];
        assert_eq!(g.dir_edge(west).quadrant(), Quadrant::NW);
        assert!((g.dir_edge(west).angle() - MATH_PI).abs() < 1e-15);
    }

    #[test]
    fn directed_edge_rejects_zero_length_direction_atomically() {
        let mut g: PlanarGraph = PlanarGraph::new();
        let a = g.add_node(CoordinateXY::new(1.0, 2.0));
        let b = g.add_node(CoordinateXY::new(3.0, 4.0));

        // dir_pt0 == a.coord -> error, graph unchanged
        assert!(g
            .add_edge(
                a,
                b,
                CoordinateXY::new(1.0, 2.0),
                CoordinateXY::new(1.0, 2.0)
            )
            .is_err());
        assert_eq!(g.num_edges(), 0);
        assert_eq!(g.num_dir_edges(), 0);
        assert_eq!(g.node(a).degree(), 0);
        assert_eq!(g.node(b).degree(), 0);

        // dir_pt1 == b.coord -> error, graph unchanged
        assert!(g
            .add_edge(
                a,
                b,
                CoordinateXY::new(3.0, 4.0),
                CoordinateXY::new(3.0, 4.0)
            )
            .is_err());
        assert_eq!(g.num_edges(), 0);
        assert_eq!(g.num_dir_edges(), 0);
        assert_eq!(g.node(a).degree(), 0);
        assert_eq!(g.node(b).degree(), 0);
    }

    #[test]
    fn edge_queries_edges_between_and_removal_semantics() {
        let mut g: PlanarGraph<&str, i32, &str> = PlanarGraph::new();
        let n0 = g.add_node_with_data(CoordinateXY::new(0.0, 0.0), "A");
        let n1 = g.add_node_with_data(CoordinateXY::new(10.0, 0.0), "B");
        let n2 = g.add_node_with_data(CoordinateXY::new(5.0, 5.0), "C");

        // Two parallel edges between A and B, plus one edge A-C and one self-loop at C
        let e_ab1 = g
            .add_edge_with_data(
                n0,
                n1,
                CoordinateXY::new(5.0, 1.0),
                CoordinateXY::new(5.0, 1.0),
                "ab1",
                1,
                -1,
            )
            .unwrap();
        let e_ab2 = g
            .add_edge_with_data(
                n0,
                n1,
                CoordinateXY::new(5.0, -1.0),
                CoordinateXY::new(5.0, -1.0),
                "ab2",
                2,
                -2,
            )
            .unwrap();
        let e_ac = g
            .add_edge_with_data(
                n0,
                n2,
                CoordinateXY::new(5.0, 5.0),
                CoordinateXY::new(0.0, 0.0),
                "ac",
                3,
                -3,
            )
            .unwrap();
        let e_cc = g
            .add_edge_with_data(
                n2,
                n2,
                CoordinateXY::new(6.0, 6.0),
                CoordinateXY::new(4.0, 6.0),
                "loop",
                4,
                -4,
            )
            .unwrap();

        assert_eq!(g.edges_between(n0, n1), vec![e_ab1, e_ab2]);
        assert_eq!(g.edges_between(n0, n2), vec![e_ac]);
        assert_eq!(g.edges_between(n1, n2), Vec::<EdgeId>::new());

        assert_eq!(g.edge_opposite_node(e_ac, n0), Some(n2));
        assert_eq!(g.edge_opposite_node(e_ac, n2), Some(n0));
        assert_eq!(g.edge_opposite_node(e_ac, n1), None);

        let de_ac0 = g.edge_dir_edge_from_node(e_ac, n0).unwrap();
        let de_ac1 = g.edge_dir_edge_from_node(e_ac, n2).unwrap();
        assert_eq!(g.dir_edge(de_ac0).sym(), Some(de_ac1));
        assert_eq!(g.dir_edge(de_ac1).sym(), Some(de_ac0));
        assert_eq!(g.edge_dir_edge_from_node(e_ac, n1), None);
        assert_eq!(*g.edge(e_ac).data(), "ac");
        assert_eq!(*g.dir_edge(de_ac0).data(), 3);
        assert_eq!(*g.node(n0).data(), "A");

        // Degrees: A=3, B=2, C=3 (1 from ac + 2 from self-loop)
        assert_eq!(g.find_nodes_of_degree(3), vec![n0, n2]);
        assert_eq!(g.find_nodes_of_degree(2), vec![n1]);

        // Remove edge e_ab1: nodes A and B stay in graph, degrees decrease
        g.remove_edge(e_ab1);
        assert_eq!(g.num_edges(), 3);
        assert_eq!(g.num_dir_edges(), 6);
        assert_eq!(g.node(n0).degree(), 2);
        assert_eq!(g.node(n1).degree(), 1);
        assert_eq!(g.edges_between(n0, n1), vec![e_ab2]);

        // Remove node C (which has both a normal edge e_ac and a self-loop e_cc)
        g.remove_node(n2);
        assert_eq!(g.find_node(&CoordinateXY::new(5.0, 5.0)), None);
        assert_eq!(g.num_nodes(), 2);
        assert_eq!(g.num_edges(), 1);
        assert_eq!(g.edges(), &[e_ab2]);
        assert_eq!(g.num_dir_edges(), 2);
        assert_eq!(g.node(n0).degree(), 1);
        assert_eq!(g.node(n1).degree(), 1);
        assert_eq!(g.node(n2).degree(), 0);
        let _ = e_cc;
    }

    #[test]
    fn standalone_directed_edges_and_link_edge() {
        let mut g: PlanarGraph = PlanarGraph::new();
        let a = g.get_or_add_node(CoordinateXY::new(0.0, 0.0));
        let b = g.get_or_add_node(CoordinateXY::new(4.0, 0.0));
        assert_eq!(g.get_or_add_node(CoordinateXY::new(0.0, 0.0)), a);

        let de0 = g
            .add_directed_edge(a, b, CoordinateXY::new(4.0, 0.0), true)
            .unwrap();
        let de1 = g
            .add_directed_edge(b, a, CoordinateXY::new(0.0, 0.0), false)
            .unwrap();
        assert_eq!(g.to_edges(&[de0, de1]), vec![None, None]);

        let e = g.link_edge(de0, de1);
        assert_eq!(g.to_edges(&[de0, de1]), vec![Some(e), Some(e)]);
        assert_eq!(g.dir_edge(de0).sym(), Some(de1));
        assert_eq!(g.dir_edge(de1).sym(), Some(de0));
        assert_eq!(g.node(a).degree(), 1);
        assert_eq!(g.node(b).degree(), 1);
        assert_eq!(g.node_index_of_edge(a, e), Some(0));
        assert_eq!(g.node_index_of_dir_edge(a, de0), Some(0));
        assert_eq!(g.node_index_of_dir_edge(a, de1), None);

        // Removing a single directed edge clears sym on its partner
        g.remove_dir_edge(de0);
        assert_eq!(g.dir_edge(de1).sym(), None);
        assert_eq!(g.node(a).degree(), 0);
        assert_eq!(g.node(b).degree(), 1);
        assert_eq!(g.num_dir_edges(), 1);
    }

    #[test]
    fn directed_edge_robust_dd_orientation_and_display() {
        // Two rays in NE quadrant that are nearly collinear (differing by 1e-12 in y at x = 1e8),
        // requiring 106-bit DoubleDouble orientation rather than naive f64 atan2.
        let mut g: PlanarGraph = PlanarGraph::new();
        let o = g.add_node(CoordinateXY::new(0.0, 0.0));
        let p_low = CoordinateXY::new(1e8, 1e8);
        let p_high = CoordinateXY::new(1e8, 1e8 + 1e-7);
        let n_low = g.add_node(p_low);
        let n_high = g.add_node(p_high);

        let e_high = g
            .add_edge(o, n_high, p_high, CoordinateXY::new(0.0, 0.0))
            .unwrap();
        let e_low = g
            .add_edge(o, n_low, p_low, CoordinateXY::new(0.0, 0.0))
            .unwrap();

        let de_high = g.edge_dir_edge(e_high, 0).unwrap();
        let de_low = g.edge_dir_edge(e_low, 0).unwrap();
        assert_eq!(g.dir_edge(de_low).compare_to(g.dir_edge(de_high)), -1);
        assert_eq!(g.dir_edge(de_high).compare_to(g.dir_edge(de_low)), 1);
        assert_eq!(g.dir_edge(de_low).compare_to(g.dir_edge(de_low)), 0);

        // Star sorts de_low before de_high
        let sorted = g.node_out_edges_mut_sorted(o);
        assert_eq!(sorted, &[de_low, de_high]);

        // Removing an element preserves sorted flag and star coordinate
        assert_eq!(
            g.node(o).out_edges().coordinate(&g.dir_edges),
            CoordinateXY::new(0.0, 0.0)
        );
        g.remove_dir_edge(de_low);
        assert!(g.node(o).out_edges().is_sorted());
        g.remove_dir_edge(de_high);
        assert!(g.node(o).out_edges().coordinate(&g.dir_edges).is_null());

        // Display formatting matches GEOS conventions
        g.node_mut(o).set_marked(true);
        g.node_mut(o).set_visited(true);
        let node_str = g.node(o).to_string();
        assert!(node_str.contains("Node 0 0 with degree 0"));
        assert!(node_str.contains("Marked"));
        assert!(node_str.contains("Visited"));

        g.edge_mut(e_low).set_marked(true);
        assert!(g.edge(e_low).to_string().contains("Edge "));
        assert!(g.edge(e_low).to_string().contains("Marked"));
        assert!(g.dir_edge(de_low).print().starts_with("DirectedEdge: "));
    }
}
