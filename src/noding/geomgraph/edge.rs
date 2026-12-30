//! Safe arena-indexed edges, edge intersections, edge lists, edge ends, directed edges,
//! edge rings, and edge noding validation matching GEOS 3.15.1:
//! - [`EdgeIntersection`] (`include/geos/geomgraph/EdgeIntersection.h`)
//! - [`EdgeIntersectionList`] (`include/geos/geomgraph/EdgeIntersectionList.h`, `.cpp`)
//! - [`Edge`] (`include/geos/geomgraph/Edge.h`, `.cpp`)
//! - [`EdgeList`] (`include/geos/geomgraph/EdgeList.h`, `.cpp`)
//! - [`EdgeEnd`] & [`EdgeEndOrderKey`] (`include/geos/geomgraph/EdgeEnd.h`, `.cpp`)
//! - [`DirectedEdge`] (`include/geos/geomgraph/DirectedEdge.h`, `.cpp`)
//! - [`EdgeRing`] & [`EdgeRingKind`] (`include/geos/geomgraph/EdgeRing.h`, `.cpp`)
//! - [`EdgeNodingValidator`] (`include/geos/geomgraph/EdgeNodingValidator.h`, `.cpp`)

use std::borrow::Cow;
use std::cmp::Ordering;
use std::fmt;
use std::sync::Arc;

use crate::algorithm::{LineIntersector, PointLocation};
use crate::core::fxhash::{fx_hash_map, FxHashMap};
use crate::core::{
    BoundaryNodeRule, Coord, Coordinate, CoordinateSequence, CoordinateXY, Dimension, Envelope,
    GeosError, GeosResult, IntersectionMatrix, Location, Orientation, Position, Quadrant,
};
use crate::geom::{GeometryFactory, LinearRing, Polygon};
use crate::index::chain::{FnOverlapAction, MonotoneChain, MonotoneChainBuilder};
use crate::index::strtree::TemplateSTRtree;

use crate::noding::geomgraph::index::MonotoneChainIndexer;
use crate::noding::geomgraph::label::{Depth, GraphComponent, GraphComponentData, Label};
use crate::noding::geomgraph::node::NodeId;
use crate::noding::geomgraph::planar_graph::PlanarGraph;
use crate::noding::segment_string::OrientedCoordinateArray;

// ============================================================================
// Typed Arena Handles
// ============================================================================

/// Safe arena handle referencing an [`Edge`] inside a [`PlanarGraph`] or [`EdgeList`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct EdgeId(pub usize);

impl EdgeId {
    /// Returns the raw zero-based arena index.
    #[inline]
    pub const fn index(self) -> usize {
        self.0
    }
}

/// Safe arena handle referencing an [`EdgeEnd`] inside a [`PlanarGraph`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct EdgeEndId(pub usize);

impl EdgeEndId {
    /// Returns the raw zero-based arena index.
    #[inline]
    pub const fn index(self) -> usize {
        self.0
    }
}

/// Safe arena handle referencing a [`DirectedEdge`] inside a [`PlanarGraph`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct DirectedEdgeId(pub usize);

impl DirectedEdgeId {
    /// Returns the raw zero-based arena index.
    #[inline]
    pub const fn index(self) -> usize {
        self.0
    }
}

/// Safe arena handle referencing an [`EdgeRing`] inside a ring arena slice.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct EdgeRingId(pub usize);

impl EdgeRingId {
    /// Returns the raw zero-based arena index.
    #[inline]
    pub const fn index(self) -> usize {
        self.0
    }
}

// ============================================================================
// EdgeIntersection
// ============================================================================

/// Represents a point on an [`Edge`] which intersects with another edge
/// (`geos::geomgraph::EdgeIntersection`).
#[derive(Debug, Clone, Copy)]
pub struct EdgeIntersection {
    /// Point of intersection (preserving Z if present).
    pub coord: Coordinate,
    /// Monotonic edge distance of this point along segment `segment_index`.
    pub dist: f64,
    /// Index of the containing line segment in the parent edge.
    pub segment_index: usize,
}

impl EdgeIntersection {
    /// Creates a new `EdgeIntersection`, normalizing `-0.0` distance to `0.0`.
    #[inline]
    pub fn new(coord: Coordinate, segment_index: usize, dist: f64) -> Self {
        let dist = if dist == 0.0 { 0.0 } else { dist };
        Self {
            coord,
            dist,
            segment_index,
        }
    }

    /// Returns `true` if this intersection lies at either endpoint of an edge
    /// whose last vertex index is `max_segment_index`.
    #[inline]
    pub fn is_end_point(&self, max_segment_index: usize) -> bool {
        (self.segment_index == 0 && self.dist == 0.0) || self.segment_index == max_segment_index
    }

    /// Returns the intersection coordinate.
    #[inline]
    pub const fn coordinate(&self) -> &Coordinate {
        &self.coord
    }

    /// Returns the segment index.
    #[inline]
    pub const fn segment_index(&self) -> usize {
        self.segment_index
    }

    /// Returns the edge distance along `segment_index`.
    #[inline]
    pub const fn distance(&self) -> f64 {
        self.dist
    }
}

impl PartialEq for EdgeIntersection {
    /// Equality compares `(segment_index, dist)` only (not `coord`), matching GEOS C++.
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.segment_index == other.segment_index && self.dist == other.dist
    }
}

impl Eq for EdgeIntersection {}

impl PartialOrd for EdgeIntersection {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for EdgeIntersection {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        match self.segment_index.cmp(&other.segment_index) {
            Ordering::Equal => {
                let d1 = if self.dist == 0.0 { 0.0 } else { self.dist };
                let d2 = if other.dist == 0.0 { 0.0 } else { other.dist };
                d1.total_cmp(&d2)
            }
            ord => ord,
        }
    }
}

impl fmt::Display for EdgeIntersection {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{} seg # = {} dist = {}",
            self.coord, self.segment_index, self.dist
        )
    }
}

// ============================================================================
// EdgeIntersectionList
// ============================================================================

/// A list of [`EdgeIntersection`]s along a parent [`Edge`]
/// (`geos::geomgraph::EdgeIntersectionList`).
#[derive(Debug, Clone, Default)]
pub struct EdgeIntersectionList {
    node_map: Vec<EdgeIntersection>,
    sorted: bool,
}

impl EdgeIntersectionList {
    /// Creates an empty `EdgeIntersectionList`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            node_map: Vec::new(),
            sorted: true,
        }
    }

    /// Adds a normalized `(coord, segment_index, dist)` intersection to the list.
    pub fn add(&mut self, coord: Coordinate, segment_index: usize, dist: f64) {
        let ei = EdgeIntersection::new(coord, segment_index, dist);
        if let Some(last) = self.node_map.last() {
            if last.segment_index == ei.segment_index && last.dist == ei.dist {
                return;
            }
            if self.sorted && !(last < &ei) {
                self.sorted = false;
            }
        }
        self.node_map.push(ei);
    }

    /// Ensures the internal vector is sorted and deduplicated in place.
    pub fn sort(&mut self) {
        if !self.sorted {
            self.node_map.sort();
            self.node_map.dedup();
            self.sorted = true;
        }
    }

    /// Returns a sorted, deduplicated slice of intersections (sorting in place if needed).
    #[inline]
    pub fn as_sorted_slice(&mut self) -> &[EdgeIntersection] {
        self.sort();
        &self.node_map
    }

    /// Returns a sorted, deduplicated view of intersections without requiring `&mut self`.
    pub fn sorted_view(&self) -> Cow<'_, [EdgeIntersection]> {
        if self.sorted {
            Cow::Borrowed(&self.node_map)
        } else {
            let mut v = self.node_map.clone();
            v.sort();
            v.dedup();
            Cow::Owned(v)
        }
    }

    /// Returns `true` if no intersections have been recorded.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.node_map.is_empty()
    }

    /// Returns `true` if any recorded intersection has 2D coordinates equal to `pt`.
    pub fn is_intersection(&self, pt: &impl Coord) -> bool {
        self.node_map.iter().any(|ei| ei.coord.equals_2d(pt))
    }

    /// Adds entries for the first and last vertices of `pts` to the intersection list.
    pub fn add_endpoints(&mut self, pts: &CoordinateSequence) {
        if pts.is_empty() {
            return;
        }
        let max_seg_index = pts.len() - 1;
        self.add(pts.get_xyz(0), 0, 0.0);
        self.add(pts.get_xyz(max_seg_index), max_seg_index, 0.0);
    }

    /// Splits the parent edge (`pts`, `label`) at all intersections in this list and
    /// appends the resulting split [`Edge`]s to `edge_list`.
    pub fn add_split_edges(
        &mut self,
        pts: &CoordinateSequence,
        label: Label,
        edge_list: &mut Vec<Edge>,
    ) {
        self.add_endpoints(pts);
        self.sort();

        if self.node_map.len() < 2 {
            return;
        }

        for pair in self.node_map.windows(2) {
            let new_edge = Self::create_split_edge(pts, label, &pair[0], &pair[1]);
            edge_list.push(new_edge);
        }
    }

    /// Creates a single split [`Edge`] between consecutive intersections `ei0` and `ei1`.
    pub fn create_split_edge(
        pts: &CoordinateSequence,
        label: Label,
        ei0: &EdgeIntersection,
        ei1: &EdgeIntersection,
    ) -> Edge {
        let mut npts = 2 + ei1.segment_index - ei0.segment_index;
        let last_seg_start_pt = pts.get_xyz(ei1.segment_index);

        // If the last intersection point is not 2D-equal to its segment start point,
        // include it explicitly.
        let use_int_pt1 = ei1.dist > 0.0 || !ei1.coord.equals_2d(&last_seg_start_pt);
        if !use_int_pt1 {
            npts -= 1;
        }

        let mut vc = if pts.has_m() {
            CoordinateSequence::with_zm_capacity(npts, pts.has_z(), true)
        } else {
            let mut seq = CoordinateSequence::new();
            seq.reserve(npts);
            seq
        };

        vc.push(ei0.coord);
        for i in (ei0.segment_index + 1)..=ei1.segment_index {
            if !use_int_pt1 && ei1.segment_index == i {
                vc.push(ei1.coord);
            } else if pts.has_m() {
                vc.push(pts.get_xyzm(i));
            } else {
                vc.push(pts.get_xyz(i));
            }
        }
        if use_int_pt1 {
            vc.push(ei1.coord);
        }

        Edge::new(Arc::new(vc), label)
    }

    /// Formats the sorted intersection list matching GEOS `EdgeIntersectionList::print`.
    pub fn print(&self) -> String {
        self.to_string()
    }
}

impl fmt::Display for EdgeIntersectionList {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "Intersections:")?;
        for ei in self.sorted_view().iter() {
            writeln!(f, "{ei}")?;
        }
        Ok(())
    }
}

// ============================================================================
// Edge
// ============================================================================

/// The edge component of a topology graph (`geos::geomgraph::Edge`).
#[derive(Debug, Clone)]
pub struct Edge {
    component: GraphComponentData,
    pts: Arc<CoordinateSequence>,
    env: Envelope,
    depth: Depth,
    depth_delta: i32,
    is_isolated: bool,
    ei_list: EdgeIntersectionList,
    mce_start_indices: Option<Vec<usize>>,
}

impl Edge {
    /// Updates an [`IntersectionMatrix`] from an edge's [`Label`], handling both lineal
    /// and areal edges (`Edge::updateIM`).
    pub fn update_im_from_label(lbl: &Label, im: &mut IntersectionMatrix) {
        im.set_at_least_if_valid(
            lbl.get_location(0, Position::On),
            lbl.get_location(1, Position::On),
            Dimension::L,
        );
        if lbl.is_area() {
            im.set_at_least_if_valid(
                lbl.get_location(0, Position::Left),
                lbl.get_location(1, Position::Left),
                Dimension::A,
            );
            im.set_at_least_if_valid(
                lbl.get_location(0, Position::Right),
                lbl.get_location(1, Position::Right),
                Dimension::A,
            );
        }
    }

    /// Constructs a new `Edge` with coordinates `pts` and topological `label`.
    pub fn new(pts: Arc<CoordinateSequence>, label: Label) -> Self {
        debug_assert!(pts.len() > 1, "Edge must have at least 2 points");
        let env = match pts.bounds() {
            Some((min_x, max_x, min_y, max_y)) => Envelope::from_xy(min_x, max_x, min_y, max_y),
            None => Envelope::NULL,
        };
        Self {
            component: GraphComponentData::with_label(label),
            pts,
            env,
            depth: Depth::new(),
            depth_delta: 0,
            is_isolated: true,
            ei_list: EdgeIntersectionList::new(),
            mce_start_indices: None,
        }
    }

    /// Constructs a new `Edge` from an owned [`CoordinateSequence`] and `label`.
    #[inline]
    pub fn from_sequence(pts: CoordinateSequence, label: Label) -> Self {
        Self::new(Arc::new(pts), label)
    }

    /// Constructs a new `Edge` with coordinates `pts` and an empty default [`Label`].
    #[inline]
    pub fn with_coords(pts: Arc<CoordinateSequence>) -> Self {
        Self::new(pts, Label::new())
    }

    /// Returns the number of vertices in this edge.
    #[inline]
    pub fn num_points(&self) -> usize {
        self.pts.len()
    }

    /// Returns the shared [`CoordinateSequence`] backing this edge.
    #[inline]
    pub fn coordinates(&self) -> &Arc<CoordinateSequence> {
        &self.pts
    }

    /// Returns the `i`-th vertex as a [`Coordinate`].
    #[inline]
    pub fn coordinate(&self, i: usize) -> Coordinate {
        self.pts.get_xyz(i)
    }

    /// Returns the `i`-th vertex as a 2D [`CoordinateXY`].
    #[inline]
    pub fn coordinate_xy(&self, i: usize) -> CoordinateXY {
        self.pts.get_xy(i)
    }

    /// Returns the first vertex of this edge.
    #[inline]
    pub fn first_coordinate(&self) -> Coordinate {
        self.pts.get_xyz(0)
    }

    /// Returns the edge's [`Depth`].
    #[inline]
    pub const fn depth(&self) -> &Depth {
        &self.depth
    }

    /// Returns a mutable reference to the edge's [`Depth`].
    #[inline]
    pub fn depth_mut(&mut self) -> &mut Depth {
        &mut self.depth
    }

    /// Returns the depth delta from the right side to the left side of this edge.
    #[inline]
    pub const fn depth_delta(&self) -> i32 {
        self.depth_delta
    }

    /// Sets the depth delta from the right side to the left side of this edge.
    #[inline]
    pub fn set_depth_delta(&mut self, new_depth_delta: i32) {
        self.depth_delta = new_depth_delta;
    }

    /// Returns the maximum vertex index (`num_points() - 1`), matching `Edge::getMaximumSegmentIndex`.
    #[inline]
    pub fn max_segment_index(&self) -> usize {
        self.pts.len() - 1
    }

    /// Returns the [`EdgeIntersectionList`] for this edge.
    #[inline]
    pub const fn edge_intersection_list(&self) -> &EdgeIntersectionList {
        &self.ei_list
    }

    /// Returns a mutable reference to the [`EdgeIntersectionList`] for this edge.
    #[inline]
    pub fn edge_intersection_list_mut(&mut self) -> &mut EdgeIntersectionList {
        &mut self.ei_list
    }

    /// Splits this edge at all recorded intersections and appends the split edges to `edge_list`.
    #[inline]
    pub fn add_split_edges(&mut self, edge_list: &mut Vec<Edge>) {
        let label = self.component.label;
        self.ei_list.add_split_edges(&self.pts, label, edge_list);
    }

    /// Lazily computes and returns the monotone chain start indices for this edge.
    pub fn monotone_chain_start_indices(&mut self) -> &[usize] {
        let pts = &self.pts;
        self.mce_start_indices
            .get_or_insert_with(|| MonotoneChainIndexer::get_chain_start_indices(pts))
    }

    /// Returns `true` if the first and last vertices are 2D-equal.
    #[inline]
    pub fn is_closed(&self) -> bool {
        self.pts.get_xy(0) == self.pts.get_xy(self.pts.len() - 1)
    }

    /// Returns `true` if this is a collapsed area edge (3 vertices with `pts[0] == pts[2]`).
    pub fn is_collapsed(&self) -> bool {
        if !self.component.label.is_area() {
            return false;
        }
        if self.pts.len() != 3 {
            return false;
        }
        self.pts.get_xy(0) == self.pts.get_xy(2)
    }

    /// Creates a 2-vertex line edge representing this collapsed edge (`Edge::getCollapsedEdge`).
    pub fn collapsed_edge(&self) -> Self {
        let mut new_pts = CoordinateSequence::with_dim(2, 0).expect("dim 0 is valid");
        new_pts.set_at(0, self.pts.get_xyz(0));
        new_pts.set_at(1, self.pts.get_xyz(1));
        Self::from_sequence(new_pts, Label::to_line_label(&self.component.label))
    }

    /// Sets whether this edge is isolated.
    #[inline]
    pub fn set_isolated(&mut self, new_is_isolated: bool) {
        self.is_isolated = new_is_isolated;
    }

    /// Adds all intersections recorded in `li` for segment `segment_index` of geometry `geom_index`.
    pub fn add_intersections(
        &mut self,
        li: &LineIntersector,
        segment_index: usize,
        geom_index: usize,
    ) {
        for i in 0..li.get_intersection_num() {
            self.add_intersection(li, segment_index, geom_index, i);
        }
    }

    /// Adds a single intersection `int_index` from `li`, normalizing vertex hits to the
    /// higher segment index (`Edge::addIntersection`).
    pub fn add_intersection(
        &mut self,
        li: &LineIntersector,
        segment_index: usize,
        geom_index: usize,
        int_index: usize,
    ) {
        let int_pt = li.get_intersection(int_index).to_xyz();
        let mut normalized_seg_index = segment_index;
        let mut dist = li.get_edge_distance(geom_index, int_index);

        let next_seg_index = normalized_seg_index + 1;
        let npts = self.pts.len();
        if next_seg_index < npts {
            let next_pt = self.pts.get_xy(next_seg_index);
            if int_pt.equals_2d(&next_pt) {
                normalized_seg_index = next_seg_index;
                dist = 0.0;
            }
        }

        self.ei_list.add(int_pt, normalized_seg_index, dist);
    }

    /// Returns `true` if the coordinate sequences of `self` and `other` are 2D-equal
    /// in the same forward order (`Edge::isPointwiseEqual`).
    pub fn is_pointwise_equal(&self, other: &Self) -> bool {
        let npts = self.pts.len();
        if npts != other.pts.len() {
            return false;
        }
        for i in 0..npts {
            if !self.pts.get_xy(i).equals_2d(&other.pts.get_xy(i)) {
                return false;
            }
        }
        true
    }

    /// Returns `true` if the coordinates of `self` equal the coordinates of `other`
    /// in either forward or reverse order (`Edge::equals`).
    pub fn equals_edge(&self, other: &Self) -> bool {
        let npts1 = self.pts.len();
        let npts2 = other.pts.len();
        if npts1 != npts2 {
            return false;
        }

        let mut is_equal_forward = true;
        let mut is_equal_reverse = true;
        for i in 0..npts1 {
            let i_rev = npts1 - 1 - i;
            let e1pi = self.pts.get_xy(i);
            if !e1pi.equals_2d(&other.pts.get_xy(i)) {
                is_equal_forward = false;
            }
            if !e1pi.equals_2d(&other.pts.get_xy(i_rev)) {
                is_equal_reverse = false;
            }
            if !is_equal_forward && !is_equal_reverse {
                return false;
            }
        }
        true
    }

    /// Returns the cached bounding [`Envelope`] of this edge.
    #[inline]
    pub const fn envelope(&self) -> &Envelope {
        &self.env
    }

    /// Returns a formatted debug string matching GEOS `Edge::print`.
    pub fn print(&self) -> String {
        self.to_string()
    }

    /// Returns a formatted debug string with reversed coordinates matching GEOS `Edge::printReverse`.
    pub fn print_reverse(&self) -> String {
        let mut out = format!(
            "EDGE (rev) label:{} depthDelta:{}:\n  LINESTRING(",
            self.component.label, self.depth_delta
        );
        let npts = self.pts.len();
        for idx in (0..npts).rev() {
            if idx + 1 < npts {
                out.push_str(", ");
            }
            out.push_str(&self.pts.get_xyz(idx).to_string());
        }
        out.push(')');
        out
    }
}

impl GraphComponent for Edge {
    #[inline]
    fn label(&self) -> &Label {
        &self.component.label
    }

    #[inline]
    fn label_mut(&mut self) -> &mut Label {
        &mut self.component.label
    }

    #[inline]
    fn is_in_result(&self) -> bool {
        self.component.is_in_result
    }

    #[inline]
    fn set_in_result(&mut self, is_in_result: bool) {
        self.component.is_in_result = is_in_result;
    }

    #[inline]
    fn is_covered(&self) -> bool {
        self.component.is_covered
    }

    #[inline]
    fn is_covered_set(&self) -> bool {
        self.component.is_covered_set
    }

    #[inline]
    fn set_covered(&mut self, is_covered: bool) {
        self.component.set_covered(is_covered);
    }

    #[inline]
    fn is_visited(&self) -> bool {
        self.component.is_visited
    }

    #[inline]
    fn set_visited(&mut self, is_visited: bool) {
        self.component.is_visited = is_visited;
    }

    #[inline]
    fn is_isolated(&self) -> bool {
        self.is_isolated
    }

    #[inline]
    fn compute_im(&self, im: &mut IntersectionMatrix) {
        Self::update_im_from_label(&self.component.label, im);
    }
}

impl PartialEq for Edge {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.equals_edge(other)
    }
}

impl fmt::Display for Edge {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "edge  LINESTRING{}  {}  {}",
            self.pts, self.component.label, self.depth_delta
        )
    }
}

// ============================================================================
// EdgeList
// ============================================================================

/// Arena-indexed list of [`Edge`]s supporting `O(1)` lookup of equal edges via
/// [`OrientedCoordinateArray`] (`geos::geomgraph::EdgeList`).
#[derive(Debug, Clone, Default)]
pub struct EdgeList {
    edges: Vec<Edge>,
    oca_map: FxHashMap<OrientedCoordinateArray, EdgeId>,
}

impl EdgeList {
    /// Creates an empty `EdgeList`.
    #[inline]
    pub fn new() -> Self {
        Self {
            edges: Vec::new(),
            oca_map: fx_hash_map(),
        }
    }

    /// Inserts an [`Edge`] into the list and indexes it by orientation-independent coordinates.
    pub fn add(&mut self, edge: Edge) -> EdgeId {
        let id = EdgeId(self.edges.len());
        let oca = OrientedCoordinateArray::new(Arc::clone(edge.coordinates()));
        self.edges.push(edge);
        self.oca_map.insert(oca, id);
        id
    }

    /// Inserts all edges from an iterator into the list.
    pub fn add_all(&mut self, edges: impl IntoIterator<Item = Edge>) -> Vec<EdgeId> {
        edges.into_iter().map(|e| self.add(e)).collect()
    }

    /// Returns the underlying slice of edges.
    #[inline]
    pub fn edges(&self) -> &[Edge] {
        &self.edges
    }

    /// Returns a mutable slice of all edges.
    #[inline]
    pub fn edges_mut(&mut self) -> &mut [Edge] {
        &mut self.edges
    }

    /// Consumes the `EdgeList` and returns the owned vector of edges.
    #[inline]
    pub fn into_edges(self) -> Vec<Edge> {
        self.edges
    }

    /// Returns the number of edges stored.
    #[inline]
    pub fn len(&self) -> usize {
        self.edges.len()
    }

    /// Returns `true` if no edges are stored.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.edges.is_empty()
    }

    /// Gets an edge by its [`EdgeId`].
    #[inline]
    pub fn get(&self, id: EdgeId) -> Option<&Edge> {
        self.edges.get(id.0)
    }

    /// Gets a mutable edge by its [`EdgeId`].
    #[inline]
    pub fn get_mut(&mut self, id: EdgeId) -> Option<&mut Edge> {
        self.edges.get_mut(id.0)
    }

    /// Finds an edge equal (forward or reversed) to `edge` in `O(1)` expected time.
    pub fn find_equal_edge(&self, edge: &Edge) -> Option<EdgeId> {
        let oca = OrientedCoordinateArray::new(Arc::clone(edge.coordinates()));
        self.oca_map.get(&oca).copied()
    }

    /// Returns the index of the first edge equal to `edge` (linear scan matching GEOS `findEdgeIndex`).
    pub fn find_edge_index(&self, edge: &Edge) -> Option<usize> {
        self.edges.iter().position(|e| e.equals_edge(edge))
    }

    /// Clears all edges and the lookup map.
    pub fn clear(&mut self) {
        self.edges.clear();
        self.oca_map.clear();
    }

    /// Formats the edge list matching GEOS `EdgeList::print`.
    pub fn print(&self) -> String {
        self.to_string()
    }
}

impl fmt::Display for EdgeList {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "EdgeList: ")?;
        for e in &self.edges {
            writeln!(f, "  {e}")?;
        }
        Ok(())
    }
}

// ============================================================================
// EdgeEnd & EdgeEndOrderKey
// ============================================================================

/// Compact angular ordering key for sorting [`EdgeEnd`]s and [`DirectedEdge`]s in
/// counter-clockwise order around a common node (`EdgeEndLT` / `EdgeEnd::compareDirection`).
#[derive(Debug, Clone, Copy)]
pub struct EdgeEndOrderKey {
    p0: CoordinateXY,
    p1: CoordinateXY,
    quadrant: Quadrant,
}

impl EdgeEndOrderKey {
    /// Creates an `EdgeEndOrderKey` for the directed ray `p0 -> p1`.
    pub fn new(p0: CoordinateXY, p1: CoordinateXY) -> GeosResult<Self> {
        let dx = p1.x - p0.x;
        let dy = p1.y - p0.y;
        let quadrant = Quadrant::from_deltas(dx, dy)?;
        Ok(Self { p0, p1, quadrant })
    }

    /// Compares direction rays returning `-1`, `0`, or `1` (`EdgeEnd::compareDirection`).
    #[inline]
    pub fn compare_direction(&self, other: &Self) -> i32 {
        debug_assert!(self.p0.equals_2d(&other.p0));
        if self.p1.equals_2d(&other.p1) {
            return 0;
        }
        if self.quadrant > other.quadrant {
            return 1;
        }
        if self.quadrant < other.quadrant {
            return -1;
        }
        // Vectors are in the same quadrant: self > other iff self is CCW of other.
        Orientation::index(&other.p0, &other.p1, &self.p1)
    }

    /// Returns the origin coordinate `p0`.
    #[inline]
    pub const fn origin(&self) -> CoordinateXY {
        self.p0
    }

    /// Returns the directed target coordinate `p1`.
    #[inline]
    pub const fn directed_coord(&self) -> CoordinateXY {
        self.p1
    }

    /// Returns the [`Quadrant`] of the ray.
    #[inline]
    pub const fn quadrant(&self) -> Quadrant {
        self.quadrant
    }
}

impl PartialEq for EdgeEndOrderKey {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.compare_direction(other) == 0
    }
}

impl Eq for EdgeEndOrderKey {}

impl PartialOrd for EdgeEndOrderKey {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for EdgeEndOrderKey {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        match self.compare_direction(other) {
            c if c < 0 => Ordering::Less,
            c if c > 0 => Ordering::Greater,
            _ => Ordering::Equal,
        }
    }
}

/// Models the end of an [`Edge`] incident on a `Node` (`geos::geomgraph::EdgeEnd`).
#[derive(Debug, Clone)]
pub struct EdgeEnd {
    edge: Option<EdgeId>,
    label: Label,
    node: Option<NodeId>,
    p0: Coordinate,
    p1: Coordinate,
    dx: f64,
    dy: f64,
    quadrant: Quadrant,
}

impl EdgeEnd {
    /// Constructs a new `EdgeEnd` with parent `edge`, initial segment `(p0, p1)`, and `label`.
    ///
    /// Returns [`GeosError::IllegalArgument`] if `p0` and `p1` have identical 2D coordinates.
    pub fn new(
        edge: Option<EdgeId>,
        p0: Coordinate,
        p1: Coordinate,
        label: Label,
    ) -> GeosResult<Self> {
        let dx = p1.x - p0.x;
        let dy = p1.y - p0.y;
        let quadrant = Quadrant::from_deltas(dx, dy)?;
        Ok(Self {
            edge,
            label,
            node: None,
            p0,
            p1,
            dx,
            dy,
            quadrant,
        })
    }

    /// Constructs a new `EdgeEnd` with an empty default [`Label`].
    #[inline]
    pub fn without_label(edge: Option<EdgeId>, p0: Coordinate, p1: Coordinate) -> GeosResult<Self> {
        Self::new(edge, p0, p1, Label::new())
    }

    /// Returns the parent [`EdgeId`], if any.
    #[inline]
    pub const fn edge(&self) -> Option<EdgeId> {
        self.edge
    }

    /// Returns a reference to the [`Label`].
    #[inline]
    pub const fn label(&self) -> &Label {
        &self.label
    }

    /// Returns a mutable reference to the [`Label`].
    #[inline]
    pub fn label_mut(&mut self) -> &mut Label {
        &mut self.label
    }

    /// Replaces the [`Label`].
    #[inline]
    pub fn set_label(&mut self, label: Label) {
        self.label = label;
    }

    /// Returns the origin coordinate `p0`.
    #[inline]
    pub const fn coordinate(&self) -> &Coordinate {
        &self.p0
    }

    /// Returns the directed second coordinate `p1`.
    #[inline]
    pub const fn directed_coordinate(&self) -> &Coordinate {
        &self.p1
    }

    /// Returns the [`Quadrant`] of the initial segment.
    #[inline]
    pub const fn quadrant(&self) -> Quadrant {
        self.quadrant
    }

    /// Returns the integer quadrant code (`0..=3`).
    #[inline]
    pub const fn quadrant_code(&self) -> i32 {
        self.quadrant.as_i32()
    }

    /// Returns `dx = p1.x - p0.x`.
    #[inline]
    pub const fn dx(&self) -> f64 {
        self.dx
    }

    /// Returns `dy = p1.y - p0.y`.
    #[inline]
    pub const fn dy(&self) -> f64 {
        self.dy
    }

    /// Sets the originating [`NodeId`].
    #[inline]
    pub fn set_node(&mut self, node: NodeId) {
        self.node = Some(node);
    }

    /// Returns the originating [`NodeId`], if attached to a node.
    #[inline]
    pub const fn node(&self) -> Option<NodeId> {
        self.node
    }

    /// Returns the compact [`EdgeEndOrderKey`] for angular sorting around the node.
    #[inline]
    pub fn order_key(&self) -> EdgeEndOrderKey {
        EdgeEndOrderKey {
            p0: self.p0.to_xy(),
            p1: self.p1.to_xy(),
            quadrant: self.quadrant,
        }
    }

    /// Compares angular direction against `other`, returning `-1`, `0`, or `1`.
    #[inline]
    pub fn compare_direction(&self, other: &Self) -> i32 {
        self.order_key().compare_direction(&other.order_key())
    }

    /// Compares angular direction against `other` as a Rust [`Ordering`].
    #[inline]
    pub fn compare_to(&self, other: &Self) -> Ordering {
        self.order_key().cmp(&other.order_key())
    }

    /// Computes this edge end's label under `boundary_node_rule` (no-op for base `EdgeEnd`).
    #[inline]
    pub fn compute_label(&mut self, _boundary_node_rule: BoundaryNodeRule) {}

    /// Formats this `EdgeEnd` matching GEOS `EdgeEnd::print`.
    pub fn print(&self) -> String {
        self.to_string()
    }
}

impl fmt::Display for EdgeEnd {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "EdgeEnd: {} - {} {}:{}  {}",
            self.p0,
            self.p1,
            self.quadrant.as_i32(),
            self.dy.atan2(self.dx),
            self.label
        )
    }
}

// ============================================================================
// DirectedEdge
// ============================================================================

/// A directed [`EdgeEnd`] with safe arena links to its symmetric partner, next ring edges,
/// owning rings, and side depths (`geos::geomgraph::DirectedEdge`).
#[derive(Debug, Clone)]
pub struct DirectedEdge {
    edge_end: EdgeEnd,
    edge_id: EdgeId,
    is_forward: bool,
    is_in_result: bool,
    is_visited: bool,
    sym: Option<DirectedEdgeId>,
    next: Option<DirectedEdgeId>,
    next_min: Option<DirectedEdgeId>,
    edge_ring: Option<EdgeRingId>,
    min_edge_ring: Option<EdgeRingId>,
    depth: [i32; 3],
}

impl DirectedEdge {
    /// Uninitialized side-depth sentinel matching GEOS C++ (`-999`).
    pub const DEPTH_UNSET: i32 = -999;

    /// Computes the change in depth when crossing from `curr_location` to `next_location`
    /// (`DirectedEdge::depthFactor`).
    #[inline]
    pub const fn depth_factor(curr_location: Location, next_location: Location) -> i32 {
        match (curr_location, next_location) {
            (Location::Exterior, Location::Interior) => 1,
            (Location::Interior, Location::Exterior) => -1,
            _ => 0,
        }
    }

    /// Constructs a new `DirectedEdge` referencing `edge_id` / `edge` in direction `is_forward`.
    pub fn new(edge_id: EdgeId, edge: &Edge, is_forward: bool) -> GeosResult<Self> {
        let npts = edge.num_points();
        if npts < 2 {
            return Err(GeosError::illegal_argument(
                "DirectedEdge requires an Edge with at least 2 points",
            ));
        }

        let (p0, p1) = if is_forward {
            (edge.coordinate(0), edge.coordinate(1))
        } else {
            (edge.coordinate(npts - 1), edge.coordinate(npts - 2))
        };

        let mut label = *edge.label();
        if !is_forward {
            label.flip();
        }

        let edge_end = EdgeEnd::new(Some(edge_id), p0, p1, label)?;
        Ok(Self {
            edge_end,
            edge_id,
            is_forward,
            is_in_result: false,
            is_visited: false,
            sym: None,
            next: None,
            next_min: None,
            edge_ring: None,
            min_edge_ring: None,
            depth: [0, Self::DEPTH_UNSET, Self::DEPTH_UNSET],
        })
    }

    /// Returns the underlying [`EdgeEnd`].
    #[inline]
    pub const fn edge_end(&self) -> &EdgeEnd {
        &self.edge_end
    }

    /// Returns a mutable reference to the underlying [`EdgeEnd`].
    #[inline]
    pub fn edge_end_mut(&mut self) -> &mut EdgeEnd {
        &mut self.edge_end
    }

    /// Returns the parent [`EdgeId`].
    #[inline]
    pub const fn edge(&self) -> EdgeId {
        self.edge_id
    }

    /// Returns `true` if this directed edge follows the parent edge's forward direction.
    #[inline]
    pub const fn is_forward(&self) -> bool {
        self.is_forward
    }

    /// Returns `true` if this directed edge is in the operation result.
    #[inline]
    pub const fn is_in_result(&self) -> bool {
        self.is_in_result
    }

    /// Sets whether this directed edge is in the operation result.
    #[inline]
    pub fn set_in_result(&mut self, v: bool) {
        self.is_in_result = v;
    }

    /// Returns `true` if this directed edge has been visited.
    #[inline]
    pub const fn is_visited(&self) -> bool {
        self.is_visited
    }

    /// Sets the visited flag on this directed edge.
    #[inline]
    pub fn set_visited(&mut self, v: bool) {
        self.is_visited = v;
    }

    /// Returns the containing maximal [`EdgeRingId`], if assigned.
    #[inline]
    pub const fn edge_ring(&self) -> Option<EdgeRingId> {
        self.edge_ring
    }

    /// Sets the containing maximal [`EdgeRingId`].
    #[inline]
    pub fn set_edge_ring(&mut self, er: Option<EdgeRingId>) {
        self.edge_ring = er;
    }

    /// Returns the containing minimal [`EdgeRingId`], if assigned.
    #[inline]
    pub const fn min_edge_ring(&self) -> Option<EdgeRingId> {
        self.min_edge_ring
    }

    /// Sets the containing minimal [`EdgeRingId`].
    #[inline]
    pub fn set_min_edge_ring(&mut self, mer: Option<EdgeRingId>) {
        self.min_edge_ring = mer;
    }

    /// Returns the symmetric opposite [`DirectedEdgeId`], if linked.
    #[inline]
    pub const fn sym(&self) -> Option<DirectedEdgeId> {
        self.sym
    }

    /// Sets the symmetric opposite [`DirectedEdgeId`].
    #[inline]
    pub fn set_sym(&mut self, sym: DirectedEdgeId) {
        self.sym = Some(sym);
    }

    /// Returns the next [`DirectedEdgeId`] in the maximal edge ring.
    #[inline]
    pub const fn next(&self) -> Option<DirectedEdgeId> {
        self.next
    }

    /// Sets the next [`DirectedEdgeId`] in the maximal edge ring.
    #[inline]
    pub fn set_next(&mut self, next: Option<DirectedEdgeId>) {
        self.next = next;
    }

    /// Returns the next [`DirectedEdgeId`] in the minimal edge ring.
    #[inline]
    pub const fn next_min(&self) -> Option<DirectedEdgeId> {
        self.next_min
    }

    /// Sets the next [`DirectedEdgeId`] in the minimal edge ring.
    #[inline]
    pub fn set_next_min(&mut self, next_min: Option<DirectedEdgeId>) {
        self.next_min = next_min;
    }

    /// Returns the [`Label`] oriented for this directed edge.
    #[inline]
    pub const fn label(&self) -> &Label {
        self.edge_end.label()
    }

    /// Returns a mutable reference to the [`Label`].
    #[inline]
    pub fn label_mut(&mut self) -> &mut Label {
        self.edge_end.label_mut()
    }

    /// Returns the originating [`NodeId`], if attached.
    #[inline]
    pub const fn node(&self) -> Option<NodeId> {
        self.edge_end.node()
    }

    /// Sets the originating [`NodeId`].
    #[inline]
    pub fn set_node(&mut self, node: NodeId) {
        self.edge_end.set_node(node);
    }

    /// Returns the origin coordinate `p0`.
    #[inline]
    pub const fn coordinate(&self) -> &Coordinate {
        self.edge_end.coordinate()
    }

    /// Returns the directed coordinate `p1`.
    #[inline]
    pub const fn directed_coordinate(&self) -> &Coordinate {
        self.edge_end.directed_coordinate()
    }

    /// Returns the [`Quadrant`] of this directed edge.
    #[inline]
    pub const fn quadrant(&self) -> Quadrant {
        self.edge_end.quadrant()
    }

    /// Returns `dx = p1.x - p0.x`.
    #[inline]
    pub const fn dx(&self) -> f64 {
        self.edge_end.dx()
    }

    /// Returns `dy = p1.y - p0.y`.
    #[inline]
    pub const fn dy(&self) -> f64 {
        self.edge_end.dy()
    }

    /// Returns the compact [`EdgeEndOrderKey`] for angular sorting around the node.
    #[inline]
    pub fn order_key(&self) -> EdgeEndOrderKey {
        self.edge_end.order_key()
    }

    /// Compares angular direction against `other`, returning `-1`, `0`, or `1`.
    #[inline]
    pub fn compare_direction(&self, other: &Self) -> i32 {
        self.edge_end.compare_direction(&other.edge_end)
    }

    /// Returns the depth assigned to `position`.
    #[inline]
    pub const fn get_depth(&self, position: Position) -> i32 {
        self.depth[position.as_index()]
    }

    /// Sets the depth at `position`, returning [`GeosError::Topology`] if a different
    /// depth was already assigned (`DirectedEdge::setDepth`).
    pub fn set_depth(&mut self, position: Position, new_depth: i32) -> GeosResult<()> {
        let idx = position.as_index();
        if self.depth[idx] != Self::DEPTH_UNSET && self.depth[idx] != new_depth {
            let c = self.coordinate();
            return Err(GeosError::topology_at_xyz(
                "assigned depths do not match",
                c.x,
                c.y,
                c.z,
            ));
        }
        self.depth[idx] = new_depth;
        Ok(())
    }

    /// Returns the oriented depth delta from the right side to the left side using `edge`.
    #[inline]
    pub const fn depth_delta(&self, edge: &Edge) -> i32 {
        let delta = edge.depth_delta();
        if self.is_forward {
            delta
        } else {
            -delta
        }
    }

    /// Sets the depth on `position` and computes/sets the opposite side's depth using
    /// `edge.depth_delta()` (`DirectedEdge::setEdgeDepths`).
    pub fn set_edge_depths(
        &mut self,
        edge: &Edge,
        position: Position,
        new_depth: i32,
    ) -> GeosResult<()> {
        let depth_delta = self.depth_delta(edge);
        let direction_factor = if position == Position::Left { -1 } else { 1 };
        let opposite_pos = position.opposite();
        let opposite_depth = new_depth + depth_delta * direction_factor;
        self.set_depth(position, new_depth)?;
        self.set_depth(opposite_pos, opposite_depth)
    }

    /// Returns `true` if this directed edge represents a line edge (`DirectedEdge::isLineEdge`).
    pub fn is_line_edge(&self) -> bool {
        let lbl = self.label();
        let is_line = lbl.is_line_for(0) || lbl.is_line_for(1);
        let is_ext_if_area0 = !lbl.is_area_for(0) || lbl.all_positions_equal(0, Location::Exterior);
        let is_ext_if_area1 = !lbl.is_area_for(1) || lbl.all_positions_equal(1, Location::Exterior);
        is_line && is_ext_if_area0 && is_ext_if_area1
    }

    /// Returns `true` if this directed edge is an interior area edge for both geometries
    /// (`DirectedEdge::isInteriorAreaEdge`).
    pub fn is_interior_area_edge(&self) -> bool {
        let lbl = self.label();
        for i in 0..2 {
            if !(lbl.is_area_for(i)
                && lbl.get_location(i, Position::Left) == Location::Interior
                && lbl.get_location(i, Position::Right) == Location::Interior)
            {
                return false;
            }
        }
        true
    }

    /// Formats this `DirectedEdge` with depth delta info matching GEOS `DirectedEdge::print`.
    pub fn print(&self, edge: &Edge) -> String {
        let mut s = format!(
            "{} {}/{} ({})",
            self.edge_end,
            self.depth[Position::Left.as_index()],
            self.depth[Position::Right.as_index()],
            self.depth_delta(edge)
        );
        if self.is_in_result {
            s.push_str(" inResult");
        }
        if let Some(er) = self.edge_ring {
            s.push_str(&format!(" EdgeRing: {}", er.0));
        }
        s
    }

    /// Formats the underlying edge oriented in this directed edge's direction.
    pub fn print_edge(&self, edge: &Edge) -> String {
        if self.is_forward {
            edge.print()
        } else {
            edge.print_reverse()
        }
    }
}

// ============================================================================
// EdgeRing
// ============================================================================

/// Selects whether an [`EdgeRing`] traverses maximal (`next` / `edge_ring`) or minimal
/// (`next_min` / `min_edge_ring`) directed-edge ring links.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum EdgeRingKind {
    /// Maximal edge ring (`MaximalEdgeRing`): follows `DirectedEdge::next()` and sets `edge_ring`.
    Maximal,
    /// Minimal edge ring (`MinimalEdgeRing`): follows `DirectedEdge::next_min()` and sets `min_edge_ring`.
    Minimal,
}

/// A ring of [`DirectedEdge`]s forming a polygon shell or hole (`geos::geomgraph::EdgeRing`).
#[derive(Debug, Clone)]
pub struct EdgeRing {
    kind: EdgeRingKind,
    start_de: DirectedEdgeId,
    geometry_factory: GeometryFactory,
    max_node_degree: i32,
    edges: Vec<DirectedEdgeId>,
    pts: CoordinateSequence,
    label: Label,
    ring: Option<LinearRing>,
    is_hole: bool,
    shell: Option<EdgeRingId>,
    holes: Vec<EdgeRingId>,
}

impl EdgeRing {
    /// Creates an unbuilt `EdgeRing` starting at `start_de`.
    pub fn new(
        kind: EdgeRingKind,
        start_de: DirectedEdgeId,
        geometry_factory: GeometryFactory,
    ) -> Self {
        Self {
            kind,
            start_de,
            geometry_factory,
            max_node_degree: -1,
            edges: Vec::new(),
            pts: CoordinateSequence::new(),
            label: Label::with_on(Location::None),
            ring: None,
            is_hole: false,
            shell: None,
            holes: Vec::new(),
        }
    }

    /// Creates an `EdgeRing`, collects its points/edges from `graph`, binds `ring_id` onto
    /// its directed edges, and builds its [`LinearRing`].
    pub fn build(
        ring_id: EdgeRingId,
        kind: EdgeRingKind,
        start_de: DirectedEdgeId,
        geometry_factory: GeometryFactory,
        graph: &mut PlanarGraph,
    ) -> GeosResult<Self> {
        let mut er = Self::new(kind, start_de, geometry_factory);
        er.compute_points(ring_id, start_de, graph)?;
        er.compute_ring()?;
        Ok(er)
    }

    /// Returns the ring traversal kind (`Maximal` or `Minimal`).
    #[inline]
    pub const fn kind(&self) -> EdgeRingKind {
        self.kind
    }

    /// Returns the starting [`DirectedEdgeId`] of this ring.
    #[inline]
    pub const fn start_de(&self) -> DirectedEdgeId {
        self.start_de
    }

    /// Returns `true` if this ring belongs to only one input geometry.
    #[inline]
    pub fn is_isolated(&self) -> bool {
        self.label.geometry_count() == 1
    }

    /// Returns `true` if the computed ring is oriented counter-clockwise (a hole).
    #[inline]
    pub const fn is_hole(&self) -> bool {
        debug_assert!(self.ring.is_some());
        self.is_hole
    }

    /// Returns the computed [`LinearRing`], if [`Self::compute_ring`] has been called.
    #[inline]
    pub const fn linear_ring(&self) -> Option<&LinearRing> {
        self.ring.as_ref()
    }

    /// Returns the face [`Label`] of this ring.
    #[inline]
    pub const fn label(&self) -> &Label {
        &self.label
    }

    /// Returns a mutable reference to the face [`Label`] of this ring.
    #[inline]
    pub fn label_mut(&mut self) -> &mut Label {
        &mut self.label
    }

    /// Returns `true` if this ring is an exterior shell (`shell.is_none()`).
    #[inline]
    pub const fn is_shell(&self) -> bool {
        self.shell.is_none()
    }

    /// Returns the containing shell [`EdgeRingId`], if this ring is a hole.
    #[inline]
    pub const fn shell(&self) -> Option<EdgeRingId> {
        self.shell
    }

    /// Returns the hole [`EdgeRingId`]s assigned to this shell.
    #[inline]
    pub fn holes(&self) -> &[EdgeRingId] {
        &self.holes
    }

    /// Assigns `shell_id` as the shell of `hole_id` and registers `hole_id` in the shell's hole list.
    pub fn set_shell(hole_id: EdgeRingId, shell_id: EdgeRingId, rings: &mut [EdgeRing]) {
        rings[hole_id.0].shell = Some(shell_id);
        rings[shell_id.0].holes.push(hole_id);
    }

    /// Adds a hole [`EdgeRingId`] directly to this shell.
    #[inline]
    pub fn add_hole(&mut self, hole_id: EdgeRingId) {
        self.holes.push(hole_id);
    }

    /// Returns the list of [`DirectedEdgeId`]s forming this ring.
    #[inline]
    pub fn edges(&self) -> &[DirectedEdgeId] {
        &self.edges
    }

    /// Returns the next [`DirectedEdgeId`] in this ring according to [`Self::kind`].
    #[inline]
    pub fn next_de(&self, de: &DirectedEdge) -> Option<DirectedEdgeId> {
        match self.kind {
            EdgeRingKind::Maximal => de.next(),
            EdgeRingKind::Minimal => de.next_min(),
        }
    }

    /// Returns the [`EdgeRingId`] currently assigned to `de` according to [`Self::kind`].
    #[inline]
    pub fn existing_edge_ring(&self, de: &DirectedEdge) -> Option<EdgeRingId> {
        match self.kind {
            EdgeRingKind::Maximal => de.edge_ring(),
            EdgeRingKind::Minimal => de.min_edge_ring(),
        }
    }

    /// Assigns `ring_id` onto `de` according to [`Self::kind`].
    #[inline]
    pub fn assign_edge_ring(&self, de: &mut DirectedEdge, ring_id: EdgeRingId) {
        match self.kind {
            EdgeRingKind::Maximal => de.set_edge_ring(Some(ring_id)),
            EdgeRingKind::Minimal => de.set_min_edge_ring(Some(ring_id)),
        }
    }

    /// Walks the linked directed edges starting from `new_start`, collects vertices and labels,
    /// and binds `ring_id` to each visited directed edge (`EdgeRing::computePoints`).
    pub fn compute_points(
        &mut self,
        ring_id: EdgeRingId,
        new_start: DirectedEdgeId,
        graph: &mut PlanarGraph,
    ) -> GeosResult<()> {
        self.start_de = new_start;
        let mut cur_id = Some(new_start);
        let mut is_first_edge = true;

        loop {
            let de_id = cur_id.ok_or_else(|| {
                GeosError::topology("EdgeRing::computePoints: found null Directed Edge")
            })?;

            let (de_label, edge_id, is_forward, next_id, coord, existing_ring) = {
                let de = graph.directed_edge(de_id).ok_or_else(|| {
                    GeosError::topology("EdgeRing::computePoints: invalid DirectedEdgeId")
                })?;
                (
                    *de.label(),
                    de.edge(),
                    de.is_forward(),
                    self.next_de(de),
                    *de.coordinate(),
                    self.existing_edge_ring(de),
                )
            };

            if existing_ring == Some(ring_id) {
                return Err(GeosError::topology_at_xyz(
                    "Directed Edge visited twice during ring-building",
                    coord.x,
                    coord.y,
                    coord.z,
                ));
            }

            self.edges.push(de_id);
            debug_assert!(de_label.is_area());
            self.merge_label(&de_label);

            let edge = graph
                .edge(edge_id)
                .ok_or_else(|| GeosError::topology("EdgeRing::computePoints: invalid EdgeId"))?;
            self.add_points(edge, is_forward, is_first_edge);
            is_first_edge = false;

            if let Some(de_mut) = graph.directed_edge_mut(de_id) {
                self.assign_edge_ring(de_mut, ring_id);
            }

            cur_id = next_id;
            if cur_id == Some(self.start_de) {
                break;
            }
        }
        Ok(())
    }

    /// Computes the [`LinearRing`] from the collected coordinates and sets `is_hole`
    /// (`EdgeRing::computeRing`).
    pub fn compute_ring(&mut self) -> GeosResult<()> {
        if self.ring.is_some() {
            return Ok(());
        }
        let coords = std::mem::take(&mut self.pts);
        let lr = self.geometry_factory.create_linear_ring(coords)?;
        self.is_hole = Orientation::is_ccw(lr.coordinates_ro());
        self.ring = Some(lr);
        Ok(())
    }

    /// Returns a [`Polygon`] built from this shell ring and its holes (`EdgeRing::toPolygon`).
    pub fn to_polygon(
        &self,
        rings: &[EdgeRing],
        geometry_factory: &GeometryFactory,
    ) -> GeosResult<Polygon> {
        let shell_lr = self.ring.clone().ok_or_else(|| {
            GeosError::illegal_state("EdgeRing::toPolygon called before computeRing")
        })?;
        if self.holes.is_empty() {
            geometry_factory.create_polygon_shell(shell_lr)
        } else {
            let mut hole_lrs = Vec::with_capacity(self.holes.len());
            for &hole_id in &self.holes {
                let hole_lr = rings[hole_id.0]
                    .ring
                    .clone()
                    .ok_or_else(|| GeosError::illegal_state("Hole EdgeRing ring not computed"))?;
                hole_lrs.push(hole_lr);
            }
            geometry_factory.create_polygon(shell_lr, hole_lrs)
        }
    }

    /// Returns the maximum node degree (2 * outgoing ring degree) along this ring,
    /// computing it lazily on first access (`EdgeRing::getMaxNodeDegree`).
    pub fn max_node_degree(&mut self, ring_id: EdgeRingId, graph: &PlanarGraph) -> i32 {
        if self.max_node_degree < 0 {
            self.compute_max_node_degree(ring_id, graph);
        }
        self.max_node_degree
    }

    fn compute_max_node_degree(&mut self, ring_id: EdgeRingId, graph: &PlanarGraph) {
        let mut max_deg = 0i32;
        let mut cur_id = self.start_de;
        while let Some(de) = graph.directed_edge(cur_id) {
            if let Some(node_id) = de.node() {
                if let Some(node) = graph.node_map().get(node_id) {
                    if let Some(des) = node.directed_edges() {
                        let deg =
                            des.outgoing_degree_for_ring(ring_id, graph.directed_edges()) as i32;
                        if deg > max_deg {
                            max_deg = deg;
                        }
                    }
                }
            }
            let Some(next_id) = self.next_de(de) else {
                break;
            };
            cur_id = next_id;
            if cur_id == self.start_de {
                break;
            }
        }
        self.max_node_degree = max_deg * 2;
    }

    /// Marks every parent [`Edge`] around this ring as `is_in_result = true`.
    pub fn set_in_result(&self, graph: &mut PlanarGraph) {
        let mut cur_id = self.start_de;
        while let Some((edge_id, next_id)) =
            graph.directed_edge(cur_id).map(|de| (de.edge(), de.next()))
        {
            if let Some(edge) = graph.edge_mut(edge_id) {
                edge.set_in_result(true);
            }
            let Some(next_id) = next_id else {
                break;
            };
            cur_id = next_id;
            if cur_id == self.start_de {
                break;
            }
        }
    }

    /// Tests whether `p` is contained in this ring (and outside any of its holes).
    pub fn contains_point(&self, p: &impl Coord, rings: &[EdgeRing]) -> bool {
        let Some(ref ring) = self.ring else {
            return false;
        };
        if !ring.envelope_internal().contains_coord(p) {
            return false;
        }
        if !PointLocation::is_in_ring(p, ring.coordinates_ro()) {
            return false;
        }
        for &hole_id in &self.holes {
            if rings[hole_id.0].contains_point(p, rings) {
                return false;
            }
        }
        true
    }

    fn merge_label(&mut self, de_label: &Label) {
        self.merge_label_for_geom(de_label, 0);
        self.merge_label_for_geom(de_label, 1);
    }

    fn merge_label_for_geom(&mut self, de_label: &Label, geom_index: usize) {
        let loc = de_label.get_location(geom_index, Position::Right);
        if loc == Location::None {
            return;
        }
        if self.label.get_on(geom_index) == Location::None {
            self.label.set_on(geom_index, loc);
        }
    }

    fn add_points(&mut self, edge: &Edge, is_forward: bool, is_first_edge: bool) {
        debug_assert!(self.ring.is_none());
        let edge_pts = edge.coordinates();
        let num_edge_pts = edge_pts.len();
        if is_forward {
            if is_first_edge {
                self.pts = (**edge_pts).clone();
            } else {
                for i in 1..num_edge_pts {
                    self.pts.push(edge_pts.get_xyzm(i));
                }
            }
        } else {
            let start_index = if is_first_edge {
                num_edge_pts
            } else {
                num_edge_pts - 1
            };
            for i in (1..=start_index).rev() {
                self.pts.push(edge_pts.get_xyzm(i - 1));
            }
        }
    }
}

// ============================================================================
// EdgeNodingValidator
// ============================================================================

/// Validates that a collection of [`Edge`]s is properly noded (no interior segment
/// intersections and no interior-vertex intersections) using an `STRtree` over
/// monotone chains (`geos::geomgraph::EdgeNodingValidator` / `FastNodingValidator`).
#[derive(Debug, Clone)]
pub struct EdgeNodingValidator<'a> {
    edges: &'a [Edge],
    executed: bool,
    is_valid: bool,
    interior_intersection: Option<Coordinate>,
    int_segments: Vec<Coordinate>,
}

impl<'a> EdgeNodingValidator<'a> {
    /// Checks whether `edges` are validly noded, returning `Err(GeosError::Topology)` if not
    /// (`EdgeNodingValidator::checkValid`).
    pub fn check_valid_edges(edges: &[Edge]) -> GeosResult<()> {
        let mut validator = EdgeNodingValidator::new(edges);
        validator.check_valid()
    }

    /// Creates a new `EdgeNodingValidator` over `edges`.
    #[inline]
    pub const fn new(edges: &'a [Edge]) -> Self {
        Self {
            edges,
            executed: false,
            is_valid: true,
            interior_intersection: None,
            int_segments: Vec::new(),
        }
    }

    /// Returns `true` if `edges` are validly noded.
    pub fn is_valid(&mut self) -> bool {
        self.execute();
        self.is_valid
    }

    /// Validates noding and returns `Err(GeosError::Topology)` on the first non-noded intersection.
    pub fn check_valid(&mut self) -> GeosResult<()> {
        self.execute();
        if !self.is_valid {
            let msg = self.error_message();
            if let Some(pt) = self.interior_intersection {
                return Err(GeosError::topology_at_xyz(msg, pt.x, pt.y, pt.z));
            }
            return Err(GeosError::topology(msg));
        }
        Ok(())
    }

    /// Returns the coordinate of the first detected non-noded intersection, if any.
    #[inline]
    pub const fn interior_intersection(&self) -> Option<Coordinate> {
        self.interior_intersection
    }

    /// Returns a human-readable error message matching GEOS `FastNodingValidator::getErrorMessage`.
    pub fn error_message(&self) -> String {
        if self.is_valid || self.int_segments.len() < 4 {
            return "no intersections found".to_owned();
        }
        format!(
            "found non-noded intersection between LINESTRING ( {} {}, {} {} ) and LINESTRING ( {} {}, {} {} )",
            self.int_segments[0].x,
            self.int_segments[0].y,
            self.int_segments[1].x,
            self.int_segments[1].y,
            self.int_segments[2].x,
            self.int_segments[2].y,
            self.int_segments[3].x,
            self.int_segments[3].y,
        )
    }

    fn execute(&mut self) {
        if self.executed {
            return;
        }
        self.executed = true;
        self.check_interior_intersections();
    }

    fn check_interior_intersections(&mut self) {
        let mut chains: Vec<MonotoneChain<'_, usize>> = Vec::new();
        for (edge_idx, edge) in self.edges.iter().enumerate() {
            let pts = edge.coordinates();
            if pts.len() < 2 {
                continue;
            }
            let edge_chains = MonotoneChainBuilder::get_chains(pts, edge_idx);
            chains.extend(edge_chains);
        }

        if chains.is_empty() {
            self.is_valid = true;
            return;
        }

        let mut tree = TemplateSTRtree::<usize>::with_capacities(10, chains.len())
            .expect("node capacity 10 is valid");
        for (chain_idx, mc) in chains.iter().enumerate() {
            tree.insert(mc.envelope(), chain_idx);
        }
        tree.build();

        let mut li = LineIntersector::new();
        let mut found_pt: Option<Coordinate> = None;
        let mut found_segs: Vec<Coordinate> = Vec::new();

        for (i, mc0) in chains.iter().enumerate() {
            if found_pt.is_some() {
                break;
            }
            let env0 = mc0.envelope();
            let mut candidates = Vec::new();
            tree.query_built(env0, &mut candidates);

            for &j in candidates {
                if j <= i {
                    continue;
                }
                if found_pt.is_some() {
                    break;
                }
                let mc1 = &chains[j];
                let mut action = FnOverlapAction::new(
                    |c0: &MonotoneChain<'_, usize>,
                     seg0: usize,
                     c1: &MonotoneChain<'_, usize>,
                     seg1: usize| {
                        if found_pt.is_some() {
                            return;
                        }
                        let e0_idx = *c0.context();
                        let e1_idx = *c1.context();
                        let is_same_edge = e0_idx == e1_idx;
                        if is_same_edge && seg0 == seg1 {
                            return;
                        }

                        let seq0 = self.edges[e0_idx].coordinates();
                        let seq1 = self.edges[e1_idx].coordinates();
                        let p00 = seq0.get_xyz(seg0);
                        let p01 = seq0.get_xyz(seg0 + 1);
                        let p10 = seq1.get_xyz(seg1);
                        let p11 = seq1.get_xyz(seg1 + 1);

                        let is_end00 = seg0 == 0;
                        let is_end01 = seg0 + 2 == seq0.len();
                        let is_end10 = seg1 == 0;
                        let is_end11 = seg1 + 2 == seq1.len();

                        li.compute_intersection(&p00, &p01, &p10, &p11);
                        let is_interior_int =
                            li.has_intersection() && li.is_interior_intersection();

                        let seg_diff = seg0.abs_diff(seg1);
                        let is_adjacent = is_same_edge && seg_diff <= 1;
                        let is_interior_vertex_int = !is_adjacent
                            && Self::is_interior_vertex_intersection_pair(
                                &p00, &p01, &p10, &p11, is_end00, is_end01, is_end10, is_end11,
                            );

                        if is_interior_int || is_interior_vertex_int {
                            found_segs.push(p00);
                            found_segs.push(p01);
                            found_segs.push(p10);
                            found_segs.push(p11);
                            found_pt = Some(li.get_intersection(0).to_xyz());
                        }
                    },
                );
                mc0.compute_overlaps(mc1, &mut action);
            }
        }

        if found_pt.is_some() {
            self.is_valid = false;
            self.interior_intersection = found_pt;
            self.int_segments = found_segs;
        } else {
            self.is_valid = true;
        }
    }

    #[inline]
    fn is_interior_vertex_intersection(
        p0: &Coordinate,
        p1: &Coordinate,
        is_end0: bool,
        is_end1: bool,
    ) -> bool {
        if is_end0 && is_end1 {
            return false;
        }
        p0.equals_2d(p1)
    }

    #[allow(clippy::too_many_arguments)]
    #[inline]
    fn is_interior_vertex_intersection_pair(
        p00: &Coordinate,
        p01: &Coordinate,
        p10: &Coordinate,
        p11: &Coordinate,
        is_end00: bool,
        is_end01: bool,
        is_end10: bool,
        is_end11: bool,
    ) -> bool {
        Self::is_interior_vertex_intersection(p00, p10, is_end00, is_end10)
            || Self::is_interior_vertex_intersection(p00, p11, is_end00, is_end11)
            || Self::is_interior_vertex_intersection(p01, p10, is_end01, is_end10)
            || Self::is_interior_vertex_intersection(p01, p11, is_end01, is_end11)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn edge_intersections_split_and_edge_list_lookup() {
        let mut e = Edge::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(20.0, 0.0),
            ]),
            Label::with_geom_on(0, Location::Interior),
        );

        let mut li = LineIntersector::new();
        li.compute_intersection(
            &CoordinateXY::new(0.0, 0.0),
            &CoordinateXY::new(10.0, 0.0),
            &CoordinateXY::new(5.0, -5.0),
            &CoordinateXY::new(5.0, 5.0),
        );
        e.add_intersections(&li, 0, 0);

        // Hit exactly at vertex 1 -> normalizes to segment_index = 1, dist = 0.0
        li.compute_intersection(
            &CoordinateXY::new(0.0, 0.0),
            &CoordinateXY::new(10.0, 0.0),
            &CoordinateXY::new(10.0, -5.0),
            &CoordinateXY::new(10.0, 5.0),
        );
        e.add_intersections(&li, 0, 0);

        let mut splits = Vec::new();
        e.add_split_edges(&mut splits);
        assert_eq!(splits.len(), 3);
        assert_eq!(splits[0].coordinate_xy(0), CoordinateXY::new(0.0, 0.0));
        assert_eq!(splits[0].coordinate_xy(1), CoordinateXY::new(5.0, 0.0));
        assert_eq!(splits[1].coordinate_xy(0), CoordinateXY::new(5.0, 0.0));
        assert_eq!(splits[1].coordinate_xy(1), CoordinateXY::new(10.0, 0.0));
        assert_eq!(splits[2].coordinate_xy(0), CoordinateXY::new(10.0, 0.0));
        assert_eq!(splits[2].coordinate_xy(1), CoordinateXY::new(20.0, 0.0));

        // EdgeList finds reversed edge in O(1)
        let mut el = EdgeList::new();
        let id0 = el.add(splits[0].clone());
        let rev_edge = Edge::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]),
            Label::new(),
        );
        assert_eq!(el.find_equal_edge(&rev_edge), Some(id0));
        assert_eq!(el.find_edge_index(&rev_edge), Some(0));
    }

    #[test]
    fn edge_end_ccw_ordering_and_directed_edge_depths() {
        let origin = Coordinate::new(0.0, 0.0);
        let rays = [
            Coordinate::new(1.0, 0.0),   // 0 deg (NE)
            Coordinate::new(1.0, 1.0),   // 45 deg (NE)
            Coordinate::new(0.0, 1.0),   // 90 deg (NE)
            Coordinate::new(-1.0, 1.0),  // 135 deg (NW)
            Coordinate::new(-1.0, 0.0),  // 180 deg (NW)
            Coordinate::new(-1.0, -1.0), // 225 deg (SW)
            Coordinate::new(0.0, -1.0),  // 270 deg (SE)
            Coordinate::new(1.0, -1.0),  // 315 deg (SE)
        ];
        let ends: Vec<EdgeEnd> = rays
            .iter()
            .map(|&p1| EdgeEnd::without_label(None, origin, p1).unwrap())
            .collect();
        for w in ends.windows(2) {
            assert_eq!(w[0].compare_to(&w[1]), Ordering::Less);
            assert_eq!(w[1].compare_to(&w[0]), Ordering::Greater);
        }

        // Degenerate zero-length EdgeEnd returns Err
        assert!(EdgeEnd::without_label(None, origin, origin).is_err());

        // DirectedEdge depth transitions
        let mut edge = Edge::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]),
            Label::with_geom_area(
                0,
                Location::Boundary,
                Location::Exterior,
                Location::Interior,
            ),
        );
        edge.set_depth_delta(1);

        let mut de_fwd = DirectedEdge::new(EdgeId(0), &edge, true).unwrap();
        let de_rev = DirectedEdge::new(EdgeId(0), &edge, false).unwrap();
        assert_eq!(de_fwd.depth_delta(&edge), 1);
        assert_eq!(de_rev.depth_delta(&edge), -1);
        assert_eq!(
            de_rev.label().get_location(0, Position::Left),
            Location::Interior
        );
        assert_eq!(
            de_rev.label().get_location(0, Position::Right),
            Location::Exterior
        );

        de_fwd.set_edge_depths(&edge, Position::Right, 0).unwrap();
        assert_eq!(de_fwd.get_depth(Position::Right), 0);
        assert_eq!(de_fwd.get_depth(Position::Left), 1);
        // Conflicting depth returns Topology error
        assert!(de_fwd.set_depth(Position::Left, 2).is_err());
    }

    #[test]
    fn edge_noding_validator_detects_crossing_and_interior_vertex() {
        // Properly noded segments meeting at endpoints
        let good = vec![
            Edge::from_sequence(
                CoordinateSequence::from_xy(&[
                    CoordinateXY::new(0.0, 0.0),
                    CoordinateXY::new(5.0, 5.0),
                ]),
                Label::new(),
            ),
            Edge::from_sequence(
                CoordinateSequence::from_xy(&[
                    CoordinateXY::new(5.0, 5.0),
                    CoordinateXY::new(10.0, 0.0),
                ]),
                Label::new(),
            ),
            Edge::from_sequence(
                CoordinateSequence::from_xy(&[
                    CoordinateXY::new(5.0, 5.0),
                    CoordinateXY::new(5.0, 10.0),
                ]),
                Label::new(),
            ),
        ];
        assert!(EdgeNodingValidator::check_valid_edges(&good).is_ok());

        // Crossing segments (proper interior intersection)
        let crossing = vec![
            Edge::from_sequence(
                CoordinateSequence::from_xy(&[
                    CoordinateXY::new(0.0, 0.0),
                    CoordinateXY::new(10.0, 10.0),
                ]),
                Label::new(),
            ),
            Edge::from_sequence(
                CoordinateSequence::from_xy(&[
                    CoordinateXY::new(0.0, 10.0),
                    CoordinateXY::new(10.0, 0.0),
                ]),
                Label::new(),
            ),
        ];
        let err = EdgeNodingValidator::check_valid_edges(&crossing).unwrap_err();
        assert!(err.to_string().contains("non-noded intersection"));

        // T-junction at interior vertex (not an endpoint of the first edge)
        let interior_vtx = vec![
            Edge::from_sequence(
                CoordinateSequence::from_xy(&[
                    CoordinateXY::new(0.0, 0.0),
                    CoordinateXY::new(5.0, 0.0),
                    CoordinateXY::new(10.0, 0.0),
                ]),
                Label::new(),
            ),
            Edge::from_sequence(
                CoordinateSequence::from_xy(&[
                    CoordinateXY::new(5.0, 0.0),
                    CoordinateXY::new(5.0, 5.0),
                ]),
                Label::new(),
            ),
        ];
        assert!(EdgeNodingValidator::check_valid_edges(&interior_vtx).is_err());
    }

    #[test]
    fn edge_ring_minimal_rings_from_maximal_ring_with_same_ring_id_zero() {
        // Outer CW shell [0,20]x[0,20] with an inner CCW triangular hole touching at (0,0).
        // `link_result_directed_edges` merges shell + hole into a single MaximalEdgeRing
        // with max_node_degree == 4; `link_minimal_directed_edges` then splits it into
        // two MinimalEdgeRings indexed starting at EdgeRingId(0).
        let mut pg = PlanarGraph::with_directed_edges();
        let area_lbl = Label::with_geom_area(
            0,
            Location::Boundary,
            Location::Exterior,
            Location::Interior,
        );

        let segs = [
            // Outer CW shell
            (CoordinateXY::new(0.0, 0.0), CoordinateXY::new(0.0, 20.0)),
            (CoordinateXY::new(0.0, 20.0), CoordinateXY::new(20.0, 20.0)),
            (CoordinateXY::new(20.0, 20.0), CoordinateXY::new(20.0, 0.0)),
            (CoordinateXY::new(20.0, 0.0), CoordinateXY::new(0.0, 0.0)),
            // Inner CCW hole touching shell at (0,0) (polygon interior on RHS)
            (CoordinateXY::new(0.0, 0.0), CoordinateXY::new(10.0, 5.0)),
            (CoordinateXY::new(10.0, 5.0), CoordinateXY::new(5.0, 10.0)),
            (CoordinateXY::new(5.0, 10.0), CoordinateXY::new(0.0, 0.0)),
        ];
        let edges: Vec<Edge> = segs
            .iter()
            .map(|&(a, b)| Edge::from_sequence(CoordinateSequence::from_xy(&[a, b]), area_lbl))
            .collect();

        pg.add_edges(edges).unwrap();
        for de in pg.directed_edges_mut() {
            if de.is_forward() {
                de.set_in_result(true);
            }
        }
        pg.link_result_directed_edges().unwrap();

        let gf = GeometryFactory::new();
        let max_id = EdgeRingId(0);
        let mut max_ring = EdgeRing::build(
            max_id,
            EdgeRingKind::Maximal,
            DirectedEdgeId(0),
            gf,
            &mut pg,
        )
        .unwrap();
        assert_eq!(max_ring.edges().len(), 7);
        assert_eq!(max_ring.max_node_degree(max_id, &pg), 4);

        // Link minimal directed edges at every node visited by the maximal ring.
        let mut visited_nodes = Vec::new();
        for &de_id in max_ring.edges() {
            if let Some(node_id) = pg.directed_edge(de_id).and_then(DirectedEdge::node) {
                if !visited_nodes.contains(&node_id) {
                    visited_nodes.push(node_id);
                }
            }
        }
        for node_id in visited_nodes {
            let mut des = pg
                .node_map_mut()
                .get_mut(node_id)
                .unwrap()
                .directed_edges_mut()
                .unwrap()
                .clone();
            des.link_minimal_directed_edges(max_id, pg.directed_edges_mut())
                .unwrap();
            *pg.node_map_mut()
                .get_mut(node_id)
                .unwrap()
                .directed_edges_mut()
                .unwrap() = des;
        }

        // Build minimal rings into a 0-indexed Vec (so the first minimal ring reuses EdgeRingId(0)).
        let mut min_rings: Vec<EdgeRing> = Vec::new();
        for &de_id in max_ring.edges() {
            if pg.directed_edge(de_id).unwrap().min_edge_ring().is_none() {
                let min_id = EdgeRingId(min_rings.len());
                let min_ring =
                    EdgeRing::build(min_id, EdgeRingKind::Minimal, de_id, gf, &mut pg).unwrap();
                min_rings.push(min_ring);
            }
        }

        assert_eq!(min_rings.len(), 2);
        // Maximal edge_ring assignments remain intact while min_edge_ring is populated.
        for &de_id in max_ring.edges() {
            let de = pg.directed_edge(de_id).unwrap();
            assert_eq!(de.edge_ring(), Some(max_id));
            assert!(de.min_edge_ring().is_some());
        }

        let shell_idx = min_rings.iter().position(|r| !r.is_hole()).unwrap();
        let hole_idx = min_rings.iter().position(EdgeRing::is_hole).unwrap();
        assert_ne!(shell_idx, hole_idx);
        assert_eq!(min_rings[shell_idx].edges().len(), 4);
        assert_eq!(min_rings[hole_idx].edges().len(), 3);

        EdgeRing::set_shell(EdgeRingId(hole_idx), EdgeRingId(shell_idx), &mut min_rings);
        let poly = min_rings[shell_idx].to_polygon(&min_rings, &gf).unwrap();
        // Shell area 400.0 minus triangle hole area 0.5 * |10*10 - 5*5| = 37.5 -> 362.5.
        assert!((poly.area() - 362.5).abs() < 1e-12);
    }

    #[test]
    fn edge_ring_minimal_malformed_cycle_returns_topology_error() {
        let mut pg = PlanarGraph::with_directed_edges();
        let area_lbl = Label::with_geom_area(
            0,
            Location::Boundary,
            Location::Exterior,
            Location::Interior,
        );
        let segs = [
            (CoordinateXY::new(0.0, 0.0), CoordinateXY::new(0.0, 10.0)),
            (CoordinateXY::new(0.0, 10.0), CoordinateXY::new(10.0, 10.0)),
            (CoordinateXY::new(10.0, 10.0), CoordinateXY::new(10.0, 0.0)),
            (CoordinateXY::new(10.0, 0.0), CoordinateXY::new(0.0, 0.0)),
        ];
        let edges: Vec<Edge> = segs
            .iter()
            .map(|&(a, b)| Edge::from_sequence(CoordinateSequence::from_xy(&[a, b]), area_lbl))
            .collect();

        pg.add_edges(edges).unwrap();
        for de in pg.directed_edges_mut() {
            if de.is_forward() {
                de.set_in_result(true);
            }
        }
        pg.link_result_directed_edges().unwrap();

        let gf = GeometryFactory::new();
        let _max_ring = EdgeRing::build(
            EdgeRingId(0),
            EdgeRingKind::Maximal,
            DirectedEdgeId(0),
            gf,
            &mut pg,
        )
        .unwrap();

        // Create a malformed next_min lasso cycle: de0 -> de2 -> de4 -> de2 (never returns to de0).
        // Forward directed edges occupy even indices 0, 2, 4, 6.
        pg.directed_edge_mut(DirectedEdgeId(0))
            .unwrap()
            .set_next_min(Some(DirectedEdgeId(2)));
        pg.directed_edge_mut(DirectedEdgeId(2))
            .unwrap()
            .set_next_min(Some(DirectedEdgeId(4)));
        pg.directed_edge_mut(DirectedEdgeId(4))
            .unwrap()
            .set_next_min(Some(DirectedEdgeId(2)));

        // Use a minimal ring ID distinct from the maximal EdgeRingId(0) to ensure cycle
        // detection checks min_edge_ring rather than edge_ring.
        let err = EdgeRing::build(
            EdgeRingId(1),
            EdgeRingKind::Minimal,
            DirectedEdgeId(0),
            gf,
            &mut pg,
        )
        .unwrap_err();
        assert!(err
            .to_string()
            .contains("Directed Edge visited twice during ring-building"));
    }
}
