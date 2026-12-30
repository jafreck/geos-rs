//! Safe arena-indexed sweep-line and monotone-chain edge-set intersectors matching GEOS 3.15.1:
//! - [`EdgeSetIntersector`] (`include/geos/geomgraph/index/EdgeSetIntersector.h`)
//! - [`MonotoneChainIndexer`] (`include/geos/geomgraph/index/MonotoneChainIndexer.h`, `.cpp`)
//! - [`MonotoneChainEdge`] (`include/geos/geomgraph/index/MonotoneChainEdge.h`, `.cpp`)
//! - [`MonotoneChain`] (`include/geos/geomgraph/index/MonotoneChain.h`)
//! - [`SegmentIntersector`] (`include/geos/geomgraph/index/SegmentIntersector.h`, `.cpp`)
//! - [`SweepLineEvent`] (`include/geos/geomgraph/index/SweepLineEvent.h`, `.cpp`)
//! - [`SweepLineSegment`] (`include/geos/geomgraph/index/SweepLineSegment.h`, `.cpp`)
//! - [`SimpleEdgeSetIntersector`] (`include/geos/geomgraph/index/SimpleEdgeSetIntersector.h`, `.cpp`)
//! - [`SimpleSweepLineIntersector`] (`include/geos/geomgraph/index/SimpleSweepLineIntersector.h`, `.cpp`)
//! - [`SimpleMCSweepLineIntersector`] (`include/geos/geomgraph/index/SimpleMCSweepLineIntersector.h`, `.cpp`)

use std::cmp::Ordering;
use std::fmt;

use crate::algorithm::LineIntersector;
use crate::core::{Coord, Coordinate, CoordinateSequence, Envelope, Quadrant};

use crate::noding::geomgraph::edge::{Edge, EdgeId};

// ============================================================================
// EdgeHandle & EdgeStore
// ============================================================================

/// Safe arena handle identifying an [`Edge`] in either the first (`set = 0`) or
/// second (`set = 1`) edge slice during intersection computation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct EdgeHandle {
    pub set: u8,
    pub id: EdgeId,
}

impl EdgeHandle {
    /// Creates an `EdgeHandle` referencing edge `id` in edge set `set` (`0` or `1`).
    #[inline]
    pub const fn new(set: u8, id: EdgeId) -> Self {
        Self { set, id }
    }
}

/// Safe mutable view over either a single edge slice (self-intersection) or a pair of
/// disjoint edge slices (two-geometry intersection), eliminating raw-pointer aliasing.
pub enum EdgeStore<'a> {
    /// Self-intersection over a single slice of edges (`set = 0`).
    Single(&'a mut [Edge]),
    /// Pairwise intersection between two distinct edge slices (`set = 0` and `set = 1`).
    Pair(&'a mut [Edge], &'a mut [Edge]),
}

impl<'a> EdgeStore<'a> {
    /// Gets an immutable reference to the edge identified by `h`.
    #[inline]
    pub fn get(&self, h: EdgeHandle) -> &Edge {
        match self {
            Self::Single(s) => &s[h.id.0],
            Self::Pair(s0, s1) => {
                if h.set == 0 {
                    &s0[h.id.0]
                } else {
                    &s1[h.id.0]
                }
            }
        }
    }

    /// Gets a mutable reference to the edge identified by `h`.
    #[inline]
    pub fn get_mut(&mut self, h: EdgeHandle) -> &mut Edge {
        match self {
            Self::Single(s) => &mut s[h.id.0],
            Self::Pair(s0, s1) => {
                if h.set == 0 {
                    &mut s0[h.id.0]
                } else {
                    &mut s1[h.id.0]
                }
            }
        }
    }
}

// ============================================================================
// MonotoneChainIndexer
// ============================================================================

/// Partitions a [`CoordinateSequence`] into contiguous quadrant-monotone chains
/// (`geos::geomgraph::index::MonotoneChainIndexer`).
#[derive(Debug, Clone, Copy, Default)]
pub struct MonotoneChainIndexer;

impl MonotoneChainIndexer {
    /// Computes the start/end vertex indices of all monotone chains in `pts`
    /// (including `pts.len() - 1` as the final sentinel).
    pub fn get_chain_start_indices(pts: &CoordinateSequence) -> Vec<usize> {
        let mut start_index_list = Vec::new();
        if pts.len() < 2 {
            return start_index_list;
        }
        let mut start = 0usize;
        start_index_list.push(start);
        while start < pts.len() - 1 {
            let last = Self::find_chain_end(pts, start);
            start_index_list.push(last);
            start = last;
        }
        start_index_list
    }

    fn find_chain_end(pts: &CoordinateSequence, start: usize) -> usize {
        let sz = pts.len();
        let mut safe_start = start;
        // Skip any degenerate zero-length segments cleanly without panicking.
        while safe_start < sz - 1 && pts.get_xy(safe_start) == pts.get_xy(safe_start + 1) {
            safe_start += 1;
        }
        if safe_start >= sz - 1 {
            return sz - 1;
        }

        let chain_quad =
            Quadrant::from_coords(&pts.get_xy(safe_start), &pts.get_xy(safe_start + 1))
                .expect("non-equal consecutive points have a valid quadrant");
        let mut last = safe_start + 1;
        while last < sz {
            let p0 = pts.get_xy(last - 1);
            let p1 = pts.get_xy(last);
            if p0 != p1 {
                let quad = Quadrant::from_coords(&p0, &p1)
                    .expect("non-equal consecutive points have a valid quadrant");
                if quad != chain_quad {
                    break;
                }
            }
            last += 1;
        }
        last - 1
    }
}

// ============================================================================
// MonotoneChainEdge & MonotoneChain
// ============================================================================

/// Monotone-chain partition of an [`Edge`] supporting binary-search overlap intersection
/// (`geos::geomgraph::index::MonotoneChainEdge`).
#[derive(Debug, Clone)]
pub struct MonotoneChainEdge {
    edge: EdgeHandle,
    start_index: Vec<usize>,
}

impl MonotoneChainEdge {
    /// Builds a `MonotoneChainEdge` for `edge` using its coordinates.
    pub fn new(edge: EdgeHandle, pts: &CoordinateSequence) -> Self {
        let start_index = MonotoneChainIndexer::get_chain_start_indices(pts);
        Self { edge, start_index }
    }

    /// Builds a `MonotoneChainEdge` from precomputed `start_index` values.
    #[inline]
    pub const fn from_start_indices(edge: EdgeHandle, start_index: Vec<usize>) -> Self {
        Self { edge, start_index }
    }

    /// Returns the underlying [`EdgeHandle`].
    #[inline]
    pub const fn edge(&self) -> EdgeHandle {
        self.edge
    }

    /// Returns the chain start/end vertex indices (including the final sentinel).
    #[inline]
    pub fn start_indexes(&self) -> &[usize] {
        &self.start_index
    }

    /// Returns the number of monotone chains in this edge.
    #[inline]
    pub fn num_chains(&self) -> usize {
        self.start_index.len().saturating_sub(1)
    }

    /// Returns the minimum X ordinate of chain `chain_index`.
    #[inline]
    pub fn min_x(&self, chain_index: usize, pts: &CoordinateSequence) -> f64 {
        let x1 = pts.get_x(self.start_index[chain_index]);
        let x2 = pts.get_x(self.start_index[chain_index + 1]);
        if x1 < x2 {
            x1
        } else {
            x2
        }
    }

    /// Returns the maximum X ordinate of chain `chain_index`.
    #[inline]
    pub fn max_x(&self, chain_index: usize, pts: &CoordinateSequence) -> f64 {
        let x1 = pts.get_x(self.start_index[chain_index]);
        let x2 = pts.get_x(self.start_index[chain_index + 1]);
        if x1 > x2 {
            x1
        } else {
            x2
        }
    }

    /// Computes all intersections between every chain pair of `self` and `other`.
    pub fn compute_intersects(
        &self,
        other: &Self,
        store: &mut EdgeStore<'_>,
        si: &mut SegmentIntersector<'_>,
    ) {
        let num0 = self.num_chains();
        let num1 = other.num_chains();
        for i in 0..num0 {
            for j in 0..num1 {
                self.compute_intersects_for_chain(i, other, j, store, si);
            }
        }
    }

    /// Computes all intersections between chain `chain_index0` of `self` and `chain_index1` of `other`.
    #[inline]
    pub fn compute_intersects_for_chain(
        &self,
        chain_index0: usize,
        other: &Self,
        chain_index1: usize,
        store: &mut EdgeStore<'_>,
        si: &mut SegmentIntersector<'_>,
    ) {
        self.compute_intersects_subchain(
            self.start_index[chain_index0],
            self.start_index[chain_index0 + 1],
            other,
            other.start_index[chain_index1],
            other.start_index[chain_index1 + 1],
            store,
            si,
        );
    }

    #[allow(clippy::too_many_arguments)]
    fn compute_intersects_subchain(
        &self,
        start0: usize,
        end0: usize,
        other: &Self,
        start1: usize,
        end1: usize,
        store: &mut EdgeStore<'_>,
        si: &mut SegmentIntersector<'_>,
    ) {
        if end0 - start0 == 1 && end1 - start1 == 1 {
            si.add_intersections(store, self.edge, start0, other.edge, start1);
            return;
        }

        if !self.overlaps(start0, end0, other, start1, end1, store) {
            return;
        }

        let mid0 = (start0 + end0) / 2;
        let mid1 = (start1 + end1) / 2;

        if start0 < mid0 {
            if start1 < mid1 {
                self.compute_intersects_subchain(start0, mid0, other, start1, mid1, store, si);
            }
            if mid1 < end1 {
                self.compute_intersects_subchain(start0, mid0, other, mid1, end1, store, si);
            }
        }
        if mid0 < end0 {
            if start1 < mid1 {
                self.compute_intersects_subchain(mid0, end0, other, start1, mid1, store, si);
            }
            if mid1 < end1 {
                self.compute_intersects_subchain(mid0, end0, other, mid1, end1, store, si);
            }
        }
    }

    #[inline]
    fn overlaps(
        &self,
        start0: usize,
        end0: usize,
        other: &Self,
        start1: usize,
        end1: usize,
        store: &EdgeStore<'_>,
    ) -> bool {
        let pts0 = store.get(self.edge).coordinates();
        let pts1 = store.get(other.edge).coordinates();
        Envelope::intersects_bounds(
            &pts0.get_xy(start0),
            &pts0.get_xy(end0),
            &pts1.get_xy(start1),
            &pts1.get_xy(end1),
        )
    }
}

/// Arena-indexed chain entry referencing a single chain of a [`MonotoneChainEdge`]
/// (`geos::geomgraph::index::MonotoneChain`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MonotoneChain {
    pub mce_idx: usize,
    pub chain_index: usize,
}

impl MonotoneChain {
    /// Creates a new `MonotoneChain` handle.
    #[inline]
    pub const fn new(mce_idx: usize, chain_index: usize) -> Self {
        Self {
            mce_idx,
            chain_index,
        }
    }
}

// ============================================================================
// SweepLineSegment & SweepLineEvent
// ============================================================================

/// A single segment entry for [`SimpleSweepLineIntersector`]
/// (`geos::geomgraph::index::SweepLineSegment`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SweepLineSegment {
    pub edge: EdgeHandle,
    pub pt_index: usize,
}

impl SweepLineSegment {
    /// Creates a new `SweepLineSegment`.
    #[inline]
    pub const fn new(edge: EdgeHandle, pt_index: usize) -> Self {
        Self { edge, pt_index }
    }

    /// Returns the minimum X ordinate of this segment.
    #[inline]
    pub fn min_x(&self, pts: &CoordinateSequence) -> f64 {
        let x1 = pts.get_x(self.pt_index);
        let x2 = pts.get_x(self.pt_index + 1);
        if x1 < x2 {
            x1
        } else {
            x2
        }
    }

    /// Returns the maximum X ordinate of this segment.
    #[inline]
    pub fn max_x(&self, pts: &CoordinateSequence) -> f64 {
        let x1 = pts.get_x(self.pt_index);
        let x2 = pts.get_x(self.pt_index + 1);
        if x1 > x2 {
            x1
        } else {
            x2
        }
    }

    /// Computes intersections between `self` and `other` via `si`.
    #[inline]
    pub fn compute_intersections(
        &self,
        other: &Self,
        store: &mut EdgeStore<'_>,
        si: &mut SegmentIntersector<'_>,
    ) {
        si.add_intersections(store, self.edge, self.pt_index, other.edge, other.pt_index);
    }
}

/// Kind of sweep-line event (`INSERT_EVENT = 1`, `DELETE_EVENT = 2`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(u8)]
pub enum SweepLineEventType {
    /// Interval start event (sorted before `Delete` on equal `x_value`).
    Insert = 1,
    /// Interval end event.
    Delete = 2,
}

/// Arena-indexed sweep-line event (`geos::geomgraph::index::SweepLineEvent`).
#[derive(Debug, Clone, Copy)]
pub struct SweepLineEvent {
    /// Optional edge-set group tag for red-blue filtering (`None` compares all edges).
    pub edge_set: Option<usize>,
    /// Index into the intersector's object arena (`MonotoneChain` or `SweepLineSegment`).
    pub obj_idx: usize,
    /// Sweep X coordinate.
    pub x_value: f64,
    /// Index of the paired insert event in `event_store`, or `None` if this is an insert event.
    pub insert_event_idx: Option<usize>,
    /// Sorted position of the paired delete event (populated by `prepare_events`).
    pub delete_event_idx: usize,
}

impl SweepLineEvent {
    /// Creates an insert event at `x_value`.
    #[inline]
    pub const fn new_insert(edge_set: Option<usize>, x_value: f64, obj_idx: usize) -> Self {
        Self {
            edge_set,
            obj_idx,
            x_value,
            insert_event_idx: None,
            delete_event_idx: 0,
        }
    }

    /// Creates a delete event at `x_value` linked to `insert_event_idx`.
    #[inline]
    pub const fn new_delete(
        edge_set: Option<usize>,
        x_value: f64,
        insert_event_idx: usize,
        obj_idx: usize,
    ) -> Self {
        Self {
            edge_set,
            obj_idx,
            x_value,
            insert_event_idx: Some(insert_event_idx),
            delete_event_idx: 0,
        }
    }

    /// Returns `true` if this is an insert event.
    #[inline]
    pub const fn is_insert(&self) -> bool {
        self.insert_event_idx.is_none()
    }

    /// Returns `true` if this is a delete event.
    #[inline]
    pub const fn is_delete(&self) -> bool {
        self.insert_event_idx.is_some()
    }

    /// Returns the [`SweepLineEventType`].
    #[inline]
    pub const fn event_type(&self) -> SweepLineEventType {
        if self.insert_event_idx.is_none() {
            SweepLineEventType::Insert
        } else {
            SweepLineEventType::Delete
        }
    }

    /// Compares two sweep-line events by `(x_value, event_type)` matching `SweepLineEvent::compareTo`.
    #[inline]
    pub fn compare_to(&self, other: &Self) -> Ordering {
        let x1 = if self.x_value == 0.0 {
            0.0
        } else {
            self.x_value
        };
        let x2 = if other.x_value == 0.0 {
            0.0
        } else {
            other.x_value
        };
        match x1.total_cmp(&x2) {
            Ordering::Equal => self.event_type().cmp(&other.event_type()),
            ord => ord,
        }
    }
}

impl fmt::Display for SweepLineEvent {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let kind = if self.is_insert() {
            "INSERT_EVENT"
        } else {
            "DELETE_EVENT"
        };
        write!(
            f,
            "SweepLineEvent: xValue={} deleteEventIndex={} {}",
            self.x_value, self.delete_event_idx, kind
        )
    }
}

// ============================================================================
// SegmentIntersector
// ============================================================================

/// Computes segment intersections between pairs of [`Edge`] segments and records them
/// into each edge's [`crate::noding::geomgraph::EdgeIntersectionList`]
/// (`geos::geomgraph::index::SegmentIntersector`).
pub struct SegmentIntersector<'a> {
    has_intersection: bool,
    has_proper: bool,
    has_proper_interior: bool,
    proper_intersection_point: Option<Coordinate>,
    li: &'a mut LineIntersector,
    include_proper: bool,
    record_isolated: bool,
    num_intersections: usize,
    bdy_nodes: [Vec<Coordinate>; 2],
    /// Count of segment intersection tests performed.
    pub num_tests: usize,
}

impl<'a> SegmentIntersector<'a> {
    /// Returns `true` if `i1` and `i2` are adjacent segment indices (`|i1 - i2| == 1`).
    #[inline]
    pub const fn is_adjacent_segments(i1: usize, i2: usize) -> bool {
        i1.abs_diff(i2) == 1
    }

    /// Creates a new `SegmentIntersector` wrapping `li`.
    pub fn new(li: &'a mut LineIntersector, include_proper: bool, record_isolated: bool) -> Self {
        Self {
            has_intersection: false,
            has_proper: false,
            has_proper_interior: false,
            proper_intersection_point: None,
            li,
            include_proper,
            record_isolated,
            num_intersections: 0,
            bdy_nodes: [Vec::new(), Vec::new()],
            num_tests: 0,
        }
    }

    /// Sets the boundary node coordinates for geometry `0` and geometry `1`.
    pub fn set_boundary_nodes(&mut self, bdy_nodes0: Vec<Coordinate>, bdy_nodes1: Vec<Coordinate>) {
        self.bdy_nodes = [bdy_nodes0, bdy_nodes1];
    }

    /// Returns the last proper intersection point found, if any.
    #[inline]
    pub const fn proper_intersection_point(&self) -> Option<Coordinate> {
        self.proper_intersection_point
    }

    /// Returns `true` if any non-trivial intersection was found.
    #[inline]
    pub const fn has_intersection(&self) -> bool {
        self.has_intersection
    }

    /// Returns `true` if any proper intersection was found.
    #[inline]
    pub const fn has_proper_intersection(&self) -> bool {
        self.has_proper
    }

    /// Returns `true` if any proper intersection was found that is not a boundary node.
    #[inline]
    pub const fn has_proper_interior_intersection(&self) -> bool {
        self.has_proper_interior
    }

    /// Returns the total number of segment pairs that intersected.
    #[inline]
    pub const fn num_intersections(&self) -> usize {
        self.num_intersections
    }

    /// Returns `true` if intersection processing can stop early (always `false` for base class).
    #[inline]
    pub const fn is_done(&self) -> bool {
        false
    }

    /// Tests segments `(e0, seg_index0)` and `(e1, seg_index1)` for intersection and records
    /// intersections on both edges (`SegmentIntersector::addIntersections`).
    pub fn add_intersections(
        &mut self,
        store: &mut EdgeStore<'_>,
        h0: EdgeHandle,
        seg_index0: usize,
        h1: EdgeHandle,
        seg_index1: usize,
    ) {
        if h0 == h1 && seg_index0 == seg_index1 {
            return;
        }
        self.num_tests += 1;

        let (p00, p01, e0_closed, e0_npts) = {
            let e0 = store.get(h0);
            let cl0 = e0.coordinates();
            (
                cl0.get_xyzm(seg_index0),
                cl0.get_xyzm(seg_index0 + 1),
                e0.is_closed(),
                e0.num_points(),
            )
        };
        let (p10, p11) = {
            let e1 = store.get(h1);
            let cl1 = e1.coordinates();
            (cl1.get_xyzm(seg_index1), cl1.get_xyzm(seg_index1 + 1))
        };

        self.li.compute_intersection(&p00, &p01, &p10, &p11);

        if self.li.has_intersection() {
            if self.record_isolated {
                store.get_mut(h0).set_isolated(false);
                store.get_mut(h1).set_isolated(false);
            }
            self.num_intersections += 1;

            if !self.is_trivial_intersection(h0, seg_index0, h1, seg_index1, e0_closed, e0_npts) {
                self.has_intersection = true;
                let is_bdy_pt = self.is_boundary_point();
                let is_non_proper = is_bdy_pt || !self.li.is_proper();
                if self.include_proper || is_non_proper {
                    store.get_mut(h0).add_intersections(self.li, seg_index0, 0);
                    store.get_mut(h1).add_intersections(self.li, seg_index1, 1);
                }
                if self.li.is_proper() {
                    self.proper_intersection_point = Some(self.li.get_intersection(0).to_xyz());
                    self.has_proper = true;
                    if !is_bdy_pt {
                        self.has_proper_interior = true;
                    }
                }
            }
        }
    }

    fn is_trivial_intersection(
        &self,
        h0: EdgeHandle,
        seg_index0: usize,
        h1: EdgeHandle,
        seg_index1: usize,
        e0_closed: bool,
        e0_npts: usize,
    ) -> bool {
        if h0 == h1 && self.li.get_intersection_num() == 1 {
            if Self::is_adjacent_segments(seg_index0, seg_index1) {
                return true;
            }
            if e0_closed {
                // Exact match to GEOS C++ SegmentIntersector::isTrivialIntersection
                let max_seg_index = e0_npts - 1;
                if (seg_index0 == 0 && seg_index1 == max_seg_index)
                    || (seg_index1 == 0 && seg_index0 == max_seg_index)
                {
                    return true;
                }
            }
        }
        false
    }

    fn is_boundary_point(&self) -> bool {
        self.bdy_nodes[0]
            .iter()
            .any(|pt| self.li.is_intersection(pt))
            || self.bdy_nodes[1]
                .iter()
                .any(|pt| self.li.is_intersection(pt))
    }
}

// ============================================================================
// EdgeSetIntersector Trait
// ============================================================================

/// Computes all intersections within one edge set or between two edge sets
/// (`geos::geomgraph::index::EdgeSetIntersector`).
pub trait EdgeSetIntersector {
    /// Computes intersections among the edges identified by `edge_ids` in `edges`.
    ///
    /// When `test_all_segments` is `true`, self-intersections within individual edges are
    /// tested as well.
    fn compute_intersections_self(
        &mut self,
        edges: &mut [Edge],
        edge_ids: &[EdgeId],
        si: &mut SegmentIntersector<'_>,
        test_all_segments: bool,
    );

    /// Computes all mutual intersections between `edge_ids0` (in `edges0`) and `edge_ids1`
    /// (in `edges1`).
    fn compute_intersections_pair(
        &mut self,
        edges0: &mut [Edge],
        edge_ids0: &[EdgeId],
        edges1: &mut [Edge],
        edge_ids1: &[EdgeId],
        si: &mut SegmentIntersector<'_>,
    );
}

// ============================================================================
// SimpleEdgeSetIntersector
// ============================================================================

/// Brute-force all-pairs segment intersector (`geos::geomgraph::index::SimpleEdgeSetIntersector`).
///
/// Intended for testing and verification against faster sweep-line intersectors.
#[derive(Debug, Clone, Default)]
pub struct SimpleEdgeSetIntersector {
    n_overlaps: usize,
}

impl SimpleEdgeSetIntersector {
    /// Creates a new `SimpleEdgeSetIntersector`.
    #[inline]
    pub const fn new() -> Self {
        Self { n_overlaps: 0 }
    }

    /// Returns the number of edge overlaps inspected.
    #[inline]
    pub const fn num_overlaps(&self) -> usize {
        self.n_overlaps
    }

    fn compute_intersects(
        &mut self,
        store: &mut EdgeStore<'_>,
        h0: EdgeHandle,
        h1: EdgeHandle,
        si: &mut SegmentIntersector<'_>,
    ) {
        let npts0 = store.get(h0).num_points();
        let npts1 = store.get(h1).num_points();
        if npts0 < 2 || npts1 < 2 {
            return;
        }
        for i0 in 0..(npts0 - 1) {
            for i1 in 0..(npts1 - 1) {
                si.add_intersections(store, h0, i0, h1, i1);
                self.n_overlaps += 1;
            }
        }
    }
}

impl EdgeSetIntersector for SimpleEdgeSetIntersector {
    fn compute_intersections_self(
        &mut self,
        edges: &mut [Edge],
        edge_ids: &[EdgeId],
        si: &mut SegmentIntersector<'_>,
        test_all_segments: bool,
    ) {
        self.n_overlaps = 0;
        let mut store = EdgeStore::Single(edges);
        for &id0 in edge_ids {
            let h0 = EdgeHandle::new(0, id0);
            for &id1 in edge_ids {
                let h1 = EdgeHandle::new(0, id1);
                if test_all_segments || h0 != h1 {
                    self.compute_intersects(&mut store, h0, h1, si);
                }
            }
        }
    }

    fn compute_intersections_pair(
        &mut self,
        edges0: &mut [Edge],
        edge_ids0: &[EdgeId],
        edges1: &mut [Edge],
        edge_ids1: &[EdgeId],
        si: &mut SegmentIntersector<'_>,
    ) {
        self.n_overlaps = 0;
        let mut store = EdgeStore::Pair(edges0, edges1);
        for &id0 in edge_ids0 {
            let h0 = EdgeHandle::new(0, id0);
            for &id1 in edge_ids1 {
                let h1 = EdgeHandle::new(1, id1);
                self.compute_intersects(&mut store, h0, h1, si);
            }
        }
    }
}

// ============================================================================
// SimpleSweepLineIntersector
// ============================================================================

/// X-axis sweep-line segment intersector (`geos::geomgraph::index::SimpleSweepLineIntersector`).
#[derive(Debug, Clone, Default)]
pub struct SimpleSweepLineIntersector {
    event_store: Vec<SweepLineEvent>,
    events: Vec<usize>,
    segments: Vec<SweepLineSegment>,
    n_overlaps: usize,
}

impl SimpleSweepLineIntersector {
    /// Creates a new `SimpleSweepLineIntersector`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            event_store: Vec::new(),
            events: Vec::new(),
            segments: Vec::new(),
            n_overlaps: 0,
        }
    }

    /// Returns the number of segment overlaps processed in the last run.
    #[inline]
    pub const fn num_overlaps(&self) -> usize {
        self.n_overlaps
    }

    fn reset(&mut self) {
        self.event_store.clear();
        self.events.clear();
        self.segments.clear();
        self.n_overlaps = 0;
    }

    fn add_edge(&mut self, store: &EdgeStore<'_>, handle: EdgeHandle, edge_set: Option<usize>) {
        let pts = store.get(handle).coordinates();
        let n = pts.len().saturating_sub(1);
        for i in 0..n {
            let seg = SweepLineSegment::new(handle, i);
            let min_x = seg.min_x(pts);
            let max_x = seg.max_x(pts);
            let obj_idx = self.segments.len();
            self.segments.push(seg);

            let insert_idx = self.event_store.len();
            self.event_store
                .push(SweepLineEvent::new_insert(edge_set, min_x, obj_idx));
            self.event_store.push(SweepLineEvent::new_delete(
                edge_set, max_x, insert_idx, obj_idx,
            ));
        }
    }

    fn prepare_events(&mut self) {
        self.events.clear();
        self.events.extend(0..self.event_store.len());
        let event_store = &self.event_store;
        self.events
            .sort_unstable_by(|&a, &b| event_store[a].compare_to(&event_store[b]));

        for (pos, &ev_idx) in self.events.iter().enumerate() {
            if let Some(insert_idx) = self.event_store[ev_idx].insert_event_idx {
                self.event_store[insert_idx].delete_event_idx = pos;
            }
        }
    }

    fn run(&mut self, store: &mut EdgeStore<'_>, si: &mut SegmentIntersector<'_>) {
        self.n_overlaps = 0;
        self.prepare_events();
        for i in 0..self.events.len() {
            let ev_idx = self.events[i];
            let ev = self.event_store[ev_idx];
            if ev.is_insert() {
                self.process_overlaps(i, ev.delete_event_idx, ev, store, si);
            }
        }
    }

    fn process_overlaps(
        &mut self,
        start: usize,
        end: usize,
        ev0: SweepLineEvent,
        store: &mut EdgeStore<'_>,
        si: &mut SegmentIntersector<'_>,
    ) {
        let ss0 = self.segments[ev0.obj_idx];
        for i in start..end {
            let ev1 = self.event_store[self.events[i]];
            if ev1.is_insert() {
                let ss1 = self.segments[ev1.obj_idx];
                if ev0.edge_set.is_none() || ev0.edge_set != ev1.edge_set {
                    ss0.compute_intersections(&ss1, store, si);
                    self.n_overlaps += 1;
                }
            }
        }
    }
}

impl EdgeSetIntersector for SimpleSweepLineIntersector {
    fn compute_intersections_self(
        &mut self,
        edges: &mut [Edge],
        edge_ids: &[EdgeId],
        si: &mut SegmentIntersector<'_>,
        test_all_segments: bool,
    ) {
        self.reset();
        let mut store = EdgeStore::Single(edges);
        if test_all_segments {
            for &id in edge_ids {
                self.add_edge(&store, EdgeHandle::new(0, id), None);
            }
        } else {
            for (group, &id) in edge_ids.iter().enumerate() {
                self.add_edge(&store, EdgeHandle::new(0, id), Some(group));
            }
        }
        self.run(&mut store, si);
    }

    fn compute_intersections_pair(
        &mut self,
        edges0: &mut [Edge],
        edge_ids0: &[EdgeId],
        edges1: &mut [Edge],
        edge_ids1: &[EdgeId],
        si: &mut SegmentIntersector<'_>,
    ) {
        self.reset();
        let mut store = EdgeStore::Pair(edges0, edges1);
        for &id in edge_ids0 {
            self.add_edge(&store, EdgeHandle::new(0, id), Some(0));
        }
        for &id in edge_ids1 {
            self.add_edge(&store, EdgeHandle::new(1, id), Some(1));
        }
        self.run(&mut store, si);
    }
}

// ============================================================================
// SimpleMCSweepLineIntersector
// ============================================================================

/// X-axis sweep-line intersector over [`MonotoneChain`]s
/// (`geos::geomgraph::index::SimpleMCSweepLineIntersector`).
///
/// This is the default production intersector used by [`crate::noding::geomgraph::GeometryGraph`].
#[derive(Debug, Clone, Default)]
pub struct SimpleMCSweepLineIntersector {
    event_store: Vec<SweepLineEvent>,
    events: Vec<usize>,
    mces: Vec<MonotoneChainEdge>,
    chains: Vec<MonotoneChain>,
    n_overlaps: usize,
}

impl SimpleMCSweepLineIntersector {
    /// Creates a new `SimpleMCSweepLineIntersector`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            event_store: Vec::new(),
            events: Vec::new(),
            mces: Vec::new(),
            chains: Vec::new(),
            n_overlaps: 0,
        }
    }

    /// Returns the number of chain overlaps processed in the last run.
    #[inline]
    pub const fn num_overlaps(&self) -> usize {
        self.n_overlaps
    }

    fn reset(&mut self) {
        self.event_store.clear();
        self.events.clear();
        self.mces.clear();
        self.chains.clear();
        self.n_overlaps = 0;
    }

    fn add_edge(&mut self, store: &mut EdgeStore<'_>, handle: EdgeHandle, edge_set: Option<usize>) {
        let start_indices = store
            .get_mut(handle)
            .monotone_chain_start_indices()
            .to_vec();
        let mce = MonotoneChainEdge::from_start_indices(handle, start_indices);
        let n = mce.num_chains();
        let mce_idx = self.mces.len();

        let pts = store.get(handle).coordinates();
        for i in 0..n {
            let min_x = mce.min_x(i, pts);
            let max_x = mce.max_x(i, pts);

            let mc_idx = self.chains.len();
            self.chains.push(MonotoneChain::new(mce_idx, i));

            let insert_idx = self.event_store.len();
            self.event_store
                .push(SweepLineEvent::new_insert(edge_set, min_x, mc_idx));
            self.event_store.push(SweepLineEvent::new_delete(
                edge_set, max_x, insert_idx, mc_idx,
            ));
        }

        self.mces.push(mce);
    }

    fn prepare_events(&mut self) {
        self.events.clear();
        self.events.extend(0..self.event_store.len());
        let event_store = &self.event_store;
        self.events
            .sort_unstable_by(|&a, &b| event_store[a].compare_to(&event_store[b]));

        for (pos, &ev_idx) in self.events.iter().enumerate() {
            if let Some(insert_idx) = self.event_store[ev_idx].insert_event_idx {
                self.event_store[insert_idx].delete_event_idx = pos;
            }
        }
    }

    fn run(&mut self, store: &mut EdgeStore<'_>, si: &mut SegmentIntersector<'_>) {
        self.n_overlaps = 0;
        self.prepare_events();
        for i in 0..self.events.len() {
            let ev_idx = self.events[i];
            let ev = self.event_store[ev_idx];
            if ev.is_insert() {
                self.process_overlaps(i, ev.delete_event_idx, ev, store, si);
            }
            if si.is_done() {
                break;
            }
        }
    }

    fn process_overlaps(
        &mut self,
        start: usize,
        end: usize,
        ev0: SweepLineEvent,
        store: &mut EdgeStore<'_>,
        si: &mut SegmentIntersector<'_>,
    ) {
        let mc0 = self.chains[ev0.obj_idx];
        for i in start..end {
            let ev1 = self.event_store[self.events[i]];
            if ev1.is_insert() {
                let mc1 = self.chains[ev1.obj_idx];
                if mc1 == mc0 {
                    continue;
                }
                if ev0.edge_set.is_none() || ev0.edge_set != ev1.edge_set {
                    self.mces[mc0.mce_idx].compute_intersects_for_chain(
                        mc0.chain_index,
                        &self.mces[mc1.mce_idx],
                        mc1.chain_index,
                        store,
                        si,
                    );
                    self.n_overlaps += 1;
                }
            }
        }
    }
}

impl EdgeSetIntersector for SimpleMCSweepLineIntersector {
    fn compute_intersections_self(
        &mut self,
        edges: &mut [Edge],
        edge_ids: &[EdgeId],
        si: &mut SegmentIntersector<'_>,
        test_all_segments: bool,
    ) {
        self.reset();
        let mut store = EdgeStore::Single(edges);
        if test_all_segments {
            for &id in edge_ids {
                self.add_edge(&mut store, EdgeHandle::new(0, id), None);
            }
        } else {
            for (group, &id) in edge_ids.iter().enumerate() {
                self.add_edge(&mut store, EdgeHandle::new(0, id), Some(group));
            }
        }
        self.run(&mut store, si);
    }

    fn compute_intersections_pair(
        &mut self,
        edges0: &mut [Edge],
        edge_ids0: &[EdgeId],
        edges1: &mut [Edge],
        edge_ids1: &[EdgeId],
        si: &mut SegmentIntersector<'_>,
    ) {
        self.reset();
        let mut store = EdgeStore::Pair(edges0, edges1);
        for &id in edge_ids0 {
            self.add_edge(&mut store, EdgeHandle::new(0, id), Some(0));
        }
        for &id in edge_ids1 {
            self.add_edge(&mut store, EdgeHandle::new(1, id), Some(1));
        }
        self.run(&mut store, si);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateXY, Location};
    use crate::noding::geomgraph::label::Label;

    fn make_grid_edges(count: usize) -> (Vec<Edge>, Vec<Edge>) {
        let mut horiz = Vec::with_capacity(count);
        let mut vert = Vec::with_capacity(count);
        for i in 0..count {
            let v = i as f64;
            horiz.push(Edge::from_sequence(
                CoordinateSequence::from_xy(&[
                    CoordinateXY::new(-1.0, v),
                    CoordinateXY::new(count as f64, v),
                ]),
                Label::with_geom_on(0, Location::Interior),
            ));
            vert.push(Edge::from_sequence(
                CoordinateSequence::from_xy(&[
                    CoordinateXY::new(v, -1.0),
                    CoordinateXY::new(v, count as f64),
                ]),
                Label::with_geom_on(1, Location::Interior),
            ));
        }
        (horiz, vert)
    }

    #[test]
    fn all_three_edge_set_intersectors_agree_on_grid_and_self_intersections() {
        let (h0, v0) = make_grid_edges(8);
        let ids_h: Vec<EdgeId> = (0..h0.len()).map(EdgeId).collect();
        let ids_v: Vec<EdgeId> = (0..v0.len()).map(EdgeId).collect();

        // SimpleEdgeSetIntersector
        let (mut h_simple, mut v_simple) = (h0.clone(), v0.clone());
        let mut li = LineIntersector::new();
        let mut si_simple = SegmentIntersector::new(&mut li, true, true);
        SimpleEdgeSetIntersector::new().compute_intersections_pair(
            &mut h_simple,
            &ids_h,
            &mut v_simple,
            &ids_v,
            &mut si_simple,
        );

        // SimpleSweepLineIntersector
        let (mut h_sw, mut v_sw) = (h0.clone(), v0.clone());
        let mut li2 = LineIntersector::new();
        let mut si_sw = SegmentIntersector::new(&mut li2, true, true);
        SimpleSweepLineIntersector::new()
            .compute_intersections_pair(&mut h_sw, &ids_h, &mut v_sw, &ids_v, &mut si_sw);

        // SimpleMCSweepLineIntersector
        let (mut h_mc, mut v_mc) = (h0, v0);
        let mut li3 = LineIntersector::new();
        let mut si_mc = SegmentIntersector::new(&mut li3, true, true);
        SimpleMCSweepLineIntersector::new()
            .compute_intersections_pair(&mut h_mc, &ids_h, &mut v_mc, &ids_v, &mut si_mc);

        assert!(si_simple.has_proper_interior_intersection());
        assert!(si_sw.has_proper_interior_intersection());
        assert!(si_mc.has_proper_interior_intersection());
        assert_eq!(si_simple.num_intersections(), 64);
        assert_eq!(si_sw.num_intersections(), 64);
        assert_eq!(si_mc.num_intersections(), 64);

        for i in 0..8 {
            assert_eq!(
                h_simple[i].edge_intersection_list_mut().as_sorted_slice(),
                h_sw[i].edge_intersection_list_mut().as_sorted_slice()
            );
            assert_eq!(
                h_simple[i].edge_intersection_list_mut().as_sorted_slice(),
                h_mc[i].edge_intersection_list_mut().as_sorted_slice()
            );
            assert_eq!(
                h_mc[i].edge_intersection_list_mut().as_sorted_slice().len(),
                8
            );
        }

        // Self-intersection of a figure-8 polyline across all three intersectors
        let figure8 = Edge::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(0.0, 10.0),
            ]),
            Label::with_geom_on(0, Location::Interior),
        );
        let self_ids = [EdgeId(0)];
        for kind in 0..3 {
            let mut edges = vec![figure8.clone()];
            let mut li_s = LineIntersector::new();
            let mut si_s = SegmentIntersector::new(&mut li_s, true, false);
            match kind {
                0 => SimpleEdgeSetIntersector::new()
                    .compute_intersections_self(&mut edges, &self_ids, &mut si_s, true),
                1 => SimpleSweepLineIntersector::new()
                    .compute_intersections_self(&mut edges, &self_ids, &mut si_s, true),
                _ => SimpleMCSweepLineIntersector::new()
                    .compute_intersections_self(&mut edges, &self_ids, &mut si_s, true),
            }
            assert!(si_s.has_proper_intersection());
            assert_eq!(
                si_s.proper_intersection_point().map(|c| c.to_xy()),
                Some(CoordinateXY::new(5.0, 5.0))
            );
            let ints = edges[0].edge_intersection_list_mut().as_sorted_slice();
            assert_eq!(ints.len(), 2);
            assert_eq!(ints[0].coord.to_xy(), CoordinateXY::new(5.0, 5.0));
            assert_eq!(ints[1].coord.to_xy(), CoordinateXY::new(5.0, 5.0));
        }
    }
}
