//! Intersection nodes along a segment string (`geos::noding::SegmentNode` and
//! `geos::noding::SegmentNodeList`) matching GEOS 3.15.1
//! (`include/geos/noding/SegmentNode.h`, `src/noding/SegmentNode.cpp`,
//! `include/geos/noding/SegmentNodeList.h`, `src/noding/SegmentNodeList.cpp`).

use std::cmp::Ordering;
use std::fmt;
use std::sync::Arc;

use crate::core::{Coord, CoordinateSequence, CoordinateXYZM, GeosError, GeosResult};

use crate::noding::octant::Octant;
pub use crate::noding::octant::SegmentPointComparator;
use crate::noding::segment_string::{ContextData, NodedSegmentString, SegmentString};

/// Computes the safe octant of segment `index` in `seq`, matching `SegmentString::getSegmentOctant`.
#[inline]
pub(crate) fn segment_octant_of_seq(seq: &CoordinateSequence, index: usize) -> i32 {
    if index >= seq.len().saturating_sub(1) {
        return -1;
    }
    Octant::safe_octant(&seq.get_xy(index), &seq.get_xy(index + 1))
}

/// Represents an intersection point along a [`NodedSegmentString`] (`geos::noding::SegmentNode`).
#[derive(Debug, Clone)]
pub struct SegmentNode {
    /// The point of intersection (own copy, preserving Z/M if present).
    pub coord: CoordinateXYZM,
    /// The index of the containing line segment in the parent edge.
    pub segment_index: usize,
    segment_octant: i32,
    is_interior: bool,
}

impl SegmentNode {
    /// Constructs a `SegmentNode` on the given [`SegmentString`].
    pub fn new(
        ss: &(impl SegmentString + ?Sized),
        coord: impl Coord,
        segment_index: usize,
        segment_octant: i32,
    ) -> Self {
        Self::from_sequence(ss.coordinates(), coord, segment_index, segment_octant)
    }

    /// Constructs a `SegmentNode` referencing `seq` directly.
    pub fn from_sequence(
        seq: &CoordinateSequence,
        coord: impl Coord,
        segment_index: usize,
        segment_octant: i32,
    ) -> Self {
        debug_assert!(
            segment_index < seq.len(),
            "segment_index {segment_index} out of bounds for sequence of length {}",
            seq.len()
        );
        let c = coord.to_xyzm();
        let is_interior = !c.equals_2d(&seq.get_xy(segment_index));
        Self {
            coord: c,
            segment_index,
            segment_octant,
            is_interior,
        }
    }

    /// Returns `true` if this node is internal (not on the first endpoint) of its segment.
    #[inline]
    pub const fn is_interior(&self) -> bool {
        self.is_interior
    }

    /// Returns the octant of the containing segment (`0..=7`, or `-1` if at the terminal vertex).
    #[inline]
    pub const fn segment_octant(&self) -> i32 {
        self.segment_octant
    }

    /// Returns `true` if this node lies at an endpoint of a segment string whose last vertex
    /// index is `max_segment_index`.
    #[inline]
    pub const fn is_end_point(&self, max_segment_index: usize) -> bool {
        if self.segment_index == 0 && !self.is_interior {
            return true;
        }
        if self.segment_index == max_segment_index {
            return true;
        }
        false
    }

    /// Compares this node's position along the parent segment string against `other`.
    ///
    /// Returns:
    /// - `-1` if `self` occurs before `other`
    /// - `0` if `self` is at the same location as `other`
    /// - `1` if `self` occurs after `other`
    pub fn compare_to(&self, other: &Self) -> i32 {
        if self.segment_index < other.segment_index {
            return -1;
        }
        if self.segment_index > other.segment_index {
            return 1;
        }

        if self.coord.equals_2d(&other.coord) {
            return 0;
        }

        // An exterior node is the segment start point, so it always sorts first;
        // this guards against a robustness problem where the octants are not reliable.
        if !self.is_interior {
            return -1;
        }
        if !other.is_interior {
            return 1;
        }

        SegmentPointComparator::compare(self.segment_octant, &self.coord, &other.coord)
    }
}

impl PartialEq for SegmentNode {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.compare_to(other) == 0
    }
}

impl Eq for SegmentNode {}

impl PartialOrd for SegmentNode {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for SegmentNode {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        match self.compare_to(other) {
            ..=-1 => Ordering::Less,
            0 => Ordering::Equal,
            1.. => Ordering::Greater,
        }
    }
}

impl fmt::Display for SegmentNode {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{} seg#={} octant#={}",
            self.coord, self.segment_index, self.segment_octant
        )
    }
}

/// A list of [`SegmentNode`]s present along a [`NodedSegmentString`]
/// (`geos::noding::SegmentNodeList`).
///
/// Stores nodes in a flat `Vec<SegmentNode>` and lazily sorts and deduplicates on
/// iteration/splitting, matching GEOS 3.15.1 without self-referential raw pointers.
#[derive(Debug, Clone)]
pub struct SegmentNodeList {
    node_map: Vec<SegmentNode>,
    ready: bool,
    construct_z: bool,
    construct_m: bool,
    edge_coords: Arc<CoordinateSequence>,
    edge_context: ContextData,
}

impl SegmentNodeList {
    /// Creates a new empty `SegmentNodeList` for the given edge coordinates and context.
    pub fn new(
        edge_coords: Arc<CoordinateSequence>,
        edge_context: ContextData,
        construct_z: bool,
        construct_m: bool,
    ) -> Self {
        Self {
            node_map: Vec::new(),
            ready: false,
            construct_z,
            construct_m,
            edge_coords,
            edge_context,
        }
    }

    /// Returns the shared coordinates of the parent edge.
    #[inline]
    pub fn edge_coordinates(&self) -> &Arc<CoordinateSequence> {
        &self.edge_coords
    }

    /// Returns the context data of the parent edge.
    #[inline]
    pub fn edge_context(&self) -> &ContextData {
        &self.edge_context
    }

    /// Updates the parent edge's coordinate sequence reference.
    #[inline]
    pub(crate) fn set_edge_coords(&mut self, coords: Arc<CoordinateSequence>) {
        self.edge_coords = coords;
    }

    /// Updates the parent edge's context data.
    #[inline]
    pub(crate) fn set_edge_context(&mut self, context: ContextData) {
        self.edge_context = context;
    }

    /// Returns whether constructed split edges store Z ordinates.
    #[inline]
    pub const fn construct_z(&self) -> bool {
        self.construct_z
    }

    /// Returns whether constructed split edges store M ordinates.
    #[inline]
    pub const fn construct_m(&self) -> bool {
        self.construct_m
    }

    /// Sorts and deduplicates accumulated nodes if not already prepared.
    pub fn prepare(&mut self) {
        if !self.ready {
            self.node_map.sort();
            self.node_map.dedup_by(|a, b| a.compare_to(b) == 0);
            self.ready = true;
        }
    }

    /// Adds an intersection node into the list.
    ///
    /// The `segment_index` is expected to be normalized (i.e. already adjusted to the
    /// next vertex index if `int_pt` lies on the segment's end vertex).
    pub fn add(&mut self, int_pt: impl Coord, segment_index: usize) {
        let octant = segment_octant_of_seq(&self.edge_coords, segment_index);
        self.node_map.push(SegmentNode::from_sequence(
            &self.edge_coords,
            int_pt,
            segment_index,
            octant,
        ));
        self.ready = false;
    }

    /// Returns `true` if no nodes have been added.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.node_map.is_empty()
    }

    /// Returns the number of deduplicated nodes in this list (preparing if necessary).
    #[inline]
    pub fn len(&mut self) -> usize {
        self.prepare();
        self.node_map.len()
    }

    /// Returns the number of currently stored nodes without triggering preparation.
    #[inline]
    pub fn raw_len(&self) -> usize {
        self.node_map.len()
    }

    /// Prepares the list and returns the sorted, deduplicated slice of nodes.
    #[inline]
    pub fn nodes(&mut self) -> &[SegmentNode] {
        self.prepare();
        &self.node_map
    }

    /// Prepares the list and returns an iterator over the sorted, deduplicated nodes.
    #[inline]
    pub fn iter(&mut self) -> std::slice::Iter<'_, SegmentNode> {
        self.prepare();
        self.node_map.iter()
    }

    /// Adds entries for the first and last points of the parent edge to the list.
    pub fn add_endpoints(&mut self) {
        let n = self.edge_coords.len();
        if n == 0 {
            return;
        }
        let max_seg_index = n - 1;
        let p0 = self.edge_coords.get_xyzm(0);
        let p1 = self.edge_coords.get_xyzm(max_seg_index);
        self.add(p0, 0);
        self.add(p1, max_seg_index);
    }

    /// Creates new split [`NodedSegmentString`] edges for every interval between consecutive
    /// nodes in this list and appends them to `edge_list`.
    pub fn add_split_edges(&mut self, edge_list: &mut Vec<NodedSegmentString>) {
        if self.edge_coords.is_empty() {
            return;
        }
        // Ensure that the list has entries for the first and last point of the edge
        self.add_endpoints();
        self.add_collapsed_nodes();
        self.prepare();

        if self.node_map.len() < 2 {
            return;
        }

        for i in 1..self.node_map.len() {
            let ei_prev = &self.node_map[i - 1];
            let ei = &self.node_map[i];
            if ei.compare_to(ei_prev) == 0 {
                continue;
            }
            let new_edge = self.create_split_edge(ei_prev, ei);
            edge_list.push(new_edge);
        }
    }

    /// Checks that the first and last points of `split_edges` match the endpoints of the
    /// parent edge (`SegmentNodeList::checkSplitEdgesCorrectness`).
    pub fn check_split_edges_correctness(
        &self,
        split_edges: &[NodedSegmentString],
    ) -> GeosResult<()> {
        if split_edges.is_empty() || self.edge_coords.is_empty() {
            return Ok(());
        }

        let pt0 = split_edges[0].coordinate_xy(0);
        if pt0 != self.edge_coords.get_xy(0) {
            return Err(GeosError::topology(format!(
                "bad split edge start point at {pt0}"
            )));
        }

        let splitn_pts = split_edges[split_edges.len() - 1].coordinates();
        let ptn = splitn_pts.get_xy(splitn_pts.len() - 1);
        if ptn != self.edge_coords.get_xy(self.edge_coords.len() - 1) {
            return Err(GeosError::topology(format!(
                "bad split edge end point at {ptn}"
            )));
        }
        Ok(())
    }

    /// Gets the list of coordinates for the fully noded segment string, including all
    /// original vertices and vertices introduced by nodes in this list, collapsing
    /// consecutive repeated coordinates (`SegmentNodeList::getSplitCoordinates`).
    pub fn get_split_coordinates(&mut self) -> CoordinateSequence {
        let mut coord_list = CoordinateSequence::with_zm(0, self.construct_z, self.construct_m);
        if self.edge_coords.is_empty() {
            return coord_list;
        }

        self.add_endpoints();
        self.prepare();

        if self.node_map.is_empty() {
            return coord_list;
        }

        for i in 0..self.node_map.len() {
            let ei_prev = &self.node_map[if i == 0 { 0 } else { i - 1 }];
            let ei = &self.node_map[i];
            self.add_edge_coordinates(ei_prev, ei, &mut coord_list);
        }

        debug_assert!(!coord_list.has_repeated_points());
        coord_list
    }

    // ------------------------------------------------------------------------
    // Internal helpers
    // ------------------------------------------------------------------------

    fn add_collapsed_nodes(&mut self) {
        let mut collapsed_vertex_indexes = Vec::new();

        self.find_collapses_from_inserted_nodes(&mut collapsed_vertex_indexes);
        self.find_collapses_from_existing_vertices(&mut collapsed_vertex_indexes);

        for vertex_index in collapsed_vertex_indexes {
            let c = self.edge_coords.get_xyzm(vertex_index);
            self.add(c, vertex_index);
        }
    }

    fn find_collapses_from_existing_vertices(&self, collapsed_vertex_indexes: &mut Vec<usize>) {
        let len = self.edge_coords.len();
        if len < 2 {
            return;
        }
        for i in 0..(len - 2) {
            let p0 = self.edge_coords.get_xy(i);
            let p2 = self.edge_coords.get_xy(i + 2);
            if p0.equals_2d(&p2) {
                // Add base of collapse as node
                collapsed_vertex_indexes.push(i + 1);
            }
        }
    }

    fn find_collapses_from_inserted_nodes(&mut self, collapsed_vertex_indexes: &mut Vec<usize>) {
        self.prepare();
        if self.node_map.len() < 2 {
            return;
        }
        for pair in self.node_map.windows(2) {
            if let Some(collapsed_vertex_index) = Self::find_collapse_index(&pair[0], &pair[1]) {
                collapsed_vertex_indexes.push(collapsed_vertex_index);
            }
        }
    }

    fn find_collapse_index(ei0: &SegmentNode, ei1: &SegmentNode) -> Option<usize> {
        debug_assert!(ei1.segment_index >= ei0.segment_index);
        // Only looking for equal nodes
        if !ei0.coord.equals_2d(&ei1.coord) {
            return None;
        }

        let mut num_vertices_between = ei1.segment_index - ei0.segment_index;
        if !ei1.is_interior() {
            num_vertices_between = num_vertices_between.checked_sub(1)?;
        }

        // If there is a single vertex between the two equal nodes, this is a collapse
        if num_vertices_between == 1 {
            return Some(ei0.segment_index + 1);
        }
        None
    }

    fn create_split_edge(&self, ei0: &SegmentNode, ei1: &SegmentNode) -> NodedSegmentString {
        let pts = self.create_split_edge_pts(ei0, ei1);
        NodedSegmentString::new(
            pts,
            self.construct_z,
            self.construct_m,
            self.edge_context.clone(),
        )
    }

    fn create_split_edge_pts(
        &self,
        ei0: &SegmentNode,
        ei1: &SegmentNode,
    ) -> Arc<CoordinateSequence> {
        let two_points = ei1.segment_index == ei0.segment_index;

        // If only two points in split edge they must be the node points
        if two_points {
            let mut pts = CoordinateSequence::with_zm(2, self.construct_z, self.construct_m);
            pts.set_at(0, ei0.coord);
            pts.set_at(1, ei1.coord);
            return Arc::new(pts);
        }

        let last_seg_start_pt = self.edge_coords.get_xy(ei1.segment_index);
        // If the last intersection point is not equal to its segment start pt,
        // add it to the points list as well.
        // The check for point equality is 2D only - Z values are ignored.
        let use_int_pt1 = ei1.is_interior() || !ei1.coord.equals_2d(&last_seg_start_pt);

        let npts = 1 + (ei1.segment_index - ei0.segment_index) + usize::from(use_int_pt1);

        let mut pts =
            CoordinateSequence::with_zm_capacity(npts, self.construct_z, self.construct_m);
        pts.push(ei0.coord);
        pts.append_range(&self.edge_coords, ei0.segment_index + 1, ei1.segment_index);
        if use_int_pt1 {
            pts.push(ei1.coord);
        } else if ei1.coord.equals_2d(&last_seg_start_pt) {
            // Pick up Z/M values from ei1 that weren't present in edge_coords
            if self.construct_z && !self.edge_coords.has_z() && !ei1.coord.z.is_nan() {
                let last = pts.len() - 1;
                pts.set_z(last, ei1.coord.z);
            }
            if self.construct_m && !self.edge_coords.has_m() && !ei1.coord.m.is_nan() {
                let last = pts.len() - 1;
                pts.set_m(last, ei1.coord.m);
            }
        }

        debug_assert_eq!(pts.len(), npts);
        Arc::new(pts)
    }

    fn add_edge_coordinates(
        &self,
        ei0: &SegmentNode,
        ei1: &SegmentNode,
        coord_list: &mut CoordinateSequence,
    ) {
        let pts = self.create_split_edge_pts(ei0, ei1);
        coord_list.append_unique(&pts, false);
    }
}

impl fmt::Display for SegmentNodeList {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "Intersections: ({}):", self.node_map.len())?;
        for ei in &self.node_map {
            writeln!(f, " {ei}")?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;
    use crate::noding::segment_string::{NodablePath, PathString};

    #[test]
    fn segment_node_ordering_and_endpoint_detection() {
        let seq = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(10.0, 10.0),
        ]));

        let n0 = SegmentNode::from_sequence(&seq, CoordinateXY::new(0.0, 0.0), 0, 0);
        let n1 = SegmentNode::from_sequence(&seq, CoordinateXY::new(3.0, 0.0), 0, 0);
        let n2 = SegmentNode::from_sequence(&seq, CoordinateXY::new(7.0, 0.0), 0, 0);
        let n3 = SegmentNode::from_sequence(&seq, CoordinateXY::new(10.0, 0.0), 1, 1);
        let n4 = SegmentNode::from_sequence(&seq, CoordinateXY::new(10.0, 10.0), 2, -1);

        assert!(!n0.is_interior());
        assert!(n0.is_end_point(2));
        assert!(n1.is_interior());
        assert!(!n1.is_end_point(2));
        assert!(!n3.is_interior());
        assert!(!n3.is_end_point(2));
        assert!(n4.is_end_point(2));

        let mut nodes = vec![n4.clone(), n2.clone(), n0.clone(), n3.clone(), n1.clone()];
        nodes.sort();
        assert_eq!(nodes, vec![n0, n1, n2, n3, n4]);
    }

    #[test]
    fn segment_node_list_splits_and_collapsed_nodes() {
        // Line folding back on itself: (0,0) -> (10,0) -> (0,0)
        // Existing vertex collapse should automatically node at vertex 1 (10,0).
        let seq = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(0.0, 0.0),
        ]));
        let mut nss = NodedSegmentString::new(seq, false, false, ContextData::index(42));
        let mut split = Vec::new();
        nss.node_list_mut().add_split_edges(&mut split);
        assert_eq!(split.len(), 2);
        assert_eq!(split[0].data().as_index(), Some(42));
        assert_eq!(split[1].data().as_index(), Some(42));
        assert_eq!(
            split[0].coordinates().to_vec_xy(),
            vec![CoordinateXY::new(0.0, 0.0), CoordinateXY::new(10.0, 0.0),]
        );
        assert_eq!(
            split[1].coordinates().to_vec_xy(),
            vec![CoordinateXY::new(10.0, 0.0), CoordinateXY::new(0.0, 0.0),]
        );
        assert!(nss
            .node_list()
            .check_split_edges_correctness(&split)
            .is_ok());

        // Collapse caused by inserted node before and after an existing vertex:
        // (0,0) -> (10,0) -> (0,0) with inserted node at (5,0) on seg 0 and seg 1.
        let seq2 = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(0.0, 0.0),
        ]));
        let mut nss2 = NodedSegmentString::new(seq2, false, false, ContextData::none());
        nss2.add_intersection(CoordinateXY::new(5.0, 0.0), 0)
            .unwrap();
        nss2.add_intersection(CoordinateXY::new(5.0, 0.0), 1)
            .unwrap();

        let mut split2 = Vec::new();
        nss2.node_list_mut().add_split_edges(&mut split2);
        assert_eq!(split2.len(), 4);
        assert_eq!(
            split2[0].coordinates().to_vec_xy(),
            vec![CoordinateXY::new(0.0, 0.0), CoordinateXY::new(5.0, 0.0),]
        );
        assert_eq!(
            split2[1].coordinates().to_vec_xy(),
            vec![CoordinateXY::new(5.0, 0.0), CoordinateXY::new(10.0, 0.0),]
        );
        assert_eq!(
            split2[2].coordinates().to_vec_xy(),
            vec![CoordinateXY::new(10.0, 0.0), CoordinateXY::new(5.0, 0.0),]
        );
        assert_eq!(
            split2[3].coordinates().to_vec_xy(),
            vec![CoordinateXY::new(5.0, 0.0), CoordinateXY::new(0.0, 0.0),]
        );
    }

    #[test]
    fn segment_node_list_zm_pickup_and_split_coordinates() {
        // 2D edge with constructZ=true, constructM=true receiving an XYZM intersection at a vertex
        let seq = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(5.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
        ]));
        let mut nss = NodedSegmentString::new(seq, true, true, ContextData::none());
        // Node at vertex 1 (5,0) with Z=7.0, M=13.0 (normalized from seg 0 to seg 1)
        nss.add_intersection(CoordinateXYZM::new(5.0, 0.0, 7.0, 13.0), 0)
            .unwrap();
        // Interior node on seg 1 at (8,0) with Z=9.0, M=20.0
        nss.add_intersection(CoordinateXYZM::new(8.0, 0.0, 9.0, 20.0), 1)
            .unwrap();

        let mut split = Vec::new();
        nss.node_list_mut().add_split_edges(&mut split);
        assert_eq!(split.len(), 3);

        // First split edge ends at (5,0) and picks up Z=7, M=13 from ei1!
        let e0_end = split[0].coordinate_xyzm(1);
        assert_eq!(e0_end.x, 5.0);
        assert_eq!(e0_end.z, 7.0);
        assert_eq!(e0_end.m, 13.0);

        // Full noded coordinates collapse duplicates cleanly
        let coords = nss.noded_coordinates();
        assert_eq!(coords.len(), 4);
        assert!(coords.has_z());
        assert!(coords.has_m());
        assert_eq!(coords.get_xy(0), CoordinateXY::new(0.0, 0.0));
        assert_eq!(coords.get_xy(1), CoordinateXY::new(5.0, 0.0));
        assert_eq!(coords.get_xy(2), CoordinateXY::new(8.0, 0.0));
        assert_eq!(coords.get_xy(3), CoordinateXY::new(10.0, 0.0));
        assert_eq!(coords.get_z(2), 9.0);
        assert_eq!(coords.get_m(2), 20.0);
    }

    #[test]
    fn segment_node_list_unsorted_negative_octant_and_empty_edge() {
        // Segment pointing in octant 4: (10, 5) -> (0, 0)
        let seq = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(10.0, 5.0),
            CoordinateXY::new(0.0, 0.0),
        ]));
        let mut nss = NodedSegmentString::new(seq, false, false, ContextData::none());
        // Add interior nodes out of order plus a duplicate
        nss.add_intersection(CoordinateXY::new(2.0, 1.0), 0)
            .unwrap();
        nss.add_intersection(CoordinateXY::new(8.0, 4.0), 0)
            .unwrap();
        nss.add_intersection(CoordinateXY::new(4.0, 2.0), 0)
            .unwrap();
        nss.add_intersection(CoordinateXY::new(4.0, 2.0), 0)
            .unwrap();

        let mut split = Vec::new();
        nss.node_list_mut().add_split_edges(&mut split);
        assert_eq!(split.len(), 4);
        assert_eq!(split[0].coordinate_xy(0), CoordinateXY::new(10.0, 5.0));
        assert_eq!(split[0].coordinate_xy(1), CoordinateXY::new(8.0, 4.0));
        assert_eq!(split[1].coordinate_xy(1), CoordinateXY::new(4.0, 2.0));
        assert_eq!(split[2].coordinate_xy(1), CoordinateXY::new(2.0, 1.0));
        assert_eq!(split[3].coordinate_xy(1), CoordinateXY::new(0.0, 0.0));
        assert!(nss
            .node_list()
            .check_split_edges_correctness(&split)
            .is_ok());

        // Empty edge handles add_split_edges and get_split_coordinates without panicking
        let mut empty_nss = NodedSegmentString::from_sequence(
            CoordinateSequence::xy(0),
            false,
            false,
            ContextData::none(),
        );
        let mut empty_split = Vec::new();
        empty_nss.node_list_mut().add_split_edges(&mut empty_split);
        assert!(empty_split.is_empty());
        assert!(empty_nss.noded_coordinates().is_empty());
    }
}
