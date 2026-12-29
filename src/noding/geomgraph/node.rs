//! Safe arena-indexed nodes, edge-end stars, directed-edge stars, node factories, and
//! coordinate-ordered node maps matching GEOS 3.15.1:
//! - [`EdgeEndStar`] (`include/geos/geomgraph/EdgeEndStar.h`, `src/geomgraph/EdgeEndStar.cpp`)
//! - [`DirectedEdgeStar`] (`include/geos/geomgraph/DirectedEdgeStar.h`,
//!   `src/geomgraph/DirectedEdgeStar.cpp`)
//! - [`Node`] (`include/geos/geomgraph/Node.h`, `src/geomgraph/Node.cpp`)
//! - [`NodeFactory`] (`include/geos/geomgraph/NodeFactory.h`, `src/geomgraph/NodeFactory.cpp`)
//! - [`NodeMap`] (`include/geos/geomgraph/NodeMap.h`, `src/geomgraph/NodeMap.cpp`)

use std::collections::BTreeMap;
use std::fmt;

use crate::algorithm::SimplePointInAreaLocator;
use crate::core::{
    BoundaryNodeRule, Coord, CoordKey2D, Coordinate, CoordinateXY, GeosError, GeosResult,
    IntersectionMatrix, Location, Position,
};

use crate::noding::geomgraph::edge::{
    DirectedEdge, DirectedEdgeId, Edge, EdgeEnd, EdgeEndId, EdgeEndOrderKey, EdgeRingId,
};
use crate::noding::geomgraph::geometry_graph::GeometryGraph;
use crate::noding::geomgraph::label::{GraphComponent, GraphComponentData, Label};

// ============================================================================
// NodeId
// ============================================================================

/// Safe arena handle referencing a [`Node`] inside a [`NodeMap`] or `PlanarGraph`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct NodeId(pub usize);

impl NodeId {
    /// Returns the raw zero-based arena index.
    #[inline]
    pub const fn index(self) -> usize {
        self.0
    }
}

// ============================================================================
// Shared Star Labelling Helpers
// ============================================================================

fn locate_in_area_cached(
    pt_in_area_location: &mut [Location; 2],
    geom_index: usize,
    p: &Coordinate,
    geom_graphs: &[&GeometryGraph<'_>],
) -> Location {
    if pt_in_area_location[geom_index] == Location::None {
        pt_in_area_location[geom_index] =
            match geom_graphs.get(geom_index).and_then(|gg| gg.geometry()) {
                Some(geom) => SimplePointInAreaLocator::locate_ref(p, geom),
                None => Location::Exterior,
            };
    }
    pt_in_area_location[geom_index]
}

fn check_area_labels_consistent_impl<'a>(
    labels: impl DoubleEndedIterator<Item = &'a Label> + Clone,
    geom_index: usize,
) -> bool {
    let mut rev = labels.clone().rev();
    let Some(last_label) = rev.next() else {
        return true;
    };

    let start_loc = last_label.get_location(geom_index, Position::Left);
    debug_assert_ne!(start_loc, Location::None);
    let mut curr_loc = start_loc;

    for e_label in labels {
        debug_assert!(e_label.is_area_for(geom_index));
        let left_loc = e_label.get_location(geom_index, Position::Left);
        let right_loc = e_label.get_location(geom_index, Position::Right);
        if left_loc == right_loc {
            return false;
        }
        if right_loc != curr_loc {
            return false;
        }
        curr_loc = left_loc;
    }
    true
}

fn propagate_side_labels_impl<T>(
    ordered_ids: &[usize],
    items: &mut [T],
    geom_index: usize,
    get_label_and_coord: fn(&T) -> (Label, Coordinate),
    set_label: fn(&mut T, Label),
) -> GeosResult<()> {
    let mut start_loc = Location::None;
    for &id in ordered_ids {
        let (lbl, _) = get_label_and_coord(&items[id]);
        if lbl.is_area_for(geom_index)
            && lbl.get_location(geom_index, Position::Left) != Location::None
        {
            start_loc = lbl.get_location(geom_index, Position::Left);
        }
    }

    if start_loc == Location::None {
        return Ok(());
    }

    let mut curr_loc = start_loc;
    for &id in ordered_ids {
        let (mut lbl, coord) = get_label_and_coord(&items[id]);
        if lbl.get_location(geom_index, Position::On) == Location::None {
            lbl.set_location(geom_index, Position::On, curr_loc);
        }

        if lbl.is_area_for(geom_index) {
            let left_loc = lbl.get_location(geom_index, Position::Left);
            let right_loc = lbl.get_location(geom_index, Position::Right);

            if right_loc != Location::None {
                if right_loc != curr_loc {
                    return Err(GeosError::topology(format!(
                        "side location conflict at {coord}. This can occur if the input geometry is invalid."
                    )));
                }
                debug_assert_ne!(left_loc, Location::None);
                curr_loc = left_loc;
            } else {
                debug_assert_eq!(lbl.get_location(geom_index, Position::Left), Location::None);
                lbl.set_location(geom_index, Position::Right, curr_loc);
                lbl.set_location(geom_index, Position::Left, curr_loc);
            }
        }
        set_label(&mut items[id], lbl);
    }

    Ok(())
}

// ============================================================================
// EdgeEndStar
// ============================================================================

/// Ordered CCW star of [`EdgeEndId`] handles around a node (`geos::geomgraph::EdgeEndStar`).
#[derive(Debug, Clone, Default)]
pub struct EdgeEndStar {
    edge_map: BTreeMap<EdgeEndOrderKey, EdgeEndId>,
    pt_in_area_location: [Location; 2],
}

impl EdgeEndStar {
    /// Creates an empty `EdgeEndStar`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            edge_map: BTreeMap::new(),
            pt_in_area_location: [Location::None, Location::None],
        }
    }

    /// Inserts an [`EdgeEndId`] ordered by its [`EdgeEndOrderKey`].
    ///
    /// Matches `std::set::insert` semantics: if an edge end with the exact same direction
    /// already exists in the star, the existing entry is preserved and `false` is returned.
    pub fn insert(&mut self, key: EdgeEndOrderKey, id: EdgeEndId) -> bool {
        if self.edge_map.contains_key(&key) {
            return false;
        }
        self.edge_map.insert(key, id);
        true
    }

    /// Inserts an [`EdgeEndId`] reading its ordering key from `edge_end`.
    #[inline]
    pub fn insert_edge_end(&mut self, id: EdgeEndId, edge_end: &EdgeEnd) -> bool {
        self.insert(edge_end.order_key(), id)
    }

    /// Returns the number of incident edge ends in this star.
    #[inline]
    pub fn degree(&self) -> usize {
        self.edge_map.len()
    }

    /// Returns `true` if this star contains no edge ends.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.edge_map.is_empty()
    }

    /// Returns the node coordinate from the first edge end in the star, or `None` if empty.
    #[inline]
    pub fn coordinate(&self) -> Option<CoordinateXY> {
        self.edge_map.keys().next().map(EdgeEndOrderKey::origin)
    }

    /// Iterates [`EdgeEndId`]s in CCW order starting from the positive X-axis.
    #[inline]
    pub fn iter(&self) -> impl DoubleEndedIterator<Item = EdgeEndId> + Clone + '_ {
        self.edge_map.values().copied()
    }

    /// Iterates `(EdgeEndOrderKey, EdgeEndId)` entries in CCW order.
    #[inline]
    pub fn entries(
        &self,
    ) -> impl DoubleEndedIterator<Item = (&EdgeEndOrderKey, &EdgeEndId)> + Clone + '_ {
        self.edge_map.iter()
    }

    /// Looks up the [`EdgeEndId`] matching direction `key`.
    #[inline]
    pub fn find(&self, key: &EdgeEndOrderKey) -> Option<EdgeEndId> {
        self.edge_map.get(key).copied()
    }

    /// Returns the next [`EdgeEndId`] in clockwise order around the star after `key`.
    pub fn next_cw(&self, key: &EdgeEndOrderKey) -> Option<EdgeEndId> {
        if !self.edge_map.contains_key(key) {
            return None;
        }
        if let Some((_, &prev_id)) = self.edge_map.range(..*key).next_back() {
            Some(prev_id)
        } else {
            self.edge_map.values().next_back().copied()
        }
    }

    /// Computes labels for all edge ends in this star (`EdgeEndStar::computeLabelling`).
    pub fn compute_labelling(
        &mut self,
        geom_graphs: &[&GeometryGraph<'_>],
        edge_ends: &mut [EdgeEnd],
    ) -> GeosResult<()> {
        let bnr = geom_graphs
            .first()
            .map_or(BoundaryNodeRule::OGC_SFS, |gg| gg.boundary_node_rule());
        for id in self.iter() {
            edge_ends[id.0].compute_label(bnr);
        }

        self.propagate_side_labels(0, edge_ends)?;
        self.propagate_side_labels(1, edge_ends)?;

        self.resolve_null_labels(geom_graphs, edge_ends);
        Ok(())
    }

    /// Propagates area side labels around the star for `geom_index` (`0` or `1`).
    pub fn propagate_side_labels(
        &self,
        geom_index: usize,
        edge_ends: &mut [EdgeEnd],
    ) -> GeosResult<()> {
        let ids: Vec<usize> = self.edge_map.values().map(|id| id.0).collect();
        propagate_side_labels_impl(
            &ids,
            edge_ends,
            geom_index,
            |ee| (*ee.label(), *ee.coordinate()),
            |ee, lbl| ee.set_label(lbl),
        )
    }

    /// Resolves any remaining null labels using point-in-area location (handling dimensional collapse).
    pub fn resolve_null_labels(
        &mut self,
        geom_graphs: &[&GeometryGraph<'_>],
        edge_ends: &mut [EdgeEnd],
    ) {
        let mut has_dim_collapse = [false, false];
        for id in self.iter() {
            let lbl = edge_ends[id.0].label();
            for (geomi, flag) in has_dim_collapse.iter_mut().enumerate() {
                if lbl.is_line_for(geomi) && lbl.get_on(geomi) == Location::Boundary {
                    *flag = true;
                }
            }
        }

        let ids: Vec<EdgeEndId> = self.iter().collect();
        for id in ids {
            let p = *edge_ends[id.0].coordinate();
            for (geomi, &collapsed) in has_dim_collapse.iter().enumerate() {
                if edge_ends[id.0].label().is_any_null(geomi) {
                    let loc = if collapsed {
                        Location::Exterior
                    } else {
                        locate_in_area_cached(&mut self.pt_in_area_location, geomi, &p, geom_graphs)
                    };
                    edge_ends[id.0]
                        .label_mut()
                        .set_all_locations_if_null(geomi, loc);
                }
            }
        }
    }

    /// Returns `true` if area labels around this star are topologically consistent
    /// for geometry `0` (`EdgeEndStar::isAreaLabelsConsistent`).
    pub fn is_area_labels_consistent(
        &self,
        geom_graph: &GeometryGraph<'_>,
        edge_ends: &mut [EdgeEnd],
    ) -> bool {
        let bnr = geom_graph.boundary_node_rule();
        for id in self.iter() {
            edge_ends[id.0].compute_label(bnr);
        }
        self.check_area_labels_consistent(0, edge_ends)
    }

    /// Checks area side-label consistency around the star for `geom_index`.
    pub fn check_area_labels_consistent(&self, geom_index: usize, edge_ends: &[EdgeEnd]) -> bool {
        check_area_labels_consistent_impl(
            self.edge_map.values().map(|id| edge_ends[id.0].label()),
            geom_index,
        )
    }

    /// Formats this star matching GEOS `EdgeEndStar::print`.
    pub fn print(&self, edge_ends: &[EdgeEnd]) -> String {
        let coord_str = self
            .coordinate()
            .map_or_else(|| "NaN NaN".to_owned(), |c| c.to_string());
        let mut out = format!("EdgeEndStar:   {coord_str}\n");
        for id in self.iter() {
            out.push_str(&edge_ends[id.0].print());
        }
        out
    }
}

// ============================================================================
// DirectedEdgeStar
// ============================================================================

/// Ordered CCW star of outgoing [`DirectedEdgeId`] handles around a node
/// (`geos::geomgraph::DirectedEdgeStar`).
#[derive(Debug, Clone, Default)]
pub struct DirectedEdgeStar {
    edge_map: BTreeMap<EdgeEndOrderKey, DirectedEdgeId>,
    pt_in_area_location: [Location; 2],
    result_area_edge_list: Vec<DirectedEdgeId>,
    label: Label,
    result_area_edges_computed: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum LinkState {
    ScanningForIncoming,
    LinkingToOutgoing,
}

impl DirectedEdgeStar {
    /// Creates an empty `DirectedEdgeStar`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            edge_map: BTreeMap::new(),
            pt_in_area_location: [Location::None, Location::None],
            result_area_edge_list: Vec::new(),
            label: Label::new(),
            result_area_edges_computed: false,
        }
    }

    /// Inserts an outgoing [`DirectedEdgeId`] ordered by its [`EdgeEndOrderKey`].
    pub fn insert(&mut self, key: EdgeEndOrderKey, id: DirectedEdgeId) -> bool {
        if self.edge_map.contains_key(&key) {
            return false;
        }
        self.edge_map.insert(key, id);
        self.result_area_edges_computed = false;
        true
    }

    /// Inserts an outgoing [`DirectedEdgeId`] reading its ordering key from `de`.
    #[inline]
    pub fn insert_directed_edge(&mut self, id: DirectedEdgeId, de: &DirectedEdge) -> bool {
        self.insert(de.order_key(), id)
    }

    /// Returns the number of outgoing directed edges in this star.
    #[inline]
    pub fn degree(&self) -> usize {
        self.edge_map.len()
    }

    /// Returns `true` if this star has no directed edges.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.edge_map.is_empty()
    }

    /// Returns the node coordinate from the first directed edge, or `None` if empty.
    #[inline]
    pub fn coordinate(&self) -> Option<CoordinateXY> {
        self.edge_map.keys().next().map(EdgeEndOrderKey::origin)
    }

    /// Iterates outgoing [`DirectedEdgeId`]s in CCW order.
    #[inline]
    pub fn iter(&self) -> impl DoubleEndedIterator<Item = DirectedEdgeId> + Clone + '_ {
        self.edge_map.values().copied()
    }

    /// Looks up the [`DirectedEdgeId`] matching direction `key`.
    #[inline]
    pub fn find(&self, key: &EdgeEndOrderKey) -> Option<DirectedEdgeId> {
        self.edge_map.get(key).copied()
    }

    /// Returns the next [`DirectedEdgeId`] in clockwise order around the star after `key`.
    pub fn next_cw(&self, key: &EdgeEndOrderKey) -> Option<DirectedEdgeId> {
        if !self.edge_map.contains_key(key) {
            return None;
        }
        if let Some((_, &prev_id)) = self.edge_map.range(..*key).next_back() {
            Some(prev_id)
        } else {
            self.edge_map.values().next_back().copied()
        }
    }

    /// Returns the overall [`Label`] computed for this star's node.
    #[inline]
    pub const fn label(&self) -> &Label {
        &self.label
    }

    /// Returns a mutable reference to this star's overall [`Label`].
    #[inline]
    pub fn label_mut(&mut self) -> &mut Label {
        &mut self.label
    }

    /// Returns the number of outgoing directed edges marked `is_in_result`.
    pub fn outgoing_degree(&self, directed_edges: &[DirectedEdge]) -> usize {
        self.iter()
            .filter(|id| directed_edges[id.0].is_in_result())
            .count()
    }

    /// Returns the number of outgoing directed edges belonging to maximal edge ring `er`.
    pub fn outgoing_degree_for_ring(
        &self,
        er: EdgeRingId,
        directed_edges: &[DirectedEdge],
    ) -> usize {
        self.iter()
            .filter(|id| directed_edges[id.0].edge_ring() == Some(er))
            .count()
    }

    /// Returns the rightmost outgoing [`DirectedEdgeId`] at this node
    /// (`DirectedEdgeStar::getRightmostEdge`).
    pub fn rightmost_edge(&self, directed_edges: &[DirectedEdge]) -> Option<DirectedEdgeId> {
        let mut iter = self.iter();
        let de0_id = iter.next()?;
        let Some(de_last_id) = iter.next_back() else {
            return Some(de0_id);
        };

        let de0 = &directed_edges[de0_id.0];
        let de_last = &directed_edges[de_last_id.0];
        let q0_north = de0.quadrant().is_northern();
        let q1_north = de_last.quadrant().is_northern();

        if q0_north && q1_north {
            Some(de0_id)
        } else if !q0_north && !q1_north {
            Some(de_last_id)
        } else if de0.dy() != 0.0 {
            Some(de0_id)
        } else if de_last.dy() != 0.0 {
            Some(de_last_id)
        } else {
            None
        }
    }

    /// Propagates area side labels around this star for `geom_index`.
    pub fn propagate_side_labels(
        &self,
        geom_index: usize,
        directed_edges: &mut [DirectedEdge],
    ) -> GeosResult<()> {
        let ids: Vec<usize> = self.edge_map.values().map(|id| id.0).collect();
        propagate_side_labels_impl(
            &ids,
            directed_edges,
            geom_index,
            |de| (*de.label(), *de.coordinate()),
            |de, lbl| *de.label_mut() = lbl,
        )
    }

    /// Checks whether area side labels around this star are consistent for `geom_index`.
    pub fn is_area_labels_consistent(&self, directed_edges: &[DirectedEdge]) -> bool {
        check_area_labels_consistent_impl(
            self.edge_map
                .values()
                .map(|id| directed_edges[id.0].label()),
            0,
        )
    }

    /// Computes labels for all directed edges in this star as well as the overall star label
    /// (`DirectedEdgeStar::computeLabelling`).
    pub fn compute_labelling(
        &mut self,
        geom_graphs: &[&GeometryGraph<'_>],
        edges: &[Edge],
        directed_edges: &mut [DirectedEdge],
    ) -> GeosResult<()> {
        self.propagate_side_labels(0, directed_edges)?;
        self.propagate_side_labels(1, directed_edges)?;

        let mut has_dim_collapse = [false, false];
        for id in self.iter() {
            let lbl = directed_edges[id.0].label();
            for (geomi, flag) in has_dim_collapse.iter_mut().enumerate() {
                if lbl.is_line_for(geomi) && lbl.get_on(geomi) == Location::Boundary {
                    *flag = true;
                }
            }
        }

        let ids: Vec<DirectedEdgeId> = self.iter().collect();
        for &id in &ids {
            let p = *directed_edges[id.0].coordinate();
            for (geomi, &collapsed) in has_dim_collapse.iter().enumerate() {
                if directed_edges[id.0].label().is_any_null(geomi) {
                    let loc = if collapsed {
                        Location::Exterior
                    } else {
                        locate_in_area_cached(&mut self.pt_in_area_location, geomi, &p, geom_graphs)
                    };
                    directed_edges[id.0]
                        .label_mut()
                        .set_all_locations_if_null(geomi, loc);
                }
            }
        }

        // Determine the overall labelling for this DirectedEdgeStar
        self.label = Label::with_on(Location::None);
        for &id in &ids {
            let edge_id = directed_edges[id.0].edge();
            let e_label = edges[edge_id.0].label();
            for i in 0..2 {
                let e_loc = e_label.get_on(i);
                if e_loc == Location::Interior || e_loc == Location::Boundary {
                    self.label.set_on(i, Location::Interior);
                }
            }
        }

        Ok(())
    }

    /// Merges the label from each directed edge's symmetric partner into its own label
    /// (`DirectedEdgeStar::mergeSymLabels`).
    pub fn merge_sym_labels(&self, directed_edges: &mut [DirectedEdge]) {
        for id in self.iter() {
            let Some(sym_id) = directed_edges[id.0].sym() else {
                continue;
            };
            let sym_label = *directed_edges[sym_id.0].label();
            directed_edges[id.0].label_mut().merge(&sym_label);
        }
    }

    /// Updates incomplete directed edge labels from the node's label
    /// (`DirectedEdgeStar::updateLabelling`).
    pub fn update_labelling(&self, node_label: &Label, directed_edges: &mut [DirectedEdge]) {
        let loc0 = node_label.get_on(0);
        let loc1 = node_label.get_on(1);
        for id in self.iter() {
            let de_label = directed_edges[id.0].label_mut();
            de_label.set_all_locations_if_null(0, loc0);
            de_label.set_all_locations_if_null(1, loc1);
        }
    }

    fn ensure_result_area_edges(&mut self, directed_edges: &[DirectedEdge]) {
        if self.result_area_edges_computed {
            return;
        }
        self.result_area_edge_list.clear();
        for &id in self.edge_map.values() {
            let de = &directed_edges[id.0];
            let sym_in_result = de
                .sym()
                .is_some_and(|sym_id| directed_edges[sym_id.0].is_in_result());
            if de.is_in_result() || sym_in_result {
                self.result_area_edge_list.push(id);
            }
        }
        self.result_area_edges_computed = true;
    }

    /// Links in-result area directed edges in CCW order (`DirectedEdgeStar::linkResultDirectedEdges`).
    pub fn link_result_directed_edges(
        &mut self,
        directed_edges: &mut [DirectedEdge],
    ) -> GeosResult<()> {
        self.ensure_result_area_edges(directed_edges);

        let mut first_out: Option<DirectedEdgeId> = None;
        let mut incoming: Option<DirectedEdgeId> = None;
        let mut state = LinkState::ScanningForIncoming;

        for &next_out_id in &self.result_area_edge_list {
            let next_out = &directed_edges[next_out_id.0];
            if !next_out.label().is_area() {
                continue;
            }
            let next_in_id = next_out.sym().ok_or_else(|| {
                GeosError::topology("DirectedEdgeStar::linkResultDirectedEdges: missing sym edge")
            })?;

            if first_out.is_none() && next_out.is_in_result() {
                first_out = Some(next_out_id);
            }

            match state {
                LinkState::ScanningForIncoming => {
                    if !directed_edges[next_in_id.0].is_in_result() {
                        continue;
                    }
                    incoming = Some(next_in_id);
                    state = LinkState::LinkingToOutgoing;
                }
                LinkState::LinkingToOutgoing => {
                    if !directed_edges[next_out_id.0].is_in_result() {
                        continue;
                    }
                    if let Some(inc_id) = incoming {
                        directed_edges[inc_id.0].set_next(Some(next_out_id));
                    }
                    state = LinkState::ScanningForIncoming;
                }
            }
        }

        if state == LinkState::LinkingToOutgoing {
            let Some(first_out_id) = first_out else {
                let c = self.coordinate().unwrap_or(CoordinateXY::NULL);
                return Err(GeosError::topology_at_xy(
                    "no outgoing dirEdge found",
                    c.x,
                    c.y,
                ));
            };
            debug_assert!(directed_edges[first_out_id.0].is_in_result());
            if let Some(inc_id) = incoming {
                directed_edges[inc_id.0].set_next(Some(first_out_id));
            }
        }

        Ok(())
    }

    /// Links directed edges belonging to maximal ring `er` in CW order into minimal rings
    /// (`DirectedEdgeStar::linkMinimalDirectedEdges`).
    pub fn link_minimal_directed_edges(
        &mut self,
        er: EdgeRingId,
        directed_edges: &mut [DirectedEdge],
    ) -> GeosResult<()> {
        self.ensure_result_area_edges(directed_edges);

        let mut first_out: Option<DirectedEdgeId> = None;
        let mut incoming: Option<DirectedEdgeId> = None;
        let mut state = LinkState::ScanningForIncoming;

        for &next_out_id in self.result_area_edge_list.iter().rev() {
            let next_out = &directed_edges[next_out_id.0];
            let next_in_id = next_out.sym().ok_or_else(|| {
                GeosError::topology("DirectedEdgeStar::linkMinimalDirectedEdges: missing sym edge")
            })?;

            if first_out.is_none() && next_out.edge_ring() == Some(er) {
                first_out = Some(next_out_id);
            }

            match state {
                LinkState::ScanningForIncoming => {
                    if directed_edges[next_in_id.0].edge_ring() != Some(er) {
                        continue;
                    }
                    incoming = Some(next_in_id);
                    state = LinkState::LinkingToOutgoing;
                }
                LinkState::LinkingToOutgoing => {
                    if directed_edges[next_out_id.0].edge_ring() != Some(er) {
                        continue;
                    }
                    if let Some(inc_id) = incoming {
                        directed_edges[inc_id.0].set_next_min(Some(next_out_id));
                    }
                    state = LinkState::ScanningForIncoming;
                }
            }
        }

        if state == LinkState::LinkingToOutgoing {
            let first_out_id = first_out.ok_or_else(|| {
                GeosError::topology("unable to link last incoming dirEdge for minimal ring")
            })?;
            debug_assert_eq!(directed_edges[first_out_id.0].edge_ring(), Some(er));
            if let Some(inc_id) = incoming {
                directed_edges[inc_id.0].set_next_min(Some(first_out_id));
            }
        }

        Ok(())
    }

    /// Links all directed edges around this node in CW order (`DirectedEdgeStar::linkAllDirectedEdges`).
    pub fn link_all_directed_edges(&self, directed_edges: &mut [DirectedEdge]) -> GeosResult<()> {
        let mut prev_out: Option<DirectedEdgeId> = None;
        let mut first_in: Option<DirectedEdgeId> = None;

        for next_out_id in self.iter().rev() {
            let next_in_id = directed_edges[next_out_id.0].sym().ok_or_else(|| {
                GeosError::topology("DirectedEdgeStar::linkAllDirectedEdges: missing sym edge")
            })?;

            if first_in.is_none() {
                first_in = Some(next_in_id);
            }
            if let Some(prev_out_id) = prev_out {
                directed_edges[next_in_id.0].set_next(Some(prev_out_id));
            }
            prev_out = Some(next_out_id);
        }

        if let (Some(first_in_id), Some(last_out_id)) = (first_in, prev_out) {
            directed_edges[first_in_id.0].set_next(Some(last_out_id));
        }
        Ok(())
    }

    /// Traverses the star and marks line edges lying in the interior of the result area as covered
    /// (`DirectedEdgeStar::findCoveredLineEdges`).
    pub fn find_covered_line_edges(&self, edges: &mut [Edge], directed_edges: &[DirectedEdge]) {
        let mut start_loc = Location::None;

        for next_out_id in self.iter() {
            let next_out = &directed_edges[next_out_id.0];
            let Some(next_in_id) = next_out.sym() else {
                continue;
            };
            let next_in = &directed_edges[next_in_id.0];
            if !next_out.is_line_edge() {
                if next_out.is_in_result() {
                    start_loc = Location::Interior;
                    break;
                }
                if next_in.is_in_result() {
                    start_loc = Location::Exterior;
                    break;
                }
            }
        }

        if start_loc == Location::None {
            return;
        }

        let mut curr_loc = start_loc;
        for next_out_id in self.iter() {
            let next_out = &directed_edges[next_out_id.0];
            let Some(next_in_id) = next_out.sym() else {
                continue;
            };
            let next_in = &directed_edges[next_in_id.0];
            if next_out.is_line_edge() {
                edges[next_out.edge().0].set_covered(curr_loc == Location::Interior);
            } else {
                if next_out.is_in_result() {
                    curr_loc = Location::Exterior;
                }
                if next_in.is_in_result() {
                    curr_loc = Location::Interior;
                }
            }
        }
    }

    /// Propagates edge depths around the star starting from `de_id` (`DirectedEdgeStar::computeDepths`).
    pub fn compute_depths(
        &self,
        de_id: DirectedEdgeId,
        edges: &[Edge],
        directed_edges: &mut [DirectedEdge],
    ) -> GeosResult<()> {
        let ordered: Vec<DirectedEdgeId> = self.iter().collect();
        let pos = ordered
            .iter()
            .position(|&id| id == de_id)
            .ok_or_else(|| GeosError::topology("DirectedEdge not found in DirectedEdgeStar"))?;

        let start_depth = directed_edges[de_id.0].get_depth(Position::Left);
        let target_last_depth = directed_edges[de_id.0].get_depth(Position::Right);

        let next_depth =
            Self::compute_depths_slice(&ordered[(pos + 1)..], start_depth, edges, directed_edges)?;
        let last_depth =
            Self::compute_depths_slice(&ordered[..pos], next_depth, edges, directed_edges)?;

        if last_depth != target_last_depth {
            let c = *directed_edges[de_id.0].coordinate();
            return Err(GeosError::topology_at_xyz(
                "depth mismatch at ",
                c.x,
                c.y,
                c.z,
            ));
        }

        Ok(())
    }

    fn compute_depths_slice(
        slice: &[DirectedEdgeId],
        start_depth: i32,
        edges: &[Edge],
        directed_edges: &mut [DirectedEdge],
    ) -> GeosResult<i32> {
        let mut curr_depth = start_depth;
        for &next_de_id in slice {
            let edge_id = directed_edges[next_de_id.0].edge();
            directed_edges[next_de_id.0].set_edge_depths(
                &edges[edge_id.0],
                Position::Right,
                curr_depth,
            )?;
            curr_depth = directed_edges[next_de_id.0].get_depth(Position::Left);
        }
        Ok(curr_depth)
    }

    /// Formats this star matching GEOS `DirectedEdgeStar::print`.
    pub fn print(&self, edges: &[Edge], directed_edges: &[DirectedEdge]) -> String {
        let coord_str = self
            .coordinate()
            .map_or_else(|| "NaN NaN".to_owned(), |c| c.to_string());
        let mut out = format!("DirectedEdgeStar: {coord_str}");
        for id in self.iter() {
            let de = &directed_edges[id.0];
            out.push_str("out ");
            out.push_str(&de.print(&edges[de.edge().0]));
            out.push('\n');
            if let Some(sym_id) = de.sym() {
                let sym = &directed_edges[sym_id.0];
                out.push_str("in ");
                out.push_str(&sym.print(&edges[sym.edge().0]));
                out.push('\n');
            }
        }
        out
    }
}

// ============================================================================
// NodeStar & Node
// ============================================================================

/// Kind of incident edge star created for nodes in a [`NodeMap`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum NodeStarKind {
    /// No edge star (`NodeFactory::createNode` default).
    #[default]
    None,
    /// Star of [`EdgeEnd`]s (`EdgeEndStar`).
    EdgeEnds,
    /// Star of outgoing [`DirectedEdge`]s (`DirectedEdgeStar`, matching `BufferNodeFactory`).
    DirectedEdges,
}

/// Safe algebraic replacement for `Node::edges` (`EdgeEndStar*`).
#[derive(Debug, Clone, Default)]
pub enum NodeStar {
    /// Node does not hold an edge star (`nullptr`).
    #[default]
    None,
    /// Star of [`EdgeEnd`]s.
    EdgeEnds(EdgeEndStar),
    /// Star of outgoing [`DirectedEdge`]s.
    DirectedEdges(DirectedEdgeStar),
}

impl NodeStar {
    /// Creates an empty `NodeStar` matching `kind`.
    #[inline]
    pub const fn from_kind(kind: NodeStarKind) -> Self {
        match kind {
            NodeStarKind::None => Self::None,
            NodeStarKind::EdgeEnds => Self::EdgeEnds(EdgeEndStar::new()),
            NodeStarKind::DirectedEdges => Self::DirectedEdges(DirectedEdgeStar::new()),
        }
    }
}

/// The node component of a topology graph (`geos::geomgraph::Node`).
#[derive(Debug, Clone)]
pub struct Node {
    component: GraphComponentData,
    coord: Coordinate,
    edges: NodeStar,
    zvals: Vec<f64>,
    ztot: f64,
}

impl Node {
    /// Constructs a new `Node` at `coord` with the given `edges` star.
    pub fn new(coord: Coordinate, edges: NodeStar) -> Self {
        let mut node = Self {
            component: GraphComponentData::with_label(Label::with_geom_on(0, Location::None)),
            coord,
            edges,
            zvals: Vec::new(),
            ztot: 0.0,
        };
        node.add_z(coord.z);
        node
    }

    /// Constructs a bare `Node` with no edge star (`NodeFactory::createNode`).
    #[inline]
    pub fn bare(coord: Coordinate) -> Self {
        Self::new(coord, NodeStar::None)
    }

    /// Constructs a `Node` with an empty [`DirectedEdgeStar`] (`BufferNodeFactory::createNode`).
    #[inline]
    pub fn with_directed_edges(coord: Coordinate) -> Self {
        Self::new(coord, NodeStar::DirectedEdges(DirectedEdgeStar::new()))
    }

    /// Constructs a `Node` with an empty [`EdgeEndStar`].
    #[inline]
    pub fn with_edge_ends(coord: Coordinate) -> Self {
        Self::new(coord, NodeStar::EdgeEnds(EdgeEndStar::new()))
    }

    /// Returns the node's coordinate (with averaged Z if finite Z values were added).
    #[inline]
    pub const fn coordinate(&self) -> &Coordinate {
        &self.coord
    }

    /// Returns the node's [`NodeStar`].
    #[inline]
    pub const fn star(&self) -> &NodeStar {
        &self.edges
    }

    /// Returns a mutable reference to the node's [`NodeStar`].
    #[inline]
    pub fn star_mut(&mut self) -> &mut NodeStar {
        &mut self.edges
    }

    /// Returns a reference to the [`EdgeEndStar`] if this node stores one.
    #[inline]
    pub const fn edge_ends(&self) -> Option<&EdgeEndStar> {
        match &self.edges {
            NodeStar::EdgeEnds(s) => Some(s),
            _ => None,
        }
    }

    /// Returns a mutable reference to the [`EdgeEndStar`] if this node stores one.
    #[inline]
    pub fn edge_ends_mut(&mut self) -> Option<&mut EdgeEndStar> {
        match &mut self.edges {
            NodeStar::EdgeEnds(s) => Some(s),
            _ => None,
        }
    }

    /// Returns a reference to the [`DirectedEdgeStar`] if this node stores one.
    #[inline]
    pub const fn directed_edges(&self) -> Option<&DirectedEdgeStar> {
        match &self.edges {
            NodeStar::DirectedEdges(s) => Some(s),
            _ => None,
        }
    }

    /// Returns a mutable reference to the [`DirectedEdgeStar`] if this node stores one.
    #[inline]
    pub fn directed_edges_mut(&mut self) -> Option<&mut DirectedEdgeStar> {
        match &mut self.edges {
            NodeStar::DirectedEdges(s) => Some(s),
            _ => None,
        }
    }

    /// Adds an [`EdgeEndId`] to this node's [`EdgeEndStar`], validating coordinate agreement
    /// and updating Z averaging (`Node::add`).
    pub fn add_edge_end(&mut self, id: EdgeEndId, ee: &EdgeEnd) -> GeosResult<()> {
        if !ee.coordinate().equals_2d(&self.coord) {
            return Err(GeosError::illegal_argument(format!(
                "EdgeEnd with coordinate {} invalid for node {}",
                ee.coordinate(),
                self.coord
            )));
        }
        let z = ee.coordinate().z;
        match &mut self.edges {
            NodeStar::EdgeEnds(star) => {
                star.insert_edge_end(id, ee);
            }
            NodeStar::None => {
                let mut star = EdgeEndStar::new();
                star.insert_edge_end(id, ee);
                self.edges = NodeStar::EdgeEnds(star);
            }
            NodeStar::DirectedEdges(_) => {
                return Err(GeosError::illegal_state(
                    "Cannot add non-directed EdgeEnd to a DirectedEdgeStar node",
                ));
            }
        }
        self.add_z(z);
        Ok(())
    }

    /// Adds a [`DirectedEdgeId`] to this node's [`DirectedEdgeStar`], validating coordinate
    /// agreement and updating Z averaging (`Node::add`).
    pub fn add_directed_edge(&mut self, id: DirectedEdgeId, de: &DirectedEdge) -> GeosResult<()> {
        if !de.coordinate().equals_2d(&self.coord) {
            return Err(GeosError::illegal_argument(format!(
                "EdgeEnd with coordinate {} invalid for node {}",
                de.coordinate(),
                self.coord
            )));
        }
        let z = de.coordinate().z;
        match &mut self.edges {
            NodeStar::DirectedEdges(star) => {
                star.insert_directed_edge(id, de);
            }
            NodeStar::None => {
                let mut star = DirectedEdgeStar::new();
                star.insert_directed_edge(id, de);
                self.edges = NodeStar::DirectedEdges(star);
            }
            NodeStar::EdgeEnds(_) => {
                return Err(GeosError::illegal_state(
                    "Cannot add DirectedEdge to an EdgeEndStar node",
                ));
            }
        }
        self.add_z(z);
        Ok(())
    }

    /// Merges the label of `other` into this node's label (`Node::mergeLabel(const Node&)`).
    pub fn merge_label_node(&mut self, other: &Self) {
        debug_assert!(!other.component.label.is_null());
        self.merge_label(&other.component.label);
    }

    /// Merges `label2` into this node's label (`Node::mergeLabel(const Label&)`).
    pub fn merge_label(&mut self, label2: &Label) {
        for i in 0..2 {
            let loc = self.compute_merged_location(label2, i);
            let this_loc = self.component.label.get_on(i);
            if this_loc == Location::None {
                self.component.label.set_on(i, loc);
            }
        }
    }

    /// Sets this node's `ON` location for `arg_index` (`Node::setLabel(uint8_t, Location)`).
    pub fn set_label_for_geom(&mut self, arg_index: usize, on_location: Location) {
        if self.component.label.is_null() {
            self.component.label = Label::with_geom_on(arg_index, on_location);
        } else {
            self.component.label.set_on(arg_index, on_location);
        }
    }

    /// Toggles this node's location for `arg_index` obeying the mod-2 boundary rule
    /// (`Node::setLabelBoundary`).
    pub fn set_label_boundary(&mut self, arg_index: usize) {
        let loc = self.component.label.get_on(arg_index);
        let new_loc = match loc {
            Location::Boundary => Location::Interior,
            Location::Interior => Location::Boundary,
            Location::Exterior | Location::None => Location::Boundary,
        };
        self.component.label.set_on(arg_index, new_loc);
    }

    /// Computes the merged location for `elt_index` between this node's label and `label2`
    /// (`Node::computeMergedLocation`).
    pub fn compute_merged_location(&self, label2: &Label, elt_index: usize) -> Location {
        let mut loc = self.component.label.get_on(elt_index);
        if !label2.is_null_for(elt_index) {
            let n_loc = label2.get_on(elt_index);
            if loc != Location::Boundary {
                loc = n_loc;
            }
        }
        loc
    }

    /// Records a finite Z ordinate, updating `self.coord.z` to the average of distinct Z values
    /// (`Node::addZ`).
    pub fn add_z(&mut self, z: f64) {
        if z.is_nan() {
            return;
        }
        if self.zvals.contains(&z) {
            return;
        }
        self.zvals.push(z);
        self.ztot += z;
        self.coord.z = self.ztot / (self.zvals.len() as f64);
    }

    /// Returns the distinct finite Z ordinates recorded at this node (`Node::getZ`).
    #[inline]
    pub fn z_values(&self) -> &[f64] {
        &self.zvals
    }

    /// Returns `true` if any incident directed edge's parent [`Edge`] is marked `is_in_result`
    /// (`Node::isIncidentEdgeInResult`).
    pub fn is_incident_edge_in_result(
        &self,
        edges: &[Edge],
        directed_edges: &[DirectedEdge],
    ) -> bool {
        let Some(star) = self.directed_edges() else {
            return false;
        };
        star.iter()
            .any(|de_id| edges[directed_edges[de_id.0].edge().0].is_in_result())
    }

    /// Formats this node matching GEOS `Node::print`.
    pub fn print(&self) -> String {
        self.to_string()
    }
}

impl GraphComponent for Node {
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
        self.component.label.geometry_count() == 1
    }

    /// Basic nodes do not compute IMs (`Node::computeIM`).
    #[inline]
    fn compute_im(&self, _im: &mut IntersectionMatrix) {}
}

impl fmt::Display for Node {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "Node\n  POINT({})\n  lbl: {}",
            self.coord, self.component.label
        )
    }
}

// ============================================================================
// NodeFactory
// ============================================================================

/// Factory creating [`Node`] instances (`geos::geomgraph::NodeFactory`).
pub trait NodeFactory {
    /// Creates a new [`Node`] at `coord`.
    fn create_node(&self, coord: Coordinate) -> Node;

    /// Returns the [`NodeStarKind`] created by this factory.
    fn star_kind(&self) -> NodeStarKind;
}

/// Default [`NodeFactory`] creating bare nodes with [`NodeStar::None`].
#[derive(Debug, Clone, Copy, Default)]
pub struct DefaultNodeFactory;

impl NodeFactory for DefaultNodeFactory {
    #[inline]
    fn create_node(&self, coord: Coordinate) -> Node {
        Node::bare(coord)
    }

    #[inline]
    fn star_kind(&self) -> NodeStarKind {
        NodeStarKind::None
    }
}

/// [`NodeFactory`] creating nodes with [`DirectedEdgeStar`] (matching `BufferNodeFactory`).
#[derive(Debug, Clone, Copy, Default)]
pub struct DirectedNodeFactory;

impl NodeFactory for DirectedNodeFactory {
    #[inline]
    fn create_node(&self, coord: Coordinate) -> Node {
        Node::with_directed_edges(coord)
    }

    #[inline]
    fn star_kind(&self) -> NodeStarKind {
        NodeStarKind::DirectedEdges
    }
}

/// [`NodeFactory`] creating nodes with [`EdgeEndStar`].
#[derive(Debug, Clone, Copy, Default)]
pub struct EdgeEndNodeFactory;

impl NodeFactory for EdgeEndNodeFactory {
    #[inline]
    fn create_node(&self, coord: Coordinate) -> Node {
        Node::with_edge_ends(coord)
    }

    #[inline]
    fn star_kind(&self) -> NodeStarKind {
        NodeStarKind::EdgeEnds
    }
}

// ============================================================================
// NodeMap
// ============================================================================

/// Safe arena-indexed map of [`Node`]s ordered deterministically by 2D `(x, y)` coordinate
/// (`geos::geomgraph::NodeMap`).
#[derive(Debug, Clone)]
pub struct NodeMap {
    nodes: Vec<Node>,
    coord_map: BTreeMap<CoordKey2D, NodeId>,
    star_kind: NodeStarKind,
}

impl Default for NodeMap {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl NodeMap {
    /// Creates an empty `NodeMap` using [`NodeStarKind::None`] (default [`NodeFactory`]).
    #[inline]
    pub const fn new() -> Self {
        Self::with_star_kind(NodeStarKind::None)
    }

    /// Creates an empty `NodeMap` configured with `star_kind`.
    #[inline]
    pub const fn with_star_kind(star_kind: NodeStarKind) -> Self {
        Self {
            nodes: Vec::new(),
            coord_map: BTreeMap::new(),
            star_kind,
        }
    }

    /// Creates an empty `NodeMap` using the star kind of `factory`.
    #[inline]
    pub fn with_factory(factory: &impl NodeFactory) -> Self {
        Self::with_star_kind(factory.star_kind())
    }

    /// Returns the [`NodeStarKind`] used when creating new nodes.
    #[inline]
    pub const fn star_kind(&self) -> NodeStarKind {
        self.star_kind
    }

    /// Adds a node for `coord` if not already present (merging Z if already present),
    /// returning its [`NodeId`].
    pub fn add_node_coord(&mut self, coord: Coordinate) -> NodeId {
        let key = CoordKey2D::from_coord(&coord);
        if let Some(&id) = self.coord_map.get(&key) {
            self.nodes[id.0].add_z(coord.z);
            return id;
        }
        let id = NodeId(self.nodes.len());
        let node = Node::new(coord, NodeStar::from_kind(self.star_kind));
        self.nodes.push(node);
        self.coord_map.insert(key, id);
        id
    }

    /// Adds `node` if no node exists at its coordinate, or merges its label into the
    /// existing node (`NodeMap::addNode(Node*)`), returning the [`NodeId`].
    pub fn add_node(&mut self, node: Node) -> NodeId {
        let key = CoordKey2D::from_coord(node.coordinate());
        if let Some(&id) = self.coord_map.get(&key) {
            self.nodes[id.0].merge_label_node(&node);
            return id;
        }
        let id = NodeId(self.nodes.len());
        self.nodes.push(node);
        self.coord_map.insert(key, id);
        id
    }

    /// Finds the [`NodeId`] at 2D coordinate `coord`, if present.
    #[inline]
    pub fn find(&self, coord: &impl Coord) -> Option<NodeId> {
        let key = CoordKey2D::from_coord(coord);
        self.coord_map.get(&key).copied()
    }

    /// Gets a [`Node`] by [`NodeId`].
    #[inline]
    pub fn get(&self, id: NodeId) -> Option<&Node> {
        self.nodes.get(id.0)
    }

    /// Gets a mutable [`Node`] by [`NodeId`].
    #[inline]
    pub fn get_mut(&mut self, id: NodeId) -> Option<&mut Node> {
        self.nodes.get_mut(id.0)
    }

    /// Returns the number of nodes in the map.
    #[inline]
    pub fn len(&self) -> usize {
        self.nodes.len()
    }

    /// Returns `true` if the map contains no nodes.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }

    /// Returns the raw slice of nodes in insertion order.
    #[inline]
    pub fn nodes(&self) -> &[Node] {
        &self.nodes
    }

    /// Returns a mutable slice of nodes in insertion order.
    #[inline]
    pub fn nodes_mut(&mut self) -> &mut [Node] {
        &mut self.nodes
    }

    /// Iterates [`NodeId`]s in deterministic 2D coordinate order (matching C++ `std::map`).
    #[inline]
    pub fn iter_ids(&self) -> impl Iterator<Item = NodeId> + '_ {
        self.coord_map.values().copied()
    }

    /// Iterates `(NodeId, &Node)` pairs in deterministic 2D coordinate order.
    #[inline]
    pub fn iter(&self) -> impl Iterator<Item = (NodeId, &Node)> + '_ {
        self.coord_map
            .values()
            .copied()
            .map(|id| (id, &self.nodes[id.0]))
    }

    /// Collects all [`NodeId`]s in coordinate order whose label for `geom_index` is `Boundary`
    /// (`NodeMap::getBoundaryNodes`).
    pub fn boundary_nodes(&self, geom_index: usize) -> Vec<NodeId> {
        self.iter()
            .filter_map(|(id, node)| {
                if node.label().get_on(geom_index) == Location::Boundary {
                    Some(id)
                } else {
                    None
                }
            })
            .collect()
    }

    /// Formats all nodes in coordinate order matching GEOS `NodeMap::print`.
    pub fn print(&self) -> String {
        let mut out = String::new();
        for (_, node) in self.iter() {
            out.push_str(&node.print());
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateSequence;
    use crate::noding::geomgraph::edge::EdgeId;

    #[test]
    fn node_z_averaging_and_label_merging() {
        let mut n = Node::bare(Coordinate::new_xyz(1.0, 2.0, 10.0));
        assert_eq!(n.coordinate().z, 10.0);
        n.add_z(f64::NAN);
        n.add_z(10.0); // duplicate ignored
        assert_eq!(n.z_values(), &[10.0]);
        n.add_z(20.0);
        assert_eq!(n.z_values(), &[10.0, 20.0]);
        assert!((n.coordinate().z - 15.0).abs() < 1e-12);

        n.set_label_for_geom(0, Location::Interior);
        assert!(n.is_isolated());
        n.set_label_boundary(0);
        assert_eq!(n.label().get_on(0), Location::Boundary);
        n.set_label_boundary(0);
        assert_eq!(n.label().get_on(0), Location::Interior);

        let mut other = Node::bare(Coordinate::new(1.0, 2.0));
        other.set_label_for_geom(1, Location::Boundary);
        n.merge_label_node(&other);
        assert!(!n.is_isolated());
        assert_eq!(n.label().get_on(0), Location::Interior);
        assert_eq!(n.label().get_on(1), Location::Boundary);
    }

    #[test]
    fn node_map_deterministic_ordering_and_boundary_nodes() {
        let mut map = NodeMap::with_factory(&DirectedNodeFactory);
        let id_b = map.add_node_coord(Coordinate::new_xyz(5.0, 0.0, 1.0));
        let id_a = map.add_node_coord(Coordinate::new_xyz(1.0, 3.0, 2.0));
        let id_a_dup = map.add_node_coord(Coordinate::new_xyz(1.0, 3.0, 4.0));
        assert_eq!(id_a, id_a_dup);
        assert!((map.get(id_a).unwrap().coordinate().z - 3.0).abs() < 1e-12);

        map.get_mut(id_b)
            .unwrap()
            .set_label_for_geom(0, Location::Boundary);

        let ordered: Vec<NodeId> = map.iter_ids().collect();
        assert_eq!(ordered, vec![id_a, id_b]);
        assert_eq!(map.boundary_nodes(0), vec![id_b]);
    }

    #[test]
    fn directed_edge_star_ccw_order_next_cw_and_side_propagation() {
        // Two perpendicular area edges meeting at origin (0, 0):
        // Edge 0: (0,0) -> (10,0) with Left=Interior, Right=Exterior (geom 0)
        // Edge 1: (0,0) -> (0,10) with Left=Exterior, Right=Interior (geom 0)
        let e0 = Edge::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]),
            Label::with_geom_area(
                0,
                Location::Boundary,
                Location::Interior,
                Location::Exterior,
            ),
        );
        let e1 = Edge::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(0.0, 10.0),
            ]),
            Label::with_geom_area(
                0,
                Location::Boundary,
                Location::Exterior,
                Location::Interior,
            ),
        );
        // Edge 2 from geom 1 lying at 45 degrees inside the quadrant
        let e2 = Edge::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 5.0),
            ]),
            Label::with_geom_area(
                1,
                Location::Boundary,
                Location::Interior,
                Location::Exterior,
            ),
        );

        let mut des = vec![
            DirectedEdge::new(EdgeId(0), &e0, true).unwrap(),
            DirectedEdge::new(EdgeId(1), &e1, true).unwrap(),
            DirectedEdge::new(EdgeId(2), &e2, true).unwrap(),
        ];

        let mut star = DirectedEdgeStar::new();
        star.insert_directed_edge(DirectedEdgeId(1), &des[1]);
        star.insert_directed_edge(DirectedEdgeId(2), &des[2]);
        star.insert_directed_edge(DirectedEdgeId(0), &des[0]);

        let ordered: Vec<DirectedEdgeId> = star.iter().collect();
        assert_eq!(
            ordered,
            vec![DirectedEdgeId(0), DirectedEdgeId(2), DirectedEdgeId(1)]
        );
        assert_eq!(star.next_cw(&des[0].order_key()), Some(DirectedEdgeId(1)));
        assert_eq!(star.next_cw(&des[2].order_key()), Some(DirectedEdgeId(0)));
        assert_eq!(star.rightmost_edge(&des), Some(DirectedEdgeId(0)));

        // Propagate geom 0 side labels onto Edge 2 (which lies in geom 0's interior)
        star.propagate_side_labels(0, &mut des).unwrap();
        assert_eq!(des[2].label().get_on(0), Location::Interior);
        assert_eq!(
            des[2].label().get_location(0, Position::Left),
            Location::Interior
        );
        assert_eq!(
            des[2].label().get_location(0, Position::Right),
            Location::Interior
        );
    }
}
