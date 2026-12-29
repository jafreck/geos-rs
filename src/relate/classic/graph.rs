//! Legacy topology-graph components for [`crate::relate::classic::RelateOp`] matching GEOS 3.15.1:
//! - [`EdgeEndBuilder`] (`include/geos/operation/relate/EdgeEndBuilder.h`, `.cpp`)
//! - [`EdgeEndBundle`] (`include/geos/operation/relate/EdgeEndBundle.h`, `.cpp`)
//! - [`EdgeEndBundleStar`] (`include/geos/operation/relate/EdgeEndBundleStar.h`, `.cpp`)
//! - [`RelateNode`] (`include/geos/operation/relate/RelateNode.h`, `.cpp`)
//! - [`RelateNodeFactory`] (`include/geos/operation/relate/RelateNodeFactory.h`, `.cpp`)
//! - [`RelateNodeMap`] (arena-backed `NodeMap(RelateNodeFactory::instance())`)
//! - [`RelateNodeGraph`] (`include/geos/operation/relate/RelateNodeGraph.h`, `.cpp`)

use std::collections::BTreeMap;
use std::fmt;
use std::sync::Arc;

use crate::algorithm::SimplePointInAreaLocator;
use crate::core::{
    BoundaryNodeRule, Coord, CoordKey2D, Coordinate, CoordinateXY, Dimension, GeosError,
    GeosResult, IntersectionMatrix, Location, Position, Quadrant,
};
use crate::noding::geomgraph::{
    Edge, EdgeEnd, EdgeEndOrderKey, EdgeId, EdgeIntersection, GeometryGraph, GraphComponent,
    GraphComponentData, Label, NodeId,
};

// ============================================================================
// EdgeEndBuilder
// ============================================================================

/// Computes the [`EdgeEnd`] objects which arise from noded [`Edge`]s
/// (`geos::operation::relate::EdgeEndBuilder`).
#[derive(Debug, Clone, Copy, Default)]
pub struct EdgeEndBuilder;

impl EdgeEndBuilder {
    /// Creates a new `EdgeEndBuilder`.
    #[inline]
    pub const fn new() -> Self {
        Self
    }

    /// Computes stub [`EdgeEnd`]s for all intersections on every edge in `edges`.
    ///
    /// Mirrors `EdgeEndBuilder::computeEdgeEnds(std::vector<Edge*>*)`.
    pub fn compute_edge_ends(edges: &mut [Edge]) -> GeosResult<Vec<EdgeEnd>> {
        let mut out = Vec::new();
        for (idx, edge) in edges.iter_mut().enumerate() {
            Self::compute_edge_ends_for_edge(Some(EdgeId(idx)), edge, &mut out)?;
        }
        Ok(out)
    }

    /// Creates stub [`EdgeEnd`]s for all intersections on `edge` (adding endpoints first)
    /// and appends them to `out`.
    ///
    /// Mirrors `EdgeEndBuilder::computeEdgeEnds(Edge*, std::vector<std::unique_ptr<EdgeEnd>>&)`.
    pub fn compute_edge_ends_for_edge(
        edge_id: Option<EdgeId>,
        edge: &mut Edge,
        out: &mut Vec<EdgeEnd>,
    ) -> GeosResult<()> {
        let pts = Arc::clone(edge.coordinates());
        {
            let ei_list = edge.edge_intersection_list_mut();
            ei_list.add_endpoints(&pts);
            ei_list.sort();
        }

        let eis = edge.edge_intersection_list().sorted_view();
        if eis.is_empty() {
            return Ok(());
        }

        for idx in 0..eis.len() {
            let ei_prev = if idx > 0 { Some(&eis[idx - 1]) } else { None };
            let ei_curr = &eis[idx];
            let ei_next = eis.get(idx + 1);
            Self::create_edge_end_for_prev(edge_id, edge, out, ei_curr, ei_prev)?;
            Self::create_edge_end_for_next(edge_id, edge, out, ei_curr, ei_next)?;
        }

        Ok(())
    }

    /// Creates a stub [`EdgeEnd`] for the edge before intersection `ei_curr`.
    ///
    /// Oriented opposite to its parent edge, so side locations in the label are flipped.
    fn create_edge_end_for_prev(
        edge_id: Option<EdgeId>,
        edge: &Edge,
        out: &mut Vec<EdgeEnd>,
        ei_curr: &EdgeIntersection,
        ei_prev: Option<&EdgeIntersection>,
    ) -> GeosResult<()> {
        let mut i_prev = ei_curr.segment_index;
        if ei_curr.dist == 0.0 {
            // If at the start of the edge there is no previous edge.
            if i_prev == 0 {
                return Ok(());
            }
            i_prev -= 1;
        }
        let mut p_prev = edge.coordinate(i_prev);
        // If prev intersection is past the previous vertex, use it instead.
        if let Some(prev) = ei_prev {
            if prev.segment_index >= i_prev {
                p_prev = prev.coord;
            }
        }
        let mut label = *edge.label();
        // Since edge stub is oriented opposite to its parent edge, flip sides for edge label.
        label.flip();
        let ee = EdgeEnd::new(edge_id, ei_curr.coord, p_prev, label)?;
        out.push(ee);
        Ok(())
    }

    /// Creates a stub [`EdgeEnd`] for the edge after intersection `ei_curr`.
    fn create_edge_end_for_next(
        edge_id: Option<EdgeId>,
        edge: &Edge,
        out: &mut Vec<EdgeEnd>,
        ei_curr: &EdgeIntersection,
        ei_next: Option<&EdgeIntersection>,
    ) -> GeosResult<()> {
        let i_next = ei_curr.segment_index + 1;
        // If there is no next edge there is nothing to do.
        if i_next >= edge.num_points() && ei_next.is_none() {
            return Ok(());
        }
        let p_next = if let Some(next) = ei_next {
            if next.segment_index == ei_curr.segment_index {
                next.coord
            } else if i_next < edge.num_points() {
                edge.coordinate(i_next)
            } else {
                return Ok(());
            }
        } else {
            edge.coordinate(i_next)
        };
        let ee = EdgeEnd::new(edge_id, ei_curr.coord, p_next, *edge.label())?;
        out.push(ee);
        Ok(())
    }
}

// ============================================================================
// EdgeEndBundle
// ============================================================================

/// A collection of [`EdgeEnd`] objects which originate at the same point and have the
/// same direction (`geos::operation::relate::EdgeEndBundle`).
#[derive(Debug, Clone)]
pub struct EdgeEndBundle {
    base: EdgeEnd,
    edge_ends: Vec<EdgeEnd>,
}

impl EdgeEndBundle {
    /// Creates a new `EdgeEndBundle` initialized with its first [`EdgeEnd`].
    pub fn new(e: EdgeEnd) -> Self {
        let base = e.clone();
        Self {
            base,
            edge_ends: vec![e],
        }
    }

    /// Returns the underlying representative [`EdgeEnd`].
    #[inline]
    pub const fn base(&self) -> &EdgeEnd {
        &self.base
    }

    /// Returns all bundled [`EdgeEnd`]s.
    #[inline]
    pub fn edge_ends(&self) -> &[EdgeEnd] {
        &self.edge_ends
    }

    /// Appends a parallel [`EdgeEnd`] originating at the same point to this bundle.
    #[inline]
    pub fn insert(&mut self, e: EdgeEnd) {
        debug_assert!(self.base.coordinate().equals_2d(e.coordinate()));
        debug_assert_eq!(self.base.compare_direction(&e), 0);
        self.edge_ends.push(e);
    }

    /// Returns the origin coordinate `p0`.
    #[inline]
    pub const fn coordinate(&self) -> &Coordinate {
        self.base.coordinate()
    }

    /// Returns the directed second coordinate `p1`.
    #[inline]
    pub const fn directed_coordinate(&self) -> &Coordinate {
        self.base.directed_coordinate()
    }

    /// Returns the parent [`EdgeId`] of the first bundled edge end, if any.
    #[inline]
    pub const fn edge(&self) -> Option<EdgeId> {
        self.base.edge()
    }

    /// Returns the originating [`NodeId`], if attached to a node.
    #[inline]
    pub const fn node(&self) -> Option<NodeId> {
        self.base.node()
    }

    /// Sets the originating [`NodeId`].
    #[inline]
    pub fn set_node(&mut self, node: NodeId) {
        self.base.set_node(node);
    }

    /// Returns the [`Quadrant`] of this bundle's direction.
    #[inline]
    pub const fn quadrant(&self) -> Quadrant {
        self.base.quadrant()
    }

    /// Returns `dx = p1.x - p0.x`.
    #[inline]
    pub const fn dx(&self) -> f64 {
        self.base.dx()
    }

    /// Returns `dy = p1.y - p0.y`.
    #[inline]
    pub const fn dy(&self) -> f64 {
        self.base.dy()
    }

    /// Returns the angular [`EdgeEndOrderKey`] for sorting around the node.
    #[inline]
    pub fn order_key(&self) -> EdgeEndOrderKey {
        self.base.order_key()
    }

    /// Returns the computed summary [`Label`] for this bundle.
    #[inline]
    pub const fn label(&self) -> &Label {
        self.base.label()
    }

    /// Returns a mutable reference to the computed summary [`Label`].
    #[inline]
    pub fn label_mut(&mut self) -> &mut Label {
        self.base.label_mut()
    }

    /// Replaces the computed summary [`Label`].
    #[inline]
    pub fn set_label(&mut self, label: Label) {
        self.base.set_label(label);
    }

    /// Computes the overall merged [`Label`] (`ON` and, if any edge is areal, `LEFT`/`RIGHT`)
    /// for all bundled [`EdgeEnd`]s (`EdgeEndBundle::computeLabel`).
    pub fn compute_label(&mut self, boundary_node_rule: BoundaryNodeRule) {
        let is_area = self.edge_ends.iter().any(|e| e.label().is_area());
        if is_area {
            self.base.set_label(Label::with_area(
                Location::None,
                Location::None,
                Location::None,
            ));
        } else {
            self.base.set_label(Label::with_on(Location::None));
        }

        for i in 0..2 {
            self.compute_label_on(i, boundary_node_rule);
            if is_area {
                self.compute_label_sides(i);
            }
        }
    }

    /// Computes the overall `ON` location for `geom_index` (`0` or `1`) across all bundled edges.
    fn compute_label_on(&mut self, geom_index: usize, boundary_node_rule: BoundaryNodeRule) {
        let mut boundary_count = 0i32;
        let mut found_interior = false;

        for e in &self.edge_ends {
            let loc = e.label().get_on(geom_index);
            if loc == Location::Boundary {
                boundary_count += 1;
            }
            if loc == Location::Interior {
                found_interior = true;
            }
        }

        let mut loc = Location::None;
        if found_interior {
            loc = Location::Interior;
        }
        if boundary_count > 0 {
            loc = GeometryGraph::determine_boundary_with_rule(boundary_node_rule, boundary_count);
        }
        self.base.label_mut().set_on(geom_index, loc);
    }

    /// Computes the summary `LEFT` and `RIGHT` side locations for `geom_index`.
    fn compute_label_sides(&mut self, geom_index: usize) {
        self.compute_label_side(geom_index, Position::Left);
        self.compute_label_side(geom_index, Position::Right);
    }

    /// Computes the summary location for `(geom_index, side)` using the interior-primacy rule.
    fn compute_label_side(&mut self, geom_index: usize, side: Position) {
        let mut side_loc = None;
        for e in &self.edge_ends {
            if e.label().is_area() {
                let loc = e.label().get_location(geom_index, side);
                if loc == Location::Interior {
                    self.base
                        .label_mut()
                        .set_location(geom_index, side, Location::Interior);
                    return;
                } else if loc == Location::Exterior {
                    side_loc = Some(Location::Exterior);
                }
            }
        }
        if let Some(loc) = side_loc {
            self.base.label_mut().set_location(geom_index, side, loc);
        }
    }

    /// Updates `im` with the contribution from this bundle's computed label
    /// (`EdgeEndBundle::updateIM`).
    #[inline]
    pub fn update_im(&self, im: &mut IntersectionMatrix) {
        Edge::update_im_from_label(self.base.label(), im);
    }

    /// Formats this bundle matching GEOS `EdgeEndBundle::print`.
    pub fn print(&self) -> String {
        self.to_string()
    }
}

impl fmt::Display for EdgeEndBundle {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "EdgeEndBundle--> Label: {}", self.base.label())?;
        for e in &self.edge_ends {
            writeln!(f, "{}", e.print())?;
        }
        Ok(())
    }
}

// ============================================================================
// EdgeEndBundleStar
// ============================================================================

/// An ordered CCW star of [`EdgeEndBundle`] objects around a [`RelateNode`]
/// (`geos::operation::relate::EdgeEndBundleStar`, extending `geos::geomgraph::EdgeEndStar`).
#[derive(Debug, Clone, Default)]
pub struct EdgeEndBundleStar {
    edge_map: BTreeMap<EdgeEndOrderKey, EdgeEndBundle>,
    pt_in_area_location: [Location; 2],
}

impl EdgeEndBundleStar {
    /// Creates a new empty `EdgeEndBundleStar`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            edge_map: BTreeMap::new(),
            pt_in_area_location: [Location::None, Location::None],
        }
    }

    /// Inserts an [`EdgeEnd`] in CCW order around the star.
    ///
    /// If a parallel [`EdgeEndBundle`] already exists for the same direction, `e` is
    /// appended to that bundle; otherwise a new bundle is created.
    pub fn insert(&mut self, e: EdgeEnd) {
        let key = e.order_key();
        if let Some(bundle) = self.edge_map.get_mut(&key) {
            bundle.insert(e);
        } else {
            self.edge_map.insert(key, EdgeEndBundle::new(e));
        }
    }

    /// Returns the number of distinct-direction bundles in this star.
    #[inline]
    pub fn degree(&self) -> usize {
        self.edge_map.len()
    }

    /// Returns `true` if this star contains no bundles.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.edge_map.is_empty()
    }

    /// Returns the node coordinate from the first bundle in the star, or `None` if empty.
    #[inline]
    pub fn coordinate(&self) -> Option<CoordinateXY> {
        self.edge_map.keys().next().map(EdgeEndOrderKey::origin)
    }

    /// Looks up the [`EdgeEndBundle`] matching direction `key`.
    #[inline]
    pub fn find(&self, key: &EdgeEndOrderKey) -> Option<&EdgeEndBundle> {
        self.edge_map.get(key)
    }

    /// Looks up a mutable [`EdgeEndBundle`] matching direction `key`.
    #[inline]
    pub fn find_mut(&mut self, key: &EdgeEndOrderKey) -> Option<&mut EdgeEndBundle> {
        self.edge_map.get_mut(key)
    }

    /// Returns the next [`EdgeEndBundle`] in clockwise order after `key`.
    pub fn next_cw(&self, key: &EdgeEndOrderKey) -> Option<&EdgeEndBundle> {
        if !self.edge_map.contains_key(key) {
            return None;
        }
        if let Some((_, prev)) = self.edge_map.range(..*key).next_back() {
            Some(prev)
        } else {
            self.edge_map.values().next_back()
        }
    }

    /// Iterates [`EdgeEndBundle`]s in CCW order starting from the positive X-axis.
    #[inline]
    pub fn iter(&self) -> impl DoubleEndedIterator<Item = &EdgeEndBundle> + Clone + '_ {
        self.edge_map.values()
    }

    /// Iterates mutable [`EdgeEndBundle`]s in CCW order starting from the positive X-axis.
    #[inline]
    pub fn iter_mut(&mut self) -> impl DoubleEndedIterator<Item = &mut EdgeEndBundle> + '_ {
        self.edge_map.values_mut()
    }

    /// Computes labels for all bundles in this star, propagates area side labels for both
    /// geometries, and resolves any remaining null labels via point-in-area location
    /// (`EdgeEndStar::computeLabelling`).
    pub fn compute_labelling(&mut self, geom_graphs: &[&GeometryGraph<'_>]) -> GeosResult<()> {
        let bnr = geom_graphs
            .first()
            .map_or(BoundaryNodeRule::OGC_SFS, |gg| gg.boundary_node_rule());
        self.compute_edge_end_labels(bnr);

        self.propagate_side_labels(0)?;
        self.propagate_side_labels(1)?;

        // Detect dimensional collapse edges (line edges labelled BOUNDARY).
        let mut has_dim_collapse = [false, false];
        for bundle in self.edge_map.values() {
            let lbl = bundle.label();
            for (geomi, flag) in has_dim_collapse.iter_mut().enumerate() {
                if lbl.is_line_for(geomi) && lbl.get_on(geomi) == Location::Boundary {
                    *flag = true;
                }
            }
        }

        // Resolve remaining null labels using cached point-in-area location.
        for bundle in self.edge_map.values_mut() {
            let p = *bundle.coordinate();
            for (geomi, &collapsed) in has_dim_collapse.iter().enumerate() {
                if bundle.label().is_any_null(geomi) {
                    let loc = if collapsed {
                        Location::Exterior
                    } else {
                        Self::locate_in_area_cached(
                            &mut self.pt_in_area_location,
                            geomi,
                            &p,
                            geom_graphs,
                        )
                    };
                    bundle.label_mut().set_all_locations_if_null(geomi, loc);
                }
            }
        }

        Ok(())
    }

    /// Computes the summary label on every bundle using `boundary_node_rule`.
    pub fn compute_edge_end_labels(&mut self, boundary_node_rule: BoundaryNodeRule) {
        for bundle in self.edge_map.values_mut() {
            bundle.compute_label(boundary_node_rule);
        }
    }

    /// Propagates area side labels around the star for `geom_index` (`0` or `1`)
    /// (`EdgeEndStar::propagateSideLabels`).
    pub fn propagate_side_labels(&mut self, geom_index: usize) -> GeosResult<()> {
        let mut start_loc = Location::None;
        for bundle in self.edge_map.values() {
            let lbl = bundle.label();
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
        for bundle in self.edge_map.values_mut() {
            let coord = *bundle.coordinate();
            let lbl = bundle.label_mut();
            if lbl.get_on(geom_index) == Location::None {
                lbl.set_on(geom_index, curr_loc);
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
                    if left_loc == Location::None {
                        return Err(GeosError::topology(format!(
                            "found single null side at {coord}"
                        )));
                    }
                    curr_loc = left_loc;
                } else {
                    if left_loc != Location::None {
                        return Err(GeosError::topology(format!(
                            "found single null side at {coord}"
                        )));
                    }
                    lbl.set_location(geom_index, Position::Right, curr_loc);
                    lbl.set_location(geom_index, Position::Left, curr_loc);
                }
            }
        }

        Ok(())
    }

    /// Returns `true` if area labels around this star are topologically consistent for
    /// geometry `0` (`EdgeEndStar::isAreaLabelsConsistent`).
    pub fn is_area_labels_consistent(&mut self, geom_graph: &GeometryGraph<'_>) -> bool {
        self.compute_edge_end_labels(geom_graph.boundary_node_rule());
        self.check_area_labels_consistent(0)
    }

    /// Checks whether area side labels around this star are consistent for `geom_index`
    /// (`EdgeEndStar::checkAreaLabelsConsistent`).
    pub fn check_area_labels_consistent(&self, geom_index: usize) -> bool {
        let Some(last) = self.edge_map.values().next_back() else {
            return true;
        };

        let start_loc = last.label().get_location(geom_index, Position::Left);
        if start_loc == Location::None {
            return false;
        }
        let mut curr_loc = start_loc;

        for bundle in self.edge_map.values() {
            let lbl = bundle.label();
            if !lbl.is_area_for(geom_index) {
                return false;
            }
            let left_loc = lbl.get_location(geom_index, Position::Left);
            let right_loc = lbl.get_location(geom_index, Position::Right);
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

    /// Updates `im` with the contribution from all [`EdgeEndBundle`]s around the node
    /// (`EdgeEndBundleStar::updateIM`).
    pub fn update_im(&self, im: &mut IntersectionMatrix) {
        for bundle in self.edge_map.values() {
            bundle.update_im(im);
        }
    }

    /// Formats this star matching GEOS `EdgeEndStar::print`.
    pub fn print(&self) -> String {
        self.to_string()
    }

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
}

impl fmt::Display for EdgeEndBundleStar {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let coord_str = self
            .coordinate()
            .map_or_else(|| "NaN NaN".to_owned(), |c| c.to_string());
        writeln!(f, "EdgeEndStar:   {coord_str}")?;
        for bundle in self.edge_map.values() {
            write!(f, "{bundle}")?;
        }
        Ok(())
    }
}

// ============================================================================
// RelateNode
// ============================================================================

/// Represents a node in the topological graph used to compute spatial relationships
/// (`geos::operation::relate::RelateNode`, extending `geos::geomgraph::Node`).
#[derive(Debug, Clone)]
pub struct RelateNode {
    component: GraphComponentData,
    coord: Coordinate,
    edges: EdgeEndBundleStar,
    zvals: Vec<f64>,
    ztot: f64,
}

impl RelateNode {
    /// Constructs a new `RelateNode` at `coord` with the given [`EdgeEndBundleStar`].
    pub fn new(coord: Coordinate, edges: EdgeEndBundleStar) -> Self {
        let mut node = Self {
            component: GraphComponentData::with_label(Label::with_geom_on(0, Location::None)),
            coord,
            edges,
            zvals: Vec::new(),
            ztot: 0.0,
        };
        node.add_z(coord.z);
        let edge_zs: Vec<f64> = node.edges.iter().map(|b| b.coordinate().z).collect();
        for z in edge_zs {
            node.add_z(z);
        }
        node
    }

    /// Constructs a new `RelateNode` at `coord` with an empty [`EdgeEndBundleStar`].
    #[inline]
    pub fn with_coord(coord: Coordinate) -> Self {
        Self::new(coord, EdgeEndBundleStar::new())
    }

    /// Returns the node's coordinate (with averaged Z if finite Z values were recorded).
    #[inline]
    pub const fn coordinate(&self) -> &Coordinate {
        &self.coord
    }

    /// Returns a reference to the incident [`EdgeEndBundleStar`].
    #[inline]
    pub const fn edges(&self) -> &EdgeEndBundleStar {
        &self.edges
    }

    /// Returns a mutable reference to the incident [`EdgeEndBundleStar`].
    #[inline]
    pub fn edges_mut(&mut self) -> &mut EdgeEndBundleStar {
        &mut self.edges
    }

    /// Adds an [`EdgeEnd`] to this node's [`EdgeEndBundleStar`], validating coordinate
    /// agreement and updating Z averaging (`Node::add`).
    pub fn add(&mut self, ee: EdgeEnd) -> GeosResult<()> {
        if !ee.coordinate().equals_2d(&self.coord) {
            return Err(GeosError::illegal_argument(format!(
                "EdgeEnd with coordinate {} invalid for node {}",
                ee.coordinate(),
                self.coord
            )));
        }
        let z = ee.coordinate().z;
        self.edges.insert(ee);
        self.add_z(z);
        Ok(())
    }

    /// Adds an [`EdgeEnd`] to this node's star, recording its owning `node_id`.
    pub fn add_with_node_id(&mut self, mut ee: EdgeEnd, node_id: NodeId) -> GeosResult<()> {
        if !ee.coordinate().equals_2d(&self.coord) {
            return Err(GeosError::illegal_argument(format!(
                "EdgeEnd with coordinate {} invalid for node {}",
                ee.coordinate(),
                self.coord
            )));
        }
        ee.set_node(node_id);
        let z = ee.coordinate().z;
        self.edges.insert(ee);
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
            Location::Interior | Location::Exterior | Location::None => Location::Boundary,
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

    /// Records a finite Z ordinate, updating `self.coord.z` to the mean of distinct Z values
    /// (`Node::addZ`).
    pub fn add_z(&mut self, z: f64) {
        if z.is_nan() || self.zvals.contains(&z) {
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

    /// Updates `im` with the contribution from all [`EdgeEndBundle`]s incident on this node
    /// (`RelateNode::updateIMFromEdges`).
    #[inline]
    pub fn update_im_from_edges(&self, im: &mut IntersectionMatrix) {
        self.edges.update_im(im);
    }

    /// Formats this node matching GEOS `Node::print`.
    pub fn print(&self) -> String {
        self.to_string()
    }
}

impl GraphComponent for RelateNode {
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

    /// Updates `im` with this node's 0-dimensional point contribution
    /// (`RelateNode::computeIM`).
    #[inline]
    fn compute_im(&self, im: &mut IntersectionMatrix) {
        im.set_at_least_if_valid(
            self.component.label.get_on(0),
            self.component.label.get_on(1),
            Dimension::P,
        );
    }
}

impl fmt::Display for RelateNode {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "Node\n  POINT({})\n  lbl: {}",
            self.coord, self.component.label
        )
    }
}

// ============================================================================
// RelateNodeFactory
// ============================================================================

/// Factory creating [`RelateNode`] objects backed by [`EdgeEndBundleStar`]
/// (`geos::operation::relate::RelateNodeFactory`).
#[derive(Debug, Clone, Copy, Default)]
pub struct RelateNodeFactory;

impl RelateNodeFactory {
    /// Returns a static reference to the stateless `RelateNodeFactory` singleton
    /// (`RelateNodeFactory::instance`).
    #[inline]
    pub const fn instance() -> &'static Self {
        static INSTANCE: RelateNodeFactory = RelateNodeFactory;
        &INSTANCE
    }

    /// Creates a new [`RelateNode`] at `coord` with an empty [`EdgeEndBundleStar`]
    /// (`RelateNodeFactory::createNode`).
    #[inline]
    pub fn create_node(&self, coord: Coordinate) -> RelateNode {
        RelateNode::with_coord(coord)
    }
}

// ============================================================================
// RelateNodeMap
// ============================================================================

/// Safe arena-indexed map of [`RelateNode`]s ordered deterministically by 2D `(x, y)`
/// coordinate (replacing `geomgraph::NodeMap(RelateNodeFactory::instance())`).
#[derive(Debug, Clone, Default)]
pub struct RelateNodeMap {
    nodes: Vec<RelateNode>,
    coord_map: BTreeMap<CoordKey2D, NodeId>,
    factory: RelateNodeFactory,
}

impl RelateNodeMap {
    /// Creates an empty `RelateNodeMap`.
    #[inline]
    pub const fn new() -> Self {
        Self::with_factory(RelateNodeFactory)
    }

    /// Creates an empty `RelateNodeMap` using `factory`.
    #[inline]
    pub const fn with_factory(factory: RelateNodeFactory) -> Self {
        Self {
            nodes: Vec::new(),
            coord_map: BTreeMap::new(),
            factory,
        }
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
        let node = self.factory.create_node(coord);
        self.nodes.push(node);
        self.coord_map.insert(key, id);
        id
    }

    /// Adds `node` if no node exists at its coordinate, or merges its label into the
    /// existing node (`NodeMap::addNode(Node*)`), returning the [`NodeId`].
    pub fn add_node(&mut self, node: RelateNode) -> NodeId {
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

    /// Adds an [`EdgeEnd`] to the node at its origin coordinate, creating the node if needed
    /// (`NodeMap::add(EdgeEnd*)`).
    pub fn add_edge_end(&mut self, ee: EdgeEnd) -> GeosResult<NodeId> {
        let id = self.add_node_coord(*ee.coordinate());
        self.nodes[id.0].add_with_node_id(ee, id)?;
        Ok(id)
    }

    /// Finds the [`NodeId`] at 2D coordinate `coord`, if present.
    #[inline]
    pub fn find(&self, coord: &impl Coord) -> Option<NodeId> {
        let key = CoordKey2D::from_coord(coord);
        self.coord_map.get(&key).copied()
    }

    /// Gets a [`RelateNode`] by [`NodeId`].
    #[inline]
    pub fn get(&self, id: NodeId) -> Option<&RelateNode> {
        self.nodes.get(id.0)
    }

    /// Gets a mutable [`RelateNode`] by [`NodeId`].
    #[inline]
    pub fn get_mut(&mut self, id: NodeId) -> Option<&mut RelateNode> {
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

    /// Iterates [`NodeId`]s in deterministic 2D coordinate order.
    #[inline]
    pub fn iter_ids(&self) -> impl Iterator<Item = NodeId> + '_ {
        self.coord_map.values().copied()
    }

    /// Iterates `(NodeId, &RelateNode)` pairs in deterministic 2D coordinate order.
    #[inline]
    pub fn iter(&self) -> impl Iterator<Item = (NodeId, &RelateNode)> + '_ {
        self.coord_map
            .values()
            .copied()
            .map(|id| (id, &self.nodes[id.0]))
    }

    /// Collects all [`NodeId`]s in coordinate order whose label for `geom_index` is `Boundary`.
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

// ============================================================================
// RelateNodeGraph
// ============================================================================

/// Simple graph of [`RelateNode`]s and [`EdgeEnd`]s used to determine local topology
/// around nodes (`geos::operation::relate::RelateNodeGraph`).
#[derive(Debug, Clone, Default)]
pub struct RelateNodeGraph {
    nodes: RelateNodeMap,
}

impl RelateNodeGraph {
    /// Creates an empty `RelateNodeGraph`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            nodes: RelateNodeMap::new(),
        }
    }

    /// Returns the underlying [`RelateNodeMap`] (`RelateNodeGraph::getNodeMap`).
    #[inline]
    pub const fn node_map(&self) -> &RelateNodeMap {
        &self.nodes
    }

    /// Returns a mutable reference to the underlying [`RelateNodeMap`].
    #[inline]
    pub fn node_map_mut(&mut self) -> &mut RelateNodeMap {
        &mut self.nodes
    }

    /// Builds the node graph for a single [`GeometryGraph`] (`RelateNodeGraph::build`).
    ///
    /// Precondition: edge intersections on `geom_graph` have been computed.
    pub fn build(&mut self, geom_graph: &mut GeometryGraph<'_>) -> GeosResult<()> {
        // Compute nodes for intersections between previously noded edges.
        self.compute_intersection_nodes(geom_graph, 0);

        // Copy the labelling for nodes in the parent Geometry (overrides intersection labels).
        self.copy_nodes_and_labels(geom_graph, 0);

        // Build EdgeEnds for all intersections.
        let ee_list = EdgeEndBuilder::compute_edge_ends(geom_graph.edges_mut())?;
        self.insert_edge_ends(ee_list)
    }

    /// Inserts nodes for all intersections on the edges of `geom_graph` and labels them
    /// according to their parent edge label (`RelateNodeGraph::computeIntersectionNodes`).
    pub fn compute_intersection_nodes(&mut self, geom_graph: &GeometryGraph<'_>, arg_index: usize) {
        for e in geom_graph.edges() {
            let e_loc = e.label().get_on(arg_index);
            for ei in e.edge_intersection_list().sorted_view().iter() {
                let id = self.nodes.add_node_coord(ei.coord);
                if let Some(n) = self.nodes.get_mut(id) {
                    if e_loc == Location::Boundary {
                        n.set_label_boundary(arg_index);
                    } else if n.label().is_null_for(arg_index) {
                        n.set_label_for_geom(arg_index, Location::Interior);
                    }
                }
            }
        }
    }

    /// Copies all nodes and labels from `geom_graph` into this graph, overriding any
    /// previously computed label for `arg_index` (`RelateNodeGraph::copyNodesAndLabels`).
    pub fn copy_nodes_and_labels(&mut self, geom_graph: &GeometryGraph<'_>, arg_index: usize) {
        for (_, graph_node) in geom_graph.node_map().iter() {
            let id = self.nodes.add_node_coord(*graph_node.coordinate());
            if let Some(new_node) = self.nodes.get_mut(id) {
                new_node.set_label_for_geom(arg_index, graph_node.label().get_on(arg_index));
            }
        }
    }

    /// Inserts a list of [`EdgeEnd`]s into the node map (`RelateNodeGraph::insertEdgeEnds`).
    pub fn insert_edge_ends(&mut self, ee: Vec<EdgeEnd>) -> GeosResult<()> {
        for e in ee {
            self.nodes.add_edge_end(e)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::algorithm::LineIntersector;
    use crate::core::CoordinateSequence;
    use crate::geom::{Geometry, GeometryFactory};

    #[test]
    fn edge_end_builder_creates_prev_and_next_stubs_with_flipped_labels() {
        let mut edge = Edge::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
            ]),
            Label::with_geom_area(
                0,
                Location::Boundary,
                Location::Interior,
                Location::Exterior,
            ),
        );
        // Add an interior intersection on segment 0 at (4, 0) and another on segment 0 at (7, 0)
        edge.edge_intersection_list_mut()
            .add(Coordinate::new(4.0, 0.0), 0, 4.0);
        edge.edge_intersection_list_mut()
            .add(Coordinate::new(7.0, 0.0), 0, 7.0);

        let mut edges = vec![edge];
        let ends = EdgeEndBuilder::compute_edge_ends(&mut edges).unwrap();

        // Intersections after addEndpoints: (0,0), (4,0), (7,0), (10,10)
        // Stubs:
        //  (0,0) -> (4,0) [next]
        //  (4,0) -> (0,0) [prev, flipped]
        //  (4,0) -> (7,0) [next]
        //  (7,0) -> (4,0) [prev, flipped]
        //  (7,0) -> (10,0) [next]
        //  (10,10) -> (10,0) [prev, flipped]
        assert_eq!(ends.len(), 6);
        assert_eq!(ends[0].coordinate().to_xy(), CoordinateXY::new(0.0, 0.0));
        assert_eq!(
            ends[0].directed_coordinate().to_xy(),
            CoordinateXY::new(4.0, 0.0)
        );
        assert_eq!(
            ends[0].label().get_location(0, Position::Left),
            Location::Interior
        );
        assert_eq!(
            ends[0].label().get_location(0, Position::Right),
            Location::Exterior
        );

        assert_eq!(ends[1].coordinate().to_xy(), CoordinateXY::new(4.0, 0.0));
        assert_eq!(
            ends[1].directed_coordinate().to_xy(),
            CoordinateXY::new(0.0, 0.0)
        );
        // Flipped sides on prev stub
        assert_eq!(
            ends[1].label().get_location(0, Position::Left),
            Location::Exterior
        );
        assert_eq!(
            ends[1].label().get_location(0, Position::Right),
            Location::Interior
        );

        assert_eq!(ends[2].coordinate().to_xy(), CoordinateXY::new(4.0, 0.0));
        assert_eq!(
            ends[2].directed_coordinate().to_xy(),
            CoordinateXY::new(7.0, 0.0)
        );
        assert_eq!(ends[3].coordinate().to_xy(), CoordinateXY::new(7.0, 0.0));
        assert_eq!(
            ends[3].directed_coordinate().to_xy(),
            CoordinateXY::new(4.0, 0.0)
        );
        assert_eq!(ends[4].coordinate().to_xy(), CoordinateXY::new(7.0, 0.0));
        assert_eq!(
            ends[4].directed_coordinate().to_xy(),
            CoordinateXY::new(10.0, 0.0)
        );
        assert_eq!(ends[5].coordinate().to_xy(), CoordinateXY::new(10.0, 10.0));
        assert_eq!(
            ends[5].directed_coordinate().to_xy(),
            CoordinateXY::new(10.0, 0.0)
        );
    }

    #[test]
    fn edge_end_bundle_merges_area_interior_primacy_and_boundary_rules() {
        let p0 = Coordinate::new(0.0, 0.0);
        let p1 = Coordinate::new(10.0, 0.0);

        let e_a1 = EdgeEnd::new(
            Some(EdgeId(0)),
            p0,
            p1,
            Label::with_geom_area(
                0,
                Location::Boundary,
                Location::Exterior,
                Location::Interior,
            ),
        )
        .unwrap();
        let e_a2 = EdgeEnd::new(
            Some(EdgeId(1)),
            p0,
            p1,
            Label::with_geom_area(
                0,
                Location::Boundary,
                Location::Interior,
                Location::Exterior,
            ),
        )
        .unwrap();
        let e_b = EdgeEnd::new(
            Some(EdgeId(2)),
            p0,
            p1,
            Label::with_geom_on(1, Location::Interior),
        )
        .unwrap();

        let mut bundle = EdgeEndBundle::new(e_a1);
        bundle.insert(e_a2);
        bundle.insert(e_b);
        assert_eq!(bundle.edge_ends().len(), 3);

        // Under Mod2: 2 boundary edges for geom 0 -> ON becomes Interior; both sides become Interior (interior primacy).
        bundle.compute_label(BoundaryNodeRule::Mod2);
        assert_eq!(bundle.label().get_on(0), Location::Interior);
        assert_eq!(
            bundle.label().get_location(0, Position::Left),
            Location::Interior
        );
        assert_eq!(
            bundle.label().get_location(0, Position::Right),
            Location::Interior
        );
        assert_eq!(bundle.label().get_on(1), Location::Interior);

        // Under EndPoint: 2 boundary edges for geom 0 -> ON stays Boundary.
        bundle.compute_label(BoundaryNodeRule::EndPoint);
        assert_eq!(bundle.label().get_on(0), Location::Boundary);

        // IM update records (Boundary, Interior) -> L for ON
        let mut im = IntersectionMatrix::new();
        bundle.update_im(&mut im);
        assert_eq!(im.get(Location::Boundary, Location::Interior), Dimension::L);
        assert!(bundle.print().contains("EdgeEndBundle-->"));
    }

    #[test]
    fn edge_end_bundle_star_side_propagation_and_conflict_detection() {
        let gf = GeometryFactory::new();
        let poly: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 5.0),
            ]))
            .unwrap()
            .into();
        let gg0 = GeometryGraph::new(0, Some(poly.as_ref())).unwrap();
        let gg1 = GeometryGraph::new(1, Some(line.as_ref())).unwrap();

        let mut star = EdgeEndBundleStar::new();
        // CCW polygon corner at (0,0):
        // (0,0)->(10,0): L=Int, R=Ext
        // (0,0)->(0,10): L=Ext, R=Int
        // Diagonal line (0,0)->(5,5): geom 1 ON=Int
        star.insert(
            EdgeEnd::new(
                None,
                Coordinate::new(0.0, 0.0),
                Coordinate::new(10.0, 0.0),
                Label::with_geom_area(
                    0,
                    Location::Boundary,
                    Location::Interior,
                    Location::Exterior,
                ),
            )
            .unwrap(),
        );
        star.insert(
            EdgeEnd::new(
                None,
                Coordinate::new(0.0, 0.0),
                Coordinate::new(0.0, 10.0),
                Label::with_geom_area(
                    0,
                    Location::Boundary,
                    Location::Exterior,
                    Location::Interior,
                ),
            )
            .unwrap(),
        );
        star.insert(
            EdgeEnd::new(
                None,
                Coordinate::new(0.0, 0.0),
                Coordinate::new(5.0, 5.0),
                Label::with_geom_on(1, Location::Interior),
            )
            .unwrap(),
        );

        star.compute_labelling(&[&gg0, &gg1]).unwrap();
        assert_eq!(star.degree(), 3);

        let diag_key =
            EdgeEndOrderKey::new(CoordinateXY::new(0.0, 0.0), CoordinateXY::new(5.0, 5.0)).unwrap();
        let diag = star.find(&diag_key).unwrap();
        assert_eq!(diag.label().get_on(0), Location::Interior);
        assert_eq!(diag.label().get_on(1), Location::Interior);

        let mut im = IntersectionMatrix::new();
        star.update_im(&mut im);
        assert_eq!(im.get(Location::Interior, Location::Interior), Dimension::L);
        assert_eq!(im.get(Location::Boundary, Location::Exterior), Dimension::L);

        // Conflicting area sides around a node must produce Topology error
        let mut bad_star = EdgeEndBundleStar::new();
        bad_star.insert(
            EdgeEnd::new(
                None,
                Coordinate::new(0.0, 0.0),
                Coordinate::new(1.0, 0.0),
                Label::with_geom_area(
                    0,
                    Location::Boundary,
                    Location::Interior,
                    Location::Exterior,
                ),
            )
            .unwrap(),
        );
        bad_star.insert(
            EdgeEnd::new(
                None,
                Coordinate::new(0.0, 0.0),
                Coordinate::new(0.0, 1.0),
                Label::with_geom_area(
                    0,
                    Location::Boundary,
                    Location::Interior,
                    Location::Exterior,
                ),
            )
            .unwrap(),
        );
        assert!(!bad_star.is_area_labels_consistent(&gg0));
        assert!(bad_star.compute_labelling(&[&gg0, &gg1]).is_err());
    }

    #[test]
    fn relate_node_graph_builds_from_self_intersecting_line() {
        let gf = GeometryFactory::new();
        let bowtie: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(0.0, 10.0),
            ]))
            .unwrap()
            .into();

        let mut gg = GeometryGraph::new(0, Some(bowtie.as_ref())).unwrap();
        let mut li = LineIntersector::new();
        gg.compute_self_nodes(&mut li, true, None);

        let mut rng = RelateNodeGraph::new();
        rng.build(&mut gg).unwrap();

        // Nodes at endpoints (0,0), (0,10) and self-intersection (5,5)
        assert_eq!(rng.node_map().len(), 3);
        let center_id = rng.node_map().find(&CoordinateXY::new(5.0, 5.0)).unwrap();
        let center = rng.node_map().get(center_id).unwrap();
        assert_eq!(center.label().get_on(0), Location::Interior);
        assert_eq!(center.edges().degree(), 4);

        let start_id = rng.node_map().find(&CoordinateXY::new(0.0, 0.0)).unwrap();
        let start = rng.node_map().get(start_id).unwrap();
        assert_eq!(start.label().get_on(0), Location::Boundary);
        assert_eq!(start.edges().degree(), 1);
    }

    #[test]
    fn relate_node_factory_and_z_averaging() {
        let factory = RelateNodeFactory::instance();
        let mut node = factory.create_node(Coordinate::new_xyz(1.0, 2.0, 10.0));
        assert_eq!(node.coordinate().z, 10.0);
        node.add_z(20.0);
        assert!((node.coordinate().z - 15.0).abs() < 1e-12);

        node.set_label_for_geom(0, Location::Interior);
        node.set_label_for_geom(1, Location::Boundary);
        let mut im = IntersectionMatrix::new();
        node.update_im(&mut im);
        assert_eq!(im.get(Location::Interior, Location::Boundary), Dimension::P);
    }
}
