//! Node sections, polygon node conversion, and local node topology for `RelateNG`
//! matching GEOS 3.15.1:
//! - [`PolygonalId`] (safe replacement for `const Geometry*` parent-polygonal tokens)
//! - [`NodeSection`] (`NodeSection.h/.cpp`)
//! - [`PolygonNodeConverter`] (`PolygonNodeConverter.h/.cpp`)
//! - [`RelateNode`] (`RelateNode.h/.cpp`)
//! - [`NodeSections`] (`NodeSections.h/.cpp`)

use std::cmp::Ordering;
use std::fmt;

use crate::algorithm::PolygonNodeTopology;
use crate::core::{CoordKey2D, CoordinateXY, Dimension, Location, Position};

use super::edge::RelateEdge;
use super::topology_computer::{TopologyNode, TopologyNodeSection, TopologyNodeSections};
use super::{GEOM_A, GEOM_B};

// ============================================================================
// PolygonalId
// ============================================================================

/// Safe index identifier distinguishing parent polygonal elements (`Polygon` or
/// `MultiPolygon`) within a `RelateGeometry`, replacing raw `const Geometry*` tokens.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct PolygonalId(pub usize);

// ============================================================================
// NodeSection
// ============================================================================

/// Represents a computed node along with the incident edges on either side of it
/// (`geos::operation::relateng::NodeSection`).
///
/// The edges of an area node are assumed to have CW-shell / CCW-hole orientation.
#[derive(Debug, Clone, PartialEq)]
pub struct NodeSection {
    is_a: bool,
    dim: Dimension,
    id: i32,
    ring_id: i32,
    poly: Option<PolygonalId>,
    is_node_at_vertex: bool,
    v0: Option<CoordinateXY>,
    node_pt: CoordinateXY,
    v1: Option<CoordinateXY>,
}

impl NodeSection {
    /// Creates a new `NodeSection`.
    #[allow(clippy::too_many_arguments)]
    #[inline]
    pub const fn new(
        is_a: bool,
        dim: Dimension,
        id: i32,
        ring_id: i32,
        poly: Option<PolygonalId>,
        is_node_at_vertex: bool,
        v0: Option<CoordinateXY>,
        node_pt: CoordinateXY,
        v1: Option<CoordinateXY>,
    ) -> Self {
        Self {
            is_a,
            dim,
            id,
            ring_id,
            poly,
            is_node_at_vertex,
            v0,
            node_pt,
            v1,
        }
    }

    /// Returns the `i`-th adjacent vertex (`0` for incoming `v0`, otherwise outgoing `v1`).
    #[inline]
    pub const fn get_vertex(&self, i: usize) -> Option<CoordinateXY> {
        if i == 0 {
            self.v0
        } else {
            self.v1
        }
    }

    /// Returns the node coordinate.
    #[inline]
    pub const fn node_pt(&self) -> CoordinateXY {
        self.node_pt
    }

    /// Returns the topological dimension of this section (`Dimension::L` or `Dimension::A`).
    #[inline]
    pub const fn dimension(&self) -> Dimension {
        self.dim
    }

    /// Returns the geometry-local element identifier.
    #[inline]
    pub const fn id(&self) -> i32 {
        self.id
    }

    /// Returns the ring identifier (`0` for shell, `>= 1` for hole, `-1` for line).
    #[inline]
    pub const fn ring_id(&self) -> i32 {
        self.ring_id
    }

    /// Returns the parent polygonal identifier, if this section lies on a polygon boundary.
    #[inline]
    pub const fn polygonal_id(&self) -> Option<PolygonalId> {
        self.poly
    }

    /// Returns `true` if this section lies on a polygon exterior shell (`ring_id == 0`).
    #[inline]
    pub const fn is_shell(&self) -> bool {
        self.ring_id == 0
    }

    /// Returns `true` if this section comes from an area geometry (`Dimension::A`).
    #[inline]
    pub const fn is_area(&self) -> bool {
        matches!(self.dim, Dimension::A)
    }

    /// Returns `true` if both sections come from area geometries (`NodeSection::isAreaArea`).
    #[inline]
    pub const fn is_area_area(a: &Self, b: &Self) -> bool {
        a.is_area() && b.is_area()
    }

    /// Returns `true` if this section belongs to geometry A (`GEOM_A`).
    #[inline]
    pub const fn is_a(&self) -> bool {
        self.is_a
    }

    /// Returns `true` if `self` and `other` belong to the same input geometry.
    #[inline]
    pub const fn is_same_geometry(&self, other: &Self) -> bool {
        self.is_a == other.is_a
    }

    /// Returns `true` if `self` and `other` belong to the same polygon element.
    #[inline]
    pub const fn is_same_polygon(&self, other: &Self) -> bool {
        self.is_a == other.is_a && self.id == other.id
    }

    /// Returns `true` if the node coincides with an input vertex.
    #[inline]
    pub const fn is_node_at_vertex(&self) -> bool {
        self.is_node_at_vertex
    }

    /// Returns `true` if the node lies strictly in the interior of a segment (not at a vertex).
    #[inline]
    pub const fn is_proper(&self) -> bool {
        !self.is_node_at_vertex
    }

    /// Returns `true` if both sections are proper intersections (`NodeSection::isProper`).
    #[inline]
    pub const fn is_proper_pair(a: &Self, b: &Self) -> bool {
        a.is_proper() && b.is_proper()
    }

    /// Compares two sections at the same node point by parent geometry (A before B),
    /// dimension, element id, ring id, and edge vertices (`NodeSection::compareTo`).
    pub fn compare_to(&self, other: &Self) -> Ordering {
        // Sort A before B
        if self.is_a != other.is_a {
            return if self.is_a {
                Ordering::Less
            } else {
                Ordering::Greater
            };
        }

        // Sort on dimensions
        let comp_dim = self.dim.as_i32().cmp(&other.dim.as_i32());
        if comp_dim != Ordering::Equal {
            return comp_dim;
        }

        // Sort on id and ring id
        let comp_id = self.id.cmp(&other.id);
        if comp_id != Ordering::Equal {
            return comp_id;
        }

        let comp_ring = self.ring_id.cmp(&other.ring_id);
        if comp_ring != Ordering::Equal {
            return comp_ring;
        }

        // Sort on edge coordinates
        let comp_v0 = Self::compare_with_null(self.v0, other.v0);
        if comp_v0 != Ordering::Equal {
            return comp_v0;
        }

        Self::compare_with_null(self.v1, other.v1)
    }

    fn compare_with_null(v0: Option<CoordinateXY>, v1: Option<CoordinateXY>) -> Ordering {
        match (v0, v1) {
            (None, None) => Ordering::Equal,
            // null is lower than non-null
            (None, Some(_)) => Ordering::Less,
            (Some(_), None) => Ordering::Greater,
            (Some(a), Some(b)) => CoordKey2D::from_coord(&a).cmp(&CoordKey2D::from_coord(&b)),
        }
    }

    /// Formats a directed edge segment `(p0, p1)` for debugging (`NodeSection::edgeRep`).
    pub fn edge_rep(p0: Option<CoordinateXY>, p1: Option<CoordinateXY>) -> String {
        match (p0, p1) {
            (Some(a), Some(b)) => format!("LINESTRING ({} {}, {} {})", a.x, a.y, b.x, b.y),
            _ => "null".to_owned(),
        }
    }
}

impl TopologyNodeSection for NodeSection {
    type PolygonalId = PolygonalId;

    #[inline]
    fn is_a(&self) -> bool {
        self.is_a
    }

    #[inline]
    fn is_area(&self) -> bool {
        NodeSection::is_area(self)
    }

    #[inline]
    fn is_proper(&self) -> bool {
        NodeSection::is_proper(self)
    }

    #[inline]
    fn node_pt(&self) -> CoordinateXY {
        self.node_pt
    }

    #[inline]
    fn vertex(&self, i: usize) -> Option<CoordinateXY> {
        self.get_vertex(i)
    }

    #[inline]
    fn polygonal_id(&self) -> Option<PolygonalId> {
        self.poly
    }
}

impl fmt::Display for NodeSection {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.dim.as_i32())?;
        if self.id >= 0 {
            write!(f, "[{}:{}]", self.id, self.ring_id)?;
        }
        write!(
            f,
            ": {}{} {}",
            Self::edge_rep(self.v0, Some(self.node_pt)),
            if self.is_node_at_vertex { "-V-" } else { "---" },
            Self::edge_rep(Some(self.node_pt), self.v1),
        )
    }
}

// ============================================================================
// PolygonNodeConverter
// ============================================================================

/// Converts touching polygon ring sections (shell-hole or hole-hole touches) at a
/// node from the OGC minimal-ring model to the equivalent maximal-ring ("self-touch")
/// model (`geos::operation::relateng::PolygonNodeConverter`).
pub struct PolygonNodeConverter;

impl PolygonNodeConverter {
    /// Converts a list of valid polygon ring sections incident at the same node
    /// into self-touching maximal-ring sections (`PolygonNodeConverter::convert`).
    pub fn convert(poly_sections: &[&NodeSection]) -> Vec<NodeSection> {
        if poly_sections.is_empty() {
            return Vec::new();
        }

        let mut sorted: Vec<&NodeSection> = poly_sections.to_vec();
        sorted.sort_by(|ns1, ns2| match (ns1.get_vertex(0), ns2.get_vertex(0)) {
            (Some(v1), Some(v2)) => {
                let comp = PolygonNodeTopology::compare_angle(&ns1.node_pt(), &v1, &v2);
                comp.cmp(&0)
            }
            (None, None) => Ordering::Equal,
            (None, Some(_)) => Ordering::Less,
            (Some(_), None) => Ordering::Greater,
        });

        let sections = Self::extract_unique(&sorted);
        if sections.len() == 1 {
            return vec![sections[0].clone()];
        }

        // Find shell section index
        let Some(shell_index) = Self::find_shell(&sections) else {
            return Self::convert_holes(&sections);
        };

        // At least one shell is present; handle multiple shells if present
        let mut converted = Vec::with_capacity(sections.len());
        let mut next_shell_index = shell_index;
        loop {
            next_shell_index =
                Self::convert_shell_and_holes(&sections, next_shell_index, &mut converted);
            if next_shell_index == shell_index {
                break;
            }
        }
        converted
    }

    fn convert_shell_and_holes(
        sections: &[&NodeSection],
        shell_index: usize,
        converted: &mut Vec<NodeSection>,
    ) -> usize {
        let shell_section = sections[shell_index];
        let mut in_vertex = shell_section.get_vertex(0);
        let mut i = Self::next(sections, shell_index);
        while !sections[i].is_shell() {
            let hole_section = sections[i];
            let out_vertex = hole_section.get_vertex(1);
            converted.push(Self::create_section(shell_section, in_vertex, out_vertex));
            in_vertex = hole_section.get_vertex(0);
            i = Self::next(sections, i);
        }
        // Create final section for corner from last hole to shell
        let out_vertex = shell_section.get_vertex(1);
        converted.push(Self::create_section(shell_section, in_vertex, out_vertex));
        i
    }

    fn convert_holes(sections: &[&NodeSection]) -> Vec<NodeSection> {
        let mut converted = Vec::with_capacity(sections.len());
        let copy_section = sections[0];
        for i in 0..sections.len() {
            let inext = Self::next(sections, i);
            let in_vertex = sections[i].get_vertex(0);
            let out_vertex = sections[inext].get_vertex(1);
            converted.push(Self::create_section(copy_section, in_vertex, out_vertex));
        }
        converted
    }

    #[inline]
    fn create_section(
        ns: &NodeSection,
        v0: Option<CoordinateXY>,
        v1: Option<CoordinateXY>,
    ) -> NodeSection {
        NodeSection::new(
            ns.is_a(),
            Dimension::A,
            ns.id(),
            0,
            ns.polygonal_id(),
            ns.is_node_at_vertex(),
            v0,
            ns.node_pt(),
            v1,
        )
    }

    fn extract_unique<'a>(sections: &[&'a NodeSection]) -> Vec<&'a NodeSection> {
        let mut unique = Vec::with_capacity(sections.len());
        let mut last_unique = sections[0];
        unique.push(last_unique);
        for &ns in sections {
            if last_unique.compare_to(ns) != Ordering::Equal {
                unique.push(ns);
                last_unique = ns;
            }
        }
        unique
    }

    #[inline]
    const fn next(sections: &[&NodeSection], i: usize) -> usize {
        let nxt = i + 1;
        if nxt >= sections.len() {
            0
        } else {
            nxt
        }
    }

    fn find_shell(poly_sections: &[&NodeSection]) -> Option<usize> {
        poly_sections.iter().position(|ns| ns.is_shell())
    }
}

// ============================================================================
// RelateNode
// ============================================================================

/// Represents the ordered star of directed [`RelateEdge`]s around a node coordinate
/// (`geos::operation::relateng::RelateNode`).
#[derive(Debug, Clone)]
pub struct RelateNode {
    node_pt: CoordinateXY,
    /// Edges around `node_pt` in CCW order by angle from the positive X-axis.
    edges: Vec<RelateEdge>,
}

impl RelateNode {
    /// Creates an empty `RelateNode` centered at `node_pt`.
    #[inline]
    pub const fn new(node_pt: CoordinateXY) -> Self {
        Self {
            node_pt,
            edges: Vec::new(),
        }
    }

    /// Returns the coordinate of this node.
    #[inline]
    pub const fn coordinate(&self) -> CoordinateXY {
        self.node_pt
    }

    /// Returns the CCW-ordered incident edges around this node.
    #[inline]
    pub fn edges(&self) -> &[RelateEdge] {
        &self.edges
    }

    /// Adds all sections in `nss` to this node.
    pub fn add_edges_slice(&mut self, nss: &[NodeSection]) {
        for ns in nss {
            self.add_edges(ns);
        }
    }

    /// Adds the incident edges of a single [`NodeSection`] to this node (`RelateNode::addEdges`).
    pub fn add_edges(&mut self, ns: &NodeSection) {
        match ns.dimension() {
            Dimension::L => {
                self.add_line_edge(ns.is_a(), ns.get_vertex(0));
                self.add_line_edge(ns.is_a(), ns.get_vertex(1));
            }
            Dimension::A => {
                // Assumes node edges have CW shell / CCW hole orientation (as per JTS norm)
                // Entering edge - interior on L
                let e0 = self.add_area_edge(ns.is_a(), ns.get_vertex(0), false);
                // Exiting edge - interior on R
                let e1 = self.add_area_edge(ns.is_a(), ns.get_vertex(1), true);

                if let (Some((mut index0, _)), Some((index1, inserted1))) = (e0, e1) {
                    if inserted1 && index1 <= index0 {
                        index0 += 1;
                    }
                    self.update_edges_in_area(ns.is_a(), index0, index1);
                    self.update_if_area_prev(ns.is_a(), index0);
                    self.update_if_area_next(ns.is_a(), index1);
                }
            }
            _ => {}
        }
    }

    fn update_edges_in_area(&mut self, is_a: bool, index_from: usize, index_to: usize) {
        if self.edges.is_empty() {
            return;
        }
        let mut index = Self::next_index(&self.edges, index_from);
        while index != index_to {
            self.edges[index].set_area_interior(is_a);
            index = Self::next_index(&self.edges, index);
        }
    }

    fn update_if_area_prev(&mut self, is_a: bool, index: usize) {
        if self.edges.is_empty() {
            return;
        }
        let index_prev = Self::prev_index(&self.edges, index);
        if self.edges[index_prev].is_interior(is_a, Position::Left) {
            self.edges[index].set_area_interior(is_a);
        }
    }

    fn update_if_area_next(&mut self, is_a: bool, index: usize) {
        if self.edges.is_empty() {
            return;
        }
        let index_next = Self::next_index(&self.edges, index);
        if self.edges[index_next].is_interior(is_a, Position::Right) {
            self.edges[index].set_area_interior(is_a);
        }
    }

    #[inline]
    fn add_line_edge(&mut self, is_a: bool, dir_pt: Option<CoordinateXY>) -> Option<(usize, bool)> {
        self.add_edge(is_a, dir_pt, Dimension::L, false)
    }

    #[inline]
    fn add_area_edge(
        &mut self,
        is_a: bool,
        dir_pt: Option<CoordinateXY>,
        is_forward: bool,
    ) -> Option<(usize, bool)> {
        self.add_edge(is_a, dir_pt, Dimension::A, is_forward)
    }

    /// Adds or merges an edge into `self.edges`, returning `Some((index, was_inserted))`
    /// or `None` if `dir_pt` is absent or coincides with `self.node_pt`.
    fn add_edge(
        &mut self,
        is_a: bool,
        dir_pt: Option<CoordinateXY>,
        dim: Dimension,
        is_forward: bool,
    ) -> Option<(usize, bool)> {
        let dir_pt = dir_pt?;
        if self.node_pt.equals_2d(&dir_pt) {
            return None;
        }

        let mut insert_index = None;
        for (i, e) in self.edges.iter_mut().enumerate() {
            let comp = e.compare_to_edge(&dir_pt);
            if comp == 0 {
                e.merge(is_a, dim, is_forward);
                return Some((i, false));
            }
            if comp == 1 {
                insert_index = Some(i);
                break;
            }
        }

        let new_edge = RelateEdge::create(self.node_pt, dir_pt, is_a, dim, is_forward);
        match insert_index {
            None => {
                let idx = self.edges.len();
                self.edges.push(new_edge);
                Some((idx, true))
            }
            Some(idx) => {
                self.edges.insert(idx, new_edge);
                Some((idx, true))
            }
        }
    }

    /// Computes the final side/on locations for all edges around this node
    /// (`RelateNode::finish`).
    pub fn finish(&mut self, is_area_interior_a: bool, is_area_interior_b: bool) {
        self.finish_node(GEOM_A, is_area_interior_a);
        self.finish_node(GEOM_B, is_area_interior_b);
    }

    fn finish_node(&mut self, is_a: bool, is_area_interior: bool) {
        if is_area_interior {
            RelateEdge::set_area_interior_all(&mut self.edges, is_a);
        } else if let Some(start_index) = RelateEdge::find_known_edge_index(&self.edges, is_a) {
            self.propagate_side_locations(is_a, start_index);
        }
    }

    fn propagate_side_locations(&mut self, is_a: bool, start_index: usize) {
        let mut curr_loc = self.edges[start_index].location(is_a, Position::Left);
        // Edges are stored in CCW order
        let mut index = Self::next_index(&self.edges, start_index);
        while index != start_index {
            let e = &mut self.edges[index];
            e.set_unknown_locations(is_a, curr_loc);
            curr_loc = e.location(is_a, Position::Left);
            index = Self::next_index(&self.edges, index);
        }
    }

    #[inline]
    const fn prev_index(list: &[RelateEdge], index: usize) -> usize {
        if index > 0 {
            index - 1
        } else {
            list.len() - 1
        }
    }

    #[inline]
    const fn next_index(list: &[RelateEdge], index: usize) -> usize {
        if index + 1 >= list.len() {
            0
        } else {
            index + 1
        }
    }

    /// Returns `true` if any incident edge has [`Location::Exterior`] on either side for `is_a`
    /// (`RelateNode::hasExteriorEdge`).
    pub fn has_exterior_edge(&self, is_a: bool) -> bool {
        self.edges.iter().any(|e| {
            e.location(is_a, Position::Left) == Location::Exterior
                || e.location(is_a, Position::Right) == Location::Exterior
        })
    }
}

impl TopologyNode for RelateNode {
    type Edge = RelateEdge;

    #[inline]
    fn finish(&mut self, is_area_interior_a: bool, is_area_interior_b: bool) {
        RelateNode::finish(self, is_area_interior_a, is_area_interior_b);
    }

    #[inline]
    fn edges(&self) -> &[RelateEdge] {
        RelateNode::edges(self)
    }
}

impl fmt::Display for RelateNode {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "Node[POINT ({} {})]:", self.node_pt.x, self.node_pt.y)?;
        for e in &self.edges {
            writeln!(f, "{e}")?;
        }
        Ok(())
    }
}

// ============================================================================
// NodeSections
// ============================================================================

/// Collects all [`NodeSection`]s incident to a single node coordinate and constructs
/// the finalized [`RelateNode`] (`geos::operation::relateng::NodeSections`).
#[derive(Debug, Clone)]
pub struct NodeSections {
    node_pt: CoordinateXY,
    sections: Vec<NodeSection>,
}

impl NodeSections {
    /// Creates an empty `NodeSections` collection centered at `node_pt`.
    #[inline]
    pub const fn new(node_pt: CoordinateXY) -> Self {
        Self {
            node_pt,
            sections: Vec::new(),
        }
    }

    /// Returns the node coordinate.
    #[inline]
    pub const fn coordinate(&self) -> CoordinateXY {
        self.node_pt
    }

    /// Adds a [`NodeSection`] to this node.
    #[inline]
    pub fn add_node_section(&mut self, section: NodeSection) {
        self.sections.push(section);
    }

    /// Returns `true` if sections from both geometry A and geometry B are present.
    pub fn has_interaction_ab(&self) -> bool {
        let mut has_a = false;
        let mut has_b = false;
        for ns in &self.sections {
            if ns.is_a() {
                has_a = true;
            } else {
                has_b = true;
            }
            if has_a && has_b {
                return true;
            }
        }
        false
    }

    /// Returns the parent [`PolygonalId`] for geometry `is_a`, if any section belongs to a polygon.
    pub fn polygonal_id(&self, is_a: bool) -> Option<PolygonalId> {
        for ns in &self.sections {
            if ns.is_a() == is_a {
                if let Some(poly) = ns.polygonal_id() {
                    return Some(poly);
                }
            }
        }
        None
    }

    /// Builds a [`RelateNode`] from the collected sections (`NodeSections::createNode`).
    pub fn create_node(&mut self) -> RelateNode {
        self.prepare_sections();

        let mut node = RelateNode::new(self.node_pt);
        let mut i = 0;
        while i < self.sections.len() {
            if self.sections[i].is_area() && Self::has_multiple_polygon_sections(&self.sections, i)
            {
                let poly_sections = Self::collect_polygon_sections(&self.sections, i);
                let count = poly_sections.len();
                let converted = PolygonNodeConverter::convert(&poly_sections);
                node.add_edges_slice(&converted);
                i += count;
            } else {
                node.add_edges(&self.sections[i]);
                i += 1;
            }
        }
        node
    }

    fn prepare_sections(&mut self) {
        self.sections.sort_by(|a, b| a.compare_to(b));
    }

    fn has_multiple_polygon_sections(sections: &[NodeSection], i: usize) -> bool {
        if i + 1 >= sections.len() {
            return false;
        }
        sections[i].is_same_polygon(&sections[i + 1])
    }

    fn collect_polygon_sections(sections: &[NodeSection], mut i: usize) -> Vec<&NodeSection> {
        let mut poly_sections = Vec::new();
        let first = &sections[i];
        while i < sections.len() && first.is_same_polygon(&sections[i]) {
            poly_sections.push(&sections[i]);
            i += 1;
        }
        poly_sections
    }
}

impl TopologyNodeSections for NodeSections {
    type PolygonalId = PolygonalId;
    type Section = NodeSection;
    type Node = RelateNode;

    #[inline]
    fn new(node_pt: CoordinateXY) -> Self {
        NodeSections::new(node_pt)
    }

    #[inline]
    fn coordinate(&self) -> CoordinateXY {
        NodeSections::coordinate(self)
    }

    #[inline]
    fn add_node_section(&mut self, section: NodeSection) {
        NodeSections::add_node_section(self, section);
    }

    #[inline]
    fn has_interaction_ab(&self) -> bool {
        NodeSections::has_interaction_ab(self)
    }

    #[inline]
    fn polygonal_id(&self, is_a: bool) -> Option<PolygonalId> {
        NodeSections::polygonal_id(self, is_a)
    }

    #[inline]
    fn create_node(&mut self) -> RelateNode {
        NodeSections::create_node(self)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn relate_node_merges_adjacent_polygon_corners_into_interior() {
        // Two CW squares meeting along the positive X-axis at (0, 0)
        // Top-right square: incoming from (1, 0), outgoing to (0, 1)
        // Bottom-right square: incoming from (0, -1), outgoing to (1, 0)
        let o = CoordinateXY::new(0.0, 0.0);
        let east = CoordinateXY::new(1.0, 0.0);
        let north = CoordinateXY::new(0.0, 1.0);
        let south = CoordinateXY::new(0.0, -1.0);

        let ns1 = NodeSection::new(
            GEOM_A,
            Dimension::A,
            1,
            0,
            Some(PolygonalId(0)),
            true,
            Some(east),
            o,
            Some(north),
        );
        let ns2 = NodeSection::new(
            GEOM_A,
            Dimension::A,
            2,
            0,
            Some(PolygonalId(1)),
            true,
            Some(south),
            o,
            Some(east),
        );

        let mut sections = NodeSections::new(o);
        sections.add_node_section(ns1);
        sections.add_node_section(ns2);
        let node = sections.create_node();

        // 3 edges in CCW order: east (0°), north (90°), south (270°)
        assert_eq!(node.edges().len(), 3);
        assert_eq!(node.edges()[0].dir_pt(), east);
        assert_eq!(node.edges()[1].dir_pt(), north);
        assert_eq!(node.edges()[2].dir_pt(), south);

        // Shared east edge is completely INTERIOR to A
        assert_eq!(
            node.edges()[0].location(GEOM_A, Position::On),
            Location::Interior
        );
        assert_eq!(
            node.edges()[0].location(GEOM_A, Position::Left),
            Location::Interior
        );
        assert_eq!(
            node.edges()[0].location(GEOM_A, Position::Right),
            Location::Interior
        );
        // West half-plane is still exterior
        assert!(node.has_exterior_edge(GEOM_A));
    }

    #[test]
    fn polygon_node_converter_shell_and_hole_touch() {
        // CW shell corner at (0, 0): incoming (2, 0), outgoing (0, 2)
        // CCW hole touching shell at (0, 0): incoming (0.5, 1.5), outgoing (1.5, 0.5)
        let o = CoordinateXY::new(0.0, 0.0);
        let shell = NodeSection::new(
            GEOM_A,
            Dimension::A,
            1,
            0,
            Some(PolygonalId(0)),
            true,
            Some(CoordinateXY::new(2.0, 0.0)),
            o,
            Some(CoordinateXY::new(0.0, 2.0)),
        );
        let hole = NodeSection::new(
            GEOM_A,
            Dimension::A,
            1,
            1,
            Some(PolygonalId(0)),
            true,
            Some(CoordinateXY::new(0.5, 1.5)),
            o,
            Some(CoordinateXY::new(1.5, 0.5)),
        );

        let converted = PolygonNodeConverter::convert(&[&shell, &hole]);
        assert_eq!(converted.len(), 2);
        // Converted sections enclose the two interior wedges:
        // wedge 1: (2,0) -> o -> (1.5,0.5)
        // wedge 2: (0.5,1.5) -> o -> (0,2)
        assert_eq!(
            converted[0].get_vertex(0),
            Some(CoordinateXY::new(2.0, 0.0))
        );
        assert_eq!(
            converted[0].get_vertex(1),
            Some(CoordinateXY::new(1.5, 0.5))
        );
        assert_eq!(
            converted[1].get_vertex(0),
            Some(CoordinateXY::new(0.5, 1.5))
        );
        assert_eq!(
            converted[1].get_vertex(1),
            Some(CoordinateXY::new(0.0, 2.0))
        );
    }
}
