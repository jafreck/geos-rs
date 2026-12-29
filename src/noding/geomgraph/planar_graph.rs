//! Safe arena-indexed `PlanarGraph` matching GEOS 3.15.1
//! (`include/geos/geomgraph/PlanarGraph.h`, `src/geomgraph/PlanarGraph.cpp`).

use crate::core::{Coord, Coordinate, GeosError, GeosResult, Location, Orientation, Quadrant};

use crate::noding::geomgraph::edge::{
    DirectedEdge, DirectedEdgeId, Edge, EdgeEnd, EdgeEndId, EdgeId,
};
use crate::noding::geomgraph::label::GraphComponent;
use crate::noding::geomgraph::node::{Node, NodeFactory, NodeId, NodeMap, NodeStar, NodeStarKind};

/// Directed planar topology graph storing [`Edge`]s, [`Node`]s, [`EdgeEnd`]s, and
/// [`DirectedEdge`]s in safe contiguous arenas with zero raw pointers
/// (`geos::geomgraph::PlanarGraph`).
#[derive(Debug, Clone)]
pub struct PlanarGraph {
    edges: Vec<Edge>,
    nodes: NodeMap,
    edge_ends: Vec<EdgeEnd>,
    directed_edges: Vec<DirectedEdge>,
}

impl Default for PlanarGraph {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl PlanarGraph {
    /// Creates an empty `PlanarGraph` with bare nodes (`NodeStarKind::None`).
    #[inline]
    pub const fn new() -> Self {
        Self::with_star_kind(NodeStarKind::None)
    }

    /// Creates an empty `PlanarGraph` whose nodes use `star_kind`.
    #[inline]
    pub const fn with_star_kind(star_kind: NodeStarKind) -> Self {
        Self {
            edges: Vec::new(),
            nodes: NodeMap::with_star_kind(star_kind),
            edge_ends: Vec::new(),
            directed_edges: Vec::new(),
        }
    }

    /// Creates an empty `PlanarGraph` configured with the [`NodeFactory`]'s star kind.
    #[inline]
    pub fn with_factory(factory: &impl NodeFactory) -> Self {
        Self::with_star_kind(factory.star_kind())
    }

    /// Creates an empty `PlanarGraph` configured for [`DirectedEdge`] stars
    /// (matching `PlanarGraph(BufferNodeFactory::instance())`).
    #[inline]
    pub const fn with_directed_edges() -> Self {
        Self::with_star_kind(NodeStarKind::DirectedEdges)
    }

    /// Returns all [`Edge`]s stored in this graph.
    #[inline]
    pub fn edges(&self) -> &[Edge] {
        &self.edges
    }

    /// Returns a mutable slice of all [`Edge`]s stored in this graph.
    #[inline]
    pub fn edges_mut(&mut self) -> &mut [Edge] {
        &mut self.edges
    }

    /// Gets an [`Edge`] by its [`EdgeId`].
    #[inline]
    pub fn edge(&self, id: EdgeId) -> Option<&Edge> {
        self.edges.get(id.0)
    }

    /// Gets a mutable [`Edge`] by its [`EdgeId`].
    #[inline]
    pub fn edge_mut(&mut self, id: EdgeId) -> Option<&mut Edge> {
        self.edges.get_mut(id.0)
    }

    /// Returns all non-directed [`EdgeEnd`]s stored in this graph.
    #[inline]
    pub fn edge_ends(&self) -> &[EdgeEnd] {
        &self.edge_ends
    }

    /// Returns a mutable slice of all non-directed [`EdgeEnd`]s stored in this graph.
    #[inline]
    pub fn edge_ends_mut(&mut self) -> &mut [EdgeEnd] {
        &mut self.edge_ends
    }

    /// Gets an [`EdgeEnd`] by its [`EdgeEndId`].
    #[inline]
    pub fn edge_end(&self, id: EdgeEndId) -> Option<&EdgeEnd> {
        self.edge_ends.get(id.0)
    }

    /// Gets a mutable [`EdgeEnd`] by its [`EdgeEndId`].
    #[inline]
    pub fn edge_end_mut(&mut self, id: EdgeEndId) -> Option<&mut EdgeEnd> {
        self.edge_ends.get_mut(id.0)
    }

    /// Returns all [`DirectedEdge`]s stored in this graph.
    #[inline]
    pub fn directed_edges(&self) -> &[DirectedEdge] {
        &self.directed_edges
    }

    /// Returns a mutable slice of all [`DirectedEdge`]s stored in this graph.
    #[inline]
    pub fn directed_edges_mut(&mut self) -> &mut [DirectedEdge] {
        &mut self.directed_edges
    }

    /// Gets a [`DirectedEdge`] by its [`DirectedEdgeId`].
    #[inline]
    pub fn directed_edge(&self, id: DirectedEdgeId) -> Option<&DirectedEdge> {
        self.directed_edges.get(id.0)
    }

    /// Gets a mutable [`DirectedEdge`] by its [`DirectedEdgeId`].
    #[inline]
    pub fn directed_edge_mut(&mut self, id: DirectedEdgeId) -> Option<&mut DirectedEdge> {
        self.directed_edges.get_mut(id.0)
    }

    /// Returns the coordinate-ordered [`NodeMap`].
    #[inline]
    pub const fn node_map(&self) -> &NodeMap {
        &self.nodes
    }

    /// Returns a mutable reference to the coordinate-ordered [`NodeMap`].
    #[inline]
    pub fn node_map_mut(&mut self) -> &mut NodeMap {
        &mut self.nodes
    }

    /// Returns `true` if a node exists at `coord` and its label for `geom_index` is `Boundary`
    /// (`PlanarGraph::isBoundaryNode`).
    pub fn is_boundary_node(&self, geom_index: usize, coord: &impl Coord) -> bool {
        let Some(node_id) = self.nodes.find(coord) else {
            return false;
        };
        let Some(node) = self.nodes.get(node_id) else {
            return false;
        };
        let lbl = node.label();
        !lbl.is_null() && lbl.get_on(geom_index) == Location::Boundary
    }

    /// Inserts an [`Edge`] directly into the edge arena without creating directed edges
    /// (`PlanarGraph::insertEdge`).
    #[inline]
    pub fn insert_edge(&mut self, edge: Edge) -> EdgeId {
        let id = EdgeId(self.edges.len());
        self.edges.push(edge);
        id
    }

    /// Adds an [`EdgeEnd`] to the graph and attaches it to the node at its origin coordinate
    /// (`PlanarGraph::add(EdgeEnd*)`).
    pub fn add_edge_end(&mut self, mut ee: EdgeEnd) -> GeosResult<EdgeEndId> {
        let coord = *ee.coordinate();
        let node_id = self.nodes.add_node_coord(coord);
        ee.set_node(node_id);
        let id = EdgeEndId(self.edge_ends.len());
        self.edge_ends.push(ee);
        if let Some(node) = self.nodes.get_mut(node_id) {
            node.add_edge_end(id, &self.edge_ends[id.0])?;
        }
        Ok(id)
    }

    /// Adds a [`DirectedEdge`] to the graph and attaches it to the node at its origin coordinate.
    pub fn add_directed_edge(&mut self, mut de: DirectedEdge) -> GeosResult<DirectedEdgeId> {
        let coord = *de.coordinate();
        let node_id = self.nodes.add_node_coord(coord);
        de.set_node(node_id);
        let id = DirectedEdgeId(self.directed_edges.len());
        self.directed_edges.push(de);
        if let Some(node) = self.nodes.get_mut(node_id) {
            node.add_directed_edge(id, &self.directed_edges[id.0])?;
        }
        Ok(id)
    }

    /// Returns all [`NodeId`]s in deterministic 2D coordinate order (`PlanarGraph::getNodes`).
    pub fn get_nodes(&self) -> Vec<NodeId> {
        self.nodes.iter_ids().collect()
    }

    /// Adds `node` to the [`NodeMap`] (merging labels if a node already exists at its coordinate).
    #[inline]
    pub fn add_node(&mut self, node: Node) -> NodeId {
        self.nodes.add_node(node)
    }

    /// Adds a node at `coord` (or returns the existing node, updating its Z average).
    #[inline]
    pub fn add_node_coord(&mut self, coord: Coordinate) -> NodeId {
        self.nodes.add_node_coord(coord)
    }

    /// Finds the [`NodeId`] at 2D coordinate `coord`, if present.
    #[inline]
    pub fn find_node(&self, coord: &impl Coord) -> Option<NodeId> {
        self.nodes.find(coord)
    }

    /// Adds a collection of [`Edge`]s to the graph, creating two symmetric [`DirectedEdge`]s
    /// for each edge and attaching them to their endpoint nodes (`PlanarGraph::addEdges`).
    pub fn add_edges(
        &mut self,
        edges_to_add: impl IntoIterator<Item = Edge>,
    ) -> GeosResult<Vec<EdgeId>> {
        let mut added_ids = Vec::new();
        for edge in edges_to_add {
            let edge_id = self.insert_edge(edge);
            let de1 = DirectedEdge::new(edge_id, &self.edges[edge_id.0], true)?;
            let de2 = DirectedEdge::new(edge_id, &self.edges[edge_id.0], false)?;

            let id1 = self.add_directed_edge(de1)?;
            let id2 = self.add_directed_edge(de2)?;
            self.directed_edges[id1.0].set_sym(id2);
            self.directed_edges[id2.0].set_sym(id1);

            added_ids.push(edge_id);
        }
        Ok(added_ids)
    }

    /// Marks both `de_id` and its symmetric partner as visited/unvisited
    /// (`DirectedEdge::setVisitedEdge`).
    pub fn set_visited_edge(&mut self, de_id: DirectedEdgeId, visited: bool) {
        self.directed_edges[de_id.0].set_visited(visited);
        if let Some(sym_id) = self.directed_edges[de_id.0].sym() {
            self.directed_edges[sym_id.0].set_visited(visited);
        }
    }

    /// Links in-result directed edges at every node in the graph
    /// (`PlanarGraph::linkResultDirectedEdges()`).
    pub fn link_result_directed_edges(&mut self) -> GeosResult<()> {
        let node_ids = self.get_nodes();
        self.link_result_directed_edges_for_nodes(&node_ids)
    }

    /// Links in-result directed edges at the specified subset of `node_ids`
    /// (`PlanarGraph::linkResultDirectedEdges(It, It)`).
    pub fn link_result_directed_edges_for_nodes(&mut self, node_ids: &[NodeId]) -> GeosResult<()> {
        for &node_id in node_ids {
            let node = self
                .nodes
                .get_mut(node_id)
                .ok_or_else(|| GeosError::illegal_state("Invalid NodeId in PlanarGraph"))?;
            let des = node.directed_edges_mut().ok_or_else(|| {
                GeosError::illegal_state("PlanarGraph node does not contain a DirectedEdgeStar")
            })?;
            des.link_result_directed_edges(&mut self.directed_edges)?;
        }
        Ok(())
    }

    /// Links all directed edges in CW order at every node in the graph
    /// (`PlanarGraph::linkAllDirectedEdges`).
    pub fn link_all_directed_edges(&mut self) -> GeosResult<()> {
        let node_ids = self.get_nodes();
        for node_id in node_ids {
            let node = self
                .nodes
                .get(node_id)
                .ok_or_else(|| GeosError::illegal_state("Invalid NodeId in PlanarGraph"))?;
            let des = node.directed_edges().ok_or_else(|| {
                GeosError::illegal_state("PlanarGraph node does not contain a DirectedEdgeStar")
            })?;
            des.link_all_directed_edges(&mut self.directed_edges)?;
        }
        Ok(())
    }

    /// Returns the first non-directed [`EdgeEndId`] whose base edge is `edge_id`
    /// (`PlanarGraph::findEdgeEnd`).
    pub fn find_edge_end(&self, edge_id: EdgeId) -> Option<EdgeEndId> {
        self.edge_ends
            .iter()
            .position(|ee| ee.edge() == Some(edge_id))
            .map(EdgeEndId)
    }

    /// Returns the first [`DirectedEdgeId`] whose base edge is `edge_id`.
    pub fn find_directed_edge(&self, edge_id: EdgeId) -> Option<DirectedEdgeId> {
        self.directed_edges
            .iter()
            .position(|de| de.edge() == edge_id)
            .map(DirectedEdgeId)
    }

    /// Returns the [`EdgeId`] whose first two coordinates are 2D-equal to `p0` and `p1`
    /// (`PlanarGraph::findEdge`).
    pub fn find_edge(&self, p0: &impl Coord, p1: &impl Coord) -> Option<EdgeId> {
        for (idx, e) in self.edges.iter().enumerate() {
            let pts = e.coordinates();
            if pts.len() >= 2 && p0.equals_2d(&pts.get_xy(0)) && p1.equals_2d(&pts.get_xy(1)) {
                return Some(EdgeId(idx));
            }
        }
        None
    }

    /// Returns an [`EdgeId`] incident on `p0` whose first or last segment is collinear with
    /// and in the same direction as `p0 -> p1` (`PlanarGraph::findEdgeInSameDirection`).
    pub fn find_edge_in_same_direction(&self, p0: &impl Coord, p1: &impl Coord) -> Option<EdgeId> {
        let node_id = self.nodes.find(p0)?;
        let node = self.nodes.get(node_id)?;

        let check_edge = |edge_id: EdgeId| -> bool {
            let e = &self.edges[edge_id.0];
            let pts = e.coordinates();
            let n = pts.len();
            if n < 2 {
                return false;
            }
            Self::match_in_same_direction(p0, p1, &pts.get_xy(0), &pts.get_xy(1))
                || Self::match_in_same_direction(p0, p1, &pts.get_xy(n - 1), &pts.get_xy(n - 2))
        };

        match node.star() {
            NodeStar::None => None,
            NodeStar::EdgeEnds(star) => {
                for ee_id in star.iter() {
                    if let Some(edge_id) = self.edge_ends[ee_id.0].edge() {
                        if check_edge(edge_id) {
                            return Some(edge_id);
                        }
                    }
                }
                None
            }
            NodeStar::DirectedEdges(star) => {
                for de_id in star.iter() {
                    let edge_id = self.directed_edges[de_id.0].edge();
                    if check_edge(edge_id) {
                        return Some(edge_id);
                    }
                }
                None
            }
        }
    }

    fn match_in_same_direction(
        p0: &impl Coord,
        p1: &impl Coord,
        ep0: &impl Coord,
        ep1: &impl Coord,
    ) -> bool {
        if !p0.equals_2d(ep0) {
            return false;
        }
        if Orientation::index(p0, p1, ep1) != Orientation::COLLINEAR {
            return false;
        }
        match (
            Quadrant::from_coords(p0, p1),
            Quadrant::from_coords(ep0, ep1),
        ) {
            (Ok(q1), Ok(q2)) => q1 == q2,
            _ => false,
        }
    }

    /// Formats all edges and their intersections matching GEOS `PlanarGraph::printEdges`.
    pub fn print_edges(&self) -> String {
        let mut out = String::from("Edges: ");
        for (i, e) in self.edges.iter().enumerate() {
            out.push_str(&format!(
                "edge {i}:\n{}{}",
                e.print(),
                e.edge_intersection_list().print()
            ));
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::GeometryFactory;
    use crate::noding::geomgraph::edge::{EdgeRing, EdgeRingId, EdgeRingKind};
    use crate::noding::geomgraph::label::Label;

    #[test]
    fn planar_graph_add_edges_link_and_build_edge_ring() {
        // Build a CW unit square from 4 directed edges and assemble a Polygon via EdgeRing.
        let mut pg = PlanarGraph::with_directed_edges();
        let area_lbl = Label::with_geom_area(
            0,
            Location::Boundary,
            Location::Exterior,
            Location::Interior,
        );

        let coords = [
            (CoordinateXY::new(0.0, 0.0), CoordinateXY::new(0.0, 10.0)),
            (CoordinateXY::new(0.0, 10.0), CoordinateXY::new(10.0, 10.0)),
            (CoordinateXY::new(10.0, 10.0), CoordinateXY::new(10.0, 0.0)),
            (CoordinateXY::new(10.0, 0.0), CoordinateXY::new(0.0, 0.0)),
        ];
        let edges: Vec<Edge> = coords
            .iter()
            .map(|&(a, b)| Edge::from_sequence(CoordinateSequence::from_xy(&[a, b]), area_lbl))
            .collect();

        let edge_ids = pg.add_edges(edges).unwrap();
        assert_eq!(edge_ids.len(), 4);
        assert_eq!(pg.directed_edges().len(), 8);
        assert_eq!(pg.get_nodes().len(), 4);

        // Mark forward edges as in-result (CW boundary has interior on RHS).
        for de in pg.directed_edges_mut() {
            if de.is_forward() {
                de.set_in_result(true);
            }
        }

        pg.link_result_directed_edges().unwrap();

        let start_de = DirectedEdgeId(0);
        let gf = GeometryFactory::new();
        let mut ring =
            EdgeRing::build(EdgeRingId(0), EdgeRingKind::Maximal, start_de, gf, &mut pg).unwrap();
        assert!(!ring.is_hole());
        assert!(ring.is_shell());
        assert!(ring.is_isolated());
        assert_eq!(ring.edges().len(), 4);
        assert_eq!(ring.max_node_degree(EdgeRingId(0), &pg), 2);

        let rings = [ring];
        assert!(rings[0].contains_point(&CoordinateXY::new(5.0, 5.0), &rings));
        assert!(!rings[0].contains_point(&CoordinateXY::new(15.0, 5.0), &rings));

        let poly = rings[0].to_polygon(&rings, &gf).unwrap();
        assert!((poly.area() - 100.0).abs() < 1e-12);

        // Query helpers
        assert_eq!(
            pg.find_edge(&CoordinateXY::new(0.0, 0.0), &CoordinateXY::new(0.0, 10.0)),
            Some(EdgeId(0))
        );
        assert_eq!(
            pg.find_edge_in_same_direction(
                &CoordinateXY::new(0.0, 0.0),
                &CoordinateXY::new(0.0, 5.0)
            ),
            Some(EdgeId(0))
        );
        assert_eq!(
            pg.find_edge_in_same_direction(
                &CoordinateXY::new(0.0, 0.0),
                &CoordinateXY::new(0.0, -5.0)
            ),
            None
        );
    }
}
