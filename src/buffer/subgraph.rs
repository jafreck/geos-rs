//! Connected buffer subgraph and depth propagation (`geos::operation::buffer::BufferSubgraph`)
//! matching GEOS 3.15.1 (`include/geos/operation/buffer/BufferSubgraph.h`,
//! `src/operation/buffer/BufferSubgraph.cpp`).

use std::cmp::Ordering;
use std::collections::VecDeque;

use crate::core::fxhash::fx_hash_set_with_capacity;

use crate::core::{Coordinate, Envelope, GeosError, GeosResult, Position};
use crate::noding::geomgraph::{DirectedEdgeId, GraphComponent, NodeId, PlanarGraph};

use crate::buffer::rightmost_edge::RightmostEdgeFinder;

/// A connected component of the buffer [`PlanarGraph`] (`geos::operation::buffer::BufferSubgraph`).
///
/// Its edges will generate either:
/// - a single polygon in the complete buffer, with zero or more holes, or
/// - one or more connected holes.
#[derive(Debug, Clone)]
pub struct BufferSubgraph {
    finder: RightmostEdgeFinder,
    dir_edge_list: Vec<DirectedEdgeId>,
    nodes: Vec<NodeId>,
    rightmost_coord: Option<Coordinate>,
    env: Option<Envelope>,
}

impl Default for BufferSubgraph {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl BufferSubgraph {
    /// Creates an empty `BufferSubgraph`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            finder: RightmostEdgeFinder::new(),
            dir_edge_list: Vec::new(),
            nodes: Vec::new(),
            rightmost_coord: None,
            env: None,
        }
    }

    /// Returns all [`DirectedEdgeId`]s in this subgraph (`BufferSubgraph::getDirectedEdges`).
    #[inline]
    pub fn directed_edges(&self) -> &[DirectedEdgeId] {
        &self.dir_edge_list
    }

    /// Returns all [`NodeId`]s in this subgraph (`BufferSubgraph::getNodes`).
    #[inline]
    pub fn nodes(&self) -> &[NodeId] {
        &self.nodes
    }

    /// Returns the rightmost coordinate in the edges of the subgraph
    /// (`BufferSubgraph::getRightmostCoordinate`).
    #[inline]
    pub const fn rightmost_coordinate(&self) -> Option<Coordinate> {
        self.rightmost_coord
    }

    /// Creates the subgraph consisting of all nodes and edges reachable from `node`,
    /// locates its rightmost coordinate, and computes its bounding envelope
    /// (`BufferSubgraph::create`).
    pub fn create(&mut self, node: NodeId, graph: &mut PlanarGraph) -> GeosResult<()> {
        self.add_reachable(node, graph)?;

        // Assume dir_edge_list contains at least one forward DirectedEdge.
        self.finder.find_edge(&self.dir_edge_list, graph)?;
        self.rightmost_coord = Some(self.finder.coordinate());

        // Precompute and cache envelope in O(|E|) for SubgraphDepthLocater queries.
        let mut env = Envelope::new();
        for &de_id in &self.dir_edge_list {
            if let Some(de) = graph.directed_edge(de_id) {
                if let Some(edge) = graph.edge(de.edge()) {
                    env.expand_to_include_envelope(edge.envelope());
                }
            }
        }
        self.env = Some(env);

        Ok(())
    }

    /// Returns the cached bounding [`Envelope`] of the edges in this subgraph
    /// (`BufferSubgraph::getEnvelope`).
    pub fn get_envelope(&mut self, graph: &PlanarGraph) -> Envelope {
        if let Some(env) = self.env {
            return env;
        }
        let mut env = Envelope::new();
        for &de_id in &self.dir_edge_list {
            if let Some(de) = graph.directed_edge(de_id) {
                if let Some(edge) = graph.edge(de.edge()) {
                    env.expand_to_include_envelope(edge.envelope());
                }
            }
        }
        self.env = Some(env);
        env
    }

    /// Returns the cached [`Envelope`] if already computed via [`Self::create`] or
    /// [`Self::get_envelope`].
    #[inline]
    pub const fn cached_envelope(&self) -> Option<&Envelope> {
        self.env.as_ref()
    }

    /// Computes depths for all directed edges in this subgraph given the known
    /// `outside_depth` to the right of its rightmost edge (`BufferSubgraph::computeDepth`).
    pub fn compute_depth(&self, outside_depth: i32, graph: &mut PlanarGraph) -> GeosResult<()> {
        self.clear_visited_edges(graph);

        let de_id = self
            .finder
            .edge()
            .ok_or_else(|| GeosError::topology("BufferSubgraph rightmost edge not found"))?;

        // Right side of line returned by finder is on the outside.
        Self::set_edge_depths_in_graph(graph, de_id, Position::Right, outside_depth)?;
        Self::copy_sym_depths(graph, de_id)?;

        self.compute_depths(de_id, graph)
    }

    /// Marks all directed edges whose depths indicate they bound the result area
    /// (`BufferSubgraph::findResultEdges`).
    ///
    /// Polygon shells are oriented CW, so edges with interior depth (`>= 1`) on the RHS
    /// and exterior depth (`<= 0`) on the LHS (and not interior area edges) are selected.
    pub fn find_result_edges(&self, graph: &mut PlanarGraph) {
        for &de_id in &self.dir_edge_list {
            if let Some(de) = graph.directed_edge_mut(de_id) {
                if de.get_depth(Position::Right) >= 1
                    && de.get_depth(Position::Left) <= 0
                    && !de.is_interior_area_edge()
                {
                    de.set_in_result(true);
                }
            }
        }
    }

    /// Compares two subgraphs by the X coordinate of their rightmost coordinate
    /// (`BufferSubgraph::compareTo`).
    pub fn compare_to(&self, other: &Self) -> i32 {
        let a = self
            .rightmost_coord
            .expect("BufferSubgraph rightmost_coord must be initialized before compare_to");
        let b = other
            .rightmost_coord
            .expect("BufferSubgraph rightmost_coord must be initialized before compare_to");
        if a.x < b.x {
            -1
        } else if a.x > b.x {
            1
        } else {
            0
        }
    }

    /// Ordering comparator placing subgraphs in descending order of rightmost X coordinate
    /// (matching GEOS `BufferSubgraphGT`).
    #[inline]
    pub fn cmp_descending(&self, other: &Self) -> Ordering {
        let a_x = self.rightmost_coord.map_or(f64::NEG_INFINITY, |c| c.x);
        let b_x = other.rightmost_coord.map_or(f64::NEG_INFINITY, |c| c.x);
        b_x.total_cmp(&a_x)
    }

    fn add_reachable(&mut self, start_node: NodeId, graph: &mut PlanarGraph) -> GeosResult<()> {
        let mut node_stack = vec![start_node];
        while let Some(node_id) = node_stack.pop() {
            if graph
                .node_map()
                .get(node_id)
                .is_some_and(GraphComponent::is_visited)
            {
                continue;
            }
            self.add(node_id, &mut node_stack, graph)?;
        }
        Ok(())
    }

    fn add(
        &mut self,
        node_id: NodeId,
        node_stack: &mut Vec<NodeId>,
        graph: &mut PlanarGraph,
    ) -> GeosResult<()> {
        let outgoing: Vec<DirectedEdgeId> = {
            let node = graph
                .node_map_mut()
                .get_mut(node_id)
                .ok_or_else(|| GeosError::topology("Invalid NodeId in BufferSubgraph::add"))?;
            node.set_visited(true);
            let star = node.directed_edges().ok_or_else(|| {
                GeosError::topology("Node missing DirectedEdgeStar in BufferSubgraph::add")
            })?;
            star.iter().collect()
        };

        self.nodes.push(node_id);

        for de_id in outgoing {
            self.dir_edge_list.push(de_id);
            let sym_id = graph
                .directed_edge(de_id)
                .and_then(|de| de.sym())
                .ok_or_else(|| GeosError::topology("DirectedEdge missing sym in BufferSubgraph"))?;
            let sym_node_id = graph
                .directed_edge(sym_id)
                .and_then(|de| de.node())
                .ok_or_else(|| {
                    GeosError::topology("Symmetric DirectedEdge missing node in BufferSubgraph")
                })?;
            let visited = graph
                .node_map()
                .get(sym_node_id)
                .ok_or_else(|| GeosError::topology("Invalid sym NodeId in BufferSubgraph"))?
                .is_visited();
            if !visited {
                node_stack.push(sym_node_id);
            }
        }

        Ok(())
    }

    fn clear_visited_edges(&self, graph: &mut PlanarGraph) {
        for &de_id in &self.dir_edge_list {
            if let Some(de) = graph.directed_edge_mut(de_id) {
                de.set_visited(false);
            }
        }
    }

    /// Computes depths for all directed edges via breadth-first traversal of nodes.
    fn compute_depths(
        &self,
        start_edge: DirectedEdgeId,
        graph: &mut PlanarGraph,
    ) -> GeosResult<()> {
        let mut nodes_visited = fx_hash_set_with_capacity::<NodeId>(self.nodes.len());
        let mut node_queue: VecDeque<NodeId> = VecDeque::new();

        let start_node = graph
            .directed_edge(start_edge)
            .and_then(|de| de.node())
            .ok_or_else(|| GeosError::topology("Start DirectedEdge missing node"))?;
        node_queue.push_back(start_node);
        nodes_visited.insert(start_node);
        if let Some(de) = graph.directed_edge_mut(start_edge) {
            de.set_visited(true);
        }

        while let Some(node_id) = node_queue.pop_front() {
            nodes_visited.insert(node_id);

            // Compute depths around node, starting at a visited edge with known depths.
            Self::compute_node_depth(node_id, graph)?;

            // Queue all adjacent unvisited nodes.
            let outgoing: Vec<DirectedEdgeId> = {
                let node = graph.node_map().get(node_id).ok_or_else(|| {
                    GeosError::topology("Invalid NodeId in BufferSubgraph::computeDepths")
                })?;
                let star = node.directed_edges().ok_or_else(|| {
                    GeosError::topology("Node missing DirectedEdgeStar in computeDepths")
                })?;
                star.iter().collect()
            };

            for de_id in outgoing {
                let sym_id = graph
                    .directed_edge(de_id)
                    .and_then(|de| de.sym())
                    .ok_or_else(|| {
                        GeosError::topology("DirectedEdge missing sym in computeDepths")
                    })?;
                let sym = graph.directed_edge(sym_id).ok_or_else(|| {
                    GeosError::topology("Invalid sym DirectedEdgeId in computeDepths")
                })?;
                if sym.is_visited() {
                    continue;
                }
                let adj_node = sym.node().ok_or_else(|| {
                    GeosError::topology("Symmetric DirectedEdge missing node in computeDepths")
                })?;
                if nodes_visited.insert(adj_node) {
                    node_queue.push_back(adj_node);
                }
            }
        }

        Ok(())
    }

    fn compute_node_depth(node_id: NodeId, graph: &mut PlanarGraph) -> GeosResult<()> {
        let (node_coord, ordered) = {
            let node = graph
                .node_map()
                .get(node_id)
                .ok_or_else(|| GeosError::topology("Invalid NodeId in computeNodeDepth"))?;
            let star = node.directed_edges().ok_or_else(|| {
                GeosError::topology("Node missing DirectedEdgeStar in computeNodeDepth")
            })?;
            (*node.coordinate(), star.iter().collect::<Vec<_>>())
        };

        // Find a visited dirEdge (or one whose sym is visited) to start at.
        let mut start_pos: Option<usize> = None;
        for (idx, &de_id) in ordered.iter().enumerate() {
            let de = graph
                .directed_edge(de_id)
                .ok_or_else(|| GeosError::topology("Invalid DirectedEdgeId in computeNodeDepth"))?;
            let sym_visited = de
                .sym()
                .and_then(|sid| graph.directed_edge(sid))
                .is_some_and(|s| s.is_visited());
            if de.is_visited() || sym_visited {
                start_pos = Some(idx);
                break;
            }
        }

        let Some(pos) = start_pos else {
            return Err(GeosError::topology_at_xyz(
                "unable to find edge to compute depths at",
                node_coord.x,
                node_coord.y,
                node_coord.z,
            ));
        };

        let start_edge_id = ordered[pos];
        let (start_depth, target_last_depth) = {
            let start_de = graph.directed_edge(start_edge_id).ok_or_else(|| {
                GeosError::topology("Invalid start DirectedEdgeId in computeNodeDepth")
            })?;
            (
                start_de.get_depth(Position::Left),
                start_de.get_depth(Position::Right),
            )
        };

        // Propagate depths CCW around the star in O(degree) without cloning the graph's edges.
        let mut curr_depth = start_depth;
        for &next_de_id in ordered[(pos + 1)..].iter().chain(ordered[..pos].iter()) {
            Self::set_edge_depths_in_graph(graph, next_de_id, Position::Right, curr_depth)?;
            curr_depth = graph
                .directed_edge(next_de_id)
                .ok_or_else(|| GeosError::topology("Invalid DirectedEdgeId after depth set"))?
                .get_depth(Position::Left);
        }

        if curr_depth != target_last_depth {
            let c = *graph
                .directed_edge(start_edge_id)
                .ok_or_else(|| GeosError::topology("Invalid start DirectedEdgeId"))?
                .coordinate();
            return Err(GeosError::topology_at_xyz(
                "depth mismatch at ",
                c.x,
                c.y,
                c.z,
            ));
        }

        // Mark all star edges visited and copy depths to sym edges.
        for &de_id in &ordered {
            if let Some(de) = graph.directed_edge_mut(de_id) {
                de.set_visited(true);
            }
            Self::copy_sym_depths(graph, de_id)?;
        }

        Ok(())
    }

    fn set_edge_depths_in_graph(
        graph: &mut PlanarGraph,
        de_id: DirectedEdgeId,
        position: Position,
        new_depth: i32,
    ) -> GeosResult<()> {
        let (edge_id, is_forward) = {
            let de = graph
                .directed_edge(de_id)
                .ok_or_else(|| GeosError::topology("Invalid DirectedEdgeId"))?;
            (de.edge(), de.is_forward())
        };
        let raw_delta = graph
            .edge(edge_id)
            .ok_or_else(|| GeosError::topology("Invalid EdgeId"))?
            .depth_delta();
        let depth_delta = if is_forward { raw_delta } else { -raw_delta };
        let direction_factor = if position == Position::Left { -1 } else { 1 };
        let opposite_pos = position.opposite();
        let opposite_depth = new_depth + depth_delta * direction_factor;

        let de = graph
            .directed_edge_mut(de_id)
            .ok_or_else(|| GeosError::topology("Invalid DirectedEdgeId"))?;
        de.set_depth(position, new_depth)?;
        de.set_depth(opposite_pos, opposite_depth)
    }

    fn copy_sym_depths(graph: &mut PlanarGraph, de_id: DirectedEdgeId) -> GeosResult<()> {
        let (sym_id, left_depth, right_depth) = {
            let de = graph
                .directed_edge(de_id)
                .ok_or_else(|| GeosError::topology("Invalid DirectedEdgeId in copySymDepths"))?;
            let sym_id = de.sym().ok_or_else(|| {
                GeosError::topology("DirectedEdge missing symmetric partner in copySymDepths")
            })?;
            (
                sym_id,
                de.get_depth(Position::Left),
                de.get_depth(Position::Right),
            )
        };
        let sym = graph
            .directed_edge_mut(sym_id)
            .ok_or_else(|| GeosError::topology("Invalid sym DirectedEdgeId in copySymDepths"))?;
        sym.set_depth(Position::Left, right_depth)?;
        sym.set_depth(Position::Right, left_depth)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::buffer::node_factory::BufferNodeFactory;
    use crate::core::{CoordinateSequence, CoordinateXY, Location};
    use crate::noding::geomgraph::{Edge, Label};

    #[test]
    fn buffer_subgraph_creates_computes_depths_and_selects_result_edges() {
        let mut graph = PlanarGraph::with_factory(BufferNodeFactory::instance());
        // CW square [0, 10]^2 with Left=Exterior, Right=Interior => depth_delta = -1
        let lbl = Label::with_geom_area(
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
            .map(|&(a, b)| {
                let mut e = Edge::from_sequence(CoordinateSequence::from_xy(&[a, b]), lbl);
                e.set_depth_delta(-1);
                e
            })
            .collect();
        graph.add_edges(edges).unwrap();

        let start_node = graph.get_nodes()[0];
        let mut sg = BufferSubgraph::new();
        sg.create(start_node, &mut graph).unwrap();

        assert_eq!(sg.nodes().len(), 4);
        assert_eq!(sg.directed_edges().len(), 8);
        assert_eq!(sg.rightmost_coordinate().unwrap().x, 10.0);
        let env = sg.get_envelope(&graph);
        assert_eq!(env, Envelope::from_xy(0.0, 10.0, 0.0, 10.0));

        sg.compute_depth(0, &mut graph).unwrap();
        sg.find_result_edges(&mut graph);

        // Exactly the 4 forward CW edges have depth Right=1, Left=0 -> inResult = true
        let in_result_count = graph
            .directed_edges()
            .iter()
            .filter(|de| de.is_in_result())
            .count();
        assert_eq!(in_result_count, 4);
        for de in graph.directed_edges() {
            if de.is_forward() {
                assert!(de.is_in_result());
                assert_eq!(de.get_depth(Position::Left), 0);
                assert_eq!(de.get_depth(Position::Right), 1);
            } else {
                assert!(!de.is_in_result());
                assert_eq!(de.get_depth(Position::Left), 1);
                assert_eq!(de.get_depth(Position::Right), 0);
            }
        }
    }
}
