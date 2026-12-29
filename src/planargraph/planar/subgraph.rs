//! [`Subgraph`] and [`ConnectedSubgraphFinder`] matching GEOS 3.15.1
//! (`include/geos/planargraph/Subgraph.h`, `src/planargraph/Subgraph.cpp`,
//! `include/geos/planargraph/algorithm/ConnectedSubgraphFinder.h`,
//! `src/planargraph/algorithm/ConnectedSubgraphFinder.cpp`).

use std::collections::BTreeSet;

use super::graph::{DirEdgeId, EdgeId, NodeId, NodeMap, PlanarGraph};

// ============================================================================
// Subgraph
// ============================================================================

/// A subgraph of a [`PlanarGraph`] (`geos::planargraph::Subgraph`).
///
/// Stores a subset of [`EdgeId`]s from a parent graph together with their associated
/// [`DirEdgeId`]s and [`NodeId`]s (indexed by coordinate in a [`NodeMap`]).
/// Because it stores value-owned arena handles rather than a borrow of the parent graph,
/// callers can freely inspect a [`Subgraph`] while mutating `visited`/`marked` flags
/// on the parent [`PlanarGraph`].
#[derive(Debug, Clone, Default)]
pub struct Subgraph {
    edges: BTreeSet<EdgeId>,
    dir_edges: Vec<DirEdgeId>,
    node_map: NodeMap,
}

impl Subgraph {
    /// Constructs an empty [`Subgraph`].
    #[inline]
    pub fn new() -> Self {
        Self {
            edges: BTreeSet::new(),
            dir_edges: Vec::new(),
            node_map: NodeMap::new(),
        }
    }

    /// Adds `edge_id` and its associated directed edges and endpoint nodes from `graph`
    /// to this subgraph (`Subgraph::add`).
    ///
    /// Returns `true` if the edge was newly inserted, or `false` if it was already present.
    pub fn add<E, D, N>(&mut self, graph: &PlanarGraph<E, D, N>, edge_id: EdgeId) -> bool {
        if !self.edges.insert(edge_id) {
            return false;
        }
        let edge = graph.edge(edge_id);
        for de_id in edge.dir_edges().into_iter().flatten() {
            self.dir_edges.push(de_id);
            let from_node = graph.dir_edge(de_id).from_node();
            let coord = graph.node(from_node).coordinate();
            self.node_map.add(coord, from_node);
        }
        true
    }

    /// Returns `true` if `edge_id` is contained in this subgraph (`Subgraph::contains`).
    #[inline]
    pub fn contains(&self, edge_id: EdgeId) -> bool {
        self.edges.contains(&edge_id)
    }

    /// Returns the set of [`EdgeId`]s in this subgraph.
    #[inline]
    pub fn edges(&self) -> &BTreeSet<EdgeId> {
        &self.edges
    }

    /// Iterates the [`EdgeId`]s in this subgraph in ascending handle order.
    #[inline]
    pub fn edge_iter(&self) -> impl Iterator<Item = EdgeId> + '_ {
        self.edges.iter().copied()
    }

    /// Returns the [`DirEdgeId`]s in this subgraph in the order their parent edges were added.
    #[inline]
    pub fn dir_edges(&self) -> &[DirEdgeId] {
        &self.dir_edges
    }

    /// Returns the [`NodeMap`] of nodes in this subgraph, ordered by 2D coordinate.
    #[inline]
    pub fn node_map(&self) -> &NodeMap {
        &self.node_map
    }

    /// Iterates the [`NodeId`]s in this subgraph in ascending 2D coordinate order.
    #[inline]
    pub fn node_iter(&self) -> impl Iterator<Item = NodeId> + '_ {
        self.node_map.node_ids()
    }

    /// Returns all [`NodeId`]s in this subgraph in ascending 2D coordinate order.
    pub fn nodes(&self) -> Vec<NodeId> {
        self.node_map.nodes()
    }

    /// Returns the number of edges in this subgraph.
    #[inline]
    pub fn num_edges(&self) -> usize {
        self.edges.len()
    }

    /// Returns the number of directed edges in this subgraph.
    #[inline]
    pub fn num_dir_edges(&self) -> usize {
        self.dir_edges.len()
    }

    /// Returns the number of nodes in this subgraph.
    #[inline]
    pub fn num_nodes(&self) -> usize {
        self.node_map.len()
    }

    /// Returns `true` if this subgraph contains no edges.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.edges.is_empty()
    }
}

// ============================================================================
// ConnectedSubgraphFinder
// ============================================================================

/// Finds all connected [`Subgraph`]s of a [`PlanarGraph`]
/// (`geos::planargraph::algorithm::ConnectedSubgraphFinder`).
///
/// Uses the `visited` flag on nodes and an explicit stack (avoiding recursion depth
/// limits on large graphs). Isolated degree-0 nodes are not emitted as subgraphs,
/// matching GEOS C++.
pub struct ConnectedSubgraphFinder<'a, E = (), D = (), N = ()> {
    graph: &'a mut PlanarGraph<E, D, N>,
}

impl<'a, E, D, N> ConnectedSubgraphFinder<'a, E, D, N> {
    /// Creates a [`ConnectedSubgraphFinder`] operating on `graph`.
    #[inline]
    pub fn new(graph: &'a mut PlanarGraph<E, D, N>) -> Self {
        Self { graph }
    }

    /// Convenience helper that finds and returns all connected [`Subgraph`]s of `graph`.
    pub fn find_all(graph: &'a mut PlanarGraph<E, D, N>) -> Vec<Subgraph> {
        Self::new(graph).get_connected_subgraphs()
    }

    /// Computes and returns all connected [`Subgraph`]s in the graph
    /// (`ConnectedSubgraphFinder::getConnectedSubgraphs`).
    pub fn get_connected_subgraphs(&mut self) -> Vec<Subgraph> {
        self.graph.set_nodes_visited(false);

        let mut subgraphs = Vec::new();
        let edge_ids: Vec<EdgeId> = self.graph.edges().to_vec();
        for edge_id in edge_ids {
            let Some(de0) = self.graph.edge(edge_id).dir_edge(0) else {
                continue;
            };
            let node_id = self.graph.dir_edge(de0).from_node();
            if !self.graph.node(node_id).is_visited() {
                subgraphs.push(self.find_subgraph(node_id));
            }
        }
        subgraphs
    }

    fn find_subgraph(&mut self, start_node: NodeId) -> Subgraph {
        let mut subgraph = Subgraph::new();
        self.add_reachable(start_node, &mut subgraph);
        subgraph
    }

    fn add_reachable(&mut self, start_node: NodeId, subgraph: &mut Subgraph) {
        let mut node_stack = vec![start_node];
        while let Some(node_id) = node_stack.pop() {
            if self.graph.node(node_id).is_visited() {
                continue;
            }
            self.add_edges(node_id, &mut node_stack, subgraph);
        }
    }

    fn add_edges(
        &mut self,
        node_id: NodeId,
        node_stack: &mut Vec<NodeId>,
        subgraph: &mut Subgraph,
    ) {
        self.graph.node_mut(node_id).set_visited(true);
        let out_edges: Vec<DirEdgeId> = self.graph.node_out_edges_mut_sorted(node_id).to_vec();
        for de_id in out_edges {
            if let Some(edge_id) = self.graph.dir_edge(de_id).edge() {
                subgraph.add(self.graph, edge_id);
            }
            let to_node = self.graph.dir_edge(de_id).to_node();
            if !self.graph.node(to_node).is_visited() {
                node_stack.push(to_node);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;

    fn add_segment(g: &mut PlanarGraph, p0: CoordinateXY, p1: CoordinateXY) -> EdgeId {
        let n0 = g.get_or_add_node(p0);
        let n1 = g.get_or_add_node(p1);
        g.add_edge(n0, n1, p1, p0).unwrap()
    }

    #[test]
    fn subgraph_add_deduplicates_and_tracks_components() {
        let mut g: PlanarGraph = PlanarGraph::new();
        let e0 = add_segment(
            &mut g,
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(1.0, 0.0),
        );
        let e1 = add_segment(
            &mut g,
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(2.0, 0.0),
        );

        let mut sg = Subgraph::new();
        assert!(sg.is_empty());
        assert!(sg.add(&g, e0));
        assert!(!sg.add(&g, e0)); // duplicate
        assert!(sg.contains(e0));
        assert!(!sg.contains(e1));
        assert_eq!(sg.num_edges(), 1);
        assert_eq!(sg.num_dir_edges(), 2);
        assert_eq!(sg.num_nodes(), 2);

        assert!(sg.add(&g, e1));
        assert_eq!(sg.num_edges(), 2);
        assert_eq!(sg.num_dir_edges(), 4);
        assert_eq!(sg.num_nodes(), 3);
    }

    #[test]
    fn connected_subgraph_finder_multiple_components_and_isolated_node() {
        let mut g: PlanarGraph = PlanarGraph::new();

        // Component 1: triangle (0,0)-(1,0)-(0,1)-(0,0)
        let e0 = add_segment(
            &mut g,
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(1.0, 0.0),
        );
        let e1 = add_segment(
            &mut g,
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(0.0, 1.0),
        );
        let e2 = add_segment(
            &mut g,
            CoordinateXY::new(0.0, 1.0),
            CoordinateXY::new(0.0, 0.0),
        );

        // Isolated node (should not produce a subgraph)
        let _iso = g.add_node(CoordinateXY::new(50.0, 50.0));

        // Component 2: single edge (10,0)-(11,0)
        let e3 = add_segment(
            &mut g,
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(11.0, 0.0),
        );

        // Component 3: self-loop at (20,20)
        let n_loop = g.add_node(CoordinateXY::new(20.0, 20.0));
        let e4 = g
            .add_edge(
                n_loop,
                n_loop,
                CoordinateXY::new(21.0, 20.0),
                CoordinateXY::new(20.0, 21.0),
            )
            .unwrap();

        // Pre-dirty visited flags to ensure finder resets them
        g.set_nodes_visited(true);

        let subgraphs = ConnectedSubgraphFinder::find_all(&mut g);
        assert_eq!(subgraphs.len(), 3);

        assert_eq!(subgraphs[0].num_edges(), 3);
        assert_eq!(subgraphs[0].num_nodes(), 3);
        assert!(subgraphs[0].contains(e0));
        assert!(subgraphs[0].contains(e1));
        assert!(subgraphs[0].contains(e2));

        assert_eq!(subgraphs[1].num_edges(), 1);
        assert_eq!(subgraphs[1].num_nodes(), 2);
        assert!(subgraphs[1].contains(e3));

        assert_eq!(subgraphs[2].num_edges(), 1);
        assert_eq!(subgraphs[2].num_nodes(), 1);
        assert!(subgraphs[2].contains(e4));
    }

    #[test]
    fn connected_subgraph_finder_handles_deep_chain_without_recursion() {
        let mut g: PlanarGraph = PlanarGraph::new();
        let n = 10_000usize;
        for i in 0..n {
            add_segment(
                &mut g,
                CoordinateXY::new(i as f64, 0.0),
                CoordinateXY::new((i + 1) as f64, 0.0),
            );
        }

        let subgraphs = ConnectedSubgraphFinder::find_all(&mut g);
        assert_eq!(subgraphs.len(), 1);
        assert_eq!(subgraphs[0].num_edges(), n);
        assert_eq!(subgraphs[0].num_nodes(), n + 1);
    }
}
