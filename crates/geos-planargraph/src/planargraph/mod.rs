//! Safe arena-indexed planar graph framework matching GEOS 3.15.1 (`geos::planargraph`).

pub mod graph;
pub mod subgraph;

pub use graph::{
    DirEdgeId, DirectedEdge, DirectedEdgeStar, Edge, EdgeId, GraphComponent, GraphComponentFlags,
    Node, NodeId, NodeMap, PlanarGraph,
};
pub use subgraph::{ConnectedSubgraphFinder, Subgraph};
