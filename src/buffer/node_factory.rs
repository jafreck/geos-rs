//! Buffer planar graph node factory (`geos::operation::buffer::BufferNodeFactory`) matching
//! GEOS 3.15.1 (`include/geos/operation/buffer/BufferNodeFactory.h`,
//! `src/operation/buffer/BufferNodeFactory.cpp`).

use crate::core::Coordinate;
use crate::noding::geomgraph::{Node, NodeFactory, NodeStarKind};

/// Creates [`Node`] instances with [`crate::noding::geomgraph::DirectedEdgeStar`] stars for use
/// in the [`crate::noding::geomgraph::PlanarGraph`] constructed during buffer operations
/// (`geos::operation::buffer::BufferNodeFactory`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub struct BufferNodeFactory;

impl BufferNodeFactory {
    /// Creates a new `BufferNodeFactory`.
    #[inline]
    pub const fn new() -> Self {
        Self
    }

    /// Returns a shared static reference to the stateless `BufferNodeFactory`
    /// (`BufferNodeFactory::instance`).
    #[inline]
    pub const fn instance() -> &'static Self {
        &Self
    }
}

impl NodeFactory for BufferNodeFactory {
    #[inline]
    fn create_node(&self, coord: Coordinate) -> Node {
        Node::with_directed_edges(coord)
    }

    #[inline]
    fn star_kind(&self) -> NodeStarKind {
        NodeStarKind::DirectedEdges
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::noding::geomgraph::PlanarGraph;

    #[test]
    fn buffer_node_factory_creates_directed_edge_nodes() {
        let factory = BufferNodeFactory::instance();
        assert_eq!(factory.star_kind(), NodeStarKind::DirectedEdges);

        let coord = Coordinate::new_xyz(1.0, 2.0, 3.0);
        let node = factory.create_node(coord);
        assert_eq!(node.coordinate(), &coord);
        assert!(node.directed_edges().is_some());

        let mut graph = PlanarGraph::with_factory(factory);
        let nid = graph.add_node_coord(coord);
        assert!(graph
            .node_map()
            .get(nid)
            .unwrap()
            .directed_edges()
            .is_some());
    }
}
