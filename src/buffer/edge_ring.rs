//! Minimal and maximal buffer edge rings (`MinimalEdgeRing`, `MaximalEdgeRing`) matching
//! GEOS 3.15.1 (`include/geos/operation/buffer/MinimalEdgeRing.h`,
//! `src/operation/buffer/MinimalEdgeRing.cpp`,
//! `include/geos/operation/buffer/MaximalEdgeRing.h`,
//! `src/operation/buffer/MaximalEdgeRing.cpp`).

use crate::core::{GeosError, GeosResult};
use crate::geom::GeometryFactory;
use crate::noding::geomgraph::{
    DirectedEdge, DirectedEdgeId, EdgeRing, EdgeRingId, EdgeRingKind, PlanarGraph,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum LinkState {
    ScanningForIncoming,
    LinkingToOutgoing,
}

/// A ring of edges with the property that no node has degree greater than 2
/// (`geos::operation::buffer::MinimalEdgeRing`).
///
/// These are the form of rings required to represent polygons under the OGC SFS
/// spatial data model.
#[derive(Debug, Clone)]
pub struct MinimalEdgeRing {
    inner: EdgeRing,
}

impl MinimalEdgeRing {
    /// Builds a `MinimalEdgeRing` starting at `start`, registering `ring_id` onto each
    /// directed edge's minimal-ring slot and constructing its [`crate::geom::LinearRing`].
    pub fn new(
        ring_id: EdgeRingId,
        start: DirectedEdgeId,
        geometry_factory: GeometryFactory,
        graph: &mut PlanarGraph,
    ) -> GeosResult<Self> {
        let inner = EdgeRing::build(
            ring_id,
            EdgeRingKind::Minimal,
            start,
            geometry_factory,
            graph,
        )?;
        Ok(Self { inner })
    }

    /// Returns the next directed edge in a minimal ring (`MinimalEdgeRing::getNext`).
    #[inline]
    pub const fn get_next(de: &DirectedEdge) -> Option<DirectedEdgeId> {
        de.next_min()
    }

    /// Assigns the minimal [`EdgeRingId`] on `de` (`MinimalEdgeRing::setEdgeRing`).
    #[inline]
    pub fn set_edge_ring(de: &mut DirectedEdge, er: Option<EdgeRingId>) {
        de.set_min_edge_ring(er);
    }

    /// Returns a reference to the underlying [`EdgeRing`].
    #[inline]
    pub const fn as_edge_ring(&self) -> &EdgeRing {
        &self.inner
    }

    /// Returns a mutable reference to the underlying [`EdgeRing`].
    #[inline]
    pub fn as_edge_ring_mut(&mut self) -> &mut EdgeRing {
        &mut self.inner
    }

    /// Consumes this wrapper and returns the underlying [`EdgeRing`].
    #[inline]
    pub fn into_edge_ring(self) -> EdgeRing {
        self.inner
    }
}

/// A ring of directed edges which may contain nodes of degree > 2
/// (`geos::operation::buffer::MaximalEdgeRing`).
///
/// A `MaximalEdgeRing` can be decomposed into one or more [`MinimalEdgeRing`]s via
/// [`Self::link_directed_edges_for_minimal_edge_rings`] followed by
/// [`Self::build_minimal_rings_into_arena`].
#[derive(Debug, Clone)]
pub struct MaximalEdgeRing {
    inner: EdgeRing,
}

impl MaximalEdgeRing {
    /// Builds a `MaximalEdgeRing` starting at `start`, registering `ring_id` onto each
    /// directed edge's maximal-ring slot and constructing its [`crate::geom::LinearRing`].
    pub fn new(
        ring_id: EdgeRingId,
        start: DirectedEdgeId,
        geometry_factory: GeometryFactory,
        graph: &mut PlanarGraph,
    ) -> GeosResult<Self> {
        let inner = EdgeRing::build(
            ring_id,
            EdgeRingKind::Maximal,
            start,
            geometry_factory,
            graph,
        )?;
        Ok(Self { inner })
    }

    /// Returns the next directed edge in a maximal ring (`MaximalEdgeRing::getNext`).
    #[inline]
    pub const fn get_next(de: &DirectedEdge) -> Option<DirectedEdgeId> {
        de.next()
    }

    /// Assigns the maximal [`EdgeRingId`] on `de` (`MaximalEdgeRing::setEdgeRing`).
    #[inline]
    pub fn set_edge_ring(de: &mut DirectedEdge, er: Option<EdgeRingId>) {
        de.set_edge_ring(er);
    }

    /// Returns a reference to the underlying [`EdgeRing`].
    #[inline]
    pub const fn as_edge_ring(&self) -> &EdgeRing {
        &self.inner
    }

    /// Returns a mutable reference to the underlying [`EdgeRing`].
    #[inline]
    pub fn as_edge_ring_mut(&mut self) -> &mut EdgeRing {
        &mut self.inner
    }

    /// Consumes this wrapper and returns the underlying [`EdgeRing`].
    #[inline]
    pub fn into_edge_ring(self) -> EdgeRing {
        self.inner
    }

    /// For all nodes in this maximal ring, links the directed edges at each node in CW order
    /// to form minimal edge rings (`MaximalEdgeRing::linkDirectedEdgesForMinimalEdgeRings`).
    pub fn link_directed_edges_for_minimal_edge_rings(
        &self,
        ring_id: EdgeRingId,
        graph: &mut PlanarGraph,
    ) -> GeosResult<()> {
        Self::link_minimal_edges_for_ring(self.inner.start_de(), ring_id, graph)
    }

    /// Links minimal directed edges for the maximal ring `ring_id` starting at `start_de`.
    pub fn link_minimal_edges_for_ring(
        start_de: DirectedEdgeId,
        ring_id: EdgeRingId,
        graph: &mut PlanarGraph,
    ) -> GeosResult<()> {
        let max_steps = graph.directed_edges().len().max(1);
        let mut steps = 0usize;
        let mut de_id = start_de;

        loop {
            let (node_id, next_id) = {
                let de = graph.directed_edge(de_id).ok_or_else(|| {
                    GeosError::topology(
                        "Invalid DirectedEdgeId in linkDirectedEdgesForMinimalEdgeRings",
                    )
                })?;
                let node_id = de.node().ok_or_else(|| {
                    GeosError::topology(
                        "DirectedEdge missing node in linkDirectedEdgesForMinimalEdgeRings",
                    )
                })?;
                let next_id = de.next().ok_or_else(|| {
                    GeosError::topology(
                        "DirectedEdge missing next in linkDirectedEdgesForMinimalEdgeRings",
                    )
                })?;
                (node_id, next_id)
            };

            Self::link_node_minimal_directed_edges(node_id, ring_id, graph)?;

            de_id = next_id;
            steps += 1;
            if de_id == start_de {
                break;
            }
            if steps > max_steps {
                return Err(GeosError::topology(
                    "Cycle exceeded graph edge count in linkDirectedEdgesForMinimalEdgeRings",
                ));
            }
        }

        Ok(())
    }

    fn link_node_minimal_directed_edges(
        node_id: crate::noding::geomgraph::NodeId,
        er: EdgeRingId,
        graph: &mut PlanarGraph,
    ) -> GeosResult<()> {
        // Collect result area edges in CCW order from the node's DirectedEdgeStar,
        // matching DirectedEdgeStar::linkMinimalDirectedEdges without cloning the BTreeMap.
        let result_area_edges: Vec<DirectedEdgeId> = {
            let node = graph
                .node_map()
                .get(node_id)
                .ok_or_else(|| GeosError::topology("Invalid NodeId in linkMinimalDirectedEdges"))?;
            let star = node.directed_edges().ok_or_else(|| {
                GeosError::topology("Node missing DirectedEdgeStar in linkMinimalDirectedEdges")
            })?;
            let directed_edges = graph.directed_edges();
            star.iter()
                .filter(|&id| {
                    let de = &directed_edges[id.0];
                    let sym_in_result = de
                        .sym()
                        .is_some_and(|sym_id| directed_edges[sym_id.0].is_in_result());
                    de.is_in_result() || sym_in_result
                })
                .collect()
        };

        let directed_edges = graph.directed_edges_mut();
        let mut first_out: Option<DirectedEdgeId> = None;
        let mut incoming: Option<DirectedEdgeId> = None;
        let mut state = LinkState::ScanningForIncoming;

        for &next_out_id in result_area_edges.iter().rev() {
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

    /// Builds [`MinimalEdgeRing`]s from a maximal ring starting at `start_de`, pushing each
    /// constructed [`EdgeRing`] into `ring_arena` and returning their allocated [`EdgeRingId`]s
    /// (`MaximalEdgeRing::buildMinimalRings`).
    pub fn build_minimal_rings_into_arena(
        start_de: DirectedEdgeId,
        geometry_factory: GeometryFactory,
        graph: &mut PlanarGraph,
        ring_arena: &mut Vec<EdgeRing>,
    ) -> GeosResult<Vec<EdgeRingId>> {
        let max_steps = graph.directed_edges().len().max(1);
        let mut steps = 0usize;
        let mut min_ring_ids = Vec::new();
        let mut de_id = start_de;

        loop {
            let (has_min_ring, next_id) = {
                let de = graph.directed_edge(de_id).ok_or_else(|| {
                    GeosError::topology("Invalid DirectedEdgeId in buildMinimalRings")
                })?;
                let next_id = de.next().ok_or_else(|| {
                    GeosError::topology("DirectedEdge missing next in buildMinimalRings")
                })?;
                (de.min_edge_ring().is_some(), next_id)
            };

            if !has_min_ring {
                let min_id = EdgeRingId(ring_arena.len());
                let min_er = MinimalEdgeRing::new(min_id, de_id, geometry_factory, graph)?;
                ring_arena.push(min_er.into_edge_ring());
                min_ring_ids.push(min_id);
            }

            de_id = next_id;
            steps += 1;
            if de_id == start_de {
                break;
            }
            if steps > max_steps {
                return Err(GeosError::topology(
                    "Cycle exceeded graph edge count in buildMinimalRings",
                ));
            }
        }

        Ok(min_ring_ids)
    }

    /// Builds minimal rings for `self` into `ring_arena` (`MaximalEdgeRing::buildMinimalRings`).
    pub fn build_minimal_rings(
        &self,
        geometry_factory: GeometryFactory,
        graph: &mut PlanarGraph,
        ring_arena: &mut Vec<EdgeRing>,
    ) -> GeosResult<Vec<EdgeRingId>> {
        Self::build_minimal_rings_into_arena(
            self.inner.start_de(),
            geometry_factory,
            graph,
            ring_arena,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::buffer::node_factory::BufferNodeFactory;
    use crate::core::{CoordinateSequence, CoordinateXY, Location};
    use crate::noding::geomgraph::{Edge, Label};

    #[test]
    fn maximal_ring_splits_pinched_hole_into_minimal_rings() {
        // Outer CW square [0, 10]^2 with a CCW diamond hole touching the top edge at (5, 10)
        // so node (5, 10) has degree 4 (2 incoming, 2 outgoing in-result edges).
        let gf = GeometryFactory::new();
        let lbl = Label::with_geom_area(
            0,
            Location::Boundary,
            Location::Exterior,
            Location::Interior,
        );
        let segs = [
            // Outer CW boundary split at (5, 10)
            (CoordinateXY::new(0.0, 0.0), CoordinateXY::new(0.0, 10.0)),
            (CoordinateXY::new(0.0, 10.0), CoordinateXY::new(5.0, 10.0)),
            (CoordinateXY::new(5.0, 10.0), CoordinateXY::new(10.0, 10.0)),
            (CoordinateXY::new(10.0, 10.0), CoordinateXY::new(10.0, 0.0)),
            (CoordinateXY::new(10.0, 0.0), CoordinateXY::new(0.0, 0.0)),
            // Inner CCW diamond hole touching (5, 10): (5,10)->(3,6)->(5,2)->(7,6)->(5,10)
            (CoordinateXY::new(5.0, 10.0), CoordinateXY::new(3.0, 6.0)),
            (CoordinateXY::new(3.0, 6.0), CoordinateXY::new(5.0, 2.0)),
            (CoordinateXY::new(5.0, 2.0), CoordinateXY::new(7.0, 6.0)),
            (CoordinateXY::new(7.0, 6.0), CoordinateXY::new(5.0, 10.0)),
        ];

        let mut graph = PlanarGraph::with_factory(BufferNodeFactory::instance());
        let edges: Vec<Edge> = segs
            .iter()
            .map(|&(a, b)| Edge::from_sequence(CoordinateSequence::from_xy(&[a, b]), lbl))
            .collect();
        graph.add_edges(edges).unwrap();

        for de in graph.directed_edges_mut() {
            if de.is_forward() {
                de.set_in_result(true);
            }
        }
        graph.link_result_directed_edges().unwrap();

        let max_id = EdgeRingId(0);
        let mut max_er = MaximalEdgeRing::new(max_id, DirectedEdgeId(0), gf, &mut graph).unwrap();
        assert!(max_er.as_edge_ring_mut().max_node_degree(max_id, &graph) > 2);

        max_er
            .link_directed_edges_for_minimal_edge_rings(max_id, &mut graph)
            .unwrap();

        let mut arena = vec![max_er.into_edge_ring()];
        let min_ids = MaximalEdgeRing::build_minimal_rings_into_arena(
            arena[0].start_de(),
            gf,
            &mut graph,
            &mut arena,
        )
        .unwrap();

        // Must split into 1 outer CW shell and 1 inner CCW hole
        assert_eq!(min_ids.len(), 2);
        let shells = min_ids.iter().filter(|id| !arena[id.0].is_hole()).count();
        let holes = min_ids.iter().filter(|id| arena[id.0].is_hole()).count();
        assert_eq!(shells, 1);
        assert_eq!(holes, 1);
    }
}
