//! Rightmost directed edge finder (`geos::operation::buffer::RightmostEdgeFinder`) matching
//! GEOS 3.15.1 (`include/geos/operation/buffer/RightmostEdgeFinder.h`,
//! `src/operation/buffer/RightmostEdgeFinder.cpp`).

use crate::core::{Coordinate, GeosError, GeosResult, Orientation, Position};
use crate::noding::geomgraph::{DirectedEdgeId, PlanarGraph};

/// Finds the [`DirectedEdgeId`] in a subgraph which has the highest X coordinate,
/// oriented so that the exterior (right-hand side of the world) lies on its RHS
/// (`geos::operation::buffer::RightmostEdgeFinder`).
#[derive(Debug, Clone)]
pub struct RightmostEdgeFinder {
    min_index: isize,
    min_coord: Coordinate,
    min_de: Option<DirectedEdgeId>,
    oriented_de: Option<DirectedEdgeId>,
}

impl Default for RightmostEdgeFinder {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl RightmostEdgeFinder {
    /// Creates a new `RightmostEdgeFinder`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            min_index: -1,
            min_coord: Coordinate::NULL,
            min_de: None,
            oriented_de: None,
        }
    }

    /// Returns the oriented rightmost [`DirectedEdgeId`], if found
    /// (`RightmostEdgeFinder::getEdge`).
    #[inline]
    pub const fn edge(&self) -> Option<DirectedEdgeId> {
        self.oriented_de
    }

    /// Returns the rightmost [`Coordinate`] found (`RightmostEdgeFinder::getCoordinate`).
    #[inline]
    pub const fn coordinate(&self) -> Coordinate {
        self.min_coord
    }

    /// Finds the rightmost directed edge among `dir_edge_list` in `graph`.
    ///
    /// Only forward directed edges are checked, matching GEOS `RightmostEdgeFinder::findEdge`.
    pub fn find_edge(
        &mut self,
        dir_edge_list: &[DirectedEdgeId],
        graph: &PlanarGraph,
    ) -> GeosResult<()> {
        // Check all forward DirectedEdges only. This is still general,
        // because each edge has a forward DirectedEdge.
        for &de_id in dir_edge_list {
            let de = graph.directed_edge(de_id).ok_or_else(|| {
                GeosError::topology("Invalid DirectedEdgeId in RightmostEdgeFinder")
            })?;
            if !de.is_forward() {
                continue;
            }
            self.check_for_rightmost_coordinate(de_id, graph)?;
        }

        if self.min_de.is_none() {
            // See http://trac.osgeo.org/geos/ticket/605#comment:17
            return Err(GeosError::topology(
                "No forward edges found in buffer subgraph",
            ));
        }

        debug_assert!(self.min_index >= 0);

        // If the rightmost point is a node, identify which incident edge is rightmost.
        if self.min_index == 0 {
            self.find_rightmost_edge_at_node(graph)?;
        } else {
            self.find_rightmost_edge_at_vertex(graph)?;
        }

        // Now check that the extreme side is the R side. If not, use the sym instead.
        let min_de_id = self
            .min_de
            .ok_or_else(|| GeosError::topology("Missing rightmost directed edge"))?;
        self.oriented_de = Some(min_de_id);
        let rightmost_side = self.get_rightmost_side(min_de_id, self.min_index, graph)?;
        if rightmost_side == Some(Position::Left) {
            let sym_id = graph
                .directed_edge(min_de_id)
                .and_then(|de| de.sym())
                .ok_or_else(|| {
                    GeosError::topology("Rightmost directed edge missing symmetric partner")
                })?;
            self.oriented_de = Some(sym_id);
        }

        Ok(())
    }

    fn find_rightmost_edge_at_node(&mut self, graph: &PlanarGraph) -> GeosResult<()> {
        let min_de_id = self
            .min_de
            .ok_or_else(|| GeosError::topology("Missing rightmost directed edge at node"))?;
        let node_id = graph
            .directed_edge(min_de_id)
            .and_then(|de| de.node())
            .ok_or_else(|| GeosError::topology("Directed edge missing originating node"))?;
        let node = graph
            .node_map()
            .get(node_id)
            .ok_or_else(|| GeosError::topology("Invalid NodeId in RightmostEdgeFinder"))?;
        let star = node.directed_edges().ok_or_else(|| {
            GeosError::topology("Node missing DirectedEdgeStar in RightmostEdgeFinder")
        })?;

        let mut rightmost_de_id = star
            .rightmost_edge(graph.directed_edges())
            .ok_or_else(|| GeosError::topology("Empty DirectedEdgeStar at rightmost node"))?;

        // The DirectedEdge returned by the star is not necessarily in the forward direction.
        // Use the sym edge if it isn't.
        let rightmost_de = graph
            .directed_edge(rightmost_de_id)
            .ok_or_else(|| GeosError::topology("Invalid rightmost DirectedEdgeId in star"))?;
        if !rightmost_de.is_forward() {
            rightmost_de_id = rightmost_de.sym().ok_or_else(|| {
                GeosError::topology("Rightmost directed edge missing symmetric partner")
            })?;
            let sym_de = graph.directed_edge(rightmost_de_id).ok_or_else(|| {
                GeosError::topology("Invalid symmetric DirectedEdgeId at rightmost node")
            })?;
            let edge = graph
                .edge(sym_de.edge())
                .ok_or_else(|| GeosError::topology("Invalid EdgeId at rightmost node"))?;
            self.min_index = edge.num_points() as isize - 1;
        }

        self.min_de = Some(rightmost_de_id);
        Ok(())
    }

    fn find_rightmost_edge_at_vertex(&mut self, graph: &PlanarGraph) -> GeosResult<()> {
        // The rightmost point is an interior vertex, so it has a segment on either side of it.
        // If these segments are both above or below the rightmost point, determine their
        // relative orientation to decide which is rightmost.
        let min_de_id = self
            .min_de
            .ok_or_else(|| GeosError::topology("Missing rightmost directed edge at vertex"))?;
        let de = graph
            .directed_edge(min_de_id)
            .ok_or_else(|| GeosError::topology("Invalid DirectedEdgeId at rightmost vertex"))?;
        let edge = graph
            .edge(de.edge())
            .ok_or_else(|| GeosError::topology("Invalid EdgeId at rightmost vertex"))?;
        let pts = edge.coordinates();

        if self.min_index <= 0 || (self.min_index as usize) + 1 >= pts.len() {
            return Err(GeosError::topology(
                "Rightmost vertex index out of interior bounds",
            ));
        }

        let idx = self.min_index as usize;
        let p_prev = pts.get_xyz(idx - 1);
        let p_next = pts.get_xyz(idx + 1);
        let orientation = Orientation::index(&self.min_coord, &p_next, &p_prev);
        let use_prev = (p_prev.y < self.min_coord.y
            && p_next.y < self.min_coord.y
            && orientation == Orientation::COUNTERCLOCKWISE)
            || (p_prev.y > self.min_coord.y
                && p_next.y > self.min_coord.y
                && orientation == Orientation::CLOCKWISE);

        // If both segments are on opposite sides, either is safe to select.
        if use_prev {
            self.min_index -= 1;
        }

        Ok(())
    }

    fn check_for_rightmost_coordinate(
        &mut self,
        de_id: DirectedEdgeId,
        graph: &PlanarGraph,
    ) -> GeosResult<()> {
        let de = graph.directed_edge(de_id).ok_or_else(|| {
            GeosError::topology("Invalid DirectedEdgeId in check_for_rightmost_coordinate")
        })?;
        let edge = graph.edge(de.edge()).ok_or_else(|| {
            GeosError::topology("Invalid EdgeId in check_for_rightmost_coordinate")
        })?;
        let coord = edge.coordinates();

        let n = coord.len().saturating_sub(1);
        for i in 0..n {
            let pt = coord.get_xyz(i);
            if self.min_coord.is_null() || pt.x > self.min_coord.x {
                self.min_de = Some(de_id);
                self.min_index = i as isize;
                self.min_coord = pt;
            }
        }
        Ok(())
    }

    fn get_rightmost_side(
        &mut self,
        de_id: DirectedEdgeId,
        index: isize,
        graph: &PlanarGraph,
    ) -> GeosResult<Option<Position>> {
        let mut side = Self::get_rightmost_side_of_segment(de_id, index, graph)?;
        if side.is_none() {
            side = Self::get_rightmost_side_of_segment(de_id, index - 1, graph)?;
        }
        if side.is_none() {
            // Reaching here can indicate that segment is horizontal.
            self.min_coord = Coordinate::NULL;
            self.check_for_rightmost_coordinate(de_id, graph)?;
        }
        Ok(side)
    }

    fn get_rightmost_side_of_segment(
        de_id: DirectedEdgeId,
        i: isize,
        graph: &PlanarGraph,
    ) -> GeosResult<Option<Position>> {
        let de = graph.directed_edge(de_id).ok_or_else(|| {
            GeosError::topology("Invalid DirectedEdgeId in get_rightmost_side_of_segment")
        })?;
        let edge = graph.edge(de.edge()).ok_or_else(|| {
            GeosError::topology("Invalid EdgeId in get_rightmost_side_of_segment")
        })?;
        let coord = edge.coordinates();

        if i < 0 || (i + 1) >= coord.len() as isize {
            return Ok(None);
        }

        let idx = i as usize;
        let p0 = coord.get_xy(idx);
        let p1 = coord.get_xy(idx + 1);
        if p0.y == p1.y {
            return Ok(None);
        }

        if p0.y < p1.y {
            Ok(Some(Position::Right))
        } else {
            Ok(Some(Position::Left))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::buffer::node_factory::BufferNodeFactory;
    use crate::core::{Coord, CoordinateSequence, CoordinateXY, Location};
    use crate::noding::geomgraph::{Edge, Label};

    #[test]
    fn rightmost_edge_finder_cw_and_ccw_rings() {
        let lbl = Label::with_geom_area(
            0,
            Location::Boundary,
            Location::Exterior,
            Location::Interior,
        );

        // CW square: (0,0)->(0,10)->(10,10)->(10,0)->(0,0) as a single closed edge.
        // Rightmost interior vertex is (10,10) or (10,0): going down (10,10)->(10,0) has world on LHS,
        // so RightmostEdgeFinder must pick the symmetric CCW directed edge where world is on RHS.
        let mut graph = PlanarGraph::with_factory(BufferNodeFactory::instance());
        let cw_seq = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(0.0, 10.0),
            CoordinateXY::new(10.0, 10.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(0.0, 0.0),
        ]);
        graph.add_edges([Edge::from_sequence(cw_seq, lbl)]).unwrap();
        let all_des: Vec<DirectedEdgeId> = (0..graph.directed_edges().len())
            .map(DirectedEdgeId)
            .collect();

        let mut finder = RightmostEdgeFinder::new();
        finder.find_edge(&all_des, &graph).unwrap();
        assert_eq!(finder.coordinate().x, 10.0);
        let oriented = finder.edge().unwrap();
        // Forward edge goes downward on x=10 (world on left), so oriented edge must be sym (not forward)
        assert!(!graph.directed_edge(oriented).unwrap().is_forward());

        // Empty list returns TopologyException
        let mut empty_finder = RightmostEdgeFinder::new();
        let err = empty_finder.find_edge(&[], &graph).unwrap_err();
        assert!(matches!(err, GeosError::Topology { .. }));
    }

    #[test]
    fn rightmost_edge_at_node_selects_extreme_edge() {
        let lbl = Label::with_geom_area(
            0,
            Location::Boundary,
            Location::Exterior,
            Location::Interior,
        );
        let mut graph = PlanarGraph::with_factory(BufferNodeFactory::instance());
        // Diamond split at nodes so (10, 5) is a graph node
        let edges = [
            Edge::from_sequence(
                CoordinateSequence::from_xy(&[
                    CoordinateXY::new(10.0, 5.0),
                    CoordinateXY::new(5.0, 10.0),
                ]),
                lbl,
            ),
            Edge::from_sequence(
                CoordinateSequence::from_xy(&[
                    CoordinateXY::new(5.0, 10.0),
                    CoordinateXY::new(0.0, 5.0),
                ]),
                lbl,
            ),
            Edge::from_sequence(
                CoordinateSequence::from_xy(&[
                    CoordinateXY::new(0.0, 5.0),
                    CoordinateXY::new(5.0, 0.0),
                ]),
                lbl,
            ),
            Edge::from_sequence(
                CoordinateSequence::from_xy(&[
                    CoordinateXY::new(5.0, 0.0),
                    CoordinateXY::new(10.0, 5.0),
                ]),
                lbl,
            ),
        ];
        graph.add_edges(edges).unwrap();
        let all_des: Vec<DirectedEdgeId> = (0..graph.directed_edges().len())
            .map(DirectedEdgeId)
            .collect();

        let mut finder = RightmostEdgeFinder::new();
        finder.find_edge(&all_des, &graph).unwrap();
        assert_eq!(finder.coordinate().to_xy(), CoordinateXY::new(10.0, 5.0));
        let oriented = finder.edge().unwrap();
        let de = graph.directed_edge(oriented).unwrap();
        // Oriented edge must go upward (world on RHS): either (5,0)->(10,5) forward or (10,5)->(5,10) forward
        assert!(de.is_forward());
    }
}
