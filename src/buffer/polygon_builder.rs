//! Buffer polygon assembler (`geos::operation::buffer::PolygonBuilder`) matching GEOS 3.15.1
//! (`include/geos/operation/buffer/PolygonBuilder.h`,
//! `src/operation/buffer/PolygonBuilder.cpp`).

use crate::algorithm::{IndexedPointInAreaLocator, PointOnGeometryLocator};
use crate::core::{Envelope, GeosError, GeosResult, Location};
use crate::geom::{Geometry, GeometryFactory, GeometryRef, Polygon};
use crate::noding::geomgraph::{DirectedEdgeId, EdgeRing, EdgeRingId, NodeId, PlanarGraph};

use crate::buffer::edge_ring::MaximalEdgeRing;

/// Forms [`Polygon`] geometries out of a [`PlanarGraph`] of directed edges whose result
/// boundary edges have been marked `is_in_result` (`geos::operation::buffer::PolygonBuilder`).
pub struct PolygonBuilder {
    geometry_factory: GeometryFactory,
    rings: Vec<EdgeRing>,
    shell_list: Vec<EdgeRingId>,
    shell_locators: Vec<Option<IndexedPointInAreaLocator>>,
}

impl PolygonBuilder {
    /// Creates a new `PolygonBuilder` using `geometry_factory`.
    #[inline]
    pub const fn new(geometry_factory: GeometryFactory) -> Self {
        Self {
            geometry_factory,
            rings: Vec::new(),
            shell_list: Vec::new(),
            shell_locators: Vec::new(),
        }
    }

    /// Adds a complete [`PlanarGraph`] containing one or more polygons (possibly with holes)
    /// (`PolygonBuilder::add(PlanarGraph*)`).
    pub fn add_graph(&mut self, graph: &mut PlanarGraph) -> GeosResult<()> {
        let dir_edges: Vec<DirectedEdgeId> = (0..graph.directed_edges().len())
            .map(DirectedEdgeId)
            .collect();
        let nodes = graph.get_nodes();
        self.add(&dir_edges, &nodes, graph)
    }

    /// Adds a subset of directed edges and nodes forming a subgraph of `graph`
    /// (`PolygonBuilder::add(dirEdges, nodes)`).
    pub fn add(
        &mut self,
        dir_edges: &[DirectedEdgeId],
        nodes: &[NodeId],
        graph: &mut PlanarGraph,
    ) -> GeosResult<()> {
        graph.link_result_directed_edges_for_nodes(nodes)?;

        let mut max_edge_rings = Vec::new();
        self.build_maximal_edge_rings(dir_edges, graph, &mut max_edge_rings)?;

        let mut free_hole_list = Vec::new();
        let mut edge_rings = Vec::new();
        self.build_minimal_edge_rings(
            &max_edge_rings,
            graph,
            &mut free_hole_list,
            &mut edge_rings,
        )?;

        self.sort_shells_and_holes(&edge_rings, &mut free_hole_list);

        if !free_hole_list.is_empty() {
            self.ensure_shell_locators()?;
            self.place_free_holes(&free_hole_list);
        }

        Ok(())
    }

    /// Computes and returns the built [`Polygon`] geometries wrapped as [`Geometry`]
    /// (`PolygonBuilder::getPolygons`).
    pub fn get_polygons(&self) -> GeosResult<Vec<Geometry>> {
        let mut result_poly_list = Vec::with_capacity(self.shell_list.len());
        for &shell_id in &self.shell_list {
            let poly = self.rings[shell_id.0].to_polygon(&self.rings, &self.geometry_factory)?;
            result_poly_list.push(Geometry::Polygon(poly));
        }
        Ok(result_poly_list)
    }

    /// Computes and returns the built [`Polygon`] geometries directly.
    pub fn get_polygon_geoms(&self) -> GeosResult<Vec<Polygon>> {
        let mut result_poly_list = Vec::with_capacity(self.shell_list.len());
        for &shell_id in &self.shell_list {
            let poly = self.rings[shell_id.0].to_polygon(&self.rings, &self.geometry_factory)?;
            result_poly_list.push(poly);
        }
        Ok(result_poly_list)
    }

    fn push_shell(&mut self, shell_id: EdgeRingId) {
        self.shell_list.push(shell_id);
        self.shell_locators.push(None);
    }

    fn build_maximal_edge_rings(
        &mut self,
        dir_edges: &[DirectedEdgeId],
        graph: &mut PlanarGraph,
        max_edge_rings: &mut Vec<EdgeRingId>,
    ) -> GeosResult<()> {
        for &de_id in dir_edges {
            let should_build = {
                let de = graph.directed_edge(de_id).ok_or_else(|| {
                    GeosError::topology("Invalid DirectedEdgeId in buildMaximalEdgeRings")
                })?;
                de.is_in_result() && de.label().is_area() && de.edge_ring().is_none()
            };

            if should_build {
                let ring_id = EdgeRingId(self.rings.len());
                let er = MaximalEdgeRing::new(ring_id, de_id, self.geometry_factory, graph)?;
                er.as_edge_ring().set_in_result(graph);
                self.rings.push(er.into_edge_ring());
                max_edge_rings.push(ring_id);
            }
        }
        Ok(())
    }

    fn build_minimal_edge_rings(
        &mut self,
        max_edge_rings: &[EdgeRingId],
        graph: &mut PlanarGraph,
        free_hole_list: &mut Vec<EdgeRingId>,
        edge_rings: &mut Vec<EdgeRingId>,
    ) -> GeosResult<()> {
        for &er_id in max_edge_rings {
            let max_deg = self.rings[er_id.0].max_node_degree(er_id, graph);
            if max_deg > 2 {
                let start_de = self.rings[er_id.0].start_de();
                MaximalEdgeRing::link_minimal_edges_for_ring(start_de, er_id, graph)?;
                let min_edge_rings = MaximalEdgeRing::build_minimal_rings_into_arena(
                    start_de,
                    self.geometry_factory,
                    graph,
                    &mut self.rings,
                )?;

                // At this point we can go ahead and place holes if this ring forms a polygon.
                if let Some(shell_id) = self.find_shell(&min_edge_rings)? {
                    self.place_polygon_holes(shell_id, &min_edge_rings);
                    self.push_shell(shell_id);
                } else {
                    free_hole_list.extend(min_edge_rings);
                }
            } else {
                edge_rings.push(er_id);
            }
        }
        Ok(())
    }

    fn find_shell(&self, min_edge_rings: &[EdgeRingId]) -> GeosResult<Option<EdgeRingId>> {
        let mut shell_count = 0usize;
        let mut shell: Option<EdgeRingId> = None;

        for &er_id in min_edge_rings {
            if !self.rings[er_id.0].is_hole() {
                shell = Some(er_id);
                shell_count += 1;
            }
        }

        if shell_count > 1 {
            return Err(GeosError::topology(
                "found two shells in MinimalEdgeRing list",
            ));
        }

        Ok(shell)
    }

    fn place_polygon_holes(&mut self, shell_id: EdgeRingId, min_edge_rings: &[EdgeRingId]) {
        for &er_id in min_edge_rings {
            if self.rings[er_id.0].is_hole() {
                EdgeRing::set_shell(er_id, shell_id, &mut self.rings);
            }
        }
    }

    fn sort_shells_and_holes(
        &mut self,
        edge_rings: &[EdgeRingId],
        free_hole_list: &mut Vec<EdgeRingId>,
    ) {
        for &er_id in edge_rings {
            if self.rings[er_id.0].is_hole() {
                free_hole_list.push(er_id);
            } else {
                self.push_shell(er_id);
            }
        }
    }

    fn ensure_shell_locators(&mut self) -> GeosResult<()> {
        for idx in 0..self.shell_list.len() {
            if self.shell_locators[idx].is_none() {
                let shell_id = self.shell_list[idx];
                let ring = self.rings[shell_id.0].linear_ring().ok_or_else(|| {
                    GeosError::illegal_state("Shell EdgeRing LinearRing not computed")
                })?;
                let locator = IndexedPointInAreaLocator::from_ref(GeometryRef::LinearRing(ring))?;
                self.shell_locators[idx] = Some(locator);
            }
        }
        Ok(())
    }

    fn place_free_holes(&mut self, free_hole_list: &[EdgeRingId]) {
        for &hole_id in free_hole_list {
            // Only place this hole if it doesn't yet have a shell.
            if self.rings[hole_id.0].shell().is_none() {
                if let Some(shell_id) = self.find_edge_ring_containing(hole_id) {
                    EdgeRing::set_shell(hole_id, shell_id, &mut self.rings);
                }
                // Holes lying outside all shells are eroded elements and simply discarded.
            }
        }
    }

    fn find_edge_ring_containing(&self, test_er_id: EdgeRingId) -> Option<EdgeRingId> {
        let test_ring = self.rings[test_er_id.0].linear_ring()?;
        let test_env = test_ring.envelope_internal();
        let mut min_shell: Option<EdgeRingId> = None;
        let mut min_shell_env: Option<&Envelope> = None;

        for (idx, &try_shell_id) in self.shell_list.iter().enumerate() {
            let Some(try_shell_ring) = self.rings[try_shell_id.0].linear_ring() else {
                continue;
            };
            let try_shell_env = try_shell_ring.envelope_internal();

            // The hole envelope cannot equal the shell envelope
            // (also guards against testing rings against themselves).
            if try_shell_env == test_env {
                continue;
            }
            // Hole envelope must be contained in shell envelope.
            if !try_shell_env.contains(test_env) {
                continue;
            }

            let is_contained = match crate::polygonize::EdgeRing::pt_not_in_list(
                test_ring.coordinates_ro(),
                try_shell_ring.coordinates_ro(),
            ) {
                Some(test_pt) => self.shell_locators[idx]
                    .as_ref()
                    .is_some_and(|loc| loc.locate(&test_pt) != Location::Exterior),
                None => false,
            };

            if is_contained {
                let is_smaller = match min_shell_env {
                    None => true,
                    Some(env) => env.contains(try_shell_env),
                };
                if is_smaller {
                    min_shell = Some(try_shell_id);
                    min_shell_env = Some(try_shell_env);
                }
            }
        }

        min_shell
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::buffer::node_factory::BufferNodeFactory;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::noding::geomgraph::{Edge, Label};

    #[test]
    fn polygon_builder_assembles_shell_with_free_hole() {
        let gf = GeometryFactory::new();
        let lbl = Label::with_geom_area(
            0,
            Location::Boundary,
            Location::Exterior,
            Location::Interior,
        );

        let outer = [
            (CoordinateXY::new(0.0, 0.0), CoordinateXY::new(0.0, 10.0)),
            (CoordinateXY::new(0.0, 10.0), CoordinateXY::new(10.0, 10.0)),
            (CoordinateXY::new(10.0, 10.0), CoordinateXY::new(10.0, 0.0)),
            (CoordinateXY::new(10.0, 0.0), CoordinateXY::new(0.0, 0.0)),
        ];
        // Disjoint CCW hole inside [0, 10]^2
        let hole = [
            (CoordinateXY::new(3.0, 3.0), CoordinateXY::new(7.0, 3.0)),
            (CoordinateXY::new(7.0, 3.0), CoordinateXY::new(7.0, 7.0)),
            (CoordinateXY::new(7.0, 7.0), CoordinateXY::new(3.0, 7.0)),
            (CoordinateXY::new(3.0, 7.0), CoordinateXY::new(3.0, 3.0)),
        ];

        let mut graph = PlanarGraph::with_factory(BufferNodeFactory::instance());
        let edges: Vec<Edge> = outer
            .iter()
            .chain(hole.iter())
            .map(|&(a, b)| Edge::from_sequence(CoordinateSequence::from_xy(&[a, b]), lbl))
            .collect();
        graph.add_edges(edges).unwrap();

        for de in graph.directed_edges_mut() {
            if de.is_forward() {
                de.set_in_result(true);
            }
        }

        let mut builder = PolygonBuilder::new(gf);
        builder.add_graph(&mut graph).unwrap();
        let polys = builder.get_polygon_geoms().unwrap();
        assert_eq!(polys.len(), 1);
        assert_eq!(polys[0].num_interior_rings(), 1);
        assert!((polys[0].area() - 84.0).abs() < 1e-12);
    }
}
