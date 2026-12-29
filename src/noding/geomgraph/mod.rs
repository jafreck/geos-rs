//! Safe arena-indexed topology graph (`geos::geomgraph` and `geos::operation::GeometryGraphOperation`)
//! matching GEOS 3.15.1 with zero raw pointers.

pub mod edge;
pub mod geometry_graph;
pub mod index;
pub mod label;
pub mod node;
pub mod planar_graph;

pub use edge::{
    DirectedEdge, DirectedEdgeId, Edge, EdgeEnd, EdgeEndId, EdgeEndOrderKey, EdgeId,
    EdgeIntersection, EdgeIntersectionList, EdgeList, EdgeNodingValidator, EdgeRing, EdgeRingId,
    EdgeRingKind,
};
pub use geometry_graph::{GeometryGraph, GeometryGraphOperation};
pub use index::{
    EdgeHandle, EdgeSetIntersector, EdgeStore, MonotoneChain, MonotoneChainEdge,
    MonotoneChainIndexer, SegmentIntersector, SimpleEdgeSetIntersector,
    SimpleMCSweepLineIntersector, SimpleSweepLineIntersector, SweepLineEvent, SweepLineEventType,
    SweepLineSegment,
};
pub use label::{Depth, GraphComponent, GraphComponentData, Label, TopologyLocation};
pub use node::{
    DefaultNodeFactory, DirectedEdgeStar, DirectedNodeFactory, EdgeEndNodeFactory, EdgeEndStar,
    Node, NodeFactory, NodeId, NodeMap, NodeStar, NodeStarKind,
};
pub use planar_graph::PlanarGraph;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::algorithm::LineIntersector;
    use crate::core::{
        BoundaryNodeRule, Coordinate, CoordinateSequence, CoordinateXY, Dimension, Envelope,
        IntersectionMatrix, Location, Position,
    };
    use crate::geom::{Geometry, GeometryFactory};

    #[test]
    fn end_to_end_geomgraph_polygon_with_hole_rings_depths_and_covered_lines() {
        let gf = GeometryFactory::new();

        // Outer CW square [0, 10]^2 with interior on RHS, depth_delta = -1 (L=Ext(0), R=Int(1))
        let area_lbl = Label::with_geom_area(
            0,
            Location::Boundary,
            Location::Exterior,
            Location::Interior,
        );
        let mut pg = PlanarGraph::with_directed_edges();

        let outer_coords = [
            (CoordinateXY::new(0.0, 0.0), CoordinateXY::new(0.0, 10.0)),
            (CoordinateXY::new(0.0, 10.0), CoordinateXY::new(10.0, 10.0)),
            (CoordinateXY::new(10.0, 10.0), CoordinateXY::new(10.0, 0.0)),
            (CoordinateXY::new(10.0, 0.0), CoordinateXY::new(0.0, 0.0)),
        ];
        // Inner CCW hole [3, 7]^2 (interior of polygon is on RHS of CCW hole)
        let hole_coords = [
            (CoordinateXY::new(3.0, 3.0), CoordinateXY::new(7.0, 3.0)),
            (CoordinateXY::new(7.0, 3.0), CoordinateXY::new(7.0, 7.0)),
            (CoordinateXY::new(7.0, 7.0), CoordinateXY::new(3.0, 7.0)),
            (CoordinateXY::new(3.0, 7.0), CoordinateXY::new(3.0, 3.0)),
        ];

        let mut raw_edges = Vec::new();
        for &(a, b) in outer_coords.iter().chain(hole_coords.iter()) {
            let mut e = Edge::from_sequence(CoordinateSequence::from_xy(&[a, b]), area_lbl);
            e.set_depth_delta(-1);
            raw_edges.push(e);
        }

        // Validate noding of all 8 edges before adding to PlanarGraph
        EdgeNodingValidator::check_valid_edges(&raw_edges).unwrap();

        pg.add_edges(raw_edges).unwrap();

        // Mark forward edges as in-result
        for de in pg.directed_edges_mut() {
            if de.is_forward() {
                de.set_in_result(true);
            }
        }
        pg.link_result_directed_edges().unwrap();

        let shell = EdgeRing::build(
            EdgeRingId(0),
            EdgeRingKind::Maximal,
            DirectedEdgeId(0),
            gf,
            &mut pg,
        )
        .unwrap();
        let hole = EdgeRing::build(
            EdgeRingId(1),
            EdgeRingKind::Maximal,
            DirectedEdgeId(8),
            gf,
            &mut pg,
        )
        .unwrap();
        assert!(!shell.is_hole());
        assert!(hole.is_hole());

        let mut rings = vec![shell, hole];
        EdgeRing::set_shell(EdgeRingId(1), EdgeRingId(0), &mut rings);
        assert!(rings[0].is_shell());
        assert!(!rings[1].is_shell());
        assert_eq!(rings[1].shell(), Some(EdgeRingId(0)));
        assert_eq!(rings[0].holes(), &[EdgeRingId(1)]);

        // Point inside shell outside hole vs inside hole
        assert!(rings[0].contains_point(&CoordinateXY::new(1.0, 1.0), &rings));
        assert!(!rings[0].contains_point(&CoordinateXY::new(5.0, 5.0), &rings));

        let poly = rings[0].to_polygon(&rings, &gf).unwrap();
        assert!((poly.area() - (100.0 - 16.0)).abs() < 1e-12);

        // Compute depths around node (0, 0)
        let n00 = pg.find_node(&CoordinateXY::new(0.0, 0.0)).unwrap();
        let seed_de = DirectedEdgeId(0);
        let seed_edge = pg.directed_edge(seed_de).unwrap().edge();
        let edge_copy = pg.edge(seed_edge).unwrap().clone();
        pg.directed_edge_mut(seed_de)
            .unwrap()
            .set_edge_depths(&edge_copy, Position::Left, 0)
            .unwrap();
        assert_eq!(
            pg.directed_edge(seed_de)
                .unwrap()
                .get_depth(Position::Right),
            1
        );

        let star = pg
            .node_map()
            .get(n00)
            .unwrap()
            .directed_edges()
            .unwrap()
            .clone();
        let edges_snapshot: Vec<Edge> = pg.edges().to_vec();
        star.compute_depths(seed_de, &edges_snapshot, pg.directed_edges_mut())
            .unwrap();

        // IM update on an edge with dual geometry label
        let mut im = IntersectionMatrix::new();
        let dual_lbl = Label::with_area(Location::Boundary, Location::Interior, Location::Exterior);
        Edge::update_im_from_label(&dual_lbl, &mut im);
        assert_eq!(im.get(Location::Boundary, Location::Boundary), Dimension::L);
        assert_eq!(im.get(Location::Interior, Location::Interior), Dimension::A);
        assert_eq!(im.get(Location::Exterior, Location::Exterior), Dimension::A);
    }

    #[test]
    fn geometry_graph_self_nodes_envelope_filter_and_multithreaded_determinism() {
        let gf = GeometryFactory::new();

        // Self-intersecting bowtie polyline
        let bowtie: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(0.0, 10.0),
            ]))
            .unwrap()
            .into();

        // Disjoint envelope filters out edge -> no self-intersections reported
        let mut gg_filtered = GeometryGraph::new(0, Some(bowtie.as_ref())).unwrap();
        let mut li = LineIntersector::new();
        let far_env = Envelope::from_xy(100.0, 200.0, 100.0, 200.0);
        let si_far = gg_filtered.compute_self_nodes(&mut li, true, Some(&far_env));
        assert!(!si_far.has_intersection());

        // Full self-node computation finds (5, 5) across 4 threads deterministically
        let run = || -> (Vec<Coordinate>, Vec<CoordinateXY>) {
            let mut gg = GeometryGraph::with_boundary_node_rule(
                0,
                Some(bowtie.as_ref()),
                BoundaryNodeRule::Mod2,
            )
            .unwrap();
            let mut li_local = LineIntersector::new();
            let si = gg.compute_self_nodes(&mut li_local, true, None);
            assert!(si.has_proper_interior_intersection());
            let node_coords: Vec<Coordinate> =
                gg.node_map().iter().map(|(_, n)| *n.coordinate()).collect();
            let mut splits = Vec::new();
            gg.compute_split_edges(&mut splits);
            let split_starts: Vec<CoordinateXY> =
                splits.iter().map(|e| e.coordinate_xy(0)).collect();
            (node_coords, split_starts)
        };

        let baseline = run();
        assert_eq!(baseline.0.len(), 3); // (0,0), (0,10), (5,5)
        assert_eq!(baseline.1.len(), 3); // split into 3 sub-edges

        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }

    #[test]
    fn collapsed_edge_covered_line_edges_minimal_rings_and_star_conflicts() {
        let gf = GeometryFactory::new();

        // Collapsed area edge (zero-width V: A -> B -> A)
        let collapsed = Edge::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]),
            Label::with_geom_area(
                0,
                Location::Boundary,
                Location::Interior,
                Location::Exterior,
            ),
        );
        assert!(collapsed.is_collapsed());
        let line_collapse = collapsed.collapsed_edge();
        assert_eq!(line_collapse.num_points(), 2);
        assert!(line_collapse.label().is_line_for(0));
        assert_eq!(line_collapse.label().get_on(0), Location::Boundary);

        // DirectedEdgeStar::find_covered_line_edges + compute_labelling + link_minimal_directed_edges
        // Square polygon [0,10]^2 plus a diagonal line inside it from (0,0) to (5,5)
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon_shell(shell).unwrap().into();
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 5.0),
            ]))
            .unwrap()
            .into();
        let gg0 = GeometryGraph::new(0, Some(poly.as_ref())).unwrap();
        let gg1 = GeometryGraph::new(1, Some(line.as_ref())).unwrap();

        let mut pg = PlanarGraph::with_directed_edges();
        // Two CCW polygon boundary edges incident at (0,0) oriented so interior is on RHS of in-result edges:
        // e0: (0,0) -> (0,10), Left=Ext, Right=Int (forward is in-result)
        // e1: (10,0) -> (0,0), Left=Ext, Right=Int (forward is in-result, sym at (0,0) is incoming)
        // e2: (0,0) -> (5,5) line edge from geom 1 lying in interior of geom 0
        let area_lbl = Label::with_geom_area(
            0,
            Location::Boundary,
            Location::Exterior,
            Location::Interior,
        );
        let line_lbl = Label::with_geom_on(1, Location::Interior);

        let e0 = Edge::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(0.0, 10.0),
            ]),
            area_lbl,
        );
        let e1 = Edge::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]),
            area_lbl,
        );
        let e2 = Edge::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 5.0),
            ]),
            line_lbl,
        );

        let ids = pg.add_edges([e0, e1, e2]).unwrap();
        assert_eq!(ids.len(), 3);

        // Forward edges of e0 (de0) and e1 (de2) are in result
        pg.directed_edge_mut(DirectedEdgeId(0))
            .unwrap()
            .set_in_result(true);
        pg.directed_edge_mut(DirectedEdgeId(2))
            .unwrap()
            .set_in_result(true);

        // Compute labelling on star at (0, 0)
        let n0 = pg.find_node(&CoordinateXY::new(0.0, 0.0)).unwrap();
        let mut star = pg
            .node_map()
            .get(n0)
            .unwrap()
            .directed_edges()
            .unwrap()
            .clone();
        let edges_copy: Vec<Edge> = pg.edges().to_vec();
        star.compute_labelling(&[&gg0, &gg1], &edges_copy, pg.directed_edges_mut())
            .unwrap();
        assert_eq!(star.label().get_on(0), Location::Interior);
        assert_eq!(star.label().get_on(1), Location::Interior);
        // Line edge e2 (de4) gets geom 0 location = Interior propagated from polygon sides
        assert_eq!(
            pg.directed_edge(DirectedEdgeId(4))
                .unwrap()
                .label()
                .get_on(0),
            Location::Interior
        );

        // Covered line edge detection: e2 lies inside the result polygon wedge at (0,0)
        // Make e2 a line edge (area label for geom 0 not set -> use pure line label test)
        let mut pg2 = PlanarGraph::with_directed_edges();
        let e0b = Edge::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(0.0, 10.0),
            ]),
            area_lbl,
        );
        let e1b = Edge::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]),
            area_lbl,
        );
        let e2b = Edge::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 5.0),
            ]),
            Label::with_geom_on(1, Location::Interior),
        );
        pg2.add_edges([e0b, e1b, e2b]).unwrap();
        pg2.directed_edge_mut(DirectedEdgeId(0))
            .unwrap()
            .set_in_result(true);
        pg2.directed_edge_mut(DirectedEdgeId(2))
            .unwrap()
            .set_in_result(true);

        let n0b = pg2.find_node(&CoordinateXY::new(0.0, 0.0)).unwrap();
        let star2 = pg2
            .node_map()
            .get(n0b)
            .unwrap()
            .directed_edges()
            .unwrap()
            .clone();
        let des_copy = pg2.directed_edges().to_vec();
        star2.find_covered_line_edges(pg2.edges_mut(), &des_copy);
        assert!(pg2.edge(EdgeId(2)).unwrap().is_covered_set());
        assert!(pg2.edge(EdgeId(2)).unwrap().is_covered());

        // link_all_directed_edges & set_visited_edge
        pg2.link_all_directed_edges().unwrap();
        pg2.set_visited_edge(DirectedEdgeId(0), true);
        assert!(pg2.directed_edge(DirectedEdgeId(0)).unwrap().is_visited());
        assert!(pg2.directed_edge(DirectedEdgeId(1)).unwrap().is_visited());

        // Side-location conflict detection in EdgeEndStar
        let bad_a = EdgeEnd::new(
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
        .unwrap();
        let bad_b = EdgeEnd::new(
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
        .unwrap();
        let mut bad_ends = vec![bad_a, bad_b];
        let mut bad_star = EdgeEndStar::new();
        bad_star.insert_edge_end(EdgeEndId(0), &bad_ends[0]);
        bad_star.insert_edge_end(EdgeEndId(1), &bad_ends[1]);
        assert!(!bad_star.is_area_labels_consistent(&gg0, &mut bad_ends));
        assert!(bad_star.propagate_side_labels(0, &mut bad_ends).is_err());
    }
}
