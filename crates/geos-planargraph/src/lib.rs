//! Safe arena-indexed PlanarGraph, EdgeGraph, LineDissolver, LineMerger, LineSequencer, and SpanningTree for geos-rs.

#![forbid(unsafe_code)]

pub mod dissolve;
pub mod edgegraph;
pub mod linemerge;
pub mod planargraph;
pub mod spanning;

pub use dissolve::{DissolveEdgeData, DissolveEdgeGraph, DissolveHalfEdge, LineDissolver};
pub use edgegraph::{
    EdgeGraph, EdgeGraphBuilder, HalfEdge, HalfEdgeId, MarkData, MarkHalfEdge, MarkedEdge,
};
pub use linemerge::{
    EdgeString, LineMergeDirectedEdge, LineMergeEdge, LineMergeGraph, LineMerger, LineSequencer,
};
pub use planargraph::{
    ConnectedSubgraphFinder, DirEdgeId, DirectedEdge, DirectedEdgeStar, Edge, EdgeId,
    GraphComponent, GraphComponentFlags, Node, NodeId, NodeMap, PlanarGraph, Subgraph,
};
pub use spanning::SpanningTree;

#[cfg(test)]
mod tests {
    use super::*;
    use geos_core::{CoordinateSequence, CoordinateXY};
    use geos_geom::{Curve, Geometry, GeometryFactory, GeometryTypeId, SimpleCurve};

    fn xy(x: f64, y: f64) -> CoordinateXY {
        CoordinateXY::new(x, y)
    }

    fn make_line(gf: &GeometryFactory, pts: &[(f64, f64)]) -> Geometry {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| xy(x, y)).collect();
        gf.create_line_string(CoordinateSequence::from_xy(&coords))
            .unwrap()
            .into()
    }

    fn make_poly(gf: &GeometryFactory, pts: &[(f64, f64)]) -> Geometry {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| xy(x, y)).collect();
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&coords))
            .unwrap()
            .into()
    }

    #[test]
    fn planar_graph_and_edge_graph_reexports_work_together() {
        let gf = GeometryFactory::new();

        // Two disconnected components:
        // Component 1: triangle (0,0)-(4,0)-(2,3)-(0,0) plus tail (4,0)-(6,0)
        // Component 2: single segment (10,0)-(12,0)
        let segments = [
            (xy(0.0, 0.0), xy(4.0, 0.0)),
            (xy(4.0, 0.0), xy(2.0, 3.0)),
            (xy(2.0, 3.0), xy(0.0, 0.0)),
            (xy(4.0, 0.0), xy(6.0, 0.0)),
            (xy(10.0, 0.0), xy(12.0, 0.0)),
        ];

        let mut pg: PlanarGraph = PlanarGraph::new();
        for &(p0, p1) in &segments {
            let n0 = pg.get_or_add_node(p0);
            let n1 = pg.get_or_add_node(p1);
            pg.add_edge(n0, n1, p1, p0).unwrap();
        }

        assert_eq!(pg.num_nodes(), 6);
        assert_eq!(pg.num_edges(), 5);
        assert_eq!(pg.find_nodes_of_degree(3).len(), 1);
        assert_eq!(pg.find_nodes_of_degree(2).len(), 2);
        assert_eq!(pg.find_nodes_of_degree(1).len(), 3);

        let mut finder = ConnectedSubgraphFinder::new(&mut pg);
        let subgraphs = finder.get_connected_subgraphs();
        assert_eq!(subgraphs.len(), 2);
        let mut edge_counts: Vec<usize> = subgraphs.iter().map(Subgraph::num_edges).collect();
        edge_counts.sort_unstable();
        assert_eq!(edge_counts, vec![1, 4]);

        // Build matching EdgeGraph via EdgeGraphBuilder and verify degrees and CCW star sorting.
        let geoms: Vec<Geometry> = segments
            .iter()
            .map(|&(a, b)| make_line(&gf, &[(a.x, a.y), (b.x, b.y)]))
            .collect();
        let eg = EdgeGraphBuilder::build_many(&geoms);
        assert_eq!(eg.num_vertices(), 6);
        assert_eq!(eg.len(), 10);
        for v_edge in eg.get_vertex_edges() {
            assert!(eg.is_edges_sorted(v_edge));
        }
        let junction = eg.vertex_edge(&xy(4.0, 0.0)).unwrap();
        assert_eq!(eg.degree(junction), 3);

        // Verify MarkHalfEdge & EdgeGraph<MarkData> root exports.
        let mut mg: EdgeGraph<MarkData> = EdgeGraph::new();
        let he = mg.add_edge_xy(xy(0.0, 0.0), xy(4.0, 0.0)).unwrap();
        assert!(!MarkHalfEdge::is_marked_in(&mg, he));
        MarkHalfEdge::mark_both_in(&mut mg, he);
        assert!(MarkHalfEdge::is_marked_in(&mg, he));
        assert!(MarkHalfEdge::is_marked_in(&mg, mg.sym(he)));
    }

    #[test]
    fn dissolve_merge_and_sequence_pipeline_via_root_exports() {
        let gf = GeometryFactory::new();

        // Two adjacent unit squares sharing edge (1,0)-(1,1)
        let sq1 = make_poly(
            &gf,
            &[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)],
        );
        let sq2 = make_poly(
            &gf,
            &[(1.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0), (1.0, 0.0)],
        );
        let pair: Geometry = gf.create_geometry_collection(vec![sq1, sq2]).into();

        // Dissolve removes the duplicated shared interior edge and produces 3 chains.
        let dissolved = LineDissolver::dissolve(&pair);
        assert_eq!(
            dissolved.geometry_type_id(),
            GeometryTypeId::MultiLineString
        );
        assert_eq!(dissolved.num_geometries(), 3);

        // Undirected vs directed LineMerger on opposing chains meeting at (1,0).
        let seg_a = make_line(&gf, &[(0.0, 0.0), (1.0, 0.0)]);
        let seg_b = make_line(&gf, &[(2.0, 0.0), (1.0, 0.0)]);

        let mut undirected = LineMerger::new();
        undirected.add(&seg_a);
        undirected.add(&seg_b);
        let merged_undirected = undirected.get_merged_line_strings().unwrap();
        assert_eq!(merged_undirected.len(), 1);
        assert_eq!(merged_undirected[0].num_points(), 3);

        let mut directed = LineMerger::directed();
        directed.add(&seg_a);
        directed.add(&seg_b);
        let merged_directed = directed.get_merged_line_strings().unwrap();
        assert_eq!(merged_directed.len(), 2);

        // LineSequencer orders scrambled Eulerian path segments into a contiguous sequence.
        let scrambled: Geometry = gf
            .create_multi_line_string(vec![
                gf.create_line_string(CoordinateSequence::from_xy(&[xy(2.0, 0.0), xy(3.0, 0.0)]))
                    .unwrap(),
                gf.create_line_string(CoordinateSequence::from_xy(&[xy(0.0, 0.0), xy(1.0, 0.0)]))
                    .unwrap(),
                gf.create_line_string(CoordinateSequence::from_xy(&[xy(2.0, 0.0), xy(1.0, 0.0)]))
                    .unwrap(),
            ])
            .into();
        assert!(!LineSequencer::is_sequenced(&scrambled));
        let sequenced = LineSequencer::sequence(&scrambled).unwrap().unwrap();
        assert!(LineSequencer::is_sequenced(&sequenced));
        assert_eq!(sequenced.num_geometries(), 3);
    }

    #[test]
    fn spanning_tree_mst_weighted_graph_ties_and_mixed_forest() {
        let gf = GeometryFactory::new();

        // K4 with known weights:
        // (0,0)-(1,0): 1.0  (selected)
        // (1,0)-(1,2): 2.0  (selected)
        // (0,0)-(0,3): 3.0  (selected)
        // (0,3)-(1,2): sqrt(2) ~ 1.414 (shorter than 3.0 -> replaces (0,0)-(0,3))
        // (0,0)-(1,2): sqrt(5) ~ 2.236 (cycle)
        // (1,0)-(0,3): sqrt(10) ~ 3.162 (cycle)
        let e0 = make_line(&gf, &[(0.0, 0.0), (1.0, 0.0)]); // 1.0
        let e1 = make_line(&gf, &[(1.0, 0.0), (1.0, 2.0)]); // 2.0
        let e2 = make_line(&gf, &[(0.0, 0.0), (0.0, 3.0)]); // 3.0
        let e3 = make_line(&gf, &[(0.0, 3.0), (1.0, 2.0)]); // sqrt(2)
        let e4 = make_line(&gf, &[(0.0, 0.0), (1.0, 2.0)]); // sqrt(5)
        let e5 = make_line(&gf, &[(1.0, 0.0), (0.0, 3.0)]); // sqrt(10)

        let geoms = vec![e0, e1, e2, e3, e4, e5];
        let mst = SpanningTree::mst_geometries(&geoms);
        assert_eq!(mst, vec![1, 1, 0, 1, 0, 0]);
        let total_weight: f64 = geoms
            .iter()
            .zip(&mst)
            .filter(|&(_, &c)| c > 0)
            .map(|(g, _)| g.length())
            .sum();
        assert!((total_weight - (1.0 + 2.0 + 2.0_f64.sqrt())).abs() < 1e-12);

        // Equal-weight tie-breaking is deterministic by original input index:
        // Unit square with four exact length-1 edges -> first three selected, fourth dropped.
        let s0 = make_line(&gf, &[(0.0, 0.0), (1.0, 0.0)]);
        let s1 = make_line(&gf, &[(1.0, 0.0), (1.0, 1.0)]);
        let s2 = make_line(&gf, &[(1.0, 1.0), (0.0, 1.0)]);
        let s3 = make_line(&gf, &[(0.0, 1.0), (0.0, 0.0)]);
        assert_eq!(
            SpanningTree::mst_geometries(&[s0, s1, s2, s3]),
            vec![1, 1, 1, 0]
        );

        // Forest with mixed geometry types, closed loops, and curved components.
        let pt: Geometry = gf.create_point_xy(xy(99.0, 99.0)).into();
        let closed = make_line(&gf, &[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 0.0)]);
        let poly = make_poly(
            &gf,
            &[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)],
        );
        let arc: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                xy(10.0, 0.0),
                xy(11.0, 1.0),
                xy(12.0, 0.0),
            ]))
            .unwrap()
            .into(); // length = pi
        let comp: Geometry = gf
            .create_compound_curve(vec![
                SimpleCurve::LineString(
                    gf.create_line_string(CoordinateSequence::from_xy(&[
                        xy(12.0, 0.0),
                        xy(13.0, 0.0),
                    ]))
                    .unwrap(),
                ),
                SimpleCurve::LineString(
                    gf.create_line_string(CoordinateSequence::from_xy(&[
                        xy(13.0, 0.0),
                        xy(14.0, 0.0),
                    ]))
                    .unwrap(),
                ),
            ])
            .unwrap()
            .into(); // length = 2.0
        let short_island = make_line(&gf, &[(50.0, 0.0), (50.5, 0.0)]); // length = 0.5

        let forest = SpanningTree::mst_geometries(&[pt, closed, poly, arc, comp, short_island]);
        // short_island (0.5) -> component 1; comp (2.0) + arc (pi) -> component 2
        assert_eq!(forest, vec![0, 0, 0, 2, 2, 1]);

        // Also exercise SpanningTree::mst_curves directly.
        let c1 = Curve::LineString(
            gf.create_line_string(CoordinateSequence::from_xy(&[xy(0.0, 0.0), xy(1.0, 0.0)]))
                .unwrap(),
        );
        let c2 = Curve::LineString(
            gf.create_line_string(CoordinateSequence::from_xy(&[xy(1.0, 0.0), xy(2.0, 0.0)]))
                .unwrap(),
        );
        assert_eq!(SpanningTree::mst_curves(&[c1, c2]), vec![1, 1]);
    }
}
