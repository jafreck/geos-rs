//! `overlayng` module for `geos-overlay`.

pub mod coverage_union;
pub mod edge;
pub mod elevation;
pub mod engine;
pub mod graph;
pub mod input;
pub mod label;
pub mod line_builder;
pub mod point_builder;
pub mod polygon_builder;
pub mod robust;
pub mod util;

pub use edge::{Edge, EdgeKey, EdgeMerger, EdgeNodingBuilder, EdgeSourceInfo};
pub use elevation::ElevationModel;
pub use graph::{OverlayEdge, OverlayEdgeId, OverlayGraph, OverlayLabelId, OverlayLabeller};
pub use input::{IndexedPointOnLineLocator, InputGeometry};
pub use label::{OverlayLabel, OverlayOpCode};
pub use util::{
    InherentScaleFilter, LineLimiter, OverlayUtil, PrecisionUtil, RingClipper,
    RobustClipEnvelopeComputer,
};

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY, PrecisionModel};
    use crate::geom::{Geometry, GeometryFactory};

    fn make_square(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Geometry {
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
            CoordinateXY::new(x0, y0),
            CoordinateXY::new(x0, y1),
            CoordinateXY::new(x1, y1),
            CoordinateXY::new(x1, y0),
            CoordinateXY::new(x0, y0),
        ]))
        .unwrap()
        .into()
    }

    #[test]
    fn fixed_precision_snap_rounding_and_collapse_labelling() {
        let gf = GeometryFactory::new();
        // Thin sliver polygon (width 0.2) that collapses under fixed scale 1.0
        let sliver = make_square(&gf, 0.0, 0.0, 0.2, 10.0);
        let box_b = make_square(&gf, -5.0, -5.0, 5.0, 5.0);
        let pm = PrecisionModel::fixed(1.0);

        let mut builder = EdgeNodingBuilder::new(Some(&pm), None);
        let edges = builder.build(&sliver, Some(&box_b)).unwrap();
        assert!(builder.has_edges_for(0));
        assert!(builder.has_edges_for(1));

        let mut graph = OverlayGraph::with_capacity(edges.len());
        for e in edges {
            graph.add_edge(e).unwrap();
        }
        let ig = InputGeometry::new(&sliver, Some(&box_b));
        let mut labeller = OverlayLabeller::new(&mut graph, &ig);
        labeller.compute_labelling().unwrap();
        labeller.mark_result_area_edges(OverlayOpCode::Union);
        labeller.unmark_duplicate_edges_from_result_area();

        // At least one edge should be marked as a collapse for input 0
        let has_collapse_a = graph
            .edge_ids()
            .any(|id| graph.edge_label(id).is_collapse(0));
        assert!(has_collapse_a);
    }

    #[test]
    fn clipping_envelope_with_ring_clipper_and_long_line_limiter() {
        let gf = GeometryFactory::new();
        let poly = make_square(&gf, 0.0, 0.0, 10.0, 10.0);
        // 30-vertex polyline (> MIN_LIMIT_PTS = 20) crossing the polygon once
        let mut coords = Vec::with_capacity(30);
        for i in 0..30 {
            let x = -50.0 + (i as f64) * 5.0;
            coords.push(CoordinateXY::new(x, 5.0));
        }
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&coords))
            .unwrap()
            .into();

        let ig = InputGeometry::new(&poly, Some(&line));
        let clip_env = OverlayUtil::clipping_envelope(OverlayOpCode::Intersection, &ig, None)
            .expect("intersection has a clipping envelope");

        let mut builder = EdgeNodingBuilder::new(None, None);
        builder.set_clip_envelope(clip_env);
        let edges = builder.build(&poly, Some(&line)).unwrap();
        assert!(builder.has_edges_for(0));
        assert!(builder.has_edges_for(1));

        let mut graph = OverlayGraph::with_capacity(edges.len());
        for e in edges {
            graph.add_edge(e).unwrap();
        }
        let mut labeller = OverlayLabeller::new(&mut graph, &ig);
        labeller.compute_labelling().unwrap();

        // The interior line edge (0,5)-(10,5) must be labelled Interior for A (0) and Line for B (1)
        let interior_line_edges = graph
            .edge_ids()
            .filter(|&id| {
                let lbl = graph.edge_label(id);
                lbl.is_line(1) && lbl.is_line_in_area(0)
            })
            .count();
        // Both symmetric half-edges share the label => 2 directed half-edges
        assert_eq!(interior_line_edges, 2);
    }

    #[test]
    fn curved_arc_noding_and_graph_construction() {
        let gf = GeometryFactory::new();
        let arc: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        let chord: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, -1.0),
                CoordinateXY::new(1.0, 2.0),
            ]))
            .unwrap()
            .into();

        let mut builder = EdgeNodingBuilder::new(None, None);
        let edges = builder.build(&arc, Some(&chord)).unwrap();
        assert_eq!(edges.len(), 4);
        assert_eq!(edges.iter().filter(|e| e.is_curved()).count(), 2);

        let mut graph = OverlayGraph::with_capacity(edges.len());
        for e in edges {
            graph.add_edge(e).unwrap();
        }
        // Central intersection node at (1, 1) has degree 4 and CCW-sorted star
        let center = graph
            .get_node_edge(&CoordinateXY::new(1.0, 1.0))
            .expect("node at (1, 1)");
        assert_eq!(graph.degree(center), 4);
        assert!(graph.is_edges_sorted(center).unwrap());

        let all_lines = OverlayUtil::to_lines(&graph, true, &gf).unwrap();
        assert_eq!(all_lines.num_geometries(), 8);
    }

    #[test]
    fn multithreaded_overlayng_graph_determinism() {
        let gf = GeometryFactory::new();
        let run = || -> String {
            let a = make_square(&gf, 0.0, 0.0, 10.0, 10.0);
            let b = make_square(&gf, 4.0, 4.0, 14.0, 14.0);
            let mut builder = EdgeNodingBuilder::new(None, None);
            let edges = builder.build(&a, Some(&b)).unwrap();
            let mut graph = OverlayGraph::with_capacity(edges.len());
            for e in edges {
                graph.add_edge(e).unwrap();
            }
            let ig = InputGeometry::new(&a, Some(&b));
            let mut labeller = OverlayLabeller::new(&mut graph, &ig);
            labeller.compute_labelling().unwrap();
            labeller.mark_result_area_edges(OverlayOpCode::Intersection);
            labeller.unmark_duplicate_edges_from_result_area();
            graph.to_string()
        };

        let baseline = run();
        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }
}
