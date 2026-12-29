//! Segment/arc noding, snapping, snap rounding, noding validation, and safe
//! arena-indexed `geomgraph` matching GEOS 3.15.1 for `geos-rs`.

#![forbid(unsafe_code)]

pub mod arc_noder;
pub mod arc_string;
pub mod geometry_noder;
pub mod geomgraph;
pub mod intersector;
pub mod mc_index_noder;
pub mod noders;
pub mod octant;
pub mod segment_node;
pub mod segment_string;
pub mod snap;
pub mod snapround;
pub mod validator;

pub use arc_noder::{
    compute_segment_nodes_via_paths, get_noded_substrings_via_paths, ArcIntersectionAdder,
    ArcIntersector, ArcNoder, NodablePathItem,
};
pub use arc_string::{ArcString, DirectionIndependentArcString, NodableArcString};
pub use geometry_noder::GeometryNoder;
pub use intersector::{
    FastSegmentSetIntersectionFinder, IntersectionAdder, IntersectionFinderAdder,
    MCIndexSegmentSetMutualIntersector, NodingIntersectionFinder, ReadOnlySegmentIntersector,
    ReadOnlySegmentIntersectorAdapter, SegmentIntersectionDetector, SegmentIntersector,
    SegmentSetMutualIntersector,
};
pub use mc_index_noder::MCIndexNoder;
pub use noders::{
    BoundaryChainNoder, IteratedNoder, Noder, ScaledNoder, SegmentExtractingNoder, SimpleNoder,
    SinglePassNoder, ValidatingNoder,
};
pub use octant::{Octant, SegmentPointComparator};
pub use segment_node::{SegmentNode, SegmentNodeList};
pub use segment_string::{
    BasicSegmentString, ContextData, NodablePath, NodableSegmentString, NodedSegmentString,
    OrientedCoordinateArray, PathString, SegmentString, SegmentStringUtil,
};
pub use snap::{SnappingIntersectionAdder, SnappingNoder, SnappingPointIndex};
pub use snapround::{
    HotPixel, HotPixelIndex, MCIndexPointSnapper, MCIndexSnapRounder,
    SnapRoundingIntersectionAdder, SnapRoundingNoder,
};
pub use validator::{FastNodingValidator, NodingValidator};

#[cfg(test)]
mod tests {
    use super::*;
    use crate::algorithm::LineIntersector;
    use crate::core::{
        BoundaryNodeRule, Coord, Coordinate, CoordinateSequence, CoordinateXY, Location,
        PrecisionModel,
    };
    use crate::geom::{Geometry, GeometryFactory, GeometryTypeId};
    use crate::noding::geomgraph::{
        Edge, EdgeId, EdgeNodingValidator, EdgeSetIntersector, GeometryGraph, Label, PlanarGraph,
        SimpleEdgeSetIntersector, SimpleMCSweepLineIntersector,
    };

    fn seg_xy(coords: &[(f64, f64)], tag: usize) -> NodedSegmentString {
        let pts: Vec<CoordinateXY> = coords
            .iter()
            .map(|&(x, y)| CoordinateXY::new(x, y))
            .collect();
        NodedSegmentString::from_sequence(
            CoordinateSequence::from_xy(&pts),
            false,
            false,
            ContextData::index(tag),
        )
    }

    fn seg_xyz(coords: &[(f64, f64, f64)], tag: usize) -> NodedSegmentString {
        let pts: Vec<Coordinate> = coords
            .iter()
            .map(|&(x, y, z)| Coordinate::new_xyz(x, y, z))
            .collect();
        NodedSegmentString::from_sequence(
            CoordinateSequence::from_xyz(&pts),
            true,
            false,
            ContextData::index(tag),
        )
    }

    fn assert_all_on_grid(seg_strings: &[NodedSegmentString], pm: &PrecisionModel) {
        for ss in seg_strings {
            for i in 0..ss.size() {
                let pt = ss.coordinate_xy(i);
                let mut rounded = pt;
                pm.make_precise_coord(&mut rounded);
                assert_eq!(
                    pt, rounded,
                    "coordinate {pt} is not on precision grid (expected {rounded})"
                );
            }
        }
    }

    #[test]
    fn crate_root_noding_pipeline_and_validators_parity() {
        // Crossing X + horizontal chord + touching T-junction
        let input = vec![
            seg_xy(&[(0.0, 0.0), (10.0, 10.0)], 1),
            seg_xy(&[(0.0, 10.0), (10.0, 0.0)], 2),
            seg_xy(&[(0.0, 5.0), (10.0, 5.0)], 3),
            seg_xy(&[(5.0, 5.0), (5.0, 12.0)], 4),
        ];

        // Unnoded input must fail both validators
        assert!(NodingValidator::new(&input).check_valid().is_err());
        assert!(FastNodingValidator::new(&input).check_valid().is_err());

        // 1. MCIndexNoder wrapped in ValidatingNoder
        let mut mc_noder = ValidatingNoder::new(MCIndexNoder::new());
        mc_noder.compute_nodes(input.clone()).unwrap();
        let mc_out = mc_noder.get_noded_substrings().unwrap();
        assert_eq!(mc_out.len(), 7);
        NodingValidator::new(&mc_out).check_valid().unwrap();
        FastNodingValidator::new(&mc_out).check_valid().unwrap();

        // 2. SimpleNoder produces identical segment count and valid noding
        let mut simple_noder = SimpleNoder::new();
        Noder::compute_nodes(&mut simple_noder, input.clone()).unwrap();
        let simple_out = Noder::get_noded_substrings(&mut simple_noder).unwrap();
        assert_eq!(simple_out.len(), mc_out.len());
        NodingValidator::new(&simple_out).check_valid().unwrap();

        // 3. IteratedNoder converges and validates
        let mut iter_noder = IteratedNoder::floating();
        iter_noder.compute_nodes(input.clone()).unwrap();
        let iter_out = iter_noder.get_noded_substrings().unwrap();
        assert_eq!(iter_out.len(), mc_out.len());
        FastNodingValidator::new(&iter_out).check_valid().unwrap();

        // 4. SegmentExtractingNoder splits a 4-vertex polyline into 3 single segments
        let mut extractor = SegmentExtractingNoder::new();
        extractor
            .compute_nodes(vec![seg_xy(
                &[(0.0, 0.0), (1.0, 0.0), (2.0, 1.0), (3.0, 0.0)],
                9,
            )])
            .unwrap();
        let extracted = extractor.get_noded_substrings().unwrap();
        assert_eq!(extracted.len(), 3);
        assert!(extracted.iter().all(|s| s.size() == 2));

        // 5. BoundaryChainNoder cancels shared edge between two adjacent squares:
        // sq1 splits into 2 chains around (1,0)-(1,1) (3 outer segments), sq2 yields 1 chain (3 outer segments)
        let sq1 = seg_xy(
            &[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)],
            10,
        );
        let sq2 = seg_xy(
            &[(1.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0), (1.0, 0.0)],
            20,
        );
        let mut bc = BoundaryChainNoder::new();
        bc.compute_nodes(vec![sq1, sq2]).unwrap();
        let chains = bc.get_noded_substrings().unwrap();
        assert_eq!(chains.len(), 3);
        let total_outer_segs: usize = chains.iter().map(|c| c.size() - 1).sum();
        assert_eq!(total_outer_segs, 6);
        FastNodingValidator::new(&chains).check_valid().unwrap();

        // 6. FastSegmentSetIntersectionFinder detects intersection against base set
        let base: Vec<BasicSegmentString> = mc_out
            .iter()
            .map(|ss| BasicSegmentString::new(ss.coordinates().clone(), ContextData::None))
            .collect();
        let finder = FastSegmentSetIntersectionFinder::new(&base);
        let probe_hit = vec![BasicSegmentString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.5, 0.0),
                CoordinateXY::new(2.5, 10.0),
            ]),
            ContextData::None,
        )];
        let probe_miss = vec![BasicSegmentString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(20.0, 0.0),
                CoordinateXY::new(20.0, 10.0),
            ]),
            ContextData::None,
        )];
        assert!(finder.intersects(&probe_hit));
        assert!(!finder.intersects(&probe_miss));
    }

    #[test]
    fn snap_rounding_noder_hot_pixel_topology_preservation_and_precision_grid() {
        // Classic snap-rounding stress case:
        // A long shallow segment passes within 0.05 of an off-grid vertex near (5, 5),
        // plus two shallow crossing diagonals whose intersection falls between integer
        // grid points. Rounding endpoints naively without snap rounding can cross the
        // vertex onto the wrong side; SnapRoundingNoder must snap the segment into the
        // hot pixel and produce a fully valid, grid-aligned noded arrangement.
        let pm = PrecisionModel::fixed(1.0);
        let input = vec![
            seg_xyz(&[(0.1, 0.1, 10.0), (10.2, 9.9, 20.0)], 1),
            seg_xyz(&[(0.0, 10.1, 30.0), (10.1, 0.2, 40.0)], 2),
            seg_xyz(&[(4.9, 5.2, 50.0), (5.0, 12.0, 60.0)], 3),
            seg_xyz(&[(0.2, 5.05, 70.0), (10.1, 4.95, 80.0)], 4),
        ];

        let mut sr = SnapRoundingNoder::new(pm);
        sr.compute_nodes(input).unwrap();
        let noded = sr.get_noded_substrings().unwrap();

        assert!(!noded.is_empty());
        assert_all_on_grid(&noded, &pm);
        NodingValidator::new(&noded).check_valid().unwrap();
        FastNodingValidator::new(&noded).check_valid().unwrap();

        // Central hot pixel (5, 5) must be a shared node in the output
        let center = CoordinateXY::new(5.0, 5.0);
        let touching_center = noded
            .iter()
            .filter(|ss| ss.coordinate_xy(0) == center || ss.coordinate_xy(ss.size() - 1) == center)
            .count();
        assert!(
            touching_center >= 4,
            "expected >=4 noded substrings incident to hot pixel (5, 5), got {touching_center}"
        );

        // Verify HotPixel & HotPixelIndex directly at scale 10.0
        let pm10 = PrecisionModel::fixed(10.0);
        let hp = HotPixel::new(CoordinateXY::new(1.23, 4.56), 10.0).unwrap();
        assert_eq!(hp.coordinate().to_xy(), CoordinateXY::new(1.23, 4.56));
        assert!(hp.intersects(&CoordinateXY::new(1.0, 4.6), &CoordinateXY::new(2.0, 4.6)));
        assert!(!hp.intersects(&CoordinateXY::new(1.0, 5.0), &CoordinateXY::new(2.0, 5.0)));

        let mut hp_index = HotPixelIndex::new(pm10);
        let idx_a = hp_index.add_coord(CoordinateXY::new(1.23, 4.56)).unwrap();
        let idx_b = hp_index.add_coord(CoordinateXY::new(1.24, 4.55)).unwrap();
        assert_eq!(idx_a, idx_b);
        assert_eq!(hp_index.len(), 1);
        assert!(hp_index.get(idx_a).unwrap().is_node());
    }

    #[test]
    fn mc_index_snap_rounder_with_scaled_noder_and_snapping_noder_comparison() {
        // Test ScaledNoder wrapping MCIndexSnapRounder at scale 100.0
        let input = vec![
            seg_xy(&[(0.0, 0.0), (1.0, 1.0)], 1),
            seg_xy(&[(0.0, 1.0), (1.0, 0.0)], 2),
            seg_xy(&[(0.0, 0.3333), (1.0, 0.6667)], 3),
            seg_xy(&[(0.3333, 0.0), (0.6667, 1.0)], 4),
        ];

        let pm_int = PrecisionModel::fixed(1.0);
        let mut scaled_mc = ScaledNoder::new(MCIndexSnapRounder::new(pm_int), 100.0);
        scaled_mc.compute_nodes(input.clone()).unwrap();
        let scaled_out = scaled_mc.get_noded_substrings().unwrap();
        assert!(!scaled_out.is_empty());
        NodingValidator::new(&scaled_out).check_valid().unwrap();
        FastNodingValidator::new(&scaled_out).check_valid().unwrap();

        // Same input through SnapRoundingNoder at fixed scale 100.0
        let pm100 = PrecisionModel::fixed(100.0);
        let mut sr100 = SnapRoundingNoder::new(pm100);
        sr100.compute_nodes(input.clone()).unwrap();
        let sr_out = sr100.get_noded_substrings().unwrap();
        assert_all_on_grid(&sr_out, &pm100);
        NodingValidator::new(&sr_out).check_valid().unwrap();
        FastNodingValidator::new(&sr_out).check_valid().unwrap();

        // Same input through tolerance-based SnappingNoder
        let mut snap_noder = SnappingNoder::new(0.01);
        snap_noder.compute_nodes(input).unwrap();
        let snap_out = snap_noder.get_noded_substrings().unwrap();
        assert!(!snap_out.is_empty());
        NodingValidator::new(&snap_out).check_valid().unwrap();
        FastNodingValidator::new(&snap_out).check_valid().unwrap();

        // Invalid scale (0.0 or negative) must fail cleanly without panicking
        assert!(HotPixel::new(CoordinateXY::new(0.0, 0.0), 0.0).is_err());
        assert!(HotPixel::new(CoordinateXY::new(0.0, 0.0), -5.0).is_err());
    }

    #[test]
    fn geometry_noder_linear_curved_and_geomgraph_integration() {
        let gf = GeometryFactory::new();

        // Two crossing circular arcs + a linear chord through GeometryNoder
        let arc1: Geometry = gf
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
        let curved_noded = GeometryNoder::node_pair(&arc1, &chord).unwrap();
        assert!(matches!(
            curved_noded.geometry_type_id(),
            GeometryTypeId::MultiCurve | GeometryTypeId::GeometryCollection
        ));
        assert!(curved_noded.num_geometries() >= 4);

        // Linear GeometryNoder -> GeometryGraph + PlanarGraph + SweepLine parity
        let l1: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
            ]))
            .unwrap()
            .into();
        let l2: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap()
            .into();
        let noded_lines = GeometryNoder::node_pair(&l1, &l2).unwrap();
        assert_eq!(noded_lines.num_geometries(), 4);

        // Verify noded_lines edges pass geomgraph::EdgeNodingValidator and have
        // zero proper interior self-intersections in GeometryGraph
        let mut gg = GeometryGraph::with_boundary_node_rule(
            0,
            Some(noded_lines.as_ref()),
            BoundaryNodeRule::Mod2,
        )
        .unwrap();
        let mut li = LineIntersector::new();
        let si = gg.compute_self_nodes(&mut li, true, None);
        assert!(!si.has_proper_interior_intersection());

        // Compare SimpleMCSweepLineIntersector vs SimpleEdgeSetIntersector on raw crossing edges
        let make_edges = || {
            vec![
                Edge::from_sequence(
                    CoordinateSequence::from_xy(&[
                        CoordinateXY::new(0.0, 0.0),
                        CoordinateXY::new(10.0, 10.0),
                    ]),
                    Label::with_geom_on(0, Location::Interior),
                ),
                Edge::from_sequence(
                    CoordinateSequence::from_xy(&[
                        CoordinateXY::new(0.0, 10.0),
                        CoordinateXY::new(10.0, 0.0),
                    ]),
                    Label::with_geom_on(0, Location::Interior),
                ),
            ]
        };

        let mut edges_mc = make_edges();
        let mut edges_simple = make_edges();
        assert!(EdgeNodingValidator::check_valid_edges(&edges_mc).is_err());

        let edge_ids = [EdgeId(0), EdgeId(1)];
        let mut li_mc = LineIntersector::new();
        let mut si_mc = geomgraph::SegmentIntersector::new(&mut li_mc, true, true);
        SimpleMCSweepLineIntersector::new().compute_intersections_self(
            &mut edges_mc,
            &edge_ids,
            &mut si_mc,
            true,
        );

        let mut li_simple = LineIntersector::new();
        let mut si_simple = geomgraph::SegmentIntersector::new(&mut li_simple, true, true);
        SimpleEdgeSetIntersector::new().compute_intersections_self(
            &mut edges_simple,
            &edge_ids,
            &mut si_simple,
            true,
        );

        assert!(si_mc.has_proper_interior_intersection());
        assert_eq!(
            si_mc.has_proper_interior_intersection(),
            si_simple.has_proper_interior_intersection()
        );
        assert_eq!(
            edges_mc[0].edge_intersection_list().sorted_view().len(),
            edges_simple[0].edge_intersection_list().sorted_view().len()
        );

        // Split the intersected edges and validate in a fresh PlanarGraph
        let mut split_edges = Vec::new();
        for e in &mut edges_mc {
            e.add_split_edges(&mut split_edges);
        }
        assert_eq!(split_edges.len(), 4);
        EdgeNodingValidator::check_valid_edges(&split_edges).unwrap();

        let mut pg = PlanarGraph::with_directed_edges();
        pg.add_edges(split_edges).unwrap();
        assert_eq!(pg.node_map().len(), 5);
        assert!(pg.find_node(&CoordinateXY::new(5.0, 5.0)).is_some());
    }

    #[test]
    fn multithreaded_noding_and_snap_rounding_determinism() {
        let make_grid_and_diagonals = || -> Vec<NodedSegmentString> {
            let mut segs = Vec::new();
            for i in 0..8 {
                let v = i as f64 * 2.5 + 0.13;
                segs.push(seg_xy(&[(0.0, v), (20.0, v + 0.07)], i));
                segs.push(seg_xy(&[(v, 0.0), (v - 0.09, 20.0)], 100 + i));
            }
            segs.push(seg_xy(&[(0.0, 0.0), (20.0, 20.0)], 200));
            segs.push(seg_xy(&[(0.0, 20.0), (20.0, 0.0)], 201));
            segs
        };

        type PolylineSet = Vec<Vec<CoordinateXY>>;

        let run_all = || -> (PolylineSet, PolylineSet, PolylineSet) {
            let base = make_grid_and_diagonals();

            let mut mc = MCIndexNoder::new();
            mc.compute_nodes(base.clone()).unwrap();
            let mc_out = Noder::get_noded_substrings(&mut mc).unwrap();
            FastNodingValidator::new(&mc_out).check_valid().unwrap();

            let mut snap = SnappingNoder::new(0.05);
            snap.compute_nodes(base.clone()).unwrap();
            let snap_out = snap.get_noded_substrings().unwrap();
            FastNodingValidator::new(&snap_out).check_valid().unwrap();

            let mut sr = SnapRoundingNoder::new(PrecisionModel::fixed(10.0));
            sr.compute_nodes(base).unwrap();
            let sr_out = sr.get_noded_substrings().unwrap();
            FastNodingValidator::new(&sr_out).check_valid().unwrap();

            let extract = |v: &[NodedSegmentString]| -> Vec<Vec<CoordinateXY>> {
                v.iter().map(|s| s.coordinates().to_vec_xy()).collect()
            };
            (extract(&mc_out), extract(&snap_out), extract(&sr_out))
        };

        let baseline = run_all();
        assert!(!baseline.0.is_empty());
        assert!(!baseline.1.is_empty());
        assert!(!baseline.2.is_empty());

        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run_all)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }
}
