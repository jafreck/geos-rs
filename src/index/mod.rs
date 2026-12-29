//! Safe arena-indexed spatial indexing structures matching GEOS 3.15.1
//! (`STRtree`, `SimpleSTRtree`, `TemplateSTRtree`, `SIRtree`, `MonotoneChain`,
//! `SortedPackedIntervalRTree`, `KdTree`, `Quadtree`, `Bintree`,
//! `SweepLineIndex`, and `VertexSequencePackedRtree`) for `geos-rs`.

#![forbid(unsafe_code)]

pub mod bintree;
pub mod chain;
pub mod intervalrtree;
pub mod kdtree;
pub mod quadtree;
pub mod spatial_index;
pub mod strtree;
pub mod sweepline;
pub mod vertex_rtree;

pub use bintree::Bintree;
pub use chain::{
    FnOverlapAction, FnOverlapSegmentsAction, FnSelectAction, FnSelectSegmentAction, MonotoneChain,
    MonotoneChainBuilder, MonotoneChainOverlapAction, MonotoneChainSelectAction, MonotoneChainSpan,
};
pub use intervalrtree::{
    IntervalRTreeBranchNode, IntervalRTreeLeafNode, IntervalRTreeNodeRef, SortedPackedIntervalRTree,
};
pub use kdtree::{FnKdNodeVisitor, KdNode, KdNodeId, KdNodeVisitor, KdTree};
pub use quadtree::{IntervalSize, Quadtree};
pub use spatial_index::{FnItemVisitor, ItemVisitor, SpatialIndex};
pub use strtree::{
    AbstractNode, AbstractSTRtree, BoundableId, BoundablePair, BoundsTraits, EnvelopeItemDistance,
    EnvelopeTraits, EnvelopeUtil, FnItemDistance, FnTryItemDistance, GeometryItemDistance,
    HasBounds, IntervalTraits, ItemBoundable, ItemDistance, ItemId, ItemsTree, ItemsTreeRef,
    PairBoundable, SIRtree, STRtree, SimplePairNode, SimpleSTRNodeId, SimpleSTRdistance,
    SimpleSTRnode, SimpleSTRpair, SimpleSTRtree, StrBounds, TemplatePairNode, TemplateSTRNode,
    TemplateSTRNodeBody, TemplateSTRNodePair, TemplateSTRtree, TemplateSTRtreeDistance,
    TemplateSTRtreeItems, TryItemDistance,
};
pub use sweepline::{
    FnSweepLineOverlapAction, SweepLineEvent, SweepLineEventType, SweepLineIndex,
    SweepLineInterval, SweepLineOverlapAction,
};
pub use vertex_rtree::VertexSequencePackedRtree;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{Coordinate, CoordinateSequence, CoordinateXY, Envelope};
    use crate::geom::{Geometry, GeometryFactory};

    /// Deterministic LCG generating 5,000 spread-out 2D envelopes in `[0, 1000]^2`.
    fn generate_envelopes(count: usize, seed_init: u64) -> Vec<Envelope> {
        let mut seed = seed_init;
        let mut envs = Vec::with_capacity(count);
        for _ in 0..count {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            let x = ((seed >> 33) % 10_000) as f64 * 0.1;
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            let y = ((seed >> 33) % 10_000) as f64 * 0.1;
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            let w = ((seed >> 33) % 40) as f64 * 0.1;
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            let h = ((seed >> 33) % 40) as f64 * 0.1;
            envs.push(Envelope::from_xy(x, x + w, y, y + h));
        }
        envs
    }

    #[test]
    fn all_wired_spatial_indexes_smoke_and_parity() {
        // 2D indexes: STRtree, SimpleSTRtree, TemplateSTRtree, Quadtree, KdTree
        let envs = generate_envelopes(250, 0x1234_5678_9abc_def0);
        let mut str_tree = STRtree::with_capacity(8).unwrap();
        let mut simple_tree = SimpleSTRtree::with_capacity(8).unwrap();
        let mut tmpl_tree = TemplateSTRtree::<usize>::with_capacities(8, envs.len()).unwrap();
        let mut quad_tree = Quadtree::new();
        let mut kd_tree = KdTree::new();

        for (i, e) in envs.iter().enumerate() {
            str_tree.insert(e, i);
            simple_tree.insert(e, i);
            tmpl_tree.insert(e, i);
            quad_tree.insert(e, i);
            kd_tree.insert(Coordinate::new(e.min_x(), e.min_y()), i);
        }

        let query_env = Envelope::from_xy(200.0, 450.0, 300.0, 550.0);
        let mut expected_2d: Vec<usize> = envs
            .iter()
            .enumerate()
            .filter(|(_, e)| e.intersects(&query_env))
            .map(|(i, _)| i)
            .collect();
        expected_2d.sort_unstable();

        let mut r_str: Vec<usize> = str_tree
            .query_to_vec(&query_env)
            .into_iter()
            .copied()
            .collect();
        let mut r_simple: Vec<usize> = simple_tree
            .query_to_vec(&query_env)
            .into_iter()
            .copied()
            .collect();
        let mut r_tmpl: Vec<usize> = tmpl_tree
            .query_to_vec(&query_env)
            .into_iter()
            .copied()
            .collect();
        r_str.sort_unstable();
        r_simple.sort_unstable();
        r_tmpl.sort_unstable();
        assert_eq!(r_str, expected_2d);
        assert_eq!(r_simple, expected_2d);
        assert_eq!(r_tmpl, expected_2d);

        // Quadtree is a primary filter: every exact hit must be returned.
        let mut r_quad: Vec<usize> = quad_tree
            .query_to_vec(&query_env)
            .into_iter()
            .copied()
            .filter(|&i| envs[i].intersects(&query_env))
            .collect();
        r_quad.sort_unstable();
        assert_eq!(r_quad, expected_2d);

        // KdTree range query matches exact lower-left points inside query_env.
        let mut kd_nodes = Vec::new();
        kd_tree.query(&query_env, &mut kd_nodes);
        let kd_total_count: usize = kd_nodes.iter().map(|node| node.count()).sum();
        let expected_kd_count = envs
            .iter()
            .filter(|e| query_env.contains_xy(e.min_x(), e.min_y()))
            .count();
        assert_eq!(kd_total_count, expected_kd_count);
        for node in &kd_nodes {
            assert!(query_env.contains_xy(node.x(), node.y()));
        }

        // 1D indexes: SIRtree, SortedPackedIntervalRTree, Bintree, SweepLineIndex
        let mut sir = SIRtree::with_capacity(6).unwrap();
        let mut interval_rtree = SortedPackedIntervalRTree::new();
        let mut bintree = Bintree::new();
        let mut sweep = SweepLineIndex::new();
        for (i, e) in envs.iter().enumerate() {
            sir.insert(e.min_x(), e.max_x(), i);
            interval_rtree.insert(e.min_x(), e.max_x(), i).unwrap();
            bintree.insert(&bintree::Interval::new(e.min_x(), e.max_x()), i);
            sweep.add(SweepLineInterval::new(e.min_x(), e.max_x(), i));
        }

        let mut expected_1d: Vec<usize> = envs
            .iter()
            .enumerate()
            .filter(|(_, e)| !(e.min_x() > 450.0 || e.max_x() < 200.0))
            .map(|(i, _)| i)
            .collect();
        expected_1d.sort_unstable();

        let mut r_sir: Vec<usize> = sir
            .query_to_vec(200.0, 450.0)
            .into_iter()
            .copied()
            .collect();
        r_sir.sort_unstable();
        assert_eq!(r_sir, expected_1d);

        let mut r_irt = Vec::new();
        interval_rtree.query_with(200.0, 450.0, |&i| r_irt.push(i));
        r_irt.sort_unstable();
        assert_eq!(r_irt, expected_1d);

        let mut r_bin: Vec<usize> = bintree
            .query_to_vec(&bintree::Interval::new(200.0, 450.0))
            .into_iter()
            .copied()
            .filter(|&i| !(envs[i].min_x() > 450.0 || envs[i].max_x() < 200.0))
            .collect();
        r_bin.sort_unstable();
        assert_eq!(r_bin, expected_1d);

        let mut sweep_pairs = 0usize;
        sweep.compute_overlaps_with(|_, _| sweep_pairs += 1);
        assert!(sweep_pairs > 0);

        // MonotoneChain + VertexSequencePackedRtree over a closed polygon ring
        let ring = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(10.0, 10.0),
            CoordinateXY::new(0.0, 10.0),
            CoordinateXY::new(0.0, 0.0),
        ]);
        let chains = MonotoneChainBuilder::get_chains(&ring, ());
        assert_eq!(chains.len(), 3);
        let mut selected = Vec::new();
        let probe = Envelope::from_xy(9.0, 11.0, 4.0, 6.0);
        for mc in &chains {
            if mc.envelope().intersects(&probe) {
                mc.select(
                    &probe,
                    &mut FnSelectAction::new(|_: &MonotoneChain<'_>, start: usize| {
                        selected.push(start);
                    }),
                );
            }
        }
        assert!(selected.contains(&1));

        let vrtree = VertexSequencePackedRtree::new(&ring);
        let mut vhits = Vec::new();
        vrtree.query(&Envelope::from_xy(9.0, 11.0, 9.0, 11.0), &mut vhits);
        assert_eq!(vhits, vec![2]);
    }

    #[test]
    fn strtree_5000_item_scaling_removal_and_nearest_neighbor() {
        const N: usize = 5_000;
        let envs = generate_envelopes(N, 0x0ddc_0ffe_e123_4567);

        let mut str_tree = STRtree::with_capacity(10).unwrap();
        let mut simple_tree = SimpleSTRtree::with_capacity(10).unwrap();
        let mut tmpl_tree = TemplateSTRtree::<usize>::with_capacities(10, N).unwrap();

        for (i, e) in envs.iter().enumerate() {
            str_tree.insert(e, i);
            simple_tree.insert(e, i);
            tmpl_tree.insert(e, i);
        }

        str_tree.build();
        simple_tree.build();
        tmpl_tree.build();

        assert_eq!(str_tree.len(), N);
        assert_eq!(simple_tree.len(), N);
        assert_eq!(tmpl_tree.len(), N);
        assert_eq!(simple_tree.num_leaf_nodes(), N);
        assert_eq!(tmpl_tree.num_leaf_nodes(), N);

        // Pre-removal range query parity across all 3 trees vs brute force
        let query_windows = [
            Envelope::from_xy(0.0, 50.0, 0.0, 50.0),
            Envelope::from_xy(240.0, 290.0, 510.0, 560.0),
            Envelope::from_xy(450.0, 550.0, 450.0, 550.0),
            Envelope::from_xy(960.0, 1020.0, 960.0, 1020.0),
            Envelope::from_xy(-25.0, -5.0, -25.0, -5.0),
        ];
        for q in &query_windows {
            let mut expected: Vec<usize> = envs
                .iter()
                .enumerate()
                .filter(|(_, e)| e.intersects(q))
                .map(|(i, _)| i)
                .collect();
            expected.sort_unstable();

            let mut r1: Vec<usize> = str_tree.query_to_vec(q).into_iter().copied().collect();
            let mut r2: Vec<usize> = simple_tree.query_to_vec(q).into_iter().copied().collect();
            let mut r3: Vec<usize> = tmpl_tree.query_to_vec(q).into_iter().copied().collect();
            r1.sort_unstable();
            r2.sort_unstable();
            r3.sort_unstable();
            assert_eq!(r1, expected);
            assert_eq!(r2, expected);
            assert_eq!(r3, expected);
        }

        // Remove items from both a contiguous spatial region (emptying entire
        // leaf/branch nodes) and a strided subset across the full domain.
        let mut removed = vec![false; N];
        let hole_region = Envelope::from_xy(400.0, 600.0, 400.0, 600.0);
        for (i, e) in envs.iter().enumerate() {
            if e.intersects(&hole_region) || i % 7 == 0 {
                removed[i] = true;
            }
        }

        let mut removed_count = 0usize;
        for (i, &is_removed) in removed.iter().enumerate() {
            if is_removed {
                assert!(str_tree.remove(&envs[i], &i));
                assert!(simple_tree.remove(&envs[i], &i));
                assert!(tmpl_tree.remove(&envs[i], &i));
                removed_count += 1;
            }
        }
        assert!(removed_count > 800, "expected substantial removals");

        // Duplicate removals and non-existent item removals must return false.
        let sample_removed = removed.iter().position(|&r| r).unwrap();
        assert!(!str_tree.remove(&envs[sample_removed], &sample_removed));
        assert!(!simple_tree.remove(&envs[sample_removed], &sample_removed));
        assert!(!tmpl_tree.remove(&envs[sample_removed], &sample_removed));
        assert!(!str_tree.remove(&Envelope::from_xy(0.0, 10.0, 0.0, 10.0), &usize::MAX));
        assert!(!simple_tree.remove(&Envelope::from_xy(0.0, 10.0, 0.0, 10.0), &usize::MAX));
        assert!(!tmpl_tree.remove(&Envelope::from_xy(0.0, 10.0, 0.0, 10.0), &usize::MAX));

        let expected_remaining = N - removed_count;
        assert_eq!(str_tree.len(), expected_remaining);
        assert_eq!(simple_tree.len(), expected_remaining);
        assert_eq!(tmpl_tree.len(), expected_remaining);

        // Verify remaining items via iterate / items() match expected surviving set.
        let expected_ids: Vec<usize> = (0..N).filter(|&i| !removed[i]).collect();
        let mut rem_str = Vec::with_capacity(expected_remaining);
        str_tree.iterate_with(|&i| rem_str.push(i));
        rem_str.sort_unstable();
        let mut rem_simple = Vec::with_capacity(expected_remaining);
        simple_tree.iterate_with(|&i| rem_simple.push(i));
        rem_simple.sort_unstable();
        let mut rem_tmpl: Vec<usize> = tmpl_tree.items().copied().collect();
        rem_tmpl.sort_unstable();
        assert_eq!(rem_str, expected_ids);
        assert_eq!(rem_simple, expected_ids);
        assert_eq!(rem_tmpl, expected_ids);

        // Post-removal range queries (including inside the hollowed-out region)
        for q in &query_windows {
            let mut expected: Vec<usize> = expected_ids
                .iter()
                .copied()
                .filter(|&i| envs[i].intersects(q))
                .collect();
            expected.sort_unstable();

            let mut r1: Vec<usize> = str_tree.query_to_vec(q).into_iter().copied().collect();
            let mut r2: Vec<usize> = simple_tree.query_to_vec(q).into_iter().copied().collect();
            let mut r3: Vec<usize> = tmpl_tree.query_to_vec(q).into_iter().copied().collect();
            r1.sort_unstable();
            r2.sort_unstable();
            r3.sort_unstable();
            assert_eq!(r1, expected);
            assert_eq!(r2, expected);
            assert_eq!(r3, expected);
        }

        // Post-removal single-item nearest-neighbor queries across 25 probe points
        // (including deep inside the emptied [400..600]^2 hole and far outside).
        let probe_coords = [
            (0.0, 0.0),
            (500.0, 500.0),
            (499.5, 500.5),
            (405.0, 595.0),
            (595.0, 405.0),
            (123.4, 876.5),
            (876.5, 123.4),
            (999.9, 999.9),
            (-50.0, -50.0),
            (1050.0, 500.0),
            (250.25, 250.75),
            (750.75, 750.25),
            (333.3, 666.6),
            (666.6, 333.3),
            (10.5, 990.5),
            (990.5, 10.5),
            (400.0, 400.0),
            (600.0, 600.0),
            (500.0, 0.0),
            (0.0, 500.0),
            (1000.0, 0.0),
            (0.0, 1000.0),
            (175.0, 825.0),
            (825.0, 175.0),
            (512.0, 488.0),
        ];

        for &(qx, qy) in &probe_coords {
            let q_env = Envelope::from_coord(&CoordinateXY::new(qx, qy));
            let mut dist = FnItemDistance::new(|&a: &usize, &b: &usize| {
                let ea = if a == usize::MAX { &q_env } else { &envs[a] };
                let eb = if b == usize::MAX { &q_env } else { &envs[b] };
                ea.distance(eb)
            });

            let n1 = *str_tree
                .nearest_neighbour_item(&q_env, &usize::MAX, &mut dist)
                .unwrap();
            let n2 = *simple_tree
                .nearest_neighbour_item(&q_env, &usize::MAX, &mut dist)
                .unwrap();
            let n3 = *tmpl_tree
                .nearest_neighbour_item(&q_env, &usize::MAX, &mut dist)
                .unwrap();

            assert!(!removed[n1], "STRtree returned removed item {n1}");
            assert!(!removed[n2], "SimpleSTRtree returned removed item {n2}");
            assert!(!removed[n3], "TemplateSTRtree returned removed item {n3}");

            let brute_min = expected_ids
                .iter()
                .map(|&i| envs[i].distance(&q_env))
                .fold(f64::INFINITY, f64::min);

            assert!((envs[n1].distance(&q_env) - brute_min).abs() < 1e-12);
            assert!((envs[n2].distance(&q_env) - brute_min).abs() < 1e-12);
            assert!((envs[n3].distance(&q_env) - brute_min).abs() < 1e-12);
        }

        // Two-tree nearest neighbor & is_within_distance against a cluster placed
        // strictly inside the emptied [400..600]^2 hole.
        let mut probe_envs = Vec::new();
        let mut other_str = STRtree::with_capacity(4).unwrap();
        let mut other_simple = SimpleSTRtree::with_capacity(4).unwrap();
        let mut other_tmpl = TemplateSTRtree::<usize>::with_capacity(4).unwrap();
        for k in 0..20usize {
            let x = 480.0 + (k % 5) as f64 * 10.0;
            let y = 480.0 + (k / 5) as f64 * 10.0;
            let e = Envelope::from_xy(x, x + 2.0, y, y + 2.0);
            let idx = N + k;
            other_str.insert(&e, idx);
            other_simple.insert(&e, idx);
            other_tmpl.insert(&e, idx);
            probe_envs.push(e);
        }

        let mut two_tree_dist = FnItemDistance::new(|&a: &usize, &b: &usize| {
            let ea = if a >= N { &probe_envs[a - N] } else { &envs[a] };
            let eb = if b >= N { &probe_envs[b - N] } else { &envs[b] };
            ea.distance(eb)
        });

        let (a1, b1) = str_tree
            .nearest_neighbour_tree(&mut other_str, &mut two_tree_dist)
            .unwrap();
        let (a2, b2) = simple_tree
            .nearest_neighbour_tree(&mut other_simple, &mut two_tree_dist)
            .unwrap();
        let (a3, b3) = tmpl_tree
            .nearest_neighbour_tree(&mut other_tmpl, &mut two_tree_dist)
            .unwrap();

        assert!(!removed[*a1]);
        assert!(!removed[*a2]);
        assert!(!removed[*a3]);

        let d1 = envs[*a1].distance(&probe_envs[*b1 - N]);
        let d2 = envs[*a2].distance(&probe_envs[*b2 - N]);
        let d3 = envs[*a3].distance(&probe_envs[*b3 - N]);
        let mut brute_two_tree = f64::INFINITY;
        for &i in &expected_ids {
            for pe in &probe_envs {
                brute_two_tree = brute_two_tree.min(envs[i].distance(pe));
            }
        }
        assert!((d1 - brute_two_tree).abs() < 1e-12);
        assert!((d2 - brute_two_tree).abs() < 1e-12);
        assert!((d3 - brute_two_tree).abs() < 1e-12);

        assert!(str_tree.is_within_distance(
            &mut other_str,
            &mut two_tree_dist,
            brute_two_tree + 1e-6
        ));
        assert!(simple_tree.is_within_distance(
            &mut other_simple,
            &mut two_tree_dist,
            brute_two_tree + 1e-6
        ));
        assert!(tmpl_tree.is_within_distance(
            &mut other_tmpl,
            &mut two_tree_dist,
            brute_two_tree + 1e-6
        ));

        assert!(!str_tree.is_within_distance(
            &mut other_str,
            &mut two_tree_dist,
            brute_two_tree - 1e-3
        ));
        assert!(!simple_tree.is_within_distance(
            &mut other_simple,
            &mut two_tree_dist,
            brute_two_tree - 1e-3
        ));
        assert!(!tmpl_tree.is_within_distance(
            &mut other_tmpl,
            &mut two_tree_dist,
            brute_two_tree - 1e-3
        ));
    }

    #[test]
    fn strtree_5000_item_geometry_nearest_neighbor_and_capacity_variants() {
        const N: usize = 5_000;
        let gf = GeometryFactory::new();
        let mut seed: u64 = 0x517c_c1b7_2722_0a95;
        let mut geoms: Vec<Geometry> = Vec::with_capacity(N);
        for i in 0..N {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            let x = ((seed >> 33) % 10_000) as f64 * 0.1;
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            let y = ((seed >> 33) % 10_000) as f64 * 0.1;
            let geom: Geometry = match i % 3 {
                0 => gf.create_point_xy(CoordinateXY::new(x, y)).into(),
                1 => gf
                    .create_line_string(CoordinateSequence::from_xy(&[
                        CoordinateXY::new(x, y),
                        CoordinateXY::new(x + 1.5, y + 0.75),
                    ]))
                    .unwrap()
                    .into(),
                _ => {
                    let ring = gf
                        .create_linear_ring(CoordinateSequence::from_xy(&[
                            CoordinateXY::new(x, y),
                            CoordinateXY::new(x + 1.0, y),
                            CoordinateXY::new(x + 1.0, y + 1.0),
                            CoordinateXY::new(x, y + 1.0),
                            CoordinateXY::new(x, y),
                        ]))
                        .unwrap();
                    gf.create_polygon_shell(ring).unwrap().into()
                }
            };
            geoms.push(geom);
        }

        let target: Geometry = gf.create_point_xy(CoordinateXY::new(500.25, 500.75)).into();
        let gdist = GeometryItemDistance::new();

        // Compute exact top-5 nearest distances by brute force.
        let mut all_dists: Vec<(usize, f64)> = geoms
            .iter()
            .enumerate()
            .map(|(i, g)| (i, gdist.geometry_distance(g, &target)))
            .collect();
        all_dists.sort_by(|a, b| a.1.total_cmp(&b.1));

        for &cap in &[2usize, 4, 10, 32] {
            let mut tree = STRtree::<usize>::with_capacity(cap).unwrap();
            for (i, g) in geoms.iter().enumerate() {
                tree.insert(g.envelope_internal(), i);
            }
            tree.build();

            let mut idx_dist = FnItemDistance::new(|&a: &usize, &b: &usize| {
                let ga = if a == usize::MAX { &target } else { &geoms[a] };
                let gb = if b == usize::MAX { &target } else { &geoms[b] };
                gdist.geometry_distance(ga, gb)
            });

            // Iteratively find and remove the 5 closest geometries.
            for (rank, &(_, expected_dist)) in all_dists.iter().enumerate().take(5) {
                let nearest = *tree
                    .nearest_neighbour_item(target.envelope_internal(), &usize::MAX, &mut idx_dist)
                    .unwrap();
                let got_d = gdist.geometry_distance(&geoms[nearest], &target);
                assert!(
                    (got_d - expected_dist).abs() < 1e-12,
                    "cap={cap} rank={rank}: got_d={got_d}, expected={expected_dist}"
                );
                assert!(tree.remove(geoms[nearest].envelope_internal(), &nearest));
            }
            assert_eq!(tree.len(), N - 5);
        }
    }

    #[test]
    fn strtree_5000_item_concurrent_shared_queries_deterministic() {
        const N: usize = 5_000;
        let envs = generate_envelopes(N, 0x9e37_79b9_7f4a_7c15);

        let mut str_tree = STRtree::with_capacity(10).unwrap();
        let mut tmpl_tree = TemplateSTRtree::<usize>::with_capacities(10, N).unwrap();
        for (i, e) in envs.iter().enumerate() {
            str_tree.insert(e, i);
            tmpl_tree.insert(e, i);
        }
        str_tree.build();
        tmpl_tree.build();

        // Remove 500 items before sharing across threads.
        for (i, e) in envs.iter().enumerate().step_by(10) {
            assert!(str_tree.remove(e, &i));
            assert!(tmpl_tree.remove(e, &i));
        }

        let queries: Vec<Envelope> = (0..40)
            .map(|k| {
                let x = (k * 23 % 950) as f64;
                let y = (k * 41 % 950) as f64;
                Envelope::from_xy(x, x + 35.0, y, y + 35.0)
            })
            .collect();

        let run_batch = || -> Vec<(Vec<usize>, Vec<usize>, usize)> {
            queries
                .iter()
                .map(|q| {
                    let mut h1 = Vec::new();
                    str_tree.query_built(q, &mut h1);
                    let mut v1: Vec<usize> = h1.into_iter().copied().collect();
                    v1.sort_unstable();

                    let mut v2: Vec<usize> = tmpl_tree
                        .query_built_to_vec(q)
                        .into_iter()
                        .copied()
                        .collect();
                    v2.sort_unstable();

                    let mut dist = FnItemDistance::new(|&a: &usize, &b: &usize| {
                        let ea = if a == usize::MAX { q } else { &envs[a] };
                        let eb = if b == usize::MAX { q } else { &envs[b] };
                        ea.distance(eb)
                    });
                    let nn = *tmpl_tree
                        .nearest_neighbour_item_built(q, &usize::MAX, &mut dist)
                        .unwrap();
                    (v1, v2, nn)
                })
                .collect()
        };

        let baseline = run_batch();
        for (v1, v2, nn) in &baseline {
            assert_eq!(v1, v2);
            assert_ne!(nn % 10, 0);
        }

        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run_batch)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }
}
