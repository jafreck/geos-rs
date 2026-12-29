//! Safe arena-indexed Sort-Tile-Recursive (STR) spatial index family matching
//! GEOS 3.15.1 (`geos::index::strtree`).
//!
//! Includes:
//! - [`AbstractSTRtree`], [`AbstractNode`], [`ItemBoundable`], [`ItemsTree`]
//! - [`STRtree`] and [`BoundablePair`]
//! - [`SIRtree`] and [`Interval`]
//! - [`SimpleSTRtree`], [`SimpleSTRnode`], [`SimpleSTRpair`], [`SimpleSTRdistance`]
//! - [`TemplateSTRtree`], [`TemplateSTRNode`], [`TemplateSTRNodePair`],
//!   [`TemplateSTRtreeDistance`], [`EnvelopeTraits`], [`IntervalTraits`]
//! - [`EnvelopeUtil`], [`ItemDistance`], [`TryItemDistance`],
//!   [`EnvelopeItemDistance`], [`GeometryItemDistance`]

pub mod abstract_strtree;
pub mod distance;
pub mod simple_strtree;
pub mod sirtree;
#[allow(clippy::module_inception)]
pub mod strtree;
pub mod template_strtree;

pub use abstract_strtree::{
    AbstractNode, AbstractSTRtree, BoundableId, ItemBoundable, ItemId, ItemsTree, ItemsTreeRef,
    NodeId, StrBounds,
};
pub use distance::{
    EnvelopeItemDistance, EnvelopeUtil, FnItemDistance, FnTryItemDistance, GeometryItemDistance,
    ItemDistance, TryItemDistance,
};
pub use simple_strtree::{
    SimplePairNode, SimpleSTRNodeId, SimpleSTRdistance, SimpleSTRnode, SimpleSTRpair, SimpleSTRtree,
};
pub use sirtree::{Interval, SIRtree};
pub use strtree::{BoundablePair, PairBoundable, STRtree};
pub use template_strtree::{
    BoundsTraits, EnvelopeTraits, HasBounds, IntervalTraits, TemplatePairNode, TemplateSTRNode,
    TemplateSTRNodeBody, TemplateSTRNodePair, TemplateSTRtree, TemplateSTRtreeDistance,
    TemplateSTRtreeItems,
};

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateXY, Envelope};
    use crate::index::spatial_index::SpatialIndex;

    #[test]
    fn cross_tree_parity_query_remove_nn_and_within_distance() {
        let mut t_str = STRtree::with_capacity(4).unwrap();
        let mut t_simple = SimpleSTRtree::with_capacity(4).unwrap();
        let mut t_tmpl = TemplateSTRtree::<usize>::with_capacity(4).unwrap();

        let mut envs = Vec::new();
        let mut seed: u64 = 0xabcd_ef01_2345_6789;
        for i in 0..200usize {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let x = ((seed >> 33) % 500) as f64 * 0.25;
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let y = ((seed >> 33) % 500) as f64 * 0.25;
            let e = Envelope::from_xy(x, x + 2.5, y, y + 2.5);
            t_str.insert(&e, i);
            t_simple.insert(&e, i);
            t_tmpl.insert(&e, i);
            envs.push(e);
        }

        // Remove every 7th item from all three trees
        for i in (0..200usize).step_by(7) {
            assert!(SpatialIndex::remove(&mut t_str, &envs[i], &i));
            assert!(SpatialIndex::remove(&mut t_simple, &envs[i], &i));
            assert!(SpatialIndex::remove(&mut t_tmpl, &envs[i], &i));
        }

        // Range queries must match across all 3 trees
        for qx in [0.0, 25.0, 60.0, 110.0] {
            let q = Envelope::from_xy(qx, qx + 20.0, qx * 0.5, qx * 0.5 + 25.0);
            let mut r1: Vec<usize> = t_str.query_to_vec(&q).into_iter().copied().collect();
            let mut r2: Vec<usize> = t_simple.query_to_vec(&q).into_iter().copied().collect();
            let mut r3: Vec<usize> = t_tmpl.query_to_vec(&q).into_iter().copied().collect();
            r1.sort_unstable();
            r2.sort_unstable();
            r3.sort_unstable();
            assert_eq!(r1, r2);
            assert_eq!(r2, r3);
        }

        // Nearest neighbor distances must match across all 3 trees
        for (qx, qy) in [(12.3, 45.6), (99.9, 10.1), (-5.0, -5.0)] {
            let q_env = Envelope::from_coord(&CoordinateXY::new(qx, qy));
            let mut d = FnItemDistance::new(|&a: &usize, &b: &usize| {
                let ea = if a == usize::MAX { &q_env } else { &envs[a] };
                let eb = if b == usize::MAX { &q_env } else { &envs[b] };
                ea.distance(eb)
            });
            let n1 = *t_str
                .nearest_neighbour_item(&q_env, &usize::MAX, &mut d)
                .unwrap();
            let n2 = *t_simple
                .nearest_neighbour_item(&q_env, &usize::MAX, &mut d)
                .unwrap();
            let n3 = *t_tmpl
                .nearest_neighbour_item(&q_env, &usize::MAX, &mut d)
                .unwrap();
            let d1 = envs[n1].distance(&q_env);
            let d2 = envs[n2].distance(&q_env);
            let d3 = envs[n3].distance(&q_env);
            assert!((d1 - d2).abs() < 1e-12);
            assert!((d2 - d3).abs() < 1e-12);
        }

        // Build second trees for two-tree is_within_distance parity
        let mut o_str = STRtree::with_capacity(4).unwrap();
        let mut o_simple = SimpleSTRtree::with_capacity(4).unwrap();
        let mut o_tmpl = TemplateSTRtree::<usize>::with_capacity(4).unwrap();
        let far_env = Envelope::from_xy(200.0, 205.0, 200.0, 205.0);
        o_str.insert(&far_env, usize::MAX);
        o_simple.insert(&far_env, usize::MAX);
        o_tmpl.insert(&far_env, usize::MAX);

        let mut d = FnItemDistance::new(|&a: &usize, &b: &usize| {
            let ea = if a == usize::MAX { &far_env } else { &envs[a] };
            let eb = if b == usize::MAX { &far_env } else { &envs[b] };
            ea.distance(eb)
        });
        let (a1, _) = t_str.nearest_neighbour_tree(&mut o_str, &mut d).unwrap();
        let exact_d = envs[*a1].distance(&far_env);

        assert!(t_str.is_within_distance(&mut o_str, &mut d, exact_d + 1e-6));
        assert!(t_simple.is_within_distance(&mut o_simple, &mut d, exact_d + 1e-6));
        assert!(t_tmpl.is_within_distance(&mut o_tmpl, &mut d, exact_d + 1e-6));

        assert!(!t_str.is_within_distance(&mut o_str, &mut d, exact_d - 1e-3));
        assert!(!t_simple.is_within_distance(&mut o_simple, &mut d, exact_d - 1e-3));
        assert!(!t_tmpl.is_within_distance(&mut o_tmpl, &mut d, exact_d - 1e-3));
    }

    #[test]
    fn non_finite_coordinates_never_panic_during_sort_or_query() {
        let mut t1 = STRtree::with_capacity(2).unwrap();
        let mut t2 = SimpleSTRtree::with_capacity(2).unwrap();
        let mut t3 = TemplateSTRtree::<usize>::with_capacity(2).unwrap();
        let mut t4 = SIRtree::with_capacity(2).unwrap();

        let envs = [
            Envelope::from_xy(f64::NEG_INFINITY, 0.0, -1.0, 1.0),
            Envelope::from_xy(0.0, f64::INFINITY, -1.0, 1.0),
            Envelope::from_xy(-0.0, 0.0, -0.0, 0.0),
            Envelope::from_xy(1.0, 2.0, 1.0, 2.0),
        ];
        for (i, e) in envs.iter().enumerate() {
            t1.insert(e, i);
            t2.insert(e, i);
            t3.insert(e, i);
            t4.insert(e.min_x(), e.max_x(), i);
        }

        let q = Envelope::from_xy(0.5, 1.5, 0.5, 1.5);
        assert!(!t1.query_to_vec(&q).is_empty());
        assert!(!t2.query_to_vec(&q).is_empty());
        assert!(!t3.query_to_vec(&q).is_empty());
        assert!(!t4.query_to_vec(0.5, 1.5).is_empty());
    }
}
