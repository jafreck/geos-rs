//! Spatial index over line segments using [`MonotoneChain`]s in a [`TemplateSTRtree`]
//! (`geos::operation::buffer::SegmentMCIndex`) matching GEOS 3.15.1
//! (`include/geos/operation/buffer/SegmentMCIndex.h`,
//! `src/operation/buffer/SegmentMCIndex.cpp`).

use crate::core::{CoordinateSequence, Envelope};
use crate::index::{
    MonotoneChain, MonotoneChainBuilder, MonotoneChainSelectAction, TemplateSTRtree,
};

/// A spatial index over the segments of a [`CoordinateSequence`], grouping consecutive
/// segments into [`MonotoneChain`]s stored in a [`TemplateSTRtree`]
/// (`geos::operation::buffer::SegmentMCIndex`).
#[derive(Debug)]
pub struct SegmentMCIndex<'a> {
    index: TemplateSTRtree<usize>,
    seg_chains: Vec<MonotoneChain<'a, ()>>,
}

impl<'a> SegmentMCIndex<'a> {
    /// Builds a new `SegmentMCIndex` over all segments in `segs`.
    pub fn new(segs: &'a CoordinateSequence) -> Self {
        let seg_chains = MonotoneChainBuilder::get_chains(segs, ());
        let mut index = TemplateSTRtree::new();
        for (idx, mc) in seg_chains.iter().enumerate() {
            index.insert(mc.envelope(), idx);
        }
        index.build();
        Self { index, seg_chains }
    }

    /// Returns the monotone chains indexed by this structure.
    #[inline]
    pub fn chains(&self) -> &[MonotoneChain<'a, ()>] {
        &self.seg_chains
    }

    /// Queries all segments whose envelopes may intersect `env`, invoking `action` on each
    /// selected segment (`SegmentMCIndex::query`).
    pub fn query<A>(&self, env: &Envelope, action: &mut A)
    where
        A: MonotoneChainSelectAction<()> + ?Sized,
    {
        self.index.query_built_with(env, |&chain_idx| {
            self.seg_chains[chain_idx].select(env, action);
        });
    }

    /// Queries all segments whose envelopes may intersect `env`, invoking closure
    /// `f(chain, seg_index)` for each selected segment.
    pub fn query_with<F>(&self, env: &Envelope, mut f: F)
    where
        F: FnMut(&MonotoneChain<'a, ()>, usize),
    {
        self.index.query_built_with(env, |&chain_idx| {
            self.seg_chains[chain_idx].select_with(env, &mut f);
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;
    use crate::index::chain::FnSelectAction;

    #[test]
    fn empty_and_single_point_sequences() {
        let empty = CoordinateSequence::xy(0);
        let idx_empty = SegmentMCIndex::new(&empty);
        assert!(idx_empty.chains().is_empty());
        let mut hits = Vec::new();
        idx_empty.query_with(&Envelope::from_xy(0.0, 10.0, 0.0, 10.0), |_, i| {
            hits.push(i);
        });
        assert!(hits.is_empty());

        let single = CoordinateSequence::from_xy(&[CoordinateXY::new(5.0, 5.0)]);
        let idx_single = SegmentMCIndex::new(&single);
        assert_eq!(idx_single.chains().len(), 1);
        idx_single.query_with(&Envelope::from_xy(0.0, 10.0, 0.0, 10.0), |_, i| {
            hits.push(i);
        });
        assert!(hits.is_empty());
    }

    #[test]
    fn query_selects_all_intersecting_segments_in_closed_ring() {
        // Octagonal-like ring with multiple monotone chains
        let ring = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(5.0, 0.0),
            CoordinateXY::new(10.0, 5.0),
            CoordinateXY::new(10.0, 10.0),
            CoordinateXY::new(5.0, 15.0),
            CoordinateXY::new(0.0, 15.0),
            CoordinateXY::new(-5.0, 10.0),
            CoordinateXY::new(-5.0, 5.0),
            CoordinateXY::new(0.0, 0.0),
        ]);
        let index = SegmentMCIndex::new(&ring);

        let queries = [
            Envelope::from_xy(9.0, 11.0, 4.0, 11.0),
            Envelope::from_xy(-6.0, 1.0, -1.0, 6.0),
            Envelope::from_xy(2.0, 3.0, 2.0, 3.0),
            Envelope::NULL,
        ];

        for q in &queries {
            let mut action_hits = Vec::new();
            let mut action = FnSelectAction::new(|_: &MonotoneChain<'_, ()>, seg_idx: usize| {
                action_hits.push(seg_idx);
            });
            index.query(q, &mut action);

            let mut closure_hits = Vec::new();
            index.query_with(q, |_, seg_idx| closure_hits.push(seg_idx));
            assert_eq!(action_hits, closure_hits);

            // Every segment whose bounding envelope intersects q must be reported.
            for seg_idx in 0..(ring.len() - 1) {
                let seg_env =
                    Envelope::from_coords(&ring.get_xy(seg_idx), &ring.get_xy(seg_idx + 1));
                if seg_env.intersects(q) {
                    assert!(
                        action_hits.contains(&seg_idx),
                        "missing segment {seg_idx} for query {q:?}"
                    );
                }
            }
        }
    }
}
