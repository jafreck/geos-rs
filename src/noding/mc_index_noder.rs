//! Indexed monotone-chain noder (`geos::noding::MCIndexNoder`) matching GEOS 3.15.1
//! (`include/geos/noding/MCIndexNoder.h`, `src/noding/MCIndexNoder.cpp`).

use std::sync::Arc;

use crate::core::{GeosError, GeosResult};
use crate::index::{MonotoneChainBuilder, MonotoneChainSpan, TemplateSTRtree};

use crate::noding::intersector::{
    IntersectionAdder, ReadOnlySegmentIntersector, SegmentIntersector,
};
use crate::noding::noders::{Noder, SinglePassNoder};
use crate::noding::segment_string::{NodedSegmentString, SegmentString};

/// Nodes a set of [`NodedSegmentString`]s using [`MonotoneChainSpan`]s indexed in a
/// [`TemplateSTRtree`] (`geos::noding::MCIndexNoder`).
///
/// Defaults to using [`IntersectionAdder`] when constructed via [`MCIndexNoder::new`],
/// and supports any custom [`SegmentIntersector`] (including borrowed `&mut I`) via
/// [`MCIndexNoder::with_intersector`].
#[derive(Debug)]
pub struct MCIndexNoder<I = IntersectionAdder> {
    seg_int: I,
    mono_chains: Vec<MonotoneChainSpan<usize>>,
    index: TemplateSTRtree<usize>,
    noded_seg_strings: Vec<NodedSegmentString>,
    n_overlaps: usize,
    overlap_tolerance: f64,
    index_built: bool,
}

impl Default for MCIndexNoder<IntersectionAdder> {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl MCIndexNoder<IntersectionAdder> {
    /// Creates an `MCIndexNoder` with a default [`IntersectionAdder`] and zero overlap tolerance.
    #[inline]
    pub fn new() -> Self {
        Self::with_intersector_and_tolerance(IntersectionAdder::default(), 0.0)
    }

    /// Creates an `MCIndexNoder` with a default [`IntersectionAdder`] and the specified
    /// `overlap_tolerance`.
    #[inline]
    pub fn with_tolerance(overlap_tolerance: f64) -> Self {
        Self::with_intersector_and_tolerance(IntersectionAdder::default(), overlap_tolerance)
    }
}

impl<I> MCIndexNoder<I> {
    /// Creates an `MCIndexNoder` with the given [`SegmentIntersector`] and zero overlap tolerance.
    #[inline]
    pub fn with_intersector(seg_int: I) -> Self {
        Self::with_intersector_and_tolerance(seg_int, 0.0)
    }

    /// Creates an `MCIndexNoder` with the given [`SegmentIntersector`] and `overlap_tolerance`.
    #[inline]
    pub fn with_intersector_and_tolerance(seg_int: I, overlap_tolerance: f64) -> Self {
        Self {
            seg_int,
            mono_chains: Vec::new(),
            index: TemplateSTRtree::new(),
            noded_seg_strings: Vec::new(),
            n_overlaps: 0,
            overlap_tolerance,
            index_built: false,
        }
    }

    /// Returns a reference to the stored [`SegmentIntersector`].
    #[inline]
    pub const fn segment_intersector(&self) -> &I {
        &self.seg_int
    }

    /// Returns a mutable reference to the stored [`SegmentIntersector`].
    #[inline]
    pub fn segment_intersector_mut(&mut self) -> &mut I {
        &mut self.seg_int
    }

    /// Consumes this noder and returns its stored [`SegmentIntersector`].
    #[inline]
    pub fn into_segment_intersector(self) -> I {
        self.seg_int
    }

    /// Returns the slice of built [`MonotoneChainSpan`]s (context is the segment-string index).
    #[inline]
    pub fn monotone_chains(&self) -> &[MonotoneChainSpan<usize>] {
        &self.mono_chains
    }

    /// Returns a reference to the underlying [`TemplateSTRtree`] indexing `mono_chains`.
    #[inline]
    pub const fn index(&self) -> &TemplateSTRtree<usize> {
        &self.index
    }

    /// Returns a mutable reference to the underlying [`TemplateSTRtree`].
    #[inline]
    pub fn index_mut(&mut self) -> &mut TemplateSTRtree<usize> {
        &mut self.index
    }

    /// Returns the number of monotone-chain overlap pairs evaluated in the last noding pass.
    #[inline]
    pub const fn n_overlaps(&self) -> usize {
        self.n_overlaps
    }

    /// Returns the configured envelope overlap tolerance.
    #[inline]
    pub const fn overlap_tolerance(&self) -> f64 {
        self.overlap_tolerance
    }

    /// Returns a reference to the stored [`NodedSegmentString`]s.
    #[inline]
    pub fn noded_seg_strings(&self) -> &[NodedSegmentString] {
        &self.noded_seg_strings
    }

    /// Returns a mutable reference to the stored [`NodedSegmentString`]s.
    #[inline]
    pub fn noded_seg_strings_mut(&mut self) -> &mut [NodedSegmentString] {
        &mut self.noded_seg_strings
    }

    /// Splits the noded segment strings at their accumulated intersection nodes and
    /// returns the resulting substrings (`MCIndexNoder::getNodedSubstrings`).
    pub fn get_noded_substrings(&mut self) -> Vec<NodedSegmentString> {
        NodedSegmentString::get_noded_substrings(&mut self.noded_seg_strings)
    }

    /// Nodes `input_seg_strings` using an explicit `seg_int` intersector.
    pub fn compute_nodes_with<J: SegmentIntersector + ?Sized>(
        &mut self,
        input_seg_strings: Vec<NodedSegmentString>,
        seg_int: &mut J,
    ) -> GeosResult<()> {
        self.noded_seg_strings = input_seg_strings;
        Self::rebuild_index(
            &self.noded_seg_strings,
            &mut self.mono_chains,
            &mut self.index,
            self.overlap_tolerance,
            &mut self.index_built,
            &mut self.n_overlaps,
        );
        Self::intersect_chains_mut(
            &self.index,
            &self.mono_chains,
            &mut self.noded_seg_strings,
            self.overlap_tolerance,
            &mut self.n_overlaps,
            seg_int,
        )
    }

    /// Nodes `seg_strings` in place using `seg_int`, retaining the built monotone chains
    /// and spatial index on `self`.
    pub fn compute_nodes_in_place<J: SegmentIntersector + ?Sized>(
        &mut self,
        seg_strings: &mut [NodedSegmentString],
        seg_int: &mut J,
    ) -> GeosResult<()> {
        self.noded_seg_strings.clear();
        Self::rebuild_index(
            seg_strings,
            &mut self.mono_chains,
            &mut self.index,
            self.overlap_tolerance,
            &mut self.index_built,
            &mut self.n_overlaps,
        );
        Self::intersect_chains_mut(
            &self.index,
            &self.mono_chains,
            seg_strings,
            self.overlap_tolerance,
            &mut self.n_overlaps,
            seg_int,
        )
    }

    /// Runs a read-only intersection pass over any slice of [`SegmentString`]s
    /// (zero cloning; used by [`crate::noding::validator::FastNodingValidator`]).
    pub fn compute_nodes_readonly<S, J>(&mut self, seg_strings: &[S], seg_int: &mut J)
    where
        S: SegmentString,
        J: ReadOnlySegmentIntersector + ?Sized,
    {
        self.noded_seg_strings.clear();
        Self::rebuild_index(
            seg_strings,
            &mut self.mono_chains,
            &mut self.index,
            self.overlap_tolerance,
            &mut self.index_built,
            &mut self.n_overlaps,
        );

        let overlap_tol = self.overlap_tolerance;
        let mono_chains = &self.mono_chains;
        let n_overlaps = &mut self.n_overlaps;

        self.index.query_pairs_built(|&mc_idx0, &mc_idx1| {
            let mc0 = &mono_chains[mc_idx0];
            let mc1 = &mono_chains[mc_idx1];
            let ss_idx0 = *mc0.context();
            let ss_idx1 = *mc1.context();
            let e0 = &seg_strings[ss_idx0];
            let e1 = &seg_strings[ss_idx1];
            let same_string = ss_idx0 == ss_idx1;

            mc0.compute_overlaps_with(
                e0.coordinates(),
                mc1,
                e1.coordinates(),
                overlap_tol,
                |_, start0, _, start1| {
                    if !seg_int.is_done() {
                        seg_int.process_segment_pair(e0, start0, e1, start1, same_string);
                    }
                },
            );
            *n_overlaps += 1;
            !seg_int.is_done()
        });
    }

    fn rebuild_index<S: SegmentString>(
        seg_strings: &[S],
        mono_chains: &mut Vec<MonotoneChainSpan<usize>>,
        index: &mut TemplateSTRtree<usize>,
        overlap_tolerance: f64,
        index_built: &mut bool,
        n_overlaps: &mut usize,
    ) {
        mono_chains.clear();
        *n_overlaps = 0;

        for (ss_idx, ss) in seg_strings.iter().enumerate() {
            MonotoneChainBuilder::get_chain_spans_into(ss.coordinates(), ss_idx, mono_chains);
        }

        let mut tree = TemplateSTRtree::with_capacities(
            TemplateSTRtree::<usize>::DEFAULT_NODE_CAPACITY,
            mono_chains.len(),
        )
        .unwrap_or_else(|_| TemplateSTRtree::new());

        for (mc_idx, mc) in mono_chains.iter().enumerate() {
            let env = mc.envelope_expanded(overlap_tolerance);
            tree.insert(&env, mc_idx);
        }
        tree.build();
        *index = tree;
        *index_built = true;
    }

    fn intersect_chains_mut<J: SegmentIntersector + ?Sized>(
        index: &TemplateSTRtree<usize>,
        mono_chains: &[MonotoneChainSpan<usize>],
        seg_strings: &mut [NodedSegmentString],
        overlap_tol: f64,
        n_overlaps: &mut usize,
        seg_int: &mut J,
    ) -> GeosResult<()> {
        let mut err: Option<GeosError> = None;

        index.query_pairs_built(|&mc_idx0, &mc_idx1| {
            let mc0 = &mono_chains[mc_idx0];
            let mc1 = &mono_chains[mc_idx1];
            let ss_idx0 = *mc0.context();
            let ss_idx1 = *mc1.context();
            let seq0 = Arc::clone(seg_strings[ss_idx0].coordinates());
            let seq1 = Arc::clone(seg_strings[ss_idx1].coordinates());

            mc0.compute_overlaps_with(&seq0, mc1, &seq1, overlap_tol, |_, start0, _, start1| {
                if err.is_some() || seg_int.is_done() {
                    return;
                }
                if let Err(e) =
                    seg_int.process_intersections(seg_strings, ss_idx0, start0, ss_idx1, start1)
                {
                    err = Some(e);
                }
            });
            *n_overlaps += 1;
            err.is_none() && !seg_int.is_done()
        });

        if let Some(e) = err {
            return Err(e);
        }
        Ok(())
    }
}

impl<I: SegmentIntersector> Noder for MCIndexNoder<I> {
    fn compute_nodes(&mut self, input_seg_strings: Vec<NodedSegmentString>) -> GeosResult<()> {
        self.noded_seg_strings = input_seg_strings;
        Self::rebuild_index(
            &self.noded_seg_strings,
            &mut self.mono_chains,
            &mut self.index,
            self.overlap_tolerance,
            &mut self.index_built,
            &mut self.n_overlaps,
        );
        Self::intersect_chains_mut(
            &self.index,
            &self.mono_chains,
            &mut self.noded_seg_strings,
            self.overlap_tolerance,
            &mut self.n_overlaps,
            &mut self.seg_int,
        )
    }

    fn get_noded_substrings(&mut self) -> GeosResult<Vec<NodedSegmentString>> {
        Ok(NodedSegmentString::get_noded_substrings(
            &mut self.noded_seg_strings,
        ))
    }
}

impl<I: SegmentIntersector> SinglePassNoder<I> for MCIndexNoder<I> {
    #[inline]
    fn set_segment_intersector(&mut self, new_seg_int: I) {
        self.seg_int = new_seg_int;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::noding::segment_string::{ContextData, PathString};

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

    #[test]
    fn mc_index_noder_nodes_grid_cleanly() {
        // 5 horizontal x 5 vertical lines => 25 intersections, 60 noded segments
        let mut segs = Vec::new();
        for i in 0..5 {
            let v = i as f64 * 10.0;
            segs.push(seg_xy(&[(-5.0, v), (45.0, v)], i));
            segs.push(seg_xy(&[(v, -5.0), (v, 45.0)], 100 + i));
        }

        let mut noder = MCIndexNoder::new();
        noder.compute_nodes(segs).unwrap();
        assert_eq!(noder.segment_intersector().num_proper_intersections, 25);

        let noded = Noder::get_noded_substrings(&mut noder).unwrap();
        assert_eq!(noded.len(), 60);
    }

    #[test]
    fn mc_index_noder_handles_self_intersecting_figure_eight() {
        let fig8 = seg_xy(
            &[
                (0.0, 0.0),
                (10.0, 10.0),
                (10.0, 0.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
            7,
        );

        let mut noder = MCIndexNoder::new();
        noder.compute_nodes(vec![fig8]).unwrap();
        let noded = Noder::get_noded_substrings(&mut noder).unwrap();
        assert_eq!(noded.len(), 3);
        assert!(noded.iter().all(|s| s.data().as_index() == Some(7)));
        // The interior intersection (5, 5) splits the figure-eight
        assert!(noded
            .iter()
            .any(|s| s.coordinate_xy(s.size() - 1) == CoordinateXY::new(5.0, 5.0)));
    }
}
