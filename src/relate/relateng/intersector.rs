//! Edge intersection detection and indexed monotone-chain overlap processing for `RelateNG`
//! matching GEOS 3.15.1:
//! - [`EdgeSegmentIntersector`] (`EdgeSegmentIntersector.h/.cpp`)
//! - [`EdgeSegmentOverlapAction`] (`EdgeSegmentOverlapAction.h/.cpp`)
//! - [`EdgeSetIntersector`] (`EdgeSetIntersector.h/.cpp`)

use crate::algorithm::LineIntersector;
use crate::core::{Coord, CoordinateSequence, Envelope};
use crate::index::{
    MonotoneChain, MonotoneChainBuilder, MonotoneChainOverlapAction, MonotoneChainSpan,
    TemplateSTRtree,
};
use crate::noding::{ReadOnlySegmentIntersector, SegmentString};

use super::geometry::{
    DynTopologyGeometry, RelateGeometry, RelateSegmentMeta, RelateSegmentString,
};
use super::node::NodeSections;
use super::predicate::TopologyPredicate;
use super::topology_computer::TopologyComputer;

// ============================================================================
// EdgeSegmentIntersector
// ============================================================================

/// Computes segment-segment intersections between [`RelateSegmentString`]s and feeds
/// canonical [`super::node::NodeSection`] pairs into [`TopologyComputer`]
/// (`geos::operation::relateng::EdgeSegmentIntersector`).
pub struct EdgeSegmentIntersector<'t, 'p, 'a, 'b, P>
where
    P: TopologyPredicate + ?Sized,
{
    li: LineIntersector,
    topo_computer: &'t mut TopologyComputer<'p, P, NodeSections>,
    geom_a: &'t mut RelateGeometry<'a>,
    geom_b: &'t mut RelateGeometry<'b>,
}

impl<'t, 'p, 'a, 'b, P> EdgeSegmentIntersector<'t, 'p, 'a, 'b, P>
where
    P: TopologyPredicate + ?Sized,
{
    /// Creates an `EdgeSegmentIntersector` feeding into `topo_computer`.
    #[inline]
    pub fn new(
        topo_computer: &'t mut TopologyComputer<'p, P, NodeSections>,
        geom_a: &'t mut RelateGeometry<'a>,
        geom_b: &'t mut RelateGeometry<'b>,
    ) -> Self {
        Self {
            li: LineIntersector::new(),
            topo_computer,
            geom_a,
            geom_b,
        }
    }

    /// Returns `true` if the predicate result is already known and intersection
    /// testing may short-circuit (`EdgeSegmentIntersector::isDone`).
    #[inline]
    pub fn is_done(&self) -> bool {
        self.topo_computer.is_result_known()
    }

    /// Processes a pair of concrete [`RelateSegmentString`] segments directly
    /// without dynamic dispatch.
    pub fn process_relate_segments(
        &mut self,
        ss0: &RelateSegmentString,
        seg_index0: usize,
        ss1: &RelateSegmentString,
        seg_index1: usize,
        same_string: bool,
    ) {
        if same_string && seg_index0 == seg_index1 {
            return;
        }
        let meta0 = ss0.meta();
        let meta1 = ss1.meta();
        if meta0.is_a {
            self.add_intersections(
                ss0.coordinates(),
                &meta0,
                seg_index0,
                ss1.coordinates(),
                &meta1,
                seg_index1,
            );
        } else {
            self.add_intersections(
                ss1.coordinates(),
                &meta1,
                seg_index1,
                ss0.coordinates(),
                &meta0,
                seg_index0,
            );
        }
    }

    fn add_intersections(
        &mut self,
        seq_a: &CoordinateSequence,
        meta_a: &RelateSegmentMeta,
        seg_index_a: usize,
        seq_b: &CoordinateSequence,
        meta_b: &RelateSegmentMeta,
        seg_index_b: usize,
    ) {
        let a0 = seq_a.get_xy(seg_index_a);
        let a1 = seq_a.get_xy(seg_index_a + 1);
        let b0 = seq_b.get_xy(seg_index_b);
        let b1 = seq_b.get_xy(seg_index_b + 1);

        self.li.compute_intersection(&a0, &a1, &b0, &b1);

        if !self.li.has_intersection() {
            return;
        }

        let is_proper = self.li.is_proper();
        for i in 0..self.li.get_intersection_num() {
            let int_pt = self.li.get_intersection(i).to_xy();
            // Ensure endpoint intersections are added once only, for their canonical segments.
            // Proper intersections lie on a unique segment so do not need to be checked
            // (and due to intersection roundoff, the containing-segment check must not be used).
            if is_proper
                || (RelateSegmentString::is_containing_segment_in_seq(seq_a, seg_index_a, &int_pt)
                    && RelateSegmentString::is_containing_segment_in_seq(
                        seq_b,
                        seg_index_b,
                        &int_pt,
                    ))
            {
                let nsa = RelateSegmentString::create_node_section_from_seq(
                    seq_a,
                    meta_a,
                    seg_index_a,
                    int_pt,
                );
                let nsb = RelateSegmentString::create_node_section_from_seq(
                    seq_b,
                    meta_b,
                    seg_index_b,
                    int_pt,
                );
                let mut ga = DynTopologyGeometry(self.geom_a);
                let mut gb = DynTopologyGeometry(self.geom_b);
                self.topo_computer
                    .add_intersection(nsa, nsb, &mut ga, &mut gb);
            }
        }
    }
}

impl<P> ReadOnlySegmentIntersector for EdgeSegmentIntersector<'_, '_, '_, '_, P>
where
    P: TopologyPredicate + ?Sized,
{
    fn process_segment_pair(
        &mut self,
        e0: &dyn SegmentString,
        seg_idx0: usize,
        e1: &dyn SegmentString,
        seg_idx1: usize,
        same_string: bool,
    ) {
        if same_string && seg_idx0 == seg_idx1 {
            return;
        }
        let (Some(meta0), Some(meta1)) = (
            e0.data().downcast_ref::<RelateSegmentMeta>(),
            e1.data().downcast_ref::<RelateSegmentMeta>(),
        ) else {
            return;
        };
        if meta0.is_a {
            self.add_intersections(
                e0.coordinates(),
                meta0,
                seg_idx0,
                e1.coordinates(),
                meta1,
                seg_idx1,
            );
        } else {
            self.add_intersections(
                e1.coordinates(),
                meta1,
                seg_idx1,
                e0.coordinates(),
                meta0,
                seg_idx0,
            );
        }
    }

    #[inline]
    fn is_done(&self) -> bool {
        EdgeSegmentIntersector::is_done(self)
    }
}

// ============================================================================
// EdgeSegmentOverlapAction
// ============================================================================

/// Monotone-chain overlap callback forwarding candidate segment pairs to a
/// [`ReadOnlySegmentIntersector`] (`geos::operation::relateng::EdgeSegmentOverlapAction`).
pub struct EdgeSegmentOverlapAction<'i, I: ReadOnlySegmentIntersector + ?Sized> {
    si: &'i mut I,
}

impl<'i, I: ReadOnlySegmentIntersector + ?Sized> EdgeSegmentOverlapAction<'i, I> {
    /// Creates an `EdgeSegmentOverlapAction` backed by `si`.
    #[inline]
    pub fn new(si: &'i mut I) -> Self {
        Self { si }
    }
}

impl<S, I> MonotoneChainOverlapAction<&S, &S> for EdgeSegmentOverlapAction<'_, I>
where
    S: SegmentString,
    I: ReadOnlySegmentIntersector + ?Sized,
{
    #[inline]
    fn overlap(
        &mut self,
        mc1: &MonotoneChain<'_, &S>,
        start1: usize,
        mc2: &MonotoneChain<'_, &S>,
        start2: usize,
    ) {
        if !self.si.is_done() {
            let ss1 = *mc1.context();
            let ss2 = *mc2.context();
            let same_string = std::ptr::eq(ss1, ss2);
            self.si
                .process_segment_pair(ss1, start1, ss2, start2, same_string);
        }
    }
}

// ============================================================================
// EdgeSetIntersector
// ============================================================================

/// Computes all-pairs intersections (including self-intersections within A and within B)
/// across two sets of [`RelateSegmentString`]s using monotone chains indexed in a
/// [`TemplateSTRtree`] (`geos::operation::relateng::EdgeSetIntersector`).
#[derive(Debug, Clone)]
pub struct EdgeSetIntersector {
    seg_strings: Vec<RelateSegmentString>,
    mono_chains: Vec<MonotoneChainSpan<usize>>,
    index: TemplateSTRtree<usize>,
    envelope: Option<Envelope>,
}

impl EdgeSetIntersector {
    /// Builds an `EdgeSetIntersector` indexing monotone chains from both `edges_a` and
    /// `edges_b`, optionally clipped to `envelope`.
    pub fn new(
        edges_a: Vec<RelateSegmentString>,
        edges_b: Vec<RelateSegmentString>,
        envelope: Option<Envelope>,
    ) -> Self {
        let mut esi = Self {
            seg_strings: Vec::with_capacity(edges_a.len() + edges_b.len()),
            mono_chains: Vec::new(),
            index: TemplateSTRtree::new(),
            envelope,
        };
        esi.add_edges(edges_a);
        esi.add_edges(edges_b);
        esi
    }

    fn add_edges(&mut self, seg_strings: Vec<RelateSegmentString>) {
        for ss in seg_strings {
            self.add_to_index(ss);
        }
    }

    fn add_to_index(&mut self, seg_str: RelateSegmentString) {
        if seg_str.is_empty() {
            return;
        }
        let ss_idx = self.seg_strings.len();
        let mut seg_chains = Vec::new();
        MonotoneChainBuilder::get_chain_spans_into(seg_str.coordinates(), ss_idx, &mut seg_chains);
        self.seg_strings.push(seg_str);

        for mc in seg_chains {
            if self
                .envelope
                .map_or(true, |env| env.intersects(mc.envelope()))
            {
                let mc_idx = self.mono_chains.len();
                self.index.insert(mc.envelope(), mc_idx);
                self.mono_chains.push(mc);
            }
        }
    }

    /// Evaluates all overlapping monotone-chain pairs in the index, feeding candidate
    /// segment pairs into `intersector` until exhausted or `intersector.is_done()`
    /// (`EdgeSetIntersector::process`).
    pub fn process<P: TopologyPredicate + ?Sized>(
        &mut self,
        intersector: &mut EdgeSegmentIntersector<'_, '_, '_, '_, P>,
    ) {
        self.index.build();
        let seg_strings = &self.seg_strings;
        let mono_chains = &self.mono_chains;

        self.index.query_pairs_built(|&mc_idx0, &mc_idx1| {
            let query_chain = &mono_chains[mc_idx0];
            let test_chain = &mono_chains[mc_idx1];
            let ss_idx0 = *query_chain.context();
            let ss_idx1 = *test_chain.context();
            let ss0 = &seg_strings[ss_idx0];
            let ss1 = &seg_strings[ss_idx1];

            test_chain.compute_overlaps_with(
                ss1.coordinates(),
                query_chain,
                ss0.coordinates(),
                0.0,
                |_, start1, _, start0| {
                    if !intersector.is_done() {
                        intersector.process_relate_segments(
                            ss1,
                            start1,
                            ss0,
                            start0,
                            ss_idx1 == ss_idx0,
                        );
                    }
                },
            );

            !intersector.is_done()
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;
    use crate::geom::{Geometry, GeometryFactory};
    use crate::relate::relateng::predicate::RelatePredicate;
    use crate::relate::relateng::{GEOM_A, GEOM_B};

    #[test]
    fn edge_set_intersector_finds_crossing_between_two_lines() {
        let gf = GeometryFactory::new();
        let line_a: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
            ]))
            .unwrap()
            .into();
        let line_b: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap()
            .into();

        let mut rg_a = RelateGeometry::new(&line_a);
        let mut rg_b = RelateGeometry::new(&line_b);
        let edges_a = rg_a.extract_segment_strings(GEOM_A, None);
        let edges_b = rg_b.extract_segment_strings(GEOM_B, None);

        let mut pred = RelatePredicate::relate_matrix();
        pred.init_dims(rg_a.get_dimension_real(), rg_b.get_dimension_real());
        let mut tc = TopologyComputer::<_, NodeSections>::new(&mut pred, &mut rg_a, &mut rg_b);

        let mut esi = EdgeSetIntersector::new(edges_a, edges_b, None);
        let mut seg_int = EdgeSegmentIntersector::new(&mut tc, &mut rg_a, &mut rg_b);
        esi.process(&mut seg_int);

        assert_eq!(tc.node_count(), 1);
    }
}
