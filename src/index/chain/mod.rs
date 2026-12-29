//! Monotone chains for fast line-segment envelope selection and overlap queries
//! matching GEOS 3.15.1 (`include/geos/index/chain/MonotoneChain.h`,
//! `MonotoneChainBuilder.h`, `MonotoneChainSelectAction.h`,
//! `MonotoneChainOverlapAction.h` and corresponding `.cpp` files).

use crate::core::{CoordinateSequence, CoordinateXY, Envelope, LineSegment, Quadrant};

#[inline]
fn cpp_min(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

#[inline]
fn cpp_max(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

/// Checks whether the bounding envelopes of segments `(p1, p2)` and `(q1, q2)`
/// overlap within `overlap_tolerance` (`MonotoneChain::overlaps`).
#[inline]
fn subchain_overlaps(
    p1: &CoordinateXY,
    p2: &CoordinateXY,
    q1: &CoordinateXY,
    q2: &CoordinateXY,
    overlap_tolerance: f64,
) -> bool {
    if overlap_tolerance > 0.0 {
        let maxq_x = cpp_max(q1.x, q2.x);
        let minp_x = cpp_min(p1.x, p2.x);
        if minp_x > maxq_x + overlap_tolerance {
            return false;
        }

        let minq_x = cpp_min(q1.x, q2.x);
        let maxp_x = cpp_max(p1.x, p2.x);
        if maxp_x < minq_x - overlap_tolerance {
            return false;
        }

        let maxq_y = cpp_max(q1.y, q2.y);
        let minp_y = cpp_min(p1.y, p2.y);
        if minp_y > maxq_y + overlap_tolerance {
            return false;
        }

        let minq_y = cpp_min(q1.y, q2.y);
        let maxp_y = cpp_max(p1.y, p2.y);
        maxp_y.partial_cmp(&(minq_y - overlap_tolerance)) != Some(std::cmp::Ordering::Less)
    } else {
        Envelope::intersects_bounds(p1, p2, q1, q2)
    }
}

/// Lifetime-free monotone chain descriptor storing the vertex index range
/// `[start, end]`, cached endpoint envelope, and user context `C`.
///
/// This companion to [`MonotoneChain`] enables safe arena/index storage
/// alongside owned [`CoordinateSequence`] buffers without self-referential
/// lifetimes (for example, in `MCIndexNoder` or prepared spatial indexes).
#[derive(Debug, Clone, PartialEq)]
pub struct MonotoneChainSpan<C = ()> {
    start: usize,
    end: usize,
    env: Envelope,
    context: C,
}

impl<C> MonotoneChainSpan<C> {
    /// Creates a new [`MonotoneChainSpan`] over `pts[start..=end]`.
    #[inline]
    pub fn new(pts: &CoordinateSequence, start: usize, end: usize, context: C) -> Self {
        let env = if start < pts.len() && end < pts.len() {
            Envelope::from_coords(&pts.get_xy(start), &pts.get_xy(end))
        } else {
            Envelope::NULL
        };
        Self {
            start,
            end,
            env,
            context,
        }
    }

    /// Returns the starting vertex index in the backing [`CoordinateSequence`].
    #[inline]
    pub fn start_index(&self) -> usize {
        self.start
    }

    /// Returns the ending vertex index in the backing [`CoordinateSequence`].
    #[inline]
    pub fn end_index(&self) -> usize {
        self.end
    }

    /// Returns a reference to the user-supplied context value.
    #[inline]
    pub fn context(&self) -> &C {
        &self.context
    }

    /// Returns the cached bounding envelope of this monotone chain.
    #[inline]
    pub fn envelope(&self) -> &Envelope {
        &self.env
    }

    /// Returns the bounding envelope of this monotone chain expanded by
    /// `expansion_distance` when `expansion_distance > 0.0`.
    #[inline]
    pub fn envelope_expanded(&self, expansion_distance: f64) -> Envelope {
        let mut env = self.env;
        if !env.is_null() && expansion_distance > 0.0 {
            env.expand_by(expansion_distance, expansion_distance);
        }
        env
    }

    /// Extracts the [`LineSegment`] starting at vertex `index` in `pts`.
    #[inline]
    pub fn line_segment(&self, pts: &CoordinateSequence, index: usize) -> LineSegment {
        LineSegment::new(pts.get_xyz(index), pts.get_xyz(index + 1))
    }

    /// Populates `ls` with the [`LineSegment`] starting at vertex `index` in `pts`.
    #[inline]
    pub fn get_line_segment(&self, pts: &CoordinateSequence, index: usize, ls: &mut LineSegment) {
        ls.p0 = pts.get_xyz(index);
        ls.p1 = pts.get_xyz(index + 1);
    }

    /// Returns a newly allocated [`CoordinateSequence`] containing the
    /// subsequence of coordinates `[start..=end]` forming this chain.
    pub fn coordinates(&self, pts: &CoordinateSequence) -> CoordinateSequence {
        let count = if self.start <= self.end && self.end < pts.len() {
            self.end - self.start + 1
        } else {
            0
        };
        let mut out = CoordinateSequence::with_zm_capacity(count, pts.has_z(), pts.has_m());
        if count > 0 {
            out.append_range(pts, self.start, self.end);
        }
        out
    }

    /// Borrows this span together with its backing [`CoordinateSequence`] as a
    /// [`MonotoneChain`].
    #[inline]
    pub fn as_chain<'a>(&self, pts: &'a CoordinateSequence) -> MonotoneChain<'a, &C> {
        MonotoneChain {
            pts,
            span: MonotoneChainSpan {
                start: self.start,
                end: self.end,
                env: self.env,
                context: &self.context,
            },
        }
    }

    /// Selects all line segments in this chain whose envelopes intersect
    /// `search_env`, invoking `on_select(self, seg_start_index)` for each.
    pub fn select_with<F>(&self, pts: &CoordinateSequence, search_env: &Envelope, mut on_select: F)
    where
        F: FnMut(&Self, usize),
    {
        if self.start >= self.end || self.end >= pts.len() {
            return;
        }
        self.compute_select(pts, search_env, self.start, self.end, &mut on_select);
    }

    fn compute_select<F>(
        &self,
        pts: &CoordinateSequence,
        search_env: &Envelope,
        start0: usize,
        end0: usize,
        on_select: &mut F,
    ) where
        F: FnMut(&Self, usize),
    {
        // Terminating condition for the recursion (mirrors GEOS MonotoneChain.cpp)
        if end0 - start0 == 1 {
            on_select(self, start0);
            return;
        }

        let p0 = pts.get_xy(start0);
        let p1 = pts.get_xy(end0);

        // Nothing to do if the envelopes don't overlap
        if !search_env.intersects_segment_bounds(&p0, &p1) {
            return;
        }

        // Split the chain in half and recurse (binary search)
        let mid = start0 + (end0 - start0) / 2;
        if start0 < mid {
            self.compute_select(pts, search_env, start0, mid, on_select);
        }
        if mid < end0 {
            self.compute_select(pts, search_env, mid, end0, on_select);
        }
    }

    /// Computes all pairs of segments between `self` (backed by `pts0`) and
    /// `other` (backed by `pts1`) whose envelopes overlap within
    /// `overlap_tolerance`, invoking `on_overlap(self, start0, other, start1)`.
    pub fn compute_overlaps_with<C2, F>(
        &self,
        pts0: &CoordinateSequence,
        other: &MonotoneChainSpan<C2>,
        pts1: &CoordinateSequence,
        overlap_tolerance: f64,
        mut on_overlap: F,
    ) where
        F: FnMut(&Self, usize, &MonotoneChainSpan<C2>, usize),
    {
        if self.start >= self.end
            || other.start >= other.end
            || self.end >= pts0.len()
            || other.end >= pts1.len()
        {
            return;
        }
        self.compute_overlaps_range(
            pts0,
            self.start,
            self.end,
            other,
            pts1,
            other.start,
            other.end,
            overlap_tolerance,
            &mut on_overlap,
        );
    }

    #[allow(clippy::too_many_arguments)]
    fn compute_overlaps_range<C2, F>(
        &self,
        pts0: &CoordinateSequence,
        start0: usize,
        end0: usize,
        other: &MonotoneChainSpan<C2>,
        pts1: &CoordinateSequence,
        start1: usize,
        end1: usize,
        overlap_tolerance: f64,
        on_overlap: &mut F,
    ) where
        F: FnMut(&Self, usize, &MonotoneChainSpan<C2>, usize),
    {
        // Terminating condition for the recursion
        if end0 - start0 == 1 && end1 - start1 == 1 {
            on_overlap(self, start0, other, start1);
            return;
        }

        // Nothing to do if the envelopes of these subchains don't overlap
        let p0 = pts0.get_xy(start0);
        let p1 = pts0.get_xy(end0);
        let q0 = pts1.get_xy(start1);
        let q1 = pts1.get_xy(end1);
        if !subchain_overlaps(&p0, &p1, &q0, &q1, overlap_tolerance) {
            return;
        }

        // Split each chain in half and recurse (binary search)
        let mid0 = start0 + (end0 - start0) / 2;
        let mid1 = start1 + (end1 - start1) / 2;

        if start0 < mid0 {
            if start1 < mid1 {
                self.compute_overlaps_range(
                    pts0,
                    start0,
                    mid0,
                    other,
                    pts1,
                    start1,
                    mid1,
                    overlap_tolerance,
                    on_overlap,
                );
            }
            if mid1 < end1 {
                self.compute_overlaps_range(
                    pts0,
                    start0,
                    mid0,
                    other,
                    pts1,
                    mid1,
                    end1,
                    overlap_tolerance,
                    on_overlap,
                );
            }
        }

        if mid0 < end0 {
            if start1 < mid1 {
                self.compute_overlaps_range(
                    pts0,
                    mid0,
                    end0,
                    other,
                    pts1,
                    start1,
                    mid1,
                    overlap_tolerance,
                    on_overlap,
                );
            }
            if mid1 < end1 {
                self.compute_overlaps_range(
                    pts0,
                    mid0,
                    end0,
                    other,
                    pts1,
                    mid1,
                    end1,
                    overlap_tolerance,
                    on_overlap,
                );
            }
        }
    }
}

impl<C: Copy> Copy for MonotoneChainSpan<C> {}

/// A monotone chain of consecutive line segments in a [`CoordinateSequence`]
/// (`geos::index::chain::MonotoneChain`).
///
/// Within a monotone chain:
/// - consecutive segments all lie in the same Cartesian quadrant, so segments
///   never self-intersect; and
/// - the bounding envelope of any contiguous subchain equals the bounding
///   envelope of its two endpoints, enabling logarithmic-time binary search for
///   envelope selection and chain-pair overlap queries.
#[derive(Debug, Clone)]
pub struct MonotoneChain<'a, C = ()> {
    pts: &'a CoordinateSequence,
    span: MonotoneChainSpan<C>,
}

impl<'a, C> MonotoneChain<'a, C> {
    /// Creates a new [`MonotoneChain`] referencing `pts[start..=end]` with
    /// associated `context`.
    #[inline]
    pub fn new(pts: &'a CoordinateSequence, start: usize, end: usize, context: C) -> Self {
        let span = MonotoneChainSpan::new(pts, start, end, context);
        Self { pts, span }
    }

    /// Returns the cached bounding envelope of this chain
    /// (`MonotoneChain::getEnvelope()`).
    #[inline]
    pub fn envelope(&self) -> &Envelope {
        self.span.envelope()
    }

    /// Alias for [`Self::envelope`] matching C++ GEOS naming.
    #[inline]
    pub fn get_envelope(&self) -> &Envelope {
        self.span.envelope()
    }

    /// Returns the bounding envelope of this chain expanded by
    /// `expansion_distance` when `expansion_distance > 0.0`
    /// (`MonotoneChain::getEnvelope(double)`).
    #[inline]
    pub fn envelope_expanded(&self, expansion_distance: f64) -> Envelope {
        self.span.envelope_expanded(expansion_distance)
    }

    /// Returns the start vertex index of this chain in the backing
    /// [`CoordinateSequence`] (`MonotoneChain::getStartIndex`).
    #[inline]
    pub fn start_index(&self) -> usize {
        self.span.start_index()
    }

    /// Alias for [`Self::start_index`] matching C++ GEOS naming.
    #[inline]
    pub fn get_start_index(&self) -> usize {
        self.span.start_index()
    }

    /// Returns the end vertex index of this chain in the backing
    /// [`CoordinateSequence`] (`MonotoneChain::getEndIndex`).
    #[inline]
    pub fn end_index(&self) -> usize {
        self.span.end_index()
    }

    /// Alias for [`Self::end_index`] matching C++ GEOS naming.
    #[inline]
    pub fn get_end_index(&self) -> usize {
        self.span.end_index()
    }

    /// Returns a reference to the backing [`CoordinateSequence`].
    #[inline]
    pub fn points(&self) -> &'a CoordinateSequence {
        self.pts
    }

    /// Returns a reference to the underlying lifetime-free [`MonotoneChainSpan`].
    #[inline]
    pub fn span(&self) -> &MonotoneChainSpan<C> {
        &self.span
    }

    /// Returns a reference to the user-defined context attached to this chain
    /// (`MonotoneChain::getContext`).
    #[inline]
    pub fn context(&self) -> &C {
        self.span.context()
    }

    /// Alias for [`Self::context`] matching C++ GEOS naming.
    #[inline]
    pub fn get_context(&self) -> &C {
        self.span.context()
    }

    /// Returns the [`LineSegment`] starting at vertex `index`.
    #[inline]
    pub fn line_segment(&self, index: usize) -> LineSegment {
        self.span.line_segment(self.pts, index)
    }

    /// Populates `ls` with the points of the segment starting at `index`
    /// (`MonotoneChain::getLineSegment`).
    #[inline]
    pub fn get_line_segment(&self, index: usize, ls: &mut LineSegment) {
        self.span.get_line_segment(self.pts, index, ls);
    }

    /// Returns a newly allocated [`CoordinateSequence`] containing the
    /// coordinates forming this chain (`MonotoneChain::getCoordinates`).
    pub fn coordinates(&self) -> CoordinateSequence {
        self.span.coordinates(self.pts)
    }

    /// Determines all line segments in this chain whose envelopes overlap
    /// `search_env`, and invokes `action` on each (`MonotoneChain::select`).
    pub fn select<A>(&self, search_env: &Envelope, action: &mut A)
    where
        A: MonotoneChainSelectAction<C> + ?Sized,
    {
        self.span.select_with(self.pts, search_env, |_, start| {
            action.select(self, start);
        });
    }

    /// Convenience closure wrapper around [`Self::select`].
    pub fn select_with<F>(&self, search_env: &Envelope, mut f: F)
    where
        F: FnMut(&Self, usize),
    {
        self.span.select_with(self.pts, search_env, |_, start| {
            f(self, start);
        });
    }

    /// Determines all pairs of segments between `self` and `other` whose
    /// envelopes overlap, invoking `action` on each pair
    /// (`MonotoneChain::computeOverlaps(mc, mco)`).
    pub fn compute_overlaps<C2, A>(&self, other: &MonotoneChain<'_, C2>, action: &mut A)
    where
        A: MonotoneChainOverlapAction<C, C2> + ?Sized,
    {
        self.compute_overlaps_with_tolerance(other, 0.0, action);
    }

    /// Determines all pairs of segments between `self` and `other` whose
    /// envelopes overlap within `overlap_tolerance`, invoking `action` on each
    /// pair (`MonotoneChain::computeOverlaps(mc, overlapTolerance, mco)`).
    pub fn compute_overlaps_with_tolerance<C2, A>(
        &self,
        other: &MonotoneChain<'_, C2>,
        overlap_tolerance: f64,
        action: &mut A,
    ) where
        A: MonotoneChainOverlapAction<C, C2> + ?Sized,
    {
        self.span.compute_overlaps_with(
            self.pts,
            &other.span,
            other.pts,
            overlap_tolerance,
            |_, start0, _, start1| {
                action.overlap(self, start0, other, start1);
            },
        );
    }

    /// Convenience closure wrapper around [`Self::compute_overlaps`].
    pub fn compute_overlaps_with<C2, F>(&self, other: &MonotoneChain<'_, C2>, mut f: F)
    where
        F: FnMut(&Self, usize, &MonotoneChain<'_, C2>, usize),
    {
        self.span.compute_overlaps_with(
            self.pts,
            &other.span,
            other.pts,
            0.0,
            |_, start0, _, start1| {
                f(self, start0, other, start1);
            },
        );
    }

    /// Convenience closure wrapper around [`Self::compute_overlaps_with_tolerance`].
    pub fn compute_overlaps_with_tolerance_fn<C2, F>(
        &self,
        other: &MonotoneChain<'_, C2>,
        overlap_tolerance: f64,
        mut f: F,
    ) where
        F: FnMut(&Self, usize, &MonotoneChain<'_, C2>, usize),
    {
        self.span.compute_overlaps_with(
            self.pts,
            &other.span,
            other.pts,
            overlap_tolerance,
            |_, start0, _, start1| {
                f(self, start0, other, start1);
            },
        );
    }
}

impl<C: Copy> Copy for MonotoneChain<'_, C> {}

/// Action for internal-iterator envelope select queries on a [`MonotoneChain`]
/// (`geos::index::chain::MonotoneChainSelectAction`).
pub trait MonotoneChainSelectAction<C = ()> {
    /// Invoked with the chain and starting vertex index of a selected segment.
    ///
    /// By default extracts the [`LineSegment`] and forwards to
    /// [`Self::select_segment`].
    #[inline]
    fn select(&mut self, mc: &MonotoneChain<'_, C>, start: usize) {
        let seg = mc.line_segment(start);
        self.select_segment(&seg);
    }

    /// Convenience callback receiving the selected [`LineSegment`].
    #[inline]
    fn select_segment(&mut self, _seg: &LineSegment) {}
}

impl<C, A: MonotoneChainSelectAction<C> + ?Sized> MonotoneChainSelectAction<C> for &mut A {
    #[inline]
    fn select(&mut self, mc: &MonotoneChain<'_, C>, start: usize) {
        (**self).select(mc, start);
    }

    #[inline]
    fn select_segment(&mut self, seg: &LineSegment) {
        (**self).select_segment(seg);
    }
}

/// Closure adapter implementing [`MonotoneChainSelectAction`] by receiving
/// `(&MonotoneChain<'_, C>, usize)`.
#[derive(Debug, Clone)]
pub struct FnSelectAction<F>(pub F);

impl<F> FnSelectAction<F> {
    /// Wraps closure `f` as a [`MonotoneChainSelectAction`].
    #[inline]
    pub const fn new(f: F) -> Self {
        Self(f)
    }
}

impl<C, F: FnMut(&MonotoneChain<'_, C>, usize)> MonotoneChainSelectAction<C> for FnSelectAction<F> {
    #[inline]
    fn select(&mut self, mc: &MonotoneChain<'_, C>, start: usize) {
        (self.0)(mc, start);
    }
}

/// Closure adapter implementing [`MonotoneChainSelectAction`] by receiving
/// `&LineSegment`.
#[derive(Debug, Clone)]
pub struct FnSelectSegmentAction<F>(pub F);

impl<F> FnSelectSegmentAction<F> {
    /// Wraps closure `f` as a [`MonotoneChainSelectAction`].
    #[inline]
    pub const fn new(f: F) -> Self {
        Self(f)
    }
}

impl<C, F: FnMut(&LineSegment)> MonotoneChainSelectAction<C> for FnSelectSegmentAction<F> {
    #[inline]
    fn select_segment(&mut self, seg: &LineSegment) {
        (self.0)(seg);
    }
}

/// Action for internal-iterator overlap queries on two [`MonotoneChain`]s
/// (`geos::index::chain::MonotoneChainOverlapAction`).
pub trait MonotoneChainOverlapAction<C1 = (), C2 = C1> {
    /// Invoked with the two overlapping chains and the starting vertex indices
    /// of the overlapping segments.
    ///
    /// By default extracts both [`LineSegment`]s and forwards to
    /// [`Self::overlap_segments`].
    #[inline]
    fn overlap(
        &mut self,
        mc1: &MonotoneChain<'_, C1>,
        start1: usize,
        mc2: &MonotoneChain<'_, C2>,
        start2: usize,
    ) {
        let seg1 = mc1.line_segment(start1);
        let seg2 = mc2.line_segment(start2);
        self.overlap_segments(&seg1, &seg2);
    }

    /// Convenience callback receiving the overlapping [`LineSegment`] pair.
    #[inline]
    fn overlap_segments(&mut self, _seg1: &LineSegment, _seg2: &LineSegment) {}
}

impl<C1, C2, A: MonotoneChainOverlapAction<C1, C2> + ?Sized> MonotoneChainOverlapAction<C1, C2>
    for &mut A
{
    #[inline]
    fn overlap(
        &mut self,
        mc1: &MonotoneChain<'_, C1>,
        start1: usize,
        mc2: &MonotoneChain<'_, C2>,
        start2: usize,
    ) {
        (**self).overlap(mc1, start1, mc2, start2);
    }

    #[inline]
    fn overlap_segments(&mut self, seg1: &LineSegment, seg2: &LineSegment) {
        (**self).overlap_segments(seg1, seg2);
    }
}

/// Closure adapter implementing [`MonotoneChainOverlapAction`] by receiving
/// `(&MonotoneChain<'_, C1>, usize, &MonotoneChain<'_, C2>, usize)`.
#[derive(Debug, Clone)]
pub struct FnOverlapAction<F>(pub F);

impl<F> FnOverlapAction<F> {
    /// Wraps closure `f` as a [`MonotoneChainOverlapAction`].
    #[inline]
    pub const fn new(f: F) -> Self {
        Self(f)
    }
}

impl<C1, C2, F> MonotoneChainOverlapAction<C1, C2> for FnOverlapAction<F>
where
    F: FnMut(&MonotoneChain<'_, C1>, usize, &MonotoneChain<'_, C2>, usize),
{
    #[inline]
    fn overlap(
        &mut self,
        mc1: &MonotoneChain<'_, C1>,
        start1: usize,
        mc2: &MonotoneChain<'_, C2>,
        start2: usize,
    ) {
        (self.0)(mc1, start1, mc2, start2);
    }
}

/// Closure adapter implementing [`MonotoneChainOverlapAction`] by receiving
/// `(&LineSegment, &LineSegment)`.
#[derive(Debug, Clone)]
pub struct FnOverlapSegmentsAction<F>(pub F);

impl<F> FnOverlapSegmentsAction<F> {
    /// Wraps closure `f` as a [`MonotoneChainOverlapAction`].
    #[inline]
    pub const fn new(f: F) -> Self {
        Self(f)
    }
}

impl<C1, C2, F: FnMut(&LineSegment, &LineSegment)> MonotoneChainOverlapAction<C1, C2>
    for FnOverlapSegmentsAction<F>
{
    #[inline]
    fn overlap_segments(&mut self, seg1: &LineSegment, seg2: &LineSegment) {
        (self.0)(seg1, seg2);
    }
}

/// Constructs [`MonotoneChain`]s and [`MonotoneChainSpan`]s for a
/// [`CoordinateSequence`] (`geos::index::chain::MonotoneChainBuilder`).
pub struct MonotoneChainBuilder;

impl MonotoneChainBuilder {
    /// Computes the monotone chains for `pts`, attaching `context` to each chain
    /// (`MonotoneChainBuilder::getChains`).
    pub fn get_chains<'a, C: Clone>(
        pts: &'a CoordinateSequence,
        context: C,
    ) -> Vec<MonotoneChain<'a, C>> {
        let mut out = Vec::new();
        Self::get_chains_into(pts, context, &mut out);
        out
    }

    /// Appends the monotone chains for `pts` into `mc_list`, attaching `context`
    /// to each chain (`MonotoneChainBuilder::getChains`).
    pub fn get_chains_into<'a, C: Clone>(
        pts: &'a CoordinateSequence,
        context: C,
        mc_list: &mut Vec<MonotoneChain<'a, C>>,
    ) {
        Self::build_ranges(pts, |start, end| {
            mc_list.push(MonotoneChain::new(pts, start, end, context.clone()));
        });
    }

    /// Computes lifetime-free [`MonotoneChainSpan`]s for `pts`, attaching
    /// `context` to each span.
    pub fn get_chain_spans<C: Clone>(
        pts: &CoordinateSequence,
        context: C,
    ) -> Vec<MonotoneChainSpan<C>> {
        let mut out = Vec::new();
        Self::get_chain_spans_into(pts, context, &mut out);
        out
    }

    /// Appends lifetime-free [`MonotoneChainSpan`]s for `pts` into `span_list`.
    pub fn get_chain_spans_into<C: Clone>(
        pts: &CoordinateSequence,
        context: C,
        span_list: &mut Vec<MonotoneChainSpan<C>>,
    ) {
        Self::build_ranges(pts, |start, end| {
            span_list.push(MonotoneChainSpan::new(pts, start, end, context.clone()));
        });
    }

    /// Computes the `(start, end)` inclusive vertex index ranges of all monotone
    /// chains in `pts`.
    pub fn get_chain_start_indices(pts: &CoordinateSequence) -> Vec<usize> {
        let mut indices = Vec::new();
        Self::build_ranges(pts, |start, end| {
            if indices.is_empty() {
                indices.push(start);
            }
            if indices.last().copied() != Some(end) || start == end {
                indices.push(end);
            }
        });
        indices
    }

    /// Core monotone-chain partitioning loop matching `ChainBuilder` in
    /// `MonotoneChainBuilder.cpp`.
    fn build_ranges<F: FnMut(usize, usize)>(pts: &CoordinateSequence, mut emit: F) {
        let n = pts.len();
        if n == 0 {
            return;
        }

        let mut prev = pts.get_xy(0);
        let mut quadrant: Option<Quadrant> = None;
        let mut start: usize = 0;

        for i in 1..n {
            let curr = pts.get_xy(i);
            if let Ok(curr_quad) = Quadrant::from_coords(&prev, &curr) {
                match quadrant {
                    None => quadrant = Some(curr_quad),
                    Some(q) if q != curr_quad => {
                        let chain_end = i - 1;
                        emit(start, chain_end);
                        start = chain_end;
                        quadrant = Some(curr_quad);
                    }
                    Some(_) => {}
                }
            }
            prev = curr;
        }

        let chain_end = n - 1;
        emit(start, chain_end);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::Coordinate;

    fn make_seq(coords: &[(f64, f64)]) -> CoordinateSequence {
        let xy: Vec<CoordinateXY> = coords
            .iter()
            .map(|&(x, y)| CoordinateXY::new(x, y))
            .collect();
        CoordinateSequence::from_xy(&xy)
    }

    #[test]
    fn builder_empty_single_and_repeated_points() {
        // Empty sequence -> 0 chains
        let empty = CoordinateSequence::xy(0);
        assert!(MonotoneChainBuilder::get_chains(&empty, ()).is_empty());

        // Single point -> 1 degenerate chain (0, 0); select/overlap are no-ops
        let single = make_seq(&[(1.0, 2.0)]);
        let chains = MonotoneChainBuilder::get_chains(&single, 7usize);
        assert_eq!(chains.len(), 1);
        assert_eq!(chains[0].start_index(), 0);
        assert_eq!(chains[0].end_index(), 0);
        assert_eq!(*chains[0].context(), 7);
        assert_eq!(*chains[0].envelope(), Envelope::from_xy(1.0, 1.0, 2.0, 2.0));

        let mut select_count = 0;
        chains[0].select_with(&Envelope::from_xy(0.0, 10.0, 0.0, 10.0), |_, _| {
            select_count += 1;
        });
        assert_eq!(select_count, 0);

        let mut overlap_count = 0;
        chains[0].compute_overlaps_with(&chains[0], |_, _, _, _| {
            overlap_count += 1;
        });
        assert_eq!(overlap_count, 0);

        // Two identical points -> 1 chain (0, 1)
        let dup = make_seq(&[(3.0, 4.0), (3.0, 4.0)]);
        let dup_chains = MonotoneChainBuilder::get_chains(&dup, ());
        assert_eq!(dup_chains.len(), 1);
        assert_eq!(dup_chains[0].start_index(), 0);
        assert_eq!(dup_chains[0].end_index(), 1);
    }

    #[test]
    fn builder_partitions_by_quadrant_and_handles_repeated_turn_vertex() {
        // NE (0->1->2), repeated vertex at 2==3, SE (3->4->5), SW (5->6), NW (6->7)
        let seq = make_seq(&[
            (0.0, 0.0),
            (1.0, 1.0),
            (2.0, 2.0),
            (2.0, 2.0),
            (3.0, 1.0),
            (4.0, 0.0),
            (3.0, -1.0),
            (2.0, 0.0),
        ]);
        let chains = MonotoneChainBuilder::get_chains(&seq, "ring");
        let ranges: Vec<(usize, usize)> = chains
            .iter()
            .map(|c| (c.start_index(), c.end_index()))
            .collect();
        assert_eq!(ranges, vec![(0, 3), (3, 5), (5, 6), (6, 7)]);

        // Verify subsequence coordinates match each chain's range
        let sub = chains[1].coordinates();
        assert_eq!(sub.len(), 3);
        assert_eq!(sub.get_xy(0), CoordinateXY::new(2.0, 2.0));
        assert_eq!(sub.get_xy(1), CoordinateXY::new(3.0, 1.0));
        assert_eq!(sub.get_xy(2), CoordinateXY::new(4.0, 0.0));
    }

    #[test]
    fn builder_closed_square_has_four_chains() {
        let sq = make_seq(&[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 10.0),
            (0.0, 10.0),
            (0.0, 0.0),
        ]);
        // (0,0)->(10,0): NE (dx>0, dy=0)
        // (10,0)->(10,10): NE (dx=0, dy>0) -> stays in same chain (0..=2)!
        // (10,10)->(0,10): NW (dx<0, dy=0) -> chain (2..=3)
        // (0,10)->(0,0): SE (dx=0, dy<0) -> chain (3..=4)
        let chains = MonotoneChainBuilder::get_chains(&sq, ());
        let ranges: Vec<(usize, usize)> = chains
            .iter()
            .map(|c| (c.start_index(), c.end_index()))
            .collect();
        assert_eq!(ranges, vec![(0, 2), (2, 3), (3, 4)]);
    }

    #[test]
    fn select_matches_brute_force_and_preserves_z() {
        let coords: Vec<Coordinate> = (0..100)
            .map(|i| {
                let x = i as f64;
                let y = x * 0.5;
                let z = x * 10.0;
                Coordinate::new_xyz(x, y, z)
            })
            .collect();
        let seq = CoordinateSequence::from_xyz_explicit(&coords);
        let chains = MonotoneChainBuilder::get_chains(&seq, 42u32);
        assert_eq!(chains.len(), 1);
        let mc = &chains[0];

        let query = Envelope::from_xy(20.5, 35.5, 10.0, 18.0);

        let mut selected_indices = Vec::new();
        let mut action = FnSelectAction::new(|c: &MonotoneChain<'_, u32>, idx: usize| {
            assert_eq!(*c.context(), 42);
            selected_indices.push(idx);
        });
        mc.select(&query, &mut action);

        // Also test segment-level action and verify Z preservation
        let mut selected_segs = Vec::new();
        let mut seg_action = FnSelectSegmentAction::new(|seg: &LineSegment| {
            selected_segs.push(*seg);
        });
        mc.select(&query, &mut seg_action);
        assert_eq!(selected_segs.len(), selected_indices.len());
        for (&idx, seg) in selected_indices.iter().zip(selected_segs.iter()) {
            assert_eq!(seg.p0.x, idx as f64);
            assert_eq!(seg.p0.z, (idx as f64) * 10.0);
            assert_eq!(seg.p1.z, ((idx + 1) as f64) * 10.0);
        }

        // Compare against brute force: every segment whose envelope intersects query must be selected
        for i in 0..seq.len() - 1 {
            let p0 = seq.get_xy(i);
            let p1 = seq.get_xy(i + 1);
            if query.intersects_segment_bounds(&p0, &p1) {
                assert!(
                    selected_indices.contains(&i),
                    "missing intersecting segment {i}"
                );
            }
        }
        // Binary search should prune most of the 99 segments
        assert!(selected_indices.len() < 30);
    }

    #[test]
    fn compute_overlaps_matches_brute_force_with_and_without_tolerance() {
        // Two crossing zig-zag chains
        let pts_a: Vec<(f64, f64)> = (0..50)
            .map(|i| {
                let t = i as f64;
                (t, (t * 0.3).sin() * 10.0 + t * 0.2)
            })
            .collect();
        let pts_b: Vec<(f64, f64)> = (0..50)
            .map(|i| {
                let t = i as f64;
                (t, 12.0 - t * 0.2 + (t * 0.25).cos() * 4.0)
            })
            .collect();
        let seq_a = make_seq(&pts_a);
        let seq_b = make_seq(&pts_b);

        let chains_a = MonotoneChainBuilder::get_chains(&seq_a, 0usize);
        let chains_b = MonotoneChainBuilder::get_chains(&seq_b, 1usize);

        for tol in [0.0, 0.5, 3.0] {
            let mut found = std::collections::BTreeSet::new();
            let mut action = FnOverlapAction::new(
                |mc1: &MonotoneChain<'_, usize>,
                 s1: usize,
                 mc2: &MonotoneChain<'_, usize>,
                 s2: usize| {
                    assert_eq!(*mc1.context(), 0);
                    assert_eq!(*mc2.context(), 1);
                    let p0 = mc1.points().get_xy(s1);
                    let p1 = mc1.points().get_xy(s1 + 1);
                    let q0 = mc2.points().get_xy(s2);
                    let q1 = mc2.points().get_xy(s2 + 1);
                    if subchain_overlaps(&p0, &p1, &q0, &q1, tol) {
                        found.insert((s1, s2));
                    }
                },
            );

            for ca in &chains_a {
                let env_a = ca.envelope_expanded(tol);
                for cb in &chains_b {
                    if env_a.intersects(cb.envelope()) {
                        ca.compute_overlaps_with_tolerance(cb, tol, &mut action);
                    }
                }
            }

            let mut expected = std::collections::BTreeSet::new();
            for i in 0..seq_a.len() - 1 {
                let p0 = seq_a.get_xy(i);
                let p1 = seq_a.get_xy(i + 1);
                for j in 0..seq_b.len() - 1 {
                    let q0 = seq_b.get_xy(j);
                    let q1 = seq_b.get_xy(j + 1);
                    if subchain_overlaps(&p0, &p1, &q0, &q1, tol) {
                        expected.insert((i, j));
                    }
                }
            }

            assert_eq!(found, expected, "mismatch for tolerance={tol}");
        }
    }

    #[test]
    fn overlap_segments_convenience_action_and_span_api() {
        let seq_a = make_seq(&[(0.0, 0.0), (5.0, 5.0), (10.0, 10.0)]);
        let seq_b = make_seq(&[(0.0, 10.0), (5.0, 5.0), (10.0, 0.0)]);

        let chains_a = MonotoneChainBuilder::get_chains(&seq_a, ());
        let chains_b = MonotoneChainBuilder::get_chains(&seq_b, ());
        assert_eq!(chains_a.len(), 1);
        assert_eq!(chains_b.len(), 1);

        let mut pairs = Vec::new();
        let mut action = FnOverlapSegmentsAction::new(|s1: &LineSegment, s2: &LineSegment| {
            pairs.push((*s1, *s2));
        });
        chains_a[0].compute_overlaps(&chains_b[0], &mut action);
        // All 4 segment combinations touch at (5,5), so all 4 envelopes overlap
        assert_eq!(pairs.len(), 4);

        // Lifetime-free span API produces identical pairs
        let spans_a = MonotoneChainBuilder::get_chain_spans(&seq_a, 10u8);
        let spans_b = MonotoneChainBuilder::get_chain_spans(&seq_b, 20u8);
        let mut span_pairs = Vec::new();
        spans_a[0].compute_overlaps_with(&seq_a, &spans_b[0], &seq_b, 0.0, |sa, idx0, sb, idx1| {
            assert_eq!(*sa.context(), 10);
            assert_eq!(*sb.context(), 20);
            span_pairs.push((idx0, idx1));
        });
        assert_eq!(span_pairs, vec![(0, 0), (0, 1), (1, 0), (1, 1)]);
    }

    #[test]
    fn envelope_expanded_does_not_mutate_cached_envelope() {
        let seq = make_seq(&[(1.0, 2.0), (4.0, 6.0)]);
        let mc = MonotoneChain::new(&seq, 0, 1, ());
        assert_eq!(*mc.envelope(), Envelope::from_xy(1.0, 4.0, 2.0, 6.0));
        assert_eq!(
            mc.envelope_expanded(2.5),
            Envelope::from_xy(-1.5, 6.5, -0.5, 8.5)
        );
        // Negative or zero expansion returns unexpanded envelope
        assert_eq!(mc.envelope_expanded(0.0), *mc.envelope());
        assert_eq!(mc.envelope_expanded(-5.0), *mc.envelope());
        // Original cached envelope unchanged
        assert_eq!(*mc.envelope(), Envelope::from_xy(1.0, 4.0, 2.0, 6.0));
    }
}
