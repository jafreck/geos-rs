//! Exact snap-rounding point snapper, intersector, and noders matching GEOS 3.15.1:
//! - [`MCIndexPointSnapper`] (`include/geos/noding/snapround/MCIndexPointSnapper.h`,
//!   `src/noding/snapround/MCIndexPointSnapper.cpp`)
//! - [`MCIndexSnapRounder`] (`include/geos/noding/snapround/MCIndexSnapRounder.h`,
//!   `src/noding/snapround/MCIndexSnapRounder.cpp`)
//! - [`SnapRoundingIntersectionAdder`] (`include/geos/noding/snapround/SnapRoundingIntersectionAdder.h`,
//!   `src/noding/snapround/SnapRoundingIntersectionAdder.cpp`)
//! - [`SnapRoundingNoder`] (`include/geos/noding/snapround/SnapRoundingNoder.h`,
//!   `src/noding/snapround/SnapRoundingNoder.cpp`)

use std::sync::Arc;

use crate::algorithm::LineIntersector;
use crate::core::{
    Coordinate, CoordinateSequence, CoordinateXY, CoordinateXYZM, Distance, Envelope, GeosError,
    GeosResult, PrecisionModel,
};
use crate::index::{MonotoneChainSpan, TemplateSTRtree};

use crate::noding::intersector::{IntersectionFinderAdder, SegmentIntersector};
use crate::noding::mc_index_noder::MCIndexNoder;
use crate::noding::noders::Noder;
use crate::noding::segment_string::{
    NodablePath, NodableSegmentString, NodedSegmentString, PathString, SegmentString,
};
use crate::noding::snapround::hot_pixel::{HotPixel, HotPixelIndex};

// ============================================================================
// MCIndexPointSnapper
// ============================================================================

/// Snaps all [`NodedSegmentString`] segments indexed by [`MonotoneChainSpan`]s
/// in a [`TemplateSTRtree`] to a given [`HotPixel`]
/// (`geos::noding::snapround::MCIndexPointSnapper`).
#[derive(Debug)]
pub struct MCIndexPointSnapper<'a> {
    index: &'a TemplateSTRtree<usize>,
    mono_chains: &'a [MonotoneChainSpan<usize>],
}

impl<'a> MCIndexPointSnapper<'a> {
    /// Expansion factor applied to a hot pixel's envelope when querying the
    /// spatial index (`MCIndexPointSnapper::SAFE_ENV_EXPANSION_FACTOR = 0.75`).
    pub const SAFE_ENV_EXPANSION_FACTOR: f64 = 0.75;

    /// Creates an `MCIndexPointSnapper` referencing an already-built monotone
    /// chain spatial index and its monotone chain spans.
    #[inline]
    pub const fn new(
        index: &'a TemplateSTRtree<usize>,
        mono_chains: &'a [MonotoneChainSpan<usize>],
    ) -> Self {
        Self { index, mono_chains }
    }

    /// Creates an `MCIndexPointSnapper` referencing the monotone chain index
    /// built by an [`MCIndexNoder`].
    #[inline]
    pub fn from_noder<I>(noder: &'a MCIndexNoder<I>) -> Self {
        Self::new(noder.index(), noder.monotone_chains())
    }

    /// Computes the safely expanded query [`Envelope`] around `hp`
    /// (`MCIndexPointSnapper::getSafeEnvelope`).
    #[inline]
    pub fn get_safe_envelope(hp: &HotPixel) -> Envelope {
        let safe_tolerance = Self::SAFE_ENV_EXPANSION_FACTOR / hp.scale_factor();
        let mut safe_env = Envelope::from_coord(hp.coordinate());
        safe_env.expand_by_distance(safe_tolerance);
        safe_env
    }

    /// Convenience instance method delegating to [`Self::get_safe_envelope`].
    #[inline]
    pub fn safe_envelope(&self, hp: &HotPixel) -> Envelope {
        Self::get_safe_envelope(hp)
    }

    /// Snaps (nodes) all interacting segments in `seg_strings` to `hot_pixel`,
    /// returning `true` if at least one node was added.
    #[inline]
    pub fn snap(
        &self,
        hot_pixel: &HotPixel,
        seg_strings: &mut [NodedSegmentString],
    ) -> GeosResult<bool> {
        self.snap_with_parent(hot_pixel, seg_strings, None)
    }

    /// Snaps (nodes) all interacting segments in `seg_strings` to `hot_pixel`.
    ///
    /// When `parent` is `Some((parent_ss_idx, vertex_idx))`, segments on
    /// `seg_strings[parent_ss_idx]` that have `vertex_idx` as an endpoint are
    /// skipped to avoid over-noding vertices against their own incident segments.
    ///
    /// Returns `true` if at least one node was added for `hot_pixel`.
    pub fn snap_with_parent(
        &self,
        hot_pixel: &HotPixel,
        seg_strings: &mut [NodedSegmentString],
        parent: Option<(usize, usize)>,
    ) -> GeosResult<bool> {
        let pixel_env = Self::get_safe_envelope(hot_pixel);
        let mut is_node_added = false;
        let mut err: Option<GeosError> = None;

        self.index.query_built_while(&pixel_env, |&mc_idx| {
            let mc = &self.mono_chains[mc_idx];
            let ss_idx = *mc.context();
            let coords = Arc::clone(seg_strings[ss_idx].coordinates());

            mc.select_with(&coords, &pixel_env, |_, start_index| {
                if err.is_some() {
                    return;
                }
                if let Some((parent_ss_idx, vertex_idx)) = parent {
                    if parent_ss_idx == ss_idx
                        && (start_index == vertex_idx || start_index + 1 == vertex_idx)
                    {
                        return;
                    }
                }
                let p0 = coords.get_xy(start_index);
                let p1 = coords.get_xy(start_index + 1);
                if hot_pixel.intersects(&p0, &p1) {
                    match seg_strings[ss_idx].add_intersection(*hot_pixel.coordinate(), start_index)
                    {
                        Ok(()) => is_node_added = true,
                        Err(e) => err = Some(e),
                    }
                }
            });

            err.is_none()
        });

        if let Some(e) = err {
            return Err(e);
        }
        Ok(is_node_added)
    }
}

// ============================================================================
// MCIndexSnapRounder
// ============================================================================

/// Uses Snap Rounding with a monotone-chain spatial index to compute a rounded,
/// fully noded arrangement from a set of [`NodedSegmentString`]s whose vertices
/// already lie on the fixed precision grid (`geos::noding::snapround::MCIndexSnapRounder`).
#[derive(Debug)]
pub struct MCIndexSnapRounder {
    pm: PrecisionModel,
    scale_factor: f64,
    noded_seg_strings: Vec<NodedSegmentString>,
}

impl MCIndexSnapRounder {
    /// Creates an `MCIndexSnapRounder` for the given fixed [`PrecisionModel`].
    #[inline]
    pub fn new(pm: PrecisionModel) -> Self {
        Self {
            pm,
            scale_factor: pm.scale(),
            noded_seg_strings: Vec::new(),
        }
    }

    /// Returns the configured [`PrecisionModel`].
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        &self.pm
    }

    /// Returns the grid scale factor (`precision_model().scale()`).
    #[inline]
    pub const fn scale_factor(&self) -> f64 {
        self.scale_factor
    }

    fn find_interior_intersections(
        &self,
        noder: &mut MCIndexNoder,
        seg_strings: &mut [NodedSegmentString],
    ) -> GeosResult<Vec<Coordinate>> {
        let mut int_finder = IntersectionFinderAdder::with_precision_model(self.pm);
        noder.compute_nodes_in_place(seg_strings, &mut int_finder)?;
        Ok(int_finder.into_interior_intersections())
    }

    fn compute_intersection_snaps(
        &self,
        point_snapper: &MCIndexPointSnapper<'_>,
        seg_strings: &mut [NodedSegmentString],
        snap_pts: &[Coordinate],
    ) -> GeosResult<()> {
        for &snap_pt in snap_pts {
            let hot_pixel = HotPixel::new(snap_pt, self.scale_factor)?;
            point_snapper.snap(&hot_pixel, seg_strings)?;
        }
        Ok(())
    }

    /// Computes nodes introduced by snapping segments to vertices of other
    /// segments using `point_snapper`.
    pub fn compute_vertex_snaps_with(
        &self,
        point_snapper: &MCIndexPointSnapper<'_>,
        seg_strings: &mut [NodedSegmentString],
    ) -> GeosResult<()> {
        for ss_idx in 0..seg_strings.len() {
            let pts0 = Arc::clone(seg_strings[ss_idx].coordinates());
            let n = pts0.len().saturating_sub(1);
            for i in 0..n {
                let pt = pts0.get_xyz(i);
                let hot_pixel = HotPixel::new(pt, self.scale_factor)?;
                let is_node_added =
                    point_snapper.snap_with_parent(&hot_pixel, seg_strings, Some((ss_idx, i)))?;
                // If a node is created for a vertex, that vertex must be noded too
                if is_node_added {
                    seg_strings[ss_idx].add_intersection(pt, i)?;
                }
            }
        }
        Ok(())
    }
}

impl Noder for MCIndexSnapRounder {
    fn compute_nodes(&mut self, mut input_seg_strings: Vec<NodedSegmentString>) -> GeosResult<()> {
        if !(self.scale_factor > 0.0 && self.scale_factor.is_finite()) {
            return Err(GeosError::illegal_argument("Scale factor must be non-zero"));
        }

        let mut noder = MCIndexNoder::new();
        let intersections = self.find_interior_intersections(&mut noder, &mut input_seg_strings)?;

        let point_snapper = MCIndexPointSnapper::from_noder(&noder);
        self.compute_intersection_snaps(&point_snapper, &mut input_seg_strings, &intersections)?;
        self.compute_vertex_snaps_with(&point_snapper, &mut input_seg_strings)?;

        self.noded_seg_strings = input_seg_strings;
        Ok(())
    }

    fn get_noded_substrings(&mut self) -> GeosResult<Vec<NodedSegmentString>> {
        Ok(NodedSegmentString::get_noded_substrings(
            &mut self.noded_seg_strings,
        ))
    }
}

// ============================================================================
// SnapRoundingIntersectionAdder
// ============================================================================

/// Finds full-precision interior intersections (and near-vertex-to-interior
/// approaches within `nearness_tol`) between segments that will be snap-rounded,
/// adding them as nodes and recording them for [`HotPixel`] creation
/// (`geos::noding::snapround::SnapRoundingIntersectionAdder`).
#[derive(Debug, Clone)]
pub struct SnapRoundingIntersectionAdder {
    li: LineIntersector,
    intersections: CoordinateSequence,
    nearness_tol: f64,
}

impl SnapRoundingIntersectionAdder {
    /// Creates a `SnapRoundingIntersectionAdder` with the given vertex-segment
    /// nearness tolerance `nearness_tol`.
    #[inline]
    pub fn new(nearness_tol: f64) -> Self {
        Self {
            li: LineIntersector::new(),
            intersections: CoordinateSequence::xyzm(0),
            nearness_tol,
        }
    }

    /// Returns the configured vertex-to-segment nearness tolerance.
    #[inline]
    pub const fn nearness_tolerance(&self) -> f64 {
        self.nearness_tol
    }

    /// Returns a reference to the recorded intersection coordinates (`XYZM`).
    #[inline]
    pub const fn intersections(&self) -> &CoordinateSequence {
        &self.intersections
    }

    /// Consumes this adder and returns the recorded intersection coordinates (`XYZM`).
    #[inline]
    pub fn into_intersections(self) -> CoordinateSequence {
        self.intersections
    }

    /// Takes the recorded intersection coordinates, leaving an empty sequence in place.
    #[inline]
    pub fn take_intersections(&mut self) -> CoordinateSequence {
        std::mem::replace(&mut self.intersections, CoordinateSequence::xyzm(0))
    }

    #[inline]
    fn is_near_segment_interior(
        &self,
        p: &CoordinateXY,
        p0: &CoordinateXY,
        p1: &CoordinateXY,
    ) -> bool {
        if p.distance(p0) < self.nearness_tol {
            return false;
        }
        if p.distance(p1) < self.nearness_tol {
            return false;
        }
        let dist_seg = Distance::point_to_segment(p, p0, p1);
        dist_seg < self.nearness_tol
    }

    fn process_near_vertex(
        &mut self,
        seg_strings: &mut [NodedSegmentString],
        pt_ss_idx: usize,
        pt_idx: usize,
        seg_ss_idx: usize,
        seg_idx: usize,
    ) -> GeosResult<()> {
        let pt = seg_strings[pt_ss_idx].coordinate_xy(pt_idx);
        let seg0 = seg_strings[seg_ss_idx].coordinate_xy(seg_idx);
        let seg1 = seg_strings[seg_ss_idx].coordinate_xy(seg_idx + 1);

        if self.is_near_segment_interior(&pt, &seg0, &seg1) {
            let full_pt = seg_strings[pt_ss_idx].coordinate_xyzm(pt_idx);
            self.intersections.push(full_pt);
            seg_strings[seg_ss_idx].add_intersection_xyzm(full_pt, seg_idx)?;
        }
        Ok(())
    }
}

impl SegmentIntersector for SnapRoundingIntersectionAdder {
    fn process_intersections(
        &mut self,
        seg_strings: &mut [NodedSegmentString],
        ss_idx0: usize,
        seg_idx0: usize,
        ss_idx1: usize,
        seg_idx1: usize,
    ) -> GeosResult<()> {
        // Don't bother intersecting a segment with itself
        if ss_idx0 == ss_idx1 && seg_idx0 == seg_idx1 {
            return Ok(());
        }

        {
            let seq0 = seg_strings[ss_idx0].coordinates();
            let seq1 = seg_strings[ss_idx1].coordinates();
            self.li
                .compute_intersection_seq(seq0, seg_idx0, seq1, seg_idx1);
        }

        if self.li.has_intersection() && self.li.is_interior_intersection() {
            for int_index in 0..self.li.get_intersection_num() {
                self.intersections
                    .push(*self.li.get_intersection(int_index));
            }
            seg_strings[ss_idx0].add_intersections(&self.li, seg_idx0, 0)?;
            seg_strings[ss_idx1].add_intersections(&self.li, seg_idx1, 1)?;
            return Ok(());
        }

        // Segments did not actually intersect within orientation index robustness.
        // Treat very near vertex-segment situations as intersections.
        self.process_near_vertex(seg_strings, ss_idx0, seg_idx0, ss_idx1, seg_idx1)?;
        self.process_near_vertex(seg_strings, ss_idx0, seg_idx0 + 1, ss_idx1, seg_idx1)?;
        self.process_near_vertex(seg_strings, ss_idx1, seg_idx1, ss_idx0, seg_idx0)?;
        self.process_near_vertex(seg_strings, ss_idx1, seg_idx1 + 1, ss_idx0, seg_idx0)?;

        Ok(())
    }

    #[inline]
    fn is_done(&self) -> bool {
        false
    }
}

// ============================================================================
// SnapRoundingNoder
// ============================================================================

/// Uses Snap Rounding to compute a grid-rounded, fully noded arrangement from
/// arbitrary (unrounded) [`NodedSegmentString`]s while minimizing unnecessary
/// vertex noding (`geos::noding::snapround::SnapRoundingNoder`).
///
/// Hot pixels are constructed from intersections and input vertices **before**
/// rounding coordinates to the precision grid, preserving topological
/// correctness even when rounding would otherwise shift vertices across edges.
#[derive(Debug, Clone)]
pub struct SnapRoundingNoder {
    pm: PrecisionModel,
    pixel_index: HotPixelIndex,
    snapped_result: Vec<NodedSegmentString>,
}

impl SnapRoundingNoder {
    /// Division factor used to determine nearness distance tolerance for
    /// interior intersection detection (`INTERSECTION_NEARNESS_FACTOR = 100`).
    pub const INTERSECTION_NEARNESS_FACTOR: f64 = 100.0;

    /// Creates a `SnapRoundingNoder` using fixed [`PrecisionModel`] `pm`.
    #[inline]
    pub fn new(pm: PrecisionModel) -> Self {
        Self {
            pm,
            pixel_index: HotPixelIndex::new(pm),
            snapped_result: Vec::new(),
        }
    }

    /// Returns the configured [`PrecisionModel`].
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        &self.pm
    }

    /// Returns a reference to the internal [`HotPixelIndex`].
    #[inline]
    pub const fn pixel_index(&self) -> &HotPixelIndex {
        &self.pixel_index
    }

    fn snap_round(&mut self, mut input_seg_strings: Vec<NodedSegmentString>) -> GeosResult<()> {
        // Determine hot pixels for intersections and vertices BEFORE rounding
        // input lines, to avoid distorting the line arrangement.
        self.add_intersection_pixels(&mut input_seg_strings)?;
        self.add_vertex_pixels(&input_seg_strings)?;

        self.snapped_result = self.compute_snaps(&mut input_seg_strings)?;
        Ok(())
    }

    fn add_intersection_pixels(
        &mut self,
        seg_strings: &mut [NodedSegmentString],
    ) -> GeosResult<()> {
        let tolerance = 1.0 / self.pm.scale() / Self::INTERSECTION_NEARNESS_FACTOR;
        let mut int_adder = SnapRoundingIntersectionAdder::new(tolerance);
        let mut noder = MCIndexNoder::with_tolerance(tolerance);
        noder.compute_nodes_in_place(seg_strings, &mut int_adder)?;
        let int_pts = int_adder.into_intersections();
        self.pixel_index.add_nodes_sequence(&int_pts)
    }

    fn add_vertex_pixels(&mut self, seg_strings: &[NodedSegmentString]) -> GeosResult<()> {
        for nss in seg_strings {
            self.pixel_index.add_sequence(nss.coordinates())?;
        }
        Ok(())
    }

    /// Returns a grid-rounded copy of `pts` with consecutive collapsed duplicate
    /// coordinates removed.
    fn round_sequence(&self, pts: &CoordinateSequence) -> CoordinateSequence {
        let mut round_pts =
            CoordinateSequence::with_zm_capacity(pts.len(), pts.has_z(), pts.has_m());
        for i in 0..pts.len() {
            let mut pt = pts.get_xyzm(i);
            self.pm.make_precise_coord(&mut pt);
            round_pts.push_unique(pt, false);
        }
        round_pts
    }

    fn compute_snaps(
        &mut self,
        seg_strings: &mut [NodedSegmentString],
    ) -> GeosResult<Vec<NodedSegmentString>> {
        let mut snapped = Vec::with_capacity(seg_strings.len());
        for ss in seg_strings.iter_mut() {
            if let Some(snapped_ss) = self.compute_segment_snaps(ss)? {
                snapped.push(snapped_ss);
            }
        }
        // Some vertex hot pixels may have been promoted to nodes during the
        // segment-snapping loop above; add vertex nodes for them now.
        for nss in &mut snapped {
            self.add_vertex_node_snaps(nss)?;
        }
        Ok(snapped)
    }

    /// Adds snapped hot-pixel nodes to a rounded copy of `ss`, returning `None`
    /// if the segment string collapses completely to fewer than 2 distinct
    /// rounded vertices.
    fn compute_segment_snaps(
        &mut self,
        ss: &mut NodedSegmentString,
    ) -> GeosResult<Option<NodedSegmentString>> {
        // Get edge coordinates, including added intersection nodes.
        let pts = ss.noded_coordinates();
        let pts_round = self.round_sequence(&pts);

        // If complete collapse, this edge can be eliminated
        if pts_round.len() <= 1 {
            return Ok(None);
        }

        let mut snap_ss = NodedSegmentString::from_sequence(
            pts_round,
            ss.construct_z(),
            ss.construct_m(),
            ss.data().clone(),
        );

        let mut snap_ss_index = 0usize;
        for i in 0..(pts.len() - 1) {
            let curr_snap = snap_ss.coordinate_xy(snap_ss_index);

            // If the segment has collapsed completely, skip it
            let p1 = pts.get_xy(i + 1);
            let mut p1_round = p1;
            self.pm.make_precise_coord(&mut p1_round);
            if p1_round.equals_2d(&curr_snap) {
                continue;
            }

            let p0 = pts.get_xy(i);

            // Add any HotPixel intersections with the *original* segment to the
            // rounded segment (rounding can move it enough to miss/hit different pixels).
            self.snap_segment(&p0, &p1, &mut snap_ss, snap_ss_index)?;
            snap_ss_index += 1;
        }

        Ok(Some(snap_ss))
    }

    /// Snaps segment `(p0, p1)` (corresponding to `seg_index` in `ss`) to all
    /// intersecting [`HotPixel`]s in `pixel_index`.
    fn snap_segment(
        &mut self,
        p0: &CoordinateXY,
        p1: &CoordinateXY,
        ss: &mut NodedSegmentString,
        seg_index: usize,
    ) -> GeosResult<()> {
        let mut err: Option<GeosError> = None;

        self.pixel_index.query_mut(p0, p1, |hp| {
            if err.is_some() {
                return;
            }
            // If the hot pixel is not a node and contains one of the segment
            // endpoints, that vertex is the source of the hot pixel; avoid
            // over-noding here (if it later becomes a node, add_vertex_node_snaps
            // will add the node).
            if !hp.is_node() && (hp.intersects_point(p0) || hp.intersects_point(p1)) {
                return;
            }
            if hp.intersects(p0, p1) {
                if let Err(e) = ss.add_intersection(*hp.coordinate(), seg_index) {
                    err = Some(e);
                    return;
                }
                hp.set_to_node();
            }
        });

        if let Some(e) = err {
            return Err(e);
        }
        Ok(())
    }

    /// Adds nodes for any interior vertices of `ss` whose hot pixel was marked
    /// as a node during segment snapping.
    fn add_vertex_node_snaps(&self, ss: &mut NodedSegmentString) -> GeosResult<()> {
        let n = ss.size();
        if n <= 2 {
            return Ok(());
        }
        let pts = Arc::clone(ss.coordinates());
        for i in 1..(n - 1) {
            let p0 = pts.get_xyzm(i);
            self.snap_vertex_node(p0, ss, i)?;
        }
        Ok(())
    }

    fn snap_vertex_node(
        &self,
        p0: CoordinateXYZM,
        ss: &mut NodedSegmentString,
        seg_index: usize,
    ) -> GeosResult<()> {
        let mut err: Option<GeosError> = None;

        self.pixel_index.query(&p0, &p0, |hp| {
            if err.is_some() {
                return;
            }
            if hp.is_node() && hp.coordinate().equals_2d(&p0) {
                if let Err(e) = ss.add_intersection_xyzm(p0, seg_index) {
                    err = Some(e);
                }
            }
        });

        if let Some(e) = err {
            return Err(e);
        }
        Ok(())
    }
}

impl Noder for SnapRoundingNoder {
    fn compute_nodes(&mut self, input_seg_strings: Vec<NodedSegmentString>) -> GeosResult<()> {
        let scale = self.pm.scale();
        if !(scale > 0.0 && scale.is_finite()) {
            return Err(GeosError::illegal_argument("Scale factor must be non-zero"));
        }
        self.snapped_result.clear();
        self.snap_round(input_seg_strings)
    }

    fn get_noded_substrings(&mut self) -> GeosResult<Vec<NodedSegmentString>> {
        let mut snapped = std::mem::take(&mut self.snapped_result);
        Ok(NodedSegmentString::get_noded_substrings(&mut snapped))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::noding::segment_string::ContextData;
    use crate::noding::validator::{FastNodingValidator, NodingValidator};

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
            CoordinateSequence::from_xyz_explicit(&pts),
            true,
            false,
            ContextData::index(tag),
        )
    }

    fn assert_all_on_grid(pm: &PrecisionModel, segs: &[NodedSegmentString]) {
        for ss in segs {
            for pt in ss.coordinates().iter_xy() {
                assert_eq!(
                    pm.make_precise(pt.x),
                    pt.x,
                    "X ordinate {} not on precision grid",
                    pt.x
                );
                assert_eq!(
                    pm.make_precise(pt.y),
                    pt.y,
                    "Y ordinate {} not on precision grid",
                    pt.y
                );
            }
        }
    }

    #[test]
    fn mc_index_point_snapper_safe_envelope_and_parent_skip() {
        // seg 1 ends at (9.8, 0.2): does not touch seg 0 at x=10, but enters
        // the hot pixel [9.5, 10.5) x [-0.5, 0.5) centered at (10, 0).
        let mut segs = vec![
            seg_xy(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0)], 1),
            seg_xy(&[(0.0, 0.2), (9.8, 0.2)], 2),
        ];

        let mut mc_noder = MCIndexNoder::new();
        let mut dummy = crate::noding::intersector::IntersectionAdder::default();
        mc_noder
            .compute_nodes_in_place(&mut segs, &mut dummy)
            .unwrap();
        assert!(!segs[0].has_nodes());
        assert!(!segs[1].has_nodes());

        let snapper = MCIndexPointSnapper::from_noder(&mc_noder);
        let hp = HotPixel::new(CoordinateXY::new(10.0, 0.0), 1.0).unwrap();
        let env = snapper.safe_envelope(&hp);
        assert_eq!(env, Envelope::from_xy(9.25, 10.75, -0.75, 0.75));

        // Vertex (10, 0) is vertex 1 of seg 0: parent skip avoids noding seg 0's
        // incident segments 0 and 1, while snapping seg 1 (which enters the hot pixel).
        let added = snapper
            .snap_with_parent(&hp, &mut segs, Some((0, 1)))
            .unwrap();
        assert!(added);
        assert!(!segs[0].has_nodes());
        assert!(segs[1].has_nodes());
    }

    #[test]
    fn mc_index_snap_rounder_handles_figure_eight_and_shallow_angles() {
        let pm = PrecisionModel::fixed(1.0);
        let fig8 = seg_xy(
            &[
                (0.0, 0.0),
                (10.0, 10.0),
                (10.0, 0.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
            1,
        );
        // Very shallow-angle crossing lines whose rounded intersection pulls in
        // a nearby segment passing through the same hot pixel.
        let shallow_a = seg_xy(&[(0.0, 0.0), (100.0, 1.0)], 2);
        let shallow_b = seg_xy(&[(0.0, 1.0), (100.0, 0.0)], 3);

        let mut rounder = MCIndexSnapRounder::new(pm);
        rounder
            .compute_nodes(vec![fig8, shallow_a, shallow_b])
            .unwrap();
        let noded = rounder.get_noded_substrings().unwrap();
        assert_all_on_grid(&pm, &noded);
        let mut val = NodingValidator::new(&noded);
        val.check_valid().unwrap();
    }

    #[test]
    fn mc_index_snap_rounder_nodes_crossing_integer_segments_and_validates() {
        let pm = PrecisionModel::fixed(1.0);
        // Classic snap-rounding test: two steep diagonals crossing near (5, 5)
        // plus a nearly parallel segment passing through the rounded intersection's hot pixel.
        let segs = vec![
            seg_xy(&[(0.0, 0.0), (10.0, 10.0)], 1),
            seg_xy(&[(0.0, 10.0), (10.0, 0.0)], 2),
            seg_xy(&[(0.0, 5.0), (10.0, 6.0)], 3),
        ];

        let mut rounder = MCIndexSnapRounder::new(pm);
        rounder.compute_nodes(segs).unwrap();
        let noded = rounder.get_noded_substrings().unwrap();

        assert_all_on_grid(&pm, &noded);
        let mut val = NodingValidator::new(&noded);
        val.check_valid().unwrap();
        let mut fast = FastNodingValidator::new(&noded);
        fast.check_valid().unwrap();

        // Floating precision model must return clean error, never panic
        let mut bad = MCIndexSnapRounder::new(PrecisionModel::floating());
        assert!(bad
            .compute_nodes(vec![seg_xy(&[(0.0, 0.0), (1.0, 1.0)], 0)])
            .is_err());
    }

    #[test]
    fn snap_rounding_intersection_adder_detects_interior_and_near_vertex() {
        let mut segs = vec![
            seg_xy(&[(0.0, 0.0), (10.0, 0.0)], 1),
            seg_xy(&[(5.0, 0.005), (5.0, 5.0)], 2), // endpoint (5, 0.005) within nearnessTol=0.01
            seg_xy(&[(2.0, -2.0), (2.0, 2.0)], 3),  // proper crossing at (2, 0)
        ];

        let mut adder = SnapRoundingIntersectionAdder::new(0.01);
        let mut noder = MCIndexNoder::with_tolerance(0.01);
        noder.compute_nodes_in_place(&mut segs, &mut adder).unwrap();

        let ints = adder.into_intersections();
        assert_eq!(ints.len(), 2);
        // Should contain both (2, 0) and near vertex (5, 0.005)
        let pts = ints.to_vec_xy();
        assert!(pts.contains(&CoordinateXY::new(2.0, 0.0)));
        assert!(pts.contains(&CoordinateXY::new(5.0, 0.005)));
        assert!(segs[0].has_nodes());
    }

    #[test]
    fn snap_rounding_noder_nodes_unrounded_crossings_and_preserves_topology() {
        let pm = PrecisionModel::fixed(1.0);
        // Unrounded crossing lines + a vertex near a diagonal that would invert
        // orientation under naive rounding.
        let segs = vec![
            seg_xy(&[(0.1, 0.2), (9.9, 9.8)], 1),
            seg_xy(&[(0.2, 9.7), (9.8, 0.1)], 2),
            seg_xy(&[(5.1, 4.7), (9.9, 4.8)], 3),
        ];

        let mut noder = SnapRoundingNoder::new(pm);
        noder.compute_nodes(segs).unwrap();
        let noded = noder.get_noded_substrings().unwrap();

        assert!(!noded.is_empty());
        assert_all_on_grid(&pm, &noded);

        let mut val = NodingValidator::new(&noded);
        val.check_valid().unwrap();
        let mut fast = FastNodingValidator::new(&noded);
        fast.check_valid().unwrap();
    }

    #[test]
    fn snap_rounding_noder_handles_collapsed_segments_and_negative_scale() {
        // Negative scale -10 => grid_size = 10, scale = 0.1
        let pm = PrecisionModel::fixed(-10.0);
        assert_eq!(pm.grid_size(), 10.0);

        let segs = vec![
            // Entire string collapses to (0, 0)
            seg_xy(&[(0.1, 0.2), (1.2, -0.5), (2.0, 1.0)], 1),
            // Middle segment collapses to (0, 0), rest survives to (30, 0)
            seg_xy(&[(0.1, 0.1), (1.0, 0.5), (29.8, 0.2)], 2),
            // Crossing line from (15, -20) to (15, 20)
            seg_xy(&[(14.9, -20.1), (15.2, 20.3)], 3),
        ];

        let mut noder = SnapRoundingNoder::new(pm);
        noder.compute_nodes(segs).unwrap();
        let noded = noder.get_noded_substrings().unwrap();

        // Collapsed string 1 eliminated
        assert!(noded.iter().all(|s| s.data().as_index() != Some(1)));
        // Remaining strings are on multiples of 10 and properly noded
        assert_all_on_grid(&pm, &noded);
        let mut val = NodingValidator::new(&noded);
        val.check_valid().unwrap();
    }

    #[test]
    fn snap_rounding_noder_promotes_vertex_hot_pixel_and_preserves_z() {
        let pm = PrecisionModel::fixed(1.0);
        // Line 1 has an interior vertex at (5, 5, z=42).
        // Line 2 passes through the hot pixel of (5, 5) without touching it exactly: (0, 4.7)-(10, 5.2).
        // Line 1 must be split at its interior vertex (5, 5) during add_vertex_node_snaps,
        // and Z=42 must be preserved!
        let segs = vec![
            seg_xyz(&[(0.0, 0.0, 10.0), (5.0, 5.0, 42.0), (10.0, 0.0, 20.0)], 1),
            seg_xyz(&[(0.0, 4.7, 1.0), (10.0, 5.2, 3.0)], 2),
        ];

        let mut noder = SnapRoundingNoder::new(pm);
        noder.compute_nodes(segs).unwrap();
        let noded = noder.get_noded_substrings().unwrap();

        assert_all_on_grid(&pm, &noded);
        let mut val = NodingValidator::new(&noded);
        val.check_valid().unwrap();

        let line1_parts: Vec<_> = noded
            .iter()
            .filter(|s| s.data().as_index() == Some(1))
            .collect();
        assert_eq!(line1_parts.len(), 2);
        // Both halves meet at (5, 5) with Z = 42.0 preserved
        assert_eq!(
            line1_parts[0].coordinate_xyz(1),
            Coordinate::new_xyz(5.0, 5.0, 42.0)
        );
        assert_eq!(
            line1_parts[1].coordinate_xyz(0),
            Coordinate::new_xyz(5.0, 5.0, 42.0)
        );
    }

    #[test]
    fn snap_rounding_noder_grid_stress_valid_and_deterministic() {
        let pm = PrecisionModel::fixed(10.0);
        let mut segs = Vec::new();
        for i in 0..20 {
            let v = (i as f64) * 1.37;
            segs.push(seg_xy(&[(-1.0, v), (30.0, v + 0.13)], i));
            segs.push(seg_xy(&[(v, -1.0), (v - 0.11, 30.0)], 100 + i));
        }
        // Add diagonals crossing the grid
        segs.push(seg_xy(&[(0.0, 0.0), (28.0, 28.0)], 200));
        segs.push(seg_xy(&[(0.0, 28.0), (28.0, 0.0)], 201));

        let mut noder1 = SnapRoundingNoder::new(pm);
        noder1.compute_nodes(segs.clone()).unwrap();
        let res1 = noder1.get_noded_substrings().unwrap();

        let mut noder2 = SnapRoundingNoder::new(pm);
        noder2.compute_nodes(segs).unwrap();
        let res2 = noder2.get_noded_substrings().unwrap();

        assert_all_on_grid(&pm, &res1);
        let mut fast = FastNodingValidator::new(&res1);
        fast.check_valid().unwrap();

        // Exact determinism across runs
        assert_eq!(res1.len(), res2.len());
        for (a, b) in res1.iter().zip(res2.iter()) {
            assert_eq!(a.coordinates().to_vec_xy(), b.coordinates().to_vec_xy());
        }

        // Floating precision model must return error cleanly
        let mut bad = SnapRoundingNoder::new(PrecisionModel::floating());
        assert!(bad
            .compute_nodes(vec![seg_xy(&[(0.0, 0.0), (1.0, 1.0)], 0)])
            .is_err());
    }
}
