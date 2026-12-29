//! Tolerance-based snapping noder matching GEOS 3.15.1:
//! - [`SnappingPointIndex`] (`include/geos/noding/snap/SnappingPointIndex.h`,
//!   `src/noding/snap/SnappingPointIndex.cpp`)
//! - [`SnappingIntersectionAdder`] (`include/geos/noding/snap/SnappingIntersectionAdder.h`,
//!   `src/noding/snap/SnappingIntersectionAdder.cpp`)
//! - [`SnappingNoder`] (`include/geos/noding/snap/SnappingNoder.h`,
//!   `src/noding/snap/SnappingNoder.cpp`)

use crate::algorithm::LineIntersector;
use crate::core::{Coord, Coordinate, CoordinateSequence, Distance, GeosResult};
use crate::index::KdTree;

use crate::noding::intersector::SegmentIntersector;
use crate::noding::mc_index_noder::MCIndexNoder;
use crate::noding::noders::Noder;
use crate::noding::segment_string::{NodablePath, NodedSegmentString, SegmentString};

// ============================================================================
// SnappingPointIndex
// ============================================================================

/// Spatial index providing fast creation and tolerance-based lookup of snap points
/// (`geos::noding::snap::SnappingPointIndex`).
///
/// Backed by a tolerance-snapping [`KdTree`]: inserting a coordinate snaps it to
/// the closest existing snap point within `snap_tolerance`, or inserts it as a new
/// snap point otherwise.
#[derive(Debug, Clone)]
pub struct SnappingPointIndex {
    snap_point_index: KdTree<()>,
}

impl SnappingPointIndex {
    /// Creates a new `SnappingPointIndex` with the given `snap_tolerance`.
    #[inline]
    pub fn new(snap_tolerance: f64) -> Self {
        Self {
            snap_point_index: KdTree::with_tolerance(snap_tolerance),
        }
    }

    /// Returns the configured snapping tolerance.
    #[inline]
    pub const fn snap_tolerance(&self) -> f64 {
        self.snap_point_index.tolerance()
    }

    /// Returns the number of distinct snap points currently stored in the index.
    #[inline]
    pub fn len(&self) -> usize {
        self.snap_point_index.len()
    }

    /// Returns `true` if no snap points have been indexed yet.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.snap_point_index.is_empty()
    }

    /// Returns a reference to the underlying [`KdTree`].
    #[inline]
    pub const fn kd_tree(&self) -> &KdTree<()> {
        &self.snap_point_index
    }

    /// Snaps coordinate `p` to an existing snap point if one lies within
    /// `snap_tolerance`; otherwise adds `p` to the index and returns it
    /// (`SnappingPointIndex::snap`).
    #[inline]
    pub fn snap(&mut self, p: impl Coord) -> Coordinate {
        let node_id = self.snap_point_index.insert_coord(p);
        *self.snap_point_index.node(node_id).coordinate()
    }
}

// ============================================================================
// SnappingIntersectionAdder
// ============================================================================

/// Finds intersections between line segments, snaps them to a shared
/// [`SnappingPointIndex`], and adds near-vertex nodes when an endpoint of one
/// segment lies within `snap_tolerance` of the interior of another segment
/// (`geos::noding::snap::SnappingIntersectionAdder`).
#[derive(Debug)]
pub struct SnappingIntersectionAdder<'a> {
    li: LineIntersector,
    snap_tolerance: f64,
    snap_point_index: &'a mut SnappingPointIndex,
}

impl<'a> SnappingIntersectionAdder<'a> {
    /// Creates a `SnappingIntersectionAdder` using `snap_tolerance` and
    /// `snap_point_index`.
    #[inline]
    pub fn new(snap_tolerance: f64, snap_point_index: &'a mut SnappingPointIndex) -> Self {
        Self {
            li: LineIntersector::new(),
            snap_tolerance,
            snap_point_index,
        }
    }

    /// Returns the configured snap tolerance.
    #[inline]
    pub const fn snap_tolerance(&self) -> f64 {
        self.snap_tolerance
    }

    /// If an endpoint `p` of `seg_strings[src_ss_idx]` is near the interior of
    /// segment `seg_idx` of `seg_strings[ss_idx]` (and not within `snap_tolerance`
    /// of its endpoints `p0`, `p1`), adds `p` as a node to both segment strings.
    #[allow(clippy::too_many_arguments)]
    fn process_near_vertex(
        &self,
        seg_strings: &mut [NodedSegmentString],
        src_ss_idx: usize,
        src_idx: usize,
        p: &Coordinate,
        ss_idx: usize,
        seg_idx: usize,
        p0: &Coordinate,
        p1: &Coordinate,
    ) -> GeosResult<()> {
        // Don't add intersection if candidate vertex is near endpoints of segment.
        // This avoids creating "zig-zag" linework (since the vertex could actually
        // be outside the segment envelope). Also, this should have already been snapped.
        if p.distance(p0) < self.snap_tolerance {
            return Ok(());
        }
        if p.distance(p1) < self.snap_tolerance {
            return Ok(());
        }

        let dist_seg = Distance::point_to_segment(p, p0, p1);
        if dist_seg < self.snap_tolerance {
            // Add node to target segment
            seg_strings[ss_idx].add_intersection(*p, seg_idx)?;
            // Add node at vertex to source segment string
            seg_strings[src_ss_idx].add_intersection(*p, src_idx)?;
        }
        Ok(())
    }

    /// Tests if segments are adjacent on the same [`NodedSegmentString`],
    /// matching `SnappingIntersectionAdder::isAdjacent`.
    fn is_adjacent(
        ss0: &NodedSegmentString,
        same_string: bool,
        seg_idx0: usize,
        seg_idx1: usize,
    ) -> bool {
        if !same_string {
            return false;
        }
        if seg_idx0.abs_diff(seg_idx1) == 1 {
            return true;
        }
        if ss0.is_closed() {
            let max_seg_index = ss0.size();
            if (seg_idx0 == 0 && seg_idx1 + 1 == max_seg_index)
                || (seg_idx1 == 0 && seg_idx0 + 1 == max_seg_index)
            {
                return true;
            }
        }
        false
    }
}

impl SegmentIntersector for SnappingIntersectionAdder<'_> {
    fn process_intersections(
        &mut self,
        seg_strings: &mut [NodedSegmentString],
        ss_idx0: usize,
        seg_idx0: usize,
        ss_idx1: usize,
        seg_idx1: usize,
    ) -> GeosResult<()> {
        let same_string = ss_idx0 == ss_idx1;
        // Don't bother intersecting a segment with itself
        if same_string && seg_idx0 == seg_idx1 {
            return Ok(());
        }

        let p00 = seg_strings[ss_idx0].coordinate_xyz(seg_idx0);
        let p01 = seg_strings[ss_idx0].coordinate_xyz(seg_idx0 + 1);
        let p10 = seg_strings[ss_idx1].coordinate_xyz(seg_idx1);
        let p11 = seg_strings[ss_idx1].coordinate_xyz(seg_idx1 + 1);

        // Don't node intersections which are just due to the shared vertex of
        // adjacent segments.
        if !Self::is_adjacent(&seg_strings[ss_idx0], same_string, seg_idx0, seg_idx1) {
            self.li.compute_intersection(&p00, &p01, &p10, &p11);
            // Process single point intersections only.
            // Two-point (collinear) ones are handled by the near-vertex code.
            if self.li.has_intersection() && self.li.get_intersection_num() == 1 {
                let int_pt = *self.li.get_intersection(0);
                let snap_pt = self.snap_point_index.snap(int_pt);

                seg_strings[ss_idx0].add_intersection(snap_pt, seg_idx0)?;
                seg_strings[ss_idx1].add_intersection(snap_pt, seg_idx1)?;
            }
        }

        // The segments must also be snapped to the other segment endpoints.
        self.process_near_vertex(
            seg_strings,
            ss_idx0,
            seg_idx0,
            &p00,
            ss_idx1,
            seg_idx1,
            &p10,
            &p11,
        )?;
        self.process_near_vertex(
            seg_strings,
            ss_idx0,
            seg_idx0,
            &p01,
            ss_idx1,
            seg_idx1,
            &p10,
            &p11,
        )?;
        self.process_near_vertex(
            seg_strings,
            ss_idx1,
            seg_idx1,
            &p10,
            ss_idx0,
            seg_idx0,
            &p00,
            &p01,
        )?;
        self.process_near_vertex(
            seg_strings,
            ss_idx1,
            seg_idx1,
            &p11,
            ss_idx0,
            seg_idx0,
            &p00,
            &p01,
        )?;

        Ok(())
    }

    #[inline]
    fn is_done(&self) -> bool {
        false
    }
}

// ============================================================================
// SnappingNoder
// ============================================================================

/// Nodes a set of [`NodedSegmentString`]s by snapping vertices and intersection
/// points together when they lie within `snap_tolerance`
/// (`geos::noding::snap::SnappingNoder`).
///
/// Vertices take priority over computed intersection points for snapping.
/// Input segment strings are generally only split at true node points (so output
/// segment strings are of maximal length in the resulting arrangement).
#[derive(Debug, Clone)]
pub struct SnappingNoder {
    snap_tolerance: f64,
    snap_index: SnappingPointIndex,
    noded_result: Vec<NodedSegmentString>,
}

impl SnappingNoder {
    /// Creates a `SnappingNoder` using `snap_tolerance`.
    #[inline]
    pub fn new(snap_tolerance: f64) -> Self {
        Self {
            snap_tolerance,
            snap_index: SnappingPointIndex::new(snap_tolerance),
            noded_result: Vec::new(),
        }
    }

    /// Returns the configured snap distance tolerance.
    #[inline]
    pub const fn snap_tolerance(&self) -> f64 {
        self.snap_tolerance
    }

    /// Returns a reference to the internal [`SnappingPointIndex`].
    #[inline]
    pub const fn snap_index(&self) -> &SnappingPointIndex {
        &self.snap_index
    }

    /// Computes noding from an arbitrary slice of [`SegmentString`]s without
    /// consuming ownership of the input slice.
    pub fn compute_nodes_slice<S: SegmentString>(
        &mut self,
        input_seg_strings: &[S],
    ) -> GeosResult<()> {
        let snapped_ss = self.snap_vertices(input_seg_strings);
        self.noded_result = self.snap_intersections(snapped_ss)?;
        Ok(())
    }

    fn snap_vertices<S: SegmentString>(&mut self, seg_strings: &[S]) -> Vec<NodedSegmentString> {
        self.seed_snap_index(seg_strings);
        seg_strings
            .iter()
            .map(|ss| self.snap_segment_string(ss))
            .collect()
    }

    /// Seeds the KD-tree with a quasi-random subsample of vertices (1%) to avoid
    /// unbalanced trees on spatially autocorrelated inputs.
    fn seed_snap_index<S: SegmentString>(&mut self, seg_strings: &[S]) {
        let phi_inv = (5.0_f64.sqrt() - 1.0) / 2.0;

        for ss in seg_strings {
            let cs = ss.coordinates();
            let num_pts = cs.len();
            let num_pts_to_load = num_pts / 100;
            let mut rand = 0.0_f64;

            for _ in 0..num_pts_to_load {
                // Quasi-random sequence generated by additive recurrence with irrational constant
                rand += phi_inv;
                if rand > 1.0 {
                    rand -= rand.floor();
                }

                let index = ((num_pts as f64 * rand) as usize).min(num_pts - 1);
                let pt = cs.get_xyz(index);
                if pt.is_valid() {
                    self.snap_index.snap(pt);
                }
            }
        }
    }

    fn snap_segment_string<S: SegmentString>(&mut self, ss: &S) -> NodedSegmentString {
        let snap_coords = self.snap_sequence(ss.coordinates());
        // Matches GEOS 3.15.1 SnappingNoder::snapVertices(const SegmentString*)
        NodedSegmentString::from_sequence(snap_coords, false, false, ss.data().clone())
    }

    fn snap_sequence(&mut self, cs: &CoordinateSequence) -> CoordinateSequence {
        let mut snap_coords = CoordinateSequence::new();
        snap_coords.reserve(cs.len());

        for orig_pt in cs.iter_xyz() {
            let pt = if orig_pt.is_valid() {
                self.snap_index.snap(orig_pt)
            } else {
                orig_pt
            };
            snap_coords.push_unique(pt, false);
        }
        snap_coords
    }

    fn snap_intersections(
        &mut self,
        input_ss: Vec<NodedSegmentString>,
    ) -> GeosResult<Vec<NodedSegmentString>> {
        let mut int_adder =
            SnappingIntersectionAdder::new(self.snap_tolerance, &mut self.snap_index);
        // Use an overlap tolerance of 2 * snapTolerance to ensure all possible
        // snapped intersections are found.
        let mut noder =
            MCIndexNoder::with_intersector_and_tolerance(&mut int_adder, 2.0 * self.snap_tolerance);
        noder.compute_nodes(input_ss)?;
        Noder::get_noded_substrings(&mut noder)
    }
}

impl Noder for SnappingNoder {
    fn compute_nodes(&mut self, input_seg_strings: Vec<NodedSegmentString>) -> GeosResult<()> {
        self.compute_nodes_slice(&input_seg_strings)
    }

    fn get_noded_substrings(&mut self) -> GeosResult<Vec<NodedSegmentString>> {
        Ok(std::mem::take(&mut self.noded_result))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;
    use crate::noding::segment_string::{ContextData, PathString};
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

    #[test]
    fn snapping_point_index_snaps_within_tolerance_and_keeps_distinct_outside() {
        let mut idx = SnappingPointIndex::new(0.5);
        assert!(idx.is_empty());
        assert_eq!(idx.snap_tolerance(), 0.5);

        let p0 = idx.snap(Coordinate::new(10.0, 20.0));
        assert_eq!(p0, Coordinate::new(10.0, 20.0));
        assert_eq!(idx.len(), 1);

        // Within tolerance (dist = 0.25 <= 0.5) -> snaps to (10, 20)
        let p1 = idx.snap(Coordinate::new(10.25, 20.0));
        assert_eq!(p1, Coordinate::new(10.0, 20.0));
        assert_eq!(idx.len(), 1);

        // Outside tolerance (dist = 1.0 > 0.5) -> new snap point
        let p2 = idx.snap(Coordinate::new(11.0, 20.0));
        assert_eq!(p2, Coordinate::new(11.0, 20.0));
        assert_eq!(idx.len(), 2);

        // Equidistant (10.5, 20.0) snaps to lexicographically lower (10.0, 20.0)
        let p3 = idx.snap(Coordinate::new(10.5, 20.0));
        assert_eq!(p3, Coordinate::new(10.0, 20.0));
        assert_eq!(idx.len(), 2);
    }

    #[test]
    fn snapping_noder_nodes_crossing_and_snaps_near_vertex_to_segment_interior() {
        // Horizontal line (0,0)-(10,0), vertical crossing line (5,-5)-(5,5),
        // and a line whose endpoint (2.0, 0.05) lies within snap tolerance 0.1 of (0,0)-(10,0).
        let s0 = seg_xy(&[(0.0, 0.0), (10.0, 0.0)], 1);
        let s1 = seg_xy(&[(5.0, -5.0), (5.0, 5.0)], 2);
        let s2 = seg_xy(&[(2.0, 5.0), (2.0, 0.05)], 3);

        let mut noder = SnappingNoder::new(0.1);
        noder.compute_nodes(vec![s0, s1, s2]).unwrap();
        let noded = noder.get_noded_substrings().unwrap();

        // Validate resulting line arrangement is properly noded
        let mut validator = NodingValidator::new(&noded);
        validator.check_valid().unwrap();
        let mut fast_val = FastNodingValidator::new(&noded);
        fast_val.check_valid().unwrap();

        // s0 must be split at both (2.0, 0.05) and (5.0, 0.0) -> 3 substrings
        let s0_parts: Vec<_> = noded
            .iter()
            .filter(|s| s.data().as_index() == Some(1))
            .collect();
        assert_eq!(s0_parts.len(), 3);
        assert!(s0_parts
            .iter()
            .any(|s| s.coordinate_xy(s.size() - 1) == CoordinateXY::new(2.0, 0.05)));
        assert!(s0_parts
            .iter()
            .any(|s| s.coordinate_xy(s.size() - 1) == CoordinateXY::new(5.0, 0.0)));
    }

    #[test]
    fn snapping_noder_snaps_nearly_coincident_vertices_and_eliminates_collapsed_string() {
        // Two segments whose endpoints are within tolerance 0.01 plus a tiny
        // segment that collapses to a single vertex.
        let s0 = seg_xy(&[(0.0, 0.0), (10.0, 0.0)], 10);
        let s1 = seg_xy(&[(0.005, 0.0), (10.0, 10.0)], 20);
        let tiny = seg_xy(&[(0.002, 0.002), (0.004, 0.003)], 30);

        let mut noder = SnappingNoder::new(0.01);
        noder.compute_nodes(vec![s0, s1, tiny]).unwrap();
        let noded = noder.get_noded_substrings().unwrap();

        // Tiny collapsed string produces no split edges
        assert!(noded.iter().all(|s| s.data().as_index() != Some(30)));
        assert_eq!(noded.len(), 2);

        // Both remaining strings share the exact same snapped start vertex (0, 0)
        assert_eq!(noded[0].coordinate_xy(0), CoordinateXY::new(0.0, 0.0));
        assert_eq!(noded[1].coordinate_xy(0), CoordinateXY::new(0.0, 0.0));

        let mut val = FastNodingValidator::new(&noded);
        val.check_valid().unwrap();
    }

    #[test]
    fn snapping_noder_handles_closed_rings_seeding_and_determinism() {
        // Build a 150-vertex closed polygon ring (triggers seed_snap_index) and
        // a cutting diagonal line.
        let mut ring_pts = Vec::with_capacity(151);
        let n = 150usize;
        for i in 0..n {
            let angle = (i as f64) * std::f64::consts::TAU / (n as f64);
            ring_pts.push((10.0 * angle.cos(), 10.0 * angle.sin()));
        }
        ring_pts.push(ring_pts[0]);

        let ring = seg_xy(&ring_pts, 1);
        let cutter = seg_xy(&[(-12.0, 0.0), (12.0, 0.0)], 2);

        let mut noder1 = SnappingNoder::new(1e-6);
        noder1
            .compute_nodes(vec![ring.clone(), cutter.clone()])
            .unwrap();
        let res1 = noder1.get_noded_substrings().unwrap();

        let mut noder2 = SnappingNoder::new(1e-6);
        noder2.compute_nodes(vec![ring, cutter]).unwrap();
        let res2 = noder2.get_noded_substrings().unwrap();

        // Must be completely deterministic
        assert_eq!(res1.len(), res2.len());
        for (a, b) in res1.iter().zip(res2.iter()) {
            assert_eq!(a.coordinates().to_vec_xy(), b.coordinates().to_vec_xy());
            assert_eq!(a.data().as_index(), b.data().as_index());
        }

        // Cutter splits into 3 pieces (outside left, inside, outside right)
        let cutter_parts: Vec<_> = res1
            .iter()
            .filter(|s| s.data().as_index() == Some(2))
            .collect();
        assert_eq!(cutter_parts.len(), 3);

        let mut val = FastNodingValidator::new(&res1);
        val.check_valid().unwrap();
    }

    #[test]
    fn snapping_noder_handles_collinear_overlapping_segments() {
        let s0 = seg_xy(&[(0.0, 0.0), (10.0, 0.0)], 1);
        let s1 = seg_xy(&[(3.0, 0.0), (7.0, 0.0)], 2);

        let mut noder = SnappingNoder::new(1e-6);
        noder.compute_nodes(vec![s0, s1]).unwrap();
        let noded = noder.get_noded_substrings().unwrap();

        // s0 split into (0,0)-(3,0), (3,0)-(7,0), (7,0)-(10,0); s1 stays (3,0)-(7,0)
        assert_eq!(noded.len(), 4);
        let mut val = NodingValidator::new(&noded);
        val.check_valid().unwrap();
    }
}
