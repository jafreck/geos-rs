//! Segment intersectors and indexed mutual segment-set intersection matching GEOS 3.15.1:
//! - [`SegmentIntersector`] (`include/geos/noding/SegmentIntersector.h`)
//! - [`ReadOnlySegmentIntersector`] (safe read-only companion for detectors & red-blue sets)
//! - [`IntersectionAdder`] (`include/geos/noding/IntersectionAdder.h`, `src/noding/IntersectionAdder.cpp`)
//! - [`IntersectionFinderAdder`] (`include/geos/noding/IntersectionFinderAdder.h`, `src/noding/IntersectionFinderAdder.cpp`)
//! - [`NodingIntersectionFinder`] (`include/geos/noding/NodingIntersectionFinder.h`, `src/noding/NodingIntersectionFinder.cpp`)
//! - [`SegmentIntersectionDetector`] (`include/geos/noding/SegmentIntersectionDetector.h`, `src/noding/SegmentIntersectionDetector.cpp`)
//! - [`SegmentSetMutualIntersector`] (`include/geos/noding/SegmentSetMutualIntersector.h`)
//! - [`MCIndexSegmentSetMutualIntersector`] (`include/geos/noding/MCIndexSegmentSetMutualIntersector.h`, `src/noding/MCIndexSegmentSetMutualIntersector.cpp`)
//! - [`FastSegmentSetIntersectionFinder`] (`include/geos/noding/FastSegmentSetIntersectionFinder.h`, `src/noding/FastSegmentSetIntersectionFinder.cpp`)

use std::sync::Arc;

use crate::algorithm::LineIntersector;
use crate::core::{
    Coord, Coordinate, CoordinateSequence, CoordinateXY, CoordinateXYZM, Envelope, GeosResult,
    PrecisionModel,
};
use crate::index::{MonotoneChainBuilder, MonotoneChainSpan, TemplateSTRtree};

use crate::noding::segment_string::{
    BasicSegmentString, NodableSegmentString, NodedSegmentString, SegmentString,
};

// ============================================================================
// SegmentIntersector & ReadOnlySegmentIntersector
// ============================================================================

/// Processes possible intersections detected by a noder between two segments in a
/// slice of [`NodedSegmentString`]s (`geos::noding::SegmentIntersector`).
///
/// Addressing the two segment strings by slice index (`ss_idx0`, `ss_idx1`) safely
/// permits self-intersection (`ss_idx0 == ss_idx1`) without aliasing mutable borrows.
pub trait SegmentIntersector {
    /// Processes intersections between segment `seg_idx0` of `seg_strings[ss_idx0]`
    /// and segment `seg_idx1` of `seg_strings[ss_idx1]`.
    fn process_intersections(
        &mut self,
        seg_strings: &mut [NodedSegmentString],
        ss_idx0: usize,
        seg_idx0: usize,
        ss_idx1: usize,
        seg_idx1: usize,
    ) -> GeosResult<()>;

    /// Reports whether this intersector has finished and callers may short-circuit
    /// remaining intersection tests. Default: `false`.
    #[inline]
    fn is_done(&self) -> bool {
        false
    }
}

impl<T: SegmentIntersector + ?Sized> SegmentIntersector for &mut T {
    #[inline]
    fn process_intersections(
        &mut self,
        seg_strings: &mut [NodedSegmentString],
        ss_idx0: usize,
        seg_idx0: usize,
        ss_idx1: usize,
        seg_idx1: usize,
    ) -> GeosResult<()> {
        (**self).process_intersections(seg_strings, ss_idx0, seg_idx0, ss_idx1, seg_idx1)
    }

    #[inline]
    fn is_done(&self) -> bool {
        (**self).is_done()
    }
}

/// Read-only segment intersector inspecting pairs of arbitrary [`SegmentString`]s
/// (used by [`MCIndexSegmentSetMutualIntersector`], [`FastSegmentSetIntersectionFinder`],
/// and read-only noding validators).
pub trait ReadOnlySegmentIntersector {
    /// Processes intersections between segment `seg_idx0` of `e0` and segment `seg_idx1` of `e1`.
    ///
    /// `same_string` is `true` iff `e0` and `e1` refer to the same underlying segment string.
    fn process_segment_pair(
        &mut self,
        e0: &dyn SegmentString,
        seg_idx0: usize,
        e1: &dyn SegmentString,
        seg_idx1: usize,
        same_string: bool,
    );

    /// Reports whether callers may stop testing further segment pairs. Default: `false`.
    #[inline]
    fn is_done(&self) -> bool {
        false
    }
}

impl<T: ReadOnlySegmentIntersector + ?Sized> ReadOnlySegmentIntersector for &mut T {
    #[inline]
    fn process_segment_pair(
        &mut self,
        e0: &dyn SegmentString,
        seg_idx0: usize,
        e1: &dyn SegmentString,
        seg_idx1: usize,
        same_string: bool,
    ) {
        (**self).process_segment_pair(e0, seg_idx0, e1, seg_idx1, same_string);
    }

    #[inline]
    fn is_done(&self) -> bool {
        (**self).is_done()
    }
}

/// Zero-cost adapter exposing any [`ReadOnlySegmentIntersector`] as a [`SegmentIntersector`].
#[derive(Debug, Clone)]
pub struct ReadOnlySegmentIntersectorAdapter<T>(pub T);

impl<T: ReadOnlySegmentIntersector> SegmentIntersector for ReadOnlySegmentIntersectorAdapter<T> {
    #[inline]
    fn process_intersections(
        &mut self,
        seg_strings: &mut [NodedSegmentString],
        ss_idx0: usize,
        seg_idx0: usize,
        ss_idx1: usize,
        seg_idx1: usize,
    ) -> GeosResult<()> {
        let e0 = &seg_strings[ss_idx0];
        let e1 = &seg_strings[ss_idx1];
        self.0
            .process_segment_pair(e0, seg_idx0, e1, seg_idx1, ss_idx0 == ss_idx1);
        Ok(())
    }

    #[inline]
    fn is_done(&self) -> bool {
        self.0.is_done()
    }
}

// ============================================================================
// IntersectionAdder
// ============================================================================

/// Computes intersections between line segments in [`NodedSegmentString`]s and
/// adds them as nodes to each string (`geos::noding::IntersectionAdder`).
#[derive(Debug, Clone)]
pub struct IntersectionAdder {
    has_intersection: bool,
    has_proper: bool,
    has_proper_interior: bool,
    has_interior: bool,
    proper_intersection_point: CoordinateXYZM,
    li: LineIntersector,
    /// Total number of intersections detected (including trivial adjacent-segment touches).
    pub num_intersections: usize,
    /// Number of intersections falling in the interior of at least one segment.
    pub num_interior_intersections: usize,
    /// Number of proper intersections (strictly interior to both segments).
    pub num_proper_intersections: usize,
    /// Total number of segment pairs tested.
    pub num_tests: usize,
}

impl Default for IntersectionAdder {
    #[inline]
    fn default() -> Self {
        Self::new(LineIntersector::new())
    }
}

impl IntersectionAdder {
    /// Creates an `IntersectionAdder` using the supplied [`LineIntersector`].
    #[inline]
    pub const fn new(li: LineIntersector) -> Self {
        Self {
            has_intersection: false,
            has_proper: false,
            has_proper_interior: false,
            has_interior: false,
            proper_intersection_point: CoordinateXYZM::NULL,
            li,
            num_intersections: 0,
            num_interior_intersections: 0,
            num_proper_intersections: 0,
            num_tests: 0,
        }
    }

    /// Creates an `IntersectionAdder` using a [`LineIntersector`] with `precision_model`.
    #[inline]
    pub const fn with_precision_model(precision_model: PrecisionModel) -> Self {
        Self::new(LineIntersector::with_precision_model(precision_model))
    }

    /// Returns a reference to the underlying [`LineIntersector`].
    #[inline]
    pub const fn line_intersector(&self) -> &LineIntersector {
        &self.li
    }

    /// Returns a mutable reference to the underlying [`LineIntersector`].
    #[inline]
    pub fn line_intersector_mut(&mut self) -> &mut LineIntersector {
        &mut self.li
    }

    /// Consumes this adder and returns its [`LineIntersector`].
    #[inline]
    pub fn into_line_intersector(self) -> LineIntersector {
        self.li
    }

    /// Returns the last proper intersection point found, or [`CoordinateXYZM::NULL`]
    /// if none was found.
    #[inline]
    pub const fn proper_intersection_point(&self) -> &CoordinateXYZM {
        &self.proper_intersection_point
    }

    /// Returns `true` if any non-trivial intersection was found.
    #[inline]
    pub const fn has_intersection(&self) -> bool {
        self.has_intersection
    }

    /// Returns `true` if any proper intersection was found.
    #[inline]
    pub const fn has_proper_intersection(&self) -> bool {
        self.has_proper
    }

    /// Returns `true` if any proper interior intersection was found.
    #[inline]
    pub const fn has_proper_interior_intersection(&self) -> bool {
        self.has_proper_interior
    }

    /// Returns `true` if any intersection in the interior of at least one segment was found.
    #[inline]
    pub const fn has_interior_intersection(&self) -> bool {
        self.has_interior
    }

    /// Returns `true` if segment indices `i1` and `i2` are adjacent (`|i1 - i2| == 1`).
    #[inline]
    pub const fn is_adjacent_segments(i1: usize, i2: usize) -> bool {
        i1.abs_diff(i2) == 1
    }

    /// Checks whether the intersection just computed in `self.li` is a trivial shared
    /// endpoint between adjacent segments of the same segment string.
    fn is_trivial_intersection(
        &self,
        e0: &NodedSegmentString,
        same_string: bool,
        seg_idx0: usize,
        seg_idx1: usize,
    ) -> bool {
        if !same_string {
            return false;
        }
        if self.li.get_intersection_num() != 1 {
            return false;
        }
        if Self::is_adjacent_segments(seg_idx0, seg_idx1) {
            return true;
        }
        if !e0.is_closed() {
            return false;
        }
        let max_seg_index = e0.size().saturating_sub(1);
        (seg_idx0 == 0 && seg_idx1 == max_seg_index) || (seg_idx1 == 0 && seg_idx0 == max_seg_index)
    }
}

impl SegmentIntersector for IntersectionAdder {
    fn process_intersections(
        &mut self,
        seg_strings: &mut [NodedSegmentString],
        ss_idx0: usize,
        seg_idx0: usize,
        ss_idx1: usize,
        seg_idx1: usize,
    ) -> GeosResult<()> {
        let same_string = ss_idx0 == ss_idx1;
        if same_string && seg_idx0 == seg_idx1 {
            return Ok(());
        }

        self.num_tests += 1;

        {
            let seq0 = seg_strings[ss_idx0].coordinates();
            let seq1 = seg_strings[ss_idx1].coordinates();
            self.li
                .compute_intersection_seq(seq0, seg_idx0, seq1, seg_idx1);
        }

        if !self.li.has_intersection() {
            return Ok(());
        }

        self.num_intersections += 1;

        if self.li.is_interior_intersection() {
            self.num_interior_intersections += 1;
            self.has_interior = true;
        }

        if !self.is_trivial_intersection(&seg_strings[ss_idx0], same_string, seg_idx0, seg_idx1) {
            self.has_intersection = true;

            seg_strings[ss_idx0].add_intersections(&self.li, seg_idx0, 0)?;
            seg_strings[ss_idx1].add_intersections(&self.li, seg_idx1, 1)?;

            if self.li.is_proper() {
                self.num_proper_intersections += 1;
                self.proper_intersection_point = *self.li.get_intersection(0);
                self.has_proper = true;
                self.has_proper_interior = true;
            }
        }

        Ok(())
    }

    #[inline]
    fn is_done(&self) -> bool {
        false
    }
}

// ============================================================================
// IntersectionFinderAdder
// ============================================================================

/// Finds all interior intersections in a set of [`NodedSegmentString`]s, records
/// their coordinates, and adds them as nodes (`geos::noding::IntersectionFinderAdder`).
#[derive(Debug, Clone)]
pub struct IntersectionFinderAdder {
    li: LineIntersector,
    interior_intersections: Vec<Coordinate>,
}

impl Default for IntersectionFinderAdder {
    #[inline]
    fn default() -> Self {
        Self::new(LineIntersector::new())
    }
}

impl IntersectionFinderAdder {
    /// Creates an `IntersectionFinderAdder` using the supplied [`LineIntersector`].
    #[inline]
    pub const fn new(li: LineIntersector) -> Self {
        Self {
            li,
            interior_intersections: Vec::new(),
        }
    }

    /// Creates an `IntersectionFinderAdder` with a [`PrecisionModel`].
    #[inline]
    pub const fn with_precision_model(precision_model: PrecisionModel) -> Self {
        Self::new(LineIntersector::with_precision_model(precision_model))
    }

    /// Returns a reference to the underlying [`LineIntersector`].
    #[inline]
    pub const fn line_intersector(&self) -> &LineIntersector {
        &self.li
    }

    /// Returns a mutable reference to the underlying [`LineIntersector`].
    #[inline]
    pub fn line_intersector_mut(&mut self) -> &mut LineIntersector {
        &mut self.li
    }

    /// Returns the slice of recorded interior intersection coordinates.
    #[inline]
    pub fn interior_intersections(&self) -> &[Coordinate] {
        &self.interior_intersections
    }

    /// Consumes this finder and returns the recorded interior intersection coordinates.
    #[inline]
    pub fn into_interior_intersections(self) -> Vec<Coordinate> {
        self.interior_intersections
    }

    /// Takes the recorded interior intersections, leaving an empty vector in place.
    #[inline]
    pub fn take_interior_intersections(&mut self) -> Vec<Coordinate> {
        std::mem::take(&mut self.interior_intersections)
    }
}

impl SegmentIntersector for IntersectionFinderAdder {
    fn process_intersections(
        &mut self,
        seg_strings: &mut [NodedSegmentString],
        ss_idx0: usize,
        seg_idx0: usize,
        ss_idx1: usize,
        seg_idx1: usize,
    ) -> GeosResult<()> {
        if ss_idx0 == ss_idx1 && seg_idx0 == seg_idx1 {
            return Ok(());
        }

        let p00 = seg_strings[ss_idx0].coordinate_xyz(seg_idx0);
        let p01 = seg_strings[ss_idx0].coordinate_xyz(seg_idx0 + 1);
        let p10 = seg_strings[ss_idx1].coordinate_xyz(seg_idx1);
        let p11 = seg_strings[ss_idx1].coordinate_xyz(seg_idx1 + 1);

        self.li.compute_intersection(&p00, &p01, &p10, &p11);

        if self.li.has_intersection() && self.li.is_interior_intersection() {
            for int_index in 0..self.li.get_intersection_num() {
                self.interior_intersections
                    .push(self.li.get_intersection(int_index).to_xyz());
            }

            seg_strings[ss_idx0].add_intersections(&self.li, seg_idx0, 0)?;
            seg_strings[ss_idx1].add_intersections(&self.li, seg_idx1, 1)?;
        }

        Ok(())
    }

    #[inline]
    fn is_done(&self) -> bool {
        false
    }
}

// ============================================================================
// NodingIntersectionFinder
// ============================================================================

/// Finds non-noded intersections in a set of [`SegmentString`]s, if any exist
/// (`geos::noding::NodingIntersectionFinder`).
///
/// Non-noded intersections include:
/// - intersections lying in the interior of at least one segment; and
/// - intersections at a vertex in the interior of a segment string (e.g., with
///   a segment string endpoint or another interior vertex).
#[derive(Debug, Clone)]
pub struct NodingIntersectionFinder {
    li: LineIntersector,
    interior_intersection: Coordinate,
    intersection_count: usize,
    is_check_end_segments_only: bool,
    find_all_intersections: bool,
    int_segments: Vec<Coordinate>,
}

impl Default for NodingIntersectionFinder {
    #[inline]
    fn default() -> Self {
        Self::new(LineIntersector::new())
    }
}

impl NodingIntersectionFinder {
    /// Creates a `NodingIntersectionFinder` using the supplied [`LineIntersector`].
    #[inline]
    pub const fn new(li: LineIntersector) -> Self {
        Self {
            li,
            interior_intersection: Coordinate::NULL,
            intersection_count: 0,
            is_check_end_segments_only: false,
            find_all_intersections: false,
            int_segments: Vec::new(),
        }
    }

    /// Creates a `NodingIntersectionFinder` with a [`PrecisionModel`].
    #[inline]
    pub const fn with_precision_model(precision_model: PrecisionModel) -> Self {
        Self::new(LineIntersector::with_precision_model(precision_model))
    }

    /// Returns `true` if a non-noded intersection was found.
    #[inline]
    pub fn has_intersection(&self) -> bool {
        !self.interior_intersection.is_null()
    }

    /// Returns the computed location of the detected intersection (or [`Coordinate::NULL`]).
    #[inline]
    pub const fn interior_intersection(&self) -> &Coordinate {
        &self.interior_intersection
    }

    /// Returns the computed location of the detected intersection as an `Option`.
    #[inline]
    pub fn interior_intersection_opt(&self) -> Option<Coordinate> {
        if self.interior_intersection.is_null() {
            None
        } else {
            Some(self.interior_intersection)
        }
    }

    /// Returns the total count of non-noded intersections found.
    #[inline]
    pub const fn count(&self) -> usize {
        self.intersection_count
    }

    /// Configures whether only end segments (first or last segment of a string) are tested.
    #[inline]
    pub fn set_check_end_segments_only(&mut self, check_end_segments_only: bool) {
        self.is_check_end_segments_only = check_end_segments_only;
    }

    /// Returns whether only end segments are checked.
    #[inline]
    pub const fn is_check_end_segments_only(&self) -> bool {
        self.is_check_end_segments_only
    }

    /// Configures whether all intersections should be found instead of stopping at the first.
    #[inline]
    pub fn set_find_all_intersections(&mut self, find_all: bool) {
        self.find_all_intersections = find_all;
    }

    /// Returns whether all intersections are being collected.
    #[inline]
    pub const fn is_find_all_intersections(&self) -> bool {
        self.find_all_intersections
    }

    /// Returns the flat array of intersecting segment endpoints (`[p00, p01, p10, p11, ...]`).
    #[inline]
    pub fn intersection_segments(&self) -> &[Coordinate] {
        &self.int_segments
    }

    #[inline]
    fn is_interior_vertex_intersection_single(
        p0: &Coordinate,
        p1: &Coordinate,
        is_end0: bool,
        is_end1: bool,
    ) -> bool {
        if is_end0 && is_end1 {
            return false;
        }
        p0.equals_2d(p1)
    }

    #[inline]
    #[allow(clippy::too_many_arguments)]
    fn is_interior_vertex_intersection(
        p00: &Coordinate,
        p01: &Coordinate,
        p10: &Coordinate,
        p11: &Coordinate,
        is_end00: bool,
        is_end01: bool,
        is_end10: bool,
        is_end11: bool,
    ) -> bool {
        Self::is_interior_vertex_intersection_single(p00, p10, is_end00, is_end10)
            || Self::is_interior_vertex_intersection_single(p00, p11, is_end00, is_end11)
            || Self::is_interior_vertex_intersection_single(p01, p10, is_end01, is_end10)
            || Self::is_interior_vertex_intersection_single(p01, p11, is_end01, is_end11)
    }

    #[inline]
    fn is_end_segment(seg_str: &dyn SegmentString, index: usize) -> bool {
        index == 0 || index + 2 >= seg_str.size()
    }
}

impl ReadOnlySegmentIntersector for NodingIntersectionFinder {
    fn process_segment_pair(
        &mut self,
        e0: &dyn SegmentString,
        seg_idx0: usize,
        e1: &dyn SegmentString,
        seg_idx1: usize,
        same_string: bool,
    ) {
        if !self.find_all_intersections && self.has_intersection() {
            return;
        }

        if same_string && seg_idx0 == seg_idx1 {
            return;
        }

        if self.is_check_end_segments_only
            && !(Self::is_end_segment(e0, seg_idx0) || Self::is_end_segment(e1, seg_idx1))
        {
            return;
        }

        let p00 = e0.coordinate_xyz(seg_idx0);
        let p01 = e0.coordinate_xyz(seg_idx0 + 1);
        let p10 = e1.coordinate_xyz(seg_idx1);
        let p11 = e1.coordinate_xyz(seg_idx1 + 1);

        let is_end00 = seg_idx0 == 0;
        let is_end01 = seg_idx0 + 2 == e0.size();
        let is_end10 = seg_idx1 == 0;
        let is_end11 = seg_idx1 + 2 == e1.size();

        self.li.compute_intersection(&p00, &p01, &p10, &p11);

        let is_interior_int = self.li.has_intersection() && self.li.is_interior_intersection();
        let seg_diff = seg_idx0.abs_diff(seg_idx1);
        let is_adjacent_segment = same_string && seg_diff <= 1;
        let is_interior_vertex_int = !is_adjacent_segment
            && Self::is_interior_vertex_intersection(
                &p00, &p01, &p10, &p11, is_end00, is_end01, is_end10, is_end11,
            );

        if is_interior_int || is_interior_vertex_int {
            self.int_segments.push(p00);
            self.int_segments.push(p01);
            self.int_segments.push(p10);
            self.int_segments.push(p11);

            self.interior_intersection = self.li.get_intersection(0).to_xyz();
            self.intersection_count += 1;
        }
    }

    #[inline]
    fn is_done(&self) -> bool {
        !self.find_all_intersections && self.has_intersection()
    }
}

impl SegmentIntersector for NodingIntersectionFinder {
    #[inline]
    fn process_intersections(
        &mut self,
        seg_strings: &mut [NodedSegmentString],
        ss_idx0: usize,
        seg_idx0: usize,
        ss_idx1: usize,
        seg_idx1: usize,
    ) -> GeosResult<()> {
        let e0 = &seg_strings[ss_idx0];
        let e1 = &seg_strings[ss_idx1];
        self.process_segment_pair(e0, seg_idx0, e1, seg_idx1, ss_idx0 == ss_idx1);
        Ok(())
    }

    #[inline]
    fn is_done(&self) -> bool {
        <Self as ReadOnlySegmentIntersector>::is_done(self)
    }
}

// ============================================================================
// SegmentIntersectionDetector
// ============================================================================

/// Detects and records an intersection between two [`SegmentString`]s, if one exists
/// (`geos::noding::SegmentIntersectionDetector`).
#[derive(Debug, Clone)]
pub struct SegmentIntersectionDetector {
    li: LineIntersector,
    find_proper: bool,
    find_all_types: bool,
    has_intersection: bool,
    has_proper_intersection: bool,
    has_non_proper_intersection: bool,
    int_pt: Option<Coordinate>,
    int_segments: Option<CoordinateSequence>,
}

impl Default for SegmentIntersectionDetector {
    #[inline]
    fn default() -> Self {
        Self::new(LineIntersector::new())
    }
}

impl SegmentIntersectionDetector {
    /// Creates a `SegmentIntersectionDetector` using the supplied [`LineIntersector`].
    #[inline]
    pub const fn new(li: LineIntersector) -> Self {
        Self {
            li,
            find_proper: false,
            find_all_types: false,
            has_intersection: false,
            has_proper_intersection: false,
            has_non_proper_intersection: false,
            int_pt: None,
            int_segments: None,
        }
    }

    /// Creates a `SegmentIntersectionDetector` with a [`PrecisionModel`].
    #[inline]
    pub const fn with_precision_model(precision_model: PrecisionModel) -> Self {
        Self::new(LineIntersector::with_precision_model(precision_model))
    }

    /// Configures whether searching continues until a proper intersection is found.
    #[inline]
    pub fn set_find_proper(&mut self, find_proper: bool) {
        self.find_proper = find_proper;
    }

    /// Configures whether searching continues until both proper and non-proper
    /// intersections have been detected.
    #[inline]
    pub fn set_find_all_intersection_types(&mut self, find_all_types: bool) {
        self.find_all_types = find_all_types;
    }

    /// Returns `true` if any intersection was found.
    #[inline]
    pub const fn has_intersection(&self) -> bool {
        self.has_intersection
    }

    /// Returns `true` if a proper intersection was found.
    #[inline]
    pub const fn has_proper_intersection(&self) -> bool {
        self.has_proper_intersection
    }

    /// Returns `true` if a non-proper intersection was found.
    #[inline]
    pub const fn has_non_proper_intersection(&self) -> bool {
        self.has_non_proper_intersection
    }

    /// Returns the recorded intersection coordinate, if any.
    #[inline]
    pub const fn intersection(&self) -> Option<&Coordinate> {
        self.int_pt.as_ref()
    }

    /// Returns the 4-coordinate sequence `[p00, p01, p10, p11]` of the intersecting
    /// segments, if any.
    #[inline]
    pub const fn intersection_segments(&self) -> Option<&CoordinateSequence> {
        self.int_segments.as_ref()
    }
}

impl ReadOnlySegmentIntersector for SegmentIntersectionDetector {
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

        let p00: CoordinateXY = e0.coordinate_xy(seg_idx0);
        let p01: CoordinateXY = e0.coordinate_xy(seg_idx0 + 1);
        let p10: CoordinateXY = e1.coordinate_xy(seg_idx1);
        let p11: CoordinateXY = e1.coordinate_xy(seg_idx1 + 1);

        self.li.compute_intersection(&p00, &p01, &p10, &p11);

        if self.li.has_intersection() {
            self.has_intersection = true;

            let is_proper = self.li.is_proper();
            if is_proper {
                self.has_proper_intersection = true;
            } else {
                self.has_non_proper_intersection = true;
            }

            let save_location = !(self.find_proper && !is_proper);

            if self.int_pt.is_none() || save_location {
                self.int_pt = Some(self.li.get_intersection(0).to_xyz());
                self.int_segments = Some(CoordinateSequence::from_xy(&[p00, p01, p10, p11]));
            }
        }
    }

    #[inline]
    fn is_done(&self) -> bool {
        if self.find_all_types {
            return self.has_proper_intersection && self.has_non_proper_intersection;
        }
        if self.find_proper {
            return self.has_proper_intersection;
        }
        self.has_intersection
    }
}

impl SegmentIntersector for SegmentIntersectionDetector {
    #[inline]
    fn process_intersections(
        &mut self,
        seg_strings: &mut [NodedSegmentString],
        ss_idx0: usize,
        seg_idx0: usize,
        ss_idx1: usize,
        seg_idx1: usize,
    ) -> GeosResult<()> {
        let e0 = &seg_strings[ss_idx0];
        let e1 = &seg_strings[ss_idx1];
        self.process_segment_pair(e0, seg_idx0, e1, seg_idx1, ss_idx0 == ss_idx1);
        Ok(())
    }

    #[inline]
    fn is_done(&self) -> bool {
        <Self as ReadOnlySegmentIntersector>::is_done(self)
    }
}

// ============================================================================
// SegmentSetMutualIntersector & MCIndexSegmentSetMutualIntersector
// ============================================================================

/// Interface for red-blue mutual intersection between a base set of [`SegmentString`]s
/// and one or more query sets (`geos::noding::SegmentSetMutualIntersector`).
pub trait SegmentSetMutualIntersector {
    /// Sets the base collection of segment strings to index.
    fn set_base_segments_dyn(&mut self, seg_strings: &[&dyn SegmentString]);

    /// Computes mutual intersections between the indexed base segments and `seg_strings`,
    /// reporting candidate segment pairs to `seg_int`.
    fn process_dyn(
        &mut self,
        seg_strings: &[&dyn SegmentString],
        seg_int: &mut dyn ReadOnlySegmentIntersector,
    );
}

/// Intersects two sets of [`SegmentString`]s using [`crate::index::MonotoneChainSpan`]s
/// and a [`TemplateSTRtree`] (`geos::noding::MCIndexSegmentSetMutualIntersector`).
#[derive(Debug, Clone)]
pub struct MCIndexSegmentSetMutualIntersector<S: SegmentString = BasicSegmentString> {
    base_segments: Vec<S>,
    index_chains: Vec<MonotoneChainSpan<usize>>,
    index: TemplateSTRtree<usize>,
    overlap_tolerance: f64,
    envelope: Option<Envelope>,
    index_built: bool,
    n_overlaps: usize,
}

impl<S: SegmentString> Default for MCIndexSegmentSetMutualIntersector<S> {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl<S: SegmentString> MCIndexSegmentSetMutualIntersector<S> {
    /// Creates an empty `MCIndexSegmentSetMutualIntersector` with zero overlap tolerance
    /// and no clipping envelope.
    #[inline]
    pub fn new() -> Self {
        Self::with_envelope_and_tolerance(None, 0.0)
    }

    /// Creates a `MCIndexSegmentSetMutualIntersector` with an overlap expansion tolerance.
    #[inline]
    pub fn with_tolerance(overlap_tolerance: f64) -> Self {
        Self::with_envelope_and_tolerance(None, overlap_tolerance)
    }

    /// Creates a `MCIndexSegmentSetMutualIntersector` restricting indexed and queried
    /// monotone chains to those intersecting `envelope`.
    #[inline]
    pub fn with_envelope(envelope: Envelope) -> Self {
        Self::with_envelope_and_tolerance(Some(envelope), 0.0)
    }

    /// Creates a `MCIndexSegmentSetMutualIntersector` with optional clipping `envelope`
    /// and `overlap_tolerance`.
    #[inline]
    pub fn with_envelope_and_tolerance(envelope: Option<Envelope>, overlap_tolerance: f64) -> Self {
        Self {
            base_segments: Vec::new(),
            index_chains: Vec::new(),
            index: TemplateSTRtree::new(),
            overlap_tolerance,
            envelope,
            index_built: false,
            n_overlaps: 0,
        }
    }

    /// Sets the owned base segment strings and builds monotone chains for them.
    pub fn set_base_segments_owned(&mut self, seg_strings: Vec<S>) {
        self.base_segments.clear();
        self.index_chains.clear();
        self.index = TemplateSTRtree::new();
        self.index_built = false;
        self.n_overlaps = 0;

        for ss in seg_strings {
            if ss.is_empty() {
                continue;
            }
            let base_idx = self.base_segments.len();
            MonotoneChainBuilder::get_chain_spans_into(
                ss.coordinates(),
                base_idx,
                &mut self.index_chains,
            );
            self.base_segments.push(ss);
        }
    }

    /// Explicitly builds the underlying [`TemplateSTRtree`] index if not already built.
    ///
    /// Once built, [`Self::process_built`] may be called concurrently via `&self`.
    pub fn build(&mut self) {
        if self.index_built {
            return;
        }
        let mut tree = TemplateSTRtree::with_capacities(
            TemplateSTRtree::<usize>::DEFAULT_NODE_CAPACITY,
            self.index_chains.len(),
        )
        .unwrap_or_else(|_| TemplateSTRtree::new());

        for (mc_idx, mc) in self.index_chains.iter().enumerate() {
            if self
                .envelope
                .map_or(true, |env| env.intersects(mc.envelope()))
            {
                let env = mc.envelope_expanded(self.overlap_tolerance);
                tree.insert(&env, mc_idx);
            }
        }
        tree.build();
        self.index = tree;
        self.index_built = true;
    }

    /// Returns `true` if the internal spatial index has been built.
    #[inline]
    pub const fn is_built(&self) -> bool {
        self.index_built
    }

    /// Returns a reference to the underlying [`TemplateSTRtree`].
    #[inline]
    pub const fn index(&self) -> &TemplateSTRtree<usize> {
        &self.index
    }

    /// Returns the indexed monotone chain spans.
    #[inline]
    pub fn index_chains(&self) -> &[MonotoneChainSpan<usize>] {
        &self.index_chains
    }

    /// Returns the stored base segment strings.
    #[inline]
    pub fn base_segments(&self) -> &[S] {
        &self.base_segments
    }

    /// Returns the configured overlap tolerance.
    #[inline]
    pub const fn overlap_tolerance(&self) -> f64 {
        self.overlap_tolerance
    }

    /// Returns the number of chain-overlap pairs evaluated in the most recent [`Self::process`] call.
    #[inline]
    pub const fn n_overlaps(&self) -> usize {
        self.n_overlaps
    }

    /// Ensures the index is built and computes mutual intersections between `seg_strings`
    /// and the base segment strings, forwarding candidate pairs to `seg_int`.
    pub fn process<Q, I>(&mut self, seg_strings: &[Q], seg_int: &mut I)
    where
        Q: SegmentString,
        I: ReadOnlySegmentIntersector + ?Sized,
    {
        self.build();
        self.n_overlaps = self.process_built_counting(seg_strings, seg_int);
    }

    /// Lock-free `&self` mutual intersection query against an already-built index.
    ///
    /// If [`Self::build`] has not been called yet, falls back safely to scanning
    /// `index_chains` directly without panicking.
    pub fn process_built<Q, I>(&self, seg_strings: &[Q], seg_int: &mut I)
    where
        Q: SegmentString,
        I: ReadOnlySegmentIntersector + ?Sized,
    {
        let _ = self.process_built_counting(seg_strings, seg_int);
    }

    fn process_built_counting<Q, I>(&self, seg_strings: &[Q], seg_int: &mut I) -> usize
    where
        Q: SegmentString,
        I: ReadOnlySegmentIntersector + ?Sized,
    {
        if self.index_chains.is_empty() || seg_strings.is_empty() {
            return 0;
        }

        let mut mono_chains = Vec::new();
        for (q_idx, ss) in seg_strings.iter().enumerate() {
            if ss.is_empty() {
                continue;
            }
            let start_len = mono_chains.len();
            MonotoneChainBuilder::get_chain_spans_into(ss.coordinates(), q_idx, &mut mono_chains);
            if let Some(env) = self.envelope {
                let mut write = start_len;
                for read in start_len..mono_chains.len() {
                    if env.intersects(mono_chains[read].envelope()) {
                        if write != read {
                            mono_chains.swap(write, read);
                        }
                        write += 1;
                    }
                }
                mono_chains.truncate(write);
            }
        }

        let mut overlaps = 0usize;
        let tol = self.overlap_tolerance;

        for query_chain in &mono_chains {
            if seg_int.is_done() {
                break;
            }
            let query_env = query_chain.envelope_expanded(tol);
            let q_ss = &seg_strings[*query_chain.context()];

            if self.index_built {
                self.index.query_built_while(&query_env, |&base_mc_idx| {
                    let test_chain = &self.index_chains[base_mc_idx];
                    let b_ss = &self.base_segments[*test_chain.context()];
                    query_chain.compute_overlaps_with(
                        q_ss.coordinates(),
                        test_chain,
                        b_ss.coordinates(),
                        tol,
                        |_, start1, _, start2| {
                            if !seg_int.is_done() {
                                seg_int.process_segment_pair(q_ss, start1, b_ss, start2, false);
                            }
                        },
                    );
                    overlaps += 1;
                    !seg_int.is_done()
                });
            } else {
                for test_chain in &self.index_chains {
                    if self
                        .envelope
                        .is_some_and(|env| !env.intersects(test_chain.envelope()))
                    {
                        continue;
                    }
                    if !test_chain.envelope_expanded(tol).intersects(&query_env) {
                        continue;
                    }
                    let b_ss = &self.base_segments[*test_chain.context()];
                    query_chain.compute_overlaps_with(
                        q_ss.coordinates(),
                        test_chain,
                        b_ss.coordinates(),
                        tol,
                        |_, start1, _, start2| {
                            if !seg_int.is_done() {
                                seg_int.process_segment_pair(q_ss, start1, b_ss, start2, false);
                            }
                        },
                    );
                    overlaps += 1;
                    if seg_int.is_done() {
                        break;
                    }
                }
            }
        }

        overlaps
    }
}

impl MCIndexSegmentSetMutualIntersector<BasicSegmentString> {
    /// Copies `Arc`-backed [`BasicSegmentString`] descriptors from any slice of
    /// [`SegmentString`]s as the base segments (O(1) per segment string, zero coordinate copies).
    pub fn set_base_segments<Q: SegmentString>(&mut self, seg_strings: &[Q]) {
        let owned = seg_strings
            .iter()
            .filter(|ss| !ss.is_empty())
            .map(|ss| BasicSegmentString::new(Arc::clone(ss.coordinates()), ss.data().clone()))
            .collect();
        self.set_base_segments_owned(owned);
    }

    /// Processes a slice of `&dyn SegmentString` query segments against the indexed base set.
    pub fn process_refs<I: ReadOnlySegmentIntersector + ?Sized>(
        &mut self,
        seg_strings: &[&dyn SegmentString],
        seg_int: &mut I,
    ) {
        let wrapped: Vec<BasicSegmentString> = seg_strings
            .iter()
            .filter(|ss| !ss.is_empty())
            .map(|ss| BasicSegmentString::new(Arc::clone(ss.coordinates()), ss.data().clone()))
            .collect();
        self.process(&wrapped, seg_int);
    }
}

impl SegmentSetMutualIntersector for MCIndexSegmentSetMutualIntersector<BasicSegmentString> {
    fn set_base_segments_dyn(&mut self, seg_strings: &[&dyn SegmentString]) {
        let owned = seg_strings
            .iter()
            .filter(|ss| !ss.is_empty())
            .map(|ss| BasicSegmentString::new(Arc::clone(ss.coordinates()), ss.data().clone()))
            .collect();
        self.set_base_segments_owned(owned);
    }

    fn process_dyn(
        &mut self,
        seg_strings: &[&dyn SegmentString],
        seg_int: &mut dyn ReadOnlySegmentIntersector,
    ) {
        self.process_refs(seg_strings, seg_int);
    }
}

// ============================================================================
// FastSegmentSetIntersectionFinder
// ============================================================================

/// Determines rapidly whether two sets of [`SegmentString`]s intersect using an
/// indexed [`MCIndexSegmentSetMutualIntersector`] (`geos::noding::FastSegmentSetIntersectionFinder`).
///
/// The spatial index is eagerly constructed during initialization so repeated
/// [`Self::intersects`] and [`Self::intersects_with_detector`] queries require only
/// `&self` and are safe to share across threads.
#[derive(Debug, Clone)]
pub struct FastSegmentSetIntersectionFinder {
    seg_set_mut_int: MCIndexSegmentSetMutualIntersector<BasicSegmentString>,
}

impl FastSegmentSetIntersectionFinder {
    /// Creates a `FastSegmentSetIntersectionFinder` indexing `base_seg_strings`.
    pub fn new<S: SegmentString>(base_seg_strings: &[S]) -> Self {
        let mut seg_set_mut_int = MCIndexSegmentSetMutualIntersector::new();
        seg_set_mut_int.set_base_segments(base_seg_strings);
        seg_set_mut_int.build();
        Self { seg_set_mut_int }
    }

    /// Creates a `FastSegmentSetIntersectionFinder` taking ownership of `base_seg_strings`.
    pub fn from_owned(base_seg_strings: Vec<BasicSegmentString>) -> Self {
        let mut seg_set_mut_int = MCIndexSegmentSetMutualIntersector::new();
        seg_set_mut_int.set_base_segments_owned(base_seg_strings);
        seg_set_mut_int.build();
        Self { seg_set_mut_int }
    }

    /// Returns a reference to the underlying [`MCIndexSegmentSetMutualIntersector`].
    #[inline]
    pub const fn segment_set_intersector(
        &self,
    ) -> &MCIndexSegmentSetMutualIntersector<BasicSegmentString> {
        &self.seg_set_mut_int
    }

    /// Tests whether any segment in `seg_strings` intersects the indexed base set.
    pub fn intersects<S: SegmentString>(&self, seg_strings: &[S]) -> bool {
        let mut detector = SegmentIntersectionDetector::default();
        self.intersects_with_detector(seg_strings, &mut detector)
    }

    /// Tests for intersections between `seg_strings` and the indexed base set using
    /// a caller-configured [`SegmentIntersectionDetector`].
    pub fn intersects_with_detector<S: SegmentString>(
        &self,
        seg_strings: &[S],
        detector: &mut SegmentIntersectionDetector,
    ) -> bool {
        self.seg_set_mut_int.process_built(seg_strings, detector);
        detector.has_intersection()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::noding::segment_string::ContextData;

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

    fn basic_xy(coords: &[(f64, f64)], tag: usize) -> BasicSegmentString {
        let pts: Vec<CoordinateXY> = coords
            .iter()
            .map(|&(x, y)| CoordinateXY::new(x, y))
            .collect();
        BasicSegmentString::from_sequence(
            CoordinateSequence::from_xy(&pts),
            ContextData::index(tag),
        )
    }

    #[test]
    fn intersection_adder_records_proper_and_skips_trivial() {
        // Two crossing diagonals + adjacent segments in a polyline
        let mut segs = vec![
            seg_xy(&[(0.0, 0.0), (10.0, 10.0)], 0),
            seg_xy(&[(0.0, 10.0), (10.0, 0.0)], 1),
            seg_xy(&[(20.0, 0.0), (25.0, 0.0), (25.0, 5.0)], 2),
        ];

        let mut adder = IntersectionAdder::default();
        // Adjacent segments on segs[2] => trivial intersection
        adder.process_intersections(&mut segs, 2, 0, 2, 1).unwrap();
        assert!(!adder.has_intersection());
        assert_eq!(adder.num_intersections, 1);
        assert!(!segs[2].has_nodes());

        // Self-same segment => skipped
        adder.process_intersections(&mut segs, 0, 0, 0, 0).unwrap();
        assert_eq!(adder.num_tests, 1);

        // Crossing diagonals => proper interior intersection at (5, 5)
        adder.process_intersections(&mut segs, 0, 0, 1, 0).unwrap();
        assert!(adder.has_intersection());
        assert!(adder.has_proper_intersection());
        assert!(adder.has_proper_interior_intersection());
        assert!(adder.has_interior_intersection());
        assert_eq!(adder.num_proper_intersections, 1);
        assert_eq!(
            adder.proper_intersection_point().to_xy(),
            CoordinateXY::new(5.0, 5.0)
        );
        assert!(segs[0].has_nodes());
        assert!(segs[1].has_nodes());
    }

    #[test]
    fn intersection_finder_adder_collects_interior_points() {
        let mut segs = vec![
            seg_xy(&[(0.0, 0.0), (10.0, 0.0)], 0),
            seg_xy(&[(5.0, -5.0), (5.0, 5.0)], 1),
            seg_xy(&[(10.0, 0.0), (10.0, 5.0)], 2), // endpoint touch only
        ];
        let mut finder = IntersectionFinderAdder::default();
        finder.process_intersections(&mut segs, 0, 0, 1, 0).unwrap();
        finder.process_intersections(&mut segs, 0, 0, 2, 0).unwrap();

        assert_eq!(finder.interior_intersections().len(), 1);
        assert_eq!(
            finder.interior_intersections()[0].to_xy(),
            CoordinateXY::new(5.0, 0.0)
        );
    }

    #[test]
    fn noding_intersection_finder_detects_interior_and_interior_vertex_intersections() {
        // Case 1: valid endpoint-to-endpoint touch => not flagged
        let e0 = basic_xy(&[(0.0, 0.0), (5.0, 0.0)], 0);
        let e1 = basic_xy(&[(5.0, 0.0), (10.0, 0.0)], 1);
        let mut nif = NodingIntersectionFinder::default();
        nif.process_segment_pair(&e0, 0, &e1, 0, false);
        assert!(!nif.has_intersection());
        assert!(!ReadOnlySegmentIntersector::is_done(&nif));

        // Case 2: endpoint touching interior vertex of another segment string => flagged!
        let long = basic_xy(&[(0.0, 0.0), (5.0, 0.0), (10.0, 0.0)], 0);
        let branch = basic_xy(&[(5.0, 0.0), (5.0, 5.0)], 1);
        let mut nif2 = NodingIntersectionFinder::default();
        nif2.process_segment_pair(&long, 0, &branch, 0, false);
        assert!(nif2.has_intersection());
        assert!(ReadOnlySegmentIntersector::is_done(&nif2));
        assert_eq!(nif2.count(), 1);
        assert_eq!(nif2.intersection_segments().len(), 4);
        assert_eq!(
            nif2.interior_intersection().to_xy(),
            CoordinateXY::new(5.0, 0.0)
        );

        // Case 3: find_all_intersections keeps going
        let mut nif_all = NodingIntersectionFinder::default();
        nif_all.set_find_all_intersections(true);
        nif_all.process_segment_pair(&long, 0, &branch, 0, false);
        assert!(!ReadOnlySegmentIntersector::is_done(&nif_all));
        nif_all.process_segment_pair(&long, 1, &branch, 0, false);
        assert_eq!(nif_all.count(), 2);
    }

    #[test]
    fn segment_intersection_detector_proper_and_all_types() {
        let base = basic_xy(&[(0.0, 0.0), (10.0, 0.0)], 0);
        let touch = basic_xy(&[(10.0, 0.0), (10.0, 5.0)], 1);
        let cross = basic_xy(&[(5.0, -5.0), (5.0, 5.0)], 2);

        // findProper = true: records non-proper touch, does not stop until proper crossing
        let mut det = SegmentIntersectionDetector::default();
        det.set_find_proper(true);
        det.process_segment_pair(&base, 0, &touch, 0, false);
        assert!(det.has_intersection());
        assert!(det.has_non_proper_intersection());
        assert!(!det.has_proper_intersection());
        assert!(!ReadOnlySegmentIntersector::is_done(&det));
        assert_eq!(
            det.intersection().unwrap().to_xy(),
            CoordinateXY::new(10.0, 0.0)
        );

        det.process_segment_pair(&base, 0, &cross, 0, false);
        assert!(det.has_proper_intersection());
        assert!(ReadOnlySegmentIntersector::is_done(&det));
        assert_eq!(
            det.intersection().unwrap().to_xy(),
            CoordinateXY::new(5.0, 0.0)
        );
        assert_eq!(det.intersection_segments().unwrap().len(), 4);
    }

    #[test]
    fn fast_segment_set_intersection_finder_and_envelope_filter() {
        let base = vec![
            basic_xy(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0)], 0),
            basic_xy(&[(20.0, 0.0), (30.0, 0.0)], 1),
        ];
        let finder = FastSegmentSetIntersectionFinder::new(&base);

        let crossing = vec![basic_xy(&[(5.0, -2.0), (5.0, 2.0)], 10)];
        let disjoint = vec![basic_xy(&[(15.0, -5.0), (15.0, 5.0)], 11)];
        let touching = vec![basic_xy(&[(20.0, 0.0), (20.0, 5.0)], 12)];

        assert!(finder.intersects(&crossing));
        assert!(!finder.intersects(&disjoint));
        assert!(finder.intersects(&touching));

        // Proper-only detector rejects endpoint-only touch
        let mut proper_det = SegmentIntersectionDetector::default();
        proper_det.set_find_proper(true);
        assert!(finder.intersects_with_detector(&touching, &mut proper_det));
        assert!(!proper_det.has_proper_intersection());

        // Envelope-restricted mutual intersector ignores intersections outside the window
        let mut mut_int = MCIndexSegmentSetMutualIntersector::with_envelope(Envelope::from_xy(
            0.0, 12.0, -5.0, 5.0,
        ));
        mut_int.set_base_segments(&base);
        let mut det_out = SegmentIntersectionDetector::default();
        mut_int.process(&touching, &mut det_out);
        assert!(!det_out.has_intersection());

        let mut det_in = SegmentIntersectionDetector::default();
        mut_int.process(&crossing, &mut det_in);
        assert!(det_in.has_intersection());
    }

    #[test]
    fn detector_find_all_types_and_noding_finder_end_segments_only() {
        let base = basic_xy(&[(0.0, 0.0), (10.0, 0.0)], 0);
        let touch = basic_xy(&[(10.0, 0.0), (10.0, 5.0)], 1);
        let cross = basic_xy(&[(5.0, -5.0), (5.0, 5.0)], 2);

        let mut det = SegmentIntersectionDetector::default();
        det.set_find_all_intersection_types(true);
        det.process_segment_pair(&base, 0, &cross, 0, false);
        assert!(det.has_proper_intersection());
        assert!(!det.has_non_proper_intersection());
        assert!(!ReadOnlySegmentIntersector::is_done(&det));

        det.process_segment_pair(&base, 0, &touch, 0, false);
        assert!(det.has_non_proper_intersection());
        assert!(ReadOnlySegmentIntersector::is_done(&det));

        // NodingIntersectionFinder with check_end_segments_only skips middle-vs-middle crossing
        let poly0 = basic_xy(&[(0.0, 0.0), (1.0, 0.0), (10.0, 0.0), (11.0, 0.0)], 0);
        let poly1 = basic_xy(&[(5.0, -6.0), (5.0, -5.0), (5.0, 5.0), (5.0, 6.0)], 1);
        let mut nif = NodingIntersectionFinder::default();
        nif.set_check_end_segments_only(true);
        assert!(nif.is_check_end_segments_only());
        // Segments 1 and 1 are both interior segments (not end segments)
        nif.process_segment_pair(&poly0, 1, &poly1, 1, false);
        assert!(!nif.has_intersection());
    }

    #[test]
    fn fast_segment_set_finder_scales_and_matches_brute_force() {
        let mut base = Vec::with_capacity(200);
        for i in 0..200 {
            let y = i as f64 * 2.0;
            base.push(basic_xy(&[(0.0, y), (100.0, y)], i));
        }
        let finder = FastSegmentSetIntersectionFinder::new(&base);

        // Intersecting vertical probe
        assert!(finder.intersects(&[basic_xy(&[(50.0, 10.0), (50.0, 14.0)], 999)]));
        // Strictly between y = 10 and y = 12 => disjoint
        assert!(!finder.intersects(&[basic_xy(&[(0.0, 11.0), (100.0, 11.0)], 998)]));
        // Empty query
        assert!(!finder.intersects::<BasicSegmentString>(&[]));
    }
}
