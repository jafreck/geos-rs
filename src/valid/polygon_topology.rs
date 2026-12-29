//! Polygon intersection and topology analysis matching GEOS 3.15.1:
//! - [`PolygonIntersectionAnalyzer`] (`include/geos/operation/valid/PolygonIntersectionAnalyzer.h`,
//!   `src/operation/valid/PolygonIntersectionAnalyzer.cpp`)
//! - [`PolygonTopologyAnalyzer`] (`include/geos/operation/valid/PolygonTopologyAnalyzer.h`,
//!   `src/operation/valid/PolygonTopologyAnalyzer.cpp`)

use std::sync::Arc;

use crate::algorithm::{LineIntersector, PointLocation, PolygonNodeTopology};
use crate::core::{
    Coord, CoordinateSequence, CoordinateXY, GeosError, GeosResult, Location, Orientation,
};
use crate::geom::{Geometry, GeometryRef, LinearRing, Polygon, RepeatedPointRemover};
use crate::noding::{
    BasicSegmentString, ContextData, MCIndexNoder, NodedSegmentString, PathString,
    ReadOnlySegmentIntersector, SegmentIntersector, SegmentString,
};

use crate::valid::error::{TopologyValidationErrorType, NO_INVALID_INTERSECTION};
use crate::valid::polygon_ring::{PolygonRingArena, PolygonRingId};

// ============================================================================
// PolygonIntersectionAnalyzer
// ============================================================================

/// Finds and classifies invalid intersections among segments of polygonal rings
/// (`geos::operation::valid::PolygonIntersectionAnalyzer`).
///
/// Implements [`ReadOnlySegmentIntersector`] (and [`SegmentIntersector`]) for use with
/// [`MCIndexNoder`], recording touch-graph links and self-touch nodes in its
/// [`PolygonRingArena`].
#[derive(Debug, Clone)]
pub struct PolygonIntersectionAnalyzer {
    li: LineIntersector,
    has_double_touch: bool,
    is_inverted_ring_valid: bool,
    invalid_code: Option<TopologyValidationErrorType>,
    invalid_location: CoordinateXY,
    double_touch_location: CoordinateXY,
    rings: PolygonRingArena,
    error: Option<GeosError>,
}

impl PolygonIntersectionAnalyzer {
    /// Creates a new analyzer with an empty [`PolygonRingArena`].
    ///
    /// If `is_inverted_ring_valid` is `true`, non-crossing single-point ring self-touches
    /// are recorded for later exterior-vs-interior self-touch analysis rather than
    /// immediately flagged as [`TopologyValidationErrorType::RingSelfIntersection`].
    #[inline]
    pub const fn new(is_inverted_ring_valid: bool) -> Self {
        Self::with_rings(is_inverted_ring_valid, PolygonRingArena::new())
    }

    /// Creates a new analyzer owning the supplied [`PolygonRingArena`].
    #[inline]
    pub const fn with_rings(is_inverted_ring_valid: bool, rings: PolygonRingArena) -> Self {
        Self {
            li: LineIntersector::new(),
            has_double_touch: false,
            is_inverted_ring_valid,
            invalid_code: None,
            invalid_location: CoordinateXY::NULL,
            double_touch_location: CoordinateXY::NULL,
            rings,
            error: None,
        }
    }

    /// Returns a reference to the ring arena owned by this analyzer.
    #[inline]
    pub const fn rings(&self) -> &PolygonRingArena {
        &self.rings
    }

    /// Returns a mutable reference to the ring arena owned by this analyzer.
    #[inline]
    pub fn rings_mut(&mut self) -> &mut PolygonRingArena {
        &mut self.rings
    }

    /// Consumes this analyzer and returns its [`PolygonRingArena`].
    #[inline]
    pub fn into_rings(self) -> PolygonRingArena {
        self.rings
    }

    /// Returns `true` if an invalid intersection has been found
    /// (`PolygonIntersectionAnalyzer::isInvalid`).
    #[inline]
    pub const fn is_invalid(&self) -> bool {
        self.invalid_code.is_some()
    }

    /// Returns the detected [`TopologyValidationErrorType`], if any.
    #[inline]
    pub const fn invalid_error_type(&self) -> Option<TopologyValidationErrorType> {
        self.invalid_code
    }

    /// Returns the integer error code, or [`NO_INVALID_INTERSECTION`] (`-1`) if valid
    /// (`PolygonIntersectionAnalyzer::getInvalidCode`).
    #[inline]
    pub const fn invalid_code(&self) -> i32 {
        match self.invalid_code {
            Some(code) => code.as_i32(),
            None => NO_INVALID_INTERSECTION,
        }
    }

    /// Returns the 2D coordinate of the detected invalid intersection (or `CoordinateXY::NULL`)
    /// (`PolygonIntersectionAnalyzer::getInvalidLocation`).
    #[inline]
    pub const fn invalid_location(&self) -> &CoordinateXY {
        &self.invalid_location
    }

    /// Returns `true` if two distinct rings in the same polygon touch at more than one point
    /// (`PolygonIntersectionAnalyzer::hasDoubleTouch`).
    #[inline]
    pub const fn has_double_touch(&self) -> bool {
        self.has_double_touch
    }

    /// Returns the 2D coordinate of a detected double-touch (or `CoordinateXY::NULL`)
    /// (`PolygonIntersectionAnalyzer::getDoubleTouchLocation`).
    #[inline]
    pub const fn double_touch_location(&self) -> &CoordinateXY {
        &self.double_touch_location
    }

    /// Returns `true` if analysis is complete and further segment tests can short-circuit
    /// (`PolygonIntersectionAnalyzer::isDone`).
    #[inline]
    pub const fn is_done(&self) -> bool {
        self.is_invalid() || self.has_double_touch || self.error.is_some()
    }

    /// Returns any internal state error encountered during intersection processing.
    #[inline]
    pub const fn error(&self) -> Option<&GeosError> {
        self.error.as_ref()
    }

    /// Processes a pair of segments from `ss0` and `ss1` (`same_seg_string` indicates
    /// whether both segments belong to the same segment string).
    pub fn process_intersections_pair(
        &mut self,
        ss0: &dyn SegmentString,
        seg_index0: usize,
        ss1: &dyn SegmentString,
        seg_index1: usize,
        same_seg_string: bool,
    ) {
        if Self::is_done(self) {
            return;
        }
        // Don't test a segment with itself.
        if same_seg_string && seg_index0 == seg_index1 {
            return;
        }

        if let Some(code) =
            self.find_invalid_intersection(ss0, seg_index0, ss1, seg_index1, same_seg_string)
        {
            self.invalid_code = Some(code);
            self.invalid_location = self.li.get_intersection(0).to_xy();
        }
    }

    fn find_invalid_intersection(
        &mut self,
        ss0: &dyn SegmentString,
        seg_index0: usize,
        ss1: &dyn SegmentString,
        seg_index1: usize,
        is_same_seg_string: bool,
    ) -> Option<TopologyValidationErrorType> {
        let p00 = ss0.coordinate_xy(seg_index0);
        let p01 = ss0.coordinate_xy(seg_index0 + 1);
        let p10 = ss1.coordinate_xy(seg_index1);
        let p11 = ss1.coordinate_xy(seg_index1 + 1);

        self.li.compute_intersection(&p00, &p01, &p10, &p11);

        if !self.li.has_intersection() {
            return None;
        }

        // Check for an intersection in the interior of both segments or collinear overlap.
        // Collinear intersections occur in a zero-width spike/gore or overlapping rings.
        if self.li.is_proper() || self.li.get_intersection_num() >= 2 {
            return Some(TopologyValidationErrorType::SelfIntersection);
        }

        // Now there is exactly one intersection, at a vertex of at least one segment.
        let int_pt = self.li.get_intersection(0).to_xy();

        // Adjacent segments in the same ring meet only at their common endpoint (valid).
        let is_adjacent_segments =
            is_same_seg_string && Self::is_adjacent_in_ring(ss0, seg_index0, seg_index1);
        if is_adjacent_segments {
            return None;
        }

        // Under OGC semantics, rings cannot self-intersect.
        if is_same_seg_string && !self.is_inverted_ring_valid {
            return Some(TopologyValidationErrorType::RingSelfIntersection);
        }

        // Optimization: skip intersections at segment end vertices (p01/p11), since those
        // same vertices appear as start points (p00/p10) of the following segments.
        if int_pt.equals_2d(&p01) || int_pt.equals_2d(&p11) {
            return None;
        }

        // Check vertex intersection topology: the ring(s) must not cross.
        let e00 = if int_pt.equals_2d(&p00) {
            Self::prev_coordinate_in_ring(ss0, seg_index0)
        } else {
            p00
        };
        let e01 = p01;

        let e10 = if int_pt.equals_2d(&p10) {
            Self::prev_coordinate_in_ring(ss1, seg_index1)
        } else {
            p10
        };
        let e11 = p11;

        if PolygonNodeTopology::is_crossing(&int_pt, &e00, &e01, &e10, &e11) {
            return Some(TopologyValidationErrorType::SelfIntersection);
        }

        // If allowing inverted rings, record self-touch for connected-interior checking.
        if is_same_seg_string && self.is_inverted_ring_valid {
            self.add_self_touch(ss0, int_pt, e00, e01, e10, e11);
            if self.error.is_some() {
                return None;
            }
        }

        // Record touches between rings in the same polygon and detect double-touches.
        let is_double_touch = self.add_double_touch(ss0, ss1, int_pt);
        if is_double_touch && !is_same_seg_string {
            self.has_double_touch = true;
            self.double_touch_location = int_pt;
        }

        None
    }

    fn add_double_touch(
        &mut self,
        ss0: &dyn SegmentString,
        ss1: &dyn SegmentString,
        int_pt: CoordinateXY,
    ) -> bool {
        let ring0 = ss0.data().as_index().map(PolygonRingId);
        let ring1 = ss1.data().as_index().map(PolygonRingId);
        self.rings.add_touch(ring0, ring1, int_pt)
    }

    fn add_self_touch(
        &mut self,
        ss: &dyn SegmentString,
        int_pt: CoordinateXY,
        e00: CoordinateXY,
        e01: CoordinateXY,
        e10: CoordinateXY,
        e11: CoordinateXY,
    ) {
        let Some(ring_id) = ss.data().as_index().map(PolygonRingId) else {
            self.error = Some(GeosError::illegal_state(
                "SegmentString missing PolygonRing data when checking self-touches",
            ));
            return;
        };
        let Some(poly_ring) = self.rings.get_mut(ring_id) else {
            self.error = Some(GeosError::illegal_state(
                "SegmentString missing PolygonRing data when checking self-touches",
            ));
            return;
        };
        poly_ring.add_self_touch(int_pt, e00, e01, e10, e11);
    }

    #[inline]
    fn prev_coordinate_in_ring(ring_ss: &dyn SegmentString, seg_index: usize) -> CoordinateXY {
        let prev_index = if seg_index == 0 {
            ring_ss.size().saturating_sub(2)
        } else {
            seg_index - 1
        };
        ring_ss.coordinate_xy(prev_index)
    }

    #[inline]
    fn is_adjacent_in_ring(
        ring_ss: &dyn SegmentString,
        seg_index0: usize,
        seg_index1: usize,
    ) -> bool {
        let delta = seg_index0.abs_diff(seg_index1);
        if delta <= 1 {
            return true;
        }
        // A closed ring with N vertices has maximum segment index N - 2.
        // If delta >= N - 2, the segments are the first and last segments of the ring.
        let n = ring_ss.size();
        n >= 2 && delta >= n - 2
    }
}

impl ReadOnlySegmentIntersector for PolygonIntersectionAnalyzer {
    #[inline]
    fn process_segment_pair(
        &mut self,
        e0: &dyn SegmentString,
        seg_idx0: usize,
        e1: &dyn SegmentString,
        seg_idx1: usize,
        same_string: bool,
    ) {
        self.process_intersections_pair(e0, seg_idx0, e1, seg_idx1, same_string);
    }

    #[inline]
    fn is_done(&self) -> bool {
        Self::is_done(self)
    }
}

impl SegmentIntersector for PolygonIntersectionAnalyzer {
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
        self.process_intersections_pair(e0, seg_idx0, e1, seg_idx1, ss_idx0 == ss_idx1);
        if let Some(err) = &self.error {
            return Err(err.clone());
        }
        Ok(())
    }

    #[inline]
    fn is_done(&self) -> bool {
        Self::is_done(self)
    }
}

// ============================================================================
// PolygonTopologyAnalyzer
// ============================================================================

/// Analyzes the ring intersection and connected-interior topology of a `LinearRing`,
/// `Polygon`, or `MultiPolygon` (`geos::operation::valid::PolygonTopologyAnalyzer`).
#[derive(Debug, Clone)]
pub struct PolygonTopologyAnalyzer {
    is_inverted_ring_valid: bool,
    seg_int: PolygonIntersectionAnalyzer,
    poly_rings: Vec<PolygonRingId>,
    disconnection_pt: CoordinateXY,
}

impl PolygonTopologyAnalyzer {
    /// Analyzes a borrowed polygonal geometry (`LinearRing`, `Polygon`, or `MultiPolygon`).
    ///
    /// Returns [`GeosError::IllegalArgument`] if `geom` is non-empty and not a
    /// `LinearRing`, `Polygon`, or `MultiPolygon`.
    pub fn new(geom: GeometryRef<'_>, is_inverted_ring_valid: bool) -> GeosResult<Self> {
        let mut analyzer = Self {
            is_inverted_ring_valid,
            seg_int: PolygonIntersectionAnalyzer::new(is_inverted_ring_valid),
            poly_rings: Vec::new(),
            disconnection_pt: CoordinateXY::NULL,
        };

        if geom.is_empty() {
            return Ok(analyzer);
        }

        let seg_strings = analyzer.create_segment_strings(geom, is_inverted_ring_valid)?;
        analyzer.poly_rings = Self::get_polygon_rings(&seg_strings);

        let mut noder = MCIndexNoder::new();
        noder.compute_nodes_readonly(&seg_strings, &mut analyzer.seg_int);

        if let Some(err) = analyzer.seg_int.error() {
            return Err(err.clone());
        }

        if analyzer.seg_int.has_double_touch() {
            analyzer.disconnection_pt = *analyzer.seg_int.double_touch_location();
        }

        Ok(analyzer)
    }

    /// Convenience constructor accepting an owned `&Geometry`.
    #[inline]
    pub fn from_geometry(geom: &Geometry, is_inverted_ring_valid: bool) -> GeosResult<Self> {
        Self::new(geom.as_ref(), is_inverted_ring_valid)
    }

    /// Finds a self-intersection (if any) in a [`LinearRing`]
    /// (`PolygonTopologyAnalyzer::findSelfIntersection`).
    pub fn find_self_intersection(ring: &LinearRing) -> Option<CoordinateXY> {
        let analyzer = Self::new(GeometryRef::LinearRing(ring), false)
            .expect("LinearRing with is_inverted_ring_valid=false cannot fail");
        if analyzer.has_invalid_intersection() {
            Some(*analyzer.invalid_location())
        } else {
            None
        }
    }

    /// Tests whether ring `test` is nested inside ring `target`
    /// (`PolygonTopologyAnalyzer::isRingNested`).
    ///
    /// Preconditions:
    /// - The rings do not cross (i.e., `test` lies wholly inside or outside `target`).
    /// - The rings may touch at discrete points only.
    /// - `target` does not self-cross (though it may self-touch).
    pub fn is_ring_nested(test: &LinearRing, target: &LinearRing) -> bool {
        if test.is_empty() || target.is_empty() {
            return false;
        }
        let test_pts = test.coordinates_ro();
        let target_pts = target.coordinates_ro();
        let p0 = test_pts.get_xy(0);

        match PointLocation::locate_in_ring(&p0, target_pts) {
            Location::Exterior => return false,
            Location::Interior => return true,
            Location::Boundary | Location::None => {}
        }

        // The start point lies on the boundary of target; determine nesting from the
        // topology of the incident start segment relative to target.
        let p1 = Self::find_non_equal_vertex(test, &p0);
        Self::is_incident_segment_in_ring(&p0, &p1, target_pts).unwrap_or(false)
    }

    /// Returns `true` if any invalid ring intersection was detected
    /// (`PolygonTopologyAnalyzer::hasInvalidIntersection`).
    #[inline]
    pub const fn has_invalid_intersection(&self) -> bool {
        self.seg_int.is_invalid()
    }

    /// Returns the detected [`TopologyValidationErrorType`], if any.
    #[inline]
    pub const fn invalid_error_type(&self) -> Option<TopologyValidationErrorType> {
        self.seg_int.invalid_error_type()
    }

    /// Returns the integer invalid intersection code, or [`NO_INVALID_INTERSECTION`] (`-1`)
    /// (`PolygonTopologyAnalyzer::getInvalidCode`).
    #[inline]
    pub const fn invalid_code(&self) -> i32 {
        self.seg_int.invalid_code()
    }

    /// Returns the 2D location of the invalid intersection (or `CoordinateXY::NULL`)
    /// (`PolygonTopologyAnalyzer::getInvalidLocation`).
    #[inline]
    pub const fn invalid_location(&self) -> &CoordinateXY {
        self.seg_int.invalid_location()
    }

    /// Tests whether the interior of the polygonal geometry is disconnected
    /// (`PolygonTopologyAnalyzer::isInteriorDisconnected`).
    ///
    /// If `true`, the disconnection point is available via [`Self::disconnection_location`].
    pub fn is_interior_disconnected(&mut self) -> bool {
        // May already be set by a double-touching hole/shell pair.
        if !self.disconnection_pt.is_null() {
            return true;
        }
        if self.is_inverted_ring_valid {
            self.check_interior_disconnected_by_self_touch();
            if !self.disconnection_pt.is_null() {
                return true;
            }
        }
        self.check_interior_disconnected_by_hole_cycle();
        !self.disconnection_pt.is_null()
    }

    /// Returns the 2D coordinate where interior disconnection was detected (or `CoordinateXY::NULL`)
    /// (`PolygonTopologyAnalyzer::getDisconnectionLocation`).
    #[inline]
    pub const fn disconnection_location(&self) -> &CoordinateXY {
        &self.disconnection_pt
    }

    /// Tests whether any polygon with holes has a disconnected interior due to a hole
    /// (and possibly shell) touch cycle (`PolygonTopologyAnalyzer::checkInteriorDisconnectedByHoleCycle`).
    pub fn check_interior_disconnected_by_hole_cycle(&mut self) {
        if !self.poly_rings.is_empty() {
            if let Some(d_pt) = self
                .seg_int
                .rings_mut()
                .find_hole_cycle_location(&self.poly_rings)
            {
                self.disconnection_pt = d_pt;
            }
        }
    }

    /// Tests whether an area interior is disconnected by a self-touching ring
    /// (`PolygonTopologyAnalyzer::checkInteriorDisconnectedBySelfTouch`).
    pub fn check_interior_disconnected_by_self_touch(&mut self) {
        if !self.poly_rings.is_empty() {
            if let Some(d_pt) = self
                .seg_int
                .rings()
                .find_interior_self_node(&self.poly_rings)
            {
                self.disconnection_pt = d_pt;
            }
        }
    }

    // ------------------------------------------------------------------------
    // Private helpers
    // ------------------------------------------------------------------------

    fn find_non_equal_vertex(ring: &LinearRing, p: &CoordinateXY) -> CoordinateXY {
        let ring_pts = ring.coordinates_ro();
        let last = ring_pts.len().saturating_sub(1);
        let mut i = 1usize.min(last);
        let mut next = ring_pts.get_xy(i);
        while next.equals_2d(p) && i < last {
            i += 1;
            next = ring_pts.get_xy(i);
        }
        next
    }

    fn is_incident_segment_in_ring(
        p0: &CoordinateXY,
        p1: &CoordinateXY,
        ring_pts: &CoordinateSequence,
    ) -> GeosResult<bool> {
        let index = Self::intersecting_seg_index(ring_pts, p0)?;
        let mut r_prev = Self::find_ring_vertex_prev(ring_pts, index, p0);
        let mut r_next = Self::find_ring_vertex_next(ring_pts, index, p0);

        // If ring orientation is CCW (interior on left), flip the corner orientation so
        // PolygonNodeTopology::is_interior_segment (which assumes interior on right) applies.
        let is_interior_on_right = !Orientation::is_ccw(ring_pts);
        if !is_interior_on_right {
            std::mem::swap(&mut r_prev, &mut r_next);
        }
        Ok(PolygonNodeTopology::is_interior_segment(
            p0, &r_prev, &r_next, p1,
        ))
    }

    fn find_ring_vertex_prev(
        ring_pts: &CoordinateSequence,
        index: usize,
        node: &CoordinateXY,
    ) -> CoordinateXY {
        let n = ring_pts.len();
        let mut i_prev = index.min(n.saturating_sub(1));
        let mut prev = ring_pts.get_xy(i_prev);
        let mut steps = 0usize;
        while prev.equals_2d(node) && steps < n {
            i_prev = Self::ring_index_prev(ring_pts, i_prev);
            prev = ring_pts.get_xy(i_prev);
            steps += 1;
        }
        prev
    }

    fn find_ring_vertex_next(
        ring_pts: &CoordinateSequence,
        index: usize,
        node: &CoordinateXY,
    ) -> CoordinateXY {
        let n = ring_pts.len();
        let mut i_next = if index + 1 < n {
            index + 1
        } else {
            Self::ring_index_next(ring_pts, index)
        };
        let mut next = ring_pts.get_xy(i_next);
        let mut steps = 0usize;
        while next.equals_2d(node) && steps < n {
            i_next = Self::ring_index_next(ring_pts, i_next);
            next = ring_pts.get_xy(i_next);
            steps += 1;
        }
        next
    }

    #[inline]
    fn ring_index_prev(ring_pts: &CoordinateSequence, index: usize) -> usize {
        if index == 0 {
            ring_pts.len().saturating_sub(2)
        } else {
            index - 1
        }
    }

    #[inline]
    fn ring_index_next(ring_pts: &CoordinateSequence, index: usize) -> usize {
        if index >= ring_pts.len().saturating_sub(2) {
            0
        } else {
            index + 1
        }
    }

    fn intersecting_seg_index(
        ring_pts: &CoordinateSequence,
        pt: &CoordinateXY,
    ) -> GeosResult<usize> {
        let num_segs = ring_pts.len().saturating_sub(1);
        for i in 0..num_segs {
            let p0 = ring_pts.get_xy(i);
            let p1 = ring_pts.get_xy(i + 1);
            if PointLocation::is_on_segment(pt, &p0, &p1) {
                // If pt is the start point of the next segment, return i + 1.
                if pt.equals_2d(&p1) {
                    return Ok(i + 1);
                }
                return Ok(i);
            }
        }
        Err(GeosError::illegal_argument(
            "Segment vertex does not intersect ring",
        ))
    }

    fn create_segment_strings(
        &mut self,
        geom: GeometryRef<'_>,
        is_inverted_ring_valid: bool,
    ) -> GeosResult<Vec<BasicSegmentString>> {
        let mut seg_strings = Vec::new();
        match geom {
            GeometryRef::LinearRing(ring) => {
                seg_strings.push(Self::create_seg_string(ring, None));
            }
            GeometryRef::Polygon(poly) => {
                self.add_polygon_segment_strings(poly, is_inverted_ring_valid, &mut seg_strings);
            }
            GeometryRef::MultiPolygon(mp) => {
                for poly in mp.geometries() {
                    self.add_polygon_segment_strings(
                        poly,
                        is_inverted_ring_valid,
                        &mut seg_strings,
                    );
                }
            }
            _ => {
                return Err(GeosError::illegal_argument(
                    "Cannot process non-polygonal input",
                ));
            }
        }
        Ok(seg_strings)
    }

    fn add_polygon_segment_strings(
        &mut self,
        poly: &Polygon,
        is_inverted_ring_valid: bool,
        seg_strings: &mut Vec<BasicSegmentString>,
    ) {
        if poly.is_empty() {
            return;
        }
        let has_holes = poly.num_interior_rings() > 0;

        // Polygons with no holes do not need connected-interior analysis unless inverted rings are allowed.
        let shell_ring = if has_holes || is_inverted_ring_valid {
            Some(self.seg_int.rings_mut().create_shell(poly.exterior_ring()))
        } else {
            None
        };
        seg_strings.push(Self::create_seg_string(poly.exterior_ring(), shell_ring));

        if let Some(shell_id) = shell_ring {
            for (j, hole) in poly.interior_rings().iter().enumerate() {
                if hole.is_empty() {
                    continue;
                }
                let hole_ring = self
                    .seg_int
                    .rings_mut()
                    .create_hole(hole, j as i32, shell_id);
                seg_strings.push(Self::create_seg_string(hole, Some(hole_ring)));
            }
        }
    }

    fn get_polygon_rings(seg_strings: &[BasicSegmentString]) -> Vec<PolygonRingId> {
        let mut rings = Vec::new();
        for ss in seg_strings {
            if let Some(idx) = ss.data().as_index() {
                rings.push(PolygonRingId(idx));
            }
        }
        rings
    }

    fn create_seg_string(
        ring: &LinearRing,
        poly_ring: Option<PolygonRingId>,
    ) -> BasicSegmentString {
        let shared = ring.shared_coordinates();
        // Repeated points must be removed for accurate intersection detection.
        let pts = if shared.has_repeated_points() {
            Arc::new(RepeatedPointRemover::remove_repeated_points_seq(
                shared, 0.0,
            ))
        } else {
            Arc::clone(shared)
        };
        let context = match poly_ring {
            Some(id) => ContextData::index(id.0),
            None => ContextData::None,
        };
        BasicSegmentString::new(pts, context)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::GeometryFactory;

    fn make_ring(gf: &GeometryFactory, pts: &[(f64, f64)]) -> LinearRing {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_linear_ring(CoordinateSequence::from_xy(&coords))
            .unwrap()
    }

    fn make_poly(gf: &GeometryFactory, shell: &[(f64, f64)], holes: &[&[(f64, f64)]]) -> Polygon {
        let shell_ring = make_ring(gf, shell);
        let hole_rings = holes.iter().map(|h| make_ring(gf, h)).collect();
        gf.create_polygon(shell_ring, hole_rings).unwrap()
    }

    #[test]
    fn bowtie_and_spike_self_intersections() {
        let gf = GeometryFactory::new();

        // Bowtie (figure-8) proper self-intersection at (5, 5)
        let bowtie_ring = make_ring(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 10.0),
                (10.0, 0.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
        );
        assert_eq!(
            PolygonTopologyAnalyzer::find_self_intersection(&bowtie_ring),
            Some(CoordinateXY::new(5.0, 5.0))
        );
        let bowtie_poly = gf.create_polygon_shell(bowtie_ring).unwrap();
        let ata = PolygonTopologyAnalyzer::new(GeometryRef::Polygon(&bowtie_poly), false).unwrap();
        assert!(ata.has_invalid_intersection());
        assert_eq!(
            ata.invalid_error_type(),
            Some(TopologyValidationErrorType::SelfIntersection)
        );
        assert_eq!(ata.invalid_location(), &CoordinateXY::new(5.0, 5.0));

        // Zero-width spike (collinear overlap):
        // Under strict mode detects invalid intersection (RingSelfIntersection or SelfIntersection);
        // under inverted-ring mode detects collinear SelfIntersection directly.
        let spike_poly = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (15.0, 10.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
            &[],
        );
        let ata_spike =
            PolygonTopologyAnalyzer::new(GeometryRef::Polygon(&spike_poly), false).unwrap();
        assert!(ata_spike.has_invalid_intersection());
        let ata_spike_inv =
            PolygonTopologyAnalyzer::new(GeometryRef::Polygon(&spike_poly), true).unwrap();
        assert!(ata_spike_inv.has_invalid_intersection());
        assert_eq!(
            ata_spike_inv.invalid_error_type(),
            Some(TopologyValidationErrorType::SelfIntersection)
        );

        // Two polygons sharing a collinear edge in a MultiPolygon -> SelfIntersection
        let adj1 = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
            &[],
        );
        let adj2 = make_poly(
            &gf,
            &[
                (10.0, 0.0),
                (20.0, 0.0),
                (20.0, 10.0),
                (10.0, 10.0),
                (10.0, 0.0),
            ],
            &[],
        );
        let mp_adj = gf.create_multi_polygon(vec![adj1, adj2]);
        let ata_adj =
            PolygonTopologyAnalyzer::new(GeometryRef::MultiPolygon(&mp_adj), false).unwrap();
        assert!(ata_adj.has_invalid_intersection());
        assert_eq!(
            ata_adj.invalid_error_type(),
            Some(TopologyValidationErrorType::SelfIntersection)
        );

        // Two polygons crossing at a shared vertex (5, 5) -> SelfIntersection
        let cross1 = make_poly(
            &gf,
            &[(0.0, 0.0), (10.0, 0.0), (5.0, 5.0), (0.0, 10.0), (0.0, 0.0)],
            &[],
        );
        let cross2 = make_poly(
            &gf,
            &[(2.0, 2.0), (5.0, 5.0), (8.0, 8.0), (10.0, 6.0), (2.0, 2.0)],
            &[],
        );
        let mp_cross = gf.create_multi_polygon(vec![cross1, cross2]);
        let ata_cross =
            PolygonTopologyAnalyzer::new(GeometryRef::MultiPolygon(&mp_cross), false).unwrap();
        assert!(ata_cross.has_invalid_intersection());
        assert_eq!(
            ata_cross.invalid_error_type(),
            Some(TopologyValidationErrorType::SelfIntersection)
        );
    }

    #[test]
    fn self_touching_ring_ogc_vs_inverted_ring_mode() {
        let gf = GeometryFactory::new();

        // Shell with an inverted loop pinching INWARD to form an interior hole at (5, 0):
        // Outer square (0,0)-(10,0)-(10,10)-(0,10)-(0,0) with an inner triangular pocket
        // touching the bottom edge at (5, 0).
        let shell_forming_hole = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (0.0, 10.0),
                (10.0, 10.0),
                (10.0, 0.0),
                (5.0, 0.0),
                (7.0, 4.0),
                (3.0, 4.0),
                (5.0, 0.0),
                (0.0, 0.0),
            ],
            &[],
        );

        // Under strict OGC mode (is_inverted_ring_valid = false): RingSelfIntersection at (5, 0)
        let strict =
            PolygonTopologyAnalyzer::new(GeometryRef::Polygon(&shell_forming_hole), false).unwrap();
        assert!(strict.has_invalid_intersection());
        assert_eq!(
            strict.invalid_error_type(),
            Some(TopologyValidationErrorType::RingSelfIntersection)
        );
        assert_eq!(strict.invalid_location(), &CoordinateXY::new(5.0, 0.0));

        // Under inverted-ring mode (is_inverted_ring_valid = true): valid exterior self-touch!
        let mut relaxed =
            PolygonTopologyAnalyzer::new(GeometryRef::Polygon(&shell_forming_hole), true).unwrap();
        assert!(!relaxed.has_invalid_intersection());
        assert!(!relaxed.is_interior_disconnected());

        // Now a shell that pinches across the interior (two lobes touching at (5, 5), disconnecting interior):
        let two_lobes = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (0.0, 10.0),
                (5.0, 5.0),
                (10.0, 10.0),
                (10.0, 0.0),
                (5.0, 5.0),
                (0.0, 0.0),
            ],
            &[],
        );
        let mut lobes_relaxed =
            PolygonTopologyAnalyzer::new(GeometryRef::Polygon(&two_lobes), true).unwrap();
        assert!(!lobes_relaxed.has_invalid_intersection());
        assert!(lobes_relaxed.is_interior_disconnected());
        assert_eq!(
            lobes_relaxed.disconnection_location(),
            &CoordinateXY::new(5.0, 5.0)
        );
    }

    #[test]
    fn double_touch_and_hole_cycle_disconnection() {
        let gf = GeometryFactory::new();

        // Single hole touching shell at 1 point -> VALID
        let valid_touch = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
            &[&[(5.0, 0.0), (7.0, 4.0), (3.0, 4.0), (5.0, 0.0)]],
        );
        let mut a_valid =
            PolygonTopologyAnalyzer::new(GeometryRef::Polygon(&valid_touch), false).unwrap();
        assert!(!a_valid.has_invalid_intersection());
        assert!(!a_valid.is_interior_disconnected());

        // Single hole touching shell at TWO points (5,0) and (5,10) -> double touch -> DisconnectedInterior
        let double_touch = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
            &[&[(5.0, 0.0), (7.0, 5.0), (5.0, 10.0), (3.0, 5.0), (5.0, 0.0)]],
        );
        let mut a_dt =
            PolygonTopologyAnalyzer::new(GeometryRef::Polygon(&double_touch), false).unwrap();
        assert!(!a_dt.has_invalid_intersection());
        assert!(a_dt.is_interior_disconnected());
        assert!(!a_dt.disconnection_location().is_null());

        // Two holes chained across shell: hole1 touches shell at (5,0) and hole2 at (5,5);
        // hole2 touches shell at (5,10) -> hole cycle -> DisconnectedInterior
        let hole_chain = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
            &[
                &[(5.0, 0.0), (7.0, 2.5), (5.0, 5.0), (3.0, 2.5), (5.0, 0.0)],
                &[(5.0, 5.0), (7.0, 7.5), (5.0, 10.0), (3.0, 7.5), (5.0, 5.0)],
            ],
        );
        let mut a_chain =
            PolygonTopologyAnalyzer::new(GeometryRef::Polygon(&hole_chain), false).unwrap();
        assert!(!a_chain.has_invalid_intersection());
        assert!(a_chain.is_interior_disconnected());
        assert!(!a_chain.disconnection_location().is_null());
    }

    #[test]
    fn is_ring_nested_interior_exterior_and_boundary_touch_cases() {
        let gf = GeometryFactory::new();

        // Both CW and CCW target squares [0, 10]^2
        let target_ccw = make_ring(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
        );
        let target_cw = make_ring(
            &gf,
            &[
                (0.0, 0.0),
                (0.0, 10.0),
                (10.0, 10.0),
                (10.0, 0.0),
                (0.0, 0.0),
            ],
        );

        // Strictly inside
        let inside = make_ring(
            &gf,
            &[(2.0, 2.0), (4.0, 2.0), (4.0, 4.0), (2.0, 4.0), (2.0, 2.0)],
        );
        // Strictly outside
        let outside = make_ring(
            &gf,
            &[
                (12.0, 2.0),
                (14.0, 2.0),
                (14.0, 4.0),
                (12.0, 4.0),
                (12.0, 2.0),
            ],
        );
        // Inside, starting at a corner vertex of target (0,0) with repeated start vertex
        let inside_touch_corner = make_ring(
            &gf,
            &[(0.0, 0.0), (0.0, 0.0), (5.0, 2.0), (2.0, 5.0), (0.0, 0.0)],
        );
        // Outside, starting at a corner vertex of target (0,0)
        let outside_touch_corner =
            make_ring(&gf, &[(0.0, 0.0), (-5.0, -2.0), (-2.0, -5.0), (0.0, 0.0)]);
        // Inside, touching midpoint of bottom edge (5, 0)
        let inside_touch_edge = make_ring(&gf, &[(5.0, 0.0), (7.0, 3.0), (3.0, 3.0), (5.0, 0.0)]);
        // Outside, touching midpoint of bottom edge (5, 0)
        let outside_touch_edge =
            make_ring(&gf, &[(5.0, 0.0), (7.0, -3.0), (3.0, -3.0), (5.0, 0.0)]);

        for target in [&target_ccw, &target_cw] {
            assert!(PolygonTopologyAnalyzer::is_ring_nested(&inside, target));
            assert!(!PolygonTopologyAnalyzer::is_ring_nested(&outside, target));
            assert!(PolygonTopologyAnalyzer::is_ring_nested(
                &inside_touch_corner,
                target
            ));
            assert!(!PolygonTopologyAnalyzer::is_ring_nested(
                &outside_touch_corner,
                target
            ));
            assert!(PolygonTopologyAnalyzer::is_ring_nested(
                &inside_touch_edge,
                target
            ));
            assert!(!PolygonTopologyAnalyzer::is_ring_nested(
                &outside_touch_edge,
                target
            ));
        }
    }

    #[test]
    fn repeated_points_empty_and_non_polygonal_inputs() {
        let gf = GeometryFactory::new();

        // Repeated vertices in an otherwise valid polygon must not produce false intersections
        let poly_rep = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
            &[],
        );
        let mut ata_rep =
            PolygonTopologyAnalyzer::new(GeometryRef::Polygon(&poly_rep), false).unwrap();
        assert!(!ata_rep.has_invalid_intersection());
        assert!(!ata_rep.is_interior_disconnected());

        // Empty polygon succeeds cleanly
        let empty_poly = gf.create_empty_polygon(false, false);
        let mut ata_empty =
            PolygonTopologyAnalyzer::new(GeometryRef::Polygon(&empty_poly), false).unwrap();
        assert!(!ata_empty.has_invalid_intersection());
        assert!(!ata_empty.is_interior_disconnected());

        // Non-polygonal geometry returns IllegalArgument
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        assert!(PolygonTopologyAnalyzer::from_geometry(&pt, false).is_err());
    }
}
