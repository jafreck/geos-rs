//! Noding validators matching GEOS 3.15.1:
//! - [`NodingValidator`] (`include/geos/noding/NodingValidator.h`, `src/noding/NodingValidator.cpp`)
//! - [`FastNodingValidator`] (`include/geos/noding/FastNodingValidator.h`, `src/noding/FastNodingValidator.cpp`)

use crate::algorithm::LineIntersector;
use crate::core::{Coordinate, GeosError, GeosResult};

use crate::noding::intersector::NodingIntersectionFinder;
use crate::noding::mc_index_noder::MCIndexNoder;
use crate::noding::segment_string::SegmentString;

// ============================================================================
// NodingValidator
// ============================================================================

/// Validates that a collection of [`SegmentString`]s is correctly noded using
/// exhaustive pairwise checks, returning [`GeosError::Topology`] if a noding error
/// is found (`geos::noding::NodingValidator`).
///
/// Checks:
/// 1. Endpoint-to-interior-vertex intersections.
/// 2. Proper or interior intersections between any two distinct segments.
/// 3. Segment collapses (`a-b-a` patterns).
#[derive(Debug)]
pub struct NodingValidator<'a, S: SegmentString> {
    li: LineIntersector,
    seg_strings: &'a [S],
}

impl<'a, S: SegmentString> NodingValidator<'a, S> {
    /// Creates a `NodingValidator` inspecting `seg_strings`.
    #[inline]
    pub fn new(seg_strings: &'a [S]) -> Self {
        Self {
            li: LineIntersector::new(),
            seg_strings,
        }
    }

    /// Validates the segment strings, returning `Err(GeosError::Topology)` on the
    /// first noding violation found (`NodingValidator::checkValid`).
    pub fn check_valid(&mut self) -> GeosResult<()> {
        self.check_end_pt_vertex_intersections()?;
        self.check_interior_intersections()?;
        self.check_collapses()?;
        Ok(())
    }

    /// Convenience predicate returning `true` iff [`Self::check_valid`] succeeds.
    #[inline]
    pub fn is_valid(&mut self) -> bool {
        self.check_valid().is_ok()
    }

    fn check_collapses(&self) -> GeosResult<()> {
        for ss in self.seg_strings {
            self.check_collapses_for(ss)?;
        }
        Ok(())
    }

    fn check_collapses_for(&self, ss: &S) -> GeosResult<()> {
        let pts = ss.coordinates();
        if pts.len() < 3 {
            return Ok(());
        }
        for i in 0..(pts.len() - 2) {
            self.check_collapse(pts.get_xyz(i), pts.get_xyz(i + 1), pts.get_xyz(i + 2))?;
        }
        Ok(())
    }

    fn check_collapse(&self, p0: Coordinate, p1: Coordinate, p2: Coordinate) -> GeosResult<()> {
        if p0.equals_2d(&p2) {
            return Err(GeosError::topology(format!(
                "found non-noded collapse at {p0}, {p1}, {p2}"
            )));
        }
        Ok(())
    }

    fn check_interior_intersections(&mut self) -> GeosResult<()> {
        let n = self.seg_strings.len();
        for idx0 in 0..n {
            for idx1 in 0..n {
                self.check_interior_intersections_pair(idx0, idx1)?;
            }
        }
        Ok(())
    }

    fn check_interior_intersections_pair(&mut self, idx0: usize, idx1: usize) -> GeosResult<()> {
        let n0 = self.seg_strings[idx0].size();
        let n1 = self.seg_strings[idx1].size();
        if n0 < 2 || n1 < 2 {
            return Ok(());
        }
        for i0 in 0..(n0 - 1) {
            for i1 in 0..(n1 - 1) {
                self.check_interior_intersections_segments(idx0, i0, idx1, i1)?;
            }
        }
        Ok(())
    }

    fn check_interior_intersections_segments(
        &mut self,
        idx0: usize,
        seg_idx0: usize,
        idx1: usize,
        seg_idx1: usize,
    ) -> GeosResult<()> {
        if idx0 == idx1 && seg_idx0 == seg_idx1 {
            return Ok(());
        }
        let e0 = &self.seg_strings[idx0];
        let e1 = &self.seg_strings[idx1];
        let p00 = e0.coordinate_xyz(seg_idx0);
        let p01 = e0.coordinate_xyz(seg_idx0 + 1);
        let p10 = e1.coordinate_xyz(seg_idx1);
        let p11 = e1.coordinate_xyz(seg_idx1 + 1);

        self.li.compute_intersection(&p00, &p01, &p10, &p11);
        if self.li.has_intersection()
            && (self.li.is_proper()
                || Self::has_interior_intersection(&self.li, &p00, &p01)
                || Self::has_interior_intersection(&self.li, &p10, &p11))
        {
            return Err(GeosError::topology(format!(
                "found non-noded intersection at {p00}-{p01} and {p10}-{p11}"
            )));
        }
        Ok(())
    }

    fn check_end_pt_vertex_intersections(&self) -> GeosResult<()> {
        for ss in self.seg_strings {
            let pts = ss.coordinates();
            if pts.is_empty() {
                continue;
            }
            self.check_end_pt_vertex_intersections_for(&pts.get_xyz(0))?;
            self.check_end_pt_vertex_intersections_for(&pts.get_xyz(pts.len() - 1))?;
        }
        Ok(())
    }

    fn check_end_pt_vertex_intersections_for(&self, test_pt: &Coordinate) -> GeosResult<()> {
        for ss0 in self.seg_strings {
            let pts = ss0.coordinates();
            if pts.len() < 3 {
                continue;
            }
            for j in 1..(pts.len() - 1) {
                if pts.get_xyz(j).equals_2d(test_pt) {
                    return Err(GeosError::topology(format!(
                        "found endpt/interior pt intersection at index {j} :pt {test_pt}"
                    )));
                }
            }
        }
        Ok(())
    }

    fn has_interior_intersection(li: &LineIntersector, p0: &Coordinate, p1: &Coordinate) -> bool {
        for i in 0..li.get_intersection_num() {
            let int_pt = li.get_intersection(i);
            if !(int_pt.equals_2d(p0) || int_pt.equals_2d(p1)) {
                return true;
            }
        }
        false
    }
}

// ============================================================================
// FastNodingValidator
// ============================================================================

/// Validates that a collection of [`SegmentString`]s is correctly noded using
/// spatial indexing ([`MCIndexNoder`] + [`NodingIntersectionFinder`])
/// (`geos::noding::FastNodingValidator`).
///
/// By default validation stops after detecting the first non-noded intersection.
/// Call [`Self::set_find_all_intersections`] before [`Self::is_valid`] / [`Self::check_valid`]
/// to collect all non-noded intersections.
#[derive(Debug)]
pub struct FastNodingValidator<'a, S: SegmentString> {
    seg_strings: &'a [S],
    seg_int: Option<NodingIntersectionFinder>,
    find_all: bool,
    is_valid_var: bool,
}

impl<'a, S: SegmentString> FastNodingValidator<'a, S> {
    /// Creates a `FastNodingValidator` inspecting `seg_strings`.
    #[inline]
    pub fn new(seg_strings: &'a [S]) -> Self {
        Self {
            seg_strings,
            seg_int: None,
            find_all: false,
            is_valid_var: true,
        }
    }

    /// Configures whether all non-noded intersections are collected instead of stopping
    /// at the first violation.
    #[inline]
    pub fn set_find_all_intersections(&mut self, find_all: bool) {
        self.find_all = find_all;
    }

    /// Executes validation (if not already run) and returns `true` if no non-noded
    /// intersection exists (`FastNodingValidator::isValid`).
    pub fn is_valid(&mut self) -> bool {
        self.execute();
        self.is_valid_var
    }

    /// Returns a human-readable message describing the first detected non-noded
    /// intersection, or `"no intersections found"` if valid
    /// (`FastNodingValidator::getErrorMessage`).
    pub fn get_error_message(&self) -> String {
        if self.is_valid_var {
            return "no intersections found".to_owned();
        }
        if let Some(ref seg_int) = self.seg_int {
            let int_segs = seg_int.intersection_segments();
            if int_segs.len() >= 4 {
                return format!(
                    "found non-noded intersection between LINESTRING ({} {}, {} {}) and LINESTRING ({} {}, {} {})",
                    int_segs[0].x,
                    int_segs[0].y,
                    int_segs[1].x,
                    int_segs[1].y,
                    int_segs[2].x,
                    int_segs[2].y,
                    int_segs[3].x,
                    int_segs[3].y,
                );
            }
        }
        "found non-noded intersection".to_owned()
    }

    /// Validates the segment strings and returns `Err(GeosError::Topology)` if a
    /// non-noded intersection is found (`FastNodingValidator::checkValid`).
    pub fn check_valid(&mut self) -> GeosResult<()> {
        self.execute();
        if !self.is_valid_var {
            let msg = self.get_error_message();
            if let Some(pt) = self.interior_intersection() {
                return Err(GeosError::topology_at_xy(msg, pt.x, pt.y));
            }
            return Err(GeosError::topology(msg));
        }
        Ok(())
    }

    /// Returns the detected interior intersection coordinate, if validation found one.
    #[inline]
    pub fn interior_intersection(&self) -> Option<Coordinate> {
        self.seg_int
            .as_ref()
            .and_then(NodingIntersectionFinder::interior_intersection_opt)
    }

    /// Returns the segment endpoints (`[p00, p01, p10, p11, ...]`) of detected
    /// non-noded intersections.
    #[inline]
    pub fn intersection_segments(&self) -> &[Coordinate] {
        self.seg_int
            .as_ref()
            .map_or(&[], NodingIntersectionFinder::intersection_segments)
    }

    /// Returns the number of non-noded intersections detected.
    #[inline]
    pub fn intersection_count(&self) -> usize {
        self.seg_int
            .as_ref()
            .map_or(0, NodingIntersectionFinder::count)
    }

    fn execute(&mut self) {
        if self.seg_int.is_some() {
            return;
        }
        self.check_interior_intersections();
    }

    fn check_interior_intersections(&mut self) {
        self.is_valid_var = true;
        let mut finder = NodingIntersectionFinder::new(LineIntersector::new());
        finder.set_find_all_intersections(self.find_all);

        let mut noder = MCIndexNoder::new();
        noder.compute_nodes_readonly(self.seg_strings, &mut finder);

        if finder.has_intersection() {
            self.is_valid_var = false;
        }
        self.seg_int = Some(finder);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::noding::segment_string::{BasicSegmentString, ContextData};

    fn basic(coords: &[(f64, f64)]) -> BasicSegmentString {
        let pts: Vec<CoordinateXY> = coords
            .iter()
            .map(|&(x, y)| CoordinateXY::new(x, y))
            .collect();
        BasicSegmentString::from_sequence(CoordinateSequence::from_xy(&pts), ContextData::None)
    }

    #[test]
    fn noding_validator_detects_crossing_endpt_interior_and_collapse() {
        // Valid noded T-junction (split at (5, 0))
        let valid = vec![
            basic(&[(0.0, 0.0), (5.0, 0.0)]),
            basic(&[(5.0, 0.0), (10.0, 0.0)]),
            basic(&[(5.0, 0.0), (5.0, 5.0)]),
        ];
        assert!(NodingValidator::new(&valid).is_valid());
        assert!(FastNodingValidator::new(&valid).is_valid());
        assert_eq!(
            FastNodingValidator::new(&valid).get_error_message(),
            "no intersections found"
        );

        // Crossing without node
        let crossing = vec![
            basic(&[(0.0, 0.0), (10.0, 10.0)]),
            basic(&[(0.0, 10.0), (10.0, 0.0)]),
        ];
        assert!(NodingValidator::new(&crossing).check_valid().is_err());
        let mut fast = FastNodingValidator::new(&crossing);
        let err = fast.check_valid().unwrap_err();
        assert!(matches!(err, GeosError::Topology { coord: Some(_), .. }));
        assert!(fast
            .get_error_message()
            .contains("found non-noded intersection between LINESTRING"));

        // Endpoint meeting interior vertex
        let endpt_interior = vec![
            basic(&[(0.0, 0.0), (5.0, 0.0), (10.0, 0.0)]),
            basic(&[(5.0, 0.0), (5.0, 5.0)]),
        ];
        assert!(NodingValidator::new(&endpt_interior).check_valid().is_err());
        assert!(!FastNodingValidator::new(&endpt_interior).is_valid());

        // Collapse a-b-a detected by NodingValidator
        let collapse = vec![basic(&[(0.0, 0.0), (5.0, 0.0), (0.0, 0.0)])];
        let err_c = NodingValidator::new(&collapse).check_valid().unwrap_err();
        assert!(err_c.message().contains("collapse"));

        // FastNodingValidator::set_find_all_intersections counts all crossings in a 3x3 grid
        let grid = vec![
            basic(&[(0.0, 1.0), (10.0, 1.0)]),
            basic(&[(0.0, 2.0), (10.0, 2.0)]),
            basic(&[(0.0, 3.0), (10.0, 3.0)]),
            basic(&[(1.0, 0.0), (1.0, 10.0)]),
            basic(&[(2.0, 0.0), (2.0, 10.0)]),
            basic(&[(3.0, 0.0), (3.0, 10.0)]),
        ];
        let mut fast_all = FastNodingValidator::new(&grid);
        fast_all.set_find_all_intersections(true);
        assert!(!fast_all.is_valid());
        assert_eq!(fast_all.intersection_count(), 9);
        assert_eq!(fast_all.intersection_segments().len(), 36);
        // Second call is idempotent
        assert!(!fast_all.is_valid());
        assert_eq!(fast_all.intersection_count(), 9);
    }
}
