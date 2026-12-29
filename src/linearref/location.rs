//! Linear location representation (`geos::linearref::LinearLocation`) matching GEOS 3.15.1
//! (`include/geos/linearref/LinearLocation.h` and `src/linearref/LinearLocation.cpp`).

use std::cmp::Ordering;
use std::fmt;

use crate::core::{Coordinate, CoordinateXYZM, GeosError, GeosResult, LineSegment};
use crate::geom::{Geometry, GeometryRef, LineString};

/// Extracts the `component_index`-th linear component (`LineString` or `LinearRing` viewed as
/// `LineString`) from `geom`, returning [`GeosError::IllegalArgument`] with `err_msg` otherwise.
#[inline]
pub(crate) fn line_component<'a>(
    geom: &'a Geometry,
    component_index: usize,
    err_msg: &'static str,
) -> GeosResult<&'a LineString> {
    match geom.geometry_n(component_index) {
        Some(GeometryRef::LineString(ls)) => Ok(ls),
        Some(GeometryRef::LinearRing(lr)) => Ok(lr.as_line_string()),
        _ => Err(GeosError::illegal_argument(err_msg)),
    }
}

/// Represents a location along a [`LineString`] or [`crate::geom::MultiLineString`].
///
/// The referenced geometry is not stored within the location and must be supplied to methods
/// that query or transform the location against a geometry.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LinearLocation {
    component_index: usize,
    segment_index: usize,
    segment_fraction: f64,
}

impl Default for LinearLocation {
    #[inline]
    fn default() -> Self {
        Self::start()
    }
}

impl LinearLocation {
    /// Creates a location referring to the start `(0, 0, 0.0)` of a linear geometry.
    #[inline]
    pub const fn start() -> Self {
        Self {
            component_index: 0,
            segment_index: 0,
            segment_fraction: 0.0,
        }
    }

    /// Creates a location on component `0` with the given `segment_index` and `segment_fraction`.
    ///
    /// Mirrors C++ `LinearLocation(size_t segmentIndex, double segmentFraction)` without calling
    /// `Self::normalize`.
    #[inline]
    pub const fn from_segment(segment_index: usize, segment_fraction: f64) -> Self {
        Self {
            component_index: 0,
            segment_index,
            segment_fraction,
        }
    }

    /// Creates a normalized location with the given `component_index`, `segment_index`, and
    /// `segment_fraction`.
    ///
    /// Mirrors C++ `LinearLocation(size_t componentIndex, size_t segmentIndex, double segmentFraction)`.
    #[inline]
    pub fn new(component_index: usize, segment_index: usize, segment_fraction: f64) -> Self {
        let mut loc = Self {
            component_index,
            segment_index,
            segment_fraction,
        };
        loc.normalize();
        loc
    }

    /// Gets a location referring to the end of a linear [`Geometry`].
    pub fn get_end_location(linear: &Geometry) -> GeosResult<Self> {
        let mut loc = Self::start();
        loc.set_to_end(linear)?;
        Ok(loc)
    }

    /// Computes the [`Coordinate`] at fraction `frac` along segment `(p0, p1)`.
    ///
    /// - If `frac <= 0.0`, returns `p0`.
    /// - If `frac >= 1.0`, returns `p1`.
    /// - Otherwise linearly interpolates X, Y, and Z (if either input Z is `NaN`, the output Z
    ///   is `NaN`).
    #[inline]
    pub fn point_along_segment_by_fraction(
        p0: &Coordinate,
        p1: &Coordinate,
        frac: f64,
    ) -> Coordinate {
        if frac <= 0.0 {
            return *p0;
        }
        if frac >= 1.0 {
            return *p1;
        }
        let x = (p1.x - p0.x) * frac + p0.x;
        let y = (p1.y - p0.y) * frac + p0.y;
        let z = (p1.z - p0.z) * frac + p0.z;
        Coordinate::new_xyz(x, y, z)
    }

    /// Computes the [`CoordinateXYZM`] at fraction `frac` along segment `(p0, p1)`.
    ///
    /// - If `frac <= 0.0`, returns `p0`.
    /// - If `frac >= 1.0`, returns `p1`.
    /// - Otherwise linearly interpolates X, Y, Z, and M (if either input Z or M is `NaN`, the
    ///   corresponding output ordinate is `NaN`).
    #[inline]
    pub fn point_along_segment_by_fraction_xyzm(
        p0: &CoordinateXYZM,
        p1: &CoordinateXYZM,
        frac: f64,
    ) -> CoordinateXYZM {
        if frac <= 0.0 {
            return *p0;
        }
        if frac >= 1.0 {
            return *p1;
        }
        let x = (p1.x - p0.x) * frac + p0.x;
        let y = (p1.y - p0.y) * frac + p0.y;
        let z = (p1.z - p0.z) * frac + p0.z;
        let m = (p1.m - p0.m) * frac + p0.m;
        CoordinateXYZM::new(x, y, z, m)
    }

    /// Ensures the individual index/fraction values are locally valid (`0.0 <= segment_fraction < 1.0`).
    fn normalize(&mut self) {
        self.segment_fraction = self.segment_fraction.clamp(0.0, 1.0);
        if self.segment_fraction == 1.0 {
            self.segment_fraction = 0.0;
            self.segment_index += 1;
        }
    }

    /// Ensures the indices are clamped to valid bounds for `linear`.
    pub fn clamp(&mut self, linear: &Geometry) -> GeosResult<()> {
        if self.component_index >= linear.num_geometries() {
            self.set_to_end(linear)?;
            return Ok(());
        }
        if self.segment_index >= linear.num_points() {
            let line = line_component(
                linear,
                self.component_index,
                "LinearLocation::clamp only works with LineString geometries",
            )?;
            let num_pts = line.num_points();
            if num_pts == 0 {
                self.segment_index = 0;
                self.segment_fraction = 0.0;
            } else {
                self.segment_index = num_pts - 1;
                self.segment_fraction = 1.0;
            }
        }
        Ok(())
    }

    /// Snaps this location to the nearest vertex on `linear_geom` if closer than `min_distance`.
    pub fn snap_to_vertex(&mut self, linear_geom: &Geometry, min_distance: f64) -> GeosResult<()> {
        if self.segment_fraction <= 0.0 || self.segment_fraction >= 1.0 {
            return Ok(());
        }
        let seg_len = self.segment_length(linear_geom)?;
        let len_to_start = self.segment_fraction * seg_len;
        let len_to_end = seg_len - len_to_start;
        if len_to_start <= len_to_end && len_to_start < min_distance {
            self.segment_fraction = 0.0;
        } else if len_to_end <= len_to_start && len_to_end < min_distance {
            self.segment_fraction = 1.0;
        }
        Ok(())
    }

    /// Returns the length of the segment in `linear_geom` containing this location.
    pub fn segment_length(&self, linear_geom: &Geometry) -> GeosResult<f64> {
        let line_comp = line_component(
            linear_geom,
            self.component_index,
            "LinearLocation::getSegmentLength only works with LineString geometries",
        )?;
        let num_pts = line_comp.num_points();
        if num_pts < 2 {
            return Err(GeosError::illegal_argument(
                "LinearLocation::getSegmentLength requires at least 2 points in component",
            ));
        }
        let seg_index = if self.segment_index >= num_pts - 1 {
            num_pts - 2
        } else {
            self.segment_index
        };
        let p0 = line_comp
            .coordinate_n(seg_index)
            .ok_or_else(|| GeosError::illegal_argument("Segment index out of bounds"))?;
        let p1 = line_comp
            .coordinate_n(seg_index + 1)
            .ok_or_else(|| GeosError::illegal_argument("Segment index out of bounds"))?;
        Ok(p0.distance(&p1))
    }

    /// Sets this location to refer to the end of `linear`.
    pub fn set_to_end(&mut self, linear: &Geometry) -> GeosResult<()> {
        let num_geoms = linear.num_geometries();
        if num_geoms == 0 {
            self.component_index = 0;
            self.segment_index = 0;
            self.segment_fraction = 0.0;
            return Ok(());
        }
        self.component_index = num_geoms - 1;
        let last_line = line_component(
            linear,
            self.component_index,
            "LinearLocation::setToEnd only works with LineString geometries",
        )?;
        let num_pts = last_line.num_points();
        if num_pts == 0 {
            self.segment_index = 0;
            self.segment_fraction = 0.0;
        } else {
            self.segment_index = num_pts - 1;
            self.segment_fraction = 1.0;
        }
        Ok(())
    }

    /// Returns the component index of this location.
    #[inline]
    pub const fn component_index(&self) -> usize {
        self.component_index
    }

    /// Returns the segment index of this location.
    #[inline]
    pub const fn segment_index(&self) -> usize {
        self.segment_index
    }

    /// Returns the segment fraction of this location.
    #[inline]
    pub const fn segment_fraction(&self) -> f64 {
        self.segment_fraction
    }

    /// Tests whether this location refers to a vertex (`segment_fraction <= 0.0 || >= 1.0`).
    #[inline]
    pub fn is_vertex(&self) -> bool {
        self.segment_fraction <= 0.0 || self.segment_fraction >= 1.0
    }

    /// Returns the interpolated [`CoordinateXYZM`] along `linear_geom` referenced by this location.
    ///
    /// Returns [`CoordinateXYZM::NULL`] when `linear_geom` is empty.
    pub fn coordinate(&self, linear_geom: &Geometry) -> GeosResult<CoordinateXYZM> {
        if linear_geom.is_empty() {
            return Ok(CoordinateXYZM::NULL);
        }
        let line_comp = line_component(
            linear_geom,
            self.component_index,
            "LinearLocation::getCoordinate only works with LineString geometries",
        )?;
        let pts = line_comp.coordinates_ro();
        if pts.is_empty() {
            return Ok(CoordinateXYZM::NULL);
        }
        if self.segment_index >= pts.len() {
            return Err(GeosError::illegal_argument(
                "LinearLocation segment index out of bounds",
            ));
        }
        let p0 = pts.get_xyzm(self.segment_index);
        if self.segment_index >= pts.len() - 1 {
            return Ok(p0);
        }
        let p1 = pts.get_xyzm(self.segment_index + 1);
        Ok(Self::point_along_segment_by_fraction_xyzm(
            &p0,
            &p1,
            self.segment_fraction,
        ))
    }

    /// Returns a [`LineSegment`] representing the segment of `linear_geom` containing this location.
    ///
    /// When this location is at the endpoint of the component, returns the component's last segment.
    pub fn segment(&self, linear_geom: &Geometry) -> GeosResult<LineSegment> {
        let line_comp = line_component(
            linear_geom,
            self.component_index,
            "LinearLocation::getSegment only works with LineString geometries",
        )?;
        let num_pts = line_comp.num_points();
        if num_pts < 2 || self.segment_index >= num_pts {
            return Err(GeosError::illegal_argument(
                "LinearLocation::getSegment requires a valid segment index on a non-empty LineString",
            ));
        }
        let p0 = line_comp
            .coordinate_n(self.segment_index)
            .ok_or_else(|| GeosError::illegal_argument("Segment index out of bounds"))?;
        if self.segment_index >= num_pts - 1 {
            let prev = line_comp
                .coordinate_n(num_pts - 2)
                .ok_or_else(|| GeosError::illegal_argument("Segment index out of bounds"))?;
            return Ok(LineSegment::new(prev, p0));
        }
        let p1 = line_comp
            .coordinate_n(self.segment_index + 1)
            .ok_or_else(|| GeosError::illegal_argument("Segment index out of bounds"))?;
        Ok(LineSegment::new(p0, p1))
    }

    /// Tests whether this location refers to a valid location on `linear_geom`.
    pub fn is_valid(&self, linear_geom: &Geometry) -> GeosResult<bool> {
        if self.component_index >= linear_geom.num_geometries() {
            return Ok(false);
        }
        let line_comp = line_component(
            linear_geom,
            self.component_index,
            "LinearLocation::isValid only works with LineString geometries",
        )?;
        let num_pts = line_comp.num_points();
        if self.segment_index > num_pts {
            return Ok(false);
        }
        if self.segment_index == num_pts && self.segment_fraction != 0.0 {
            return Ok(false);
        }
        if self.segment_fraction.is_nan()
            || self.segment_fraction < 0.0
            || self.segment_fraction > 1.0
        {
            return Ok(false);
        }
        Ok(true)
    }

    /// Compares this location with `other`, returning `-1`, `0`, or `1`.
    #[inline]
    pub fn compare_to(&self, other: &Self) -> i32 {
        Self::compare_location_values_pair(
            self.component_index,
            self.segment_index,
            self.segment_fraction,
            other.component_index,
            other.segment_index,
            other.segment_fraction,
        )
    }

    /// Compares this location against explicit `(component_index1, segment_index1, segment_fraction1)`,
    /// returning `-1`, `0`, or `1`.
    #[inline]
    pub fn compare_location_values(
        &self,
        component_index1: usize,
        segment_index1: usize,
        segment_fraction1: f64,
    ) -> i32 {
        Self::compare_location_values_pair(
            self.component_index,
            self.segment_index,
            self.segment_fraction,
            component_index1,
            segment_index1,
            segment_fraction1,
        )
    }

    /// Compares two sets of location values for order, returning `-1`, `0`, or `1`.
    #[inline]
    pub fn compare_location_values_pair(
        component_index0: usize,
        segment_index0: usize,
        segment_fraction0: f64,
        component_index1: usize,
        segment_index1: usize,
        segment_fraction1: f64,
    ) -> i32 {
        if component_index0 < component_index1 {
            return -1;
        }
        if component_index0 > component_index1 {
            return 1;
        }
        if segment_index0 < segment_index1 {
            return -1;
        }
        if segment_index0 > segment_index1 {
            return 1;
        }
        if segment_fraction0 < segment_fraction1 {
            return -1;
        }
        if segment_fraction0 > segment_fraction1 {
            return 1;
        }
        0
    }

    /// Tests whether `self` and `loc` lie on the same segment of the parent geometry.
    #[inline]
    pub fn is_on_same_segment(&self, loc: &Self) -> bool {
        if self.component_index != loc.component_index {
            return false;
        }
        if self.segment_index == loc.segment_index {
            return true;
        }
        if loc.segment_index.checked_sub(self.segment_index) == Some(1)
            && loc.segment_fraction == 0.0
        {
            return true;
        }
        if self.segment_index.checked_sub(loc.segment_index) == Some(1)
            && self.segment_fraction == 0.0
        {
            return true;
        }
        false
    }

    /// Tests whether this location is at or past the endpoint of its linear component in `linear_geom`.
    pub fn is_endpoint(&self, linear_geom: &Geometry) -> GeosResult<bool> {
        let line_comp = line_component(
            linear_geom,
            self.component_index,
            "LinearLocation::isEndpoint only works with LineString geometries",
        )?;
        let num_pts = line_comp.num_points();
        if num_pts == 0 {
            return Ok(true);
        }
        let nseg = num_pts - 1;
        Ok(self.segment_index >= nseg
            || (self.segment_index == nseg && self.segment_fraction >= 1.0))
    }
}

impl PartialOrd for LinearLocation {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        match self.component_index.cmp(&other.component_index) {
            Ordering::Equal => match self.segment_index.cmp(&other.segment_index) {
                Ordering::Equal => self.segment_fraction.partial_cmp(&other.segment_fraction),
                ord => Some(ord),
            },
            ord => Some(ord),
        }
    }
}

impl fmt::Display for LinearLocation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "LinearLoc[{}, {}, {}]",
            self.component_index, self.segment_index, self.segment_fraction
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{Coord, CoordinateSequence, CoordinateXY};
    use crate::geom::GeometryFactory;

    fn make_line_2d(pts: &[(f64, f64)]) -> Geometry {
        let gf = GeometryFactory::new();
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_line_string(CoordinateSequence::from_xy(&coords))
            .unwrap()
            .into()
    }

    fn make_line_xyzm(pts: &[(f64, f64, f64, f64)]) -> Geometry {
        let gf = GeometryFactory::new();
        let coords: Vec<CoordinateXYZM> = pts
            .iter()
            .map(|&(x, y, z, m)| CoordinateXYZM::new(x, y, z, m))
            .collect();
        gf.create_line_string(CoordinateSequence::from_xyzm(&coords))
            .unwrap()
            .into()
    }

    #[test]
    fn constructors_and_normalization() {
        let s = LinearLocation::start();
        assert_eq!(s.component_index(), 0);
        assert_eq!(s.segment_index(), 0);
        assert_eq!(s.segment_fraction(), 0.0);
        assert!(s.is_vertex());

        // 3-arg new normalizes fraction
        let neg = LinearLocation::new(1, 2, -0.5);
        assert_eq!(neg, LinearLocation::new(1, 2, 0.0));

        let one = LinearLocation::new(1, 2, 1.0);
        assert_eq!(one.component_index(), 1);
        assert_eq!(one.segment_index(), 3);
        assert_eq!(one.segment_fraction(), 0.0);

        let over = LinearLocation::new(0, 4, 2.5);
        assert_eq!(over.segment_index(), 5);
        assert_eq!(over.segment_fraction(), 0.0);

        let mid = LinearLocation::new(0, 1, 0.25);
        assert!(!mid.is_vertex());
        assert_eq!(format!("{mid}"), "LinearLoc[0, 1, 0.25]");

        // 2-arg from_segment does not normalize, matching C++ GEOS
        let raw = LinearLocation::from_segment(2, 1.0);
        assert_eq!(raw.component_index(), 0);
        assert_eq!(raw.segment_index(), 2);
        assert_eq!(raw.segment_fraction(), 1.0);
        assert!(raw.is_vertex());
    }

    #[test]
    fn point_along_segment_interpolation() {
        let p0 = Coordinate::new_xyz(0.0, 0.0, 10.0);
        let p1 = Coordinate::new_xyz(10.0, 20.0, 30.0);

        let at_start = LinearLocation::point_along_segment_by_fraction(&p0, &p1, -0.1);
        assert!(at_start.equals_3d(&p0));
        let at_end = LinearLocation::point_along_segment_by_fraction(&p0, &p1, 1.5);
        assert!(at_end.equals_3d(&p1));
        let at_mid = LinearLocation::point_along_segment_by_fraction(&p0, &p1, 0.25);
        assert_eq!(at_mid.x, 2.5);
        assert_eq!(at_mid.y, 5.0);
        assert_eq!(at_mid.z, 15.0);

        // NaN Z propagates as NaN
        let p0_2d = Coordinate::new(0.0, 0.0);
        let mid_nan = LinearLocation::point_along_segment_by_fraction(&p0_2d, &p1, 0.5);
        assert_eq!(mid_nan.x, 5.0);
        assert_eq!(mid_nan.y, 10.0);
        assert!(mid_nan.z.is_nan());

        // XYZM interpolation
        let q0 = CoordinateXYZM::new(0.0, 0.0, 2.0, 100.0);
        let q1 = CoordinateXYZM::new(4.0, 8.0, 6.0, 200.0);
        let qmid = LinearLocation::point_along_segment_by_fraction_xyzm(&q0, &q1, 0.5);
        assert!(qmid.equals_4d(&CoordinateXYZM::new(2.0, 4.0, 4.0, 150.0)));
    }

    #[test]
    fn end_location_coordinate_segment_and_clamp() {
        let line = make_line_xyzm(&[(0.0, 0.0, 1.0, 10.0), (10.0, 0.0, 5.0, 30.0)]);
        let end = LinearLocation::get_end_location(&line).unwrap();
        assert_eq!(end.component_index(), 0);
        assert_eq!(end.segment_index(), 1);
        assert_eq!(end.segment_fraction(), 1.0);
        assert!(end.is_endpoint(&line).unwrap());
        assert!(end.is_valid(&line).unwrap());

        let mid = LinearLocation::new(0, 0, 0.5);
        let c = mid.coordinate(&line).unwrap();
        assert!(c.equals_4d(&CoordinateXYZM::new(5.0, 0.0, 3.0, 20.0)));
        assert!(!mid.is_endpoint(&line).unwrap());
        assert_eq!(mid.segment_length(&line).unwrap(), 10.0);

        let seg_mid = mid.segment(&line).unwrap();
        assert_eq!(seg_mid.p0.to_xy(), CoordinateXY::new(0.0, 0.0));
        assert_eq!(seg_mid.p1.to_xy(), CoordinateXY::new(10.0, 0.0));

        let seg_end = end.segment(&line).unwrap();
        assert_eq!(seg_end.p0.to_xy(), CoordinateXY::new(0.0, 0.0));
        assert_eq!(seg_end.p1.to_xy(), CoordinateXY::new(10.0, 0.0));

        // Clamp out-of-range component and segment
        let mut oob_comp = LinearLocation::new(5, 0, 0.3);
        assert!(!oob_comp.is_valid(&line).unwrap());
        oob_comp.clamp(&line).unwrap();
        assert_eq!(oob_comp, end);

        let mut oob_seg = LinearLocation::new(0, 9, 0.3);
        assert!(!oob_seg.is_valid(&line).unwrap());
        oob_seg.clamp(&line).unwrap();
        assert_eq!(oob_seg, end);
    }

    #[test]
    fn snap_to_vertex_and_same_segment() {
        let line = make_line_2d(&[(0.0, 0.0), (10.0, 0.0), (20.0, 0.0)]);

        let mut near_start = LinearLocation::new(0, 0, 0.05);
        near_start.snap_to_vertex(&line, 1.0).unwrap();
        assert_eq!(near_start.segment_fraction(), 0.0);

        let mut near_end = LinearLocation::new(0, 0, 0.95);
        near_end.snap_to_vertex(&line, 1.0).unwrap();
        assert_eq!(near_end.segment_fraction(), 1.0);

        let mut tie_mid = LinearLocation::new(0, 0, 0.5);
        tie_mid.snap_to_vertex(&line, 6.0).unwrap();
        assert_eq!(tie_mid.segment_fraction(), 0.0);

        let mut far = LinearLocation::new(0, 0, 0.5);
        far.snap_to_vertex(&line, 1.0).unwrap();
        assert_eq!(far.segment_fraction(), 0.5);

        // is_on_same_segment checks both directions safely (no unsigned underflow)
        let a = LinearLocation::new(0, 0, 0.5);
        let b = LinearLocation::new(0, 1, 0.0);
        let c = LinearLocation::new(0, 1, 0.2);
        let d = LinearLocation::new(1, 0, 0.5);
        assert!(a.is_on_same_segment(&b));
        assert!(b.is_on_same_segment(&a));
        assert!(!a.is_on_same_segment(&c));
        assert!(!c.is_on_same_segment(&a));
        assert!(!a.is_on_same_segment(&d));
    }

    #[test]
    fn empty_linear_ring_and_non_linear_errors() {
        let gf = GeometryFactory::new();

        // Empty LineString
        let empty_ls: Geometry = gf.create_empty_line_string(false, false).into();
        let end_empty = LinearLocation::get_end_location(&empty_ls).unwrap();
        assert_eq!(end_empty, LinearLocation::start());
        assert!(end_empty.coordinate(&empty_ls).unwrap().is_null());
        assert!(end_empty.is_endpoint(&empty_ls).unwrap());

        // Empty MultiLineString
        let empty_mls: Geometry = gf.create_empty_multi_line_string().into();
        let end_empty_mls = LinearLocation::get_end_location(&empty_mls).unwrap();
        assert_eq!(end_empty_mls, LinearLocation::start());
        assert!(end_empty_mls.coordinate(&empty_mls).unwrap().is_null());

        // LinearRing works just like LineString (C++ inheritance)
        let ring: Geometry = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(4.0, 0.0),
                CoordinateXY::new(4.0, 4.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let ring_end = LinearLocation::get_end_location(&ring).unwrap();
        assert_eq!(ring_end.segment_index(), 3);
        assert_eq!(
            LinearLocation::new(0, 0, 0.5)
                .coordinate(&ring)
                .unwrap()
                .to_xy(),
            CoordinateXY::new(2.0, 0.0)
        );

        // Non-linear geometry returns IllegalArgument
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        assert!(LinearLocation::get_end_location(&pt).is_err());
        assert!(LinearLocation::start().coordinate(&pt).is_err());
        assert!(LinearLocation::start().segment(&pt).is_err());
        assert!(LinearLocation::start().is_valid(&pt).is_err());
        assert!(LinearLocation::start().is_endpoint(&pt).is_err());
    }

    #[test]
    fn comparison_ordering() {
        let a = LinearLocation::new(0, 0, 0.2);
        let b = LinearLocation::new(0, 0, 0.8);
        let c = LinearLocation::new(0, 1, 0.0);
        let d = LinearLocation::new(1, 0, 0.0);

        assert_eq!(a.compare_to(&a), 0);
        assert_eq!(a.compare_to(&b), -1);
        assert_eq!(b.compare_to(&a), 1);
        assert_eq!(b.compare_to(&c), -1);
        assert_eq!(c.compare_to(&d), -1);
        assert!(a < b && b < c && c < d);
        assert_eq!(b.compare_location_values(0, 1, 0.0), -1);
        assert_eq!(
            LinearLocation::compare_location_values_pair(1, 0, 0.0, 0, 9, 0.9),
            1
        );
    }
}
