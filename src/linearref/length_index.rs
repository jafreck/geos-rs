//! Length-based linear referencing (`geos::linearref::LengthIndexOfPoint` and
//! `geos::linearref::LengthIndexedLine`) matching GEOS 3.15.1 (`LengthIndexOfPoint.h/.cpp`
//! and `LengthIndexedLine.h/.cpp`).

use crate::core::{Coord, Coordinate, CoordinateXYZM, GeosError, GeosResult, LineSegment};
use crate::geom::Geometry;

use crate::linearref::extract::ExtractLineByLocation;
use crate::linearref::iterator::LinearIterator;
use crate::linearref::length_map::LengthLocationMap;
use crate::linearref::location::LinearLocation;
use crate::linearref::location_index::{LocationIndexOfLine, LocationIndexedLine};

/// Computes the cumulative length index of the point on a linear [`Geometry`] nearest a given
/// coordinate.
///
/// When the nearest point is not unique, always computes the nearest point closest to the start
/// of the geometry.
#[derive(Debug, Clone, Copy)]
pub struct LengthIndexOfPoint<'a> {
    linear_geom: &'a Geometry,
}

impl LengthIndexOfPoint<'_> {
    /// Finds the nearest cumulative length index along `linear_geom` to `input_pt`.
    pub fn index_of_point(linear_geom: &Geometry, input_pt: &impl Coord) -> GeosResult<f64> {
        LengthIndexOfPoint::new(linear_geom).index_of(input_pt)
    }

    /// Finds the nearest cumulative length index along `linear_geom` to `input_pt` strictly after
    /// `min_index`.
    pub fn index_of_after_point(
        linear_geom: &Geometry,
        input_pt: &impl Coord,
        min_index: f64,
    ) -> GeosResult<f64> {
        LengthIndexOfPoint::new(linear_geom).index_of_after(input_pt, min_index)
    }
}

impl<'a> LengthIndexOfPoint<'a> {
    /// Creates a new `LengthIndexOfPoint` referencing `linear_geom`.
    #[inline]
    pub const fn new(linear_geom: &'a Geometry) -> Self {
        Self { linear_geom }
    }

    /// Finds the nearest cumulative length index along the linear geometry to `input_pt`.
    ///
    /// Returns `-1.0` if the geometry has no segments (e.g. empty linear geometry) or `input_pt`
    /// has `NaN` ordinates.
    pub fn index_of(&self, input_pt: &impl Coord) -> GeosResult<f64> {
        self.index_of_from_start(input_pt, -1.0)
    }

    /// Finds the nearest cumulative length index along the linear geometry to `input_pt` strictly
    /// after `min_index`.
    ///
    /// - If `min_index < 0.0`, delegates to [`Self::index_of`].
    /// - If `min_index` is past the end of the line (`end_index < min_index`), returns `end_index`.
    /// - Otherwise returns the closest measure strictly greater than `min_index`, or
    ///   [`GeosError::IllegalArgument`] if no such measure exists.
    pub fn index_of_after(&self, input_pt: &impl Coord, min_index: f64) -> GeosResult<f64> {
        if min_index < 0.0 {
            return self.index_of(input_pt);
        }

        // Sanity check for min_index past end of line
        let end_index = self.linear_geom.length();
        if end_index < min_index {
            return Ok(end_index);
        }

        let closest_after = self.index_of_from_start(input_pt, min_index)?;
        if closest_after <= min_index {
            return Err(GeosError::illegal_argument(
                "computed index is before specified minimum index",
            ));
        }
        Ok(closest_after)
    }

    fn index_of_from_start(&self, input_pt: &impl Coord, min_index: f64) -> GeosResult<f64> {
        let mut min_distance = f64::INFINITY;
        let mut pt_measure = min_index;
        let mut segment_start_measure = 0.0;

        let mut it = LinearIterator::new(self.linear_geom)?;
        while it.has_next() {
            if !it.is_end_of_line() {
                if let (Some(p0), Some(p1)) = (it.segment_start(), it.segment_end()) {
                    let seg = LineSegment::new(p0, p1);
                    let seg_distance = seg.distance_point(input_pt);
                    let seg_measure_to_pt =
                        Self::segment_nearest_measure(&seg, input_pt, segment_start_measure);
                    if seg_distance < min_distance && seg_measure_to_pt > min_index {
                        pt_measure = seg_measure_to_pt;
                        min_distance = seg_distance;
                    }
                    segment_start_measure += seg.length();
                }
            }
            it.advance()?;
        }

        Ok(pt_measure)
    }

    #[inline]
    fn segment_nearest_measure(
        seg: &LineSegment,
        input_pt: &impl Coord,
        segment_start_measure: f64,
    ) -> f64 {
        let proj_factor = seg.projection_factor(input_pt);
        if proj_factor <= 0.0 {
            return segment_start_measure;
        }
        if proj_factor <= 1.0 {
            return segment_start_measure + proj_factor * seg.length();
        }
        segment_start_measure + seg.length()
    }
}

/// Supports linear referencing along a linear [`Geometry`] using cumulative length as the index.
///
/// Negative length values are measured backwards from the end of the geometry.
/// Out-of-range index values are clamped to `[0.0, length]`.
#[derive(Debug, Clone, Copy)]
pub struct LengthIndexedLine<'a> {
    linear_geom: &'a Geometry,
}

impl<'a> LengthIndexedLine<'a> {
    /// Constructs a `LengthIndexedLine` referencing `linear_geom`.
    #[inline]
    pub const fn new(linear_geom: &'a Geometry) -> Self {
        Self { linear_geom }
    }

    /// Computes the [`CoordinateXYZM`] for the point on the line at `index`.
    ///
    /// Out-of-range indices clamp to the start or end of the line.
    /// Z and M ordinates are interpolated from the containing segment when present.
    /// Returns [`CoordinateXYZM::NULL`] for empty linear geometries.
    pub fn extract_point(&self, index: f64) -> GeosResult<CoordinateXYZM> {
        let loc = LengthLocationMap::location(self.linear_geom, index)?;
        loc.coordinate(self.linear_geom)
    }

    /// Computes the [`Coordinate`] for the point on the line at `index`, offset perpendicularly
    /// by `offset_distance` (positive to the left, negative to the right).
    pub fn extract_point_offset(&self, index: f64, offset_distance: f64) -> GeosResult<Coordinate> {
        let loc = LengthLocationMap::location(self.linear_geom, index)?;
        loc.segment(self.linear_geom)?
            .point_along_offset(loc.segment_fraction(), offset_distance)
    }

    /// Computes the subline for the interval between `start_index` and `end_index`.
    ///
    /// Negative indices are measured from the end of the line, out-of-range indices are clamped,
    /// and if `end_index` lies before `start_index` the computed geometry is reversed.
    pub fn extract_line(&self, start_index: f64, end_index: f64) -> GeosResult<Geometry> {
        if start_index.is_nan() {
            return Err(GeosError::illegal_argument("startIndex is NaN"));
        }
        if end_index.is_nan() {
            return Err(GeosError::illegal_argument("endIndex is NaN"));
        }

        // Validate that linear_geom is lineal, matching C++ GEOS `LocationIndexedLine lil(linearGeom)`
        let _lil = LocationIndexedLine::new(self.linear_geom)?;
        let start_index2 = self.clamp_index(start_index);
        let end_index2 = self.clamp_index(end_index);
        // If extracted line is zero-length, resolve start lower as well to ensure they are equal
        let resolve_start_lower = start_index2 == end_index2;
        let start_loc = self.location_of_resolved(start_index2, resolve_start_lower)?;
        let end_loc = self.location_of(end_index2)?;
        ExtractLineByLocation::extract(self.linear_geom, &start_loc, &end_loc)
    }

    fn location_of(&self, index: f64) -> GeosResult<LinearLocation> {
        LengthLocationMap::location(self.linear_geom, index)
    }

    fn location_of_resolved(&self, index: f64, resolve_lower: bool) -> GeosResult<LinearLocation> {
        LengthLocationMap::location_with_resolve(self.linear_geom, index, resolve_lower)
    }

    /// Computes the minimum length index for a point on or near the line.
    pub fn index_of(&self, pt: &impl Coord) -> GeosResult<f64> {
        LengthIndexOfPoint::index_of_point(self.linear_geom, pt)
    }

    /// Finds the nearest length index for `pt` strictly greater than `min_index`.
    pub fn index_of_after(&self, pt: &impl Coord, min_index: f64) -> GeosResult<f64> {
        LengthIndexOfPoint::index_of_after_point(self.linear_geom, pt, min_index)
    }

    /// Computes the `[start, end]` length indices for a conforming subline of this line.
    pub fn indices_of(&self, sub_line: &Geometry) -> GeosResult<[f64; 2]> {
        let loc_index = LocationIndexOfLine::indices_of_line(self.linear_geom, sub_line)?;
        let start = LengthLocationMap::length(self.linear_geom, &loc_index[0])?;
        let end = LengthLocationMap::length(self.linear_geom, &loc_index[1])?;
        Ok([start, end])
    }

    /// Computes the length index of the closest point on the line to `pt`.
    pub fn project(&self, pt: &impl Coord) -> GeosResult<f64> {
        LengthIndexOfPoint::index_of_point(self.linear_geom, pt)
    }

    /// Returns the length index of the start of the line (`0.0`).
    #[inline]
    pub const fn start_index(&self) -> f64 {
        0.0
    }

    /// Returns the length index of the end of the line (total 2D length).
    #[inline]
    pub fn end_index(&self) -> f64 {
        self.linear_geom.length()
    }

    /// Tests whether `index` is in the valid `[0.0, length]` index range for this line.
    #[inline]
    pub fn is_valid_index(&self, index: f64) -> bool {
        index >= self.start_index() && index <= self.end_index()
    }

    /// Clamps `index` (translating negative values from the end) into `[0.0, length]`.
    #[inline]
    pub fn clamp_index(&self, index: f64) -> f64 {
        let pos_index = self.positive_index(index);
        let start_index = self.start_index();
        if pos_index < start_index {
            return start_index;
        }
        let end_index = self.end_index();
        if pos_index > end_index {
            return end_index;
        }
        pos_index
    }

    #[inline]
    fn positive_index(&self, index: f64) -> f64 {
        if index >= 0.0 {
            index
        } else {
            self.linear_geom.length() + index
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::{GeometryFactory, GeometryTypeId};

    fn make_line(pts: &[(f64, f64)]) -> Geometry {
        let gf = GeometryFactory::new();
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_line_string(CoordinateSequence::from_xy(&coords))
            .unwrap()
            .into()
    }

    fn make_multiline(lines: &[&[(f64, f64)]]) -> Geometry {
        let gf = GeometryFactory::new();
        let geoms = lines
            .iter()
            .map(|pts| {
                let coords: Vec<CoordinateXY> =
                    pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
                gf.create_line_string(CoordinateSequence::from_xy(&coords))
                    .unwrap()
            })
            .collect();
        gf.create_multi_line_string(geoms).into()
    }

    #[test]
    fn length_index_of_point_and_after() {
        let ring = make_line(&[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 10.0),
            (0.0, 10.0),
            (0.0, 0.0),
        ]);

        assert_eq!(
            LengthIndexOfPoint::index_of_point(&ring, &CoordinateXY::new(5.0, 2.0)).unwrap(),
            5.0
        );
        assert_eq!(
            LengthIndexOfPoint::index_of_point(&ring, &CoordinateXY::new(0.0, 0.0)).unwrap(),
            0.0
        );
        assert_eq!(
            LengthIndexOfPoint::index_of_after_point(&ring, &CoordinateXY::new(0.0, 0.0), 0.0)
                .unwrap(),
            40.0
        );

        // Negative min_index delegates to index_of
        assert_eq!(
            LengthIndexOfPoint::index_of_after_point(&ring, &CoordinateXY::new(0.0, 0.0), -5.0)
                .unwrap(),
            0.0
        );

        // min_index past end returns end_index
        assert_eq!(
            LengthIndexOfPoint::index_of_after_point(&ring, &CoordinateXY::new(5.0, 0.0), 50.0)
                .unwrap(),
            40.0
        );

        // min_index == end_index has no strictly greater measure => error
        assert!(LengthIndexOfPoint::index_of_after_point(
            &ring,
            &CoordinateXY::new(5.0, 0.0),
            40.0
        )
        .is_err());

        // Empty line returns -1.0; zero-length line returns 0.0
        let gf = GeometryFactory::new();
        let empty: Geometry = gf.create_empty_line_string(false, false).into();
        assert_eq!(
            LengthIndexOfPoint::index_of_point(&empty, &CoordinateXY::new(1.0, 1.0)).unwrap(),
            -1.0
        );
        let zero = make_line(&[(3.0, 4.0), (3.0, 4.0)]);
        assert_eq!(
            LengthIndexOfPoint::index_of_point(&zero, &CoordinateXY::new(10.0, 4.0)).unwrap(),
            0.0
        );
    }

    #[test]
    fn length_indexed_line_interpolate_project_and_indices_of() {
        let gf = GeometryFactory::new();
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xyzm(&[
                CoordinateXYZM::new(0.0, 0.0, 1.0, 10.0),
                CoordinateXYZM::new(10.0, 0.0, 5.0, 50.0),
                CoordinateXYZM::new(10.0, 10.0, 9.0, 90.0),
            ]))
            .unwrap()
            .into();

        let lil = LengthIndexedLine::new(&line);
        assert_eq!(lil.start_index(), 0.0);
        assert_eq!(lil.end_index(), 20.0);
        assert!(lil.is_valid_index(0.0));
        assert!(lil.is_valid_index(20.0));
        assert!(!lil.is_valid_index(-0.1));
        assert!(!lil.is_valid_index(20.1));

        // Clamping with negative and out-of-range indices
        assert_eq!(lil.clamp_index(-5.0), 15.0);
        assert_eq!(lil.clamp_index(-25.0), 0.0);
        assert_eq!(lil.clamp_index(30.0), 20.0);

        // Interpolate with XYZM (positive, negative, clamped)
        assert!(lil
            .extract_point(5.0)
            .unwrap()
            .equals_4d(&CoordinateXYZM::new(5.0, 0.0, 3.0, 30.0)));
        assert!(lil
            .extract_point(-5.0)
            .unwrap()
            .equals_4d(&CoordinateXYZM::new(10.0, 5.0, 7.0, 70.0)));
        assert!(lil
            .extract_point(100.0)
            .unwrap()
            .equals_4d(&CoordinateXYZM::new(10.0, 10.0, 9.0, 90.0)));

        // Offset interpolation
        assert_eq!(
            lil.extract_point_offset(5.0, 3.0).unwrap().to_xy(),
            CoordinateXY::new(5.0, 3.0)
        );
        assert_eq!(
            lil.extract_point_offset(15.0, -2.0).unwrap().to_xy(),
            CoordinateXY::new(12.0, 5.0)
        );

        // Project and indices_of
        assert_eq!(lil.project(&CoordinateXY::new(10.0, 6.0)).unwrap(), 16.0);
        let sub = make_line(&[(5.0, 0.0), (10.0, 0.0), (10.0, 5.0)]);
        assert_eq!(lil.indices_of(&sub).unwrap(), [5.0, 15.0]);

        // Empty line extract_point returns CoordinateXYZM::NULL
        let empty: Geometry = gf.create_empty_line_string(false, false).into();
        assert!(LengthIndexedLine::new(&empty)
            .extract_point(0.0)
            .unwrap()
            .is_null());
    }

    #[test]
    fn length_indexed_line_extract_line_and_substring_cases() {
        let mls = make_multiline(&[&[(0.0, 0.0), (10.0, 0.0)], &[(20.0, 0.0), (30.0, 0.0)]]);
        let lil = LengthIndexedLine::new(&mls);

        // Extracting exact second component [10, 20] resolves start higher to component 1
        let comp1 = lil.extract_line(10.0, 20.0).unwrap();
        assert_eq!(comp1.geometry_type_id(), GeometryTypeId::LineString);
        assert_eq!(
            comp1.as_line_string().unwrap().coordinates_ro().to_vec_xy(),
            vec![CoordinateXY::new(20.0, 0.0), CoordinateXY::new(30.0, 0.0)]
        );

        // Zero-length extraction at boundary [10, 10] resolves start lower so start == end
        let zero_at_10 = lil.extract_line(10.0, 10.0).unwrap();
        assert_eq!(zero_at_10.geometry_type_id(), GeometryTypeId::LineString);
        assert_eq!(
            zero_at_10
                .as_line_string()
                .unwrap()
                .coordinates_ro()
                .to_vec_xy(),
            vec![CoordinateXY::new(10.0, 0.0), CoordinateXY::new(10.0, 0.0)]
        );

        // Fractional substring across both components: 0.25..0.75 of length 20 => 5..15
        let len = mls.length();
        let sub = lil.extract_line(0.25 * len, 0.75 * len).unwrap();
        assert_eq!(sub.geometry_type_id(), GeometryTypeId::MultiLineString);
        let sub_mls = sub.as_multi_line_string().unwrap();
        assert_eq!(
            sub_mls.geometry_n(0).unwrap().coordinates_ro().to_vec_xy(),
            vec![CoordinateXY::new(5.0, 0.0), CoordinateXY::new(10.0, 0.0)]
        );
        assert_eq!(
            sub_mls.geometry_n(1).unwrap().coordinates_ro().to_vec_xy(),
            vec![CoordinateXY::new(20.0, 0.0), CoordinateXY::new(25.0, 0.0)]
        );

        // Reversed extraction (end < start)
        let line = make_line(&[(0.0, 0.0), (10.0, 0.0)]);
        let rev = LengthIndexedLine::new(&line)
            .extract_line(8.0, 2.0)
            .unwrap();
        assert_eq!(
            rev.as_line_string().unwrap().coordinates_ro().to_vec_xy(),
            vec![CoordinateXY::new(8.0, 0.0), CoordinateXY::new(2.0, 0.0)]
        );

        // Negative start/end indices
        let neg = LengthIndexedLine::new(&line)
            .extract_line(-3.0, 10.0)
            .unwrap();
        assert_eq!(
            neg.as_line_string().unwrap().coordinates_ro().to_vec_xy(),
            vec![CoordinateXY::new(7.0, 0.0), CoordinateXY::new(10.0, 0.0)]
        );

        // NaN indices and non-linear geometry errors
        assert!(lil.extract_line(f64::NAN, 1.0).is_err());
        assert!(lil.extract_line(0.0, f64::NAN).is_err());

        let gf = GeometryFactory::new();
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        assert!(LengthIndexedLine::new(&pt).extract_line(0.0, 1.0).is_err());

        // Empty MultiLineString extraction returns empty geometry
        let empty_mls: Geometry = gf.create_empty_multi_line_string().into();
        let empty_out = LengthIndexedLine::new(&empty_mls)
            .extract_line(0.0, 1.0)
            .unwrap();
        assert!(empty_out.is_empty());
    }
}
