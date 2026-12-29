//! Location-based linear referencing (`geos::linearref::LocationIndexOfPoint`,
//! `geos::linearref::LocationIndexOfLine`, and `geos::linearref::LocationIndexedLine`)
//! matching GEOS 3.15.1 (`LocationIndexOfPoint.h/.cpp`, `LocationIndexOfLine.h/.cpp`,
//! and `LocationIndexedLine.h`).

use crate::core::{Coord, Coordinate, CoordinateXYZM, GeosError, GeosResult, LineSegment};
use crate::geom::Geometry;

use crate::linearref::extract::ExtractLineByLocation;
use crate::linearref::iterator::LinearIterator;
use crate::linearref::location::{line_component, LinearLocation};

/// Computes the [`LinearLocation`] of the point on a linear [`Geometry`] nearest a given
/// coordinate.
///
/// When the nearest point is not unique, always computes the nearest point closest to the start
/// of the geometry.
#[derive(Debug, Clone, Copy)]
pub struct LocationIndexOfPoint<'a> {
    linear_geom: &'a Geometry,
}

impl LocationIndexOfPoint<'_> {
    /// Finds the nearest [`LinearLocation`] along `linear_geom` to `input_pt`.
    pub fn index_of_point(
        linear_geom: &Geometry,
        input_pt: &impl Coord,
    ) -> GeosResult<LinearLocation> {
        LocationIndexOfPoint::new(linear_geom).index_of(input_pt)
    }

    /// Finds the nearest [`LinearLocation`] along `linear_geom` to `input_pt` strictly after
    /// `min_index` (when `Some`), or from the start (when `None`).
    pub fn index_of_after_point(
        linear_geom: &Geometry,
        input_pt: &impl Coord,
        min_index: Option<&LinearLocation>,
    ) -> GeosResult<LinearLocation> {
        LocationIndexOfPoint::new(linear_geom).index_of_after(input_pt, min_index)
    }
}

impl<'a> LocationIndexOfPoint<'a> {
    /// Creates a new `LocationIndexOfPoint` referencing `linear_geom`.
    #[inline]
    pub const fn new(linear_geom: &'a Geometry) -> Self {
        Self { linear_geom }
    }

    /// Finds the nearest [`LinearLocation`] along the linear geometry to `input_pt`.
    pub fn index_of(&self, input_pt: &impl Coord) -> GeosResult<LinearLocation> {
        self.index_of_from_start(input_pt, None)
    }

    /// Finds the nearest [`LinearLocation`] along the linear geometry to `input_pt` after
    /// `min_index`.
    ///
    /// If `min_index` is `None`, delegates to [`Self::index_of`].
    /// If `min_index` is at or past the end of the geometry, returns the end location.
    pub fn index_of_after(
        &self,
        input_pt: &impl Coord,
        min_index: Option<&LinearLocation>,
    ) -> GeosResult<LinearLocation> {
        let Some(min_loc) = min_index else {
            return self.index_of(input_pt);
        };

        // Sanity check for min_loc at or past end of line
        let end_loc = LinearLocation::get_end_location(self.linear_geom)?;
        if end_loc.compare_to(min_loc) <= 0 {
            return Ok(end_loc);
        }

        let closest_after = self.index_of_from_start(input_pt, Some(min_loc))?;
        if closest_after.compare_to(min_loc) < 0 {
            return Err(GeosError::illegal_argument(
                "computed location is before specified minimum location",
            ));
        }
        Ok(closest_after)
    }

    fn index_of_from_start(
        &self,
        input_pt: &impl Coord,
        min_index: Option<&LinearLocation>,
    ) -> GeosResult<LinearLocation> {
        let mut min_distance = f64::INFINITY;
        let mut min_component_index = 0usize;
        let mut min_segment_index = 0usize;
        let mut min_frac = -1.0f64;

        let mut it = LinearIterator::new(self.linear_geom)?;
        while it.has_next() {
            if !it.is_end_of_line() {
                if let (Some(p0), Some(p1)) = (it.segment_start(), it.segment_end()) {
                    let seg = LineSegment::new(p0, p1);
                    let seg_distance = seg.distance_point(input_pt);
                    let seg_frac = seg.segment_fraction(input_pt);

                    let candidate_component_index = it.component_index();
                    let candidate_segment_index = it.vertex_index();
                    if seg_distance < min_distance {
                        let after_min = match min_index {
                            None => true,
                            Some(min_loc) => {
                                min_loc.compare_location_values(
                                    candidate_component_index,
                                    candidate_segment_index,
                                    seg_frac,
                                ) < 0
                            }
                        };
                        if after_min {
                            min_component_index = candidate_component_index;
                            min_segment_index = candidate_segment_index;
                            min_frac = seg_frac;
                            min_distance = seg_distance;
                        }
                    }
                }
            }
            it.advance()?;
        }

        Ok(LinearLocation::new(
            min_component_index,
            min_segment_index,
            min_frac,
        ))
    }
}

/// Determines the start and end [`LinearLocation`]s of a subline along a linear [`Geometry`].
#[derive(Debug, Clone, Copy)]
pub struct LocationIndexOfLine<'a> {
    linear_geom: &'a Geometry,
}

impl LocationIndexOfLine<'_> {
    /// Determines the `[start, end]` [`LinearLocation`] pair of `sub_line` along `linear_geom`.
    pub fn indices_of_line(
        linear_geom: &Geometry,
        sub_line: &Geometry,
    ) -> GeosResult<[LinearLocation; 2]> {
        LocationIndexOfLine::new(linear_geom).indices_of(sub_line)
    }
}

impl<'a> LocationIndexOfLine<'a> {
    /// Creates a new `LocationIndexOfLine` referencing `linear_geom`.
    #[inline]
    pub const fn new(linear_geom: &'a Geometry) -> Self {
        Self { linear_geom }
    }

    /// Determines the `[start, end]` [`LinearLocation`] pair of `sub_line` along the referenced
    /// linear geometry.
    pub fn indices_of(&self, sub_line: &Geometry) -> GeosResult<[LinearLocation; 2]> {
        let err_msg =
            "LocationIndexOfLine::indicesOf only works with geometry collections of LineString";
        let num_geoms = sub_line.num_geometries();
        if num_geoms == 0 {
            return Err(GeosError::illegal_argument(err_msg));
        }
        let first_line = line_component(sub_line, 0, err_msg)?;
        let last_line = line_component(sub_line, num_geoms - 1, err_msg)?;

        let start_pt = first_line.coordinate_n(0).ok_or_else(|| {
            GeosError::illegal_argument(
                "LocationIndexOfLine::indicesOf requires non-empty LineString",
            )
        })?;
        let end_pt = last_line
            .num_points()
            .checked_sub(1)
            .and_then(|idx| last_line.coordinate_n(idx))
            .ok_or_else(|| {
                GeosError::illegal_argument(
                    "LocationIndexOfLine::indicesOf requires non-empty LineString",
                )
            })?;

        let loc_pt = LocationIndexOfPoint::new(self.linear_geom);
        let loc0 = loc_pt.index_of(&start_pt)?;

        let loc1 = if sub_line.length() == 0.0 {
            loc0
        } else {
            loc_pt.index_of_after(&end_pt, Some(&loc0))?
        };

        Ok([loc0, loc1])
    }
}

/// Supports linear referencing along a linear [`Geometry`] using [`LinearLocation`] as the index.
#[derive(Debug, Clone, Copy)]
pub struct LocationIndexedLine<'a> {
    linear_geom: &'a Geometry,
}

impl<'a> LocationIndexedLine<'a> {
    /// Constructs a `LocationIndexedLine` referencing `linear_geom`.
    ///
    /// Returns [`GeosError::IllegalArgument`] if `linear_geom` is not lineal.
    pub fn new(linear_geom: &'a Geometry) -> GeosResult<Self> {
        if !linear_geom.is_lineal() {
            return Err(GeosError::illegal_argument("Input geometry must be linear"));
        }
        Ok(Self { linear_geom })
    }

    /// Computes the [`CoordinateXYZM`] for the point on the line at `index`.
    ///
    /// Z and M ordinates are interpolated from the segment containing `index` when present.
    pub fn extract_point(&self, index: &LinearLocation) -> GeosResult<CoordinateXYZM> {
        index.coordinate(self.linear_geom)
    }

    /// Computes the [`Coordinate`] for the point on the line at `index`, offset perpendicularly
    /// by `offset_distance` (positive to the left, negative to the right).
    pub fn extract_point_offset(
        &self,
        index: &LinearLocation,
        offset_distance: f64,
    ) -> GeosResult<Coordinate> {
        index
            .segment(self.linear_geom)?
            .point_along_offset(index.segment_fraction(), offset_distance)
    }

    /// Extracts the subline between `start_index` and `end_index`.
    ///
    /// If `end_index < start_index`, the resulting linear geometry is reversed.
    pub fn extract_line(
        &self,
        start_index: &LinearLocation,
        end_index: &LinearLocation,
    ) -> GeosResult<Geometry> {
        ExtractLineByLocation::extract(self.linear_geom, start_index, end_index)
    }

    /// Computes the minimum [`LinearLocation`] for a point on or near the line.
    pub fn index_of(&self, pt: &impl Coord) -> GeosResult<LinearLocation> {
        LocationIndexOfPoint::index_of_point(self.linear_geom, pt)
    }

    /// Finds the nearest [`LinearLocation`] for `pt` strictly greater than `min_index` when
    /// possible.
    pub fn index_of_after(
        &self,
        pt: &impl Coord,
        min_index: &LinearLocation,
    ) -> GeosResult<LinearLocation> {
        LocationIndexOfPoint::index_of_after_point(self.linear_geom, pt, Some(min_index))
    }

    /// Computes the `[start, end]` [`LinearLocation`]s for a conforming subline of this line.
    pub fn indices_of(&self, sub_line: &Geometry) -> GeosResult<[LinearLocation; 2]> {
        LocationIndexOfLine::indices_of_line(self.linear_geom, sub_line)
    }

    /// Computes the [`LinearLocation`] of the closest point on the line to `pt`.
    pub fn project(&self, pt: &impl Coord) -> GeosResult<LinearLocation> {
        LocationIndexOfPoint::index_of_point(self.linear_geom, pt)
    }

    /// Returns the [`LinearLocation`] at the start of the line.
    #[inline]
    pub const fn start_index(&self) -> LinearLocation {
        LinearLocation::start()
    }

    /// Returns the [`LinearLocation`] at the end of the line.
    pub fn end_index(&self) -> GeosResult<LinearLocation> {
        LinearLocation::get_end_location(self.linear_geom)
    }

    /// Tests whether `index` is within the valid index range for this line.
    pub fn is_valid_index(&self, index: &LinearLocation) -> GeosResult<bool> {
        index.is_valid(self.linear_geom)
    }

    /// Clamps `index` to a valid [`LinearLocation`] on this line.
    pub fn clamp_index(&self, index: &LinearLocation) -> GeosResult<LinearLocation> {
        let mut loc = *index;
        loc.clamp(self.linear_geom)?;
        Ok(loc)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::GeometryFactory;

    fn make_line(pts: &[(f64, f64)]) -> Geometry {
        let gf = GeometryFactory::new();
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_line_string(CoordinateSequence::from_xy(&coords))
            .unwrap()
            .into()
    }

    #[test]
    fn location_index_of_point_and_after() {
        // Closed square ring (0,0) -> (10,0) -> (10,10) -> (0,10) -> (0,0)
        let ring = make_line(&[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 10.0),
            (0.0, 10.0),
            (0.0, 0.0),
        ]);

        // Closest point to (5, 2) is (5, 0) => (0, 0, 0.5)
        let loc =
            LocationIndexOfPoint::index_of_point(&ring, &CoordinateXY::new(5.0, 2.0)).unwrap();
        assert_eq!(loc, LinearLocation::new(0, 0, 0.5));

        // Origin (0,0) occurs at start (0,0,0.0) and at end (0,4,0.0)
        let first =
            LocationIndexOfPoint::index_of_point(&ring, &CoordinateXY::new(0.0, 0.0)).unwrap();
        assert_eq!(first, LinearLocation::new(0, 0, 0.0));

        let after = LocationIndexOfPoint::index_of_after_point(
            &ring,
            &CoordinateXY::new(0.0, 0.0),
            Some(&first),
        )
        .unwrap();
        assert_eq!(after, LinearLocation::new(0, 4, 0.0));

        // min_index at/past end returns end location
        let end = LinearLocation::get_end_location(&ring).unwrap();
        let at_end = LocationIndexOfPoint::index_of_after_point(
            &ring,
            &CoordinateXY::new(5.0, 0.0),
            Some(&end),
        )
        .unwrap();
        assert_eq!(at_end, end);

        // min_index = None behaves like index_of
        assert_eq!(
            LocationIndexOfPoint::index_of_after_point(&ring, &CoordinateXY::new(5.0, 2.0), None)
                .unwrap(),
            loc
        );

        // NaN point with min_index > start fails because no candidate is found after min_index
        assert!(LocationIndexOfPoint::index_of_after_point(
            &ring,
            &CoordinateXY::new(f64::NAN, f64::NAN),
            Some(&LinearLocation::new(0, 1, 0.5)),
        )
        .is_err());
    }

    #[test]
    fn location_index_of_line_sublines_and_errors() {
        let ring = make_line(&[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 10.0),
            (0.0, 10.0),
            (0.0, 0.0),
        ]);

        // Full ring subline starts at (0,0,0) and ends at (0,4,0)
        let full_indices = LocationIndexOfLine::indices_of_line(&ring, &ring).unwrap();
        assert_eq!(full_indices[0], LinearLocation::new(0, 0, 0.0));
        assert_eq!(full_indices[1], LinearLocation::new(0, 4, 0.0));

        // Partial subline
        let sub = make_line(&[(5.0, 0.0), (10.0, 0.0), (10.0, 5.0)]);
        let sub_indices = LocationIndexOfLine::indices_of_line(&ring, &sub).unwrap();
        assert_eq!(sub_indices[0], LinearLocation::new(0, 0, 0.5));
        assert_eq!(sub_indices[1], LinearLocation::new(0, 1, 0.5));

        // Zero-length subline returns equal start and end locations
        let zero = make_line(&[(5.0, 0.0), (5.0, 0.0)]);
        let zero_indices = LocationIndexOfLine::indices_of_line(&ring, &zero).unwrap();
        assert_eq!(zero_indices[0], LinearLocation::new(0, 0, 0.5));
        assert_eq!(zero_indices[1], LinearLocation::new(0, 0, 0.5));

        // Error cases: Point, empty LineString, empty MultiLineString
        let gf = GeometryFactory::new();
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        let empty_ls: Geometry = gf.create_empty_line_string(false, false).into();
        let empty_mls: Geometry = gf.create_empty_multi_line_string().into();
        assert!(LocationIndexOfLine::indices_of_line(&ring, &pt).is_err());
        assert!(LocationIndexOfLine::indices_of_line(&ring, &empty_ls).is_err());
        assert!(LocationIndexOfLine::indices_of_line(&ring, &empty_mls).is_err());
    }

    #[test]
    fn location_indexed_line_operations_and_type_check() {
        let gf = GeometryFactory::new();
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xyzm(&[
                CoordinateXYZM::new(0.0, 0.0, 10.0, 100.0),
                CoordinateXYZM::new(10.0, 0.0, 20.0, 200.0),
                CoordinateXYZM::new(10.0, 10.0, 30.0, 300.0),
            ]))
            .unwrap()
            .into();

        let lil = LocationIndexedLine::new(&line).unwrap();
        assert_eq!(lil.start_index(), LinearLocation::start());
        let end = lil.end_index().unwrap();
        assert_eq!(end, LinearLocation::get_end_location(&line).unwrap());
        assert!(lil.is_valid_index(&end).unwrap());

        let oob = LinearLocation::new(3, 0, 0.5);
        assert!(!lil.is_valid_index(&oob).unwrap());
        assert_eq!(lil.clamp_index(&oob).unwrap(), end);

        let mid = LinearLocation::new(0, 0, 0.5);
        assert!(lil
            .extract_point(&mid)
            .unwrap()
            .equals_4d(&CoordinateXYZM::new(5.0, 0.0, 15.0, 150.0)));

        // Left offset (+2) along +X segment => (5, 2); right offset (-2) => (5, -2)
        let left = lil.extract_point_offset(&mid, 2.0).unwrap();
        assert_eq!(left.to_xy(), CoordinateXY::new(5.0, 2.0));
        let right = lil.extract_point_offset(&mid, -2.0).unwrap();
        assert_eq!(right.to_xy(), CoordinateXY::new(5.0, -2.0));

        // Project and extractLine
        let proj = lil.project(&CoordinateXY::new(10.0, 5.0)).unwrap();
        assert_eq!(proj, LinearLocation::new(0, 1, 0.5));
        let sub = lil.extract_line(&mid, &proj).unwrap();
        assert_eq!(
            sub.as_line_string().unwrap().coordinates_ro().to_vec_xy(),
            vec![
                CoordinateXY::new(5.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 5.0),
            ]
        );

        // Non-linear geometries rejected at construction
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        assert!(LocationIndexedLine::new(&pt).is_err());

        let ring = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(4.0, 0.0),
                CoordinateXY::new(4.0, 4.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon_shell(ring).unwrap().into();
        assert!(LocationIndexedLine::new(&poly).is_err());
    }
}
