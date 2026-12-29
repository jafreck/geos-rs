//! Subline extraction by linear locations (`geos::linearref::ExtractLineByLocation`) matching
//! GEOS 3.15.1 (`include/geos/linearref/ExtractLineByLocation.h` and
//! `src/linearref/ExtractLineByLocation.cpp`).

use crate::core::{Coord, GeosError, GeosResult};
use crate::geom::Geometry;

use crate::linearref::builder::LinearGeometryBuilder;
use crate::linearref::iterator::LinearIterator;
use crate::linearref::location::LinearLocation;

/// Extracts the subline of a linear [`Geometry`] between two [`LinearLocation`]s on the line.
#[derive(Debug, Clone, Copy)]
pub struct ExtractLineByLocation<'a> {
    line: &'a Geometry,
}

impl ExtractLineByLocation<'_> {
    /// Computes the subline of `line` between `start` and `end`.
    ///
    /// If `end < start`, the computed linear geometry is reversed.
    pub fn extract(
        line: &Geometry,
        start: &LinearLocation,
        end: &LinearLocation,
    ) -> GeosResult<Geometry> {
        ExtractLineByLocation::new(line).extract_subline(start, end)
    }
}

impl<'a> ExtractLineByLocation<'a> {
    /// Creates a new `ExtractLineByLocation` referencing `line`.
    #[inline]
    pub const fn new(line: &'a Geometry) -> Self {
        Self { line }
    }

    /// Extracts a subline of the referenced geometry between `start` and `end`.
    ///
    /// If `end < start`, the computed linear geometry is reversed.
    pub fn extract_subline(
        &self,
        start: &LinearLocation,
        end: &LinearLocation,
    ) -> GeosResult<Geometry> {
        if end.compare_to(start) < 0 {
            let backwards = self.compute_linear(end, start)?;
            return Self::reverse(&backwards);
        }
        self.compute_linear(start, end)
    }

    fn reverse(linear: &Geometry) -> GeosResult<Geometry> {
        match linear {
            Geometry::LineString(ls) => Ok(Geometry::LineString(ls.reverse())),
            Geometry::LinearRing(lr) => Ok(Geometry::LinearRing(lr.reverse())),
            Geometry::MultiLineString(mls) => Ok(Geometry::MultiLineString(mls.reverse())),
            Geometry::GeometryCollection(gc) if gc.is_empty() => Ok(linear.clone()),
            _ => Err(GeosError::assertion_failed(
                "non-linear geometry encountered",
            )),
        }
    }

    /// Assumes input is valid (`start <= end`).
    fn compute_linear(&self, start: &LinearLocation, end: &LinearLocation) -> GeosResult<Geometry> {
        let mut builder = LinearGeometryBuilder::new(self.line.factory());
        builder.set_fix_invalid_lines(true);

        if !start.is_vertex() {
            builder.add(start.coordinate(self.line)?.to_xyz());
        }

        let mut it = LinearIterator::from_location(self.line, start)?;
        while it.has_next() {
            if end.compare_location_values(it.component_index(), it.vertex_index(), 0.0) < 0 {
                break;
            }
            if let Some(pt) = it.segment_start() {
                builder.add(pt);
            }
            if it.is_end_of_line() {
                builder.end_line()?;
            }
            it.advance()?;
        }

        if !end.is_vertex() {
            builder.add(end.coordinate(self.line)?.to_xyz());
        }

        builder.get_geometry()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{Coordinate, CoordinateSequence, CoordinateXY};
    use crate::geom::{GeometryFactory, GeometryTypeId};

    fn line_2d(pts: &[(f64, f64)]) -> Geometry {
        let gf = GeometryFactory::new();
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_line_string(CoordinateSequence::from_xy(&coords))
            .unwrap()
            .into()
    }

    #[test]
    fn extract_sublines_on_single_line_string() {
        let line = line_2d(&[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0)]);

        // Interior to interior across a vertex
        let sub = ExtractLineByLocation::extract(
            &line,
            &LinearLocation::new(0, 0, 0.5),
            &LinearLocation::new(0, 1, 0.5),
        )
        .unwrap();
        let ls = sub.as_line_string().unwrap();
        assert_eq!(
            ls.coordinates_ro().to_vec_xy(),
            vec![
                CoordinateXY::new(5.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 5.0),
            ]
        );

        // Same segment interior to interior
        let sub_same = ExtractLineByLocation::extract(
            &line,
            &LinearLocation::new(0, 0, 0.2),
            &LinearLocation::new(0, 0, 0.8),
        )
        .unwrap();
        assert_eq!(
            sub_same
                .as_line_string()
                .unwrap()
                .coordinates_ro()
                .to_vec_xy(),
            vec![CoordinateXY::new(2.0, 0.0), CoordinateXY::new(8.0, 0.0)]
        );

        // Zero-length at vertex produces 2-point line with duplicated vertex
        let zero_v = ExtractLineByLocation::extract(
            &line,
            &LinearLocation::new(0, 1, 0.0),
            &LinearLocation::new(0, 1, 0.0),
        )
        .unwrap();
        assert_eq!(
            zero_v
                .as_line_string()
                .unwrap()
                .coordinates_ro()
                .to_vec_xy(),
            vec![CoordinateXY::new(10.0, 0.0), CoordinateXY::new(10.0, 0.0)]
        );

        // Zero-length at interior point
        let zero_mid = ExtractLineByLocation::extract(
            &line,
            &LinearLocation::new(0, 0, 0.5),
            &LinearLocation::new(0, 0, 0.5),
        )
        .unwrap();
        assert_eq!(
            zero_mid
                .as_line_string()
                .unwrap()
                .coordinates_ro()
                .to_vec_xy(),
            vec![CoordinateXY::new(5.0, 0.0), CoordinateXY::new(5.0, 0.0)]
        );

        // Reversed extraction (end < start)
        let rev = ExtractLineByLocation::extract(
            &line,
            &LinearLocation::new(0, 1, 0.5),
            &LinearLocation::new(0, 0, 0.5),
        )
        .unwrap();
        assert_eq!(
            rev.as_line_string().unwrap().coordinates_ro().to_vec_xy(),
            vec![
                CoordinateXY::new(10.0, 5.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
            ]
        );
    }

    #[test]
    fn extract_across_multi_line_string_and_reversed() {
        let gf = GeometryFactory::new();
        let l1 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap();
        let l2 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(20.0, 0.0),
                CoordinateXY::new(30.0, 0.0),
            ]))
            .unwrap();
        let mls: Geometry = gf.create_multi_line_string(vec![l1, l2]).into();

        let sub = ExtractLineByLocation::extract(
            &mls,
            &LinearLocation::new(0, 0, 0.5),
            &LinearLocation::new(1, 0, 0.5),
        )
        .unwrap();
        assert_eq!(sub.geometry_type_id(), GeometryTypeId::MultiLineString);
        let sub_mls = sub.as_multi_line_string().unwrap();
        assert_eq!(sub_mls.num_geometries(), 2);
        assert_eq!(
            sub_mls.geometry_n(0).unwrap().coordinates_ro().to_vec_xy(),
            vec![CoordinateXY::new(5.0, 0.0), CoordinateXY::new(10.0, 0.0)]
        );
        assert_eq!(
            sub_mls.geometry_n(1).unwrap().coordinates_ro().to_vec_xy(),
            vec![CoordinateXY::new(20.0, 0.0), CoordinateXY::new(25.0, 0.0)]
        );

        // Reversed MultiLineString extraction calls MultiLineString::reverse()
        let rev = ExtractLineByLocation::extract(
            &mls,
            &LinearLocation::new(1, 0, 0.5),
            &LinearLocation::new(0, 0, 0.5),
        )
        .unwrap();
        let rev_mls = rev.as_multi_line_string().unwrap();
        assert_eq!(
            rev_mls.geometry_n(0).unwrap().coordinates_ro().to_vec_xy(),
            vec![CoordinateXY::new(10.0, 0.0), CoordinateXY::new(5.0, 0.0)]
        );
        assert_eq!(
            rev_mls.geometry_n(1).unwrap().coordinates_ro().to_vec_xy(),
            vec![CoordinateXY::new(25.0, 0.0), CoordinateXY::new(20.0, 0.0)]
        );
    }

    #[test]
    fn extract_preserves_z_and_handles_empty_and_ring() {
        let gf = GeometryFactory::new();
        let line_z: Geometry = gf
            .create_line_string(CoordinateSequence::from_xyz_explicit(&[
                Coordinate::new_xyz(0.0, 0.0, 0.0),
                Coordinate::new_xyz(10.0, 0.0, 100.0),
            ]))
            .unwrap()
            .into();
        let sub_z = ExtractLineByLocation::extract(
            &line_z,
            &LinearLocation::new(0, 0, 0.25),
            &LinearLocation::new(0, 0, 0.75),
        )
        .unwrap();
        assert!(sub_z.has_z());
        let pts = sub_z
            .as_line_string()
            .unwrap()
            .coordinates_ro()
            .to_vec_xyz();
        assert!(pts[0].equals_3d(&Coordinate::new_xyz(2.5, 0.0, 25.0)));
        assert!(pts[1].equals_3d(&Coordinate::new_xyz(7.5, 0.0, 75.0)));

        // Empty LineString produces empty GeometryCollection
        let empty: Geometry = gf.create_empty_line_string(false, false).into();
        let empty_sub = ExtractLineByLocation::extract(
            &empty,
            &LinearLocation::start(),
            &LinearLocation::get_end_location(&empty).unwrap(),
        )
        .unwrap();
        assert!(empty_sub.is_empty());

        // LinearRing extraction
        let ring: Geometry = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let ring_sub = ExtractLineByLocation::extract(
            &ring,
            &LinearLocation::new(0, 0, 0.5),
            &LinearLocation::new(0, 2, 0.0),
        )
        .unwrap();
        assert_eq!(
            ring_sub
                .as_line_string()
                .unwrap()
                .coordinates_ro()
                .to_vec_xy(),
            vec![
                CoordinateXY::new(5.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
            ]
        );
    }
}
