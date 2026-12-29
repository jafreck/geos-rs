//! Incremental linear geometry builder (`geos::linearref::LinearGeometryBuilder`) matching
//! GEOS 3.15.1 (`include/geos/linearref/LinearGeometryBuilder.h` and
//! `src/linearref/LinearGeometryBuilder.cpp`).

use crate::core::{Coordinate, CoordinateSequence, GeosError, GeosResult};
use crate::geom::{Geometry, GeometryFactory};

/// Builds a linear [`Geometry`] (`LineString` or `MultiLineString`) incrementally, point-by-point.
#[derive(Debug)]
pub struct LinearGeometryBuilder {
    geom_fact: GeometryFactory,
    lines: Vec<Geometry>,
    ignore_invalid_lines: bool,
    fix_invalid_lines: bool,
    coord_list: Option<CoordinateSequence>,
    last_pt: Coordinate,
}

impl LinearGeometryBuilder {
    /// Creates a new `LinearGeometryBuilder` using the supplied [`GeometryFactory`].
    #[inline]
    pub fn new(geom_fact: GeometryFactory) -> Self {
        Self {
            geom_fact,
            lines: Vec::new(),
            ignore_invalid_lines: false,
            fix_invalid_lines: false,
            coord_list: None,
            last_pt: Coordinate::default(),
        }
    }

    /// Configures whether invalid short lines (fewer than 2 points) are ignored rather than
    /// returning an error.
    #[inline]
    pub fn set_ignore_invalid_lines(&mut self, ignore_invalid_lines: bool) {
        self.ignore_invalid_lines = ignore_invalid_lines;
    }

    /// Configures whether invalid short lines (1 point) are repaired by duplicating their single
    /// point into a 2-point line.
    #[inline]
    pub fn set_fix_invalid_lines(&mut self, fix_invalid_lines: bool) {
        self.fix_invalid_lines = fix_invalid_lines;
    }

    /// Adds a point to the current line, allowing repeated consecutive coordinates.
    #[inline]
    pub fn add(&mut self, pt: Coordinate) {
        self.add_with_repeated(pt, true);
    }

    /// Adds a point to the current line; when `allow_repeated_points` is `false`, consecutive
    /// 2D-equal coordinates are collapsed.
    #[inline]
    pub fn add_with_repeated(&mut self, pt: Coordinate, allow_repeated_points: bool) {
        let coords = self.coord_list.get_or_insert_with(CoordinateSequence::new);
        coords.push_unique(pt, allow_repeated_points);
        self.last_pt = pt;
    }

    /// Returns the last coordinate added to this builder.
    #[inline]
    pub const fn last_coordinate(&self) -> Coordinate {
        self.last_pt
    }

    /// Terminates the current `LineString`, handling short/invalid lines according to the
    /// configured flags.
    pub fn end_line(&mut self) -> GeosResult<()> {
        let Some(mut coords) = self.coord_list.take() else {
            return Ok(());
        };

        if coords.len() < 2 {
            if self.ignore_invalid_lines {
                return Ok(());
            } else if self.fix_invalid_lines {
                if let Some(first_point) = coords.front_xyz() {
                    coords.push(first_point);
                    self.last_pt = first_point;
                }
            }
        }

        match self.geom_fact.create_line_string(coords) {
            Ok(line) => {
                self.lines.push(Geometry::LineString(line));
                Ok(())
            }
            Err(GeosError::IllegalArgument(_)) if self.ignore_invalid_lines => Ok(()),
            Err(e) => Err(e),
        }
    }

    /// Finalizes any in-progress line and builds the resulting [`Geometry`]
    /// (`GeometryCollection EMPTY`, `LineString`, or `MultiLineString`).
    pub fn get_geometry(&mut self) -> GeosResult<Geometry> {
        self.end_line()?;
        let lines = std::mem::take(&mut self.lines);
        self.geom_fact.build_geometry(lines)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::GeometryTypeId;

    #[test]
    fn builds_single_and_multi_line_strings_and_empty() {
        let gf = GeometryFactory::with_srid(4326);

        // Empty builder produces empty GeometryCollection
        let mut empty_builder = LinearGeometryBuilder::new(gf);
        let empty = empty_builder.get_geometry().unwrap();
        assert_eq!(empty.geometry_type_id(), GeometryTypeId::GeometryCollection);
        assert!(empty.is_empty());
        assert_eq!(empty.srid(), 4326);

        // Single 2D line preserves 2D dimension
        let mut b1 = LinearGeometryBuilder::new(gf);
        b1.add(Coordinate::new(0.0, 0.0));
        b1.add(Coordinate::new(1.0, 2.0));
        assert_eq!(b1.last_coordinate(), Coordinate::new(1.0, 2.0));
        let g1 = b1.get_geometry().unwrap();
        assert_eq!(g1.geometry_type_id(), GeometryTypeId::LineString);
        assert!(!g1.has_z());
        assert_eq!(g1.num_points(), 2);
        assert_eq!(g1.srid(), 4326);

        // Multiple lines produce MultiLineString; 3D Z is preserved
        let mut b2 = LinearGeometryBuilder::new(gf);
        b2.add(Coordinate::new_xyz(0.0, 0.0, 10.0));
        b2.add(Coordinate::new_xyz(1.0, 0.0, 20.0));
        b2.end_line().unwrap();
        b2.add(Coordinate::new_xyz(2.0, 0.0, 30.0));
        b2.add(Coordinate::new_xyz(3.0, 0.0, 40.0));
        let g2 = b2.get_geometry().unwrap();
        assert_eq!(g2.geometry_type_id(), GeometryTypeId::MultiLineString);
        assert_eq!(g2.num_geometries(), 2);
        assert!(g2.has_z());
    }

    #[test]
    fn repeated_points_and_invalid_line_modes() {
        let gf = GeometryFactory::new();

        // Collapsing repeated points
        let mut b_dedup = LinearGeometryBuilder::new(gf);
        b_dedup.add_with_repeated(Coordinate::new(1.0, 1.0), false);
        b_dedup.add_with_repeated(Coordinate::new(1.0, 1.0), false);
        b_dedup.add_with_repeated(Coordinate::new(2.0, 2.0), false);
        let g_dedup = b_dedup.get_geometry().unwrap();
        assert_eq!(g_dedup.num_points(), 2);

        // Default mode: single-point line returns error
        let mut b_err = LinearGeometryBuilder::new(gf);
        b_err.add(Coordinate::new(1.0, 1.0));
        assert!(b_err.get_geometry().is_err());

        // Ignore invalid lines
        let mut b_ign = LinearGeometryBuilder::new(gf);
        b_ign.set_ignore_invalid_lines(true);
        b_ign.add(Coordinate::new(1.0, 1.0));
        b_ign.end_line().unwrap();
        b_ign.add(Coordinate::new(2.0, 2.0));
        b_ign.add(Coordinate::new(3.0, 3.0));
        let g_ign = b_ign.get_geometry().unwrap();
        assert_eq!(g_ign.geometry_type_id(), GeometryTypeId::LineString);
        assert_eq!(g_ign.num_points(), 2);

        // Fix invalid lines duplicates the single vertex
        let mut b_fix = LinearGeometryBuilder::new(gf);
        b_fix.set_fix_invalid_lines(true);
        b_fix.add(Coordinate::new(5.0, 6.0));
        let g_fix = b_fix.get_geometry().unwrap();
        assert_eq!(g_fix.geometry_type_id(), GeometryTypeId::LineString);
        let ls = g_fix.as_line_string().unwrap();
        assert_eq!(ls.num_points(), 2);
        assert_eq!(ls.coordinate_n(0), Some(Coordinate::new(5.0, 6.0)));
        assert_eq!(ls.coordinate_n(1), Some(Coordinate::new(5.0, 6.0)));
    }
}
