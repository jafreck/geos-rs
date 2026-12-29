//! Linear geometry vertex/component iterator (`geos::linearref::LinearIterator`) matching
//! GEOS 3.15.1 (`include/geos/linearref/LinearIterator.h` and `src/linearref/LinearIterator.cpp`).

use crate::core::{Coordinate, GeosResult};
use crate::geom::{Geometry, LineString};

use crate::linearref::location::{line_component, LinearLocation};

/// An iterator over the components and vertices of a linear [`Geometry`]
/// (`LineString`, `LinearRing`, or `MultiLineString`).
#[derive(Debug)]
pub struct LinearIterator<'a> {
    current_line: Option<&'a LineString>,
    vertex_index: usize,
    component_index: usize,
    linear: &'a Geometry,
    num_lines: usize,
}

impl<'a> LinearIterator<'a> {
    #[inline]
    fn segment_end_vertex_index(loc: &LinearLocation) -> usize {
        if loc.segment_fraction() > 0.0 {
            loc.segment_index() + 1
        } else {
            loc.segment_index()
        }
    }

    /// Creates an iterator initialized to the start of a linear [`Geometry`].
    pub fn new(linear: &'a Geometry) -> GeosResult<Self> {
        Self::from_component_vertex(linear, 0, 0)
    }

    /// Creates an iterator starting at `start` on a linear [`Geometry`].
    pub fn from_location(linear: &'a Geometry, start: &LinearLocation) -> GeosResult<Self> {
        Self::from_component_vertex(
            linear,
            start.component_index(),
            Self::segment_end_vertex_index(start),
        )
    }

    /// Creates an iterator starting at `(component_index, vertex_index)` on a linear [`Geometry`].
    pub fn from_component_vertex(
        linear: &'a Geometry,
        component_index: usize,
        vertex_index: usize,
    ) -> GeosResult<Self> {
        let mut it = Self {
            current_line: None,
            vertex_index,
            component_index,
            linear,
            num_lines: linear.num_geometries(),
        };
        it.load_current_line()?;
        Ok(it)
    }

    fn load_current_line(&mut self) -> GeosResult<()> {
        if self.component_index >= self.num_lines {
            self.current_line = None;
            return Ok(());
        }
        let line = line_component(
            self.linear,
            self.component_index,
            "LinearIterator only supports lineal geometry components",
        )?;
        self.current_line = Some(line);
        Ok(())
    }

    /// Tests whether there are any vertices left to iterate over.
    #[inline]
    pub fn has_next(&self) -> bool {
        if self.component_index >= self.num_lines {
            return false;
        }
        if self.component_index == self.num_lines - 1 {
            if let Some(line) = self.current_line {
                if self.vertex_index >= line.num_points() {
                    return false;
                }
            } else {
                return false;
            }
        }
        true
    }

    /// Moves the iterator ahead to the next vertex and (possibly) linear component.
    pub fn advance(&mut self) -> GeosResult<()> {
        if !self.has_next() {
            return Ok(());
        }
        self.vertex_index += 1;
        let num_pts = self.current_line.map_or(0, LineString::num_points);
        if self.vertex_index >= num_pts {
            self.component_index += 1;
            self.load_current_line()?;
            self.vertex_index = 0;
        }
        Ok(())
    }

    /// Checks whether the iterator cursor is pointing to the endpoint of a component `LineString`.
    #[inline]
    pub fn is_end_of_line(&self) -> bool {
        if self.component_index >= self.num_lines {
            return false;
        }
        let Some(line) = self.current_line else {
            return false;
        };
        let num_pts = line.num_points();
        self.vertex_index >= num_pts.saturating_sub(1)
    }

    /// Returns the component index of the vertex the iterator is currently at.
    #[inline]
    pub const fn component_index(&self) -> usize {
        self.component_index
    }

    /// Returns the vertex index of the vertex the iterator is currently at.
    #[inline]
    pub const fn vertex_index(&self) -> usize {
        self.vertex_index
    }

    /// Returns the [`LineString`] component the iterator is currently at, or `None` if exhausted.
    #[inline]
    pub const fn line(&self) -> Option<&'a LineString> {
        self.current_line
    }

    /// Returns the first [`Coordinate`] of the current segment (the current vertex),
    /// or `None` if exhausted or on an empty component.
    #[inline]
    pub fn segment_start(&self) -> Option<Coordinate> {
        self.current_line
            .and_then(|line| line.coordinate_n(self.vertex_index))
    }

    /// Returns the second [`Coordinate`] of the current segment (the next vertex),
    /// or `None` if the iterator is at the end of a line or exhausted.
    #[inline]
    pub fn segment_end(&self) -> Option<Coordinate> {
        let line = self.current_line?;
        let next_idx = self.vertex_index.checked_add(1)?;
        if next_idx < line.num_points() {
            line.coordinate_n(next_idx)
        } else {
            None
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{Coord, CoordinateSequence, CoordinateXY};
    use crate::geom::GeometryFactory;

    #[test]
    fn iterates_multi_line_string_vertices_and_segments() {
        let gf = GeometryFactory::new();
        let l1 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap();
        let l2 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(20.0, 0.0),
            ]))
            .unwrap();
        let mls: Geometry = gf.create_multi_line_string(vec![l1, l2]).into();

        let mut it = LinearIterator::new(&mls).unwrap();
        let mut visited = Vec::new();
        while it.has_next() {
            visited.push((
                it.component_index(),
                it.vertex_index(),
                it.is_end_of_line(),
                it.segment_start().map(|c| c.to_xy()),
                it.segment_end().map(|c| c.to_xy()),
            ));
            it.advance().unwrap();
        }
        assert_eq!(
            visited,
            vec![
                (
                    0,
                    0,
                    false,
                    Some(CoordinateXY::new(0.0, 0.0)),
                    Some(CoordinateXY::new(1.0, 0.0)),
                ),
                (
                    0,
                    1,
                    false,
                    Some(CoordinateXY::new(1.0, 0.0)),
                    Some(CoordinateXY::new(2.0, 0.0)),
                ),
                (0, 2, true, Some(CoordinateXY::new(2.0, 0.0)), None),
                (
                    1,
                    0,
                    false,
                    Some(CoordinateXY::new(10.0, 0.0)),
                    Some(CoordinateXY::new(20.0, 0.0)),
                ),
                (1, 1, true, Some(CoordinateXY::new(20.0, 0.0)), None),
            ]
        );
        // Advancing past end is a no-op
        assert!(!it.has_next());
        assert!(it.line().is_none());
        it.advance().unwrap();
    }

    #[test]
    fn starts_at_linear_location() {
        let gf = GeometryFactory::new();
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap()
            .into();

        // Mid-segment starts at next vertex (segment_index + 1)
        let loc_mid = LinearLocation::new(0, 0, 0.5);
        let it_mid = LinearIterator::from_location(&line, &loc_mid).unwrap();
        assert_eq!(it_mid.vertex_index(), 1);
        assert_eq!(
            it_mid.segment_start().unwrap().to_xy(),
            CoordinateXY::new(5.0, 0.0)
        );

        // Exact vertex starts at segment_index
        let loc_v = LinearLocation::new(0, 1, 0.0);
        let it_v = LinearIterator::from_location(&line, &loc_v).unwrap();
        assert_eq!(it_v.vertex_index(), 1);
    }

    #[test]
    fn handles_empty_and_rejects_non_linear() {
        let gf = GeometryFactory::new();

        let empty_ls: Geometry = gf.create_empty_line_string(false, false).into();
        let it_empty = LinearIterator::new(&empty_ls).unwrap();
        assert!(!it_empty.has_next());

        let empty_mls: Geometry = gf.create_empty_multi_line_string().into();
        let it_empty_mls = LinearIterator::new(&empty_mls).unwrap();
        assert!(!it_empty_mls.has_next());

        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        assert!(LinearIterator::new(&pt).is_err());

        // GeometryCollection with non-linear second component fails when advancing to it
        let ls: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
            ]))
            .unwrap()
            .into();
        let gc: Geometry = gf.create_geometry_collection(vec![ls, pt]).into();
        let mut it = LinearIterator::new(&gc).unwrap();
        assert!(it.has_next());
        it.advance().unwrap(); // vertex 1 of component 0
        assert!(it.advance().is_err()); // component 1 is a Point
    }
}
