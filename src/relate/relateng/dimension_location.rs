//! Dimension-qualified point location codes (`geos::operation::relateng::DimensionLocation`)
//! matching GEOS 3.15.1 (`include/geos/operation/relateng/DimensionLocation.h` and
//! `src/operation/relateng/DimensionLocation.cpp`).

use crate::core::{Dimension, Location};

/// Combined topological dimension and [`Location`] of a point relative to a geometry element
/// (`geos::operation::relateng::DimensionLocation`).
///
/// The discriminant values match GEOS C++ `DimensionLocation::DimensionLocationType`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(i32)]
pub enum DimensionLocation {
    /// Point lies in the exterior of the geometry (`2`, matching `Location::Exterior`).
    Exterior = 2,
    /// Point lies in the interior of a 0-dimensional (Point) element (`103`).
    PointInterior = 103,
    /// Point lies in the interior of a 1-dimensional (Line) element (`110`).
    LineInterior = 110,
    /// Point lies on the boundary of a 1-dimensional (Line) element (`111`).
    LineBoundary = 111,
    /// Point lies in the interior of a 2-dimensional (Area) element (`120`).
    AreaInterior = 120,
    /// Point lies on the boundary of a 2-dimensional (Area) element (`121`).
    AreaBoundary = 121,
}

impl DimensionLocation {
    /// Converts a [`Location`] relative to an Area element into a [`DimensionLocation`].
    ///
    /// Mirrors `DimensionLocation::locationArea`.
    #[inline]
    pub const fn location_area(loc: Location) -> Self {
        match loc {
            Location::Interior => Self::AreaInterior,
            Location::Boundary => Self::AreaBoundary,
            Location::Exterior | Location::None => Self::Exterior,
        }
    }

    /// Converts a [`Location`] relative to a Line element into a [`DimensionLocation`].
    ///
    /// Mirrors `DimensionLocation::locationLine`.
    #[inline]
    pub const fn location_line(loc: Location) -> Self {
        match loc {
            Location::Interior => Self::LineInterior,
            Location::Boundary => Self::LineBoundary,
            Location::Exterior | Location::None => Self::Exterior,
        }
    }

    /// Converts a [`Location`] relative to a Point element into a [`DimensionLocation`].
    ///
    /// Mirrors `DimensionLocation::locationPoint`.
    #[inline]
    pub const fn location_point(loc: Location) -> Self {
        match loc {
            Location::Interior => Self::PointInterior,
            Location::Boundary | Location::Exterior | Location::None => Self::Exterior,
        }
    }

    /// Extracts the topological [`Location`] component (`DimensionLocation::location`).
    #[inline]
    pub const fn location(self) -> Location {
        match self {
            Self::PointInterior | Self::LineInterior | Self::AreaInterior => Location::Interior,
            Self::LineBoundary | Self::AreaBoundary => Location::Boundary,
            Self::Exterior => Location::Exterior,
        }
    }

    /// Extracts the topological [`Dimension`] component (`DimensionLocation::dimension(int)`).
    ///
    /// Returns [`Dimension::False`] for [`DimensionLocation::Exterior`].
    #[inline]
    pub const fn dimension(self) -> Dimension {
        match self {
            Self::PointInterior => Dimension::P,
            Self::LineInterior | Self::LineBoundary => Dimension::L,
            Self::AreaInterior | Self::AreaBoundary => Dimension::A,
            Self::Exterior => Dimension::False,
        }
    }

    /// Extracts the topological [`Dimension`], substituting `exterior_dim` when `self` is
    /// [`DimensionLocation::Exterior`] (`DimensionLocation::dimension(int, int)`).
    #[inline]
    pub const fn dimension_with_exterior(self, exterior_dim: Dimension) -> Dimension {
        match self {
            Self::Exterior => exterior_dim,
            _ => self.dimension(),
        }
    }

    /// Returns the integer discriminant matching `DimensionLocation::DimensionLocationType`.
    #[inline]
    pub const fn as_i32(self) -> i32 {
        self as i32
    }

    /// Converts a raw GEOS `DimensionLocationType` integer into a [`DimensionLocation`].
    #[inline]
    pub const fn from_i32(value: i32) -> Option<Self> {
        match value {
            2 => Some(Self::Exterior),
            103 => Some(Self::PointInterior),
            110 => Some(Self::LineInterior),
            111 => Some(Self::LineBoundary),
            120 => Some(Self::AreaInterior),
            121 => Some(Self::AreaBoundary),
            _ => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn location_factories_match_geos() {
        assert_eq!(
            DimensionLocation::location_area(Location::Interior),
            DimensionLocation::AreaInterior
        );
        assert_eq!(
            DimensionLocation::location_area(Location::Boundary),
            DimensionLocation::AreaBoundary
        );
        assert_eq!(
            DimensionLocation::location_area(Location::Exterior),
            DimensionLocation::Exterior
        );
        assert_eq!(
            DimensionLocation::location_area(Location::None),
            DimensionLocation::Exterior
        );

        assert_eq!(
            DimensionLocation::location_line(Location::Interior),
            DimensionLocation::LineInterior
        );
        assert_eq!(
            DimensionLocation::location_line(Location::Boundary),
            DimensionLocation::LineBoundary
        );
        assert_eq!(
            DimensionLocation::location_line(Location::Exterior),
            DimensionLocation::Exterior
        );
        assert_eq!(
            DimensionLocation::location_line(Location::None),
            DimensionLocation::Exterior
        );

        assert_eq!(
            DimensionLocation::location_point(Location::Interior),
            DimensionLocation::PointInterior
        );
        assert_eq!(
            DimensionLocation::location_point(Location::Boundary),
            DimensionLocation::Exterior
        );
        assert_eq!(
            DimensionLocation::location_point(Location::Exterior),
            DimensionLocation::Exterior
        );
        assert_eq!(
            DimensionLocation::location_point(Location::None),
            DimensionLocation::Exterior
        );
    }

    #[test]
    fn location_and_dimension_extraction() {
        let cases = [
            (
                DimensionLocation::Exterior,
                2,
                Location::Exterior,
                Dimension::False,
                Dimension::A,
            ),
            (
                DimensionLocation::PointInterior,
                103,
                Location::Interior,
                Dimension::P,
                Dimension::P,
            ),
            (
                DimensionLocation::LineInterior,
                110,
                Location::Interior,
                Dimension::L,
                Dimension::L,
            ),
            (
                DimensionLocation::LineBoundary,
                111,
                Location::Boundary,
                Dimension::L,
                Dimension::L,
            ),
            (
                DimensionLocation::AreaInterior,
                120,
                Location::Interior,
                Dimension::A,
                Dimension::A,
            ),
            (
                DimensionLocation::AreaBoundary,
                121,
                Location::Boundary,
                Dimension::A,
                Dimension::A,
            ),
        ];

        for (dl, code, expected_loc, expected_dim, expected_ext_dim) in cases {
            assert_eq!(dl.as_i32(), code);
            assert_eq!(DimensionLocation::from_i32(code), Some(dl));
            assert_eq!(dl.location(), expected_loc);
            assert_eq!(dl.dimension(), expected_dim);
            assert_eq!(dl.dimension_with_exterior(Dimension::A), expected_ext_dim);
        }

        assert_eq!(DimensionLocation::from_i32(0), None);
        assert_eq!(DimensionLocation::from_i32(999), None);
        assert_eq!(
            DimensionLocation::Exterior.dimension_with_exterior(Dimension::P),
            Dimension::P
        );
        assert_eq!(
            DimensionLocation::Exterior.dimension_with_exterior(Dimension::L),
            Dimension::L
        );
    }
}
