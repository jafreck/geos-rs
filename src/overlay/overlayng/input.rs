//! Input geometry management and linear point locator for OverlayNG:
//! - [`InputGeometry`] (`include/geos/operation/overlayng/InputGeometry.h`,
//!   `src/operation/overlayng/InputGeometry.cpp`)
//! - [`IndexedPointOnLineLocator`] (`include/geos/operation/overlayng/IndexedPointOnLineLocator.h`,
//!   `src/operation/overlayng/IndexedPointOnLineLocator.cpp`)

use std::sync::OnceLock;

use crate::algorithm::{
    IndexedPointInAreaLocator, PointLocator, PointOnGeometryLocator, SimplePointInAreaLocator,
};
use crate::core::{CoordinateXY, Envelope, Location};
use crate::geom::{Geometry, GeometryRef};

// ============================================================================
// IndexedPointOnLineLocator
// ============================================================================

/// Locates points on a linear geometry (`geos::operation::overlayng::IndexedPointOnLineLocator`).
#[derive(Debug, Clone, Copy)]
pub struct IndexedPointOnLineLocator<'a> {
    input_geom: GeometryRef<'a>,
}

impl<'a> IndexedPointOnLineLocator<'a> {
    /// Creates a new locator for linear geometry `geom_linear`.
    #[inline]
    pub const fn new(geom_linear: &'a Geometry) -> Self {
        Self {
            input_geom: geom_linear.as_ref(),
        }
    }

    /// Creates a new locator from a borrowed [`GeometryRef`].
    #[inline]
    pub const fn from_ref(geom_linear: GeometryRef<'a>) -> Self {
        Self {
            input_geom: geom_linear,
        }
    }

    /// Returns the referenced geometry.
    #[inline]
    pub const fn geometry(&self) -> GeometryRef<'a> {
        self.input_geom
    }
}

impl PointOnGeometryLocator for IndexedPointOnLineLocator<'_> {
    #[inline]
    fn locate(&self, p: &CoordinateXY) -> Location {
        PointLocator::new().locate_ref(p, self.input_geom)
    }
}

// ============================================================================
// InputGeometry
// ============================================================================

#[derive(Debug, Clone)]
enum AreaLocator<'a> {
    Simple(SimplePointInAreaLocator<'a>),
    Indexed(IndexedPointInAreaLocator),
}

impl PointOnGeometryLocator for AreaLocator<'_> {
    #[inline]
    fn locate(&self, p: &CoordinateXY) -> Location {
        match self {
            Self::Simple(loc) => loc.locate(p),
            Self::Indexed(loc) => loc.locate(p),
        }
    }
}

/// Manages the one or two input geometries for an OverlayNG operation and provides
/// lazy point-in-area locators (`geos::operation::overlayng::InputGeometry`).
///
/// The second geometry (`index == 1`) is optional (`None`) to support unary operations
/// such as precision reduction and coverage union.
#[derive(Debug)]
pub struct InputGeometry<'a> {
    geom: [Option<&'a Geometry>; 2],
    pt_locator_a: OnceLock<AreaLocator<'a>>,
    pt_locator_b: OnceLock<AreaLocator<'a>>,
    is_collapsed: [bool; 2],
}

impl<'a> InputGeometry<'a> {
    /// Creates an `InputGeometry` for `geom_a` and optional `geom_b`.
    #[inline]
    pub fn new(geom_a: &'a Geometry, geom_b: Option<&'a Geometry>) -> Self {
        Self {
            geom: [Some(geom_a), geom_b],
            pt_locator_a: OnceLock::new(),
            pt_locator_b: OnceLock::new(),
            is_collapsed: [false, false],
        }
    }

    /// Creates an `InputGeometry` with both geometries optionally absent.
    #[inline]
    pub fn from_pair(geom_a: Option<&'a Geometry>, geom_b: Option<&'a Geometry>) -> Self {
        Self {
            geom: [geom_a, geom_b],
            pt_locator_a: OnceLock::new(),
            pt_locator_b: OnceLock::new(),
            is_collapsed: [false, false],
        }
    }

    /// Returns `true` if only a single input geometry was supplied (`geom[1].is_none()`).
    #[inline]
    pub const fn is_single(&self) -> bool {
        self.geom[1].is_none()
    }

    /// Returns the topological dimension of input `index` (`-1` if absent).
    #[inline]
    pub const fn get_dimension(&self, index: u8) -> i32 {
        match self.geom[index as usize] {
            Some(g) => g.dimension().as_i32(),
            None => -1,
        }
    }

    /// Returns the coordinate dimension (`2`, `3`, or `4`) of input `index` (`0` if absent).
    #[inline]
    pub fn get_coordinate_dimension(&self, index: u8) -> u8 {
        match self.geom[index as usize] {
            Some(g) => g.coordinate_dimension(),
            None => 0,
        }
    }

    /// Returns the input geometry at `geom_index` (`0` or `1`).
    #[inline]
    pub const fn get_geometry(&self, geom_index: u8) -> Option<&'a Geometry> {
        self.geom[geom_index as usize]
    }

    /// Returns the cached bounding [`Envelope`] of input `geom_index`, if present.
    #[inline]
    pub const fn get_envelope(&self, geom_index: u8) -> Option<&'a Envelope> {
        match self.geom[geom_index as usize] {
            Some(g) => Some(g.envelope_internal()),
            None => None,
        }
    }

    /// Returns `true` if input `geom_index` is absent or empty.
    #[inline]
    pub fn is_empty(&self, geom_index: u8) -> bool {
        self.geom[geom_index as usize].map_or(true, Geometry::is_empty)
    }

    /// Returns `true` if input `geom_index` is present and 2-dimensional (areal).
    #[inline]
    pub const fn is_area(&self, geom_index: u8) -> bool {
        self.get_dimension(geom_index) == 2
    }

    /// Returns the index (`0` or `1`) of the first areal input, or `-1` if neither is areal.
    #[inline]
    pub const fn get_area_index(&self) -> i32 {
        if self.get_dimension(0) == 2 {
            0
        } else if self.get_dimension(1) == 2 {
            1
        } else {
            -1
        }
    }

    /// Returns `true` if input `geom_index` is 1-dimensional (lineal).
    #[inline]
    pub const fn is_line(&self, geom_index: u8) -> bool {
        self.get_dimension(geom_index) == 1
    }

    /// Returns `true` if both inputs are present and 0-dimensional (puntal).
    #[inline]
    pub const fn is_all_points(&self) -> bool {
        self.get_dimension(0) == 0 && self.geom[1].is_some() && self.get_dimension(1) == 0
    }

    /// Returns `true` if at least one input is 0-dimensional (puntal).
    #[inline]
    pub const fn has_points(&self) -> bool {
        self.get_dimension(0) == 0 || self.get_dimension(1) == 0
    }

    /// Tests if input `geom_index` has edges (`dimension > 0`).
    #[inline]
    pub const fn has_edges(&self, geom_index: u8) -> bool {
        self.get_dimension(geom_index) > 0
    }

    /// Records whether input `geom_index` completely collapsed during noding.
    #[inline]
    pub fn set_collapsed(&mut self, geom_index: u8, is_geom_collapsed: bool) {
        self.is_collapsed[geom_index as usize] = is_geom_collapsed;
    }

    /// Returns whether input `geom_index` was marked collapsed.
    #[inline]
    pub const fn is_collapsed(&self, geom_index: u8) -> bool {
        self.is_collapsed[geom_index as usize]
    }

    /// Determines the [`Location`] of point `pt` within areal input `geom_index`
    /// (`InputGeometry::locatePointInArea`).
    ///
    /// Returns [`Location::Exterior`] if the geometry is absent, empty, or marked collapsed.
    pub fn locate_point_in_area(&self, geom_index: u8, pt: &CoordinateXY) -> Location {
        let idx = geom_index as usize;
        if self.is_collapsed[idx] {
            return Location::Exterior;
        }
        let Some(g) = self.geom[idx] else {
            return Location::Exterior;
        };
        if g.is_empty() {
            return Location::Exterior;
        }
        self.get_locator(geom_index).locate(pt)
    }

    /// Lazily constructs and returns the [`PointOnGeometryLocator`] for input `geom_index`.
    fn get_locator(&self, geom_index: u8) -> &AreaLocator<'a> {
        let slot = if geom_index == 0 {
            &self.pt_locator_a
        } else {
            &self.pt_locator_b
        };
        slot.get_or_init(|| {
            let g = self.geom[geom_index as usize]
                .expect("get_locator called only for present non-empty geometry");
            if g.has_curved_types() {
                AreaLocator::Simple(SimplePointInAreaLocator::new(g))
            } else {
                match IndexedPointInAreaLocator::new(g) {
                    Ok(indexed) => AreaLocator::Indexed(indexed),
                    Err(_) => AreaLocator::Simple(SimplePointInAreaLocator::new(g)),
                }
            }
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateSequence;
    use crate::geom::GeometryFactory;

    #[test]
    fn input_geometry_metadata_and_point_in_area_locator() {
        let gf = GeometryFactory::new();
        let poly: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 5.0),
                CoordinateXY::new(10.0, 5.0),
            ]))
            .unwrap()
            .into();

        let mut ig = InputGeometry::new(&poly, Some(&line));
        assert!(!ig.is_single());
        assert!(ig.is_area(0));
        assert!(ig.is_line(1));
        assert_eq!(ig.get_area_index(), 0);
        assert!(ig.has_edges(0));
        assert!(ig.has_edges(1));
        assert!(!ig.has_points());
        assert!(!ig.is_all_points());

        assert_eq!(
            ig.locate_point_in_area(0, &CoordinateXY::new(5.0, 5.0)),
            Location::Interior
        );
        assert_eq!(
            ig.locate_point_in_area(0, &CoordinateXY::new(0.0, 5.0)),
            Location::Boundary
        );
        assert_eq!(
            ig.locate_point_in_area(0, &CoordinateXY::new(20.0, 5.0)),
            Location::Exterior
        );

        // Collapsed geometry always reports Exterior
        ig.set_collapsed(0, true);
        assert_eq!(
            ig.locate_point_in_area(0, &CoordinateXY::new(5.0, 5.0)),
            Location::Exterior
        );

        // IndexedPointOnLineLocator
        let line_loc = IndexedPointOnLineLocator::new(&line);
        assert_eq!(
            line_loc.locate(&CoordinateXY::new(5.0, 5.0)),
            Location::Interior
        );
        assert_eq!(
            line_loc.locate(&CoordinateXY::new(0.0, 5.0)),
            Location::Boundary
        );
        assert_eq!(
            line_loc.locate(&CoordinateXY::new(5.0, 6.0)),
            Location::Exterior
        );
    }
}
