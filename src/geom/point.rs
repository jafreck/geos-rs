//! 0-dimensional point geometry (`geos::geom::Point`) matching GEOS 3.15.1
//! (`include/geos/geom/Point.h` and `src/geom/Point.cpp`).

use std::cmp::Ordering;

use crate::core::{
    Coordinate, CoordinateFilter, CoordinateMutator, CoordinateSequence, CoordinateSequenceFilter,
    CoordinateXY, CoordinateXYM, CoordinateXYZM, Dimension, Envelope, GeosError, GeosResult,
    PrecisionModel,
};

use crate::geom::factory::GeometryFactory;
use crate::geom::geometry::{
    cmp_coord_2d, equal_coords, Geometry, GeometrySortIndex, GeometryTypeId,
};
use crate::geom::type_name::{GeometryTypeName, POINT_TYPE_NAME};

/// A 0-dimensional geometry representing a single location in coordinate space,
/// or an empty point (`POINT EMPTY`).
#[derive(Debug, Clone)]
pub struct Point {
    coordinates: CoordinateSequence,
    envelope: Envelope,
    precision_model: PrecisionModel,
    srid: i32,
}

impl Point {
    /// Constructs a `Point` from a [`CoordinateSequence`] containing 0 or 1 coordinate.
    ///
    /// Returns [`GeosError::IllegalArgument`] if `coords.len() > 1`.
    pub fn from_sequence(
        coords: CoordinateSequence,
        factory: &GeometryFactory,
    ) -> GeosResult<Self> {
        if coords.len() > 1 {
            return Err(GeosError::illegal_argument(
                "Point coordinate list must contain a single element",
            ));
        }
        let envelope = Self::compute_envelope_for(&coords);
        Ok(Self {
            coordinates: coords,
            envelope,
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        })
    }

    /// Constructs an empty `Point` with explicit `(has_z, has_m)` flags.
    pub fn empty(has_z: bool, has_m: bool, factory: &GeometryFactory) -> Self {
        Self {
            coordinates: CoordinateSequence::with_zm(0, has_z, has_m),
            envelope: Envelope::NULL,
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        }
    }

    /// Constructs an empty `Point` with the given coordinate dimension (`2`, `3`, or `4`, or `0` for undeclared).
    pub fn empty_with_dim(coord_dim: usize, factory: &GeometryFactory) -> GeosResult<Self> {
        let coordinates = CoordinateSequence::with_dim(0, coord_dim)?;
        Ok(Self {
            coordinates,
            envelope: Envelope::NULL,
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        })
    }

    /// Constructs a 2D `Point` from a [`CoordinateXY`].
    pub fn from_xy(coord: CoordinateXY, factory: &GeometryFactory) -> Self {
        let coordinates = CoordinateSequence::from_xy(&[coord]);
        let envelope = Envelope::from_coord(&coord);
        Self {
            coordinates,
            envelope,
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        }
    }

    /// Constructs a `Point` from a [`Coordinate`] (matching GEOS `Point(const Coordinate&)`
    /// with undeclared dimension so `has_z()` is `!coord.z.is_nan()`).
    pub fn from_xyz(coord: Coordinate, factory: &GeometryFactory) -> Self {
        let coordinates = CoordinateSequence::from_xyz(&[coord]);
        let envelope = Envelope::from_coord(&coord);
        Self {
            coordinates,
            envelope,
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        }
    }

    /// Constructs a 3D measured `Point` from a [`CoordinateXYM`].
    pub fn from_xym(coord: CoordinateXYM, factory: &GeometryFactory) -> Self {
        let coordinates = CoordinateSequence::from_xym(&[coord]);
        let envelope = Envelope::from_coord(&coord);
        Self {
            coordinates,
            envelope,
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        }
    }

    /// Constructs a `Point` from a [`CoordinateXYZM`], matching GEOS `Point(const CoordinateXYZM&)`:
    /// Z and M flags are set from `!coord.z.is_nan()` and `!coord.m.is_nan()`.
    pub fn from_xyzm(coord: CoordinateXYZM, factory: &GeometryFactory) -> Self {
        let mut coordinates =
            CoordinateSequence::with_zm_init(1, !coord.z.is_nan(), !coord.m.is_nan(), false);
        coordinates.set_at(0, coord);
        let envelope = Envelope::from_coord(&coord);
        Self {
            coordinates,
            envelope,
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        }
    }

    /// Returns a cloned copy of this point's [`CoordinateSequence`].
    #[inline]
    pub fn coordinates(&self) -> CoordinateSequence {
        self.coordinates.clone()
    }

    /// Returns a read-only reference to this point's internal [`CoordinateSequence`].
    #[inline]
    pub fn coordinates_ro(&self) -> &CoordinateSequence {
        &self.coordinates
    }

    /// Returns the 2D coordinate of this point, or `None` if empty.
    #[inline]
    pub fn coordinate(&self) -> Option<CoordinateXY> {
        if self.is_empty() {
            None
        } else {
            Some(self.coordinates.get_xy(0))
        }
    }

    /// Sets the X and Y ordinates of this point (inserting a coordinate if empty)
    /// and updates the cached envelope.
    pub fn set_xy(&mut self, x: f64, y: f64) {
        if self.is_empty() {
            self.coordinates.push_xy(x, y);
        } else {
            self.coordinates.set_x(0, x);
            self.coordinates.set_y(0, y);
        }
        self.geometry_changed_action();
    }

    /// Returns the X ordinate, or [`GeosError::UnsupportedOperation`] if empty.
    pub fn x(&self) -> GeosResult<f64> {
        if self.is_empty() {
            return Err(GeosError::unsupported_operation(
                "getX called on empty Point",
            ));
        }
        Ok(self.coordinates.get_x(0))
    }

    /// Returns the Y ordinate, or [`GeosError::UnsupportedOperation`] if empty.
    pub fn y(&self) -> GeosResult<f64> {
        if self.is_empty() {
            return Err(GeosError::unsupported_operation(
                "getY called on empty Point",
            ));
        }
        Ok(self.coordinates.get_y(0))
    }

    /// Returns the Z ordinate (`NaN` if 2D/XYM), or [`GeosError::UnsupportedOperation`] if empty.
    pub fn z(&self) -> GeosResult<f64> {
        if self.is_empty() {
            return Err(GeosError::unsupported_operation(
                "getZ called on empty Point",
            ));
        }
        Ok(self.coordinates.get_z(0))
    }

    /// Returns the M ordinate (`NaN` if 2D/XYZ), or [`GeosError::UnsupportedOperation`] if empty.
    pub fn m(&self) -> GeosResult<f64> {
        if self.is_empty() {
            return Err(GeosError::unsupported_operation(
                "getM called on empty Point",
            ));
        }
        Ok(self.coordinates.get_m(0))
    }

    /// Returns the number of vertices (`0` if empty, `1` otherwise).
    #[inline]
    pub fn num_points(&self) -> usize {
        self.coordinates.len()
    }

    /// Returns `true` if this point has no coordinates.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.coordinates.is_empty()
    }

    /// Points are always simple (`true`).
    #[inline]
    pub const fn is_simple(&self) -> bool {
        true
    }

    /// Returns [`Dimension::P`] (`0`).
    #[inline]
    pub const fn dimension(&self) -> Dimension {
        Dimension::P
    }

    /// Returns [`Dimension::False`] (`-1`) because points have no boundary.
    #[inline]
    pub const fn boundary_dimension(&self) -> Dimension {
        Dimension::False
    }

    /// Returns the coordinate dimension (`2`, `3`, or `4`).
    #[inline]
    pub fn coordinate_dimension(&self) -> u8 {
        self.coordinates.dimension() as u8
    }

    /// Returns `true` if this point stores Z ordinates.
    #[inline]
    pub fn has_z(&self) -> bool {
        self.coordinates.has_z()
    }

    /// Returns `true` if this point stores M ordinates.
    #[inline]
    pub fn has_m(&self) -> bool {
        self.coordinates.has_m()
    }

    /// Returns `"Point"`.
    #[inline]
    pub const fn geometry_type(&self) -> &'static str {
        POINT_TYPE_NAME
    }

    /// Returns [`GeometryTypeId::Point`].
    #[inline]
    pub const fn geometry_type_id(&self) -> GeometryTypeId {
        GeometryTypeId::Point
    }

    /// Returns [`GeometrySortIndex::Point`].
    #[inline]
    pub const fn sort_index(&self) -> GeometrySortIndex {
        GeometrySortIndex::Point
    }

    /// Returns the cached bounding [`Envelope`] (null if empty).
    #[inline]
    pub const fn envelope_internal(&self) -> &Envelope {
        &self.envelope
    }

    /// Returns the bounding box as a [`Geometry`].
    pub fn envelope(&self) -> Geometry {
        self.factory().to_geometry(&self.envelope)
    }

    /// Returns the boundary of this point: an empty `GeometryCollection`.
    pub fn boundary(&self) -> Geometry {
        Geometry::GeometryCollection(self.factory().create_empty_geometry_collection())
    }

    /// Returns the SRID of this point.
    #[inline]
    pub const fn srid(&self) -> i32 {
        self.srid
    }

    /// Sets the SRID of this point.
    #[inline]
    pub fn set_srid(&mut self, srid: i32) {
        self.srid = srid;
    }

    /// Returns the [`PrecisionModel`] associated with this point.
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        &self.precision_model
    }

    /// Returns a [`GeometryFactory`] matching this point's precision model and SRID.
    #[inline]
    pub const fn factory(&self) -> GeometryFactory {
        GeometryFactory::with_precision_and_srid(self.precision_model, self.srid)
    }

    /// Returns a clone adopting `factory`'s precision model and SRID.
    pub(crate) fn with_factory(&self, factory: &GeometryFactory) -> Self {
        Self {
            coordinates: self.coordinates.clone(),
            envelope: self.envelope,
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        }
    }

    /// Normalizes this point in place (no-op: a point is always in normal form).
    #[inline]
    pub fn normalize(&mut self) {}

    /// Returns a reversed copy of this point (identical clone).
    #[inline]
    pub fn reverse(&self) -> Self {
        self.clone()
    }

    /// Tests 2D structural equality within `tolerance` against another `Point`.
    pub fn equals_exact(&self, other: &Self, tolerance: f64) -> bool {
        if self.is_empty() {
            return other.is_empty();
        }
        if other.is_empty() {
            return false;
        }
        equal_coords(
            self.coordinates.get_xy(0),
            other.coordinates.get_xy(0),
            tolerance,
        )
    }

    /// Tests strict equality across all active dimensions (X, Y, Z, M, with `NaN == NaN`).
    #[inline]
    pub fn equals_identical(&self, other: &Self) -> bool {
        self.coordinates.equals_identical(&other.coordinates)
    }

    /// Compares this point to another point (`-1`, `0`, or `1`), with empty points ordered first.
    pub fn compare_to(&self, other: &Self) -> i32 {
        match self.cmp_geom(other) {
            Ordering::Less => -1,
            Ordering::Equal => 0,
            Ordering::Greater => 1,
        }
    }

    /// Compares this point to another point returning a total [`Ordering`].
    pub fn cmp_geom(&self, other: &Self) -> Ordering {
        if self.is_empty() && other.is_empty() {
            return Ordering::Equal;
        }
        if self.is_empty() {
            return Ordering::Less;
        }
        if other.is_empty() {
            return Ordering::Greater;
        }
        cmp_coord_2d(self.coordinates.get_xy(0), other.coordinates.get_xy(0))
    }

    /// Applies a read-only [`CoordinateFilter`] to this point's coordinate (if non-empty).
    pub fn apply_ro(&self, filter: &mut (impl CoordinateFilter + ?Sized)) {
        self.coordinates.apply_ro(filter);
    }

    /// Applies a read-write [`CoordinateMutator`] to this point's coordinate and refreshes its envelope.
    pub fn apply_rw(&mut self, filter: &mut (impl CoordinateMutator + ?Sized)) {
        self.coordinates.apply_rw(filter);
        self.geometry_changed_action();
    }

    /// Visits this point's underlying [`CoordinateSequence`] mutably (including when empty)
    /// and refreshes its envelope.
    pub fn visit_sequences_mut(&mut self, f: &mut impl FnMut(&mut CoordinateSequence)) {
        f(&mut self.coordinates);
        self.geometry_changed_action();
    }

    /// Applies a read-only [`CoordinateSequenceFilter`] to index 0 (if non-empty).
    pub fn apply_sequence_ro(&self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        if self.is_empty() {
            return;
        }
        filter.filter_ro(&self.coordinates, 0);
    }

    /// Applies a read-write [`CoordinateSequenceFilter`] to index 0 (if non-empty).
    pub fn apply_sequence_rw(&mut self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        if self.is_empty() {
            return;
        }
        filter.filter_rw(&mut self.coordinates, 0);
        if filter.is_geometry_changed() {
            self.geometry_changed();
        }
    }

    /// Recomputes cached state (envelope) after coordinate modifications.
    #[inline]
    pub fn geometry_changed(&mut self) {
        self.geometry_changed_action();
    }

    /// Recomputes cached state for this point.
    #[inline]
    pub fn geometry_changed_action(&mut self) {
        self.envelope = Self::compute_envelope_for(&self.coordinates);
    }

    fn compute_envelope_for(coords: &CoordinateSequence) -> Envelope {
        if coords.is_empty() {
            Envelope::NULL
        } else {
            Envelope::from_coord(&coords.get_xy(0))
        }
    }
}

impl GeometryTypeName for Point {
    const NAME: &'static str = POINT_TYPE_NAME;
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{Coord, CoordinateArrayFilter, FnCoordinateMutator};

    #[test]
    fn point_2d_z_m_zm_and_empty_construction() {
        let gf = GeometryFactory::with_srid(4326);

        let p2 = gf.create_point_xy(CoordinateXY::new(1.5, -2.5));
        assert!(!p2.is_empty());
        assert_eq!(p2.num_points(), 1);
        assert_eq!(p2.coordinate_dimension(), 2);
        assert!(!p2.has_z());
        assert!(!p2.has_m());
        assert_eq!(p2.x().unwrap(), 1.5);
        assert_eq!(p2.y().unwrap(), -2.5);
        assert!(p2.z().unwrap().is_nan());
        assert!(p2.m().unwrap().is_nan());
        assert_eq!(p2.srid(), 4326);
        assert_eq!(p2.dimension(), Dimension::P);
        assert_eq!(p2.boundary_dimension(), Dimension::False);
        assert_eq!(p2.geometry_type(), "Point");
        assert_eq!(p2.geometry_type_id(), GeometryTypeId::Point);
        assert_eq!(
            p2.envelope_internal(),
            &Envelope::from_xy(1.5, 1.5, -2.5, -2.5)
        );

        // Coordinate with NaN z has undeclared dim => has_z() == false, dim == 2
        let p_xyz_nan = gf.create_point_xyz(Coordinate::new(3.0, 4.0));
        assert!(!p_xyz_nan.has_z());
        assert_eq!(p_xyz_nan.coordinate_dimension(), 2);

        let p_xyz = gf.create_point_xyz(Coordinate::new_xyz(3.0, 4.0, 5.0));
        assert!(p_xyz.has_z());
        assert!(!p_xyz.has_m());
        assert_eq!(p_xyz.coordinate_dimension(), 3);
        assert_eq!(p_xyz.z().unwrap(), 5.0);

        let p_xym = gf.create_point_xym(CoordinateXYM::new(3.0, 4.0, 9.0));
        assert!(!p_xym.has_z());
        assert!(p_xym.has_m());
        assert_eq!(p_xym.coordinate_dimension(), 3);
        assert_eq!(p_xym.m().unwrap(), 9.0);

        let p_xyzm = gf.create_point_xyzm(CoordinateXYZM::new(1.0, 2.0, 3.0, 4.0));
        assert!(p_xyzm.has_z());
        assert!(p_xyzm.has_m());
        assert_eq!(p_xyzm.coordinate_dimension(), 4);
        assert_eq!(p_xyzm.z().unwrap(), 3.0);
        assert_eq!(p_xyzm.m().unwrap(), 4.0);

        // XYZM with NaN Z degrades to XYM matching GEOS Point(const CoordinateXYZM&)
        let p_xyzm_no_z = gf.create_point_xyzm(CoordinateXYZM::new(1.0, 2.0, f64::NAN, 4.0));
        assert!(!p_xyzm_no_z.has_z());
        assert!(p_xyzm_no_z.has_m());
        assert_eq!(p_xyzm_no_z.coordinate_dimension(), 3);
        assert_eq!(p_xyzm_no_z.m().unwrap(), 4.0);

        // Empty points across dimensions
        let pe2 = gf.create_empty_point(false, false);
        assert!(pe2.is_empty());
        assert_eq!(pe2.num_points(), 0);
        assert_eq!(pe2.coordinate(), None);
        assert!(pe2.envelope_internal().is_null());
        assert!(pe2.x().is_err());
        assert!(pe2.y().is_err());
        assert!(pe2.z().is_err());
        assert!(pe2.m().is_err());
        assert_eq!(pe2.coordinate_dimension(), 2);

        let pe_zm = gf.create_empty_point(true, true);
        assert!(pe_zm.is_empty());
        assert!(pe_zm.has_z());
        assert!(pe_zm.has_m());
        assert_eq!(pe_zm.coordinate_dimension(), 4);

        // Reject >1 coordinate
        let seq = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(1.0, 1.0),
        ]);
        assert!(gf.create_point_from_sequence(seq).is_err());
    }

    #[test]
    fn point_mutation_equality_ordering_and_boundary() {
        let gf = GeometryFactory::new();
        let mut p = gf.create_empty_point(false, false);
        p.set_xy(10.0, 20.0);
        assert!(!p.is_empty());
        assert_eq!(p.coordinate(), Some(CoordinateXY::new(10.0, 20.0)));
        assert_eq!(
            p.envelope_internal(),
            &Envelope::from_xy(10.0, 10.0, 20.0, 20.0)
        );

        let mut shift = FnCoordinateMutator(|c: &mut CoordinateXY| {
            c.x += 5.0;
            c.y -= 5.0;
        });
        p.apply_rw(&mut shift);
        assert_eq!(p.coordinate(), Some(CoordinateXY::new(15.0, 15.0)));
        assert_eq!(
            p.envelope_internal(),
            &Envelope::from_xy(15.0, 15.0, 15.0, 15.0)
        );

        let mut collector = CoordinateArrayFilter::new();
        p.apply_ro(&mut collector);
        assert_eq!(collector.len(), 1);
        assert_eq!(collector.coords()[0].to_xy(), CoordinateXY::new(15.0, 15.0));

        // equalsExact ignores Z/M, uses Euclidean tolerance; equalsIdentical checks all dims
        let p_z = gf.create_point_xyz(Coordinate::new_xyz(15.0, 15.0, 99.0));
        assert!(p.equals_exact(&p_z, 0.0));
        assert!(!p.equals_identical(&p_z));

        let p_near = gf.create_point_xy(CoordinateXY::new(18.0, 19.0)); // exact dist = 5.0
        assert!(p.equals_exact(&p_near, 5.0));
        assert!(!p.equals_exact(&p_near, 4.99));

        // Empty point ordering and equality
        let e2 = gf.create_empty_point(false, false);
        let e3 = gf.create_empty_point(true, false);
        assert!(e2.equals_exact(&e3, 0.0));
        assert!(!e2.equals_identical(&e3));
        assert_eq!(e2.compare_to(&e3), 0);
        assert_eq!(e2.compare_to(&p), -1);
        assert_eq!(p.compare_to(&e2), 1);

        // Boundary is empty GeometryCollection
        let bdy = p.boundary();
        assert_eq!(bdy.geometry_type_id(), GeometryTypeId::GeometryCollection);
        assert!(bdy.is_empty());
    }
}
