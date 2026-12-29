//! Closed linear ring geometry (`geos::geom::LinearRing`) matching GEOS 3.15.1
//! (`include/geos/geom/LinearRing.h` and `src/geom/LinearRing.cpp`).

use std::cmp::Ordering;
use std::sync::Arc;

use crate::core::{
    BoundaryNodeRule, Coordinate, CoordinateFilter, CoordinateMutator, CoordinateSequence,
    CoordinateSequenceFilter, CoordinateXY, Dimension, Envelope, GeosError, GeosResult,
    Orientation, PrecisionModel,
};

use crate::geom::factory::GeometryFactory;
use crate::geom::geometry::{Geometry, GeometrySortIndex, GeometryTypeId};
use crate::geom::line_string::LineString;
use crate::geom::point::Point;
use crate::geom::type_name::{GeometryTypeName, LINEAR_RING_TYPE_NAME};

/// An OGC SFS `LinearRing`: a closed `LineString` with either `0` or `>= 3` vertices
/// whose first and last 2D coordinates are equal.
#[derive(Debug, Clone)]
pub struct LinearRing {
    inner: LineString,
}

impl LinearRing {
    /// Minimum number of vertices allowed in a non-empty `LinearRing` (`3`).
    ///
    /// Note: a 3-vertex ring is topologically collapsed/invalid, but GEOS allows constructing
    /// it so it can be represented and repaired.
    pub const MINIMUM_VALID_SIZE: usize = 3;

    /// Constructs a `LinearRing` from an owned [`CoordinateSequence`].
    ///
    /// Returns [`GeosError::IllegalArgument`] if the sequence is non-empty and either
    /// has length 1, is not closed, or has fewer than [`Self::MINIMUM_VALID_SIZE`] vertices.
    pub fn from_sequence(
        coords: CoordinateSequence,
        factory: &GeometryFactory,
    ) -> GeosResult<Self> {
        Self::from_shared(Arc::new(coords), factory)
    }

    /// Constructs a `LinearRing` sharing an `Arc<CoordinateSequence>`.
    pub fn from_shared(
        coords: Arc<CoordinateSequence>,
        factory: &GeometryFactory,
    ) -> GeosResult<Self> {
        let inner = LineString::from_shared(coords, factory)?;
        Self::validate_inner(&inner)?;
        Ok(Self { inner })
    }

    /// Constructs an empty `LinearRing` with explicit `(has_z, has_m)` flags.
    pub fn empty(has_z: bool, has_m: bool, factory: &GeometryFactory) -> Self {
        Self {
            inner: LineString::empty(has_z, has_m, factory),
        }
    }

    /// Constructs an empty `LinearRing` with the given coordinate dimension (`0`, `2`, `3`, or `4`).
    pub fn empty_with_dim(coord_dim: usize, factory: &GeometryFactory) -> GeosResult<Self> {
        Ok(Self {
            inner: LineString::empty_with_dim(coord_dim, factory)?,
        })
    }

    fn validate_inner(inner: &LineString) -> GeosResult<()> {
        if inner.is_empty() {
            return Ok(());
        }
        if !inner.is_closed() {
            return Err(GeosError::illegal_argument(
                "Points of LinearRing do not form a closed linestring",
            ));
        }
        if inner.num_points() < Self::MINIMUM_VALID_SIZE {
            return Err(GeosError::illegal_argument(format!(
                "Invalid number of points in LinearRing found {} - must be 0 or >= {}",
                inner.num_points(),
                Self::MINIMUM_VALID_SIZE
            )));
        }
        Ok(())
    }

    /// Views this ring as a [`LineString`] reference.
    #[inline]
    pub const fn as_line_string(&self) -> &LineString {
        &self.inner
    }

    /// Converts this ring into a [`LineString`] (preserving shared coordinates, envelope, and SRID).
    #[inline]
    pub fn into_line_string(self) -> LineString {
        self.inner
    }

    /// Creates a [`LineString`] clone with the same coordinates and factory.
    #[inline]
    pub fn to_line_string(&self) -> LineString {
        self.inner.clone()
    }

    /// Returns a cloned copy of the underlying [`CoordinateSequence`].
    #[inline]
    pub fn coordinates(&self) -> CoordinateSequence {
        self.inner.coordinates()
    }

    /// Returns a read-only reference to the underlying [`CoordinateSequence`].
    #[inline]
    pub fn coordinates_ro(&self) -> &CoordinateSequence {
        self.inner.coordinates_ro()
    }

    /// Returns a reference to the shared `Arc<CoordinateSequence>`.
    #[inline]
    pub fn shared_coordinates(&self) -> &Arc<CoordinateSequence> {
        self.inner.shared_coordinates()
    }

    /// Replaces the ring's coordinates (`LinearRing::setPoints`) and refreshes its envelope.
    pub fn set_points(&mut self, coords: CoordinateSequence) {
        self.inner.set_sequence_unchecked(coords);
    }

    /// Returns the first 2D coordinate, or `None` if empty.
    #[inline]
    pub fn coordinate(&self) -> Option<CoordinateXY> {
        self.inner.coordinate()
    }

    /// Returns the `n`-th coordinate as a 3D [`Coordinate`], or `None` if out of bounds.
    #[inline]
    pub fn coordinate_n(&self, n: usize) -> Option<Coordinate> {
        self.inner.coordinate_n(n)
    }

    /// Returns the `n`-th vertex as a [`Point`], or `None` if out of bounds.
    #[inline]
    pub fn point_n(&self, n: usize) -> Option<Point> {
        self.inner.point_n(n)
    }

    /// Returns the first vertex as a [`Point`], or `None` if empty.
    #[inline]
    pub fn start_point(&self) -> Option<Point> {
        self.inner.start_point()
    }

    /// Returns the last vertex as a [`Point`], or `None` if empty.
    #[inline]
    pub fn end_point(&self) -> Option<Point> {
        self.inner.end_point()
    }

    /// Returns the start 2D coordinate, or `None` if empty.
    #[inline]
    pub fn start_coordinate(&self) -> Option<CoordinateXY> {
        self.inner.start_coordinate()
    }

    /// Returns the end 2D coordinate, or `None` if empty.
    #[inline]
    pub fn end_coordinate(&self) -> Option<CoordinateXY> {
        self.inner.end_coordinate()
    }

    /// Returns `true` if this ring is closed.
    ///
    /// Empty `LinearRing`s are closed by definition (`true`), matching GEOS `LinearRing::isClosed()`.
    #[inline]
    pub fn is_closed(&self) -> bool {
        if self.is_empty() {
            true
        } else {
            self.inner.is_closed()
        }
    }

    /// Returns `true` if `pt` is 2D-equal to any vertex in this ring.
    #[inline]
    pub fn is_coordinate(&self, pt: &CoordinateXY) -> bool {
        self.inner.is_coordinate(pt)
    }

    /// Returns `false` (`LinearRing` is always linear).
    #[inline]
    pub const fn is_curved(&self) -> bool {
        false
    }

    /// Returns the number of vertices.
    #[inline]
    pub fn num_points(&self) -> usize {
        self.inner.num_points()
    }

    /// Returns `true` if this ring contains no vertices.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.inner.is_empty()
    }

    /// Returns [`Dimension::L`] (`1`).
    #[inline]
    pub const fn dimension(&self) -> Dimension {
        Dimension::L
    }

    /// Returns [`Dimension::False`] (`-1`) because linear rings have no boundary.
    #[inline]
    pub const fn boundary_dimension(&self) -> Dimension {
        Dimension::False
    }

    /// Returns the coordinate dimension (`2`, `3`, or `4`).
    #[inline]
    pub fn coordinate_dimension(&self) -> u8 {
        self.inner.coordinate_dimension()
    }

    /// Returns `true` if this ring stores Z ordinates.
    #[inline]
    pub fn has_z(&self) -> bool {
        self.inner.has_z()
    }

    /// Returns `true` if this ring stores M ordinates.
    #[inline]
    pub fn has_m(&self) -> bool {
        self.inner.has_m()
    }

    /// Returns `"LinearRing"`.
    #[inline]
    pub const fn geometry_type(&self) -> &'static str {
        LINEAR_RING_TYPE_NAME
    }

    /// Returns [`GeometryTypeId::LinearRing`].
    #[inline]
    pub const fn geometry_type_id(&self) -> GeometryTypeId {
        GeometryTypeId::LinearRing
    }

    /// Returns [`GeometrySortIndex::LinearRing`].
    #[inline]
    pub const fn sort_index(&self) -> GeometrySortIndex {
        GeometrySortIndex::LinearRing
    }

    /// Returns the cached bounding [`Envelope`] (null if empty).
    #[inline]
    pub const fn envelope_internal(&self) -> &Envelope {
        self.inner.envelope_internal()
    }

    /// Returns the bounding box as a [`Geometry`].
    #[inline]
    pub fn envelope(&self) -> Geometry {
        self.inner.envelope()
    }

    /// Returns the 2D Euclidean perimeter length of this ring.
    #[inline]
    pub fn length(&self) -> f64 {
        self.inner.length()
    }

    /// Returns the boundary of this ring under the default OGC SFS (Mod-2) rule (empty `MultiPoint`).
    #[inline]
    pub fn boundary(&self) -> Geometry {
        self.boundary_with_rule(BoundaryNodeRule::OGC_SFS)
    }

    /// Returns the boundary of this ring under `rule`.
    pub fn boundary_with_rule(&self, rule: BoundaryNodeRule) -> Geometry {
        self.inner.boundary_with_rule(rule)
    }

    /// Returns the SRID of this ring.
    #[inline]
    pub const fn srid(&self) -> i32 {
        self.inner.srid()
    }

    /// Sets the SRID of this ring.
    #[inline]
    pub fn set_srid(&mut self, srid: i32) {
        self.inner.set_srid(srid);
    }

    /// Returns the [`PrecisionModel`] associated with this ring.
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        self.inner.precision_model()
    }

    /// Returns a [`GeometryFactory`] matching this ring's precision model and SRID.
    #[inline]
    pub const fn factory(&self) -> GeometryFactory {
        self.inner.factory()
    }

    /// Returns a clone adopting `factory`'s precision model and SRID.
    pub(crate) fn with_factory(&self, factory: &GeometryFactory) -> Self {
        Self {
            inner: self.inner.with_factory(factory),
        }
    }

    /// Orients this ring clockwise if `is_cw` is `true`, or counter-clockwise if `false`
    /// (`LinearRing::orient`).
    pub fn orient(&mut self, is_cw: bool) {
        if self.is_empty() {
            return;
        }
        if Orientation::is_ccw(self.coordinates_ro()) == is_cw {
            let mut seq = self.coordinates();
            seq.reverse();
            self.set_points(seq);
        }
    }

    /// Normalizes this ring in place (rotated to lexicographically smallest 2D vertex, clockwise).
    #[inline]
    pub fn normalize(&mut self) {
        self.inner.normalize();
    }

    /// Returns a new `LinearRing` with vertices in reverse order.
    #[inline]
    pub fn reverse(&self) -> Self {
        Self {
            inner: self.inner.reverse(),
        }
    }

    /// Tests 2D structural equality within `tolerance` against another `LinearRing`.
    #[inline]
    pub fn equals_exact(&self, other: &Self, tolerance: f64) -> bool {
        self.inner.equals_exact(&other.inner, tolerance)
    }

    /// Tests strict equality across all active dimensions (X, Y, Z, M, with `NaN == NaN`).
    #[inline]
    pub fn equals_identical(&self, other: &Self) -> bool {
        self.inner.equals_identical(&other.inner)
    }

    /// Compares this ring to another (`-1`, `0`, or `1`).
    #[inline]
    pub fn compare_to(&self, other: &Self) -> i32 {
        self.inner.compare_to(&other.inner)
    }

    /// Compares this ring to another returning a total [`Ordering`].
    #[inline]
    pub fn cmp_geom(&self, other: &Self) -> Ordering {
        self.inner.cmp_geom(&other.inner)
    }

    /// Applies a read-only [`CoordinateFilter`] to all vertices.
    #[inline]
    pub fn apply_ro(&self, filter: &mut (impl CoordinateFilter + ?Sized)) {
        self.inner.apply_ro(filter);
    }

    /// Applies a read-write [`CoordinateMutator`] to all vertices and refreshes the envelope.
    #[inline]
    pub fn apply_rw(&mut self, filter: &mut (impl CoordinateMutator + ?Sized)) {
        self.inner.apply_rw(filter);
    }

    /// Visits this ring's underlying [`CoordinateSequence`] mutably (including when empty)
    /// and refreshes its envelope.
    #[inline]
    pub fn visit_sequences_mut(&mut self, f: &mut impl FnMut(&mut CoordinateSequence)) {
        self.inner.visit_sequences_mut(f);
    }

    /// Applies a read-only [`CoordinateSequenceFilter`] to all vertices.
    #[inline]
    pub fn apply_sequence_ro(&self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        self.inner.apply_sequence_ro(filter);
    }

    /// Applies a read-write [`CoordinateSequenceFilter`] to all vertices.
    #[inline]
    pub fn apply_sequence_rw(&mut self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        self.inner.apply_sequence_rw(filter);
    }

    /// Recomputes cached state (envelope) after coordinate modifications.
    #[inline]
    pub fn geometry_changed(&mut self) {
        self.inner.geometry_changed();
    }

    /// Recomputes cached envelope for this ring.
    #[inline]
    pub fn geometry_changed_action(&mut self) {
        self.inner.geometry_changed_action();
    }
}

impl GeometryTypeName for LinearRing {
    const NAME: &'static str = LINEAR_RING_TYPE_NAME;
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn linear_ring_validation_and_empty_closed_semantics() {
        let gf = GeometryFactory::new();

        // Empty ring is valid AND closed by definition (differs from LineString!)
        let empty = gf.create_empty_linear_ring(false, false);
        assert!(empty.is_empty());
        assert!(empty.is_closed());
        assert_eq!(empty.boundary_dimension(), Dimension::False);
        assert_eq!(empty.geometry_type(), "LinearRing");
        assert_eq!(empty.geometry_type_id(), GeometryTypeId::LinearRing);

        // 1 point => error
        assert!(gf
            .create_linear_ring(CoordinateSequence::from_xy(&[CoordinateXY::new(0.0, 0.0)]))
            .is_err());

        // 2 closed points => error (< MINIMUM_VALID_SIZE = 3)
        assert!(gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .is_err());

        // Unclosed => error
        assert!(gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(0.0, 1.0),
            ]))
            .is_err());

        // 3-point collapsed ring is allowed to construct
        let collapsed = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        assert_eq!(collapsed.num_points(), 3);
        assert!(collapsed.is_closed());
    }

    #[test]
    fn linear_ring_orient_normalize_and_reverse() {
        let gf = GeometryFactory::new();
        let ccw_sq = CoordinateSequence::from_xy(&[
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(10.0, 10.0),
            CoordinateXY::new(0.0, 10.0),
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
        ]);
        let mut ring = gf.create_linear_ring(ccw_sq).unwrap();
        assert!(Orientation::is_ccw(ring.coordinates_ro()));

        ring.orient(true);
        assert!(!Orientation::is_ccw(ring.coordinates_ro()));
        ring.orient(false);
        assert!(Orientation::is_ccw(ring.coordinates_ro()));

        ring.normalize();
        assert!(!Orientation::is_ccw(ring.coordinates_ro()));
        assert_eq!(ring.start_coordinate(), Some(CoordinateXY::new(0.0, 0.0)));

        let rev = ring.reverse();
        assert!(Orientation::is_ccw(rev.coordinates_ro()));
        assert_eq!(rev.start_coordinate(), Some(CoordinateXY::new(0.0, 0.0)));
    }
}
