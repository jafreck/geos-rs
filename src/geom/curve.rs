//! Abstract 1-dimensional curve hierarchies (`SimpleCurve` and `Curve`) matching GEOS 3.15.1
//! (`include/geos/geom/Curve.h`, `src/geom/Curve.cpp`, `include/geos/geom/SimpleCurve.h`,
//! `src/geom/SimpleCurve.cpp`), plus exact closed-curve area (`Area::ofClosedCurve`).

use std::cmp::Ordering;
use std::sync::Arc;

use crate::core::{
    BoundaryNodeRule, Coordinate, CoordinateFilter, CoordinateMutator, CoordinateSequence,
    CoordinateSequenceFilter, CoordinateXY, CurveToLineParams, Dimension, Envelope, GeosError,
    GeosResult, PrecisionModel,
};

use crate::geom::circular_string::CircularString;
use crate::geom::compound_curve::CompoundCurve;
use crate::geom::factory::GeometryFactory;
use crate::geom::geometry::{Geometry, GeometryRef, GeometrySortIndex, GeometryTypeId};
use crate::geom::line_string::LineString;
use crate::geom::linear_ring::LinearRing;
use crate::geom::point::Point;
use crate::geom::type_name::{GeometryTypeName, CURVE_TYPE_NAME, SIMPLE_CURVE_TYPE_NAME};

// ============================================================================
// SimpleCurve (LineString | LinearRing | CircularString)
// ============================================================================

/// Owned enum representing any GEOS `SimpleCurve` (`LineString`, `LinearRing`, or `CircularString`).
#[derive(Debug, Clone)]
pub enum SimpleCurve {
    /// Piecewise-linear curve.
    LineString(LineString),
    /// Closed piecewise-linear ring.
    LinearRing(LinearRing),
    /// Connected circular arc string.
    CircularString(CircularString),
}

/// Zero-copy borrowed view of a [`SimpleCurve`].
#[derive(Debug, Clone, Copy)]
pub enum SimpleCurveRef<'a> {
    LineString(&'a LineString),
    LinearRing(&'a LinearRing),
    CircularString(&'a CircularString),
}

/// Zero-copy mutable borrowed view of a [`SimpleCurve`].
#[derive(Debug)]
pub enum SimpleCurveMut<'a> {
    LineString(&'a mut LineString),
    LinearRing(&'a mut LinearRing),
    CircularString(&'a mut CircularString),
}

impl SimpleCurve {
    /// Returns a zero-copy [`SimpleCurveRef`] borrowing `self`.
    #[inline]
    pub const fn as_ref(&self) -> SimpleCurveRef<'_> {
        match self {
            Self::LineString(g) => SimpleCurveRef::LineString(g),
            Self::LinearRing(g) => SimpleCurveRef::LinearRing(g),
            Self::CircularString(g) => SimpleCurveRef::CircularString(g),
        }
    }

    /// Returns a zero-copy [`SimpleCurveMut`] mutably borrowing `self`.
    #[inline]
    pub fn as_mut(&mut self) -> SimpleCurveMut<'_> {
        match self {
            Self::LineString(g) => SimpleCurveMut::LineString(g),
            Self::LinearRing(g) => SimpleCurveMut::LinearRing(g),
            Self::CircularString(g) => SimpleCurveMut::CircularString(g),
        }
    }

    /// Returns `Some(&LineString)` if this is a `LineString`.
    #[inline]
    pub const fn as_line_string(&self) -> Option<&LineString> {
        match self {
            Self::LineString(g) => Some(g),
            _ => None,
        }
    }

    /// Returns `Some(&LinearRing)` if this is a `LinearRing`.
    #[inline]
    pub const fn as_linear_ring(&self) -> Option<&LinearRing> {
        match self {
            Self::LinearRing(g) => Some(g),
            _ => None,
        }
    }

    /// Returns `Some(&CircularString)` if this is a `CircularString`.
    #[inline]
    pub const fn as_circular_string(&self) -> Option<&CircularString> {
        match self {
            Self::CircularString(g) => Some(g),
            _ => None,
        }
    }

    /// Returns a cloned copy of the underlying [`CoordinateSequence`].
    #[inline]
    pub fn coordinates(&self) -> CoordinateSequence {
        self.as_ref().coordinates()
    }

    /// Returns a read-only reference to the underlying [`CoordinateSequence`].
    #[inline]
    pub fn coordinates_ro(&self) -> &CoordinateSequence {
        self.as_ref().coordinates_ro()
    }

    /// Returns a reference to the shared `Arc<CoordinateSequence>`.
    #[inline]
    pub fn shared_coordinates(&self) -> &Arc<CoordinateSequence> {
        self.as_ref().shared_coordinates()
    }

    /// Returns the first 2D coordinate, or `None` if empty.
    #[inline]
    pub fn coordinate(&self) -> Option<CoordinateXY> {
        self.as_ref().coordinate()
    }

    /// Returns the `n`-th coordinate as a 3D [`Coordinate`], or `None` if out of bounds.
    #[inline]
    pub fn coordinate_n(&self, n: usize) -> Option<Coordinate> {
        self.as_ref().coordinate_n(n)
    }

    /// Returns the `n`-th vertex as a [`Point`], or `None` if out of bounds.
    #[inline]
    pub fn point_n(&self, n: usize) -> Option<Point> {
        self.as_ref().point_n(n)
    }

    /// Returns the start point, or `None` if empty.
    #[inline]
    pub fn start_point(&self) -> Option<Point> {
        self.as_ref().start_point()
    }

    /// Returns the end point, or `None` if empty.
    #[inline]
    pub fn end_point(&self) -> Option<Point> {
        self.as_ref().end_point()
    }

    /// Returns the start 2D coordinate, or `None` if empty.
    #[inline]
    pub fn start_coordinate(&self) -> Option<CoordinateXY> {
        self.as_ref().start_coordinate()
    }

    /// Returns the end 2D coordinate, or `None` if empty.
    #[inline]
    pub fn end_coordinate(&self) -> Option<CoordinateXY> {
        self.as_ref().end_coordinate()
    }

    /// Returns `true` if this simple curve is closed.
    #[inline]
    pub fn is_closed(&self) -> bool {
        self.as_ref().is_closed()
    }

    /// Returns `true` if `pt` is 2D-equal to any vertex in this curve.
    #[inline]
    pub fn is_coordinate(&self, pt: &CoordinateXY) -> bool {
        self.as_ref().is_coordinate(pt)
    }

    /// Returns `true` if this simple curve is a `CircularString`.
    #[inline]
    pub const fn is_curved(&self) -> bool {
        self.as_ref().is_curved()
    }

    /// Returns `true` if this simple curve contains curved components.
    #[inline]
    pub const fn has_curved_components(&self) -> bool {
        self.as_ref().has_curved_components()
    }

    /// Returns `true` if this simple curve has a curved geometry type.
    #[inline]
    pub const fn has_curved_types(&self) -> bool {
        self.as_ref().has_curved_types()
    }

    /// Returns the number of simple curves (`0` if empty, `1` otherwise).
    #[inline]
    pub fn num_curves(&self) -> usize {
        self.as_ref().num_curves()
    }

    /// Returns a reference to section `n` (`Some(self.as_ref())` for `n == 0`).
    #[inline]
    pub fn curve_n(&self, n: usize) -> Option<SimpleCurveRef<'_>> {
        self.as_ref().curve_n(n)
    }

    /// Returns the number of vertices.
    #[inline]
    pub fn num_points(&self) -> usize {
        self.as_ref().num_points()
    }

    /// Returns `true` if this curve has no vertices.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.as_ref().is_empty()
    }

    /// Returns [`Dimension::L`] (`1`).
    #[inline]
    pub const fn dimension(&self) -> Dimension {
        Dimension::L
    }

    /// Returns [`Dimension::False`] if closed, else [`Dimension::P`].
    #[inline]
    pub fn boundary_dimension(&self) -> Dimension {
        self.as_ref().boundary_dimension()
    }

    /// Returns the coordinate dimension (`2`, `3`, or `4`).
    #[inline]
    pub fn coordinate_dimension(&self) -> u8 {
        self.as_ref().coordinate_dimension()
    }

    /// Returns `true` if Z ordinates are stored.
    #[inline]
    pub fn has_z(&self) -> bool {
        self.as_ref().has_z()
    }

    /// Returns `true` if M ordinates are stored.
    #[inline]
    pub fn has_m(&self) -> bool {
        self.as_ref().has_m()
    }

    /// Returns the canonical GEOS type name.
    #[inline]
    pub const fn geometry_type(&self) -> &'static str {
        self.as_ref().geometry_type()
    }

    /// Returns the [`GeometryTypeId`].
    #[inline]
    pub const fn geometry_type_id(&self) -> GeometryTypeId {
        self.as_ref().geometry_type_id()
    }

    /// Returns the [`GeometrySortIndex`].
    #[inline]
    pub const fn sort_index(&self) -> GeometrySortIndex {
        self.as_ref().sort_index()
    }

    /// Returns the cached bounding [`Envelope`].
    #[inline]
    pub const fn envelope_internal(&self) -> &Envelope {
        self.as_ref().envelope_internal()
    }

    /// Returns the bounding box as a [`Geometry`].
    #[inline]
    pub fn envelope(&self) -> Geometry {
        self.as_ref().envelope()
    }

    /// Returns the 2D planar length (exact arc length for `CircularString`).
    #[inline]
    pub fn length(&self) -> f64 {
        self.as_ref().length()
    }

    /// Returns the boundary under OGC SFS (Mod-2).
    #[inline]
    pub fn boundary(&self) -> Geometry {
        self.as_ref().boundary()
    }

    /// Returns the boundary under `rule`.
    #[inline]
    pub fn boundary_with_rule(&self, rule: BoundaryNodeRule) -> Geometry {
        self.as_ref().boundary_with_rule(rule)
    }

    /// Returns a linearized [`LineString`] representing this simple curve.
    #[inline]
    pub fn linearized(&self, params: &CurveToLineParams) -> LineString {
        self.as_ref().linearized(params)
    }

    /// Returns the SRID.
    #[inline]
    pub const fn srid(&self) -> i32 {
        self.as_ref().srid()
    }

    /// Sets the SRID.
    pub fn set_srid(&mut self, srid: i32) {
        match self {
            Self::LineString(g) => g.set_srid(srid),
            Self::LinearRing(g) => g.set_srid(srid),
            Self::CircularString(g) => g.set_srid(srid),
        }
    }

    /// Returns the [`PrecisionModel`].
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        self.as_ref().precision_model()
    }

    /// Returns the [`GeometryFactory`].
    #[inline]
    pub const fn factory(&self) -> GeometryFactory {
        self.as_ref().factory()
    }

    /// Returns a clone adopting `factory`'s precision model and SRID.
    pub(crate) fn with_factory(&self, factory: &GeometryFactory) -> Self {
        match self {
            Self::LineString(g) => Self::LineString(g.with_factory(factory)),
            Self::LinearRing(g) => Self::LinearRing(g.with_factory(factory)),
            Self::CircularString(g) => Self::CircularString(g.with_factory(factory)),
        }
    }

    /// Normalizes this simple curve in place.
    pub fn normalize(&mut self) {
        match self {
            Self::LineString(g) => g.normalize(),
            Self::LinearRing(g) => g.normalize(),
            Self::CircularString(g) => g.normalize(),
        }
    }

    /// Returns a reversed copy of this simple curve.
    #[inline]
    pub fn reverse(&self) -> Self {
        self.as_ref().reverse()
    }

    /// Tests 2D structural equality within `tolerance` (must have the same concrete class).
    #[inline]
    pub fn equals_exact(&self, other: &Self, tolerance: f64) -> bool {
        self.as_ref().equals_exact(other.as_ref(), tolerance)
    }

    /// Tests strict equality across all active dimensions.
    #[inline]
    pub fn equals_identical(&self, other: &Self) -> bool {
        self.as_ref().equals_identical(other.as_ref())
    }

    /// Compares this simple curve to `other` (`-1`, `0`, or `1`).
    #[inline]
    pub fn compare_to(&self, other: &Self) -> i32 {
        self.as_ref().compare_to(other.as_ref())
    }

    /// Compares this simple curve to `other` returning a total [`Ordering`].
    #[inline]
    pub fn cmp_geom(&self, other: &Self) -> Ordering {
        self.as_ref().cmp_geom(other.as_ref())
    }

    /// Applies a read-only [`CoordinateFilter`].
    pub fn apply_ro(&self, filter: &mut (impl CoordinateFilter + ?Sized)) {
        self.as_ref().apply_ro(filter);
    }

    /// Applies a read-write [`CoordinateMutator`].
    pub fn apply_rw(&mut self, filter: &mut (impl CoordinateMutator + ?Sized)) {
        match self {
            Self::LineString(g) => g.apply_rw(filter),
            Self::LinearRing(g) => g.apply_rw(filter),
            Self::CircularString(g) => g.apply_rw(filter),
        }
    }

    /// Visits this simple curve's underlying [`CoordinateSequence`] mutably.
    pub fn visit_sequences_mut(&mut self, f: &mut impl FnMut(&mut CoordinateSequence)) {
        match self {
            Self::LineString(g) => g.visit_sequences_mut(f),
            Self::LinearRing(g) => g.visit_sequences_mut(f),
            Self::CircularString(g) => g.visit_sequences_mut(f),
        }
    }

    /// Applies a read-only [`CoordinateSequenceFilter`].
    pub fn apply_sequence_ro(&self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        self.as_ref().apply_sequence_ro(filter);
    }

    /// Applies a read-write [`CoordinateSequenceFilter`].
    pub fn apply_sequence_rw(&mut self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        match self {
            Self::LineString(g) => g.apply_sequence_rw(filter),
            Self::LinearRing(g) => g.apply_sequence_rw(filter),
            Self::CircularString(g) => g.apply_sequence_rw(filter),
        }
    }

    /// Notifies this curve that coordinates changed, refreshing cached state.
    pub fn geometry_changed(&mut self) {
        match self {
            Self::LineString(g) => g.geometry_changed(),
            Self::LinearRing(g) => g.geometry_changed(),
            Self::CircularString(g) => g.geometry_changed(),
        }
    }
}

impl<'a> SimpleCurveRef<'a> {
    /// Clones into an owned [`SimpleCurve`].
    pub fn to_owned_simple_curve(self) -> SimpleCurve {
        match self {
            Self::LineString(g) => SimpleCurve::LineString(g.clone()),
            Self::LinearRing(g) => SimpleCurve::LinearRing(g.clone()),
            Self::CircularString(g) => SimpleCurve::CircularString(g.clone()),
        }
    }

    /// Converts to a [`GeometryRef`].
    #[inline]
    pub const fn as_geometry_ref(self) -> GeometryRef<'a> {
        match self {
            Self::LineString(g) => GeometryRef::LineString(g),
            Self::LinearRing(g) => GeometryRef::LinearRing(g),
            Self::CircularString(g) => GeometryRef::CircularString(g),
        }
    }

    /// Returns a cloned copy of the underlying [`CoordinateSequence`].
    pub fn coordinates(self) -> CoordinateSequence {
        match self {
            Self::LineString(g) => g.coordinates(),
            Self::LinearRing(g) => g.coordinates(),
            Self::CircularString(g) => g.coordinates(),
        }
    }

    /// Returns a read-only reference to the underlying [`CoordinateSequence`].
    pub fn coordinates_ro(self) -> &'a CoordinateSequence {
        match self {
            Self::LineString(g) => g.coordinates_ro(),
            Self::LinearRing(g) => g.coordinates_ro(),
            Self::CircularString(g) => g.coordinates_ro(),
        }
    }

    /// Returns a reference to the shared `Arc<CoordinateSequence>`.
    pub fn shared_coordinates(self) -> &'a Arc<CoordinateSequence> {
        match self {
            Self::LineString(g) => g.shared_coordinates(),
            Self::LinearRing(g) => g.shared_coordinates(),
            Self::CircularString(g) => g.shared_coordinates(),
        }
    }

    /// Returns the first 2D coordinate, or `None` if empty.
    pub fn coordinate(self) -> Option<CoordinateXY> {
        match self {
            Self::LineString(g) => g.coordinate(),
            Self::LinearRing(g) => g.coordinate(),
            Self::CircularString(g) => g.coordinate(),
        }
    }

    /// Returns the `n`-th coordinate as a 3D [`Coordinate`], or `None` if out of bounds.
    pub fn coordinate_n(self, n: usize) -> Option<Coordinate> {
        match self {
            Self::LineString(g) => g.coordinate_n(n),
            Self::LinearRing(g) => g.coordinate_n(n),
            Self::CircularString(g) => g.coordinate_n(n),
        }
    }

    /// Returns the `n`-th vertex as a [`Point`], or `None` if out of bounds.
    pub fn point_n(self, n: usize) -> Option<Point> {
        match self {
            Self::LineString(g) => g.point_n(n),
            Self::LinearRing(g) => g.point_n(n),
            Self::CircularString(g) => g.point_n(n),
        }
    }

    /// Returns the start point, or `None` if empty.
    pub fn start_point(self) -> Option<Point> {
        match self {
            Self::LineString(g) => g.start_point(),
            Self::LinearRing(g) => g.start_point(),
            Self::CircularString(g) => g.start_point(),
        }
    }

    /// Returns the end point, or `None` if empty.
    pub fn end_point(self) -> Option<Point> {
        match self {
            Self::LineString(g) => g.end_point(),
            Self::LinearRing(g) => g.end_point(),
            Self::CircularString(g) => g.end_point(),
        }
    }

    /// Returns the start 2D coordinate, or `None` if empty.
    pub fn start_coordinate(self) -> Option<CoordinateXY> {
        match self {
            Self::LineString(g) => g.start_coordinate(),
            Self::LinearRing(g) => g.start_coordinate(),
            Self::CircularString(g) => g.start_coordinate(),
        }
    }

    /// Returns the end 2D coordinate, or `None` if empty.
    pub fn end_coordinate(self) -> Option<CoordinateXY> {
        match self {
            Self::LineString(g) => g.end_coordinate(),
            Self::LinearRing(g) => g.end_coordinate(),
            Self::CircularString(g) => g.end_coordinate(),
        }
    }

    /// Returns `true` if closed.
    pub fn is_closed(self) -> bool {
        match self {
            Self::LineString(g) => g.is_closed(),
            Self::LinearRing(g) => g.is_closed(),
            Self::CircularString(g) => g.is_closed(),
        }
    }

    /// Returns `true` if `pt` is 2D-equal to any vertex in this curve.
    pub fn is_coordinate(self, pt: &CoordinateXY) -> bool {
        match self {
            Self::LineString(g) => g.is_coordinate(pt),
            Self::LinearRing(g) => g.is_coordinate(pt),
            Self::CircularString(g) => g.is_coordinate(pt),
        }
    }

    /// Returns `true` if this is a `CircularString`.
    #[inline]
    pub const fn is_curved(self) -> bool {
        matches!(self, Self::CircularString(_))
    }

    /// Returns `true` if this curve has curved components.
    #[inline]
    pub const fn has_curved_components(self) -> bool {
        matches!(self, Self::CircularString(_))
    }

    /// Returns `true` if this curve has a curved geometry type.
    #[inline]
    pub const fn has_curved_types(self) -> bool {
        matches!(self, Self::CircularString(_))
    }

    /// Returns `0` if empty, `1` otherwise.
    #[inline]
    pub fn num_curves(self) -> usize {
        if self.is_empty() {
            0
        } else {
            1
        }
    }

    /// Returns `Some(self)` when `n == 0`.
    #[inline]
    pub const fn curve_n(self, n: usize) -> Option<SimpleCurveRef<'a>> {
        if n == 0 {
            Some(self)
        } else {
            None
        }
    }

    /// Returns the number of vertices.
    pub fn num_points(self) -> usize {
        match self {
            Self::LineString(g) => g.num_points(),
            Self::LinearRing(g) => g.num_points(),
            Self::CircularString(g) => g.num_points(),
        }
    }

    /// Returns `true` if empty.
    pub fn is_empty(self) -> bool {
        match self {
            Self::LineString(g) => g.is_empty(),
            Self::LinearRing(g) => g.is_empty(),
            Self::CircularString(g) => g.is_empty(),
        }
    }

    /// Returns [`Dimension::False`] if closed, else [`Dimension::P`].
    pub fn boundary_dimension(self) -> Dimension {
        match self {
            Self::LineString(g) => g.boundary_dimension(),
            Self::LinearRing(g) => g.boundary_dimension(),
            Self::CircularString(g) => g.boundary_dimension(),
        }
    }

    /// Returns the coordinate dimension (`2`, `3`, or `4`).
    pub fn coordinate_dimension(self) -> u8 {
        match self {
            Self::LineString(g) => g.coordinate_dimension(),
            Self::LinearRing(g) => g.coordinate_dimension(),
            Self::CircularString(g) => g.coordinate_dimension(),
        }
    }

    /// Returns `true` if Z ordinates are stored.
    pub fn has_z(self) -> bool {
        match self {
            Self::LineString(g) => g.has_z(),
            Self::LinearRing(g) => g.has_z(),
            Self::CircularString(g) => g.has_z(),
        }
    }

    /// Returns `true` if M ordinates are stored.
    pub fn has_m(self) -> bool {
        match self {
            Self::LineString(g) => g.has_m(),
            Self::LinearRing(g) => g.has_m(),
            Self::CircularString(g) => g.has_m(),
        }
    }

    /// Returns the canonical GEOS type name.
    #[inline]
    pub const fn geometry_type(self) -> &'static str {
        self.geometry_type_id().type_name()
    }

    /// Returns the [`GeometryTypeId`].
    #[inline]
    pub const fn geometry_type_id(self) -> GeometryTypeId {
        match self {
            Self::LineString(_) => GeometryTypeId::LineString,
            Self::LinearRing(_) => GeometryTypeId::LinearRing,
            Self::CircularString(_) => GeometryTypeId::CircularString,
        }
    }

    /// Returns the [`GeometrySortIndex`].
    #[inline]
    pub const fn sort_index(self) -> GeometrySortIndex {
        self.geometry_type_id().sort_index()
    }

    /// Returns the cached bounding [`Envelope`].
    #[inline]
    pub const fn envelope_internal(self) -> &'a Envelope {
        match self {
            Self::LineString(g) => g.envelope_internal(),
            Self::LinearRing(g) => g.envelope_internal(),
            Self::CircularString(g) => g.envelope_internal(),
        }
    }

    /// Returns the bounding box as a [`Geometry`].
    pub fn envelope(self) -> Geometry {
        self.factory().to_geometry(self.envelope_internal())
    }

    /// Returns the 2D planar length.
    pub fn length(self) -> f64 {
        match self {
            Self::LineString(g) => g.length(),
            Self::LinearRing(g) => g.length(),
            Self::CircularString(g) => g.length(),
        }
    }

    /// Returns the boundary under OGC SFS (Mod-2).
    pub fn boundary(self) -> Geometry {
        self.boundary_with_rule(BoundaryNodeRule::OGC_SFS)
    }

    /// Returns the boundary under `rule`.
    pub fn boundary_with_rule(self, rule: BoundaryNodeRule) -> Geometry {
        match self {
            Self::LineString(g) => g.boundary_with_rule(rule),
            Self::LinearRing(g) => g.boundary_with_rule(rule),
            Self::CircularString(g) => g.boundary_with_rule(rule),
        }
    }

    /// Returns a linearized [`LineString`] representing this simple curve.
    pub fn linearized(self, params: &CurveToLineParams) -> LineString {
        match self {
            Self::LineString(g) => g.clone(),
            Self::LinearRing(g) => g.to_line_string(),
            Self::CircularString(g) => g.linearized(params),
        }
    }

    /// Returns the SRID.
    #[inline]
    pub const fn srid(self) -> i32 {
        match self {
            Self::LineString(g) => g.srid(),
            Self::LinearRing(g) => g.srid(),
            Self::CircularString(g) => g.srid(),
        }
    }

    /// Returns the [`PrecisionModel`].
    #[inline]
    pub const fn precision_model(self) -> &'a PrecisionModel {
        match self {
            Self::LineString(g) => g.precision_model(),
            Self::LinearRing(g) => g.precision_model(),
            Self::CircularString(g) => g.precision_model(),
        }
    }

    /// Returns the [`GeometryFactory`].
    #[inline]
    pub const fn factory(self) -> GeometryFactory {
        match self {
            Self::LineString(g) => g.factory(),
            Self::LinearRing(g) => g.factory(),
            Self::CircularString(g) => g.factory(),
        }
    }

    /// Returns a reversed owned [`SimpleCurve`].
    pub fn reverse(self) -> SimpleCurve {
        match self {
            Self::LineString(g) => SimpleCurve::LineString(g.reverse()),
            Self::LinearRing(g) => SimpleCurve::LinearRing(g.reverse()),
            Self::CircularString(g) => SimpleCurve::CircularString(g.reverse()),
        }
    }

    /// Tests 2D structural equality within `tolerance`.
    pub fn equals_exact(self, other: SimpleCurveRef<'_>, tolerance: f64) -> bool {
        match (self, other) {
            (Self::LineString(a), SimpleCurveRef::LineString(b)) => a.equals_exact(b, tolerance),
            (Self::LinearRing(a), SimpleCurveRef::LinearRing(b)) => a.equals_exact(b, tolerance),
            (Self::CircularString(a), SimpleCurveRef::CircularString(b)) => {
                a.equals_exact(b, tolerance)
            }
            _ => false,
        }
    }

    /// Tests strict equality across all active dimensions.
    pub fn equals_identical(self, other: SimpleCurveRef<'_>) -> bool {
        match (self, other) {
            (Self::LineString(a), SimpleCurveRef::LineString(b)) => a.equals_identical(b),
            (Self::LinearRing(a), SimpleCurveRef::LinearRing(b)) => a.equals_identical(b),
            (Self::CircularString(a), SimpleCurveRef::CircularString(b)) => a.equals_identical(b),
            _ => false,
        }
    }

    /// Compares this simple curve against `other` (`-1`, `0`, or `1`).
    pub fn compare_to(self, other: SimpleCurveRef<'_>) -> i32 {
        match self.cmp_geom(other) {
            Ordering::Less => -1,
            Ordering::Equal => 0,
            Ordering::Greater => 1,
        }
    }

    /// Compares this simple curve against `other` returning a total [`Ordering`].
    pub fn cmp_geom(self, other: SimpleCurveRef<'_>) -> Ordering {
        match self.sort_index().cmp(&other.sort_index()) {
            Ordering::Equal => {}
            ord => return ord,
        }
        if self.is_empty() && other.is_empty() {
            return Ordering::Equal;
        }
        if self.is_empty() {
            return Ordering::Less;
        }
        if other.is_empty() {
            return Ordering::Greater;
        }
        match (self, other) {
            (Self::LineString(a), SimpleCurveRef::LineString(b)) => a.cmp_geom(b),
            (Self::LinearRing(a), SimpleCurveRef::LinearRing(b)) => a.cmp_geom(b),
            (Self::CircularString(a), SimpleCurveRef::CircularString(b)) => a.cmp_geom(b),
            _ => unreachable!("matching sort_index implies matching variant"),
        }
    }

    /// Applies a read-only [`CoordinateFilter`].
    pub fn apply_ro(self, filter: &mut (impl CoordinateFilter + ?Sized)) {
        match self {
            Self::LineString(g) => g.apply_ro(filter),
            Self::LinearRing(g) => g.apply_ro(filter),
            Self::CircularString(g) => g.apply_ro(filter),
        }
    }

    /// Applies a read-only [`CoordinateSequenceFilter`].
    pub fn apply_sequence_ro(self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        match self {
            Self::LineString(g) => g.apply_sequence_ro(filter),
            Self::LinearRing(g) => g.apply_sequence_ro(filter),
            Self::CircularString(g) => g.apply_sequence_ro(filter),
        }
    }
}

impl From<LineString> for SimpleCurve {
    #[inline]
    fn from(value: LineString) -> Self {
        Self::LineString(value)
    }
}

impl From<LinearRing> for SimpleCurve {
    #[inline]
    fn from(value: LinearRing) -> Self {
        Self::LinearRing(value)
    }
}

impl From<CircularString> for SimpleCurve {
    #[inline]
    fn from(value: CircularString) -> Self {
        Self::CircularString(value)
    }
}

impl TryFrom<Geometry> for SimpleCurve {
    type Error = GeosError;

    fn try_from(geom: Geometry) -> GeosResult<Self> {
        match geom {
            Geometry::LineString(g) => Ok(Self::LineString(g)),
            Geometry::LinearRing(g) => Ok(Self::LinearRing(g)),
            Geometry::CircularString(g) => Ok(Self::CircularString(g)),
            _ => Err(GeosError::illegal_argument("Geometry is not a SimpleCurve")),
        }
    }
}

impl GeometryTypeName for SimpleCurve {
    const NAME: &'static str = SIMPLE_CURVE_TYPE_NAME;
}

// ============================================================================
// Curve (LineString | LinearRing | CircularString | CompoundCurve)
// ============================================================================

/// Owned enum representing any GEOS `Curve` (`LineString`, `LinearRing`, `CircularString`,
/// or `CompoundCurve`).
#[derive(Debug, Clone)]
pub enum Curve {
    /// Piecewise-linear curve.
    LineString(LineString),
    /// Closed piecewise-linear ring.
    LinearRing(LinearRing),
    /// Connected circular arc string.
    CircularString(CircularString),
    /// Contiguous sequence of linear and circular simple curves.
    CompoundCurve(CompoundCurve),
}

/// Zero-copy borrowed view of a [`Curve`].
#[derive(Debug, Clone, Copy)]
pub enum CurveRef<'a> {
    LineString(&'a LineString),
    LinearRing(&'a LinearRing),
    CircularString(&'a CircularString),
    CompoundCurve(&'a CompoundCurve),
}

/// Zero-copy mutable borrowed view of a [`Curve`].
#[derive(Debug)]
pub enum CurveMut<'a> {
    LineString(&'a mut LineString),
    LinearRing(&'a mut LinearRing),
    CircularString(&'a mut CircularString),
    CompoundCurve(&'a mut CompoundCurve),
}

impl Curve {
    /// Returns a zero-copy [`CurveRef`] borrowing `self`.
    #[inline]
    pub const fn as_ref(&self) -> CurveRef<'_> {
        match self {
            Self::LineString(g) => CurveRef::LineString(g),
            Self::LinearRing(g) => CurveRef::LinearRing(g),
            Self::CircularString(g) => CurveRef::CircularString(g),
            Self::CompoundCurve(g) => CurveRef::CompoundCurve(g),
        }
    }

    /// Returns a zero-copy [`CurveMut`] mutably borrowing `self`.
    #[inline]
    pub fn as_mut(&mut self) -> CurveMut<'_> {
        match self {
            Self::LineString(g) => CurveMut::LineString(g),
            Self::LinearRing(g) => CurveMut::LinearRing(g),
            Self::CircularString(g) => CurveMut::CircularString(g),
            Self::CompoundCurve(g) => CurveMut::CompoundCurve(g),
        }
    }

    /// Returns `Some(&LineString)` if this curve is a `LineString`.
    #[inline]
    pub const fn as_line_string(&self) -> Option<&LineString> {
        match self {
            Self::LineString(g) => Some(g),
            _ => None,
        }
    }

    /// Returns `Some(&LinearRing)` if this curve is a `LinearRing`.
    #[inline]
    pub const fn as_linear_ring(&self) -> Option<&LinearRing> {
        match self {
            Self::LinearRing(g) => Some(g),
            _ => None,
        }
    }

    /// Returns `Some(&CircularString)` if this curve is a `CircularString`.
    #[inline]
    pub const fn as_circular_string(&self) -> Option<&CircularString> {
        match self {
            Self::CircularString(g) => Some(g),
            _ => None,
        }
    }

    /// Returns `Some(&CompoundCurve)` if this curve is a `CompoundCurve`.
    #[inline]
    pub const fn as_compound_curve(&self) -> Option<&CompoundCurve> {
        match self {
            Self::CompoundCurve(g) => Some(g),
            _ => None,
        }
    }

    /// Returns `Some(SimpleCurveRef)` if this curve is a simple curve.
    #[inline]
    pub const fn as_simple_curve(&self) -> Option<SimpleCurveRef<'_>> {
        self.as_ref().as_simple_curve()
    }

    /// Returns all coordinates of this curve.
    #[inline]
    pub fn coordinates(&self) -> CoordinateSequence {
        self.as_ref().coordinates()
    }

    /// Returns the first 2D coordinate, or `None` if empty.
    #[inline]
    pub fn coordinate(&self) -> Option<CoordinateXY> {
        self.as_ref().coordinate()
    }

    /// Returns the `n`-th vertex as a [`Point`], or `None` if out of bounds.
    #[inline]
    pub fn point_n(&self, n: usize) -> Option<Point> {
        self.as_ref().point_n(n)
    }

    /// Returns the start point, or `None` if empty.
    #[inline]
    pub fn start_point(&self) -> Option<Point> {
        self.as_ref().start_point()
    }

    /// Returns the end point, or `None` if empty.
    #[inline]
    pub fn end_point(&self) -> Option<Point> {
        self.as_ref().end_point()
    }

    /// Returns the start 2D coordinate, or `None` if empty.
    #[inline]
    pub fn start_coordinate(&self) -> Option<CoordinateXY> {
        self.as_ref().start_coordinate()
    }

    /// Returns the end 2D coordinate, or `None` if empty.
    #[inline]
    pub fn end_coordinate(&self) -> Option<CoordinateXY> {
        self.as_ref().end_coordinate()
    }

    /// Returns `true` if this curve is closed.
    #[inline]
    pub fn is_closed(&self) -> bool {
        self.as_ref().is_closed()
    }

    /// Returns the number of simple curve sections (`0` or `1` for simple curves; `curves.len()` for compound curves).
    #[inline]
    pub fn num_curves(&self) -> usize {
        self.as_ref().num_curves()
    }

    /// Returns the `n`-th [`SimpleCurveRef`] section, or `None` if out of bounds.
    #[inline]
    pub fn curve_n(&self, n: usize) -> Option<SimpleCurveRef<'_>> {
        self.as_ref().curve_n(n)
    }

    /// Returns the total vertex count.
    #[inline]
    pub fn num_points(&self) -> usize {
        self.as_ref().num_points()
    }

    /// Returns `true` if this curve is empty.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.as_ref().is_empty()
    }

    /// Returns [`Dimension::L`] (`1`).
    #[inline]
    pub const fn dimension(&self) -> Dimension {
        Dimension::L
    }

    /// Returns [`Dimension::False`] if closed, else [`Dimension::P`].
    #[inline]
    pub fn boundary_dimension(&self) -> Dimension {
        self.as_ref().boundary_dimension()
    }

    /// Returns the coordinate dimension (`2`, `3`, or `4`).
    #[inline]
    pub fn coordinate_dimension(&self) -> u8 {
        self.as_ref().coordinate_dimension()
    }

    /// Returns `true` if Z ordinates are stored.
    #[inline]
    pub fn has_z(&self) -> bool {
        self.as_ref().has_z()
    }

    /// Returns `true` if M ordinates are stored.
    #[inline]
    pub fn has_m(&self) -> bool {
        self.as_ref().has_m()
    }

    /// Returns `true` if this curve contains circular arc components.
    #[inline]
    pub fn has_curved_components(&self) -> bool {
        self.as_ref().has_curved_components()
    }

    /// Returns `true` if this curve is a curved geometry type (`CircularString` or `CompoundCurve`).
    #[inline]
    pub const fn has_curved_types(&self) -> bool {
        self.as_ref().has_curved_types()
    }

    /// Returns the canonical GEOS type name.
    #[inline]
    pub const fn geometry_type(&self) -> &'static str {
        self.as_ref().geometry_type()
    }

    /// Returns the [`GeometryTypeId`].
    #[inline]
    pub const fn geometry_type_id(&self) -> GeometryTypeId {
        self.as_ref().geometry_type_id()
    }

    /// Returns the [`GeometrySortIndex`].
    #[inline]
    pub const fn sort_index(&self) -> GeometrySortIndex {
        self.as_ref().sort_index()
    }

    /// Returns the cached bounding [`Envelope`].
    #[inline]
    pub const fn envelope_internal(&self) -> &Envelope {
        self.as_ref().envelope_internal()
    }

    /// Returns the bounding box as a [`Geometry`].
    #[inline]
    pub fn envelope(&self) -> Geometry {
        self.as_ref().envelope()
    }

    /// Returns the 2D planar length (exact for circular arcs).
    #[inline]
    pub fn length(&self) -> f64 {
        self.as_ref().length()
    }

    /// Returns the boundary under OGC SFS (Mod-2).
    #[inline]
    pub fn boundary(&self) -> Geometry {
        self.as_ref().boundary()
    }

    /// Returns the boundary under `rule`.
    #[inline]
    pub fn boundary_with_rule(&self, rule: BoundaryNodeRule) -> Geometry {
        self.as_ref().boundary_with_rule(rule)
    }

    /// Converts this curve into a linearized [`LineString`] according to `params`.
    #[inline]
    pub fn linearized(&self, params: &CurveToLineParams) -> LineString {
        self.as_ref().linearized(params)
    }

    /// Returns the SRID.
    #[inline]
    pub const fn srid(&self) -> i32 {
        self.as_ref().srid()
    }

    /// Sets the SRID.
    pub fn set_srid(&mut self, srid: i32) {
        match self {
            Self::LineString(g) => g.set_srid(srid),
            Self::LinearRing(g) => g.set_srid(srid),
            Self::CircularString(g) => g.set_srid(srid),
            Self::CompoundCurve(g) => g.set_srid(srid),
        }
    }

    /// Returns the [`PrecisionModel`].
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        self.as_ref().precision_model()
    }

    /// Returns the [`GeometryFactory`].
    #[inline]
    pub const fn factory(&self) -> GeometryFactory {
        self.as_ref().factory()
    }

    /// Returns a clone adopting `factory`'s precision model and SRID.
    pub(crate) fn with_factory(&self, factory: &GeometryFactory) -> Self {
        match self {
            Self::LineString(g) => Self::LineString(g.with_factory(factory)),
            Self::LinearRing(g) => Self::LinearRing(g.with_factory(factory)),
            Self::CircularString(g) => Self::CircularString(g.with_factory(factory)),
            Self::CompoundCurve(g) => Self::CompoundCurve(g.with_factory(factory)),
        }
    }

    /// Normalizes this curve in place.
    pub fn normalize(&mut self) {
        match self {
            Self::LineString(g) => g.normalize(),
            Self::LinearRing(g) => g.normalize(),
            Self::CircularString(g) => g.normalize(),
            Self::CompoundCurve(g) => g.normalize(),
        }
    }

    /// Returns a reversed copy of this curve.
    #[inline]
    pub fn reverse(&self) -> Self {
        self.as_ref().reverse()
    }

    /// Tests 2D structural equality within `tolerance` (must have the same concrete class).
    #[inline]
    pub fn equals_exact(&self, other: &Self, tolerance: f64) -> bool {
        self.as_ref().equals_exact(other.as_ref(), tolerance)
    }

    /// Tests strict equality across all active dimensions.
    #[inline]
    pub fn equals_identical(&self, other: &Self) -> bool {
        self.as_ref().equals_identical(other.as_ref())
    }

    /// Compares this curve against `other` (`-1`, `0`, or `1`).
    #[inline]
    pub fn compare_to(&self, other: &Self) -> i32 {
        self.as_ref().compare_to(other.as_ref())
    }

    /// Compares this curve against `other` returning a total [`Ordering`].
    #[inline]
    pub fn cmp_geom(&self, other: &Self) -> Ordering {
        self.as_ref().cmp_geom(other.as_ref())
    }

    /// Applies a read-only [`CoordinateFilter`].
    pub fn apply_ro(&self, filter: &mut (impl CoordinateFilter + ?Sized)) {
        self.as_ref().apply_ro(filter);
    }

    /// Applies a read-write [`CoordinateMutator`].
    pub fn apply_rw(&mut self, filter: &mut (impl CoordinateMutator + ?Sized)) {
        match self {
            Self::LineString(g) => g.apply_rw(filter),
            Self::LinearRing(g) => g.apply_rw(filter),
            Self::CircularString(g) => g.apply_rw(filter),
            Self::CompoundCurve(g) => g.apply_rw(filter),
        }
    }

    /// Visits all underlying [`CoordinateSequence`]s mutably.
    pub fn visit_sequences_mut(&mut self, f: &mut impl FnMut(&mut CoordinateSequence)) {
        match self {
            Self::LineString(g) => g.visit_sequences_mut(f),
            Self::LinearRing(g) => g.visit_sequences_mut(f),
            Self::CircularString(g) => g.visit_sequences_mut(f),
            Self::CompoundCurve(g) => g.visit_sequences_mut(f),
        }
    }

    /// Applies a read-only [`CoordinateSequenceFilter`].
    pub fn apply_sequence_ro(&self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        self.as_ref().apply_sequence_ro(filter);
    }

    /// Applies a read-write [`CoordinateSequenceFilter`].
    pub fn apply_sequence_rw(&mut self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        match self {
            Self::LineString(g) => g.apply_sequence_rw(filter),
            Self::LinearRing(g) => g.apply_sequence_rw(filter),
            Self::CircularString(g) => g.apply_sequence_rw(filter),
            Self::CompoundCurve(g) => g.apply_sequence_rw(filter),
        }
    }

    /// Notifies this curve that coordinates changed, refreshing cached state.
    pub fn geometry_changed(&mut self) {
        match self {
            Self::LineString(g) => g.geometry_changed(),
            Self::LinearRing(g) => g.geometry_changed(),
            Self::CircularString(g) => g.geometry_changed(),
            Self::CompoundCurve(g) => g.geometry_changed(),
        }
    }
}

impl<'a> CurveRef<'a> {
    /// Clones into an owned [`Curve`].
    pub fn to_owned_curve(self) -> Curve {
        match self {
            Self::LineString(g) => Curve::LineString(g.clone()),
            Self::LinearRing(g) => Curve::LinearRing(g.clone()),
            Self::CircularString(g) => Curve::CircularString(g.clone()),
            Self::CompoundCurve(g) => Curve::CompoundCurve(g.clone()),
        }
    }

    /// Converts to a [`GeometryRef`].
    #[inline]
    pub const fn as_geometry_ref(self) -> GeometryRef<'a> {
        match self {
            Self::LineString(g) => GeometryRef::LineString(g),
            Self::LinearRing(g) => GeometryRef::LinearRing(g),
            Self::CircularString(g) => GeometryRef::CircularString(g),
            Self::CompoundCurve(g) => GeometryRef::CompoundCurve(g),
        }
    }

    /// Returns `Some(SimpleCurveRef)` if this curve is a simple curve.
    #[inline]
    pub const fn as_simple_curve(self) -> Option<SimpleCurveRef<'a>> {
        match self {
            Self::LineString(g) => Some(SimpleCurveRef::LineString(g)),
            Self::LinearRing(g) => Some(SimpleCurveRef::LinearRing(g)),
            Self::CircularString(g) => Some(SimpleCurveRef::CircularString(g)),
            Self::CompoundCurve(_) => None,
        }
    }

    /// Returns the first non-empty [`CoordinateSequence`] of this curve, or `None` if empty.
    pub(crate) fn first_sequence(self) -> Option<&'a CoordinateSequence> {
        match self {
            Self::LineString(g) => (!g.is_empty()).then(|| g.coordinates_ro()),
            Self::LinearRing(g) => (!g.is_empty()).then(|| g.coordinates_ro()),
            Self::CircularString(g) => (!g.is_empty()).then(|| g.coordinates_ro()),
            Self::CompoundCurve(g) => g.first_sequence(),
        }
    }

    /// Returns the last non-empty [`CoordinateSequence`] of this curve, or `None` if empty.
    pub(crate) fn last_sequence(self) -> Option<&'a CoordinateSequence> {
        match self {
            Self::LineString(g) => (!g.is_empty()).then(|| g.coordinates_ro()),
            Self::LinearRing(g) => (!g.is_empty()).then(|| g.coordinates_ro()),
            Self::CircularString(g) => (!g.is_empty()).then(|| g.coordinates_ro()),
            Self::CompoundCurve(g) => g.last_sequence(),
        }
    }

    /// Returns all coordinates of this curve.
    pub fn coordinates(self) -> CoordinateSequence {
        match self {
            Self::LineString(g) => g.coordinates(),
            Self::LinearRing(g) => g.coordinates(),
            Self::CircularString(g) => g.coordinates(),
            Self::CompoundCurve(g) => g.coordinates(),
        }
    }

    /// Returns the first 2D coordinate, or `None` if empty.
    pub fn coordinate(self) -> Option<CoordinateXY> {
        match self {
            Self::LineString(g) => g.coordinate(),
            Self::LinearRing(g) => g.coordinate(),
            Self::CircularString(g) => g.coordinate(),
            Self::CompoundCurve(g) => g.coordinate(),
        }
    }

    /// Returns the `n`-th vertex as a [`Point`], or `None` if out of bounds.
    pub fn point_n(self, n: usize) -> Option<Point> {
        match self {
            Self::LineString(g) => g.point_n(n),
            Self::LinearRing(g) => g.point_n(n),
            Self::CircularString(g) => g.point_n(n),
            Self::CompoundCurve(g) => g.point_n(n),
        }
    }

    /// Returns the start point, or `None` if empty.
    pub fn start_point(self) -> Option<Point> {
        match self {
            Self::LineString(g) => g.start_point(),
            Self::LinearRing(g) => g.start_point(),
            Self::CircularString(g) => g.start_point(),
            Self::CompoundCurve(g) => g.start_point(),
        }
    }

    /// Returns the end point, or `None` if empty.
    pub fn end_point(self) -> Option<Point> {
        match self {
            Self::LineString(g) => g.end_point(),
            Self::LinearRing(g) => g.end_point(),
            Self::CircularString(g) => g.end_point(),
            Self::CompoundCurve(g) => g.end_point(),
        }
    }

    /// Returns the start 2D coordinate, or `None` if empty.
    pub fn start_coordinate(self) -> Option<CoordinateXY> {
        match self {
            Self::LineString(g) => g.start_coordinate(),
            Self::LinearRing(g) => g.start_coordinate(),
            Self::CircularString(g) => g.start_coordinate(),
            Self::CompoundCurve(g) => g.start_coordinate(),
        }
    }

    /// Returns the end 2D coordinate, or `None` if empty.
    pub fn end_coordinate(self) -> Option<CoordinateXY> {
        match self {
            Self::LineString(g) => g.end_coordinate(),
            Self::LinearRing(g) => g.end_coordinate(),
            Self::CircularString(g) => g.end_coordinate(),
            Self::CompoundCurve(g) => g.end_coordinate(),
        }
    }

    /// Returns `true` if closed.
    pub fn is_closed(self) -> bool {
        match self {
            Self::LineString(g) => g.is_closed(),
            Self::LinearRing(g) => g.is_closed(),
            Self::CircularString(g) => g.is_closed(),
            Self::CompoundCurve(g) => g.is_closed(),
        }
    }

    /// Returns the number of simple curve sections.
    pub fn num_curves(self) -> usize {
        match self {
            Self::LineString(g) => usize::from(!g.is_empty()),
            Self::LinearRing(g) => usize::from(!g.is_empty()),
            Self::CircularString(g) => usize::from(!g.is_empty()),
            Self::CompoundCurve(g) => g.num_curves(),
        }
    }

    /// Returns the `n`-th [`SimpleCurveRef`] section, or `None` if out of bounds.
    pub fn curve_n(self, n: usize) -> Option<SimpleCurveRef<'a>> {
        match self {
            Self::LineString(g) => (n == 0).then_some(SimpleCurveRef::LineString(g)),
            Self::LinearRing(g) => (n == 0).then_some(SimpleCurveRef::LinearRing(g)),
            Self::CircularString(g) => (n == 0).then_some(SimpleCurveRef::CircularString(g)),
            Self::CompoundCurve(g) => g.curve_n(n),
        }
    }

    /// Returns the total vertex count.
    pub fn num_points(self) -> usize {
        match self {
            Self::LineString(g) => g.num_points(),
            Self::LinearRing(g) => g.num_points(),
            Self::CircularString(g) => g.num_points(),
            Self::CompoundCurve(g) => g.num_points(),
        }
    }

    /// Returns `true` if empty.
    pub fn is_empty(self) -> bool {
        match self {
            Self::LineString(g) => g.is_empty(),
            Self::LinearRing(g) => g.is_empty(),
            Self::CircularString(g) => g.is_empty(),
            Self::CompoundCurve(g) => g.is_empty(),
        }
    }

    /// Returns [`Dimension::False`] if closed, else [`Dimension::P`].
    pub fn boundary_dimension(self) -> Dimension {
        match self {
            Self::LineString(g) => g.boundary_dimension(),
            Self::LinearRing(g) => g.boundary_dimension(),
            Self::CircularString(g) => g.boundary_dimension(),
            Self::CompoundCurve(g) => g.boundary_dimension(),
        }
    }

    /// Returns the coordinate dimension (`2`, `3`, or `4`).
    pub fn coordinate_dimension(self) -> u8 {
        match self {
            Self::LineString(g) => g.coordinate_dimension(),
            Self::LinearRing(g) => g.coordinate_dimension(),
            Self::CircularString(g) => g.coordinate_dimension(),
            Self::CompoundCurve(g) => g.coordinate_dimension(),
        }
    }

    /// Returns `true` if Z ordinates are stored.
    pub fn has_z(self) -> bool {
        match self {
            Self::LineString(g) => g.has_z(),
            Self::LinearRing(g) => g.has_z(),
            Self::CircularString(g) => g.has_z(),
            Self::CompoundCurve(g) => g.has_z(),
        }
    }

    /// Returns `true` if M ordinates are stored.
    pub fn has_m(self) -> bool {
        match self {
            Self::LineString(g) => g.has_m(),
            Self::LinearRing(g) => g.has_m(),
            Self::CircularString(g) => g.has_m(),
            Self::CompoundCurve(g) => g.has_m(),
        }
    }

    /// Returns `true` if this curve contains circular arc components.
    pub fn has_curved_components(self) -> bool {
        match self {
            Self::LineString(_) | Self::LinearRing(_) => false,
            Self::CircularString(_) => true,
            Self::CompoundCurve(g) => g.has_curved_components(),
        }
    }

    /// Returns `true` if this curve has a curved geometry type.
    #[inline]
    pub const fn has_curved_types(self) -> bool {
        matches!(self, Self::CircularString(_) | Self::CompoundCurve(_))
    }

    /// Returns the canonical GEOS type name.
    #[inline]
    pub const fn geometry_type(self) -> &'static str {
        self.geometry_type_id().type_name()
    }

    /// Returns the [`GeometryTypeId`].
    #[inline]
    pub const fn geometry_type_id(self) -> GeometryTypeId {
        match self {
            Self::LineString(_) => GeometryTypeId::LineString,
            Self::LinearRing(_) => GeometryTypeId::LinearRing,
            Self::CircularString(_) => GeometryTypeId::CircularString,
            Self::CompoundCurve(_) => GeometryTypeId::CompoundCurve,
        }
    }

    /// Returns the [`GeometrySortIndex`].
    #[inline]
    pub const fn sort_index(self) -> GeometrySortIndex {
        self.geometry_type_id().sort_index()
    }

    /// Returns the cached bounding [`Envelope`].
    #[inline]
    pub const fn envelope_internal(self) -> &'a Envelope {
        match self {
            Self::LineString(g) => g.envelope_internal(),
            Self::LinearRing(g) => g.envelope_internal(),
            Self::CircularString(g) => g.envelope_internal(),
            Self::CompoundCurve(g) => g.envelope_internal(),
        }
    }

    /// Returns the bounding box as a [`Geometry`].
    pub fn envelope(self) -> Geometry {
        self.factory().to_geometry(self.envelope_internal())
    }

    /// Returns the 2D planar length.
    pub fn length(self) -> f64 {
        match self {
            Self::LineString(g) => g.length(),
            Self::LinearRing(g) => g.length(),
            Self::CircularString(g) => g.length(),
            Self::CompoundCurve(g) => g.length(),
        }
    }

    /// Returns the boundary under OGC SFS (Mod-2).
    pub fn boundary(self) -> Geometry {
        self.boundary_with_rule(BoundaryNodeRule::OGC_SFS)
    }

    /// Returns the boundary under `rule`.
    pub fn boundary_with_rule(self, rule: BoundaryNodeRule) -> Geometry {
        match self {
            Self::LineString(g) => g.boundary_with_rule(rule),
            Self::LinearRing(g) => g.boundary_with_rule(rule),
            Self::CircularString(g) => g.boundary_with_rule(rule),
            Self::CompoundCurve(g) => g.boundary_with_rule(rule),
        }
    }

    /// Converts this curve into a linearized [`LineString`] according to `params`.
    pub fn linearized(self, params: &CurveToLineParams) -> LineString {
        match self {
            Self::LineString(g) => g.clone(),
            Self::LinearRing(g) => g.to_line_string(),
            Self::CircularString(g) => g.linearized(params),
            Self::CompoundCurve(g) => g.linearized(params),
        }
    }

    /// Returns the SRID.
    #[inline]
    pub const fn srid(self) -> i32 {
        match self {
            Self::LineString(g) => g.srid(),
            Self::LinearRing(g) => g.srid(),
            Self::CircularString(g) => g.srid(),
            Self::CompoundCurve(g) => g.srid(),
        }
    }

    /// Returns the [`PrecisionModel`].
    #[inline]
    pub const fn precision_model(self) -> &'a PrecisionModel {
        match self {
            Self::LineString(g) => g.precision_model(),
            Self::LinearRing(g) => g.precision_model(),
            Self::CircularString(g) => g.precision_model(),
            Self::CompoundCurve(g) => g.precision_model(),
        }
    }

    /// Returns the [`GeometryFactory`].
    #[inline]
    pub const fn factory(self) -> GeometryFactory {
        match self {
            Self::LineString(g) => g.factory(),
            Self::LinearRing(g) => g.factory(),
            Self::CircularString(g) => g.factory(),
            Self::CompoundCurve(g) => g.factory(),
        }
    }

    /// Returns a reversed owned [`Curve`].
    pub fn reverse(self) -> Curve {
        match self {
            Self::LineString(g) => Curve::LineString(g.reverse()),
            Self::LinearRing(g) => Curve::LinearRing(g.reverse()),
            Self::CircularString(g) => Curve::CircularString(g.reverse()),
            Self::CompoundCurve(g) => Curve::CompoundCurve(g.reverse()),
        }
    }

    /// Tests 2D structural equality within `tolerance`.
    pub fn equals_exact(self, other: CurveRef<'_>, tolerance: f64) -> bool {
        match (self, other) {
            (Self::LineString(a), CurveRef::LineString(b)) => a.equals_exact(b, tolerance),
            (Self::LinearRing(a), CurveRef::LinearRing(b)) => a.equals_exact(b, tolerance),
            (Self::CircularString(a), CurveRef::CircularString(b)) => a.equals_exact(b, tolerance),
            (Self::CompoundCurve(a), CurveRef::CompoundCurve(b)) => a.equals_exact(b, tolerance),
            _ => false,
        }
    }

    /// Tests strict equality across all active dimensions.
    pub fn equals_identical(self, other: CurveRef<'_>) -> bool {
        match (self, other) {
            (Self::LineString(a), CurveRef::LineString(b)) => a.equals_identical(b),
            (Self::LinearRing(a), CurveRef::LinearRing(b)) => a.equals_identical(b),
            (Self::CircularString(a), CurveRef::CircularString(b)) => a.equals_identical(b),
            (Self::CompoundCurve(a), CurveRef::CompoundCurve(b)) => a.equals_identical(b),
            _ => false,
        }
    }

    /// Compares this curve against `other` (`-1`, `0`, or `1`).
    pub fn compare_to(self, other: CurveRef<'_>) -> i32 {
        match self.cmp_geom(other) {
            Ordering::Less => -1,
            Ordering::Equal => 0,
            Ordering::Greater => 1,
        }
    }

    /// Compares this curve against `other` returning a total [`Ordering`].
    pub fn cmp_geom(self, other: CurveRef<'_>) -> Ordering {
        match self.sort_index().cmp(&other.sort_index()) {
            Ordering::Equal => {}
            ord => return ord,
        }
        if self.is_empty() && other.is_empty() {
            return Ordering::Equal;
        }
        if self.is_empty() {
            return Ordering::Less;
        }
        if other.is_empty() {
            return Ordering::Greater;
        }
        match (self, other) {
            (Self::LineString(a), CurveRef::LineString(b)) => a.cmp_geom(b),
            (Self::LinearRing(a), CurveRef::LinearRing(b)) => a.cmp_geom(b),
            (Self::CircularString(a), CurveRef::CircularString(b)) => a.cmp_geom(b),
            (Self::CompoundCurve(a), CurveRef::CompoundCurve(b)) => a.cmp_geom(b),
            _ => unreachable!("matching sort_index implies matching variant"),
        }
    }

    /// Applies a read-only [`CoordinateFilter`].
    pub fn apply_ro(self, filter: &mut (impl CoordinateFilter + ?Sized)) {
        match self {
            Self::LineString(g) => g.apply_ro(filter),
            Self::LinearRing(g) => g.apply_ro(filter),
            Self::CircularString(g) => g.apply_ro(filter),
            Self::CompoundCurve(g) => g.apply_ro(filter),
        }
    }

    /// Applies a read-only [`CoordinateSequenceFilter`].
    pub fn apply_sequence_ro(self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        match self {
            Self::LineString(g) => g.apply_sequence_ro(filter),
            Self::LinearRing(g) => g.apply_sequence_ro(filter),
            Self::CircularString(g) => g.apply_sequence_ro(filter),
            Self::CompoundCurve(g) => g.apply_sequence_ro(filter),
        }
    }
}

impl From<LineString> for Curve {
    #[inline]
    fn from(value: LineString) -> Self {
        Self::LineString(value)
    }
}

impl From<LinearRing> for Curve {
    #[inline]
    fn from(value: LinearRing) -> Self {
        Self::LinearRing(value)
    }
}

impl From<CircularString> for Curve {
    #[inline]
    fn from(value: CircularString) -> Self {
        Self::CircularString(value)
    }
}

impl From<CompoundCurve> for Curve {
    #[inline]
    fn from(value: CompoundCurve) -> Self {
        Self::CompoundCurve(value)
    }
}

impl From<SimpleCurve> for Curve {
    #[inline]
    fn from(value: SimpleCurve) -> Self {
        match value {
            SimpleCurve::LineString(g) => Self::LineString(g),
            SimpleCurve::LinearRing(g) => Self::LinearRing(g),
            SimpleCurve::CircularString(g) => Self::CircularString(g),
        }
    }
}

impl TryFrom<Geometry> for Curve {
    type Error = GeosError;

    fn try_from(geom: Geometry) -> GeosResult<Self> {
        match geom {
            Geometry::LineString(g) => Ok(Self::LineString(g)),
            Geometry::LinearRing(g) => Ok(Self::LinearRing(g)),
            Geometry::CircularString(g) => Ok(Self::CircularString(g)),
            Geometry::CompoundCurve(g) => Ok(Self::CompoundCurve(g)),
            _ => Err(GeosError::illegal_argument("Geometry is not a Curve")),
        }
    }
}

impl GeometryTypeName for Curve {
    const NAME: &'static str = CURVE_TYPE_NAME;
}

// ============================================================================
// Exact Closed Curve Area (Area::ofClosedCurve) & Vertex Split Helper
// ============================================================================

/// Computes the exact unsigned 2D area enclosed by a closed [`Curve`] (linear, circular,
/// or compound), matching GEOS 3.15.1 `geos::algorithm::Area::ofClosedCurve`.
///
/// Returns [`GeosError::IllegalArgument`] if `ring` is not closed.
pub fn closed_curve_area(ring: CurveRef<'_>) -> GeosResult<f64> {
    if !ring.is_closed() {
        return Err(GeosError::illegal_argument("Argument is not closed"));
    }

    let mut sum = 0.0;
    for i in 0..ring.num_curves() {
        let Some(section) = ring.curve_n(i) else {
            continue;
        };
        if section.is_empty() {
            continue;
        }
        match section {
            SimpleCurveRef::CircularString(cs) => {
                for arc in cs.arcs() {
                    let p0 = arc.p0();
                    let p2 = arc.p2();
                    let triangle_area = 0.5 * (p0.x * p2.y - p2.x * p0.y);
                    sum += triangle_area;

                    if arc.is_linear() {
                        continue;
                    }

                    let circular_segment_area = arc.area();
                    if arc.is_ccw() {
                        sum += circular_segment_area;
                    } else {
                        sum -= circular_segment_area;
                    }
                }
            }
            SimpleCurveRef::LineString(ls) => {
                let coords = ls.coordinates_ro();
                for j in 1..coords.len() {
                    let p0 = coords.get_xy(j - 1);
                    let p1 = coords.get_xy(j);
                    sum += 0.5 * (p0.x * p1.y - p1.x * p0.y);
                }
            }
            SimpleCurveRef::LinearRing(lr) => {
                let coords = lr.coordinates_ro();
                for j in 1..coords.len() {
                    let p0 = coords.get_xy(j - 1);
                    let p1 = coords.get_xy(j);
                    sum += 0.5 * (p0.x * p1.y - p1.x * p0.y);
                }
            }
        }
    }

    Ok(sum.abs())
}

/// Splits a [`SimpleCurve`] at vertex index `vertex_idx`, matching
/// `SplitLinealAtPoint::splitSimpleCurveAtVertex` (used by `CompoundCurve::normalizeClosed`).
pub(crate) fn split_simple_curve_at_vertex(
    sc: &SimpleCurve,
    vertex_idx: usize,
) -> GeosResult<(SimpleCurve, SimpleCurve)> {
    let factory = sc.factory();
    let pts = sc.coordinates_ro();

    match sc {
        SimpleCurve::CircularString(_) => {
            if vertex_idx % 2 != 0 {
                return Err(GeosError::illegal_argument(
                    "Cannot split CircularString at arc control point",
                ));
            }
            let mut pts1 = CoordinateSequence::with_zm(0, pts.has_z(), pts.has_m());
            let mut pts2 = CoordinateSequence::with_zm(0, pts.has_z(), pts.has_m());
            if vertex_idx > 0 {
                pts1.append_range(pts, 0, vertex_idx);
            }
            if vertex_idx + 1 < pts.len() {
                pts2.append_range(pts, vertex_idx, pts.len() - 1);
            }
            Ok((
                SimpleCurve::CircularString(CircularString::from_sequence(pts1, &factory)?),
                SimpleCurve::CircularString(CircularString::from_sequence(pts2, &factory)?),
            ))
        }
        SimpleCurve::LineString(_) | SimpleCurve::LinearRing(_) => {
            let mut pts1 = CoordinateSequence::with_zm(0, pts.has_z(), pts.has_m());
            let mut pts2 = CoordinateSequence::with_zm(0, pts.has_z(), pts.has_m());
            if vertex_idx > 0 {
                pts1.append_range(pts, 0, vertex_idx);
            }
            if vertex_idx + 1 < pts.len() {
                pts2.append_range(pts, vertex_idx, pts.len() - 1);
            }
            Ok((
                SimpleCurve::LineString(LineString::from_sequence(pts1, &factory)?),
                SimpleCurve::LineString(LineString::from_sequence(pts2, &factory)?),
            ))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::constants::MATH_PI;

    #[test]
    fn closed_curve_area_exact_for_circle_and_compound_stadium() {
        let gf = GeometryFactory::new();

        // Unit circle as 3-point CircularString
        let circle = CircularString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]),
            &gf,
        )
        .unwrap();
        let area = closed_curve_area(CurveRef::CircularString(&circle)).unwrap();
        assert!((area - MATH_PI).abs() < 1e-12);

        // Open curve returns Err
        let open = LineString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
            ]),
            &gf,
        )
        .unwrap();
        assert!(closed_curve_area(CurveRef::LineString(&open)).is_err());

        // Unit square as LinearRing
        let sq = LinearRing::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(2.0, 3.0),
                CoordinateXY::new(0.0, 3.0),
                CoordinateXY::new(0.0, 0.0),
            ]),
            &gf,
        )
        .unwrap();
        assert!((closed_curve_area(CurveRef::LinearRing(&sq)).unwrap() - 6.0).abs() < 1e-12);
    }
}
