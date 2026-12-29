//! Abstract 2-dimensional surface hierarchy (`Surface`, `SurfaceRef`, `SurfaceMut`, and
//! generic [`SurfaceImpl`]) matching GEOS 3.15.1 (`include/geos/geom/Surface.h`,
//! `src/geom/Surface.cpp`, and `include/geos/geom/SurfaceImpl.h`).

use std::cmp::Ordering;

use crate::core::{
    CoordinateFilter, CoordinateMutator, CoordinateSequence, CoordinateSequenceFilter,
    CoordinateXY, CurveToLineParams, Dimension, Envelope, GeosError, GeosResult, PrecisionModel,
};

use crate::geom::curve::CurveRef;
use crate::geom::curve_polygon::CurvePolygon;
use crate::geom::factory::GeometryFactory;
use crate::geom::geometry::{Geometry, GeometryRef, GeometrySortIndex, GeometryTypeId};
use crate::geom::polygon::Polygon;
use crate::geom::type_name::{GeometryTypeName, SURFACE_TYPE_NAME};

// ============================================================================
// SurfaceImpl<RingType>
// ============================================================================

/// Generic ring container mirroring `geos::geom::SurfaceImpl<RingType>`.
///
/// Stores an exterior ring (`shell`) and zero or more interior rings (`holes`).
#[derive(Debug, Clone)]
pub struct SurfaceImpl<R> {
    shell: R,
    holes: Vec<R>,
}

impl<R> SurfaceImpl<R> {
    /// Creates a `SurfaceImpl` from an exterior shell and interior holes.
    #[inline]
    pub fn new(shell: R, holes: Vec<R>) -> Self {
        Self { shell, holes }
    }

    /// Creates a `SurfaceImpl` with an exterior shell and no holes.
    #[inline]
    pub fn from_shell(shell: R) -> Self {
        Self {
            shell,
            holes: Vec::new(),
        }
    }

    /// Returns a reference to the exterior ring (shell).
    #[inline]
    pub const fn exterior_ring(&self) -> &R {
        &self.shell
    }

    /// Returns a mutable reference to the exterior ring (shell).
    #[inline]
    pub fn exterior_ring_mut(&mut self) -> &mut R {
        &mut self.shell
    }

    /// Returns the number of interior rings (holes).
    #[inline]
    pub fn num_interior_rings(&self) -> usize {
        self.holes.len()
    }

    /// Returns a reference to the `n`-th interior ring, or `None` if out of bounds.
    #[inline]
    pub fn interior_ring_n(&self, n: usize) -> Option<&R> {
        self.holes.get(n)
    }

    /// Returns a mutable reference to the `n`-th interior ring, or `None` if out of bounds.
    #[inline]
    pub fn interior_ring_n_mut(&mut self, n: usize) -> Option<&mut R> {
        self.holes.get_mut(n)
    }

    /// Returns the slice of all interior rings.
    #[inline]
    pub fn interior_rings(&self) -> &[R] {
        &self.holes
    }

    /// Returns a mutable slice of all interior rings.
    #[inline]
    pub fn interior_rings_mut(&mut self) -> &mut [R] {
        &mut self.holes
    }

    /// Consumes this container and returns `(shell, holes)`.
    #[inline]
    pub fn into_rings(self) -> (R, Vec<R>) {
        (self.shell, self.holes)
    }
}

// ============================================================================
// Surface (Polygon | CurvePolygon)
// ============================================================================

/// Owned enum representing any GEOS 2-dimensional `Surface` (`Polygon` or `CurvePolygon`).
#[derive(Debug, Clone)]
pub enum Surface {
    /// Linear polygon with `LinearRing` shell and holes.
    Polygon(Polygon),
    /// Curved polygon with `Curve` shell and holes.
    CurvePolygon(CurvePolygon),
}

/// Zero-copy borrowed view of a [`Surface`].
#[derive(Debug, Clone, Copy)]
pub enum SurfaceRef<'a> {
    Polygon(&'a Polygon),
    CurvePolygon(&'a CurvePolygon),
}

/// Zero-copy mutable borrowed view of a [`Surface`].
#[derive(Debug)]
pub enum SurfaceMut<'a> {
    Polygon(&'a mut Polygon),
    CurvePolygon(&'a mut CurvePolygon),
}

impl Surface {
    /// Returns a zero-copy [`SurfaceRef`] borrowing `self`.
    #[inline]
    pub const fn as_ref(&self) -> SurfaceRef<'_> {
        match self {
            Self::Polygon(g) => SurfaceRef::Polygon(g),
            Self::CurvePolygon(g) => SurfaceRef::CurvePolygon(g),
        }
    }

    /// Returns a zero-copy [`SurfaceMut`] mutably borrowing `self`.
    #[inline]
    pub fn as_mut(&mut self) -> SurfaceMut<'_> {
        match self {
            Self::Polygon(g) => SurfaceMut::Polygon(g),
            Self::CurvePolygon(g) => SurfaceMut::CurvePolygon(g),
        }
    }

    /// Returns `Some(&Polygon)` if this surface is a `Polygon`.
    #[inline]
    pub const fn as_polygon(&self) -> Option<&Polygon> {
        match self {
            Self::Polygon(g) => Some(g),
            _ => None,
        }
    }

    /// Returns `Some(&CurvePolygon)` if this surface is a `CurvePolygon`.
    #[inline]
    pub const fn as_curve_polygon(&self) -> Option<&CurvePolygon> {
        match self {
            Self::CurvePolygon(g) => Some(g),
            _ => None,
        }
    }

    /// Returns a [`CurveRef`] to the exterior ring (shell).
    #[inline]
    pub const fn exterior_ring(&self) -> CurveRef<'_> {
        self.as_ref().exterior_ring()
    }

    /// Returns the number of interior rings (holes).
    #[inline]
    pub fn num_interior_rings(&self) -> usize {
        self.as_ref().num_interior_rings()
    }

    /// Returns a [`CurveRef`] to the `n`-th interior ring, or `None` if out of bounds.
    #[inline]
    pub fn interior_ring_n(&self, n: usize) -> Option<CurveRef<'_>> {
        self.as_ref().interior_ring_n(n)
    }

    /// Returns all coordinates of this surface (shell followed by holes).
    #[inline]
    pub fn coordinates(&self) -> CoordinateSequence {
        self.as_ref().coordinates()
    }

    /// Returns the first 2D coordinate, or `None` if empty.
    #[inline]
    pub fn coordinate(&self) -> Option<CoordinateXY> {
        self.as_ref().coordinate()
    }

    /// Returns the total vertex count.
    #[inline]
    pub fn num_points(&self) -> usize {
        self.as_ref().num_points()
    }

    /// Returns `true` if the exterior ring is empty.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.as_ref().is_empty()
    }

    /// Returns [`Dimension::A`] (`2`).
    #[inline]
    pub const fn dimension(&self) -> Dimension {
        Dimension::A
    }

    /// Returns [`Dimension::L`] (`1`).
    #[inline]
    pub const fn boundary_dimension(&self) -> Dimension {
        Dimension::L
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

    /// Returns `true` if this surface contains curved arc components.
    #[inline]
    pub fn has_curved_components(&self) -> bool {
        self.as_ref().has_curved_components()
    }

    /// Returns `true` if this surface has a curved geometry type (`CurvePolygon`).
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

    /// Returns the 2D planar area of this surface.
    #[inline]
    pub fn area(&self) -> f64 {
        self.as_ref().area()
    }

    /// Returns the 2D planar perimeter of this surface.
    #[inline]
    pub fn length(&self) -> f64 {
        self.as_ref().length()
    }

    /// Returns the boundary of this surface.
    #[inline]
    pub fn boundary(&self) -> Geometry {
        self.as_ref().boundary()
    }

    /// Converts this surface into a linearized [`Polygon`] according to `params`.
    #[inline]
    pub fn linearized(&self, params: &CurveToLineParams) -> GeosResult<Polygon> {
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
            Self::Polygon(g) => g.set_srid(srid),
            Self::CurvePolygon(g) => g.set_srid(srid),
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
            Self::Polygon(g) => Self::Polygon(g.with_factory(factory)),
            Self::CurvePolygon(g) => Self::CurvePolygon(g.with_factory(factory)),
        }
    }

    /// Normalizes this surface in place.
    pub fn normalize(&mut self) {
        match self {
            Self::Polygon(g) => g.normalize(),
            Self::CurvePolygon(g) => g.normalize(),
        }
    }

    /// Returns a reversed copy of this surface.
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

    /// Compares this surface against `other` (`-1`, `0`, or `1`).
    #[inline]
    pub fn compare_to(&self, other: &Self) -> i32 {
        self.as_ref().compare_to(other.as_ref())
    }

    /// Compares this surface against `other` returning a total [`Ordering`].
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
            Self::Polygon(g) => g.apply_rw(filter),
            Self::CurvePolygon(g) => g.apply_rw(filter),
        }
    }

    /// Visits all underlying [`CoordinateSequence`]s mutably.
    pub fn visit_sequences_mut(&mut self, f: &mut impl FnMut(&mut CoordinateSequence)) {
        match self {
            Self::Polygon(g) => g.visit_sequences_mut(f),
            Self::CurvePolygon(g) => g.visit_sequences_mut(f),
        }
    }

    /// Applies a read-only [`CoordinateSequenceFilter`].
    pub fn apply_sequence_ro(&self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        self.as_ref().apply_sequence_ro(filter);
    }

    /// Applies a read-write [`CoordinateSequenceFilter`].
    pub fn apply_sequence_rw(&mut self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        match self {
            Self::Polygon(g) => g.apply_sequence_rw(filter),
            Self::CurvePolygon(g) => g.apply_sequence_rw(filter),
        }
    }

    /// Refreshes cached ring state after coordinate modifications.
    pub fn geometry_changed(&mut self) {
        match self {
            Self::Polygon(g) => g.geometry_changed(),
            Self::CurvePolygon(g) => g.geometry_changed(),
        }
    }
}

impl<'a> SurfaceRef<'a> {
    /// Clones into an owned [`Surface`].
    pub fn to_owned_surface(self) -> Surface {
        match self {
            Self::Polygon(g) => Surface::Polygon(g.clone()),
            Self::CurvePolygon(g) => Surface::CurvePolygon(g.clone()),
        }
    }

    /// Converts to a [`GeometryRef`].
    #[inline]
    pub const fn as_geometry_ref(self) -> GeometryRef<'a> {
        match self {
            Self::Polygon(g) => GeometryRef::Polygon(g),
            Self::CurvePolygon(g) => GeometryRef::CurvePolygon(g),
        }
    }

    /// Returns a [`CurveRef`] to the exterior ring.
    #[inline]
    pub const fn exterior_ring(self) -> CurveRef<'a> {
        match self {
            Self::Polygon(g) => CurveRef::LinearRing(g.exterior_ring()),
            Self::CurvePolygon(g) => g.exterior_ring().as_ref(),
        }
    }

    /// Returns the number of interior rings (holes).
    #[inline]
    pub fn num_interior_rings(self) -> usize {
        match self {
            Self::Polygon(g) => g.num_interior_rings(),
            Self::CurvePolygon(g) => g.num_interior_rings(),
        }
    }

    /// Returns a [`CurveRef`] to the `n`-th interior ring, or `None` if out of bounds.
    #[inline]
    pub fn interior_ring_n(self, n: usize) -> Option<CurveRef<'a>> {
        match self {
            Self::Polygon(g) => g.interior_ring_n(n).map(CurveRef::LinearRing),
            Self::CurvePolygon(g) => g.interior_ring_n(n).map(|c| c.as_ref()),
        }
    }

    /// Returns all coordinates of this surface.
    pub fn coordinates(self) -> CoordinateSequence {
        match self {
            Self::Polygon(g) => g.coordinates(),
            Self::CurvePolygon(g) => g.coordinates(),
        }
    }

    /// Returns the first 2D coordinate, or `None` if empty.
    pub fn coordinate(self) -> Option<CoordinateXY> {
        match self {
            Self::Polygon(g) => g.coordinate(),
            Self::CurvePolygon(g) => g.coordinate(),
        }
    }

    /// Returns the total vertex count.
    pub fn num_points(self) -> usize {
        match self {
            Self::Polygon(g) => g.num_points(),
            Self::CurvePolygon(g) => g.num_points(),
        }
    }

    /// Returns `true` if empty.
    pub fn is_empty(self) -> bool {
        match self {
            Self::Polygon(g) => g.is_empty(),
            Self::CurvePolygon(g) => g.is_empty(),
        }
    }

    /// Returns the coordinate dimension (`2`, `3`, or `4`).
    pub fn coordinate_dimension(self) -> u8 {
        match self {
            Self::Polygon(g) => g.coordinate_dimension(),
            Self::CurvePolygon(g) => g.coordinate_dimension(),
        }
    }

    /// Returns `true` if Z ordinates are stored.
    pub fn has_z(self) -> bool {
        match self {
            Self::Polygon(g) => g.has_z(),
            Self::CurvePolygon(g) => g.has_z(),
        }
    }

    /// Returns `true` if M ordinates are stored.
    pub fn has_m(self) -> bool {
        match self {
            Self::Polygon(g) => g.has_m(),
            Self::CurvePolygon(g) => g.has_m(),
        }
    }

    /// Returns `true` if this surface contains curved arc components.
    pub fn has_curved_components(self) -> bool {
        match self {
            Self::Polygon(_) => false,
            Self::CurvePolygon(g) => g.has_curved_components(),
        }
    }

    /// Returns `true` if this surface is a `CurvePolygon`.
    #[inline]
    pub const fn has_curved_types(self) -> bool {
        matches!(self, Self::CurvePolygon(_))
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
            Self::Polygon(_) => GeometryTypeId::Polygon,
            Self::CurvePolygon(_) => GeometryTypeId::CurvePolygon,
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
            Self::Polygon(g) => g.envelope_internal(),
            Self::CurvePolygon(g) => g.envelope_internal(),
        }
    }

    /// Returns the bounding box as a [`Geometry`].
    pub fn envelope(self) -> Geometry {
        self.factory().to_geometry(self.envelope_internal())
    }

    /// Returns the 2D planar area.
    pub fn area(self) -> f64 {
        match self {
            Self::Polygon(g) => g.area(),
            Self::CurvePolygon(g) => g.area(),
        }
    }

    /// Returns the 2D planar perimeter.
    pub fn length(self) -> f64 {
        match self {
            Self::Polygon(g) => g.length(),
            Self::CurvePolygon(g) => g.length(),
        }
    }

    /// Returns the boundary.
    pub fn boundary(self) -> Geometry {
        match self {
            Self::Polygon(g) => g.boundary(),
            Self::CurvePolygon(g) => g.boundary(),
        }
    }

    /// Converts this surface into a linearized [`Polygon`] according to `params`.
    pub fn linearized(self, params: &CurveToLineParams) -> GeosResult<Polygon> {
        match self {
            Self::Polygon(g) => Ok(g.clone()),
            Self::CurvePolygon(g) => g.linearized(params),
        }
    }

    /// Returns the SRID.
    #[inline]
    pub const fn srid(self) -> i32 {
        match self {
            Self::Polygon(g) => g.srid(),
            Self::CurvePolygon(g) => g.srid(),
        }
    }

    /// Returns the [`PrecisionModel`].
    #[inline]
    pub const fn precision_model(self) -> &'a PrecisionModel {
        match self {
            Self::Polygon(g) => g.precision_model(),
            Self::CurvePolygon(g) => g.precision_model(),
        }
    }

    /// Returns the [`GeometryFactory`].
    #[inline]
    pub const fn factory(self) -> GeometryFactory {
        match self {
            Self::Polygon(g) => g.factory(),
            Self::CurvePolygon(g) => g.factory(),
        }
    }

    /// Returns a reversed owned [`Surface`].
    pub fn reverse(self) -> Surface {
        match self {
            Self::Polygon(g) => Surface::Polygon(g.reverse()),
            Self::CurvePolygon(g) => Surface::CurvePolygon(g.reverse()),
        }
    }

    /// Tests 2D structural equality within `tolerance`.
    pub fn equals_exact(self, other: SurfaceRef<'_>, tolerance: f64) -> bool {
        match (self, other) {
            (Self::Polygon(a), SurfaceRef::Polygon(b)) => a.equals_exact(b, tolerance),
            (Self::CurvePolygon(a), SurfaceRef::CurvePolygon(b)) => a.equals_exact(b, tolerance),
            _ => false,
        }
    }

    /// Tests strict equality across all active dimensions.
    pub fn equals_identical(self, other: SurfaceRef<'_>) -> bool {
        match (self, other) {
            (Self::Polygon(a), SurfaceRef::Polygon(b)) => a.equals_identical(b),
            (Self::CurvePolygon(a), SurfaceRef::CurvePolygon(b)) => a.equals_identical(b),
            _ => false,
        }
    }

    /// Compares this surface against `other` (`-1`, `0`, or `1`).
    pub fn compare_to(self, other: SurfaceRef<'_>) -> i32 {
        match self.cmp_geom(other) {
            Ordering::Less => -1,
            Ordering::Equal => 0,
            Ordering::Greater => 1,
        }
    }

    /// Compares this surface against `other` returning a total [`Ordering`].
    pub fn cmp_geom(self, other: SurfaceRef<'_>) -> Ordering {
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
            (Self::Polygon(a), SurfaceRef::Polygon(b)) => a.cmp_geom(b),
            (Self::CurvePolygon(a), SurfaceRef::CurvePolygon(b)) => a.cmp_geom(b),
            _ => unreachable!("matching sort_index implies matching variant"),
        }
    }

    /// Applies a read-only [`CoordinateFilter`].
    pub fn apply_ro(self, filter: &mut (impl CoordinateFilter + ?Sized)) {
        match self {
            Self::Polygon(g) => g.apply_ro(filter),
            Self::CurvePolygon(g) => g.apply_ro(filter),
        }
    }

    /// Applies a read-only [`CoordinateSequenceFilter`].
    pub fn apply_sequence_ro(self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        match self {
            Self::Polygon(g) => g.apply_sequence_ro(filter),
            Self::CurvePolygon(g) => g.apply_sequence_ro(filter),
        }
    }
}

impl From<Polygon> for Surface {
    #[inline]
    fn from(value: Polygon) -> Self {
        Self::Polygon(value)
    }
}

impl From<CurvePolygon> for Surface {
    #[inline]
    fn from(value: CurvePolygon) -> Self {
        Self::CurvePolygon(value)
    }
}

impl TryFrom<Geometry> for Surface {
    type Error = GeosError;

    fn try_from(geom: Geometry) -> GeosResult<Self> {
        match geom {
            Geometry::Polygon(g) => Ok(Self::Polygon(g)),
            Geometry::CurvePolygon(g) => Ok(Self::CurvePolygon(g)),
            _ => Err(GeosError::illegal_argument("Geometry is not a Surface")),
        }
    }
}

impl GeometryTypeName for Surface {
    const NAME: &'static str = SURFACE_TYPE_NAME;
}
