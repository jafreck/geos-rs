//! Core geometry enum, borrowed views, type IDs, sort indices, and comparison helpers
//! matching GEOS 3.15.1 (`include/geos/geom/Geometry.h` and `src/geom/Geometry.cpp`).

use std::borrow::Cow;
use std::cmp::Ordering;
use std::fmt;
use std::iter::FusedIterator;
use std::str::FromStr;

use crate::core::{
    BoundaryNodeRule, CoordinateFilter, CoordinateMutator, CoordinateSequence,
    CoordinateSequenceFilter, CoordinateXY, CurveToLineParams, Dimension, Envelope, GeosError,
    GeosResult, PrecisionModel,
};

use crate::geom::circular_string::CircularString;
use crate::geom::collection::{GeometryCollection, MultiLineString, MultiPoint, MultiPolygon};
use crate::geom::compound_curve::CompoundCurve;
use crate::geom::curve::{Curve, CurveRef, SimpleCurve, SimpleCurveRef};
use crate::geom::curve_polygon::CurvePolygon;
use crate::geom::factory::GeometryFactory;
use crate::geom::line_string::LineString;
use crate::geom::linear_ring::LinearRing;
use crate::geom::multi_curve::MultiCurve;
use crate::geom::multi_surface::MultiSurface;
use crate::geom::point::Point;
use crate::geom::polygon::Polygon;
use crate::geom::surface::{Surface, SurfaceRef};
use crate::geom::type_name::{
    CIRCULAR_STRING_TYPE_NAME, COMPOUND_CURVE_TYPE_NAME, CURVE_POLYGON_TYPE_NAME,
    GEOMETRY_COLLECTION_TYPE_NAME, LINEAR_RING_TYPE_NAME, LINE_STRING_TYPE_NAME,
    MULTI_CURVE_TYPE_NAME, MULTI_LINE_STRING_TYPE_NAME, MULTI_POINT_TYPE_NAME,
    MULTI_POLYGON_TYPE_NAME, MULTI_SURFACE_TYPE_NAME, POINT_TYPE_NAME, POLYGON_TYPE_NAME,
};

/// Numeric geometry type identifiers matching `geos::geom::GeometryTypeId` (all 13 types).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(i32)]
pub enum GeometryTypeId {
    /// A 0D point (`GEOS_POINT = 0`).
    Point = 0,
    /// A 1D piecewise-linear curve (`GEOS_LINESTRING = 1`).
    LineString = 1,
    /// A closed 1D linear ring (`GEOS_LINEARRING = 2`).
    LinearRing = 2,
    /// A 2D linear polygon (`GEOS_POLYGON = 3`).
    Polygon = 3,
    /// A collection of points (`GEOS_MULTIPOINT = 4`).
    MultiPoint = 4,
    /// A collection of linestrings (`GEOS_MULTILINESTRING = 5`).
    MultiLineString = 5,
    /// A collection of polygons (`GEOS_MULTIPOLYGON = 6`).
    MultiPolygon = 6,
    /// A heterogeneous collection of geometries (`GEOS_GEOMETRYCOLLECTION = 7`).
    GeometryCollection = 7,
    /// A 1D circular arc string (`GEOS_CIRCULARSTRING = 8`).
    CircularString = 8,
    /// A 1D compound curve of linear and circular sections (`GEOS_COMPOUNDCURVE = 9`).
    CompoundCurve = 9,
    /// A 2D curved polygon (`GEOS_CURVEPOLYGON = 10`).
    CurvePolygon = 10,
    /// A collection of curves (`GEOS_MULTICURVE = 11`).
    MultiCurve = 11,
    /// A collection of surfaces (`GEOS_MULTISURFACE = 12`).
    MultiSurface = 12,
}

impl GeometryTypeId {
    /// Returns the C++ / C-API numeric discriminant (`0..=12`).
    #[inline]
    pub const fn as_i32(self) -> i32 {
        self as i32
    }

    /// Converts a numeric GEOS type ID (`0..=12`) into a [`GeometryTypeId`].
    #[inline]
    pub const fn from_i32(id: i32) -> Option<Self> {
        match id {
            0 => Some(Self::Point),
            1 => Some(Self::LineString),
            2 => Some(Self::LinearRing),
            3 => Some(Self::Polygon),
            4 => Some(Self::MultiPoint),
            5 => Some(Self::MultiLineString),
            6 => Some(Self::MultiPolygon),
            7 => Some(Self::GeometryCollection),
            8 => Some(Self::CircularString),
            9 => Some(Self::CompoundCurve),
            10 => Some(Self::CurvePolygon),
            11 => Some(Self::MultiCurve),
            12 => Some(Self::MultiSurface),
            _ => None,
        }
    }

    /// Returns the canonical GEOS / OGC type name string for this type ID.
    #[inline]
    pub const fn type_name(self) -> &'static str {
        match self {
            Self::Point => POINT_TYPE_NAME,
            Self::LineString => LINE_STRING_TYPE_NAME,
            Self::LinearRing => LINEAR_RING_TYPE_NAME,
            Self::Polygon => POLYGON_TYPE_NAME,
            Self::MultiPoint => MULTI_POINT_TYPE_NAME,
            Self::MultiLineString => MULTI_LINE_STRING_TYPE_NAME,
            Self::MultiPolygon => MULTI_POLYGON_TYPE_NAME,
            Self::GeometryCollection => GEOMETRY_COLLECTION_TYPE_NAME,
            Self::CircularString => CIRCULAR_STRING_TYPE_NAME,
            Self::CompoundCurve => COMPOUND_CURVE_TYPE_NAME,
            Self::CurvePolygon => CURVE_POLYGON_TYPE_NAME,
            Self::MultiCurve => MULTI_CURVE_TYPE_NAME,
            Self::MultiSurface => MULTI_SURFACE_TYPE_NAME,
        }
    }

    /// Returns the canonical [`GeometrySortIndex`] for this type ID.
    #[inline]
    pub(crate) const fn sort_index(self) -> GeometrySortIndex {
        match self {
            Self::Point => GeometrySortIndex::Point,
            Self::MultiPoint => GeometrySortIndex::MultiPoint,
            Self::LineString => GeometrySortIndex::LineString,
            Self::LinearRing => GeometrySortIndex::LinearRing,
            Self::MultiLineString => GeometrySortIndex::MultiLineString,
            Self::Polygon => GeometrySortIndex::Polygon,
            Self::MultiPolygon => GeometrySortIndex::MultiPolygon,
            Self::GeometryCollection => GeometrySortIndex::GeometryCollection,
            Self::CircularString => GeometrySortIndex::CircularString,
            Self::CompoundCurve => GeometrySortIndex::CompoundCurve,
            Self::CurvePolygon => GeometrySortIndex::CurvePolygon,
            Self::MultiCurve => GeometrySortIndex::MultiCurve,
            Self::MultiSurface => GeometrySortIndex::MultiSurface,
        }
    }

    /// Returns `true` if this type is a collection or multi-geometry type.
    #[inline]
    pub const fn is_collection(self) -> bool {
        matches!(
            self,
            Self::GeometryCollection
                | Self::MultiPoint
                | Self::MultiLineString
                | Self::MultiPolygon
                | Self::MultiCurve
                | Self::MultiSurface
        )
    }

    /// Returns `true` if this type is a curved geometry type.
    #[inline]
    pub const fn is_curved(self) -> bool {
        matches!(
            self,
            Self::CircularString
                | Self::CompoundCurve
                | Self::CurvePolygon
                | Self::MultiCurve
                | Self::MultiSurface
        )
    }

    /// Maps an atomic geometry type ID to its corresponding multi-geometry type ID,
    /// matching `Geometry::multiTypeId`.
    #[inline]
    pub const fn multi_type_id(self) -> Self {
        match self {
            Self::Point => Self::MultiPoint,
            Self::LineString => Self::MultiLineString,
            Self::Polygon => Self::MultiPolygon,
            Self::CircularString | Self::CompoundCurve => Self::MultiCurve,
            Self::CurvePolygon => Self::MultiSurface,
            other => other,
        }
    }
}

impl fmt::Display for GeometryTypeId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.type_name())
    }
}

/// Canonical sort order across geometry types matching `geos::geom::GeometrySortIndex`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(i32)]
pub enum GeometrySortIndex {
    /// `SORTINDEX_POINT = 0`.
    Point = 0,
    /// `SORTINDEX_MULTIPOINT = 1`.
    MultiPoint = 1,
    /// `SORTINDEX_LINESTRING = 2`.
    LineString = 2,
    /// `SORTINDEX_LINEARRING = 3`.
    LinearRing = 3,
    /// `SORTINDEX_MULTILINESTRING = 4`.
    MultiLineString = 4,
    /// `SORTINDEX_POLYGON = 5`.
    Polygon = 5,
    /// `SORTINDEX_MULTIPOLYGON = 6`.
    MultiPolygon = 6,
    /// `SORTINDEX_GEOMETRYCOLLECTION = 7`.
    GeometryCollection = 7,
    /// `SORTINDEX_CIRCULARSTRING = 8`.
    CircularString = 8,
    /// `SORTINDEX_COMPOUNDCURVE = 9`.
    CompoundCurve = 9,
    /// `SORTINDEX_CURVEPOLYGON = 10`.
    CurvePolygon = 10,
    /// `SORTINDEX_MULTICURVE = 11`.
    MultiCurve = 11,
    /// `SORTINDEX_MULTISURFACE = 12`.
    MultiSurface = 12,
}

impl GeometrySortIndex {
    /// Returns the numeric sort index (`0..=12`).
    #[allow(dead_code)]
    #[inline]
    pub const fn as_i32(self) -> i32 {
        self as i32
    }
}

/// Owned, type-safe geometry enum replacing C++ `geos::geom::Geometry` inheritance.
///
/// # Equality Semantics
///
/// `Geometry` intentionally does **not** implement `PartialEq` because GEOS defines four
/// distinct equality notions:
/// - [`Geometry::equals_topo`] — topological point-set equality (`DE-9IM`, ignores vertex
///   order and representation);
/// - [`Geometry::equals_exact`] — 2D structural equality within a distance tolerance;
/// - [`Geometry::equals_norm`] — structural equality after canonical normalization;
/// - [`Geometry::equals_identical`] — strict structural, dimensional, and bit-level equality
///   across X/Y/Z/M (treating `NaN == NaN`).
///
/// Call the method matching the semantics you need explicitly.
#[derive(Debug, Clone)]
pub enum Geometry {
    /// 0D point geometry.
    Point(Point),
    /// 1D piecewise-linear curve.
    LineString(LineString),
    /// Closed 1D linear ring.
    LinearRing(LinearRing),
    /// 2D linear polygon with shell and optional holes.
    Polygon(Polygon),
    /// Collection of points.
    MultiPoint(MultiPoint),
    /// Collection of linestrings.
    MultiLineString(MultiLineString),
    /// Collection of polygons.
    MultiPolygon(MultiPolygon),
    /// Heterogeneous collection of geometries.
    GeometryCollection(GeometryCollection),
    /// 1D circular arc string.
    CircularString(CircularString),
    /// 1D compound curve of linear and circular sections.
    CompoundCurve(CompoundCurve),
    /// 2D curved polygon with curve shell and optional curve holes.
    CurvePolygon(CurvePolygon),
    /// Collection of curves.
    MultiCurve(MultiCurve),
    /// Collection of surfaces.
    MultiSurface(MultiSurface),
}

/// Zero-copy borrowed view of any geometry (including typed elements of multi-geometries
/// and rings of polygons).
#[derive(Debug, Clone, Copy)]
pub enum GeometryRef<'a> {
    /// Borrowed 0D point.
    Point(&'a Point),
    /// Borrowed 1D piecewise-linear curve.
    LineString(&'a LineString),
    /// Borrowed closed piecewise-linear ring.
    LinearRing(&'a LinearRing),
    /// Borrowed 2D planar polygon.
    Polygon(&'a Polygon),
    /// Borrowed collection of points.
    MultiPoint(&'a MultiPoint),
    /// Borrowed collection of line strings.
    MultiLineString(&'a MultiLineString),
    /// Borrowed collection of polygons.
    MultiPolygon(&'a MultiPolygon),
    /// Borrowed heterogeneous geometry collection.
    GeometryCollection(&'a GeometryCollection),
    /// Borrowed circular arc string.
    CircularString(&'a CircularString),
    /// Borrowed contiguous sequence of linear and circular simple curves.
    CompoundCurve(&'a CompoundCurve),
    /// Borrowed 2D curved polygon.
    CurvePolygon(&'a CurvePolygon),
    /// Borrowed collection of curves.
    MultiCurve(&'a MultiCurve),
    /// Borrowed collection of surfaces.
    MultiSurface(&'a MultiSurface),
}

/// Zero-copy mutable borrowed view of any geometry.
#[derive(Debug)]
pub enum GeometryMut<'a> {
    /// Mutably borrowed 0D point.
    Point(&'a mut Point),
    /// Mutably borrowed 1D piecewise-linear curve.
    LineString(&'a mut LineString),
    /// Mutably borrowed closed piecewise-linear ring.
    LinearRing(&'a mut LinearRing),
    /// Mutably borrowed 2D planar polygon.
    Polygon(&'a mut Polygon),
    /// Mutably borrowed collection of points.
    MultiPoint(&'a mut MultiPoint),
    /// Mutably borrowed collection of line strings.
    MultiLineString(&'a mut MultiLineString),
    /// Mutably borrowed collection of polygons.
    MultiPolygon(&'a mut MultiPolygon),
    /// Mutably borrowed heterogeneous geometry collection.
    GeometryCollection(&'a mut GeometryCollection),
    /// Mutably borrowed circular arc string.
    CircularString(&'a mut CircularString),
    /// Mutably borrowed contiguous sequence of linear and circular simple curves.
    CompoundCurve(&'a mut CompoundCurve),
    /// Mutably borrowed 2D curved polygon.
    CurvePolygon(&'a mut CurvePolygon),
    /// Mutably borrowed collection of curves.
    MultiCurve(&'a mut MultiCurve),
    /// Mutably borrowed collection of surfaces.
    MultiSurface(&'a mut MultiSurface),
}

impl Geometry {
    // ------------------------------------------------------------------------
    // Borrowed views & downcasts
    // ------------------------------------------------------------------------

    /// Returns a zero-copy [`GeometryRef`] borrowing `self`.
    #[inline]
    pub const fn as_ref(&self) -> GeometryRef<'_> {
        match self {
            Self::Point(g) => GeometryRef::Point(g),
            Self::LineString(g) => GeometryRef::LineString(g),
            Self::LinearRing(g) => GeometryRef::LinearRing(g),
            Self::Polygon(g) => GeometryRef::Polygon(g),
            Self::MultiPoint(g) => GeometryRef::MultiPoint(g),
            Self::MultiLineString(g) => GeometryRef::MultiLineString(g),
            Self::MultiPolygon(g) => GeometryRef::MultiPolygon(g),
            Self::GeometryCollection(g) => GeometryRef::GeometryCollection(g),
            Self::CircularString(g) => GeometryRef::CircularString(g),
            Self::CompoundCurve(g) => GeometryRef::CompoundCurve(g),
            Self::CurvePolygon(g) => GeometryRef::CurvePolygon(g),
            Self::MultiCurve(g) => GeometryRef::MultiCurve(g),
            Self::MultiSurface(g) => GeometryRef::MultiSurface(g),
        }
    }

    /// Returns a zero-copy [`GeometryMut`] mutably borrowing `self`.
    #[inline]
    pub fn as_mut(&mut self) -> GeometryMut<'_> {
        match self {
            Self::Point(g) => GeometryMut::Point(g),
            Self::LineString(g) => GeometryMut::LineString(g),
            Self::LinearRing(g) => GeometryMut::LinearRing(g),
            Self::Polygon(g) => GeometryMut::Polygon(g),
            Self::MultiPoint(g) => GeometryMut::MultiPoint(g),
            Self::MultiLineString(g) => GeometryMut::MultiLineString(g),
            Self::MultiPolygon(g) => GeometryMut::MultiPolygon(g),
            Self::GeometryCollection(g) => GeometryMut::GeometryCollection(g),
            Self::CircularString(g) => GeometryMut::CircularString(g),
            Self::CompoundCurve(g) => GeometryMut::CompoundCurve(g),
            Self::CurvePolygon(g) => GeometryMut::CurvePolygon(g),
            Self::MultiCurve(g) => GeometryMut::MultiCurve(g),
            Self::MultiSurface(g) => GeometryMut::MultiSurface(g),
        }
    }

    /// Returns `Some(&Point)` if this geometry is a `Point`.
    #[inline]
    pub const fn as_point(&self) -> Option<&Point> {
        match self {
            Self::Point(g) => Some(g),
            _ => None,
        }
    }

    /// Returns `Some(&LineString)` if this geometry is a `LineString`.
    #[inline]
    pub const fn as_line_string(&self) -> Option<&LineString> {
        match self {
            Self::LineString(g) => Some(g),
            _ => None,
        }
    }

    /// Returns `Some(&LinearRing)` if this geometry is a `LinearRing`.
    #[inline]
    pub const fn as_linear_ring(&self) -> Option<&LinearRing> {
        match self {
            Self::LinearRing(g) => Some(g),
            _ => None,
        }
    }

    /// Returns `Some(&Polygon)` if this geometry is a `Polygon`.
    #[inline]
    pub const fn as_polygon(&self) -> Option<&Polygon> {
        match self {
            Self::Polygon(g) => Some(g),
            _ => None,
        }
    }

    /// Returns `Some(&MultiPoint)` if this geometry is a `MultiPoint`.
    #[inline]
    pub const fn as_multi_point(&self) -> Option<&MultiPoint> {
        match self {
            Self::MultiPoint(g) => Some(g),
            _ => None,
        }
    }

    /// Returns `Some(&MultiLineString)` if this geometry is a `MultiLineString`.
    #[inline]
    pub const fn as_multi_line_string(&self) -> Option<&MultiLineString> {
        match self {
            Self::MultiLineString(g) => Some(g),
            _ => None,
        }
    }

    /// Returns `Some(&MultiPolygon)` if this geometry is a `MultiPolygon`.
    #[inline]
    pub const fn as_multi_polygon(&self) -> Option<&MultiPolygon> {
        match self {
            Self::MultiPolygon(g) => Some(g),
            _ => None,
        }
    }

    /// Returns `Some(&GeometryCollection)` if this geometry is a `GeometryCollection`.
    #[inline]
    pub const fn as_geometry_collection(&self) -> Option<&GeometryCollection> {
        match self {
            Self::GeometryCollection(g) => Some(g),
            _ => None,
        }
    }

    /// Returns `Some(&CircularString)` if this geometry is a `CircularString`.
    #[inline]
    pub const fn as_circular_string(&self) -> Option<&CircularString> {
        match self {
            Self::CircularString(g) => Some(g),
            _ => None,
        }
    }

    /// Returns `Some(&CompoundCurve)` if this geometry is a `CompoundCurve`.
    #[inline]
    pub const fn as_compound_curve(&self) -> Option<&CompoundCurve> {
        match self {
            Self::CompoundCurve(g) => Some(g),
            _ => None,
        }
    }

    /// Returns `Some(&CurvePolygon)` if this geometry is a `CurvePolygon`.
    #[inline]
    pub const fn as_curve_polygon(&self) -> Option<&CurvePolygon> {
        match self {
            Self::CurvePolygon(g) => Some(g),
            _ => None,
        }
    }

    /// Returns `Some(&MultiCurve)` if this geometry is a `MultiCurve`.
    #[inline]
    pub const fn as_multi_curve(&self) -> Option<&MultiCurve> {
        match self {
            Self::MultiCurve(g) => Some(g),
            _ => None,
        }
    }

    /// Returns `Some(&MultiSurface)` if this geometry is a `MultiSurface`.
    #[inline]
    pub const fn as_multi_surface(&self) -> Option<&MultiSurface> {
        match self {
            Self::MultiSurface(g) => Some(g),
            _ => None,
        }
    }

    /// Returns `Some(SimpleCurveRef)` if this geometry is a simple curve.
    #[inline]
    pub const fn as_simple_curve(&self) -> Option<SimpleCurveRef<'_>> {
        match self {
            Self::LineString(g) => Some(SimpleCurveRef::LineString(g)),
            Self::LinearRing(g) => Some(SimpleCurveRef::LinearRing(g)),
            Self::CircularString(g) => Some(SimpleCurveRef::CircularString(g)),
            _ => None,
        }
    }

    /// Returns `Some(CurveRef)` if this geometry is any `Curve`.
    #[inline]
    pub const fn as_curve(&self) -> Option<CurveRef<'_>> {
        match self {
            Self::LineString(g) => Some(CurveRef::LineString(g)),
            Self::LinearRing(g) => Some(CurveRef::LinearRing(g)),
            Self::CircularString(g) => Some(CurveRef::CircularString(g)),
            Self::CompoundCurve(g) => Some(CurveRef::CompoundCurve(g)),
            _ => None,
        }
    }

    /// Returns `Some(SurfaceRef)` if this geometry is any `Surface`.
    #[inline]
    pub const fn as_surface(&self) -> Option<SurfaceRef<'_>> {
        match self {
            Self::Polygon(g) => Some(SurfaceRef::Polygon(g)),
            Self::CurvePolygon(g) => Some(SurfaceRef::CurvePolygon(g)),
            _ => None,
        }
    }

    // ------------------------------------------------------------------------
    // Metadata & Factory
    // ------------------------------------------------------------------------

    /// Returns the SRID of this geometry.
    #[inline]
    pub const fn srid(&self) -> i32 {
        self.as_ref().srid()
    }

    /// Sets the SRID of this geometry (and recursively on sub-geometries of collections).
    pub fn set_srid(&mut self, srid: i32) {
        match self {
            Self::Point(g) => g.set_srid(srid),
            Self::LineString(g) => g.set_srid(srid),
            Self::LinearRing(g) => g.set_srid(srid),
            Self::Polygon(g) => g.set_srid(srid),
            Self::MultiPoint(g) => g.set_srid(srid),
            Self::MultiLineString(g) => g.set_srid(srid),
            Self::MultiPolygon(g) => g.set_srid(srid),
            Self::GeometryCollection(g) => g.set_srid(srid),
            Self::CircularString(g) => g.set_srid(srid),
            Self::CompoundCurve(g) => g.set_srid(srid),
            Self::CurvePolygon(g) => g.set_srid(srid),
            Self::MultiCurve(g) => g.set_srid(srid),
            Self::MultiSurface(g) => g.set_srid(srid),
        }
    }

    /// Returns the [`PrecisionModel`] associated with this geometry.
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        self.as_ref().precision_model()
    }

    /// Returns a [`GeometryFactory`] matching this geometry's precision model and SRID.
    #[inline]
    pub const fn factory(&self) -> GeometryFactory {
        self.as_ref().factory()
    }

    /// Returns a deep clone adopting `factory`'s precision model and SRID.
    pub(crate) fn with_factory(&self, factory: &GeometryFactory) -> Self {
        match self {
            Self::Point(g) => Self::Point(g.with_factory(factory)),
            Self::LineString(g) => Self::LineString(g.with_factory(factory)),
            Self::LinearRing(g) => Self::LinearRing(g.with_factory(factory)),
            Self::Polygon(g) => Self::Polygon(g.with_factory(factory)),
            Self::MultiPoint(g) => Self::MultiPoint(g.with_factory(factory)),
            Self::MultiLineString(g) => Self::MultiLineString(g.with_factory(factory)),
            Self::MultiPolygon(g) => Self::MultiPolygon(g.with_factory(factory)),
            Self::GeometryCollection(g) => Self::GeometryCollection(g.with_factory(factory)),
            Self::CircularString(g) => Self::CircularString(g.with_factory(factory)),
            Self::CompoundCurve(g) => Self::CompoundCurve(g.with_factory(factory)),
            Self::CurvePolygon(g) => Self::CurvePolygon(g.with_factory(factory)),
            Self::MultiCurve(g) => Self::MultiCurve(g.with_factory(factory)),
            Self::MultiSurface(g) => Self::MultiSurface(g.with_factory(factory)),
        }
    }

    /// Returns the canonical GEOS type name string (`"Point"`, `"Polygon"`, etc.).
    #[inline]
    pub const fn geometry_type(&self) -> &'static str {
        self.as_ref().geometry_type()
    }

    /// Returns the [`GeometryTypeId`] of this geometry.
    #[inline]
    pub const fn geometry_type_id(&self) -> GeometryTypeId {
        self.as_ref().geometry_type_id()
    }

    /// Returns the [`GeometrySortIndex`] of this geometry.
    #[inline]
    pub(crate) const fn sort_index(&self) -> GeometrySortIndex {
        self.as_ref().sort_index()
    }

    /// Returns `true` if this geometry is a collection or multi-geometry type.
    #[inline]
    pub const fn is_collection(&self) -> bool {
        self.geometry_type_id().is_collection()
    }

    /// Returns `true` if this geometry contains any curved arc components.
    #[inline]
    pub fn has_curved_components(&self) -> bool {
        self.as_ref().has_curved_components()
    }

    /// Returns `true` if this geometry is or contains any curved geometry types.
    #[inline]
    pub const fn has_curved_types(&self) -> bool {
        self.as_ref().has_curved_types()
    }

    // ------------------------------------------------------------------------
    // Dimensions & Structural Predicates
    // ------------------------------------------------------------------------

    /// Returns `true` if this geometry represents the empty point set.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.as_ref().is_empty()
    }

    /// Returns `true` if this geometry is an axis-aligned rectangular `Polygon`.
    #[inline]
    pub fn is_rectangle(&self) -> bool {
        self.as_ref().is_rectangle()
    }

    /// Returns the topological dimension (`P`, `L`, `A`, or `False` for empty `GeometryCollection`).
    #[inline]
    pub const fn dimension(&self) -> Dimension {
        self.as_ref().dimension()
    }

    /// Returns `true` if any component of this geometry has dimension `d`.
    #[inline]
    pub const fn has_dimension(&self, d: Dimension) -> bool {
        self.as_ref().has_dimension(d)
    }

    /// Returns `true` if this geometry consists strictly of components having dimension `d`.
    #[inline]
    pub fn is_dimension_strict(&self, d: Dimension) -> bool {
        self.as_ref().is_dimension_strict(d)
    }

    /// Returns `true` if all components are 0-dimensional (puntal).
    #[inline]
    pub fn is_puntal(&self) -> bool {
        self.is_dimension_strict(Dimension::P)
    }

    /// Returns `true` if all components are 1-dimensional (lineal).
    #[inline]
    pub fn is_lineal(&self) -> bool {
        self.is_dimension_strict(Dimension::L)
    }

    /// Returns `true` if all components are 2-dimensional (polygonal).
    #[inline]
    pub fn is_polygonal(&self) -> bool {
        self.is_dimension_strict(Dimension::A)
    }

    /// Returns `true` if this geometry contains atomic elements of more than one dimension.
    #[inline]
    pub fn is_mixed_dimension(&self) -> bool {
        self.as_ref().is_mixed_dimension()
    }

    /// Returns the dimension of this geometry's inherent boundary.
    #[inline]
    pub fn boundary_dimension(&self) -> Dimension {
        self.as_ref().boundary_dimension()
    }

    /// Returns the coordinate dimension (`2`, `3`, or `4`).
    #[inline]
    pub fn coordinate_dimension(&self) -> u8 {
        self.as_ref().coordinate_dimension()
    }

    /// Returns `true` if this geometry stores Z ordinates.
    #[inline]
    pub fn has_z(&self) -> bool {
        self.as_ref().has_z()
    }

    /// Returns `true` if this geometry stores M ordinates.
    #[inline]
    pub fn has_m(&self) -> bool {
        self.as_ref().has_m()
    }

    // ------------------------------------------------------------------------
    // Coordinates, Sub-geometries, Envelope, Measurements, Boundary
    // ------------------------------------------------------------------------

    /// Returns a 2D vertex of this geometry, or `None` if empty.
    #[inline]
    pub fn coordinate(&self) -> Option<CoordinateXY> {
        self.as_ref().coordinate()
    }

    /// Returns all vertices of this geometry in a [`CoordinateSequence`].
    #[inline]
    pub fn coordinates(&self) -> CoordinateSequence {
        self.as_ref().coordinates()
    }

    /// Returns the total vertex count of this geometry.
    #[inline]
    pub fn num_points(&self) -> usize {
        self.as_ref().num_points()
    }

    /// Returns the number of sub-geometries (`1` for atomic types even when empty; `len()` for collections).
    #[inline]
    pub fn num_geometries(&self) -> usize {
        self.as_ref().num_geometries()
    }

    /// Returns a zero-copy [`GeometryRef`] to the `n`-th sub-geometry (or self for `n == 0` on atomic types).
    #[inline]
    pub fn geometry_n(&self, n: usize) -> Option<GeometryRef<'_>> {
        self.as_ref().geometry_n(n)
    }

    /// Returns a zero-copy iterator over the sub-geometries of `self` (yielding `self` once for
    /// atomic geometry types, or each element for collection / multi-geometry types).
    #[inline]
    pub fn geometries(&self) -> GeometryIter<'_> {
        self.as_ref().geometries()
    }

    /// Returns a mutable [`GeometryMut`] to the `n`-th sub-geometry (or self for `n == 0` on atomic types).
    pub fn geometry_n_mut(&mut self, n: usize) -> Option<GeometryMut<'_>> {
        match self {
            Self::Point(_)
            | Self::LineString(_)
            | Self::LinearRing(_)
            | Self::Polygon(_)
            | Self::CircularString(_)
            | Self::CompoundCurve(_)
            | Self::CurvePolygon(_) => {
                if n == 0 {
                    Some(self.as_mut())
                } else {
                    None
                }
            }
            Self::MultiPoint(g) => g.geometry_n_mut(n).map(GeometryMut::Point),
            Self::MultiLineString(g) => g.geometry_n_mut(n).map(GeometryMut::LineString),
            Self::MultiPolygon(g) => g.geometry_n_mut(n).map(GeometryMut::Polygon),
            Self::GeometryCollection(g) => g.geometry_n_mut(n).map(Geometry::as_mut),
            Self::MultiCurve(g) => g.geometry_n_mut(n).map(|c| match c {
                Curve::LineString(x) => GeometryMut::LineString(x),
                Curve::LinearRing(x) => GeometryMut::LinearRing(x),
                Curve::CircularString(x) => GeometryMut::CircularString(x),
                Curve::CompoundCurve(x) => GeometryMut::CompoundCurve(x),
            }),
            Self::MultiSurface(g) => g.geometry_n_mut(n).map(|s| match s {
                Surface::Polygon(x) => GeometryMut::Polygon(x),
                Surface::CurvePolygon(x) => GeometryMut::CurvePolygon(x),
            }),
        }
    }

    /// Returns the cached bounding [`Envelope`] (null if empty).
    #[inline]
    pub const fn envelope_internal(&self) -> &Envelope {
        self.as_ref().envelope_internal()
    }

    /// Returns the bounding box of this geometry as a [`Geometry`].
    #[inline]
    pub fn envelope(&self) -> Geometry {
        self.as_ref().envelope()
    }

    /// Returns the topological boundary of this geometry under the default OGC SFS (Mod-2) rule.
    #[inline]
    pub fn boundary(&self) -> GeosResult<Geometry> {
        self.as_ref().boundary()
    }

    /// Returns the topological boundary of this geometry under `rule`.
    #[inline]
    pub fn boundary_with_rule(&self, rule: BoundaryNodeRule) -> GeosResult<Geometry> {
        self.as_ref().boundary_with_rule(rule)
    }

    /// Returns the 2D planar area of this geometry (`0.0` for puntal/lineal types).
    #[inline]
    pub fn area(&self) -> f64 {
        self.as_ref().area()
    }

    /// Returns the 2D planar length (or perimeter for areal types).
    #[inline]
    pub fn length(&self) -> f64 {
        self.as_ref().length()
    }

    /// Returns a linearized copy of this geometry according to `params` (`Geometry::getLinearized`).
    #[inline]
    pub fn linearized(&self, params: &CurveToLineParams) -> GeosResult<Self> {
        self.as_ref().linearized(params)
    }

    // ------------------------------------------------------------------------
    // Normalization, Reversal, Equality, Ordering
    // ------------------------------------------------------------------------

    /// Reorganizes this geometry into GEOS canonical normal form in place.
    pub fn normalize(&mut self) {
        match self {
            Self::Point(g) => g.normalize(),
            Self::LineString(g) => g.normalize(),
            Self::LinearRing(g) => g.normalize(),
            Self::Polygon(g) => g.normalize(),
            Self::MultiPoint(g) => g.normalize(),
            Self::MultiLineString(g) => g.normalize(),
            Self::MultiPolygon(g) => g.normalize(),
            Self::GeometryCollection(g) => g.normalize(),
            Self::CircularString(g) => g.normalize(),
            Self::CompoundCurve(g) => g.normalize(),
            Self::CurvePolygon(g) => g.normalize(),
            Self::MultiCurve(g) => g.normalize(),
            Self::MultiSurface(g) => g.normalize(),
        }
    }

    /// Returns a normalized clone of this geometry.
    pub fn normalized(&self) -> Self {
        let mut copy = self.clone();
        copy.normalize();
        copy
    }

    /// Returns a new geometry with all component coordinate sequences reversed.
    pub fn reverse(&self) -> Self {
        self.as_ref().reverse()
    }

    /// Tests 2D structural equality within `tolerance` (must have identical geometry type;
    /// ignores Z/M ordinates and SRID).
    #[inline]
    pub fn equals_exact(&self, other: &(impl AsGeometryRef + ?Sized), tolerance: f64) -> bool {
        self.as_ref()
            .equals_exact(other.as_geometry_ref(), tolerance)
    }

    /// Tests exact 2D structural equality with tolerance `0.0`.
    #[inline]
    pub fn equals_exact_zero(&self, other: &(impl AsGeometryRef + ?Sized)) -> bool {
        self.equals_exact(other, 0.0)
    }

    /// Tests strict equality across all active dimensions (type, Z/M presence, and every ordinate
    /// with `NaN == NaN`).
    #[inline]
    pub fn equals_identical(&self, other: &(impl AsGeometryRef + ?Sized)) -> bool {
        self.as_ref().equals_identical(other.as_geometry_ref())
    }

    /// Compares this geometry against `other` returning a total [`Ordering`].
    #[inline]
    pub fn cmp_geom(&self, other: &(impl AsGeometryRef + ?Sized)) -> Ordering {
        self.as_ref().cmp_geom(other.as_geometry_ref())
    }

    /// Returns [`GeosError::IllegalArgument`] if this geometry is a `GeometryCollection`,
    /// mirroring `Geometry::checkNotGeometryCollection`.
    pub fn check_not_geometry_collection(&self) -> GeosResult<()> {
        if self.sort_index() == GeometrySortIndex::GeometryCollection {
            return Err(GeosError::illegal_argument(
                "This method does not support GeometryCollection arguments",
            ));
        }
        Ok(())
    }

    // ------------------------------------------------------------------------
    // Filters & Change Notification
    // ------------------------------------------------------------------------

    /// Applies a read-only [`CoordinateFilter`] across all coordinates of this geometry.
    pub(crate) fn apply_ro(&self, filter: &mut (impl CoordinateFilter + ?Sized)) {
        self.as_ref().apply_ro(filter);
    }

    /// Applies a read-write [`CoordinateMutator`] across all coordinates and refreshes cached state.
    pub(crate) fn apply_rw(&mut self, filter: &mut (impl CoordinateMutator + ?Sized)) {
        match self {
            Self::Point(g) => g.apply_rw(filter),
            Self::LineString(g) => g.apply_rw(filter),
            Self::LinearRing(g) => g.apply_rw(filter),
            Self::Polygon(g) => g.apply_rw(filter),
            Self::MultiPoint(g) => g.apply_rw(filter),
            Self::MultiLineString(g) => g.apply_rw(filter),
            Self::MultiPolygon(g) => g.apply_rw(filter),
            Self::GeometryCollection(g) => g.apply_rw(filter),
            Self::CircularString(g) => g.apply_rw(filter),
            Self::CompoundCurve(g) => g.apply_rw(filter),
            Self::CurvePolygon(g) => g.apply_rw(filter),
            Self::MultiCurve(g) => g.apply_rw(filter),
            Self::MultiSurface(g) => g.apply_rw(filter),
        }
    }

    /// Visits every underlying [`CoordinateSequence`] mutably (including empty atomic sequences)
    /// and refreshes cached envelopes/flags.
    pub fn visit_sequences_mut(&mut self, f: &mut impl FnMut(&mut CoordinateSequence)) {
        match self {
            Self::Point(g) => g.visit_sequences_mut(f),
            Self::LineString(g) => g.visit_sequences_mut(f),
            Self::LinearRing(g) => g.visit_sequences_mut(f),
            Self::Polygon(g) => g.visit_sequences_mut(f),
            Self::MultiPoint(g) => g.visit_sequences_mut(f),
            Self::MultiLineString(g) => g.visit_sequences_mut(f),
            Self::MultiPolygon(g) => g.visit_sequences_mut(f),
            Self::GeometryCollection(g) => g.visit_sequences_mut(f),
            Self::CircularString(g) => g.visit_sequences_mut(f),
            Self::CompoundCurve(g) => g.visit_sequences_mut(f),
            Self::CurvePolygon(g) => g.visit_sequences_mut(f),
            Self::MultiCurve(g) => g.visit_sequences_mut(f),
            Self::MultiSurface(g) => g.visit_sequences_mut(f),
        }
    }

    /// Applies a read-only [`CoordinateSequenceFilter`] across all coordinate sequences.
    pub(crate) fn apply_sequence_ro(&self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        self.as_ref().apply_sequence_ro(filter);
    }

    /// Applies a read-write [`CoordinateSequenceFilter`] across all coordinate sequences.
    pub(crate) fn apply_sequence_rw(
        &mut self,
        filter: &mut (impl CoordinateSequenceFilter + ?Sized),
    ) {
        match self {
            Self::Point(g) => g.apply_sequence_rw(filter),
            Self::LineString(g) => g.apply_sequence_rw(filter),
            Self::LinearRing(g) => g.apply_sequence_rw(filter),
            Self::Polygon(g) => g.apply_sequence_rw(filter),
            Self::MultiPoint(g) => g.apply_sequence_rw(filter),
            Self::MultiLineString(g) => g.apply_sequence_rw(filter),
            Self::MultiPolygon(g) => g.apply_sequence_rw(filter),
            Self::GeometryCollection(g) => g.apply_sequence_rw(filter),
            Self::CircularString(g) => g.apply_sequence_rw(filter),
            Self::CompoundCurve(g) => g.apply_sequence_rw(filter),
            Self::CurvePolygon(g) => g.apply_sequence_rw(filter),
            Self::MultiCurve(g) => g.apply_sequence_rw(filter),
            Self::MultiSurface(g) => g.apply_sequence_rw(filter),
        }
    }

    /// Notifies this geometry (and all components) that coordinates changed, refreshing cached envelopes/flags.
    pub fn geometry_changed(&mut self) {
        match self {
            Self::Point(g) => g.geometry_changed(),
            Self::LineString(g) => g.geometry_changed(),
            Self::LinearRing(g) => g.geometry_changed(),
            Self::Polygon(g) => g.geometry_changed(),
            Self::MultiPoint(g) => g.geometry_changed(),
            Self::MultiLineString(g) => g.geometry_changed(),
            Self::MultiPolygon(g) => g.geometry_changed(),
            Self::GeometryCollection(g) => g.geometry_changed(),
            Self::CircularString(g) => g.geometry_changed(),
            Self::CompoundCurve(g) => g.geometry_changed(),
            Self::CurvePolygon(g) => g.geometry_changed(),
            Self::MultiCurve(g) => g.geometry_changed(),
            Self::MultiSurface(g) => g.geometry_changed(),
        }
    }
}

// ============================================================================
// GeometryRef<'a>
// ============================================================================

impl<'a> GeometryRef<'a> {
    /// Clones the referenced geometry into an owned [`Geometry`].
    pub fn to_owned_geometry(self) -> Geometry {
        match self {
            Self::Point(g) => Geometry::Point(g.clone()),
            Self::LineString(g) => Geometry::LineString(g.clone()),
            Self::LinearRing(g) => Geometry::LinearRing(g.clone()),
            Self::Polygon(g) => Geometry::Polygon(g.clone()),
            Self::MultiPoint(g) => Geometry::MultiPoint(g.clone()),
            Self::MultiLineString(g) => Geometry::MultiLineString(g.clone()),
            Self::MultiPolygon(g) => Geometry::MultiPolygon(g.clone()),
            Self::GeometryCollection(g) => Geometry::GeometryCollection(g.clone()),
            Self::CircularString(g) => Geometry::CircularString(g.clone()),
            Self::CompoundCurve(g) => Geometry::CompoundCurve(g.clone()),
            Self::CurvePolygon(g) => Geometry::CurvePolygon(g.clone()),
            Self::MultiCurve(g) => Geometry::MultiCurve(g.clone()),
            Self::MultiSurface(g) => Geometry::MultiSurface(g.clone()),
        }
    }

    /// Returns the SRID of this geometry.
    #[inline]
    pub const fn srid(self) -> i32 {
        match self {
            Self::Point(g) => g.srid(),
            Self::LineString(g) => g.srid(),
            Self::LinearRing(g) => g.srid(),
            Self::Polygon(g) => g.srid(),
            Self::MultiPoint(g) => g.srid(),
            Self::MultiLineString(g) => g.srid(),
            Self::MultiPolygon(g) => g.srid(),
            Self::GeometryCollection(g) => g.srid(),
            Self::CircularString(g) => g.srid(),
            Self::CompoundCurve(g) => g.srid(),
            Self::CurvePolygon(g) => g.srid(),
            Self::MultiCurve(g) => g.srid(),
            Self::MultiSurface(g) => g.srid(),
        }
    }

    /// Returns the [`PrecisionModel`] associated with this geometry.
    #[inline]
    pub const fn precision_model(self) -> &'a PrecisionModel {
        match self {
            Self::Point(g) => g.precision_model(),
            Self::LineString(g) => g.precision_model(),
            Self::LinearRing(g) => g.precision_model(),
            Self::Polygon(g) => g.precision_model(),
            Self::MultiPoint(g) => g.precision_model(),
            Self::MultiLineString(g) => g.precision_model(),
            Self::MultiPolygon(g) => g.precision_model(),
            Self::GeometryCollection(g) => g.precision_model(),
            Self::CircularString(g) => g.precision_model(),
            Self::CompoundCurve(g) => g.precision_model(),
            Self::CurvePolygon(g) => g.precision_model(),
            Self::MultiCurve(g) => g.precision_model(),
            Self::MultiSurface(g) => g.precision_model(),
        }
    }

    /// Returns a [`GeometryFactory`] matching this geometry's precision model and SRID.
    #[inline]
    pub const fn factory(self) -> GeometryFactory {
        match self {
            Self::Point(g) => g.factory(),
            Self::LineString(g) => g.factory(),
            Self::LinearRing(g) => g.factory(),
            Self::Polygon(g) => g.factory(),
            Self::MultiPoint(g) => g.factory(),
            Self::MultiLineString(g) => g.factory(),
            Self::MultiPolygon(g) => g.factory(),
            Self::GeometryCollection(g) => g.factory(),
            Self::CircularString(g) => g.factory(),
            Self::CompoundCurve(g) => g.factory(),
            Self::CurvePolygon(g) => g.factory(),
            Self::MultiCurve(g) => g.factory(),
            Self::MultiSurface(g) => g.factory(),
        }
    }

    /// Returns the canonical GEOS type name string.
    #[inline]
    pub const fn geometry_type(self) -> &'static str {
        self.geometry_type_id().type_name()
    }

    /// Returns the [`GeometryTypeId`] of this geometry.
    #[inline]
    pub const fn geometry_type_id(self) -> GeometryTypeId {
        match self {
            Self::Point(_) => GeometryTypeId::Point,
            Self::LineString(_) => GeometryTypeId::LineString,
            Self::LinearRing(_) => GeometryTypeId::LinearRing,
            Self::Polygon(_) => GeometryTypeId::Polygon,
            Self::MultiPoint(_) => GeometryTypeId::MultiPoint,
            Self::MultiLineString(_) => GeometryTypeId::MultiLineString,
            Self::MultiPolygon(_) => GeometryTypeId::MultiPolygon,
            Self::GeometryCollection(_) => GeometryTypeId::GeometryCollection,
            Self::CircularString(_) => GeometryTypeId::CircularString,
            Self::CompoundCurve(_) => GeometryTypeId::CompoundCurve,
            Self::CurvePolygon(_) => GeometryTypeId::CurvePolygon,
            Self::MultiCurve(_) => GeometryTypeId::MultiCurve,
            Self::MultiSurface(_) => GeometryTypeId::MultiSurface,
        }
    }

    /// Returns the [`GeometrySortIndex`] of this geometry.
    #[inline]
    pub(crate) const fn sort_index(self) -> GeometrySortIndex {
        self.geometry_type_id().sort_index()
    }

    /// Returns `true` if this geometry is a collection or multi-geometry type.
    #[inline]
    pub const fn is_collection(self) -> bool {
        self.geometry_type_id().is_collection()
    }

    /// Returns `true` if this geometry contains curved arc components.
    #[inline]
    pub fn has_curved_components(self) -> bool {
        match self {
            Self::CircularString(_) => true,
            Self::CompoundCurve(g) => g.has_curved_components(),
            Self::CurvePolygon(g) => g.has_curved_components(),
            Self::MultiCurve(g) => g.has_curved_components(),
            Self::MultiSurface(g) => g.has_curved_components(),
            Self::GeometryCollection(g) => g.has_curved_components(),
            _ => false,
        }
    }

    /// Returns `true` if this geometry is or contains curved geometry types.
    #[inline]
    pub const fn has_curved_types(self) -> bool {
        match self {
            Self::CircularString(_)
            | Self::CompoundCurve(_)
            | Self::CurvePolygon(_)
            | Self::MultiCurve(_)
            | Self::MultiSurface(_) => true,
            Self::GeometryCollection(g) => g.has_curved_types(),
            _ => false,
        }
    }

    /// Returns `true` if this geometry represents the empty point set.
    #[inline]
    pub fn is_empty(self) -> bool {
        match self {
            Self::Point(g) => g.is_empty(),
            Self::LineString(g) => g.is_empty(),
            Self::LinearRing(g) => g.is_empty(),
            Self::Polygon(g) => g.is_empty(),
            Self::MultiPoint(g) => g.is_empty(),
            Self::MultiLineString(g) => g.is_empty(),
            Self::MultiPolygon(g) => g.is_empty(),
            Self::GeometryCollection(g) => g.is_empty(),
            Self::CircularString(g) => g.is_empty(),
            Self::CompoundCurve(g) => g.is_empty(),
            Self::CurvePolygon(g) => g.is_empty(),
            Self::MultiCurve(g) => g.is_empty(),
            Self::MultiSurface(g) => g.is_empty(),
        }
    }

    /// Returns `true` if this geometry is an axis-aligned rectangular `Polygon`.
    #[inline]
    pub fn is_rectangle(self) -> bool {
        match self {
            Self::Polygon(g) => g.is_rectangle(),
            _ => false,
        }
    }

    /// Returns the topological dimension of this geometry.
    #[inline]
    pub const fn dimension(self) -> Dimension {
        match self {
            Self::Point(g) => g.dimension(),
            Self::LineString(g) => g.dimension(),
            Self::LinearRing(g) => g.dimension(),
            Self::Polygon(g) => g.dimension(),
            Self::MultiPoint(g) => g.dimension(),
            Self::MultiLineString(g) => g.dimension(),
            Self::MultiPolygon(g) => g.dimension(),
            Self::GeometryCollection(g) => g.dimension(),
            Self::CircularString(g) => g.dimension(),
            Self::CompoundCurve(g) => g.dimension(),
            Self::CurvePolygon(g) => g.dimension(),
            Self::MultiCurve(g) => g.dimension(),
            Self::MultiSurface(g) => g.dimension(),
        }
    }

    /// Returns `true` if any component of this geometry has dimension `d`.
    #[inline]
    pub const fn has_dimension(self, d: Dimension) -> bool {
        match self {
            Self::MultiPoint(g) => g.has_dimension(d),
            Self::MultiLineString(g) => g.has_dimension(d),
            Self::MultiPolygon(g) => g.has_dimension(d),
            Self::MultiCurve(g) => g.has_dimension(d),
            Self::MultiSurface(g) => g.has_dimension(d),
            Self::GeometryCollection(g) => g.has_dimension(d),
            _ => self.dimension().as_i32() == d.as_i32(),
        }
    }

    /// Returns `true` if this geometry consists strictly of components having dimension `d`.
    #[inline]
    pub fn is_dimension_strict(self, d: Dimension) -> bool {
        match self {
            Self::MultiPoint(g) => g.is_dimension_strict(d),
            Self::MultiLineString(g) => g.is_dimension_strict(d),
            Self::MultiPolygon(g) => g.is_dimension_strict(d),
            Self::MultiCurve(g) => g.is_dimension_strict(d),
            Self::MultiSurface(g) => g.is_dimension_strict(d),
            Self::GeometryCollection(g) => g.is_dimension_strict(d),
            _ => self.dimension() == d,
        }
    }

    /// Returns `true` if this geometry contains atomic elements of more than one dimension.
    pub fn is_mixed_dimension(self) -> bool {
        let mut base_dim = Dimension::DontCare;
        self.is_mixed_dimension_impl(&mut base_dim)
    }

    fn is_mixed_dimension_impl(self, base_dim: &mut Dimension) -> bool {
        if self.is_collection() {
            for i in 0..self.num_geometries() {
                if let Some(sub) = self.geometry_n(i) {
                    if sub.is_mixed_dimension_impl(base_dim) {
                        return true;
                    }
                }
            }
            false
        } else {
            let dim = self.dimension();
            if *base_dim == Dimension::DontCare {
                *base_dim = dim;
                false
            } else {
                *base_dim != dim
            }
        }
    }

    /// Returns the dimension of this geometry's inherent boundary.
    pub fn boundary_dimension(self) -> Dimension {
        match self {
            Self::Point(g) => g.boundary_dimension(),
            Self::LineString(g) => g.boundary_dimension(),
            Self::LinearRing(g) => g.boundary_dimension(),
            Self::Polygon(g) => g.boundary_dimension(),
            Self::MultiPoint(g) => g.boundary_dimension(),
            Self::MultiLineString(g) => g.boundary_dimension(),
            Self::MultiPolygon(g) => g.boundary_dimension(),
            Self::GeometryCollection(g) => g.boundary_dimension(),
            Self::CircularString(g) => g.boundary_dimension(),
            Self::CompoundCurve(g) => g.boundary_dimension(),
            Self::CurvePolygon(g) => g.boundary_dimension(),
            Self::MultiCurve(g) => g.boundary_dimension(),
            Self::MultiSurface(g) => g.boundary_dimension(),
        }
    }

    /// Returns the coordinate dimension (`2`, `3`, or `4`).
    pub fn coordinate_dimension(self) -> u8 {
        match self {
            Self::Point(g) => g.coordinate_dimension(),
            Self::LineString(g) => g.coordinate_dimension(),
            Self::LinearRing(g) => g.coordinate_dimension(),
            Self::Polygon(g) => g.coordinate_dimension(),
            Self::MultiPoint(g) => g.coordinate_dimension(),
            Self::MultiLineString(g) => g.coordinate_dimension(),
            Self::MultiPolygon(g) => g.coordinate_dimension(),
            Self::GeometryCollection(g) => g.coordinate_dimension(),
            Self::CircularString(g) => g.coordinate_dimension(),
            Self::CompoundCurve(g) => g.coordinate_dimension(),
            Self::CurvePolygon(g) => g.coordinate_dimension(),
            Self::MultiCurve(g) => g.coordinate_dimension(),
            Self::MultiSurface(g) => g.coordinate_dimension(),
        }
    }

    /// Returns `true` if this geometry stores Z ordinates.
    pub fn has_z(self) -> bool {
        match self {
            Self::Point(g) => g.has_z(),
            Self::LineString(g) => g.has_z(),
            Self::LinearRing(g) => g.has_z(),
            Self::Polygon(g) => g.has_z(),
            Self::MultiPoint(g) => g.has_z(),
            Self::MultiLineString(g) => g.has_z(),
            Self::MultiPolygon(g) => g.has_z(),
            Self::GeometryCollection(g) => g.has_z(),
            Self::CircularString(g) => g.has_z(),
            Self::CompoundCurve(g) => g.has_z(),
            Self::CurvePolygon(g) => g.has_z(),
            Self::MultiCurve(g) => g.has_z(),
            Self::MultiSurface(g) => g.has_z(),
        }
    }

    /// Returns `true` if this geometry stores M ordinates.
    pub fn has_m(self) -> bool {
        match self {
            Self::Point(g) => g.has_m(),
            Self::LineString(g) => g.has_m(),
            Self::LinearRing(g) => g.has_m(),
            Self::Polygon(g) => g.has_m(),
            Self::MultiPoint(g) => g.has_m(),
            Self::MultiLineString(g) => g.has_m(),
            Self::MultiPolygon(g) => g.has_m(),
            Self::GeometryCollection(g) => g.has_m(),
            Self::CircularString(g) => g.has_m(),
            Self::CompoundCurve(g) => g.has_m(),
            Self::CurvePolygon(g) => g.has_m(),
            Self::MultiCurve(g) => g.has_m(),
            Self::MultiSurface(g) => g.has_m(),
        }
    }

    /// Returns a 2D vertex of this geometry, or `None` if empty.
    pub fn coordinate(self) -> Option<CoordinateXY> {
        match self {
            Self::Point(g) => g.coordinate(),
            Self::LineString(g) => g.coordinate(),
            Self::LinearRing(g) => g.coordinate(),
            Self::Polygon(g) => g.coordinate(),
            Self::MultiPoint(g) => g.coordinate(),
            Self::MultiLineString(g) => g.coordinate(),
            Self::MultiPolygon(g) => g.coordinate(),
            Self::GeometryCollection(g) => g.coordinate(),
            Self::CircularString(g) => g.coordinate(),
            Self::CompoundCurve(g) => g.coordinate(),
            Self::CurvePolygon(g) => g.coordinate(),
            Self::MultiCurve(g) => g.coordinate(),
            Self::MultiSurface(g) => g.coordinate(),
        }
    }

    /// Returns all vertices of this geometry in a [`CoordinateSequence`].
    pub fn coordinates(self) -> CoordinateSequence {
        match self {
            Self::Point(g) => g.coordinates(),
            Self::LineString(g) => g.coordinates(),
            Self::LinearRing(g) => g.coordinates(),
            Self::Polygon(g) => g.coordinates(),
            Self::MultiPoint(g) => g.coordinates(),
            Self::MultiLineString(g) => g.coordinates(),
            Self::MultiPolygon(g) => g.coordinates(),
            Self::GeometryCollection(g) => g.coordinates(),
            Self::CircularString(g) => g.coordinates(),
            Self::CompoundCurve(g) => g.coordinates(),
            Self::CurvePolygon(g) => g.coordinates(),
            Self::MultiCurve(g) => g.coordinates(),
            Self::MultiSurface(g) => g.coordinates(),
        }
    }

    /// Returns the total vertex count of this geometry.
    pub fn num_points(self) -> usize {
        match self {
            Self::Point(g) => g.num_points(),
            Self::LineString(g) => g.num_points(),
            Self::LinearRing(g) => g.num_points(),
            Self::Polygon(g) => g.num_points(),
            Self::MultiPoint(g) => g.num_points(),
            Self::MultiLineString(g) => g.num_points(),
            Self::MultiPolygon(g) => g.num_points(),
            Self::GeometryCollection(g) => g.num_points(),
            Self::CircularString(g) => g.num_points(),
            Self::CompoundCurve(g) => g.num_points(),
            Self::CurvePolygon(g) => g.num_points(),
            Self::MultiCurve(g) => g.num_points(),
            Self::MultiSurface(g) => g.num_points(),
        }
    }

    /// Returns the number of sub-geometries (`1` for atomic types even when empty; `len()` for collections).
    #[inline]
    pub fn num_geometries(self) -> usize {
        match self {
            Self::Point(_)
            | Self::LineString(_)
            | Self::LinearRing(_)
            | Self::Polygon(_)
            | Self::CircularString(_)
            | Self::CompoundCurve(_)
            | Self::CurvePolygon(_) => 1,
            Self::MultiPoint(g) => g.num_geometries(),
            Self::MultiLineString(g) => g.num_geometries(),
            Self::MultiPolygon(g) => g.num_geometries(),
            Self::MultiCurve(g) => g.num_geometries(),
            Self::MultiSurface(g) => g.num_geometries(),
            Self::GeometryCollection(g) => g.num_geometries(),
        }
    }

    /// Returns a zero-copy [`GeometryRef`] to the `n`-th sub-geometry.
    #[inline]
    pub fn geometry_n(self, n: usize) -> Option<GeometryRef<'a>> {
        match self {
            Self::Point(_)
            | Self::LineString(_)
            | Self::LinearRing(_)
            | Self::Polygon(_)
            | Self::CircularString(_)
            | Self::CompoundCurve(_)
            | Self::CurvePolygon(_) => {
                if n == 0 {
                    Some(self)
                } else {
                    None
                }
            }
            Self::MultiPoint(g) => g.geometry_n(n).map(GeometryRef::Point),
            Self::MultiLineString(g) => g.geometry_n(n).map(GeometryRef::LineString),
            Self::MultiPolygon(g) => g.geometry_n(n).map(GeometryRef::Polygon),
            Self::MultiCurve(g) => g.geometry_n(n).map(|c| c.as_ref().as_geometry_ref()),
            Self::MultiSurface(g) => g.geometry_n(n).map(|s| s.as_ref().as_geometry_ref()),
            Self::GeometryCollection(g) => g.geometry_n_ref(n),
        }
    }

    /// Returns a zero-copy iterator over the sub-geometries of `self`.
    #[inline]
    pub fn geometries(self) -> GeometryIter<'a> {
        let len = self.num_geometries();
        GeometryIter {
            geom: self,
            front: 0,
            back: len,
        }
    }

    /// Returns the cached bounding [`Envelope`] (null if empty).
    #[inline]
    pub const fn envelope_internal(self) -> &'a Envelope {
        match self {
            Self::Point(g) => g.envelope_internal(),
            Self::LineString(g) => g.envelope_internal(),
            Self::LinearRing(g) => g.envelope_internal(),
            Self::Polygon(g) => g.envelope_internal(),
            Self::MultiPoint(g) => g.envelope_internal(),
            Self::MultiLineString(g) => g.envelope_internal(),
            Self::MultiPolygon(g) => g.envelope_internal(),
            Self::GeometryCollection(g) => g.envelope_internal(),
            Self::CircularString(g) => g.envelope_internal(),
            Self::CompoundCurve(g) => g.envelope_internal(),
            Self::CurvePolygon(g) => g.envelope_internal(),
            Self::MultiCurve(g) => g.envelope_internal(),
            Self::MultiSurface(g) => g.envelope_internal(),
        }
    }

    /// Returns the bounding box of this geometry as a [`Geometry`].
    pub fn envelope(self) -> Geometry {
        self.factory().to_geometry(self.envelope_internal())
    }

    /// Returns the topological boundary of this geometry under the default OGC SFS (Mod-2) rule.
    pub fn boundary(self) -> GeosResult<Geometry> {
        self.boundary_with_rule(BoundaryNodeRule::OGC_SFS)
    }

    /// Returns the topological boundary of this geometry under `rule`.
    pub fn boundary_with_rule(self, rule: BoundaryNodeRule) -> GeosResult<Geometry> {
        match self {
            Self::Point(g) => Ok(g.boundary()),
            Self::LineString(g) => Ok(g.boundary_with_rule(rule)),
            Self::LinearRing(g) => Ok(g.boundary_with_rule(rule)),
            Self::Polygon(g) => Ok(g.boundary()),
            Self::MultiPoint(g) => Ok(g.boundary()),
            Self::MultiLineString(g) => Ok(g.boundary_with_rule(rule)),
            Self::MultiPolygon(g) => Ok(g.boundary()),
            Self::GeometryCollection(g) => g.boundary(),
            Self::CircularString(g) => Ok(g.boundary_with_rule(rule)),
            Self::CompoundCurve(g) => Ok(g.boundary_with_rule(rule)),
            Self::CurvePolygon(g) => Ok(g.boundary()),
            Self::MultiCurve(g) => Ok(g.boundary_with_rule(rule)),
            Self::MultiSurface(g) => Ok(g.boundary()),
        }
    }

    /// Returns the 2D planar area of this geometry.
    pub fn area(self) -> f64 {
        match self {
            Self::Polygon(g) => g.area(),
            Self::CurvePolygon(g) => g.area(),
            Self::MultiPolygon(g) => g.area(),
            Self::MultiSurface(g) => g.area(),
            Self::GeometryCollection(g) => g.area(),
            _ => 0.0,
        }
    }

    /// Returns the 2D planar length (or perimeter for areal types).
    pub fn length(self) -> f64 {
        match self {
            Self::LineString(g) => g.length(),
            Self::LinearRing(g) => g.length(),
            Self::Polygon(g) => g.length(),
            Self::MultiLineString(g) => g.length(),
            Self::MultiPolygon(g) => g.length(),
            Self::CircularString(g) => g.length(),
            Self::CompoundCurve(g) => g.length(),
            Self::CurvePolygon(g) => g.length(),
            Self::MultiCurve(g) => g.length(),
            Self::MultiSurface(g) => g.length(),
            Self::GeometryCollection(g) => g.length(),
            Self::Point(_) | Self::MultiPoint(_) => 0.0,
        }
    }

    /// Returns a linearized owned copy of this geometry according to `params`.
    pub fn linearized(self, params: &CurveToLineParams) -> GeosResult<Geometry> {
        match self {
            Self::Point(g) => Ok(Geometry::Point(g.clone())),
            Self::LineString(g) => Ok(Geometry::LineString(g.clone())),
            Self::LinearRing(g) => Ok(Geometry::LinearRing(g.clone())),
            Self::Polygon(g) => Ok(Geometry::Polygon(g.clone())),
            Self::MultiPoint(g) => Ok(Geometry::MultiPoint(g.clone())),
            Self::MultiLineString(g) => Ok(Geometry::MultiLineString(g.clone())),
            Self::MultiPolygon(g) => Ok(Geometry::MultiPolygon(g.clone())),
            Self::GeometryCollection(g) => Ok(Geometry::GeometryCollection(g.linearized(params)?)),
            Self::CircularString(g) => Ok(Geometry::LineString(g.linearized(params))),
            Self::CompoundCurve(g) => Ok(Geometry::LineString(g.linearized(params))),
            Self::CurvePolygon(g) => Ok(Geometry::Polygon(g.linearized(params)?)),
            Self::MultiCurve(g) => Ok(Geometry::MultiLineString(g.linearized(params))),
            Self::MultiSurface(g) => Ok(Geometry::MultiPolygon(g.linearized(params)?)),
        }
    }

    /// Returns a reversed owned copy of this geometry.
    pub fn reverse(self) -> Geometry {
        match self {
            Self::Point(g) => Geometry::Point(g.reverse()),
            Self::LineString(g) => Geometry::LineString(g.reverse()),
            Self::LinearRing(g) => Geometry::LinearRing(g.reverse()),
            Self::Polygon(g) => Geometry::Polygon(g.reverse()),
            Self::MultiPoint(g) => Geometry::MultiPoint(g.reverse()),
            Self::MultiLineString(g) => Geometry::MultiLineString(g.reverse()),
            Self::MultiPolygon(g) => Geometry::MultiPolygon(g.reverse()),
            Self::GeometryCollection(g) => Geometry::GeometryCollection(g.reverse()),
            Self::CircularString(g) => Geometry::CircularString(g.reverse()),
            Self::CompoundCurve(g) => Geometry::CompoundCurve(g.reverse()),
            Self::CurvePolygon(g) => Geometry::CurvePolygon(g.reverse()),
            Self::MultiCurve(g) => Geometry::MultiCurve(g.reverse()),
            Self::MultiSurface(g) => Geometry::MultiSurface(g.reverse()),
        }
    }

    /// Tests 2D structural equality within `tolerance`.
    pub fn equals_exact(self, other: GeometryRef<'_>, tolerance: f64) -> bool {
        match (self, other) {
            (Self::Point(a), GeometryRef::Point(b)) => a.equals_exact(b, tolerance),
            (Self::LineString(a), GeometryRef::LineString(b)) => a.equals_exact(b, tolerance),
            (Self::LinearRing(a), GeometryRef::LinearRing(b)) => a.equals_exact(b, tolerance),
            (Self::Polygon(a), GeometryRef::Polygon(b)) => a.equals_exact(b, tolerance),
            (Self::MultiPoint(a), GeometryRef::MultiPoint(b)) => a.equals_exact(b, tolerance),
            (Self::MultiLineString(a), GeometryRef::MultiLineString(b)) => {
                a.equals_exact(b, tolerance)
            }
            (Self::MultiPolygon(a), GeometryRef::MultiPolygon(b)) => a.equals_exact(b, tolerance),
            (Self::GeometryCollection(a), GeometryRef::GeometryCollection(b)) => {
                a.equals_exact(b, tolerance)
            }
            (Self::CircularString(a), GeometryRef::CircularString(b)) => {
                a.equals_exact(b, tolerance)
            }
            (Self::CompoundCurve(a), GeometryRef::CompoundCurve(b)) => a.equals_exact(b, tolerance),
            (Self::CurvePolygon(a), GeometryRef::CurvePolygon(b)) => a.equals_exact(b, tolerance),
            (Self::MultiCurve(a), GeometryRef::MultiCurve(b)) => a.equals_exact(b, tolerance),
            (Self::MultiSurface(a), GeometryRef::MultiSurface(b)) => a.equals_exact(b, tolerance),
            _ => false,
        }
    }

    /// Tests strict equality across all active dimensions.
    pub fn equals_identical(self, other: GeometryRef<'_>) -> bool {
        match (self, other) {
            (Self::Point(a), GeometryRef::Point(b)) => a.equals_identical(b),
            (Self::LineString(a), GeometryRef::LineString(b)) => a.equals_identical(b),
            (Self::LinearRing(a), GeometryRef::LinearRing(b)) => a.equals_identical(b),
            (Self::Polygon(a), GeometryRef::Polygon(b)) => a.equals_identical(b),
            (Self::MultiPoint(a), GeometryRef::MultiPoint(b)) => a.equals_identical(b),
            (Self::MultiLineString(a), GeometryRef::MultiLineString(b)) => a.equals_identical(b),
            (Self::MultiPolygon(a), GeometryRef::MultiPolygon(b)) => a.equals_identical(b),
            (Self::GeometryCollection(a), GeometryRef::GeometryCollection(b)) => {
                a.equals_identical(b)
            }
            (Self::CircularString(a), GeometryRef::CircularString(b)) => a.equals_identical(b),
            (Self::CompoundCurve(a), GeometryRef::CompoundCurve(b)) => a.equals_identical(b),
            (Self::CurvePolygon(a), GeometryRef::CurvePolygon(b)) => a.equals_identical(b),
            (Self::MultiCurve(a), GeometryRef::MultiCurve(b)) => a.equals_identical(b),
            (Self::MultiSurface(a), GeometryRef::MultiSurface(b)) => a.equals_identical(b),
            _ => false,
        }
    }

    /// Compares this geometry against `other` returning a total [`Ordering`].
    pub fn cmp_geom(self, other: GeometryRef<'_>) -> Ordering {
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
            (Self::Point(a), GeometryRef::Point(b)) => a.cmp_geom(b),
            (Self::LineString(a), GeometryRef::LineString(b)) => a.cmp_geom(b),
            (Self::LinearRing(a), GeometryRef::LinearRing(b)) => a.cmp_geom(b),
            (Self::Polygon(a), GeometryRef::Polygon(b)) => a.cmp_geom(b),
            (Self::MultiPoint(a), GeometryRef::MultiPoint(b)) => a.cmp_geom(b),
            (Self::MultiLineString(a), GeometryRef::MultiLineString(b)) => a.cmp_geom(b),
            (Self::MultiPolygon(a), GeometryRef::MultiPolygon(b)) => a.cmp_geom(b),
            (Self::GeometryCollection(a), GeometryRef::GeometryCollection(b)) => a.cmp_geom(b),
            (Self::CircularString(a), GeometryRef::CircularString(b)) => a.cmp_geom(b),
            (Self::CompoundCurve(a), GeometryRef::CompoundCurve(b)) => a.cmp_geom(b),
            (Self::CurvePolygon(a), GeometryRef::CurvePolygon(b)) => a.cmp_geom(b),
            (Self::MultiCurve(a), GeometryRef::MultiCurve(b)) => a.cmp_geom(b),
            (Self::MultiSurface(a), GeometryRef::MultiSurface(b)) => a.cmp_geom(b),
            _ => unreachable!("matching sort_index implies matching variant"),
        }
    }

    /// Applies a read-only [`CoordinateFilter`] across all coordinates of this geometry.
    pub(crate) fn apply_ro(self, filter: &mut (impl CoordinateFilter + ?Sized)) {
        match self {
            Self::Point(g) => g.apply_ro(filter),
            Self::LineString(g) => g.apply_ro(filter),
            Self::LinearRing(g) => g.apply_ro(filter),
            Self::Polygon(g) => g.apply_ro(filter),
            Self::MultiPoint(g) => g.apply_ro(filter),
            Self::MultiLineString(g) => g.apply_ro(filter),
            Self::MultiPolygon(g) => g.apply_ro(filter),
            Self::GeometryCollection(g) => g.apply_ro(filter),
            Self::CircularString(g) => g.apply_ro(filter),
            Self::CompoundCurve(g) => g.apply_ro(filter),
            Self::CurvePolygon(g) => g.apply_ro(filter),
            Self::MultiCurve(g) => g.apply_ro(filter),
            Self::MultiSurface(g) => g.apply_ro(filter),
        }
    }

    /// Applies a read-only [`CoordinateSequenceFilter`] across all coordinate sequences.
    pub(crate) fn apply_sequence_ro(self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        match self {
            Self::Point(g) => g.apply_sequence_ro(filter),
            Self::LineString(g) => g.apply_sequence_ro(filter),
            Self::LinearRing(g) => g.apply_sequence_ro(filter),
            Self::Polygon(g) => g.apply_sequence_ro(filter),
            Self::MultiPoint(g) => g.apply_sequence_ro(filter),
            Self::MultiLineString(g) => g.apply_sequence_ro(filter),
            Self::MultiPolygon(g) => g.apply_sequence_ro(filter),
            Self::GeometryCollection(g) => g.apply_sequence_ro(filter),
            Self::CircularString(g) => g.apply_sequence_ro(filter),
            Self::CompoundCurve(g) => g.apply_sequence_ro(filter),
            Self::CurvePolygon(g) => g.apply_sequence_ro(filter),
            Self::MultiCurve(g) => g.apply_sequence_ro(filter),
            Self::MultiSurface(g) => g.apply_sequence_ro(filter),
        }
    }
}

// ============================================================================
// Conversions
// ============================================================================

impl From<Point> for Geometry {
    #[inline]
    fn from(value: Point) -> Self {
        Self::Point(value)
    }
}

impl From<LineString> for Geometry {
    #[inline]
    fn from(value: LineString) -> Self {
        Self::LineString(value)
    }
}

impl From<LinearRing> for Geometry {
    #[inline]
    fn from(value: LinearRing) -> Self {
        Self::LinearRing(value)
    }
}

impl From<Polygon> for Geometry {
    #[inline]
    fn from(value: Polygon) -> Self {
        Self::Polygon(value)
    }
}

impl From<MultiPoint> for Geometry {
    #[inline]
    fn from(value: MultiPoint) -> Self {
        Self::MultiPoint(value)
    }
}

impl From<MultiLineString> for Geometry {
    #[inline]
    fn from(value: MultiLineString) -> Self {
        Self::MultiLineString(value)
    }
}

impl From<MultiPolygon> for Geometry {
    #[inline]
    fn from(value: MultiPolygon) -> Self {
        Self::MultiPolygon(value)
    }
}

impl From<GeometryCollection> for Geometry {
    #[inline]
    fn from(value: GeometryCollection) -> Self {
        Self::GeometryCollection(value)
    }
}

impl From<CircularString> for Geometry {
    #[inline]
    fn from(value: CircularString) -> Self {
        Self::CircularString(value)
    }
}

impl From<CompoundCurve> for Geometry {
    #[inline]
    fn from(value: CompoundCurve) -> Self {
        Self::CompoundCurve(value)
    }
}

impl From<CurvePolygon> for Geometry {
    #[inline]
    fn from(value: CurvePolygon) -> Self {
        Self::CurvePolygon(value)
    }
}

impl From<MultiCurve> for Geometry {
    #[inline]
    fn from(value: MultiCurve) -> Self {
        Self::MultiCurve(value)
    }
}

impl From<MultiSurface> for Geometry {
    #[inline]
    fn from(value: MultiSurface) -> Self {
        Self::MultiSurface(value)
    }
}

impl From<SimpleCurve> for Geometry {
    #[inline]
    fn from(value: SimpleCurve) -> Self {
        match value {
            SimpleCurve::LineString(g) => Self::LineString(g),
            SimpleCurve::LinearRing(g) => Self::LinearRing(g),
            SimpleCurve::CircularString(g) => Self::CircularString(g),
        }
    }
}

impl From<Curve> for Geometry {
    #[inline]
    fn from(value: Curve) -> Self {
        match value {
            Curve::LineString(g) => Self::LineString(g),
            Curve::LinearRing(g) => Self::LinearRing(g),
            Curve::CircularString(g) => Self::CircularString(g),
            Curve::CompoundCurve(g) => Self::CompoundCurve(g),
        }
    }
}

impl From<Surface> for Geometry {
    #[inline]
    fn from(value: Surface) -> Self {
        match value {
            Surface::Polygon(g) => Self::Polygon(g),
            Surface::CurvePolygon(g) => Self::CurvePolygon(g),
        }
    }
}

macro_rules! impl_try_from_geometry {
    ($ty:ty, $variant:ident, $expected:literal) => {
        impl TryFrom<Geometry> for $ty {
            type Error = GeosError;

            #[inline]
            fn try_from(value: Geometry) -> GeosResult<Self> {
                match value {
                    Geometry::$variant(g) => Ok(g),
                    other => Err(GeosError::illegal_argument(format!(
                        "Expected {}, got {}",
                        $expected,
                        other.geometry_type()
                    ))),
                }
            }
        }
    };
}

impl_try_from_geometry!(Point, Point, "Point");
impl_try_from_geometry!(LineString, LineString, "LineString");
impl_try_from_geometry!(LinearRing, LinearRing, "LinearRing");
impl_try_from_geometry!(Polygon, Polygon, "Polygon");
impl_try_from_geometry!(MultiPoint, MultiPoint, "MultiPoint");
impl_try_from_geometry!(MultiLineString, MultiLineString, "MultiLineString");
impl_try_from_geometry!(MultiPolygon, MultiPolygon, "MultiPolygon");
impl_try_from_geometry!(GeometryCollection, GeometryCollection, "GeometryCollection");
impl_try_from_geometry!(CircularString, CircularString, "CircularString");
impl_try_from_geometry!(CompoundCurve, CompoundCurve, "CompoundCurve");
impl_try_from_geometry!(CurvePolygon, CurvePolygon, "CurvePolygon");
impl_try_from_geometry!(MultiCurve, MultiCurve, "MultiCurve");
impl_try_from_geometry!(MultiSurface, MultiSurface, "MultiSurface");

macro_rules! impl_into_geometry_variant {
    ($( $method:ident => $variant:ident ($ty:ty); )*) => {
        impl Geometry {
            $(
                #[doc = concat!("Unwraps this geometry into a [`", stringify!($ty), "`], returning `Err(self)` if it is another variant.")]
                #[inline]
                #[allow(clippy::result_large_err)]
                pub fn $method(self) -> Result<$ty, Self> {
                    match self {
                        Self::$variant(g) => Ok(g),
                        other => Err(other),
                    }
                }
            )*
        }
    };
}

impl_into_geometry_variant! {
    into_point => Point(Point);
    into_line_string => LineString(LineString);
    into_linear_ring => LinearRing(LinearRing);
    into_polygon => Polygon(Polygon);
    into_multi_point => MultiPoint(MultiPoint);
    into_multi_line_string => MultiLineString(MultiLineString);
    into_multi_polygon => MultiPolygon(MultiPolygon);
    into_geometry_collection => GeometryCollection(GeometryCollection);
    into_circular_string => CircularString(CircularString);
    into_compound_curve => CompoundCurve(CompoundCurve);
    into_curve_polygon => CurvePolygon(CurvePolygon);
    into_multi_curve => MultiCurve(MultiCurve);
    into_multi_surface => MultiSurface(MultiSurface);
}

impl fmt::Display for Geometry {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&crate::io::WktWriter::new().write(self))
    }
}

impl fmt::Display for GeometryRef<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&crate::io::WktWriter::new().write_ref(*self))
    }
}

macro_rules! impl_display_concrete_geom {
    ($($ty:ty),* $(,)?) => {
        $(
            impl fmt::Display for $ty {
                fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                    f.write_str(&crate::io::WktWriter::new().write_ref(self.as_geometry_ref()))
                }
            }
        )*
    };
}

impl_display_concrete_geom!(
    Point,
    LineString,
    LinearRing,
    Polygon,
    MultiPoint,
    MultiLineString,
    MultiPolygon,
    GeometryCollection,
    CircularString,
    CompoundCurve,
    CurvePolygon,
    MultiCurve,
    MultiSurface,
);

impl FromStr for Geometry {
    type Err = GeosError;

    #[inline]
    fn from_str(s: &str) -> GeosResult<Self> {
        crate::io::WktReader::new().read(s)
    }
}

// ============================================================================
// Sub-Geometry Iterator (GeometryIter)
// ============================================================================

/// Zero-copy double-ended iterator over sub-geometries of a [`Geometry`] or [`GeometryRef`].
#[derive(Debug, Clone)]
pub struct GeometryIter<'a> {
    geom: GeometryRef<'a>,
    front: usize,
    back: usize,
}

impl<'a> Iterator for GeometryIter<'a> {
    type Item = GeometryRef<'a>;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if self.front >= self.back {
            return None;
        }
        let idx = self.front;
        self.front += 1;
        self.geom.geometry_n(idx)
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        let rem = self.back.saturating_sub(self.front);
        (rem, Some(rem))
    }
}

impl DoubleEndedIterator for GeometryIter<'_> {
    #[inline]
    fn next_back(&mut self) -> Option<Self::Item> {
        if self.front >= self.back {
            return None;
        }
        self.back -= 1;
        self.geom.geometry_n(self.back)
    }
}

impl ExactSizeIterator for GeometryIter<'_> {}
impl FusedIterator for GeometryIter<'_> {}

// ============================================================================
// Sealed AsGeometryRef Trait (Zero-Copy Geometry Argument Ergonomics)
// ============================================================================

mod sealed_as_geom_ref {
    pub trait Sealed {}
}

/// Sealed trait implemented by [`Geometry`], [`GeometryRef`], and all concrete geometry
/// types (`Point`, `LineString`, `Polygon`, `Multi*`, curved types, etc.) plus a blanket
/// impl for `&T`, so binary spatial operations can borrow any geometry type or sub-geometry
/// reference (including `&Geometry`, `&Point`, `&&Geometry`, `&GeometryRef`) cleanly.
///
/// Predicates, DE-9IM, prepared-geometry queries, `StrTree` queries, structural equality,
/// and Euclidean distance operate zero-copy via [`GeometryRef`]. Overlay and construction
/// operations that internally require `&Geometry` borrow `&Geometry` zero-copy and clone
/// only when given a non-`Geometry` concrete wrapper.
pub trait AsGeometryRef: sealed_as_geom_ref::Sealed {
    /// Returns a zero-copy [`GeometryRef`] view of `self`.
    fn as_geometry_ref(&self) -> GeometryRef<'_>;

    /// Borrows `self` as a [`Geometry`] when possible, cloning only for non-`Geometry`
    /// concrete/borrowed wrappers when invoking an operation that requires `&Geometry`.
    #[doc(hidden)]
    #[inline]
    fn as_geometry_cow(&self) -> Cow<'_, Geometry> {
        Cow::Owned(self.as_geometry_ref().to_owned_geometry())
    }
}

impl<T: AsGeometryRef + ?Sized> sealed_as_geom_ref::Sealed for &T {}
impl<T: AsGeometryRef + ?Sized> AsGeometryRef for &T {
    #[inline]
    fn as_geometry_ref(&self) -> GeometryRef<'_> {
        (**self).as_geometry_ref()
    }

    #[inline]
    fn as_geometry_cow(&self) -> Cow<'_, Geometry> {
        (**self).as_geometry_cow()
    }
}

impl sealed_as_geom_ref::Sealed for Geometry {}
impl AsGeometryRef for Geometry {
    #[inline]
    fn as_geometry_ref(&self) -> GeometryRef<'_> {
        self.as_ref()
    }

    #[inline]
    fn as_geometry_cow(&self) -> Cow<'_, Geometry> {
        Cow::Borrowed(self)
    }
}

impl sealed_as_geom_ref::Sealed for Cow<'_, Geometry> {}
impl AsGeometryRef for Cow<'_, Geometry> {
    #[inline]
    fn as_geometry_ref(&self) -> GeometryRef<'_> {
        self.as_ref().as_ref()
    }

    #[inline]
    fn as_geometry_cow(&self) -> Cow<'_, Geometry> {
        Cow::Borrowed(self.as_ref())
    }
}

impl sealed_as_geom_ref::Sealed for GeometryRef<'_> {}
impl AsGeometryRef for GeometryRef<'_> {
    #[inline]
    fn as_geometry_ref(&self) -> GeometryRef<'_> {
        *self
    }
}

macro_rules! impl_as_geometry_ref {
    ($ty:ty, $variant:ident) => {
        impl sealed_as_geom_ref::Sealed for $ty {}
        impl AsGeometryRef for $ty {
            #[inline]
            fn as_geometry_ref(&self) -> GeometryRef<'_> {
                GeometryRef::$variant(self)
            }
        }
    };
}

impl_as_geometry_ref!(Point, Point);
impl_as_geometry_ref!(LineString, LineString);
impl_as_geometry_ref!(LinearRing, LinearRing);
impl_as_geometry_ref!(Polygon, Polygon);
impl_as_geometry_ref!(MultiPoint, MultiPoint);
impl_as_geometry_ref!(MultiLineString, MultiLineString);
impl_as_geometry_ref!(MultiPolygon, MultiPolygon);
impl_as_geometry_ref!(GeometryCollection, GeometryCollection);
impl_as_geometry_ref!(CircularString, CircularString);
impl_as_geometry_ref!(CompoundCurve, CompoundCurve);
impl_as_geometry_ref!(CurvePolygon, CurvePolygon);
impl_as_geometry_ref!(MultiCurve, MultiCurve);
impl_as_geometry_ref!(MultiSurface, MultiSurface);

impl sealed_as_geom_ref::Sealed for SimpleCurve {}
impl AsGeometryRef for SimpleCurve {
    #[inline]
    fn as_geometry_ref(&self) -> GeometryRef<'_> {
        self.as_ref().as_geometry_ref()
    }
}

impl sealed_as_geom_ref::Sealed for SimpleCurveRef<'_> {}
impl AsGeometryRef for SimpleCurveRef<'_> {
    #[inline]
    fn as_geometry_ref(&self) -> GeometryRef<'_> {
        SimpleCurveRef::as_geometry_ref(*self)
    }
}

impl sealed_as_geom_ref::Sealed for Curve {}
impl AsGeometryRef for Curve {
    #[inline]
    fn as_geometry_ref(&self) -> GeometryRef<'_> {
        self.as_ref().as_geometry_ref()
    }
}

impl sealed_as_geom_ref::Sealed for CurveRef<'_> {}
impl AsGeometryRef for CurveRef<'_> {
    #[inline]
    fn as_geometry_ref(&self) -> GeometryRef<'_> {
        CurveRef::as_geometry_ref(*self)
    }
}

impl sealed_as_geom_ref::Sealed for Surface {}
impl AsGeometryRef for Surface {
    #[inline]
    fn as_geometry_ref(&self) -> GeometryRef<'_> {
        self.as_ref().as_geometry_ref()
    }
}

impl sealed_as_geom_ref::Sealed for SurfaceRef<'_> {}
impl AsGeometryRef for SurfaceRef<'_> {
    #[inline]
    fn as_geometry_ref(&self) -> GeometryRef<'_> {
        SurfaceRef::as_geometry_ref(*self)
    }
}

// ============================================================================
// Shared coordinate equality & total 2D comparison helpers
// ============================================================================

/// Compares two 2D coordinates within `tolerance` matching GEOS `Geometry::equal`.
///
/// - When `tolerance == 0.0`: exact 2D equality (`a.x == b.x && a.y == b.y`).
/// - Otherwise: Euclidean 2D distance `a.distance(&b) <= tolerance`.
#[inline]
pub fn equal_coords(a: CoordinateXY, b: CoordinateXY, tolerance: f64) -> bool {
    if tolerance == 0.0 {
        a == b
    } else {
        a.distance(&b) <= tolerance
    }
}

/// Total 2D lexicographic ordering identical to `CoordinateXY::compare_to` on all non-NaN
/// values (treating `-0.0 == +0.0`), while ordering `NaN` consistently after non-NaN values
/// so `slice::sort_by` can never panic on degenerate NaN inputs.
#[inline]
pub(crate) fn cmp_coord_2d(a: CoordinateXY, b: CoordinateXY) -> Ordering {
    match cmp_f64_geos(a.x, b.x) {
        Ordering::Equal => cmp_f64_geos(a.y, b.y),
        ord => ord,
    }
}

#[inline]
fn cmp_f64_geos(a: f64, b: f64) -> Ordering {
    match (a.is_nan(), b.is_nan()) {
        (true, true) => Ordering::Equal,
        (true, false) => Ordering::Greater,
        (false, true) => Ordering::Less,
        (false, false) => {
            if a < b {
                Ordering::Less
            } else if a > b {
                Ordering::Greater
            } else {
                Ordering::Equal
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::constants::{GEOS_JTS_PORT, GEOS_VERSION};
    use crate::core::Coordinate;

    fn assert_send_sync<T: Send + Sync>() {}

    #[test]
    fn all_geometry_types_are_send_sync() {
        assert_send_sync::<Point>();
        assert_send_sync::<LineString>();
        assert_send_sync::<LinearRing>();
        assert_send_sync::<Polygon>();
        assert_send_sync::<MultiPoint>();
        assert_send_sync::<MultiLineString>();
        assert_send_sync::<MultiPolygon>();
        assert_send_sync::<GeometryCollection>();
        assert_send_sync::<crate::geom::CircularArc>();
        assert_send_sync::<CircularString>();
        assert_send_sync::<CompoundCurve>();
        assert_send_sync::<CurvePolygon>();
        assert_send_sync::<MultiCurve>();
        assert_send_sync::<MultiSurface>();
        assert_send_sync::<SimpleCurve>();
        assert_send_sync::<Curve>();
        assert_send_sync::<Surface>();
        assert_send_sync::<Geometry>();
        assert_send_sync::<GeometryFactory>();
    }

    #[test]
    fn type_id_and_sort_index_match_geos_3_15() {
        assert_eq!(GEOS_VERSION, "3.15.1");
        assert_eq!(GEOS_JTS_PORT, "1.20.0");

        let all = [
            (GeometryTypeId::Point, 0, "Point", false, false),
            (GeometryTypeId::LineString, 1, "LineString", false, false),
            (GeometryTypeId::LinearRing, 2, "LinearRing", false, false),
            (GeometryTypeId::Polygon, 3, "Polygon", false, false),
            (GeometryTypeId::MultiPoint, 4, "MultiPoint", true, false),
            (
                GeometryTypeId::MultiLineString,
                5,
                "MultiLineString",
                true,
                false,
            ),
            (GeometryTypeId::MultiPolygon, 6, "MultiPolygon", true, false),
            (
                GeometryTypeId::GeometryCollection,
                7,
                "GeometryCollection",
                true,
                false,
            ),
            (
                GeometryTypeId::CircularString,
                8,
                "CircularString",
                false,
                true,
            ),
            (
                GeometryTypeId::CompoundCurve,
                9,
                "CompoundCurve",
                false,
                true,
            ),
            (
                GeometryTypeId::CurvePolygon,
                10,
                "CurvePolygon",
                false,
                true,
            ),
            (GeometryTypeId::MultiCurve, 11, "MultiCurve", true, true),
            (GeometryTypeId::MultiSurface, 12, "MultiSurface", true, true),
        ];

        for (tid, num, name, is_coll, is_curved) in all {
            assert_eq!(tid.as_i32(), num);
            assert_eq!(GeometryTypeId::from_i32(num), Some(tid));
            assert_eq!(tid.type_name(), name);
            assert_eq!(tid.to_string(), name);
            assert_eq!(tid.is_collection(), is_coll);
            assert_eq!(tid.is_curved(), is_curved);
        }
        assert_eq!(GeometryTypeId::from_i32(99), None);

        // Sort index order: Point < MultiPoint < LineString < LinearRing < MultiLineString < ...
        assert!(GeometrySortIndex::Point < GeometrySortIndex::MultiPoint);
        assert!(GeometrySortIndex::MultiPoint < GeometrySortIndex::LineString);
        assert!(GeometrySortIndex::LineString < GeometrySortIndex::LinearRing);
        assert!(GeometrySortIndex::LinearRing < GeometrySortIndex::MultiLineString);
        assert!(GeometrySortIndex::MultiLineString < GeometrySortIndex::Polygon);
        assert!(GeometrySortIndex::Polygon < GeometrySortIndex::MultiPolygon);
        assert!(GeometrySortIndex::MultiPolygon < GeometrySortIndex::GeometryCollection);
        assert!(GeometrySortIndex::GeometryCollection < GeometrySortIndex::CircularString);
        assert!(GeometrySortIndex::CircularString < GeometrySortIndex::CompoundCurve);
        assert!(GeometrySortIndex::CompoundCurve < GeometrySortIndex::CurvePolygon);
        assert!(GeometrySortIndex::CurvePolygon < GeometrySortIndex::MultiCurve);
        assert!(GeometrySortIndex::MultiCurve < GeometrySortIndex::MultiSurface);

        assert_eq!(
            GeometryTypeId::Point.multi_type_id(),
            GeometryTypeId::MultiPoint
        );
        assert_eq!(
            GeometryTypeId::LineString.multi_type_id(),
            GeometryTypeId::MultiLineString
        );
        assert_eq!(
            GeometryTypeId::LinearRing.multi_type_id(),
            GeometryTypeId::LinearRing
        );
        assert_eq!(
            GeometryTypeId::Polygon.multi_type_id(),
            GeometryTypeId::MultiPolygon
        );
        assert_eq!(
            GeometryTypeId::CircularString.multi_type_id(),
            GeometryTypeId::MultiCurve
        );
        assert_eq!(
            GeometryTypeId::CompoundCurve.multi_type_id(),
            GeometryTypeId::MultiCurve
        );
        assert_eq!(
            GeometryTypeId::CurvePolygon.multi_type_id(),
            GeometryTypeId::MultiSurface
        );
    }

    #[test]
    fn geometry_enum_cross_type_compare_equals_and_metadata() {
        let gf = GeometryFactory::new();
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        let empty_pt: Geometry = gf.create_empty_point(false, false).into();
        let ring_seq = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(1.0, 1.0),
            CoordinateXY::new(0.0, 0.0),
        ]);
        let ls: Geometry = gf.create_line_string(ring_seq.clone()).unwrap().into();
        let lr: Geometry = gf.create_linear_ring(ring_seq).unwrap().into();

        // Empty atomic geometries still report num_geometries == 1
        assert_eq!(empty_pt.num_geometries(), 1);
        assert!(empty_pt.geometry_n(0).is_some());
        assert!(empty_pt.geometry_n(1).is_none());

        // LineString and LinearRing are NOT equivalent classes
        assert!(!ls.equals_exact(&lr, 0.0));
        assert!(!ls.equals_identical(&lr));
        assert_eq!(ls.cmp_geom(&lr), Ordering::Less);
        assert_eq!(pt.cmp_geom(&ls), Ordering::Less);

        // check_not_geometry_collection
        assert!(pt.check_not_geometry_collection().is_ok());
        let mp: Geometry = gf.create_empty_multi_point().into();
        assert!(mp.check_not_geometry_collection().is_ok());
        let gc: Geometry = gf.create_empty_geometry_collection().into();
        assert!(gc.check_not_geometry_collection().is_err());

        // NaN coordinates normalize/sort without panicking
        let mut nan_mp: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xyz(Coordinate::new(f64::NAN, 0.0)),
                gf.create_point_xy(CoordinateXY::new(1.0, 2.0)),
                gf.create_point_xy(CoordinateXY::new(f64::NAN, f64::NAN)),
            ])
            .into();
        nan_mp.normalize();
        assert_eq!(nan_mp.num_geometries(), 3);
    }
}
