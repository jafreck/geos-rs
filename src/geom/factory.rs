//! Geometry factory (`geos::geom::GeometryFactory`) matching GEOS 3.15.1
//! (`include/geos/geom/GeometryFactory.h` and `src/geom/GeometryFactory.cpp`).

use std::sync::Arc;

use crate::core::{
    Coord, Coordinate, CoordinateSequence, CoordinateType, CoordinateXY, CoordinateXYM,
    CoordinateXYZM, Envelope, GeosError, GeosResult, PrecisionModel,
};

use crate::geom::circular_string::CircularString;
use crate::geom::collection::{GeometryCollection, MultiLineString, MultiPoint, MultiPolygon};
use crate::geom::compound_curve::CompoundCurve;
use crate::geom::curve::{Curve, SimpleCurve};
use crate::geom::curve_polygon::CurvePolygon;
use crate::geom::geometry::{Geometry, GeometryTypeId};
use crate::geom::line_string::LineString;
use crate::geom::linear_ring::LinearRing;
use crate::geom::multi_curve::MultiCurve;
use crate::geom::multi_surface::MultiSurface;
use crate::geom::point::Point;
use crate::geom::polygon::Polygon;
use crate::geom::surface::Surface;

/// Factory supplying construction methods for [`Geometry`] values carrying a
/// [`PrecisionModel`] and spatial reference ID (`SRID`).
///
/// Mirrors `geos::geom::GeometryFactory` as a lightweight `Copy` value with zero
/// global mutable state or reference-counted lifetime hazards.
///
/// Note: matching GEOS, factory constructors do **not** round input coordinates
/// to the factory's [`PrecisionModel`]; inputs are assumed to already conform.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GeometryFactory {
    precision_model: PrecisionModel,
    srid: i32,
}

impl GeometryFactory {
    /// Creates a `GeometryFactory` with a `Floating` [`PrecisionModel`] and `SRID = 0`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            precision_model: PrecisionModel::new(),
            srid: 0,
        }
    }

    /// Creates a `GeometryFactory` with the given [`PrecisionModel`] and `SRID = 0`.
    #[inline]
    pub const fn with_precision_model(precision_model: PrecisionModel) -> Self {
        Self {
            precision_model,
            srid: 0,
        }
    }

    /// Creates a `GeometryFactory` with a `Floating` [`PrecisionModel`] and `srid`.
    #[inline]
    pub const fn with_srid(srid: i32) -> Self {
        Self {
            precision_model: PrecisionModel::new(),
            srid,
        }
    }

    /// Creates a `GeometryFactory` with the given [`PrecisionModel`] and `srid`.
    #[inline]
    pub const fn with_precision_and_srid(precision_model: PrecisionModel, srid: i32) -> Self {
        Self {
            precision_model,
            srid,
        }
    }

    /// Returns the [`PrecisionModel`] used by this factory.
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        &self.precision_model
    }

    /// Returns the SRID assigned to geometries constructed by this factory.
    #[inline]
    pub const fn srid(&self) -> i32 {
        self.srid
    }

    /// Creates a [`Point`] from an internal [`Coordinate`], rounding it to `exemplar`'s
    /// [`PrecisionModel`] and constructing it with `exemplar`'s factory
    /// (`GeometryFactory::createPointFromInternalCoord`).
    pub fn create_point_from_internal_coord(coord: &Coordinate, exemplar: &Geometry) -> Point {
        let mut new_coord = *coord;
        exemplar
            .precision_model()
            .make_precise_coord(&mut new_coord);
        exemplar.factory().create_point_xyz(new_coord)
    }

    /// Converts an [`Envelope`] into a [`Geometry`]:
    /// - null envelope -> empty 2D `Point`,
    /// - single-point envelope (`minx == maxx && miny == maxy`) -> 2D `Point`,
    /// - otherwise -> rectangular 5-vertex 2D `Polygon` (CCW exterior ring).
    pub fn to_geometry(&self, envelope: &Envelope) -> Geometry {
        if envelope.is_null() {
            return Geometry::Point(self.create_empty_point(false, false));
        }
        if envelope.min_x() == envelope.max_x() && envelope.min_y() == envelope.max_y() {
            return Geometry::Point(
                self.create_point_xy(CoordinateXY::new(envelope.min_x(), envelope.min_y())),
            );
        }

        let seq = CoordinateSequence::from_xy(&[
            CoordinateXY::new(envelope.min_x(), envelope.min_y()),
            CoordinateXY::new(envelope.max_x(), envelope.min_y()),
            CoordinateXY::new(envelope.max_x(), envelope.max_y()),
            CoordinateXY::new(envelope.min_x(), envelope.max_y()),
            CoordinateXY::new(envelope.min_x(), envelope.min_y()),
        ]);
        let ring = self
            .create_linear_ring(seq)
            .expect("envelope ring is always closed with 5 vertices");
        let poly = self
            .create_polygon_shell(ring)
            .expect("envelope shell is valid");
        Geometry::Polygon(poly)
    }

    // ------------------------------------------------------------------------
    // Point constructors
    // ------------------------------------------------------------------------

    /// Creates an empty [`Point`] with explicit `(has_z, has_m)` flags.
    #[inline]
    pub fn create_empty_point(&self, has_z: bool, has_m: bool) -> Point {
        Point::empty(has_z, has_m, self)
    }

    /// Creates an empty [`Point`] with coordinate dimension `coord_dim` (`0`, `2`, `3`, or `4`).
    #[inline]
    pub fn create_point_with_dim(&self, coord_dim: usize) -> GeosResult<Point> {
        Point::empty_with_dim(coord_dim, self)
    }

    /// Creates a 2D [`Point`] from a [`CoordinateXY`].
    #[inline]
    pub fn create_point_xy(&self, coord: CoordinateXY) -> Point {
        Point::from_xy(coord, self)
    }

    /// Creates a [`Point`] from a [`Coordinate`] (undeclared dim: `has_z() == !coord.z.is_nan()`).
    #[inline]
    pub fn create_point_xyz(&self, coord: Coordinate) -> Point {
        Point::from_xyz(coord, self)
    }

    /// Creates a 3D measured [`Point`] from a [`CoordinateXYM`].
    #[inline]
    pub fn create_point_xym(&self, coord: CoordinateXYM) -> Point {
        Point::from_xym(coord, self)
    }

    /// Creates a [`Point`] from a [`CoordinateXYZM`] (matching GEOS `createPoint(CoordinateXYZM)`).
    #[inline]
    pub fn create_point_xyzm(&self, coord: CoordinateXYZM) -> Point {
        Point::from_xyzm(coord, self)
    }

    /// Creates a [`Point`] from any concrete [`Coord`] type.
    #[inline]
    pub fn create_point<C: Coord>(&self, coord: C) -> Point {
        match C::TYPE {
            CoordinateType::XY => self.create_point_xy(coord.to_xy()),
            CoordinateType::XYZ => self.create_point_xyz(coord.to_xyz()),
            CoordinateType::XYM => self.create_point_xym(coord.to_xym()),
            CoordinateType::XYZM => self.create_point_xyzm(coord.to_xyzm()),
        }
    }

    /// Creates a [`Point`] from a [`CoordinateSequence`] (must have 0 or 1 element).
    #[inline]
    pub fn create_point_from_sequence(&self, coords: CoordinateSequence) -> GeosResult<Point> {
        Point::from_sequence(coords, self)
    }

    // ------------------------------------------------------------------------
    // LineString constructors
    // ------------------------------------------------------------------------

    /// Creates an empty [`LineString`] with explicit `(has_z, has_m)` flags.
    #[inline]
    pub fn create_empty_line_string(&self, has_z: bool, has_m: bool) -> LineString {
        LineString::empty(has_z, has_m, self)
    }

    /// Creates an empty [`LineString`] with coordinate dimension `coord_dim` (`0`, `2`, `3`, or `4`).
    #[inline]
    pub fn create_line_string_with_dim(&self, coord_dim: usize) -> GeosResult<LineString> {
        LineString::empty_with_dim(coord_dim, self)
    }

    /// Creates a [`LineString`] from an owned [`CoordinateSequence`] (0 or >= 2 points).
    #[inline]
    pub fn create_line_string(&self, coords: CoordinateSequence) -> GeosResult<LineString> {
        LineString::from_sequence(coords, self)
    }

    /// Creates a [`LineString`] sharing an `Arc<CoordinateSequence>` (0 or >= 2 points).
    #[inline]
    pub fn create_line_string_shared(
        &self,
        coords: Arc<CoordinateSequence>,
    ) -> GeosResult<LineString> {
        LineString::from_shared(coords, self)
    }

    /// Creates a [`LineString`] from a slice of coordinates.
    pub fn create_line_string_from_coords<C: Coord>(&self, coords: &[C]) -> GeosResult<LineString> {
        let mut seq = CoordinateSequence::with_zm_capacity(coords.len(), C::HAS_Z, C::HAS_M);
        for &c in coords {
            seq.push(c);
        }
        self.create_line_string(seq)
    }

    // ------------------------------------------------------------------------
    // LinearRing constructors
    // ------------------------------------------------------------------------

    /// Creates an empty [`LinearRing`] with explicit `(has_z, has_m)` flags.
    #[inline]
    pub fn create_empty_linear_ring(&self, has_z: bool, has_m: bool) -> LinearRing {
        LinearRing::empty(has_z, has_m, self)
    }

    /// Creates an empty [`LinearRing`] with coordinate dimension `coord_dim` (`0`, `2`, `3`, or `4`).
    #[inline]
    pub fn create_linear_ring_with_dim(&self, coord_dim: usize) -> GeosResult<LinearRing> {
        LinearRing::empty_with_dim(coord_dim, self)
    }

    /// Creates a [`LinearRing`] from an owned [`CoordinateSequence`] (0 or >= 3 closed points).
    #[inline]
    pub fn create_linear_ring(&self, coords: CoordinateSequence) -> GeosResult<LinearRing> {
        LinearRing::from_sequence(coords, self)
    }

    /// Creates a [`LinearRing`] sharing an `Arc<CoordinateSequence>`.
    #[inline]
    pub fn create_linear_ring_shared(
        &self,
        coords: Arc<CoordinateSequence>,
    ) -> GeosResult<LinearRing> {
        LinearRing::from_shared(coords, self)
    }

    // ------------------------------------------------------------------------
    // Polygon constructors
    // ------------------------------------------------------------------------

    /// Creates an empty [`Polygon`] with explicit `(has_z, has_m)` flags.
    #[inline]
    pub fn create_empty_polygon(&self, has_z: bool, has_m: bool) -> Polygon {
        Polygon::empty(has_z, has_m, self)
    }

    /// Creates an empty [`Polygon`] with coordinate dimension `coord_dim` (`0`, `2`, `3`, or `4`).
    #[inline]
    pub fn create_polygon_with_dim(&self, coord_dim: usize) -> GeosResult<Polygon> {
        Polygon::empty_with_dim(coord_dim, self)
    }

    /// Creates a [`Polygon`] with an exterior shell and interior holes.
    #[inline]
    pub fn create_polygon(&self, shell: LinearRing, holes: Vec<LinearRing>) -> GeosResult<Polygon> {
        Polygon::new(shell, holes, self)
    }

    /// Creates a [`Polygon`] with an exterior shell and no holes.
    #[inline]
    pub fn create_polygon_shell(&self, shell: LinearRing) -> GeosResult<Polygon> {
        Polygon::from_shell(shell, self)
    }

    /// Creates a [`Polygon`] from a closed exterior ring [`CoordinateSequence`].
    pub fn create_polygon_from_sequence(&self, coords: CoordinateSequence) -> GeosResult<Polygon> {
        let shell = self.create_linear_ring(coords)?;
        self.create_polygon_shell(shell)
    }

    // ------------------------------------------------------------------------
    // Collection constructors
    // ------------------------------------------------------------------------

    /// Creates an empty [`MultiPoint`].
    #[inline]
    pub fn create_empty_multi_point(&self) -> MultiPoint {
        MultiPoint::empty(self)
    }

    /// Creates a [`MultiPoint`] from a vector of [`Point`]s.
    #[inline]
    pub fn create_multi_point(&self, points: Vec<Point>) -> MultiPoint {
        MultiPoint::new(points, self)
    }

    /// Creates a [`MultiPoint`] from heterogeneous [`Geometry`] elements (all must be `Point`).
    #[inline]
    pub fn create_multi_point_from_geometries(
        &self,
        geoms: Vec<Geometry>,
    ) -> GeosResult<MultiPoint> {
        MultiPoint::from_geometries(geoms, self)
    }

    /// Creates a [`MultiPoint`] containing one [`Point`] for each coordinate in `coords`.
    pub fn create_multi_point_from_sequence(&self, coords: &CoordinateSequence) -> MultiPoint {
        let mut pts = Vec::with_capacity(coords.len());
        match coords.coordinate_type() {
            CoordinateType::XY => {
                for c in coords.iter_xy() {
                    pts.push(self.create_point_xy(c));
                }
            }
            CoordinateType::XYZ => {
                for c in coords.iter_xyz() {
                    pts.push(self.create_point_xyz(c));
                }
            }
            CoordinateType::XYM => {
                for c in coords.iter_xym() {
                    pts.push(self.create_point_xym(c));
                }
            }
            CoordinateType::XYZM => {
                for c in coords.iter_xyzm() {
                    pts.push(self.create_point_xyzm(c));
                }
            }
        }
        self.create_multi_point(pts)
    }

    /// Creates an empty [`MultiLineString`].
    #[inline]
    pub fn create_empty_multi_line_string(&self) -> MultiLineString {
        MultiLineString::empty(self)
    }

    /// Creates a [`MultiLineString`] from a vector of [`LineString`]s.
    #[inline]
    pub fn create_multi_line_string(&self, lines: Vec<LineString>) -> MultiLineString {
        MultiLineString::new(lines, self)
    }

    /// Creates a [`MultiLineString`] from heterogeneous [`Geometry`] elements
    /// (all must be `LineString` or `LinearRing`).
    #[inline]
    pub fn create_multi_line_string_from_geometries(
        &self,
        geoms: Vec<Geometry>,
    ) -> GeosResult<MultiLineString> {
        MultiLineString::from_geometries(geoms, self)
    }

    /// Creates an empty [`MultiPolygon`].
    #[inline]
    pub fn create_empty_multi_polygon(&self) -> MultiPolygon {
        MultiPolygon::empty(self)
    }

    /// Creates a [`MultiPolygon`] from a vector of [`Polygon`]s.
    #[inline]
    pub fn create_multi_polygon(&self, polygons: Vec<Polygon>) -> MultiPolygon {
        MultiPolygon::new(polygons, self)
    }

    /// Creates a [`MultiPolygon`] from heterogeneous [`Geometry`] elements (all must be `Polygon`).
    #[inline]
    pub fn create_multi_polygon_from_geometries(
        &self,
        geoms: Vec<Geometry>,
    ) -> GeosResult<MultiPolygon> {
        MultiPolygon::from_geometries(geoms, self)
    }

    /// Creates an empty [`GeometryCollection`].
    #[inline]
    pub fn create_empty_geometry_collection(&self) -> GeometryCollection {
        GeometryCollection::empty(self)
    }

    /// Creates a [`GeometryCollection`] from a vector of [`Geometry`] values.
    #[inline]
    pub fn create_geometry_collection(&self, geoms: Vec<Geometry>) -> GeometryCollection {
        GeometryCollection::new(geoms, self)
    }

    // ------------------------------------------------------------------------
    // Curved Geometry constructors
    // ------------------------------------------------------------------------

    /// Creates an empty [`CircularString`] with explicit `(has_z, has_m)` flags.
    #[inline]
    pub fn create_empty_circular_string(&self, has_z: bool, has_m: bool) -> CircularString {
        CircularString::empty(has_z, has_m, self)
    }

    /// Creates a [`CircularString`] from an owned [`CoordinateSequence`] (0 or odd >= 3 points).
    #[inline]
    pub fn create_circular_string(&self, coords: CoordinateSequence) -> GeosResult<CircularString> {
        CircularString::from_sequence(coords, self)
    }

    /// Creates a [`CircularString`] sharing an `Arc<CoordinateSequence>`.
    #[inline]
    pub fn create_circular_string_shared(
        &self,
        coords: Arc<CoordinateSequence>,
    ) -> GeosResult<CircularString> {
        CircularString::from_shared(coords, self)
    }

    /// Creates an empty [`CompoundCurve`].
    #[inline]
    pub fn create_empty_compound_curve(&self) -> CompoundCurve {
        CompoundCurve::empty(self)
    }

    /// Creates a [`CompoundCurve`] from contiguous non-empty [`SimpleCurve`] sections.
    #[inline]
    pub fn create_compound_curve(&self, curves: Vec<SimpleCurve>) -> GeosResult<CompoundCurve> {
        CompoundCurve::new(curves, self)
    }

    /// Creates an empty [`CurvePolygon`] with explicit `(has_z, has_m)` flags.
    #[inline]
    pub fn create_empty_curve_polygon(&self, has_z: bool, has_m: bool) -> CurvePolygon {
        CurvePolygon::empty(has_z, has_m, self)
    }

    /// Creates a [`CurvePolygon`] with an exterior shell and interior holes.
    #[inline]
    pub fn create_curve_polygon(
        &self,
        shell: Curve,
        holes: Vec<Curve>,
    ) -> GeosResult<CurvePolygon> {
        CurvePolygon::new(shell, holes, self)
    }

    /// Creates a [`CurvePolygon`] with an exterior shell and no holes.
    #[inline]
    pub fn create_curve_polygon_shell(&self, shell: Curve) -> GeosResult<CurvePolygon> {
        CurvePolygon::from_shell(shell, self)
    }

    /// Creates a [`Surface`] (`Polygon` if `shell` is a `LinearRing`, else `CurvePolygon`),
    /// matching `GeometryFactory::createSurface(shell)`.
    pub fn create_surface_shell(&self, shell: Curve) -> GeosResult<Surface> {
        match shell {
            Curve::LinearRing(lr) => Ok(Surface::Polygon(self.create_polygon_shell(lr)?)),
            other => Ok(Surface::CurvePolygon(
                self.create_curve_polygon_shell(other)?,
            )),
        }
    }

    /// Creates a [`Surface`] (`Polygon` if `shell` and all `holes` are `LinearRing`s,
    /// otherwise a `CurvePolygon` with any `LinearRing` converted to `LineString`),
    /// matching `GeometryFactory::createSurface(shell, holes)`.
    pub fn create_surface(&self, shell: Curve, holes: Vec<Curve>) -> GeosResult<Surface> {
        let all_linear_rings = matches!(shell, Curve::LinearRing(_))
            && holes.iter().all(|h| matches!(h, Curve::LinearRing(_)));
        if all_linear_rings {
            let Curve::LinearRing(shell_lr) = shell else {
                unreachable!()
            };
            let holes_lr = holes
                .into_iter()
                .map(|h| match h {
                    Curve::LinearRing(lr) => lr,
                    _ => unreachable!(),
                })
                .collect();
            return Ok(Surface::Polygon(self.create_polygon(shell_lr, holes_lr)?));
        }

        let purge = |c: Curve| match c {
            Curve::LinearRing(lr) => Curve::LineString(lr.into_line_string()),
            other => other,
        };
        let shell = purge(shell);
        let holes = holes.into_iter().map(purge).collect();
        Ok(Surface::CurvePolygon(
            self.create_curve_polygon(shell, holes)?,
        ))
    }

    /// Creates an empty [`MultiCurve`].
    #[inline]
    pub fn create_empty_multi_curve(&self) -> MultiCurve {
        MultiCurve::empty(self)
    }

    /// Creates a [`MultiCurve`] from a vector of [`Curve`]s.
    #[inline]
    pub fn create_multi_curve(&self, curves: Vec<Curve>) -> MultiCurve {
        MultiCurve::new(curves, self)
    }

    /// Creates a [`MultiCurve`] from heterogeneous [`Geometry`] elements (all must be `Curve`).
    #[inline]
    pub fn create_multi_curve_from_geometries(
        &self,
        geoms: Vec<Geometry>,
    ) -> GeosResult<MultiCurve> {
        MultiCurve::from_geometries(geoms, self)
    }

    /// Creates an empty [`MultiSurface`].
    #[inline]
    pub fn create_empty_multi_surface(&self) -> MultiSurface {
        MultiSurface::empty(self)
    }

    /// Creates a [`MultiSurface`] from a vector of [`Surface`]s.
    #[inline]
    pub fn create_multi_surface(&self, surfaces: Vec<Surface>) -> MultiSurface {
        MultiSurface::new(surfaces, self)
    }

    /// Creates a [`MultiSurface`] from heterogeneous [`Geometry`] elements (all must be `Surface`).
    #[inline]
    pub fn create_multi_surface_from_geometries(
        &self,
        geoms: Vec<Geometry>,
    ) -> GeosResult<MultiSurface> {
        MultiSurface::from_geometries(geoms, self)
    }

    // ------------------------------------------------------------------------
    // Generic Empty, Multi, Build, and Clone-with-Factory
    // ------------------------------------------------------------------------

    /// Creates an empty [`Geometry`] of the given [`GeometryTypeId`] and `(has_z, has_m)` flags.
    pub fn create_empty_geometry(
        &self,
        type_id: GeometryTypeId,
        has_z: bool,
        has_m: bool,
    ) -> GeosResult<Geometry> {
        match type_id {
            GeometryTypeId::Point => Ok(Geometry::Point(self.create_empty_point(has_z, has_m))),
            GeometryTypeId::LineString => Ok(Geometry::LineString(
                self.create_empty_line_string(has_z, has_m),
            )),
            GeometryTypeId::LinearRing => Ok(Geometry::LinearRing(
                self.create_empty_linear_ring(has_z, has_m),
            )),
            GeometryTypeId::Polygon => {
                Ok(Geometry::Polygon(self.create_empty_polygon(has_z, has_m)))
            }
            GeometryTypeId::MultiPoint => Ok(Geometry::MultiPoint(self.create_empty_multi_point())),
            GeometryTypeId::MultiLineString => Ok(Geometry::MultiLineString(
                self.create_empty_multi_line_string(),
            )),
            GeometryTypeId::MultiPolygon => {
                Ok(Geometry::MultiPolygon(self.create_empty_multi_polygon()))
            }
            GeometryTypeId::GeometryCollection => Ok(Geometry::GeometryCollection(
                self.create_empty_geometry_collection(),
            )),
            GeometryTypeId::CircularString => Ok(Geometry::CircularString(
                self.create_empty_circular_string(has_z, has_m),
            )),
            GeometryTypeId::CompoundCurve => {
                Ok(Geometry::CompoundCurve(self.create_empty_compound_curve()))
            }
            GeometryTypeId::CurvePolygon => Ok(Geometry::CurvePolygon(
                self.create_empty_curve_polygon(has_z, has_m),
            )),
            GeometryTypeId::MultiCurve => Ok(Geometry::MultiCurve(self.create_empty_multi_curve())),
            GeometryTypeId::MultiSurface => {
                Ok(Geometry::MultiSurface(self.create_empty_multi_surface()))
            }
        }
    }

    /// Creates an empty atomic 2D [`Geometry`] of the given dimension:
    /// `-1` -> `GeometryCollection`, `0` -> `Point`, `1` -> `LineString`, `2` -> `Polygon`.
    pub fn create_empty_by_dimension(&self, dimension: i32) -> GeosResult<Geometry> {
        match dimension {
            -1 => Ok(Geometry::GeometryCollection(
                self.create_empty_geometry_collection(),
            )),
            0 => Ok(Geometry::Point(self.create_empty_point(false, false))),
            1 => Ok(Geometry::LineString(
                self.create_empty_line_string(false, false),
            )),
            2 => Ok(Geometry::Polygon(self.create_empty_polygon(false, false))),
            _ => Err(GeosError::illegal_argument("Invalid dimension")),
        }
    }

    /// Creates an empty 2D [`Geometry`] of the given [`GeometryTypeId`]
    /// (rejecting `LinearRing`, matching GEOS `GeometryFactory::createEmpty(GeometryTypeId)`).
    pub fn create_empty(&self, type_id: GeometryTypeId) -> GeosResult<Geometry> {
        if type_id == GeometryTypeId::LinearRing {
            return Err(GeosError::illegal_argument("Invalid GeometryTypeId"));
        }
        self.create_empty_geometry(type_id, false, false)
    }

    /// Wraps an atomic [`Geometry`] in its corresponding `Multi*` collection, returning
    /// collections unchanged and empty atomic geometries as empty `Multi*` collections
    /// (`GeometryFactory::createMulti`).
    pub fn create_multi(&self, geom: Geometry) -> GeosResult<Geometry> {
        let type_id = geom.geometry_type_id();
        if geom.is_collection() {
            return Ok(geom);
        }
        let gf = geom.factory();
        if geom.is_empty() {
            return gf.create_empty(type_id.multi_type_id());
        }
        match geom {
            Geometry::Point(pt) => Ok(Geometry::MultiPoint(gf.create_multi_point(vec![pt]))),
            Geometry::LineString(ls) => Ok(Geometry::MultiLineString(
                gf.create_multi_line_string(vec![ls]),
            )),
            Geometry::Polygon(poly) => {
                Ok(Geometry::MultiPolygon(gf.create_multi_polygon(vec![poly])))
            }
            Geometry::CircularString(cs) => Ok(Geometry::MultiCurve(
                gf.create_multi_curve(vec![Curve::CircularString(cs)]),
            )),
            Geometry::CompoundCurve(cc) => Ok(Geometry::MultiCurve(
                gf.create_multi_curve(vec![Curve::CompoundCurve(cc)]),
            )),
            Geometry::CurvePolygon(cp) => Ok(Geometry::MultiSurface(
                gf.create_multi_surface(vec![Surface::CurvePolygon(cp)]),
            )),
            Geometry::LinearRing(_) => {
                Err(GeosError::illegal_argument("Unsupported GeometryTypeId"))
            }
            Geometry::MultiPoint(_)
            | Geometry::MultiLineString(_)
            | Geometry::MultiPolygon(_)
            | Geometry::MultiCurve(_)
            | Geometry::MultiSurface(_)
            | Geometry::GeometryCollection(_) => unreachable!("handled by is_collection()"),
        }
    }

    /// Builds the most specific [`Geometry`] able to contain `geoms` without flattening:
    /// - 0 items -> empty `GeometryCollection`,
    /// - 1 item -> that item directly,
    /// - >1 homogeneous atomic items -> `MultiPoint`, `MultiLineString`, or `MultiPolygon`,
    /// - heterogeneous or containing collections -> `GeometryCollection`.
    pub fn build_geometry(&self, mut geoms: Vec<Geometry>) -> GeosResult<Geometry> {
        if geoms.is_empty() {
            return Ok(Geometry::GeometryCollection(
                self.create_empty_geometry_collection(),
            ));
        }
        if geoms.len() == 1 {
            return Ok(geoms.pop().expect("len == 1"));
        }
        match common_type(&geoms) {
            GeometryTypeId::MultiPoint => Ok(Geometry::MultiPoint(
                self.create_multi_point_from_geometries(geoms)?,
            )),
            GeometryTypeId::MultiLineString => Ok(Geometry::MultiLineString(
                self.create_multi_line_string_from_geometries(geoms)?,
            )),
            GeometryTypeId::MultiCurve => Ok(Geometry::MultiCurve(
                self.create_multi_curve_from_geometries(geoms)?,
            )),
            GeometryTypeId::MultiPolygon => Ok(Geometry::MultiPolygon(
                self.create_multi_polygon_from_geometries(geoms)?,
            )),
            GeometryTypeId::MultiSurface => Ok(Geometry::MultiSurface(
                self.create_multi_surface_from_geometries(geoms)?,
            )),
            _ => Ok(Geometry::GeometryCollection(
                self.create_geometry_collection(geoms),
            )),
        }
    }

    /// Builds a `GeometryCollection` (empty), `Point` (1 item), or `MultiPoint` (>1 items).
    pub fn build_geometry_from_points(&self, mut points: Vec<Point>) -> Geometry {
        match points.len() {
            0 => Geometry::GeometryCollection(self.create_empty_geometry_collection()),
            1 => Geometry::Point(points.pop().expect("len == 1")),
            _ => Geometry::MultiPoint(self.create_multi_point(points)),
        }
    }

    /// Builds a `GeometryCollection` (empty), `LineString` (1 item), or `MultiLineString` (>1 items).
    pub fn build_geometry_from_line_strings(&self, mut lines: Vec<LineString>) -> Geometry {
        match lines.len() {
            0 => Geometry::GeometryCollection(self.create_empty_geometry_collection()),
            1 => Geometry::LineString(lines.pop().expect("len == 1")),
            _ => Geometry::MultiLineString(self.create_multi_line_string(lines)),
        }
    }

    /// Builds a `GeometryCollection` (empty), `Polygon` (1 item), or `MultiPolygon` (>1 items).
    pub fn build_geometry_from_polygons(&self, mut polys: Vec<Polygon>) -> Geometry {
        match polys.len() {
            0 => Geometry::GeometryCollection(self.create_empty_geometry_collection()),
            1 => Geometry::Polygon(polys.pop().expect("len == 1")),
            _ => Geometry::MultiPolygon(self.create_multi_polygon(polys)),
        }
    }

    /// Builds a `GeometryCollection` (empty), single `Curve` (1 item), `MultiCurve` (if any curved
    /// type is present), or `MultiLineString` (if all linear), matching
    /// `GeometryFactory::buildGeometry(vector<unique_ptr<Curve>>)`.
    pub fn build_geometry_from_curves(&self, mut curves: Vec<Curve>) -> Geometry {
        match curves.len() {
            0 => Geometry::GeometryCollection(self.create_empty_geometry_collection()),
            1 => curves.pop().expect("len == 1").into(),
            _ => {
                let has_curves = curves.iter().any(Curve::has_curved_types);
                if has_curves {
                    Geometry::MultiCurve(self.create_multi_curve(curves))
                } else {
                    let lines = curves
                        .into_iter()
                        .map(|c| match c {
                            Curve::LineString(ls) => ls,
                            Curve::LinearRing(lr) => lr.into_line_string(),
                            _ => unreachable!("checked has_curved_types"),
                        })
                        .collect();
                    Geometry::MultiLineString(self.create_multi_line_string(lines))
                }
            }
        }
    }

    /// Deep-clones `geom` adopting this factory's [`PrecisionModel`] and `SRID`
    /// (`GeometryFactory::createGeometry`).
    #[inline]
    pub fn create_geometry(&self, geom: &Geometry) -> Geometry {
        geom.with_factory(self)
    }
}

impl Default for GeometryFactory {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

/// Determines the most specific multi/collection type for `geoms` (len >= 2),
/// matching `commonType` in `GeometryFactory.cpp`.
fn common_type(geoms: &[Geometry]) -> GeometryTypeId {
    if geoms.is_empty() {
        return GeometryTypeId::GeometryCollection;
    }
    if geoms.len() == 1 {
        return geoms[0].geometry_type_id();
    }

    let mut curved_type = geoms[0].has_curved_types();
    let dim = geoms[0].dimension();
    for g in &geoms[1..] {
        curved_type |= g.has_curved_types();
        if g.is_collection() || g.dimension() != dim {
            return GeometryTypeId::GeometryCollection;
        }
    }

    match geoms[0].geometry_type_id() {
        GeometryTypeId::Point => GeometryTypeId::MultiPoint,
        GeometryTypeId::CompoundCurve | GeometryTypeId::CircularString => {
            GeometryTypeId::MultiCurve
        }
        GeometryTypeId::LinearRing | GeometryTypeId::LineString => {
            if curved_type {
                GeometryTypeId::MultiCurve
            } else {
                GeometryTypeId::MultiLineString
            }
        }
        GeometryTypeId::CurvePolygon => GeometryTypeId::MultiSurface,
        GeometryTypeId::Polygon => {
            if curved_type {
                GeometryTypeId::MultiSurface
            } else {
                GeometryTypeId::MultiPolygon
            }
        }
        _ => GeometryTypeId::GeometryCollection,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn factory_to_geometry_and_internal_coord_rounding() {
        let pm = PrecisionModel::fixed(10.0);
        let gf = GeometryFactory::with_precision_and_srid(pm, 4326);

        // Null envelope -> empty Point
        let g_null = gf.to_geometry(&Envelope::NULL);
        assert_eq!(g_null.geometry_type_id(), GeometryTypeId::Point);
        assert!(g_null.is_empty());
        assert_eq!(g_null.srid(), 4326);

        // Point envelope -> Point
        let g_pt = gf.to_geometry(&Envelope::from_xy(3.0, 3.0, 4.0, 4.0));
        assert_eq!(g_pt.geometry_type_id(), GeometryTypeId::Point);
        assert_eq!(g_pt.coordinate(), Some(CoordinateXY::new(3.0, 4.0)));

        // Box envelope -> rectangular Polygon
        let g_box = gf.to_geometry(&Envelope::from_xy(0.0, 5.0, 1.0, 6.0));
        assert_eq!(g_box.geometry_type_id(), GeometryTypeId::Polygon);
        assert!(g_box.is_rectangle());
        assert_eq!(g_box.area(), 25.0);

        // create_point_from_internal_coord rounds to exemplar's precision model
        let rounded =
            GeometryFactory::create_point_from_internal_coord(&Coordinate::new(1.26, -1.25), &g_pt);
        assert_eq!(rounded.coordinate(), Some(CoordinateXY::new(1.3, -1.2)));
        assert_eq!(rounded.srid(), 4326);
        assert_eq!(rounded.precision_model(), &pm);
    }

    #[test]
    fn factory_build_geometry_create_multi_and_create_empty() {
        let gf = GeometryFactory::new();

        // create_empty_by_dimension
        assert_eq!(
            gf.create_empty_by_dimension(-1).unwrap().geometry_type_id(),
            GeometryTypeId::GeometryCollection
        );
        assert_eq!(
            gf.create_empty_by_dimension(0).unwrap().geometry_type_id(),
            GeometryTypeId::Point
        );
        assert_eq!(
            gf.create_empty_by_dimension(1).unwrap().geometry_type_id(),
            GeometryTypeId::LineString
        );
        assert_eq!(
            gf.create_empty_by_dimension(2).unwrap().geometry_type_id(),
            GeometryTypeId::Polygon
        );
        assert!(gf.create_empty_by_dimension(3).is_err());

        // create_empty rejects LinearRing, create_empty_geometry accepts it
        assert!(gf.create_empty(GeometryTypeId::LinearRing).is_err());
        assert_eq!(
            gf.create_empty_geometry(GeometryTypeId::LinearRing, true, false)
                .unwrap()
                .geometry_type_id(),
            GeometryTypeId::LinearRing
        );

        // build_geometry
        assert!(gf.build_geometry(vec![]).unwrap().is_empty());
        let p1: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        let p2: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 1.0)).into();
        assert_eq!(
            gf.build_geometry(vec![p1.clone()])
                .unwrap()
                .geometry_type_id(),
            GeometryTypeId::Point
        );
        let built_mp = gf.build_geometry(vec![p1.clone(), p2]).unwrap();
        assert_eq!(built_mp.geometry_type_id(), GeometryTypeId::MultiPoint);
        assert_eq!(built_mp.num_geometries(), 2);

        // Nested collection in build_geometry produces GeometryCollection (does not flatten)
        let built_nested = gf
            .build_geometry(vec![p1.clone(), built_mp.clone()])
            .unwrap();
        assert_eq!(
            built_nested.geometry_type_id(),
            GeometryTypeId::GeometryCollection
        );

        // create_multi
        let m_pt = gf.create_multi(p1).unwrap();
        assert_eq!(m_pt.geometry_type_id(), GeometryTypeId::MultiPoint);
        assert_eq!(m_pt.num_geometries(), 1);

        let empty_m_pt = gf
            .create_multi(gf.create_empty_point(false, false).into())
            .unwrap();
        assert_eq!(empty_m_pt.geometry_type_id(), GeometryTypeId::MultiPoint);
        assert_eq!(empty_m_pt.num_geometries(), 0);

        // create_multi on LinearRing is unsupported
        assert!(gf
            .create_multi(gf.create_empty_linear_ring(false, false).into())
            .is_err());

        // create_geometry adopts new factory's SRID and PrecisionModel
        let target_gf = GeometryFactory::with_precision_and_srid(PrecisionModel::fixed(100.0), 999);
        let adopted = target_gf.create_geometry(&built_mp);
        assert_eq!(adopted.srid(), 999);
        assert_eq!(adopted.precision_model(), &PrecisionModel::fixed(100.0));
        assert_eq!(adopted.geometry_n(0).unwrap().srid(), 999);
    }

    #[test]
    fn factory_create_multi_point_from_sequence_preserves_dimensions() {
        let gf = GeometryFactory::new();
        let seq = CoordinateSequence::from_xyzm(&[
            CoordinateXYZM::new(1.0, 2.0, 3.0, 4.0),
            CoordinateXYZM::new(5.0, 6.0, 7.0, 8.0),
        ]);
        let mp = gf.create_multi_point_from_sequence(&seq);
        assert_eq!(mp.num_geometries(), 2);
        assert!(mp.has_z());
        assert!(mp.has_m());
        assert_eq!(mp.coordinate_dimension(), 4);
        assert_eq!(mp.geometry_n(1).unwrap().z().unwrap(), 7.0);
        assert_eq!(mp.geometry_n(1).unwrap().m().unwrap(), 8.0);
    }

    #[test]
    fn factory_curved_types_create_empty_multi_surface_and_build_geometry() {
        let gf = GeometryFactory::with_srid(4326);

        // create_empty for all 5 curved types
        for tid in [
            GeometryTypeId::CircularString,
            GeometryTypeId::CompoundCurve,
            GeometryTypeId::CurvePolygon,
            GeometryTypeId::MultiCurve,
            GeometryTypeId::MultiSurface,
        ] {
            let g = gf.create_empty(tid).unwrap();
            assert_eq!(g.geometry_type_id(), tid);
            assert!(g.is_empty());
            assert!(g.has_curved_types());
            assert_eq!(g.srid(), 4326);
        }

        // create_surface: LinearRing -> Polygon; mixed LinearRing + CircularString -> CurvePolygon
        let outer_ring = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-5.0, -5.0),
                CoordinateXY::new(5.0, -5.0),
                CoordinateXY::new(5.0, 5.0),
                CoordinateXY::new(-5.0, 5.0),
                CoordinateXY::new(-5.0, -5.0),
            ]))
            .unwrap();
        let surf_poly = gf.create_surface_shell(outer_ring.clone().into()).unwrap();
        assert_eq!(surf_poly.geometry_type_id(), GeometryTypeId::Polygon);

        let hole_circle = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let surf_cp = gf
            .create_surface(outer_ring.into(), vec![hole_circle.clone().into()])
            .unwrap();
        assert_eq!(surf_cp.geometry_type_id(), GeometryTypeId::CurvePolygon);
        // Shell LinearRing was purged to LineString matching GEOS GeometryFactory::createSurface
        assert_eq!(
            surf_cp.exterior_ring().geometry_type_id(),
            GeometryTypeId::LineString
        );

        // create_multi wraps curved atomic types into MultiCurve / MultiSurface
        let mc = gf.create_multi(hole_circle.clone().into()).unwrap();
        assert_eq!(mc.geometry_type_id(), GeometryTypeId::MultiCurve);
        assert_eq!(mc.num_geometries(), 1);

        let ms = gf.create_multi(surf_cp.clone().into()).unwrap();
        assert_eq!(ms.geometry_type_id(), GeometryTypeId::MultiSurface);
        assert_eq!(ms.num_geometries(), 1);

        // build_geometry combining LineString + CircularString -> MultiCurve
        let ls = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
            ]))
            .unwrap();
        let built_mc = gf
            .build_geometry(vec![ls.into(), hole_circle.into()])
            .unwrap();
        assert_eq!(built_mc.geometry_type_id(), GeometryTypeId::MultiCurve);

        // build_geometry combining Polygon + CurvePolygon -> MultiSurface
        let built_ms = gf
            .build_geometry(vec![surf_poly.into(), surf_cp.into()])
            .unwrap();
        assert_eq!(built_ms.geometry_type_id(), GeometryTypeId::MultiSurface);

        // GeometryCollection propagates curved flags and linearizes recursively
        let gc: Geometry = gf
            .create_geometry_collection(vec![built_mc, built_ms])
            .into();
        assert!(gc.has_curved_components());
        assert!(gc.has_curved_types());
        let lin_gc = gc
            .linearized(&crate::core::CurveToLineParams::from_step_size_degrees(30.0).unwrap())
            .unwrap();
        assert!(!lin_gc.has_curved_components());
        assert!(!lin_gc.has_curved_types());
        assert_eq!(
            lin_gc.geometry_n(0).unwrap().geometry_type_id(),
            GeometryTypeId::MultiLineString
        );
        assert_eq!(
            lin_gc.geometry_n(1).unwrap().geometry_type_id(),
            GeometryTypeId::MultiPolygon
        );
    }
}
