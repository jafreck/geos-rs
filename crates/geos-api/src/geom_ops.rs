//! Geometry inspection, construction, normalization, reversal, orientation, coordinate
//! transforms, point extraction/deduplication, densification, curve conversion, low-level
//! predicates (`orientation_index`, `segment_intersection`), space-filling curves
//! (`hilbert_code`, `morton_code`), and Kruskal `minimum_spanning_tree`.
//!
//! Mirrors the corresponding C-API (`capi/geos_ts_c.cpp`) and `geos::geom::Geometry`
//! convenience operations in 100% safe, stateless Rust.

use geos_algorithm::LineToCurveConverter;
use geos_core::{
    Coord, Coordinate, CoordinateMutator, CoordinateSequence, CoordinateXY, CoordinateXYZM,
    CurveToLineParams, Envelope, GeosError, GeosResult, LineSegment, LineToCurveParams,
    Orientation, UniqueCoordinateArrayFilter,
};
use geos_geom::{
    Curve, CurveRef, Densifier, Geometry, GeometryFactory, GeometryRef, GeometryTypeId,
    HilbertCode, HilbertEncoder, LinearRing, MortonCode, Point, RepeatedPointRemover, SimpleCurve,
    SimpleCurveRef, Surface,
};
use geos_ops::GeometryFixer;
use geos_planargraph::SpanningTree;
use geos_valid::{IsSimpleOp, IsValidOp};

// ============================================================================
// Geometry Info & Inspection
// ============================================================================

/// Summary metadata for a [`Geometry`], matching the `geom_info` C-API inspection suite.
#[derive(Debug, Clone, PartialEq)]
pub struct GeometryInfo {
    /// Numeric GEOS geometry type identifier (`0..=12`).
    pub type_id: GeometryTypeId,
    /// Canonical GEOS / OGC geometry type name (`"Point"`, `"Polygon"`, etc.).
    pub type_name: &'static str,
    /// Topological dimension (`-1` empty collection, `0` puntal, `1` lineal, `2` areal).
    pub dim: i32,
    /// Coordinate dimension (`2`, `3`, or `4`).
    pub coord_dim: u8,
    /// Whether the geometry carries Z ordinates.
    pub has_z: bool,
    /// Whether the geometry carries M ordinates.
    pub has_m: bool,
    /// Whether the geometry is empty.
    pub is_empty: bool,
    /// Total number of coordinates (`GEOSGetNumCoordinates`).
    pub num_coords: usize,
    /// Number of sub-geometries (`GEOSGetNumGeometries`: `1` for atomic types).
    pub num_geometries: usize,
    /// Spatial reference ID (`GEOSGetSRID`).
    pub srid: i32,
    /// Planar area (`GEOSArea`).
    pub area: f64,
    /// Planar length or perimeter (`GEOSLength`).
    pub length: f64,
    /// Bounding box `[xmin, ymin, xmax, ymax]`, or `None` if empty (`GEOSGeom_getExtent`).
    pub extent: Option<[f64; 4]>,
    /// Closedness for `Curve`, `MultiLineString`, and `MultiCurve` (`GEOSisClosed`).
    pub is_closed: Option<bool>,
    /// Ring check for `Curve` geometries (`GEOSisRing`: `is_closed && is_simple`).
    pub is_ring: Option<bool>,
    /// Counter-clockwise ring orientation (`GEOSCoordSeq_isCCW`) for closed linear rings /
    /// closed `LineString`s or non-empty `Polygon` exterior rings.
    pub is_ccw: Option<bool>,
    /// Number of interior rings (holes) for `Surface` (`Polygon` / `CurvePolygon`) geometries.
    pub num_interior_rings: Option<usize>,
}

/// Computes comprehensive [`GeometryInfo`] metadata for `geom`.
///
/// If `srid_override` is `Some(srid)`, the reported `srid` reflects that value (matching
/// `geom_info({sridA?})` after `GEOSSetSRID`).
pub fn geom_info(geom: &Geometry, srid_override: Option<i32>) -> GeometryInfo {
    let srid = srid_override.unwrap_or_else(|| geom.srid());
    let is_closed_val = match geom {
        Geometry::LineString(_)
        | Geometry::LinearRing(_)
        | Geometry::CircularString(_)
        | Geometry::CompoundCurve(_)
        | Geometry::MultiLineString(_)
        | Geometry::MultiCurve(_) => is_closed(geom).ok(),
        _ => None,
    };

    let is_ring_val = match geom {
        Geometry::LineString(_)
        | Geometry::LinearRing(_)
        | Geometry::CircularString(_)
        | Geometry::CompoundCurve(_) => is_ring(geom).ok(),
        _ => None,
    };

    let is_ccw_val = match geom {
        Geometry::LinearRing(lr) if !lr.is_empty() => {
            Some(Orientation::is_ccw(lr.coordinates_ro()))
        }
        Geometry::LineString(ls) if ls.is_closed() && !ls.is_empty() => {
            Some(Orientation::is_ccw(ls.coordinates_ro()))
        }
        Geometry::Polygon(poly) if !poly.is_empty() => {
            Some(Orientation::is_ccw(poly.exterior_ring().coordinates_ro()))
        }
        _ => None,
    };

    let num_interior_rings = geom.as_surface().map(|s| s.num_interior_rings());

    GeometryInfo {
        type_id: geom.geometry_type_id(),
        type_name: geom.geometry_type(),
        dim: geom.dimension().as_i32(),
        coord_dim: geom.coordinate_dimension(),
        has_z: geom.has_z(),
        has_m: geom.has_m(),
        is_empty: geom.is_empty(),
        num_coords: geom.num_points(),
        num_geometries: geom.num_geometries(),
        srid,
        area: geom.area(),
        length: geom.length(),
        extent: geom_get_extent(geom),
        is_closed: is_closed_val,
        is_ring: is_ring_val,
        is_ccw: is_ccw_val,
        num_interior_rings,
    }
}

/// Returns the canonical GEOS type name (`GEOSGeomType`).
#[inline]
pub const fn geom_type(geom: &Geometry) -> &'static str {
    geom.geometry_type()
}

/// Returns the [`GeometryTypeId`] (`GEOSGeomTypeId`).
#[inline]
pub const fn geom_type_id(geom: &Geometry) -> GeometryTypeId {
    geom.geometry_type_id()
}

/// Returns the topological dimension (`-1`, `0`, `1`, or `2`) (`GEOSGeom_getDimensions`).
#[inline]
pub const fn geom_get_dimensions(geom: &Geometry) -> i32 {
    geom.dimension().as_i32()
}

/// Returns the coordinate dimension (`2`, `3`, or `4`) (`GEOSGeom_getCoordinateDimension`).
#[inline]
pub fn geom_get_coordinate_dimension(geom: &Geometry) -> u8 {
    geom.coordinate_dimension()
}

/// Returns `true` if `geom` stores Z ordinates (`GEOSHasZ`).
#[inline]
pub fn has_z(geom: &Geometry) -> bool {
    geom.has_z()
}

/// Returns `true` if `geom` stores M ordinates (`GEOSHasM`).
#[inline]
pub fn has_m(geom: &Geometry) -> bool {
    geom.has_m()
}

/// Returns `true` if `geom` is empty (`GEOSisEmpty`).
#[inline]
pub fn is_empty(geom: &Geometry) -> bool {
    geom.is_empty()
}

/// Returns the total coordinate count (`GEOSGetNumCoordinates`).
#[inline]
pub fn get_num_coordinates(geom: &Geometry) -> usize {
    geom.num_points()
}

/// Returns the number of component geometries (`GEOSGetNumGeometries`).
#[inline]
pub fn get_num_geometries(geom: &Geometry) -> usize {
    geom.num_geometries()
}

/// Returns a borrowed view of the `n`-th component geometry (`GEOSGetGeometryN`).
#[inline]
pub fn get_geometry_n(geom: &Geometry, n: usize) -> GeosResult<GeometryRef<'_>> {
    geom.geometry_n(n)
        .ok_or_else(|| GeosError::illegal_argument(format!("Geometry index {n} out of range")))
}

/// Returns the number of curve sections in a `Curve`, or `0` for non-curves (`GEOSGetNumCurves`).
#[inline]
pub fn get_num_curves(geom: &Geometry) -> usize {
    geom.as_curve().map_or(0, CurveRef::num_curves)
}

/// Returns the `n`-th [`SimpleCurveRef`] section of a `Curve`, or `None` for non-curves or
/// out-of-range indices (`GEOSGetCurveN`).
#[inline]
pub fn get_curve_n(geom: &Geometry, n: usize) -> Option<SimpleCurveRef<'_>> {
    geom.as_curve().and_then(|c| c.curve_n(n))
}

/// Returns the number of vertices in a `Curve` (`GEOSGeomGetNumPoints`).
pub fn geom_get_num_points(geom: &Geometry) -> GeosResult<usize> {
    let curve = geom.as_curve().ok_or_else(|| {
        GeosError::illegal_argument(
            "Argument is not a Curve (LineString, CircularString, or CompoundCurve)",
        )
    })?;
    Ok(curve.num_points())
}

/// Returns the `n`-th vertex of a `Curve` as a [`Point`] (`GEOSGeomGetPointN`).
pub fn geom_get_point_n(geom: &Geometry, n: usize) -> GeosResult<Point> {
    let curve = geom.as_curve().ok_or_else(|| {
        GeosError::illegal_argument(
            "Argument is not a Curve (LineString, CircularString, or CompoundCurve)",
        )
    })?;
    curve
        .point_n(n)
        .ok_or_else(|| GeosError::illegal_argument(format!("Point index {n} out of range")))
}

/// Returns the start vertex of a `Curve` as a [`Point`] (`GEOSGeomGetStartPoint`).
pub fn geom_get_start_point(geom: &Geometry) -> GeosResult<Point> {
    let curve = geom.as_curve().ok_or_else(|| {
        GeosError::illegal_argument(
            "Argument is not a Curve (LineString, CircularString, or CompoundCurve)",
        )
    })?;
    Ok(curve.start_point().unwrap_or_else(|| {
        geom.factory()
            .create_empty_point(geom.has_z(), geom.has_m())
    }))
}

/// Returns the end vertex of a `Curve` as a [`Point`] (`GEOSGeomGetEndPoint`).
pub fn geom_get_end_point(geom: &Geometry) -> GeosResult<Point> {
    let curve = geom.as_curve().ok_or_else(|| {
        GeosError::illegal_argument(
            "Argument is not a Curve (LineString, CircularString, or CompoundCurve)",
        )
    })?;
    Ok(curve.end_point().unwrap_or_else(|| {
        geom.factory()
            .create_empty_point(geom.has_z(), geom.has_m())
    }))
}

/// Returns the X ordinate of a non-empty `Point` (`GEOSGeomGetX`).
pub fn geom_get_x(geom: &Geometry) -> GeosResult<f64> {
    let pt = geom
        .as_point()
        .ok_or_else(|| GeosError::illegal_argument("Argument is not a Point"))?;
    pt.x()
}

/// Returns the Y ordinate of a non-empty `Point` (`GEOSGeomGetY`).
pub fn geom_get_y(geom: &Geometry) -> GeosResult<f64> {
    let pt = geom
        .as_point()
        .ok_or_else(|| GeosError::illegal_argument("Argument is not a Point"))?;
    pt.y()
}

/// Returns the Z ordinate of a non-empty `Point` (`NaN` if 2D/XYM) (`GEOSGeomGetZ`).
pub fn geom_get_z(geom: &Geometry) -> GeosResult<f64> {
    let pt = geom
        .as_point()
        .ok_or_else(|| GeosError::illegal_argument("Argument is not a Point"))?;
    pt.z()
}

/// Returns the M ordinate of a non-empty `Point` (`NaN` if 2D/XYZ) (`GEOSGeomGetM`).
pub fn geom_get_m(geom: &Geometry) -> GeosResult<f64> {
    let pt = geom
        .as_point()
        .ok_or_else(|| GeosError::illegal_argument("Argument is not a Point"))?;
    pt.m()
}

/// Returns a borrowed reference to the underlying [`CoordinateSequence`] of a `Point`,
/// `LineString`, `LinearRing`, or `CircularString` (`GEOSGeom_getCoordSeq`).
pub fn geom_get_coord_seq(geom: &Geometry) -> GeosResult<&CoordinateSequence> {
    match geom {
        Geometry::Point(p) => Ok(p.coordinates_ro()),
        Geometry::LineString(ls) => Ok(ls.coordinates_ro()),
        Geometry::LinearRing(lr) => Ok(lr.coordinates_ro()),
        Geometry::CircularString(cs) => Ok(cs.coordinates_ro()),
        _ => Err(GeosError::illegal_argument(
            "Geometry must be a Point, LineString, LinearRing, or CircularString",
        )),
    }
}

/// Tests whether a closed coordinate ring is oriented counter-clockwise (`GEOSCoordSeq_isCCW`).
#[inline]
pub fn coord_seq_is_ccw(seq: &CoordinateSequence) -> bool {
    Orientation::is_ccw(seq)
}

/// Returns the exterior ring of a `Surface` (`Polygon` or `CurvePolygon`) (`GEOSGetExteriorRing`).
pub fn get_exterior_ring(geom: &Geometry) -> GeosResult<CurveRef<'_>> {
    let surface = geom
        .as_surface()
        .ok_or_else(|| GeosError::illegal_argument("Invalid argument (must be a Surface)"))?;
    Ok(surface.exterior_ring())
}

/// Returns the number of interior rings (holes) of a `Surface` (`GEOSGetNumInteriorRings`).
pub fn get_num_interior_rings(geom: &Geometry) -> GeosResult<usize> {
    let surface = geom
        .as_surface()
        .ok_or_else(|| GeosError::illegal_argument("Argument is not a Surface"))?;
    Ok(surface.num_interior_rings())
}

/// Returns the `n`-th interior ring of a `Surface` (`GEOSGetInteriorRingN`).
pub fn get_interior_ring_n(geom: &Geometry, n: usize) -> GeosResult<CurveRef<'_>> {
    let surface = geom
        .as_surface()
        .ok_or_else(|| GeosError::illegal_argument("Invalid argument (must be a Surface)"))?;
    surface
        .interior_ring_n(n)
        .ok_or_else(|| GeosError::illegal_argument(format!("Interior ring index {n} out of range")))
}

/// Returns the SRID of `geom` (`GEOSGetSRID`).
#[inline]
pub const fn get_srid(geom: &Geometry) -> i32 {
    geom.srid()
}

/// Sets the SRID of `geom` in place (`GEOSSetSRID`).
#[inline]
pub fn set_srid(geom: &mut Geometry, srid: i32) {
    geom.set_srid(srid);
}

/// Returns the planar area of `geom` (`GEOSArea`).
#[inline]
pub fn area(geom: &Geometry) -> f64 {
    geom.area()
}

/// Returns the planar length or perimeter of `geom` (`GEOSLength`).
#[inline]
pub fn length(geom: &Geometry) -> f64 {
    geom.length()
}

/// Returns the minimum X coordinate of `geom`'s envelope, or `None` if empty (`GEOSGeom_getXMin`).
#[inline]
pub fn geom_get_xmin(geom: &Geometry) -> Option<f64> {
    if geom.is_empty() {
        None
    } else {
        Some(geom.envelope_internal().min_x())
    }
}

/// Returns the minimum Y coordinate of `geom`'s envelope, or `None` if empty (`GEOSGeom_getYMin`).
#[inline]
pub fn geom_get_ymin(geom: &Geometry) -> Option<f64> {
    if geom.is_empty() {
        None
    } else {
        Some(geom.envelope_internal().min_y())
    }
}

/// Returns the maximum X coordinate of `geom`'s envelope, or `None` if empty (`GEOSGeom_getXMax`).
#[inline]
pub fn geom_get_xmax(geom: &Geometry) -> Option<f64> {
    if geom.is_empty() {
        None
    } else {
        Some(geom.envelope_internal().max_x())
    }
}

/// Returns the maximum Y coordinate of `geom`'s envelope, or `None` if empty (`GEOSGeom_getYMax`).
#[inline]
pub fn geom_get_ymax(geom: &Geometry) -> Option<f64> {
    if geom.is_empty() {
        None
    } else {
        Some(geom.envelope_internal().max_y())
    }
}

/// Returns the bounding extent `[xmin, ymin, xmax, ymax]`, or `None` if empty
/// (`GEOSGeom_getExtent`).
#[inline]
pub fn geom_get_extent(geom: &Geometry) -> Option<[f64; 4]> {
    if geom.is_empty() {
        return None;
    }
    let env = geom.envelope_internal();
    Some([env.min_x(), env.min_y(), env.max_x(), env.max_y()])
}

/// Returns the grid size associated with `geom`'s [`geos_core::PrecisionModel`]: `0.0` for
/// floating models, or `1.0 / scale` for fixed models (`GEOSGeom_getPrecision`).
#[inline]
pub fn geom_get_precision(geom: &Geometry) -> f64 {
    let pm = geom.precision_model();
    if pm.is_floating() {
        0.0
    } else {
        1.0 / pm.scale()
    }
}

/// Tests whether a `Curve`, `MultiLineString`, or `MultiCurve` is closed (`GEOSisClosed`).
///
/// Returns [`GeosError::IllegalArgument`] for all other geometry types.
pub fn is_closed(geom: &Geometry) -> GeosResult<bool> {
    if let Some(curve) = geom.as_curve() {
        return Ok(curve.is_closed());
    }
    match geom {
        Geometry::MultiLineString(mls) => Ok(mls.is_closed()),
        Geometry::MultiCurve(mc) => Ok(mc.is_closed()),
        _ => Err(GeosError::illegal_argument(
            "Argument is not a Curve, MultiLineString, or MultiCurve",
        )),
    }
}

/// Tests whether `geom` is a closed and simple curve ring (`GEOSisRing` / `Curve::isRing`).
///
/// Returns `Ok(false)` for non-curves or non-closed curves.
pub fn is_ring(geom: &Geometry) -> GeosResult<bool> {
    let Some(curve) = geom.as_curve() else {
        return Ok(false);
    };
    if !curve.is_closed() {
        return Ok(false);
    }
    IsSimpleOp::check_simple(geom)
}

// ============================================================================
// Geometry Construction
// ============================================================================

/// Creates a `Point` from a [`CoordinateSequence`] using the default factory
/// (`GEOSGeom_createPoint`).
#[inline]
pub fn create_point(coords: CoordinateSequence) -> GeosResult<Geometry> {
    create_point_with_factory(coords, &GeometryFactory::new())
}

/// Creates a `Point` from a [`CoordinateSequence`] using `factory`.
#[inline]
pub fn create_point_with_factory(
    coords: CoordinateSequence,
    factory: &GeometryFactory,
) -> GeosResult<Geometry> {
    Ok(Geometry::Point(factory.create_point_from_sequence(coords)?))
}

/// Creates a 2D `Point` from `(x, y)` (`GEOSGeom_createPointFromXY`).
#[inline]
pub fn create_point_from_xy(x: f64, y: f64) -> Geometry {
    Geometry::Point(GeometryFactory::new().create_point_xy(CoordinateXY::new(x, y)))
}

/// Creates a 3D `Point` from `(x, y, z)`.
#[inline]
pub fn create_point_from_xyz(x: f64, y: f64, z: f64) -> Geometry {
    Geometry::Point(GeometryFactory::new().create_point_xyz(Coordinate::new_xyz(x, y, z)))
}

/// Creates an empty 2D `Point` (`GEOSGeom_createEmptyPoint`).
#[inline]
pub fn create_empty_point() -> Geometry {
    Geometry::Point(GeometryFactory::new().create_empty_point(false, false))
}

/// Creates a `LineString` from a [`CoordinateSequence`] (`GEOSGeom_createLineString`).
#[inline]
pub fn create_line_string(coords: CoordinateSequence) -> GeosResult<Geometry> {
    Ok(Geometry::LineString(
        GeometryFactory::new().create_line_string(coords)?,
    ))
}

/// Creates an empty 2D `LineString` (`GEOSGeom_createEmptyLineString`).
#[inline]
pub fn create_empty_line_string() -> Geometry {
    Geometry::LineString(GeometryFactory::new().create_empty_line_string(false, false))
}

/// Creates a `LinearRing` from a closed [`CoordinateSequence`] (`GEOSGeom_createLinearRing`).
#[inline]
pub fn create_linear_ring(coords: CoordinateSequence) -> GeosResult<Geometry> {
    Ok(Geometry::LinearRing(
        GeometryFactory::new().create_linear_ring(coords)?,
    ))
}

/// Creates an empty 2D `LinearRing` (`GEOSGeom_createEmptyLinearRing`).
#[inline]
pub fn create_empty_linear_ring() -> Geometry {
    Geometry::LinearRing(GeometryFactory::new().create_empty_linear_ring(false, false))
}

/// Creates a `Polygon` from an exterior shell and interior holes (`GEOSGeom_createPolygon`).
#[inline]
pub fn create_polygon(shell: LinearRing, holes: Vec<LinearRing>) -> GeosResult<Geometry> {
    Ok(Geometry::Polygon(
        GeometryFactory::new().create_polygon(shell, holes)?,
    ))
}

/// Creates an empty 2D `Polygon` (`GEOSGeom_createEmptyPolygon`).
#[inline]
pub fn create_empty_polygon() -> Geometry {
    Geometry::Polygon(GeometryFactory::new().create_empty_polygon(false, false))
}

/// Creates a `CircularString` from a [`CoordinateSequence`] (`GEOSGeom_createCircularString`).
#[inline]
pub fn create_circular_string(coords: CoordinateSequence) -> GeosResult<Geometry> {
    Ok(Geometry::CircularString(
        GeometryFactory::new().create_circular_string(coords)?,
    ))
}

/// Creates an empty 2D `CircularString` (`GEOSGeom_createEmptyCircularString`).
#[inline]
pub fn create_empty_circular_string() -> Geometry {
    Geometry::CircularString(GeometryFactory::new().create_empty_circular_string(false, false))
}

/// Creates a `CompoundCurve` from contiguous [`SimpleCurve`] sections
/// (`GEOSGeom_createCompoundCurve`).
#[inline]
pub fn create_compound_curve(curves: Vec<SimpleCurve>) -> GeosResult<Geometry> {
    Ok(Geometry::CompoundCurve(
        GeometryFactory::new().create_compound_curve(curves)?,
    ))
}

/// Creates an empty `CompoundCurve` (`GEOSGeom_createEmptyCompoundCurve`).
#[inline]
pub fn create_empty_compound_curve() -> Geometry {
    Geometry::CompoundCurve(GeometryFactory::new().create_empty_compound_curve())
}

/// Creates a `CurvePolygon` from an exterior [`Curve`] shell and interior holes
/// (`GEOSGeom_createCurvePolygon`).
#[inline]
pub fn create_curve_polygon(shell: Curve, holes: Vec<Curve>) -> GeosResult<Geometry> {
    Ok(Geometry::CurvePolygon(
        GeometryFactory::new().create_curve_polygon(shell, holes)?,
    ))
}

/// Creates an empty 2D `CurvePolygon` (`GEOSGeom_createEmptyCurvePolygon`).
#[inline]
pub fn create_empty_curve_polygon() -> Geometry {
    Geometry::CurvePolygon(GeometryFactory::new().create_empty_curve_polygon(false, false))
}

/// Creates a collection or multi-geometry of `type_id` from `geoms`
/// (`GEOSGeom_createCollection`).
pub fn create_collection(type_id: GeometryTypeId, geoms: Vec<Geometry>) -> GeosResult<Geometry> {
    create_collection_with_factory(type_id, geoms, &GeometryFactory::new())
}

/// Creates a collection or multi-geometry of `type_id` from `geoms` using `factory`.
pub fn create_collection_with_factory(
    type_id: GeometryTypeId,
    geoms: Vec<Geometry>,
    factory: &GeometryFactory,
) -> GeosResult<Geometry> {
    match type_id {
        GeometryTypeId::GeometryCollection => Ok(Geometry::GeometryCollection(
            factory.create_geometry_collection(geoms),
        )),
        GeometryTypeId::MultiPoint => Ok(Geometry::MultiPoint(
            factory.create_multi_point_from_geometries(geoms)?,
        )),
        GeometryTypeId::MultiLineString => Ok(Geometry::MultiLineString(
            factory.create_multi_line_string_from_geometries(geoms)?,
        )),
        GeometryTypeId::MultiPolygon => Ok(Geometry::MultiPolygon(
            factory.create_multi_polygon_from_geometries(geoms)?,
        )),
        GeometryTypeId::MultiCurve => Ok(Geometry::MultiCurve(
            factory.create_multi_curve_from_geometries(geoms)?,
        )),
        GeometryTypeId::MultiSurface => Ok(Geometry::MultiSurface(
            factory.create_multi_surface_from_geometries(geoms)?,
        )),
        _ => Err(GeosError::illegal_argument(
            "Unsupported type request for create_collection",
        )),
    }
}

/// Creates an empty collection or multi-geometry of `type_id` (`GEOSGeom_createEmptyCollection`).
#[inline]
pub fn create_empty_collection(type_id: GeometryTypeId) -> GeosResult<Geometry> {
    create_collection(type_id, Vec::new())
}

/// Consumes a collection or multi-geometry and returns its component geometries
/// (`GEOSGeom_releaseCollection`).
///
/// Returns [`GeosError::IllegalArgument`] if `geom` is not a collection type.
pub fn release_collection(geom: Geometry) -> GeosResult<Vec<Geometry>> {
    match geom {
        Geometry::GeometryCollection(gc) => Ok(gc.into_geometries()),
        Geometry::MultiPoint(mp) => Ok(mp
            .into_geometries()
            .into_iter()
            .map(Geometry::Point)
            .collect()),
        Geometry::MultiLineString(mls) => Ok(mls
            .into_geometries()
            .into_iter()
            .map(Geometry::LineString)
            .collect()),
        Geometry::MultiPolygon(mp) => Ok(mp
            .into_geometries()
            .into_iter()
            .map(Geometry::Polygon)
            .collect()),
        Geometry::MultiCurve(mc) => Ok(mc
            .into_geometries()
            .into_iter()
            .map(Geometry::from)
            .collect()),
        Geometry::MultiSurface(ms) => Ok(ms
            .into_geometries()
            .into_iter()
            .map(Geometry::from)
            .collect()),
        _ => Err(GeosError::illegal_argument(
            "Parameter collection of release_collection must be a collection",
        )),
    }
}

/// Creates a rectangular `Polygon` (or `Point` when degenerate, or empty `Point` when any bound
/// is `NaN`) from `(xmin, ymin, xmax, ymax)` (`GEOSGeom_createRectangle`).
#[inline]
pub fn create_rectangle(xmin: f64, ymin: f64, xmax: f64, ymax: f64) -> Geometry {
    create_rectangle_with_factory(xmin, ymin, xmax, ymax, &GeometryFactory::new())
}

/// Creates a rectangular geometry from `(xmin, ymin, xmax, ymax)` using `factory`.
#[inline]
pub fn create_rectangle_with_factory(
    xmin: f64,
    ymin: f64,
    xmax: f64,
    ymax: f64,
    factory: &GeometryFactory,
) -> Geometry {
    let env = Envelope::from_xy(xmin, xmax, ymin, ymax);
    factory.to_geometry(&env)
}

/// Returns the bounding box of `geom` as a [`Geometry`], preserving SRID (`GEOSEnvelope`).
#[inline]
pub fn envelope(geom: &Geometry) -> Geometry {
    let mut out = geom.envelope();
    out.set_srid(geom.srid());
    out
}

/// Deep-clones `geom` (`GEOSGeom_clone`).
#[inline]
pub fn clone_geom(geom: &Geometry) -> Geometry {
    geom.clone()
}

// ============================================================================
// Normalization, Reversal, and Orientation
// ============================================================================

/// Converts `geom` to GEOS canonical normal form in place (`GEOSNormalize`).
#[inline]
pub fn normalize(geom: &mut Geometry) {
    geom.normalize();
}

/// Returns a normalized clone of `geom`.
#[inline]
pub fn normalized(geom: &Geometry) -> Geometry {
    geom.normalized()
}

/// Returns a copy of `geom` with all component coordinate sequences reversed, preserving SRID
/// (`GEOSReverse`).
#[inline]
pub fn reverse(geom: &Geometry) -> Geometry {
    let mut out = geom.reverse();
    out.set_srid(geom.srid());
    out
}

/// Enforces consistent polygon ring orientation across `geom` in place (`GEOSOrientPolygons`).
///
/// If `exterior_cw` is `true`, exterior rings are oriented clockwise and interior holes
/// counter-clockwise; if `false`, exterior rings are oriented counter-clockwise and interior
/// holes clockwise.
///
/// Returns [`GeosError::UnsupportedOperation`] if `geom` contains a `CurvePolygon`.
pub fn orient_polygons(geom: &mut Geometry, exterior_cw: bool) -> GeosResult<()> {
    match geom {
        Geometry::Polygon(p) => {
            p.orient_rings(exterior_cw);
            Ok(())
        }
        Geometry::CurvePolygon(_) => Err(GeosError::unsupported_operation(
            "Curved geometries not supported.",
        )),
        Geometry::MultiPolygon(mp) => {
            for i in 0..mp.num_geometries() {
                if let Some(p) = mp.geometry_n_mut(i) {
                    p.orient_rings(exterior_cw);
                }
            }
            Ok(())
        }
        Geometry::MultiSurface(ms) => {
            for i in 0..ms.num_geometries() {
                if let Some(surface) = ms.geometry_n_mut(i) {
                    match surface {
                        Surface::Polygon(p) => p.orient_rings(exterior_cw),
                        Surface::CurvePolygon(_) => {
                            return Err(GeosError::unsupported_operation(
                                "Curved geometries not supported.",
                            ));
                        }
                    }
                }
            }
            Ok(())
        }
        Geometry::GeometryCollection(gc) => {
            for i in 0..gc.num_geometries() {
                if let Some(sub) = gc.geometry_n_mut(i) {
                    orient_polygons(sub, exterior_cw)?;
                }
            }
            Ok(())
        }
        Geometry::Point(_)
        | Geometry::LineString(_)
        | Geometry::LinearRing(_)
        | Geometry::MultiPoint(_)
        | Geometry::MultiLineString(_)
        | Geometry::CircularString(_)
        | Geometry::CompoundCurve(_)
        | Geometry::MultiCurve(_) => Ok(()),
    }
}

/// Returns a clone of `geom` with polygon rings oriented according to `exterior_cw`.
pub fn oriented_polygons(geom: &Geometry, exterior_cw: bool) -> GeosResult<Geometry> {
    let mut copy = geom.clone();
    orient_polygons(&mut copy, exterior_cw)?;
    Ok(copy)
}

// ============================================================================
// Coordinate Transformations (transform_xy / transform_xyz)
// ============================================================================

struct TransformXyMutator<F> {
    callback: F,
    error: Option<GeosError>,
}

impl<F> CoordinateMutator for TransformXyMutator<F>
where
    F: FnMut(&mut f64, &mut f64) -> GeosResult<()>,
{
    #[inline]
    fn is_done(&self) -> bool {
        self.error.is_some()
    }

    #[inline]
    fn filter_xy_mut(&mut self, coord: &mut CoordinateXY) {
        if self.error.is_some() {
            return;
        }
        if let Err(e) = (self.callback)(&mut coord.x, &mut coord.y) {
            self.error = Some(e);
        }
    }
}

/// Applies an `(x, y)` coordinate transform callback to every vertex in a clone of `geom`
/// (`GEOSGeom_transformXY`), preserving Z/M ordinates, SRID, and curved geometry types.
pub fn transform_xy<F>(geom: &Geometry, callback: F) -> GeosResult<Geometry>
where
    F: FnMut(&mut f64, &mut f64) -> GeosResult<()>,
{
    let mut ret = geom.clone();
    let mut filter = TransformXyMutator {
        callback,
        error: None,
    };
    ret.apply_rw(&mut filter);
    if let Some(err) = filter.error {
        return Err(err);
    }
    ret.geometry_changed();
    Ok(ret)
}

/// Applies an affine 2D coordinate transform `x' = ax * x + bx`, `y' = cy * y + dy` to a clone
/// of `geom`, preserving Z/M ordinates and SRID.
pub fn transform_xy_affine(
    geom: &Geometry,
    ax: f64,
    bx: f64,
    cy: f64,
    dy: f64,
) -> GeosResult<Geometry> {
    transform_xy(geom, |x, y| {
        *x = ax * *x + bx;
        *y = cy * *y + dy;
        Ok(())
    })
}

struct TransformXyzMutator<F> {
    callback: F,
    error: Option<GeosError>,
}

impl<F> CoordinateMutator for TransformXyzMutator<F>
where
    F: FnMut(&mut f64, &mut f64, &mut f64) -> GeosResult<()>,
{
    #[inline]
    fn is_done(&self) -> bool {
        self.error.is_some()
    }

    #[inline]
    fn filter_xy_mut(&mut self, _coord: &mut CoordinateXY) {
        // Matches C++ GEOS 3.15.1 Release behavior: GEOSGeom_transformXYZ only overrides
        // filter_rw(Coordinate*), so XYZ and XYZM coordinates are transformed while 2D/XYM
        // coordinates are left unchanged.
    }

    #[inline]
    fn filter_xyz_mut(&mut self, coord: &mut Coordinate) {
        if self.error.is_some() {
            return;
        }
        if let Err(e) = (self.callback)(&mut coord.x, &mut coord.y, &mut coord.z) {
            self.error = Some(e);
        }
    }

    #[inline]
    fn filter_xyzm_mut(&mut self, coord: &mut CoordinateXYZM) {
        if self.error.is_some() {
            return;
        }
        if let Err(e) = (self.callback)(&mut coord.x, &mut coord.y, &mut coord.z) {
            self.error = Some(e);
        }
    }
}

/// Applies an `(x, y, z)` coordinate transform callback to Z-bearing vertices in a clone of
/// `geom` (`GEOSGeom_transformXYZ`), leaving M ordinates unchanged and preserving SRID.
pub fn transform_xyz<F>(geom: &Geometry, callback: F) -> GeosResult<Geometry>
where
    F: FnMut(&mut f64, &mut f64, &mut f64) -> GeosResult<()>,
{
    let mut ret = geom.clone();
    let mut filter = TransformXyzMutator {
        callback,
        error: None,
    };
    ret.apply_rw(&mut filter);
    if let Some(err) = filter.error {
        return Err(err);
    }
    ret.geometry_changed();
    Ok(ret)
}

/// Applies an affine 3D coordinate transform `x' = ax * x + bx`, `y' = cy * y + dy`,
/// `z' = ez * z + fz` to Z-bearing vertices in a clone of `geom`, preserving M ordinates and SRID.
pub fn transform_xyz_affine(
    geom: &Geometry,
    ax: f64,
    bx: f64,
    cy: f64,
    dy: f64,
    ez: f64,
    fz: f64,
) -> GeosResult<Geometry> {
    transform_xyz(geom, |x, y, z| {
        *x = ax * *x + bx;
        *y = cy * *y + dy;
        *z = ez * *z + fz;
        Ok(())
    })
}

// ============================================================================
// Unique Points, Repeated Points, Densification, and Curve Conversion
// ============================================================================

/// Extracts all unique vertices of `geom` (deduplicated by 2D `(x, y)` in first-seen order) as
/// a `MultiPoint`, preserving SRID (`GEOSGeom_extractUniquePoints`).
pub fn extract_unique_points(geom: &Geometry) -> Geometry {
    let mut filter = UniqueCoordinateArrayFilter::new();
    geom.apply_ro(&mut filter);

    let factory = geom.factory();
    let points: Vec<Point> = filter
        .into_coords()
        .into_iter()
        .map(|c| {
            if c.z.is_nan() {
                factory.create_point_xy(c.to_xy())
            } else {
                factory.create_point_xyz(c)
            }
        })
        .collect();

    let mut out = Geometry::MultiPoint(factory.create_multi_point(points));
    out.set_srid(geom.srid());
    out
}

/// Removes consecutive repeated (within `tolerance`) and invalid coordinates from `geom`,
/// preserving SRID (`GEOSRemoveRepeatedPoints`).
pub fn remove_repeated_points(geom: &Geometry, tolerance: f64) -> GeosResult<Geometry> {
    let mut out = RepeatedPointRemover::remove_repeated_points(geom, tolerance)?;
    out.set_srid(geom.srid());
    Ok(out)
}

/// Densifies `geom` by inserting vertices so that no linear segment exceeds `tolerance`,
/// repairing rough densified polygonal areas via `IsValidOp` + `GeometryFixer` (matching GEOS
/// `Densifier::createValidArea`) and preserving SRID (`GEOSDensify`).
pub fn densify(geom: &Geometry, tolerance: f64) -> GeosResult<Geometry> {
    let mut out = Densifier::densify_with_area_fixer(geom, tolerance, |rough| {
        if IsValidOp::check_valid(&rough)? {
            Ok(rough)
        } else {
            GeometryFixer::fix(&rough)
        }
    })?;
    out.set_srid(geom.srid());
    Ok(out)
}

/// Converts curved components of `geom` into linear approximations according to `params`,
/// preserving SRID (`GEOSCurveToLine`).
pub fn curve_to_line(geom: &Geometry, params: &CurveToLineParams) -> GeosResult<Geometry> {
    let mut out = geom.linearized(params)?;
    out.set_srid(geom.srid());
    Ok(out)
}

/// Converts curved components of `geom` into linear approximations using default
/// [`CurveToLineParams`].
#[inline]
pub fn curve_to_line_default(geom: &Geometry) -> GeosResult<Geometry> {
    curve_to_line(geom, &CurveToLineParams::default())
}

/// Reconstructs circular arc curves from discretized linear segments of `geom` according to
/// `params`, preserving SRID (`GEOSLineToCurve`).
pub fn line_to_curve(geom: &Geometry, params: &LineToCurveParams) -> GeosResult<Geometry> {
    let mut out = LineToCurveConverter::get_curved_geometry(geom, params)?;
    out.set_srid(geom.srid());
    Ok(out)
}

/// Reconstructs circular arc curves from `geom` using default [`LineToCurveParams`].
#[inline]
pub fn line_to_curve_default(geom: &Geometry) -> GeosResult<Geometry> {
    line_to_curve(geom, &LineToCurveParams::default())
}

// ============================================================================
// Low-Level Coordinate Predicates
// ============================================================================

/// Computes the exact orientation index of point `P(px, py)` relative to directed line
/// `A(ax, ay) -> B(bx, by)` (`GEOSOrientationIndex`):
/// - `1` (`COUNTERCLOCKWISE` / `LEFT`)
/// - `-1` (`CLOCKWISE` / `RIGHT`)
/// - `0` (`COLLINEAR` / `STRAIGHT`)
///
/// Returns [`GeosError::IllegalArgument`] if `(px, py)` is non-finite.
#[inline]
pub fn orientation_index(ax: f64, ay: f64, bx: f64, by: f64, px: f64, py: f64) -> GeosResult<i32> {
    Orientation::try_index_xy(ax, ay, bx, by, px, py)
}

/// Computes the intersection point of closed 2D line segments `A(ax0, ay0)-(ax1, ay1)` and
/// `B(bx0, by0)-(bx1, by1)` (`GEOSSegmentIntersection`), returning `None` if they do not
/// intersect.
#[inline]
#[allow(clippy::too_many_arguments)]
pub fn segment_intersection(
    ax0: f64,
    ay0: f64,
    ax1: f64,
    ay1: f64,
    bx0: f64,
    by0: f64,
    bx1: f64,
    by1: f64,
) -> Option<CoordinateXY> {
    let a = LineSegment::from_xy(ax0, ay0, ax1, ay1);
    let b = LineSegment::from_xy(bx0, by0, bx1, by1);
    a.intersection(&b).map(|c| c.to_xy())
}

/// Computes the intersection point of closed 2D line segments `a0-a1` and `b0-b1`,
/// returning `None` if they do not intersect.
#[inline]
pub fn segment_intersection_coords(
    a0: CoordinateXY,
    a1: CoordinateXY,
    b0: CoordinateXY,
    b1: CoordinateXY,
) -> Option<CoordinateXY> {
    segment_intersection(a0.x, a0.y, a1.x, a1.y, b0.x, b0.y, b1.x, b1.y)
}

// ============================================================================
// Space-Filling Curves (Hilbert & Morton)
// ============================================================================

/// Computes the Hilbert curve index of `geom` within `extent` at precision `level` (`0..=16`)
/// (`GEOSHilbertCode`).
pub fn hilbert_code(geom: &Geometry, extent: &Geometry, level: u32) -> GeosResult<u32> {
    let encoder = HilbertEncoder::new(level, extent.envelope_internal())?;
    Ok(encoder.encode(geom.envelope_internal()))
}

/// Encodes integer grid point `(x, y)` along the Hilbert curve of `level` (`0..=16`).
#[inline]
pub fn hilbert_encode(level: u32, x: u32, y: u32) -> GeosResult<u32> {
    HilbertCode::encode(level, x, y)
}

/// Decodes Hilbert curve index `code` at `level` (`0..=16`) into grid coordinates.
#[inline]
pub fn hilbert_decode(level: u32, code: u32) -> GeosResult<CoordinateXY> {
    HilbertCode::decode(level, code).map(|c| c.to_xy())
}

/// Result of encoding and decoding a 2D Morton (Z-order) curve code.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct MortonCodeResult {
    /// Interleaved 32-bit Morton code.
    pub code: u32,
    /// Decoded X ordinate (`0..=65535`).
    pub x: u32,
    /// Decoded Y ordinate (`0..=65535`).
    pub y: u32,
}

/// Encodes `(x, y)` into its Morton (Z-order) code and decodes back `(x, y)`.
#[inline]
pub fn morton_code(x: u32, y: u32) -> MortonCodeResult {
    let code = MortonCode::encode_u32(x, y);
    let decoded = MortonCode::decode(code);
    MortonCodeResult {
        code,
        x: decoded.x as u32,
        y: decoded.y as u32,
    }
}

/// Encodes integer grid point `(x, y)` into its Morton (Z-order) code.
#[inline]
pub fn morton_encode(x: i32, y: i32) -> u32 {
    MortonCode::encode(x, y)
}

/// Decodes Morton code `code` into its 2D grid coordinate.
#[inline]
pub fn morton_decode(code: u32) -> CoordinateXY {
    MortonCode::decode(code).to_xy()
}

// ============================================================================
// Minimum Spanning Tree (Kruskal)
// ============================================================================

/// Detailed summary of Kruskal's Minimum Spanning Tree / Forest over curve geometries.
#[derive(Debug, Clone, PartialEq)]
pub struct MinimumSpanningTreeResult {
    /// Per-input 1-based component ID (`0` if not selected, non-curve, empty, or closed).
    pub component_ids: Vec<usize>,
    /// Number of edges selected in the MST / forest.
    pub selected_count: usize,
    /// Original input indices of selected edges (in ascending input order).
    pub selected: Vec<usize>,
    /// Input indices grouped by 1-based component ID (`component_groups[cid - 1]`).
    pub component_groups: Vec<Vec<usize>>,
    /// Total length of all selected MST edges.
    pub total_length: f64,
}

/// Computes Kruskal's Minimum Spanning Tree / Forest over `geoms` (`GEOSMinimumSpanningTree`).
///
/// Only `LineString`, `CircularString`, and `CompoundCurve` geometries participate as graph
/// edges; other geometry types, empty curves, and closed loops receive component ID `0`.
#[inline]
pub fn minimum_spanning_tree(geoms: &[Geometry]) -> Vec<usize> {
    SpanningTree::mst_geometries(geoms)
}

/// Computes Kruskal's Minimum Spanning Tree / Forest and returns a structured
/// [`MinimumSpanningTreeResult`] summary (`selectedCount`, `selected`, `componentGroups`,
/// `totalLength`).
pub fn minimum_spanning_tree_summary(geoms: &[Geometry]) -> MinimumSpanningTreeResult {
    let component_ids = SpanningTree::mst_geometries(geoms);
    let max_cid = component_ids.iter().copied().max().unwrap_or(0);
    let mut component_groups = vec![Vec::new(); max_cid];
    let mut selected = Vec::new();
    let mut total_length = 0.0;

    for (idx, &cid) in component_ids.iter().enumerate() {
        if cid > 0 {
            selected.push(idx);
            component_groups[cid - 1].push(idx);
            total_length += geoms[idx].length();
        }
    }

    MinimumSpanningTreeResult {
        selected_count: selected.len(),
        selected,
        component_groups,
        total_length,
        component_ids,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::{geom_from_wkt, geom_to_wkt};

    #[test]
    fn geom_info_and_inspection_cover_all_categories() {
        let mut poly =
            geom_from_wkt("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0), (2 2, 2 4, 4 4, 4 2, 2 2))")
                .unwrap();
        set_srid(&mut poly, 4326);
        assert_eq!(get_srid(&poly), 4326);

        let info = geom_info(&poly, None);
        assert_eq!(info.type_id, GeometryTypeId::Polygon);
        assert_eq!(info.type_name, "Polygon");
        assert_eq!(info.dim, 2);
        assert_eq!(info.coord_dim, 2);
        assert!(!info.has_z);
        assert!(!info.has_m);
        assert!(!info.is_empty);
        assert_eq!(info.num_coords, 10);
        assert_eq!(info.num_geometries, 1);
        assert_eq!(info.srid, 4326);
        assert!((info.area - 96.0).abs() < 1e-12);
        assert!((info.length - 48.0).abs() < 1e-12);
        assert_eq!(info.extent, Some([0.0, 0.0, 10.0, 10.0]));
        assert_eq!(info.is_closed, None);
        assert_eq!(info.is_ring, None);
        assert_eq!(info.is_ccw, Some(true));
        assert_eq!(info.num_interior_rings, Some(1));

        assert_eq!(get_num_interior_rings(&poly).unwrap(), 1);
        assert_eq!(get_exterior_ring(&poly).unwrap().num_points(), 5);
        assert_eq!(get_interior_ring_n(&poly, 0).unwrap().num_points(), 5);
        assert!(get_interior_ring_n(&poly, 1).is_err());

        // Point inspection (ZM)
        let pt = geom_from_wkt("POINT ZM (1 2 3 4)").unwrap();
        assert_eq!(geom_get_x(&pt).unwrap(), 1.0);
        assert_eq!(geom_get_y(&pt).unwrap(), 2.0);
        assert_eq!(geom_get_z(&pt).unwrap(), 3.0);
        assert_eq!(geom_get_m(&pt).unwrap(), 4.0);
        assert_eq!(geom_get_coordinate_dimension(&pt), 4);
        assert!(has_z(&pt) && has_m(&pt));

        // Curve inspection: closed simple ring vs self-intersecting bowtie vs open line
        let ring = geom_from_wkt("LINESTRING (0 0, 4 0, 4 4, 0 4, 0 0)").unwrap();
        let ring_info = geom_info(&ring, None);
        assert_eq!(ring_info.is_closed, Some(true));
        assert_eq!(ring_info.is_ring, Some(true));
        assert_eq!(ring_info.is_ccw, Some(true));
        assert_eq!(geom_get_num_points(&ring).unwrap(), 5);
        assert_eq!(
            geom_get_point_n(&ring, 2).unwrap().coordinate().unwrap(),
            CoordinateXY::new(4.0, 4.0)
        );
        assert_eq!(
            geom_get_start_point(&ring).unwrap().coordinate().unwrap(),
            CoordinateXY::new(0.0, 0.0)
        );
        assert_eq!(
            geom_get_end_point(&ring).unwrap().coordinate().unwrap(),
            CoordinateXY::new(0.0, 0.0)
        );

        let bowtie = geom_from_wkt("LINESTRING (0 0, 4 4, 4 0, 0 4, 0 0)").unwrap();
        assert!(is_closed(&bowtie).unwrap());
        assert!(!is_ring(&bowtie).unwrap());

        let open = geom_from_wkt("LINESTRING (0 0, 1 1, 2 0)").unwrap();
        assert!(!is_closed(&open).unwrap());
        assert!(!is_ring(&open).unwrap());

        // CompoundCurve num_curves / curve_n
        let cc =
            geom_from_wkt("COMPOUNDCURVE (CIRCULARSTRING (0 0, 1 1, 2 0), (2 0, 4 0))").unwrap();
        assert_eq!(get_num_curves(&cc), 2);
        assert_eq!(
            get_curve_n(&cc, 0).unwrap().geometry_type_id(),
            GeometryTypeId::CircularString
        );
        assert_eq!(
            get_curve_n(&cc, 1).unwrap().geometry_type_id(),
            GeometryTypeId::LineString
        );
        assert!(get_curve_n(&cc, 2).is_none());

        // Empty point extent is None; getX fails cleanly
        let empty_pt = create_empty_point();
        assert!(geom_get_extent(&empty_pt).is_none());
        assert!(geom_get_x(&empty_pt).is_err());
        assert_eq!(geom_get_precision(&empty_pt), 0.0);
    }

    #[test]
    fn construction_collection_release_and_rectangle() {
        let rect = create_rectangle(1.0, 2.0, 5.0, 6.0);
        assert_eq!(geom_type_id(&rect), GeometryTypeId::Polygon);
        assert!((area(&rect) - 16.0).abs() < 1e-12);
        assert_eq!(geom_get_extent(&rect), Some([1.0, 2.0, 5.0, 6.0]));

        // Degenerate rectangle -> Point
        let pt_rect = create_rectangle(3.0, 4.0, 3.0, 4.0);
        assert_eq!(geom_type_id(&pt_rect), GeometryTypeId::Point);

        let p1 = create_point_from_xy(0.0, 0.0);
        let p2 = create_point_from_xy(2.0, 3.0);
        let mp = create_collection(GeometryTypeId::MultiPoint, vec![p1, p2]).unwrap();
        assert_eq!(get_num_geometries(&mp), 2);
        let env = envelope(&mp);
        assert_eq!(geom_get_extent(&env), Some([0.0, 0.0, 2.0, 3.0]));

        let released = release_collection(mp).unwrap();
        assert_eq!(released.len(), 2);
        assert!(release_collection(create_point_from_xy(0.0, 0.0)).is_err());
        assert!(create_collection(GeometryTypeId::Point, Vec::new()).is_err());
    }

    #[test]
    fn normalize_reverse_and_orient_polygons() {
        let mut poly =
            geom_from_wkt("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0), (2 2, 4 2, 4 4, 2 4, 2 2))")
                .unwrap();
        set_srid(&mut poly, 3857);

        // Exterior CW, hole CCW
        orient_polygons(&mut poly, true).unwrap();
        let p = poly.as_polygon().unwrap();
        assert!(!coord_seq_is_ccw(p.exterior_ring().coordinates_ro()));
        assert!(coord_seq_is_ccw(
            p.interior_ring_n(0).unwrap().coordinates_ro()
        ));

        // Exterior CCW, hole CW
        let ccw_poly = oriented_polygons(&poly, false).unwrap();
        let p2 = ccw_poly.as_polygon().unwrap();
        assert!(coord_seq_is_ccw(p2.exterior_ring().coordinates_ro()));
        assert!(!coord_seq_is_ccw(
            p2.interior_ring_n(0).unwrap().coordinates_ro()
        ));

        // CurvePolygon rejected cleanly by orient_polygons
        let mut cp =
            geom_from_wkt("CURVEPOLYGON (CIRCULARSTRING (0 0, 4 4, 8 0, 4 -4, 0 0))").unwrap();
        assert!(orient_polygons(&mut cp, false).is_err());

        // Reverse preserves SRID and reverses sequence
        let mut ls = geom_from_wkt("LINESTRING (0 0, 1 2, 3 4)").unwrap();
        set_srid(&mut ls, 4326);
        let rev = reverse(&ls);
        assert_eq!(rev.srid(), 4326);
        assert_eq!(geom_to_wkt(&rev), "LINESTRING (3 4, 1 2, 0 0)");

        // Normalize makes reversed identical to normalized original
        let norm_a = normalized(&ls);
        let norm_b = normalized(&rev);
        assert!(norm_a.equals_identical(&norm_b));
    }

    #[test]
    fn transform_xy_and_transform_xyz_and_error_propagation() {
        let mut pt_zm = geom_from_wkt("POINT ZM (2 3 4 99)").unwrap();
        set_srid(&mut pt_zm, 4326);

        let moved_xy = transform_xy_affine(&pt_zm, 2.0, 10.0, 3.0, -1.0).unwrap();
        assert_eq!(moved_xy.srid(), 4326);
        assert_eq!(geom_to_wkt(&moved_xy), "POINT ZM (14 8 4 99)");

        let moved_xyz = transform_xyz_affine(&pt_zm, 2.0, 1.0, 3.0, 2.0, 10.0, 5.0).unwrap();
        assert_eq!(moved_xyz.srid(), 4326);
        assert_eq!(geom_to_wkt(&moved_xyz), "POINT ZM (5 11 45 99)");

        // Callback error propagates cleanly
        let err = transform_xy(&pt_zm, |_, _| Err(GeosError::generic("transform failed")));
        assert!(err.is_err());

        // Curved geometry supported in transform_xy
        let arc = geom_from_wkt("CIRCULARSTRING (0 0, 1 1, 2 0)").unwrap();
        let shifted = transform_xy_affine(&arc, 1.0, 5.0, 1.0, 10.0).unwrap();
        assert_eq!(geom_to_wkt(&shifted), "CIRCULARSTRING (5 10, 6 11, 7 10)");
    }

    #[test]
    fn unique_points_repeated_points_densify_and_curve_conversion() {
        let mut poly = geom_from_wkt("POLYGON ((0 0, 4 0, 4 4, 0 4, 0 0))").unwrap();
        set_srid(&mut poly, 4326);
        let uniq = extract_unique_points(&poly);
        assert_eq!(uniq.srid(), 4326);
        assert_eq!(uniq.geometry_type_id(), GeometryTypeId::MultiPoint);
        assert_eq!(uniq.num_geometries(), 4);

        let dup_line = geom_from_wkt("LINESTRING (0 0, 0 0, 1 0, 1.05 0, 5 0)").unwrap();
        let cleaned = remove_repeated_points(&dup_line, 0.1).unwrap();
        assert_eq!(geom_to_wkt(&cleaned), "LINESTRING (0 0, 1 0, 5 0)");

        let dense = densify(&poly, 2.0).unwrap();
        assert_eq!(dense.srid(), 4326);
        assert_eq!(dense.as_polygon().unwrap().exterior_ring().num_points(), 9);

        // Curve <-> Line roundtrip
        let arc = geom_from_wkt("CIRCULARSTRING (1 0, 0 1, -1 0)").unwrap();
        let ctl = CurveToLineParams::from_step_size_degrees(10.0).unwrap();
        let lin = curve_to_line(&arc, &ctl).unwrap();
        assert_eq!(lin.geometry_type_id(), GeometryTypeId::LineString);
        let recurved = line_to_curve_default(&lin).unwrap();
        assert_eq!(recurved.geometry_type_id(), GeometryTypeId::CircularString);
    }

    #[test]
    fn predicates_space_filling_curves_and_mst() {
        // orientation_index
        assert_eq!(orientation_index(0.0, 0.0, 1.0, 1.0, 0.0, 1.0).unwrap(), 1);
        assert_eq!(orientation_index(0.0, 0.0, 1.0, 1.0, 1.0, 0.0).unwrap(), -1);
        assert_eq!(orientation_index(0.0, 0.0, 1.0, 1.0, 2.0, 2.0).unwrap(), 0);
        assert!(orientation_index(0.0, 0.0, 1.0, 1.0, f64::NAN, 0.0).is_err());

        // segment_intersection
        assert_eq!(
            segment_intersection(0.0, 0.0, 2.0, 2.0, 0.0, 2.0, 2.0, 0.0),
            Some(CoordinateXY::new(1.0, 1.0))
        );
        assert_eq!(
            segment_intersection(0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 1.0, 1.0),
            None
        );

        // hilbert_code & morton_code
        let extent = create_rectangle(0.0, 0.0, 10.0, 10.0);
        let p_low = create_point_from_xy(0.5, 0.5);
        let p_high = create_point_from_xy(9.5, 0.5);
        let c_low = hilbert_code(&p_low, &extent, 16).unwrap();
        let c_high = hilbert_code(&p_high, &extent, 16).unwrap();
        assert!(c_low < c_high);
        assert!(hilbert_code(&p_low, &extent, 17).is_err());

        let m = morton_code(5, 9);
        assert_eq!(m.x, 5);
        assert_eq!(m.y, 9);
        assert_eq!(m.code, morton_encode(5, 9));
        assert_eq!(morton_decode(m.code), CoordinateXY::new(5.0, 9.0));

        // minimum_spanning_tree & summary
        let edges = vec![
            geom_from_wkt("LINESTRING (0 0, 3 4)").unwrap(), // 5.0 (cycle)
            geom_from_wkt("LINESTRING (0 0, 3 0)").unwrap(), // 3.0 (selected)
            geom_from_wkt("LINESTRING (3 0, 3 4)").unwrap(), // 4.0 (selected)
            geom_from_wkt("LINESTRING (10 0, 11 0)").unwrap(), // 1.0 (component 1)
        ];
        let summary = minimum_spanning_tree_summary(&edges);
        assert_eq!(summary.component_ids, vec![0, 2, 2, 1]);
        assert_eq!(summary.selected_count, 3);
        assert_eq!(summary.selected, vec![1, 2, 3]);
        assert_eq!(summary.component_groups, vec![vec![3], vec![1, 2]]);
        assert!((summary.total_length - 8.0).abs() < 1e-12);
    }

    #[test]
    fn multithreaded_determinism_across_4_threads() {
        let poly =
            geom_from_wkt("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0), (2 2, 2 4, 4 4, 4 2, 2 2))")
                .unwrap();
        let arc = geom_from_wkt("CIRCULARSTRING (1 0, 0 1, -1 0)").unwrap();
        let extent = create_rectangle(0.0, 0.0, 10.0, 10.0);

        let run_once = || {
            let info = geom_info(&poly, Some(4326));
            let moved = transform_xy_affine(&poly, 2.0, 1.0, 2.0, -3.0).unwrap();
            let uniq = extract_unique_points(&moved);
            let lin = curve_to_line_default(&arc).unwrap();
            let h = hilbert_code(&poly, &extent, 12).unwrap();
            let m = morton_code(123, 456);
            (info, geom_to_wkt(&uniq), geom_to_wkt(&lin), h, m)
        };

        let baseline = run_once();
        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run_once)).collect();
            for handle in handles {
                assert_eq!(handle.join().unwrap(), baseline);
            }
        });
    }
}
