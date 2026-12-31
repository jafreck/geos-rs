//! Conversions between `geos-rs` and [`geo_types`] 2D (`f64`) geometries.
//!
//! Enabled via the optional `geo-types` Cargo feature (disabled by default so `geos-rs`
//! maintains zero default dependencies).
//!
//! # Notes on Semantics
//!
//! - **Dimensions & SRID:** [`geo_types`] geometries are 2D (`f64` X/Y) without SRID metadata.
//!   Converting from `geos-rs` to `geo_types` projects coordinates to 2D `(x, y)` and drops any
//!   `Z`, `M`, or SRID values.
//! - **Empty points:** [`geo_types::Point`] cannot represent `POINT EMPTY`; converting an empty
//!   [`Point`] (or a [`MultiPoint`] / [`GeometryCollection`] containing an empty [`Point`]) into
//!   `geo_types` returns [`GeosError::IllegalArgument`]. Empty `LineString`, `Polygon`,
//!   `MultiPoint`, `MultiLineString`, `MultiPolygon`, and `GeometryCollection` values convert
//!   losslessly.
//! - **Curved geometries:** [`geo_types`] has no curved geometry types. Converting
//!   [`CircularString`](crate::CircularString), [`CompoundCurve`](crate::CompoundCurve),
//!   [`CurvePolygon`](crate::CurvePolygon), [`MultiCurve`](crate::MultiCurve), or
//!   [`MultiSurface`](crate::MultiSurface) returns [`GeosError::UnsupportedOperation`]; call
//!   [`Geometry::curve_to_line`] first if you want a linearized `geo_types` geometry.
//! - **Validation:** Converting from `geo_types` into `geos-rs` enforces GEOS structural
//!   invariants (e.g., a `LineString` cannot have exactly 1 vertex, and non-empty `Polygon` rings
//!   must have at least 4 coordinates and be closed).
//!
//! # Example
//!
//! ```rust
//! # #[cfg(feature = "geo-types")]
//! # fn main() -> geos_rs::GeosResult<()> {
//! use geos_rs::Geometry;
//!
//! let rect = geo_types::Rect::new(
//!     geo_types::coord! { x: 0.0, y: 0.0 },
//!     geo_types::coord! { x: 10.0, y: 10.0 },
//! );
//! let geom: Geometry = rect.into();
//! let buffered = geom.buffer_default(1.0)?;
//! let back: geo_types::Geometry<f64> = buffered.try_into()?;
//! assert!(matches!(back, geo_types::Geometry::Polygon(_)));
//! # Ok(())
//! # }
//! # #[cfg(not(feature = "geo-types"))]
//! # fn main() {}
//! ```

use crate::core::{CoordinateSequence, CoordinateXY, GeosError, GeosResult};
use crate::geom::{
    Geometry, GeometryCollection, GeometryFactory, GeometryRef, LineString, LinearRing,
    MultiLineString, MultiPoint, MultiPolygon, Point, Polygon,
};

#[inline]
fn seq_from_geo_coords(coords: &[geo_types::Coord<f64>]) -> CoordinateSequence {
    let mut seq = CoordinateSequence::with_zm_capacity(coords.len(), false, false);
    for c in coords {
        seq.push_xy(c.x, c.y);
    }
    seq
}

#[inline]
fn geo_coords_from_seq(seq: &CoordinateSequence) -> Vec<geo_types::Coord<f64>> {
    let mut out = Vec::with_capacity(seq.len());
    for i in 0..seq.len() {
        let c = seq.get_xy(i);
        out.push(geo_types::Coord { x: c.x, y: c.y });
    }
    out
}

// ============================================================================
// CoordinateXY <-> geo_types::Coord<f64>
// ============================================================================

impl From<geo_types::Coord<f64>> for CoordinateXY {
    #[inline]
    fn from(c: geo_types::Coord<f64>) -> Self {
        Self::new(c.x, c.y)
    }
}

impl From<CoordinateXY> for geo_types::Coord<f64> {
    #[inline]
    fn from(c: CoordinateXY) -> Self {
        Self { x: c.x, y: c.y }
    }
}

// ============================================================================
// geo_types -> geos-rs
// ============================================================================

impl From<&geo_types::Point<f64>> for Point {
    fn from(p: &geo_types::Point<f64>) -> Self {
        let gf = GeometryFactory::default();
        Self::from_xy(CoordinateXY::new(p.x(), p.y()), &gf)
    }
}

impl From<geo_types::Point<f64>> for Point {
    #[inline]
    fn from(p: geo_types::Point<f64>) -> Self {
        Self::from(&p)
    }
}

impl From<&geo_types::Point<f64>> for Geometry {
    #[inline]
    fn from(p: &geo_types::Point<f64>) -> Self {
        Self::Point(Point::from(p))
    }
}

impl From<geo_types::Point<f64>> for Geometry {
    #[inline]
    fn from(p: geo_types::Point<f64>) -> Self {
        Self::Point(Point::from(p))
    }
}

impl From<&geo_types::Line<f64>> for LineString {
    fn from(line: &geo_types::Line<f64>) -> Self {
        let gf = GeometryFactory::default();
        let coords = CoordinateSequence::from_xy(&[
            CoordinateXY::new(line.start.x, line.start.y),
            CoordinateXY::new(line.end.x, line.end.y),
        ]);
        // Two points always satisfy the LineString length invariant (0 or >= 2).
        Self::from_sequence(coords, &gf).expect("2-point LineString is always valid")
    }
}

impl From<geo_types::Line<f64>> for LineString {
    #[inline]
    fn from(line: geo_types::Line<f64>) -> Self {
        Self::from(&line)
    }
}

impl From<&geo_types::Line<f64>> for Geometry {
    #[inline]
    fn from(line: &geo_types::Line<f64>) -> Self {
        Self::LineString(LineString::from(line))
    }
}

impl From<geo_types::Line<f64>> for Geometry {
    #[inline]
    fn from(line: geo_types::Line<f64>) -> Self {
        Self::LineString(LineString::from(line))
    }
}

impl From<&geo_types::Rect<f64>> for Polygon {
    fn from(rect: &geo_types::Rect<f64>) -> Self {
        let gf = GeometryFactory::default();
        let min = rect.min();
        let max = rect.max();
        let ring = LinearRing::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(min.x, min.y),
                CoordinateXY::new(max.x, min.y),
                CoordinateXY::new(max.x, max.y),
                CoordinateXY::new(min.x, max.y),
                CoordinateXY::new(min.x, min.y),
            ]),
            &gf,
        )
        .expect("closed 5-point rectangle ring is always valid");
        Self::from_shell(ring, &gf).expect("closed shell with no holes is always valid")
    }
}

impl From<geo_types::Rect<f64>> for Polygon {
    #[inline]
    fn from(rect: geo_types::Rect<f64>) -> Self {
        Self::from(&rect)
    }
}

impl From<&geo_types::Rect<f64>> for Geometry {
    #[inline]
    fn from(rect: &geo_types::Rect<f64>) -> Self {
        Self::Polygon(Polygon::from(rect))
    }
}

impl From<geo_types::Rect<f64>> for Geometry {
    #[inline]
    fn from(rect: geo_types::Rect<f64>) -> Self {
        Self::Polygon(Polygon::from(rect))
    }
}

impl From<&geo_types::Triangle<f64>> for Polygon {
    fn from(tri: &geo_types::Triangle<f64>) -> Self {
        let gf = GeometryFactory::default();
        let [a, b, c] = tri.to_array();
        let ring = LinearRing::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(a.x, a.y),
                CoordinateXY::new(b.x, b.y),
                CoordinateXY::new(c.x, c.y),
                CoordinateXY::new(a.x, a.y),
            ]),
            &gf,
        )
        .expect("closed 4-point triangle ring is always valid");
        Self::from_shell(ring, &gf).expect("closed shell with no holes is always valid")
    }
}

impl From<geo_types::Triangle<f64>> for Polygon {
    #[inline]
    fn from(tri: geo_types::Triangle<f64>) -> Self {
        Self::from(&tri)
    }
}

impl From<&geo_types::Triangle<f64>> for Geometry {
    #[inline]
    fn from(tri: &geo_types::Triangle<f64>) -> Self {
        Self::Polygon(Polygon::from(tri))
    }
}

impl From<geo_types::Triangle<f64>> for Geometry {
    #[inline]
    fn from(tri: geo_types::Triangle<f64>) -> Self {
        Self::Polygon(Polygon::from(tri))
    }
}

impl TryFrom<&geo_types::LineString<f64>> for LineString {
    type Error = GeosError;

    fn try_from(ls: &geo_types::LineString<f64>) -> GeosResult<Self> {
        let gf = GeometryFactory::default();
        if ls.0.is_empty() {
            return Ok(Self::empty(false, false, &gf));
        }
        Self::from_sequence(seq_from_geo_coords(&ls.0), &gf)
    }
}

impl TryFrom<geo_types::LineString<f64>> for LineString {
    type Error = GeosError;

    #[inline]
    fn try_from(ls: geo_types::LineString<f64>) -> GeosResult<Self> {
        Self::try_from(&ls)
    }
}

impl TryFrom<&geo_types::LineString<f64>> for Geometry {
    type Error = GeosError;

    #[inline]
    fn try_from(ls: &geo_types::LineString<f64>) -> GeosResult<Self> {
        Ok(Self::LineString(LineString::try_from(ls)?))
    }
}

impl TryFrom<geo_types::LineString<f64>> for Geometry {
    type Error = GeosError;

    #[inline]
    fn try_from(ls: geo_types::LineString<f64>) -> GeosResult<Self> {
        Self::try_from(&ls)
    }
}

fn linear_ring_from_geo(
    ls: &geo_types::LineString<f64>,
    gf: &GeometryFactory,
) -> GeosResult<LinearRing> {
    if ls.0.is_empty() {
        return Ok(LinearRing::empty(false, false, gf));
    }
    LinearRing::from_sequence(seq_from_geo_coords(&ls.0), gf)
}

impl TryFrom<&geo_types::Polygon<f64>> for Polygon {
    type Error = GeosError;

    fn try_from(poly: &geo_types::Polygon<f64>) -> GeosResult<Self> {
        let gf = GeometryFactory::default();
        let shell = linear_ring_from_geo(poly.exterior(), &gf)?;
        let mut holes = Vec::with_capacity(poly.interiors().len());
        for interior in poly.interiors() {
            holes.push(linear_ring_from_geo(interior, &gf)?);
        }
        Self::new(shell, holes, &gf)
    }
}

impl TryFrom<geo_types::Polygon<f64>> for Polygon {
    type Error = GeosError;

    #[inline]
    fn try_from(poly: geo_types::Polygon<f64>) -> GeosResult<Self> {
        Self::try_from(&poly)
    }
}

impl TryFrom<&geo_types::Polygon<f64>> for Geometry {
    type Error = GeosError;

    #[inline]
    fn try_from(poly: &geo_types::Polygon<f64>) -> GeosResult<Self> {
        Ok(Self::Polygon(Polygon::try_from(poly)?))
    }
}

impl TryFrom<geo_types::Polygon<f64>> for Geometry {
    type Error = GeosError;

    #[inline]
    fn try_from(poly: geo_types::Polygon<f64>) -> GeosResult<Self> {
        Self::try_from(&poly)
    }
}

impl From<&geo_types::MultiPoint<f64>> for MultiPoint {
    fn from(mp: &geo_types::MultiPoint<f64>) -> Self {
        let gf = GeometryFactory::default();
        let pts = mp.0.iter().map(Point::from).collect();
        Self::new(pts, &gf)
    }
}

impl From<geo_types::MultiPoint<f64>> for MultiPoint {
    #[inline]
    fn from(mp: geo_types::MultiPoint<f64>) -> Self {
        Self::from(&mp)
    }
}

impl From<&geo_types::MultiPoint<f64>> for Geometry {
    #[inline]
    fn from(mp: &geo_types::MultiPoint<f64>) -> Self {
        Self::MultiPoint(MultiPoint::from(mp))
    }
}

impl From<geo_types::MultiPoint<f64>> for Geometry {
    #[inline]
    fn from(mp: geo_types::MultiPoint<f64>) -> Self {
        Self::MultiPoint(MultiPoint::from(mp))
    }
}

impl TryFrom<&geo_types::MultiLineString<f64>> for MultiLineString {
    type Error = GeosError;

    fn try_from(mls: &geo_types::MultiLineString<f64>) -> GeosResult<Self> {
        let gf = GeometryFactory::default();
        let mut lines = Vec::with_capacity(mls.0.len());
        for ls in &mls.0 {
            lines.push(LineString::try_from(ls)?);
        }
        Ok(Self::new(lines, &gf))
    }
}

impl TryFrom<geo_types::MultiLineString<f64>> for MultiLineString {
    type Error = GeosError;

    #[inline]
    fn try_from(mls: geo_types::MultiLineString<f64>) -> GeosResult<Self> {
        Self::try_from(&mls)
    }
}

impl TryFrom<&geo_types::MultiLineString<f64>> for Geometry {
    type Error = GeosError;

    #[inline]
    fn try_from(mls: &geo_types::MultiLineString<f64>) -> GeosResult<Self> {
        Ok(Self::MultiLineString(MultiLineString::try_from(mls)?))
    }
}

impl TryFrom<geo_types::MultiLineString<f64>> for Geometry {
    type Error = GeosError;

    #[inline]
    fn try_from(mls: geo_types::MultiLineString<f64>) -> GeosResult<Self> {
        Self::try_from(&mls)
    }
}

impl TryFrom<&geo_types::MultiPolygon<f64>> for MultiPolygon {
    type Error = GeosError;

    fn try_from(mp: &geo_types::MultiPolygon<f64>) -> GeosResult<Self> {
        let gf = GeometryFactory::default();
        let mut polys = Vec::with_capacity(mp.0.len());
        for poly in &mp.0 {
            polys.push(Polygon::try_from(poly)?);
        }
        Ok(Self::new(polys, &gf))
    }
}

impl TryFrom<geo_types::MultiPolygon<f64>> for MultiPolygon {
    type Error = GeosError;

    #[inline]
    fn try_from(mp: geo_types::MultiPolygon<f64>) -> GeosResult<Self> {
        Self::try_from(&mp)
    }
}

impl TryFrom<&geo_types::MultiPolygon<f64>> for Geometry {
    type Error = GeosError;

    #[inline]
    fn try_from(mp: &geo_types::MultiPolygon<f64>) -> GeosResult<Self> {
        Ok(Self::MultiPolygon(MultiPolygon::try_from(mp)?))
    }
}

impl TryFrom<geo_types::MultiPolygon<f64>> for Geometry {
    type Error = GeosError;

    #[inline]
    fn try_from(mp: geo_types::MultiPolygon<f64>) -> GeosResult<Self> {
        Self::try_from(&mp)
    }
}

impl TryFrom<&geo_types::GeometryCollection<f64>> for GeometryCollection {
    type Error = GeosError;

    fn try_from(gc: &geo_types::GeometryCollection<f64>) -> GeosResult<Self> {
        let gf = GeometryFactory::default();
        let mut geoms = Vec::with_capacity(gc.0.len());
        for g in &gc.0 {
            geoms.push(Geometry::try_from(g)?);
        }
        Ok(Self::new(geoms, &gf))
    }
}

impl TryFrom<geo_types::GeometryCollection<f64>> for GeometryCollection {
    type Error = GeosError;

    #[inline]
    fn try_from(gc: geo_types::GeometryCollection<f64>) -> GeosResult<Self> {
        Self::try_from(&gc)
    }
}

impl TryFrom<&geo_types::GeometryCollection<f64>> for Geometry {
    type Error = GeosError;

    #[inline]
    fn try_from(gc: &geo_types::GeometryCollection<f64>) -> GeosResult<Self> {
        Ok(Self::GeometryCollection(GeometryCollection::try_from(gc)?))
    }
}

impl TryFrom<geo_types::GeometryCollection<f64>> for Geometry {
    type Error = GeosError;

    #[inline]
    fn try_from(gc: geo_types::GeometryCollection<f64>) -> GeosResult<Self> {
        Self::try_from(&gc)
    }
}

impl TryFrom<&geo_types::Geometry<f64>> for Geometry {
    type Error = GeosError;

    fn try_from(g: &geo_types::Geometry<f64>) -> GeosResult<Self> {
        match g {
            geo_types::Geometry::Point(p) => Ok(Self::from(p)),
            geo_types::Geometry::Line(l) => Ok(Self::from(l)),
            geo_types::Geometry::LineString(ls) => Self::try_from(ls),
            geo_types::Geometry::Polygon(p) => Self::try_from(p),
            geo_types::Geometry::MultiPoint(mp) => Ok(Self::from(mp)),
            geo_types::Geometry::MultiLineString(mls) => Self::try_from(mls),
            geo_types::Geometry::MultiPolygon(mp) => Self::try_from(mp),
            geo_types::Geometry::GeometryCollection(gc) => Self::try_from(gc),
            geo_types::Geometry::Rect(r) => Ok(Self::from(r)),
            geo_types::Geometry::Triangle(t) => Ok(Self::from(t)),
        }
    }
}

impl TryFrom<geo_types::Geometry<f64>> for Geometry {
    type Error = GeosError;

    #[inline]
    fn try_from(g: geo_types::Geometry<f64>) -> GeosResult<Self> {
        Self::try_from(&g)
    }
}

// ============================================================================
// geos-rs -> geo_types
// ============================================================================

impl TryFrom<&Point> for geo_types::Point<f64> {
    type Error = GeosError;

    fn try_from(pt: &Point) -> GeosResult<Self> {
        match pt.coordinate() {
            Some(c) => Ok(Self::new(c.x, c.y)),
            None => Err(GeosError::illegal_argument(
                "cannot convert empty Point to geo_types::Point",
            )),
        }
    }
}

impl TryFrom<Point> for geo_types::Point<f64> {
    type Error = GeosError;

    #[inline]
    fn try_from(pt: Point) -> GeosResult<Self> {
        Self::try_from(&pt)
    }
}

impl From<&LineString> for geo_types::LineString<f64> {
    fn from(ls: &LineString) -> Self {
        Self(geo_coords_from_seq(ls.coordinates_ro()))
    }
}

impl From<LineString> for geo_types::LineString<f64> {
    #[inline]
    fn from(ls: LineString) -> Self {
        Self::from(&ls)
    }
}

impl From<&LinearRing> for geo_types::LineString<f64> {
    fn from(lr: &LinearRing) -> Self {
        Self(geo_coords_from_seq(lr.coordinates_ro()))
    }
}

impl From<LinearRing> for geo_types::LineString<f64> {
    #[inline]
    fn from(lr: LinearRing) -> Self {
        Self::from(&lr)
    }
}

impl From<&Polygon> for geo_types::Polygon<f64> {
    fn from(poly: &Polygon) -> Self {
        let exterior = geo_types::LineString::from(poly.exterior_ring());
        let mut interiors = Vec::with_capacity(poly.num_interior_rings());
        for i in 0..poly.num_interior_rings() {
            if let Some(hole) = poly.interior_ring_n(i) {
                interiors.push(geo_types::LineString::from(hole));
            }
        }
        Self::new(exterior, interiors)
    }
}

impl From<Polygon> for geo_types::Polygon<f64> {
    #[inline]
    fn from(poly: Polygon) -> Self {
        Self::from(&poly)
    }
}

impl TryFrom<&MultiPoint> for geo_types::MultiPoint<f64> {
    type Error = GeosError;

    fn try_from(mp: &MultiPoint) -> GeosResult<Self> {
        let mut pts = Vec::with_capacity(mp.num_geometries());
        for pt in mp.geometries() {
            pts.push(geo_types::Point::try_from(pt)?);
        }
        Ok(Self(pts))
    }
}

impl TryFrom<MultiPoint> for geo_types::MultiPoint<f64> {
    type Error = GeosError;

    #[inline]
    fn try_from(mp: MultiPoint) -> GeosResult<Self> {
        Self::try_from(&mp)
    }
}

impl From<&MultiLineString> for geo_types::MultiLineString<f64> {
    fn from(mls: &MultiLineString) -> Self {
        Self(
            mls.geometries()
                .iter()
                .map(geo_types::LineString::from)
                .collect(),
        )
    }
}

impl From<MultiLineString> for geo_types::MultiLineString<f64> {
    #[inline]
    fn from(mls: MultiLineString) -> Self {
        Self::from(&mls)
    }
}

impl From<&MultiPolygon> for geo_types::MultiPolygon<f64> {
    fn from(mp: &MultiPolygon) -> Self {
        Self(
            mp.geometries()
                .iter()
                .map(geo_types::Polygon::from)
                .collect(),
        )
    }
}

impl From<MultiPolygon> for geo_types::MultiPolygon<f64> {
    #[inline]
    fn from(mp: MultiPolygon) -> Self {
        Self::from(&mp)
    }
}

impl TryFrom<&GeometryCollection> for geo_types::GeometryCollection<f64> {
    type Error = GeosError;

    fn try_from(gc: &GeometryCollection) -> GeosResult<Self> {
        let mut geoms = Vec::with_capacity(gc.num_geometries());
        for g in gc.geometries() {
            geoms.push(geo_types::Geometry::try_from(g)?);
        }
        Ok(Self(geoms))
    }
}

impl TryFrom<GeometryCollection> for geo_types::GeometryCollection<f64> {
    type Error = GeosError;

    #[inline]
    fn try_from(gc: GeometryCollection) -> GeosResult<Self> {
        Self::try_from(&gc)
    }
}

impl TryFrom<GeometryRef<'_>> for geo_types::Geometry<f64> {
    type Error = GeosError;

    fn try_from(g: GeometryRef<'_>) -> GeosResult<Self> {
        match g {
            GeometryRef::Point(p) => Ok(Self::Point(geo_types::Point::try_from(p)?)),
            GeometryRef::LineString(ls) => Ok(Self::LineString(geo_types::LineString::from(ls))),
            GeometryRef::LinearRing(lr) => Ok(Self::LineString(geo_types::LineString::from(lr))),
            GeometryRef::Polygon(p) => Ok(Self::Polygon(geo_types::Polygon::from(p))),
            GeometryRef::MultiPoint(mp) => {
                Ok(Self::MultiPoint(geo_types::MultiPoint::try_from(mp)?))
            }
            GeometryRef::MultiLineString(mls) => {
                Ok(Self::MultiLineString(geo_types::MultiLineString::from(mls)))
            }
            GeometryRef::MultiPolygon(mp) => {
                Ok(Self::MultiPolygon(geo_types::MultiPolygon::from(mp)))
            }
            GeometryRef::GeometryCollection(gc) => Ok(Self::GeometryCollection(
                geo_types::GeometryCollection::try_from(gc)?,
            )),
            GeometryRef::CircularString(_)
            | GeometryRef::CompoundCurve(_)
            | GeometryRef::CurvePolygon(_)
            | GeometryRef::MultiCurve(_)
            | GeometryRef::MultiSurface(_) => Err(GeosError::unsupported_operation(
                "geo_types does not support curved geometries; linearize with curve_to_line() first",
            )),
        }
    }
}

impl TryFrom<&Geometry> for geo_types::Geometry<f64> {
    type Error = GeosError;

    #[inline]
    fn try_from(g: &Geometry) -> GeosResult<Self> {
        Self::try_from(g.as_ref())
    }
}

impl TryFrom<Geometry> for geo_types::Geometry<f64> {
    type Error = GeosError;

    #[inline]
    fn try_from(g: Geometry) -> GeosResult<Self> {
        Self::try_from(g.as_ref())
    }
}
