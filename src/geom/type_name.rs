//! Compile-time human-readable geometry type names matching GEOS 3.15.1
//! (`include/geos/geom/GeometryTypeName.h`).

/// Human-readable name for [`crate::geom::point::Point`].
pub const POINT_TYPE_NAME: &str = "Point";
/// Human-readable name for [`crate::geom::line_string::LineString`].
pub const LINE_STRING_TYPE_NAME: &str = "LineString";
/// Human-readable name for [`crate::geom::linear_ring::LinearRing`].
pub const LINEAR_RING_TYPE_NAME: &str = "LinearRing";
/// Human-readable name for [`crate::geom::polygon::Polygon`].
pub const POLYGON_TYPE_NAME: &str = "Polygon";
/// Human-readable name for [`crate::geom::collection::MultiPoint`].
pub const MULTI_POINT_TYPE_NAME: &str = "MultiPoint";
/// Human-readable name for [`crate::geom::collection::MultiLineString`].
pub const MULTI_LINE_STRING_TYPE_NAME: &str = "MultiLineString";
/// Human-readable name for [`crate::geom::collection::MultiPolygon`].
pub const MULTI_POLYGON_TYPE_NAME: &str = "MultiPolygon";
/// Human-readable name for [`crate::geom::collection::GeometryCollection`].
pub const GEOMETRY_COLLECTION_TYPE_NAME: &str = "GeometryCollection";
/// Human-readable name for `CircularString`.
pub const CIRCULAR_STRING_TYPE_NAME: &str = "CircularString";
/// Human-readable name for `CompoundCurve`.
pub const COMPOUND_CURVE_TYPE_NAME: &str = "CompoundCurve";
/// Human-readable name for `CurvePolygon`.
pub const CURVE_POLYGON_TYPE_NAME: &str = "CurvePolygon";
/// Human-readable name for `MultiCurve`.
pub const MULTI_CURVE_TYPE_NAME: &str = "MultiCurve";
/// Human-readable name for `MultiSurface`.
pub const MULTI_SURFACE_TYPE_NAME: &str = "MultiSurface";
/// Human-readable name for abstract `Curve`.
pub const CURVE_TYPE_NAME: &str = "Curve";
/// Human-readable name for abstract `SimpleCurve`.
pub const SIMPLE_CURVE_TYPE_NAME: &str = "SimpleCurve";
/// Human-readable name for abstract `Surface`.
pub const SURFACE_TYPE_NAME: &str = "Surface";

/// Provides compile-time access to a geometry type's human-readable GEOS name,
/// mirroring `geos::geom::GeometryTypeName<T>`.
pub trait GeometryTypeName {
    /// The canonical OGC / GEOS type name string (e.g., `"Point"`, `"Polygon"`).
    const NAME: &'static str;

    /// Returns [`Self::NAME`].
    #[inline]
    fn type_name() -> &'static str {
        Self::NAME
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::{
        GeometryCollection, LineString, LinearRing, MultiLineString, MultiPoint, MultiPolygon,
        Point, Polygon,
    };

    #[test]
    fn compile_time_geometry_type_names() {
        assert_eq!(Point::type_name(), "Point");
        assert_eq!(LineString::type_name(), "LineString");
        assert_eq!(LinearRing::type_name(), "LinearRing");
        assert_eq!(Polygon::type_name(), "Polygon");
        assert_eq!(MultiPoint::type_name(), "MultiPoint");
        assert_eq!(MultiLineString::type_name(), "MultiLineString");
        assert_eq!(MultiPolygon::type_name(), "MultiPolygon");
        assert_eq!(GeometryCollection::type_name(), "GeometryCollection");
    }
}
