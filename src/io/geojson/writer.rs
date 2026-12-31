//! GeoJSON serializer matching GEOS 3.15.1
//! (`include/geos/io/GeoJSONWriter.h` and `src/io/GeoJSONWriter.cpp`).

use crate::core::{Coordinate, CoordinateSequence, GeosError, GeosResult};
use crate::geom::{
    Geometry, GeometryCollection, LineString, MultiLineString, MultiPoint, MultiPolygon, Point,
    Polygon,
};

use crate::io::geojson::types::{GeoJsonFeature, GeoJsonFeatureCollection, GeoJsonValue};
use crate::io::json::{JsonObject, JsonValue, MAX_JSON_DEPTH};

/// Envelope kind emitted by [`GeoJsonWriter`] when serializing a [`Geometry`],
/// mirroring `geos::io::GeoJSONType`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum GeoJsonType {
    /// Emit a bare GeoJSON Geometry object.
    #[default]
    Geometry,
    /// Wrap the geometry inside a GeoJSON Feature object (`{"type":"Feature","geometry":...}`).
    Feature,
    /// Wrap the geometry inside a single-element GeoJSON FeatureCollection object.
    FeatureCollection,
}

/// Serializer converting GEOS geometries and features into RFC 7946 GeoJSON text,
/// mirroring `geos::io::GeoJSONWriter`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GeoJsonWriter {
    default_output_dimension: u8,
    is_force_ccw: bool,
}

impl Default for GeoJsonWriter {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl GeoJsonWriter {
    /// Creates a `GeoJsonWriter` with default settings (`output_dimension = 3`, `force_ccw = false`),
    /// matching GEOS 3.12+ / 3.15.1.
    #[inline]
    pub const fn new() -> Self {
        Self {
            default_output_dimension: 3,
            is_force_ccw: false,
        }
    }

    /// Returns the output coordinate dimension (`2` or `3`) (`GeoJsonWriter::getOutputDimension`).
    #[inline]
    pub const fn output_dimension(&self) -> u8 {
        self.default_output_dimension
    }

    /// Sets the output coordinate dimension (`2` or `3`) (`GeoJsonWriter::setOutputDimension`).
    ///
    /// Note that `3` writes up to 3 dimensions (X, Y, Z) while still emitting 2D coordinates
    /// for 2D geometries. Returns [`GeosError::IllegalArgument`] if `dims` is not `2` or `3`.
    pub fn set_output_dimension(&mut self, dims: u8) -> GeosResult<()> {
        if !(2..=3).contains(&dims) {
            return Err(GeosError::illegal_argument(
                "GeoJSON output dimension must be 2 or 3",
            ));
        }
        self.default_output_dimension = dims;
        Ok(())
    }

    /// Returns whether polygon rings are forced to RFC 7946 CCW exterior / CW hole orientation.
    #[inline]
    pub const fn is_force_ccw(&self) -> bool {
        self.is_force_ccw
    }

    /// Sets whether polygon rings should follow RFC 7946 counter-clockwise exterior / clockwise
    /// interior orientation (`GeoJsonWriter::setForceCCW`).
    #[inline]
    pub fn set_force_ccw(&mut self, force_ccw: bool) {
        self.is_force_ccw = force_ccw;
    }

    /// Builder-style setter for `output_dimension` (`2` or `3`).
    pub fn with_output_dimension(mut self, dims: u8) -> GeosResult<Self> {
        self.set_output_dimension(dims)?;
        Ok(self)
    }

    /// Builder-style setter for `force_ccw`.
    #[inline]
    #[must_use]
    pub const fn with_force_ccw(mut self, force_ccw: bool) -> Self {
        self.is_force_ccw = force_ccw;
        self
    }

    /// Serializes a [`Geometry`] as compact GeoJSON Geometry text.
    pub fn write(&self, geometry: &Geometry) -> GeosResult<String> {
        self.write_with_type(geometry, GeoJsonType::Geometry)
    }

    /// Serializes a [`Geometry`] as compact GeoJSON with the specified [`GeoJsonType`] wrapper.
    pub fn write_with_type(
        &self,
        geometry: &Geometry,
        geojson_type: GeoJsonType,
    ) -> GeosResult<String> {
        let j = self.to_json_value(geometry, geojson_type)?;
        Ok(j.to_json_string())
    }

    /// Serializes a [`Geometry`] with `indent` formatting (`indent < 0` produces compact JSON;
    /// `indent >= 0` indents by `indent` spaces per nesting level, matching GEOS/nlohmann `dump(indent)`).
    pub fn write_formatted(
        &self,
        geometry: &Geometry,
        geojson_type: GeoJsonType,
        indent: i32,
    ) -> GeosResult<String> {
        let j = self.to_json_value(geometry, geojson_type)?;
        Ok(j.dump(indent))
    }

    /// Serializes a [`Geometry`] with optional indentation (`None` = compact single-line JSON,
    /// `Some(spaces)` = pretty-printed JSON).
    pub fn write_pretty(
        &self,
        geometry: &Geometry,
        geojson_type: GeoJsonType,
        indent: Option<usize>,
    ) -> GeosResult<String> {
        let j = self.to_json_value(geometry, geojson_type)?;
        Ok(match indent {
            None => j.to_json_string(),
            Some(spaces) => j.to_json_string_pretty(spaces),
        })
    }

    /// Serializes a [`GeoJsonFeature`] as compact GeoJSON text.
    pub fn write_feature(&self, feature: &GeoJsonFeature) -> GeosResult<String> {
        let j = self.encode_feature_struct(feature)?;
        Ok(j.to_json_string())
    }

    /// Serializes a [`GeoJsonFeature`] with `indent` formatting (`indent < 0` for compact).
    pub fn write_feature_formatted(
        &self,
        feature: &GeoJsonFeature,
        indent: i32,
    ) -> GeosResult<String> {
        let j = self.encode_feature_struct(feature)?;
        Ok(j.dump(indent))
    }

    /// Serializes a [`GeoJsonFeature`] with optional indentation (`None` = compact single-line
    /// JSON, `Some(spaces)` = pretty-printed JSON).
    pub fn write_feature_pretty(
        &self,
        feature: &GeoJsonFeature,
        indent: Option<usize>,
    ) -> GeosResult<String> {
        let j = self.encode_feature_struct(feature)?;
        Ok(match indent {
            None => j.to_json_string(),
            Some(spaces) => j.to_json_string_pretty(spaces),
        })
    }

    /// Serializes a [`GeoJsonFeatureCollection`] as compact GeoJSON text.
    pub fn write_feature_collection(
        &self,
        features: &GeoJsonFeatureCollection,
    ) -> GeosResult<String> {
        let j = self.encode_feature_collection_struct(features)?;
        Ok(j.to_json_string())
    }

    /// Serializes a [`GeoJsonFeatureCollection`] with `indent` formatting (`indent < 0` for compact).
    pub fn write_feature_collection_formatted(
        &self,
        features: &GeoJsonFeatureCollection,
        indent: i32,
    ) -> GeosResult<String> {
        let j = self.encode_feature_collection_struct(features)?;
        Ok(j.dump(indent))
    }

    /// Serializes a [`GeoJsonFeatureCollection`] with optional indentation (`None` = compact
    /// single-line JSON, `Some(spaces)` = pretty-printed JSON).
    pub fn write_feature_collection_pretty(
        &self,
        features: &GeoJsonFeatureCollection,
        indent: Option<usize>,
    ) -> GeosResult<String> {
        let j = self.encode_feature_collection_struct(features)?;
        Ok(match indent {
            None => j.to_json_string(),
            Some(spaces) => j.to_json_string_pretty(spaces),
        })
    }

    /// Encodes a [`Geometry`] into a `JsonValue` AST preserving GEOS key insertion order.
    #[allow(clippy::wrong_self_convention)]
    pub(crate) fn to_json_value(
        &self,
        geometry: &Geometry,
        geojson_type: GeoJsonType,
    ) -> GeosResult<JsonValue> {
        match geojson_type {
            GeoJsonType::Geometry => self.encode_geometry(geometry),
            GeoJsonType::Feature => self.encode_geometry_as_feature(geometry),
            GeoJsonType::FeatureCollection => self.encode_geometry_as_feature_collection(geometry),
        }
    }

    fn encode_geometry_as_feature(&self, geometry: &Geometry) -> GeosResult<JsonValue> {
        let geometry_json = self.encode_geometry(geometry)?;
        let mut obj = JsonObject::with_capacity(2);
        obj.insert("type", JsonValue::from("Feature"));
        obj.insert("geometry", geometry_json);
        Ok(JsonValue::Object(obj))
    }

    fn encode_geometry_as_feature_collection(&self, geometry: &Geometry) -> GeosResult<JsonValue> {
        let feature_json = self.encode_geometry_as_feature(geometry)?;
        let mut obj = JsonObject::with_capacity(2);
        obj.insert("type", JsonValue::from("FeatureCollection"));
        obj.insert("features", JsonValue::Array(vec![feature_json]));
        Ok(JsonValue::Object(obj))
    }

    fn encode_feature_struct(&self, feature: &GeoJsonFeature) -> GeosResult<JsonValue> {
        let mut obj = JsonObject::with_capacity(4);
        obj.insert("type", JsonValue::from("Feature"));
        if !feature.id().is_empty() {
            obj.insert("id", JsonValue::from(feature.id()));
        }
        let geometry_json = self.encode_geometry(feature.geometry())?;
        obj.insert("geometry", geometry_json);

        let mut props_obj = JsonObject::with_capacity(feature.properties().len());
        for (key, value) in feature.properties() {
            props_obj.insert(key.clone(), encode_geojson_value(value, 0)?);
        }
        obj.insert("properties", JsonValue::Object(props_obj));
        Ok(JsonValue::Object(obj))
    }

    fn encode_feature_collection_struct(
        &self,
        features: &GeoJsonFeatureCollection,
    ) -> GeosResult<JsonValue> {
        let mut obj = JsonObject::with_capacity(2);
        obj.insert("type", JsonValue::from("FeatureCollection"));
        let mut arr = Vec::with_capacity(features.len());
        for feature in features.features() {
            arr.push(self.encode_feature_struct(feature)?);
        }
        obj.insert("features", JsonValue::Array(arr));
        Ok(JsonValue::Object(obj))
    }

    fn encode_geometry(&self, geometry: &Geometry) -> GeosResult<JsonValue> {
        if geometry.has_curved_types() {
            return Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            ));
        }

        match geometry {
            Geometry::Point(p) => Ok(self.encode_point(p)),
            Geometry::LineString(l) => Ok(self.encode_line_string(l)),
            Geometry::LinearRing(r) => Ok(self.encode_line_string(r.as_line_string())),
            Geometry::Polygon(poly) => Ok(self.encode_polygon_oriented(poly)),
            Geometry::MultiPoint(mp) => Ok(self.encode_multi_point(mp)),
            Geometry::MultiLineString(mls) => Ok(self.encode_multi_line_string(mls)),
            Geometry::MultiPolygon(mpoly) => Ok(self.encode_multi_polygon(mpoly)),
            Geometry::GeometryCollection(gc) => self.encode_geometry_collection(gc),
            Geometry::CircularString(_)
            | Geometry::CompoundCurve(_)
            | Geometry::CurvePolygon(_)
            | Geometry::MultiCurve(_)
            | Geometry::MultiSurface(_) => Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            )),
        }
    }

    fn encode_point(&self, point: &Point) -> JsonValue {
        let mut obj = JsonObject::with_capacity(2);
        obj.insert("type", JsonValue::from("Point"));
        if !point.is_empty() {
            let seq = point.coordinates_ro();
            let c = seq.get_xyz(0);
            obj.insert("coordinates", self.convert_coordinate(&c));
        } else {
            obj.insert("coordinates", JsonValue::Array(Vec::new()));
        }
        JsonValue::Object(obj)
    }

    fn encode_line_string(&self, line: &LineString) -> JsonValue {
        let mut obj = JsonObject::with_capacity(2);
        obj.insert("type", JsonValue::from("LineString"));
        obj.insert(
            "coordinates",
            self.convert_coordinate_sequence(line.coordinates_ro()),
        );
        JsonValue::Object(obj)
    }

    fn encode_polygon_oriented(&self, poly: &Polygon) -> JsonValue {
        if self.is_force_ccw {
            let mut ccw_poly = poly.clone();
            ccw_poly.orient_rings(false);
            self.encode_polygon(&ccw_poly)
        } else {
            self.encode_polygon(poly)
        }
    }

    fn encode_polygon(&self, poly: &Polygon) -> JsonValue {
        let mut obj = JsonObject::with_capacity(2);
        obj.insert("type", JsonValue::from("Polygon"));
        obj.insert("coordinates", self.convert_linear_rings(poly));
        JsonValue::Object(obj)
    }

    fn encode_multi_point(&self, multi_point: &MultiPoint) -> JsonValue {
        let mut obj = JsonObject::with_capacity(2);
        obj.insert("type", JsonValue::from("MultiPoint"));
        let coords = multi_point.coordinates();
        obj.insert("coordinates", self.convert_coordinate_sequence(&coords));
        JsonValue::Object(obj)
    }

    fn encode_multi_line_string(&self, multi_line: &MultiLineString) -> JsonValue {
        let mut obj = JsonObject::with_capacity(2);
        obj.insert("type", JsonValue::from("MultiLineString"));
        let mut lines = Vec::with_capacity(multi_line.num_geometries());
        for ls in multi_line.geometries() {
            lines.push(self.convert_coordinate_sequence(ls.coordinates_ro()));
        }
        obj.insert("coordinates", JsonValue::Array(lines));
        JsonValue::Object(obj)
    }

    fn encode_multi_polygon(&self, multi_polygon: &MultiPolygon) -> JsonValue {
        let mut obj = JsonObject::with_capacity(2);
        obj.insert("type", JsonValue::from("MultiPolygon"));
        let mut polygons = Vec::with_capacity(multi_polygon.num_geometries());
        for poly in multi_polygon.geometries() {
            if self.is_force_ccw {
                let mut ccw_poly = poly.clone();
                ccw_poly.orient_rings(false);
                polygons.push(self.convert_linear_rings(&ccw_poly));
            } else {
                polygons.push(self.convert_linear_rings(poly));
            }
        }
        obj.insert("coordinates", JsonValue::Array(polygons));
        JsonValue::Object(obj)
    }

    fn encode_geometry_collection(&self, gc: &GeometryCollection) -> GeosResult<JsonValue> {
        let mut obj = JsonObject::with_capacity(2);
        obj.insert("type", JsonValue::from("GeometryCollection"));
        let mut geoms = Vec::with_capacity(gc.num_geometries());
        for g in gc.geometries() {
            geoms.push(self.encode_geometry(g)?);
        }
        obj.insert("geometries", JsonValue::Array(geoms));
        Ok(JsonValue::Object(obj))
    }

    #[inline]
    fn convert_coordinate(&self, c: &Coordinate) -> JsonValue {
        if c.z.is_nan() || self.default_output_dimension == 2 {
            JsonValue::Array(vec![JsonValue::from(c.x), JsonValue::from(c.y)])
        } else {
            JsonValue::Array(vec![
                JsonValue::from(c.x),
                JsonValue::from(c.y),
                JsonValue::from(c.z),
            ])
        }
    }

    fn convert_coordinate_sequence(&self, seq: &CoordinateSequence) -> JsonValue {
        let mut coords = Vec::with_capacity(seq.len());
        for i in 0..seq.len() {
            let c = seq.get_xyz(i);
            coords.push(self.convert_coordinate(&c));
        }
        JsonValue::Array(coords)
    }

    fn convert_linear_rings(&self, poly: &Polygon) -> JsonValue {
        let mut rings = Vec::with_capacity(poly.num_interior_rings() + 1);
        rings.push(self.convert_coordinate_sequence(poly.exterior_ring().coordinates_ro()));
        for hole in poly.interior_rings() {
            rings.push(self.convert_coordinate_sequence(hole.coordinates_ro()));
        }
        JsonValue::Array(rings)
    }
}

fn encode_geojson_value(value: &GeoJsonValue, depth: usize) -> GeosResult<JsonValue> {
    if depth >= MAX_JSON_DEPTH {
        return Err(GeosError::illegal_argument(format!(
            "GeoJSON property nesting depth exceeds maximum of {MAX_JSON_DEPTH}"
        )));
    }
    match value {
        GeoJsonValue::Number(v) => Ok(JsonValue::from(*v)),
        GeoJsonValue::String(s) => Ok(JsonValue::from(s.as_str())),
        GeoJsonValue::Boolean(b) => Ok(JsonValue::from(*b)),
        GeoJsonValue::Null => Ok(JsonValue::Null),
        GeoJsonValue::Array(arr) => {
            let mut out = Vec::with_capacity(arr.len());
            for item in arr {
                out.push(encode_geojson_value(item, depth + 1)?);
            }
            Ok(JsonValue::Array(out))
        }
        GeoJsonValue::Object(map) => {
            let mut obj = JsonObject::with_capacity(map.len());
            for (k, v) in map {
                obj.insert(k.clone(), encode_geojson_value(v, depth + 1)?);
            }
            Ok(JsonValue::Object(obj))
        }
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use super::*;
    use crate::core::{CoordinateXY, CoordinateXYM, CoordinateXYZM};
    use crate::geom::GeometryFactory;
    use crate::io::geojson::reader::GeoJsonReader;

    #[test]
    fn write_all_standard_geometries_and_empty() {
        let gf = GeometryFactory::new();
        let writer = GeoJsonWriter::new();

        // Point 2D, 3D, XYM, XYZM, Empty
        let pt2: Geometry = gf.create_point_xy(CoordinateXY::new(-117.0, 33.0)).into();
        assert_eq!(
            writer.write(&pt2).unwrap(),
            r#"{"type":"Point","coordinates":[-117.0,33.0]}"#
        );

        let pt3: Geometry = gf
            .create_point_xyz(Coordinate::new_xyz(1.0, 2.0, 3.0))
            .into();
        assert_eq!(
            writer.write(&pt3).unwrap(),
            r#"{"type":"Point","coordinates":[1.0,2.0,3.0]}"#
        );

        let ptm: Geometry = gf
            .create_point_xym(CoordinateXYM::new(1.0, 2.0, 99.0))
            .into();
        assert_eq!(
            writer.write(&ptm).unwrap(),
            r#"{"type":"Point","coordinates":[1.0,2.0]}"#
        );

        let ptzm: Geometry = gf
            .create_point_xyzm(CoordinateXYZM::new(1.0, 2.0, 3.0, 99.0))
            .into();
        assert_eq!(
            writer.write(&ptzm).unwrap(),
            r#"{"type":"Point","coordinates":[1.0,2.0,3.0]}"#
        );

        let pte: Geometry = gf.create_empty_point(false, false).into();
        assert_eq!(
            writer.write(&pte).unwrap(),
            r#"{"type":"Point","coordinates":[]}"#
        );

        // LineString & LinearRing
        let ls: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 2.0),
            ]))
            .unwrap()
            .into();
        assert_eq!(
            writer.write(&ls).unwrap(),
            r#"{"type":"LineString","coordinates":[[0.0,0.0],[1.0,2.0]]}"#
        );

        let lr: Geometry = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert_eq!(
            writer.write(&lr).unwrap(),
            r#"{"type":"LineString","coordinates":[[0.0,0.0],[1.0,0.0],[1.0,1.0],[0.0,0.0]]}"#
        );

        // Empty Polygon matches C++ GEOS: {"type":"Polygon","coordinates":[[]]}
        let pe: Geometry = gf.create_empty_polygon(false, false).into();
        assert_eq!(
            writer.write(&pe).unwrap(),
            r#"{"type":"Polygon","coordinates":[[]]}"#
        );

        // Empty MultiPoint / MultiLineString / MultiPolygon / GeometryCollection
        let mpe: Geometry = gf.create_empty_multi_point().into();
        assert_eq!(
            writer.write(&mpe).unwrap(),
            r#"{"type":"MultiPoint","coordinates":[]}"#
        );
        let mlse: Geometry = gf.create_empty_multi_line_string().into();
        assert_eq!(
            writer.write(&mlse).unwrap(),
            r#"{"type":"MultiLineString","coordinates":[]}"#
        );
        let mpolye: Geometry = gf.create_empty_multi_polygon().into();
        assert_eq!(
            writer.write(&mpolye).unwrap(),
            r#"{"type":"MultiPolygon","coordinates":[]}"#
        );
        let gce: Geometry = gf.create_empty_geometry_collection().into();
        assert_eq!(
            writer.write(&gce).unwrap(),
            r#"{"type":"GeometryCollection","geometries":[]}"#
        );
    }

    #[test]
    fn output_dimension_and_indentation() {
        let gf = GeometryFactory::new();
        let mut writer = GeoJsonWriter::new();
        assert_eq!(writer.output_dimension(), 3);
        assert!(writer.set_output_dimension(1).is_err());
        assert!(writer.set_output_dimension(4).is_err());

        let pt3: Geometry = gf
            .create_point_xyz(Coordinate::new_xyz(1.0, 2.0, 3.0))
            .into();
        writer.set_output_dimension(2).unwrap();
        assert_eq!(writer.output_dimension(), 2);
        assert_eq!(
            writer.write(&pt3).unwrap(),
            r#"{"type":"Point","coordinates":[1.0,2.0]}"#
        );

        // Indented formatting
        let formatted_2 = writer
            .write_formatted(&pt3, GeoJsonType::Geometry, 2)
            .unwrap();
        assert_eq!(
            formatted_2,
            "{\n  \"type\": \"Point\",\n  \"coordinates\": [\n    1.0,\n    2.0\n  ]\n}"
        );

        // Negative indent produces compact output
        let compact = writer
            .write_formatted(&pt3, GeoJsonType::Geometry, -1)
            .unwrap();
        assert_eq!(compact, r#"{"type":"Point","coordinates":[1.0,2.0]}"#);

        // Feature and FeatureCollection wrappers
        assert_eq!(
            writer.write_with_type(&pt3, GeoJsonType::Feature).unwrap(),
            r#"{"type":"Feature","geometry":{"type":"Point","coordinates":[1.0,2.0]}}"#
        );
        assert_eq!(
            writer
                .write_with_type(&pt3, GeoJsonType::FeatureCollection)
                .unwrap(),
            r#"{"type":"FeatureCollection","features":[{"type":"Feature","geometry":{"type":"Point","coordinates":[1.0,2.0]}}]}"#
        );
    }

    #[test]
    fn force_ccw_orients_polygon_and_multipolygon() {
        let gf = GeometryFactory::new();
        // CW exterior ring, CCW hole ring (opposite of RFC 7946)
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(8.0, 2.0),
                CoordinateXY::new(8.0, 8.0),
                CoordinateXY::new(2.0, 8.0),
                CoordinateXY::new(2.0, 2.0),
            ]))
            .unwrap();
        let poly = gf.create_polygon(shell, vec![hole]).unwrap();
        let poly_geom: Geometry = poly.clone().into();

        let mut writer = GeoJsonWriter::new();
        writer.set_force_ccw(true);
        assert!(writer.is_force_ccw());

        let out = writer.write(&poly_geom).unwrap();
        let reparsed = GeoJsonReader::new().read(&out).unwrap();
        let rp = reparsed.as_polygon().unwrap();
        assert!(crate::core::Orientation::is_ccw(
            rp.exterior_ring().coordinates_ro()
        ));
        assert!(!crate::core::Orientation::is_ccw(
            rp.interior_ring_n(0).unwrap().coordinates_ro()
        ));

        // MultiPolygon also oriented
        let mp_geom: Geometry = gf.create_multi_polygon(vec![poly]).into();
        let mp_out = writer.write(&mp_geom).unwrap();
        let mp_reparsed = GeoJsonReader::new().read(&mp_out).unwrap();
        let rmp = mp_reparsed.as_multi_polygon().unwrap();
        assert!(crate::core::Orientation::is_ccw(
            rmp.geometry_n(0).unwrap().exterior_ring().coordinates_ro()
        ));
    }

    #[test]
    fn write_feature_and_feature_collection_structs_and_roundtrip() {
        let gf = GeometryFactory::new();
        let writer = GeoJsonWriter::new();
        let reader = GeoJsonReader::new();

        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        let mut props = BTreeMap::new();
        props.insert("a_num".to_owned(), GeoJsonValue::from(3.5));
        props.insert("b_str".to_owned(), GeoJsonValue::from("hi"));
        props.insert("c_bool".to_owned(), GeoJsonValue::from(true));
        props.insert("d_null".to_owned(), GeoJsonValue::Null);
        props.insert(
            "e_arr".to_owned(),
            GeoJsonValue::from(vec![GeoJsonValue::from(1.0), GeoJsonValue::from("x")]),
        );

        let f1 = GeoJsonFeature::with_id(pt.clone(), props, "id-1");
        let f2 = GeoJsonFeature::new(pt, BTreeMap::new());

        let f1_str = writer.write_feature(&f1).unwrap();
        assert_eq!(
            f1_str,
            r#"{"type":"Feature","id":"id-1","geometry":{"type":"Point","coordinates":[1.0,2.0]},"properties":{"a_num":3.5,"b_str":"hi","c_bool":true,"d_null":null,"e_arr":[1.0,"x"]}}"#
        );

        let f2_str = writer.write_feature(&f2).unwrap();
        assert_eq!(
            f2_str,
            r#"{"type":"Feature","geometry":{"type":"Point","coordinates":[1.0,2.0]},"properties":{}}"#
        );

        let fc = GeoJsonFeatureCollection::new(vec![f1, f2]);
        let fc_str = writer.write_feature_collection(&fc).unwrap();
        let parsed = reader.read_features(&fc_str).unwrap();
        assert_eq!(parsed.len(), 2);
        assert_eq!(parsed.features()[0].id(), "id-1");
        assert_eq!(
            parsed.features()[0].properties().get("b_str"),
            Some(&GeoJsonValue::from("hi"))
        );
        assert_eq!(parsed.features()[1].id(), "");
        assert!(parsed.features()[1].properties().is_empty());
    }

    #[test]
    fn reject_curved_geometries() {
        let gf = GeometryFactory::new();
        let writer = GeoJsonWriter::new();

        let cs: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert!(matches!(
            writer.write(&cs),
            Err(GeosError::UnsupportedOperation(_))
        ));

        let gc: Geometry = gf.create_geometry_collection(vec![cs]).into();
        assert!(matches!(
            writer.write(&gc),
            Err(GeosError::UnsupportedOperation(_))
        ));
    }

    #[test]
    fn full_roundtrip_all_geojson_types_2d_and_3d() {
        let reader = GeoJsonReader::new();
        let writer = GeoJsonWriter::new();

        let samples = [
            r#"{"type":"Point","coordinates":[]}"#,
            r#"{"type":"Point","coordinates":[1.5,-2.5]}"#,
            r#"{"type":"Point","coordinates":[1.5,-2.5,0.0]}"#,
            r#"{"type":"LineString","coordinates":[]}"#,
            r#"{"type":"LineString","coordinates":[[0.0,0.0],[1.0,2.0],[3.0,4.0]]}"#,
            r#"{"type":"LineString","coordinates":[[0.0,0.0,1.0],[1.0,2.0,2.0]]}"#,
            r#"{"type":"Polygon","coordinates":[[]]}"#,
            r#"{"type":"Polygon","coordinates":[[[0.0,0.0],[10.0,0.0],[10.0,10.0],[0.0,10.0],[0.0,0.0]],[[2.0,2.0],[2.0,8.0],[8.0,8.0],[8.0,2.0],[2.0,2.0]]]}"#,
            r#"{"type":"MultiPoint","coordinates":[]}"#,
            r#"{"type":"MultiPoint","coordinates":[[0.0,0.0],[1.0,2.0,3.0]]}"#,
            r#"{"type":"MultiLineString","coordinates":[]}"#,
            r#"{"type":"MultiLineString","coordinates":[[[0.0,0.0],[1.0,1.0]],[[2.0,2.0,5.0],[3.0,3.0,6.0]]]}"#,
            r#"{"type":"MultiPolygon","coordinates":[]}"#,
            r#"{"type":"MultiPolygon","coordinates":[[[[0.0,0.0],[1.0,0.0],[1.0,1.0],[0.0,1.0],[0.0,0.0]]]]}"#,
            r#"{"type":"GeometryCollection","geometries":[]}"#,
            r#"{"type":"GeometryCollection","geometries":[{"type":"Point","coordinates":[1.0,2.0]},{"type":"GeometryCollection","geometries":[{"type":"LineString","coordinates":[[0.0,0.0],[2.0,2.0]]}]}]}"#,
        ];

        for sample in samples {
            let geom = reader.read(sample).unwrap();
            let written = writer.write(&geom).unwrap();
            assert_eq!(written, sample);
            let reparsed = reader.read(&written).unwrap();
            assert!(
                geom.equals_identical(&reparsed),
                "Roundtrip mismatch for {sample}"
            );
        }

        // Formatted roundtrip with indent = 4
        let poly = reader
            .read(r#"{"type":"Polygon","coordinates":[[[0,0],[4,0],[4,4],[0,4],[0,0]]]}"#)
            .unwrap();
        let pretty = writer
            .write_formatted(&poly, GeoJsonType::Geometry, 4)
            .unwrap();
        assert!(pretty.contains("\n    \"type\": \"Polygon\","));
        let reparsed = reader.read(&pretty).unwrap();
        assert!(poly.equals_identical(&reparsed));
    }
}
