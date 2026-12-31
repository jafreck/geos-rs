//! GeoJSON parser matching GEOS 3.15.1
//! (`include/geos/io/GeoJSONReader.h` and `src/io/GeoJSONReader.cpp`).

use std::collections::BTreeMap;

use crate::core::{Coordinate, CoordinateSequence, CoordinateXY, GeosError, GeosResult};
use crate::geom::{
    Geometry, GeometryCollection, GeometryFactory, LineString, LinearRing, MultiLineString,
    MultiPoint, MultiPolygon, Point, Polygon,
};

use crate::io::geojson::types::{GeoJsonFeature, GeoJsonFeatureCollection, GeoJsonValue};
use crate::io::json::{parse_json, JsonObject, JsonValue};

/// Maximum recursion depth for nested GeoJSON geometries and property containers,
/// matching `MAX_PARSE_DEPTH = 100` in GEOS 3.15.1 `GeoJsonReader.cpp`.
///
/// Raw JSON container nesting is additionally bounded at [`crate::io::json::MAX_JSON_DEPTH`] (500)
/// during JSON parsing.
pub const MAX_PARSE_DEPTH: usize = 100;

/// Parser converting GeoJSON text into GEOS [`Geometry`] or [`GeoJsonFeatureCollection`] values,
/// mirroring `geos::io::GeoJSONReader`.
#[derive(Debug, Clone, Copy, Default)]
pub struct GeoJsonReader {
    factory: GeometryFactory,
}

impl GeoJsonReader {
    /// Creates a `GeoJsonReader` using the default [`GeometryFactory`].
    #[inline]
    pub const fn new() -> Self {
        Self {
            factory: GeometryFactory::new(),
        }
    }

    /// Creates a `GeoJsonReader` using the given [`GeometryFactory`].
    #[inline]
    pub const fn with_factory(factory: GeometryFactory) -> Self {
        Self { factory }
    }

    /// Returns the [`GeometryFactory`] used to construct parsed geometries.
    #[inline]
    pub const fn factory(&self) -> &GeometryFactory {
        &self.factory
    }

    /// Parses a GeoJSON string (Geometry, Feature, or FeatureCollection) into a [`Geometry`].
    ///
    /// - A `Feature` returns its inner geometry.
    /// - A `FeatureCollection` returns a `GeometryCollection` containing each feature's geometry.
    /// - Enforces raw JSON nesting `<= MAX_JSON_DEPTH` (500) and geometry recursion `<= MAX_PARSE_DEPTH` (100).
    pub fn read(&self, geojson_text: &str) -> GeosResult<Geometry> {
        let j = parse_json(geojson_text)
            .map_err(|e| GeosError::parse(format!("Error parsing JSON: {e}")))?;
        self.read_value(&j)
    }

    /// Parses a pre-parsed `JsonValue` (Geometry, Feature, or FeatureCollection) into a [`Geometry`].
    pub(crate) fn read_value(&self, j: &JsonValue) -> GeosResult<Geometry> {
        let obj = require_object(j, "GeoJSON root")?;
        let type_str = require_type(obj)?;
        match type_str {
            "Feature" => self.read_feature_for_geometry(obj, 0),
            "FeatureCollection" => self.read_feature_collection_for_geometry(obj, 0),
            _ => self.read_geometry(j, 0),
        }
    }

    /// Parses a GeoJSON string (Geometry, Feature, or FeatureCollection) into a
    /// [`GeoJsonFeatureCollection`].
    ///
    /// - A bare Geometry is wrapped in a single-element feature collection with empty properties.
    /// - A `Feature` is wrapped in a single-element feature collection.
    /// - Enforces raw JSON nesting `<= MAX_JSON_DEPTH` (500) and geometry/property recursion `<= MAX_PARSE_DEPTH` (100).
    pub fn read_features(&self, geojson_text: &str) -> GeosResult<GeoJsonFeatureCollection> {
        let j = parse_json(geojson_text)
            .map_err(|e| GeosError::parse(format!("Error parsing JSON: {e}")))?;
        self.read_features_value(&j)
    }

    /// Parses a pre-parsed `JsonValue` into a [`GeoJsonFeatureCollection`].
    pub(crate) fn read_features_value(
        &self,
        j: &JsonValue,
    ) -> GeosResult<GeoJsonFeatureCollection> {
        let obj = require_object(j, "GeoJSON root")?;
        let type_str = require_type(obj)?;
        match type_str {
            "Feature" => Ok(GeoJsonFeatureCollection::new(vec![
                self.read_feature(obj, 0)?
            ])),
            "FeatureCollection" => self.read_feature_collection(obj, 0),
            _ => {
                let geom = self.read_geometry(j, 0)?;
                Ok(GeoJsonFeatureCollection::new(vec![GeoJsonFeature::new(
                    geom,
                    BTreeMap::new(),
                )]))
            }
        }
    }

    fn read_feature_for_geometry(&self, obj: &JsonObject, depth: usize) -> GeosResult<Geometry> {
        let geometry_json = require_field(obj, "geometry")?;
        self.read_geometry(geometry_json, depth)
    }

    fn read_feature(&self, obj: &JsonObject, depth: usize) -> GeosResult<GeoJsonFeature> {
        let geometry_json = require_field(obj, "geometry")?;
        let properties_json = require_field(obj, "properties")?;

        let id = match obj.get("id") {
            Some(JsonValue::String(s)) => s.clone(),
            Some(JsonValue::Number(n)) => n.to_string(),
            _ => String::new(),
        };

        let geometry = self.read_geometry(geometry_json, depth)?;
        let properties = read_properties(properties_json, depth)?;
        Ok(GeoJsonFeature::with_id(geometry, properties, id))
    }

    fn read_feature_collection_for_geometry(
        &self,
        obj: &JsonObject,
        depth: usize,
    ) -> GeosResult<Geometry> {
        let features_arr = require_array_field(obj, "features")?;
        let mut geometries = Vec::with_capacity(features_arr.len());
        for feature_val in features_arr {
            let feature_obj = require_object(feature_val, "Feature")?;
            geometries.push(self.read_feature_for_geometry(feature_obj, depth)?);
        }
        Ok(Geometry::GeometryCollection(
            self.factory.create_geometry_collection(geometries),
        ))
    }

    fn read_feature_collection(
        &self,
        obj: &JsonObject,
        depth: usize,
    ) -> GeosResult<GeoJsonFeatureCollection> {
        let features_arr = require_array_field(obj, "features")?;
        let mut features = Vec::with_capacity(features_arr.len());
        for feature_val in features_arr {
            let feature_obj = require_object(feature_val, "Feature")?;
            features.push(self.read_feature(feature_obj, depth)?);
        }
        Ok(GeoJsonFeatureCollection::new(features))
    }

    fn read_geometry(&self, j: &JsonValue, depth: usize) -> GeosResult<Geometry> {
        if depth >= MAX_PARSE_DEPTH {
            return Err(GeosError::parse(
                "Input geometry exceeds nesting depth limit",
            ));
        }

        let obj = require_object(j, "Geometry")?;
        let type_str = require_type(obj)?;
        match type_str {
            "Point" => Ok(Geometry::Point(self.read_point(obj)?)),
            "LineString" => Ok(Geometry::LineString(self.read_line_string(obj)?)),
            "Polygon" => Ok(Geometry::Polygon(self.read_polygon(obj)?)),
            "MultiPoint" => Ok(Geometry::MultiPoint(self.read_multi_point(obj)?)),
            "MultiLineString" => Ok(Geometry::MultiLineString(self.read_multi_line_string(obj)?)),
            "MultiPolygon" => Ok(Geometry::MultiPolygon(self.read_multi_polygon(obj)?)),
            "GeometryCollection" => Ok(Geometry::GeometryCollection(
                self.read_geometry_collection(obj, depth + 1)?,
            )),
            _ => Err(GeosError::parse("Unknown geometry type!")),
        }
    }

    fn read_point(&self, obj: &JsonObject) -> GeosResult<Point> {
        let coords = require_array_field(obj, "coordinates")?;
        match coords.len() {
            0 => Ok(self.factory.create_empty_point(false, false)),
            1 => Err(GeosError::parse(
                "Expected two or three coordinates found one",
            )),
            2 => {
                let x = require_number(&coords[0])?;
                let y = require_number(&coords[1])?;
                Ok(self.factory.create_point_xy(CoordinateXY::new(x, y)))
            }
            3 => {
                let x = require_number(&coords[0])?;
                let y = require_number(&coords[1])?;
                let z = require_number(&coords[2])?;
                Ok(self.factory.create_point_xyz(Coordinate::new_xyz(x, y, z)))
            }
            _ => Err(GeosError::parse(
                "Expected two or three coordinates found more than three",
            )),
        }
    }

    fn read_line_string(&self, obj: &JsonObject) -> GeosResult<LineString> {
        let coords = require_array_field(obj, "coordinates")?;
        let seq = read_coordinate_sequence(coords)?;
        self.factory.create_line_string(seq)
    }

    fn read_polygon(&self, obj: &JsonObject) -> GeosResult<Polygon> {
        let polygon_coords = require_array_field(obj, "coordinates")?;
        self.read_polygon_coords(polygon_coords)
    }

    fn read_polygon_coords(&self, polygon_coords: &[JsonValue]) -> GeosResult<Polygon> {
        let mut shell: Option<LinearRing> = None;
        let mut rings: Vec<LinearRing> = Vec::with_capacity(polygon_coords.len().saturating_sub(1));

        for ring_val in polygon_coords {
            let ring_coords = require_array(ring_val, "polygon ring")?;
            let seq = read_coordinate_sequence(ring_coords)?;
            let linear_ring = self.factory.create_linear_ring(seq)?;
            if shell.is_none() {
                shell = Some(linear_ring);
            } else {
                rings.push(linear_ring);
            }
        }

        match shell {
            None => Ok(self.factory.create_empty_polygon(false, false)),
            Some(s) if rings.is_empty() => self.factory.create_polygon_shell(s),
            Some(s) => self.factory.create_polygon(s, rings),
        }
    }

    fn read_multi_point(&self, obj: &JsonObject) -> GeosResult<MultiPoint> {
        let coords = require_array_field(obj, "coordinates")?;
        let mut points = Vec::with_capacity(coords.len());
        for coord_val in coords {
            let arr = require_array(coord_val, "coordinate")?;
            let pt = match arr.len() {
                2 => {
                    let x = require_number(&arr[0])?;
                    let y = require_number(&arr[1])?;
                    self.factory.create_point_xy(CoordinateXY::new(x, y))
                }
                3 => {
                    let x = require_number(&arr[0])?;
                    let y = require_number(&arr[1])?;
                    let z = require_number(&arr[2])?;
                    self.factory.create_point_xyz(Coordinate::new_xyz(x, y, z))
                }
                1 => {
                    return Err(GeosError::parse(
                        "Expected two or three coordinates found one",
                    ));
                }
                _ => {
                    return Err(GeosError::parse(
                        "Expected two or three coordinates found more than three",
                    ));
                }
            };
            points.push(pt);
        }
        Ok(self.factory.create_multi_point(points))
    }

    fn read_multi_line_string(&self, obj: &JsonObject) -> GeosResult<MultiLineString> {
        let list_of_coords = require_array_field(obj, "coordinates")?;
        let mut lines = Vec::with_capacity(list_of_coords.len());
        for line_val in list_of_coords {
            let line_coords = require_array(line_val, "LineString coordinates")?;
            let seq = read_coordinate_sequence(line_coords)?;
            lines.push(self.factory.create_line_string(seq)?);
        }
        Ok(self.factory.create_multi_line_string(lines))
    }

    fn read_multi_polygon(&self, obj: &JsonObject) -> GeosResult<MultiPolygon> {
        let multi_polygon_coords = require_array_field(obj, "coordinates")?;
        let mut polygons = Vec::with_capacity(multi_polygon_coords.len());
        for poly_val in multi_polygon_coords {
            let poly_coords = require_array(poly_val, "Polygon coordinates")?;
            polygons.push(self.read_polygon_coords(poly_coords)?);
        }
        Ok(self.factory.create_multi_polygon(polygons))
    }

    fn read_geometry_collection(
        &self,
        obj: &JsonObject,
        child_depth: usize,
    ) -> GeosResult<GeometryCollection> {
        let json_geometries = require_array_field(obj, "geometries")?;
        let mut geometries = Vec::with_capacity(json_geometries.len());
        for json_geom in json_geometries {
            geometries.push(self.read_geometry(json_geom, child_depth)?);
        }
        Ok(self.factory.create_geometry_collection(geometries))
    }
}

fn read_properties(
    properties_val: &JsonValue,
    depth: usize,
) -> GeosResult<BTreeMap<String, GeoJsonValue>> {
    match properties_val {
        JsonValue::Object(obj) => {
            let mut map = BTreeMap::new();
            for (k, v) in obj.iter() {
                map.insert(k.clone(), read_property(v, depth)?);
            }
            Ok(map)
        }
        JsonValue::Null => Ok(BTreeMap::new()),
        _ => Err(GeosError::parse(
            "Error parsing JSON: 'properties' must be an object or null",
        )),
    }
}

fn read_property(value: &JsonValue, depth: usize) -> GeosResult<GeoJsonValue> {
    if depth >= MAX_PARSE_DEPTH {
        return Err(GeosError::parse(
            "Input property exceeds nesting depth limit",
        ));
    }

    match value {
        JsonValue::String(s) => Ok(GeoJsonValue::String(s.clone())),
        JsonValue::Number(n) => Ok(GeoJsonValue::Number(n.as_f64())),
        JsonValue::Bool(b) => Ok(GeoJsonValue::Boolean(*b)),
        JsonValue::Array(arr) => {
            let mut out = Vec::with_capacity(arr.len());
            for elem in arr {
                out.push(read_property(elem, depth + 1)?);
            }
            Ok(GeoJsonValue::Array(out))
        }
        JsonValue::Object(obj) => {
            let mut out = BTreeMap::new();
            for (k, v) in obj.iter() {
                out.insert(k.clone(), read_property(v, depth + 1)?);
            }
            Ok(GeoJsonValue::Object(out))
        }
        JsonValue::Null => Ok(GeoJsonValue::Null),
    }
}

fn read_coordinate_sequence(coords: &[JsonValue]) -> GeosResult<CoordinateSequence> {
    let mut has_z = false;
    for coord_val in coords {
        let arr = require_array(coord_val, "coordinate")?;
        if arr.len() > 2 {
            has_z = true;
        }
    }
    let mut seq = CoordinateSequence::with_zm_capacity(coords.len(), has_z, false);
    for coord_val in coords {
        let c = read_coordinate(coord_val)?;
        seq.push(c);
    }
    Ok(seq)
}

fn read_coordinate(val: &JsonValue) -> GeosResult<Coordinate> {
    let arr = require_array(val, "coordinate")?;
    match arr.len() {
        1 => Err(GeosError::parse(
            "Expected two or three coordinates found one",
        )),
        2 => Ok(Coordinate::new(
            require_number(&arr[0])?,
            require_number(&arr[1])?,
        )),
        3 => Ok(Coordinate::new_xyz(
            require_number(&arr[0])?,
            require_number(&arr[1])?,
            require_number(&arr[2])?,
        )),
        _ => Err(GeosError::parse(
            "Expected two or three coordinates found more than three",
        )),
    }
}

#[inline]
fn require_number(val: &JsonValue) -> GeosResult<f64> {
    match val {
        JsonValue::Number(n) => Ok(n.as_f64()),
        _ => Err(GeosError::parse(
            "Error parsing JSON: expected numeric coordinate ordinate",
        )),
    }
}

#[inline]
fn require_object<'a>(val: &'a JsonValue, context: &str) -> GeosResult<&'a JsonObject> {
    val.as_object().ok_or_else(|| {
        GeosError::parse(format!("Error parsing JSON: expected object for {context}"))
    })
}

#[inline]
fn require_array<'a>(val: &'a JsonValue, context: &str) -> GeosResult<&'a [JsonValue]> {
    val.as_array().ok_or_else(|| {
        GeosError::parse(format!("Error parsing JSON: expected array for {context}"))
    })
}

#[inline]
fn require_field<'a>(obj: &'a JsonObject, field: &str) -> GeosResult<&'a JsonValue> {
    obj.get(field)
        .ok_or_else(|| GeosError::parse(format!("Error parsing JSON: missing '{field}' field")))
}

#[inline]
fn require_array_field<'a>(obj: &'a JsonObject, field: &str) -> GeosResult<&'a [JsonValue]> {
    let val = require_field(obj, field)?;
    require_array(val, field)
}

#[inline]
fn require_type(obj: &JsonObject) -> GeosResult<&str> {
    let val = require_field(obj, "type")?;
    val.as_str()
        .ok_or_else(|| GeosError::parse("Error parsing JSON: 'type' must be a string"))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::GeometryTypeId;
    use crate::io::json::MAX_JSON_DEPTH;

    #[test]
    fn read_points_2d_3d_and_empty() {
        let reader = GeoJsonReader::new();

        let p2 = reader
            .read(r#"{"type":"Point","coordinates":[-117.0,33.0]}"#)
            .unwrap();
        assert_eq!(p2.geometry_type_id(), GeometryTypeId::Point);
        let pt = p2.as_point().unwrap();
        assert!(!pt.has_z());
        assert_eq!(pt.x().unwrap(), -117.0);
        assert_eq!(pt.y().unwrap(), 33.0);

        let p3 = reader
            .read(r#"{"type":"Point","coordinates":[1.5,2.5,3.5]}"#)
            .unwrap();
        let pt3 = p3.as_point().unwrap();
        assert!(pt3.has_z());
        assert_eq!(pt3.x().unwrap(), 1.5);
        assert_eq!(pt3.y().unwrap(), 2.5);
        assert_eq!(pt3.z().unwrap(), 3.5);

        let pe = reader.read(r#"{"type":"Point","coordinates":[]}"#).unwrap();
        let pte = pe.as_point().unwrap();
        assert!(pte.is_empty());
        assert!(!pte.has_z());
    }

    #[test]
    fn read_linestring_polygon_and_multi_geometries() {
        let reader = GeoJsonReader::new();

        // LineString with mixed 2D/3D
        let ls = reader
            .read(r#"{"type":"LineString","coordinates":[[0,0],[1,1,10]]}"#)
            .unwrap();
        let ls = ls.as_line_string().unwrap();
        assert!(ls.has_z());
        assert_eq!(ls.num_points(), 2);
        assert!(ls.coordinates_ro().get_z(0).is_nan());
        assert_eq!(ls.coordinates_ro().get_z(1), 10.0);

        // Empty LineString
        let lse = reader
            .read(r#"{"type":"LineString","coordinates":[]}"#)
            .unwrap();
        assert!(lse.is_empty());

        // Polygon with hole
        let poly = reader
            .read(
                r#"{"type":"Polygon","coordinates":[
                    [[0,0],[10,0],[10,10],[0,10],[0,0]],
                    [[2,2],[2,8],[8,8],[8,2],[2,2]]
                ]}"#,
            )
            .unwrap();
        let poly = poly.as_polygon().unwrap();
        assert_eq!(poly.num_interior_rings(), 1);
        assert_eq!(poly.area(), 64.0);

        // Empty polygons: [] and [[]]
        let pe1 = reader
            .read(r#"{"type":"Polygon","coordinates":[]}"#)
            .unwrap();
        assert!(pe1.is_empty());
        let pe2 = reader
            .read(r#"{"type":"Polygon","coordinates":[[]]}"#)
            .unwrap();
        assert!(pe2.is_empty());

        // MultiPoint
        let mp = reader
            .read(r#"{"type":"MultiPoint","coordinates":[[0,0],[1,2,3]]}"#)
            .unwrap();
        let mp = mp.as_multi_point().unwrap();
        assert_eq!(mp.num_geometries(), 2);
        assert!(!mp.geometry_n(0).unwrap().has_z());
        assert!(mp.geometry_n(1).unwrap().has_z());

        // MultiLineString
        let mls = reader
            .read(r#"{"type":"MultiLineString","coordinates":[[[0,0],[1,1]],[[2,2],[3,3]]]}"#)
            .unwrap();
        assert_eq!(mls.as_multi_line_string().unwrap().num_geometries(), 2);

        // MultiPolygon
        let mpoly = reader
            .read(
                r#"{"type":"MultiPolygon","coordinates":[
                    [[[0,0],[1,0],[1,1],[0,1],[0,0]]],
                    [[[2,2],[4,2],[4,4],[2,4],[2,2]]]
                ]}"#,
            )
            .unwrap();
        assert_eq!(mpoly.as_multi_polygon().unwrap().num_geometries(), 2);
        assert_eq!(mpoly.area(), 5.0);

        // GeometryCollection
        let gc = reader
            .read(
                r#"{"type":"GeometryCollection","geometries":[
                    {"type":"Point","coordinates":[1,2]},
                    {"type":"LineString","coordinates":[[0,0],[3,4]]}
                ]}"#,
            )
            .unwrap();
        assert_eq!(gc.as_geometry_collection().unwrap().num_geometries(), 2);
    }

    #[test]
    fn read_feature_and_feature_collection() {
        let reader = GeoJsonReader::with_factory(GeometryFactory::with_srid(4326));

        let feature_json = r#"{
            "type": "Feature",
            "id": 123,
            "geometry": {"type": "Point", "coordinates": [10, 20]},
            "properties": {
                "name": "A",
                "count": 5,
                "active": true,
                "nothing": null,
                "tags": ["x", 2],
                "meta": {"nested": false}
            }
        }"#;

        // read() returns the geometry directly
        let g = reader.read(feature_json).unwrap();
        assert_eq!(g.geometry_type_id(), GeometryTypeId::Point);
        assert_eq!(g.srid(), 4326);

        // read_features() preserves id and properties
        let fc = reader.read_features(feature_json).unwrap();
        assert_eq!(fc.len(), 1);
        let feat = &fc.features()[0];
        assert_eq!(feat.id(), "123");
        assert_eq!(
            feat.properties().get("name"),
            Some(&GeoJsonValue::from("A"))
        );
        assert_eq!(
            feat.properties().get("count"),
            Some(&GeoJsonValue::from(5.0))
        );
        assert_eq!(
            feat.properties().get("active"),
            Some(&GeoJsonValue::from(true))
        );
        assert_eq!(feat.properties().get("nothing"), Some(&GeoJsonValue::Null));
        assert_eq!(
            feat.properties().get("tags").unwrap().as_array().unwrap(),
            &[GeoJsonValue::from("x"), GeoJsonValue::from(2.0)]
        );
        assert_eq!(
            feat.properties()
                .get("meta")
                .unwrap()
                .as_object()
                .unwrap()
                .get("nested"),
            Some(&GeoJsonValue::from(false))
        );

        // FeatureCollection with string id, null id, and null properties
        let fc_json = r#"{
            "type": "FeatureCollection",
            "features": [
                {
                    "type": "Feature",
                    "id": "f-1",
                    "geometry": {"type": "Point", "coordinates": [1, 2]},
                    "properties": {}
                },
                {
                    "type": "Feature",
                    "id": null,
                    "geometry": {"type": "Point", "coordinates": [3, 4]},
                    "properties": null
                }
            ]
        }"#;
        let gc = reader.read(fc_json).unwrap();
        assert_eq!(gc.geometry_type_id(), GeometryTypeId::GeometryCollection);
        assert_eq!(gc.num_geometries(), 2);

        let fc2 = reader.read_features(fc_json).unwrap();
        assert_eq!(fc2.len(), 2);
        assert_eq!(fc2.features()[0].id(), "f-1");
        assert_eq!(fc2.features()[1].id(), "");
        assert!(fc2.features()[1].properties().is_empty());

        // Bare geometry via read_features()
        let bare = reader
            .read_features(r#"{"type":"Point","coordinates":[7,8]}"#)
            .unwrap();
        assert_eq!(bare.len(), 1);
        assert_eq!(bare.features()[0].id(), "");
        assert!(bare.features()[0].properties().is_empty());
    }

    #[test]
    fn reject_invalid_geojson_and_nesting_limits() {
        let reader = GeoJsonReader::new();

        let invalid_cases = [
            "",
            "{bad json}",
            "[]",
            "{}",
            r#"{"type": 123}"#,
            r#"{"type": "UnknownType"}"#,
            r#"{"type": "Point"}"#,
            r#"{"type": "Point", "coordinates": [1]}"#,
            r#"{"type": "Point", "coordinates": [1, 2, 3, 4]}"#,
            r#"{"type": "Point", "coordinates": ["1", "2"]}"#,
            r#"{"type": "Point", "coordinates": null}"#,
            r#"{"type": "LineString", "coordinates": [[1, 2]]}"#,
            r#"{"type": "LineString", "coordinates": [[1]]}"#,
            r#"{"type": "Polygon", "coordinates": [[[0,0],[1,0],[1,1]]]}"#,
            r#"{"type": "MultiPoint", "coordinates": [[]]}"#,
            r#"{"type": "GeometryCollection", "geometries": null}"#,
            r#"{"type": "Feature", "geometry": null, "properties": {}}"#,
            r#"{"type": "FeatureCollection", "features": {}}"#,
        ];

        for case in invalid_cases {
            assert!(
                reader.read(case).is_err(),
                "Expected error for invalid GeoJSON: {case}"
            );
        }

        // Nested GeometryCollection at MAX_PARSE_DEPTH (100): succeeds
        let prefix = r#"{"type":"GeometryCollection","geometries":["#;
        let suffix = "]}";
        let ok_gc = format!(
            "{}{}{}",
            prefix.repeat(MAX_PARSE_DEPTH - 1),
            r#"{"type":"GeometryCollection","geometries":[]}"#,
            suffix.repeat(MAX_PARSE_DEPTH - 1)
        );
        assert!(reader.read(&ok_gc).is_ok());

        // Nested GeometryCollection exceeding MAX_PARSE_DEPTH (101): fails cleanly
        let bad_gc = format!(
            "{}{}{}",
            prefix.repeat(MAX_PARSE_DEPTH),
            r#"{"type":"Point","coordinates":[0,0]}"#,
            suffix.repeat(MAX_PARSE_DEPTH)
        );
        assert!(reader.read(&bad_gc).is_err());

        // Nested property exceeding MAX_PARSE_DEPTH: fails cleanly
        let bad_prop = format!(
            r#"{{"type":"Feature","geometry":{{"type":"Point","coordinates":[0,0]}},"properties":{{"a":{}1{}}}}}"#,
            "[".repeat(MAX_PARSE_DEPTH),
            "]".repeat(MAX_PARSE_DEPTH)
        );
        assert!(reader.read_features(&bad_prop).is_err());

        // Raw JSON nesting > 500 in extra field fails cleanly via strict JSON parser
        let deep_extra = format!(
            r#"{{"type":"Point","coordinates":[0,0],"extra":{}{}}}"#,
            "[".repeat(MAX_JSON_DEPTH + 1),
            "]".repeat(MAX_JSON_DEPTH + 1)
        );
        assert!(reader.read(&deep_extra).is_err());

        // Raw JSON nesting <= 500 in extra field succeeds
        let ok_extra = format!(
            r#"{{"type":"Point","coordinates":[0,0],"extra":{}{}}}"#,
            "[".repeat(MAX_JSON_DEPTH - 1),
            "]".repeat(MAX_JSON_DEPTH - 1)
        );
        assert!(reader.read(&ok_extra).is_ok());
    }
}
