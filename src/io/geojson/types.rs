//! GeoJSON value, feature, and feature collection types matching GEOS 3.15.1
//! (`include/geos/io/GeoJSON.h` and `src/io/GeoJSON.cpp`).

use std::collections::BTreeMap;

use crate::core::{GeosError, GeosResult};
use crate::geom::Geometry;

/// A JSON value stored inside a [`GeoJSONFeature`]'s properties map,
/// mirroring `geos::io::GeoJSONValue`.
#[derive(Debug, Clone, PartialEq, Default)]
pub enum GeoJSONValue {
    /// Floating-point JSON number.
    Number(f64),
    /// JSON string.
    String(String),
    /// JSON `null`.
    #[default]
    Null,
    /// JSON boolean.
    Boolean(bool),
    /// JSON object with keys sorted lexicographically (matching `std::map`).
    Object(BTreeMap<String, GeoJSONValue>),
    /// JSON array.
    Array(Vec<GeoJSONValue>),
}

impl Drop for GeoJSONValue {
    fn drop(&mut self) {
        let mut stack: Vec<GeoJSONValue> = match self {
            Self::Array(arr) => std::mem::take(arr),
            Self::Object(obj) => std::mem::take(obj).into_values().collect(),
            _ => return,
        };
        while let Some(mut val) = stack.pop() {
            match &mut val {
                Self::Array(arr) => stack.extend(std::mem::take(arr)),
                Self::Object(obj) => stack.extend(std::mem::take(obj).into_values()),
                _ => {}
            }
        }
    }
}

impl GeoJSONValue {
    /// Returns `true` if this value is [`GeoJSONValue::Number`].
    #[inline]
    pub const fn is_number(&self) -> bool {
        matches!(self, Self::Number(_))
    }

    /// Returns `true` if this value is [`GeoJSONValue::String`].
    #[inline]
    pub const fn is_string(&self) -> bool {
        matches!(self, Self::String(_))
    }

    /// Returns `true` if this value is [`GeoJSONValue::Null`].
    #[inline]
    pub const fn is_null(&self) -> bool {
        matches!(self, Self::Null)
    }

    /// Returns `true` if this value is [`GeoJSONValue::Boolean`].
    #[inline]
    pub const fn is_boolean(&self) -> bool {
        matches!(self, Self::Boolean(_))
    }

    /// Returns `true` if this value is [`GeoJSONValue::Object`].
    #[inline]
    pub const fn is_object(&self) -> bool {
        matches!(self, Self::Object(_))
    }

    /// Returns `true` if this value is [`GeoJSONValue::Array`].
    #[inline]
    pub const fn is_array(&self) -> bool {
        matches!(self, Self::Array(_))
    }

    /// Returns the numeric value if this is [`GeoJSONValue::Number`].
    #[inline]
    pub const fn as_number(&self) -> Option<f64> {
        match *self {
            Self::Number(v) => Some(v),
            _ => None,
        }
    }

    /// Returns the string slice if this is [`GeoJSONValue::String`].
    #[inline]
    pub fn as_str(&self) -> Option<&str> {
        match self {
            Self::String(s) => Some(s.as_str()),
            _ => None,
        }
    }

    /// Returns `Some(())` if this is [`GeoJSONValue::Null`].
    #[inline]
    pub const fn as_null(&self) -> Option<()> {
        match self {
            Self::Null => Some(()),
            _ => None,
        }
    }

    /// Returns the boolean value if this is [`GeoJSONValue::Boolean`].
    #[inline]
    pub const fn as_boolean(&self) -> Option<bool> {
        match *self {
            Self::Boolean(b) => Some(b),
            _ => None,
        }
    }

    /// Returns the object map if this is [`GeoJSONValue::Object`].
    #[inline]
    pub const fn as_object(&self) -> Option<&BTreeMap<String, GeoJSONValue>> {
        match self {
            Self::Object(o) => Some(o),
            _ => None,
        }
    }

    /// Returns the element slice if this is [`GeoJSONValue::Array`].
    #[inline]
    pub fn as_array(&self) -> Option<&[GeoJSONValue]> {
        match self {
            Self::Array(a) => Some(a.as_slice()),
            _ => None,
        }
    }

    /// Returns the numeric value or an error if this value is not a number
    /// (`GeoJSONValue::getNumber`).
    #[inline]
    pub fn get_number(&self) -> GeosResult<f64> {
        self.as_number()
            .ok_or_else(|| GeosError::illegal_argument("GeoJSONValue is not a number"))
    }

    /// Returns the string value or an error if this value is not a string
    /// (`GeoJSONValue::getString`).
    #[inline]
    pub fn get_string(&self) -> GeosResult<&str> {
        self.as_str()
            .ok_or_else(|| GeosError::illegal_argument("GeoJSONValue is not a string"))
    }

    /// Returns `Ok(())` if this value is null or an error otherwise
    /// (`GeoJSONValue::getNull`).
    #[inline]
    pub fn get_null(&self) -> GeosResult<()> {
        self.as_null()
            .ok_or_else(|| GeosError::illegal_argument("GeoJSONValue is not null"))
    }

    /// Returns the boolean value or an error if this value is not a boolean
    /// (`GeoJSONValue::getBoolean`).
    #[inline]
    pub fn get_boolean(&self) -> GeosResult<bool> {
        self.as_boolean()
            .ok_or_else(|| GeosError::illegal_argument("GeoJSONValue is not a boolean"))
    }

    /// Returns the object map or an error if this value is not an object
    /// (`GeoJSONValue::getObject`).
    #[inline]
    pub fn get_object(&self) -> GeosResult<&BTreeMap<String, GeoJSONValue>> {
        self.as_object()
            .ok_or_else(|| GeosError::illegal_argument("GeoJSONValue is not an object"))
    }

    /// Returns the array slice or an error if this value is not an array
    /// (`GeoJSONValue::getArray`).
    #[inline]
    pub fn get_array(&self) -> GeosResult<&[GeoJSONValue]> {
        self.as_array()
            .ok_or_else(|| GeosError::illegal_argument("GeoJSONValue is not an array"))
    }
}

impl From<f64> for GeoJSONValue {
    #[inline]
    fn from(v: f64) -> Self {
        Self::Number(v)
    }
}

impl From<i32> for GeoJSONValue {
    #[inline]
    fn from(v: i32) -> Self {
        Self::Number(f64::from(v))
    }
}

impl From<i64> for GeoJSONValue {
    #[inline]
    fn from(v: i64) -> Self {
        Self::Number(v as f64)
    }
}

impl From<u32> for GeoJSONValue {
    #[inline]
    fn from(v: u32) -> Self {
        Self::Number(f64::from(v))
    }
}

impl From<u64> for GeoJSONValue {
    #[inline]
    fn from(v: u64) -> Self {
        Self::Number(v as f64)
    }
}

impl From<bool> for GeoJSONValue {
    #[inline]
    fn from(v: bool) -> Self {
        Self::Boolean(v)
    }
}

impl From<String> for GeoJSONValue {
    #[inline]
    fn from(v: String) -> Self {
        Self::String(v)
    }
}

impl From<&str> for GeoJSONValue {
    #[inline]
    fn from(v: &str) -> Self {
        Self::String(v.to_owned())
    }
}

impl From<BTreeMap<String, GeoJSONValue>> for GeoJSONValue {
    #[inline]
    fn from(v: BTreeMap<String, GeoJSONValue>) -> Self {
        Self::Object(v)
    }
}

impl From<Vec<GeoJSONValue>> for GeoJSONValue {
    #[inline]
    fn from(v: Vec<GeoJSONValue>) -> Self {
        Self::Array(v)
    }
}

impl From<()> for GeoJSONValue {
    #[inline]
    fn from((): ()) -> Self {
        Self::Null
    }
}

/// A GeoJSON Feature containing a [`Geometry`], a property map, and an optional string ID,
/// mirroring `geos::io::GeoJSONFeature`.
#[derive(Debug, Clone)]
pub struct GeoJSONFeature {
    geometry: Geometry,
    properties: BTreeMap<String, GeoJSONValue>,
    id: String,
}

impl GeoJSONFeature {
    /// Creates a feature with an empty ID (`""`).
    #[inline]
    pub fn new(geometry: Geometry, properties: BTreeMap<String, GeoJSONValue>) -> Self {
        Self {
            geometry,
            properties,
            id: String::new(),
        }
    }

    /// Creates a feature with an explicit ID string.
    #[inline]
    pub fn with_id(
        geometry: Geometry,
        properties: BTreeMap<String, GeoJSONValue>,
        id: impl Into<String>,
    ) -> Self {
        Self {
            geometry,
            properties,
            id: id.into(),
        }
    }

    /// Returns a reference to the feature's [`Geometry`] (`GeoJSONFeature::getGeometry`).
    #[inline]
    pub const fn geometry(&self) -> &Geometry {
        &self.geometry
    }

    /// Consumes this feature and returns its [`Geometry`].
    #[inline]
    pub fn into_geometry(self) -> Geometry {
        self.geometry
    }

    /// Returns a reference to the feature's properties map (`GeoJSONFeature::getProperties`).
    #[inline]
    pub const fn properties(&self) -> &BTreeMap<String, GeoJSONValue> {
        &self.properties
    }

    /// Returns the feature's ID string (`""` if unset) (`GeoJSONFeature::getId`).
    #[inline]
    pub fn id(&self) -> &str {
        &self.id
    }
}

/// A GeoJSON FeatureCollection holding a list of [`GeoJSONFeature`] values,
/// mirroring `geos::io::GeoJSONFeatureCollection`.
#[derive(Debug, Clone, Default)]
pub struct GeoJSONFeatureCollection {
    features: Vec<GeoJSONFeature>,
}

impl GeoJSONFeatureCollection {
    /// Creates a feature collection from a vector of features.
    #[inline]
    pub const fn new(features: Vec<GeoJSONFeature>) -> Self {
        Self { features }
    }

    /// Returns the slice of features (`GeoJSONFeatureCollection::getFeatures`).
    #[inline]
    pub fn features(&self) -> &[GeoJSONFeature] {
        &self.features
    }

    /// Consumes this collection and returns its underlying `Vec<GeoJSONFeature>`.
    #[inline]
    pub fn into_features(self) -> Vec<GeoJSONFeature> {
        self.features
    }

    /// Returns the number of features in this collection.
    #[inline]
    pub fn len(&self) -> usize {
        self.features.len()
    }

    /// Returns `true` if this collection contains no features.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.features.is_empty()
    }

    /// Iterates over references to the features in this collection.
    #[inline]
    pub fn iter(&self) -> std::slice::Iter<'_, GeoJSONFeature> {
        self.features.iter()
    }
}

impl IntoIterator for GeoJSONFeatureCollection {
    type Item = GeoJSONFeature;
    type IntoIter = std::vec::IntoIter<GeoJSONFeature>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.features.into_iter()
    }
}

impl<'a> IntoIterator for &'a GeoJSONFeatureCollection {
    type Item = &'a GeoJSONFeature;
    type IntoIter = std::slice::Iter<'a, GeoJSONFeature>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.features.iter()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;
    use crate::geom::GeometryFactory;

    #[test]
    fn geojson_value_predicates_and_getters() {
        let num = GeoJSONValue::from(42.5_f64);
        assert!(num.is_number());
        assert!(!num.is_string());
        assert_eq!(num.get_number().unwrap(), 42.5);
        assert!(num.get_string().is_err());

        let s = GeoJSONValue::from("hello");
        assert!(s.is_string());
        assert_eq!(s.get_string().unwrap(), "hello");
        assert!(s.get_number().is_err());

        let n = GeoJSONValue::default();
        assert!(n.is_null());
        assert_eq!(n.get_null().unwrap(), ());
        assert!(n.get_boolean().is_err());

        let b = GeoJSONValue::from(true);
        assert!(b.is_boolean());
        assert!(b.get_boolean().unwrap());
        assert!(b.get_null().is_err());

        let arr = GeoJSONValue::from(vec![GeoJSONValue::from(1_i32), GeoJSONValue::from("a")]);
        assert!(arr.is_array());
        assert_eq!(arr.get_array().unwrap().len(), 2);
        assert!(arr.get_object().is_err());

        let mut map = BTreeMap::new();
        map.insert("k".to_owned(), GeoJSONValue::from(false));
        let obj = GeoJSONValue::from(map);
        assert!(obj.is_object());
        assert_eq!(
            obj.get_object().unwrap().get("k"),
            Some(&GeoJSONValue::Boolean(false))
        );
        assert!(obj.get_array().is_err());
    }

    #[test]
    fn geojson_value_deep_drop_does_not_overflow() {
        let mut val = GeoJSONValue::Null;
        for _ in 0..10_000 {
            val = GeoJSONValue::Array(vec![val]);
        }
        drop(val);
    }

    #[test]
    fn geojson_feature_and_collection_accessors() {
        let gf = GeometryFactory::new();
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        let mut props = BTreeMap::new();
        props.insert("name".to_owned(), GeoJSONValue::from("origin"));

        let f1 = GeoJSONFeature::new(pt.clone(), props.clone());
        assert_eq!(f1.id(), "");
        assert!(f1.geometry().equals_identical(&pt));
        assert_eq!(
            f1.properties().get("name"),
            Some(&GeoJSONValue::from("origin"))
        );

        let f2 = GeoJSONFeature::with_id(pt, props, "feat-1");
        assert_eq!(f2.id(), "feat-1");

        let fc = GeoJSONFeatureCollection::new(vec![f1, f2]);
        assert_eq!(fc.len(), 2);
        assert!(!fc.is_empty());
        assert_eq!(fc.features()[1].id(), "feat-1");
        assert_eq!(fc.iter().count(), 2);
        assert_eq!(fc.into_features().len(), 2);
    }
}
