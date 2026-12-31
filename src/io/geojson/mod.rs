//! GeoJSON reader, writer, and feature/value data types matching GEOS 3.15.1
//! (`GeoJSON.h/cpp`, `GeoJSONReader.h/cpp`, `GeoJSONWriter.h/cpp`).

pub mod reader;
pub mod types;
pub mod writer;

pub use reader::GeoJsonReader;
pub use types::{GeoJsonFeature, GeoJsonFeatureCollection, GeoJsonValue};
pub use writer::{GeoJsonType, GeoJsonWriter};
