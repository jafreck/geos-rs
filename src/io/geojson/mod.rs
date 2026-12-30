//! GeoJSON reader, writer, and feature/value data types matching GEOS 3.15.1
//! (`GeoJSON.h/cpp`, `GeoJsonReader.h/cpp`, `GeoJsonWriter.h/cpp`).

pub mod reader;
pub mod types;
pub mod writer;

pub use reader::{GeoJsonReader, MAX_PARSE_DEPTH};
pub use types::{GeoJsonFeature, GeoJsonFeatureCollection, GeoJsonValue};
pub use writer::{GeoJsonType, GeoJsonWriter};
