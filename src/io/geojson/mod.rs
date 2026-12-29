//! GeoJSON reader, writer, and feature/value data types matching GEOS 3.15.1
//! (`GeoJSON.h/cpp`, `GeoJSONReader.h/cpp`, `GeoJSONWriter.h/cpp`).

pub mod reader;
pub mod types;
pub mod writer;

pub use reader::{GeoJSONReader, MAX_PARSE_DEPTH};
pub use types::{GeoJSONFeature, GeoJSONFeatureCollection, GeoJSONValue};
pub use writer::{GeoJSONType, GeoJSONWriter};
