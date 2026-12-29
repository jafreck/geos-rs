//! Linear referencing operations (`project`, `interpolate`, `line_substring`) for `geos-rs`.

#![forbid(unsafe_code)]

pub mod builder;
pub mod extract;
pub mod iterator;
pub mod length_index;
pub mod length_map;
pub mod location;
pub mod location_index;

pub use builder::LinearGeometryBuilder;
pub use extract::ExtractLineByLocation;
pub use iterator::LinearIterator;
pub use length_index::{LengthIndexOfPoint, LengthIndexedLine};
pub use length_map::LengthLocationMap;
pub use location::LinearLocation;
pub use location_index::{LocationIndexOfLine, LocationIndexOfPoint, LocationIndexedLine};
