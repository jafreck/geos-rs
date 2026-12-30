//! Well-Known Text (WKT) reader, writer, and streaming reader for `geos-rs`.
//!
//! Ports `geos::io::WKTReader`, `geos::io::WKTWriter`, and `geos::io::WKTStreamReader`
//! with GEOS 3.15.1 semantics across all 13 geometry types (2D/Z/M/ZM and EMPTY).

pub mod reader;
mod ryu;
mod ryu_tables;
pub mod stream;
pub mod writer;

pub use reader::{WKTReader, MAX_PARSE_DEPTH};
pub use stream::WKTStreamReader;
pub use writer::WKTWriter;
