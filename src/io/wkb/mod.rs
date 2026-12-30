//! Well-Known Binary (WKB / HEXWKB) reader, writer, and stream reader for `geos-io`.
//!
//! Ports `geos::io::WKBReader`, `geos::io::WKBWriter`, and `geos::io::WKBStreamReader`
//! from GEOS 3.15.1 (`include/geos/io/WKBReader.h`, `src/io/WKBReader.cpp`,
//! `include/geos/io/WKBWriter.h`, `src/io/WKBWriter.cpp`,
//! `include/geos/io/WKBStreamReader.h`, `src/io/WKBStreamReader.cpp`).

pub mod reader;
pub mod stream;
pub mod writer;

pub use reader::{WkbReader, MAX_PARSE_DEPTH};
pub use stream::WkbStreamReader;
pub use writer::WkbWriter;
