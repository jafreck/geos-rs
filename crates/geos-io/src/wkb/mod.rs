//! Well-Known Binary (WKB / HEXWKB) reader, writer, and stream reader for `geos-io`.
//!
//! Ports `geos::io::WKBReader`, `geos::io::WKBWriter`, and `geos::io::WKBStreamReader`
//! from GEOS 3.15.1 (`include/geos/io/WKBReader.h`, `src/io/WKBReader.cpp`,
//! `include/geos/io/WKBWriter.h`, `src/io/WKBWriter.cpp`,
//! `include/geos/io/WKBStreamReader.h`, `src/io/WKBStreamReader.cpp`).

pub mod reader;
pub mod stream;
pub mod writer;

pub use reader::{WKBReader, MAX_PARSE_DEPTH};
pub use stream::WKBStreamReader;
pub use writer::WKBWriter;

/// Lower-camel alias for [`WKBReader`].
pub type WkbReader = WKBReader;
/// Lower-camel alias for [`WKBWriter`].
pub type WkbWriter = WKBWriter;
/// Lower-camel alias for [`WKBStreamReader`].
pub type WkbStreamReader<R> = WKBStreamReader<R>;
