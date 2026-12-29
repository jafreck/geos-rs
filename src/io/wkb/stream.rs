//! Line-delimited HEXWKB stream reader matching GEOS 3.15.1
//! (`include/geos/io/WKBStreamReader.h` and `src/io/WKBStreamReader.cpp`).

use std::io::BufRead;

use crate::core::{GeosError, GeosResult};
use crate::geom::{Geometry, GeometryFactory};

use crate::io::wkb::reader::WKBReader;

/// Reads a sequence of newline-delimited HEXWKB geometries from a buffered stream.
///
/// Mirrors `geos::io::WKBStreamReader`. Each line in the input stream is decoded as one
/// HEXWKB geometry using an internal [`WKBReader`].
#[derive(Debug)]
pub struct WKBStreamReader<R> {
    input: R,
    reader: WKBReader,
    line_buf: String,
}

impl<R> WKBStreamReader<R> {
    /// Creates a `WKBStreamReader` over `input` using the default [`WKBReader`].
    #[inline]
    pub const fn new(input: R) -> Self {
        Self {
            input,
            reader: WKBReader::new(),
            line_buf: String::new(),
        }
    }

    /// Creates a `WKBStreamReader` over `input` using a custom [`GeometryFactory`].
    #[inline]
    pub const fn with_factory(input: R, factory: GeometryFactory) -> Self {
        Self {
            input,
            reader: WKBReader::with_factory(factory),
            line_buf: String::new(),
        }
    }

    /// Creates a `WKBStreamReader` over `input` using an existing [`WKBReader`].
    #[inline]
    pub const fn with_reader(input: R, reader: WKBReader) -> Self {
        Self {
            input,
            reader,
            line_buf: String::new(),
        }
    }

    /// Returns a reference to the underlying [`WKBReader`].
    #[inline]
    pub const fn reader(&self) -> &WKBReader {
        &self.reader
    }

    /// Returns a mutable reference to the underlying [`WKBReader`].
    #[inline]
    pub fn reader_mut(&mut self) -> &mut WKBReader {
        &mut self.reader
    }

    /// Consumes this stream reader and returns the inner reader `R`.
    #[inline]
    pub fn into_inner(self) -> R {
        self.input
    }
}

impl<R: BufRead> WKBStreamReader<R> {
    /// Reads the next HEXWKB line and parses it into a [`Geometry`].
    ///
    /// Returns `Ok(None)` at EOF, `Ok(Some(geom))` on success, or `Err(...)` if reading
    /// or HEXWKB decoding fails.
    pub fn next_geometry(&mut self) -> GeosResult<Option<Geometry>> {
        self.line_buf.clear();
        let bytes_read = self
            .input
            .read_line(&mut self.line_buf)
            .map_err(|e| GeosError::parse(format!("IO error reading HEXWKB stream: {e}")))?;
        if bytes_read == 0 {
            return Ok(None);
        }

        let line = self.line_buf.strip_suffix('\n').unwrap_or(&self.line_buf);
        let line = line.strip_suffix('\r').unwrap_or(line);

        let geom = self.reader.read_hex(line)?;
        Ok(Some(geom))
    }
}

impl<R: BufRead> Iterator for WKBStreamReader<R> {
    type Item = GeosResult<Geometry>;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        self.next_geometry().transpose()
    }
}

#[cfg(test)]
mod tests {
    use std::io::Cursor;

    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::{Geometry, GeometryFactory, GeometryTypeId};

    use crate::io::byte_order::{ByteOrder, WkbFlavor};
    use crate::io::wkb::stream::WKBStreamReader;
    use crate::io::wkb::writer::WKBWriter;

    #[test]
    fn stream_reader_reads_multiple_lines_and_eof() {
        let gf = GeometryFactory::new();
        let g1: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        let g2: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 5.0),
            ]))
            .unwrap()
            .into();
        let g3: Geometry = gf.create_empty_point(false, false).into();

        let writer =
            WKBWriter::with_options(4, ByteOrder::NDR, false, WkbFlavor::Extended).unwrap();
        let payload = format!(
            "{}\n{}\r\n{}",
            writer.write_hex(&g1).unwrap(),
            writer.write_hex(&g2).unwrap(),
            writer.write_hex(&g3).unwrap(),
        );

        let mut sr = WKBStreamReader::new(Cursor::new(payload.as_bytes()));
        let r1 = sr.next_geometry().unwrap().unwrap();
        let r2 = sr.next_geometry().unwrap().unwrap();
        let r3 = sr.next_geometry().unwrap().unwrap();
        assert!(sr.next_geometry().unwrap().is_none());

        assert!(g1.equals_identical(&r1));
        assert!(g2.equals_identical(&r2));
        assert!(g3.equals_identical(&r3));
    }

    #[test]
    fn stream_reader_iterator_and_errors() {
        let gf = GeometryFactory::new();
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(7.0, 8.0)).into();
        let writer = WKBWriter::with_options(4, ByteOrder::XDR, false, WkbFlavor::Iso).unwrap();
        let payload = format!("{}\nNOT_VALID_HEX\n", writer.write_hex(&pt).unwrap());

        let sr = WKBStreamReader::new(Cursor::new(payload.as_bytes()));
        let items: Vec<_> = sr.collect();
        assert_eq!(items.len(), 2);
        assert_eq!(
            items[0].as_ref().unwrap().geometry_type_id(),
            GeometryTypeId::Point
        );
        assert!(items[1].is_err());

        // Empty stream yields 0 items
        let mut empty = WKBStreamReader::new(Cursor::new(b"" as &[u8]));
        assert!(empty.next_geometry().unwrap().is_none());
    }

    #[test]
    fn stream_reader_with_custom_reader_and_factory() {
        use crate::core::PrecisionModel;
        use crate::io::wkb::reader::WKBReader;

        let gf = GeometryFactory::new();
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.234, 5.678)).into();
        let writer =
            WKBWriter::with_options(4, ByteOrder::NDR, false, WkbFlavor::Extended).unwrap();
        let hex = writer.write_hex(&pt).unwrap();

        let fixed_factory = GeometryFactory::with_precision_model(PrecisionModel::fixed(10.0));
        let mut sr = WKBStreamReader::with_factory(Cursor::new(hex.as_bytes()), fixed_factory);
        sr.reader_mut().set_fix_structure(true);
        assert!(sr.reader().fix_structure());

        let g = sr.next_geometry().unwrap().unwrap();
        assert!((g.as_point().unwrap().x().unwrap() - 1.2).abs() < 1e-12);
        assert!((g.as_point().unwrap().y().unwrap() - 5.7).abs() < 1e-12);

        let reader = WKBReader::with_factory(fixed_factory).with_fix_structure(true);
        let mut sr2 = WKBStreamReader::with_reader(Cursor::new(hex.as_bytes()), reader);
        assert!(sr2.next_geometry().unwrap().is_some());
        let _inner = sr2.into_inner();
    }
}
