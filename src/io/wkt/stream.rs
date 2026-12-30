//! Streaming WKT reader over `std::io::Read` mirroring `geos::io::WktStreamReader`.
//!
//! Ports `include/geos/io/WktStreamReader.h` and `src/io/WktStreamReader.cpp`.

use std::io::{BufRead, BufReader, Read};

use crate::core::{GeosError, GeosResult};
use crate::geom::{Geometry, GeometryFactory};

use crate::io::wkt::reader::WktReader;

/// Reads a sequence of Well-Known Text (WKT) geometries (single-line or multi-line)
/// from any [`std::io::Read`] source.
///
/// Mirrors `geos::io::WktStreamReader` without depending on `std::fs` (wasm32-compatible).
#[derive(Debug)]
pub struct WktStreamReader<R: Read> {
    instr: BufReader<R>,
    reader: WktReader,
}

impl<R: Read> WktStreamReader<R> {
    /// Creates a `WktStreamReader` with the default [`WktReader`].
    pub fn new(reader: R) -> Self {
        Self {
            instr: BufReader::new(reader),
            reader: WktReader::new(),
        }
    }

    /// Creates a `WktStreamReader` backed by a custom [`WktReader`].
    pub fn with_reader(instr: R, reader: WktReader) -> Self {
        Self {
            instr: BufReader::new(instr),
            reader,
        }
    }

    /// Creates a `WktStreamReader` using a custom [`GeometryFactory`].
    pub fn with_factory(instr: R, factory: GeometryFactory) -> Self {
        Self {
            instr: BufReader::new(instr),
            reader: WktReader::with_factory(factory),
        }
    }

    /// Enables or disables automatic structural repair on the underlying [`WktReader`].
    #[inline]
    pub fn set_fix_structure(&mut self, do_fix_structure: bool) {
        self.reader.set_fix_structure(do_fix_structure);
    }

    /// Returns a reference to the underlying [`WktReader`].
    #[inline]
    pub const fn wkt_reader(&self) -> &WktReader {
        &self.reader
    }

    /// Reads and parses the next WKT [`Geometry`] from the stream.
    ///
    /// Returns `Ok(None)` at clean EOF. Returns `Err(...)` on I/O errors or malformed WKT.
    pub fn next_geometry(&mut self) -> GeosResult<Option<Geometry>> {
        let mut wkt = String::new();
        let mut l_paren: usize = 0;
        let mut r_paren: usize = 0;
        let mut line = String::new();

        loop {
            line.clear();
            let bytes_read = self
                .instr
                .read_line(&mut line)
                .map_err(|e| GeosError::generic(format!("I/O error reading WKT stream: {e}")))?;

            if bytes_read == 0 {
                if wkt.trim().is_empty() {
                    return Ok(None);
                }
                // Trailing incomplete/malformed WKT at EOF: let WktReader report the parse error
                break;
            }

            if wkt.is_empty() && line.trim().is_empty() {
                continue;
            }

            for b in line.bytes() {
                match b {
                    b'(' => l_paren += 1,
                    b')' => r_paren += 1,
                    _ => {}
                }
            }

            wkt.push_str(&line);

            if l_paren > 0 && l_paren == r_paren {
                break;
            }
            if r_paren > l_paren {
                // Unbalanced closing parenthesis; stop immediately and let WktReader report error
                break;
            }
            if l_paren == 0
                && r_paren == 0
                && line
                    .split_ascii_whitespace()
                    .any(|tok| tok.eq_ignore_ascii_case("EMPTY"))
            {
                break;
            }
        }

        self.reader.read(&wkt).map(Some)
    }

    /// Consumes the stream reader and returns the underlying `R` reader.
    #[inline]
    pub fn into_inner(self) -> R {
        self.instr.into_inner()
    }
}

impl<R: Read> Iterator for WktStreamReader<R> {
    type Item = GeosResult<Geometry>;

    fn next(&mut self) -> Option<Self::Item> {
        match self.next_geometry() {
            Ok(Some(geom)) => Some(Ok(geom)),
            Ok(None) => None,
            Err(err) => Some(Err(err)),
        }
    }
}

#[cfg(test)]
mod tests {
    use std::io::Cursor;

    use super::*;
    use crate::geom::GeometryTypeId;
    use crate::io::wkt::WktWriter;

    #[test]
    fn stream_reads_single_line_multiline_and_empty_wkts() {
        let input = "\n\
            POINT (1 2)\n\
            \n\
            POLYGON (\n\
              (0 0, 10 0, 10 10, 0 10, 0 0),\n\
              (2 2, 2 8, 8 8, 8 2, 2 2)\n\
            )\n\
            LINESTRING Z EMPTY\n\
            POINT\n\
            EMPTY\n\
            CIRCULARSTRING (0 0, 1 1, 2 0)";

        let mut stream = WktStreamReader::new(Cursor::new(input.as_bytes()));
        let geoms: Vec<Geometry> = stream
            .by_ref()
            .collect::<GeosResult<Vec<_>>>()
            .expect("stream should parse cleanly");

        assert_eq!(geoms.len(), 5);
        assert_eq!(geoms[0].geometry_type_id(), GeometryTypeId::Point);
        assert_eq!(geoms[1].geometry_type_id(), GeometryTypeId::Polygon);
        assert_eq!(geoms[2].geometry_type_id(), GeometryTypeId::LineString);
        assert!(geoms[2].is_empty() && geoms[2].has_z());
        assert_eq!(geoms[3].geometry_type_id(), GeometryTypeId::Point);
        assert!(geoms[3].is_empty());
        assert_eq!(geoms[4].geometry_type_id(), GeometryTypeId::CircularString);

        // Subsequent calls return None
        assert!(stream.next_geometry().unwrap().is_none());
    }

    #[test]
    fn stream_roundtrips_formatted_writer_output() {
        let reader = WktReader::new();
        let writer = WktWriter::new();
        let orig = [
            reader.read("POINT Z (1 2 3)").unwrap(),
            reader
                .read("MULTIPOLYGON (((0 0, 4 0, 4 4, 0 4, 0 0)), ((10 10, 12 10, 12 12, 10 12, 10 10)))")
                .unwrap(),
            reader
                .read("GEOMETRYCOLLECTION (POINT (1 2), LINESTRING (0 0, 1 1))")
                .unwrap(),
        ];

        let mut payload = String::new();
        for g in &orig {
            payload.push_str(&writer.write_formatted(g));
            payload.push('\n');
        }

        let stream = WktStreamReader::new(Cursor::new(payload.into_bytes()));
        let parsed: Vec<Geometry> = stream.collect::<GeosResult<Vec<_>>>().unwrap();
        assert_eq!(parsed.len(), orig.len());
        for (a, b) in orig.iter().zip(parsed.iter()) {
            assert!(a.equals_identical(b));
        }
    }

    #[test]
    fn stream_reports_errors_and_handles_empty_input() {
        let mut empty = WktStreamReader::new(Cursor::new(b"   \n\t\n".as_slice()));
        assert!(empty.next_geometry().unwrap().is_none());

        let mut truncated = WktStreamReader::new(Cursor::new(b"POLYGON ((0 0, 1 0".as_slice()));
        assert!(truncated.next_geometry().is_err());

        let mut extra_close = WktStreamReader::new(Cursor::new(b"POINT (1 2))\n".as_slice()));
        assert!(extra_close.next_geometry().is_err());

        let mut fixer =
            WktStreamReader::new(Cursor::new(b"POLYGON ((0 0, 2 0, 2 2, 0 2))\n".as_slice()));
        fixer.set_fix_structure(true);
        let poly = fixer.next_geometry().unwrap().unwrap();
        assert_eq!(poly.as_polygon().unwrap().exterior_ring().num_points(), 5);
    }
}
