//! Well-Known Binary (WKB / HEXWKB) reader matching GEOS 3.15.1
//! (`include/geos/io/WKBReader.h` and `src/io/WKBReader.cpp`).

use std::io::{Read, Write};

use crate::core::{
    constants::DOUBLE_NOT_A_NUMBER, CoordinateSequence, CoordinateXYZM, GeosError, GeosResult,
};
use crate::geom::{
    CircularString, CompoundCurve, Curve, CurvePolygon, Geometry, GeometryCollection,
    GeometryFactory, GeometryTypeId, GeometryTypeName, LineString, LinearRing, MultiCurve,
    MultiLineString, MultiPoint, MultiPolygon, MultiSurface, Point, Polygon, SimpleCurve, Surface,
};

use crate::io::byte_order::{wkb_constants, ByteOrder, ByteOrderDataInStream, WkbType};

/// Maximum permitted geometry nesting depth during WKB parsing (`MAX_PARSE_DEPTH = 100`).
pub const MAX_PARSE_DEPTH: usize = 100;

const HEX_UPPER: &[u8; 16] = b"0123456789ABCDEF";

/// Reads [`Geometry`] values from Well-Known Binary (WKB) and HEXWKB representations.
///
/// Mirrors `geos::io::WKBReader` with full support for:
/// - NDR (little-endian) and XDR (big-endian) byte orders, including mixed nested byte orders,
/// - ISO SQL/MM (`+1000`/`+2000`/`+3000`) and PostGIS Extended WKB (`0x80000000`/`0x40000000`/
///   `0x20000000` SRID) dimension and SRID encodings,
/// - all 13 GEOS 3.15.1 geometry types (including `CircularString`, `CompoundCurve`,
///   `CurvePolygon`, `MultiCurve`, and `MultiSurface`),
/// - optional ring auto-closing (`fix_structure`),
/// - OOM-bomb count validation against remaining input buffer size, and
/// - maximum nesting depth enforcement (`<= 100`).
///
/// Unlike C++ `WkbReader`, parsing state is kept on the stack per call so a single
/// [`WkbReader`] instance is reusable and `Send + Sync`.
#[derive(Debug, Clone)]
pub struct WkbReader {
    factory: GeometryFactory,
    fix_structure: bool,
}

impl WkbReader {
    /// Creates a new `WkbReader` using the default [`GeometryFactory`].
    #[inline]
    pub const fn new() -> Self {
        Self {
            factory: GeometryFactory::new(),
            fix_structure: false,
        }
    }

    /// Creates a new `WkbReader` using the supplied [`GeometryFactory`].
    #[inline]
    pub const fn with_factory(factory: GeometryFactory) -> Self {
        Self {
            factory,
            fix_structure: false,
        }
    }

    /// Returns a reference to the configured [`GeometryFactory`].
    #[inline]
    pub const fn factory(&self) -> &GeometryFactory {
        &self.factory
    }

    /// Returns whether unclosed polygon rings are automatically closed during parsing.
    #[inline]
    pub const fn fix_structure(&self) -> bool {
        self.fix_structure
    }

    /// Configures whether unclosed polygon rings are automatically closed during parsing
    /// (`WkbReader::setFixStructure`).
    #[inline]
    pub fn set_fix_structure(&mut self, do_fix_structure: bool) {
        self.fix_structure = do_fix_structure;
    }

    /// Builder-style helper setting `fix_structure`.
    #[inline]
    #[must_use]
    pub const fn with_fix_structure(mut self, do_fix_structure: bool) -> Self {
        self.fix_structure = do_fix_structure;
        self
    }

    /// Reads a [`Geometry`] from a binary WKB byte slice.
    pub fn read(&self, buf: &[u8]) -> GeosResult<Geometry> {
        let mut state = WkbReadState {
            factory: &self.factory,
            fix_structure: self.fix_structure,
            dis: ByteOrderDataInStream::new(buf),
        };
        state.read_geometry(0)
    }

    /// Reads a [`Geometry`] from a binary [`Read`] stream.
    pub fn read_stream<R: Read>(&self, reader: &mut R) -> GeosResult<Geometry> {
        let mut buf = Vec::new();
        reader
            .read_to_end(&mut buf)
            .map_err(|e| GeosError::parse(format!("IO error reading WKB stream: {e}")))?;
        self.read(&buf)
    }

    /// Reads a [`Geometry`] from an ASCII hexadecimal WKB string (`WKBReader::readHEX`).
    pub fn read_hex(&self, hex: &str) -> GeosResult<Geometry> {
        self.read_hex_bytes(hex.as_bytes())
    }

    /// Reads a [`Geometry`] from an ASCII hexadecimal WKB byte slice.
    pub fn read_hex_bytes(&self, hex: &[u8]) -> GeosResult<Geometry> {
        let bytes = decode_hex_bytes(hex)?;
        self.read(&bytes)
    }

    /// Reads a [`Geometry`] from an ASCII hexadecimal [`Read`] stream (`WKBReader::readHEX`).
    pub fn read_hex_stream<R: Read>(&self, reader: &mut R) -> GeosResult<Geometry> {
        let mut hex_buf = Vec::new();
        reader
            .read_to_end(&mut hex_buf)
            .map_err(|e| GeosError::parse(format!("IO error reading HEXWKB stream: {e}")))?;
        self.read_hex_bytes(&hex_buf)
    }

    /// Encodes a binary WKB slice as an uppercase hexadecimal string (`WkbReader::printHEX`).
    pub fn print_hex(bytes: &[u8]) -> String {
        let mut out = String::with_capacity(bytes.len().saturating_mul(2));
        for &b in bytes {
            out.push(HEX_UPPER[(b >> 4) as usize] as char);
            out.push(HEX_UPPER[(b & 0x0f) as usize] as char);
        }
        out
    }

    /// Writes a binary WKB slice as uppercase hexadecimal ASCII bytes into `out`.
    pub fn print_hex_to<W: Write>(bytes: &[u8], out: &mut W) -> GeosResult<()> {
        let mut pair = [0u8; 2];
        for &b in bytes {
            pair[0] = HEX_UPPER[(b >> 4) as usize];
            pair[1] = HEX_UPPER[(b & 0x0f) as usize];
            out.write_all(&pair)
                .map_err(|e| GeosError::generic(format!("IO error writing HEXWKB: {e}")))?;
        }
        Ok(())
    }

    /// Reads raw bytes from `input` and writes uppercase hexadecimal ASCII bytes to `out`
    /// (`WkbReader::printHEX(std::istream&, std::ostream&)`).
    pub fn print_hex_stream<R: Read, W: Write>(input: &mut R, out: &mut W) -> GeosResult<()> {
        let mut chunk = [0u8; 1024];
        loop {
            let n = input
                .read(&mut chunk)
                .map_err(|e| GeosError::generic(format!("IO error reading WKB stream: {e}")))?;
            if n == 0 {
                break;
            }
            Self::print_hex_to(&chunk[..n], out)?;
        }
        Ok(())
    }
}

impl Default for WkbReader {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

#[inline]
fn ascii_hex_to_u8(val: u8) -> GeosResult<u8> {
    match val {
        b'0'..=b'9' => Ok(val - b'0'),
        b'A'..=b'F' => Ok(val - b'A' + 10),
        b'a'..=b'f' => Ok(val - b'a' + 10),
        _ => Err(GeosError::parse("Invalid HEX char")),
    }
}

fn decode_hex_bytes(hex: &[u8]) -> GeosResult<Vec<u8>> {
    let mut out = Vec::with_capacity(hex.len() / 2);
    let mut chunks = hex.chunks_exact(2);
    for pair in &mut chunks {
        let high = ascii_hex_to_u8(pair[0])?;
        let low = ascii_hex_to_u8(pair[1])?;
        out.push((high << 4) | low);
    }
    if !chunks.remainder().is_empty() {
        return Err(GeosError::parse("Premature end of HEX string"));
    }
    Ok(out)
}

#[derive(Debug, Clone, Copy)]
struct CoordDims {
    input_dimension: u8,
    has_z: bool,
    has_m: bool,
}

struct WkbReadState<'a> {
    factory: &'a GeometryFactory,
    fix_structure: bool,
    dis: ByteOrderDataInStream<'a>,
}

impl<'a> WkbReadState<'a> {
    /// Guards against OOM-bomb object counts by checking remaining buffer bytes
    /// (`WkbReader::minMemSize`).
    fn min_mem_size(&self, geom_type: GeometryTypeId, size: u64) -> GeosResult<()> {
        const MIN_COORD_SIZE: u64 = 2 * 8;
        const MIN_PT_SIZE: u64 = (1 + 4) + MIN_COORD_SIZE;
        const MIN_LINE_SIZE: u64 = 1 + 4 + 4; // empty line
        const MIN_RING_SIZE: u64 = 4; // empty ring
        const MIN_POLY_SIZE: u64 = 1 + 4 + 4; // empty polygon
        const MIN_GEOM_SIZE: u64 = MIN_LINE_SIZE;

        let per_element: u64 = match geom_type {
            GeometryTypeId::LineString
            | GeometryTypeId::LinearRing
            | GeometryTypeId::CircularString
            | GeometryTypeId::CompoundCurve
            | GeometryTypeId::Point => MIN_COORD_SIZE,
            GeometryTypeId::Polygon | GeometryTypeId::CurvePolygon => MIN_RING_SIZE,
            GeometryTypeId::MultiPoint => MIN_PT_SIZE,
            GeometryTypeId::MultiLineString | GeometryTypeId::MultiCurve => MIN_LINE_SIZE,
            GeometryTypeId::MultiPolygon | GeometryTypeId::MultiSurface => MIN_POLY_SIZE,
            GeometryTypeId::GeometryCollection => MIN_GEOM_SIZE,
        };

        if per_element > 0 && size > (self.dis.size() as u64) / per_element {
            return Err(GeosError::parse(
                "Input buffer is smaller than requested object size",
            ));
        }
        Ok(())
    }

    fn read_geometry(&mut self, depth: usize) -> GeosResult<Geometry> {
        if depth >= MAX_PARSE_DEPTH {
            return Err(GeosError::parse(
                "Input geometry exceeds nesting depth limit",
            ));
        }
        let next_depth = depth + 1;

        // Determine byte order (matching GEOS: default remains current/machine endian
        // if the byte is neither wkbNDR nor wkbXDR).
        let byte_order = self.dis.read_byte()?;
        if byte_order == wkb_constants::WKB_NDR {
            self.dis.set_order(ByteOrder::LittleEndian);
        } else if byte_order == wkb_constants::WKB_XDR {
            self.dis.set_order(ByteOrder::BigEndian);
        }

        let type_int = self.dis.read_unsigned()?;
        // Pick up both ISO and SFSQL/EWKB geometry type and ordinate flags.
        let geometry_type = (type_int & 0xffff) % 1000;
        let iso_type_range = (type_int & 0xffff) / 1000;
        let iso_has_z = iso_type_range == 1 || iso_type_range == 3;
        let iso_has_m = iso_type_range == 2 || iso_type_range == 3;

        let sfsql_has_z = (type_int & wkb_constants::EWKB_Z_FLAG) != 0;
        let sfsql_has_m = (type_int & wkb_constants::EWKB_M_FLAG) != 0;

        let has_z = sfsql_has_z || iso_has_z;
        let has_m = sfsql_has_m || iso_has_m;
        let input_dimension = match (has_z, has_m) {
            (true, true) => 4,
            (true, false) | (false, true) => 3,
            (false, false) => 2,
        };
        let dims = CoordDims {
            input_dimension,
            has_z,
            has_m,
        };

        let has_srid = (type_int & wkb_constants::EWKB_SRID_FLAG) != 0;
        let srid = if has_srid { self.dis.read_int()? } else { 0 };

        let wkb_type = WkbType::from_u32(geometry_type)?;
        let mut result: Geometry = match wkb_type {
            WkbType::Point => self.read_point(dims)?.into(),
            WkbType::LineString => self.read_line_string(dims)?.into(),
            WkbType::CircularString => self.read_circular_string(dims)?.into(),
            WkbType::CompoundCurve => self.read_compound_curve(next_depth)?.into(),
            WkbType::Polygon => self.read_polygon(dims)?.into(),
            WkbType::CurvePolygon => self.read_curve_polygon(dims, next_depth)?.into(),
            WkbType::MultiPoint => self.read_multi_point(next_depth)?.into(),
            WkbType::MultiLineString => self.read_multi_line_string(next_depth)?.into(),
            WkbType::MultiPolygon => self.read_multi_polygon(next_depth)?.into(),
            WkbType::GeometryCollection => self.read_geometry_collection(next_depth)?.into(),
            WkbType::MultiCurve => self.read_multi_curve(next_depth)?.into(),
            WkbType::MultiSurface => self.read_multi_surface(next_depth)?.into(),
        };

        result.set_srid(srid);
        Ok(result)
    }

    fn read_point(&mut self, dims: CoordDims) -> GeosResult<Point> {
        let mut seq = self.read_coordinate_sequence(1, dims)?;

        // POINT EMPTY is encoded with (NaN, NaN)
        let coord = seq.get_xy(0);
        if coord.x.is_nan() && coord.y.is_nan() {
            seq.clear();
        }

        self.factory.create_point_from_sequence(seq)
    }

    fn read_line_string(&mut self, dims: CoordDims) -> GeosResult<LineString> {
        let size = self.dis.read_unsigned()?;
        self.min_mem_size(GeometryTypeId::LineString, u64::from(size))?;
        let pts = self.read_coordinate_sequence(size, dims)?;
        self.factory.create_line_string(pts)
    }

    fn read_linear_ring(&mut self, dims: CoordDims) -> GeosResult<LinearRing> {
        let size = self.dis.read_unsigned()?;
        self.min_mem_size(GeometryTypeId::LinearRing, u64::from(size))?;
        let mut pts = self.read_coordinate_sequence(size, dims)?;
        // Replace unclosed ring with closed ring when fix_structure is enabled
        if self.fix_structure && !pts.is_ring() {
            pts.close_ring(false);
        }
        self.factory.create_linear_ring(pts)
    }

    fn read_circular_string(&mut self, dims: CoordDims) -> GeosResult<CircularString> {
        let size = self.dis.read_unsigned()?;
        self.min_mem_size(GeometryTypeId::CircularString, u64::from(size))?;
        let pts = self.read_coordinate_sequence(size, dims)?;
        self.factory.create_circular_string(pts)
    }

    fn read_compound_curve(&mut self, depth: usize) -> GeosResult<CompoundCurve> {
        let num_curves = self.dis.read_unsigned()?;
        self.min_mem_size(GeometryTypeId::CompoundCurve, u64::from(num_curves))?;

        let mut curves = Vec::with_capacity(num_curves as usize);
        for _ in 0..num_curves {
            let g = self.read_geometry(depth)?;
            let got = g.geometry_type();
            let simple = SimpleCurve::try_from(g).map_err(|_| {
                GeosError::parse(format!("Expected {} but got {got}", SimpleCurve::NAME))
            })?;
            curves.push(simple);
        }

        self.factory.create_compound_curve(curves)
    }

    fn read_polygon(&mut self, dims: CoordDims) -> GeosResult<Polygon> {
        let num_rings = self.dis.read_unsigned()?;
        self.min_mem_size(GeometryTypeId::Polygon, u64::from(num_rings))?;

        if num_rings == 0 {
            let coords = CoordinateSequence::with_zm(0, dims.has_z, dims.has_m);
            let shell = self.factory.create_linear_ring(coords)?;
            return self.factory.create_polygon_shell(shell);
        }

        let shell = self.read_linear_ring(dims)?;
        if num_rings > 1 {
            let num_holes = (num_rings - 1) as usize;
            let mut holes = Vec::with_capacity(num_holes);
            for _ in 0..num_holes {
                holes.push(self.read_linear_ring(dims)?);
            }
            return self.factory.create_polygon(shell, holes);
        }

        self.factory.create_polygon_shell(shell)
    }

    fn read_curve_polygon(&mut self, dims: CoordDims, depth: usize) -> GeosResult<CurvePolygon> {
        let num_rings = self.dis.read_unsigned()?;
        self.min_mem_size(GeometryTypeId::CurvePolygon, u64::from(num_rings))?;

        if num_rings == 0 {
            return Ok(self
                .factory
                .create_empty_curve_polygon(dims.has_z, dims.has_m));
        }

        let shell = self.read_curve_child(depth)?;
        if num_rings > 1 {
            let num_holes = (num_rings - 1) as usize;
            let mut holes = Vec::with_capacity(num_holes);
            for _ in 0..num_holes {
                holes.push(self.read_curve_child(depth)?);
            }
            return self.factory.create_curve_polygon(shell, holes);
        }

        self.factory.create_curve_polygon_shell(shell)
    }

    fn read_curve_child(&mut self, depth: usize) -> GeosResult<Curve> {
        let g = self.read_geometry(depth)?;
        let got = g.geometry_type();
        Curve::try_from(g)
            .map_err(|_| GeosError::parse(format!("Expected {} but got {got}", Curve::NAME)))
    }

    fn read_multi_point(&mut self, depth: usize) -> GeosResult<MultiPoint> {
        let num_geoms = self.dis.read_unsigned()?;
        self.min_mem_size(GeometryTypeId::MultiPoint, u64::from(num_geoms))?;

        let mut points = Vec::with_capacity(num_geoms as usize);
        for _ in 0..num_geoms {
            let g = self.read_geometry(depth)?;
            match g {
                Geometry::Point(pt) => points.push(pt),
                other => {
                    return Err(GeosError::parse(format!(
                        "Expected {} but got {}",
                        Point::NAME,
                        other.geometry_type()
                    )));
                }
            }
        }

        Ok(self.factory.create_multi_point(points))
    }

    fn read_multi_line_string(&mut self, depth: usize) -> GeosResult<MultiLineString> {
        let num_geoms = self.dis.read_unsigned()?;
        self.min_mem_size(GeometryTypeId::MultiLineString, u64::from(num_geoms))?;

        let mut lines = Vec::with_capacity(num_geoms as usize);
        for _ in 0..num_geoms {
            let g = self.read_geometry(depth)?;
            match g {
                Geometry::LineString(ls) => lines.push(ls),
                Geometry::LinearRing(lr) => lines.push(lr.into_line_string()),
                other => {
                    return Err(GeosError::parse(format!(
                        "Expected {} but got {}",
                        LineString::NAME,
                        other.geometry_type()
                    )));
                }
            }
        }

        Ok(self.factory.create_multi_line_string(lines))
    }

    fn read_multi_polygon(&mut self, depth: usize) -> GeosResult<MultiPolygon> {
        let num_geoms = self.dis.read_unsigned()?;
        self.min_mem_size(GeometryTypeId::MultiPolygon, u64::from(num_geoms))?;

        let mut polys = Vec::with_capacity(num_geoms as usize);
        for _ in 0..num_geoms {
            let g = self.read_geometry(depth)?;
            match g {
                Geometry::Polygon(poly) => polys.push(poly),
                other => {
                    return Err(GeosError::parse(format!(
                        "Expected {} but got {}",
                        Polygon::NAME,
                        other.geometry_type()
                    )));
                }
            }
        }

        Ok(self.factory.create_multi_polygon(polys))
    }

    fn read_multi_curve(&mut self, depth: usize) -> GeosResult<MultiCurve> {
        let num_geoms = self.dis.read_unsigned()?;
        self.min_mem_size(GeometryTypeId::MultiCurve, u64::from(num_geoms))?;

        let mut curves = Vec::with_capacity(num_geoms as usize);
        for _ in 0..num_geoms {
            curves.push(self.read_curve_child(depth)?);
        }

        Ok(self.factory.create_multi_curve(curves))
    }

    fn read_multi_surface(&mut self, depth: usize) -> GeosResult<MultiSurface> {
        let num_geoms = self.dis.read_unsigned()?;
        self.min_mem_size(GeometryTypeId::MultiSurface, u64::from(num_geoms))?;

        let mut surfaces = Vec::with_capacity(num_geoms as usize);
        for _ in 0..num_geoms {
            let g = self.read_geometry(depth)?;
            let got = g.geometry_type();
            let surface = Surface::try_from(g).map_err(|_| {
                GeosError::parse(format!("Expected {} but got {got}", Surface::NAME))
            })?;
            surfaces.push(surface);
        }

        Ok(self.factory.create_multi_surface(surfaces))
    }

    fn read_geometry_collection(&mut self, depth: usize) -> GeosResult<GeometryCollection> {
        let num_geoms = self.dis.read_unsigned()?;
        self.min_mem_size(GeometryTypeId::GeometryCollection, u64::from(num_geoms))?;

        let mut geoms = Vec::with_capacity(num_geoms as usize);
        for _ in 0..num_geoms {
            geoms.push(self.read_geometry(depth)?);
        }

        Ok(self.factory.create_geometry_collection(geoms))
    }

    fn read_coordinate_sequence(
        &mut self,
        size: u32,
        dims: CoordDims,
    ) -> GeosResult<CoordinateSequence> {
        self.min_mem_size(GeometryTypeId::LineString, u64::from(size))?;
        let per_coord = u64::from(dims.input_dimension) * 8;
        if u64::from(size) > (self.dis.size() as u64) / per_coord {
            return Err(GeosError::parse(
                "Input buffer is smaller than requested object size",
            ));
        }

        let size_usize = size as usize;
        let mut seq = CoordinateSequence::with_zm_init(size_usize, dims.has_z, dims.has_m, false);
        let pm = self.factory.precision_model();

        for i in 0..size_usize {
            let x = pm.make_precise(self.dis.read_double()?);
            let y = pm.make_precise(self.dis.read_double()?);
            let z = if dims.has_z {
                self.dis.read_double()?
            } else {
                DOUBLE_NOT_A_NUMBER
            };
            let m = if dims.has_m {
                self.dis.read_double()?
            } else {
                DOUBLE_NOT_A_NUMBER
            };
            seq.set_at(i, CoordinateXYZM::new(x, y, z, m));
        }

        Ok(seq)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::PrecisionModel;
    use crate::io::byte_order::{wkb_quiet_nan, ByteOrderValues};

    fn push_u32(buf: &mut Vec<u8>, v: u32, bo: ByteOrder) {
        buf.extend_from_slice(&ByteOrderValues::put_unsigned_array(v, bo));
    }

    fn push_i32(buf: &mut Vec<u8>, v: i32, bo: ByteOrder) {
        buf.extend_from_slice(&ByteOrderValues::put_int_array(v, bo));
    }

    fn push_f64(buf: &mut Vec<u8>, v: f64, bo: ByteOrder) {
        buf.extend_from_slice(&ByteOrderValues::put_double_array(v, bo));
    }

    #[test]
    fn read_point_ndr_and_xdr_and_hex() {
        let reader = WkbReader::new();
        for bo in [ByteOrder::NDR, ByteOrder::XDR] {
            let mut buf = Vec::new();
            buf.push(bo.as_u8());
            push_u32(&mut buf, wkb_constants::WKB_POINT, bo);
            push_f64(&mut buf, 1.5, bo);
            push_f64(&mut buf, -2.25, bo);

            let g = reader.read(&buf).unwrap();
            let pt = g.as_point().unwrap();
            assert!(!pt.is_empty());
            assert!(!pt.has_z());
            assert!(!pt.has_m());
            assert_eq!(pt.coordinate_dimension(), 2);
            assert_eq!(pt.x().unwrap(), 1.5);
            assert_eq!(pt.y().unwrap(), -2.25);
            assert_eq!(pt.srid(), 0);

            let hex = WkbReader::print_hex(&buf);
            let g_hex = reader.read_hex(&hex).unwrap();
            assert!(g.equals_identical(&g_hex));

            // Lowercase hex also accepted
            let g_hex_lower = reader.read_hex(&hex.to_ascii_lowercase()).unwrap();
            assert!(g.equals_identical(&g_hex_lower));
        }
    }

    #[test]
    fn read_point_iso_and_ewkb_zm_and_srid() {
        let reader = WkbReader::new();

        // EWKB Point ZM with SRID 4326
        let mut ewkb = Vec::new();
        ewkb.push(wkb_constants::WKB_NDR);
        push_u32(
            &mut ewkb,
            wkb_constants::WKB_POINT
                | wkb_constants::EWKB_Z_FLAG
                | wkb_constants::EWKB_M_FLAG
                | wkb_constants::EWKB_SRID_FLAG,
            ByteOrder::NDR,
        );
        push_i32(&mut ewkb, 4326, ByteOrder::NDR);
        push_f64(&mut ewkb, 10.0, ByteOrder::NDR);
        push_f64(&mut ewkb, 20.0, ByteOrder::NDR);
        push_f64(&mut ewkb, 30.0, ByteOrder::NDR);
        push_f64(&mut ewkb, 40.0, ByteOrder::NDR);

        let g = reader.read(&ewkb).unwrap();
        assert_eq!(g.srid(), 4326);
        assert!(g.has_z());
        assert!(g.has_m());
        assert_eq!(g.coordinate_dimension(), 4);
        let c = g.as_point().unwrap().coordinates_ro().get_xyzm(0);
        assert_eq!(c, CoordinateXYZM::new(10.0, 20.0, 30.0, 40.0));

        // ISO Point Z (1001), Point M (2001), Point ZM (3001)
        for (code, exp_z, exp_m) in [
            (
                wkb_constants::WKB_POINT + wkb_constants::ISO_Z_OFFSET,
                true,
                false,
            ),
            (
                wkb_constants::WKB_POINT + wkb_constants::ISO_M_OFFSET,
                false,
                true,
            ),
            (
                wkb_constants::WKB_POINT + wkb_constants::ISO_ZM_OFFSET,
                true,
                true,
            ),
        ] {
            let mut iso = Vec::new();
            iso.push(wkb_constants::WKB_XDR);
            push_u32(&mut iso, code, ByteOrder::XDR);
            push_f64(&mut iso, 1.0, ByteOrder::XDR);
            push_f64(&mut iso, 2.0, ByteOrder::XDR);
            if exp_z {
                push_f64(&mut iso, 3.0, ByteOrder::XDR);
            }
            if exp_m {
                push_f64(&mut iso, 4.0, ByteOrder::XDR);
            }
            let g_iso = reader.read(&iso).unwrap();
            assert_eq!(g_iso.has_z(), exp_z);
            assert_eq!(g_iso.has_m(), exp_m);
        }
    }

    #[test]
    fn read_point_empty_preserves_dimensions() {
        let reader = WkbReader::new();
        for (type_word, has_z, has_m) in [
            (wkb_constants::WKB_POINT, false, false),
            (
                wkb_constants::WKB_POINT | wkb_constants::EWKB_Z_FLAG,
                true,
                false,
            ),
            (
                wkb_constants::WKB_POINT | wkb_constants::EWKB_M_FLAG,
                false,
                true,
            ),
            (
                wkb_constants::WKB_POINT | wkb_constants::EWKB_Z_FLAG | wkb_constants::EWKB_M_FLAG,
                true,
                true,
            ),
        ] {
            let mut buf = Vec::new();
            buf.push(wkb_constants::WKB_NDR);
            push_u32(&mut buf, type_word, ByteOrder::NDR);
            push_f64(&mut buf, wkb_quiet_nan(), ByteOrder::NDR);
            push_f64(&mut buf, wkb_quiet_nan(), ByteOrder::NDR);
            if has_z {
                push_f64(&mut buf, wkb_quiet_nan(), ByteOrder::NDR);
            }
            if has_m {
                push_f64(&mut buf, wkb_quiet_nan(), ByteOrder::NDR);
            }
            let g = reader.read(&buf).unwrap();
            assert!(g.is_empty());
            assert_eq!(g.geometry_type_id(), GeometryTypeId::Point);
            assert_eq!(g.has_z(), has_z);
            assert_eq!(g.has_m(), has_m);
        }
    }

    #[test]
    fn fix_structure_closes_unclosed_polygon_ring() {
        let mut buf = Vec::new();
        buf.push(wkb_constants::WKB_NDR);
        push_u32(&mut buf, wkb_constants::WKB_POLYGON, ByteOrder::NDR);
        push_u32(&mut buf, 1, ByteOrder::NDR); // 1 ring
        push_u32(&mut buf, 3, ByteOrder::NDR); // 3 vertices (unclosed)
        for (x, y) in [(0.0, 0.0), (4.0, 0.0), (4.0, 4.0)] {
            push_f64(&mut buf, x, ByteOrder::NDR);
            push_f64(&mut buf, y, ByteOrder::NDR);
        }

        let strict = WkbReader::new();
        assert!(strict.read(&buf).is_err());

        let mut fixer = WkbReader::new();
        fixer.set_fix_structure(true);
        let poly = fixer.read(&buf).unwrap();
        assert_eq!(poly.geometry_type_id(), GeometryTypeId::Polygon);
        assert_eq!(poly.as_polygon().unwrap().exterior_ring().num_points(), 4);
        assert!(poly.as_polygon().unwrap().exterior_ring().is_closed());
    }

    #[test]
    fn precision_model_rounds_xy_only() {
        let factory = GeometryFactory::with_precision_model(PrecisionModel::fixed(10.0));
        let reader = WkbReader::with_factory(factory);
        let mut buf = Vec::new();
        buf.push(wkb_constants::WKB_NDR);
        push_u32(
            &mut buf,
            wkb_constants::WKB_POINT | wkb_constants::EWKB_Z_FLAG,
            ByteOrder::NDR,
        );
        push_f64(&mut buf, 1.234, ByteOrder::NDR);
        push_f64(&mut buf, 5.678, ByteOrder::NDR);
        push_f64(&mut buf, 9.8765, ByteOrder::NDR);

        let g = reader.read(&buf).unwrap();
        let c = g.as_point().unwrap().coordinates_ro().get_xyzm(0);
        assert!((c.x - 1.2).abs() < 1e-12);
        assert!((c.y - 5.7).abs() < 1e-12);
        assert_eq!(c.z, 9.8765);
    }

    #[test]
    fn oom_bomb_counts_rejected_without_allocating() {
        let reader = WkbReader::new();
        for geom_type in [
            wkb_constants::WKB_LINE_STRING,
            wkb_constants::WKB_POLYGON,
            wkb_constants::WKB_MULTI_POINT,
            wkb_constants::WKB_MULTI_LINE_STRING,
            wkb_constants::WKB_MULTI_POLYGON,
            wkb_constants::WKB_GEOMETRY_COLLECTION,
            wkb_constants::WKB_CIRCULAR_STRING,
            wkb_constants::WKB_COMPOUND_CURVE,
            wkb_constants::WKB_CURVE_POLYGON,
            wkb_constants::WKB_MULTI_CURVE,
            wkb_constants::WKB_MULTI_SURFACE,
        ] {
            let mut buf = Vec::new();
            buf.push(wkb_constants::WKB_NDR);
            push_u32(&mut buf, geom_type, ByteOrder::NDR);
            push_u32(&mut buf, 0xFFFF_FFFF, ByteOrder::NDR);
            let err = reader.read(&buf).unwrap_err();
            assert!(matches!(err, GeosError::Parse(_)));
        }
    }

    #[test]
    fn nesting_depth_limit_100_allowed_101_rejected() {
        let reader = WkbReader::new();
        let build_nested = |levels: usize| -> Vec<u8> {
            let mut buf = Vec::with_capacity(levels * 9);
            for i in 0..levels {
                buf.push(wkb_constants::WKB_NDR);
                push_u32(
                    &mut buf,
                    wkb_constants::WKB_GEOMETRY_COLLECTION,
                    ByteOrder::NDR,
                );
                let count = if i + 1 < levels { 1 } else { 0 };
                push_u32(&mut buf, count, ByteOrder::NDR);
            }
            buf
        };

        // 100 levels (depths 0..=99) succeeds
        let ok_buf = build_nested(MAX_PARSE_DEPTH);
        let g = reader.read(&ok_buf).unwrap();
        assert_eq!(g.geometry_type_id(), GeometryTypeId::GeometryCollection);

        // 101 levels (hits depth == 100) fails cleanly
        let bad_buf = build_nested(MAX_PARSE_DEPTH + 1);
        let err = reader.read(&bad_buf).unwrap_err();
        assert!(matches!(err, GeosError::Parse(_)));
    }

    #[test]
    fn malformed_inputs_return_parse_error() {
        let reader = WkbReader::new();

        // Empty input
        assert!(reader.read(&[]).is_err());
        assert!(reader.read_hex("").is_err());

        // Odd hex length
        assert!(reader.read_hex("010").is_err());

        // Invalid hex char
        assert!(reader.read_hex("01GG").is_err());

        // Unknown WKB type
        let mut unknown = Vec::new();
        unknown.push(wkb_constants::WKB_NDR);
        push_u32(&mut unknown, 99, ByteOrder::NDR);
        assert!(reader.read(&unknown).is_err());

        // Mismatched child type in MultiPoint (Polygon inside MultiPoint)
        let mut bad_mp = Vec::new();
        bad_mp.push(wkb_constants::WKB_NDR);
        push_u32(&mut bad_mp, wkb_constants::WKB_MULTI_POINT, ByteOrder::NDR);
        push_u32(&mut bad_mp, 1, ByteOrder::NDR);
        // Empty polygon child (padded so minMemSize passes)
        bad_mp.push(wkb_constants::WKB_NDR);
        push_u32(&mut bad_mp, wkb_constants::WKB_POLYGON, ByteOrder::NDR);
        push_u32(&mut bad_mp, 0, ByteOrder::NDR);
        bad_mp.extend_from_slice(&[0u8; 16]);
        let err = reader.read(&bad_mp).unwrap_err();
        assert!(err.to_string().contains("Expected Point but got Polygon"));
    }

    #[test]
    fn read_stream_and_print_hex_stream() {
        let mut buf = Vec::new();
        buf.push(wkb_constants::WKB_NDR);
        push_u32(&mut buf, wkb_constants::WKB_POINT, ByteOrder::NDR);
        push_f64(&mut buf, 3.0, ByteOrder::NDR);
        push_f64(&mut buf, 4.0, ByteOrder::NDR);

        let reader = WkbReader::new();
        let mut cursor = std::io::Cursor::new(&buf);
        let g = reader.read_stream(&mut cursor).unwrap();
        assert_eq!(g.as_point().unwrap().x().unwrap(), 3.0);
        assert_eq!(g.as_point().unwrap().y().unwrap(), 4.0);

        let mut hex_out = Vec::new();
        let mut in_cursor = std::io::Cursor::new(&buf);
        WkbReader::print_hex_stream(&mut in_cursor, &mut hex_out).unwrap();
        let mut hex_cursor = std::io::Cursor::new(&hex_out);
        let g2 = reader.read_hex_stream(&mut hex_cursor).unwrap();
        assert!(g.equals_identical(&g2));
    }

    #[test]
    fn mixed_byte_orders_in_nested_collection() {
        let reader = WkbReader::new();
        // Outer MultiPoint in XDR, child 0 in NDR, child 1 in XDR
        let mut buf = Vec::new();
        buf.push(wkb_constants::WKB_XDR);
        push_u32(&mut buf, wkb_constants::WKB_MULTI_POINT, ByteOrder::XDR);
        push_u32(&mut buf, 2, ByteOrder::XDR);

        // Child 0: NDR Point(1.0, 2.0)
        buf.push(wkb_constants::WKB_NDR);
        push_u32(&mut buf, wkb_constants::WKB_POINT, ByteOrder::NDR);
        push_f64(&mut buf, 1.0, ByteOrder::NDR);
        push_f64(&mut buf, 2.0, ByteOrder::NDR);

        // Child 1: XDR Point(3.0, 4.0)
        buf.push(wkb_constants::WKB_XDR);
        push_u32(&mut buf, wkb_constants::WKB_POINT, ByteOrder::XDR);
        push_f64(&mut buf, 3.0, ByteOrder::XDR);
        push_f64(&mut buf, 4.0, ByteOrder::XDR);

        let g = reader.read(&buf).unwrap();
        let mp = g.as_multi_point().unwrap();
        assert_eq!(mp.num_geometries(), 2);
        assert_eq!(mp.geometry_n(0).unwrap().x().unwrap(), 1.0);
        assert_eq!(mp.geometry_n(0).unwrap().y().unwrap(), 2.0);
        assert_eq!(mp.geometry_n(1).unwrap().x().unwrap(), 3.0);
        assert_eq!(mp.geometry_n(1).unwrap().y().unwrap(), 4.0);
    }

    #[test]
    fn mismatched_child_types_for_curved_and_multi_containers() {
        let reader = WkbReader::new();

        // Build a valid empty Polygon payload (9 bytes) + padding so min_mem_size passes
        let make_child_geom = |wkb_type: u32| -> Vec<u8> {
            let mut c = Vec::new();
            c.push(wkb_constants::WKB_NDR);
            push_u32(&mut c, wkb_type, ByteOrder::NDR);
            if wkb_type == wkb_constants::WKB_POINT {
                push_f64(&mut c, 0.0, ByteOrder::NDR);
                push_f64(&mut c, 0.0, ByteOrder::NDR);
            } else {
                push_u32(&mut c, 0, ByteOrder::NDR);
            }
            c
        };

        let cases = [
            (
                wkb_constants::WKB_MULTI_LINE_STRING,
                wkb_constants::WKB_POINT,
                "Expected LineString but got Point",
            ),
            (
                wkb_constants::WKB_MULTI_POLYGON,
                wkb_constants::WKB_POINT,
                "Expected Polygon but got Point",
            ),
            (
                wkb_constants::WKB_COMPOUND_CURVE,
                wkb_constants::WKB_POINT,
                "Expected SimpleCurve but got Point",
            ),
            (
                wkb_constants::WKB_CURVE_POLYGON,
                wkb_constants::WKB_POINT,
                "Expected Curve but got Point",
            ),
            (
                wkb_constants::WKB_MULTI_CURVE,
                wkb_constants::WKB_POINT,
                "Expected Curve but got Point",
            ),
            (
                wkb_constants::WKB_MULTI_SURFACE,
                wkb_constants::WKB_LINE_STRING,
                "Expected Surface but got LineString",
            ),
        ];

        for (container, child, expected_msg) in cases {
            let mut buf = Vec::new();
            buf.push(wkb_constants::WKB_NDR);
            push_u32(&mut buf, container, ByteOrder::NDR);
            push_u32(&mut buf, 1, ByteOrder::NDR);
            buf.extend_from_slice(&make_child_geom(child));
            // Pad tail so min_mem_size doesn't short-circuit before type check
            buf.extend_from_slice(&[0u8; 32]);
            let err = reader.read(&buf).unwrap_err();
            assert!(
                err.to_string().contains(expected_msg),
                "expected '{expected_msg}', got '{err}'"
            );
        }
    }

    #[test]
    fn truncated_buffers_never_panic() {
        let reader = WkbReader::new();
        // Valid 2D Point = 21 bytes; every prefix 0..21 must return Err cleanly
        let mut buf = Vec::new();
        buf.push(wkb_constants::WKB_NDR);
        push_u32(&mut buf, wkb_constants::WKB_POINT, ByteOrder::NDR);
        push_f64(&mut buf, 1.0, ByteOrder::NDR);
        push_f64(&mut buf, 2.0, ByteOrder::NDR);
        for len in 0..buf.len() {
            assert!(reader.read(&buf[..len]).is_err());
        }
    }
}
