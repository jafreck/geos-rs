//! Byte-order encoding/decoding, binary input stream, and WKB constants.
//!
//! Ports `include/geos/io/ByteOrderValues.h`, `src/io/ByteOrderValues.cpp`,
//! `include/geos/io/ByteOrderDataInStream.h`, `include/geos/io/WKBConstants.h`,
//! and `include/geos/util/Machine.h`.

use crate::core::{GeosError, GeosResult};

/// Canonical IEEE-754 quiet NaN bit pattern used for WKB `POINT EMPTY` ordinates.
pub const WKB_QUIET_NAN_BITS: u64 = 0x7ff8_0000_0000_0000;

/// Returns the canonical quiet NaN `f64` with bit pattern `0x7ff8000000000000`.
#[inline]
pub fn wkb_quiet_nan() -> f64 {
    f64::from_bits(WKB_QUIET_NAN_BITS)
}

/// Byte ordering used by WKB streams (`0` = Big Endian / XDR, `1` = Little Endian / NDR).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum ByteOrder {
    /// Big-endian (network / XDR byte order, `0`).
    BigEndian = 0,
    /// Little-endian (NDR byte order, `1`).
    LittleEndian = 1,
}

impl ByteOrder {
    /// Alias for [`ByteOrder::BigEndian`] (`WKBConstants::wkbXDR = 0`).
    pub const XDR: Self = Self::BigEndian;

    /// Alias for [`ByteOrder::LittleEndian`] (`WKBConstants::wkbNDR = 1`).
    pub const NDR: Self = Self::LittleEndian;

    /// Returns the host machine's native byte order, mirroring `getMachineByteOrder()`.
    #[inline]
    pub const fn machine() -> Self {
        #[cfg(target_endian = "big")]
        {
            Self::BigEndian
        }
        #[cfg(target_endian = "little")]
        {
            Self::LittleEndian
        }
    }

    /// Parses a WKB byte-order indicator byte (`0` = XDR/BigEndian, `1` = NDR/LittleEndian).
    #[inline]
    pub fn from_u8(value: u8) -> GeosResult<Self> {
        match value {
            0 => Ok(Self::BigEndian),
            1 => Ok(Self::LittleEndian),
            other => Err(GeosError::parse(format!("Unknown WKB byte order: {other}"))),
        }
    }

    /// Parses a C-API integer byte order (`0` = BigEndian, `1` = LittleEndian).
    #[inline]
    pub fn from_i32(value: i32) -> GeosResult<Self> {
        match value {
            0 => Ok(Self::BigEndian),
            1 => Ok(Self::LittleEndian),
            other => Err(GeosError::illegal_argument(format!(
                "Invalid byte order: {other}"
            ))),
        }
    }

    /// Returns the WKB wire byte (`0` for XDR, `1` for NDR).
    #[inline]
    pub const fn as_u8(self) -> u8 {
        self as u8
    }
}

impl Default for ByteOrder {
    #[inline]
    fn default() -> Self {
        Self::machine()
    }
}

/// Numeric WKB constants matching `geos::io::WKBConstants` and EWKB/ISO flags.
pub mod wkb_constants {
    /// Big-endian (XDR) byte order marker (`0`).
    pub const WKB_XDR: u8 = 0;
    /// Little-endian (NDR) byte order marker (`1`).
    pub const WKB_NDR: u8 = 1;

    /// WKB base geometry type codes (`1..=12`).
    pub const WKB_POINT: u32 = 1;
    pub const WKB_LINE_STRING: u32 = 2;
    pub const WKB_POLYGON: u32 = 3;
    pub const WKB_MULTI_POINT: u32 = 4;
    pub const WKB_MULTI_LINE_STRING: u32 = 5;
    pub const WKB_MULTI_POLYGON: u32 = 6;
    pub const WKB_GEOMETRY_COLLECTION: u32 = 7;
    pub const WKB_CIRCULAR_STRING: u32 = 8;
    pub const WKB_COMPOUND_CURVE: u32 = 9;
    pub const WKB_CURVE_POLYGON: u32 = 10;
    pub const WKB_MULTI_CURVE: u32 = 11;
    pub const WKB_MULTI_SURFACE: u32 = 12;

    /// WKB flavour codes (`WKBConstants::wkbFlavour`).
    pub const WKB_EXTENDED: i32 = 1;
    pub const WKB_ISO: i32 = 2;

    /// EWKB Z ordinate bit flag.
    pub const EWKB_Z_FLAG: u32 = 0x8000_0000;
    /// EWKB M ordinate bit flag.
    pub const EWKB_M_FLAG: u32 = 0x4000_0000;
    /// EWKB SRID presence bit flag.
    pub const EWKB_SRID_FLAG: u32 = 0x2000_0000;

    /// ISO SQL/MM Z type offset (`+1000`).
    pub const ISO_Z_OFFSET: u32 = 1000;
    /// ISO SQL/MM M type offset (`+2000`).
    pub const ISO_M_OFFSET: u32 = 2000;
    /// ISO SQL/MM ZM type offset (`+3000`).
    pub const ISO_ZM_OFFSET: u32 = 3000;
}

/// Typed WKB base geometry type codes (`WKBConstants::wkbType`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(u32)]
pub enum WkbType {
    Point = wkb_constants::WKB_POINT,
    LineString = wkb_constants::WKB_LINE_STRING,
    Polygon = wkb_constants::WKB_POLYGON,
    MultiPoint = wkb_constants::WKB_MULTI_POINT,
    MultiLineString = wkb_constants::WKB_MULTI_LINE_STRING,
    MultiPolygon = wkb_constants::WKB_MULTI_POLYGON,
    GeometryCollection = wkb_constants::WKB_GEOMETRY_COLLECTION,
    CircularString = wkb_constants::WKB_CIRCULAR_STRING,
    CompoundCurve = wkb_constants::WKB_COMPOUND_CURVE,
    CurvePolygon = wkb_constants::WKB_CURVE_POLYGON,
    MultiCurve = wkb_constants::WKB_MULTI_CURVE,
    MultiSurface = wkb_constants::WKB_MULTI_SURFACE,
}

impl WkbType {
    /// Converts a base WKB geometry type code (`1..=12`) into a [`WkbType`].
    #[inline]
    pub fn from_u32(code: u32) -> GeosResult<Self> {
        match code {
            wkb_constants::WKB_POINT => Ok(Self::Point),
            wkb_constants::WKB_LINE_STRING => Ok(Self::LineString),
            wkb_constants::WKB_POLYGON => Ok(Self::Polygon),
            wkb_constants::WKB_MULTI_POINT => Ok(Self::MultiPoint),
            wkb_constants::WKB_MULTI_LINE_STRING => Ok(Self::MultiLineString),
            wkb_constants::WKB_MULTI_POLYGON => Ok(Self::MultiPolygon),
            wkb_constants::WKB_GEOMETRY_COLLECTION => Ok(Self::GeometryCollection),
            wkb_constants::WKB_CIRCULAR_STRING => Ok(Self::CircularString),
            wkb_constants::WKB_COMPOUND_CURVE => Ok(Self::CompoundCurve),
            wkb_constants::WKB_CURVE_POLYGON => Ok(Self::CurvePolygon),
            wkb_constants::WKB_MULTI_CURVE => Ok(Self::MultiCurve),
            wkb_constants::WKB_MULTI_SURFACE => Ok(Self::MultiSurface),
            other => Err(GeosError::parse(format!("Unknown WKB type {other}"))),
        }
    }

    /// Returns the numeric WKB type code (`1..=12`).
    #[inline]
    pub const fn as_u32(self) -> u32 {
        self as u32
    }
}

/// WKB output flavour (`WKBConstants::wkbFlavour`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(i32)]
pub enum WkbFlavor {
    /// PostGIS Extended WKB (`1`, default in GEOS).
    #[default]
    Extended = wkb_constants::WKB_EXTENDED,
    /// ISO SQL/MM WKB (`2`).
    Iso = wkb_constants::WKB_ISO,
}

impl WkbFlavor {
    /// Parses a numeric flavour code (`1` = Extended, `2` = Iso).
    #[inline]
    pub fn from_i32(value: i32) -> GeosResult<Self> {
        match value {
            wkb_constants::WKB_EXTENDED => Ok(Self::Extended),
            wkb_constants::WKB_ISO => Ok(Self::Iso),
            _ => Err(GeosError::illegal_argument("Invalid WKB output flavour")),
        }
    }

    /// Returns the numeric flavour code (`1` or `2`).
    #[inline]
    pub const fn as_i32(self) -> i32 {
        self as i32
    }
}

/// Safe byte-order conversion helpers mirroring `geos::io::ByteOrderValues`.
pub struct ByteOrderValues;

impl ByteOrderValues {
    /// Reads a signed 32-bit integer from a 4-byte array.
    #[inline]
    pub const fn get_int_array(buf: [u8; 4], byte_order: ByteOrder) -> i32 {
        match byte_order {
            ByteOrder::BigEndian => i32::from_be_bytes(buf),
            ByteOrder::LittleEndian => i32::from_le_bytes(buf),
        }
    }

    /// Encodes a signed 32-bit integer into a 4-byte array.
    #[inline]
    pub const fn put_int_array(value: i32, byte_order: ByteOrder) -> [u8; 4] {
        match byte_order {
            ByteOrder::BigEndian => value.to_be_bytes(),
            ByteOrder::LittleEndian => value.to_le_bytes(),
        }
    }

    /// Reads a signed 32-bit integer from the first 4 bytes of `buf`.
    #[inline]
    pub fn get_int(buf: &[u8], byte_order: ByteOrder) -> GeosResult<i32> {
        let arr: [u8; 4] = buf
            .get(..4)
            .and_then(|s| s.try_into().ok())
            .ok_or_else(|| GeosError::parse("Buffer too small for 32-bit integer"))?;
        Ok(Self::get_int_array(arr, byte_order))
    }

    /// Writes a signed 32-bit integer into the first 4 bytes of `buf`.
    #[inline]
    pub fn put_int(value: i32, buf: &mut [u8], byte_order: ByteOrder) -> GeosResult<()> {
        let dst = buf
            .get_mut(..4)
            .ok_or_else(|| GeosError::illegal_argument("Buffer too small for 32-bit integer"))?;
        dst.copy_from_slice(&Self::put_int_array(value, byte_order));
        Ok(())
    }

    /// Reads an unsigned 32-bit integer from a 4-byte array.
    #[inline]
    pub const fn get_unsigned_array(buf: [u8; 4], byte_order: ByteOrder) -> u32 {
        match byte_order {
            ByteOrder::BigEndian => u32::from_be_bytes(buf),
            ByteOrder::LittleEndian => u32::from_le_bytes(buf),
        }
    }

    /// Encodes an unsigned 32-bit integer into a 4-byte array.
    #[inline]
    pub const fn put_unsigned_array(value: u32, byte_order: ByteOrder) -> [u8; 4] {
        match byte_order {
            ByteOrder::BigEndian => value.to_be_bytes(),
            ByteOrder::LittleEndian => value.to_le_bytes(),
        }
    }

    /// Reads an unsigned 32-bit integer from the first 4 bytes of `buf`.
    #[inline]
    pub fn get_unsigned(buf: &[u8], byte_order: ByteOrder) -> GeosResult<u32> {
        let arr: [u8; 4] = buf
            .get(..4)
            .and_then(|s| s.try_into().ok())
            .ok_or_else(|| GeosError::parse("Buffer too small for unsigned 32-bit integer"))?;
        Ok(Self::get_unsigned_array(arr, byte_order))
    }

    /// Writes an unsigned 32-bit integer into the first 4 bytes of `buf`.
    #[inline]
    pub fn put_unsigned(value: u32, buf: &mut [u8], byte_order: ByteOrder) -> GeosResult<()> {
        let dst = buf.get_mut(..4).ok_or_else(|| {
            GeosError::illegal_argument("Buffer too small for unsigned 32-bit integer")
        })?;
        dst.copy_from_slice(&Self::put_unsigned_array(value, byte_order));
        Ok(())
    }

    /// Reads a signed 64-bit integer from an 8-byte array.
    #[inline]
    pub const fn get_long_array(buf: [u8; 8], byte_order: ByteOrder) -> i64 {
        match byte_order {
            ByteOrder::BigEndian => i64::from_be_bytes(buf),
            ByteOrder::LittleEndian => i64::from_le_bytes(buf),
        }
    }

    /// Encodes a signed 64-bit integer into an 8-byte array.
    #[inline]
    pub const fn put_long_array(value: i64, byte_order: ByteOrder) -> [u8; 8] {
        match byte_order {
            ByteOrder::BigEndian => value.to_be_bytes(),
            ByteOrder::LittleEndian => value.to_le_bytes(),
        }
    }

    /// Reads a signed 64-bit integer from the first 8 bytes of `buf`.
    #[inline]
    pub fn get_long(buf: &[u8], byte_order: ByteOrder) -> GeosResult<i64> {
        let arr: [u8; 8] = buf
            .get(..8)
            .and_then(|s| s.try_into().ok())
            .ok_or_else(|| GeosError::parse("Buffer too small for 64-bit integer"))?;
        Ok(Self::get_long_array(arr, byte_order))
    }

    /// Writes a signed 64-bit integer into the first 8 bytes of `buf`.
    #[inline]
    pub fn put_long(value: i64, buf: &mut [u8], byte_order: ByteOrder) -> GeosResult<()> {
        let dst = buf
            .get_mut(..8)
            .ok_or_else(|| GeosError::illegal_argument("Buffer too small for 64-bit integer"))?;
        dst.copy_from_slice(&Self::put_long_array(value, byte_order));
        Ok(())
    }

    /// Reads an IEEE-754 `f64` from an 8-byte array.
    #[inline]
    pub fn get_double_array(buf: [u8; 8], byte_order: ByteOrder) -> f64 {
        let bits = match byte_order {
            ByteOrder::BigEndian => u64::from_be_bytes(buf),
            ByteOrder::LittleEndian => u64::from_le_bytes(buf),
        };
        f64::from_bits(bits)
    }

    /// Encodes an IEEE-754 `f64` into an 8-byte array.
    #[inline]
    pub fn put_double_array(value: f64, byte_order: ByteOrder) -> [u8; 8] {
        let bits = value.to_bits();
        match byte_order {
            ByteOrder::BigEndian => bits.to_be_bytes(),
            ByteOrder::LittleEndian => bits.to_le_bytes(),
        }
    }

    /// Reads an IEEE-754 `f64` from the first 8 bytes of `buf`.
    #[inline]
    pub fn get_double(buf: &[u8], byte_order: ByteOrder) -> GeosResult<f64> {
        let arr: [u8; 8] = buf
            .get(..8)
            .and_then(|s| s.try_into().ok())
            .ok_or_else(|| GeosError::parse("Buffer too small for 64-bit float"))?;
        Ok(Self::get_double_array(arr, byte_order))
    }

    /// Writes an IEEE-754 `f64` into the first 8 bytes of `buf`.
    #[inline]
    pub fn put_double(value: f64, buf: &mut [u8], byte_order: ByteOrder) -> GeosResult<()> {
        let dst = buf
            .get_mut(..8)
            .ok_or_else(|| GeosError::illegal_argument("Buffer too small for 64-bit float"))?;
        dst.copy_from_slice(&Self::put_double_array(value, byte_order));
        Ok(())
    }
}

/// Bounds-checked binary input stream supporting configurable byte order.
///
/// Mirrors `geos::io::ByteOrderDataInStream`. Returns [`GeosError::Parse`] on unexpected EOF.
#[derive(Debug, Clone)]
pub struct ByteOrderDataInStream<'a> {
    byte_order: ByteOrder,
    buf: &'a [u8],
}

impl<'a> ByteOrderDataInStream<'a> {
    const EOF_MSG: &'static str = "Unexpected EOF parsing WKB";

    /// Creates a stream over `buf` initialized to the host machine's native byte order.
    #[inline]
    pub const fn new(buf: &'a [u8]) -> Self {
        Self {
            byte_order: ByteOrder::machine(),
            buf,
        }
    }

    /// Creates a stream over `buf` with an explicit initial [`ByteOrder`].
    #[inline]
    pub const fn with_order(buf: &'a [u8], byte_order: ByteOrder) -> Self {
        Self { byte_order, buf }
    }

    /// Sets the active byte order for subsequent multi-byte reads.
    #[inline]
    pub fn set_order(&mut self, order: ByteOrder) {
        self.byte_order = order;
    }

    /// Returns the active byte order.
    #[inline]
    pub const fn order(&self) -> ByteOrder {
        self.byte_order
    }

    /// Reads a single unsigned byte.
    #[inline]
    pub fn read_byte(&mut self) -> GeosResult<u8> {
        let (&b, rest) = self
            .buf
            .split_first()
            .ok_or_else(|| GeosError::parse(Self::EOF_MSG))?;
        self.buf = rest;
        Ok(b)
    }

    /// Reads a signed 32-bit integer in the active byte order.
    #[inline]
    pub fn read_int(&mut self) -> GeosResult<i32> {
        if self.buf.len() < 4 {
            return Err(GeosError::parse(Self::EOF_MSG));
        }
        let (head, rest) = self.buf.split_at(4);
        self.buf = rest;
        let arr: [u8; 4] = [head[0], head[1], head[2], head[3]];
        Ok(ByteOrderValues::get_int_array(arr, self.byte_order))
    }

    /// Reads an unsigned 32-bit integer in the active byte order.
    #[inline]
    pub fn read_unsigned(&mut self) -> GeosResult<u32> {
        if self.buf.len() < 4 {
            return Err(GeosError::parse(Self::EOF_MSG));
        }
        let (head, rest) = self.buf.split_at(4);
        self.buf = rest;
        let arr: [u8; 4] = [head[0], head[1], head[2], head[3]];
        Ok(ByteOrderValues::get_unsigned_array(arr, self.byte_order))
    }

    /// Reads a signed 64-bit integer in the active byte order.
    #[inline]
    pub fn read_long(&mut self) -> GeosResult<i64> {
        if self.buf.len() < 8 {
            return Err(GeosError::parse(Self::EOF_MSG));
        }
        let (head, rest) = self.buf.split_at(8);
        self.buf = rest;
        let arr: [u8; 8] = [
            head[0], head[1], head[2], head[3], head[4], head[5], head[6], head[7],
        ];
        Ok(ByteOrderValues::get_long_array(arr, self.byte_order))
    }

    /// Reads an IEEE-754 `f64` in the active byte order.
    #[inline]
    pub fn read_double(&mut self) -> GeosResult<f64> {
        if self.buf.len() < 8 {
            return Err(GeosError::parse(Self::EOF_MSG));
        }
        let (head, rest) = self.buf.split_at(8);
        self.buf = rest;
        let arr: [u8; 8] = [
            head[0], head[1], head[2], head[3], head[4], head[5], head[6], head[7],
        ];
        Ok(ByteOrderValues::get_double_array(arr, self.byte_order))
    }

    /// Returns the number of unread bytes remaining in the stream.
    #[inline]
    pub const fn size(&self) -> usize {
        self.buf.len()
    }

    /// Returns `true` if no unread bytes remain.
    #[inline]
    pub const fn is_empty(&self) -> bool {
        self.buf.is_empty()
    }

    /// Returns the unread byte slice.
    #[inline]
    pub const fn remaining(&self) -> &'a [u8] {
        self.buf
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn byte_order_values_roundtrip_both_endiannesses() {
        for order in [ByteOrder::BigEndian, ByteOrder::LittleEndian] {
            let mut b4 = [0u8; 4];
            for v in [0i32, 1, -1, 0x1234_5678, i32::MIN, i32::MAX] {
                ByteOrderValues::put_int(v, &mut b4, order).unwrap();
                assert_eq!(ByteOrderValues::get_int(&b4, order).unwrap(), v);
            }

            for v in [0u32, 1, 0x8000_0001, u32::MAX] {
                ByteOrderValues::put_unsigned(v, &mut b4, order).unwrap();
                assert_eq!(ByteOrderValues::get_unsigned(&b4, order).unwrap(), v);
            }

            let mut b8 = [0u8; 8];
            for v in [0i64, -1, 0x0123_4567_89ab_cdef, i64::MIN, i64::MAX] {
                ByteOrderValues::put_long(v, &mut b8, order).unwrap();
                assert_eq!(ByteOrderValues::get_long(&b8, order).unwrap(), v);
            }

            for v in [
                0.0f64,
                -0.0,
                1.5,
                -12345.6789,
                f64::INFINITY,
                f64::NEG_INFINITY,
            ] {
                ByteOrderValues::put_double(v, &mut b8, order).unwrap();
                let out = ByteOrderValues::get_double(&b8, order).unwrap();
                assert_eq!(out.to_bits(), v.to_bits());
            }

            // Quiet NaN bit preservation
            let qnan = wkb_quiet_nan();
            ByteOrderValues::put_double(qnan, &mut b8, order).unwrap();
            let out_nan = ByteOrderValues::get_double(&b8, order).unwrap();
            assert_eq!(out_nan.to_bits(), WKB_QUIET_NAN_BITS);
        }
    }

    #[test]
    fn byte_order_wire_representation_matches_xdr_and_ndr() {
        assert_eq!(
            ByteOrderValues::put_unsigned_array(0x0102_0304, ByteOrder::XDR),
            [0x01, 0x02, 0x03, 0x04]
        );
        assert_eq!(
            ByteOrderValues::put_unsigned_array(0x0102_0304, ByteOrder::NDR),
            [0x04, 0x03, 0x02, 0x01]
        );
        assert_eq!(
            ByteOrderValues::put_double_array(wkb_quiet_nan(), ByteOrder::XDR),
            [0x7f, 0xf8, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00]
        );
        assert_eq!(
            ByteOrderValues::put_double_array(wkb_quiet_nan(), ByteOrder::NDR),
            [0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0xf8, 0x7f]
        );
    }

    #[test]
    fn byte_order_values_reject_short_buffers() {
        let mut short = [0u8; 3];
        assert!(ByteOrderValues::get_int(&short, ByteOrder::NDR).is_err());
        assert!(ByteOrderValues::put_int(1, &mut short, ByteOrder::NDR).is_err());
        assert!(ByteOrderValues::get_unsigned(&short, ByteOrder::XDR).is_err());
        assert!(ByteOrderValues::put_unsigned(1, &mut short, ByteOrder::XDR).is_err());

        let mut short8 = [0u8; 7];
        assert!(ByteOrderValues::get_long(&short8, ByteOrder::NDR).is_err());
        assert!(ByteOrderValues::put_long(1, &mut short8, ByteOrder::NDR).is_err());
        assert!(ByteOrderValues::get_double(&short8, ByteOrder::XDR).is_err());
        assert!(ByteOrderValues::put_double(1.0, &mut short8, ByteOrder::XDR).is_err());
    }

    #[test]
    fn data_in_stream_reads_and_reports_eof() {
        let mut buf = Vec::new();
        buf.push(wkb_constants::WKB_NDR);
        buf.extend_from_slice(&ByteOrderValues::put_unsigned_array(
            wkb_constants::WKB_POINT,
            ByteOrder::NDR,
        ));
        buf.extend_from_slice(&ByteOrderValues::put_int_array(-42, ByteOrder::NDR));
        buf.extend_from_slice(&ByteOrderValues::put_long_array(
            0x1122_3344_5566_7788,
            ByteOrder::NDR,
        ));
        buf.extend_from_slice(&ByteOrderValues::put_double_array(3.25, ByteOrder::NDR));

        let mut stream = ByteOrderDataInStream::new(&buf);
        assert_eq!(stream.size(), 25);
        let bo = ByteOrder::from_u8(stream.read_byte().unwrap()).unwrap();
        assert_eq!(bo, ByteOrder::NDR);
        stream.set_order(bo);
        assert_eq!(stream.order(), ByteOrder::NDR);

        assert_eq!(
            WkbType::from_u32(stream.read_unsigned().unwrap()).unwrap(),
            WkbType::Point
        );
        assert_eq!(stream.read_int().unwrap(), -42);
        assert_eq!(stream.read_long().unwrap(), 0x1122_3344_5566_7788);
        assert_eq!(stream.read_double().unwrap(), 3.25);
        assert!(stream.is_empty());

        // Further reads return clean Parse error
        assert!(stream.read_byte().is_err());
        assert!(stream.read_int().is_err());
        assert!(stream.read_unsigned().is_err());
        assert!(stream.read_long().is_err());
        assert!(stream.read_double().is_err());
    }

    #[test]
    fn wkb_constants_and_enums() {
        assert_eq!(ByteOrder::from_u8(0).unwrap(), ByteOrder::BigEndian);
        assert_eq!(ByteOrder::from_u8(1).unwrap(), ByteOrder::LittleEndian);
        assert!(ByteOrder::from_u8(2).is_err());
        assert_eq!(ByteOrder::from_i32(0).unwrap(), ByteOrder::XDR);
        assert_eq!(ByteOrder::from_i32(1).unwrap(), ByteOrder::NDR);
        assert!(ByteOrder::from_i32(-1).is_err());

        for code in 1..=12 {
            let t = WkbType::from_u32(code).unwrap();
            assert_eq!(t.as_u32(), code);
        }
        assert!(WkbType::from_u32(0).is_err());
        assert!(WkbType::from_u32(13).is_err());

        assert_eq!(WkbFlavor::from_i32(1).unwrap(), WkbFlavor::Extended);
        assert_eq!(WkbFlavor::from_i32(2).unwrap(), WkbFlavor::Iso);
        assert!(WkbFlavor::from_i32(3).is_err());
    }
}
