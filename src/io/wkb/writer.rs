//! Well-Known Binary (WKB / HEXWKB) writer matching GEOS 3.15.1
//! (`include/geos/io/WKBWriter.h` and `src/io/WKBWriter.cpp`).

use std::io::Write;

use crate::core::{CoordinateSequence, GeosError, GeosResult};
use crate::geom::{
    CompoundCurve, CurvePolygon, Geometry, GeometryRef, GeometryTypeId, Point, Polygon,
    SimpleCurveRef,
};

use crate::io::byte_order::{
    wkb_constants, wkb_quiet_nan, ByteOrder, ByteOrderValues, WkbFlavor, WkbType,
};
use crate::io::ordinates::OrdinateSet;
use crate::io::wkb::reader::WkbReader;

/// Serializes [`Geometry`] values into Well-Known Binary (WKB) and uppercase HEXWKB.
///
/// Mirrors `geos::io::WKBWriter`:
/// - Default output dimension is `4` (up to 4 dimensions written; 2D geometries still emit 2D).
/// - Default byte order is the host machine byte order (`ByteOrder::machine()`).
/// - Default flavor is [`WkbFlavor::Extended`] (EWKB).
/// - Default `include_srid` is `false`.
/// - `POINT EMPTY` is emitted with canonical IEEE-754 quiet NaN (`0x7ff8000000000000`) ordinates.
/// - `LinearRing` is written as `LineString` (WKB type `2`).
///
/// Because per-call serialization state is kept on the stack, a single [`WkbWriter`]
/// instance is reusable and `Send + Sync`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct WkbWriter {
    default_output_dimension: u8,
    byte_order: ByteOrder,
    include_srid: bool,
    flavor: WkbFlavor,
}

impl WkbWriter {
    /// Creates a `WkbWriter` with GEOS 3.15.1 defaults (`dims = 4`, machine byte order,
    /// `include_srid = false`, `flavor = WkbFlavor::Extended`).
    #[inline]
    pub const fn new() -> Self {
        Self {
            default_output_dimension: 4,
            byte_order: ByteOrder::machine(),
            include_srid: false,
            flavor: WkbFlavor::Extended,
        }
    }

    /// Creates a `WkbWriter` with explicit options, validating `dims` (`2`, `3`, or `4`).
    pub fn with_options(
        dims: u8,
        byte_order: ByteOrder,
        include_srid: bool,
        flavor: WkbFlavor,
    ) -> GeosResult<Self> {
        if !(2..=4).contains(&dims) {
            return Err(GeosError::illegal_argument(
                "WKB output dimension must be 2, 3, or 4",
            ));
        }
        Ok(Self {
            default_output_dimension: dims,
            byte_order,
            include_srid,
            flavor,
        })
    }

    /// Returns the configured maximum output dimension (`2`, `3`, or `4`).
    #[inline]
    pub const fn output_dimension(&self) -> u8 {
        self.default_output_dimension
    }

    /// Sets the maximum output dimension (`2`, `3`, or `4`).
    pub fn set_output_dimension(&mut self, dims: u8) -> GeosResult<()> {
        if !(2..=4).contains(&dims) {
            return Err(GeosError::illegal_argument(
                "WKB output dimension must be 2, 3, or 4",
            ));
        }
        self.default_output_dimension = dims;
        Ok(())
    }

    /// Returns the configured output [`ByteOrder`].
    #[inline]
    pub const fn byte_order(&self) -> ByteOrder {
        self.byte_order
    }

    /// Sets the output [`ByteOrder`].
    #[inline]
    pub fn set_byte_order(&mut self, byte_order: ByteOrder) {
        self.byte_order = byte_order;
    }

    /// Sets the output byte order from a C-API integer (`0` = XDR/big endian, `1` = NDR/little endian).
    pub fn set_byte_order_i32(&mut self, byte_order: i32) -> GeosResult<()> {
        self.byte_order = ByteOrder::from_i32(byte_order)?;
        Ok(())
    }

    /// Returns whether non-zero SRIDs are embedded in Extended WKB output.
    #[inline]
    pub const fn include_srid(&self) -> bool {
        self.include_srid
    }

    /// Sets whether non-zero SRIDs are embedded in Extended WKB output.
    #[inline]
    pub fn set_include_srid(&mut self, include_srid: bool) {
        self.include_srid = include_srid;
    }

    /// Returns the configured [`WkbFlavor`].
    #[inline]
    pub const fn flavor(&self) -> WkbFlavor {
        self.flavor
    }

    /// Sets the output [`WkbFlavor`].
    #[inline]
    pub fn set_flavor(&mut self, flavor: WkbFlavor) {
        self.flavor = flavor;
    }

    /// Sets the output flavor from a C-API integer (`1` = Extended, `2` = ISO).
    pub fn set_flavor_i32(&mut self, flavor: i32) -> GeosResult<()> {
        self.flavor = WkbFlavor::from_i32(flavor)?;
        Ok(())
    }

    /// Builder-style setter for `output_dimension` (`2`, `3`, or `4`).
    pub fn with_output_dimension(mut self, dims: u8) -> GeosResult<Self> {
        self.set_output_dimension(dims)?;
        Ok(self)
    }

    /// Builder-style setter for `byte_order`.
    #[inline]
    #[must_use]
    pub const fn with_byte_order(mut self, byte_order: ByteOrder) -> Self {
        self.byte_order = byte_order;
        self
    }

    /// Builder-style setter for `include_srid`.
    #[inline]
    #[must_use]
    pub const fn with_include_srid(mut self, include_srid: bool) -> Self {
        self.include_srid = include_srid;
        self
    }

    /// Builder-style setter for `flavor`.
    #[inline]
    #[must_use]
    pub const fn with_flavor(mut self, flavor: WkbFlavor) -> Self {
        self.flavor = flavor;
        self
    }

    /// Returns the base `WkbType` code for `geom` (`LinearRing` maps to `WkbType::LineString`).
    #[inline]
    pub(crate) const fn wkb_type(geom: &Geometry) -> WkbType {
        Self::wkb_type_ref(geom.as_ref())
    }

    /// Returns the base `WkbType` code for `geom` (`LinearRing` maps to `WkbType::LineString`).
    #[inline]
    pub(crate) const fn wkb_type_ref(geom: GeometryRef<'_>) -> WkbType {
        match geom.geometry_type_id() {
            GeometryTypeId::Point => WkbType::Point,
            GeometryTypeId::LineString | GeometryTypeId::LinearRing => WkbType::LineString,
            GeometryTypeId::CircularString => WkbType::CircularString,
            GeometryTypeId::CompoundCurve => WkbType::CompoundCurve,
            GeometryTypeId::Polygon => WkbType::Polygon,
            GeometryTypeId::CurvePolygon => WkbType::CurvePolygon,
            GeometryTypeId::MultiPoint => WkbType::MultiPoint,
            GeometryTypeId::MultiLineString => WkbType::MultiLineString,
            GeometryTypeId::MultiCurve => WkbType::MultiCurve,
            GeometryTypeId::MultiPolygon => WkbType::MultiPolygon,
            GeometryTypeId::MultiSurface => WkbType::MultiSurface,
            GeometryTypeId::GeometryCollection => WkbType::GeometryCollection,
        }
    }

    /// Returns the numeric base WKB type code (`1..=12`), mirroring `WkbWriter::getWkbType`.
    #[inline]
    pub const fn wkb_type_code(geom: &Geometry) -> u32 {
        Self::wkb_type(geom).as_u32()
    }

    /// Returns the numeric base WKB type code (`1..=12`) for a [`GeometryRef`].
    #[inline]
    pub const fn wkb_type_code_ref(geom: GeometryRef<'_>) -> u32 {
        Self::wkb_type_ref(geom).as_u32()
    }

    /// Serializes `geom` to a WKB byte vector.
    pub fn write(&self, geom: &Geometry) -> GeosResult<Vec<u8>> {
        self.write_ref(geom.as_ref())
    }

    /// Serializes a borrowed [`GeometryRef`] to a WKB byte vector.
    pub fn write_ref(&self, geom: GeometryRef<'_>) -> GeosResult<Vec<u8>> {
        let mut out = Vec::new();
        self.write_ref_to(geom, &mut out)?;
        Ok(out)
    }

    /// Serializes `geom` as WKB into `out`.
    pub fn write_to<W: Write>(&self, geom: &Geometry, out: &mut W) -> GeosResult<()> {
        self.write_ref_to(geom.as_ref(), out)
    }

    /// Serializes a borrowed [`GeometryRef`] as WKB into `out`.
    pub fn write_ref_to<W: Write>(&self, geom: GeometryRef<'_>, out: &mut W) -> GeosResult<()> {
        self.write_geometry(geom, self.include_srid, out)
    }

    /// Serializes `geom` to an uppercase HEXWKB string.
    pub fn write_hex(&self, geom: &Geometry) -> GeosResult<String> {
        self.write_hex_ref(geom.as_ref())
    }

    /// Serializes a borrowed [`GeometryRef`] to an uppercase HEXWKB string.
    pub fn write_hex_ref(&self, geom: GeometryRef<'_>) -> GeosResult<String> {
        let bytes = self.write_ref(geom)?;
        Ok(WkbReader::print_hex(&bytes))
    }

    /// Serializes `geom` as uppercase HEXWKB ASCII bytes into `out`.
    pub fn write_hex_to<W: Write>(&self, geom: &Geometry, out: &mut W) -> GeosResult<()> {
        self.write_hex_ref_to(geom.as_ref(), out)
    }

    /// Serializes a borrowed [`GeometryRef`] as uppercase HEXWKB ASCII bytes into `out`.
    pub fn write_hex_ref_to<W: Write>(&self, geom: GeometryRef<'_>, out: &mut W) -> GeosResult<()> {
        let bytes = self.write_ref(geom)?;
        WkbReader::print_hex_to(&bytes, out)
    }

    fn output_ordinates_for(&self, geom: GeometryRef<'_>) -> OrdinateSet {
        let mut ordinates = OrdinateSet::from_zm(geom.has_z(), geom.has_m());
        while ordinates.size() > self.default_output_dimension {
            if ordinates.has_m() {
                let _ = ordinates.set_m(false);
            } else if ordinates.has_z() {
                let _ = ordinates.set_z(false);
            }
        }
        ordinates
    }

    fn write_geometry<W: Write>(
        &self,
        geom: GeometryRef<'_>,
        include_srid: bool,
        out: &mut W,
    ) -> GeosResult<()> {
        let output_ordinates = self.output_ordinates_for(geom);
        match geom {
            GeometryRef::Point(pt) => self.write_point(pt, output_ordinates, include_srid, out),
            GeometryRef::LineString(ls) => self.write_simple_curve(
                SimpleCurveRef::LineString(ls),
                output_ordinates,
                include_srid,
                out,
            ),
            GeometryRef::LinearRing(lr) => self.write_simple_curve(
                SimpleCurveRef::LinearRing(lr),
                output_ordinates,
                include_srid,
                out,
            ),
            GeometryRef::CircularString(cs) => self.write_simple_curve(
                SimpleCurveRef::CircularString(cs),
                output_ordinates,
                include_srid,
                out,
            ),
            GeometryRef::CompoundCurve(cc) => {
                self.write_compound_curve(cc, output_ordinates, include_srid, out)
            }
            GeometryRef::Polygon(poly) => {
                self.write_polygon(poly, output_ordinates, include_srid, out)
            }
            GeometryRef::CurvePolygon(cp) => {
                self.write_curve_polygon(cp, output_ordinates, include_srid, out)
            }
            GeometryRef::MultiPoint(_)
            | GeometryRef::MultiLineString(_)
            | GeometryRef::MultiPolygon(_)
            | GeometryRef::MultiCurve(_)
            | GeometryRef::MultiSurface(_)
            | GeometryRef::GeometryCollection(_) => {
                self.write_geometry_collection(geom, output_ordinates, include_srid, out)
            }
        }
    }

    fn write_point<W: Write>(
        &self,
        pt: &Point,
        output_ordinates: OrdinateSet,
        include_srid: bool,
        out: &mut W,
    ) -> GeosResult<()> {
        if pt.is_empty() {
            return self.write_point_empty(pt, output_ordinates, include_srid, out);
        }

        self.write_byte_order(out)?;
        self.write_geometry_type(
            wkb_constants::WKB_POINT,
            pt.srid(),
            output_ordinates,
            include_srid,
            out,
        )?;
        self.write_srid(pt.srid(), include_srid, out)?;
        self.write_coordinate_sequence(pt.coordinates_ro(), false, output_ordinates, out)
    }

    fn write_point_empty<W: Write>(
        &self,
        pt: &Point,
        output_ordinates: OrdinateSet,
        include_srid: bool,
        out: &mut W,
    ) -> GeosResult<()> {
        self.write_byte_order(out)?;
        self.write_geometry_type(
            wkb_constants::WKB_POINT,
            pt.srid(),
            output_ordinates,
            include_srid,
            out,
        )?;
        self.write_srid(pt.srid(), include_srid, out)?;

        // Canonical IEEE-754 quiet NaN (0x7ff8000000000000) for all active ordinates
        let qnan = wkb_quiet_nan();
        self.write_double(qnan, out)?;
        self.write_double(qnan, out)?;
        if output_ordinates.has_z() {
            self.write_double(qnan, out)?;
        }
        if output_ordinates.has_m() {
            self.write_double(qnan, out)?;
        }
        Ok(())
    }

    fn write_simple_curve<W: Write>(
        &self,
        curve: SimpleCurveRef<'_>,
        output_ordinates: OrdinateSet,
        include_srid: bool,
        out: &mut W,
    ) -> GeosResult<()> {
        let wkb_type = Self::wkb_type_code_ref(curve.as_geometry_ref());
        self.write_byte_order(out)?;
        self.write_geometry_type(wkb_type, curve.srid(), output_ordinates, include_srid, out)?;
        self.write_srid(curve.srid(), include_srid, out)?;
        self.write_coordinate_sequence(curve.coordinates_ro(), true, output_ordinates, out)
    }

    fn write_compound_curve<W: Write>(
        &self,
        curve: &CompoundCurve,
        output_ordinates: OrdinateSet,
        include_srid: bool,
        out: &mut W,
    ) -> GeosResult<()> {
        self.write_byte_order(out)?;
        self.write_geometry_type(
            wkb_constants::WKB_COMPOUND_CURVE,
            curve.srid(),
            output_ordinates,
            include_srid,
            out,
        )?;
        self.write_srid(curve.srid(), include_srid, out)?;
        self.write_count(curve.num_curves(), out)?;

        // Sections inherit the CompoundCurve's output_ordinates and suppress SRID,
        // matching C++ WkbWriter::writeCompoundCurve.
        for section in curve.curves() {
            self.write_simple_curve(section.as_ref(), output_ordinates, false, out)?;
        }
        Ok(())
    }

    fn write_polygon<W: Write>(
        &self,
        poly: &Polygon,
        output_ordinates: OrdinateSet,
        include_srid: bool,
        out: &mut W,
    ) -> GeosResult<()> {
        self.write_byte_order(out)?;
        self.write_geometry_type(
            wkb_constants::WKB_POLYGON,
            poly.srid(),
            output_ordinates,
            include_srid,
            out,
        )?;
        self.write_srid(poly.srid(), include_srid, out)?;

        if poly.is_empty() {
            return self.write_u32(0, out);
        }

        let nholes = poly.num_interior_rings();
        self.write_count(nholes + 1, out)?;

        self.write_coordinate_sequence(
            poly.exterior_ring().coordinates_ro(),
            true,
            output_ordinates,
            out,
        )?;
        for i in 0..nholes {
            if let Some(hole) = poly.interior_ring_n(i) {
                self.write_coordinate_sequence(hole.coordinates_ro(), true, output_ordinates, out)?;
            }
        }
        Ok(())
    }

    fn write_curve_polygon<W: Write>(
        &self,
        poly: &CurvePolygon,
        output_ordinates: OrdinateSet,
        include_srid: bool,
        out: &mut W,
    ) -> GeosResult<()> {
        self.write_byte_order(out)?;
        self.write_geometry_type(
            wkb_constants::WKB_CURVE_POLYGON,
            poly.srid(),
            output_ordinates,
            include_srid,
            out,
        )?;
        self.write_srid(poly.srid(), include_srid, out)?;

        if poly.is_empty() {
            return self.write_u32(0, out);
        }

        let nholes = poly.num_interior_rings();
        self.write_count(nholes + 1, out)?;

        self.write_geometry(
            poly.exterior_ring().as_ref().as_geometry_ref(),
            include_srid,
            out,
        )?;
        for hole in poly.interior_rings() {
            self.write_geometry(hole.as_ref().as_geometry_ref(), include_srid, out)?;
        }
        Ok(())
    }

    fn write_geometry_collection<W: Write>(
        &self,
        geom: GeometryRef<'_>,
        output_ordinates: OrdinateSet,
        include_srid: bool,
        out: &mut W,
    ) -> GeosResult<()> {
        let wkb_type = Self::wkb_type_code_ref(geom);
        self.write_byte_order(out)?;
        self.write_geometry_type(wkb_type, geom.srid(), output_ordinates, include_srid, out)?;
        self.write_srid(geom.srid(), include_srid, out)?;

        let ngeoms = geom.num_geometries();
        self.write_count(ngeoms, out)?;

        // Children suppress SRID and recompute their own output_ordinates,
        // matching C++ WkbWriter::writeGeometryCollection.
        for i in 0..ngeoms {
            if let Some(elem) = geom.geometry_n(i) {
                self.write_geometry(elem, false, out)?;
            }
        }
        Ok(())
    }

    fn write_coordinate_sequence<W: Write>(
        &self,
        cs: &CoordinateSequence,
        sized: bool,
        output_ordinates: OrdinateSet,
        out: &mut W,
    ) -> GeosResult<()> {
        let size = cs.len();
        if sized {
            self.write_count(size, out)?;
        }
        for i in 0..size {
            let coord = cs.get_xyzm(i);
            self.write_double(normalize_nan(coord.x), out)?;
            self.write_double(normalize_nan(coord.y), out)?;
            if output_ordinates.has_z() {
                self.write_double(normalize_nan(coord.z), out)?;
            }
            if output_ordinates.has_m() {
                self.write_double(normalize_nan(coord.m), out)?;
            }
        }
        Ok(())
    }

    fn write_geometry_type<W: Write>(
        &self,
        mut type_id: u32,
        srid: i32,
        output_ordinates: OrdinateSet,
        include_srid: bool,
        out: &mut W,
    ) -> GeosResult<()> {
        match self.flavor {
            WkbFlavor::Extended => {
                if output_ordinates.has_z() {
                    type_id |= wkb_constants::EWKB_Z_FLAG;
                }
                if output_ordinates.has_m() {
                    type_id |= wkb_constants::EWKB_M_FLAG;
                }
                if include_srid && srid != 0 {
                    type_id |= wkb_constants::EWKB_SRID_FLAG;
                }
            }
            WkbFlavor::Iso => {
                if output_ordinates.has_z() {
                    type_id += wkb_constants::ISO_Z_OFFSET;
                }
                if output_ordinates.has_m() {
                    type_id += wkb_constants::ISO_M_OFFSET;
                }
            }
        }
        self.write_u32(type_id, out)
    }

    fn write_srid<W: Write>(&self, srid: i32, include_srid: bool, out: &mut W) -> GeosResult<()> {
        // Only write SRID if requested, non-zero, and Extended flavor
        // (ISO WKB does not support embedded SRID).
        if include_srid && srid != 0 && self.flavor == WkbFlavor::Extended {
            self.write_i32(srid, out)?;
        }
        Ok(())
    }

    fn write_byte_order<W: Write>(&self, out: &mut W) -> GeosResult<()> {
        let b = [self.byte_order.as_u8()];
        out.write_all(&b)
            .map_err(|e| GeosError::generic(format!("IO error writing WKB: {e}")))
    }

    fn write_count<W: Write>(&self, count: usize, out: &mut W) -> GeosResult<()> {
        let v = u32::try_from(count)
            .map_err(|_| GeosError::illegal_argument("WKB element count exceeds u32::MAX"))?;
        self.write_u32(v, out)
    }

    fn write_u32<W: Write>(&self, val: u32, out: &mut W) -> GeosResult<()> {
        let bytes = ByteOrderValues::put_unsigned_array(val, self.byte_order);
        out.write_all(&bytes)
            .map_err(|e| GeosError::generic(format!("IO error writing WKB: {e}")))
    }

    fn write_i32<W: Write>(&self, val: i32, out: &mut W) -> GeosResult<()> {
        let bytes = ByteOrderValues::put_int_array(val, self.byte_order);
        out.write_all(&bytes)
            .map_err(|e| GeosError::generic(format!("IO error writing WKB: {e}")))
    }

    fn write_double<W: Write>(&self, val: f64, out: &mut W) -> GeosResult<()> {
        let bytes = ByteOrderValues::put_double_array(val, self.byte_order);
        out.write_all(&bytes)
            .map_err(|e| GeosError::generic(format!("IO error writing WKB: {e}")))
    }
}

impl Default for WkbWriter {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

#[inline]
fn normalize_nan(v: f64) -> f64 {
    if v.is_nan() {
        wkb_quiet_nan()
    } else {
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{Coordinate, CoordinateXY, CoordinateXYM, CoordinateXYZM};
    use crate::geom::{Curve, CurveBuilder, GeometryFactory, Surface};
    use crate::io::byte_order::WKB_QUIET_NAN_BITS;

    #[test]
    fn writer_defaults_and_option_validation() {
        let mut w = WkbWriter::new();
        assert_eq!(w.output_dimension(), 4);
        assert_eq!(w.byte_order(), ByteOrder::machine());
        assert!(!w.include_srid());
        assert_eq!(w.flavor(), WkbFlavor::Extended);

        assert!(w.set_output_dimension(1).is_err());
        assert!(w.set_output_dimension(5).is_err());
        assert!(w.set_output_dimension(2).is_ok());
        assert!(w.set_output_dimension(3).is_ok());
        assert!(w.set_output_dimension(4).is_ok());

        assert!(w.set_byte_order_i32(0).is_ok());
        assert_eq!(w.byte_order(), ByteOrder::XDR);
        assert!(w.set_byte_order_i32(1).is_ok());
        assert_eq!(w.byte_order(), ByteOrder::NDR);
        assert!(w.set_byte_order_i32(2).is_err());

        assert!(w.set_flavor_i32(1).is_ok());
        assert_eq!(w.flavor(), WkbFlavor::Extended);
        assert!(w.set_flavor_i32(2).is_ok());
        assert_eq!(w.flavor(), WkbFlavor::Iso);
        assert!(w.set_flavor_i32(99).is_err());

        assert!(WkbWriter::with_options(1, ByteOrder::NDR, false, WkbFlavor::Extended).is_err());
    }

    #[test]
    fn point_empty_writes_exact_quiet_nan_bits_in_both_byte_orders() {
        let gf = GeometryFactory::new();

        for bo in [ByteOrder::NDR, ByteOrder::XDR] {
            let writer = WkbWriter::with_options(4, bo, false, WkbFlavor::Extended).unwrap();

            // 2D POINT EMPTY
            let pt_2d: Geometry = gf.create_empty_point(false, false).into();
            let bytes = writer.write(&pt_2d).unwrap();
            assert_eq!(bytes.len(), 1 + 4 + 16);
            assert_eq!(bytes[0], bo.as_u8());
            assert_eq!(
                ByteOrderValues::get_unsigned(&bytes[1..5], bo).unwrap(),
                wkb_constants::WKB_POINT
            );
            assert_eq!(
                ByteOrderValues::get_double(&bytes[5..13], bo)
                    .unwrap()
                    .to_bits(),
                WKB_QUIET_NAN_BITS
            );
            assert_eq!(
                ByteOrderValues::get_double(&bytes[13..21], bo)
                    .unwrap()
                    .to_bits(),
                WKB_QUIET_NAN_BITS
            );

            // Exact hex check for NDR and XDR 2D POINT EMPTY
            let hex = writer.write_hex(&pt_2d).unwrap();
            match bo {
                ByteOrder::NDR => {
                    assert_eq!(hex, "0101000000000000000000F87F000000000000F87F");
                }
                ByteOrder::XDR => {
                    assert_eq!(hex, "00000000017FF80000000000007FF8000000000000");
                }
            }

            // ZM POINT EMPTY (4 quiet NaNs)
            let pt_zm: Geometry = gf.create_empty_point(true, true).into();
            let bytes_zm = writer.write(&pt_zm).unwrap();
            assert_eq!(bytes_zm.len(), 1 + 4 + 32);
            for idx in 0..4 {
                let off = 5 + idx * 8;
                assert_eq!(
                    ByteOrderValues::get_double(&bytes_zm[off..off + 8], bo)
                        .unwrap()
                        .to_bits(),
                    WKB_QUIET_NAN_BITS
                );
            }
        }
    }

    #[test]
    fn output_dim_drops_m_before_z() {
        let gf = GeometryFactory::new();
        let pt_xyzm: Geometry = gf
            .create_point_xyzm(CoordinateXYZM::new(1.0, 2.0, 3.0, 4.0))
            .into();
        let pt_xym: Geometry = gf
            .create_point_xym(CoordinateXYM::new(1.0, 2.0, 4.0))
            .into();

        let reader = WkbReader::new();

        // outputDim = 3 on XYZM -> drops M, keeps Z
        let w3 = WkbWriter::with_options(3, ByteOrder::NDR, false, WkbFlavor::Extended).unwrap();
        let g3 = reader.read(&w3.write(&pt_xyzm).unwrap()).unwrap();
        assert!(g3.has_z());
        assert!(!g3.has_m());
        assert_eq!(g3.as_point().unwrap().coordinates_ro().get_xyzm(0).z, 3.0);

        // outputDim = 3 on XYM -> keeps M
        let g3m = reader.read(&w3.write(&pt_xym).unwrap()).unwrap();
        assert!(!g3m.has_z());
        assert!(g3m.has_m());
        assert_eq!(g3m.as_point().unwrap().coordinates_ro().get_xyzm(0).m, 4.0);

        // outputDim = 2 on XYZM -> drops M and Z
        let w2 = WkbWriter::with_options(2, ByteOrder::NDR, false, WkbFlavor::Extended).unwrap();
        let g2 = reader.read(&w2.write(&pt_xyzm).unwrap()).unwrap();
        assert!(!g2.has_z());
        assert!(!g2.has_m());
    }

    #[test]
    fn srid_and_flavor_semantics() {
        let gf = GeometryFactory::with_srid(4326);
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        let reader = WkbReader::new();

        // Extended with include_srid = true -> SRID preserved
        let w_ext = WkbWriter::with_options(4, ByteOrder::NDR, true, WkbFlavor::Extended).unwrap();
        let g_ext = reader.read(&w_ext.write(&pt).unwrap()).unwrap();
        assert_eq!(g_ext.srid(), 4326);

        // Extended with SRID = 0 and include_srid = true -> SRID flag NOT written
        let gf0 = GeometryFactory::new();
        let pt0: Geometry = gf0.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        let bytes0 = w_ext.write(&pt0).unwrap();
        assert_eq!(bytes0.len(), 21); // no 4-byte SRID field
        assert_eq!(
            ByteOrderValues::get_unsigned(&bytes0[1..5], ByteOrder::NDR).unwrap(),
            wkb_constants::WKB_POINT
        );

        // ISO with include_srid = true -> SRID NOT written
        let w_iso = WkbWriter::with_options(4, ByteOrder::XDR, true, WkbFlavor::Iso).unwrap();
        let bytes_iso = w_iso.write(&pt).unwrap();
        assert_eq!(bytes_iso.len(), 21);
        let g_iso = reader.read(&bytes_iso).unwrap();
        assert_eq!(g_iso.srid(), 0);
    }

    #[test]
    fn all_13_geometry_types_roundtrip_ndr_xdr_iso_extended() {
        let gf = GeometryFactory::with_srid(3857);

        let pt = gf.create_point_xy(CoordinateXY::new(1.0, 2.0));
        let pt_empty = gf.create_empty_point(true, false);
        let ls = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(2.0, 3.0),
            ]))
            .unwrap();
        let lr = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(2.0, 4.0),
                CoordinateXY::new(4.0, 4.0),
                CoordinateXY::new(4.0, 2.0),
                CoordinateXY::new(2.0, 2.0),
            ]))
            .unwrap();
        let poly = gf.create_polygon(lr.clone(), vec![hole]).unwrap();
        let poly_empty = gf.create_empty_polygon(false, true);
        let mp = gf.create_multi_point(vec![pt.clone(), pt_empty.clone()]);
        let mls = gf
            .create_multi_line_string(vec![ls.clone(), gf.create_empty_line_string(false, false)]);
        let mpoly = gf.create_multi_polygon(vec![poly.clone(), poly_empty.clone()]);

        let cs = gf
            .create_circular_string(CoordinateSequence::from_xyz_explicit(&[
                Coordinate::new_xyz(0.0, 0.0, 1.0),
                Coordinate::new_xyz(1.0, 1.0, 2.0),
                Coordinate::new_xyz(2.0, 0.0, 3.0),
            ]))
            .unwrap();

        let mut cb = CurveBuilder::new(gf, false, false);
        cb.add_sequence(
            &CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 2.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(0.0, 0.0),
            ]),
            true,
        );
        cb.close_ring();
        let d_curve = cb.into_geometry().unwrap();
        let cc = d_curve.as_compound_curve().unwrap().clone();
        let cp = gf.create_curve_polygon_shell(d_curve.clone()).unwrap();
        let cp_empty = gf.create_empty_curve_polygon(true, true);
        let mc = gf.create_multi_curve(vec![Curve::CircularString(cs.clone()), d_curve]);
        let ms = gf.create_multi_surface(vec![
            Surface::Polygon(poly.clone()),
            Surface::CurvePolygon(cp.clone()),
        ]);
        let gc = gf.create_geometry_collection(vec![
            pt.clone().into(),
            ls.clone().into(),
            poly.clone().into(),
            cs.clone().into(),
            cc.clone().into(),
            cp.clone().into(),
        ]);

        let geometries: Vec<Geometry> = vec![
            pt.into(),
            pt_empty.into(),
            ls.into(),
            poly.into(),
            poly_empty.into(),
            mp.into(),
            mls.into(),
            mpoly.into(),
            cs.into(),
            cc.into(),
            cp.into(),
            cp_empty.into(),
            mc.into(),
            ms.into(),
            gc.into(),
        ];

        let reader = WkbReader::new();

        for bo in [ByteOrder::NDR, ByteOrder::XDR] {
            for flavor in [WkbFlavor::Extended, WkbFlavor::Iso] {
                for include_srid in [false, true] {
                    let writer = WkbWriter::with_options(4, bo, include_srid, flavor).unwrap();
                    for g in &geometries {
                        let wkb = writer.write(g).unwrap();
                        let decoded = reader.read(&wkb).unwrap();
                        assert!(
                            g.equals_identical(&decoded),
                            "Roundtrip mismatch for {:?} (bo={bo:?}, flavor={flavor:?}, srid={include_srid})",
                            g.geometry_type_id()
                        );
                        let expected_srid = if include_srid && flavor == WkbFlavor::Extended {
                            3857
                        } else {
                            0
                        };
                        assert_eq!(decoded.srid(), expected_srid);

                        // HEXWKB roundtrip
                        let hex = writer.write_hex(g).unwrap();
                        let decoded_hex = reader.read_hex(&hex).unwrap();
                        assert!(g.equals_identical(&decoded_hex));
                    }
                }
            }
        }

        // LinearRing writes as WKB LineString
        let writer =
            WkbWriter::with_options(4, ByteOrder::NDR, false, WkbFlavor::Extended).unwrap();
        let lr_geom: Geometry = lr.clone().into();
        assert_eq!(
            WkbWriter::wkb_type_code(&lr_geom),
            wkb_constants::WKB_LINE_STRING
        );
        let decoded_lr = reader.read(&writer.write(&lr_geom).unwrap()).unwrap();
        assert_eq!(decoded_lr.geometry_type_id(), GeometryTypeId::LineString);
        assert_eq!(decoded_lr.num_points(), lr.num_points());
    }

    #[test]
    fn curve_polygon_with_holes_and_empty_curved_collections_roundtrip() {
        let gf = GeometryFactory::new();

        // Closed circular shell (circle centered at (0,0), radius 10)
        let shell = Curve::CircularString(
            gf.create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-10.0, 0.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(0.0, -10.0),
                CoordinateXY::new(-10.0, 0.0),
            ]))
            .unwrap(),
        );
        // Linear hole inside the circle
        let hole = Curve::LineString(
            gf.create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-1.0, -1.0),
                CoordinateXY::new(1.0, -1.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(-1.0, 1.0),
                CoordinateXY::new(-1.0, -1.0),
            ]))
            .unwrap(),
        );
        let cp_with_hole: Geometry = gf.create_curve_polygon(shell, vec![hole]).unwrap().into();

        // Mixed-dimension GeometryCollection
        let mixed_gc: Geometry = gf
            .create_geometry_collection(vec![
                gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into(),
                gf.create_point_xyz(Coordinate::new_xyz(3.0, 4.0, 5.0))
                    .into(),
                gf.create_point_xym(CoordinateXYM::new(6.0, 7.0, 8.0))
                    .into(),
                gf.create_point_xyzm(CoordinateXYZM::new(9.0, 10.0, 11.0, 12.0))
                    .into(),
            ])
            .into();

        let empties: Vec<Geometry> = vec![
            gf.create_empty_circular_string(true, false).into(),
            gf.create_empty_compound_curve().into(),
            gf.create_empty_multi_point().into(),
            gf.create_empty_multi_line_string().into(),
            gf.create_empty_multi_polygon().into(),
            gf.create_empty_multi_curve().into(),
            gf.create_empty_multi_surface().into(),
            gf.create_empty_geometry_collection().into(),
        ];

        let writer = WkbWriter::with_options(4, ByteOrder::XDR, false, WkbFlavor::Iso).unwrap();
        let reader = WkbReader::new();

        for g in std::iter::once(&cp_with_hole)
            .chain(std::iter::once(&mixed_gc))
            .chain(empties.iter())
        {
            let mut stream_buf = Vec::new();
            writer.write_to(g, &mut stream_buf).unwrap();
            let decoded = reader.read(&stream_buf).unwrap();
            assert!(
                g.equals_identical(&decoded),
                "mismatch for {:?}",
                g.geometry_type_id()
            );

            let mut hex_buf = Vec::new();
            writer.write_hex_to(g, &mut hex_buf).unwrap();
            let decoded_hex = reader.read_hex_bytes(&hex_buf).unwrap();
            assert!(g.equals_identical(&decoded_hex));
        }
    }
}
