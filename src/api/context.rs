//! Stateless safe-Rust API context and GEOS 3.15.1 / C-API 1.21.2 version metadata.
//!
//! Mirrors the reentrant `GEOSContextHandle_t` configuration surface from `capi/geos_ts_c.cpp`
//! as a lightweight, copyable, thread-safe value type with zero global mutable state, zero raw
//! pointers, and full `wasm32` compatibility.

use std::borrow::Cow;

use crate::algorithm::LineToCurveConverter;
use crate::core::{CurveToLineParams, GeosError, GeosResult, LineToCurveParams, PrecisionModel};
use crate::geom::{Geometry, GeometryFactory};
use crate::io::{
    ByteOrder, GeoJsonReader, GeoJsonWriter, WkbReader, WkbWriter, WktReader, WktWriter,
};

pub use crate::core::constants::{
    CRATE_VERSION, GEOS_CAPI_FIRST_INTERFACE, GEOS_CAPI_LAST_INTERFACE, GEOS_CAPI_VERSION,
    GEOS_CAPI_VERSION_MAJOR, GEOS_CAPI_VERSION_MINOR, GEOS_CAPI_VERSION_PATCH, GEOS_JTS_PORT,
    GEOS_VERSION, GEOS_VERSION_MAJOR, GEOS_VERSION_MINOR, GEOS_VERSION_PATCH,
};

/// Structured `geos-rs` crate and upstream GEOS / C-API / JTS version metadata.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct VersionInfo {
    /// `geos-rs` Rust crate SemVer version string (from `Cargo.toml`).
    pub crate_version: &'static str,
    /// Upstream GEOS library version string (`"3.15.1"`).
    pub geos_version: &'static str,
    /// Upstream GEOS library major version (`3`).
    pub geos_major: u32,
    /// Upstream GEOS library minor version (`15`).
    pub geos_minor: u32,
    /// Upstream GEOS library patch version (`1`).
    pub geos_patch: u32,
    /// Combined C-API version string (`"3.15.1-CAPI-1.21.2"`).
    pub capi_version: &'static str,
    /// C-API major version (`1`).
    pub capi_major: u32,
    /// C-API minor version (`21`).
    pub capi_minor: u32,
    /// C-API patch version (`2`).
    pub capi_patch: u32,
    /// JTS port version string (`"1.20.0"`).
    pub jts_port: &'static str,
}

/// Returns the `geos-rs` Rust crate SemVer version string (from `Cargo.toml`).
#[inline]
pub const fn crate_version() -> &'static str {
    CRATE_VERSION
}

/// Returns the combined upstream GEOS + C-API version string (`"3.15.1-CAPI-1.21.2"`),
/// matching C-API `GEOSversion()`.
#[inline]
pub const fn geos_version() -> &'static str {
    GEOS_CAPI_VERSION
}

/// Returns the core upstream GEOS library version string (`"3.15.1"`).
#[inline]
pub const fn geos_library_version() -> &'static str {
    GEOS_VERSION
}

/// Returns the ported JTS version string (`"1.20.0"`), matching C-API `GEOSjtsport()`.
#[inline]
pub const fn geos_jts_port() -> &'static str {
    GEOS_JTS_PORT
}

/// Returns structured [`VersionInfo`] metadata for the `geos-rs` crate and upstream GEOS 3.15.1 /
/// C-API 1.21.2 / JTS 1.20.0.
#[inline]
pub const fn version_info() -> VersionInfo {
    VersionInfo {
        crate_version: CRATE_VERSION,
        geos_version: GEOS_VERSION,
        geos_major: GEOS_VERSION_MAJOR,
        geos_minor: GEOS_VERSION_MINOR,
        geos_patch: GEOS_VERSION_PATCH,
        capi_version: GEOS_CAPI_VERSION,
        capi_major: GEOS_CAPI_VERSION_MAJOR,
        capi_minor: GEOS_CAPI_VERSION_MINOR,
        capi_patch: GEOS_CAPI_VERSION_PATCH,
        jts_port: GEOS_JTS_PORT,
    }
}

/// Stateless, thread-safe API execution context mirroring `GEOSContextHandle_t`.
///
/// Holds per-context defaults for geometry construction (`GeometryFactory`), WKB output
/// dimensionality and byte order, and optional automatic curve linearization / reconstruction
/// parameters (`convertToLineIfNeeded` / `convertToCurveIfNeeded`).
///
/// Contexts are lightweight, `Copy`, contain no shared mutable global state, and can be
/// created freely per thread or shared immutably across threads (`Send + Sync`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GeosContext {
    factory: GeometryFactory,
    wkb_output_dims: u8,
    wkb_byte_order: ByteOrder,
    curve_to_line_params: Option<CurveToLineParams>,
    line_to_curve_params: Option<LineToCurveParams>,
}

impl Default for GeosContext {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl GeosContext {
    /// Creates a `GeosContext` with GEOS 3.15.1 defaults:
    /// - floating [`PrecisionModel`], SRID `0`,
    /// - `wkb_output_dims = 2` (matching `GEOSContextHandle_HS`),
    /// - `wkb_byte_order = ByteOrder::machine()`,
    /// - no automatic curve conversion parameters.
    #[inline]
    pub const fn new() -> Self {
        Self {
            factory: GeometryFactory::new(),
            wkb_output_dims: 2,
            wkb_byte_order: ByteOrder::machine(),
            curve_to_line_params: None,
            line_to_curve_params: None,
        }
    }

    /// Creates a `GeosContext` using the given [`GeometryFactory`].
    #[inline]
    pub const fn with_factory(factory: GeometryFactory) -> Self {
        Self {
            factory,
            wkb_output_dims: 2,
            wkb_byte_order: ByteOrder::machine(),
            curve_to_line_params: None,
            line_to_curve_params: None,
        }
    }

    /// Creates a `GeosContext` using the given [`PrecisionModel`] and SRID `0`.
    #[inline]
    pub const fn with_precision_model(precision_model: PrecisionModel) -> Self {
        Self::with_factory(GeometryFactory::with_precision_model(precision_model))
    }

    /// Creates a `GeosContext` using a floating [`PrecisionModel`] and the given `srid`.
    #[inline]
    pub const fn with_srid(srid: i32) -> Self {
        Self::with_factory(GeometryFactory::with_srid(srid))
    }

    /// Returns the context's [`GeometryFactory`].
    #[inline]
    pub const fn factory(&self) -> &GeometryFactory {
        &self.factory
    }

    /// Replaces the context's [`GeometryFactory`].
    #[inline]
    pub fn set_factory(&mut self, factory: GeometryFactory) {
        self.factory = factory;
    }

    /// Returns the [`PrecisionModel`] of this context's factory.
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        self.factory.precision_model()
    }

    /// Returns the default SRID of this context's factory.
    #[inline]
    pub const fn srid(&self) -> i32 {
        self.factory.srid()
    }

    /// Returns the default WKB output coordinate dimension (`2`, `3`, or `4`),
    /// matching `GEOS_getWKBOutputDims_r`.
    #[inline]
    pub const fn wkb_output_dims(&self) -> u8 {
        self.wkb_output_dims
    }

    /// Sets the default WKB output coordinate dimension (`2`, `3`, or `4`), returning the
    /// previous value (matching `GEOS_setWKBOutputDims_r`).
    pub fn set_wkb_output_dims(&mut self, new_dims: u8) -> GeosResult<u8> {
        if !(2..=4).contains(&new_dims) {
            return Err(GeosError::illegal_argument(
                "WKB output dimension must be 2, 3, or 4",
            ));
        }
        let old = self.wkb_output_dims;
        self.wkb_output_dims = new_dims;
        Ok(old)
    }

    /// Returns the default WKB [`ByteOrder`], matching `GEOS_getWKBByteOrder_r`.
    #[inline]
    pub const fn wkb_byte_order(&self) -> ByteOrder {
        self.wkb_byte_order
    }

    /// Sets the default WKB [`ByteOrder`], returning the previous value
    /// (matching `GEOS_setWKBByteOrder_r`).
    #[inline]
    pub fn set_wkb_byte_order(&mut self, byte_order: ByteOrder) -> ByteOrder {
        let old = self.wkb_byte_order;
        self.wkb_byte_order = byte_order;
        old
    }

    /// Sets the default WKB byte order from a C-API integer (`0` = big-endian/XDR,
    /// `1` = little-endian/NDR), returning the previous [`ByteOrder`].
    pub fn set_wkb_byte_order_i32(&mut self, byte_order: i32) -> GeosResult<ByteOrder> {
        let parsed = ByteOrder::from_i32(byte_order)?;
        Ok(self.set_wkb_byte_order(parsed))
    }

    /// Returns the optional automatic curve-to-line conversion parameters.
    #[inline]
    pub const fn curve_to_line_params(&self) -> Option<&CurveToLineParams> {
        self.curve_to_line_params.as_ref()
    }

    /// Configures optional automatic curve-to-line conversion parameters.
    #[inline]
    pub fn set_curve_to_line_params(&mut self, params: Option<CurveToLineParams>) {
        self.curve_to_line_params = params;
    }

    /// Returns the optional automatic line-to-curve conversion parameters.
    #[inline]
    pub const fn line_to_curve_params(&self) -> Option<&LineToCurveParams> {
        self.line_to_curve_params.as_ref()
    }

    /// Configures optional automatic line-to-curve conversion parameters.
    #[inline]
    pub fn set_line_to_curve_params(&mut self, params: Option<LineToCurveParams>) {
        self.line_to_curve_params = params;
    }

    /// Builder-style setter for `wkb_output_dims` (`2`, `3`, or `4`).
    pub fn with_wkb_output_dims(mut self, dims: u8) -> GeosResult<Self> {
        self.set_wkb_output_dims(dims)?;
        Ok(self)
    }

    /// Builder-style setter for `wkb_byte_order`.
    #[inline]
    #[must_use]
    pub const fn with_wkb_byte_order(mut self, byte_order: ByteOrder) -> Self {
        self.wkb_byte_order = byte_order;
        self
    }

    /// Builder-style setter for automatic curve-to-line conversion parameters.
    #[inline]
    #[must_use]
    pub const fn with_curve_to_line_params(mut self, params: CurveToLineParams) -> Self {
        self.curve_to_line_params = Some(params);
        self
    }

    /// Builder-style setter for automatic line-to-curve conversion parameters.
    #[inline]
    #[must_use]
    pub const fn with_line_to_curve_params(mut self, params: LineToCurveParams) -> Self {
        self.line_to_curve_params = Some(params);
        self
    }

    /// Linearizes `geom` if this context has `curve_to_line_params` configured and `geom`
    /// contains curved types or components, mirroring C-API `convertToLineIfNeeded`.
    pub fn convert_to_line_if_needed<'a>(
        &self,
        geom: &'a Geometry,
    ) -> GeosResult<Cow<'a, Geometry>> {
        if let Some(params) = &self.curve_to_line_params {
            if geom.has_curved_types() || geom.has_curved_components() {
                return Ok(Cow::Owned(geom.linearized(params)?));
            }
        }
        Ok(Cow::Borrowed(geom))
    }

    /// Reconstructs curves on `geom` if this context has `line_to_curve_params` configured,
    /// mirroring C-API `convertToCurveIfNeeded`.
    pub fn convert_to_curve_if_needed(&self, geom: Geometry) -> GeosResult<Geometry> {
        if let Some(params) = &self.line_to_curve_params {
            return LineToCurveConverter::get_curved_geometry(&geom, params);
        }
        Ok(geom)
    }

    /// Creates a [`WktReader`] bound to this context's [`GeometryFactory`].
    #[inline]
    pub const fn wkt_reader(&self) -> WktReader {
        WktReader::with_factory(self.factory)
    }

    /// Creates a [`WktWriter`] with default GEOS 3.15.1 settings.
    #[inline]
    pub const fn wkt_writer(&self) -> WktWriter {
        WktWriter::new()
    }

    /// Creates a [`WkbReader`] bound to this context's [`GeometryFactory`].
    #[inline]
    pub const fn wkb_reader(&self) -> WkbReader {
        WkbReader::with_factory(self.factory)
    }

    /// Creates a [`WkbWriter`] initialized with this context's `wkb_output_dims` and
    /// `wkb_byte_order`.
    #[inline]
    pub fn wkb_writer(&self) -> WkbWriter {
        let mut writer = WkbWriter::new();
        let _ = writer.set_output_dimension(self.wkb_output_dims);
        writer.set_byte_order(self.wkb_byte_order);
        writer
    }

    /// Creates a [`GeoJsonReader`] bound to this context's [`GeometryFactory`].
    #[inline]
    pub const fn geojson_reader(&self) -> GeoJsonReader {
        GeoJsonReader::with_factory(self.factory)
    }

    /// Creates a [`GeoJsonWriter`] with default GEOS 3.15.1 settings.
    #[inline]
    pub const fn geojson_writer(&self) -> GeoJsonWriter {
        GeoJsonWriter::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::GeometryTypeId;

    fn assert_send_sync<T: Send + Sync>() {}

    #[test]
    fn version_metadata_matches_geos_3_15_1_capi_1_21_2() {
        assert_eq!(crate_version(), env!("CARGO_PKG_VERSION"));
        assert_eq!(GEOS_VERSION_MAJOR, 3);
        assert_eq!(GEOS_VERSION_MINOR, 15);
        assert_eq!(GEOS_VERSION_PATCH, 1);
        assert_eq!(geos_library_version(), "3.15.1");
        assert_eq!(geos_version(), "3.15.1-CAPI-1.21.2");
        assert_eq!(geos_jts_port(), "1.20.0");
        assert_eq!(GEOS_CAPI_FIRST_INTERFACE, 1);
        assert_eq!(GEOS_CAPI_LAST_INTERFACE, 22);

        let info = version_info();
        assert_eq!(info.crate_version, env!("CARGO_PKG_VERSION"));
        assert_eq!(info.geos_version, "3.15.1");
        assert_eq!(info.capi_version, "3.15.1-CAPI-1.21.2");
        assert_eq!(info.capi_major, 1);
        assert_eq!(info.capi_minor, 21);
        assert_eq!(info.capi_patch, 2);
        assert_eq!(info.jts_port, "1.20.0");
    }

    #[test]
    fn context_configuration_is_stateless_and_send_sync() {
        assert_send_sync::<GeosContext>();
        assert_send_sync::<VersionInfo>();

        let mut ctx = GeosContext::new();
        assert_eq!(ctx.srid(), 0);
        assert!(ctx.precision_model().is_floating());
        assert_eq!(ctx.wkb_output_dims(), 2);
        assert_eq!(ctx.wkb_byte_order(), ByteOrder::machine());
        assert!(ctx.curve_to_line_params().is_none());
        assert!(ctx.line_to_curve_params().is_none());

        assert_eq!(ctx.set_wkb_output_dims(4).unwrap(), 2);
        assert_eq!(ctx.wkb_output_dims(), 4);
        assert!(ctx.set_wkb_output_dims(1).is_err());
        assert!(ctx.set_wkb_output_dims(5).is_err());

        let prev_bo = ctx.set_wkb_byte_order_i32(0).unwrap();
        assert_eq!(prev_bo, ByteOrder::machine());
        assert_eq!(ctx.wkb_byte_order(), ByteOrder::BigEndian);
        assert!(ctx.set_wkb_byte_order_i32(7).is_err());

        let wkb_writer = ctx.wkb_writer();
        assert_eq!(wkb_writer.output_dimension(), 4);
        assert_eq!(wkb_writer.byte_order(), ByteOrder::BigEndian);

        // Auto curve-to-line and line-to-curve helpers
        let arc = ctx
            .wkt_reader()
            .read("CIRCULARSTRING (0 0, 1 1, 2 0)")
            .unwrap();
        assert!(matches!(
            ctx.convert_to_line_if_needed(&arc).unwrap(),
            Cow::Borrowed(_)
        ));
        ctx.set_curve_to_line_params(Some(
            CurveToLineParams::from_step_size_degrees(15.0).unwrap(),
        ));
        let linearized = ctx.convert_to_line_if_needed(&arc).unwrap();
        assert_eq!(linearized.geometry_type_id(), GeometryTypeId::LineString);
        assert!(linearized.num_points() > 3);

        ctx.set_line_to_curve_params(Some(LineToCurveParams::default()));
        let recurved = ctx
            .convert_to_curve_if_needed(linearized.into_owned())
            .unwrap();
        assert_eq!(recurved.geometry_type_id(), GeometryTypeId::CircularString);
    }
}
