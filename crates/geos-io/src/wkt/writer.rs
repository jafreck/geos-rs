//! Well-Known Text (WKT) serializer mirroring `geos::io::WKTWriter`.
//!
//! Ports `include/geos/io/WKTWriter.h` and `src/io/WKTWriter.cpp` with GEOS 3.15.1 semantics:
//! ISO and Old3D coordinate tags, `rounding_precision`, `trim` (Ryu-equivalent shortest-decimal
//! fixed/scientific formatting), `output_dimension` (2/3/4, default 4), `remove_empty_dimensions`,
//! pretty-printing (`write_formatted`), and `-0.0` normalization.

use std::fmt::Write as _;

use geos_core::{
    Coordinate, CoordinateSequence, CoordinateXY, CoordinateXYZM, GeosError, GeosResult,
};
use geos_geom::{
    CompoundCurve, CurveRef, Geometry, GeometryCollection, GeometryRef, GeometryTypeId, MultiPoint,
    Point, SimpleCurveRef, SurfaceRef,
};

use crate::ordinates::{CheckOrdinatesFilter, OrdinateSet};
use crate::writer::Writer;

/// Per-write formatting context (kept off `self` so `WKTWriter` stays `&self` / `Sync`).
#[derive(Debug, Clone, Copy)]
struct WriteContext {
    is_formatted: bool,
    decimal_places: i32,
}

/// Well-Known Text (WKT) serializer for [`Geometry`] values.
///
/// Mirrors `geos::io::WKTWriter`. Default settings match GEOS 3.15.1:
/// - `rounding_precision = -1` (derived from the geometry's `PrecisionModel`)
/// - `trim = true`
/// - `remove_empty_dimensions = false`
/// - `output_dimension = 4`
/// - `old_3d = false`
#[derive(Debug, Clone)]
pub struct WKTWriter {
    rounding_precision: i32,
    trim: bool,
    remove_empty_dimensions: bool,
    default_output_dimension: u8,
    old_3d: bool,
}

impl WKTWriter {
    const INDENT: usize = 2;
    const COORDS_PER_LINE: usize = 10;

    /// Creates a `WKTWriter` with GEOS 3.15.1 default configuration.
    #[inline]
    pub const fn new() -> Self {
        Self {
            rounding_precision: -1,
            trim: true,
            remove_empty_dimensions: false,
            default_output_dimension: 4,
            old_3d: false,
        }
    }

    /// Sets the rounding precision when writing WKT.
    ///
    /// A value of `-1` (or less, clamped to `-1`) disables explicit rounding precision and
    /// derives decimal places from the geometry's `PrecisionModel`.
    #[inline]
    pub fn set_rounding_precision(&mut self, precision: i32) {
        self.rounding_precision = if precision < -1 { -1 } else { precision };
    }

    /// Returns the configured rounding precision (`-1` if derived from `PrecisionModel`).
    #[inline]
    pub const fn rounding_precision(&self) -> i32 {
        self.rounding_precision
    }

    /// Enables or disables trimming of unnecessary decimal places.
    #[inline]
    pub fn set_trim(&mut self, trim: bool) {
        self.trim = trim;
    }

    /// Returns whether unnecessary decimal places are trimmed.
    #[inline]
    pub const fn trim(&self) -> bool {
        self.trim
    }

    /// Enables or disables removal of Z/M dimensions that have no non-`NaN` values.
    #[inline]
    pub fn set_remove_empty_dimensions(&mut self, remove: bool) {
        self.remove_empty_dimensions = remove;
    }

    /// Returns whether empty Z/M dimensions are removed.
    #[inline]
    pub const fn remove_empty_dimensions(&self) -> bool {
        self.remove_empty_dimensions
    }

    /// Enables or disables old-style 3D/4D WKT output (omitting `Z`/`ZM` tags while
    /// preserving `M` for XYM geometries).
    #[inline]
    pub fn set_old_3d(&mut self, use_old_3d: bool) {
        self.old_3d = use_old_3d;
    }

    /// Returns whether old-style 3D/4D WKT output is enabled.
    #[inline]
    pub const fn old_3d(&self) -> bool {
        self.old_3d
    }

    /// Returns the maximum output coordinate dimension (`2`, `3`, or `4`).
    #[inline]
    pub const fn output_dimension(&self) -> u8 {
        self.default_output_dimension
    }

    /// Alias for [`Self::output_dimension`] matching GEOS C++ `getOutputDimension()`.
    #[inline]
    pub const fn get_output_dimension(&self) -> u8 {
        self.default_output_dimension
    }

    /// Sets the maximum output coordinate dimension (`2`, `3`, or `4`).
    ///
    /// Returns [`GeosError::IllegalArgument`] if `new_output_dimension` is outside `2..=4`.
    pub fn set_output_dimension(&mut self, new_output_dimension: u8) -> GeosResult<()> {
        if !(2..=4).contains(&new_output_dimension) {
            return Err(GeosError::illegal_argument(
                "WKT output dimension must be 2, 3, or 4",
            ));
        }
        self.default_output_dimension = new_output_dimension;
        Ok(())
    }

    /// Serializes `geometry` to a compact WKT string.
    pub fn write(&self, geometry: &Geometry) -> String {
        self.write_ref(geometry.as_ref())
    }

    /// Serializes a borrowed [`GeometryRef`] to a compact WKT string.
    pub fn write_ref(&self, geometry: GeometryRef<'_>) -> String {
        let mut sw = Writer::new();
        self.write_ref_with_format(geometry, false, &mut sw);
        sw.into_string()
    }

    /// Appends compact WKT for `geometry` to `writer`.
    pub fn write_to(&self, geometry: &Geometry, writer: &mut Writer) {
        self.write_ref_with_format(geometry.as_ref(), false, writer);
    }

    /// Appends compact WKT for `geometry` to `writer`.
    pub fn write_ref_to(&self, geometry: GeometryRef<'_>, writer: &mut Writer) {
        self.write_ref_with_format(geometry, false, writer);
    }

    /// Serializes `geometry` to a multi-line indented WKT string.
    pub fn write_formatted(&self, geometry: &Geometry) -> String {
        self.write_formatted_ref(geometry.as_ref())
    }

    /// Serializes a borrowed [`GeometryRef`] to a multi-line indented WKT string.
    pub fn write_formatted_ref(&self, geometry: GeometryRef<'_>) -> String {
        let mut sw = Writer::new();
        self.write_ref_with_format(geometry, true, &mut sw);
        sw.into_string()
    }

    /// Appends multi-line indented WKT for `geometry` to `writer`.
    pub fn write_formatted_to(&self, geometry: &Geometry, writer: &mut Writer) {
        self.write_ref_with_format(geometry.as_ref(), true, writer);
    }

    /// Appends multi-line indented WKT for `geometry` to `writer`.
    pub fn write_formatted_ref_to(&self, geometry: GeometryRef<'_>, writer: &mut Writer) {
        self.write_ref_with_format(geometry, true, writer);
    }

    /// Generates compact WKT for a 2D `LineString` from a [`CoordinateSequence`].
    ///
    /// Mirrors `WKTWriter::toLineString(const CoordinateSequence&)`.
    pub fn to_line_string(seq: &CoordinateSequence) -> String {
        let mut buf = String::from("LINESTRING ");
        if seq.is_empty() {
            buf.push_str("EMPTY");
        } else {
            buf.push('(');
            for i in 0..seq.len() {
                if i > 0 {
                    buf.push_str(", ");
                }
                let x = normalize_zero(seq.get_x(i));
                let y = normalize_zero(seq.get_y(i));
                let _ = write!(buf, "{x} {y}");
            }
            buf.push(')');
        }
        buf
    }

    /// Generates compact WKT for a 2-point 2D `LineString`.
    ///
    /// Mirrors `WKTWriter::toLineString(const CoordinateXY&, const CoordinateXY&)`.
    pub fn to_line_string_xy(p0: CoordinateXY, p1: CoordinateXY) -> String {
        format!(
            "LINESTRING ({} {}, {} {})",
            normalize_zero(p0.x),
            normalize_zero(p0.y),
            normalize_zero(p1.x),
            normalize_zero(p1.y),
        )
    }

    /// Generates WKT for a `Point` from a [`Coordinate`] (2D output, matching GEOS).
    ///
    /// Mirrors `WKTWriter::toPoint(const Coordinate&)`.
    pub fn to_point(p0: Coordinate) -> String {
        format!("POINT ({} {} )", normalize_zero(p0.x), normalize_zero(p0.y))
    }

    /// Generates WKT for a `Point` from a [`CoordinateXY`].
    ///
    /// Mirrors `WKTWriter::toPoint(const CoordinateXY&)`.
    pub fn to_point_xy(p0: CoordinateXY) -> String {
        format!("POINT ({} {} )", normalize_zero(p0.x), normalize_zero(p0.y))
    }

    /// Formats a floating-point ordinate using GEOS's trimmed or fixed-decimal rules.
    ///
    /// Normalizes `-0.0` to `0.0` and formats non-finite values as `"NaN"`, `"Inf"`, or `"-Inf"`.
    pub fn write_number(d: f64, trim: bool, precision: u32) -> String {
        if trim {
            Self::write_trimmed_number(d, precision)
        } else {
            write_fixed_untrimmed_number(d, precision)
        }
    }

    /// Formats a floating-point ordinate using GEOS's trimmed Ryu-compatible formatting rules:
    /// - Non-finite values: `"NaN"`, `"Inf"`, `"-Inf"`
    /// - Zero (`0.0` and `-0.0`): `"0"`
    /// - `|d| >= 1e+17` or `|d| < 1e-4`: trimmed scientific notation (`1e-05`, `1.25e+17`)
    /// - Otherwise: trimmed positional notation, adjusting precision upward for `|d| < 1.0`
    ///   when `precision < 4` to avoid rounding non-zero coordinates to zero.
    pub fn write_trimmed_number(d: f64, mut precision: u32) -> String {
        if d.is_nan() {
            return "NaN".to_owned();
        }
        if d.is_infinite() {
            return if d.is_sign_negative() {
                "-Inf".to_owned()
            } else {
                "Inf".to_owned()
            };
        }
        if d == 0.0 {
            return "0".to_owned();
        }

        let da = d.abs();
        if da >= 1e+17 || da < 1e-4 {
            format_trimmed_exp(d, precision)
        } else {
            if precision < 4 && da < 1.0 {
                // Adjust precision to avoid rounding small non-zero values to zero
                let higher_prec = (-da.log10().floor()) as u32;
                if higher_prec > precision {
                    precision = higher_prec;
                }
            }
            format_trimmed_fixed(d, precision)
        }
    }

    fn write_ref_with_format(
        &self,
        geometry: GeometryRef<'_>,
        is_formatted: bool,
        writer: &mut Writer,
    ) {
        let decimal_places = if self.rounding_precision == -1 {
            geometry.precision_model().maximum_significant_digits()
        } else {
            self.rounding_precision
        };
        let ctx = WriteContext {
            is_formatted,
            decimal_places,
        };
        self.append_geometry_tagged_text(geometry, OrdinateSet::create_xyzm(), 0, ctx, writer);
    }

    fn append_geometry_tagged_text(
        &self,
        geometry: GeometryRef<'_>,
        check_ordinates: OrdinateSet,
        level: usize,
        ctx: WriteContext,
        writer: &mut Writer,
    ) {
        let mut output_ordinates = OrdinateSet::create_xy();
        if geometry.is_empty() || !self.remove_empty_dimensions {
            let _ = output_ordinates.set_z(geometry.has_z());
            let _ = output_ordinates.set_m(geometry.has_m());
        } else {
            output_ordinates = CheckOrdinatesFilter::check_geometry_ref(geometry, check_ordinates);
        }

        while output_ordinates.size() > self.default_output_dimension {
            if output_ordinates.has_z() && output_ordinates.has_m() {
                let _ = output_ordinates.set_m(false);
            } else {
                let _ = output_ordinates.set_m(false);
                let _ = output_ordinates.set_z(false);
            }
        }

        self.indent(level, ctx, writer);
        match geometry {
            GeometryRef::Point(pt) => {
                self.append_point_tagged_text(pt, output_ordinates, level, ctx, writer);
            }
            GeometryRef::LineString(ls) => {
                self.append_simple_curve_tagged_text(
                    SimpleCurveRef::LineString(ls),
                    output_ordinates,
                    level,
                    ctx,
                    writer,
                );
            }
            GeometryRef::LinearRing(lr) => {
                self.append_simple_curve_tagged_text(
                    SimpleCurveRef::LinearRing(lr),
                    output_ordinates,
                    level,
                    ctx,
                    writer,
                );
            }
            GeometryRef::CircularString(cs) => {
                self.append_simple_curve_tagged_text(
                    SimpleCurveRef::CircularString(cs),
                    output_ordinates,
                    level,
                    ctx,
                    writer,
                );
            }
            GeometryRef::CompoundCurve(cc) => {
                self.append_compound_curve_tagged_text(cc, output_ordinates, level, ctx, writer);
            }
            GeometryRef::Polygon(p) => {
                self.append_surface_tagged_text(
                    SurfaceRef::Polygon(p),
                    output_ordinates,
                    level,
                    ctx,
                    writer,
                );
            }
            GeometryRef::CurvePolygon(cp) => {
                self.append_surface_tagged_text(
                    SurfaceRef::CurvePolygon(cp),
                    output_ordinates,
                    level,
                    ctx,
                    writer,
                );
            }
            GeometryRef::MultiPoint(mp) => {
                self.append_multi_point_tagged_text(mp, output_ordinates, level, ctx, writer);
            }
            GeometryRef::MultiLineString(mls) => {
                self.append_tag(mls.geometry_type(), output_ordinates, writer);
                let curves = mls.iter().map(CurveRef::LineString);
                self.append_multi_curve_iter(
                    mls.num_geometries(),
                    curves,
                    output_ordinates,
                    level,
                    false,
                    ctx,
                    writer,
                );
            }
            GeometryRef::MultiCurve(mc) => {
                self.append_tag(mc.geometry_type(), output_ordinates, writer);
                let curves = mc.iter().map(geos_geom::Curve::as_ref);
                self.append_multi_curve_iter(
                    mc.num_geometries(),
                    curves,
                    output_ordinates,
                    level,
                    false,
                    ctx,
                    writer,
                );
            }
            GeometryRef::MultiPolygon(mp) => {
                self.append_tag(mp.geometry_type(), output_ordinates, writer);
                let surfaces = mp.iter().map(SurfaceRef::Polygon);
                self.append_multi_surface_iter(
                    mp.num_geometries(),
                    surfaces,
                    output_ordinates,
                    level,
                    ctx,
                    writer,
                );
            }
            GeometryRef::MultiSurface(ms) => {
                self.append_tag(ms.geometry_type(), output_ordinates, writer);
                let surfaces = ms.iter().map(geos_geom::Surface::as_ref);
                self.append_multi_surface_iter(
                    ms.num_geometries(),
                    surfaces,
                    output_ordinates,
                    level,
                    ctx,
                    writer,
                );
            }
            GeometryRef::GeometryCollection(gc) => {
                self.append_geometry_collection_tagged_text(
                    gc,
                    output_ordinates,
                    level,
                    ctx,
                    writer,
                );
            }
        }
    }

    fn append_tag(&self, type_name: &str, output_ordinates: OrdinateSet, writer: &mut Writer) {
        writer.write(&type_name.to_ascii_uppercase());
        writer.write(" ");
        self.append_ordinate_text(output_ordinates, writer);
    }

    fn append_ordinate_text(&self, output_ordinates: OrdinateSet, writer: &mut Writer) {
        if self.old_3d {
            if !output_ordinates.has_z() && output_ordinates.has_m() {
                writer.write("M ");
            }
            return;
        }

        let mut write_space = false;
        if output_ordinates.has_z() {
            writer.write("Z");
            write_space = true;
        }
        if output_ordinates.has_m() {
            writer.write("M");
            write_space = true;
        }
        if write_space {
            writer.write(" ");
        }
    }

    fn append_point_tagged_text(
        &self,
        point: &Point,
        output_ordinates: OrdinateSet,
        level: usize,
        ctx: WriteContext,
        writer: &mut Writer,
    ) {
        writer.write("POINT ");
        self.append_ordinate_text(output_ordinates, writer);

        if point.is_empty() {
            writer.write("EMPTY");
        } else {
            self.append_sequence_text(
                point.coordinates_ro(),
                output_ordinates,
                level,
                false,
                ctx,
                writer,
            );
        }
    }

    fn append_simple_curve_tagged_text(
        &self,
        curve: SimpleCurveRef<'_>,
        output_ordinates: OrdinateSet,
        level: usize,
        ctx: WriteContext,
        writer: &mut Writer,
    ) {
        self.append_tag(curve.geometry_type(), output_ordinates, writer);
        self.append_sequence_text(
            curve.coordinates_ro(),
            output_ordinates,
            level,
            false,
            ctx,
            writer,
        );
    }

    fn append_curve_text(
        &self,
        curve: CurveRef<'_>,
        output_ordinates: OrdinateSet,
        level: usize,
        do_indent: bool,
        ctx: WriteContext,
        writer: &mut Writer,
    ) {
        if do_indent {
            self.indent(level, ctx, writer);
        }

        match curve {
            CurveRef::CompoundCurve(cc) => {
                self.append_compound_curve_tagged_text(cc, output_ordinates, level, ctx, writer);
            }
            CurveRef::LineString(ls) => {
                self.append_simple_curve_text(
                    SimpleCurveRef::LineString(ls),
                    output_ordinates,
                    level,
                    false,
                    ctx,
                    writer,
                );
            }
            CurveRef::LinearRing(lr) => {
                self.append_simple_curve_text(
                    SimpleCurveRef::LinearRing(lr),
                    output_ordinates,
                    level,
                    false,
                    ctx,
                    writer,
                );
            }
            CurveRef::CircularString(cs) => {
                self.append_simple_curve_text(
                    SimpleCurveRef::CircularString(cs),
                    output_ordinates,
                    level,
                    false,
                    ctx,
                    writer,
                );
            }
        }
    }

    fn append_simple_curve_text(
        &self,
        curve: SimpleCurveRef<'_>,
        output_ordinates: OrdinateSet,
        level: usize,
        do_indent: bool,
        ctx: WriteContext,
        writer: &mut Writer,
    ) {
        if do_indent {
            self.indent(level, ctx, writer);
        }

        if curve.geometry_type_id() == GeometryTypeId::CircularString {
            self.append_simple_curve_tagged_text(curve, output_ordinates, level, ctx, writer);
        } else {
            self.append_sequence_text(
                curve.coordinates_ro(),
                output_ordinates,
                level,
                false,
                ctx,
                writer,
            );
        }
    }

    fn append_compound_curve_tagged_text(
        &self,
        curve: &CompoundCurve,
        output_ordinates: OrdinateSet,
        level: usize,
        ctx: WriteContext,
        writer: &mut Writer,
    ) {
        writer.write("COMPOUNDCURVE ");
        self.append_ordinate_text(output_ordinates, writer);

        if curve.is_empty() {
            writer.write("EMPTY");
        } else {
            writer.write("(");
            let mut indent_first = false;
            for i in 0..curve.num_curves() {
                if i > 0 {
                    writer.write(", ");
                    indent_first = true;
                }
                if let Some(section) = curve.curve_n(i) {
                    self.append_simple_curve_text(
                        section,
                        output_ordinates,
                        level + usize::from(i > 0),
                        indent_first,
                        ctx,
                        writer,
                    );
                }
            }
            writer.write(")");
        }
    }

    fn append_surface_tagged_text(
        &self,
        surface: SurfaceRef<'_>,
        output_ordinates: OrdinateSet,
        level: usize,
        ctx: WriteContext,
        writer: &mut Writer,
    ) {
        self.append_tag(surface.geometry_type(), output_ordinates, writer);
        self.append_surface_text(surface, output_ordinates, level, false, ctx, writer);
    }

    fn append_surface_text(
        &self,
        surface: SurfaceRef<'_>,
        output_ordinates: OrdinateSet,
        level: usize,
        indent_first: bool,
        ctx: WriteContext,
        writer: &mut Writer,
    ) {
        if surface.is_empty() {
            writer.write("EMPTY");
        } else {
            if indent_first {
                self.indent(level, ctx, writer);
            }
            writer.write("(");
            self.append_curve_text(
                surface.exterior_ring(),
                output_ordinates,
                level,
                false,
                ctx,
                writer,
            );
            for i in 0..surface.num_interior_rings() {
                writer.write(", ");
                if let Some(hole) = surface.interior_ring_n(i) {
                    self.append_curve_text(hole, output_ordinates, level + 1, true, ctx, writer);
                }
            }
            writer.write(")");
        }
    }

    fn append_multi_point_tagged_text(
        &self,
        multi_point: &MultiPoint,
        output_ordinates: OrdinateSet,
        _level: usize,
        ctx: WriteContext,
        writer: &mut Writer,
    ) {
        writer.write("MULTIPOINT ");
        self.append_ordinate_text(output_ordinates, writer);

        let n = multi_point.num_geometries();
        if n == 0 {
            writer.write("EMPTY");
        } else {
            writer.write("(");
            for (i, pt) in multi_point.iter().enumerate() {
                if i > 0 {
                    writer.write(", ");
                }
                let seq = pt.coordinates_ro();
                if seq.is_empty() {
                    writer.write("EMPTY");
                } else {
                    writer.write("(");
                    self.append_coordinate(seq.get_xyzm(0), output_ordinates, ctx, writer);
                    writer.write(")");
                }
            }
            writer.write(")");
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn append_multi_curve_iter<'a>(
        &self,
        n: usize,
        curves: impl Iterator<Item = CurveRef<'a>>,
        output_ordinates: OrdinateSet,
        level: usize,
        indent_first: bool,
        ctx: WriteContext,
        writer: &mut Writer,
    ) {
        if n == 0 {
            writer.write("EMPTY");
        } else {
            let mut level2 = level;
            let mut do_indent = indent_first;
            writer.write("(");
            for (i, curve) in curves.enumerate() {
                if i > 0 {
                    writer.write(", ");
                    level2 = level + 1;
                    do_indent = true;
                }
                self.append_curve_text(curve, output_ordinates, level2, do_indent, ctx, writer);
            }
            writer.write(")");
        }
    }

    fn append_multi_surface_iter<'a>(
        &self,
        n: usize,
        surfaces: impl Iterator<Item = SurfaceRef<'a>>,
        output_ordinates: OrdinateSet,
        level: usize,
        ctx: WriteContext,
        writer: &mut Writer,
    ) {
        if n == 0 {
            writer.write("EMPTY");
        } else {
            let mut level2 = level;
            let mut do_indent = false;
            writer.write("(");
            for (i, surface) in surfaces.enumerate() {
                if i > 0 {
                    writer.write(", ");
                    level2 = level + 1;
                    do_indent = true;
                }
                if surface.geometry_type_id() == GeometryTypeId::Polygon {
                    self.append_surface_text(
                        surface,
                        output_ordinates,
                        level2,
                        do_indent,
                        ctx,
                        writer,
                    );
                } else {
                    self.append_surface_tagged_text(surface, output_ordinates, level2, ctx, writer);
                }
            }
            writer.write(")");
        }
    }

    fn append_geometry_collection_tagged_text(
        &self,
        collection: &GeometryCollection,
        output_ordinates: OrdinateSet,
        level: usize,
        ctx: WriteContext,
        writer: &mut Writer,
    ) {
        writer.write("GEOMETRYCOLLECTION ");
        self.append_ordinate_text(output_ordinates, writer);

        let n = collection.num_geometries();
        if n == 0 {
            writer.write("EMPTY");
        } else {
            let mut level2 = level;
            writer.write("(");
            for (i, geom) in collection.iter().enumerate() {
                if i > 0 {
                    writer.write(", ");
                    level2 = level + 1;
                }
                self.append_geometry_tagged_text(
                    geom.as_ref(),
                    output_ordinates,
                    level2,
                    ctx,
                    writer,
                );
            }
            writer.write(")");
        }
    }

    fn append_sequence_text(
        &self,
        seq: &CoordinateSequence,
        output_ordinates: OrdinateSet,
        level: usize,
        do_indent: bool,
        ctx: WriteContext,
        writer: &mut Writer,
    ) {
        if seq.is_empty() {
            writer.write("EMPTY");
        } else {
            if do_indent {
                self.indent(level, ctx, writer);
            }
            writer.write("(");
            for i in 0..seq.len() {
                if i > 0 {
                    writer.write(", ");
                    if Self::COORDS_PER_LINE > 0 && i % Self::COORDS_PER_LINE == 0 {
                        self.indent(level + 2, ctx, writer);
                    }
                }
                self.append_coordinate(seq.get_xyzm(i), output_ordinates, ctx, writer);
            }
            writer.write(")");
        }
    }

    fn append_coordinate(
        &self,
        coord: CoordinateXYZM,
        output_ordinates: OrdinateSet,
        ctx: WriteContext,
        writer: &mut Writer,
    ) {
        let precision = ctx.decimal_places.max(0) as u32;
        writer.write(&Self::write_number(coord.x, self.trim, precision));
        writer.write(" ");
        writer.write(&Self::write_number(coord.y, self.trim, precision));

        if output_ordinates.has_z() {
            writer.write(" ");
            writer.write(&Self::write_number(coord.z, self.trim, precision));
        }

        if output_ordinates.has_m() {
            writer.write(" ");
            writer.write(&Self::write_number(coord.m, self.trim, precision));
        }
    }

    fn indent(&self, level: usize, ctx: WriteContext, writer: &mut Writer) {
        if !ctx.is_formatted || level == 0 {
            return;
        }
        writer.write("\n");
        let spaces = Self::INDENT * level;
        for _ in 0..spaces {
            writer.write_char(' ');
        }
    }
}

impl Default for WKTWriter {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

#[inline]
fn normalize_zero(d: f64) -> f64 {
    if d == 0.0 {
        0.0
    } else {
        d
    }
}

/// Formats a double with `trim == false` (fixed-point with `precision` decimal places),
/// normalizing `-0.0` to `0.0` and non-finite values to `"NaN"`/`"Inf"`/`"-Inf"`.
fn write_fixed_untrimmed_number(d: f64, precision: u32) -> String {
    if d.is_nan() {
        return "NaN".to_owned();
    }
    if d.is_infinite() {
        return if d.is_sign_negative() {
            "-Inf".to_owned()
        } else {
            "Inf".to_owned()
        };
    }
    let d = normalize_zero(d);
    format!("{d:.prec$}", prec = precision as usize)
}

/// Extracts the shortest round-trip decimal digits and leading-digit exponent (`e_first`)
/// for a strictly positive finite `f64`, equivalent to Ryu `d2d`.
///
/// The exact value represented is `(digits[0].digits[1]...) * 10^e_first`, with no trailing zeros.
fn shortest_decimal_digits(abs_val: f64) -> (Vec<u8>, i32) {
    debug_assert!(abs_val.is_finite() && abs_val > 0.0);
    let s = format!("{abs_val:e}");
    let (mantissa_str, exp_str) = s
        .split_once('e')
        .expect("scientific formatting always contains 'e'");
    let e_first: i32 = exp_str
        .parse()
        .expect("scientific formatting always has valid integer exponent");

    let mut digits = Vec::with_capacity(mantissa_str.len());
    for b in mantissa_str.bytes() {
        if b.is_ascii_digit() {
            digits.push(b - b'0');
        }
    }
    // Trim any unexpected trailing zeros (Rust's Dragonbox already strips them)
    while digits.len() > 1 && *digits.last().unwrap_or(&1) == 0 {
        digits.pop();
    }
    (digits, e_first)
}

/// Rounds `digits` (with leading exponent `e_first`) to at most `keep` significant digits
/// using IEEE-754 round-half-to-even, returning `(rounded_digits, new_e_first)`.
///
/// If `keep == 0`, the value rounds either to `0` (empty vec) or `1 * 10^(e_first + 1)`.
fn round_decimal_digits(digits: &[u8], e_first: i32, keep: usize) -> (Vec<u8>, i32) {
    if keep >= digits.len() {
        return (digits.to_vec(), e_first);
    }

    let next = digits[keep];
    let has_tail = digits[keep + 1..].iter().any(|&d| d != 0);
    let prev_odd = keep > 0 && (digits[keep - 1] % 2 == 1);
    let round_up = next > 5 || (next == 5 && (has_tail || prev_odd));

    let mut out = digits[..keep].to_vec();
    let mut new_e = e_first;

    if round_up {
        let mut carry = true;
        for d in out.iter_mut().rev() {
            if *d < 9 {
                *d += 1;
                carry = false;
                break;
            }
            *d = 0;
        }
        if carry {
            out.insert(0, 1);
            new_e += 1;
        }
    }

    // Strip trailing zeros
    while out.len() > 1 && *out.last().unwrap_or(&1) == 0 {
        out.pop();
    }
    if out.iter().all(|&d| d == 0) {
        out.clear();
    }
    (out, new_e)
}

/// Trimmed positional formatting (`geos_d2sfixed_buffered_n` equivalent) for finite non-zero `d`.
fn format_trimmed_fixed(d: f64, precision: u32) -> String {
    let negative = d.is_sign_negative();
    let (mut digits, mut e_first) = shortest_decimal_digits(d.abs());

    // Value is digits[0..len] * 10^exp where exp = e_first - (len - 1)
    let exp = i64::from(e_first) - (digits.len() as i64 - 1);
    if exp < 0 {
        let frac_digits = (-exp) as u64;
        if frac_digits > u64::from(precision) {
            let keep_i64 = i64::from(e_first) + 1 + i64::from(precision);
            if keep_i64 < 0 {
                return "0".to_owned();
            }
            let (rounded, new_e) = round_decimal_digits(&digits, e_first, keep_i64 as usize);
            if rounded.is_empty() {
                return "0".to_owned();
            }
            digits = rounded;
            e_first = new_e;
        }
    }

    // Strip trailing zeros in case rounding left any
    while digits.len() > 1 && *digits.last().unwrap_or(&1) == 0 {
        digits.pop();
    }
    if digits.is_empty() || digits.iter().all(|&x| x == 0) {
        return "0".to_owned();
    }

    let mut out = String::with_capacity(28);
    if negative {
        out.push('-');
    }

    let point_pos = i64::from(e_first) + 1;
    let n = digits.len() as i64;
    if point_pos >= n {
        // Pure integer: emit digits followed by (point_pos - n) trailing zeros
        for &dig in &digits {
            out.push((b'0' + dig) as char);
        }
        for _ in 0..(point_pos - n) {
            out.push('0');
        }
    } else if point_pos > 0 {
        // Mixed integer and fractional parts
        let split = point_pos as usize;
        for &dig in &digits[..split] {
            out.push((b'0' + dig) as char);
        }
        out.push('.');
        for &dig in &digits[split..] {
            out.push((b'0' + dig) as char);
        }
    } else {
        // Strictly < 1: "0." + (-point_pos) zeros + digits
        out.push_str("0.");
        for _ in 0..(-point_pos) {
            out.push('0');
        }
        for &dig in &digits {
            out.push((b'0' + dig) as char);
        }
    }

    out
}

/// Trimmed scientific formatting (`geos_d2sexp_buffered_n` equivalent) for finite non-zero `d`.
fn format_trimmed_exp(d: f64, precision: u32) -> String {
    let negative = d.is_sign_negative();
    let (digits_raw, e_raw) = shortest_decimal_digits(d.abs());
    let max_digits = (precision as usize).saturating_add(1);
    let (digits, e_first) = if digits_raw.len() > max_digits {
        round_decimal_digits(&digits_raw, e_raw, max_digits)
    } else {
        (digits_raw, e_raw)
    };

    if digits.is_empty() {
        return "0".to_owned();
    }

    let mut out = String::with_capacity(28);
    if negative {
        out.push('-');
    }
    out.push((b'0' + digits[0]) as char);
    if digits.len() > 1 {
        out.push('.');
        for &dig in &digits[1..] {
            out.push((b'0' + dig) as char);
        }
    }
    out.push('e');
    if e_first < 0 {
        out.push('-');
        let abs_e = e_first.unsigned_abs();
        if abs_e < 10 {
            out.push('0');
        }
        let _ = write!(out, "{abs_e}");
    } else {
        out.push('+');
        if e_first < 10 {
            out.push('0');
        }
        let _ = write!(out, "{e_first}");
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::wkt::WKTReader;
    use geos_core::{CoordinateXY, CoordinateXYZM, PrecisionModel};
    use geos_geom::GeometryFactory;

    #[test]
    fn write_all_13_geometry_types_roundtrip() {
        let reader = WKTReader::new();
        let writer = WKTWriter::new();

        let cases = [
            "POINT (1 2)",
            "POINT EMPTY",
            "POINT Z (1 2 3)",
            "POINT M (1 2 4)",
            "POINT ZM (1 2 3 4)",
            "POINT Z EMPTY",
            "POINT M EMPTY",
            "POINT ZM EMPTY",
            "LINESTRING (0 0, 1 1, 2 0)",
            "LINESTRING EMPTY",
            "LINESTRING Z (0 0 1, 1 1 2)",
            "LINEARRING (0 0, 1 0, 1 1, 0 0)",
            "LINEARRING EMPTY",
            "POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0), (2 2, 2 8, 8 8, 8 2, 2 2))",
            "POLYGON EMPTY",
            "POLYGON ZM EMPTY",
            "MULTIPOINT ((0 0), (1 1))",
            "MULTIPOINT (EMPTY, (1 1))",
            "MULTIPOINT EMPTY",
            "MULTILINESTRING ((0 0, 1 1), (2 2, 3 3))",
            "MULTILINESTRING EMPTY",
            "MULTIPOLYGON (((0 0, 4 0, 4 4, 0 4, 0 0)), ((10 10, 14 10, 14 14, 10 14, 10 10)))",
            "MULTIPOLYGON EMPTY",
            "GEOMETRYCOLLECTION (POINT (1 2), LINESTRING (0 0, 1 1))",
            "GEOMETRYCOLLECTION EMPTY",
            "CIRCULARSTRING (0 0, 1 1, 2 0)",
            "CIRCULARSTRING EMPTY",
            "COMPOUNDCURVE ((0 0, 1 0), CIRCULARSTRING (1 0, 2 1, 3 0))",
            "COMPOUNDCURVE EMPTY",
            "CURVEPOLYGON (CIRCULARSTRING (0 0, 4 0, 4 4, 0 4, 0 0), (1 1, 3 1, 3 3, 1 3, 1 1))",
            "CURVEPOLYGON EMPTY",
            "MULTICURVE ((0 0, 5 5), CIRCULARSTRING (4 0, 4 4, 8 4), COMPOUNDCURVE ((0 0, 1 0), CIRCULARSTRING (1 0, 2 1, 3 0)))",
            "MULTICURVE EMPTY",
            "MULTISURFACE (((0 0, 4 0, 4 4, 0 4, 0 0)), CURVEPOLYGON (CIRCULARSTRING (10 0, 14 0, 14 4, 10 4, 10 0)))",
            "MULTISURFACE EMPTY",
        ];

        for expected in cases {
            let geom = reader.read(expected).unwrap();
            let actual = writer.write(&geom);
            assert_eq!(actual, expected);
        }
    }

    #[test]
    fn write_number_trimmed_untrimmed_special_and_negative_zero() {
        // -0.0 normalization
        assert_eq!(WKTWriter::write_number(-0.0, true, 16), "0");
        assert_eq!(WKTWriter::write_number(0.0, true, 16), "0");
        assert_eq!(WKTWriter::write_number(-0.0, false, 2), "0.00");
        assert_eq!(WKTWriter::write_number(-0.0, false, 0), "0");

        // Special IEEE-754 values
        assert_eq!(WKTWriter::write_number(f64::NAN, true, 16), "NaN");
        assert_eq!(WKTWriter::write_number(f64::INFINITY, true, 16), "Inf");
        assert_eq!(WKTWriter::write_number(f64::NEG_INFINITY, true, 16), "-Inf");
        assert_eq!(WKTWriter::write_number(f64::NAN, false, 2), "NaN");
        assert_eq!(WKTWriter::write_number(f64::INFINITY, false, 2), "Inf");
        assert_eq!(WKTWriter::write_number(f64::NEG_INFINITY, false, 2), "-Inf");

        // Clean shortest decimal (no binary64 artifact tails)
        assert_eq!(WKTWriter::write_number(123.456, true, 16), "123.456");
        assert_eq!(WKTWriter::write_number(0.1, true, 16), "0.1");
        assert_eq!(WKTWriter::write_number(0.1 + 0.2, true, 16), "0.3");
        assert_eq!(WKTWriter::write_number(1200.0, true, 16), "1200");
        assert_eq!(WKTWriter::write_number(-10.5, true, 16), "-10.5");

        // Rounding precision with trim=true
        assert_eq!(WKTWriter::write_number(1.23456, true, 2), "1.23");
        assert_eq!(WKTWriter::write_number(1.23556, true, 2), "1.24");
        assert_eq!(WKTWriter::write_number(1.999, true, 2), "2");
        assert_eq!(WKTWriter::write_number(9.999, true, 2), "10");
        assert_eq!(WKTWriter::write_number(0.999, true, 2), "1");
        assert_eq!(WKTWriter::write_number(0.125, true, 2), "0.12");
        assert_eq!(WKTWriter::write_number(0.375, true, 2), "0.38");

        // Precision adjustment for 1e-4 <= |d| < 1 when precision < 4
        assert_eq!(WKTWriter::write_number(0.0005, true, 1), "0.0005");
        assert_eq!(WKTWriter::write_number(0.0001, true, 0), "0.0001");
        assert_eq!(WKTWriter::write_number(0.005, true, 1), "0.005");

        // Scientific notation thresholds (< 1e-4 and >= 1e+17)
        assert_eq!(WKTWriter::write_number(1e-4, true, 16), "0.0001");
        assert_eq!(WKTWriter::write_number(1e-5, true, 16), "1e-05");
        assert_eq!(WKTWriter::write_number(-1.25e-5, true, 16), "-1.25e-05");
        assert_eq!(WKTWriter::write_number(1.23456e-5, true, 3), "1.235e-05");
        assert_eq!(WKTWriter::write_number(1e+17, true, 16), "1e+17");
        assert_eq!(WKTWriter::write_number(1.5e+17, true, 16), "1.5e+17");
        assert_eq!(WKTWriter::write_number(1e+100, true, 16), "1e+100");
        assert_eq!(WKTWriter::write_number(1e-100, true, 16), "1e-100");

        // Untrimmed fixed-point
        assert_eq!(WKTWriter::write_number(1.5, false, 4), "1.5000");
        assert_eq!(WKTWriter::write_number(1.23456, false, 2), "1.23");
    }

    #[test]
    fn write_options_old3d_output_dim_precision_trim_and_remove_empty_dims() {
        let reader = WKTReader::new();
        let mut writer = WKTWriter::new();

        // Output dimension validation
        assert!(writer.set_output_dimension(1).is_err());
        assert!(writer.set_output_dimension(5).is_err());
        assert_eq!(writer.output_dimension(), 4);

        let pt_xyzm = reader.read("POINT ZM (1 2 3 4)").unwrap();
        assert_eq!(writer.write(&pt_xyzm), "POINT ZM (1 2 3 4)");

        writer.set_output_dimension(3).unwrap();
        assert_eq!(writer.write(&pt_xyzm), "POINT Z (1 2 3)");

        let pt_xym = reader.read("POINT M (1 2 4)").unwrap();
        assert_eq!(writer.write(&pt_xym), "POINT M (1 2 4)");

        writer.set_output_dimension(2).unwrap();
        assert_eq!(writer.write(&pt_xyzm), "POINT (1 2)");
        assert_eq!(writer.write(&pt_xym), "POINT (1 2)");

        // Old3D mode
        writer.set_output_dimension(4).unwrap();
        writer.set_old_3d(true);
        assert_eq!(writer.write(&pt_xyzm), "POINT (1 2 3 4)");
        let pt_xyz = reader.read("POINT Z (1 2 3)").unwrap();
        assert_eq!(writer.write(&pt_xyz), "POINT (1 2 3)");
        // XYM keeps M tag even in old3D
        assert_eq!(writer.write(&pt_xym), "POINT M (1 2 4)");

        // removeEmptyDimensions
        let gf = GeometryFactory::new();
        let nan_z_seq =
            CoordinateSequence::from_xyzm(&[CoordinateXYZM::new(1.0, 2.0, f64::NAN, 5.0)]);
        let pt_nan_z: Geometry = gf.create_point_from_sequence(nan_z_seq).unwrap().into();
        let mut w_clean = WKTWriter::new();
        assert_eq!(w_clean.write(&pt_nan_z), "POINT ZM (1 2 NaN 5)");
        w_clean.set_remove_empty_dimensions(true);
        assert_eq!(w_clean.write(&pt_nan_z), "POINT M (1 2 5)");

        // Empty geometry keeps declared dimensions even when removeEmptyDimensions is true
        let pt_z_empty = reader.read("POINT Z EMPTY").unwrap();
        assert_eq!(w_clean.write(&pt_z_empty), "POINT Z EMPTY");

        // PrecisionModel-derived precision (Fixed scale 100 -> 2 digits)
        let fixed_gf = GeometryFactory::with_precision_model(PrecisionModel::fixed(100.0));
        let fixed_pt: Geometry = fixed_gf
            .create_point_xy(CoordinateXY::new(1.23, 4.5))
            .into();
        let mut w_fixed = WKTWriter::new();
        w_fixed.set_trim(false);
        assert_eq!(w_fixed.write(&fixed_pt), "POINT (1.23 4.50)");
        w_fixed.set_rounding_precision(3);
        assert_eq!(w_fixed.write(&fixed_pt), "POINT (1.230 4.500)");
        w_fixed.set_rounding_precision(-5); // clamps to -1
        assert_eq!(w_fixed.rounding_precision(), -1);
        assert_eq!(w_fixed.write(&fixed_pt), "POINT (1.23 4.50)");
    }

    #[test]
    fn write_formatted_indents_and_roundtrips() {
        let reader = WKTReader::new();
        let writer = WKTWriter::new();

        let poly = reader
            .read("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0), (2 2, 2 8, 8 8, 8 2, 2 2))")
            .unwrap();
        let formatted = writer.write_formatted(&poly);
        assert!(formatted.contains('\n'));
        assert_eq!(
            formatted,
            "POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0), \n  (2 2, 2 8, 8 8, 8 2, 2 2))"
        );
        // Round-trip formatted WKT back through WKTReader
        let reparsed = reader.read(&formatted).unwrap();
        assert!(poly.equals_identical(&reparsed));

        // 12-vertex line wraps at COORDS_PER_LINE (10)
        let long_line = reader
            .read("LINESTRING (0 0, 1 0, 2 0, 3 0, 4 0, 5 0, 6 0, 7 0, 8 0, 9 0, 10 0, 11 0)")
            .unwrap();
        let formatted_line = writer.write_formatted(&long_line);
        assert!(formatted_line.contains("\n    10 0, 11 0)"));
        assert!(long_line.equals_identical(&reader.read(&formatted_line).unwrap()));
    }

    #[test]
    fn static_helpers_to_point_and_to_line_string() {
        assert_eq!(
            WKTWriter::to_point_xy(CoordinateXY::new(-0.0, 2.5)),
            "POINT (0 2.5 )"
        );
        assert_eq!(
            WKTWriter::to_point(Coordinate::new_xyz(1.0, 2.0, 3.0)),
            "POINT (1 2 )"
        );
        assert_eq!(
            WKTWriter::to_line_string_xy(CoordinateXY::new(0.0, 0.0), CoordinateXY::new(3.0, 4.0)),
            "LINESTRING (0 0, 3 4)"
        );
        let empty = CoordinateSequence::xy(0);
        assert_eq!(WKTWriter::to_line_string(&empty), "LINESTRING EMPTY");
        let seq = CoordinateSequence::from_xy(&[
            CoordinateXY::new(1.0, 2.0),
            CoordinateXY::new(3.0, 4.0),
        ]);
        assert_eq!(WKTWriter::to_line_string(&seq), "LINESTRING (1 2, 3 4)");
    }

    #[test]
    fn write_negative_zero_and_special_values_roundtrip() {
        let reader = WKTReader::new();
        let writer = WKTWriter::new();

        let p_neg_zero = reader.read("POINT (-0.0 -0)").unwrap();
        assert_eq!(writer.write(&p_neg_zero), "POINT (0 0)");

        let p_special = reader.read("POINT Z (Inf -Inf NaN)").unwrap();
        assert_eq!(writer.write(&p_special), "POINT Z (Inf -Inf NaN)");

        // CompoundCurve inside CurvePolygon round-trips cleanly
        let cp = reader
            .read("CURVEPOLYGON (COMPOUNDCURVE (CIRCULARSTRING (0 0, 1 1, 2 0), (2 0, 0 0)))")
            .unwrap();
        assert_eq!(
            writer.write(&cp),
            "CURVEPOLYGON (COMPOUNDCURVE (CIRCULARSTRING (0 0, 1 1, 2 0), (2 0, 0 0)))"
        );
    }
}
