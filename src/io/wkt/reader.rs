//! Well-Known Text (WKT) parser mirroring `geos::io::WKTReader`.
//!
//! Ports `include/geos/io/WKTReader.h` and `src/io/WKTReader.cpp` with exact GEOS 3.15.1
//! semantics across all 13 geometry types (`Point`, `LineString`, `LinearRing`, `Polygon`,
//! `MultiPoint`, `MultiLineString`, `MultiPolygon`, `GeometryCollection`, `CircularString`,
//! `CompoundCurve`, `CurvePolygon`, `MultiCurve`, `MultiSurface`) in 2D, Z, M, ZM, and EMPTY
//! forms, including `fix_structure` ring auto-closing and the nesting depth limit of 100.

use crate::core::{CoordinateSequence, CoordinateXYZM, GeosError, GeosResult};
use crate::geom::{
    CircularString, CompoundCurve, Curve, CurvePolygon, Geometry, GeometryCollection,
    GeometryFactory, GeometryTypeId, LineString, LinearRing, MultiCurve, MultiLineString,
    MultiPoint, MultiPolygon, MultiSurface, Point, Polygon, SimpleCurve, Surface,
};

use crate::io::ordinates::OrdinateSet;
use crate::io::tokenizer::{StringTokenizer, Token, TokenType};

/// Maximum permitted nesting depth for tagged WKT geometries (`MAX_PARSE_DEPTH = 100`).
pub const MAX_PARSE_DEPTH: usize = 100;

/// Well-Known Text (WKT) parser producing [`Geometry`] values.
///
/// Mirrors `geos::io::WKTReader`. Immutable during parsing (`&self`), free of global
/// mutable state, and safe to share across threads.
#[derive(Debug, Clone)]
pub struct WktReader {
    geometry_factory: GeometryFactory,
    fix_structure: bool,
}

impl WktReader {
    /// Creates a `WktReader` using the default [`GeometryFactory`] (floating precision, SRID 0).
    #[inline]
    pub const fn new() -> Self {
        Self {
            geometry_factory: GeometryFactory::new(),
            fix_structure: false,
        }
    }

    /// Creates a `WktReader` using the supplied [`GeometryFactory`].
    #[inline]
    pub const fn with_factory(geometry_factory: GeometryFactory) -> Self {
        Self {
            geometry_factory,
            fix_structure: false,
        }
    }

    /// Enables or disables automatic structural repair (such as closing unclosed linear rings).
    #[inline]
    pub fn set_fix_structure(&mut self, do_fix_structure: bool) {
        self.fix_structure = do_fix_structure;
    }

    /// Builder-style setter enabling or disabling automatic structural repair.
    #[inline]
    #[must_use]
    pub const fn with_fix_structure(mut self, do_fix_structure: bool) -> Self {
        self.fix_structure = do_fix_structure;
        self
    }

    /// Returns whether automatic structural repair is enabled.
    #[inline]
    pub const fn fix_structure(&self) -> bool {
        self.fix_structure
    }

    /// Returns the [`GeometryFactory`] used by this reader.
    #[inline]
    pub const fn factory(&self) -> &GeometryFactory {
        &self.geometry_factory
    }

    /// Parses a WKT string into a [`Geometry`].
    ///
    /// Returns [`GeosError::Parse`] on syntax errors, mismatched dimensions, trailing text,
    /// or nesting exceeding the maximum parse depth (100), and [`GeosError::IllegalArgument`] on
    /// structurally invalid geometries (e.g., unclosed rings when `fix_structure` is `false`).
    pub fn read(&self, well_known_text: &str) -> GeosResult<Geometry> {
        let mut tokenizer = StringTokenizer::new(well_known_text);
        let mut ordinate_flags = OrdinateSet::create_xy();
        let ret = self.read_geometry_tagged_text(&mut tokenizer, &mut ordinate_flags, None, 0)?;

        if tokenizer.peek_next_token() != TokenType::Eof {
            tokenizer.next_token();
            return Err(GeosError::parse("Unexpected text after end of geometry"));
        }

        Ok(ret)
    }

    /// Parses a parenthesized WKT coordinate list (or `EMPTY`) into a [`CoordinateSequence`].
    ///
    /// Mirrors `WktReader::readCoordinates`.
    pub fn read_coordinates(&self, well_known_text: &str) -> GeosResult<CoordinateSequence> {
        let mut tokenizer = StringTokenizer::new(well_known_text);
        let mut ordinate_flags = OrdinateSet::create_xy();
        let ret = self.get_coordinates(&mut tokenizer, &mut ordinate_flags)?;

        if tokenizer.peek_next_token() != TokenType::Eof {
            tokenizer.next_token();
            return Err(GeosError::parse("Unexpected text after end of geometry"));
        }

        Ok(ret)
    }

    fn get_coordinates(
        &self,
        tokenizer: &mut StringTokenizer<'_>,
        ordinate_flags: &mut OrdinateSet,
    ) -> GeosResult<CoordinateSequence> {
        let next_token = Self::get_next_empty_or_opener(tokenizer, ordinate_flags)?;
        if next_token == "EMPTY" {
            return Ok(CoordinateSequence::with_zm(
                0,
                ordinate_flags.has_z(),
                ordinate_flags.has_m(),
            ));
        }

        let mut coord = CoordinateXYZM::new(0.0, 0.0, f64::NAN, f64::NAN);
        self.get_precise_coordinate(tokenizer, ordinate_flags, &mut coord)?;

        let mut coordinates =
            CoordinateSequence::with_zm(0, ordinate_flags.has_z(), ordinate_flags.has_m());
        coordinates.push(coord);

        let mut next_token = Self::get_next_closer_or_comma(tokenizer)?;
        while next_token == "," {
            coord = CoordinateXYZM::new(0.0, 0.0, f64::NAN, f64::NAN);
            self.get_precise_coordinate(tokenizer, ordinate_flags, &mut coord)?;
            coordinates.push(coord);
            next_token = Self::get_next_closer_or_comma(tokenizer)?;
        }

        Ok(coordinates)
    }

    fn get_precise_coordinate(
        &self,
        tokenizer: &mut StringTokenizer<'_>,
        ordinate_flags: &mut OrdinateSet,
        coord: &mut CoordinateXYZM,
    ) -> GeosResult<()> {
        coord.x = Self::get_next_number(tokenizer)?;
        coord.y = Self::get_next_number(tokenizer)?;

        // Check for undeclared Z dimension
        if ordinate_flags.changes_allowed() && Self::is_number_next(tokenizer) {
            ordinate_flags.set_z(true)?;
        }

        if ordinate_flags.has_z() {
            coord.z = Self::get_next_number(tokenizer)?;
        }

        // Check for undeclared M dimension
        if ordinate_flags.changes_allowed()
            && ordinate_flags.has_z()
            && Self::is_number_next(tokenizer)
        {
            ordinate_flags.set_m(true)?;
        }

        if ordinate_flags.has_m() {
            coord.m = Self::get_next_number(tokenizer)?;
        }

        // First coordinate read; future coordinates must be consistent
        ordinate_flags.set_changes_allowed(false);

        self.geometry_factory
            .precision_model()
            .make_precise_coord(coord);
        Ok(())
    }

    #[inline]
    fn is_number_next(tokenizer: &StringTokenizer<'_>) -> bool {
        tokenizer.peek_next_token() == TokenType::Number
    }

    fn get_next_number(tokenizer: &mut StringTokenizer<'_>) -> GeosResult<f64> {
        match tokenizer.read_token() {
            Token::Eof => Err(GeosError::parse(
                "Expected number but encountered end of stream",
            )),
            Token::Eol => Err(GeosError::parse(
                "Expected number but encountered end of line",
            )),
            Token::Number(n) => Ok(n),
            Token::Word(w) => Err(GeosError::parse_with_var(
                "Expected number but encountered word",
                w,
            )),
            Token::LParen => Err(GeosError::parse("Expected number but encountered '('")),
            Token::RParen => Err(GeosError::parse("Expected number but encountered ')'")),
            Token::Comma => Err(GeosError::parse("Expected number but encountered ','")),
        }
    }

    fn is_type_name(ty: &str, type_name: &str) -> bool {
        matches!(ty.strip_prefix(type_name), Some("" | "Z" | "M" | "ZM"))
    }

    fn read_ordinate_flags(s: &str, ordinate_flags: &mut OrdinateSet) -> GeosResult<()> {
        if s.ends_with("ZM") {
            ordinate_flags.set_m(true)?;
            ordinate_flags.set_z(true)?;
            ordinate_flags.set_changes_allowed(false);
        } else if s.ends_with('M') {
            ordinate_flags.set_m(true)?;
            ordinate_flags.set_changes_allowed(false);
        } else if s.ends_with('Z') {
            ordinate_flags.set_z(true)?;
            ordinate_flags.set_changes_allowed(false);
        }
        Ok(())
    }

    fn get_next_empty_or_opener(
        tokenizer: &mut StringTokenizer<'_>,
        ordinate_flags: &mut OrdinateSet,
    ) -> GeosResult<String> {
        let changes_allowed = ordinate_flags.changes_allowed();
        let mut next_word = Self::get_next_word(tokenizer)?;
        let mut flags_modified = false;

        // Skip the Z, M or ZM of an SF1.2 3/4 dim coordinate.
        if next_word == "ZM" {
            if !changes_allowed {
                return Err(GeosError::parse(
                    "'ZM' found but 'ZM' or 'Z' or 'M' has been specified in previous type",
                ));
            }
            ordinate_flags.set_z(true)?;
            ordinate_flags.set_m(true)?;
            flags_modified = true;
            next_word = Self::get_next_word(tokenizer)?;
        } else {
            if next_word == "Z" {
                if !changes_allowed {
                    return Err(GeosError::parse(
                        "'Z' found but 'ZM' or 'Z' or 'M' has been specified in previous type",
                    ));
                }
                ordinate_flags.set_z(true)?;
                flags_modified = true;
                next_word = Self::get_next_word(tokenizer)?;
            }

            if next_word == "M" {
                if !changes_allowed || flags_modified {
                    return Err(GeosError::parse(
                        "'M' found but 'ZM' or 'Z' or 'M' has been specified previously",
                    ));
                }
                ordinate_flags.set_m(true)?;
                flags_modified = true;
                next_word = Self::get_next_word(tokenizer)?;
            }
        }

        if flags_modified {
            ordinate_flags.set_changes_allowed(false);
        }

        if next_word == "EMPTY" || next_word == "(" {
            Ok(next_word)
        } else {
            Err(GeosError::parse_with_var(
                "Expected 'Z', 'M', 'ZM', 'EMPTY' or '(' but encountered ",
                &next_word,
            ))
        }
    }

    fn get_next_closer_or_comma(tokenizer: &mut StringTokenizer<'_>) -> GeosResult<String> {
        let next_word = Self::get_next_word(tokenizer)?;
        if next_word == "," || next_word == ")" {
            Ok(next_word)
        } else {
            Err(GeosError::parse_with_var(
                "Expected ')' or ',' but encountered",
                &next_word,
            ))
        }
    }

    fn get_next_word(tokenizer: &mut StringTokenizer<'_>) -> GeosResult<String> {
        match tokenizer.read_token() {
            Token::Eof => Err(GeosError::parse(
                "Expected word but encountered end of stream",
            )),
            Token::Eol => Err(GeosError::parse(
                "Expected word but encountered end of line",
            )),
            Token::Number(n) => Err(GeosError::parse_with_num(
                "Expected word but encountered number",
                n,
            )),
            Token::Word(w) => Ok(w.to_ascii_uppercase()),
            Token::LParen => Ok("(".to_owned()),
            Token::RParen => Ok(")".to_owned()),
            Token::Comma => Ok(",".to_owned()),
        }
    }

    fn read_geometry_tagged_text(
        &self,
        tokenizer: &mut StringTokenizer<'_>,
        ordinate_flags: &mut OrdinateSet,
        empty_type: Option<GeometryTypeId>,
        parse_depth: usize,
    ) -> GeosResult<Geometry> {
        if parse_depth >= MAX_PARSE_DEPTH {
            return Err(GeosError::parse(
                "Input geometry exceeds nesting depth limit",
            ));
        }
        let next_depth = parse_depth + 1;

        let ty = Self::get_next_word(tokenizer)?;
        let orig_flags = *ordinate_flags;

        let mut new_flags = OrdinateSet::create_xy();
        if ty == "EMPTY" {
            new_flags = orig_flags;
        } else {
            Self::read_ordinate_flags(&ty, &mut new_flags)?;
        }

        let geom = if Self::is_type_name(&ty, "POINT") {
            Geometry::Point(self.read_point_text(tokenizer, &mut new_flags)?)
        } else if Self::is_type_name(&ty, "LINESTRING") {
            Geometry::LineString(self.read_line_string_text(tokenizer, &mut new_flags)?)
        } else if Self::is_type_name(&ty, "LINEARRING") {
            Geometry::LinearRing(self.read_linear_ring_text(tokenizer, &mut new_flags)?)
        } else if Self::is_type_name(&ty, "CIRCULARSTRING") {
            Geometry::CircularString(self.read_circular_string_text(tokenizer, &mut new_flags)?)
        } else if Self::is_type_name(&ty, "COMPOUNDCURVE") {
            Geometry::CompoundCurve(self.read_compound_curve_text(
                tokenizer,
                &mut new_flags,
                next_depth,
            )?)
        } else if Self::is_type_name(&ty, "POLYGON") {
            Geometry::Polygon(self.read_polygon_text(tokenizer, &mut new_flags)?)
        } else if Self::is_type_name(&ty, "CURVEPOLYGON") {
            Geometry::CurvePolygon(self.read_curve_polygon_text(
                tokenizer,
                &mut new_flags,
                next_depth,
            )?)
        } else if Self::is_type_name(&ty, "MULTIPOINT") {
            Geometry::MultiPoint(self.read_multi_point_text(tokenizer, &mut new_flags)?)
        } else if Self::is_type_name(&ty, "MULTILINESTRING") {
            Geometry::MultiLineString(self.read_multi_line_string_text(tokenizer, &mut new_flags)?)
        } else if Self::is_type_name(&ty, "MULTICURVE") {
            Geometry::MultiCurve(self.read_multi_curve_text(
                tokenizer,
                &mut new_flags,
                next_depth,
            )?)
        } else if Self::is_type_name(&ty, "MULTIPOLYGON") {
            Geometry::MultiPolygon(self.read_multi_polygon_text(tokenizer, &mut new_flags)?)
        } else if Self::is_type_name(&ty, "MULTISURFACE") {
            Geometry::MultiSurface(self.read_multi_surface_text(
                tokenizer,
                &mut new_flags,
                next_depth,
            )?)
        } else if Self::is_type_name(&ty, "GEOMETRYCOLLECTION") {
            Geometry::GeometryCollection(self.read_geometry_collection_text(
                tokenizer,
                &mut new_flags,
                next_depth,
            )?)
        } else if ty == "EMPTY" {
            if let Some(empty_id) = empty_type {
                return self.geometry_factory.create_empty_geometry(
                    empty_id,
                    new_flags.has_z(),
                    new_flags.has_m(),
                );
            }
            return Err(GeosError::parse_with_var("Unknown type", &ty));
        } else {
            return Err(GeosError::parse_with_var("Unknown type", &ty));
        };

        if !orig_flags.changes_allowed() && new_flags != orig_flags {
            return Err(GeosError::parse("Cannot mix dimensionality in a geometry."));
        }

        Ok(geom)
    }

    fn read_point_text(
        &self,
        tokenizer: &mut StringTokenizer<'_>,
        ordinate_flags: &mut OrdinateSet,
    ) -> GeosResult<Point> {
        let coords = self.get_coordinates(tokenizer, ordinate_flags)?;
        self.geometry_factory.create_point_from_sequence(coords)
    }

    fn read_line_string_text(
        &self,
        tokenizer: &mut StringTokenizer<'_>,
        ordinate_flags: &mut OrdinateSet,
    ) -> GeosResult<LineString> {
        let coords = self.get_coordinates(tokenizer, ordinate_flags)?;
        self.geometry_factory.create_line_string(coords)
    }

    fn read_linear_ring_text(
        &self,
        tokenizer: &mut StringTokenizer<'_>,
        ordinate_flags: &mut OrdinateSet,
    ) -> GeosResult<LinearRing> {
        let mut coords = self.get_coordinates(tokenizer, ordinate_flags)?;
        if self.fix_structure && !coords.is_ring() {
            coords.close_ring(false);
        }
        self.geometry_factory.create_linear_ring(coords)
    }

    fn read_circular_string_text(
        &self,
        tokenizer: &mut StringTokenizer<'_>,
        ordinate_flags: &mut OrdinateSet,
    ) -> GeosResult<CircularString> {
        let coords = self.get_coordinates(tokenizer, ordinate_flags)?;
        self.geometry_factory.create_circular_string(coords)
    }

    fn read_curve_text(
        &self,
        tokenizer: &mut StringTokenizer<'_>,
        ordinate_flags: &mut OrdinateSet,
        parse_depth: usize,
    ) -> GeosResult<Curve> {
        if tokenizer.peek_next_token() == TokenType::LParen {
            return Ok(Curve::LineString(
                self.read_line_string_text(tokenizer, ordinate_flags)?,
            ));
        }

        let component = self.read_geometry_tagged_text(
            tokenizer,
            ordinate_flags,
            Some(GeometryTypeId::LineString),
            parse_depth,
        )?;
        match component {
            Geometry::LineString(g) => Ok(Curve::LineString(g)),
            Geometry::LinearRing(g) => Ok(Curve::LinearRing(g)),
            Geometry::CircularString(g) => Ok(Curve::CircularString(g)),
            Geometry::CompoundCurve(g) => Ok(Curve::CompoundCurve(g)),
            other => Err(GeosError::parse(format!(
                "Expected LINESTRING/CIRCULARSTRING/COMPOUNDCURVE but got {}",
                other.geometry_type()
            ))),
        }
    }

    fn read_surface_text(
        &self,
        tokenizer: &mut StringTokenizer<'_>,
        ordinate_flags: &mut OrdinateSet,
        parse_depth: usize,
    ) -> GeosResult<Surface> {
        if tokenizer.peek_next_token() == TokenType::LParen {
            return Ok(Surface::Polygon(
                self.read_polygon_text(tokenizer, ordinate_flags)?,
            ));
        }

        let component = self.read_geometry_tagged_text(
            tokenizer,
            ordinate_flags,
            Some(GeometryTypeId::Polygon),
            parse_depth,
        )?;
        match component {
            Geometry::Polygon(g) => Ok(Surface::Polygon(g)),
            Geometry::CurvePolygon(g) => Ok(Surface::CurvePolygon(g)),
            other => Err(GeosError::parse(format!(
                "Expected POLYGON or CURVEPOLYGON but got {}",
                other.geometry_type()
            ))),
        }
    }

    fn read_compound_curve_text(
        &self,
        tokenizer: &mut StringTokenizer<'_>,
        ordinate_flags: &mut OrdinateSet,
        parse_depth: usize,
    ) -> GeosResult<CompoundCurve> {
        let mut next_token = Self::get_next_empty_or_opener(tokenizer, ordinate_flags)?;
        if next_token == "EMPTY" {
            return Ok(self.geometry_factory.create_empty_compound_curve());
        }

        let mut curves = Vec::new();
        loop {
            let curve = self.read_curve_text(tokenizer, ordinate_flags, parse_depth)?;
            match curve {
                Curve::LineString(g) => curves.push(SimpleCurve::LineString(g)),
                Curve::LinearRing(g) => curves.push(SimpleCurve::LinearRing(g)),
                Curve::CircularString(g) => curves.push(SimpleCurve::CircularString(g)),
                Curve::CompoundCurve(g) => {
                    return Err(GeosError::parse(format!(
                        "Expected LINESTRING or CIRCULARSTRING but got {}",
                        g.geometry_type()
                    )));
                }
            }
            next_token = Self::get_next_closer_or_comma(tokenizer)?;
            if next_token != "," {
                break;
            }
        }

        self.geometry_factory.create_compound_curve(curves)
    }

    fn read_multi_point_text(
        &self,
        tokenizer: &mut StringTokenizer<'_>,
        ordinate_flags: &mut OrdinateSet,
    ) -> GeosResult<MultiPoint> {
        let mut next_token = Self::get_next_empty_or_opener(tokenizer, ordinate_flags)?;
        if next_token == "EMPTY" {
            return Ok(self.geometry_factory.create_empty_multi_point());
        }

        match tokenizer.peek_token() {
            Token::Number(_) => {
                // Parse "MULTIPOINT (0 0, 1 1)" matching GEOS WKTReader.cpp
                let mut coords =
                    CoordinateSequence::with_zm(0, ordinate_flags.has_z(), ordinate_flags.has_m());
                loop {
                    let mut coord = CoordinateXYZM::new(0.0, 0.0, f64::NAN, f64::NAN);
                    self.get_precise_coordinate(tokenizer, ordinate_flags, &mut coord)?;
                    coords.push(coord);
                    next_token = Self::get_next_closer_or_comma(tokenizer)?;
                    if next_token != "," {
                        break;
                    }
                }
                Ok(self
                    .geometry_factory
                    .create_multi_point_from_sequence(&coords))
            }
            Token::LParen | Token::Word(_) => {
                // Parse "MULTIPOINT ((0 0), (1 1))" or "MULTIPOINT (EMPTY, (1 1))"
                let mut points = Vec::new();
                loop {
                    points.push(self.read_point_text(tokenizer, ordinate_flags)?);
                    next_token = Self::get_next_closer_or_comma(tokenizer)?;
                    if next_token != "," {
                        break;
                    }
                }
                Ok(self.geometry_factory.create_multi_point(points))
            }
            other => {
                let desc = match other {
                    Token::Eof | Token::Eol => "EOF or EOL".to_owned(),
                    Token::RParen => ")".to_owned(),
                    Token::Comma => ",".to_owned(),
                    Token::LParen => "(".to_owned(),
                    Token::Word(w) => format!("WORD {w}"),
                    Token::Number(n) => format!("NUMBER {n}"),
                };
                Err(GeosError::parse(format!("Unexpected token: {desc}\n")))
            }
        }
    }

    fn read_polygon_text(
        &self,
        tokenizer: &mut StringTokenizer<'_>,
        ordinate_flags: &mut OrdinateSet,
    ) -> GeosResult<Polygon> {
        let mut next_token = Self::get_next_empty_or_opener(tokenizer, ordinate_flags)?;
        if next_token == "EMPTY" {
            return Ok(self
                .geometry_factory
                .create_empty_polygon(ordinate_flags.has_z(), ordinate_flags.has_m()));
        }

        let shell = self.read_linear_ring_text(tokenizer, ordinate_flags)?;
        let mut holes = Vec::new();
        next_token = Self::get_next_closer_or_comma(tokenizer)?;
        while next_token == "," {
            holes.push(self.read_linear_ring_text(tokenizer, ordinate_flags)?);
            next_token = Self::get_next_closer_or_comma(tokenizer)?;
        }

        self.geometry_factory.create_polygon(shell, holes)
    }

    fn read_curve_polygon_text(
        &self,
        tokenizer: &mut StringTokenizer<'_>,
        ordinate_flags: &mut OrdinateSet,
        parse_depth: usize,
    ) -> GeosResult<CurvePolygon> {
        let mut next_token = Self::get_next_empty_or_opener(tokenizer, ordinate_flags)?;
        if next_token == "EMPTY" {
            return Ok(self
                .geometry_factory
                .create_empty_curve_polygon(ordinate_flags.has_z(), ordinate_flags.has_m()));
        }

        let shell = self.read_curve_text(tokenizer, ordinate_flags, parse_depth)?;
        let mut holes = Vec::new();
        next_token = Self::get_next_closer_or_comma(tokenizer)?;
        while next_token == "," {
            holes.push(self.read_curve_text(tokenizer, ordinate_flags, parse_depth)?);
            next_token = Self::get_next_closer_or_comma(tokenizer)?;
        }

        self.geometry_factory.create_curve_polygon(shell, holes)
    }

    fn read_multi_line_string_text(
        &self,
        tokenizer: &mut StringTokenizer<'_>,
        ordinate_flags: &mut OrdinateSet,
    ) -> GeosResult<MultiLineString> {
        let mut next_token = Self::get_next_empty_or_opener(tokenizer, ordinate_flags)?;
        if next_token == "EMPTY" {
            return Ok(self.geometry_factory.create_empty_multi_line_string());
        }

        let mut line_strings = Vec::new();
        loop {
            line_strings.push(self.read_line_string_text(tokenizer, ordinate_flags)?);
            next_token = Self::get_next_closer_or_comma(tokenizer)?;
            if next_token != "," {
                break;
            }
        }

        Ok(self.geometry_factory.create_multi_line_string(line_strings))
    }

    fn read_multi_curve_text(
        &self,
        tokenizer: &mut StringTokenizer<'_>,
        ordinate_flags: &mut OrdinateSet,
        parse_depth: usize,
    ) -> GeosResult<MultiCurve> {
        let mut next_token = Self::get_next_empty_or_opener(tokenizer, ordinate_flags)?;
        if next_token == "EMPTY" {
            return Ok(self.geometry_factory.create_empty_multi_curve());
        }

        let mut curves = Vec::new();
        loop {
            curves.push(self.read_curve_text(tokenizer, ordinate_flags, parse_depth)?);
            next_token = Self::get_next_closer_or_comma(tokenizer)?;
            if next_token != "," {
                break;
            }
        }

        Ok(self.geometry_factory.create_multi_curve(curves))
    }

    fn read_multi_polygon_text(
        &self,
        tokenizer: &mut StringTokenizer<'_>,
        ordinate_flags: &mut OrdinateSet,
    ) -> GeosResult<MultiPolygon> {
        let mut next_token = Self::get_next_empty_or_opener(tokenizer, ordinate_flags)?;
        if next_token == "EMPTY" {
            return Ok(self.geometry_factory.create_empty_multi_polygon());
        }

        let mut polygons = Vec::new();
        loop {
            polygons.push(self.read_polygon_text(tokenizer, ordinate_flags)?);
            next_token = Self::get_next_closer_or_comma(tokenizer)?;
            if next_token != "," {
                break;
            }
        }

        Ok(self.geometry_factory.create_multi_polygon(polygons))
    }

    fn read_multi_surface_text(
        &self,
        tokenizer: &mut StringTokenizer<'_>,
        ordinate_flags: &mut OrdinateSet,
        parse_depth: usize,
    ) -> GeosResult<MultiSurface> {
        let mut next_token = Self::get_next_empty_or_opener(tokenizer, ordinate_flags)?;
        if next_token == "EMPTY" {
            return Ok(self.geometry_factory.create_empty_multi_surface());
        }

        let mut surfaces = Vec::new();
        loop {
            surfaces.push(self.read_surface_text(tokenizer, ordinate_flags, parse_depth)?);
            next_token = Self::get_next_closer_or_comma(tokenizer)?;
            if next_token != "," {
                break;
            }
        }

        Ok(self.geometry_factory.create_multi_surface(surfaces))
    }

    fn read_geometry_collection_text(
        &self,
        tokenizer: &mut StringTokenizer<'_>,
        ordinate_flags: &mut OrdinateSet,
        parse_depth: usize,
    ) -> GeosResult<GeometryCollection> {
        let mut next_token = Self::get_next_empty_or_opener(tokenizer, ordinate_flags)?;
        if next_token == "EMPTY" {
            return Ok(self.geometry_factory.create_empty_geometry_collection());
        }

        let mut geoms = Vec::new();
        loop {
            geoms.push(self.read_geometry_tagged_text(
                tokenizer,
                ordinate_flags,
                None,
                parse_depth,
            )?);
            next_token = Self::get_next_closer_or_comma(tokenizer)?;
            if next_token != "," {
                break;
            }
        }

        Ok(self.geometry_factory.create_geometry_collection(geoms))
    }
}

impl Default for WktReader {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::PrecisionModel;

    #[test]
    fn read_all_13_geometry_types_2d_and_empty() {
        let reader = WktReader::new();

        let cases = [
            ("POINT (1 2)", GeometryTypeId::Point, false),
            ("POINT EMPTY", GeometryTypeId::Point, true),
            ("LINESTRING (0 0, 1 1, 2 0)", GeometryTypeId::LineString, false),
            ("LINESTRING EMPTY", GeometryTypeId::LineString, true),
            (
                "LINEARRING (0 0, 1 0, 1 1, 0 0)",
                GeometryTypeId::LinearRing,
                false,
            ),
            ("LINEARRING EMPTY", GeometryTypeId::LinearRing, true),
            (
                "POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0), (2 2, 2 8, 8 8, 8 2, 2 2))",
                GeometryTypeId::Polygon,
                false,
            ),
            ("POLYGON EMPTY", GeometryTypeId::Polygon, true),
            ("MULTIPOINT ((0 0), (1 1))", GeometryTypeId::MultiPoint, false),
            ("MULTIPOINT (0 0, 1 1)", GeometryTypeId::MultiPoint, false),
            ("MULTIPOINT (EMPTY, (1 1))", GeometryTypeId::MultiPoint, false),
            ("MULTIPOINT EMPTY", GeometryTypeId::MultiPoint, true),
            (
                "MULTILINESTRING ((0 0, 1 1), (2 2, 3 3))",
                GeometryTypeId::MultiLineString,
                false,
            ),
            ("MULTILINESTRING EMPTY", GeometryTypeId::MultiLineString, true),
            (
                "MULTIPOLYGON (((0 0, 4 0, 4 4, 0 4, 0 0)), ((10 10, 14 10, 14 14, 10 14, 10 10)))",
                GeometryTypeId::MultiPolygon,
                false,
            ),
            ("MULTIPOLYGON EMPTY", GeometryTypeId::MultiPolygon, true),
            (
                "GEOMETRYCOLLECTION (POINT (1 2), LINESTRING (0 0, 1 1))",
                GeometryTypeId::GeometryCollection,
                false,
            ),
            (
                "GEOMETRYCOLLECTION EMPTY",
                GeometryTypeId::GeometryCollection,
                true,
            ),
            (
                "CIRCULARSTRING (0 0, 1 1, 2 0)",
                GeometryTypeId::CircularString,
                false,
            ),
            ("CIRCULARSTRING EMPTY", GeometryTypeId::CircularString, true),
            (
                "COMPOUNDCURVE ((0 0, 1 0), CIRCULARSTRING (1 0, 2 1, 3 0))",
                GeometryTypeId::CompoundCurve,
                false,
            ),
            ("COMPOUNDCURVE EMPTY", GeometryTypeId::CompoundCurve, true),
            (
                "CURVEPOLYGON (CIRCULARSTRING (0 0, 4 0, 4 4, 0 4, 0 0), (1 1, 3 1, 3 3, 1 3, 1 1))",
                GeometryTypeId::CurvePolygon,
                false,
            ),
            ("CURVEPOLYGON EMPTY", GeometryTypeId::CurvePolygon, true),
            (
                "MULTICURVE ((0 0, 5 5), CIRCULARSTRING (4 0, 4 4, 8 4), EMPTY)",
                GeometryTypeId::MultiCurve,
                false,
            ),
            ("MULTICURVE EMPTY", GeometryTypeId::MultiCurve, true),
            (
                "MULTISURFACE (((0 0, 4 0, 4 4, 0 4, 0 0)), CURVEPOLYGON (CIRCULARSTRING (10 0, 14 0, 14 4, 10 4, 10 0)), EMPTY)",
                GeometryTypeId::MultiSurface,
                false,
            ),
            ("MULTISURFACE EMPTY", GeometryTypeId::MultiSurface, true),
        ];

        for (wkt, expected_type, expected_empty) in cases {
            let geom = reader
                .read(wkt)
                .unwrap_or_else(|e| panic!("Failed to parse `{wkt}`: {e}"));
            assert_eq!(geom.geometry_type_id(), expected_type, "wkt={wkt}");
            assert_eq!(geom.is_empty(), expected_empty, "wkt={wkt}");
        }
    }

    #[test]
    fn read_dimensions_z_m_zm_case_insensitive_and_old3d() {
        let reader = WktReader::new();

        // Explicit ISO space-separated tags
        let pz = reader.read("point z (1 2 3)").unwrap();
        assert!(pz.has_z() && !pz.has_m());
        assert_eq!(pz.as_point().unwrap().z().unwrap(), 3.0);

        let pm = reader.read("POINT M (1 2 4)").unwrap();
        assert!(!pm.has_z() && pm.has_m());
        assert_eq!(pm.as_point().unwrap().m().unwrap(), 4.0);

        let pzm = reader.read("Point ZM (1 2 3 4)").unwrap();
        assert!(pzm.has_z() && pzm.has_m());
        assert_eq!(pzm.as_point().unwrap().z().unwrap(), 3.0);
        assert_eq!(pzm.as_point().unwrap().m().unwrap(), 4.0);

        // Attached suffix tags (POINTZ, POINTM, POINTZM)
        let pz2 = reader.read("POINTZ (1 2 3)").unwrap();
        assert!(pz2.has_z() && !pz2.has_m());
        let pm2 = reader.read("POINTM (1 2 4)").unwrap();
        assert!(!pm2.has_z() && pm2.has_m());
        let pzm2 = reader.read("POINTZM (1 2 3 4)").unwrap();
        assert!(pzm2.has_z() && pzm2.has_m());

        // Undeclared old3D / 4D
        let old3d = reader.read("POINT (1 2 3)").unwrap();
        assert!(old3d.has_z() && !old3d.has_m());
        assert_eq!(old3d.as_point().unwrap().z().unwrap(), 3.0);

        let old4d = reader.read("POINT (1 2 3 4)").unwrap();
        assert!(old4d.has_z() && old4d.has_m());
        assert_eq!(old4d.as_point().unwrap().m().unwrap(), 4.0);

        // Empty geometries preserve declared Z/M flags
        let pz_empty = reader.read("POINT Z EMPTY").unwrap();
        assert!(pz_empty.is_empty() && pz_empty.has_z() && !pz_empty.has_m());
        let poly_zm_empty = reader.read("POLYGON ZM EMPTY").unwrap();
        assert!(poly_zm_empty.is_empty() && poly_zm_empty.has_z() && poly_zm_empty.has_m());
        let cp_m_empty = reader.read("CURVEPOLYGON M EMPTY").unwrap();
        assert!(cp_m_empty.is_empty() && !cp_m_empty.has_z() && cp_m_empty.has_m());
    }

    #[test]
    fn read_fix_structure_closes_unclosed_rings() {
        let strict = WktReader::new();
        assert!(strict.read("LINEARRING (0 0, 1 0, 1 1)").is_err());
        assert!(strict.read("POLYGON ((0 0, 4 0, 4 4, 0 4))").is_err());

        let mut fixer = WktReader::new();
        fixer.set_fix_structure(true);
        assert!(fixer.fix_structure());

        let lr = fixer.read("LINEARRING (0 0, 1 0, 1 1)").unwrap();
        assert_eq!(lr.num_points(), 4);
        assert!(lr.as_linear_ring().unwrap().is_closed());

        let poly = fixer
            .read("POLYGON ((0 0, 4 0, 4 4, 0 4), (1 1, 2 1, 2 2))")
            .unwrap();
        let p = poly.as_polygon().unwrap();
        assert_eq!(p.exterior_ring().num_points(), 5);
        assert_eq!(p.interior_ring_n(0).unwrap().num_points(), 4);
    }

    #[test]
    fn read_applies_factory_precision_model_and_srid() {
        let factory = GeometryFactory::with_precision_and_srid(PrecisionModel::fixed(10.0), 4326);
        let reader = WktReader::with_factory(factory);
        let g = reader.read("POINT Z (1.26 -1.25 9.999)").unwrap();
        assert_eq!(g.srid(), 4326);
        let pt = g.as_point().unwrap();
        assert_eq!(pt.x().unwrap(), 1.3);
        assert_eq!(pt.y().unwrap(), -1.2);
        // PrecisionModel rounds X and Y only, leaving Z intact
        assert_eq!(pt.z().unwrap(), 9.999);
    }

    #[test]
    fn read_coordinates_parses_sequence() {
        let reader = WktReader::new();
        let seq = reader.read_coordinates("(1 2, 3 4, 5 6)").unwrap();
        assert_eq!(seq.len(), 3);
        assert!(!seq.has_z() && !seq.has_m());

        let seq_z = reader.read_coordinates("Z (1 2 3, 4 5 6)").unwrap();
        assert_eq!(seq_z.len(), 2);
        assert!(seq_z.has_z() && !seq_z.has_m());

        let seq_empty = reader.read_coordinates("ZM EMPTY").unwrap();
        assert!(seq_empty.is_empty() && seq_empty.has_z() && seq_empty.has_m());

        assert!(reader.read_coordinates("(1 2) EXTRA").is_err());
    }

    #[test]
    fn read_rejects_nesting_depth_over_100() {
        let reader = WktReader::new();

        // Depth 100 (99 nested GEOMETRYCOLLECTION + 1 POINT = 100 calls) succeeds
        let mut ok_wkt = String::new();
        for _ in 0..(MAX_PARSE_DEPTH - 1) {
            ok_wkt.push_str("GEOMETRYCOLLECTION (");
        }
        ok_wkt.push_str("POINT (1 2)");
        for _ in 0..(MAX_PARSE_DEPTH - 1) {
            ok_wkt.push(')');
        }
        assert!(reader.read(&ok_wkt).is_ok());

        // Depth 101 (100 nested GEOMETRYCOLLECTION + 1 POINT = 101 calls) fails cleanly
        let mut too_deep = String::new();
        for _ in 0..MAX_PARSE_DEPTH {
            too_deep.push_str("GEOMETRYCOLLECTION (");
        }
        too_deep.push_str("POINT (1 2)");
        for _ in 0..MAX_PARSE_DEPTH {
            too_deep.push(')');
        }
        let err = reader.read(&too_deep).unwrap_err();
        assert!(matches!(err, GeosError::Parse(_)));
        assert!(err.message().contains("nesting depth"));
    }

    #[test]
    fn read_rejects_malformed_wkt_and_mixed_dimensions() {
        let reader = WktReader::new();
        let invalid = [
            "",
            "   ",
            "FOOBAR (1 2)",
            "POINTA (1 2)",
            "POINT ()",
            "POINT (1)",
            "POINT (1 2 3 4 5)",
            "POINT (1 2) EXTRA",
            "POINT Z M (1 2 3 4)",
            "POINTZ Z (1 2 3)",
            "POINT Z (1 2)",
            "LINESTRING (0 0, 1 1 2)",
            "LINESTRING (0 0 1, 1 1)",
            "MULTIPOINT ()",
            "MULTIPOINT (POINT (1 2))",
            "GEOMETRYCOLLECTION Z (POINT (1 2))",
            "COMPOUNDCURVE (COMPOUNDCURVE ((0 0, 1 1)))",
            "CURVEPOLYGON (POINT (0 0))",
            "MULTICURVE (POINT (0 0))",
            "MULTISURFACE (POINT (0 0))",
            "EMPTY",
        ];
        for wkt in invalid {
            assert!(
                reader.read(wkt).is_err(),
                "expected error for malformed WKT `{wkt}`"
            );
        }

        // Untagged GEOMETRYCOLLECTION allows mixed-dimension children (matching GEOS C++)
        let mixed_gc = reader
            .read("GEOMETRYCOLLECTION (POINT (1 2 3), POINT (4 5))")
            .unwrap();
        assert_eq!(mixed_gc.num_geometries(), 2);
    }

    #[test]
    fn read_curved_nested_and_unparenthesized_multipoint_variants() {
        let reader = WktReader::new();

        // Explicit tags inside MULTICURVE, CURVEPOLYGON, MULTISURFACE
        let cp = reader
            .read("CURVEPOLYGON (COMPOUNDCURVE (CIRCULARSTRING (0 0, 1 1, 2 0), (2 0, 0 0)))")
            .unwrap();
        assert_eq!(cp.geometry_type_id(), GeometryTypeId::CurvePolygon);

        let cp_lin = reader
            .read("CURVEPOLYGON (LINESTRING (0 0, 4 0, 4 4, 0 4, 0 0))")
            .unwrap();
        assert_eq!(cp_lin.geometry_type_id(), GeometryTypeId::CurvePolygon);

        let mc = reader
            .read("MULTICURVE (LINESTRING (0 0, 1 1), CIRCULARSTRING (0 0, 1 1, 2 0))")
            .unwrap();
        assert_eq!(mc.num_geometries(), 2);

        let ms = reader
            .read("MULTISURFACE (POLYGON ((0 0, 4 0, 4 4, 0 4, 0 0)), CURVEPOLYGON (CIRCULARSTRING (0 0, 4 0, 4 4, 0 4, 0 0)))")
            .unwrap();
        assert_eq!(ms.num_geometries(), 2);

        // Unparenthesized MultiPoint with Z, M, ZM
        let mpz = reader.read("MULTIPOINT Z (0 0 1, 1 1 2)").unwrap();
        assert!(mpz.has_z() && !mpz.has_m());
        assert_eq!(
            mpz.as_multi_point()
                .unwrap()
                .geometry_n(1)
                .unwrap()
                .z()
                .unwrap(),
            2.0
        );

        let mpm = reader.read("MULTIPOINT M (0 0 10, 1 1 20)").unwrap();
        assert!(!mpm.has_z() && mpm.has_m());
        assert_eq!(
            mpm.as_multi_point()
                .unwrap()
                .geometry_n(1)
                .unwrap()
                .m()
                .unwrap(),
            20.0
        );

        let mpzm = reader.read("MULTIPOINT ZM (0 0 1 2, 3 4 5 6)").unwrap();
        assert!(mpzm.has_z() && mpzm.has_m());
        let p1 = mpzm.as_multi_point().unwrap().geometry_n(1).unwrap();
        assert_eq!(p1.z().unwrap(), 5.0);
        assert_eq!(p1.m().unwrap(), 6.0);

        // Non-finite ordinates parse cleanly
        let p_special = reader.read("POINT Z (Inf -Inf NaN)").unwrap();
        let pt = p_special.as_point().unwrap();
        assert!(pt.x().unwrap().is_infinite() && pt.x().unwrap().is_sign_positive());
        assert!(pt.y().unwrap().is_infinite() && pt.y().unwrap().is_sign_negative());
        assert!(pt.z().unwrap().is_nan());
    }
}
