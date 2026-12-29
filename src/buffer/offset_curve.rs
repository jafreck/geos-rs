//! Offset curve computation (`geos::operation::buffer::OffsetCurve`) matching GEOS 3.15.1
//! (`include/geos/operation/buffer/OffsetCurve.h`,
//! `src/operation/buffer/OffsetCurve.cpp`).

use crate::core::{
    Coord, Coordinate, CoordinateSequence, Distance, Envelope, GeosError, GeosResult, LineSegment,
    PrecisionModel,
};
use crate::geom::{
    Geometry, GeometryFactory, GeometryMapper, GeometryRef, GeometryTypeId, LineString, Polygon,
    RepeatedPointRemover,
};
use crate::index::{MonotoneChain, MonotoneChainSelectAction};

use crate::buffer::offset_curve_builder::OffsetCurveBuilder;
use crate::buffer::offset_curve_section::OffsetCurveSection;
use crate::buffer::op::BufferOp;
use crate::buffer::parameters::{BufferParameters, JoinStyle};
use crate::buffer::segment_mc_index::SegmentMCIndex;

const NOT_IN_CURVE: f64 = -1.0;

/// Computes an offset curve from a [`Geometry`] (`geos::operation::buffer::OffsetCurve`).
///
/// An offset curve is a linear geometry offset a given distance from the input:
/// positive distances offset to the left side of the input, and negative distances
/// offset to the right side. The resulting curve(s) have the same direction as the
/// input line(s).
///
/// - For a `LineString` (or `LinearRing`), returns a `LineString` or `MultiLineString`.
/// - For a `Point` or `MultiPoint`, returns an empty `LineString`.
/// - For a `Polygon`, returns the boundary of the polygon buffer (`LineString` or
///   `MultiLineString`).
/// - For collections, returns the flattened offset curves of the elements.
pub struct OffsetCurve<'a> {
    input_geom: &'a Geometry,
    distance: f64,
    is_joined: bool,
    buffer_params: BufferParameters,
    match_distance: f64,
    geom_factory: GeometryFactory,
}

impl<'a> OffsetCurve<'a> {
    /// Factor dividing `|distance|` to compute segment matching tolerance (`10000`).
    pub const MATCH_DISTANCE_FACTOR: i32 = 10_000;

    /// Minimum quadrant segments used to prevent unwanted offset curve artifacts near end caps (`8`).
    pub const MIN_QUADRANT_SEGMENTS: i32 = 8;

    /// Creates a new `OffsetCurve` for `geom` at offset `dist` with default [`BufferParameters`].
    ///
    /// Returns [`GeosError::IllegalArgument`] if `dist` is not finite.
    pub fn new(geom: &'a Geometry, dist: f64) -> GeosResult<Self> {
        if !dist.is_finite() {
            return Err(GeosError::illegal_argument(
                "OffsetCurve distance must be a finite value",
            ));
        }
        Ok(Self {
            input_geom: geom,
            distance: dist,
            is_joined: false,
            buffer_params: BufferParameters::new(),
            match_distance: dist.abs() / f64::from(Self::MATCH_DISTANCE_FACTOR),
            geom_factory: geom.factory(),
        })
    }

    /// Creates a new `OffsetCurve` for `geom` at offset `dist`, configuring quadrant segments,
    /// join style, and mitre limit from `bp` while keeping `CapRound` end caps and enforcing
    /// at least [`Self::MIN_QUADRANT_SEGMENTS`].
    ///
    /// Returns [`GeosError::IllegalArgument`] if `dist` is not finite.
    pub fn with_params(geom: &'a Geometry, dist: f64, bp: BufferParameters) -> GeosResult<Self> {
        if !dist.is_finite() {
            return Err(GeosError::illegal_argument(
                "OffsetCurve distance must be a finite value",
            ));
        }

        // Set buffer params, leaving cap style as the default CAP_ROUND.
        // Prevent using a very small QuadSegs value to avoid offset curve artifacts near end caps.
        let mut buffer_params = BufferParameters::new();
        let quad_segs = bp.quadrant_segments().max(Self::MIN_QUADRANT_SEGMENTS);
        buffer_params.set_quadrant_segments(quad_segs);
        buffer_params.set_join_style(bp.join_style());
        buffer_params.set_mitre_limit(bp.mitre_limit());

        Ok(Self {
            input_geom: geom,
            distance: dist,
            is_joined: false,
            buffer_params,
            match_distance: dist.abs() / f64::from(Self::MATCH_DISTANCE_FACTOR),
            geom_factory: geom.factory(),
        })
    }

    /// Configures whether computed sections for each input line are joined into a single
    /// curve line (`OffsetCurve::setJoined`).
    #[inline]
    pub fn set_joined(&mut self, is_joined: bool) {
        self.is_joined = is_joined;
    }

    /// Computes the offset curve of `geom` at `dist` with default parameters
    /// (`OffsetCurve::getCurve(geom, dist)`).
    pub fn get_curve_of(geom: &Geometry, dist: f64) -> GeosResult<Geometry> {
        let oc = OffsetCurve::new(geom, dist)?;
        oc.get_curve()
    }

    /// Computes the offset curve of `geom` at `dist` with explicit `quad_segs`,
    /// `join_style`, and `mitre_limit`
    /// (`OffsetCurve::getCurve(geom, dist, quadSegs, joinStyle, mitreLimit)`).
    pub fn get_curve_with_params(
        geom: &Geometry,
        dist: f64,
        quad_segs: i32,
        join_style: JoinStyle,
        mitre_limit: f64,
    ) -> GeosResult<Geometry> {
        let mut buf_params = BufferParameters::new();
        if quad_segs >= 0 {
            buf_params.set_quadrant_segments(quad_segs);
        }
        buf_params.set_join_style(join_style);
        if mitre_limit >= 0.0 {
            buf_params.set_mitre_limit(mitre_limit);
        }
        let oc = OffsetCurve::with_params(geom, dist, buf_params)?;
        oc.get_curve()
    }

    /// Computes the offset curve of `geom` at `dist` using [`BufferParameters`].
    pub fn get_curve_with_buffer_params(
        geom: &Geometry,
        dist: f64,
        buf_params: BufferParameters,
    ) -> GeosResult<Geometry> {
        let oc = OffsetCurve::with_params(geom, dist, buf_params)?;
        oc.get_curve()
    }

    /// Computes the joined offset curve of `geom` at `dist`
    /// (`OffsetCurve::getCurveJoined`).
    pub fn get_curve_joined(geom: &Geometry, dist: f64) -> GeosResult<Geometry> {
        let mut oc = OffsetCurve::new(geom, dist)?;
        oc.set_joined(true);
        oc.get_curve()
    }

    /// Computes and returns the offset curve geometry (`OffsetCurve::getCurve`).
    pub fn get_curve(&self) -> GeosResult<Geometry> {
        if self.input_geom.has_curved_types() {
            return Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            ));
        }

        GeometryMapper::try_flat_map(self.input_geom, 1, |geom| match geom {
            GeometryRef::Point(_) => Ok(None),
            GeometryRef::Polygon(poly) => {
                Ok(Some(self.compute_polygon_curve(poly, self.distance)?))
            }
            GeometryRef::LineString(line) => Ok(Some(self.compute_line_curve(
                line.coordinates_ro(),
                line.length(),
                geom,
                self.distance,
            )?)),
            GeometryRef::LinearRing(ring) => Ok(Some(self.compute_line_curve(
                ring.coordinates_ro(),
                ring.length(),
                geom,
                self.distance,
            )?)),
            _ => Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            )),
        })
    }

    /// Computes the raw offset curve points for `line` at `dist` using `buf_params`
    /// (`OffsetCurve::rawOffsetCurve`).
    pub fn raw_offset_curve(
        line: &LineString,
        dist: f64,
        buf_params: BufferParameters,
    ) -> GeosResult<CoordinateSequence> {
        Self::raw_offset_curve_seq(
            line.coordinates_ro(),
            *line.precision_model(),
            dist,
            buf_params,
        )
    }

    /// Computes the raw offset curve points for `line` at `dist` using default
    /// [`BufferParameters`] (`OffsetCurve::rawOffset`).
    pub fn raw_offset(line: &LineString, dist: f64) -> GeosResult<CoordinateSequence> {
        Self::raw_offset_curve(line, dist, BufferParameters::new())
    }

    fn raw_offset_curve_seq(
        pts: &CoordinateSequence,
        pm: PrecisionModel,
        dist: f64,
        buf_params: BufferParameters,
    ) -> GeosResult<CoordinateSequence> {
        let clean_pts = RepeatedPointRemover::remove_repeated_and_invalid_points_seq(pts, 0.0);
        let mut ocb = OffsetCurveBuilder::new(pm, buf_params);
        Ok(ocb
            .get_offset_curve(&clean_pts, dist)?
            .unwrap_or_else(|| CoordinateSequence::xy(0)))
    }

    fn compute_polygon_curve(&self, poly_geom: &Polygon, dist: f64) -> GeosResult<Geometry> {
        let mut buf_op = BufferOp::from_ref(GeometryRef::Polygon(poly_geom), self.buffer_params);
        let buffer = buf_op.get_result_geometry(dist)?;
        let boundary = buffer.boundary()?;

        // Convert LinearRing to LineString if needed.
        if let Geometry::LinearRing(ring) = boundary {
            let ls = poly_geom.factory().create_line_string(ring.coordinates())?;
            return Ok(Geometry::LineString(ls));
        }
        Ok(boundary)
    }

    fn compute_line_curve(
        &self,
        coords: &CoordinateSequence,
        length: f64,
        geom: GeometryRef<'_>,
        dist: f64,
    ) -> GeosResult<Geometry> {
        // First handle simple cases:
        // empty or single-point or zero-length line
        if coords.len() < 2 || length == 0.0 {
            return Ok(Geometry::LineString(
                self.geom_factory.create_empty_line_string(false, false),
            ));
        }
        // zero offset distance
        if dist == 0.0 {
            return Ok(geom.to_owned_geometry());
        }
        // two-point line
        if coords.len() == 2 {
            return Ok(Geometry::LineString(self.offset_segment(coords, dist)?));
        }

        let sections = self.compute_sections(coords, geom, dist)?;
        if self.is_joined {
            OffsetCurveSection::to_line(sections, &self.geom_factory)
        } else {
            OffsetCurveSection::to_geometry(sections, &self.geom_factory)
        }
    }

    fn compute_sections(
        &self,
        coords: &CoordinateSequence,
        geom: GeometryRef<'_>,
        dist: f64,
    ) -> GeosResult<Vec<OffsetCurveSection>> {
        let raw_curve =
            Self::raw_offset_curve_seq(coords, *geom.precision_model(), dist, self.buffer_params)?;
        let mut sections = Vec::new();
        if raw_curve.is_empty() {
            return Ok(sections);
        }

        let Some(buffer_poly) = Self::get_buffer_oriented(geom, dist, self.buffer_params)? else {
            return Ok(sections);
        };

        // First extract offset curve sections from shell.
        let shell = buffer_poly.exterior_ring().coordinates_ro();
        self.compute_curve_sections(shell, &raw_curve, &mut sections)?;

        // Extract offset curve sections from holes.
        for i in 0..buffer_poly.num_interior_rings() {
            if let Some(hole) = buffer_poly.interior_ring_n(i) {
                self.compute_curve_sections(hole.coordinates_ro(), &raw_curve, &mut sections)?;
            }
        }
        Ok(sections)
    }

    fn offset_segment(&self, pts: &CoordinateSequence, dist: f64) -> GeosResult<LineString> {
        let seg = LineSegment::new(pts.get_xyz(0), pts.get_xyz(1));
        let offset_seg = seg.offset(dist)?;
        let cs = CoordinateSequence::from_xy(&[offset_seg.p0.to_xy(), offset_seg.p1.to_xy()]);
        self.geom_factory.create_line_string(cs)
    }

    fn get_buffer_oriented(
        geom: GeometryRef<'_>,
        dist: f64,
        buf_params: BufferParameters,
    ) -> GeosResult<Option<Polygon>> {
        let mut buf_op = BufferOp::from_ref(geom, buf_params);
        let buffer = buf_op.get_result_geometry(dist.abs())?;
        let Some(buffer_poly) = Self::extract_max_area_polygon(&buffer) else {
            return Ok(None);
        };
        // For negative distances (right of input), reverse buffer direction to match offset curve.
        if dist < 0.0 {
            Ok(Some(buffer_poly.reverse()))
        } else {
            Ok(Some(buffer_poly.clone()))
        }
    }

    /// Extracts the largest polygon by area from `geom`, avoiding spurious extra polygons
    /// from non-robust buffer results (`OffsetCurve::extractMaxAreaPolygon`).
    fn extract_max_area_polygon(geom: &Geometry) -> Option<&Polygon> {
        if let Geometry::Polygon(poly) = geom {
            return Some(poly);
        }

        let mut max_area = 0.0;
        let mut max_poly: Option<&Polygon> = None;
        for i in 0..geom.num_geometries() {
            let Some(subgeom) = geom.geometry_n(i) else {
                continue;
            };
            if subgeom.geometry_type_id() != GeometryTypeId::Polygon {
                continue;
            }
            if let GeometryRef::Polygon(poly) = subgeom {
                let area = poly.area();
                if max_poly.is_none() || area > max_area {
                    max_poly = Some(poly);
                    max_area = area;
                }
            }
        }
        max_poly
    }

    fn compute_curve_sections(
        &self,
        buffer_ring_pts: &CoordinateSequence,
        raw_curve: &CoordinateSequence,
        sections: &mut Vec<OffsetCurveSection>,
    ) -> GeosResult<()> {
        if buffer_ring_pts.len() < 2 || raw_curve.len() < 2 {
            return Ok(());
        }

        let mut raw_position = vec![NOT_IN_CURVE; buffer_ring_pts.len() - 1];
        let buffer_seg_index = SegmentMCIndex::new(buffer_ring_pts);

        let mut buffer_first_index: Option<usize> = None;
        let mut min_raw_position = -1.0_f64;

        for i in 0..(raw_curve.len() - 1) {
            let raw0 = raw_curve.get_xyz(i);
            let raw1 = raw_curve.get_xyz(i + 1);
            if let Some(min_buffer_idx) = self.match_segments(
                raw0,
                raw1,
                i,
                &buffer_seg_index,
                buffer_ring_pts,
                &mut raw_position,
            ) {
                let pos = raw_position[min_buffer_idx];
                if buffer_first_index.is_none() || pos < min_raw_position {
                    min_raw_position = pos;
                    buffer_first_index = Some(min_buffer_idx);
                }
            }
        }

        // No matching sections found in this buffer ring.
        let Some(first_idx) = buffer_first_index else {
            return Ok(());
        };

        self.extract_sections(buffer_ring_pts, &raw_position, first_idx, sections)
    }

    fn match_segments(
        &self,
        raw0: Coordinate,
        raw1: Coordinate,
        raw_curve_index: usize,
        buffer_seg_index: &SegmentMCIndex<'_>,
        buffer_pts: &CoordinateSequence,
        raw_curve_pos: &mut [f64],
    ) -> Option<usize> {
        let mut match_env = Envelope::from_coords(&raw0, &raw1);
        match_env.expand_by_distance(self.match_distance);

        let mut action = MatchCurveSegmentAction {
            p0: raw0,
            p1: raw1,
            raw_curve_index,
            match_distance: self.match_distance,
            buffer_ring_pts: buffer_pts,
            raw_curve_loc: raw_curve_pos,
            min_raw_location: -1.0,
            buffer_ring_min_index: None,
        };
        buffer_seg_index.query(&match_env, &mut action);
        action.buffer_ring_min_index
    }

    fn segment_match_frac(
        p0: &Coordinate,
        p1: &Coordinate,
        seg0: &Coordinate,
        seg1: &Coordinate,
        match_distance: f64,
    ) -> f64 {
        if match_distance < Distance::point_to_segment(p0, seg0, seg1) {
            return -1.0;
        }
        if match_distance < Distance::point_to_segment(p1, seg0, seg1) {
            return -1.0;
        }
        // Matched - determine position as fraction along segment.
        let seg = LineSegment::new(*seg0, *seg1);
        seg.segment_fraction(p0)
    }

    fn extract_sections(
        &self,
        ring_pts: &CoordinateSequence,
        raw_curve_loc: &[f64],
        start_index: usize,
        sections: &mut Vec<OffsetCurveSection>,
    ) -> GeosResult<()> {
        let mut section_start = start_index;
        let mut section_count = 0usize;

        loop {
            let section_end = self.find_section_end(raw_curve_loc, section_start, start_index);
            let location = raw_curve_loc[section_start];
            let last_index = Self::prev_index(section_end, raw_curve_loc.len());
            let last_loc = raw_curve_loc[last_index];
            let section = OffsetCurveSection::create(
                ring_pts,
                section_start,
                section_end,
                location,
                last_loc,
            );
            sections.push(section);
            section_start = self.find_section_start(raw_curve_loc, section_end);

            // Check for an abnormal state.
            let prev_count = section_count;
            section_count += 1;
            if prev_count > ring_pts.len() {
                return Err(GeosError::assertion_failed(
                    "Too many sections for ring - probable bug",
                ));
            }

            if section_start == start_index || section_end == start_index {
                break;
            }
        }
        Ok(())
    }

    fn find_section_start(&self, loc: &[f64], end: usize) -> usize {
        let mut start = end;
        loop {
            let next = Self::next_index(start, loc.len());
            // Skip ahead if segment is not in raw curve.
            if loc[start] == NOT_IN_CURVE {
                start = next;
                if start == end {
                    break;
                }
                continue;
            }
            let prev = Self::prev_index(start, loc.len());
            // If prev segment is not in raw curve then have found a start.
            if loc[prev] == NOT_IN_CURVE {
                return start;
            }
            if self.is_joined {
                // Start section at next gap in raw curve.
                // Only needed for joined curve, since otherwise contiguous buffer
                // segments can be in the same curve section.
                let loc_delta = (loc[start] - loc[prev]).abs();
                if loc_delta > 1.0 {
                    return start;
                }
            }
            start = next;
            if start == end {
                break;
            }
        }
        start
    }

    fn find_section_end(&self, loc: &[f64], start: usize, first_start_index: usize) -> usize {
        // Precondition: loc[start] != NOT_IN_CURVE
        let mut end = start;
        loop {
            let next = Self::next_index(end, loc.len());
            if loc[next] == NOT_IN_CURVE {
                return next;
            }
            if self.is_joined {
                // End section at gap in raw curve.
                // Only needed for joined curve, since otherwise contiguous buffer
                // segments can be in the same section.
                let loc_delta = (loc[next] - loc[end]).abs();
                if loc_delta > 1.0 {
                    return next;
                }
            }
            end = next;
            if end == start || end == first_start_index {
                break;
            }
        }
        end
    }

    #[inline]
    fn next_index(i: usize, size: usize) -> usize {
        if i >= size - 1 {
            0
        } else {
            i + 1
        }
    }

    #[inline]
    fn prev_index(i: usize, size: usize) -> usize {
        if i == 0 {
            size - 1
        } else {
            i - 1
        }
    }
}

/// Action matching a raw offset curve segment to segments in a buffer ring and
/// recording matched segment positions along the raw curve.
struct MatchCurveSegmentAction<'a> {
    p0: Coordinate,
    p1: Coordinate,
    raw_curve_index: usize,
    match_distance: f64,
    buffer_ring_pts: &'a CoordinateSequence,
    raw_curve_loc: &'a mut [f64],
    min_raw_location: f64,
    buffer_ring_min_index: Option<usize>,
}

impl MonotoneChainSelectAction<()> for MatchCurveSegmentAction<'_> {
    fn select(&mut self, _mc: &MonotoneChain<'_, ()>, seg_index: usize) {
        // A buffer ring segment may match all or only a portion of a single raw segment.
        // Multiple buffer ring segments may match along the same raw segment.
        let frac = OffsetCurve::segment_match_frac(
            &self.buffer_ring_pts.get_xyz(seg_index),
            &self.buffer_ring_pts.get_xyz(seg_index + 1),
            &self.p0,
            &self.p1,
            self.match_distance,
        );

        // No match.
        if frac < 0.0 {
            return;
        }

        // Location is used to sort segments along raw curve.
        let location = (self.raw_curve_index as f64) + frac;
        self.raw_curve_loc[seg_index] = location;

        // Record lowest index.
        if self.min_raw_location < 0.0 || location < self.min_raw_location {
            self.min_raw_location = location;
            self.buffer_ring_min_index = Some(seg_index);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;

    fn make_line(gf: &GeometryFactory, pts: &[(f64, f64)]) -> Geometry {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_line_string(CoordinateSequence::from_xy(&coords))
            .unwrap()
            .into()
    }

    #[test]
    fn simple_cases_errors_points_and_curved_rejection() {
        let gf = GeometryFactory::new();

        // Two-point segment left (+2) and right (-2) preserving direction
        let seg = make_line(&gf, &[(0.0, 0.0), (10.0, 0.0)]);
        let left = OffsetCurve::get_curve_of(&seg, 2.0).unwrap();
        let left_ls = left.as_line_string().unwrap();
        assert_eq!(left_ls.num_points(), 2);
        assert_eq!(
            left_ls.coordinates_ro().get_xy(0),
            CoordinateXY::new(0.0, 2.0)
        );
        assert_eq!(
            left_ls.coordinates_ro().get_xy(1),
            CoordinateXY::new(10.0, 2.0)
        );

        let right = OffsetCurve::get_curve_of(&seg, -2.0).unwrap();
        let right_ls = right.as_line_string().unwrap();
        assert_eq!(right_ls.num_points(), 2);
        assert_eq!(
            right_ls.coordinates_ro().get_xy(0),
            CoordinateXY::new(0.0, -2.0)
        );
        assert_eq!(
            right_ls.coordinates_ro().get_xy(1),
            CoordinateXY::new(10.0, -2.0)
        );

        // Zero distance returns input clone
        let zero = OffsetCurve::get_curve_of(&seg, 0.0).unwrap();
        assert!(zero.equals_exact(&seg, 1e-12));

        // Empty line & zero-length line return empty LineString
        let empty_ls: Geometry = gf.create_empty_line_string(false, false).into();
        let res_empty = OffsetCurve::get_curve_of(&empty_ls, 2.0).unwrap();
        assert!(res_empty.is_empty());
        assert_eq!(res_empty.geometry_type_id(), GeometryTypeId::LineString);

        let zero_len = make_line(&gf, &[(3.0, 4.0), (3.0, 4.0)]);
        let res_zero_len = OffsetCurve::get_curve_of(&zero_len, 2.0).unwrap();
        assert!(res_zero_len.is_empty());
        assert_eq!(res_zero_len.geometry_type_id(), GeometryTypeId::LineString);

        // Point and MultiPoint return empty LineString
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        let res_pt = OffsetCurve::get_curve_of(&pt, 3.0).unwrap();
        assert!(res_pt.is_empty());
        assert_eq!(res_pt.geometry_type_id(), GeometryTypeId::LineString);

        // Non-finite distances return IllegalArgument error
        assert!(matches!(
            OffsetCurve::get_curve_of(&seg, f64::NAN),
            Err(GeosError::IllegalArgument(_))
        ));
        assert!(matches!(
            OffsetCurve::get_curve_of(&seg, f64::INFINITY),
            Err(GeosError::IllegalArgument(_))
        ));
        assert!(matches!(
            OffsetCurve::get_curve_of(&seg, f64::NEG_INFINITY),
            Err(GeosError::IllegalArgument(_))
        ));

        // Curved geometry returns UnsupportedOperation error
        let cs: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert!(matches!(
            OffsetCurve::get_curve_of(&cs, 1.0),
            Err(GeosError::UnsupportedOperation(_))
        ));
    }

    #[test]
    fn cornered_linestring_joins_direction_and_min_quad_segs() {
        let gf = GeometryFactory::new();
        // L-shape turning left: (0,0) -> (10,0) -> (10,10)
        // Left (+2) is inside corner: (0,2) -> (8,2) -> (8,10), length = 8 + 8 = 16
        // Right (-2) is outside corner: with mitre join (0,-2) -> (12,-2) -> (12,10), length = 24
        let l_line = make_line(&gf, &[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0)]);

        let left =
            OffsetCurve::get_curve_with_params(&l_line, 2.0, 8, JoinStyle::JoinMitre, 5.0).unwrap();
        assert_eq!(left.geometry_type_id(), GeometryTypeId::LineString);
        let left_ls = left.as_line_string().unwrap();
        assert!((left_ls.length() - 16.0).abs() < 1e-6);
        // Preserves direction: starts near (0,2) and ends near (8,10)
        assert!(
            left_ls
                .coordinates_ro()
                .get_xy(0)
                .distance(&CoordinateXY::new(0.0, 2.0))
                < 1e-6
        );
        assert!(
            left_ls
                .coordinates_ro()
                .get_xy(left_ls.num_points() - 1)
                .distance(&CoordinateXY::new(8.0, 10.0))
                < 1e-6
        );

        let right_mitre =
            OffsetCurve::get_curve_with_params(&l_line, -2.0, 2, JoinStyle::JoinMitre, 5.0)
                .unwrap();
        assert_eq!(right_mitre.geometry_type_id(), GeometryTypeId::LineString);
        let rm_ls = right_mitre.as_line_string().unwrap();
        assert!((rm_ls.length() - 24.0).abs() < 1e-6);
        // Preserves direction: starts near (0,-2) and ends near (12,10)
        assert!(
            rm_ls
                .coordinates_ro()
                .get_xy(0)
                .distance(&CoordinateXY::new(0.0, -2.0))
                < 1e-6
        );
        assert!(
            rm_ls
                .coordinates_ro()
                .get_xy(rm_ls.num_points() - 1)
                .distance(&CoordinateXY::new(12.0, 10.0))
                < 1e-6
        );

        // Bevel join on outside corner trims corner by 2*2 - sqrt(8)
        let right_bevel =
            OffsetCurve::get_curve_with_params(&l_line, -2.0, 8, JoinStyle::JoinBevel, 5.0)
                .unwrap();
        let expected_bevel_len = 10.0 + 10.0 + (8.0_f64).sqrt();
        assert!((right_bevel.length() - expected_bevel_len).abs() < 1e-6);

        // Round join with quad_segs=1 gets clamped to MIN_QUADRANT_SEGMENTS (8)
        let mut bp = BufferParameters::new();
        bp.set_quadrant_segments(1);
        bp.set_join_style(JoinStyle::JoinRound);
        let oc = OffsetCurve::with_params(&l_line, -2.0, bp).unwrap();
        assert_eq!(
            oc.buffer_params.quadrant_segments(),
            OffsetCurve::MIN_QUADRANT_SEGMENTS
        );
        let right_round = oc.get_curve().unwrap();
        // Arc length for 90 deg at radius 2 is pi
        let expected_round_len = 20.0 + std::f64::consts::PI;
        assert!((right_round.length() - expected_round_len).abs() < 0.05);
    }

    #[test]
    fn self_intersecting_loop_sections_vs_joined_and_polygon_and_collection() {
        let gf = GeometryFactory::new();

        // Self-intersecting loop: (0,0) -> (10,0) -> (10,10) -> (5,10) -> (5,-5)
        // Crosses itself at (5,0). Offset +1 produces multiple disjoint sections in normal mode,
        // and a single LineString in joined mode.
        let crossing = make_line(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (5.0, 10.0),
                (5.0, -5.0),
            ],
        );
        let unjoined = OffsetCurve::get_curve_of(&crossing, 1.0).unwrap();
        assert_eq!(unjoined.geometry_type_id(), GeometryTypeId::MultiLineString);
        assert!(unjoined.num_geometries() >= 2);

        let joined = OffsetCurve::get_curve_joined(&crossing, 1.0).unwrap();
        assert_eq!(joined.geometry_type_id(), GeometryTypeId::LineString);
        assert!(joined.length() > 0.0);

        // Negative distance on crossing line also works and produces non-empty linear geometry
        let unjoined_neg = OffsetCurve::get_curve_of(&crossing, -1.0).unwrap();
        assert!(!unjoined_neg.is_empty());
        let joined_neg = OffsetCurve::get_curve_joined(&crossing, -1.0).unwrap();
        assert_eq!(joined_neg.geometry_type_id(), GeometryTypeId::LineString);

        // Polygon offset curve equals boundary of polygon buffer
        let square: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let poly_curve =
            OffsetCurve::get_curve_with_params(&square, 2.0, 8, JoinStyle::JoinMitre, 5.0).unwrap();
        assert_eq!(poly_curve.geometry_type_id(), GeometryTypeId::LineString);
        // 14x14 perimeter = 56
        assert!((poly_curve.length() - 56.0).abs() < 1e-6);

        // Eroded polygon (distance -2) => 6x6 perimeter = 24
        let poly_eroded = OffsetCurve::get_curve_of(&square, -2.0).unwrap();
        assert_eq!(poly_eroded.geometry_type_id(), GeometryTypeId::LineString);
        assert!((poly_eroded.length() - 24.0).abs() < 1e-6);

        // Eroded to empty (distance -6) => empty LineString
        let poly_vanished = OffsetCurve::get_curve_of(&square, -6.0).unwrap();
        assert!(poly_vanished.is_empty());
        assert_eq!(poly_vanished.geometry_type_id(), GeometryTypeId::LineString);

        // Closed LinearRing offset
        let ring: Geometry = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(20.0, 0.0),
                CoordinateXY::new(20.0, 20.0),
                CoordinateXY::new(0.0, 20.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let ring_left =
            OffsetCurve::get_curve_with_params(&ring, 2.0, 8, JoinStyle::JoinMitre, 5.0).unwrap();
        assert_eq!(ring_left.geometry_type_id(), GeometryTypeId::LineString);
        // CCW ring left (+2) is inside: 16x16 perimeter = 64
        assert!((ring_left.length() - 64.0).abs() < 1e-6);

        // Heterogeneous GeometryCollection (Point + LineString + Polygon)
        let gc: Geometry = gf
            .create_geometry_collection(vec![
                gf.create_point_xy(CoordinateXY::new(50.0, 50.0)).into(),
                make_line(&gf, &[(0.0, 0.0), (10.0, 0.0)]),
                square.clone(),
            ])
            .into();
        let gc_curve =
            OffsetCurve::get_curve_with_params(&gc, 2.0, 8, JoinStyle::JoinMitre, 5.0).unwrap();
        assert_eq!(gc_curve.geometry_type_id(), GeometryTypeId::MultiLineString);
        assert_eq!(gc_curve.num_geometries(), 2);
        // 10 (line) + 56 (square) = 66
        assert!((gc_curve.length() - 66.0).abs() < 1e-6);
    }

    #[test]
    fn raw_offset_and_multithreaded_determinism() {
        let gf = GeometryFactory::new();
        let line = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
                CoordinateXY::new(5.0, 0.0), // duplicate point stripped by raw_offset_curve
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
            ]))
            .unwrap();

        let raw_left = OffsetCurve::raw_offset(&line, 2.0).unwrap();
        assert!(raw_left.len() >= 2);
        let raw_zero = OffsetCurve::raw_offset(&line, 0.0).unwrap();
        assert!(raw_zero.is_empty());

        let geom: Geometry = line.into();
        let run = || {
            let mut g = OffsetCurve::get_curve_of(&geom, 1.5).unwrap();
            g.normalize();
            (g.length(), g.num_points(), g.coordinates())
        };
        let baseline = run();
        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }
}
