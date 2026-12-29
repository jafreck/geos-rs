//! Polygonal coverage validation (`geos::coverage::CoverageValidator`,
//! `geos::coverage::CoveragePolygonValidator`) matching GEOS 3.15.1.

use std::collections::HashMap;

use crate::algorithm::{
    IndexedPointInAreaLocator, LineIntersector, PointOnGeometryLocator, PolygonNodeTopology,
};
use crate::core::{
    CoordinateSequence, CoordinateXY, Distance, Envelope, GeosError, GeosResult, LineSegment,
    Location, Orientation,
};
use crate::geom::{
    Geometry, GeometryFactory, LineString, LinearRing, Polygon, RepeatedPointRemover,
};
use crate::index::TemplateSTRtree;

use super::edges::{is_polygonal_geom, seq_envelope, CoordKey, CoverageElements, UndirectedSegKey};

/// Validates a polygonal coverage (`geos::coverage::CoverageValidator`) matching GEOS 3.15.1.
///
/// A polygonal coverage is valid if:
/// - All entries are polygonal (`Polygon` or `MultiPolygon`, including empty).
/// - No polygon interiors overlap.
/// - Adjacent polygons share exact, identically noded boundary edges.
/// - If `gap_width > 0.0`, no narrow gaps with width strictly less than `gap_width`
///   exist between adjacent polygons.
#[derive(Debug)]
pub struct CoverageValidator<'a> {
    coverage: Vec<&'a Geometry>,
    gap_width: f64,
}

impl<'a> CoverageValidator<'a> {
    /// Creates a new [`CoverageValidator`] over `coverage` with default `gap_width = 0.0`.
    pub fn new(coverage: &[&'a Geometry]) -> Self {
        Self {
            coverage: coverage.to_vec(),
            gap_width: 0.0,
        }
    }

    /// Sets the maximum gap width to detect (values `< 0.0` are clamped to `0.0`).
    pub fn set_gap_width(&mut self, gap_width: f64) -> GeosResult<()> {
        if gap_width.is_nan() {
            return Err(GeosError::illegal_argument("gapWidth must not be NaN"));
        }
        self.gap_width = if gap_width < 0.0 { 0.0 } else { gap_width };
        Ok(())
    }

    /// Builder-style setter for `gap_width`.
    pub fn with_gap_width(mut self, gap_width: f64) -> GeosResult<Self> {
        self.set_gap_width(gap_width)?;
        Ok(self)
    }

    /// Returns the configured gap width tolerance.
    #[inline]
    pub const fn gap_width(&self) -> f64 {
        self.gap_width
    }

    /// Validates every polygon in the coverage, returning one `Option<Geometry>` per input
    /// element (`None` if valid, `Some(invalid_edges)` if invalid).
    pub fn validate(&self) -> GeosResult<Vec<Option<Geometry>>> {
        let n = self.coverage.len();
        let mut results: Vec<Option<Geometry>> = vec![None; n];
        if n == 0 {
            return Ok(results);
        }

        // Index all non-empty polygonal elements in an STRtree for O(log N) neighbor queries.
        let mut tree = TemplateSTRtree::<usize>::with_capacities(10, n)?;
        for (i, &geom) in self.coverage.iter().enumerate() {
            if is_polygonal_geom(geom) && !geom.is_empty() {
                tree.insert(geom.envelope_internal(), i);
            }
        }
        tree.build();

        let mut adj_indices = Vec::new();
        for (i, &target) in self.coverage.iter().enumerate() {
            if !is_polygonal_geom(target) {
                results[i] = Some(target.clone());
                continue;
            }
            if target.is_empty() {
                continue;
            }

            let mut query_env = *target.envelope_internal();
            if self.gap_width > 0.0 {
                query_env.expand_by_distance(self.gap_width);
            }

            adj_indices.clear();
            for &idx in tree.query_built_to_vec(&query_env) {
                if idx != i {
                    adj_indices.push(idx);
                }
            }
            adj_indices.sort_unstable();

            if adj_indices.is_empty() {
                continue;
            }

            let adj_geoms: Vec<&Geometry> =
                adj_indices.iter().map(|&idx| self.coverage[idx]).collect();

            results[i] = CoveragePolygonValidator::validate(target, &adj_geoms, self.gap_width)?;
        }

        Ok(results)
    }
}

impl CoverageValidator<'_> {
    /// Returns `true` if any element in `validate_result` indicates an invalid polygon.
    #[inline]
    pub fn has_invalid_result(validate_result: &[Option<Geometry>]) -> bool {
        validate_result.iter().any(Option::is_some)
    }

    /// Static convenience wrapper returning whether `coverage` is valid with `gap_width = 0.0`.
    pub fn is_valid(coverage: &[&Geometry]) -> GeosResult<bool> {
        let res = CoverageValidator::new(coverage).validate()?;
        Ok(!Self::has_invalid_result(&res))
    }

    /// Static convenience wrapper validating `coverage` with `gap_width`.
    pub fn validate_slice(
        coverage: &[&Geometry],
        gap_width: f64,
    ) -> GeosResult<Vec<Option<Geometry>>> {
        CoverageValidator::new(coverage)
            .with_gap_width(gap_width)?
            .validate()
    }

    /// C-API compatible coverage validation matching `GEOSCoverageIsValid_r`.
    ///
    /// Expects a collection geometry (`GeometryCollection`, `MultiPolygon`, etc.).
    /// Returns `(is_valid, invalid_edges_collection)` where `invalid_edges_collection`
    /// is a `GeometryCollection` of the exact same length as `input`, containing the
    /// invalid edge `LineString`/`MultiLineString` for each invalid element or
    /// `LINESTRING EMPTY` (`create_empty_by_dimension(1)`) for each valid element.
    pub fn validate_collection(input: &Geometry, gap_width: f64) -> GeosResult<(bool, Geometry)> {
        let elems = CoverageElements::from_collection(input)?;
        let refs = elems.as_refs();
        let validator = CoverageValidator::new(&refs).with_gap_width(gap_width)?;
        let invalid = validator.validate()?;
        let is_valid = !Self::has_invalid_result(&invalid);

        let gf = input.factory();
        let mut out_geoms = Vec::with_capacity(invalid.len());
        for g in invalid {
            match g {
                Some(inv) => out_geoms.push(inv),
                None => out_geoms.push(gf.create_empty_by_dimension(1)?),
            }
        }
        let mut col: Geometry = gf.create_geometry_collection(out_geoms).into();
        col.set_srid(input.srid());
        Ok((is_valid, col))
    }
}

/// Validates a single polygonal geometry against its spatially adjacent coverage polygons
/// (`geos::coverage::CoveragePolygonValidator`).
#[derive(Debug, Clone, Copy, Default)]
pub struct CoveragePolygonValidator;

impl CoveragePolygonValidator {
    /// Validates `target` against `adj_geoms` with gap tolerance `gap_width`.
    ///
    /// Returns `Ok(None)` when `target` has no coverage errors, or `Ok(Some(geom))`
    /// containing a `LineString` or `MultiLineString` of the invalid boundary segments.
    pub fn validate(
        target: &Geometry,
        adj_geoms: &[&Geometry],
        gap_width: f64,
    ) -> GeosResult<Option<Geometry>> {
        if !is_polygonal_geom(target) {
            return Ok(Some(target.clone()));
        }
        if target.is_empty() || adj_geoms.is_empty() {
            return Ok(None);
        }

        let target_env = *target.envelope_internal();
        let mut adj_query_env = target_env;
        if gap_width > 0.0 {
            adj_query_env.expand_by_distance(gap_width);
        }

        let mut target_rings = extract_coverage_rings(target, None);
        if target_rings.is_empty() {
            return Ok(None);
        }

        let mut adj_rings = Vec::new();
        for &adj in adj_geoms {
            if is_polygonal_geom(adj)
                && !adj.is_empty()
                && adj.envelope_internal().intersects(&adj_query_env)
            {
                adj_rings.extend(extract_coverage_rings(adj, Some(&adj_query_env)));
            }
        }
        if adj_rings.is_empty() {
            return Ok(None);
        }

        // Step 1: Identify matched (opposite-directed) and overlapping (same-directed / 3+) segments.
        mark_matched_segments(&mut target_rings, &mut adj_rings, &target_env);

        // Step 2: Detect improper intersections, invalid vertex crossings, and narrow gaps.
        mark_invalid_interacting_segments(
            &mut target_rings,
            &adj_rings,
            &adj_query_env,
            gap_width,
        )?;

        // Step 3: Detect target rings or unmatched segments lying inside adjacent polygons.
        mark_invalid_interior_rings(&mut target_rings, adj_geoms)?;

        // Step 4: Extract maximal contiguous invalid runs into LineString / MultiLineString.
        let gf = target.factory();
        create_invalid_lines(&target_rings, &gf, target.srid())
    }
}

// ============================================================================
// Internal CoverageRing and Validation Helpers
// ============================================================================

/// A canonicalized ring of a coverage polygon.
///
/// Shells are oriented clockwise and holes counter-clockwise so the polygon
/// interior ALWAYS lies on the right side of every directed segment, and the
/// exterior ALWAYS lies on the left side.
#[derive(Debug, Clone)]
struct CoverageRing {
    coords: CoordinateSequence,
    envelope: Envelope,
    is_invalid: Vec<bool>,
    is_matched: Vec<bool>,
}

impl CoverageRing {
    fn from_linear_ring(ring: &LinearRing, is_shell: bool) -> Option<Self> {
        let raw = ring.coordinates_ro();
        if raw.len() < 4 {
            return None;
        }
        let mut coords = RepeatedPointRemover::remove_repeated_points_seq(raw, 0.0);
        if coords.len() < 4 || coords.get_xy(0) != coords.get_xy(coords.len() - 1) {
            return None;
        }
        let is_ccw = Orientation::is_ccw(&coords);
        // Shell -> CW (!is_ccw); Hole -> CCW (is_ccw).
        if (is_shell && is_ccw) || (!is_shell && !is_ccw) {
            coords.reverse();
        }
        let n_segs = coords.len() - 1;
        let envelope = seq_envelope(&coords);
        Some(Self {
            coords,
            envelope,
            is_invalid: vec![false; n_segs],
            is_matched: vec![false; n_segs],
        })
    }

    #[inline]
    fn num_segments(&self) -> usize {
        self.is_invalid.len()
    }

    #[inline]
    fn coord(&self, idx: usize) -> CoordinateXY {
        self.coords.get_xy(idx)
    }

    #[inline]
    fn segment(&self, seg_idx: usize) -> (CoordinateXY, CoordinateXY) {
        (self.coords.get_xy(seg_idx), self.coords.get_xy(seg_idx + 1))
    }

    #[inline]
    fn prev_vertex(&self, vert_idx: usize) -> CoordinateXY {
        let n = self.num_segments();
        let prev = if vert_idx == 0 { n - 1 } else { vert_idx - 1 };
        self.coords.get_xy(prev)
    }

    #[inline]
    fn next_vertex(&self, vert_idx: usize) -> CoordinateXY {
        let n = self.num_segments();
        let next = (vert_idx + 1) % n;
        self.coords.get_xy(next)
    }

    #[inline]
    fn mark_invalid(&mut self, seg_idx: usize) {
        self.is_invalid[seg_idx] = true;
    }

    #[inline]
    fn mark_matched(&mut self, seg_idx: usize) {
        self.is_matched[seg_idx] = true;
    }

    #[inline]
    fn mark_all_invalid(&mut self) {
        self.is_invalid.fill(true);
    }

    #[inline]
    fn is_invalid(&self, seg_idx: usize) -> bool {
        self.is_invalid[seg_idx]
    }

    #[inline]
    fn is_matched(&self, seg_idx: usize) -> bool {
        self.is_matched[seg_idx]
    }

    #[inline]
    fn is_all_invalid(&self) -> bool {
        self.is_invalid.iter().all(|&b| b)
    }

    #[inline]
    fn is_all_matched(&self) -> bool {
        self.is_matched.iter().all(|&b| b)
    }

    #[inline]
    fn has_any_known(&self) -> bool {
        self.is_invalid.iter().any(|&b| b) || self.is_matched.iter().any(|&b| b)
    }

    fn extract_invalid_lines(
        &self,
        gf: &GeometryFactory,
        out: &mut Vec<LineString>,
    ) -> GeosResult<()> {
        let n = self.num_segments();
        if n == 0 {
            return Ok(());
        }

        // Find first valid (non-invalid) segment so wraparound runs are merged contiguously.
        let first_valid = self.is_invalid.iter().position(|&inv| !inv);
        let Some(start_valid) = first_valid else {
            // Entire ring is invalid: emit closed LineString.
            out.push(gf.create_line_string(self.coords.clone())?);
            return Ok(());
        };

        let mut offset = 0usize;
        while offset < n {
            let seg = (start_valid + offset) % n;
            if !self.is_invalid[seg] {
                offset += 1;
                continue;
            }
            let mut run_coords = Vec::new();
            run_coords.push(self.coord(seg));
            while offset < n {
                let s = (start_valid + offset) % n;
                if !self.is_invalid[s] {
                    break;
                }
                run_coords.push(self.coord(s + 1));
                offset += 1;
            }
            if run_coords.len() >= 2 {
                let seq = CoordinateSequence::from_xy(&run_coords);
                out.push(gf.create_line_string(seq)?);
            }
        }
        Ok(())
    }
}

fn extract_polygon_rings(
    poly: &Polygon,
    filter_env: Option<&Envelope>,
    out: &mut Vec<CoverageRing>,
) {
    if poly.is_empty() {
        return;
    }
    if let Some(env) = filter_env {
        if !poly.envelope_internal().intersects(env) {
            return;
        }
    }
    if let Some(r) = CoverageRing::from_linear_ring(poly.exterior_ring(), true) {
        if filter_env.map_or(true, |env| r.envelope.intersects(env)) {
            out.push(r);
        }
    }
    for h in 0..poly.num_interior_rings() {
        if let Some(hole) = poly.interior_ring_n(h) {
            if let Some(r) = CoverageRing::from_linear_ring(hole, false) {
                if filter_env.map_or(true, |env| r.envelope.intersects(env)) {
                    out.push(r);
                }
            }
        }
    }
}

fn extract_coverage_rings(geom: &Geometry, filter_env: Option<&Envelope>) -> Vec<CoverageRing> {
    let mut rings = Vec::new();
    match geom {
        Geometry::Polygon(p) => extract_polygon_rings(p, filter_env, &mut rings),
        Geometry::MultiPolygon(mp) => {
            for p in mp.geometries() {
                extract_polygon_rings(p, filter_env, &mut rings);
            }
        }
        _ => {}
    }
    rings
}

#[derive(Debug, Clone, Copy)]
struct SegEntry {
    is_target: bool,
    ring_idx: usize,
    seg_idx: usize,
    p0: CoordKey,
    p1: CoordKey,
    count: usize,
}

fn mark_matched_segments(
    target_rings: &mut [CoverageRing],
    adj_rings: &mut [CoverageRing],
    target_env: &Envelope,
) {
    let mut seg_map: HashMap<UndirectedSegKey, SegEntry> = HashMap::new();
    let mut target_invalid: Vec<(usize, usize)> = Vec::new();
    let mut target_matched: Vec<(usize, usize)> = Vec::new();
    let mut adj_matched: Vec<(usize, usize)> = Vec::new();

    for (r_idx, ring) in target_rings.iter().enumerate() {
        for s_idx in 0..ring.num_segments() {
            let (p0, p1) = ring.segment(s_idx);
            let k0 = CoordKey::from_xy(p0);
            let k1 = CoordKey::from_xy(p1);
            if k0 == k1 {
                continue;
            }
            let key = UndirectedSegKey::new(p0, p1);
            if let Some(entry) = seg_map.get_mut(&key) {
                let same_dir = entry.p0 == k0 && entry.p1 == k1;
                entry.count += 1;
                if same_dir || entry.count > 2 {
                    target_invalid.push((r_idx, s_idx));
                    if entry.is_target {
                        target_invalid.push((entry.ring_idx, entry.seg_idx));
                    }
                } else {
                    target_matched.push((r_idx, s_idx));
                    if entry.is_target {
                        target_matched.push((entry.ring_idx, entry.seg_idx));
                    }
                }
            } else {
                seg_map.insert(
                    key,
                    SegEntry {
                        is_target: true,
                        ring_idx: r_idx,
                        seg_idx: s_idx,
                        p0: k0,
                        p1: k1,
                        count: 1,
                    },
                );
            }
        }
    }

    for (r_idx, ring) in adj_rings.iter().enumerate() {
        for s_idx in 0..ring.num_segments() {
            let (p0, p1) = ring.segment(s_idx);
            let seg_env = Envelope::from_coords(&p0, &p1);
            if !seg_env.intersects(target_env) {
                continue;
            }
            let k0 = CoordKey::from_xy(p0);
            let k1 = CoordKey::from_xy(p1);
            if k0 == k1 {
                continue;
            }
            let key = UndirectedSegKey::new(p0, p1);
            if let Some(entry) = seg_map.get_mut(&key) {
                let same_dir = entry.p0 == k0 && entry.p1 == k1;
                entry.count += 1;
                if same_dir || entry.count > 2 {
                    if entry.is_target {
                        target_invalid.push((entry.ring_idx, entry.seg_idx));
                    }
                } else {
                    adj_matched.push((r_idx, s_idx));
                    if entry.is_target {
                        target_matched.push((entry.ring_idx, entry.seg_idx));
                    } else {
                        adj_matched.push((entry.ring_idx, entry.seg_idx));
                    }
                }
            } else {
                seg_map.insert(
                    key,
                    SegEntry {
                        is_target: false,
                        ring_idx: r_idx,
                        seg_idx: s_idx,
                        p0: k0,
                        p1: k1,
                        count: 1,
                    },
                );
            }
        }
    }

    for (r, s) in target_matched {
        target_rings[r].mark_matched(s);
    }
    for (r, s) in adj_matched {
        adj_rings[r].mark_matched(s);
    }
    for (r, s) in target_invalid {
        target_rings[r].mark_invalid(s);
    }
}

fn mark_invalid_interacting_segments(
    target_rings: &mut [CoverageRing],
    adj_rings: &[CoverageRing],
    adj_query_env: &Envelope,
    gap_width: f64,
) -> GeosResult<()> {
    // Build spatial index over adjacent ring segments intersecting adj_query_env.
    let mut adj_seg_count = 0usize;
    for ring in adj_rings {
        adj_seg_count += ring.num_segments();
    }
    if adj_seg_count == 0 {
        return Ok(());
    }

    let mut seg_tree = TemplateSTRtree::<(usize, usize)>::with_capacities(10, adj_seg_count)?;
    for (ar_idx, ring) in adj_rings.iter().enumerate() {
        for ai in 0..ring.num_segments() {
            let (a0, a1) = ring.segment(ai);
            let env = Envelope::from_coords(&a0, &a1);
            if env.intersects(adj_query_env) {
                seg_tree.insert(&env, (ar_idx, ai));
            }
        }
    }
    seg_tree.build();

    let mut li = LineIntersector::new();

    for target_ring in target_rings.iter_mut() {
        for ti in 0..target_ring.num_segments() {
            if target_ring.is_invalid(ti) {
                continue;
            }
            let (t0, t1) = target_ring.segment(ti);
            let mut q_env = Envelope::from_coords(&t0, &t1);
            if gap_width > 0.0 {
                q_env.expand_by_distance(gap_width);
            }

            let candidates = seg_tree.query_built_to_vec(&q_env);
            for &&(ar_idx, ai) in &candidates {
                let adj_ring = &adj_rings[ar_idx];
                if is_invalid_segment_pair(target_ring, ti, adj_ring, ai, gap_width, &mut li) {
                    target_ring.mark_invalid(ti);
                    break;
                }
            }
        }
    }

    Ok(())
}

fn is_invalid_segment_pair(
    target_ring: &CoverageRing,
    ti: usize,
    adj_ring: &CoverageRing,
    ai: usize,
    gap_width: f64,
    li: &mut LineIntersector,
) -> bool {
    let (t0, t1) = target_ring.segment(ti);
    let (a0, a1) = adj_ring.segment(ai);

    // Exact same segment: same direction = overlap (invalid), opposite direction = valid shared edge.
    if t0 == a0 && t1 == a1 {
        return true;
    }
    if t0 == a1 && t1 == a0 {
        return false;
    }

    li.compute_intersection(&t0, &t1, &a0, &a1);
    if li.has_intersection() {
        // Proper crossing, collinear partial overlap, or T-junction (endpoint in interior of other segment).
        if li.is_proper() || li.get_intersection_num() >= 2 || li.is_interior_intersection() {
            return true;
        }

        // Single endpoint-to-endpoint touch: check vertex topology via PolygonNodeTopology.
        let (t_vert_idx, t_other, a_vert_idx, a_other, node_pt, opposite_flow) = if t0 == a0 {
            (ti, t1, ai, a1, t0, false)
        } else if t0 == a1 {
            (ti, t1, (ai + 1) % adj_ring.num_segments(), a0, t0, true)
        } else if t1 == a0 {
            ((ti + 1) % target_ring.num_segments(), t0, ai, a1, t1, true)
        } else {
            (
                (ti + 1) % target_ring.num_segments(),
                t0,
                (ai + 1) % adj_ring.num_segments(),
                a0,
                t1,
                false,
            )
        };

        let t_prev = target_ring.prev_vertex(t_vert_idx);
        let t_next = target_ring.next_vertex(t_vert_idx);
        let a_prev = adj_ring.prev_vertex(a_vert_idx);
        let a_next = adj_ring.next_vertex(a_vert_idx);

        if PolygonNodeTopology::is_crossing(&node_pt, &t_prev, &t_next, &a_prev, &a_next) {
            return true;
        }
        // `PolygonNodeTopology::is_interior_segment` requires the test ray not to be
        // collinear with either corner ray (collinear overlaps are already handled directly).
        if PolygonNodeTopology::compare_angle(&node_pt, &t_other, &a_prev) != 0
            && PolygonNodeTopology::compare_angle(&node_pt, &t_other, &a_next) != 0
            && PolygonNodeTopology::is_interior_segment(&node_pt, &a_prev, &a_next, &t_other)
        {
            return true;
        }
        if PolygonNodeTopology::compare_angle(&node_pt, &a_other, &t_prev) != 0
            && PolygonNodeTopology::compare_angle(&node_pt, &a_other, &t_next) != 0
            && PolygonNodeTopology::is_interior_segment(&node_pt, &t_prev, &t_next, &a_other)
        {
            return true;
        }

        // Narrow acute exterior wedge gap between two unmatched segments meeting at `node_pt`.
        if gap_width > 0.0
            && opposite_flow
            && !target_ring.is_matched(ti)
            && !adj_ring.is_matched(ai)
            && is_narrow_wedge_gap(t0, t1, a0, a1, node_pt, t_other, a_other, gap_width)
        {
            return true;
        }

        return false;
    }

    // Disjoint segments: check for narrow exterior-facing gap when gap_width > 0.
    if gap_width > 0.0 && !target_ring.is_matched(ti) && !adj_ring.is_matched(ai) {
        let dist = Distance::segment_to_segment(&t0, &t1, &a0, &a1);
        if dist < gap_width && is_facing_exterior(t0, t1, a0, a1) {
            return true;
        }
    }

    false
}

/// Tests whether two segments sharing `node_pt` with opposite ring flow form a narrow
/// exterior-facing acute wedge with perpendicular span `< gap_width`.
#[allow(clippy::too_many_arguments)]
fn is_narrow_wedge_gap(
    t0: CoordinateXY,
    t1: CoordinateXY,
    a0: CoordinateXY,
    a1: CoordinateXY,
    node_pt: CoordinateXY,
    t_other: CoordinateXY,
    a_other: CoordinateXY,
    gap_width: f64,
) -> bool {
    let ux = t_other.x - node_pt.x;
    let uy = t_other.y - node_pt.y;
    let vx = a_other.x - node_pt.x;
    let vy = a_other.y - node_pt.y;

    // Must form a strictly acute angle (< 90 degrees).
    if ux * vx + uy * vy <= 0.0 {
        return false;
    }

    // Both segments must lie on each other's exterior (LEFT / CCW) side.
    if Orientation::index(&t0, &t1, &a_other) != Orientation::COUNTERCLOCKWISE {
        return false;
    }
    if Orientation::index(&a0, &a1, &t_other) != Orientation::COUNTERCLOCKWISE {
        return false;
    }

    let d1 = Distance::point_to_segment(&t_other, &a0, &a1);
    let d2 = Distance::point_to_segment(&a_other, &t0, &t1);
    d1.min(d2) < gap_width
}

/// Tests whether two disjoint directed coverage segments (interior on RIGHT, exterior on LEFT)
/// face each other across their exterior sides.
fn is_facing_exterior(
    t0: CoordinateXY,
    t1: CoordinateXY,
    a0: CoordinateXY,
    a1: CoordinateXY,
) -> bool {
    let seg_t = LineSegment::new(t0.into(), t1.into());
    let seg_a = LineSegment::new(a0.into(), a1.into());
    let [pt_t, pt_a] = seg_t.closest_points(&seg_a);

    let a_on_t_ext = match Orientation::index(&t0, &t1, &pt_a) {
        Orientation::COUNTERCLOCKWISE => true,
        Orientation::COLLINEAR => {
            Orientation::index(&t0, &t1, &a0) == Orientation::COUNTERCLOCKWISE
                || Orientation::index(&t0, &t1, &a1) == Orientation::COUNTERCLOCKWISE
        }
        _ => false,
    };
    if !a_on_t_ext {
        return false;
    }

    match Orientation::index(&a0, &a1, &pt_t) {
        Orientation::COUNTERCLOCKWISE => true,
        Orientation::COLLINEAR => {
            Orientation::index(&a0, &a1, &t0) == Orientation::COUNTERCLOCKWISE
                || Orientation::index(&a0, &a1, &t1) == Orientation::COUNTERCLOCKWISE
        }
        _ => false,
    }
}

fn mark_invalid_interior_rings(
    target_rings: &mut [CoverageRing],
    adj_geoms: &[&Geometry],
) -> GeosResult<()> {
    for &adj in adj_geoms {
        if !is_polygonal_geom(adj) || adj.is_empty() {
            continue;
        }
        let adj_env = adj.envelope_internal();
        let mut locator: Option<IndexedPointInAreaLocator> = None;

        for ring in target_rings.iter_mut() {
            if ring.is_all_invalid() || ring.is_all_matched() {
                continue;
            }
            if !ring.envelope.intersects(adj_env) {
                continue;
            }

            if locator.is_none() {
                locator = Some(IndexedPointInAreaLocator::new(adj)?);
            }
            let loc = locator.as_ref().expect("initialized above");

            if !ring.has_any_known() {
                // Disjoint ring: single vertex test determines whether entire ring lies inside adj.
                let pt = ring.coord(0);
                if loc.locate(&pt) == Location::Interior {
                    ring.mark_all_invalid();
                }
            } else {
                // Partially interacting ring: test midpoints of remaining unmatched segments.
                for s_idx in 0..ring.num_segments() {
                    if ring.is_invalid(s_idx) || ring.is_matched(s_idx) {
                        continue;
                    }
                    let (p0, p1) = ring.segment(s_idx);
                    let mid = CoordinateXY::new(0.5 * (p0.x + p1.x), 0.5 * (p0.y + p1.y));
                    if adj_env.contains_coord(&mid) && loc.locate(&mid) == Location::Interior {
                        ring.mark_invalid(s_idx);
                    }
                }
            }
        }
    }

    Ok(())
}

fn create_invalid_lines(
    target_rings: &[CoverageRing],
    gf: &GeometryFactory,
    srid: i32,
) -> GeosResult<Option<Geometry>> {
    let mut lines = Vec::new();
    for ring in target_rings {
        ring.extract_invalid_lines(gf, &mut lines)?;
    }
    if lines.is_empty() {
        return Ok(None);
    }
    let mut geom: Geometry = if lines.len() == 1 {
        lines.pop().expect("len == 1").into()
    } else {
        gf.create_multi_line_string(lines).into()
    };
    geom.set_srid(srid);
    Ok(Some(geom))
}
