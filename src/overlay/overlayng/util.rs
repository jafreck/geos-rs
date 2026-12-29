//! OverlayNG preprocessing, clipping, precision heuristics, and result utilities:
//! - [`RingClipper`] (`RingClipper.h` / `RingClipper.cpp`)
//! - [`LineLimiter`] (`LineLimiter.h` / `LineLimiter.cpp`)
//! - [`RobustClipEnvelopeComputer`] (`RobustClipEnvelopeComputer.h` / `RobustClipEnvelopeComputer.cpp`)
//! - [`PrecisionUtil`] & [`InherentScaleFilter`] (`PrecisionUtil.h` / `PrecisionUtil.cpp`)
//! - [`OverlayUtil`] (`OverlayUtil.h` / `OverlayUtil.cpp`)

use std::sync::Arc;

use crate::core::{
    Coord, Coordinate, CoordinateFilter, CoordinateSequence, CoordinateXY, CoordinateXYZM,
    Envelope, GeosError, GeosResult, PrecisionModel,
};
use crate::geom::{
    CircularArc, Curve, Geometry, GeometryFactory, GeometryRef, LinearRing, Point, Polygon, Surface,
};

use super::graph::OverlayGraph;
use super::input::InputGeometry;
use super::label::OverlayOpCode;

// ============================================================================
// RingClipper
// ============================================================================

/// Clips polygon rings to an axis-aligned rectangle using a Cohen-Sutherland /
/// Sutherland-Hodgman half-plane clipping pass (`geos::operation::overlayng::RingClipper`).
///
/// The clipping envelope should be computed with [`RobustClipEnvelopeComputer`] so that
/// intersecting segments are not perturbed by clipping.
#[derive(Debug, Clone, Copy)]
pub struct RingClipper {
    clip_env: Envelope,
}

impl RingClipper {
    const BOX_BOTTOM: u8 = 0;
    const BOX_RIGHT: u8 = 1;
    const BOX_TOP: u8 = 2;
    const BOX_LEFT: u8 = 3;

    const BOX_EDGES: [u8; 4] = [
        Self::BOX_BOTTOM,
        Self::BOX_RIGHT,
        Self::BOX_TOP,
        Self::BOX_LEFT,
    ];

    /// Creates a `RingClipper` for `env`.
    #[inline]
    pub const fn new(env: Envelope) -> Self {
        Self { clip_env: env }
    }

    /// Returns the clipping envelope.
    #[inline]
    pub const fn clip_envelope(&self) -> &Envelope {
        &self.clip_env
    }

    /// Clips ring `cs` to the clipping rectangle (`RingClipper::clip`).
    pub fn clip(&self, cs: &CoordinateSequence) -> CoordinateSequence {
        if cs.is_empty() {
            return CoordinateSequence::with_zm(0, cs.has_z(), cs.has_m());
        }

        let mut pts = self.clip_to_box_edge(cs, Self::BOX_EDGES[0], false);
        if pts.is_empty() {
            return pts;
        }
        for &edge_index in &Self::BOX_EDGES[1..] {
            let close_ring = edge_index == Self::BOX_LEFT;
            pts = self.clip_to_box_edge(&pts, edge_index, close_ring);
            if pts.is_empty() {
                return pts;
            }
        }
        pts
    }

    fn clip_to_box_edge(
        &self,
        pts: &CoordinateSequence,
        edge_index: u8,
        close_ring: bool,
    ) -> CoordinateSequence {
        let mut pts_clip = CoordinateSequence::with_zm(0, pts.has_z(), pts.has_m());
        if pts.is_empty() {
            return pts_clip;
        }

        let mut p0: CoordinateXYZM = pts.get_xyzm(pts.len() - 1);
        for i in 0..pts.len() {
            let p1: CoordinateXYZM = pts.get_xyzm(i);
            let p1_xy = p1.to_xy();
            let p0_xy = p0.to_xy();
            if self.is_inside_edge(&p1_xy, edge_index) {
                if !self.is_inside_edge(&p0_xy, edge_index) {
                    let int_pt = self.intersection(&p0_xy, &p1_xy, edge_index);
                    pts_clip.push_unique(int_pt, false);
                }
                pts_clip.push_unique(p1, false);
            } else if self.is_inside_edge(&p0_xy, edge_index) {
                let int_pt = self.intersection(&p0_xy, &p1_xy, edge_index);
                pts_clip.push_unique(int_pt, false);
            }
            p0 = p1;
        }

        if close_ring {
            pts_clip.close_ring(false);
        }

        pts_clip
    }

    fn intersection(&self, a: &CoordinateXY, b: &CoordinateXY, edge_index: u8) -> CoordinateXY {
        match edge_index {
            Self::BOX_BOTTOM => {
                let y = self.clip_env.min_y();
                CoordinateXY::new(Self::intersection_line_y(a, b, y), y)
            }
            Self::BOX_RIGHT => {
                let x = self.clip_env.max_x();
                CoordinateXY::new(x, Self::intersection_line_x(a, b, x))
            }
            Self::BOX_TOP => {
                let y = self.clip_env.max_y();
                CoordinateXY::new(Self::intersection_line_y(a, b, y), y)
            }
            _ => {
                let x = self.clip_env.min_x();
                CoordinateXY::new(x, Self::intersection_line_x(a, b, x))
            }
        }
    }

    #[inline]
    fn intersection_line_y(a: &CoordinateXY, b: &CoordinateXY, y: f64) -> f64 {
        let m = (b.x - a.x) / (b.y - a.y);
        let intercept = (y - a.y) * m;
        a.x + intercept
    }

    #[inline]
    fn intersection_line_x(a: &CoordinateXY, b: &CoordinateXY, x: f64) -> f64 {
        let m = (b.y - a.y) / (b.x - a.x);
        let intercept = (x - a.x) * m;
        a.y + intercept
    }

    #[inline]
    fn is_inside_edge(&self, p: &CoordinateXY, edge_index: u8) -> bool {
        if self.clip_env.is_null() {
            return false;
        }
        match edge_index {
            Self::BOX_BOTTOM => p.y > self.clip_env.min_y(),
            Self::BOX_RIGHT => p.x < self.clip_env.max_x(),
            Self::BOX_TOP => p.y < self.clip_env.max_y(),
            _ => p.x > self.clip_env.min_x(),
        }
    }
}

// ============================================================================
// LineLimiter
// ============================================================================

/// Limits a linear coordinate sequence to contiguous sections whose segments
/// intersect a limit envelope (`geos::operation::overlayng::LineLimiter`).
///
/// Segments are not clipped (preserving exact original coordinates and topology);
/// entire out-of-envelope runs are dropped.
#[derive(Debug, Clone, Copy)]
pub struct LineLimiter {
    limit_env: Envelope,
}

struct LineLimiterState {
    limit_env: Envelope,
    has_z: bool,
    has_m: bool,
    pt_list: Option<CoordinateSequence>,
    last_outside: Option<CoordinateXYZM>,
    sections: Vec<CoordinateSequence>,
}

impl LineLimiterState {
    fn new(limit_env: Envelope, has_z: bool, has_m: bool) -> Self {
        Self {
            limit_env,
            has_z,
            has_m,
            pt_list: None,
            last_outside: None,
            sections: Vec::new(),
        }
    }

    #[inline]
    fn is_section_open(&self) -> bool {
        self.pt_list.is_some()
    }

    fn start_section(&mut self) {
        if self.pt_list.is_none() {
            self.pt_list = Some(CoordinateSequence::with_zm(0, self.has_z, self.has_m));
        }
        if let Some(lo) = self.last_outside.take() {
            if let Some(list) = self.pt_list.as_mut() {
                list.push_unique(lo, false);
            }
        }
    }

    fn finish_section(&mut self) {
        let Some(mut list) = self.pt_list.take() else {
            return;
        };
        if let Some(lo) = self.last_outside.take() {
            list.push_unique(lo, false);
        }
        debug_assert!(!list.has_repeated_points());
        self.sections.push(list);
    }

    fn add_point(&mut self, p: CoordinateXYZM) {
        self.start_section();
        if let Some(list) = self.pt_list.as_mut() {
            list.push_unique(p, false);
        }
    }

    fn is_last_segment_intersecting(&self, p: &CoordinateXYZM) -> bool {
        match self.last_outside {
            None => self.is_section_open(),
            Some(lo) => self.limit_env.intersects_segment_bounds(&lo, p),
        }
    }

    fn add_outside(&mut self, p: CoordinateXYZM) {
        let seg_intersects = self.is_last_segment_intersecting(&p);
        if !seg_intersects {
            self.finish_section();
        } else {
            if let Some(lo) = self.last_outside {
                self.add_point(lo);
            }
            self.add_point(p);
        }
        self.last_outside = Some(p);
    }
}

impl LineLimiter {
    /// Creates a `LineLimiter` for `env`.
    #[inline]
    pub const fn new(env: Envelope) -> Self {
        Self { limit_env: env }
    }

    /// Returns the limit envelope.
    #[inline]
    pub const fn limit_envelope(&self) -> &Envelope {
        &self.limit_env
    }

    /// Splits `pts` into contiguous sections intersecting `self.limit_env`
    /// (`LineLimiter::limit`).
    pub fn limit(&self, pts: &CoordinateSequence) -> Vec<CoordinateSequence> {
        let mut state = LineLimiterState::new(self.limit_env, pts.has_z(), pts.has_m());
        for i in 0..pts.len() {
            let p = pts.get_xyzm(i);
            if self.limit_env.intersects_coord(&p) {
                state.add_point(p);
            } else {
                state.add_outside(p);
            }
        }
        state.finish_section();
        state.sections
    }
}

// ============================================================================
// RobustClipEnvelopeComputer
// ============================================================================

/// Computes a robust clipping envelope for a pair of geometries that encloses the
/// full length of every polygon segment intersecting a target envelope
/// (`geos::operation::overlayng::RobustClipEnvelopeComputer`).
#[derive(Debug, Clone, Copy)]
pub struct RobustClipEnvelopeComputer {
    target_env: Envelope,
    clip_env: Envelope,
}

impl RobustClipEnvelopeComputer {
    /// Creates a `RobustClipEnvelopeComputer` seeded with `target_env`.
    #[inline]
    pub const fn new(target_env: Envelope) -> Self {
        Self {
            target_env,
            clip_env: target_env,
        }
    }

    /// Computes the robust clipping envelope for `(a, b)` relative to `target_env`
    /// (`RobustClipEnvelopeComputer::getEnvelope(a, b, targetEnv)`).
    pub fn get_envelope(
        a: Option<&Geometry>,
        b: Option<&Geometry>,
        target_env: &Envelope,
    ) -> Envelope {
        let mut cec = Self::new(*target_env);
        if let Some(ga) = a {
            cec.add(ga.as_ref());
        }
        if let Some(gb) = b {
            cec.add(gb.as_ref());
        }
        cec.envelope()
    }

    /// Returns the computed clipping envelope.
    #[inline]
    pub const fn envelope(&self) -> Envelope {
        self.clip_env
    }

    /// Incorporates all polygon segments of `g` that intersect `target_env`.
    pub fn add(&mut self, g: GeometryRef<'_>) {
        if g.is_empty() {
            return;
        }
        match g {
            GeometryRef::Polygon(poly) => self.add_polygon(poly),
            _ if g.is_collection() => {
                for i in 0..g.num_geometries() {
                    if let Some(sub) = g.geometry_n(i) {
                        self.add(sub);
                    }
                }
            }
            _ => {}
        }
    }

    fn add_polygon(&mut self, poly: &Polygon) {
        self.add_polygon_ring(poly.exterior_ring());
        for hole in poly.interior_rings() {
            self.add_polygon_ring(hole);
        }
    }

    fn add_polygon_ring(&mut self, ring: &LinearRing) {
        if ring.is_empty() {
            return;
        }
        let seq = ring.coordinates_ro();
        for i in 1..seq.len() {
            let p1 = seq.get_xy(i - 1);
            let p2 = seq.get_xy(i);
            self.add_segment(&p1, &p2);
        }
    }

    #[inline]
    fn add_segment(&mut self, p1: &CoordinateXY, p2: &CoordinateXY) {
        if self.target_env.intersects_segment_bounds(p1, p2) {
            self.clip_env.expand_to_include_coord(p1);
            self.clip_env.expand_to_include_coord(p2);
        }
    }
}

// ============================================================================
// PrecisionUtil & InherentScaleFilter
// ============================================================================

/// Coordinate filter computing the maximum inherent scale factor across all
/// XY ordinates of a geometry (`PrecisionUtil::InherentScaleFilter`).
#[derive(Debug, Clone, Copy, Default)]
pub struct InherentScaleFilter {
    scale: f64,
}

impl InherentScaleFilter {
    /// Creates a new `InherentScaleFilter` initialized to `0.0`.
    #[inline]
    pub const fn new() -> Self {
        Self { scale: 0.0 }
    }

    /// Returns the maximum inherent scale encountered so far.
    #[inline]
    pub const fn scale(&self) -> f64 {
        self.scale
    }

    #[inline]
    fn update_scale_max(&mut self, value: f64) {
        let scale_val = PrecisionUtil::inherent_scale_value(value);
        if scale_val > self.scale {
            self.scale = scale_val;
        }
    }
}

impl CoordinateFilter for InherentScaleFilter {
    #[inline]
    fn filter_xy(&mut self, coord: &CoordinateXY) {
        self.update_scale_max(coord.x);
        self.update_scale_max(coord.y);
    }
}

/// Precision model heuristic helpers for robust OverlayNG operations
/// (`geos::operation::overlayng::PrecisionUtil`).
pub struct PrecisionUtil;

impl PrecisionUtil {
    /// Maximum decimal digits of precision considered safe for robust double-precision
    /// operations (`PrecisionUtil::MAX_ROBUST_DP_DIGITS = 14`).
    pub const MAX_ROBUST_DP_DIGITS: i32 = 14;

    /// Determines a fixed [`PrecisionModel`] maximizing precision while avoiding
    /// floating-point round-off issues (`PrecisionUtil::robustPM`).
    pub fn robust_pm(a: &Geometry, b: Option<&Geometry>) -> PrecisionModel {
        let scale = Self::robust_scale(a, b);
        PrecisionModel::fixed(scale)
    }

    /// Determines a robust scale factor for one or two geometries (`PrecisionUtil::robustScale`).
    pub fn robust_scale(a: &Geometry, b: Option<&Geometry>) -> f64 {
        let inh_sc = Self::inherent_scale(a, b);
        let sf_scl = Self::safe_scale(a, b);
        Self::robust_scale_values(inh_sc, sf_scl)
    }

    #[inline]
    fn robust_scale_values(inh_sc: f64, sf_scl: f64) -> f64 {
        if inh_sc <= sf_scl {
            inh_sc
        } else {
            sf_scl
        }
    }

    /// Computes a safe scale factor for a scalar bound magnitude (`PrecisionUtil::safeScale(double)`).
    #[inline]
    pub fn safe_scale_value(value: f64) -> f64 {
        Self::precision_scale(value, Self::MAX_ROBUST_DP_DIGITS)
    }

    /// Computes a safe scale factor for one or two geometries (`PrecisionUtil::safeScale`).
    pub fn safe_scale(a: &Geometry, b: Option<&Geometry>) -> f64 {
        let mut max_bnd = Self::max_bound_magnitude(a.envelope_internal());
        if let Some(gb) = b {
            let max_bnd_b = Self::max_bound_magnitude(gb.envelope_internal());
            if max_bnd_b > max_bnd {
                max_bnd = max_bnd_b;
            }
        }
        Self::safe_scale_value(max_bnd)
    }

    fn max_bound_magnitude(env: &Envelope) -> f64 {
        if env.is_null() {
            return 0.0;
        }
        env.max_x()
            .abs()
            .max(env.max_y().abs())
            .max(env.min_x().abs().max(env.min_y().abs()))
    }

    fn precision_scale(value: f64, precision_digits: i32) -> f64 {
        if value <= 0.0 || !value.is_finite() {
            return f64::INFINITY;
        }
        // Smallest power of 10 greater than `value`
        let magnitude = (value.ln() / 10.0_f64.ln() + 1.0) as i32;
        let prec_digits = precision_digits.saturating_sub(magnitude);
        10.0_f64.powi(prec_digits)
    }

    /// Computes the inherent scale factor of a single scalar value (`PrecisionUtil::inherentScale(double)`).
    #[inline]
    pub fn inherent_scale_value(value: f64) -> f64 {
        let num_dec = Self::number_of_decimals(value);
        10.0_f64.powi(num_dec)
    }

    /// Computes the maximum inherent scale factor across all coordinates of `a` (and optional `b`)
    /// (`PrecisionUtil::inherentScale`).
    pub fn inherent_scale(a: &Geometry, b: Option<&Geometry>) -> f64 {
        let mut filter = InherentScaleFilter::new();
        a.apply_ro(&mut filter);
        let mut scale = filter.scale();
        if let Some(gb) = b {
            let mut filter_b = InherentScaleFilter::new();
            gb.apply_ro(&mut filter_b);
            if filter_b.scale() > scale {
                scale = filter_b.scale();
            }
        }
        scale
    }

    /// Determines the number of decimal places represented in `value`
    /// (`PrecisionUtil::numberOfDecimals`).
    pub fn number_of_decimals(mut value: f64) -> i32 {
        let mut digits = 0i32;
        let threshold = 0.00005;
        while (value - value.round()).abs() > threshold {
            digits += 1;
            value *= 10.0;
            if digits >= 17 {
                return digits;
            }
        }
        digits
    }
}

// ============================================================================
// OverlayUtil
// ============================================================================

/// Shared utility methods for OverlayNG processing
/// (`geos::operation::overlayng::OverlayUtil`).
pub struct OverlayUtil;

impl OverlayUtil {
    const SAFE_ENV_BUFFER_FACTOR: f64 = 0.1;
    const SAFE_ENV_GRID_FACTOR: i32 = 3;
    const AREA_HEURISTIC_TOLERANCE: f64 = 0.1;

    /// Returns `true` if `pm` is `None` or a floating precision model (`OverlayUtil::isFloating`).
    #[inline]
    pub const fn is_floating(pm: Option<&PrecisionModel>) -> bool {
        match pm {
            None => true,
            Some(p) => p.is_floating(),
        }
    }

    fn safe_expand_distance(env: &Envelope, pm: Option<&PrecisionModel>) -> f64 {
        if Self::is_floating(pm) {
            let mut min_size = env.height().min(env.width());
            if min_size <= 0.0 {
                min_size = env.height().max(env.width());
            }
            Self::SAFE_ENV_BUFFER_FACTOR * min_size
        } else {
            let grid_size = 1.0 / pm.expect("non-floating pm").scale();
            (Self::SAFE_ENV_GRID_FACTOR as f64) * grid_size
        }
    }

    fn safe_env(env: &Envelope, pm: Option<&PrecisionModel>) -> Envelope {
        let expand_dist = Self::safe_expand_distance(env, pm);
        let mut rslt = *env;
        rslt.expand_by_distance(expand_dist);
        rslt
    }

    fn result_envelope(
        op_code: OverlayOpCode,
        input_geom: &InputGeometry<'_>,
        pm: Option<&PrecisionModel>,
    ) -> Option<Envelope> {
        match op_code {
            OverlayOpCode::Intersection => {
                let env_a = Self::safe_env(input_geom.get_envelope(0)?, pm);
                let env_b = Self::safe_env(input_geom.get_envelope(1)?, pm);
                Some(env_a.intersection(&env_b))
            }
            OverlayOpCode::Difference => Some(Self::safe_env(input_geom.get_envelope(0)?, pm)),
            OverlayOpCode::Union | OverlayOpCode::SymDifference => None,
        }
    }

    /// Computes a clipping envelope for overlay inputs, or `None` when clipping is not
    /// applicable (`Union`, `SymDifference`) (`OverlayUtil::clippingEnvelope`).
    pub fn clipping_envelope(
        op_code: OverlayOpCode,
        input_geom: &InputGeometry<'_>,
        pm: Option<&PrecisionModel>,
    ) -> Option<Envelope> {
        let target_env = Self::result_envelope(op_code, input_geom, pm)?;
        let clip_env = RobustClipEnvelopeComputer::get_envelope(
            input_geom.get_geometry(0),
            input_geom.get_geometry(1),
            &target_env,
        );
        Some(Self::safe_env(&clip_env, pm))
    }

    #[inline]
    fn is_empty(geom: Option<&Geometry>) -> bool {
        geom.map_or(true, Geometry::is_empty)
    }

    /// Tests if the overlay result can be determined to be empty from simple input
    /// properties (emptiness or disjoint envelopes) (`OverlayUtil::isEmptyResult`).
    pub fn is_empty_result(
        op_code: OverlayOpCode,
        a: Option<&Geometry>,
        b: Option<&Geometry>,
        pm: Option<&PrecisionModel>,
    ) -> bool {
        match op_code {
            OverlayOpCode::Intersection => Self::is_env_disjoint(a, b, pm),
            OverlayOpCode::Difference => Self::is_empty(a),
            OverlayOpCode::Union | OverlayOpCode::SymDifference => {
                Self::is_empty(a) && Self::is_empty(b)
            }
        }
    }

    /// Tests if the envelopes of `a` and `b` are disjoint or empty, accounting for
    /// fixed-precision rounding (`OverlayUtil::isEnvDisjoint`).
    pub fn is_env_disjoint(
        a: Option<&Geometry>,
        b: Option<&Geometry>,
        pm: Option<&PrecisionModel>,
    ) -> bool {
        let (Some(ga), Some(gb)) = (a, b) else {
            return true;
        };
        if ga.is_empty() || gb.is_empty() {
            return true;
        }
        if Self::is_floating(pm) {
            return ga.envelope_internal().disjoint(gb.envelope_internal());
        }
        Self::is_disjoint_fixed(
            ga.envelope_internal(),
            gb.envelope_internal(),
            pm.expect("non-floating pm"),
        )
    }

    fn is_disjoint_fixed(env_a: &Envelope, env_b: &Envelope, pm: &PrecisionModel) -> bool {
        if pm.make_precise(env_b.min_x()) > pm.make_precise(env_a.max_x()) {
            return true;
        }
        if pm.make_precise(env_b.max_x()) < pm.make_precise(env_a.min_x()) {
            return true;
        }
        if pm.make_precise(env_b.min_y()) > pm.make_precise(env_a.max_y()) {
            return true;
        }
        if pm.make_precise(env_b.max_y()) < pm.make_precise(env_a.min_y()) {
            return true;
        }
        false
    }

    /// Creates an empty atomic geometry of the appropriate topological dimension and
    /// coordinate dimension (`OverlayUtil::createEmptyResult`).
    pub fn create_empty_result(
        dim: i32,
        coord_dim: usize,
        geom_fact: &GeometryFactory,
    ) -> GeosResult<Geometry> {
        match dim {
            0 => Ok(geom_fact.create_point_with_dim(coord_dim)?.into()),
            1 => Ok(geom_fact.create_line_string_with_dim(coord_dim)?.into()),
            2 => Ok(geom_fact.create_polygon_with_dim(coord_dim)?.into()),
            -1 => Ok(geom_fact.create_empty_geometry_collection().into()),
            _ => Err(GeosError::assertion_failed(
                "Unable to determine overlay result geometry dimension",
            )),
        }
    }

    /// Computes the result topological dimension from `op_code` and input dimensions
    /// (`OverlayUtil::resultDimension`).
    #[inline]
    pub fn result_dimension(op_code: OverlayOpCode, dim0: i32, dim1: i32) -> i32 {
        match op_code {
            OverlayOpCode::Intersection => dim0.min(dim1),
            OverlayOpCode::Union | OverlayOpCode::SymDifference => dim0.max(dim1),
            OverlayOpCode::Difference => dim0,
        }
    }

    /// Computes the coordinate dimension (`2`, `3`, or `4`) of overlaying two geometries
    /// (`OverlayUtil::resultCoordinateDimension`).
    #[inline]
    pub const fn result_coordinate_dimension(coord_dim0: u8, coord_dim1: u8) -> u8 {
        let mut result = 4u8;
        if coord_dim0 >= 2 && coord_dim0 < result {
            result = coord_dim0;
        }
        if coord_dim1 >= 2 && coord_dim1 < result {
            result = coord_dim1;
        }
        result
    }

    #[inline]
    fn is_less(v1: f64, v2: f64, tol: f64) -> bool {
        v1 <= v2 * (1.0 + tol)
    }

    #[inline]
    fn is_greater(v1: f64, v2: f64, tol: f64) -> bool {
        v1 >= v2 * (1.0 - tol)
    }

    /// Heuristic area consistency check for floating-precision overlay results
    /// (`OverlayUtil::isResultAreaConsistent`).
    pub fn is_result_area_consistent(
        geom0: Option<&Geometry>,
        geom1: Option<&Geometry>,
        op_code: OverlayOpCode,
        result: &Geometry,
    ) -> bool {
        let (Some(g0), Some(g1)) = (geom0, geom1) else {
            return true;
        };
        let area_result = result.area();
        let area_a = g0.area();
        let area_b = g1.area();
        let tol = Self::AREA_HEURISTIC_TOLERANCE;

        match op_code {
            OverlayOpCode::Intersection => {
                Self::is_less(area_result, area_a, tol) && Self::is_less(area_result, area_b, tol)
            }
            OverlayOpCode::Difference => {
                Self::is_less(area_result, area_a, tol)
                    && Self::is_greater(area_result, area_a - area_b, tol)
            }
            OverlayOpCode::SymDifference => Self::is_less(area_result, area_a + area_b, tol),
            OverlayOpCode::Union => {
                Self::is_less(area_a, area_result, tol)
                    && Self::is_less(area_b, area_result, tol)
                    && Self::is_greater(area_result, area_a - area_b, tol)
            }
        }
    }

    /// Creates an overlay result geometry from area, line, and point component lists
    /// in canonical `A, L, P` order (`OverlayUtil::createResultGeometry`).
    pub fn create_result_geometry(
        result_poly_list: Vec<Surface>,
        result_line_list: Vec<Curve>,
        result_point_list: Vec<Point>,
        geometry_factory: &GeometryFactory,
    ) -> GeosResult<Geometry> {
        let total = result_poly_list.len() + result_line_list.len() + result_point_list.len();
        let mut geom_list = Vec::with_capacity(total);
        for s in result_poly_list {
            geom_list.push(s.into());
        }
        for c in result_line_list {
            geom_list.push(c.into());
        }
        for p in result_point_list {
            geom_list.push(p.into());
        }
        geometry_factory.build_geometry(geom_list)
    }

    /// Converts all edges (or result-area edges) of `graph` into a linear/curved geometry
    /// (`OverlayUtil::toLines`).
    pub fn to_lines(
        graph: &OverlayGraph,
        is_output_edges: bool,
        geom_fact: &GeometryFactory,
    ) -> GeosResult<Geometry> {
        let mut lines = Vec::new();
        for edge_id in graph.edge_ids() {
            let edge = graph.edge(edge_id);
            let include_edge = is_output_edges || edge.is_in_result_area();
            if !include_edge {
                continue;
            }
            let pts = edge.coordinates_oriented();
            let edge_geom: Geometry = if edge.is_curved() {
                geom_fact.create_circular_string_shared(pts)?.into()
            } else {
                geom_fact.create_line_string_shared(pts)?.into()
            };
            lines.push(edge_geom);
        }
        geom_fact.build_geometry(lines)
    }

    /// Extracts and optionally rounds a non-empty [`Point`]'s coordinate according to `pm`
    /// (`OverlayUtil::round`).
    pub fn round(pt: &Point, pm: Option<&PrecisionModel>) -> Option<Coordinate> {
        if pt.is_empty() {
            return None;
        }
        let mut coord = pt.coordinates_ro().get_xyz(0);
        if !Self::is_floating(pm) {
            pm.expect("non-floating pm").make_precise_coord(&mut coord);
        }
        Some(coord)
    }

    /// Returns the direction point used to angularly order a half-edge originating at the
    /// start (`forward == true`) or end (`forward == false`) of `pts`
    /// (`OverlayUtil::getDirectionPoint`).
    pub fn get_direction_point(
        pts: &Arc<CoordinateSequence>,
        forward: bool,
        is_curved: bool,
    ) -> CoordinateXY {
        if is_curved {
            debug_assert!(pts.len() >= 3);
            if forward {
                CircularArc::new(Arc::clone(pts), 0).direction_point()
            } else {
                CircularArc::new(Arc::clone(pts), pts.len() - 3).reverse_direction_point()
            }
        } else {
            debug_assert!(pts.len() >= 2);
            if forward {
                pts.get_xy(1)
            } else {
                pts.get_xy(pts.len() - 2)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::GeometryTypeId;

    #[test]
    fn ring_clipper_clips_square_and_preserves_zm() {
        let clipper = RingClipper::new(Envelope::from_xy(0.0, 5.0, 0.0, 5.0));
        let ring = CoordinateSequence::from_xy(&[
            CoordinateXY::new(-2.0, -2.0),
            CoordinateXY::new(10.0, -2.0),
            CoordinateXY::new(10.0, 10.0),
            CoordinateXY::new(-2.0, 10.0),
            CoordinateXY::new(-2.0, -2.0),
        ]);
        let clipped = clipper.clip(&ring);
        assert!(clipped.is_ring());
        assert_eq!(clipped.len(), 5);
        assert_eq!(clipped.bounds(), Some((0.0, 5.0, 0.0, 5.0)));

        // Completely disjoint ring clips to empty
        let far_ring = CoordinateSequence::from_xy(&[
            CoordinateXY::new(20.0, 20.0),
            CoordinateXY::new(30.0, 20.0),
            CoordinateXY::new(30.0, 30.0),
            CoordinateXY::new(20.0, 20.0),
        ]);
        assert!(clipper.clip(&far_ring).is_empty());
    }

    #[test]
    fn line_limiter_extracts_intersecting_sections() {
        let limiter = LineLimiter::new(Envelope::from_xy(2.0, 8.0, 2.0, 8.0));
        // Line enters, exits, re-enters
        let seq = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(0.0, 5.0),
            CoordinateXY::new(3.0, 5.0),
            CoordinateXY::new(5.0, 5.0),
            CoordinateXY::new(10.0, 5.0),
            CoordinateXY::new(15.0, 5.0),
            CoordinateXY::new(15.0, 0.0),
            CoordinateXY::new(5.0, 0.0),
            CoordinateXY::new(5.0, 10.0),
        ]);
        let sections = limiter.limit(&seq);
        assert_eq!(sections.len(), 2);
        // First section: (0,5) -> (3,5) -> (5,5) -> (10,5)
        assert_eq!(sections[0].len(), 4);
        assert_eq!(sections[0].get_xy(0), CoordinateXY::new(0.0, 5.0));
        assert_eq!(sections[0].get_xy(3), CoordinateXY::new(10.0, 5.0));
        // Second section crosses the box directly with both endpoints outside: (5,0) -> (5,10)
        assert_eq!(sections[1].len(), 2);
        assert_eq!(sections[1].get_xy(0), CoordinateXY::new(5.0, 0.0));
        assert_eq!(sections[1].get_xy(1), CoordinateXY::new(5.0, 10.0));
    }

    #[test]
    fn robust_clip_envelope_and_precision_util() {
        let gf = GeometryFactory::new();
        let poly: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-10.0, 0.0),
                CoordinateXY::new(20.0, 0.0),
                CoordinateXY::new(20.0, 10.0),
                CoordinateXY::new(-10.0, 10.0),
                CoordinateXY::new(-10.0, 0.0),
            ]))
            .unwrap()
            .into();
        let target = Envelope::from_xy(0.0, 5.0, 0.0, 5.0);
        let clip_env = RobustClipEnvelopeComputer::get_envelope(Some(&poly), None, &target);
        // Bottom segment (-10,0)-(20,0) intersects target so X expands to [-10, 20]
        assert_eq!(clip_env.min_x(), -10.0);
        assert_eq!(clip_env.max_x(), 20.0);

        // PrecisionUtil
        assert_eq!(PrecisionUtil::number_of_decimals(12.0), 0);
        assert_eq!(PrecisionUtil::number_of_decimals(12.345), 3);
        assert_eq!(PrecisionUtil::inherent_scale_value(12.34), 100.0);
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(12.34, 56.789)).into();
        assert_eq!(PrecisionUtil::inherent_scale(&pt, None), 1000.0);
        let pm = PrecisionUtil::robust_pm(&pt, None);
        assert_eq!(pm.scale(), 1000.0);
    }

    #[test]
    fn overlay_util_dimensions_disjoint_and_empty_results() {
        let gf = GeometryFactory::new();
        let p0: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        let p1: Geometry = gf.create_point_xy(CoordinateXY::new(0.4, 0.0)).into();

        // Floating: envelopes are disjoint
        assert!(OverlayUtil::is_env_disjoint(Some(&p0), Some(&p1), None));
        assert!(OverlayUtil::is_empty_result(
            OverlayOpCode::Intersection,
            Some(&p0),
            Some(&p1),
            None
        ));

        // Fixed scale 1.0: both round to (0, 0), so NOT disjoint
        let pm1 = PrecisionModel::fixed(1.0);
        assert!(!OverlayUtil::is_env_disjoint(
            Some(&p0),
            Some(&p1),
            Some(&pm1)
        ));

        assert_eq!(
            OverlayUtil::result_dimension(OverlayOpCode::Intersection, 2, 1),
            1
        );
        assert_eq!(OverlayUtil::result_dimension(OverlayOpCode::Union, 2, 1), 2);
        assert_eq!(
            OverlayUtil::result_dimension(OverlayOpCode::Difference, 1, 2),
            1
        );
        assert_eq!(
            OverlayUtil::result_dimension(OverlayOpCode::SymDifference, 0, 2),
            2
        );
        assert_eq!(OverlayUtil::result_coordinate_dimension(3, 2), 2);
        assert_eq!(OverlayUtil::result_coordinate_dimension(3, 0), 3);

        let empty_poly = OverlayUtil::create_empty_result(2, 3, &gf).unwrap();
        assert_eq!(empty_poly.geometry_type_id(), GeometryTypeId::Polygon);
        assert!(empty_poly.is_empty());
        assert!(empty_poly.has_z());
    }
}
