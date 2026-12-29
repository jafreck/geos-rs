//! Distance utilities and item-distance traits for STR-trees matching GEOS 3.15.1
//! (`EnvelopeUtil.h/cpp`, `ItemDistance.h`, `GeometryItemDistance.h/cpp`).

use std::cmp::Ordering;

use crate::core::{
    CoordinateSequence, CoordinateXY, Distance, Envelope, GeosResult, Location, Orientation,
};
use crate::geom::{
    CircularArc, CircularString, Curve, CurvePolygon, Geometry, GeometryLister, GeometryRef,
    Polygon, SimpleCurve,
};

/// Total ordering for `f64` values that treats `-0.0` and `+0.0` as equal and
/// never panics on `NaN`, while matching IEEE-754 `<` on all finite and
/// infinite numbers.
#[inline]
pub(crate) fn cmp_f64(a: f64, b: f64) -> Ordering {
    let a = if a == 0.0 { 0.0 } else { a };
    let b = if b == 0.0 { 0.0 } else { b };
    a.total_cmp(&b)
}

#[inline]
fn cpp_min(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

#[inline]
fn cpp_max(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

/// Envelope distance helpers (`geos::index::strtree::EnvelopeUtil`).
#[derive(Debug, Clone, Copy, Default)]
pub struct EnvelopeUtil;

impl EnvelopeUtil {
    /// Computes the maximum distance between any point in `env1` and any point
    /// in `env2` (`EnvelopeUtil::maximumDistance`).
    #[inline]
    pub fn maximum_distance(env1: &Envelope, env2: &Envelope) -> f64 {
        let minx = cpp_min(env1.min_x(), env2.min_x());
        let miny = cpp_min(env1.min_y(), env2.min_y());
        let maxx = cpp_max(env1.max_x(), env2.max_x());
        let maxy = cpp_max(env1.max_y(), env2.max_y());
        let dx = maxx - minx;
        let dy = maxy - miny;
        (dx * dx + dy * dy).sqrt()
    }
}

/// Distance metric between two items stored in an STR-tree
/// (`geos::index::strtree::ItemDistance`).
///
/// Used by branch-and-bound nearest-neighbor and `is_within_distance` queries.
/// For branch-and-bound pruning to remain exact, the returned item distance
/// must be greater than or equal to the minimum distance between the items'
/// bounding envelopes (or bounds).
pub trait ItemDistance<T> {
    /// Computes the distance between `item1` and `item2`.
    fn distance(&mut self, item1: &T, item2: &T) -> f64;
}

impl<T, D: ItemDistance<T> + ?Sized> ItemDistance<T> for &mut D {
    #[inline]
    fn distance(&mut self, item1: &T, item2: &T) -> f64 {
        (**self).distance(item1, item2)
    }
}

/// Closure adapter implementing [`ItemDistance`].
#[derive(Debug, Clone)]
pub struct FnItemDistance<F>(pub F);

impl<F> FnItemDistance<F> {
    /// Wraps closure `f` as an [`ItemDistance`].
    #[inline]
    pub const fn new(f: F) -> Self {
        Self(f)
    }
}

impl<T, F: FnMut(&T, &T) -> f64> ItemDistance<T> for FnItemDistance<F> {
    #[inline]
    fn distance(&mut self, item1: &T, item2: &T) -> f64 {
        (self.0)(item1, item2)
    }
}

/// Fallible distance metric between two items stored in an STR-tree.
///
/// Allows callers (such as C-API `GEOSSTRtree_nearest_generic` callbacks) to
/// abort a nearest-neighbor search and propagate a [`crate::core::GeosError`].
pub trait TryItemDistance<T> {
    /// Computes the distance between `item1` and `item2`, or returns an error.
    fn try_distance(&mut self, item1: &T, item2: &T) -> GeosResult<f64>;
}

impl<T, D: TryItemDistance<T> + ?Sized> TryItemDistance<T> for &mut D {
    #[inline]
    fn try_distance(&mut self, item1: &T, item2: &T) -> GeosResult<f64> {
        (**self).try_distance(item1, item2)
    }
}

/// Closure adapter implementing [`TryItemDistance`].
#[derive(Debug, Clone)]
pub struct FnTryItemDistance<F>(pub F);

impl<F> FnTryItemDistance<F> {
    /// Wraps fallible closure `f` as a [`TryItemDistance`].
    #[inline]
    pub const fn new(f: F) -> Self {
        Self(f)
    }
}

impl<T, F: FnMut(&T, &T) -> GeosResult<f64>> TryItemDistance<T> for FnTryItemDistance<F> {
    #[inline]
    fn try_distance(&mut self, item1: &T, item2: &T) -> GeosResult<f64> {
        (self.0)(item1, item2)
    }
}

/// Adapter exposing any infallible [`ItemDistance`] as a [`TryItemDistance`].
pub(crate) struct InfallibleDistance<'a, D: ?Sized>(pub &'a mut D);

impl<T, D: ItemDistance<T> + ?Sized> TryItemDistance<T> for InfallibleDistance<'_, D> {
    #[inline]
    fn try_distance(&mut self, item1: &T, item2: &T) -> GeosResult<f64> {
        Ok(self.0.distance(item1, item2))
    }
}

/// [`ItemDistance`] computing the Euclidean distance between two [`Envelope`]s.
#[derive(Debug, Clone, Copy, Default)]
pub struct EnvelopeItemDistance;

impl ItemDistance<Envelope> for EnvelopeItemDistance {
    #[inline]
    fn distance(&mut self, item1: &Envelope, item2: &Envelope) -> f64 {
        item1.distance(item2)
    }
}

impl ItemDistance<&Envelope> for EnvelopeItemDistance {
    #[inline]
    fn distance(&mut self, item1: &&Envelope, item2: &&Envelope) -> f64 {
        item1.distance(item2)
    }
}

/// [`ItemDistance`] computing the Euclidean distance between two [`Geometry`]
/// items (`geos::index::strtree::GeometryItemDistance`).
///
/// By default computes exact 2D Euclidean distance over points, linear and
/// curved geometries (`CircularString`, `CompoundCurve`, `CurvePolygon`,
/// `MultiCurve`, `MultiSurface`), polygons (including interior/hole
/// containment), and collections using `geos-core` and `geos-geom` predicates
/// without depending on higher-layer crates.
/// Callers with a specialized metric (such as `DistanceOp::distance` in
/// `geos-algorithm`) may also inject it via [`Self::with_metric`].
#[derive(Clone, Copy, Default)]
pub struct GeometryItemDistance {
    metric: Option<fn(&Geometry, &Geometry) -> f64>,
}

impl std::fmt::Debug for GeometryItemDistance {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("GeometryItemDistance")
            .field("custom_metric", &self.metric.is_some())
            .finish()
    }
}

impl GeometryItemDistance {
    /// Creates a `GeometryItemDistance` using the built-in 2D Euclidean metric.
    #[inline]
    pub const fn new() -> Self {
        Self { metric: None }
    }

    /// Creates a `GeometryItemDistance` delegating to a custom distance function.
    #[inline]
    pub const fn with_metric(metric: fn(&Geometry, &Geometry) -> f64) -> Self {
        Self {
            metric: Some(metric),
        }
    }

    /// Computes the distance between two geometries.
    pub fn geometry_distance(&self, g1: &Geometry, g2: &Geometry) -> f64 {
        if let Some(metric) = self.metric {
            return metric(g1, g2);
        }
        geometry_distance_ref(g1.as_ref(), g2.as_ref())
    }
}

impl ItemDistance<Geometry> for GeometryItemDistance {
    #[inline]
    fn distance(&mut self, item1: &Geometry, item2: &Geometry) -> f64 {
        self.geometry_distance(item1, item2)
    }
}

impl ItemDistance<&Geometry> for GeometryItemDistance {
    #[inline]
    fn distance(&mut self, item1: &&Geometry, item2: &&Geometry) -> f64 {
        self.geometry_distance(item1, item2)
    }
}

impl ItemDistance<GeometryRef<'_>> for GeometryItemDistance {
    #[inline]
    fn distance(&mut self, item1: &GeometryRef<'_>, item2: &GeometryRef<'_>) -> f64 {
        geometry_distance_ref(*item1, *item2)
    }
}

/// Computes the 2D Euclidean distance between two [`GeometryRef`] values.
///
/// Returns `f64::INFINITY` if either geometry is empty, matching GEOS
/// `DistanceOp::distance`.
pub(crate) fn geometry_distance_ref(g1: GeometryRef<'_>, g2: GeometryRef<'_>) -> f64 {
    if g1.is_empty() || g2.is_empty() {
        return f64::INFINITY;
    }

    if let (GeometryRef::Point(p1), GeometryRef::Point(p2)) = (g1, g2) {
        return match (p1.coordinate(), p2.coordinate()) {
            (Some(c1), Some(c2)) => c1.distance(&c2),
            _ => f64::INFINITY,
        };
    }

    let leaves1 = GeometryLister::to_vec(g1);
    let leaves2 = GeometryLister::to_vec(g2);

    let mut min_dist = f64::INFINITY;
    for a in &leaves1 {
        if a.is_empty() {
            continue;
        }
        let env_a = a.envelope_internal();
        for b in &leaves2 {
            if b.is_empty() {
                continue;
            }
            if env_a.distance(b.envelope_internal()) > min_dist {
                continue;
            }
            let d = atomic_distance(*a, *b);
            if d < min_dist {
                min_dist = d;
                if min_dist == 0.0 {
                    return 0.0;
                }
            }
        }
    }
    min_dist
}

/// Distance between two non-empty atomic (non-collection) geometries.
fn atomic_distance(a: GeometryRef<'_>, b: GeometryRef<'_>) -> f64 {
    // Check surface containment (Polygon and CurvePolygon) first so disjoint
    // boundaries where one geometry lies inside a surface return 0.0.
    if surface_contains_sample(a, b) || surface_contains_sample(b, a) {
        return 0.0;
    }

    // Compute exact minimum distance between all boundary/vertex components
    // (preserving circular arcs on curved geometries).
    let comps_a = extract_components(a);
    let comps_b = extract_components(b);

    let mut min_dist = f64::INFINITY;
    for ca in &comps_a {
        for cb in &comps_b {
            let d = component_distance(ca, cb, min_dist);
            if d < min_dist {
                min_dist = d;
                if min_dist == 0.0 {
                    return 0.0;
                }
            }
        }
    }
    min_dist
}

fn surface_contains_sample(surface: GeometryRef<'_>, other: GeometryRef<'_>) -> bool {
    let Some(pt) = sample_point(other) else {
        return false;
    };
    match surface {
        GeometryRef::Polygon(poly) => point_in_polygon(&pt, poly),
        GeometryRef::CurvePolygon(cp) => point_in_curve_polygon(&pt, cp),
        _ => false,
    }
}

fn sample_point(g: GeometryRef<'_>) -> Option<CoordinateXY> {
    match g {
        GeometryRef::Point(p) => p.coordinate(),
        GeometryRef::LineString(ls) => ls.coordinate(),
        GeometryRef::LinearRing(lr) => lr.coordinate(),
        GeometryRef::Polygon(poly) => poly.coordinate(),
        GeometryRef::CircularString(cs) => cs.coordinate(),
        GeometryRef::CompoundCurve(cc) => cc.coordinate(),
        GeometryRef::CurvePolygon(cp) => cp.coordinate(),
        _ => None,
    }
}

/// Atomic facet component extracted from a non-collection geometry for exact
/// Euclidean distance computation.
enum DistanceComponent<'a> {
    Point(CoordinateXY),
    Linear(&'a CoordinateSequence),
    Curved(&'a CircularString),
}

fn extract_components(g: GeometryRef<'_>) -> Vec<DistanceComponent<'_>> {
    let mut comps = Vec::new();
    match g {
        GeometryRef::Point(p) => {
            if let Some(c) = p.coordinate() {
                comps.push(DistanceComponent::Point(c));
            }
        }
        GeometryRef::LineString(ls) => {
            if !ls.is_empty() {
                comps.push(DistanceComponent::Linear(ls.coordinates_ro()));
            }
        }
        GeometryRef::LinearRing(lr) => {
            if !lr.is_empty() {
                comps.push(DistanceComponent::Linear(lr.coordinates_ro()));
            }
        }
        GeometryRef::Polygon(poly) => {
            if !poly.exterior_ring().is_empty() {
                comps.push(DistanceComponent::Linear(
                    poly.exterior_ring().coordinates_ro(),
                ));
            }
            for hole in poly.interior_rings() {
                if !hole.is_empty() {
                    comps.push(DistanceComponent::Linear(hole.coordinates_ro()));
                }
            }
        }
        GeometryRef::CircularString(cs) => {
            if !cs.is_empty() {
                comps.push(DistanceComponent::Curved(cs));
            }
        }
        GeometryRef::CompoundCurve(cc) => {
            for curve in cc.curves() {
                extract_simple_curve_component(curve, &mut comps);
            }
        }
        GeometryRef::CurvePolygon(cp) => {
            extract_curve_components(cp.exterior_ring(), &mut comps);
            for hole in cp.interior_rings() {
                extract_curve_components(hole, &mut comps);
            }
        }
        _ => {}
    }
    comps
}

fn extract_simple_curve_component<'a>(
    curve: &'a SimpleCurve,
    out: &mut Vec<DistanceComponent<'a>>,
) {
    match curve {
        SimpleCurve::LineString(ls) => {
            if !ls.is_empty() {
                out.push(DistanceComponent::Linear(ls.coordinates_ro()));
            }
        }
        SimpleCurve::LinearRing(lr) => {
            if !lr.is_empty() {
                out.push(DistanceComponent::Linear(lr.coordinates_ro()));
            }
        }
        SimpleCurve::CircularString(cs) => {
            if !cs.is_empty() {
                out.push(DistanceComponent::Curved(cs));
            }
        }
    }
}

fn extract_curve_components<'a>(curve: &'a Curve, out: &mut Vec<DistanceComponent<'a>>) {
    match curve {
        Curve::LineString(ls) => {
            if !ls.is_empty() {
                out.push(DistanceComponent::Linear(ls.coordinates_ro()));
            }
        }
        Curve::LinearRing(lr) => {
            if !lr.is_empty() {
                out.push(DistanceComponent::Linear(lr.coordinates_ro()));
            }
        }
        Curve::CircularString(cs) => {
            if !cs.is_empty() {
                out.push(DistanceComponent::Curved(cs));
            }
        }
        Curve::CompoundCurve(cc) => {
            for simple in cc.curves() {
                extract_simple_curve_component(simple, out);
            }
        }
    }
}

fn component_distance(a: &DistanceComponent<'_>, b: &DistanceComponent<'_>, min_dist: f64) -> f64 {
    match (a, b) {
        (DistanceComponent::Point(p1), DistanceComponent::Point(p2)) => p1.distance(p2),
        (DistanceComponent::Point(p), DistanceComponent::Linear(seq))
        | (DistanceComponent::Linear(seq), DistanceComponent::Point(p)) => {
            point_sequence_distance(p, seq)
        }
        (DistanceComponent::Point(p), DistanceComponent::Curved(cs))
        | (DistanceComponent::Curved(cs), DistanceComponent::Point(p)) => {
            point_circular_string_distance(p, cs, min_dist)
        }
        (DistanceComponent::Linear(sa), DistanceComponent::Linear(sb)) => {
            sequence_distance(sa, sb, min_dist)
        }
        (DistanceComponent::Curved(cs), DistanceComponent::Linear(seq))
        | (DistanceComponent::Linear(seq), DistanceComponent::Curved(cs)) => {
            circular_string_sequence_distance(cs, seq, min_dist)
        }
        (DistanceComponent::Curved(cs0), DistanceComponent::Curved(cs1)) => {
            circular_string_distance(cs0, cs1, min_dist)
        }
    }
}

fn point_sequence_distance(p: &CoordinateXY, seq: &CoordinateSequence) -> f64 {
    if seq.is_empty() {
        return f64::INFINITY;
    }
    if seq.len() == 1 {
        return p.distance(&seq.get_xy(0));
    }
    Distance::point_to_segment_string(p, seq).unwrap_or(f64::INFINITY)
}

fn point_circular_string_distance(p: &CoordinateXY, cs: &CircularString, mut min_dist: f64) -> f64 {
    if cs.is_empty() {
        return min_dist;
    }
    let pt_env = Envelope::from_coord(p);
    if cs.envelope_internal().distance(&pt_env) > min_dist {
        return min_dist;
    }
    for arc in cs.arcs() {
        if arc.envelope().distance(&pt_env) > min_dist {
            continue;
        }
        let d = arc.distance_point(p);
        if d < min_dist {
            min_dist = d;
            if min_dist == 0.0 {
                return 0.0;
            }
        }
    }
    min_dist
}

/// Exact Euclidean distance between two non-empty linear coordinate sequences
/// (single point or polyline segments).
fn sequence_distance(a: &CoordinateSequence, b: &CoordinateSequence, mut min_dist: f64) -> f64 {
    if a.is_empty() || b.is_empty() {
        return min_dist;
    }

    if a.len() == 1 && b.len() == 1 {
        return cpp_min(min_dist, a.get_xy(0).distance(&b.get_xy(0)));
    }
    if a.len() == 1 {
        return cpp_min(min_dist, point_sequence_distance(&a.get_xy(0), b));
    }
    if b.len() == 1 {
        return cpp_min(min_dist, point_sequence_distance(&b.get_xy(0), a));
    }

    for i in 0..a.len() - 1 {
        let a0 = a.get_xy(i);
        let a1 = a.get_xy(i + 1);
        let env_a = Envelope::from_coords(&a0, &a1);
        for j in 0..b.len() - 1 {
            let b0 = b.get_xy(j);
            let b1 = b.get_xy(j + 1);
            let env_b = Envelope::from_coords(&b0, &b1);
            if env_a.distance(&env_b) > min_dist {
                continue;
            }
            let d = Distance::segment_to_segment(&a0, &a1, &b0, &b1);
            if d < min_dist {
                min_dist = d;
                if min_dist == 0.0 {
                    return 0.0;
                }
            }
        }
    }
    min_dist
}

fn circular_string_sequence_distance(
    cs: &CircularString,
    seq: &CoordinateSequence,
    mut min_dist: f64,
) -> f64 {
    if cs.is_empty() || seq.is_empty() {
        return min_dist;
    }
    if seq.len() == 1 {
        return point_circular_string_distance(&seq.get_xy(0), cs, min_dist);
    }
    for arc in cs.arcs() {
        let arc_env = arc.envelope();
        for j in 0..seq.len() - 1 {
            let q0 = seq.get_xy(j);
            let q1 = seq.get_xy(j + 1);
            let seg_env = Envelope::from_coords(&q0, &q1);
            if arc_env.distance(&seg_env) > min_dist {
                continue;
            }
            let d = arc.distance_segment(&q0, &q1);
            if d < min_dist {
                min_dist = d;
                if min_dist == 0.0 {
                    return 0.0;
                }
            }
        }
    }
    min_dist
}

fn circular_string_distance(cs0: &CircularString, cs1: &CircularString, mut min_dist: f64) -> f64 {
    if cs0.is_empty() || cs1.is_empty() {
        return min_dist;
    }
    let env1 = cs1.envelope_internal();
    if cs0.envelope_internal().distance(env1) > min_dist {
        return min_dist;
    }
    for arc0 in cs0.arcs() {
        let arc_env0 = arc0.envelope();
        if arc_env0.distance(env1) > min_dist {
            continue;
        }
        for arc1 in cs1.arcs() {
            let arc_env1 = arc1.envelope();
            if arc_env0.distance(&arc_env1) > min_dist {
                continue;
            }
            let d = arc0.distance_arc(arc1);
            if d < min_dist {
                min_dist = d;
                if min_dist == 0.0 {
                    return 0.0;
                }
            }
        }
    }
    min_dist
}

/// Exact ray-crossing point-in-ring locator matching GEOS 3.15.1
/// (`geos::algorithm::RayCrossingCounter`), supporting both linear rings and
/// curved rings (`CircularString` / `CompoundCurve`).
struct RayCrossingCounter {
    point: CoordinateXY,
    crossing_count: usize,
    is_point_on_segment: bool,
}

impl RayCrossingCounter {
    fn new(point: CoordinateXY) -> Self {
        Self {
            point,
            crossing_count: 0,
            is_point_on_segment: false,
        }
    }

    fn locate_point_in_ring(point: CoordinateXY, ring: &CoordinateSequence) -> Location {
        if ring.len() < 4 {
            return Location::Exterior;
        }
        let mut rcc = Self::new(point);
        rcc.process_linear_sequence(ring);
        rcc.location()
    }

    fn locate_point_in_curve(point: CoordinateXY, ring: &Curve) -> Location {
        let mut rcc = Self::new(point);
        rcc.process_curve(ring);
        rcc.location()
    }

    fn location(&self) -> Location {
        if self.is_point_on_segment {
            return Location::Boundary;
        }
        if self.crossing_count % 2 == 1 {
            return Location::Interior;
        }
        Location::Exterior
    }

    fn process_curve(&mut self, curve: &Curve) {
        if self.is_point_on_segment {
            return;
        }
        match curve {
            Curve::LineString(ls) => self.process_linear_sequence(ls.coordinates_ro()),
            Curve::LinearRing(lr) => self.process_linear_sequence(lr.coordinates_ro()),
            Curve::CircularString(cs) => self.process_circular_string(cs),
            Curve::CompoundCurve(cc) => {
                for simple in cc.curves() {
                    match simple {
                        SimpleCurve::LineString(ls) => {
                            self.process_linear_sequence(ls.coordinates_ro());
                        }
                        SimpleCurve::LinearRing(lr) => {
                            self.process_linear_sequence(lr.coordinates_ro());
                        }
                        SimpleCurve::CircularString(cs) => {
                            self.process_circular_string(cs);
                        }
                    }
                    if self.is_point_on_segment {
                        return;
                    }
                }
            }
        }
    }

    fn process_linear_sequence(&mut self, seq: &CoordinateSequence) {
        if self.is_point_on_segment || seq.len() < 2 {
            return;
        }
        for i in 1..seq.len() {
            let p1 = seq.get_xy(i - 1);
            let p2 = seq.get_xy(i);
            self.count_segment(&p1, &p2);
            if self.is_point_on_segment {
                return;
            }
        }
    }

    fn process_circular_string(&mut self, cs: &CircularString) {
        if self.is_point_on_segment {
            return;
        }
        for arc in cs.arcs() {
            self.count_arc(arc);
            if self.is_point_on_segment {
                return;
            }
        }
    }

    fn count_segment(&mut self, p1: &CoordinateXY, p2: &CoordinateXY) {
        // Segment strictly to the left of the test point cannot cross the +x ray.
        if p1.x < self.point.x && p2.x < self.point.x {
            return;
        }

        // Check endpoints directly.
        if self.point.equals_2d(p1) || self.point.equals_2d(p2) {
            self.is_point_on_segment = true;
            return;
        }

        // Horizontal segments are not counted as crossings, only checked for boundary membership.
        if p1.y == self.point.y && p2.y == self.point.y {
            let (minx, maxx) = if p1.x <= p2.x {
                (p1.x, p2.x)
            } else {
                (p2.x, p1.x)
            };
            if self.point.x >= minx && self.point.x <= maxx {
                self.is_point_on_segment = true;
            }
            return;
        }

        // Non-horizontal segments crossing the horizontal ray to +x.
        if (p1.y > self.point.y && p2.y <= self.point.y)
            || (p2.y > self.point.y && p1.y <= self.point.y)
        {
            let mut sign = Orientation::index(p1, p2, &self.point);
            if sign == Orientation::COLLINEAR {
                self.is_point_on_segment = true;
                return;
            }
            if p2.y < p1.y {
                sign = -sign;
            }
            if sign > 0 {
                self.crossing_count += 1;
            }
        }
    }

    fn count_arc(&mut self, arc: &CircularArc) {
        if arc.is_linear() {
            let p0 = arc.p0();
            let p1 = arc.p1();
            let p2 = arc.p2();
            self.count_segment(&p0, &p1);
            if !self.is_point_on_segment {
                self.count_segment(&p1, &p2);
            }
            return;
        }

        let arc_env = arc.envelope();
        if arc_env.max_x() < self.point.x {
            return;
        }

        if arc_env.max_y() >= self.point.y && arc_env.min_y() <= self.point.y {
            if arc.contains_point(&self.point) {
                self.is_point_on_segment = true;
                return;
            }

            let int_pts = Self::points_intersecting_horizontal_ray(arc, &self.point);
            for pt in int_pts.into_iter().flatten() {
                if Self::should_count_crossing(arc, &pt) {
                    self.crossing_count += 1;
                }
            }
        }
    }

    fn should_count_crossing(arc: &CircularArc, q: &CoordinateXY) -> bool {
        let c = arc.center();

        // A single 3-point complete circle has no shared vertices with other arcs:
        // count any non-tangent crossing, ignore top/bottom tangents.
        if arc.is_circle() {
            return q.x != c.x;
        }

        // To avoid double-counting shared vertices, count an intersection if:
        // a) it is in the interior of the arc (non-tangent),
        // b) it is at p0 and the arc is directed upward at p0, or
        // c) it is at p2 and the arc is directed downward at p2.
        if q.equals_2d(&arc.p0()) {
            if arc.is_ccw() {
                q.x > c.x || (q.x == c.x && q.y < c.y)
            } else {
                q.x < c.x || (q.x == c.x && q.y < c.y)
            }
        } else if q.equals_2d(&arc.p2()) {
            if arc.is_ccw() {
                q.x < c.x || (q.x == c.x && q.y < c.y)
            } else {
                q.x > c.x || (q.x == c.x && q.y < c.y)
            }
        } else {
            q.x != c.x
        }
    }

    fn points_intersecting_horizontal_ray(
        arc: &CircularArc,
        origin: &CoordinateXY,
    ) -> [Option<CoordinateXY>; 2] {
        let c = arc.center();
        let r = arc.radius();
        let dy = origin.y - c.y;
        let dx = (r * r - dy * dy).max(0.0).sqrt();

        let mut int_pt1 = CoordinateXY::new(c.x - dx, origin.y);
        let mut int_pt2 = CoordinateXY::new(c.x + dx, origin.y);

        // Snap computed intersections to defining arc control points when aligned.
        let eps = 1e-14;
        for pt in arc.points() {
            if origin.y == pt.y {
                if int_pt1.distance(&pt) < eps {
                    int_pt1 = pt;
                }
                if int_pt2.distance(&pt) < eps {
                    int_pt2 = pt;
                }
            }
        }

        let mut ret = [None, None];
        let mut pos = 0;
        if int_pt1.x >= origin.x && arc.contains_point_on_circle(&int_pt1) {
            ret[pos] = Some(int_pt1);
            pos += 1;
        }
        if int_pt2 != int_pt1 && int_pt2.x >= origin.x && arc.contains_point_on_circle(&int_pt2) {
            ret[pos] = Some(int_pt2);
        }
        ret
    }
}

fn point_in_polygon(p: &CoordinateXY, poly: &Polygon) -> bool {
    if poly.is_empty() || !poly.envelope_internal().intersects_coord(p) {
        return false;
    }
    match RayCrossingCounter::locate_point_in_ring(*p, poly.exterior_ring().coordinates_ro()) {
        Location::Exterior | Location::None => return false,
        Location::Boundary => return true,
        Location::Interior => {}
    }
    for hole in poly.interior_rings() {
        if !hole.envelope_internal().intersects_coord(p) {
            continue;
        }
        match RayCrossingCounter::locate_point_in_ring(*p, hole.coordinates_ro()) {
            Location::Interior => return false,
            Location::Boundary => return true,
            Location::Exterior | Location::None => {}
        }
    }
    true
}

fn point_in_curve_polygon(p: &CoordinateXY, cp: &CurvePolygon) -> bool {
    if cp.is_empty() || !cp.envelope_internal().intersects_coord(p) {
        return false;
    }
    match RayCrossingCounter::locate_point_in_curve(*p, cp.exterior_ring()) {
        Location::Exterior | Location::None => return false,
        Location::Boundary => return true,
        Location::Interior => {}
    }
    for hole in cp.interior_rings() {
        if !hole.envelope_internal().intersects_coord(p) {
            continue;
        }
        match RayCrossingCounter::locate_point_in_curve(*p, hole) {
            Location::Interior => return false,
            Location::Boundary => return true,
            Location::Exterior | Location::None => {}
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::GeosError;
    use crate::geom::GeometryFactory;

    #[test]
    fn envelope_util_maximum_distance() {
        let e1 = Envelope::from_xy(0.0, 1.0, 0.0, 1.0);
        let e2 = Envelope::from_xy(3.0, 4.0, 3.0, 4.0);
        let max_d = EnvelopeUtil::maximum_distance(&e1, &e2);
        assert!((max_d - (32.0_f64).sqrt()).abs() < 1e-12);
        assert_eq!(max_d, e1.max_distance(&e2));
    }

    #[test]
    fn item_distance_adapters() {
        let mut env_dist = EnvelopeItemDistance;
        let e1 = Envelope::from_xy(0.0, 1.0, 0.0, 1.0);
        let e2 = Envelope::from_xy(4.0, 5.0, 5.0, 6.0);
        assert!((env_dist.distance(&e1, &e2) - 5.0).abs() < 1e-12);

        let mut fn_dist = FnItemDistance::new(|a: &i32, b: &i32| (a - b).abs() as f64);
        assert_eq!(fn_dist.distance(&10, &3), 7.0);

        let mut try_dist = FnTryItemDistance::new(|a: &i32, b: &i32| {
            if *a < 0 {
                Err(GeosError::illegal_argument("negative"))
            } else {
                Ok((a - b).abs() as f64)
            }
        });
        assert_eq!(try_dist.try_distance(&10, &4).unwrap(), 6.0);
        assert!(try_dist.try_distance(&-1, &4).is_err());
    }

    #[test]
    fn geometry_item_distance_points_lines_polygons_and_holes() {
        let gf = GeometryFactory::new();
        let mut dist = GeometryItemDistance::new();

        let p0: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        let p1: Geometry = gf.create_point_xy(CoordinateXY::new(3.0, 4.0)).into();
        let p_empty: Geometry = gf.create_empty(crate::geom::GeometryTypeId::Point).unwrap();

        assert!((dist.distance(&p0, &p1) - 5.0).abs() < 1e-12);
        assert!(dist.distance(&p0, &p_empty).is_infinite());

        let ls: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 2.0),
                CoordinateXY::new(10.0, 2.0),
            ]))
            .unwrap()
            .into();
        assert!((dist.distance(&p0, &ls) - 2.0).abs() < 1e-12);

        // Square [0..10] x [0..10] with hole [3..7] x [3..7]
        let shell = gf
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
                CoordinateXY::new(3.0, 3.0),
                CoordinateXY::new(7.0, 3.0),
                CoordinateXY::new(7.0, 7.0),
                CoordinateXY::new(3.0, 7.0),
                CoordinateXY::new(3.0, 3.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();

        let inside_solid: Geometry = gf.create_point_xy(CoordinateXY::new(1.5, 1.5)).into();
        let inside_hole: Geometry = gf.create_point_xy(CoordinateXY::new(5.0, 5.0)).into();
        let outside: Geometry = gf.create_point_xy(CoordinateXY::new(13.0, 5.0)).into();

        assert_eq!(dist.distance(&poly, &inside_solid), 0.0);
        assert!((dist.distance(&poly, &inside_hole) - 2.0).abs() < 1e-12);
        assert!((dist.distance(&poly, &outside) - 3.0).abs() < 1e-12);

        // Custom metric override
        let mut custom = GeometryItemDistance::with_metric(|_, _| 42.0);
        assert_eq!(custom.distance(&p0, &p1), 42.0);
    }

    #[test]
    fn geometry_item_distance_circular_string_point_segment_and_arc() {
        let gf = GeometryFactory::new();
        let mut dist = GeometryItemDistance::new();

        // Semicircle centered at (5, 0) with radius 5: (0,0) -> (5,5) -> (10,0)
        let cs: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 5.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap()
            .into();

        // Point directly on the circular arc at 135 deg: (5 - 5/sqrt(2), 5/sqrt(2))
        let pt_on_arc: Geometry = gf
            .create_point_xy(CoordinateXY::new(
                1.464_466_094_067_262_2,
                3.535_533_905_932_737_8,
            ))
            .into();
        assert!(dist.distance(&pt_on_arc, &cs) < 1e-12);
        assert!(dist.distance(&cs, &pt_on_arc) < 1e-12);

        // Point at center (5, 0) is at distance 5.0 from every point on the arc
        let pt_center: Geometry = gf.create_point_xy(CoordinateXY::new(5.0, 0.0)).into();
        assert!((dist.distance(&pt_center, &cs) - 5.0).abs() < 1e-12);

        // Point outside at (5, 8) is at distance 3.0 from arc apex (5, 5)
        let pt_outside: Geometry = gf.create_point_xy(CoordinateXY::new(5.0, 8.0)).into();
        assert!((dist.distance(&pt_outside, &cs) - 3.0).abs() < 1e-12);

        // LineString crossing the circular arc without crossing chords (0,0)-(5,5) or (5,5)-(10,0)
        let ls_intersect: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 3.0),
                CoordinateXY::new(1.0, 4.5),
            ]))
            .unwrap()
            .into();
        assert!(dist.distance(&cs, &ls_intersect) < 1e-12);
        assert!(dist.distance(&ls_intersect, &cs) < 1e-12);

        // LineString disjoint above the semicircle at y = 7.0 -> distance 2.0 to apex (5, 5)
        let ls_above: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 7.0),
                CoordinateXY::new(10.0, 7.0),
            ]))
            .unwrap()
            .into();
        assert!((dist.distance(&cs, &ls_above) - 2.0).abs() < 1e-12);

        // Concentric upper semicircle centered at (5, 0) with radius 3 -> arc-arc distance = 2.0
        let cs_inner: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(5.0, 3.0),
                CoordinateXY::new(8.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert!((dist.distance(&cs, &cs_inner) - 2.0).abs() < 1e-12);

        // Intersecting circular arcs -> distance 0.0
        let cs_crossing: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 2.0),
                CoordinateXY::new(5.0, 8.0),
                CoordinateXY::new(5.0, 2.0),
            ]))
            .unwrap()
            .into();
        assert!(dist.distance(&cs, &cs_crossing) < 1e-12);
    }

    #[test]
    fn geometry_item_distance_curve_polygon_containment_and_holes() {
        let gf = GeometryFactory::new();
        let mut dist = GeometryItemDistance::new();

        // Annulus CurvePolygon: outer circle R=4, inner circular hole R=2, centered at (0, 0)
        let outer = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(4.0, 0.0),
                CoordinateXY::new(0.0, 4.0),
                CoordinateXY::new(-4.0, 0.0),
                CoordinateXY::new(0.0, -4.0),
                CoordinateXY::new(4.0, 0.0),
            ]))
            .unwrap();
        let hole = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(0.0, 2.0),
                CoordinateXY::new(-2.0, 0.0),
                CoordinateXY::new(0.0, -2.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap();
        let annulus: Geometry = gf
            .create_curve_polygon(
                Curve::CircularString(outer),
                vec![Curve::CircularString(hole)],
            )
            .unwrap()
            .into();

        // Point strictly inside solid ring -> 0.0 (both argument orders)
        let pt_solid: Geometry = gf.create_point_xy(CoordinateXY::new(3.0, 0.0)).into();
        assert_eq!(dist.distance(&annulus, &pt_solid), 0.0);
        assert_eq!(dist.distance(&pt_solid, &annulus), 0.0);

        // Point on hole boundary -> 0.0
        let pt_hole_bdy: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 2.0)).into();
        assert_eq!(dist.distance(&annulus, &pt_hole_bdy), 0.0);

        // Point at center (inside hole) -> distance 2.0 to inner circular boundary
        let pt_in_hole: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        assert!((dist.distance(&annulus, &pt_in_hole) - 2.0).abs() < 1e-12);

        // Point outside outer circle -> distance 3.0 to outer boundary
        let pt_outside: Geometry = gf.create_point_xy(CoordinateXY::new(-7.0, 0.0)).into();
        assert!((dist.distance(&annulus, &pt_outside) - 3.0).abs() < 1e-12);

        // Point outside aligned with top/bottom tangents of the circle
        let pt_top_left: Geometry = gf.create_point_xy(CoordinateXY::new(-5.0, 4.0)).into();
        let expected_top = (25.0_f64 + 16.0).sqrt() - 4.0;
        assert!((dist.distance(&annulus, &pt_top_left) - expected_top).abs() < 1e-12);

        // 3-point complete circle CurvePolygon: center (1, 0), radius 1, p0 == p2 == (2, 0)
        let circle3 = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap();
        let disk3: Geometry = gf
            .create_curve_polygon_shell(Curve::CircularString(circle3))
            .unwrap()
            .into();
        let pt_disk_in: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 0.0)).into();
        let pt_disk_out_left: Geometry = gf.create_point_xy(CoordinateXY::new(-1.0, 0.0)).into();
        let pt_disk_out_bot: Geometry = gf.create_point_xy(CoordinateXY::new(-1.0, -1.0)).into();
        assert_eq!(dist.distance(&disk3, &pt_disk_in), 0.0);
        assert!((dist.distance(&disk3, &pt_disk_out_left) - 1.0).abs() < 1e-12);
        assert!((dist.distance(&disk3, &pt_disk_out_bot) - (5.0_f64.sqrt() - 1.0)).abs() < 1e-12);

        // D-shaped CurvePolygon with CompoundCurve shell (arc + straight segment)
        let arc_part = SimpleCurve::CircularString(
            gf.create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(0.0, 4.0),
            ]))
            .unwrap(),
        );
        let seg_part = SimpleCurve::LineString(
            gf.create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 4.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap(),
        );
        let d_shell = gf.create_compound_curve(vec![arc_part, seg_part]).unwrap();
        let d_poly: Geometry = gf
            .create_curve_polygon_shell(Curve::CompoundCurve(d_shell))
            .unwrap()
            .into();
        let pt_d_in: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        let pt_d_out_left: Geometry = gf.create_point_xy(CoordinateXY::new(-2.0, 0.0)).into();
        let pt_d_out_right: Geometry = gf.create_point_xy(CoordinateXY::new(4.0, 2.0)).into();
        assert_eq!(dist.distance(&d_poly, &pt_d_in), 0.0);
        assert!((dist.distance(&d_poly, &pt_d_out_left) - 2.0).abs() < 1e-12);
        assert!((dist.distance(&d_poly, &pt_d_out_right) - 2.0).abs() < 1e-12);

        // MultiSurface containing CurvePolygon
        let ms: Geometry = gf
            .create_multi_surface(vec![crate::geom::Surface::CurvePolygon(
                d_poly.as_curve_polygon().unwrap().clone(),
            )])
            .into();
        assert_eq!(dist.distance(&ms, &pt_d_in), 0.0);
        assert!((dist.distance(&ms, &pt_d_out_right) - 2.0).abs() < 1e-12);
    }

    #[test]
    fn strtree_nearest_neighbor_picks_exact_curved_geometry() {
        use crate::index::strtree::STRtree;

        let gf = GeometryFactory::new();
        let mut tree: STRtree<Geometry> = STRtree::new();

        // Semicircle centered at (5, 0) with radius 5
        let arc_geom: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 5.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap()
            .into();

        // Distractor point at distance 0.5 from the query point (closer than the ~1.464 chord distance)
        let distractor: Geometry = gf
            .create_point_xy(CoordinateXY::new(
                1.464_466_094_067_262_2,
                4.035_533_905_932_738,
            ))
            .into();

        let arc_env = *arc_geom.envelope_internal();
        let distractor_env = *distractor.envelope_internal();
        tree.insert(&arc_env, arc_geom);
        tree.insert(&distractor_env, distractor);

        let query_pt: Geometry = gf
            .create_point_xy(CoordinateXY::new(
                1.464_466_094_067_262_2,
                3.535_533_905_932_737_8,
            ))
            .into();
        let mut gdist = GeometryItemDistance::new();
        let nearest = tree
            .nearest_neighbour_item(query_pt.envelope_internal(), &query_pt, &mut gdist)
            .unwrap();
        assert_eq!(
            nearest.geometry_type_id(),
            crate::geom::GeometryTypeId::CircularString
        );

        // CurvePolygon containment in STRtree nearest-neighbor query
        let mut surf_tree: STRtree<Geometry> = STRtree::new();
        let disk_shell = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(-10.0, 0.0),
                CoordinateXY::new(0.0, -10.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap();
        let disk: Geometry = gf
            .create_curve_polygon_shell(Curve::CircularString(disk_shell))
            .unwrap()
            .into();
        let near_pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 0.0)).into();

        let disk_env = *disk.envelope_internal();
        let near_pt_env = *near_pt.envelope_internal();
        surf_tree.insert(&disk_env, disk);
        surf_tree.insert(&near_pt_env, near_pt);

        let center_query: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        let nearest_surf = surf_tree
            .nearest_neighbour_item(center_query.envelope_internal(), &center_query, &mut gdist)
            .unwrap();
        assert_eq!(
            nearest_surf.geometry_type_id(),
            crate::geom::GeometryTypeId::CurvePolygon
        );
    }
}
