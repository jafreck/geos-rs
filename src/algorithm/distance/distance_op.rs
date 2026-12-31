//! Exact geometry distance, nearest points, and connected-element location filters
//! (`GeometryLocation`, `ConnectedElementPointFilter`, `ConnectedElementLocationFilter`,
//! `DistanceOp`) matching GEOS 3.15.1 (`operation/distance/GeometryLocation.{h,cpp}`,
//! `ConnectedElementPointFilter.{h,cpp}`, `ConnectedElementLocationFilter.{h,cpp}`,
//! `DistanceOp.{h,cpp}`).

use std::fmt;

use crate::core::{CoordinateSequence, CoordinateXY, Distance, Envelope, LineSegment, Location};
use crate::geom::{
    CircularString, Geometry, GeometryFilter, GeometryRef, LineString, Point, PointExtracter,
    SimpleCurveExtracter, SurfaceExtracter,
};

use crate::algorithm::point_locator::PointLocator;

// ============================================================================
// GeometryLocation
// ============================================================================

/// Represents the location of a point on or inside a [`Geometry`] component
/// (`geos::operation::distance::GeometryLocation`).
///
/// Locations strictly inside area geometries have `is_inside_area() == true` and
/// `segment_index() == None` (corresponding to `GeometryLocation::INSIDE_AREA` in GEOS C++).
#[derive(Debug, Clone, Copy)]
pub struct GeometryLocation<'a> {
    component: GeometryRef<'a>,
    seg_index: Option<usize>,
    pt: CoordinateXY,
}

impl<'a> GeometryLocation<'a> {
    /// Sentinel value mirroring `GeometryLocation::INSIDE_AREA` (`-1` cast to `usize`).
    pub const INSIDE_AREA: usize = usize::MAX;

    /// Constructs a `GeometryLocation` specifying a point on segment `seg_index` of `component`.
    #[inline]
    pub const fn new(component: GeometryRef<'a>, seg_index: usize, pt: CoordinateXY) -> Self {
        Self {
            component,
            seg_index: Some(seg_index),
            pt,
        }
    }

    /// Constructs a `GeometryLocation` specifying a point inside an area `component`.
    #[inline]
    pub const fn inside_area(component: GeometryRef<'a>, pt: CoordinateXY) -> Self {
        Self {
            component,
            seg_index: None,
            pt,
        }
    }

    /// Returns the geometry component on (or in) which this location occurs.
    #[inline]
    pub const fn geometry_component(&self) -> GeometryRef<'a> {
        self.component
    }

    /// Returns the segment index for this location, or `None` if inside an area geometry.
    #[inline]
    pub const fn segment_index(&self) -> Option<usize> {
        self.seg_index
    }

    /// Returns the coordinate of this location.
    #[inline]
    pub const fn coordinate(&self) -> CoordinateXY {
        self.pt
    }

    /// Returns `true` if this location represents a point inside an area geometry.
    #[inline]
    pub const fn is_inside_area(&self) -> bool {
        self.seg_index.is_none()
    }
}

impl fmt::Display for GeometryLocation<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let seg = self.seg_index.unwrap_or(Self::INSIDE_AREA);
        write!(
            f,
            "{}[{}]-POINT ({} {})",
            self.component.geometry_type(),
            seg,
            self.pt.x,
            self.pt.y
        )
    }
}

// ============================================================================
// ConnectedElementPointFilter & ConnectedElementLocationFilter
// ============================================================================

/// Extracts a single representative coordinate from each connected element (`Point`,
/// `LineString`, or `Polygon`) in a geometry
/// (`geos::operation::distance::ConnectedElementPointFilter`).
#[derive(Debug, Default)]
pub struct ConnectedElementPointFilter {
    pts: Vec<CoordinateXY>,
}

impl ConnectedElementPointFilter {
    /// Creates an empty filter.
    #[inline]
    pub fn new() -> Self {
        Self { pts: Vec::new() }
    }

    /// Returns a representative coordinate from each non-empty `Point`, `LineString`,
    /// and `Polygon` found in `geom`.
    pub fn get_coordinates(geom: &Geometry) -> Vec<CoordinateXY> {
        Self::get_coordinates_ref(geom.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::get_coordinates`].
    pub fn get_coordinates_ref(geom: GeometryRef<'_>) -> Vec<CoordinateXY> {
        let mut filter = Self::new();
        geom.apply_geometry_filter_ro(&mut filter);
        filter.pts
    }

    /// Returns the collected coordinates.
    #[inline]
    pub fn coordinates(&self) -> &[CoordinateXY] {
        &self.pts
    }

    /// Consumes the filter and returns the collected coordinates.
    #[inline]
    pub fn into_coordinates(self) -> Vec<CoordinateXY> {
        self.pts
    }
}

impl GeometryFilter for ConnectedElementPointFilter {
    fn filter_ro(&mut self, geom: GeometryRef<'_>) {
        if geom.is_empty() {
            return;
        }
        match geom {
            GeometryRef::Point(_) | GeometryRef::LineString(_) | GeometryRef::Polygon(_) => {
                if let Some(c) = geom.coordinate() {
                    self.pts.push(c);
                }
            }
            _ => {}
        }
    }
}

/// Extracts a single [`GeometryLocation`] from each non-empty connected atomic element
/// (`Point`, `LineString`, `LinearRing`, `Polygon`, `CircularString`, `CompoundCurve`,
/// `CurvePolygon`) in a geometry
/// (`geos::operation::distance::ConnectedElementLocationFilter`).
pub struct ConnectedElementLocationFilter;

impl ConnectedElementLocationFilter {
    /// Returns a [`GeometryLocation`] from each non-empty connected atomic element in `geom`.
    pub fn get_locations<'a>(geom: &'a Geometry) -> Vec<GeometryLocation<'a>> {
        Self::get_locations_ref(geom.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::get_locations`].
    pub fn get_locations_ref<'a>(geom: GeometryRef<'a>) -> Vec<GeometryLocation<'a>> {
        let mut locations = Vec::new();
        Self::collect_rec(geom, &mut locations);
        locations
    }

    fn collect_rec<'a>(geom: GeometryRef<'a>, out: &mut Vec<GeometryLocation<'a>>) {
        if geom.is_empty() {
            return;
        }
        match geom {
            GeometryRef::Point(_)
            | GeometryRef::LineString(_)
            | GeometryRef::LinearRing(_)
            | GeometryRef::Polygon(_)
            | GeometryRef::CircularString(_)
            | GeometryRef::CompoundCurve(_)
            | GeometryRef::CurvePolygon(_) => {
                if let Some(c) = geom.coordinate() {
                    out.push(GeometryLocation::new(geom, 0, c));
                }
            }
            GeometryRef::MultiPoint(mp) => {
                for pt in mp.geometries() {
                    if let Some(c) = pt.coordinate() {
                        out.push(GeometryLocation::new(GeometryRef::Point(pt), 0, c));
                    }
                }
            }
            GeometryRef::MultiLineString(mls) => {
                for ls in mls.geometries() {
                    if let Some(c) = ls.coordinate() {
                        out.push(GeometryLocation::new(GeometryRef::LineString(ls), 0, c));
                    }
                }
            }
            GeometryRef::MultiPolygon(mp) => {
                for poly in mp.geometries() {
                    if let Some(c) = poly.coordinate() {
                        out.push(GeometryLocation::new(GeometryRef::Polygon(poly), 0, c));
                    }
                }
            }
            GeometryRef::MultiCurve(mc) => {
                for curve in mc.geometries() {
                    let g = curve.as_ref().as_geometry_ref();
                    if let Some(c) = g.coordinate() {
                        out.push(GeometryLocation::new(g, 0, c));
                    }
                }
            }
            GeometryRef::MultiSurface(ms) => {
                for surface in ms.geometries() {
                    let g = surface.as_ref().as_geometry_ref();
                    if let Some(c) = g.coordinate() {
                        out.push(GeometryLocation::new(g, 0, c));
                    }
                }
            }
            GeometryRef::GeometryCollection(gc) => {
                for sub in gc.geometries() {
                    Self::collect_rec(sub.as_ref(), out);
                }
            }
        }
    }
}

// ============================================================================
// DistanceOp
// ============================================================================

/// Computes the minimum Euclidean distance and nearest point locations between two
/// geometries of any type (including curved geometries `CircularString`, `CompoundCurve`,
/// `CurvePolygon`, `MultiCurve`, `MultiSurface`)
/// (`geos::operation::distance::DistanceOp`).
#[derive(Debug, Clone)]
pub struct DistanceOp<'a> {
    geom: [GeometryRef<'a>; 2],
    terminate_distance: f64,
    pt_locator: PointLocator,
    min_distance_location: Option<[GeometryLocation<'a>; 2]>,
    min_distance: f64,
    computed: bool,
}

impl<'a> DistanceOp<'a> {
    /// Creates a `DistanceOp` computing exact distance between `g0` and `g1`.
    #[inline]
    pub fn new(g0: &'a Geometry, g1: &'a Geometry) -> Self {
        Self::from_refs(g0.as_ref(), g1.as_ref())
    }

    /// Creates a `DistanceOp` that terminates early once distance `<= terminate_distance`.
    #[inline]
    pub fn with_terminate_distance(
        g0: &'a Geometry,
        g1: &'a Geometry,
        terminate_distance: f64,
    ) -> Self {
        Self::from_refs_with_terminate_distance(g0.as_ref(), g1.as_ref(), terminate_distance)
    }

    /// Creates a `DistanceOp` from borrowed [`GeometryRef`]s.
    #[inline]
    pub fn from_refs(g0: GeometryRef<'a>, g1: GeometryRef<'a>) -> Self {
        Self::from_refs_with_terminate_distance(g0, g1, 0.0)
    }

    /// Creates a `DistanceOp` from borrowed [`GeometryRef`]s with early-termination threshold.
    #[inline]
    pub fn from_refs_with_terminate_distance(
        g0: GeometryRef<'a>,
        g1: GeometryRef<'a>,
        terminate_distance: f64,
    ) -> Self {
        Self {
            geom: [g0, g1],
            terminate_distance: if terminate_distance < 0.0 {
                0.0
            } else {
                terminate_distance
            },
            pt_locator: PointLocator::new(),
            min_distance_location: None,
            min_distance: f64::INFINITY,
            computed: false,
        }
    }

    /// Computes the distance between `g0` and `g1`, or `f64::INFINITY` if either is empty.
    #[inline]
    pub fn distance_between(g0: &Geometry, g1: &Geometry) -> f64 {
        Self::distance_between_refs(g0.as_ref(), g1.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::distance_between`].
    #[inline]
    pub fn distance_between_refs(g0: GeometryRef<'_>, g1: GeometryRef<'_>) -> f64 {
        let mut op = DistanceOp::from_refs(g0, g1);
        op.distance()
    }

    /// Tests whether `g0` and `g1` lie within `distance` of each other (`d <= distance`).
    ///
    /// Returns `false` if either geometry is empty.
    #[inline]
    pub fn is_within_distance(g0: &Geometry, g1: &Geometry, distance: f64) -> bool {
        Self::is_within_distance_refs(g0.as_ref(), g1.as_ref(), distance)
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::is_within_distance`].
    pub fn is_within_distance_refs(
        g0: GeometryRef<'_>,
        g1: GeometryRef<'_>,
        distance: f64,
    ) -> bool {
        if g0.is_empty() || g1.is_empty() || distance.is_nan() {
            return false;
        }
        let env_dist = g0.envelope_internal().distance(g1.envelope_internal());
        if env_dist > distance {
            return false;
        }
        let mut op = DistanceOp::from_refs_with_terminate_distance(g0, g1, distance);
        op.distance() <= distance
    }

    /// Computes the two nearest points between `g0` and `g1`, or `None` if either is empty.
    #[inline]
    pub fn nearest_points_between(g0: &Geometry, g1: &Geometry) -> Option<CoordinateSequence> {
        Self::nearest_points_between_refs(g0.as_ref(), g1.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::nearest_points_between`].
    #[inline]
    pub fn nearest_points_between_refs(
        g0: GeometryRef<'_>,
        g1: GeometryRef<'_>,
    ) -> Option<CoordinateSequence> {
        let mut op = DistanceOp::from_refs(g0, g1);
        op.nearest_points()
    }

    /// Computes and returns the minimum distance (`f64::INFINITY` if either input is empty).
    pub fn distance(&mut self) -> f64 {
        if self.geom[0].is_empty() || self.geom[1].is_empty() {
            return f64::INFINITY;
        }
        if let (GeometryRef::Point(p0), GeometryRef::Point(p1)) = (self.geom[0], self.geom[1]) {
            if let (Some(c0), Some(c1)) = (p0.coordinate(), p1.coordinate()) {
                return c0.distance(&c1);
            }
        }
        self.compute_min_distance();
        self.min_distance
    }

    /// Computes and returns the pair of nearest [`GeometryLocation`]s in input order,
    /// or `None` if either input geometry is empty.
    pub fn nearest_locations(&mut self) -> Option<&[GeometryLocation<'a>; 2]> {
        self.compute_min_distance();
        self.min_distance_location.as_ref()
    }

    /// Computes and returns a 2-point [`CoordinateSequence`] containing the nearest points
    /// in input order, or `None` if either input geometry is empty.
    pub fn nearest_points(&mut self) -> Option<CoordinateSequence> {
        self.compute_min_distance();
        let locs = self.min_distance_location.as_ref()?;
        Some(CoordinateSequence::from_xy(&[
            locs[0].coordinate(),
            locs[1].coordinate(),
        ]))
    }

    fn update_min_distance(&mut self, loc_geom: Option<[GeometryLocation<'a>; 2]>, flip: bool) {
        let Some([l0, l1]) = loc_geom else {
            return;
        };
        self.min_distance_location = Some(if flip { [l1, l0] } else { [l0, l1] });
    }

    fn compute_min_distance(&mut self) {
        if self.computed {
            return;
        }

        if self.geom[0].is_empty() || self.geom[1].is_empty() {
            self.computed = true;
            return;
        }

        self.compute_containment_distance();
        if self.min_distance <= self.terminate_distance {
            self.computed = true;
            return;
        }

        self.compute_facet_distance();
        self.computed = true;
    }

    fn compute_containment_distance(&mut self) {
        let polys1 = SurfaceExtracter::extract(self.geom[1]);
        if !polys1.is_empty() {
            let inside_locs0 = ConnectedElementLocationFilter::get_locations_ref(self.geom[0]);
            if let Some(loc_pt_poly) = self.compute_inside(&inside_locs0, &polys1) {
                if self.min_distance <= self.terminate_distance {
                    self.min_distance_location = Some(loc_pt_poly);
                    return;
                }
            }
        }

        let polys0 = SurfaceExtracter::extract(self.geom[0]);
        if !polys0.is_empty() {
            let inside_locs1 = ConnectedElementLocationFilter::get_locations_ref(self.geom[1]);
            if let Some([l1, l0]) = self.compute_inside(&inside_locs1, &polys0) {
                if self.min_distance <= self.terminate_distance {
                    // Flip locations since we tested geom[1] against geom[0].
                    self.min_distance_location = Some([l0, l1]);
                }
            }
        }
    }

    fn compute_inside(
        &mut self,
        locs: &[GeometryLocation<'a>],
        polys: &[GeometryRef<'a>],
    ) -> Option<[GeometryLocation<'a>; 2]> {
        for &loc in locs {
            for &poly in polys {
                let pt = loc.coordinate();
                if self.pt_locator.locate_ref(&pt, poly) != Location::Exterior {
                    self.min_distance = 0.0;
                    return Some([loc, GeometryLocation::inside_area(poly, pt)]);
                }
            }
        }
        None
    }

    fn compute_facet_distance(&mut self) {
        let lines0 = SimpleCurveExtracter::extract(self.geom[0]);
        let lines1 = SimpleCurveExtracter::extract(self.geom[1]);

        let mut loc_geom = None;
        self.compute_min_distance_lines(&lines0, &lines1, &mut loc_geom);
        self.update_min_distance(loc_geom, false);
        if self.min_distance <= self.terminate_distance {
            return;
        }

        let pts1 = PointExtracter::extract(self.geom[1]);
        let mut loc_geom = None;
        self.compute_min_distance_lines_points(&lines0, &pts1, &mut loc_geom);
        self.update_min_distance(loc_geom, false);
        if self.min_distance <= self.terminate_distance {
            return;
        }

        let pts0 = PointExtracter::extract(self.geom[0]);
        let mut loc_geom = None;
        self.compute_min_distance_lines_points(&lines1, &pts0, &mut loc_geom);
        self.update_min_distance(loc_geom, true);
        if self.min_distance <= self.terminate_distance {
            return;
        }

        let mut loc_geom = None;
        self.compute_min_distance_points(&pts0, &pts1, &mut loc_geom);
        self.update_min_distance(loc_geom, false);
    }

    fn compute_min_distance_lines(
        &mut self,
        lines0: &[GeometryRef<'a>],
        lines1: &[GeometryRef<'a>],
        loc_geom: &mut Option<[GeometryLocation<'a>; 2]>,
    ) {
        for &line0 in lines0 {
            if line0.is_empty() {
                continue;
            }
            for &line1 in lines1 {
                if line1.is_empty() {
                    continue;
                }
                match (line0, line1) {
                    (GeometryRef::CircularString(cs0), GeometryRef::CircularString(cs1)) => {
                        self.compute_min_distance_cs_cs(cs0, cs1, loc_geom);
                    }
                    (GeometryRef::CircularString(cs0), GeometryRef::LineString(ls1)) => {
                        self.compute_min_distance_cs_ls(cs0, ls1, line1, loc_geom);
                    }
                    (GeometryRef::CircularString(cs0), GeometryRef::LinearRing(lr1)) => {
                        self.compute_min_distance_cs_ls(cs0, lr1.as_line_string(), line1, loc_geom);
                    }
                    (GeometryRef::LineString(ls0), GeometryRef::CircularString(cs1)) => {
                        let mut flipped = None;
                        self.compute_min_distance_cs_ls(cs1, ls0, line0, &mut flipped);
                        if let Some([l1, l0]) = flipped {
                            *loc_geom = Some([l0, l1]);
                        }
                    }
                    (GeometryRef::LinearRing(lr0), GeometryRef::CircularString(cs1)) => {
                        let mut flipped = None;
                        self.compute_min_distance_cs_ls(
                            cs1,
                            lr0.as_line_string(),
                            line0,
                            &mut flipped,
                        );
                        if let Some([l1, l0]) = flipped {
                            *loc_geom = Some([l0, l1]);
                        }
                    }
                    (GeometryRef::LineString(ls0), GeometryRef::LineString(ls1)) => {
                        self.compute_min_distance_ls_ls(ls0, line0, ls1, line1, loc_geom);
                    }
                    (GeometryRef::LineString(ls0), GeometryRef::LinearRing(lr1)) => {
                        self.compute_min_distance_ls_ls(
                            ls0,
                            line0,
                            lr1.as_line_string(),
                            line1,
                            loc_geom,
                        );
                    }
                    (GeometryRef::LinearRing(lr0), GeometryRef::LineString(ls1)) => {
                        self.compute_min_distance_ls_ls(
                            lr0.as_line_string(),
                            line0,
                            ls1,
                            line1,
                            loc_geom,
                        );
                    }
                    (GeometryRef::LinearRing(lr0), GeometryRef::LinearRing(lr1)) => {
                        self.compute_min_distance_ls_ls(
                            lr0.as_line_string(),
                            line0,
                            lr1.as_line_string(),
                            line1,
                            loc_geom,
                        );
                    }
                    _ => {}
                }

                if self.min_distance <= self.terminate_distance {
                    return;
                }
            }
        }
    }

    fn compute_min_distance_points(
        &mut self,
        points0: &[&'a Point],
        points1: &[&'a Point],
        loc_geom: &mut Option<[GeometryLocation<'a>; 2]>,
    ) {
        for &pt0 in points0 {
            let Some(c0) = pt0.coordinate() else {
                continue;
            };
            for &pt1 in points1 {
                let Some(c1) = pt1.coordinate() else {
                    continue;
                };
                let dist = c0.distance(&c1);
                if dist < self.min_distance {
                    self.min_distance = dist;
                    *loc_geom = Some([
                        GeometryLocation::new(GeometryRef::Point(pt0), 0, c0),
                        GeometryLocation::new(GeometryRef::Point(pt1), 0, c1),
                    ]);
                }
                if self.min_distance <= self.terminate_distance {
                    return;
                }
            }
        }
    }

    fn compute_min_distance_lines_points(
        &mut self,
        lines: &[GeometryRef<'a>],
        points: &[&'a Point],
        loc_geom: &mut Option<[GeometryLocation<'a>; 2]>,
    ) {
        for &sc in lines {
            if sc.is_empty() {
                continue;
            }
            for &pt in points {
                if pt.is_empty() {
                    continue;
                }
                match sc {
                    GeometryRef::CircularString(cs) => {
                        self.compute_min_distance_cs_pt(cs, pt, loc_geom);
                    }
                    GeometryRef::LineString(ls) => {
                        self.compute_min_distance_ls_pt(ls, sc, pt, loc_geom);
                    }
                    GeometryRef::LinearRing(lr) => {
                        self.compute_min_distance_ls_pt(lr.as_line_string(), sc, pt, loc_geom);
                    }
                    _ => {}
                }
                if self.min_distance <= self.terminate_distance {
                    return;
                }
            }
        }
    }

    fn compute_min_distance_ls_ls(
        &mut self,
        line0: &'a LineString,
        line0_ref: GeometryRef<'a>,
        line1: &'a LineString,
        line1_ref: GeometryRef<'a>,
        loc_geom: &mut Option<[GeometryLocation<'a>; 2]>,
    ) {
        let line_env0 = line0.envelope_internal();
        let line_env1 = line1.envelope_internal();
        if line_env0.distance(line_env1) > self.min_distance {
            return;
        }

        let coord0 = line0.coordinates_ro();
        let coord1 = line1.coordinates_ro();
        let npts0 = coord0.len();
        let npts1 = coord1.len();
        if npts0 < 2 || npts1 < 2 {
            return;
        }

        let stride0 = coord0.stride();
        let stride1 = coord1.stride();
        let slice0 = coord0.as_slice();
        let slice1 = coord1.as_slice();
        let mut min_dist_sq = self.min_distance * self.min_distance;

        let e1_minx = line_env1.min_x();
        let e1_maxx = line_env1.max_x();
        let e1_miny = line_env1.min_y();
        let e1_maxy = line_env1.max_y();

        let mut chunks0 = slice0.chunks_exact(stride0);
        let f0 = chunks0.next().unwrap();
        let mut p00 = CoordinateXY::new(f0[0], f0[1]);

        for (i, c0) in chunks0.enumerate() {
            let p01 = CoordinateXY::new(c0[0], c0[1]);
            let p0_minx = p00.x.min(p01.x);
            let p0_maxx = p00.x.max(p01.x);
            let p0_miny = p00.y.min(p01.y);
            let p0_maxy = p00.y.max(p01.y);

            let dx_line = 0.0_f64.max((p0_minx - e1_maxx).max(e1_minx - p0_maxx));
            let dy_line = 0.0_f64.max((p0_miny - e1_maxy).max(e1_miny - p0_maxy));

            if dx_line * dx_line + dy_line * dy_line <= min_dist_sq {
                let mut chunks1 = slice1.chunks_exact(stride1);
                let f1 = chunks1.next().unwrap();
                let mut p10 = CoordinateXY::new(f1[0], f1[1]);

                for (j, c1) in chunks1.enumerate() {
                    let p11 = CoordinateXY::new(c1[0], c1[1]);
                    let p1_minx = p10.x.min(p11.x);
                    let p1_maxx = p10.x.max(p11.x);
                    let p1_miny = p10.y.min(p11.y);
                    let p1_maxy = p10.y.max(p11.y);

                    let dx = 0.0_f64.max((p0_minx - p1_maxx).max(p1_minx - p0_maxx));
                    let dy = 0.0_f64.max((p0_miny - p1_maxy).max(p1_miny - p0_maxy));

                    if dx * dx + dy * dy <= min_dist_sq {
                        let dist = Distance::segment_to_segment(&p00, &p01, &p10, &p11);
                        if dist < self.min_distance {
                            self.min_distance = dist;
                            min_dist_sq = dist * dist;
                            let closest_pt = LineSegment::closest_points_of(&p00, &p01, &p10, &p11);
                            *loc_geom = Some([
                                GeometryLocation::new(line0_ref, i, closest_pt[0]),
                                GeometryLocation::new(line1_ref, j, closest_pt[1]),
                            ]);
                        }
                        if self.min_distance <= self.terminate_distance {
                            return;
                        }
                    }
                    p10 = p11;
                }
            }
            p00 = p01;
        }
    }

    fn compute_min_distance_cs_ls(
        &mut self,
        cs0: &'a CircularString,
        line1: &'a LineString,
        line1_ref: GeometryRef<'a>,
        loc_geom: &mut Option<[GeometryLocation<'a>; 2]>,
    ) {
        let line_env0 = cs0.envelope_internal();
        let line_env1 = line1.envelope_internal();
        if line_env0.distance(line_env1) > self.min_distance {
            return;
        }

        let coord1 = line1.coordinates_ro();
        let npts1 = coord1.len();
        if npts1 < 2 {
            return;
        }

        for arc in cs0.arcs() {
            let arc_env = arc.envelope();
            if arc_env.distance_squared(line_env1) > self.min_distance * self.min_distance {
                continue;
            }

            for j in 0..(npts1 - 1) {
                let q0 = coord1.get_xy(j);
                let q1 = coord1.get_xy(j + 1);
                let seg_env = Envelope::from_coords(&q0, &q1);

                if arc_env.distance_squared(&seg_env) > self.min_distance * self.min_distance {
                    continue;
                }

                let closest_pts = arc.closest_points_segment(&q0, &q1);
                let dist = closest_pts[0].distance(&closest_pts[1]);
                if dist < self.min_distance {
                    self.min_distance = dist;
                    *loc_geom = Some([
                        GeometryLocation::new(
                            GeometryRef::CircularString(cs0),
                            arc.coordinate_position(),
                            closest_pts[0],
                        ),
                        GeometryLocation::new(line1_ref, j, closest_pts[1]),
                    ]);
                }
                if self.min_distance <= self.terminate_distance {
                    return;
                }
            }
        }
    }

    fn compute_min_distance_cs_cs(
        &mut self,
        cs0: &'a CircularString,
        cs1: &'a CircularString,
        loc_geom: &mut Option<[GeometryLocation<'a>; 2]>,
    ) {
        let geom_env0 = cs0.envelope_internal();
        let geom_env1 = cs1.envelope_internal();
        if geom_env0.distance(geom_env1) > self.min_distance {
            return;
        }

        for arc0 in cs0.arcs() {
            let arc_env0 = arc0.envelope();
            if arc_env0.distance_squared(geom_env1) > self.min_distance * self.min_distance {
                continue;
            }

            for arc1 in cs1.arcs() {
                let arc_env1 = arc1.envelope();
                if arc_env0.distance_squared(&arc_env1) > self.min_distance * self.min_distance {
                    continue;
                }

                let closest_pts = arc0.closest_points_arc(arc1);
                let dist = closest_pts[0].distance(&closest_pts[1]);
                if dist < self.min_distance {
                    self.min_distance = dist;
                    *loc_geom = Some([
                        GeometryLocation::new(
                            GeometryRef::CircularString(cs0),
                            arc0.coordinate_position(),
                            closest_pts[0],
                        ),
                        GeometryLocation::new(
                            GeometryRef::CircularString(cs1),
                            arc1.coordinate_position(),
                            closest_pts[1],
                        ),
                    ]);
                }
                if self.min_distance <= self.terminate_distance {
                    return;
                }
            }
        }
    }

    fn compute_min_distance_ls_pt(
        &mut self,
        line: &'a LineString,
        line_ref: GeometryRef<'a>,
        pt: &'a Point,
        loc_geom: &mut Option<[GeometryLocation<'a>; 2]>,
    ) {
        if line.envelope_internal().distance(pt.envelope_internal()) > self.min_distance {
            return;
        }
        let Some(coord) = pt.coordinate() else {
            return;
        };
        let coord0 = line.coordinates_ro();
        let npts0 = coord0.len();
        if npts0 < 2 {
            return;
        }

        for i in 0..(npts0 - 1) {
            let p0 = coord0.get_xy(i);
            let p1 = coord0.get_xy(i + 1);
            let dist = Distance::point_to_segment(&coord, &p0, &p1);
            if dist < self.min_distance {
                self.min_distance = dist;
                let seg_closest = LineSegment::closest_point_of(&p0, &p1, &coord);
                *loc_geom = Some([
                    GeometryLocation::new(line_ref, i, seg_closest),
                    GeometryLocation::new(GeometryRef::Point(pt), 0, coord),
                ]);
            }
            if self.min_distance <= self.terminate_distance {
                return;
            }
        }
    }

    fn compute_min_distance_cs_pt(
        &mut self,
        cs: &'a CircularString,
        pt: &'a Point,
        loc_geom: &mut Option<[GeometryLocation<'a>; 2]>,
    ) {
        if cs.envelope_internal().distance(pt.envelope_internal()) > self.min_distance {
            return;
        }
        let Some(coord) = pt.coordinate() else {
            return;
        };

        for arc in cs.arcs() {
            let closest_pt = arc.closest_point(&coord);
            let dist = coord.distance(&closest_pt);
            if dist < self.min_distance {
                self.min_distance = dist;
                *loc_geom = Some([
                    GeometryLocation::new(
                        GeometryRef::CircularString(cs),
                        arc.coordinate_position(),
                        closest_pt,
                    ),
                    GeometryLocation::new(GeometryRef::Point(pt), 0, coord),
                ]);
            }
            if self.min_distance <= self.terminate_distance {
                return;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::{CurveBuilder, GeometryFactory, Surface};

    #[test]
    fn distance_op_points_lines_polygons_and_empty() {
        let gf = GeometryFactory::new();

        // Point to Point
        let p0: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        let p1: Geometry = gf.create_point_xy(CoordinateXY::new(3.0, 4.0)).into();
        assert!((DistanceOp::distance_between(&p0, &p1) - 5.0).abs() < 1e-12);
        assert!(DistanceOp::is_within_distance(&p0, &p1, 5.0));
        assert!(!DistanceOp::is_within_distance(&p0, &p1, 4.999));

        // Empty geometries
        let empty: Geometry = gf.create_empty_point(false, false).into();
        assert_eq!(DistanceOp::distance_between(&p0, &empty), f64::INFINITY);
        assert!(!DistanceOp::is_within_distance(&p0, &empty, 100.0));
        assert!(DistanceOp::nearest_points_between(&p0, &empty).is_none());

        // Polygon with hole containment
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

        // Point inside polygon shell (outside hole) -> distance 0, inside_area location
        let inside_pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 1.0)).into();
        let mut op = DistanceOp::new(&inside_pt, &poly);
        assert_eq!(op.distance(), 0.0);
        let locs = op.nearest_locations().unwrap();
        assert!(!locs[0].is_inside_area());
        assert!(locs[1].is_inside_area());
        assert_eq!(locs[0].coordinate(), CoordinateXY::new(1.0, 1.0));
        assert_eq!(locs[1].coordinate(), CoordinateXY::new(1.0, 1.0));

        // Point inside hole -> distance 2.0 to hole boundary
        let hole_pt: Geometry = gf.create_point_xy(CoordinateXY::new(5.0, 5.0)).into();
        assert!((DistanceOp::distance_between(&poly, &hole_pt) - 2.0).abs() < 1e-12);
        let nearest = DistanceOp::nearest_points_between(&poly, &hole_pt).unwrap();
        assert_eq!(nearest.len(), 2);
        assert!((nearest.get_xy(0).distance(&nearest.get_xy(1)) - 2.0).abs() < 1e-12);
    }

    #[test]
    fn distance_op_curved_geometries() {
        let gf = GeometryFactory::new();

        // Unit semicircle centered at (0, 0) from (1, 0) through (0, 1) to (-1, 0)
        let cs: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(0.0, 1.0),
                CoordinateXY::new(-1.0, 0.0),
            ]))
            .unwrap()
            .into();

        // Point at (0, 3) -> distance 2.0 to (0, 1)
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 3.0)).into();
        assert!((DistanceOp::distance_between(&cs, &pt) - 2.0).abs() < 1e-12);
        let np = DistanceOp::nearest_points_between(&cs, &pt).unwrap();
        assert!(np.get_xy(0).distance(&CoordinateXY::new(0.0, 1.0)) < 1e-12);
        assert_eq!(np.get_xy(1), CoordinateXY::new(0.0, 3.0));

        // LineString above semicircle at y = 2 -> distance 1.0
        let ls: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-2.0, 2.0),
                CoordinateXY::new(2.0, 2.0),
            ]))
            .unwrap()
            .into();
        assert!((DistanceOp::distance_between(&cs, &ls) - 1.0).abs() < 1e-12);
        assert!((DistanceOp::distance_between(&ls, &cs) - 1.0).abs() < 1e-12);

        // Two semicircles separated vertically
        let cs2: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-1.0, 4.0),
                CoordinateXY::new(0.0, 3.0),
                CoordinateXY::new(1.0, 4.0),
            ]))
            .unwrap()
            .into();
        assert!((DistanceOp::distance_between(&cs, &cs2) - 2.0).abs() < 1e-12);

        // CurvePolygon containment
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
        let cp = gf.create_curve_polygon_shell(d_curve).unwrap();
        let ms: Geometry = gf
            .create_multi_surface(vec![Surface::CurvePolygon(cp)])
            .into();

        let in_pt: Geometry = gf.create_point_xy(CoordinateXY::new(0.5, 1.0)).into();
        let out_pt: Geometry = gf.create_point_xy(CoordinateXY::new(2.0, 1.0)).into();
        assert_eq!(DistanceOp::distance_between(&ms, &in_pt), 0.0);
        assert!((DistanceOp::distance_between(&ms, &out_pt) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn connected_element_filters() {
        let gf = GeometryFactory::new();
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        let ls: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(3.0, 4.0),
                CoordinateXY::new(5.0, 6.0),
            ]))
            .unwrap()
            .into();
        let empty: Geometry = gf.create_empty_point(false, false).into();
        let gc: Geometry = gf.create_geometry_collection(vec![pt, ls, empty]).into();

        let coords = ConnectedElementPointFilter::get_coordinates(&gc);
        assert_eq!(
            coords,
            vec![CoordinateXY::new(1.0, 2.0), CoordinateXY::new(3.0, 4.0)]
        );

        let locs = ConnectedElementLocationFilter::get_locations(&gc);
        assert_eq!(locs.len(), 2);
        assert_eq!(locs[0].coordinate(), CoordinateXY::new(1.0, 2.0));
        assert_eq!(locs[1].coordinate(), CoordinateXY::new(3.0, 4.0));
        assert!(locs[0].to_string().contains("Point[0]-POINT (1 2)"));
    }
}
