//! Speed-optimized clipping of geometries against an axis-aligned rectangle
//! (`geos::operation::intersection`):
//! - [`Rectangle`] & [`RectanglePosition`] (`Rectangle.h`, `Rectangle.cpp`)
//! - `RectangleIntersectionBuilder` (`RectangleIntersectionBuilder.h`, `RectangleIntersectionBuilder.cpp`)
//! - [`RectangleIntersection`] (`RectangleIntersection.h`, `RectangleIntersection.cpp`)

use std::collections::VecDeque;

use crate::algorithm::PointLocation;
use crate::core::{
    Coordinate, CoordinateSequence, CoordinateXY, GeosError, GeosResult, Location, Orientation,
};
use crate::geom::{
    Geometry, GeometryCollection, GeometryFactory, GeometryRef, LineString, LinearRing,
    MultiLineString, MultiPoint, MultiPolygon, Point, Polygon, RepeatedPointRemover,
};

use crate::overlay::overlayng::ElevationModel;

// ============================================================================
// RectanglePosition
// ============================================================================

/// Position bitmask of a coordinate with respect to a clipping [`Rectangle`]
/// (`geos::operation::intersection::Rectangle::Position`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct RectanglePosition(u8);

impl RectanglePosition {
    /// Strictly inside the rectangle (`1`).
    pub const INSIDE: Self = Self(1);
    /// Strictly outside the rectangle (`2`).
    pub const OUTSIDE: Self = Self(2);

    /// On the left edge (`x == xmin`) (`4`).
    pub const LEFT: Self = Self(4);
    /// On the top edge (`y == ymax`) (`8`).
    pub const TOP: Self = Self(8);
    /// On the right edge (`x == xmax`) (`16`).
    pub const RIGHT: Self = Self(16);
    /// On the bottom edge (`y == ymin`) (`32`).
    pub const BOTTOM: Self = Self(32);

    /// Top-left corner (`TOP | LEFT = 12`).
    pub const TOP_LEFT: Self = Self(Self::TOP.0 | Self::LEFT.0);
    /// Top-right corner (`TOP | RIGHT = 24`).
    pub const TOP_RIGHT: Self = Self(Self::TOP.0 | Self::RIGHT.0);
    /// Bottom-left corner (`BOTTOM | LEFT = 36`).
    pub const BOTTOM_LEFT: Self = Self(Self::BOTTOM.0 | Self::LEFT.0);
    /// Bottom-right corner (`BOTTOM | RIGHT = 48`).
    pub const BOTTOM_RIGHT: Self = Self(Self::BOTTOM.0 | Self::RIGHT.0);

    /// Returns the raw bitmask value.
    #[inline]
    pub const fn bits(self) -> u8 {
        self.0
    }

    /// Returns `true` if `self` shares at least one bit with `other`.
    #[inline]
    pub const fn intersects(self, other: Self) -> bool {
        (self.0 & other.0) != 0
    }

    /// Tests whether `pos` lies on any edge or corner of the [`Rectangle`]
    /// (`Rectangle::onEdge`).
    #[inline]
    pub const fn on_edge(pos: Self) -> bool {
        pos.0 > Self::OUTSIDE.0
    }

    /// Tests whether `pos1` and `pos2` lie on the same edge of the [`Rectangle`]
    /// (`Rectangle::onSameEdge`).
    #[inline]
    pub const fn on_same_edge(pos1: Self, pos2: Self) -> bool {
        Self::on_edge(Self(pos1.0 & pos2.0))
    }

    /// Returns the next edge in clockwise order around the [`Rectangle`]
    /// (`Rectangle::nextEdge`).
    #[inline]
    pub const fn next_edge(pos: Self) -> Self {
        match pos {
            Self::BOTTOM_LEFT | Self::LEFT => Self::TOP,
            Self::TOP_LEFT | Self::TOP => Self::RIGHT,
            Self::TOP_RIGHT | Self::RIGHT => Self::BOTTOM,
            Self::BOTTOM_RIGHT | Self::BOTTOM => Self::LEFT,
            _ => pos,
        }
    }
}

// ============================================================================
// Rectangle
// ============================================================================

/// Non-empty axis-aligned clipping rectangle (`geos::operation::intersection::Rectangle`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Rectangle {
    x_min: f64,
    y_min: f64,
    x_max: f64,
    y_max: f64,
}

impl Rectangle {
    /// Constructs a clipping rectangle `(x1, y1) .. (x2, y2)`.
    ///
    /// Returns [`GeosError::IllegalArgument`] if the rectangle is empty or has non-finite
    /// / inverted bounds (`!(x1 < x2) || !(y1 < y2)`).
    pub fn new(x1: f64, y1: f64, x2: f64, y2: f64) -> GeosResult<Self> {
        if x1 >= x2 || y1 >= y2 || x1.is_nan() || x2.is_nan() || y1.is_nan() || y2.is_nan() {
            return Err(GeosError::illegal_argument(
                "Clipping rectangle must be non-empty",
            ));
        }
        Ok(Self {
            x_min: x1,
            y_min: y1,
            x_max: x2,
            y_max: y2,
        })
    }

    /// Returns the minimum X coordinate of the rectangle.
    #[inline]
    pub const fn xmin(&self) -> f64 {
        self.x_min
    }

    /// Returns the minimum Y coordinate of the rectangle.
    #[inline]
    pub const fn ymin(&self) -> f64 {
        self.y_min
    }

    /// Returns the maximum X coordinate of the rectangle.
    #[inline]
    pub const fn xmax(&self) -> f64 {
        self.x_max
    }

    /// Returns the maximum Y coordinate of the rectangle.
    #[inline]
    pub const fn ymax(&self) -> f64 {
        self.y_max
    }

    /// Converts this rectangle into a clockwise 2D [`LinearRing`]
    /// (`Rectangle::toLinearRing`).
    #[allow(clippy::wrong_self_convention)]
    pub fn to_linear_ring(&self, factory: &GeometryFactory) -> GeosResult<LinearRing> {
        let seq = CoordinateSequence::from_xy(&[
            CoordinateXY::new(self.x_min, self.y_min),
            CoordinateXY::new(self.x_min, self.y_max),
            CoordinateXY::new(self.x_max, self.y_max),
            CoordinateXY::new(self.x_max, self.y_min),
            CoordinateXY::new(self.x_min, self.y_min),
        ]);
        factory.create_linear_ring(seq)
    }

    /// Converts this rectangle into a 2D [`Polygon`] (`Rectangle::toPolygon`).
    #[allow(clippy::wrong_self_convention)]
    pub fn to_polygon(&self, factory: &GeometryFactory) -> GeosResult<Polygon> {
        let ring = self.to_linear_ring(factory)?;
        factory.create_polygon_shell(ring)
    }

    /// Establishes the [`RectanglePosition`] of `(x, y)` relative to this rectangle
    /// (`Rectangle::position`).
    #[inline]
    pub fn position(&self, x: f64, y: f64) -> RectanglePosition {
        // Assume inside first (fast path)
        if x > self.x_min && x < self.x_max && y > self.y_min && y < self.y_max {
            return RectanglePosition::INSIDE;
        }
        // Outside (also classifies NaN as outside so boundary walkers cannot stall)
        if !(x >= self.x_min && x <= self.x_max && y >= self.y_min && y <= self.y_max) {
            return RectanglePosition::OUTSIDE;
        }
        // On boundary
        let mut pos = 0u8;
        if x == self.x_min {
            pos |= RectanglePosition::LEFT.0;
        } else if x == self.x_max {
            pos |= RectanglePosition::RIGHT.0;
        }
        if y == self.y_min {
            pos |= RectanglePosition::BOTTOM.0;
        } else if y == self.y_max {
            pos |= RectanglePosition::TOP.0;
        }
        RectanglePosition(pos)
    }

    /// Alias for [`RectanglePosition::on_edge`].
    #[inline]
    pub const fn on_edge(pos: RectanglePosition) -> bool {
        RectanglePosition::on_edge(pos)
    }

    /// Alias for [`RectanglePosition::on_same_edge`].
    #[inline]
    pub const fn on_same_edge(pos1: RectanglePosition, pos2: RectanglePosition) -> bool {
        RectanglePosition::on_same_edge(pos1, pos2)
    }

    /// Alias for [`RectanglePosition::next_edge`].
    #[inline]
    pub const fn next_edge(pos: RectanglePosition) -> RectanglePosition {
        RectanglePosition::next_edge(pos)
    }
}

// ============================================================================
// RectangleIntersectionBuilder
// ============================================================================

/// Rebuilds valid geometries from subpaths produced by clipping with a [`Rectangle`]
/// (`geos::operation::intersection::RectangleIntersectionBuilder`).
pub(crate) struct RectangleIntersectionBuilder {
    factory: GeometryFactory,
    polygons: VecDeque<Polygon>,
    lines: VecDeque<LineString>,
    points: VecDeque<Point>,
}

impl RectangleIntersectionBuilder {
    fn new(factory: GeometryFactory) -> Self {
        Self {
            factory,
            polygons: VecDeque::new(),
            lines: VecDeque::new(),
            points: VecDeque::new(),
        }
    }

    #[inline]
    fn is_empty(&self) -> bool {
        self.polygons.is_empty() && self.lines.is_empty() && self.points.is_empty()
    }

    #[inline]
    fn clear(&mut self) {
        self.polygons.clear();
        self.lines.clear();
        self.points.clear();
    }

    #[inline]
    fn add_polygon(&mut self, poly: Polygon) {
        self.polygons.push_back(poly);
    }

    #[inline]
    fn add_line(&mut self, line: LineString) {
        self.lines.push_back(line);
    }

    #[inline]
    fn add_point(&mut self, point: Point) {
        self.points.push_back(point);
    }

    /// Transfers all accumulated parts to `dest` and clears `self`.
    fn release(&mut self, dest: &mut Self) {
        dest.polygons.append(&mut self.polygons);
        dest.lines.append(&mut self.lines);
        dest.points.append(&mut self.points);
    }

    /// Reconnects the first and last clipped linestrings if the last ends where the
    /// first begins (`RectangleIntersectionBuilder::reconnect`).
    fn reconnect(&mut self) -> GeosResult<()> {
        if self.lines.len() < 2 {
            return Ok(());
        }

        let can_merge = {
            let cs1 = self.lines.front().expect("len >= 2").coordinates_ro();
            let cs2 = self.lines.back().expect("len >= 2").coordinates_ro();
            let n1 = cs1.len();
            let n2 = cs2.len();
            n1 > 0 && n2 > 0 && cs1.get_xy(0).equals_2d(&cs2.get_xy(n2 - 1))
        };

        if !can_merge {
            return Ok(());
        }

        let line1 = self.lines.pop_front().expect("len >= 2");
        let line2 = self.lines.pop_back().expect("len >= 1");

        let mut ncs = RepeatedPointRemover::remove_repeated_points_seq(line2.coordinates_ro(), 0.0);
        ncs.append_unique(line1.coordinates_ro(), false);

        let merged = self.factory.create_line_string(ncs)?;
        self.lines.push_front(merged);
        Ok(())
    }

    /// Reverses the list of accumulated lines and reverses each line's vertex order.
    fn reverse_lines(&mut self) {
        let mut reversed = VecDeque::with_capacity(self.lines.len());
        while let Some(line) = self.lines.pop_back() {
            reversed.push_back(line.reverse());
        }
        self.lines = reversed;
    }

    /// Builds exterior rings from clipped line parts, closes them clockwise along
    /// rectangle edges, and attaches intact hole polygons (`reconnectPolygons`).
    fn reconnect_polygons(&mut self, rect: &Rectangle) -> GeosResult<()> {
        let mut exterior: Vec<(LinearRing, Vec<LinearRing>)> = Vec::new();

        if self.lines.is_empty() {
            // No boundary lines => rectangle is completely inside the exterior ring
            let ring = rect.to_linear_ring(&self.factory)?;
            exterior.push((ring, Vec::new()));
        } else {
            let mut ring_opt: Option<CoordinateSequence> = None;

            while !self.lines.is_empty() || ring_opt.is_some() {
                if ring_opt.is_none() {
                    let line = self.lines.pop_front().expect("lines non-empty");
                    let cs = line.coordinates_ro();
                    let mut seq = CoordinateSequence::with_zm_capacity(cs.len(), cs.has_z(), false);
                    seq.append(cs);
                    ring_opt = Some(seq);
                }

                let ring = ring_opt.as_mut().expect("initialized above");
                let own_distance = ring_self_distance(rect, ring)?;

                let mut best_distance: Option<f64> = None;
                let mut best_idx = 0usize;
                for (idx, line) in self.lines.iter().enumerate() {
                    let d = ring_to_line_distance(rect, ring, line)?;
                    if best_distance.map_or(true, |best| d < best) {
                        best_distance = Some(d);
                        best_idx = idx;
                    }
                }

                // If own start point is closest, close the ring and emit shell
                if best_distance.map_or(true, |best| own_distance < best) {
                    close_ring(rect, ring)?;
                    normalize_ring(ring);
                    if ring.len() < 4 {
                        return Err(GeosError::illegal_argument(format!(
                            "Invalid number of points in LinearRing found {} - must be 0 or >= 4",
                            ring.len()
                        )));
                    }
                    let completed = ring_opt.take().expect("ring is Some");
                    let shell = self.factory.create_linear_ring(completed)?;
                    exterior.push((shell, Vec::new()));
                } else {
                    let line = self.lines.remove(best_idx).expect("valid index");
                    let cs = line.coordinates_ro();
                    let nr = ring.len();
                    let c_end = ring.get_xy(nr - 1);
                    let c_start = cs.get_xy(0);
                    close_boundary(rect, ring, c_end.x, c_end.y, c_start.x, c_start.y)?;
                    // close_boundary adds cs[0], so append cs[1..]
                    if cs.len() > 1 {
                        ring.append_range(cs, 1, cs.len() - 1);
                    }
                }
            }
        }

        // Attach intact hole polygons to the enclosing exterior shell
        let holes_as_polys: Vec<Polygon> = self.polygons.drain(..).collect();
        for poly in holes_as_polys {
            let (hole, _) = poly.into_rings();
            if exterior.len() == 1 {
                exterior[0].1.push(hole);
            } else if let Some(c) = hole.coordinates_ro().front_xy() {
                for (shell, holes) in &mut exterior {
                    if PointLocation::is_in_ring(&c, shell.coordinates_ro()) {
                        holes.push(hole);
                        break;
                    }
                }
            }
        }

        // Build final polygons
        let mut new_polygons = VecDeque::with_capacity(exterior.len());
        for (shell, holes) in exterior {
            new_polygons.push_back(self.factory.create_polygon(shell, holes)?);
        }

        self.clear();
        self.polygons = new_polygons;
        Ok(())
    }

    /// Builds the final [`Geometry`] from accumulated polygons, lines, and points.
    fn build(mut self) -> GeosResult<Geometry> {
        let total = self.polygons.len() + self.lines.len() + self.points.len();
        if total == 0 {
            return Ok(Geometry::GeometryCollection(
                self.factory.create_empty_geometry_collection(),
            ));
        }

        let mut geoms = Vec::with_capacity(total);
        geoms.extend(self.polygons.drain(..).map(Geometry::Polygon));
        geoms.extend(self.lines.drain(..).map(Geometry::LineString));
        geoms.extend(self.points.drain(..).map(Geometry::Point));

        let factory = geoms[0].factory();
        factory.build_geometry(geoms)
    }
}

/// Clockwise distance along the boundary of `rect` from `(x1, y1)` to `(x2, y2)`.
fn boundary_distance(
    rect: &Rectangle,
    mut x1: f64,
    mut y1: f64,
    x2: f64,
    y2: f64,
) -> GeosResult<f64> {
    let mut pos = rect.position(x1, y1);
    let endpos = rect.position(x2, y2);

    if pos.intersects(RectanglePosition::OUTSIDE)
        || endpos.intersects(RectanglePosition::OUTSIDE)
        || pos.intersects(RectanglePosition::INSIDE)
        || endpos.intersects(RectanglePosition::INSIDE)
        || !RectanglePosition::on_edge(pos)
        || !RectanglePosition::on_edge(endpos)
    {
        return Err(GeosError::illegal_argument(
            "Can't compute distance to non-boundary position.",
        ));
    }

    let mut dist = 0.0;
    for _ in 0..8 {
        if pos.intersects(endpos)
            && ((x1 == rect.xmin() && y2 >= y1)
                || (y1 == rect.ymax() && x2 >= x1)
                || (x1 == rect.xmax() && y2 <= y1)
                || (y1 == rect.ymin() && x2 <= x1))
        {
            dist += (x2 - x1).abs() + (y2 - y1).abs();
            return Ok(dist);
        }

        pos = RectanglePosition::next_edge(pos);
        if pos.intersects(RectanglePosition::LEFT) {
            dist += x1 - rect.xmin();
            x1 = rect.xmin();
        } else if pos.intersects(RectanglePosition::TOP) {
            dist += rect.ymax() - y1;
            y1 = rect.ymax();
        } else if pos.intersects(RectanglePosition::RIGHT) {
            dist += rect.xmax() - x1;
            x1 = rect.xmax();
        } else {
            dist += y1 - rect.ymin();
            y1 = rect.ymin();
        }
    }

    Err(GeosError::illegal_argument(
        "Failed to compute rectangle boundary distance.",
    ))
}

fn ring_to_line_distance(
    rect: &Rectangle,
    ring: &CoordinateSequence,
    line: &LineString,
) -> GeosResult<f64> {
    let c1 = ring.get_xy(ring.len() - 1);
    let c2 = line.coordinates_ro().get_xy(0);
    boundary_distance(rect, c1.x, c1.y, c2.x, c2.y)
}

fn ring_self_distance(rect: &Rectangle, ring: &CoordinateSequence) -> GeosResult<f64> {
    let c1 = ring.get_xy(ring.len() - 1);
    let c2 = ring.get_xy(0);
    boundary_distance(rect, c1.x, c1.y, c2.x, c2.y)
}

fn reverse_points(v: &mut CoordinateSequence, mut start: usize, mut end: usize) {
    while start < end {
        let p1 = v.get_xyzm(start);
        let p2 = v.get_xyzm(end);
        v.set_at(start, p2);
        v.set_at(end, p1);
        start += 1;
        end -= 1;
    }
}

/// Normalizes a closed ring so that its lexicographically smallest `(x, y)` vertex
/// is at index `0` (and duplicated at `n - 1`).
fn normalize_ring(ring: &mut CoordinateSequence) {
    let n = ring.len();
    if n < 2 {
        return;
    }

    let mut best_pos = 0usize;
    let mut best = ring.get_xy(0);
    for pos in 1..n {
        let c = ring.get_xy(pos);
        if c.x < best.x || (c.x == best.x && c.y < best.y) {
            best_pos = pos;
            best = c;
        }
    }

    if best_pos == 0 || best_pos >= n - 1 {
        return;
    }

    reverse_points(ring, 0, best_pos - 1);
    reverse_points(ring, best_pos, n - 2);
    reverse_points(ring, 0, n - 2);

    let first = ring.get_xyzm(0);
    ring.set_at(n - 1, first);
}

/// Closes a path clockwise along `rect` edges from `(x1, y1)` to `(x2, y2)`.
fn close_boundary(
    rect: &Rectangle,
    ring: &mut CoordinateSequence,
    mut x1: f64,
    mut y1: f64,
    x2: f64,
    y2: f64,
) -> GeosResult<()> {
    let endpos = rect.position(x2, y2);
    let mut pos = rect.position(x1, y1);

    for _ in 0..8 {
        if pos.intersects(endpos)
            && ((x1 == rect.xmin() && y2 >= y1)
                || (y1 == rect.ymax() && x2 >= x1)
                || (x1 == rect.xmax() && y2 <= y1)
                || (y1 == rect.ymin() && x2 <= x1))
        {
            if x1 != x2 || y1 != y2 {
                ring.push(Coordinate::new(x2, y2));
            }
            return Ok(());
        }

        pos = RectanglePosition::next_edge(pos);
        if pos.intersects(RectanglePosition::LEFT) {
            x1 = rect.xmin();
        } else if pos.intersects(RectanglePosition::TOP) {
            y1 = rect.ymax();
        } else if pos.intersects(RectanglePosition::RIGHT) {
            x1 = rect.xmax();
        } else {
            y1 = rect.ymin();
        }

        ring.push(Coordinate::new(x1, y1));
    }

    Err(GeosError::illegal_argument(
        "Failed to close boundary along rectangle edges.",
    ))
}

fn close_ring(rect: &Rectangle, ring: &mut CoordinateSequence) -> GeosResult<()> {
    let nr = ring.len();
    let c2 = ring.get_xy(0);
    let c1 = ring.get_xy(nr - 1);
    close_boundary(rect, ring, c1.x, c1.y, c2.x, c2.y)
}

// ============================================================================
// Edge clipping helpers
// ============================================================================

#[inline]
fn different(x1: f64, y1: f64, x2: f64, y2: f64) -> bool {
    !(x1 == x2 && y1 == y2)
}

#[inline]
fn clip_one_edge(x1: &mut f64, y1: &mut f64, z1: &mut f64, x2: f64, y2: f64, z2: f64, limit: f64) {
    if x2 == limit {
        *y1 = y2;
        *x1 = x2;
        *z1 = z2;
    }

    if *x1 != x2 {
        let fraction = (limit - *x1) / (x2 - *x1);
        *y1 += (y2 - *y1) * fraction;
        *z1 += (z2 - *z1) * fraction;
        *x1 = limit;
    }
}

#[inline]
fn clip_to_edges(
    x1: &mut f64,
    y1: &mut f64,
    z1: &mut f64,
    x2: f64,
    y2: f64,
    z2: f64,
    rect: &Rectangle,
) {
    if *x1 < rect.xmin() {
        clip_one_edge(x1, y1, z1, x2, y2, z2, rect.xmin());
    } else if *x1 > rect.xmax() {
        clip_one_edge(x1, y1, z1, x2, y2, z2, rect.xmax());
    }

    if *y1 < rect.ymin() {
        clip_one_edge(y1, x1, z1, y2, x2, z2, rect.ymin());
    } else if *y1 > rect.ymax() {
        clip_one_edge(y1, x1, z1, y2, x2, z2, rect.ymax());
    }
}

// ============================================================================
// RectangleIntersection
// ============================================================================

/// Speed-optimized clipping of a [`Geometry`] against a [`Rectangle`]
/// (`geos::operation::intersection::RectangleIntersection`).
pub struct RectangleIntersection;

impl RectangleIntersection {
    /// Clips `geom` to `rect`, keeping polygonal areas intact and interpolating Z
    /// via [`ElevationModel`] when `geom` has Z ordinates (`RectangleIntersection::clip`).
    pub fn clip(geom: &Geometry, rect: &Rectangle) -> GeosResult<Geometry> {
        let ri = RectangleClipper::new(geom, rect);
        let mut result = ri.clip_impl(true)?;

        if geom.has_z() {
            let mut elev_model = ElevationModel::create_single(geom);
            elev_model.populate_z(&mut result);
        }

        Ok(result)
    }

    /// Clips the boundary of `geom` to `rect`, converting clipped polygons into
    /// linestrings while keeping completely interior polygons intact
    /// (`RectangleIntersection::clipBoundary`).
    pub fn clip_boundary(geom: &Geometry, rect: &Rectangle) -> GeosResult<Geometry> {
        let ri = RectangleClipper::new(geom, rect);
        ri.clip_impl(false)
    }
}

struct RectangleClipper<'a> {
    geom: &'a Geometry,
    rect: &'a Rectangle,
    factory: GeometryFactory,
}

impl<'a> RectangleClipper<'a> {
    fn new(geom: &'a Geometry, rect: &'a Rectangle) -> Self {
        Self {
            geom,
            rect,
            factory: geom.factory(),
        }
    }

    fn clip_impl(&self, keep_polygons: bool) -> GeosResult<Geometry> {
        let mut parts = RectangleIntersectionBuilder::new(self.factory);
        self.clip_geom(self.geom.as_ref(), &mut parts, self.rect, keep_polygons)?;
        parts.build()
    }

    fn clip_geom(
        &self,
        g: GeometryRef<'_>,
        parts: &mut RectangleIntersectionBuilder,
        rect: &Rectangle,
        keep_polygons: bool,
    ) -> GeosResult<()> {
        match g {
            GeometryRef::Point(pt) => {
                self.clip_point(pt, parts, rect);
                Ok(())
            }
            GeometryRef::MultiPoint(mp) => {
                self.clip_multipoint(mp, parts, rect);
                Ok(())
            }
            GeometryRef::LineString(ls) => self.clip_linestring(ls, parts, rect),
            GeometryRef::LinearRing(lr) => self.clip_linestring(lr.as_line_string(), parts, rect),
            GeometryRef::MultiLineString(mls) => self.clip_multilinestring(mls, parts, rect),
            GeometryRef::Polygon(poly) => self.clip_polygon(poly, parts, rect, keep_polygons),
            GeometryRef::MultiPolygon(mpoly) => {
                self.clip_multipolygon(mpoly, parts, rect, keep_polygons)
            }
            GeometryRef::GeometryCollection(gc) => {
                self.clip_geometrycollection(gc, parts, rect, keep_polygons)
            }
            GeometryRef::CircularString(_)
            | GeometryRef::CompoundCurve(_)
            | GeometryRef::CurvePolygon(_)
            | GeometryRef::MultiCurve(_)
            | GeometryRef::MultiSurface(_) => Err(GeosError::unsupported_operation(
                "Encountered an unknown geometry component when clipping polygons",
            )),
        }
    }

    fn clip_point(&self, g: &Point, parts: &mut RectangleIntersectionBuilder, rect: &Rectangle) {
        if g.is_empty() {
            return;
        }
        let Some(c) = g.coordinate() else {
            return;
        };
        if rect.position(c.x, c.y) == RectanglePosition::INSIDE {
            parts.add_point(g.clone());
        }
    }

    fn clip_multipoint(
        &self,
        g: &MultiPoint,
        parts: &mut RectangleIntersectionBuilder,
        rect: &Rectangle,
    ) {
        if g.is_empty() {
            return;
        }
        for pt in g.geometries() {
            self.clip_point(pt, parts, rect);
        }
    }

    fn clip_linestring(
        &self,
        g: &LineString,
        parts: &mut RectangleIntersectionBuilder,
        rect: &Rectangle,
    ) -> GeosResult<()> {
        if g.is_empty() {
            return Ok(());
        }
        if self.clip_linestring_parts(g, parts, rect)? {
            parts.add_line(g.clone());
        }
        Ok(())
    }

    fn clip_multilinestring(
        &self,
        g: &MultiLineString,
        parts: &mut RectangleIntersectionBuilder,
        rect: &Rectangle,
    ) -> GeosResult<()> {
        if g.is_empty() {
            return Ok(());
        }
        for ls in g.geometries() {
            self.clip_linestring(ls, parts, rect)?;
        }
        Ok(())
    }

    fn clip_polygon(
        &self,
        g: &Polygon,
        parts: &mut RectangleIntersectionBuilder,
        rect: &Rectangle,
        keep_polygons: bool,
    ) -> GeosResult<()> {
        if g.is_empty() {
            return Ok(());
        }
        if keep_polygons {
            self.clip_polygon_to_polygons(g, parts, rect)
        } else {
            self.clip_polygon_to_linestrings(g, parts, rect)
        }
    }

    fn clip_multipolygon(
        &self,
        g: &MultiPolygon,
        parts: &mut RectangleIntersectionBuilder,
        rect: &Rectangle,
        keep_polygons: bool,
    ) -> GeosResult<()> {
        if g.is_empty() {
            return Ok(());
        }
        for poly in g.geometries() {
            self.clip_polygon(poly, parts, rect, keep_polygons)?;
        }
        Ok(())
    }

    fn clip_geometrycollection(
        &self,
        g: &GeometryCollection,
        parts: &mut RectangleIntersectionBuilder,
        rect: &Rectangle,
        keep_polygons: bool,
    ) -> GeosResult<()> {
        if g.is_empty() {
            return Ok(());
        }
        for sub in g.geometries() {
            self.clip_geom(sub.as_ref(), parts, rect, keep_polygons)?;
        }
        Ok(())
    }

    fn clip_polygon_to_linestrings(
        &self,
        g: &Polygon,
        to_parts: &mut RectangleIntersectionBuilder,
        rect: &Rectangle,
    ) -> GeosResult<()> {
        if g.is_empty() {
            return Ok(());
        }

        let mut parts = RectangleIntersectionBuilder::new(self.factory);

        // If everything was in, clone the original polygon
        if self.clip_linestring_parts(g.exterior_ring().as_line_string(), &mut parts, rect)? {
            to_parts.add_polygon(g.clone());
            return Ok(());
        }

        if parts.is_empty() {
            if g.num_interior_rings() == 0 {
                return Ok(());
            }
        } else {
            parts.reconnect()?;
            parts.release(to_parts);
        }

        // Clipped holes become linestrings; intact holes become polygons without holes
        for hole in g.interior_rings() {
            if self.clip_linestring_parts(hole.as_line_string(), &mut parts, rect)? {
                let poly = self.factory.create_polygon_shell(hole.clone())?;
                to_parts.add_polygon(poly);
            } else if !parts.is_empty() {
                parts.reconnect()?;
                parts.release(to_parts);
            }
        }
        Ok(())
    }

    fn clip_polygon_to_polygons(
        &self,
        g: &Polygon,
        to_parts: &mut RectangleIntersectionBuilder,
        rect: &Rectangle,
    ) -> GeosResult<()> {
        if g.is_empty() {
            return Ok(());
        }

        let mut parts = RectangleIntersectionBuilder::new(self.factory);

        let shell = g.exterior_ring().as_line_string();
        if self.clip_linestring_parts(shell, &mut parts, rect)? {
            to_parts.add_polygon(g.clone());
            return Ok(());
        }

        if parts.is_empty() {
            let rect_center = CoordinateXY::new(
                rect.xmin() + (rect.xmax() - rect.xmin()) / 2.0,
                rect.ymin() + (rect.ymax() - rect.ymin()) / 2.0,
            );
            if PointLocation::locate_in_ring(&rect_center, shell.coordinates_ro())
                != Location::Interior
            {
                return Ok(());
            }
        } else if Orientation::is_ccw(shell.coordinates_ro()) {
            parts.reverse_lines();
        }

        // Reconnect first/last so all endpoints lie on rectangle edges
        parts.reconnect()?;

        // Handle holes: clipped ones become exterior linework, intact ones become holes
        for hole in g.interior_rings() {
            let mut hole_parts = RectangleIntersectionBuilder::new(self.factory);
            if self.clip_linestring_parts(hole.as_line_string(), &mut hole_parts, rect)? {
                let poly = self.factory.create_polygon_shell(hole.clone())?;
                parts.add_polygon(poly);
            } else if !hole_parts.is_empty() {
                if !Orientation::is_ccw(hole.coordinates_ro()) {
                    hole_parts.reverse_lines();
                }
                hole_parts.reconnect()?;
                hole_parts.release(&mut parts);
            } else {
                let rect_center = CoordinateXY::new(
                    rect.xmin() + (rect.xmax() - rect.xmin()) / 2.0,
                    rect.ymin() + (rect.ymax() - rect.ymin()) / 2.0,
                );
                if PointLocation::is_in_ring(&rect_center, hole.coordinates_ro()) {
                    // Rectangle is completely inside the hole
                    return Ok(());
                }
            }
        }

        parts.reconnect_polygons(rect)?;
        parts.release(to_parts);
        Ok(())
    }

    /// Clips `gi` against `rect`, adding clipped sub-linestrings to `parts`.
    ///
    /// Returns `Ok(true)` if `gi` was completely inside `rect` (producing no output
    /// in `parts`), or `Ok(false)` otherwise.
    fn clip_linestring_parts(
        &self,
        gi: &LineString,
        parts: &mut RectangleIntersectionBuilder,
        rect: &Rectangle,
    ) -> GeosResult<bool> {
        let n = gi.num_points();
        if n < 1 {
            return Ok(false);
        }

        let raw_cs = gi.coordinates_ro();
        let has_z = raw_cs.has_z();
        let mut cs = Vec::with_capacity(n);
        for idx in 0..n {
            cs.push(raw_cs.get_xyz(idx));
        }

        let mut x0 = 0.0;
        let mut y0 = 0.0;
        let mut z0 = 0.0;
        let mut add_start = false;

        let mut i = 0usize;

        while i < n {
            let mut x = cs[i].x;
            let mut y = cs[i].y;
            let mut z: f64;
            let mut pos = rect.position(x, y);

            if pos == RectanglePosition::OUTSIDE {
                // Skip outside runs quickly
                i += 1;
                if x < rect.xmin() {
                    while i < n && cs[i].x < rect.xmin() {
                        i += 1;
                    }
                } else if x > rect.xmax() {
                    while i < n && cs[i].x > rect.xmax() {
                        i += 1;
                    }
                } else if y < rect.ymin() {
                    while i < n && cs[i].y < rect.ymin() {
                        i += 1;
                    }
                } else if y > rect.ymax() {
                    while i < n && cs[i].y > rect.ymax() {
                        i += 1;
                    }
                }

                if i >= n {
                    return Ok(false);
                }

                x = cs[i].x;
                y = cs[i].y;
                z = cs[i].z;
                pos = rect.position(x, y);

                x0 = cs[i - 1].x;
                y0 = cs[i - 1].y;
                z0 = cs[i - 1].z;
                clip_to_edges(&mut x0, &mut y0, &mut z0, x, y, z, rect);

                if pos == RectanglePosition::INSIDE {
                    add_start = true;
                } else if pos == RectanglePosition::OUTSIDE {
                    // Outside -> Outside: check whether segment crosses the box
                    clip_to_edges(&mut x, &mut y, &mut z, x0, y0, z0, rect);

                    let prev_pos = rect.position(x0, y0);
                    pos = rect.position(x, y);

                    if different(x0, y0, x, y)
                        && RectanglePosition::on_edge(prev_pos)
                        && RectanglePosition::on_edge(pos)
                        && !RectanglePosition::on_same_edge(prev_pos, pos)
                    {
                        let mut coords = CoordinateSequence::with_zm_capacity(2, has_z, false);
                        coords.push(Coordinate::new_xyz(x0, y0, z0));
                        coords.push(Coordinate::new_xyz(x, y, z));
                        let line = self.factory.create_line_string(coords)?;
                        parts.add_line(line);
                    }
                } else {
                    // Outside -> Edge
                    let newpos = rect.position(x0, y0);
                    if !RectanglePosition::on_same_edge(pos, newpos) {
                        add_start = true;
                    }
                }
            } else {
                // Inside or on edge
                let mut start_index = i;
                let mut go_outside = false;

                while !go_outside {
                    i += 1;
                    if i >= n {
                        break;
                    }

                    x = cs[i].x;
                    y = cs[i].y;
                    z = cs[i].z;

                    let prev_pos = pos;
                    pos = rect.position(x, y);

                    if pos == RectanglePosition::INSIDE {
                        // Keep going
                    } else if pos == RectanglePosition::OUTSIDE {
                        go_outside = true;

                        clip_to_edges(
                            &mut x,
                            &mut y,
                            &mut z,
                            cs[i - 1].x,
                            cs[i - 1].y,
                            cs[i - 1].z,
                            rect,
                        );
                        pos = rect.position(x, y);

                        let through_box = different(x, y, cs[i].x, cs[i].y)
                            && !RectanglePosition::on_same_edge(prev_pos, pos);

                        if start_index < i - 1 || add_start || through_box {
                            let mut coords = CoordinateSequence::with_zm_capacity(
                                (i - start_index) + 2,
                                has_z,
                                false,
                            );
                            if add_start {
                                coords.push(Coordinate::new_xyz(x0, y0, z0));
                                add_start = false;
                            }
                            for c in &cs[start_index..i] {
                                coords.push(*c);
                            }
                            if through_box {
                                coords.push(Coordinate::new_xyz(x, y, z));
                            }
                            let line = self.factory.create_line_string(coords)?;
                            parts.add_line(line);
                        }
                    } else if RectanglePosition::on_same_edge(prev_pos, pos) {
                        if start_index < i - 1 || add_start {
                            let mut coords = CoordinateSequence::with_zm_capacity(
                                (i - start_index) + 1,
                                has_z,
                                false,
                            );
                            if add_start {
                                coords.push(Coordinate::new_xyz(x0, y0, z0));
                                add_start = false;
                            }
                            for c in &cs[start_index..i] {
                                coords.push(*c);
                            }
                            let line = self.factory.create_line_string(coords)?;
                            parts.add_line(line);
                        }
                        start_index = i;
                    }
                }

                // Entire linestring was inside / non-clipped
                if start_index == 0 && i >= n {
                    return Ok(true);
                }

                // Flush trailing segment if input ended while inside/on edge
                if !go_outside && (start_index < i - 1 || add_start) {
                    let mut coords =
                        CoordinateSequence::with_zm_capacity((i - start_index) + 1, has_z, false);
                    if add_start {
                        coords.push(Coordinate::new_xyz(x0, y0, z0));
                        add_start = false;
                    }
                    for c in &cs[start_index..i] {
                        coords.push(*c);
                    }
                    let line = self.factory.create_line_string(coords)?;
                    parts.add_line(line);
                }
            }
        }

        Ok(false)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::GeometryTypeId;

    fn make_poly(gf: &GeometryFactory, ring: &[(f64, f64)]) -> Polygon {
        let coords: Vec<CoordinateXY> =
            ring.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&coords))
            .unwrap()
    }

    fn make_line(gf: &GeometryFactory, pts: &[(f64, f64)]) -> LineString {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_line_string(CoordinateSequence::from_xy(&coords))
            .unwrap()
    }

    #[test]
    fn rectangle_validation_positions_and_conversions() {
        assert!(Rectangle::new(10.0, 0.0, 10.0, 10.0).is_err());
        assert!(Rectangle::new(10.0, 5.0, 5.0, 10.0).is_err());
        assert!(Rectangle::new(0.0, f64::NAN, 10.0, 10.0).is_err());

        let rect = Rectangle::new(0.0, 0.0, 10.0, 20.0).unwrap();
        assert_eq!(rect.position(5.0, 10.0), RectanglePosition::INSIDE);
        assert_eq!(rect.position(-1.0, 10.0), RectanglePosition::OUTSIDE);
        assert_eq!(rect.position(f64::NAN, 5.0), RectanglePosition::OUTSIDE);
        assert_eq!(rect.position(0.0, 10.0), RectanglePosition::LEFT);
        assert_eq!(rect.position(10.0, 10.0), RectanglePosition::RIGHT);
        assert_eq!(rect.position(5.0, 0.0), RectanglePosition::BOTTOM);
        assert_eq!(rect.position(5.0, 20.0), RectanglePosition::TOP);
        assert_eq!(rect.position(0.0, 0.0), RectanglePosition::BOTTOM_LEFT);
        assert_eq!(rect.position(0.0, 20.0), RectanglePosition::TOP_LEFT);
        assert_eq!(rect.position(10.0, 20.0), RectanglePosition::TOP_RIGHT);
        assert_eq!(rect.position(10.0, 0.0), RectanglePosition::BOTTOM_RIGHT);

        let gf = GeometryFactory::new();
        let poly = rect.to_polygon(&gf).unwrap();
        assert!((poly.area() - 200.0).abs() < 1e-12);
    }

    #[test]
    fn clip_points_lines_and_polygons() {
        let gf = GeometryFactory::new();
        let rect = Rectangle::new(0.0, 0.0, 10.0, 10.0).unwrap();

        // Point strictly inside vs on edge vs outside
        let pt_in: Geometry = gf.create_point_xy(CoordinateXY::new(5.0, 5.0)).into();
        let pt_edge: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 5.0)).into();
        let pt_out: Geometry = gf.create_point_xy(CoordinateXY::new(20.0, 5.0)).into();
        assert_eq!(
            RectangleIntersection::clip(&pt_in, &rect)
                .unwrap()
                .geometry_type_id(),
            GeometryTypeId::Point
        );
        assert!(RectangleIntersection::clip(&pt_edge, &rect)
            .unwrap()
            .is_empty());
        assert!(RectangleIntersection::clip(&pt_out, &rect)
            .unwrap()
            .is_empty());

        // Diagonal line crossing rect from outside to outside
        let diag: Geometry = make_line(&gf, &[(-5.0, -5.0), (15.0, 15.0)]).into();
        let clipped_diag = RectangleIntersection::clip(&diag, &rect).unwrap();
        assert_eq!(clipped_diag.geometry_type_id(), GeometryTypeId::LineString);
        assert!((clipped_diag.length() - 200.0_f64.sqrt()).abs() < 1e-12);

        // Polygon partially overlapping rect
        let poly: Geometry = make_poly(
            &gf,
            &[
                (5.0, 5.0),
                (15.0, 5.0),
                (15.0, 15.0),
                (5.0, 15.0),
                (5.0, 5.0),
            ],
        )
        .into();
        let clipped_poly = RectangleIntersection::clip(&poly, &rect).unwrap();
        assert_eq!(clipped_poly.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((clipped_poly.area() - 25.0).abs() < 1e-12);

        // Rectangle completely inside polygon
        let big_poly: Geometry = make_poly(
            &gf,
            &[
                (-10.0, -10.0),
                (20.0, -10.0),
                (20.0, 20.0),
                (-10.0, 20.0),
                (-10.0, -10.0),
            ],
        )
        .into();
        let clipped_big = RectangleIntersection::clip(&big_poly, &rect).unwrap();
        assert_eq!(clipped_big.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((clipped_big.area() - 100.0).abs() < 1e-12);

        // Polygon with hole: rect completely inside hole => empty
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-20.0, -20.0),
                CoordinateXY::new(30.0, -20.0),
                CoordinateXY::new(30.0, 30.0),
                CoordinateXY::new(-20.0, 30.0),
                CoordinateXY::new(-20.0, -20.0),
            ]))
            .unwrap();
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-5.0, -5.0),
                CoordinateXY::new(15.0, -5.0),
                CoordinateXY::new(15.0, 15.0),
                CoordinateXY::new(-5.0, 15.0),
                CoordinateXY::new(-5.0, -5.0),
            ]))
            .unwrap();
        let donut: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();
        assert!(RectangleIntersection::clip(&donut, &rect)
            .unwrap()
            .is_empty());

        // Polygon with intact hole inside rect
        let small_hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(8.0, 2.0),
                CoordinateXY::new(8.0, 8.0),
                CoordinateXY::new(2.0, 8.0),
                CoordinateXY::new(2.0, 2.0),
            ]))
            .unwrap();
        let shell2 = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-10.0, -10.0),
                CoordinateXY::new(20.0, -10.0),
                CoordinateXY::new(20.0, 20.0),
                CoordinateXY::new(-10.0, 20.0),
                CoordinateXY::new(-10.0, -10.0),
            ]))
            .unwrap();
        let donut2: Geometry = gf.create_polygon(shell2, vec![small_hole]).unwrap().into();
        let clipped_donut2 = RectangleIntersection::clip(&donut2, &rect).unwrap();
        assert!((clipped_donut2.area() - 64.0).abs() < 1e-12);

        // Polygon with partially clipped hole
        let partial_hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 2.0),
                CoordinateXY::new(15.0, 2.0),
                CoordinateXY::new(15.0, 8.0),
                CoordinateXY::new(5.0, 8.0),
                CoordinateXY::new(5.0, 2.0),
            ]))
            .unwrap();
        let shell3 = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-10.0, -10.0),
                CoordinateXY::new(20.0, -10.0),
                CoordinateXY::new(20.0, 20.0),
                CoordinateXY::new(-10.0, 20.0),
                CoordinateXY::new(-10.0, -10.0),
            ]))
            .unwrap();
        let donut3: Geometry = gf
            .create_polygon(shell3, vec![partial_hole])
            .unwrap()
            .into();
        let clipped_donut3 = RectangleIntersection::clip(&donut3, &rect).unwrap();
        // 100 - (5 * 6) = 70
        assert!((clipped_donut3.area() - 70.0).abs() < 1e-12);
    }

    #[test]
    fn clip_boundary_and_z_interpolation() {
        let gf = GeometryFactory::new();
        let rect = Rectangle::new(0.0, 0.0, 10.0, 10.0).unwrap();

        // clip_boundary turns a clipped polygon into linestring(s)
        let poly: Geometry = make_poly(
            &gf,
            &[
                (5.0, 5.0),
                (15.0, 5.0),
                (15.0, 15.0),
                (5.0, 15.0),
                (5.0, 5.0),
            ],
        )
        .into();
        let clipped_bnd = RectangleIntersection::clip_boundary(&poly, &rect).unwrap();
        assert_eq!(clipped_bnd.geometry_type_id(), GeometryTypeId::LineString);
        assert!((clipped_bnd.length() - 10.0).abs() < 1e-12);

        // 3D polygon preserves and populates Z values on clipped corners
        let poly_z: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xyz_explicit(&[
                Coordinate::new_xyz(5.0, 5.0, 10.0),
                Coordinate::new_xyz(15.0, 5.0, 20.0),
                Coordinate::new_xyz(15.0, 15.0, 30.0),
                Coordinate::new_xyz(5.0, 15.0, 20.0),
                Coordinate::new_xyz(5.0, 5.0, 10.0),
            ]))
            .unwrap()
            .into();
        let clipped_z = RectangleIntersection::clip(&poly_z, &rect).unwrap();
        assert!(clipped_z.has_z());
        assert!((clipped_z.area() - 25.0).abs() < 1e-12);
        let seq = clipped_z.coordinates();
        for i in 0..seq.len() {
            assert!(!seq.get_z(i).is_nan(), "vertex {i} has NaN Z");
        }

        // Curved geometries are rejected with UnsupportedOperation
        let arc: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert!(matches!(
            RectangleIntersection::clip(&arc, &rect),
            Err(GeosError::UnsupportedOperation(_))
        ));
    }

    #[test]
    fn clip_concave_split_cw_ccw_and_collections() {
        let gf = GeometryFactory::new();
        let rect = Rectangle::new(0.0, 0.0, 10.0, 10.0).unwrap();

        // U-shaped polygon entering the right edge twice => splits into 2 polygons inside rect
        let u_shape_ccw: Geometry = make_poly(
            &gf,
            &[
                (6.0, 1.0),
                (15.0, 1.0),
                (15.0, 9.0),
                (6.0, 9.0),
                (6.0, 7.0),
                (12.0, 7.0),
                (12.0, 3.0),
                (6.0, 3.0),
                (6.0, 1.0),
            ],
        )
        .into();
        let clipped_ccw = RectangleIntersection::clip(&u_shape_ccw, &rect).unwrap();
        assert_eq!(clipped_ccw.geometry_type_id(), GeometryTypeId::MultiPolygon);
        assert_eq!(clipped_ccw.num_geometries(), 2);
        // Two 4x2 rectangles => total area 16
        assert!((clipped_ccw.area() - 16.0).abs() < 1e-12);

        // Same polygon reversed (CW shell) gives identical area and polygon count
        let u_shape_cw = u_shape_ccw.reverse();
        let clipped_cw = RectangleIntersection::clip(&u_shape_cw, &rect).unwrap();
        assert_eq!(clipped_cw.geometry_type_id(), GeometryTypeId::MultiPolygon);
        assert_eq!(clipped_cw.num_geometries(), 2);
        assert!((clipped_cw.area() - 16.0).abs() < 1e-12);

        // Reconnect first & last linestring in clip_boundary (classic triangle case from header doc)
        let tri: Geometry =
            make_poly(&gf, &[(5.0, 10.0), (0.0, 0.0), (10.0, 0.0), (5.0, 10.0)]).into();
        let tri_bnd = RectangleIntersection::clip_boundary(&tri, &rect).unwrap();
        assert_eq!(tri_bnd.geometry_type_id(), GeometryTypeId::LineString);
        assert_eq!(tri_bnd.num_points(), 3);

        // Heterogeneous GeometryCollection with MultiPoint, MultiLineString, LinearRing, MultiPolygon
        let mp: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(2.0, 2.0)),
                gf.create_point_xy(CoordinateXY::new(20.0, 20.0)),
            ])
            .into();
        let mls: Geometry = gf
            .create_multi_line_string(vec![
                make_line(&gf, &[(-5.0, 5.0), (5.0, 5.0)]),
                make_line(&gf, &[(20.0, 20.0), (30.0, 30.0)]),
            ])
            .into();
        let lr: Geometry = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(3.0, 1.0),
                CoordinateXY::new(3.0, 3.0),
                CoordinateXY::new(1.0, 3.0),
                CoordinateXY::new(1.0, 1.0),
            ]))
            .unwrap()
            .into();
        let gc: Geometry = gf
            .create_geometry_collection(vec![mp, mls, lr, u_shape_ccw])
            .into();
        let clipped_gc = RectangleIntersection::clip(&gc, &rect).unwrap();
        assert_eq!(
            clipped_gc.geometry_type_id(),
            GeometryTypeId::GeometryCollection
        );
        assert!((clipped_gc.area() - 16.0).abs() < 1e-12);
    }

    #[test]
    fn multithreaded_rectangle_clip_determinism() {
        let gf = GeometryFactory::new();
        let rect = Rectangle::new(0.0, 0.0, 10.0, 10.0).unwrap();
        let poly: Geometry = make_poly(
            &gf,
            &[
                (-3.0, 2.0),
                (5.0, -4.0),
                (14.0, 6.0),
                (4.0, 15.0),
                (-3.0, 2.0),
            ],
        )
        .into();

        let run = || {
            let c = RectangleIntersection::clip(&poly, &rect).unwrap();
            (c.area(), c.length(), c.num_points())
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
