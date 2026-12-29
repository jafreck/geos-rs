//! Interior point computation for puntal, lineal, and areal geometries matching GEOS 3.15.1:
//! - [`InteriorPointPoint`] (`InteriorPointPoint.h/.cpp`)
//! - [`InteriorPointLine`] (`InteriorPointLine.h/.cpp`)
//! - [`InteriorPointArea`] (`InteriorPointArea.h/.cpp`)
//! - [`InteriorPoint`] high-level dispatcher matching `Geometry::getInteriorPoint()`

use std::cmp::Ordering;

use crate::core::{
    Coord, Coordinate, CoordinateSequence, CoordinateXY, Dimension, Envelope, GeosError, GeosResult,
};
use crate::geom::{Geometry, GeometryFactory, GeometryRef, LineString, LinearRing, Point, Polygon};

use crate::algorithm::centroid::Centroid;

// ============================================================================
// InteriorPointPoint
// ============================================================================

/// Computes a point in the interior of a puntal (0-dimensional) [`Geometry`] by choosing
/// the point closest to the geometry's centroid (`geos::algorithm::InteriorPointPoint`).
#[derive(Debug, Clone)]
pub struct InteriorPointPoint {
    centroid: CoordinateXY,
    min_distance: f64,
    interior_point: Option<CoordinateXY>,
}

impl InteriorPointPoint {
    /// Creates a new `InteriorPointPoint` finder for `g`.
    pub fn new(g: &Geometry) -> GeosResult<Self> {
        let mut finder = Self {
            centroid: CoordinateXY::NULL,
            min_distance: f64::INFINITY,
            interior_point: None,
        };
        if let Some(cent) = Centroid::geometry_centroid_coord(g)? {
            finder.centroid = cent;
            finder.add(g.as_ref());
        }
        Ok(finder)
    }

    /// Returns the computed interior point, or `None` if the input was empty.
    #[inline]
    pub const fn get_interior_point(&self) -> Option<CoordinateXY> {
        self.interior_point
    }

    fn add(&mut self, geom: GeometryRef<'_>) {
        if geom.is_empty() {
            return;
        }
        match geom {
            GeometryRef::Point(po) => {
                if let Some(c) = po.coordinate() {
                    self.add_coord(c);
                }
            }
            GeometryRef::MultiPoint(mp) => {
                for pt in mp.geometries() {
                    if !pt.is_empty() {
                        if let Some(c) = pt.coordinate() {
                            self.add_coord(c);
                        }
                    }
                }
            }
            GeometryRef::GeometryCollection(gc) => {
                for sub in gc.geometries() {
                    self.add(sub.as_ref());
                }
            }
            _ => {}
        }
    }

    fn add_coord(&mut self, point: CoordinateXY) {
        let dist = point.distance(&self.centroid);
        if self.interior_point.is_none() || dist < self.min_distance {
            self.interior_point = Some(point);
            self.min_distance = dist;
        }
    }
}

// ============================================================================
// InteriorPointLine
// ============================================================================

/// Computes a point in the interior of a lineal (1-dimensional) [`Geometry`]
/// (`geos::algorithm::InteriorPointLine`).
///
/// Algorithm:
/// - Finds an interior vertex closest to the centroid of the geometry.
/// - If no interior vertex exists, finds an endpoint closest to the centroid.
#[derive(Debug, Clone)]
pub struct InteriorPointLine {
    centroid: CoordinateXY,
    min_distance: f64,
    interior_point: Option<Coordinate>,
}

impl InteriorPointLine {
    /// Creates a new `InteriorPointLine` finder for `g`.
    pub fn new(g: &Geometry) -> GeosResult<Self> {
        let mut finder = Self {
            centroid: CoordinateXY::NULL,
            min_distance: f64::INFINITY,
            interior_point: None,
        };
        if let Some(cent) = Centroid::geometry_centroid_coord(g)? {
            finder.centroid = cent;
            finder.add_interior(g.as_ref());
        }
        if finder.interior_point.is_none() {
            finder.add_endpoints(g.as_ref());
        }
        Ok(finder)
    }

    /// Returns the computed interior point (preserving Z if present), or `None` if empty.
    #[inline]
    pub const fn get_interior_point(&self) -> Option<Coordinate> {
        self.interior_point
    }

    /// Returns the computed 2D interior point, or `None` if empty.
    #[inline]
    pub fn get_interior_point_xy(&self) -> Option<CoordinateXY> {
        self.interior_point.map(|c| c.to_xy())
    }

    fn add_interior(&mut self, geom: GeometryRef<'_>) {
        match geom {
            GeometryRef::LineString(ls) => {
                if !ls.is_empty() {
                    self.add_interior_seq(ls.coordinates_ro());
                }
            }
            GeometryRef::LinearRing(lr) => {
                if !lr.is_empty() {
                    self.add_interior_seq(lr.coordinates_ro());
                }
            }
            GeometryRef::MultiLineString(mls) => {
                for ls in mls.geometries() {
                    if !ls.is_empty() {
                        self.add_interior_seq(ls.coordinates_ro());
                    }
                }
            }
            GeometryRef::GeometryCollection(gc) => {
                for sub in gc.geometries() {
                    self.add_interior(sub.as_ref());
                }
            }
            _ => {}
        }
    }

    fn add_interior_seq(&mut self, pts: &CoordinateSequence) {
        let n = pts.len().saturating_sub(1);
        for i in 1..n {
            self.add_coord(pts.get_xyz(i));
        }
    }

    fn add_endpoints(&mut self, geom: GeometryRef<'_>) {
        match geom {
            GeometryRef::LineString(ls) => {
                self.add_endpoints_seq(ls.coordinates_ro());
            }
            GeometryRef::LinearRing(lr) => {
                self.add_endpoints_seq(lr.coordinates_ro());
            }
            GeometryRef::MultiLineString(mls) => {
                for ls in mls.geometries() {
                    self.add_endpoints_seq(ls.coordinates_ro());
                }
            }
            GeometryRef::GeometryCollection(gc) => {
                for sub in gc.geometries() {
                    self.add_endpoints(sub.as_ref());
                }
            }
            _ => {}
        }
    }

    fn add_endpoints_seq(&mut self, pts: &CoordinateSequence) {
        let npts = pts.len();
        if npts > 0 {
            self.add_coord(pts.get_xyz(0));
            if npts > 1 {
                self.add_coord(pts.get_xyz(npts - 1));
            }
        }
    }

    fn add_coord(&mut self, point: Coordinate) {
        let dist = point.distance(&self.centroid);
        if self.interior_point.is_none() || dist < self.min_distance {
            self.interior_point = Some(point);
            self.min_distance = dist;
        }
    }
}

// ============================================================================
// InteriorPointArea
// ============================================================================

#[inline]
fn avg(a: f64, b: f64) -> f64 {
    (a + b) / 2.0
}

struct ScanLineYOrdinateFinder<'a> {
    poly: &'a Polygon,
    centre_y: f64,
    hi_y: f64,
    lo_y: f64,
}

impl<'a> ScanLineYOrdinateFinder<'a> {
    fn get_scan_line_y(poly: &'a Polygon) -> f64 {
        let env = poly.envelope_internal();
        let hi_y = env.max_y();
        let lo_y = env.min_y();
        let centre_y = avg(lo_y, hi_y);
        let mut finder = Self {
            poly,
            centre_y,
            hi_y,
            lo_y,
        };
        finder.compute()
    }

    fn compute(&mut self) -> f64 {
        self.process_line(self.poly.exterior_ring().as_line_string());
        for hole in self.poly.interior_rings() {
            self.process_line(hole.as_line_string());
        }
        avg(self.hi_y, self.lo_y)
    }

    fn process_line(&mut self, line: &LineString) {
        let seq = line.coordinates_ro();
        for i in 0..seq.len() {
            self.update_interval(seq.get_y(i));
        }
    }

    fn update_interval(&mut self, y: f64) {
        if y <= self.centre_y {
            if y > self.lo_y {
                self.lo_y = y;
            }
        } else if y < self.hi_y {
            self.hi_y = y;
        }
    }
}

struct InteriorPointPolygon<'a> {
    polygon: &'a Polygon,
    interior_point_y: f64,
    interior_section_width: f64,
    interior_point: CoordinateXY,
}

impl<'a> InteriorPointPolygon<'a> {
    fn new(polygon: &'a Polygon) -> Self {
        let interior_point_y = ScanLineYOrdinateFinder::get_scan_line_y(polygon);
        Self {
            polygon,
            interior_point_y,
            interior_section_width: 0.0,
            interior_point: CoordinateXY::NULL,
        }
    }

    fn process(&mut self) {
        if self.polygon.is_empty() {
            return;
        }
        // Default interior point in case polygon has zero area
        if let Some(c) = self.polygon.coordinate() {
            self.interior_point = c;
        }

        let mut crossings = Vec::new();
        self.scan_ring(self.polygon.exterior_ring(), &mut crossings);
        for hole in self.polygon.interior_rings() {
            self.scan_ring(hole, &mut crossings);
        }
        self.find_best_midpoint(&mut crossings);
    }

    fn scan_ring(&self, ring: &LinearRing, crossings: &mut Vec<f64>) {
        if !Self::intersects_horizontal_line_env(ring.envelope_internal(), self.interior_point_y) {
            return;
        }

        let seq = ring.coordinates_ro();
        for i in 1..seq.len() {
            let pt_prev = seq.get_xy(i - 1);
            let pt = seq.get_xy(i);
            Self::add_edge_crossing(&pt_prev, &pt, self.interior_point_y, crossings);
        }
    }

    fn add_edge_crossing(
        p0: &CoordinateXY,
        p1: &CoordinateXY,
        scan_y: f64,
        crossings: &mut Vec<f64>,
    ) {
        if !Self::intersects_horizontal_line_seg(p0, p1, scan_y) {
            return;
        }
        if !Self::is_edge_crossing_counted(p0, p1, scan_y) {
            return;
        }
        let x_int = Self::intersection(p0, p1, scan_y);
        crossings.push(x_int);
    }

    fn find_best_midpoint(&mut self, crossings: &mut [f64]) {
        if crossings.is_empty() {
            return;
        }

        crossings.sort_by(|a, b| a.partial_cmp(b).unwrap_or(Ordering::Equal));

        let mut i = 0;
        while i + 1 < crossings.len() {
            let x1 = crossings[i];
            let x2 = crossings[i + 1];
            let width = x2 - x1;
            if width > self.interior_section_width {
                self.interior_section_width = width;
                let interior_point_x = avg(x1, x2);
                self.interior_point = CoordinateXY::new(interior_point_x, self.interior_point_y);
            }
            i += 2;
        }
    }

    #[inline]
    fn is_edge_crossing_counted(p0: &CoordinateXY, p1: &CoordinateXY, scan_y: f64) -> bool {
        // Skip horizontal lines
        if p0.y == p1.y {
            return false;
        }
        // Downward segment does not include start point
        if p0.y == scan_y && p1.y < scan_y {
            return false;
        }
        // Upward segment does not include endpoint
        if p1.y == scan_y && p0.y < scan_y {
            return false;
        }
        true
    }

    #[inline]
    fn intersection(p0: &CoordinateXY, p1: &CoordinateXY, y: f64) -> f64 {
        let x0 = p0.x;
        let x1 = p1.x;
        if x0 == x1 {
            return x0;
        }
        let seg_dx = x1 - x0;
        let seg_dy = p1.y - p0.y;
        let m = seg_dy / seg_dx;
        x0 + ((y - p0.y) / m)
    }

    #[inline]
    fn intersects_horizontal_line_env(env: &Envelope, y: f64) -> bool {
        y >= env.min_y() && y <= env.max_y()
    }

    #[inline]
    fn intersects_horizontal_line_seg(p0: &CoordinateXY, p1: &CoordinateXY, y: f64) -> bool {
        if p0.y > y && p1.y > y {
            return false;
        }
        if p0.y < y && p1.y < y {
            return false;
        }
        true
    }
}

/// Computes a point in the interior of an areal (2-dimensional) [`Geometry`]
/// using horizontal scan-line bisection (`geos::algorithm::InteriorPointArea`).
#[derive(Debug, Clone)]
pub struct InteriorPointArea {
    interior_point: Coordinate,
    max_width: f64,
}

impl InteriorPointArea {
    /// Creates a new `InteriorPointArea` finder for `g`.
    pub fn new(g: &Geometry) -> Self {
        Self::from_ref(g.as_ref())
    }

    /// Creates a new `InteriorPointArea` finder from a borrowed [`GeometryRef`].
    pub fn from_ref(g: GeometryRef<'_>) -> Self {
        let mut finder = Self {
            interior_point: Coordinate::NULL,
            max_width: -1.0,
        };
        finder.process(g);
        finder
    }

    /// Returns the computed interior point, or `None` if no non-empty polygon was present.
    #[inline]
    pub fn get_interior_point(&self) -> Option<Coordinate> {
        if self.max_width < 0.0 {
            return None;
        }
        Some(self.interior_point)
    }

    /// Returns the computed 2D interior point, or `None` if empty.
    #[inline]
    pub fn get_interior_point_xy(&self) -> Option<CoordinateXY> {
        self.get_interior_point().map(|c| c.to_xy())
    }

    fn process(&mut self, geom: GeometryRef<'_>) {
        if geom.is_empty() {
            return;
        }

        match geom {
            GeometryRef::Polygon(poly) => {
                self.process_polygon(poly);
            }
            GeometryRef::MultiPolygon(mp) => {
                for poly in mp.geometries() {
                    if !poly.is_empty() {
                        self.process_polygon(poly);
                    }
                }
            }
            GeometryRef::GeometryCollection(gc) => {
                for sub in gc.geometries() {
                    self.process(sub.as_ref());
                }
            }
            _ => {}
        }
    }

    fn process_polygon(&mut self, polygon: &Polygon) {
        let mut int_pt_poly = InteriorPointPolygon::new(polygon);
        int_pt_poly.process();
        let width = int_pt_poly.interior_section_width;
        if width > self.max_width {
            self.max_width = width;
            self.interior_point = int_pt_poly.interior_point.into();
        }
    }
}

// ============================================================================
// Top-level dispatcher matching Geometry::getInteriorPoint()
// ============================================================================

/// High-level interior point dispatcher matching GEOS `Geometry::getInteriorPoint()`.
pub struct InteriorPoint;

impl InteriorPoint {
    /// Computes an interior [`Point`] for a [`Geometry`] of any dimension, matching
    /// GEOS `Geometry::getInteriorPoint()`.
    ///
    /// Returns [`GeosError::UnsupportedOperation`] for curved geometry types, and an empty
    /// [`Point`] if `geom` is empty.
    pub fn get_interior_point(geom: &Geometry) -> GeosResult<Point> {
        if geom.has_curved_types() {
            return Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            ));
        }

        let interior_pt: Option<Coordinate> = match geom.dimension() {
            Dimension::P => {
                let finder = InteriorPointPoint::new(geom)?;
                finder.get_interior_point().map(Coordinate::from)
            }
            Dimension::L => {
                let finder = InteriorPointLine::new(geom)?;
                finder.get_interior_point()
            }
            Dimension::A | Dimension::False | Dimension::True | Dimension::DontCare => {
                let finder = InteriorPointArea::new(geom);
                finder.get_interior_point()
            }
        };

        match interior_pt {
            Some(pt) => Ok(GeometryFactory::create_point_from_internal_coord(&pt, geom)),
            None => Ok(geom
                .factory()
                .create_empty_point(geom.has_z(), geom.has_m())),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::algorithm::locate::SimplePointInAreaLocator;
    use crate::core::Location;

    #[test]
    fn interior_point_point_line_and_area() {
        let gf = GeometryFactory::new();

        // MultiPoint: centroid is (3, 0), closest point is (2, 0)
        let mp: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(0.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(2.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(7.0, 0.0)),
            ])
            .into();
        let ip_pt = InteriorPoint::get_interior_point(&mp).unwrap();
        assert_eq!(ip_pt.coordinate(), Some(CoordinateXY::new(2.0, 0.0)));

        // LineString with interior vertex: prefers interior vertex closest to centroid
        let ls: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(4.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap()
            .into();
        let ip_ls = InteriorPoint::get_interior_point(&ls).unwrap();
        assert_eq!(ip_ls.coordinate(), Some(CoordinateXY::new(4.0, 0.0)));

        // 2-point LineString has no interior vertex: picks endpoint closest to centroid
        let ls2: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap()
            .into();
        let ip_ls2 = InteriorPoint::get_interior_point(&ls2).unwrap();
        assert_eq!(ip_ls2.coordinate(), Some(CoordinateXY::new(0.0, 0.0)));

        // Polygon with centered hole: interior point must lie strictly inside polygon, not in hole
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
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(2.0, 8.0),
                CoordinateXY::new(8.0, 8.0),
                CoordinateXY::new(8.0, 2.0),
                CoordinateXY::new(2.0, 2.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();
        let ip_poly = InteriorPoint::get_interior_point(&poly).unwrap();
        let c = ip_poly.coordinate().unwrap();
        assert_eq!(
            SimplePointInAreaLocator::locate_point(&c, &poly),
            Location::Interior
        );
        // Widest horizontal band at y=5 is [0,2] or [8,10] (width 2), midpoint x=1
        assert_eq!(c, CoordinateXY::new(1.0, 5.0));

        // MultiPolygon chooses interior point from polygon with widest horizontal section
        let small = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(0.0, 2.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let wide = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(30.0, 0.0),
                CoordinateXY::new(30.0, 4.0),
                CoordinateXY::new(10.0, 4.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap();
        let mpoly: Geometry = gf.create_multi_polygon(vec![small, wide]).into();
        let ip_mp = InteriorPoint::get_interior_point(&mpoly).unwrap();
        assert_eq!(ip_mp.coordinate(), Some(CoordinateXY::new(20.0, 2.0)));

        // Empty geometries return empty Point
        let empty: Geometry = gf.create_empty_geometry_collection().into();
        assert!(InteriorPoint::get_interior_point(&empty)
            .unwrap()
            .is_empty());

        // Curved geometry rejected
        let cs: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert!(InteriorPoint::get_interior_point(&cs).is_err());
    }

    #[test]
    fn interior_point_degenerate_zero_area_polygon() {
        let gf = GeometryFactory::new();
        let degen = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 5.0),
                CoordinateXY::new(4.0, 5.0),
                CoordinateXY::new(2.0, 5.0),
                CoordinateXY::new(1.0, 5.0),
            ]))
            .unwrap();
        let geom: Geometry = degen.into();
        let ip = InteriorPoint::get_interior_point(&geom).unwrap();
        assert_eq!(ip.coordinate(), Some(CoordinateXY::new(1.0, 5.0)));
    }
}
