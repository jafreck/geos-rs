//! Point-pair distance container and point-to-geometry Euclidean distance
//! (`geos::algorithm::distance::PointPairDistance` and `DistanceToPoint`) matching GEOS 3.15.1
//! (`include/geos/algorithm/distance/PointPairDistance.h`,
//! `include/geos/algorithm/distance/DistanceToPoint.h`,
//! `src/algorithm/distance/DistanceToPoint.cpp`).

use crate::core::{Coord, CoordinateXY, LineSegment};
use crate::geom::{Geometry, GeometryRef, LineString, Polygon};

/// Contains a pair of 2D points and the squared distance between them.
///
/// Provides methods to update with a new point pair with either maximum or minimum distance
/// (`geos::algorithm::distance::PointPairDistance`).
#[derive(Debug, Clone, Copy)]
pub struct PointPairDistance {
    pt: [CoordinateXY; 2],
    distance_squared: f64,
    is_null: bool,
}

impl Default for PointPairDistance {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl PointPairDistance {
    /// Creates an uninitialized (null) `PointPairDistance`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            pt: [CoordinateXY::new(0.0, 0.0), CoordinateXY::new(0.0, 0.0)],
            distance_squared: f64::NAN,
            is_null: true,
        }
    }

    /// Resets this distance pair to the null (uninitialized) state (`PointPairDistance::initialize()`).
    #[inline]
    pub fn initialize(&mut self) {
        self.is_null = true;
    }

    /// Initializes the pair with `(p0, p1)` and computes their squared distance.
    #[inline]
    pub fn initialize_pair(&mut self, p0: CoordinateXY, p1: CoordinateXY) {
        let dist_sq = p0.distance_squared(&p1);
        self.initialize_with_distance_squared(p0, p1, dist_sq);
    }

    /// Initializes the pair with `(p0, p1)` and a precomputed `dist_squared`,
    /// avoiding redundant distance computation.
    #[inline]
    pub fn initialize_with_distance_squared(
        &mut self,
        p0: CoordinateXY,
        p1: CoordinateXY,
        dist_squared: f64,
    ) {
        self.pt[0] = p0;
        self.pt[1] = p1;
        self.distance_squared = dist_squared;
        self.is_null = false;
    }

    /// Returns the Euclidean distance between the recorded points (`NaN` if never initialized).
    #[inline]
    pub fn distance(&self) -> f64 {
        self.distance_squared.sqrt()
    }

    /// Returns the squared Euclidean distance between the recorded points.
    #[inline]
    pub const fn distance_squared(&self) -> f64 {
        self.distance_squared
    }

    /// Returns the pair of coordinates `[p0, p1]`.
    #[inline]
    pub const fn coordinates(&self) -> &[CoordinateXY; 2] {
        &self.pt
    }

    /// Returns coordinate `i` (`0` or `1`).
    ///
    /// # Panics
    /// Panics if `i >= 2`.
    #[inline]
    pub const fn coordinate(&self, i: usize) -> &CoordinateXY {
        &self.pt[i]
    }

    /// Returns `true` if this pair is currently uninitialized/null (`PointPairDistance::getIsNull`).
    #[inline]
    pub const fn is_null(&self) -> bool {
        self.is_null
    }

    /// Updates this pair to `other` if `other` has a strictly larger distance (or if `self` is null).
    #[inline]
    pub fn set_maximum_pair(&mut self, other: &PointPairDistance) {
        if other.is_null {
            return;
        }
        self.set_maximum(other.pt[0], other.pt[1]);
    }

    /// Updates this pair to `(p0, p1)` if their distance is strictly greater than the current
    /// distance (or if `self` is null).
    #[inline]
    pub fn set_maximum(&mut self, p0: CoordinateXY, p1: CoordinateXY) {
        if self.is_null {
            self.initialize_pair(p0, p1);
            return;
        }
        let dist_sq = p0.distance_squared(&p1);
        if dist_sq > self.distance_squared {
            self.initialize_with_distance_squared(p0, p1, dist_sq);
        }
    }

    /// Updates this pair to `other` if `other` has a strictly smaller distance (or if `self` is null).
    #[inline]
    pub fn set_minimum_pair(&mut self, other: &PointPairDistance) {
        if other.is_null {
            return;
        }
        self.set_minimum(other.pt[0], other.pt[1]);
    }

    /// Updates this pair to `(p0, p1)` if their distance is strictly less than the current
    /// distance (or if `self` is null).
    #[inline]
    pub fn set_minimum(&mut self, p0: CoordinateXY, p1: CoordinateXY) {
        if self.is_null {
            self.initialize_pair(p0, p1);
            return;
        }
        let dist_sq = p0.distance_squared(&p1);
        if dist_sq < self.distance_squared {
            self.initialize_with_distance_squared(p0, p1, dist_sq);
        }
    }
}

/// Computes the Euclidean (L2) distance from a point to a [`Geometry`], recording
/// the two closest points in a [`PointPairDistance`]
/// (`geos::algorithm::distance::DistanceToPoint`).
///
/// Note: For polygons, computes distance to the polygon boundary (rings), matching GEOS
/// `DistanceToPoint` used by `DiscreteHausdorffDistance`.
pub struct DistanceToPoint;

impl DistanceToPoint {
    /// Computes the distance from `pt` to `geom`, updating `pt_dist` with the minimum.
    #[inline]
    pub fn compute_distance(geom: &Geometry, pt: &impl Coord, pt_dist: &mut PointPairDistance) {
        Self::compute_distance_ref(geom.as_ref(), pt, pt_dist);
    }

    /// Computes the distance from `pt` to a borrowed [`GeometryRef`], updating `pt_dist`.
    pub fn compute_distance_ref(
        geom: GeometryRef<'_>,
        pt: &impl Coord,
        pt_dist: &mut PointPairDistance,
    ) {
        if geom.is_empty() {
            pt_dist.initialize();
            return;
        }
        Self::compute_distance_non_empty(geom, &pt.to_xy(), pt_dist);
    }

    fn compute_distance_non_empty(
        geom: GeometryRef<'_>,
        pt: &CoordinateXY,
        pt_dist: &mut PointPairDistance,
    ) {
        if geom.is_empty() {
            return;
        }
        match geom {
            GeometryRef::LineString(ls) => Self::compute_distance_line_string(ls, pt, pt_dist),
            GeometryRef::LinearRing(lr) => {
                Self::compute_distance_line_string(lr.as_line_string(), pt, pt_dist);
            }
            GeometryRef::Polygon(poly) => Self::compute_distance_polygon(poly, pt, pt_dist),
            GeometryRef::MultiPoint(mp) => {
                for p in mp.geometries() {
                    if let Some(c) = p.coordinate() {
                        pt_dist.set_minimum(c, *pt);
                    }
                }
            }
            GeometryRef::MultiLineString(mls) => {
                for ls in mls.geometries() {
                    if !ls.is_empty() {
                        Self::compute_distance_line_string(ls, pt, pt_dist);
                    }
                }
            }
            GeometryRef::MultiPolygon(mp) => {
                for poly in mp.geometries() {
                    if !poly.is_empty() {
                        Self::compute_distance_polygon(poly, pt, pt_dist);
                    }
                }
            }
            GeometryRef::GeometryCollection(gc) => {
                for sub in gc.geometries() {
                    Self::compute_distance_non_empty(sub.as_ref(), pt, pt_dist);
                }
            }
            GeometryRef::MultiCurve(mc) => {
                for c in mc.geometries() {
                    Self::compute_distance_non_empty(c.as_ref().as_geometry_ref(), pt, pt_dist);
                }
            }
            GeometryRef::MultiSurface(ms) => {
                for s in ms.geometries() {
                    Self::compute_distance_non_empty(s.as_ref().as_geometry_ref(), pt, pt_dist);
                }
            }
            GeometryRef::Point(p) => {
                if let Some(c) = p.coordinate() {
                    pt_dist.set_minimum(c, *pt);
                }
            }
            other => {
                if let Some(c) = other.coordinate() {
                    pt_dist.set_minimum(c, *pt);
                }
            }
        }
    }

    /// Computes the distance from `pt` to a [`LineString`], updating `pt_dist`.
    pub fn compute_distance_line_string(
        line: &LineString,
        pt: &impl Coord,
        pt_dist: &mut PointPairDistance,
    ) {
        let coords = line.coordinates_ro();
        let npts = coords.len();
        if npts == 0 {
            return;
        }
        let pt_xy = pt.to_xy();
        if npts == 1 {
            pt_dist.set_minimum(coords.get_xy(0), pt_xy);
            return;
        }

        // Mirror GEOS's alternating segment endpoints so tie-breaking on equidistant
        // endpoints matches C++ DistanceToPoint::computeDistance bit-for-bit.
        let stride = coords.stride();
        let mut chunks = coords.as_slice().chunks_exact(stride);
        let first = chunks.next().unwrap();
        let mut seg_pts = [
            CoordinateXY::new(first[0], first[1]),
            CoordinateXY::new(0.0, 0.0),
        ];
        let mut slot = 1usize;
        let px = pt_xy.x;
        let py = pt_xy.y;
        for c in chunks {
            seg_pts[slot] = CoordinateXY::new(c[0], c[1]);
            slot ^= 1;

            if !pt_dist.is_null {
                let a = seg_pts[0];
                let b = seg_pts[1];
                let min_x = a.x.min(b.x);
                let max_x = a.x.max(b.x);
                let min_y = a.y.min(b.y);
                let max_y = a.y.max(b.y);
                let dx = 0.0_f64.max((min_x - px).max(px - max_x));
                let dy = 0.0_f64.max((min_y - py).max(py - max_y));
                if dx * dx + dy * dy >= pt_dist.distance_squared {
                    continue;
                }
            }

            let closest = LineSegment::closest_point_of(&seg_pts[0], &seg_pts[1], &pt_xy);
            pt_dist.set_minimum(closest, pt_xy);
        }
    }

    /// Computes the distance from `pt` to a [`LineSegment`], updating `pt_dist`.
    #[inline]
    pub fn compute_distance_segment(
        segment: &LineSegment,
        pt: &impl Coord,
        pt_dist: &mut PointPairDistance,
    ) {
        let pt_xy = pt.to_xy();
        let closest = segment.closest_point(&pt_xy);
        pt_dist.set_minimum(closest, pt_xy);
    }

    /// Computes the distance from `pt` to the rings of a [`Polygon`], updating `pt_dist`.
    pub fn compute_distance_polygon(
        poly: &Polygon,
        pt: &impl Coord,
        pt_dist: &mut PointPairDistance,
    ) {
        Self::compute_distance_line_string(poly.exterior_ring().as_line_string(), pt, pt_dist);
        for hole in poly.interior_rings() {
            Self::compute_distance_line_string(hole.as_line_string(), pt, pt_dist);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateSequence;
    use crate::geom::GeometryFactory;

    #[test]
    fn point_pair_distance_min_max_semantics() {
        let mut ppd = PointPairDistance::new();
        assert!(ppd.is_null());
        assert!(ppd.distance().is_nan());

        let a = CoordinateXY::new(0.0, 0.0);
        let b = CoordinateXY::new(3.0, 4.0);
        let c = CoordinateXY::new(6.0, 8.0);
        let d = CoordinateXY::new(1.0, 0.0);

        ppd.set_minimum(a, b);
        assert!(!ppd.is_null());
        assert!((ppd.distance() - 5.0).abs() < 1e-12);
        assert_eq!(*ppd.coordinate(0), a);
        assert_eq!(*ppd.coordinate(1), b);

        ppd.set_minimum(a, c);
        assert!((ppd.distance() - 5.0).abs() < 1e-12);

        ppd.set_minimum(a, d);
        assert!((ppd.distance() - 1.0).abs() < 1e-12);

        ppd.set_maximum(a, c);
        assert!((ppd.distance() - 10.0).abs() < 1e-12);
        assert_eq!(*ppd.coordinates(), [a, c]);

        ppd.initialize();
        assert!(ppd.is_null());
    }

    #[test]
    fn distance_to_point_across_geometry_types() {
        let gf = GeometryFactory::new();

        // Point
        let pt_geom: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        let mut ppd = PointPairDistance::new();
        DistanceToPoint::compute_distance(&pt_geom, &CoordinateXY::new(4.0, 6.0), &mut ppd);
        assert!((ppd.distance() - 5.0).abs() < 1e-12);
        assert_eq!(ppd.coordinates()[0], CoordinateXY::new(1.0, 2.0));
        assert_eq!(ppd.coordinates()[1], CoordinateXY::new(4.0, 6.0));

        // LineString
        let ls: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap()
            .into();
        ppd.initialize();
        DistanceToPoint::compute_distance(&ls, &CoordinateXY::new(5.0, 3.0), &mut ppd);
        assert!((ppd.distance() - 3.0).abs() < 1e-12);
        assert_eq!(ppd.coordinates()[0], CoordinateXY::new(5.0, 0.0));

        // Polygon (distance to boundary rings, including hole)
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
                CoordinateXY::new(4.0, 4.0),
                CoordinateXY::new(6.0, 4.0),
                CoordinateXY::new(6.0, 6.0),
                CoordinateXY::new(4.0, 6.0),
                CoordinateXY::new(4.0, 4.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();
        ppd.initialize();
        DistanceToPoint::compute_distance(&poly, &CoordinateXY::new(5.0, 5.0), &mut ppd);
        assert!((ppd.distance() - 1.0).abs() < 1e-12);

        // Empty geometry leaves ppd null
        let empty: Geometry = gf.create_empty_point(false, false).into();
        DistanceToPoint::compute_distance(&empty, &CoordinateXY::new(5.0, 5.0), &mut ppd);
        assert!(ppd.is_null());
    }
}
