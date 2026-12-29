//! Convex hull construction via Graham Scan with octolateral reduction heuristic
//! (`geos::algorithm::ConvexHull`) matching GEOS 3.15.1
//! (`include/geos/algorithm/ConvexHull.h` and `src/algorithm/ConvexHull.cpp`).

use std::cmp::Ordering;
use std::collections::BTreeMap;

use crate::core::{
    CoordKey2D, Coordinate, CoordinateArrayFilter, CoordinateFilter, CoordinateLessThan,
    CoordinateSequence, GeosError, GeosResult, Orientation, UniqueCoordinateArrayFilter,
};
use crate::geom::{Geometry, GeometryFactory};

use crate::algorithm::point_location::PointLocation;

/// Computes the convex hull of a [`Geometry`] using Graham Scan
/// (`geos::algorithm::ConvexHull`).
///
/// The returned geometry contains the minimal number of points needed to represent the convex
/// hull (no more than two consecutive collinear points), with polygonal shells oriented clockwise:
/// - 0 unique points -> empty `GeometryCollection`
/// - 1 unique point -> `Point`
/// - 2 unique (or all collinear) points -> 2-vertex `LineString`
/// - 3+ non-collinear points -> `Polygon` (CW exterior ring)
#[derive(Debug)]
pub struct ConvexHull<'a> {
    input_geom: &'a Geometry,
    geom_factory: GeometryFactory,
}

impl<'a> ConvexHull<'a> {
    const TUNING_REDUCE_SIZE: usize = 50;

    /// Creates a new `ConvexHull` computer for `new_geometry`.
    ///
    /// Returns [`GeosError::UnsupportedOperation`] if `new_geometry` contains curved types,
    /// matching GEOS `util::ensureNoCurvedTypes(inputGeom)`.
    pub fn new(new_geometry: &'a Geometry) -> GeosResult<Self> {
        if new_geometry.has_curved_types() {
            return Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            ));
        }
        Ok(Self {
            input_geom: new_geometry,
            geom_factory: new_geometry.factory(),
        })
    }

    /// Convenience static wrapper computing the convex hull of `geom`.
    pub fn compute(geom: &'a Geometry) -> GeosResult<Geometry> {
        Self::new(geom)?.get_convex_hull()
    }

    /// Computes and returns the convex hull [`Geometry`] of the input.
    pub fn get_convex_hull(&self) -> GeosResult<Geometry> {
        if let Some(few_pts) = self.create_few_points_result()? {
            return Ok(few_pts);
        }

        let mut filter = CoordinateArrayFilter::new();
        self.input_geom.apply_ro(&mut filter);
        let mut input_pts = filter.into_coords();

        // Use octolateral reduction heuristic if the input is large
        if input_pts.len() > Self::TUNING_REDUCE_SIZE {
            Self::reduce(&mut input_pts);
        } else {
            let (unique_pts, _) = self.extract_unique(None);
            input_pts = unique_pts;
        }

        // Sort points radially for Graham scan
        Self::pre_sort(&mut input_pts);

        // Compute hull with Graham scan
        let chs = Self::graham_scan(&input_pts);

        self.line_or_polygon(&chs)
    }

    // ------------------------------------------------------------------------
    // Internal algorithm helpers
    // ------------------------------------------------------------------------

    fn to_coordinate_sequence(cv: &[Coordinate]) -> CoordinateSequence {
        CoordinateSequence::from_xyz(cv)
    }

    fn compute_inner_octolateral_pts(src: &[Coordinate]) -> [Coordinate; 8] {
        let mut pts = [src[0]; 8];
        for &c in &src[1..] {
            if c.x < pts[0].x {
                pts[0] = c;
            }
            if c.x - c.y < pts[1].x - pts[1].y {
                pts[1] = c;
            }
            if c.y > pts[2].y {
                pts[2] = c;
            }
            if c.x + c.y > pts[3].x + pts[3].y {
                pts[3] = c;
            }
            if c.x > pts[4].x {
                pts[4] = c;
            }
            if c.x - c.y > pts[5].x - pts[5].y {
                pts[5] = c;
            }
            if c.y < pts[6].y {
                pts[6] = c;
            }
            if c.x + c.y < pts[7].x + pts[7].y {
                pts[7] = c;
            }
        }
        pts
    }

    fn compute_inner_octolateral_ring(src: &[Coordinate]) -> Option<Vec<Coordinate>> {
        let oct = Self::compute_inner_octolateral_pts(src);
        let mut dest = oct.to_vec();
        dest.dedup_by(|a, b| a.equals_2d(b));

        // Points must all lie in a line (fewer than 3 unique corners)
        if dest.len() < 3 {
            return None;
        }

        // Close ring
        dest.push(dest[0]);
        Some(dest)
    }

    fn reduce(pts: &mut Vec<Coordinate>) {
        let Some(poly_pts) = Self::compute_inner_octolateral_ring(pts) else {
            return;
        };

        // Add points defining the inner octolateral polygon (ordered & deduplicated in 2D)
        let mut reduced_set: BTreeMap<CoordKey2D, Coordinate> = BTreeMap::new();
        for &c in &poly_pts {
            reduced_set.entry(CoordKey2D::from_coord(&c)).or_insert(c);
        }

        // Add all unique points not inside the inner octolateral ring
        for &c in pts.iter() {
            if !PointLocation::is_in_ring_coords(&c, &poly_pts) {
                reduced_set.entry(CoordKey2D::from_coord(&c)).or_insert(c);
            }
        }

        *pts = reduced_set.into_values().collect();

        if pts.len() < 3 {
            Self::pad_array_3(pts);
        }
    }

    fn pad_array_3(pts: &mut Vec<Coordinate>) {
        if pts.is_empty() {
            return;
        }
        let first = pts[0];
        while pts.len() < 3 {
            pts.push(first);
        }
    }

    fn pre_sort(pts: &mut [Coordinate]) {
        if pts.len() <= 1 {
            return;
        }
        // Find lowest point (minimum y, tie-break by minimum x) and swap into pts[0]
        for i in 1..pts.len() {
            let p0 = pts[0];
            let pi = pts[i];
            if (pi.y < p0.y) || (pi.y == p0.y && pi.x < p0.x) {
                pts.swap(0, i);
            }
        }

        let origin = pts[0];
        pts[1..].sort_by(|p, q| Self::polar_compare(&origin, p, q));
    }

    fn polar_compare(o: &Coordinate, p: &Coordinate, q: &Coordinate) -> Ordering {
        if p.equals_2d(q) {
            return Ordering::Equal;
        }

        // Normalize argument order before Orientation::index to guarantee antisymmetry
        // even when inputs span many orders of magnitude (matching GEOS RadiallyLessThen).
        let swap = CoordinateLessThan::less_than(p, q);
        let orient = if swap {
            Orientation::index(o, q, p)
        } else {
            Orientation::index(o, p, q)
        };

        if orient == Orientation::COUNTERCLOCKWISE {
            return if swap {
                Ordering::Less
            } else {
                Ordering::Greater
            };
        }
        if orient == Orientation::CLOCKWISE {
            return if swap {
                Ordering::Greater
            } else {
                Ordering::Less
            };
        }

        // Collinear: compare distance from origin via Y, then X
        if p.y > q.y {
            return Ordering::Greater;
        }
        if p.y < q.y {
            return Ordering::Less;
        }
        if p.x > q.x {
            return Ordering::Greater;
        }
        if p.x < q.x {
            return Ordering::Less;
        }
        Ordering::Equal
    }

    fn graham_scan(c: &[Coordinate]) -> Vec<Coordinate> {
        let mut ps = Vec::with_capacity(c.len() + 1);
        ps.push(c[0]);
        ps.push(c[1]);
        ps.push(c[2]);

        for &ci in &c[3..] {
            let mut p = ps.pop().expect("stack non-empty");
            while let Some(&top) = ps.last() {
                if Orientation::index(&top, &p, &ci) > 0 {
                    p = ps.pop().expect("stack non-empty");
                } else {
                    break;
                }
            }
            ps.push(p);
            ps.push(ci);
        }
        ps.push(c[0]);
        ps
    }

    fn is_between(c1: &Coordinate, c2: &Coordinate, c3: &Coordinate) -> bool {
        if Orientation::index(c1, c2, c3) != 0 {
            return false;
        }
        if c1.x != c3.x {
            if c1.x <= c2.x && c2.x <= c3.x {
                return true;
            }
            if c3.x <= c2.x && c2.x <= c1.x {
                return true;
            }
        }
        if c1.y != c3.y {
            if c1.y <= c2.y && c2.y <= c3.y {
                return true;
            }
            if c3.y <= c2.y && c2.y <= c1.y {
                return true;
            }
        }
        false
    }

    fn line_or_polygon(&self, input: &[Coordinate]) -> GeosResult<Geometry> {
        let mut cleaned = Self::clean_ring(input);

        if cleaned.len() == 3 {
            cleaned.truncate(2);
            let cl1 = Self::to_coordinate_sequence(&cleaned);
            return Ok(self.geom_factory.create_line_string(cl1)?.into());
        }
        let cl2 = Self::to_coordinate_sequence(&cleaned);
        let linear_ring = self.geom_factory.create_linear_ring(cl2)?;
        Ok(self.geom_factory.create_polygon_shell(linear_ring)?.into())
    }

    fn clean_ring(original: &[Coordinate]) -> Vec<Coordinate> {
        let npts = original.len();
        let last = original[npts - 1];
        debug_assert!(original[0].equals_2d(&last));

        let mut cleaned = Vec::with_capacity(npts);
        let mut prev: Option<Coordinate> = None;

        for i in 0..(npts - 1) {
            let curr = original[i];
            let next = original[i + 1];

            // Skip consecutive equal coordinates
            if curr.equals_2d(&next) {
                continue;
            }
            if let Some(ref p) = prev {
                if Self::is_between(p, &curr, &next) {
                    continue;
                }
            }
            cleaned.push(curr);
            prev = Some(curr);
        }

        cleaned.push(last);
        cleaned
    }

    fn extract_unique(&self, max_pts: Option<usize>) -> (Vec<Coordinate>, bool) {
        let mut filter = match max_pts {
            Some(max) => UniqueCoordinateArrayFilter::with_max_unique(max),
            None => UniqueCoordinateArrayFilter::new(),
        };
        self.input_geom.apply_ro(&mut filter);
        let stopped = filter.is_done();
        (filter.into_coords(), stopped)
    }

    fn create_few_points_result(&self) -> GeosResult<Option<Geometry>> {
        let (unique_pts, has_more) = self.extract_unique(Some(2));
        if has_more {
            return Ok(None);
        }

        match unique_pts.len() {
            0 => Ok(Some(
                self.geom_factory.create_empty_geometry_collection().into(),
            )),
            1 => Ok(Some(
                self.geom_factory.create_point_xyz(unique_pts[0]).into(),
            )),
            _ => {
                let cs = Self::to_coordinate_sequence(&unique_pts);
                Ok(Some(self.geom_factory.create_line_string(cs)?.into()))
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;
    use crate::geom::GeometryTypeId;

    #[test]
    fn convex_hull_empty_point_line_collinear_and_polygon() {
        let gf = GeometryFactory::new();

        // Empty -> GeometryCollection EMPTY
        let empty: Geometry = gf.create_empty_point(false, false).into();
        let hull_empty = ConvexHull::compute(&empty).unwrap();
        assert_eq!(
            hull_empty.geometry_type_id(),
            GeometryTypeId::GeometryCollection
        );
        assert!(hull_empty.is_empty());

        // Single unique point -> Point
        let dup_pts: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(3.0, 4.0)),
                gf.create_point_xy(CoordinateXY::new(3.0, 4.0)),
            ])
            .into();
        let hull_pt = ConvexHull::compute(&dup_pts).unwrap();
        assert_eq!(hull_pt.geometry_type_id(), GeometryTypeId::Point);
        assert_eq!(hull_pt.coordinate(), Some(CoordinateXY::new(3.0, 4.0)));

        // Collinear > 2 points -> 2-point LineString
        let collinear: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(5.0, 5.0),
                CoordinateXY::new(1.0, 1.0),
            ]))
            .unwrap()
            .into();
        let hull_line = ConvexHull::compute(&collinear).unwrap();
        assert_eq!(hull_line.geometry_type_id(), GeometryTypeId::LineString);
        let ls = hull_line.as_line_string().unwrap();
        assert_eq!(ls.num_points(), 2);
        assert_eq!(ls.start_coordinate(), Some(CoordinateXY::new(0.0, 0.0)));
        assert_eq!(ls.end_coordinate(), Some(CoordinateXY::new(5.0, 5.0)));

        // Concave L-shape -> 5-vertex square CW Polygon
        let l_shape: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(0.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(10.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(10.0, 10.0)),
                gf.create_point_xy(CoordinateXY::new(0.0, 10.0)),
                gf.create_point_xy(CoordinateXY::new(5.0, 5.0)),
                gf.create_point_xy(CoordinateXY::new(5.0, 0.0)),
            ])
            .into();
        let hull_poly = ConvexHull::compute(&l_shape).unwrap();
        assert_eq!(hull_poly.geometry_type_id(), GeometryTypeId::Polygon);
        let poly = hull_poly.as_polygon().unwrap();
        assert_eq!(poly.exterior_ring().num_points(), 5);
        assert!(!Orientation::is_ccw(poly.exterior_ring().coordinates_ro()));
        assert!((poly.area() - 100.0).abs() < 1e-12);
    }

    #[test]
    fn convex_hull_large_point_cloud_uses_octolateral_reduction() {
        let gf = GeometryFactory::new();
        // 200 points on and inside the square [0, 100] x [0, 100]
        let mut pts = Vec::with_capacity(200);
        pts.push(gf.create_point_xy(CoordinateXY::new(0.0, 0.0)));
        pts.push(gf.create_point_xy(CoordinateXY::new(100.0, 0.0)));
        pts.push(gf.create_point_xy(CoordinateXY::new(100.0, 100.0)));
        pts.push(gf.create_point_xy(CoordinateXY::new(0.0, 100.0)));

        let mut seed: u64 = 0x9e37_79b9_7f4a_7c15;
        for _ in 0..196 {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            let x = ((seed >> 33) % 10_000) as f64 * 0.01;
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            let y = ((seed >> 33) % 10_000) as f64 * 0.01;
            pts.push(gf.create_point_xy(CoordinateXY::new(x, y)));
        }
        let mp: Geometry = gf.create_multi_point(pts).into();
        let hull = ConvexHull::compute(&mp).unwrap();
        let poly = hull.as_polygon().unwrap();
        assert_eq!(poly.exterior_ring().num_points(), 5);
        assert!((poly.area() - 10_000.0).abs() < 1e-9);
        assert!(!Orientation::is_ccw(poly.exterior_ring().coordinates_ro()));

        // >50 collinear points with duplicates (octolateral ring fails -> falls through to Graham scan)
        let mut col_pts = Vec::with_capacity(80);
        for i in 0..80 {
            let v = (i % 25) as f64;
            col_pts.push(gf.create_point_xy(CoordinateXY::new(v, 2.0 * v + 1.0)));
        }
        let col_mp: Geometry = gf.create_multi_point(col_pts).into();
        let col_hull = ConvexHull::compute(&col_mp).unwrap();
        assert_eq!(col_hull.geometry_type_id(), GeometryTypeId::LineString);
        let col_ls = col_hull.as_line_string().unwrap();
        assert_eq!(col_ls.num_points(), 2);
        assert_eq!(col_ls.start_coordinate(), Some(CoordinateXY::new(0.0, 1.0)));
        assert_eq!(col_ls.end_coordinate(), Some(CoordinateXY::new(24.0, 49.0)));
    }

    #[test]
    fn convex_hull_rejects_curved_types() {
        let gf = GeometryFactory::new();
        let cs: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert!(ConvexHull::compute(&cs).is_err());
    }
}
