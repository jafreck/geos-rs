//! Topology-preserving simplified polygonal hulls
//! (`geos::simplify::PolygonHullSimplifier`) matching GEOS 3.15.1
//! (`include/geos/simplify/PolygonHullSimplifier.h`,
//! `src/simplify/PolygonHullSimplifier.cpp`).

use crate::algorithm::Area;
use crate::core::util::clamp;
use crate::core::{GeosError, GeosResult};
use crate::geom::{Geometry, GeometryFactory, LinearRing, MultiPolygon, Polygon};

use crate::simplify::ring_hull::{RingHull, RingHullIndex};

/// Computes topology-preserving simplified outer or inner hulls of polygonal geometries
/// (`geos::simplify::PolygonHullSimplifier`).
///
/// Outer hulls contain the input geometry and have area `>=` the input; inner hulls are
/// contained by the input geometry and have area `<=` the input. Both preserve topology
/// (no self-intersections or overlaps across holes or `MultiPolygon` components) and retain
/// a subset of the original vertices.
#[derive(Debug, Clone)]
pub struct PolygonHullSimplifier<'a> {
    input_geom: &'a Geometry,
    geom_factory: GeometryFactory,
    is_outer: bool,
    vertex_num_fraction: f64,
    area_delta_ratio: f64,
}

impl<'a> PolygonHullSimplifier<'a> {
    /// Creates a new `PolygonHullSimplifier` for a polygonal geometry.
    ///
    /// Returns [`GeosError::IllegalArgument`] if `geom` is not polygonal.
    pub fn new(geom: &'a Geometry, is_outer: bool) -> GeosResult<Self> {
        if !geom.is_polygonal() {
            return Err(GeosError::illegal_argument(
                "Input geometry must be polygonal",
            ));
        }
        Ok(Self {
            input_geom: geom,
            geom_factory: geom.factory(),
            is_outer,
            vertex_num_fraction: -1.0,
            area_delta_ratio: -1.0,
        })
    }

    /// Computes a simplified polygonal hull controlled by `vertex_num_fraction`
    /// (`PolygonHullSimplifier::hull`).
    ///
    /// Takes `vertex_num_fraction.abs()` clamped to `[0.0, 1.0]`. A value of `1.0` returns
    /// the original geometry; `0.0` computes the maximally simplified outer (convex) or
    /// inner hull.
    pub fn hull(geom: &Geometry, is_outer: bool, vertex_num_fraction: f64) -> GeosResult<Geometry> {
        let mut simplifier = PolygonHullSimplifier::new(geom, is_outer)?;
        simplifier.set_vertex_num_fraction(vertex_num_fraction.abs());
        simplifier.get_result()
    }

    /// Computes a simplified polygonal hull controlled by `area_delta_ratio`
    /// (`PolygonHullSimplifier::hullByAreaDelta`).
    ///
    /// Takes `area_delta_ratio.abs()`. A value of `0.0` returns the original geometry;
    /// larger values allow greater area change relative to the input rings.
    pub fn hull_by_area_delta(
        geom: &Geometry,
        is_outer: bool,
        area_delta_ratio: f64,
    ) -> GeosResult<Geometry> {
        let mut simplifier = PolygonHullSimplifier::new(geom, is_outer)?;
        simplifier.set_area_delta_ratio(area_delta_ratio.abs());
        simplifier.get_result()
    }

    /// Sets the target fraction of input vertices retained in the result, clamped to `[0.0, 1.0]`
    /// (`PolygonHullSimplifier::setVertexNumFraction`).
    #[inline]
    pub fn set_vertex_num_fraction(&mut self, vertex_num_fraction: f64) {
        self.vertex_num_fraction = clamp(vertex_num_fraction, 0.0, 1.0);
    }

    /// Sets the target maximum ratio of area change to input area
    /// (`PolygonHullSimplifier::setAreaDeltaRatio`).
    #[inline]
    pub fn set_area_delta_ratio(&mut self, area_delta_ratio: f64) {
        self.area_delta_ratio = area_delta_ratio;
    }

    /// Computes and returns the simplified polygonal hull geometry
    /// (`PolygonHullSimplifier::getResult`).
    pub fn get_result(&self) -> GeosResult<Geometry> {
        // Handle trivial parameter values
        if self.vertex_num_fraction == 1.0 || self.area_delta_ratio == 0.0 {
            return Ok(self.input_geom.clone());
        }

        match self.input_geom {
            Geometry::MultiPolygon(multi_poly) => {
                // Only outer hulls where there is more than one polygon can potentially overlap.
                let is_overlap_possible = self.is_outer && multi_poly.num_geometries() > 1;
                if is_overlap_possible {
                    self.compute_multi_polygon_all(multi_poly)
                } else {
                    self.compute_multi_polygon_each(multi_poly)
                }
            }
            Geometry::Polygon(poly) => Ok(Geometry::Polygon(self.compute_polygon(poly)?)),
            _ => Err(GeosError::illegal_argument(
                "Input geometry must be polygonal",
            )),
        }
    }

    fn compute_multi_polygon_all(&self, multi_poly: &MultiPolygon) -> GeosResult<Geometry> {
        let mut hull_index = RingHullIndex::new();
        let mut ring_store = Vec::new();
        let n_poly = multi_poly.num_geometries();
        let mut poly_hulls = Vec::with_capacity(n_poly);

        // Prepare all element polygon ring hulls and populate the shared spatial index
        for poly in multi_poly.geometries() {
            let ring_hulls = self.init_polygon(poly, &mut ring_store, &mut hull_index);
            poly_hulls.push(ring_hulls);
        }

        // Compute hull polygons in input order
        let mut polys = Vec::with_capacity(n_poly);
        for (poly, ring_hulls) in multi_poly.geometries().iter().zip(&poly_hulls) {
            let poly_hull = self.polygon_hull(poly, ring_hulls, &mut ring_store, &hull_index)?;
            polys.push(poly_hull);
        }
        Ok(Geometry::MultiPolygon(
            self.geom_factory.create_multi_polygon(polys),
        ))
    }

    fn compute_multi_polygon_each(&self, multi_poly: &MultiPolygon) -> GeosResult<Geometry> {
        let mut polys = Vec::with_capacity(multi_poly.num_geometries());
        for poly in multi_poly.geometries() {
            polys.push(self.compute_polygon(poly)?);
        }
        Ok(Geometry::MultiPolygon(
            self.geom_factory.create_multi_polygon(polys),
        ))
    }

    fn compute_polygon(&self, poly: &Polygon) -> GeosResult<Polygon> {
        let mut hull_index = RingHullIndex::new();
        // For a single polygon, overlaps are only possible for inner hulls when holes are present.
        let is_overlap_possible = !self.is_outer && poly.num_interior_rings() > 0;
        hull_index.set_enabled(is_overlap_possible);

        let mut ring_store = Vec::new();
        let in_hulls = self.init_polygon(poly, &mut ring_store, &mut hull_index);
        self.polygon_hull(poly, &in_hulls, &mut ring_store, &hull_index)
    }

    fn init_polygon(
        &self,
        poly: &Polygon,
        ring_store: &mut Vec<RingHull>,
        hull_index: &mut RingHullIndex,
    ) -> Vec<usize> {
        if poly.is_empty() {
            return Vec::new();
        }

        let area_total = if self.area_delta_ratio >= 0.0 {
            Self::ring_area(poly)
        } else {
            0.0
        };

        let mut hulls = Vec::with_capacity(1 + poly.num_interior_rings());
        hulls.push(self.create_ring_hull(
            poly.exterior_ring(),
            self.is_outer,
            area_total,
            ring_store,
            hull_index,
        ));
        for hole in poly.interior_rings() {
            hulls.push(self.create_ring_hull(
                hole,
                !self.is_outer,
                area_total,
                ring_store,
                hull_index,
            ));
        }
        hulls
    }

    fn ring_area(poly: &Polygon) -> f64 {
        let mut area = Area::of_ring(poly.exterior_ring().coordinates_ro());
        for hole in poly.interior_rings() {
            area += Area::of_ring(hole.coordinates_ro());
        }
        area
    }

    fn create_ring_hull(
        &self,
        ring: &LinearRing,
        is_outer: bool,
        area_total: f64,
        ring_store: &mut Vec<RingHull>,
        hull_index: &mut RingHullIndex,
    ) -> usize {
        let mut ring_hull = RingHull::new(ring, is_outer);
        let d_num_points = ring.num_points() as f64;
        if self.vertex_num_fraction >= 0.0 {
            let target_vertex_count = if ring.num_points() == 0 {
                0
            } else {
                (self.vertex_num_fraction * (d_num_points - 1.0)).ceil() as usize
            };
            ring_hull.set_min_vertex_num(target_vertex_count);
        } else if self.area_delta_ratio >= 0.0 {
            let linear_ring_area = Area::of_ring(ring.coordinates_ro());
            let linear_ring_weight = linear_ring_area / area_total;
            let max_area_delta = linear_ring_weight * self.area_delta_ratio * linear_ring_area;
            ring_hull.set_max_area_delta(max_area_delta);
        }

        let hull_id = ring_store.len();
        if hull_index.is_enabled() {
            hull_index.add_hull(hull_id, &ring_hull);
        }
        ring_store.push(ring_hull);
        hull_id
    }

    fn polygon_hull(
        &self,
        poly: &Polygon,
        ring_hulls: &[usize],
        ring_store: &mut [RingHull],
        hull_index: &RingHullIndex,
    ) -> GeosResult<Polygon> {
        if poly.is_empty() {
            return Ok(poly.clone());
        }

        let shell_hull = RingHull::get_hull_in_arena(ring_store, ring_hulls[0], hull_index)?;
        let mut hole_hulls = Vec::with_capacity(poly.num_interior_rings());
        for i in 0..poly.num_interior_rings() {
            let hole_hull = RingHull::get_hull_in_arena(ring_store, ring_hulls[i + 1], hull_index)?;
            hole_hulls.push(hole_hull);
        }
        self.geom_factory.create_polygon(shell_hull, hole_hulls)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{Coordinate, CoordinateSequence, CoordinateXY};

    fn ring_xy(coords: &[(f64, f64)], factory: &GeometryFactory) -> LinearRing {
        let pts: Vec<CoordinateXY> = coords
            .iter()
            .map(|&(x, y)| CoordinateXY::new(x, y))
            .collect();
        factory
            .create_linear_ring(CoordinateSequence::from_xy(&pts))
            .expect("valid ring")
    }

    fn poly_xy(
        shell: &[(f64, f64)],
        holes: &[&[(f64, f64)]],
        factory: &GeometryFactory,
    ) -> Polygon {
        let shell_ring = ring_xy(shell, factory);
        let hole_rings = holes.iter().map(|h| ring_xy(h, factory)).collect();
        factory
            .create_polygon(shell_ring, hole_rings)
            .expect("valid polygon")
    }

    #[test]
    fn non_polygonal_rejected_and_trivial_params_clone_input() {
        let gf = GeometryFactory::with_srid(4326);
        let pt = Geometry::Point(gf.create_point_xy(CoordinateXY::new(1.0, 2.0)));
        assert!(PolygonHullSimplifier::hull(&pt, true, 0.5).is_err());

        let line = Geometry::LineString(
            gf.create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 5.0),
            ]))
            .unwrap(),
        );
        assert!(PolygonHullSimplifier::hull_by_area_delta(&line, true, 0.1).is_err());

        // Trivial vertex fraction 1.0 and area delta 0.0 return an exact clone preserving SRID
        let p = Geometry::Polygon(poly_xy(
            &[
                (0.0, 0.0),
                (0.0, 10.0),
                (5.0, 5.0),
                (10.0, 10.0),
                (10.0, 0.0),
                (0.0, 0.0),
            ],
            &[],
            &gf,
        ));
        let r1 = PolygonHullSimplifier::hull(&p, true, 1.0).unwrap();
        assert!(r1.equals_exact_zero(&p));
        assert_eq!(r1.srid(), 4326);

        let r2 = PolygonHullSimplifier::hull_by_area_delta(&p, false, 0.0).unwrap();
        assert!(r2.equals_exact_zero(&p));
        assert_eq!(r2.srid(), 4326);

        // Negative parameter takes abs()
        let r_neg = PolygonHullSimplifier::hull(&p, true, -1.0).unwrap();
        assert!(r_neg.equals_exact_zero(&p));
    }

    #[test]
    fn outer_and_inner_hull_on_concave_polygon_and_holes() {
        let gf = GeometryFactory::with_srid(3857);
        // Star-like / notched square [0,20]x[0,20] with a square hole [6,14]x[6,14]
        let p = Geometry::Polygon(poly_xy(
            &[
                (0.0, 0.0),
                (0.0, 20.0),
                (10.0, 16.0), // concave notch on top
                (20.0, 20.0),
                (20.0, 0.0),
                (10.0, 4.0), // concave notch on bottom
                (0.0, 0.0),
            ],
            &[&[
                (6.0, 6.0),
                (14.0, 6.0),
                (14.0, 14.0),
                (6.0, 14.0),
                (6.0, 6.0),
            ]],
            &gf,
        ));

        // Outer hull at fraction 0.0: shell becomes convex [0,20]x[0,20] (area 400),
        // hole shrinks to a triangle (area 32) -> total area = 400 - 32 = 368
        let outer = PolygonHullSimplifier::hull(&p, true, 0.0).unwrap();
        assert_eq!(outer.srid(), 3857);
        let Geometry::Polygon(outer_poly) = &outer else {
            panic!("expected Polygon");
        };
        assert_eq!(outer_poly.exterior_ring().num_points(), 5);
        assert_eq!(outer_poly.num_interior_rings(), 1);
        assert_eq!(outer_poly.interior_ring_n(0).unwrap().num_points(), 4);
        assert!((outer_poly.area() - 368.0).abs() < 1e-12);

        // Inner hull at fraction 0.0: must not cross the hole [6,14]x[6,14]
        let inner = PolygonHullSimplifier::hull(&p, false, 0.0).unwrap();
        let Geometry::Polygon(inner_poly) = &inner else {
            panic!("expected Polygon");
        };
        // Inner area must be <= original area and > 0, and hole stays intact (convex hole)
        assert!(inner_poly.area() <= p.area() + 1e-12);
        assert!(inner_poly.area() > 0.0);
        assert_eq!(inner_poly.interior_ring_n(0).unwrap().num_points(), 5);
    }

    #[test]
    fn multipolygon_outer_hull_prevents_overlap_between_components() {
        let gf = GeometryFactory::new();
        // L-shape polygon + small square sitting inside the L's concavity
        let l_poly = poly_xy(
            &[
                (0.0, 0.0),
                (0.0, 10.0),
                (4.0, 10.0),
                (4.0, 4.0),
                (10.0, 4.0),
                (10.0, 0.0),
                (0.0, 0.0),
            ],
            &[],
            &gf,
        );
        let small_poly = poly_xy(
            &[(6.0, 6.0), (6.0, 8.0), (8.0, 8.0), (8.0, 6.0), (6.0, 6.0)],
            &[],
            &gf,
        );
        let mp = Geometry::MultiPolygon(gf.create_multi_polygon(vec![l_poly, small_poly]));

        let hull = PolygonHullSimplifier::hull(&mp, true, 0.0).unwrap();
        let Geometry::MultiPolygon(res_mp) = hull else {
            panic!("expected MultiPolygon");
        };
        assert_eq!(res_mp.num_geometries(), 2);
        // L-shape cannot absorb (4,4) because (6,6) of the second polygon lies inside the corner triangle
        assert!((res_mp.geometry_n(0).unwrap().area() - 64.0).abs() < 1e-12);
        assert!((res_mp.geometry_n(1).unwrap().area() - 4.0).abs() < 1e-12);

        // Inner hull of MultiPolygon simplifies each polygon independently
        let inner = PolygonHullSimplifier::hull(&mp, false, 0.0).unwrap();
        let Geometry::MultiPolygon(inner_mp) = inner else {
            panic!("expected MultiPolygon");
        };
        assert_eq!(inner_mp.num_geometries(), 2);
        assert!(inner_mp.geometry_n(0).unwrap().area() < 64.0);
        assert!((inner_mp.geometry_n(1).unwrap().area() - 2.0).abs() < 1e-12);
    }

    #[test]
    fn hull_by_area_delta_and_empty_and_3d_polygons() {
        let gf = GeometryFactory::new();

        // Empty Polygon and empty MultiPolygon
        let empty_poly = Geometry::Polygon(gf.create_empty_polygon(false, false));
        let empty_res = PolygonHullSimplifier::hull(&empty_poly, true, 0.5).unwrap();
        assert!(empty_res.is_empty());

        let empty_mp = Geometry::MultiPolygon(gf.create_empty_multi_polygon());
        let empty_mp_res = PolygonHullSimplifier::hull_by_area_delta(&empty_mp, true, 0.2).unwrap();
        assert!(empty_mp_res.is_empty());

        // Polygon with a tiny spike (area 1) and a large concavity (area 25) on a ~74-area polygon
        let spiked = Geometry::Polygon(poly_xy(
            &[
                (0.0, 0.0),
                (0.0, 10.0),
                (4.0, 10.0),
                (5.0, 9.0), // tiny notch area = 1
                (6.0, 10.0),
                (10.0, 10.0),
                (10.0, 0.0),
                (5.0, 5.0), // huge notch area = 25
                (0.0, 0.0),
            ],
            &[],
            &gf,
        ));
        // Original area = 100 - 1 - 25 = 74. With ratio 0.05, max delta = 0.05 * 74 = 3.7
        // Tiny notch (area 1 <= 3.7) is removed; huge notch (1 + 25 > 3.7) is kept.
        let by_area = PolygonHullSimplifier::hull_by_area_delta(&spiked, true, 0.05).unwrap();
        assert!((by_area.area() - 75.0).abs() < 1e-12);

        // Large area delta ratio removes both notches -> convex square area 100
        let by_area_big = PolygonHullSimplifier::hull_by_area_delta(&spiked, true, 1.0).unwrap();
        assert!((by_area_big.area() - 100.0).abs() < 1e-12);

        // 3D polygon preserves Z ordinates
        let z_ring = gf
            .create_linear_ring(CoordinateSequence::from_xyz(&[
                Coordinate::new_xyz(0.0, 0.0, 10.0),
                Coordinate::new_xyz(0.0, 10.0, 20.0),
                Coordinate::new_xyz(5.0, 6.0, 30.0),
                Coordinate::new_xyz(10.0, 10.0, 40.0),
                Coordinate::new_xyz(10.0, 0.0, 50.0),
                Coordinate::new_xyz(0.0, 0.0, 10.0),
            ]))
            .unwrap();
        let z_poly = Geometry::Polygon(gf.create_polygon_shell(z_ring).unwrap());
        let z_hull = PolygonHullSimplifier::hull(&z_poly, true, 0.0).unwrap();
        assert!(z_hull.has_z());
        assert_eq!(z_hull.num_points(), 5);
    }

    #[test]
    fn polygon_hull_large_star_polygon_scaling() {
        let gf = GeometryFactory::new();
        let n = 400usize;
        let mut pts = Vec::with_capacity(n + 1);
        for i in 0..n {
            let angle = (i as f64) * (2.0 * std::f64::consts::PI / n as f64);
            let r = if i % 2 == 0 { 100.0 } else { 90.0 };
            pts.push(CoordinateXY::new(r * angle.cos(), r * angle.sin()));
        }
        pts.push(pts[0]);
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&pts))
            .unwrap();
        let star = Geometry::Polygon(gf.create_polygon_shell(shell).unwrap());

        let outer = PolygonHullSimplifier::hull(&star, true, 0.25).unwrap();
        assert!(outer.area() >= star.area());
        assert!(outer.num_points() < star.num_points());

        let inner = PolygonHullSimplifier::hull(&star, false, 0.25).unwrap();
        assert!(inner.area() <= star.area());
        assert!(inner.num_points() < star.num_points());
    }

    #[test]
    fn collinear_vertices_self_blocking_and_island_in_hole() {
        let gf = GeometryFactory::new();

        // Collinear vertices on square edges are removed even with tiny area_delta_ratio
        let collinear = Geometry::Polygon(poly_xy(
            &[
                (0.0, 0.0),
                (0.0, 5.0),
                (0.0, 10.0),
                (5.0, 10.0),
                (10.0, 10.0),
                (10.0, 5.0),
                (10.0, 0.0),
                (5.0, 0.0),
                (0.0, 0.0),
            ],
            &[],
            &gf,
        ));
        let simplified = PolygonHullSimplifier::hull_by_area_delta(&collinear, true, 1e-9).unwrap();
        assert_eq!(simplified.num_points(), 5);
        assert!((simplified.area() - 100.0).abs() < 1e-12);

        // MultiPolygon containing a polygon with a hole + an island inside the hole + an empty polygon
        let outer_donut = poly_xy(
            &[
                (0.0, 0.0),
                (0.0, 20.0),
                (20.0, 20.0),
                (20.0, 0.0),
                (0.0, 0.0),
            ],
            &[&[
                (4.0, 4.0),
                (16.0, 4.0),
                (16.0, 16.0),
                (4.0, 16.0),
                (4.0, 4.0),
            ]],
            &gf,
        );
        // Concave L-shaped island inside the hole [4,16]x[4,16]
        let island = poly_xy(
            &[
                (6.0, 6.0),
                (6.0, 14.0),
                (9.0, 14.0),
                (9.0, 9.0),
                (14.0, 9.0),
                (14.0, 6.0),
                (6.0, 6.0),
            ],
            &[],
            &gf,
        );
        let empty = gf.create_empty_polygon(false, false);
        let mp = Geometry::MultiPolygon(gf.create_multi_polygon(vec![outer_donut, island, empty]));

        let mp_hull = PolygonHullSimplifier::hull(&mp, true, 0.0).unwrap();
        let Geometry::MultiPolygon(res_mp) = mp_hull else {
            panic!("expected MultiPolygon");
        };
        assert_eq!(res_mp.num_geometries(), 3);
        assert!(res_mp.geometry_n(2).unwrap().is_empty());
        // Hole of donut cannot shrink across the island; island expands to its convex triangle/quad
        let hole_ring = res_mp.geometry_n(0).unwrap().interior_ring_n(0).unwrap();
        assert_eq!(hole_ring.num_points(), 5);
        assert_eq!(
            res_mp.geometry_n(1).unwrap().exterior_ring().num_points(),
            6
        );

        // No target set on builder leaves ring unsimplified
        let builder = PolygonHullSimplifier::new(&collinear, true).unwrap();
        let unchanged = builder.get_result().unwrap();
        assert_eq!(unchanged.num_points(), 9);
    }

    #[test]
    fn area_delta_ratio_uses_sum_of_ring_areas_for_hole_weighting() {
        let gf = GeometryFactory::new();
        // Shell: 10x10 square with a notch of area 4 (shell area = 96)
        // Hole: 4x4 square (area = 16); areaTotal = 96 + 16 = 112
        // Shell weight = 96 / 112 = 6/7, maxAreaDelta_shell = (6/7) * ratio * 96
        // For ratio = 0.04: maxAreaDelta_shell = (6/7) * 0.04 * 96 ≈ 3.291 < 4 (notch kept)
        // For ratio = 0.05: maxAreaDelta_shell = (6/7) * 0.05 * 96 ≈ 4.114 > 4 (notch removed)
        let poly = Geometry::Polygon(poly_xy(
            &[
                (0.0, 0.0),
                (0.0, 10.0),
                (3.0, 10.0),
                (5.0, 8.0), // notch area = 0.5 * 4 * 2 = 4
                (7.0, 10.0),
                (10.0, 10.0),
                (10.0, 0.0),
                (0.0, 0.0),
            ],
            &[&[(3.0, 2.0), (7.0, 2.0), (7.0, 6.0), (3.0, 6.0), (3.0, 2.0)]],
            &gf,
        ));

        let kept = PolygonHullSimplifier::hull_by_area_delta(&poly, true, 0.04).unwrap();
        assert!((kept.area() - 80.0).abs() < 1e-12);

        let removed = PolygonHullSimplifier::hull_by_area_delta(&poly, true, 0.05).unwrap();
        assert!((removed.area() - 84.0).abs() < 1e-12);
    }
}
