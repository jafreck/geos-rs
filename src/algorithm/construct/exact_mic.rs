//! Exact Maximum Inscribed Circle for triangles and convex quadrilaterals
//! (`geos::algorithm::construct::ExactMaxInscribedCircle`) matching GEOS 3.15.1
//! (`include/geos/algorithm/construct/ExactMaxInscribedCircle.h` and
//! `src/algorithm/construct/ExactMaxInscribedCircle.cpp`).

use crate::core::{
    Angle, Coord, CoordinateSequence, CoordinateSequences, CoordinateXY, Envelope, GeosError,
    GeosResult, LineSegment, Orientation, Triangle,
};
use crate::geom::{Geometry, Polygon};

/// Computes the exact Maximum Inscribed Circle (MIC) for simple triangles and convex
/// quadrilaterals without holes (`geos::algorithm::construct::ExactMaxInscribedCircle`).
///
/// Determines the circle center directly (triangle incentre, or farthest interior Voronoi
/// bisector intersection for convex quadrilaterals), which is both more precise and faster
/// than iterative grid refinement for small convex polygons.
pub struct ExactMaxInscribedCircle;

impl ExactMaxInscribedCircle {
    /// Tests whether `geom` is supported by exact MIC computation.
    ///
    /// Currently returns `true` only for a simple [`Polygon`] with no holes that is either
    /// a triangle (4 ring vertices) or a convex quadrilateral (5 ring vertices).
    pub fn is_supported(geom: &Geometry) -> bool {
        let Geometry::Polygon(polygon) = geom else {
            return false;
        };
        if polygon.num_interior_rings() > 0 {
            return false;
        }
        if Self::is_triangle(polygon) {
            return true;
        }
        if Self::is_quadrilateral(polygon) && Self::is_convex_polygon(polygon) {
            return true;
        }
        false
    }

    /// Computes `(center, radius_point)` for a supported triangle or convex quadrilateral
    /// [`Polygon`].
    ///
    /// Returns [`GeosError::IllegalArgument`] if `polygon` does not have 4 or 5 exterior ring
    /// vertices, or [`GeosError::IllegalState`] if a 5-vertex ring is not convex.
    pub fn compute_radius(polygon: &Polygon) -> GeosResult<(CoordinateXY, CoordinateXY)> {
        let ex_ring = polygon.exterior_ring();
        let ring = ex_ring.coordinates_ro();
        match ex_ring.num_points() {
            4 => Ok(Self::compute_triangle(ring)),
            5 => Self::compute_convex_quadrilateral(ring),
            _ => Err(GeosError::illegal_argument(
                "Input must be a triangle or convex quadrilateral",
            )),
        }
    }

    #[inline]
    fn is_triangle(polygon: &Polygon) -> bool {
        polygon.num_points() == 4
    }

    #[inline]
    fn is_quadrilateral(polygon: &Polygon) -> bool {
        polygon.num_points() == 5
    }

    fn compute_triangle(ring: &CoordinateSequence) -> (CoordinateXY, CoordinateXY) {
        let p0 = ring.get_xy(0);
        let p1 = ring.get_xy(1);
        let p2 = ring.get_xy(2);
        let center = Triangle::in_centre_of(&p0, &p1, &p2);
        let seg = LineSegment::from_coords(&p0, &p1);
        let radius = seg.project_point(&center);
        (center, radius)
    }

    /// The Voronoi nodes of a convex polygon occur at the intersection point of two
    /// adjacent corner bisectors for each triplet of edges. The MIC center is the interior
    /// node farthest from the polygon edges.
    fn compute_convex_quadrilateral(
        ring: &CoordinateSequence,
    ) -> GeosResult<(CoordinateXY, CoordinateXY)> {
        // Ensure ring is oriented clockwise
        let reversed;
        let ring_cw = if Orientation::is_ccw(ring) {
            reversed = CoordinateSequences::reversed(ring);
            &reversed
        } else {
            ring
        };

        let diameter = match ring_cw.bounds() {
            Some((minx, maxx, miny, maxy)) => Envelope::from_xy(minx, maxx, miny, maxy).diameter(),
            None => 0.0,
        };
        // Expand diameter for robustness
        let diam_with_tolerance = 2.0 * diameter;

        // Compute corner bisectors
        let bisector = Self::compute_bisectors(ring_cw, diam_with_tolerance)?;

        // Compute Voronoi nodes and find the interior one farthest from sides
        let mut max_dist = -1.0;
        let mut center = CoordinateXY::new(0.0, 0.0);
        let mut radius = CoordinateXY::new(0.0, 0.0);

        for i in 0..4 {
            let b1 = &bisector[i];
            let i2 = (i + 1) % 4;
            let b2 = &bisector[i2];

            let Some(node_coord) = b1.intersection(b2) else {
                continue;
            };
            let node_pt = node_coord.to_xy();
            if node_pt.is_null() {
                continue;
            }

            // Only interior nodes are considered
            if !Self::is_point_in_convex_ring(ring_cw, &node_pt) {
                continue;
            }

            // Check if node is further than current max center
            let r = Self::nearest_edge_pt(ring_cw, &node_pt);
            let dist = node_pt.distance(&r);
            if max_dist < 0.0 || dist > max_dist {
                center = node_pt;
                radius = r;
                max_dist = dist;
            }
        }

        Ok((center, radius))
    }

    fn compute_bisectors(
        pts_cw: &CoordinateSequence,
        diameter: f64,
    ) -> GeosResult<[LineSegment; 4]> {
        Ok([
            Self::compute_convex_bisector(pts_cw, 0, diameter)?,
            Self::compute_convex_bisector(pts_cw, 1, diameter)?,
            Self::compute_convex_bisector(pts_cw, 2, diameter)?,
            Self::compute_convex_bisector(pts_cw, 3, diameter)?,
        ])
    }

    fn nearest_edge_pt(ring: &CoordinateSequence, pt: &CoordinateXY) -> CoordinateXY {
        let mut nearest_pt = CoordinateXY::new(0.0, 0.0);
        let mut min_dist = -1.0;
        for i in 0..ring.len().saturating_sub(1) {
            let edge = LineSegment::from_coords(&ring.get_xy(i), &ring.get_xy(i + 1));
            let r = edge.closest_point(pt);
            let dist = pt.distance(&r);
            if min_dist < 0.0 || dist < min_dist {
                min_dist = dist;
                nearest_pt = r;
            }
        }
        nearest_pt
    }

    fn compute_convex_bisector(
        pts: &CoordinateSequence,
        index: usize,
        len: f64,
    ) -> GeosResult<LineSegment> {
        let base_pt = pts.get_xy(index);
        let i_prev = if index == 0 { pts.len() - 2 } else { index - 1 };
        let i_next = if index >= pts.len() { 0 } else { index + 1 };
        let p_prev = pts.get_xy(i_prev);
        let p_next = pts.get_xy(i_next);
        if Self::is_concave(&p_prev, &base_pt, &p_next) {
            return Err(GeosError::illegal_state("Input is not convex"));
        }
        let bisect_ang = Angle::bisector(&p_prev, &base_pt, &p_next);
        let end_pt = Angle::project(&base_pt, bisect_ang, len);
        Ok(LineSegment::from_xy(
            base_pt.x, base_pt.y, end_pt.x, end_pt.y,
        ))
    }

    fn is_convex_polygon(polygon: &Polygon) -> bool {
        Self::is_convex_ring(polygon.exterior_ring().coordinates_ro())
    }

    fn is_convex_ring(ring: &CoordinateSequence) -> bool {
        // A ring cannot be all concave, so if it has a consistent orientation it must be convex.
        let n = ring.len();
        if n < 4 {
            return false;
        }
        let mut ring_orient = 0;
        for i in 0..(n - 1) {
            let i1 = (i + 1) % (n - 1);
            let i2 = (i + 2) % (n - 1);
            let orient = Orientation::index(&ring.get_xy(i), &ring.get_xy(i1), &ring.get_xy(i2));
            if orient == Orientation::COLLINEAR {
                continue;
            }
            if ring_orient == 0 {
                ring_orient = orient;
            } else if orient != ring_orient {
                return false;
            }
        }
        true
    }

    #[inline]
    fn is_concave(p0: &CoordinateXY, p1: &CoordinateXY, p2: &CoordinateXY) -> bool {
        Orientation::index(p0, p1, p2) == Orientation::COUNTERCLOCKWISE
    }

    fn is_point_in_convex_ring(ring_cw: &CoordinateSequence, p: &CoordinateXY) -> bool {
        for i in 0..ring_cw.len().saturating_sub(1) {
            let p0 = ring_cw.get_xy(i);
            let p1 = ring_cw.get_xy(i + 1);
            if Orientation::index(&p0, &p1, p) == Orientation::COUNTERCLOCKWISE {
                return false;
            }
        }
        true
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::GeometryFactory;

    fn poly_from_coords(gf: &GeometryFactory, pts: &[(f64, f64)]) -> Polygon {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        let ring = gf
            .create_linear_ring(CoordinateSequence::from_xy(&coords))
            .unwrap();
        gf.create_polygon_shell(ring).unwrap()
    }

    #[test]
    fn is_supported_checks_shape_convexity_and_holes() {
        let gf = GeometryFactory::new();

        // Triangle -> supported
        let tri: Geometry =
            poly_from_coords(&gf, &[(0.0, 0.0), (3.0, 0.0), (0.0, 4.0), (0.0, 0.0)]).into();
        assert!(ExactMaxInscribedCircle::is_supported(&tri));

        // Convex quadrilateral -> supported
        let rect: Geometry = poly_from_coords(
            &gf,
            &[(0.0, 0.0), (10.0, 0.0), (10.0, 4.0), (0.0, 4.0), (0.0, 0.0)],
        )
        .into();
        assert!(ExactMaxInscribedCircle::is_supported(&rect));

        // Concave quadrilateral (arrowhead) -> not supported
        let concave_quad: Geometry = poly_from_coords(
            &gf,
            &[(0.0, 0.0), (10.0, 0.0), (2.0, 2.0), (0.0, 10.0), (0.0, 0.0)],
        )
        .into();
        assert!(!ExactMaxInscribedCircle::is_supported(&concave_quad));

        // Pentagon -> not supported
        let pent: Geometry = poly_from_coords(
            &gf,
            &[
                (0.0, 0.0),
                (4.0, 0.0),
                (5.0, 3.0),
                (2.0, 5.0),
                (-1.0, 3.0),
                (0.0, 0.0),
            ],
        )
        .into();
        assert!(!ExactMaxInscribedCircle::is_supported(&pent));

        // Triangle with hole -> not supported
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(3.0, 1.0),
                CoordinateXY::new(1.0, 3.0),
                CoordinateXY::new(1.0, 1.0),
            ]))
            .unwrap();
        let with_hole: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();
        assert!(!ExactMaxInscribedCircle::is_supported(&with_hole));

        // Non-polygon -> not supported
        let mp: Geometry = gf
            .create_multi_polygon(vec![poly_from_coords(
                &gf,
                &[(0.0, 0.0), (3.0, 0.0), (0.0, 4.0), (0.0, 0.0)],
            )])
            .into();
        assert!(!ExactMaxInscribedCircle::is_supported(&mp));
    }

    #[test]
    fn compute_radius_triangle_and_convex_quads_cw_and_ccw() {
        let gf = GeometryFactory::new();

        // 3-4-5 right triangle: incentre = (1, 1), radius = 1
        let tri = poly_from_coords(&gf, &[(0.0, 0.0), (3.0, 0.0), (0.0, 4.0), (0.0, 0.0)]);
        let (center, radius_pt) = ExactMaxInscribedCircle::compute_radius(&tri).unwrap();
        assert!((center.x - 1.0).abs() < 1e-12);
        assert!((center.y - 1.0).abs() < 1e-12);
        assert!((center.distance(&radius_pt) - 1.0).abs() < 1e-12);

        // CCW square [0, 10]^2 -> center = (5, 5), radius = 5
        let sq_ccw = poly_from_coords(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
        );
        let (c_ccw, r_ccw) = ExactMaxInscribedCircle::compute_radius(&sq_ccw).unwrap();
        assert!((c_ccw.x - 5.0).abs() < 1e-12);
        assert!((c_ccw.y - 5.0).abs() < 1e-12);
        assert!((c_ccw.distance(&r_ccw) - 5.0).abs() < 1e-12);

        // CW rectangle [0, 20] x [0, 6] -> radius = 3.0, center.y = 3.0, center.x in [3, 17]
        let rect_cw = poly_from_coords(
            &gf,
            &[(0.0, 0.0), (0.0, 6.0), (20.0, 6.0), (20.0, 0.0), (0.0, 0.0)],
        );
        let (c_rect, r_rect) = ExactMaxInscribedCircle::compute_radius(&rect_cw).unwrap();
        assert!((c_rect.y - 3.0).abs() < 1e-12);
        assert!((c_rect.distance(&r_rect) - 3.0).abs() < 1e-12);

        // Asymmetric trapezoid: base y=0 from x=0..10, top y=4 from x=2..8
        let trap = poly_from_coords(
            &gf,
            &[(0.0, 0.0), (10.0, 0.0), (8.0, 4.0), (2.0, 4.0), (0.0, 0.0)],
        );
        let (c_trap, r_trap) = ExactMaxInscribedCircle::compute_radius(&trap).unwrap();
        assert!((c_trap.y - 2.0).abs() < 1e-12);
        assert!((c_trap.distance(&r_trap) - 2.0).abs() < 1e-12);

        // Unsupported pentagon returns IllegalArgument
        let pent = poly_from_coords(
            &gf,
            &[
                (0.0, 0.0),
                (4.0, 0.0),
                (5.0, 3.0),
                (2.0, 5.0),
                (-1.0, 3.0),
                (0.0, 0.0),
            ],
        );
        assert!(ExactMaxInscribedCircle::compute_radius(&pent).is_err());

        // Concave quadrilateral returns IllegalState
        let concave = poly_from_coords(
            &gf,
            &[(0.0, 0.0), (10.0, 0.0), (2.0, 2.0), (0.0, 10.0), (0.0, 0.0)],
        );
        assert!(ExactMaxInscribedCircle::compute_radius(&concave).is_err());
    }
}
