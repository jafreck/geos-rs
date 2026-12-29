//! Geometry Minimum Clearance computation (`geos::precision::MinimumClearance`)
//! matching GEOS 3.15.1 (`include/geos/precision/MinimumClearance.h` and
//! `src/precision/MinimumClearance.cpp`).

use crate::core::{
    Coord, Coordinate, CoordinateSequence, Distance, GeosError, GeosResult, LineSegment,
};
use crate::geom::{Geometry, GeometryRef, LineString};
use crate::index::ItemDistance;

use crate::algorithm::distance::facet_sequence::{FacetSequence, FacetSequenceTreeBuilder};

/// Computes the Minimum Clearance of a [`Geometry`]
/// (`geos::precision::MinimumClearance`).
///
/// The minimum clearance is the smallest distance by which a vertex of the geometry
/// could be moved to produce an invalid or topologically distinct geometry: the
/// minimum non-zero distance between any pair of distinct vertices, or between any
/// vertex and any non-incident segment.
///
/// If no minimum clearance exists (empty geometry, single point, or all vertices
/// coincident in 2D), [`Self::get_distance`] returns `f64::INFINITY` and
/// [`Self::get_line`] returns an empty `LineString`.
#[derive(Debug, Clone)]
pub struct MinimumClearance<'a> {
    input_geom: GeometryRef<'a>,
    min_clearance: f64,
    min_clearance_pts: Option<CoordinateSequence>,
}

impl<'a> MinimumClearance<'a> {
    /// Creates a new `MinimumClearance` calculator for `g`.
    #[inline]
    pub fn new(g: &'a Geometry) -> Self {
        Self::from_ref(g.as_ref())
    }

    /// Creates a new `MinimumClearance` calculator from a borrowed [`GeometryRef`].
    #[inline]
    pub fn from_ref(g: GeometryRef<'a>) -> Self {
        Self {
            input_geom: g,
            min_clearance: f64::INFINITY,
            min_clearance_pts: None,
        }
    }

    /// Convenience function computing the minimum clearance distance of `g`.
    pub fn distance(g: &Geometry) -> GeosResult<f64> {
        let mut mc = MinimumClearance::new(g);
        mc.get_distance()
    }

    /// Convenience function computing the minimum clearance line of `g`.
    pub fn line(g: &Geometry) -> GeosResult<LineString> {
        let mut mc = MinimumClearance::new(g);
        mc.get_line()
    }

    /// Computes (if needed) and returns the minimum clearance distance, or
    /// `f64::INFINITY` if no minimum clearance exists.
    pub fn get_distance(&mut self) -> GeosResult<f64> {
        self.compute()?;
        Ok(self.min_clearance)
    }

    /// Computes (if needed) and returns a 2-point [`LineString`] spanning the minimum
    /// clearance distance, or an empty [`LineString`] if no minimum clearance exists.
    pub fn get_line(&mut self) -> GeosResult<LineString> {
        self.compute()?;

        let factory = self.input_geom.factory();
        if self.min_clearance == f64::INFINITY {
            return Ok(factory.create_empty_line_string(false, false));
        }

        let pts = self
            .min_clearance_pts
            .as_ref()
            .expect("compute() initializes min_clearance_pts")
            .clone();
        factory.create_line_string(pts)
    }

    fn compute(&mut self) -> GeosResult<()> {
        // Already computed.
        if self.min_clearance_pts.is_some() {
            return Ok(());
        }

        // Initialize to "No Distance Exists" state.
        self.min_clearance = f64::INFINITY;

        if self.input_geom.is_empty() {
            self.min_clearance_pts = Some(CoordinateSequence::xy(2));
            return Ok(());
        }

        let tree = FacetSequenceTreeBuilder::build_ref(self.input_geom)?;
        let mut mcd = MinClearanceDistance::new();
        let Some((fs1, fs2)) = tree.nearest_neighbour_built(&mut mcd) else {
            return Err(GeosError::Generic(
                "Failed to find nearest items".to_owned(),
            ));
        };

        self.min_clearance = mcd.compute_distance(fs1, fs2);
        let pts = mcd.coordinates();
        self.min_clearance_pts = Some(CoordinateSequence::from_xy(&[
            pts[0].to_xy(),
            pts[1].to_xy(),
        ]));
        Ok(())
    }
}

struct MinClearanceDistance {
    min_dist: f64,
    min_pts: [Coordinate; 2],
}

impl MinClearanceDistance {
    fn new() -> Self {
        Self {
            min_dist: f64::INFINITY,
            min_pts: [Coordinate::default(), Coordinate::default()],
        }
    }

    #[inline]
    fn coordinates(&self) -> &[Coordinate; 2] {
        &self.min_pts
    }

    #[inline]
    fn update_pts(&mut self, p: &Coordinate, seg0: &Coordinate, seg1: &Coordinate) {
        let seg = LineSegment::new(*seg0, *seg1);
        self.min_pts[0] = *p;
        self.min_pts[1] = seg.closest_point(p).into();
    }

    fn compute_distance(&mut self, fs1: &FacetSequence, fs2: &FacetSequence) -> f64 {
        self.min_dist = f64::INFINITY;
        self.distance_inner(fs1, fs2)
    }

    fn distance_inner(&mut self, fs1: &FacetSequence, fs2: &FacetSequence) -> f64 {
        self.vertex_distance(fs1, fs2);
        if fs1.len() == 1 && fs2.len() == 1 {
            return self.min_dist;
        }
        if self.min_dist <= 0.0 {
            return self.min_dist;
        }

        self.segment_distance(fs1, fs2);
        if self.min_dist <= 0.0 {
            return self.min_dist;
        }

        self.segment_distance(fs2, fs1);
        self.min_dist
    }

    fn vertex_distance(&mut self, fs1: &FacetSequence, fs2: &FacetSequence) -> f64 {
        for i1 in 0..fs1.len() {
            let p1 = fs1.coordinate(i1);
            for i2 in 0..fs2.len() {
                let p2 = fs2.coordinate(i2);
                if !p1.equals_2d(&p2) {
                    let d = p1.distance(&p2);
                    if d < self.min_dist {
                        self.min_dist = d;
                        self.min_pts[0] = p1;
                        self.min_pts[1] = p2;
                        if d == 0.0 {
                            return d;
                        }
                    }
                }
            }
        }
        self.min_dist
    }

    fn segment_distance(&mut self, fs1: &FacetSequence, fs2: &FacetSequence) -> f64 {
        for i1 in 0..fs1.len() {
            let p = fs1.coordinate(i1);
            for i2 in 1..fs2.len() {
                let seg0 = fs2.coordinate(i2 - 1);
                let seg1 = fs2.coordinate(i2);

                if !(p.equals_2d(&seg0) || p.equals_2d(&seg1)) {
                    let d = Distance::point_to_segment(&p, &seg0, &seg1);
                    if d < self.min_dist {
                        self.min_dist = d;
                        self.update_pts(&p, &seg0, &seg1);
                        if d == 0.0 {
                            return d;
                        }
                    }
                }
            }
        }
        self.min_dist
    }
}

impl ItemDistance<FacetSequence> for MinClearanceDistance {
    #[inline]
    fn distance(&mut self, fs1: &FacetSequence, fs2: &FacetSequence) -> f64 {
        self.compute_distance(fs1, fs2)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;
    use crate::geom::GeometryFactory;

    #[test]
    fn minimum_clearance_undefined_cases() {
        let gf = GeometryFactory::new();

        // Empty geometry
        let empty: Geometry = gf.create_empty_polygon(false, false).into();
        let mut mc = MinimumClearance::new(&empty);
        assert_eq!(mc.get_distance().unwrap(), f64::INFINITY);
        assert!(mc.get_line().unwrap().is_empty());

        // Single point
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(5.0, 5.0)).into();
        let mut mc = MinimumClearance::new(&pt);
        assert_eq!(mc.get_distance().unwrap(), f64::INFINITY);
        assert!(mc.get_line().unwrap().is_empty());

        // Coincident multipoint
        let mp: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(5.0, 5.0)),
                gf.create_point_xy(CoordinateXY::new(5.0, 5.0)),
            ])
            .into();
        let mut mc = MinimumClearance::new(&mp);
        assert_eq!(mc.get_distance().unwrap(), f64::INFINITY);
        assert!(mc.get_line().unwrap().is_empty());
    }

    #[test]
    fn minimum_clearance_polygon_and_vertex_to_segment() {
        let gf = GeometryFactory::new();

        // Square 0..10 x 0..10 -> minimum clearance = 10.0
        let ring = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let square: Geometry = gf.create_polygon_shell(ring).unwrap().into();
        assert!((MinimumClearance::distance(&square).unwrap() - 10.0).abs() < 1e-12);
        let line = MinimumClearance::line(&square).unwrap();
        assert_eq!(line.num_points(), 2);
        assert!((line.length() - 10.0).abs() < 1e-12);

        // Polygon with a spike vertex at (5, 0.5) near bottom edge (0,0)-(10,0) -> clearance 0.5
        let spike_ring = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(5.0, 0.5),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let spike_poly: Geometry = gf.create_polygon_shell(spike_ring).unwrap().into();
        let mut mc = MinimumClearance::new(&spike_poly);
        assert!((mc.get_distance().unwrap() - 0.5).abs() < 1e-12);
        let mc_line = mc.get_line().unwrap();
        assert_eq!(
            mc_line.coordinates_ro().get_xy(0),
            CoordinateXY::new(5.0, 0.5)
        );
        assert_eq!(
            mc_line.coordinates_ro().get_xy(1),
            CoordinateXY::new(5.0, 0.0)
        );

        // Self-touching vertex on non-incident edge -> clearance 0.0
        let self_touch: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 5.0),
                CoordinateXY::new(5.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert_eq!(MinimumClearance::distance(&self_touch).unwrap(), 0.0);
    }

    #[test]
    fn minimum_clearance_two_points_and_curved_error() {
        let gf = GeometryFactory::new();
        let mp: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(0.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(3.0, 4.0)),
                gf.create_point_xy(CoordinateXY::new(100.0, 100.0)),
            ])
            .into();
        assert!((MinimumClearance::distance(&mp).unwrap() - 5.0).abs() < 1e-12);

        let curved: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert!(MinimumClearance::distance(&curved).is_err());

        // Cross-check MinimumClearance on a 64-vertex polygon with hole against brute force
        let outer_pts: Vec<CoordinateXY> = (0..=64)
            .map(|i| {
                let a = (i % 64) as f64 * std::f64::consts::TAU / 64.0;
                CoordinateXY::new(a.cos() * 20.0, a.sin() * 20.0)
            })
            .collect();
        let hole_pts: Vec<CoordinateXY> = (0..=32)
            .map(|i| {
                let a = (i % 32) as f64 * std::f64::consts::TAU / 32.0;
                CoordinateXY::new(5.0 + a.cos() * 14.2, a.sin() * 14.2)
            })
            .collect();
        let outer = gf
            .create_linear_ring(CoordinateSequence::from_xy(&outer_pts))
            .unwrap();
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&hole_pts))
            .unwrap();
        let poly: Geometry = gf.create_polygon(outer, vec![hole]).unwrap().into();

        // Brute-force vertex-vertex and vertex-nonincident-segment minimum clearance
        let all_pts: Vec<CoordinateXY> = outer_pts.iter().chain(hole_pts.iter()).copied().collect();
        let mut all_segs: Vec<(CoordinateXY, CoordinateXY)> = Vec::new();
        for w in outer_pts.windows(2) {
            all_segs.push((w[0], w[1]));
        }
        for w in hole_pts.windows(2) {
            all_segs.push((w[0], w[1]));
        }
        let mut brute = f64::INFINITY;
        for &p in &all_pts {
            for &q in &all_pts {
                if !p.equals_2d(&q) {
                    brute = brute.min(p.distance(&q));
                }
            }
            for &(s0, s1) in &all_segs {
                if !(p.equals_2d(&s0) || p.equals_2d(&s1)) {
                    brute = brute.min(Distance::point_to_segment(&p, &s0, &s1));
                }
            }
        }

        let got = MinimumClearance::distance(&poly).unwrap();
        assert!((got - brute).abs() < 1e-12);
        let mc_line = MinimumClearance::line(&poly).unwrap();
        assert!((mc_line.length() - brute).abs() < 1e-12);
    }
}
