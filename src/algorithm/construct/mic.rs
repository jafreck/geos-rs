//! Maximum Inscribed Circle (Pole of Inaccessibility) construction
//! (`geos::algorithm::construct::MaximumInscribedCircle`) matching GEOS 3.15.1
//! (`include/geos/algorithm/construct/MaximumInscribedCircle.h` and
//! `src/algorithm/construct/MaximumInscribedCircle.cpp`).

use std::cmp::Ordering;
use std::collections::BinaryHeap;

use crate::core::{CoordinateSequence, CoordinateXY, Envelope, GeosError, GeosResult, Location};
use crate::geom::{Geometry, GeometryFactory, GeometryRef, LineString, Point};

use crate::algorithm::construct::ExactMaxInscribedCircle;
use crate::algorithm::distance::IndexedFacetDistance;
use crate::algorithm::interior_point::InteriorPoint;
use crate::algorithm::locate::{IndexedPointInAreaLocator, PointOnGeometryLocator};

/// Priority-queue search cell used by [`MaximumInscribedCircle`].
#[derive(Debug, Clone, Copy)]
struct Cell {
    x: f64,
    y: f64,
    h_size: f64,
    distance: f64,
    max_dist: f64,
}

impl Cell {
    const SQRT2: f64 = std::f64::consts::SQRT_2;

    #[inline]
    fn new(x: f64, y: f64, h_size: f64, distance_to_boundary: f64) -> Self {
        Self {
            x,
            y,
            h_size,
            distance: distance_to_boundary,
            max_dist: distance_to_boundary + (h_size * Self::SQRT2),
        }
    }

    #[inline]
    fn max_distance(&self) -> f64 {
        self.max_dist
    }

    #[inline]
    fn distance(&self) -> f64 {
        self.distance
    }

    #[inline]
    fn h_size(&self) -> f64 {
        self.h_size
    }

    #[inline]
    fn x(&self) -> f64 {
        self.x
    }

    #[inline]
    fn y(&self) -> f64 {
        self.y
    }
}

impl PartialEq for Cell {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Cell {}

impl PartialOrd for Cell {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Cell {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        self.max_dist
            .partial_cmp(&other.max_dist)
            .unwrap_or_else(|| self.max_dist.total_cmp(&other.max_dist))
    }
}

/// Constructs the Maximum Inscribed Circle (MIC) for a polygonal [`Geometry`]
/// (`Polygon` or `MultiPolygon`), up to a specified distance tolerance
/// (`geos::algorithm::construct::MaximumInscribedCircle`).
///
/// The center of the MIC is the interior point farthest from the polygon boundary
/// (the *Pole of Inaccessibility*), paired with a nearest boundary point defining the
/// circle radius.
///
/// Triangles and convex quadrilaterals without holes are solved analytically via
/// [`ExactMaxInscribedCircle`]; general polygons (including holes and multipolygons) are
/// refined via branch-and-bound over a spatial quadtree grid backed by
/// [`IndexedFacetDistance`] and [`IndexedPointInAreaLocator`].
#[derive(Debug)]
pub struct MaximumInscribedCircle<'a> {
    input_geom: &'a Geometry,
    tolerance: f64,
    indexed_distance: IndexedFacetDistance,
    pt_locator: IndexedPointInAreaLocator,
    factory: GeometryFactory,
    done: bool,
    center_pt: CoordinateXY,
    radius_pt: CoordinateXY,
    maximum_radius: f64,
}

impl<'a> MaximumInscribedCircle<'a> {
    const MAX_RADIUS_FRACTION: f64 = 0.0001;

    /// Creates a new `MaximumInscribedCircle` computer for a non-empty `Polygon` or
    /// `MultiPolygon` with the specified `tolerance`.
    ///
    /// Returns [`GeosError::IllegalArgument`] if `polygonal` is not a `Polygon` or
    /// `MultiPolygon`, or if it is empty.
    pub fn new(polygonal: &'a Geometry, tolerance: f64) -> GeosResult<Self> {
        if !matches!(polygonal, Geometry::Polygon(_) | Geometry::MultiPolygon(_)) {
            return Err(GeosError::illegal_argument(
                "Input must be a Polygon or MultiPolygon",
            ));
        }
        if polygonal.is_empty() {
            return Err(GeosError::illegal_argument("Empty input is not supported"));
        }

        let input_geom_boundary = polygonal.boundary()?;
        let indexed_distance = IndexedFacetDistance::new(&input_geom_boundary)?;
        let pt_locator = IndexedPointInAreaLocator::new(polygonal)?;

        Ok(Self {
            input_geom: polygonal,
            tolerance,
            indexed_distance,
            pt_locator,
            factory: polygonal.factory(),
            done: false,
            center_pt: CoordinateXY::NULL,
            radius_pt: CoordinateXY::NULL,
            maximum_radius: -1.0,
        })
    }

    /// Computes the center [`Point`] of the Maximum Inscribed Circle of `polygonal`
    /// (`MaximumInscribedCircle::getCenter(const Geometry*, double)`).
    pub fn get_center_of(polygonal: &'a Geometry, tolerance: f64) -> GeosResult<Point> {
        let mut mic = Self::new(polygonal, tolerance)?;
        mic.get_center()
    }

    /// Computes a 2-point radius [`LineString`] `[center, radius_point]` of the Maximum
    /// Inscribed Circle of `polygonal`
    /// (`MaximumInscribedCircle::getRadiusLine(const Geometry*, double)`).
    pub fn get_radius_line_of(polygonal: &'a Geometry, tolerance: f64) -> GeosResult<LineString> {
        let mut mic = Self::new(polygonal, tolerance)?;
        mic.get_radius_line()
    }

    /// Tests whether the radius of the Maximum Inscribed Circle of `polygonal` is no longer
    /// than `max_radius` (`MaximumInscribedCircle::isRadiusWithin(const Geometry*, double)`).
    pub fn is_radius_within_of(polygonal: &'a Geometry, max_radius: f64) -> GeosResult<bool> {
        let mut mic = Self::new(polygonal, -1.0)?;
        mic.is_radius_within(max_radius)
    }

    /// Computes the maximum number of refinement iterations allowed for `geom` and
    /// `tolerance_dist` (`MaximumInscribedCircle::computeMaximumIterations`).
    pub fn compute_maximum_iterations(geom: &Geometry, tolerance_dist: f64) -> usize {
        let diam = geom.envelope_internal().diameter();
        let ncells = diam / tolerance_dist;
        // Using log of ncells allows control over number of iterations
        let ln_ncells = ncells.ln();
        let factor = if ln_ncells.is_finite() {
            (ln_ncells as i32).max(1)
        } else {
            1
        };
        (2000 + 2000 * factor) as usize
    }

    /// Returns the center [`Point`] of the Maximum Inscribed Circle.
    pub fn get_center(&mut self) -> GeosResult<Point> {
        self.compute()?;
        Ok(self.factory.create_point_xy(self.center_pt))
    }

    /// Returns the boundary [`Point`] defining the radius of the Maximum Inscribed Circle.
    pub fn get_radius_point(&mut self) -> GeosResult<Point> {
        self.compute()?;
        Ok(self.factory.create_point_xy(self.radius_pt))
    }

    /// Returns a 2-point [`LineString`] from the center point to the nearest boundary point.
    pub fn get_radius_line(&mut self) -> GeosResult<LineString> {
        self.compute()?;
        let cs = CoordinateSequence::from_xy(&[self.center_pt, self.radius_pt]);
        self.factory.create_line_string(cs)
    }

    /// Tests if the radius of the Maximum Inscribed Circle is no longer than `max_radius`.
    ///
    /// Automatically sets the distance tolerance to a fraction of `max_radius` and
    /// short-circuits as soon as an interior point exceeds `max_radius` or no remaining cell
    /// can exceed `max_radius`.
    pub fn is_radius_within(&mut self, max_radius: f64) -> GeosResult<bool> {
        if max_radius.is_nan() || max_radius < 0.0 {
            return Err(GeosError::illegal_argument(
                "Radius length must be non-negative",
            ));
        }
        // Handle 0 corner case, to provide maximum domain
        if max_radius == 0.0 {
            return Ok(false);
        }
        self.maximum_radius = max_radius;

        // Check if envelope dimension is smaller than diameter
        let env = self.input_geom.envelope_internal();
        let max_diam = 2.0 * self.maximum_radius;
        if env.width() < max_diam || env.height() < max_diam {
            return Ok(true);
        }

        self.tolerance = max_radius * Self::MAX_RADIUS_FRACTION;
        self.compute()?;
        let radius = self.center_pt.distance(&self.radius_pt);
        Ok(radius <= self.maximum_radius)
    }

    // ------------------------------------------------------------------------
    // Internal implementation
    // ------------------------------------------------------------------------

    fn distance_to_boundary_xy(&self, x: f64, y: f64) -> GeosResult<f64> {
        let pt = self.factory.create_point_xy(CoordinateXY::new(x, y));
        self.distance_to_boundary_point(&pt)
    }

    fn distance_to_boundary_point(&self, pt: &Point) -> GeosResult<f64> {
        let dist = self.indexed_distance.distance_ref(GeometryRef::Point(pt))?;
        let is_outside = match pt.coordinate() {
            Some(c) => self.pt_locator.locate(&c) == Location::Exterior,
            None => true,
        };
        if is_outside {
            Ok(-dist)
        } else {
            Ok(dist)
        }
    }

    fn create_initial_grid(
        &self,
        env: &Envelope,
        cell_queue: &mut BinaryHeap<Cell>,
    ) -> GeosResult<()> {
        if !env.is_finite() || !env.has_finite_area() {
            return Err(GeosError::Generic(
                "Non-finite envelope encountered.".to_owned(),
            ));
        }

        let cell_size = env.width().max(env.height());
        let h_side = cell_size / 2.0;

        // Collapsed geometries just end up using the interior point as the answer
        if cell_size == 0.0 {
            return Ok(());
        }

        if let Some(c) = env.centre() {
            let dist = self.distance_to_boundary_xy(c.x, c.y)?;
            cell_queue.push(Cell::new(c.x, c.y, h_side, dist));
        }
        Ok(())
    }

    fn create_interior_point_cell(&self, geom: &Geometry) -> GeosResult<Cell> {
        let p = InteriorPoint::get_interior_point(geom)?;
        let c = p.coordinate().ok_or_else(|| {
            GeosError::illegal_state("Interior point of non-empty polygon is empty")
        })?;
        let dist = self.distance_to_boundary_point(&p)?;
        Ok(Cell::new(c.x, c.y, 0.0, dist))
    }

    fn create_result(&mut self, c: CoordinateXY, r: CoordinateXY) {
        self.center_pt = c;
        self.radius_pt = r;
        self.done = true;
    }

    fn compute(&mut self) -> GeosResult<()> {
        if self.done {
            return Ok(());
        }

        // Handle flat (zero-area) geometries
        if self.input_geom.area() == 0.0 {
            let c = self
                .input_geom
                .coordinate()
                .ok_or_else(|| GeosError::illegal_state("Non-empty geometry has no coordinates"))?;
            self.create_result(c, c);
            return Ok(());
        }

        // Optimization for small simple convex polygons (triangles and convex quads)
        if ExactMaxInscribedCircle::is_supported(self.input_geom) {
            if let Geometry::Polygon(poly) = self.input_geom {
                let (center, radius) = ExactMaxInscribedCircle::compute_radius(poly)?;
                self.create_result(center, radius);
                return Ok(());
            }
        }

        // Tolerance is only needed for iterative approximation
        if self.tolerance <= 0.0 || self.tolerance.is_nan() {
            return Err(GeosError::illegal_argument("Tolerance must be positive"));
        }

        self.compute_approximation()
    }

    fn compute_approximation(&mut self) -> GeosResult<()> {
        // Priority queue of cells, ordered by maximum distance from boundary
        let mut cell_queue = BinaryHeap::new();
        self.create_initial_grid(self.input_geom.envelope_internal(), &mut cell_queue)?;

        // Use an interior point as the initial candidate center
        let mut farthest_cell = self.create_interior_point_cell(self.input_geom)?;

        // Branch-and-bound search over cell space
        let max_iter = Self::compute_maximum_iterations(self.input_geom, self.tolerance);
        let mut iteration_count = 0usize;

        while let Some(cell) = cell_queue.pop() {
            if iteration_count >= max_iter {
                break;
            }
            iteration_count += 1;

            // If cell must be closer than farthest, terminate since all remaining cells in
            // queue have even smaller max_distance.
            if cell.max_distance() < farthest_cell.distance() {
                break;
            }

            // Update the center cell if the candidate is further from the boundary
            if cell.distance() > farthest_cell.distance() {
                farthest_cell = cell;
            }

            // Search termination when checking max radius predicate
            if self.maximum_radius >= 0.0 {
                // Found an inside point further than max radius
                if farthest_cell.distance() > self.maximum_radius {
                    break;
                }
                // No remaining cells can have larger radius
                if cell.max_distance() < self.maximum_radius {
                    break;
                }
            }

            // Refine this cell if the potential distance improvement exceeds tolerance
            let potential_increase = cell.max_distance() - farthest_cell.distance();
            if potential_increase > self.tolerance {
                let h2 = cell.h_size() / 2.0;
                let x = cell.x();
                let y = cell.y();

                cell_queue.push(Cell::new(
                    x - h2,
                    y - h2,
                    h2,
                    self.distance_to_boundary_xy(x - h2, y - h2)?,
                ));
                cell_queue.push(Cell::new(
                    x + h2,
                    y - h2,
                    h2,
                    self.distance_to_boundary_xy(x + h2, y - h2)?,
                ));
                cell_queue.push(Cell::new(
                    x - h2,
                    y + h2,
                    h2,
                    self.distance_to_boundary_xy(x - h2, y + h2)?,
                ));
                cell_queue.push(Cell::new(
                    x + h2,
                    y + h2,
                    h2,
                    self.distance_to_boundary_xy(x + h2, y + h2)?,
                ));
            }
        }

        // The farthest cell is the best approximation to the MIC center
        self.center_pt = CoordinateXY::new(farthest_cell.x(), farthest_cell.y());

        // Compute nearest boundary point defining the radius
        let center_point = self.factory.create_point_xy(self.center_pt);
        let nearest_pts = self
            .indexed_distance
            .nearest_points_ref(GeometryRef::Point(&center_point))?;
        self.radius_pt = nearest_pts.get_xy(0);

        self.done = true;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::Polygon;

    fn poly_from_coords(gf: &GeometryFactory, pts: &[(f64, f64)]) -> Polygon {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        let ring = gf
            .create_linear_ring(CoordinateSequence::from_xy(&coords))
            .unwrap();
        gf.create_polygon_shell(ring).unwrap()
    }

    #[test]
    fn mic_exact_fast_path_for_triangle_and_square() {
        let gf = GeometryFactory::new();

        // 3-4-5 right triangle: exact path works even with tolerance = 0.0
        let tri: Geometry =
            poly_from_coords(&gf, &[(0.0, 0.0), (3.0, 0.0), (0.0, 4.0), (0.0, 0.0)]).into();
        let line = MaximumInscribedCircle::get_radius_line_of(&tri, 0.0).unwrap();
        assert_eq!(line.num_points(), 2);
        let c = line.coordinates_ro().get_xy(0);
        let r = line.coordinates_ro().get_xy(1);
        assert!((c.x - 1.0).abs() < 1e-12);
        assert!((c.y - 1.0).abs() < 1e-12);
        assert!((c.distance(&r) - 1.0).abs() < 1e-12);

        // Square [0, 100]^2 -> exact center (50, 50), radius 50
        let sq: Geometry = poly_from_coords(
            &gf,
            &[
                (0.0, 0.0),
                (100.0, 0.0),
                (100.0, 100.0),
                (0.0, 100.0),
                (0.0, 0.0),
            ],
        )
        .into();
        let mut mic = MaximumInscribedCircle::new(&sq, 0.1).unwrap();
        let center = mic.get_center().unwrap();
        let rpt = mic.get_radius_point().unwrap();
        assert!((center.coordinate().unwrap().x - 50.0).abs() < 1e-12);
        assert!((center.coordinate().unwrap().y - 50.0).abs() < 1e-12);
        assert!(
            (center
                .coordinate()
                .unwrap()
                .distance(&rpt.coordinate().unwrap())
                - 50.0)
                .abs()
                < 1e-12
        );
    }

    #[test]
    fn mic_concave_polygon_with_hole_and_multipolygon() {
        let gf = GeometryFactory::new();

        // Square [0, 100]^2 with hole [0, 50] x [0, 50] shifted inside: [10, 50] x [10, 50]
        // Actually use symmetric square [0, 100]^2 with centered hole [40, 60]^2:
        // Largest inscribed circle fits in any corner quadrant [0, 40] x [0, 100] etc.,
        // specifically circle of radius 20? Wait: corner square [0, 40]^2 isn't bounded on two
        // sides; a circle centered at (70, 70) has distance 30 to x=100, y=100, and distance
        // sqrt(10^2+10^2) = 14.14 to hole corner (60, 60). The exact max radius is at
        // (100-r, 100-r) equidistant from (60, 60): (40-r)^2*2 = r^2 => r = 40*(2 - sqrt(2)) ≈ 23.4314575!
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(100.0, 0.0),
                CoordinateXY::new(100.0, 100.0),
                CoordinateXY::new(0.0, 100.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(40.0, 40.0),
                CoordinateXY::new(60.0, 40.0),
                CoordinateXY::new(60.0, 60.0),
                CoordinateXY::new(40.0, 60.0),
                CoordinateXY::new(40.0, 40.0),
            ]))
            .unwrap();
        let poly_hole: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();

        let tol = 0.01;
        let expected_r = 40.0 * (2.0 - 2.0_f64.sqrt());
        let line = MaximumInscribedCircle::get_radius_line_of(&poly_hole, tol).unwrap();
        let c = line.coordinates_ro().get_xy(0);
        let r_pt = line.coordinates_ro().get_xy(1);
        let radius = c.distance(&r_pt);
        assert!(
            (radius - expected_r).abs() <= tol,
            "got radius={radius}, expected={expected_r}"
        );

        // is_radius_within checks
        assert!(MaximumInscribedCircle::is_radius_within_of(&poly_hole, 24.0).unwrap());
        assert!(!MaximumInscribedCircle::is_radius_within_of(&poly_hole, 23.0).unwrap());
        assert!(!MaximumInscribedCircle::is_radius_within_of(&poly_hole, 0.0).unwrap());
        assert!(MaximumInscribedCircle::is_radius_within_of(&poly_hole, -1.0).is_err());

        // MultiPolygon: picks the larger component ([200, 220]^2 has radius 10 vs [0, 4]^2 radius 2)
        let small = poly_from_coords(
            &gf,
            &[(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0), (0.0, 0.0)],
        );
        let big = poly_from_coords(
            &gf,
            &[
                (200.0, 200.0),
                (220.0, 200.0),
                (220.0, 220.0),
                (200.0, 220.0),
                (200.0, 200.0),
            ],
        );
        let mpoly: Geometry = gf.create_multi_polygon(vec![small, big]).into();
        let mp_line = MaximumInscribedCircle::get_radius_line_of(&mpoly, 0.01).unwrap();
        let mp_c = mp_line.coordinates_ro().get_xy(0);
        let mp_r = mp_c.distance(&mp_line.coordinates_ro().get_xy(1));
        assert!((mp_c.x - 210.0).abs() <= 0.02);
        assert!((mp_c.y - 210.0).abs() <= 0.02);
        assert!((mp_r - 10.0).abs() <= 0.02);
    }

    #[test]
    fn mic_validation_flat_and_error_cases() {
        let gf = GeometryFactory::new();

        // Flat / zero-area polygon returns first coordinate with zero radius
        let flat: Geometry =
            poly_from_coords(&gf, &[(1.0, 2.0), (5.0, 2.0), (9.0, 2.0), (1.0, 2.0)]).into();
        let line = MaximumInscribedCircle::get_radius_line_of(&flat, 0.01).unwrap();
        assert_eq!(line.coordinates_ro().get_xy(0), CoordinateXY::new(1.0, 2.0));
        assert_eq!(line.coordinates_ro().get_xy(1), CoordinateXY::new(1.0, 2.0));

        // Non-polygonal input -> IllegalArgument
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        assert!(MaximumInscribedCircle::new(&pt, 0.1).is_err());

        // Empty polygon -> IllegalArgument
        let empty: Geometry = gf.create_empty_polygon(false, false).into();
        assert!(MaximumInscribedCircle::new(&empty, 0.1).is_err());

        // Non-positive tolerance on non-exact polygon (pentagon) -> IllegalArgument
        let pent: Geometry = poly_from_coords(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (12.0, 6.0),
                (5.0, 11.0),
                (-2.0, 6.0),
                (0.0, 0.0),
            ],
        )
        .into();
        assert!(MaximumInscribedCircle::get_center_of(&pent, 0.0).is_err());
        assert!(MaximumInscribedCircle::get_center_of(&pent, -1.0).is_err());
        assert!(MaximumInscribedCircle::get_center_of(&pent, f64::NAN).is_err());

        // compute_maximum_iterations handles zero/infinite/negative safely
        assert!(MaximumInscribedCircle::compute_maximum_iterations(&pent, 0.1) >= 4000);
        assert_eq!(
            MaximumInscribedCircle::compute_maximum_iterations(&pent, 0.0),
            4000
        );
        assert_eq!(
            MaximumInscribedCircle::compute_maximum_iterations(&pent, -1.0),
            4000
        );
    }
}
