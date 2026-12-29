//! Largest Empty Circle construction (`geos::algorithm::construct::LargestEmptyCircle`)
//! matching GEOS 3.15.1 (`include/geos/algorithm/construct/LargestEmptyCircle.h` and
//! `src/algorithm/construct/LargestEmptyCircle.cpp`).

use std::cmp::Ordering;
use std::collections::BinaryHeap;

use crate::core::{CoordinateSequence, CoordinateXY, Envelope, GeosError, GeosResult, Location};
use crate::geom::{Geometry, GeometryFactory, GeometryRef, LineString, Point};

use crate::algorithm::centroid::Centroid;
use crate::algorithm::construct::{IndexedDistanceToPoint, MaximumInscribedCircle};
use crate::algorithm::convex_hull::ConvexHull;
use crate::algorithm::distance::IndexedFacetDistance;
use crate::algorithm::locate::{IndexedPointInAreaLocator, PointOnGeometryLocator};

/// Priority-queue search cell used by [`LargestEmptyCircle`].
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
    fn new(x: f64, y: f64, h_size: f64, distance_to_constraints: f64) -> Self {
        Self {
            x,
            y,
            h_size,
            distance: distance_to_constraints,
            max_dist: distance_to_constraints + (h_size * Self::SQRT2),
        }
    }

    #[inline]
    fn is_fully_outside(&self) -> bool {
        self.max_dist < 0.0
    }

    #[inline]
    fn is_outside(&self) -> bool {
        self.distance < 0.0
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

/// Constructs the Largest Empty Circle (LEC) for a set of obstacle geometries, up to a
/// specified distance tolerance (`geos::algorithm::construct::LargestEmptyCircle`).
///
/// The LEC is the largest circle whose interior does not intersect any obstacle and whose
/// center lies within a polygonal boundary. If no boundary is supplied (or if the supplied
/// boundary is empty), the convex hull of the obstacles is used as the boundary.
///
/// The obstacles may be any combination of point, lineal, and polygonal geometries.
#[derive(Debug)]
pub struct LargestEmptyCircle<'a> {
    tolerance: f64,
    obstacles: &'a Geometry,
    boundary: Geometry,
    factory: GeometryFactory,
    grid_env: Envelope,
    done: bool,
    boundary_pt_locator: Option<IndexedPointInAreaLocator>,
    obstacle_distance: IndexedDistanceToPoint,
    boundary_distance: Option<IndexedFacetDistance>,
    center_pt: CoordinateXY,
    radius_pt: CoordinateXY,
}

impl<'a> LargestEmptyCircle<'a> {
    /// Creates a new `LargestEmptyCircle` construction whose circle center lies within the
    /// convex hull of `obstacles`.
    ///
    /// Returns [`GeosError::IllegalArgument`] if `obstacles` is empty, or
    /// [`GeosError::UnsupportedOperation`] if `obstacles` contains curved geometry types.
    #[inline]
    pub fn new(obstacles: &'a Geometry, tolerance: f64) -> GeosResult<Self> {
        Self::with_boundary(obstacles, None, tolerance)
    }

    /// Creates a new `LargestEmptyCircle` construction interior-disjoint from `obstacles`
    /// with its center constrained to lie within `boundary`.
    ///
    /// If `boundary` is `None` or empty, the convex hull of `obstacles` is used as the
    /// boundary.
    pub fn with_boundary(
        obstacles: &'a Geometry,
        boundary: Option<&Geometry>,
        tolerance: f64,
    ) -> GeosResult<Self> {
        if obstacles.is_empty() {
            return Err(GeosError::illegal_argument(
                "Empty obstacles geometry is not supported",
            ));
        }

        let obstacle_distance = IndexedDistanceToPoint::new(obstacles)?;
        let owned_boundary = match boundary {
            Some(b) if !b.is_empty() => b.clone(),
            _ => ConvexHull::compute(obstacles)?,
        };

        Ok(Self {
            tolerance,
            obstacles,
            boundary: owned_boundary,
            factory: obstacles.factory(),
            grid_env: Envelope::NULL,
            done: false,
            boundary_pt_locator: None,
            obstacle_distance,
            boundary_distance: None,
            center_pt: CoordinateXY::NULL,
            radius_pt: CoordinateXY::NULL,
        })
    }

    /// Computes the center [`Point`] of the Largest Empty Circle within the convex hull of
    /// `obstacles` (`LargestEmptyCircle::getCenter(const Geometry*, double)`).
    pub fn get_center_of(obstacles: &'a Geometry, tolerance: f64) -> GeosResult<Point> {
        let mut lec = Self::new(obstacles, tolerance)?;
        lec.get_center()
    }

    /// Computes the center [`Point`] of the Largest Empty Circle for `obstacles` constrained
    /// by an optional polygonal `boundary`.
    pub fn get_center_with_boundary(
        obstacles: &'a Geometry,
        boundary: Option<&Geometry>,
        tolerance: f64,
    ) -> GeosResult<Point> {
        let mut lec = Self::with_boundary(obstacles, boundary, tolerance)?;
        lec.get_center()
    }

    /// Computes a 2-point radius [`LineString`] `[center, radius_point]` of the Largest Empty
    /// Circle within the convex hull of `obstacles`
    /// (`LargestEmptyCircle::getRadiusLine(const Geometry*, double)`).
    pub fn get_radius_line_of(obstacles: &'a Geometry, tolerance: f64) -> GeosResult<LineString> {
        let mut lec = Self::new(obstacles, tolerance)?;
        lec.get_radius_line()
    }

    /// Computes a 2-point radius [`LineString`] `[center, radius_point]` of the Largest Empty
    /// Circle for `obstacles` constrained by an optional polygonal `boundary`.
    pub fn get_radius_line_with_boundary(
        obstacles: &'a Geometry,
        boundary: Option<&Geometry>,
        tolerance: f64,
    ) -> GeosResult<LineString> {
        let mut lec = Self::with_boundary(obstacles, boundary, tolerance)?;
        lec.get_radius_line()
    }

    /// Returns the center [`Point`] of the Largest Empty Circle.
    pub fn get_center(&mut self) -> GeosResult<Point> {
        self.compute()?;
        Ok(self.factory.create_point_xy(self.center_pt))
    }

    /// Returns the obstacle [`Point`] defining the radius of the Largest Empty Circle.
    pub fn get_radius_point(&mut self) -> GeosResult<Point> {
        self.compute()?;
        Ok(self.factory.create_point_xy(self.radius_pt))
    }

    /// Returns a 2-point [`LineString`] from the circle center to the nearest obstacle point.
    pub fn get_radius_line(&mut self) -> GeosResult<LineString> {
        self.compute()?;
        let cs = CoordinateSequence::from_xy(&[self.center_pt, self.radius_pt]);
        self.factory.create_line_string(cs)
    }

    // ------------------------------------------------------------------------
    // Internal implementation
    // ------------------------------------------------------------------------

    fn init_boundary(&mut self) -> GeosResult<()> {
        self.grid_env = *self.boundary.envelope_internal();
        // If boundary does not enclose an area, cannot create a point-in-area locator
        if self.boundary.dimension().as_i32() >= 2 {
            self.boundary_pt_locator = Some(IndexedPointInAreaLocator::new(&self.boundary)?);
            self.boundary_distance = Some(IndexedFacetDistance::new(&self.boundary)?);
        }
        Ok(())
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

        // Collapsed geometries just end up using the centroid as the answer
        if cell_size == 0.0 {
            return Ok(());
        }

        if let Some(c) = env.centre() {
            let dist = self.distance_to_constraints_xy(c.x, c.y)?;
            cell_queue.push(Cell::new(c.x, c.y, h_side, dist));
        }
        Ok(())
    }

    fn may_contain_circle_center(&self, cell: &Cell, farthest_cell: &Cell) -> bool {
        // Every point in the cell lies outside the boundary
        if cell.is_fully_outside() {
            return false;
        }

        // The cell center is outside, but the cell overlaps the boundary
        if cell.is_outside() {
            return cell.max_distance() > self.tolerance;
        }

        // Cell center is inside the boundary; refine if potential increase exceeds tolerance
        let potential_increase = cell.max_distance() - farthest_cell.distance();
        potential_increase > self.tolerance
    }

    fn distance_to_constraints(&self, c: CoordinateXY) -> GeosResult<f64> {
        let is_outside = self
            .boundary_pt_locator
            .as_ref()
            .is_some_and(|loc| loc.locate(&c) == Location::Exterior);
        let pt = self.factory.create_point_xy(c);
        if is_outside {
            let boundary_dist = self
                .boundary_distance
                .as_ref()
                .ok_or_else(|| GeosError::illegal_state("Missing boundary distance index"))?
                .distance_ref(GeometryRef::Point(&pt))?;
            return Ok(-boundary_dist);
        }
        self.obstacle_distance.distance(&pt)
    }

    #[inline]
    fn distance_to_constraints_xy(&self, x: f64, y: f64) -> GeosResult<f64> {
        self.distance_to_constraints(CoordinateXY::new(x, y))
    }

    fn create_centroid_cell(&self, geom: &Geometry) -> GeosResult<Cell> {
        let c = Centroid::geometry_centroid_coord(geom)?.ok_or_else(|| {
            GeosError::illegal_state("Centroid of non-empty obstacles geometry is empty")
        })?;
        let dist = self.distance_to_constraints(c)?;
        Ok(Cell::new(c.x, c.y, 0.0, dist))
    }

    fn compute(&mut self) -> GeosResult<()> {
        if self.done {
            return Ok(());
        }

        self.init_boundary()?;

        // If pt_locator is not present then result is degenerate (zero-radius circle)
        if self.boundary_pt_locator.is_none() {
            let pt = self.obstacles.coordinate().ok_or_else(|| {
                GeosError::illegal_state("Non-empty obstacles geometry has no coordinates")
            })?;
            self.center_pt = pt;
            self.radius_pt = pt;
            self.done = true;
            return Ok(());
        }

        // Priority queue of cells, ordered by decreasing max_distance from constraints
        let mut cell_queue = BinaryHeap::new();
        self.create_initial_grid(&self.grid_env, &mut cell_queue)?;

        let mut farthest_cell = self.create_centroid_cell(self.obstacles)?;

        // Branch-and-bound search over cell space
        let max_iter =
            MaximumInscribedCircle::compute_maximum_iterations(&self.boundary, self.tolerance);
        let mut iteration_count = 0usize;

        while let Some(cell) = cell_queue.pop() {
            if iteration_count >= max_iter {
                break;
            }
            iteration_count += 1;

            // Update the center cell if the candidate is further from the constraints
            if cell.distance() > farthest_cell.distance() {
                farthest_cell = cell;
            }

            // Refine cell if it may contain a better approximation to the LEC center
            if self.may_contain_circle_center(&cell, &farthest_cell) {
                let h2 = cell.h_size() / 2.0;
                let x = cell.x();
                let y = cell.y();

                cell_queue.push(Cell::new(
                    x - h2,
                    y - h2,
                    h2,
                    self.distance_to_constraints_xy(x - h2, y - h2)?,
                ));
                cell_queue.push(Cell::new(
                    x + h2,
                    y - h2,
                    h2,
                    self.distance_to_constraints_xy(x + h2, y - h2)?,
                ));
                cell_queue.push(Cell::new(
                    x - h2,
                    y + h2,
                    h2,
                    self.distance_to_constraints_xy(x - h2, y + h2)?,
                ));
                cell_queue.push(Cell::new(
                    x + h2,
                    y + h2,
                    h2,
                    self.distance_to_constraints_xy(x + h2, y + h2)?,
                ));
            }
        }

        // The farthest cell is the best approximation to the LEC center
        self.center_pt = CoordinateXY::new(farthest_cell.x(), farthest_cell.y());

        // Compute nearest point on obstacles defining the radius
        let center_point = self.factory.create_point_xy(self.center_pt);
        let nearest_pts = self.obstacle_distance.nearest_points(&center_point)?;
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
    fn lec_point_obstacles_default_convex_hull_boundary() {
        let gf = GeometryFactory::new();

        // 4 corners of [0, 10]^2 -> LEC center = (5, 5), radius = sqrt(50)
        let obstacles: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(0.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(10.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(10.0, 10.0)),
                gf.create_point_xy(CoordinateXY::new(0.0, 10.0)),
            ])
            .into();

        let tol = 0.001;
        let line = LargestEmptyCircle::get_radius_line_of(&obstacles, tol).unwrap();
        assert_eq!(line.num_points(), 2);
        let c = line.coordinates_ro().get_xy(0);
        let r_pt = line.coordinates_ro().get_xy(1);
        let expected_r = 50.0_f64.sqrt();
        assert!((c.x - 5.0).abs() <= tol);
        assert!((c.y - 5.0).abs() <= tol);
        assert!((c.distance(&r_pt) - expected_r).abs() <= tol);
    }

    #[test]
    fn lec_explicit_boundary_and_polygonal_obstacles() {
        let gf = GeometryFactory::new();

        // Single obstacle at (0, 0) with disjoint boundary [10, 20] x [10, 20]
        // Farthest point in boundary from (0, 0) is (20, 20), distance = sqrt(800)
        let obstacle: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        let boundary: Geometry = poly_from_coords(
            &gf,
            &[
                (10.0, 10.0),
                (20.0, 10.0),
                (20.0, 20.0),
                (10.0, 20.0),
                (10.0, 10.0),
            ],
        )
        .into();

        let tol = 0.01;
        let line =
            LargestEmptyCircle::get_radius_line_with_boundary(&obstacle, Some(&boundary), tol)
                .unwrap();
        let c = line.coordinates_ro().get_xy(0);
        let r_pt = line.coordinates_ro().get_xy(1);
        assert_eq!(r_pt, CoordinateXY::new(0.0, 0.0));
        assert!((c.x - 20.0).abs() <= 0.02);
        assert!((c.y - 20.0).abs() <= 0.02);
        assert!((c.distance(&r_pt) - 800.0_f64.sqrt()).abs() <= 0.02);

        // Polygonal obstacle covering left half [0, 6] x [0, 10] inside boundary [0, 10] x [0, 10]:
        // Farthest center in boundary from obstacle polygon is on x=10, distance = 4.0
        let obs_poly: Geometry = poly_from_coords(
            &gf,
            &[(0.0, 0.0), (6.0, 0.0), (6.0, 10.0), (0.0, 10.0), (0.0, 0.0)],
        )
        .into();
        let bnd_poly: Geometry = poly_from_coords(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
        )
        .into();

        let mut lec = LargestEmptyCircle::with_boundary(&obs_poly, Some(&bnd_poly), tol).unwrap();
        let center = lec.get_center().unwrap().coordinate().unwrap();
        let rpt = lec.get_radius_point().unwrap().coordinate().unwrap();
        assert!((center.x - 10.0).abs() <= 0.02);
        assert!((center.distance(&rpt) - 4.0).abs() <= 0.02);
    }

    #[test]
    fn lec_degenerate_empty_boundary_fallback_and_errors() {
        let gf = GeometryFactory::new();

        // Degenerate collinear obstacles without explicit boundary -> 1D convex hull -> zero radius
        let line_obs: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 2.0),
                CoordinateXY::new(9.0, 2.0),
            ]))
            .unwrap()
            .into();
        let deg_line = LargestEmptyCircle::get_radius_line_of(&line_obs, 0.01).unwrap();
        assert_eq!(
            deg_line.coordinates_ro().get_xy(0),
            CoordinateXY::new(1.0, 2.0)
        );
        assert_eq!(
            deg_line.coordinates_ro().get_xy(1),
            CoordinateXY::new(1.0, 2.0)
        );

        // Empty boundary falls back to convex hull of obstacles
        let sq_pts: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(0.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(10.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(10.0, 10.0)),
                gf.create_point_xy(CoordinateXY::new(0.0, 10.0)),
            ])
            .into();
        let empty_bnd: Geometry = gf.create_empty_polygon(false, false).into();
        let c = LargestEmptyCircle::get_center_with_boundary(&sq_pts, Some(&empty_bnd), 0.01)
            .unwrap()
            .coordinate()
            .unwrap();
        assert!((c.x - 5.0).abs() <= 0.02);
        assert!((c.y - 5.0).abs() <= 0.02);

        // Empty obstacles -> IllegalArgument
        let empty_obs: Geometry = gf.create_empty_point(false, false).into();
        assert!(LargestEmptyCircle::new(&empty_obs, 0.1).is_err());

        // Curved obstacles -> UnsupportedOperation
        let curved: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert!(LargestEmptyCircle::new(&curved, 0.1).is_err());
    }
}
