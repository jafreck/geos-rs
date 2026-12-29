//! Overlay result validation utilities matching GEOS 3.15.1:
//! - [`FuzzyPointLocator`] (`include/geos/operation/overlay/validate/FuzzyPointLocator.h/.cpp`)
//! - [`OffsetPointGenerator`] (`include/geos/operation/overlay/validate/OffsetPointGenerator.h/.cpp`)
//! - [`OverlayResultValidator`] (`include/geos/operation/overlay/validate/OverlayResultValidator.h/.cpp`)

use crate::algorithm::{BoundaryOp, DistanceOp, PointLocator};
use crate::core::{BoundaryNodeRule, Coordinate, Dimension, GeosResult, Location};
use crate::geom::{Geometry, LinearComponentExtracter};

use crate::overlay::overlayng::engine::OverlayNG;
use crate::overlay::overlayng::label::OverlayOpCode;
use crate::overlay::snap::GeometrySnapper;

// ============================================================================
// FuzzyPointLocator
// ============================================================================

/// Finds the most likely [`Location`] of a point relative to the polygonal
/// components of a geometry using a boundary distance tolerance
/// (`geos::operation::overlay::validate::FuzzyPointLocator`).
///
/// Points within `tolerance` of the polygonal boundary are classified as
/// [`Location::Boundary`]; otherwise exact point location is used.
#[derive(Debug, Clone)]
pub struct FuzzyPointLocator<'a> {
    g: &'a Geometry,
    tolerance: f64,
    pt_locator: PointLocator,
    linework: Geometry,
}

impl<'a> FuzzyPointLocator<'a> {
    /// Creates a new `FuzzyPointLocator` for `geom` with boundary distance `tolerance`.
    pub fn new(geom: &'a Geometry, tolerance: f64) -> GeosResult<Self> {
        let linework = Self::extract_line_work(geom)?;
        Ok(Self {
            g: geom,
            tolerance,
            pt_locator: PointLocator::new(),
            linework,
        })
    }

    /// Computes the fuzzy [`Location`] of `pt` relative to the geometry
    /// (`FuzzyPointLocator::getLocation`).
    pub fn get_location(&self, pt: &Coordinate) -> Location {
        let point: Geometry = self.g.factory().create_point_xyz(*pt).into();
        let dist = DistanceOp::distance_between(&self.linework, &point);

        if dist < self.tolerance {
            return Location::Boundary;
        }

        self.pt_locator.locate(pt, self.g)
    }

    /// Extracts boundary linework for all polygonal components of `geom`.
    fn extract_line_work(geom: &Geometry) -> GeosResult<Geometry> {
        let mut line_geoms = Vec::new();
        for i in 0..geom.num_geometries() {
            if let Some(g_comp) = geom.geometry_n(i) {
                if g_comp.dimension() == Dimension::A {
                    let bnd =
                        BoundaryOp::from_ref(g_comp, BoundaryNodeRule::Mod2).get_boundary()?;
                    line_geoms.push(bnd);
                }
            }
        }
        geom.factory().build_geometry(line_geoms)
    }
}

// ============================================================================
// OffsetPointGenerator
// ============================================================================

/// Generates points offset from both sides of all line segments in a geometry
/// (`geos::operation::overlay::validate::OffsetPointGenerator`).
#[derive(Debug, Clone, Copy)]
pub struct OffsetPointGenerator<'a> {
    g: &'a Geometry,
    offset_distance: f64,
}

impl<'a> OffsetPointGenerator<'a> {
    /// Creates a new `OffsetPointGenerator` for `geom` with perpendicular `offset`.
    #[inline]
    pub const fn new(geom: &'a Geometry, offset: f64) -> Self {
        Self {
            g: geom,
            offset_distance: offset,
        }
    }

    /// Computes and returns the offset test coordinates (`OffsetPointGenerator::getPoints`).
    pub fn get_points(&self) -> Vec<Coordinate> {
        let mut offset_pts = Vec::new();
        let lines = LinearComponentExtracter::extract(self.g.as_ref());

        for line in lines {
            let pts = line.coordinates_ro();
            if pts.len() < 2 {
                continue;
            }
            for i in 0..(pts.len() - 1) {
                self.compute_offsets(&pts.get_xyz(i), &pts.get_xyz(i + 1), &mut offset_pts);
            }
        }

        offset_pts
    }

    fn compute_offsets(&self, p0: &Coordinate, p1: &Coordinate, out: &mut Vec<Coordinate>) {
        let dx = p1.x - p0.x;
        let dy = p1.y - p0.y;
        let len = (dx * dx + dy * dy).sqrt();

        let ux = self.offset_distance * dx / len;
        let uy = self.offset_distance * dy / len;

        let mid_x = (p1.x + p0.x) / 2.0;
        let mid_y = (p1.y + p0.y) / 2.0;

        out.push(Coordinate::new(mid_x - uy, mid_y + ux));
        out.push(Coordinate::new(mid_x + uy, mid_y - ux));
    }
}

// ============================================================================
// OverlayResultValidator
// ============================================================================

/// Validates that the result of a polygonal overlay operation is geometrically
/// consistent within a heuristic boundary tolerance
/// (`geos::operation::overlay::validate::OverlayResultValidator`).
#[derive(Debug, Clone)]
pub struct OverlayResultValidator<'a> {
    boundary_distance_tolerance: f64,
    g0: &'a Geometry,
    g1: &'a Geometry,
    gres: &'a Geometry,
    fpl0: FuzzyPointLocator<'a>,
    fpl1: FuzzyPointLocator<'a>,
    fplres: FuzzyPointLocator<'a>,
    invalid_location: Coordinate,
    test_coords: Vec<Coordinate>,
}

impl<'a> OverlayResultValidator<'a> {
    /// Static convenience method validating `result` for `op_code(geom0, geom1)`
    /// (`OverlayResultValidator::isValid(geom0, geom1, opCode, result)`).
    pub fn validate(
        geom0: &Geometry,
        geom1: &Geometry,
        op_code: OverlayOpCode,
        result: &Geometry,
    ) -> GeosResult<bool> {
        let mut validator = OverlayResultValidator::new(geom0, geom1, result)?;
        Ok(validator.is_valid(op_code))
    }

    /// Creates a new `OverlayResultValidator` for `(geom0, geom1, result)`.
    pub fn new(geom0: &'a Geometry, geom1: &'a Geometry, result: &'a Geometry) -> GeosResult<Self> {
        let boundary_distance_tolerance = Self::compute_boundary_distance_tolerance(geom0, geom1);
        let fpl0 = FuzzyPointLocator::new(geom0, boundary_distance_tolerance)?;
        let fpl1 = FuzzyPointLocator::new(geom1, boundary_distance_tolerance)?;
        let fplres = FuzzyPointLocator::new(result, boundary_distance_tolerance)?;

        Ok(Self {
            boundary_distance_tolerance,
            g0: geom0,
            g1: geom1,
            gres: result,
            fpl0,
            fpl1,
            fplres,
            invalid_location: Coordinate::default(),
            test_coords: Vec::new(),
        })
    }

    /// Runs the heuristic validation check for `op_code`
    /// (`OverlayResultValidator::isValid(int)`).
    pub fn is_valid(&mut self, op_code: OverlayOpCode) -> bool {
        self.add_test_pts(self.g0);
        self.add_test_pts(self.g1);
        self.add_test_pts(self.gres);

        self.test_valid(op_code)
    }

    /// Returns the coordinate where validation failed (or default `(0, 0)` if valid)
    /// (`OverlayResultValidator::getInvalidLocation`).
    #[inline]
    pub const fn invalid_location(&self) -> &Coordinate {
        &self.invalid_location
    }

    fn add_test_pts(&mut self, g: &Geometry) {
        let pt_gen = OffsetPointGenerator::new(g, 5.0 * self.boundary_distance_tolerance);
        self.test_coords.extend(pt_gen.get_points());
    }

    fn test_valid(&mut self, op_code: OverlayOpCode) -> bool {
        for i in 0..self.test_coords.len() {
            let pt = self.test_coords[i];
            if !self.test_valid_point(op_code, &pt) {
                self.invalid_location = pt;
                return false;
            }
        }
        true
    }

    fn test_valid_point(&self, op_code: OverlayOpCode, pt: &Coordinate) -> bool {
        let loc = [
            self.fpl0.get_location(pt),
            self.fpl1.get_location(pt),
            self.fplres.get_location(pt),
        ];

        // If any location is on the Boundary, cannot deduce anything
        if loc.contains(&Location::Boundary) {
            return true;
        }

        Self::is_valid_result(op_code, loc)
    }

    #[inline]
    fn is_valid_result(op_code: OverlayOpCode, location: [Location; 3]) -> bool {
        let expected_interior = OverlayNG::is_result_of_op(op_code, location[0], location[1]);
        let result_in_interior = location[2] == Location::Interior;
        !(expected_interior ^ result_in_interior)
    }

    fn compute_boundary_distance_tolerance(g0: &Geometry, g1: &Geometry) -> f64 {
        GeometrySnapper::compute_size_based_snap_tolerance(g0)
            .min(GeometrySnapper::compute_size_based_snap_tolerance(g1))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::GeometryFactory;

    fn square(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Geometry {
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
            CoordinateXY::new(x0, y0),
            CoordinateXY::new(x0, y1),
            CoordinateXY::new(x1, y1),
            CoordinateXY::new(x1, y0),
            CoordinateXY::new(x0, y0),
        ]))
        .unwrap()
        .into()
    }

    #[test]
    fn fuzzy_point_locator_classifies_interior_boundary_and_exterior() {
        let gf = GeometryFactory::new();
        let poly = square(&gf, 0.0, 0.0, 10.0, 10.0);
        let fpl = FuzzyPointLocator::new(&poly, 0.01).unwrap();

        assert_eq!(
            fpl.get_location(&Coordinate::new(5.0, 5.0)),
            Location::Interior
        );
        assert_eq!(
            fpl.get_location(&Coordinate::new(0.005, 5.0)),
            Location::Boundary
        );
        assert_eq!(
            fpl.get_location(&Coordinate::new(-0.005, 5.0)),
            Location::Boundary
        );
        assert_eq!(
            fpl.get_location(&Coordinate::new(15.0, 5.0)),
            Location::Exterior
        );

        // Empty polygon has no boundary linework -> always Exterior
        let empty: Geometry = gf.create_empty_polygon(false, false).into();
        let fpl_empty = FuzzyPointLocator::new(&empty, 0.01).unwrap();
        assert_eq!(
            fpl_empty.get_location(&Coordinate::new(5.0, 5.0)),
            Location::Exterior
        );
    }

    #[test]
    fn offset_point_generator_produces_left_and_right_offsets() {
        let gf = GeometryFactory::new();
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap()
            .into();
        let gen = OffsetPointGenerator::new(&line, 1.0);
        let pts = gen.get_points();
        assert_eq!(pts.len(), 2);
        assert_eq!(pts[0], Coordinate::new(5.0, 1.0));
        assert_eq!(pts[1], Coordinate::new(5.0, -1.0));
    }

    #[test]
    fn overlay_result_validator_accepts_valid_and_rejects_wrong_results() {
        let gf = GeometryFactory::new();
        let a = square(&gf, 0.0, 0.0, 10.0, 10.0);
        let b = square(&gf, 5.0, 5.0, 15.0, 15.0);

        for op in [
            OverlayOpCode::Intersection,
            OverlayOpCode::Union,
            OverlayOpCode::Difference,
            OverlayOpCode::SymDifference,
        ] {
            let res = OverlayNG::overlay(&a, &b, op).unwrap();
            assert!(
                OverlayResultValidator::validate(&a, &b, op, &res).unwrap(),
                "expected valid result for {op:?}"
            );
        }

        // Wrong result (passing union as intersection) must be rejected with witness location
        let wrong_res = OverlayNG::overlay(&a, &b, OverlayOpCode::Union).unwrap();
        let mut validator = OverlayResultValidator::new(&a, &b, &wrong_res).unwrap();
        assert!(!validator.is_valid(OverlayOpCode::Intersection));
        let loc = validator.invalid_location();
        assert!(loc.x.is_finite() && loc.y.is_finite());

        // Passing empty polygon as intersection of asymmetrically overlapping squares must fail
        let c = square(&gf, 3.0, 3.0, 13.0, 13.0);
        let empty: Geometry = gf.create_empty_polygon(false, false).into();
        assert!(
            !OverlayResultValidator::validate(&a, &c, OverlayOpCode::Intersection, &empty).unwrap()
        );

        // Polygon with interior hole: hole interior is Exterior, hole boundary is Boundary
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(20.0, 0.0),
                CoordinateXY::new(20.0, 20.0),
                CoordinateXY::new(0.0, 20.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 5.0),
                CoordinateXY::new(5.0, 15.0),
                CoordinateXY::new(15.0, 15.0),
                CoordinateXY::new(15.0, 5.0),
                CoordinateXY::new(5.0, 5.0),
            ]))
            .unwrap();
        let donut: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();
        let fpl_donut = FuzzyPointLocator::new(&donut, 0.01).unwrap();
        assert_eq!(
            fpl_donut.get_location(&Coordinate::new(10.0, 10.0)),
            Location::Exterior
        );
        assert_eq!(
            fpl_donut.get_location(&Coordinate::new(5.005, 10.0)),
            Location::Boundary
        );
        assert_eq!(
            fpl_donut.get_location(&Coordinate::new(2.0, 2.0)),
            Location::Interior
        );
        let diff_donut = OverlayNG::overlay(&donut, &b, OverlayOpCode::Difference).unwrap();
        assert!(OverlayResultValidator::validate(
            &donut,
            &b,
            OverlayOpCode::Difference,
            &diff_donut
        )
        .unwrap());
    }
}
