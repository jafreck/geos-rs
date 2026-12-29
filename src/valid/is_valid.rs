//! OGC geometry validity checking (`geos::operation::valid::IsValidOp`) matching GEOS 3.15.1
//! (`include/geos/operation/valid/IsValidOp.h` and `src/operation/valid/IsValidOp.cpp`).

use crate::core::{Coord, CoordinateSequence, CoordinateXY, GeosError, GeosResult};
use crate::geom::{
    Geometry, GeometryCollection, GeometryRef, LineString, LinearRing, MultiLineString, MultiPoint,
    MultiPolygon, Point, Polygon,
};

use crate::valid::error::{TopologyValidationError, TopologyValidationErrorType};
use crate::valid::nested_testers::{IndexedNestedHoleTester, IndexedNestedPolygonTester};
use crate::valid::polygon_topology::PolygonTopologyAnalyzer;

/// Implements OGC Simple Features geometry validity checking (`geos::operation::valid::IsValidOp`).
///
/// Validates all linear/polygonal/puntal geometry types with exact GEOS 3.15.1 error codes,
/// diagnostic messages, and witness error coordinates. Empty geometries (including empty curved
/// geometries) are always valid; non-empty curved geometries return
/// [`GeosError::UnsupportedOperation`].
#[derive(Debug, Clone)]
pub struct IsValidOp<'a> {
    input_geometry: GeometryRef<'a>,
    is_inverted_ring_valid: bool,
    valid_err: Option<TopologyValidationError>,
}

impl<'a> IsValidOp<'a> {
    const MIN_SIZE_LINESTRING: usize = 2;
    const MIN_SIZE_RING: usize = 4;

    /// Creates a new validator for a borrowed geometry (`IsValidOp(const Geometry*)`).
    #[inline]
    pub const fn new(input_geometry: GeometryRef<'a>) -> Self {
        Self {
            input_geometry,
            is_inverted_ring_valid: false,
            valid_err: None,
        }
    }

    /// Creates a new validator for an owned [`Geometry`] reference.
    #[inline]
    pub const fn from_geometry(input_geometry: &'a Geometry) -> Self {
        Self::new(input_geometry.as_ref())
    }

    /// Sets whether polygons using self-touching rings to form holes (the ESRI SDE model)
    /// are reported as valid (`IsValidOp::setSelfTouchingRingFormingHoleValid`).
    ///
    /// Self-touching rings that disconnect the polygon interior remain invalid regardless
    /// of this setting. Default is `false` (strict OGC SFS semantics).
    #[inline]
    pub fn set_self_touching_ring_forming_hole_valid(&mut self, is_valid: bool) {
        self.is_inverted_ring_valid = is_valid;
    }

    /// Builder-style configuration for [`Self::set_self_touching_ring_forming_hole_valid`].
    #[inline]
    pub const fn with_self_touching_ring_forming_hole_valid(mut self, is_valid: bool) -> Self {
        self.is_inverted_ring_valid = is_valid;
        self
    }

    /// Returns whether self-touching rings forming holes are currently allowed.
    #[inline]
    pub const fn is_self_touching_ring_forming_hole_valid(&self) -> bool {
        self.is_inverted_ring_valid
    }

    /// Tests whether a coordinate is valid for processing (`IsValidOp::isValid(const CoordinateXY*)`).
    ///
    /// Coordinates are valid iff both `x` and `y` ordinates are finite.
    #[inline]
    pub fn is_valid_coord(coord: &impl Coord) -> bool {
        coord.x().is_finite() && coord.y().is_finite()
    }

    /// Convenience helper testing whether `geom` is valid under strict OGC SFS semantics.
    #[inline]
    pub fn check_valid(geom: &Geometry) -> GeosResult<bool> {
        IsValidOp::check_valid_ref(geom.as_ref())
    }

    /// Convenience helper testing whether borrowed geometry `geom` is valid under strict OGC SFS semantics.
    #[inline]
    pub fn check_valid_ref(geom: GeometryRef<'_>) -> GeosResult<bool> {
        IsValidOp::new(geom).is_valid()
    }

    /// Convenience helper returning the [`TopologyValidationError`] if `geom` is invalid, or `None` if valid.
    #[inline]
    pub fn validate(geom: &Geometry) -> GeosResult<Option<TopologyValidationError>> {
        IsValidOp::validate_ref(geom.as_ref())
    }

    /// Convenience helper returning the [`TopologyValidationError`] if borrowed geometry `geom`
    /// is invalid, or `None` if valid.
    #[inline]
    pub fn validate_ref(geom: GeometryRef<'_>) -> GeosResult<Option<TopologyValidationError>> {
        let mut op = IsValidOp::new(geom);
        Ok(op.validation_error()?.copied())
    }

    /// Tests the validity of the input geometry (`IsValidOp::isValid`).
    #[inline]
    pub fn is_valid(&mut self) -> GeosResult<bool> {
        self.is_valid_geometry(self.input_geometry)
    }

    /// Computes validity and returns the [`TopologyValidationError`] if the geometry is invalid,
    /// or `None` if it is valid (`IsValidOp::getValidationError`).
    #[inline]
    pub fn validation_error(&mut self) -> GeosResult<Option<&TopologyValidationError>> {
        self.is_valid_geometry(self.input_geometry)?;
        Ok(self.valid_err.as_ref())
    }

    // ------------------------------------------------------------------------
    // Private validation routines
    // ------------------------------------------------------------------------

    #[inline]
    const fn has_invalid_error(&self) -> bool {
        self.valid_err.is_some()
    }

    #[inline]
    fn log_invalid(&mut self, error_type: TopologyValidationErrorType, pt: CoordinateXY) {
        self.valid_err = Some(TopologyValidationError::new(error_type, pt));
    }

    fn is_valid_geometry(&mut self, g: GeometryRef<'_>) -> GeosResult<bool> {
        self.valid_err = None;

        // Empty geometries are always valid (including empty curved geometries).
        if g.is_empty() {
            return Ok(true);
        }

        match g {
            GeometryRef::Point(pt) => Ok(self.is_valid_point(pt)),
            GeometryRef::MultiPoint(mp) => Ok(self.is_valid_multi_point(mp)),
            GeometryRef::LinearRing(lr) => Ok(self.is_valid_linear_ring(lr)),
            GeometryRef::LineString(ls) => Ok(self.is_valid_line_string(ls)),
            GeometryRef::Polygon(poly) => self.is_valid_polygon(poly),
            GeometryRef::MultiPolygon(mp) => self.is_valid_multi_polygon(mp),
            GeometryRef::MultiLineString(mls) => self.is_valid_multi_line_string(mls),
            GeometryRef::GeometryCollection(gc) => self.is_valid_geometry_collection(gc),
            GeometryRef::CircularString(_)
            | GeometryRef::CompoundCurve(_)
            | GeometryRef::CurvePolygon(_)
            | GeometryRef::MultiCurve(_)
            | GeometryRef::MultiSurface(_) => Err(GeosError::unsupported_operation(
                "Curved types not supported in IsValidOp.",
            )),
        }
    }

    fn is_valid_point(&mut self, g: &Point) -> bool {
        self.check_coordinates_valid_seq(g.coordinates_ro());
        !self.has_invalid_error()
    }

    fn is_valid_multi_point(&mut self, g: &MultiPoint) -> bool {
        for p in g.geometries() {
            if p.is_empty() {
                continue;
            }
            let pt = p.coordinates_ro().get_xy(0);
            if !Self::is_valid_coord(&pt) {
                self.log_invalid(TopologyValidationErrorType::InvalidCoordinate, pt);
                return false;
            }
        }
        true
    }

    fn is_valid_line_string(&mut self, g: &LineString) -> bool {
        self.check_coordinates_valid_seq(g.coordinates_ro());
        if self.has_invalid_error() {
            return false;
        }

        self.check_too_few_points(g, Self::MIN_SIZE_LINESTRING);
        !self.has_invalid_error()
    }

    fn is_valid_linear_ring(&mut self, g: &LinearRing) -> bool {
        self.check_coordinates_valid_seq(g.coordinates_ro());
        if self.has_invalid_error() {
            return false;
        }

        self.check_ring_closed(g);
        if self.has_invalid_error() {
            return false;
        }

        self.check_ring_point_size(g);
        if self.has_invalid_error() {
            return false;
        }

        self.check_ring_simple(g);
        !self.has_invalid_error()
    }

    fn is_valid_polygon(&mut self, g: &Polygon) -> GeosResult<bool> {
        self.check_coordinates_valid_polygon(g);
        if self.has_invalid_error() {
            return Ok(false);
        }

        self.check_rings_closed(g);
        if self.has_invalid_error() {
            return Ok(false);
        }

        self.check_rings_point_size(g);
        if self.has_invalid_error() {
            return Ok(false);
        }

        let mut area_analyzer =
            PolygonTopologyAnalyzer::new(GeometryRef::Polygon(g), self.is_inverted_ring_valid)?;

        self.check_area_intersections(&area_analyzer);
        if self.has_invalid_error() {
            return Ok(false);
        }

        self.check_holes_in_shell(g);
        if self.has_invalid_error() {
            return Ok(false);
        }

        self.check_holes_not_nested(g);
        if self.has_invalid_error() {
            return Ok(false);
        }

        self.check_interior_connected(&mut area_analyzer);
        Ok(!self.has_invalid_error())
    }

    fn is_valid_multi_polygon(&mut self, g: &MultiPolygon) -> GeosResult<bool> {
        for p in g.geometries() {
            self.check_coordinates_valid_polygon(p);
            if self.has_invalid_error() {
                return Ok(false);
            }

            self.check_rings_closed(p);
            if self.has_invalid_error() {
                return Ok(false);
            }

            self.check_rings_point_size(p);
            if self.has_invalid_error() {
                return Ok(false);
            }
        }

        let mut area_analyzer = PolygonTopologyAnalyzer::new(
            GeometryRef::MultiPolygon(g),
            self.is_inverted_ring_valid,
        )?;

        self.check_area_intersections(&area_analyzer);
        if self.has_invalid_error() {
            return Ok(false);
        }

        for p in g.geometries() {
            self.check_holes_in_shell(p);
            if self.has_invalid_error() {
                return Ok(false);
            }
        }

        for p in g.geometries() {
            self.check_holes_not_nested(p);
            if self.has_invalid_error() {
                return Ok(false);
            }
        }

        self.check_shells_not_nested(g);
        if self.has_invalid_error() {
            return Ok(false);
        }

        self.check_interior_connected(&mut area_analyzer);
        Ok(!self.has_invalid_error())
    }

    fn is_valid_multi_line_string(&mut self, mls: &MultiLineString) -> GeosResult<bool> {
        for ls in mls.geometries() {
            if !self.is_valid_geometry(GeometryRef::LineString(ls))? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    fn is_valid_geometry_collection(&mut self, gc: &GeometryCollection) -> GeosResult<bool> {
        for comp in gc.geometries() {
            if !self.is_valid_geometry(comp.as_ref())? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    fn check_coordinates_valid_seq(&mut self, coords: &CoordinateSequence) {
        for i in 0..coords.len() {
            let pt = coords.get_xy(i);
            if !Self::is_valid_coord(&pt) {
                self.log_invalid(TopologyValidationErrorType::InvalidCoordinate, pt);
                return;
            }
        }
    }

    fn check_coordinates_valid_polygon(&mut self, poly: &Polygon) {
        self.check_coordinates_valid_seq(poly.exterior_ring().coordinates_ro());
        if self.has_invalid_error() {
            return;
        }
        for hole in poly.interior_rings() {
            self.check_coordinates_valid_seq(hole.coordinates_ro());
            if self.has_invalid_error() {
                return;
            }
        }
    }

    fn check_ring_closed(&mut self, ring: &LinearRing) {
        if ring.is_empty() {
            return;
        }
        if !ring.is_closed() {
            let pt = if ring.num_points() >= 1 {
                ring.coordinates_ro().get_xy(0)
            } else {
                CoordinateXY::default()
            };
            self.log_invalid(TopologyValidationErrorType::RingNotClosed, pt);
        }
    }

    fn check_rings_closed(&mut self, poly: &Polygon) {
        self.check_ring_closed(poly.exterior_ring());
        if self.has_invalid_error() {
            return;
        }
        for hole in poly.interior_rings() {
            self.check_ring_closed(hole);
            if self.has_invalid_error() {
                return;
            }
        }
    }

    fn check_rings_point_size(&mut self, poly: &Polygon) {
        self.check_ring_point_size(poly.exterior_ring());
        if self.has_invalid_error() {
            return;
        }
        for hole in poly.interior_rings() {
            self.check_ring_point_size(hole);
            if self.has_invalid_error() {
                return;
            }
        }
    }

    fn check_ring_point_size(&mut self, ring: &LinearRing) {
        if ring.is_empty() {
            return;
        }
        self.check_too_few_points(ring.as_line_string(), Self::MIN_SIZE_RING);
    }

    fn check_too_few_points(&mut self, line: &LineString, min_size: usize) {
        if !Self::is_non_repeated_size_at_least(line, min_size) {
            let pt = if line.num_points() >= 1 {
                line.coordinates_ro().get_xy(0)
            } else {
                CoordinateXY::default()
            };
            self.log_invalid(TopologyValidationErrorType::TooFewPoints, pt);
        }
    }

    fn is_non_repeated_size_at_least(line: &LineString, min_size: usize) -> bool {
        let mut num_pts = 0usize;
        let mut prev_pt: Option<CoordinateXY> = None;
        let seq = line.coordinates_ro();
        for i in 0..seq.len() {
            if num_pts >= min_size {
                return true;
            }
            let pt = seq.get_xy(i);
            let is_distinct = match prev_pt {
                None => true,
                Some(prev) => !pt.equals_2d(&prev),
            };
            if is_distinct {
                num_pts += 1;
            }
            prev_pt = Some(pt);
        }
        num_pts >= min_size
    }

    fn check_area_intersections(&mut self, area_analyzer: &PolygonTopologyAnalyzer) {
        if let Some(err_type) = area_analyzer.invalid_error_type() {
            self.log_invalid(err_type, *area_analyzer.invalid_location());
        }
    }

    fn check_ring_simple(&mut self, ring: &LinearRing) {
        if let Some(int_pt) = PolygonTopologyAnalyzer::find_self_intersection(ring) {
            self.log_invalid(TopologyValidationErrorType::RingSelfIntersection, int_pt);
        }
    }

    fn check_holes_in_shell(&mut self, poly: &Polygon) {
        if poly.num_interior_rings() == 0 {
            return;
        }

        let shell = poly.exterior_ring();
        let is_shell_empty = shell.is_empty();

        for hole in poly.interior_rings() {
            if hole.is_empty() {
                continue;
            }
            let invalid_pt = if is_shell_empty {
                hole.coordinate()
            } else {
                Self::find_hole_outside_shell_point(hole, shell)
            };
            if let Some(pt) = invalid_pt {
                self.log_invalid(TopologyValidationErrorType::HoleOutsideShell, pt);
                return;
            }
        }
    }

    fn find_hole_outside_shell_point(
        hole: &LinearRing,
        shell: &LinearRing,
    ) -> Option<CoordinateXY> {
        let hole_pt0 = hole.coordinates_ro().get_xy(0);
        // If hole envelope is not covered by shell, it must be outside.
        if !shell.envelope_internal().covers(hole.envelope_internal()) {
            return Some(hole_pt0);
        }

        if PolygonTopologyAnalyzer::is_ring_nested(hole, shell) {
            return None;
        }
        Some(hole_pt0)
    }

    fn check_holes_not_nested(&mut self, poly: &Polygon) {
        if poly.num_interior_rings() == 0 {
            return;
        }

        let mut nested_tester = IndexedNestedHoleTester::new(poly);
        if nested_tester.is_nested() {
            self.log_invalid(
                TopologyValidationErrorType::NestedHoles,
                *nested_tester.nested_point(),
            );
        }
    }

    fn check_shells_not_nested(&mut self, mp: &MultiPolygon) {
        if mp.num_geometries() <= 1 {
            return;
        }

        let mut nested_tester = IndexedNestedPolygonTester::new(mp);
        if nested_tester.is_nested() {
            self.log_invalid(
                TopologyValidationErrorType::NestedShells,
                *nested_tester.nested_point(),
            );
        }
    }

    fn check_interior_connected(&mut self, area_analyzer: &mut PolygonTopologyAnalyzer) {
        if area_analyzer.is_interior_disconnected() {
            self.log_invalid(
                TopologyValidationErrorType::DisconnectedInterior,
                *area_analyzer.disconnection_location(),
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::Coordinate;
    use crate::geom::{Curve, GeometryFactory, SimpleCurve};

    fn make_seq(pts: &[(f64, f64)]) -> CoordinateSequence {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        CoordinateSequence::from_xy(&coords)
    }

    fn make_line(gf: &GeometryFactory, pts: &[(f64, f64)]) -> LineString {
        gf.create_line_string(make_seq(pts)).unwrap()
    }

    fn make_ring(gf: &GeometryFactory, pts: &[(f64, f64)]) -> LinearRing {
        gf.create_linear_ring(make_seq(pts)).unwrap()
    }

    fn make_poly(gf: &GeometryFactory, shell: &[(f64, f64)], holes: &[&[(f64, f64)]]) -> Polygon {
        let shell_ring = make_ring(gf, shell);
        let hole_rings = holes.iter().map(|h| make_ring(gf, h)).collect();
        gf.create_polygon(shell_ring, hole_rings).unwrap()
    }

    #[test]
    fn empty_geometries_including_empty_curved_are_valid() {
        let gf = GeometryFactory::new();
        let empties: Vec<Geometry> = vec![
            gf.create_empty_point(false, false).into(),
            gf.create_empty_line_string(false, false).into(),
            gf.create_empty_linear_ring(false, false).into(),
            gf.create_empty_polygon(false, false).into(),
            gf.create_empty_multi_point().into(),
            gf.create_empty_multi_line_string().into(),
            gf.create_empty_multi_polygon().into(),
            gf.create_empty_geometry_collection().into(),
            gf.create_empty_circular_string(false, false).into(),
            gf.create_empty_compound_curve().into(),
            gf.create_empty_curve_polygon(false, false).into(),
            gf.create_empty_multi_curve().into(),
            gf.create_empty_multi_surface().into(),
        ];

        for g in &empties {
            assert!(
                IsValidOp::check_valid(g).unwrap(),
                "expected empty {} to be valid",
                g.geometry_type()
            );
            assert_eq!(IsValidOp::validate(g).unwrap(), None);
        }
    }

    #[test]
    fn non_empty_curved_geometries_return_unsupported_operation() {
        let gf = GeometryFactory::new();
        let cs = gf
            .create_circular_string(make_seq(&[(0.0, 0.0), (1.0, 1.0), (2.0, 0.0)]))
            .unwrap();
        let cc = gf
            .create_compound_curve(vec![SimpleCurve::LineString(make_line(
                &gf,
                &[(0.0, 0.0), (1.0, 0.0)],
            ))])
            .unwrap();
        let mc = gf.create_multi_curve(vec![Curve::CircularString(cs.clone())]);

        for g in [Geometry::from(cs), Geometry::from(cc), Geometry::from(mc)] {
            let err = IsValidOp::check_valid(&g).unwrap_err();
            assert!(
                matches!(err, GeosError::UnsupportedOperation(_)),
                "expected UnsupportedOperation for {}, got {err:?}",
                g.geometry_type()
            );
        }
    }

    #[test]
    fn invalid_coordinates_in_point_multipoint_linestring_polygon() {
        let gf = GeometryFactory::new();

        // Finite XY with NaN Z is valid
        let pt_xyz = gf.create_point_xyz(Coordinate::new_xyz(1.0, 2.0, f64::NAN));
        assert!(IsValidOp::check_valid_ref(GeometryRef::Point(&pt_xyz)).unwrap());
        assert!(IsValidOp::is_valid_coord(&CoordinateXY::new(1.0, 2.0)));
        assert!(!IsValidOp::is_valid_coord(&CoordinateXY::new(
            f64::NAN,
            2.0
        )));
        assert!(!IsValidOp::is_valid_coord(&CoordinateXY::new(
            1.0,
            f64::INFINITY
        )));

        // Point with NaN
        let pt_nan = gf.create_point_xy(CoordinateXY::new(f64::NAN, 1.0));
        let err = IsValidOp::validate_ref(GeometryRef::Point(&pt_nan))
            .unwrap()
            .unwrap();
        assert_eq!(
            err.error_type(),
            TopologyValidationErrorType::InvalidCoordinate
        );
        assert!(err.coordinate().x.is_nan());
        assert_eq!(err.coordinate().y, 1.0);

        // MultiPoint with infinite Y
        let mp = gf.create_multi_point(vec![
            gf.create_empty_point(false, false),
            gf.create_point_xy(CoordinateXY::new(1.0, 2.0)),
            gf.create_point_xy(CoordinateXY::new(3.0, f64::NEG_INFINITY)),
        ]);
        let err = IsValidOp::validate_ref(GeometryRef::MultiPoint(&mp))
            .unwrap()
            .unwrap();
        assert_eq!(
            err.error_type(),
            TopologyValidationErrorType::InvalidCoordinate
        );
        assert_eq!(err.coordinate().x, 3.0);
        assert_eq!(err.coordinate().y, f64::NEG_INFINITY);

        // LineString with Inf X
        let ls = make_line(&gf, &[(0.0, 0.0), (f64::INFINITY, 1.0)]);
        let err = IsValidOp::validate_ref(GeometryRef::LineString(&ls))
            .unwrap()
            .unwrap();
        assert_eq!(
            err.error_type(),
            TopologyValidationErrorType::InvalidCoordinate
        );

        // Polygon hole with NaN coordinate
        let mut bad_hole = make_ring(
            &gf,
            &[(2.0, 2.0), (4.0, 2.0), (4.0, 4.0), (2.0, 4.0), (2.0, 2.0)],
        );
        bad_hole.set_points(make_seq(&[
            (2.0, 2.0),
            (f64::NAN, 2.0),
            (4.0, 4.0),
            (2.0, 2.0),
        ]));
        let poly = gf
            .create_polygon(
                make_ring(
                    &gf,
                    &[
                        (0.0, 0.0),
                        (10.0, 0.0),
                        (10.0, 10.0),
                        (0.0, 10.0),
                        (0.0, 0.0),
                    ],
                ),
                vec![bad_hole],
            )
            .unwrap();
        let err = IsValidOp::validate_ref(GeometryRef::Polygon(&poly))
            .unwrap()
            .unwrap();
        assert_eq!(
            err.error_type(),
            TopologyValidationErrorType::InvalidCoordinate
        );
    }

    #[test]
    fn too_few_points_and_ring_not_closed() {
        let gf = GeometryFactory::new();

        // Collapsed LineString (repeated point only)
        let ls_dup = make_line(&gf, &[(5.0, 6.0), (5.0, 6.0), (5.0, 6.0)]);
        let err = IsValidOp::validate_ref(GeometryRef::LineString(&ls_dup))
            .unwrap()
            .unwrap();
        assert_eq!(err.error_type(), TopologyValidationErrorType::TooFewPoints);
        assert_eq!(err.coordinate(), &CoordinateXY::new(5.0, 6.0));

        // Valid LineString with repeated points but >= 2 distinct consecutive points
        let ls_ok = make_line(&gf, &[(0.0, 0.0), (0.0, 0.0), (1.0, 0.0)]);
        assert!(IsValidOp::check_valid_ref(GeometryRef::LineString(&ls_ok)).unwrap());

        // 3-vertex collapsed LinearRing -> TooFewPoints
        let lr_small = make_ring(&gf, &[(0.0, 0.0), (1.0, 1.0), (0.0, 0.0)]);
        let err = IsValidOp::validate_ref(GeometryRef::LinearRing(&lr_small))
            .unwrap()
            .unwrap();
        assert_eq!(err.error_type(), TopologyValidationErrorType::TooFewPoints);
        assert_eq!(err.coordinate(), &CoordinateXY::new(0.0, 0.0));

        // 4-vertex LinearRing with repeated point reducing non-repeated count to 3 -> TooFewPoints
        let lr_rep = make_ring(&gf, &[(1.0, 2.0), (3.0, 4.0), (1.0, 2.0), (1.0, 2.0)]);
        let err = IsValidOp::validate_ref(GeometryRef::LinearRing(&lr_rep))
            .unwrap()
            .unwrap();
        assert_eq!(err.error_type(), TopologyValidationErrorType::TooFewPoints);
        assert_eq!(err.coordinate(), &CoordinateXY::new(1.0, 2.0));

        // Unclosed LinearRing (via set_points) -> RingNotClosed
        let mut unclosed = make_ring(
            &gf,
            &[(1.0, 1.0), (5.0, 1.0), (5.0, 5.0), (1.0, 5.0), (1.0, 1.0)],
        );
        unclosed.set_points(make_seq(&[(1.0, 1.0), (5.0, 1.0), (5.0, 5.0), (1.0, 5.0)]));
        let err = IsValidOp::validate_ref(GeometryRef::LinearRing(&unclosed))
            .unwrap()
            .unwrap();
        assert_eq!(err.error_type(), TopologyValidationErrorType::RingNotClosed);
        assert_eq!(err.coordinate(), &CoordinateXY::new(1.0, 1.0));
    }

    #[test]
    fn linear_ring_self_intersection_and_polygon_bowtie() {
        let gf = GeometryFactory::new();

        let bowtie_ring = make_ring(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 10.0),
                (10.0, 0.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
        );
        let err_lr = IsValidOp::validate_ref(GeometryRef::LinearRing(&bowtie_ring))
            .unwrap()
            .unwrap();
        assert_eq!(
            err_lr.error_type(),
            TopologyValidationErrorType::RingSelfIntersection
        );
        assert_eq!(err_lr.coordinate(), &CoordinateXY::new(5.0, 5.0));

        let bowtie_poly = gf.create_polygon_shell(bowtie_ring).unwrap();
        let err_poly = IsValidOp::validate_ref(GeometryRef::Polygon(&bowtie_poly))
            .unwrap()
            .unwrap();
        assert_eq!(
            err_poly.error_type(),
            TopologyValidationErrorType::SelfIntersection
        );
        assert_eq!(err_poly.coordinate(), &CoordinateXY::new(5.0, 5.0));
    }

    #[test]
    fn self_touching_ring_forming_hole_flag() {
        let gf = GeometryFactory::new();

        // Inverted shell forming a hole touching the shell at (5, 0):
        // Outer CCW square (0,0)-(10,0)-(10,10)-(0,10)-(0,0) with an inward triangular
        // pinch at (5,0)-(7,4)-(3,4)-(5,0).
        let inverted_shell_poly = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (5.0, 0.0),
                (3.0, 4.0),
                (7.0, 4.0),
                (5.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
            &[],
        );

        let mut op = IsValidOp::new(GeometryRef::Polygon(&inverted_shell_poly));
        assert!(!op.is_valid().unwrap());
        let err = op.validation_error().unwrap().unwrap();
        assert_eq!(
            err.error_type(),
            TopologyValidationErrorType::RingSelfIntersection
        );
        assert_eq!(err.coordinate(), &CoordinateXY::new(5.0, 0.0));

        // Enabling ESRI SDE self-touching ring forming hole makes it valid.
        op.set_self_touching_ring_forming_hole_valid(true);
        assert!(op.is_self_touching_ring_forming_hole_valid());
        assert!(op.is_valid().unwrap());
        assert_eq!(op.validation_error().unwrap(), None);

        // Exverted ("figure-8 touching at a vertex") shell disconnects the interior -> still invalid!
        let exverted_shell_poly = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (5.0, 0.0),
                (5.0, 5.0),
                (10.0, 5.0),
                (10.0, 10.0),
                (5.0, 10.0),
                (5.0, 5.0),
                (0.0, 5.0),
                (0.0, 0.0),
            ],
            &[],
        );
        let mut op_exverted = IsValidOp::new(GeometryRef::Polygon(&exverted_shell_poly))
            .with_self_touching_ring_forming_hole_valid(true);
        assert!(!op_exverted.is_valid().unwrap());
        let err_ex = op_exverted.validation_error().unwrap().unwrap();
        assert_eq!(
            err_ex.error_type(),
            TopologyValidationErrorType::DisconnectedInterior
        );
        assert_eq!(err_ex.coordinate(), &CoordinateXY::new(5.0, 5.0));
    }

    #[test]
    fn hole_outside_shell_nested_holes_nested_shells_and_disconnected_interior() {
        let gf = GeometryFactory::new();
        let outer = [
            (0.0, 0.0),
            (20.0, 0.0),
            (20.0, 20.0),
            (0.0, 20.0),
            (0.0, 0.0),
        ];

        // 1. Hole outside shell
        let poly_hole_out = make_poly(
            &gf,
            &outer,
            &[&[
                (25.0, 25.0),
                (30.0, 25.0),
                (30.0, 30.0),
                (25.0, 30.0),
                (25.0, 25.0),
            ]],
        );
        let err = IsValidOp::validate_ref(GeometryRef::Polygon(&poly_hole_out))
            .unwrap()
            .unwrap();
        assert_eq!(
            err.error_type(),
            TopologyValidationErrorType::HoleOutsideShell
        );
        assert_eq!(err.coordinate(), &CoordinateXY::new(25.0, 25.0));

        // 2. Nested holes
        let poly_nested_holes = make_poly(
            &gf,
            &outer,
            &[
                &[
                    (2.0, 2.0),
                    (18.0, 2.0),
                    (18.0, 18.0),
                    (2.0, 18.0),
                    (2.0, 2.0),
                ],
                &[
                    (5.0, 5.0),
                    (10.0, 5.0),
                    (10.0, 10.0),
                    (5.0, 10.0),
                    (5.0, 5.0),
                ],
            ],
        );
        let err = IsValidOp::validate_ref(GeometryRef::Polygon(&poly_nested_holes))
            .unwrap()
            .unwrap();
        assert_eq!(err.error_type(), TopologyValidationErrorType::NestedHoles);
        assert_eq!(err.coordinate(), &CoordinateXY::new(5.0, 5.0));

        // 3. Disconnected interior (two holes touching shell at opposite sides and each other)
        let poly_disc = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
            &[
                &[(5.0, 0.0), (7.0, 2.5), (5.0, 5.0), (3.0, 2.5), (5.0, 0.0)],
                &[(5.0, 5.0), (7.0, 7.5), (5.0, 10.0), (3.0, 7.5), (5.0, 5.0)],
            ],
        );
        let err = IsValidOp::validate_ref(GeometryRef::Polygon(&poly_disc))
            .unwrap()
            .unwrap();
        assert_eq!(
            err.error_type(),
            TopologyValidationErrorType::DisconnectedInterior
        );

        // 4. MultiPolygon: island in hole is valid; nested shell in solid area is invalid
        let outer_with_hole = make_poly(
            &gf,
            &outer,
            &[&[
                (4.0, 4.0),
                (16.0, 4.0),
                (16.0, 16.0),
                (4.0, 16.0),
                (4.0, 4.0),
            ]],
        );
        let island = make_poly(
            &gf,
            &[
                (6.0, 6.0),
                (14.0, 6.0),
                (14.0, 14.0),
                (6.0, 14.0),
                (6.0, 6.0),
            ],
            &[],
        );
        let mp_valid = gf.create_multi_polygon(vec![outer_with_hole.clone(), island]);
        assert!(IsValidOp::check_valid_ref(GeometryRef::MultiPolygon(&mp_valid)).unwrap());

        let nested_shell = make_poly(
            &gf,
            &[(1.0, 1.0), (3.0, 1.0), (3.0, 3.0), (1.0, 3.0), (1.0, 1.0)],
            &[],
        );
        let mp_invalid = gf.create_multi_polygon(vec![outer_with_hole, nested_shell]);
        let err = IsValidOp::validate_ref(GeometryRef::MultiPolygon(&mp_invalid))
            .unwrap()
            .unwrap();
        assert_eq!(err.error_type(), TopologyValidationErrorType::NestedShells);
        assert_eq!(err.coordinate(), &CoordinateXY::new(1.0, 1.0));
    }

    #[test]
    fn multi_line_string_and_geometry_collection_validation() {
        let gf = GeometryFactory::new();

        let valid_mls = gf.create_multi_line_string(vec![
            make_line(&gf, &[(0.0, 0.0), (1.0, 1.0)]),
            make_line(&gf, &[(2.0, 2.0), (3.0, 3.0)]),
        ]);
        assert!(IsValidOp::check_valid_ref(GeometryRef::MultiLineString(&valid_mls)).unwrap());

        let invalid_mls = gf.create_multi_line_string(vec![
            make_line(&gf, &[(0.0, 0.0), (1.0, 1.0)]),
            make_line(&gf, &[(7.0, 8.0), (7.0, 8.0)]),
        ]);
        let err = IsValidOp::validate_ref(GeometryRef::MultiLineString(&invalid_mls))
            .unwrap()
            .unwrap();
        assert_eq!(err.error_type(), TopologyValidationErrorType::TooFewPoints);
        assert_eq!(err.coordinate(), &CoordinateXY::new(7.0, 8.0));

        let gc = gf.create_geometry_collection(vec![
            gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into(),
            invalid_mls.into(),
        ]);
        let err_gc = IsValidOp::validate_ref(GeometryRef::GeometryCollection(&gc))
            .unwrap()
            .unwrap();
        assert_eq!(
            err_gc.error_type(),
            TopologyValidationErrorType::TooFewPoints
        );
        assert_eq!(err_gc.coordinate(), &CoordinateXY::new(7.0, 8.0));
    }
}
