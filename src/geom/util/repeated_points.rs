//! Repeated-point removal and detection matching GEOS 3.15.1:
//! - [`RepeatedPointRemover`] (`include/geos/operation/valid/RepeatedPointRemover.h`,
//!   `src/operation/valid/RepeatedPointRemover.cpp`)
//! - [`RepeatedPointTester`] (`include/geos/operation/valid/RepeatedPointTester.h`,
//!   `src/operation/valid/RepeatedPointTester.cpp`)

use crate::core::{
    Coord, Coordinate, CoordinateSequence, CoordinateType, CoordinateXY, CoordinateXYM,
    CoordinateXYZM, GeosResult,
};

use crate::geom::geometry::{Geometry, GeometryRef, GeometryTypeId};
use crate::geom::linear_ring::LinearRing;
use crate::geom::util::editor::{CoordinateOperation, GeometryEditor};

// ============================================================================
// RepeatedPointRemover
// ============================================================================

/// Removes consecutive duplicate (and optionally invalid or within-tolerance)
/// coordinates from a [`CoordinateSequence`] or [`Geometry`]
/// (`geos::operation::valid::RepeatedPointRemover`).
pub struct RepeatedPointRemover;

impl RepeatedPointRemover {
    /// Returns a copy of `seq` with consecutive 2D-equal (or within `tolerance`)
    /// coordinates removed.
    pub fn remove_repeated_points_seq(
        seq: &CoordinateSequence,
        tolerance: f64,
    ) -> CoordinateSequence {
        let has_z = seq.has_z();
        let has_m = seq.has_m();

        if seq.is_empty() {
            return CoordinateSequence::with_zm(0, has_z, has_m);
        }

        if tolerance == 0.0 {
            let mut ret = CoordinateSequence::with_zm_capacity(seq.len(), has_z, has_m);
            ret.append_unique(seq, false);
            return ret;
        }

        let sq_tol = tolerance * tolerance;
        let mut ret = CoordinateSequence::with_zm_capacity(seq.len(), has_z, has_m);
        filter_seq(seq, sq_tol, false, &mut ret);
        ret
    }

    /// Returns a copy of `seq` with consecutive duplicate (within `tolerance`)
    /// and non-finite (invalid) coordinates removed.
    pub fn remove_repeated_and_invalid_points_seq(
        seq: &CoordinateSequence,
        tolerance: f64,
    ) -> CoordinateSequence {
        let has_z = seq.has_z();
        let has_m = seq.has_m();

        if seq.is_empty() {
            return CoordinateSequence::with_zm(0, has_z, has_m);
        }

        let sq_tol = tolerance * tolerance;
        let mut ret = CoordinateSequence::with_zm_capacity(seq.len(), has_z, has_m);
        filter_seq(seq, sq_tol, true, &mut ret);
        ret
    }

    /// Alias for [`Self::remove_repeated_and_invalid_points_seq`] matching
    /// `RepeatedPointRemover::removeRepeatedOrInvalidPoints`.
    #[inline]
    pub fn remove_repeated_or_invalid_points_seq(
        seq: &CoordinateSequence,
        tolerance: f64,
    ) -> CoordinateSequence {
        Self::remove_repeated_and_invalid_points_seq(seq, tolerance)
    }

    /// Removes repeated (within `tolerance`) and invalid vertices from `geom`,
    /// preserving valid endpoints and pruning collapsed rings/components.
    pub fn remove_repeated_points(geom: &Geometry, tolerance: f64) -> GeosResult<Geometry> {
        let editor = GeometryEditor::new();
        let mut op = RepeatedPointCoordinateOperation { tolerance };
        editor.edit_coordinates(geom, &mut op)
    }
}

fn filter_seq(
    seq: &CoordinateSequence,
    sq_tolerance: f64,
    skip_invalid: bool,
    out: &mut CoordinateSequence,
) {
    match seq.coordinate_type() {
        CoordinateType::XY => filter_typed::<CoordinateXY>(seq, sq_tolerance, skip_invalid, out),
        CoordinateType::XYZ => filter_typed::<Coordinate>(seq, sq_tolerance, skip_invalid, out),
        CoordinateType::XYM => filter_typed::<CoordinateXYM>(seq, sq_tolerance, skip_invalid, out),
        CoordinateType::XYZM => {
            filter_typed::<CoordinateXYZM>(seq, sq_tolerance, skip_invalid, out)
        }
    }
}

fn filter_typed<C: Coord>(
    seq: &CoordinateSequence,
    sq_tolerance: f64,
    skip_invalid: bool,
    out: &mut CoordinateSequence,
) {
    let mut prev: Option<CoordinateXY> = None;
    for i in 0..seq.len() {
        let curr = seq.get::<C>(i);
        let invalid = skip_invalid && !curr.is_valid();

        if prev.is_none() && invalid {
            continue;
        }
        if let Some(p) = prev {
            if invalid || curr.equals_2d(&p) || curr.distance_squared(&p) <= sq_tolerance {
                continue;
            }
        }
        out.push(curr);
        prev = Some(curr.to_xy());
    }
}

struct RepeatedPointCoordinateOperation {
    tolerance: f64,
}

impl CoordinateOperation for RepeatedPointCoordinateOperation {
    fn edit_coordinates(
        &mut self,
        coordinates: &CoordinateSequence,
        geom: GeometryRef<'_>,
    ) -> GeosResult<Option<CoordinateSequence>> {
        if geom.geometry_type_id() == GeometryTypeId::Point {
            return Ok(Some(coordinates.clone()));
        }

        let min_length = match geom.geometry_type_id() {
            GeometryTypeId::LineString => 2,
            GeometryTypeId::LinearRing => LinearRing::MINIMUM_VALID_SIZE,
            _ => 0,
        };

        // No way to filter short sequences.
        if coordinates.len() <= min_length {
            return Ok(Some(coordinates.clone()));
        }

        let mut filt_coords = RepeatedPointRemover::remove_repeated_and_invalid_points_seq(
            coordinates,
            self.tolerance,
        );

        if filt_coords.len() <= 1 {
            return Ok(None);
        }

        // End points for comparison and sequence repair (preserve Z/M)
        let orig_end = coordinates.get_xyzm(coordinates.len() - 1);
        let orig_end_is_valid = orig_end.is_valid();

        // Fluff up overly small filtered outputs
        if filt_coords.len() < min_length && orig_end_is_valid {
            filt_coords.push(orig_end);
        }

        let filt_end = filt_coords.back_xy().expect("filt_coords.len() >= 2");

        // Restore the original end vertex if it was stripped
        if orig_end_is_valid && !orig_end.equals_2d(&filt_end) {
            if orig_end.distance_squared(&filt_end) <= self.tolerance * self.tolerance {
                filt_coords.pop_back();
            }
            filt_coords.push(orig_end);
        }

        if filt_coords.len() <= 1 {
            Ok(None)
        } else {
            Ok(Some(filt_coords))
        }
    }
}

// ============================================================================
// RepeatedPointTester
// ============================================================================

/// Detects consecutive identical 2D coordinates in a [`Geometry`] or
/// [`CoordinateSequence`] (`geos::operation::valid::RepeatedPointTester`).
#[derive(Debug, Clone, Copy, Default)]
pub struct RepeatedPointTester {
    repeated_coord: Option<CoordinateXY>,
}

impl RepeatedPointTester {
    /// Creates a new `RepeatedPointTester`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            repeated_coord: None,
        }
    }

    /// Returns the first repeated coordinate found, or `None` if none was found yet.
    #[inline]
    pub const fn coordinate(&self) -> Option<CoordinateXY> {
        self.repeated_coord
    }

    /// Returns `true` if `g` contains any consecutive repeated 2D coordinates.
    pub fn has_repeated_point(&mut self, g: &Geometry) -> bool {
        self.has_repeated_point_ref(g.as_ref())
    }

    /// Returns `true` if borrowed geometry `g` contains any consecutive repeated 2D coordinates.
    pub fn has_repeated_point_ref(&mut self, g: GeometryRef<'_>) -> bool {
        if g.is_empty() {
            return false;
        }
        match g {
            GeometryRef::Point(_) | GeometryRef::MultiPoint(_) => false,
            GeometryRef::LineString(ls) => self.has_repeated_point_seq(ls.coordinates_ro()),
            GeometryRef::LinearRing(lr) => self.has_repeated_point_seq(lr.coordinates_ro()),
            GeometryRef::CircularString(cs) => self.has_repeated_point_seq(cs.coordinates_ro()),
            GeometryRef::CompoundCurve(cc) => cc
                .curves()
                .iter()
                .any(|c| self.has_repeated_point_seq(c.coordinates_ro())),
            GeometryRef::Polygon(poly) => {
                if self.has_repeated_point_seq(poly.exterior_ring().coordinates_ro()) {
                    return true;
                }
                for hole in poly.interior_rings() {
                    if self.has_repeated_point_seq(hole.coordinates_ro()) {
                        return true;
                    }
                }
                false
            }
            GeometryRef::CurvePolygon(cp) => {
                if self.has_repeated_point_ref(cp.exterior_ring().as_ref().as_geometry_ref()) {
                    return true;
                }
                for hole in cp.interior_rings() {
                    if self.has_repeated_point_ref(hole.as_ref().as_geometry_ref()) {
                        return true;
                    }
                }
                false
            }
            GeometryRef::MultiLineString(mls) => mls
                .geometries()
                .iter()
                .any(|ls| self.has_repeated_point_seq(ls.coordinates_ro())),
            GeometryRef::MultiCurve(mc) => mc
                .geometries()
                .iter()
                .any(|c| self.has_repeated_point_ref(c.as_ref().as_geometry_ref())),
            GeometryRef::MultiPolygon(mp) => mp
                .geometries()
                .iter()
                .any(|p| self.has_repeated_point_ref(GeometryRef::Polygon(p))),
            GeometryRef::MultiSurface(ms) => ms
                .geometries()
                .iter()
                .any(|s| self.has_repeated_point_ref(s.as_ref().as_geometry_ref())),
            GeometryRef::GeometryCollection(gc) => gc
                .geometries()
                .iter()
                .any(|sub| self.has_repeated_point_ref(sub.as_ref())),
        }
    }

    /// Returns `true` if `coords` contains any consecutive 2D-equal coordinates,
    /// recording the first such coordinate in [`Self::coordinate`].
    pub fn has_repeated_point_seq(&mut self, coords: &CoordinateSequence) -> bool {
        for i in 1..coords.len() {
            let curr = coords.get_xy(i);
            if coords.get_xy(i - 1) == curr {
                self.repeated_coord = Some(curr);
                return true;
            }
        }
        false
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::factory::GeometryFactory;

    #[test]
    fn remove_repeated_points_seq_exact_tolerance_and_invalid() {
        let seq = CoordinateSequence::from_xyzm(&[
            CoordinateXYZM::new(0.0, 0.0, 1.0, 10.0),
            CoordinateXYZM::new(0.0, 0.0, 2.0, 20.0),
            CoordinateXYZM::new(0.5, 0.0, 3.0, 30.0),
            CoordinateXYZM::new(5.0, 0.0, 4.0, 40.0),
            CoordinateXYZM::new(f64::NAN, 0.0, 5.0, 50.0),
            CoordinateXYZM::new(5.0, 0.0, 6.0, 60.0),
            CoordinateXYZM::new(10.0, 0.0, 7.0, 70.0),
        ]);

        // Exact removal (tolerance = 0): collapses only consecutive 2D equals
        let r0 = RepeatedPointRemover::remove_repeated_points_seq(&seq, 0.0);
        assert_eq!(r0.len(), 6);
        assert!(r0.has_z());
        assert!(r0.has_m());

        // Invalid + repeated with tolerance 1.0: skips (0,0) dup, (0.5,0) within 1.0, NaN, second (5,0)
        let ri = RepeatedPointRemover::remove_repeated_and_invalid_points_seq(&seq, 1.0);
        assert_eq!(ri.len(), 3);
        assert_eq!(ri.get_xyzm(0), CoordinateXYZM::new(0.0, 0.0, 1.0, 10.0));
        assert_eq!(ri.get_xyzm(1), CoordinateXYZM::new(5.0, 0.0, 4.0, 40.0));
        assert_eq!(ri.get_xyzm(2), CoordinateXYZM::new(10.0, 0.0, 7.0, 70.0));
    }

    #[test]
    fn remove_repeated_points_geometry_preserves_endpoints_and_handles_collapse() {
        let gf = GeometryFactory::new();

        // LineString with duplicate vertices and end vertex within tolerance of penultimate
        let ls: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.1, 0.0),
            ]))
            .unwrap()
            .into();
        let cleaned = RepeatedPointRemover::remove_repeated_points(&ls, 1.0).unwrap();
        let seq = cleaned.as_line_string().unwrap().coordinates_ro();
        assert_eq!(seq.len(), 2);
        assert_eq!(seq.get_xy(0), CoordinateXY::new(0.0, 0.0));
        assert_eq!(seq.get_xy(1), CoordinateXY::new(10.1, 0.0));

        // Tiny polygon whose vertices all fall within tolerance collapses to empty Polygon
        let tiny_shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(0.1, 0.0),
                CoordinateXY::new(0.1, 0.1),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let tiny_poly: Geometry = gf.create_polygon_shell(tiny_shell).unwrap().into();
        let collapsed = RepeatedPointRemover::remove_repeated_points(&tiny_poly, 1.0).unwrap();
        assert_eq!(collapsed.geometry_type_id(), GeometryTypeId::Polygon);
        assert!(collapsed.is_empty());

        // Polygon with normal shell and tiny hole drops only the tiny hole
        let big_shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let tiny_hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(2.1, 2.0),
                CoordinateXY::new(2.1, 2.1),
                CoordinateXY::new(2.0, 2.0),
            ]))
            .unwrap();
        let poly_with_hole: Geometry = gf
            .create_polygon(big_shell, vec![tiny_hole])
            .unwrap()
            .into();
        let cleaned_poly =
            RepeatedPointRemover::remove_repeated_points(&poly_with_hole, 1.0).unwrap();
        assert!(!cleaned_poly.is_empty());
        assert_eq!(cleaned_poly.as_polygon().unwrap().num_interior_rings(), 0);
    }

    #[test]
    fn repeated_point_tester_detects_first_repeated_coord() {
        let gf = GeometryFactory::new();

        // MultiPoint with identical points is NOT a repeated-point error in JTS/GEOS
        let mp: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(1.0, 1.0)),
                gf.create_point_xy(CoordinateXY::new(1.0, 1.0)),
            ])
            .into();
        let mut tester = RepeatedPointTester::new();
        assert!(!tester.has_repeated_point(&mp));
        assert_eq!(tester.coordinate(), None);

        // Polygon hole with repeated vertex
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
                CoordinateXY::new(4.0, 2.0),
                CoordinateXY::new(4.0, 2.0),
                CoordinateXY::new(4.0, 4.0),
                CoordinateXY::new(2.0, 2.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();
        assert!(tester.has_repeated_point(&poly));
        assert_eq!(tester.coordinate(), Some(CoordinateXY::new(4.0, 2.0)));
    }
}
