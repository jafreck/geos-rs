//! Douglas-Peucker line and geometry simplification
//! (`geos::simplify::DouglasPeuckerLineSimplifier`, `geos::simplify::DouglasPeuckerSimplifier`)
//! matching GEOS 3.15.1.

use crate::core::{CoordinateSequence, Dimension, GeosError, GeosResult, LineSegment};
use crate::geom::{
    util::{
        default_transform_linear_ring, default_transform_multi_polygon, default_transform_polygon,
        AreaFixer, GeometryTransformer, TransformerOptions,
    },
    Geometry, GeometryFactory, GeometryRef, GeometryTypeId, LinearRing, MultiPolygon, Polygon,
};

/// Simplifies a coordinate sequence using the standard Douglas-Peucker algorithm
/// (`geos::simplify::DouglasPeuckerLineSimplifier`).
#[derive(Debug, Clone)]
pub struct DouglasPeuckerLineSimplifier<'a> {
    pts: &'a CoordinateSequence,
    distance_tolerance: f64,
    preserve_endpoint: bool,
}

impl<'a> DouglasPeuckerLineSimplifier<'a> {
    /// Simplifies `pts` with `distance_tolerance`, optionally preserving the endpoint of a
    /// closed ring (`preserve_closed_endpoint`).
    pub fn simplify_sequence(
        pts: &CoordinateSequence,
        distance_tolerance: f64,
        preserve_closed_endpoint: bool,
    ) -> GeosResult<CoordinateSequence> {
        let mut simp = DouglasPeuckerLineSimplifier::new(pts);
        simp.set_distance_tolerance(distance_tolerance)?;
        simp.set_preserve_closed_endpoint(preserve_closed_endpoint);
        Ok(simp.simplify())
    }

    /// Creates a new `DouglasPeuckerLineSimplifier` for `pts`.
    #[inline]
    pub const fn new(pts: &'a CoordinateSequence) -> Self {
        Self {
            pts,
            distance_tolerance: 0.0,
            preserve_endpoint: false,
        }
    }

    /// Sets the distance tolerance for simplification.
    ///
    /// Returns [`GeosError::IllegalArgument`] if `distance_tolerance` is `NaN`.
    pub fn set_distance_tolerance(&mut self, distance_tolerance: f64) -> GeosResult<()> {
        if distance_tolerance.is_nan() {
            return Err(GeosError::illegal_argument("Tolerance must not be NaN"));
        }
        self.distance_tolerance = distance_tolerance;
        Ok(())
    }

    /// Returns the configured distance tolerance.
    #[inline]
    pub const fn distance_tolerance(&self) -> f64 {
        self.distance_tolerance
    }

    /// Sets whether the endpoint of a closed ring should be preserved.
    #[inline]
    pub fn set_preserve_closed_endpoint(&mut self, preserve: bool) {
        self.preserve_endpoint = preserve;
    }

    /// Returns whether the endpoint of a closed ring is preserved.
    #[inline]
    pub const fn preserve_closed_endpoint(&self) -> bool {
        self.preserve_endpoint
    }

    /// Executes Douglas-Peucker simplification and returns the simplified [`CoordinateSequence`],
    /// preserving Z and M dimensions.
    pub fn simplify(&self) -> CoordinateSequence {
        let mut coord_list = CoordinateSequence::with_zm(0, self.pts.has_z(), self.pts.has_m());

        if self.pts.is_empty() {
            return coord_list;
        }

        let n = self.pts.len();
        let mut use_pt = vec![true; n];
        self.simplify_section_iterative(0, n - 1, &mut use_pt);

        // Add continuous ranges of retained points from pts to coord_list.
        let mut from = 0;
        while from < n && !use_pt[from] {
            from += 1;
        }
        let mut to = from + 1;
        while to <= n {
            if to == n || !use_pt[to] {
                coord_list.append_range(self.pts, from, to - 1);
                while to < n && !use_pt[to] {
                    to += 1;
                }
                from = to;
            }
            to += 1;
        }

        let simplify_ring = !self.preserve_endpoint && self.pts.is_ring();
        if simplify_ring && coord_list.len() > LinearRing::MINIMUM_VALID_SIZE {
            let seg = LineSegment::from_coords(
                &coord_list.get_xy(coord_list.len() - 2),
                &coord_list.get_xy(1),
            );
            if seg.distance_point(&coord_list.get_xy(0)) <= self.distance_tolerance {
                let mut ret = CoordinateSequence::with_zm(0, self.pts.has_z(), self.pts.has_m());
                ret.append_range(&coord_list, 1, coord_list.len() - 2);
                ret.close_ring(false);
                coord_list = ret;
            }
        }

        coord_list
    }

    /// Iterative equivalent of recursive `DouglasPeuckerLineSimplifier::simplifySection`
    /// avoiding call-stack overflow on very large coordinate sequences.
    fn simplify_section_iterative(&self, start: usize, end: usize, use_pt: &mut [bool]) {
        if start + 1 >= end {
            return;
        }

        let mut stack = vec![(start, end)];
        while let Some((i, j)) = stack.pop() {
            if i + 1 >= j {
                continue;
            }

            let seg = LineSegment::from_coords(&self.pts.get_xy(i), &self.pts.get_xy(j));
            let mut max_distance = -1.0_f64;
            let mut max_index = i;

            for k in (i + 1)..j {
                let distance = seg.distance_point(&self.pts.get_xy(k));
                if distance > max_distance {
                    max_distance = distance;
                    max_index = k;
                }
            }

            if max_distance <= self.distance_tolerance {
                for flag in &mut use_pt[(i + 1)..j] {
                    *flag = false;
                }
            } else if max_index > i && max_index < j {
                stack.push((max_index, j));
                stack.push((i, max_index));
            }
        }
    }
}

/// Simplifies a [`Geometry`] using the standard Douglas-Peucker algorithm
/// (`geos::simplify::DouglasPeuckerSimplifier`).
///
/// Higher layers (such as `geos-ops` / `geos-rs`) may pass an [`AreaFixer`] callback via
/// [`Self::simplify_with_area_fixer`] or [`Self::get_result_geometry_with_area_fixer`] to
/// repair self-intersecting simplified polygons via `IsValidOp` + `BufferOp::buffer(0.0)`,
/// matching C++ `DPTransformer::createValidArea`.
pub struct DouglasPeuckerSimplifier<'a> {
    input_geom: &'a Geometry,
    distance_tolerance: f64,
}

impl<'a> DouglasPeuckerSimplifier<'a> {
    /// Simplifies `geom` using Douglas-Peucker with `tolerance`.
    pub fn simplify(geom: &Geometry, tolerance: f64) -> GeosResult<Geometry> {
        let mut simp = DouglasPeuckerSimplifier::new(geom);
        simp.set_distance_tolerance(tolerance)?;
        simp.get_result_geometry()
    }

    /// Simplifies `geom` using Douglas-Peucker with `tolerance` and a custom polygonal area
    /// validator/fixer callback (matching C++ `DPTransformer::createValidArea`).
    pub fn simplify_with_area_fixer<F>(
        geom: &Geometry,
        tolerance: f64,
        mut area_fixer: F,
    ) -> GeosResult<Geometry>
    where
        F: FnMut(Geometry) -> GeosResult<Geometry>,
    {
        let mut simp = DouglasPeuckerSimplifier::new(geom);
        simp.set_distance_tolerance(tolerance)?;
        simp.get_result_geometry_with_area_fixer(&mut area_fixer)
    }

    /// Creates a new `DouglasPeuckerSimplifier` for `input_geom`.
    #[inline]
    pub const fn new(input_geom: &'a Geometry) -> Self {
        Self {
            input_geom,
            distance_tolerance: 0.0,
        }
    }

    /// Sets the distance tolerance for simplification.
    ///
    /// Returns [`GeosError::IllegalArgument`] if `tolerance < 0.0`.
    pub fn set_distance_tolerance(&mut self, tolerance: f64) -> GeosResult<()> {
        if tolerance < 0.0 {
            return Err(GeosError::illegal_argument(
                "Tolerance must be non-negative",
            ));
        }
        self.distance_tolerance = tolerance;
        Ok(())
    }

    /// Returns the configured distance tolerance.
    #[inline]
    pub const fn distance_tolerance(&self) -> f64 {
        self.distance_tolerance
    }

    /// Computes and returns the simplified geometry.
    pub fn get_result_geometry(&self) -> GeosResult<Geometry> {
        if self.input_geom.is_empty() {
            return Ok(self.input_geom.clone());
        }
        let mut transformer = DPTransformer {
            distance_tolerance: self.distance_tolerance,
            area_fixer: None,
        };
        transformer.transform(self.input_geom)
    }

    /// Computes and returns the simplified geometry, invoking `area_fixer` on top-level
    /// transformed `Polygon` and `MultiPolygon` results.
    pub fn get_result_geometry_with_area_fixer(
        &self,
        area_fixer: AreaFixer<'_>,
    ) -> GeosResult<Geometry> {
        if self.input_geom.is_empty() {
            return Ok(self.input_geom.clone());
        }
        let mut transformer = DPTransformer {
            distance_tolerance: self.distance_tolerance,
            area_fixer: Some(area_fixer),
        };
        transformer.transform(self.input_geom)
    }
}

struct DPTransformer<'a> {
    distance_tolerance: f64,
    area_fixer: Option<AreaFixer<'a>>,
}

impl DPTransformer<'_> {
    fn create_valid_area(
        &mut self,
        rough_area_geom: Option<Geometry>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        match (rough_area_geom, &mut self.area_fixer) {
            (Some(geom), Some(fixer)) => Ok(Some(fixer(geom)?)),
            (Some(geom), None) => {
                if geom.dimension() != Dimension::A {
                    Ok(Some(Geometry::Polygon(
                        factory.create_empty_polygon(false, false),
                    )))
                } else {
                    Ok(Some(geom))
                }
            }
            (None, _) => Ok(None),
        }
    }
}

impl GeometryTransformer for DPTransformer<'_> {
    #[inline]
    fn options(&self) -> TransformerOptions {
        TransformerOptions {
            skip_transformed_invalid_interior_rings: true,
            ..TransformerOptions::default()
        }
    }

    fn transform_coordinates(
        &mut self,
        coords: &CoordinateSequence,
        parent: GeometryRef<'_>,
    ) -> GeosResult<CoordinateSequence> {
        let preserve_ring_endpoint = parent.geometry_type_id() != GeometryTypeId::LinearRing;
        DouglasPeuckerLineSimplifier::simplify_sequence(
            coords,
            self.distance_tolerance,
            preserve_ring_endpoint,
        )
    }

    fn transform_linear_ring(
        &mut self,
        geom: &LinearRing,
        parent: Option<GeometryRef<'_>>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        let remove_degenerate_rings = matches!(parent, Some(GeometryRef::Polygon(_)));
        let simp_result = default_transform_linear_ring(self, geom, parent, factory)?;
        if remove_degenerate_rings && !matches!(simp_result, Some(Geometry::LinearRing(_))) {
            return Ok(None);
        }
        Ok(simp_result)
    }

    fn transform_polygon(
        &mut self,
        geom: &Polygon,
        parent: Option<GeometryRef<'_>>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        let rough_geom = default_transform_polygon(self, geom, parent, factory)?;
        if matches!(parent, Some(GeometryRef::MultiPolygon(_))) {
            return Ok(rough_geom);
        }
        self.create_valid_area(rough_geom, factory)
    }

    fn transform_multi_polygon(
        &mut self,
        geom: &MultiPolygon,
        parent: Option<GeometryRef<'_>>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        let rough_geom = default_transform_multi_polygon(self, geom, parent, factory)?;
        self.create_valid_area(rough_geom, factory)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateXY, CoordinateXYZM};

    #[test]
    fn dp_line_simplifier_basic_and_zm_preservation() {
        let seq = CoordinateSequence::from_xyzm(&[
            CoordinateXYZM::new(0.0, 0.0, 1.0, 10.0),
            CoordinateXYZM::new(5.0, 0.2, 2.0, 20.0),
            CoordinateXYZM::new(10.0, 0.0, 3.0, 30.0),
            CoordinateXYZM::new(15.0, 5.0, 4.0, 40.0),
            CoordinateXYZM::new(20.0, 0.0, 5.0, 50.0),
        ]);

        let out = DouglasPeuckerLineSimplifier::simplify_sequence(&seq, 0.5, true).unwrap();
        assert!(out.has_z());
        assert!(out.has_m());
        assert_eq!(out.len(), 4);
        assert_eq!(out.get_xyzm(0), CoordinateXYZM::new(0.0, 0.0, 1.0, 10.0));
        assert_eq!(out.get_xyzm(1), CoordinateXYZM::new(10.0, 0.0, 3.0, 30.0));
        assert_eq!(out.get_xyzm(2), CoordinateXYZM::new(15.0, 5.0, 4.0, 40.0));
        assert_eq!(out.get_xyzm(3), CoordinateXYZM::new(20.0, 0.0, 5.0, 50.0));

        // Large tolerance collapses to endpoints only
        let out_large = DouglasPeuckerLineSimplifier::simplify_sequence(&seq, 10.0, true).unwrap();
        assert_eq!(out_large.len(), 2);
        assert_eq!(out_large.get_xy(0), CoordinateXY::new(0.0, 0.0));
        assert_eq!(out_large.get_xy(1), CoordinateXY::new(20.0, 0.0));

        // NaN tolerance rejected
        assert!(DouglasPeuckerLineSimplifier::simplify_sequence(&seq, f64::NAN, true).is_err());
    }

    #[test]
    fn dp_line_simplifier_ring_endpoint_simplification() {
        // Square with start/end vertex collinear on the bottom edge at (5, 0)
        let ring = CoordinateSequence::from_xy(&[
            CoordinateXY::new(5.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(10.0, 10.0),
            CoordinateXY::new(0.0, 10.0),
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(5.0, 0.0),
        ]);

        // preserve_closed_endpoint = false removes (5, 0) and re-closes at (10, 0)
        let simplified =
            DouglasPeuckerLineSimplifier::simplify_sequence(&ring, 0.1, false).unwrap();
        assert_eq!(simplified.len(), 5);
        assert_eq!(simplified.get_xy(0), CoordinateXY::new(10.0, 0.0));
        assert_eq!(simplified.get_xy(4), CoordinateXY::new(10.0, 0.0));

        // preserve_closed_endpoint = true keeps (5, 0)
        let preserved = DouglasPeuckerLineSimplifier::simplify_sequence(&ring, 0.1, true).unwrap();
        assert_eq!(preserved.len(), 6);
        assert_eq!(preserved.get_xy(0), CoordinateXY::new(5.0, 0.0));
    }

    #[test]
    fn dp_simplifier_polygon_hole_collapse_and_area_fixer_hook() {
        let gf = GeometryFactory::with_srid(4326);
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(50.0, 0.0),
                CoordinateXY::new(100.0, 0.0),
                CoordinateXY::new(100.0, 100.0),
                CoordinateXY::new(0.0, 100.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let tiny_hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(50.0, 50.0),
                CoordinateXY::new(50.1, 50.0),
                CoordinateXY::new(50.1, 50.1),
                CoordinateXY::new(50.0, 50.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon(shell, vec![tiny_hole]).unwrap().into();

        // Tolerance 1.0 collapses the tiny hole (skipped) while keeping the square shell
        let simp = DouglasPeuckerSimplifier::simplify(&poly, 1.0).unwrap();
        let out_poly = simp.as_polygon().unwrap();
        assert_eq!(out_poly.num_interior_rings(), 0);
        assert_eq!(out_poly.exterior_ring().num_points(), 5);
        assert_eq!(out_poly.srid(), 4326);

        // Huge tolerance collapses the entire polygon to POLYGON EMPTY
        let collapsed = DouglasPeuckerSimplifier::simplify(&poly, 200.0).unwrap();
        assert_eq!(collapsed.geometry_type_id(), GeometryTypeId::Polygon);
        assert!(collapsed.is_empty());

        // MultiPolygon calls area_fixer once at MultiPolygon level, not per child polygon
        let mp: Geometry = gf
            .create_multi_polygon(vec![
                poly.as_polygon().unwrap().clone(),
                poly.as_polygon().unwrap().clone(),
            ])
            .into();
        let mut calls = 0usize;
        let _ = DouglasPeuckerSimplifier::simplify_with_area_fixer(&mp, 1.0, |g| {
            calls += 1;
            Ok(g)
        })
        .unwrap();
        assert_eq!(calls, 1);

        // Negative tolerance rejected
        assert!(DouglasPeuckerSimplifier::simplify(&poly, -1.0).is_err());
    }

    #[test]
    fn dp_simplifier_empty_and_point_and_closed_linestring() {
        let gf = GeometryFactory::new();
        let empty: Geometry = gf.create_empty_line_string(true, false).into();
        let res = DouglasPeuckerSimplifier::simplify(&empty, 1.0).unwrap();
        assert!(res.is_empty());
        assert!(res.has_z());

        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(3.0, 4.0)).into();
        let res_pt = DouglasPeuckerSimplifier::simplify(&pt, 1.0).unwrap();
        assert!(res_pt.equals_identical(&pt));

        // Closed LineString (not LinearRing) preserves its start/end vertex
        let closed_ls: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
            ]))
            .unwrap()
            .into();
        let res_ls = DouglasPeuckerSimplifier::simplify(&closed_ls, 0.1).unwrap();
        assert_eq!(res_ls.as_line_string().unwrap().num_points(), 6);
    }

    #[test]
    fn dp_simplifier_zero_tolerance_collinear_multipolygon_collapse_and_large_line() {
        let gf = GeometryFactory::new();

        // Zero tolerance removes strictly collinear intermediate points
        let collinear: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap()
            .into();
        let simp_zero = DouglasPeuckerSimplifier::simplify(&collinear, 0.0).unwrap();
        assert_eq!(simp_zero.as_line_string().unwrap().num_points(), 2);

        // MultiPolygon where all child polygons collapse produces MULTIPOLYGON EMPTY
        let tiny1 = gf
            .create_polygon_shell(
                gf.create_linear_ring(CoordinateSequence::from_xy(&[
                    CoordinateXY::new(0.0, 0.0),
                    CoordinateXY::new(1.0, 0.0),
                    CoordinateXY::new(1.0, 1.0),
                    CoordinateXY::new(0.0, 0.0),
                ]))
                .unwrap(),
            )
            .unwrap();
        let tiny2 = gf
            .create_polygon_shell(
                gf.create_linear_ring(CoordinateSequence::from_xy(&[
                    CoordinateXY::new(10.0, 0.0),
                    CoordinateXY::new(11.0, 0.0),
                    CoordinateXY::new(11.0, 1.0),
                    CoordinateXY::new(10.0, 0.0),
                ]))
                .unwrap(),
            )
            .unwrap();
        let mp_all_tiny: Geometry = gf.create_multi_polygon(vec![tiny1.clone(), tiny2]).into();
        let mp_empty = DouglasPeuckerSimplifier::simplify(&mp_all_tiny, 10.0).unwrap();
        assert_eq!(mp_empty.geometry_type_id(), GeometryTypeId::MultiPolygon);
        assert!(mp_empty.is_empty());

        // MultiPolygon where one survives and one collapses returns the surviving Polygon
        let big = gf
            .create_polygon_shell(
                gf.create_linear_ring(CoordinateSequence::from_xy(&[
                    CoordinateXY::new(0.0, 0.0),
                    CoordinateXY::new(100.0, 0.0),
                    CoordinateXY::new(100.0, 100.0),
                    CoordinateXY::new(0.0, 100.0),
                    CoordinateXY::new(0.0, 0.0),
                ]))
                .unwrap(),
            )
            .unwrap();
        let mp_mixed: Geometry = gf.create_multi_polygon(vec![tiny1, big]).into();
        let mp_one = DouglasPeuckerSimplifier::simplify(&mp_mixed, 10.0).unwrap();
        assert_eq!(mp_one.geometry_type_id(), GeometryTypeId::Polygon);
        assert!(!mp_one.is_empty());

        // Large 10,000-vertex monotonic zigzag exercises iterative stack without overflow
        let coords: Vec<CoordinateXY> = (0..10_000)
            .map(|i| CoordinateXY::new(i as f64, (i as f64 * 0.01).sin() * 0.001))
            .collect();
        let big_seq = CoordinateSequence::from_xy(&coords);
        let simp_big =
            DouglasPeuckerLineSimplifier::simplify_sequence(&big_seq, 0.01, true).unwrap();
        assert_eq!(simp_big.len(), 2);
        assert_eq!(simp_big.get_xy(0), coords[0]);
        assert_eq!(simp_big.get_xy(1), *coords.last().unwrap());
    }
}
