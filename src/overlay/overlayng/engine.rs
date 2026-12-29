//! Core OverlayNG execution engine and precision reducer:
//! - [`OverlayNG`] (`OverlayNG.h` / `OverlayNG.cpp`)
//! - [`PrecisionReducer`] (`PrecisionReducer.h` / `PrecisionReducer.cpp`)

use crate::core::{Dimension, GeosError, GeosResult, Location, PrecisionModel};
use crate::geom::{Geometry, GeometryFactory};
use crate::noding::Noder;

use super::edge::EdgeNodingBuilder;
use super::elevation::ElevationModel;
use super::graph::{OverlayGraph, OverlayLabeller};
use super::input::InputGeometry;
use super::label::{OverlayLabel, OverlayOpCode};
use super::line_builder::LineBuilder;
use super::point_builder::{IntersectionPointBuilder, OverlayMixedPoints, OverlayPoints};
use super::polygon_builder::PolygonBuilder;
use super::util::OverlayUtil;

// ============================================================================
// OverlayNG
// ============================================================================

/// Computes the set-theoretic geometric overlay (`Intersection`, `Union`,
/// `Difference`, `SymDifference`) of one or two [`Geometry`] inputs using a
/// configurable [`PrecisionModel`] and noding strategy
/// (`geos::operation::overlayng::OverlayNG`).
pub struct OverlayNG<'a> {
    pm: Option<&'a PrecisionModel>,
    input_geom: InputGeometry<'a>,
    geom_fact: GeometryFactory,
    op_code: OverlayOpCode,
    noder: Option<&'a mut (dyn Noder + 'a)>,
    is_strict_mode: bool,
    is_optimized: bool,
    is_area_result_only: bool,
    is_output_edges: bool,
    is_output_result_edges: bool,
    is_output_noded_edges: bool,
}

impl<'a> OverlayNG<'a> {
    /// Default strict-mode setting (`OverlayNG::STRICT_MODE_DEFAULT = false`),
    /// matching original JTS/GEOS overlay semantics.
    pub const STRICT_MODE_DEFAULT: bool = false;

    /// `OverlayNG::INTERSECTION = 1`.
    pub const INTERSECTION: i32 = OverlayOpCode::INTERSECTION;
    /// `OverlayNG::UNION = 2`.
    pub const UNION: i32 = OverlayOpCode::UNION;
    /// `OverlayNG::DIFFERENCE = 3`.
    pub const DIFFERENCE: i32 = OverlayOpCode::DIFFERENCE;
    /// `OverlayNG::SYMDIFFERENCE = 4`.
    pub const SYMDIFFERENCE: i32 = OverlayOpCode::SYMDIFFERENCE;

    /// Creates an `OverlayNG` using `geom0`'s precision model and factory.
    #[inline]
    pub fn new(geom0: &'a Geometry, geom1: Option<&'a Geometry>, op_code: OverlayOpCode) -> Self {
        Self::with_precision_model(geom0, geom1, Some(geom0.precision_model()), op_code)
    }

    /// Creates an `OverlayNG` using an explicit [`PrecisionModel`] (or `None` for
    /// floating) and `geom0`'s factory.
    #[inline]
    pub fn with_precision_model(
        geom0: &'a Geometry,
        geom1: Option<&'a Geometry>,
        pm: Option<&'a PrecisionModel>,
        op_code: OverlayOpCode,
    ) -> Self {
        Self {
            pm,
            input_geom: InputGeometry::new(geom0, geom1),
            geom_fact: geom0.factory(),
            op_code,
            noder: None,
            is_strict_mode: Self::STRICT_MODE_DEFAULT,
            is_optimized: true,
            is_area_result_only: false,
            is_output_edges: false,
            is_output_result_edges: false,
            is_output_noded_edges: false,
        }
    }

    /// Creates an `OverlayNG` using `geom_fact` and its [`PrecisionModel`].
    #[inline]
    pub fn with_factory(
        geom0: &'a Geometry,
        geom1: Option<&'a Geometry>,
        geom_fact: &'a GeometryFactory,
        op_code: OverlayOpCode,
    ) -> Self {
        Self {
            pm: Some(geom_fact.precision_model()),
            input_geom: InputGeometry::new(geom0, geom1),
            geom_fact: *geom_fact,
            op_code,
            noder: None,
            is_strict_mode: Self::STRICT_MODE_DEFAULT,
            is_optimized: true,
            is_area_result_only: false,
            is_output_edges: false,
            is_output_result_edges: false,
            is_output_noded_edges: false,
        }
    }

    /// Creates a unary-union `OverlayNG` on `geom0` with optional precision model `pm`.
    #[inline]
    pub fn for_union(geom0: &'a Geometry, pm: Option<&'a PrecisionModel>) -> Self {
        Self::with_precision_model(geom0, None, pm, OverlayOpCode::Union)
    }

    /// Enables or disables clipping/limiting optimizations (`OverlayNG::setOptimized`).
    #[inline]
    pub fn set_optimized(&mut self, is_optimized: bool) {
        self.is_optimized = is_optimized;
    }

    /// Enables or disables strict result semantics (`OverlayNG::setStrictMode`).
    #[inline]
    pub fn set_strict_mode(&mut self, is_strict_mode: bool) {
        self.is_strict_mode = is_strict_mode;
    }

    /// Restricts result extraction to areal components only (`OverlayNG::setAreaResultOnly`).
    #[inline]
    pub fn set_area_result_only(&mut self, area_result_only: bool) {
        self.is_area_result_only = area_result_only;
    }

    /// Outputs all labelled graph edges as linework (`OverlayNG::setOutputEdges`).
    #[inline]
    pub fn set_output_edges(&mut self, is_output_edges: bool) {
        self.is_output_edges = is_output_edges;
    }

    /// Outputs result-area graph edges as linework (`OverlayNG::setOutputResultEdges`).
    #[inline]
    pub fn set_output_result_edges(&mut self, is_output_result_edges: bool) {
        self.is_output_result_edges = is_output_result_edges;
    }

    /// Outputs noded graph edges prior to labelling (`OverlayNG::setOutputNodedEdges`).
    #[inline]
    pub fn set_output_noded_edges(&mut self, is_output_noded_edges: bool) {
        self.is_output_edges = true;
        self.is_output_noded_edges = is_output_noded_edges;
    }

    /// Sets a custom [`Noder`] to use instead of the precision-model default (`OverlayNG::setNoder`).
    #[inline]
    pub fn set_noder(&mut self, noder: &'a mut (dyn Noder + 'a)) {
        self.noder = Some(noder);
    }

    /// Tests whether a point with topological `label` is in the result of `op_code`
    /// (`OverlayNG::isResultOfOpPoint`).
    #[inline]
    pub const fn is_result_of_op_point(label: &OverlayLabel, op_code: OverlayOpCode) -> bool {
        op_code.is_result_of_op_point(label)
    }

    /// Tests whether a point with locations `(loc0, loc1)` is in the result of `op_code`
    /// (`OverlayNG::isResultOfOp`).
    #[inline]
    pub const fn is_result_of_op(op_code: OverlayOpCode, loc0: Location, loc1: Location) -> bool {
        op_code.is_result_of_op(loc0, loc1)
    }

    /// Computes an overlay using `geom0`'s precision model (`OverlayNG::overlay(g0, g1, op)`).
    #[inline]
    pub fn overlay(
        geom0: &Geometry,
        geom1: &Geometry,
        op_code: OverlayOpCode,
    ) -> GeosResult<Geometry> {
        OverlayNG::new(geom0, Some(geom1), op_code).get_result()
    }

    /// Computes an overlay using an explicit precision model (`OverlayNG::overlay(g0, g1, op, pm)`).
    #[inline]
    pub fn overlay_with_pm(
        geom0: &Geometry,
        geom1: &Geometry,
        op_code: OverlayOpCode,
        pm: Option<&PrecisionModel>,
    ) -> GeosResult<Geometry> {
        OverlayNG::with_precision_model(geom0, Some(geom1), pm, op_code).get_result()
    }

    /// Computes an overlay using an explicit precision model and optional custom [`Noder`]
    /// (`OverlayNG::overlay(g0, g1, op, pm, noder)`).
    #[inline]
    pub fn overlay_with_pm_and_noder<'b>(
        geom0: &'b Geometry,
        geom1: &'b Geometry,
        op_code: OverlayOpCode,
        pm: Option<&'b PrecisionModel>,
        noder: Option<&'b mut (dyn Noder + 'b)>,
    ) -> GeosResult<Geometry> {
        let mut ov = OverlayNG::with_precision_model(geom0, Some(geom1), pm, op_code);
        if let Some(n) = noder {
            ov.set_noder(n);
        }
        ov.get_result()
    }

    /// Computes an overlay using a custom [`Noder`] and floating precision
    /// (`OverlayNG::overlay(g0, g1, op, noder)`).
    #[inline]
    pub fn overlay_with_noder<'b>(
        geom0: &'b Geometry,
        geom1: &'b Geometry,
        op_code: OverlayOpCode,
        noder: &'b mut (dyn Noder + 'b),
    ) -> GeosResult<Geometry> {
        let mut ov = OverlayNG::with_precision_model(geom0, Some(geom1), None, op_code);
        ov.set_noder(noder);
        ov.get_result()
    }

    /// Computes a single-geometry union with `pm` (`OverlayNG::geomunion(geom, pm)`).
    #[inline]
    pub fn geom_union(geom: &Geometry, pm: Option<&PrecisionModel>) -> GeosResult<Geometry> {
        OverlayNG::for_union(geom, pm).get_result()
    }

    /// Computes a single-geometry union with `pm` and optional custom [`Noder`] in strict mode
    /// (`OverlayNG::geomunion(geom, pm, noder)`).
    #[inline]
    pub fn geom_union_with_noder<'b>(
        geom: &'b Geometry,
        pm: Option<&'b PrecisionModel>,
        noder: Option<&'b mut (dyn Noder + 'b)>,
    ) -> GeosResult<Geometry> {
        let mut ov = OverlayNG::for_union(geom, pm);
        if let Some(n) = noder {
            ov.set_noder(n);
        }
        ov.set_strict_mode(true);
        ov.get_result()
    }

    /// Executes the overlay computation and returns the resulting [`Geometry`]
    /// (`OverlayNG::getResult`).
    pub fn get_result(&mut self) -> GeosResult<Geometry> {
        let ig0 = self
            .input_geom
            .get_geometry(0)
            .ok_or_else(|| GeosError::illegal_argument("OverlayNG requires primary geometry"))?;
        let ig1 = self.input_geom.get_geometry(1);

        if OverlayUtil::is_empty_result(self.op_code, Some(ig0), ig1, self.pm) {
            return self.create_empty_result();
        }

        let mut elev_model = ElevationModel::create(ig0, ig1);

        let mut result = if self.input_geom.is_all_points() {
            OverlayPoints::overlay(
                self.op_code,
                ig0,
                ig1.expect("is_all_points guarantees geom1"),
                self.pm,
            )?
        } else if !self.input_geom.is_single() && self.input_geom.has_points() {
            OverlayMixedPoints::overlay(
                self.op_code,
                ig0,
                ig1.expect("not single guarantees geom1"),
                self.pm,
                self.noder.take(),
            )?
        } else {
            self.compute_edge_overlay()?
        };

        elev_model.populate_z(&mut result);

        Ok(result)
    }

    fn compute_edge_overlay(&mut self) -> GeosResult<Geometry> {
        let ig0 = self
            .input_geom
            .get_geometry(0)
            .ok_or_else(|| GeosError::illegal_argument("OverlayNG requires primary geometry"))?;
        let ig1 = self.input_geom.get_geometry(1);

        let mut noding_builder = EdgeNodingBuilder::new(self.pm, self.noder.take());

        if self.is_optimized {
            if let Some(clip_env) =
                OverlayUtil::clipping_envelope(self.op_code, &self.input_geom, self.pm)
            {
                noding_builder.set_clip_envelope(clip_env);
            }
        }

        let edges = noding_builder.build(ig0, ig1)?;

        self.input_geom
            .set_collapsed(0, !noding_builder.has_edges_for(0));
        self.input_geom
            .set_collapsed(1, !noding_builder.has_edges_for(1));

        let mut graph = OverlayGraph::with_capacity(edges.len());
        for e in edges {
            graph.add_edge(e)?;
        }

        if self.is_output_noded_edges {
            return OverlayUtil::to_lines(&graph, self.is_output_edges, &self.geom_fact);
        }

        self.label_graph(&mut graph)?;

        if self.is_output_edges || self.is_output_result_edges {
            return OverlayUtil::to_lines(&graph, self.is_output_edges, &self.geom_fact);
        }

        let result = self.extract_result(self.op_code, &mut graph)?;

        if OverlayUtil::is_floating(self.pm) {
            let is_area_consistent = OverlayUtil::is_result_area_consistent(
                self.input_geom.get_geometry(0),
                self.input_geom.get_geometry(1),
                self.op_code,
                &result,
            );
            if !is_area_consistent {
                return Err(GeosError::topology(
                    "Result area inconsistent with overlay operation",
                ));
            }
        }

        Ok(result)
    }

    fn label_graph(&self, graph: &mut OverlayGraph) -> GeosResult<()> {
        let mut labeller = OverlayLabeller::new(graph, &self.input_geom);
        labeller.compute_labelling()?;
        labeller.mark_result_area_edges(self.op_code);
        labeller.unmark_duplicate_edges_from_result_area();
        Ok(())
    }

    fn extract_result(
        &self,
        op_code: OverlayOpCode,
        graph: &mut OverlayGraph,
    ) -> GeosResult<Geometry> {
        let is_allow_mixed_int_result = !self.is_strict_mode;

        // Build polygons
        let result_area_edges = graph.result_area_edges();
        let poly_builder = PolygonBuilder::new(graph, &result_area_edges, &self.geom_fact)?;
        let result_poly_list = poly_builder.into_polygons()?;
        let has_result_area_components = !result_poly_list.is_empty();

        let mut result_line_list = Vec::new();
        let mut result_point_list = Vec::new();

        if !self.is_area_result_only {
            let allow_result_lines = !has_result_area_components
                || is_allow_mixed_int_result
                || matches!(op_code, OverlayOpCode::SymDifference | OverlayOpCode::Union);

            if allow_result_lines {
                let mut line_builder = LineBuilder::new(
                    &self.input_geom,
                    graph,
                    has_result_area_components,
                    op_code,
                    &self.geom_fact,
                );
                line_builder.set_strict_mode(self.is_strict_mode);
                result_line_list = line_builder.get_lines()?;
            }

            let has_result_components = has_result_area_components || !result_line_list.is_empty();
            let allow_result_points = !has_result_components || is_allow_mixed_int_result;
            if op_code == OverlayOpCode::Intersection && allow_result_points {
                let mut point_builder = IntersectionPointBuilder::new(graph, &self.geom_fact);
                point_builder.set_strict_mode(self.is_strict_mode);
                result_point_list = point_builder.get_points();
            }
        }

        if result_poly_list.is_empty()
            && result_line_list.is_empty()
            && result_point_list.is_empty()
        {
            return self.create_empty_result();
        }

        OverlayUtil::create_result_geometry(
            result_poly_list,
            result_line_list,
            result_point_list,
            &self.geom_fact,
        )
    }

    fn create_empty_result(&self) -> GeosResult<Geometry> {
        let coord_dim = OverlayUtil::result_coordinate_dimension(
            self.input_geom.get_coordinate_dimension(0),
            self.input_geom.get_coordinate_dimension(1),
        );
        let result_dim = OverlayUtil::result_dimension(
            self.op_code,
            self.input_geom.get_dimension(0),
            self.input_geom.get_dimension(1),
        );
        OverlayUtil::create_empty_result(result_dim, coord_dim as usize, &self.geom_fact)
    }
}

// ============================================================================
// PrecisionReducer
// ============================================================================

/// Reduces the precision of a geometry by snap-rounding it via [`OverlayNG`]
/// (`geos::operation::overlayng::PrecisionReducer`).
pub struct PrecisionReducer;

impl PrecisionReducer {
    /// Reduces `geom` to `pm`, optionally replacing the output geometry's
    /// [`PrecisionModel`] (`PrecisionReducer::reducePrecision`).
    pub fn reduce_precision(
        geom: &Geometry,
        pm: &PrecisionModel,
        replace_precision_model: bool,
    ) -> GeosResult<Geometry> {
        let gf = GeometryFactory::with_precision_and_srid(*pm, geom.srid());
        let mut ov = if replace_precision_model {
            OverlayNG::with_factory(geom, None, &gf, OverlayOpCode::Union)
        } else {
            OverlayNG::with_precision_model(geom, None, Some(pm), OverlayOpCode::Union)
        };

        // Ensure reducing an area only produces polygonal results (no collapse lines)
        if geom.dimension() == Dimension::A {
            ov.set_area_result_only(true);
        }

        ov.get_result()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{Coordinate, CoordinateSequence, CoordinateXY};
    use crate::geom::GeometryTypeId;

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
    fn overlayng_boolean_ops_on_overlapping_squares() {
        let gf = GeometryFactory::new();
        let a = square(&gf, 0.0, 0.0, 10.0, 10.0);
        let b = square(&gf, 5.0, 5.0, 15.0, 15.0);

        let inter = OverlayNG::overlay(&a, &b, OverlayOpCode::Intersection).unwrap();
        assert_eq!(inter.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((inter.area() - 25.0).abs() < 1e-12);

        let union = OverlayNG::overlay(&a, &b, OverlayOpCode::Union).unwrap();
        assert_eq!(union.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((union.area() - 175.0).abs() < 1e-12);

        let diff = OverlayNG::overlay(&a, &b, OverlayOpCode::Difference).unwrap();
        assert_eq!(diff.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((diff.area() - 75.0).abs() < 1e-12);

        let sym = OverlayNG::overlay(&a, &b, OverlayOpCode::SymDifference).unwrap();
        assert_eq!(sym.geometry_type_id(), GeometryTypeId::MultiPolygon);
        assert!((sym.area() - 150.0).abs() < 1e-12);
    }

    #[test]
    fn overlayng_strict_vs_non_strict_mixed_intersection() {
        let gf = GeometryFactory::new();
        // Two polygons that overlap on [0,10]x[0,10] AND touch along a boundary spike / corner
        let a = square(&gf, 0.0, 0.0, 10.0, 10.0);
        let b = square(&gf, 10.0, 0.0, 20.0, 10.0);

        // Edge-touching polygons: intersection is a LineString of length 10 in both modes
        let touch_line = OverlayNG::overlay(&a, &b, OverlayOpCode::Intersection).unwrap();
        assert_eq!(touch_line.geometry_type_id(), GeometryTypeId::LineString);
        assert!((touch_line.length() - 10.0).abs() < 1e-12);

        // Corner-touching polygons: intersection is a Point at (10,10)
        let c = square(&gf, 10.0, 10.0, 20.0, 20.0);
        let touch_pt = OverlayNG::overlay(&a, &c, OverlayOpCode::Intersection).unwrap();
        assert_eq!(touch_pt.geometry_type_id(), GeometryTypeId::Point);
        assert_eq!(touch_pt.coordinate(), Some(CoordinateXY::new(10.0, 10.0)));

        // Non-strict vs strict when two polygons share BOTH an overlapping area and a separate corner touch
        let mp_b: Geometry = gf
            .create_multi_polygon(vec![
                gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                    CoordinateXY::new(5.0, 0.0),
                    CoordinateXY::new(5.0, 5.0),
                    CoordinateXY::new(15.0, 5.0),
                    CoordinateXY::new(15.0, 0.0),
                    CoordinateXY::new(5.0, 0.0),
                ]))
                .unwrap(),
                gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                    CoordinateXY::new(10.0, 10.0),
                    CoordinateXY::new(10.0, 15.0),
                    CoordinateXY::new(15.0, 15.0),
                    CoordinateXY::new(15.0, 10.0),
                    CoordinateXY::new(10.0, 10.0),
                ]))
                .unwrap(),
            ])
            .into();

        let mut ov_non_strict = OverlayNG::new(&a, Some(&mp_b), OverlayOpCode::Intersection);
        ov_non_strict.set_strict_mode(false);
        let res_ns = ov_non_strict.get_result().unwrap();
        assert_eq!(
            res_ns.geometry_type_id(),
            GeometryTypeId::GeometryCollection
        );

        let mut ov_strict = OverlayNG::new(&a, Some(&mp_b), OverlayOpCode::Intersection);
        ov_strict.set_strict_mode(true);
        let res_s = ov_strict.get_result().unwrap();
        assert_eq!(res_s.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((res_s.area() - 25.0).abs() < 1e-12);
    }

    #[test]
    fn overlayng_z_interpolation_and_precision_reducer() {
        let gf = GeometryFactory::new();
        let line_a: Geometry = gf
            .create_line_string(CoordinateSequence::from_xyz(&[
                Coordinate::new_xyz(0.0, 0.0, 10.0),
                Coordinate::new_xyz(10.0, 10.0, 10.0),
            ]))
            .unwrap()
            .into();
        let line_b: Geometry = gf
            .create_line_string(CoordinateSequence::from_xyz(&[
                Coordinate::new_xyz(0.0, 10.0, 20.0),
                Coordinate::new_xyz(10.0, 0.0, 20.0),
            ]))
            .unwrap()
            .into();

        let inter = OverlayNG::overlay(&line_a, &line_b, OverlayOpCode::Intersection).unwrap();
        assert_eq!(inter.geometry_type_id(), GeometryTypeId::Point);
        assert!(inter.has_z());
        let z = inter.as_point().unwrap().z().unwrap();
        assert!((z - 15.0).abs() < 1e-12);

        // PrecisionReducer rounds polygon to grid 1.0 and drops collapsed slivers
        let poly = square(&gf, 0.12, 0.14, 10.88, 10.91);
        let pm = PrecisionModel::fixed(1.0);
        let reduced = PrecisionReducer::reduce_precision(&poly, &pm, true).unwrap();
        assert_eq!(reduced.geometry_type_id(), GeometryTypeId::Polygon);
        assert_eq!(reduced.precision_model(), &pm);
        assert!((reduced.area() - 121.0).abs() < 1e-12);
    }

    #[test]
    fn overlayng_curved_circle_and_square_intersection() {
        let gf = GeometryFactory::new();
        // Unit circle centered at (0, 0) as a closed CircularString CurvePolygon (area = pi)
        let circle_ring = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(0.0, 1.0),
                CoordinateXY::new(-1.0, 0.0),
                CoordinateXY::new(0.0, -1.0),
                CoordinateXY::new(1.0, 0.0),
            ]))
            .unwrap();
        let circle: Geometry = gf
            .create_curve_polygon_shell(crate::geom::Curve::CircularString(circle_ring))
            .unwrap()
            .into();
        // First-quadrant square [0..2]^2 -> intersection is quarter circle (area = pi / 4)
        let quad = square(&gf, 0.0, 0.0, 2.0, 2.0);

        let inter = OverlayNG::overlay(&circle, &quad, OverlayOpCode::Intersection).unwrap();
        assert_eq!(inter.geometry_type_id(), GeometryTypeId::CurvePolygon);
        assert!(
            (inter.area() - std::f64::consts::FRAC_PI_4).abs() < 1e-9,
            "got area {}",
            inter.area()
        );
    }

    #[test]
    fn overlayng_output_edge_modes_and_unoptimized_parity() {
        let gf = GeometryFactory::new();
        let a = square(&gf, 0.0, 0.0, 10.0, 10.0);
        let b = square(&gf, 5.0, 5.0, 15.0, 15.0);

        let mut ov_opt = OverlayNG::new(&a, Some(&b), OverlayOpCode::Intersection);
        ov_opt.set_optimized(true);
        let r_opt = ov_opt.get_result().unwrap();

        let mut ov_noopt = OverlayNG::new(&a, Some(&b), OverlayOpCode::Intersection);
        ov_noopt.set_optimized(false);
        let r_noopt = ov_noopt.get_result().unwrap();
        assert!((r_opt.area() - r_noopt.area()).abs() < 1e-12);

        let mut ov_noded = OverlayNG::new(&a, Some(&b), OverlayOpCode::Intersection);
        ov_noded.set_output_noded_edges(true);
        let noded_lines = ov_noded.get_result().unwrap();
        assert!(noded_lines.is_lineal());
        assert!(!noded_lines.is_empty());

        let mut ov_res_edges = OverlayNG::new(&a, Some(&b), OverlayOpCode::Intersection);
        ov_res_edges.set_output_result_edges(true);
        let res_edges = ov_res_edges.get_result().unwrap();
        assert!(res_edges.is_lineal());
        assert!((res_edges.length() - 20.0).abs() < 1e-12);
    }
}
