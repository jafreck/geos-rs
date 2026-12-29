//! Polygonization operation (`geos::operation::polygonize::Polygonizer`) matching
//! GEOS 3.15.1 (`include/geos/operation/polygonize/Polygonizer.h` and
//! `src/operation/polygonize/Polygonizer.cpp`).

use crate::core::{GeosError, GeosResult};
use crate::geom::{
    Curve, Geometry, GeometryComponentFilter, GeometryRef, Polygon, SimpleCurve, SimpleCurveRef,
    Surface,
};

use crate::polygonize::edge_ring::EdgeRing;
use crate::polygonize::graph::{EdgeRingId, PolygonizeGraph};
use crate::polygonize::hole_assigner::HoleAssigner;

/// Polygonizes a set of geometries containing linework that represents the edges
/// of a planar graph (`geos::operation::polygonize::Polygonizer`).
///
/// All 13 geometry types are accepted as input; constituent linear and circular
/// curve components are extracted and added to the internal [`PolygonizeGraph`].
/// Edges must be noded so they only meet at endpoints.
///
/// Three classes of topological errors are reported alongside formed surfaces:
/// - **Dangles**: edges with one or both endpoints not incident on another edge.
/// - **Cut edges**: edges connected at both ends that do not bound a polygon.
/// - **Invalid ring lines**: edges forming invalid rings (e.g. self-intersecting
///   or collapsed rings), deduplicated to omit outer duplicate rings.
///
/// When constructed with `only_polygonal = true` ([`Self::with_only_polygonal`]
/// or [`Self::only_polygonal`]), only an edge-disjoint subset of surfaces that
/// forms a valid polygonal geometry (including holes and nested islands) is
/// extracted.
#[derive(Debug)]
pub struct Polygonizer {
    extract_only_polygonal: bool,
    computed: bool,
    graph: Option<PolygonizeGraph>,
    dangles: Vec<SimpleCurve>,
    cut_edges: Vec<SimpleCurve>,
    invalid_ring_lines: Vec<Curve>,
    poly_list: Vec<Surface>,
}

impl Default for Polygonizer {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl Polygonizer {
    /// Creates a [`Polygonizer`] that extracts all formed surfaces
    /// (`extractOnlyPolygonal = false`).
    #[inline]
    pub const fn new() -> Self {
        Self::with_only_polygonal(false)
    }

    /// Creates a [`Polygonizer`] with explicit `only_polygonal` mode
    /// (`Polygonizer::Polygonizer(bool onlyPolygonal)`).
    ///
    /// When `only_polygonal` is `true`, only surfaces forming a valid edge-disjoint
    /// polygonal geometry are extracted.
    #[inline]
    pub const fn with_only_polygonal(only_polygonal: bool) -> Self {
        Self {
            extract_only_polygonal: only_polygonal,
            computed: false,
            graph: None,
            dangles: Vec::new(),
            cut_edges: Vec::new(),
            invalid_ring_lines: Vec::new(),
            poly_list: Vec::new(),
        }
    }

    /// Creates a [`Polygonizer`] configured with `only_polygonal = true`.
    #[inline]
    pub const fn only_polygonal() -> Self {
        Self::with_only_polygonal(true)
    }

    /// Returns `true` if this polygonizer extracts only edge-disjoint valid
    /// polygonal surfaces.
    #[inline]
    pub const fn is_extract_only_polygonal(&self) -> bool {
        self.extract_only_polygonal
    }

    /// Adds a collection of [`Geometry`] references to be polygonized
    /// (`Polygonizer::add(std::vector<const Geometry*>*)`).
    ///
    /// May be called multiple times. Any dimension of geometry may be added;
    /// all constituent curve components are extracted.
    pub fn add_all<'a>(
        &mut self,
        geometries: impl IntoIterator<Item = &'a Geometry>,
    ) -> GeosResult<()> {
        for g in geometries {
            self.add(g)?;
        }
        Ok(())
    }

    /// Adds a [`Geometry`] to the linework to be polygonized
    /// (`Polygonizer::add(const Geometry*)`).
    ///
    /// May be called multiple times. Any dimension of geometry may be added;
    /// all constituent curve components are extracted.
    pub fn add(&mut self, geometry: &Geometry) -> GeosResult<()> {
        self.add_ref(geometry.as_ref())
    }

    /// Adds a borrowed [`GeometryRef`] to the linework to be polygonized.
    pub fn add_ref(&mut self, geometry: GeometryRef<'_>) -> GeosResult<()> {
        let mut adder = SimpleCurveAdder {
            pol: self,
            err: None,
        };
        geometry.apply_component_filter_ro(&mut adder);
        match adder.err {
            Some(err) => Err(err),
            None => Ok(()),
        }
    }

    /// Adds a single [`SimpleCurve`] (`LineString`, `LinearRing`, or `CircularString`)
    /// to the polygonization graph (`Polygonizer::add(const SimpleCurve*)`).
    pub fn add_simple_curve(&mut self, line: SimpleCurve) -> GeosResult<()> {
        // Create a new graph using the factory from the first input curve.
        let graph = self
            .graph
            .get_or_insert_with(|| PolygonizeGraph::new(line.factory()));
        graph.add_edge(line)?;
        Ok(())
    }

    /// Adds a borrowed [`SimpleCurveRef`] to the polygonization graph.
    pub fn add_simple_curve_ref(&mut self, line: SimpleCurveRef<'_>) -> GeosResult<()> {
        let owned = match line {
            SimpleCurveRef::LineString(ls) => SimpleCurve::LineString(ls.clone()),
            SimpleCurveRef::LinearRing(lr) => SimpleCurve::LinearRing(lr.clone()),
            SimpleCurveRef::CircularString(cs) => SimpleCurve::CircularString(cs.clone()),
        };
        self.add_simple_curve(owned)
    }

    /// Returns the list of linear [`Polygon`]s formed by polygonization
    /// (`Polygonizer::getPolygons`).
    ///
    /// Any `CurvePolygon`s formed are omitted for backward-compatibility with
    /// callers expecting `Polygon`s (use [`Self::get_surfaces`] to retrieve both
    /// `Polygon`s and `CurvePolygon`s).
    ///
    /// Ownership is transferred to the caller; subsequent calls return an empty
    /// `Vec`.
    pub fn get_polygons(&mut self) -> GeosResult<Vec<Polygon>> {
        self.polygonize()?;

        let surfaces = std::mem::take(&mut self.poly_list);
        let mut ret = Vec::with_capacity(surfaces.len());
        for surf in surfaces {
            if let Surface::Polygon(poly) = surf {
                ret.push(poly);
            }
        }
        Ok(ret)
    }

    /// Returns the list of [`Surface`]s (`Polygon` and `CurvePolygon`) formed by
    /// polygonization (`Polygonizer::getSurfaces`).
    ///
    /// Ownership is transferred to the caller; subsequent calls return an empty
    /// `Vec`.
    pub fn get_surfaces(&mut self) -> GeosResult<Vec<Surface>> {
        self.polygonize()?;
        Ok(std::mem::take(&mut self.poly_list))
    }

    /// Returns the dangling lines found during polygonization
    /// (`Polygonizer::getDangles`).
    pub fn get_dangles(&mut self) -> GeosResult<&[SimpleCurve]> {
        self.polygonize()?;
        Ok(&self.dangles)
    }

    /// Returns `true` if any dangling lines were found during polygonization
    /// (`Polygonizer::hasDangles`).
    pub fn has_dangles(&mut self) -> GeosResult<bool> {
        self.polygonize()?;
        Ok(!self.dangles.is_empty())
    }

    /// Returns the cut edges found during polygonization
    /// (`Polygonizer::getCutEdges`).
    pub fn get_cut_edges(&mut self) -> GeosResult<&[SimpleCurve]> {
        self.polygonize()?;
        Ok(&self.cut_edges)
    }

    /// Returns `true` if any cut edges were found during polygonization
    /// (`Polygonizer::hasCutEdges`).
    pub fn has_cut_edges(&mut self) -> GeosResult<bool> {
        self.polygonize()?;
        Ok(!self.cut_edges.is_empty())
    }

    /// Returns the lines forming invalid rings found during polygonization
    /// (`Polygonizer::getInvalidRingLines`).
    pub fn get_invalid_ring_lines(&mut self) -> GeosResult<&[Curve]> {
        self.polygonize()?;
        Ok(&self.invalid_ring_lines)
    }

    /// Returns `true` if any invalid ring lines were found during polygonization
    /// (`Polygonizer::hasInvalidRingLines`).
    pub fn has_invalid_ring_lines(&mut self) -> GeosResult<bool> {
        self.polygonize()?;
        Ok(!self.invalid_ring_lines.is_empty())
    }

    /// Returns `true` if all input linework formed valid polygons with no cut
    /// edges, no dangles, and no invalid ring lines
    /// (`Polygonizer::allInputsFormPolygons`).
    pub fn all_inputs_form_polygons(&mut self) -> GeosResult<bool> {
        self.polygonize()?;
        Ok(self.cut_edges.is_empty()
            && self.dangles.is_empty()
            && self.invalid_ring_lines.is_empty())
    }

    /// Performs polygonization if it has not already been carried out
    /// (`Polygonizer::polygonize`).
    fn polygonize(&mut self) -> GeosResult<()> {
        if self.computed {
            return Ok(());
        }

        let Some(graph) = self.graph.as_mut() else {
            self.poly_list.clear();
            return Ok(());
        };

        graph.delete_dangles_into(&mut self.dangles);
        graph.delete_cut_edges_into(&mut self.cut_edges);

        let mut rings = graph.get_edge_rings()?;

        let mut valid_edge_ring_list = Vec::new();
        let mut invalid_rings = Vec::new();
        self.invalid_ring_lines.clear();
        Self::find_valid_rings(&mut rings, &mut valid_edge_ring_list, &mut invalid_rings);
        self.invalid_ring_lines =
            Self::extract_invalid_lines(&mut invalid_rings, graph, &mut rings);

        let (hole_list, shell_list) =
            Self::find_shells_and_holes(&valid_edge_ring_list, &mut rings);

        HoleAssigner::assign_holes_to_shells(&hole_list, &shell_list, &mut rings);

        let include_all = if self.extract_only_polygonal {
            Self::find_disjoint_shells(&shell_list, graph, &mut rings);
            false
        } else {
            true
        };

        self.poly_list = Self::extract_polygons(&shell_list, &mut rings, include_all)?;
        self.computed = true;
        Ok(())
    }

    fn find_valid_rings(
        rings: &mut [EdgeRing],
        valid_edge_ring_list: &mut Vec<EdgeRingId>,
        invalid_ring_list: &mut Vec<EdgeRingId>,
    ) {
        for (idx, er) in rings.iter_mut().enumerate() {
            let ring_id = EdgeRingId::new(idx);
            er.compute_valid();
            if er.is_valid() {
                valid_edge_ring_list.push(ring_id);
            } else {
                invalid_ring_list.push(ring_id);
            }
        }
    }

    /// Extracts unique lines for invalid rings, discarding rings which correspond
    /// to outer rings and hence contain duplicate linework
    /// (`Polygonizer::extractInvalidLines`).
    fn extract_invalid_lines(
        invalid_rings: &mut [EdgeRingId],
        graph: &PolygonizeGraph,
        rings: &mut [EdgeRing],
    ) -> Vec<Curve> {
        // Sort rings by increasing envelope area so inner rings are processed
        // before outer rings containing them, allowing outer duplicate invalid
        // rings to be discarded.
        invalid_rings.sort_by(|a, b| {
            let area_a = rings[a.index()].envelope().area();
            let area_b = rings[b.index()].envelope().area();
            area_a.total_cmp(&area_b)
        });

        let mut invalid_lines = Vec::new();
        for &er_id in invalid_rings.iter() {
            if Self::is_included_invalid(er_id, graph, rings) {
                if let Some(ring_geom) = rings[er_id.index()].take_ring() {
                    let line_geom = match ring_geom {
                        Curve::LinearRing(lr) => Curve::LineString(lr.into_line_string()),
                        other => other,
                    };
                    invalid_lines.push(line_geom);
                }
            }
            rings[er_id.index()].set_processed(true);
        }

        invalid_lines
    }

    /// Tests if an invalid ring should be included in the list of reported
    /// invalid rings (`Polygonizer::isIncludedInvalid`).
    ///
    /// A ring is included only if it has at least one edge whose adjacent ring
    /// is neither valid nor already processed.
    fn is_included_invalid(
        invalid_ring_id: EdgeRingId,
        graph: &PolygonizeGraph,
        rings: &[EdgeRing],
    ) -> bool {
        for &de in rings[invalid_ring_id.index()].edges() {
            if let Some(adj_ring_id) = graph.sym_ring(de) {
                let er_adj = &rings[adj_ring_id.index()];
                let is_edge_included = er_adj.is_valid() || er_adj.is_processed();
                if !is_edge_included {
                    return true;
                }
            }
        }
        false
    }

    fn find_shells_and_holes(
        valid_edge_ring_list: &[EdgeRingId],
        rings: &mut [EdgeRing],
    ) -> (Vec<EdgeRingId>, Vec<EdgeRingId>) {
        let mut hole_list = Vec::new();
        let mut shell_list = Vec::new();
        for &er_id in valid_edge_ring_list {
            let er = &mut rings[er_id.index()];
            er.compute_hole();
            if er.is_hole() {
                hole_list.push(er_id);
            } else {
                shell_list.push(er_id);
            }
        }
        (hole_list, shell_list)
    }

    fn find_disjoint_shells(
        shell_list: &[EdgeRingId],
        graph: &PolygonizeGraph,
        rings: &mut [EdgeRing],
    ) {
        Self::find_outer_shells(shell_list, graph, rings);

        for &er_id in shell_list {
            if !rings[er_id.index()].is_included_set() {
                EdgeRing::update_included_recursive(er_id, graph, rings);
            }
        }
    }

    fn find_outer_shells(shells: &[EdgeRingId], graph: &PolygonizeGraph, rings: &mut [EdgeRing]) {
        for &er_id in shells {
            if let Some(outer_hole_id) = rings[er_id.index()].get_outer_hole(graph, rings) {
                if !rings[outer_hole_id.index()].is_processed() {
                    rings[er_id.index()].set_included(true);
                    rings[outer_hole_id.index()].set_processed(true);
                }
            }
        }
    }

    fn extract_polygons(
        shells: &[EdgeRingId],
        rings: &mut [EdgeRing],
        include_all: bool,
    ) -> GeosResult<Vec<Surface>> {
        let mut polys = Vec::new();
        for &er_id in shells {
            if include_all || rings[er_id.index()].is_included() {
                if let Some(poly) = rings[er_id.index()].get_polygon()? {
                    polys.push(poly);
                }
            }
        }
        Ok(polys)
    }
}

/// Component filter adding every [`SimpleCurve`] element (including components
/// inside [`CompoundCurve`](crate::geom::CompoundCurve)s, surfaces, and
/// collections) into a [`Polygonizer`] (`Polygonizer::SimpleCurveAdder`).
struct SimpleCurveAdder<'a> {
    pol: &'a mut Polygonizer,
    err: Option<GeosError>,
}

impl SimpleCurveAdder<'_> {
    #[inline]
    fn add_curve_ref(&mut self, curve: SimpleCurveRef<'_>) {
        if self.err.is_some() {
            return;
        }
        if let Err(err) = self.pol.add_simple_curve_ref(curve) {
            self.err = Some(err);
        }
    }
}

impl GeometryComponentFilter for SimpleCurveAdder<'_> {
    #[inline]
    fn is_done(&self) -> bool {
        self.err.is_some()
    }

    fn filter_ro(&mut self, geom: GeometryRef<'_>) {
        match geom {
            GeometryRef::CompoundCurve(cc) => {
                for curve in cc.curves() {
                    self.add_curve_ref(curve.as_ref());
                }
            }
            GeometryRef::LineString(ls) => self.add_curve_ref(SimpleCurveRef::LineString(ls)),
            GeometryRef::LinearRing(lr) => self.add_curve_ref(SimpleCurveRef::LinearRing(lr)),
            GeometryRef::CircularString(cs) => {
                self.add_curve_ref(SimpleCurveRef::CircularString(cs))
            }
            _ => {}
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::constants::MATH_PI;
    use crate::core::{CoordinateSequence, CoordinateXY, CoordinateXYZM};
    use crate::geom::{GeometryFactory, GeometryTypeId, LineString};

    fn xy(x: f64, y: f64) -> CoordinateXY {
        CoordinateXY::new(x, y)
    }

    fn line_geom(gf: &GeometryFactory, pts: &[(f64, f64)]) -> Geometry {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| xy(x, y)).collect();
        gf.create_line_string(CoordinateSequence::from_xy(&coords))
            .unwrap()
            .into()
    }

    fn rect_lines(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Geometry> {
        vec![
            line_geom(gf, &[(x0, y0), (x1, y0)]),
            line_geom(gf, &[(x1, y0), (x1, y1)]),
            line_geom(gf, &[(x1, y1), (x0, y1)]),
            line_geom(gf, &[(x0, y1), (x0, y0)]),
        ]
    }

    fn closed_rect_line(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Geometry {
        line_geom(gf, &[(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)])
    }

    fn arc_geom(gf: &GeometryFactory, pts: &[(f64, f64)]) -> Geometry {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| xy(x, y)).collect();
        gf.create_circular_string(CoordinateSequence::from_xy(&coords))
            .unwrap()
            .into()
    }

    #[test]
    fn empty_and_non_linear_inputs() {
        let gf = GeometryFactory::new();

        // Completely empty polygonizer
        let mut p = Polygonizer::new();
        assert!(!p.is_extract_only_polygonal());
        assert!(p.get_polygons().unwrap().is_empty());
        assert!(p.get_surfaces().unwrap().is_empty());
        assert!(!p.has_dangles().unwrap());
        assert!(!p.has_cut_edges().unwrap());
        assert!(!p.has_invalid_ring_lines().unwrap());
        assert!(p.all_inputs_form_polygons().unwrap());

        // Adding geometry after an empty query still works (graph was None, computed stays false)
        let sq = closed_rect_line(&gf, 0.0, 0.0, 1.0, 1.0);
        p.add(&sq).unwrap();
        let polys = p.get_polygons().unwrap();
        assert_eq!(polys.len(), 1);
        assert!((polys[0].area() - 1.0).abs() < 1e-12);
        // Subsequent call returns empty vec (ownership transferred)
        assert!(p.get_polygons().unwrap().is_empty());
        assert!(p.get_surfaces().unwrap().is_empty());

        // Point, MultiPoint, empty LineString, repeated-point degenerate LineString
        let mut p2 = Polygonizer::new();
        let pt: Geometry = gf.create_point_xy(xy(1.0, 2.0)).into();
        let mp: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(xy(3.0, 4.0)),
                gf.create_point_xy(xy(5.0, 6.0)),
            ])
            .into();
        let empty_ls: Geometry = gf.create_empty_line_string(false, false).into();
        let deg_ls = line_geom(&gf, &[(2.0, 2.0), (2.0, 2.0), (2.0, 2.0)]);
        p2.add_all(&[pt, mp, empty_ls, deg_ls]).unwrap();
        assert!(p2.get_polygons().unwrap().is_empty());
        assert!(p2.all_inputs_form_polygons().unwrap());
    }

    #[test]
    fn full_diagnostics_polygons_dangles_cut_edges_and_invalid_rings() {
        let gf = GeometryFactory::new();
        let mut p = Polygonizer::new();

        // 1. Two valid unit squares [0..1]x[0..1] and [2..3]x[0..1]
        for g in rect_lines(&gf, 0.0, 0.0, 1.0, 1.0) {
            p.add(&g).unwrap();
        }
        for g in rect_lines(&gf, 2.0, 0.0, 3.0, 1.0) {
            p.add(&g).unwrap();
        }

        // 2. Cut edge bridging the two squares: (1,0)-(2,0)
        p.add(&line_geom(&gf, &[(1.0, 0.0), (2.0, 0.0)])).unwrap();

        // 3. Dangling chain (3,1)-(4,1)-(5,1) + isolated dangle (20,0)-(21,0)
        p.add(&line_geom(&gf, &[(3.0, 1.0), (4.0, 1.0)])).unwrap();
        p.add(&line_geom(&gf, &[(4.0, 1.0), (5.0, 1.0)])).unwrap();
        p.add(&line_geom(&gf, &[(20.0, 0.0), (21.0, 0.0)])).unwrap();

        // 4. Invalid self-intersecting bowtie (10,0)-(14,4)-(14,0)-(10,4)-(10,0)
        p.add(&line_geom(
            &gf,
            &[
                (10.0, 0.0),
                (14.0, 4.0),
                (14.0, 0.0),
                (10.0, 4.0),
                (10.0, 0.0),
            ],
        ))
        .unwrap();

        // 5. Collapsed 3-point ring (30,0)-(32,0)-(30,0) -> invalid ring (deduplicated to 1)
        p.add(&line_geom(&gf, &[(30.0, 0.0), (32.0, 0.0), (30.0, 0.0)]))
            .unwrap();

        assert!(!p.all_inputs_form_polygons().unwrap());
        assert!(p.has_dangles().unwrap());
        assert!(p.has_cut_edges().unwrap());
        assert!(p.has_invalid_ring_lines().unwrap());

        assert_eq!(p.get_dangles().unwrap().len(), 3);
        assert_eq!(p.get_cut_edges().unwrap().len(), 1);
        assert_eq!(
            p.get_cut_edges().unwrap()[0].coordinates_ro().to_vec_xy(),
            vec![xy(1.0, 0.0), xy(2.0, 0.0)]
        );

        let invalid = p.get_invalid_ring_lines().unwrap();
        assert_eq!(invalid.len(), 2);
        // LinearRing invalid rings are converted to LineString, matching GEOS 3.15.1
        for line in invalid {
            assert_eq!(line.geometry_type_id(), GeometryTypeId::LineString);
        }

        let polys = p.get_polygons().unwrap();
        assert_eq!(polys.len(), 2);
        let total_area: f64 = polys.iter().map(Polygon::area).sum();
        assert!((total_area - 2.0).abs() < 1e-12);

        // Diagnostic slices remain queryable after get_polygons drains poly_list
        assert_eq!(p.get_dangles().unwrap().len(), 3);
        assert_eq!(p.get_cut_edges().unwrap().len(), 1);
        assert_eq!(p.get_invalid_ring_lines().unwrap().len(), 2);
        assert!(p.get_polygons().unwrap().is_empty());
    }

    #[test]
    fn adjacent_and_corner_touching_squares_only_polygonal_mode() {
        let gf = GeometryFactory::new();

        // Two squares sharing edge (1,0)-(1,1)
        let shared_edge_lines = vec![
            line_geom(&gf, &[(0.0, 0.0), (1.0, 0.0)]),
            line_geom(&gf, &[(1.0, 0.0), (2.0, 0.0)]),
            line_geom(&gf, &[(2.0, 0.0), (2.0, 1.0)]),
            line_geom(&gf, &[(2.0, 1.0), (1.0, 1.0)]),
            line_geom(&gf, &[(1.0, 1.0), (0.0, 1.0)]),
            line_geom(&gf, &[(0.0, 1.0), (0.0, 0.0)]),
            line_geom(&gf, &[(1.0, 0.0), (1.0, 1.0)]),
        ];

        let mut p_all = Polygonizer::new();
        p_all.add_all(&shared_edge_lines).unwrap();
        assert!(p_all.all_inputs_form_polygons().unwrap());
        assert_eq!(p_all.get_polygons().unwrap().len(), 2);

        let mut p_valid = Polygonizer::only_polygonal();
        assert!(p_valid.is_extract_only_polygonal());
        p_valid.add_all(&shared_edge_lines).unwrap();
        assert!(p_valid.all_inputs_form_polygons().unwrap());
        let valid_polys = p_valid.get_polygons().unwrap();
        assert_eq!(valid_polys.len(), 1);
        assert!((valid_polys[0].area() - 1.0).abs() < 1e-12);

        // Two squares touching ONLY at corner vertex (1,1): both are edge-disjoint!
        let mut corner_lines = rect_lines(&gf, 0.0, 0.0, 1.0, 1.0);
        corner_lines.extend(rect_lines(&gf, 1.0, 1.0, 2.0, 2.0));

        let mut p_corner = Polygonizer::only_polygonal();
        p_corner.add_all(&corner_lines).unwrap();
        assert!(p_corner.all_inputs_form_polygons().unwrap());
        assert!(!p_corner.has_invalid_ring_lines().unwrap());
        let corner_polys = p_corner.get_polygons().unwrap();
        assert_eq!(corner_polys.len(), 2);
        let corner_area: f64 = corner_polys.iter().map(Polygon::area).sum();
        assert!((corner_area - 2.0).abs() < 1e-12);
    }

    #[test]
    fn nested_concentric_shells_holes_and_islands() {
        let gf = GeometryFactory::new();

        // 4 concentric squares:
        // L0: [0..20]  (area 400)
        // L1: [2..18]  (area 256) -> hole of L0
        // L2: [4..16]  (area 144) -> island inside L1
        // L3: [6..14]  (area 64)  -> hole of L2
        let rings = vec![
            closed_rect_line(&gf, 0.0, 0.0, 20.0, 20.0),
            closed_rect_line(&gf, 2.0, 2.0, 18.0, 18.0),
            closed_rect_line(&gf, 4.0, 4.0, 16.0, 16.0),
            closed_rect_line(&gf, 6.0, 6.0, 14.0, 14.0),
        ];

        // Default mode: all 4 shells (L0-L1, L1-L2, L2-L3, L3)
        let mut p_all = Polygonizer::new();
        p_all.add_all(&rings).unwrap();
        assert!(p_all.all_inputs_form_polygons().unwrap());
        let all_polys = p_all.get_polygons().unwrap();
        assert_eq!(all_polys.len(), 4);
        let mut all_areas: Vec<f64> = all_polys.iter().map(Polygon::area).collect();
        all_areas.sort_by(f64::total_cmp);
        let expected_all = [64.0, 80.0, 112.0, 144.0];
        for (a, e) in all_areas.iter().zip(expected_all) {
            assert!((a - e).abs() < 1e-12, "got {a}, expected {e}");
        }

        // extractOnlyPolygonal mode: only alternating shells L0 (with hole L1) and L2 (with hole L3)
        let mut p_only = Polygonizer::only_polygonal();
        p_only.add_all(&rings).unwrap();
        assert!(p_only.all_inputs_form_polygons().unwrap());
        let only_polys = p_only.get_polygons().unwrap();
        assert_eq!(only_polys.len(), 2);
        let mut only_areas: Vec<f64> = only_polys.iter().map(Polygon::area).collect();
        only_areas.sort_by(f64::total_cmp);
        assert!((only_areas[0] - (144.0 - 64.0)).abs() < 1e-12);
        assert!((only_areas[1] - (400.0 - 256.0)).abs() < 1e-12);
        assert!(only_polys.iter().all(|poly| poly.num_interior_rings() == 1));
    }

    #[test]
    fn curved_polygonization_surfaces_vs_polygons_and_mixed_collections() {
        let gf = GeometryFactory::new();

        // 1. D-shaped CurvePolygon: vertical chord (0,0)-(0,10) + semicircle (0,10)-(5,5)-(0,0)
        //    with a linear square hole [1..2]x[4..6] inside it
        let chord = line_geom(&gf, &[(0.0, 0.0), (0.0, 10.0)]);
        let semi = arc_geom(&gf, &[(0.0, 10.0), (5.0, 5.0), (0.0, 0.0)]);
        let hole = closed_rect_line(&gf, 1.0, 4.0, 2.0, 6.0);

        // 2. Closed circle built from a CompoundCurve of two semicircular CircularStrings
        //    centered at (20, 5) with radius 2
        let upper_arc = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                xy(18.0, 5.0),
                xy(20.0, 7.0),
                xy(22.0, 5.0),
            ]))
            .unwrap();
        let lower_arc = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                xy(22.0, 5.0),
                xy(20.0, 3.0),
                xy(18.0, 5.0),
            ]))
            .unwrap();
        let cc: Geometry = gf
            .create_compound_curve(vec![
                SimpleCurve::CircularString(upper_arc),
                SimpleCurve::CircularString(lower_arc),
            ])
            .unwrap()
            .into();

        // 3. Linear square [30..32]x[0..2] provided as a Polygon inside a GeometryCollection
        let sq_poly: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                xy(30.0, 0.0),
                xy(32.0, 0.0),
                xy(32.0, 2.0),
                xy(30.0, 2.0),
                xy(30.0, 0.0),
            ]))
            .unwrap()
            .into();

        let gc: Geometry = gf
            .create_geometry_collection(vec![chord, semi, hole, cc, sq_poly])
            .into();

        // get_surfaces returns all 4 surfaces (D-shape with hole, linear hole fill, circle, square)
        let mut p_surf = Polygonizer::new();
        p_surf.add(&gc).unwrap();
        assert!(p_surf.all_inputs_form_polygons().unwrap());
        let surfaces = p_surf.get_surfaces().unwrap();
        assert_eq!(surfaces.len(), 4);
        let curved_count = surfaces
            .iter()
            .filter(|s| matches!(s, Surface::CurvePolygon(_)))
            .count();
        let linear_count = surfaces
            .iter()
            .filter(|s| matches!(s, Surface::Polygon(_)))
            .count();
        assert_eq!(curved_count, 2);
        assert_eq!(linear_count, 2);

        // Verify exact curved areas: D-shape with 1x2 hole = pi*25/2 - 2, circle = pi*4
        let mut curved_areas: Vec<f64> = surfaces
            .iter()
            .filter_map(|s| s.as_curve_polygon().map(|cp| cp.area()))
            .collect();
        curved_areas.sort_by(f64::total_cmp);
        assert!((curved_areas[0] - 4.0 * MATH_PI).abs() < 1e-10);
        assert!((curved_areas[1] - (12.5 * MATH_PI - 2.0)).abs() < 1e-10);

        // get_polygons omits CurvePolygons and returns only the 2 linear Polygons
        let mut p_poly = Polygonizer::new();
        p_poly.add(&gc).unwrap();
        let polys = p_poly.get_polygons().unwrap();
        assert_eq!(polys.len(), 2);

        // extractOnlyPolygonal omits the hole-fill square inside the D-shape -> 3 surfaces
        let mut p_valid = Polygonizer::only_polygonal();
        p_valid.add(&gc).unwrap();
        let valid_surfaces = p_valid.get_surfaces().unwrap();
        assert_eq!(valid_surfaces.len(), 3);
    }

    #[test]
    fn preserves_zm_ordinates_across_polygonized_ring() {
        let gf = GeometryFactory::new();
        let e1: Geometry = gf
            .create_line_string(CoordinateSequence::from_xyzm(&[
                CoordinateXYZM::new(0.0, 0.0, 10.0, 1.0),
                CoordinateXYZM::new(4.0, 0.0, 20.0, 2.0),
            ]))
            .unwrap()
            .into();
        let e2: Geometry = gf
            .create_line_string(CoordinateSequence::from_xyzm(&[
                CoordinateXYZM::new(4.0, 0.0, 20.0, 2.0),
                CoordinateXYZM::new(4.0, 4.0, 30.0, 3.0),
            ]))
            .unwrap()
            .into();
        let e3: Geometry = gf
            .create_line_string(CoordinateSequence::from_xyzm(&[
                CoordinateXYZM::new(4.0, 4.0, 30.0, 3.0),
                CoordinateXYZM::new(0.0, 4.0, 40.0, 4.0),
            ]))
            .unwrap()
            .into();
        let e4: Geometry = gf
            .create_line_string(CoordinateSequence::from_xyzm(&[
                CoordinateXYZM::new(0.0, 4.0, 40.0, 4.0),
                CoordinateXYZM::new(0.0, 0.0, 10.0, 1.0),
            ]))
            .unwrap()
            .into();

        let mut p = Polygonizer::new();
        p.add_all(&[e1, e2, e3, e4]).unwrap();
        let polys = p.get_polygons().unwrap();
        assert_eq!(polys.len(), 1);
        let ring = polys[0].exterior_ring();
        assert!(ring.has_z());
        assert!(ring.has_m());
        assert_eq!(ring.coordinate_dimension(), 4);
        assert_eq!(ring.num_points(), 5);
        assert_eq!(
            ring.coordinates_ro().get_xyzm(0),
            ring.coordinates_ro().get_xyzm(4)
        );
    }

    #[test]
    fn polygonize_20x20_grid_400_cells_all_and_only_polygonal() {
        let gf = GeometryFactory::new();
        let n = 20usize;
        let mut edges: Vec<LineString> = Vec::with_capacity(2 * n * (n + 1));

        // Horizontal segments
        for y in 0..=n {
            for x in 0..n {
                edges.push(
                    gf.create_line_string(CoordinateSequence::from_xy(&[
                        xy(x as f64, y as f64),
                        xy((x + 1) as f64, y as f64),
                    ]))
                    .unwrap(),
                );
            }
        }
        // Vertical segments
        for x in 0..=n {
            for y in 0..n {
                edges.push(
                    gf.create_line_string(CoordinateSequence::from_xy(&[
                        xy(x as f64, y as f64),
                        xy(x as f64, (y + 1) as f64),
                    ]))
                    .unwrap(),
                );
            }
        }

        let mls: Geometry = gf.create_multi_line_string(edges).into();

        // All mode -> 400 unit squares
        let mut p_all = Polygonizer::new();
        p_all.add(&mls).unwrap();
        assert!(p_all.all_inputs_form_polygons().unwrap());
        let polys = p_all.get_polygons().unwrap();
        assert_eq!(polys.len(), 400);
        let area_all: f64 = polys.iter().map(Polygon::area).sum();
        assert!((area_all - 400.0).abs() < 1e-9);

        // extractOnlyPolygonal mode -> 200 checkerboard unit squares
        let mut p_only = Polygonizer::only_polygonal();
        p_only.add(&mls).unwrap();
        assert!(p_only.all_inputs_form_polygons().unwrap());
        let only_polys = p_only.get_polygons().unwrap();
        assert_eq!(only_polys.len(), 200);
        let area_only: f64 = only_polys.iter().map(Polygon::area).sum();
        assert!((area_only - 200.0).abs() < 1e-9);
    }

    #[test]
    fn invalid_outer_ring_discarded_when_inner_rings_cover_its_edges() {
        let gf = GeometryFactory::new();

        // Valid bottom square [0..4]x[-4..0] sharing edge (0,0)-(4,0) with an
        // invalid self-intersecting bowtie [0..4]x[0..4].
        // Rings produced:
        //   1. Valid bottom square (env area 16)
        //   2. Invalid inner bowtie (env area 16)
        //   3. Invalid outer wrapper around both (env area 32)
        // Sorting invalid rings by increasing envelope area reports ONLY the
        // inner bowtie and discards the duplicate outer wrapper.
        let shared = line_geom(&gf, &[(0.0, 0.0), (4.0, 0.0)]);
        let bowtie_top = line_geom(&gf, &[(4.0, 0.0), (0.0, 4.0), (4.0, 4.0), (0.0, 0.0)]);
        let bottom_u = line_geom(&gf, &[(0.0, 0.0), (0.0, -4.0), (4.0, -4.0), (4.0, 0.0)]);

        let mut p = Polygonizer::new();
        p.add_all(&[shared, bowtie_top, bottom_u]).unwrap();
        assert!(!p.all_inputs_form_polygons().unwrap());
        assert!(!p.has_dangles().unwrap());
        assert!(!p.has_cut_edges().unwrap());
        assert!(p.has_invalid_ring_lines().unwrap());

        let invalid = p.get_invalid_ring_lines().unwrap();
        assert_eq!(invalid.len(), 1);
        assert_eq!(invalid[0].geometry_type_id(), GeometryTypeId::LineString);
        // Inner bowtie envelope is [0..4]x[0..4] (area 16), not the outer [0..4]x[-4..4] (area 32)
        assert!((invalid[0].envelope_internal().area() - 16.0).abs() < 1e-12);

        let polys = p.get_polygons().unwrap();
        assert_eq!(polys.len(), 1);
        assert!((polys[0].area() - 16.0).abs() < 1e-12);
    }

    #[test]
    fn touching_hole_and_adjacent_holes_in_only_polygonal_mode() {
        let gf = GeometryFactory::new();

        // 1. Outer square [0..10]x[0..10] with diamond hole touching boundary at (5,0)
        let touching_lines = vec![
            line_geom(&gf, &[(0.0, 0.0), (5.0, 0.0)]),
            line_geom(&gf, &[(5.0, 0.0), (10.0, 0.0)]),
            line_geom(&gf, &[(10.0, 0.0), (10.0, 10.0)]),
            line_geom(&gf, &[(10.0, 10.0), (0.0, 10.0)]),
            line_geom(&gf, &[(0.0, 10.0), (0.0, 0.0)]),
            line_geom(
                &gf,
                &[(5.0, 0.0), (8.0, 5.0), (5.0, 8.0), (2.0, 5.0), (5.0, 0.0)],
            ),
        ];

        let mut p_all = Polygonizer::new();
        p_all.add_all(&touching_lines).unwrap();
        assert!(p_all.all_inputs_form_polygons().unwrap());
        assert_eq!(p_all.get_polygons().unwrap().len(), 2);

        let mut p_only = Polygonizer::only_polygonal();
        p_only.add_all(&touching_lines).unwrap();
        assert!(p_only.all_inputs_form_polygons().unwrap());
        let polys = p_only.get_polygons().unwrap();
        assert_eq!(polys.len(), 1);
        assert_eq!(polys[0].num_interior_rings(), 1);
        // Diamond area = 0.5 * 6 * 8 = 24 -> outer with hole = 76
        assert!((polys[0].area() - 76.0).abs() < 1e-12);

        // 2. Outer square [0..10]x[0..10] enclosing two adjacent inner squares sharing (5,2)-(5,8)
        let adjacent_hole_lines = vec![
            closed_rect_line(&gf, 0.0, 0.0, 10.0, 10.0),
            line_geom(&gf, &[(2.0, 2.0), (5.0, 2.0)]),
            line_geom(&gf, &[(5.0, 2.0), (8.0, 2.0)]),
            line_geom(&gf, &[(8.0, 2.0), (8.0, 8.0)]),
            line_geom(&gf, &[(8.0, 8.0), (5.0, 8.0)]),
            line_geom(&gf, &[(5.0, 8.0), (2.0, 8.0)]),
            line_geom(&gf, &[(2.0, 8.0), (2.0, 2.0)]),
            line_geom(&gf, &[(5.0, 2.0), (5.0, 8.0)]),
        ];

        let mut p_adj = Polygonizer::only_polygonal();
        p_adj.add_all(&adjacent_hole_lines).unwrap();
        assert!(p_adj.all_inputs_form_polygons().unwrap());
        let adj_polys = p_adj.get_polygons().unwrap();
        assert_eq!(adj_polys.len(), 1);
        assert_eq!(adj_polys[0].num_interior_rings(), 1);
        assert!((adj_polys[0].area() - 64.0).abs() < 1e-12);
    }

    #[test]
    fn linear_shell_with_curved_hole_and_curve_polygon_input() {
        let gf = GeometryFactory::new();

        // Outer linear square [0..10]x[0..10] + circular hole centered at (5,5) radius 2
        let outer = closed_rect_line(&gf, 0.0, 0.0, 10.0, 10.0);
        let hole_arc = arc_geom(
            &gf,
            &[(3.0, 5.0), (5.0, 7.0), (7.0, 5.0), (5.0, 3.0), (3.0, 5.0)],
        );

        let mut p = Polygonizer::only_polygonal();
        p.add(&outer).unwrap();
        p.add(&hole_arc).unwrap();
        assert!(p.all_inputs_form_polygons().unwrap());
        let surfaces = p.get_surfaces().unwrap();
        assert_eq!(surfaces.len(), 1);
        let cp = surfaces[0]
            .as_curve_polygon()
            .expect("linear shell with curved hole must form a CurvePolygon");
        assert_eq!(cp.num_interior_rings(), 1);
        assert!((cp.area() - (100.0 - 4.0 * MATH_PI)).abs() < 1e-10);

        // Feeding that CurvePolygon back into Polygonizer extracts both its exterior and hole rings
        let cp_geom: Geometry = cp.clone().into();
        let mut p_re = Polygonizer::only_polygonal();
        p_re.add(&cp_geom).unwrap();
        let re_surfaces = p_re.get_surfaces().unwrap();
        assert_eq!(re_surfaces.len(), 1);
        assert!((re_surfaces[0].area() - (100.0 - 4.0 * MATH_PI)).abs() < 1e-10);
    }

    #[test]
    fn polygonizer_is_send_and_deterministic_across_threads() {
        fn assert_send<T: Send>() {}
        assert_send::<Polygonizer>();

        let gf = GeometryFactory::new();
        let input: Geometry = gf
            .create_geometry_collection(vec![
                closed_rect_line(&gf, 0.0, 0.0, 10.0, 10.0),
                closed_rect_line(&gf, 2.0, 2.0, 8.0, 8.0),
                closed_rect_line(&gf, 4.0, 4.0, 6.0, 6.0),
            ])
            .into();

        let handles: Vec<_> = (0..4)
            .map(|_| {
                let geom = input.clone();
                std::thread::spawn(move || {
                    let mut p = Polygonizer::only_polygonal();
                    p.add(&geom).unwrap();
                    let polys = p.get_polygons().unwrap();
                    let mut areas: Vec<f64> = polys.iter().map(Polygon::area).collect();
                    areas.sort_by(f64::total_cmp);
                    areas
                })
            })
            .collect();

        let results: Vec<Vec<f64>> = handles.into_iter().map(|h| h.join().unwrap()).collect();
        for res in &results[1..] {
            assert_eq!(res, &results[0]);
        }
        assert_eq!(results[0].len(), 2);
        assert!((results[0][0] - 4.0).abs() < 1e-12);
        assert!((results[0][1] - 64.0).abs() < 1e-12);
    }
}
