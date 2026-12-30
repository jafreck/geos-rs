//! Safe arena-indexed `GeometryGraph` and `GeometryGraphOperation` matching GEOS 3.15.1:
//! - [`GeometryGraph`] (`include/geos/geomgraph/GeometryGraph.h`, `src/geomgraph/GeometryGraph.cpp`)
//! - [`GeometryGraphOperation`] (`include/geos/operation/GeometryGraphOperation.h`,
//!   `src/operation/GeometryGraphOperation.cpp`)

use crate::algorithm::LineIntersector;
use crate::core::fxhash::{fx_hash_map, FxHashMap};
use crate::core::{
    BoundaryNodeRule, Coord, Coordinate, CoordinateSequence, Envelope, GeosError, GeosResult,
    Location, Orientation, Position, PrecisionModel,
};
use crate::geom::{GeometryRef, LineString, LinearRing, Point, Polygon, RepeatedPointRemover};

use crate::noding::geomgraph::edge::{Edge, EdgeId};
use crate::noding::geomgraph::index::{
    EdgeSetIntersector, SegmentIntersector, SimpleMCSweepLineIntersector,
};
use crate::noding::geomgraph::label::{GraphComponent, Label};
use crate::noding::geomgraph::node::{NodeId, NodeMap};
use crate::noding::geomgraph::planar_graph::PlanarGraph;

// ============================================================================
// GeometryGraph
// ============================================================================

/// Topology graph modeling a single input [`GeometryRef`] (`geos::geomgraph::GeometryGraph`).
#[derive(Debug, Clone)]
pub struct GeometryGraph<'a> {
    planar_graph: PlanarGraph,
    parent_geom: Option<GeometryRef<'a>>,
    line_edge_map: FxHashMap<usize, EdgeId>,
    use_boundary_determination_rule: bool,
    boundary_node_rule: BoundaryNodeRule,
    arg_index: usize,
    has_too_few_points: bool,
    invalid_point: Option<Coordinate>,
}

impl<'a> GeometryGraph<'a> {
    /// Mod-2 SFS boundary determination rule (`GeometryGraph::isInBoundary`).
    #[inline]
    pub const fn is_in_boundary(boundary_count: i32) -> bool {
        boundary_count % 2 == 1
    }

    /// Returns `Boundary` if `boundary_count` is odd, else `Interior`
    /// (`GeometryGraph::determineBoundary(int)`).
    #[inline]
    pub const fn determine_boundary(boundary_count: i32) -> Location {
        if Self::is_in_boundary(boundary_count) {
            Location::Boundary
        } else {
            Location::Interior
        }
    }

    /// Determines boundary status under `boundary_node_rule`
    /// (`GeometryGraph::determineBoundary(const BoundaryNodeRule&, int)`).
    #[inline]
    pub const fn determine_boundary_with_rule(
        boundary_node_rule: BoundaryNodeRule,
        boundary_count: i32,
    ) -> Location {
        if boundary_node_rule.is_in_boundary(boundary_count) {
            Location::Boundary
        } else {
            Location::Interior
        }
    }

    /// Constructs a `GeometryGraph` for `parent_geom` using the OGC SFS (Mod-2) boundary rule.
    pub fn new(arg_index: usize, parent_geom: Option<GeometryRef<'a>>) -> GeosResult<Self> {
        Self::with_boundary_node_rule(arg_index, parent_geom, BoundaryNodeRule::OGC_SFS)
    }

    /// Constructs a `GeometryGraph` for `parent_geom` with an explicit [`BoundaryNodeRule`].
    pub fn with_boundary_node_rule(
        arg_index: usize,
        parent_geom: Option<GeometryRef<'a>>,
        boundary_node_rule: BoundaryNodeRule,
    ) -> GeosResult<Self> {
        let mut graph = Self {
            planar_graph: PlanarGraph::new(),
            parent_geom,
            line_edge_map: fx_hash_map(),
            use_boundary_determination_rule: true,
            boundary_node_rule,
            arg_index,
            has_too_few_points: false,
            invalid_point: None,
        };
        if let Some(geom) = parent_geom {
            graph.add(geom)?;
        }
        Ok(graph)
    }

    /// Returns the parent [`GeometryRef`], if any.
    #[inline]
    pub const fn geometry(&self) -> Option<GeometryRef<'a>> {
        self.parent_geom
    }

    /// Returns the argument index (`0` or `1`) of this graph.
    #[inline]
    pub const fn arg_index(&self) -> usize {
        self.arg_index
    }

    /// Returns the [`BoundaryNodeRule`] used by this graph.
    #[inline]
    pub const fn boundary_node_rule(&self) -> BoundaryNodeRule {
        self.boundary_node_rule
    }

    /// Returns the underlying [`PlanarGraph`].
    #[inline]
    pub const fn planar_graph(&self) -> &PlanarGraph {
        &self.planar_graph
    }

    /// Returns a mutable reference to the underlying [`PlanarGraph`].
    #[inline]
    pub fn planar_graph_mut(&mut self) -> &mut PlanarGraph {
        &mut self.planar_graph
    }

    /// Returns all edges in this graph.
    #[inline]
    pub fn edges(&self) -> &[Edge] {
        self.planar_graph.edges()
    }

    /// Returns a mutable slice of all edges in this graph.
    #[inline]
    pub fn edges_mut(&mut self) -> &mut [Edge] {
        self.planar_graph.edges_mut()
    }

    /// Returns the underlying [`NodeMap`].
    #[inline]
    pub const fn node_map(&self) -> &NodeMap {
        self.planar_graph.node_map()
    }

    /// Returns a mutable reference to the underlying [`NodeMap`].
    #[inline]
    pub fn node_map_mut(&mut self) -> &mut NodeMap {
        self.planar_graph.node_map_mut()
    }

    /// Returns `true` if a node exists at `coord` with `Location::Boundary` for `geom_index`.
    #[inline]
    pub fn is_boundary_node(&self, geom_index: usize, coord: &impl Coord) -> bool {
        self.planar_graph.is_boundary_node(geom_index, coord)
    }

    /// Returns all boundary [`NodeId`]s for this graph's `arg_index` in coordinate order.
    pub fn boundary_nodes(&self) -> Vec<NodeId> {
        self.planar_graph.node_map().boundary_nodes(self.arg_index)
    }

    /// Returns the coordinates of all boundary nodes for this graph's `arg_index`.
    pub fn boundary_node_coords(&self) -> Vec<Coordinate> {
        let nm = self.planar_graph.node_map();
        self.boundary_nodes()
            .into_iter()
            .filter_map(|id| nm.get(id).map(|n| *n.coordinate()))
            .collect()
    }

    /// Returns all boundary node coordinates packed into a [`CoordinateSequence`]
    /// (`GeometryGraph::getBoundaryPoints`).
    pub fn boundary_points(&self) -> CoordinateSequence {
        let coords = self.boundary_node_coords();
        CoordinateSequence::from_xyz(&coords)
    }

    #[inline]
    fn line_key(line: &LineString) -> usize {
        line as *const LineString as usize
    }

    /// Finds the [`EdgeId`] created for a specific [`LineString`] component of the parent geometry.
    #[inline]
    pub fn find_edge_for_line(&self, line: &LineString) -> Option<EdgeId> {
        let key = Self::line_key(line);
        self.line_edge_map.get(&key).copied()
    }

    /// Finds the [`EdgeId`] created for a specific [`LinearRing`] component of the parent geometry.
    #[inline]
    pub fn find_edge_for_ring(&self, ring: &LinearRing) -> Option<EdgeId> {
        self.find_edge_for_line(ring.as_line_string())
    }

    /// Splits every edge in this graph at its recorded intersections and appends the
    /// resulting split edges to `edge_list` (`GeometryGraph::computeSplitEdges`).
    pub fn compute_split_edges(&mut self, edge_list: &mut Vec<Edge>) {
        for e in self.planar_graph.edges_mut() {
            e.add_split_edges(edge_list);
        }
    }

    /// Adds an externally constructed [`Edge`] to the graph and inserts its endpoints
    /// as boundary nodes (`GeometryGraph::addEdge`).
    pub fn add_edge(&mut self, edge: Edge) -> EdgeId {
        let first = edge.coordinate(0);
        let last = edge.coordinate(edge.num_points() - 1);
        let id = self.planar_graph.insert_edge(edge);
        self.insert_point(self.arg_index, first, Location::Boundary);
        self.insert_point(self.arg_index, last, Location::Boundary);
        id
    }

    /// Adds an externally constructed point coordinate as an `Interior` node
    /// (`GeometryGraph::addPoint(Coordinate&)`).
    #[inline]
    pub fn add_point_coord(&mut self, pt: Coordinate) {
        self.insert_point(self.arg_index, pt, Location::Interior);
    }

    /// Returns `true` if any component had too few distinct points (e.g., `< 2` for a line
    /// or `< 4` for a polygon ring).
    #[inline]
    pub const fn has_too_few_points(&self) -> bool {
        self.has_too_few_points
    }

    /// Returns the invalid coordinate recorded when [`Self::has_too_few_points`] is `true`.
    #[inline]
    pub const fn invalid_point(&self) -> Option<Coordinate> {
        self.invalid_point
    }

    /// Computes self-intersections among edges in this graph and adds self-intersection nodes
    /// (`GeometryGraph::computeSelfNodes`).
    pub fn compute_self_nodes<'li>(
        &mut self,
        li: &'li mut LineIntersector,
        compute_ring_self_nodes: bool,
        env: Option<&Envelope>,
    ) -> SegmentIntersector<'li> {
        let mut si = SegmentIntersector::new(li, true, false);
        let mut esi = SimpleMCSweepLineIntersector::new();

        let edge_ids = self.collect_edge_ids(env);

        let is_rings = matches!(
            self.parent_geom,
            Some(
                GeometryRef::LinearRing(_) | GeometryRef::Polygon(_) | GeometryRef::MultiPolygon(_)
            )
        );
        let compute_all_segments = compute_ring_self_nodes || !is_rings;

        esi.compute_intersections_self(
            self.planar_graph.edges_mut(),
            &edge_ids,
            &mut si,
            compute_all_segments,
        );

        self.add_self_intersection_nodes(self.arg_index);
        si
    }

    /// Computes all mutual intersections between edges of `self` and `other`
    /// (`GeometryGraph::computeEdgeIntersections`).
    pub fn compute_edge_intersections<'li>(
        &mut self,
        other: &mut GeometryGraph<'_>,
        li: &'li mut LineIntersector,
        include_proper: bool,
        env: Option<&Envelope>,
    ) -> SegmentIntersector<'li> {
        let mut si = SegmentIntersector::new(li, include_proper, true);
        si.set_boundary_nodes(self.boundary_node_coords(), other.boundary_node_coords());

        let self_ids = self.collect_edge_ids(env);
        let other_ids = other.collect_edge_ids(env);

        let mut esi = SimpleMCSweepLineIntersector::new();
        esi.compute_intersections_pair(
            self.planar_graph.edges_mut(),
            &self_ids,
            other.planar_graph.edges_mut(),
            &other_ids,
            &mut si,
        );
        si
    }

    fn collect_edge_ids(&self, env: Option<&Envelope>) -> Vec<EdgeId> {
        let edges = self.planar_graph.edges();
        if let (Some(filter_env), Some(parent)) = (env, self.parent_geom) {
            if !filter_env.covers(parent.envelope_internal()) {
                return edges
                    .iter()
                    .enumerate()
                    .filter(|(_, e)| e.envelope().intersects(filter_env))
                    .map(|(idx, _)| EdgeId(idx))
                    .collect();
            }
        }
        (0..edges.len()).map(EdgeId).collect()
    }

    fn add(&mut self, g: GeometryRef<'a>) -> GeosResult<()> {
        if g.has_curved_types() {
            return Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            ));
        }

        if g.is_empty() {
            return Ok(());
        }

        if matches!(g, GeometryRef::MultiPolygon(_)) {
            self.use_boundary_determination_rule = false;
        }

        match g {
            GeometryRef::Polygon(p) => self.add_polygon(p),
            GeometryRef::LineString(ls) => {
                self.add_line_string(ls);
                Ok(())
            }
            GeometryRef::LinearRing(lr) => {
                self.add_line_string(lr.as_line_string());
                Ok(())
            }
            GeometryRef::Point(pt) => {
                self.add_point(pt);
                Ok(())
            }
            GeometryRef::MultiPoint(mp) => {
                for pt in mp.geometries() {
                    self.add(GeometryRef::Point(pt))?;
                }
                Ok(())
            }
            GeometryRef::MultiLineString(mls) => {
                for ls in mls.geometries() {
                    self.add(GeometryRef::LineString(ls))?;
                }
                Ok(())
            }
            GeometryRef::MultiPolygon(mp) => {
                for poly in mp.geometries() {
                    self.add(GeometryRef::Polygon(poly))?;
                }
                Ok(())
            }
            GeometryRef::GeometryCollection(gc) => {
                for sub in gc.geometries() {
                    self.add(sub.as_ref())?;
                }
                Ok(())
            }
            GeometryRef::CircularString(_)
            | GeometryRef::CompoundCurve(_)
            | GeometryRef::CurvePolygon(_)
            | GeometryRef::MultiCurve(_)
            | GeometryRef::MultiSurface(_) => Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            )),
        }
    }

    fn add_point(&mut self, p: &Point) {
        if !p.is_empty() {
            let coord = p.coordinates_ro().get_xyz(0);
            self.insert_point(self.arg_index, coord, Location::Interior);
        }
    }

    fn add_polygon(&mut self, p: &Polygon) -> GeosResult<()> {
        self.add_polygon_ring(p.exterior_ring(), Location::Exterior, Location::Interior);
        for hole in p.interior_rings() {
            self.add_polygon_ring(hole, Location::Interior, Location::Exterior);
        }
        Ok(())
    }

    fn add_polygon_ring(&mut self, lr: &LinearRing, cw_left: Location, cw_right: Location) {
        if lr.is_empty() {
            return;
        }
        let coord = RepeatedPointRemover::remove_repeated_points_seq(lr.coordinates_ro(), 0.0);
        if coord.len() < 4 {
            self.has_too_few_points = true;
            self.invalid_point = Some(coord.get_xyz(0));
            return;
        }

        let (left, right) = if Orientation::is_ccw(&coord) {
            (cw_right, cw_left)
        } else {
            (cw_left, cw_right)
        };

        let first = coord.get_xyz(0);
        let edge = Edge::from_sequence(
            coord,
            Label::with_geom_area(self.arg_index, Location::Boundary, left, right),
        );
        let key = Self::line_key(lr.as_line_string());
        let id = self.planar_graph.insert_edge(edge);
        self.line_edge_map.insert(key, id);
        self.insert_point(self.arg_index, first, Location::Boundary);
    }

    fn add_line_string(&mut self, line: &LineString) {
        if line.is_empty() {
            return;
        }
        let coord = RepeatedPointRemover::remove_repeated_points_seq(line.coordinates_ro(), 0.0);
        if coord.len() < 2 {
            self.has_too_few_points = true;
            self.invalid_point = Some(coord.get_xyz(0));
            return;
        }

        let first = coord.get_xyz(0);
        let last = coord.get_xyz(coord.len() - 1);
        let edge = Edge::from_sequence(
            coord,
            Label::with_geom_on(self.arg_index, Location::Interior),
        );
        let key = Self::line_key(line);
        let id = self.planar_graph.insert_edge(edge);
        self.line_edge_map.insert(key, id);

        self.insert_boundary_point(self.arg_index, first);
        self.insert_boundary_point(self.arg_index, last);
    }

    fn insert_point(&mut self, p_arg_index: usize, coord: Coordinate, on_location: Location) {
        let node_id = self.planar_graph.add_node_coord(coord);
        if let Some(n) = self.planar_graph.node_map_mut().get_mut(node_id) {
            if n.label().is_null() {
                n.set_label_for_geom(p_arg_index, on_location);
            } else {
                n.label_mut().set_on(p_arg_index, on_location);
            }
        }
    }

    fn insert_boundary_point(&mut self, p_arg_index: usize, coord: Coordinate) {
        let node_id = self.planar_graph.add_node_coord(coord);
        let rule = self.boundary_node_rule;
        if let Some(n) = self.planar_graph.node_map_mut().get_mut(node_id) {
            let mut boundary_count = 1i32;
            let loc = n.label().get_location(p_arg_index, Position::On);
            if loc == Location::Boundary {
                boundary_count += 1;
            }
            let new_loc = Self::determine_boundary_with_rule(rule, boundary_count);
            n.label_mut().set_on(p_arg_index, new_loc);
        }
    }

    fn add_self_intersection_nodes(&mut self, p_arg_index: usize) {
        let mut to_add: Vec<(Coordinate, Location)> = Vec::new();
        for e in self.planar_graph.edges() {
            let e_loc = e.label().get_on(p_arg_index);
            for ei in e.edge_intersection_list().sorted_view().iter() {
                to_add.push((ei.coord, e_loc));
            }
        }
        for (coord, loc) in to_add {
            self.add_self_intersection_node(p_arg_index, coord, loc);
        }
    }

    fn add_self_intersection_node(&mut self, p_arg_index: usize, coord: Coordinate, loc: Location) {
        if self.is_boundary_node(p_arg_index, &coord) {
            return;
        }
        if loc == Location::Boundary && self.use_boundary_determination_rule {
            self.insert_boundary_point(p_arg_index, coord);
        } else {
            self.insert_point(p_arg_index, coord, loc);
        }
    }
}

// ============================================================================
// GeometryGraphOperation
// ============================================================================

/// Base state for binary and unary operations requiring one or two [`GeometryGraph`]s
/// (`geos::operation::GeometryGraphOperation`).
#[derive(Debug, Clone)]
pub struct GeometryGraphOperation<'a> {
    li: LineIntersector,
    result_precision_model: PrecisionModel,
    arg: Vec<GeometryGraph<'a>>,
}

impl<'a> GeometryGraphOperation<'a> {
    /// Creates a binary `GeometryGraphOperation` over `(g0, g1)` with the OGC SFS boundary rule.
    pub fn new_binary(g0: GeometryRef<'a>, g1: GeometryRef<'a>) -> GeosResult<Self> {
        Self::new_binary_with_rule(g0, g1, BoundaryNodeRule::OGC_SFS)
    }

    /// Creates a binary `GeometryGraphOperation` over `(g0, g1)` with an explicit [`BoundaryNodeRule`].
    pub fn new_binary_with_rule(
        g0: GeometryRef<'a>,
        g1: GeometryRef<'a>,
        boundary_node_rule: BoundaryNodeRule,
    ) -> GeosResult<Self> {
        let pm0 = *g0.precision_model();
        let pm1 = *g1.precision_model();
        let result_pm = if pm0.compare_to(&pm1) >= 0 { pm0 } else { pm1 };

        let mut op = Self {
            li: LineIntersector::with_precision_model(result_pm),
            result_precision_model: result_pm,
            arg: Vec::with_capacity(2),
        };
        op.arg.push(GeometryGraph::with_boundary_node_rule(
            0,
            Some(g0),
            boundary_node_rule,
        )?);
        op.arg.push(GeometryGraph::with_boundary_node_rule(
            1,
            Some(g1),
            boundary_node_rule,
        )?);
        Ok(op)
    }

    /// Creates a unary `GeometryGraphOperation` over `g0`.
    pub fn new_unary(g0: GeometryRef<'a>) -> GeosResult<Self> {
        let pm0 = *g0.precision_model();
        let mut op = Self {
            li: LineIntersector::with_precision_model(pm0),
            result_precision_model: pm0,
            arg: Vec::with_capacity(1),
        };
        op.arg.push(GeometryGraph::new(0, Some(g0))?);
        Ok(op)
    }

    /// Returns the input [`GeometryRef`] for argument `i` (`0` or `1`).
    #[inline]
    pub fn arg_geometry(&self, i: usize) -> Option<GeometryRef<'a>> {
        self.arg.get(i).and_then(GeometryGraph::geometry)
    }

    /// Returns the [`GeometryGraph`] for argument `i`.
    #[inline]
    pub fn arg(&self, i: usize) -> &GeometryGraph<'a> {
        &self.arg[i]
    }

    /// Returns a mutable reference to the [`GeometryGraph`] for argument `i`.
    #[inline]
    pub fn arg_mut(&mut self, i: usize) -> &mut GeometryGraph<'a> {
        &mut self.arg[i]
    }

    /// Returns all argument [`GeometryGraph`]s.
    #[inline]
    pub fn args(&self) -> &[GeometryGraph<'a>] {
        &self.arg
    }

    /// Returns a mutable slice of all argument [`GeometryGraph`]s.
    #[inline]
    pub fn args_mut(&mut self) -> &mut [GeometryGraph<'a>] {
        &mut self.arg
    }

    /// Returns the configured [`LineIntersector`].
    #[inline]
    pub const fn line_intersector(&self) -> &LineIntersector {
        &self.li
    }

    /// Returns a mutable reference to the configured [`LineIntersector`].
    #[inline]
    pub fn line_intersector_mut(&mut self) -> &mut LineIntersector {
        &mut self.li
    }

    /// Returns the computation [`PrecisionModel`].
    #[inline]
    pub const fn result_precision_model(&self) -> &PrecisionModel {
        &self.result_precision_model
    }

    /// Updates both `result_precision_model` and the internal [`LineIntersector`]'s precision model.
    #[inline]
    pub fn set_computation_precision(&mut self, pm: PrecisionModel) {
        self.result_precision_model = pm;
        self.li.set_precision_model(Some(pm));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;
    use crate::geom::{Geometry, GeometryFactory};

    #[test]
    fn geometry_graph_polygon_linestring_boundary_rules_and_intersections() {
        let gf = GeometryFactory::new();

        // CCW square polygon
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon_shell(shell.clone()).unwrap().into();

        // Crossing LineString
        let line_geom: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-5.0, 5.0),
                CoordinateXY::new(15.0, 5.0),
            ]))
            .unwrap()
            .into();

        let mut op = GeometryGraphOperation::new_binary(poly.as_ref(), line_geom.as_ref()).unwrap();
        assert_eq!(op.arg(0).edges().len(), 1);
        assert_eq!(op.arg(1).edges().len(), 1);

        // CCW shell: Interior is on LEFT, Exterior is on RIGHT
        let poly_edge = &op.arg(0).edges()[0];
        assert_eq!(
            poly_edge.label().get_location(0, Position::Left),
            Location::Interior
        );
        assert_eq!(
            poly_edge.label().get_location(0, Position::Right),
            Location::Exterior
        );
        assert_eq!(
            op.arg(0)
                .find_edge_for_ring(poly.as_polygon().unwrap().exterior_ring()),
            Some(EdgeId(0))
        );

        // Compute intersections between polygon and line
        let mut li = LineIntersector::new();
        let (g0, g1) = op.args_mut().split_at_mut(1);
        let si = g0[0].compute_edge_intersections(&mut g1[0], &mut li, true, None);
        assert!(si.has_proper_interior_intersection());
        assert_eq!(si.num_intersections(), 2);

        let mut split_line = Vec::new();
        g1[0].compute_split_edges(&mut split_line);
        assert_eq!(split_line.len(), 3);
        assert_eq!(split_line[0].coordinate_xy(1), CoordinateXY::new(0.0, 5.0));
        assert_eq!(split_line[1].coordinate_xy(1), CoordinateXY::new(10.0, 5.0));
        assert_eq!(split_line[2].coordinate_xy(1), CoordinateXY::new(15.0, 5.0));

        // Closed LineString under Mod2 vs EndPoint boundary node rule
        let closed_line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
                CoordinateXY::new(5.0, 5.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let gg_mod2 = GeometryGraph::with_boundary_node_rule(
            0,
            Some(closed_line.as_ref()),
            BoundaryNodeRule::Mod2,
        )
        .unwrap();
        assert!(gg_mod2.boundary_nodes().is_empty());

        let gg_ep = GeometryGraph::with_boundary_node_rule(
            0,
            Some(closed_line.as_ref()),
            BoundaryNodeRule::EndPoint,
        )
        .unwrap();
        assert_eq!(gg_ep.boundary_nodes().len(), 1);
        assert_eq!(
            gg_ep.boundary_points().get_xy(0),
            CoordinateXY::new(0.0, 0.0)
        );
    }

    #[test]
    fn geometry_graph_rejects_curved_and_records_too_few_points() {
        let gf = GeometryFactory::new();

        let cs: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert!(GeometryGraph::new(0, Some(cs.as_ref())).is_err());

        // Degenerate line with repeated identical points -> has_too_few_points = true
        let degen: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(3.0, 4.0),
                CoordinateXY::new(3.0, 4.0),
            ]))
            .unwrap()
            .into();
        let gg = GeometryGraph::new(0, Some(degen.as_ref())).unwrap();
        assert!(gg.has_too_few_points());
        assert_eq!(
            gg.invalid_point().map(|c| c.to_xy()),
            Some(CoordinateXY::new(3.0, 4.0))
        );
    }

    #[test]
    fn geometry_graph_operation_selects_most_precise_model() {
        let gf_fixed = GeometryFactory::with_precision_model(PrecisionModel::fixed(10.0));
        let gf_float = GeometryFactory::new();
        let p0: Geometry = gf_fixed.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        let p1: Geometry = gf_float.create_point_xy(CoordinateXY::new(3.0, 4.0)).into();

        let op = GeometryGraphOperation::new_binary(p0.as_ref(), p1.as_ref()).unwrap();
        assert_eq!(*op.result_precision_model(), PrecisionModel::floating());
        assert_eq!(
            op.line_intersector().precision_model(),
            Some(&PrecisionModel::floating())
        );
    }

    #[test]
    fn line_edge_map_distinguishes_cloned_components_sharing_coordinates() {
        let gf = GeometryFactory::new();

        // 1. MultiLineString with two cloned LineStrings sharing the same Arc<CoordinateSequence>
        let line = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap();
        let mls = gf.create_multi_line_string(vec![line.clone(), line.clone()]);
        assert!(std::sync::Arc::ptr_eq(
            mls.geometries()[0].shared_coordinates(),
            mls.geometries()[1].shared_coordinates()
        ));
        let mls_geom: Geometry = mls.into();
        let gg_mls = GeometryGraph::new(0, Some(mls_geom.as_ref())).unwrap();
        assert_eq!(gg_mls.edges().len(), 2);
        let mls_ref = mls_geom.as_multi_line_string().unwrap();
        assert_eq!(
            gg_mls.find_edge_for_line(&mls_ref.geometries()[0]),
            Some(EdgeId(0))
        );
        assert_eq!(
            gg_mls.find_edge_for_line(&mls_ref.geometries()[1]),
            Some(EdgeId(1))
        );
        assert_eq!(gg_mls.find_edge_for_line(&line), None);

        // 2. Polygon with two cloned holes sharing the same Arc<CoordinateSequence>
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
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(2.0, 8.0),
                CoordinateXY::new(8.0, 8.0),
                CoordinateXY::new(8.0, 2.0),
                CoordinateXY::new(2.0, 2.0),
            ]))
            .unwrap();
        let poly = gf
            .create_polygon(shell.clone(), vec![hole.clone(), hole.clone()])
            .unwrap();
        let poly_geom: Geometry = poly.into();
        let gg_poly = GeometryGraph::new(0, Some(poly_geom.as_ref())).unwrap();
        assert_eq!(gg_poly.edges().len(), 3);
        let poly_ref = poly_geom.as_polygon().unwrap();
        assert_eq!(
            gg_poly.find_edge_for_ring(poly_ref.exterior_ring()),
            Some(EdgeId(0))
        );
        assert_eq!(
            gg_poly.find_edge_for_ring(&poly_ref.interior_rings()[0]),
            Some(EdgeId(1))
        );
        assert_eq!(
            gg_poly.find_edge_for_ring(&poly_ref.interior_rings()[1]),
            Some(EdgeId(2))
        );
        assert_eq!(
            gg_poly.find_edge_for_line(poly_ref.interior_rings()[0].as_line_string()),
            Some(EdgeId(1))
        );
        assert_eq!(gg_poly.find_edge_for_ring(&hole), None);

        // 3. MultiPolygon with two cloned Polygons sharing the same Arc<CoordinateSequence>
        let single_poly = gf.create_polygon_shell(shell).unwrap();
        let mp = gf.create_multi_polygon(vec![single_poly.clone(), single_poly]);
        let mp_geom: Geometry = mp.into();
        let gg_mp = GeometryGraph::new(0, Some(mp_geom.as_ref())).unwrap();
        assert_eq!(gg_mp.edges().len(), 2);
        let mp_ref = mp_geom.as_multi_polygon().unwrap();
        assert_eq!(
            gg_mp.find_edge_for_ring(mp_ref.geometries()[0].exterior_ring()),
            Some(EdgeId(0))
        );
        assert_eq!(
            gg_mp.find_edge_for_ring(mp_ref.geometries()[1].exterior_ring()),
            Some(EdgeId(1))
        );

        // 4. Standalone LinearRing lookup via both find_edge_for_ring and find_edge_for_line
        let ring_geom: Geometry = hole.into();
        let gg_ring = GeometryGraph::new(0, Some(ring_geom.as_ref())).unwrap();
        let ring_ref = ring_geom.as_linear_ring().unwrap();
        assert_eq!(gg_ring.find_edge_for_ring(ring_ref), Some(EdgeId(0)));
        assert_eq!(
            gg_ring.find_edge_for_line(ring_ref.as_line_string()),
            Some(EdgeId(0))
        );
    }

    #[test]
    fn geometry_graph_skips_empty_components_in_collections_and_add_line_string() {
        let gf = GeometryFactory::new();

        let non_empty_line = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
            ]))
            .unwrap();
        let empty_line = gf.create_empty_line_string(false, false);

        // MULTILINESTRING ((0 0, 1 1), EMPTY)
        let mls = gf.create_multi_line_string(vec![non_empty_line.clone(), empty_line.clone()]);
        let mls_geom: Geometry = mls.into();
        let gg_mls = GeometryGraph::new(0, Some(mls_geom.as_ref())).unwrap();
        assert!(!gg_mls.has_too_few_points());
        assert_eq!(gg_mls.edges().len(), 1);
        assert_eq!(gg_mls.boundary_nodes().len(), 2);
        let mls_ref = mls_geom.as_multi_line_string().unwrap();
        assert_eq!(
            gg_mls.find_edge_for_line(&mls_ref.geometries()[0]),
            Some(EdgeId(0))
        );
        assert_eq!(gg_mls.find_edge_for_line(&mls_ref.geometries()[1]), None);

        // Direct add_line_string guard on empty LineString
        let mut gg_empty_guard = GeometryGraph::new(0, None).unwrap();
        gg_empty_guard.add_line_string(&empty_line);
        assert!(!gg_empty_guard.has_too_few_points());
        assert!(gg_empty_guard.edges().is_empty());

        // GeometryCollection containing empty LineString, empty Point, and empty Polygon
        let gc: Geometry = gf
            .create_geometry_collection(vec![
                non_empty_line.into(),
                empty_line.into(),
                gf.create_empty_point(false, false).into(),
                gf.create_empty_polygon(false, false).into(),
            ])
            .into();
        let gg_gc = GeometryGraph::new(0, Some(gc.as_ref())).unwrap();
        assert!(!gg_gc.has_too_few_points());
        assert_eq!(gg_gc.edges().len(), 1);
    }
}
