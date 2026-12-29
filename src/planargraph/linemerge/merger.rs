//! Line merging types matching GEOS 3.15.1 (`geos::operation::linemerge`):
//! - [`LineMergeEdge`] (`include/geos/operation/linemerge/LineMergeEdge.h`, `src/operation/linemerge/LineMergeEdge.cpp`)
//! - [`LineMergeDirectedEdge`] (`include/geos/operation/linemerge/LineMergeDirectedEdge.h`, `src/operation/linemerge/LineMergeDirectedEdge.cpp`)
//! - [`LineMergeGraph`] (`include/geos/operation/linemerge/LineMergeGraph.h`, `src/operation/linemerge/LineMergeGraph.cpp`)
//! - [`EdgeString`] (`include/geos/operation/linemerge/EdgeString.h`, `src/operation/linemerge/EdgeString.cpp`)
//! - [`LineMerger`] (`include/geos/operation/linemerge/LineMerger.h`, `src/operation/linemerge/LineMerger.cpp`)

use crate::core::{CoordinateXY, GeosResult};
use crate::geom::{
    Curve, CurveBuilder, CurveRef, FnGeometryComponentFilter, Geometry, GeometryFactory,
    GeometryRef, LineString, SimpleCurveRef,
};

use crate::planargraph::planar::{DirEdgeId, Edge, EdgeId, Node, NodeId, PlanarGraph};

// ============================================================================
// LineMergeEdge
// ============================================================================

/// Payload for an edge in a [`LineMergeGraph`] (`geos::operation::linemerge::LineMergeEdge`).
///
/// Stores the underlying [`Curve`] (`LineString`, `LinearRing`, `CircularString`, or
/// `CompoundCurve`) whose vertices define this edge. The `marked` flag on the enclosing
/// [`Edge<LineMergeEdge>`] indicates whether this edge has been logically consumed.
#[derive(Debug, Clone)]
pub struct LineMergeEdge {
    curve: Curve,
}

impl LineMergeEdge {
    /// Constructs a [`LineMergeEdge`] storing `curve`.
    #[inline]
    pub const fn new(curve: Curve) -> Self {
        Self { curve }
    }

    /// Returns a reference to the [`Curve`] specifying the vertices of this edge
    /// (`LineMergeEdge::getCurve`).
    #[inline]
    pub const fn curve(&self) -> &Curve {
        &self.curve
    }

    /// Consumes this edge payload and returns the underlying [`Curve`].
    #[inline]
    pub fn into_curve(self) -> Curve {
        self.curve
    }
}

// ============================================================================
// LineMergeDirectedEdge
// ============================================================================

/// Handle to a directed edge in a [`LineMergeGraph`]
/// (`geos::operation::linemerge::LineMergeDirectedEdge`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct LineMergeDirectedEdge {
    id: DirEdgeId,
}

impl LineMergeDirectedEdge {
    /// Wraps a [`DirEdgeId`] from a [`LineMergeGraph`].
    #[inline]
    pub const fn new(id: DirEdgeId) -> Self {
        Self { id }
    }

    /// Returns the underlying [`DirEdgeId`] handle.
    #[inline]
    pub const fn id(self) -> DirEdgeId {
        self.id
    }

    /// Returns the directed edge that starts at this directed edge's end node, or `None`
    /// if the end node does not have degree 2 (or, when `check_direction` is `true`, if
    /// the continuing directed edge does not share its parent edge's orientation).
    ///
    /// Matches `LineMergeDirectedEdge::getNext(bool checkDirection)`.
    pub fn get_next(self, graph: &LineMergeGraph, check_direction: bool) -> Option<Self> {
        let pg = graph.planar_graph();
        let de = pg.dir_edge(self.id);
        let to_node = de.to_node();
        if pg.node(to_node).degree() != 2 {
            return None;
        }
        let sym = de.sym()?;
        let out_edges = pg.node_out_edges(to_node);
        let next_id = if out_edges[0] == sym {
            out_edges[1]
        } else {
            debug_assert_eq!(out_edges[1], sym);
            out_edges[0]
        };
        if !check_direction || pg.dir_edge(next_id).edge_direction() {
            Some(Self::new(next_id))
        } else {
            None
        }
    }

    /// Alias for [`Self::get_next`].
    #[inline]
    pub fn next(self, graph: &LineMergeGraph, check_direction: bool) -> Option<Self> {
        self.get_next(graph, check_direction)
    }
}

impl From<DirEdgeId> for LineMergeDirectedEdge {
    #[inline]
    fn from(id: DirEdgeId) -> Self {
        Self { id }
    }
}

impl From<LineMergeDirectedEdge> for DirEdgeId {
    #[inline]
    fn from(de: LineMergeDirectedEdge) -> Self {
        de.id
    }
}

// ============================================================================
// LineMergeGraph
// ============================================================================

/// Returns the first coordinate along `curve` (scanning forward from start or backward from
/// end) that is not 2D-equal to the corresponding endpoint, or `None` if `curve` is empty
/// or has fewer than 2 distinct 2D coordinates.
///
/// Mirrors `getDirectionPoint` in `src/operation/linemerge/LineMergeGraph.cpp`.
fn get_direction_point_simple(curve: SimpleCurveRef<'_>, forward: bool) -> Option<CoordinateXY> {
    if curve.is_empty() {
        return None;
    }
    let seq = curve.coordinates_ro();
    if seq.is_empty() {
        return None;
    }
    if forward {
        let start_pt = seq.get_xy(0);
        for i in 1..seq.len() {
            let pt = seq.get_xy(i);
            if !pt.equals_2d(&start_pt) {
                return Some(pt);
            }
        }
    } else {
        let end_pt = seq.get_xy(seq.len() - 1);
        for i in (0..seq.len()).rev() {
            let pt = seq.get_xy(i);
            if !pt.equals_2d(&end_pt) {
                return Some(pt);
            }
        }
    }
    None
}

fn get_direction_point(curve: CurveRef<'_>, forward: bool) -> Option<CoordinateXY> {
    if curve.is_empty() {
        return None;
    }
    match curve {
        CurveRef::CompoundCurve(cc) => {
            let n = cc.num_curves();
            if forward {
                for i in 0..n {
                    if let Some(sub) = cc.curve_n(i) {
                        if let Some(pt) = get_direction_point_simple(sub, true) {
                            return Some(pt);
                        }
                    }
                }
            } else {
                for i in (0..n).rev() {
                    if let Some(sub) = cc.curve_n(i) {
                        if let Some(pt) = get_direction_point_simple(sub, false) {
                            return Some(pt);
                        }
                    }
                }
            }
            None
        }
        other => get_direction_point_simple(other.as_simple_curve()?, forward),
    }
}

/// A planar graph of curve edges analyzed to sew or sequence edges together
/// (`geos::operation::linemerge::LineMergeGraph`).
///
/// The `marked` flag on edges and nodes indicates whether they have been logically
/// processed/deleted during line merging.
#[derive(Debug, Clone, Default)]
pub struct LineMergeGraph {
    graph: PlanarGraph<LineMergeEdge>,
}

impl LineMergeGraph {
    /// Constructs an empty [`LineMergeGraph`].
    #[inline]
    pub fn new() -> Self {
        Self {
            graph: PlanarGraph::new(),
        }
    }

    /// Returns a shared reference to the underlying [`PlanarGraph`].
    #[inline]
    pub const fn planar_graph(&self) -> &PlanarGraph<LineMergeEdge> {
        &self.graph
    }

    /// Returns a mutable reference to the underlying [`PlanarGraph`].
    #[inline]
    pub fn planar_graph_mut(&mut self) -> &mut PlanarGraph<LineMergeEdge> {
        &mut self.graph
    }

    /// Adds an [`Edge<LineMergeEdge>`], its pair of directed edges, and endpoint nodes for
    /// `curve` (`LineMergeGraph::addEdge`).
    ///
    /// Empty curves or curves whose coordinates are all 2D-identical are ignored and
    /// return `None`.
    pub fn add_edge(&mut self, curve: Curve) -> Option<EdgeId> {
        if curve.is_empty() {
            return None;
        }

        let start_coord = curve.start_coordinate()?;
        let end_coord = curve.end_coordinate()?;

        let dir_pt0 = get_direction_point(curve.as_ref(), true)?;
        let dir_pt1 = get_direction_point(curve.as_ref(), false)?;

        let start_node = self.graph.get_or_add_node(start_coord);
        let end_node = self.graph.get_or_add_node(end_coord);

        self.graph
            .add_edge_with_data(
                start_node,
                end_node,
                dir_pt0,
                dir_pt1,
                LineMergeEdge::new(curve),
                (),
                (),
            )
            .ok()
    }

    /// Convenience helper accepting a borrowed [`CurveRef`].
    #[inline]
    pub fn add_curve_ref(&mut self, curve: CurveRef<'_>) -> Option<EdgeId> {
        if curve.is_empty() {
            return None;
        }
        self.add_edge(curve.to_owned_curve())
    }

    /// Returns the [`NodeId`] at `coord`, if present.
    #[inline]
    pub fn find_node(&self, coord: &CoordinateXY) -> Option<NodeId> {
        self.graph.find_node(coord)
    }

    /// Returns the [`Node`] identified by `id`.
    #[inline]
    pub fn node(&self, id: NodeId) -> &Node {
        self.graph.node(id)
    }

    /// Returns the [`Edge<LineMergeEdge>`] identified by `id`.
    #[inline]
    pub fn edge(&self, id: EdgeId) -> &Edge<LineMergeEdge> {
        self.graph.edge(id)
    }

    /// Returns the number of active nodes in this graph.
    #[inline]
    pub fn num_nodes(&self) -> usize {
        self.graph.num_nodes()
    }

    /// Returns the number of active edges in this graph.
    #[inline]
    pub fn num_edges(&self) -> usize {
        self.graph.num_edges()
    }

    /// Returns the number of active directed edges in this graph.
    #[inline]
    pub fn num_dir_edges(&self) -> usize {
        self.graph.num_dir_edges()
    }

    /// Returns all active [`NodeId`] handles in ascending 2D coordinate order.
    #[inline]
    pub fn nodes(&self) -> Vec<NodeId> {
        self.graph.nodes()
    }

    /// Returns all active [`EdgeId`] handles in insertion order.
    #[inline]
    pub fn edges(&self) -> &[EdgeId] {
        self.graph.edges()
    }

    /// Returns all active [`DirEdgeId`] handles in insertion order.
    #[inline]
    pub fn dir_edges(&self) -> &[DirEdgeId] {
        self.graph.dir_edges()
    }
}

// ============================================================================
// EdgeString
// ============================================================================

fn add_coordinates(curve_builder: &mut CurveBuilder, curve: SimpleCurveRef<'_>, forward: bool) {
    if curve.is_empty() {
        return;
    }
    let src_coords = curve.coordinates_ro();
    let is_curved = curve.is_curved();
    curve_builder.add_sequence_directed(src_coords, is_curved, forward);
}

/// A sequence of [`LineMergeDirectedEdge`]s forming a single merged output curve
/// (`geos::operation::linemerge::EdgeString`).
#[derive(Debug, Clone)]
pub struct EdgeString {
    factory: GeometryFactory,
    directed_edges: Vec<LineMergeDirectedEdge>,
}

impl EdgeString {
    /// Constructs an [`EdgeString`] using `factory` to build the resulting [`Curve`].
    #[inline]
    pub const fn new(factory: GeometryFactory) -> Self {
        Self {
            factory,
            directed_edges: Vec::new(),
        }
    }

    /// Appends a [`LineMergeDirectedEdge`] forming part of this merged curve.
    #[inline]
    pub fn add(&mut self, directed_edge: LineMergeDirectedEdge) {
        self.directed_edges.push(directed_edge);
    }

    /// Returns the ordered sequence of [`LineMergeDirectedEdge`] handles in this string.
    #[inline]
    pub fn directed_edges(&self) -> &[LineMergeDirectedEdge] {
        &self.directed_edges
    }

    /// Returns `true` if this string has no edges.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.directed_edges.is_empty()
    }

    /// Returns the number of directed edges in this string.
    #[inline]
    pub fn len(&self) -> usize {
        self.directed_edges.len()
    }

    /// Converts this [`EdgeString`] into a [`Curve`] (`EdgeString::getGeometry`).
    ///
    /// Preserves Z/M dimensions present in any constituent curve and orients the result
    /// to match the majority orientation of the input curves (keeping the traversal
    /// direction on a tie).
    pub fn get_geometry(&self, graph: &LineMergeGraph) -> GeosResult<Curve> {
        let pg = graph.planar_graph();

        let mut forward_directed_edges: usize = 0;
        let mut reverse_directed_edges: usize = 0;

        let mut result_has_z = false;
        let mut result_has_m = false;

        for &directed_edge in &self.directed_edges {
            if let Some(edge_id) = pg.dir_edge(directed_edge.id()).edge() {
                let curve = pg.edge(edge_id).data().curve();
                result_has_z |= curve.has_z();
                result_has_m |= curve.has_m();
            }
        }

        let mut curve_builder = CurveBuilder::new(self.factory, result_has_z, result_has_m);
        curve_builder.set_output_linear_ring(false);

        for &directed_edge in &self.directed_edges {
            let de = pg.dir_edge(directed_edge.id());
            let is_forward = de.edge_direction();

            if is_forward {
                forward_directed_edges += 1;
            } else {
                reverse_directed_edges += 1;
            }

            let Some(edge_id) = de.edge() else {
                continue;
            };
            let curve = pg.edge(edge_id).data().curve();

            match curve {
                Curve::CompoundCurve(cc) => {
                    let n = cc.num_curves();
                    if is_forward {
                        for i in 0..n {
                            if let Some(sc) = cc.curve_n(i) {
                                add_coordinates(&mut curve_builder, sc, true);
                            }
                        }
                    } else {
                        for i in (0..n).rev() {
                            if let Some(sc) = cc.curve_n(i) {
                                add_coordinates(&mut curve_builder, sc, false);
                            }
                        }
                    }
                }
                _ => {
                    if let Some(sc) = curve.as_simple_curve() {
                        add_coordinates(&mut curve_builder, sc, is_forward);
                    }
                }
            }
        }

        let result = curve_builder.into_geometry()?;

        if reverse_directed_edges > forward_directed_edges {
            Ok(result.reverse())
        } else {
            Ok(result)
        }
    }
}

// ============================================================================
// LineMerger
// ============================================================================

/// Sews together a set of fully noded curves (`LineString`, `LinearRing`,
/// `CircularString`, `CompoundCurve`) (`geos::operation::linemerge::LineMerger`).
///
/// Sewing stops at nodes of degree 1 or 3 or more (and, when `directed` is `true`, also
/// at degree-2 nodes where both incident edges are incoming or both are outgoing).
/// Isolated loops composed solely of degree-2 nodes are merged into closed curves.
/// In undirected mode, each merged curve takes the direction of the majority of its
/// constituent input curves.
#[derive(Debug, Clone)]
pub struct LineMerger {
    graph: LineMergeGraph,
    is_directed: bool,
    merged_geometries: Vec<Curve>,
    edge_strings: Vec<EdgeString>,
    factory: Option<GeometryFactory>,
}

impl Default for LineMerger {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl LineMerger {
    /// Creates an undirected [`LineMerger`] (`LineMerger(false)`).
    #[inline]
    pub fn new() -> Self {
        Self::with_directed(false)
    }

    /// Creates a directed [`LineMerger`] (`LineMerger(true)`), which only merges curves
    /// whose endpoints meet head-to-tail without reversing input orientations.
    #[inline]
    pub fn directed() -> Self {
        Self::with_directed(true)
    }

    /// Creates a [`LineMerger`] with explicit `directed` mode (`LineMerger(bool directed)`).
    #[inline]
    pub fn with_directed(directed: bool) -> Self {
        Self {
            graph: LineMergeGraph::new(),
            is_directed: directed,
            merged_geometries: Vec::new(),
            edge_strings: Vec::new(),
            factory: None,
        }
    }

    /// Returns `true` if this merger enforces directed (head-to-tail) merging.
    #[inline]
    pub const fn is_directed(&self) -> bool {
        self.is_directed
    }

    /// Convenience helper that merges all curves in `geometry` (undirected or directed)
    /// and packs the resulting curves into the most specific [`Geometry`] using
    /// `geometry.factory()`, preserving `geometry.srid()` (matching `GEOSLineMerge` /
    /// `GEOSLineMergeDirected`).
    pub fn merge_geometry(geometry: &Geometry, directed: bool) -> GeosResult<Geometry> {
        let mut merger = Self::with_directed(directed);
        merger.add(geometry);
        let curves = merger.get_merged_curves()?;
        let mut out = geometry.factory().build_geometry_from_curves(curves);
        out.set_srid(geometry.srid());
        Ok(out)
    }

    /// Adds a collection of [`Geometry`] references to be processed.
    ///
    /// May be called multiple times. Any dimension of geometry may be added; all
    /// constituent curve components are extracted.
    pub fn add_all<'a>(&mut self, geometries: impl IntoIterator<Item = &'a Geometry>) {
        for g in geometries {
            self.add(g);
        }
    }

    /// Adds a [`Geometry`] to be processed (`LineMerger::add(const Geometry*)`).
    ///
    /// May be called multiple times. Any dimension of geometry may be added; all
    /// constituent curve components (including polygon rings) are extracted.
    pub fn add(&mut self, geometry: &Geometry) {
        self.add_ref(geometry.as_ref());
    }

    /// Adds a borrowed [`GeometryRef`] to be processed.
    pub fn add_ref(&mut self, geometry: GeometryRef<'_>) {
        let mut filter = FnGeometryComponentFilter::new(|g: GeometryRef<'_>| match g {
            GeometryRef::LineString(ls) => self.add_curve(Curve::LineString(ls.clone())),
            GeometryRef::LinearRing(lr) => self.add_curve(Curve::LinearRing(lr.clone())),
            GeometryRef::CircularString(cs) => self.add_curve(Curve::CircularString(cs.clone())),
            GeometryRef::CompoundCurve(cc) => self.add_curve(Curve::CompoundCurve(cc.clone())),
            _ => {}
        });
        geometry.apply_component_filter_ro(&mut filter);
    }

    /// Adds a single [`Curve`] directly to the merge graph (`LineMerger::add(const Curve*)`).
    pub fn add_curve(&mut self, curve: Curve) {
        if self.factory.is_none() {
            self.factory = Some(curve.factory());
        }
        self.merged_geometries.clear();
        self.graph.add_edge(curve);
    }

    /// Returns the merged [`LineString`]s built by the merging process
    /// (`LineMerger::getMergedLineStrings`).
    ///
    /// Non-linear merged curves (`CircularString`, `CompoundCurve`) are omitted, matching
    /// C++ GEOS. Drains the internal merged cache so subsequent calls after further `add`
    /// operations recompute cleanly.
    pub fn get_merged_line_strings(&mut self) -> GeosResult<Vec<LineString>> {
        self.merge()?;
        let merged = std::mem::take(&mut self.merged_geometries);
        let mut out = Vec::with_capacity(merged.len());
        for geom in merged {
            match geom {
                Curve::LineString(ls) => out.push(ls),
                Curve::LinearRing(lr) => out.push(lr.into_line_string()),
                Curve::CircularString(_) | Curve::CompoundCurve(_) => {}
            }
        }
        Ok(out)
    }

    /// Returns all merged [`Curve`]s (`LineString`, `CircularString`, `CompoundCurve`)
    /// built by the merging process (`LineMerger::getMergedCurves`).
    pub fn get_merged_curves(&mut self) -> GeosResult<Vec<Curve>> {
        self.merge()?;
        Ok(std::mem::take(&mut self.merged_geometries))
    }

    fn merge(&mut self) -> GeosResult<()> {
        if !self.merged_geometries.is_empty() {
            return Ok(());
        }

        // Reset marks (allows incremental processing)
        self.graph.planar_graph_mut().set_nodes_marked(false);
        self.graph.planar_graph_mut().set_edges_marked(false);

        self.edge_strings.clear();

        self.build_edge_strings_for_obvious_start_nodes();
        self.build_edge_strings_for_isolated_loops();

        let num_edge_strings = self.edge_strings.len();
        self.merged_geometries.reserve(num_edge_strings);

        for edge_string in &self.edge_strings {
            self.merged_geometries
                .push(edge_string.get_geometry(&self.graph)?);
        }

        Ok(())
    }

    fn build_edge_strings_for_obvious_start_nodes(&mut self) {
        self.build_edge_strings_for_non_degree2_nodes();
    }

    fn build_edge_strings_for_isolated_loops(&mut self) {
        self.build_edge_strings_for_unprocessed_nodes();
    }

    fn build_edge_strings_for_unprocessed_nodes(&mut self) {
        let nodes = self.graph.nodes();
        for node_id in nodes {
            if !self.graph.node(node_id).is_marked() {
                debug_assert_eq!(self.graph.node(node_id).degree(), 2);
                self.build_edge_strings_starting_at(node_id);
                self.graph
                    .planar_graph_mut()
                    .node_mut(node_id)
                    .set_marked(true);
            }
        }
    }

    fn build_edge_strings_for_non_degree2_nodes(&mut self) {
        let nodes = self.graph.nodes();
        for node_id in nodes {
            let degree = self.graph.node(node_id).degree();
            let mut is_start_node = degree != 2;

            // For directed merge a node also has to be processed
            // if both edges are incoming or both are outgoing.
            if !is_start_node && self.is_directed {
                let (de0, de1) = {
                    let edges = self
                        .graph
                        .planar_graph_mut()
                        .node_out_edges_mut_sorted(node_id);
                    debug_assert_eq!(edges.len(), 2);
                    (edges[0], edges[1])
                };
                let pg = self.graph.planar_graph();
                is_start_node =
                    pg.dir_edge(de0).edge_direction() == pg.dir_edge(de1).edge_direction();
            }

            if is_start_node {
                self.build_edge_strings_starting_at(node_id);
                self.graph
                    .planar_graph_mut()
                    .node_mut(node_id)
                    .set_marked(true);
            }
        }
    }

    fn build_edge_strings_starting_at(&mut self, node_id: NodeId) {
        let edges: Vec<DirEdgeId> = self
            .graph
            .planar_graph_mut()
            .node_out_edges_mut_sorted(node_id)
            .to_vec();

        for de_id in edges {
            let (edge_dir, parent_edge) = {
                let de = self.graph.planar_graph().dir_edge(de_id);
                (de.edge_direction(), de.edge())
            };
            if self.is_directed && !edge_dir {
                continue;
            }
            let Some(edge_id) = parent_edge else {
                continue;
            };
            if self.graph.edge(edge_id).is_marked() {
                continue;
            }
            let edge_string =
                self.build_edge_string_starting_with(LineMergeDirectedEdge::new(de_id));
            self.edge_strings.push(edge_string);
        }
    }

    fn build_edge_string_starting_with(&mut self, start: LineMergeDirectedEdge) -> EdgeString {
        let factory = self.factory.unwrap_or_default();
        let mut edge_string = EdgeString::new(factory);
        let mut current = Some(start);
        while let Some(de) = current {
            edge_string.add(de);
            if let Some(edge_id) = self.graph.planar_graph().dir_edge(de.id()).edge() {
                self.graph
                    .planar_graph_mut()
                    .edge_mut(edge_id)
                    .set_marked(true);
            }
            current = match de.get_next(&self.graph, self.is_directed) {
                Some(next) if next != start => Some(next),
                _ => None,
            };
        }
        edge_string
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{Coordinate, CoordinateSequence, CoordinateXY, CoordinateXYZM};
    use crate::geom::{GeometryTypeId, SimpleCurve};

    fn make_ls(gf: &GeometryFactory, pts: &[(f64, f64)]) -> LineString {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_line_string(CoordinateSequence::from_xy(&coords))
            .unwrap()
    }

    fn make_cs(gf: &GeometryFactory, pts: &[(f64, f64)]) -> Curve {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        Curve::CircularString(
            gf.create_circular_string(CoordinateSequence::from_xy(&coords))
                .unwrap(),
        )
    }

    fn coords_of(ls: &LineString) -> Vec<(f64, f64)> {
        ls.coordinates_ro()
            .to_vec_xy()
            .into_iter()
            .map(|c| (c.x, c.y))
            .collect()
    }

    #[test]
    fn merges_simple_chain_and_preserves_majority_direction() {
        let gf = GeometryFactory::new();
        // Three segments forming (0,0)-(1,0)-(2,0)-(3,0); 2 point right, 1 points left
        let l1 = make_ls(&gf, &[(0.0, 0.0), (1.0, 0.0)]);
        let l2 = make_ls(&gf, &[(2.0, 0.0), (1.0, 0.0)]); // reversed
        let l3 = make_ls(&gf, &[(2.0, 0.0), (3.0, 0.0)]);
        let mls: Geometry = gf.create_multi_line_string(vec![l1, l2, l3]).into();

        let mut merger = LineMerger::new();
        merger.add(&mls);
        let merged = merger.get_merged_line_strings().unwrap();
        assert_eq!(merged.len(), 1);
        assert_eq!(
            coords_of(&merged[0]),
            vec![(0.0, 0.0), (1.0, 0.0), (2.0, 0.0), (3.0, 0.0)]
        );

        // Now 2 point left, 1 points right -> merged output points left (3->2->1->0)
        let r1 = make_ls(&gf, &[(1.0, 0.0), (0.0, 0.0)]);
        let r2 = make_ls(&gf, &[(2.0, 0.0), (1.0, 0.0)]);
        let r3 = make_ls(&gf, &[(2.0, 0.0), (3.0, 0.0)]);
        let mls2: Geometry = gf.create_multi_line_string(vec![r1, r2, r3]).into();

        let mut merger2 = LineMerger::new();
        merger2.add(&mls2);
        let merged2 = merger2.get_merged_line_strings().unwrap();
        assert_eq!(merged2.len(), 1);
        assert_eq!(
            coords_of(&merged2[0]),
            vec![(3.0, 0.0), (2.0, 0.0), (1.0, 0.0), (0.0, 0.0)]
        );
    }

    #[test]
    fn directed_merge_splits_at_opposing_degree2_nodes() {
        let gf = GeometryFactory::new();
        // (0,0)->(1,0) and (2,0)->(1,0): both incoming at (1,0)
        let l1 = make_ls(&gf, &[(0.0, 0.0), (1.0, 0.0)]);
        let l2 = make_ls(&gf, &[(2.0, 0.0), (1.0, 0.0)]);
        let l3 = make_ls(&gf, &[(2.0, 0.0), (3.0, 0.0)]); // both outgoing at (2,0)
        let mls: Geometry = gf.create_multi_line_string(vec![l1, l2, l3]).into();

        let mut directed = LineMerger::directed();
        directed.add(&mls);
        let out = directed.get_merged_line_strings().unwrap();
        assert_eq!(out.len(), 3);

        // Head-to-tail chain merges into 1 directed line
        let d1 = make_ls(&gf, &[(0.0, 0.0), (1.0, 0.0)]);
        let d2 = make_ls(&gf, &[(1.0, 0.0), (2.0, 0.0)]);
        let d3 = make_ls(&gf, &[(2.0, 0.0), (3.0, 0.0)]);
        let mls_dir: Geometry = gf.create_multi_line_string(vec![d1, d2, d3]).into();

        let mut directed2 = LineMerger::directed();
        directed2.add(&mls_dir);
        let out2 = directed2.get_merged_line_strings().unwrap();
        assert_eq!(out2.len(), 1);
        assert_eq!(
            coords_of(&out2[0]),
            vec![(0.0, 0.0), (1.0, 0.0), (2.0, 0.0), (3.0, 0.0)]
        );
    }

    #[test]
    fn stops_at_degree3_junction_and_merges_isolated_loop() {
        let gf = GeometryFactory::new();
        // Y-junction at (1,0)
        let a = make_ls(&gf, &[(0.0, 0.0), (1.0, 0.0)]);
        let b = make_ls(&gf, &[(1.0, 0.0), (2.0, 1.0)]);
        let c = make_ls(&gf, &[(1.0, 0.0), (2.0, -1.0)]);
        let y: Geometry = gf.create_multi_line_string(vec![a, b, c]).into();

        let mut merger = LineMerger::new();
        merger.add(&y);
        let out = merger.get_merged_line_strings().unwrap();
        assert_eq!(out.len(), 3);

        // Isolated square loop of 4 edges
        let s1 = make_ls(&gf, &[(0.0, 0.0), (1.0, 0.0)]);
        let s2 = make_ls(&gf, &[(1.0, 0.0), (1.0, 1.0)]);
        let s3 = make_ls(&gf, &[(1.0, 1.0), (0.0, 1.0)]);
        let s4 = make_ls(&gf, &[(0.0, 1.0), (0.0, 0.0)]);
        let sq: Geometry = gf.create_multi_line_string(vec![s1, s2, s3, s4]).into();

        let mut loop_merger = LineMerger::new();
        loop_merger.add(&sq);
        let loop_out = loop_merger.get_merged_line_strings().unwrap();
        assert_eq!(loop_out.len(), 1);
        assert!(loop_out[0].is_closed());
        assert_eq!(loop_out[0].num_points(), 5);

        // Directed isolated loop with consistent orientation merges into 1 closed line
        let mut dir_loop = LineMerger::directed();
        dir_loop.add(&sq);
        let dir_loop_out = dir_loop.get_merged_line_strings().unwrap();
        assert_eq!(dir_loop_out.len(), 1);
        assert!(dir_loop_out[0].is_closed());
        assert_eq!(dir_loop_out[0].num_points(), 5);
    }

    #[test]
    fn directed_opposing_loop_splits_properly() {
        let gf = GeometryFactory::new();
        // Triangle A->B, A->C, C->B: A has 2 outgoing, B has 2 incoming, C is pass-through
        let ab = make_ls(&gf, &[(0.0, 0.0), (2.0, 0.0)]);
        let ac = make_ls(&gf, &[(0.0, 0.0), (1.0, 1.0)]);
        let cb = make_ls(&gf, &[(1.0, 1.0), (2.0, 0.0)]);
        let mls: Geometry = gf.create_multi_line_string(vec![ab, ac, cb]).into();

        let mut directed = LineMerger::directed();
        directed.add(&mls);
        let mut out = directed.get_merged_line_strings().unwrap();
        out.sort_by_key(|l| l.num_points());
        assert_eq!(out.len(), 2);
        assert_eq!(coords_of(&out[0]), vec![(0.0, 0.0), (2.0, 0.0)]);
        assert_eq!(coords_of(&out[1]), vec![(0.0, 0.0), (1.0, 1.0), (2.0, 0.0)]);
    }

    #[test]
    fn ignores_empty_and_collapsed_lines_and_handles_self_loop() {
        let gf = GeometryFactory::new();
        let empty = gf.create_empty_line_string(false, false);
        let collapsed = make_ls(&gf, &[(5.0, 5.0), (5.0, 5.0), (5.0, 5.0)]);
        let self_loop = make_ls(&gf, &[(0.0, 0.0), (1.0, 0.0), (0.5, 1.0), (0.0, 0.0)]);

        let mut merger = LineMerger::new();
        merger.add_curve(Curve::LineString(empty));
        merger.add_curve(Curve::LineString(collapsed));
        merger.add_curve(Curve::LineString(self_loop));

        assert_eq!(merger.graph.num_edges(), 1);
        let out = merger.get_merged_line_strings().unwrap();
        assert_eq!(out.len(), 1);
        assert!(out[0].is_closed());
        assert_eq!(out[0].num_points(), 4);
    }

    #[test]
    fn merges_circular_and_compound_curves_and_filters_line_strings() {
        let gf = GeometryFactory::with_srid(4326);
        let seg = Curve::LineString(make_ls(&gf, &[(0.0, 0.0), (1.0, 0.0)]));
        let arc = make_cs(&gf, &[(1.0, 0.0), (2.0, 1.0), (3.0, 0.0)]);
        let tail = Curve::LineString(make_ls(&gf, &[(4.0, 0.0), (3.0, 0.0)])); // reversed

        let mc: Geometry = gf.create_multi_curve(vec![seg, arc, tail]).into();

        // merge_geometry produces a single CompoundCurve preserving SRID
        let merged_geom = LineMerger::merge_geometry(&mc, false).unwrap();
        assert_eq!(
            merged_geom.geometry_type_id(),
            GeometryTypeId::CompoundCurve
        );
        assert_eq!(merged_geom.srid(), 4326);
        let cc = merged_geom.as_compound_curve().unwrap();
        assert_eq!(cc.num_curves(), 3);

        // get_merged_line_strings omits curved outputs (matching GEOS C++)
        let mut lm = LineMerger::new();
        lm.add(&mc);
        assert!(lm.get_merged_line_strings().unwrap().is_empty());

        // Merging a reversed CompoundCurve with a linear segment
        let cc_rev = gf
            .create_compound_curve(vec![
                SimpleCurve::LineString(make_ls(&gf, &[(3.0, 0.0), (2.0, 0.0)])),
                SimpleCurve::CircularString(
                    gf.create_circular_string(CoordinateSequence::from_xy(&[
                        CoordinateXY::new(2.0, 0.0),
                        CoordinateXY::new(1.0, 1.0),
                        CoordinateXY::new(0.0, 0.0),
                    ]))
                    .unwrap(),
                ),
            ])
            .unwrap();
        let lead = make_ls(&gf, &[(-1.0, 0.0), (0.0, 0.0)]);
        let mut lm2 = LineMerger::new();
        lm2.add_curve(Curve::LineString(lead));
        lm2.add_curve(Curve::CompoundCurve(cc_rev));
        let curves = lm2.get_merged_curves().unwrap();
        assert_eq!(curves.len(), 1);
        assert_eq!(curves[0].geometry_type_id(), GeometryTypeId::CompoundCurve);
    }

    #[test]
    fn preserves_zm_dimensions_across_merged_segments_and_extracts_polygon_rings() {
        let gf = GeometryFactory::new();
        let l1 = gf
            .create_line_string(CoordinateSequence::from_xyz_explicit(&[
                Coordinate::new_xyz(0.0, 0.0, 10.0),
                Coordinate::new_xyz(1.0, 0.0, 20.0),
            ]))
            .unwrap();
        let l2 = gf
            .create_line_string(CoordinateSequence::from_xyzm(&[
                CoordinateXYZM::new(1.0, 0.0, f64::NAN, 5.0),
                CoordinateXYZM::new(2.0, 0.0, 30.0, 6.0),
            ]))
            .unwrap();

        let mut lm = LineMerger::new();
        lm.add_curve(Curve::LineString(l1));
        lm.add_curve(Curve::LineString(l2));
        let out = lm.get_merged_line_strings().unwrap();
        assert_eq!(out.len(), 1);
        assert!(out[0].has_z());
        assert!(out[0].has_m());
        let seq = out[0].coordinates_ro();
        assert_eq!(seq.len(), 3);
        assert_eq!(seq.get_z(1), 20.0);

        // Polygon rings are extracted via component filter
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(4.0, 0.0),
                CoordinateXY::new(4.0, 4.0),
                CoordinateXY::new(0.0, 4.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon_shell(shell).unwrap().into();
        let mut poly_lm = LineMerger::new();
        poly_lm.add(&poly);
        let poly_lines = poly_lm.get_merged_line_strings().unwrap();
        assert_eq!(poly_lines.len(), 1);
        assert!(poly_lines[0].is_closed());
    }

    #[test]
    fn incremental_add_and_parallel_edges_undirected_vs_directed() {
        let gf = GeometryFactory::new();
        let a = make_ls(&gf, &[(0.0, 0.0), (0.0, 0.0), (1.0, 0.0), (1.0, 0.0)]);
        let b = make_ls(&gf, &[(1.0, 0.0), (2.0, 0.0)]);

        let mut lm = LineMerger::new();
        lm.add_curve(Curve::LineString(a.clone()));
        let first = lm.get_merged_line_strings().unwrap();
        assert_eq!(first.len(), 1);
        assert_eq!(coords_of(&first[0]), vec![(0.0, 0.0), (1.0, 0.0)]);

        // Incremental add merges previously added curve with newly added curve
        lm.add_curve(Curve::LineString(b));
        let second = lm.get_merged_line_strings().unwrap();
        assert_eq!(second.len(), 1);
        assert_eq!(
            coords_of(&second[0]),
            vec![(0.0, 0.0), (1.0, 0.0), (2.0, 0.0)]
        );

        // Two identical parallel edges (0,0)->(1,0):
        // - undirected merges them into a closed 2-edge loop
        // - directed keeps them as 2 separate edges
        let p1 = make_ls(&gf, &[(0.0, 0.0), (1.0, 0.0)]);
        let p2 = make_ls(&gf, &[(0.0, 0.0), (1.0, 0.0)]);
        let mls: Geometry = gf.create_multi_line_string(vec![p1, p2]).into();

        let mut undir = LineMerger::new();
        undir.add(&mls);
        let u_out = undir.get_merged_line_strings().unwrap();
        assert_eq!(u_out.len(), 1);
        assert!(u_out[0].is_closed());

        let mut dir = LineMerger::directed();
        dir.add(&mls);
        let d_out = dir.get_merged_line_strings().unwrap();
        assert_eq!(d_out.len(), 2);
    }
}
