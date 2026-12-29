//! Eulerian line sequencing matching GEOS 3.15.1 (`geos::operation::linemerge::LineSequencer`):
//! `include/geos/operation/linemerge/LineSequencer.h` and
//! `src/operation/linemerge/LineSequencer.cpp`.

use std::collections::BTreeSet;

use crate::core::{CoordKey2D, CoordinateXY, GeosError, GeosResult};
use crate::geom::{
    Curve, FnGeometryComponentFilter, Geometry, GeometryFactory, GeometryRef, LineString,
};

use super::merger::LineMergeGraph;
use crate::planargraph::planar::{ConnectedSubgraphFinder, DirEdgeId, NodeId, Subgraph};

type DirEdgeSeq = Vec<DirEdgeId>;
type Sequences = Vec<DirEdgeSeq>;

/// Builds an end-to-end ordered sequence from a set of `LineString`s using an Eulerian
/// path algorithm (`geos::operation::linemerge::LineSequencer`).
///
/// A sequence is a complete, non-repeating list of the linear components of the input
/// where each `LineString` is oriented so that shared endpoints are adjacent.
/// Input linework may form one or more connected components; a valid sequence exists if
/// and only if every connected component has at most two nodes of odd degree (Euler's
/// theorem).
#[derive(Debug, Clone, Default)]
pub struct LineSequencer {
    graph: LineMergeGraph,
    factory: Option<GeometryFactory>,
    line_count: usize,
    is_run: bool,
    sequenced_geometry: Option<Geometry>,
    is_sequenceable: bool,
}

impl LineSequencer {
    /// Creates an empty [`LineSequencer`].
    #[inline]
    pub fn new() -> Self {
        Self::default()
    }

    /// Convenience helper that sequences all linear components of `geom`, returning
    /// `Ok(Some(geometry))` if sequenceable (and non-empty) or `Ok(None)` otherwise
    /// (`LineSequencer::sequence`).
    pub fn sequence(geom: &Geometry) -> GeosResult<Option<Geometry>> {
        let mut sequencer = Self::new();
        sequencer.add(geom);
        sequencer.get_sequenced_line_strings()
    }

    /// Tests whether a [`Geometry`] is sequenced correctly (`LineSequencer::isSequenced`).
    ///
    /// `LineString`s and non-lineal geometries are trivially sequenced (`true`).
    /// `MultiLineString`s are checked to ensure each connected component appears as a
    /// contiguous, end-to-end connected run without returning to previously completed
    /// components.
    pub fn is_sequenced(geom: &Geometry) -> bool {
        let Some(mls) = geom.as_multi_line_string() else {
            return true;
        };

        // Nodes belonging to all subgraphs that have already been completely scanned.
        let mut prev_subgraph_nodes: BTreeSet<CoordKey2D> = BTreeSet::new();
        let mut curr_nodes: Vec<CoordKey2D> = Vec::new();
        let mut last_node: Option<CoordinateXY> = None;

        for line in mls.geometries() {
            let Some(start_node) = line.start_coordinate() else {
                continue;
            };
            let Some(end_node) = line.end_coordinate() else {
                continue;
            };
            let start_key = CoordKey2D::from_coord(&start_node);
            let end_key = CoordKey2D::from_coord(&end_node);

            // If this linestring touches a previous subgraph, geom is not sequenced.
            if prev_subgraph_nodes.contains(&start_key) || prev_subgraph_nodes.contains(&end_key) {
                return false;
            }

            if let Some(last) = last_node {
                if !start_node.equals_2d(&last) {
                    // Start a new connected sequence.
                    prev_subgraph_nodes.extend(curr_nodes.drain(..));
                }
            }

            curr_nodes.push(start_key);
            curr_nodes.push(end_key);
            last_node = Some(end_node);
        }

        true
    }

    /// Adds a [`Geometry`] to be sequenced (`LineSequencer::add(const Geometry&)`).
    ///
    /// May be called multiple times. Any dimension of geometry may be added; its
    /// constituent `LineString` and `LinearRing` components are extracted.
    pub fn add(&mut self, geometry: &Geometry) {
        self.add_ref(geometry.as_ref());
    }

    /// Adds a borrowed [`GeometryRef`] to be sequenced.
    pub fn add_ref(&mut self, geometry: GeometryRef<'_>) {
        let mut filter = FnGeometryComponentFilter::new(|g: GeometryRef<'_>| match g {
            GeometryRef::LineString(ls) => self.add_line(Curve::LineString(ls.clone())),
            GeometryRef::LinearRing(lr) => self.add_line(Curve::LinearRing(lr.clone())),
            _ => {}
        });
        geometry.apply_component_filter_ro(&mut filter);
    }

    /// Adds a collection of [`Geometry`] references to be sequenced.
    pub fn add_all<'a>(&mut self, geometries: impl IntoIterator<Item = &'a Geometry>) {
        for g in geometries {
            self.add(g);
        }
    }

    /// Adds a single [`LineString`] directly to the sequencer.
    pub fn add_line_string(&mut self, line_string: LineString) {
        self.add_line(Curve::LineString(line_string));
    }

    fn add_line(&mut self, curve: Curve) {
        if self.factory.is_none() {
            self.factory = Some(curve.factory());
        }
        self.is_run = false;
        self.sequenced_geometry = None;
        self.is_sequenceable = false;
        if self.graph.add_edge(curve).is_some() {
            self.line_count += 1;
        }
    }

    /// Tests whether the added linework has a valid Eulerian sequence
    /// (`LineSequencer::isSequenceable`).
    pub fn is_sequenceable(&mut self) -> GeosResult<bool> {
        self.compute_sequence()?;
        Ok(self.is_sequenceable)
    }

    /// Returns a borrowed reference to the computed sequenced geometry (`LineString` or
    /// `MultiLineString`), or `None` if no valid sequence exists (or no edges were added).
    pub fn sequenced_geometry(&mut self) -> GeosResult<Option<&Geometry>> {
        self.compute_sequence()?;
        Ok(self.sequenced_geometry.as_ref())
    }

    /// Computes (if not already run) and takes ownership of the sequenced `LineString` or
    /// `MultiLineString`, returning `Ok(None)` if no valid sequence exists or no edges were
    /// added (`LineSequencer::getSequencedLineStrings(true)`).
    pub fn get_sequenced_line_strings(&mut self) -> GeosResult<Option<Geometry>> {
        self.compute_sequence()?;
        Ok(self.sequenced_geometry.take())
    }

    fn compute_sequence(&mut self) -> GeosResult<()> {
        if self.is_run {
            return Ok(());
        }
        self.is_run = true;

        let Some(sequences) = self.find_sequences()? else {
            return Ok(());
        };

        self.sequenced_geometry = self.build_sequenced_geometry(&sequences)?;
        self.is_sequenceable = true;

        if let Some(ref geom) = self.sequenced_geometry {
            debug_assert_eq!(self.line_count, geom.num_geometries());
        }

        Ok(())
    }

    /// Tests whether an Eulerian path or circuit exists in `subgraph` using Euler's theorem.
    fn has_sequence(&self, subgraph: &Subgraph) -> bool {
        let pg = self.graph.planar_graph();
        let mut odd_degree_count = 0usize;
        for node_id in subgraph.node_iter() {
            if pg.node(node_id).degree() % 2 == 1 {
                odd_degree_count += 1;
            }
        }
        odd_degree_count <= 2
    }

    fn find_sequences(&mut self) -> GeosResult<Option<Sequences>> {
        let subgraphs = ConnectedSubgraphFinder::find_all(self.graph.planar_graph_mut());
        let mut sequences = Vec::with_capacity(subgraphs.len());
        for subgraph in &subgraphs {
            if self.has_sequence(subgraph) {
                let seq = self.find_sequence(subgraph)?;
                sequences.push(seq);
            } else {
                // If any connected component cannot be sequenced, abort.
                return Ok(None);
            }
        }
        Ok(Some(sequences))
    }

    fn build_sequenced_geometry(&self, sequences: &Sequences) -> GeosResult<Option<Geometry>> {
        let pg = self.graph.planar_graph();
        let mut lines: Vec<Geometry> = Vec::new();

        for seq in sequences {
            for &de_id in seq {
                let de = pg.dir_edge(de_id);
                let Some(edge_id) = de.edge() else {
                    continue;
                };
                let curve = pg.edge(edge_id).data().curve();

                let line_to_add: Geometry = if !de.edge_direction() && !curve.is_closed() {
                    curve.reverse().into()
                } else {
                    curve.clone().into()
                };
                lines.push(line_to_add);
            }
        }

        if lines.is_empty() {
            Ok(None)
        } else {
            let factory = self.factory.unwrap_or_default();
            Ok(Some(factory.build_geometry(lines)?))
        }
    }

    /// Finds a node of minimum degree in `subgraph`, breaking ties by ascending 2D
    /// coordinate order (matching `Subgraph::nodeBegin()` in C++ GEOS).
    fn find_lowest_degree_node(&self, subgraph: &Subgraph) -> Option<NodeId> {
        let pg = self.graph.planar_graph();
        let mut min_degree = usize::MAX;
        let mut min_degree_node = None;
        for node_id in subgraph.node_iter() {
            let deg = pg.node(node_id).degree();
            if min_degree_node.is_none() || deg < min_degree {
                min_degree = deg;
                min_degree_node = Some(node_id);
            }
        }
        min_degree_node
    }

    /// Finds an outgoing directed edge at `node_id` whose parent edge is unvisited,
    /// preferring one whose `edge_direction` is `true` (preserving input orientation).
    ///
    /// Scans the node's sorted CCW star in order and keeps the last match, matching
    /// `LineSequencer::findUnvisitedBestOrientedDE` in C++ GEOS.
    fn find_unvisited_best_oriented_de(&self, node_id: NodeId) -> Option<DirEdgeId> {
        let pg = self.graph.planar_graph();
        let mut well_oriented_de = None;
        let mut unvisited_de = None;

        for &de_id in pg.node_out_edges(node_id).iter() {
            let de = pg.dir_edge(de_id);
            let Some(edge_id) = de.edge() else {
                continue;
            };
            if !pg.edge(edge_id).is_visited() {
                unvisited_de = Some(de_id);
                if de.edge_direction() {
                    well_oriented_de = Some(de_id);
                }
            }
        }

        well_oriented_de.or(unvisited_de)
    }

    /// Traces an unvisited path backwards from `de_id`, pushing each traversed `de.sym()`
    /// onto `left` (which represents all elements strictly before the list cursor `lit`
    /// in C++ `LineSequencer::addReverseSubpath`).
    fn add_reverse_subpath(
        &mut self,
        mut de_id: DirEdgeId,
        left: &mut DirEdgeSeq,
        expected_closed: bool,
    ) -> GeosResult<()> {
        let end_node = self.graph.planar_graph().dir_edge(de_id).to_node();
        let from_node: NodeId;

        loop {
            let (sym_id, edge_id, cur_from) = {
                let de = self.graph.planar_graph().dir_edge(de_id);
                (de.sym(), de.edge(), de.from_node())
            };
            if let Some(sym) = sym_id {
                left.push(sym);
            }
            if let Some(eid) = edge_id {
                self.graph
                    .planar_graph_mut()
                    .edge_mut(eid)
                    .set_visited(true);
            }

            let Some(unvisited_out_de) = self.find_unvisited_best_oriented_de(cur_from) else {
                from_node = cur_from;
                break;
            };

            let Some(next_de) = self.graph.planar_graph().dir_edge(unvisited_out_de).sym() else {
                from_node = cur_from;
                break;
            };
            de_id = next_de;
        }

        if expected_closed && from_node != end_node {
            return Err(GeosError::assertion_failed("path not contiguous"));
        }

        Ok(())
    }

    /// Computes an oriented Eulerian path/circuit for a single connected [`Subgraph`]
    /// (`LineSequencer::findSequence`).
    ///
    /// Uses a two-stack zipper `(left, right)` isomorphic to C++ `std::list` with a
    /// backward-walking iterator `lit`, giving O(E) time with zero linked-list allocations.
    fn find_sequence(&mut self, subgraph: &Subgraph) -> GeosResult<DirEdgeSeq> {
        self.graph
            .planar_graph_mut()
            .set_edges_visited_iter(subgraph.edge_iter(), false);

        let Some(start_node) = self.find_lowest_degree_node(subgraph) else {
            return Ok(Vec::new());
        };

        let start_de = {
            let edges = self
                .graph
                .planar_graph_mut()
                .node_out_edges_mut_sorted(start_node);
            match edges.first().copied() {
                Some(de) => de,
                None => return Ok(Vec::new()),
            }
        };
        let Some(start_de_sym) = self.graph.planar_graph().dir_edge(start_de).sym() else {
            return Ok(Vec::new());
        };

        // Zipper representation of `deList` around cursor `lit`:
        // - `left` stores elements before `lit` in forward order.
        // - `right` stores elements at and after `lit` in reverse order.
        let mut left: DirEdgeSeq = Vec::with_capacity(subgraph.num_edges());
        let mut right: DirEdgeSeq = Vec::with_capacity(subgraph.num_edges());

        self.add_reverse_subpath(start_de_sym, &mut left, false)?;

        // Walk `lit` backward from `end()` to `begin()`, splicing closed unvisited subpaths
        // immediately before `lit` (i.e. pushing onto `left`).
        while let Some(prev) = left.pop() {
            right.push(prev);
            let prev_from = self.graph.planar_graph().dir_edge(prev).from_node();
            if let Some(unvisited_out_de) = self.find_unvisited_best_oriented_de(prev_from) {
                if let Some(sym) = self.graph.planar_graph().dir_edge(unvisited_out_de).sym() {
                    self.add_reverse_subpath(sym, &mut left, true)?;
                }
            }
        }

        right.reverse();
        Ok(self.orient(right))
    }

    /// Orients `seq` relative to the underlying input linework (`LineSequencer::orient`).
    fn orient(&self, seq: DirEdgeSeq) -> DirEdgeSeq {
        let (Some(&start_edge_id), Some(&end_edge_id)) = (seq.first(), seq.last()) else {
            return seq;
        };

        let pg = self.graph.planar_graph();
        let start_edge = pg.dir_edge(start_edge_id);
        let end_edge = pg.dir_edge(end_edge_id);
        let start_node = pg.node(start_edge.from_node());
        let end_node = pg.node(end_edge.to_node());

        let mut flip_seq = false;
        let has_degree1_node = start_node.degree() == 1 || end_node.degree() == 1;

        if has_degree1_node {
            let mut has_obvious_start_node = false;

            // Test end edge before start edge to make the result stable
            // (if both are good starts, pick the actual start).
            if end_node.degree() == 1 && !end_edge.edge_direction() {
                has_obvious_start_node = true;
                flip_seq = true;
            }
            if start_node.degree() == 1 && start_edge.edge_direction() {
                has_obvious_start_node = true;
                flip_seq = false;
            }

            // Since there is no obvious start node, use any node of degree 1.
            if !has_obvious_start_node && start_node.degree() == 1 {
                flip_seq = true;
            }
        }

        if flip_seq {
            self.reverse_seq(seq)
        } else {
            seq
        }
    }

    /// Reverses the order of directed edges and flips each to its symmetric twin
    /// (`LineSequencer::reverse`).
    fn reverse_seq(&self, mut seq: DirEdgeSeq) -> DirEdgeSeq {
        let pg = self.graph.planar_graph();
        seq.reverse();
        for de_id in &mut seq {
            if let Some(sym) = pg.dir_edge(*de_id).sym() {
                *de_id = sym;
            }
        }
        seq
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::GeometryTypeId;

    fn make_ls(gf: &GeometryFactory, pts: &[(f64, f64)]) -> LineString {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_line_string(CoordinateSequence::from_xy(&coords))
            .unwrap()
    }

    fn coords_of(ls: &LineString) -> Vec<(f64, f64)> {
        ls.coordinates_ro()
            .to_vec_xy()
            .into_iter()
            .map(|c| (c.x, c.y))
            .collect()
    }

    #[test]
    fn sequences_scrambled_chain_and_orients_to_input() {
        let gf = GeometryFactory::new();
        // Scrambled segments of (0,0)->(1,0)->(2,0)->(3,0)
        let l1 = make_ls(&gf, &[(2.0, 0.0), (1.0, 0.0)]); // reversed
        let l2 = make_ls(&gf, &[(0.0, 0.0), (1.0, 0.0)]); // forward from degree-1 start
        let l3 = make_ls(&gf, &[(2.0, 0.0), (3.0, 0.0)]);
        let mls: Geometry = gf.create_multi_line_string(vec![l1, l2, l3]).into();

        assert!(!LineSequencer::is_sequenced(&mls));

        let mut seq = LineSequencer::new();
        seq.add(&mls);
        assert!(seq.is_sequenceable().unwrap());

        let result = seq.get_sequenced_line_strings().unwrap().unwrap();
        assert_eq!(result.geometry_type_id(), GeometryTypeId::MultiLineString);
        assert!(LineSequencer::is_sequenced(&result));

        let out_mls = result.as_multi_line_string().unwrap();
        assert_eq!(out_mls.num_geometries(), 3);
        assert_eq!(
            coords_of(out_mls.geometry_n(0).unwrap()),
            vec![(0.0, 0.0), (1.0, 0.0)]
        );
        assert_eq!(
            coords_of(out_mls.geometry_n(1).unwrap()),
            vec![(1.0, 0.0), (2.0, 0.0)]
        );
        assert_eq!(
            coords_of(out_mls.geometry_n(2).unwrap()),
            vec![(2.0, 0.0), (3.0, 0.0)]
        );
    }

    #[test]
    fn detects_non_sequenceable_y_junction() {
        let gf = GeometryFactory::new();
        // Y-junction has 4 odd-degree nodes (3 leaves + center degree 3) -> not Eulerian
        let a = make_ls(&gf, &[(0.0, 0.0), (1.0, 0.0)]);
        let b = make_ls(&gf, &[(1.0, 0.0), (2.0, 1.0)]);
        let c = make_ls(&gf, &[(1.0, 0.0), (2.0, -1.0)]);
        let y: Geometry = gf.create_multi_line_string(vec![a, b, c]).into();

        let mut seq = LineSequencer::new();
        seq.add(&y);
        assert!(!seq.is_sequenceable().unwrap());
        assert!(seq.get_sequenced_line_strings().unwrap().is_none());
    }

    #[test]
    fn sequences_path_with_attached_cycle_and_figure_eight() {
        let gf = GeometryFactory::new();
        // Path (0,0)-(1,0)-(2,0) with a triangular loop attached at (1,0): (1,0)-(1,1)-(2,1)-(1,0)
        let e0 = make_ls(&gf, &[(0.0, 0.0), (1.0, 0.0)]);
        let e1 = make_ls(&gf, &[(1.0, 0.0), (2.0, 0.0)]);
        let loop0 = make_ls(&gf, &[(1.0, 0.0), (1.0, 1.0)]);
        let loop1 = make_ls(&gf, &[(1.0, 1.0), (2.0, 1.0)]);
        let loop2 = make_ls(&gf, &[(2.0, 1.0), (1.0, 0.0)]);
        let geom: Geometry = gf
            .create_multi_line_string(vec![e0, e1, loop0, loop1, loop2])
            .into();

        let res = LineSequencer::sequence(&geom).unwrap().unwrap();
        assert!(LineSequencer::is_sequenced(&res));
        let mls = res.as_multi_line_string().unwrap();
        assert_eq!(mls.num_geometries(), 5);
        // Verify contiguous end-to-end adjacency across all 5 segments
        for i in 0..4 {
            let end_i = mls.geometry_n(i).unwrap().end_coordinate().unwrap();
            let start_next = mls.geometry_n(i + 1).unwrap().start_coordinate().unwrap();
            assert!(end_i.equals_2d(&start_next));
        }

        // Figure-8: two triangles sharing (0,0) (degree 4)
        let t1 = make_ls(&gf, &[(0.0, 0.0), (1.0, 1.0)]);
        let t2 = make_ls(&gf, &[(1.0, 1.0), (1.0, -1.0)]);
        let t3 = make_ls(&gf, &[(1.0, -1.0), (0.0, 0.0)]);
        let t4 = make_ls(&gf, &[(0.0, 0.0), (-1.0, 1.0)]);
        let t5 = make_ls(&gf, &[(-1.0, 1.0), (-1.0, -1.0)]);
        let t6 = make_ls(&gf, &[(-1.0, -1.0), (0.0, 0.0)]);
        let fig8: Geometry = gf
            .create_multi_line_string(vec![t1, t2, t3, t4, t5, t6])
            .into();

        let fig8_res = LineSequencer::sequence(&fig8).unwrap().unwrap();
        assert!(LineSequencer::is_sequenced(&fig8_res));
        let fig8_mls = fig8_res.as_multi_line_string().unwrap();
        assert_eq!(fig8_mls.num_geometries(), 6);
        for i in 0..5 {
            let end_i = fig8_mls.geometry_n(i).unwrap().end_coordinate().unwrap();
            let start_next = fig8_mls
                .geometry_n(i + 1)
                .unwrap()
                .start_coordinate()
                .unwrap();
            assert!(end_i.equals_2d(&start_next));
        }
        // Closed Eulerian circuit: last end equals first start
        let first_start = fig8_mls.geometry_n(0).unwrap().start_coordinate().unwrap();
        let last_end = fig8_mls.geometry_n(5).unwrap().end_coordinate().unwrap();
        assert!(first_start.equals_2d(&last_end));
    }

    #[test]
    fn sequences_multiple_disconnected_components_and_preserves_closed_loops() {
        let gf = GeometryFactory::new();
        // Component 1: (0,0)->(1,0)->(2,0) (scrambled)
        let a1 = make_ls(&gf, &[(1.0, 0.0), (2.0, 0.0)]);
        let a0 = make_ls(&gf, &[(0.0, 0.0), (1.0, 0.0)]);
        // Component 2: closed loop at (10,0)
        let closed = make_ls(&gf, &[(10.0, 0.0), (11.0, 0.0), (10.5, 1.0), (10.0, 0.0)]);
        // Component 3: (20,0)->(21,0)->(22,0)
        let c1 = make_ls(&gf, &[(22.0, 0.0), (21.0, 0.0)]);
        let c0 = make_ls(&gf, &[(20.0, 0.0), (21.0, 0.0)]);

        let mls: Geometry = gf
            .create_multi_line_string(vec![a1, closed.clone(), c1, a0, c0])
            .into();
        let res = LineSequencer::sequence(&mls).unwrap().unwrap();
        assert!(LineSequencer::is_sequenced(&res));
        assert_eq!(res.num_geometries(), 5);

        // Closed loop retains its exact original vertex orientation
        let out_mls = res.as_multi_line_string().unwrap();
        let found_closed = out_mls
            .geometries()
            .iter()
            .find(|l| l.is_closed())
            .expect("closed loop present");
        assert_eq!(coords_of(found_closed), coords_of(&closed));
    }

    #[test]
    fn is_sequenced_and_empty_inputs() {
        let gf = GeometryFactory::new();
        // Non-MultiLineString is trivially sequenced
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        assert!(LineSequencer::is_sequenced(&pt));
        let single: Geometry = make_ls(&gf, &[(0.0, 0.0), (1.0, 0.0)]).into();
        assert!(LineSequencer::is_sequenced(&single));

        // Empty sequencer has no output and is trivially sequenceable
        let mut empty_seq = LineSequencer::new();
        assert!(empty_seq.is_sequenceable().unwrap());
        assert!(empty_seq.get_sequenced_line_strings().unwrap().is_none());

        // Single LineString returns a LineString (not MultiLineString)
        let single_res = LineSequencer::sequence(&single).unwrap().unwrap();
        assert_eq!(single_res.geometry_type_id(), GeometryTypeId::LineString);
    }

    #[test]
    fn orientation_heuristics_and_nested_cycles_and_polygon_input() {
        let gf = GeometryFactory::new();

        // Single reversed input line (1,0)->(0,0) preserves its original direction
        let rev_single: Geometry = make_ls(&gf, &[(1.0, 0.0), (0.0, 0.0)]).into();
        let rev_res = LineSequencer::sequence(&rev_single).unwrap().unwrap();
        assert_eq!(
            coords_of(rev_res.as_line_string().unwrap()),
            vec![(1.0, 0.0), (0.0, 0.0)]
        );

        // Both degree-1 ends pointing outward: (1,0)->(0,0) and (1,0)->(2,0)
        // Flips so that (0,0) is the end of the sequence (matching GEOS orient heuristic)
        let out_left = make_ls(&gf, &[(1.0, 0.0), (0.0, 0.0)]);
        let out_right = make_ls(&gf, &[(1.0, 0.0), (2.0, 0.0)]);
        let outward: Geometry = gf
            .create_multi_line_string(vec![out_left, out_right])
            .into();
        let outward_res = LineSequencer::sequence(&outward).unwrap().unwrap();
        assert!(LineSequencer::is_sequenced(&outward_res));
        let outward_mls = outward_res.as_multi_line_string().unwrap();
        assert_eq!(
            coords_of(outward_mls.geometry_n(0).unwrap()),
            vec![(2.0, 0.0), (1.0, 0.0)]
        );
        assert_eq!(
            coords_of(outward_mls.geometry_n(1).unwrap()),
            vec![(1.0, 0.0), (0.0, 0.0)]
        );

        // Nested cycle: main path (0,0)-(1,0)-(2,0), loop1 at (1,0)-(1,1)-(2,1)-(1,0),
        // nested loop2 attached to loop1 at (1,1)-(0,2)-(1,2)-(1,1)
        let nested: Geometry = gf
            .create_multi_line_string(vec![
                make_ls(&gf, &[(0.0, 0.0), (1.0, 0.0)]),
                make_ls(&gf, &[(1.0, 0.0), (2.0, 0.0)]),
                make_ls(&gf, &[(1.0, 0.0), (1.0, 1.0)]),
                make_ls(&gf, &[(1.0, 1.0), (2.0, 1.0)]),
                make_ls(&gf, &[(2.0, 1.0), (1.0, 0.0)]),
                make_ls(&gf, &[(1.0, 1.0), (0.0, 2.0)]),
                make_ls(&gf, &[(0.0, 2.0), (1.0, 2.0)]),
                make_ls(&gf, &[(1.0, 2.0), (1.0, 1.0)]),
            ])
            .into();
        let nested_res = LineSequencer::sequence(&nested).unwrap().unwrap();
        assert!(LineSequencer::is_sequenced(&nested_res));
        let nested_mls = nested_res.as_multi_line_string().unwrap();
        assert_eq!(nested_mls.num_geometries(), 8);
        for i in 0..7 {
            let end_i = nested_mls.geometry_n(i).unwrap().end_coordinate().unwrap();
            let start_next = nested_mls
                .geometry_n(i + 1)
                .unwrap()
                .start_coordinate()
                .unwrap();
            assert!(end_i.equals_2d(&start_next));
        }

        // Polygon extracts its LinearRing boundary cleanly
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(0.0, 2.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon_shell(shell).unwrap().into();
        let poly_seq = LineSequencer::sequence(&poly).unwrap().unwrap();
        assert_eq!(poly_seq.num_geometries(), 1);
    }
}
