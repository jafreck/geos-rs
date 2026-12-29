//! Polygonization ring representation (`geos::operation::polygonize::EdgeRing`) matching
//! GEOS 3.15.1 (`include/geos/operation/polygonize/EdgeRing.h` and
//! `src/operation/polygonize/EdgeRing.cpp`).

use std::sync::OnceLock;

use crate::algorithm::{
    IndexedPointInAreaLocator, LineIntersector, PointLocation, PointOnGeometryLocator,
};
use crate::core::{
    CoordinateFilter, CoordinateSequence, CoordinateXY, Envelope, GeosResult, Location, Orientation,
};
use crate::geom::{
    Curve, CurveBuilder, GeometryFactory, GeometryTypeId, LinearRing, RepeatedPointRemover, Surface,
};
use crate::index::{MonotoneChainBuilder, TemplateSTRtree};
use crate::planargraph::DirEdgeId;

use crate::polygonize::graph::{EdgeRingId, PolygonizeGraph};

/// Represents a ring of directed edges in a [`PolygonizeGraph`] that forms
/// either an outer polygon shell (CW) or a hole (CCW)
/// (`geos::operation::polygonize::EdgeRing`).
#[derive(Debug)]
pub struct EdgeRing {
    factory: GeometryFactory,
    de_list: Vec<DirEdgeId>,
    ring: Option<Curve>,
    envelope: Envelope,
    ring_locator: OnceLock<Option<IndexedPointInAreaLocator>>,
    holes: Vec<Curve>,
    shell: Option<EdgeRingId>,
    is_hole: bool,
    is_valid: bool,
    is_processed: bool,
    is_included_set: bool,
    is_included: bool,
    visited_by_update_included_recursive: bool,
}

impl EdgeRing {
    /// Creates an empty [`EdgeRing`] backed by `factory`.
    #[inline]
    pub fn new(factory: GeometryFactory) -> Self {
        Self {
            factory,
            de_list: Vec::new(),
            ring: None,
            envelope: Envelope::NULL,
            ring_locator: OnceLock::new(),
            holes: Vec::new(),
            shell: None,
            is_hole: false,
            is_valid: false,
            is_processed: false,
            is_included_set: false,
            is_included: false,
            visited_by_update_included_recursive: false,
        }
    }

    /// Creates an [`EdgeRing`] directly from an existing [`Curve`] (useful for testing
    /// ring containment and [`crate::polygonize::HoleAssigner`] without building a graph).
    pub fn from_curve(curve: Curve) -> Self {
        let factory = curve.factory();
        let envelope = *curve.envelope_internal();
        Self {
            factory,
            de_list: Vec::new(),
            ring: Some(curve),
            envelope,
            ring_locator: OnceLock::new(),
            holes: Vec::new(),
            shell: None,
            is_hole: false,
            is_valid: false,
            is_processed: false,
            is_included_set: false,
            is_included: false,
            visited_by_update_included_recursive: false,
        }
    }

    /// Adds a directed edge handle known to form part of this ring (`EdgeRing::add`).
    #[inline]
    pub fn add(&mut self, de: DirEdgeId) {
        self.de_list.push(de);
    }

    /// Walks the ring starting at `start_de` in `graph`, records every directed edge
    /// in this ring, assigns `ring_id` on each visited directed edge, and constructs
    /// the ring [`Curve`] (`EdgeRing::build`).
    pub fn build(
        &mut self,
        start_de: DirEdgeId,
        ring_id: EdgeRingId,
        graph: &mut PolygonizeGraph,
    ) -> GeosResult<()> {
        let max_steps = graph.planar_graph().num_dir_edges().max(1);
        let mut steps = 0usize;
        let mut de = start_de;
        loop {
            self.add(de);
            graph.set_dir_edge_ring(de, Some(ring_id));
            let Some(next) = graph.dir_edge_next(de) else {
                debug_assert!(false, "found unset next DE while building EdgeRing");
                break;
            };
            de = next;
            debug_assert!(de == start_de || graph.dir_edge_ring(de).is_none());
            steps += 1;
            if de == start_de || steps >= max_steps {
                break;
            }
        }
        self.build_ring(graph)
    }

    /// Builds (or rebuilds) the [`Curve`] geometry for this ring from its directed edges
    /// in `graph` using [`CurveBuilder`], reconciling Z/M ordinates across junctions and
    /// ring closure (`EdgeRing::getRingInternal`).
    pub fn build_ring(&mut self, graph: &PolygonizeGraph) -> GeosResult<()> {
        let mut has_z = false;
        let mut has_m = false;

        for &de in &self.de_list {
            if let Some(line) = graph.edge_line(de) {
                has_z |= line.has_z();
                has_m |= line.has_m();
            }
        }

        let mut builder = CurveBuilder::new(self.factory, has_z, has_m);

        for &de in &self.de_list {
            if let Some(line) = graph.edge_line(de) {
                let is_curved = line.geometry_type_id() == GeometryTypeId::CircularString;
                let is_forward = graph.dir_edge_direction(de);
                builder.add_sequence_directed(line.coordinates_ro(), is_curved, is_forward);
            }
        }

        builder.match_ring_zm()?;
        let curve = builder.get_geometry()?;
        self.envelope = *curve.envelope_internal();
        self.ring = Some(curve);
        self.ring_locator = OnceLock::new();
        Ok(())
    }

    /// Returns the slice of directed edges forming this ring (`EdgeRing::getEdges`).
    #[inline]
    pub fn edges(&self) -> &[DirEdgeId] {
        &self.de_list
    }

    /// Returns a reference to this ring's [`Curve`], if built and not yet moved out
    /// (`EdgeRing::getRingInternal`).
    #[inline]
    pub fn ring(&self) -> Option<&Curve> {
        self.ring.as_ref()
    }

    /// Transfers ownership of this ring's [`Curve`] to the caller (`EdgeRing::getRingOwnership`).
    ///
    /// Subsequent calls return `None`; the cached [`Self::envelope`] remains available.
    #[inline]
    pub fn take_ring(&mut self) -> Option<Curve> {
        self.ring.take()
    }

    /// Returns the cached bounding [`Envelope`] of this ring (`EdgeRing::getEnvelope`).
    #[inline]
    pub const fn envelope(&self) -> &Envelope {
        &self.envelope
    }

    /// Computes whether this ring is a hole (oriented CCW) (`EdgeRing::computeHole`).
    pub fn compute_hole(&mut self) {
        let Some(ring) = self.ring.as_ref() else {
            self.is_hole = false;
            return;
        };

        self.is_hole = match ring {
            Curve::CompoundCurve(_) => {
                let coords = ring.coordinates();
                Orientation::is_ccw(&coords)
            }
            Curve::LineString(ls) => Orientation::is_ccw(ls.coordinates_ro()),
            Curve::LinearRing(lr) => Orientation::is_ccw(lr.coordinates_ro()),
            Curve::CircularString(cs) => Orientation::is_ccw(cs.coordinates_ro()),
        };
    }

    /// Returns `true` if this ring is a hole (oriented counter-clockwise) (`EdgeRing::isHole`).
    #[inline]
    pub const fn is_hole(&self) -> bool {
        self.is_hole
    }

    /// Computes whether this ring is topologically valid (`EdgeRing::computeValid`).
    ///
    /// Matches GEOS 3.15.1:
    /// - Rings with `<= 3` points are invalid.
    /// - `LinearRing`s are validated with exact OGC ring validity rules (finite coords,
    ///   closed, at least 4 non-repeated points, and no self-intersections).
    /// - Curved rings (`CircularString` / `CompoundCurve`) with `> 3` points are treated
    ///   as valid, matching GEOS 3.15.1.
    pub fn compute_valid(&mut self) {
        let Some(ring) = self.ring.as_ref() else {
            self.is_valid = false;
            return;
        };

        if ring.num_points() <= 3 {
            self.is_valid = false;
            return;
        }

        self.is_valid = match ring {
            Curve::LinearRing(lr) => is_linear_ring_valid(lr),
            _ => true,
        };
    }

    /// Returns `true` if this ring was determined to be valid by [`Self::compute_valid`]
    /// (`EdgeRing::isValid`).
    #[inline]
    pub const fn is_valid(&self) -> bool {
        self.is_valid
    }

    /// Returns whether `included` has been determined for `extractOnlyPolygonal`
    /// (`EdgeRing::isIncludedSet`).
    #[inline]
    pub const fn is_included_set(&self) -> bool {
        self.is_included_set
    }

    /// Returns whether this ring is included in an `extractOnlyPolygonal` result
    /// (`EdgeRing::isIncluded`).
    #[inline]
    pub const fn is_included(&self) -> bool {
        self.is_included
    }

    /// Sets whether this ring is included in an `extractOnlyPolygonal` result
    /// (`EdgeRing::setIncluded`).
    #[inline]
    pub fn set_included(&mut self, included: bool) {
        self.is_included = included;
        self.is_included_set = true;
    }

    /// Returns whether this ring has been processed (`EdgeRing::isProcessed`).
    #[inline]
    pub const fn is_processed(&self) -> bool {
        self.is_processed
    }

    /// Sets the `processed` flag (`EdgeRing::setProcessed`).
    #[inline]
    pub fn set_processed(&mut self, processed: bool) {
        self.is_processed = processed;
    }

    /// Sets the containing shell ring handle for this hole ring (`EdgeRing::setShell`).
    #[inline]
    pub fn set_shell(&mut self, shell_ring: Option<EdgeRingId>) {
        self.shell = shell_ring;
    }

    /// Returns the assigned containing shell handle, if any.
    #[inline]
    pub const fn shell(&self) -> Option<EdgeRingId> {
        self.shell
    }

    /// Returns `true` if this ring has a containing shell assigned (`EdgeRing::hasShell`).
    #[inline]
    pub const fn has_shell(&self) -> bool {
        self.shell.is_some()
    }

    /// Returns the shell handle for this ring: `self_id` if this ring is a shell,
    /// or its parent `shell` if it is a hole (`EdgeRing::getShell`).
    #[inline]
    pub const fn get_shell(&self, self_id: EdgeRingId) -> Option<EdgeRingId> {
        if self.is_hole {
            self.shell
        } else {
            Some(self_id)
        }
    }

    /// Returns `true` if this ring is an outer hole (a hole not contained by any shell)
    /// (`EdgeRing::isOuterHole`).
    #[inline]
    pub const fn is_outer_hole(&self) -> bool {
        self.is_hole && !self.has_shell()
    }

    /// Returns `true` if this ring is an outer shell (shares an edge with an outer hole)
    /// (`EdgeRing::isOuterShell`).
    #[inline]
    pub fn is_outer_shell(&self, graph: &PolygonizeGraph, rings: &[EdgeRing]) -> bool {
        self.get_outer_hole(graph, rings).is_some()
    }

    /// Returns the outer hole adjacent to this shell, if one exists (`EdgeRing::getOuterHole`).
    pub fn get_outer_hole(
        &self,
        graph: &PolygonizeGraph,
        rings: &[EdgeRing],
    ) -> Option<EdgeRingId> {
        // Only shells can have outer holes
        if self.is_hole {
            return None;
        }

        for &de in &self.de_list {
            if let Some(adj_ring_id) = graph.sym_ring(de) {
                if rings[adj_ring_id.index()].is_outer_hole() {
                    return Some(adj_ring_id);
                }
            }
        }
        None
    }

    /// Updates `included` status for currently non-included shells reachable from `start_id`
    /// based on alternating inclusion across shared edges (`EdgeRing::updateIncludedRecursive`).
    ///
    /// Implemented iteratively with an explicit DFS stack to preserve exact post-order
    /// traversal semantics without risking stack overflow on deeply nested shells.
    pub fn update_included_recursive(
        start_id: EdgeRingId,
        graph: &PolygonizeGraph,
        rings: &mut [EdgeRing],
    ) {
        rings[start_id.index()].visited_by_update_included_recursive = true;
        if rings[start_id.index()].is_hole {
            return;
        }

        let mut stack: Vec<(EdgeRingId, usize)> = vec![(start_id, 0)];

        while let Some(&mut (curr_id, ref mut edge_idx)) = stack.last_mut() {
            let num_edges = rings[curr_id.index()].de_list.len();
            if *edge_idx < num_edges {
                let de = rings[curr_id.index()].de_list[*edge_idx];
                *edge_idx += 1;

                if let Some(adj_ring_id) = graph.sym_ring(de) {
                    if let Some(adj_shell_id) = rings[adj_ring_id.index()].get_shell(adj_ring_id) {
                        let adj = &mut rings[adj_shell_id.index()];
                        if !adj.is_included_set && !adj.visited_by_update_included_recursive {
                            adj.visited_by_update_included_recursive = true;
                            if !adj.is_hole {
                                stack.push((adj_shell_id, 0));
                            }
                        }
                    }
                }
            } else {
                stack.pop();

                let mut found_included: Option<bool> = None;
                for &de in &rings[curr_id.index()].de_list {
                    if let Some(adj_ring_id) = graph.sym_ring(de) {
                        if let Some(adj_shell_id) =
                            rings[adj_ring_id.index()].get_shell(adj_ring_id)
                        {
                            if rings[adj_shell_id.index()].is_included_set {
                                found_included = Some(!rings[adj_shell_id.index()].is_included);
                                break;
                            }
                        }
                    }
                }

                if let Some(inc) = found_included {
                    rings[curr_id.index()].set_included(inc);
                }
            }
        }
    }

    /// Adds a hole [`Curve`] to the polygon formed by this shell (`EdgeRing::addHole(Curve)`).
    #[inline]
    pub fn add_hole(&mut self, hole: Curve) {
        self.holes.push(hole);
    }

    /// Assigns `hole_id` to `shell_id` in `rings`, transferring the hole's [`Curve`]
    /// into the shell's hole list (`EdgeRing::addHole(EdgeRing*)`).
    pub fn add_hole_ring(shell_id: EdgeRingId, hole_id: EdgeRingId, rings: &mut [EdgeRing]) {
        rings[hole_id.index()].set_shell(Some(shell_id));
        if let Some(hole_curve) = rings[hole_id.index()].take_ring() {
            rings[shell_id.index()].add_hole(hole_curve);
        }
    }

    /// Returns the hole curves assigned to this shell.
    #[inline]
    pub fn holes(&self) -> &[Curve] {
        &self.holes
    }

    /// Constructs the [`Surface`] (`Polygon` or `CurvePolygon`) formed by this shell and
    /// any assigned holes (`EdgeRing::getPolygon`).
    ///
    /// Ownership of the shell ring and holes is transferred into the returned [`Surface`];
    /// subsequent calls return `Ok(None)`.
    pub fn get_polygon(&mut self) -> GeosResult<Option<Surface>> {
        let Some(shell) = self.ring.take() else {
            return Ok(None);
        };
        let holes = std::mem::take(&mut self.holes);
        if holes.is_empty() {
            self.factory.create_surface_shell(shell).map(Some)
        } else {
            self.factory.create_surface(shell, holes).map(Some)
        }
    }

    /// Determines the [`Location`] of `pt` relative to this ring (`EdgeRing::locate`).
    ///
    /// Uses a lazily constructed [`IndexedPointInAreaLocator`] for linear rings and
    /// exact curved ray-crossing ([`PointLocation::locate_in_ring_curve`]) for curved rings.
    pub fn locate(&self, pt: &CoordinateXY) -> Location {
        let Some(ring) = self.ring.as_ref() else {
            return Location::Exterior;
        };

        if ring.has_curved_types() {
            PointLocation::locate_in_ring_curve(pt, ring.as_ref())
        } else {
            let locator = self.ring_locator.get_or_init(|| {
                IndexedPointInAreaLocator::from_ref(ring.as_ref().as_geometry_ref()).ok()
            });
            match locator {
                Some(loc) => loc.locate(pt),
                None => PointLocation::locate_in_ring_curve(pt, ring.as_ref()),
            }
        }
    }

    /// Tests whether this ring contains `other_ring` (`EdgeRing::contains`).
    ///
    /// Requires proper envelope containment (which also guards against self-containment),
    /// followed by locating a non-boundary vertex of `other_ring` against `self`.
    pub fn contains(&self, other_ring: &EdgeRing) -> bool {
        if !self.envelope.contains_properly(&other_ring.envelope) {
            return false;
        }
        self.is_point_in_or_out(other_ring)
    }

    /// Tests whether `other_ring` lies inside or outside `self` by checking vertices of
    /// `other_ring` until one lies strictly in the interior or exterior of `self`
    /// (`EdgeRing::isPointInOrOut`).
    fn is_point_in_or_out(&self, other_ring: &EdgeRing) -> bool {
        struct PointTester<'a> {
            ring: &'a EdgeRing,
            done: bool,
            result: bool,
        }

        impl CoordinateFilter for PointTester<'_> {
            #[inline]
            fn is_done(&self) -> bool {
                self.done
            }

            #[inline]
            fn filter_xy(&mut self, pt: &CoordinateXY) {
                match self.ring.locate(pt) {
                    Location::Interior => {
                        self.done = true;
                        self.result = true;
                    }
                    Location::Exterior => {
                        self.done = true;
                        self.result = false;
                    }
                    Location::Boundary | Location::None => {
                        // Keep checking vertices for a determining location
                    }
                }
            }
        }

        let Some(other_curve) = other_ring.ring.as_ref() else {
            return false;
        };
        let mut tester = PointTester {
            ring: self,
            done: false,
            result: false,
        };
        other_curve.apply_ro(&mut tester);
        tester.result
    }

    /// Finds the innermost (smallest-envelope) shell in `candidate_ids` that contains `self`,
    /// or `None` if no candidate contains `self` (`EdgeRing::findEdgeRingContaining`).
    pub fn find_edge_ring_containing(
        &self,
        candidate_ids: &[EdgeRingId],
        rings: &[EdgeRing],
    ) -> Option<EdgeRingId> {
        let mut min_containing: Option<EdgeRingId> = None;
        for &candidate_id in candidate_ids {
            let candidate = &rings[candidate_id.index()];
            if candidate.contains(self)
                && min_containing.map_or(true, |min_id| {
                    rings[min_id.index()]
                        .envelope()
                        .contains(candidate.envelope())
                })
            {
                min_containing = Some(candidate_id);
            }
        }
        min_containing
    }

    /// Traverses a ring of directed edges in `graph` starting at `start_de`
    /// (`EdgeRing::findDirEdgesInRing`).
    #[inline]
    pub fn find_dir_edges_in_ring(start_de: DirEdgeId, graph: &PolygonizeGraph) -> Vec<DirEdgeId> {
        graph.find_dir_edges_in_ring(start_de)
    }

    /// Finds the first 2D coordinate in `test_pts` that is not present in `pts`,
    /// or `None` if every point of `test_pts` appears in `pts` (`EdgeRing::ptNotInList`).
    pub fn pt_not_in_list(
        test_pts: &CoordinateSequence,
        pts: &CoordinateSequence,
    ) -> Option<CoordinateXY> {
        for i in 0..test_pts.len() {
            let test_pt = test_pts.get_xy(i);
            if !Self::is_in_list(&test_pt, pts) {
                return Some(test_pt);
            }
        }
        None
    }

    /// Tests whether `pt` is 2D-equal to any coordinate in `pts` (`EdgeRing::isInList`).
    pub fn is_in_list(pt: &CoordinateXY, pts: &CoordinateSequence) -> bool {
        for i in 0..pts.len() {
            if *pt == pts.get_xy(i) {
                return true;
            }
        }
        false
    }
}

// ============================================================================
// Exact LinearRing validity check (port of IsValidOp::isValid(LinearRing*))
// ============================================================================

/// Validates a `LinearRing` with exact GEOS 3.15.1 `IsValidOp::isValid(const LinearRing*)`
/// semantics in `O(n log n)` time using `MonotoneChain` + `TemplateSTRtree` + `LineIntersector`:
/// 1. All coordinates have finite `x` and `y`.
/// 2. Ring is closed.
/// 3. At least 4 consecutive non-repeated vertices.
/// 4. No proper intersections, collinear overlaps, or non-adjacent vertex self-touches.
fn is_linear_ring_valid(ring: &LinearRing) -> bool {
    if ring.is_empty() {
        return true;
    }

    let seq = ring.coordinates_ro();

    // 1. Check all coordinates are finite
    for i in 0..seq.len() {
        let pt = seq.get_xy(i);
        if !pt.x.is_finite() || !pt.y.is_finite() {
            return false;
        }
    }

    // 2. Check ring closed
    if !ring.is_closed() {
        return false;
    }

    // 3. Check non-repeated vertex count >= 4
    if !is_non_repeated_size_at_least(seq, 4) {
        return false;
    }

    // 4. Deduplicate consecutive repeated points (matching PolygonTopologyAnalyzer::createSegString)
    let deduped;
    let pts = if seq.has_repeated_points() {
        deduped = RepeatedPointRemover::remove_repeated_points_seq(seq, 0.0);
        &deduped
    } else {
        seq
    };

    if pts.len() < 4 {
        return false;
    }

    !has_ring_self_intersection(pts)
}

fn is_non_repeated_size_at_least(seq: &CoordinateSequence, min_size: usize) -> bool {
    let mut num_pts = 0usize;
    let mut prev_pt: Option<CoordinateXY> = None;
    for i in 0..seq.len() {
        if num_pts >= min_size {
            return true;
        }
        let pt = seq.get_xy(i);
        if prev_pt.map_or(true, |prev| !pt.equals_2d(&prev)) {
            num_pts += 1;
        }
        prev_pt = Some(pt);
    }
    num_pts >= min_size
}

fn has_ring_self_intersection(pts: &CoordinateSequence) -> bool {
    let n = pts.len();
    let chains = MonotoneChainBuilder::get_chain_spans(pts, ());
    if chains.len() < 2 {
        return false;
    }

    let mut tree = TemplateSTRtree::<usize>::with_capacities(10, chains.len())
        .expect("node capacity 10 is always valid");
    for (idx, chain) in chains.iter().enumerate() {
        tree.insert(chain.envelope(), idx);
    }

    let mut li = LineIntersector::new();
    let mut found_self_intersection = false;

    tree.query_pairs(|&i, &j| {
        if found_self_intersection {
            return false;
        }
        if i == j {
            return true;
        }
        let c0 = &chains[i];
        let c1 = &chains[j];
        c0.compute_overlaps_with(pts, c1, pts, 0.0, |_, seg0, _, seg1| {
            if found_self_intersection || seg0 == seg1 {
                return;
            }
            let p00 = pts.get_xy(seg0);
            let p01 = pts.get_xy(seg0 + 1);
            let p10 = pts.get_xy(seg1);
            let p11 = pts.get_xy(seg1 + 1);
            li.compute_intersection(&p00, &p01, &p10, &p11);
            if !li.has_intersection() {
                return;
            }
            if li.is_proper() || li.get_intersection_num() >= 2 {
                found_self_intersection = true;
                return;
            }
            if !is_adjacent_in_ring(n, seg0, seg1) {
                found_self_intersection = true;
            }
        });
        !found_self_intersection
    });

    found_self_intersection
}

#[inline]
fn is_adjacent_in_ring(num_pts: usize, seg0: usize, seg1: usize) -> bool {
    let delta = seg0.abs_diff(seg1);
    delta <= 1 || delta >= num_pts - 2
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXYZM;

    fn xy(x: f64, y: f64) -> CoordinateXY {
        CoordinateXY::new(x, y)
    }

    fn linear_ring_er(gf: &GeometryFactory, pts: &[(f64, f64)]) -> EdgeRing {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| xy(x, y)).collect();
        let lr = gf
            .create_linear_ring(CoordinateSequence::from_xy(&coords))
            .unwrap();
        let mut er = EdgeRing::from_curve(Curve::LinearRing(lr));
        er.compute_valid();
        er.compute_hole();
        er
    }

    #[test]
    fn edge_ring_validity_cases() {
        let gf = GeometryFactory::new();

        // Valid CW square (shell)
        let sq = linear_ring_er(
            &gf,
            &[
                (0.0, 0.0),
                (0.0, 10.0),
                (10.0, 10.0),
                (10.0, 0.0),
                (0.0, 0.0),
            ],
        );
        assert!(sq.is_valid());
        assert!(!sq.is_hole());

        // Valid CCW square (hole)
        let hole = linear_ring_er(
            &gf,
            &[(2.0, 2.0), (8.0, 2.0), (8.0, 8.0), (2.0, 8.0), (2.0, 2.0)],
        );
        assert!(hole.is_valid());
        assert!(hole.is_hole());
        assert!(sq.contains(&hole));
        assert!(!hole.contains(&sq));
        assert!(!sq.contains(&sq));

        // Bowtie (self-crossing) -> invalid
        let bowtie = linear_ring_er(
            &gf,
            &[(0.0, 0.0), (4.0, 4.0), (4.0, 0.0), (0.0, 4.0), (0.0, 0.0)],
        );
        assert!(!bowtie.is_valid());

        // Pinched figure-8 touching at vertex (2,2) -> invalid
        let pinched = linear_ring_er(
            &gf,
            &[
                (0.0, 0.0),
                (2.0, 0.0),
                (2.0, 2.0),
                (4.0, 2.0),
                (4.0, 4.0),
                (2.0, 4.0),
                (2.0, 2.0),
                (0.0, 2.0),
                (0.0, 0.0),
            ],
        );
        assert!(!pinched.is_valid());

        // Spike / zero-width gore -> invalid
        let spike = linear_ring_er(
            &gf,
            &[
                (0.0, 0.0),
                (4.0, 0.0),
                (4.0, 4.0),
                (6.0, 4.0),
                (4.0, 4.0),
                (0.0, 4.0),
                (0.0, 0.0),
            ],
        );
        assert!(!spike.is_valid());

        // 3-point collapsed ring -> invalid
        let collapsed_lr = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                xy(0.0, 0.0),
                xy(1.0, 0.0),
                xy(0.0, 0.0),
            ]))
            .unwrap();
        let mut collapsed = EdgeRing::from_curve(Curve::LinearRing(collapsed_lr));
        collapsed.compute_valid();
        assert!(!collapsed.is_valid());

        // 4 points with duplicate collapsing to 3 distinct points -> invalid
        let dup_collapsed = linear_ring_er(&gf, &[(0.0, 0.0), (1.0, 0.0), (1.0, 0.0), (0.0, 0.0)]);
        assert!(!dup_collapsed.is_valid());

        // Collinear flat triangle -> invalid
        let flat = linear_ring_er(&gf, &[(0.0, 0.0), (1.0, 0.0), (2.0, 0.0), (0.0, 0.0)]);
        assert!(!flat.is_valid());
    }

    #[test]
    fn edge_ring_touching_hole_containment_and_pt_not_in_list() {
        let gf = GeometryFactory::new();

        // Shell [0..10]x[0..10] and hole touching shell boundary at (0,5)
        let shell = linear_ring_er(
            &gf,
            &[
                (0.0, 0.0),
                (0.0, 5.0),
                (0.0, 10.0),
                (10.0, 10.0),
                (10.0, 0.0),
                (0.0, 0.0),
            ],
        );
        // Hole touches shell at (0,5), interior vertices at (2,4), (2,6)
        let touching_hole = linear_ring_er(&gf, &[(0.0, 5.0), (2.0, 4.0), (2.0, 6.0), (0.0, 5.0)]);
        assert!(shell.contains(&touching_hole));

        // Adjacent square sharing edge (10,0)-(10,10) is NOT contained
        let adjacent = linear_ring_er(
            &gf,
            &[
                (10.0, 0.0),
                (10.0, 10.0),
                (20.0, 10.0),
                (20.0, 0.0),
                (10.0, 0.0),
            ],
        );
        assert!(!shell.contains(&adjacent));

        // pt_not_in_list & is_in_list
        let seq_a = CoordinateSequence::from_xy(&[xy(0.0, 0.0), xy(1.0, 1.0), xy(2.0, 2.0)]);
        let seq_b = CoordinateSequence::from_xy(&[xy(0.0, 0.0), xy(2.0, 2.0)]);
        assert!(EdgeRing::is_in_list(&xy(2.0, 2.0), &seq_b));
        assert!(!EdgeRing::is_in_list(&xy(1.0, 1.0), &seq_b));
        assert_eq!(EdgeRing::pt_not_in_list(&seq_a, &seq_b), Some(xy(1.0, 1.0)));
        assert_eq!(EdgeRing::pt_not_in_list(&seq_b, &seq_a), None);
    }

    #[test]
    fn edge_ring_zm_reconciliation_and_update_included_recursive() {
        let gf = GeometryFactory::with_srid(3857);
        let mut graph = PolygonizeGraph::new(gf);

        // Two concentric squares: outer [0..10]^2, inner [2..8]^2
        // Outer has Z/M on one edge, NaN on junction -> must reconcile Z/M!
        let e_outer_0 = gf
            .create_line_string(CoordinateSequence::from_xyzm(&[
                CoordinateXYZM::new(0.0, 0.0, f64::NAN, 1.0),
                CoordinateXYZM::new(10.0, 0.0, 2.0, f64::NAN),
            ]))
            .unwrap();
        let e_outer_1 = gf
            .create_line_string(CoordinateSequence::from_xyzm(&[
                CoordinateXYZM::new(10.0, 0.0, f64::NAN, 10.0),
                CoordinateXYZM::new(10.0, 10.0, 3.0, 20.0),
                CoordinateXYZM::new(0.0, 10.0, 4.0, 30.0),
                CoordinateXYZM::new(0.0, 0.0, 5.0, f64::NAN),
            ]))
            .unwrap();
        graph.add_line_string(&e_outer_0).unwrap();
        graph.add_line_string(&e_outer_1).unwrap();

        // Inner square [2..8]^2
        let e_inner = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                xy(2.0, 2.0),
                xy(8.0, 2.0),
                xy(8.0, 8.0),
                xy(2.0, 8.0),
                xy(2.0, 2.0),
            ]))
            .unwrap();
        graph.add_line_string(&e_inner).unwrap();

        let mut rings = graph.get_edge_rings().unwrap();
        assert_eq!(rings.len(), 4);

        let mut shells = Vec::new();
        let mut holes = Vec::new();
        for (i, er) in rings.iter_mut().enumerate() {
            er.compute_valid();
            assert!(er.is_valid());
            er.compute_hole();
            if er.is_hole() {
                holes.push(EdgeRingId::new(i));
            } else {
                shells.push(EdgeRingId::new(i));
            }
        }
        assert_eq!(shells.len(), 2);
        assert_eq!(holes.len(), 2);

        crate::polygonize::HoleAssigner::assign_holes_to_shells(&holes, &shells, &mut rings);

        // Outer shell gets included = true via outer hole
        for &sid in &shells {
            if let Some(outer_hole_id) = rings[sid.index()].get_outer_hole(&graph, &rings) {
                if !rings[outer_hole_id.index()].is_processed() {
                    rings[sid.index()].set_included(true);
                    rings[outer_hole_id.index()].set_processed(true);
                }
            }
        }

        // Propagate alternating inclusion to inner shell
        for &sid in &shells {
            if !rings[sid.index()].is_included_set() {
                EdgeRing::update_included_recursive(sid, &graph, &mut rings);
            }
        }

        // Outer shell (area 100) included = true, inner shell (area 36, inside hole) included = false!
        let mut included_areas = Vec::new();
        let mut excluded_areas = Vec::new();
        for &sid in &shells {
            let inc = rings[sid.index()].is_included();
            let area = rings[sid.index()].envelope().area();
            if inc {
                included_areas.push(area);
                let surf = rings[sid.index()].get_polygon().unwrap().unwrap();
                assert_eq!(surf.srid(), 3857);
                assert_eq!(surf.num_interior_rings(), 1);
                assert!(surf.has_z());
                assert!(surf.has_m());
                // Subsequent call returns None
                assert!(rings[sid.index()].get_polygon().unwrap().is_none());
            } else {
                excluded_areas.push(area);
            }
        }
        assert_eq!(included_areas, vec![100.0]);
        assert_eq!(excluded_areas, vec![36.0]);
    }

    #[test]
    fn edge_ring_large_polygon_validation_and_thread_safe_locate() {
        let gf = GeometryFactory::new();
        let n = 500usize;
        let mut pts = Vec::with_capacity(n + 1);
        for i in 0..n {
            let theta = -2.0 * crate::core::constants::MATH_PI * (i as f64) / (n as f64);
            pts.push(xy(100.0 * theta.cos(), 100.0 * theta.sin()));
        }
        pts.push(pts[0]);

        let lr = gf
            .create_linear_ring(CoordinateSequence::from_xy(&pts))
            .unwrap();
        let mut er = EdgeRing::from_curve(Curve::LinearRing(lr));
        er.compute_valid();
        er.compute_hole();
        assert!(er.is_valid());
        assert!(!er.is_hole());

        let probes = [
            (xy(0.0, 0.0), Location::Interior),
            (xy(50.0, 50.0), Location::Interior),
            (xy(100.0, 0.0), Location::Boundary),
            (xy(150.0, 0.0), Location::Exterior),
        ];
        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4)
                .map(|_| {
                    s.spawn(|| {
                        for &(pt, expected) in &probes {
                            assert_eq!(er.locate(&pt), expected);
                        }
                    })
                })
                .collect();
            for h in handles {
                h.join().unwrap();
            }
        });
    }
}
