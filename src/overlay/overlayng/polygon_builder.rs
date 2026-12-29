//! OverlayNG polygonal ring linking and polygon assembly:
//! - [`OverlayEdgeRing`] (`OverlayEdgeRing.h` / `OverlayEdgeRing.cpp`)
//! - [`MaximalEdgeRing`] (`MaximalEdgeRing.h` / `MaximalEdgeRing.cpp`)
//! - [`PolygonBuilder`] (`PolygonBuilder.h` / `PolygonBuilder.cpp`)

use std::fmt;
use std::sync::OnceLock;

use crate::algorithm::{IndexedPointInAreaLocator, PointLocation, PointOnGeometryLocator};
use crate::core::{
    CoordinateFilter, CoordinateSequence, CoordinateXY, Envelope, GeosError, GeosResult, Location,
    Orientation,
};
use crate::geom::{Curve, CurveBuilder, GeometryFactory, GeometryRef, Surface};
use crate::index::TemplateSTRtree;

use super::graph::{OverlayEdgeId, OverlayGraph};

// ============================================================================
// RingLocator (internal lazy point-in-ring locator for OverlayEdgeRing)
// ============================================================================

#[derive(Debug, Clone)]
enum RingLocator {
    Indexed(IndexedPointInAreaLocator),
    Curved,
}

#[inline]
fn curve_as_geom_ref(curve: &Curve) -> GeometryRef<'_> {
    match curve {
        Curve::LineString(ls) => GeometryRef::LineString(ls),
        Curve::LinearRing(lr) => GeometryRef::LinearRing(lr),
        Curve::CircularString(cs) => GeometryRef::CircularString(cs),
        Curve::CompoundCurve(cc) => GeometryRef::CompoundCurve(cc),
    }
}

// ============================================================================
// OverlayEdgeRing
// ============================================================================

/// A minimal closed ring of [`crate::overlay::overlayng::OverlayEdge`]s forming either a
/// polygon exterior shell or interior hole (`geos::operation::overlayng::OverlayEdgeRing`).
///
/// Shell/hole ownership relationships are stored as arena indices (`usize`) into the
/// owning [`PolygonBuilder`]'s ring table, eliminating raw self-referential pointers.
#[derive(Debug, Clone)]
pub struct OverlayEdgeRing {
    start_edge: OverlayEdgeId,
    ring: Curve,
    is_hole: bool,
    locator: OnceLock<RingLocator>,
    shell: Option<usize>,
    holes: Vec<usize>,
}

impl OverlayEdgeRing {
    /// Builds a minimal `OverlayEdgeRing` starting at `start` in `graph`, recording
    /// `ring_id` on every traversed half-edge (`OverlayEdgeRing::OverlayEdgeRing`).
    pub fn new(
        graph: &mut OverlayGraph,
        start: OverlayEdgeId,
        ring_id: usize,
        geometry_factory: &GeometryFactory,
    ) -> GeosResult<Self> {
        let ring = Self::compute_ring_geometry(graph, start, ring_id, geometry_factory)?;
        let is_hole = match &ring {
            Curve::CompoundCurve(cc) => {
                let seq = cc.coordinates();
                Orientation::is_ccw(&seq)
            }
            Curve::LineString(ls) => Orientation::is_ccw(ls.coordinates_ro()),
            Curve::LinearRing(lr) => Orientation::is_ccw(lr.coordinates_ro()),
            Curve::CircularString(cs) => Orientation::is_ccw(cs.coordinates_ro()),
        };

        Ok(Self {
            start_edge: start,
            ring,
            is_hole,
            locator: OnceLock::new(),
            shell: None,
            holes: Vec::new(),
        })
    }

    fn compute_ring_geometry(
        graph: &mut OverlayGraph,
        start: OverlayEdgeId,
        ring_id: usize,
        gfact: &GeometryFactory,
    ) -> GeosResult<Curve> {
        let first_coords = graph.edge(start).coordinates_ro();
        let has_z = first_coords.has_z();
        let has_m = first_coords.has_m();

        let mut cb = CurveBuilder::new(*gfact, has_z, has_m);
        let mut edge = start;

        loop {
            if graph.edge(edge).edge_ring() == Some(ring_id) {
                let c = *graph.orig(edge);
                return Err(GeosError::topology_at_xy(
                    "Edge visited twice during ring-building",
                    c.x,
                    c.y,
                ));
            }

            let is_curved = graph.edge(edge).is_curved();
            let pts = cb.get_seq(is_curved);
            graph.edge(edge).add_coordinates(pts);
            graph.edge_mut(edge).set_edge_ring(Some(ring_id));

            let next = graph.edge(edge).next_result().ok_or_else(|| {
                let d = *graph.dest(edge);
                GeosError::topology_at_xy("Found null edge in ring", d.x, d.y)
            })?;

            edge = next;
            if edge == start {
                break;
            }
        }

        cb.close_ring();
        cb.get_geometry()
    }

    /// Closes `pts` into a ring if non-empty (`OverlayEdgeRing::closeRing`).
    #[inline]
    pub fn close_ring(pts: &mut CoordinateSequence) {
        if !pts.is_empty() {
            pts.close_ring(false);
        }
    }

    /// Returns a reference to the ring [`Curve`] (`OverlayEdgeRing::getRingPtr`).
    #[inline]
    pub const fn ring(&self) -> &Curve {
        &self.ring
    }

    /// Consumes this `OverlayEdgeRing` and returns its [`Curve`] (`OverlayEdgeRing::getRing`).
    #[inline]
    pub fn into_ring(self) -> Curve {
        self.ring
    }

    /// Returns the cached bounding [`Envelope`] of this ring (`OverlayEdgeRing::getEnvelope`).
    #[inline]
    pub fn envelope(&self) -> &Envelope {
        self.ring.envelope_internal()
    }

    /// Returns `true` if this ring is a hole (CCW orientation) (`OverlayEdgeRing::isHole`).
    #[inline]
    pub const fn is_hole(&self) -> bool {
        self.is_hole
    }

    /// Returns the arena index of the containing shell ring, if assigned.
    #[inline]
    pub const fn shell_id(&self) -> Option<usize> {
        self.shell
    }

    /// Tests whether this ring has a containing shell assigned (`OverlayEdgeRing::hasShell`).
    #[inline]
    pub const fn has_shell(&self) -> bool {
        self.shell.is_some()
    }

    /// Returns the shell ring index for this ring: `self_id` if not a hole, otherwise its parent shell
    /// (`OverlayEdgeRing::getShell`).
    #[inline]
    pub const fn get_shell(&self, self_id: usize) -> Option<usize> {
        if self.is_hole {
            self.shell
        } else {
            Some(self_id)
        }
    }

    /// Returns the slice of hole ring arena indices assigned to this shell.
    #[inline]
    pub fn hole_ids(&self) -> &[usize] {
        &self.holes
    }

    /// Sets the containing shell ring index (caller is responsible for adding this ring to
    /// the shell's hole list via [`Self::add_hole`]).
    #[inline]
    pub fn set_shell_id(&mut self, shell_id: Option<usize>) {
        self.shell = shell_id;
    }

    /// Adds a hole ring index to this shell (`OverlayEdgeRing::addHole`).
    #[inline]
    pub fn add_hole(&mut self, hole_id: usize) {
        self.holes.push(hole_id);
    }

    /// Returns the starting [`OverlayEdgeId`] of this ring (`OverlayEdgeRing::getEdge`).
    #[inline]
    pub const fn edge(&self) -> OverlayEdgeId {
        self.start_edge
    }

    /// Returns the first 2D coordinate of this ring (`OverlayEdgeRing::getCoordinate`).
    #[inline]
    pub fn coordinate(&self) -> CoordinateXY {
        self.ring
            .coordinate()
            .unwrap_or_else(|| CoordinateXY::new(f64::NAN, f64::NAN))
    }

    /// Locates `pt` relative to this closed ring using a lazy indexed point-in-area locator
    /// (or exact curved ray-crossing for curved rings) (`OverlayEdgeRing::locate`).
    pub fn locate(&self, pt: &CoordinateXY) -> Location {
        let loc = self.locator.get_or_init(|| {
            if self.ring.has_curved_components() || self.ring.has_curved_types() {
                RingLocator::Curved
            } else {
                match IndexedPointInAreaLocator::from_ref(curve_as_geom_ref(&self.ring)) {
                    Ok(indexed) => RingLocator::Indexed(indexed),
                    Err(_) => RingLocator::Curved,
                }
            }
        });
        match loc {
            RingLocator::Indexed(indexed) => indexed.locate(pt),
            RingLocator::Curved => PointLocation::locate_in_ring_curve(pt, self.ring.as_ref()),
        }
    }

    /// Tests whether `other_ring` is properly contained in this ring
    /// (`OverlayEdgeRing::contains`).
    pub fn contains(&self, other_ring: &Self) -> bool {
        let env = self.envelope();
        let test_env = other_ring.envelope();
        if !env.contains_properly(test_env) {
            return false;
        }
        self.is_point_in_or_out(other_ring)
    }

    fn is_point_in_or_out(&self, other_ring: &Self) -> bool {
        struct PointTester<'a> {
            er: &'a OverlayEdgeRing,
            done: bool,
            result: bool,
        }

        impl CoordinateFilter for PointTester<'_> {
            fn filter_xy(&mut self, pt: &CoordinateXY) {
                let loc = self.er.locate(pt);
                if loc == Location::Interior {
                    self.done = true;
                    self.result = true;
                } else if loc == Location::Exterior {
                    self.done = true;
                    self.result = false;
                }
            }

            fn is_done(&self) -> bool {
                self.done
            }
        }

        let mut tester = PointTester {
            er: self,
            done: false,
            result: false,
        };
        other_ring.ring.apply_ro(&mut tester);
        tester.result
    }

    /// Finds the innermost enclosing shell ring from `candidates` containing `self`
    /// (`OverlayEdgeRing::findEdgeRingContaining`).
    pub fn find_edge_ring_containing(
        &self,
        rings: &[OverlayEdgeRing],
        candidates: &[usize],
    ) -> Option<usize> {
        let mut min_containing: Option<usize> = None;
        for &cand_id in candidates {
            let cand = &rings[cand_id];
            if cand.contains(self) {
                let is_smaller = match min_containing {
                    None => true,
                    Some(prev_id) => rings[prev_id].envelope().contains(cand.envelope()),
                };
                if is_smaller {
                    min_containing = Some(cand_id);
                }
            }
        }
        min_containing
    }

    /// Builds a [`Surface`] (`Polygon` or `CurvePolygon`) from this shell and its assigned holes
    /// (`OverlayEdgeRing::toSurface`).
    pub fn to_surface(
        &self,
        rings: &[OverlayEdgeRing],
        factory: &GeometryFactory,
    ) -> GeosResult<Surface> {
        if self.holes.is_empty() {
            return factory.create_surface_shell(self.ring.clone());
        }
        let mut hole_curves = Vec::with_capacity(self.holes.len());
        for &hole_id in &self.holes {
            hole_curves.push(rings[hole_id].ring.clone());
        }
        factory.create_surface(self.ring.clone(), hole_curves)
    }
}

// ============================================================================
// MaximalEdgeRing
// ============================================================================

/// A maximal ring of linked result-area [`crate::overlay::overlayng::OverlayEdge`]s that may
/// self-touch at pinch vertices and is subsequently decomposed into minimal
/// [`OverlayEdgeRing`]s (`geos::operation::overlayng::MaximalEdgeRing`).
#[derive(Debug, Clone, Copy)]
pub struct MaximalEdgeRing {
    id: usize,
    start_edge: OverlayEdgeId,
}

impl MaximalEdgeRing {
    const STATE_FIND_INCOMING: u8 = 1;
    const STATE_LINK_OUTGOING: u8 = 2;

    /// Creates a `MaximalEdgeRing` with arena handle `id` starting at `start_edge`
    /// and attaches all edges along its `next_result_max` cycle.
    pub fn new(graph: &mut OverlayGraph, start_edge: OverlayEdgeId, id: usize) -> GeosResult<Self> {
        let mer = Self { id, start_edge };
        mer.attach_edges(graph, start_edge)?;
        Ok(mer)
    }

    /// Returns the arena identifier of this maximal ring.
    #[inline]
    pub const fn id(&self) -> usize {
        self.id
    }

    /// Returns the starting half-edge of this maximal ring.
    #[inline]
    pub const fn start_edge(&self) -> OverlayEdgeId {
        self.start_edge
    }

    /// Traverses the CCW star of half-edges around `orig(node_edge)` and links
    /// consecutive incoming/outgoing result-area edges via `next_result_max`
    /// (`MaximalEdgeRing::linkResultAreaMaxRingAtNode`).
    pub fn link_result_area_max_ring_at_node(
        graph: &mut OverlayGraph,
        node_edge: OverlayEdgeId,
    ) -> GeosResult<()> {
        debug_assert!(graph.edge(node_edge).is_in_result_area());

        let end_out = graph.o_next(node_edge);
        let mut curr_out = end_out;
        let mut state = Self::STATE_FIND_INCOMING;
        let mut curr_result_in: Option<OverlayEdgeId> = None;

        loop {
            if let Some(in_edge) = curr_result_in {
                if graph.edge(in_edge).is_result_max_linked() {
                    return Ok(());
                }
            }

            match state {
                Self::STATE_FIND_INCOMING => {
                    let curr_in = graph.sym(curr_out);
                    if graph.edge(curr_in).is_in_result_area() {
                        curr_result_in = Some(curr_in);
                        state = Self::STATE_LINK_OUTGOING;
                    }
                }
                Self::STATE_LINK_OUTGOING => {
                    if graph.edge(curr_out).is_in_result_area() {
                        if let Some(in_edge) = curr_result_in {
                            graph.edge_mut(in_edge).set_next_result_max(Some(curr_out));
                        }
                        state = Self::STATE_FIND_INCOMING;
                    }
                }
                _ => unreachable!(),
            }

            curr_out = graph.o_next(curr_out);
            if curr_out == end_out {
                break;
            }
        }

        if state == Self::STATE_LINK_OUTGOING {
            let c = *graph.orig(node_edge);
            return Err(GeosError::topology_at_xy(
                "no outgoing edge found",
                c.x,
                c.y,
            ));
        }

        Ok(())
    }

    fn attach_edges(
        &self,
        graph: &mut OverlayGraph,
        p_start_edge: OverlayEdgeId,
    ) -> GeosResult<()> {
        let mut edge = p_start_edge;
        loop {
            if graph.edge(edge).edge_ring_max() == Some(self.id) {
                let c = *graph.orig(edge);
                return Err(GeosError::topology_at_xy(
                    "Ring edge visited twice",
                    c.x,
                    c.y,
                ));
            }
            let next = graph.edge(edge).next_result_max().ok_or_else(|| {
                let d = *graph.dest(edge);
                GeosError::topology_at_xy("Ring edge missing", d.x, d.y)
            })?;
            graph.edge_mut(edge).set_edge_ring_max(Some(self.id));
            edge = next;
            if edge == p_start_edge {
                break;
            }
        }
        Ok(())
    }

    /// Links minimal rings around every node of this maximal ring and builds all
    /// constituent [`OverlayEdgeRing`]s into `ring_storage`
    /// (`MaximalEdgeRing::buildMinimalRings`).
    pub fn build_minimal_rings(
        &self,
        graph: &mut OverlayGraph,
        geometry_factory: &GeometryFactory,
        ring_storage: &mut Vec<OverlayEdgeRing>,
    ) -> GeosResult<Vec<usize>> {
        self.link_minimal_rings(graph)?;
        let mut out_ids = Vec::new();
        let mut e = self.start_edge;
        loop {
            if graph.edge(e).edge_ring().is_none() {
                let ring_id = ring_storage.len();
                let oer = OverlayEdgeRing::new(graph, e, ring_id, geometry_factory)?;
                ring_storage.push(oer);
                out_ids.push(ring_id);
            }
            e = graph
                .edge(e)
                .next_result_max()
                .ok_or_else(|| GeosError::topology("Ring edge missing"))?;
            if e == self.start_edge {
                break;
            }
        }
        Ok(out_ids)
    }

    fn link_minimal_rings(&self, graph: &mut OverlayGraph) -> GeosResult<()> {
        let mut e = self.start_edge;
        loop {
            Self::link_min_ring_edges_at_node(graph, e, self.id)?;
            e = graph
                .edge(e)
                .next_result_max()
                .ok_or_else(|| GeosError::topology("Ring edge missing"))?;
            if e == self.start_edge {
                break;
            }
        }
        Ok(())
    }

    fn link_min_ring_edges_at_node(
        graph: &mut OverlayGraph,
        node_edge: OverlayEdgeId,
        max_ring_id: usize,
    ) -> GeosResult<()> {
        let end_out = node_edge;
        let mut curr_max_ring_out: Option<OverlayEdgeId> = Some(end_out);
        let mut curr_out = graph.o_next(end_out);

        loop {
            if Self::is_already_linked(graph, graph.sym(curr_out), max_ring_id) {
                return Ok(());
            }

            curr_max_ring_out = match curr_max_ring_out {
                None => Self::select_max_out_edge(graph, curr_out, max_ring_id),
                Some(out_edge) => Self::link_max_in_edge(graph, curr_out, out_edge, max_ring_id),
            };

            curr_out = graph.o_next(curr_out);
            if curr_out == end_out {
                break;
            }
        }

        if curr_max_ring_out.is_some() {
            let c = *graph.orig(node_edge);
            return Err(GeosError::topology_at_xy(
                "Unmatched edge found during min-ring linking",
                c.x,
                c.y,
            ));
        }

        Ok(())
    }

    #[inline]
    fn is_already_linked(graph: &OverlayGraph, edge: OverlayEdgeId, max_ring_id: usize) -> bool {
        let oe = graph.edge(edge);
        oe.edge_ring_max() == Some(max_ring_id) && oe.is_result_linked()
    }

    #[inline]
    fn select_max_out_edge(
        graph: &OverlayGraph,
        curr_out: OverlayEdgeId,
        max_ring_id: usize,
    ) -> Option<OverlayEdgeId> {
        if graph.edge(curr_out).edge_ring_max() == Some(max_ring_id) {
            Some(curr_out)
        } else {
            None
        }
    }

    #[inline]
    fn link_max_in_edge(
        graph: &mut OverlayGraph,
        curr_out: OverlayEdgeId,
        curr_max_ring_out: OverlayEdgeId,
        max_ring_id: usize,
    ) -> Option<OverlayEdgeId> {
        let curr_in = graph.sym(curr_out);
        if graph.edge(curr_in).edge_ring_max() != Some(max_ring_id) {
            return Some(curr_max_ring_out);
        }
        graph
            .edge_mut(curr_in)
            .set_next_result(Some(curr_max_ring_out));
        None
    }

    /// Formats the coordinate cycle of this maximal ring for diagnostics.
    pub fn fmt_in_graph(&self, graph: &OverlayGraph, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "LINESTRING (")?;
        let mut edge = self.start_edge;
        let mut first = true;
        loop {
            if !first {
                write!(f, ", ")?;
            }
            first = false;
            let o = graph.orig(edge);
            write!(f, "{} {}", o.x, o.y)?;
            let Some(next) = graph.edge(edge).next_result_max() else {
                break;
            };
            edge = next;
            if edge == self.start_edge {
                break;
            }
        }
        let d = graph.dest(edge);
        write!(f, ", {} {})", d.x, d.y)
    }
}

// ============================================================================
// PolygonBuilder
// ============================================================================

/// Assembles [`Surface`] (`Polygon` and `CurvePolygon`) result geometries from
/// marked result-area edges in an [`OverlayGraph`]
/// (`geos::operation::overlayng::PolygonBuilder`).
#[derive(Debug)]
pub struct PolygonBuilder {
    geometry_factory: GeometryFactory,
    shell_list: Vec<usize>,
    free_hole_list: Vec<usize>,
    is_enforce_polygonal: bool,
    rings: Vec<OverlayEdgeRing>,
}

impl PolygonBuilder {
    /// Builds minimal shells and holes from `result_area_edges` with polygonal
    /// topology enforcement enabled (`is_enforce_polygonal = true`).
    pub fn new(
        graph: &mut OverlayGraph,
        result_area_edges: &[OverlayEdgeId],
        geom_fact: &GeometryFactory,
    ) -> GeosResult<Self> {
        Self::with_enforce_polygonal(graph, result_area_edges, geom_fact, true)
    }

    /// Builds minimal shells and holes from `result_area_edges` with configurable
    /// `is_enforce_polygonal` checking.
    pub fn with_enforce_polygonal(
        graph: &mut OverlayGraph,
        result_area_edges: &[OverlayEdgeId],
        geom_fact: &GeometryFactory,
        is_enforce_polygonal: bool,
    ) -> GeosResult<Self> {
        let mut builder = Self {
            geometry_factory: *geom_fact,
            shell_list: Vec::new(),
            free_hole_list: Vec::new(),
            is_enforce_polygonal,
            rings: Vec::new(),
        };
        builder.build_rings(graph, result_area_edges)?;
        Ok(builder)
    }

    /// Returns the built [`Surface`]s (`PolygonBuilder::getPolygons`).
    pub fn get_polygons(&self) -> GeosResult<Vec<Surface>> {
        let mut result = Vec::with_capacity(self.shell_list.len());
        for &shell_id in &self.shell_list {
            let poly = self.rings[shell_id].to_surface(&self.rings, &self.geometry_factory)?;
            result.push(poly);
        }
        Ok(result)
    }

    /// Consumes this `PolygonBuilder` and returns the built [`Surface`]s without cloning rings.
    pub fn into_polygons(self) -> GeosResult<Vec<Surface>> {
        let Self {
            geometry_factory,
            shell_list,
            rings,
            ..
        } = self;

        let mut ring_slots: Vec<Option<OverlayEdgeRing>> = rings.into_iter().map(Some).collect();
        let mut result = Vec::with_capacity(shell_list.len());

        for shell_id in shell_list {
            let shell = ring_slots[shell_id]
                .take()
                .ok_or_else(|| GeosError::assertion_failed("Shell ring already consumed"))?;
            let hole_ids = shell.holes;
            let shell_curve = shell.ring;
            if hole_ids.is_empty() {
                result.push(geometry_factory.create_surface_shell(shell_curve)?);
            } else {
                let mut hole_curves = Vec::with_capacity(hole_ids.len());
                for hole_id in hole_ids {
                    let hole = ring_slots[hole_id]
                        .take()
                        .ok_or_else(|| GeosError::assertion_failed("Hole ring already consumed"))?;
                    hole_curves.push(hole.ring);
                }
                result.push(geometry_factory.create_surface(shell_curve, hole_curves)?);
            }
        }

        Ok(result)
    }

    /// Returns the arena indices of all exterior shell rings (`PolygonBuilder::getShellRings`).
    #[inline]
    pub fn shell_ring_ids(&self) -> &[usize] {
        &self.shell_list
    }

    /// Returns all constructed [`OverlayEdgeRing`]s indexed by ring ID.
    #[inline]
    pub fn rings(&self) -> &[OverlayEdgeRing] {
        &self.rings
    }

    /// Returns borrowed references to all exterior shell [`OverlayEdgeRing`]s.
    pub fn shell_rings(&self) -> Vec<&OverlayEdgeRing> {
        self.shell_list.iter().map(|&id| &self.rings[id]).collect()
    }

    fn build_rings(
        &mut self,
        graph: &mut OverlayGraph,
        result_area_edges: &[OverlayEdgeId],
    ) -> GeosResult<()> {
        Self::link_result_area_edges_max(graph, result_area_edges)?;
        let max_rings = Self::build_maximal_rings(graph, result_area_edges)?;
        self.build_minimal_rings(graph, &max_rings)?;
        self.place_free_holes()?;
        Ok(())
    }

    fn link_result_area_edges_max(
        graph: &mut OverlayGraph,
        result_edges: &[OverlayEdgeId],
    ) -> GeosResult<()> {
        for &edge in result_edges {
            MaximalEdgeRing::link_result_area_max_ring_at_node(graph, edge)?;
        }
        Ok(())
    }

    fn build_maximal_rings(
        graph: &mut OverlayGraph,
        edges: &[OverlayEdgeId],
    ) -> GeosResult<Vec<MaximalEdgeRing>> {
        let mut max_rings = Vec::new();
        for &e in edges {
            if graph.edge(e).is_in_result_area()
                && graph.edge_label(e).is_boundary_either()
                && graph.edge(e).edge_ring_max().is_none()
            {
                let id = max_rings.len();
                max_rings.push(MaximalEdgeRing::new(graph, e, id)?);
            }
        }
        Ok(max_rings)
    }

    fn build_minimal_rings(
        &mut self,
        graph: &mut OverlayGraph,
        max_rings: &[MaximalEdgeRing],
    ) -> GeosResult<()> {
        for er_max in max_rings {
            let min_ring_ids =
                er_max.build_minimal_rings(graph, &self.geometry_factory, &mut self.rings)?;
            self.assign_shells_and_holes(&min_ring_ids)?;
        }
        Ok(())
    }

    fn assign_shells_and_holes(&mut self, min_ring_ids: &[usize]) -> GeosResult<()> {
        let shell = self.find_single_shell(min_ring_ids)?;
        if let Some(shell_id) = shell {
            self.assign_holes(shell_id, min_ring_ids);
            self.shell_list.push(shell_id);
        } else {
            self.free_hole_list.extend_from_slice(min_ring_ids);
        }
        Ok(())
    }

    fn find_single_shell(&self, edge_ring_ids: &[usize]) -> GeosResult<Option<usize>> {
        let mut shell_count = 0usize;
        let mut shell = None;
        for &er_id in edge_ring_ids {
            if !self.rings[er_id].is_hole() {
                shell = Some(er_id);
                shell_count += 1;
            }
        }
        if shell_count > 1 {
            return Err(GeosError::assertion_failed(
                "found two shells in EdgeRing list",
            ));
        }
        Ok(shell)
    }

    fn assign_holes(&mut self, shell_id: usize, edge_ring_ids: &[usize]) {
        for &er_id in edge_ring_ids {
            if self.rings[er_id].is_hole() {
                self.rings[er_id].set_shell_id(Some(shell_id));
                self.rings[shell_id].add_hole(er_id);
            }
        }
    }

    fn place_free_holes(&mut self) -> GeosResult<()> {
        if self.free_hole_list.is_empty() {
            return Ok(());
        }

        let mut index = TemplateSTRtree::<usize>::with_capacities(10, self.shell_list.len())?;
        for &shell_id in &self.shell_list {
            index.insert(self.rings[shell_id].envelope(), shell_id);
        }
        index.build();

        let free_holes = self.free_hole_list.clone();
        let mut shell_overlaps = Vec::new();
        for hole_id in free_holes {
            if self.rings[hole_id].get_shell(hole_id).is_none() {
                shell_overlaps.clear();
                index.query_built_with(self.rings[hole_id].envelope(), |&shell_id| {
                    shell_overlaps.push(shell_id);
                });

                let shell =
                    self.rings[hole_id].find_edge_ring_containing(&self.rings, &shell_overlaps);
                if self.is_enforce_polygonal && shell.is_none() {
                    let c = self.rings[hole_id].coordinate();
                    return Err(GeosError::topology_at_xy(
                        "unable to assign free hole to a shell",
                        c.x,
                        c.y,
                    ));
                }
                if let Some(shell_id) = shell {
                    self.rings[hole_id].set_shell_id(Some(shell_id));
                    self.rings[shell_id].add_hole(hole_id);
                }
            }
        }

        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::Geometry;
    use crate::overlay::overlayng::edge::EdgeNodingBuilder;
    use crate::overlay::overlayng::graph::OverlayLabeller;
    use crate::overlay::overlayng::input::InputGeometry;
    use crate::overlay::overlayng::label::OverlayOpCode;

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
    fn polygon_builder_assembles_difference_with_free_hole() {
        let gf = GeometryFactory::new();
        let outer = square(&gf, 0.0, 0.0, 20.0, 20.0);
        let inner = square(&gf, 5.0, 5.0, 15.0, 15.0);

        let mut builder = EdgeNodingBuilder::new(None, None);
        let edges = builder.build(&outer, Some(&inner)).unwrap();
        let mut graph = OverlayGraph::with_capacity(edges.len());
        for e in edges {
            graph.add_edge(e).unwrap();
        }
        let ig = InputGeometry::new(&outer, Some(&inner));
        {
            let mut labeller = OverlayLabeller::new(&mut graph, &ig);
            labeller.compute_labelling().unwrap();
            labeller.mark_result_area_edges(OverlayOpCode::Difference);
            labeller.unmark_duplicate_edges_from_result_area();
        }

        let area_edges = graph.result_area_edges();
        let pb = PolygonBuilder::new(&mut graph, &area_edges, &gf).unwrap();
        assert_eq!(pb.shell_rings().len(), 1);
        let polys = pb.into_polygons().unwrap();
        assert_eq!(polys.len(), 1);
        assert_eq!(polys[0].num_interior_rings(), 1);
        assert!((polys[0].area() - 300.0).abs() < 1e-12);
    }

    #[test]
    fn polygon_builder_splits_pinch_touching_rings_into_minimal_rings() {
        let gf = GeometryFactory::new();
        // Two squares touching at corner (10, 10)
        let sq_a = square(&gf, 0.0, 0.0, 10.0, 10.0);
        let sq_b = square(&gf, 10.0, 10.0, 20.0, 20.0);

        let mut builder = EdgeNodingBuilder::new(None, None);
        let edges = builder.build(&sq_a, Some(&sq_b)).unwrap();
        let mut graph = OverlayGraph::with_capacity(edges.len());
        for e in edges {
            graph.add_edge(e).unwrap();
        }
        let ig = InputGeometry::new(&sq_a, Some(&sq_b));
        {
            let mut labeller = OverlayLabeller::new(&mut graph, &ig);
            labeller.compute_labelling().unwrap();
            labeller.mark_result_area_edges(OverlayOpCode::Union);
            labeller.unmark_duplicate_edges_from_result_area();
        }

        let area_edges = graph.result_area_edges();
        let pb = PolygonBuilder::new(&mut graph, &area_edges, &gf).unwrap();
        let polys = pb.into_polygons().unwrap();
        assert_eq!(polys.len(), 2);
        let total_area: f64 = polys.iter().map(Surface::area).sum();
        assert!((total_area - 200.0).abs() < 1e-12);
    }

    #[test]
    fn polygon_builder_nested_island_inside_hole_assigns_innermost_shell() {
        let gf = GeometryFactory::new();
        // Outer shell [0..30]^2 with hole [5..25]^2, plus island [10..20]^2 with its own hole [13..17]^2
        // Built via SymDifference of ([0..30]^2 \ [5..25]^2) and ([10..20]^2 \ [13..17]^2)
        let shell_outer = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(0.0, 30.0),
                CoordinateXY::new(30.0, 30.0),
                CoordinateXY::new(30.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let hole_outer = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 5.0),
                CoordinateXY::new(25.0, 5.0),
                CoordinateXY::new(25.0, 25.0),
                CoordinateXY::new(5.0, 25.0),
                CoordinateXY::new(5.0, 5.0),
            ]))
            .unwrap();
        let donut_a: Geometry = gf
            .create_polygon(shell_outer, vec![hole_outer])
            .unwrap()
            .into();

        let shell_inner = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(10.0, 20.0),
                CoordinateXY::new(20.0, 20.0),
                CoordinateXY::new(20.0, 10.0),
                CoordinateXY::new(10.0, 10.0),
            ]))
            .unwrap();
        let hole_inner = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(13.0, 13.0),
                CoordinateXY::new(17.0, 13.0),
                CoordinateXY::new(17.0, 17.0),
                CoordinateXY::new(13.0, 17.0),
                CoordinateXY::new(13.0, 13.0),
            ]))
            .unwrap();
        let donut_b: Geometry = gf
            .create_polygon(shell_inner, vec![hole_inner])
            .unwrap()
            .into();

        let mut builder = EdgeNodingBuilder::new(None, None);
        let edges = builder.build(&donut_a, Some(&donut_b)).unwrap();
        let mut graph = OverlayGraph::with_capacity(edges.len());
        for e in edges {
            graph.add_edge(e).unwrap();
        }
        let ig = InputGeometry::new(&donut_a, Some(&donut_b));
        {
            let mut labeller = OverlayLabeller::new(&mut graph, &ig);
            labeller.compute_labelling().unwrap();
            labeller.mark_result_area_edges(OverlayOpCode::Union);
            labeller.unmark_duplicate_edges_from_result_area();
        }

        let area_edges = graph.result_area_edges();
        let pb = PolygonBuilder::new(&mut graph, &area_edges, &gf).unwrap();
        let polys = pb.get_polygons().unwrap();
        assert_eq!(polys.len(), 2);
        // Each donut has 1 hole: (900 - 400) + (100 - 16) = 584
        for p in &polys {
            assert_eq!(p.num_interior_rings(), 1);
        }
        let total_area: f64 = polys.iter().map(Surface::area).sum();
        assert!((total_area - 584.0).abs() < 1e-12);
    }
}
