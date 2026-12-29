//! Topology-preserving Visvalingam-Whyatt coverage simplification
//! (`geos::coverage::CoverageSimplifier`, `geos::coverage::TPVWSimplifier`,
//! `geos::coverage::CornerArea`) matching GEOS 3.15.1.

use std::cmp::{Ordering, Reverse};
use std::collections::BinaryHeap;

use crate::algorithm::LineIntersector;
use crate::core::constants::{MATH_PI, NO_COORD_INDEX};
use crate::core::{
    Angle, CoordinateSequence, CoordinateXY, Envelope, GeosError, GeosResult, Orientation, Triangle,
};
use crate::geom::Geometry;
use crate::index::{TemplateSTRtree, VertexSequencePackedRtree};
use crate::simplify::LinkedLine;

use super::edges::{seq_envelope, CoverageElements, CoverageRingEdges};

/// Computes the weighted Visvalingam-Whyatt corner area (`geos::coverage::CornerArea`).
///
/// When `smooth_weight == 0.0` (the GEOS default), this equals the standard triangle area
/// `Triangle::area(pp, p, pn)`. Higher weights in `(0.0, 1.0]` reduce the effective area
/// of wide/flat corners to prefer smoother bends.
#[derive(Debug, Clone, Copy)]
pub struct CornerArea {
    smooth_weight: f64,
}

impl Default for CornerArea {
    #[inline]
    fn default() -> Self {
        Self {
            smooth_weight: Self::DEFAULT_SMOOTH_WEIGHT,
        }
    }
}

impl CornerArea {
    /// Default smooth weight (`0.0`, pure Visvalingam-Whyatt triangle area).
    pub const DEFAULT_SMOOTH_WEIGHT: f64 = 0.0;

    /// Creates a new [`CornerArea`] with `smooth_weight` in `[0.0, 1.0]`.
    pub fn new(smooth_weight: f64) -> GeosResult<Self> {
        if smooth_weight.is_nan() || !(0.0..=1.0).contains(&smooth_weight) {
            return Err(GeosError::illegal_argument(
                "smoothWeight must be in [0.0, 1.0]",
            ));
        }
        Ok(Self { smooth_weight })
    }

    /// Returns the configured smooth weight.
    #[inline]
    pub const fn smooth_weight(&self) -> f64 {
        self.smooth_weight
    }

    /// Computes the corner area for vertex triple `(pp, p, pn)`.
    #[inline]
    pub fn area(&self, pp: &CoordinateXY, p: &CoordinateXY, pn: &CoordinateXY) -> f64 {
        let area = Triangle::area_of(pp, p, pn);
        if self.smooth_weight == 0.0 || area == 0.0 {
            return area;
        }
        let ang = Angle::angle_between(pp, p, pn);
        let ang_norm = (ang / MATH_PI).clamp(0.0, 1.0);
        let ang_factor = 1.0 - self.smooth_weight * ang_norm;
        area * ang_factor
    }
}

/// Simplifies the boundaries of a polygonal coverage while preserving coverage
/// topology (`geos::coverage::CoverageSimplifier`, `GEOSCoverageSimplifyVW_r`).
///
/// Uses topology-preserving Visvalingam-Whyatt simplification ([`TPVWSimplifier`])
/// with area tolerance `tolerance * tolerance`:
/// - Shared interior edges are simplified identically on both adjacent polygons.
/// - No edges cross or touch after simplification (for valid coverages).
/// - Polygons never collapse or disappear (closed rings simplify down to at least a triangle).
#[derive(Debug)]
pub struct CoverageSimplifier<'a> {
    coverage: Vec<&'a Geometry>,
    smooth_weight: f64,
}

impl<'a> CoverageSimplifier<'a> {
    /// Creates a new [`CoverageSimplifier`] over `coverage`.
    pub fn new(coverage: &[&'a Geometry]) -> Self {
        Self {
            coverage: coverage.to_vec(),
            smooth_weight: CornerArea::DEFAULT_SMOOTH_WEIGHT,
        }
    }

    /// Sets the corner-area smoothing weight in `[0.0, 1.0]`.
    pub fn set_smooth_weight(&mut self, smooth_weight: f64) -> GeosResult<()> {
        let _ = CornerArea::new(smooth_weight)?;
        self.smooth_weight = smooth_weight;
        Ok(())
    }

    /// Simplifies all edges (both outer boundary and inner shared edges) of the coverage
    /// using linear `tolerance` (`preserveBoundary == 0`).
    pub fn simplify(&self, tolerance: f64) -> GeosResult<Vec<Geometry>> {
        self.simplify_mode(tolerance, SimplifyMode::All)
    }

    /// Simplifies only interior (shared) edges of the coverage, preserving outer
    /// boundary edges unchanged (`preserveBoundary == 1`).
    pub fn simplify_inner(&self, tolerance: f64) -> GeosResult<Vec<Geometry>> {
        self.simplify_mode(tolerance, SimplifyMode::InnerOnly)
    }

    /// Simplifies only exterior (non-shared) boundary edges of the coverage,
    /// preserving shared interior edges unchanged.
    pub fn simplify_outer(&self, tolerance: f64) -> GeosResult<Vec<Geometry>> {
        self.simplify_mode(tolerance, SimplifyMode::OuterOnly)
    }

    /// Simplifies the coverage using per-polygon linear tolerances.
    ///
    /// For edges shared between two polygons, the smaller of the two polygons'
    /// tolerances is used. Polygons with tolerance `<= 0.0` retain all vertices on
    /// their edges (except possibly collinear vertices if `0.0`).
    pub fn simplify_with_tolerances(&self, tolerances: &[f64]) -> GeosResult<Vec<Geometry>> {
        if tolerances.len() != self.coverage.len() {
            return Err(GeosError::illegal_argument(
                "Number of tolerances must match number of coverage geometries",
            ));
        }
        for &t in tolerances {
            if t.is_nan() {
                return Err(GeosError::illegal_argument("Tolerance must not be NaN"));
            }
        }
        if self.coverage.is_empty() {
            return Ok(Vec::new());
        }

        let gf = self.coverage[0].factory();
        let mut ring_edges = CoverageRingEdges::build(&self.coverage);
        let corner_area = CornerArea::new(self.smooth_weight)?;

        let mut vw_edges = Vec::with_capacity(ring_edges.edges().len());
        for edge in ring_edges.edges() {
            let [a0, a1] = edge.adjacent_indices();
            let tol = match (a0, a1) {
                (Some(i0), Some(i1)) => tolerances[i0].min(tolerances[i1]),
                (Some(i0), None) => tolerances[i0],
                (None, Some(i1)) => tolerances[i1],
                (None, None) => 0.0,
            };
            let removable = tol >= 0.0;
            let area_tol = if tol <= 0.0 { 0.0 } else { tol * tol };
            vw_edges.push(VwEdge::new(
                edge.coordinates().clone(),
                edge.is_free_ring(),
                removable,
                area_tol,
            ));
        }

        TPVWSimplifier::simplify_edges(&mut vw_edges, corner_area)?;
        for (edge, vw) in ring_edges.edges_mut().iter_mut().zip(vw_edges) {
            edge.set_coordinates(vw.into_coordinates());
        }
        ring_edges.build_geometries(&gf)
    }

    fn simplify_mode(&self, tolerance: f64, mode: SimplifyMode) -> GeosResult<Vec<Geometry>> {
        if tolerance.is_nan() {
            return Err(GeosError::illegal_argument("Tolerance must not be NaN"));
        }
        if self.coverage.is_empty() {
            return Ok(Vec::new());
        }

        let effective_tol = if tolerance < 0.0 { 0.0 } else { tolerance };
        let area_tol = effective_tol * effective_tol;

        let gf = self.coverage[0].factory();
        let mut ring_edges = CoverageRingEdges::build(&self.coverage);
        let corner_area = CornerArea::new(self.smooth_weight)?;

        let mut vw_edges = Vec::with_capacity(ring_edges.edges().len());
        for edge in ring_edges.edges() {
            let removable = match mode {
                SimplifyMode::All => true,
                SimplifyMode::InnerOnly => edge.is_interior(),
                SimplifyMode::OuterOnly => edge.is_exterior(),
            };
            vw_edges.push(VwEdge::new(
                edge.coordinates().clone(),
                edge.is_free_ring(),
                removable,
                area_tol,
            ));
        }

        TPVWSimplifier::simplify_edges(&mut vw_edges, corner_area)?;
        for (edge, vw) in ring_edges.edges_mut().iter_mut().zip(vw_edges) {
            edge.set_coordinates(vw.into_coordinates());
        }
        ring_edges.build_geometries(&gf)
    }
}

impl CoverageSimplifier<'_> {
    /// C-API compatible wrapper matching `GEOSCoverageSimplifyVW_r`.
    ///
    /// Accepts a collection geometry (`GeometryCollection` or `MultiPolygon`),
    /// returning a `GeometryCollection` of simplified geometries in input order
    /// with the input SRID.
    pub fn simplify_collection(
        input: &Geometry,
        tolerance: f64,
        preserve_boundary: bool,
    ) -> GeosResult<Geometry> {
        let elems = CoverageElements::from_collection(input)?;
        let refs = elems.as_refs();
        let simplifier = CoverageSimplifier::new(&refs);
        let simple = if preserve_boundary {
            simplifier.simplify_inner(tolerance)?
        } else {
            simplifier.simplify(tolerance)?
        };
        let gf = input.factory();
        let mut col: Geometry = gf.create_geometry_collection(simple).into();
        col.set_srid(input.srid());
        Ok(col)
    }

    /// C-API integer-flag wrapper matching `GEOSCoverageSimplifyVW_r`
    /// (`preserve_boundary`: `0` = simplify all, `1` = preserve outer boundary).
    pub fn simplify_collection_i32(
        input: &Geometry,
        tolerance: f64,
        preserve_boundary: i32,
    ) -> GeosResult<Geometry> {
        let preserve = match preserve_boundary {
            0 => false,
            1 => true,
            _ => {
                return Err(GeosError::illegal_argument(format!(
                    "Invalid preserveBoundary flag: {preserve_boundary}"
                )));
            }
        };
        Self::simplify_collection(input, tolerance, preserve)
    }
}

#[derive(Debug, Clone, Copy)]
enum SimplifyMode {
    All,
    InnerOnly,
    OuterOnly,
}

/// Topology-Preserving Visvalingam-Whyatt line network simplifier
/// (`geos::coverage::TPVWSimplifier`).
#[derive(Debug, Clone, Copy, Default)]
pub struct TPVWSimplifier;

impl TPVWSimplifier {
    /// Simplifies a set of [`VwEdge`]s in place while preventing any edge from
    /// crossing, touching, or collapsing onto another edge or itself.
    fn simplify_edges(edges: &mut [VwEdge], corner_area: CornerArea) -> GeosResult<()> {
        if edges.is_empty() {
            return Ok(());
        }

        // Index all edges (both removable and fixed obstacles) by their initial envelopes.
        // Vertex removal never expands an edge's bounding box, so this index stays valid.
        let mut edge_tree = TemplateSTRtree::<usize>::with_capacities(10, edges.len())?;
        for (idx, edge) in edges.iter().enumerate() {
            if !edge.envelope.is_null() {
                edge_tree.insert(&edge.envelope, idx);
            }
        }
        edge_tree.build();

        let mut li = LineIntersector::new();
        let mut vert_hits: Vec<usize> = Vec::new();

        for e_idx in 0..edges.len() {
            if !edges[e_idx].is_removable || edges[e_idx].linked.size() <= edges[e_idx].min_size {
                continue;
            }
            simplify_single_edge(
                e_idx,
                edges,
                &edge_tree,
                corner_area,
                &mut li,
                &mut vert_hits,
            );
        }

        Ok(())
    }
}

#[derive(Debug, Clone)]
struct VwEdge {
    linked: LinkedLine,
    vrtree: VertexSequencePackedRtree,
    envelope: Envelope,
    is_free_ring: bool,
    is_closed: bool,
    is_removable: bool,
    area_tolerance: f64,
    min_size: usize,
}

impl VwEdge {
    fn new(
        coords: CoordinateSequence,
        is_free_ring: bool,
        is_removable: bool,
        area_tolerance: f64,
    ) -> Self {
        let envelope = seq_envelope(&coords);
        let vrtree = VertexSequencePackedRtree::new(&coords);
        let is_closed = coords.is_ring();
        let linked = LinkedLine::new(coords);
        let min_size = if is_closed { 3 } else { 2 };
        Self {
            linked,
            vrtree,
            envelope,
            is_free_ring,
            is_closed,
            is_removable,
            area_tolerance,
            min_size,
        }
    }

    /// Returns the number of distinct vertices in the linked line.
    #[inline]
    fn num_distinct_vertices(&self) -> usize {
        let raw_len = self.linked.coordinates_ro().len();
        if self.is_closed {
            raw_len.saturating_sub(1)
        } else {
            raw_len
        }
    }

    /// Returns `true` if vertex `i` is eligible for removal (respecting fixed endpoints
    /// on open edges and pinned closed loops).
    #[inline]
    fn is_removable_vertex(&self, i: usize) -> bool {
        if !self.is_removable || !self.linked.has_coordinate(i) {
            return false;
        }
        if self.is_free_ring {
            return true;
        }
        if self.is_closed {
            // Pinned closed loop anchored at vertex 0 (a coverage node): keep vertex 0 fixed.
            return i != 0;
        }
        self.linked.is_corner(i)
    }

    #[inline]
    fn into_coordinates(self) -> CoordinateSequence {
        self.linked.coordinates()
    }
}

#[derive(Debug, Clone, Copy)]
struct VwCorner {
    index: usize,
    prev: usize,
    next: usize,
    area: f64,
}

impl VwCorner {
    #[inline]
    const fn new(index: usize, prev: usize, next: usize, area: f64) -> Self {
        Self {
            index,
            prev,
            next,
            area,
        }
    }
}

impl PartialEq for VwCorner {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for VwCorner {}

impl PartialOrd for VwCorner {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for VwCorner {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        self.area
            .total_cmp(&other.area)
            .then_with(|| self.index.cmp(&other.index))
    }
}

fn simplify_single_edge(
    e_idx: usize,
    edges: &mut [VwEdge],
    edge_tree: &TemplateSTRtree<usize>,
    corner_area: CornerArea,
    li: &mut LineIntersector,
    vert_hits: &mut Vec<usize>,
) {
    let area_tol = edges[e_idx].area_tolerance;
    let min_size = edges[e_idx].min_size;
    let n_verts = edges[e_idx].num_distinct_vertices();

    // Populate priority queue with all initial removable corners.
    let mut heap: BinaryHeap<Reverse<VwCorner>> = BinaryHeap::with_capacity(n_verts);
    for i in 0..n_verts {
        if !edges[e_idx].is_removable_vertex(i) {
            continue;
        }
        let prev = edges[e_idx].linked.prev(i);
        let next = edges[e_idx].linked.next(i);
        if prev == NO_COORD_INDEX || next == NO_COORD_INDEX {
            continue;
        }
        let pp = edges[e_idx].linked.coordinate_xy(prev);
        let p = edges[e_idx].linked.coordinate_xy(i);
        let pn = edges[e_idx].linked.coordinate_xy(next);
        let area = corner_area.area(&pp, &p, &pn);
        if area <= area_tol {
            heap.push(Reverse(VwCorner::new(i, prev, next, area)));
        }
    }

    while let Some(Reverse(corner)) = heap.pop() {
        if edges[e_idx].linked.size() <= min_size {
            break;
        }
        if corner.area > area_tol {
            break;
        }

        // Skip stale corners whose vertex or neighbors have already been removed.
        let edge = &edges[e_idx];
        if !edge.linked.has_coordinate(corner.index)
            || edge.linked.prev(corner.index) != corner.prev
            || edge.linked.next(corner.index) != corner.next
        {
            continue;
        }

        if !is_corner_removable(e_idx, corner, edges, edge_tree, li, vert_hits) {
            continue;
        }

        // Remove vertex and enqueue updated corners for its two neighbors.
        edges[e_idx].linked.remove(corner.index);

        for nb in [corner.prev, corner.next] {
            let edge = &edges[e_idx];
            if !edge.is_removable_vertex(nb) {
                continue;
            }
            let prev = edge.linked.prev(nb);
            let next = edge.linked.next(nb);
            if prev == NO_COORD_INDEX || next == NO_COORD_INDEX || prev == next {
                continue;
            }
            let pp = edge.linked.coordinate_xy(prev);
            let p = edge.linked.coordinate_xy(nb);
            let pn = edge.linked.coordinate_xy(next);
            let area = corner_area.area(&pp, &p, &pn);
            if area <= area_tol {
                heap.push(Reverse(VwCorner::new(nb, prev, next, area)));
            }
        }
    }
}

/// Checks whether removing `corner` (replacing `pp -> p -> pn` with `pp -> pn`)
/// preserves coverage topology against all nearby edges (including self).
fn is_corner_removable(
    e_idx: usize,
    corner: VwCorner,
    edges: &[VwEdge],
    edge_tree: &TemplateSTRtree<usize>,
    li: &mut LineIntersector,
    vert_hits: &mut Vec<usize>,
) -> bool {
    let edge = &edges[e_idx];
    let pp = edge.linked.coordinate_xy(corner.prev);
    let p = edge.linked.coordinate_xy(corner.index);
    let pn = edge.linked.coordinate_xy(corner.next);

    // Prevent collapsing an edge to a zero-length segment (e.g. a 2-segment loop).
    if pp == pn {
        return false;
    }

    // If removing this vertex leaves a closed ring with only 3 distinct vertices,
    // ensure the remaining triangle is non-degenerate (non-collinear).
    if edge.is_closed && edge.linked.size() == 4 {
        let third = edge.linked.next(corner.next);
        if third != NO_COORD_INDEX && edge.linked.has_coordinate(third) {
            let pt_third = edge.linked.coordinate_xy(third);
            if Orientation::index(&pp, &pn, &pt_third) == Orientation::COLLINEAR {
                return false;
            }
        }
    }

    let mut tri_env = Envelope::from_coords(&pp, &pn);
    tri_env.expand_to_include_coord(&p);

    let candidates = edge_tree.query_built_to_vec(&tri_env);
    for &&cand_idx in &candidates {
        let cand = &edges[cand_idx];
        vert_hits.clear();
        cand.vrtree.query(&tri_env, vert_hits);

        for &v in vert_hits.iter() {
            if !cand.linked.has_coordinate(v) {
                continue;
            }
            if cand_idx == e_idx && (v == corner.prev || v == corner.index || v == corner.next) {
                continue;
            }

            let q = cand.linked.coordinate_xy(v);
            if q != pp && q != pn {
                if point_in_or_on_triangle(&pp, &p, &pn, &q) {
                    return false;
                }
            } else {
                // `q` is a shared node (`pp` or `pn`): ensure no active incident segment
                // of `cand` overlaps `(pp, pn)` or enters the triangle interior.
                let v_prev = cand.linked.prev(v);
                if v_prev != NO_COORD_INDEX && cand.linked.has_coordinate(v_prev) {
                    let s_other = cand.linked.coordinate_xy(v_prev);
                    if segment_blocks_removal(pp, p, pn, q, s_other, li) {
                        return false;
                    }
                }
                let v_next = cand.linked.next(v);
                if v_next != NO_COORD_INDEX && cand.linked.has_coordinate(v_next) {
                    let s_other = cand.linked.coordinate_xy(v_next);
                    if segment_blocks_removal(pp, p, pn, q, s_other, li) {
                        return false;
                    }
                }
            }
        }
    }

    true
}

/// Tests whether an active segment `(q, s_other)` incident to `pp` or `pn`
/// would coincide with `(pp, pn)`, overlap it collinearly, or pass through
/// the removal triangle `(pp, p, pn)`.
fn segment_blocks_removal(
    pp: CoordinateXY,
    p: CoordinateXY,
    pn: CoordinateXY,
    q: CoordinateXY,
    s_other: CoordinateXY,
    li: &mut LineIntersector,
) -> bool {
    let other_end = if q == pp { pn } else { pp };
    // Exact duplicate segment (e.g. collapsing a 2-edge lens onto an existing straight edge).
    if s_other == other_end {
        return true;
    }
    // Check collinear overlap with new segment `(pp, pn)`.
    li.compute_intersection(&pp, &pn, &q, &s_other);
    if li.get_intersection_num() >= 2 || li.is_interior_intersection() {
        return true;
    }
    // Check if `(q, s_other)` crosses the opposite side of triangle `(pp, p, pn)`.
    let opp_a = p;
    let opp_b = other_end;
    li.compute_intersection(&opp_a, &opp_b, &q, &s_other);
    li.has_intersection() && (li.is_proper() || li.is_interior_intersection())
}

/// Returns `true` if `q` lies inside or on the boundary of closed triangle `(a, b, c)`
/// (including degenerate collinear triangles).
#[inline]
fn point_in_or_on_triangle(
    a: &CoordinateXY,
    b: &CoordinateXY,
    c: &CoordinateXY,
    q: &CoordinateXY,
) -> bool {
    let o_tri = Orientation::index(a, b, c);
    if o_tri == Orientation::COLLINEAR {
        return point_on_segment(a, b, q) || point_on_segment(b, c, q) || point_on_segment(a, c, q);
    }

    let o1 = Orientation::index(a, b, q);
    let o2 = Orientation::index(b, c, q);
    let o3 = Orientation::index(c, a, q);

    if o_tri == Orientation::COUNTERCLOCKWISE {
        o1 != Orientation::CLOCKWISE && o2 != Orientation::CLOCKWISE && o3 != Orientation::CLOCKWISE
    } else {
        o1 != Orientation::COUNTERCLOCKWISE
            && o2 != Orientation::COUNTERCLOCKWISE
            && o3 != Orientation::COUNTERCLOCKWISE
    }
}

#[inline]
fn point_on_segment(a: &CoordinateXY, b: &CoordinateXY, q: &CoordinateXY) -> bool {
    Envelope::from_coords(a, b).contains_coord(q)
        && Orientation::index(a, b, q) == Orientation::COLLINEAR
}
