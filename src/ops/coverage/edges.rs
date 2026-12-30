//! Coverage edge extraction (`geos::coverage::CoverageEdges`,
//! `geos::coverage::CoverageEdge`, `geos::coverage::CoverageRingEdges`)
//! matching GEOS 3.15.1.

use std::collections::{HashMap, HashSet};

use crate::core::{CoordinateSequence, CoordinateXY, GeosError, GeosResult};
use crate::geom::{
    Geometry, GeometryFactory, LineString, LinearRing, Polygon, RepeatedPointRemover,
};

/// Edge selection filter for coverage edge extraction matching GEOS 3.15.1
/// (`GEOSCoverageEdges` `edgetype` parameter).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(i32)]
pub enum CoverageEdgeType {
    /// All unique edges of the coverage (`0`).
    All = 0,
    /// Exterior (non-shared) boundary edges of the coverage (`1`).
    Exterior = 1,
    /// Interior (shared) edges between adjacent polygons (`2`).
    Interior = 2,
}

impl CoverageEdgeType {
    /// Converts a C-API integer edge type (`0 = All`, `1 = Exterior`, `2 = Interior`).
    pub fn from_i32(value: i32) -> GeosResult<Self> {
        match value {
            0 => Ok(Self::All),
            1 => Ok(Self::Exterior),
            2 => Ok(Self::Interior),
            _ => Err(GeosError::illegal_argument(format!(
                "Invalid coverage edge type: {value}"
            ))),
        }
    }

    /// Returns the C-API integer code (`0`, `1`, or `2`).
    #[inline]
    pub const fn as_i32(self) -> i32 {
        self as i32
    }
}

/// Canonical bitwise-exact 2D coordinate key normalizing `-0.0` to `+0.0`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) struct CoordKey {
    x_bits: u64,
    y_bits: u64,
}

impl CoordKey {
    #[inline]
    pub(crate) fn from_xy(c: CoordinateXY) -> Self {
        let x = if c.x == 0.0 { 0.0 } else { c.x };
        let y = if c.y == 0.0 { 0.0 } else { c.y };
        Self {
            x_bits: x.to_bits(),
            y_bits: y.to_bits(),
        }
    }
}

/// Computes the 2D bounding envelope of a [`CoordinateSequence`].
pub(crate) fn seq_envelope(seq: &CoordinateSequence) -> crate::core::Envelope {
    let mut env = crate::core::Envelope::new();
    for i in 0..seq.len() {
        env.expand_to_include_coord(&seq.get_xy(i));
    }
    env
}

/// Canonical undirected 2-point segment key normalizing endpoint order and `-0.0`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) struct UndirectedSegKey {
    a: CoordKey,
    b: CoordKey,
}

impl UndirectedSegKey {
    #[inline]
    pub(crate) fn new(p0: CoordinateXY, p1: CoordinateXY) -> Self {
        let k0 = CoordKey::from_xy(p0);
        let k1 = CoordKey::from_xy(p1);
        if k0 <= k1 {
            Self { a: k0, b: k1 }
        } else {
            Self { a: k1, b: k0 }
        }
    }
}

/// Directed canonical lookup key for matching identical [`CoverageEdge`] chains.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct EdgeLookupKey {
    p0: CoordKey,
    p1: CoordKey,
    closed: bool,
}

/// A unique topological edge extracted from a polygonal coverage
/// (`geos::coverage::CoverageEdge`).
///
/// An edge is a maximal chain of segments between coverage nodes (vertices of
/// degree != 2 or shared/unshared boundary transitions), or a complete free ring
/// when no vertices of the ring are nodes.
#[derive(Debug, Clone)]
pub struct CoverageEdge {
    pts: CoordinateSequence,
    ring_count: usize,
    is_free_ring: bool,
    adjacent_indices: [Option<usize>; 2],
}

impl CoverageEdge {
    /// Creates a new [`CoverageEdge`].
    #[inline]
    pub(crate) fn new(pts: CoordinateSequence, is_free_ring: bool) -> Self {
        Self {
            pts,
            ring_count: 0,
            is_free_ring,
            adjacent_indices: [None, None],
        }
    }

    /// Returns the coordinate sequence of this edge.
    #[inline]
    pub fn coordinates(&self) -> &CoordinateSequence {
        &self.pts
    }

    /// Replaces the coordinate sequence of this edge (used by [`super::CoverageSimplifier`]).
    #[inline]
    pub fn set_coordinates(&mut self, pts: CoordinateSequence) {
        self.pts = pts;
    }

    /// Returns the number of polygon rings referencing this edge.
    #[inline]
    pub const fn ring_count(&self) -> usize {
        self.ring_count
    }

    /// Returns `true` if this edge is a complete closed ring with no split nodes.
    #[inline]
    pub const fn is_free_ring(&self) -> bool {
        self.is_free_ring
    }

    /// Returns `true` if this edge is an exterior (non-shared) boundary edge (`ring_count == 1`).
    #[inline]
    pub const fn is_exterior(&self) -> bool {
        self.ring_count == 1
    }

    /// Returns `true` if this edge is an interior (shared) edge (`ring_count >= 2`).
    #[inline]
    pub const fn is_interior(&self) -> bool {
        self.ring_count >= 2
    }

    /// Returns up to two input coverage element indices adjacent to this edge.
    #[inline]
    pub const fn adjacent_indices(&self) -> [Option<usize>; 2] {
        self.adjacent_indices
    }

    /// Records a ring usage and its owning coverage element index.
    pub(crate) fn inc_ring_count(&mut self, elem_index: usize) {
        self.ring_count += 1;
        if self.adjacent_indices[0].is_none() {
            self.adjacent_indices[0] = Some(elem_index);
        } else if self.adjacent_indices[1].is_none() {
            self.adjacent_indices[1] = Some(elem_index);
        }
    }

    /// Converts this edge into a [`LineString`].
    pub fn to_line_string(&self, gf: &GeometryFactory) -> GeosResult<LineString> {
        gf.create_line_string(self.pts.clone())
    }
}

/// Directed reference from a polygon ring to a shared [`CoverageEdge`].
#[derive(Debug, Clone, Copy)]
pub(crate) struct EdgeRef {
    pub(crate) edge_id: usize,
    pub(crate) forward: bool,
}

#[derive(Debug, Clone)]
enum RingEdgePlan {
    Raw(LinearRing),
    Edges {
        refs: Vec<EdgeRef>,
        has_z: bool,
        has_m: bool,
    },
}

#[derive(Debug, Clone)]
struct PolyEdgePlan {
    shell: RingEdgePlan,
    holes: Vec<RingEdgePlan>,
    srid: i32,
}

#[derive(Debug, Clone)]
enum GeomEdgePlan {
    PassThrough(Geometry),
    Polygon(PolyEdgePlan),
    MultiPolygon { polys: Vec<PolyEdgePlan>, srid: i32 },
}

/// Topological edge decomposition of a polygonal coverage
/// (`geos::coverage::CoverageRingEdges`).
///
/// Decomposes every polygon shell and hole in the coverage into shared,
/// deduplicated [`CoverageEdge`] instances split at coverage nodes, while
/// retaining the exact reconstruction plan to rebuild every input polygon after
/// edge edits (such as coverage simplification).
#[derive(Debug, Clone)]
pub struct CoverageRingEdges {
    edges: Vec<CoverageEdge>,
    plans: Vec<GeomEdgePlan>,
}

impl CoverageRingEdges {
    /// Builds a [`CoverageRingEdges`] decomposition from a slice of coverage geometries.
    pub fn build(coverage: &[&Geometry]) -> Self {
        let mut seg_counts: HashMap<UndirectedSegKey, usize> = HashMap::new();
        let mut vertex_neighbors: HashMap<CoordKey, Vec<CoordKey>> = HashMap::new();
        let mut vertex_visits: HashMap<CoordKey, usize> = HashMap::new();

        // Pass 1: clean rings and collect segment counts, vertex degrees, and ring visits.
        let mut cleaned_geoms: Vec<CleanedGeom> = Vec::with_capacity(coverage.len());
        for &geom in coverage {
            let cleaned = extract_cleaned_geom(geom);
            collect_ring_topology(
                &cleaned,
                &mut seg_counts,
                &mut vertex_neighbors,
                &mut vertex_visits,
            );
            cleaned_geoms.push(cleaned);
        }

        // Pass 2: determine split nodes (degree != 2, >2 ring visits, or mixed shared/unshared).
        let mut nodes: HashSet<CoordKey> = HashSet::new();
        for (&v, neighbors) in &vertex_neighbors {
            if neighbors.len() != 2 || vertex_visits.get(&v).copied().unwrap_or(0) > 2 {
                nodes.insert(v);
                continue;
            }
            let mut has_exterior = false;
            let mut has_interior = false;
            for &nb in neighbors {
                let seg_key = if v <= nb {
                    UndirectedSegKey { a: v, b: nb }
                } else {
                    UndirectedSegKey { a: nb, b: v }
                };
                match seg_counts.get(&seg_key).copied().unwrap_or(0) {
                    1 => has_exterior = true,
                    c if c >= 2 => has_interior = true,
                    _ => {}
                }
            }
            if has_exterior && has_interior {
                nodes.insert(v);
            }
        }

        // Pass 3: split rings at nodes into unique CoverageEdges in deterministic input order.
        let mut edges: Vec<CoverageEdge> = Vec::new();
        let mut edge_buckets: HashMap<EdgeLookupKey, Vec<usize>> = HashMap::new();
        let mut plans: Vec<GeomEdgePlan> = Vec::with_capacity(cleaned_geoms.len());

        for (elem_idx, cleaned) in cleaned_geoms.into_iter().enumerate() {
            let plan = match cleaned {
                CleanedGeom::PassThrough(g) => GeomEdgePlan::PassThrough(g),
                CleanedGeom::Polygon(p) => GeomEdgePlan::Polygon(build_poly_plan(
                    p,
                    elem_idx,
                    &nodes,
                    &mut edges,
                    &mut edge_buckets,
                )),
                CleanedGeom::MultiPolygon { polys, srid } => {
                    let poly_plans = polys
                        .into_iter()
                        .map(|p| {
                            build_poly_plan(p, elem_idx, &nodes, &mut edges, &mut edge_buckets)
                        })
                        .collect();
                    GeomEdgePlan::MultiPolygon {
                        polys: poly_plans,
                        srid,
                    }
                }
            };
            plans.push(plan);
        }

        Self { edges, plans }
    }

    /// Returns all unique edges in deterministic extraction order.
    #[inline]
    pub fn edges(&self) -> &[CoverageEdge] {
        &self.edges
    }

    /// Returns mutable access to all unique edges.
    #[inline]
    pub fn edges_mut(&mut self) -> &mut [CoverageEdge] {
        &mut self.edges
    }

    /// Returns indices of edges matching `edge_type` in deterministic order.
    pub fn select_edge_indices(&self, edge_type: CoverageEdgeType) -> Vec<usize> {
        self.edges
            .iter()
            .enumerate()
            .filter_map(|(idx, e)| {
                let keep = match edge_type {
                    CoverageEdgeType::All => true,
                    CoverageEdgeType::Exterior => e.is_exterior(),
                    CoverageEdgeType::Interior => e.is_interior(),
                };
                keep.then_some(idx)
            })
            .collect()
    }

    /// Reconstructs all coverage geometries from the current (possibly modified) edges.
    pub fn build_geometries(&self, gf: &GeometryFactory) -> GeosResult<Vec<Geometry>> {
        let mut out = Vec::with_capacity(self.plans.len());
        for plan in &self.plans {
            match plan {
                GeomEdgePlan::PassThrough(g) => out.push(g.clone()),
                GeomEdgePlan::Polygon(p) => {
                    let mut poly_geom: Geometry = self.rebuild_polygon(p, gf)?.into();
                    poly_geom.set_srid(p.srid);
                    out.push(poly_geom);
                }
                GeomEdgePlan::MultiPolygon { polys, srid } => {
                    let mut built_polys = Vec::with_capacity(polys.len());
                    for p in polys {
                        built_polys.push(self.rebuild_polygon(p, gf)?);
                    }
                    let mut mp: Geometry = gf.create_multi_polygon(built_polys).into();
                    mp.set_srid(*srid);
                    out.push(mp);
                }
            }
        }
        Ok(out)
    }

    fn rebuild_polygon(&self, plan: &PolyEdgePlan, gf: &GeometryFactory) -> GeosResult<Polygon> {
        let shell = self.rebuild_ring(&plan.shell, gf)?;
        let mut holes = Vec::with_capacity(plan.holes.len());
        for h in &plan.holes {
            holes.push(self.rebuild_ring(h, gf)?);
        }
        let mut poly = gf.create_polygon(shell, holes)?;
        poly.set_srid(plan.srid);
        Ok(poly)
    }

    fn rebuild_ring(&self, plan: &RingEdgePlan, gf: &GeometryFactory) -> GeosResult<LinearRing> {
        match plan {
            RingEdgePlan::Raw(ring) => Ok(ring.clone()),
            RingEdgePlan::Edges { refs, has_z, has_m } => {
                let mut seq = CoordinateSequence::with_zm(0, *has_z, *has_m);
                for (i, er) in refs.iter().enumerate() {
                    let edge_pts = self.edges[er.edge_id].coordinates();
                    let n = edge_pts.len();
                    if n == 0 {
                        continue;
                    }
                    let skip_first = i > 0;
                    if er.forward {
                        let start = usize::from(skip_first);
                        for k in start..n {
                            push_coord(&mut seq, edge_pts, k, *has_z, *has_m);
                        }
                    } else {
                        let end = if skip_first { n - 1 } else { n };
                        for k in (0..end).rev() {
                            push_coord(&mut seq, edge_pts, k, *has_z, *has_m);
                        }
                    }
                }
                if !seq.is_empty() && seq.get_xy(0) != seq.get_xy(seq.len() - 1) {
                    let first = seq.get_xyzm(0);
                    seq.push(first);
                }
                gf.create_linear_ring(seq)
            }
        }
    }
}

/// Extracts unique edges of a polygonal coverage (`geos::coverage::CoverageEdges`).
///
/// Mirrors GEOS 3.15.1 `CoverageEdges::GetEdges` and `GEOSCoverageEdges_r`:
/// - `CoverageEdgeType::All` (`0`): all unique edges
/// - `CoverageEdgeType::Exterior` (`1`): non-shared exterior boundary edges
/// - `CoverageEdgeType::Interior` (`2`): shared interior edges
#[derive(Debug, Clone, Copy, Default)]
pub struct CoverageEdges;

impl CoverageEdges {
    /// Extracts unique edges from `coverage` (`GeometryCollection`, `MultiPolygon`, or `Polygon`)
    /// matching `edge_type`, returning a `MultiLineString` with the input SRID.
    pub fn get_edges(coverage: &Geometry, edge_type: CoverageEdgeType) -> GeosResult<Geometry> {
        Self::get_edges_internal(coverage, edge_type)
    }

    /// C-API convenience wrapper accepting `edge_type` as `i32` (`0`, `1`, or `2`).
    pub fn get_edges_i32(coverage: &Geometry, edge_type: i32) -> GeosResult<Geometry> {
        let kind = CoverageEdgeType::from_i32(edge_type)?;
        Self::get_edges(coverage, kind)
    }

    /// Extracts unique edges from a slice of coverage element geometries.
    pub fn get_edges_slice(
        coverage: &[&Geometry],
        edge_type: CoverageEdgeType,
        gf: &GeometryFactory,
    ) -> GeosResult<Geometry> {
        for &g in coverage {
            if !g.is_empty() && !is_polygonal_geom(g) {
                return Err(GeosError::illegal_argument(
                    "Coverage must contain only polygonal geometries",
                ));
            }
        }
        let ring_edges = CoverageRingEdges::build(coverage);
        let selected = ring_edges.select_edge_indices(edge_type);
        let mut lines = Vec::with_capacity(selected.len());
        for idx in selected {
            lines.push(ring_edges.edges()[idx].to_line_string(gf)?);
        }
        Ok(gf.create_multi_line_string(lines).into())
    }
}

// ============================================================================
// Internal helpers
// ============================================================================

/// Returns `true` if `g` is a `Polygon` or `MultiPolygon`.
#[inline]
pub(crate) fn is_polygonal_geom(g: &Geometry) -> bool {
    matches!(g, Geometry::Polygon(_) | Geometry::MultiPolygon(_))
}

/// Extracts owned or borrowed element list for coverage operations where input
/// may be a `GeometryCollection`, `MultiPolygon`, or `Polygon`.
pub(crate) enum CoverageElements<'a> {
    Borrowed(Vec<&'a Geometry>),
    Owned(Vec<Geometry>),
}

impl<'a> CoverageElements<'a> {
    /// Extracts coverage elements matching GEOS C-API collection acceptance
    /// (`GeometryCollection`, `MultiPolygon`, `MultiLineString`, `MultiPoint` are
    /// collections in C++ GEOS).
    pub(crate) fn from_collection(input: &'a Geometry) -> GeosResult<Self> {
        match input {
            Geometry::GeometryCollection(gc) => {
                Ok(Self::Borrowed(gc.geometries().iter().collect()))
            }
            Geometry::MultiPolygon(mp) => Ok(Self::Owned(
                mp.geometries()
                    .iter()
                    .cloned()
                    .map(Geometry::from)
                    .collect(),
            )),
            Geometry::MultiLineString(mls) => Ok(Self::Owned(
                mls.geometries()
                    .iter()
                    .cloned()
                    .map(Geometry::from)
                    .collect(),
            )),
            Geometry::MultiPoint(mp) => Ok(Self::Owned(
                mp.geometries()
                    .iter()
                    .cloned()
                    .map(Geometry::from)
                    .collect(),
            )),
            _ => Err(GeosError::illegal_argument("input is not a collection")),
        }
    }

    /// Extracts coverage elements allowing `GeometryCollection`, `MultiPolygon`, or `Polygon`.
    pub(crate) fn from_polygonal_or_collection(input: &'a Geometry) -> GeosResult<Self> {
        match input {
            Geometry::Polygon(_) => Ok(Self::Borrowed(vec![input])),
            _ => Self::from_collection(input),
        }
    }

    pub(crate) fn as_refs(&self) -> Vec<&Geometry> {
        match self {
            Self::Borrowed(v) => v.clone(),
            Self::Owned(v) => v.iter().collect(),
        }
    }
}

// Re-export cleaner CoverageEdges::get_edges using CoverageElements
impl CoverageEdges {
    /// Internal dispatch supporting `MultiPolygon`, `GeometryCollection`, and `Polygon`.
    pub(crate) fn get_edges_internal(
        coverage: &Geometry,
        edge_type: CoverageEdgeType,
    ) -> GeosResult<Geometry> {
        let elems = CoverageElements::from_polygonal_or_collection(coverage)?;
        let refs = elems.as_refs();
        let gf = coverage.factory();
        let mut result = Self::get_edges_slice(&refs, edge_type, &gf)?;
        result.set_srid(coverage.srid());
        Ok(result)
    }
}

enum CleanedRing {
    Raw(LinearRing),
    Clean {
        seq: CoordinateSequence,
        has_z: bool,
        has_m: bool,
    },
}

struct CleanedPoly {
    shell: CleanedRing,
    holes: Vec<CleanedRing>,
    srid: i32,
}

enum CleanedGeom {
    PassThrough(Geometry),
    Polygon(CleanedPoly),
    MultiPolygon { polys: Vec<CleanedPoly>, srid: i32 },
}

fn clean_ring(ring: &LinearRing) -> CleanedRing {
    let raw = ring.coordinates_ro();
    if raw.len() < 4 {
        return CleanedRing::Raw(ring.clone());
    }
    let cleaned = RepeatedPointRemover::remove_repeated_points_seq(raw, 0.0);
    if cleaned.len() < 4 || cleaned.get_xy(0) != cleaned.get_xy(cleaned.len() - 1) {
        return CleanedRing::Raw(ring.clone());
    }
    CleanedRing::Clean {
        has_z: cleaned.has_z(),
        has_m: cleaned.has_m(),
        seq: cleaned,
    }
}

fn extract_cleaned_poly(poly: &Polygon) -> Option<CleanedPoly> {
    if poly.is_empty() {
        return None;
    }
    let shell = clean_ring(poly.exterior_ring());
    let mut holes = Vec::with_capacity(poly.num_interior_rings());
    for h in 0..poly.num_interior_rings() {
        if let Some(hole) = poly.interior_ring_n(h) {
            holes.push(clean_ring(hole));
        }
    }
    Some(CleanedPoly {
        shell,
        holes,
        srid: poly.srid(),
    })
}

fn extract_cleaned_geom(geom: &Geometry) -> CleanedGeom {
    if geom.is_empty() {
        return CleanedGeom::PassThrough(geom.clone());
    }
    match geom {
        Geometry::Polygon(p) => match extract_cleaned_poly(p) {
            Some(cp) => CleanedGeom::Polygon(cp),
            None => CleanedGeom::PassThrough(geom.clone()),
        },
        Geometry::MultiPolygon(mp) => {
            let mut polys = Vec::with_capacity(mp.num_geometries());
            for p in mp.geometries() {
                if let Some(cp) = extract_cleaned_poly(p) {
                    polys.push(cp);
                }
            }
            if polys.is_empty() {
                CleanedGeom::PassThrough(geom.clone())
            } else {
                CleanedGeom::MultiPolygon {
                    polys,
                    srid: mp.srid(),
                }
            }
        }
        _ => CleanedGeom::PassThrough(geom.clone()),
    }
}

fn collect_ring_topology(
    cleaned: &CleanedGeom,
    seg_counts: &mut HashMap<UndirectedSegKey, usize>,
    vertex_neighbors: &mut HashMap<CoordKey, Vec<CoordKey>>,
    vertex_visits: &mut HashMap<CoordKey, usize>,
) {
    let mut visit_ring = |ring: &CleanedRing| {
        if let CleanedRing::Clean { seq, .. } = ring {
            let n_segs = seq.len() - 1;
            for i in 0..n_segs {
                let p0 = seq.get_xy(i);
                let p1 = seq.get_xy(i + 1);
                let k0 = CoordKey::from_xy(p0);
                let k1 = CoordKey::from_xy(p1);
                if k0 == k1 {
                    continue;
                }
                *vertex_visits.entry(k0).or_insert(0) += 1;
                let seg_key = UndirectedSegKey::new(p0, p1);
                *seg_counts.entry(seg_key).or_insert(0) += 1;

                let nbs0 = vertex_neighbors.entry(k0).or_default();
                if !nbs0.contains(&k1) {
                    nbs0.push(k1);
                }
                let nbs1 = vertex_neighbors.entry(k1).or_default();
                if !nbs1.contains(&k0) {
                    nbs1.push(k0);
                }
            }
        }
    };

    match cleaned {
        CleanedGeom::PassThrough(_) => {}
        CleanedGeom::Polygon(p) => {
            visit_ring(&p.shell);
            for h in &p.holes {
                visit_ring(h);
            }
        }
        CleanedGeom::MultiPolygon { polys, .. } => {
            for p in polys {
                visit_ring(&p.shell);
                for h in &p.holes {
                    visit_ring(h);
                }
            }
        }
    }
}

fn build_poly_plan(
    poly: CleanedPoly,
    elem_idx: usize,
    nodes: &HashSet<CoordKey>,
    edges: &mut Vec<CoverageEdge>,
    edge_buckets: &mut HashMap<EdgeLookupKey, Vec<usize>>,
) -> PolyEdgePlan {
    let shell = build_ring_plan(poly.shell, elem_idx, nodes, edges, edge_buckets);
    let holes = poly
        .holes
        .into_iter()
        .map(|h| build_ring_plan(h, elem_idx, nodes, edges, edge_buckets))
        .collect();
    PolyEdgePlan {
        shell,
        holes,
        srid: poly.srid,
    }
}

fn build_ring_plan(
    ring: CleanedRing,
    elem_idx: usize,
    nodes: &HashSet<CoordKey>,
    edges: &mut Vec<CoverageEdge>,
    edge_buckets: &mut HashMap<EdgeLookupKey, Vec<usize>>,
) -> RingEdgePlan {
    let CleanedRing::Clean { seq, has_z, has_m } = ring else {
        let CleanedRing::Raw(r) = ring else {
            unreachable!();
        };
        return RingEdgePlan::Raw(r);
    };

    let n_verts = seq.len() - 1;
    let first_node = (0..n_verts).find(|&i| nodes.contains(&CoordKey::from_xy(seq.get_xy(i))));

    let Some(start_node) = first_node else {
        // Free ring with no split nodes.
        let edge_ref = register_edge(seq, true, elem_idx, edges, edge_buckets);
        return RingEdgePlan::Edges {
            refs: vec![edge_ref],
            has_z,
            has_m,
        };
    };

    // Walk around ring starting at `start_node`, emitting one edge per node-to-node chain.
    let mut refs = Vec::new();
    let mut curr = start_node;
    let mut steps_done = 0usize;
    while steps_done < n_verts {
        let mut chain = CoordinateSequence::with_zm(0, has_z, has_m);
        push_coord(&mut chain, &seq, curr, has_z, has_m);
        loop {
            curr = (curr + 1) % n_verts;
            steps_done += 1;
            push_coord(&mut chain, &seq, curr, has_z, has_m);
            if nodes.contains(&CoordKey::from_xy(seq.get_xy(curr))) || steps_done == n_verts {
                break;
            }
        }
        let edge_ref = register_edge(chain, false, elem_idx, edges, edge_buckets);
        refs.push(edge_ref);
    }

    RingEdgePlan::Edges { refs, has_z, has_m }
}

fn compute_edge_lookup_key(pts: &CoordinateSequence) -> EdgeLookupKey {
    let n = pts.len();
    debug_assert!(n >= 2);
    let k_start = CoordKey::from_xy(pts.get_xy(0));
    let k_end = CoordKey::from_xy(pts.get_xy(n - 1));
    if k_start != k_end {
        if k_start < k_end {
            EdgeLookupKey {
                p0: k_start,
                p1: CoordKey::from_xy(pts.get_xy(1)),
                closed: false,
            }
        } else {
            EdgeLookupKey {
                p0: k_end,
                p1: CoordKey::from_xy(pts.get_xy(n - 2)),
                closed: false,
            }
        }
    } else {
        // Closed chain (free ring or pinned closed loop): canonicalize from min vertex.
        let m = n - 1;
        let mut min_idx = 0usize;
        let mut min_key = CoordKey::from_xy(pts.get_xy(0));
        for i in 1..m {
            let k = CoordKey::from_xy(pts.get_xy(i));
            if k < min_key {
                min_key = k;
                min_idx = i;
            }
        }
        let prev_key = CoordKey::from_xy(pts.get_xy((min_idx + m - 1) % m));
        let next_key = CoordKey::from_xy(pts.get_xy((min_idx + 1) % m));
        let adj_key = if prev_key <= next_key {
            prev_key
        } else {
            next_key
        };
        EdgeLookupKey {
            p0: min_key,
            p1: adj_key,
            closed: true,
        }
    }
}

/// Checks whether two edge coordinate sequences match identically in 2D,
/// returning `Some(true)` for forward match or `Some(false)` for reverse match.
fn match_edge_direction(
    existing: &CoordinateSequence,
    candidate: &CoordinateSequence,
    is_closed: bool,
) -> Option<bool> {
    let n = existing.len();
    if n != candidate.len() {
        return None;
    }
    if !is_closed {
        let mut fwd = true;
        for i in 0..n {
            if CoordKey::from_xy(existing.get_xy(i)) != CoordKey::from_xy(candidate.get_xy(i)) {
                fwd = false;
                break;
            }
        }
        if fwd {
            return Some(true);
        }
        let mut rev = true;
        for i in 0..n {
            if CoordKey::from_xy(existing.get_xy(i))
                != CoordKey::from_xy(candidate.get_xy(n - 1 - i))
            {
                rev = false;
                break;
            }
        }
        if rev {
            return Some(false);
        }
        return None;
    }

    // Closed ring / loop: match up to cyclic rotation and reversal.
    let m = n - 1;
    if m == 0 {
        return Some(true);
    }
    let first = CoordKey::from_xy(existing.get_xy(0));
    for offset in 0..m {
        if CoordKey::from_xy(candidate.get_xy(offset)) != first {
            continue;
        }
        // Check forward
        let mut fwd = true;
        for i in 1..m {
            if CoordKey::from_xy(existing.get_xy(i))
                != CoordKey::from_xy(candidate.get_xy((offset + i) % m))
            {
                fwd = false;
                break;
            }
        }
        if fwd {
            return Some(true);
        }
        // Check backward
        let mut rev = true;
        for i in 1..m {
            let j = (offset + m - i) % m;
            if CoordKey::from_xy(existing.get_xy(i)) != CoordKey::from_xy(candidate.get_xy(j)) {
                rev = false;
                break;
            }
        }
        if rev {
            return Some(false);
        }
    }
    None
}

fn register_edge(
    pts: CoordinateSequence,
    is_free_ring: bool,
    elem_idx: usize,
    edges: &mut Vec<CoverageEdge>,
    edge_buckets: &mut HashMap<EdgeLookupKey, Vec<usize>>,
) -> EdgeRef {
    let key = compute_edge_lookup_key(&pts);
    if let Some(bucket) = edge_buckets.get(&key) {
        for &edge_id in bucket {
            if let Some(forward) =
                match_edge_direction(edges[edge_id].coordinates(), &pts, key.closed)
            {
                edges[edge_id].inc_ring_count(elem_idx);
                return EdgeRef { edge_id, forward };
            }
        }
    }

    let edge_id = edges.len();
    let mut edge = CoverageEdge::new(pts, is_free_ring);
    edge.inc_ring_count(elem_idx);
    edges.push(edge);
    edge_buckets.entry(key).or_default().push(edge_id);
    EdgeRef {
        edge_id,
        forward: true,
    }
}

#[inline]
fn push_coord(
    dst: &mut CoordinateSequence,
    src: &CoordinateSequence,
    idx: usize,
    has_z: bool,
    has_m: bool,
) {
    match (has_z, has_m) {
        (false, false) => dst.push(src.get_xy(idx)),
        (true, false) => dst.push(src.get_xyz(idx)),
        (false, true) => dst.push(src.get_xym(idx)),
        (true, true) => dst.push(src.get_xyzm(idx)),
    }
}
