//! Voronoi diagram builder (`geos::triangulate::VoronoiDiagramBuilder`) matching GEOS 3.15.1
//! (`include/geos/triangulate/VoronoiDiagramBuilder.h` and
//! `src/triangulate/VoronoiDiagramBuilder.cpp`).

use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};

use crate::algorithm::Area;
use crate::core::{
    Coord, CoordKey2D, CoordinateLessThan, CoordinateSequence, CoordinateXY, Envelope, GeosError,
    GeosResult, DD,
};
use crate::geom::{Geometry, GeometryCollection, GeometryFactory, MultiLineString};
use crate::noding::{ContextData, MCIndexNoder, NodedSegmentString, Noder, SegmentString};

use crate::triangulate::delaunay::DelaunayTriangulationBuilder;
use crate::triangulate::incremental::IncrementalDelaunayTriangulator;
use crate::triangulate::quadedge::{QuadEdgeSubdivision, Vertex, VoronoiCell};

/// Creates Voronoi diagrams from collections of point sites
/// (`geos::triangulate::VoronoiDiagramBuilder`).
///
/// The diagram is returned either as a [`GeometryCollection`] of [`crate::geom::Polygon`]
/// cells ([`Self::get_diagram`]) or as a [`MultiLineString`] of deduplicated cell edges
/// ([`Self::get_diagram_edges`]), clipped to the larger of a supplied clip envelope or an
/// envelope expanded around the input sites.
pub struct VoronoiDiagramBuilder {
    site_coords: Option<CoordinateSequence>,
    input_coords: Option<Vec<CoordinateXY>>,
    tolerance: f64,
    subdiv: Option<QuadEdgeSubdivision>,
    clip_env: Option<Envelope>,
    diagram_env: Envelope,
    is_ordered: bool,
}

impl Default for VoronoiDiagramBuilder {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl VoronoiDiagramBuilder {
    /// Creates a new [`VoronoiDiagramBuilder`] with default settings (`tolerance = 0.0`,
    /// `is_ordered = false`, no custom clip envelope).
    #[inline]
    pub const fn new() -> Self {
        Self {
            site_coords: None,
            input_coords: None,
            tolerance: 0.0,
            subdiv: None,
            clip_env: None,
            diagram_env: Envelope::NULL,
            is_ordered: false,
        }
    }

    /// Sets the sites (points or vertices) to diagram from all vertices of `geom`
    /// (`VoronoiDiagramBuilder::setSites(const Geometry&)`).
    pub fn set_sites(&mut self, geom: &Geometry) {
        let raw = geom.coordinates();
        self.site_coords = Some(DelaunayTriangulationBuilder::unique(&raw));
        self.input_coords = Some(raw.to_vec_xy());
        self.subdiv = None;
    }

    /// Sets the sites to diagram from `coords`
    /// (`VoronoiDiagramBuilder::setSites(const CoordinateSequence&)`).
    pub fn set_sites_coords(&mut self, coords: &CoordinateSequence) {
        self.site_coords = Some(DelaunayTriangulationBuilder::unique(coords));
        self.input_coords = Some(coords.to_vec_xy());
        self.subdiv = None;
    }

    /// Sets whether generated Voronoi cells must preserve the order of input coordinates
    /// (`VoronoiDiagramBuilder::setOrdered`).
    ///
    /// When `true`, duplicate input points or points collapsed by snapping tolerance cause
    /// [`Self::get_diagram`] to return an error.
    #[inline]
    pub fn set_ordered(&mut self, is_ordered: bool) {
        self.is_ordered = is_ordered;
    }

    /// Returns whether input-order preservation is enabled.
    #[inline]
    pub const fn is_ordered(&self) -> bool {
        self.is_ordered
    }

    /// Sets the envelope to clip the diagram to (`VoronoiDiagramBuilder::setClipEnvelope`).
    ///
    /// The diagram is clipped to the union of this envelope (if `Some` and non-null)
    /// and the expanded site envelope. Pass `None` to clear any custom clip envelope.
    #[inline]
    pub fn set_clip_envelope(&mut self, clip_env: Option<Envelope>) {
        self.clip_env = clip_env.filter(|e| !e.is_null());
        self.subdiv = None;
    }

    /// Returns the configured custom clip envelope, if any.
    #[inline]
    pub const fn clip_envelope(&self) -> Option<&Envelope> {
        self.clip_env.as_ref()
    }

    /// Sets the snapping tolerance used during triangulation
    /// (`VoronoiDiagramBuilder::setTolerance`).
    #[inline]
    pub fn set_tolerance(&mut self, tolerance: f64) {
        self.tolerance = tolerance;
        self.subdiv = None;
    }

    /// Returns the configured snapping tolerance.
    #[inline]
    pub const fn tolerance(&self) -> f64 {
        self.tolerance
    }

    /// Returns the effective clipping envelope computed for the diagram.
    #[inline]
    pub const fn diagram_envelope(&self) -> &Envelope {
        &self.diagram_env
    }

    fn create(&mut self) -> GeosResult<()> {
        if self.subdiv.is_some() {
            return Ok(());
        }
        let Some(site_coords) = &self.site_coords else {
            return Ok(());
        };
        if site_coords.is_empty() {
            return Ok(());
        }

        for c in site_coords.iter_xy() {
            if !c.x.is_finite() || !c.y.is_finite() {
                return Err(GeosError::illegal_argument(
                    "Cannot build Voronoi diagram from non-finite coordinates.",
                ));
            }
        }

        let mut diagram_env = DelaunayTriangulationBuilder::envelope(site_coords);
        // Add buffer around the site envelope matching GEOS 3.15.1
        let expand_by = diagram_env.width().max(diagram_env.height());
        diagram_env.expand_by_distance(expand_by);
        if let Some(clip_env) = &self.clip_env {
            if !clip_env.is_finite() {
                return Err(GeosError::illegal_argument(
                    "Clip envelope must have finite bounds.",
                ));
            }
            diagram_env.expand_to_include_envelope(clip_env);
        }
        self.diagram_env = diagram_env;

        let mut vertices = DelaunayTriangulationBuilder::to_vertices(site_coords);
        // Best performance from locator when inserting nearby points consecutively
        vertices.sort_by(Vertex::cmp_2d);

        let mut subdiv = QuadEdgeSubdivision::new(&self.diagram_env, self.tolerance)?;
        let mut triangulator = IncrementalDelaunayTriangulator::new(&mut subdiv);
        // Avoid creating very narrow triangles along the triangulation boundary,
        // which can cause malformed Voronoi cells.
        triangulator.force_convex(false);
        triangulator.insert_sites(&vertices)?;

        self.subdiv = Some(subdiv);
        Ok(())
    }

    /// Computes and transfers ownership of the underlying [`QuadEdgeSubdivision`]
    /// (`VoronoiDiagramBuilder::getSubdivision`).
    pub fn take_subdivision(&mut self) -> GeosResult<Option<QuadEdgeSubdivision>> {
        self.create()?;
        Ok(self.subdiv.take())
    }

    /// Computes and returns a shared reference to the underlying [`QuadEdgeSubdivision`].
    pub fn get_subdivision(&mut self) -> GeosResult<Option<&QuadEdgeSubdivision>> {
        self.create()?;
        Ok(self.subdiv.as_ref())
    }

    /// Computes and returns a mutable reference to the underlying [`QuadEdgeSubdivision`].
    pub fn get_subdivision_mut(&mut self) -> GeosResult<Option<&mut QuadEdgeSubdivision>> {
        self.create()?;
        Ok(self.subdiv.as_mut())
    }

    /// Gets the Voronoi diagram cells as a [`GeometryCollection`] of clipped polygons
    /// (`VoronoiDiagramBuilder::getDiagram`).
    pub fn get_diagram(&mut self, geom_fact: &GeometryFactory) -> GeosResult<GeometryCollection> {
        self.create()?;

        let Some(subdiv) = &mut self.subdiv else {
            return Ok(geom_fact.create_empty_geometry_collection());
        };

        let cells = subdiv.get_voronoi_cell_polygons_with_sites(geom_fact)?;

        let polys: Vec<Geometry> = if self.is_ordered {
            self.reorder_cells_to_input(cells)?
        } else {
            cells.into_iter().map(|c| c.polygon).collect()
        };

        Self::clip_geometry_collection(polys, &self.diagram_env, geom_fact)
    }

    /// Gets the Voronoi diagram edges as a clipped, noded, deduplicated [`MultiLineString`]
    /// (`VoronoiDiagramBuilder::getDiagramEdges`).
    pub fn get_diagram_edges(
        &mut self,
        geom_fact: &GeometryFactory,
    ) -> GeosResult<MultiLineString> {
        self.create()?;

        let Some(subdiv) = &mut self.subdiv else {
            return Ok(geom_fact.create_empty_multi_line_string());
        };

        let raw_edges = subdiv.get_voronoi_diagram_edges(geom_fact)?;
        if raw_edges.is_empty() {
            return Ok(raw_edges);
        }

        clip_and_merge_voronoi_edges(&raw_edges, &self.diagram_env, geom_fact)
    }

    /// Reorders `cells` so they match the order of coordinates supplied to [`Self::set_sites`]
    /// or [`Self::set_sites_coords`] (`VoronoiDiagramBuilder::reorderCellsToInput`).
    pub fn reorder_cells_to_input(&self, cells: Vec<VoronoiCell>) -> GeosResult<Vec<Geometry>> {
        let Some(input_coords) = &self.input_coords else {
            return Ok(cells.into_iter().map(|c| c.polygon).collect());
        };

        let mut cell_map: HashMap<CoordKey2D, Option<Geometry>> =
            HashMap::with_capacity(cells.len());
        for cell in cells {
            cell_map.insert(cell.site.key_2d(), Some(cell.polygon));
        }

        let mut reordered = Vec::with_capacity(input_coords.len());
        for c in input_coords {
            let key = c.key_2d();
            let Some(slot) = cell_map.get_mut(&key) else {
                return Err(GeosError::Generic(format!(
                    "No cell found for input coordinate {c}"
                )));
            };
            let Some(poly) = slot.take() else {
                return Err(GeosError::Generic(format!(
                    "Multiple input coordinates in cell at {c}"
                )));
            };
            reordered.push(poly);
        }

        Ok(reordered)
    }

    /// Clips a list of Voronoi cell geometries against `clip_env` and wraps the non-empty
    /// results in a [`GeometryCollection`] (`VoronoiDiagramBuilder::clipGeometryCollection`).
    pub fn clip_geometry_collection(
        geoms: Vec<Geometry>,
        clip_env: &Envelope,
        geom_fact: &GeometryFactory,
    ) -> GeosResult<GeometryCollection> {
        if geoms.is_empty() {
            return Ok(geom_fact.create_empty_geometry_collection());
        }

        let mut clipped = Vec::with_capacity(geoms.len());
        for g in geoms {
            let env = g.envelope_internal();
            if clip_env.contains(env) {
                clipped.push(g);
            } else if clip_env.intersects(env) {
                if let Some(res) = clip_cell_to_envelope(&g, clip_env, geom_fact)? {
                    if !res.is_empty() {
                        clipped.push(res);
                    }
                }
            }
        }

        Ok(geom_fact.create_geometry_collection(clipped))
    }
}

// ============================================================================
// Exact 106-bit DD Rectangle Clipping for Convex Voronoi Cells & Cell Edges
// ============================================================================

#[inline]
fn clean_zero(v: f64) -> f64 {
    if v == 0.0 {
        0.0
    } else {
        v
    }
}

#[inline]
fn canonical_pair(p0: CoordinateXY, p1: CoordinateXY) -> (CoordinateXY, CoordinateXY) {
    match CoordinateLessThan::total_cmp(&p0, &p1) {
        Ordering::Greater => (p1, p0),
        _ => (p0, p1),
    }
}

/// Computes the exact 106-bit `DD` intersection of the line through `(p0, p1)` with `x = x_limit`.
///
/// Canonicalizes `(p0, p1)` so `p0 -> p1` and `p1 -> p0` yield bit-identical results across
/// adjacent Voronoi cells.
fn intersect_vertical(p0: CoordinateXY, p1: CoordinateXY, x_limit: f64) -> CoordinateXY {
    let (a, b) = canonical_pair(p0, p1);
    let xl_clean = clean_zero(x_limit);
    if a.x == x_limit {
        return CoordinateXY::new(xl_clean, clean_zero(a.y));
    }
    if b.x == x_limit {
        return CoordinateXY::new(xl_clean, clean_zero(b.y));
    }
    let dx = DD::from_f64(b.x) - DD::from_f64(a.x);
    if dx.is_zero() {
        return CoordinateXY::new(xl_clean, clean_zero(a.y));
    }
    let xl = DD::from_f64(x_limit);
    let num =
        (DD::from_f64(b.x) - xl) * DD::from_f64(a.y) + (xl - DD::from_f64(a.x)) * DD::from_f64(b.y);
    let mut y = (num / dx).to_double();
    let (ymin, ymax) = if a.y <= b.y { (a.y, b.y) } else { (b.y, a.y) };
    if (a.x <= x_limit && x_limit <= b.x) || (b.x <= x_limit && x_limit <= a.x) {
        y = y.clamp(ymin, ymax);
    }
    CoordinateXY::new(xl_clean, clean_zero(y))
}

/// Computes the exact 106-bit `DD` intersection of the line through `(p0, p1)` with `y = y_limit`.
///
/// Canonicalizes `(p0, p1)` so `p0 -> p1` and `p1 -> p0` yield bit-identical results across
/// adjacent Voronoi cells.
fn intersect_horizontal(p0: CoordinateXY, p1: CoordinateXY, y_limit: f64) -> CoordinateXY {
    let (a, b) = canonical_pair(p0, p1);
    let yl_clean = clean_zero(y_limit);
    if a.y == y_limit {
        return CoordinateXY::new(clean_zero(a.x), yl_clean);
    }
    if b.y == y_limit {
        return CoordinateXY::new(clean_zero(b.x), yl_clean);
    }
    let dy = DD::from_f64(b.y) - DD::from_f64(a.y);
    if dy.is_zero() {
        return CoordinateXY::new(clean_zero(a.x), yl_clean);
    }
    let yl = DD::from_f64(y_limit);
    let num =
        (DD::from_f64(b.y) - yl) * DD::from_f64(a.x) + (yl - DD::from_f64(a.y)) * DD::from_f64(b.x);
    let mut x = (num / dy).to_double();
    let (xmin, xmax) = if a.x <= b.x { (a.x, b.x) } else { (b.x, a.x) };
    if (a.y <= y_limit && y_limit <= b.y) || (b.y <= y_limit && y_limit <= a.y) {
        x = x.clamp(xmin, xmax);
    }
    CoordinateXY::new(clean_zero(x), yl_clean)
}

#[derive(Clone, Copy)]
struct ClipVertex {
    pt: CoordinateXY,
    /// Original unclipped supporting line for the edge leaving this vertex, or `None`
    /// when the outgoing edge lies along a clip boundary.
    out_line: Option<(CoordinateXY, CoordinateXY)>,
}

fn push_clip_vertex(out: &mut Vec<ClipVertex>, v: ClipVertex) {
    if let Some(last) = out.last_mut() {
        if last.pt.equals_2d(&v.pt) {
            *last = v;
            return;
        }
    }
    out.push(v);
}

fn clip_polygon_half_plane<FIn, FInt>(
    input: &[ClipVertex],
    is_inside: FIn,
    intersect: FInt,
) -> Vec<ClipVertex>
where
    FIn: Fn(CoordinateXY) -> bool,
    FInt: Fn(CoordinateXY, CoordinateXY) -> CoordinateXY,
{
    let n = input.len();
    if n == 0 {
        return Vec::new();
    }
    if n == 1 {
        return if is_inside(input[0].pt) {
            vec![input[0]]
        } else {
            Vec::new()
        };
    }

    let mut out = Vec::with_capacity(n + 2);
    for i in 0..n {
        let s = input[i];
        let e = input[(i + 1) % n];
        let s_in = is_inside(s.pt);
        let e_in = is_inside(e.pt);
        let line = s.out_line.unwrap_or((s.pt, e.pt));

        match (s_in, e_in) {
            (true, true) => {
                push_clip_vertex(&mut out, e);
            }
            (true, false) => {
                let p = intersect(line.0, line.1);
                push_clip_vertex(
                    &mut out,
                    ClipVertex {
                        pt: p,
                        out_line: None,
                    },
                );
            }
            (false, true) => {
                let q = intersect(line.0, line.1);
                push_clip_vertex(
                    &mut out,
                    ClipVertex {
                        pt: q,
                        out_line: Some(line),
                    },
                );
                push_clip_vertex(&mut out, e);
            }
            (false, false) => {}
        }
    }

    if out.len() > 1 && out[0].pt.equals_2d(&out[out.len() - 1].pt) {
        out.pop();
    }
    out
}

/// Clips a convex Voronoi cell polygon to `env` using 4-half-plane Sutherland–Hodgman
/// with exact 106-bit `DD` edge intersections.
fn clip_cell_to_envelope(
    geom: &Geometry,
    env: &Envelope,
    geom_fact: &GeometryFactory,
) -> GeosResult<Option<Geometry>> {
    let Some(poly) = geom.as_polygon() else {
        return Err(GeosError::illegal_argument(
            "Expected polygonal Voronoi cell for clipping.",
        ));
    };
    if poly.is_empty() {
        return Ok(None);
    }

    let ring = poly.exterior_ring().coordinates_ro();
    let raw_n = ring.len();
    if raw_n < 4 {
        return Ok(None);
    }

    // Extract open ring vertices (excluding closing duplicate)
    let mut ring_pts: Vec<CoordinateXY> = Vec::with_capacity(raw_n - 1);
    for i in 0..raw_n {
        let c = ring.get_xy(i);
        if !c.x.is_finite() || !c.y.is_finite() {
            return Err(GeosError::topology(
                "Non-finite coordinate in Voronoi cell polygon.",
            ));
        }
        if ring_pts.last().map_or(true, |prev| !prev.equals_2d(&c)) {
            ring_pts.push(c);
        }
    }
    if ring_pts.len() > 1 && ring_pts[0].equals_2d(&ring_pts[ring_pts.len() - 1]) {
        ring_pts.pop();
    }
    if ring_pts.len() < 3 {
        return Ok(None);
    }

    let m = ring_pts.len();
    let mut verts: Vec<ClipVertex> = (0..m)
        .map(|i| {
            let pt = ring_pts[i];
            let next = ring_pts[(i + 1) % m];
            ClipVertex {
                pt,
                out_line: Some((pt, next)),
            }
        })
        .collect();

    let xmin = env.min_x();
    let xmax = env.max_x();
    let ymin = env.min_y();
    let ymax = env.max_y();

    verts = clip_polygon_half_plane(
        &verts,
        |p| p.x >= xmin,
        |a, b| intersect_vertical(a, b, xmin),
    );
    verts = clip_polygon_half_plane(
        &verts,
        |p| p.x <= xmax,
        |a, b| intersect_vertical(a, b, xmax),
    );
    verts = clip_polygon_half_plane(
        &verts,
        |p| p.y >= ymin,
        |a, b| {
            let mut p = intersect_horizontal(a, b, ymin);
            p.x = p.x.clamp(xmin, xmax);
            p
        },
    );
    verts = clip_polygon_half_plane(
        &verts,
        |p| p.y <= ymax,
        |a, b| {
            let mut p = intersect_horizontal(a, b, ymax);
            p.x = p.x.clamp(xmin, xmax);
            p
        },
    );

    if verts.is_empty() {
        return Ok(None);
    }

    // Deduplicate consecutive points after clamping
    let mut pts: Vec<CoordinateXY> = Vec::with_capacity(verts.len() + 1);
    for v in verts {
        if pts.last().map_or(true, |prev| !prev.equals_2d(&v.pt)) {
            pts.push(v.pt);
        }
    }
    if pts.len() > 1 && pts[0].equals_2d(&pts[pts.len() - 1]) {
        pts.pop();
    }

    match pts.len() {
        0 => Ok(None),
        1 => Ok(Some(Geometry::Point(geom_fact.create_point_xy(pts[0])))),
        2 => {
            let ls = geom_fact.create_line_string(CoordinateSequence::from_xy(&pts))?;
            Ok(Some(Geometry::LineString(ls)))
        }
        _ => {
            pts.push(pts[0]);
            let seq = CoordinateSequence::from_xy(&pts);
            if Area::of_ring(&seq) == 0.0 {
                // Degenerate collinear intersection along a clip boundary
                pts.pop();
                pts.sort_by(CoordinateLessThan::total_cmp);
                let first = pts[0];
                let last = pts[pts.len() - 1];
                if first.equals_2d(&last) {
                    Ok(Some(Geometry::Point(geom_fact.create_point_xy(first))))
                } else {
                    let ls = geom_fact
                        .create_line_string(CoordinateSequence::from_xy(&[first, last]))?;
                    Ok(Some(Geometry::LineString(ls)))
                }
            } else {
                let shell = geom_fact.create_linear_ring(seq)?;
                let clipped_poly = geom_fact.create_polygon_shell(shell)?;
                Ok(Some(Geometry::Polygon(clipped_poly)))
            }
        }
    }
}

/// Clips a 2D segment `(p0, p1)` against the closed envelope `env` using exact 106-bit `DD`
/// intersections, returning canonical endpoints `(a, b)` with `a < b` (or `None` if disjoint
/// or intersecting only in a single point).
fn clip_segment_to_envelope(
    p0: CoordinateXY,
    p1: CoordinateXY,
    env: &Envelope,
) -> Option<(CoordinateXY, CoordinateXY)> {
    if !env.intersects_segment_bounds(&p0, &p1) {
        return None;
    }

    let (orig_a, orig_b) = canonical_pair(p0, p1);
    let mut a = orig_a;
    let mut b = orig_b;

    let xmin = env.min_x();
    let xmax = env.max_x();
    let ymin = env.min_y();
    let ymax = env.max_y();

    // Clip against x >= xmin
    if a.x < xmin && b.x < xmin {
        return None;
    }
    if a.x < xmin {
        a = intersect_vertical(orig_a, orig_b, xmin);
    } else if b.x < xmin {
        b = intersect_vertical(orig_a, orig_b, xmin);
    }

    // Clip against x <= xmax
    if a.x > xmax && b.x > xmax {
        return None;
    }
    if a.x > xmax {
        a = intersect_vertical(orig_a, orig_b, xmax);
    } else if b.x > xmax {
        b = intersect_vertical(orig_a, orig_b, xmax);
    }

    // Clip against y >= ymin
    if a.y < ymin && b.y < ymin {
        return None;
    }
    if a.y < ymin {
        a = intersect_horizontal(orig_a, orig_b, ymin);
        a.x = a.x.clamp(xmin, xmax);
    } else if b.y < ymin {
        b = intersect_horizontal(orig_a, orig_b, ymin);
        b.x = b.x.clamp(xmin, xmax);
    }

    // Clip against y <= ymax
    if a.y > ymax && b.y > ymax {
        return None;
    }
    if a.y > ymax {
        a = intersect_horizontal(orig_a, orig_b, ymax);
        a.x = a.x.clamp(xmin, xmax);
    } else if b.y > ymax {
        b = intersect_horizontal(orig_a, orig_b, ymax);
        b.x = b.x.clamp(xmin, xmax);
    }

    if a.equals_2d(&b) {
        return None;
    }
    Some(canonical_pair(a, b))
}

/// Clips all Voronoi cell edges against `env`, nodes any residual intersections via
/// [`MCIndexNoder`], deduplicates shared edges, and merges degree-2 chains identically
/// to `OverlayNG::LineBuilder`.
fn clip_and_merge_voronoi_edges(
    raw_edges: &MultiLineString,
    env: &Envelope,
    geom_fact: &GeometryFactory,
) -> GeosResult<MultiLineString> {
    if env.is_null() || (env.width() == 0.0 && env.height() == 0.0) {
        return Ok(geom_fact.create_empty_multi_line_string());
    }

    let mut seen_initial: HashSet<(CoordKey2D, CoordKey2D)> = HashSet::new();
    let mut clipped_segs: Vec<(CoordinateXY, CoordinateXY)> = Vec::new();

    for ls in raw_edges.geometries() {
        let coords = ls.coordinates_ro();
        for (p0, p1) in coords.segments::<CoordinateXY>() {
            if !p0.x.is_finite() || !p0.y.is_finite() || !p1.x.is_finite() || !p1.y.is_finite() {
                return Err(GeosError::topology(
                    "Non-finite coordinate in Voronoi diagram edges.",
                ));
            }
            if p0.equals_2d(&p1) {
                continue;
            }
            if let Some((c0, c1)) = clip_segment_to_envelope(p0, p1, env) {
                let key = (c0.key_2d(), c1.key_2d());
                if seen_initial.insert(key) {
                    clipped_segs.push((c0, c1));
                }
            }
        }
    }

    if clipped_segs.is_empty() {
        return Ok(geom_fact.create_empty_multi_line_string());
    }

    // Node clipped segments to ensure full topological noding (e.g. boundary/collinear overlaps)
    let seg_strings: Vec<NodedSegmentString> = clipped_segs
        .iter()
        .enumerate()
        .map(|(i, &(a, b))| {
            NodedSegmentString::from_sequence(
                CoordinateSequence::from_xy(&[a, b]),
                false,
                false,
                ContextData::index(i),
            )
        })
        .collect();

    let mut noder = MCIndexNoder::new();
    noder.compute_nodes(seg_strings)?;
    let noded = Noder::get_noded_substrings(&mut noder)?;

    // Extract deduplicated undirected 2-point edges in deterministic order
    let mut seen_edges: HashSet<(CoordKey2D, CoordKey2D)> = HashSet::new();
    let mut unique_edges: Vec<(CoordinateXY, CoordinateXY)> = Vec::new();

    for ss in &noded {
        let coords = ss.coordinates();
        for (p0, p1) in coords.segments::<CoordinateXY>() {
            if p0.equals_2d(&p1) {
                continue;
            }
            let (c0, c1) = canonical_pair(p0, p1);
            let key = (c0.key_2d(), c1.key_2d());
            if seen_edges.insert(key) {
                unique_edges.push((c0, c1));
            }
        }
    }

    if unique_edges.is_empty() {
        return Ok(geom_fact.create_empty_multi_line_string());
    }

    // Build deterministic planar line graph and merge degree-2 chains (OverlayNG::LineBuilder)
    let mut node_index: HashMap<CoordKey2D, usize> = HashMap::with_capacity(unique_edges.len());
    let mut node_coords: Vec<CoordinateXY> = Vec::new();
    let mut edge_endpoints: Vec<(usize, usize)> = Vec::with_capacity(unique_edges.len());

    let mut get_or_insert_node = |c: CoordinateXY| -> usize {
        let key = c.key_2d();
        if let Some(&idx) = node_index.get(&key) {
            idx
        } else {
            let idx = node_coords.len();
            node_index.insert(key, idx);
            node_coords.push(c);
            idx
        }
    };

    for &(a, b) in &unique_edges {
        let u = get_or_insert_node(a);
        let v = get_or_insert_node(b);
        edge_endpoints.push((u, v));
    }

    let mut adj: Vec<Vec<(usize, usize)>> = vec![Vec::new(); node_coords.len()];
    for (edge_idx, &(u, v)) in edge_endpoints.iter().enumerate() {
        adj[u].push((edge_idx, v));
        adj[v].push((edge_idx, u));
    }

    let mut visited = vec![false; unique_edges.len()];
    let mut lines = Vec::new();

    // Pass 1: maximal paths originating at nodes of degree != 2
    for u in 0..node_coords.len() {
        if adj[u].len() == 2 {
            continue;
        }
        for i in 0..adj[u].len() {
            let (edge_idx, next_v) = adj[u][i];
            if visited[edge_idx] {
                continue;
            }
            visited[edge_idx] = true;
            let mut chain = vec![node_coords[u], node_coords[next_v]];
            let mut curr = next_v;
            while adj[curr].len() == 2 {
                let next_step = adj[curr].iter().copied().find(|&(e, _)| !visited[e]);
                let Some((e2, v2)) = next_step else {
                    break;
                };
                visited[e2] = true;
                chain.push(node_coords[v2]);
                curr = v2;
            }
            lines.push(geom_fact.create_line_string(CoordinateSequence::from_xy(&chain))?);
        }
    }

    // Pass 2: any remaining pure cycles (all vertices degree 2)
    for edge_idx in 0..unique_edges.len() {
        if visited[edge_idx] {
            continue;
        }
        let (u, v) = edge_endpoints[edge_idx];
        visited[edge_idx] = true;
        let mut chain = vec![node_coords[u], node_coords[v]];
        let mut curr = v;
        while curr != u {
            let next_step = adj[curr].iter().copied().find(|&(e, _)| !visited[e]);
            let Some((e2, v2)) = next_step else {
                break;
            };
            visited[e2] = true;
            chain.push(node_coords[v2]);
            curr = v2;
        }
        lines.push(geom_fact.create_line_string(CoordinateSequence::from_xy(&chain))?);
    }

    Ok(geom_fact.create_multi_line_string(lines))
}

#[cfg(test)]
mod tests {
    use crate::algorithm::PointLocation;
    use crate::core::Location;

    use super::*;

    #[test]
    fn empty_and_single_point_cases() {
        let gf = GeometryFactory::new();

        // No sites set
        let mut builder = VoronoiDiagramBuilder::new();
        assert!(builder.get_diagram(&gf).unwrap().is_empty());
        assert!(builder.get_diagram_edges(&gf).unwrap().is_empty());
        assert!(builder.take_subdivision().unwrap().is_none());

        // Empty MultiPoint
        let empty_mp: Geometry = gf.create_empty_multi_point().into();
        builder.set_sites(&empty_mp);
        assert!(builder.get_diagram(&gf).unwrap().is_empty());
        assert!(builder.get_diagram_edges(&gf).unwrap().is_empty());

        // Single point without clip envelope -> empty diagram
        let single_pt: Geometry = gf.create_point_xy(CoordinateXY::new(5.0, 5.0)).into();
        builder.set_sites(&single_pt);
        assert!(builder.get_diagram(&gf).unwrap().is_empty());
        assert!(builder.get_diagram_edges(&gf).unwrap().is_empty());

        // Single point WITH non-degenerate clip envelope -> 1 cell covering clip envelope
        builder.set_clip_envelope(Some(Envelope::from_xy(0.0, 10.0, 0.0, 10.0)));
        let diag = builder.get_diagram(&gf).unwrap();
        assert_eq!(diag.num_geometries(), 1);
        assert!((diag.area() - 100.0).abs() < 1e-9);
        assert!(builder.get_diagram_edges(&gf).unwrap().is_empty());
    }

    #[test]
    fn two_sites_and_custom_clip_envelope() {
        let gf = GeometryFactory::new();
        let pts: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(0.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(10.0, 0.0)),
            ])
            .into();

        let mut builder = VoronoiDiagramBuilder::new();
        builder.set_sites(&pts);

        // Site env is [0,10] x [0,0], expandBy = 10 => diagramEnv = [-10,20] x [-10,10] (area 600)
        let diag = builder.get_diagram(&gf).unwrap();
        assert_eq!(diag.num_geometries(), 2);
        assert_eq!(
            *builder.diagram_envelope(),
            Envelope::from_xy(-10.0, 20.0, -10.0, 10.0)
        );
        assert!((diag.area() - 600.0).abs() < 1e-9);
        // Each half has width 15 and height 20 => area 300
        for i in 0..2 {
            assert!((diag.geometry_n(i).unwrap().area() - 300.0).abs() < 1e-9);
        }

        // Single shared bisector edge at x = 5 from y = -10 to y = 10 (length 20)
        let edges = builder.get_diagram_edges(&gf).unwrap();
        assert_eq!(edges.num_geometries(), 1);
        assert!((edges.length() - 20.0).abs() < 1e-9);

        // Expanding with a larger clip envelope grows the diagram envelope
        builder.set_clip_envelope(Some(Envelope::from_xy(-20.0, 30.0, -20.0, 20.0)));
        let diag2 = builder.get_diagram(&gf).unwrap();
        assert_eq!(diag2.num_geometries(), 2);
        assert!((diag2.area() - 2000.0).abs() < 1e-9);

        let edges2 = builder.get_diagram_edges(&gf).unwrap();
        assert_eq!(edges2.num_geometries(), 1);
        assert!((edges2.length() - 40.0).abs() < 1e-9);
    }

    #[test]
    fn preserve_order_matches_input_sites_and_rejects_duplicates() {
        let gf = GeometryFactory::new();
        let site_coords = [
            CoordinateXY::new(8.0, 9.0),
            CoordinateXY::new(1.0, 2.0),
            CoordinateXY::new(9.0, 1.0),
            CoordinateXY::new(2.0, 8.0),
            CoordinateXY::new(5.0, 5.0),
        ];
        let mp: Geometry = gf
            .create_multi_point(site_coords.iter().map(|&c| gf.create_point_xy(c)).collect())
            .into();

        let mut builder = VoronoiDiagramBuilder::new();
        builder.set_sites(&mp);
        builder.set_ordered(true);
        assert!(builder.is_ordered());

        let diag = builder.get_diagram(&gf).unwrap();
        assert_eq!(diag.num_geometries(), site_coords.len());

        // Cell i MUST contain input site i in its interior!
        for (i, site) in site_coords.iter().enumerate() {
            let poly = diag.geometry_n(i).unwrap().as_polygon().unwrap();
            let loc = PointLocation::locate_in_ring(site, poly.exterior_ring().coordinates_ro());
            assert_eq!(
                loc,
                Location::Interior,
                "cell {i} does not contain input site {site}"
            );
        }

        // Duplicate input points must error when is_ordered = true
        let dup_mp: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(0.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(10.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(0.0, 0.0)),
            ])
            .into();
        let mut dup_builder = VoronoiDiagramBuilder::new();
        dup_builder.set_sites(&dup_mp);
        dup_builder.set_ordered(true);
        let err = dup_builder.get_diagram(&gf).unwrap_err();
        assert!(
            err.to_string().contains("Multiple input coordinates"),
            "unexpected error: {err}"
        );

        // Two distinct sites collapsed by tolerance must also error when is_ordered = true
        let close_mp: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(0.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(10.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(0.05, 0.0)),
            ])
            .into();
        let mut tol_builder = VoronoiDiagramBuilder::new();
        tol_builder.set_sites(&close_mp);
        tol_builder.set_tolerance(0.1);
        tol_builder.set_ordered(true);
        let err2 = tol_builder.get_diagram(&gf).unwrap_err();
        assert!(
            err2.to_string().contains("No cell found"),
            "unexpected error: {err2}"
        );
    }

    #[test]
    fn five_point_square_with_center_cells_and_edges() {
        let gf = GeometryFactory::new();
        let sites = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(10.0, 10.0),
            CoordinateXY::new(0.0, 10.0),
            CoordinateXY::new(5.0, 5.0),
        ]);

        let mut builder = VoronoiDiagramBuilder::new();
        builder.set_sites_coords(&sites);
        builder.set_ordered(true);

        let diag = builder.get_diagram(&gf).unwrap();
        assert_eq!(diag.num_geometries(), 5);

        // diagramEnv is [-10, 20] x [-10, 20] => total area 900
        let env_area = builder.diagram_envelope().area();
        assert!((env_area - 900.0).abs() < 1e-9);
        assert!((diag.area() - env_area).abs() < 1e-8);

        // Center site (5, 5) has an unclipped diamond Voronoi cell with vertices
        // (5, 0), (10, 5), (5, 10), (0, 5) => area 50
        let center_cell = diag.geometry_n(4).unwrap();
        assert!((center_cell.area() - 50.0).abs() < 1e-9);

        // Voronoi edges: 4 diamond edges + 4 rays to clip boundary = 8 edges, no duplicates
        let edges = builder.get_diagram_edges(&gf).unwrap();
        assert_eq!(edges.num_geometries(), 8);
        // 4 diamond edges of length sqrt(50) + 4 rays of length 10 = 4*sqrt(50) + 40
        let expected_len = 4.0 * 50.0_f64.sqrt() + 40.0;
        assert!(
            (edges.length() - expected_len).abs() < 1e-9,
            "got {}, expected {expected_len}",
            edges.length()
        );
    }

    #[test]
    fn collinear_sites_produce_parallel_voronoi_strips_and_edges() {
        let gf = GeometryFactory::new();
        let sites = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(20.0, 0.0),
        ]);

        let mut builder = VoronoiDiagramBuilder::new();
        builder.set_sites_coords(&sites);
        builder.set_ordered(true);

        let diag = builder.get_diagram(&gf).unwrap();
        assert_eq!(diag.num_geometries(), 3);
        let env_area = builder.diagram_envelope().area();
        assert!((diag.area() - env_area).abs() < 1e-8);

        // Two parallel vertical bisectors at x = 5 and x = 15
        let edges = builder.get_diagram_edges(&gf).unwrap();
        assert_eq!(edges.num_geometries(), 2);
        let expected_len = 2.0 * builder.diagram_envelope().height();
        assert!((edges.length() - expected_len).abs() < 1e-9);
    }

    #[test]
    fn scales_to_1500_points_and_tiles_diagram_envelope_exactly() {
        let mut state: u64 = 0x1234_5678_9ABC_DEF0;
        let mut next_f64 = || -> f64 {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((state >> 11) as f64) * (1.0 / ((1u64 << 53) as f64)) * 1000.0
        };

        let mut seq = CoordinateSequence::xy(0);
        for _ in 0..1500 {
            seq.push(CoordinateXY::new(next_f64(), next_f64()));
        }

        let gf = GeometryFactory::new();
        let mut builder = VoronoiDiagramBuilder::new();
        builder.set_sites_coords(&seq);
        builder.set_ordered(true);

        let diag = builder.get_diagram(&gf).unwrap();
        assert_eq!(diag.num_geometries(), 1500);

        let env_area = builder.diagram_envelope().area();
        let rel_err = (diag.area() - env_area).abs() / env_area;
        assert!(
            rel_err < 1e-11,
            "Voronoi cell area sum {} does not match diagram envelope area {} (rel_err={})",
            diag.area(),
            env_area,
            rel_err
        );

        let edges = builder.get_diagram_edges(&gf).unwrap();
        assert!(edges.num_geometries() > 2500);
        assert!(edges.length() > 0.0);
    }

    #[test]
    fn preserve_order_on_linestring_polygon_and_tolerance_without_order() {
        let gf = GeometryFactory::new();

        // LineString with distinct vertices works with preserve_order = true
        let ls: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(10.0, 2.0),
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(4.0, 8.0),
            ]))
            .unwrap()
            .into();
        let mut builder = VoronoiDiagramBuilder::new();
        builder.set_sites(&ls);
        builder.set_ordered(true);
        let diag = builder.get_diagram(&gf).unwrap();
        assert_eq!(diag.num_geometries(), 3);
        let ls_coords = ls.coordinates();
        for i in 0..3 {
            let poly = diag.geometry_n(i).unwrap().as_polygon().unwrap();
            assert_eq!(
                PointLocation::locate_in_ring(
                    &ls_coords.get_xy(i),
                    poly.exterior_ring().coordinates_ro()
                ),
                Location::Interior
            );
        }

        // Polygon has repeated closing vertex, so preserve_order = true returns clean error (no recursion)
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon_shell(shell).unwrap().into();
        builder.set_sites(&poly);
        builder.set_ordered(true);
        assert!(builder.get_diagram(&gf).is_err());

        // With preserve_order = false and tolerance = 0.2, near-duplicate sites collapse cleanly
        let clustered = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(0.05, 0.02),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(5.0, 10.0),
        ]);
        let mut tol_builder = VoronoiDiagramBuilder::new();
        tol_builder.set_sites_coords(&clustered);
        tol_builder.set_tolerance(0.2);
        tol_builder.set_ordered(false);
        let tol_diag = tol_builder.get_diagram(&gf).unwrap();
        assert_eq!(tol_diag.num_geometries(), 3);
        let tol_edges = tol_builder.get_diagram_edges(&gf).unwrap();
        assert_eq!(tol_edges.num_geometries(), 3);
        // Every edge endpoint lies within diagram_envelope
        let env = *tol_builder.diagram_envelope();
        for line in tol_edges.geometries() {
            for c in line.coordinates_ro().iter_xy() {
                assert!(env.contains_coord(&c), "edge coord {c} outside {env}");
            }
        }
    }

    #[test]
    fn multithreaded_voronoi_determinism() {
        let run = || -> (Vec<Vec<CoordinateXY>>, Vec<Vec<CoordinateXY>>) {
            let gf = GeometryFactory::new();
            let mut state: u64 = 0xCAFE_BABE_DEAD_BEEF;
            let mut next_f64 = || -> f64 {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                ((state >> 11) as f64) * (1.0 / ((1u64 << 53) as f64)) * 100.0
            };
            let mut seq = CoordinateSequence::xy(0);
            for _ in 0..80 {
                seq.push(CoordinateXY::new(next_f64(), next_f64()));
            }
            let mut builder = VoronoiDiagramBuilder::new();
            builder.set_sites_coords(&seq);
            builder.set_ordered(true);
            let diag = builder.get_diagram(&gf).unwrap();
            let edges = builder.get_diagram_edges(&gf).unwrap();

            let poly_rings: Vec<Vec<CoordinateXY>> = (0..diag.num_geometries())
                .map(|i| {
                    diag.geometry_n(i)
                        .unwrap()
                        .as_polygon()
                        .unwrap()
                        .exterior_ring()
                        .coordinates_ro()
                        .to_vec_xy()
                })
                .collect();
            let edge_lines: Vec<Vec<CoordinateXY>> = edges
                .geometries()
                .iter()
                .map(|ls| ls.coordinates_ro().to_vec_xy())
                .collect();
            (poly_rings, edge_lines)
        };

        let baseline = run();
        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }
}
