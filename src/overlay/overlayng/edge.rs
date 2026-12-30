//! OverlayNG edge extraction, noding, deduplication, and merging:
//! - [`EdgeSourceInfo`] (`EdgeSourceInfo.h` / `EdgeSourceInfo.cpp`)
//! - [`EdgeKey`] (`EdgeKey.h` / `EdgeKey.cpp`)
//! - [`Edge`] (`Edge.h` / `Edge.cpp`)
//! - [`EdgeMerger`] (`EdgeMerger.h` / `EdgeMerger.cpp`)
//! - [`EdgeNodingBuilder`] (`EdgeNodingBuilder.h` / `EdgeNodingBuilder.cpp`)

use std::cmp::Ordering;
use std::sync::Arc;

use crate::core::fxhash::fx_hash_map_with_capacity;
use crate::core::{
    CoordKey2D, CoordinateSequence, CoordinateXY, Dimension, Envelope, GeosError, GeosResult,
    Location, Orientation, PrecisionModel,
};
use crate::geom::{
    CircularArc, CompoundCurve, CurveRef, Geometry, GeometryRef, LineString, RepeatedPointRemover,
    SimpleCurve, SimpleCurveRef, SurfaceRef,
};
use crate::noding::{
    ContextData, MCIndexNoder, NodableArcString, NodablePathItem, NodedSegmentString, Noder,
    PathString, SimpleNoder, SnapRoundingNoder, ValidatingNoder,
};

use super::label::OverlayLabel;
use super::util::{LineLimiter, OverlayUtil, RingClipper};

// ============================================================================
// EdgeSourceInfo
// ============================================================================

/// Topological provenance attached to each noded path during [`EdgeNodingBuilder`]
/// processing (`geos::operation::overlayng::EdgeSourceInfo`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EdgeSourceInfo {
    index: u8,
    dim: i8,
    edge_is_hole: bool,
    depth_delta: i32,
}

impl EdgeSourceInfo {
    /// Creates an `EdgeSourceInfo` for an areal ring (shell or hole) of input `index`.
    #[inline]
    pub const fn new_area(index: u8, depth_delta: i32, is_hole: bool) -> Self {
        Self {
            index,
            dim: Dimension::A as i8,
            edge_is_hole: is_hole,
            depth_delta,
        }
    }

    /// Creates an `EdgeSourceInfo` for a linear component of input `index`.
    #[inline]
    pub const fn new_line(index: u8) -> Self {
        Self {
            index,
            dim: Dimension::L as i8,
            edge_is_hole: false,
            depth_delta: 0,
        }
    }

    /// Returns the input geometry index (`0` or `1`).
    #[inline]
    pub const fn index(&self) -> u8 {
        self.index
    }

    /// Returns the source dimension (`Dimension::A as i32 == 2` or `Dimension::L as i32 == 1`).
    #[inline]
    pub const fn dimension(&self) -> i32 {
        self.dim as i32
    }

    /// Returns the ring depth delta (`+1` canonical, `-1` reversed, `0` for lines).
    #[inline]
    pub const fn depth_delta(&self) -> i32 {
        self.depth_delta
    }

    /// Returns `true` if this edge came from a polygon hole ring.
    #[inline]
    pub const fn is_hole(&self) -> bool {
        self.edge_is_hole
    }
}

// ============================================================================
// EdgeKey
// ============================================================================

/// Direction-independent key for comparing and deduplicating edges in a noded
/// arrangement (`geos::operation::overlayng::EdgeKey`).
///
/// Uses the first segment of the edge in canonical direction (as defined by
/// [`Edge::direction`]), normalizing `-0.0` to `+0.0` via [`CoordKey2D`] for
/// total-order consistency.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct EdgeKey {
    p0: CoordKey2D,
    p1: CoordKey2D,
}

impl EdgeKey {
    /// Computes the canonical `EdgeKey` for `edge`.
    pub fn from_edge(edge: &Edge) -> GeosResult<Self> {
        let dir = edge.direction()?;
        let (p0, p1) = if dir {
            (edge.coordinate(0), edge.coordinate(1))
        } else {
            let len = edge.size();
            (edge.coordinate(len - 1), edge.coordinate(len - 2))
        };
        Ok(Self {
            p0: CoordKey2D::from_coord(&p0),
            p1: CoordKey2D::from_coord(&p1),
        })
    }

    /// Returns the start point of the canonical key segment.
    #[inline]
    pub fn p0(&self) -> CoordinateXY {
        self.p0.to_xy()
    }

    /// Returns the second point of the canonical key segment.
    #[inline]
    pub fn p1(&self) -> CoordinateXY {
        self.p1.to_xy()
    }

    /// Three-way comparison returning `-1`, `0`, or `1` (`EdgeKey::compareTo`).
    #[inline]
    pub fn compare_to(&self, other: &Self) -> i32 {
        match self.cmp(other) {
            Ordering::Less => -1,
            Ordering::Equal => 0,
            Ordering::Greater => 1,
        }
    }
}

// ============================================================================
// Edge
// ============================================================================

/// Underlying noded linework and merged source topology info used to construct
/// [`crate::overlay::overlayng::OverlayGraph`] edges (`geos::operation::overlayng::Edge`).
#[derive(Debug, Clone)]
pub struct Edge {
    a_dim: i32,
    a_depth_delta: i32,
    a_is_hole: bool,
    b_dim: i32,
    b_depth_delta: i32,
    b_is_hole: bool,
    pts: Arc<CoordinateSequence>,
    pts_curved: bool,
}

impl Edge {
    /// Creates a new `Edge` from a shared coordinate sequence and its [`EdgeSourceInfo`].
    pub fn new(pts: Arc<CoordinateSequence>, info: &EdgeSourceInfo, is_curved: bool) -> Self {
        let mut edge = Self {
            a_dim: OverlayLabel::DIM_UNKNOWN,
            a_depth_delta: 0,
            a_is_hole: false,
            b_dim: OverlayLabel::DIM_UNKNOWN,
            b_depth_delta: 0,
            b_is_hole: false,
            pts,
            pts_curved: is_curved,
        };
        edge.copy_info(info);
        edge
    }

    /// Tests whether a coordinate sequence represents a collapsed (zero-length) edge
    /// (`Edge::isCollapsed`).
    pub fn is_collapsed(pts: &CoordinateSequence) -> bool {
        let sz = pts.len();
        if sz < 2 {
            return true;
        }
        if pts.get_xy(0).equals_2d(&pts.get_xy(1)) {
            return true;
        }
        if sz > 2 && pts.get_xy(sz - 1).equals_2d(&pts.get_xy(sz - 2)) {
            return true;
        }
        false
    }

    /// Returns `true` if this edge carries circular arc coordinates.
    #[inline]
    pub const fn is_curved(&self) -> bool {
        self.pts_curved
    }

    /// Returns a cloned copy of the underlying coordinate sequence.
    #[inline]
    pub fn coordinates(&self) -> CoordinateSequence {
        (*self.pts).clone()
    }

    /// Returns a read-only reference to the underlying coordinate sequence.
    #[inline]
    pub fn coordinates_ro(&self) -> &CoordinateSequence {
        &self.pts
    }

    /// Returns a reference to the shared `Arc<CoordinateSequence>`.
    #[inline]
    pub fn shared_coordinates(&self) -> &Arc<CoordinateSequence> {
        &self.pts
    }

    /// Consumes this edge and returns its shared `Arc<CoordinateSequence>`.
    #[inline]
    pub fn into_coordinates(self) -> Arc<CoordinateSequence> {
        self.pts
    }

    /// Returns the 2D coordinate at vertex `index`.
    #[inline]
    pub fn coordinate(&self, index: usize) -> CoordinateXY {
        self.pts.get_xy(index)
    }

    /// Returns the number of vertices in this edge.
    #[inline]
    pub fn size(&self) -> usize {
        self.pts.len()
    }

    /// Computes the canonical direction of this edge (`true` if start < end)
    /// (`Edge::direction`).
    pub fn direction(&self) -> GeosResult<bool> {
        let sz = self.pts.len();
        if sz < 2 {
            return Err(GeosError::topology("Edge must have >= 2 points"));
        }

        let p0 = self.coordinate(0);
        let pn0 = self.coordinate(sz - 1);
        let cmp0 = p0.compare_to(&pn0);
        if cmp0 != 0 {
            return Ok(cmp0 == -1);
        }

        let p1 = self.coordinate(1);
        let pn1 = self.coordinate(sz - 2);
        let cmp1 = p1.compare_to(&pn1);
        if cmp1 != 0 {
            return Ok(cmp1 == -1);
        }

        Err(GeosError::topology(
            "Edge direction cannot be determined because endpoints are equal",
        ))
    }

    /// Tests whether two coincident edges share the same (`true`) or opposite (`false`)
    /// vertex direction (`Edge::relativeDirection`).
    #[inline]
    pub fn relative_direction(&self, other: &Edge) -> bool {
        self.coordinate(0).equals_2d(&other.coordinate(0))
            && self.coordinate(1).equals_2d(&other.coordinate(1))
    }

    /// Returns the accumulated source dimension for `geom_index` (`0` or `1`).
    #[inline]
    pub const fn dimension(&self, geom_index: u8) -> i32 {
        if geom_index == 0 {
            self.a_dim
        } else {
            self.b_dim
        }
    }

    /// Merges a coincident edge's topology information into `self` (`Edge::merge`).
    pub fn merge(&mut self, other: &Edge) {
        // Update hole status first because it depends on current edge dimensions.
        self.a_is_hole = Self::is_hole_merged(0, self, other);
        self.b_is_hole = Self::is_hole_merged(1, self, other);

        if other.a_dim > self.a_dim {
            self.a_dim = other.a_dim;
        }
        if other.b_dim > self.b_dim {
            self.b_dim = other.b_dim;
        }

        let flip_factor = if self.relative_direction(other) {
            1
        } else {
            -1
        };
        self.a_depth_delta += flip_factor * other.a_depth_delta;
        self.b_depth_delta += flip_factor * other.b_depth_delta;
    }

    /// Populates `lbl` from this edge's accumulated A/B source topology (`Edge::populateLabel`).
    pub fn populate_label(&self, lbl: &mut OverlayLabel) {
        Self::init_label(lbl, 0, self.a_dim, self.a_depth_delta, self.a_is_hole);
        Self::init_label(lbl, 1, self.b_dim, self.b_depth_delta, self.b_is_hole);
    }

    /// Creates a populated [`OverlayLabel`] from this edge.
    pub fn create_label(&self) -> OverlayLabel {
        let mut lbl = OverlayLabel::new();
        self.populate_label(&mut lbl);
        lbl
    }

    /// Lexicographic comparison on first two coordinates (`Edge::compareTo` / `EdgeComparator`).
    pub fn compare_to(&self, other: &Edge) -> Ordering {
        match self.coordinate(0).compare_to(&other.coordinate(0)) {
            -1 => Ordering::Less,
            1 => Ordering::Greater,
            _ => match self.coordinate(1).compare_to(&other.coordinate(1)) {
                -1 => Ordering::Less,
                1 => Ordering::Greater,
                _ => Ordering::Equal,
            },
        }
    }

    fn copy_info(&mut self, info: &EdgeSourceInfo) {
        if info.index() == 0 {
            self.a_dim = info.dimension();
            self.a_is_hole = info.is_hole();
            self.a_depth_delta = info.depth_delta();
        } else {
            self.b_dim = info.dimension();
            self.b_is_hole = info.is_hole();
            self.b_depth_delta = info.depth_delta();
        }
    }

    #[inline]
    fn is_shell(&self, geom_index: u8) -> bool {
        if geom_index == 0 {
            self.a_dim == OverlayLabel::DIM_BOUNDARY && !self.a_is_hole
        } else {
            self.b_dim == OverlayLabel::DIM_BOUNDARY && !self.b_is_hole
        }
    }

    #[inline]
    fn is_hole_merged(geom_index: u8, edge1: &Edge, edge2: &Edge) -> bool {
        let is_shell_merged = edge1.is_shell(geom_index) || edge2.is_shell(geom_index);
        !is_shell_merged
    }

    #[inline]
    fn label_dim(dim: i32, depth_delta: i32) -> i32 {
        if dim == Dimension::False.as_i32() {
            return OverlayLabel::DIM_NOT_PART;
        }
        if dim == Dimension::L.as_i32() {
            return OverlayLabel::DIM_LINE;
        }
        if depth_delta == 0 {
            OverlayLabel::DIM_COLLAPSE
        } else {
            OverlayLabel::DIM_BOUNDARY
        }
    }

    #[inline]
    fn del_sign(depth_del: i32) -> i32 {
        if depth_del > 0 {
            1
        } else if depth_del < 0 {
            -1
        } else {
            0
        }
    }

    #[inline]
    fn location_right(depth_delta: i32) -> Location {
        match Self::del_sign(depth_delta) {
            1 => Location::Interior,
            -1 => Location::Exterior,
            _ => Location::None,
        }
    }

    #[inline]
    fn location_left(depth_delta: i32) -> Location {
        match Self::del_sign(depth_delta) {
            1 => Location::Exterior,
            -1 => Location::Interior,
            _ => Location::None,
        }
    }

    fn init_label(
        lbl: &mut OverlayLabel,
        geom_index: u8,
        dim: i32,
        depth_delta: i32,
        is_hole: bool,
    ) {
        match Self::label_dim(dim, depth_delta) {
            OverlayLabel::DIM_NOT_PART => lbl.init_not_part(geom_index),
            OverlayLabel::DIM_BOUNDARY => lbl.init_boundary(
                geom_index,
                Self::location_left(depth_delta),
                Self::location_right(depth_delta),
                is_hole,
            ),
            OverlayLabel::DIM_COLLAPSE => lbl.init_collapse(geom_index, is_hole),
            OverlayLabel::DIM_LINE => lbl.init_line(geom_index),
            _ => {}
        }
    }
}

// ============================================================================
// EdgeMerger
// ============================================================================

/// Merges coincident noded [`Edge`]s (up to orientation), preserving input order and
/// combining topology labels (`geos::operation::overlayng::EdgeMerger`).
pub struct EdgeMerger;

impl EdgeMerger {
    /// Deduplicates and merges coincident edges from `edges` (`EdgeMerger::merge`).
    pub fn merge(edges: Vec<Edge>) -> GeosResult<Vec<Edge>> {
        let mut merged_edges: Vec<Edge> = Vec::with_capacity(edges.len());
        let mut edge_map = fx_hash_map_with_capacity::<EdgeKey, usize>(edges.len());

        for edge in edges {
            let key = EdgeKey::from_edge(&edge)?;
            if let Some(&base_idx) = edge_map.get(&key) {
                let base_edge = &mut merged_edges[base_idx];
                if base_edge.size() != edge.size() {
                    return Err(GeosError::assertion_failed(
                        "Merge of edges of different sizes - probable noding error.",
                    ));
                }
                base_edge.merge(&edge);
            } else {
                let idx = merged_edges.len();
                edge_map.insert(key, idx);
                merged_edges.push(edge);
            }
        }

        Ok(merged_edges)
    }
}

// ============================================================================
// EdgeNodingBuilder
// ============================================================================

/// Extracts, optionally clips/limits, nodes, filters collapsed edges, and merges
/// labelled [`Edge`]s from one or two input geometries
/// (`geos::operation::overlayng::EdgeNodingBuilder`).
pub struct EdgeNodingBuilder<'a> {
    pm: Option<&'a PrecisionModel>,
    custom_noder: Option<&'a mut dyn Noder>,
    has_edges: [bool; 2],
    clip_env: Option<Envelope>,
    clipper: Option<RingClipper>,
    limiter: Option<LineLimiter>,
    input_edges: Vec<NodablePathItem>,
    edge_source_infos: Vec<EdgeSourceInfo>,
    input_has_z: bool,
    input_has_m: bool,
    input_has_curves: bool,
}

impl<'a> EdgeNodingBuilder<'a> {
    const MIN_LIMIT_PTS: usize = 20;
    const IS_NODING_VALIDATED: bool = true;

    /// Creates a new `EdgeNodingBuilder` with optional precision model and custom [`Noder`].
    #[inline]
    pub fn new(pm: Option<&'a PrecisionModel>, custom_noder: Option<&'a mut dyn Noder>) -> Self {
        Self {
            pm,
            custom_noder,
            has_edges: [false, false],
            clip_env: None,
            clipper: None,
            limiter: None,
            input_edges: Vec::new(),
            edge_source_infos: Vec::new(),
            input_has_z: false,
            input_has_m: false,
            input_has_curves: false,
        }
    }

    /// Configures a clipping/limiting envelope (`EdgeNodingBuilder::setClipEnvelope`).
    pub fn set_clip_envelope(&mut self, clip_env: Envelope) {
        self.clip_env = Some(clip_env);
        self.clipper = Some(RingClipper::new(clip_env));
        self.limiter = Some(LineLimiter::new(clip_env));
    }

    /// Reports whether any non-collapsed noded edge survived for input `geom_index` (`0` or `1`).
    #[inline]
    pub fn has_edges_for(&self, geom_index: u8) -> bool {
        debug_assert!(geom_index < 2);
        self.has_edges[geom_index as usize]
    }

    /// Extracts, nodes, and merges all edges from `geom0` and optional `geom1`
    /// (`EdgeNodingBuilder::build`).
    pub fn build(&mut self, geom0: &Geometry, geom1: Option<&Geometry>) -> GeosResult<Vec<Edge>> {
        self.has_edges = [false, false];
        self.input_edges.clear();
        self.edge_source_infos.clear();

        self.input_has_z = geom0.has_z() || geom1.is_some_and(Geometry::has_z);
        self.input_has_m = geom0.has_m() || geom1.is_some_and(Geometry::has_m);
        self.input_has_curves =
            geom0.has_curved_components() || geom1.is_some_and(Geometry::has_curved_components);

        self.add(geom0.as_ref(), 0)?;
        if let Some(g1) = geom1 {
            self.add(g1.as_ref(), 1)?;
        }

        let input_paths = std::mem::take(&mut self.input_edges);
        let noded_edges = self.node(input_paths)?;
        EdgeMerger::merge(noded_edges)
    }

    fn node(&mut self, seg_strings: Vec<NodablePathItem>) -> GeosResult<Vec<Edge>> {
        if seg_strings.is_empty() {
            return Ok(Vec::new());
        }

        let noded_paths = if let Some(noder) = self.custom_noder.as_deref_mut() {
            noder.compute_path_nodes(seg_strings)?;
            noder.get_noded_paths()?
        } else if OverlayUtil::is_floating(self.pm) {
            if self.input_has_curves {
                let mut noder = SimpleNoder::new();
                Noder::compute_path_nodes(&mut noder, seg_strings)?;
                Noder::get_noded_paths(&mut noder)?
            } else if Self::IS_NODING_VALIDATED {
                let mut noder = ValidatingNoder::new(MCIndexNoder::new());
                noder.compute_path_nodes(seg_strings)?;
                noder.get_noded_paths()?
            } else {
                let mut noder = MCIndexNoder::new();
                noder.compute_path_nodes(seg_strings)?;
                noder.get_noded_paths()?
            }
        } else {
            let pm = *self.pm.expect("non-floating precision model");
            let mut noder = SnapRoundingNoder::new(pm);
            noder.compute_path_nodes(seg_strings)?;
            noder.get_noded_paths()?
        };

        self.create_edges(noded_paths)
    }

    fn create_edges(&mut self, seg_strings: Vec<NodablePathItem>) -> GeosResult<Vec<Edge>> {
        let mut created_edges = Vec::with_capacity(seg_strings.len());

        for ss in seg_strings {
            let is_curved = ss.is_arc();
            let Some(pts) = ss.path_coordinates().map(Arc::clone) else {
                continue;
            };

            if Edge::is_collapsed(&pts) {
                continue;
            }

            let info_idx = ss.data().as_index().ok_or_else(|| {
                GeosError::assertion_failed("Missing EdgeSourceInfo index on noded path")
            })?;
            let info = self.edge_source_infos[info_idx];
            self.has_edges[info.index() as usize] = true;
            created_edges.push(Edge::new(pts, &info, is_curved));
        }

        Ok(created_edges)
    }

    fn create_edge_source_info_line(&mut self, index: u8) -> usize {
        let id = self.edge_source_infos.len();
        self.edge_source_infos.push(EdgeSourceInfo::new_line(index));
        id
    }

    fn create_edge_source_info_area(
        &mut self,
        index: u8,
        depth_delta: i32,
        is_hole: bool,
    ) -> usize {
        let id = self.edge_source_infos.len();
        self.edge_source_infos
            .push(EdgeSourceInfo::new_area(index, depth_delta, is_hole));
        id
    }

    fn add(&mut self, g: GeometryRef<'_>, geom_index: u8) -> GeosResult<()> {
        if g.is_empty() {
            return Ok(());
        }
        if self.is_clipped_completely(g.envelope_internal()) {
            return Ok(());
        }

        match g {
            GeometryRef::Polygon(p) => {
                self.add_polygon(SurfaceRef::Polygon(p), geom_index);
                Ok(())
            }
            GeometryRef::CurvePolygon(cp) => {
                self.add_polygon(SurfaceRef::CurvePolygon(cp), geom_index);
                Ok(())
            }
            GeometryRef::LineString(ls) => {
                self.add_simple_curve(SimpleCurveRef::LineString(ls), geom_index);
                Ok(())
            }
            GeometryRef::LinearRing(lr) => {
                self.add_simple_curve(SimpleCurveRef::LinearRing(lr), geom_index);
                Ok(())
            }
            GeometryRef::CircularString(cs) => {
                self.add_simple_curve(SimpleCurveRef::CircularString(cs), geom_index);
                Ok(())
            }
            GeometryRef::CompoundCurve(cc) => {
                self.add_compound_curve(cc, geom_index);
                Ok(())
            }
            GeometryRef::MultiLineString(_)
            | GeometryRef::MultiPolygon(_)
            | GeometryRef::MultiCurve(_)
            | GeometryRef::MultiSurface(_) => self.add_collection(g, geom_index),
            GeometryRef::GeometryCollection(_) => {
                self.add_geometry_collection(g, geom_index, g.dimension())
            }
            GeometryRef::Point(_) | GeometryRef::MultiPoint(_) => Ok(()),
        }
    }

    fn add_collection(&mut self, gc: GeometryRef<'_>, geom_index: u8) -> GeosResult<()> {
        for i in 0..gc.num_geometries() {
            if let Some(sub) = gc.geometry_n(i) {
                self.add(sub, geom_index)?;
            }
        }
        Ok(())
    }

    fn add_geometry_collection(
        &mut self,
        gc: GeometryRef<'_>,
        geom_index: u8,
        expected_dim: Dimension,
    ) -> GeosResult<()> {
        for i in 0..gc.num_geometries() {
            if let Some(sub) = gc.geometry_n(i) {
                if sub.dimension() != expected_dim {
                    return Err(GeosError::illegal_argument(
                        "Overlay input is mixed-dimension",
                    ));
                }
                self.add(sub, geom_index)?;
            }
        }
        Ok(())
    }

    fn add_polygon(&mut self, poly: SurfaceRef<'_>, geom_index: u8) {
        self.add_polygon_ring(poly.exterior_ring(), false, geom_index);
        for i in 0..poly.num_interior_rings() {
            if let Some(hole) = poly.interior_ring_n(i) {
                self.add_polygon_ring(hole, true, geom_index);
            }
        }
    }

    fn add_polygon_ring(&mut self, ring: CurveRef<'_>, is_hole: bool, geom_index: u8) {
        if ring.is_empty() || self.is_clipped_completely(ring.envelope_internal()) {
            return;
        }

        match ring {
            CurveRef::CompoundCurve(cc) => {
                let coords = cc.coordinates();
                let depth_delta = Self::compute_depth_delta(&coords, is_hole);
                let info_idx = self.create_edge_source_info_area(geom_index, depth_delta, is_hole);
                for section in cc.curves() {
                    if section.num_points() >= 2 {
                        match section {
                            SimpleCurve::CircularString(cs) => {
                                self.add_curved_edge(
                                    Arc::clone(cs.shared_coordinates()),
                                    cs.arcs().to_vec(),
                                    info_idx,
                                );
                            }
                            SimpleCurve::LineString(ls) => {
                                self.add_edge(Arc::clone(ls.shared_coordinates()), info_idx);
                            }
                            SimpleCurve::LinearRing(lr) => {
                                self.add_edge(Arc::clone(lr.shared_coordinates()), info_idx);
                            }
                        }
                    }
                }
            }
            CurveRef::LinearRing(lr) => {
                let depth_delta = Self::compute_depth_delta(lr.coordinates_ro(), is_hole);
                let info_idx = self.create_edge_source_info_area(geom_index, depth_delta, is_hole);
                let pts = self.clip_ring(lr.shared_coordinates(), lr.envelope_internal());
                if pts.len() >= 2 {
                    self.add_edge(pts, info_idx);
                }
            }
            CurveRef::LineString(ls) => {
                let depth_delta = Self::compute_depth_delta(ls.coordinates_ro(), is_hole);
                let info_idx = self.create_edge_source_info_area(geom_index, depth_delta, is_hole);
                let pts = self.clip_ring(ls.shared_coordinates(), ls.envelope_internal());
                if pts.len() >= 2 {
                    self.add_edge(pts, info_idx);
                }
            }
            CurveRef::CircularString(cs) => {
                let depth_delta = Self::compute_depth_delta(cs.coordinates_ro(), is_hole);
                let info_idx = self.create_edge_source_info_area(geom_index, depth_delta, is_hole);
                self.add_curved_edge(
                    Arc::clone(cs.shared_coordinates()),
                    cs.arcs().to_vec(),
                    info_idx,
                );
            }
        }
    }

    fn add_simple_curve(&mut self, curve: SimpleCurveRef<'_>, geom_index: u8) {
        if curve.is_empty() || self.is_clipped_completely(curve.envelope_internal()) {
            return;
        }

        match curve {
            SimpleCurveRef::CircularString(cs) => {
                self.add_curve(
                    Arc::clone(cs.shared_coordinates()),
                    cs.arcs().to_vec(),
                    geom_index,
                );
            }
            SimpleCurveRef::LineString(ls) => {
                self.add_linear_curve(ls.shared_coordinates(), ls.envelope_internal(), geom_index);
            }
            SimpleCurveRef::LinearRing(lr) => {
                self.add_linear_curve(lr.shared_coordinates(), lr.envelope_internal(), geom_index);
            }
        }
    }

    fn add_linear_curve(&mut self, pts: &Arc<CoordinateSequence>, env: &Envelope, geom_index: u8) {
        if self.is_to_be_limited(pts, env) {
            let limiter = self.limiter.expect("limiter present");
            let sections = limiter.limit(pts);
            for sec in sections {
                self.add_line(Arc::new(sec), geom_index);
            }
        } else {
            let pts_no_repeat = Self::remove_repeated_points(pts);
            self.add_line(pts_no_repeat, geom_index);
        }
    }

    fn add_compound_curve(&mut self, curve: &CompoundCurve, geom_index: u8) {
        for section in curve.curves() {
            self.add_simple_curve(section.as_ref(), geom_index);
        }
    }

    fn add_line(&mut self, pts: Arc<CoordinateSequence>, geom_index: u8) {
        if pts.len() < 2 {
            return;
        }
        let info_idx = self.create_edge_source_info_line(geom_index);
        self.add_edge(pts, info_idx);
    }

    fn add_curve(&mut self, pts: Arc<CoordinateSequence>, arcs: Vec<CircularArc>, geom_index: u8) {
        if pts.len() < 2 {
            return;
        }
        let info_idx = self.create_edge_source_info_line(geom_index);
        self.add_curved_edge(pts, arcs, info_idx);
    }

    fn add_edge(&mut self, cas: Arc<CoordinateSequence>, info_idx: usize) {
        let ss = NodedSegmentString::new(
            cas,
            self.input_has_z,
            self.input_has_m,
            ContextData::index(info_idx),
        );
        self.input_edges.push(NodablePathItem::Segment(ss));
    }

    fn add_curved_edge(
        &mut self,
        cas: Arc<CoordinateSequence>,
        arcs: Vec<CircularArc>,
        info_idx: usize,
    ) {
        let nas = NodableArcString::new(
            arcs,
            Some(cas),
            self.input_has_z,
            self.input_has_m,
            ContextData::index(info_idx),
        );
        self.input_edges.push(NodablePathItem::Arc(nas));
    }

    #[inline]
    fn is_clipped_completely(&self, env: &Envelope) -> bool {
        match self.clip_env {
            None => false,
            Some(clip_env) => clip_env.disjoint(env),
        }
    }

    fn clip_ring(&self, pts: &Arc<CoordinateSequence>, env: &Envelope) -> Arc<CoordinateSequence> {
        let Some(clipper) = self.clipper else {
            return Self::remove_repeated_points(pts);
        };
        let Some(clip_env) = self.clip_env else {
            return Self::remove_repeated_points(pts);
        };
        if clip_env.covers(env) || self.input_has_curves {
            return Self::remove_repeated_points(pts);
        }
        Arc::new(clipper.clip(pts))
    }

    fn remove_repeated_points(pts: &Arc<CoordinateSequence>) -> Arc<CoordinateSequence> {
        if pts.has_repeated_points() {
            Arc::new(RepeatedPointRemover::remove_repeated_points_seq(pts, 0.0))
        } else {
            Arc::clone(pts)
        }
    }

    /// Computes canonical ring depth delta (`+1` for CW shell / CCW hole, `-1` otherwise)
    /// (`EdgeNodingBuilder::computeDepthDelta`).
    pub fn compute_depth_delta(ring_coords: &CoordinateSequence, is_hole: bool) -> i32 {
        let is_ccw = Orientation::is_ccw(ring_coords);
        let is_oriented = if !is_hole { !is_ccw } else { is_ccw };
        if is_oriented {
            1
        } else {
            -1
        }
    }

    #[inline]
    fn is_to_be_limited(&self, pts: &CoordinateSequence, env: &Envelope) -> bool {
        if self.limiter.is_none() || pts.len() <= Self::MIN_LIMIT_PTS {
            return false;
        }
        if let Some(clip_env) = self.clip_env {
            if clip_env.covers(env) {
                return false;
            }
        }
        true
    }
}

/// Kept for type parity with `LineString`-based helpers if needed.
#[allow(dead_code)]
fn _assert_line_string_used(_: &LineString) {}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::GeometryFactory;

    #[test]
    fn edge_key_and_merger_combine_coincident_opposite_edges() {
        let seq_fwd = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(5.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
        ]));
        let seq_rev = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(5.0, 0.0),
            CoordinateXY::new(0.0, 0.0),
        ]));

        // Two opposite edges from the same polygon shell => depth delta cancels to 0 => DIM_COLLAPSE
        let e1 = Edge::new(
            Arc::clone(&seq_fwd),
            &EdgeSourceInfo::new_area(0, 1, false),
            false,
        );
        let e2 = Edge::new(
            Arc::clone(&seq_rev),
            &EdgeSourceInfo::new_area(0, 1, false),
            false,
        );
        assert_eq!(
            EdgeKey::from_edge(&e1).unwrap(),
            EdgeKey::from_edge(&e2).unwrap()
        );
        assert!(!e1.relative_direction(&e2));

        let merged = EdgeMerger::merge(vec![e1, e2]).unwrap();
        assert_eq!(merged.len(), 1);
        let lbl = merged[0].create_label();
        assert!(lbl.is_collapse(0));
        assert!(!lbl.is_hole(0));
        assert!(lbl.is_not_part(1));

        // Coincident edges from A (shell, delta +1) and B (shell, reversed, delta +1)
        let ea = Edge::new(seq_fwd, &EdgeSourceInfo::new_area(0, 1, false), false);
        let eb = Edge::new(seq_rev, &EdgeSourceInfo::new_area(1, 1, false), false);
        let merged_ab = EdgeMerger::merge(vec![ea, eb]).unwrap();
        assert_eq!(merged_ab.len(), 1);
        let lbl_ab = merged_ab[0].create_label();
        assert!(lbl_ab.is_boundary_both());
        assert!(lbl_ab.is_boundary_touch());
    }

    #[test]
    fn edge_noding_builder_nodes_overlapping_squares_and_rejects_mixed_gc() {
        let gf = GeometryFactory::new();
        let sq_a: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let sq_b: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 5.0),
                CoordinateXY::new(5.0, 15.0),
                CoordinateXY::new(15.0, 15.0),
                CoordinateXY::new(15.0, 5.0),
                CoordinateXY::new(5.0, 5.0),
            ]))
            .unwrap()
            .into();

        let mut builder = EdgeNodingBuilder::new(None, None);
        let edges = builder.build(&sq_a, Some(&sq_b)).unwrap();
        assert!(builder.has_edges_for(0));
        assert!(builder.has_edges_for(1));
        // Each ring splits at its start/end vertex plus the two crossings (5,10) and (10,5) => 3 + 3 = 6 edges
        assert_eq!(edges.len(), 6);

        // Mixed-dimension GeometryCollection must return IllegalArgument
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 1.0)).into();
        let mixed: Geometry = gf.create_geometry_collection(vec![sq_a.clone(), pt]).into();
        let mut builder_mixed = EdgeNodingBuilder::new(None, None);
        assert!(builder_mixed.build(&mixed, Some(&sq_b)).is_err());
    }
}
