//! Input geometry wrapper and segment strings for `RelateNG` matching GEOS 3.15.1:
//! - [`RelateSegmentMeta`] (safe `Copy` metadata attached to `RelateSegmentString`)
//! - [`RelateSegmentString`] (`RelateSegmentString.h/.cpp`)
//! - [`RelateGeometry`] (`RelateGeometry.h/.cpp`)

use std::collections::BTreeSet;
use std::fmt;
use std::sync::Arc;

use crate::core::{
    BoundaryNodeRule, CoordKey2D, CoordinateSequence, CoordinateXY, Dimension, Envelope, Length,
    Location, Orientation,
};
use crate::geom::{
    ComponentCoordinateExtracter, Geometry, GeometryLister, GeometryRef, GeometryTypeId,
    LineString, LinearRing, Point, PointExtracter, Polygon, RepeatedPointRemover,
};
use crate::noding::{ContextData, PathString, SegmentString};

use super::dimension_location::DimensionLocation;
use super::locator::{OwnedRelatePointLocatorCache, RelatePointLocator};
use super::node::{NodeSection, PolygonalId};
use super::topology_computer::TopologyGeometry;
use super::{GEOM_A, GEOM_B};

// ============================================================================
// RelateSegmentMeta & RelateSegmentString
// ============================================================================

/// Lightweight metadata describing the parent geometry and element of a
/// [`RelateSegmentString`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RelateSegmentMeta {
    /// `true` if this segment string belongs to geometry A (`GEOM_A`).
    pub is_a: bool,
    /// Dimension of the element (`Dimension::L` for lines, `Dimension::A` for polygon rings).
    pub dimension: Dimension,
    /// Geometry-local element identifier (shared across shell and holes of the same polygon).
    pub id: i32,
    /// Ring identifier (`0` for exterior shell, `>= 1` for hole, `-1` for line).
    pub ring_id: i32,
    /// Safe parent polygonal identifier (`Polygon` or enclosing `MultiPolygon`), if areal.
    pub parent_polygonal: Option<PolygonalId>,
}

/// Segment string extracted from an input geometry for `RelateNG` edge intersection
/// (`geos::operation::relateng::RelateSegmentString`).
#[derive(Debug, Clone)]
pub struct RelateSegmentString {
    seq: Arc<CoordinateSequence>,
    meta: RelateSegmentMeta,
    context: ContextData,
}

impl RelateSegmentString {
    /// Creates a `RelateSegmentString` representing a linear element
    /// (`RelateSegmentString::createLine`).
    pub fn create_line(pts: Arc<CoordinateSequence>, is_a: bool, element_id: i32) -> Self {
        Self::new(pts, is_a, Dimension::L, element_id, -1, None)
    }

    /// Creates a `RelateSegmentString` representing a polygon shell (`ring_id == 0`) or
    /// hole (`ring_id >= 1`) (`RelateSegmentString::createRing`).
    pub fn create_ring(
        pts: Arc<CoordinateSequence>,
        is_a: bool,
        element_id: i32,
        ring_id: i32,
        parent_polygonal: Option<PolygonalId>,
    ) -> Self {
        Self::new(
            pts,
            is_a,
            Dimension::A,
            element_id,
            ring_id,
            parent_polygonal,
        )
    }

    fn new(
        pts: Arc<CoordinateSequence>,
        is_a: bool,
        dimension: Dimension,
        id: i32,
        ring_id: i32,
        parent_polygonal: Option<PolygonalId>,
    ) -> Self {
        let meta = RelateSegmentMeta {
            is_a,
            dimension,
            id,
            ring_id,
            parent_polygonal,
        };
        let context = ContextData::new(meta);
        Self {
            seq: pts,
            meta,
            context,
        }
    }

    /// Returns `true` if this segment string belongs to geometry A (`GEOM_A`).
    #[inline]
    pub const fn is_a(&self) -> bool {
        self.meta.is_a
    }

    /// Returns the topological dimension (`Dimension::L` or `Dimension::A`).
    #[inline]
    pub const fn dimension(&self) -> Dimension {
        self.meta.dimension
    }

    /// Returns the geometry-local element identifier.
    #[inline]
    pub const fn id(&self) -> i32 {
        self.meta.id
    }

    /// Returns the ring identifier (`0` for shell, `>= 1` for hole, `-1` for line).
    #[inline]
    pub const fn ring_id(&self) -> i32 {
        self.meta.ring_id
    }

    /// Returns the parent polygonal identifier, if this segment string comes from a polygon ring.
    #[inline]
    pub const fn polygonal_id(&self) -> Option<PolygonalId> {
        self.meta.parent_polygonal
    }

    /// Returns the attached [`RelateSegmentMeta`].
    #[inline]
    pub const fn meta(&self) -> RelateSegmentMeta {
        self.meta
    }

    /// Builds a [`NodeSection`] at intersection coordinate `int_pt` on segment `seg_index`
    /// (`RelateSegmentString::createNodeSection`).
    #[inline]
    pub fn create_node_section(&self, seg_index: usize, int_pt: CoordinateXY) -> NodeSection {
        Self::create_node_section_from_seq(&self.seq, &self.meta, seg_index, int_pt)
    }

    /// Tests whether `seg_index` is the canonical half-closed containing segment for `pt`
    /// (`RelateSegmentString::isContainingSegment`).
    #[inline]
    pub fn is_containing_segment(&self, seg_index: usize, pt: &CoordinateXY) -> bool {
        Self::is_containing_segment_in_seq(&self.seq, seg_index, pt)
    }

    /// Builds a [`NodeSection`] directly from a coordinate sequence and [`RelateSegmentMeta`].
    pub fn create_node_section_from_seq(
        seq: &CoordinateSequence,
        meta: &RelateSegmentMeta,
        seg_index: usize,
        int_pt: CoordinateXY,
    ) -> NodeSection {
        let c0 = seq.get_xy(seg_index);
        let c1 = seq.get_xy(seg_index + 1);
        let is_node_at_vertex = int_pt.equals_2d(&c0) || int_pt.equals_2d(&c1);
        let prev = Self::prev_vertex_in_seq(seq, seg_index, &int_pt);
        let next = Self::next_vertex_in_seq(seq, seg_index, &int_pt);
        NodeSection::new(
            meta.is_a,
            meta.dimension,
            meta.id,
            meta.ring_id,
            meta.parent_polygonal,
            is_node_at_vertex,
            prev,
            int_pt,
            next,
        )
    }

    /// Tests whether segment `seg_index` in `seq` is the canonical containing segment for `pt`.
    pub fn is_containing_segment_in_seq(
        seq: &CoordinateSequence,
        seg_index: usize,
        pt: &CoordinateXY,
    ) -> bool {
        // Intersection is at segment start vertex - process it
        let c0 = seq.get_xy(seg_index);
        if pt.equals_2d(&c0) {
            return true;
        }
        let c1 = seq.get_xy(seg_index + 1);
        if pt.equals_2d(&c1) {
            let is_final_segment = seg_index + 2 == seq.len();
            let is_closed = Self::seq_is_closed(seq);
            if is_closed || !is_final_segment {
                return false;
            }
            // For final segment of an open line, process intersections with final endpoint
            return true;
        }
        // Intersection is interior - process it
        true
    }

    fn prev_vertex_in_seq(
        seq: &CoordinateSequence,
        seg_index: usize,
        pt: &CoordinateXY,
    ) -> Option<CoordinateXY> {
        let seg_start = seq.get_xy(seg_index);
        if !seg_start.equals_2d(pt) {
            return Some(seg_start);
        }
        // pt is at segment start, so get previous vertex
        if seg_index > 0 {
            return Some(seq.get_xy(seg_index - 1));
        }
        if Self::seq_is_closed(seq) && seq.len() >= 2 {
            // SegmentString::prevInRing(0) == coord[len - 2]
            return Some(seq.get_xy(seq.len() - 2));
        }
        None
    }

    fn next_vertex_in_seq(
        seq: &CoordinateSequence,
        seg_index: usize,
        pt: &CoordinateXY,
    ) -> Option<CoordinateXY> {
        let seg_end = seq.get_xy(seg_index + 1);
        if !seg_end.equals_2d(pt) {
            return Some(seg_end);
        }
        // pt is at seg end, so get next vertex
        if seg_index + 2 < seq.len() {
            return Some(seq.get_xy(seg_index + 2));
        }
        if Self::seq_is_closed(seq) && seq.len() >= 2 {
            // SegmentString::nextInRing(seg_index + 1)
            let mut next_idx = seg_index + 2;
            if next_idx > seq.len() - 1 {
                next_idx = 1;
            }
            return Some(seq.get_xy(next_idx));
        }
        None
    }

    #[inline]
    fn seq_is_closed(seq: &CoordinateSequence) -> bool {
        !seq.is_empty() && seq.front_xy() == seq.back_xy()
    }
}

impl PathString for RelateSegmentString {
    #[inline]
    fn get_size(&self) -> usize {
        self.seq.len().saturating_sub(1)
    }

    #[inline]
    fn length(&self) -> f64 {
        Length::of_line(&self.seq)
    }

    #[inline]
    fn data(&self) -> &ContextData {
        &self.context
    }

    #[inline]
    fn set_data(&mut self, data: ContextData) {
        self.context = data;
    }

    #[inline]
    fn path_coordinates(&self) -> Option<&Arc<CoordinateSequence>> {
        Some(&self.seq)
    }
}

impl SegmentString for RelateSegmentString {
    #[inline]
    fn coordinates(&self) -> &Arc<CoordinateSequence> {
        &self.seq
    }

    #[inline]
    fn set_coordinates(&mut self, new_seq: Arc<CoordinateSequence>) {
        self.seq = new_seq;
    }
}

// ============================================================================
// RelateGeometry
// ============================================================================

/// Owned, `'static` cache of prepared [`RelateGeometry`] spatial indexes and metadata.
#[derive(Debug, Clone)]
pub(crate) struct OwnedRelateGeometryCache {
    geom_env: Envelope,
    geom_dim: Dimension,
    is_line_zero_len: bool,
    is_geom_empty: bool,
    has_points: bool,
    has_lines: bool,
    has_areas: bool,
    unique_points: Option<BTreeSet<CoordKey2D>>,
    locator: Option<OwnedRelatePointLocatorCache>,
    seg_string_perm_store: Option<Vec<RelateSegmentString>>,
}

/// Wraps an input geometry for `RelateNG`, caching dimension metadata, unique points,
/// [`RelatePointLocator`], and (in prepared mode) conditioned segment strings
/// (`geos::operation::relateng::RelateGeometry`).
#[derive(Debug, Clone)]
pub struct RelateGeometry<'a> {
    geom: GeometryRef<'a>,
    is_prepared: bool,
    geom_env: Envelope,
    boundary_node_rule: BoundaryNodeRule,
    geom_dim: Dimension,
    is_line_zero_len: bool,
    is_geom_empty: bool,

    unique_points: Option<BTreeSet<CoordKey2D>>,
    locator: Option<RelatePointLocator<'a>>,
    has_points: bool,
    has_lines: bool,
    has_areas: bool,

    /// Cached conditioned segment strings for prepared geometry A when extracted without an envelope.
    seg_string_perm_store: Option<Vec<RelateSegmentString>>,
}

impl<'a> RelateGeometry<'a> {
    /// Selector constant identifying input geometry A.
    pub const GEOM_A: bool = GEOM_A;
    /// Selector constant identifying input geometry B.
    pub const GEOM_B: bool = GEOM_B;

    /// Wraps `input` in non-prepared mode with the default Mod-2 [`BoundaryNodeRule`].
    #[inline]
    pub fn new(input: &'a Geometry) -> Self {
        Self::with_options(input.as_ref(), false, BoundaryNodeRule::mod2())
    }

    /// Wraps `input` in non-prepared mode with `bn_rule`.
    #[inline]
    pub fn with_rule(input: GeometryRef<'a>, bn_rule: BoundaryNodeRule) -> Self {
        Self::with_options(input, false, bn_rule)
    }

    /// Wraps `input` with explicit prepared mode and [`BoundaryNodeRule`].
    pub fn with_options(
        input: GeometryRef<'a>,
        is_prepared: bool,
        bn_rule: BoundaryNodeRule,
    ) -> Self {
        let geom_dim = input.dimension();
        let is_geom_empty = input.is_empty();
        let is_line_zero_len = if geom_dim == Dimension::L {
            Self::is_zero_length(input)
        } else {
            false
        };
        let mut rg = Self {
            geom: input,
            is_prepared,
            geom_env: *input.envelope_internal(),
            boundary_node_rule: bn_rule,
            geom_dim,
            is_line_zero_len,
            is_geom_empty,
            unique_points: None,
            locator: None,
            has_points: false,
            has_lines: false,
            has_areas: false,
            seg_string_perm_store: None,
        };
        rg.analyze_dimensions();
        rg
    }

    /// Moves all cached prepared state out of `self` in O(1).
    pub(crate) fn into_owned_cache(self) -> OwnedRelateGeometryCache {
        OwnedRelateGeometryCache {
            geom_env: self.geom_env,
            geom_dim: self.geom_dim,
            is_line_zero_len: self.is_line_zero_len,
            is_geom_empty: self.is_geom_empty,
            has_points: self.has_points,
            has_lines: self.has_lines,
            has_areas: self.has_areas,
            unique_points: self.unique_points,
            locator: self.locator.map(RelatePointLocator::into_owned_cache),
            seg_string_perm_store: self.seg_string_perm_store,
        }
    }

    /// Clones all cached prepared state out of `self`.
    pub(crate) fn to_owned_cache(&self) -> OwnedRelateGeometryCache {
        OwnedRelateGeometryCache {
            geom_env: self.geom_env,
            geom_dim: self.geom_dim,
            is_line_zero_len: self.is_line_zero_len,
            is_geom_empty: self.is_geom_empty,
            has_points: self.has_points,
            has_lines: self.has_lines,
            has_areas: self.has_areas,
            unique_points: self.unique_points.clone(),
            locator: self
                .locator
                .as_ref()
                .map(RelatePointLocator::to_owned_cache),
            seg_string_perm_store: self.seg_string_perm_store.clone(),
        }
    }

    /// Reconstructs a prepared `RelateGeometry` from a persisted [`OwnedRelateGeometryCache`].
    pub(crate) fn from_owned_cache(
        input: GeometryRef<'a>,
        is_prepared: bool,
        bn_rule: BoundaryNodeRule,
        cache: OwnedRelateGeometryCache,
    ) -> Self {
        Self {
            geom: input,
            is_prepared,
            geom_env: cache.geom_env,
            boundary_node_rule: bn_rule,
            geom_dim: cache.geom_dim,
            is_line_zero_len: cache.is_line_zero_len,
            is_geom_empty: cache.is_geom_empty,
            unique_points: cache.unique_points,
            locator: cache
                .locator
                .map(|lc| RelatePointLocator::from_owned_cache(input, is_prepared, bn_rule, lc)),
            has_points: cache.has_points,
            has_lines: cache.has_lines,
            has_areas: cache.has_areas,
            seg_string_perm_store: cache.seg_string_perm_store,
        }
    }

    /// Returns `"A"` for `GEOM_A` and `"B"` for `GEOM_B` (`RelateGeometry::name`).
    #[inline]
    pub const fn name(is_a: bool) -> &'static str {
        if is_a {
            "A"
        } else {
            "B"
        }
    }

    /// Returns the underlying borrowed geometry reference.
    #[inline]
    pub const fn geometry(&self) -> GeometryRef<'a> {
        self.geom
    }

    /// Returns `true` if this wrapper was constructed in prepared mode.
    #[inline]
    pub const fn is_prepared(&self) -> bool {
        self.is_prepared
    }

    /// Returns the cached bounding [`Envelope`] of the input geometry.
    #[inline]
    pub const fn envelope(&self) -> &Envelope {
        &self.geom_env
    }

    /// Returns the declared topological dimension of the geometry (`RelateGeometry::getDimension`).
    #[inline]
    pub const fn get_dimension(&self) -> Dimension {
        self.geom_dim
    }

    /// Returns `true` if the geometry contains at least one non-empty element of dimension `dim`.
    #[inline]
    pub const fn has_dimension(&self, dim: Dimension) -> bool {
        match dim {
            Dimension::P => self.has_points,
            Dimension::L => self.has_lines,
            Dimension::A => self.has_areas,
            _ => false,
        }
    }

    /// Returns `true` if the geometry contains both non-empty area and linear elements.
    #[inline]
    pub const fn has_area_and_line(&self) -> bool {
        self.has_areas && self.has_lines
    }

    /// Returns the actual non-empty dimension of the geometry, treating zero-length
    /// `LineString`s as `Dimension::P` (`RelateGeometry::getDimensionReal`).
    #[inline]
    pub const fn get_dimension_real(&self) -> Dimension {
        if self.is_geom_empty {
            return Dimension::False;
        }
        if matches!(self.geom_dim, Dimension::L) && self.is_line_zero_len {
            return Dimension::P;
        }
        if self.has_areas {
            return Dimension::A;
        }
        if self.has_lines {
            return Dimension::L;
        }
        Dimension::P
    }

    /// Returns `true` if the geometry has any linear or areal edges (`RelateGeometry::hasEdges`).
    #[inline]
    pub const fn has_edges(&self) -> bool {
        self.has_lines || self.has_areas
    }

    /// Tests whether `node_pt` lies in the interior of an area component of this geometry
    /// (`RelateGeometry::isNodeInArea`).
    #[inline]
    pub fn is_node_in_area(
        &mut self,
        node_pt: &CoordinateXY,
        parent_polygonal: Option<PolygonalId>,
    ) -> bool {
        self.get_locator()
            .locate_node_with_dim(node_pt, parent_polygonal)
            == DimensionLocation::AreaInterior
    }

    /// Locates a line endpoint `p` of this geometry as a [`DimensionLocation`]
    /// (`RelateGeometry::locateLineEndWithDim`).
    #[inline]
    pub fn locate_line_end_with_dim(&mut self, p: &CoordinateXY) -> DimensionLocation {
        self.get_locator().locate_line_end_with_dim(p)
    }

    /// Locates a vertex of a polygon of this geometry (`RelateGeometry::locateAreaVertex`).
    #[inline]
    pub fn locate_area_vertex(&mut self, pt: &CoordinateXY) -> Location {
        // Can pass None because the point is an exact vertex on the boundary of its polygon
        self.locate_node(pt, None)
    }

    /// Locates a node coordinate on this geometry (`RelateGeometry::locateNode`).
    #[inline]
    pub fn locate_node(
        &mut self,
        pt: &CoordinateXY,
        parent_polygonal: Option<PolygonalId>,
    ) -> Location {
        self.get_locator().locate_node(pt, parent_polygonal)
    }

    /// Locates an arbitrary point on this geometry with dimension information
    /// (`RelateGeometry::locateWithDim`).
    #[inline]
    pub fn locate_with_dim(&mut self, pt: &CoordinateXY) -> DimensionLocation {
        self.get_locator().locate_with_dim(pt)
    }

    /// Indicates whether this geometry requires self-noding for predicates that need it
    /// (`RelateGeometry::isSelfNodingRequired`).
    pub fn is_self_noding_required(&self) -> bool {
        if !self.has_edges() {
            return false;
        }
        if Self::is_single_polygon_no_holes(self.geom) {
            return false;
        }
        true
    }

    /// Returns `true` if this geometry is a `Polygon` or `MultiPolygon`
    /// (`RelateGeometry::isPolygonal`).
    #[inline]
    pub const fn is_polygonal(&self) -> bool {
        matches!(
            self.geom.geometry_type_id(),
            GeometryTypeId::Polygon | GeometryTypeId::MultiPolygon
        )
    }

    /// Returns `true` if the input geometry is empty (`RelateGeometry::isEmpty`).
    #[inline]
    pub const fn is_empty(&self) -> bool {
        self.is_geom_empty
    }

    /// Returns `true` if this geometry's linear elements have a non-empty boundary
    /// (`RelateGeometry::hasBoundary`).
    #[inline]
    pub fn has_boundary(&mut self) -> bool {
        self.get_locator().has_boundary()
    }

    /// Returns the cached set of unique 2D coordinates of this geometry (used in P/P evaluation)
    /// (`RelateGeometry::getUniquePoints`).
    pub fn get_unique_points(&mut self) -> &BTreeSet<CoordKey2D> {
        let geom = self.geom;
        self.unique_points
            .get_or_insert_with(|| Self::create_unique_points(geom))
    }

    /// Returns all effective `Point` elements not covered by higher-dimension components
    /// (`RelateGeometry::getEffectivePoints`).
    pub fn get_effective_points(&mut self) -> Vec<&'a Point> {
        let pt_list_all = PointExtracter::extract(self.geom);
        if self.get_dimension_real() <= Dimension::P {
            return pt_list_all;
        }
        let mut pt_list = Vec::new();
        for p in pt_list_all {
            if let Some(coord) = p.coordinate() {
                let loc_dim = self.locate_with_dim(&coord);
                if loc_dim.dimension() == Dimension::P {
                    pt_list.push(p);
                }
            }
        }
        pt_list
    }

    /// Extracts [`RelateSegmentString`]s intersecting `env` (or all edges when `env` is `None`)
    /// (`RelateGeometry::extractSegmentStrings`).
    pub fn extract_segment_strings(
        &mut self,
        is_a: bool,
        env: Option<&Envelope>,
    ) -> Vec<RelateSegmentString> {
        if is_a && self.is_prepared && env.is_none() {
            if let Some(cached) = &self.seg_string_perm_store {
                return cached.clone();
            }
            let mut seg_strings = Vec::new();
            let mut element_id = 0i32;
            let mut next_poly_id = 0usize;
            Self::extract_segment_strings_rec(
                is_a,
                None,
                self.geom,
                &mut element_id,
                &mut next_poly_id,
                &mut seg_strings,
            );
            self.seg_string_perm_store = Some(seg_strings.clone());
            return seg_strings;
        }

        let mut seg_strings = Vec::new();
        let mut element_id = 0i32;
        let mut next_poly_id = 0usize;
        Self::extract_segment_strings_rec(
            is_a,
            env,
            self.geom,
            &mut element_id,
            &mut next_poly_id,
            &mut seg_strings,
        );
        seg_strings
    }

    // ------------------------------------------------------------------------
    // Private helpers
    // ------------------------------------------------------------------------

    fn analyze_dimensions(&mut self) {
        if self.is_geom_empty {
            return;
        }
        match self.geom.geometry_type_id() {
            GeometryTypeId::Point | GeometryTypeId::MultiPoint => {
                self.has_points = true;
                self.geom_dim = Dimension::P;
                return;
            }
            GeometryTypeId::LineString
            | GeometryTypeId::LinearRing
            | GeometryTypeId::MultiLineString => {
                self.has_lines = true;
                self.geom_dim = Dimension::L;
                return;
            }
            GeometryTypeId::Polygon | GeometryTypeId::MultiPolygon => {
                self.has_areas = true;
                self.geom_dim = Dimension::A;
                return;
            }
            _ => {}
        }

        // Analyze a (possibly mixed-type) collection
        let mut elems = Vec::new();
        GeometryLister::list(self.geom, &mut elems);
        for elem in elems {
            if elem.is_empty() {
                continue;
            }
            match elem.geometry_type_id() {
                GeometryTypeId::Point => {
                    self.has_points = true;
                    if self.geom_dim < Dimension::P {
                        self.geom_dim = Dimension::P;
                    }
                }
                GeometryTypeId::LineString | GeometryTypeId::LinearRing => {
                    self.has_lines = true;
                    if self.geom_dim < Dimension::L {
                        self.geom_dim = Dimension::L;
                    }
                }
                GeometryTypeId::Polygon => {
                    self.has_areas = true;
                    if self.geom_dim < Dimension::A {
                        self.geom_dim = Dimension::A;
                    }
                }
                _ => {}
            }
        }
    }

    fn is_zero_length(geom: GeometryRef<'_>) -> bool {
        let mut elems = Vec::new();
        GeometryLister::list(geom, &mut elems);
        for elem in elems {
            let line = match elem {
                GeometryRef::LineString(ls) => ls,
                GeometryRef::LinearRing(lr) => lr.as_line_string(),
                _ => continue,
            };
            if !Self::is_zero_length_line(line) {
                return false;
            }
        }
        true
    }

    fn is_zero_length_line(line: &LineString) -> bool {
        let cs = line.coordinates_ro();
        if cs.len() >= 2 {
            let p0 = cs.get_xy(0);
            for i in 1..cs.len() {
                if !p0.equals_2d(&cs.get_xy(i)) {
                    return false;
                }
            }
        }
        true
    }

    fn is_single_polygon_no_holes(geom: GeometryRef<'_>) -> bool {
        if !geom.is_dimension_strict(Dimension::A) {
            return false;
        }
        let ngeom = geom.num_geometries();
        if ngeom > 1 {
            return false;
        }
        if ngeom == 0 {
            return true;
        }
        let Some(g0) = geom.geometry_n(0) else {
            return true;
        };
        if g0.is_collection() {
            return Self::is_single_polygon_no_holes(g0);
        }
        match g0 {
            GeometryRef::Polygon(poly) => poly.num_interior_rings() == 0,
            GeometryRef::CurvePolygon(cp) => cp.num_interior_rings() == 0,
            _ => false,
        }
    }

    #[inline]
    fn get_locator(&mut self) -> &mut RelatePointLocator<'a> {
        let geom = self.geom;
        let is_prepared = self.is_prepared;
        let rule = self.boundary_node_rule;
        self.locator
            .get_or_insert_with(|| RelatePointLocator::with_options(geom, is_prepared, rule))
    }

    fn create_unique_points(geom: GeometryRef<'_>) -> BTreeSet<CoordKey2D> {
        let mut pts = Vec::new();
        ComponentCoordinateExtracter::get_coordinates(geom, &mut pts);
        pts.into_iter()
            .map(|c| CoordKey2D::from_coord(&c))
            .collect()
    }

    /// Recursively extracts conditioned [`RelateSegmentString`]s while assigning
    /// [`PolygonalId`]s in the exact same preorder as [`RelatePointLocator`].
    fn extract_segment_strings_rec(
        is_a: bool,
        env: Option<&Envelope>,
        geom: GeometryRef<'_>,
        element_id: &mut i32,
        next_poly_id: &mut usize,
        seg_strings: &mut Vec<RelateSegmentString>,
    ) {
        if geom.is_empty() {
            return;
        }
        match geom {
            GeometryRef::MultiPolygon(mp) => {
                // MultiPolygon gets a single PolygonalId matching RelatePointLocator::polygons
                let poly_id = PolygonalId(*next_poly_id);
                *next_poly_id += 1;
                for poly in mp.geometries() {
                    Self::extract_polygon(is_a, poly, poly_id, env, element_id, seg_strings);
                }
            }
            GeometryRef::Polygon(poly) => {
                let poly_id = PolygonalId(*next_poly_id);
                *next_poly_id += 1;
                Self::extract_polygon(is_a, poly, poly_id, env, element_id, seg_strings);
            }
            GeometryRef::LineString(ls) => {
                Self::extract_line(is_a, ls, env, element_id, seg_strings);
            }
            GeometryRef::LinearRing(lr) => {
                Self::extract_line(is_a, lr.as_line_string(), env, element_id, seg_strings);
            }
            GeometryRef::MultiLineString(mls) => {
                for ls in mls.geometries() {
                    Self::extract_line(is_a, ls, env, element_id, seg_strings);
                }
            }
            GeometryRef::GeometryCollection(gc) => {
                for sub in gc.geometries() {
                    Self::extract_segment_strings_rec(
                        is_a,
                        env,
                        sub.as_ref(),
                        element_id,
                        next_poly_id,
                        seg_strings,
                    );
                }
            }
            _ => {}
        }
    }

    fn extract_line(
        is_a: bool,
        line: &LineString,
        env: Option<&Envelope>,
        element_id: &mut i32,
        seg_strings: &mut Vec<RelateSegmentString>,
    ) {
        if line.is_empty() {
            return;
        }
        if env.is_some_and(|e| !e.intersects(line.envelope_internal())) {
            return;
        }
        *element_id += 1;
        let cs = Self::remove_repeated(line.shared_coordinates());
        seg_strings.push(RelateSegmentString::create_line(cs, is_a, *element_id));
    }

    fn extract_polygon(
        is_a: bool,
        poly: &Polygon,
        parent_poly: PolygonalId,
        env: Option<&Envelope>,
        element_id: &mut i32,
        seg_strings: &mut Vec<RelateSegmentString>,
    ) {
        if poly.is_empty() {
            return;
        }
        if env.is_some_and(|e| !e.intersects(poly.envelope_internal())) {
            return;
        }
        *element_id += 1;
        let eid = *element_id;
        Self::extract_ring_to_segment_string(
            is_a,
            poly.exterior_ring(),
            eid,
            0,
            env,
            parent_poly,
            seg_strings,
        );
        for (i, hole) in poly.interior_rings().iter().enumerate() {
            Self::extract_ring_to_segment_string(
                is_a,
                hole,
                eid,
                (i + 1) as i32,
                env,
                parent_poly,
                seg_strings,
            );
        }
    }

    fn extract_ring_to_segment_string(
        is_a: bool,
        ring: &LinearRing,
        element_id: i32,
        ring_id: i32,
        env: Option<&Envelope>,
        parent_poly: PolygonalId,
        seg_strings: &mut Vec<RelateSegmentString>,
    ) {
        if ring.is_empty() {
            return;
        }
        if env.is_some_and(|e| !e.intersects(ring.envelope_internal())) {
            return;
        }
        let require_cw = ring_id == 0;
        let cs = Self::orient_and_remove_repeated(ring.shared_coordinates(), require_cw);
        seg_strings.push(RelateSegmentString::create_ring(
            cs,
            is_a,
            element_id,
            ring_id,
            Some(parent_poly),
        ));
    }

    fn orient_and_remove_repeated(
        seq: &Arc<CoordinateSequence>,
        orient_cw: bool,
    ) -> Arc<CoordinateSequence> {
        let is_flipped = orient_cw == Orientation::is_ccw(seq);
        let has_repeated = seq.has_repeated_points();
        if !is_flipped && !has_repeated {
            return Arc::clone(seq);
        }
        let mut out = if has_repeated {
            RepeatedPointRemover::remove_repeated_points_seq(seq, 0.0)
        } else {
            (**seq).clone()
        };
        if is_flipped {
            out.reverse();
        }
        Arc::new(out)
    }

    fn remove_repeated(seq: &Arc<CoordinateSequence>) -> Arc<CoordinateSequence> {
        if !seq.has_repeated_points() {
            return Arc::clone(seq);
        }
        Arc::new(RepeatedPointRemover::remove_repeated_points_seq(seq, 0.0))
    }
}

impl TopologyGeometry for RelateGeometry<'_> {
    type PolygonalId = PolygonalId;

    #[inline]
    fn dimension(&self) -> Dimension {
        self.get_dimension()
    }

    #[inline]
    fn dimension_real(&self) -> Dimension {
        self.get_dimension_real()
    }

    #[inline]
    fn has_boundary(&mut self) -> bool {
        RelateGeometry::has_boundary(self)
    }

    #[inline]
    fn is_empty(&self) -> bool {
        RelateGeometry::is_empty(self)
    }

    #[inline]
    fn is_self_noding_required(&self) -> bool {
        RelateGeometry::is_self_noding_required(self)
    }

    #[inline]
    fn locate_node(
        &mut self,
        pt: &CoordinateXY,
        parent_polygonal: Option<Self::PolygonalId>,
    ) -> Location {
        RelateGeometry::locate_node(self, pt, parent_polygonal)
    }

    #[inline]
    fn is_node_in_area(
        &mut self,
        node_pt: &CoordinateXY,
        parent_polygonal: Option<Self::PolygonalId>,
    ) -> bool {
        RelateGeometry::is_node_in_area(self, node_pt, parent_polygonal)
    }
}

impl fmt::Display for RelateGeometry<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "RelateGeometry({}, dim={})",
            self.geom.geometry_type(),
            self.geom_dim
        )
    }
}

/// Lifetime-erasing adapter allowing two [`RelateGeometry`] values with distinct
/// lifetimes (`'a` for prepared geometry A and `'b` for transient query geometry B)
/// to be passed together to [`super::topology_computer::TopologyComputer`].
pub(crate) struct DynTopologyGeometry<'r>(
    pub(crate) &'r mut dyn TopologyGeometry<PolygonalId = PolygonalId>,
);

impl TopologyGeometry for DynTopologyGeometry<'_> {
    type PolygonalId = PolygonalId;

    #[inline]
    fn dimension(&self) -> Dimension {
        self.0.dimension()
    }

    #[inline]
    fn dimension_real(&self) -> Dimension {
        self.0.dimension_real()
    }

    #[inline]
    fn has_boundary(&mut self) -> bool {
        self.0.has_boundary()
    }

    #[inline]
    fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    #[inline]
    fn is_self_noding_required(&self) -> bool {
        self.0.is_self_noding_required()
    }

    #[inline]
    fn locate_node(
        &mut self,
        pt: &CoordinateXY,
        parent_polygonal: Option<Self::PolygonalId>,
    ) -> Location {
        self.0.locate_node(pt, parent_polygonal)
    }

    #[inline]
    fn is_node_in_area(
        &mut self,
        node_pt: &CoordinateXY,
        parent_polygonal: Option<Self::PolygonalId>,
    ) -> bool {
        self.0.is_node_in_area(node_pt, parent_polygonal)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::GeometryFactory;

    #[test]
    fn zero_length_line_has_real_dimension_point() {
        let gf = GeometryFactory::new();
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 5.0),
                CoordinateXY::new(5.0, 5.0),
            ]))
            .unwrap()
            .into();
        let rg = RelateGeometry::new(&line);
        assert_eq!(rg.get_dimension(), Dimension::L);
        assert_eq!(rg.get_dimension_real(), Dimension::P);
    }

    #[test]
    fn single_polygon_without_holes_skips_self_noding() {
        let gf = GeometryFactory::new();
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(2.0, 4.0),
                CoordinateXY::new(4.0, 4.0),
                CoordinateXY::new(4.0, 2.0),
                CoordinateXY::new(2.0, 2.0),
            ]))
            .unwrap();

        let simple_poly: Geometry = gf.create_polygon_shell(shell.clone()).unwrap().into();
        let holed_poly: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();

        assert!(!RelateGeometry::new(&simple_poly).is_self_noding_required());
        assert!(RelateGeometry::new(&holed_poly).is_self_noding_required());
    }

    #[test]
    fn segment_string_containing_segment_and_node_section() {
        // Open 3-point polyline: (0,0) -> (5,0) -> (10,0)
        let open_seq = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(5.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
        ]));
        let ss = RelateSegmentString::create_line(open_seq, GEOM_A, 1);

        // Start vertex (0,0) belongs to seg 0
        assert!(ss.is_containing_segment(0, &CoordinateXY::new(0.0, 0.0)));
        // Shared vertex (5,0) belongs to seg 1, NOT seg 0
        assert!(!ss.is_containing_segment(0, &CoordinateXY::new(5.0, 0.0)));
        assert!(ss.is_containing_segment(1, &CoordinateXY::new(5.0, 0.0)));
        // Final endpoint (10,0) belongs to seg 1
        assert!(ss.is_containing_segment(1, &CoordinateXY::new(10.0, 0.0)));

        let ns_start = ss.create_node_section(0, CoordinateXY::new(0.0, 0.0));
        assert_eq!(ns_start.get_vertex(0), None);
        assert_eq!(ns_start.get_vertex(1), Some(CoordinateXY::new(5.0, 0.0)));
        assert!(ns_start.is_node_at_vertex());

        let ns_mid = ss.create_node_section(0, CoordinateXY::new(2.5, 0.0));
        assert_eq!(ns_mid.get_vertex(0), Some(CoordinateXY::new(0.0, 0.0)));
        assert_eq!(ns_mid.get_vertex(1), Some(CoordinateXY::new(5.0, 0.0)));
        assert!(ns_mid.is_proper());

        let ns_end = ss.create_node_section(1, CoordinateXY::new(10.0, 0.0));
        assert_eq!(ns_end.get_vertex(0), Some(CoordinateXY::new(5.0, 0.0)));
        assert_eq!(ns_end.get_vertex(1), None);
    }

    #[test]
    fn polygon_ring_extraction_orients_shell_cw_and_hole_ccw() {
        let gf = GeometryFactory::new();
        // CCW shell (will be flipped to CW)
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        // CW hole (will be flipped to CCW)
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(2.0, 4.0),
                CoordinateXY::new(4.0, 4.0),
                CoordinateXY::new(4.0, 2.0),
                CoordinateXY::new(2.0, 2.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();
        let mut rg = RelateGeometry::new(&poly);
        let segs = rg.extract_segment_strings(GEOM_A, None);
        assert_eq!(segs.len(), 2);
        // Shell is CW (not CCW)
        assert!(!Orientation::is_ccw(segs[0].coordinates()));
        // Hole is CCW
        assert!(Orientation::is_ccw(segs[1].coordinates()));
        assert_eq!(segs[0].polygonal_id(), Some(PolygonalId(0)));
        assert_eq!(segs[1].polygonal_id(), Some(PolygonalId(0)));
        assert_eq!(segs[0].id(), segs[1].id());
        assert_eq!(segs[0].ring_id(), 0);
        assert_eq!(segs[1].ring_id(), 1);
    }
}
