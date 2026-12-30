//! Point location, linear boundary analysis, and adjacent-edge union semantics for `RelateNG`
//! matching GEOS 3.15.1:
//! - [`LineStringExtracter`] (`LineStringExtracter.h/.cpp`)
//! - [`LinearBoundary`] (`LinearBoundary.h/.cpp`)
//! - [`AdjacentEdgeLocator`] (`AdjacentEdgeLocator.h/.cpp`)
//! - [`RelatePointLocator`] (`RelatePointLocator.h/.cpp`)

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use crate::algorithm::{
    IndexedPointInAreaLocator, PointLocation, PointOnGeometryLocator, SimplePointInAreaLocator,
};
use crate::core::{
    BoundaryNodeRule, CoordKey2D, CoordinateSequence, CoordinateXY, Dimension, Location,
    Orientation,
};
use crate::geom::{
    Geometry, GeometryRef, GeometryTypeId, LineString, LinearRing, Point, RepeatedPointRemover,
};

use super::dimension_location::DimensionLocation;
use super::node::{NodeSection, NodeSections, PolygonalId};

// ============================================================================
// LineStringExtracter
// ============================================================================

/// Extracts `LineString` elements from a geometry (`geos::operation::relateng::LineStringExtracter`).
pub struct LineStringExtracter;

impl LineStringExtracter {
    /// Appends all `LineString` elements in `geom` into `lines`.
    ///
    /// Matches GEOS `LineStringExtracter::getLines`: extracts `LineString` elements directly
    /// and recurses through collections, skipping non-`LineString` atomic elements.
    pub fn get_lines<'a>(geom: GeometryRef<'a>, lines: &mut Vec<&'a LineString>) {
        match geom {
            GeometryRef::LineString(ls) => lines.push(ls),
            GeometryRef::MultiLineString(mls) => {
                for ls in mls.geometries() {
                    lines.push(ls);
                }
            }
            GeometryRef::GeometryCollection(gc) => {
                for sub in gc.geometries() {
                    Self::get_lines(sub.as_ref(), lines);
                }
            }
            _ => {}
        }
    }

    /// Returns all `LineString` elements in `geom`.
    pub fn extract<'a>(geom: GeometryRef<'a>) -> Vec<&'a LineString> {
        let mut lines = Vec::new();
        Self::get_lines(geom, &mut lines);
        lines
    }
}

// ============================================================================
// LinearBoundary
// ============================================================================

/// Determines boundary points of a collection of [`LineString`]s under a
/// [`BoundaryNodeRule`] (`geos::operation::relateng::LinearBoundary`).
#[derive(Debug, Clone)]
pub struct LinearBoundary {
    vertex_degree: BTreeMap<CoordKey2D, i32>,
    has_boundary: bool,
    boundary_node_rule: BoundaryNodeRule,
}

impl LinearBoundary {
    /// Builds a `LinearBoundary` over `lines` using `bn_rule`.
    pub fn new(lines: &[&LineString], bn_rule: BoundaryNodeRule) -> Self {
        let mut vertex_degree = BTreeMap::new();
        Self::compute_boundary_points(lines, &mut vertex_degree);
        let has_boundary = Self::check_boundary(&vertex_degree, bn_rule);
        Self {
            vertex_degree,
            has_boundary,
            boundary_node_rule: bn_rule,
        }
    }

    /// Returns `true` if at least one endpoint lies in the boundary under the active rule.
    #[inline]
    pub const fn has_boundary(&self) -> bool {
        self.has_boundary
    }

    /// Returns `true` if `pt` is a boundary point of the linear geometry under the active rule.
    #[inline]
    pub fn is_boundary(&self, pt: &CoordinateXY) -> bool {
        let key = CoordKey2D::from_coord(pt);
        let Some(&degree) = self.vertex_degree.get(&key) else {
            return false;
        };
        self.boundary_node_rule.is_in_boundary(degree)
    }

    fn check_boundary(
        vertex_degree: &BTreeMap<CoordKey2D, i32>,
        bn_rule: BoundaryNodeRule,
    ) -> bool {
        vertex_degree
            .values()
            .any(|&degree| bn_rule.is_in_boundary(degree))
    }

    fn compute_boundary_points(
        lines: &[&LineString],
        vertex_degree: &mut BTreeMap<CoordKey2D, i32>,
    ) {
        for line in lines {
            if line.is_empty() {
                continue;
            }
            let cs = line.coordinates_ro();
            let cs0 = cs.get_xy(0);
            let csn = cs.get_xy(cs.len() - 1);
            Self::add_endpoint(&cs0, vertex_degree);
            Self::add_endpoint(&csn, vertex_degree);
        }
    }

    #[inline]
    fn add_endpoint(p: &CoordinateXY, vertex_degree: &mut BTreeMap<CoordKey2D, i32>) {
        let key = CoordKey2D::from_coord(p);
        *vertex_degree.entry(key).or_insert(0) += 1;
    }
}

// ============================================================================
// AdjacentEdgeLocator
// ============================================================================

/// Determines the location of a point known to lie on at least one edge of a set of
/// polygons, providing union semantics for `GeometryCollection`s containing adjacent or
/// overlapping polygons (`geos::operation::relateng::AdjacentEdgeLocator`).
#[derive(Debug, Clone)]
pub struct AdjacentEdgeLocator {
    rings: Vec<Arc<CoordinateSequence>>,
}

impl AdjacentEdgeLocator {
    /// Builds an `AdjacentEdgeLocator` from all polygon rings in `geom`.
    pub fn new(geom: GeometryRef<'_>) -> Self {
        let mut locator = Self { rings: Vec::new() };
        if !geom.is_empty() {
            locator.add_rings(geom);
        }
        locator
    }

    /// Determines whether `p` (known to lie on one or more polygon boundaries) lies on
    /// the effective [`Location::Boundary`] or in the effective [`Location::Interior`].
    pub fn locate(&self, p: &CoordinateXY) -> Location {
        let mut sections = NodeSections::new(*p);
        for ring in &self.rings {
            Self::add_sections(p, ring, &mut sections);
        }
        let node = sections.create_node();
        if node.has_exterior_edge(true) {
            Location::Boundary
        } else {
            Location::Interior
        }
    }

    fn add_sections(p: &CoordinateXY, ring: &CoordinateSequence, sections: &mut NodeSections) {
        let len = ring.len();
        if len < 2 {
            return;
        }
        for i in 0..(len - 1) {
            let p0 = ring.get_xy(i);
            let pnext = ring.get_xy(i + 1);
            if p.equals_2d(&pnext) {
                // Segment final point is assigned to next segment
                continue;
            } else if p.equals_2d(&p0) {
                let iprev = if i > 0 { i - 1 } else { len - 2 };
                let pprev = ring.get_xy(iprev);
                sections.add_node_section(Self::create_section(p, pprev, pnext));
            } else if PointLocation::is_on_segment(p, &p0, &pnext) {
                sections.add_node_section(Self::create_section(p, p0, pnext));
            }
        }
    }

    #[inline]
    fn create_section(p: &CoordinateXY, prev: CoordinateXY, next: CoordinateXY) -> NodeSection {
        NodeSection::new(
            true,
            Dimension::A,
            1,
            0,
            None,
            false,
            Some(prev),
            *p,
            Some(next),
        )
    }

    fn add_rings(&mut self, geom: GeometryRef<'_>) {
        match geom {
            GeometryRef::Polygon(poly) => {
                self.add_ring(poly.exterior_ring(), true);
                for hole in poly.interior_rings() {
                    self.add_ring(hole, false);
                }
            }
            GeometryRef::MultiPolygon(mp) => {
                for poly in mp.geometries() {
                    self.add_rings(GeometryRef::Polygon(poly));
                }
            }
            GeometryRef::GeometryCollection(gc) => {
                for sub in gc.geometries() {
                    self.add_rings(sub.as_ref());
                }
            }
            _ => {}
        }
    }

    fn add_ring(&mut self, ring: &LinearRing, require_cw: bool) {
        if ring.is_empty() {
            return;
        }
        let pts = ring.shared_coordinates();
        let is_flipped = require_cw == Orientation::is_ccw(pts);
        let has_repeated = pts.has_repeated_points();

        if is_flipped || has_repeated {
            let mut local_pts = if has_repeated {
                RepeatedPointRemover::remove_repeated_points_seq(pts, 0.0)
            } else {
                (**pts).clone()
            };
            if is_flipped {
                local_pts.reverse();
            }
            self.rings.push(Arc::new(local_pts));
        } else {
            self.rings.push(Arc::clone(pts));
        }
    }
}

// ============================================================================
// RelatePointLocator
// ============================================================================

#[derive(Debug, Clone)]
enum PolyLocator<'a> {
    Simple(SimplePointInAreaLocator<'a>),
    Indexed(IndexedPointInAreaLocator),
}

impl PolyLocator<'_> {
    #[inline]
    fn locate(&self, p: &CoordinateXY) -> Location {
        match self {
            Self::Simple(loc) => loc.locate(p),
            Self::Indexed(loc) => loc.locate(p),
        }
    }
}

/// Owned, `'static` cache of prepared [`RelatePointLocator`] spatial indexes.
#[derive(Debug, Clone)]
pub(crate) struct OwnedRelatePointLocatorCache {
    adj_edge_locator: Option<AdjacentEdgeLocator>,
    points: BTreeSet<CoordKey2D>,
    poly_locators: Vec<Option<IndexedPointInAreaLocator>>,
    line_boundary: Option<LinearBoundary>,
}

/// Locates points on arbitrary geometries (including mixed-dimension `GeometryCollection`s)
/// using union semantics and optional prepared spatial indexing
/// (`geos::operation::relateng::RelatePointLocator`).
#[derive(Debug, Clone)]
pub struct RelatePointLocator<'a> {
    geom: GeometryRef<'a>,
    is_prepared: bool,
    boundary_rule: BoundaryNodeRule,
    adj_edge_locator: Option<AdjacentEdgeLocator>,
    points: BTreeSet<CoordKey2D>,
    lines: Vec<&'a LineString>,
    polygons: Vec<GeometryRef<'a>>,
    poly_locator: Vec<Option<PolyLocator<'a>>>,
    line_boundary: Option<LinearBoundary>,
    is_empty: bool,
}

impl<'a> RelatePointLocator<'a> {
    /// Creates a non-prepared `RelatePointLocator` using the default Mod-2 boundary rule.
    #[inline]
    pub fn new(geom: &'a Geometry) -> Self {
        Self::with_options(geom.as_ref(), false, BoundaryNodeRule::mod2())
    }

    /// Creates a `RelatePointLocator` with explicit prepared mode and [`BoundaryNodeRule`].
    pub fn with_options(
        geom: GeometryRef<'a>,
        is_prepared: bool,
        boundary_rule: BoundaryNodeRule,
    ) -> Self {
        let mut loc = Self {
            geom,
            is_prepared,
            boundary_rule,
            adj_edge_locator: None,
            points: BTreeSet::new(),
            lines: Vec::new(),
            polygons: Vec::new(),
            poly_locator: Vec::new(),
            line_boundary: None,
            is_empty: geom.is_empty(),
        };
        loc.init(geom);
        loc
    }

    /// Moves persistent prepared caches out of `self` in O(1) (zero cloning of indexes).
    pub(crate) fn into_owned_cache(self) -> OwnedRelatePointLocatorCache {
        let poly_locators = self
            .poly_locator
            .into_iter()
            .map(|opt| match opt {
                Some(PolyLocator::Indexed(idx)) => Some(idx),
                _ => None,
            })
            .collect();
        OwnedRelatePointLocatorCache {
            adj_edge_locator: self.adj_edge_locator,
            points: self.points,
            poly_locators,
            line_boundary: self.line_boundary,
        }
    }

    /// Clones persistent prepared caches out of `self`.
    pub(crate) fn to_owned_cache(&self) -> OwnedRelatePointLocatorCache {
        let poly_locators = self
            .poly_locator
            .iter()
            .map(|opt| match opt {
                Some(PolyLocator::Indexed(idx)) => Some(idx.clone()),
                _ => None,
            })
            .collect();
        OwnedRelatePointLocatorCache {
            adj_edge_locator: self.adj_edge_locator.clone(),
            points: self.points.clone(),
            poly_locators,
            line_boundary: self.line_boundary.clone(),
        }
    }

    /// Reconstructs a prepared `RelatePointLocator` from a persisted [`OwnedRelatePointLocatorCache`]
    /// in O(1) for cached indexes without rebuilding `points`, `line_boundary`, `adj_edge_locator`,
    /// or `IndexedPointInAreaLocator`s.
    pub(crate) fn from_owned_cache(
        geom: GeometryRef<'a>,
        is_prepared: bool,
        boundary_rule: BoundaryNodeRule,
        cache: OwnedRelatePointLocatorCache,
    ) -> Self {
        let mut loc = Self {
            geom,
            is_prepared,
            boundary_rule,
            adj_edge_locator: cache.adj_edge_locator,
            points: cache.points,
            lines: Vec::new(),
            polygons: Vec::new(),
            poly_locator: cache
                .poly_locators
                .into_iter()
                .map(|opt| opt.map(PolyLocator::Indexed))
                .collect(),
            line_boundary: cache.line_boundary,
            is_empty: geom.is_empty(),
        };
        loc.extract_borrowed_elements(geom);
        if loc.poly_locator.len() != loc.polygons.len() {
            loc.poly_locator.resize_with(loc.polygons.len(), || None);
        }
        loc
    }

    fn extract_borrowed_elements(&mut self, geom: GeometryRef<'a>) {
        if geom.is_empty() {
            return;
        }
        match geom {
            GeometryRef::LineString(ls) => self.lines.push(ls),
            GeometryRef::LinearRing(lr) => self.lines.push(lr.as_line_string()),
            GeometryRef::Polygon(_) | GeometryRef::MultiPolygon(_) => self.polygons.push(geom),
            GeometryRef::MultiLineString(mls) => {
                for ls in mls.geometries() {
                    if !ls.is_empty() {
                        self.lines.push(ls);
                    }
                }
            }
            GeometryRef::GeometryCollection(gc) => {
                for sub in gc.geometries() {
                    self.extract_borrowed_elements(sub.as_ref());
                }
            }
            _ => {}
        }
    }

    fn init(&mut self, geom: GeometryRef<'a>) {
        self.extract_elements(geom);

        if !self.lines.is_empty() {
            self.line_boundary = Some(LinearBoundary::new(&self.lines, self.boundary_rule));
        }

        if !self.polygons.is_empty() {
            self.poly_locator = vec![None; self.polygons.len()];
        }
    }

    /// Returns `true` if the linear elements have at least one boundary point under the rule.
    #[inline]
    pub fn has_boundary(&self) -> bool {
        self.line_boundary
            .as_ref()
            .is_some_and(LinearBoundary::has_boundary)
    }

    fn extract_elements(&mut self, geom: GeometryRef<'a>) {
        if geom.is_empty() {
            return;
        }
        match geom {
            GeometryRef::Point(pt) => self.add_point(pt),
            GeometryRef::LineString(ls) => self.add_line(ls),
            GeometryRef::LinearRing(lr) => self.add_line(lr.as_line_string()),
            GeometryRef::Polygon(_) | GeometryRef::MultiPolygon(_) => self.add_polygonal(geom),
            GeometryRef::MultiPoint(mp) => {
                for pt in mp.geometries() {
                    if !pt.is_empty() {
                        self.add_point(pt);
                    }
                }
            }
            GeometryRef::MultiLineString(mls) => {
                for ls in mls.geometries() {
                    if !ls.is_empty() {
                        self.add_line(ls);
                    }
                }
            }
            GeometryRef::GeometryCollection(gc) => {
                for sub in gc.geometries() {
                    self.extract_elements(sub.as_ref());
                }
            }
            _ => {}
        }
    }

    #[inline]
    fn add_point(&mut self, pt: &Point) {
        if let Some(c) = pt.coordinate() {
            self.points.insert(CoordKey2D::from_coord(&c));
        }
    }

    #[inline]
    fn add_line(&mut self, line: &'a LineString) {
        self.lines.push(line);
    }

    #[inline]
    fn add_polygonal(&mut self, polygonal: GeometryRef<'a>) {
        self.polygons.push(polygonal);
    }

    /// Locates `p` as a [`Location`] (`RelatePointLocator::locate`).
    #[inline]
    pub fn locate(&mut self, p: &CoordinateXY) -> Location {
        self.locate_with_dim(p).location()
    }

    /// Locates a line endpoint `p` of this geometry as a [`DimensionLocation`]
    /// (`RelatePointLocator::locateLineEndWithDim`).
    pub fn locate_line_end_with_dim(&mut self, p: &CoordinateXY) -> DimensionLocation {
        if !self.polygons.is_empty() {
            let loc_poly = self.locate_on_polygons(p, false, None);
            if loc_poly != Location::Exterior {
                return DimensionLocation::location_area(loc_poly);
            }
        }
        if self
            .line_boundary
            .as_ref()
            .is_some_and(|lb| lb.is_boundary(p))
        {
            DimensionLocation::LineBoundary
        } else {
            DimensionLocation::LineInterior
        }
    }

    /// Locates a point known to be a node of this geometry (`RelatePointLocator::locateNode`).
    #[inline]
    pub fn locate_node(
        &mut self,
        p: &CoordinateXY,
        parent_polygonal: Option<PolygonalId>,
    ) -> Location {
        self.locate_node_with_dim(p, parent_polygonal).location()
    }

    /// Locates a node point of this geometry as a [`DimensionLocation`]
    /// (`RelatePointLocator::locateNodeWithDim`).
    #[inline]
    pub fn locate_node_with_dim(
        &mut self,
        p: &CoordinateXY,
        parent_polygonal: Option<PolygonalId>,
    ) -> DimensionLocation {
        self.locate_with_dim_internal(p, true, parent_polygonal)
    }

    /// Locates an arbitrary point `p` relative to this geometry as a [`DimensionLocation`]
    /// (`RelatePointLocator::locateWithDim`).
    #[inline]
    pub fn locate_with_dim(&mut self, p: &CoordinateXY) -> DimensionLocation {
        self.locate_with_dim_internal(p, false, None)
    }

    fn locate_with_dim_internal(
        &mut self,
        p: &CoordinateXY,
        is_node: bool,
        parent_polygonal: Option<PolygonalId>,
    ) -> DimensionLocation {
        if self.is_empty {
            return DimensionLocation::Exterior;
        }

        // In a polygonal geometry a node must be on the boundary.
        // (This is not the case for a mixed collection, since the node may lie
        // in the interior of another polygon.)
        if is_node
            && matches!(
                self.geom.geometry_type_id(),
                GeometryTypeId::Polygon | GeometryTypeId::MultiPolygon
            )
        {
            return DimensionLocation::AreaBoundary;
        }

        self.compute_dim_location(p, is_node, parent_polygonal)
    }

    fn compute_dim_location(
        &mut self,
        p: &CoordinateXY,
        is_node: bool,
        parent_polygonal: Option<PolygonalId>,
    ) -> DimensionLocation {
        // Check dimensions in order of precedence: A -> L -> P
        if !self.polygons.is_empty() {
            let loc_poly = self.locate_on_polygons(p, is_node, parent_polygonal);
            if loc_poly != Location::Exterior {
                return DimensionLocation::location_area(loc_poly);
            }
        }
        if !self.lines.is_empty() {
            let loc_line = self.locate_on_lines(p, is_node);
            if loc_line != Location::Exterior {
                return DimensionLocation::location_line(loc_line);
            }
        }
        if !self.points.is_empty() {
            let loc_pt = self.locate_on_points(p);
            if loc_pt != Location::Exterior {
                return DimensionLocation::location_point(loc_pt);
            }
        }
        DimensionLocation::Exterior
    }

    #[inline]
    fn locate_on_points(&self, p: &CoordinateXY) -> Location {
        let key = CoordKey2D::from_coord(p);
        if self.points.contains(&key) {
            Location::Interior
        } else {
            Location::Exterior
        }
    }

    fn locate_on_lines(&self, p: &CoordinateXY, is_node: bool) -> Location {
        if self
            .line_boundary
            .as_ref()
            .is_some_and(|lb| lb.is_boundary(p))
        {
            return Location::Boundary;
        }
        // Must be on line, in interior
        if is_node {
            return Location::Interior;
        }
        for line in &self.lines {
            let loc = Self::locate_on_line(p, line);
            if loc != Location::Exterior {
                return loc;
            }
        }
        Location::Exterior
    }

    fn locate_on_line(p: &CoordinateXY, line: &LineString) -> Location {
        if !line.envelope_internal().intersects_coord(p) {
            return Location::Exterior;
        }
        if PointLocation::is_on_line(p, line.coordinates_ro()) {
            Location::Interior
        } else {
            Location::Exterior
        }
    }

    fn locate_on_polygons(
        &mut self,
        p: &CoordinateXY,
        is_node: bool,
        parent_polygonal: Option<PolygonalId>,
    ) -> Location {
        let mut num_bdy = 0usize;
        for i in 0..self.polygons.len() {
            let loc = self.locate_on_polygonal(p, is_node, parent_polygonal, i);
            if loc == Location::Interior {
                return Location::Interior;
            }
            if loc == Location::Boundary {
                num_bdy += 1;
            }
        }
        if num_bdy == 1 {
            return Location::Boundary;
        } else if num_bdy > 1 {
            let geom = self.geom;
            let adj = self
                .adj_edge_locator
                .get_or_insert_with(|| AdjacentEdgeLocator::new(geom));
            return adj.locate(p);
        }
        Location::Exterior
    }

    fn locate_on_polygonal(
        &mut self,
        p: &CoordinateXY,
        is_node: bool,
        parent_polygonal: Option<PolygonalId>,
        index: usize,
    ) -> Location {
        if is_node && parent_polygonal == Some(PolygonalId(index)) {
            return Location::Boundary;
        }
        let locator = self.get_locator(index);
        locator.locate(p)
    }

    fn get_locator(&mut self, index: usize) -> &PolyLocator<'a> {
        let polygonal = self.polygons[index];
        let is_prepared = self.is_prepared;
        self.poly_locator[index].get_or_insert_with(|| {
            if is_prepared {
                match IndexedPointInAreaLocator::from_ref(polygonal) {
                    Ok(indexed) => PolyLocator::Indexed(indexed),
                    Err(_) => PolyLocator::Simple(SimplePointInAreaLocator::from_ref(polygonal)),
                }
            } else {
                PolyLocator::Simple(SimplePointInAreaLocator::from_ref(polygonal))
            }
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::GeometryFactory;

    fn rect_poly(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Geometry {
        let ring = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(x0, y0),
                CoordinateXY::new(x1, y0),
                CoordinateXY::new(x1, y1),
                CoordinateXY::new(x0, y1),
                CoordinateXY::new(x0, y0),
            ]))
            .unwrap();
        gf.create_polygon_shell(ring).unwrap().into()
    }

    #[test]
    fn linear_boundary_respects_all_four_rules() {
        let gf = GeometryFactory::new();
        // Two lines meeting at (1, 0): degree(0,0)=1, degree(1,0)=2, degree(2,0)=1
        let l1 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
            ]))
            .unwrap();
        let l2 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap();
        let lines = [&l1, &l2];
        let p0 = CoordinateXY::new(0.0, 0.0);
        let p1 = CoordinateXY::new(1.0, 0.0);

        let mod2 = LinearBoundary::new(&lines, BoundaryNodeRule::Mod2);
        assert!(mod2.has_boundary());
        assert!(mod2.is_boundary(&p0));
        assert!(!mod2.is_boundary(&p1));

        let ep = LinearBoundary::new(&lines, BoundaryNodeRule::EndPoint);
        assert!(ep.is_boundary(&p0));
        assert!(ep.is_boundary(&p1));

        let mv = LinearBoundary::new(&lines, BoundaryNodeRule::MultiValentEndPoint);
        assert!(!mv.is_boundary(&p0));
        assert!(mv.is_boundary(&p1));

        let mono = LinearBoundary::new(&lines, BoundaryNodeRule::MonoValentEndPoint);
        assert!(mono.is_boundary(&p0));
        assert!(!mono.is_boundary(&p1));
    }

    #[test]
    fn adjacent_edge_locator_detects_interior_shared_edge() {
        let gf = GeometryFactory::new();
        let left = rect_poly(&gf, 0.0, 0.0, 10.0, 10.0);
        let right = rect_poly(&gf, 10.0, 0.0, 20.0, 10.0);
        let gc: Geometry = gf.create_geometry_collection(vec![left, right]).into();

        let adj = AdjacentEdgeLocator::new(gc.as_ref());
        // Midpoint of shared edge (10, 5) is interior to union
        assert_eq!(
            adj.locate(&CoordinateXY::new(10.0, 5.0)),
            Location::Interior
        );
        // Corner (10, 0) on outer boundary of union is still boundary
        assert_eq!(
            adj.locate(&CoordinateXY::new(10.0, 0.0)),
            Location::Boundary
        );
        // Outer edge (0, 5) is boundary
        assert_eq!(adj.locate(&CoordinateXY::new(0.0, 5.0)), Location::Boundary);

        // RelatePointLocator uses AdjacentEdgeLocator for union semantics
        let mut rpl = RelatePointLocator::new(&gc);
        assert_eq!(
            rpl.locate_with_dim(&CoordinateXY::new(10.0, 5.0)),
            DimensionLocation::AreaInterior
        );
        assert_eq!(
            rpl.locate_with_dim(&CoordinateXY::new(10.0, 0.0)),
            DimensionLocation::AreaBoundary
        );
    }

    #[test]
    fn line_string_extracter_skips_non_linestrings() {
        let gf = GeometryFactory::new();
        let ls = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
            ]))
            .unwrap();
        let poly = rect_poly(&gf, 0.0, 0.0, 5.0, 5.0);
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(2.0, 2.0)).into();
        let gc: Geometry = gf
            .create_geometry_collection(vec![ls.into(), poly, pt])
            .into();
        let extracted = LineStringExtracter::extract(gc.as_ref());
        assert_eq!(extracted.len(), 1);
    }
}
