//! Topological relationship accumulator (`geos::operation::relateng::TopologyComputer`)
//! matching GEOS 3.15.1 (`include/geos/operation/relateng/TopologyComputer.h` and
//! `src/operation/relateng/TopologyComputer.cpp`).

use std::collections::BTreeMap;

use crate::algorithm::PolygonNodeTopology;
use crate::core::{CoordKey2D, CoordinateXY, Dimension, GeosError, GeosResult, Location, Position};

use super::predicate::TopologyPredicate;
use super::{GEOM_A, GEOM_B};

// ============================================================================
// Decoupled safe-Rust collaborator traits (implemented by RelateGeometry /
// NodeSection / NodeSections / RelateNode / RelateEdge)
// ============================================================================

/// Minimal interface required by [`TopologyComputer`] from an input geometry wrapper
/// (`relateng::RelateGeometry`).
pub trait TopologyGeometry {
    /// Safe identifier distinguishing parent polygonal elements (e.g. a `Polygon` or
    /// `MultiPolygon` index inside `RelateGeometry`), replacing raw `const Geometry*` tokens.
    type PolygonalId: Copy + Eq;

    /// Returns the declared topological dimension of the geometry (`RelateGeometry::getDimension`).
    fn dimension(&self) -> Dimension;

    /// Returns the real (non-empty) dimension, treating zero-length lines as `Dimension::P`
    /// (`RelateGeometry::getDimensionReal`).
    fn dimension_real(&self) -> Dimension;

    /// Returns `true` if the geometry has a non-empty boundary (`RelateGeometry::hasBoundary`).
    fn has_boundary(&mut self) -> bool;

    /// Returns `true` if the geometry is empty (`RelateGeometry::isEmpty`).
    fn is_empty(&self) -> bool;

    /// Returns `true` if the geometry requires self-noding (`RelateGeometry::isSelfNodingRequired`).
    fn is_self_noding_required(&self) -> bool;

    /// Locates a node coordinate on this geometry, excluding `parent_polygonal` when checking
    /// whether the node lies in another polygon's interior (`RelateGeometry::locateNode`).
    fn locate_node(
        &mut self,
        pt: &CoordinateXY,
        parent_polygonal: Option<Self::PolygonalId>,
    ) -> Location;

    /// Tests whether `node_pt` lies in the interior of an area component of this geometry
    /// (`RelateGeometry::isNodeInArea`).
    fn is_node_in_area(
        &mut self,
        node_pt: &CoordinateXY,
        parent_polygonal: Option<Self::PolygonalId>,
    ) -> bool;
}

/// Interface for a single incident edge pair at a node (`relateng::NodeSection`).
pub trait TopologyNodeSection {
    /// Safe identifier distinguishing parent polygonal elements.
    type PolygonalId: Copy + Eq;

    /// Returns `true` if this section belongs to geometry A (`GEOM_A`).
    fn is_a(&self) -> bool;

    /// Returns `true` if `self` and `other` belong to the same input geometry.
    #[inline]
    fn is_same_geometry(&self, other: &Self) -> bool {
        self.is_a() == other.is_a()
    }

    /// Returns `true` if this section comes from an area geometry (`Dimension::A`).
    fn is_area(&self) -> bool;

    /// Returns `true` if both sections come from area geometries (`NodeSection::isAreaArea`).
    #[inline]
    fn is_area_area(a: &Self, b: &Self) -> bool {
        a.is_area() && b.is_area()
    }

    /// Returns `true` if this section is a proper (non-vertex) intersection.
    fn is_proper(&self) -> bool;

    /// Returns `true` if both sections are proper intersections (`NodeSection::isProper(a, b)`).
    #[inline]
    fn is_proper_pair(a: &Self, b: &Self) -> bool {
        a.is_proper() && b.is_proper()
    }

    /// Returns the node coordinate.
    fn node_pt(&self) -> CoordinateXY;

    /// Returns the `i`-th adjacent vertex (`0` for incoming, `1` for outgoing), or `None`
    /// if the section terminates at a line endpoint.
    fn vertex(&self, i: usize) -> Option<CoordinateXY>;

    /// Returns the parent polygonal geometry identifier, if this section lies on a polygon ring.
    fn polygonal_id(&self) -> Option<Self::PolygonalId>;
}

/// Interface for a directed edge incident at a [`TopologyNode`] (`relateng::RelateEdge`).
pub trait TopologyEdge {
    /// Returns the topological [`Location`] of geometry `is_a` at `pos` (`On`, `Left`, or `Right`).
    fn location(&self, is_a: bool, pos: Position) -> Location;
}

/// Interface for a completed node around a coordinate (`relateng::RelateNode`).
pub trait TopologyNode {
    /// Concrete edge type stored on the node.
    type Edge: TopologyEdge;

    /// Finalizes edge side/on locations given whether the node lies in the interior of area A or B.
    fn finish(&mut self, is_area_interior_a: bool, is_area_interior_b: bool);

    /// Returns the edges incident to this node.
    fn edges(&self) -> &[Self::Edge];
}

/// Interface for the collection of [`TopologyNodeSection`]s incident at a single node coordinate
/// (`relateng::NodeSections`).
pub trait TopologyNodeSections {
    /// Safe identifier distinguishing parent polygonal elements.
    type PolygonalId: Copy + Eq;
    /// Section type stored in this collection.
    type Section: TopologyNodeSection<PolygonalId = Self::PolygonalId>;
    /// Node type built from the collected sections.
    type Node: TopologyNode;

    /// Creates an empty section collection centered at `node_pt`.
    fn new(node_pt: CoordinateXY) -> Self;

    /// Returns the coordinate of this node.
    fn coordinate(&self) -> CoordinateXY;

    /// Adds an incident section to this node.
    fn add_node_section(&mut self, section: Self::Section);

    /// Returns `true` if sections from both geometry A and geometry B are present.
    fn has_interaction_ab(&self) -> bool;

    /// Returns the parent polygonal identifier for `is_a`, if any section belongs to a polygon.
    fn polygonal_id(&self, is_a: bool) -> Option<Self::PolygonalId>;

    /// Builds a [`TopologyNode`] from the collected sections.
    fn create_node(&mut self) -> Self::Node;
}

// ============================================================================
// TopologyComputer
// ============================================================================

/// Accumulates local topological interactions and updates a [`TopologyPredicate`]
/// (`geos::operation::relateng::TopologyComputer`).
pub struct TopologyComputer<'a, P, N>
where
    P: TopologyPredicate + ?Sized,
    N: TopologyNodeSections,
{
    predicate: &'a mut P,
    dim_a: Dimension,
    dim_b: Dimension,
    empty_a: bool,
    empty_b: bool,
    self_noding_a: bool,
    self_noding_b: bool,
    node_map: BTreeMap<CoordKey2D, N>,
}

impl<'a, P, N> TopologyComputer<'a, P, N>
where
    P: TopologyPredicate + ?Sized + 'a,
    N: TopologyNodeSections,
{
    /// Constructs a `TopologyComputer` and initializes a priori exterior DE-9IM dimensions
    /// (`TopologyComputer::TopologyComputer` + `initExteriorDims`).
    pub fn new<G>(predicate: &'a mut P, geom_a: &mut G, geom_b: &mut G) -> Self
    where
        G: TopologyGeometry<PolygonalId = N::PolygonalId>,
    {
        let mut computer = Self {
            predicate,
            dim_a: geom_a.dimension(),
            dim_b: geom_b.dimension(),
            empty_a: geom_a.is_empty(),
            empty_b: geom_b.is_empty(),
            self_noding_a: geom_a.is_self_noding_required(),
            self_noding_b: geom_b.is_self_noding_required(),
            node_map: BTreeMap::new(),
        };
        computer.init_exterior_dims(geom_a, geom_b);
        computer
    }

    /// Determines a priori partial EXTERIOR topology based on real geometry dimensions.
    fn init_exterior_dims<G>(&mut self, geom_a: &mut G, geom_b: &mut G)
    where
        G: TopologyGeometry<PolygonalId = N::PolygonalId>,
    {
        let dim_real_a = geom_a.dimension_real();
        let dim_real_b = geom_b.dimension_real();

        // For P/L case, P exterior intersects L interior
        if dim_real_a == Dimension::P && dim_real_b == Dimension::L {
            self.update_dim(Location::Exterior, Location::Interior, Dimension::L);
        } else if dim_real_a == Dimension::L && dim_real_b == Dimension::P {
            self.update_dim(Location::Interior, Location::Exterior, Dimension::L);
        }
        // For P/A case, the Area Int and Bdy intersect the Point exterior
        else if dim_real_a == Dimension::P && dim_real_b == Dimension::A {
            self.update_dim(Location::Exterior, Location::Interior, Dimension::A);
            self.update_dim(Location::Exterior, Location::Boundary, Dimension::L);
        } else if dim_real_a == Dimension::A && dim_real_b == Dimension::P {
            self.update_dim(Location::Interior, Location::Exterior, Dimension::A);
            self.update_dim(Location::Boundary, Location::Exterior, Dimension::L);
        } else if dim_real_a == Dimension::L && dim_real_b == Dimension::A {
            self.update_dim(Location::Exterior, Location::Interior, Dimension::A);
        } else if dim_real_a == Dimension::A && dim_real_b == Dimension::L {
            self.update_dim(Location::Interior, Location::Exterior, Dimension::A);
        }
        // Cases where one geom is EMPTY
        else if dim_real_a == Dimension::False || dim_real_b == Dimension::False {
            if dim_real_a != Dimension::False {
                self.init_exterior_empty(GEOM_A, geom_a);
            }
            if dim_real_b != Dimension::False {
                self.init_exterior_empty(GEOM_B, geom_b);
            }
        }
    }

    fn init_exterior_empty<G>(&mut self, geom_non_empty: bool, geom: &mut G)
    where
        G: TopologyGeometry<PolygonalId = N::PolygonalId>,
    {
        let dim_non_empty = self.get_dimension(geom_non_empty);
        match dim_non_empty {
            Dimension::P => {
                self.update_dim_ordered(
                    geom_non_empty,
                    Location::Interior,
                    Location::Exterior,
                    Dimension::P,
                );
            }
            Dimension::L => {
                if geom.has_boundary() {
                    self.update_dim_ordered(
                        geom_non_empty,
                        Location::Boundary,
                        Location::Exterior,
                        Dimension::P,
                    );
                }
                self.update_dim_ordered(
                    geom_non_empty,
                    Location::Interior,
                    Location::Exterior,
                    Dimension::L,
                );
            }
            Dimension::A => {
                self.update_dim_ordered(
                    geom_non_empty,
                    Location::Boundary,
                    Location::Exterior,
                    Dimension::L,
                );
                self.update_dim_ordered(
                    geom_non_empty,
                    Location::Interior,
                    Location::Exterior,
                    Dimension::A,
                );
            }
            Dimension::DontCare | Dimension::True | Dimension::False => {}
        }
    }

    /// Returns the declared dimension of geometry A (`is_a == true`) or B (`is_a == false`).
    #[inline]
    pub const fn get_dimension(&self, is_a: bool) -> Dimension {
        if is_a {
            self.dim_a
        } else {
            self.dim_b
        }
    }

    /// Returns `true` if both input geometries have dimension `Dimension::A`.
    #[inline]
    pub const fn is_area_area(&self) -> bool {
        matches!(self.dim_a, Dimension::A) && matches!(self.dim_b, Dimension::A)
    }

    /// Returns `true` if self-noding is required by both the predicate and at least one geometry.
    #[inline]
    pub fn is_self_noding_required(&self) -> bool {
        if !self.predicate.require_self_noding() {
            return false;
        }
        self.self_noding_a || self.self_noding_b
    }

    /// Returns `true` if the predicate requires checking geometry `is_a` against the exterior
    /// of the target geometry.
    #[inline]
    pub fn is_exterior_check_required(&self, is_a: bool) -> bool {
        self.predicate.require_exterior_check(is_a)
    }

    /// Returns `true` if the predicate result is already known.
    #[inline]
    pub fn is_result_known(&self) -> bool {
        self.predicate.is_known()
    }

    /// Returns the predicate result value.
    #[inline]
    pub fn get_result(&self) -> bool {
        self.predicate.value()
    }

    /// Finalizes predicate evaluation.
    #[inline]
    pub fn finish(&mut self) {
        self.predicate.finish();
    }

    /// Returns the number of distinct intersection nodes currently recorded.
    #[inline]
    pub fn node_count(&self) -> usize {
        self.node_map.len()
    }

    /// Returns a shared reference to the underlying [`TopologyPredicate`].
    #[inline]
    pub fn predicate(&self) -> &P {
        self.predicate
    }

    #[inline]
    const fn is_geom_empty(&self, is_a: bool) -> bool {
        if is_a {
            self.empty_a
        } else {
            self.empty_b
        }
    }

    #[inline]
    fn update_dim(&mut self, loc_a: Location, loc_b: Location, dimension: Dimension) {
        self.predicate.update_dimension(loc_a, loc_b, dimension);
    }

    #[inline]
    fn update_dim_ordered(
        &mut self,
        is_ab: bool,
        loc1: Location,
        loc2: Location,
        dimension: Dimension,
    ) {
        if is_ab {
            self.update_dim(loc1, loc2, dimension);
        } else {
            // is ordered BA
            self.update_dim(loc2, loc1, dimension);
        }
    }

    /// Records a segment-segment intersection represented by node sections `a` and `b`
    /// (`TopologyComputer::addIntersection`).
    pub fn add_intersection<G>(
        &mut self,
        a: N::Section,
        b: N::Section,
        geom_a: &mut G,
        geom_b: &mut G,
    ) where
        G: TopologyGeometry<PolygonalId = N::PolygonalId>,
    {
        if !a.is_same_geometry(&b) {
            self.update_intersection_ab(&a, &b, geom_a, geom_b);
        }
        self.add_node_sections(a, b);
    }

    fn update_intersection_ab<G>(
        &mut self,
        a: &N::Section,
        b: &N::Section,
        geom_a: &mut G,
        geom_b: &mut G,
    ) where
        G: TopologyGeometry<PolygonalId = N::PolygonalId>,
    {
        if N::Section::is_area_area(a, b) {
            self.update_area_area_cross(a, b);
        }
        self.update_node_location(a, b, geom_a, geom_b);
    }

    fn update_area_area_cross(&mut self, a: &N::Section, b: &N::Section) {
        let is_crossing = if N::Section::is_proper_pair(a, b) {
            true
        } else if let (Some(a0), Some(a1), Some(b0), Some(b1)) =
            (a.vertex(0), a.vertex(1), b.vertex(0), b.vertex(1))
        {
            let node_pt = a.node_pt();
            PolygonNodeTopology::is_crossing(&node_pt, &a0, &a1, &b0, &b1)
        } else {
            false
        };

        if is_crossing {
            self.update_dim(Location::Interior, Location::Interior, Dimension::A);
        }
    }

    fn update_node_location<G>(
        &mut self,
        a: &N::Section,
        b: &N::Section,
        geom_a: &mut G,
        geom_b: &mut G,
    ) where
        G: TopologyGeometry<PolygonalId = N::PolygonalId>,
    {
        let (sec_a, sec_b) = if a.is_a() { (a, b) } else { (b, a) };
        let pt = sec_a.node_pt();
        let loc_a = geom_a.locate_node(&pt, sec_a.polygonal_id());
        let loc_b = geom_b.locate_node(&pt, sec_b.polygonal_id());
        self.update_dim(loc_a, loc_b, Dimension::P);
    }

    fn add_node_sections(&mut self, ns0: N::Section, ns1: N::Section) {
        let node_pt = ns0.node_pt();
        let sections = self.get_node_sections(node_pt);
        sections.add_node_section(ns0);
        sections.add_node_section(ns1);
    }

    fn get_node_sections(&mut self, node_pt: CoordinateXY) -> &mut N {
        let key = CoordKey2D::from_coord(&node_pt);
        self.node_map.entry(key).or_insert_with(|| N::new(node_pt))
    }

    /// Records a point-on-point interior match (`TopologyComputer::addPointOnPointInterior`).
    #[inline]
    pub fn add_point_on_point_interior(&mut self, _pt: &CoordinateXY) {
        self.update_dim(Location::Interior, Location::Interior, Dimension::P);
    }

    /// Records a point of `is_geom_a` lying in the exterior of the other point geometry
    /// (`TopologyComputer::addPointOnPointExterior`).
    #[inline]
    pub fn add_point_on_point_exterior(&mut self, is_geom_a: bool, _pt: Option<&CoordinateXY>) {
        self.update_dim_ordered(
            is_geom_a,
            Location::Interior,
            Location::Exterior,
            Dimension::P,
        );
    }

    /// Records topology for a point element interacting with a target geometry
    /// (`TopologyComputer::addPointOnGeometry`).
    pub fn add_point_on_geometry(
        &mut self,
        is_point_a: bool,
        loc_target: Location,
        dim_target: Dimension,
        _pt: &CoordinateXY,
    ) -> GeosResult<()> {
        // update entry for Point interior
        self.update_dim_ordered(is_point_a, Location::Interior, loc_target, Dimension::P);

        // an empty geometry has no points to infer entries from
        if self.is_geom_empty(!is_point_a) {
            return Ok(());
        }

        match dim_target {
            Dimension::P | Dimension::L => Ok(()),
            Dimension::A => {
                // If a point intersects an area target, then the area interior and boundary
                // must extend beyond the point and thus interact with its exterior.
                self.update_dim_ordered(
                    is_point_a,
                    Location::Exterior,
                    Location::Interior,
                    Dimension::A,
                );
                self.update_dim_ordered(
                    is_point_a,
                    Location::Exterior,
                    Location::Boundary,
                    Dimension::L,
                );
                Ok(())
            }
            _ => Err(GeosError::illegal_state(format!(
                "Unknown target dimension: {}",
                dim_target.as_i32()
            ))),
        }
    }

    /// Records topology for a significant line endpoint interacting with a target geometry
    /// (`TopologyComputer::addLineEndOnGeometry`).
    pub fn add_line_end_on_geometry(
        &mut self,
        is_line_a: bool,
        loc_line_end: Location,
        loc_target: Location,
        dim_target: Dimension,
        pt: &CoordinateXY,
    ) -> GeosResult<()> {
        // record topology at line end point
        self.update_dim_ordered(is_line_a, loc_line_end, loc_target, Dimension::P);

        // an empty geometry has no points to infer entries from
        if self.is_geom_empty(!is_line_a) {
            return Ok(());
        }

        match dim_target {
            Dimension::P => Ok(()),
            Dimension::L => {
                self.add_line_end_on_line(is_line_a, loc_line_end, loc_target, pt);
                Ok(())
            }
            Dimension::A => {
                self.add_line_end_on_area(is_line_a, loc_line_end, loc_target, pt);
                Ok(())
            }
            _ => Err(GeosError::illegal_state(format!(
                "Unknown target dimension: {}",
                dim_target.as_i32()
            ))),
        }
    }

    fn add_line_end_on_line(
        &mut self,
        is_line_a: bool,
        _loc_line_end: Location,
        loc_line: Location,
        _pt: &CoordinateXY,
    ) {
        // When a line end is in the EXTERIOR of a Line,
        // some length of the source Line INTERIOR is also in the target Line EXTERIOR.
        if loc_line == Location::Exterior {
            self.update_dim_ordered(
                is_line_a,
                Location::Interior,
                Location::Exterior,
                Dimension::L,
            );
        }
    }

    fn add_line_end_on_area(
        &mut self,
        is_line_a: bool,
        _loc_line_end: Location,
        loc_area: Location,
        _pt: &CoordinateXY,
    ) {
        if loc_area != Location::Boundary {
            // When a line end is in an Area INTERIOR or EXTERIOR,
            // some length of the source Line Interior AND the Exterior of the line
            // is also in that location of the target.
            self.update_dim_ordered(is_line_a, Location::Interior, loc_area, Dimension::L);
            self.update_dim_ordered(is_line_a, Location::Exterior, loc_area, Dimension::A);
        }
    }

    /// Records topology for an area vertex interacting with a target geometry element
    /// (`TopologyComputer::addAreaVertex`).
    pub fn add_area_vertex(
        &mut self,
        is_area_a: bool,
        loc_area: Location,
        loc_target: Location,
        dim_target: Dimension,
        pt: &CoordinateXY,
    ) -> GeosResult<()> {
        if loc_target == Location::Exterior {
            self.update_dim_ordered(
                is_area_a,
                Location::Interior,
                Location::Exterior,
                Dimension::A,
            );
            if loc_area == Location::Boundary {
                self.update_dim_ordered(
                    is_area_a,
                    Location::Boundary,
                    Location::Exterior,
                    Dimension::L,
                );
                self.update_dim_ordered(
                    is_area_a,
                    Location::Exterior,
                    Location::Exterior,
                    Dimension::A,
                );
            }
            return Ok(());
        }

        match dim_target {
            Dimension::P => {
                self.add_area_vertex_on_point(is_area_a, loc_area, pt);
                Ok(())
            }
            Dimension::L => {
                self.add_area_vertex_on_line(is_area_a, loc_area, loc_target, pt);
                Ok(())
            }
            Dimension::A => {
                self.add_area_vertex_on_area(is_area_a, loc_area, loc_target, pt);
                Ok(())
            }
            _ => Err(GeosError::illegal_state(format!(
                "Unknown target dimension: {}",
                dim_target.as_i32()
            ))),
        }
    }

    fn add_area_vertex_on_point(
        &mut self,
        is_area_a: bool,
        loc_area: Location,
        _pt: &CoordinateXY,
    ) {
        // The vertex location intersects the Point.
        self.update_dim_ordered(is_area_a, loc_area, Location::Interior, Dimension::P);
        // The area interior intersects the point's exterior neighbourhood.
        self.update_dim_ordered(
            is_area_a,
            Location::Interior,
            Location::Exterior,
            Dimension::A,
        );
        // If the area vertex is on the boundary, the area boundary and exterior
        // intersect the point's exterior neighbourhood.
        if loc_area == Location::Boundary {
            self.update_dim_ordered(
                is_area_a,
                Location::Boundary,
                Location::Exterior,
                Dimension::L,
            );
            self.update_dim_ordered(
                is_area_a,
                Location::Exterior,
                Location::Exterior,
                Dimension::A,
            );
        }
    }

    fn add_area_vertex_on_line(
        &mut self,
        is_area_a: bool,
        loc_area: Location,
        loc_target: Location,
        _pt: &CoordinateXY,
    ) {
        self.update_dim_ordered(is_area_a, loc_area, loc_target, Dimension::P);
        if loc_area == Location::Interior {
            // The area interior intersects the line's exterior neighbourhood.
            self.update_dim_ordered(
                is_area_a,
                Location::Interior,
                Location::Exterior,
                Dimension::A,
            );
        }
    }

    /// Records topology for an area vertex interacting with another area element
    /// (`TopologyComputer::addAreaVertexOnArea`).
    pub fn add_area_vertex_on_area(
        &mut self,
        is_area_a: bool,
        loc_area: Location,
        loc_target: Location,
        _pt: &CoordinateXY,
    ) {
        if loc_target == Location::Boundary {
            if loc_area == Location::Boundary {
                // B/B topology is fully computed later by node analysis
                self.update_dim_ordered(
                    is_area_a,
                    Location::Boundary,
                    Location::Boundary,
                    Dimension::P,
                );
            } else {
                // loc_area == Interior
                self.update_dim_ordered(
                    is_area_a,
                    Location::Interior,
                    Location::Interior,
                    Dimension::A,
                );
                self.update_dim_ordered(
                    is_area_a,
                    Location::Interior,
                    Location::Boundary,
                    Dimension::L,
                );
                self.update_dim_ordered(
                    is_area_a,
                    Location::Interior,
                    Location::Exterior,
                    Dimension::A,
                );
            }
        } else {
            // loc_target is Interior or Exterior
            self.update_dim_ordered(is_area_a, Location::Interior, loc_target, Dimension::A);
            if loc_area == Location::Boundary {
                self.update_dim_ordered(is_area_a, Location::Boundary, loc_target, Dimension::L);
                self.update_dim_ordered(is_area_a, Location::Exterior, loc_target, Dimension::A);
            }
        }
    }

    /// Evaluates all collected intersection nodes in deterministic coordinate order
    /// (`TopologyComputer::evaluateNodes`).
    pub fn evaluate_nodes<G>(&mut self, geom_a: &mut G, geom_b: &mut G)
    where
        G: TopologyGeometry<PolygonalId = N::PolygonalId>,
    {
        let is_area_area = self.is_area_area();
        for node_sections in self.node_map.values_mut() {
            if node_sections.has_interaction_ab() {
                Self::evaluate_node(self.predicate, geom_a, geom_b, is_area_area, node_sections);
                if self.predicate.is_known() {
                    return;
                }
            }
        }
    }

    fn evaluate_node<G>(
        predicate: &mut P,
        geom_a: &mut G,
        geom_b: &mut G,
        is_area_area: bool,
        node_sections: &mut N,
    ) where
        G: TopologyGeometry<PolygonalId = N::PolygonalId>,
    {
        let p = node_sections.coordinate();
        let mut node = node_sections.create_node();
        // Node must have edges for geom, but may also be in interior of an overlapping GC
        let is_area_interior_a = geom_a.is_node_in_area(&p, node_sections.polygonal_id(GEOM_A));
        let is_area_interior_b = geom_b.is_node_in_area(&p, node_sections.polygonal_id(GEOM_B));
        node.finish(is_area_interior_a, is_area_interior_b);
        Self::evaluate_node_edges(predicate, is_area_area, &node);
    }

    fn evaluate_node_edges(predicate: &mut P, is_area_area: bool, node: &N::Node) {
        for edge in node.edges() {
            // An optimization to avoid updates for cases with a linear geometry
            if is_area_area {
                predicate.update_dimension(
                    edge.location(GEOM_A, Position::Left),
                    edge.location(GEOM_B, Position::Left),
                    Dimension::A,
                );
                predicate.update_dimension(
                    edge.location(GEOM_A, Position::Right),
                    edge.location(GEOM_B, Position::Right),
                    Dimension::A,
                );
            }
            predicate.update_dimension(
                edge.location(GEOM_A, Position::On),
                edge.location(GEOM_B, Position::On),
                Dimension::L,
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::relate::relateng::predicate::RelatePredicate;

    #[derive(Clone, Debug)]
    struct MockGeometry {
        dim: Dimension,
        dim_real: Dimension,
        has_boundary: bool,
        empty: bool,
        self_noding: bool,
        node_loc: Location,
        node_in_area: bool,
    }

    impl MockGeometry {
        fn new(dim: Dimension) -> Self {
            Self {
                dim,
                dim_real: dim,
                has_boundary: dim != Dimension::P && dim != Dimension::False,
                empty: dim == Dimension::False,
                self_noding: dim != Dimension::P && dim != Dimension::False,
                node_loc: if dim == Dimension::A {
                    Location::Boundary
                } else {
                    Location::Interior
                },
                node_in_area: false,
            }
        }
    }

    impl TopologyGeometry for MockGeometry {
        type PolygonalId = usize;

        fn dimension(&self) -> Dimension {
            self.dim
        }

        fn dimension_real(&self) -> Dimension {
            self.dim_real
        }

        fn has_boundary(&mut self) -> bool {
            self.has_boundary
        }

        fn is_empty(&self) -> bool {
            self.empty
        }

        fn is_self_noding_required(&self) -> bool {
            self.self_noding
        }

        fn locate_node(&mut self, _pt: &CoordinateXY, _parent: Option<usize>) -> Location {
            self.node_loc
        }

        fn is_node_in_area(&mut self, _node_pt: &CoordinateXY, _parent: Option<usize>) -> bool {
            self.node_in_area
        }
    }

    #[derive(Clone, Debug)]
    struct MockSection {
        is_a: bool,
        is_area: bool,
        is_proper: bool,
        node_pt: CoordinateXY,
        v0: Option<CoordinateXY>,
        v1: Option<CoordinateXY>,
        poly_id: Option<usize>,
    }

    impl TopologyNodeSection for MockSection {
        type PolygonalId = usize;

        fn is_a(&self) -> bool {
            self.is_a
        }

        fn is_area(&self) -> bool {
            self.is_area
        }

        fn is_proper(&self) -> bool {
            self.is_proper
        }

        fn node_pt(&self) -> CoordinateXY {
            self.node_pt
        }

        fn vertex(&self, i: usize) -> Option<CoordinateXY> {
            if i == 0 {
                self.v0
            } else {
                self.v1
            }
        }

        fn polygonal_id(&self) -> Option<usize> {
            self.poly_id
        }
    }

    #[derive(Clone, Debug)]
    struct MockEdge {
        a: [Location; 3],
        b: [Location; 3],
    }

    impl TopologyEdge for MockEdge {
        fn location(&self, is_a: bool, pos: Position) -> Location {
            let locs = if is_a { &self.a } else { &self.b };
            locs[pos.as_index()]
        }
    }

    #[derive(Clone, Debug)]
    struct MockNode {
        edges: Vec<MockEdge>,
        finished_in_area: (bool, bool),
    }

    impl TopologyNode for MockNode {
        type Edge = MockEdge;

        fn finish(&mut self, is_area_interior_a: bool, is_area_interior_b: bool) {
            self.finished_in_area = (is_area_interior_a, is_area_interior_b);
            if is_area_interior_a {
                for e in &mut self.edges {
                    e.a = [Location::Interior; 3];
                }
            }
            if is_area_interior_b {
                for e in &mut self.edges {
                    e.b = [Location::Interior; 3];
                }
            }
        }

        fn edges(&self) -> &[Self::Edge] {
            &self.edges
        }
    }

    #[derive(Clone, Debug)]
    struct MockSections {
        pt: CoordinateXY,
        sections: Vec<MockSection>,
    }

    impl TopologyNodeSections for MockSections {
        type PolygonalId = usize;
        type Section = MockSection;
        type Node = MockNode;

        fn new(node_pt: CoordinateXY) -> Self {
            Self {
                pt: node_pt,
                sections: Vec::new(),
            }
        }

        fn coordinate(&self) -> CoordinateXY {
            self.pt
        }

        fn add_node_section(&mut self, section: MockSection) {
            self.sections.push(section);
        }

        fn has_interaction_ab(&self) -> bool {
            let has_a = self.sections.iter().any(|s| s.is_a);
            let has_b = self.sections.iter().any(|s| !s.is_a);
            has_a && has_b
        }

        fn polygonal_id(&self, is_a: bool) -> Option<usize> {
            self.sections
                .iter()
                .filter(|s| s.is_a == is_a)
                .find_map(|s| s.poly_id)
        }

        fn create_node(&mut self) -> MockNode {
            // Simple synthetic edge: B/B on the edge, I/E on left, E/I on right
            MockNode {
                edges: vec![MockEdge {
                    a: [Location::Boundary, Location::Interior, Location::Exterior],
                    b: [Location::Boundary, Location::Exterior, Location::Interior],
                }],
                finished_in_area: (false, false),
            }
        }
    }

    #[test]
    fn init_exterior_dims_all_pairs() {
        // P / L -> E/I = 1
        let mut pred = RelatePredicate::relate_matrix();
        let mut ga = MockGeometry::new(Dimension::P);
        let mut gb = MockGeometry::new(Dimension::L);
        let _tc = TopologyComputer::<_, MockSections>::new(&mut pred, &mut ga, &mut gb);
        assert_eq!(pred.get_im().to_string(), "FFFFFF1F2");

        // A / P -> I/E = 2, B/E = 1
        let mut pred = RelatePredicate::relate_matrix();
        let mut ga = MockGeometry::new(Dimension::A);
        let mut gb = MockGeometry::new(Dimension::P);
        let _tc = TopologyComputer::<_, MockSections>::new(&mut pred, &mut ga, &mut gb);
        assert_eq!(pred.get_im().to_string(), "FF2FF1FF2");

        // L / A -> E/I = 2
        let mut pred = RelatePredicate::relate_matrix();
        let mut ga = MockGeometry::new(Dimension::L);
        let mut gb = MockGeometry::new(Dimension::A);
        let _tc = TopologyComputer::<_, MockSections>::new(&mut pred, &mut ga, &mut gb);
        assert_eq!(pred.get_im().to_string(), "FFFFFF2F2");

        // Open Line vs EMPTY -> I/E = 1, B/E = 0
        let mut pred = RelatePredicate::relate_matrix();
        let mut ga = MockGeometry::new(Dimension::L);
        let mut gb = MockGeometry::new(Dimension::False);
        let _tc = TopologyComputer::<_, MockSections>::new(&mut pred, &mut ga, &mut gb);
        assert_eq!(pred.get_im().to_string(), "FF1FF0FF2");

        // Closed Line (no boundary) vs EMPTY -> I/E = 1, B/E = F
        let mut pred = RelatePredicate::relate_matrix();
        let mut ga = MockGeometry::new(Dimension::L);
        ga.has_boundary = false;
        let mut gb = MockGeometry::new(Dimension::False);
        let _tc = TopologyComputer::<_, MockSections>::new(&mut pred, &mut ga, &mut gb);
        assert_eq!(pred.get_im().to_string(), "FF1FFFFF2");

        // EMPTY vs Area -> E/I = 2, E/B = 1
        let mut pred = RelatePredicate::relate_matrix();
        let mut ga = MockGeometry::new(Dimension::False);
        let mut gb = MockGeometry::new(Dimension::A);
        let _tc = TopologyComputer::<_, MockSections>::new(&mut pred, &mut ga, &mut gb);
        assert_eq!(pred.get_im().to_string(), "FFFFFF212");

        // EMPTY vs EMPTY -> FFFFFFFF2
        let mut pred = RelatePredicate::relate_matrix();
        let mut ga = MockGeometry::new(Dimension::False);
        let mut gb = MockGeometry::new(Dimension::False);
        let _tc = TopologyComputer::<_, MockSections>::new(&mut pred, &mut ga, &mut gb);
        assert_eq!(pred.get_im().to_string(), "FFFFFFFF2");
    }

    #[test]
    fn point_line_end_and_area_vertex_updates() {
        let pt = CoordinateXY::new(1.0, 2.0);

        // Point A inside Area B
        let mut pred = RelatePredicate::relate_matrix();
        let mut ga = MockGeometry::new(Dimension::P);
        let mut gb = MockGeometry::new(Dimension::A);
        let mut tc = TopologyComputer::<_, MockSections>::new(&mut pred, &mut ga, &mut gb);
        tc.add_point_on_geometry(GEOM_A, Location::Interior, Dimension::A, &pt)
            .unwrap();
        assert_eq!(pred.get_im().to_string(), "0FFFFF212");

        // Unknown dimension errors cleanly
        let mut pred = RelatePredicate::relate_matrix();
        let mut ga = MockGeometry::new(Dimension::P);
        let mut gb = MockGeometry::new(Dimension::A);
        let mut tc = TopologyComputer::<_, MockSections>::new(&mut pred, &mut ga, &mut gb);
        assert!(tc
            .add_point_on_geometry(GEOM_A, Location::Interior, Dimension::False, &pt)
            .is_err());

        // Line end A in Exterior of Line B -> B/E = 0, I/E = 1
        let mut pred = RelatePredicate::relate_matrix();
        let mut ga = MockGeometry::new(Dimension::L);
        let mut gb = MockGeometry::new(Dimension::L);
        let mut tc = TopologyComputer::<_, MockSections>::new(&mut pred, &mut ga, &mut gb);
        tc.add_line_end_on_geometry(
            GEOM_A,
            Location::Boundary,
            Location::Exterior,
            Dimension::L,
            &pt,
        )
        .unwrap();
        assert_eq!(pred.get_im().to_string(), "FF1FF0FF2");

        // Line end A in Interior of Area B -> B/I = 0, I/I = 1, E/I = 2
        let mut pred = RelatePredicate::relate_matrix();
        let mut ga = MockGeometry::new(Dimension::L);
        let mut gb = MockGeometry::new(Dimension::A);
        let mut tc = TopologyComputer::<_, MockSections>::new(&mut pred, &mut ga, &mut gb);
        tc.add_line_end_on_geometry(
            GEOM_A,
            Location::Boundary,
            Location::Interior,
            Dimension::A,
            &pt,
        )
        .unwrap();
        assert_eq!(pred.get_im().to_string(), "1FF0FF2F2");

        // Area A boundary vertex in Exterior of Area B -> I/E = 2, B/E = 1, E/E = 2
        let mut pred = RelatePredicate::relate_matrix();
        let mut ga = MockGeometry::new(Dimension::A);
        let mut gb = MockGeometry::new(Dimension::A);
        let mut tc = TopologyComputer::<_, MockSections>::new(&mut pred, &mut ga, &mut gb);
        tc.add_area_vertex(
            GEOM_A,
            Location::Boundary,
            Location::Exterior,
            Dimension::A,
            &pt,
        )
        .unwrap();
        assert_eq!(pred.get_im().to_string(), "FF2FF1FF2");

        // Area A interior vertex on Area B boundary -> I/I = 2, I/B = 1, I/E = 2
        let mut pred = RelatePredicate::relate_matrix();
        let mut ga = MockGeometry::new(Dimension::A);
        let mut gb = MockGeometry::new(Dimension::A);
        let mut tc = TopologyComputer::<_, MockSections>::new(&mut pred, &mut ga, &mut gb);
        tc.add_area_vertex(
            GEOM_A,
            Location::Interior,
            Location::Boundary,
            Dimension::A,
            &pt,
        )
        .unwrap();
        assert_eq!(pred.get_im().to_string(), "212FFFFF2");
    }

    #[test]
    fn area_area_crossing_and_node_evaluation() {
        let node_pt = CoordinateXY::new(5.0, 5.0);
        let sec_a = MockSection {
            is_a: GEOM_A,
            is_area: true,
            is_proper: false,
            node_pt,
            v0: Some(CoordinateXY::new(5.0, 1.0)),
            v1: Some(CoordinateXY::new(5.0, 9.0)),
            poly_id: Some(1),
        };
        let sec_b = MockSection {
            is_a: GEOM_B,
            is_area: true,
            is_proper: false,
            node_pt,
            v0: Some(CoordinateXY::new(1.0, 5.0)),
            v1: Some(CoordinateXY::new(9.0, 5.0)),
            poly_id: Some(2),
        };

        let mut pred = RelatePredicate::relate_matrix();
        let mut ga = MockGeometry::new(Dimension::A);
        let mut gb = MockGeometry::new(Dimension::A);
        let mut tc = TopologyComputer::<_, MockSections>::new(&mut pred, &mut ga, &mut gb);
        assert!(tc.is_area_area());
        assert!(tc.is_self_noding_required());

        tc.add_intersection(sec_a, sec_b, &mut ga, &mut gb);
        assert_eq!(tc.node_count(), 1);
        // Crossing area rings set I/I = A (2), node location sets B/B = P (0)
        assert_eq!(tc.predicate().get_im().to_string(), "2FFF0FFF2");

        // Evaluate node edges: On -> B/B = L (1), Left -> I/E = A (2), Right -> E/I = A (2)
        tc.evaluate_nodes(&mut ga, &mut gb);
        assert_eq!(tc.predicate().get_im().to_string(), "2F2F1F2F2");

        // Self-noding skipped when predicate doesn't require it
        let mut inter = RelatePredicate::intersects();
        let tc_inter = TopologyComputer::<_, MockSections>::new(&mut inter, &mut ga, &mut gb);
        assert!(!tc_inter.is_self_noding_required());
    }

    #[test]
    fn point_on_point_and_area_vertex_all_targets_and_geom_b_symmetry() {
        let pt = CoordinateXY::new(3.0, 4.0);

        // Point-on-point interior + exterior (A and B)
        let mut pred = RelatePredicate::relate_matrix();
        let mut ga = MockGeometry::new(Dimension::P);
        let mut gb = MockGeometry::new(Dimension::P);
        let mut tc = TopologyComputer::<_, MockSections>::new(&mut pred, &mut ga, &mut gb);
        tc.add_point_on_point_interior(&pt);
        tc.add_point_on_point_exterior(GEOM_A, None);
        tc.add_point_on_point_exterior(GEOM_B, Some(&pt));
        assert_eq!(tc.predicate().get_im().to_string(), "0F0FFF0F2");

        // Area B vertex on Point A (Boundary) -> B/I=P (flipped: I/B=0), E/I=A(2), E/B=L(1)
        let mut pred = RelatePredicate::relate_matrix();
        let mut ga = MockGeometry::new(Dimension::P);
        let mut gb = MockGeometry::new(Dimension::A);
        let mut tc = TopologyComputer::<_, MockSections>::new(&mut pred, &mut ga, &mut gb);
        tc.add_area_vertex(
            GEOM_B,
            Location::Boundary,
            Location::Interior,
            Dimension::P,
            &pt,
        )
        .unwrap();
        assert_eq!(tc.predicate().get_im().to_string(), "F0FFFF212");

        // Area A interior vertex on Line B interior -> I/I=0, I/E=2
        let mut pred = RelatePredicate::relate_matrix();
        let mut ga = MockGeometry::new(Dimension::A);
        let mut gb = MockGeometry::new(Dimension::L);
        let mut tc = TopologyComputer::<_, MockSections>::new(&mut pred, &mut ga, &mut gb);
        tc.add_area_vertex(
            GEOM_A,
            Location::Interior,
            Location::Interior,
            Dimension::L,
            &pt,
        )
        .unwrap();
        assert_eq!(tc.predicate().get_im().to_string(), "0F2FFFFF2");

        // Area A boundary vertex on Area B interior -> I/I=2, B/I=1, E/I=2
        let mut pred = RelatePredicate::relate_matrix();
        let mut ga = MockGeometry::new(Dimension::A);
        let mut gb = MockGeometry::new(Dimension::A);
        let mut tc = TopologyComputer::<_, MockSections>::new(&mut pred, &mut ga, &mut gb);
        tc.add_area_vertex(
            GEOM_A,
            Location::Boundary,
            Location::Interior,
            Dimension::A,
            &pt,
        )
        .unwrap();
        assert_eq!(tc.predicate().get_im().to_string(), "2FF1FF2F2");

        // Area A boundary vertex on Area B boundary -> B/B=0 only
        let mut pred = RelatePredicate::relate_matrix();
        let mut ga = MockGeometry::new(Dimension::A);
        let mut gb = MockGeometry::new(Dimension::A);
        let mut tc = TopologyComputer::<_, MockSections>::new(&mut pred, &mut ga, &mut gb);
        tc.add_area_vertex(
            GEOM_A,
            Location::Boundary,
            Location::Boundary,
            Dimension::A,
            &pt,
        )
        .unwrap();
        assert_eq!(tc.predicate().get_im().to_string(), "FFFF0FFF2");

        // Unknown dimension on line_end and area_vertex returns IllegalState
        assert!(tc
            .add_line_end_on_geometry(
                GEOM_A,
                Location::Boundary,
                Location::Interior,
                Dimension::DontCare,
                &pt
            )
            .is_err());
        assert!(tc
            .add_area_vertex(
                GEOM_A,
                Location::Boundary,
                Location::Interior,
                Dimension::True,
                &pt
            )
            .is_err());
    }

    #[test]
    fn same_geometry_self_intersection_and_line_line_node_edges() {
        let node_pt = CoordinateXY::new(2.0, 2.0);
        let sec_a0 = MockSection {
            is_a: GEOM_A,
            is_area: false,
            is_proper: true,
            node_pt,
            v0: Some(CoordinateXY::new(0.0, 2.0)),
            v1: Some(CoordinateXY::new(4.0, 2.0)),
            poly_id: None,
        };
        let sec_a1 = MockSection {
            is_a: GEOM_A,
            is_area: false,
            is_proper: true,
            node_pt,
            v0: Some(CoordinateXY::new(2.0, 0.0)),
            v1: Some(CoordinateXY::new(2.0, 4.0)),
            poly_id: None,
        };

        // Same-geometry intersection does not update IM and is skipped in evaluate_nodes
        let mut pred = RelatePredicate::relate_matrix();
        let mut ga = MockGeometry::new(Dimension::L);
        let mut gb = MockGeometry::new(Dimension::L);
        let mut tc = TopologyComputer::<_, MockSections>::new(&mut pred, &mut ga, &mut gb);
        assert!(!tc.is_area_area());
        tc.add_intersection(sec_a0, sec_a1, &mut ga, &mut gb);
        assert_eq!(tc.node_count(), 1);
        assert_eq!(tc.predicate().get_im().to_string(), "FFFFFFFF2");
        tc.evaluate_nodes(&mut ga, &mut gb);
        assert_eq!(tc.predicate().get_im().to_string(), "FFFFFFFF2");

        // Non-area/area node evaluation only updates Position::On (dimension L), not Left/Right (dimension A)
        let sec_a = MockSection {
            is_a: GEOM_A,
            is_area: false,
            is_proper: true,
            node_pt,
            v0: Some(CoordinateXY::new(0.0, 2.0)),
            v1: Some(CoordinateXY::new(4.0, 2.0)),
            poly_id: None,
        };
        let sec_b = MockSection {
            is_a: GEOM_B,
            is_area: false,
            is_proper: true,
            node_pt,
            v0: Some(CoordinateXY::new(2.0, 0.0)),
            v1: Some(CoordinateXY::new(2.0, 4.0)),
            poly_id: None,
        };
        tc.add_intersection(sec_a, sec_b, &mut ga, &mut gb);
        // Node location: I/I = P (0)
        assert_eq!(tc.predicate().get_im().to_string(), "0FFFFFFF2");
        tc.evaluate_nodes(&mut ga, &mut gb);
        // Edge On is B/B -> L (1), Left/Right are NOT applied because !is_area_area()
        assert_eq!(tc.predicate().get_im().to_string(), "0FFF1FFF2");
    }

    #[test]
    fn proper_area_area_and_non_crossing_vertex_touch() {
        let node_pt = CoordinateXY::new(5.0, 5.0);

        // Non-crossing vertex touch (N-E vs S-W): I/I stays False, only B/B = P
        let mut pred = RelatePredicate::relate_matrix();
        let mut ga = MockGeometry::new(Dimension::A);
        let mut gb = MockGeometry::new(Dimension::A);
        let mut tc = TopologyComputer::<_, MockSections>::new(&mut pred, &mut ga, &mut gb);
        let sec_a = MockSection {
            is_a: GEOM_A,
            is_area: true,
            is_proper: false,
            node_pt,
            v0: Some(CoordinateXY::new(5.0, 9.0)),
            v1: Some(CoordinateXY::new(9.0, 5.0)),
            poly_id: Some(1),
        };
        let sec_b = MockSection {
            is_a: GEOM_B,
            is_area: true,
            is_proper: false,
            node_pt,
            v0: Some(CoordinateXY::new(5.0, 1.0)),
            v1: Some(CoordinateXY::new(1.0, 5.0)),
            poly_id: Some(2),
        };
        tc.add_intersection(sec_a, sec_b, &mut ga, &mut gb);
        assert_eq!(tc.predicate().get_im().to_string(), "FFFF0FFF2");

        // Proper area-area intersection sets I/I = A even without vertex crossing check
        let mut pred2 = RelatePredicate::relate_matrix();
        let mut tc2 = TopologyComputer::<_, MockSections>::new(&mut pred2, &mut ga, &mut gb);
        let sec_ap = MockSection {
            is_a: GEOM_A,
            is_area: true,
            is_proper: true,
            node_pt,
            v0: None,
            v1: None,
            poly_id: Some(1),
        };
        let sec_bp = MockSection {
            is_a: GEOM_B,
            is_area: true,
            is_proper: true,
            node_pt,
            v0: None,
            v1: None,
            poly_id: Some(2),
        };
        tc2.add_intersection(sec_ap, sec_bp, &mut ga, &mut gb);
        assert_eq!(tc2.predicate().get_im().to_string(), "2FFF0FFF2");

        // Dynamic dispatch via &mut dyn TopologyPredicate works seamlessly
        let mut touches = RelatePredicate::touches();
        touches.init_dims(Dimension::A, Dimension::A);
        let dyn_pred: &mut dyn TopologyPredicate = &mut touches;
        let mut tc_dyn = TopologyComputer::<_, MockSections>::new(dyn_pred, &mut ga, &mut gb);
        let sec_ap2 = MockSection {
            is_a: GEOM_A,
            is_area: true,
            is_proper: true,
            node_pt,
            v0: None,
            v1: None,
            poly_id: Some(1),
        };
        let sec_bp2 = MockSection {
            is_a: GEOM_B,
            is_area: true,
            is_proper: true,
            node_pt,
            v0: None,
            v1: None,
            poly_id: Some(2),
        };
        tc_dyn.add_intersection(sec_ap2, sec_bp2, &mut ga, &mut gb);
        // Touches short-circuited false as soon as I/I became A
        assert!(tc_dyn.is_result_known());
        assert!(!tc_dyn.get_result());
    }
}
