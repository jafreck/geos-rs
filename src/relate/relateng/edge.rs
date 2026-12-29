//! Directed edge topology around a `RelateNode` (`geos::operation::relateng::RelateEdge`)
//! matching GEOS 3.15.1 (`include/geos/operation/relateng/RelateEdge.h` and
//! `src/operation/relateng/RelateEdge.cpp`).

use std::fmt;

use crate::algorithm::PolygonNodeTopology;
use crate::core::{CoordinateXY, Dimension, Location, Position};

use super::topology_computer::TopologyEdge;
use super::{GEOM_A, GEOM_B};

/// Represents a directed edge incident to a [`super::node::RelateNode`], storing the
/// topological [`Location`] on the edge (`On`) and on each side (`Left`, `Right`) for
/// both input geometries A and B (`geos::operation::relateng::RelateEdge`).
#[derive(Debug, Clone, PartialEq)]
pub struct RelateEdge {
    node_pt: CoordinateXY,
    dir_pt: CoordinateXY,

    a_dim: i32,
    a_loc_left: Location,
    a_loc_right: Location,
    a_loc_line: Location,

    b_dim: i32,
    b_loc_left: Location,
    b_loc_right: Location,
    b_loc_line: Location,
}

impl RelateEdge {
    /// Edge direction constant indicating forward orientation (exiting the node).
    pub const IS_FORWARD: bool = true;
    /// Edge direction constant indicating reverse orientation (entering the node).
    pub const IS_REVERSE: bool = false;
    /// Sentinel dimension value indicating that the edge is not yet labeled for a geometry.
    pub const DIM_UNKNOWN: i32 = -1;
    /// Sentinel location indicating that a side/on location is not yet known.
    const LOC_UNKNOWN: Location = Location::None;

    /// Creates a new area edge incident to `node_pt` in direction `dir_pt`.
    pub fn new_area(
        node_pt: CoordinateXY,
        dir_pt: CoordinateXY,
        is_a: bool,
        is_forward: bool,
    ) -> Self {
        let mut edge = Self::unlabeled(node_pt, dir_pt);
        edge.set_locations_area(is_a, is_forward);
        edge
    }

    /// Creates a new line edge incident to `node_pt` in direction `dir_pt`.
    pub fn new_line(node_pt: CoordinateXY, dir_pt: CoordinateXY, is_a: bool) -> Self {
        let mut edge = Self::unlabeled(node_pt, dir_pt);
        edge.set_locations_line(is_a);
        edge
    }

    /// Creates a new area edge with explicit left, right, and on-line locations.
    pub fn with_locations(
        node_pt: CoordinateXY,
        dir_pt: CoordinateXY,
        is_a: bool,
        loc_left: Location,
        loc_right: Location,
        loc_line: Location,
    ) -> Self {
        let mut edge = Self::unlabeled(node_pt, dir_pt);
        edge.set_locations(is_a, loc_left, loc_right, loc_line);
        edge
    }

    /// Creates either an area edge (`dim == Dimension::A`) or a line edge
    /// (`RelateEdge::create`).
    pub fn create(
        node_pt: CoordinateXY,
        dir_pt: CoordinateXY,
        is_a: bool,
        dim: Dimension,
        is_forward: bool,
    ) -> Self {
        if dim == Dimension::A {
            Self::new_area(node_pt, dir_pt, is_a, is_forward)
        } else {
            Self::new_line(node_pt, dir_pt, is_a)
        }
    }

    const fn unlabeled(node_pt: CoordinateXY, dir_pt: CoordinateXY) -> Self {
        Self {
            node_pt,
            dir_pt,
            a_dim: Self::DIM_UNKNOWN,
            a_loc_left: Self::LOC_UNKNOWN,
            a_loc_right: Self::LOC_UNKNOWN,
            a_loc_line: Self::LOC_UNKNOWN,
            b_dim: Self::DIM_UNKNOWN,
            b_loc_left: Self::LOC_UNKNOWN,
            b_loc_right: Self::LOC_UNKNOWN,
            b_loc_line: Self::LOC_UNKNOWN,
        }
    }

    /// Returns the origin node coordinate of this edge.
    #[inline]
    pub const fn node_pt(&self) -> CoordinateXY {
        self.node_pt
    }

    /// Returns the direction point of this edge.
    #[inline]
    pub const fn dir_pt(&self) -> CoordinateXY {
        self.dir_pt
    }

    /// Finds the index of the first edge in `edges` that has a known label for geometry `is_a`
    /// (`RelateEdge::findKnownEdgeIndex`).
    pub fn find_known_edge_index(edges: &[Self], is_a: bool) -> Option<usize> {
        edges.iter().position(|e| e.is_known(is_a))
    }

    /// Marks every edge in `edges` as lying entirely in the interior of area geometry `is_a`
    /// (`RelateEdge::setAreaInterior`).
    pub fn set_area_interior_all(edges: &mut [Self], is_a: bool) {
        for e in edges {
            e.set_area_interior(is_a);
        }
    }

    /// Returns `true` if geometry `is_a` has [`Location::Interior`] at `position` on this edge.
    #[inline]
    pub const fn is_interior(&self, is_a: bool, position: Position) -> bool {
        matches!(self.location(is_a, position), Location::Interior)
    }

    /// Returns the [`Location`] of geometry `is_a` at `position` (`Left`, `Right`, or `On`).
    #[inline]
    pub const fn location(&self, is_a: bool, position: Position) -> Location {
        if is_a {
            match position {
                Position::Left => self.a_loc_left,
                Position::Right => self.a_loc_right,
                Position::On => self.a_loc_line,
            }
        } else {
            match position {
                Position::Left => self.b_loc_left,
                Position::Right => self.b_loc_right,
                Position::On => self.b_loc_line,
            }
        }
    }

    /// Compares this edge's CCW angle around `node_pt` against the vector `node_pt -> edge_dir_pt`
    /// (`RelateEdge::compareToEdge`).
    #[inline]
    pub fn compare_to_edge(&self, edge_dir_pt: &CoordinateXY) -> i32 {
        PolygonNodeTopology::compare_angle(&self.node_pt, &self.dir_pt, edge_dir_pt)
    }

    /// Sets the dimension and all three locations (`Left`, `Right`, `On`) for geometry `is_a`.
    #[inline]
    pub fn set_dim_locations(&mut self, is_a: bool, dim: Dimension, loc: Location) {
        if is_a {
            self.a_dim = dim.as_i32();
            self.a_loc_left = loc;
            self.a_loc_right = loc;
            self.a_loc_line = loc;
        } else {
            self.b_dim = dim.as_i32();
            self.b_loc_left = loc;
            self.b_loc_right = loc;
            self.b_loc_line = loc;
        }
    }

    /// Sets all three locations (`Left`, `Right`, `On`) of geometry `is_a` to [`Location::Interior`].
    #[inline]
    pub fn set_area_interior(&mut self, is_a: bool) {
        if is_a {
            self.a_loc_left = Location::Interior;
            self.a_loc_right = Location::Interior;
            self.a_loc_line = Location::Interior;
        } else {
            self.b_loc_left = Location::Interior;
            self.b_loc_right = Location::Interior;
            self.b_loc_line = Location::Interior;
        }
    }

    /// Sets the location of geometry `is_a` at `pos` (`Left`, `Right`, or `On`).
    #[inline]
    pub fn set_location(&mut self, is_a: bool, pos: Position, loc: Location) {
        match pos {
            Position::Left => self.set_left(is_a, loc),
            Position::Right => self.set_right(is_a, loc),
            Position::On => self.set_on(is_a, loc),
        }
    }

    /// Sets `Left`, `Right`, and `On` locations for geometry `is_a` to `loc`.
    #[inline]
    pub fn set_all_locations(&mut self, is_a: bool, loc: Location) {
        self.set_left(is_a, loc);
        self.set_right(is_a, loc);
        self.set_on(is_a, loc);
    }

    /// Sets any currently unknown (`Location::None`) locations for geometry `is_a` to `loc`.
    #[inline]
    pub fn set_unknown_locations(&mut self, is_a: bool, loc: Location) {
        if !self.is_known_pos(is_a, Position::Left) {
            self.set_location(is_a, Position::Left, loc);
        }
        if !self.is_known_pos(is_a, Position::Right) {
            self.set_location(is_a, Position::Right, loc);
        }
        if !self.is_known_pos(is_a, Position::On) {
            self.set_location(is_a, Position::On, loc);
        }
    }

    /// Merges a collinear edge contribution from geometry `is_a` with dimension `dim`
    /// and direction `is_forward` into this edge (`RelateEdge::merge`).
    pub fn merge(&mut self, is_a: bool, dim: Dimension, is_forward: bool) {
        let (loc_edge, loc_left, loc_right) = if dim == Dimension::A {
            (
                Location::Boundary,
                if is_forward {
                    Location::Exterior
                } else {
                    Location::Interior
                },
                if is_forward {
                    Location::Interior
                } else {
                    Location::Exterior
                },
            )
        } else {
            (Location::Interior, Location::Exterior, Location::Exterior)
        };

        if !self.is_known(is_a) {
            self.set_dimension(is_a, dim.as_i32());
            self.set_on(is_a, loc_edge);
            self.set_left(is_a, loc_left);
            self.set_right(is_a, loc_right);
            return;
        }

        // Assert: node-dirpt is collinear with node-pt
        self.merge_dim_edge_loc(is_a, loc_edge);
        self.merge_side_location(is_a, Position::Left, loc_left);
        self.merge_side_location(is_a, Position::Right, loc_right);
    }

    /// Area edges override Line edges (`RelateEdge::mergeDimEdgeLoc`).
    fn merge_dim_edge_loc(&mut self, is_a: bool, loc_edge: Location) {
        let dim = if loc_edge == Location::Boundary {
            Dimension::A.as_i32()
        } else {
            Dimension::L.as_i32()
        };
        if dim == Dimension::A.as_i32() && self.dimension(is_a) == Dimension::L.as_i32() {
            self.set_dimension(is_a, dim);
            self.set_on(is_a, Location::Boundary);
        }
    }

    fn merge_side_location(&mut self, is_a: bool, pos: Position, loc: Location) {
        let curr_loc = self.location(is_a, pos);
        // INTERIOR takes precedence over EXTERIOR
        if curr_loc != Location::Interior {
            self.set_location(is_a, pos, loc);
        }
    }

    #[inline]
    fn set_locations(
        &mut self,
        is_a: bool,
        loc_left: Location,
        loc_right: Location,
        loc_line: Location,
    ) {
        if is_a {
            self.a_dim = Dimension::A.as_i32();
            self.a_loc_left = loc_left;
            self.a_loc_right = loc_right;
            self.a_loc_line = loc_line;
        } else {
            self.b_dim = Dimension::A.as_i32();
            self.b_loc_left = loc_left;
            self.b_loc_right = loc_right;
            self.b_loc_line = loc_line;
        }
    }

    #[inline]
    fn set_locations_line(&mut self, is_a: bool) {
        if is_a {
            self.a_dim = Dimension::L.as_i32();
            self.a_loc_left = Location::Exterior;
            self.a_loc_right = Location::Exterior;
            self.a_loc_line = Location::Interior;
        } else {
            self.b_dim = Dimension::L.as_i32();
            self.b_loc_left = Location::Exterior;
            self.b_loc_right = Location::Exterior;
            self.b_loc_line = Location::Interior;
        }
    }

    #[inline]
    fn set_locations_area(&mut self, is_a: bool, is_forward: bool) {
        let loc_left = if is_forward {
            Location::Exterior
        } else {
            Location::Interior
        };
        let loc_right = if is_forward {
            Location::Interior
        } else {
            Location::Exterior
        };
        if is_a {
            self.a_dim = Dimension::A.as_i32();
            self.a_loc_left = loc_left;
            self.a_loc_right = loc_right;
            self.a_loc_line = Location::Boundary;
        } else {
            self.b_dim = Dimension::A.as_i32();
            self.b_loc_left = loc_left;
            self.b_loc_right = loc_right;
            self.b_loc_line = Location::Boundary;
        }
    }

    #[inline]
    fn set_dimension(&mut self, is_a: bool, dimension: i32) {
        if is_a {
            self.a_dim = dimension;
        } else {
            self.b_dim = dimension;
        }
    }

    #[inline]
    fn set_left(&mut self, is_a: bool, loc: Location) {
        if is_a {
            self.a_loc_left = loc;
        } else {
            self.b_loc_left = loc;
        }
    }

    #[inline]
    fn set_right(&mut self, is_a: bool, loc: Location) {
        if is_a {
            self.a_loc_right = loc;
        } else {
            self.b_loc_right = loc;
        }
    }

    #[inline]
    fn set_on(&mut self, is_a: bool, loc: Location) {
        if is_a {
            self.a_loc_line = loc;
        } else {
            self.b_loc_line = loc;
        }
    }

    #[inline]
    const fn dimension(&self, is_a: bool) -> i32 {
        if is_a {
            self.a_dim
        } else {
            self.b_dim
        }
    }

    /// Returns `true` if this edge has been labeled for geometry `is_a`.
    #[inline]
    pub const fn is_known(&self, is_a: bool) -> bool {
        self.dimension(is_a) != Self::DIM_UNKNOWN
    }

    #[inline]
    const fn is_known_pos(&self, is_a: bool, pos: Position) -> bool {
        !matches!(self.location(is_a, pos), Self::LOC_UNKNOWN)
    }

    fn location_string(&self, is_a: bool) -> String {
        format!(
            "{}{}{}",
            self.location(is_a, Position::Left),
            self.location(is_a, Position::On),
            self.location(is_a, Position::Right),
        )
    }
}

impl TopologyEdge for RelateEdge {
    #[inline]
    fn location(&self, is_a: bool, pos: Position) -> Location {
        RelateEdge::location(self, is_a, pos)
    }
}

impl fmt::Display for RelateEdge {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "LINESTRING ({} {}, {} {}) - A:{}/B:{}",
            self.node_pt.x,
            self.node_pt.y,
            self.dir_pt.x,
            self.dir_pt.y,
            self.location_string(GEOM_A),
            self.location_string(GEOM_B),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn create_line_and_area_edges_and_merge() {
        let origin = CoordinateXY::new(0.0, 0.0);
        let east = CoordinateXY::new(1.0, 0.0);
        let north = CoordinateXY::new(0.0, 1.0);

        let mut e = RelateEdge::create(origin, east, GEOM_A, Dimension::L, false);
        assert!(e.is_known(GEOM_A));
        assert!(!e.is_known(GEOM_B));
        assert_eq!(e.location(GEOM_A, Position::Left), Location::Exterior);
        assert_eq!(e.location(GEOM_A, Position::On), Location::Interior);
        assert_eq!(e.location(GEOM_A, Position::Right), Location::Exterior);
        assert_eq!(e.compare_to_edge(&north), -1);

        // Merging an area edge on A overrides line edge dim & On location
        e.merge(GEOM_A, Dimension::A, RelateEdge::IS_FORWARD);
        assert_eq!(e.location(GEOM_A, Position::On), Location::Boundary);
        assert_eq!(e.location(GEOM_A, Position::Left), Location::Exterior);
        assert_eq!(e.location(GEOM_A, Position::Right), Location::Interior);

        // Merging opposite-direction area edge on A sets both sides to Interior
        e.merge(GEOM_A, Dimension::A, RelateEdge::IS_REVERSE);
        assert_eq!(e.location(GEOM_A, Position::Left), Location::Interior);
        assert_eq!(e.location(GEOM_A, Position::Right), Location::Interior);
        assert!(e.is_interior(GEOM_A, Position::Left));

        // Unknown locations on B can be propagated
        e.set_unknown_locations(GEOM_B, Location::Exterior);
        assert_eq!(e.location(GEOM_B, Position::Left), Location::Exterior);
        assert_eq!(e.location(GEOM_B, Position::On), Location::Exterior);
        assert_eq!(e.location(GEOM_B, Position::Right), Location::Exterior);
    }

    #[test]
    fn find_known_and_set_area_interior_all() {
        let o = CoordinateXY::new(0.0, 0.0);
        let mut edges = vec![
            RelateEdge::new_line(o, CoordinateXY::new(1.0, 0.0), GEOM_B),
            RelateEdge::new_area(o, CoordinateXY::new(0.0, 1.0), GEOM_A, true),
        ];
        assert_eq!(RelateEdge::find_known_edge_index(&edges, GEOM_A), Some(1));
        assert_eq!(RelateEdge::find_known_edge_index(&edges, GEOM_B), Some(0));

        RelateEdge::set_area_interior_all(&mut edges, GEOM_B);
        for e in &edges {
            assert_eq!(e.location(GEOM_B, Position::Left), Location::Interior);
            assert_eq!(e.location(GEOM_B, Position::On), Location::Interior);
            assert_eq!(e.location(GEOM_B, Position::Right), Location::Interior);
        }
    }
}
