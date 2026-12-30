//! Topological labeling, depth tracking, and base graph component state matching GEOS 3.15.1:
//! - [`TopologyLocation`] (`include/geos/geomgraph/TopologyLocation.h`, `src/geomgraph/TopologyLocation.cpp`)
//! - [`Label`] (`include/geos/geomgraph/Label.h`, `src/geomgraph/Label.cpp`)
//! - [`Depth`] (`include/geos/geomgraph/Depth.h`, `src/geomgraph/Depth.cpp`)
//! - [`GraphComponentData`] & [`GraphComponent`] (`include/geos/geomgraph/GraphComponent.h`,
//!   `src/geomgraph/GraphComponent.cpp`)

use std::fmt;

use crate::core::{IntersectionMatrix, Location, Position};

// ============================================================================
// TopologyLocation
// ============================================================================

/// The labelling of a [`GraphComponent`]'s topological relationship to a single `Geometry`
/// (`geos::geomgraph::TopologyLocation`).
///
/// For an area edge, three positions are stored: `[ON, LEFT, RIGHT]`.
/// For a line edge or node, a single position is stored: `[ON]`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct TopologyLocation {
    location: [Location; 3],
    location_size: u8,
}

impl Default for TopologyLocation {
    #[inline]
    fn default() -> Self {
        Self::new_line(Location::None)
    }
}

impl TopologyLocation {
    /// Constructs an area `TopologyLocation` with `(on, left, right)` locations.
    #[inline]
    pub const fn new_area(on: Location, left: Location, right: Location) -> Self {
        Self {
            location: [on, left, right],
            location_size: 3,
        }
    }

    /// Constructs a line/node `TopologyLocation` with a single `on` location.
    #[inline]
    pub const fn new_line(on: Location) -> Self {
        Self {
            location: [on, Location::None, Location::None],
            location_size: 1,
        }
    }

    /// Gets the [`Location`] at `pos_index` (`0 = ON`, `1 = LEFT`, `2 = RIGHT`),
    /// returning [`Location::None`] if out of range for this location's size.
    #[inline]
    pub const fn get_index(&self, pos_index: usize) -> Location {
        if pos_index < self.location_size as usize {
            self.location[pos_index]
        } else {
            Location::None
        }
    }

    /// Gets the [`Location`] at `position`.
    #[inline]
    pub const fn get(&self, position: Position) -> Location {
        self.get_index(position.as_index())
    }

    /// Gets the `ON` [`Location`].
    #[inline]
    pub const fn on(&self) -> Location {
        self.get_index(Position::On.as_index())
    }

    /// Returns `true` if all active locations are [`Location::None`].
    #[inline]
    pub fn is_null(&self) -> bool {
        self.location[..self.location_size as usize]
            .iter()
            .all(|&loc| loc == Location::None)
    }

    /// Returns `true` if any active location is [`Location::None`].
    #[inline]
    pub fn is_any_null(&self) -> bool {
        self.location[..self.location_size as usize].contains(&Location::None)
    }

    /// Returns `true` if the stored location at `loc_index` equals `other`'s location at `loc_index`.
    #[inline]
    pub const fn is_equal_on_side(&self, other: &Self, loc_index: usize) -> bool {
        self.location[loc_index] as i8 == other.location[loc_index] as i8
    }

    /// Returns `true` if this is an area location (`location_size > 1`).
    #[inline]
    pub const fn is_area(&self) -> bool {
        self.location_size > 1
    }

    /// Returns `true` if this is a line/node location (`location_size == 1`).
    #[inline]
    pub const fn is_line(&self) -> bool {
        self.location_size == 1
    }

    /// Swaps the `LEFT` and `RIGHT` locations if this is an area location.
    #[inline]
    pub fn flip(&mut self) {
        if self.location_size <= 1 {
            return;
        }
        self.location
            .swap(Position::Left.as_index(), Position::Right.as_index());
    }

    /// Sets all location slots to `loc_value`.
    #[inline]
    pub fn set_all_locations(&mut self, loc_value: Location) {
        self.location = [loc_value; 3];
    }

    /// Sets any active location slot that is currently [`Location::None`] to `loc_value`.
    #[inline]
    pub fn set_all_locations_if_null(&mut self, loc_value: Location) {
        for i in 0..self.location_size as usize {
            if self.location[i] == Location::None {
                self.location[i] = loc_value;
            }
        }
    }

    /// Sets the location at `loc_index` (`0 = ON`, `1 = LEFT`, `2 = RIGHT`).
    #[inline]
    pub fn set_location_index(&mut self, loc_index: usize, loc_value: Location) {
        self.location[loc_index] = loc_value;
    }

    /// Sets the location at `position`.
    #[inline]
    pub fn set_location(&mut self, position: Position, loc_value: Location) {
        self.location[position.as_index()] = loc_value;
    }

    /// Sets the `ON` location.
    #[inline]
    pub fn set_on(&mut self, loc_value: Location) {
        self.location[Position::On.as_index()] = loc_value;
    }

    /// Returns the underlying 3-element location array `[ON, LEFT, RIGHT]`.
    #[inline]
    pub const fn locations(&self) -> &[Location; 3] {
        &self.location
    }

    /// Sets `ON`, `LEFT`, and `RIGHT` locations (requires an area `TopologyLocation`).
    #[inline]
    pub fn set_locations(&mut self, on: Location, left: Location, right: Location) {
        debug_assert!(self.location_size >= 3);
        self.location[Position::On.as_index()] = on;
        self.location[Position::Left.as_index()] = left;
        self.location[Position::Right.as_index()] = right;
    }

    /// Returns `true` if every active position equals `loc`.
    #[inline]
    pub fn all_positions_equal(&self, loc: Location) -> bool {
        self.location[..self.location_size as usize]
            .iter()
            .all(|&v| v == loc)
    }

    /// Updates only the `Location::None` attributes of `self` with attributes from `other`.
    ///
    /// If `other` is an area location and `self` is a line location, `self` is promoted
    /// to an area location first.
    pub fn merge(&mut self, other: &Self) {
        let sz = self.location_size as usize;
        let glsz = other.location_size as usize;
        if glsz > sz {
            self.location_size = 3;
            self.location[Position::Left.as_index()] = Location::None;
            self.location[Position::Right.as_index()] = Location::None;
        }
        let max_index = (self.location_size as usize).min(glsz);
        for i in 0..max_index {
            if self.location[i] == Location::None {
                self.location[i] = other.location[i];
            }
        }
    }
}

impl fmt::Display for TopologyLocation {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.location_size > 1 {
            write!(f, "{}", self.location[Position::Left.as_index()])?;
        }
        write!(f, "{}", self.location[Position::On.as_index()])?;
        if self.location_size > 1 {
            write!(f, "{}", self.location[Position::Right.as_index()])?;
        }
        Ok(())
    }
}

// ============================================================================
// Label
// ============================================================================

/// Topological relationship of a graph component to up to two geometries (`0` and `1`)
/// (`geos::geomgraph::Label`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Label {
    elt: [TopologyLocation; 2],
}

impl Default for Label {
    /// Initializes both geometry locations to line [`Location::None`].
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl Label {
    /// Initializes both geometry locations to line [`Location::None`].
    #[inline]
    pub const fn new() -> Self {
        Self {
            elt: [
                TopologyLocation::new_line(Location::None),
                TopologyLocation::new_line(Location::None),
            ],
        }
    }

    /// Converts a `Label` to a line label (dropping side locations).
    #[inline]
    pub fn to_line_label(label: &Self) -> Self {
        let mut line_label = Self::with_on(Location::None);
        for i in 0..2 {
            line_label.set_on(i, label.get_on(i));
        }
        line_label
    }

    /// Constructs a `Label` with a single `on_loc` for both geometries.
    #[inline]
    pub const fn with_on(on_loc: Location) -> Self {
        Self {
            elt: [
                TopologyLocation::new_line(on_loc),
                TopologyLocation::new_line(on_loc),
            ],
        }
    }

    /// Constructs a `Label` with `on_loc` for `geom_index` (`0` or `1`) and `Location::None`
    /// for the other geometry.
    #[inline]
    pub fn with_geom_on(geom_index: usize, on_loc: Location) -> Self {
        debug_assert!(geom_index < 2);
        let mut lbl = Self::new();
        lbl.elt[geom_index].set_on(on_loc);
        lbl
    }

    /// Constructs an area `Label` with `(on_loc, left_loc, right_loc)` for both geometries.
    #[inline]
    pub const fn with_area(on_loc: Location, left_loc: Location, right_loc: Location) -> Self {
        Self {
            elt: [
                TopologyLocation::new_area(on_loc, left_loc, right_loc),
                TopologyLocation::new_area(on_loc, left_loc, right_loc),
            ],
        }
    }

    /// Constructs an area `Label` with `(on_loc, left_loc, right_loc)` for `geom_index` (`0` or `1`)
    /// and area `(None, None, None)` for the other geometry (matching GEOS C++ semantics).
    #[inline]
    pub fn with_geom_area(
        geom_index: usize,
        on_loc: Location,
        left_loc: Location,
        right_loc: Location,
    ) -> Self {
        debug_assert!(geom_index < 2);
        let mut lbl = Self {
            elt: [
                TopologyLocation::new_area(Location::None, Location::None, Location::None),
                TopologyLocation::new_area(Location::None, Location::None, Location::None),
            ],
        };
        lbl.elt[geom_index].set_locations(on_loc, left_loc, right_loc);
        lbl
    }

    /// Flips `LEFT` and `RIGHT` side locations for both geometries.
    #[inline]
    pub fn flip(&mut self) {
        self.elt[0].flip();
        self.elt[1].flip();
    }

    /// Merges `other` into `self`, filling in `Location::None` entries.
    #[inline]
    pub fn merge(&mut self, other: &Self) {
        self.elt[0].merge(&other.elt[0]);
        self.elt[1].merge(&other.elt[1]);
    }

    /// Returns the number of geometries (`0`, `1`, or `2`) with non-null locations in this label.
    #[inline]
    pub fn geometry_count(&self) -> usize {
        usize::from(!self.elt[0].is_null()) + usize::from(!self.elt[1].is_null())
    }

    /// Returns the [`Location`] for `geom_index` at `position`.
    #[inline]
    pub const fn get_location(&self, geom_index: usize, position: Position) -> Location {
        self.elt[geom_index].get(position)
    }

    /// Returns the [`Location`] for `geom_index` at numeric position index (`0`, `1`, `2`).
    #[inline]
    pub const fn get_location_index(&self, geom_index: usize, pos_index: usize) -> Location {
        self.elt[geom_index].get_index(pos_index)
    }

    /// Returns the `ON` [`Location`] for `geom_index`.
    #[inline]
    pub const fn get_on(&self, geom_index: usize) -> Location {
        self.elt[geom_index].on()
    }

    /// Sets the [`Location`] for `geom_index` at `position`.
    #[inline]
    pub fn set_location(&mut self, geom_index: usize, position: Position, location: Location) {
        debug_assert!(geom_index < 2);
        self.elt[geom_index].set_location(position, location);
    }

    /// Sets the `ON` [`Location`] for `geom_index`.
    #[inline]
    pub fn set_on(&mut self, geom_index: usize, location: Location) {
        debug_assert!(geom_index < 2);
        self.elt[geom_index].set_on(location);
    }

    /// Sets all location slots of `geom_index` to `location`.
    #[inline]
    pub fn set_all_locations(&mut self, geom_index: usize, location: Location) {
        debug_assert!(geom_index < 2);
        self.elt[geom_index].set_all_locations(location);
    }

    /// Sets all null active location slots of `geom_index` to `location`.
    #[inline]
    pub fn set_all_locations_if_null(&mut self, geom_index: usize, location: Location) {
        debug_assert!(geom_index < 2);
        self.elt[geom_index].set_all_locations_if_null(location);
    }

    /// Sets all null active location slots of both geometries to `location`.
    #[inline]
    pub fn set_all_locations_if_null_both(&mut self, location: Location) {
        self.set_all_locations_if_null(0, location);
        self.set_all_locations_if_null(1, location);
    }

    /// Returns `true` if `geom_index`'s [`TopologyLocation`] is null.
    #[inline]
    pub fn is_null_for(&self, geom_index: usize) -> bool {
        debug_assert!(geom_index < 2);
        self.elt[geom_index].is_null()
    }

    /// Returns `true` if both geometry locations are null.
    #[inline]
    pub fn is_null(&self) -> bool {
        self.elt[0].is_null() && self.elt[1].is_null()
    }

    /// Returns `true` if `geom_index` has any null active location.
    #[inline]
    pub fn is_any_null(&self, geom_index: usize) -> bool {
        debug_assert!(geom_index < 2);
        self.elt[geom_index].is_any_null()
    }

    /// Returns `true` if either geometry has an area location.
    #[inline]
    pub const fn is_area(&self) -> bool {
        self.elt[0].is_area() || self.elt[1].is_area()
    }

    /// Returns `true` if `geom_index` has an area location.
    #[inline]
    pub const fn is_area_for(&self, geom_index: usize) -> bool {
        self.elt[geom_index].is_area()
    }

    /// Returns `true` if `geom_index` has a line location.
    #[inline]
    pub const fn is_line_for(&self, geom_index: usize) -> bool {
        self.elt[geom_index].is_line()
    }

    /// Returns `true` if both geometries have equal locations on `side`.
    #[inline]
    pub const fn is_equal_on_side(&self, other: &Self, side: Position) -> bool {
        let idx = side.as_index();
        self.elt[0].is_equal_on_side(&other.elt[0], idx)
            && self.elt[1].is_equal_on_side(&other.elt[1], idx)
    }

    /// Returns `true` if every active position of `geom_index` equals `loc`.
    #[inline]
    pub fn all_positions_equal(&self, geom_index: usize, loc: Location) -> bool {
        debug_assert!(geom_index < 2);
        self.elt[geom_index].all_positions_equal(loc)
    }

    /// Converts `geom_index`'s location from an area location to a line location.
    #[allow(clippy::wrong_self_convention)]
    #[inline]
    pub fn to_line(&mut self, geom_index: usize) {
        debug_assert!(geom_index < 2);
        if self.elt[geom_index].is_area() {
            let on = self.elt[geom_index].locations()[0];
            self.elt[geom_index] = TopologyLocation::new_line(on);
        }
    }

    /// Returns the underlying [`TopologyLocation`] for `geom_index`.
    #[inline]
    pub const fn topology_location(&self, geom_index: usize) -> &TopologyLocation {
        &self.elt[geom_index]
    }
}

impl fmt::Display for Label {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "A:{} B:{}", self.elt[0], self.elt[1])
    }
}

// ============================================================================
// Depth
// ============================================================================

/// Records the topological depth of the sides of an `Edge` for up to two geometries
/// (`geos::geomgraph::Depth`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Depth {
    depth: [[i32; 3]; 2],
}

impl Default for Depth {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl Depth {
    /// Sentinel value for an uninitialized depth (`Depth::NULL_VALUE = -1`).
    pub const NULL_VALUE: i32 = -1;

    /// Converts a [`Location`] to its depth contribution (`Exterior => 0`, `Interior => 1`,
    /// otherwise [`Self::NULL_VALUE`]).
    #[inline]
    pub const fn depth_at_location(location: Location) -> i32 {
        match location {
            Location::Exterior => 0,
            Location::Interior => 1,
            Location::Boundary | Location::None => Self::NULL_VALUE,
        }
    }

    /// Creates a new `Depth` with all entries initialized to [`Self::NULL_VALUE`].
    #[inline]
    pub const fn new() -> Self {
        Self {
            depth: [[Self::NULL_VALUE; 3]; 2],
        }
    }

    /// Returns the depth for `(geom_index, position)`.
    #[inline]
    pub const fn get_depth(&self, geom_index: usize, position: Position) -> i32 {
        self.depth[geom_index][position.as_index()]
    }

    /// Returns the depth for `(geom_index, pos_index)`.
    #[inline]
    pub const fn get_depth_index(&self, geom_index: usize, pos_index: usize) -> i32 {
        self.depth[geom_index][pos_index]
    }

    /// Sets the depth for `(geom_index, position)`.
    #[inline]
    pub fn set_depth(&mut self, geom_index: usize, position: Position, depth_value: i32) {
        self.depth[geom_index][position.as_index()] = depth_value;
    }

    /// Returns the [`Location`] corresponding to the stored depth (`<= 0 => Exterior`, `> 0 => Interior`).
    #[inline]
    pub const fn get_location(&self, geom_index: usize, position: Position) -> Location {
        if self.depth[geom_index][position.as_index()] <= 0 {
            Location::Exterior
        } else {
            Location::Interior
        }
    }

    /// Increments the depth for `(geom_index, position)` if `location == Location::Interior`.
    #[inline]
    pub fn add_location(&mut self, geom_index: usize, position: Position, location: Location) {
        if location == Location::Interior {
            self.depth[geom_index][position.as_index()] += 1;
        }
    }

    /// Returns `true` if all depths are [`Self::NULL_VALUE`].
    #[inline]
    pub fn is_null(&self) -> bool {
        for row in &self.depth {
            for &v in row {
                if v != Self::NULL_VALUE {
                    return false;
                }
            }
        }
        true
    }

    /// Returns `true` if the depth for `geom_index` is uninitialized (checking `Position::Left`).
    #[inline]
    pub const fn is_null_for(&self, geom_index: usize) -> bool {
        self.depth[geom_index][Position::Left.as_index()] == Self::NULL_VALUE
    }

    /// Returns `true` if the depth for `(geom_index, position)` is [`Self::NULL_VALUE`].
    #[inline]
    pub const fn is_null_at(&self, geom_index: usize, position: Position) -> bool {
        self.depth[geom_index][position.as_index()] == Self::NULL_VALUE
    }

    /// Returns the depth delta `depth[RIGHT] - depth[LEFT]` for `geom_index`.
    #[inline]
    pub const fn delta(&self, geom_index: usize) -> i32 {
        self.depth[geom_index][Position::Right.as_index()]
            - self.depth[geom_index][Position::Left.as_index()]
    }

    /// Normalizes the depths for each non-null geometry to `{0, 1}`.
    pub fn normalize(&mut self) {
        for i in 0..2 {
            if !self.is_null_for(i) {
                let mut min_depth = self.depth[i][1];
                if self.depth[i][2] < min_depth {
                    min_depth = self.depth[i][2];
                }
                if min_depth < 0 {
                    min_depth = 0;
                }
                for d in &mut self.depth[i][1..3] {
                    *d = i32::from(*d > min_depth);
                }
            }
        }
    }

    /// Accumulates side locations from `lbl` into this `Depth`.
    pub fn add_label(&mut self, lbl: &Label) {
        for i in 0..2 {
            for pos in [Position::Left, Position::Right] {
                let j = pos.as_index();
                let loc = lbl.get_location(i, pos);
                if loc == Location::Exterior || loc == Location::Interior {
                    if self.is_null_at(i, pos) {
                        self.depth[i][j] = Self::depth_at_location(loc);
                    } else {
                        self.depth[i][j] += Self::depth_at_location(loc);
                    }
                }
            }
        }
    }
}

impl fmt::Display for Depth {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "A:{},{} B:{},{}]",
            self.depth[0][1], self.depth[0][2], self.depth[1][1], self.depth[1][2]
        )
    }
}

// ============================================================================
// GraphComponentData & GraphComponent
// ============================================================================

/// Shared state for graph components (`Node`, `Edge`) mirroring `geos::geomgraph::GraphComponent`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct GraphComponentData {
    pub label: Label,
    pub is_in_result: bool,
    pub is_covered: bool,
    pub is_covered_set: bool,
    pub is_visited: bool,
}

impl GraphComponentData {
    /// Creates a new `GraphComponentData` with an empty label and all flags `false`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            label: Label::new(),
            is_in_result: false,
            is_covered: false,
            is_covered_set: false,
            is_visited: false,
        }
    }

    /// Creates a new `GraphComponentData` initialized with `label`.
    #[inline]
    pub const fn with_label(label: Label) -> Self {
        Self {
            label,
            is_in_result: false,
            is_covered: false,
            is_covered_set: false,
            is_visited: false,
        }
    }

    /// Marks the component as covered (or uncovered) and sets `is_covered_set = true`.
    #[inline]
    pub fn set_covered(&mut self, is_covered: bool) {
        self.is_covered = is_covered;
        self.is_covered_set = true;
    }
}

/// Common interface for topology graph components (`geos::geomgraph::GraphComponent`).
pub trait GraphComponent {
    /// Returns a reference to the component's [`Label`].
    fn label(&self) -> &Label;

    /// Returns a mutable reference to the component's [`Label`].
    fn label_mut(&mut self) -> &mut Label;

    /// Replaces the component's [`Label`].
    #[inline]
    fn set_label(&mut self, new_label: Label) {
        *self.label_mut() = new_label;
    }

    /// Returns `true` if this component is included in the operation result.
    fn is_in_result(&self) -> bool;

    /// Sets whether this component is included in the operation result.
    fn set_in_result(&mut self, is_in_result: bool);

    /// Returns `true` if this component is covered by an area in the result.
    fn is_covered(&self) -> bool;

    /// Returns `true` if [`Self::set_covered`] has been called on this component.
    fn is_covered_set(&self) -> bool;

    /// Sets the covered status and marks `is_covered_set = true`.
    fn set_covered(&mut self, is_covered: bool);

    /// Returns `true` if this component has been visited during graph traversal.
    fn is_visited(&self) -> bool;

    /// Sets the visited flag.
    fn set_visited(&mut self, is_visited: bool);

    /// Returns `true` if this component is isolated (only belongs to a single geometry).
    fn is_isolated(&self) -> bool;

    /// Computes this component's contribution to the DE-9IM [`IntersectionMatrix`].
    fn compute_im(&self, im: &mut IntersectionMatrix);

    /// Updates `im` with this component's contribution (requires a label for both geometries).
    #[inline]
    fn update_im(&self, im: &mut IntersectionMatrix) {
        debug_assert!(self.label().geometry_count() >= 2);
        self.compute_im(im);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn topology_location_line_area_flip_and_merge() {
        let mut line = TopologyLocation::new_line(Location::None);
        assert!(line.is_line());
        assert!(!line.is_area());
        assert!(line.is_null());
        assert!(line.is_any_null());
        assert_eq!(line.to_string(), "-");

        line.set_on(Location::Interior);
        assert!(!line.is_null());
        assert!(!line.is_any_null());
        assert_eq!(line.get(Position::On), Location::Interior);
        assert_eq!(line.get(Position::Left), Location::None);
        assert_eq!(line.to_string(), "i");

        let mut area =
            TopologyLocation::new_area(Location::Boundary, Location::Exterior, Location::Interior);
        assert!(area.is_area());
        assert!(!area.is_line());
        assert_eq!(area.to_string(), "ebi");
        area.flip();
        assert_eq!(area.to_string(), "ibe");

        // Merging an area location into a line location promotes the line location to area
        let mut promoted = TopologyLocation::new_line(Location::None);
        promoted.merge(&area);
        assert!(promoted.is_area());
        assert_eq!(promoted, area);

        // Merging only overwrites Location::None entries
        let mut partial =
            TopologyLocation::new_area(Location::Boundary, Location::None, Location::Exterior);
        partial.merge(&TopologyLocation::new_area(
            Location::Interior,
            Location::Interior,
            Location::Interior,
        ));
        assert_eq!(partial.get(Position::On), Location::Boundary);
        assert_eq!(partial.get(Position::Left), Location::Interior);
        assert_eq!(partial.get(Position::Right), Location::Exterior);
    }

    #[test]
    fn label_constructors_merge_and_to_line() {
        let empty = Label::new();
        assert!(empty.is_null());
        assert_eq!(empty.geometry_count(), 0);
        assert_eq!(empty.to_string(), "A:- B:-");

        let mut a = Label::with_geom_area(
            0,
            Location::Boundary,
            Location::Exterior,
            Location::Interior,
        );
        assert!(a.is_area());
        assert!(a.is_area_for(0));
        assert!(a.is_area_for(1)); // matches GEOS C++ Label(geomIndex, on, left, right)
        assert!(a.is_null_for(1));
        assert_eq!(a.geometry_count(), 1);
        assert_eq!(a.to_string(), "A:ebi B:---");

        let b = Label::with_geom_on(1, Location::Interior);
        a.merge(&b);
        assert_eq!(a.geometry_count(), 2);
        assert_eq!(a.get_on(1), Location::Interior);
        assert!(a.is_any_null(1));
        a.set_all_locations_if_null(1, Location::Exterior);
        assert!(!a.is_any_null(1));
        assert_eq!(a.get_location(1, Position::Left), Location::Exterior);

        let line = Label::to_line_label(&a);
        assert!(line.is_line_for(0) && line.is_line_for(1));
        assert_eq!(line.get_on(0), Location::Boundary);
        assert_eq!(line.get_on(1), Location::Interior);

        a.to_line(0);
        assert!(a.is_line_for(0));
        assert_eq!(a.get_on(0), Location::Boundary);
    }

    #[test]
    fn depth_add_delta_and_normalize() {
        let mut d = Depth::new();
        assert!(d.is_null());
        assert!(d.is_null_for(0));
        assert!(d.is_null_for(1));

        let lbl1 = Label::with_geom_area(
            0,
            Location::Boundary,
            Location::Exterior,
            Location::Interior,
        );
        let lbl2 = Label::with_geom_area(
            0,
            Location::Boundary,
            Location::Interior,
            Location::Interior,
        );
        d.add_label(&lbl1);
        d.add_label(&lbl2);
        assert!(!d.is_null());
        assert_eq!(d.get_depth(0, Position::Left), 1);
        assert_eq!(d.get_depth(0, Position::Right), 2);
        assert_eq!(d.delta(0), 1);
        assert_eq!(d.get_location(0, Position::Left), Location::Interior);

        d.normalize();
        assert_eq!(d.get_depth(0, Position::Left), 0);
        assert_eq!(d.get_depth(0, Position::Right), 1);
        assert_eq!(d.get_location(0, Position::Left), Location::Exterior);
        assert_eq!(d.get_location(0, Position::Right), Location::Interior);
        assert_eq!(d.to_string(), "A:0,1 B:-1,-1]");
    }
}
