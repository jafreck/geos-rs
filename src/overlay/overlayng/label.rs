//! Topological edge labels and overlay operation codes for OverlayNG
//! (`include/geos/operation/overlayng/OverlayLabel.h`,
//! `src/operation/overlayng/OverlayLabel.cpp`, and `OverlayNG` op codes).

use std::fmt;

use crate::core::{Location, Position};

// ============================================================================
// OverlayOpCode
// ============================================================================

/// Set-theoretic overlay operation code matching `geos::operation::overlayng::OverlayNG`
/// constants (`INTERSECTION = 1`, `UNION = 2`, `DIFFERENCE = 3`, `SYMDIFFERENCE = 4`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(i32)]
pub enum OverlayOpCode {
    /// Points lying in both geometries (`OverlayNG::INTERSECTION = 1`).
    Intersection = 1,
    /// Points lying in at least one geometry (`OverlayNG::UNION = 2`).
    Union = 2,
    /// Points lying in geometry A but not geometry B (`OverlayNG::DIFFERENCE = 3`).
    Difference = 3,
    /// Points lying in exactly one geometry (`OverlayNG::SYMDIFFERENCE = 4`).
    SymDifference = 4,
}

impl OverlayOpCode {
    /// `OverlayNG::INTERSECTION` integer constant (`1`).
    pub const INTERSECTION: i32 = 1;
    /// `OverlayNG::UNION` integer constant (`2`).
    pub const UNION: i32 = 2;
    /// `OverlayNG::DIFFERENCE` integer constant (`3`).
    pub const DIFFERENCE: i32 = 3;
    /// `OverlayNG::SYMDIFFERENCE` integer constant (`4`).
    pub const SYMDIFFERENCE: i32 = 4;

    /// Returns the integer op-code value (`1..=4`).
    #[inline]
    pub const fn as_i32(self) -> i32 {
        self as i32
    }

    /// Converts an integer op-code (`1..=4`) into an [`OverlayOpCode`].
    #[inline]
    pub const fn from_i32(code: i32) -> Option<Self> {
        match code {
            Self::INTERSECTION => Some(Self::Intersection),
            Self::UNION => Some(Self::Union),
            Self::DIFFERENCE => Some(Self::Difference),
            Self::SYMDIFFERENCE => Some(Self::SymDifference),
            _ => None,
        }
    }

    /// Tests whether a point with given [`Location`]s relative to two geometries
    /// would be contained in the result of this overlay operation
    /// (`OverlayNG::isResultOfOp`).
    ///
    /// Handles [`Location::None`] correctly and treats [`Location::Boundary`] as
    /// [`Location::Interior`].
    #[inline]
    pub const fn is_result_of_op(self, loc0: Location, loc1: Location) -> bool {
        let l0 = if matches!(loc0, Location::Boundary) {
            Location::Interior
        } else {
            loc0
        };
        let l1 = if matches!(loc1, Location::Boundary) {
            Location::Interior
        } else {
            loc1
        };

        let in0 = matches!(l0, Location::Interior);
        let in1 = matches!(l1, Location::Interior);

        match self {
            Self::Intersection => in0 && in1,
            Self::Union => in0 || in1,
            Self::Difference => in0 && !in1,
            Self::SymDifference => (in0 && !in1) || (!in0 && in1),
        }
    }

    /// Tests whether a point with a given [`OverlayLabel`] relative to two geometries
    /// is contained in the result of this overlay operation (`OverlayNG::isResultOfOpPoint`).
    #[inline]
    pub const fn is_result_of_op_point(self, label: &OverlayLabel) -> bool {
        self.is_result_of_op(label.get_location_line(0), label.get_location_line(1))
    }
}

// ============================================================================
// OverlayLabel
// ============================================================================

/// A topological label shared between both symmetric [`crate::overlay::overlayng::OverlayEdge`]s
/// of a graph edge (`geos::operation::overlayng::OverlayLabel`).
///
/// Records the dimension role (`NOT_PART`, `LINE`, `BOUNDARY`, or `COLLAPSE`),
/// ring role (`is_hole`), and left/right/line [`Location`]s for both input geometries
/// (`0 = A`, `1 = B`). Accessors for orientation-sensitive side locations take the
/// direction (`is_forward`) of the querying half-edge.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OverlayLabel {
    a_dim: i32,
    a_is_hole: bool,
    a_loc_left: Location,
    a_loc_right: Location,
    a_loc_line: Location,
    b_dim: i32,
    b_is_hole: bool,
    b_loc_left: Location,
    b_loc_right: Location,
    b_loc_line: Location,
}

impl Default for OverlayLabel {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl OverlayLabel {
    /// Sentinel location indicating an unknown/uncomputed location (`Location::None`).
    pub const LOC_UNKNOWN: Location = Location::None;

    /// Dimension sentinel: unknown (`-1`).
    pub const DIM_UNKNOWN: i32 = -1;
    /// Dimension sentinel: edge is not part of this input geometry (`-1`).
    pub const DIM_NOT_PART: i32 = -1;
    /// Dimension role: edge comes from a linear input geometry (`1`).
    pub const DIM_LINE: i32 = 1;
    /// Dimension role: edge is a boundary edge of an areal input geometry (`2`).
    pub const DIM_BOUNDARY: i32 = 2;
    /// Dimension role: edge is a collapsed area boundary edge (`3`).
    pub const DIM_COLLAPSE: i32 = 3;

    /// Creates an uninitialized (`DIM_NOT_PART` / `LOC_UNKNOWN`) `OverlayLabel`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            a_dim: Self::DIM_NOT_PART,
            a_is_hole: false,
            a_loc_left: Self::LOC_UNKNOWN,
            a_loc_right: Self::LOC_UNKNOWN,
            a_loc_line: Self::LOC_UNKNOWN,
            b_dim: Self::DIM_NOT_PART,
            b_is_hole: false,
            b_loc_left: Self::LOC_UNKNOWN,
            b_loc_right: Self::LOC_UNKNOWN,
            b_loc_line: Self::LOC_UNKNOWN,
        }
    }

    /// Creates an `OverlayLabel` initialized as a `DIM_LINE` edge for source `index`.
    #[inline]
    pub fn with_line(index: u8) -> Self {
        let mut lbl = Self::new();
        lbl.init_line(index);
        lbl
    }

    /// Creates an `OverlayLabel` initialized as a `DIM_BOUNDARY` edge for source `index`.
    #[inline]
    pub fn with_boundary(
        index: u8,
        loc_left: Location,
        loc_right: Location,
        is_hole: bool,
    ) -> Self {
        let mut lbl = Self::new();
        lbl.init_boundary(index, loc_left, loc_right, is_hole);
        lbl
    }

    /// Returns the dimension role constant for source `index` (`0` or `1`).
    #[inline]
    pub const fn dimension(&self, index: u8) -> i32 {
        if index == 0 {
            self.a_dim
        } else {
            self.b_dim
        }
    }

    /// Initializes source `index` as a boundary edge with left/right side locations and ring role.
    #[inline]
    pub fn init_boundary(
        &mut self,
        index: u8,
        loc_left: Location,
        loc_right: Location,
        is_hole: bool,
    ) {
        if index == 0 {
            self.a_dim = Self::DIM_BOUNDARY;
            self.a_is_hole = is_hole;
            self.a_loc_left = loc_left;
            self.a_loc_right = loc_right;
            self.a_loc_line = Location::Interior;
        } else {
            self.b_dim = Self::DIM_BOUNDARY;
            self.b_is_hole = is_hole;
            self.b_loc_left = loc_left;
            self.b_loc_right = loc_right;
            self.b_loc_line = Location::Interior;
        }
    }

    /// Initializes source `index` as a collapsed area edge with ring role `is_hole`.
    #[inline]
    pub fn init_collapse(&mut self, index: u8, is_hole: bool) {
        if index == 0 {
            self.a_dim = Self::DIM_COLLAPSE;
            self.a_is_hole = is_hole;
        } else {
            self.b_dim = Self::DIM_COLLAPSE;
            self.b_is_hole = is_hole;
        }
    }

    /// Initializes source `index` as a linear edge (`DIM_LINE`, line location unknown).
    #[inline]
    pub fn init_line(&mut self, index: u8) {
        if index == 0 {
            self.a_dim = Self::DIM_LINE;
            self.a_loc_line = Self::LOC_UNKNOWN;
        } else {
            self.b_dim = Self::DIM_LINE;
            self.b_loc_line = Self::LOC_UNKNOWN;
        }
    }

    /// Initializes source `index` as not part of that geometry (`DIM_NOT_PART`).
    #[inline]
    pub fn init_not_part(&mut self, index: u8) {
        if index == 0 {
            self.a_dim = Self::DIM_NOT_PART;
        } else {
            self.b_dim = Self::DIM_NOT_PART;
        }
    }

    /// Sets the linear location for source `index`.
    #[inline]
    pub fn set_location_line(&mut self, index: u8, loc: Location) {
        if index == 0 {
            self.a_loc_line = loc;
        } else {
            self.b_loc_line = loc;
        }
    }

    /// Sets the line, left, and right locations for source `index` to `loc`.
    #[inline]
    pub fn set_location_all(&mut self, index: u8, loc: Location) {
        if index == 0 {
            self.a_loc_line = loc;
            self.a_loc_left = loc;
            self.a_loc_right = loc;
        } else {
            self.b_loc_line = loc;
            self.b_loc_left = loc;
            self.b_loc_right = loc;
        }
    }

    /// Sets the line location of a disconnected collapsed edge from its ring role
    /// (hole -> `Interior`, shell -> `Exterior`).
    #[inline]
    pub fn set_location_collapse(&mut self, index: u8) {
        let loc = if self.is_hole(index) {
            Location::Interior
        } else {
            Location::Exterior
        };
        if index == 0 {
            self.a_loc_line = loc;
        } else {
            self.b_loc_line = loc;
        }
    }

    /// Returns `true` if at least one source is a `DIM_LINE` edge (`OverlayLabel::isLine()`).
    #[inline]
    pub const fn is_line_any(&self) -> bool {
        self.a_dim == Self::DIM_LINE || self.b_dim == Self::DIM_LINE
    }

    /// Returns `true` if source `index` is a `DIM_LINE` edge (`OverlayLabel::isLine(uint8_t)`).
    #[inline]
    pub const fn is_line(&self, index: u8) -> bool {
        if index == 0 {
            self.a_dim == Self::DIM_LINE
        } else {
            self.b_dim == Self::DIM_LINE
        }
    }

    /// Returns `true` if source `index` is linear (`DIM_LINE` or `DIM_COLLAPSE`).
    #[inline]
    pub const fn is_linear(&self, index: u8) -> bool {
        if index == 0 {
            self.a_dim == Self::DIM_LINE || self.a_dim == Self::DIM_COLLAPSE
        } else {
            self.b_dim == Self::DIM_LINE || self.b_dim == Self::DIM_COLLAPSE
        }
    }

    /// Returns `true` if source `index` has a known dimension (`!= DIM_UNKNOWN`).
    #[inline]
    pub const fn is_known(&self, index: u8) -> bool {
        if index == 0 {
            self.a_dim != Self::DIM_UNKNOWN
        } else {
            self.b_dim != Self::DIM_UNKNOWN
        }
    }

    /// Returns `true` if source `index` is `DIM_NOT_PART`.
    #[inline]
    pub const fn is_not_part(&self, index: u8) -> bool {
        if index == 0 {
            self.a_dim == Self::DIM_NOT_PART
        } else {
            self.b_dim == Self::DIM_NOT_PART
        }
    }

    /// Returns `true` if either source is a `DIM_BOUNDARY` edge.
    #[inline]
    pub const fn is_boundary_either(&self) -> bool {
        self.a_dim == Self::DIM_BOUNDARY || self.b_dim == Self::DIM_BOUNDARY
    }

    /// Returns `true` if both sources are `DIM_BOUNDARY` edges.
    #[inline]
    pub const fn is_boundary_both(&self) -> bool {
        self.a_dim == Self::DIM_BOUNDARY && self.b_dim == Self::DIM_BOUNDARY
    }

    /// Tests if the label is for a collapsed edge of an area coincident with
    /// the boundary of the other area (`OverlayLabel::isBoundaryCollapse`).
    #[inline]
    pub const fn is_boundary_collapse(&self) -> bool {
        if self.is_line_any() {
            return false;
        }
        !self.is_boundary_both()
    }

    /// Tests if two areas touch along their boundaries (opposite interiors)
    /// (`OverlayLabel::isBoundaryTouch`).
    #[inline]
    pub fn is_boundary_touch(&self) -> bool {
        self.is_boundary_both()
            && self.get_location(0, Position::Right, true)
                != self.get_location(1, Position::Right, true)
    }

    /// Returns `true` if source `index` is a `DIM_BOUNDARY` edge.
    #[inline]
    pub const fn is_boundary(&self, index: u8) -> bool {
        if index == 0 {
            self.a_dim == Self::DIM_BOUNDARY
        } else {
            self.b_dim == Self::DIM_BOUNDARY
        }
    }

    /// Returns `true` if the line location of source `index` is `LOC_UNKNOWN`.
    #[inline]
    pub const fn is_line_location_unknown(&self, index: u8) -> bool {
        if index == 0 {
            matches!(self.a_loc_line, Location::None)
        } else {
            matches!(self.b_loc_line, Location::None)
        }
    }

    /// Returns `true` if this edge is a boundary of one input and not part of the other.
    #[inline]
    pub const fn is_boundary_singleton(&self) -> bool {
        (self.a_dim == Self::DIM_BOUNDARY && self.b_dim == Self::DIM_NOT_PART)
            || (self.b_dim == Self::DIM_BOUNDARY && self.a_dim == Self::DIM_NOT_PART)
    }

    /// Returns `true` if the line location for source `index` is `Location::Interior`.
    #[inline]
    pub const fn is_line_in_area(&self, index: u8) -> bool {
        self.is_line_interior(index)
    }

    /// Returns `true` if source `index` came from a hole ring.
    #[inline]
    pub const fn is_hole(&self, index: u8) -> bool {
        if index == 0 {
            self.a_is_hole
        } else {
            self.b_is_hole
        }
    }

    /// Returns `true` if source `index` is a `DIM_COLLAPSE` edge.
    #[inline]
    pub const fn is_collapse(&self, index: u8) -> bool {
        self.dimension(index) == Self::DIM_COLLAPSE
    }

    /// Returns the line location for source `index` (`OverlayLabel::getLineLocation`).
    #[inline]
    pub const fn get_line_location(&self, index: u8) -> Location {
        if index == 0 {
            self.a_loc_line
        } else {
            self.b_loc_line
        }
    }

    /// Tests if this label is a collapse with location `Interior` for at least one source.
    #[inline]
    pub const fn is_interior_collapse(&self) -> bool {
        (self.a_dim == Self::DIM_COLLAPSE && matches!(self.a_loc_line, Location::Interior))
            || (self.b_dim == Self::DIM_COLLAPSE && matches!(self.b_loc_line, Location::Interior))
    }

    /// Tests if this label is a collapse in one input and `NotPart` with location
    /// `Interior` in the other input (`OverlayLabel::isCollapseAndNotPartInterior`).
    #[inline]
    pub const fn is_collapse_and_not_part_interior(&self) -> bool {
        (self.a_dim == Self::DIM_COLLAPSE
            && self.b_dim == Self::DIM_NOT_PART
            && matches!(self.b_loc_line, Location::Interior))
            || (self.b_dim == Self::DIM_COLLAPSE
                && self.a_dim == Self::DIM_NOT_PART
                && matches!(self.a_loc_line, Location::Interior))
    }

    /// Tests if the line location for source `index` is `Location::Interior`.
    #[inline]
    pub const fn is_line_interior(&self, index: u8) -> bool {
        if index == 0 {
            matches!(self.a_loc_line, Location::Interior)
        } else {
            matches!(self.b_loc_line, Location::Interior)
        }
    }

    /// Returns the location for either a `Boundary` edge (at `position`, oriented by
    /// `is_forward`) or a non-boundary edge (its line location).
    #[inline]
    pub const fn get_location_boundary_or_line(
        &self,
        index: u8,
        position: Position,
        is_forward: bool,
    ) -> Location {
        if self.is_boundary(index) {
            self.get_location(index, position, is_forward)
        } else {
            self.get_line_location(index)
        }
    }

    /// Returns the linear location for source `index` (`OverlayLabel::getLocation(uint8_t)`).
    #[inline]
    pub const fn get_location_line(&self, index: u8) -> Location {
        self.get_line_location(index)
    }

    /// Returns the location for source `index` at `position` (`Left`, `Right`, or `On`)
    /// respecting half-edge direction `is_forward`.
    #[inline]
    pub const fn get_location(&self, index: u8, position: Position, is_forward: bool) -> Location {
        if index == 0 {
            match position {
                Position::Left => {
                    if is_forward {
                        self.a_loc_left
                    } else {
                        self.a_loc_right
                    }
                }
                Position::Right => {
                    if is_forward {
                        self.a_loc_right
                    } else {
                        self.a_loc_left
                    }
                }
                Position::On => self.a_loc_line,
            }
        } else {
            match position {
                Position::Left => {
                    if is_forward {
                        self.b_loc_left
                    } else {
                        self.b_loc_right
                    }
                }
                Position::Right => {
                    if is_forward {
                        self.b_loc_right
                    } else {
                        self.b_loc_left
                    }
                }
                Position::On => self.b_loc_line,
            }
        }
    }

    /// Returns `true` if either the left or right side location is known for source `index`.
    #[inline]
    pub const fn has_sides(&self, index: u8) -> bool {
        if index == 0 {
            !matches!(self.a_loc_left, Location::None)
                || !matches!(self.a_loc_right, Location::None)
        } else {
            !matches!(self.b_loc_left, Location::None)
                || !matches!(self.b_loc_right, Location::None)
        }
    }

    /// Returns a value copy of this label (`OverlayLabel::copy`).
    #[inline]
    pub const fn copy(&self) -> Self {
        *self
    }

    #[inline]
    const fn dimension_symbol(dim: i32) -> &'static str {
        match dim {
            Self::DIM_LINE => "L",
            Self::DIM_COLLAPSE => "C",
            Self::DIM_BOUNDARY => "B",
            _ => "U",
        }
    }

    fn write_location_string(
        &self,
        index: u8,
        is_forward: bool,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        if self.is_boundary(index) {
            write!(
                f,
                "{}{}",
                self.get_location(index, Position::Left, is_forward),
                self.get_location(index, Position::Right, is_forward)
            )?;
        } else {
            write!(f, "{}", self.get_line_location(index))?;
        }
        if self.is_known(index) {
            f.write_str(Self::dimension_symbol(self.dimension(index)))?;
        }
        if self.is_collapse(index) {
            if self.is_hole(index) {
                f.write_str("h")?;
            } else {
                f.write_str("s")?;
            }
        }
        Ok(())
    }

    /// Formats this label as a diagnostic string respecting half-edge direction `is_forward`
    /// (`OverlayLabel::toString(bool, ostream&)`).
    pub fn fmt_directed(&self, is_forward: bool, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("A:")?;
        self.write_location_string(0, is_forward, f)?;
        f.write_str("/B:")?;
        self.write_location_string(1, is_forward, f)
    }

    /// Returns a diagnostic string for this label oriented by `is_forward`.
    #[allow(clippy::wrong_self_convention)]
    pub fn to_string_directed(&self, is_forward: bool) -> String {
        struct Directed<'a>(&'a OverlayLabel, bool);
        impl fmt::Display for Directed<'_> {
            fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                self.0.fmt_directed(self.1, f)
            }
        }
        Directed(self, is_forward).to_string()
    }
}

impl fmt::Display for OverlayLabel {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.fmt_directed(true, f)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn overlay_op_code_truth_table() {
        // Boundary is treated identically to Interior
        assert!(OverlayOpCode::Intersection.is_result_of_op(Location::Interior, Location::Boundary));
        assert!(
            !OverlayOpCode::Intersection.is_result_of_op(Location::Interior, Location::Exterior)
        );
        assert!(!OverlayOpCode::Intersection.is_result_of_op(Location::Interior, Location::None));

        assert!(OverlayOpCode::Union.is_result_of_op(Location::Interior, Location::Exterior));
        assert!(OverlayOpCode::Union.is_result_of_op(Location::None, Location::Boundary));
        assert!(!OverlayOpCode::Union.is_result_of_op(Location::Exterior, Location::None));

        assert!(OverlayOpCode::Difference.is_result_of_op(Location::Interior, Location::Exterior));
        assert!(OverlayOpCode::Difference.is_result_of_op(Location::Interior, Location::None));
        assert!(!OverlayOpCode::Difference.is_result_of_op(Location::Interior, Location::Interior));

        assert!(
            OverlayOpCode::SymDifference.is_result_of_op(Location::Interior, Location::Exterior)
        );
        assert!(
            OverlayOpCode::SymDifference.is_result_of_op(Location::Exterior, Location::Interior)
        );
        assert!(
            !OverlayOpCode::SymDifference.is_result_of_op(Location::Interior, Location::Interior)
        );
        assert!(
            !OverlayOpCode::SymDifference.is_result_of_op(Location::Exterior, Location::Exterior)
        );
    }

    #[test]
    fn overlay_label_boundary_collapse_line_and_display() {
        let mut lbl = OverlayLabel::with_boundary(0, Location::Exterior, Location::Interior, false);
        assert!(lbl.is_boundary(0));
        assert!(lbl.is_boundary_either());
        assert!(lbl.is_boundary_singleton());
        assert!(!lbl.is_boundary_both());
        assert!(lbl.has_sides(0));
        assert!(!lbl.has_sides(1));
        assert_eq!(
            lbl.get_location(0, Position::Left, true),
            Location::Exterior
        );
        assert_eq!(
            lbl.get_location(0, Position::Left, false),
            Location::Interior
        );
        assert_eq!(lbl.get_line_location(0), Location::Interior);
        assert_eq!(lbl.to_string(), "A:eiB/B:-");
        assert_eq!(lbl.to_string_directed(false), "A:ieB/B:-");

        // Touching area boundary on B
        lbl.init_boundary(1, Location::Interior, Location::Exterior, true);
        assert!(lbl.is_boundary_both());
        assert!(lbl.is_boundary_touch());
        assert!(!lbl.is_boundary_collapse());
        assert!(!lbl.is_boundary_singleton());
        assert_eq!(lbl.to_string(), "A:eiB/B:ieB");

        // Collapse + NotPart interior
        let mut col = OverlayLabel::new();
        col.init_collapse(0, true);
        col.set_location_collapse(0);
        assert_eq!(col.get_line_location(0), Location::Interior);
        assert!(col.is_interior_collapse());
        assert!(col.is_linear(0));
        col.set_location_all(1, Location::Interior);
        assert!(col.is_collapse_and_not_part_interior());
        assert_eq!(col.to_string(), "A:iCh/B:i");

        // Line label
        let mut line = OverlayLabel::with_line(1);
        assert!(line.is_line_any());
        assert!(line.is_line(1));
        assert!(!line.is_line(0));
        assert!(line.is_line_location_unknown(1));
        line.set_location_line(1, Location::Interior);
        assert!(line.is_line_in_area(1));
        assert_eq!(line.to_string(), "A:-/B:iL");
    }
}
