//! Doubly-linked coordinate list and ring structures
//! (`geos::simplify::LinkedLine`, `geos::simplify::LinkedRing`) matching GEOS 3.15.1
//! (`include/geos/simplify/LinkedLine.h`, `src/simplify/LinkedLine.cpp`,
//! `include/geos/simplify/LinkedRing.h`, `src/simplify/LinkedRing.cpp`).

use std::fmt;

use crate::core::constants::NO_COORD_INDEX;
use crate::core::{Coordinate, CoordinateSequence, CoordinateType, CoordinateXY};

/// A doubly-linked list of vertex indices over a [`CoordinateSequence`] supporting
/// `O(1)` logical vertex removal for both open linestrings and closed rings
/// (`geos::simplify::LinkedLine`).
#[derive(Debug, Clone)]
pub struct LinkedLine {
    coords: CoordinateSequence,
    is_ring: bool,
    size: usize,
    next: Vec<usize>,
    prev: Vec<usize>,
}

impl LinkedLine {
    /// Creates a new `LinkedLine` owning `coords`.
    ///
    /// If `coords.is_ring()` is `true`, the duplicate closing vertex is omitted from
    /// the circular link structure and restored by [`Self::coordinates`].
    pub fn new(coords: CoordinateSequence) -> Self {
        let is_ring = coords.is_ring();
        let size = if is_ring {
            coords.len() - 1
        } else {
            coords.len()
        };
        let next = Self::create_next_links(size, is_ring);
        let prev = Self::create_prev_links(size, is_ring);
        Self {
            coords,
            is_ring,
            size,
            next,
            prev,
        }
    }

    /// Creates a new `LinkedLine` by cloning `coords`.
    pub fn from_sequence(coords: &CoordinateSequence) -> Self {
        Self::new(coords.clone())
    }

    fn create_next_links(size: usize, is_ring: bool) -> Vec<usize> {
        if size == 0 {
            return Vec::new();
        }
        let mut next = Vec::with_capacity(size);
        for i in 0..size {
            next.push(i + 1);
        }
        next[size - 1] = if is_ring { 0 } else { NO_COORD_INDEX };
        next
    }

    fn create_prev_links(size: usize, is_ring: bool) -> Vec<usize> {
        if size == 0 {
            return Vec::new();
        }
        let mut prev = vec![0; size];
        for (i, slot) in prev.iter_mut().enumerate().skip(1) {
            *slot = i - 1;
        }
        prev[0] = if is_ring { size - 1 } else { NO_COORD_INDEX };
        prev
    }

    /// Returns `true` if the underlying coordinate sequence forms a closed ring.
    #[inline]
    pub const fn is_ring(&self) -> bool {
        self.is_ring
    }

    /// Returns `true` if vertex `i` is a removable interior corner (all vertices in a
    /// ring; all non-endpoint vertices in an open linestring).
    #[inline]
    pub fn is_corner(&self, i: usize) -> bool {
        if self.coords.is_empty() {
            return false;
        }
        if !self.is_ring && (i == 0 || i == self.coords.len() - 1) {
            return false;
        }
        true
    }

    /// Returns the number of currently active (unremoved) vertices.
    #[inline]
    pub const fn size(&self) -> usize {
        self.size
    }

    /// Alias for [`Self::size`].
    #[inline]
    pub const fn len(&self) -> usize {
        self.size
    }

    /// Returns `true` if there are no active vertices.
    #[inline]
    pub const fn is_empty(&self) -> bool {
        self.size == 0
    }

    /// Returns the index of the next active vertex after `i`, or [`NO_COORD_INDEX`].
    #[inline]
    pub fn next(&self, i: usize) -> usize {
        self.next[i]
    }

    /// Returns the index of the previous active vertex before `i`, or [`NO_COORD_INDEX`].
    #[inline]
    pub fn prev(&self, i: usize) -> usize {
        self.prev[i]
    }

    /// Returns the coordinate at `index` as a 3D [`Coordinate`].
    #[inline]
    pub fn coordinate(&self, index: usize) -> Coordinate {
        self.coords.get_xyz(index)
    }

    /// Returns the previous active vertex's coordinate as a 3D [`Coordinate`].
    #[inline]
    pub fn prev_coordinate(&self, index: usize) -> Coordinate {
        self.coords.get_xyz(self.prev(index))
    }

    /// Returns the next active vertex's coordinate as a 3D [`Coordinate`].
    #[inline]
    pub fn next_coordinate(&self, index: usize) -> Coordinate {
        self.coords.get_xyz(self.next(index))
    }

    /// Returns the 2D coordinate at `index`.
    #[inline]
    pub fn coordinate_xy(&self, index: usize) -> CoordinateXY {
        self.coords.get_xy(index)
    }

    /// Returns the previous active vertex's 2D coordinate.
    #[inline]
    pub fn prev_coordinate_xy(&self, index: usize) -> CoordinateXY {
        self.coords.get_xy(self.prev(index))
    }

    /// Returns the next active vertex's 2D coordinate.
    #[inline]
    pub fn next_coordinate_xy(&self, index: usize) -> CoordinateXY {
        self.coords.get_xy(self.next(index))
    }

    /// Returns a read-only reference to the original coordinate sequence.
    #[inline]
    pub const fn coordinates_ro(&self) -> &CoordinateSequence {
        &self.coords
    }

    /// Returns `true` if vertex `index` has not been removed.
    ///
    /// For non-ring linestrings, the two endpoints (`0` and `coords.len() - 1`) are
    /// always reported as present, matching GEOS `LinkedLine::hasCoordinate`.
    #[inline]
    pub fn has_coordinate(&self, index: usize) -> bool {
        if self.coords.is_empty() {
            return false;
        }
        if !self.is_ring && (index == 0 || index == self.coords.len() - 1) {
            return true;
        }
        index != NO_COORD_INDEX && index < self.prev.len() && self.prev[index] != NO_COORD_INDEX
    }

    /// Removes vertex `index` from the linked structure in `O(1)` time.
    pub fn remove(&mut self, index: usize) {
        if index >= self.prev.len() {
            return;
        }
        let iprev = self.prev[index];
        let inext = self.next[index];
        if iprev != NO_COORD_INDEX {
            self.next[iprev] = inext;
        }
        if inext != NO_COORD_INDEX {
            self.prev[inext] = iprev;
        }
        self.prev[index] = NO_COORD_INDEX;
        self.next[index] = NO_COORD_INDEX;
        self.size = self.size.saturating_sub(1);
    }

    /// Extracts the remaining coordinates into a new [`CoordinateSequence`] preserving
    /// Z/M dimensions, collapsing consecutive 2D duplicates, and closing rings
    /// (`LinkedLine::getCoordinates`).
    pub fn coordinates(&self) -> CoordinateSequence {
        let mut coords = CoordinateSequence::with_zm(0, self.coords.has_z(), self.coords.has_m());
        let len = if self.is_ring {
            self.coords.len().saturating_sub(1)
        } else {
            self.coords.len()
        };
        for i in 0..len {
            if self.has_coordinate(i) {
                push_coord_unique(&mut coords, &self.coords, i);
            }
        }
        if self.is_ring {
            coords.close_ring(false);
        }
        coords
    }
}

impl fmt::Display for LinkedLine {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let cs = self.coordinates();
        if cs.is_empty() {
            return f.write_str("LINESTRING EMPTY");
        }
        f.write_str("LINESTRING (")?;
        for i in 0..cs.len() {
            if i > 0 {
                f.write_str(", ")?;
            }
            let p = cs.get_xy(i);
            write!(f, "{} {}", p.x, p.y)?;
        }
        f.write_str(")")
    }
}

/// A circular doubly-linked list of ring vertex indices over a closed
/// [`CoordinateSequence`] (`geos::simplify::LinkedRing`).
#[derive(Debug, Clone)]
pub struct LinkedRing {
    coords: CoordinateSequence,
    size: usize,
    next: Vec<usize>,
    prev: Vec<usize>,
}

impl LinkedRing {
    /// Creates a new `LinkedRing` owning the closed ring sequence `coords`.
    ///
    /// The duplicate closing vertex at `coords.len() - 1` is omitted from the circular
    /// links and restored by [`Self::coordinates`].
    pub fn new(coords: CoordinateSequence) -> Self {
        let size = coords.len().saturating_sub(1);
        let next = Self::create_next_links(size);
        let prev = Self::create_prev_links(size);
        Self {
            coords,
            size,
            next,
            prev,
        }
    }

    /// Creates a new `LinkedRing` by cloning `coords`.
    pub fn from_sequence(coords: &CoordinateSequence) -> Self {
        Self::new(coords.clone())
    }

    fn create_next_links(size: usize) -> Vec<usize> {
        if size == 0 {
            return Vec::new();
        }
        let mut next = Vec::with_capacity(size);
        for i in 0..size {
            next.push(i + 1);
        }
        next[size - 1] = 0;
        next
    }

    fn create_prev_links(size: usize) -> Vec<usize> {
        if size == 0 {
            return Vec::new();
        }
        let mut prev = vec![0; size];
        prev[0] = size - 1;
        for (i, slot) in prev.iter_mut().enumerate().skip(1) {
            *slot = i - 1;
        }
        prev
    }

    /// Returns the number of currently active (unremoved) ring vertices.
    #[inline]
    pub const fn size(&self) -> usize {
        self.size
    }

    /// Alias for [`Self::size`].
    #[inline]
    pub const fn len(&self) -> usize {
        self.size
    }

    /// Returns `true` if there are no active vertices.
    #[inline]
    pub const fn is_empty(&self) -> bool {
        self.size == 0
    }

    /// Returns the index of the next active vertex after `i`.
    #[inline]
    pub fn next(&self, i: usize) -> usize {
        self.next[i]
    }

    /// Returns the index of the previous active vertex before `i`.
    #[inline]
    pub fn prev(&self, i: usize) -> usize {
        self.prev[i]
    }

    /// Returns the coordinate at `index` as a 3D [`Coordinate`].
    #[inline]
    pub fn coordinate(&self, index: usize) -> Coordinate {
        self.coords.get_xyz(index)
    }

    /// Returns the previous active vertex's coordinate as a 3D [`Coordinate`].
    #[inline]
    pub fn prev_coordinate(&self, index: usize) -> Coordinate {
        self.coords.get_xyz(self.prev(index))
    }

    /// Returns the next active vertex's coordinate as a 3D [`Coordinate`].
    #[inline]
    pub fn next_coordinate(&self, index: usize) -> Coordinate {
        self.coords.get_xyz(self.next(index))
    }

    /// Returns the 2D coordinate at `index`.
    #[inline]
    pub fn coordinate_xy(&self, index: usize) -> CoordinateXY {
        self.coords.get_xy(index)
    }

    /// Returns the previous active vertex's 2D coordinate.
    #[inline]
    pub fn prev_coordinate_xy(&self, index: usize) -> CoordinateXY {
        self.coords.get_xy(self.prev(index))
    }

    /// Returns the next active vertex's 2D coordinate.
    #[inline]
    pub fn next_coordinate_xy(&self, index: usize) -> CoordinateXY {
        self.coords.get_xy(self.next(index))
    }

    /// Returns a read-only reference to the original coordinate sequence.
    #[inline]
    pub const fn coordinates_ro(&self) -> &CoordinateSequence {
        &self.coords
    }

    /// Returns `true` if vertex `index` has not been removed.
    #[inline]
    pub fn has_coordinate(&self, index: usize) -> bool {
        index < self.prev.len() && self.prev[index] != NO_COORD_INDEX
    }

    /// Removes vertex `index` from the circular ring in `O(1)` time.
    pub fn remove(&mut self, index: usize) {
        if index >= self.prev.len() {
            return;
        }
        let iprev = self.prev[index];
        let inext = self.next[index];
        if iprev != NO_COORD_INDEX {
            self.next[iprev] = inext;
        }
        if inext != NO_COORD_INDEX {
            self.prev[inext] = iprev;
        }
        self.prev[index] = NO_COORD_INDEX;
        self.next[index] = NO_COORD_INDEX;
        self.size = self.size.saturating_sub(1);
    }

    /// Extracts the remaining ring vertices into a closed [`CoordinateSequence`]
    /// (`LinkedRing::getCoordinates`).
    ///
    /// Matches GEOS 3.15.1 by allocating an undeclared-dimension sequence
    /// (`CoordinateSequence::new()`), copying XYZ coordinates without consecutive 2D
    /// duplicates, and closing the ring.
    pub fn coordinates(&self) -> CoordinateSequence {
        let mut coords = CoordinateSequence::new();
        let len = self.coords.len().saturating_sub(1);
        for i in 0..len {
            if self.prev[i] != NO_COORD_INDEX {
                coords.push_unique(self.coords.get_xyz(i), false);
            }
        }
        coords.close_ring(false);
        coords
    }
}

#[inline]
fn push_coord_unique(dst: &mut CoordinateSequence, src: &CoordinateSequence, index: usize) {
    match src.coordinate_type() {
        CoordinateType::XY => dst.push_unique(src.get_xy(index), false),
        CoordinateType::XYZ => dst.push_unique(src.get_xyz(index), false),
        CoordinateType::XYM => dst.push_unique(src.get_xym(index), false),
        CoordinateType::XYZM => dst.push_unique(src.get_xyzm(index), false),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateXYM, CoordinateXYZM};

    #[test]
    fn linked_line_open_and_zm_preservation() {
        let seq = CoordinateSequence::from_xyzm(&[
            CoordinateXYZM::new(0.0, 0.0, 1.0, 10.0),
            CoordinateXYZM::new(1.0, 1.0, 2.0, 20.0),
            CoordinateXYZM::new(2.0, 0.0, 3.0, 30.0),
            CoordinateXYZM::new(3.0, 1.0, 4.0, 40.0),
        ]);
        let mut ll = LinkedLine::new(seq);
        assert!(!ll.is_ring());
        assert_eq!(ll.size(), 4);
        assert!(!ll.is_corner(0));
        assert!(ll.is_corner(1));
        assert!(ll.is_corner(2));
        assert!(!ll.is_corner(3));
        assert_eq!(ll.prev(0), NO_COORD_INDEX);
        assert_eq!(ll.next(3), NO_COORD_INDEX);
        assert_eq!(ll.next(1), 2);
        assert_eq!(ll.prev(2), 1);

        ll.remove(1);
        assert_eq!(ll.size(), 3);
        assert!(!ll.has_coordinate(1));
        assert!(ll.has_coordinate(0));
        assert!(ll.has_coordinate(2));
        assert!(ll.has_coordinate(3));
        assert_eq!(ll.next(0), 2);
        assert_eq!(ll.prev(2), 0);
        assert_eq!(ll.prev_coordinate_xy(2), CoordinateXY::new(0.0, 0.0));
        assert_eq!(ll.next_coordinate_xy(2), CoordinateXY::new(3.0, 1.0));

        let out = ll.coordinates();
        assert!(out.has_z());
        assert!(out.has_m());
        assert_eq!(out.len(), 3);
        assert_eq!(out.get_xyzm(0), CoordinateXYZM::new(0.0, 0.0, 1.0, 10.0));
        assert_eq!(out.get_xyzm(1), CoordinateXYZM::new(2.0, 0.0, 3.0, 30.0));
        assert_eq!(out.get_xyzm(2), CoordinateXYZM::new(3.0, 1.0, 4.0, 40.0));
        assert_eq!(ll.to_string(), "LINESTRING (0 0, 2 0, 3 1)");
    }

    #[test]
    fn linked_line_ring_and_xym_and_empty() {
        let seq = CoordinateSequence::from_xym(&[
            CoordinateXYM::new(0.0, 0.0, 1.0),
            CoordinateXYM::new(10.0, 0.0, 2.0),
            CoordinateXYM::new(10.0, 10.0, 3.0),
            CoordinateXYM::new(0.0, 10.0, 4.0),
            CoordinateXYM::new(0.0, 0.0, 1.0),
        ]);
        let mut ll = LinkedLine::new(seq);
        assert!(ll.is_ring());
        assert_eq!(ll.size(), 4);
        assert!(ll.is_corner(0));
        assert_eq!(ll.prev(0), 3);
        assert_eq!(ll.next(3), 0);

        ll.remove(0);
        assert_eq!(ll.size(), 3);
        assert!(!ll.has_coordinate(0));
        assert_eq!(ll.next(3), 1);
        assert_eq!(ll.prev(1), 3);

        let out = ll.coordinates();
        assert!(!out.has_z());
        assert!(out.has_m());
        assert_eq!(out.len(), 4);
        assert_eq!(out.get_xym(0), CoordinateXYM::new(10.0, 0.0, 2.0));
        assert_eq!(out.get_xym(3), CoordinateXYM::new(10.0, 0.0, 2.0));

        let empty = LinkedLine::new(CoordinateSequence::xy(0));
        assert!(empty.is_empty());
        assert!(!empty.is_ring());
        assert!(!empty.is_corner(0));
        assert!(!empty.has_coordinate(0));
        assert!(empty.coordinates().is_empty());
        assert_eq!(empty.to_string(), "LINESTRING EMPTY");
    }

    #[test]
    fn linked_ring_traversal_removal_and_coordinates() {
        let seq = CoordinateSequence::from_xyz(&[
            Coordinate::new_xyz(0.0, 0.0, 5.0),
            Coordinate::new_xyz(0.0, 10.0, 6.0),
            Coordinate::new_xyz(5.0, 5.0, 7.0),
            Coordinate::new_xyz(10.0, 10.0, 8.0),
            Coordinate::new_xyz(10.0, 0.0, 9.0),
            Coordinate::new_xyz(0.0, 0.0, 5.0),
        ]);
        let mut ring = LinkedRing::new(seq);
        assert_eq!(ring.size(), 5);
        assert_eq!(ring.prev(0), 4);
        assert_eq!(ring.next(4), 0);
        assert_eq!(ring.coordinate(2), Coordinate::new_xyz(5.0, 5.0, 7.0));
        assert_eq!(ring.prev_coordinate(2), Coordinate::new_xyz(0.0, 10.0, 6.0));
        assert_eq!(
            ring.next_coordinate(2),
            Coordinate::new_xyz(10.0, 10.0, 8.0)
        );

        ring.remove(2);
        assert_eq!(ring.size(), 4);
        assert!(!ring.has_coordinate(2));
        assert_eq!(ring.next(1), 3);
        assert_eq!(ring.prev(3), 1);

        let coords = ring.coordinates();
        assert!(coords.has_z());
        assert!(!coords.has_m());
        assert_eq!(coords.len(), 5);
        assert_eq!(coords.get_xyz(0), Coordinate::new_xyz(0.0, 0.0, 5.0));
        assert_eq!(coords.get_xyz(1), Coordinate::new_xyz(0.0, 10.0, 6.0));
        assert_eq!(coords.get_xyz(2), Coordinate::new_xyz(10.0, 10.0, 8.0));
        assert_eq!(coords.get_xyz(3), Coordinate::new_xyz(10.0, 0.0, 9.0));
        assert_eq!(coords.get_xyz(4), Coordinate::new_xyz(0.0, 0.0, 5.0));

        // 2D input produces 2D output (undeclared dim with z = NaN => has_z() == false)
        let seq_2d = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(0.0, 5.0),
            CoordinateXY::new(5.0, 5.0),
            CoordinateXY::new(5.0, 0.0),
            CoordinateXY::new(0.0, 0.0),
        ]);
        let ring_2d = LinkedRing::new(seq_2d);
        let out_2d = ring_2d.coordinates();
        assert!(!out_2d.has_z());
        assert_eq!(out_2d.dimension(), 2);
        assert_eq!(out_2d.len(), 5);

        // Degenerate empty sequence does not panic
        let empty = LinkedRing::new(CoordinateSequence::xy(0));
        assert!(empty.is_empty());
        assert!(!empty.has_coordinate(0));
        assert!(empty.coordinates().is_empty());
    }
}
