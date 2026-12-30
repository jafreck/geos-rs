//! Arena-indexed triangle mesh structures matching GEOS 3.15.1:
//! - [`Tri`] (`include/geos/triangulate/tri/Tri.h`, `src/triangulate/tri/Tri.cpp`)
//! - [`TriEdge`] (`include/geos/triangulate/tri/TriEdge.h`, `src/triangulate/tri/TriEdge.cpp`)
//! - [`TriList`] (`include/geos/triangulate/tri/TriList.h`)
//! - [`TriangulationBuilder`] (`include/geos/triangulate/tri/TriangulationBuilder.h`,
//!   `src/triangulate/tri/TriangulationBuilder.cpp`)
//!
//! Instead of C++ raw `Tri*` pointers, triangles are owned inside a contiguous [`TriList`]
//! arena and reference adjacent triangles via compact 32-bit [`TriId`] handles.

use std::cmp::Ordering;
use std::collections::HashMap;
use std::fmt;
use std::hash::{Hash, Hasher};

use crate::algorithm::LineIntersector;
use crate::core::{
    Coord, CoordKey2D, Coordinate, CoordinateLessThan, CoordinateSequence, CoordinateXY, GeosError,
    GeosResult, Orientation, Triangle,
};
use crate::geom::{Geometry, GeometryFactory, Polygon};

/// Vertex or edge index (`0`, `1`, or `2`) within a [`Tri`], matching C++ `TriIndex`.
pub type TriIndex = usize;

/// Compact 32-bit arena handle identifying a [`Tri`] stored in a [`TriList`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct TriId(u32);

impl TriId {
    /// Creates a [`TriId`] from a zero-based arena slot index.
    #[inline]
    pub fn new(index: usize) -> Self {
        debug_assert!(
            u32::try_from(index).is_ok(),
            "TriId arena index {index} overflows u32"
        );
        Self(index as u32)
    }

    /// Returns the raw `u32` representation.
    #[inline]
    pub const fn raw(self) -> u32 {
        self.0
    }

    /// Returns the zero-based arena slot index.
    #[inline]
    pub const fn index(self) -> usize {
        self.0 as usize
    }
}

impl fmt::Display for TriId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "TriId({})", self.0)
    }
}

/// Trait implemented by [`Tri`] and wrapper types (such as `HullTri`) that can be
/// stored in a [`TriList`] and linked by [`TriangulationBuilder`].
pub trait TriLike: Sized {
    /// Constructs a new element from three clockwise vertices.
    fn from_coords(c0: Coordinate, c1: Coordinate, c2: Coordinate) -> Self;

    /// Returns a shared reference to the underlying [`Tri`].
    fn tri(&self) -> &Tri;

    /// Returns a mutable reference to the underlying [`Tri`].
    fn tri_mut(&mut self) -> &mut Tri;
}

/// A memory-efficient representation of a triangle in a triangulation
/// (`geos::triangulate::tri::Tri`).
///
/// Contains three vertices in clockwise order `(p0, p1, p2)` and optional [`TriId`]
/// handles to the adjacent triangles across each edge:
/// - `tri0`: adjacent across edge `p0 -> p1`
/// - `tri1`: adjacent across edge `p1 -> p2`
/// - `tri2`: adjacent across edge `p2 -> p0`
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Tri {
    /// Vertex 0 of the triangle.
    pub p0: Coordinate,
    /// Vertex 1 of the triangle.
    pub p1: Coordinate,
    /// Vertex 2 of the triangle.
    pub p2: Coordinate,
    tri0: Option<TriId>,
    tri1: Option<TriId>,
    tri2: Option<TriId>,
}

impl Tri {
    /// Constructs a new unlinked [`Tri`] from three [`Coordinate`] vertices.
    #[inline]
    pub const fn new(p0: Coordinate, p1: Coordinate, p2: Coordinate) -> Self {
        Self {
            p0,
            p1,
            p2,
            tri0: None,
            tri1: None,
            tri2: None,
        }
    }

    /// Constructs a new unlinked [`Tri`] from three 2D [`CoordinateXY`] vertices.
    #[inline]
    pub fn from_xy(p0: CoordinateXY, p1: CoordinateXY, p2: CoordinateXY) -> Self {
        Self::new(p0.into(), p1.into(), p2.into())
    }

    /// Sets all three adjacent triangle links at once (`Tri::setAdjacent`).
    #[inline]
    pub fn set_adjacent(&mut self, tri0: Option<TriId>, tri1: Option<TriId>, tri2: Option<TriId>) {
        self.tri0 = tri0;
        self.tri1 = tri1;
        self.tri2 = tri2;
    }

    /// Sets the adjacent triangle across the edge starting at vertex `pt`
    /// (`Tri::setAdjacent(const Coordinate&, Tri*)`).
    pub fn set_adjacent_at_coord(&mut self, pt: &impl Coord, tri: Option<TriId>) -> GeosResult<()> {
        let index = self.get_index_of_coord(pt).ok_or_else(|| {
            GeosError::illegal_argument("Tri::setAdjacent - coordinate is not a triangle vertex")
        })?;
        self.set_tri(index, tri)
    }

    /// Sets the adjacent triangle link for `edge_index` (`0`, `1`, or `2`) (`Tri::setTri`).
    #[inline]
    pub fn set_tri(&mut self, edge_index: TriIndex, tri: Option<TriId>) -> GeosResult<()> {
        match edge_index {
            0 => {
                self.tri0 = tri;
                Ok(())
            }
            1 => {
                self.tri1 = tri;
                Ok(())
            }
            2 => {
                self.tri2 = tri;
                Ok(())
            }
            _ => Err(GeosError::illegal_argument("Tri::setTri - invalid index")),
        }
    }

    /// Replaces this triangle's vertices (`Tri::setCoordinates`).
    #[inline]
    pub fn set_coordinates(&mut self, p0: Coordinate, p1: Coordinate, p2: Coordinate) {
        self.p0 = p0;
        self.p1 = p1;
        self.p2 = p2;
    }

    /// Replaces an existing adjacency reference `tri_old` with `tri_new` (`Tri::replace`).
    #[inline]
    pub fn replace(&mut self, tri_old: TriId, tri_new: Option<TriId>) {
        if self.tri0 == Some(tri_old) {
            self.tri0 = tri_new;
        } else if self.tri1 == Some(tri_old) {
            self.tri1 = tri_new;
        } else if self.tri2 == Some(tri_old) {
            self.tri2 = tri_new;
        }
    }

    /// Returns the directed edge `(start, end)` shared with `neighbor` (`Tri::getEdge`).
    pub fn get_edge(&self, neighbor: TriId) -> GeosResult<(Coordinate, Coordinate)> {
        let index = self.get_index_of_tri(neighbor).ok_or_else(|| {
            GeosError::illegal_argument("Tri::getEdge - triangle is not adjacent")
        })?;
        let next_idx = Self::next(index);
        Ok((self.get_coordinate(index), self.get_coordinate(next_idx)))
    }

    /// Returns the start vertex of edge `i` (`Tri::getEdgeStart`).
    #[inline]
    pub fn get_edge_start(&self, i: TriIndex) -> Coordinate {
        self.get_coordinate(i)
    }

    /// Returns the end vertex of edge `i` (`Tri::getEdgeEnd`).
    #[inline]
    pub fn get_edge_end(&self, i: TriIndex) -> Coordinate {
        self.get_coordinate(Self::next(i))
    }

    /// Tests whether `v` matches any vertex of this triangle in 2D (`Tri::hasCoordinate`).
    #[inline]
    pub fn has_coordinate(&self, v: &impl Coord) -> bool {
        self.p0.equals_2d(v) || self.p1.equals_2d(v) || self.p2.equals_2d(v)
    }

    /// Returns the coordinate at vertex index `i` (`0`, `1`, or `2`) (`Tri::getCoordinate`).
    ///
    /// # Panics
    /// Panics if `i >= 3`. Use [`Self::try_get_coordinate`] for checked access.
    #[inline]
    pub fn get_coordinate(&self, i: TriIndex) -> Coordinate {
        match i {
            0 => self.p0,
            1 => self.p1,
            2 => self.p2,
            _ => panic!("Tri::get_coordinate - invalid index {i}"),
        }
    }

    /// Checked variant of [`Self::get_coordinate`].
    #[inline]
    pub fn try_get_coordinate(&self, i: TriIndex) -> GeosResult<Coordinate> {
        match i {
            0 => Ok(self.p0),
            1 => Ok(self.p1),
            2 => Ok(self.p2),
            _ => Err(GeosError::illegal_argument(
                "Tri::getCoordinate - invalid index",
            )),
        }
    }

    /// Finds the vertex index (`0`, `1`, or `2`) whose 2D coordinates equal `p`
    /// (`Tri::getIndex(const Coordinate&)`).
    #[inline]
    pub fn get_index_of_coord(&self, p: &impl Coord) -> Option<TriIndex> {
        if self.p0.equals_2d(p) {
            Some(0)
        } else if self.p1.equals_2d(p) {
            Some(1)
        } else if self.p2.equals_2d(p) {
            Some(2)
        } else {
            None
        }
    }

    /// Finds the edge index (`0`, `1`, or `2`) adjacent to `tri`
    /// (`Tri::getIndex(const Tri*)`).
    #[inline]
    pub fn get_index_of_tri(&self, tri: TriId) -> Option<TriIndex> {
        if self.tri0 == Some(tri) {
            Some(0)
        } else if self.tri1 == Some(tri) {
            Some(1)
        } else if self.tri2 == Some(tri) {
            Some(2)
        } else {
            None
        }
    }

    /// Returns the adjacent [`TriId`] across edge `i` (`0`, `1`, or `2`) (`Tri::getAdjacent`).
    ///
    /// # Panics
    /// Panics if `i >= 3`. Use [`Self::try_get_adjacent`] for checked access.
    #[inline]
    pub fn get_adjacent(&self, i: TriIndex) -> Option<TriId> {
        match i {
            0 => self.tri0,
            1 => self.tri1,
            2 => self.tri2,
            _ => panic!("Tri::get_adjacent - invalid index {i}"),
        }
    }

    /// Checked variant of [`Self::get_adjacent`].
    #[inline]
    pub fn try_get_adjacent(&self, i: TriIndex) -> GeosResult<Option<TriId>> {
        match i {
            0 => Ok(self.tri0),
            1 => Ok(self.tri1),
            2 => Ok(self.tri2),
            _ => Err(GeosError::illegal_argument(
                "Tri::getAdjacent - invalid index",
            )),
        }
    }

    /// Returns `true` if edge `i` has an adjacent triangle (`Tri::hasAdjacent(TriIndex)`).
    #[inline]
    pub fn has_adjacent_at(&self, i: TriIndex) -> bool {
        self.get_adjacent(i).is_some()
    }

    /// Returns `true` if this triangle has at least one adjacent triangle (`Tri::hasAdjacent()`).
    #[inline]
    pub fn has_adjacent(&self) -> bool {
        self.tri0.is_some() || self.tri1.is_some() || self.tri2.is_some()
    }

    /// Returns `true` if `tri` is adjacent to this triangle (`Tri::isAdjacent`).
    #[inline]
    pub fn is_adjacent(&self, tri: TriId) -> bool {
        self.get_index_of_tri(tri).is_some()
    }

    /// Returns the number of adjacent triangles (`0..=3`) (`Tri::numAdjacent`).
    #[inline]
    pub fn num_adjacent(&self) -> usize {
        usize::from(self.tri0.is_some())
            + usize::from(self.tri1.is_some())
            + usize::from(self.tri2.is_some())
    }

    /// Returns the next vertex/edge index clockwise (`0 -> 1 -> 2 -> 0`) (`Tri::next`).
    #[inline]
    pub const fn next(i: TriIndex) -> TriIndex {
        match i {
            0 => 1,
            1 => 2,
            2 => 0,
            _ => panic!("Tri::next - invalid index"),
        }
    }

    /// Returns the previous vertex/edge index (`0 -> 2 -> 1 -> 0`) (`Tri::prev`).
    #[inline]
    pub const fn prev(i: TriIndex) -> TriIndex {
        match i {
            0 => 2,
            1 => 0,
            2 => 1,
            _ => panic!("Tri::prev - invalid index"),
        }
    }

    /// Returns the vertex index opposite to `edge_index` (`Tri::oppVertex`).
    #[inline]
    pub const fn opp_vertex(edge_index: TriIndex) -> TriIndex {
        Self::prev(edge_index)
    }

    /// Returns the edge index opposite to `vertex_index` (`Tri::oppEdge`).
    #[inline]
    pub const fn opp_edge(vertex_index: TriIndex) -> TriIndex {
        Self::next(vertex_index)
    }

    /// Returns `true` if this triangle has at least one boundary edge (`Tri::isBorder`).
    #[inline]
    pub fn is_border(&self) -> bool {
        self.is_boundary(0) || self.is_boundary(1) || self.is_boundary(2)
    }

    /// Returns `true` if edge `index` has no adjacent triangle (`Tri::isBoundary`).
    #[inline]
    pub fn is_boundary(&self, index: TriIndex) -> bool {
        !self.has_adjacent_at(index)
    }

    /// Computes the 2D midpoint of edge `edge_index` (`Tri::midpoint`).
    #[inline]
    pub fn midpoint(&self, edge_index: TriIndex) -> Coordinate {
        let np0 = self.get_coordinate(edge_index);
        let np1 = self.get_coordinate(Self::next(edge_index));
        Coordinate::new((np0.x + np1.x) / 2.0, (np0.y + np1.y) / 2.0)
    }

    /// Computes the non-negative 2D area of this triangle (`Tri::getArea`).
    #[inline]
    pub fn area(&self) -> f64 {
        Triangle::area_of(&self.p0.to_xy(), &self.p1.to_xy(), &self.p2.to_xy())
    }

    /// Computes the 2D perimeter length of this triangle (`Tri::getLength()`).
    #[inline]
    pub fn length(&self) -> f64 {
        Triangle::length_of(&self.p0.to_xy(), &self.p1.to_xy(), &self.p2.to_xy())
    }

    /// Computes the 2D length of edge `i` (`Tri::getLength(TriIndex)`).
    #[inline]
    pub fn edge_length(&self, i: TriIndex) -> f64 {
        self.get_coordinate(i)
            .distance(&self.get_coordinate(Self::next(i)))
    }

    /// Converts this triangle into a 4-vertex closed [`Polygon`] (`Tri::toPolygon`).
    #[allow(clippy::wrong_self_convention)]
    pub fn to_polygon(&self, gf: &GeometryFactory) -> GeosResult<Polygon> {
        let seq = if !self.p0.z.is_nan() || !self.p1.z.is_nan() || !self.p2.z.is_nan() {
            CoordinateSequence::from_xyz_explicit(&[self.p0, self.p1, self.p2, self.p0])
        } else {
            CoordinateSequence::from_xy(&[
                self.p0.to_xy(),
                self.p1.to_xy(),
                self.p2.to_xy(),
                self.p0.to_xy(),
            ])
        };
        let ring = gf.create_linear_ring(seq)?;
        gf.create_polygon_shell(ring)
    }
}

impl TriLike for Tri {
    #[inline]
    fn from_coords(c0: Coordinate, c1: Coordinate, c2: Coordinate) -> Self {
        Self::new(c0, c1, c2)
    }

    #[inline]
    fn tri(&self) -> &Tri {
        self
    }

    #[inline]
    fn tri_mut(&mut self) -> &mut Tri {
        self
    }
}

impl fmt::Display for Tri {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "POLYGON (({}, {}, {}, {}))",
            self.p0, self.p1, self.p2, self.p0
        )
    }
}

/// Represents a normalized undirected edge of a [`Tri`] used as a lookup key while
/// building a triangulation (`geos::triangulate::tri::TriEdge`).
///
/// Endpoints are normalized so `p0 >= p1` in 2D lexicographic order, matching GEOS
/// `TriEdge::normalize`. Equality and hashing operate on 2D coordinates (normalizing
/// `-0.0` to `+0.0`).
#[derive(Debug, Clone, Copy)]
pub struct TriEdge {
    /// Lexicographically greater (or equal) endpoint.
    pub p0: Coordinate,
    /// Lexicographically smaller (or equal) endpoint.
    pub p1: Coordinate,
}

impl TriEdge {
    /// Constructs a normalized [`TriEdge`] from two coordinates.
    #[inline]
    pub fn new(a: Coordinate, b: Coordinate) -> Self {
        let mut edge = Self { p0: a, p1: b };
        edge.normalize();
        edge
    }

    #[inline]
    fn normalize(&mut self) {
        if CoordinateLessThan::total_cmp(&self.p0, &self.p1) == Ordering::Less {
            std::mem::swap(&mut self.p0, &mut self.p1);
        }
    }
}

impl PartialEq for TriEdge {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        CoordKey2D::from_coord(&self.p0) == CoordKey2D::from_coord(&other.p0)
            && CoordKey2D::from_coord(&self.p1) == CoordKey2D::from_coord(&other.p1)
    }
}

impl Eq for TriEdge {}

impl Hash for TriEdge {
    #[inline]
    fn hash<H: Hasher>(&self, state: &mut H) {
        CoordKey2D::from_coord(&self.p0).hash(state);
        CoordKey2D::from_coord(&self.p1).hash(state);
    }
}

impl fmt::Display for TriEdge {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "LINESTRING ({}, {})", self.p0, self.p1)
    }
}

/// Arena-backed collection owning [`Tri`] (or [`TriLike`]) elements and tracking the
/// ordered list of active [`TriId`] handles (`geos::triangulate::tri::TriList`).
///
/// Removing a triangle unlinks it from adjacent triangles and removes its handle from
/// the active list without invalidating any existing [`TriId`] handles.
#[derive(Debug, Clone)]
pub struct TriList<T = Tri> {
    store: Vec<T>,
    removed: Vec<bool>,
    tris: Vec<TriId>,
}

impl<T> Default for TriList<T> {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl<T> TriList<T> {
    /// Creates an empty [`TriList`].
    #[inline]
    pub fn new() -> Self {
        Self {
            store: Vec::new(),
            removed: Vec::new(),
            tris: Vec::new(),
        }
    }

    /// Creates an empty [`TriList`] with pre-allocated capacity for `capacity` triangles.
    #[inline]
    pub fn with_capacity(capacity: usize) -> Self {
        Self {
            store: Vec::with_capacity(capacity),
            removed: Vec::with_capacity(capacity),
            tris: Vec::with_capacity(capacity),
        }
    }

    /// Returns the number of active triangles in this list (`TriList::size`).
    #[inline]
    pub fn len(&self) -> usize {
        self.tris.len()
    }

    /// Returns `true` if there are no active triangles (`TriList::empty`).
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.tris.is_empty()
    }

    /// Returns the total number of triangles ever allocated in the arena (including removed ones).
    #[inline]
    pub fn arena_len(&self) -> usize {
        self.store.len()
    }

    /// Returns the ordered slice of active [`TriId`] handles (`TriList::getTris`).
    #[inline]
    pub fn ids(&self) -> &[TriId] {
        &self.tris
    }

    /// Returns the active [`TriId`] at list position `pos`.
    #[inline]
    pub fn id_at(&self, pos: usize) -> TriId {
        self.tris[pos]
    }

    /// Returns `true` if `id` has been removed from this list (or is out of range).
    #[inline]
    pub fn is_removed(&self, id: TriId) -> bool {
        self.removed.get(id.index()).copied().unwrap_or(true)
    }

    /// Returns a reference to the triangle element for `id`.
    #[inline]
    pub fn get(&self, id: TriId) -> &T {
        &self.store[id.index()]
    }

    /// Returns a mutable reference to the triangle element for `id`.
    #[inline]
    pub fn get_mut(&mut self, id: TriId) -> &mut T {
        &mut self.store[id.index()]
    }

    /// Checked lookup returning `None` if `id` is out of range.
    #[inline]
    pub fn try_get(&self, id: TriId) -> Option<&T> {
        self.store.get(id.index())
    }

    /// Checked mutable lookup returning `None` if `id` is out of range.
    #[inline]
    pub fn try_get_mut(&mut self, id: TriId) -> Option<&mut T> {
        self.store.get_mut(id.index())
    }

    /// Iterates over `(TriId, &T)` pairs for all active triangles in insertion order.
    #[inline]
    pub fn iter(&self) -> impl Iterator<Item = (TriId, &T)> {
        self.tris.iter().map(|&id| (id, &self.store[id.index()]))
    }

    /// Iterates over `&T` references for all active triangles in insertion order.
    #[inline]
    pub fn iter_tris(&self) -> impl Iterator<Item = &T> {
        self.tris.iter().map(|&id| &self.store[id.index()])
    }
}

impl<T: TriLike> TriList<T> {
    /// Adds a new triangle with vertices `(c0, c1, c2)` and returns its [`TriId`]
    /// (`TriList::add`).
    pub fn add(&mut self, c0: Coordinate, c1: Coordinate, c2: Coordinate) -> TriId {
        let id = TriId::new(self.store.len());
        self.store.push(T::from_coords(c0, c1, c2));
        self.removed.push(false);
        self.tris.push(id);
        id
    }

    /// Adds a new triangle from three 2D [`CoordinateXY`] vertices.
    #[inline]
    pub fn add_xy(&mut self, c0: CoordinateXY, c1: CoordinateXY, c2: CoordinateXY) -> TriId {
        self.add(c0.into(), c1.into(), c2.into())
    }

    /// Adds a new triangle from a 3-coordinate array (`TriList::add(std::array<Coordinate, 3>)`).
    #[inline]
    pub fn add_array(&mut self, corner: [Coordinate; 3]) -> TriId {
        self.add(corner[0], corner[1], corner[2])
    }

    /// Adds a pre-constructed element `item` and returns its [`TriId`].
    pub fn push(&mut self, item: T) -> TriId {
        let id = TriId::new(self.store.len());
        self.store.push(item);
        self.removed.push(false);
        self.tris.push(id);
        id
    }

    /// Unlinks `tri_id` from all adjacent triangles without removing it from the active list
    /// (`Tri::remove()`).
    pub fn unlink(&mut self, tri_id: TriId) -> GeosResult<()> {
        for edge_idx in 0..3 {
            self.unlink_edge(tri_id, edge_idx)?;
        }
        Ok(())
    }

    fn unlink_edge(&mut self, tri_id: TriId, index: TriIndex) -> GeosResult<()> {
        let Some(adj_id) = self.store[tri_id.index()].tri().try_get_adjacent(index)? else {
            return Ok(());
        };
        if let Some(adj_edge) = self.store[adj_id.index()].tri().get_index_of_tri(tri_id) {
            self.store[adj_id.index()]
                .tri_mut()
                .set_tri(adj_edge, None)?;
        }
        self.store[tri_id.index()].tri_mut().set_tri(index, None)?;
        Ok(())
    }

    /// Unlinks `tri_id` from all adjacent triangles and removes it from the active triangle
    /// list (`Tri::remove(TriList<Tri>&)` / `TriList::remove`).
    pub fn remove(&mut self, tri_id: TriId) -> GeosResult<()> {
        self.unlink(tri_id)?;
        if let Some(slot) = self.removed.get_mut(tri_id.index()) {
            *slot = true;
        }
        if let Some(pos) = self.tris.iter().position(|&id| id == tri_id) {
            self.tris.remove(pos);
        }
        Ok(())
    }

    /// Flips the shared edge `index` between `tri_id` and its adjacent neighbor so their
    /// common edge becomes the opposite diagonal of the quadrilateral they form
    /// (`Tri::flip(TriIndex)`).
    ///
    /// Both triangles remain clockwise-oriented and all surrounding neighbor links are
    /// updated accordingly.
    pub fn flip(&mut self, tri_id: TriId, index: TriIndex) -> GeosResult<()> {
        let tri1_id = self.store[tri_id.index()]
            .tri()
            .try_get_adjacent(index)?
            .ok_or_else(|| {
                GeosError::illegal_state("Tri::flip - cannot flip boundary edge with no neighbor")
            })?;

        let index1 = self.store[tri1_id.index()]
            .tri()
            .get_index_of_tri(tri_id)
            .ok_or_else(|| {
                GeosError::illegal_state("Tri::flip - inconsistent adjacency between triangles")
            })?;

        let (adj0, adj1, opp0, adj_prev0, adj_next0) = {
            let t0 = self.store[tri_id.index()].tri();
            (
                t0.get_coordinate(index),
                t0.get_coordinate(Tri::next(index)),
                t0.get_coordinate(Tri::opp_vertex(index)),
                t0.get_adjacent(Tri::prev(index)),
                t0.get_adjacent(Tri::next(index)),
            )
        };
        let (opp1, adj_next1, adj_prev1) = {
            let t1 = self.store[tri1_id.index()].tri();
            (
                t1.get_coordinate(Tri::opp_vertex(index1)),
                t1.get_adjacent(Tri::next(index1)),
                t1.get_adjacent(Tri::prev(index1)),
            )
        };

        // Order: 0: opp0-adj0 edge, 1: opp0-adj1 edge,
        //        2: opp1-adj0 edge, 3: opp1-adj1 edge
        let adjacent = [adj_prev0, adj_next0, adj_next1, adj_prev1];

        {
            let t0 = self.store[tri_id.index()].tri_mut();
            t0.set_coordinates(opp1, opp0, adj0);
            t0.set_adjacent(Some(tri1_id), adjacent[0], adjacent[2]);
        }
        if let Some(a2) = adjacent[2] {
            self.store[a2.index()]
                .tri_mut()
                .replace(tri1_id, Some(tri_id));
        }

        {
            let t1 = self.store[tri1_id.index()].tri_mut();
            t1.set_coordinates(opp0, opp1, adj1);
            t1.set_adjacent(Some(tri_id), adjacent[3], adjacent[1]);
        }
        if let Some(a1) = adjacent[1] {
            self.store[a1.index()]
                .tri_mut()
                .replace(tri_id, Some(tri1_id));
        }

        Ok(())
    }

    /// Tests whether vertex `index` of `tri_id` is an interior vertex (completely
    /// surrounded by adjacent triangles) (`Tri::isInteriorVertex`).
    pub fn is_interior_vertex(&self, tri_id: TriId, index: TriIndex) -> GeosResult<bool> {
        if index >= 3 {
            return Err(GeosError::illegal_argument(
                "Tri::isInteriorVertex - invalid index",
            ));
        }
        let mut curr = tri_id;
        let mut curr_index = index;
        let max_steps = self.store.len() + 1;
        for _ in 0..max_steps {
            let Some(adj) = self.store[curr.index()].tri().get_adjacent(curr_index) else {
                return Ok(false);
            };
            let adj_index = self.store[adj.index()]
                .tri()
                .get_index_of_tri(curr)
                .ok_or_else(|| {
                    GeosError::illegal_state("Inconsistent adjacency - invalid triangulation")
                })?;
            curr = adj;
            curr_index = Tri::next(adj_index);
            if curr == tri_id {
                return Ok(true);
            }
        }
        Err(GeosError::illegal_state(
            "Inconsistent adjacency cycle - invalid triangulation",
        ))
    }

    /// Computes the total 2D area of all active triangles (`TriList::area`).
    pub fn area(&self) -> f64 {
        self.iter_tris().map(|t| t.tri().area()).sum()
    }

    /// Computes the total 2D perimeter length of all active triangles (`TriList::length`).
    pub fn length(&self) -> f64 {
        self.iter_tris().map(|t| t.tri().length()).sum()
    }

    /// Counts how many active triangles contain the vertex at `index` of `tri_id`
    /// (`TriList::degree`).
    pub fn degree(&self, tri_id: TriId, index: TriIndex) -> usize {
        let v = self.store[tri_id.index()].tri().get_coordinate(index);
        let mut count = 0usize;
        for t in self.iter_tris() {
            let tri = t.tri();
            for i in 0..3 {
                if v.equals_2d(&tri.get_coordinate(i)) {
                    count += 1;
                }
            }
        }
        count
    }

    /// Validates clockwise orientation and adjacency consistency of `tri_id`
    /// (`Tri::validate`).
    pub fn validate_tri(&self, tri_id: TriId) -> GeosResult<()> {
        let tri = self.store[tri_id.index()].tri();
        if Orientation::index(&tri.p0, &tri.p1, &tri.p2) != Orientation::CLOCKWISE {
            return Err(GeosError::illegal_argument("Tri is not oriented correctly"));
        }
        for edge_idx in 0..3 {
            self.validate_adjacent(tri_id, edge_idx)?;
        }
        Ok(())
    }

    /// Validates adjacency across `index` of `tri_id`, verifying mutual linkage and
    /// absence of proper edge crossings (`Tri::validateAdjacent`).
    pub fn validate_adjacent(&self, tri_id: TriId, index: TriIndex) -> GeosResult<()> {
        let tri = self.store[tri_id.index()].tri();
        let Some(adj_id) = tri.try_get_adjacent(index)? else {
            return Ok(());
        };
        let adj = self.store[adj_id.index()].tri();
        if !tri.is_adjacent(adj_id) || !adj.is_adjacent(tri_id) {
            return Err(GeosError::illegal_state(
                "Tri::validateAdjacent - asymmetric adjacency link",
            ));
        }

        let mut li = LineIntersector::new();
        for i in 0..3 {
            let p00 = tri.get_coordinate(i);
            let p01 = tri.get_coordinate(Tri::next(i));
            for j in 0..3 {
                let p10 = adj.get_coordinate(j);
                let p11 = adj.get_coordinate(Tri::next(j));
                li.compute_intersection(&p00, &p01, &p10, &p11);
                if li.is_proper() {
                    return Err(GeosError::illegal_state(
                        "Tri::validateAdjacent - adjacent triangles have properly crossing edges",
                    ));
                }
            }
        }
        Ok(())
    }

    /// Validates every active triangle in this list (`TriList::validate`).
    pub fn validate(&self) -> GeosResult<()> {
        for &id in &self.tris {
            self.validate_tri(id)?;
        }
        Ok(())
    }

    /// Converts all active triangles into a `GeometryCollection` of triangular [`Polygon`]s
    /// (`TriList::toGeometry`).
    pub fn to_geometry(&self, gf: &GeometryFactory) -> GeosResult<Geometry> {
        let mut geoms = Vec::with_capacity(self.tris.len());
        for &id in &self.tris {
            let poly = self.store[id.index()].tri().to_polygon(gf)?;
            geoms.push(Geometry::Polygon(poly));
        }
        Ok(Geometry::GeometryCollection(
            gf.create_geometry_collection(geoms),
        ))
    }

    /// Converts an arbitrary subset of triangles into a `GeometryCollection` of [`Polygon`]s
    /// (`Tri::toGeometry`).
    pub fn to_geometry_subset(
        &self,
        ids: impl IntoIterator<Item = TriId>,
        gf: &GeometryFactory,
    ) -> GeosResult<Geometry> {
        let mut geoms = Vec::new();
        for id in ids {
            let poly = self.store[id.index()].tri().to_polygon(gf)?;
            geoms.push(Geometry::Polygon(poly));
        }
        Ok(Geometry::GeometryCollection(
            gf.create_geometry_collection(geoms),
        ))
    }
}

impl<T: TriLike> fmt::Display for TriList<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "TRILIST [{}] (", self.tris.len())?;
        for t in self.iter_tris() {
            writeln!(f, "  {},", t.tri())?;
        }
        write!(f, ")")
    }
}

/// Builds a triangulation from a [`TriList`] by linking adjacent triangles across shared
/// edges (`geos::triangulate::tri::TriangulationBuilder`).
#[derive(Debug, Default)]
pub struct TriangulationBuilder {
    tri_map: HashMap<TriEdge, TriId>,
}

impl TriangulationBuilder {
    /// Creates an empty [`TriangulationBuilder`].
    #[inline]
    pub fn new() -> Self {
        Self {
            tri_map: HashMap::new(),
        }
    }

    /// Creates a [`TriangulationBuilder`] with capacity pre-allocated for `expected_tris`
    /// triangles.
    #[inline]
    pub fn with_capacity(expected_tris: usize) -> Self {
        Self {
            tri_map: HashMap::with_capacity(expected_tris.saturating_mul(2)),
        }
    }

    /// Links all active triangles in `tri_list` into a connected triangulation
    /// (`TriangulationBuilder::build`).
    pub fn build<T: TriLike>(tri_list: &mut TriList<T>) -> GeosResult<()> {
        let mut builder = Self::with_capacity(tri_list.len());
        let n = tri_list.len();
        for i in 0..n {
            let id = tri_list.id_at(i);
            builder.add(tri_list, id)?;
        }
        Ok(())
    }

    /// Links a single triangle `tri_id` in `tri_list` to any already-registered neighbors
    /// sharing an edge with it (`TriangulationBuilder::add`).
    pub fn add<T: TriLike>(&mut self, tri_list: &mut TriList<T>, tri_id: TriId) -> GeosResult<()> {
        let (p0, p1, p2) = {
            let tri = tri_list.get(tri_id).tri();
            (tri.p0, tri.p1, tri.p2)
        };

        let n0 = self.find(p0, p1);
        let n1 = self.find(p1, p2);
        let n2 = self.find(p2, p0);

        tri_list.get_mut(tri_id).tri_mut().set_adjacent(n0, n1, n2);
        self.add_adjacent(tri_list, tri_id, n0, p0, p1)?;
        self.add_adjacent(tri_list, tri_id, n1, p1, p2)?;
        self.add_adjacent(tri_list, tri_id, n2, p2, p0)?;
        Ok(())
    }

    #[inline]
    fn find(&self, p0: Coordinate, p1: Coordinate) -> Option<TriId> {
        let edge = TriEdge::new(p0, p1);
        self.tri_map.get(&edge).copied()
    }

    fn add_adjacent<T: TriLike>(
        &mut self,
        tri_list: &mut TriList<T>,
        tri_id: TriId,
        adj: Option<TriId>,
        p0: Coordinate,
        p1: Coordinate,
    ) -> GeosResult<()> {
        match adj {
            None => {
                self.tri_map.insert(TriEdge::new(p0, p1), tri_id);
                Ok(())
            }
            Some(adj_id) => tri_list
                .get_mut(adj_id)
                .tri_mut()
                .set_adjacent_at_coord(&p1, Some(tri_id)),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn c(x: f64, y: f64) -> Coordinate {
        Coordinate::new(x, y)
    }

    #[test]
    fn tri_edge_normalizes_and_hashes_consistently() {
        let e1 = TriEdge::new(c(0.0, 0.0), c(1.0, 2.0));
        let e2 = TriEdge::new(c(1.0, 2.0), c(-0.0, 0.0));
        assert_eq!(e1, e2);
        assert_eq!(e1.p0, c(1.0, 2.0));
        assert_eq!(e1.p1, c(0.0, 0.0));

        let mut map = HashMap::new();
        map.insert(e1, 42usize);
        assert_eq!(map.get(&e2), Some(&42));
        assert_eq!(e1.to_string(), "LINESTRING (1 2, 0 0)");
    }

    #[test]
    fn tri_builder_links_quad_and_flip_preserves_consistency() {
        // Unit square split into two CW triangles along diagonal (0,0)-(1,1):
        // T0: (0,0) -> (0,1) -> (1,1) (CW)
        // T1: (1,1) -> (1,0) -> (0,0) (CW)
        let mut list: TriList = TriList::new();
        let t0 = list.add(c(0.0, 0.0), c(0.0, 1.0), c(1.0, 1.0));
        let t1 = list.add(c(1.0, 1.0), c(1.0, 0.0), c(0.0, 0.0));

        TriangulationBuilder::build(&mut list).unwrap();
        list.validate().unwrap();

        // Shared edge is (1,1)->(0,0) which is edge 2 in T0 and edge 2 in T1
        assert_eq!(list.get(t0).get_adjacent(2), Some(t1));
        assert_eq!(list.get(t1).get_adjacent(2), Some(t0));
        assert_eq!(list.get(t0).num_adjacent(), 1);
        assert!(list.get(t0).is_border());
        assert_eq!(
            list.get(t0).get_edge(t1).unwrap(),
            (c(1.0, 1.0), c(0.0, 0.0))
        );
        assert!((list.area() - 1.0).abs() < 1e-12);
        assert_eq!(list.degree(t0, 0), 2);
        assert_eq!(list.degree(t0, 1), 1);

        // Flip shared diagonal -> becomes (0,1)-(1,0)
        list.flip(t0, 2).unwrap();
        list.validate().unwrap();
        assert!((list.area() - 1.0).abs() < 1e-12);
        assert!(list.get(t0).is_adjacent(t1));
        assert!(list.get(t1).is_adjacent(t0));
        assert_eq!(
            list.get(t0).get_edge(t1).unwrap(),
            (c(1.0, 0.0), c(0.0, 1.0))
        );

        // Convert to GeometryCollection of 2 Polygons
        let gf = GeometryFactory::new();
        let gc = list.to_geometry(&gf).unwrap();
        assert_eq!(gc.num_geometries(), 2);
        assert!((gc.area() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn interior_vertex_and_remove_update_neighbors() {
        // 4 CW triangles meeting at center (1, 1) inside square [0,2]x[0,2]
        let center = c(1.0, 1.0);
        let bl = c(0.0, 0.0);
        let tl = c(0.0, 2.0);
        let tr = c(2.0, 2.0);
        let br = c(2.0, 0.0);

        let mut list: TriList = TriList::new();
        let t_left = list.add(center, bl, tl);
        let t_top = list.add(center, tl, tr);
        let t_right = list.add(center, tr, br);
        let t_bottom = list.add(center, br, bl);

        TriangulationBuilder::build(&mut list).unwrap();
        list.validate().unwrap();

        // Vertex 0 is center -> interior vertex
        assert!(list.is_interior_vertex(t_left, 0).unwrap());
        // Vertex 1 is corner -> boundary vertex
        assert!(!list.is_interior_vertex(t_left, 1).unwrap());
        assert_eq!(list.degree(t_left, 0), 4);

        // Remove t_top -> center is no longer interior, t_left & t_right lose neighbor
        list.remove(t_top).unwrap();
        assert_eq!(list.len(), 3);
        assert!(list.is_removed(t_top));
        assert!(!list.is_interior_vertex(t_left, 0).unwrap());
        assert_eq!(list.get(t_left).num_adjacent(), 1);
        assert_eq!(list.get(t_right).num_adjacent(), 1);
        assert_eq!(list.get(t_bottom).num_adjacent(), 2);
        list.validate().unwrap();
    }

    #[test]
    fn custom_tri_like_wrapper_works_with_tri_list_and_builder() {
        #[derive(Debug, Clone)]
        struct TaggedTri {
            inner: Tri,
            tag: usize,
        }

        impl TriLike for TaggedTri {
            fn from_coords(c0: Coordinate, c1: Coordinate, c2: Coordinate) -> Self {
                Self {
                    inner: Tri::new(c0, c1, c2),
                    tag: 0,
                }
            }
            fn tri(&self) -> &Tri {
                &self.inner
            }
            fn tri_mut(&mut self) -> &mut Tri {
                &mut self.inner
            }
        }

        let mut list: TriList<TaggedTri> = TriList::new();
        let a = list.add(c(0.0, 0.0), c(0.0, 2.0), c(2.0, 2.0));
        let b = list.add(c(2.0, 2.0), c(2.0, 0.0), c(0.0, 0.0));
        list.get_mut(a).tag = 10;
        list.get_mut(b).tag = 20;

        TriangulationBuilder::build(&mut list).unwrap();
        list.validate().unwrap();
        assert_eq!(list.get(a).tag, 10);
        assert_eq!(list.get(b).tag, 20);
        assert!(list.get(a).tri().is_adjacent(b));
    }
}
