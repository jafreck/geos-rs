//! Safe arena-indexed Guibas–Stolfi quad-edge data structure matching GEOS 3.15.1
//! (`include/geos/triangulate/quadedge/QuadEdge.h`, `src/triangulate/quadedge/QuadEdge.cpp`,
//! and `include/geos/triangulate/quadedge/QuadEdgeQuartet.h`).
//!
//! Instead of C++ raw pointers and relative pointer arithmetic within `QuadEdgeQuartet`,
//! every directed primal/dual edge is identified by a compact 32-bit [`QuadEdgeId`] whose
//! upper 30 bits index the [`QuadEdgeQuartet`] in [`QuadEdgeArena`] and whose lower 2 bits
//! encode its quartet slot (`0..=3`). Consequently [`QuadEdgeId::rot`],
//! [`QuadEdgeId::inv_rot`], and [`QuadEdgeId::sym`] are branchless O(1) bit operations.

use std::fmt;

use crate::core::LineSegment;

use crate::triangulate::quadedge::vertex::Vertex;

/// Compact 32-bit handle identifying a single directed [`QuadEdge`] within a [`QuadEdgeArena`].
///
/// Encoding:
/// - `raw >> 2`: index of the owning [`QuadEdgeQuartet`] in the arena (`0 .. MAX_QUARTETS`)
/// - `raw & 3`: slot index (`0..=3`) inside the quartet
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct QuadEdgeId(u32);

impl QuadEdgeId {
    /// Maximum number of [`QuadEdgeQuartet`]s addressable by a 32-bit [`QuadEdgeId`] (`2^30`).
    pub const MAX_QUARTETS: usize = 1 << 30;

    /// Constructs a [`QuadEdgeId`] from a quartet index and slot number (`0..=3`).
    #[inline]
    pub fn new(quartet_index: usize, edge_num: u8) -> Self {
        debug_assert!(
            quartet_index < Self::MAX_QUARTETS,
            "QuadEdgeId quartet index overflow"
        );
        debug_assert!(edge_num < 4, "QuadEdgeId edge_num must be 0..=3");
        Self(((quartet_index as u32) << 2) | (u32::from(edge_num) & 3))
    }

    /// Constructs the base (`slot 0`) [`QuadEdgeId`] for `quartet_index`.
    #[inline]
    pub fn from_quartet(quartet_index: usize) -> Self {
        Self::new(quartet_index, 0)
    }

    /// Returns the raw packed `u32` representation.
    #[inline]
    pub const fn raw(self) -> u32 {
        self.0
    }

    /// Returns the index of the owning [`QuadEdgeQuartet`] in the arena.
    #[inline]
    pub const fn quartet_index(self) -> usize {
        (self.0 >> 2) as usize
    }

    /// Returns the slot number (`0..=3`) inside the owning [`QuadEdgeQuartet`].
    #[inline]
    pub const fn edge_num(self) -> usize {
        (self.0 & 3) as usize
    }

    /// Returns the base (`slot 0`) edge of this edge's quartet.
    #[inline]
    pub const fn base(self) -> Self {
        Self(self.0 & !3)
    }

    /// Gets the dual of this edge, directed from its right to its left (`QuadEdge::rot`).
    #[inline]
    pub const fn rot(self) -> Self {
        Self((self.0 & !3) | ((self.0 + 1) & 3))
    }

    /// Gets the dual of this edge, directed from its left to its right (`QuadEdge::invRot`).
    #[inline]
    pub const fn inv_rot(self) -> Self {
        Self((self.0 & !3) | (self.0.wrapping_add(3) & 3))
    }

    /// Gets the edge from the destination to the origin of this edge (`QuadEdge::sym`).
    #[inline]
    pub const fn sym(self) -> Self {
        Self(self.0 ^ 2)
    }
}

impl fmt::Display for QuadEdgeId {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "QuadEdgeId({}:{})",
            self.quartet_index(),
            self.edge_num()
        )
    }
}

/// A single directed edge slot inside a [`QuadEdgeQuartet`] (`geos::triangulate::quadedge::QuadEdge`).
#[derive(Debug, Clone, Copy)]
pub struct QuadEdge {
    vertex: Vertex,
    next: QuadEdgeId,
    is_alive: bool,
    visited: bool,
}

impl QuadEdge {
    #[inline]
    fn new(next: QuadEdgeId) -> Self {
        Self {
            vertex: Vertex::default(),
            next,
            is_alive: true,
            visited: false,
        }
    }

    /// Returns the vertex at the origin of this directed edge (`QuadEdge::orig`).
    #[inline]
    pub const fn orig(&self) -> &Vertex {
        &self.vertex
    }

    /// Sets the origin vertex of this directed edge (`QuadEdge::setOrig`).
    #[inline]
    pub fn set_orig(&mut self, o: Vertex) {
        self.vertex = o;
    }

    /// Returns the handle of the next CCW edge around the origin (`QuadEdge::oNext`).
    #[inline]
    pub const fn next(&self) -> QuadEdgeId {
        self.next
    }

    /// Sets the next CCW edge around the origin (`QuadEdge::setNext`).
    #[inline]
    pub fn set_next(&mut self, next: QuadEdgeId) {
        self.next = next;
    }

    /// Tests whether this edge has not been deleted (`QuadEdge::isLive`).
    #[inline]
    pub const fn is_live(&self) -> bool {
        self.is_alive
    }

    /// Tests whether this edge is marked visited (`QuadEdge::isVisited`).
    #[inline]
    pub const fn is_visited(&self) -> bool {
        self.visited
    }

    /// Sets the visited flag (`QuadEdge::setVisited`).
    #[inline]
    pub fn set_visited(&mut self, v: bool) {
        self.visited = v;
    }
}

/// A quartet of 4 coupled primal/dual [`QuadEdge`]s (`geos::triangulate::quadedge::QuadEdgeQuartet`).
#[derive(Debug, Clone, Copy)]
pub struct QuadEdgeQuartet {
    edges: [QuadEdge; 4],
}

impl QuadEdgeQuartet {
    /// Creates a new isolated quartet at `quartet_index` with standard Guibas–Stolfi
    /// initial `next` linkages (`e[0]->e[0], e[1]->e[3], e[2]->e[2], e[3]->e[1]`).
    #[inline]
    pub fn new(quartet_index: usize) -> Self {
        let base = QuadEdgeId::from_quartet(quartet_index);
        Self {
            edges: [
                QuadEdge::new(base),           // 0 -> 0
                QuadEdge::new(base.inv_rot()), // 1 -> 3
                QuadEdge::new(base.sym()),     // 2 -> 2
                QuadEdge::new(base.rot()),     // 3 -> 1
            ],
        }
    }

    /// Returns a reference to the base edge (`e[0]`).
    #[inline]
    pub const fn base(&self) -> &QuadEdge {
        &self.edges[0]
    }

    /// Returns a mutable reference to the base edge (`e[0]`).
    #[inline]
    pub fn base_mut(&mut self) -> &mut QuadEdge {
        &mut self.edges[0]
    }

    /// Returns a reference to edge slot `num` (`0..=3`).
    #[inline]
    pub const fn edge(&self, num: usize) -> &QuadEdge {
        &self.edges[num]
    }

    /// Returns a mutable reference to edge slot `num` (`0..=3`).
    #[inline]
    pub fn edge_mut(&mut self, num: usize) -> &mut QuadEdge {
        &mut self.edges[num]
    }

    /// Sets the visited state on all 4 edges of this quartet (`QuadEdgeQuartet::setVisited`).
    #[inline]
    pub fn set_visited(&mut self, status: bool) {
        for edge in &mut self.edges {
            edge.visited = status;
        }
    }

    /// Marks all 4 edges of this quartet as deleted (`QuadEdge::remove`).
    #[inline]
    pub fn remove(&mut self) {
        for edge in &mut self.edges {
            edge.is_alive = false;
        }
    }
}

/// Flat contiguous arena storing [`QuadEdgeQuartet`]s indexed by [`QuadEdgeId`].
///
/// Entries are append-only (never removed from the backing `Vec`) so all [`QuadEdgeId`]
/// handles remain permanently valid, mirroring GEOS's `std::deque<QuadEdgeQuartet>`.
#[derive(Debug, Clone, Default)]
pub struct QuadEdgeArena {
    quartets: Vec<QuadEdgeQuartet>,
}

impl QuadEdgeArena {
    /// Creates an empty [`QuadEdgeArena`].
    #[inline]
    pub fn new() -> Self {
        Self {
            quartets: Vec::new(),
        }
    }

    /// Creates an empty [`QuadEdgeArena`] with pre-allocated quartet capacity.
    #[inline]
    pub fn with_capacity(capacity: usize) -> Self {
        Self {
            quartets: Vec::with_capacity(capacity),
        }
    }

    /// Returns the number of quartets stored in this arena (matching `quadEdges.size()`).
    #[inline]
    pub fn len(&self) -> usize {
        self.quartets.len()
    }

    /// Returns `true` if no quartets have been allocated.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.quartets.is_empty()
    }

    /// Returns a slice of all allocated [`QuadEdgeQuartet`]s.
    #[inline]
    pub fn quartets(&self) -> &[QuadEdgeQuartet] {
        &self.quartets
    }

    /// Returns a mutable slice of all allocated [`QuadEdgeQuartet`]s.
    #[inline]
    pub fn quartets_mut(&mut self) -> &mut [QuadEdgeQuartet] {
        &mut self.quartets
    }

    /// Returns a shared reference to the [`QuadEdge`] identified by `id`.
    #[inline]
    pub fn get(&self, id: QuadEdgeId) -> &QuadEdge {
        self.quartets[id.quartet_index()].edge(id.edge_num())
    }

    /// Returns a mutable reference to the [`QuadEdge`] identified by `id`.
    #[inline]
    pub fn get_mut(&mut self, id: QuadEdgeId) -> &mut QuadEdge {
        self.quartets[id.quartet_index()].edge_mut(id.edge_num())
    }

    // ------------------------------------------------------------------------
    // Construction & topological operators
    // ------------------------------------------------------------------------

    /// Creates a new [`QuadEdgeQuartet`] from origin `o` to destination `d`
    /// (`QuadEdge::makeEdge` / `QuadEdgeQuartet::makeEdge`).
    pub fn make_edge(&mut self, o: Vertex, d: Vertex) -> QuadEdgeId {
        let idx = self.quartets.len();
        assert!(
            idx < QuadEdgeId::MAX_QUARTETS,
            "QuadEdgeArena capacity exceeded"
        );
        let mut quartet = QuadEdgeQuartet::new(idx);
        quartet.edges[0].vertex = o;
        quartet.edges[2].vertex = d;
        self.quartets.push(quartet);
        QuadEdgeId::from_quartet(idx)
    }

    /// Creates a new edge connecting `dest(a)` to `orig(b)` such that `a`, `b`, and the
    /// new edge all share the same left face (`QuadEdge::connect`).
    pub fn connect(&mut self, a: QuadEdgeId, b: QuadEdgeId) -> QuadEdgeId {
        let o = *self.dest(a);
        let d = *self.orig(b);
        let q0 = self.make_edge(o, d);
        let a_lnext = self.l_next(a);
        self.splice(q0, a_lnext);
        self.splice(q0.sym(), b);
        q0
    }

    /// Splices two edges `a` and `b` together or apart (`QuadEdge::splice`).
    #[inline]
    pub fn splice(&mut self, a: QuadEdgeId, b: QuadEdgeId) {
        let alpha = self.o_next(a).rot();
        let beta = self.o_next(b).rot();

        let t1 = self.o_next(b);
        let t2 = self.o_next(a);
        let t3 = self.o_next(beta);
        let t4 = self.o_next(alpha);

        self.set_next(a, t1);
        self.set_next(b, t2);
        self.set_next(alpha, t3);
        self.set_next(beta, t4);
    }

    /// Turns edge `e` counter-clockwise inside its enclosing quadrilateral (`QuadEdge::swap`).
    pub fn swap(&mut self, e: QuadEdgeId) {
        let a = self.o_prev(e);
        let b = self.o_prev(e.sym());
        self.splice(e, a);
        self.splice(e.sym(), b);
        let a_lnext = self.l_next(a);
        self.splice(e, a_lnext);
        let b_lnext = self.l_next(b);
        self.splice(e.sym(), b_lnext);
        let a_dest = *self.dest(a);
        let b_dest = *self.dest(b);
        self.set_orig(e, a_dest);
        self.set_dest(e, b_dest);
    }

    /// Marks the quartet of `e` as deleted without detaching it (`QuadEdge::remove`).
    ///
    /// To both detach `e` from surrounding rings and mark it deleted, use
    /// [`crate::triangulate::quadedge::QuadEdgeSubdivision::remove`].
    #[inline]
    pub fn remove_edge(&mut self, e: QuadEdgeId) {
        self.quartets[e.quartet_index()].remove();
    }

    /// Clears the `visited` flag on every edge in the arena.
    pub fn clear_visited(&mut self) {
        for quartet in &mut self.quartets {
            quartet.set_visited(false);
        }
    }

    // ------------------------------------------------------------------------
    // QuadEdge Algebra
    // ------------------------------------------------------------------------

    /// Gets the dual edge directed from right to left (`QuadEdge::rot`).
    #[inline]
    pub const fn rot(&self, e: QuadEdgeId) -> QuadEdgeId {
        e.rot()
    }

    /// Gets the dual edge directed from left to right (`QuadEdge::invRot`).
    #[inline]
    pub const fn inv_rot(&self, e: QuadEdgeId) -> QuadEdgeId {
        e.inv_rot()
    }

    /// Gets the symmetric (reversed) edge (`QuadEdge::sym`).
    #[inline]
    pub const fn sym(&self, e: QuadEdgeId) -> QuadEdgeId {
        e.sym()
    }

    /// Gets the next CCW edge around the origin of `e` (`QuadEdge::oNext`).
    #[inline]
    pub fn o_next(&self, e: QuadEdgeId) -> QuadEdgeId {
        self.get(e).next
    }

    /// Gets the next CW edge around the origin of `e` (`QuadEdge::oPrev`).
    #[inline]
    pub fn o_prev(&self, e: QuadEdgeId) -> QuadEdgeId {
        self.o_next(e.rot()).rot()
    }

    /// Gets the next CCW edge into the destination of `e` (`QuadEdge::dNext`).
    #[inline]
    pub fn d_next(&self, e: QuadEdgeId) -> QuadEdgeId {
        self.o_next(e.sym()).sym()
    }

    /// Gets the next CW edge into the destination of `e` (`QuadEdge::dPrev`).
    #[inline]
    pub fn d_prev(&self, e: QuadEdgeId) -> QuadEdgeId {
        self.o_next(e.inv_rot()).inv_rot()
    }

    /// Gets the CCW edge around the left face following `e` (`QuadEdge::lNext`).
    #[inline]
    pub fn l_next(&self, e: QuadEdgeId) -> QuadEdgeId {
        self.o_next(e.inv_rot()).rot()
    }

    /// Gets the CCW edge around the left face before `e` (`QuadEdge::lPrev`).
    #[inline]
    pub fn l_prev(&self, e: QuadEdgeId) -> QuadEdgeId {
        self.o_next(e).sym()
    }

    /// Gets the CCW edge around the right face following `e` (`QuadEdge::rNext`).
    #[inline]
    pub fn r_next(&self, e: QuadEdgeId) -> QuadEdgeId {
        self.o_next(e.rot()).inv_rot()
    }

    /// Gets the CCW edge around the right face before `e` (`QuadEdge::rPrev`).
    #[inline]
    pub fn r_prev(&self, e: QuadEdgeId) -> QuadEdgeId {
        self.o_next(e.sym())
    }

    // ------------------------------------------------------------------------
    // Data Access & Predicates
    // ------------------------------------------------------------------------

    /// Sets the next CCW edge around the origin of `e` (`QuadEdge::setNext`).
    #[inline]
    pub fn set_next(&mut self, e: QuadEdgeId, next: QuadEdgeId) {
        self.get_mut(e).next = next;
    }

    /// Tests whether `e` is live (`QuadEdge::isLive`).
    #[inline]
    pub fn is_live(&self, e: QuadEdgeId) -> bool {
        self.get(e).is_alive
    }

    /// Tests whether `e` is marked visited (`QuadEdge::isVisited`).
    #[inline]
    pub fn is_visited(&self, e: QuadEdgeId) -> bool {
        self.get(e).visited
    }

    /// Sets the visited flag of `e` (`QuadEdge::setVisited`).
    #[inline]
    pub fn set_visited(&mut self, e: QuadEdgeId, visited: bool) {
        self.get_mut(e).visited = visited;
    }

    /// Gets the origin vertex of `e` (`QuadEdge::orig`).
    #[inline]
    pub fn orig(&self, e: QuadEdgeId) -> &Vertex {
        &self.get(e).vertex
    }

    /// Gets the destination vertex of `e` (`QuadEdge::dest`).
    #[inline]
    pub fn dest(&self, e: QuadEdgeId) -> &Vertex {
        &self.get(e.sym()).vertex
    }

    /// Sets the origin vertex of `e` (`QuadEdge::setOrig`).
    #[inline]
    pub fn set_orig(&mut self, e: QuadEdgeId, o: Vertex) {
        self.get_mut(e).vertex = o;
    }

    /// Sets the destination vertex of `e` (`QuadEdge::setDest`).
    #[inline]
    pub fn set_dest(&mut self, e: QuadEdgeId, d: Vertex) {
        self.get_mut(e.sym()).vertex = d;
    }

    /// Gets the primary edge of `e` and `e.sym()` (`QuadEdge::getPrimary`): the orientation
    /// for which `orig <= dest` according to standard 2D coordinate ordering.
    #[inline]
    pub fn get_primary(&self, e: QuadEdgeId) -> QuadEdgeId {
        if self
            .orig(e)
            .coordinate()
            .compare_to(self.dest(e).coordinate())
            <= 0
        {
            e
        } else {
            e.sym()
        }
    }

    /// Computes the Euclidean 2D length of `e` (`QuadEdge::getLength`).
    #[inline]
    pub fn length(&self, e: QuadEdgeId) -> f64 {
        self.orig(e)
            .coordinate()
            .distance(self.dest(e).coordinate())
    }

    /// Tests whether `a` and `b` have the same oriented 2D segment geometry
    /// (`QuadEdge::equalsOriented`).
    #[inline]
    pub fn equals_oriented(&self, a: QuadEdgeId, b: QuadEdgeId) -> bool {
        self.orig(a)
            .coordinate()
            .equals_2d(self.orig(b).coordinate())
            && self
                .dest(a)
                .coordinate()
                .equals_2d(self.dest(b).coordinate())
    }

    /// Tests whether `a` and `b` represent the same undirected 2D line segment
    /// (`QuadEdge::equalsNonOriented`).
    #[inline]
    pub fn equals_non_oriented(&self, a: QuadEdgeId, b: QuadEdgeId) -> bool {
        self.equals_oriented(a, b) || self.equals_oriented(a, b.sym())
    }

    /// Converts edge `e` into a [`LineSegment`] (`QuadEdge::toLineSegment`).
    #[inline]
    pub fn to_line_segment(&self, e: QuadEdgeId) -> LineSegment {
        LineSegment::new(*self.orig(e).coordinate(), *self.dest(e).coordinate())
    }

    /// Formats edge `e` matching GEOS's `operator<<(ostream&, const QuadEdge*)`.
    pub fn format_edge(&self, e: QuadEdgeId) -> String {
        format!(
            "( {}, {} )",
            self.orig(e).coordinate(),
            self.dest(e).coordinate()
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quad_edge_id_rot_inv_rot_sym_identities() {
        for q in [0usize, 1, 42, 100_000] {
            for num in 0u8..4 {
                let e = QuadEdgeId::new(q, num);
                assert_eq!(e.quartet_index(), q);
                assert_eq!(e.edge_num(), num as usize);
                assert_eq!(e.base(), QuadEdgeId::from_quartet(q));
                assert_eq!(e.rot().inv_rot(), e);
                assert_eq!(e.inv_rot().rot(), e);
                assert_eq!(e.rot().rot(), e.sym());
                assert_eq!(e.sym().sym(), e);
                assert_eq!(e.rot().rot().rot(), e.inv_rot());
                assert_eq!(e.rot().rot().rot().rot(), e);
            }
        }
    }

    #[test]
    fn make_edge_splice_connect_swap_and_remove() {
        let mut arena = QuadEdgeArena::new();
        let a = Vertex::new(0.0, 0.0);
        let b = Vertex::new(10.0, 0.0);
        let c = Vertex::new(10.0, 10.0);
        let d = Vertex::new(0.0, 10.0);

        // Build square ABCD with diagonal AC:
        // Triangle 1 (CCW): A -> B -> C -> A
        // Triangle 2 (CCW): A -> C -> D -> A
        let ab = arena.make_edge(a, b);
        let bc = arena.make_edge(b, c);
        arena.splice(ab.sym(), bc);
        let ca = arena.connect(bc, ab);

        assert_eq!(arena.l_next(ab), bc);
        assert_eq!(arena.l_next(bc), ca);
        assert_eq!(arena.l_next(ca), ab);
        assert_eq!(arena.l_prev(ab), ca);
        assert_eq!(arena.l_prev(bc), ab);
        assert_eq!(arena.l_prev(ca), bc);

        // Build square ABCD with diagonal CA splitting quad into 2 CCW triangles
        let mut arena = QuadEdgeArena::new();
        let ab = arena.make_edge(a, b);
        let bc = arena.make_edge(b, c);
        arena.splice(ab.sym(), bc);
        let cd = arena.make_edge(c, d);
        arena.splice(bc.sym(), cd);
        let da = arena.make_edge(d, a);
        arena.splice(cd.sym(), da);
        arena.splice(da.sym(), ab);

        // Connect C (dest of bc) to A (orig of ab) -> diagonal CA splitting quad into 2 CCW triangles
        let ca = arena.connect(bc, ab);
        assert_eq!(*arena.orig(ca), c);
        assert_eq!(*arena.dest(ca), a);
        // Left face of ab is A -> B -> C -> A
        assert_eq!(arena.l_next(ab), bc);
        assert_eq!(arena.l_next(bc), ca);
        assert_eq!(arena.l_next(ca), ab);
        // Left face of ca.sym() (AC) is A -> C -> D -> A
        let ac = ca.sym();
        assert_eq!(arena.l_next(ac), cd);
        assert_eq!(arena.l_next(cd), da);
        assert_eq!(arena.l_next(da), ac);

        // Swap diagonal CA -> should flip CCW to BD (or DB)!
        arena.swap(ca);
        // After swap of ca (orig C, dest A):
        // a_edge = ca.oPrev() = cd (orig C, dest D)
        // b_edge = ca.sym().oPrev() = ab (orig A, dest B)
        // new ca has orig = D, dest = B
        assert_eq!(*arena.orig(ca), d);
        assert_eq!(*arena.dest(ca), b);
        assert_eq!(arena.l_next(da), ab);
        assert_eq!(arena.l_next(ab), ca.sym());
        assert_eq!(arena.l_next(ca.sym()), da);
        assert_eq!(arena.l_next(bc), cd);
        assert_eq!(arena.l_next(cd), ca);
        assert_eq!(arena.l_next(ca), bc);

        // Primary edge ordering and segment utilities
        assert_eq!(arena.get_primary(ab), ab);
        assert_eq!(arena.get_primary(ab.sym()), ab);
        assert!((arena.length(ab) - 10.0).abs() < 1e-12);
        assert!(arena.equals_oriented(ab, ab));
        assert!(!arena.equals_oriented(ab, ab.sym()));
        assert!(arena.equals_non_oriented(ab, ab.sym()));
        assert_eq!(
            arena.to_line_segment(ab),
            LineSegment::from_xy(0.0, 0.0, 10.0, 0.0)
        );

        // Remove marks all 4 slots in quartet dead
        assert!(arena.is_live(ca));
        arena.remove_edge(ca);
        assert!(!arena.is_live(ca));
        assert!(!arena.is_live(ca.rot()));
        assert!(!arena.is_live(ca.sym()));
        assert!(!arena.is_live(ca.inv_rot()));
    }

    #[test]
    fn full_navigation_algebra_and_vertex_side_tests() {
        let mut arena = QuadEdgeArena::new();
        let a = Vertex::new(0.0, 0.0);
        let b = Vertex::new(10.0, 0.0);
        let c = Vertex::new(5.0, 10.0);

        let ab = arena.make_edge(a, b);
        let bc = arena.make_edge(b, c);
        arena.splice(ab.sym(), bc);
        let ca = arena.connect(bc, ab);

        // o_next / o_prev inverse around every vertex
        for e in [ab, bc, ca, ab.sym(), bc.sym(), ca.sym()] {
            assert_eq!(arena.o_prev(arena.o_next(e)), e);
            assert_eq!(arena.o_next(arena.o_prev(e)), e);
            assert_eq!(arena.d_prev(arena.d_next(e)), e);
            assert_eq!(arena.d_next(arena.d_prev(e)), e);
            assert_eq!(arena.l_prev(arena.l_next(e)), e);
            assert_eq!(arena.l_next(arena.l_prev(e)), e);
            assert_eq!(arena.r_prev(arena.r_next(e)), e);
            assert_eq!(arena.r_next(arena.r_prev(e)), e);
        }

        // Right face of ab is the exterior face; r_next cycles CCW around it: ab -> ca -> bc -> ab
        assert_eq!(arena.r_next(ab), ca);
        assert_eq!(arena.r_next(ca), bc);
        assert_eq!(arena.r_next(bc), ab);
        assert_eq!(arena.r_prev(ab), bc);

        // Vertex left_of / right_of relative to ab (0,0 -> 10,0)
        assert!(c.left_of(ab, &arena));
        assert!(!c.right_of(ab, &arena));
        assert!(c.right_of(ab.sym(), &arena));
        assert!(!c.left_of(ab.sym(), &arena));

        // Collinear point is neither left_of nor right_of
        let mid = Vertex::new(5.0, 0.0);
        assert!(!mid.left_of(ab, &arena));
        assert!(!mid.right_of(ab, &arena));

        // Format check
        assert!(arena.format_edge(ab).contains("0 0"));
        assert!(arena.format_edge(ab).contains("10 0"));
    }
}
