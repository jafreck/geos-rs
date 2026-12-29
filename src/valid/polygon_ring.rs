//! Safe arena-indexed polygon ring touch graph and self-touch tracking matching GEOS 3.15.1:
//! - [`PolygonRingTouch`] (`include/geos/operation/valid/PolygonRingTouch.h`, `src/operation/valid/PolygonRingTouch.cpp`)
//! - [`PolygonRingSelfNode`] (`include/geos/operation/valid/PolygonRingSelfNode.h`, `src/operation/valid/PolygonRingSelfNode.cpp`)
//! - [`PolygonRing`], [`PolygonRingId`], and [`PolygonRingArena`] (`include/geos/operation/valid/PolygonRing.h`, `src/operation/valid/PolygonRing.cpp`)

use std::collections::BTreeMap;
use std::sync::Arc;

use crate::algorithm::PolygonNodeTopology;
use crate::core::{CoordinateSequence, CoordinateXY, Orientation};
use crate::geom::LinearRing;

/// Safe handle identifying a [`PolygonRing`] stored inside a [`PolygonRingArena`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct PolygonRingId(pub usize);

// ============================================================================
// PolygonRingTouch
// ============================================================================

/// Represents a touch link from one [`PolygonRing`] to another at a 2D point
/// (`geos::operation::valid::PolygonRingTouch`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PolygonRingTouch {
    ring: PolygonRingId,
    touch_pt: CoordinateXY,
}

impl PolygonRingTouch {
    /// Creates a touch record targeting `ring` at `touch_pt`.
    #[inline]
    pub const fn new(ring: PolygonRingId, touch_pt: CoordinateXY) -> Self {
        Self { ring, touch_pt }
    }

    /// Returns the 2D coordinate of the touch point (`PolygonRingTouch::getCoordinate`).
    #[inline]
    pub const fn coordinate(&self) -> &CoordinateXY {
        &self.touch_pt
    }

    /// Returns the target ring's arena identifier (`PolygonRingTouch::getRing`).
    #[inline]
    pub const fn ring_id(&self) -> PolygonRingId {
        self.ring
    }

    /// Returns `true` if this touch occurs at the same 2D location as `pt`
    /// (`PolygonRingTouch::isAtLocation`).
    #[inline]
    pub fn is_at_location(&self, pt: &CoordinateXY) -> bool {
        self.touch_pt.equals_2d(pt)
    }
}

// ============================================================================
// PolygonRingSelfNode
// ============================================================================

/// Represents a non-crossing self-touch node in a polygon ring (`geos::operation::valid::PolygonRingSelfNode`).
///
/// Used when inverted rings are allowed to verify that every self-touch pinches into
/// the exterior rather than disconnecting the polygon interior.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PolygonRingSelfNode {
    node_pt: CoordinateXY,
    e00: CoordinateXY,
    e01: CoordinateXY,
    e10: CoordinateXY,
    e11: CoordinateXY,
}

impl PolygonRingSelfNode {
    /// Creates a new self-touch node at `node_pt` with incident ring corner endpoints
    /// `(e00, e01)` and `(e10, e11)`.
    #[inline]
    pub const fn new(
        node_pt: CoordinateXY,
        e00: CoordinateXY,
        e01: CoordinateXY,
        e10: CoordinateXY,
        e11: CoordinateXY,
    ) -> Self {
        Self {
            node_pt,
            e00,
            e01,
            e10,
            e11,
        }
    }

    /// Returns the self-touch node coordinate (`PolygonRingSelfNode::getCoordinate`).
    #[inline]
    pub const fn coordinate(&self) -> &CoordinateXY {
        &self.node_pt
    }

    /// Tests whether this self-touch has the segments of each half of the touch lying
    /// in the exterior of the polygon (`PolygonRingSelfNode::isExterior`).
    ///
    /// Returns `true` for a valid exterior self-touch (e.g., an inverted shell pinching
    /// inward to form a hole, or a hole pinching outward), and `false` for an invalid
    /// interior self-touch that disconnects the polygon interior.
    pub fn is_exterior(&self, is_interior_on_right: bool) -> bool {
        let _ = self.e11;
        // Either corner and either of the other edges could be tested (full symmetry).
        let is_interior_seg = PolygonNodeTopology::is_interior_segment(
            &self.node_pt,
            &self.e00,
            &self.e01,
            &self.e10,
        );
        if is_interior_on_right {
            !is_interior_seg
        } else {
            is_interior_seg
        }
    }
}

// ============================================================================
// PolygonRing
// ============================================================================

/// Represents a ring of a polygon (shell or hole) in the polygon touch graph
/// (`geos::operation::valid::PolygonRing`).
///
/// Stored inside a [`PolygonRingArena`] and referenced via [`PolygonRingId`] handles
/// so touch graphs and hole-cycle traversal require zero raw pointers.
#[derive(Debug, Clone)]
pub struct PolygonRing {
    /// Per-polygon ring index: `-1` for a shell, `0..num_holes` for holes.
    id: i32,
    /// Arena handle of this ring itself.
    self_id: PolygonRingId,
    /// Arena handle of the parent polygon's shell (equals `self_id` if this is a shell).
    shell: PolygonRingId,
    /// Shared coordinates of the underlying [`LinearRing`] (used to determine orientation).
    ring_coords: Arc<CoordinateSequence>,
    /// Root of the touch-graph connected component containing this ring.
    touch_set_root: Option<PolygonRingId>,
    /// Single recorded touch per adjacent ring within the same polygon, keyed by `ring.id`
    /// (`BTreeMap` preserves GEOS `std::map<int, PolygonRingTouch>` deterministic ordering).
    touches: BTreeMap<i32, PolygonRingTouch>,
    /// Recorded self-touch nodes in this ring (when inverted rings are permitted).
    self_nodes: Vec<PolygonRingSelfNode>,
}

impl PolygonRing {
    /// Returns the per-polygon ring id (`-1` for a shell, hole index `>= 0` for a hole).
    #[inline]
    pub const fn ring_index(&self) -> i32 {
        self.id
    }

    /// Returns this ring's arena identifier.
    #[inline]
    pub const fn arena_id(&self) -> PolygonRingId {
        self.self_id
    }

    /// Returns the arena identifier of this ring's parent polygon shell.
    #[inline]
    pub const fn shell_id(&self) -> PolygonRingId {
        self.shell
    }

    /// Returns `true` if this ring is a polygon shell (`PolygonRing::isShell`).
    #[inline]
    pub const fn is_shell(&self) -> bool {
        self.shell.0 == self.self_id.0
    }

    /// Returns `true` if `self` and `other` belong to the same polygon
    /// (`PolygonRing::isSamePolygon`).
    #[inline]
    pub const fn is_same_polygon(&self, other: &Self) -> bool {
        self.shell.0 == other.shell.0
    }

    /// Records a self-touch node on this ring (`PolygonRing::addSelfTouch`).
    #[inline]
    pub fn add_self_touch(
        &mut self,
        origin: CoordinateXY,
        e00: CoordinateXY,
        e01: CoordinateXY,
        e10: CoordinateXY,
        e11: CoordinateXY,
    ) {
        self.self_nodes
            .push(PolygonRingSelfNode::new(origin, e00, e01, e10, e11));
    }

    /// Finds the location of an invalid interior self-touch in this ring, if any
    /// (`PolygonRing::findInteriorSelfNode`).
    pub fn find_interior_self_node(&self) -> Option<CoordinateXY> {
        if self.self_nodes.is_empty() {
            return None;
        }

        // Interior is on the Right if the ring is a CW shell or a CCW hole.
        let is_ccw = Orientation::is_ccw(&self.ring_coords);
        let is_interior_on_right = self.is_shell() ^ is_ccw;

        for self_node in &self.self_nodes {
            if !self_node.is_exterior(is_interior_on_right) {
                return Some(*self_node.coordinate());
            }
        }
        None
    }

    #[inline]
    const fn is_in_touch_set(&self) -> bool {
        self.touch_set_root.is_some()
    }

    #[inline]
    fn set_touch_set_root(&mut self, root: PolygonRingId) {
        self.touch_set_root = Some(root);
    }

    #[inline]
    const fn touch_set_root(&self) -> Option<PolygonRingId> {
        self.touch_set_root
    }

    #[inline]
    fn has_touches(&self) -> bool {
        !self.touches.is_empty()
    }

    #[inline]
    fn touches_vec(&self) -> Vec<PolygonRingTouch> {
        self.touches.values().copied().collect()
    }

    /// Tests if this ring touches `other_ring_index` only at `pt` (or not at all)
    /// (`PolygonRing::isOnlyTouch`).
    #[inline]
    fn is_only_touch(&self, other_ring_index: i32, pt: &CoordinateXY) -> bool {
        if self.touches.is_empty() {
            return true;
        }
        match self.touches.get(&other_ring_index) {
            None => true,
            Some(touch) => touch.is_at_location(pt),
        }
    }

    /// Inserts a touch link to `other_ring_id` (keyed by `other_ring_index`) if not already present.
    #[inline]
    fn insert_touch(
        &mut self,
        other_ring_index: i32,
        other_ring_id: PolygonRingId,
        pt: CoordinateXY,
    ) {
        self.touches
            .entry(other_ring_index)
            .or_insert_with(|| PolygonRingTouch::new(other_ring_id, pt));
    }
}

// ============================================================================
// PolygonRingArena
// ============================================================================

/// Safe arena owning all [`PolygonRing`] nodes for a polygon topology analysis pass.
#[derive(Debug, Clone, Default)]
pub struct PolygonRingArena {
    rings: Vec<PolygonRing>,
}

impl PolygonRingArena {
    /// Creates an empty `PolygonRingArena`.
    #[inline]
    pub const fn new() -> Self {
        Self { rings: Vec::new() }
    }

    /// Creates a `PolygonRingArena` with pre-allocated capacity.
    #[inline]
    pub fn with_capacity(capacity: usize) -> Self {
        Self {
            rings: Vec::with_capacity(capacity),
        }
    }

    /// Returns the number of rings stored in this arena.
    #[inline]
    pub fn len(&self) -> usize {
        self.rings.len()
    }

    /// Returns `true` if the arena contains no rings.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.rings.is_empty()
    }

    /// Allocates a shell [`PolygonRing`] for `ring` and returns its [`PolygonRingId`].
    pub fn create_shell(&mut self, ring: &LinearRing) -> PolygonRingId {
        self.create_shell_from_coords(Arc::clone(ring.shared_coordinates()))
    }

    /// Allocates a shell [`PolygonRing`] from shared coordinates.
    pub fn create_shell_from_coords(
        &mut self,
        ring_coords: Arc<CoordinateSequence>,
    ) -> PolygonRingId {
        let id = PolygonRingId(self.rings.len());
        self.rings.push(PolygonRing {
            id: -1,
            self_id: id,
            shell: id,
            ring_coords,
            touch_set_root: None,
            touches: BTreeMap::new(),
            self_nodes: Vec::new(),
        });
        id
    }

    /// Allocates a hole [`PolygonRing`] with per-polygon `hole_index` belonging to `shell`.
    pub fn create_hole(
        &mut self,
        ring: &LinearRing,
        hole_index: i32,
        shell: PolygonRingId,
    ) -> PolygonRingId {
        self.create_hole_from_coords(Arc::clone(ring.shared_coordinates()), hole_index, shell)
    }

    /// Allocates a hole [`PolygonRing`] from shared coordinates.
    pub fn create_hole_from_coords(
        &mut self,
        ring_coords: Arc<CoordinateSequence>,
        hole_index: i32,
        shell: PolygonRingId,
    ) -> PolygonRingId {
        let id = PolygonRingId(self.rings.len());
        self.rings.push(PolygonRing {
            id: hole_index,
            self_id: id,
            shell,
            ring_coords,
            touch_set_root: None,
            touches: BTreeMap::new(),
            self_nodes: Vec::new(),
        });
        id
    }

    /// Returns a reference to the ring at `id`, if valid.
    #[inline]
    pub fn get(&self, id: PolygonRingId) -> Option<&PolygonRing> {
        self.rings.get(id.0)
    }

    /// Returns a mutable reference to the ring at `id`, if valid.
    #[inline]
    pub fn get_mut(&mut self, id: PolygonRingId) -> Option<&mut PolygonRing> {
        self.rings.get_mut(id.0)
    }

    /// Tests whether an optional ring handle represents a shell
    /// (`PolygonRing::isShell(const PolygonRing*)`).
    ///
    /// Matches GEOS semantics: `None` (no ring metadata attached) returns `true`.
    #[inline]
    pub fn is_shell(&self, ring_id: Option<PolygonRingId>) -> bool {
        match ring_id {
            None => true,
            Some(id) => self.rings.get(id.0).map_or(true, PolygonRing::is_shell),
        }
    }

    /// Records a touch location between two rings and reports whether they already
    /// touch at a different location (`PolygonRing::addTouch`).
    ///
    /// Returns `true` if the two rings belong to the same polygon and already touch at
    /// a different 2D location (a double-touch disconnecting the polygon interior).
    pub fn add_touch(
        &mut self,
        ring0: Option<PolygonRingId>,
        ring1: Option<PolygonRingId>,
        pt: CoordinateXY,
    ) -> bool {
        let (Some(id0), Some(id1)) = (ring0, ring1) else {
            return false;
        };
        let (Some(r0), Some(r1)) = (self.rings.get(id0.0), self.rings.get(id1.0)) else {
            return false;
        };

        // Only record touches within a single polygon.
        if !r0.is_same_polygon(r1) {
            return false;
        }

        let r0_idx = r0.ring_index();
        let r1_idx = r1.ring_index();

        if !r0.is_only_touch(r1_idx, &pt) {
            return true;
        }
        if !r1.is_only_touch(r0_idx, &pt) {
            return true;
        }

        self.rings[id0.0].insert_touch(r1_idx, id1, pt);
        self.rings[id1.0].insert_touch(r0_idx, id0, pt);
        false
    }

    /// Finds a vertex location where a chain of holes (possibly including the shell)
    /// forms a cycle in the ring touch graph (`PolygonRing::findHoleCycleLocation`).
    pub fn find_hole_cycle_location(
        &mut self,
        poly_rings: &[PolygonRingId],
    ) -> Option<CoordinateXY> {
        for &ring_id in poly_rings {
            if !self.rings[ring_id.0].is_in_touch_set() {
                if let Some(hole_cycle_loc) = self.find_hole_cycle_for_root(ring_id) {
                    return Some(hole_cycle_loc);
                }
            }
        }
        None
    }

    /// Finds the location of an invalid interior self-touch in `poly_rings`, if any
    /// (`PolygonRing::findInteriorSelfNode`).
    pub fn find_interior_self_node(&self, poly_rings: &[PolygonRingId]) -> Option<CoordinateXY> {
        for &ring_id in poly_rings {
            if let Some(interior_self_node) = self.rings[ring_id.0].find_interior_self_node() {
                return Some(interior_self_node);
            }
        }
        None
    }

    fn find_hole_cycle_for_root(&mut self, root: PolygonRingId) -> Option<CoordinateXY> {
        if self.rings[root.0].is_in_touch_set() {
            return None;
        }

        self.rings[root.0].set_touch_set_root(root);

        if !self.rings[root.0].has_touches() {
            return None;
        }

        let mut touch_stack = Vec::new();
        self.init_touch_stack(root, &mut touch_stack);

        while let Some(touch) = touch_stack.pop() {
            if let Some(hole_cycle_pt) = self.scan_for_hole_cycle(touch, root, &mut touch_stack) {
                return Some(hole_cycle_pt);
            }
        }
        None
    }

    fn init_touch_stack(&mut self, root: PolygonRingId, touch_stack: &mut Vec<PolygonRingTouch>) {
        let touches = self.rings[root.0].touches_vec();
        for touch in touches {
            self.rings[touch.ring_id().0].set_touch_set_root(root);
            touch_stack.push(touch);
        }
    }

    fn scan_for_hole_cycle(
        &mut self,
        current_touch: PolygonRingTouch,
        root: PolygonRingId,
        touch_stack: &mut Vec<PolygonRingTouch>,
    ) -> Option<CoordinateXY> {
        let poly_ring = current_touch.ring_id();
        let current_pt = *current_touch.coordinate();

        let touches = self.rings[poly_ring.0].touches_vec();
        for touch in touches {
            // Skip touches at the entry point to avoid trivial cycles (already processed or queued).
            if current_pt.equals_2d(touch.coordinate()) {
                continue;
            }

            let touch_ring = touch.ring_id();
            if self.rings[touch_ring.0].touch_set_root() == Some(root) {
                return Some(*touch.coordinate());
            }

            self.rings[touch_ring.0].set_touch_set_root(root);
            touch_stack.push(touch);
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::GeometryFactory;

    fn make_ring(pts: &[(f64, f64)]) -> LinearRing {
        let gf = GeometryFactory::new();
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_linear_ring(CoordinateSequence::from_xy(&coords))
            .unwrap()
    }

    #[test]
    fn touch_graph_double_touch_and_cycle_detection() {
        let shell_r = make_ring(&[
            (0.0, 0.0),
            (0.0, 10.0),
            (10.0, 10.0),
            (10.0, 0.0),
            (0.0, 0.0),
        ]);
        let hole_r = make_ring(&[(1.0, 1.0), (4.0, 1.0), (4.0, 4.0), (1.0, 4.0), (1.0, 1.0)]);

        // 1. Single touch is fine; duplicate touch at SAME point is fine; touch at DIFFERENT point is double touch
        let mut arena = PolygonRingArena::new();
        let s = arena.create_shell(&shell_r);
        let h0 = arena.create_hole(&hole_r, 0, s);
        let s_other = arena.create_shell(&shell_r);

        assert!(arena.is_shell(None));
        assert!(arena.is_shell(Some(s)));
        assert!(!arena.is_shell(Some(h0)));

        // Different polygons are ignored
        assert!(!arena.add_touch(Some(s), Some(s_other), CoordinateXY::new(0.0, 0.0)));
        assert!(!arena.add_touch(Some(s), Some(s_other), CoordinateXY::new(10.0, 10.0)));

        // Same polygon single touch (repeated at same location is not a double touch)
        assert!(!arena.add_touch(Some(s), Some(h0), CoordinateXY::new(5.0, 0.0)));
        assert!(!arena.add_touch(Some(s), Some(h0), CoordinateXY::new(5.0, 0.0)));
        // Second touch at different location IS a double touch
        assert!(arena.add_touch(Some(s), Some(h0), CoordinateXY::new(5.0, 10.0)));

        // 2. Tree of touches (s -- h0 -- h1) has NO cycle
        let mut tree_arena = PolygonRingArena::new();
        let ts = tree_arena.create_shell(&shell_r);
        let th0 = tree_arena.create_hole(&hole_r, 0, ts);
        let th1 = tree_arena.create_hole(&hole_r, 1, ts);
        assert!(!tree_arena.add_touch(Some(ts), Some(th0), CoordinateXY::new(5.0, 0.0)));
        assert!(!tree_arena.add_touch(Some(th0), Some(th1), CoordinateXY::new(5.0, 5.0)));
        assert_eq!(tree_arena.find_hole_cycle_location(&[ts, th0, th1]), None);

        // 3. Cycle (s -- h0 -- h1 -- s) IS detected
        let mut cyc_arena = PolygonRingArena::new();
        let cs = cyc_arena.create_shell(&shell_r);
        let ch0 = cyc_arena.create_hole(&hole_r, 0, cs);
        let ch1 = cyc_arena.create_hole(&hole_r, 1, cs);
        assert!(!cyc_arena.add_touch(Some(cs), Some(ch0), CoordinateXY::new(5.0, 0.0)));
        assert!(!cyc_arena.add_touch(Some(ch0), Some(ch1), CoordinateXY::new(5.0, 5.0)));
        assert!(!cyc_arena.add_touch(Some(ch1), Some(cs), CoordinateXY::new(5.0, 10.0)));
        assert!(cyc_arena
            .find_hole_cycle_location(&[cs, ch0, ch1])
            .is_some());

        // 4. Three rings all touching at the SAME single point (no cycle!)
        let mut star_arena = PolygonRingArena::new();
        let ss = star_arena.create_shell(&shell_r);
        let sh0 = star_arena.create_hole(&hole_r, 0, ss);
        let sh1 = star_arena.create_hole(&hole_r, 1, ss);
        let common = CoordinateXY::new(5.0, 5.0);
        assert!(!star_arena.add_touch(Some(ss), Some(sh0), common));
        assert!(!star_arena.add_touch(Some(sh0), Some(sh1), common));
        assert!(!star_arena.add_touch(Some(sh1), Some(ss), common));
        assert_eq!(star_arena.find_hole_cycle_location(&[ss, sh0, sh1]), None);
    }

    #[test]
    fn self_node_exterior_vs_interior_classification() {
        // CW shell: interior is on the right.
        let cw_shell = make_ring(&[
            (0.0, 0.0),
            (0.0, 10.0),
            (10.0, 10.0),
            (10.0, 0.0),
            (0.0, 0.0),
        ]);
        let mut arena = PolygonRingArena::new();
        let s = arena.create_shell(&cw_shell);

        // Corner at (5,5): a0=(5,1) -> (5,5) -> a1=(9,5), interior is SE (on right).
        // Exterior self-touch has second corner in NW (exterior).
        let ext_node = PolygonRingSelfNode::new(
            CoordinateXY::new(5.0, 5.0),
            CoordinateXY::new(5.0, 1.0),
            CoordinateXY::new(9.0, 5.0),
            CoordinateXY::new(2.0, 8.0),
            CoordinateXY::new(1.0, 5.0),
        );
        assert!(ext_node.is_exterior(true));
        assert!(!ext_node.is_exterior(false));

        // Interior self-touch has second corner in SE (interior).
        arena.get_mut(s).unwrap().add_self_touch(
            CoordinateXY::new(5.0, 5.0),
            CoordinateXY::new(5.0, 1.0),
            CoordinateXY::new(9.0, 5.0),
            CoordinateXY::new(8.0, 2.0),
            CoordinateXY::new(7.0, 1.0),
        );
        assert_eq!(
            arena.find_interior_self_node(&[s]),
            Some(CoordinateXY::new(5.0, 5.0))
        );
    }
}
