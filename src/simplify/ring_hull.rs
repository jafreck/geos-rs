//! Ring hull construction and spatial indexing
//! (`geos::simplify::RingHull`, `geos::simplify::RingHullIndex`) matching GEOS 3.15.1
//! (`include/geos/simplify/RingHull.h`, `src/simplify/RingHull.cpp`,
//! `include/geos/simplify/RingHullIndex.h`, `src/simplify/RingHullIndex.cpp`).

use std::cmp::{Ordering, Reverse};
use std::collections::BinaryHeap;

use crate::core::{
    Coordinate, CoordinateSequence, CoordinateXY, Envelope, GeosResult, Orientation, Triangle,
};
use crate::geom::{GeometryFactory, LineString, LinearRing, Polygon};
use crate::index::VertexSequencePackedRtree;

use crate::simplify::linked_line::LinkedRing;

/// Spatial index over [`RingHull`] arena handles (`geos::simplify::RingHullIndex`).
///
/// Stores `(hull_id, envelope)` entries so multiple rings can test candidate corner
/// triangles against one another without raw pointers or overlapping mutable borrows.
#[derive(Debug, Clone)]
pub struct RingHullIndex {
    entries: Vec<(usize, Envelope)>,
    enabled: bool,
}

impl RingHullIndex {
    /// Creates an enabled, empty `RingHullIndex`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            entries: Vec::new(),
            enabled: true,
        }
    }

    /// Returns whether this index is enabled (`RingHullIndex::enabled()`).
    #[inline]
    pub const fn is_enabled(&self) -> bool {
        self.enabled
    }

    /// Sets whether this index is enabled (`RingHullIndex::enabled(bool)`).
    #[inline]
    pub fn set_enabled(&mut self, enabled: bool) {
        self.enabled = enabled;
    }

    /// Registers a ring hull arena handle with its bounding envelope.
    #[inline]
    pub fn add(&mut self, hull_id: usize, envelope: Envelope) {
        self.entries.push((hull_id, envelope));
    }

    /// Registers a [`RingHull`] handle using its cached bounding envelope.
    #[inline]
    pub fn add_hull(&mut self, hull_id: usize, hull: &RingHull) {
        self.add(hull_id, *hull.envelope());
    }

    /// Returns the number of indexed ring hulls.
    #[inline]
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    /// Alias for [`Self::len`].
    #[inline]
    pub fn size(&self) -> usize {
        self.entries.len()
    }

    /// Returns `true` if no ring hulls are registered in this index.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Returns the arena IDs of all indexed ring hulls whose envelopes intersect
    /// `query_env`.
    pub fn query(&self, query_env: &Envelope) -> Vec<usize> {
        let mut result = Vec::new();
        self.query_into(query_env, &mut result);
        result
    }

    /// Appends the arena IDs of all indexed ring hulls whose envelopes intersect
    /// `query_env` into `result`.
    pub fn query_into(&self, query_env: &Envelope, result: &mut Vec<usize>) {
        for &(hull_id, env_hull) in &self.entries {
            if query_env.intersects(&env_hull) {
                result.push(hull_id);
            }
        }
    }
}

impl Default for RingHullIndex {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

/// Candidate removable corner in a [`RingHull`], ordered by `(area, index)` ascending.
#[derive(Debug, Clone, Copy)]
struct Corner {
    index: usize,
    prev: usize,
    next: usize,
    area: f64,
}

impl Corner {
    #[inline]
    const fn new(index: usize, prev: usize, next: usize, area: f64) -> Self {
        Self {
            index,
            prev,
            next,
            area,
        }
    }

    #[inline]
    fn cmp_key(&self, other: &Self) -> Ordering {
        if self.area == other.area {
            self.index.cmp(&other.index)
        } else if self.area < other.area {
            Ordering::Less
        } else if self.area > other.area {
            Ordering::Greater
        } else {
            self.area
                .total_cmp(&other.area)
                .then_with(|| self.index.cmp(&other.index))
        }
    }

    #[inline]
    const fn is_vertex(&self, p_index: usize) -> bool {
        p_index == self.index || p_index == self.prev || p_index == self.next
    }

    #[inline]
    const fn index(&self) -> usize {
        self.index
    }

    #[inline]
    const fn area(&self) -> f64 {
        self.area
    }

    #[inline]
    fn envelope(&self, ring: &LinkedRing) -> Envelope {
        let pp = ring.coordinate_xy(self.prev);
        let p = ring.coordinate_xy(self.index);
        let pn = ring.coordinate_xy(self.next);
        let mut env = Envelope::from_coords(&pp, &pn);
        env.expand_to_include_coord(&p);
        env
    }

    #[inline]
    fn intersects(&self, v: &CoordinateXY, ring: &LinkedRing) -> bool {
        let pp = ring.coordinate_xy(self.prev);
        let p = ring.coordinate_xy(self.index);
        let pn = ring.coordinate_xy(self.next);
        Triangle::intersects_of(&pp, &p, &pn, v)
    }

    #[inline]
    fn is_removed(&self, ring: &LinkedRing) -> bool {
        ring.prev(self.index) != self.prev || ring.next(self.index) != self.next
    }

    #[allow(dead_code)]
    fn to_line_string(self, ring: &LinkedRing) -> GeosResult<LineString> {
        let mut coords = CoordinateSequence::new();
        coords.push(ring.coordinate(self.prev));
        coords.push(ring.coordinate(self.index));
        coords.push(ring.coordinate(self.next));
        GeometryFactory::new().create_line_string(coords)
    }
}

impl PartialEq for Corner {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}

impl Eq for Corner {}

impl PartialOrd for Corner {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Corner {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        self.cmp_key(other)
    }
}

/// Computes an outer or inner topology-preserving hull of a single [`LinearRing`]
/// (`geos::simplify::RingHull`).
#[derive(Debug, Clone)]
pub struct RingHull {
    factory: GeometryFactory,
    envelope: Envelope,
    target_vertex_num: f64,
    target_area_delta: f64,
    vertex_ring: LinkedRing,
    area_delta: f64,
    vertex_index: VertexSequencePackedRtree,
    corner_queue: BinaryHeap<Reverse<Corner>>,
}

impl RingHull {
    /// Creates a new `RingHull` for `ring`.
    ///
    /// When `is_outer` is `true`, vertices are oriented CW so concave corners are removed
    /// outward; when `is_outer` is `false`, vertices are oriented CCW so corners are
    /// removed inward.
    pub fn new(ring: &LinearRing, is_outer: bool) -> Self {
        let mut coords = ring.coordinates();
        let orient_cw = is_outer;
        if orient_cw == Orientation::is_ccw(ring.coordinates_ro()) {
            coords.reverse();
        }

        let mut vertex_index = VertexSequencePackedRtree::new(&coords);
        if !coords.is_empty() {
            // Remove duplicate closing vertex
            vertex_index.remove(coords.len() - 1);
        }
        let vertex_ring = LinkedRing::new(coords);

        let mut hull = Self {
            factory: ring.factory(),
            envelope: *ring.envelope_internal(),
            target_vertex_num: -1.0,
            target_area_delta: -1.0,
            vertex_ring,
            area_delta: 0.0,
            vertex_index,
            corner_queue: BinaryHeap::new(),
        };

        for i in 0..hull.vertex_ring.size() {
            hull.add_corner(i);
        }
        hull
    }

    /// Sets the target minimum vertex count (`RingHull::setMinVertexNum`).
    #[inline]
    pub fn set_min_vertex_num(&mut self, min_vertex_num: usize) {
        self.target_vertex_num = min_vertex_num as f64;
    }

    /// Sets the maximum cumulative area change (`RingHull::setMaxAreaDelta`).
    #[inline]
    pub fn set_max_area_delta(&mut self, max_area_delta: f64) {
        self.target_area_delta = max_area_delta;
    }

    /// Returns the bounding envelope of the input ring (`RingHull::getEnvelope`).
    #[inline]
    pub const fn envelope(&self) -> &Envelope {
        &self.envelope
    }

    /// Tests whether the corner at `index` is strictly convex (CW turn in the ring's
    /// working orientation) (`RingHull::isConvex`).
    #[inline]
    pub fn is_convex(vertex_ring: &LinkedRing, index: usize) -> bool {
        let pp = vertex_ring.prev_coordinate_xy(index);
        let p = vertex_ring.coordinate_xy(index);
        let pn = vertex_ring.next_coordinate_xy(index);
        Orientation::CLOCKWISE == Orientation::index(&pp, &p, &pn)
    }

    /// Computes the triangle area formed by vertex `index` and its neighbors
    /// (`RingHull::area`).
    #[inline]
    pub fn area(vertex_ring: &LinkedRing, index: usize) -> f64 {
        let pp = vertex_ring.prev_coordinate_xy(index);
        let p = vertex_ring.coordinate_xy(index);
        let pn = vertex_ring.next_coordinate_xy(index);
        Triangle::area_of(&pp, &p, &pn)
    }

    /// Computes the simplified hull of this ring without checking other rings.
    pub fn compute(&mut self) {
        let empty_index = RingHullIndex::new();
        let mut vertex_buf = Vec::new();
        let mut hull_buf = Vec::new();
        while self.vertex_ring.size() > 3 {
            let Some(Reverse(corner)) = self.corner_queue.pop() else {
                break;
            };
            if corner.is_removed(&self.vertex_ring) {
                continue;
            }
            if self.is_at_target(&corner) {
                return;
            }
            if self.is_removable_in_arena(
                &corner,
                0,
                &[],
                &[],
                &empty_index,
                &mut vertex_buf,
                &mut hull_buf,
            ) {
                self.remove_corner(&corner);
            }
        }
    }

    /// Computes and returns the simplified [`LinearRing`] without checking other rings.
    pub fn get_hull(&mut self) -> GeosResult<LinearRing> {
        self.compute();
        self.to_linear_ring()
    }

    /// Computes the simplified hull of `hulls[hull_id]` while testing candidate corners
    /// against all other rings registered in `hull_index` (`RingHull::compute`).
    pub fn compute_in_arena(hulls: &mut [RingHull], hull_id: usize, hull_index: &RingHullIndex) {
        if hull_id >= hulls.len() {
            return;
        }
        let (left, rest) = hulls.split_at_mut(hull_id);
        let Some((current, right)) = rest.split_first_mut() else {
            return;
        };
        let mut vertex_buf = Vec::new();
        let mut hull_buf = Vec::new();
        while current.vertex_ring.size() > 3 {
            let Some(Reverse(corner)) = current.corner_queue.pop() else {
                break;
            };
            if corner.is_removed(&current.vertex_ring) {
                continue;
            }
            if current.is_at_target(&corner) {
                return;
            }
            if current.is_removable_in_arena(
                &corner,
                hull_id,
                left,
                right,
                hull_index,
                &mut vertex_buf,
                &mut hull_buf,
            ) {
                current.remove_corner(&corner);
            }
        }
    }

    /// Computes the simplified hull of `hulls[hull_id]` using `hull_index` and returns
    /// the resulting [`LinearRing`] (`RingHull::getHull`).
    pub fn get_hull_in_arena(
        hulls: &mut [RingHull],
        hull_id: usize,
        hull_index: &RingHullIndex,
    ) -> GeosResult<LinearRing> {
        Self::compute_in_arena(hulls, hull_id, hull_index);
        hulls[hull_id].to_linear_ring()
    }

    /// Builds a [`LinearRing`] from the current state of this hull's linked ring.
    pub fn to_linear_ring(&self) -> GeosResult<LinearRing> {
        let hull_pts = self.vertex_ring.coordinates();
        self.factory.create_linear_ring(hull_pts)
    }

    /// Queries active hull vertices intersecting `query_env`, appending them to `pts`
    /// (`RingHull::queryHull`).
    pub fn query_hull(&self, query_env: &Envelope, pts: &mut Vec<Coordinate>) {
        let mut result = Vec::new();
        self.vertex_index.query(query_env, &mut result);
        for index in result {
            if !self.vertex_ring.has_coordinate(index) {
                continue;
            }
            pts.push(self.vertex_ring.coordinate(index));
        }
    }

    /// Converts the current ring hull state into a single-ring [`Polygon`]
    /// (`RingHull::toGeometry`).
    pub fn to_geometry(&self) -> GeosResult<Polygon> {
        let fact = GeometryFactory::new();
        let coords = self.vertex_ring.coordinates();
        let ring = fact.create_linear_ring(coords)?;
        fact.create_polygon_shell(ring)
    }

    fn add_corner(&mut self, i: usize) {
        if Self::is_convex(&self.vertex_ring, i) {
            return;
        }
        let corner = Corner::new(
            i,
            self.vertex_ring.prev(i),
            self.vertex_ring.next(i),
            Self::area(&self.vertex_ring, i),
        );
        self.corner_queue.push(Reverse(corner));
    }

    #[inline]
    fn is_at_target(&self, corner: &Corner) -> bool {
        if self.target_vertex_num >= 0.0 {
            let d_vertex_ring_size = self.vertex_ring.size() as f64;
            return d_vertex_ring_size < self.target_vertex_num;
        }
        if self.target_area_delta >= 0.0 {
            return self.area_delta + corner.area() > self.target_area_delta;
        }
        true
    }

    fn remove_corner(&mut self, corner: &Corner) {
        let index = corner.index();
        let prev = self.vertex_ring.prev(index);
        let next = self.vertex_ring.next(index);
        self.vertex_ring.remove(index);
        self.vertex_index.remove(index);
        self.area_delta += corner.area();

        self.add_corner(prev);
        self.add_corner(next);
    }

    #[allow(clippy::too_many_arguments)]
    fn is_removable_in_arena(
        &self,
        corner: &Corner,
        self_id: usize,
        left: &[RingHull],
        right: &[RingHull],
        hull_index: &RingHullIndex,
        vertex_buf: &mut Vec<usize>,
        hull_buf: &mut Vec<usize>,
    ) -> bool {
        let corner_env = corner.envelope(&self.vertex_ring);
        if self.has_intersecting_vertex(corner, &corner_env, self, true, vertex_buf) {
            return false;
        }
        if hull_index.is_empty() {
            return true;
        }
        hull_buf.clear();
        hull_index.query_into(&corner_env, hull_buf);
        for &other_id in hull_buf.iter() {
            if other_id == self_id {
                continue;
            }
            let Some(other) = (if other_id < self_id {
                left.get(other_id)
            } else {
                right.get(other_id - self_id - 1)
            }) else {
                continue;
            };
            if self.has_intersecting_vertex(corner, &corner_env, other, false, vertex_buf) {
                return false;
            }
        }
        true
    }

    fn has_intersecting_vertex(
        &self,
        corner: &Corner,
        corner_env: &Envelope,
        hull: &RingHull,
        is_self: bool,
        result: &mut Vec<usize>,
    ) -> bool {
        result.clear();
        hull.query(corner_env, result);
        for &index in result.iter() {
            if is_self && corner.is_vertex(index) {
                continue;
            }
            let v = hull.vertex_ring.coordinate_xy(index);
            if corner.intersects(&v, &self.vertex_ring) {
                return true;
            }
        }
        false
    }

    #[inline]
    fn query(&self, corner_env: &Envelope, result: &mut Vec<usize>) {
        self.vertex_index.query(corner_env, result);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::algorithm::Area;

    fn make_ring(coords: &[(f64, f64)]) -> LinearRing {
        let pts: Vec<CoordinateXY> = coords
            .iter()
            .map(|&(x, y)| CoordinateXY::new(x, y))
            .collect();
        GeometryFactory::new()
            .create_linear_ring(CoordinateSequence::from_xy(&pts))
            .expect("valid ring")
    }

    #[test]
    fn outer_ring_hull_removes_concave_notch() {
        // Square with a concave notch on the top edge
        let ring = make_ring(&[
            (0.0, 0.0),
            (0.0, 10.0),
            (5.0, 6.0),
            (10.0, 10.0),
            (10.0, 0.0),
            (0.0, 0.0),
        ]);
        let mut hull = RingHull::new(&ring, true);
        hull.set_min_vertex_num(0);
        let result = hull.get_hull().expect("hull ring");
        assert_eq!(result.num_points(), 5);
        assert!((Area::of_ring(result.coordinates_ro()) - 100.0).abs() < 1e-12);

        let poly = hull.to_geometry().expect("to_geometry");
        assert!((poly.area() - 100.0).abs() < 1e-12);
    }

    #[test]
    fn inner_ring_hull_shrinks_square_to_triangle() {
        let ring = make_ring(&[
            (0.0, 0.0),
            (0.0, 10.0),
            (10.0, 10.0),
            (10.0, 0.0),
            (0.0, 0.0),
        ]);
        let mut hull = RingHull::new(&ring, false);
        hull.set_min_vertex_num(0);
        let result = hull.get_hull().expect("inner hull ring");
        assert_eq!(result.num_points(), 4);
        assert!((Area::of_ring(result.coordinates_ro()) - 50.0).abs() < 1e-12);
    }

    #[test]
    fn ring_hull_index_blocks_overlapping_removal() {
        // Outer L-shape ring and a separate small square nestled inside the L-cavity
        let l_ring = make_ring(&[
            (0.0, 0.0),
            (0.0, 10.0),
            (4.0, 10.0),
            (4.0, 4.0),
            (10.0, 4.0),
            (10.0, 0.0),
            (0.0, 0.0),
        ]);
        let inner_box = make_ring(&[(6.0, 6.0), (6.0, 8.0), (8.0, 8.0), (8.0, 6.0), (6.0, 6.0)]);

        let mut h0 = RingHull::new(&l_ring, true);
        h0.set_min_vertex_num(0);
        let mut h1 = RingHull::new(&inner_box, true);
        h1.set_min_vertex_num(0);

        let mut index = RingHullIndex::new();
        index.add_hull(0, &h0);
        index.add_hull(1, &h1);
        let mut arena = vec![h0, h1];

        let r0 = RingHull::get_hull_in_arena(&mut arena, 0, &index).expect("hull 0");
        // Concave vertex (4, 4) cannot be removed because triangle (4,10)-(4,4)-(10,4) contains (6,6)
        assert_eq!(r0.num_points(), 7);
        assert!((Area::of_ring(r0.coordinates_ro()) - 64.0).abs() < 1e-12);

        let mut pts = Vec::new();
        arena[1].query_hull(&Envelope::from_xy(5.0, 9.0, 5.0, 9.0), &mut pts);
        assert_eq!(pts.len(), 4);
    }

    #[test]
    fn ring_hull_area_delta_limit_does_not_overshoot() {
        // Square with two notches: small notch (area 2) and large notch (area 20)
        let ring = make_ring(&[
            (0.0, 0.0),
            (0.0, 10.0),
            (4.0, 10.0),
            (5.0, 8.0), // notch area = 0.5 * 2 * 2 = 2
            (6.0, 10.0),
            (10.0, 10.0),
            (10.0, 0.0),
            (8.0, 0.0),
            (5.0, 5.0), // notch area = 0.5 * 6 * 5 = 15
            (2.0, 0.0),
            (0.0, 0.0),
        ]);
        let mut hull = RingHull::new(&ring, true);
        hull.set_max_area_delta(5.0);
        let result = hull.get_hull().expect("hull with area delta");
        // Small notch removed (+2 area), large notch (+15 area) exceeds 5.0 so kept
        let orig_area = Area::of_ring(ring.coordinates_ro());
        let new_area = Area::of_ring(result.coordinates_ro());
        assert!((new_area - (orig_area + 2.0)).abs() < 1e-12);
    }
}
