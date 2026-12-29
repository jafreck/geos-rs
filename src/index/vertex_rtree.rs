//! Semi-static packed R-tree over a spatially-coherent sequence of vertices
//! matching GEOS 3.15.1 (`include/geos/index/VertexSequencePackedRtree.h`,
//! `src/index/VertexSequencePackedRtree.cpp`).

use crate::core::{Coord, CoordinateSequence, CoordinateXY, Envelope, GeosError, GeosResult};

/// A semi-static spatial index for points occurring in a spatially-coherent
/// sequence (`geos::index::VertexSequencePackedRtree`).
///
/// In particular, this is suitable for indexing the vertices of a `LineString`
/// or `Polygon` ring (used by `RingHull` and `PolygonEarClipper`).
///
/// The index is constructed in a batch fashion over a given sequence of
/// coordinates. Individual coordinates can be logically removed via
/// [`Self::remove`].
///
/// Note that this index queries only the individual points of the input
/// coordinate sequence, **not** any line segments lying between them.
#[derive(Debug, Clone)]
pub struct VertexSequencePackedRtree {
    items: Vec<CoordinateXY>,
    removed_items: Vec<bool>,
    level_offset: Vec<usize>,
    node_capacity: usize,
    bounds: Vec<Envelope>,
}

impl VertexSequencePackedRtree {
    /// Default number of items/nodes in a parent node.
    /// Determined empirically in GEOS; performance is not very sensitive to this.
    pub const NODE_CAPACITY: usize = 16;

    /// Creates a new tree over the given [`CoordinateSequence`].
    ///
    /// The sequence should be spatially coherent to provide good query
    /// performance.
    pub fn new(pts: &CoordinateSequence) -> Self {
        let mut items = Vec::with_capacity(pts.len());
        for i in 0..pts.len() {
            items.push(pts.get_xy(i));
        }
        Self::from_xy_vec(items, Self::NODE_CAPACITY)
    }

    /// Creates a new tree over a slice of coordinates of any [`Coord`] type.
    pub fn from_coords<C: Coord>(pts: &[C]) -> Self {
        let items: Vec<CoordinateXY> = pts.iter().map(Coord::to_xy).collect();
        Self::from_xy_vec(items, Self::NODE_CAPACITY)
    }

    /// Creates a new tree over the given [`CoordinateSequence`] using a custom
    /// node capacity (must be at least 2).
    pub fn with_node_capacity(pts: &CoordinateSequence, node_capacity: usize) -> GeosResult<Self> {
        if node_capacity < 2 {
            return Err(GeosError::illegal_argument(
                "VertexSequencePackedRtree node_capacity must be at least 2",
            ));
        }
        let mut items = Vec::with_capacity(pts.len());
        for i in 0..pts.len() {
            items.push(pts.get_xy(i));
        }
        Ok(Self::from_xy_vec(items, node_capacity))
    }

    fn from_xy_vec(items: Vec<CoordinateXY>, node_capacity: usize) -> Self {
        let removed_items = vec![false; items.len()];
        let mut tree = Self {
            items,
            removed_items,
            level_offset: Vec::new(),
            node_capacity,
            bounds: Vec::new(),
        };
        tree.build();
        tree
    }

    /// Returns the number of vertices originally indexed (including removed ones).
    #[inline]
    pub fn len(&self) -> usize {
        self.items.len()
    }

    /// Returns `true` if no vertices were indexed.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.items.is_empty()
    }

    /// Returns the configured node capacity.
    #[inline]
    pub fn node_capacity(&self) -> usize {
        self.node_capacity
    }

    /// Returns `true` if the vertex at `index` has been removed (or is out of range).
    #[inline]
    pub fn is_removed(&self, index: usize) -> bool {
        self.removed_items.get(index).copied().unwrap_or(true)
    }

    /// Returns a slice of all node bounding envelopes across all levels.
    #[inline]
    pub fn bounds(&self) -> &[Envelope] {
        &self.bounds
    }

    /// Returns a cloned vector of all node bounding envelopes
    /// (`VertexSequencePackedRtree::getBounds`).
    pub fn get_bounds(&self) -> Vec<Envelope> {
        self.bounds.clone()
    }

    // -- Index Build ----------------------------------------------------------

    fn build(&mut self) {
        self.level_offset = self.compute_level_offsets();
        self.bounds = self.create_bounds();
    }

    /// Computes the level offsets (the start position in `bounds` of each level).
    ///
    /// Includes a sentinel `offsets[0] = 0`. The top level is always of size 1
    /// (or 0 when empty) and the final offset gives the index of the root bound.
    fn compute_level_offsets(&self) -> Vec<usize> {
        let mut offsets = Vec::new();
        offsets.push(0);
        let mut sz_level = self.items.len();
        let mut curr_offset = 0;
        loop {
            sz_level = self.level_node_count(sz_level);
            curr_offset += sz_level;
            offsets.push(curr_offset);
            if sz_level <= 1 {
                break;
            }
        }
        offsets
    }

    #[inline]
    fn ceil_divisor(num: usize, denom: usize) -> usize {
        let div = num / denom;
        if div * denom >= num {
            div
        } else {
            div + 1
        }
    }

    #[inline]
    fn level_node_count(&self, num_nodes: usize) -> usize {
        Self::ceil_divisor(num_nodes, self.node_capacity)
    }

    fn create_bounds(&self) -> Vec<Envelope> {
        let bnds_size = self.level_offset[self.level_offset.len() - 1] + 1;
        let mut bnds = vec![Envelope::NULL; bnds_size];
        self.fill_item_bounds(&mut bnds);

        for lvl in 1..self.level_offset.len() {
            self.fill_level_bounds(lvl, &mut bnds);
        }
        bnds
    }

    fn fill_item_bounds(&self, bnds: &mut [Envelope]) {
        let mut node_start = 0;
        let mut bnd_index = 0;
        loop {
            let node_end = Self::clamp_max(node_start + self.node_capacity, self.items.len());
            bnds[bnd_index] = Self::compute_item_envelope(&self.items, node_start, node_end);
            bnd_index += 1;
            node_start = node_end;
            if node_start >= self.items.len() {
                break;
            }
        }
    }

    fn fill_level_bounds(&self, lvl: usize, bnds: &mut [Envelope]) {
        let level_start = self.level_offset[lvl - 1];
        let level_end = self.level_offset[lvl];
        let mut node_start = level_start;
        let mut level_bnd_index = self.level_offset[lvl];
        loop {
            let node_end = Self::clamp_max(node_start + self.node_capacity, level_end);
            bnds[level_bnd_index] = Self::compute_node_envelope(bnds, node_start, node_end);
            level_bnd_index += 1;
            node_start = node_end;
            if node_start >= level_end {
                break;
            }
        }
    }

    fn compute_node_envelope(bnds: &[Envelope], start: usize, end: usize) -> Envelope {
        let mut env = Envelope::new();
        for bnd in &bnds[start..end] {
            env.expand_to_include_envelope(bnd);
        }
        env
    }

    fn compute_item_envelope(items: &[CoordinateXY], start: usize, end: usize) -> Envelope {
        let mut env = Envelope::new();
        for item in &items[start..end] {
            env.expand_to_include_coord(item);
        }
        env
    }

    // -- Index Query ----------------------------------------------------------

    /// Queries the index to find all non-removed vertices whose coordinates lie
    /// in or on `query_env`, appending their input indices to `result`.
    pub fn query(&self, query_env: &Envelope, result: &mut Vec<usize>) {
        let level = self.level_offset.len() - 1;
        self.query_node(query_env, level, 0, result);
    }

    /// Convenience wrapper around [`Self::query`] returning a newly allocated
    /// vector of matching vertex indices.
    pub fn query_to_vec(&self, query_env: &Envelope) -> Vec<usize> {
        let mut result = Vec::new();
        self.query(query_env, &mut result);
        result
    }

    fn query_node(
        &self,
        query_env: &Envelope,
        level: usize,
        node_index: usize,
        result: &mut Vec<usize>,
    ) {
        let bounds_index = self.level_offset[level] + node_index;
        let node_env = self.bounds[bounds_index];

        // Node is empty
        if node_env.is_null() {
            return;
        }
        if !query_env.intersects(&node_env) {
            return;
        }

        let child_node_index = node_index * self.node_capacity;
        if level == 0 {
            self.query_item_range(query_env, child_node_index, result);
        } else {
            self.query_node_range(query_env, level - 1, child_node_index, result);
        }
    }

    fn query_node_range(
        &self,
        query_env: &Envelope,
        level: usize,
        node_start_index: usize,
        result: &mut Vec<usize>,
    ) {
        let level_max = self.level_size(level);
        for i in 0..self.node_capacity {
            let index = node_start_index + i;
            if index >= level_max {
                return;
            }
            self.query_node(query_env, level, index, result);
        }
    }

    #[inline]
    fn level_size(&self, level: usize) -> usize {
        self.level_offset[level + 1] - self.level_offset[level]
    }

    fn query_item_range(&self, query_env: &Envelope, item_index: usize, result: &mut Vec<usize>) {
        for i in 0..self.node_capacity {
            let index = item_index + i;
            if index >= self.items.len() {
                return;
            }
            let p = &self.items[index];
            let removed = self.removed_items[index];
            if !removed && query_env.contains_coord(p) {
                result.push(index);
            }
        }
    }

    // -- Index Modify ---------------------------------------------------------

    /// Removes the input item at `index` from the spatial index.
    ///
    /// Out-of-bounds indices are ignored safely.
    pub fn remove(&mut self, index: usize) {
        if index >= self.items.len() {
            return;
        }
        self.removed_items[index] = true;

        // Prune the item parent node if all its items are removed
        let node_index = index / self.node_capacity;
        if !self.is_items_node_empty(node_index) {
            return;
        }

        self.bounds[node_index].set_to_null();

        if self.level_offset.len() <= 2 {
            return;
        }

        // Prune the node parent if all children are removed
        let node_level_index = node_index / self.node_capacity;
        if !self.is_node_empty(1, node_level_index) {
            return;
        }

        let node_index1 = self.level_offset[1] + node_level_index;
        self.bounds[node_index1].set_to_null();
    }

    fn is_node_empty(&self, level: usize, index: usize) -> bool {
        let start = index * self.node_capacity;
        let end = Self::clamp_max(start + self.node_capacity, self.level_offset[level]);
        for bnd in &self.bounds[start..end] {
            if !bnd.is_null() {
                return false;
            }
        }
        true
    }

    fn is_items_node_empty(&self, node_index: usize) -> bool {
        let start = node_index * self.node_capacity;
        let end = Self::clamp_max(start + self.node_capacity, self.items.len());
        for &removed in &self.removed_items[start..end] {
            if !removed {
                return false;
            }
        }
        true
    }

    #[inline]
    fn clamp_max(x: usize, max: usize) -> usize {
        if x > max {
            max
        } else {
            x
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::Coordinate;

    fn make_seq(coords: &[(f64, f64)]) -> CoordinateSequence {
        let xy: Vec<CoordinateXY> = coords
            .iter()
            .map(|&(x, y)| CoordinateXY::new(x, y))
            .collect();
        CoordinateSequence::from_xy(&xy)
    }

    fn brute_force_query(seq: &CoordinateSequence, removed: &[bool], env: &Envelope) -> Vec<usize> {
        let mut out = Vec::new();
        for (i, &is_removed) in removed.iter().enumerate().take(seq.len()) {
            if !is_removed && env.contains_coord(&seq.get_xy(i)) {
                out.push(i);
            }
        }
        out
    }

    #[test]
    fn empty_sequence() {
        let seq = CoordinateSequence::xy(0);
        let mut tree = VertexSequencePackedRtree::new(&seq);
        assert!(tree.is_empty());
        assert_eq!(tree.len(), 0);
        assert_eq!(tree.get_bounds().len(), 1);
        assert!(tree.bounds()[0].is_null());
        assert!(tree
            .query_to_vec(&Envelope::from_xy(-10.0, 10.0, -10.0, 10.0))
            .is_empty());

        // Removing out-of-bounds index is a safe no-op
        tree.remove(0);
        assert!(tree.is_removed(0));
    }

    #[test]
    fn single_point_and_removal() {
        let seq = make_seq(&[(3.0, 4.0)]);
        let mut tree = VertexSequencePackedRtree::new(&seq);
        assert_eq!(tree.len(), 1);
        assert!(!tree.is_empty());
        assert_eq!(
            tree.node_capacity(),
            VertexSequencePackedRtree::NODE_CAPACITY
        );

        // Exact point envelope matches
        assert_eq!(
            tree.query_to_vec(&Envelope::from_xy(3.0, 3.0, 4.0, 4.0)),
            vec![0]
        );
        // Null query returns empty
        assert!(tree.query_to_vec(&Envelope::NULL).is_empty());
        // Disjoint query returns empty
        assert!(tree
            .query_to_vec(&Envelope::from_xy(0.0, 2.0, 0.0, 2.0))
            .is_empty());

        tree.remove(0);
        assert!(tree.is_removed(0));
        assert!(tree.bounds()[0].is_null());
        assert!(tree
            .query_to_vec(&Envelope::from_xy(0.0, 10.0, 0.0, 10.0))
            .is_empty());
    }

    #[test]
    fn query_appends_to_existing_result_vec() {
        let seq = make_seq(&[(0.0, 0.0), (5.0, 5.0), (10.0, 10.0)]);
        let tree = VertexSequencePackedRtree::new(&seq);
        let mut result = vec![99];
        tree.query(&Envelope::from_xy(4.0, 10.0, 4.0, 10.0), &mut result);
        assert_eq!(result, vec![99, 1, 2]);
    }

    #[test]
    fn level_boundary_sizes_and_multi_level_pruning() {
        // Test critical sizes around NODE_CAPACITY (16) and NODE_CAPACITY^2 (256)
        for n in [15, 16, 17, 32, 33, 255, 256, 257, 600] {
            let coords: Vec<(f64, f64)> = (0..n)
                .map(|i| {
                    let angle = (i as f64) * 2.0 * std::f64::consts::PI / (n as f64);
                    (100.0 * angle.cos(), 100.0 * angle.sin())
                })
                .collect();
            let seq = make_seq(&coords);
            let mut tree = VertexSequencePackedRtree::new(&seq);
            let mut removed = vec![false; n];

            let queries = [
                Envelope::from_xy(-100.0, 100.0, -100.0, 100.0),
                Envelope::from_xy(0.0, 100.0, 0.0, 100.0),
                Envelope::from_xy(-50.0, 50.0, -100.0, 0.0),
                Envelope::from_xy(200.0, 300.0, 200.0, 300.0),
                Envelope::from_xy(99.0, 101.0, -1.0, 1.0),
            ];

            for q in &queries {
                assert_eq!(
                    tree.query_to_vec(q),
                    brute_force_query(&seq, &removed, q),
                    "mismatch before removal for n={n}"
                );
            }

            // Remove all items in the first level-1 subtree (first min(n, 256) items)
            // to exercise both item-node pruning and level-1 node pruning.
            let prune_count = n.min(256);
            for (i, flag) in removed.iter_mut().enumerate().take(prune_count) {
                tree.remove(i);
                *flag = true;
            }

            // First item node must be pruned to null
            assert!(tree.bounds()[0].is_null());
            // When n >= 257 (3+ levels), the first level-1 node must also be pruned to null
            if n >= 257 {
                let level1_offset = tree.level_offset[1];
                assert!(tree.bounds()[level1_offset].is_null());
            }

            for q in &queries {
                assert_eq!(
                    tree.query_to_vec(q),
                    brute_force_query(&seq, &removed, q),
                    "mismatch after removal for n={n}"
                );
            }
        }
    }

    #[test]
    fn custom_node_capacity_and_from_coords() {
        let seq = make_seq(&[(0.0, 0.0), (1.0, 1.0), (2.0, 2.0), (3.0, 3.0), (4.0, 4.0)]);
        assert!(VertexSequencePackedRtree::with_node_capacity(&seq, 0).is_err());
        assert!(VertexSequencePackedRtree::with_node_capacity(&seq, 1).is_err());

        // capacity=2 with 5 items -> levels: 3 nodes (lvl 0), 2 nodes (lvl 1), 1 node (lvl 2), 1 root (lvl 3)
        let mut tree = VertexSequencePackedRtree::with_node_capacity(&seq, 2).unwrap();
        assert_eq!(tree.node_capacity(), 2);
        assert_eq!(
            tree.query_to_vec(&Envelope::from_xy(0.5, 3.5, 0.5, 3.5)),
            vec![1, 2, 3]
        );

        // Removing indices 0, 1 prunes level-0 node 0; removing 2, 3 prunes level-0 node 1 and level-1 node 0
        tree.remove(0);
        assert!(!tree.bounds()[0].is_null());
        tree.remove(1);
        assert!(tree.bounds()[0].is_null());
        tree.remove(2);
        tree.remove(3);
        assert!(tree.bounds()[1].is_null());
        assert!(tree.bounds()[tree.level_offset[1]].is_null());
        assert_eq!(
            tree.query_to_vec(&Envelope::from_xy(-10.0, 10.0, -10.0, 10.0)),
            vec![4]
        );

        // from_coords with 3D Coordinate slice
        let pts3d = [
            Coordinate::new_xyz(0.0, 0.0, 10.0),
            Coordinate::new_xyz(2.0, 3.0, 20.0),
        ];
        let tree3d = VertexSequencePackedRtree::from_coords(&pts3d);
        assert_eq!(
            tree3d.query_to_vec(&Envelope::from_xy(1.0, 3.0, 2.0, 4.0)),
            vec![1]
        );
    }

    #[test]
    fn large_4_level_tree_consistency() {
        // 16^3 + 1 = 4097 points creates a 4-level tree
        let n = 4097;
        let coords: Vec<(f64, f64)> = (0..n).map(|i| ((i % 64) as f64, (i / 64) as f64)).collect();
        let seq = make_seq(&coords);
        let mut tree = VertexSequencePackedRtree::new(&seq);
        let mut removed = vec![false; n];

        // Remove every 3rd point
        for (i, flag) in removed.iter_mut().enumerate().step_by(3) {
            tree.remove(i);
            *flag = true;
        }

        let q = Envelope::from_xy(10.0, 25.0, 15.0, 35.0);
        assert_eq!(tree.query_to_vec(&q), brute_force_query(&seq, &removed, &q));
    }
}
