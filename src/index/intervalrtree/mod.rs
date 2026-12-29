//! Static 1-dimensional sorted packed interval R-tree matching GEOS 3.15.1
//! (`include/geos/index/intervalrtree/IntervalRTreeNode.h`,
//! `IntervalRTreeLeafNode.h/.cpp`, `IntervalRTreeBranchNode.h/.cpp`,
//! `SortedPackedIntervalRTree.h/.cpp`).

use std::cmp::Ordering;

use crate::core::{GeosError, GeosResult};

use crate::index::spatial_index::{FnItemVisitor, ItemVisitor};

#[inline]
fn cpp_min(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

#[inline]
fn cpp_max(a: f64, b: f64) -> f64 {
    if a < b {
        b
    } else {
        a
    }
}

/// Total ordering on `f64` matching IEEE-754 `<` / `>` for all finite/infinite
/// values (treating `-0.0 == +0.0`) while remaining panic-free on `NaN`.
#[inline]
fn cmp_f64_canonical(a: f64, b: f64) -> Ordering {
    let a = if a == 0.0 { 0.0 } else { a };
    let b = if b == 0.0 { 0.0 } else { b };
    a.total_cmp(&b)
}

/// Arena handle referencing either a leaf or a branch node inside a
/// [`SortedPackedIntervalRTree`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum IntervalRTreeNodeRef {
    /// Index into the tree's leaf node arena.
    Leaf(usize),
    /// Index into the tree's branch node arena.
    Branch(usize),
}

/// Leaf node of a [`SortedPackedIntervalRTree`] storing a 1D closed interval
/// `[min, max]` and its associated item (`geos::index::intervalrtree::IntervalRTreeLeafNode`).
#[derive(Debug, Clone, PartialEq)]
pub struct IntervalRTreeLeafNode<T> {
    min: f64,
    max: f64,
    item: T,
}

impl<T> IntervalRTreeLeafNode<T> {
    /// Creates a new leaf node covering `[min, max]` with payload `item`.
    #[inline]
    pub fn new(min: f64, max: f64, item: T) -> Self {
        Self { min, max, item }
    }

    /// Returns the lower bound of this node's interval (`IntervalRTreeNode::getMin`).
    #[inline]
    pub fn min(&self) -> f64 {
        self.min
    }

    /// Returns the upper bound of this node's interval (`IntervalRTreeNode::getMax`).
    #[inline]
    pub fn max(&self) -> f64 {
        self.max
    }

    /// Returns a reference to the stored item.
    #[inline]
    pub fn item(&self) -> &T {
        &self.item
    }

    /// Returns `true` if this node's closed interval intersects `[query_min, query_max]`
    /// (`IntervalRTreeNode::intersects`).
    #[inline]
    pub fn intersects(&self, query_min: f64, query_max: f64) -> bool {
        !(self.min > query_max || self.max < query_min)
    }

    /// Visits this leaf's item if its interval intersects `[query_min, query_max]`
    /// (`IntervalRTreeLeafNode::query`).
    #[inline]
    pub fn query(&self, query_min: f64, query_max: f64, visitor: &mut dyn ItemVisitor<T>) {
        if self.intersects(query_min, query_max) {
            visitor.visit_item(&self.item);
        }
    }
}

/// Internal binary branch node of a [`SortedPackedIntervalRTree`]
/// (`geos::index::intervalrtree::IntervalRTreeBranchNode`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IntervalRTreeBranchNode {
    min: f64,
    max: f64,
    node1: IntervalRTreeNodeRef,
    node2: IntervalRTreeNodeRef,
}

impl IntervalRTreeBranchNode {
    /// Creates a new branch node spanning the combined intervals of `node1` and `node2`.
    #[inline]
    pub fn new(
        min1: f64,
        max1: f64,
        node1: IntervalRTreeNodeRef,
        min2: f64,
        max2: f64,
        node2: IntervalRTreeNodeRef,
    ) -> Self {
        Self {
            min: cpp_min(min1, min2),
            max: cpp_max(max1, max2),
            node1,
            node2,
        }
    }

    /// Returns the lower bound of this node's interval (`IntervalRTreeNode::getMin`).
    #[inline]
    pub fn min(&self) -> f64 {
        self.min
    }

    /// Returns the upper bound of this node's interval (`IntervalRTreeNode::getMax`).
    #[inline]
    pub fn max(&self) -> f64 {
        self.max
    }

    /// Returns the arena handle of the first child node.
    #[inline]
    pub fn node1(&self) -> IntervalRTreeNodeRef {
        self.node1
    }

    /// Returns the arena handle of the second child node.
    #[inline]
    pub fn node2(&self) -> IntervalRTreeNodeRef {
        self.node2
    }

    /// Returns `true` if this node's closed interval intersects `[query_min, query_max]`
    /// (`IntervalRTreeNode::intersects`).
    #[inline]
    pub fn intersects(&self, query_min: f64, query_max: f64) -> bool {
        !(self.min > query_max || self.max < query_min)
    }
}

/// A static spatial index on a set of 1-dimensional intervals, using an R-Tree
/// packed based on the order of the interval midpoints
/// (`geos::index::intervalrtree::SortedPackedIntervalRTree`).
///
/// Supports closed-interval range searching (including single-point queries
/// where `min == max`). Once the tree has been built (on the first non-empty
/// query or via [`Self::build`]), further insertions return
/// [`GeosError::UnsupportedOperation`].
#[derive(Debug, Clone)]
pub struct SortedPackedIntervalRTree<T> {
    leaves: Vec<IntervalRTreeLeafNode<T>>,
    branches: Vec<IntervalRTreeBranchNode>,
    /// `None` indicates either the tree has not yet been built or nothing has
    /// been inserted (in both cases the tree remains open for insertions).
    root: Option<IntervalRTreeNodeRef>,
    level: usize,
}

impl<T> Default for SortedPackedIntervalRTree<T> {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl<T> SortedPackedIntervalRTree<T> {
    /// Creates an empty [`SortedPackedIntervalRTree`].
    #[inline]
    pub fn new() -> Self {
        Self {
            leaves: Vec::new(),
            branches: Vec::new(),
            root: None,
            level: 0,
        }
    }

    /// Creates an empty [`SortedPackedIntervalRTree`] with pre-allocated leaf
    /// storage for `initial_capacity` items.
    #[inline]
    pub fn with_capacity(initial_capacity: usize) -> Self {
        Self {
            leaves: Vec::with_capacity(initial_capacity),
            branches: Vec::new(),
            root: None,
            level: 0,
        }
    }

    /// Returns the number of inserted items.
    #[inline]
    pub fn len(&self) -> usize {
        self.leaves.len()
    }

    /// Returns `true` if no items have been inserted.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.leaves.is_empty()
    }

    /// Returns `true` if the packed tree has been built.
    #[inline]
    pub fn is_built(&self) -> bool {
        self.root.is_some()
    }

    /// Returns the number of levels constructed during tree building.
    #[inline]
    pub fn level(&self) -> usize {
        self.level
    }

    /// Returns the root node handle if the tree has been built.
    #[inline]
    pub fn root(&self) -> Option<IntervalRTreeNodeRef> {
        self.root
    }

    /// Returns a slice of all leaf nodes.
    #[inline]
    pub fn leaves(&self) -> &[IntervalRTreeLeafNode<T>] {
        &self.leaves
    }

    /// Returns a slice of all branch nodes.
    #[inline]
    pub fn branches(&self) -> &[IntervalRTreeBranchNode] {
        &self.branches
    }

    /// Adds an item associated with the closed interval `[min, max]` to the index
    /// (`SortedPackedIntervalRTree::insert`).
    ///
    /// Returns [`GeosError::UnsupportedOperation`] if the index has already been
    /// built (queried with at least one item present).
    pub fn insert(&mut self, min: f64, max: f64, item: T) -> GeosResult<()> {
        if self.root.is_some() {
            return Err(GeosError::unsupported_operation(
                "Index cannot be added to once it has been queried",
            ));
        }
        self.leaves.push(IntervalRTreeLeafNode::new(min, max, item));
        Ok(())
    }

    /// Explicitly builds the packed tree if non-empty and not yet built.
    ///
    /// If the tree is empty, it remains open for future insertions, matching
    /// C++ GEOS `SortedPackedIntervalRTree::init()`.
    pub fn build(&mut self) {
        self.init();
    }

    /// Searches for all items whose intervals intersect the closed interval
    /// `[min, max]` and passes each to `visitor`
    /// (`SortedPackedIntervalRTree::query`).
    pub fn query(&mut self, min: f64, max: f64, visitor: &mut dyn ItemVisitor<T>) {
        self.init();
        if let Some(root) = self.root {
            self.query_node(root, min, max, visitor);
        }
    }

    /// Convenience closure wrapper around [`Self::query`].
    pub fn query_with<F: FnMut(&T)>(&mut self, min: f64, max: f64, f: F) {
        let mut visitor = FnItemVisitor::new(f);
        self.query(min, max, &mut visitor);
    }

    /// Convenience wrapper around [`Self::query`] returning matching item
    /// references in a newly allocated [`Vec`].
    pub fn query_to_vec(&mut self, min: f64, max: f64) -> Vec<&T> {
        self.init();
        let mut matches = Vec::new();
        if let Some(root) = self.root {
            self.query_node_collect(root, min, max, &mut matches);
        }
        matches
    }

    /// Queries an already-built (or empty) tree through a shared `&self`
    /// reference for concurrent read-only access.
    ///
    /// Returns [`GeosError::IllegalState`] if the tree contains items but
    /// [`Self::build`] has not yet been called.
    pub fn query_built(
        &self,
        min: f64,
        max: f64,
        visitor: &mut dyn ItemVisitor<T>,
    ) -> GeosResult<()> {
        if self.leaves.is_empty() {
            return Ok(());
        }
        let Some(root) = self.root else {
            return Err(GeosError::illegal_state(
                "SortedPackedIntervalRTree must be built before calling query_built",
            ));
        };
        self.query_node(root, min, max, visitor);
        Ok(())
    }

    fn init(&mut self) {
        if self.root.is_some() {
            return;
        }
        // If leaves is empty, nothing has been inserted; keep the tree open.
        if self.leaves.is_empty() {
            return;
        }
        self.root = Some(self.build_tree());
    }

    fn build_tree(&mut self) -> IntervalRTreeNodeRef {
        self.branches.clear();
        self.branches.reserve(self.leaves.len() - 1);

        // Sort leaf nodes by descending midpoint (mid1 > mid2), matching GEOS.
        self.leaves.sort_by(|n1, n2| {
            let mid1 = n1.min + n1.max;
            let mid2 = n2.min + n2.max;
            cmp_f64_canonical(mid2, mid1)
        });

        // Group nodes into pairs and build the tree bottom-up.
        let mut src: Vec<IntervalRTreeNodeRef> = (0..self.leaves.len())
            .map(IntervalRTreeNodeRef::Leaf)
            .collect();
        let mut dest: Vec<IntervalRTreeNodeRef> = Vec::with_capacity(src.len().div_ceil(2));

        loop {
            self.build_level(&src, &mut dest);
            if dest.len() == 1 {
                return dest[0];
            }
            std::mem::swap(&mut src, &mut dest);
        }
    }

    fn build_level(&mut self, src: &[IntervalRTreeNodeRef], dest: &mut Vec<IntervalRTreeNodeRef>) {
        self.level += 1;
        dest.clear();

        let ni = src.len();
        let mut i = 0;
        while i < ni {
            let n1 = src[i];
            if i + 1 < ni {
                let n2 = src[i + 1];
                let (min1, max1) = self.node_bounds(n1);
                let (min2, max2) = self.node_bounds(n2);
                let branch_idx = self.branches.len();
                self.branches
                    .push(IntervalRTreeBranchNode::new(min1, max1, n1, min2, max2, n2));
                dest.push(IntervalRTreeNodeRef::Branch(branch_idx));
            } else {
                dest.push(n1);
            }
            i += 2;
        }
    }

    #[inline]
    fn node_bounds(&self, node: IntervalRTreeNodeRef) -> (f64, f64) {
        match node {
            IntervalRTreeNodeRef::Leaf(idx) => {
                let leaf = &self.leaves[idx];
                (leaf.min, leaf.max)
            }
            IntervalRTreeNodeRef::Branch(idx) => {
                let branch = &self.branches[idx];
                (branch.min, branch.max)
            }
        }
    }

    fn query_node(
        &self,
        node: IntervalRTreeNodeRef,
        query_min: f64,
        query_max: f64,
        visitor: &mut dyn ItemVisitor<T>,
    ) {
        match node {
            IntervalRTreeNodeRef::Leaf(idx) => {
                self.leaves[idx].query(query_min, query_max, visitor);
            }
            IntervalRTreeNodeRef::Branch(idx) => {
                let branch = self.branches[idx];
                if !branch.intersects(query_min, query_max) {
                    return;
                }
                self.query_node(branch.node1, query_min, query_max, visitor);
                self.query_node(branch.node2, query_min, query_max, visitor);
            }
        }
    }

    fn query_node_collect<'a>(
        &'a self,
        node: IntervalRTreeNodeRef,
        query_min: f64,
        query_max: f64,
        matches: &mut Vec<&'a T>,
    ) {
        match node {
            IntervalRTreeNodeRef::Leaf(idx) => {
                let leaf = &self.leaves[idx];
                if leaf.intersects(query_min, query_max) {
                    matches.push(&leaf.item);
                }
            }
            IntervalRTreeNodeRef::Branch(idx) => {
                let branch = self.branches[idx];
                if !branch.intersects(query_min, query_max) {
                    return;
                }
                self.query_node_collect(branch.node1, query_min, query_max, matches);
                self.query_node_collect(branch.node2, query_min, query_max, matches);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;

    #[test]
    fn empty_tree_stays_open_after_query() {
        let mut tree: SortedPackedIntervalRTree<usize> = SortedPackedIntervalRTree::new();
        assert!(tree.is_empty());
        assert!(!tree.is_built());

        assert!(tree.query_to_vec(0.0, 10.0).is_empty());
        // Empty query keeps tree open for subsequent insertions
        assert!(!tree.is_built());
        tree.insert(2.0, 5.0, 99).unwrap();
        assert_eq!(tree.len(), 1);
        assert_eq!(tree.query_to_vec(3.0, 4.0), vec![&99]);
        assert!(tree.is_built());

        // Inserting after non-empty query fails with UnsupportedOperation
        let err = tree.insert(6.0, 7.0, 100).unwrap_err();
        assert!(matches!(err, GeosError::UnsupportedOperation(_)));
    }

    #[test]
    fn single_item_and_boundary_touching() {
        let mut tree = SortedPackedIntervalRTree::with_capacity(1);
        tree.insert(10.0, 20.0, "seg").unwrap();

        assert_eq!(tree.query_to_vec(10.0, 10.0), vec![&"seg"]);
        assert_eq!(tree.query_to_vec(20.0, 20.0), vec![&"seg"]);
        assert_eq!(tree.query_to_vec(5.0, 10.0), vec![&"seg"]);
        assert_eq!(tree.query_to_vec(20.0, 25.0), vec![&"seg"]);
        assert!(tree.query_to_vec(5.0, 9.999).is_empty());
        assert!(tree.query_to_vec(20.001, 25.0).is_empty());
        assert_eq!(tree.root(), Some(IntervalRTreeNodeRef::Leaf(0)));
        assert!(tree.branches().is_empty());
        assert_eq!(tree.level(), 1);
    }

    #[test]
    fn query_built_requires_build_when_non_empty() {
        let mut tree = SortedPackedIntervalRTree::new();
        // Empty tree succeeds on query_built
        let mut visited = Vec::new();
        tree.query_built(
            0.0,
            10.0,
            &mut FnItemVisitor::new(|v: &usize| visited.push(*v)),
        )
        .unwrap();
        assert!(visited.is_empty());

        tree.insert(1.0, 5.0, 7).unwrap();
        let err = tree
            .query_built(
                0.0,
                10.0,
                &mut FnItemVisitor::new(|v: &usize| visited.push(*v)),
            )
            .unwrap_err();
        assert!(matches!(err, GeosError::IllegalState(_)));

        tree.build();
        tree.query_built(
            0.0,
            10.0,
            &mut FnItemVisitor::new(|v: &usize| visited.push(*v)),
        )
        .unwrap();
        assert_eq!(visited, vec![7]);
    }

    #[test]
    fn exhaustive_consistency_across_sizes_and_queries() {
        // Test odd, even, power-of-two, and large tree sizes
        for n in [1usize, 2, 3, 4, 5, 7, 8, 15, 16, 17, 63, 64, 129, 500] {
            let mut intervals = Vec::with_capacity(n);
            let mut tree = SortedPackedIntervalRTree::with_capacity(n);

            // Deterministic pseudo-random intervals (including point intervals and negative bounds)
            let mut seed: u64 = 0x9e37_79b9_7f4a_7c15 ^ (n as u64);
            let mut next_f64 = || -> f64 {
                seed = seed
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                let u = ((seed >> 33) as f64) / ((1u64 << 31) as f64);
                (u - 0.5) * 200.0
            };

            for i in 0..n {
                let a = next_f64();
                let b = if i % 10 == 0 { a } else { next_f64() };
                let (lo, hi) = if a < b { (a, b) } else { (b, a) };
                intervals.push((lo, hi, i));
                tree.insert(lo, hi, i).unwrap();
            }

            let queries = [
                (-1000.0, 1000.0),
                (-100.0, -90.0),
                (-10.0, 10.0),
                (0.0, 0.0),
                (50.0, 55.0),
                (200.0, 300.0),
                (intervals[0].0, intervals[0].0),
                (intervals[n - 1].1, intervals[n - 1].1),
            ];

            for &(qmin, qmax) in &queries {
                let mut got = BTreeSet::new();
                tree.query_with(qmin, qmax, |&id| {
                    got.insert(id);
                });

                let expected: BTreeSet<usize> = intervals
                    .iter()
                    .filter(|&&(lo, hi, _)| !(lo > qmax || hi < qmin))
                    .map(|&(_, _, id)| id)
                    .collect();

                assert_eq!(got, expected, "mismatch for n={n}, query=[{qmin}, {qmax}]");
            }

            assert_eq!(tree.branches().len(), n - 1);
        }
    }

    #[test]
    fn special_float_values_do_not_panic() {
        let mut tree = SortedPackedIntervalRTree::new();
        tree.insert(-0.0, 0.0, 0).unwrap();
        tree.insert(f64::NEG_INFINITY, 1.0, 1).unwrap();
        tree.insert(5.0, f64::INFINITY, 2).unwrap();
        tree.insert(f64::NAN, f64::NAN, 3).unwrap();

        let mut hits = Vec::new();
        tree.query_with(0.0, 0.0, |&id| hits.push(id));
        assert!(hits.contains(&0));
        assert!(hits.contains(&1));
        assert!(!hits.contains(&2));
    }
}
