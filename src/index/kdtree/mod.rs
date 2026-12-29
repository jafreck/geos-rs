//! Safe arena-indexed 2D KD-Tree matching GEOS 3.15.1
//! (`include/geos/index/kdtree/{KdNode.h,KdNodeVisitor.h,KdTree.h}`,
//! `src/index/kdtree/{KdNode.cpp,KdTree.cpp}`).

use std::cmp::Ordering;

use crate::core::{Coord, Coordinate, Envelope};

/// Arena handle identifying a [`KdNode`] within a [`KdTree`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct KdNodeId(usize);

impl KdNodeId {
    /// Returns the underlying arena slot index.
    #[inline]
    pub const fn index(self) -> usize {
        self.0
    }
}

/// A node of a [`KdTree`], representing one or more points at the same location
/// (`geos::index::kdtree::KdNode`).
#[derive(Debug, Clone)]
pub struct KdNode<T = ()> {
    p: Coordinate,
    data: T,
    left: Option<KdNodeId>,
    right: Option<KdNodeId>,
    count: usize,
}

impl<T> KdNode<T> {
    /// Creates a new [`KdNode`] from 2D coordinates `(x, y)` and associated `data`.
    #[inline]
    pub const fn new(x: f64, y: f64, data: T) -> Self {
        Self {
            p: Coordinate::new(x, y),
            data,
            left: None,
            right: None,
            count: 1,
        }
    }

    /// Creates a new [`KdNode`] from a [`Coordinate`] and associated `data`.
    #[inline]
    pub const fn from_coord(p: Coordinate, data: T) -> Self {
        Self {
            p,
            data,
            left: None,
            right: None,
            count: 1,
        }
    }

    /// Returns the X ordinate of this node's coordinate.
    #[inline]
    pub const fn x(&self) -> f64 {
        self.p.x
    }

    /// Returns the Y ordinate of this node's coordinate.
    #[inline]
    pub const fn y(&self) -> f64 {
        self.p.y
    }

    /// Returns the coordinate represented by this node.
    #[inline]
    pub const fn coordinate(&self) -> &Coordinate {
        &self.p
    }

    /// Returns a shared reference to the payload data associated with this node.
    #[inline]
    pub const fn data(&self) -> &T {
        &self.data
    }

    /// Returns a mutable reference to the payload data associated with this node.
    #[inline]
    pub fn data_mut(&mut self) -> &mut T {
        &mut self.data
    }

    /// Returns the arena handle of the left child node, if any.
    #[inline]
    pub const fn left(&self) -> Option<KdNodeId> {
        self.left
    }

    /// Returns the arena handle of the right child node, if any.
    #[inline]
    pub const fn right(&self) -> Option<KdNodeId> {
        self.right
    }

    /// Increments the number of points snapped to this node.
    #[inline]
    pub fn increment(&mut self) {
        self.count += 1;
    }

    /// Returns the number of inserted points represented by this node.
    #[inline]
    pub const fn count(&self) -> usize {
        self.count
    }

    /// Returns `true` if more than one point was inserted at this node.
    #[inline]
    pub const fn is_repeated(&self) -> bool {
        self.count > 1
    }

    /// Sets the left child handle of this node.
    #[inline]
    pub fn set_left(&mut self, left: Option<KdNodeId>) {
        self.left = left;
    }

    /// Sets the right child handle of this node.
    #[inline]
    pub fn set_right(&mut self, right: Option<KdNodeId>) {
        self.right = right;
    }
}

/// Visitor invoked for each [`KdNode`] matched by a range query on a [`KdTree`]
/// (`geos::index::kdtree::KdNodeVisitor`).
pub trait KdNodeVisitor<T> {
    /// Visits a matched node.
    fn visit(&mut self, node: &KdNode<T>);
}

impl<T, V: KdNodeVisitor<T> + ?Sized> KdNodeVisitor<T> for &mut V {
    #[inline]
    fn visit(&mut self, node: &KdNode<T>) {
        (**self).visit(node);
    }
}

/// Closure adapter implementing [`KdNodeVisitor`].
#[derive(Debug, Clone)]
pub struct FnKdNodeVisitor<F>(pub F);

impl<F> FnKdNodeVisitor<F> {
    /// Creates a new [`FnKdNodeVisitor`] wrapping closure `f`.
    #[inline]
    pub const fn new(f: F) -> Self {
        Self(f)
    }
}

impl<T, F: FnMut(&KdNode<T>)> KdNodeVisitor<T> for FnKdNodeVisitor<F> {
    #[inline]
    fn visit(&mut self, node: &KdNode<T>) {
        (self.0)(node);
    }
}

/// Safe arena-indexed 2D KD-Tree (`geos::index::kdtree::KdTree`).
///
/// Provides fast range searching on 2D point data and supports detecting and
/// snapping points closer than a given distance tolerance. When a point is
/// snapped to an existing node, no new node is created and the existing node's
/// count is incremented. If multiple nodes lie within tolerance of an inserted
/// point, the closest node (and on equal distance, the lexicographically lowest
/// coordinate) is snapped to.
#[derive(Debug, Clone)]
pub struct KdTree<T = ()> {
    nodes: Vec<KdNode<T>>,
    root: Option<KdNodeId>,
    tolerance: f64,
}

impl<T> Default for KdTree<T> {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl<T> KdTree<T> {
    /// Creates an empty [`KdTree`] with zero snapping tolerance.
    #[inline]
    pub fn new() -> Self {
        Self::with_tolerance(0.0)
    }

    /// Creates an empty [`KdTree`] with the specified snapping `tolerance`.
    #[inline]
    pub fn with_tolerance(tolerance: f64) -> Self {
        Self {
            nodes: Vec::new(),
            root: None,
            tolerance,
        }
    }

    /// Returns `true` if the tree contains no nodes.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.root.is_none()
    }

    /// Returns the number of distinct nodes stored in the tree.
    #[inline]
    pub fn len(&self) -> usize {
        self.nodes.len()
    }

    /// Returns the snapping tolerance configured for this tree.
    #[inline]
    pub const fn tolerance(&self) -> f64 {
        self.tolerance
    }

    /// Returns the arena handle of the root node, if non-empty.
    #[inline]
    pub const fn root(&self) -> Option<KdNodeId> {
        self.root
    }

    /// Returns a shared reference to the node identified by `id`, if valid.
    #[inline]
    pub fn get(&self, id: KdNodeId) -> Option<&KdNode<T>> {
        self.nodes.get(id.0)
    }

    /// Returns a mutable reference to the node identified by `id`, if valid.
    #[inline]
    pub fn get_mut(&mut self, id: KdNodeId) -> Option<&mut KdNode<T>> {
        self.nodes.get_mut(id.0)
    }

    /// Returns a shared reference to the node identified by `id`.
    ///
    /// # Panics
    ///
    /// Panics if `id` is out of bounds for this tree's arena.
    #[inline]
    pub fn node(&self, id: KdNodeId) -> &KdNode<T> {
        &self.nodes[id.0]
    }

    /// Returns a mutable reference to the node identified by `id`.
    ///
    /// # Panics
    ///
    /// Panics if `id` is out of bounds for this tree's arena.
    #[inline]
    pub fn node_mut(&mut self, id: KdNodeId) -> &mut KdNode<T> {
        &mut self.nodes[id.0]
    }

    /// Returns a slice of all nodes stored in the arena in insertion order.
    #[inline]
    pub fn nodes(&self) -> &[KdNode<T>] {
        &self.nodes
    }

    /// Inserts a point `p` with associated `data` into the tree, returning the
    /// handle of the newly created or matched existing [`KdNode`].
    pub fn insert(&mut self, p: impl Coord, data: T) -> KdNodeId {
        let coord = p.to_xyz();
        if self.root.is_none() {
            let id = self.create_node(coord, data);
            self.root = Some(id);
            return id;
        }

        // Check if the point is already in the tree, up to tolerance.
        // If tolerance is zero, this phase of the insertion can be skipped.
        if self.tolerance > 0.0 {
            if let Some(match_id) = self.find_best_match_node(&coord) {
                self.nodes[match_id.0].increment();
                return match_id;
            }
        }

        self.insert_exact(coord, data)
    }

    /// Inserts a point `p` with `T::default()` data into the tree, returning
    /// the handle of the created or matched [`KdNode`].
    #[inline]
    pub fn insert_coord(&mut self, p: impl Coord) -> KdNodeId
    where
        T: Default,
    {
        self.insert(p, T::default())
    }

    /// Performs a range search of the points in the index and visits all nodes
    /// contained in `query_env` in in-order traversal order.
    pub fn query_visitor(&self, query_env: &Envelope, visitor: &mut dyn KdNodeVisitor<T>) {
        self.query_node_ids(query_env, |id| {
            visitor.visit(&self.nodes[id.0]);
        });
    }

    /// Convenience wrapper around [`Self::query_visitor`] accepting a closure.
    pub fn query_with<F>(&self, query_env: &Envelope, mut f: F)
    where
        F: FnMut(&KdNode<T>),
    {
        self.query_node_ids(query_env, |id| {
            f(&self.nodes[id.0]);
        });
    }

    /// Performs a range search and appends matching node handles to `result`.
    pub fn query_ids(&self, query_env: &Envelope, result: &mut Vec<KdNodeId>) {
        self.query_node_ids(query_env, |id| {
            result.push(id);
        });
    }

    /// Performs a range search and returns a vector of matching node handles.
    pub fn query_ids_to_vec(&self, query_env: &Envelope) -> Vec<KdNodeId> {
        let mut result = Vec::new();
        self.query_ids(query_env, &mut result);
        result
    }

    /// Performs a range search and appends references to matching nodes into `result`.
    pub fn query<'a>(&'a self, query_env: &Envelope, result: &mut Vec<&'a KdNode<T>>) {
        self.query_node_ids(query_env, |id| {
            result.push(&self.nodes[id.0]);
        });
    }

    /// Performs a range search and returns a vector of references to matching nodes.
    pub fn query_to_vec<'a>(&'a self, query_env: &Envelope) -> Vec<&'a KdNode<T>> {
        let mut result = Vec::new();
        self.query(query_env, &mut result);
        result
    }

    /// Searches for a point with exact 2D equality to `query_pt`, returning
    /// its [`KdNodeId`] if found.
    pub fn query_point(&self, query_pt: &impl Coord) -> Option<KdNodeId> {
        let mut current = self.root;
        let mut odd = true;

        while let Some(curr_id) = current {
            let curr = &self.nodes[curr_id.0];
            if curr.p.equals_2d(query_pt) {
                return Some(curr_id);
            }

            let (ord, discriminant) = if odd {
                (query_pt.x(), curr.x())
            } else {
                (query_pt.y(), curr.y())
            };

            let search_left = ord < discriminant;
            odd = !odd;
            current = if search_left { curr.left } else { curr.right };
        }

        None
    }

    /// Searches for a point with exact 2D equality to `query_pt`, returning a
    /// shared reference to its [`KdNode`] if found.
    #[inline]
    pub fn query_point_node(&self, query_pt: &impl Coord) -> Option<&KdNode<T>> {
        self.query_point(query_pt).map(|id| &self.nodes[id.0])
    }

    /// Searches for a point with exact 2D equality to `query_pt`, returning a
    /// mutable reference to its [`KdNode`] if found.
    #[inline]
    pub fn query_point_node_mut(&mut self, query_pt: &impl Coord) -> Option<&mut KdNode<T>> {
        self.query_point(query_pt).map(|id| &mut self.nodes[id.0])
    }

    /// Converts a slice of [`KdNodeId`] handles into a vector of [`Coordinate`]s,
    /// matching `KdTree::toCoordinates(kdNodes, includeRepeated)`.
    pub fn to_coordinates(&self, node_ids: &[KdNodeId], include_repeated: bool) -> Vec<Coordinate> {
        let mut coords = Vec::new();
        for &id in node_ids {
            let node = &self.nodes[id.0];
            let count = if include_repeated { node.count() } else { 1 };
            for _ in 0..count {
                coords.push(*node.coordinate());
            }
        }
        if !include_repeated {
            coords.dedup();
        }
        coords
    }

    /// Converts a slice of [`KdNode`] references into a vector of [`Coordinate`]s,
    /// matching `KdTree::toCoordinates(kdNodes, includeRepeated)`.
    pub fn nodes_to_coordinates(nodes: &[&KdNode<T>], include_repeated: bool) -> Vec<Coordinate> {
        let mut coords = Vec::new();
        for node in nodes {
            let count = if include_repeated { node.count() } else { 1 };
            for _ in 0..count {
                coords.push(*node.coordinate());
            }
        }
        if !include_repeated {
            coords.dedup();
        }
        coords
    }

    #[inline]
    fn create_node(&mut self, p: Coordinate, data: T) -> KdNodeId {
        let id = KdNodeId(self.nodes.len());
        self.nodes.push(KdNode::from_coord(p, data));
        id
    }

    fn find_best_match_node(&self, p: &Coordinate) -> Option<KdNodeId> {
        let mut query_env = Envelope::from_coord(p);
        query_env.expand_by_distance(self.tolerance);

        let mut match_node: Option<KdNodeId> = None;
        let mut match_dist: f64 = 0.0;
        let tolerance = self.tolerance;

        self.query_node_ids(&query_env, |node_id| {
            let node_coord = &self.nodes[node_id.0].p;
            let dist = p.distance(node_coord);
            if !matches!(
                dist.partial_cmp(&tolerance),
                Some(Ordering::Less | Ordering::Equal)
            ) {
                return;
            }
            let update = match match_node {
                None => true,
                Some(best_id) => {
                    dist < match_dist
                        || (dist == match_dist
                            && node_coord.compare_to(&self.nodes[best_id.0].p) < 1)
                }
            };
            if update {
                match_node = Some(node_id);
                match_dist = dist;
            }
        });

        match_node
    }

    fn insert_exact(&mut self, p: Coordinate, data: T) -> KdNodeId {
        let mut current = self.root;
        let mut leaf_id = self.root.expect("insert_exact called on empty KdTree");
        let mut is_odd_level = true;
        let mut is_less_than = true;

        // Traverse the tree, first cutting left-right (by X) then bottom-top (by Y).
        while let Some(curr_id) = current {
            let curr = &self.nodes[curr_id.0];
            let is_in_tolerance = p.distance(&curr.p) <= self.tolerance;
            if is_in_tolerance {
                self.nodes[curr_id.0].increment();
                return curr_id;
            }

            is_less_than = if is_odd_level {
                p.x < curr.x()
            } else {
                p.y < curr.y()
            };
            leaf_id = curr_id;
            current = if is_less_than { curr.left } else { curr.right };
            is_odd_level = !is_odd_level;
        }

        // No matching node found; attach new leaf node to tree.
        let node_id = self.create_node(p, data);
        if is_less_than {
            self.nodes[leaf_id.0].set_left(Some(node_id));
        } else {
            self.nodes[leaf_id.0].set_right(Some(node_id));
        }
        node_id
    }

    /// Non-recursive in-order traversal matching GEOS `KdTree::queryNode`,
    /// avoiding call-stack overflow on deep or degenerate trees.
    fn query_node_ids<F>(&self, query_env: &Envelope, mut visit: F)
    where
        F: FnMut(KdNodeId),
    {
        let mut current = self.root;
        let mut odd = true;
        let mut active_nodes: Vec<(KdNodeId, bool)> = Vec::new();

        loop {
            if let Some(curr_id) = current {
                let curr = &self.nodes[curr_id.0];
                let (min, discriminant) = if odd {
                    (query_env.min_x(), curr.x())
                } else {
                    (query_env.min_y(), curr.y())
                };
                let search_left = min < discriminant;

                active_nodes.push((curr_id, odd));

                let left_node = if search_left { curr.left } else { None };
                if let Some(left_id) = left_node {
                    current = Some(left_id);
                    odd = !odd;
                } else {
                    current = None;
                }
            } else if let Some((curr_id, curr_odd)) = active_nodes.pop() {
                odd = curr_odd;
                let curr = &self.nodes[curr_id.0];

                if query_env.contains_coord(&curr.p) {
                    visit(curr_id);
                }

                let (max, discriminant) = if odd {
                    (query_env.max_x(), curr.x())
                } else {
                    (query_env.max_y(), curr.y())
                };
                let search_right = discriminant <= max;

                if search_right {
                    current = curr.right;
                    if current.is_some() {
                        odd = !odd;
                    }
                } else {
                    current = None;
                }
            } else {
                break;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;

    #[test]
    fn empty_tree_operations() {
        let tree: KdTree<usize> = KdTree::new();
        assert!(tree.is_empty());
        assert_eq!(tree.len(), 0);
        assert_eq!(tree.tolerance(), 0.0);
        assert_eq!(tree.root(), None);
        assert!(tree
            .query_to_vec(&Envelope::from_xy(-10.0, 10.0, -10.0, 10.0))
            .is_empty());
        assert!(tree.query_point(&Coordinate::new(0.0, 0.0)).is_none());
    }

    #[test]
    fn exact_insertion_duplicates_and_point_query() {
        let mut tree = KdTree::new();
        let id0 = tree.insert(Coordinate::new_xyz(1.0, 2.0, 10.0), "first");
        let id1 = tree.insert(Coordinate::new_xyz(1.0, 2.0, 99.0), "dup");
        let id2 = tree.insert(CoordinateXY::new(3.0, 4.0), "second");

        assert_eq!(id0, id1);
        assert_ne!(id0, id2);
        assert_eq!(tree.len(), 2);
        assert!(!tree.is_empty());

        let n0 = tree.node(id0);
        assert_eq!(n0.count(), 2);
        assert!(n0.is_repeated());
        assert_eq!(n0.data(), &"first");
        assert_eq!(n0.coordinate().z, 10.0);

        let n2 = tree.node(id2);
        assert_eq!(n2.count(), 1);
        assert!(!n2.is_repeated());
        assert_eq!(n2.data(), &"second");

        assert_eq!(tree.query_point(&CoordinateXY::new(1.0, 2.0)), Some(id0));
        assert_eq!(tree.query_point(&CoordinateXY::new(3.0, 4.0)), Some(id2));
        assert_eq!(tree.query_point(&CoordinateXY::new(1.0, 2.1)), None);

        // Mutating payload via query_point_node_mut
        *tree
            .query_point_node_mut(&CoordinateXY::new(3.0, 4.0))
            .unwrap()
            .data_mut() = "updated";
        assert_eq!(tree.node(id2).data(), &"updated");
    }

    #[test]
    fn tolerance_snapping_and_tie_breaking() {
        // Two nodes equidistant from (1.0, 0.0): (0.0, 0.0) and (2.0, 0.0)
        // Lower coordinate (0.0, 0.0) must win regardless of insertion order.
        let mut tree: KdTree<usize> = KdTree::with_tolerance(1.5);
        let id_hi = tree.insert(Coordinate::new(2.0, 0.0), 1);
        let id_lo = tree.insert(Coordinate::new(0.0, 0.0), 2);
        assert_eq!(tree.len(), 2);

        let snapped = tree.insert(Coordinate::new(1.0, 0.0), 3);
        assert_eq!(snapped, id_lo);
        assert_eq!(tree.node(id_lo).count(), 2);
        assert_eq!(tree.node(id_hi).count(), 1);

        // Point closer to id_hi than id_lo snaps to id_hi
        let snapped_hi = tree.insert(Coordinate::new(1.2, 0.0), 4);
        assert_eq!(snapped_hi, id_hi);
        assert_eq!(tree.node(id_hi).count(), 2);

        // Point at exact Euclidean distance == tolerance snaps
        let id_exact = tree.insert(Coordinate::new(3.5, 0.0), 5);
        assert_eq!(id_exact, id_hi);
        assert_eq!(tree.node(id_hi).count(), 3);

        // Point just outside Euclidean tolerance (inside square envelope, outside circle)
        // (2.0, 0.0) to (3.1, 1.1): dist = sqrt(1.21 + 1.21) = 1.5556 > 1.5
        let id_out = tree.insert(Coordinate::new(3.1, 1.1), 6);
        assert_ne!(id_out, id_hi);
        assert_eq!(tree.len(), 3);
    }

    #[test]
    fn to_coordinates_with_and_without_repeats() {
        let mut tree: KdTree<()> = KdTree::new();
        let a = tree.insert_coord(Coordinate::new(0.0, 0.0));
        let _ = tree.insert_coord(Coordinate::new(0.0, 0.0));
        let _ = tree.insert_coord(Coordinate::new(0.0, 0.0));
        let b = tree.insert_coord(Coordinate::new(5.0, 5.0));

        let ids = vec![a, a, b];
        let unique = tree.to_coordinates(&ids, false);
        assert_eq!(unique.len(), 2);
        assert_eq!(unique[0], Coordinate::new(0.0, 0.0));
        assert_eq!(unique[1], Coordinate::new(5.0, 5.0));

        let repeated = tree.to_coordinates(&[a, b], true);
        assert_eq!(repeated.len(), 4);
        assert_eq!(repeated[0], Coordinate::new(0.0, 0.0));
        assert_eq!(repeated[1], Coordinate::new(0.0, 0.0));
        assert_eq!(repeated[2], Coordinate::new(0.0, 0.0));
        assert_eq!(repeated[3], Coordinate::new(5.0, 5.0));

        let node_refs = tree.query_to_vec(&Envelope::from_xy(-1.0, 10.0, -1.0, 10.0));
        let from_refs = KdTree::nodes_to_coordinates(&node_refs, true);
        assert_eq!(from_refs.len(), 4);
    }

    #[test]
    fn range_query_matches_brute_force_and_visitor() {
        // Deterministic LCG point set
        let mut seed: u64 = 0x5EED_1234_ABCD_EF01;
        let mut next_f64 = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((seed >> 33) as f64) / (u32::MAX as f64) * 200.0 - 100.0
        };

        let mut tree = KdTree::new();
        let mut pts = Vec::new();
        for i in 0..500 {
            let c = Coordinate::new(next_f64(), next_f64());
            tree.insert(c, i);
            pts.push((c, i));
        }

        // Verify exact point lookup for every inserted point
        for &(c, i) in &pts {
            let found = tree.query_point_node(&c).expect("point must be found");
            assert_eq!(*found.data(), i);
        }

        let queries = [
            Envelope::from_xy(-100.0, 100.0, -100.0, 100.0),
            Envelope::from_xy(-25.0, 25.0, -10.0, 40.0),
            Envelope::from_xy(0.0, 50.0, -80.0, -20.0),
            Envelope::from_xy(150.0, 200.0, 150.0, 200.0),
            Envelope::from_coord(&pts[42].0),
            Envelope::NULL,
        ];

        for q in &queries {
            let mut expected: Vec<usize> = pts
                .iter()
                .filter(|(c, _)| q.contains_coord(c))
                .map(|(_, i)| *i)
                .collect();
            expected.sort_unstable();

            let mut actual: Vec<usize> = tree.query_to_vec(q).iter().map(|n| *n.data()).collect();
            actual.sort_unstable();
            assert_eq!(actual, expected);

            // Visitor trait + closure adapter
            let mut visited = Vec::new();
            let mut vis = FnKdNodeVisitor::new(|n: &KdNode<usize>| visited.push(*n.data()));
            tree.query_visitor(q, &mut vis);
            visited.sort_unstable();
            assert_eq!(visited, expected);
        }
    }

    #[test]
    fn deep_unbalanced_tree_does_not_overflow_stack() {
        // Strictly monotonic insertion creates a chain of depth 5000.
        let mut tree: KdTree<usize> = KdTree::new();
        let n = 5000;
        for i in 0..n {
            tree.insert(Coordinate::new(i as f64, i as f64), i);
        }
        assert_eq!(tree.len(), n);

        let found = tree.query_ids_to_vec(&Envelope::from_xy(1000.0, 1050.0, 1000.0, 1050.0));
        assert_eq!(found.len(), 51);
        assert_eq!(
            tree.query_point(&Coordinate::new(4999.0, 4999.0))
                .map(|id| *tree.node(id).data()),
            Some(4999)
        );
    }
}
