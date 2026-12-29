//! Safe arena-indexed `SimpleSTRnode`, `SimpleSTRtree`, `SimpleSTRpair`, and
//! `SimpleSTRdistance` matching GEOS 3.15.1 (`SimpleSTRnode.h/cpp`,
//! `SimpleSTRtree.h/cpp`, `SimpleSTRdistance.h/cpp`).

use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::fmt;

use crate::core::{Envelope, GeosError, GeosResult};
use crate::geom::Geometry;

use crate::index::spatial_index::{FnItemVisitor, ItemVisitor, SpatialIndex};
use crate::index::strtree::distance::{
    cmp_f64, EnvelopeUtil, InfallibleDistance, ItemDistance, TryItemDistance,
};

/// Arena handle identifying a [`SimpleSTRnode`] inside a [`SimpleSTRtree`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct SimpleSTRNodeId(pub usize);

/// A node of a [`SimpleSTRtree`] (`geos::index::strtree::SimpleSTRnode`).
///
/// Level `0` denotes a leaf node holding an item; level `>= 1` denotes an
/// internal composite node whose envelope encloses all child nodes.
#[derive(Debug, Clone)]
pub struct SimpleSTRnode<T> {
    child_nodes: Vec<SimpleSTRNodeId>,
    item: Option<T>,
    bounds: Envelope,
    level: usize,
    deleted: bool,
}

impl<T> SimpleSTRnode<T> {
    fn new_leaf(env: Envelope, item: T) -> Self {
        Self {
            child_nodes: Vec::new(),
            item: Some(item),
            bounds: env,
            level: 0,
            deleted: false,
        }
    }

    fn new_internal(level: usize, capacity: usize) -> Self {
        Self {
            child_nodes: Vec::with_capacity(capacity),
            item: None,
            bounds: Envelope::NULL,
            level,
            deleted: false,
        }
    }

    /// Returns the arena IDs of this node's children
    /// (`SimpleSTRnode::getChildNodes`).
    #[inline]
    pub fn child_nodes(&self) -> &[SimpleSTRNodeId] {
        &self.child_nodes
    }

    /// Returns a reference to the item stored in a leaf node
    /// (`SimpleSTRnode::getItem`).
    #[inline]
    pub fn item(&self) -> Option<&T> {
        if self.deleted {
            None
        } else {
            self.item.as_ref()
        }
    }

    /// Returns the bounding envelope of this node (`SimpleSTRnode::getEnvelope`).
    #[inline]
    pub const fn envelope(&self) -> &Envelope {
        &self.bounds
    }

    /// Alias for [`Self::envelope`] (`SimpleSTRnode::getBounds`).
    #[inline]
    pub const fn bounds(&self) -> &Envelope {
        &self.bounds
    }

    /// Returns `0` for leaf nodes, `1` for parents of leaves, and so on
    /// (`SimpleSTRnode::getLevel`).
    #[inline]
    pub const fn level(&self) -> usize {
        self.level
    }

    /// Returns the number of direct child nodes (`SimpleSTRnode::size`).
    #[inline]
    pub fn size(&self) -> usize {
        self.child_nodes.len()
    }

    /// Returns `true` if this node is a leaf (`level == 0`).
    #[inline]
    pub const fn is_leaf(&self) -> bool {
        self.level == 0
    }

    /// Returns `true` if this node is an internal composite node (`!is_leaf()`).
    #[inline]
    pub const fn is_composite(&self) -> bool {
        !self.is_leaf()
    }

    /// Returns the area of this node's envelope (`SimpleSTRnode::area`).
    #[inline]
    pub fn area(&self) -> f64 {
        self.bounds.area()
    }

    /// Returns `true` if this leaf node has been removed.
    #[inline]
    pub const fn is_deleted(&self) -> bool {
        self.deleted
    }

    fn add_child_id(&mut self, child_id: SimpleSTRNodeId, child_env: &Envelope) {
        if self.bounds.is_null() {
            self.bounds = *child_env;
        } else {
            self.bounds.expand_to_include_envelope(child_env);
        }
        self.child_nodes.push(child_id);
    }

    fn remove_child_id(&mut self, child: SimpleSTRNodeId) -> bool {
        if let Some(pos) = self.child_nodes.iter().position(|&c| c == child) {
            self.child_nodes.remove(pos);
            true
        } else {
            false
        }
    }
}

/// Identifies one side of a [`SimpleSTRpair`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SimplePairNode {
    /// A node inside a [`SimpleSTRtree`] arena.
    Tree(SimpleSTRNodeId),
    /// An external query leaf item (for single-item nearest-neighbor search).
    QueryLeaf,
}

/// A pair of [`SimpleSTRnode`] handles ordered by minimum distance
/// (`geos::index::strtree::SimpleSTRpair`).
///
/// Implements [`Ord`] in reversed distance order so a [`BinaryHeap`] acts as a
/// min-heap on `distance`.
#[derive(Debug, Clone, Copy)]
pub struct SimpleSTRpair {
    node1: SimplePairNode,
    node2: SimplePairNode,
    distance: f64,
}

impl SimpleSTRpair {
    /// Creates a new `SimpleSTRpair` with precomputed distance.
    #[inline]
    pub const fn new(node1: SimplePairNode, node2: SimplePairNode, distance: f64) -> Self {
        Self {
            node1,
            node2,
            distance,
        }
    }

    /// Returns member `0` or `1` (`SimpleSTRpair::getNode`).
    #[inline]
    pub const fn node(&self, i: usize) -> SimplePairNode {
        if i == 0 {
            self.node1
        } else {
            self.node2
        }
    }

    /// Returns the first node handle.
    #[inline]
    pub const fn node1(&self) -> SimplePairNode {
        self.node1
    }

    /// Returns the second node handle.
    #[inline]
    pub const fn node2(&self) -> SimplePairNode {
        self.node2
    }

    /// Returns the exact or lower-bound distance (`SimpleSTRpair::getDistance`).
    #[inline]
    pub const fn distance(&self) -> f64 {
        self.distance
    }

    /// Computes the maximum distance between two envelopes
    /// (`SimpleSTRpair::maximumDistance`).
    #[inline]
    pub fn maximum_distance(env1: &Envelope, env2: &Envelope) -> f64 {
        EnvelopeUtil::maximum_distance(env1, env2)
    }
}

impl PartialEq for SimpleSTRpair {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        cmp_f64(self.distance, other.distance) == Ordering::Equal
    }
}

impl Eq for SimpleSTRpair {}

impl PartialOrd for SimpleSTRpair {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for SimpleSTRpair {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        cmp_f64(other.distance, self.distance)
    }
}

/// Branch-and-bound nearest-neighbor and within-distance solver for
/// [`SimpleSTRtree`] (`geos::index::strtree::SimpleSTRdistance`).
#[derive(Debug, Clone, Copy, Default)]
pub struct SimpleSTRdistance;

impl SimpleSTRdistance {
    /// Finds the closest pair of items between two built [`SimpleSTRtree`]s.
    pub fn nearest_neighbour<'a, 'b, T, D>(
        tree1: &'a SimpleSTRtree<T>,
        tree2: &'b SimpleSTRtree<T>,
        item_dist: &mut D,
    ) -> Option<(&'a T, &'b T)>
    where
        D: ItemDistance<T> + ?Sized,
    {
        let mut adapted = InfallibleDistance(item_dist);
        Self::try_nearest_neighbour(tree1, tree2, &mut adapted, f64::INFINITY)
            .ok()
            .flatten()
    }

    /// Fallible two-tree nearest-neighbor search with optional `max_distance`.
    pub fn try_nearest_neighbour<'a, 'b, T, D>(
        tree1: &'a SimpleSTRtree<T>,
        tree2: &'b SimpleSTRtree<T>,
        item_dist: &mut D,
        max_distance: f64,
    ) -> GeosResult<Option<(&'a T, &'b T)>>
    where
        D: TryItemDistance<T> + ?Sized,
    {
        if tree1.is_empty() || tree2.is_empty() {
            return Ok(None);
        }
        let (Some(root1), Some(root2)) = (tree1.root, tree2.root) else {
            return Ok(None);
        };
        if tree1.arena[root1.0].child_nodes.is_empty()
            || tree2.arena[root2.0].child_nodes.is_empty()
        {
            return Ok(None);
        }

        let n1 = SimplePairNode::Tree(root1);
        let n2 = SimplePairNode::Tree(root2);
        let init_dist = Self::pair_distance(tree1, tree2, n1, n2, None, item_dist)?;
        let init_pair = SimpleSTRpair::new(n1, n2, init_dist);

        let best =
            Self::run_nearest_neighbour(tree1, tree2, init_pair, None, item_dist, max_distance)?;
        Ok(best.and_then(|p| match (p.node1(), p.node2()) {
            (SimplePairNode::Tree(id1), SimplePairNode::Tree(id2)) => {
                Some((tree1.arena[id1.0].item()?, tree2.arena[id2.0].item()?))
            }
            _ => None,
        }))
    }

    /// Finds the nearest item in `tree` to `(env, item)`.
    pub fn nearest_neighbour_item<'a, T, D>(
        tree: &'a SimpleSTRtree<T>,
        env: &Envelope,
        item: &T,
        item_dist: &mut D,
    ) -> Option<&'a T>
    where
        D: ItemDistance<T> + ?Sized,
    {
        let mut adapted = InfallibleDistance(item_dist);
        Self::try_nearest_neighbour_item(tree, env, item, &mut adapted, f64::INFINITY)
            .ok()
            .flatten()
    }

    /// Fallible single-item nearest-neighbor search.
    pub fn try_nearest_neighbour_item<'a, T, D>(
        tree: &'a SimpleSTRtree<T>,
        env: &Envelope,
        item: &T,
        item_dist: &mut D,
        max_distance: f64,
    ) -> GeosResult<Option<&'a T>>
    where
        D: TryItemDistance<T> + ?Sized,
    {
        if tree.is_empty() || env.is_null() {
            return Ok(None);
        }
        let Some(root_id) = tree.root else {
            return Ok(None);
        };
        if tree.arena[root_id.0].child_nodes.is_empty() {
            return Ok(None);
        }

        let n1 = SimplePairNode::Tree(root_id);
        let n2 = SimplePairNode::QueryLeaf;
        let query_ctx = Some((env, item));
        let init_dist = Self::pair_distance(tree, tree, n1, n2, query_ctx, item_dist)?;
        let init_pair = SimpleSTRpair::new(n1, n2, init_dist);

        let best =
            Self::run_nearest_neighbour(tree, tree, init_pair, query_ctx, item_dist, max_distance)?;
        Ok(best.and_then(|p| match p.node1() {
            SimplePairNode::Tree(id1) => tree.arena[id1.0].item(),
            SimplePairNode::QueryLeaf => None,
        }))
    }

    /// Tests whether any pair of items between `tree1` and `tree2` is within
    /// `max_distance` (`SimpleSTRdistance::isWithinDistance`).
    pub fn is_within_distance<T, D>(
        tree1: &SimpleSTRtree<T>,
        tree2: &SimpleSTRtree<T>,
        item_dist: &mut D,
        max_distance: f64,
    ) -> bool
    where
        D: ItemDistance<T> + ?Sized,
    {
        let mut adapted = InfallibleDistance(item_dist);
        Self::try_is_within_distance(tree1, tree2, &mut adapted, max_distance).unwrap_or(false)
    }

    /// Fallible version of [`Self::is_within_distance`].
    pub fn try_is_within_distance<T, D>(
        tree1: &SimpleSTRtree<T>,
        tree2: &SimpleSTRtree<T>,
        item_dist: &mut D,
        max_distance: f64,
    ) -> GeosResult<bool>
    where
        D: TryItemDistance<T> + ?Sized,
    {
        if tree1.is_empty() || tree2.is_empty() {
            return Ok(false);
        }
        let (Some(root1), Some(root2)) = (tree1.root, tree2.root) else {
            return Ok(false);
        };
        if tree1.arena[root1.0].child_nodes.is_empty()
            || tree2.arena[root2.0].child_nodes.is_empty()
        {
            return Ok(false);
        }

        let n1 = SimplePairNode::Tree(root1);
        let n2 = SimplePairNode::Tree(root2);
        let init_dist = Self::pair_distance(tree1, tree2, n1, n2, None, item_dist)?;

        let mut distance_upper_bound = f64::INFINITY;
        let mut pri_q = BinaryHeap::new();
        pri_q.push(SimpleSTRpair::new(n1, n2, init_dist));

        while let Some(pair) = pri_q.pop() {
            let pair_distance = pair.distance();
            if pair_distance > max_distance {
                return Ok(false);
            }

            let e1 = Self::node_envelope(tree1, pair.node1(), None);
            let e2 = Self::node_envelope(tree2, pair.node2(), None);
            if SimpleSTRpair::maximum_distance(e1, e2) <= max_distance {
                return Ok(true);
            }

            if Self::is_leaves(tree1, tree2, pair) {
                distance_upper_bound = pair_distance;
                if distance_upper_bound <= max_distance {
                    return Ok(true);
                }
            } else {
                Self::expand_to_queue(
                    tree1,
                    tree2,
                    pair,
                    None,
                    item_dist,
                    &mut pri_q,
                    distance_upper_bound,
                )?;
            }
        }
        Ok(false)
    }

    fn run_nearest_neighbour<T, D>(
        tree1: &SimpleSTRtree<T>,
        tree2: &SimpleSTRtree<T>,
        init_pair: SimpleSTRpair,
        query_ctx: Option<(&Envelope, &T)>,
        item_dist: &mut D,
        max_distance: f64,
    ) -> GeosResult<Option<SimpleSTRpair>>
    where
        D: TryItemDistance<T> + ?Sized,
    {
        let mut distance_lower_bound = max_distance;
        let mut min_pair: Option<SimpleSTRpair> = None;

        let mut pri_q = BinaryHeap::new();
        pri_q.push(init_pair);

        while !pri_q.is_empty() && distance_lower_bound > 0.0 {
            let pair = pri_q.pop().unwrap();
            let current_distance = pair.distance();

            if min_pair.is_some() && current_distance >= distance_lower_bound {
                break;
            }
            if max_distance.is_finite() && current_distance > max_distance {
                break;
            }

            if Self::is_leaves(tree1, tree2, pair) {
                distance_lower_bound = current_distance;
                min_pair = Some(pair);
            } else {
                Self::expand_to_queue(
                    tree1,
                    tree2,
                    pair,
                    query_ctx,
                    item_dist,
                    &mut pri_q,
                    distance_lower_bound,
                )?;
            }
        }

        Ok(min_pair)
    }

    #[inline]
    fn is_node_leaf<T>(tree: &SimpleSTRtree<T>, n: SimplePairNode) -> bool {
        match n {
            SimplePairNode::Tree(id) => tree.arena[id.0].is_leaf(),
            SimplePairNode::QueryLeaf => true,
        }
    }

    #[inline]
    fn is_leaves<T>(
        tree1: &SimpleSTRtree<T>,
        tree2: &SimpleSTRtree<T>,
        pair: SimpleSTRpair,
    ) -> bool {
        Self::is_node_leaf(tree1, pair.node1()) && Self::is_node_leaf(tree2, pair.node2())
    }

    #[inline]
    fn node_envelope<'a, T>(
        tree: &'a SimpleSTRtree<T>,
        n: SimplePairNode,
        query_ctx: Option<(&'a Envelope, &'a T)>,
    ) -> &'a Envelope {
        match n {
            SimplePairNode::Tree(id) => tree.arena[id.0].envelope(),
            SimplePairNode::QueryLeaf => query_ctx.expect("QueryLeaf requires query_ctx").0,
        }
    }

    fn pair_distance<T, D>(
        tree1: &SimpleSTRtree<T>,
        tree2: &SimpleSTRtree<T>,
        n1: SimplePairNode,
        n2: SimplePairNode,
        query_ctx: Option<(&Envelope, &T)>,
        item_dist: &mut D,
    ) -> GeosResult<f64>
    where
        D: TryItemDistance<T> + ?Sized,
    {
        if Self::is_node_leaf(tree1, n1) && Self::is_node_leaf(tree2, n2) {
            let item1 = match n1 {
                SimplePairNode::Tree(id) => tree1.arena[id.0]
                    .item()
                    .ok_or_else(|| GeosError::illegal_argument("Expected leaf item 1"))?,
                SimplePairNode::QueryLeaf => query_ctx
                    .map(|(_, it)| it)
                    .ok_or_else(|| GeosError::illegal_argument("Missing query item"))?,
            };
            let item2 = match n2 {
                SimplePairNode::Tree(id) => tree2.arena[id.0]
                    .item()
                    .ok_or_else(|| GeosError::illegal_argument("Expected leaf item 2"))?,
                SimplePairNode::QueryLeaf => query_ctx
                    .map(|(_, it)| it)
                    .ok_or_else(|| GeosError::illegal_argument("Missing query item"))?,
            };
            return item_dist.try_distance(item1, item2);
        }

        let e1 = Self::node_envelope(tree1, n1, query_ctx);
        let e2 = Self::node_envelope(tree2, n2, query_ctx);
        Ok(e1.distance(e2))
    }

    fn expand_to_queue<T, D>(
        tree1: &SimpleSTRtree<T>,
        tree2: &SimpleSTRtree<T>,
        pair: SimpleSTRpair,
        query_ctx: Option<(&Envelope, &T)>,
        item_dist: &mut D,
        pri_q: &mut BinaryHeap<SimpleSTRpair>,
        min_distance: f64,
    ) -> GeosResult<()>
    where
        D: TryItemDistance<T> + ?Sized,
    {
        let n1 = pair.node1();
        let n2 = pair.node2();
        let is_comp1 = !Self::is_node_leaf(tree1, n1);
        let is_comp2 = !Self::is_node_leaf(tree2, n2);

        if is_comp1 && is_comp2 {
            let a1 = Self::node_envelope(tree1, n1, query_ctx).area();
            let a2 = Self::node_envelope(tree2, n2, query_ctx).area();
            if a1 > a2 {
                Self::expand(
                    tree1,
                    tree2,
                    n1,
                    n2,
                    false,
                    query_ctx,
                    item_dist,
                    pri_q,
                    min_distance,
                )
            } else {
                Self::expand(
                    tree1,
                    tree2,
                    n2,
                    n1,
                    true,
                    query_ctx,
                    item_dist,
                    pri_q,
                    min_distance,
                )
            }
        } else if is_comp1 {
            Self::expand(
                tree1,
                tree2,
                n1,
                n2,
                false,
                query_ctx,
                item_dist,
                pri_q,
                min_distance,
            )
        } else if is_comp2 {
            Self::expand(
                tree1,
                tree2,
                n2,
                n1,
                true,
                query_ctx,
                item_dist,
                pri_q,
                min_distance,
            )
        } else {
            Err(GeosError::illegal_argument(
                "neither boundable is composite",
            ))
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn expand<T, D>(
        tree1: &SimpleSTRtree<T>,
        tree2: &SimpleSTRtree<T>,
        node_composite: SimplePairNode,
        node_other: SimplePairNode,
        is_flipped: bool,
        query_ctx: Option<(&Envelope, &T)>,
        item_dist: &mut D,
        pri_q: &mut BinaryHeap<SimpleSTRpair>,
        min_distance: f64,
    ) -> GeosResult<()>
    where
        D: TryItemDistance<T> + ?Sized,
    {
        let comp_tree = if is_flipped { tree2 } else { tree1 };
        let SimplePairNode::Tree(comp_id) = node_composite else {
            return Err(GeosError::illegal_argument("expected composite node"));
        };
        for &child_id in comp_tree.arena[comp_id.0].child_nodes() {
            let child_pn = SimplePairNode::Tree(child_id);
            let (first, second) = if is_flipped {
                (node_other, child_pn)
            } else {
                (child_pn, node_other)
            };
            let dist = Self::pair_distance(tree1, tree2, first, second, query_ctx, item_dist)?;
            if min_distance == f64::INFINITY || dist < min_distance {
                pri_q.push(SimpleSTRpair::new(first, second, dist));
            }
        }
        Ok(())
    }
}

/// Safe arena-indexed 2D Sort-Tile-Recursive (STR) packed R-tree
/// (`geos::index::strtree::SimpleSTRtree`).
#[derive(Debug, Clone)]
pub struct SimpleSTRtree<T> {
    arena: Vec<SimpleSTRnode<T>>,
    leaf_ids: Vec<SimpleSTRNodeId>,
    node_capacity: usize,
    built: bool,
    root: Option<SimpleSTRNodeId>,
    active_items: usize,
}

impl<T> SimpleSTRtree<T> {
    /// Default maximum number of children per node (`10`).
    pub const DEFAULT_NODE_CAPACITY: usize = 10;

    /// Constructs a `SimpleSTRtree` with the default node capacity (`10`).
    #[inline]
    pub fn new() -> Self {
        Self {
            arena: Vec::new(),
            leaf_ids: Vec::new(),
            node_capacity: Self::DEFAULT_NODE_CAPACITY,
            built: false,
            root: None,
            active_items: 0,
        }
    }

    /// Constructs a `SimpleSTRtree` with the given `node_capacity` (must be >= 2).
    pub fn with_capacity(node_capacity: usize) -> GeosResult<Self> {
        if node_capacity < 2 {
            return Err(GeosError::illegal_argument(
                "SimpleSTRtree node capacity must be >= 2",
            ));
        }
        Ok(Self {
            arena: Vec::new(),
            leaf_ids: Vec::new(),
            node_capacity,
            built: false,
            root: None,
            active_items: 0,
        })
    }

    /// Returns the maximum number of children per node (`SimpleSTRtree::getNodeCapacity`).
    #[inline]
    pub const fn node_capacity(&self) -> usize {
        self.node_capacity
    }

    /// Returns `true` if the tree has been built (`SimpleSTRtree::getBuilt`).
    #[inline]
    pub const fn is_built(&self) -> bool {
        self.built
    }

    /// Returns the number of currently active (non-removed) items.
    #[inline]
    pub const fn len(&self) -> usize {
        self.active_items
    }

    /// Returns `true` if no active items remain in the tree.
    #[inline]
    pub const fn is_empty(&self) -> bool {
        self.active_items == 0
    }

    /// Returns the root [`SimpleSTRNodeId`] after building the tree if needed.
    #[inline]
    pub fn root_id(&mut self) -> Option<SimpleSTRNodeId> {
        self.build();
        self.root
    }

    /// Returns the root [`SimpleSTRNodeId`] if already built.
    #[inline]
    pub const fn root_id_built(&self) -> Option<SimpleSTRNodeId> {
        self.root
    }

    /// Returns a reference to the node at `id`.
    #[inline]
    pub fn node(&self, id: SimpleSTRNodeId) -> &SimpleSTRnode<T> {
        &self.arena[id.0]
    }

    /// Returns total number of nodes reachable from `root`
    /// (`SimpleSTRnode::getNumNodes`).
    pub fn num_nodes(&self) -> usize {
        self.root.map_or(0, |r| self.count_nodes(r))
    }

    /// Returns total number of leaf nodes reachable from `root`
    /// (`SimpleSTRtree::getNumLeafNodes`).
    pub fn num_leaf_nodes(&self) -> usize {
        self.root.map_or(0, |r| self.count_leaf_nodes(r))
    }

    fn count_nodes(&self, id: SimpleSTRNodeId) -> usize {
        let node = &self.arena[id.0];
        if node.is_leaf() {
            return 1;
        }
        let mut count = 1;
        for &child in &node.child_nodes {
            count += self.count_nodes(child);
        }
        count
    }

    fn count_leaf_nodes(&self, id: SimpleSTRNodeId) -> usize {
        let node = &self.arena[id.0];
        if node.is_leaf() {
            return 1;
        }
        let mut count = 0;
        for &child in &node.child_nodes {
            count += self.count_leaf_nodes(child);
        }
        count
    }

    fn create_leaf_node(&mut self, env: Envelope, item: T) -> SimpleSTRNodeId {
        let id = SimpleSTRNodeId(self.arena.len());
        self.arena.push(SimpleSTRnode::new_leaf(env, item));
        id
    }

    fn create_internal_node(&mut self, level: usize) -> SimpleSTRNodeId {
        let id = SimpleSTRNodeId(self.arena.len());
        self.arena
            .push(SimpleSTRnode::new_internal(level, self.node_capacity));
        id
    }

    /// Inserts an item with envelope `item_env`. Null envelopes are ignored.
    ///
    /// # Panics
    /// Panics if called after the tree has been built.
    pub fn insert(&mut self, item_env: &Envelope, item: T) {
        assert!(
            !self.built,
            "Cannot insert items into a SimpleSTRtree after it has been built"
        );
        if item_env.is_null() {
            return;
        }
        let id = self.create_leaf_node(*item_env, item);
        self.leaf_ids.push(id);
        self.active_items += 1;
    }

    /// Fallible version of [`Self::insert`].
    pub fn try_insert(&mut self, item_env: &Envelope, item: T) -> GeosResult<()> {
        if self.built {
            return Err(GeosError::illegal_argument(
                "Cannot insert items into a SimpleSTRtree after it has been built",
            ));
        }
        if item_env.is_null() {
            return Ok(());
        }
        let id = self.create_leaf_node(*item_env, item);
        self.leaf_ids.push(id);
        self.active_items += 1;
        Ok(())
    }

    /// Builds the `SimpleSTRtree` hierarchy using the 2D STR algorithm.
    pub fn build(&mut self) {
        if self.built {
            return;
        }
        if self.leaf_ids.is_empty() {
            self.root = None;
            self.built = true;
            return;
        }

        let mut current = self.leaf_ids.clone();
        let mut level = 0usize;
        loop {
            let next_level = level + 1;
            let parents = self.create_parent_nodes(&mut current, next_level);
            if parents.len() == 1 {
                self.root = Some(parents[0]);
                break;
            }
            current = parents;
            level = next_level;
        }
        self.built = true;
    }

    fn sort_nodes_x(&self, node_list: &mut [SimpleSTRNodeId]) {
        node_list.sort_by(|&a, &b| {
            let ea = self.arena[a.0].envelope();
            let eb = self.arena[b.0].envelope();
            let xa = (ea.min_x() + ea.max_x()) / 2.0;
            let xb = (eb.min_x() + eb.max_x()) / 2.0;
            cmp_f64(xa, xb)
        });
    }

    fn sort_nodes_y(&self, node_list: &mut [SimpleSTRNodeId]) {
        node_list.sort_by(|&a, &b| {
            let ea = self.arena[a.0].envelope();
            let eb = self.arena[b.0].envelope();
            let ya = (ea.min_y() + ea.max_y()) / 2.0;
            let yb = (eb.min_y() + eb.max_y()) / 2.0;
            cmp_f64(ya, yb)
        });
    }

    fn create_parent_nodes(
        &mut self,
        child_nodes: &mut [SimpleSTRNodeId],
        new_level: usize,
    ) -> Vec<SimpleSTRNodeId> {
        debug_assert!(!child_nodes.is_empty());
        let min_leaf_count = (child_nodes.len() as f64 / self.node_capacity as f64).ceil();
        let slice_count = (min_leaf_count.sqrt().ceil() as usize).max(1);
        let slice_capacity = (child_nodes.len() as f64 / slice_count as f64).ceil() as usize;

        self.sort_nodes_x(child_nodes);

        let mut parent_nodes = Vec::with_capacity(min_leaf_count as usize);
        let mut start = 0;
        let total = child_nodes.len();
        for _ in 0..slice_count {
            if start >= total {
                break;
            }
            let end = (start + slice_capacity).min(total);
            self.add_parent_nodes_from_vertical_slice(
                &mut child_nodes[start..end],
                new_level,
                &mut parent_nodes,
            );
            start = end;
        }
        parent_nodes
    }

    fn add_parent_nodes_from_vertical_slice(
        &mut self,
        vertical_slice: &mut [SimpleSTRNodeId],
        new_level: usize,
        parent_nodes: &mut Vec<SimpleSTRNodeId>,
    ) {
        self.sort_nodes_y(vertical_slice);

        let mut parent: Option<SimpleSTRNodeId> = None;
        for &child_id in vertical_slice.iter() {
            let parent_id = match parent {
                Some(pid) => pid,
                None => {
                    let pid = self.create_internal_node(new_level);
                    parent = Some(pid);
                    pid
                }
            };
            let child_env = *self.arena[child_id.0].envelope();
            self.arena[parent_id.0].add_child_id(child_id, &child_env);
            if self.arena[parent_id.0].size() == self.node_capacity {
                parent_nodes.push(parent_id);
                parent = None;
            }
        }
        if let Some(pid) = parent {
            parent_nodes.push(pid);
        }
    }

    /// Visits all active items inserted so far without building the tree
    /// (`SimpleSTRtree::iterate`).
    pub fn iterate(&self, visitor: &mut dyn ItemVisitor<T>) {
        for &leaf_id in &self.leaf_ids {
            if let Some(item) = self.arena[leaf_id.0].item() {
                visitor.visit_item(item);
            }
        }
    }

    /// Closure convenience wrapper around [`Self::iterate`].
    pub fn iterate_with<F: FnMut(&T)>(&self, f: F) {
        let mut visitor = FnItemVisitor::new(f);
        self.iterate(&mut visitor);
    }

    /// Queries an already-built tree via `&self` (falls back to linear scan if
    /// unbuilt).
    pub fn query_built<'a>(&'a self, search_env: &Envelope, matches: &mut Vec<&'a T>) {
        if self.active_items == 0 {
            return;
        }
        if !self.built {
            for &leaf_id in &self.leaf_ids {
                let leaf = &self.arena[leaf_id.0];
                if !leaf.deleted && leaf.bounds.intersects(search_env) {
                    if let Some(item) = leaf.item.as_ref() {
                        matches.push(item);
                    }
                }
            }
            return;
        }
        if let Some(root_id) = self.root {
            if self.arena[root_id.0].bounds.intersects(search_env) {
                self.query_node_vec(search_env, root_id, matches);
            }
        }
    }

    /// Queries an already-built tree via `&self` using a visitor.
    pub fn query_built_visitor(&self, search_env: &Envelope, visitor: &mut dyn ItemVisitor<T>) {
        if self.active_items == 0 {
            return;
        }
        if !self.built {
            for &leaf_id in &self.leaf_ids {
                let leaf = &self.arena[leaf_id.0];
                if !leaf.deleted && leaf.bounds.intersects(search_env) {
                    if let Some(item) = leaf.item.as_ref() {
                        visitor.visit_item(item);
                    }
                }
            }
            return;
        }
        if let Some(root_id) = self.root {
            if self.arena[root_id.0].bounds.intersects(search_env) {
                self.query_node_visitor(search_env, root_id, visitor);
            }
        }
    }

    /// Builds if needed and appends matching items to `matches`.
    pub fn query<'a>(&'a mut self, search_env: &Envelope, matches: &mut Vec<&'a T>) {
        self.build();
        self.query_built(search_env, matches);
    }

    /// Builds if needed and returns matching items in a new `Vec`.
    pub fn query_to_vec<'a>(&'a mut self, search_env: &Envelope) -> Vec<&'a T> {
        let mut matches = Vec::new();
        self.query(search_env, &mut matches);
        matches
    }

    /// Builds if needed and visits all matching items.
    pub fn query_visitor(&mut self, search_env: &Envelope, visitor: &mut dyn ItemVisitor<T>) {
        self.build();
        self.query_built_visitor(search_env, visitor);
    }

    /// Builds if needed and invokes closure `f` for each matching item.
    pub fn query_with<F: FnMut(&T)>(&mut self, search_env: &Envelope, f: F) {
        let mut vis = FnItemVisitor::new(f);
        self.query_visitor(search_env, &mut vis);
    }

    fn query_node_vec<'a>(
        &'a self,
        search_env: &Envelope,
        node_id: SimpleSTRNodeId,
        matches: &mut Vec<&'a T>,
    ) {
        for &child_id in &self.arena[node_id.0].child_nodes {
            let child = &self.arena[child_id.0];
            if !child.bounds.intersects(search_env) {
                continue;
            }
            if child.is_leaf() {
                if let Some(item) = child.item() {
                    matches.push(item);
                }
            } else {
                self.query_node_vec(search_env, child_id, matches);
            }
        }
    }

    fn query_node_visitor(
        &self,
        search_env: &Envelope,
        node_id: SimpleSTRNodeId,
        visitor: &mut dyn ItemVisitor<T>,
    ) {
        for &child_id in &self.arena[node_id.0].child_nodes {
            let child = &self.arena[child_id.0];
            if !child.bounds.intersects(search_env) {
                continue;
            }
            if child.is_leaf() {
                if let Some(item) = child.item() {
                    visitor.visit_item(item);
                }
            } else {
                self.query_node_visitor(search_env, child_id, visitor);
            }
        }
    }

    /// Builds if needed and removes one item matching `search_bounds` and `item`.
    pub fn remove(&mut self, search_bounds: &Envelope, item: &T) -> bool
    where
        T: PartialEq,
    {
        self.remove_by(search_bounds, |candidate| candidate == item)
    }

    /// Builds if needed and removes one item matching `search_bounds` and predicate `matches`.
    pub fn remove_by<F: FnMut(&T) -> bool>(
        &mut self,
        search_bounds: &Envelope,
        mut matches: F,
    ) -> bool {
        self.build();
        let Some(root_id) = self.root else {
            return false;
        };
        if !self.arena[root_id.0].bounds.intersects(search_bounds) {
            return false;
        }
        self.remove_from_node_by(search_bounds, root_id, &mut matches)
    }

    fn remove_from_node_by<F: FnMut(&T) -> bool>(
        &mut self,
        search_bounds: &Envelope,
        node_id: SimpleSTRNodeId,
        matches: &mut F,
    ) -> bool {
        // First check direct leaf children of this node.
        let mut leaf_pos: Option<(usize, SimpleSTRNodeId)> = None;
        for (idx, &child_id) in self.arena[node_id.0].child_nodes.iter().enumerate() {
            let child = &self.arena[child_id.0];
            if child.is_leaf() && !child.deleted && child.item.as_ref().is_some_and(&mut *matches) {
                leaf_pos = Some((idx, child_id));
                break;
            }
        }
        if let Some((idx, child_id)) = leaf_pos {
            self.arena[node_id.0].child_nodes.remove(idx);
            self.arena[child_id.0].deleted = true;
            self.active_items = self.active_items.saturating_sub(1);
            return true;
        }

        // Recurse into intersecting composite child nodes.
        let num_children = self.arena[node_id.0].child_nodes.len();
        let mut child_to_prune: Option<SimpleSTRNodeId> = None;
        let mut found = false;
        for idx in 0..num_children {
            let child_id = self.arena[node_id.0].child_nodes[idx];
            let child = &self.arena[child_id.0];
            if child.is_leaf() || !search_bounds.intersects(&child.bounds) {
                continue;
            }
            if self.remove_from_node_by(search_bounds, child_id, matches) {
                found = true;
                child_to_prune = Some(child_id);
                break;
            }
        }
        if let Some(prune_id) = child_to_prune {
            if self.arena[prune_id.0].child_nodes.is_empty() {
                self.arena[node_id.0].remove_child_id(prune_id);
            }
        }
        found
    }

    // ------------------------------------------------------------------------
    // Nearest-neighbor & within-distance public API
    // ------------------------------------------------------------------------

    /// Finds the two closest items within this tree (`SimpleSTRtree::nearestNeighbour`).
    pub fn nearest_neighbour(
        &mut self,
        item_dist: &mut (impl ItemDistance<T> + ?Sized),
    ) -> Option<(&T, &T)> {
        self.build();
        SimpleSTRdistance::nearest_neighbour(self, self, item_dist)
    }

    /// Finds the nearest item in this tree to `(env, item)`.
    pub fn nearest_neighbour_item(
        &mut self,
        env: &Envelope,
        item: &T,
        item_dist: &mut (impl ItemDistance<T> + ?Sized),
    ) -> Option<&T> {
        self.build();
        SimpleSTRdistance::nearest_neighbour_item(self, env, item, item_dist)
    }

    /// Fallible nearest-item search propagating errors from `item_dist`.
    pub fn try_nearest_neighbour_item(
        &mut self,
        env: &Envelope,
        item: &T,
        item_dist: &mut (impl TryItemDistance<T> + ?Sized),
    ) -> GeosResult<Option<&T>> {
        self.build();
        SimpleSTRdistance::try_nearest_neighbour_item(self, env, item, item_dist, f64::INFINITY)
    }

    /// Finds the closest pair of items between `self` and `other`.
    pub fn nearest_neighbour_tree<'a, 'b>(
        &'a mut self,
        other: &'b mut Self,
        item_dist: &mut (impl ItemDistance<T> + ?Sized),
    ) -> Option<(&'a T, &'b T)> {
        self.build();
        other.build();
        SimpleSTRdistance::nearest_neighbour(self, other, item_dist)
    }

    /// Fallible two-tree nearest-neighbor search propagating errors from `item_dist`.
    pub fn try_nearest_neighbour_tree<'a, 'b>(
        &'a mut self,
        other: &'b mut Self,
        item_dist: &mut (impl TryItemDistance<T> + ?Sized),
    ) -> GeosResult<Option<(&'a T, &'b T)>> {
        self.build();
        other.build();
        SimpleSTRdistance::try_nearest_neighbour(self, other, item_dist, f64::INFINITY)
    }

    /// Tests whether any pair of items between `self` and `other` lies within
    /// `max_distance` (`SimpleSTRtree::isWithinDistance`).
    pub fn is_within_distance(
        &mut self,
        other: &mut Self,
        item_dist: &mut (impl ItemDistance<T> + ?Sized),
        max_distance: f64,
    ) -> bool {
        self.build();
        other.build();
        SimpleSTRdistance::is_within_distance(self, other, item_dist, max_distance)
    }

    fn fmt_node(
        &self,
        f: &mut fmt::Formatter<'_>,
        id: SimpleSTRNodeId,
        indent: usize,
    ) -> fmt::Result {
        for _ in 0..indent {
            f.write_str("  ")?;
        }
        let node = &self.arena[id.0];
        writeln!(f, "{} [{}]", node.bounds, node.level)?;
        for &child in &node.child_nodes {
            self.fmt_node(f, child, indent + 1)?;
        }
        Ok(())
    }
}

impl SimpleSTRtree<Geometry> {
    /// Convenience insertion taking a [`Geometry`] using its internal envelope
    /// (`SimpleSTRtree::insert(Geometry*)`).
    #[inline]
    pub fn insert_geometry(&mut self, geom: Geometry) {
        let env = *geom.envelope_internal();
        self.insert(&env, geom);
    }
}

impl<T> Default for SimpleSTRtree<T> {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl<T> SpatialIndex<T> for SimpleSTRtree<T> {
    #[inline]
    fn insert(&mut self, item_env: &Envelope, item: T) {
        SimpleSTRtree::insert(self, item_env, item);
    }

    #[inline]
    fn query<'a>(&'a mut self, search_env: &Envelope, matches: &mut Vec<&'a T>) {
        SimpleSTRtree::query(self, search_env, matches);
    }

    #[inline]
    fn query_visitor(&mut self, search_env: &Envelope, visitor: &mut dyn ItemVisitor<T>) {
        SimpleSTRtree::query_visitor(self, search_env, visitor);
    }

    #[inline]
    fn remove(&mut self, item_env: &Envelope, item: &T) -> bool
    where
        T: PartialEq,
    {
        SimpleSTRtree::remove(self, item_env, item)
    }
}

impl<T> fmt::Display for SimpleSTRtree<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "nodeCapacity: {}", self.node_capacity())?;
        writeln!(f, "nodes.size(): {}", self.num_leaf_nodes())?;
        writeln!(f, "built: {}", i32::from(self.is_built()))?;
        if let Some(root_id) = self.root {
            writeln!(f, "tree: ")?;
            self.fmt_node(f, root_id, 1)
        } else {
            writeln!(f, "tree: empty")
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;
    use crate::geom::GeometryFactory;
    use crate::index::strtree::distance::{FnItemDistance, GeometryItemDistance};

    #[test]
    fn simple_strtree_empty_single_and_display() {
        let mut empty = SimpleSTRtree::<i32>::new();
        assert!(empty.to_string().contains("tree: empty"));
        assert!(empty
            .query_to_vec(&Envelope::from_xy(0.0, 1.0, 0.0, 1.0))
            .is_empty());
        assert!(!empty.remove(&Envelope::from_xy(0.0, 1.0, 0.0, 1.0), &0));

        let mut single = SimpleSTRtree::with_capacity(4).unwrap();
        let e = Envelope::from_xy(1.0, 2.0, 3.0, 4.0);
        single.insert(&e, 77);
        single.build();
        assert_eq!(single.num_leaf_nodes(), 1);
        assert_eq!(single.num_nodes(), 2); // level-1 root + level-0 leaf
        assert_eq!(single.query_to_vec(&e), vec![&77]);
        assert!(single.to_string().contains("nodes.size(): 1"));
    }

    #[test]
    fn simple_strtree_query_remove_and_nn() {
        let gf = GeometryFactory::new();
        let mut tree = SimpleSTRtree::with_capacity(4).unwrap();
        let mut pts = Vec::new();
        for i in 0..80 {
            let x = ((i * 29) % 80) as f64;
            let y = ((i * 53) % 80) as f64;
            let g: Geometry = gf.create_point_xy(CoordinateXY::new(x, y)).into();
            pts.push((x, y, g.clone()));
            tree.insert_geometry(g);
        }

        // Verify query matches brute force
        let q = Envelope::from_xy(15.0, 45.0, 20.0, 50.0);
        let got = tree.query_to_vec(&q).len();
        let expected = pts
            .iter()
            .filter(|(_, _, g)| g.envelope_internal().intersects(&q))
            .count();
        assert_eq!(got, expected);

        // Verify GeometryItemDistance nearest neighbor
        let mut gdist = GeometryItemDistance::new();
        let target: Geometry = gf.create_point_xy(CoordinateXY::new(33.4, 41.2)).into();
        let nearest = tree
            .nearest_neighbour_item(target.envelope_internal(), &target, &mut gdist)
            .unwrap();
        let best_d = gdist.distance(nearest, &target);
        let brute_d = pts
            .iter()
            .map(|(_, _, g)| gdist.distance(g, &target))
            .fold(f64::INFINITY, f64::min);
        assert!((best_d - brute_d).abs() < 1e-12);

        // Remove the nearest geometry and verify next nearest is found
        let removed_geom = nearest.clone();
        assert!(tree.remove_by(removed_geom.envelope_internal(), |g| g
            .equals_identical(&removed_geom)));
        assert_eq!(tree.len(), 79);

        let next_nearest = tree
            .nearest_neighbour_item(target.envelope_internal(), &target, &mut gdist)
            .unwrap();
        assert!(!next_nearest.equals_identical(&removed_geom));
        let next_d = gdist.distance(next_nearest, &target);
        let brute_next = pts
            .iter()
            .filter(|(_, _, g)| !g.equals_identical(&removed_geom))
            .map(|(_, _, g)| gdist.distance(g, &target))
            .fold(f64::INFINITY, f64::min);
        assert!((next_d - brute_next).abs() < 1e-12);
    }

    #[test]
    fn simple_strtree_5000_item_stress() {
        let mut tree = SimpleSTRtree::with_capacity(10).unwrap();
        let mut seed: u64 = 0xfeed_face_cafe_babe;
        let mut pts = Vec::with_capacity(5000);
        for i in 0..5000 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let x = ((seed >> 33) % 10_000) as f64 * 0.01;
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let y = ((seed >> 33) % 10_000) as f64 * 0.01;
            let p = CoordinateXY::new(x, y);
            tree.insert(&Envelope::from_coord(&p), (i, p));
            pts.push((i, p));
        }
        tree.build();
        assert_eq!(tree.num_leaf_nodes(), 5000);

        let mut pt_dist =
            FnItemDistance::new(|a: &(usize, CoordinateXY), b: &(usize, CoordinateXY)| {
                a.1.distance(&b.1)
            });
        let q = CoordinateXY::new(50.123, 50.456);
        let nearest = tree
            .nearest_neighbour_item(&Envelope::from_coord(&q), &(usize::MAX, q), &mut pt_dist)
            .unwrap();
        let brute = pts
            .iter()
            .map(|(_, p)| p.distance(&q))
            .fold(f64::INFINITY, f64::min);
        assert!((nearest.1.distance(&q) - brute).abs() < 1e-12);
    }
}
