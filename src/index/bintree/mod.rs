//! Safe arena-indexed 1D Binary Interval Tree (`Bintree`) matching GEOS 3.15.1
//! (`include/geos/index/bintree/{Interval.h,Key.h,NodeBase.h,Node.h,Root.h,Bintree.h}`,
//! `src/index/bintree/{Interval.cpp,Key.cpp,NodeBase.cpp,Node.cpp,Root.cpp,Bintree.cpp}`).

use std::fmt;

use crate::core::{GeosError, GeosResult};

use crate::index::quadtree::{frexp_exp, midpoint, IntervalSize};
use crate::index::spatial_index::{FnItemVisitor, ItemVisitor};

/// A 1-dimensional closed interval `[min, max]` on the real number line
/// (`geos::index::bintree::Interval`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Interval {
    /// Lower bound of the interval.
    pub min: f64,
    /// Upper bound of the interval.
    pub max: f64,
}

impl Default for Interval {
    #[inline]
    fn default() -> Self {
        Self::zero()
    }
}

impl Interval {
    /// Creates the zero interval `[0.0, 0.0]`.
    #[inline]
    pub const fn zero() -> Self {
        Self { min: 0.0, max: 0.0 }
    }

    /// Creates a closed interval from `nmin` and `nmax`, swapping them if
    /// `nmin > nmax`.
    #[inline]
    pub fn new(nmin: f64, nmax: f64) -> Self {
        let mut interval = Self::zero();
        interval.init(nmin, nmax);
        interval
    }

    /// Re-initializes this interval from `nmin` and `nmax`, ensuring `min <= max`.
    #[inline]
    pub fn init(&mut self, nmin: f64, nmax: f64) {
        self.min = nmin;
        self.max = nmax;
        if self.min > self.max {
            self.min = nmax;
            self.max = nmin;
        }
    }

    /// Returns the lower bound of this interval.
    #[inline]
    pub const fn min(&self) -> f64 {
        self.min
    }

    /// Returns the upper bound of this interval.
    #[inline]
    pub const fn max(&self) -> f64 {
        self.max
    }

    /// Returns `max - min`.
    #[inline]
    pub fn width(&self) -> f64 {
        self.max - self.min
    }

    /// Returns `true` if both endpoints are finite.
    #[inline]
    pub fn is_finite(&self) -> bool {
        self.min.is_finite() && self.max.is_finite()
    }

    /// Expands this interval to include `interval`.
    #[inline]
    pub fn expand_to_include(&mut self, interval: &Self) {
        if interval.max > self.max {
            self.max = interval.max;
        }
        if interval.min < self.min {
            self.min = interval.min;
        }
    }

    /// Returns `true` if this interval overlaps `interval`.
    #[inline]
    pub fn overlaps(&self, interval: &Self) -> bool {
        self.overlaps_range(interval.min, interval.max)
    }

    /// Returns `true` if this interval overlaps `[nmin, nmax]`.
    #[inline]
    pub fn overlaps_range(&self, nmin: f64, nmax: f64) -> bool {
        !(self.min > nmax || self.max < nmin)
    }

    /// Returns `true` if `interval` lies wholly inside this interval.
    #[inline]
    pub fn contains(&self, interval: &Self) -> bool {
        self.contains_range(interval.min, interval.max)
    }

    /// Returns `true` if `[nmin, nmax]` lies wholly inside this interval.
    #[inline]
    pub fn contains_range(&self, nmin: f64, nmax: f64) -> bool {
        nmin >= self.min && nmax <= self.max
    }

    /// Returns `true` if `p` lies in `[min, max]`.
    #[inline]
    pub fn contains_point(&self, p: f64) -> bool {
        p >= self.min && p <= self.max
    }
}

impl fmt::Display for Interval {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "[{}, {}]", self.min, self.max)
    }
}

/// Unique power-of-two aligned 1D key identifying a [`Node`] in a [`Bintree`]
/// (`geos::index::bintree::Key`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Key {
    pt: f64,
    level: i32,
    interval: Interval,
}

impl Key {
    /// Computes the initial binary level for `new_interval`.
    #[inline]
    pub fn compute_level(new_interval: &Interval) -> i32 {
        let dx = new_interval.width();
        frexp_exp(dx)
    }

    /// Creates a [`Key`] containing `new_interval`.
    pub fn new(new_interval: &Interval) -> Self {
        let mut key = Self {
            pt: 0.0,
            level: 0,
            interval: Interval::zero(),
        };
        key.compute_key(new_interval);
        key
    }

    /// Returns the lower endpoint of this key's interval.
    #[inline]
    pub const fn point(&self) -> f64 {
        self.pt
    }

    /// Returns the power-of-two level of this key.
    #[inline]
    pub const fn level(&self) -> i32 {
        self.level
    }

    /// Returns the power-of-two aligned [`Interval`] represented by this key.
    #[inline]
    pub const fn interval(&self) -> &Interval {
        &self.interval
    }

    /// Recomputes this key to be the smallest power-of-two aligned interval
    /// containing `item_interval`.
    pub fn compute_key(&mut self, item_interval: &Interval) {
        self.level = Self::compute_level(item_interval);
        self.interval = Interval::zero();
        self.compute_interval(self.level, item_interval);
        while !self.interval.contains(item_interval) && self.level < 1023 {
            self.level += 1;
            self.compute_interval(self.level, item_interval);
        }
    }

    fn compute_interval(&mut self, level: i32, item_interval: &Interval) {
        let size = (level as f64).exp2();
        self.pt = (item_interval.min() / size).floor() * size;
        self.interval.init(self.pt, self.pt + size);
    }
}

/// Arena handle identifying a [`Node`] inside a bintree [`Root`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct NodeId(usize);

impl NodeId {
    /// Returns the underlying arena slot index.
    #[inline]
    pub const fn index(self) -> usize {
        self.0
    }
}

/// Base storage shared by [`Root`] and interior [`Node`]s in a [`Bintree`]
/// (`geos::index::bintree::NodeBase`).
///
/// Subnodes are numbered as `0 | 1` (left half `<= centre`, right half `>= centre`).
#[derive(Debug, Clone)]
pub struct NodeBase<T> {
    items: Vec<T>,
    subnodes: [Option<NodeId>; 2],
}

impl<T> Default for NodeBase<T> {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl<T> NodeBase<T> {
    /// Returns the index (`0` or `1`) of the subnode wholly containing
    /// `interval` relative to `centre`, or `-1` if `interval` straddles `centre`.
    #[inline]
    pub fn get_subnode_index(interval: &Interval, centre: f64) -> i32 {
        let mut subnode_index = -1;
        if interval.min >= centre {
            subnode_index = 1;
        }
        if interval.max <= centre {
            subnode_index = 0;
        }
        subnode_index
    }

    /// Creates an empty [`NodeBase`] with no items and no subnodes.
    #[inline]
    pub fn new() -> Self {
        Self {
            items: Vec::new(),
            subnodes: [None; 2],
        }
    }

    /// Returns a slice of items stored directly at this node.
    #[inline]
    pub fn items(&self) -> &[T] {
        &self.items
    }

    /// Returns a mutable reference to the items stored directly at this node.
    #[inline]
    pub fn items_mut(&mut self) -> &mut Vec<T> {
        &mut self.items
    }

    /// Appends `item` to this node's item list.
    #[inline]
    pub fn add(&mut self, item: T) {
        self.items.push(item);
    }

    /// Returns the two optional child handles.
    #[inline]
    pub const fn subnodes(&self) -> &[Option<NodeId>; 2] {
        &self.subnodes
    }

    /// Returns `true` if this node holds at least one item.
    #[inline]
    pub fn has_items(&self) -> bool {
        !self.items.is_empty()
    }

    /// Returns `true` if this node has at least one child subnode.
    #[inline]
    pub fn has_children(&self) -> bool {
        self.subnodes.iter().any(Option::is_some)
    }

    /// Returns `true` if this node has neither items nor children and can be pruned.
    #[inline]
    pub fn is_prunable(&self) -> bool {
        !(self.has_children() || self.has_items())
    }
}

/// An interior or leaf node stored inside a bintree [`Root`] arena
/// (`geos::index::bintree::Node`).
#[derive(Debug, Clone)]
pub struct Node<T> {
    base: NodeBase<T>,
    interval: Interval,
    centre: f64,
    level: i32,
}

impl<T> Node<T> {
    /// Creates a new [`Node`] for `interval` at power-of-two `level`.
    #[inline]
    pub fn new(interval: Interval, level: i32) -> Self {
        let centre = midpoint(interval.min(), interval.max());
        Self {
            base: NodeBase::new(),
            interval,
            centre,
            level,
        }
    }

    /// Returns the interval covered by this node.
    #[inline]
    pub const fn interval(&self) -> &Interval {
        &self.interval
    }

    /// Returns the midpoint of this node's interval.
    #[inline]
    pub const fn centre(&self) -> f64 {
        self.centre
    }

    /// Returns the power-of-two level of this node.
    #[inline]
    pub const fn level(&self) -> i32 {
        self.level
    }

    /// Returns a shared reference to the underlying [`NodeBase`].
    #[inline]
    pub const fn base(&self) -> &NodeBase<T> {
        &self.base
    }

    /// Returns a mutable reference to the underlying [`NodeBase`].
    #[inline]
    pub fn base_mut(&mut self) -> &mut NodeBase<T> {
        &mut self.base
    }

    /// Returns a slice of items stored directly at this node.
    #[inline]
    pub fn items(&self) -> &[T] {
        self.base.items()
    }

    /// Returns a mutable reference to the items stored directly at this node.
    #[inline]
    pub fn items_mut(&mut self) -> &mut Vec<T> {
        self.base.items_mut()
    }

    /// Returns the two optional child handles.
    #[inline]
    pub const fn subnodes(&self) -> &[Option<NodeId>; 2] {
        self.base.subnodes()
    }

    /// Returns `true` if this node holds at least one item.
    #[inline]
    pub fn has_items(&self) -> bool {
        self.base.has_items()
    }

    /// Returns `true` if this node has at least one child subnode.
    #[inline]
    pub fn has_children(&self) -> bool {
        self.base.has_children()
    }

    /// Returns `true` if this node has neither items nor children and can be pruned.
    #[inline]
    pub fn is_prunable(&self) -> bool {
        self.base.is_prunable()
    }

    /// Returns `true` if `item_interval` overlaps this node's interval.
    #[inline]
    pub fn is_search_match(&self, item_interval: &Interval) -> bool {
        item_interval.overlaps(&self.interval)
    }
}

/// The root node of a [`Bintree`], centred at `0.0` with unbounded extent and
/// owning the safe arena of all descendant [`Node`]s (`geos::index::bintree::Root`).
#[derive(Debug, Clone)]
pub struct Root<T> {
    base: NodeBase<T>,
    nodes: Vec<Option<Node<T>>>,
    free_list: Vec<usize>,
}

impl<T> Default for Root<T> {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl<T> Root<T> {
    const ORIGIN: f64 = 0.0;

    /// Creates an empty [`Root`].
    #[inline]
    pub fn new() -> Self {
        Self {
            base: NodeBase::new(),
            nodes: Vec::new(),
            free_list: Vec::new(),
        }
    }

    /// Returns a shared reference to the root's [`NodeBase`].
    #[inline]
    pub const fn base(&self) -> &NodeBase<T> {
        &self.base
    }

    /// Returns a shared reference to the live [`Node`] for `id`, if present.
    #[inline]
    pub fn get(&self, id: NodeId) -> Option<&Node<T>> {
        self.nodes.get(id.0).and_then(Option::as_ref)
    }

    /// Root always matches any search interval.
    #[inline]
    pub const fn is_search_match(&self, _interval: &Interval) -> bool {
        true
    }

    /// Inserts an item with extent `item_interval` into the tree.
    ///
    /// Returns an error if `item_interval` has non-finite bounds.
    pub fn insert(&mut self, item_interval: &Interval, item: T) -> GeosResult<()> {
        if !item_interval.is_finite() {
            return Err(GeosError::illegal_argument(
                "Non-finite interval bounds passed to index insert",
            ));
        }

        let index = NodeBase::<T>::get_subnode_index(item_interval, Self::ORIGIN);
        // If index is -1, item_interval contains the origin.
        if index == -1 {
            self.base.add(item);
            return Ok(());
        }

        let idx = index as usize;
        let existing = self.base.subnodes[idx];

        let needs_expand = match existing {
            None => true,
            Some(node_id) => !self.node(node_id).interval.contains(item_interval),
        };

        if needs_expand {
            let mut expand_int = *item_interval;
            if let Some(old_id) = existing {
                expand_int.expand_to_include(&self.node(old_id).interval);
            }
            let key = Key::new(&expand_int);
            if !key.interval().is_finite() || !key.interval().contains(&expand_int) {
                // Unrepresentably large finite interval (exceeds 2^1023): store at root.
                self.base.add(item);
                return Ok(());
            }

            self.base.subnodes[idx] = None;
            let larger_id = self.alloc_node(Node::new(*key.interval(), key.level()));
            if let Some(old_id) = existing {
                self.insert_node(larger_id, old_id);
            }
            self.base.subnodes[idx] = Some(larger_id);
        }

        let tree_id = self.base.subnodes[idx].expect("subnode was just initialized");
        self.insert_contained(tree_id, item_interval, item);
        Ok(())
    }

    /// Removes a single item matching `item_interval` and `item` from the tree,
    /// pruning any subtrees that become empty.
    pub fn remove(&mut self, item_interval: &Interval, item: &T) -> bool
    where
        T: PartialEq,
    {
        for root_idx in 0..2 {
            let Some(sub_id) = self.base.subnodes[root_idx] else {
                continue;
            };
            if self.remove_in_subtree(sub_id, item_interval, item) {
                if self.node(sub_id).is_prunable() {
                    self.base.subnodes[root_idx] = None;
                    self.free_node(sub_id);
                }
                return true;
            }
        }

        if let Some(pos) = self.base.items.iter().position(|it| it == item) {
            self.base.items.remove(pos);
            true
        } else {
            false
        }
    }

    /// Appends references to all items stored in the tree into `result_items`
    /// in pre-order.
    pub fn add_all_items<'a>(&'a self, result_items: &mut Vec<&'a T>) {
        result_items.extend(self.base.items.iter());

        let mut stack: Vec<NodeId> = Vec::new();
        for id in self.base.subnodes.iter().rev().flatten() {
            stack.push(*id);
        }

        while let Some(curr_id) = stack.pop() {
            let node = self.node(curr_id);
            result_items.extend(node.base.items.iter());
            for child_id in node.base.subnodes.iter().rev().flatten() {
                stack.push(*child_id);
            }
        }
    }

    /// Appends references to all items in nodes overlapping `interval` into
    /// `result_items` in pre-order.
    pub fn add_all_items_from_overlapping<'a>(
        &'a self,
        interval: &Interval,
        result_items: &mut Vec<&'a T>,
    ) {
        result_items.extend(self.base.items.iter());

        let mut stack: Vec<NodeId> = Vec::new();
        for id in self.base.subnodes.iter().rev().flatten() {
            stack.push(*id);
        }

        while let Some(curr_id) = stack.pop() {
            let node = self.node(curr_id);
            if !node.is_search_match(interval) {
                continue;
            }
            result_items.extend(node.base.items.iter());
            for child_id in node.base.subnodes.iter().rev().flatten() {
                stack.push(*child_id);
            }
        }
    }

    /// Visits all items in nodes overlapping `interval` in pre-order.
    pub fn visit(&self, interval: &Interval, visitor: &mut dyn ItemVisitor<T>) {
        for item in &self.base.items {
            visitor.visit_item(item);
        }

        let mut stack: Vec<NodeId> = Vec::new();
        for id in self.base.subnodes.iter().rev().flatten() {
            stack.push(*id);
        }

        while let Some(curr_id) = stack.pop() {
            let node = self.node(curr_id);
            if !node.is_search_match(interval) {
                continue;
            }
            for item in &node.base.items {
                visitor.visit_item(item);
            }
            for child_id in node.base.subnodes.iter().rev().flatten() {
                stack.push(*child_id);
            }
        }
    }

    /// Returns the number of levels in the tree (an empty tree has depth `1`).
    pub fn depth(&self) -> usize {
        let mut max_depth = 1_usize;
        let mut stack: Vec<(NodeId, usize)> = Vec::new();
        for id in self.base.subnodes.iter().flatten() {
            stack.push((*id, 2));
        }

        while let Some((curr_id, d)) = stack.pop() {
            if d > max_depth {
                max_depth = d;
            }
            let node = self.node(curr_id);
            for child_id in node.base.subnodes.iter().flatten() {
                stack.push((*child_id, d + 1));
            }
        }
        max_depth
    }

    /// Returns the total number of items in the tree.
    pub fn size(&self) -> usize {
        let mut total = self.base.items.len();
        let mut stack: Vec<NodeId> = self.base.subnodes.iter().flatten().copied().collect();
        while let Some(curr_id) = stack.pop() {
            let node = self.node(curr_id);
            total += node.base.items.len();
            for child_id in node.base.subnodes.iter().flatten() {
                stack.push(*child_id);
            }
        }
        total
    }

    /// Returns the total number of nodes in the tree, including the root.
    pub fn node_size(&self) -> usize {
        let mut count = 1_usize;
        let mut stack: Vec<NodeId> = self.base.subnodes.iter().flatten().copied().collect();
        while let Some(curr_id) = stack.pop() {
            count += 1;
            let node = self.node(curr_id);
            for child_id in node.base.subnodes.iter().flatten() {
                stack.push(*child_id);
            }
        }
        count
    }

    #[inline]
    fn node(&self, id: NodeId) -> &Node<T> {
        self.nodes[id.0]
            .as_ref()
            .expect("dangling bintree NodeId in arena")
    }

    #[inline]
    fn node_mut(&mut self, id: NodeId) -> &mut Node<T> {
        self.nodes[id.0]
            .as_mut()
            .expect("dangling bintree NodeId in arena")
    }

    fn alloc_node(&mut self, node: Node<T>) -> NodeId {
        if let Some(slot) = self.free_list.pop() {
            debug_assert!(self.nodes[slot].is_none());
            self.nodes[slot] = Some(node);
            NodeId(slot)
        } else {
            let slot = self.nodes.len();
            self.nodes.push(Some(node));
            NodeId(slot)
        }
    }

    fn free_node(&mut self, id: NodeId) {
        if self.nodes[id.0].take().is_some() {
            self.free_list.push(id.0);
        }
    }

    fn free_subtree(&mut self, root_id: NodeId) {
        let mut stack = vec![root_id];
        while let Some(id) = stack.pop() {
            if let Some(node) = self.nodes[id.0].take() {
                for child_id in node.base.subnodes.into_iter().flatten() {
                    stack.push(child_id);
                }
                self.free_list.push(id.0);
            }
        }
    }

    fn create_subnode(&mut self, parent_id: NodeId, index: usize) -> NodeId {
        let (interval, centre, level) = {
            let p = self.node(parent_id);
            (p.interval, p.centre, p.level)
        };
        let (min, max) = match index {
            0 => (interval.min(), centre),
            1 => (centre, interval.max()),
            _ => unreachable!("bintree subnode index out of range"),
        };
        let sub_int = Interval::new(min, max);
        self.alloc_node(Node::new(sub_int, level - 1))
    }

    fn get_or_create_subnode(&mut self, parent_id: NodeId, index: usize) -> NodeId {
        if let Some(existing) = self.node(parent_id).base.subnodes[index] {
            return existing;
        }
        let child_id = self.create_subnode(parent_id, index);
        self.node_mut(parent_id).base.subnodes[index] = Some(child_id);
        child_id
    }

    fn insert_node(&mut self, mut parent_id: NodeId, node_id: NodeId) {
        let node_interval = self.node(node_id).interval;
        let node_level = self.node(node_id).level;

        loop {
            let (parent_centre, parent_level) = {
                let p = self.node(parent_id);
                debug_assert!(p.interval.contains(&node_interval));
                (p.centre, p.level)
            };
            let index = NodeBase::<T>::get_subnode_index(&node_interval, parent_centre);
            debug_assert!(index >= 0);
            if index < 0 {
                break;
            }
            let idx = index as usize;

            if node_level == parent_level - 1 {
                if let Some(old_id) = self.node_mut(parent_id).base.subnodes[idx].replace(node_id) {
                    self.free_subtree(old_id);
                }
                break;
            } else if parent_level <= node_level {
                // Defensive guard against degenerate floating-point levels.
                break;
            } else {
                let child_id = self.create_subnode(parent_id, idx);
                if let Some(old_id) = self.node_mut(parent_id).base.subnodes[idx].replace(child_id)
                {
                    self.free_subtree(old_id);
                }
                parent_id = child_id;
            }
        }
    }

    fn insert_contained(&mut self, tree_id: NodeId, item_interval: &Interval, item: T) {
        debug_assert!(self.node(tree_id).interval.contains(item_interval));

        let is_zero_area = IntervalSize::is_zero_width(item_interval.min(), item_interval.max());
        let target_id = if is_zero_area {
            self.find_node(tree_id, item_interval)
        } else {
            self.get_or_create_node(tree_id, item_interval)
        };
        self.node_mut(target_id).base.add(item);
    }

    fn get_or_create_node(&mut self, mut curr_id: NodeId, search_interval: &Interval) -> NodeId {
        loop {
            let (curr_interval, centre) = {
                let n = self.node(curr_id);
                (n.interval, n.centre)
            };
            let subnode_index = NodeBase::<T>::get_subnode_index(search_interval, centre);
            if subnode_index != -1 {
                let child_id = self.get_or_create_subnode(curr_id, subnode_index as usize);
                if self.node(child_id).interval == curr_interval {
                    // Float precision limit reached; cannot subdivide further.
                    return child_id;
                }
                curr_id = child_id;
            } else {
                return curr_id;
            }
        }
    }

    fn find_node(&self, mut curr_id: NodeId, search_interval: &Interval) -> NodeId {
        loop {
            let node = self.node(curr_id);
            let subnode_index = NodeBase::<T>::get_subnode_index(search_interval, node.centre);
            if subnode_index == -1 {
                return curr_id;
            }
            if let Some(child_id) = node.base.subnodes[subnode_index as usize] {
                curr_id = child_id;
            } else {
                return curr_id;
            }
        }
    }

    fn remove_in_subtree(&mut self, root_sub_id: NodeId, item_interval: &Interval, item: &T) -> bool
    where
        T: PartialEq,
    {
        if !self.node(root_sub_id).is_search_match(item_interval) {
            return false;
        }

        let mut stack: Vec<(NodeId, usize)> = vec![(root_sub_id, 0)];

        while let Some((curr_id, mut next_child)) = stack.pop() {
            let mut descended = false;
            while next_child < 2 {
                let child_idx = next_child;
                next_child += 1;
                if let Some(child_id) = self.node(curr_id).base.subnodes[child_idx] {
                    if self.node(child_id).is_search_match(item_interval) {
                        stack.push((curr_id, next_child));
                        stack.push((child_id, 0));
                        descended = true;
                        break;
                    }
                }
            }
            if descended {
                continue;
            }

            let found_here = {
                let items = &mut self.node_mut(curr_id).base.items;
                if let Some(pos) = items.iter().position(|it| it == item) {
                    items.remove(pos);
                    true
                } else {
                    false
                }
            };

            if found_here {
                let mut child_prunable = self.node(curr_id).is_prunable();
                while child_prunable {
                    let Some((parent_id, next_i)) = stack.pop() else {
                        break;
                    };
                    let child_idx = next_i - 1;
                    if let Some(pruned_id) =
                        self.node_mut(parent_id).base.subnodes[child_idx].take()
                    {
                        self.free_node(pruned_id);
                    }
                    child_prunable = self.node(parent_id).is_prunable();
                }
                return true;
            }
        }

        false
    }
}

/// Safe arena-indexed 1-dimensional Binary Interval Tree
/// (`geos::index::bintree::Bintree`).
///
/// A 1D analogue of [`crate::index::quadtree::Quadtree`] supporting dynamic interval
/// insertion, range/point queries, and removal without requiring upfront extent
/// bounds.
#[derive(Debug, Clone)]
pub struct Bintree<T> {
    root: Root<T>,
    min_extent: f64,
}

impl<T> Default for Bintree<T> {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl<T> Bintree<T> {
    /// Ensures that `item_interval` has a non-zero width, padding zero-width
    /// intervals using `min_extent` (matching GEOS `Bintree::ensureExtent`).
    pub fn ensure_extent(item_interval: &Interval, min_extent: f64) -> Interval {
        let mut min = item_interval.min();
        let mut max = item_interval.max();

        // Has a non-zero extent.
        if min != max {
            return *item_interval;
        }

        // Pad extent (preserving exact GEOS/JTS formula).
        min -= min_extent / 2.0;
        max = min + min_extent / 2.0;
        Interval::new(min, max)
    }

    /// Creates an empty [`Bintree`].
    #[inline]
    pub fn new() -> Self {
        Self {
            root: Root::new(),
            min_extent: 1.0,
        }
    }

    /// Returns the number of levels in the tree.
    #[inline]
    pub fn depth(&self) -> usize {
        self.root.depth()
    }

    /// Returns the total number of items in the tree.
    #[inline]
    pub fn size(&self) -> usize {
        self.root.size()
    }

    /// Returns `true` if the tree contains no items.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.size() == 0
    }

    /// Returns the total number of nodes in the tree, including the root.
    #[inline]
    pub fn node_size(&self) -> usize {
        self.root.node_size()
    }

    /// Returns a shared reference to the underlying [`Root`].
    #[inline]
    pub const fn root(&self) -> &Root<T> {
        &self.root
    }

    /// Inserts `item` with extent `item_interval`, returning an error if
    /// `item_interval` has non-finite bounds.
    pub fn try_insert(&mut self, item_interval: &Interval, item: T) -> GeosResult<()> {
        if !item_interval.is_finite() {
            return Err(GeosError::illegal_argument(
                "Non-finite interval bounds passed to index insert",
            ));
        }
        self.collect_stats(item_interval);
        let insert_interval = Self::ensure_extent(item_interval, self.min_extent);
        self.root.insert(&insert_interval, item)
    }

    /// Inserts `item` with extent `item_interval`.
    ///
    /// Non-finite intervals are safely ignored without panicking; use
    /// [`Self::try_insert`] to receive a [`GeosResult`] error instead.
    #[inline]
    pub fn insert(&mut self, item_interval: &Interval, item: T) {
        let _ = self.try_insert(item_interval, item);
    }

    /// Returns references to all items stored in the tree.
    pub fn query_all(&self) -> Vec<&T> {
        let mut found_items = Vec::new();
        self.root.add_all_items(&mut found_items);
        found_items
    }

    /// Queries the tree for candidate items overlapping the point `x`.
    pub fn query_point(&self, x: f64) -> Vec<&T> {
        let interval = Interval::new(x, x);
        self.query_to_vec(&interval)
    }

    /// Queries the tree and appends references to candidate items overlapping
    /// `interval` into `found_items`.
    #[inline]
    pub fn query<'a>(&'a self, interval: &Interval, found_items: &mut Vec<&'a T>) {
        self.root
            .add_all_items_from_overlapping(interval, found_items);
    }

    /// Convenience wrapper around [`Self::query`] returning a newly allocated vector.
    #[inline]
    pub fn query_to_vec<'a>(&'a self, interval: &Interval) -> Vec<&'a T> {
        let mut found_items = Vec::new();
        self.query(interval, &mut found_items);
        found_items
    }

    /// Queries the tree and invokes `visitor` on each candidate item overlapping
    /// `interval`.
    #[inline]
    pub fn query_visitor(&self, interval: &Interval, visitor: &mut dyn ItemVisitor<T>) {
        self.root.visit(interval, visitor);
    }

    /// Convenience wrapper around [`Self::query_visitor`] accepting a closure.
    #[inline]
    pub fn query_with<F>(&self, interval: &Interval, f: F)
    where
        F: FnMut(&T),
    {
        let mut visitor = FnItemVisitor::new(f);
        self.root.visit(interval, &mut visitor);
    }

    /// Removes a single item matching `item_interval` and `item` from the tree.
    ///
    /// Returns `true` if the item was found and removed.
    pub fn remove(&mut self, item_interval: &Interval, item: &T) -> bool
    where
        T: PartialEq,
    {
        let pos_interval = Self::ensure_extent(item_interval, self.min_extent);
        self.root.remove(&pos_interval, item)
    }

    fn collect_stats(&mut self, interval: &Interval) {
        let del = interval.width();
        if del < self.min_extent && del > 0.0 {
            self.min_extent = del;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interval_operations() {
        let mut iv = Interval::new(10.0, 2.0);
        assert_eq!(iv.min(), 2.0);
        assert_eq!(iv.max(), 10.0);
        assert_eq!(iv.width(), 8.0);
        assert!(iv.contains_point(2.0));
        assert!(iv.contains_point(6.0));
        assert!(iv.contains_point(10.0));
        assert!(!iv.contains_point(1.9));
        assert!(iv.contains(&Interval::new(3.0, 9.0)));
        assert!(!iv.contains(&Interval::new(1.0, 9.0)));
        assert!(iv.overlaps(&Interval::new(10.0, 12.0)));
        assert!(!iv.overlaps(&Interval::new(10.1, 12.0)));
        assert!(!iv.overlaps(&Interval::new(-5.0, 1.9)));

        iv.expand_to_include(&Interval::new(-3.0, 15.0));
        assert_eq!(iv, Interval::new(-3.0, 15.0));
        assert_eq!(format!("{iv}"), "[-3, 15]");
    }

    #[test]
    fn key_power_of_two_containment() {
        let intervals = [
            Interval::new(1.0, 2.0),
            Interval::new(1.5, 2.5),
            Interval::new(-5.2, -4.8),
            Interval::new(100.0, 100.01),
        ];
        for iv in &intervals {
            let key = Key::new(iv);
            assert!(key.interval().contains(iv));
            assert_eq!(key.interval().width(), (key.level() as f64).exp2());
            assert_eq!(key.point(), key.interval().min());
        }
    }

    #[test]
    fn bintree_insert_query_remove_and_pruning() {
        let mut bt = Bintree::new();
        assert_eq!(bt.size(), 0);
        assert!(bt.is_empty());
        assert_eq!(bt.depth(), 1);
        assert_eq!(bt.node_size(), 1);

        assert!(bt.try_insert(&Interval::new(f64::NAN, 1.0), 999).is_err());
        assert!(bt
            .try_insert(&Interval::new(0.0, f64::INFINITY), 999)
            .is_err());

        let items = vec![
            (Interval::new(1.0, 2.0), 1),
            (Interval::new(10.0, 12.0), 2),
            (Interval::new(-8.0, -5.0), 3),
            (Interval::new(-1.0, 1.0), 4), // contains origin
            (Interval::new(5.0, 5.0), 5),  // point interval
            (Interval::new(0.0, 0.0), 6),  // origin point
        ];

        for (iv, id) in &items {
            bt.try_insert(iv, *id).unwrap();
        }
        assert_eq!(bt.size(), items.len());
        assert!(bt.depth() > 1);
        assert_eq!(bt.query_all().len(), items.len());

        // Point queries find exact point items
        assert!(bt.query_point(5.0).contains(&&5));
        assert!(bt.query_point(0.0).contains(&&4));
        assert!(bt.query_point(0.0).contains(&&6));

        for (iv, id) in &items {
            assert!(bt.query_to_vec(iv).contains(&id));
        }

        // Remove all items and verify complete pruning back to root
        for (iv, id) in &items {
            assert!(bt.remove(iv, id));
            assert!(!bt.remove(iv, id));
        }
        assert_eq!(bt.size(), 0);
        assert!(bt.is_empty());
        assert_eq!(bt.depth(), 1);
        assert_eq!(bt.node_size(), 1);
        assert!(bt.query_all().is_empty());
    }

    #[test]
    fn bintree_matches_brute_force_primary_filter() {
        let mut seed: u64 = 0xCAFE_BABE_DEAD_BEEF;
        let mut next_f64 = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((seed >> 33) as f64) / (u32::MAX as f64) * 200.0 - 100.0
        };

        let mut bt = Bintree::new();
        let mut intervals = Vec::new();
        for i in 0..400 {
            let a = next_f64();
            let w = (next_f64() + 100.0) * 0.05;
            let iv = Interval::new(a, a + w);
            bt.insert(&iv, i);
            intervals.push((iv, i));
        }

        for _ in 0..50 {
            let x = next_f64();
            let q = Interval::new(x, x + 12.0);
            let candidates = bt.query_to_vec(&q);

            let mut visited = Vec::new();
            bt.query_with(&q, |&id| visited.push(id));
            assert_eq!(candidates.iter().map(|&&v| v).collect::<Vec<_>>(), visited);

            let mut filtered: Vec<usize> = candidates
                .into_iter()
                .copied()
                .filter(|&id| intervals[id].0.overlaps(&q))
                .collect();
            filtered.sort_unstable();

            let mut expected: Vec<usize> = intervals
                .iter()
                .filter(|(iv, _)| iv.overlaps(&q))
                .map(|(_, id)| *id)
                .collect();
            expected.sort_unstable();

            assert_eq!(filtered, expected);
        }
    }

    #[test]
    fn bintree_extreme_scales() {
        let mut bt = Bintree::new();
        bt.try_insert(&Interval::new(1e-100, 2e-100), 1).unwrap();
        bt.try_insert(&Interval::new(1e100, 2e100), 2).unwrap();
        bt.try_insert(&Interval::new(1e20, 1e20), 3).unwrap();
        bt.try_insert(&Interval::new(1e307, 1e308), 4).unwrap();

        assert_eq!(bt.size(), 4);
        assert!(bt.query_point(1.5e-100).contains(&&1));
        assert!(bt.query_point(1.5e100).contains(&&2));
        assert!(bt.query_point(1e20).contains(&&3));
        assert!(bt.query_point(5e307).contains(&&4));
    }

    #[test]
    fn bintree_remove_point_after_min_extent_shrinks() {
        let mut bt = Bintree::new();
        let pt = Interval::new(5.0, 5.0);
        bt.insert(&pt, "pt");
        bt.insert(&Interval::new(0.0, 0.01), "tiny");
        assert_eq!(bt.size(), 2);

        assert!(bt.remove(&pt, &"pt"));
        assert_eq!(bt.size(), 1);
        assert_eq!(bt.query_all(), vec![&"tiny"]);
    }
}
