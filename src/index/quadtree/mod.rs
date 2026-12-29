//! Safe arena-indexed MX-CIF Quadtree matching GEOS 3.15.1
//! (`include/geos/index/quadtree/{IntervalSize.h,Key.h,NodeBase.h,Node.h,Root.h,Quadtree.h}`,
//! `src/index/quadtree/{IntervalSize.cpp,Key.cpp,NodeBase.cpp,Node.cpp,Root.cpp,Quadtree.cpp}`).

use std::fmt;

use crate::core::{Coordinate, Envelope, GeosError, GeosResult};

use crate::index::spatial_index::{FnItemVisitor, ItemVisitor, SpatialIndex};

/// Pure IEEE-754 binary exponent extraction matching C/C++ `std::frexp(x, &exp)`.
///
/// For any finite non-zero `x`, returns `exp` such that `x = m * 2^exp` with
/// `0.5 <= |m| < 1.0`. For `±0.0`, returns `0`.
#[inline]
pub(crate) fn frexp_exp(x: f64) -> i32 {
    if x == 0.0 {
        return 0;
    }
    let bits = x.to_bits();
    let biased_exp = ((bits >> 52) & 0x7ff) as i32;
    if biased_exp == 0 {
        // Subnormal: value = mantissa * 2^(-1074)
        let mantissa = bits & ((1_u64 << 52) - 1);
        let highest_bit = 63 - mantissa.leading_zeros() as i32;
        highest_bit - 1073
    } else if biased_exp == 0x7ff {
        // Infinity or NaN
        if (bits & ((1_u64 << 52) - 1)) == 0 {
            1025
        } else {
            0
        }
    } else {
        // Normal: value = 1.frac * 2^(biased_exp - 1023) = (0.5 + frac/2) * 2^(biased_exp - 1022)
        biased_exp - 1022
    }
}

/// Overflow-safe midpoint matching `(a + b) / 2.0` on all normal and subnormal values.
#[inline]
pub(crate) fn midpoint(a: f64, b: f64) -> f64 {
    let sum = a + b;
    if sum.is_finite() {
        sum / 2.0
    } else {
        a * 0.5 + b * 0.5
    }
}

/// Provides a test for whether an interval is so small it should be considered
/// zero-width for tree subdivision (`geos::index::quadtree::IntervalSize`).
pub struct IntervalSize;

impl IntervalSize {
    /// Minimum binary exponent below which a scaled interval is treated as zero width.
    pub const MIN_BINARY_EXPONENT: i32 = -50;

    /// Computes whether `[min, max]` is effectively zero width relative to its
    /// location so that midpoint subdivision would lose precision.
    #[inline]
    pub fn is_zero_width(min: f64, max: f64) -> bool {
        let width = max - min;
        if width == 0.0 {
            return true;
        }
        let max_abs = min.abs().max(max.abs());
        let scaled_interval = width / max_abs;
        if !scaled_interval.is_finite() {
            return false;
        }
        let level = frexp_exp(scaled_interval) - 1;
        level <= Self::MIN_BINARY_EXPONENT
    }
}

/// Unique power-of-two aligned square identifier for a node in a [`Quadtree`]
/// (`geos::index::quadtree::Key`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Key {
    pt: Coordinate,
    level: i32,
    env: Envelope,
}

impl Key {
    /// Computes the initial quad level for `env`.
    #[inline]
    pub fn compute_quad_level(env: &Envelope) -> i32 {
        let dx = env.width();
        let dy = env.height();
        let d_max = if dx > dy { dx } else { dy };
        frexp_exp(d_max)
    }

    /// Computes a [`Key`] containing `item_env`.
    pub fn new(item_env: &Envelope) -> Self {
        let mut key = Self {
            pt: Coordinate::new(0.0, 0.0),
            level: 0,
            env: Envelope::NULL,
        };
        key.compute_key(item_env);
        key
    }

    /// Returns the lower-left corner point of this key's quad.
    #[inline]
    pub const fn point(&self) -> &Coordinate {
        &self.pt
    }

    /// Returns the power-of-two level of this key.
    #[inline]
    pub const fn level(&self) -> i32 {
        self.level
    }

    /// Returns the power-of-two square envelope represented by this key.
    #[inline]
    pub const fn envelope(&self) -> &Envelope {
        &self.env
    }

    /// Returns the centre coordinate of this key's envelope.
    #[inline]
    pub fn centre(&self) -> Coordinate {
        Coordinate::new(
            midpoint(self.env.min_x(), self.env.max_x()),
            midpoint(self.env.min_y(), self.env.max_y()),
        )
    }

    /// Recomputes this key to be the smallest power-of-two aligned square
    /// envelope containing `item_env`.
    pub fn compute_key(&mut self, item_env: &Envelope) {
        self.level = Self::compute_quad_level(item_env);
        self.env.init();
        self.compute_key_at_level(self.level, item_env);
        while !self.env.contains(item_env) && self.level < 1023 {
            self.level += 1;
            self.compute_key_at_level(self.level, item_env);
        }
    }

    fn compute_key_at_level(&mut self, level: i32, item_env: &Envelope) {
        let quad_size = (level as f64).exp2();
        self.pt.x = (item_env.min_x() / quad_size).floor() * quad_size;
        self.pt.y = (item_env.min_y() / quad_size).floor() * quad_size;
        self.env.init_xy(
            self.pt.x,
            self.pt.x + quad_size,
            self.pt.y,
            self.pt.y + quad_size,
        );
    }
}

/// Arena handle identifying a [`Node`] inside a quadtree [`Root`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct NodeId(usize);

impl NodeId {
    /// Returns the underlying arena slot index.
    #[inline]
    pub const fn index(self) -> usize {
        self.0
    }
}

/// Base storage shared by [`Root`] and interior [`Node`]s in a [`Quadtree`]
/// (`geos::index::quadtree::NodeBase`).
///
/// Subquads are numbered as:
/// ```text
///  2 | 3
///  --+--
///  0 | 1
/// ```
#[derive(Debug, Clone)]
pub struct NodeBase<T> {
    items: Vec<T>,
    subnodes: [Option<NodeId>; 4],
}

impl<T> Default for NodeBase<T> {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl<T> NodeBase<T> {
    /// Returns the subquad index (`0..=3`) wholly containing `env` relative to
    /// `centre`, or `-1` if `env` crosses either axis through `centre`.
    #[inline]
    pub fn get_subnode_index(env: &Envelope, centre: &Coordinate) -> i32 {
        let mut subnode_index = -1;
        if env.min_x() >= centre.x {
            if env.min_y() >= centre.y {
                subnode_index = 3;
            }
            if env.max_y() <= centre.y {
                subnode_index = 1;
            }
        }
        if env.max_x() <= centre.x {
            if env.min_y() >= centre.y {
                subnode_index = 2;
            }
            if env.max_y() <= centre.y {
                subnode_index = 0;
            }
        }
        subnode_index
    }

    /// Creates an empty [`NodeBase`] with no items and no subnodes.
    #[inline]
    pub fn new() -> Self {
        Self {
            items: Vec::new(),
            subnodes: [None; 4],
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

    /// Returns the four optional child handles.
    #[inline]
    pub const fn subnodes(&self) -> &[Option<NodeId>; 4] {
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

/// An interior or leaf quad node stored inside a [`Root`] arena
/// (`geos::index::quadtree::Node`).
#[derive(Debug, Clone)]
pub struct Node<T> {
    base: NodeBase<T>,
    env: Envelope,
    centre: Coordinate,
    level: i32,
}

impl<T> Node<T> {
    /// Creates a new quad [`Node`] for `env` at power-of-two `level`.
    #[inline]
    pub fn new(env: Envelope, level: i32) -> Self {
        let centre = Coordinate::new(
            midpoint(env.min_x(), env.max_x()),
            midpoint(env.min_y(), env.max_y()),
        );
        Self {
            base: NodeBase::new(),
            env,
            centre,
            level,
        }
    }

    /// Returns the square envelope owned by this node.
    #[inline]
    pub const fn envelope(&self) -> &Envelope {
        &self.env
    }

    /// Returns the centre coordinate of this node's envelope.
    #[inline]
    pub const fn centre(&self) -> &Coordinate {
        &self.centre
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

    /// Returns the four optional child handles.
    #[inline]
    pub const fn subnodes(&self) -> &[Option<NodeId>; 4] {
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

    /// Returns `true` if this node's envelope intersects `search_env`.
    #[inline]
    pub fn is_search_match(&self, search_env: &Envelope) -> bool {
        self.env.intersects(search_env)
    }
}

/// The root of a [`Quadtree`], centred at `(0, 0)` with unbounded extent and
/// owning the safe arena of all descendant [`Node`]s (`geos::index::quadtree::Root`).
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
    const ORIGIN: Coordinate = Coordinate::new(0.0, 0.0);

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

    /// Root always matches any search envelope.
    #[inline]
    pub const fn is_search_match(&self, _search_env: &Envelope) -> bool {
        true
    }

    /// Inserts an item with bounding envelope `item_env` into the tree.
    ///
    /// Returns an error if `item_env` has non-finite (including null/NaN) bounds,
    /// matching GEOS `Root::insert`.
    pub fn insert(&mut self, item_env: &Envelope, item: T) -> GeosResult<()> {
        if !item_env.is_finite() {
            return Err(GeosError::illegal_argument(
                "Non-finite envelope bounds passed to index insert",
            ));
        }

        let index = NodeBase::<T>::get_subnode_index(item_env, &Self::ORIGIN);
        // If index is -1, item_env crosses the X or Y axis.
        if index == -1 {
            self.base.add(item);
            return Ok(());
        }

        let idx = index as usize;
        let existing = self.base.subnodes[idx];

        // If the subquad does not exist or does not contain item_env,
        // expand the tree upward to contain item_env.
        let needs_expand = match existing {
            None => true,
            Some(node_id) => !self.node(node_id).env.contains(item_env),
        };

        if needs_expand {
            let mut expand_env = *item_env;
            if let Some(old_id) = existing {
                expand_env.expand_to_include_envelope(&self.node(old_id).env);
            }
            let key = Key::new(&expand_env);
            if !key.envelope().is_finite() || !key.envelope().contains(&expand_env) {
                // Unrepresentably large finite extent (exceeds 2^1023): store at root.
                self.base.add(item);
                return Ok(());
            }

            self.base.subnodes[idx] = None;
            let larger_id = self.alloc_node(Node::new(*key.envelope(), key.level()));
            if let Some(old_id) = existing {
                self.insert_node(larger_id, old_id);
            }
            self.base.subnodes[idx] = Some(larger_id);
        }

        let tree_id = self.base.subnodes[idx].expect("subnode was just initialized");
        self.insert_contained(tree_id, item_env, item);
        Ok(())
    }

    /// Removes a single item matching `item_env` and `item` from the tree,
    /// pruning any subtrees that become empty.
    pub fn remove(&mut self, item_env: &Envelope, item: &T) -> bool
    where
        T: PartialEq,
    {
        for root_idx in 0..4 {
            let Some(sub_id) = self.base.subnodes[root_idx] else {
                continue;
            };
            if self.remove_in_subtree(sub_id, item_env, item) {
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

    /// Appends references to all items in the tree into `result_items` in pre-order.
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

    /// Appends references to all items in nodes overlapping `search_env` into
    /// `result_items` in pre-order.
    pub fn add_all_items_from_overlapping<'a>(
        &'a self,
        search_env: &Envelope,
        result_items: &mut Vec<&'a T>,
    ) {
        result_items.extend(self.base.items.iter());

        let mut stack: Vec<NodeId> = Vec::new();
        for id in self.base.subnodes.iter().rev().flatten() {
            stack.push(*id);
        }

        while let Some(curr_id) = stack.pop() {
            let node = self.node(curr_id);
            if !node.is_search_match(search_env) {
                continue;
            }
            result_items.extend(node.base.items.iter());
            for child_id in node.base.subnodes.iter().rev().flatten() {
                stack.push(*child_id);
            }
        }
    }

    /// Visits all items in nodes overlapping `search_env` in pre-order.
    pub fn visit(&self, search_env: &Envelope, visitor: &mut dyn ItemVisitor<T>) {
        for item in &self.base.items {
            visitor.visit_item(item);
        }

        let mut stack: Vec<NodeId> = Vec::new();
        for id in self.base.subnodes.iter().rev().flatten() {
            stack.push(*id);
        }

        while let Some(curr_id) = stack.pop() {
            let node = self.node(curr_id);
            if !node.is_search_match(search_env) {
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

    /// Returns the total number of items stored in the tree.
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
    pub fn node_count(&self) -> usize {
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
            .expect("dangling quadtree NodeId in arena")
    }

    #[inline]
    fn node_mut(&mut self, id: NodeId) -> &mut Node<T> {
        self.nodes[id.0]
            .as_mut()
            .expect("dangling quadtree NodeId in arena")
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
        let (env, centre, level) = {
            let p = self.node(parent_id);
            (p.env, p.centre, p.level)
        };
        let (minx, maxx, miny, maxy) = match index {
            0 => (env.min_x(), centre.x, env.min_y(), centre.y),
            1 => (centre.x, env.max_x(), env.min_y(), centre.y),
            2 => (env.min_x(), centre.x, centre.y, env.max_y()),
            3 => (centre.x, env.max_x(), centre.y, env.max_y()),
            _ => unreachable!("quadtree subnode index out of range"),
        };
        let sq_env = Envelope::from_xy(minx, maxx, miny, maxy);
        self.alloc_node(Node::new(sq_env, level - 1))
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
        let node_env = self.node(node_id).env;
        let node_level = self.node(node_id).level;

        loop {
            let (parent_centre, parent_level) = {
                let p = self.node(parent_id);
                debug_assert!(p.env.contains(&node_env));
                (p.centre, p.level)
            };
            let index = NodeBase::<T>::get_subnode_index(&node_env, &parent_centre);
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

    fn insert_contained(&mut self, tree_id: NodeId, item_env: &Envelope, item: T) {
        debug_assert!(self.node(tree_id).env.contains(item_env));

        // Do NOT create a new quad for zero-width extents - this would lead to
        // infinite subdivision. Instead find the smallest existing quad.
        let is_zero_x = IntervalSize::is_zero_width(item_env.min_x(), item_env.max_x());
        let is_zero_y = IntervalSize::is_zero_width(item_env.min_y(), item_env.max_y());

        let target_id = if is_zero_x || is_zero_y {
            self.find_node(tree_id, item_env)
        } else {
            self.get_or_create_node(tree_id, item_env)
        };

        self.node_mut(target_id).base.add(item);
    }

    fn get_or_create_node(&mut self, mut curr_id: NodeId, search_env: &Envelope) -> NodeId {
        loop {
            let (curr_env, centre) = {
                let n = self.node(curr_id);
                (n.env, n.centre)
            };
            let subnode_index = NodeBase::<T>::get_subnode_index(search_env, &centre);
            if subnode_index != -1 {
                let child_id = self.get_or_create_subnode(curr_id, subnode_index as usize);
                if self.node(child_id).env == curr_env {
                    // Float precision limit reached; cannot subdivide further.
                    return child_id;
                }
                curr_id = child_id;
            } else {
                return curr_id;
            }
        }
    }

    fn find_node(&self, mut curr_id: NodeId, search_env: &Envelope) -> NodeId {
        loop {
            let node = self.node(curr_id);
            let subnode_index = NodeBase::<T>::get_subnode_index(search_env, &node.centre);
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

    /// Iterative depth-first post-order removal matching GEOS `NodeBase::remove`,
    /// pruning any subnodes that become empty along the path back to `root_sub_id`.
    fn remove_in_subtree(&mut self, root_sub_id: NodeId, item_env: &Envelope, item: &T) -> bool
    where
        T: PartialEq,
    {
        if !self.node(root_sub_id).is_search_match(item_env) {
            return false;
        }

        let mut stack: Vec<(NodeId, usize)> = vec![(root_sub_id, 0)];

        while let Some((curr_id, mut next_child)) = stack.pop() {
            let mut descended = false;
            while next_child < 4 {
                let child_idx = next_child;
                next_child += 1;
                if let Some(child_id) = self.node(curr_id).base.subnodes[child_idx] {
                    if self.node(child_id).is_search_match(item_env) {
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

            // Not found in any child subnode; search items stored at curr_id.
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
                // Unwind ancestors and prune any child that became empty.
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

    fn fmt_node_base(&self, f: &mut fmt::Formatter<'_>, base: &NodeBase<T>) -> fmt::Result {
        writeln!(f, "ITEMS:{}", base.items.len())?;
        for (i, sub) in base.subnodes.iter().enumerate() {
            write!(f, "subnode[{i}] ")?;
            match sub {
                None => writeln!(f, "NULL")?,
                Some(child_id) => {
                    self.fmt_node(f, *child_id)?;
                    writeln!(f)?;
                }
            }
        }
        Ok(())
    }

    fn fmt_node(&self, f: &mut fmt::Formatter<'_>, id: NodeId) -> fmt::Result {
        let node = self.node(id);
        write!(f, "L{} {} Ctr[{}] ", node.level, node.env, node.centre)?;
        self.fmt_node_base(f, &node.base)
    }
}

impl<T> fmt::Display for Root<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.fmt_node_base(f, &self.base)
    }
}

/// Safe arena-indexed MX-CIF Quadtree for 2D rectangles
/// (`geos::index::quadtree::Quadtree`).
///
/// Provides a primary filter for range rectangle queries; returned items are all
/// items whose quad envelopes overlap the query rectangle (callers perform any
/// required secondary filtering). The tree automatically expands to accommodate
/// arbitrary finite extents without requiring upfront bounds.
#[derive(Debug, Clone)]
pub struct Quadtree<T> {
    root: Root<T>,
    min_extent: f64,
}

impl<T> Default for Quadtree<T> {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl<T> Quadtree<T> {
    /// Ensures that `item_env` has non-zero extents, padding zero-width X
    /// and/or Y extents using `min_extent` (matching GEOS `Quadtree::ensureExtent`).
    pub fn ensure_extent(item_env: &Envelope, min_extent: f64) -> Envelope {
        let mut minx = item_env.min_x();
        let mut maxx = item_env.max_x();
        let mut miny = item_env.min_y();
        let mut maxy = item_env.max_y();

        // Has a non-zero extent in both axes.
        if minx != maxx && miny != maxy {
            return *item_env;
        }

        // Pad one or both extents (preserving exact GEOS/JTS formula).
        if minx == maxx {
            minx -= min_extent / 2.0;
            maxx = minx + min_extent / 2.0;
        }
        if miny == maxy {
            miny -= min_extent / 2.0;
            maxy = miny + min_extent / 2.0;
        }
        Envelope::from_xy(minx, maxx, miny, maxy)
    }

    /// Constructs an empty [`Quadtree`].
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

    /// Returns the number of items in the tree.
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
    pub fn node_count(&self) -> usize {
        self.root.node_count()
    }

    /// Returns a shared reference to the underlying [`Root`].
    #[inline]
    pub const fn root(&self) -> &Root<T> {
        &self.root
    }

    /// Inserts `item` with bounding envelope `item_env`, returning an error if
    /// `item_env` has non-finite bounds.
    pub fn try_insert(&mut self, item_env: &Envelope, item: T) -> GeosResult<()> {
        if !item_env.is_finite() {
            return Err(GeosError::illegal_argument(
                "Non-finite envelope bounds passed to index insert",
            ));
        }
        self.collect_stats(item_env);
        let insert_env = Self::ensure_extent(item_env, self.min_extent);
        self.root.insert(&insert_env, item)
    }

    /// Inserts `item` with bounding envelope `item_env`.
    ///
    /// Non-finite envelopes are safely ignored without panicking; use
    /// [`Self::try_insert`] to receive a [`GeosResult`] error instead.
    #[inline]
    pub fn insert(&mut self, item_env: &Envelope, item: T) {
        let _ = self.try_insert(item_env, item);
    }

    /// Queries the tree and appends references to candidate items overlapping
    /// `search_env` into `found_items`.
    #[inline]
    pub fn query<'a>(&'a self, search_env: &Envelope, found_items: &mut Vec<&'a T>) {
        self.root
            .add_all_items_from_overlapping(search_env, found_items);
    }

    /// Convenience wrapper around [`Self::query`] returning a newly allocated vector.
    #[inline]
    pub fn query_to_vec<'a>(&'a self, search_env: &Envelope) -> Vec<&'a T> {
        let mut found_items = Vec::new();
        self.query(search_env, &mut found_items);
        found_items
    }

    /// Queries the tree and invokes `visitor` on each candidate item overlapping
    /// `search_env`.
    #[inline]
    pub fn query_visitor(&self, search_env: &Envelope, visitor: &mut dyn ItemVisitor<T>) {
        self.root.visit(search_env, visitor);
    }

    /// Convenience wrapper around [`Self::query_visitor`] accepting a closure.
    #[inline]
    pub fn query_with<F>(&self, search_env: &Envelope, f: F)
    where
        F: FnMut(&T),
    {
        let mut visitor = FnItemVisitor::new(f);
        self.root.visit(search_env, &mut visitor);
    }

    /// Returns references to all items stored in the tree.
    pub fn query_all(&self) -> Vec<&T> {
        let mut found_items = Vec::new();
        self.root.add_all_items(&mut found_items);
        found_items
    }

    /// Removes a single item matching `item_env` and `item` from the tree.
    ///
    /// Returns `true` if the item was found and removed.
    pub fn remove(&mut self, item_env: &Envelope, item: &T) -> bool
    where
        T: PartialEq,
    {
        let pos_env = Self::ensure_extent(item_env, self.min_extent);
        self.root.remove(&pos_env, item)
    }

    fn collect_stats(&mut self, item_env: &Envelope) {
        let del_x = item_env.width();
        if del_x < self.min_extent && del_x > 0.0 {
            self.min_extent = del_x;
        }
        let del_y = item_env.height();
        if del_y < self.min_extent && del_y > 0.0 {
            self.min_extent = del_y;
        }
    }
}

impl<T> SpatialIndex<T> for Quadtree<T> {
    #[inline]
    fn insert(&mut self, item_env: &Envelope, item: T) {
        Quadtree::insert(self, item_env, item);
    }

    #[inline]
    fn query<'a>(&'a mut self, search_env: &Envelope, matches: &mut Vec<&'a T>) {
        Quadtree::query(self, search_env, matches);
    }

    #[inline]
    fn query_visitor(&mut self, search_env: &Envelope, visitor: &mut dyn ItemVisitor<T>) {
        Quadtree::query_visitor(self, search_env, visitor);
    }

    #[inline]
    fn remove(&mut self, item_env: &Envelope, item: &T) -> bool
    where
        T: PartialEq,
    {
        Quadtree::remove(self, item_env, item)
    }
}

impl<T> fmt::Display for Quadtree<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.root)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn frexp_exp_and_interval_size() {
        assert_eq!(frexp_exp(0.0), 0);
        assert_eq!(frexp_exp(-0.0), 0);
        assert_eq!(frexp_exp(0.5), 0);
        assert_eq!(frexp_exp(1.0), 1);
        assert_eq!(frexp_exp(1.5), 1);
        assert_eq!(frexp_exp(2.0), 2);
        assert_eq!(frexp_exp(-3.0), 2);
        assert_eq!(frexp_exp(f64::MIN_POSITIVE), -1021);
        assert_eq!(frexp_exp(f64::from_bits(1_u64 << 51)), -1022);
        assert_eq!(frexp_exp(f64::from_bits(1)), -1073);

        assert!(IntervalSize::is_zero_width(5.0, 5.0));
        assert!(IntervalSize::is_zero_width(0.0, 0.0));
        assert!(!IntervalSize::is_zero_width(0.0, 1.0));
        assert!(!IntervalSize::is_zero_width(0.0, 1e-300));
        assert!(IntervalSize::is_zero_width(1.0, 1.0 + 2.0_f64.powi(-51)));
        assert!(IntervalSize::is_zero_width(1.0, 1.0 + 2.0_f64.powi(-50)));
        assert!(!IntervalSize::is_zero_width(1.0, 1.0 + 2.0_f64.powi(-48)));
        assert!(!IntervalSize::is_zero_width(-1e308, 1e308));
    }

    #[test]
    fn key_power_of_two_containment() {
        let envs = [
            Envelope::from_xy(1.0, 2.0, 1.0, 2.0),
            Envelope::from_xy(1.5, 2.5, 1.5, 2.5),
            Envelope::from_xy(-2.5, -1.5, -2.5, -1.5),
            Envelope::from_xy(100.0, 100.1, -50.2, -50.0),
            Envelope::from_xy(0.001, 0.002, 0.001, 0.002),
        ];
        for env in &envs {
            let key = Key::new(env);
            assert!(
                key.envelope().contains(env),
                "key {:?} must contain {:?}",
                key.envelope(),
                env
            );
            let side = (key.level() as f64).exp2();
            assert_eq!(key.envelope().width(), side);
            assert_eq!(key.envelope().height(), side);
            assert_eq!(key.point().x, key.envelope().min_x());
            assert_eq!(key.point().y, key.envelope().min_y());
        }
    }

    #[test]
    fn quadtree_insert_query_remove_and_pruning() {
        let mut qt = Quadtree::new();
        assert_eq!(qt.size(), 0);
        assert!(qt.is_empty());
        assert_eq!(qt.depth(), 1);
        assert_eq!(qt.node_count(), 1);

        // Non-finite envelopes are rejected by try_insert
        assert!(qt.try_insert(&Envelope::NULL, 999).is_err());
        assert!(qt
            .try_insert(&Envelope::from_xy(0.0, f64::INFINITY, 0.0, 1.0), 999)
            .is_err());

        // Insert items in all 4 quadrants + straddling origin + zero-width points
        let items = vec![
            (Envelope::from_xy(1.0, 2.0, 1.0, 2.0), 1),
            (Envelope::from_xy(10.0, 12.0, 10.0, 12.0), 2),
            (Envelope::from_xy(-5.0, -3.0, 2.0, 4.0), 3),
            (Envelope::from_xy(-8.0, -6.0, -8.0, -6.0), 4),
            (Envelope::from_xy(3.0, 5.0, -4.0, -2.0), 5),
            (Envelope::from_xy(-1.0, 1.0, -1.0, 1.0), 6), // crosses origin
            (Envelope::from_xy(5.0, 5.0, 5.0, 5.0), 7),   // point
            (Envelope::from_xy(0.0, 0.0, 0.0, 0.0), 8),   // origin point
            (Envelope::from_xy(1.0, 1.0, 2.0, 4.0), 9),   // vertical line
        ];

        for (env, id) in &items {
            qt.try_insert(env, *id).unwrap();
        }
        assert_eq!(qt.size(), items.len());
        assert!(qt.depth() > 1);
        assert_eq!(qt.query_all().len(), items.len());

        // Every exact-intersecting item must appear in primary filter query results
        for (env, id) in &items {
            let candidates = qt.query_to_vec(env);
            assert!(
                candidates.contains(&id),
                "missing item {id} for its own envelope {env:?}"
            );
        }

        // Test through dyn SpatialIndex trait object
        let dyn_idx: &mut dyn SpatialIndex<usize> = &mut qt;
        let mut via_trait = Vec::new();
        dyn_idx.query(&Envelope::from_xy(9.0, 13.0, 9.0, 13.0), &mut via_trait);
        assert!(via_trait.contains(&&2));

        // Remove all items one by one and confirm complete pruning back to root
        for (env, id) in &items {
            assert!(qt.remove(env, id), "failed to remove item {id}");
            assert!(!qt.remove(env, id), "duplicate removal should return false");
        }
        assert_eq!(qt.size(), 0);
        assert!(qt.is_empty());
        assert_eq!(qt.depth(), 1);
        assert_eq!(qt.node_count(), 1);
        assert!(qt.query_all().is_empty());

        // Re-inserting after pruning reuses freed arena slots
        let cap_before = qt.root().nodes.len();
        qt.insert(&Envelope::from_xy(1.0, 2.0, 1.0, 2.0), 42);
        assert_eq!(qt.size(), 1);
        assert!(qt.root().nodes.len() <= cap_before);
    }

    #[test]
    fn quadtree_matches_brute_force_primary_filter() {
        let mut seed: u64 = 0x1234_5678_9ABC_DEF0;
        let mut next_f64 = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((seed >> 33) as f64) / (u32::MAX as f64) * 200.0 - 100.0
        };

        let mut qt = Quadtree::new();
        let mut boxes = Vec::new();
        for i in 0..400 {
            let x = next_f64();
            let y = next_f64();
            let w = (next_f64() + 100.0) * 0.05;
            let h = (next_f64() + 100.0) * 0.05;
            let env = Envelope::from_xy(x, x + w, y, y + h);
            qt.insert(&env, i);
            boxes.push((env, i));
        }

        for _ in 0..50 {
            let x = next_f64();
            let y = next_f64();
            let q = Envelope::from_xy(x, x + 15.0, y, y + 15.0);

            let candidates = qt.query_to_vec(&q);
            let mut visited = Vec::new();
            qt.query_with(&q, |&id| visited.push(id));
            assert_eq!(candidates.iter().map(|&&v| v).collect::<Vec<_>>(), visited);

            // Secondary filter on candidates must exactly match brute force
            let mut filtered: Vec<usize> = candidates
                .into_iter()
                .copied()
                .filter(|&id| boxes[id].0.intersects(&q))
                .collect();
            filtered.sort_unstable();

            let mut expected: Vec<usize> = boxes
                .iter()
                .filter(|(env, _)| env.intersects(&q))
                .map(|(_, id)| *id)
                .collect();
            expected.sort_unstable();

            assert_eq!(filtered, expected);
        }
    }

    #[test]
    fn quadtree_extreme_scales_and_degenerate_envelopes() {
        let mut qt = Quadtree::new();
        // Extreme scale separation (exercises iterative insert_node across hundreds of levels)
        qt.try_insert(&Envelope::from_xy(1e-100, 2e-100, 1e-100, 2e-100), 1)
            .unwrap();
        qt.try_insert(&Envelope::from_xy(1e100, 2e100, 1e100, 2e100), 2)
            .unwrap();
        // Zero-width at large magnitude where ULP > min_extent
        qt.try_insert(&Envelope::from_xy(1e20, 1e20, 1e20, 1e20), 3)
            .unwrap();
        // Huge finite envelope exceeding 2^1023
        qt.try_insert(&Envelope::from_xy(1e307, 1e308, 1e307, 1e308), 4)
            .unwrap();

        assert_eq!(qt.size(), 4);
        assert!(qt
            .query_to_vec(&Envelope::from_xy(1e-100, 2e-100, 1e-100, 2e-100))
            .contains(&&1));
        assert!(qt
            .query_to_vec(&Envelope::from_xy(1e100, 2e100, 1e100, 2e100))
            .contains(&&2));
        assert!(qt
            .query_to_vec(&Envelope::from_xy(1e20, 1e20, 1e20, 1e20))
            .contains(&&3));
        assert!(qt
            .query_to_vec(&Envelope::from_xy(1e307, 1e308, 1e307, 1e308))
            .contains(&&4));
        assert!(!qt.to_string().is_empty());
    }

    #[test]
    fn quadtree_remove_point_after_min_extent_shrinks() {
        let mut qt = Quadtree::new();
        let pt = Envelope::from_xy(5.0, 5.0, 5.0, 5.0);
        // Inserted while min_extent == 1.0 (padded to [4.5, 5.0] x [4.5, 5.0])
        qt.insert(&pt, "pt");
        // Shrink min_extent to 0.01
        qt.insert(&Envelope::from_xy(0.0, 0.01, 0.0, 0.01), "tiny");
        assert_eq!(qt.size(), 2);

        // Removing the point must still succeed even though ensure_extent now pads by 0.005
        assert!(qt.remove(&pt, &"pt"));
        assert_eq!(qt.size(), 1);
        assert_eq!(qt.query_all(), vec![&"tiny"]);
    }
}
