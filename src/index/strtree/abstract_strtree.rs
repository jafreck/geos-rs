//! Safe arena-indexed `AbstractSTRtree`, `AbstractNode`, `ItemBoundable`, and
//! `ItemsTree` matching GEOS 3.15.1 (`AbstractNode.h`, `Boundable.h`,
//! `ItemBoundable.h`, `AbstractSTRtree.h/cpp`).

use crate::core::{GeosError, GeosResult};

use crate::index::spatial_index::{FnItemVisitor, ItemVisitor};
use crate::index::strtree::distance::cmp_f64;

/// Arena handle identifying an internal [`AbstractNode`] inside an
/// [`AbstractSTRtree`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct NodeId(pub usize);

/// Arena handle identifying a leaf [`ItemBoundable`] inside an
/// [`AbstractSTRtree`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct ItemId(pub usize);

/// Arena handle identifying either an internal [`AbstractNode`] or a leaf
/// [`ItemBoundable`] (`geos::index::strtree::Boundable*`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BoundableId {
    /// An internal (composite) tree node.
    Node(NodeId),
    /// A leaf item entry.
    Item(ItemId),
}

impl BoundableId {
    /// Returns `true` if this handle refers to a leaf item (`Boundable::isLeaf`).
    #[inline]
    pub const fn is_leaf(self) -> bool {
        matches!(self, Self::Item(_))
    }

    /// Returns `true` if this handle refers to an internal composite node.
    #[inline]
    pub const fn is_node(self) -> bool {
        matches!(self, Self::Node(_))
    }
}

/// Bounds interface required by [`AbstractSTRtree`] subclasses
/// (`Envelope` for `STRtree`, `Interval` for `SIRtree`).
pub trait StrBounds: Clone {
    /// Tests whether two bounds intersect (`AbstractSTRtree::IntersectsOp`).
    fn intersects(a: &Self, b: &Self) -> bool;

    /// Expands `target` in place to enclose `other`.
    fn expand_to_include(target: &mut Self, other: &Self);

    /// Primary sort key used by [`AbstractSTRtree::sort_boundables_y`] (Y centre
    /// for 2D envelopes, interval centre for 1D intervals).
    fn sort_key_y(bounds: &Self) -> f64;

    /// Returns `true` if `bounds` represents an empty/null extent.
    #[inline]
    fn is_null(_bounds: &Self) -> bool {
        false
    }
}

/// Leaf wrapper pairing spatial bounds with a stored item
/// (`geos::index::strtree::ItemBoundable`).
#[derive(Debug, Clone)]
pub struct ItemBoundable<T, B> {
    bounds: B,
    item: T,
    removed: bool,
}

impl<T, B> ItemBoundable<T, B> {
    /// Creates a new leaf `ItemBoundable`.
    #[inline]
    pub const fn new(bounds: B, item: T) -> Self {
        Self {
            bounds,
            item,
            removed: false,
        }
    }

    /// Always returns `true` (`ItemBoundable::isLeaf`).
    #[inline]
    pub const fn is_leaf(&self) -> bool {
        true
    }

    /// Returns the spatial bounds of this item (`ItemBoundable::getBounds`).
    #[inline]
    pub const fn bounds(&self) -> &B {
        &self.bounds
    }

    /// Returns a reference to the stored item (`ItemBoundable::getItem`).
    #[inline]
    pub const fn item(&self) -> &T {
        &self.item
    }

    /// Returns `true` if this item has been removed from the tree.
    #[inline]
    pub const fn is_removed(&self) -> bool {
        self.removed
    }
}

/// An internal node of an [`AbstractSTRtree`] (`geos::index::strtree::AbstractNode`).
///
/// Level `0` denotes a parent of leaf items, `1` a parent of level-0 nodes, and
/// so on; the root has the highest level.
#[derive(Debug, Clone)]
pub struct AbstractNode<B> {
    level: i32,
    children: Vec<BoundableId>,
    bounds: Option<B>,
}

impl<B: StrBounds> AbstractNode<B> {
    /// Constructs an `AbstractNode` at `level` with initial child capacity.
    #[inline]
    pub fn new(level: i32, capacity: usize) -> Self {
        Self {
            level,
            children: Vec::with_capacity(capacity),
            bounds: None,
        }
    }

    /// Returns the level of this node (`0` for leaf parent, highest for root).
    #[inline]
    pub const fn level(&self) -> i32 {
        self.level
    }

    /// Always returns `false` (`AbstractNode::isLeaf`).
    #[inline]
    pub const fn is_leaf(&self) -> bool {
        false
    }

    /// Returns the arena handles of this node's children
    /// (`AbstractNode::getChildBoundables`).
    #[inline]
    pub fn child_boundables(&self) -> &[BoundableId] {
        &self.children
    }

    /// Returns the cached bounds enclosing all children, or `None` if empty or
    /// not yet computed (`AbstractNode::getBounds`).
    #[inline]
    pub const fn bounds(&self) -> Option<&B> {
        self.bounds.as_ref()
    }

    /// Appends a child boundable to this node (`AbstractNode::addChildBoundable`).
    #[inline]
    pub fn add_child_boundable(&mut self, child: BoundableId) {
        debug_assert!(self.bounds.is_none());
        self.children.push(child);
    }

    /// Returns the number of direct children in this node.
    #[inline]
    pub fn len(&self) -> usize {
        self.children.len()
    }

    /// Returns `true` if this node has no children.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.children.is_empty()
    }
}

/// Nested tree structure of cloned items mirroring C++ `ItemsList` / `ItemsListItem`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum ItemsTree<T> {
    /// A single leaf item.
    Item(T),
    /// A subtree containing child items or nested subtrees.
    List(Vec<ItemsTree<T>>),
}

/// Borrowed nested tree structure of item references mirroring C++ `ItemsList`.
#[derive(Debug, PartialEq, Eq)]
pub enum ItemsTreeRef<'a, T> {
    /// A borrowed leaf item.
    Item(&'a T),
    /// A subtree containing borrowed child items or nested subtrees.
    List(Vec<ItemsTreeRef<'a, T>>),
}

/// Safe arena-indexed base implementation for packed R-trees (`STRtree` and
/// `SIRtree`), porting `geos::index::strtree::AbstractSTRtree`.
#[derive(Debug, Clone)]
pub struct AbstractSTRtree<T, B: StrBounds> {
    built: bool,
    node_capacity: usize,
    items: Vec<ItemBoundable<T, B>>,
    nodes: Vec<AbstractNode<B>>,
    root: Option<NodeId>,
    active_items: usize,
}

impl<T, B: StrBounds> AbstractSTRtree<T, B> {
    /// Default maximum number of children per node (`10` in GEOS).
    pub const DEFAULT_NODE_CAPACITY: usize = 10;

    /// Constructs an `AbstractSTRtree` with the default node capacity (`10`).
    #[inline]
    pub fn new() -> Self {
        Self {
            built: false,
            node_capacity: Self::DEFAULT_NODE_CAPACITY,
            items: Vec::new(),
            nodes: Vec::new(),
            root: None,
            active_items: 0,
        }
    }

    /// Constructs an `AbstractSTRtree` with the specified `node_capacity`
    /// (must be at least `2`).
    pub fn with_capacity(node_capacity: usize) -> GeosResult<Self> {
        if node_capacity < 2 {
            return Err(GeosError::illegal_argument(
                "AbstractSTRtree node capacity must be >= 2",
            ));
        }
        Ok(Self {
            built: false,
            node_capacity,
            items: Vec::new(),
            nodes: Vec::new(),
            root: None,
            active_items: 0,
        })
    }

    /// Returns the maximum number of children each node may hold.
    #[inline]
    pub const fn node_capacity(&self) -> usize {
        self.node_capacity
    }

    /// Returns `true` if the tree hierarchy has been constructed.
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

    /// Returns the root [`NodeId`] if the tree has been built.
    #[inline]
    pub const fn root_id(&self) -> Option<NodeId> {
        self.root
    }

    /// Returns a reference to the internal node at `id`.
    #[inline]
    pub fn node(&self, id: NodeId) -> &AbstractNode<B> {
        &self.nodes[id.0]
    }

    /// Returns a reference to the leaf item boundable at `id`.
    #[inline]
    pub fn item_boundable(&self, id: ItemId) -> &ItemBoundable<T, B> {
        &self.items[id.0]
    }

    /// Returns the spatial bounds of any [`BoundableId`], or `None` for an
    /// empty internal node.
    #[inline]
    pub fn boundable_bounds(&self, id: BoundableId) -> Option<&B> {
        match id {
            BoundableId::Node(nid) => self.nodes[nid.0].bounds(),
            BoundableId::Item(iid) => Some(self.items[iid.0].bounds()),
        }
    }

    /// Allocates a new internal node at `level` inside the node arena.
    pub fn create_node(&mut self, level: i32) -> NodeId {
        let id = NodeId(self.nodes.len());
        self.nodes
            .push(AbstractNode::new(level, self.node_capacity));
        id
    }

    /// Appends `child` to node `parent_id`.
    #[inline]
    pub fn add_child_boundable(&mut self, parent_id: NodeId, child: BoundableId) {
        self.nodes[parent_id.0].add_child_boundable(child);
    }

    /// Computes and caches the bounding box of `node_id` from its children.
    pub fn compute_node_bounds(&mut self, node_id: NodeId) {
        let children_len = self.nodes[node_id.0].children.len();
        if children_len == 0 {
            self.nodes[node_id.0].bounds = None;
            return;
        }
        let mut combined: Option<B> = None;
        for idx in 0..children_len {
            let child = self.nodes[node_id.0].children[idx];
            if let Some(child_bounds) = self.boundable_bounds(child).cloned() {
                match &mut combined {
                    None => combined = Some(child_bounds),
                    Some(acc) => B::expand_to_include(acc, &child_bounds),
                }
            }
        }
        self.nodes[node_id.0].bounds = combined;
    }

    /// Inserts an item with the given `bounds` before the tree is built.
    ///
    /// # Panics
    /// Panics if called after [`Self::build`] (matching C++ `assert(!built)`).
    pub fn insert(&mut self, bounds: B, item: T) {
        assert!(
            !self.built,
            "Cannot insert items into an STR packed R-tree after it has been built"
        );
        self.items.push(ItemBoundable::new(bounds, item));
        self.active_items += 1;
    }

    /// Fallible version of [`Self::insert`] returning an error instead of
    /// panicking if the tree is already built.
    pub fn try_insert(&mut self, bounds: B, item: T) -> GeosResult<()> {
        if self.built {
            return Err(GeosError::illegal_argument(
                "Cannot insert items into an STR packed R-tree after it has been built",
            ));
        }
        self.items.push(ItemBoundable::new(bounds, item));
        self.active_items += 1;
        Ok(())
    }

    /// Sorts `input` boundables by [`StrBounds::sort_key_y`].
    pub fn sort_boundables_y(&self, input: &[BoundableId]) -> Vec<BoundableId> {
        let mut output = input.to_vec();
        output.sort_by(|&a, &b| {
            let ka = self
                .boundable_bounds(a)
                .map_or(f64::NAN, |bnd| B::sort_key_y(bnd));
            let kb = self
                .boundable_bounds(b)
                .map_or(f64::NAN, |bnd| B::sort_key_y(bnd));
            cmp_f64(ka, kb)
        });
        output
    }

    /// Default parent-boundable grouping: sorts `child_boundables` by
    /// [`StrBounds::sort_key_y`] and packs consecutive runs of size
    /// `node_capacity` into parent nodes at `new_level`.
    pub fn create_parent_boundables(
        &mut self,
        child_boundables: &[BoundableId],
        new_level: i32,
    ) -> Vec<BoundableId> {
        debug_assert!(!child_boundables.is_empty());
        let sorted = self.sort_boundables_y(child_boundables);
        let mut parents = Vec::with_capacity(sorted.len().div_ceil(self.node_capacity));
        let mut current = self.create_node(new_level);
        parents.push(BoundableId::Node(current));

        for child in sorted {
            if self.nodes[current.0].len() == self.node_capacity {
                self.compute_node_bounds(current);
                current = self.create_node(new_level);
                parents.push(BoundableId::Node(current));
            }
            self.nodes[current.0].add_child_boundable(child);
        }
        self.compute_node_bounds(current);
        parents
    }

    /// Builds the tree using the default 1D Y-sorted parent creation strategy.
    pub fn build(&mut self) {
        self.build_with(|tree, children, new_level| {
            tree.create_parent_boundables(children, new_level)
        });
    }

    /// Builds the tree using a custom parent-creation function (used by
    /// `STRtree` for 2D vertical-slice packing and `SIRtree` for 1D interval
    /// packing).
    pub fn build_with<F>(&mut self, mut create_parents: F)
    where
        F: FnMut(&mut Self, &[BoundableId], i32) -> Vec<BoundableId>,
    {
        if self.built {
            return;
        }
        if self.items.is_empty() {
            let empty_root = self.create_node(0);
            self.root = Some(empty_root);
            self.built = true;
            return;
        }

        let mut current_level_boundables: Vec<BoundableId> = (0..self.items.len())
            .map(|i| BoundableId::Item(ItemId(i)))
            .collect();
        let mut level = -1;

        loop {
            let next_level = level + 1;
            let parents = create_parents(self, &current_level_boundables, next_level);
            if parents.len() == 1 {
                if let BoundableId::Node(root_id) = parents[0] {
                    self.root = Some(root_id);
                    break;
                }
            }
            current_level_boundables = parents;
            level = next_level;
        }
        self.built = true;
    }

    /// Queries the built tree without requiring `&mut self`, appending matches
    /// to `matches`. If the tree is not yet built, performs a linear scan.
    pub fn query_built<'a>(&'a self, search_bounds: &B, matches: &mut Vec<&'a T>) {
        if self.active_items == 0 {
            return;
        }
        if !self.built {
            for ib in &self.items {
                if !ib.removed && B::intersects(&ib.bounds, search_bounds) {
                    matches.push(&ib.item);
                }
            }
            return;
        }
        if let Some(root_id) = self.root {
            if let Some(root_bounds) = self.nodes[root_id.0].bounds() {
                if B::intersects(root_bounds, search_bounds) {
                    self.query_node_vec(search_bounds, root_id, matches);
                }
            }
        }
    }

    /// Queries the built tree without requiring `&mut self`, invoking `visitor`
    /// for every matching item.
    pub fn query_built_visitor(&self, search_bounds: &B, visitor: &mut dyn ItemVisitor<T>) {
        if self.active_items == 0 {
            return;
        }
        if !self.built {
            for ib in &self.items {
                if !ib.removed && B::intersects(&ib.bounds, search_bounds) {
                    visitor.visit_item(&ib.item);
                }
            }
            return;
        }
        if let Some(root_id) = self.root {
            if let Some(root_bounds) = self.nodes[root_id.0].bounds() {
                if B::intersects(root_bounds, search_bounds) {
                    self.query_node_visitor(search_bounds, root_id, visitor);
                }
            }
        }
    }

    /// Builds the tree if necessary and appends references to all items whose
    /// bounds intersect `search_bounds` into `matches`.
    pub fn query<'a>(&'a mut self, search_bounds: &B, matches: &mut Vec<&'a T>) {
        if !self.built {
            self.build();
        }
        self.query_built(search_bounds, matches);
    }

    /// Builds the tree if necessary and returns a `Vec` of matching item
    /// references.
    pub fn query_to_vec<'a>(&'a mut self, search_bounds: &B) -> Vec<&'a T> {
        let mut matches = Vec::new();
        self.query(search_bounds, &mut matches);
        matches
    }

    /// Builds the tree if necessary and visits all matching items.
    pub fn query_visitor(&mut self, search_bounds: &B, visitor: &mut dyn ItemVisitor<T>) {
        if !self.built {
            self.build();
        }
        self.query_built_visitor(search_bounds, visitor);
    }

    /// Builds the tree if necessary and invokes closure `f` for each matching
    /// item.
    pub fn query_with<F: FnMut(&T)>(&mut self, search_bounds: &B, f: F) {
        let mut visitor = FnItemVisitor::new(f);
        self.query_visitor(search_bounds, &mut visitor);
    }

    fn query_node_vec<'a>(&'a self, search_bounds: &B, node_id: NodeId, matches: &mut Vec<&'a T>) {
        for &child in &self.nodes[node_id.0].children {
            match child {
                BoundableId::Item(iid) => {
                    let ib = &self.items[iid.0];
                    if !ib.removed && B::intersects(&ib.bounds, search_bounds) {
                        matches.push(&ib.item);
                    }
                }
                BoundableId::Node(nid) => {
                    if let Some(child_bounds) = self.nodes[nid.0].bounds() {
                        if B::intersects(child_bounds, search_bounds) {
                            self.query_node_vec(search_bounds, nid, matches);
                        }
                    }
                }
            }
        }
    }

    fn query_node_visitor(
        &self,
        search_bounds: &B,
        node_id: NodeId,
        visitor: &mut dyn ItemVisitor<T>,
    ) {
        for &child in &self.nodes[node_id.0].children {
            match child {
                BoundableId::Item(iid) => {
                    let ib = &self.items[iid.0];
                    if !ib.removed && B::intersects(&ib.bounds, search_bounds) {
                        visitor.visit_item(&ib.item);
                    }
                }
                BoundableId::Node(nid) => {
                    if let Some(child_bounds) = self.nodes[nid.0].bounds() {
                        if B::intersects(child_bounds, search_bounds) {
                            self.query_node_visitor(search_bounds, nid, visitor);
                        }
                    }
                }
            }
        }
    }

    /// Removes a single item matching `search_bounds` and predicate `matches`
    /// from an already-built tree.
    pub fn remove_by_built<F: FnMut(&T) -> bool>(
        &mut self,
        search_bounds: &B,
        mut matches: F,
    ) -> bool {
        if self.active_items == 0 {
            return false;
        }
        let Some(root_id) = self.root else {
            return false;
        };
        let intersects_root = self.nodes[root_id.0]
            .bounds()
            .is_some_and(|rb| B::intersects(rb, search_bounds));
        if !intersects_root {
            return false;
        }
        self.remove_from_node_by(search_bounds, root_id, &mut matches)
    }

    /// Removes a single item matching `search_bounds` and `item` from an
    /// already-built tree (caller ensures [`Self::build`] or [`Self::build_with`]
    /// has been invoked).
    pub fn remove_built(&mut self, search_bounds: &B, item: &T) -> bool
    where
        T: PartialEq,
    {
        self.remove_by_built(search_bounds, |candidate| candidate == item)
    }

    /// Builds the tree if necessary and removes a single item matching
    /// `search_bounds` and predicate `matches`.
    pub fn remove_by<F: FnMut(&T) -> bool>(&mut self, search_bounds: &B, matches: F) -> bool {
        if !self.built {
            self.build();
        }
        self.remove_by_built(search_bounds, matches)
    }

    /// Builds the tree if necessary and removes a single item matching
    /// `search_bounds` and `item`.
    pub fn remove(&mut self, search_bounds: &B, item: &T) -> bool
    where
        T: PartialEq,
    {
        if !self.built {
            self.build();
        }
        self.remove_built(search_bounds, item)
    }

    fn remove_from_node_by<F: FnMut(&T) -> bool>(
        &mut self,
        search_bounds: &B,
        node_id: NodeId,
        matches: &mut F,
    ) -> bool {
        if self.remove_item_from_node_by(node_id, matches) {
            return true;
        }

        let num_children = self.nodes[node_id.0].children.len();
        for idx in 0..num_children {
            let child = self.nodes[node_id.0].children[idx];
            if let BoundableId::Node(child_nid) = child {
                let intersects = self.nodes[child_nid.0]
                    .bounds()
                    .is_some_and(|cb| B::intersects(cb, search_bounds));
                if !intersects {
                    continue;
                }
                if self.remove_from_node_by(search_bounds, child_nid, matches) {
                    if self.nodes[child_nid.0].children.is_empty() {
                        self.nodes[node_id.0].children.remove(idx);
                    }
                    return true;
                }
            }
        }
        false
    }

    fn remove_item_from_node_by<F: FnMut(&T) -> bool>(
        &mut self,
        node_id: NodeId,
        matches: &mut F,
    ) -> bool {
        // Match C++ AbstractSTRtree::removeItem: scan children and remove the
        // matching leaf child.
        let mut child_to_remove: Option<(usize, ItemId)> = None;
        for (idx, &child) in self.nodes[node_id.0].children.iter().enumerate() {
            if let BoundableId::Item(iid) = child {
                let ib = &self.items[iid.0];
                if !ib.removed && matches(&ib.item) {
                    child_to_remove = Some((idx, iid));
                }
            }
        }
        if let Some((idx, iid)) = child_to_remove {
            self.nodes[node_id.0].children.remove(idx);
            self.items[iid.0].removed = true;
            self.active_items = self.active_items.saturating_sub(1);
            true
        } else {
            false
        }
    }

    /// Visits all active items inserted so far without building the tree
    /// (`AbstractSTRtree::iterate`).
    pub fn iterate(&self, visitor: &mut dyn ItemVisitor<T>) {
        for ib in &self.items {
            if !ib.removed {
                visitor.visit_item(&ib.item);
            }
        }
    }

    /// Closure convenience wrapper around [`Self::iterate`].
    pub fn iterate_with<F: FnMut(&T)>(&self, f: F) {
        let mut visitor = FnItemVisitor::new(f);
        self.iterate(&mut visitor);
    }

    /// Collects all boundables at `level` (`-1` for leaf items, `>= 0` for
    /// internal nodes) in a built tree.
    pub fn boundables_at_level_built(&self, level: i32) -> Vec<BoundableId> {
        let mut out = Vec::new();
        if let Some(root_id) = self.root {
            self.collect_boundables_at_level(level, root_id, &mut out);
        }
        out
    }

    /// Builds the tree if necessary and returns all boundables at `level`
    /// (`-1` for leaf items, `>= 0` for internal nodes).
    pub fn boundables_at_level(&mut self, level: i32) -> Vec<BoundableId> {
        if !self.built {
            self.build();
        }
        self.boundables_at_level_built(level)
    }

    fn collect_boundables_at_level(
        &self,
        level: i32,
        top: NodeId,
        boundables: &mut Vec<BoundableId>,
    ) {
        debug_assert!(level > -2);
        let node = &self.nodes[top.0];
        if node.level == level {
            boundables.push(BoundableId::Node(top));
            return;
        }
        for &child in &node.children {
            match child {
                BoundableId::Item(_) => {
                    if level == -1 {
                        boundables.push(child);
                    }
                }
                BoundableId::Node(child_nid) => {
                    self.collect_boundables_at_level(level, child_nid, boundables);
                }
            }
        }
    }

    /// Returns the nested item hierarchy of a built tree (`AbstractSTRtree::itemsTree`).
    pub fn items_tree_built(&self) -> ItemsTreeRef<'_, T> {
        let Some(root_id) = self.root else {
            return ItemsTreeRef::List(Vec::new());
        };
        self.items_tree_node(root_id)
            .unwrap_or_else(|| ItemsTreeRef::List(Vec::new()))
    }

    /// Builds the tree if necessary and returns the nested item hierarchy.
    pub fn items_tree(&mut self) -> ItemsTreeRef<'_, T> {
        if !self.built {
            self.build();
        }
        self.items_tree_built()
    }

    /// Builds the tree if necessary and returns an owned clone of the nested
    /// item hierarchy.
    pub fn items_tree_cloned(&mut self) -> ItemsTree<T>
    where
        T: Clone,
    {
        fn clone_ref<T: Clone>(node: &ItemsTreeRef<'_, T>) -> ItemsTree<T> {
            match node {
                ItemsTreeRef::Item(v) => ItemsTree::Item((*v).clone()),
                ItemsTreeRef::List(list) => ItemsTree::List(list.iter().map(clone_ref).collect()),
            }
        }
        clone_ref(&self.items_tree())
    }

    fn items_tree_node(&self, node_id: NodeId) -> Option<ItemsTreeRef<'_, T>> {
        let mut children = Vec::new();
        for &child in &self.nodes[node_id.0].children {
            match child {
                BoundableId::Item(iid) => {
                    let ib = &self.items[iid.0];
                    if !ib.removed {
                        children.push(ItemsTreeRef::Item(&ib.item));
                    }
                }
                BoundableId::Node(nid) => {
                    if let Some(sub) = self.items_tree_node(nid) {
                        children.push(sub);
                    }
                }
            }
        }
        if children.is_empty() {
            None
        } else {
            Some(ItemsTreeRef::List(children))
        }
    }
}

impl<T, B: StrBounds> Default for AbstractSTRtree<T, B> {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::index::strtree::sirtree::Interval;

    #[test]
    fn abstract_strtree_capacity_validation() {
        assert!(AbstractSTRtree::<i32, Interval>::with_capacity(0).is_err());
        assert!(AbstractSTRtree::<i32, Interval>::with_capacity(1).is_err());
        let tree = AbstractSTRtree::<i32, Interval>::with_capacity(2).unwrap();
        assert_eq!(tree.node_capacity(), 2);
        assert!(!tree.is_built());
        assert!(tree.is_empty());
    }

    #[test]
    fn abstract_strtree_build_query_remove_and_items_tree() {
        let mut tree = AbstractSTRtree::<usize, Interval>::with_capacity(3).unwrap();
        for i in 0..10 {
            let start = (i * 2) as f64;
            tree.insert(Interval::new(start, start + 1.5), i);
        }

        // iterate does not build the tree
        let mut visited = Vec::new();
        tree.iterate_with(|&v| visited.push(v));
        assert!(!tree.is_built());
        assert_eq!(visited.len(), 10);

        let hits: Vec<usize> = tree
            .query_to_vec(&Interval::new(3.0, 7.0))
            .into_iter()
            .copied()
            .collect();
        assert!(tree.is_built());
        assert_eq!(hits, vec![1, 2, 3]);

        // Inserting after build returns error via try_insert
        assert!(tree.try_insert(Interval::new(0.0, 1.0), 99).is_err());

        // boundables_at_level(-1) returns all leaf items
        assert_eq!(tree.boundables_at_level(-1).len(), 10);
        assert_eq!(tree.boundables_at_level(0).len(), 4); // ceil(10/3) = 4

        // Remove an item and verify query & iterate reflect removal
        assert!(tree.remove(&Interval::new(4.0, 5.5), &2));
        assert!(!tree.remove(&Interval::new(4.0, 5.5), &2));
        assert_eq!(tree.len(), 9);

        let hits_after: Vec<usize> = tree
            .query_to_vec(&Interval::new(3.0, 7.0))
            .into_iter()
            .copied()
            .collect();
        assert_eq!(hits_after, vec![1, 3]);

        let mut remaining = Vec::new();
        tree.iterate_with(|&v| remaining.push(v));
        assert_eq!(remaining.len(), 9);
        assert!(!remaining.contains(&2));

        // items_tree omits removed item
        let owned = tree.items_tree_cloned();
        fn count_items<T>(t: &ItemsTree<T>) -> usize {
            match t {
                ItemsTree::Item(_) => 1,
                ItemsTree::List(v) => v.iter().map(count_items).sum(),
            }
        }
        assert_eq!(count_items(&owned), 9);
    }

    #[test]
    fn abstract_strtree_empty_operations() {
        let mut tree = AbstractSTRtree::<i32, Interval>::new();
        assert!(tree.query_to_vec(&Interval::new(0.0, 10.0)).is_empty());
        assert!(tree.is_built());
        assert!(!tree.remove(&Interval::new(0.0, 10.0), &1));
        assert_eq!(tree.items_tree_cloned(), ItemsTree::List(Vec::new()));
    }
}
