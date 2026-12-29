//! Two-dimensional Sort-Tile-Recursive (STR) packed R-tree (`STRtree`) and
//! branch-and-bound [`BoundablePair`] matching GEOS 3.15.1
//! (`STRtree.h/cpp`, `BoundablePair.h/cpp`).

use std::cmp::Ordering;
use std::collections::BinaryHeap;

use crate::core::{Envelope, GeosError, GeosResult};

use crate::index::spatial_index::{ItemVisitor, SpatialIndex};
use crate::index::strtree::abstract_strtree::{
    AbstractSTRtree, BoundableId, ItemId, ItemsTree, ItemsTreeRef, NodeId, StrBounds,
};
use crate::index::strtree::distance::{
    cmp_f64, EnvelopeUtil, InfallibleDistance, ItemDistance, TryItemDistance,
};

impl StrBounds for Envelope {
    #[inline]
    fn intersects(a: &Self, b: &Self) -> bool {
        a.intersects(b)
    }

    #[inline]
    fn expand_to_include(target: &mut Self, other: &Self) {
        target.expand_to_include_envelope(other);
    }

    #[inline]
    fn sort_key_y(bounds: &Self) -> f64 {
        STRtree::<()>::centre_y(bounds)
    }

    #[inline]
    fn is_null(bounds: &Self) -> bool {
        bounds.is_null()
    }
}

/// Identifies one side of a [`BoundablePair`]: either a boundable in an
/// [`STRtree`] or an external query leaf item.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PairBoundable {
    /// A node or leaf item inside an [`STRtree`].
    Tree(BoundableId),
    /// An external query leaf item (used by single-item nearest-neighbor search).
    QueryLeaf,
}

impl PairBoundable {
    /// Returns `true` if this boundable is a leaf item.
    #[inline]
    pub const fn is_leaf(self) -> bool {
        match self {
            Self::Tree(b) => b.is_leaf(),
            Self::QueryLeaf => true,
        }
    }

    /// Returns `true` if this boundable is a composite internal node.
    #[inline]
    pub const fn is_composite(self) -> bool {
        !self.is_leaf()
    }
}

/// A pair of boundables ordered by minimum distance for branch-and-bound
/// nearest-neighbor search (`geos::index::strtree::BoundablePair`).
///
/// Implements [`Ord`] in reverse distance order so a [`BinaryHeap`] pops the
/// pair with the smallest distance first.
#[derive(Debug, Clone, Copy)]
pub struct BoundablePair {
    boundable1: PairBoundable,
    boundable2: PairBoundable,
    distance: f64,
}

impl BoundablePair {
    /// Constructs a new `BoundablePair` with precomputed lower-bound or exact
    /// distance.
    #[inline]
    pub const fn new(boundable1: PairBoundable, boundable2: PairBoundable, distance: f64) -> Self {
        Self {
            boundable1,
            boundable2,
            distance,
        }
    }

    /// Returns member `0` or `1` (`BoundablePair::getBoundable`).
    #[inline]
    pub const fn boundable(&self, i: usize) -> PairBoundable {
        if i == 0 {
            self.boundable1
        } else {
            self.boundable2
        }
    }

    /// Returns the first boundable in the pair.
    #[inline]
    pub const fn boundable1(&self) -> PairBoundable {
        self.boundable1
    }

    /// Returns the second boundable in the pair.
    #[inline]
    pub const fn boundable2(&self) -> PairBoundable {
        self.boundable2
    }

    /// Returns the exact distance (if both members are leaves) or lower-bound
    /// envelope distance (`BoundablePair::getDistance`).
    #[inline]
    pub const fn distance(&self) -> f64 {
        self.distance
    }

    /// Returns `true` if both members are leaf items (`BoundablePair::isLeaves`).
    #[inline]
    pub const fn is_leaves(&self) -> bool {
        self.boundable1.is_leaf() && self.boundable2.is_leaf()
    }

    /// Returns `true` if `b` is a composite node (`BoundablePair::isComposite`).
    #[inline]
    pub const fn is_composite(b: PairBoundable) -> bool {
        b.is_composite()
    }

    /// Computes the maximum distance between the envelopes of this pair
    /// (`BoundablePair::maximumDistance`).
    #[inline]
    pub fn maximum_distance(env1: &Envelope, env2: &Envelope) -> f64 {
        EnvelopeUtil::maximum_distance(env1, env2)
    }
}

impl PartialEq for BoundablePair {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        cmp_f64(self.distance, other.distance) == Ordering::Equal
    }
}

impl Eq for BoundablePair {}

impl PartialOrd for BoundablePair {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for BoundablePair {
    /// Reversed distance order for min-heap behavior in [`BinaryHeap`].
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        cmp_f64(other.distance, self.distance)
    }
}

/// A query-only 2D R-tree created using the Sort-Tile-Recursive (STR) algorithm
/// (`geos::index::strtree::STRtree`).
#[derive(Debug, Clone)]
pub struct STRtree<T> {
    inner: AbstractSTRtree<T, Envelope>,
}

impl<T> STRtree<T> {
    /// Default maximum number of children per node (`10`).
    pub const DEFAULT_NODE_CAPACITY: usize = AbstractSTRtree::<T, Envelope>::DEFAULT_NODE_CAPACITY;

    /// Constructs an `STRtree` with the default node capacity (`10`).
    #[inline]
    pub fn new() -> Self {
        Self {
            inner: AbstractSTRtree::new(),
        }
    }

    /// Constructs an `STRtree` with the specified `node_capacity` (must be >= 2).
    pub fn with_capacity(node_capacity: usize) -> GeosResult<Self> {
        Ok(Self {
            inner: AbstractSTRtree::with_capacity(node_capacity)?,
        })
    }

    /// Arithmetic mean `(a + b) / 2.0` (`STRtree::avg`).
    #[inline]
    pub fn avg(a: f64, b: f64) -> f64 {
        (a + b) / 2.0
    }

    /// Y midpoint of an envelope (`STRtree::centreY`).
    #[inline]
    pub fn centre_y(e: &Envelope) -> f64 {
        Self::avg(e.min_y(), e.max_y())
    }

    /// X midpoint of an envelope.
    #[inline]
    pub fn centre_x(e: &Envelope) -> f64 {
        Self::avg(e.min_x(), e.max_x())
    }

    /// Returns the maximum number of children per node.
    #[inline]
    pub const fn node_capacity(&self) -> usize {
        self.inner.node_capacity()
    }

    /// Returns `true` if the tree has been built.
    #[inline]
    pub const fn is_built(&self) -> bool {
        self.inner.is_built()
    }

    /// Returns the number of active items in the tree.
    #[inline]
    pub const fn len(&self) -> usize {
        self.inner.len()
    }

    /// Returns `true` if no active items remain in the tree.
    #[inline]
    pub const fn is_empty(&self) -> bool {
        self.inner.is_empty()
    }

    /// Returns the underlying [`AbstractSTRtree`].
    #[inline]
    pub const fn as_abstract(&self) -> &AbstractSTRtree<T, Envelope> {
        &self.inner
    }

    /// Returns the root [`NodeId`] if the tree has been built.
    #[inline]
    pub const fn root_id(&self) -> Option<NodeId> {
        self.inner.root_id()
    }

    /// Builds the 2D STR-tree using vertical slices (sort by X, slice, then
    /// sort each slice by Y and pack into parent nodes of size `node_capacity`).
    pub fn build(&mut self) {
        if self.inner.is_built() {
            return;
        }
        self.inner.build_with(|tree, child_boundables, new_level| {
            Self::create_parent_boundables(tree, child_boundables, new_level)
        });
    }

    fn create_parent_boundables(
        tree: &mut AbstractSTRtree<T, Envelope>,
        child_boundables: &[BoundableId],
        new_level: i32,
    ) -> Vec<BoundableId> {
        debug_assert!(!child_boundables.is_empty());
        let cap = tree.node_capacity();
        let min_leaf_count = (child_boundables.len() as f64 / cap as f64).ceil();
        let slice_count = (min_leaf_count.sqrt().ceil() as usize).max(1);

        let mut sorted_x = child_boundables.to_vec();
        sorted_x.sort_by(|&a, &b| {
            let xa = tree
                .boundable_bounds(a)
                .map_or(f64::NAN, |e| Self::centre_x(e));
            let xb = tree
                .boundable_bounds(b)
                .map_or(f64::NAN, |e| Self::centre_x(e));
            cmp_f64(xa, xb)
        });

        let slice_capacity = (sorted_x.len() as f64 / slice_count as f64).ceil() as usize;
        let mut parent_boundables = Vec::with_capacity(min_leaf_count as usize);

        let mut start = 0;
        let total = sorted_x.len();
        for _ in 0..slice_count {
            if start >= total {
                break;
            }
            let end = (start + slice_capacity).min(total);
            let parents_from_slice =
                tree.create_parent_boundables(&sorted_x[start..end], new_level);
            parent_boundables.extend(parents_from_slice);
            start = end;
        }

        parent_boundables
    }

    /// Inserts an item with envelope `item_env`. Null envelopes are ignored,
    /// matching GEOS `STRtree::insert`.
    #[inline]
    pub fn insert(&mut self, item_env: &Envelope, item: T) {
        if item_env.is_null() {
            return;
        }
        self.inner.insert(*item_env, item);
    }

    /// Fallible version of [`Self::insert`].
    #[inline]
    pub fn try_insert(&mut self, item_env: &Envelope, item: T) -> GeosResult<()> {
        if item_env.is_null() {
            return Ok(());
        }
        self.inner.try_insert(*item_env, item)
    }

    /// Builds if needed and appends matching items into `matches`.
    #[inline]
    pub fn query<'a>(&'a mut self, search_env: &Envelope, matches: &mut Vec<&'a T>) {
        self.build();
        self.inner.query_built(search_env, matches);
    }

    /// Builds if needed and returns matching items in a new `Vec`.
    #[inline]
    pub fn query_to_vec<'a>(&'a mut self, search_env: &Envelope) -> Vec<&'a T> {
        let mut matches = Vec::new();
        self.query(search_env, &mut matches);
        matches
    }

    /// Builds if needed and visits all matching items.
    #[inline]
    pub fn query_visitor(&mut self, search_env: &Envelope, visitor: &mut dyn ItemVisitor<T>) {
        self.build();
        self.inner.query_built_visitor(search_env, visitor);
    }

    /// Builds if needed and invokes closure `f` for each matching item.
    #[inline]
    pub fn query_with<F: FnMut(&T)>(&mut self, search_env: &Envelope, f: F) {
        self.build();
        let mut vis = crate::index::spatial_index::FnItemVisitor::new(f);
        self.inner.query_built_visitor(search_env, &mut vis);
    }

    /// Queries an already-built `STRtree` through `&self`.
    #[inline]
    pub fn query_built<'a>(&'a self, search_env: &Envelope, matches: &mut Vec<&'a T>) {
        self.inner.query_built(search_env, matches);
    }

    /// Builds if needed and removes one item matching `item_env` and `item`.
    #[inline]
    pub fn remove(&mut self, item_env: &Envelope, item: &T) -> bool
    where
        T: PartialEq,
    {
        self.build();
        self.inner.remove_built(item_env, item)
    }

    /// Builds if needed and removes one item matching `item_env` and predicate `matches`.
    #[inline]
    pub fn remove_by<F: FnMut(&T) -> bool>(&mut self, item_env: &Envelope, matches: F) -> bool {
        self.build();
        self.inner.remove_by_built(item_env, matches)
    }

    /// Visits all active items inserted so far without building the tree.
    #[inline]
    pub fn iterate(&self, visitor: &mut dyn ItemVisitor<T>) {
        self.inner.iterate(visitor);
    }

    /// Closure convenience wrapper around [`Self::iterate`].
    #[inline]
    pub fn iterate_with<F: FnMut(&T)>(&self, f: F) {
        self.inner.iterate_with(f);
    }

    /// Builds if needed and returns all boundables at `level`.
    #[inline]
    pub fn boundables_at_level(&mut self, level: i32) -> Vec<BoundableId> {
        self.build();
        self.inner.boundables_at_level_built(level)
    }

    /// Builds if needed and returns the nested item hierarchy.
    #[inline]
    pub fn items_tree(&mut self) -> ItemsTreeRef<'_, T> {
        self.build();
        self.inner.items_tree_built()
    }

    /// Builds if needed and returns a cloned nested item hierarchy.
    #[inline]
    pub fn items_tree_cloned(&mut self) -> ItemsTree<T>
    where
        T: Clone,
    {
        self.build();
        self.inner.items_tree_cloned()
    }

    // ------------------------------------------------------------------------
    // Nearest-neighbor & within-distance search
    // ------------------------------------------------------------------------

    /// Finds the two closest items within this tree (`STRtree::nearestNeighbour(ItemDistance*)`).
    pub fn nearest_neighbour(
        &mut self,
        item_dist: &mut (impl ItemDistance<T> + ?Sized),
    ) -> Option<(&T, &T)> {
        self.build();
        self.nearest_neighbour_built(item_dist)
    }

    /// Finds the two closest items within an already-built tree.
    pub fn nearest_neighbour_built(
        &self,
        item_dist: &mut (impl ItemDistance<T> + ?Sized),
    ) -> Option<(&T, &T)> {
        let mut adapted = InfallibleDistance(item_dist);
        self.try_nearest_neighbour_tree_built(self, &mut adapted, f64::INFINITY)
            .ok()
            .flatten()
    }

    /// Finds the nearest item in this tree to `(env, item)`
    /// (`STRtree::nearestNeighbour(const Envelope*, const void*, ItemDistance*)`).
    pub fn nearest_neighbour_item(
        &mut self,
        env: &Envelope,
        item: &T,
        item_dist: &mut (impl ItemDistance<T> + ?Sized),
    ) -> Option<&T> {
        self.build();
        let mut adapted = InfallibleDistance(item_dist);
        self.try_nearest_neighbour_item_built(env, item, &mut adapted, f64::INFINITY)
            .ok()
            .flatten()
    }

    /// Fallible nearest-item search propagating errors from `item_dist`.
    pub fn try_nearest_neighbour_item(
        &mut self,
        env: &Envelope,
        item: &T,
        item_dist: &mut (impl TryItemDistance<T> + ?Sized),
    ) -> GeosResult<Option<&T>> {
        self.build();
        self.try_nearest_neighbour_item_built(env, item, item_dist, f64::INFINITY)
    }

    /// Finds the closest pair of items between `self` and `other`
    /// (`STRtree::nearestNeighbour(STRtree*, ItemDistance*)`).
    pub fn nearest_neighbour_tree<'a, 'b>(
        &'a mut self,
        other: &'b mut Self,
        item_dist: &mut (impl ItemDistance<T> + ?Sized),
    ) -> Option<(&'a T, &'b T)> {
        self.build();
        other.build();
        let mut adapted = InfallibleDistance(item_dist);
        self.try_nearest_neighbour_tree_built(other, &mut adapted, f64::INFINITY)
            .ok()
            .flatten()
    }

    /// Finds the closest pair of items between `self` and `other` within
    /// `max_distance`.
    pub fn nearest_neighbour_within<'a, 'b>(
        &'a mut self,
        other: &'b mut Self,
        item_dist: &mut (impl ItemDistance<T> + ?Sized),
        max_distance: f64,
    ) -> Option<(&'a T, &'b T)> {
        self.build();
        other.build();
        let mut adapted = InfallibleDistance(item_dist);
        self.try_nearest_neighbour_tree_built(other, &mut adapted, max_distance)
            .ok()
            .flatten()
    }

    /// Fallible two-tree nearest-neighbor search propagating errors from `item_dist`.
    pub fn try_nearest_neighbour_tree<'a, 'b>(
        &'a mut self,
        other: &'b mut Self,
        item_dist: &mut (impl TryItemDistance<T> + ?Sized),
    ) -> GeosResult<Option<(&'a T, &'b T)>> {
        self.build();
        other.build();
        self.try_nearest_neighbour_tree_built(other, item_dist, f64::INFINITY)
    }

    /// Tests whether any pair of items between `self` and `other` lies within
    /// `max_distance` (`STRtree::isWithinDistance`).
    pub fn is_within_distance(
        &mut self,
        other: &mut Self,
        item_dist: &mut (impl ItemDistance<T> + ?Sized),
        max_distance: f64,
    ) -> bool {
        self.build();
        other.build();
        self.is_within_distance_built(other, item_dist, max_distance)
    }

    /// Immutable version of [`Self::is_within_distance`] for already-built trees.
    pub fn is_within_distance_built(
        &self,
        other: &Self,
        item_dist: &mut (impl ItemDistance<T> + ?Sized),
        max_distance: f64,
    ) -> bool {
        let mut adapted = InfallibleDistance(item_dist);
        self.try_is_within_distance_built(other, &mut adapted, max_distance)
            .unwrap_or(false)
    }

    fn try_nearest_neighbour_item_built<'a>(
        &'a self,
        env: &Envelope,
        item: &T,
        item_dist: &mut (impl TryItemDistance<T> + ?Sized),
        max_distance: f64,
    ) -> GeosResult<Option<&'a T>> {
        if self.is_empty() || env.is_null() {
            return Ok(None);
        }
        let Some(root_id) = self.root_id() else {
            return Ok(None);
        };
        if self.inner.node(root_id).is_empty() {
            return Ok(None);
        }

        let b1 = PairBoundable::Tree(BoundableId::Node(root_id));
        let b2 = PairBoundable::QueryLeaf;
        let query_ctx = Some((env, item));
        let init_dist = self.pair_distance(self, b1, b2, query_ctx, item_dist)?;
        let init_pair = BoundablePair::new(b1, b2, init_dist);

        let min_pair =
            self.run_nearest_neighbour(self, init_pair, query_ctx, item_dist, max_distance)?;
        Ok(min_pair.and_then(|p| match p.boundable1() {
            PairBoundable::Tree(BoundableId::Item(iid)) => {
                Some(self.inner.item_boundable(iid).item())
            }
            _ => None,
        }))
    }

    fn try_nearest_neighbour_tree_built<'a, 'b>(
        &'a self,
        other: &'b Self,
        item_dist: &mut (impl TryItemDistance<T> + ?Sized),
        max_distance: f64,
    ) -> GeosResult<Option<(&'a T, &'b T)>> {
        if self.is_empty() || other.is_empty() {
            return Ok(None);
        }
        let (Some(root1), Some(root2)) = (self.root_id(), other.root_id()) else {
            return Ok(None);
        };
        if self.inner.node(root1).is_empty() || other.inner.node(root2).is_empty() {
            return Ok(None);
        }

        let b1 = PairBoundable::Tree(BoundableId::Node(root1));
        let b2 = PairBoundable::Tree(BoundableId::Node(root2));
        let init_dist = self.pair_distance(other, b1, b2, None, item_dist)?;
        let init_pair = BoundablePair::new(b1, b2, init_dist);

        let min_pair =
            self.run_nearest_neighbour(other, init_pair, None, item_dist, max_distance)?;
        Ok(
            min_pair.and_then(|p| match (p.boundable1(), p.boundable2()) {
                (
                    PairBoundable::Tree(BoundableId::Item(id1)),
                    PairBoundable::Tree(BoundableId::Item(id2)),
                ) => Some((
                    self.inner.item_boundable(id1).item(),
                    other.inner.item_boundable(id2).item(),
                )),
                _ => None,
            }),
        )
    }

    fn run_nearest_neighbour(
        &self,
        other: &Self,
        init_pair: BoundablePair,
        query_ctx: Option<(&Envelope, &T)>,
        item_dist: &mut (impl TryItemDistance<T> + ?Sized),
        max_distance: f64,
    ) -> GeosResult<Option<BoundablePair>> {
        let mut distance_lower_bound = max_distance;
        let mut min_pair: Option<BoundablePair> = None;

        let mut pri_q = BinaryHeap::new();
        pri_q.push(init_pair);

        while !pri_q.is_empty() && distance_lower_bound > 0.0 {
            let bnd_pair = pri_q.pop().unwrap();
            let current_distance = bnd_pair.distance();

            if min_pair.is_some() && current_distance >= distance_lower_bound {
                break;
            }
            if max_distance.is_finite() && current_distance > max_distance {
                break;
            }

            if bnd_pair.is_leaves() {
                distance_lower_bound = current_distance;
                min_pair = Some(bnd_pair);
            } else {
                self.expand_to_queue(
                    other,
                    bnd_pair,
                    query_ctx,
                    item_dist,
                    &mut pri_q,
                    distance_lower_bound,
                )?;
            }
        }

        Ok(min_pair)
    }

    fn try_is_within_distance_built(
        &self,
        other: &Self,
        item_dist: &mut (impl TryItemDistance<T> + ?Sized),
        max_distance: f64,
    ) -> GeosResult<bool> {
        if self.is_empty() || other.is_empty() {
            return Ok(false);
        }
        let (Some(root1), Some(root2)) = (self.root_id(), other.root_id()) else {
            return Ok(false);
        };
        if self.inner.node(root1).is_empty() || other.inner.node(root2).is_empty() {
            return Ok(false);
        }

        let b1 = PairBoundable::Tree(BoundableId::Node(root1));
        let b2 = PairBoundable::Tree(BoundableId::Node(root2));
        let init_dist = self.pair_distance(other, b1, b2, None, item_dist)?;

        let mut distance_upper_bound = f64::INFINITY;
        let mut pri_q = BinaryHeap::new();
        pri_q.push(BoundablePair::new(b1, b2, init_dist));

        while let Some(bnd_pair) = pri_q.pop() {
            let current_distance = bnd_pair.distance();
            if current_distance > max_distance {
                return Ok(false);
            }

            if let (Some(e1), Some(e2)) = (
                self.boundable_envelope(bnd_pair.boundable1(), None),
                other.boundable_envelope(bnd_pair.boundable2(), None),
            ) {
                if BoundablePair::maximum_distance(e1, e2) <= max_distance {
                    return Ok(true);
                }
            }

            if bnd_pair.is_leaves() {
                distance_upper_bound = current_distance;
                if distance_upper_bound <= max_distance {
                    return Ok(true);
                }
            } else {
                self.expand_to_queue(
                    other,
                    bnd_pair,
                    None,
                    item_dist,
                    &mut pri_q,
                    distance_upper_bound,
                )?;
            }
        }
        Ok(false)
    }

    fn boundable_envelope<'a>(
        &'a self,
        b: PairBoundable,
        query_ctx: Option<(&'a Envelope, &'a T)>,
    ) -> Option<&'a Envelope> {
        match b {
            PairBoundable::Tree(bid) => self.inner.boundable_bounds(bid),
            PairBoundable::QueryLeaf => query_ctx.map(|(env, _)| env),
        }
    }

    fn boundable_item<'a>(
        &'a self,
        b: PairBoundable,
        query_ctx: Option<(&'a Envelope, &'a T)>,
    ) -> Option<&'a T> {
        match b {
            PairBoundable::Tree(BoundableId::Item(ItemId(idx))) => {
                Some(self.inner.item_boundable(ItemId(idx)).item())
            }
            PairBoundable::QueryLeaf => query_ctx.map(|(_, item)| item),
            PairBoundable::Tree(BoundableId::Node(_)) => None,
        }
    }

    fn pair_distance(
        &self,
        other: &Self,
        b1: PairBoundable,
        b2: PairBoundable,
        query_ctx: Option<(&Envelope, &T)>,
        item_dist: &mut (impl TryItemDistance<T> + ?Sized),
    ) -> GeosResult<f64> {
        if b1.is_leaf() && b2.is_leaf() {
            let item1 = self
                .boundable_item(b1, query_ctx)
                .ok_or_else(|| GeosError::illegal_argument("Expected leaf boundable 1"))?;
            let item2 = other
                .boundable_item(b2, query_ctx)
                .ok_or_else(|| GeosError::illegal_argument("Expected leaf boundable 2"))?;
            return item_dist.try_distance(item1, item2);
        }

        let e1 = self.boundable_envelope(b1, query_ctx).ok_or_else(|| {
            GeosError::illegal_state("Can't compute envelope of item in BoundablePair")
        })?;
        let e2 = other.boundable_envelope(b2, query_ctx).ok_or_else(|| {
            GeosError::illegal_state("Can't compute envelope of item in BoundablePair")
        })?;
        Ok(e1.distance(e2))
    }

    fn expand_to_queue(
        &self,
        other: &Self,
        pair: BoundablePair,
        query_ctx: Option<(&Envelope, &T)>,
        item_dist: &mut (impl TryItemDistance<T> + ?Sized),
        pri_q: &mut BinaryHeap<BoundablePair>,
        min_distance: f64,
    ) -> GeosResult<()> {
        let b1 = pair.boundable1();
        let b2 = pair.boundable2();
        let is_comp1 = b1.is_composite();
        let is_comp2 = b2.is_composite();

        if is_comp1 && is_comp2 {
            let a1 = self
                .boundable_envelope(b1, query_ctx)
                .map_or(0.0, Envelope::area);
            let a2 = other
                .boundable_envelope(b2, query_ctx)
                .map_or(0.0, Envelope::area);
            if a1 > a2 {
                self.expand(
                    other,
                    b1,
                    b2,
                    false,
                    query_ctx,
                    item_dist,
                    pri_q,
                    min_distance,
                )
            } else {
                self.expand(
                    other,
                    b2,
                    b1,
                    true,
                    query_ctx,
                    item_dist,
                    pri_q,
                    min_distance,
                )
            }
        } else if is_comp1 {
            self.expand(
                other,
                b1,
                b2,
                false,
                query_ctx,
                item_dist,
                pri_q,
                min_distance,
            )
        } else if is_comp2 {
            self.expand(
                other,
                b2,
                b1,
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
    fn expand(
        &self,
        other: &Self,
        bnd_composite: PairBoundable,
        bnd_other: PairBoundable,
        is_flipped: bool,
        query_ctx: Option<(&Envelope, &T)>,
        item_dist: &mut (impl TryItemDistance<T> + ?Sized),
        pri_q: &mut BinaryHeap<BoundablePair>,
        min_distance: f64,
    ) -> GeosResult<()> {
        let comp_tree = if is_flipped { other } else { self };
        let PairBoundable::Tree(BoundableId::Node(comp_nid)) = bnd_composite else {
            return Err(GeosError::illegal_argument("expected composite node"));
        };

        for &child in comp_tree.inner.node(comp_nid).child_boundables() {
            let child_pb = PairBoundable::Tree(child);
            let (first, second) = if is_flipped {
                (bnd_other, child_pb)
            } else {
                (child_pb, bnd_other)
            };
            let dist = self.pair_distance(other, first, second, query_ctx, item_dist)?;
            if min_distance == f64::INFINITY || dist < min_distance {
                pri_q.push(BoundablePair::new(first, second, dist));
            }
        }
        Ok(())
    }
}

impl<T> Default for STRtree<T> {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl<T> SpatialIndex<T> for STRtree<T> {
    #[inline]
    fn insert(&mut self, item_env: &Envelope, item: T) {
        STRtree::insert(self, item_env, item);
    }

    #[inline]
    fn query<'a>(&'a mut self, search_env: &Envelope, matches: &mut Vec<&'a T>) {
        STRtree::query(self, search_env, matches);
    }

    #[inline]
    fn query_visitor(&mut self, search_env: &Envelope, visitor: &mut dyn ItemVisitor<T>) {
        STRtree::query_visitor(self, search_env, visitor);
    }

    #[inline]
    fn remove(&mut self, item_env: &Envelope, item: &T) -> bool
    where
        T: PartialEq,
    {
        STRtree::remove(self, item_env, item)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;
    use crate::index::strtree::distance::{
        EnvelopeItemDistance, FnItemDistance, FnTryItemDistance,
    };

    type GridEntry = (usize, Envelope);

    fn make_grid_tree(
        nx: usize,
        ny: usize,
        capacity: usize,
    ) -> (STRtree<GridEntry>, Vec<GridEntry>) {
        let mut tree = STRtree::with_capacity(capacity).unwrap();
        let mut items = Vec::with_capacity(nx * ny);
        let mut id = 0;
        for ix in 0..nx {
            for iy in 0..ny {
                let x = ix as f64 * 10.0;
                let y = iy as f64 * 10.0;
                let env = Envelope::from_xy(x, x + 5.0, y, y + 5.0);
                tree.insert(&env, (id, env));
                items.push((id, env));
                id += 1;
            }
        }
        (tree, items)
    }

    #[test]
    fn strtree_null_envelope_and_empty_tree() {
        let mut tree = STRtree::<i32>::new();
        tree.insert(&Envelope::NULL, 1);
        assert!(tree.is_empty());
        assert!(tree
            .query_to_vec(&Envelope::from_xy(0.0, 10.0, 0.0, 10.0))
            .is_empty());
        assert!(!tree.remove(&Envelope::from_xy(0.0, 10.0, 0.0, 10.0), &1));
        let mut dist = FnItemDistance::new(|a: &i32, b: &i32| (a - b).abs() as f64);
        assert!(tree.nearest_neighbour(&mut dist).is_none());
        assert!(tree
            .nearest_neighbour_item(&Envelope::from_xy(0.0, 1.0, 0.0, 1.0), &5, &mut dist)
            .is_none());
    }

    #[test]
    fn strtree_queries_match_brute_force() {
        let (mut tree, items) = make_grid_tree(20, 20, 4);
        let queries = [
            Envelope::from_xy(0.0, 25.0, 0.0, 25.0),
            Envelope::from_xy(52.0, 87.0, 31.0, 119.0),
            Envelope::from_xy(195.0, 205.0, 195.0, 205.0),
            Envelope::from_xy(-10.0, -1.0, -10.0, -1.0),
        ];
        for q in &queries {
            let mut got: Vec<usize> = tree
                .query_to_vec(q)
                .into_iter()
                .map(|(id, _)| *id)
                .collect();
            got.sort_unstable();
            let mut expected: Vec<usize> = items
                .iter()
                .filter(|(_, e)| e.intersects(q))
                .map(|(id, _)| *id)
                .collect();
            expected.sort_unstable();
            assert_eq!(got, expected);
        }
    }

    #[test]
    fn strtree_nearest_neighbour_and_within_distance() {
        let mut tree = STRtree::with_capacity(4).unwrap();
        let pts: Vec<(usize, CoordinateXY)> = (0..100)
            .map(|i| {
                let x = ((i * 37) % 100) as f64;
                let y = ((i * 61) % 100) as f64;
                (i, CoordinateXY::new(x, y))
            })
            .collect();
        for &(id, pt) in &pts {
            tree.insert(&Envelope::from_coord(&pt), (id, pt));
        }

        let mut pt_dist =
            FnItemDistance::new(|a: &(usize, CoordinateXY), b: &(usize, CoordinateXY)| {
                a.1.distance(&b.1)
            });

        for qx in [0.2, 13.7, 50.5, 99.9, -5.0] {
            for qy in [0.3, 42.1, 88.8, 120.0] {
                let q = CoordinateXY::new(qx, qy);
                let nearest = tree
                    .nearest_neighbour_item(
                        &Envelope::from_coord(&q),
                        &(usize::MAX, q),
                        &mut pt_dist,
                    )
                    .unwrap();
                let got_d = nearest.1.distance(&q);
                let min_d = pts
                    .iter()
                    .map(|(_, p)| p.distance(&q))
                    .fold(f64::INFINITY, f64::min);
                assert!((got_d - min_d).abs() < 1e-12);
            }
        }

        // Two-tree nearest neighbour & is_within_distance
        let mut tree2 = STRtree::with_capacity(4).unwrap();
        let q_pt = CoordinateXY::new(105.0, 105.0);
        tree2.insert(&Envelope::from_coord(&q_pt), (999, q_pt));

        let (a, b) = tree
            .nearest_neighbour_tree(&mut tree2, &mut pt_dist)
            .unwrap();
        let best_d = a.1.distance(&b.1);
        let brute_d = pts
            .iter()
            .map(|(_, p)| p.distance(&q_pt))
            .fold(f64::INFINITY, f64::min);
        assert!((best_d - brute_d).abs() < 1e-12);

        assert!(tree.is_within_distance(&mut tree2, &mut pt_dist, best_d + 1e-6));
        assert!(!tree.is_within_distance(&mut tree2, &mut pt_dist, best_d - 1e-3));

        // Self-tree nearest neighbour excluding identical IDs
        let mut distinct_dist =
            FnItemDistance::new(|a: &(usize, CoordinateXY), b: &(usize, CoordinateXY)| {
                if a.0 == b.0 {
                    f64::INFINITY
                } else {
                    a.1.distance(&b.1)
                }
            });
        let (p1, p2) = tree.nearest_neighbour(&mut distinct_dist).unwrap();
        assert_ne!(p1.0, p2.0);
        let mut brute_pair = f64::INFINITY;
        for i in 0..pts.len() {
            for j in i + 1..pts.len() {
                brute_pair = brute_pair.min(pts[i].1.distance(&pts[j].1));
            }
        }
        assert!((p1.1.distance(&p2.1) - brute_pair).abs() < 1e-12);

        // Fallible error propagation
        let mut failing =
            FnTryItemDistance::new(|_: &(usize, CoordinateXY), _: &(usize, CoordinateXY)| {
                Err(GeosError::illegal_state("callback error"))
            });
        assert!(tree
            .try_nearest_neighbour_item(&Envelope::from_coord(&q_pt), &(0, q_pt), &mut failing)
            .is_err());
    }

    #[test]
    fn strtree_remove_all_and_spatial_index_trait() {
        let mut tree = STRtree::with_capacity(2).unwrap();
        let dyn_idx: &mut dyn SpatialIndex<Envelope> = &mut tree;
        let envs = [
            Envelope::from_xy(0.0, 1.0, 0.0, 1.0),
            Envelope::from_xy(2.0, 3.0, 2.0, 3.0),
            Envelope::from_xy(4.0, 5.0, 4.0, 5.0),
        ];
        for e in &envs {
            dyn_idx.insert(e, *e);
        }
        assert_eq!(
            dyn_idx
                .query_to_vec(&Envelope::from_xy(0.0, 10.0, 0.0, 10.0))
                .len(),
            3
        );
        for e in &envs {
            assert!(dyn_idx.remove(e, e));
        }
        assert!(dyn_idx
            .query_to_vec(&Envelope::from_xy(0.0, 10.0, 0.0, 10.0))
            .is_empty());

        let mut env_dist = EnvelopeItemDistance;
        assert!(tree.nearest_neighbour(&mut env_dist).is_none());
    }
}
