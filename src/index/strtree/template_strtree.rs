//! Flat arena-indexed `TemplateSTRNode`, `TemplateSTRNodePair`,
//! `TemplateSTRtree`, and `TemplateSTRtreeDistance` matching GEOS 3.15.1
//! (`TemplateSTRNode.h`, `TemplateSTRNodePair.h`, `TemplateSTRtree.h`,
//! `TemplateSTRtreeDistance.h`).

use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::fmt;
use std::marker::PhantomData;
use std::ops::Range;

use crate::core::{Envelope, GeosError, GeosResult};
use crate::geom::{Geometry, GeometryRef};

use crate::index::spatial_index::{ItemVisitor, SpatialIndex};
use crate::index::strtree::distance::{cmp_f64, InfallibleDistance, ItemDistance, TryItemDistance};
use crate::index::strtree::sirtree::Interval;

/// Bounds operations required by [`TemplateSTRtree`] (`EnvelopeTraits`,
/// `IntervalTraits`).
pub trait BoundsTraits {
    /// Concrete bounds representation (e.g., [`Envelope`] or [`Interval`]).
    type Bounds: Clone;

    /// `true` for 2D bounds (sort X then vertical slices by Y), `false` for 1D.
    const TWO_DIMENSIONAL: bool;

    /// Tests whether two bounds intersect.
    fn intersects(a: &Self::Bounds, b: &Self::Bounds) -> bool;

    /// Returns the spatial measure (area in 2D, width in 1D) used by the
    /// branch-and-bound expansion heuristic.
    fn size(a: &Self::Bounds) -> f64;

    /// Returns the minimum distance between two bounds.
    fn distance(a: &Self::Bounds, b: &Self::Bounds) -> f64;

    /// Returns the maximum distance between any point in `a` and any point in `b`.
    fn max_distance(a: &Self::Bounds, b: &Self::Bounds) -> f64;

    /// Returns an empty/null bounds value.
    fn empty() -> Self::Bounds;

    /// Primary X sort key (`minX + maxX` in GEOS `EnvelopeTraits::getX`).
    fn get_x(a: &Self::Bounds) -> f64;

    /// Secondary Y sort key (`minY + maxY` in GEOS `EnvelopeTraits::getY`).
    fn get_y(a: &Self::Bounds) -> f64;

    /// Expands `a` in place to enclose `b`.
    fn expand_to_include(a: &mut Self::Bounds, b: &Self::Bounds);

    /// Returns `true` if `a` is null/empty and should not be inserted.
    fn is_null(a: &Self::Bounds) -> bool;
}

/// 2D [`Envelope`] bounds traits (`geos::index::strtree::EnvelopeTraits`).
#[derive(Debug, Clone, Copy, Default)]
pub struct EnvelopeTraits;

impl BoundsTraits for EnvelopeTraits {
    type Bounds = Envelope;
    const TWO_DIMENSIONAL: bool = true;

    #[inline]
    fn intersects(a: &Envelope, b: &Envelope) -> bool {
        a.intersects(b)
    }

    #[inline]
    fn size(a: &Envelope) -> f64 {
        a.area()
    }

    #[inline]
    fn distance(a: &Envelope, b: &Envelope) -> f64 {
        a.distance(b)
    }

    #[inline]
    fn max_distance(a: &Envelope, b: &Envelope) -> f64 {
        a.max_distance(b)
    }

    #[inline]
    fn empty() -> Envelope {
        Envelope::NULL
    }

    #[inline]
    fn get_x(a: &Envelope) -> f64 {
        a.min_x() + a.max_x()
    }

    #[inline]
    fn get_y(a: &Envelope) -> f64 {
        a.min_y() + a.max_y()
    }

    #[inline]
    fn expand_to_include(a: &mut Envelope, b: &Envelope) {
        a.expand_to_include_envelope(b);
    }

    #[inline]
    fn is_null(a: &Envelope) -> bool {
        a.is_null()
    }
}

/// 1D [`Interval`] bounds traits (`geos::index::strtree::IntervalTraits`).
#[derive(Debug, Clone, Copy, Default)]
pub struct IntervalTraits;

impl BoundsTraits for IntervalTraits {
    type Bounds = Interval;
    const TWO_DIMENSIONAL: bool = false;

    #[inline]
    fn intersects(a: &Interval, b: &Interval) -> bool {
        a.intersects(b)
    }

    #[inline]
    fn size(a: &Interval) -> f64 {
        a.width()
    }

    #[inline]
    fn distance(a: &Interval, b: &Interval) -> f64 {
        a.distance(b)
    }

    #[inline]
    fn max_distance(a: &Interval, b: &Interval) -> f64 {
        a.max_distance(b)
    }

    #[inline]
    fn empty() -> Interval {
        Interval::new(f64::NAN, f64::NAN)
    }

    #[inline]
    fn get_x(a: &Interval) -> f64 {
        a.min() + a.max()
    }

    #[inline]
    fn get_y(a: &Interval) -> f64 {
        a.min() + a.max()
    }

    #[inline]
    fn expand_to_include(a: &mut Interval, b: &Interval) {
        a.expand_to_include(b);
    }

    #[inline]
    fn is_null(_a: &Interval) -> bool {
        false
    }
}

/// Trait for items that inherently carry their own spatial bounds
/// (mirroring `BoundsTraits::fromItem`).
pub trait HasBounds<B: BoundsTraits> {
    /// Returns the spatial bounds of this item.
    fn item_bounds(&self) -> B::Bounds;
}

impl HasBounds<EnvelopeTraits> for Envelope {
    #[inline]
    fn item_bounds(&self) -> Envelope {
        *self
    }
}

impl HasBounds<EnvelopeTraits> for &Envelope {
    #[inline]
    fn item_bounds(&self) -> Envelope {
        **self
    }
}

impl HasBounds<EnvelopeTraits> for Geometry {
    #[inline]
    fn item_bounds(&self) -> Envelope {
        *self.envelope_internal()
    }
}

impl HasBounds<EnvelopeTraits> for &Geometry {
    #[inline]
    fn item_bounds(&self) -> Envelope {
        *self.envelope_internal()
    }
}

impl HasBounds<EnvelopeTraits> for GeometryRef<'_> {
    #[inline]
    fn item_bounds(&self) -> Envelope {
        *self.envelope_internal()
    }
}

impl HasBounds<IntervalTraits> for Interval {
    #[inline]
    fn item_bounds(&self) -> Interval {
        *self
    }
}

/// Payload of a [`TemplateSTRNode`], replacing the C++ pointer union with safe
/// arena range indices.
#[derive(Debug, Clone)]
pub enum TemplateSTRNodeBody<T> {
    /// A leaf node storing an item and logical-deletion flag.
    Leaf {
        /// Stored user item.
        item: T,
        /// `true` once logically removed via [`TemplateSTRtree::remove`].
        deleted: bool,
    },
    /// A branch node referencing contiguous child nodes in `nodes[start..end]`.
    Branch {
        /// Inclusive start index into the flat node arena.
        children_start: usize,
        /// Exclusive end index into the flat node arena.
        children_end: usize,
    },
}

/// Compact internal node payload shrinking `TemplateSTRNode<usize, EnvelopeTraits>`
/// from 56 bytes to 48 bytes (matching C++ `TemplateSTRNode`).
#[derive(Debug, Clone)]
enum NodeBody<T> {
    Leaf(T),
    Deleted,
    Branch { start: u32, end: u32 },
}

/// A node in a flat-arena [`TemplateSTRtree`]
/// (`geos::index::strtree::TemplateSTRNode`).
#[derive(Clone)]
pub struct TemplateSTRNode<T, B: BoundsTraits = EnvelopeTraits> {
    bounds: B::Bounds,
    body: NodeBody<T>,
}

impl<T: fmt::Debug, B: BoundsTraits> fmt::Debug for TemplateSTRNode<T, B>
where
    B::Bounds: fmt::Debug,
{
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("TemplateSTRNode")
            .field("bounds", &self.bounds)
            .field("body", &self.body)
            .finish()
    }
}

impl<T, B: BoundsTraits> TemplateSTRNode<T, B> {
    #[inline]
    fn new_leaf(item: T, bounds: B::Bounds) -> Self {
        Self {
            bounds,
            body: NodeBody::Leaf(item),
        }
    }

    #[inline]
    fn new_branch(children_start: usize, children_end: usize, bounds: B::Bounds) -> Self {
        let start = u32::try_from(children_start).expect("TemplateSTRtree node count exceeds u32");
        let end = u32::try_from(children_end).expect("TemplateSTRtree node count exceeds u32");
        Self {
            bounds,
            body: NodeBody::Branch { start, end },
        }
    }

    /// Returns `true` if this is a logically deleted leaf node
    /// (`TemplateSTRNode::isDeleted`).
    #[inline]
    pub const fn is_deleted(&self) -> bool {
        matches!(self.body, NodeBody::Deleted)
    }

    /// Returns `true` if this node is a leaf (whether active or deleted)
    /// (`TemplateSTRNode::isLeaf`).
    #[inline]
    pub const fn is_leaf(&self) -> bool {
        matches!(self.body, NodeBody::Leaf(_) | NodeBody::Deleted)
    }

    /// Returns `true` if this node is an internal branch node
    /// (`TemplateSTRNode::isComposite`).
    #[inline]
    pub const fn is_composite(&self) -> bool {
        matches!(self.body, NodeBody::Branch { .. })
    }

    /// Returns the spatial bounds of this node (`TemplateSTRNode::getBounds`).
    #[inline]
    pub const fn bounds(&self) -> &B::Bounds {
        &self.bounds
    }

    /// Tests whether this node's bounds intersect `query_bounds`
    /// (`TemplateSTRNode::boundsIntersect`).
    #[inline]
    pub fn bounds_intersect(&self, query_bounds: &B::Bounds) -> bool {
        B::intersects(&self.bounds, query_bounds)
    }

    /// Returns the measure of this node's bounds (`TemplateSTRNode::getSize`).
    #[inline]
    pub fn size(&self) -> f64 {
        B::size(&self.bounds)
    }

    /// Returns the item if this is an active (non-deleted) leaf node
    /// (`TemplateSTRNode::getItem`).
    #[inline]
    pub fn item(&self) -> Option<&T> {
        match &self.body {
            NodeBody::Leaf(item) => Some(item),
            _ => None,
        }
    }

    /// Returns the arena index range of child nodes if this is a branch node.
    #[inline]
    pub const fn children_range(&self) -> Option<Range<usize>> {
        match self.body {
            NodeBody::Branch { start, end } => Some((start as usize)..(end as usize)),
            _ => None,
        }
    }

    /// Marks a leaf node as logically deleted (`TemplateSTRNode::removeItem`).
    #[inline]
    fn remove_item(&mut self) {
        if matches!(self.body, NodeBody::Leaf(_)) {
            self.body = NodeBody::Deleted;
        }
    }
}

/// Identifies one side of a [`TemplateSTRNodePair`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TemplatePairNode {
    /// Arena index of a [`TemplateSTRNode`] inside a [`TemplateSTRtree`].
    Tree(usize),
    /// External query leaf item (for single-item nearest-neighbor search).
    QueryLeaf,
}

/// A pair of [`TemplateSTRNode`] handles ordered by minimum distance
/// (`geos::index::strtree::TemplateSTRNodePair`).
///
/// Implements [`Ord`] in reversed distance order so [`BinaryHeap`] pops the
/// smallest distance first.
#[derive(Debug, Clone, Copy)]
pub struct TemplateSTRNodePair {
    first: TemplatePairNode,
    second: TemplatePairNode,
    distance: f64,
}

impl TemplateSTRNodePair {
    /// Creates a new `TemplateSTRNodePair`.
    #[inline]
    pub const fn new(first: TemplatePairNode, second: TemplatePairNode, distance: f64) -> Self {
        Self {
            first,
            second,
            distance,
        }
    }

    /// Returns the first node handle (`TemplateSTRNodePair::getFirst`).
    #[inline]
    pub const fn first(&self) -> TemplatePairNode {
        self.first
    }

    /// Returns the second node handle (`TemplateSTRNodePair::getSecond`).
    #[inline]
    pub const fn second(&self) -> TemplatePairNode {
        self.second
    }

    /// Returns the exact or lower-bound distance (`TemplateSTRNodePair::getDistance`).
    #[inline]
    pub const fn distance(&self) -> f64 {
        self.distance
    }
}

impl PartialEq for TemplateSTRNodePair {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        cmp_f64(self.distance, other.distance) == Ordering::Equal
    }
}

impl Eq for TemplateSTRNodePair {}

impl PartialOrd for TemplateSTRNodePair {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for TemplateSTRNodePair {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        cmp_f64(other.distance, self.distance)
    }
}

/// Compact 16-byte priority-queue entry for single-item branch-and-bound NN.
#[derive(Clone, Copy)]
struct SingleNnEntry {
    distance: f64,
    node_idx: usize,
}

impl PartialEq for SingleNnEntry {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.distance.to_bits() == other.distance.to_bits()
    }
}

impl Eq for SingleNnEntry {}

impl PartialOrd for SingleNnEntry {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for SingleNnEntry {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        cmp_f64(other.distance, self.distance)
    }
}

/// Compact 24-byte priority-queue entry for two-tree branch-and-bound NN.
#[derive(Clone, Copy)]
struct PairNnEntry {
    distance: f64,
    first: usize,
    second: usize,
}

impl PartialEq for PairNnEntry {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.distance.to_bits() == other.distance.to_bits()
    }
}

impl Eq for PairNnEntry {}

impl PartialOrd for PairNnEntry {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for PairNnEntry {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        cmp_f64(other.distance, self.distance)
    }
}

/// Branch-and-bound nearest-neighbor and within-distance solver for
/// [`TemplateSTRtree`] (`geos::index::strtree::TemplateSTRtreeDistance`).
#[derive(Debug, Clone, Copy, Default)]
pub struct TemplateSTRtreeDistance;

impl TemplateSTRtreeDistance {
    /// Finds the closest pair of items between two built [`TemplateSTRtree`]s.
    pub fn nearest_neighbour<'a, 'b, T, B, D>(
        tree1: &'a TemplateSTRtree<T, B>,
        tree2: &'b TemplateSTRtree<T, B>,
        item_dist: &mut D,
    ) -> Option<(&'a T, &'b T)>
    where
        B: BoundsTraits,
        D: ItemDistance<T> + ?Sized,
    {
        Self::nearest_neighbour_with_distance(tree1, tree2, item_dist).map(|(_, a, b)| (a, b))
    }

    /// Finds the closest pair of items between two built [`TemplateSTRtree`]s
    /// and returns `(distance, item1, item2)` without recomputing item distance.
    pub fn nearest_neighbour_with_distance<'a, 'b, T, B, D>(
        tree1: &'a TemplateSTRtree<T, B>,
        tree2: &'b TemplateSTRtree<T, B>,
        item_dist: &mut D,
    ) -> Option<(f64, &'a T, &'b T)>
    where
        B: BoundsTraits,
        D: ItemDistance<T> + ?Sized,
    {
        if tree1.is_empty() || tree2.is_empty() {
            return None;
        }
        let (Some(root1), Some(root2)) = (tree1.root, tree2.root) else {
            return None;
        };
        let r1 = &tree1.nodes[root1];
        let r2 = &tree2.nodes[root2];
        if r1.is_deleted() || r2.is_deleted() {
            return None;
        }
        if let (Some(i1), Some(i2)) = (r1.item(), r2.item()) {
            return Some((item_dist.distance(i1, i2), i1, i2));
        }

        let mut best_dist = f64::INFINITY;
        let mut best_pair: Option<(usize, usize)> = None;
        let mut pri_q = BinaryHeap::with_capacity(64);
        pri_q.push(PairNnEntry {
            distance: B::distance(r1.bounds(), r2.bounds()),
            first: root1,
            second: root2,
        });

        while let Some(entry) = pri_q.pop() {
            if best_pair.is_some() && entry.distance >= best_dist {
                break;
            }

            let n1 = &tree1.nodes[entry.first];
            let n2 = &tree2.nodes[entry.second];
            let range1 = n1.children_range();
            let range2 = n2.children_range();

            let expand_first = match (range1.is_some(), range2.is_some()) {
                (true, true) => B::size(n1.bounds()) > B::size(n2.bounds()),
                (true, false) => true,
                (false, true) => false,
                (false, false) => {
                    if let (Some(i1), Some(i2)) = (n1.item(), n2.item()) {
                        let d = item_dist.distance(i1, i2);
                        if best_pair.is_none() || d < best_dist {
                            best_dist = d;
                            best_pair = Some((entry.first, entry.second));
                            if best_dist <= 0.0 {
                                break;
                            }
                        }
                    }
                    continue;
                }
            };

            if expand_first {
                let range = range1.unwrap();
                let other_item = n2.item();
                let other_bounds = n2.bounds();
                for child_idx in range {
                    let child = &tree1.nodes[child_idx];
                    if child.is_deleted() {
                        continue;
                    }
                    let bound_dist = B::distance(child.bounds(), other_bounds);
                    if best_pair.is_some() && bound_dist >= best_dist {
                        continue;
                    }
                    if let (Some(c_item), Some(o_item)) = (child.item(), other_item) {
                        let d = item_dist.distance(c_item, o_item);
                        if best_pair.is_none() || d < best_dist {
                            best_dist = d;
                            best_pair = Some((child_idx, entry.second));
                            if best_dist <= 0.0 {
                                return Some((best_dist, c_item, o_item));
                            }
                        }
                    } else {
                        pri_q.push(PairNnEntry {
                            distance: bound_dist,
                            first: child_idx,
                            second: entry.second,
                        });
                    }
                }
            } else {
                let range = range2.unwrap();
                let other_item = n1.item();
                let other_bounds = n1.bounds();
                for child_idx in range {
                    let child = &tree2.nodes[child_idx];
                    if child.is_deleted() {
                        continue;
                    }
                    let bound_dist = B::distance(other_bounds, child.bounds());
                    if best_pair.is_some() && bound_dist >= best_dist {
                        continue;
                    }
                    if let (Some(o_item), Some(c_item)) = (other_item, child.item()) {
                        let d = item_dist.distance(o_item, c_item);
                        if best_pair.is_none() || d < best_dist {
                            best_dist = d;
                            best_pair = Some((entry.first, child_idx));
                            if best_dist <= 0.0 {
                                return Some((best_dist, o_item, c_item));
                            }
                        }
                    } else {
                        pri_q.push(PairNnEntry {
                            distance: bound_dist,
                            first: entry.first,
                            second: child_idx,
                        });
                    }
                }
            }
        }

        best_pair.and_then(|(i1, i2)| {
            Some((best_dist, tree1.nodes[i1].item()?, tree2.nodes[i2].item()?))
        })
    }

    /// Fallible two-tree nearest-neighbor search with optional `max_distance`.
    pub fn try_nearest_neighbour<'a, 'b, T, B, D>(
        tree1: &'a TemplateSTRtree<T, B>,
        tree2: &'b TemplateSTRtree<T, B>,
        item_dist: &mut D,
        max_distance: f64,
    ) -> GeosResult<Option<(&'a T, &'b T)>>
    where
        B: BoundsTraits,
        D: TryItemDistance<T> + ?Sized,
    {
        if tree1.is_empty() || tree2.is_empty() {
            return Ok(None);
        }
        let (Some(root1), Some(root2)) = (tree1.root, tree2.root) else {
            return Ok(None);
        };
        if tree1.nodes[root1].is_deleted() || tree2.nodes[root2].is_deleted() {
            return Ok(None);
        }

        let n1 = TemplatePairNode::Tree(root1);
        let n2 = TemplatePairNode::Tree(root2);
        let init_dist = Self::pair_distance(tree1, tree2, n1, n2, None, item_dist)?;
        let init_pair = TemplateSTRNodePair::new(n1, n2, init_dist);

        let best =
            Self::run_nearest_neighbour(tree1, tree2, init_pair, None, item_dist, max_distance)?;
        Ok(best.and_then(|p| match (p.first(), p.second()) {
            (TemplatePairNode::Tree(i1), TemplatePairNode::Tree(i2)) => {
                Some((tree1.nodes[i1].item()?, tree2.nodes[i2].item()?))
            }
            _ => None,
        }))
    }

    /// Finds the nearest item in built `tree` to `(env, item)`.
    pub fn nearest_neighbour_item<'a, T, B, D>(
        tree: &'a TemplateSTRtree<T, B>,
        env: &B::Bounds,
        item: &T,
        item_dist: &mut D,
    ) -> Option<&'a T>
    where
        B: BoundsTraits,
        D: ItemDistance<T> + ?Sized,
    {
        if tree.is_empty() || B::is_null(env) {
            return None;
        }
        let Some(root_idx) = tree.root else {
            let mut best_dist = f64::INFINITY;
            let mut best_item: Option<&'a T> = None;
            for node in &tree.nodes {
                if node.is_deleted() {
                    continue;
                }
                if let Some(candidate) = node.item() {
                    if best_item.is_some()
                        && !best_dist.is_nan()
                        && B::distance(node.bounds(), env) >= best_dist
                    {
                        continue;
                    }
                    let d = item_dist.distance(candidate, item);
                    if best_item.is_none() || d < best_dist || (best_dist.is_nan() && !d.is_nan()) {
                        best_dist = d;
                        best_item = Some(candidate);
                        if best_dist <= 0.0 {
                            break;
                        }
                    }
                }
            }
            return best_item;
        };
        let root = &tree.nodes[root_idx];
        if root.is_deleted() {
            return None;
        }
        if let Some(root_item) = root.item() {
            return Some(root_item);
        }

        let mut best_dist = f64::INFINITY;
        let mut best_idx: Option<usize> = None;
        let mut pri_q = BinaryHeap::with_capacity(64);
        pri_q.push(SingleNnEntry {
            distance: B::distance(root.bounds(), env),
            node_idx: root_idx,
        });

        while let Some(entry) = pri_q.pop() {
            if best_idx.is_some() && !best_dist.is_nan() && entry.distance >= best_dist {
                break;
            }
            let Some(range) = tree.nodes[entry.node_idx].children_range() else {
                continue;
            };
            for child_idx in range {
                let child = &tree.nodes[child_idx];
                if child.is_deleted() {
                    continue;
                }
                if let Some(child_item) = child.item() {
                    if best_idx.is_some()
                        && !best_dist.is_nan()
                        && B::distance(child.bounds(), env) >= best_dist
                    {
                        continue;
                    }
                    let d = item_dist.distance(child_item, item);
                    if best_idx.is_none() || d < best_dist || (best_dist.is_nan() && !d.is_nan()) {
                        best_dist = d;
                        best_idx = Some(child_idx);
                        if best_dist <= 0.0 {
                            return Some(child_item);
                        }
                    }
                } else {
                    let bound_dist = B::distance(child.bounds(), env);
                    if best_idx.is_none() || best_dist.is_nan() || bound_dist < best_dist {
                        pri_q.push(SingleNnEntry {
                            distance: bound_dist,
                            node_idx: child_idx,
                        });
                    }
                }
            }
        }

        best_idx.and_then(|i| tree.nodes[i].item())
    }

    /// Fallible single-item nearest-neighbor search.
    pub fn try_nearest_neighbour_item<'a, T, B, D>(
        tree: &'a TemplateSTRtree<T, B>,
        env: &B::Bounds,
        item: &T,
        item_dist: &mut D,
        max_distance: f64,
    ) -> GeosResult<Option<&'a T>>
    where
        B: BoundsTraits,
        D: TryItemDistance<T> + ?Sized,
    {
        if tree.is_empty() || B::is_null(env) {
            return Ok(None);
        }
        let Some(root_idx) = tree.root else {
            return Ok(None);
        };
        if tree.nodes[root_idx].is_deleted() {
            return Ok(None);
        }

        let n1 = TemplatePairNode::Tree(root_idx);
        let n2 = TemplatePairNode::QueryLeaf;
        let query_ctx = Some((env, item));
        let init_dist = Self::pair_distance(tree, tree, n1, n2, query_ctx, item_dist)?;
        let init_pair = TemplateSTRNodePair::new(n1, n2, init_dist);

        let best =
            Self::run_nearest_neighbour(tree, tree, init_pair, query_ctx, item_dist, max_distance)?;
        Ok(best.and_then(|p| match p.first() {
            TemplatePairNode::Tree(i1) => tree.nodes[i1].item(),
            TemplatePairNode::QueryLeaf => None,
        }))
    }

    /// Tests whether any pair of items between built `tree1` and `tree2` lies
    /// within `max_distance` (`TemplateSTRtreeDistance::isWithinDistance`).
    pub fn is_within_distance<T, B, D>(
        tree1: &TemplateSTRtree<T, B>,
        tree2: &TemplateSTRtree<T, B>,
        item_dist: &mut D,
        max_distance: f64,
    ) -> bool
    where
        B: BoundsTraits,
        D: ItemDistance<T> + ?Sized,
    {
        let mut adapted = InfallibleDistance(item_dist);
        Self::try_is_within_distance(tree1, tree2, &mut adapted, max_distance).unwrap_or(false)
    }

    /// Fallible version of [`Self::is_within_distance`].
    pub fn try_is_within_distance<T, B, D>(
        tree1: &TemplateSTRtree<T, B>,
        tree2: &TemplateSTRtree<T, B>,
        item_dist: &mut D,
        max_distance: f64,
    ) -> GeosResult<bool>
    where
        B: BoundsTraits,
        D: TryItemDistance<T> + ?Sized,
    {
        if tree1.is_empty() || tree2.is_empty() || max_distance.is_nan() {
            return Ok(false);
        }
        let (Some(root1), Some(root2)) = (tree1.root, tree2.root) else {
            return Ok(false);
        };
        if tree1.nodes[root1].is_deleted() || tree2.nodes[root2].is_deleted() {
            return Ok(false);
        }

        let has_deleted = tree1.num_deleted > 0 || tree2.num_deleted > 0;
        let n1 = TemplatePairNode::Tree(root1);
        let n2 = TemplatePairNode::Tree(root2);
        let init_dist = Self::pair_distance(tree1, tree2, n1, n2, None, item_dist)?;

        let mut distance_upper_bound = f64::INFINITY;
        let mut pri_q = BinaryHeap::with_capacity(64);
        pri_q.push(TemplateSTRNodePair::new(n1, n2, init_dist));

        while let Some(pair) = pri_q.pop() {
            let pair_distance = pair.distance();
            if pair_distance > max_distance {
                return Ok(false);
            }

            // Only apply composite maximum_distance early-accept when no leaves
            // have been logically deleted (otherwise a subtree could be empty).
            if !has_deleted {
                let b1 = Self::node_bounds(tree1, pair.first(), None);
                let b2 = Self::node_bounds(tree2, pair.second(), None);
                if B::max_distance(b1, b2) <= max_distance {
                    return Ok(true);
                }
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

    fn run_nearest_neighbour<T, B, D>(
        tree1: &TemplateSTRtree<T, B>,
        tree2: &TemplateSTRtree<T, B>,
        init_pair: TemplateSTRNodePair,
        query_ctx: Option<(&B::Bounds, &T)>,
        item_dist: &mut D,
        max_distance: f64,
    ) -> GeosResult<Option<TemplateSTRNodePair>>
    where
        B: BoundsTraits,
        D: TryItemDistance<T> + ?Sized,
    {
        let mut distance_lower_bound = max_distance;
        let mut min_pair: Option<TemplateSTRNodePair> = None;

        let mut pri_q = BinaryHeap::with_capacity(64);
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
    fn is_node_leaf<T, B: BoundsTraits>(tree: &TemplateSTRtree<T, B>, n: TemplatePairNode) -> bool {
        match n {
            TemplatePairNode::Tree(idx) => tree.nodes[idx].is_leaf(),
            TemplatePairNode::QueryLeaf => true,
        }
    }

    #[inline]
    fn is_leaves<T, B: BoundsTraits>(
        tree1: &TemplateSTRtree<T, B>,
        tree2: &TemplateSTRtree<T, B>,
        pair: TemplateSTRNodePair,
    ) -> bool {
        Self::is_node_leaf(tree1, pair.first()) && Self::is_node_leaf(tree2, pair.second())
    }

    #[inline]
    fn node_bounds<'a, T, B: BoundsTraits>(
        tree: &'a TemplateSTRtree<T, B>,
        n: TemplatePairNode,
        query_ctx: Option<(&'a B::Bounds, &'a T)>,
    ) -> &'a B::Bounds {
        match n {
            TemplatePairNode::Tree(idx) => tree.nodes[idx].bounds(),
            TemplatePairNode::QueryLeaf => query_ctx.expect("QueryLeaf requires query_ctx").0,
        }
    }

    fn pair_distance<T, B, D>(
        tree1: &TemplateSTRtree<T, B>,
        tree2: &TemplateSTRtree<T, B>,
        n1: TemplatePairNode,
        n2: TemplatePairNode,
        query_ctx: Option<(&B::Bounds, &T)>,
        item_dist: &mut D,
    ) -> GeosResult<f64>
    where
        B: BoundsTraits,
        D: TryItemDistance<T> + ?Sized,
    {
        if Self::is_node_leaf(tree1, n1) && Self::is_node_leaf(tree2, n2) {
            let item1 = match n1 {
                TemplatePairNode::Tree(idx) => tree1.nodes[idx]
                    .item()
                    .ok_or_else(|| GeosError::illegal_argument("Expected active leaf 1"))?,
                TemplatePairNode::QueryLeaf => query_ctx
                    .map(|(_, it)| it)
                    .ok_or_else(|| GeosError::illegal_argument("Missing query item"))?,
            };
            let item2 = match n2 {
                TemplatePairNode::Tree(idx) => tree2.nodes[idx]
                    .item()
                    .ok_or_else(|| GeosError::illegal_argument("Expected active leaf 2"))?,
                TemplatePairNode::QueryLeaf => query_ctx
                    .map(|(_, it)| it)
                    .ok_or_else(|| GeosError::illegal_argument("Missing query item"))?,
            };
            return item_dist.try_distance(item1, item2);
        }

        let b1 = Self::node_bounds(tree1, n1, query_ctx);
        let b2 = Self::node_bounds(tree2, n2, query_ctx);
        Ok(B::distance(b1, b2))
    }

    fn expand_to_queue<T, B, D>(
        tree1: &TemplateSTRtree<T, B>,
        tree2: &TemplateSTRtree<T, B>,
        pair: TemplateSTRNodePair,
        query_ctx: Option<(&B::Bounds, &T)>,
        item_dist: &mut D,
        pri_q: &mut BinaryHeap<TemplateSTRNodePair>,
        min_distance: f64,
    ) -> GeosResult<()>
    where
        B: BoundsTraits,
        D: TryItemDistance<T> + ?Sized,
    {
        let n1 = pair.first();
        let n2 = pair.second();
        let is_comp1 = !Self::is_node_leaf(tree1, n1);
        let is_comp2 = !Self::is_node_leaf(tree2, n2);

        if is_comp1 && is_comp2 {
            let s1 = B::size(Self::node_bounds(tree1, n1, query_ctx));
            let s2 = B::size(Self::node_bounds(tree2, n2, query_ctx));
            if s1 > s2 {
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
    fn expand<T, B, D>(
        tree1: &TemplateSTRtree<T, B>,
        tree2: &TemplateSTRtree<T, B>,
        node_composite: TemplatePairNode,
        node_other: TemplatePairNode,
        is_flipped: bool,
        query_ctx: Option<(&B::Bounds, &T)>,
        item_dist: &mut D,
        pri_q: &mut BinaryHeap<TemplateSTRNodePair>,
        min_distance: f64,
    ) -> GeosResult<()>
    where
        B: BoundsTraits,
        D: TryItemDistance<T> + ?Sized,
    {
        let comp_tree = if is_flipped { tree2 } else { tree1 };
        let TemplatePairNode::Tree(comp_idx) = node_composite else {
            return Err(GeosError::illegal_argument("expected composite node"));
        };
        let Some(range) = comp_tree.nodes[comp_idx].children_range() else {
            return Err(GeosError::illegal_argument("expected branch node"));
        };

        for child_idx in range {
            if comp_tree.nodes[child_idx].is_deleted() {
                continue;
            }
            let child_pn = TemplatePairNode::Tree(child_idx);
            let (first, second) = if is_flipped {
                (node_other, child_pn)
            } else {
                (child_pn, node_other)
            };
            let dist = Self::pair_distance(tree1, tree2, first, second, query_ctx, item_dist)?;
            if min_distance == f64::INFINITY || dist < min_distance {
                pri_q.push(TemplateSTRNodePair::new(first, second, dist));
            }
        }
        Ok(())
    }
}

/// Depth-first (STR-order) iterator over active items in a built
/// [`TemplateSTRtree`] (`TemplateSTRtreeImpl::Items`).
pub struct TemplateSTRtreeItems<'a, T, B: BoundsTraits = EnvelopeTraits> {
    slice: &'a [TemplateSTRNode<T, B>],
    pos: usize,
}

impl<T, B: BoundsTraits> Clone for TemplateSTRtreeItems<'_, T, B> {
    #[inline]
    fn clone(&self) -> Self {
        Self {
            slice: self.slice,
            pos: self.pos,
        }
    }
}

impl<T, B: BoundsTraits> std::fmt::Debug for TemplateSTRtreeItems<'_, T, B> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("TemplateSTRtreeItems")
            .field(
                "remaining_nodes",
                &self.slice.len().saturating_sub(self.pos),
            )
            .finish()
    }
}

impl<'a, T, B: BoundsTraits> Iterator for TemplateSTRtreeItems<'a, T, B> {
    type Item = &'a T;

    fn next(&mut self) -> Option<Self::Item> {
        while self.pos < self.slice.len() {
            let node = &self.slice[self.pos];
            self.pos += 1;
            if let Some(item) = node.item() {
                return Some(item);
            }
        }
        None
    }
}

/// Cache-friendly, flat-arena Sort-Tile-Recursive (STR) packed R-tree for 1D
/// or 2D spatial data (`geos::index::strtree::TemplateSTRtree`).
///
/// All leaf and branch nodes are stored in a single contiguous `Vec` whose
/// exact final size is pre-allocated before bulk-loading. Because branch nodes
/// reference children via arena index ranges rather than raw pointers, the tree
/// is 100% safe, `Clone`-able, and supports lock-free shared-reference queries
/// (`&self`) after [`Self::build`].
#[derive(Clone)]
pub struct TemplateSTRtree<T, B: BoundsTraits = EnvelopeTraits> {
    nodes: Vec<TemplateSTRNode<T, B>>,
    root: Option<usize>,
    node_capacity: usize,
    num_items: usize,
    num_deleted: usize,
    _marker: PhantomData<B>,
}

impl<T: fmt::Debug, B: BoundsTraits> fmt::Debug for TemplateSTRtree<T, B>
where
    B::Bounds: fmt::Debug,
{
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("TemplateSTRtree")
            .field("node_capacity", &self.node_capacity)
            .field("num_items", &self.num_items)
            .field("num_deleted", &self.num_deleted)
            .field("root", &self.root)
            .field("nodes_len", &self.nodes.len())
            .finish()
    }
}

impl<T, B: BoundsTraits> TemplateSTRtree<T, B> {
    /// Default maximum number of children per node (`10`).
    pub const DEFAULT_NODE_CAPACITY: usize = 10;

    /// Constructs a `TemplateSTRtree` with the default node capacity (`10`).
    #[inline]
    pub fn new() -> Self {
        Self {
            nodes: Vec::new(),
            root: None,
            node_capacity: Self::DEFAULT_NODE_CAPACITY,
            num_items: 0,
            num_deleted: 0,
            _marker: PhantomData,
        }
    }

    /// Constructs a `TemplateSTRtree` with the given `node_capacity`
    /// (must be >= 2).
    pub fn with_capacity(node_capacity: usize) -> GeosResult<Self> {
        Self::validate_capacity(node_capacity)?;
        Ok(Self {
            nodes: Vec::new(),
            root: None,
            node_capacity,
            num_items: 0,
            num_deleted: 0,
            _marker: PhantomData,
        })
    }

    /// Constructs a `TemplateSTRtree` with the given `node_capacity` (>= 2) and
    /// pre-allocates storage for `item_capacity` items plus all internal nodes.
    pub fn with_capacities(node_capacity: usize, item_capacity: usize) -> GeosResult<Self> {
        Self::validate_capacity(node_capacity)?;
        let final_size = Self::tree_size_for(node_capacity, item_capacity);
        Ok(Self {
            nodes: Vec::with_capacity(final_size),
            root: None,
            node_capacity,
            num_items: 0,
            num_deleted: 0,
            _marker: PhantomData,
        })
    }

    fn validate_capacity(node_capacity: usize) -> GeosResult<()> {
        if node_capacity < 2 {
            return Err(GeosError::illegal_argument(
                "STRTree node capacity must be >= 2",
            ));
        }
        Ok(())
    }

    /// Returns the configured node capacity.
    #[inline]
    pub const fn node_capacity(&self) -> usize {
        self.node_capacity
    }

    /// Returns `true` if the tree has been built (`TemplateSTRtree::built`).
    #[inline]
    pub const fn is_built(&self) -> bool {
        self.root.is_some()
    }

    /// Returns the number of currently active (non-deleted) items in the tree.
    #[inline]
    pub fn len(&self) -> usize {
        let total = if self.is_built() {
            self.num_items
        } else {
            self.nodes.len()
        };
        total.saturating_sub(self.num_deleted)
    }

    /// Returns `true` if no active items remain in the tree.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Returns the arena index of the root node if built.
    #[inline]
    pub const fn root_index(&self) -> Option<usize> {
        self.root
    }

    /// Returns the flat arena slice of all nodes (leaves first, then branches).
    #[inline]
    pub fn nodes(&self) -> &[TemplateSTRNode<T, B>] {
        &self.nodes
    }

    /// Returns the total number of non-deleted nodes in the built tree.
    pub fn num_nodes(&self) -> usize {
        self.root.map_or(0, |r| self.count_nodes(r))
    }

    /// Returns the number of active leaf nodes in the built tree.
    pub fn num_leaf_nodes(&self) -> usize {
        self.root.map_or(0, |r| self.count_leaf_nodes(r))
    }

    fn count_nodes(&self, idx: usize) -> usize {
        let node = &self.nodes[idx];
        match node.children_range() {
            None => usize::from(!node.is_deleted()),
            Some(range) => {
                let mut count = 1;
                for c in range {
                    count += self.count_nodes(c);
                }
                count
            }
        }
    }

    fn count_leaf_nodes(&self, idx: usize) -> usize {
        let node = &self.nodes[idx];
        match node.children_range() {
            None => usize::from(!node.is_deleted()),
            Some(range) => {
                let mut count = 0;
                for c in range {
                    count += self.count_leaf_nodes(c);
                }
                count
            }
        }
    }

    /// Computes the exact total number of nodes (leaves + branches) for a tree
    /// with `num_leaf_nodes` items and `node_capacity`.
    pub fn tree_size_for(node_capacity: usize, num_leaf_nodes: usize) -> usize {
        let mut nodes_in_tree = num_leaf_nodes;
        let mut nodes_without_parents = num_leaf_nodes;
        while nodes_without_parents > 1 {
            let num_slices = Self::slice_count_for(node_capacity, nodes_without_parents);
            let nodes_per_slice = Self::slice_capacity(nodes_without_parents, num_slices);
            let mut parent_nodes_added = 0;
            for _ in 0..num_slices {
                let nodes_in_slice = nodes_without_parents.min(nodes_per_slice);
                nodes_without_parents -= nodes_in_slice;
                parent_nodes_added +=
                    (nodes_in_slice as f64 / node_capacity as f64).ceil() as usize;
            }
            nodes_in_tree += parent_nodes_added;
            nodes_without_parents = parent_nodes_added;
        }
        nodes_in_tree
    }

    #[inline]
    fn slice_count_for(node_capacity: usize, num_nodes: usize) -> usize {
        let min_leaf_count = (num_nodes as f64 / node_capacity as f64).ceil();
        (min_leaf_count.sqrt().ceil() as usize).max(1)
    }

    #[inline]
    fn slice_capacity(num_nodes: usize, num_slices: usize) -> usize {
        (num_nodes as f64 / num_slices as f64).ceil() as usize
    }

    // ------------------------------------------------------------------------
    // Insertion
    // ------------------------------------------------------------------------

    /// Inserts `item` with bounds `item_bounds`. Null bounds are ignored.
    ///
    /// # Panics
    /// Panics if called after [`Self::build`] on a non-empty tree.
    pub fn insert(&mut self, item_bounds: &B::Bounds, item: T) {
        assert!(
            !self.is_built(),
            "Cannot insert items into a TemplateSTRtree after it has been built"
        );
        if !B::is_null(item_bounds) {
            self.nodes
                .push(TemplateSTRNode::new_leaf(item, item_bounds.clone()));
        }
    }

    /// Fallible version of [`Self::insert`].
    pub fn try_insert(&mut self, item_bounds: &B::Bounds, item: T) -> GeosResult<()> {
        if self.is_built() {
            return Err(GeosError::illegal_argument(
                "Cannot insert items into a TemplateSTRtree after it has been built",
            ));
        }
        if !B::is_null(item_bounds) {
            self.nodes
                .push(TemplateSTRNode::new_leaf(item, item_bounds.clone()));
        }
        Ok(())
    }

    /// Inserts an item implementing [`HasBounds<B>`] using its intrinsic bounds.
    #[inline]
    pub fn insert_bounded(&mut self, item: T)
    where
        T: HasBounds<B>,
    {
        let bounds = item.item_bounds();
        self.insert(&bounds, item);
    }

    // ------------------------------------------------------------------------
    // Bulk-load build
    // ------------------------------------------------------------------------

    /// Builds the tree hierarchy if it has not already been built.
    pub fn build(&mut self) {
        if self.is_built() || self.nodes.is_empty() {
            return;
        }

        self.num_items = self.nodes.len();
        let final_size = Self::tree_size_for(self.node_capacity, self.num_items);
        if self.nodes.capacity() < final_size {
            self.nodes.reserve(final_size - self.nodes.len());
        }

        let mut begin = 0usize;
        let mut number = self.num_items;
        while number > 1 {
            self.create_parent_nodes(begin, number);
            begin += number;
            number = self.nodes.len() - begin;
        }

        debug_assert_eq!(final_size, self.nodes.len());
        self.root = Some(self.nodes.len() - 1);
    }

    fn create_parent_nodes(&mut self, begin: usize, number: usize) {
        let num_slices = Self::slice_count_for(self.node_capacity, number);
        let nodes_per_slice = Self::slice_capacity(number, num_slices);

        let end = begin + number;
        Self::sort_nodes_x(&mut self.nodes[begin..end]);

        let mut start_of_slice = begin;
        for _ in 0..num_slices {
            let nodes_remaining = end - start_of_slice;
            let nodes_in_slice = nodes_remaining.min(nodes_per_slice);
            if nodes_in_slice == 0 {
                break;
            }
            let end_of_slice = start_of_slice + nodes_in_slice;
            self.add_parent_nodes_from_vertical_slice(start_of_slice, end_of_slice);
            start_of_slice = end_of_slice;
        }
    }

    fn add_parent_nodes_from_vertical_slice(&mut self, begin: usize, end: usize) {
        if B::TWO_DIMENSIONAL {
            Self::sort_nodes_y(&mut self.nodes[begin..end]);
        }

        let mut first_child = begin;
        while first_child < end {
            let children_remaining = end - first_child;
            let children_for_node = self.node_capacity.min(children_remaining);
            let last_child = first_child + children_for_node;

            let mut bounds = self.nodes[first_child].bounds.clone();
            for node in &self.nodes[first_child + 1..last_child] {
                B::expand_to_include(&mut bounds, &node.bounds);
            }
            self.nodes
                .push(TemplateSTRNode::new_branch(first_child, last_child, bounds));
            first_child = last_child;
        }
    }

    fn sort_nodes_x(slice: &mut [TemplateSTRNode<T, B>]) {
        slice.sort_unstable_by(|a, b| cmp_f64(B::get_x(&a.bounds), B::get_x(&b.bounds)));
    }

    fn sort_nodes_y(slice: &mut [TemplateSTRNode<T, B>]) {
        slice.sort_unstable_by(|a, b| cmp_f64(B::get_y(&a.bounds), B::get_y(&b.bounds)));
    }

    // ------------------------------------------------------------------------
    // Querying (&mut self auto-building and &self immutable built queries)
    // ------------------------------------------------------------------------

    /// Builds if needed and collects references to all items whose bounds
    /// intersect `query_env`.
    pub fn query<'a>(&'a mut self, query_env: &B::Bounds, results: &mut Vec<&'a T>) {
        self.build();
        self.query_built(query_env, results);
    }

    /// Builds if needed and returns all matching items in a new `Vec`.
    pub fn query_to_vec<'a>(&'a mut self, query_env: &B::Bounds) -> Vec<&'a T> {
        let mut results = Vec::new();
        self.query(query_env, &mut results);
        results
    }

    /// Builds if needed and visits all matching items via `visitor`.
    pub fn query_visitor(&mut self, query_env: &B::Bounds, visitor: &mut dyn ItemVisitor<T>) {
        self.build();
        self.query_built_visitor(query_env, visitor);
    }

    /// Builds if needed and invokes `f` on each matching item.
    pub fn query_with<F: FnMut(&T)>(&mut self, query_env: &B::Bounds, mut f: F) {
        self.build();
        self.query_built_while(query_env, |item| {
            f(item);
            true
        });
    }

    /// Builds if needed and invokes `f` on each matching item, stopping
    /// immediately when `f` returns `false`.
    pub fn query_while<F: FnMut(&T) -> bool>(&mut self, query_env: &B::Bounds, f: F) {
        self.build();
        self.query_built_while(query_env, f);
    }

    /// Builds if needed and invokes `f(bounds, item)` on each matching item,
    /// stopping immediately when `f` returns `false`.
    pub fn query_with_bounds<F: FnMut(&B::Bounds, &T) -> bool>(
        &mut self,
        query_env: &B::Bounds,
        f: F,
    ) {
        self.build();
        self.query_built_with_bounds(query_env, f);
    }

    /// Queries an already-built tree via `&self`, appending matching items to
    /// `results` (falls back to linear scan if unbuilt).
    pub fn query_built<'a>(&'a self, query_env: &B::Bounds, results: &mut Vec<&'a T>) {
        if self.is_empty() || B::is_null(query_env) {
            return;
        }
        let Some(root_idx) = self.root else {
            for node in &self.nodes {
                if !node.is_deleted() && node.bounds_intersect(query_env) {
                    if let Some(item) = node.item() {
                        results.push(item);
                    }
                }
            }
            return;
        };
        if self.nodes[root_idx].bounds_intersect(query_env) {
            self.collect_node(query_env, root_idx, results);
        }
    }

    /// Queries an already-built tree via `&self` returning a `Vec`.
    pub fn query_built_to_vec<'a>(&'a self, query_env: &B::Bounds) -> Vec<&'a T> {
        let mut results = Vec::new();
        self.query_built(query_env, &mut results);
        results
    }

    /// Queries an already-built tree via `&self` using an [`ItemVisitor`].
    pub fn query_built_visitor(&self, query_env: &B::Bounds, visitor: &mut dyn ItemVisitor<T>) {
        self.query_built_while(query_env, |item| {
            visitor.visit_item(item);
            true
        });
    }

    /// Queries an already-built tree via `&self` invoking closure `f`.
    pub fn query_built_with<F: FnMut(&T)>(&self, query_env: &B::Bounds, mut f: F) {
        self.query_built_while(query_env, |item| {
            f(item);
            true
        });
    }

    /// Queries an already-built tree via `&self`, stopping early if `f` returns
    /// `false`.
    pub fn query_built_while<F: FnMut(&T) -> bool>(&self, query_env: &B::Bounds, mut f: F) {
        self.query_built_with_bounds(query_env, |_, item| f(item));
    }

    /// Queries an already-built tree via `&self` with `(bounds, item)`,
    /// stopping early if `f` returns `false`.
    pub fn query_built_with_bounds<F: FnMut(&B::Bounds, &T) -> bool>(
        &self,
        query_env: &B::Bounds,
        mut f: F,
    ) {
        if self.is_empty() || B::is_null(query_env) {
            return;
        }
        let Some(root_idx) = self.root else {
            for node in &self.nodes {
                if !node.is_deleted() && node.bounds_intersect(query_env) {
                    if let Some(item) = node.item() {
                        if !f(&node.bounds, item) {
                            break;
                        }
                    }
                }
            }
            return;
        };
        let root_node = &self.nodes[root_idx];
        if !root_node.bounds_intersect(query_env) {
            return;
        }
        if root_node.is_leaf() {
            if let Some(item) = root_node.item() {
                f(&root_node.bounds, item);
            }
        } else {
            let _ = self.query_node(query_env, root_idx, &mut f);
        }
    }

    fn collect_node<'a>(
        &'a self,
        query_env: &B::Bounds,
        node_idx: usize,
        results: &mut Vec<&'a T>,
    ) {
        let node = &self.nodes[node_idx];
        match node.children_range() {
            None => {
                if let Some(item) = node.item() {
                    results.push(item);
                }
            }
            Some(range) => {
                self.collect_range(query_env, range.start, range.end, results);
            }
        }
    }

    fn collect_range<'a>(
        &'a self,
        query_env: &B::Bounds,
        start: usize,
        end: usize,
        results: &mut Vec<&'a T>,
    ) {
        for child in &self.nodes[start..end] {
            if !child.bounds_intersect(query_env) {
                continue;
            }
            match &child.body {
                NodeBody::Leaf(item) => results.push(item),
                NodeBody::Deleted => {}
                NodeBody::Branch { start, end } => {
                    self.collect_range(query_env, *start as usize, *end as usize, results);
                }
            }
        }
    }

    fn query_node<F: FnMut(&B::Bounds, &T) -> bool>(
        &self,
        query_env: &B::Bounds,
        node_idx: usize,
        visitor: &mut F,
    ) -> bool {
        let Some(range) = self.nodes[node_idx].children_range() else {
            return true;
        };
        self.query_node_range(query_env, range.start, range.end, visitor)
    }

    fn query_node_range<F: FnMut(&B::Bounds, &T) -> bool>(
        &self,
        query_env: &B::Bounds,
        start: usize,
        end: usize,
        visitor: &mut F,
    ) -> bool {
        for child in &self.nodes[start..end] {
            if !child.bounds_intersect(query_env) {
                continue;
            }
            match &child.body {
                NodeBody::Leaf(item) => {
                    if !visitor(&child.bounds, item) {
                        return false;
                    }
                }
                NodeBody::Deleted => {}
                NodeBody::Branch { start, end } => {
                    if !self.query_node_range(query_env, *start as usize, *end as usize, visitor) {
                        return false;
                    }
                }
            }
        }
        true
    }

    /// Queries all unordered pairs of active items whose bounds intersect,
    /// calling `visitor(a, b)` once per pair (`TemplateSTRtree::queryPairs`).
    ///
    /// Stops immediately if `visitor` returns `false`.
    pub fn query_pairs<F: FnMut(&T, &T) -> bool>(&mut self, visitor: F) {
        self.build();
        self.query_pairs_built(visitor);
    }

    /// Convenience wrapper around [`Self::query_pairs`] that visits all pairs
    /// without early termination.
    pub fn query_pairs_all<F: FnMut(&T, &T)>(&mut self, mut visitor: F) {
        self.query_pairs(|a, b| {
            visitor(a, b);
            true
        });
    }

    /// Immutable version of [`Self::query_pairs`] for an already-built tree.
    pub fn query_pairs_built<F: FnMut(&T, &T) -> bool>(&self, mut visitor: F) {
        if self.num_items < 2 {
            return;
        }
        let Some(root_idx) = self.root else {
            return;
        };
        for i in 0..self.num_items {
            if self.nodes[i].is_deleted() {
                continue;
            }
            if !self.query_pairs_node(i, root_idx, &mut visitor) {
                break;
            }
        }
    }

    fn query_pairs_node<F: FnMut(&T, &T) -> bool>(
        &self,
        query_idx: usize,
        search_idx: usize,
        visitor: &mut F,
    ) -> bool {
        let Some(range) = self.nodes[search_idx].children_range() else {
            return true;
        };
        let query_node = &self.nodes[query_idx];
        let query_bounds = &query_node.bounds;
        let Some(query_item) = query_node.item() else {
            return true;
        };

        for child_idx in range {
            let child = &self.nodes[child_idx];
            if child.is_leaf() {
                // Only visit leaf nodes with higher arena index to avoid duplicates.
                if child_idx > query_idx && child.bounds_intersect(query_bounds) {
                    if let Some(child_item) = child.item() {
                        if !visitor(query_item, child_item) {
                            return false;
                        }
                    }
                }
            } else if child.bounds_intersect(query_bounds)
                && !self.query_pairs_node(query_idx, child_idx, visitor)
            {
                return false;
            }
        }
        true
    }

    // ------------------------------------------------------------------------
    // Iteration
    // ------------------------------------------------------------------------

    /// Builds the tree if necessary and returns an iterator over all active
    /// items in STR spatial order (`TemplateSTRtree::items`).
    pub fn items(&mut self) -> TemplateSTRtreeItems<'_, T, B> {
        self.build();
        self.items_built()
    }

    /// Returns an iterator over active items in an already-built tree.
    pub fn items_built(&self) -> TemplateSTRtreeItems<'_, T, B> {
        let end = if self.is_built() {
            self.num_items
        } else {
            self.nodes.len()
        };
        TemplateSTRtreeItems {
            slice: &self.nodes[..end],
            pos: 0,
        }
    }

    /// Visits all active items inserted so far without building the tree
    /// (`TemplateSTRtree::iterate`).
    pub fn iterate(&self, visitor: &mut dyn ItemVisitor<T>) {
        self.iterate_with(|item| visitor.visit_item(item));
    }

    /// Closure convenience wrapper around [`Self::iterate`].
    pub fn iterate_with<F: FnMut(&T)>(&self, mut f: F) {
        let n = if self.is_built() {
            self.num_items
        } else {
            self.nodes.len()
        };
        for node in &self.nodes[..n] {
            if let Some(item) = node.item() {
                f(item);
            }
        }
    }

    // ------------------------------------------------------------------------
    // Removal
    // ------------------------------------------------------------------------

    /// Builds if needed and logically removes one item matching `item_env` and
    /// `item` (`TemplateSTRtree::remove`).
    pub fn remove(&mut self, item_env: &B::Bounds, item: &T) -> bool
    where
        T: PartialEq,
    {
        self.remove_by(item_env, |candidate| candidate == item)
    }

    /// Builds if needed and logically removes one item matching `item_env` and
    /// predicate `matches`.
    pub fn remove_by<F: FnMut(&T) -> bool>(
        &mut self,
        item_env: &B::Bounds,
        mut matches: F,
    ) -> bool {
        self.build();
        if B::is_null(item_env) {
            return false;
        }
        let Some(root_idx) = self.root else {
            return false;
        };
        if !self.nodes[root_idx].bounds_intersect(item_env) {
            return false;
        }
        if self.nodes[root_idx].is_leaf() {
            if self.nodes[root_idx].item().is_some_and(&mut matches) {
                self.nodes[root_idx].remove_item();
                self.num_deleted += 1;
                return true;
            }
            return false;
        }
        self.remove_in_node_by(item_env, root_idx, &mut matches)
    }

    fn remove_in_node_by<F: FnMut(&T) -> bool>(
        &mut self,
        query_env: &B::Bounds,
        node_idx: usize,
        matches: &mut F,
    ) -> bool {
        let Some(range) = self.nodes[node_idx].children_range() else {
            return false;
        };
        for child_idx in range {
            if !self.nodes[child_idx].bounds_intersect(query_env) {
                continue;
            }
            if self.nodes[child_idx].is_leaf() {
                if self.nodes[child_idx].item().is_some_and(&mut *matches) {
                    self.nodes[child_idx].remove_item();
                    self.num_deleted += 1;
                    return true;
                }
            } else if self.remove_in_node_by(query_env, child_idx, matches) {
                return true;
            }
        }
        false
    }

    // ------------------------------------------------------------------------
    // Nearest-neighbor & within-distance search
    // ------------------------------------------------------------------------

    /// Finds the two closest items within this tree.
    pub fn nearest_neighbour(
        &mut self,
        item_dist: &mut (impl ItemDistance<T> + ?Sized),
    ) -> Option<(&T, &T)> {
        self.build();
        TemplateSTRtreeDistance::nearest_neighbour(self, self, item_dist)
    }

    /// Immutable self-tree nearest-neighbor search on an already-built tree.
    pub fn nearest_neighbour_built(
        &self,
        item_dist: &mut (impl ItemDistance<T> + ?Sized),
    ) -> Option<(&T, &T)> {
        TemplateSTRtreeDistance::nearest_neighbour(self, self, item_dist)
    }

    /// Finds the nearest item in this tree to `(env, item)`.
    pub fn nearest_neighbour_item(
        &mut self,
        env: &B::Bounds,
        item: &T,
        item_dist: &mut (impl ItemDistance<T> + ?Sized),
    ) -> Option<&T> {
        self.build();
        TemplateSTRtreeDistance::nearest_neighbour_item(self, env, item, item_dist)
    }

    /// Immutable single-item nearest-neighbor search on an already-built tree.
    pub fn nearest_neighbour_item_built(
        &self,
        env: &B::Bounds,
        item: &T,
        item_dist: &mut (impl ItemDistance<T> + ?Sized),
    ) -> Option<&T> {
        TemplateSTRtreeDistance::nearest_neighbour_item(self, env, item, item_dist)
    }

    /// Fallible single-item nearest-neighbor search propagating errors from
    /// `item_dist`.
    pub fn try_nearest_neighbour_item(
        &mut self,
        env: &B::Bounds,
        item: &T,
        item_dist: &mut (impl TryItemDistance<T> + ?Sized),
    ) -> GeosResult<Option<&T>> {
        self.build();
        TemplateSTRtreeDistance::try_nearest_neighbour_item(
            self,
            env,
            item,
            item_dist,
            f64::INFINITY,
        )
    }

    /// Finds the closest pair of items between `self` and `other`.
    pub fn nearest_neighbour_tree<'a, 'b>(
        &'a mut self,
        other: &'b mut Self,
        item_dist: &mut (impl ItemDistance<T> + ?Sized),
    ) -> Option<(&'a T, &'b T)> {
        self.build();
        other.build();
        TemplateSTRtreeDistance::nearest_neighbour(self, other, item_dist)
    }

    /// Immutable two-tree nearest-neighbor search on already-built trees.
    pub fn nearest_neighbour_tree_built<'a, 'b>(
        &'a self,
        other: &'b Self,
        item_dist: &mut (impl ItemDistance<T> + ?Sized),
    ) -> Option<(&'a T, &'b T)> {
        TemplateSTRtreeDistance::nearest_neighbour(self, other, item_dist)
    }

    /// Immutable two-tree nearest-neighbor search returning `(distance, item1, item2)`.
    pub fn nearest_neighbour_tree_with_distance_built<'a, 'b>(
        &'a self,
        other: &'b Self,
        item_dist: &mut (impl ItemDistance<T> + ?Sized),
    ) -> Option<(f64, &'a T, &'b T)> {
        TemplateSTRtreeDistance::nearest_neighbour_with_distance(self, other, item_dist)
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
        TemplateSTRtreeDistance::try_nearest_neighbour(self, other, &mut adapted, max_distance)
            .ok()
            .flatten()
    }

    /// Fallible two-tree nearest-neighbor search propagating errors from
    /// `item_dist`.
    pub fn try_nearest_neighbour_tree<'a, 'b>(
        &'a mut self,
        other: &'b mut Self,
        item_dist: &mut (impl TryItemDistance<T> + ?Sized),
    ) -> GeosResult<Option<(&'a T, &'b T)>> {
        self.build();
        other.build();
        TemplateSTRtreeDistance::try_nearest_neighbour(self, other, item_dist, f64::INFINITY)
    }

    /// Tests whether any pair of items between `self` and `other` lies within
    /// `max_distance`.
    pub fn is_within_distance(
        &mut self,
        other: &mut Self,
        item_dist: &mut (impl ItemDistance<T> + ?Sized),
        max_distance: f64,
    ) -> bool {
        self.build();
        other.build();
        TemplateSTRtreeDistance::is_within_distance(self, other, item_dist, max_distance)
    }

    /// Immutable version of [`Self::is_within_distance`] for already-built trees.
    pub fn is_within_distance_built(
        &self,
        other: &Self,
        item_dist: &mut (impl ItemDistance<T> + ?Sized),
        max_distance: f64,
    ) -> bool {
        TemplateSTRtreeDistance::is_within_distance(self, other, item_dist, max_distance)
    }
}

impl<T, B: BoundsTraits> Default for TemplateSTRtree<T, B> {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl<T> SpatialIndex<T> for TemplateSTRtree<T, EnvelopeTraits> {
    #[inline]
    fn insert(&mut self, item_env: &Envelope, item: T) {
        TemplateSTRtree::insert(self, item_env, item);
    }

    #[inline]
    fn query<'a>(&'a mut self, search_env: &Envelope, matches: &mut Vec<&'a T>) {
        TemplateSTRtree::query(self, search_env, matches);
    }

    #[inline]
    fn query_visitor(&mut self, search_env: &Envelope, visitor: &mut dyn ItemVisitor<T>) {
        TemplateSTRtree::query_visitor(self, search_env, visitor);
    }

    #[inline]
    fn remove(&mut self, item_env: &Envelope, item: &T) -> bool
    where
        T: PartialEq,
    {
        TemplateSTRtree::remove(self, item_env, item)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;
    use crate::geom::GeometryFactory;
    use crate::index::strtree::distance::{
        FnItemDistance, FnTryItemDistance, GeometryItemDistance,
    };

    #[test]
    fn template_strtree_exact_preallocation_and_capacities() {
        assert!(TemplateSTRtree::<i32>::with_capacity(0).is_err());
        assert!(TemplateSTRtree::<i32>::with_capacity(1).is_err());

        for &cap in &[2usize, 4, 10] {
            for &n in &[0usize, 1, 2, 3, 9, 10, 11, 25, 100, 333] {
                let expected_size = TemplateSTRtree::<usize>::tree_size_for(cap, n);
                let mut tree = TemplateSTRtree::<usize>::with_capacities(cap, n).unwrap();
                let init_cap = tree.nodes.capacity();
                for i in 0..n {
                    let x = (i % 17) as f64;
                    let y = (i / 17) as f64;
                    tree.insert(&Envelope::from_xy(x, x + 0.5, y, y + 0.5), i);
                }
                tree.build();
                assert_eq!(tree.nodes().len(), expected_size);
                assert_eq!(tree.nodes.capacity(), init_cap, "no reallocation expected");
                assert_eq!(tree.num_leaf_nodes(), n);
                assert_eq!(tree.len(), n);
            }
        }
    }

    #[test]
    fn template_strtree_interval_1d_mode() {
        let mut tree = TemplateSTRtree::<usize, IntervalTraits>::with_capacity(4).unwrap();
        let intervals: Vec<Interval> = (0..100)
            .map(|i| Interval::new(i as f64 * 1.5, i as f64 * 1.5 + 3.0))
            .collect();
        for (i, iv) in intervals.iter().enumerate() {
            tree.insert(iv, i);
        }

        let q = Interval::new(30.0, 40.0);
        let mut got: Vec<usize> = tree.query_to_vec(&q).into_iter().copied().collect();
        got.sort_unstable();
        let expected: Vec<usize> = intervals
            .iter()
            .enumerate()
            .filter(|(_, iv)| iv.intersects(&q))
            .map(|(i, _)| i)
            .collect();
        assert_eq!(got, expected);

        // 1D nearest neighbour
        let mut iv_dist =
            FnItemDistance::new(|&a: &usize, &b: &usize| intervals[a].distance(&intervals[b]));
        let q_iv = Interval::new(50.0, 50.0);
        let mut item_iv_dist = FnItemDistance::new(|&a: &usize, &b: &usize| {
            let ia = if a == usize::MAX { q_iv } else { intervals[a] };
            let ib = if b == usize::MAX { q_iv } else { intervals[b] };
            ia.distance(&ib)
        });
        let nearest = *tree
            .nearest_neighbour_item(&q_iv, &usize::MAX, &mut item_iv_dist)
            .unwrap();
        assert_eq!(intervals[nearest].distance(&q_iv), 0.0);
        let _ = &mut iv_dist;
    }

    #[test]
    fn template_strtree_query_pairs_and_early_abort() {
        let mut tree = TemplateSTRtree::<usize>::with_capacity(4).unwrap();
        let mut envs = Vec::new();
        for i in 0..60 {
            let x = (i % 10) as f64 * 1.0;
            let y = (i / 10) as f64 * 1.0;
            let e = Envelope::from_xy(x, x + 1.5, y, y + 1.5);
            tree.insert(&e, i);
            envs.push(e);
        }

        let mut got_pairs = Vec::new();
        tree.query_pairs_all(|&a, &b| {
            got_pairs.push((a.min(b), a.max(b)));
        });
        got_pairs.sort_unstable();

        let mut expected_pairs = Vec::new();
        for i in 0..envs.len() {
            for j in i + 1..envs.len() {
                if envs[i].intersects(&envs[j]) {
                    expected_pairs.push((i, j));
                }
            }
        }
        assert_eq!(got_pairs, expected_pairs);

        // Early abort after 5 pairs
        let mut limited = 0usize;
        tree.query_pairs(|_, _| {
            limited += 1;
            limited < 5
        });
        assert_eq!(limited, 5);

        // Early abort on range query
        let mut hits = 0usize;
        tree.query_while(&Envelope::from_xy(0.0, 20.0, 0.0, 20.0), |_| {
            hits += 1;
            hits < 3
        });
        assert_eq!(hits, 3);
    }

    #[test]
    fn template_strtree_scenario_remove_query_nearest_iterate_and_clone() {
        let gf = GeometryFactory::new();
        let geoms: Vec<Geometry> = (0..50)
            .map(|i| {
                let x = ((i * 19) % 50) as f64;
                let y = ((i * 31) % 50) as f64;
                gf.create_point_xy(CoordinateXY::new(x, y)).into()
            })
            .collect();

        let mut tree = TemplateSTRtree::<usize>::with_capacity(4).unwrap();
        for (i, g) in geoms.iter().enumerate() {
            tree.insert(g.envelope_internal(), i);
        }

        // iterate before build must not build
        let mut pre_count = 0usize;
        tree.iterate_with(|_| pre_count += 1);
        assert!(!tree.is_built());
        assert_eq!(pre_count, 50);

        // Clone after build and ensure clones are completely independent
        tree.build();
        let mut cloned = tree.clone();

        // Remove 10 items from original tree
        for i in (0..50).step_by(5) {
            assert!(tree.remove(geoms[i].envelope_internal(), &i));
            assert!(!tree.remove(geoms[i].envelope_internal(), &i));
        }
        assert_eq!(tree.len(), 40);
        assert_eq!(cloned.len(), 50);

        // Remaining items via iterate and items()
        let mut remaining_iter: Vec<usize> = Vec::new();
        tree.iterate_with(|&i| remaining_iter.push(i));
        remaining_iter.sort_unstable();
        let mut remaining_items: Vec<usize> = tree.items().copied().collect();
        remaining_items.sort_unstable();
        assert_eq!(remaining_iter, remaining_items);
        assert_eq!(remaining_iter.len(), 40);
        for i in (0..50).step_by(5) {
            assert!(!remaining_iter.contains(&i));
        }

        // Nearest neighbor after removals must never return a deleted item
        let query_pt: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        let gdist = GeometryItemDistance::new();
        let mut idx_dist = FnItemDistance::new(|&a: &usize, &b: &usize| {
            let ga = if a == usize::MAX {
                &query_pt
            } else {
                &geoms[a]
            };
            let gb = if b == usize::MAX {
                &query_pt
            } else {
                &geoms[b]
            };
            gdist.geometry_distance(ga, gb)
        });
        let nearest = *tree
            .nearest_neighbour_item(query_pt.envelope_internal(), &usize::MAX, &mut idx_dist)
            .unwrap();
        assert_ne!(nearest % 5, 0, "deleted item must not be returned");
        let got_d = gdist.geometry_distance(&geoms[nearest], &query_pt);
        let expected_d = remaining_iter
            .iter()
            .map(|&i| gdist.geometry_distance(&geoms[i], &query_pt))
            .fold(f64::INFINITY, f64::min);
        assert!((got_d - expected_d).abs() < 1e-12);

        // is_within_distance after removing ALL items from tree must return false
        for &i in &remaining_iter {
            assert!(tree.remove(geoms[i].envelope_internal(), &i));
        }
        assert!(tree.is_empty());
        assert!(!tree.is_within_distance(&mut cloned, &mut idx_dist, 1_000_000.0));
        assert!(tree
            .nearest_neighbour_item(query_pt.envelope_internal(), &usize::MAX, &mut idx_dist)
            .is_none());

        // Fallible callback propagation on cloned tree
        let mut err_dist = FnTryItemDistance::new(|_: &usize, _: &usize| {
            Err(GeosError::illegal_state("custom distance failure"))
        });
        assert!(cloned
            .try_nearest_neighbour_item(query_pt.envelope_internal(), &usize::MAX, &mut err_dist)
            .is_err());
    }

    #[test]
    fn template_strtree_5000_item_scaling_and_shared_queries() {
        let mut tree = TemplateSTRtree::<usize>::with_capacities(10, 5000).unwrap();
        let mut seed: u64 = 0x1337_cafe_beef_0001;
        let mut envs = Vec::with_capacity(5000);
        for i in 0..5000 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let x = ((seed >> 33) % 1000) as f64;
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let y = ((seed >> 33) % 1000) as f64;
            let e = Envelope::from_xy(x, x + 2.0, y, y + 2.0);
            tree.insert(&e, i);
            envs.push(e);
        }
        tree.build();

        // Shared &self queries (safe for concurrent readers)
        let q = Envelope::from_xy(250.0, 265.0, 400.0, 415.0);
        let mut got: Vec<usize> = tree.query_built_to_vec(&q).into_iter().copied().collect();
        got.sort_unstable();
        let expected: Vec<usize> = envs
            .iter()
            .enumerate()
            .filter(|(_, e)| e.intersects(&q))
            .map(|(i, _)| i)
            .collect();
        assert_eq!(got, expected);

        // Shared &self nearest neighbor
        let q_env = Envelope::from_xy(500.5, 500.5, 500.5, 500.5);
        let mut dist = FnItemDistance::new(|&a: &usize, &b: &usize| {
            let ea = if a == usize::MAX { &q_env } else { &envs[a] };
            let eb = if b == usize::MAX { &q_env } else { &envs[b] };
            ea.distance(eb)
        });
        let nearest = *tree
            .nearest_neighbour_item_built(&q_env, &usize::MAX, &mut dist)
            .unwrap();
        let brute = envs
            .iter()
            .map(|e| e.distance(&q_env))
            .fold(f64::INFINITY, f64::min);
        assert!((envs[nearest].distance(&q_env) - brute).abs() < 1e-12);
    }
}
