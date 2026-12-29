//! One-dimensional STR-packed R-tree (`SIRtree`) and 1D [`Interval`] bounds
//! matching GEOS 3.15.1 (`Interval.h/cpp`, `SIRtree.h/cpp`).

use std::fmt;

use crate::core::GeosResult;

use crate::index::spatial_index::ItemVisitor;
use crate::index::strtree::abstract_strtree::{
    AbstractSTRtree, BoundableId, ItemsTree, ItemsTreeRef, StrBounds,
};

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

/// A contiguous portion of 1D space (`geos::index::strtree::Interval`).
///
/// Used by [`SIRtree`] and 1D [`crate::index::strtree::TemplateSTRtree`] with
/// [`crate::index::strtree::IntervalTraits`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Interval {
    min: f64,
    max: f64,
}

impl Interval {
    /// Creates an interval `[min, max]`.
    ///
    /// # Panics
    /// Panics in debug builds if neither endpoint is `NaN` and `min > max`,
    /// matching C++ `Interval::Interval(double, double)`.
    #[inline]
    pub fn new(min: f64, max: f64) -> Self {
        debug_assert!(min.is_nan() || max.is_nan() || min <= max);
        Self { min, max }
    }

    /// Creates an interval from two possibly unordered endpoints `x1` and `x2`.
    #[inline]
    pub fn from_endpoints(x1: f64, x2: f64) -> Self {
        Self {
            min: cpp_min(x1, x2),
            max: cpp_max(x1, x2),
        }
    }

    /// Creates a zero-width point interval `[x, x]`.
    #[inline]
    pub const fn point(x: f64) -> Self {
        Self { min: x, max: x }
    }

    /// Returns the lower bound (`Interval::getMin`).
    #[inline]
    pub const fn min(&self) -> f64 {
        self.min
    }

    /// Returns the upper bound (`Interval::getMax`).
    #[inline]
    pub const fn max(&self) -> f64 {
        self.max
    }

    /// Returns `max - min` (`Interval::getWidth`).
    #[inline]
    pub fn width(&self) -> f64 {
        self.max - self.min
    }

    /// Returns `(min + max) / 2.0` (`Interval::getCentre`).
    #[inline]
    pub fn centre(&self) -> f64 {
        (self.min + self.max) / 2.0
    }

    /// Alias for [`Self::centre`].
    #[inline]
    pub fn center(&self) -> f64 {
        self.centre()
    }

    /// Expands this interval in place to include `other`
    /// (`Interval::expandToInclude`).
    #[inline]
    pub fn expand_to_include(&mut self, other: &Self) -> &mut Self {
        self.max = cpp_max(self.max, other.max);
        self.min = cpp_min(self.min, other.min);
        self
    }

    /// Tests whether this interval intersects `other` (`Interval::intersects`).
    #[inline]
    pub fn intersects(&self, other: &Self) -> bool {
        !(other.min > self.max || other.max < self.min)
    }

    /// Tests exact endpoint equality (`Interval::equals`).
    #[inline]
    pub fn equals(&self, other: &Self) -> bool {
        self.min == other.min && self.max == other.max
    }

    /// Computes the minimum 1D distance between this interval and `other`.
    #[inline]
    pub fn distance(&self, other: &Self) -> f64 {
        cpp_max(0.0, cpp_max(self.min - other.max, other.min - self.max))
    }

    /// Computes the maximum 1D distance between any point in `self` and any
    /// point in `other`.
    #[inline]
    pub fn max_distance(&self, other: &Self) -> f64 {
        cpp_max(self.max, other.max) - cpp_min(self.min, other.min)
    }
}

impl fmt::Display for Interval {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "[{}, {}]", self.min, self.max)
    }
}

impl StrBounds for Interval {
    #[inline]
    fn intersects(a: &Self, b: &Self) -> bool {
        a.intersects(b)
    }

    #[inline]
    fn expand_to_include(target: &mut Self, other: &Self) {
        target.expand_to_include(other);
    }

    #[inline]
    fn sort_key_y(bounds: &Self) -> f64 {
        bounds.centre()
    }
}

/// One-dimensional version of an STR-packed R-tree ("Sort-Interval-Recursive")
/// (`geos::index::strtree::SIRtree`).
#[derive(Debug, Clone)]
pub struct SIRtree<T> {
    inner: AbstractSTRtree<T, Interval>,
}

impl<T> SIRtree<T> {
    /// Default maximum number of children per node (`10`).
    pub const DEFAULT_NODE_CAPACITY: usize = AbstractSTRtree::<T, Interval>::DEFAULT_NODE_CAPACITY;

    /// Constructs a `SIRtree` with the default node capacity (`10`).
    #[inline]
    pub fn new() -> Self {
        Self {
            inner: AbstractSTRtree::new(),
        }
    }

    /// Constructs a `SIRtree` with the specified maximum `node_capacity`
    /// (must be at least `2`).
    pub fn with_capacity(node_capacity: usize) -> GeosResult<Self> {
        Ok(Self {
            inner: AbstractSTRtree::with_capacity(node_capacity)?,
        })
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

    /// Builds the SIR-tree if not already built.
    #[inline]
    pub fn build(&mut self) {
        self.inner.build();
    }

    /// Inserts `item` associated with the 1D interval spanning `x1` and `x2`
    /// (endpoints may be in either order).
    #[inline]
    pub fn insert(&mut self, x1: f64, x2: f64, item: T) {
        self.inner.insert(Interval::from_endpoints(x1, x2), item);
    }

    /// Fallible version of [`Self::insert`] returning an error if the tree is
    /// already built.
    #[inline]
    pub fn try_insert(&mut self, x1: f64, x2: f64, item: T) -> GeosResult<()> {
        self.inner
            .try_insert(Interval::from_endpoints(x1, x2), item)
    }

    /// Inserts `item` with an explicit [`Interval`].
    #[inline]
    pub fn insert_interval(&mut self, interval: Interval, item: T) {
        self.inner.insert(interval, item);
    }

    /// Appends references to all items whose intervals intersect `[min(x1, x2), max(x1, x2)]`.
    #[inline]
    pub fn query<'a>(&'a mut self, x1: f64, x2: f64, matches: &mut Vec<&'a T>) {
        let interval = Interval::from_endpoints(x1, x2);
        self.inner.query(&interval, matches);
    }

    /// Returns all items whose intervals intersect `[min(x1, x2), max(x1, x2)]`.
    #[inline]
    pub fn query_to_vec(&mut self, x1: f64, x2: f64) -> Vec<&T> {
        let interval = Interval::from_endpoints(x1, x2);
        self.inner.query_to_vec(&interval)
    }

    /// Returns all items whose intervals intersect the point `x`
    /// (`SIRtree::query(double x)`).
    #[inline]
    pub fn query_point(&mut self, x: f64) -> Vec<&T> {
        self.query_to_vec(x, x)
    }

    /// Visits all items whose intervals intersect `[min(x1, x2), max(x1, x2)]`.
    #[inline]
    pub fn query_visitor(&mut self, x1: f64, x2: f64, visitor: &mut dyn ItemVisitor<T>) {
        let interval = Interval::from_endpoints(x1, x2);
        self.inner.query_visitor(&interval, visitor);
    }

    /// Invokes closure `f` for every item intersecting `[min(x1, x2), max(x1, x2)]`.
    #[inline]
    pub fn query_with<F: FnMut(&T)>(&mut self, x1: f64, x2: f64, f: F) {
        let interval = Interval::from_endpoints(x1, x2);
        self.inner.query_with(&interval, f);
    }

    /// Queries an already-built `SIRtree` through `&self`.
    #[inline]
    pub fn query_built<'a>(&'a self, x1: f64, x2: f64, matches: &mut Vec<&'a T>) {
        let interval = Interval::from_endpoints(x1, x2);
        self.inner.query_built(&interval, matches);
    }

    /// Removes an item matching `[min(x1, x2), max(x1, x2)]` and `item`.
    #[inline]
    pub fn remove(&mut self, x1: f64, x2: f64, item: &T) -> bool
    where
        T: PartialEq,
    {
        let interval = Interval::from_endpoints(x1, x2);
        self.inner.remove(&interval, item)
    }

    /// Removes an item matching `[min(x1, x2), max(x1, x2)]` and predicate `matches`.
    #[inline]
    pub fn remove_by<F: FnMut(&T) -> bool>(&mut self, x1: f64, x2: f64, matches: F) -> bool {
        let interval = Interval::from_endpoints(x1, x2);
        self.inner.remove_by(&interval, matches)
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

    /// Returns all boundables at `level` (`-1` for items, `>= 0` for nodes).
    #[inline]
    pub fn boundables_at_level(&mut self, level: i32) -> Vec<BoundableId> {
        self.inner.boundables_at_level(level)
    }

    /// Returns the nested item hierarchy.
    #[inline]
    pub fn items_tree(&mut self) -> ItemsTreeRef<'_, T> {
        self.inner.items_tree()
    }

    /// Returns a cloned nested item hierarchy.
    #[inline]
    pub fn items_tree_cloned(&mut self) -> ItemsTree<T>
    where
        T: Clone,
    {
        self.inner.items_tree_cloned()
    }
}

impl<T> Default for SIRtree<T> {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interval_operations() {
        let mut a = Interval::new(1.0, 5.0);
        let b = Interval::from_endpoints(8.0, 4.0);
        assert_eq!(a.min(), 1.0);
        assert_eq!(a.max(), 5.0);
        assert_eq!(a.width(), 4.0);
        assert_eq!(a.centre(), 3.0);
        assert_eq!(b.min(), 4.0);
        assert_eq!(b.max(), 8.0);
        assert!(a.intersects(&b));
        assert_eq!(a.distance(&b), 0.0);
        assert_eq!(a.max_distance(&b), 7.0);

        let c = Interval::new(10.0, 12.0);
        assert!(!a.intersects(&c));
        assert_eq!(a.distance(&c), 5.0);
        assert_eq!(a.max_distance(&c), 11.0);

        a.expand_to_include(&c);
        assert!(a.equals(&Interval::new(1.0, 12.0)));
    }

    #[test]
    fn sirtree_matches_brute_force_across_scales() {
        // Test boundary counts: 0, 1, capacity, capacity+1, and 500 items.
        for &n in &[0usize, 1, 2, 4, 5, 10, 11, 500] {
            let mut tree = SIRtree::with_capacity(4).unwrap();
            let mut intervals = Vec::with_capacity(n);
            // Deterministic pseudo-random intervals
            let mut seed: u64 = 0x1234_5678_9abc_def0 ^ (n as u64);
            for i in 0..n {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                let a = ((seed >> 33) % 1000) as f64 * 0.1;
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                let b = a + ((seed >> 33) % 100) as f64 * 0.1;
                // Insert reversed on odd indices to test auto-ordering
                if i % 2 == 1 {
                    tree.insert(b, a, i);
                } else {
                    tree.insert(a, b, i);
                }
                intervals.push((Interval::new(a, b), i));
            }

            for q in 0..25 {
                let q1 = (q * 4) as f64;
                let q2 = q1 + 6.5;
                let q_int = Interval::new(q1, q2);

                let mut got: Vec<usize> = tree.query_to_vec(q1, q2).into_iter().copied().collect();
                got.sort_unstable();

                let mut expected: Vec<usize> = intervals
                    .iter()
                    .filter(|(iv, _)| iv.intersects(&q_int))
                    .map(|(_, id)| *id)
                    .collect();
                expected.sort_unstable();
                assert_eq!(got, expected, "mismatch for n={n}, q={q}");

                // Point query
                let mut got_pt: Vec<usize> = tree.query_point(q1).into_iter().copied().collect();
                got_pt.sort_unstable();
                let pt_int = Interval::point(q1);
                let mut exp_pt: Vec<usize> = intervals
                    .iter()
                    .filter(|(iv, _)| iv.intersects(&pt_int))
                    .map(|(_, id)| *id)
                    .collect();
                exp_pt.sort_unstable();
                assert_eq!(got_pt, exp_pt);
            }
        }
    }

    #[test]
    fn sirtree_remove_and_iterate() {
        let mut tree = SIRtree::with_capacity(3).unwrap();
        tree.insert(0.0, 5.0, "a");
        tree.insert(2.0, 7.0, "b");
        tree.insert(6.0, 10.0, "c");
        tree.insert(8.0, 12.0, "d");

        assert!(tree.remove(2.0, 7.0, &"b"));
        assert!(!tree.remove(2.0, 7.0, &"b"));
        assert_eq!(tree.len(), 3);

        let hits = tree.query_to_vec(3.0, 4.0);
        assert_eq!(hits, vec![&"a"]);

        let mut remaining = Vec::new();
        tree.iterate_with(|&s| remaining.push(s));
        remaining.sort_unstable();
        assert_eq!(remaining, vec!["a", "c", "d"]);
    }
}
