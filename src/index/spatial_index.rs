//! Core spatial indexing traits matching GEOS 3.15.1
//! (`include/geos/index/ItemVisitor.h`, `include/geos/index/SpatialIndex.h`).

use crate::core::Envelope;

/// A visitor for items returned by a spatial index query
/// (`geos::index::ItemVisitor`).
pub trait ItemVisitor<T> {
    /// Visits a single item matched by a spatial index query.
    fn visit_item(&mut self, item: &T);
}

impl<T, V: ItemVisitor<T> + ?Sized> ItemVisitor<T> for &mut V {
    #[inline]
    fn visit_item(&mut self, item: &T) {
        (**self).visit_item(item);
    }
}

/// Closure adapter implementing [`ItemVisitor`].
#[derive(Debug, Clone)]
pub struct FnItemVisitor<F>(pub F);

impl<F> FnItemVisitor<F> {
    /// Creates a new [`FnItemVisitor`] wrapping closure `f`.
    #[inline]
    pub const fn new(f: F) -> Self {
        Self(f)
    }
}

impl<T, F: FnMut(&T)> ItemVisitor<T> for FnItemVisitor<F> {
    #[inline]
    fn visit_item(&mut self, item: &T) {
        (self.0)(item);
    }
}

/// Basic insertion, range-query, and removal operations supported by 2D
/// spatial index structures (`geos::index::SpatialIndex`).
///
/// A spatial index typically provides a primary filter for range rectangle
/// queries. Some implementations (such as `Quadtree`) may return candidate
/// items whose envelopes do not actually intersect `search_env`; callers
/// perform any required secondary filtering.
///
/// Query methods take `&mut self` because bulk-loaded indexes (such as
/// `STRtree` and `SimpleSTRtree`) lazily build their tree on the first query,
/// matching C++ GEOS without requiring interior mutability.
pub trait SpatialIndex<T> {
    /// Adds a spatial item with an extent specified by `item_env` to the index.
    fn insert(&mut self, item_env: &Envelope, item: T);

    /// Queries the index for all items whose extents may intersect `search_env`,
    /// appending references to matching items into `matches`.
    fn query<'a>(&'a mut self, search_env: &Envelope, matches: &mut Vec<&'a T>);

    /// Queries the index for all items whose extents may intersect `search_env`
    /// and invokes `visitor` on each found item.
    fn query_visitor(&mut self, search_env: &Envelope, visitor: &mut dyn ItemVisitor<T>);

    /// Removes a single item matching `item_env` and `item` from the index.
    ///
    /// Returns `true` if the item was found and removed, or `false` otherwise.
    fn remove(&mut self, item_env: &Envelope, item: &T) -> bool
    where
        T: PartialEq;

    /// Convenience wrapper around [`Self::query`] returning a newly allocated
    /// vector of matching item references.
    fn query_to_vec<'a>(&'a mut self, search_env: &Envelope) -> Vec<&'a T> {
        let mut matches = Vec::new();
        self.query(search_env, &mut matches);
        matches
    }

    /// Convenience wrapper around [`Self::query_visitor`] accepting a closure.
    fn query_with<F>(&mut self, search_env: &Envelope, f: F)
    where
        Self: Sized,
        F: FnMut(&T),
    {
        let mut visitor = FnItemVisitor::new(f);
        self.query_visitor(search_env, &mut visitor);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Simple in-memory reference implementation to verify trait ergonomics,
    /// object safety (`dyn SpatialIndex<T>`), and visitor adapters.
    struct LinearIndex<T> {
        entries: Vec<(Envelope, T)>,
    }

    impl<T> LinearIndex<T> {
        fn new() -> Self {
            Self {
                entries: Vec::new(),
            }
        }
    }

    impl<T> SpatialIndex<T> for LinearIndex<T> {
        fn insert(&mut self, item_env: &Envelope, item: T) {
            self.entries.push((*item_env, item));
        }

        fn query<'a>(&'a mut self, search_env: &Envelope, matches: &mut Vec<&'a T>) {
            for (env, item) in &self.entries {
                if env.intersects(search_env) {
                    matches.push(item);
                }
            }
        }

        fn query_visitor(&mut self, search_env: &Envelope, visitor: &mut dyn ItemVisitor<T>) {
            for (env, item) in &self.entries {
                if env.intersects(search_env) {
                    visitor.visit_item(item);
                }
            }
        }

        fn remove(&mut self, item_env: &Envelope, item: &T) -> bool
        where
            T: PartialEq,
        {
            if let Some(pos) = self
                .entries
                .iter()
                .position(|(env, candidate)| env.intersects(item_env) && candidate == item)
            {
                self.entries.remove(pos);
                true
            } else {
                false
            }
        }
    }

    struct CountingVisitor {
        count: usize,
        sum: i32,
    }

    impl ItemVisitor<i32> for CountingVisitor {
        fn visit_item(&mut self, item: &i32) {
            self.count += 1;
            self.sum += *item;
        }
    }

    #[test]
    fn trait_operations_and_visitors() {
        let mut idx = LinearIndex::new();
        idx.insert(&Envelope::from_xy(0.0, 2.0, 0.0, 2.0), 10);
        idx.insert(&Envelope::from_xy(1.0, 3.0, 1.0, 3.0), 20);
        idx.insert(&Envelope::from_xy(10.0, 12.0, 10.0, 12.0), 30);

        let search = Envelope::from_xy(1.5, 2.5, 1.5, 2.5);
        assert_eq!(idx.query_to_vec(&search), vec![&10, &20]);

        // Concrete ItemVisitor and &mut V forwarding
        let mut cv = CountingVisitor { count: 0, sum: 0 };
        let cv_ref = &mut cv;
        idx.query_visitor(&search, cv_ref);
        assert_eq!(cv.count, 2);
        assert_eq!(cv.sum, 30);

        // Closure convenience method
        let mut seen = Vec::new();
        idx.query_with(&search, |v| seen.push(*v));
        assert_eq!(seen, vec![10, 20]);

        // Removal
        assert!(idx.remove(&Envelope::from_xy(0.0, 2.0, 0.0, 2.0), &10));
        assert!(!idx.remove(&Envelope::from_xy(0.0, 2.0, 0.0, 2.0), &10));
        assert_eq!(idx.query_to_vec(&search), vec![&20]);
    }

    #[test]
    fn spatial_index_is_object_safe_and_works_with_non_partial_eq() {
        #[derive(Debug)]
        struct OpaqueItem(usize);

        let mut concrete = LinearIndex::new();
        let dyn_idx: &mut dyn SpatialIndex<OpaqueItem> = &mut concrete;
        dyn_idx.insert(&Envelope::from_xy(0.0, 5.0, 0.0, 5.0), OpaqueItem(7));
        dyn_idx.insert(&Envelope::from_xy(10.0, 15.0, 10.0, 15.0), OpaqueItem(9));

        let mut matches = Vec::new();
        dyn_idx.query(&Envelope::from_xy(2.0, 3.0, 2.0, 3.0), &mut matches);
        assert_eq!(matches.len(), 1);
        assert_eq!(matches[0].0, 7);

        let mut ids = Vec::new();
        let mut vis = FnItemVisitor::new(|it: &OpaqueItem| ids.push(it.0));
        dyn_idx.query_visitor(&Envelope::from_xy(0.0, 20.0, 0.0, 20.0), &mut vis);
        assert_eq!(ids, vec![7, 9]);

        // Object-safe remove with T: PartialEq
        let mut eq_idx = LinearIndex::new();
        let dyn_eq: &mut dyn SpatialIndex<usize> = &mut eq_idx;
        let e = Envelope::from_xy(0.0, 1.0, 0.0, 1.0);
        dyn_eq.insert(&e, 42);
        assert!(dyn_eq.remove(&e, &42));
        assert!(dyn_eq.query_to_vec(&e).is_empty());
    }
}
