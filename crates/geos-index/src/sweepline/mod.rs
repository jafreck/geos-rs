//! Sweep-line interval overlap index matching GEOS 3.15.1
//! (`include/geos/index/sweepline/SweepLineInterval.h`, `SweepLineEvent.h`,
//! `SweepLineOverlapAction.h`, `SweepLineIndex.h` and corresponding `.cpp` files).

use std::cmp::Ordering;

/// Total ordering on `f64` matching IEEE-754 `<` / `>` for all finite/infinite
/// values (treating `-0.0 == +0.0`) while remaining panic-free on `NaN`.
#[inline]
fn cmp_f64_canonical(a: f64, b: f64) -> Ordering {
    let a = if a == 0.0 { 0.0 } else { a };
    let b = if b == 0.0 { 0.0 } else { b };
    a.total_cmp(&b)
}

/// A 1-dimensional closed interval `[min, max]` with an associated payload
/// (`geos::index::sweepline::SweepLineInterval`).
#[derive(Debug, Clone, PartialEq)]
pub struct SweepLineInterval<T = ()> {
    min: f64,
    max: f64,
    item: T,
}

impl<T> SweepLineInterval<T> {
    /// Creates a new [`SweepLineInterval`], automatically ordering `min <= max`
    /// (`SweepLineInterval::SweepLineInterval`).
    #[inline]
    pub fn new(new_min: f64, new_max: f64, item: T) -> Self {
        let min = if new_min < new_max { new_min } else { new_max };
        let max = if new_max > new_min { new_max } else { new_min };
        Self { min, max, item }
    }

    /// Returns the lower bound of this interval (`SweepLineInterval::getMin`).
    #[inline]
    pub fn min(&self) -> f64 {
        self.min
    }

    /// Returns the upper bound of this interval (`SweepLineInterval::getMax`).
    #[inline]
    pub fn max(&self) -> f64 {
        self.max
    }

    /// Returns a reference to the item stored in this interval
    /// (`SweepLineInterval::getItem`).
    #[inline]
    pub fn item(&self) -> &T {
        &self.item
    }

    /// Consumes this interval and returns its stored item.
    #[inline]
    pub fn into_item(self) -> T {
        self.item
    }
}

impl SweepLineInterval<()> {
    /// Creates a payload-free [`SweepLineInterval`] covering `[min, max]`.
    #[inline]
    pub fn from_bounds(min: f64, max: f64) -> Self {
        Self::new(min, max, ())
    }
}

/// Kind of sweep-line event (`SweepLineEvent::INSERT_EVENT`, `DELETE_EVENT`).
///
/// `Insert` orders before `Delete` at the same x-coordinate so intervals that
/// start and end at the same x-value (including degenerate point intervals)
/// are properly detected as overlapping.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(u8)]
pub enum SweepLineEventType {
    /// Start of an interval (`INSERT_EVENT = 1`).
    Insert = 1,
    /// End of an interval (`DELETE_EVENT = 2`).
    Delete = 2,
}

/// An event on the sweep line corresponding to either the start (`Insert`) or
/// end (`Delete`) of a [`SweepLineInterval`] (`geos::index::sweepline::SweepLineEvent`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SweepLineEvent {
    x_value: f64,
    event_type: SweepLineEventType,
    interval_index: usize,
    delete_event_index: usize,
}

impl SweepLineEvent {
    /// Creates an [`SweepLineEventType::Insert`] event at `x` for `interval_index`.
    #[inline]
    pub const fn new_insert(x: f64, interval_index: usize) -> Self {
        Self {
            x_value: x,
            event_type: SweepLineEventType::Insert,
            interval_index,
            delete_event_index: 0,
        }
    }

    /// Creates a [`SweepLineEventType::Delete`] event at `x` for `interval_index`.
    #[inline]
    pub const fn new_delete(x: f64, interval_index: usize) -> Self {
        Self {
            x_value: x,
            event_type: SweepLineEventType::Delete,
            interval_index,
            delete_event_index: 0,
        }
    }

    /// Returns the x-coordinate of this event.
    #[inline]
    pub const fn x_value(&self) -> f64 {
        self.x_value
    }

    /// Returns the event kind (`Insert` or `Delete`).
    #[inline]
    pub const fn event_type(&self) -> SweepLineEventType {
        self.event_type
    }

    /// Returns `true` if this is an insert event (`SweepLineEvent::isInsert`).
    #[inline]
    pub const fn is_insert(&self) -> bool {
        matches!(self.event_type, SweepLineEventType::Insert)
    }

    /// Returns `true` if this is a delete event (`SweepLineEvent::isDelete`).
    #[inline]
    pub const fn is_delete(&self) -> bool {
        matches!(self.event_type, SweepLineEventType::Delete)
    }

    /// Returns the index of the associated [`SweepLineInterval`] in the owning
    /// [`SweepLineIndex`].
    #[inline]
    pub const fn interval_index(&self) -> usize {
        self.interval_index
    }

    /// Returns the sorted event index of the matching delete event
    /// (`SweepLineEvent::getDeleteEventIndex`).
    #[inline]
    pub const fn delete_event_index(&self) -> usize {
        self.delete_event_index
    }

    /// Sets the sorted event index of the matching delete event
    /// (`SweepLineEvent::setDeleteEventIndex`).
    #[inline]
    pub fn set_delete_event_index(&mut self, index: usize) {
        self.delete_event_index = index;
    }

    /// Orders events first by `x_value`, then by `event_type` (`Insert < Delete`)
    /// (`SweepLineEvent::compareTo`).
    #[inline]
    pub fn compare_to(&self, other: &Self) -> Ordering {
        cmp_f64_canonical(self.x_value, other.x_value)
            .then_with(|| self.event_type.cmp(&other.event_type))
    }
}

/// Callback invoked for each overlapping pair of intervals discovered by a
/// [`SweepLineIndex`] (`geos::index::sweepline::SweepLineOverlapAction`).
pub trait SweepLineOverlapAction<T> {
    /// Processes a pair of overlapping [`SweepLineInterval`]s.
    fn overlap(&mut self, s0: &SweepLineInterval<T>, s1: &SweepLineInterval<T>);
}

impl<T, A: SweepLineOverlapAction<T> + ?Sized> SweepLineOverlapAction<T> for &mut A {
    #[inline]
    fn overlap(&mut self, s0: &SweepLineInterval<T>, s1: &SweepLineInterval<T>) {
        (**self).overlap(s0, s1);
    }
}

/// Closure adapter implementing [`SweepLineOverlapAction`].
#[derive(Debug, Clone)]
pub struct FnSweepLineOverlapAction<F>(pub F);

impl<F> FnSweepLineOverlapAction<F> {
    /// Wraps closure `f` as a [`SweepLineOverlapAction`].
    #[inline]
    pub const fn new(f: F) -> Self {
        Self(f)
    }
}

impl<T, F: FnMut(&SweepLineInterval<T>, &SweepLineInterval<T>)> SweepLineOverlapAction<T>
    for FnSweepLineOverlapAction<F>
{
    #[inline]
    fn overlap(&mut self, s0: &SweepLineInterval<T>, s1: &SweepLineInterval<T>) {
        (self.0)(s0, s1);
    }
}

/// A sweep-line sorted index on a set of 1-dimensional intervals used to
/// compute all pairwise interval overlaps (`geos::index::sweepline::SweepLineIndex`).
#[derive(Debug, Clone)]
pub struct SweepLineIndex<T = ()> {
    intervals: Vec<SweepLineInterval<T>>,
    events: Vec<SweepLineEvent>,
    index_built: bool,
    n_overlaps: usize,
}

impl<T> Default for SweepLineIndex<T> {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl<T> SweepLineIndex<T> {
    /// Creates an empty [`SweepLineIndex`].
    #[inline]
    pub fn new() -> Self {
        Self {
            intervals: Vec::new(),
            events: Vec::new(),
            index_built: false,
            n_overlaps: 0,
        }
    }

    /// Creates an empty [`SweepLineIndex`] with capacity for `capacity` intervals.
    #[inline]
    pub fn with_capacity(capacity: usize) -> Self {
        Self {
            intervals: Vec::with_capacity(capacity),
            events: Vec::with_capacity(capacity.saturating_mul(2)),
            index_built: false,
            n_overlaps: 0,
        }
    }

    /// Returns the number of intervals added to this index.
    #[inline]
    pub fn len(&self) -> usize {
        self.intervals.len()
    }

    /// Returns `true` if no intervals have been added.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.intervals.is_empty()
    }

    /// Returns a slice of all stored [`SweepLineInterval`]s.
    #[inline]
    pub fn intervals(&self) -> &[SweepLineInterval<T>] {
        &self.intervals
    }

    /// Returns the overlap callback count recorded during the most recent
    /// [`Self::compute_overlaps`] call.
    #[inline]
    pub fn num_overlaps(&self) -> usize {
        self.n_overlaps
    }

    /// Adds a [`SweepLineInterval`] to the index (`SweepLineIndex::add`).
    pub fn add(&mut self, sweep_int: SweepLineInterval<T>) {
        let idx = self.intervals.len();
        let min = sweep_int.min();
        let max = sweep_int.max();
        self.intervals.push(sweep_int);
        self.events.push(SweepLineEvent::new_insert(min, idx));
        self.events.push(SweepLineEvent::new_delete(max, idx));
        self.index_built = false;
    }

    /// Convenience helper constructing and adding a [`SweepLineInterval`].
    #[inline]
    pub fn add_interval(&mut self, min: f64, max: f64, item: T) {
        self.add(SweepLineInterval::new(min, max, item));
    }

    /// Computes all overlapping interval pairs and invokes `action` for each
    /// (`SweepLineIndex::computeOverlaps`).
    ///
    /// Matches GEOS semantics: each interval is also passed against itself
    /// `(s, s)` to support callers testing for self-intersections, and each
    /// distinct overlapping pair `{s0, s1}` is reported once.
    pub fn compute_overlaps<A>(&mut self, action: &mut A)
    where
        A: SweepLineOverlapAction<T> + ?Sized,
    {
        self.n_overlaps = 0;
        self.build_index();

        let n = self.events.len();
        for i in 0..n {
            let ev = self.events[i];
            if ev.is_insert() {
                self.process_overlaps(i, ev.delete_event_index(), ev.interval_index(), action);
            }
        }
    }

    /// Convenience closure wrapper around [`Self::compute_overlaps`].
    pub fn compute_overlaps_with<F>(&mut self, f: F)
    where
        F: FnMut(&SweepLineInterval<T>, &SweepLineInterval<T>),
    {
        let mut action = FnSweepLineOverlapAction::new(f);
        self.compute_overlaps(&mut action);
    }

    /// Sorts sweep-line events and links each insert event to the sorted index
    /// of its corresponding delete event (`SweepLineIndex::buildIndex`).
    fn build_index(&mut self) {
        if self.index_built {
            return;
        }
        self.events.sort_by(SweepLineEvent::compare_to);

        let mut insert_pos = vec![0usize; self.intervals.len()];
        for (i, ev) in self.events.iter().enumerate() {
            if ev.is_insert() {
                insert_pos[ev.interval_index()] = i;
            }
        }
        for i in 0..self.events.len() {
            let ev = self.events[i];
            if ev.is_delete() {
                let ins_idx = insert_pos[ev.interval_index()];
                self.events[ins_idx].set_delete_event_index(i);
            }
        }
        self.index_built = true;
    }

    fn process_overlaps<A>(&mut self, start: usize, end: usize, s0_idx: usize, action: &mut A)
    where
        A: SweepLineOverlapAction<T> + ?Sized,
    {
        // Include the current insert event to support self-intersection testing;
        // last index `end` is skipped because it is the matching Delete event.
        for i in start..end {
            let ev = self.events[i];
            if ev.is_insert() {
                let s0 = &self.intervals[s0_idx];
                let s1 = &self.intervals[ev.interval_index()];
                action.overlap(s0, s1);
                self.n_overlaps += 1;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;

    #[test]
    fn interval_orders_bounds() {
        let iv = SweepLineInterval::new(10.0, 2.0, "a");
        assert_eq!(iv.min(), 2.0);
        assert_eq!(iv.max(), 10.0);
        assert_eq!(*iv.item(), "a");
        assert_eq!(iv.into_item(), "a");

        let unit = SweepLineInterval::from_bounds(5.0, -3.0);
        assert_eq!(unit.min(), -3.0);
        assert_eq!(unit.max(), 5.0);
    }

    #[test]
    fn empty_and_single_interval() {
        let mut idx: SweepLineIndex<usize> = SweepLineIndex::new();
        assert!(idx.is_empty());
        let mut pairs = Vec::new();
        idx.compute_overlaps_with(|a, b| pairs.push((*a.item(), *b.item())));
        assert!(pairs.is_empty());
        assert_eq!(idx.num_overlaps(), 0);

        idx.add_interval(1.0, 5.0, 0);
        idx.compute_overlaps_with(|a, b| pairs.push((*a.item(), *b.item())));
        assert_eq!(pairs, vec![(0, 0)]);
        assert_eq!(idx.num_overlaps(), 1);
    }

    #[test]
    fn touching_and_point_intervals_overlap() {
        let mut idx = SweepLineIndex::new();
        idx.add_interval(0.0, 5.0, 0usize);
        idx.add_interval(5.0, 10.0, 1usize);
        idx.add_interval(5.0, 5.0, 2usize);
        idx.add_interval(11.0, 12.0, 3usize);

        let mut undirected_pairs = BTreeSet::new();
        let mut self_pairs = BTreeSet::new();
        idx.compute_overlaps_with(|a, b| {
            let i = *a.item();
            let j = *b.item();
            if i == j {
                self_pairs.insert(i);
            } else {
                let pair = if i < j { (i, j) } else { (j, i) };
                assert!(undirected_pairs.insert(pair), "duplicate pair {pair:?}");
            }
        });

        assert_eq!(self_pairs, BTreeSet::from([0, 1, 2, 3]));
        // 0, 1, 2 all share x=5.0; 3 is disjoint
        assert_eq!(undirected_pairs, BTreeSet::from([(0, 1), (0, 2), (1, 2)]));
        assert_eq!(idx.num_overlaps(), 4 + 3);
    }

    #[test]
    fn adding_after_compute_overlaps_rebuilds_index() {
        let mut idx = SweepLineIndex::new();
        idx.add_interval(0.0, 2.0, 0usize);
        idx.add_interval(10.0, 12.0, 1usize);

        let mut count = 0;
        idx.compute_overlaps_with(|a, b| {
            if a.item() != b.item() {
                count += 1;
            }
        });
        assert_eq!(count, 0);

        // Add bridging interval after initial build
        idx.add_interval(1.0, 11.0, 2usize);
        let mut pairs = BTreeSet::new();
        idx.compute_overlaps_with(|a, b| {
            let (i, j) = (*a.item(), *b.item());
            if i != j {
                pairs.insert((i.min(j), i.max(j)));
            }
        });
        assert_eq!(pairs, BTreeSet::from([(0, 2), (1, 2)]));
    }

    #[test]
    fn random_intervals_match_brute_force() {
        let n = 400usize;
        let mut intervals = Vec::with_capacity(n);
        let mut idx = SweepLineIndex::with_capacity(n);

        let mut seed: u64 = 0x1234_5678_9abc_def0;
        let mut next_f64 = || -> f64 {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let u = ((seed >> 33) as f64) / ((1u64 << 31) as f64);
            (u - 0.5) * 100.0
        };

        for i in 0..n {
            let a = next_f64();
            let b = if i % 15 == 0 {
                a
            } else {
                a + (next_f64().abs() * 0.15)
            };
            let iv = SweepLineInterval::new(a, b, i);
            intervals.push((iv.min(), iv.max()));
            idx.add(iv);
        }

        let mut got_distinct = BTreeSet::new();
        let mut got_self = BTreeSet::new();
        idx.compute_overlaps_with(|a, b| {
            let i = *a.item();
            let j = *b.item();
            if i == j {
                assert!(got_self.insert(i), "duplicate self overlap for {i}");
            } else {
                let pair = (i.min(j), i.max(j));
                assert!(got_distinct.insert(pair), "duplicate pair {pair:?}");
            }
        });

        assert_eq!(got_self.len(), n);

        let mut expected = BTreeSet::new();
        for i in 0..n {
            for j in (i + 1)..n {
                let (min0, max0) = intervals[i];
                let (min1, max1) = intervals[j];
                if !(min0 > max1 || max0 < min1) {
                    expected.insert((i, j));
                }
            }
        }
        assert_eq!(got_distinct, expected);
        assert_eq!(idx.num_overlaps(), n + expected.len());
    }

    #[test]
    fn signed_zero_and_event_ordering() {
        let ins_neg = SweepLineEvent::new_insert(-0.0, 0);
        let del_pos = SweepLineEvent::new_delete(0.0, 0);
        assert_eq!(ins_neg.compare_to(&del_pos), Ordering::Less);

        let mut idx = SweepLineIndex::new();
        idx.add_interval(-0.0, 1.0, 0usize);
        idx.add_interval(0.0, 0.0, 1usize);
        let mut cross = 0;
        idx.compute_overlaps_with(|a, b| {
            if a.item() != b.item() {
                cross += 1;
            }
        });
        assert_eq!(cross, 1);
    }
}
