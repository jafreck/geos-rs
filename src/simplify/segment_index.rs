//! Quadtree-backed line segment spatial index (`geos::simplify::LineSegmentIndex`)
//! matching GEOS 3.15.1.

use crate::core::{Envelope, LineSegment};
use crate::index::Quadtree;

use crate::simplify::tagged_line::{TaggedLineSegment, TaggedLineString};

/// Spatial index for [`TaggedLineSegment`]s backed by a [`Quadtree`]
/// (`geos::simplify::LineSegmentIndex`).
///
/// Queries apply a secondary envelope-intersection filter matching C++ `LineSegmentVisitor`
/// to reduce false positives returned by the quadtree.
#[derive(Debug, Clone, Default)]
pub struct LineSegmentIndex {
    index: Quadtree<TaggedLineSegment>,
}

impl LineSegmentIndex {
    /// Creates an empty `LineSegmentIndex`.
    #[inline]
    pub fn new() -> Self {
        Self {
            index: Quadtree::new(),
        }
    }

    /// Inserts all original segments of `line` into this index.
    pub fn add_line(&mut self, line: &TaggedLineString) {
        for seg in line.segments() {
            self.add(*seg);
        }
    }

    /// Inserts a single [`TaggedLineSegment`] into this index.
    pub fn add(&mut self, seg: TaggedLineSegment) {
        let env = Envelope::from_coords(seg.p0(), seg.p1());
        if env.is_finite() {
            self.index.insert(&env, seg);
        }
    }

    /// Removes a single matching [`TaggedLineSegment`] from this index.
    ///
    /// Returns `true` if a matching segment was found and removed.
    pub fn remove(&mut self, seg: &TaggedLineSegment) -> bool {
        let env = Envelope::from_coords(seg.p0(), seg.p1());
        if !env.is_finite() {
            return false;
        }
        self.index.remove(&env, seg)
    }

    /// Queries all indexed segments whose bounding box intersects `query_seg`'s bounding box.
    pub fn query(&self, query_seg: &LineSegment) -> Vec<TaggedLineSegment> {
        let mut items = Vec::new();
        self.query_into(query_seg, &mut items);
        items
    }

    /// Queries all indexed segments whose bounding box intersects `query_seg`'s bounding box,
    /// appending results into `out` (after clearing `out`).
    pub fn query_into(&self, query_seg: &LineSegment, out: &mut Vec<TaggedLineSegment>) {
        out.clear();
        let env = Envelope::from_coords(&query_seg.p0, &query_seg.p1);
        if !env.is_finite() {
            return;
        }
        self.index.query_with(&env, |seg| {
            if Envelope::intersects_bounds(seg.p0(), seg.p1(), &query_seg.p0, &query_seg.p1) {
                out.push(*seg);
            }
        });
    }

    /// Invokes `f` on every indexed segment whose bounding box intersects `query_seg`'s
    /// bounding box.
    pub fn query_with<F>(&self, query_seg: &LineSegment, mut f: F)
    where
        F: FnMut(&TaggedLineSegment),
    {
        let env = Envelope::from_coords(&query_seg.p0, &query_seg.p1);
        if !env.is_finite() {
            return;
        }
        self.index.query_with(&env, |seg| {
            if Envelope::intersects_bounds(seg.p0(), seg.p1(), &query_seg.p0, &query_seg.p1) {
                f(seg);
            }
        });
    }

    /// Returns the number of segments currently stored in this index.
    #[inline]
    pub fn size(&self) -> usize {
        self.index.size()
    }

    /// Returns `true` if no segments are stored in this index.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.index.is_empty()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{Coordinate, CoordinateSequence, CoordinateXY};
    use crate::geom::GeometryFactory;

    #[test]
    fn line_segment_index_add_query_remove() {
        let gf = GeometryFactory::new();
        let ls = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(20.0, 10.0),
            ]))
            .unwrap();
        let tls = TaggedLineString::new(&ls, 1, 2, false);

        let mut idx = LineSegmentIndex::new();
        idx.add_line(&tls);
        assert_eq!(idx.size(), 3);

        // Query overlapping segment 0 only
        let hits = idx.query(&LineSegment::from_xy(2.0, -1.0, 5.0, 1.0));
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].index(), 0);

        // Remove segment 0 and verify it is no longer returned
        assert!(idx.remove(tls.segment(0)));
        assert!(!idx.remove(tls.segment(0)));
        assert_eq!(idx.size(), 2);
        assert!(idx
            .query(&LineSegment::from_xy(2.0, -1.0, 5.0, 1.0))
            .is_empty());

        // Untagged segment with same endpoints does not collide with tagged segment
        let untagged =
            TaggedLineSegment::untagged(Coordinate::new(10.0, 0.0), Coordinate::new(10.0, 10.0));
        idx.add(untagged);
        assert_eq!(idx.size(), 3);
        assert!(idx.remove(&untagged));
        assert_eq!(idx.size(), 2);
        assert!(idx.remove(tls.segment(1)));
        assert_eq!(idx.size(), 1);
    }
}
