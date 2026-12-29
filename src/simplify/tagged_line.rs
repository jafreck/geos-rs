//! Tagged line segments and tagged line strings
//! (`geos::simplify::TaggedLineSegment`, `geos::simplify::TaggedLineString`)
//! matching GEOS 3.15.1.

use std::sync::Arc;

use crate::core::{Coordinate, CoordinateSequence, GeosResult, LineSegment};
use crate::geom::{Geometry, GeometryFactory, LineString, LinearRing};

/// A [`LineSegment`] tagged with its parent line identifier and segment index
/// (`geos::simplify::TaggedLineSegment`).
///
/// Used to index segments in a [`crate::simplify::LineSegmentIndex`] and recover their parent line
/// and segment position without raw pointers.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TaggedLineSegment {
    /// Underlying directed line segment.
    pub segment: LineSegment,
    parent_id: Option<usize>,
    index: usize,
}

impl TaggedLineSegment {
    /// Creates a tagged segment belonging to `parent_id` at segment position `index`.
    #[inline]
    pub const fn new(
        p0: Coordinate,
        p1: Coordinate,
        parent_id: Option<usize>,
        index: usize,
    ) -> Self {
        Self {
            segment: LineSegment::new(p0, p1),
            parent_id,
            index,
        }
    }

    /// Creates an untagged segment (e.g. a newly flattened output segment).
    #[inline]
    pub const fn untagged(p0: Coordinate, p1: Coordinate) -> Self {
        Self {
            segment: LineSegment::new(p0, p1),
            parent_id: None,
            index: 0,
        }
    }

    /// Wraps an existing [`LineSegment`] with tag metadata.
    #[inline]
    pub const fn from_segment(
        segment: LineSegment,
        parent_id: Option<usize>,
        index: usize,
    ) -> Self {
        Self {
            segment,
            parent_id,
            index,
        }
    }

    /// Returns a reference to the underlying [`LineSegment`].
    #[inline]
    pub const fn segment(&self) -> &LineSegment {
        &self.segment
    }

    /// Returns the start coordinate `p0`.
    #[inline]
    pub const fn p0(&self) -> &Coordinate {
        &self.segment.p0
    }

    /// Returns the end coordinate `p1`.
    #[inline]
    pub const fn p1(&self) -> &Coordinate {
        &self.segment.p1
    }

    /// Updates the start coordinate `p0`.
    #[inline]
    pub fn set_p0(&mut self, p0: Coordinate) {
        self.segment.p0 = p0;
    }

    /// Updates the end coordinate `p1`.
    #[inline]
    pub fn set_p1(&mut self, p1: Coordinate) {
        self.segment.p1 = p1;
    }

    /// Returns the parent line identifier, or `None` for untagged/flattened segments.
    #[inline]
    pub const fn parent_id(&self) -> Option<usize> {
        self.parent_id
    }

    /// Returns the 0-based segment index within the parent line.
    #[inline]
    pub const fn index(&self) -> usize {
        self.index
    }
}

/// Contains and owns the original and simplified [`TaggedLineSegment`] lists for a
/// [`LineString`] or [`LinearRing`] (`geos::simplify::TaggedLineString`).
#[derive(Debug, Clone)]
pub struct TaggedLineString {
    parent_id: usize,
    parent_coords: Arc<CoordinateSequence>,
    factory: GeometryFactory,
    segs: Vec<TaggedLineSegment>,
    result_segs: Vec<TaggedLineSegment>,
    minimum_size: usize,
    is_ring: bool,
}

impl TaggedLineString {
    /// Creates a `TaggedLineString` from a [`LineString`].
    pub fn new(
        parent_line: &LineString,
        parent_id: usize,
        minimum_size: usize,
        is_ring: bool,
    ) -> Self {
        Self::from_coordinates(
            Arc::clone(parent_line.shared_coordinates()),
            parent_line.factory(),
            parent_id,
            minimum_size,
            is_ring,
        )
    }

    /// Creates a `TaggedLineString` from a [`LinearRing`].
    pub fn from_linear_ring(
        parent_ring: &LinearRing,
        parent_id: usize,
        minimum_size: usize,
    ) -> Self {
        Self::from_coordinates(
            Arc::clone(parent_ring.shared_coordinates()),
            parent_ring.factory(),
            parent_id,
            minimum_size,
            true,
        )
    }

    /// Creates a `TaggedLineString` directly from shared coordinates and factory metadata.
    pub fn from_coordinates(
        parent_coords: Arc<CoordinateSequence>,
        factory: GeometryFactory,
        parent_id: usize,
        minimum_size: usize,
        is_ring: bool,
    ) -> Self {
        let mut segs = Vec::new();
        let n_pts = parent_coords.len();
        if n_pts >= 2 {
            segs.reserve(n_pts - 1);
            for i in 0..(n_pts - 1) {
                segs.push(TaggedLineSegment::new(
                    parent_coords.get_xyz(i),
                    parent_coords.get_xyz(i + 1),
                    Some(parent_id),
                    i,
                ));
            }
        }
        Self {
            parent_id,
            parent_coords,
            factory,
            segs,
            result_segs: Vec::new(),
            minimum_size,
            is_ring,
        }
    }

    /// Returns the unique parent identifier of this line within a simplification run.
    #[inline]
    pub const fn parent_id(&self) -> usize {
        self.parent_id
    }

    /// Returns the minimum number of vertices required in the simplified output.
    #[inline]
    pub const fn minimum_size(&self) -> usize {
        self.minimum_size
    }

    /// Returns `true` if this tagged line represents a [`LinearRing`].
    #[inline]
    pub const fn is_ring(&self) -> bool {
        self.is_ring
    }

    /// Returns a read-only reference to the parent coordinate sequence.
    #[inline]
    pub fn parent_coordinates(&self) -> &CoordinateSequence {
        &self.parent_coords
    }

    /// Returns a reference to the shared `Arc<CoordinateSequence>` of the parent line.
    #[inline]
    pub fn shared_coordinates(&self) -> &Arc<CoordinateSequence> {
        &self.parent_coords
    }

    /// Extracts the simplified [`CoordinateSequence`] from [`Self::result_segments`].
    pub fn result_coordinates(&self) -> CoordinateSequence {
        Self::extract_coordinates(&self.result_segs)
    }

    /// Extracts coordinates from a contiguous chain of [`TaggedLineSegment`]s.
    ///
    /// Uses an undeclared-dimension [`CoordinateSequence::new`] matching C++ GEOS
    /// `TaggedLineString::extractCoordinates`.
    fn extract_coordinates(segs: &[TaggedLineSegment]) -> CoordinateSequence {
        let mut pts = CoordinateSequence::new();
        if !segs.is_empty() {
            pts.reserve(segs.len() + 1);
            for seg in segs {
                pts.push(*seg.p0());
            }
            pts.push(*segs[segs.len() - 1].p1());
        }
        pts
    }

    /// Returns the `i`-th coordinate of the parent line.
    #[inline]
    pub fn coordinate(&self, i: usize) -> Coordinate {
        self.parent_coords.get_xyz(i)
    }

    /// Returns the number of vertices in the parent line.
    #[inline]
    pub fn len(&self) -> usize {
        self.parent_coords.len()
    }

    /// Returns `true` if the parent line has no vertices.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.parent_coords.is_empty()
    }

    /// Returns a representative coordinate on this component for jump checking.
    ///
    /// Uses the first simplified vertex when already simplified, or vertex `1` of the
    /// parent line before simplification (matching `TaggedLineString::getComponentPoint`).
    #[inline]
    pub fn component_point(&self) -> Option<Coordinate> {
        if let Some(first) = self.result_segs.first() {
            return Some(*first.p0());
        }
        if self.parent_coords.len() > 1 {
            Some(self.parent_coords.get_xyz(1))
        } else if !self.parent_coords.is_empty() {
            Some(self.parent_coords.get_xyz(0))
        } else {
            None
        }
    }

    /// Returns the number of vertices currently in the simplified result.
    #[inline]
    pub fn result_size(&self) -> usize {
        let n = self.result_segs.len();
        if n == 0 {
            0
        } else {
            n + 1
        }
    }

    /// Returns the `i`-th original segment.
    #[inline]
    pub fn segment(&self, i: usize) -> &TaggedLineSegment {
        &self.segs[i]
    }

    /// Returns all original segments.
    #[inline]
    pub fn segments(&self) -> &[TaggedLineSegment] {
        &self.segs
    }

    /// Returns all simplified result segments.
    #[inline]
    pub fn result_segments(&self) -> &[TaggedLineSegment] {
        &self.result_segs
    }

    /// Appends a simplified segment to the result list.
    #[inline]
    pub fn add_to_result(&mut self, seg: TaggedLineSegment) {
        self.result_segs.push(seg);
    }

    /// Removes the ring start/end vertex by merging the last result segment into the first
    /// result segment and returning the updated first segment.
    pub fn remove_ring_endpoint(&mut self) -> Option<&TaggedLineSegment> {
        if self.result_segs.len() < 2 {
            return None;
        }
        let last_seg = self.result_segs.pop()?;
        let first_seg = &mut self.result_segs[0];
        first_seg.set_p0(*last_seg.p0());
        Some(first_seg)
    }

    /// Builds a [`LineString`] geometry from the simplified result coordinates.
    pub fn as_line_string(&self) -> GeosResult<Geometry> {
        Ok(Geometry::LineString(
            self.factory.create_line_string(self.result_coordinates())?,
        ))
    }

    /// Builds a [`LinearRing`] geometry from the simplified result coordinates.
    pub fn as_linear_ring(&self) -> GeosResult<Geometry> {
        Ok(Geometry::LinearRing(
            self.factory.create_linear_ring(self.result_coordinates())?,
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;

    #[test]
    fn tagged_line_string_init_result_and_ring_endpoint_removal() {
        let gf = GeometryFactory::new();
        let ring = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
            ]))
            .unwrap();

        let mut tls = TaggedLineString::from_linear_ring(&ring, 7, 4);
        assert_eq!(tls.parent_id(), 7);
        assert_eq!(tls.minimum_size(), 4);
        assert!(tls.is_ring());
        assert_eq!(tls.len(), 6);
        assert_eq!(tls.segments().len(), 5);
        assert_eq!(tls.result_size(), 0);
        // Before simplification, component_point returns vertex 1
        assert_eq!(tls.component_point(), Some(Coordinate::new(10.0, 0.0)));

        for i in 0..5 {
            let seg = *tls.segment(i);
            assert_eq!(seg.parent_id(), Some(7));
            assert_eq!(seg.index(), i);
            tls.add_to_result(seg);
        }
        assert_eq!(tls.result_size(), 6);
        assert_eq!(tls.component_point(), Some(Coordinate::new(5.0, 0.0)));

        let flat = *tls.remove_ring_endpoint().unwrap();
        assert_eq!(*flat.p0(), Coordinate::new(0.0, 0.0));
        assert_eq!(*flat.p1(), Coordinate::new(10.0, 0.0));
        assert_eq!(tls.result_size(), 5);

        let out_ring = tls.as_linear_ring().unwrap();
        assert_eq!(out_ring.as_linear_ring().unwrap().num_points(), 5);
        assert_eq!(
            out_ring.as_linear_ring().unwrap().start_coordinate(),
            Some(CoordinateXY::new(0.0, 0.0))
        );
    }
}
