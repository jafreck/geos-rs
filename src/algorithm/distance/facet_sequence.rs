//! `FacetSequence` and `FacetSequenceTreeBuilder` matching GEOS 3.15.1
//! (`include/geos/operation/distance/FacetSequence.h`,
//! `src/operation/distance/FacetSequence.cpp`,
//! `include/geos/operation/distance/FacetSequenceTreeBuilder.h`,
//! `src/operation/distance/FacetSequenceTreeBuilder.cpp`).

use std::sync::Arc;

use crate::core::util::ensure_no_curved_types;
use crate::core::{
    Coord, Coordinate, CoordinateSequence, CoordinateXY, Distance, Envelope, GeosResult,
    LineSegment,
};
use crate::geom::{Geometry, GeometryComponentFilter, GeometryRef};
use crate::index::{HasBounds, TemplateSTRtree};

/// A contiguous subsequence of vertices (`start..end`) from a shared
/// [`CoordinateSequence`] representing either a single point (`len() == 1`) or a
/// chain of line segments (`len() >= 2`), together with its cached [`Envelope`]
/// (`geos::operation::distance::FacetSequence`).
///
/// Uses `Arc<CoordinateSequence>` so `FacetSequence` is `'static`, `Clone`, and
/// `Send + Sync` with O(1) zero-copy sharing of `LineString`/`LinearRing` storage.
#[derive(Debug, Clone)]
pub struct FacetSequence {
    pts: Arc<CoordinateSequence>,
    start: usize,
    end: usize,
    env: Envelope,
}

impl FacetSequence {
    /// Constructs a `FacetSequence` spanning `pts[start..end]` and computes its envelope.
    ///
    /// # Panics
    /// Panics if `start > end` or `end > pts.len()`.
    pub fn new(pts: Arc<CoordinateSequence>, start: usize, end: usize) -> Self {
        assert!(
            start <= end && end <= pts.len(),
            "FacetSequence range {start}..{end} out of bounds for len {}",
            pts.len()
        );
        let env = compute_range_envelope(&pts, start, end);
        Self {
            pts,
            start,
            end,
            env,
        }
    }

    /// Returns the cached bounding [`Envelope`] of this facet sequence.
    #[inline]
    pub const fn envelope(&self) -> &Envelope {
        &self.env
    }

    /// Returns the `index`-th coordinate (`0..self.len()`) as a 3D [`Coordinate`].
    #[inline]
    pub fn coordinate(&self, index: usize) -> Coordinate {
        self.pts.get_xyz(self.start + index)
    }

    /// Returns the `index`-th coordinate (`0..self.len()`) as a 2D [`CoordinateXY`].
    #[inline]
    pub fn coordinate_xy(&self, index: usize) -> CoordinateXY {
        self.pts.get_xy(self.start + index)
    }

    /// Returns the number of vertices in this facet sequence.
    #[inline]
    pub const fn len(&self) -> usize {
        self.end - self.start
    }

    /// Returns `true` if this facet sequence contains zero vertices.
    #[inline]
    pub const fn is_empty(&self) -> bool {
        self.end == self.start
    }

    /// Returns `true` if this facet sequence represents a single point (`len() == 1`).
    #[inline]
    pub const fn is_point(&self) -> bool {
        self.end - self.start == 1
    }

    /// Computes the minimum Euclidean distance between `self` and `other`.
    #[inline]
    pub fn distance(&self, other: &FacetSequence) -> f64 {
        facet_distance_raw(
            &self.pts,
            self.start,
            self.end,
            &other.pts,
            other.start,
            other.end,
            &other.env,
        )
    }

    /// Computes the locations of the nearest points between `self` and `other` in input order.
    ///
    /// Returns `None` only for degenerate inputs containing exclusively zero-length segments.
    pub fn nearest_locations(&self, other: &FacetSequence) -> Option<[Coordinate; 2]> {
        let is_point_this = self.is_point();
        let is_point_other = other.is_point();
        let mut locs: Option<[Coordinate; 2]> = None;

        if is_point_this && is_point_other {
            let pt = self.pts.get_xyz(self.start);
            let seq_pt = other.pts.get_xyz(other.start);
            locs = Some([pt, seq_pt]);
        } else if is_point_this {
            let pt = self.pts.get_xyz(self.start);
            Self::compute_distance_point_line(&pt, other, Some(&mut locs));
        } else if is_point_other {
            let seq_pt = other.pts.get_xyz(other.start);
            Self::compute_distance_point_line(&seq_pt, self, Some(&mut locs));
            // Unflip locations so result order matches (self, other).
            if let Some([a, b]) = locs {
                locs = Some([b, a]);
            }
        } else {
            self.compute_distance_line_line(other, Some(&mut locs));
        }

        locs
    }

    /// Computes the nearest locations between `self` and `other` as a [`CoordinateSequence`].
    pub fn nearest_locations_sequence(&self, other: &FacetSequence) -> CoordinateSequence {
        let Some([c0, c1]) = self.nearest_locations(other) else {
            return CoordinateSequence::xy(0);
        };
        if c0.z.is_nan() && c1.z.is_nan() {
            CoordinateSequence::from_xy(&[c0.to_xy(), c1.to_xy()])
        } else {
            CoordinateSequence::from_xyz(&[c0, c1])
        }
    }

    fn compute_distance_point_line(
        pt: &Coordinate,
        facet_seq: &FacetSequence,
        mut locs: Option<&mut Option<[Coordinate; 2]>>,
    ) -> f64 {
        let mut min_distance = f64::INFINITY;

        if facet_seq.len() < 2 {
            return min_distance;
        }

        for i in facet_seq.start..(facet_seq.end - 1) {
            let q0 = facet_seq.pts.get_xyz(i);
            let q1 = facet_seq.pts.get_xyz(i + 1);
            let dist = Distance::point_to_segment(pt, &q0, &q1);
            let locs_empty = locs.as_ref().is_some_and(|l| l.is_none());
            if dist < min_distance || locs_empty {
                min_distance = dist;
                if let Some(ref mut out) = locs {
                    let seg = LineSegment::new(q0, q1);
                    let seg_closest: Coordinate = seg.closest_point(pt).into();
                    **out = Some([*pt, seg_closest]);
                }
                if min_distance <= 0.0 {
                    return min_distance;
                }
            }
        }

        min_distance
    }

    fn compute_distance_line_line(
        &self,
        facet_seq: &FacetSequence,
        mut locs: Option<&mut Option<[Coordinate; 2]>>,
    ) -> f64 {
        let mut min_distance = f64::INFINITY;

        if self.len() < 2 || facet_seq.len() < 2 {
            return min_distance;
        }

        for i in self.start..(self.end - 1) {
            let p0 = self.pts.get_xyz(i);
            let p1 = self.pts.get_xyz(i + 1);

            // Avoid calculating distance from zero-length segment (2D equality).
            if p0 == p1 {
                continue;
            }

            let p_env = Envelope::from_coords(&p0, &p1);
            if p_env.distance_squared(facet_seq.envelope()) > min_distance * min_distance {
                continue;
            }

            for j in facet_seq.start..(facet_seq.end - 1) {
                let q0 = facet_seq.pts.get_xyz(j);
                let q1 = facet_seq.pts.get_xyz(j + 1);

                // Avoid calculating distance to zero-length segment (2D equality).
                if q0 == q1 {
                    continue;
                }

                let q_env = Envelope::from_coords(&q0, &q1);
                if p_env.distance_squared(&q_env) > min_distance * min_distance {
                    continue;
                }

                let dist = Distance::segment_to_segment(&p0, &p1, &q0, &q1);
                if dist <= min_distance {
                    min_distance = dist;
                    if let Some(ref mut out) = locs {
                        let seg0 = LineSegment::new(p0, p1);
                        let seg1 = LineSegment::new(q0, q1);
                        **out = Some(seg0.closest_points(&seg1));
                    }
                    if min_distance <= 0.0 {
                        return min_distance;
                    }
                }
            }
        }

        min_distance
    }
}

impl HasBounds<crate::index::EnvelopeTraits> for FacetSequence {
    #[inline]
    fn item_bounds(&self) -> Envelope {
        self.env
    }
}

/// Borrowed zero-Arc subsequence of vertices for one-shot [`IndexedFacetDistance`]
/// queries without atomic reference-count churn.
#[derive(Debug, Clone, Copy)]
pub(crate) struct FacetSequenceRef<'a> {
    pts: &'a CoordinateSequence,
    start: usize,
    end: usize,
    env: Envelope,
}

impl<'a> FacetSequenceRef<'a> {
    #[inline]
    fn new(pts: &'a CoordinateSequence, start: usize, end: usize) -> Self {
        Self {
            pts,
            start,
            end,
            env: compute_range_envelope(pts, start, end),
        }
    }

    #[inline]
    pub(crate) fn distance(&self, other: &Self) -> f64 {
        facet_distance_raw(
            self.pts,
            self.start,
            self.end,
            other.pts,
            other.start,
            other.end,
            &other.env,
        )
    }

    pub(crate) fn nearest_locations_sequence(&self, other: &Self) -> CoordinateSequence {
        let fs1 = FacetSequence {
            pts: Arc::new(self.pts.clone()),
            start: self.start,
            end: self.end,
            env: self.env,
        };
        let fs2 = FacetSequence {
            pts: Arc::new(other.pts.clone()),
            start: other.start,
            end: other.end,
            env: other.env,
        };
        fs1.nearest_locations_sequence(&fs2)
    }
}

#[inline]
fn compute_range_envelope(pts: &CoordinateSequence, start: usize, end: usize) -> Envelope {
    if start >= end {
        return Envelope::NULL;
    }
    let stride = pts.stride();
    let slice = &pts.as_slice()[start * stride..end * stride];
    let mut chunks = slice.chunks_exact(stride);
    let Some(first) = chunks.next() else {
        return Envelope::NULL;
    };
    let mut min_x = first[0];
    let mut max_x = first[0];
    let mut min_y = first[1];
    let mut max_y = first[1];
    for c in chunks {
        let x = c[0];
        let y = c[1];
        if x < min_x {
            min_x = x;
        } else if x > max_x {
            max_x = x;
        }
        if y < min_y {
            min_y = y;
        } else if y > max_y {
            max_y = y;
        }
    }
    Envelope::from_xy(min_x, max_x, min_y, max_y)
}

#[inline]
fn box_dist_sq(a: [f64; 4], b: [f64; 4]) -> f64 {
    let dx = 0.0_f64.max((a[0] - b[1]).max(b[0] - a[1]));
    let dy = 0.0_f64.max((a[2] - b[3]).max(b[2] - a[3]));
    dx * dx + dy * dy
}

#[inline]
fn facet_distance_point_line_2d(
    pt: &CoordinateXY,
    pts: &CoordinateSequence,
    start: usize,
    end: usize,
) -> f64 {
    if end - start < 2 {
        return f64::INFINITY;
    }
    let stride = pts.stride();
    let slice = &pts.as_slice()[start * stride..end * stride];
    let mut chunks = slice.chunks_exact(stride);
    let Some(first) = chunks.next() else {
        return f64::INFINITY;
    };
    let mut q0 = CoordinateXY::new(first[0], first[1]);
    let mut min_distance = f64::INFINITY;
    for c in chunks {
        let q1 = CoordinateXY::new(c[0], c[1]);
        let dist = Distance::point_to_segment(pt, &q0, &q1);
        if dist < min_distance {
            min_distance = dist;
            if min_distance <= 0.0 {
                return min_distance;
            }
        }
        q0 = q1;
    }
    min_distance
}

#[inline]
fn facet_distance_line_line_2d(
    pts1: &CoordinateSequence,
    start1: usize,
    end1: usize,
    pts2: &CoordinateSequence,
    start2: usize,
    end2: usize,
    env2: &Envelope,
) -> f64 {
    if end1 - start1 < 2 || end2 - start2 < 2 {
        return f64::INFINITY;
    }
    let stride1 = pts1.stride();
    let stride2 = pts2.stride();
    let slice1 = &pts1.as_slice()[start1 * stride1..end1 * stride1];
    let slice2 = &pts2.as_slice()[start2 * stride2..end2 * stride2];

    let mut min_distance = f64::INFINITY;
    let mut min_dist_sq = f64::INFINITY;

    let mut chunks1 = slice1.chunks_exact(stride1);
    let Some(f1) = chunks1.next() else {
        return f64::INFINITY;
    };
    let mut p0 = CoordinateXY::new(f1[0], f1[1]);

    for c1 in chunks1 {
        let p1 = CoordinateXY::new(c1[0], c1[1]);
        if p0 != p1 {
            let (p_minx, p_maxx) = if p0.x <= p1.x {
                (p0.x, p1.x)
            } else {
                (p1.x, p0.x)
            };
            let (p_miny, p_maxy) = if p0.y <= p1.y {
                (p0.y, p1.y)
            } else {
                (p1.y, p0.y)
            };

            let p_box = [p_minx, p_maxx, p_miny, p_maxy];
            let env2_box = [env2.min_x(), env2.max_x(), env2.min_y(), env2.max_y()];
            if box_dist_sq(p_box, env2_box) <= min_dist_sq {
                let mut chunks2 = slice2.chunks_exact(stride2);
                let first2 = chunks2.next().unwrap();
                let mut q0 = CoordinateXY::new(first2[0], first2[1]);
                for c2 in chunks2 {
                    let q1 = CoordinateXY::new(c2[0], c2[1]);
                    if q0 != q1 {
                        let (q_minx, q_maxx) = if q0.x <= q1.x {
                            (q0.x, q1.x)
                        } else {
                            (q1.x, q0.x)
                        };
                        let (q_miny, q_maxy) = if q0.y <= q1.y {
                            (q0.y, q1.y)
                        } else {
                            (q1.y, q0.y)
                        };
                        if box_dist_sq(p_box, [q_minx, q_maxx, q_miny, q_maxy]) <= min_dist_sq {
                            let dist = Distance::segment_to_segment(&p0, &p1, &q0, &q1);
                            if dist <= min_distance {
                                min_distance = dist;
                                min_dist_sq = dist * dist;
                                if min_distance <= 0.0 {
                                    return min_distance;
                                }
                            }
                        }
                    }
                    q0 = q1;
                }
            }
        }
        p0 = p1;
    }

    min_distance
}

#[inline]
fn facet_distance_raw(
    pts1: &CoordinateSequence,
    start1: usize,
    end1: usize,
    pts2: &CoordinateSequence,
    start2: usize,
    end2: usize,
    env2: &Envelope,
) -> f64 {
    let is_point_1 = end1 - start1 == 1;
    let is_point_2 = end2 - start2 == 1;

    if is_point_1 && is_point_2 {
        pts1.get_xy(start1).distance(&pts2.get_xy(start2))
    } else if is_point_1 {
        let pt = pts1.get_xy(start1);
        facet_distance_point_line_2d(&pt, pts2, start2, end2)
    } else if is_point_2 {
        let pt = pts2.get_xy(start2);
        facet_distance_point_line_2d(&pt, pts1, start1, end1)
    } else {
        facet_distance_line_line_2d(pts1, start1, end1, pts2, start2, end2, env2)
    }
}

/// Builds a packed [`TemplateSTRtree`] of [`FacetSequence`]s from a [`Geometry`]
/// (`geos::operation::distance::FacetSequenceTreeBuilder`).
pub struct FacetSequenceTreeBuilder;

impl FacetSequenceTreeBuilder {
    /// Target number of segments per facet sequence (`6` in GEOS).
    pub const FACET_SEQUENCE_SIZE: usize = 6;

    /// Node capacity of the constructed STR-tree (`4` in GEOS).
    pub const STR_TREE_NODE_CAPACITY: usize = 4;

    /// Builds a packed [`TemplateSTRtree<FacetSequence>`] from `g`.
    ///
    /// Returns [`crate::core::GeosError::UnsupportedOperation`] if `g` contains curved types.
    #[inline]
    pub fn build(g: &Geometry) -> GeosResult<TemplateSTRtree<FacetSequence>> {
        Self::build_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::build`].
    pub fn build_ref(g: GeometryRef<'_>) -> GeosResult<TemplateSTRtree<FacetSequence>> {
        ensure_no_curved_types(g.has_curved_types())?;

        let sections = Self::compute_facet_sequences(g);
        let mut tree =
            TemplateSTRtree::with_capacities(Self::STR_TREE_NODE_CAPACITY, sections.len())?;
        for fs in sections {
            let env = *fs.envelope();
            tree.insert(&env, fs);
        }
        tree.build();
        Ok(tree)
    }

    /// Builds a borrowed zero-`Arc` [`TemplateSTRtree<FacetSequenceRef<'a>>`] when
    /// `g` contains no `Point` components (or falls back gracefully via `None`).
    pub(crate) fn try_build_borrowed<'a>(
        g: GeometryRef<'a>,
    ) -> GeosResult<Option<TemplateSTRtree<FacetSequenceRef<'a>>>> {
        ensure_no_curved_types(g.has_curved_types())?;

        let mut sections = Vec::new();
        let mut adder = BorrowedFacetSequenceAdder {
            sections: &mut sections,
            has_point: false,
        };
        adder.visit(g);
        if adder.has_point {
            return Ok(None);
        }
        let mut tree =
            TemplateSTRtree::with_capacities(Self::STR_TREE_NODE_CAPACITY, sections.len())?;
        for fs in sections {
            let env = fs.env;
            tree.insert(&env, fs);
        }
        tree.build();
        Ok(Some(tree))
    }

    fn add_borrowed_facet_sequences<'a>(
        pts: &'a CoordinateSequence,
        sections: &mut Vec<FacetSequenceRef<'a>>,
    ) {
        let size = pts.len();
        if size == 0 {
            return;
        }
        let est = (size / Self::FACET_SEQUENCE_SIZE) + 1;
        sections.reserve(est);
        let mut i = 0;
        while i < size {
            let mut end = i + Self::FACET_SEQUENCE_SIZE + 1;
            if end >= size - 1 {
                end = size;
            }
            sections.push(FacetSequenceRef::new(pts, i, end));
            i += Self::FACET_SEQUENCE_SIZE;
        }
    }

    /// Extracts all [`FacetSequence`]s from `g` without constructing the R-tree.
    pub fn compute_facet_sequences(g: GeometryRef<'_>) -> Vec<FacetSequence> {
        let mut sections = Vec::new();
        let mut adder = FacetSequenceAdder {
            sections: &mut sections,
        };
        g.apply_component_filter_ro(&mut adder);
        sections
    }

    fn add_facet_sequences(pts: Arc<CoordinateSequence>, sections: &mut Vec<FacetSequence>) {
        let size = pts.len();
        if size == 0 {
            return;
        }

        let mut i = 0;
        while i < size {
            let mut end = i + Self::FACET_SEQUENCE_SIZE + 1;
            // If only one point remains after this section, include it in this section.
            if end >= size - 1 {
                end = size;
            }
            sections.push(FacetSequence::new(Arc::clone(&pts), i, end));
            i += Self::FACET_SEQUENCE_SIZE;
        }
    }
}

struct BorrowedFacetSequenceAdder<'a, 'b> {
    sections: &'b mut Vec<FacetSequenceRef<'a>>,
    has_point: bool,
}

impl<'a> BorrowedFacetSequenceAdder<'a, '_> {
    fn visit(&mut self, geom: GeometryRef<'a>) {
        match geom {
            GeometryRef::LineString(ls) => {
                FacetSequenceTreeBuilder::add_borrowed_facet_sequences(
                    ls.coordinates_ro(),
                    self.sections,
                );
            }
            GeometryRef::LinearRing(lr) => {
                FacetSequenceTreeBuilder::add_borrowed_facet_sequences(
                    lr.coordinates_ro(),
                    self.sections,
                );
            }
            GeometryRef::Polygon(poly) => {
                if !poly.is_empty() {
                    FacetSequenceTreeBuilder::add_borrowed_facet_sequences(
                        poly.exterior_ring().coordinates_ro(),
                        self.sections,
                    );
                    for hole in poly.interior_rings() {
                        FacetSequenceTreeBuilder::add_borrowed_facet_sequences(
                            hole.coordinates_ro(),
                            self.sections,
                        );
                    }
                }
            }
            GeometryRef::MultiLineString(mls) => {
                for ls in mls.geometries() {
                    FacetSequenceTreeBuilder::add_borrowed_facet_sequences(
                        ls.coordinates_ro(),
                        self.sections,
                    );
                }
            }
            GeometryRef::MultiPolygon(mp) => {
                for poly in mp.geometries() {
                    self.visit(GeometryRef::Polygon(poly));
                }
            }
            GeometryRef::GeometryCollection(gc) => {
                for g in gc.geometries() {
                    self.visit(g.as_ref());
                }
            }
            GeometryRef::Point(pt) if !pt.is_empty() => {
                self.has_point = true;
            }
            GeometryRef::MultiPoint(mp) if !mp.is_empty() => {
                self.has_point = true;
            }
            _ => {}
        }
    }
}

struct FacetSequenceAdder<'a> {
    sections: &'a mut Vec<FacetSequence>,
}

impl GeometryComponentFilter for FacetSequenceAdder<'_> {
    fn filter_ro(&mut self, geom: GeometryRef<'_>) {
        match geom {
            GeometryRef::LineString(ls) => {
                FacetSequenceTreeBuilder::add_facet_sequences(
                    Arc::clone(ls.shared_coordinates()),
                    self.sections,
                );
            }
            GeometryRef::LinearRing(lr) => {
                FacetSequenceTreeBuilder::add_facet_sequences(
                    Arc::clone(lr.as_line_string().shared_coordinates()),
                    self.sections,
                );
            }
            GeometryRef::Point(pt) if !pt.is_empty() => {
                FacetSequenceTreeBuilder::add_facet_sequences(
                    Arc::new(pt.coordinates()),
                    self.sections,
                );
            }
            _ => {}
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::GeometryFactory;

    #[test]
    fn facet_sequence_point_line_and_line_line_distance() {
        let seq_pt = Arc::new(CoordinateSequence::from_xy(&[CoordinateXY::new(5.0, 3.0)]));
        let seq_line = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
        ]));
        let seq_line2 = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 4.0),
            CoordinateXY::new(10.0, 4.0),
        ]));

        let fs_pt = FacetSequence::new(seq_pt, 0, 1);
        let fs_line = FacetSequence::new(seq_line, 0, 2);
        let fs_line2 = FacetSequence::new(seq_line2, 0, 2);

        assert!(fs_pt.is_point());
        assert!(!fs_line.is_point());
        assert!((fs_pt.distance(&fs_line) - 3.0).abs() < 1e-12);
        assert!((fs_line.distance(&fs_pt) - 3.0).abs() < 1e-12);
        assert!((fs_line.distance(&fs_line2) - 4.0).abs() < 1e-12);

        let locs = fs_pt.nearest_locations(&fs_line).unwrap();
        assert_eq!(locs[0].to_xy(), CoordinateXY::new(5.0, 3.0));
        assert_eq!(locs[1].to_xy(), CoordinateXY::new(5.0, 0.0));

        let locs_rev = fs_line.nearest_locations(&fs_pt).unwrap();
        assert_eq!(locs_rev[0].to_xy(), CoordinateXY::new(5.0, 0.0));
        assert_eq!(locs_rev[1].to_xy(), CoordinateXY::new(5.0, 3.0));
    }

    #[test]
    fn facet_sequence_tree_builder_partitions_long_lines_and_rejects_curves() {
        let gf = GeometryFactory::new();
        let coords: Vec<CoordinateXY> = (0..20)
            .map(|i| CoordinateXY::new(i as f64, (i % 3) as f64))
            .collect();
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&coords))
            .unwrap()
            .into();

        let tree = FacetSequenceTreeBuilder::build(&line).unwrap();
        assert!(tree.is_built());
        assert!(tree.len() >= 3);

        let curved: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert!(FacetSequenceTreeBuilder::build(&curved).is_err());
    }
}
