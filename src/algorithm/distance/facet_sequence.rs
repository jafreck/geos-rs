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
        let mut env = Envelope::NULL;
        for i in start..end {
            env.expand_to_include_coord(&pts.get_xy(i));
        }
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
    pub fn distance(&self, other: &FacetSequence) -> f64 {
        let is_point_this = self.is_point();
        let is_point_other = other.is_point();

        if is_point_this && is_point_other {
            let pt = self.pts.get_xyz(self.start);
            let seq_pt = other.pts.get_xyz(other.start);
            pt.distance(&seq_pt)
        } else if is_point_this {
            let pt = self.pts.get_xyz(self.start);
            Self::compute_distance_point_line(&pt, other, None)
        } else if is_point_other {
            let seq_pt = other.pts.get_xyz(other.start);
            Self::compute_distance_point_line(&seq_pt, self, None)
        } else {
            self.compute_distance_line_line(other, None)
        }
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
