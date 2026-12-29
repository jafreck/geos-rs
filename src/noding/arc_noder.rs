//! Arc/curve noding interfaces and intersectors matching GEOS 3.15.1:
//! - [`NodablePathItem`] (safe polymorphic replacement for `PathString*`)
//! - [`ArcIntersector`] (`include/geos/noding/ArcIntersector.h`)
//! - [`ArcIntersectionAdder`] (`include/geos/noding/ArcIntersectionAdder.h`, `src/noding/ArcIntersectionAdder.cpp`)
//! - [`ArcNoder`] (`include/geos/noding/ArcNoder.h`, `src/noding/ArcNoder.cpp`)

use std::sync::Arc;

use crate::algorithm::{CircularArcIntersectionType, CircularArcIntersector};
use crate::core::{CoordinateSequence, CoordinateXYZM, GeosError, GeosResult, PrecisionModel};

use crate::noding::arc_string::NodableArcString;
use crate::noding::noders::Noder;
use crate::noding::segment_string::{
    ContextData, NodablePath, NodedSegmentString, PathString, SegmentString,
};

// ============================================================================
// NodablePathItem
// ============================================================================

/// A polymorphic nodable path representing either a linear [`NodedSegmentString`]
/// or a curved [`NodableArcString`].
///
/// Replaces C++ `PathString*` / `dynamic_cast<SegmentString*>` / `down_cast<ArcString*>`
/// without raw pointers or runtime downcasting hazards.
#[derive(Debug, Clone)]
pub enum NodablePathItem {
    /// Linear segment string.
    Segment(NodedSegmentString),
    /// Circular arc string.
    Arc(NodableArcString),
}

impl NodablePathItem {
    /// Returns `true` if this path is a linear [`NodedSegmentString`].
    #[inline]
    pub const fn is_segment(&self) -> bool {
        matches!(self, Self::Segment(_))
    }

    /// Returns `true` if this path is a curved [`NodableArcString`].
    #[inline]
    pub const fn is_arc(&self) -> bool {
        matches!(self, Self::Arc(_))
    }

    /// Returns a reference to the inner [`NodedSegmentString`], if linear.
    #[inline]
    pub const fn as_segment(&self) -> Option<&NodedSegmentString> {
        match self {
            Self::Segment(ss) => Some(ss),
            Self::Arc(_) => None,
        }
    }

    /// Returns a mutable reference to the inner [`NodedSegmentString`], if linear.
    #[inline]
    pub fn as_segment_mut(&mut self) -> Option<&mut NodedSegmentString> {
        match self {
            Self::Segment(ss) => Some(ss),
            Self::Arc(_) => None,
        }
    }

    /// Returns a reference to the inner [`NodableArcString`], if curved.
    #[inline]
    pub const fn as_arc(&self) -> Option<&NodableArcString> {
        match self {
            Self::Arc(arc) => Some(arc),
            Self::Segment(_) => None,
        }
    }

    /// Returns a mutable reference to the inner [`NodableArcString`], if curved.
    #[inline]
    pub fn as_arc_mut(&mut self) -> Option<&mut NodableArcString> {
        match self {
            Self::Arc(arc) => Some(arc),
            Self::Segment(_) => None,
        }
    }

    /// Consumes this item and returns the inner [`NodedSegmentString`], or an error if curved.
    #[inline]
    pub fn into_segment(self) -> GeosResult<NodedSegmentString> {
        match self {
            Self::Segment(ss) => Ok(ss),
            Self::Arc(_) => Err(GeosError::unsupported_operation(
                "Expected linear SegmentString path, found ArcString",
            )),
        }
    }

    /// Consumes this item and returns the inner [`NodableArcString`], or an error if linear.
    #[inline]
    pub fn into_arc(self) -> GeosResult<NodableArcString> {
        match self {
            Self::Arc(arc) => Ok(arc),
            Self::Segment(_) => Err(GeosError::unsupported_operation(
                "Expected curved ArcString path, found SegmentString",
            )),
        }
    }
}

impl From<NodedSegmentString> for NodablePathItem {
    #[inline]
    fn from(ss: NodedSegmentString) -> Self {
        Self::Segment(ss)
    }
}

impl From<NodableArcString> for NodablePathItem {
    #[inline]
    fn from(arc: NodableArcString) -> Self {
        Self::Arc(arc)
    }
}

impl PathString for NodablePathItem {
    #[inline]
    fn get_size(&self) -> usize {
        match self {
            Self::Segment(ss) => ss.get_size(),
            Self::Arc(arc) => arc.get_size(),
        }
    }

    #[inline]
    fn length(&self) -> f64 {
        match self {
            Self::Segment(ss) => ss.length(),
            Self::Arc(arc) => arc.length(),
        }
    }

    #[inline]
    fn data(&self) -> &ContextData {
        match self {
            Self::Segment(ss) => ss.data(),
            Self::Arc(arc) => arc.data(),
        }
    }

    #[inline]
    fn set_data(&mut self, data: ContextData) {
        match self {
            Self::Segment(ss) => ss.set_data(data),
            Self::Arc(arc) => arc.set_data(data),
        }
    }

    #[inline]
    fn path_coordinates(&self) -> Option<&Arc<CoordinateSequence>> {
        match self {
            Self::Segment(ss) => ss.path_coordinates(),
            Self::Arc(arc) => arc.path_coordinates(),
        }
    }
}

impl NodablePath for NodablePathItem {
    #[inline]
    fn add_intersection_xyzm(
        &mut self,
        int_pt: CoordinateXYZM,
        path_index: usize,
    ) -> GeosResult<()> {
        match self {
            Self::Segment(ss) => ss.add_intersection_xyzm(int_pt, path_index),
            Self::Arc(arc) => arc.add_intersection_xyzm(int_pt, path_index),
        }
    }
}

// ============================================================================
// ArcIntersector
// ============================================================================

/// Strategy trait for computing intersections between circular arcs and/or
/// line segments inside a slice of [`NodablePathItem`]s (`geos::noding::ArcIntersector`).
pub trait ArcIntersector {
    /// Processes intersections between `arc_idx0` of arc path `idx0` and `arc_idx1` of arc path `idx1`.
    fn process_arc_arc(
        &mut self,
        paths: &mut [NodablePathItem],
        idx0: usize,
        arc_idx0: usize,
        idx1: usize,
        arc_idx1: usize,
    ) -> GeosResult<()>;

    /// Processes intersections between `seg_idx0` of linear path `idx0` and `seg_idx1` of linear path `idx1`.
    fn process_seg_seg(
        &mut self,
        paths: &mut [NodablePathItem],
        idx0: usize,
        seg_idx0: usize,
        idx1: usize,
        seg_idx1: usize,
    ) -> GeosResult<()>;

    /// Processes intersections between `arc_idx` of arc path `arc_path_idx` and `seg_idx` of linear path `seg_path_idx`.
    fn process_arc_seg(
        &mut self,
        paths: &mut [NodablePathItem],
        arc_path_idx: usize,
        arc_idx: usize,
        seg_path_idx: usize,
        seg_idx: usize,
    ) -> GeosResult<()>;

    /// Processes intersections between `seg_idx` of linear path `seg_path_idx` and `arc_idx` of arc path `arc_path_idx`.
    #[inline]
    fn process_seg_arc(
        &mut self,
        paths: &mut [NodablePathItem],
        seg_path_idx: usize,
        seg_idx: usize,
        arc_path_idx: usize,
        arc_idx: usize,
    ) -> GeosResult<()> {
        self.process_arc_seg(paths, arc_path_idx, arc_idx, seg_path_idx, seg_idx)
    }

    /// Reports whether intersection processing may stop early. Default: `false`.
    #[inline]
    fn is_done(&self) -> bool {
        false
    }
}

impl<T: ArcIntersector + ?Sized> ArcIntersector for &mut T {
    #[inline]
    fn process_arc_arc(
        &mut self,
        paths: &mut [NodablePathItem],
        idx0: usize,
        arc_idx0: usize,
        idx1: usize,
        arc_idx1: usize,
    ) -> GeosResult<()> {
        (**self).process_arc_arc(paths, idx0, arc_idx0, idx1, arc_idx1)
    }

    #[inline]
    fn process_seg_seg(
        &mut self,
        paths: &mut [NodablePathItem],
        idx0: usize,
        seg_idx0: usize,
        idx1: usize,
        seg_idx1: usize,
    ) -> GeosResult<()> {
        (**self).process_seg_seg(paths, idx0, seg_idx0, idx1, seg_idx1)
    }

    #[inline]
    fn process_arc_seg(
        &mut self,
        paths: &mut [NodablePathItem],
        arc_path_idx: usize,
        arc_idx: usize,
        seg_path_idx: usize,
        seg_idx: usize,
    ) -> GeosResult<()> {
        (**self).process_arc_seg(paths, arc_path_idx, arc_idx, seg_path_idx, seg_idx)
    }

    #[inline]
    fn process_seg_arc(
        &mut self,
        paths: &mut [NodablePathItem],
        seg_path_idx: usize,
        seg_idx: usize,
        arc_path_idx: usize,
        arc_idx: usize,
    ) -> GeosResult<()> {
        (**self).process_seg_arc(paths, seg_path_idx, seg_idx, arc_path_idx, arc_idx)
    }

    #[inline]
    fn is_done(&self) -> bool {
        (**self).is_done()
    }
}

// ============================================================================
// ArcIntersectionAdder
// ============================================================================

/// Computes intersections between circular arcs and/or line segments using a
/// [`CircularArcIntersector`] and adds intersection nodes to each path
/// (`geos::noding::ArcIntersectionAdder`).
#[derive(Debug, Clone)]
pub struct ArcIntersectionAdder {
    intersector: CircularArcIntersector,
}

impl Default for ArcIntersectionAdder {
    #[inline]
    fn default() -> Self {
        Self::new(CircularArcIntersector::new())
    }
}

impl ArcIntersectionAdder {
    /// Creates an `ArcIntersectionAdder` wrapping `intersector`.
    #[inline]
    pub const fn new(intersector: CircularArcIntersector) -> Self {
        Self { intersector }
    }

    /// Creates an `ArcIntersectionAdder` configured with `precision_model`.
    #[inline]
    pub const fn with_precision_model(precision_model: PrecisionModel) -> Self {
        Self::new(CircularArcIntersector::with_precision_model(
            precision_model,
        ))
    }

    /// Returns a reference to the underlying [`CircularArcIntersector`].
    #[inline]
    pub const fn intersector(&self) -> &CircularArcIntersector {
        &self.intersector
    }

    /// Returns a mutable reference to the underlying [`CircularArcIntersector`].
    #[inline]
    pub fn intersector_mut(&mut self) -> &mut CircularArcIntersector {
        &mut self.intersector
    }

    /// Consumes this adder and returns its [`CircularArcIntersector`].
    #[inline]
    pub fn into_intersector(self) -> CircularArcIntersector {
        self.intersector
    }

    /// Returns `true` if `i1` and `i2` are adjacent indices (`|i1 - i2| == 1`).
    #[inline]
    pub const fn is_adjacent_segments(i1: usize, i2: usize) -> bool {
        i1.abs_diff(i2) == 1
    }

    #[inline]
    fn is_trivial_intersection(&self, same_path: bool, seg_idx0: usize, seg_idx1: usize) -> bool {
        if !same_path {
            return false;
        }
        if self.intersector.num_points() != 1 {
            return false;
        }
        Self::is_adjacent_segments(seg_idx0, seg_idx1)
    }
}

impl ArcIntersector for ArcIntersectionAdder {
    fn process_arc_arc(
        &mut self,
        paths: &mut [NodablePathItem],
        idx0: usize,
        arc_idx0: usize,
        idx1: usize,
        arc_idx1: usize,
    ) -> GeosResult<()> {
        let same_path = idx0 == idx1;
        if same_path && arc_idx0 == arc_idx1 {
            return Ok(());
        }

        {
            let arc0 = paths[idx0]
                .as_arc()
                .ok_or_else(|| GeosError::illegal_argument("Expected ArcString at idx0"))?
                .get_arc(arc_idx0);
            let arc1 = paths[idx1]
                .as_arc()
                .ok_or_else(|| GeosError::illegal_argument("Expected ArcString at idx1"))?
                .get_arc(arc_idx1);
            self.intersector.intersects_arcs(arc0, arc1);
        }

        if self.intersector.result() == CircularArcIntersectionType::NoIntersection {
            return Ok(());
        }

        if self.is_trivial_intersection(same_path, arc_idx0, arc_idx1) {
            return Ok(());
        }

        for i in 0..self.intersector.num_points() {
            let pt = *self.intersector.point(i);
            paths[idx0]
                .as_arc_mut()
                .expect("validated Arc")
                .add_intersection_xyzm(pt, arc_idx0)?;
            paths[idx1]
                .as_arc_mut()
                .expect("validated Arc")
                .add_intersection_xyzm(pt, arc_idx1)?;
        }

        for i in 0..self.intersector.num_arcs() {
            let arc = self.intersector.arc(i);
            let seq = arc.coordinate_sequence();
            let pos = arc.coordinate_position();
            for j in [0usize, 2usize] {
                let pt = seq.get_xyzm(pos + j);
                paths[idx0]
                    .as_arc_mut()
                    .expect("validated Arc")
                    .add_intersection_xyzm(pt, arc_idx0)?;
                paths[idx1]
                    .as_arc_mut()
                    .expect("validated Arc")
                    .add_intersection_xyzm(pt, arc_idx1)?;
            }
        }

        Ok(())
    }

    fn process_arc_seg(
        &mut self,
        paths: &mut [NodablePathItem],
        arc_path_idx: usize,
        arc_idx: usize,
        seg_path_idx: usize,
        seg_idx: usize,
    ) -> GeosResult<()> {
        {
            let arc = paths[arc_path_idx]
                .as_arc()
                .ok_or_else(|| GeosError::illegal_argument("Expected ArcString at arc_path_idx"))?
                .get_arc(arc_idx);
            let seg = paths[seg_path_idx].as_segment().ok_or_else(|| {
                GeosError::illegal_argument("Expected SegmentString at seg_path_idx")
            })?;
            const USE_SEG_ENDPOINTS: bool = false;
            self.intersector.intersects_arc_segment(
                arc,
                seg.coordinates(),
                seg_idx,
                seg_idx + 1,
                USE_SEG_ENDPOINTS,
            );
        }

        if self.intersector.result() == CircularArcIntersectionType::NoIntersection {
            return Ok(());
        }

        for i in 0..self.intersector.num_points() {
            let pt = *self.intersector.point(i);
            paths[arc_path_idx]
                .as_arc_mut()
                .expect("validated Arc")
                .add_intersection_xyzm(pt, arc_idx)?;
            paths[seg_path_idx]
                .as_segment_mut()
                .expect("validated Segment")
                .add_intersection_xyzm(pt, seg_idx)?;
        }

        Ok(())
    }

    fn process_seg_seg(
        &mut self,
        paths: &mut [NodablePathItem],
        idx0: usize,
        seg_idx0: usize,
        idx1: usize,
        seg_idx1: usize,
    ) -> GeosResult<()> {
        let same_path = idx0 == idx1;
        if same_path && seg_idx0 == seg_idx1 {
            return Ok(());
        }

        {
            let seg0 = paths[idx0]
                .as_segment()
                .ok_or_else(|| GeosError::illegal_argument("Expected SegmentString at idx0"))?;
            let seg1 = paths[idx1]
                .as_segment()
                .ok_or_else(|| GeosError::illegal_argument("Expected SegmentString at idx1"))?;
            self.intersector.intersects_segments(
                seg0.coordinates(),
                seg_idx0,
                seg_idx0 + 1,
                seg1.coordinates(),
                seg_idx1,
                seg_idx1 + 1,
            );
        }

        if self.intersector.result() == CircularArcIntersectionType::NoIntersection {
            return Ok(());
        }

        if self.is_trivial_intersection(same_path, seg_idx0, seg_idx1) {
            return Ok(());
        }

        for i in 0..self.intersector.num_points() {
            let pt = *self.intersector.point(i);
            paths[idx0]
                .as_segment_mut()
                .expect("validated Segment")
                .add_intersection_xyzm(pt, seg_idx0)?;
        }

        Ok(())
    }
}

// ============================================================================
// ArcNoder
// ============================================================================

/// Trait for noders capable of noding mixed linear ([`NodedSegmentString`]) and
/// curved ([`NodableArcString`]) paths (`geos::noding::ArcNoder`).
pub trait ArcNoder: Noder {
    /// Computes intersection nodes across all linear and curved paths in `input_paths`.
    fn compute_path_nodes(&mut self, input_paths: Vec<NodablePathItem>) -> GeosResult<()>;

    /// Returns the split linear and curved paths resulting from [`Self::compute_path_nodes`].
    fn get_noded_paths(&mut self) -> GeosResult<Vec<NodablePathItem>>;
}

/// Helper implementing [`Noder::compute_nodes`] in terms of [`ArcNoder::compute_path_nodes`]
/// (matching `ArcNoder::computeNodes`).
pub fn compute_segment_nodes_via_paths<N: ArcNoder + ?Sized>(
    noder: &mut N,
    seg_strings: Vec<NodedSegmentString>,
) -> GeosResult<()> {
    let paths = seg_strings
        .into_iter()
        .map(NodablePathItem::Segment)
        .collect();
    ArcNoder::compute_path_nodes(noder, paths)
}

/// Helper implementing [`Noder::get_noded_substrings`] in terms of [`ArcNoder::get_noded_paths`]
/// (matching `ArcNoder::getNodedSubstrings`).
pub fn get_noded_substrings_via_paths<N: ArcNoder + ?Sized>(
    noder: &mut N,
) -> GeosResult<Vec<NodedSegmentString>> {
    let paths = ArcNoder::get_noded_paths(noder)?;
    let mut seg_strings = Vec::with_capacity(paths.len());
    for path in paths {
        seg_strings.push(path.into_segment()?);
    }
    Ok(seg_strings)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;
    use crate::geom::CircularArc;

    fn make_semicircle_arc_path(tag: usize) -> NodablePathItem {
        let seq = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(0.0, 1.0),
            CoordinateXY::new(-1.0, 0.0),
        ]));
        let arc = CircularArc::new(Arc::clone(&seq), 0);
        NodablePathItem::Arc(NodableArcString::new(
            vec![arc],
            Some(seq),
            false,
            false,
            ContextData::index(tag),
        ))
    }

    fn make_segment_path(coords: &[(f64, f64)], tag: usize) -> NodablePathItem {
        let pts: Vec<CoordinateXY> = coords
            .iter()
            .map(|&(x, y)| CoordinateXY::new(x, y))
            .collect();
        NodablePathItem::Segment(NodedSegmentString::from_sequence(
            CoordinateSequence::from_xy(&pts),
            false,
            false,
            ContextData::index(tag),
        ))
    }

    #[test]
    fn arc_intersection_adder_nodes_arc_segment_and_arc_arc() {
        let mut paths = vec![
            make_semicircle_arc_path(0),
            make_segment_path(&[(0.0, -2.0), (0.0, 2.0)], 1),
        ];

        let mut adder = ArcIntersectionAdder::default();
        adder.process_arc_seg(&mut paths, 0, 0, 1, 0).unwrap();

        let noded_arcs = paths[0].as_arc().unwrap().noded();
        assert_eq!(noded_arcs.len(), 2);
        assert_eq!(noded_arcs[0].get_arc(0).p2(), CoordinateXY::new(0.0, 1.0));
        assert_eq!(noded_arcs[1].get_arc(0).p0(), CoordinateXY::new(0.0, 1.0));

        let mut noded_segs = Vec::new();
        paths[1]
            .as_segment_mut()
            .unwrap()
            .node_list_mut()
            .add_split_edges(&mut noded_segs);
        assert_eq!(noded_segs.len(), 2);
        assert_eq!(noded_segs[0].coordinate_xy(1), CoordinateXY::new(0.0, 1.0));
    }

    #[test]
    fn arc_intersection_adder_handles_cocircular_overlap() {
        // Radius-5 circle centered at (0, 0) using exact integer Pythagorean points:
        // Arc 1: (5,0) -> (0,5) -> (-5,0)
        // Arc 2: (3,4) -> (0,5) -> (-3,4) (strictly contained in Arc 1, splitting it into 3 arcs)
        let seq1 = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(5.0, 0.0),
            CoordinateXY::new(0.0, 5.0),
            CoordinateXY::new(-5.0, 0.0),
        ]));
        let a1 = CircularArc::new(Arc::clone(&seq1), 0);

        let seq2 = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(3.0, 4.0),
            CoordinateXY::new(0.0, 5.0),
            CoordinateXY::new(-3.0, 4.0),
        ]));
        let a2 = CircularArc::new(Arc::clone(&seq2), 0);

        let mut paths = vec![
            NodablePathItem::Arc(NodableArcString::new(
                vec![a1],
                Some(seq1),
                false,
                false,
                ContextData::index(0),
            )),
            NodablePathItem::Arc(NodableArcString::new(
                vec![a2],
                Some(seq2),
                false,
                false,
                ContextData::index(1),
            )),
        ];

        let mut adder = ArcIntersectionAdder::default();
        adder.process_arc_arc(&mut paths, 0, 0, 1, 0).unwrap();
        assert_eq!(
            adder.intersector().result(),
            CircularArcIntersectionType::CocircularIntersection
        );

        let split0 = paths[0].as_arc().unwrap().noded();
        assert_eq!(split0.len(), 3);
        assert_eq!(split0[0].get_arc(0).p0(), CoordinateXY::new(5.0, 0.0));
        assert_eq!(split0[0].get_arc(0).p2(), CoordinateXY::new(3.0, 4.0));
        assert_eq!(split0[1].get_arc(0).p0(), CoordinateXY::new(3.0, 4.0));
        assert_eq!(split0[1].get_arc(0).p2(), CoordinateXY::new(-3.0, 4.0));
        assert_eq!(split0[2].get_arc(0).p0(), CoordinateXY::new(-3.0, 4.0));
        assert_eq!(split0[2].get_arc(0).p2(), CoordinateXY::new(-5.0, 0.0));
    }

    #[test]
    fn nodable_path_item_type_checks_and_seg_seg_noding() {
        let mut paths = vec![
            make_segment_path(&[(0.0, 0.0), (10.0, 10.0)], 1),
            make_segment_path(&[(0.0, 10.0), (10.0, 0.0)], 2),
        ];
        let mut adder = ArcIntersectionAdder::default();
        adder.process_seg_seg(&mut paths, 0, 0, 1, 0).unwrap();
        adder.process_seg_seg(&mut paths, 1, 0, 0, 0).unwrap();

        let mut s0 = Vec::new();
        paths[0]
            .as_segment_mut()
            .unwrap()
            .node_list_mut()
            .add_split_edges(&mut s0);
        assert_eq!(s0.len(), 2);
        assert_eq!(s0[0].coordinate_xy(1), CoordinateXY::new(5.0, 5.0));

        assert!(paths[0].clone().into_arc().is_err());
        assert!(make_semicircle_arc_path(3).into_segment().is_err());
    }
}
