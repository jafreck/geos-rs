//! Core noder traits and concrete noder implementations matching GEOS 3.15.1:
//! - [`Noder`] (`include/geos/noding/Noder.h`, `src/noding/Noder.cpp`)
//! - [`SinglePassNoder`] (`include/geos/noding/SinglePassNoder.h`)
//! - [`SimpleNoder`] (`include/geos/noding/SimpleNoder.h`, `src/noding/SimpleNoder.cpp`)
//! - [`IteratedNoder`] (`include/geos/noding/IteratedNoder.h`, `src/noding/IteratedNoder.cpp`)
//! - [`ScaledNoder`] (`include/geos/noding/ScaledNoder.h`, `src/noding/ScaledNoder.cpp`)
//! - [`ValidatingNoder`] (`include/geos/noding/ValidatingNoder.h`, `src/noding/ValidatingNoder.cpp`)
//! - [`BoundaryChainNoder`] (`include/geos/noding/BoundaryChainNoder.h`, `src/noding/BoundaryChainNoder.cpp`)
//! - [`SegmentExtractingNoder`] (`include/geos/noding/SegmentExtractingNoder.h`, `src/noding/SegmentExtractingNoder.cpp`)

use crate::core::fxhash::{fx_hash_map, fx_hash_set, FxHashMap, FxHashSet};
use std::cmp::Ordering;
use std::sync::Arc;

use crate::algorithm::LineIntersector;
use crate::core::{
    Coord, CoordKey2D, CoordinateLessThan, CoordinateSequence, CoordinateXY, GeosError, GeosResult,
    PrecisionModel,
};
use crate::geom::{RepeatedPointRemover, RepeatedPointTester};

use crate::noding::arc_noder::{
    compute_segment_nodes_via_paths, get_noded_substrings_via_paths, ArcIntersectionAdder,
    ArcIntersector, ArcNoder, NodablePathItem,
};
use crate::noding::intersector::{IntersectionAdder, SegmentIntersector};
use crate::noding::mc_index_noder::MCIndexNoder;
use crate::noding::segment_string::{NodedSegmentString, PathString, SegmentString};
use crate::noding::validator::FastNodingValidator;

// ============================================================================
// Noder & SinglePassNoder
// ============================================================================

/// Computes all intersections between segments in a collection of [`NodedSegmentString`]s
/// and returns fully noded split substrings (`geos::noding::Noder`).
pub trait Noder {
    /// Computes the noding for `seg_strings`.
    fn compute_nodes(&mut self, seg_strings: Vec<NodedSegmentString>) -> GeosResult<()>;

    /// Returns the fully noded [`NodedSegmentString`] substrings produced by
    /// [`Self::compute_nodes`].
    fn get_noded_substrings(&mut self) -> GeosResult<Vec<NodedSegmentString>>;

    /// Computes noding for a collection of [`NodablePathItem`]s (`Noder::computePathNodes`).
    ///
    /// By default only linear [`NodedSegmentString`] paths are supported; curved paths return
    /// [`GeosError::UnsupportedOperation`].
    fn compute_path_nodes(&mut self, input_paths: Vec<NodablePathItem>) -> GeosResult<()> {
        let mut seg_strings = Vec::with_capacity(input_paths.len());
        for path in input_paths {
            match path {
                NodablePathItem::Segment(ss) => seg_strings.push(ss),
                NodablePathItem::Arc(_) => {
                    return Err(GeosError::unsupported_operation(
                        "Noder does not support curved paths",
                    ));
                }
            }
        }
        self.compute_nodes(seg_strings)
    }

    /// Returns the fully noded [`NodablePathItem`]s (`Noder::getNodedPaths`).
    fn get_noded_paths(&mut self) -> GeosResult<Vec<NodablePathItem>> {
        let noded = self.get_noded_substrings()?;
        Ok(noded.into_iter().map(NodablePathItem::Segment).collect())
    }
}

impl<N: Noder + ?Sized> Noder for &mut N {
    #[inline]
    fn compute_nodes(&mut self, seg_strings: Vec<NodedSegmentString>) -> GeosResult<()> {
        (**self).compute_nodes(seg_strings)
    }

    #[inline]
    fn get_noded_substrings(&mut self) -> GeosResult<Vec<NodedSegmentString>> {
        (**self).get_noded_substrings()
    }

    #[inline]
    fn compute_path_nodes(&mut self, input_paths: Vec<NodablePathItem>) -> GeosResult<()> {
        (**self).compute_path_nodes(input_paths)
    }

    #[inline]
    fn get_noded_paths(&mut self) -> GeosResult<Vec<NodablePathItem>> {
        (**self).get_noded_paths()
    }
}

/// Base trait for [`Noder`]s that perform a single pass using a configurable
/// [`SegmentIntersector`] (`geos::noding::SinglePassNoder`).
pub trait SinglePassNoder<I: SegmentIntersector>: Noder {
    /// Replaces the [`SegmentIntersector`] used by this noder.
    fn set_segment_intersector(&mut self, new_seg_int: I);
}

// ============================================================================
// SimpleNoder
// ============================================================================

/// Nodes a set of [`NodedSegmentString`]s and/or [`crate::noding::NodableArcString`]s by
/// performing a brute-force comparison of every component against every other one
/// (`geos::noding::SimpleNoder`).
#[derive(Debug)]
pub struct SimpleNoder<I = ArcIntersectionAdder> {
    intersector: I,
    path_strings: Vec<NodablePathItem>,
}

impl Default for SimpleNoder<ArcIntersectionAdder> {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl SimpleNoder<ArcIntersectionAdder> {
    /// Creates a `SimpleNoder` with a default [`ArcIntersectionAdder`].
    #[inline]
    pub fn new() -> Self {
        Self::with_intersector(ArcIntersectionAdder::default())
    }
}

impl<I> SimpleNoder<I> {
    /// Creates a `SimpleNoder` with the specified [`ArcIntersector`].
    #[inline]
    pub const fn with_intersector(intersector: I) -> Self {
        Self {
            intersector,
            path_strings: Vec::new(),
        }
    }

    /// Replaces the [`ArcIntersector`] used by this noder.
    #[inline]
    pub fn set_arc_intersector(&mut self, intersector: I) {
        self.intersector = intersector;
    }

    /// Returns a reference to the stored [`ArcIntersector`].
    #[inline]
    pub const fn arc_intersector(&self) -> &I {
        &self.intersector
    }

    /// Returns a mutable reference to the stored [`ArcIntersector`].
    #[inline]
    pub fn arc_intersector_mut(&mut self) -> &mut I {
        &mut self.intersector
    }

    /// Brute-force nodes a linear slice of [`NodedSegmentString`]s using any
    /// [`SegmentIntersector`].
    pub fn compute_segment_nodes_with<S: SegmentIntersector + ?Sized>(
        seg_strings: &mut [NodedSegmentString],
        seg_int: &mut S,
    ) -> GeosResult<()> {
        let n = seg_strings.len();
        for idx0 in 0..n {
            let len0 = seg_strings[idx0].get_size();
            for idx1 in 0..n {
                let len1 = seg_strings[idx1].get_size();
                for i in 0..len0 {
                    for j in 0..len1 {
                        if seg_int.is_done() {
                            return Ok(());
                        }
                        seg_int.process_intersections(seg_strings, idx0, i, idx1, j)?;
                    }
                }
            }
        }
        Ok(())
    }
}

impl<I: ArcIntersector> SimpleNoder<I> {
    fn compute_intersects(&mut self, idx0: usize, idx1: usize) -> GeosResult<()> {
        let linear0 = self.path_strings[idx0].is_segment();
        let linear1 = self.path_strings[idx1].is_segment();
        let size0 = self.path_strings[idx0].get_size();
        let size1 = self.path_strings[idx1].get_size();

        for i in 0..size0 {
            for j in 0..size1 {
                if self.intersector.is_done() {
                    return Ok(());
                }
                match (linear0, linear1) {
                    (true, true) => {
                        self.intersector.process_seg_seg(
                            &mut self.path_strings,
                            idx0,
                            i,
                            idx1,
                            j,
                        )?;
                    }
                    (false, false) => {
                        self.intersector.process_arc_arc(
                            &mut self.path_strings,
                            idx0,
                            i,
                            idx1,
                            j,
                        )?;
                    }
                    (false, true) => {
                        self.intersector.process_arc_seg(
                            &mut self.path_strings,
                            idx0,
                            i,
                            idx1,
                            j,
                        )?;
                    }
                    (true, false) => {
                        self.intersector.process_seg_arc(
                            &mut self.path_strings,
                            idx0,
                            i,
                            idx1,
                            j,
                        )?;
                    }
                }
            }
        }
        Ok(())
    }
}

impl<I: ArcIntersector> ArcNoder for SimpleNoder<I> {
    fn compute_path_nodes(&mut self, input_paths: Vec<NodablePathItem>) -> GeosResult<()> {
        self.path_strings = input_paths;
        let n = self.path_strings.len();
        for idx0 in 0..n {
            for idx1 in 0..n {
                if self.intersector.is_done() {
                    return Ok(());
                }
                self.compute_intersects(idx0, idx1)?;
            }
        }
        Ok(())
    }

    fn get_noded_paths(&mut self) -> GeosResult<Vec<NodablePathItem>> {
        let mut noded_paths = Vec::new();

        for path in &mut self.path_strings {
            match path {
                NodablePathItem::Segment(nss) => {
                    let mut tmp = Vec::new();
                    nss.node_list_mut().add_split_edges(&mut tmp);
                    noded_paths.extend(tmp.into_iter().map(NodablePathItem::Segment));
                }
                NodablePathItem::Arc(nas) => {
                    let mut tmp = Vec::new();
                    nas.get_noded(&mut tmp);
                    noded_paths.extend(tmp.into_iter().map(NodablePathItem::Arc));
                }
            }
        }

        Ok(noded_paths)
    }
}

impl<I: ArcIntersector> Noder for SimpleNoder<I> {
    #[inline]
    fn compute_nodes(&mut self, seg_strings: Vec<NodedSegmentString>) -> GeosResult<()> {
        compute_segment_nodes_via_paths(self, seg_strings)
    }

    #[inline]
    fn get_noded_substrings(&mut self) -> GeosResult<Vec<NodedSegmentString>> {
        get_noded_substrings_via_paths(self)
    }

    #[inline]
    fn compute_path_nodes(&mut self, input_paths: Vec<NodablePathItem>) -> GeosResult<()> {
        <Self as ArcNoder>::compute_path_nodes(self, input_paths)
    }

    #[inline]
    fn get_noded_paths(&mut self) -> GeosResult<Vec<NodablePathItem>> {
        <Self as ArcNoder>::get_noded_paths(self)
    }
}

// ============================================================================
// IteratedNoder
// ============================================================================

/// Nodes a set of [`NodedSegmentString`]s completely by repeating single-pass
/// [`MCIndexNoder`] passes until no further interior intersections are found
/// (`geos::noding::IteratedNoder`).
///
/// If roundoff prevents convergence beyond [`Self::MAX_ITER`] (configurable via
/// [`Self::set_maximum_iterations`]), returns [`GeosError::Topology`].
#[derive(Debug, Clone)]
pub struct IteratedNoder {
    pm: Option<PrecisionModel>,
    noded_seg_strings: Vec<NodedSegmentString>,
    max_iter: usize,
}

impl Default for IteratedNoder {
    #[inline]
    fn default() -> Self {
        Self::floating()
    }
}

impl IteratedNoder {
    /// Default maximum number of noding iterations (`5`).
    pub const MAX_ITER: usize = 5;

    /// Creates an `IteratedNoder` with an optional [`PrecisionModel`].
    #[inline]
    pub const fn new(pm: Option<PrecisionModel>) -> Self {
        Self {
            pm,
            noded_seg_strings: Vec::new(),
            max_iter: Self::MAX_ITER,
        }
    }

    /// Creates an `IteratedNoder` with the specified [`PrecisionModel`].
    #[inline]
    pub const fn with_precision_model(pm: PrecisionModel) -> Self {
        Self::new(Some(pm))
    }

    /// Creates an `IteratedNoder` using full floating-point precision.
    #[inline]
    pub const fn floating() -> Self {
        Self::new(None)
    }

    /// Sets the maximum number of iterations before aborting non-convergent noding.
    #[inline]
    pub fn set_maximum_iterations(&mut self, max_iter: usize) {
        self.max_iter = max_iter;
    }

    /// Returns the configured maximum iteration count.
    #[inline]
    pub const fn maximum_iterations(&self) -> usize {
        self.max_iter
    }

    fn node_once(
        &self,
        seg_strings: Vec<NodedSegmentString>,
    ) -> GeosResult<(Vec<NodedSegmentString>, usize, Option<CoordinateXY>)> {
        let li = match self.pm {
            Some(pm) => LineIntersector::with_precision_model(pm),
            None => LineIntersector::new(),
        };
        let mut si = IntersectionAdder::new(li);
        let mut noder = MCIndexNoder::with_intersector(&mut si);
        noder.compute_nodes(seg_strings)?;
        let updated = Noder::get_noded_substrings(&mut noder)?;
        let num_interior = si.num_interior_intersections;
        let int_pt = if si.has_proper_interior_intersection() {
            Some(si.proper_intersection_point().to_xy())
        } else {
            None
        };
        Ok((updated, num_interior, int_pt))
    }
}

impl Noder for IteratedNoder {
    fn compute_nodes(&mut self, seg_strings: Vec<NodedSegmentString>) -> GeosResult<()> {
        let mut noding_iteration_count: usize = 0;
        let mut last_nodes_created: isize = -1;
        let mut intersection_point = CoordinateXY::NULL;
        let mut current = seg_strings;

        loop {
            let (updated, num_interior_intersections, int_pt) = self.node_once(current)?;
            if let Some(pt) = int_pt {
                intersection_point = pt;
            }
            current = updated;
            noding_iteration_count += 1;
            let nodes_created = num_interior_intersections as isize;

            if last_nodes_created > 0
                && nodes_created >= last_nodes_created
                && noding_iteration_count > self.max_iter
            {
                let msg = format!(
                    "Iterated noding failed to converge after {noding_iteration_count} iterations (near {intersection_point})"
                );
                return if intersection_point.is_null() {
                    Err(GeosError::topology(msg))
                } else {
                    Err(GeosError::topology_at_xy(
                        msg,
                        intersection_point.x,
                        intersection_point.y,
                    ))
                };
            }

            last_nodes_created = nodes_created;
            if last_nodes_created <= 0 {
                break;
            }
        }

        self.noded_seg_strings = current;
        Ok(())
    }

    fn get_noded_substrings(&mut self) -> GeosResult<Vec<NodedSegmentString>> {
        Ok(std::mem::take(&mut self.noded_seg_strings))
    }
}

// ============================================================================
// ScaledNoder
// ============================================================================

/// Wraps another [`Noder`] and scales its input coordinates into the integer domain
/// before noding, then rescales the resulting substrings back to the original domain
/// (`geos::noding::ScaledNoder`).
#[derive(Debug, Clone)]
pub struct ScaledNoder<N> {
    noder: N,
    scale_factor: f64,
    offset_x: f64,
    offset_y: f64,
    is_scaled: bool,
}

impl<N> ScaledNoder<N> {
    /// Creates a `ScaledNoder` with `scale_factor` and zero X/Y offsets.
    #[inline]
    pub fn new(noder: N, scale_factor: f64) -> Self {
        Self::with_offset(noder, scale_factor, 0.0, 0.0)
    }

    /// Creates a `ScaledNoder` with `scale_factor` and `(offset_x, offset_y)`.
    #[inline]
    pub fn with_offset(noder: N, scale_factor: f64, offset_x: f64, offset_y: f64) -> Self {
        Self {
            noder,
            scale_factor,
            offset_x,
            offset_y,
            is_scaled: scale_factor != 1.0,
        }
    }

    /// Returns `true` if `scale_factor == 1.0` (integer precision, no scaling needed).
    #[inline]
    pub fn is_integer_precision(&self) -> bool {
        self.scale_factor == 1.0
    }

    /// Returns the configured scale factor.
    #[inline]
    pub const fn scale_factor(&self) -> f64 {
        self.scale_factor
    }

    /// Returns the configured X offset.
    #[inline]
    pub const fn offset_x(&self) -> f64 {
        self.offset_x
    }

    /// Returns the configured Y offset.
    #[inline]
    pub const fn offset_y(&self) -> f64 {
        self.offset_y
    }

    /// Returns a reference to the wrapped noder.
    #[inline]
    pub const fn inner(&self) -> &N {
        &self.noder
    }

    /// Returns a mutable reference to the wrapped noder.
    #[inline]
    pub fn inner_mut(&mut self) -> &mut N {
        &mut self.noder
    }

    /// Consumes this wrapper and returns the inner noder.
    #[inline]
    pub fn into_inner(self) -> N {
        self.noder
    }

    /// Scales a coordinate in place into the rounded integer domain.
    #[inline]
    pub fn scale_coord(&self, c: &mut CoordinateXY) {
        c.x = crate::core::util::round((c.x - self.offset_x) * self.scale_factor);
        c.y = crate::core::util::round((c.y - self.offset_y) * self.scale_factor);
    }

    /// Rescales a coordinate in place back from the scaled domain.
    #[inline]
    pub fn rescale_coord(&self, c: &mut CoordinateXY) {
        c.x = c.x / self.scale_factor + self.offset_x;
        c.y = c.y / self.scale_factor + self.offset_y;
    }

    fn scale_segment_strings(&self, seg_strings: &mut [NodedSegmentString]) {
        for ss in seg_strings.iter_mut() {
            let mut cs = (**ss.coordinates()).clone();
            for i in 0..cs.len() {
                let mut xy = cs.get_xy(i);
                self.scale_coord(&mut xy);
                cs.set_x(i, xy.x);
                cs.set_y(i, xy.y);
            }

            let mut rpt = RepeatedPointTester::new();
            if rpt.has_repeated_point_seq(&cs) {
                let cs2 = RepeatedPointRemover::remove_repeated_points_seq(&cs, 0.0);
                *ss = NodedSegmentString::from_sequence(
                    cs2,
                    ss.construct_z(),
                    ss.construct_m(),
                    ss.data().clone(),
                );
            } else {
                ss.set_coordinates(Arc::new(cs));
            }
        }
    }

    fn rescale_segment_strings(&self, seg_strings: &mut [NodedSegmentString]) {
        for ss in seg_strings.iter_mut() {
            let mut cs = (**ss.coordinates()).clone();
            for i in 0..cs.len() {
                let mut xy = cs.get_xy(i);
                self.rescale_coord(&mut xy);
                cs.set_x(i, xy.x);
                cs.set_y(i, xy.y);
            }
            ss.set_coordinates(Arc::new(cs));
        }
    }
}

impl<N: Noder> Noder for ScaledNoder<N> {
    fn compute_nodes(&mut self, mut input_seg_str: Vec<NodedSegmentString>) -> GeosResult<()> {
        if self.is_scaled {
            self.scale_segment_strings(&mut input_seg_str);
        }
        self.noder.compute_nodes(input_seg_str)
    }

    fn get_noded_substrings(&mut self) -> GeosResult<Vec<NodedSegmentString>> {
        let mut split = self.noder.get_noded_substrings()?;
        if self.is_scaled {
            self.rescale_segment_strings(&mut split);
        }
        Ok(split)
    }
}

// ============================================================================
// ValidatingNoder
// ============================================================================

/// Wrapper for any [`Noder`] that validates the resulting noded arrangement using
/// [`FastNodingValidator`], returning [`GeosError::Topology`] on noding errors
/// (`geos::noding::ValidatingNoder`).
#[derive(Debug)]
pub struct ValidatingNoder<N> {
    noder: N,
    noded_ss: Vec<NodedSegmentString>,
}

impl<N> ValidatingNoder<N> {
    /// Creates a `ValidatingNoder` wrapping `noder`.
    #[inline]
    pub fn new(noder: N) -> Self {
        Self {
            noder,
            noded_ss: Vec::new(),
        }
    }

    /// Returns a reference to the wrapped noder.
    #[inline]
    pub const fn inner(&self) -> &N {
        &self.noder
    }

    /// Returns a mutable reference to the wrapped noder.
    #[inline]
    pub fn inner_mut(&mut self) -> &mut N {
        &mut self.noder
    }

    /// Consumes this wrapper and returns the inner noder.
    #[inline]
    pub fn into_inner(self) -> N {
        self.noder
    }

    /// Validates the currently cached noded substrings using [`FastNodingValidator`].
    pub fn validate(&self) -> GeosResult<()> {
        let mut nv = FastNodingValidator::new(&self.noded_ss);
        nv.check_valid()
    }
}

impl<N: Noder> Noder for ValidatingNoder<N> {
    fn compute_nodes(&mut self, seg_strings: Vec<NodedSegmentString>) -> GeosResult<()> {
        self.noder.compute_nodes(seg_strings)?;
        self.noded_ss = self.noder.get_noded_substrings()?;
        self.validate()
    }

    fn get_noded_substrings(&mut self) -> GeosResult<Vec<NodedSegmentString>> {
        Ok(std::mem::take(&mut self.noded_ss))
    }
}

// ============================================================================
// BoundaryChainNoder
// ============================================================================

/// Canonical undirected 2D segment key for boundary-segment cancellation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct BoundarySegmentKey {
    p0: CoordKey2D,
    p1: CoordKey2D,
}

impl BoundarySegmentKey {
    #[inline]
    fn new(a: CoordinateXY, b: CoordinateXY) -> Self {
        if CoordinateLessThan::total_cmp(&a, &b) == Ordering::Less {
            Self {
                p0: CoordKey2D::from_coord(&a),
                p1: CoordKey2D::from_coord(&b),
            }
        } else {
            Self {
                p0: CoordKey2D::from_coord(&b),
                p1: CoordKey2D::from_coord(&a),
            }
        }
    }
}

struct BoundaryChainMap {
    seg_string_index: usize,
    is_boundary: Vec<bool>,
}

impl BoundaryChainMap {
    fn new(seg_string_index: usize, num_coords: usize) -> Self {
        Self {
            seg_string_index,
            is_boundary: vec![false; num_coords.saturating_sub(1)],
        }
    }

    #[inline]
    fn set_boundary_segment(&mut self, index: usize) {
        self.is_boundary[index] = true;
    }

    fn find_chain_start(&self, mut index: usize) -> usize {
        while index < self.is_boundary.len() && !self.is_boundary[index] {
            index += 1;
        }
        index
    }

    fn find_chain_end(&self, mut index: usize) -> usize {
        index += 1;
        while index < self.is_boundary.len() && self.is_boundary[index] {
            index += 1;
        }
        index
    }

    fn create_chains(
        &self,
        seg_string: &NodedSegmentString,
        chains: &mut Vec<NodedSegmentString>,
        construct_z: bool,
        construct_m: bool,
    ) {
        let num_segs = seg_string.size().saturating_sub(1);
        if num_segs == 0 {
            return;
        }
        let mut end_index = 0usize;
        loop {
            let start_index = self.find_chain_start(end_index);
            if start_index >= num_segs {
                break;
            }
            end_index = self.find_chain_end(start_index);
            let ss =
                Self::create_chain(seg_string, start_index, end_index, construct_z, construct_m);
            chains.push(ss);
        }
    }

    fn create_chain(
        seg_string: &NodedSegmentString,
        start_index: usize,
        end_index: usize,
        construct_z: bool,
        construct_m: bool,
    ) -> NodedSegmentString {
        let npts = end_index - start_index + 1;
        let mut pts = CoordinateSequence::with_zm_capacity(npts, construct_z, construct_m);
        pts.append_range(seg_string.coordinates(), start_index, end_index);
        NodedSegmentString::from_sequence(pts, construct_z, construct_m, seg_string.data().clone())
    }
}

/// A noder that extracts maximal contiguous chains of boundary segments as
/// [`NodedSegmentString`]s from a polygonal coverage (`geos::noding::BoundaryChainNoder`).
///
/// Segments appearing in matched interior pairs cancel out; remaining segments form
/// chains that are further split at shared node vertices (chain endpoints and vertices
/// visited more than once as interior vertices).
#[derive(Debug, Default)]
pub struct BoundaryChainNoder {
    chain_list: Vec<NodedSegmentString>,
    construct_z: bool,
    construct_m: bool,
}

impl BoundaryChainNoder {
    /// Creates a new `BoundaryChainNoder`.
    #[inline]
    pub fn new() -> Self {
        Self::default()
    }

    fn add_segments(
        &mut self,
        seg_strings: &[NodedSegmentString],
        seg_set: &mut FxHashMap<BoundarySegmentKey, (usize, usize)>,
        boundary_chains: &mut Vec<BoundaryChainMap>,
    ) {
        for (ss_idx, ss) in seg_strings.iter().enumerate() {
            self.construct_z |= ss.coordinates().has_z();
            self.construct_m |= ss.coordinates().has_m();

            boundary_chains.push(BoundaryChainMap::new(ss_idx, ss.size()));
            let seq = ss.coordinates();
            for i in 0..ss.size().saturating_sub(1) {
                let key = BoundarySegmentKey::new(seq.get_xy(i), seq.get_xy(i + 1));
                if seg_set.remove(&key).is_none() {
                    seg_set.insert(key, (ss_idx, i));
                }
            }
        }
    }

    fn mark_boundary_segments(
        seg_set: &FxHashMap<BoundarySegmentKey, (usize, usize)>,
        boundary_chains: &mut [BoundaryChainMap],
    ) {
        for &(ss_idx, seg_idx) in seg_set.values() {
            boundary_chains[ss_idx].set_boundary_segment(seg_idx);
        }
    }

    fn extract_chains(
        &self,
        seg_strings: &[NodedSegmentString],
        boundary_chains: &[BoundaryChainMap],
    ) -> Vec<NodedSegmentString> {
        let mut chains = Vec::new();
        for chain_map in boundary_chains {
            chain_map.create_chains(
                &seg_strings[chain_map.seg_string_index],
                &mut chains,
                self.construct_z,
                self.construct_m,
            );
        }
        chains
    }

    fn find_node_pts(seg_strings: &[NodedSegmentString]) -> FxHashSet<CoordKey2D> {
        let mut interior_vertices = fx_hash_set();
        let mut nodes = fx_hash_set();
        for ss in seg_strings {
            let n = ss.size();
            if n == 0 {
                continue;
            }
            // Endpoints are nodes
            nodes.insert(CoordKey2D::from_coord(&ss.coordinate_xy(0)));
            nodes.insert(CoordKey2D::from_coord(&ss.coordinate_xy(n - 1)));

            // Duplicate interior vertices are also nodes
            for i in 1..n.saturating_sub(1) {
                let key = CoordKey2D::from_coord(&ss.coordinate_xy(i));
                if !interior_vertices.insert(key) {
                    nodes.insert(key);
                }
            }
        }
        nodes
    }

    fn node_chains(
        chains: Vec<NodedSegmentString>,
        node_pts: &FxHashSet<CoordKey2D>,
    ) -> Vec<NodedSegmentString> {
        let mut noded_chains = Vec::with_capacity(chains.len());
        for chain in chains {
            Self::node_chain(chain, node_pts, &mut noded_chains);
        }
        noded_chains
    }

    fn node_chain(
        chain: NodedSegmentString,
        node_pts: &FxHashSet<CoordKey2D>,
        noded_chains: &mut Vec<NodedSegmentString>,
    ) {
        let n = chain.size();
        if n < 2 {
            return;
        }
        let mut start = 0usize;
        while start < n - 1 {
            let end = Self::find_node_index(&chain, start, node_pts);
            if start == 0 && end == n - 1 {
                noded_chains.push(chain);
                return;
            }
            noded_chains.push(Self::substring(&chain, start, end));
            start = end;
        }
    }

    fn find_node_index(
        chain: &NodedSegmentString,
        start: usize,
        node_pts: &FxHashSet<CoordKey2D>,
    ) -> usize {
        let n = chain.size();
        for i in (start + 1)..n {
            if node_pts.contains(&CoordKey2D::from_coord(&chain.coordinate_xy(i))) {
                return i;
            }
        }
        n - 1
    }

    fn substring(seg_string: &NodedSegmentString, start: usize, end: usize) -> NodedSegmentString {
        let seq = seg_string.coordinates();
        let mut pts =
            CoordinateSequence::with_zm_capacity(end - start + 1, seq.has_z(), seq.has_m());
        pts.append_range(seq, start, end);
        NodedSegmentString::from_sequence(
            pts,
            seg_string.construct_z(),
            seg_string.construct_m(),
            seg_string.data().clone(),
        )
    }
}

impl Noder for BoundaryChainNoder {
    fn compute_nodes(&mut self, seg_strings: Vec<NodedSegmentString>) -> GeosResult<()> {
        self.construct_z = false;
        self.construct_m = false;
        self.chain_list.clear();

        let mut boundary_seg_set = fx_hash_map();
        let mut boundary_chains = Vec::with_capacity(seg_strings.len());
        self.add_segments(&seg_strings, &mut boundary_seg_set, &mut boundary_chains);
        Self::mark_boundary_segments(&boundary_seg_set, &mut boundary_chains);
        let mut chains = self.extract_chains(&seg_strings, &boundary_chains);

        let node_pts = Self::find_node_pts(&chains);
        if !node_pts.is_empty() {
            chains = Self::node_chains(chains, &node_pts);
        }

        self.chain_list = chains;
        Ok(())
    }

    fn get_noded_substrings(&mut self) -> GeosResult<Vec<NodedSegmentString>> {
        Ok(std::mem::take(&mut self.chain_list))
    }
}

// ============================================================================
// SegmentExtractingNoder
// ============================================================================

/// A noder that extracts every individual 2-vertex line segment from the input
/// as its own [`NodedSegmentString`] (`geos::noding::SegmentExtractingNoder`).
///
/// Useful for fast overlay of inputs already known to be fully noded (such as
/// linear or polygonal coverages).
#[derive(Debug, Default)]
pub struct SegmentExtractingNoder {
    seg_list: Vec<NodedSegmentString>,
}

impl SegmentExtractingNoder {
    /// Creates a new `SegmentExtractingNoder`.
    #[inline]
    pub fn new() -> Self {
        Self::default()
    }

    /// Extracts segments from any borrowed slice of [`SegmentString`]s.
    pub fn compute_nodes_from_refs<S: SegmentString>(&mut self, seg_strings: &[S]) {
        self.seg_list.clear();
        for ss in seg_strings {
            let seq = ss.coordinates();
            let construct_z = seq.has_z();
            let construct_m = seq.has_m();
            Self::extract_from_seq(seq, construct_z, construct_m, ss.data(), &mut self.seg_list);
        }
    }

    fn extract_from_seq(
        seq: &CoordinateSequence,
        construct_z: bool,
        construct_m: bool,
        data: &crate::noding::segment_string::ContextData,
        output: &mut Vec<NodedSegmentString>,
    ) {
        for i in 0..seq.len().saturating_sub(1) {
            let mut cs = CoordinateSequence::with_zm_capacity(2, construct_z, construct_m);
            cs.append_range(seq, i, i + 1);
            output.push(NodedSegmentString::from_sequence(
                cs,
                construct_z,
                construct_m,
                data.clone(),
            ));
        }
    }
}

impl Noder for SegmentExtractingNoder {
    fn compute_nodes(&mut self, seg_strings: Vec<NodedSegmentString>) -> GeosResult<()> {
        self.seg_list.clear();
        for ss in &seg_strings {
            Self::extract_from_seq(
                ss.coordinates(),
                ss.construct_z(),
                ss.construct_m(),
                ss.data(),
                &mut self.seg_list,
            );
        }
        Ok(())
    }

    fn get_noded_substrings(&mut self) -> GeosResult<Vec<NodedSegmentString>> {
        Ok(std::mem::take(&mut self.seg_list))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::noding::segment_string::ContextData;

    fn seg_xy(coords: &[(f64, f64)], tag: usize) -> NodedSegmentString {
        let pts: Vec<CoordinateXY> = coords
            .iter()
            .map(|&(x, y)| CoordinateXY::new(x, y))
            .collect();
        NodedSegmentString::from_sequence(
            CoordinateSequence::from_xy(&pts),
            false,
            false,
            ContextData::index(tag),
        )
    }

    #[test]
    fn simple_noder_nodes_crossing_segments() {
        let segs = vec![
            seg_xy(&[(0.0, 0.0), (10.0, 10.0)], 1),
            seg_xy(&[(0.0, 10.0), (10.0, 0.0)], 2),
        ];
        let mut noder = SimpleNoder::new();
        noder.compute_nodes(segs).unwrap();
        let out = noder.get_noded_substrings().unwrap();
        assert_eq!(out.len(), 4);
        assert_eq!(out[0].coordinate_xy(1), CoordinateXY::new(5.0, 5.0));
    }

    #[test]
    fn iterated_noder_converges_and_validates() {
        let segs = vec![
            seg_xy(&[(0.0, 0.0), (10.0, 10.0)], 0),
            seg_xy(&[(0.0, 10.0), (10.0, 0.0)], 1),
            seg_xy(&[(5.0, -5.0), (5.0, 15.0)], 2),
        ];
        let mut noder = IteratedNoder::floating();
        noder.compute_nodes(segs).unwrap();
        let out = noder.get_noded_substrings().unwrap();
        assert_eq!(out.len(), 6);
        let mut validator = FastNodingValidator::new(&out);
        assert!(validator.is_valid());
    }

    #[test]
    fn scaled_noder_scales_and_rescales_with_offset() {
        let segs = vec![
            seg_xy(&[(100.0, 200.0), (101.0, 201.0)], 0),
            seg_xy(&[(100.0, 201.0), (101.0, 200.0)], 1),
        ];
        let inner = MCIndexNoder::new();
        let mut scaled = ScaledNoder::with_offset(inner, 100.0, 100.0, 200.0);
        assert!(!scaled.is_integer_precision());
        scaled.compute_nodes(segs).unwrap();
        let out = scaled.get_noded_substrings().unwrap();
        assert_eq!(out.len(), 4);
        assert_eq!(out[0].coordinate_xy(1), CoordinateXY::new(100.5, 200.5));
    }

    #[test]
    fn validating_noder_passes_valid_and_rejects_unnoded() {
        // Valid noding via MCIndexNoder
        let segs = vec![
            seg_xy(&[(0.0, 0.0), (10.0, 10.0)], 0),
            seg_xy(&[(0.0, 10.0), (10.0, 0.0)], 1),
        ];
        let mut valid_noder = ValidatingNoder::new(MCIndexNoder::new());
        valid_noder.compute_nodes(segs.clone()).unwrap();
        assert_eq!(valid_noder.get_noded_substrings().unwrap().len(), 4);

        // SegmentExtractingNoder on crossing segments leaves an un-noded crossing => ValidatingNoder rejects
        let mut failing_noder = ValidatingNoder::new(SegmentExtractingNoder::new());
        let err = failing_noder.compute_nodes(segs).unwrap_err();
        assert!(matches!(err, GeosError::Topology { .. }));
    }

    #[test]
    fn boundary_chain_noder_cancels_shared_interior_edge() {
        // Two adjacent unit squares sharing edge (1,0)-(1,1) in opposite directions
        let sq1 = seg_xy(
            &[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)],
            1,
        );
        let sq2 = seg_xy(
            &[(1.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0), (1.0, 0.0)],
            2,
        );

        let mut bcn = BoundaryChainNoder::new();
        bcn.compute_nodes(vec![sq1, sq2]).unwrap();
        let chains = bcn.get_noded_substrings().unwrap();

        // Shared edge (1,0)-(1,1) removed => total remaining perimeter = 6 segments (length 6)
        let total_len: f64 = chains.iter().map(PathString::length).sum();
        assert!((total_len - 6.0).abs() < 1e-12);

        // Resulting boundary chains are fully noded
        let mut validator = FastNodingValidator::new(&chains);
        assert!(validator.is_valid());
    }

    #[test]
    fn segment_extracting_noder_splits_every_segment() {
        let poly = seg_xy(&[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)], 9);
        let mut sen = SegmentExtractingNoder::new();
        sen.compute_nodes(vec![poly]).unwrap();
        let segs = sen.get_noded_substrings().unwrap();
        assert_eq!(segs.len(), 3);
        assert!(segs
            .iter()
            .all(|s| s.size() == 2 && s.data().as_index() == Some(9)));
    }

    #[test]
    fn boundary_chain_noder_2x2_grid_and_pinch_vertex_node_splitting() {
        // 2x2 grid of unit squares => outer perimeter = 8.0
        let mut rings = Vec::new();
        for gx in 0..2 {
            for gy in 0..2 {
                let x = gx as f64;
                let y = gy as f64;
                rings.push(seg_xy(
                    &[
                        (x, y),
                        (x + 1.0, y),
                        (x + 1.0, y + 1.0),
                        (x, y + 1.0),
                        (x, y),
                    ],
                    gx * 2 + gy,
                ));
            }
        }
        let mut bcn = BoundaryChainNoder::new();
        bcn.compute_nodes(rings).unwrap();
        let chains = bcn.get_noded_substrings().unwrap();
        let total_len: f64 = chains.iter().map(PathString::length).sum();
        assert!((total_len - 8.0).abs() < 1e-12);
        assert!(FastNodingValidator::new(&chains).is_valid());

        // Diagonal checkerboard squares touching only at interior vertex (1, 1)
        let sq_a = seg_xy(
            &[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)],
            10,
        );
        let sq_b = seg_xy(
            &[(1.0, 1.0), (2.0, 1.0), (2.0, 2.0), (1.0, 2.0), (1.0, 1.0)],
            11,
        );
        let mut bcn2 = BoundaryChainNoder::new();
        bcn2.compute_nodes(vec![sq_a, sq_b]).unwrap();
        let chains2 = bcn2.get_noded_substrings().unwrap();
        // sq_a gets split at pinch point (1, 1) so no endpoint meets an interior vertex!
        assert!(FastNodingValidator::new(&chains2).is_valid());
        assert!(chains2.len() >= 3);
    }

    #[test]
    fn scaled_noder_deduplicates_collapsed_vertices_and_preserves_z() {
        use crate::core::Coordinate;

        // Two vertices that round to the same integer after scaling by 10.0
        let seq = CoordinateSequence::from_xyz(&[
            Coordinate::new_xyz(0.0, 0.0, 1.0),
            Coordinate::new_xyz(0.01, 0.01, 2.0),
            Coordinate::new_xyz(1.0, 0.0, 3.0),
        ]);
        let nss = NodedSegmentString::from_sequence(seq, true, false, ContextData::index(4));
        let mut scaled = ScaledNoder::new(MCIndexNoder::new(), 10.0);
        scaled.compute_nodes(vec![nss]).unwrap();
        let out = scaled.get_noded_substrings().unwrap();
        assert_eq!(out.len(), 1);
        assert_eq!(out[0].size(), 2);
        assert!(out[0].coordinates().has_z());
        assert_eq!(out[0].coordinate_xyz(0).z, 1.0);
        assert_eq!(out[0].coordinate_xyz(1).z, 3.0);
    }

    #[test]
    fn linear_noder_rejects_curved_paths_and_iterated_noder_fixed_pm() {
        use crate::geom::CircularArc;
        use crate::noding::arc_string::NodableArcString;

        let seq = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(0.0, 1.0),
            CoordinateXY::new(-1.0, 0.0),
        ]));
        let arc_path = NodablePathItem::Arc(NodableArcString::new(
            vec![CircularArc::new(Arc::clone(&seq), 0)],
            Some(seq),
            false,
            false,
            ContextData::None,
        ));
        let mut mc = MCIndexNoder::new();
        let err = mc.compute_path_nodes(vec![arc_path]).unwrap_err();
        assert!(matches!(err, GeosError::UnsupportedOperation(_)));

        // IteratedNoder with fixed precision model
        let segs = vec![
            seg_xy(&[(0.0, 0.0), (10.0, 10.0)], 0),
            seg_xy(&[(0.0, 10.0), (10.0, 0.0)], 1),
        ];
        let mut iter_noder = IteratedNoder::with_precision_model(PrecisionModel::fixed(10.0));
        iter_noder.compute_nodes(segs).unwrap();
        let out = iter_noder.get_noded_substrings().unwrap();
        assert_eq!(out.len(), 4);
        assert!(FastNodingValidator::new(&out).is_valid());
    }
}
