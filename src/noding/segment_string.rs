//! Path and segment string abstractions matching GEOS 3.15.1:
//! - [`ContextData`] (safe replacement for `const void*` user context)
//! - [`PathString`] (`include/geos/noding/PathString.h`, `src/noding/PathString.cpp`)
//! - [`NodablePath`] (`include/geos/noding/NodablePath.h`)
//! - [`SegmentString`] (`include/geos/noding/SegmentString.h`, `src/noding/SegmentString.cpp`)
//! - [`BasicSegmentString`] (`include/geos/noding/BasicSegmentString.h`, `src/noding/BasicSegmentString.cpp`)
//! - [`NodableSegmentString`] (`include/geos/noding/NodableSegmentString.h`)
//! - [`NodedSegmentString`] (`include/geos/noding/NodedSegmentString.h`, `src/noding/NodedSegmentString.cpp`)
//! - [`SegmentStringUtil`] (`include/geos/noding/SegmentStringUtil.h`, `src/noding/SegmentStringUtil.cpp`)
//! - [`OrientedCoordinateArray`] (`include/geos/noding/OrientedCoordinateArray.h`, `src/noding/OrientedCoordinateArray.cpp`)

use std::any::Any;
use std::cmp::Ordering;
use std::fmt;
use std::hash::{Hash, Hasher};
use std::sync::Arc;

use crate::algorithm::LineIntersector;
use crate::core::{
    Coord, CoordKey2D, Coordinate, CoordinateLessThan, CoordinateSequence, CoordinateXY,
    CoordinateXYM, CoordinateXYZM, GeosError, GeosResult, Length,
};
use crate::geom::{GeometryRef, LinearComponentExtracter};

use crate::noding::octant::Octant;
use crate::noding::segment_node::{segment_octant_of_seq, SegmentNodeList};

// ============================================================================
// ContextData
// ============================================================================

/// Safe, `Send + Sync`, cheaply cloneable replacement for C++ GEOS `const void*` user context
/// attached to [`PathString`], [`SegmentString`], and [`crate::noding::ArcString`] instances.
#[derive(Clone, Default)]
pub enum ContextData {
    /// No attached context (`nullptr`).
    #[default]
    None,
    /// Lightweight integer tag / arena index (zero heap allocation).
    Index(usize),
    /// Arbitrary shared typed payload.
    Any(Arc<dyn Any + Send + Sync>),
}

impl ContextData {
    /// Creates an empty context (`ContextData::None`).
    #[inline]
    pub const fn none() -> Self {
        Self::None
    }

    /// Creates an index-tagged context (`ContextData::Index`).
    #[inline]
    pub const fn index(idx: usize) -> Self {
        Self::Index(idx)
    }

    /// Wraps an arbitrary `Send + Sync + 'static` value in a shared context payload.
    #[inline]
    pub fn new<T: Any + Send + Sync>(value: T) -> Self {
        Self::Any(Arc::new(value))
    }

    /// Wraps an existing `Arc<T>` in a context payload.
    #[inline]
    pub fn from_arc<T: Any + Send + Sync>(arc: Arc<T>) -> Self {
        Self::Any(arc)
    }

    /// Returns `true` if no context is attached.
    #[inline]
    pub const fn is_none(&self) -> bool {
        matches!(self, Self::None)
    }

    /// Returns the stored `usize` index if this is `ContextData::Index`.
    #[inline]
    pub const fn as_index(&self) -> Option<usize> {
        match self {
            Self::Index(idx) => Some(*idx),
            Self::None | Self::Any(_) => None,
        }
    }

    /// Downcasts a `ContextData::Any` payload to `&T`, returning `None` if absent or mismatched.
    #[inline]
    pub fn downcast_ref<T: Any + Send + Sync>(&self) -> Option<&T> {
        match self {
            Self::Any(arc) => arc.downcast_ref::<T>(),
            Self::None | Self::Index(_) => None,
        }
    }
}

impl From<usize> for ContextData {
    #[inline]
    fn from(idx: usize) -> Self {
        Self::Index(idx)
    }
}

impl From<Option<usize>> for ContextData {
    #[inline]
    fn from(idx: Option<usize>) -> Self {
        match idx {
            Some(i) => Self::Index(i),
            None => Self::None,
        }
    }
}

impl fmt::Debug for ContextData {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::None => f.write_str("ContextData::None"),
            Self::Index(idx) => write!(f, "ContextData::Index({idx})"),
            Self::Any(_) => f.write_str("ContextData::Any(..)"),
        }
    }
}

// ============================================================================
// PathString & NodablePath
// ============================================================================

/// A contiguous line or arc path used as input or output of a noding process
/// (`geos::noding::PathString`).
pub trait PathString {
    /// Returns the number of segments (for a [`SegmentString`]) or arcs (for an
    /// [`crate::noding::ArcString`]) in this path (`PathString::getSize`).
    fn get_size(&self) -> usize;

    /// Returns the total 2D length of this path (`PathString::getLength`).
    fn length(&self) -> f64;

    /// Returns the user-defined context data attached to this path (`PathString::getData`).
    fn data(&self) -> &ContextData;

    /// Sets the user-defined context data attached to this path (`PathString::setData`).
    fn set_data(&mut self, data: ContextData);

    /// Returns the [`CoordinateSequence`] associated with this path, if present
    /// (`PathString::getCoordinates`).
    fn path_coordinates(&self) -> Option<&Arc<CoordinateSequence>>;
}

/// A [`PathString`] to which intersection coordinates can be added (`geos::noding::NodablePath`).
pub trait NodablePath {
    /// Adds an intersection point `int_pt` along component `path_index`.
    fn add_intersection_xyzm(
        &mut self,
        int_pt: CoordinateXYZM,
        path_index: usize,
    ) -> GeosResult<()>;

    /// Adds a 2D intersection point along component `path_index`.
    #[inline]
    fn add_intersection_xy(&mut self, int_pt: CoordinateXY, path_index: usize) -> GeosResult<()> {
        self.add_intersection_xyzm(int_pt.to_xyzm(), path_index)
    }

    /// Adds a 3D XYZ intersection point along component `path_index`.
    #[inline]
    fn add_intersection_xyz(&mut self, int_pt: Coordinate, path_index: usize) -> GeosResult<()> {
        self.add_intersection_xyzm(int_pt.to_xyzm(), path_index)
    }

    /// Adds a 3D XYM intersection point along component `path_index`.
    #[inline]
    fn add_intersection_xym(&mut self, int_pt: CoordinateXYM, path_index: usize) -> GeosResult<()> {
        self.add_intersection_xyzm(int_pt.to_xyzm(), path_index)
    }

    /// Generic helper adding any [`Coord`] type as an intersection point.
    #[inline]
    fn add_intersection<C: Coord>(&mut self, int_pt: C, path_index: usize) -> GeosResult<()>
    where
        Self: Sized,
    {
        self.add_intersection_xyzm(int_pt.to_xyzm(), path_index)
    }
}

// ============================================================================
// SegmentString
// ============================================================================

/// Interface for classes representing a contiguous sequence of line segments
/// (`geos::noding::SegmentString`).
///
/// Mirrors GEOS 3.15.1 conventions:
/// - [`Self::size`] returns the number of vertices (`coordinates().len()`).
/// - [`PathString::get_size`] / [`Self::num_segments`] returns the number of segments
///   (`coordinates().len().saturating_sub(1)`).
pub trait SegmentString: PathString {
    /// Returns the shared [`CoordinateSequence`] backing this segment string.
    fn coordinates(&self) -> &Arc<CoordinateSequence>;

    /// Replaces the backing [`CoordinateSequence`].
    fn set_coordinates(&mut self, new_seq: Arc<CoordinateSequence>);

    /// Returns the number of vertices in this segment string (`SegmentString::size`).
    #[inline]
    fn size(&self) -> usize {
        self.coordinates().len()
    }

    /// Returns the number of line segments (`size().saturating_sub(1)`).
    #[inline]
    fn num_segments(&self) -> usize {
        self.coordinates().len().saturating_sub(1)
    }

    /// Returns `true` if the backing coordinate sequence has no vertices.
    #[inline]
    fn is_empty(&self) -> bool {
        self.coordinates().is_empty()
    }

    /// Returns the `i`-th vertex as a 2D [`CoordinateXY`].
    #[inline]
    fn coordinate_xy(&self, i: usize) -> CoordinateXY {
        self.coordinates().get_xy(i)
    }

    /// Returns the `i`-th vertex as a 3D [`Coordinate`].
    #[inline]
    fn coordinate_xyz(&self, i: usize) -> Coordinate {
        self.coordinates().get_xyz(i)
    }

    /// Returns the `i`-th vertex as a 4D [`CoordinateXYZM`].
    #[inline]
    fn coordinate_xyzm(&self, i: usize) -> CoordinateXYZM {
        self.coordinates().get_xyzm(i)
    }

    /// Returns the `i`-th vertex converted to concrete coordinate type `C`
    /// (`SegmentString::getCoordinate<CoordType>`).
    #[inline]
    fn get_coordinate<C: Coord>(&self, i: usize) -> C
    where
        Self: Sized,
    {
        self.coordinates().get::<C>(i)
    }

    /// Gets the octant (`0..=7`) of the segment starting at vertex `index`, or `-1` if
    /// `index >= size().saturating_sub(1)` (`SegmentString::getSegmentOctant`).
    ///
    /// Zero-length segments safely return `0` (via [`Octant::safe_octant`]).
    #[inline]
    fn segment_octant(&self, index: usize) -> i32 {
        segment_octant_of_seq(self.coordinates(), index)
    }

    /// Gets the next vertex in a closed ring from vertex `index` (`SegmentString::nextInRing`).
    #[inline]
    fn next_in_ring(&self, index: usize) -> CoordinateXY {
        let n = self.size();
        let mut next_index = index + 1;
        if next_index > n - 1 {
            next_index = 1;
        }
        self.coordinate_xy(next_index)
    }

    /// Gets the previous vertex in a closed ring from vertex `index` (`SegmentString::prevInRing`).
    #[inline]
    fn prev_in_ring(&self, index: usize) -> CoordinateXY {
        let prev_index = if index == 0 {
            self.size() - 2
        } else {
            index - 1
        };
        self.coordinate_xy(prev_index)
    }

    /// Returns `true` if this segment string is non-empty and its first and last vertices
    /// have identical 2D coordinates (`SegmentString::isClosed`).
    #[inline]
    fn is_closed(&self) -> bool {
        let seq = self.coordinates();
        !seq.is_empty() && seq.front_xy() == seq.back_xy()
    }
}

// ============================================================================
// BasicSegmentString
// ============================================================================

/// A lightweight concrete [`SegmentString`] representing a list of contiguous line segments
/// without noding node-list storage (`geos::noding::BasicSegmentString`).
#[derive(Debug, Clone)]
pub struct BasicSegmentString {
    seq: Arc<CoordinateSequence>,
    context: ContextData,
}

impl BasicSegmentString {
    /// Constructs a `BasicSegmentString` sharing `pts` and carrying `context`.
    #[inline]
    pub fn new(pts: Arc<CoordinateSequence>, context: ContextData) -> Self {
        Self { seq: pts, context }
    }

    /// Constructs a `BasicSegmentString` from an owned [`CoordinateSequence`].
    #[inline]
    pub fn from_sequence(pts: CoordinateSequence, context: ContextData) -> Self {
        Self::new(Arc::new(pts), context)
    }

    /// Computes the segment octant strictly (matching `BasicSegmentString::getSegmentOctant`),
    /// returning `Ok(-1)` if `index >= size().saturating_sub(1)` and
    /// `Err(GeosError::IllegalArgument)` if the segment is zero-length.
    pub fn try_segment_octant(&self, index: usize) -> GeosResult<i32> {
        if index >= self.size().saturating_sub(1) {
            return Ok(-1);
        }
        Octant::octant_coords(&self.coordinate_xy(index), &self.coordinate_xy(index + 1))
    }
}

impl PathString for BasicSegmentString {
    #[inline]
    fn get_size(&self) -> usize {
        self.seq.len().saturating_sub(1)
    }

    #[inline]
    fn length(&self) -> f64 {
        Length::of_line(&self.seq)
    }

    #[inline]
    fn data(&self) -> &ContextData {
        &self.context
    }

    #[inline]
    fn set_data(&mut self, data: ContextData) {
        self.context = data;
    }

    #[inline]
    fn path_coordinates(&self) -> Option<&Arc<CoordinateSequence>> {
        Some(&self.seq)
    }
}

impl SegmentString for BasicSegmentString {
    #[inline]
    fn coordinates(&self) -> &Arc<CoordinateSequence> {
        &self.seq
    }

    #[inline]
    fn set_coordinates(&mut self, new_seq: Arc<CoordinateSequence>) {
        self.seq = new_seq;
    }
}

impl fmt::Display for BasicSegmentString {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "BasicSegmentString: ")?;
        writeln!(f, " LINESTRING{};", self.seq)
    }
}

// ============================================================================
// NodableSegmentString
// ============================================================================

/// Interface for [`SegmentString`] implementations that support adding intersection nodes
/// (`geos::noding::NodableSegmentString`).
pub trait NodableSegmentString: SegmentString + NodablePath {
    /// Adds nodes for all intersections currently recorded in `li` on `segment_index`.
    fn add_intersections(
        &mut self,
        li: &LineIntersector,
        segment_index: usize,
        geom_index: usize,
    ) -> GeosResult<()> {
        let _ = geom_index;
        for i in 0..li.get_intersection_num() {
            let int_pt = *li.get_intersection(i);
            self.add_intersection_xyzm(int_pt, segment_index)?;
        }
        Ok(())
    }

    /// Adds a single node from `li` at `int_index` on `segment_index`.
    fn add_intersection_from_intersector(
        &mut self,
        li: &LineIntersector,
        segment_index: usize,
        geom_index: usize,
        int_index: usize,
    ) -> GeosResult<()> {
        let _ = geom_index;
        let int_pt = *li.get_intersection(int_index);
        self.add_intersection_xyzm(int_pt, segment_index)
    }
}

// ============================================================================
// NodedSegmentString
// ============================================================================

/// Represents a list of contiguous line segments and supports noding them by recording
/// intersection [`crate::noding::SegmentNode`]s in a [`SegmentNodeList`]
/// (`geos::noding::NodedSegmentString`).
#[derive(Debug, Clone)]
pub struct NodedSegmentString {
    seq: Arc<CoordinateSequence>,
    context: ContextData,
    node_list: SegmentNodeList,
}

impl NodedSegmentString {
    /// Creates a new `NodedSegmentString` from a shared [`CoordinateSequence`].
    pub fn new(
        pts: Arc<CoordinateSequence>,
        construct_z: bool,
        construct_m: bool,
        context: ContextData,
    ) -> Self {
        let node_list =
            SegmentNodeList::new(Arc::clone(&pts), context.clone(), construct_z, construct_m);
        Self {
            seq: pts,
            context,
            node_list,
        }
    }

    /// Creates a new `NodedSegmentString` from an owned [`CoordinateSequence`].
    #[inline]
    pub fn from_sequence(
        pts: CoordinateSequence,
        construct_z: bool,
        construct_m: bool,
        context: ContextData,
    ) -> Self {
        Self::new(Arc::new(pts), construct_z, construct_m, context)
    }

    /// Creates a new `NodedSegmentString` copying the coordinates and context of `ss`.
    #[inline]
    pub fn from_segment_string(
        ss: &(impl SegmentString + ?Sized),
        construct_z: bool,
        construct_m: bool,
    ) -> Self {
        Self::new(
            Arc::clone(ss.coordinates()),
            construct_z,
            construct_m,
            ss.data().clone(),
        )
    }

    /// Returns a read-only reference to the [`SegmentNodeList`].
    #[inline]
    pub fn node_list(&self) -> &SegmentNodeList {
        &self.node_list
    }

    /// Returns a mutable reference to the [`SegmentNodeList`].
    #[inline]
    pub fn node_list_mut(&mut self) -> &mut SegmentNodeList {
        &mut self.node_list
    }

    /// Returns `true` if any intersection nodes have been added (`NodedSegmentString::hasNodes`).
    #[inline]
    pub fn has_nodes(&self) -> bool {
        !self.node_list.is_empty()
    }

    /// Returns whether newly split segment strings construct Z ordinates.
    #[inline]
    pub const fn construct_z(&self) -> bool {
        self.node_list.construct_z()
    }

    /// Returns whether newly split segment strings construct M ordinates.
    #[inline]
    pub const fn construct_m(&self) -> bool {
        self.node_list.construct_m()
    }

    /// Returns the fully noded coordinate sequence for this segment string, collapsing
    /// consecutive duplicates (`NodedSegmentString::getNodedCoordinates`).
    #[inline]
    pub fn noded_coordinates(&mut self) -> CoordinateSequence {
        self.node_list.get_split_coordinates()
    }

    /// Splits every [`NodedSegmentString`] in `seg_strings` at its accumulated nodes and
    /// appends the resulting substrings to `result_edge_list`.
    pub fn append_noded_substrings(
        seg_strings: &mut [NodedSegmentString],
        result_edge_list: &mut Vec<NodedSegmentString>,
    ) {
        for nss in seg_strings {
            nss.node_list.add_split_edges(result_edge_list);
        }
    }

    /// Splits every [`NodedSegmentString`] in `seg_strings` at its accumulated nodes and
    /// returns the resulting vector of split substrings.
    pub fn get_noded_substrings(seg_strings: &mut [NodedSegmentString]) -> Vec<NodedSegmentString> {
        let mut result = Vec::new();
        Self::append_noded_substrings(seg_strings, &mut result);
        result
    }
}

impl PathString for NodedSegmentString {
    #[inline]
    fn get_size(&self) -> usize {
        self.seq.len().saturating_sub(1)
    }

    #[inline]
    fn length(&self) -> f64 {
        Length::of_line(&self.seq)
    }

    #[inline]
    fn data(&self) -> &ContextData {
        &self.context
    }

    #[inline]
    fn set_data(&mut self, data: ContextData) {
        self.node_list.set_edge_context(data.clone());
        self.context = data;
    }

    #[inline]
    fn path_coordinates(&self) -> Option<&Arc<CoordinateSequence>> {
        Some(&self.seq)
    }
}

impl SegmentString for NodedSegmentString {
    #[inline]
    fn coordinates(&self) -> &Arc<CoordinateSequence> {
        &self.seq
    }

    #[inline]
    fn set_coordinates(&mut self, new_seq: Arc<CoordinateSequence>) {
        self.node_list.set_edge_coords(Arc::clone(&new_seq));
        self.seq = new_seq;
    }
}

impl NodablePath for NodedSegmentString {
    /// Adds a [`crate::noding::SegmentNode`] for `int_pt` on `segment_index`.
    ///
    /// An intersection falling exactly on the next vertex (`segment_index + 1`) is
    /// normalized to use `segment_index + 1` (2D equality only, Z/M ignored), matching
    /// `NodedSegmentString::addIntersection`.
    fn add_intersection_xyzm(
        &mut self,
        int_pt: CoordinateXYZM,
        segment_index: usize,
    ) -> GeosResult<()> {
        let n = self.size();
        if n < 2 || segment_index > n - 2 {
            return Err(GeosError::illegal_argument(
                "SegmentString::addIntersection: SegmentIndex out of range",
            ));
        }

        let mut normalized_segment_index = segment_index;
        let next_seg_index = normalized_segment_index + 1;
        if next_seg_index < n {
            let next_pt = self.coordinate_xy(next_seg_index);
            if int_pt.equals_2d(&next_pt) {
                normalized_segment_index = next_seg_index;
            }
        }

        self.node_list.add(int_pt, normalized_segment_index);
        Ok(())
    }
}

impl NodableSegmentString for NodedSegmentString {}

impl fmt::Display for NodedSegmentString {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "NodedSegmentString: ")?;
        writeln!(f, " LINESTRING{};", self.seq)?;
        writeln!(f, " Nodes: {}", self.node_list.raw_len())
    }
}

// ============================================================================
// SegmentStringUtil
// ============================================================================

/// Utility methods for extracting and processing [`SegmentString`]s
/// (`geos::noding::SegmentStringUtil`).
pub struct SegmentStringUtil;

impl SegmentStringUtil {
    /// Extracts all linear components from `geom` as [`BasicSegmentString`]s with
    /// empty context (`SegmentStringUtil::extractSegmentStrings`).
    pub fn extract_segment_strings(geom: GeometryRef<'_>) -> Vec<BasicSegmentString> {
        Self::extract_segment_strings_with_context(geom, &ContextData::None)
    }

    /// Extracts all linear components from `geom` as [`BasicSegmentString`]s, attaching
    /// a clone of `context` to each extracted segment string.
    pub fn extract_segment_strings_with_context(
        geom: GeometryRef<'_>,
        context: &ContextData,
    ) -> Vec<BasicSegmentString> {
        let lines = LinearComponentExtracter::extract(geom);
        lines
            .into_iter()
            .map(|line| {
                BasicSegmentString::new(Arc::clone(line.shared_coordinates()), context.clone())
            })
            .collect()
    }

    /// Extracts all linear components from `geom` as [`NodedSegmentString`]s.
    pub fn extract_noded_segment_strings(
        geom: GeometryRef<'_>,
        construct_z: bool,
        construct_m: bool,
        context: &ContextData,
    ) -> Vec<NodedSegmentString> {
        let lines = LinearComponentExtracter::extract(geom);
        lines
            .into_iter()
            .map(|line| {
                NodedSegmentString::new(
                    Arc::clone(line.shared_coordinates()),
                    construct_z,
                    construct_m,
                    context.clone(),
                )
            })
            .collect()
    }
}

// ============================================================================
// OrientedCoordinateArray
// ============================================================================

/// Allows comparing and hashing [`CoordinateSequence`]s in an orientation-independent way
/// (`geos::noding::OrientedCoordinateArray`).
///
/// Backed by `Arc<CoordinateSequence>` so instances can be stored safely in `BTreeMap`,
/// `BTreeSet`, `HashMap`, and `HashSet` without raw pointers or self-referential borrows.
#[derive(Debug, Clone)]
pub struct OrientedCoordinateArray {
    pts: Arc<CoordinateSequence>,
    orientation: bool,
}

impl OrientedCoordinateArray {
    /// Creates a new `OrientedCoordinateArray` wrapping a shared [`CoordinateSequence`].
    #[inline]
    pub fn new(pts: Arc<CoordinateSequence>) -> Self {
        let orientation = Self::compute_orientation(&pts);
        Self { pts, orientation }
    }

    /// Creates a new `OrientedCoordinateArray` from an owned [`CoordinateSequence`].
    #[inline]
    pub fn from_sequence(pts: CoordinateSequence) -> Self {
        Self::new(Arc::new(pts))
    }

    /// Returns the backing [`CoordinateSequence`].
    #[inline]
    pub fn coordinates(&self) -> &Arc<CoordinateSequence> {
        &self.pts
    }

    /// Returns `true` if the canonical orientation is forwards, `false` if reversed.
    #[inline]
    pub const fn orientation(&self) -> bool {
        self.orientation
    }

    /// Computes the canonical orientation for a coordinate sequence
    /// (`OrientedCoordinateArray::orientation`).
    ///
    /// Returns `true` if the points are oriented in the canonical forward direction
    /// (`increasing_direction() == 1`), `false` if reversed.
    #[inline]
    pub fn compute_orientation(pts: &CoordinateSequence) -> bool {
        pts.increasing_direction() == 1
    }

    /// Compares two `OrientedCoordinateArray`s returning `-1`, `0`, or `1`
    /// (`OrientedCoordinateArray::compareTo`).
    #[inline]
    pub fn compare_to(&self, other: &Self) -> i32 {
        match Self::compare_oriented(&self.pts, self.orientation, &other.pts, other.orientation) {
            Ordering::Less => -1,
            Ordering::Equal => 0,
            Ordering::Greater => 1,
        }
    }

    /// Compares two borrowed [`CoordinateSequence`]s in canonical orientation without
    /// allocating an `Arc`.
    #[inline]
    pub fn compare_sequences(pts1: &CoordinateSequence, pts2: &CoordinateSequence) -> Ordering {
        Self::compare_oriented(
            pts1,
            Self::compute_orientation(pts1),
            pts2,
            Self::compute_orientation(pts2),
        )
    }

    fn compare_oriented(
        pts1: &CoordinateSequence,
        orientation1: bool,
        pts2: &CoordinateSequence,
        orientation2: bool,
    ) -> Ordering {
        let len1 = pts1.len();
        let len2 = pts2.len();
        if len1 == 0 || len2 == 0 {
            return len1.cmp(&len2);
        }

        let dir1: isize = if orientation1 { 1 } else { -1 };
        let dir2: isize = if orientation2 { 1 } else { -1 };
        let limit1: isize = if orientation1 { len1 as isize } else { -1 };
        let limit2: isize = if orientation2 { len2 as isize } else { -1 };

        let mut i1: isize = if orientation1 { 0 } else { (len1 - 1) as isize };
        let mut i2: isize = if orientation2 { 0 } else { (len2 - 1) as isize };

        loop {
            let c1 = pts1.get_xy(i1 as usize);
            let c2 = pts2.get_xy(i2 as usize);
            let comp_pt = CoordinateLessThan::total_cmp(&c1, &c2);
            if comp_pt != Ordering::Equal {
                return comp_pt;
            }
            i1 += dir1;
            i2 += dir2;
            let done1 = i1 == limit1;
            let done2 = i2 == limit2;
            if done1 && !done2 {
                return Ordering::Less;
            }
            if !done1 && done2 {
                return Ordering::Greater;
            }
            if done1 && done2 {
                return Ordering::Equal;
            }
        }
    }
}

impl PartialEq for OrientedCoordinateArray {
    fn eq(&self, other: &Self) -> bool {
        let sz1 = self.pts.len();
        let sz2 = other.pts.len();
        if sz1 != sz2 {
            return false;
        }
        if self.orientation == other.orientation {
            for i in 0..sz1 {
                if CoordKey2D::from_coord(&self.pts.get_xy(i))
                    != CoordKey2D::from_coord(&other.pts.get_xy(i))
                {
                    return false;
                }
            }
        } else {
            for i in 0..sz1 {
                if CoordKey2D::from_coord(&self.pts.get_xy(i))
                    != CoordKey2D::from_coord(&other.pts.get_xy(sz2 - i - 1))
                {
                    return false;
                }
            }
        }
        true
    }
}

impl Eq for OrientedCoordinateArray {}

impl PartialOrd for OrientedCoordinateArray {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for OrientedCoordinateArray {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        Self::compare_oriented(&self.pts, self.orientation, &other.pts, other.orientation)
    }
}

impl Hash for OrientedCoordinateArray {
    fn hash<H: Hasher>(&self, state: &mut H) {
        let sz = self.pts.len();
        sz.hash(state);
        if self.orientation {
            for i in 0..sz {
                CoordKey2D::from_coord(&self.pts.get_xy(i)).hash(state);
            }
        } else {
            for i in (0..sz).rev() {
                CoordKey2D::from_coord(&self.pts.get_xy(i)).hash(state);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use std::collections::{BTreeSet, HashSet};

    use super::*;
    use crate::geom::{Geometry, GeometryFactory};

    #[test]
    fn basic_segment_string_properties_and_ring_navigation() {
        let seq = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(10.0, 10.0),
            CoordinateXY::new(0.0, 10.0),
            CoordinateXY::new(0.0, 0.0),
        ]));
        let mut ss = BasicSegmentString::new(seq, ContextData::new("shell".to_string()));

        assert_eq!(ss.size(), 5);
        assert_eq!(ss.get_size(), 4);
        assert_eq!(ss.num_segments(), 4);
        assert!((ss.length() - 40.0).abs() < 1e-12);
        assert!(ss.is_closed());
        assert_eq!(
            ss.data().downcast_ref::<String>().map(String::as_str),
            Some("shell")
        );

        // Octants for CCW square: E (0), N (1), W (3), S (6), out-of-range (-1)
        assert_eq!(ss.segment_octant(0), 0);
        assert_eq!(ss.segment_octant(1), 1);
        assert_eq!(ss.segment_octant(2), 3);
        assert_eq!(ss.segment_octant(3), 6);
        assert_eq!(ss.segment_octant(4), -1);
        assert_eq!(ss.try_segment_octant(0).unwrap(), 0);
        assert_eq!(ss.try_segment_octant(4).unwrap(), -1);

        // Ring navigation
        assert_eq!(ss.next_in_ring(0), CoordinateXY::new(10.0, 0.0));
        assert_eq!(ss.next_in_ring(3), CoordinateXY::new(0.0, 0.0));
        assert_eq!(ss.next_in_ring(4), CoordinateXY::new(10.0, 0.0));
        assert_eq!(ss.prev_in_ring(0), CoordinateXY::new(0.0, 10.0));
        assert_eq!(ss.prev_in_ring(1), CoordinateXY::new(0.0, 0.0));

        // Mutating data and verifying trait object usability
        ss.set_data(ContextData::index(7));
        let dyn_ss: &dyn SegmentString = &ss;
        assert_eq!(dyn_ss.data().as_index(), Some(7));
        assert_eq!(dyn_ss.get_size(), 4);
        assert!(ss.to_string().contains("BasicSegmentString:"));
    }

    #[test]
    fn noded_segment_string_intersector_and_normalization() {
        let s0 = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 10.0),
        ]);
        let s1 = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 10.0),
            CoordinateXY::new(10.0, 0.0),
        ]);

        let mut li = LineIntersector::new();
        li.compute_intersection_seq(&s0, 0, &s1, 0);
        assert!(li.has_intersection());

        let mut nss0 = NodedSegmentString::from_sequence(s0, false, false, ContextData::index(0));
        let mut nss1 = NodedSegmentString::from_sequence(s1, false, false, ContextData::index(1));
        nss0.add_intersections(&li, 0, 0).unwrap();
        nss1.add_intersections(&li, 0, 1).unwrap();
        assert!(nss0.has_nodes());
        assert!(nss1.has_nodes());

        // Out-of-range segment index returns Err rather than panicking
        assert!(nss0
            .add_intersection(CoordinateXY::new(5.0, 5.0), 1)
            .is_err());

        // Intersection on end vertex normalizes to segment_index + 1
        nss0.add_intersection(CoordinateXY::new(10.0, 10.0), 0)
            .unwrap();

        let mut list = vec![nss0, nss1];
        let substrings = NodedSegmentString::get_noded_substrings(&mut list);
        assert_eq!(substrings.len(), 4);
        assert_eq!(substrings[0].data().as_index(), Some(0));
        assert_eq!(substrings[1].data().as_index(), Some(0));
        assert_eq!(substrings[2].data().as_index(), Some(1));
        assert_eq!(substrings[3].data().as_index(), Some(1));
        assert_eq!(substrings[0].coordinate_xy(1), CoordinateXY::new(5.0, 5.0));
        assert_eq!(substrings[1].coordinate_xy(0), CoordinateXY::new(5.0, 5.0));
    }

    #[test]
    fn segment_string_util_extracts_polygon_and_lines() {
        let gf = GeometryFactory::new();
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(4.0, 2.0),
                CoordinateXY::new(4.0, 4.0),
                CoordinateXY::new(2.0, 4.0),
                CoordinateXY::new(2.0, 2.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();

        let segs = SegmentStringUtil::extract_segment_strings(poly.as_ref());
        assert_eq!(segs.len(), 2);
        assert_eq!(segs[0].size(), 5);
        assert_eq!(segs[1].size(), 5);

        let noded = SegmentStringUtil::extract_noded_segment_strings(
            poly.as_ref(),
            false,
            false,
            &ContextData::index(99),
        );
        assert_eq!(noded.len(), 2);
        assert_eq!(noded[0].data().as_index(), Some(99));
    }

    #[test]
    fn oriented_coordinate_array_equality_ordering_and_hashing() {
        let fwd = OrientedCoordinateArray::from_sequence(CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(5.0, 2.0),
            CoordinateXY::new(10.0, 0.0),
        ]));
        let rev = OrientedCoordinateArray::from_sequence(CoordinateSequence::from_xy(&[
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(5.0, 2.0),
            CoordinateXY::new(0.0, 0.0),
        ]));
        let other = OrientedCoordinateArray::from_sequence(CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(5.0, 3.0),
            CoordinateXY::new(10.0, 0.0),
        ]));

        assert_eq!(fwd, rev);
        assert_eq!(fwd.compare_to(&rev), 0);
        assert_eq!(fwd.cmp(&rev), Ordering::Equal);
        assert_ne!(fwd, other);

        let mut hset = HashSet::new();
        hset.insert(fwd.clone());
        assert!(hset.contains(&rev));
        assert!(!hset.contains(&other));

        let mut bset = BTreeSet::new();
        bset.insert(fwd.clone());
        assert!(bset.contains(&rev));
        bset.insert(other.clone());
        assert_eq!(bset.len(), 2);

        // Palindrome & empty edge cases
        let pal = OrientedCoordinateArray::from_sequence(CoordinateSequence::from_xy(&[
            CoordinateXY::new(1.0, 1.0),
            CoordinateXY::new(2.0, 2.0),
            CoordinateXY::new(1.0, 1.0),
        ]));
        assert!(pal.orientation());
        let empty = OrientedCoordinateArray::from_sequence(CoordinateSequence::xy(0));
        assert_eq!(empty.cmp(&empty), Ordering::Equal);
        assert_eq!(empty.cmp(&fwd), Ordering::Less);

        // -0.0 and +0.0 compare equal and hash identically
        let neg_zero = OrientedCoordinateArray::from_sequence(CoordinateSequence::from_xy(&[
            CoordinateXY::new(-0.0, 0.0),
            CoordinateXY::new(1.0, -0.0),
        ]));
        let pos_zero = OrientedCoordinateArray::from_sequence(CoordinateSequence::from_xy(&[
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(0.0, -0.0),
        ]));
        assert_eq!(neg_zero, pos_zero);
        assert_eq!(neg_zero.cmp(&pos_zero), Ordering::Equal);
        let mut zset = HashSet::new();
        zset.insert(neg_zero);
        assert!(zset.contains(&pos_zero));

        // Borrowed sequence comparison without Arc allocation
        assert_eq!(
            OrientedCoordinateArray::compare_sequences(fwd.coordinates(), rev.coordinates()),
            Ordering::Equal
        );
    }

    #[test]
    fn noded_segment_string_from_basic_and_mutations() {
        let basic = BasicSegmentString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]),
            ContextData::index(3),
        );
        let mut nss = NodedSegmentString::from_segment_string(&basic, false, false);
        assert_eq!(nss.data().as_index(), Some(3));
        assert_eq!(nss.node_list().edge_context().as_index(), Some(3));

        nss.set_data(ContextData::index(8));
        assert_eq!(nss.node_list().edge_context().as_index(), Some(8));

        let new_seq = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(20.0, 0.0),
        ]));
        nss.set_coordinates(new_seq);
        assert_eq!(nss.node_list().edge_coordinates().get_x(1), 20.0);

        let split = NodedSegmentString::get_noded_substrings(&mut [nss]);
        assert_eq!(split.len(), 1);
        assert_eq!(split[0].data().as_index(), Some(8));
        assert_eq!(split[0].coordinate_xy(1), CoordinateXY::new(20.0, 0.0));
    }
}
