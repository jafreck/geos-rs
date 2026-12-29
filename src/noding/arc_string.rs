//! Contiguous circular arc strings and noding support matching GEOS 3.15.1:
//! - [`ArcString`] (`include/geos/noding/ArcString.h`, `src/noding/ArcString.cpp`)
//! - [`NodableArcString`] (`include/geos/noding/NodableArcString.h`, `src/noding/NodableArcString.cpp`)
//! - [`DirectionIndependentArcString`] (`include/geos/noding/DirectionIndependentArcString.h`, `src/noding/DirectionIndependentArcString.cpp`)

use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::hash::{Hash, Hasher};
use std::sync::Arc;

use crate::core::{
    Angle, CircularArcs, CoordKey2D, CoordinateLessThan, CoordinateSequence, CoordinateXY,
    CoordinateXYZM, GeosResult, Orientation, Quadrant,
};
use crate::geom::CircularArc;

use crate::noding::segment_string::{ContextData, NodablePath, PathString};

// ============================================================================
// ArcString
// ============================================================================

/// Represents a sequence of contiguous [`CircularArc`]s, analogous to [`crate::noding::SegmentString`]
/// for contiguous line segments (`geos::noding::ArcString`).
#[derive(Debug, Clone)]
pub struct ArcString {
    arcs: Vec<CircularArc>,
    seq: Option<Arc<CoordinateSequence>>,
    context: ContextData,
}

impl ArcString {
    /// Creates a new `ArcString` from a vector of circular arcs with no backing sequence
    /// reference or context.
    #[inline]
    pub fn new(arcs: Vec<CircularArc>) -> Self {
        Self {
            arcs,
            seq: None,
            context: ContextData::None,
        }
    }

    /// Creates a new `ArcString` with an associated [`CoordinateSequence`] and [`ContextData`].
    #[inline]
    pub fn with_coords_and_context(
        arcs: Vec<CircularArc>,
        seq: Option<Arc<CoordinateSequence>>,
        context: ContextData,
    ) -> Self {
        Self { arcs, seq, context }
    }

    /// Returns the number of arcs in this `ArcString`.
    #[inline]
    pub fn len(&self) -> usize {
        self.arcs.len()
    }

    /// Returns `true` if this `ArcString` contains no arcs.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.arcs.is_empty()
    }

    /// Returns the slice of [`CircularArc`]s in this `ArcString`.
    #[inline]
    pub fn arcs(&self) -> &[CircularArc] {
        &self.arcs
    }

    /// Returns a reference to the `i`-th [`CircularArc`].
    #[inline]
    pub fn get_arc(&self, i: usize) -> &CircularArc {
        &self.arcs[i]
    }

    /// Returns an iterator over the [`CircularArc`]s in this `ArcString`.
    #[inline]
    pub fn iter(&self) -> std::slice::Iter<'_, CircularArc> {
        self.arcs.iter()
    }

    /// Returns the backing [`CoordinateSequence`], if any.
    #[inline]
    pub fn coordinates(&self) -> Option<&Arc<CoordinateSequence>> {
        self.seq.as_ref()
    }
}

impl PathString for ArcString {
    #[inline]
    fn get_size(&self) -> usize {
        self.arcs.len()
    }

    fn length(&self) -> f64 {
        let mut tot = 0.0;
        for arc in &self.arcs {
            tot += arc.length();
        }
        tot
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
        self.seq.as_ref()
    }
}

impl AsRef<ArcString> for ArcString {
    #[inline]
    fn as_ref(&self) -> &ArcString {
        self
    }
}

impl<'a> IntoIterator for &'a ArcString {
    type Item = &'a CircularArc;
    type IntoIter = std::slice::Iter<'a, CircularArc>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.arcs.iter()
    }
}

// ============================================================================
// NodableArcString
// ============================================================================

/// An [`ArcString`] that supports accumulating intersection points and splitting arcs
/// into noded sub-strings (`geos::noding::NodableArcString`).
#[derive(Debug, Clone)]
pub struct NodableArcString {
    arc_string: ArcString,
    adds: BTreeMap<usize, Vec<CoordinateXYZM>>,
    construct_z: bool,
    construct_m: bool,
}

impl NodableArcString {
    /// Creates a new `NodableArcString`.
    pub fn new(
        arcs: Vec<CircularArc>,
        coords: Option<Arc<CoordinateSequence>>,
        construct_z: bool,
        construct_m: bool,
        context: ContextData,
    ) -> Self {
        Self {
            arc_string: ArcString::with_coords_and_context(arcs, coords, context),
            adds: BTreeMap::new(),
            construct_z,
            construct_m,
        }
    }

    /// Returns a reference to the underlying [`ArcString`].
    #[inline]
    pub fn as_arc_string(&self) -> &ArcString {
        &self.arc_string
    }

    /// Returns a mutable reference to the underlying [`ArcString`].
    #[inline]
    pub fn as_arc_string_mut(&mut self) -> &mut ArcString {
        &mut self.arc_string
    }

    /// Consumes this `NodableArcString` and returns its underlying [`ArcString`].
    #[inline]
    pub fn into_arc_string(self) -> ArcString {
        self.arc_string
    }

    /// Returns the number of arcs in this string.
    #[inline]
    pub fn len(&self) -> usize {
        self.arc_string.len()
    }

    /// Returns `true` if this string contains no arcs.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.arc_string.is_empty()
    }

    /// Returns a reference to the `i`-th [`CircularArc`].
    #[inline]
    pub fn get_arc(&self, i: usize) -> &CircularArc {
        self.arc_string.get_arc(i)
    }

    /// Returns the slice of [`CircularArc`]s.
    #[inline]
    pub fn arcs(&self) -> &[CircularArc] {
        self.arc_string.arcs()
    }

    /// Returns whether split arcs construct Z ordinates.
    #[inline]
    pub const fn construct_z(&self) -> bool {
        self.construct_z
    }

    /// Returns whether split arcs construct M ordinates.
    #[inline]
    pub const fn construct_m(&self) -> bool {
        self.construct_m
    }

    /// Returns `true` if any intersection points have been added.
    #[inline]
    pub fn has_intersections(&self) -> bool {
        !self.adds.is_empty()
    }

    /// Splits this arc string at all accumulated intersection points and appends the
    /// resulting [`NodableArcString`]s to `split_arcs` (`NodableArcString::getNoded`).
    pub fn get_noded(&self, split_arcs: &mut Vec<NodableArcString>) {
        let mut builder = ArcBuilder::new(
            split_arcs,
            self.arc_string.data().clone(),
            self.construct_z,
            self.construct_m,
        );

        let arcs = self.arc_string.arcs();
        for (arc_index, to_split) in arcs.iter().enumerate() {
            let center = to_split.center();
            let radius = to_split.radius();
            let orientation = to_split.orientation();

            let split = match self.adds.get(&arc_index) {
                Some(pts) => prepare_arc_points(to_split, pts.clone()),
                None => SplitPoints::default(),
            };

            let preserve_control_point = true;

            if split.split_start {
                builder.finish();
            }

            if preserve_control_point && split.points.len() <= 2 {
                // No interior nodes added; copy the original arc coordinates directly.
                let src_seq = to_split.coordinate_sequence();
                let src_pos = to_split.coordinate_position();

                builder.add_arc_from_seq(src_seq, src_pos, center, radius, orientation);

                if split.split_end {
                    builder.finish();
                }

                continue;
            }

            let is_ccw = orientation == Orientation::COUNTERCLOCKWISE;

            for i in 1..split.points.len() {
                let p0 = split.points[i - 1];
                let p2 = split.points[i];

                let mid_xy = CircularArcs::get_midpoint(&p0, &p2, &center, radius, is_ccw);
                let p1 = CoordinateXYZM::new(
                    mid_xy.x,
                    mid_xy.y,
                    (p0.z + p2.z) / 2.0,
                    (p0.m + p2.m) / 2.0,
                );

                builder.add_arc_points(p0, p1, p2, center, radius, orientation);

                // Finish the ArcString, start a new one.
                let is_split_point = (i < split.points.len() - 1) || split.split_end;
                if is_split_point {
                    builder.finish();
                }
            }
        }

        builder.finish();
    }

    /// Convenience returning a `Vec<NodableArcString>` of the noded substrings.
    pub fn noded(&self) -> Vec<NodableArcString> {
        let mut out = Vec::new();
        self.get_noded(&mut out);
        out
    }

    /// Convenience appending the noded substrings as plain [`ArcString`]s.
    pub fn get_noded_arc_strings(&self, split_arcs: &mut Vec<ArcString>) {
        let mut nodable = Vec::new();
        self.get_noded(&mut nodable);
        split_arcs.extend(nodable.into_iter().map(NodableArcString::into_arc_string));
    }
}

impl PathString for NodableArcString {
    #[inline]
    fn get_size(&self) -> usize {
        self.arc_string.get_size()
    }

    #[inline]
    fn length(&self) -> f64 {
        self.arc_string.length()
    }

    #[inline]
    fn data(&self) -> &ContextData {
        self.arc_string.data()
    }

    #[inline]
    fn set_data(&mut self, data: ContextData) {
        self.arc_string.set_data(data);
    }

    #[inline]
    fn path_coordinates(&self) -> Option<&Arc<CoordinateSequence>> {
        self.arc_string.path_coordinates()
    }
}

impl NodablePath for NodableArcString {
    #[inline]
    fn add_intersection_xyzm(
        &mut self,
        int_pt: CoordinateXYZM,
        path_index: usize,
    ) -> GeosResult<()> {
        self.adds.entry(path_index).or_default().push(int_pt);
        Ok(())
    }
}

impl AsRef<ArcString> for NodableArcString {
    #[inline]
    fn as_ref(&self) -> &ArcString {
        &self.arc_string
    }
}

// ============================================================================
// NodableArcString internal helpers
// ============================================================================

#[inline]
fn pseudo_angle_diff_ccw(pa_start: f64, pa: f64) -> f64 {
    let mut diff = pa - pa_start;
    if diff < 0.0 {
        diff += 4.0;
    }
    diff
}

#[derive(Default)]
struct SplitPoints {
    points: Vec<CoordinateXYZM>,
    split_start: bool,
    split_end: bool,
}

fn prepare_arc_points(arc: &CircularArc, mut split_points: Vec<CoordinateXYZM>) -> SplitPoints {
    let is_ccw = arc.orientation() == Orientation::COUNTERCLOCKWISE;
    let center = arc.center();

    let mut split_start = false;
    let mut split_end = false;

    // Reverse CW arcs during point filtering so skip decisions are direction-independent,
    // then reverse back at the end.
    let start_xy = if is_ccw { arc.p0() } else { arc.p2() };
    let pa_start = Quadrant::pseudo_angle(&center, &start_xy);

    let seq = arc.coordinate_sequence();
    let pos = arc.coordinate_position();

    let mut retained = Vec::new();
    // Add starting point of input arc
    retained.push(seq.get_xyzm(pos + if is_ccw { 0 } else { 2 }));

    split_points.sort_by(|p0, p1| {
        let pa0 = Quadrant::pseudo_angle(&center, p0);
        let pa1 = Quadrant::pseudo_angle(&center, p1);

        let diff0 = pseudo_angle_diff_ccw(pa_start, pa0);
        let diff1 = pseudo_angle_diff_ccw(pa_start, pa1);

        if diff0 == diff1 {
            CoordinateLessThan::total_cmp(p0, p1)
        } else {
            diff0.total_cmp(&diff1)
        }
    });

    // Add ending point of input arc
    let p2_end = seq.get_xyzm(pos + if is_ccw { 2 } else { 0 });
    if let Some(last) = split_points.last() {
        if last.equals_2d(&p2_end) {
            split_end = true;
        }
    }
    split_points.push(p2_end);

    for p2 in &split_points {
        {
            let p0 = retained.last_mut().expect("retained starts non-empty");
            if p2.equals_2d(p0) {
                if p0.z.is_nan() && !p2.z.is_nan() {
                    p0.z = p2.z;
                }
                if p0.m.is_nan() && !p2.m.is_nan() {
                    p0.m = p2.m;
                }
                if retained.len() == 1 {
                    split_start = true;
                }
                continue;
            }
        }

        if !arc.contains_point_on_circle(p2) {
            continue;
        }

        let p0 = *retained.last().expect("retained starts non-empty");

        // Verify that the arc from p0 to p2 is long enough to contain a distinct,
        // non-collinear midpoint.
        let t0 = CircularArcs::get_angle(&p0, &center);
        let t2 = CircularArcs::get_angle(p2, &center);
        if t0 == t2 {
            if retained.len() == 1 {
                split_start = true;
            }
            continue;
        }

        let t1 = CircularArcs::get_midpoint_angle(t0, t2, true);

        // Reject split point where computed angle doesn't fall between endpoints
        if !Angle::is_within_ccw(t1, t0, t2) {
            if retained.len() == 1 {
                split_start = true;
            }
            continue;
        }

        let p1 = CircularArcs::create_point(&center, arc.radius(), t1);
        if p1.equals_2d(&p0) || p1.equals_2d(p2) {
            if retained.len() == 1 {
                split_start = true;
            }
            continue;
        }

        if Orientation::index(&p1, &p0, p2) == Orientation::COLLINEAR {
            if retained.len() == 1 {
                split_start = true;
            }
            continue;
        }

        retained.push(*p2);
    }

    // Make sure that endpoint of split arc is unchanged
    {
        let back = retained.last_mut().expect("retained is non-empty");
        if !back.equals_2d(&p2_end) {
            split_end = true;
            back.x = p2_end.x;
            back.y = p2_end.y;
        }
        if back.z.is_nan() && !p2_end.z.is_nan() {
            back.z = p2_end.z;
        }
        if back.m.is_nan() && !p2_end.m.is_nan() {
            back.m = p2_end.m;
        }
    }

    if !is_ccw {
        retained.reverse();
        std::mem::swap(&mut split_start, &mut split_end);
    }

    SplitPoints {
        points: retained,
        split_start,
        split_end,
    }
}

struct PendingArc {
    pos: usize,
    center: CoordinateXY,
    radius: f64,
    orientation: i32,
}

struct ArcBuilder<'a> {
    data: ContextData,
    split_arcs: &'a mut Vec<NodableArcString>,
    pending_arcs: Vec<PendingArc>,
    coords: Option<CoordinateSequence>,
    construct_z: bool,
    construct_m: bool,
}

impl<'a> ArcBuilder<'a> {
    fn new(
        split_arcs: &'a mut Vec<NodableArcString>,
        data: ContextData,
        construct_z: bool,
        construct_m: bool,
    ) -> Self {
        Self {
            data,
            split_arcs,
            pending_arcs: Vec::new(),
            coords: None,
            construct_z,
            construct_m,
        }
    }

    fn ensure_coords(&mut self) -> &mut CoordinateSequence {
        self.coords.get_or_insert_with(|| {
            CoordinateSequence::with_zm(0, self.construct_z, self.construct_m)
        })
    }

    fn add_arc_points(
        &mut self,
        p0: CoordinateXYZM,
        p1: CoordinateXYZM,
        p2: CoordinateXYZM,
        center: CoordinateXY,
        radius: f64,
        orientation: i32,
    ) {
        let coords = self.ensure_coords();
        coords.push_unique(p0, false);
        coords.push_unique(p1, false);
        coords.push_unique(p2, false);
        let len = coords.len();
        debug_assert!(len >= 3);
        self.pending_arcs.push(PendingArc {
            pos: len - 3,
            center,
            radius,
            orientation,
        });
    }

    fn add_arc_from_seq(
        &mut self,
        seq: &CoordinateSequence,
        pos: usize,
        center: CoordinateXY,
        radius: f64,
        orientation: i32,
    ) {
        let coords = self.ensure_coords();
        let start = pos + usize::from(!coords.is_empty());
        coords.append_range(seq, start, pos + 2);
        let len = coords.len();
        debug_assert!(len >= 3);
        self.pending_arcs.push(PendingArc {
            pos: len - 3,
            center,
            radius,
            orientation,
        });
    }

    fn finish(&mut self) {
        if self.pending_arcs.is_empty() {
            return;
        }
        let coords = Arc::new(self.coords.take().expect("coords present when arcs exist"));
        let arcs: Vec<CircularArc> = self
            .pending_arcs
            .drain(..)
            .map(|p| {
                CircularArc::with_params(
                    Arc::clone(&coords),
                    p.pos,
                    p.center,
                    p.radius,
                    p.orientation,
                )
            })
            .collect();

        self.split_arcs.push(NodableArcString::new(
            arcs,
            Some(coords),
            self.construct_z,
            self.construct_m,
            self.data.clone(),
        ));
    }
}

// ============================================================================
// DirectionIndependentArcString
// ============================================================================

/// A thin wrapper over an [`ArcString`] (owned, borrowed, or `Arc`-wrapped) providing
/// direction-independent equality and hashing (`geos::noding::DirectionIndependentArcString`).
///
/// Two `DirectionIndependentArcString`s are equal if they cover the same path regardless of
/// direction; intermediate control points need not be identical as long as each arc has the
/// same endpoints, compatible orientation, and center (for non-linear arcs).
///
/// Note: although [`CircularArc`] uses `OnceLock` internally to lazily memoize derived geometric
/// properties, its backing coordinates and therefore `Hash` and `Eq` results are completely
/// immutable. Callers storing `DirectionIndependentArcString` as a map/set key may allow
/// `clippy::mutable_key_type`.
#[derive(Debug, Clone)]
pub struct DirectionIndependentArcString<T: AsRef<ArcString> = ArcString>(T);

impl<T: AsRef<ArcString>> DirectionIndependentArcString<T> {
    /// Wraps `arc_string` in a `DirectionIndependentArcString`.
    #[inline]
    pub const fn new(arc_string: T) -> Self {
        Self(arc_string)
    }

    /// Returns a reference to the underlying [`ArcString`].
    #[inline]
    pub fn arc_string(&self) -> &ArcString {
        self.0.as_ref()
    }

    /// Consumes the wrapper and returns the inner value.
    #[inline]
    pub fn into_inner(self) -> T {
        self.0
    }
}

fn arc_strings_same(as1: &ArcString, as2: &ArcString, reverse: bool) -> bool {
    let n_arcs = as1.len();
    if as2.len() != n_arcs {
        return false;
    }

    for i in 0..n_arcs {
        let arc1 = as1.get_arc(i);
        let arc2 = as2.get_arc(if reverse { n_arcs - i - 1 } else { i });

        if reverse {
            if arc1.p0() != arc2.p2() || arc1.p2() != arc2.p0() {
                return false;
            }

            let arc1_linear = arc1.orientation() == Orientation::COLLINEAR;
            let arc2_linear = arc2.orientation() == Orientation::COLLINEAR;
            if arc1_linear != arc2_linear {
                return false;
            }
            if !arc1_linear && arc1.orientation() == arc2.orientation() {
                return false;
            }
        } else {
            if arc1.p0() != arc2.p0() || arc1.p2() != arc2.p2() {
                return false;
            }
            if arc1.orientation() != arc2.orientation() {
                return false;
            }
        }

        if !arc1.is_linear() && arc1.center() != arc2.center() {
            return false;
        }
    }

    true
}

impl<T: AsRef<ArcString>, U: AsRef<ArcString>> PartialEq<DirectionIndependentArcString<U>>
    for DirectionIndependentArcString<T>
{
    fn eq(&self, other: &DirectionIndependentArcString<U>) -> bool {
        let a = self.arc_string();
        let b = other.arc_string();
        arc_strings_same(a, b, false) || arc_strings_same(a, b, true)
    }
}

impl<T: AsRef<ArcString>> Eq for DirectionIndependentArcString<T> {}

impl<T: AsRef<ArcString>> Hash for DirectionIndependentArcString<T> {
    fn hash<H: Hasher>(&self, state: &mut H) {
        let as_ref = self.arc_string();
        if as_ref.is_empty() {
            0usize.hash(state);
            return;
        }
        let mut c1 = as_ref.get_arc(0).p0();
        let mut c2 = as_ref.get_arc(as_ref.len() - 1).p2();
        if CoordinateLessThan::total_cmp(&c2, &c1) == Ordering::Less {
            std::mem::swap(&mut c1, &mut c2);
        }
        CoordKey2D::from_coord(&c1).hash(state);
        CoordKey2D::from_coord(&c2).hash(state);
    }
}

#[cfg(test)]
mod tests {
    use std::collections::HashSet;

    use super::*;
    use crate::core::constants::MATH_PI;

    fn upper_unit_semicircle_ccw() -> (Arc<CoordinateSequence>, Vec<CircularArc>) {
        let seq = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(0.0, 1.0),
            CoordinateXY::new(-1.0, 0.0),
        ]));
        let arc = CircularArc::new(Arc::clone(&seq), 0);
        (seq, vec![arc])
    }

    #[test]
    fn arc_string_length_and_path_string_interface() {
        let (seq, arcs) = upper_unit_semicircle_ccw();
        let mut as_obj =
            ArcString::with_coords_and_context(arcs, Some(seq), ContextData::index(11));

        assert_eq!(as_obj.len(), 1);
        assert_eq!(as_obj.get_size(), 1);
        assert!((as_obj.length() - MATH_PI).abs() < 1e-12);
        assert_eq!(as_obj.data().as_index(), Some(11));
        assert!(as_obj.path_coordinates().is_some());

        as_obj.set_data(ContextData::index(22));
        let dyn_path: &dyn PathString = &as_obj;
        assert_eq!(dyn_path.data().as_index(), Some(22));
        assert_eq!(dyn_path.get_size(), 1);
    }

    #[test]
    fn nodable_arc_string_splits_ccw_and_cw_symmetrically() {
        // Upper unit semicircle CCW: (1,0) -> (0,1) -> (-1,0)
        // Split at top (0, 1) => two quarter-circle ArcStrings
        let (seq_ccw, arcs_ccw) = upper_unit_semicircle_ccw();
        let mut nas_ccw =
            NodableArcString::new(arcs_ccw, Some(seq_ccw), false, false, ContextData::index(5));
        nas_ccw
            .add_intersection(CoordinateXY::new(0.0, 1.0), 0)
            .unwrap();
        assert!(nas_ccw.has_intersections());

        let split_ccw = nas_ccw.noded();
        assert_eq!(split_ccw.len(), 2);
        assert_eq!(split_ccw[0].data().as_index(), Some(5));
        assert_eq!(split_ccw[1].data().as_index(), Some(5));
        assert!((split_ccw[0].length() - MATH_PI / 2.0).abs() < 1e-12);
        assert!((split_ccw[1].length() - MATH_PI / 2.0).abs() < 1e-12);
        assert_eq!(split_ccw[0].get_arc(0).p0(), CoordinateXY::new(1.0, 0.0));
        assert_eq!(split_ccw[0].get_arc(0).p2(), CoordinateXY::new(0.0, 1.0));
        assert_eq!(split_ccw[1].get_arc(0).p0(), CoordinateXY::new(0.0, 1.0));
        assert_eq!(split_ccw[1].get_arc(0).p2(), CoordinateXY::new(-1.0, 0.0));

        // Same semicircle in CW orientation: (-1,0) -> (0,1) -> (1,0)
        let seq_cw = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(-1.0, 0.0),
            CoordinateXY::new(0.0, 1.0),
            CoordinateXY::new(1.0, 0.0),
        ]));
        let mut nas_cw = NodableArcString::new(
            vec![CircularArc::new(Arc::clone(&seq_cw), 0)],
            Some(seq_cw),
            false,
            false,
            ContextData::index(6),
        );
        nas_cw
            .add_intersection(CoordinateXY::new(0.0, 1.0), 0)
            .unwrap();

        let split_cw = nas_cw.noded();
        assert_eq!(split_cw.len(), 2);
        assert_eq!(split_cw[0].get_arc(0).p0(), CoordinateXY::new(-1.0, 0.0));
        assert_eq!(split_cw[0].get_arc(0).p2(), CoordinateXY::new(0.0, 1.0));
        assert_eq!(split_cw[1].get_arc(0).p0(), CoordinateXY::new(0.0, 1.0));
        assert_eq!(split_cw[1].get_arc(0).p2(), CoordinateXY::new(1.0, 0.0));

        // Direction-independent equality matches CCW split pieces with reversed CW split pieces!
        assert_eq!(
            DirectionIndependentArcString::new(&split_ccw[0]),
            DirectionIndependentArcString::new(&split_cw[1])
        );
        assert_eq!(
            DirectionIndependentArcString::new(&split_ccw[1]),
            DirectionIndependentArcString::new(&split_cw[0])
        );
    }

    #[test]
    fn nodable_arc_string_endpoint_split_and_multi_arc_preservation() {
        // Two contiguous arcs: upper semicircle (1,0)->(0,1)->(-1,0) and lower (-1,0)->(0,-1)->(1,0)
        let seq = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(0.0, 1.0),
            CoordinateXY::new(-1.0, 0.0),
            CoordinateXY::new(0.0, -1.0),
            CoordinateXY::new(1.0, 0.0),
        ]));
        let arcs = vec![
            CircularArc::new(Arc::clone(&seq), 0),
            CircularArc::new(Arc::clone(&seq), 2),
        ];

        // No intersections => single 2-arc ArcString preserving both arcs
        let nas_unsplit = NodableArcString::new(
            arcs.clone(),
            Some(Arc::clone(&seq)),
            false,
            false,
            ContextData::none(),
        );
        let unsplit = nas_unsplit.noded();
        assert_eq!(unsplit.len(), 1);
        assert_eq!(unsplit[0].len(), 2);
        assert!((unsplit[0].length() - 2.0 * MATH_PI).abs() < 1e-12);

        // Node exactly at junction (-1, 0) on arc 0 => splits into two 1-arc ArcStrings
        let mut nas_split_end =
            NodableArcString::new(arcs, Some(seq), false, false, ContextData::none());
        nas_split_end
            .add_intersection(CoordinateXY::new(-1.0, 0.0), 0)
            .unwrap();
        let split_end = nas_split_end.noded();
        assert_eq!(split_end.len(), 2);
        assert_eq!(split_end[0].len(), 1);
        assert_eq!(split_end[1].len(), 1);
    }

    #[test]
    #[allow(clippy::mutable_key_type)]
    fn direction_independent_arc_string_hash_and_control_point_invariance() {
        // Same upper semicircle of radius 5 centered at (0,0), described by different exact
        // interior control points (0, 5) vs (3, 4) and opposite directions.
        let a1 = ArcString::new(vec![CircularArc::from_coords(
            CoordinateXY::new(5.0, 0.0),
            CoordinateXY::new(0.0, 5.0),
            CoordinateXY::new(-5.0, 0.0),
        )]);
        let a2 = ArcString::new(vec![CircularArc::from_coords(
            CoordinateXY::new(-5.0, 0.0),
            CoordinateXY::new(3.0, 4.0),
            CoordinateXY::new(5.0, 0.0),
        )]);
        // Lower semicircle has different orientation for same endpoints
        let lower = ArcString::new(vec![CircularArc::from_coords(
            CoordinateXY::new(5.0, 0.0),
            CoordinateXY::new(0.0, -5.0),
            CoordinateXY::new(-5.0, 0.0),
        )]);

        let d1 = DirectionIndependentArcString::new(a1);
        let d2 = DirectionIndependentArcString::new(a2);
        let d_lower = DirectionIndependentArcString::new(lower);

        assert_eq!(d1, d2);
        assert_ne!(d1, d_lower);

        let mut set = HashSet::new();
        set.insert(d1);
        assert!(set.contains(&d2));
        assert!(!set.contains(&d_lower));

        // Linear arcs reversed match each other
        let lin_fwd =
            DirectionIndependentArcString::new(ArcString::new(vec![CircularArc::from_coords(
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
            )]));
        let lin_rev =
            DirectionIndependentArcString::new(ArcString::new(vec![CircularArc::from_coords(
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(0.5, 0.0),
                CoordinateXY::new(0.0, 0.0),
            )]));
        assert_eq!(lin_fwd, lin_rev);
    }

    #[test]
    fn nodable_arc_string_multi_split_outside_points_zm_and_split_start() {
        // Upper unit semicircle CCW with Z and M, split at two unsorted interior points
        // plus one point on the lower half of the circle (outside the arc, must be skipped)
        let seq = Arc::new(CoordinateSequence::from_xyzm(&[
            CoordinateXYZM::new(1.0, 0.0, 0.0, 10.0),
            CoordinateXYZM::new(0.0, 1.0, 5.0, 20.0),
            CoordinateXYZM::new(-1.0, 0.0, 10.0, 30.0),
        ]));
        let mut nas = NodableArcString::new(
            vec![CircularArc::new(Arc::clone(&seq), 0)],
            Some(seq),
            true,
            true,
            ContextData::index(77),
        );

        let a = std::f64::consts::FRAC_1_SQRT_2;
        // Add in reverse angular order + duplicate + point outside arc (0, -1)
        nas.add_intersection(CoordinateXYZM::new(-a, a, 7.5, 25.0), 0)
            .unwrap();
        nas.add_intersection(CoordinateXYZM::new(a, a, 2.5, 15.0), 0)
            .unwrap();
        nas.add_intersection(CoordinateXYZM::new(a, a, 2.5, 15.0), 0)
            .unwrap();
        nas.add_intersection(CoordinateXYZM::new(0.0, -1.0, 99.0, 99.0), 0)
            .unwrap();

        let pieces = nas.noded();
        assert_eq!(pieces.len(), 3);
        let total_len: f64 = pieces.iter().map(|p| p.length()).sum();
        assert!((total_len - MATH_PI).abs() < 1e-12);

        // Piece 0: (1,0,z=0,m=10) -> (a,a,z=2.5,m=15) => midpoint z=1.25, m=12.5
        let c0 = pieces[0].path_coordinates().unwrap();
        assert!(c0.has_z());
        assert!(c0.has_m());
        assert!((c0.get_z(1) - 1.25).abs() < 1e-12);
        assert!((c0.get_m(1) - 12.5).abs() < 1e-12);

        // Multi-arc where split happens at start of arc 1 (split_start = true)
        let seq2 = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(0.0, 1.0),
            CoordinateXY::new(-1.0, 0.0),
            CoordinateXY::new(0.0, -1.0),
            CoordinateXY::new(1.0, 0.0),
        ]));
        let arcs2 = vec![
            CircularArc::new(Arc::clone(&seq2), 0),
            CircularArc::new(Arc::clone(&seq2), 2),
        ];
        let mut nas2 = NodableArcString::new(arcs2, Some(seq2), false, false, ContextData::none());
        nas2.add_intersection(CoordinateXY::new(-1.0, 0.0), 1)
            .unwrap();
        let mut as_out = Vec::new();
        nas2.get_noded_arc_strings(&mut as_out);
        assert_eq!(as_out.len(), 2);
        assert_eq!(as_out[0].len(), 1);
        assert_eq!(as_out[1].len(), 1);
    }

    #[test]
    #[allow(clippy::mutable_key_type)]
    fn direction_independent_multi_arc_and_empty_edge_cases() {
        let seq_fwd = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(0.0, 1.0),
            CoordinateXY::new(-1.0, 0.0),
            CoordinateXY::new(0.0, -1.0),
            CoordinateXY::new(1.0, 0.0),
        ]));
        let seq_rev = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(0.0, -1.0),
            CoordinateXY::new(-1.0, 0.0),
            CoordinateXY::new(0.0, 1.0),
            CoordinateXY::new(1.0, 0.0),
        ]));

        let fwd = DirectionIndependentArcString::new(ArcString::new(vec![
            CircularArc::new(Arc::clone(&seq_fwd), 0),
            CircularArc::new(Arc::clone(&seq_fwd), 2),
        ]));
        let rev = DirectionIndependentArcString::new(ArcString::new(vec![
            CircularArc::new(Arc::clone(&seq_rev), 0),
            CircularArc::new(Arc::clone(&seq_rev), 2),
        ]));
        assert_eq!(fwd, rev);

        let mut set = HashSet::new();
        set.insert(fwd);
        assert!(set.contains(&rev));

        // Empty ArcString does not panic on eq or hash
        let empty1 = DirectionIndependentArcString::new(ArcString::new(Vec::new()));
        let empty2 = DirectionIndependentArcString::new(ArcString::new(Vec::new()));
        assert_eq!(empty1, empty2);
        let mut empty_set = HashSet::new();
        empty_set.insert(empty1);
        assert!(empty_set.contains(&empty2));
    }
}
