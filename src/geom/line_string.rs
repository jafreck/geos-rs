//! 1-dimensional piecewise-linear curve (`geos::geom::LineString`) matching GEOS 3.15.1
//! (`include/geos/geom/LineString.h`, `src/geom/LineString.cpp`, `src/geom/SimpleCurve.cpp`).

use std::cmp::Ordering;
use std::sync::Arc;

use crate::core::{
    BoundaryNodeRule, Coordinate, CoordinateFilter, CoordinateMutator, CoordinateSequence,
    CoordinateSequenceFilter, CoordinateType, CoordinateXY, Dimension, Envelope, GeosError,
    GeosResult, Length, Orientation, PrecisionModel,
};

use crate::geom::factory::GeometryFactory;
use crate::geom::geometry::{
    cmp_coord_2d, equal_coords, Geometry, GeometrySortIndex, GeometryTypeId,
};
use crate::geom::point::Point;
use crate::geom::type_name::{GeometryTypeName, LINE_STRING_TYPE_NAME};

/// An OGC-style piecewise-linear curve consisting of either 0 or >= 2 vertices.
#[derive(Debug, Clone)]
pub struct LineString {
    points: Arc<CoordinateSequence>,
    envelope: Envelope,
    precision_model: PrecisionModel,
    srid: i32,
}

impl LineString {
    /// Constructs a `LineString` from an owned [`CoordinateSequence`].
    ///
    /// Returns [`GeosError::IllegalArgument`] if `coords.len() == 1`.
    pub fn from_sequence(
        coords: CoordinateSequence,
        factory: &GeometryFactory,
    ) -> GeosResult<Self> {
        Self::from_shared(Arc::new(coords), factory)
    }

    /// Constructs a `LineString` sharing an `Arc<CoordinateSequence>`.
    ///
    /// Returns [`GeosError::IllegalArgument`] if `coords.len() == 1`.
    pub fn from_shared(
        coords: Arc<CoordinateSequence>,
        factory: &GeometryFactory,
    ) -> GeosResult<Self> {
        if coords.len() == 1 {
            return Err(GeosError::illegal_argument(
                "point array must contain 0 or >1 elements",
            ));
        }
        let envelope = compute_linear_envelope(&coords);
        Ok(Self {
            points: coords,
            envelope,
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        })
    }

    /// Constructs an empty `LineString` with explicit `(has_z, has_m)` flags.
    pub fn empty(has_z: bool, has_m: bool, factory: &GeometryFactory) -> Self {
        let coords = Arc::new(CoordinateSequence::with_zm(0, has_z, has_m));
        Self {
            points: coords,
            envelope: Envelope::NULL,
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        }
    }

    /// Constructs an empty `LineString` with the given coordinate dimension (`0`, `2`, `3`, or `4`).
    pub fn empty_with_dim(coord_dim: usize, factory: &GeometryFactory) -> GeosResult<Self> {
        let coords = Arc::new(CoordinateSequence::with_dim(0, coord_dim)?);
        Ok(Self {
            points: coords,
            envelope: Envelope::NULL,
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        })
    }

    /// Returns a cloned copy of the underlying [`CoordinateSequence`].
    #[inline]
    pub fn coordinates(&self) -> CoordinateSequence {
        (*self.points).clone()
    }

    /// Returns a read-only reference to the underlying [`CoordinateSequence`].
    #[inline]
    pub fn coordinates_ro(&self) -> &CoordinateSequence {
        &self.points
    }

    /// Returns a reference to the shared `Arc<CoordinateSequence>`.
    #[inline]
    pub fn shared_coordinates(&self) -> &Arc<CoordinateSequence> {
        &self.points
    }

    /// Replaces the underlying [`CoordinateSequence`] and refreshes the cached envelope.
    pub(crate) fn set_sequence_unchecked(&mut self, coords: CoordinateSequence) {
        self.envelope = compute_linear_envelope(&coords);
        self.points = Arc::new(coords);
    }

    /// Returns the first 2D coordinate, or `None` if empty.
    #[inline]
    pub fn coordinate(&self) -> Option<CoordinateXY> {
        self.points.front_xy()
    }

    /// Returns the `n`-th coordinate as a 3D [`Coordinate`], or `None` if out of bounds.
    #[inline]
    pub fn coordinate_n(&self, n: usize) -> Option<Coordinate> {
        self.points.try_get::<Coordinate>(n)
    }

    /// Returns the `n`-th vertex as a [`Point`], preserving Z/M dimensionality, or `None` if out of bounds.
    pub fn point_n(&self, n: usize) -> Option<Point> {
        if n >= self.points.len() {
            return None;
        }
        let factory = self.factory();
        Some(point_from_seq_at(&self.points, n, &factory))
    }

    /// Returns the first vertex as a [`Point`], or `None` if empty.
    pub fn start_point(&self) -> Option<Point> {
        if self.is_empty() {
            None
        } else {
            self.point_n(0)
        }
    }

    /// Returns the last vertex as a [`Point`], or `None` if empty.
    pub fn end_point(&self) -> Option<Point> {
        let n = self.points.len();
        if n == 0 {
            None
        } else {
            self.point_n(n - 1)
        }
    }

    /// Returns the start 2D coordinate, or `None` if empty.
    #[inline]
    pub fn start_coordinate(&self) -> Option<CoordinateXY> {
        self.points.front_xy()
    }

    /// Returns the end 2D coordinate, or `None` if empty.
    #[inline]
    pub fn end_coordinate(&self) -> Option<CoordinateXY> {
        self.points.back_xy()
    }

    /// Returns `true` if this linestring is non-empty and its start and end vertices are 2D-equal.
    #[inline]
    pub fn is_closed(&self) -> bool {
        if self.is_empty() {
            return false;
        }
        self.points.front_xy() == self.points.back_xy()
    }

    /// Returns `true` if `pt` is 2D-equal to any vertex in this linestring.
    pub fn is_coordinate(&self, pt: &CoordinateXY) -> bool {
        self.points.iter_xy().any(|c| c == *pt)
    }

    /// Returns `false` (`LineString` is always linear).
    #[inline]
    pub const fn is_curved(&self) -> bool {
        false
    }

    /// Returns the number of vertices.
    #[inline]
    pub fn num_points(&self) -> usize {
        self.points.len()
    }

    /// Returns `true` if this linestring contains no vertices.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }

    /// Returns [`Dimension::L`] (`1`).
    #[inline]
    pub const fn dimension(&self) -> Dimension {
        Dimension::L
    }

    /// Returns [`Dimension::False`] if closed, or [`Dimension::P`] (`0`) otherwise (including when empty).
    #[inline]
    pub fn boundary_dimension(&self) -> Dimension {
        if self.is_closed() {
            Dimension::False
        } else {
            Dimension::P
        }
    }

    /// Returns the coordinate dimension (`2`, `3`, or `4`).
    #[inline]
    pub fn coordinate_dimension(&self) -> u8 {
        self.points.dimension() as u8
    }

    /// Returns `true` if this linestring stores Z ordinates.
    #[inline]
    pub fn has_z(&self) -> bool {
        self.points.has_z()
    }

    /// Returns `true` if this linestring stores M ordinates.
    #[inline]
    pub fn has_m(&self) -> bool {
        self.points.has_m()
    }

    /// Returns `"LineString"`.
    #[inline]
    pub const fn geometry_type(&self) -> &'static str {
        LINE_STRING_TYPE_NAME
    }

    /// Returns [`GeometryTypeId::LineString`].
    #[inline]
    pub const fn geometry_type_id(&self) -> GeometryTypeId {
        GeometryTypeId::LineString
    }

    /// Returns [`GeometrySortIndex::LineString`].
    #[inline]
    pub const fn sort_index(&self) -> GeometrySortIndex {
        GeometrySortIndex::LineString
    }

    /// Returns the cached bounding [`Envelope`] (null if empty).
    #[inline]
    pub const fn envelope_internal(&self) -> &Envelope {
        &self.envelope
    }

    /// Returns the bounding box as a [`Geometry`].
    pub fn envelope(&self) -> Geometry {
        self.factory().to_geometry(&self.envelope)
    }

    /// Returns the 2D Euclidean length of this linestring.
    #[inline]
    pub fn length(&self) -> f64 {
        Length::of_line(&self.points)
    }

    /// Returns the boundary of this linestring under the default OGC SFS (Mod-2) boundary node rule.
    pub fn boundary(&self) -> Geometry {
        self.boundary_with_rule(BoundaryNodeRule::OGC_SFS)
    }

    /// Returns the boundary of this linestring under `rule` (`BoundaryOp::boundaryCurve`).
    pub fn boundary_with_rule(&self, rule: BoundaryNodeRule) -> Geometry {
        let factory = self.factory();
        if self.is_empty() {
            return Geometry::MultiPoint(factory.create_empty_multi_point());
        }
        if self.is_closed() {
            if rule.is_in_boundary(2) {
                return Geometry::Point(self.start_point().expect("non-empty linestring"));
            }
            return Geometry::MultiPoint(factory.create_empty_multi_point());
        }
        let pts = vec![
            self.start_point().expect("non-empty linestring"),
            self.end_point().expect("non-empty linestring"),
        ];
        Geometry::MultiPoint(factory.create_multi_point(pts))
    }

    /// Returns the SRID of this linestring.
    #[inline]
    pub const fn srid(&self) -> i32 {
        self.srid
    }

    /// Sets the SRID of this linestring.
    #[inline]
    pub fn set_srid(&mut self, srid: i32) {
        self.srid = srid;
    }

    /// Returns the [`PrecisionModel`] associated with this linestring.
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        &self.precision_model
    }

    /// Returns a [`GeometryFactory`] matching this linestring's precision model and SRID.
    #[inline]
    pub const fn factory(&self) -> GeometryFactory {
        GeometryFactory::with_precision_and_srid(self.precision_model, self.srid)
    }

    /// Returns a clone adopting `factory`'s precision model and SRID.
    pub(crate) fn with_factory(&self, factory: &GeometryFactory) -> Self {
        Self {
            points: Arc::new((*self.points).clone()),
            envelope: self.envelope,
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        }
    }

    /// Normalizes this `LineString` in place, matching GEOS 3.15.1 `LineString::normalize()`.
    ///
    /// - Closed linestrings are rotated to start at the lexicographically smallest 2D vertex
    ///   and oriented clockwise.
    /// - Open linestrings are reversed if their first vertex is lexicographically greater
    ///   than their last vertex.
    pub fn normalize(&mut self) {
        if self.is_empty() {
            return;
        }
        if self.is_closed() {
            self.normalize_closed();
            return;
        }
        let front = self.points.front_xy().expect("non-empty linestring");
        let back = self.points.back_xy().expect("non-empty linestring");
        if front.compare_to(&back) == 1 {
            Arc::make_mut(&mut self.points).reverse();
        }
    }

    /// Normalizes a closed linestring in place (`LineString::normalizeClosed`).
    pub(crate) fn normalize_closed(&mut self) {
        if self.is_empty() {
            return;
        }
        let ring_coords = self.points.as_ref();
        let min_index = ring_coords.min_coordinate_index().unwrap_or(0);
        let is_ccw = ring_coords.len() >= 4 && Orientation::is_ccw(ring_coords);

        if min_index == 0 && !is_ccw {
            return;
        }

        let mut coords = CoordinateSequence::with_zm_capacity(
            ring_coords.len(),
            ring_coords.has_z(),
            ring_coords.has_m(),
        );
        // Exclude last (repeated) point, rotate, re-close with allow_repeated=true
        coords.append_range(ring_coords, 0, ring_coords.len() - 2);
        coords.scroll(min_index);
        coords.close_ring(true);
        if is_ccw {
            coords.reverse();
        }
        self.points = Arc::new(coords);
    }

    /// Returns a new `LineString` with vertices in reverse order.
    pub fn reverse(&self) -> Self {
        if self.is_empty() {
            return self.clone();
        }
        let mut seq = (*self.points).clone();
        seq.reverse();
        Self {
            points: Arc::new(seq),
            envelope: self.envelope,
            precision_model: self.precision_model,
            srid: self.srid,
        }
    }

    /// Tests 2D structural equality within `tolerance` against another `LineString`.
    pub fn equals_exact(&self, other: &Self, tolerance: f64) -> bool {
        let npts = self.points.len();
        if npts != other.points.len() {
            return false;
        }
        for i in 0..npts {
            if !equal_coords(self.points.get_xy(i), other.points.get_xy(i), tolerance) {
                return false;
            }
        }
        true
    }

    /// Tests strict equality across all active dimensions (X, Y, Z, M, with `NaN == NaN`).
    pub fn equals_identical(&self, other: &Self) -> bool {
        if self.envelope != other.envelope {
            return false;
        }
        self.points.equals_identical(&other.points)
    }

    /// Compares this linestring to another (`-1`, `0`, or `1`), matching `SimpleCurve::compareToSameClass`.
    pub fn compare_to(&self, other: &Self) -> i32 {
        match self.cmp_geom(other) {
            Ordering::Less => -1,
            Ordering::Equal => 0,
            Ordering::Greater => 1,
        }
    }

    /// Compares this linestring to another returning a total [`Ordering`].
    ///
    /// Matches GEOS `SimpleCurve::compareToSameClass`: compares empty state, then vertex count,
    /// then vertices lexicographically in 2D.
    pub fn cmp_geom(&self, other: &Self) -> Ordering {
        if self.is_empty() && other.is_empty() {
            return Ordering::Equal;
        }
        if self.is_empty() {
            return Ordering::Less;
        }
        if other.is_empty() {
            return Ordering::Greater;
        }
        let my_n = self.points.len();
        let other_n = other.points.len();
        match my_n.cmp(&other_n) {
            Ordering::Equal => {}
            ord => return ord,
        }
        for i in 0..my_n {
            match cmp_coord_2d(self.points.get_xy(i), other.points.get_xy(i)) {
                Ordering::Equal => {}
                ord => return ord,
            }
        }
        Ordering::Equal
    }

    /// Applies a read-only [`CoordinateFilter`] to all vertices.
    pub fn apply_ro(&self, filter: &mut (impl CoordinateFilter + ?Sized)) {
        self.points.apply_ro(filter);
    }

    /// Applies a read-write [`CoordinateMutator`] to all vertices (copy-on-write) and refreshes the envelope.
    pub fn apply_rw(&mut self, filter: &mut (impl CoordinateMutator + ?Sized)) {
        Arc::make_mut(&mut self.points).apply_rw(filter);
        self.geometry_changed_action();
    }

    /// Visits this linestring's underlying [`CoordinateSequence`] mutably (including when empty)
    /// and refreshes its envelope.
    pub fn visit_sequences_mut(&mut self, f: &mut impl FnMut(&mut CoordinateSequence)) {
        f(Arc::make_mut(&mut self.points));
        self.geometry_changed_action();
    }

    /// Applies a read-only [`CoordinateSequenceFilter`] to all vertices.
    pub fn apply_sequence_ro(&self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        self.points.apply_seq_ro(filter);
    }

    /// Applies a read-write [`CoordinateSequenceFilter`] to all vertices (copy-on-write).
    pub fn apply_sequence_rw(&mut self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        if self.is_empty() {
            return;
        }
        Arc::make_mut(&mut self.points).apply_seq_rw(filter);
        if filter.is_geometry_changed() {
            self.geometry_changed();
        }
    }

    /// Recomputes cached state (envelope) after coordinate modifications.
    #[inline]
    pub fn geometry_changed(&mut self) {
        self.geometry_changed_action();
    }

    /// Recomputes cached envelope for this linestring.
    #[inline]
    pub fn geometry_changed_action(&mut self) {
        self.envelope = compute_linear_envelope(&self.points);
    }
}

impl GeometryTypeName for LineString {
    const NAME: &'static str = LINE_STRING_TYPE_NAME;
}

/// Computes the 2D bounding [`Envelope`] of a linear [`CoordinateSequence`],
/// matching `CoordinateSequence::getEnvelope()` in GEOS 3.15.1.
#[inline]
pub(crate) fn compute_linear_envelope(seq: &CoordinateSequence) -> Envelope {
    match seq.bounds() {
        Some((xmin, xmax, ymin, ymax)) => Envelope::from_xy(xmin, xmax, ymin, ymax),
        None => Envelope::NULL,
    }
}

/// Extracts coordinate `n` from `seq` as a [`Point`] matching its backing coordinate type,
/// mirroring `points->applyAt(n, [this](const auto& c) { return getFactory()->createPoint(c); })`.
pub(crate) fn point_from_seq_at(
    seq: &CoordinateSequence,
    n: usize,
    factory: &GeometryFactory,
) -> Point {
    match seq.coordinate_type() {
        CoordinateType::XY => factory.create_point_xy(seq.get_xy(n)),
        CoordinateType::XYZ => factory.create_point_xyz(seq.get_xyz(n)),
        CoordinateType::XYM => factory.create_point_xym(seq.get_xym(n)),
        CoordinateType::XYZM => factory.create_point_xyzm(seq.get_xyzm(n)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateXYZM, FnCoordinateMutator};

    #[test]
    fn linestring_construction_validation_and_properties() {
        let gf = GeometryFactory::new();

        // Empty linestring
        let empty = gf.create_empty_line_string(false, false);
        assert!(empty.is_empty());
        assert!(!empty.is_closed());
        assert_eq!(empty.boundary_dimension(), Dimension::P);
        assert_eq!(empty.length(), 0.0);
        assert!(empty.start_point().is_none());
        assert!(empty.end_point().is_none());
        assert!(empty.envelope_internal().is_null());
        let bdy = empty.boundary();
        assert_eq!(bdy.geometry_type_id(), GeometryTypeId::MultiPoint);
        assert!(bdy.is_empty());

        // Single vertex is invalid
        let single = CoordinateSequence::from_xy(&[CoordinateXY::new(1.0, 2.0)]);
        assert!(gf.create_line_string(single).is_err());

        // Open 4D linestring
        let seq = CoordinateSequence::from_xyzm(&[
            CoordinateXYZM::new(0.0, 0.0, 10.0, 100.0),
            CoordinateXYZM::new(3.0, 4.0, 20.0, 200.0),
        ]);
        let ls = gf.create_line_string(seq).unwrap();
        assert!(!ls.is_empty());
        assert!(!ls.is_closed());
        assert!(ls.has_z());
        assert!(ls.has_m());
        assert_eq!(ls.coordinate_dimension(), 4);
        assert_eq!(ls.length(), 5.0);
        assert_eq!(
            ls.envelope_internal(),
            &Envelope::from_xy(0.0, 3.0, 0.0, 4.0)
        );
        assert_eq!(ls.start_point().unwrap().z().unwrap(), 10.0);
        assert_eq!(ls.end_point().unwrap().m().unwrap(), 200.0);
        assert!(ls.is_coordinate(&CoordinateXY::new(3.0, 4.0)));
        assert!(!ls.is_coordinate(&CoordinateXY::new(1.0, 1.0)));

        // Boundary of open linestring is MultiPoint([start, end])
        let bdy = ls.boundary();
        let mp = bdy.as_multi_point().unwrap();
        assert_eq!(mp.num_geometries(), 2);
        assert_eq!(
            mp.geometry_n(0).unwrap().coordinate(),
            Some(CoordinateXY::new(0.0, 0.0))
        );
        assert_eq!(
            mp.geometry_n(1).unwrap().coordinate(),
            Some(CoordinateXY::new(3.0, 4.0))
        );
    }

    #[test]
    fn linestring_normalize_open_and_closed_and_cow() {
        let gf = GeometryFactory::new();

        // Open linestring: front > back => reversed
        let mut open = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 5.0),
                CoordinateXY::new(2.0, 3.0),
                CoordinateXY::new(1.0, 0.0),
            ]))
            .unwrap();
        let cloned = open.clone();
        open.normalize();
        assert_eq!(open.start_coordinate(), Some(CoordinateXY::new(1.0, 0.0)));
        assert_eq!(open.end_coordinate(), Some(CoordinateXY::new(5.0, 5.0)));
        // Copy-on-write: original clone must be untouched
        assert_eq!(cloned.start_coordinate(), Some(CoordinateXY::new(5.0, 5.0)));

        // Closed CCW square starting at (10, 10) => rotated to (0, 0) and oriented CW
        let mut closed = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
            ]))
            .unwrap();
        assert!(closed.is_closed());
        assert_eq!(closed.boundary_dimension(), Dimension::False);
        assert!(closed.boundary().is_empty());
        // Under ENDPOINT rule, closed linestring boundary is start point
        let ep_bdy = closed.boundary_with_rule(BoundaryNodeRule::EndPoint);
        assert_eq!(ep_bdy.geometry_type_id(), GeometryTypeId::Point);
        assert_eq!(ep_bdy.coordinate(), Some(CoordinateXY::new(10.0, 10.0)));

        closed.normalize();
        let expected = [
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(0.0, 10.0),
            CoordinateXY::new(10.0, 10.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(0.0, 0.0),
        ];
        assert_eq!(closed.coordinates_ro().to_vec_xy(), expected);

        // Reverse and apply_rw refresh envelope
        let rev = open.reverse();
        assert_eq!(rev.start_coordinate(), Some(CoordinateXY::new(5.0, 5.0)));
        assert_eq!(rev.end_coordinate(), Some(CoordinateXY::new(1.0, 0.0)));

        let mut shift = FnCoordinateMutator(|c: &mut CoordinateXY| c.x += 100.0);
        open.apply_rw(&mut shift);
        assert_eq!(
            open.envelope_internal(),
            &Envelope::from_xy(101.0, 105.0, 0.0, 5.0)
        );
    }

    #[test]
    fn linestring_compare_to_checks_length_before_coords() {
        let gf = GeometryFactory::new();
        let shorter = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(100.0, 100.0),
                CoordinateXY::new(200.0, 200.0),
            ]))
            .unwrap();
        let longer = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 2.0),
            ]))
            .unwrap();
        // Matches GEOS SimpleCurve::compareToSameClass (vertex count compared first)
        assert_eq!(shorter.compare_to(&longer), -1);
        assert_eq!(longer.compare_to(&shorter), 1);
    }
}
