//! 1-dimensional circular arc string (`geos::geom::CircularString`) matching GEOS 3.15.1
//! (`include/geos/geom/CircularString.h`, `src/geom/CircularString.cpp`, `src/geom/SimpleCurve.cpp`).

use std::cmp::Ordering;
use std::sync::{Arc, OnceLock};

use crate::core::{
    BoundaryNodeRule, CircularArcs, Coordinate, CoordinateFilter, CoordinateMutator,
    CoordinateSequence, CoordinateSequenceFilter, CoordinateXY, CurveToLineParams, Dimension,
    Envelope, GeosError, GeosResult, Orientation, PrecisionModel,
};

use crate::geom::circular_arc::CircularArc;
use crate::geom::factory::GeometryFactory;
use crate::geom::geometry::{
    cmp_coord_2d, equal_coords, Geometry, GeometrySortIndex, GeometryTypeId,
};
use crate::geom::line_string::{point_from_seq_at, LineString};
use crate::geom::point::Point;
use crate::geom::type_name::{GeometryTypeName, CIRCULAR_STRING_TYPE_NAME};

/// A 1-dimensional curve composed of one or more connected 3-point circular arcs.
///
/// The coordinate sequence must contain either `0` vertices (empty) or an odd number `>= 3`
/// of vertices, where arc `k` is defined by `(points[2*k], points[2*k + 1], points[2*k + 2])`.
#[derive(Debug, Clone)]
pub struct CircularString {
    points: Arc<CoordinateSequence>,
    arcs: OnceLock<Vec<CircularArc>>,
    envelope: Envelope,
    precision_model: PrecisionModel,
    srid: i32,
}

impl CircularString {
    /// Constructs a `CircularString` from an owned [`CoordinateSequence`].
    ///
    /// Returns [`GeosError::IllegalArgument`] if the sequence is non-empty and either has
    /// fewer than 3 vertices or an even number of vertices.
    pub fn from_sequence(
        coords: CoordinateSequence,
        factory: &GeometryFactory,
    ) -> GeosResult<Self> {
        Self::from_shared(Arc::new(coords), factory)
    }

    /// Constructs a `CircularString` sharing an `Arc<CoordinateSequence>`.
    ///
    /// Returns [`GeosError::IllegalArgument`] if the sequence is non-empty and either has
    /// fewer than 3 vertices or an even number of vertices.
    pub fn from_shared(
        coords: Arc<CoordinateSequence>,
        factory: &GeometryFactory,
    ) -> GeosResult<Self> {
        Self::validate_coords(&coords)?;
        let envelope = compute_curved_envelope(&coords);
        Ok(Self {
            points: coords,
            arcs: OnceLock::new(),
            envelope,
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        })
    }

    /// Constructs an empty `CircularString` with explicit `(has_z, has_m)` flags.
    pub fn empty(has_z: bool, has_m: bool, factory: &GeometryFactory) -> Self {
        let coords = Arc::new(CoordinateSequence::with_zm(0, has_z, has_m));
        Self {
            points: coords,
            arcs: OnceLock::new(),
            envelope: Envelope::NULL,
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        }
    }

    /// Constructs an empty `CircularString` with the given coordinate dimension (`0`, `2`, `3`, or `4`).
    pub fn empty_with_dim(coord_dim: usize, factory: &GeometryFactory) -> GeosResult<Self> {
        let coords = Arc::new(CoordinateSequence::with_dim(0, coord_dim)?);
        Ok(Self {
            points: coords,
            arcs: OnceLock::new(),
            envelope: Envelope::NULL,
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        })
    }

    fn validate_coords(coords: &CoordinateSequence) -> GeosResult<()> {
        if !coords.is_empty() && (coords.len() < 3 || coords.len() % 2 == 0) {
            return Err(GeosError::illegal_argument(
                "point array size must zero or be an odd number >= 3",
            ));
        }
        Ok(())
    }

    /// Returns the lazily constructed slice of [`CircularArc`]s describing this curve.
    pub fn arcs(&self) -> &[CircularArc] {
        self.arcs.get_or_init(|| {
            let n = self.points.len();
            if n < 3 {
                return Vec::new();
            }
            let mut arcs = Vec::with_capacity((n - 1) / 2);
            let mut i = 0;
            while i < n - 2 {
                arcs.push(CircularArc::new(Arc::clone(&self.points), i));
                i += 2;
            }
            arcs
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

    /// Returns `true` if this circular string is non-empty and its start and end vertices are 2D-equal.
    #[inline]
    pub fn is_closed(&self) -> bool {
        if self.is_empty() {
            return false;
        }
        self.points.front_xy() == self.points.back_xy()
    }

    /// Returns `true` if `pt` is 2D-equal to any vertex in this circular string.
    pub fn is_coordinate(&self, pt: &CoordinateXY) -> bool {
        self.points.iter_xy().any(|c| c == *pt)
    }

    /// Returns `true` (`CircularString` is always curved).
    #[inline]
    pub const fn is_curved(&self) -> bool {
        true
    }

    /// Returns `true` (`CircularString::hasCurvedComponents()`).
    #[inline]
    pub const fn has_curved_components(&self) -> bool {
        true
    }

    /// Returns `true` (`CircularString::hasCurvedTypes()`).
    #[inline]
    pub const fn has_curved_types(&self) -> bool {
        true
    }

    /// Returns the number of vertices.
    #[inline]
    pub fn num_points(&self) -> usize {
        self.points.len()
    }

    /// Returns `true` if this circular string contains no vertices.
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

    /// Returns `true` if this circular string stores Z ordinates.
    #[inline]
    pub fn has_z(&self) -> bool {
        self.points.has_z()
    }

    /// Returns `true` if this circular string stores M ordinates.
    #[inline]
    pub fn has_m(&self) -> bool {
        self.points.has_m()
    }

    /// Returns `"CircularString"`.
    #[inline]
    pub const fn geometry_type(&self) -> &'static str {
        CIRCULAR_STRING_TYPE_NAME
    }

    /// Returns [`GeometryTypeId::CircularString`].
    #[inline]
    pub const fn geometry_type_id(&self) -> GeometryTypeId {
        GeometryTypeId::CircularString
    }

    /// Returns [`GeometrySortIndex::CircularString`].
    #[inline]
    pub const fn sort_index(&self) -> GeometrySortIndex {
        GeometrySortIndex::CircularString
    }

    /// Returns the exact cached bounding [`Envelope`] (null if empty).
    #[inline]
    pub const fn envelope_internal(&self) -> &Envelope {
        &self.envelope
    }

    /// Returns the bounding box as a [`Geometry`].
    pub fn envelope(&self) -> Geometry {
        self.factory().to_geometry(&self.envelope)
    }

    /// Returns the exact arc length of this circular string.
    pub fn length(&self) -> f64 {
        if self.is_empty() {
            return 0.0;
        }
        self.arcs().iter().map(CircularArc::length).sum()
    }

    /// Returns the boundary under the default OGC SFS (Mod-2) rule.
    pub fn boundary(&self) -> Geometry {
        self.boundary_with_rule(BoundaryNodeRule::OGC_SFS)
    }

    /// Returns the boundary under `rule`, matching `BoundaryOp::boundaryCurve`.
    pub fn boundary_with_rule(&self, rule: BoundaryNodeRule) -> Geometry {
        let factory = self.factory();
        if self.is_empty() {
            return Geometry::MultiPoint(factory.create_empty_multi_point());
        }
        if self.is_closed() {
            if rule.is_in_boundary(2) {
                return Geometry::Point(self.start_point().expect("non-empty circular string"));
            }
            return Geometry::MultiPoint(factory.create_empty_multi_point());
        }
        let pts = vec![
            self.start_point().expect("non-empty circular string"),
            self.end_point().expect("non-empty circular string"),
        ];
        Geometry::MultiPoint(factory.create_multi_point(pts))
    }

    /// Converts this circular string into a linearized [`LineString`] according to `params`
    /// (`CircularString::getLinearizedImpl`).
    pub fn linearized(&self, params: &CurveToLineParams) -> LineString {
        let factory = self.factory();
        if self.is_empty() {
            return factory.create_empty_line_string(false, false);
        }
        let mut seq = CoordinateSequence::with_zm(0, self.has_z(), self.has_m());
        seq.append_range(&self.points, 0, 0);
        for arc in self.arcs() {
            arc.add_linearized_points(&mut seq, params);
        }
        factory
            .create_line_string(seq)
            .expect("linearized non-empty CircularString has >= 3 points")
    }

    /// Returns the SRID of this circular string.
    #[inline]
    pub const fn srid(&self) -> i32 {
        self.srid
    }

    /// Sets the SRID of this circular string.
    #[inline]
    pub fn set_srid(&mut self, srid: i32) {
        self.srid = srid;
    }

    /// Returns the [`PrecisionModel`] associated with this circular string.
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        &self.precision_model
    }

    /// Returns a [`GeometryFactory`] matching this circular string's precision model and SRID.
    #[inline]
    pub const fn factory(&self) -> GeometryFactory {
        GeometryFactory::with_precision_and_srid(self.precision_model, self.srid)
    }

    /// Returns a clone adopting `factory`'s precision model and SRID.
    pub(crate) fn with_factory(&self, factory: &GeometryFactory) -> Self {
        Self {
            points: Arc::new((*self.points).clone()),
            arcs: OnceLock::new(),
            envelope: self.envelope,
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        }
    }

    /// Normalizes this `CircularString` in place, matching GEOS 3.15.1 `CircularString::normalize()`.
    ///
    /// - Closed circular strings are rotated to start at the lexicographically smallest 2D
    ///   arc endpoint (even index) and oriented clockwise.
    /// - Open circular strings are reversed if their first vertex is lexicographically greater
    ///   than their last vertex.
    pub fn normalize(&mut self) {
        if self.is_empty() {
            return;
        }
        if self.is_closed() {
            self.normalize_closed();
            return;
        }
        let front = self.points.front_xy().expect("non-empty circular string");
        let back = self.points.back_xy().expect("non-empty circular string");
        if front.compare_to(&back) == 1 {
            Arc::make_mut(&mut self.points).reverse();
            self.arcs = OnceLock::new();
        }
    }

    fn normalize_closed(&mut self) {
        if self.is_empty() {
            return;
        }
        let ring_coords = self.points.as_ref();
        let reverse = ring_coords.len() >= 4 && Orientation::is_ccw(ring_coords);

        let mut min_ind = 0usize;
        let mut min_pt = ring_coords.get_xy(0);
        let mut i = 2;
        while i + 2 < ring_coords.len() {
            let pt = ring_coords.get_xy(i);
            if pt.compare_to(&min_pt) < 0 {
                min_ind = i;
                min_pt = pt;
            }
            i += 2;
        }

        if min_ind > 0 {
            let mut coords = CoordinateSequence::with_zm_capacity(
                ring_coords.len(),
                ring_coords.has_z(),
                ring_coords.has_m(),
            );
            coords.append_range(ring_coords, min_ind, ring_coords.len() - 2);
            coords.append_range(ring_coords, 0, min_ind);
            if reverse {
                coords.reverse();
            }
            self.points = Arc::new(coords);
            self.arcs = OnceLock::new();
        } else if reverse {
            Arc::make_mut(&mut self.points).reverse();
            self.arcs = OnceLock::new();
        }
    }

    /// Returns a new `CircularString` with vertices in reverse order.
    pub fn reverse(&self) -> Self {
        if self.is_empty() {
            return self.clone();
        }
        let mut seq = (*self.points).clone();
        seq.reverse();
        Self {
            points: Arc::new(seq),
            arcs: OnceLock::new(),
            envelope: self.envelope,
            precision_model: self.precision_model,
            srid: self.srid,
        }
    }

    /// Tests 2D structural equality within `tolerance` against another `CircularString`.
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

    /// Compares this circular string to another (`-1`, `0`, or `1`), matching `SimpleCurve::compareToSameClass`.
    pub fn compare_to(&self, other: &Self) -> i32 {
        match self.cmp_geom(other) {
            Ordering::Less => -1,
            Ordering::Equal => 0,
            Ordering::Greater => 1,
        }
    }

    /// Compares this circular string to another returning a total [`Ordering`].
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

    /// Applies a read-write [`CoordinateMutator`] to all vertices (copy-on-write),
    /// clearing cached arcs and refreshing the envelope.
    pub fn apply_rw(&mut self, filter: &mut (impl CoordinateMutator + ?Sized)) {
        self.arcs = OnceLock::new();
        Arc::make_mut(&mut self.points).apply_rw(filter);
        self.geometry_changed_action();
    }

    /// Visits this circular string's underlying [`CoordinateSequence`] mutably (including when empty),
    /// clearing cached arcs and refreshing the envelope.
    pub fn visit_sequences_mut(&mut self, f: &mut impl FnMut(&mut CoordinateSequence)) {
        self.arcs = OnceLock::new();
        f(Arc::make_mut(&mut self.points));
        self.geometry_changed_action();
    }

    /// Applies a read-only [`CoordinateSequenceFilter`] to all vertices.
    pub fn apply_sequence_ro(&self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        self.points.apply_seq_ro(filter);
    }

    /// Applies a read-write [`CoordinateSequenceFilter`] to all vertices (copy-on-write),
    /// clearing cached arcs and refreshing the envelope if changed.
    pub fn apply_sequence_rw(&mut self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        self.arcs = OnceLock::new();
        if self.is_empty() {
            return;
        }
        Arc::make_mut(&mut self.points).apply_seq_rw(filter);
        if filter.is_geometry_changed() {
            self.geometry_changed();
        }
    }

    /// Recomputes cached state (envelope and arcs) after coordinate modifications.
    #[inline]
    pub fn geometry_changed(&mut self) {
        self.geometry_changed_action();
    }

    /// Recomputes cached envelope and clears cached arcs.
    #[inline]
    pub fn geometry_changed_action(&mut self) {
        self.envelope = compute_curved_envelope(&self.points);
        self.arcs = OnceLock::new();
    }
}

impl GeometryTypeName for CircularString {
    const NAME: &'static str = CIRCULAR_STRING_TYPE_NAME;
}

/// Computes the exact 2D bounding [`Envelope`] of a curved [`CoordinateSequence`]
/// (`SimpleCurve::computeEnvelopeInternal(false)`).
pub(crate) fn compute_curved_envelope(seq: &CoordinateSequence) -> Envelope {
    if seq.is_empty() {
        return Envelope::NULL;
    }
    let mut env = Envelope::NULL;
    let mut i = 2;
    while i < seq.len() {
        CircularArcs::expand_envelope(
            &mut env,
            &seq.get_xy(i - 2),
            &seq.get_xy(i - 1),
            &seq.get_xy(i),
        );
        i += 2;
    }
    env
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::constants::MATH_PI;
    use crate::core::FnCoordinateMutator;

    #[test]
    fn circular_string_validation_envelope_and_length() {
        let gf = GeometryFactory::new();

        // Empty is valid
        let empty = CircularString::empty(false, false, &gf);
        assert!(empty.is_empty());
        assert!(!empty.is_closed());
        assert_eq!(empty.length(), 0.0);
        assert!(empty.arcs().is_empty());
        assert!(empty.envelope_internal().is_null());

        // Invalid counts: 1, 2, 4
        assert!(CircularString::from_sequence(
            CoordinateSequence::from_xy(&[CoordinateXY::new(0.0, 0.0)]),
            &gf
        )
        .is_err());
        assert!(CircularString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
            ]),
            &gf
        )
        .is_err());
        assert!(CircularString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(3.0, 1.0),
            ]),
            &gf
        )
        .is_err());

        // Valid 5-point full unit circle: (1,0)->(0,1)->(-1,0)->(0,-1)->(1,0)
        let circle = CircularString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(0.0, 1.0),
                CoordinateXY::new(-1.0, 0.0),
                CoordinateXY::new(0.0, -1.0),
                CoordinateXY::new(1.0, 0.0),
            ]),
            &gf,
        )
        .unwrap();
        assert!(circle.is_closed());
        assert!(circle.is_curved());
        assert!(circle.has_curved_components());
        assert!(circle.has_curved_types());
        assert_eq!(circle.arcs().len(), 2);
        assert!((circle.length() - 2.0 * MATH_PI).abs() < 1e-12);
        assert_eq!(
            circle.envelope_internal(),
            &Envelope::from_xy(-1.0, 1.0, -1.0, 1.0)
        );
        assert_eq!(circle.boundary_dimension(), Dimension::False);
        assert!(circle.boundary().is_empty());
    }

    #[test]
    fn circular_string_normalize_linearize_and_mutate() {
        let gf = GeometryFactory::new();

        // Closed CCW circle starting at (1, 0): min even vertex is (-1, 0), reversed to CW
        let mut closed = CircularString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(0.0, 1.0),
                CoordinateXY::new(-1.0, 0.0),
                CoordinateXY::new(0.0, -1.0),
                CoordinateXY::new(1.0, 0.0),
            ]),
            &gf,
        )
        .unwrap();
        closed.normalize();
        let expected = [
            CoordinateXY::new(-1.0, 0.0),
            CoordinateXY::new(0.0, 1.0),
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(0.0, -1.0),
            CoordinateXY::new(-1.0, 0.0),
        ];
        assert_eq!(closed.coordinates_ro().to_vec_xy(), expected);

        // Linearize at 90 degrees => 2 segments per semicircle => 5 points total
        let params = CurveToLineParams::from_step_size_degrees(90.0).unwrap();
        let lin = closed.linearized(&params);
        assert_eq!(lin.num_points(), 5);
        assert!(lin.is_closed());

        // Open circular string: normalize reverses when front > back
        let mut open = CircularString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(0.0, 0.0),
            ]),
            &gf,
        )
        .unwrap();
        open.normalize();
        assert_eq!(open.start_coordinate(), Some(CoordinateXY::new(0.0, 0.0)));
        assert_eq!(open.end_coordinate(), Some(CoordinateXY::new(2.0, 0.0)));

        // apply_rw updates envelope and invalidates cached arcs
        assert_eq!(open.arcs().len(), 1);
        let mut shift = FnCoordinateMutator(|c: &mut CoordinateXY| c.x += 10.0);
        open.apply_rw(&mut shift);
        assert_eq!(
            open.envelope_internal(),
            &Envelope::from_xy(10.0, 12.0, 0.0, 1.0)
        );
        assert_eq!(open.arcs()[0].p0(), CoordinateXY::new(10.0, 0.0));
    }

    #[test]
    fn circular_string_exact_envelope_beyond_control_points_and_3pt_circle() {
        let gf = GeometryFactory::new();

        // Unit semicircle (1,0) -> (sqrt(2)/2, sqrt(2)/2) -> (-1,0):
        // None of the 3 control points reaches y = 1.0, yet the exact envelope MUST reach y = 1.0!
        let s2 = std::f64::consts::FRAC_1_SQRT_2;
        let cs = CircularString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(s2, s2),
                CoordinateXY::new(-1.0, 0.0),
            ]),
            &gf,
        )
        .unwrap();
        let env = cs.envelope_internal();
        assert!((env.min_x() - (-1.0)).abs() < 1e-12);
        assert!((env.max_x() - 1.0).abs() < 1e-12);
        assert!(env.min_y().abs() < 1e-12);
        assert!((env.max_y() - 1.0).abs() < 1e-12);

        // 3-point complete circle stays closed after normalize and linearizes to closed LineString
        let mut circle = CircularString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]),
            &gf,
        )
        .unwrap();
        assert!(circle.is_closed());
        circle.normalize();
        assert!(circle.is_closed());
        let lin = circle.linearized(&CurveToLineParams::from_step_size_degrees(45.0).unwrap());
        assert!(lin.is_closed());
        assert_eq!(lin.num_points(), 9);
    }
}
