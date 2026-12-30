//! 1-dimensional compound curve (`geos::geom::CompoundCurve`) matching GEOS 3.15.1
//! (`include/geos/geom/CompoundCurve.h` and `src/geom/CompoundCurve.cpp`).

use std::cmp::Ordering;

use crate::core::{
    BoundaryNodeRule, CoordinateFilter, CoordinateMutator, CoordinateSequence,
    CoordinateSequenceFilter, CoordinateXY, CurveToLineParams, Dimension, Envelope, GeosError,
    GeosResult, Orientation, PrecisionModel,
};

use crate::geom::collection::compare_slice;
use crate::geom::curve::{split_simple_curve_at_vertex, SimpleCurve, SimpleCurveRef};
use crate::geom::factory::GeometryFactory;
use crate::geom::geometry::{Geometry, GeometrySortIndex, GeometryTypeId};
use crate::geom::line_string::LineString;
use crate::geom::point::Point;
use crate::geom::type_name::{GeometryTypeName, COMPOUND_CURVE_TYPE_NAME};

/// A 1-dimensional curve composed of zero or more contiguous [`SimpleCurve`] sections
/// (`LineString`, `LinearRing`, or `CircularString`).
#[derive(Debug, Clone)]
pub struct CompoundCurve {
    curves: Vec<SimpleCurve>,
    envelope: Envelope,
    precision_model: PrecisionModel,
    srid: i32,
}

impl CompoundCurve {
    /// Constructs a `CompoundCurve` from a sequence of contiguous non-empty [`SimpleCurve`]s.
    ///
    /// Returns [`GeosError::IllegalArgument`] if any section is empty or if consecutive
    /// sections do not share endpoints in 2D.
    pub fn new(curves: Vec<SimpleCurve>, factory: &GeometryFactory) -> GeosResult<Self> {
        Self::validate_curves(&curves)?;
        let envelope = Self::compute_envelope(&curves);
        Ok(Self {
            curves,
            envelope,
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        })
    }

    /// Constructs an empty `CompoundCurve`.
    pub fn empty(factory: &GeometryFactory) -> Self {
        Self {
            curves: Vec::new(),
            envelope: Envelope::NULL,
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        }
    }

    /// Validates that all sections are non-empty and contiguous in 2D
    /// (`CompoundCurve::validateConstruction`).
    pub fn validate_construction(&self) -> GeosResult<()> {
        Self::validate_curves(&self.curves)
    }

    fn validate_curves(curves: &[SimpleCurve]) -> GeosResult<()> {
        for (i, curve) in curves.iter().enumerate() {
            if curve.is_empty() {
                return Err(GeosError::illegal_argument(format!(
                    "Section {i} of CompoundCurve is empty"
                )));
            }
        }
        for i in 1..curves.len() {
            let end = curves[i - 1]
                .coordinates_ro()
                .back_xy()
                .expect("validated non-empty section");
            let start = curves[i]
                .coordinates_ro()
                .front_xy()
                .expect("validated non-empty section");
            if start != end {
                return Err(GeosError::illegal_argument(format!(
                    "Sections of CompoundCurve are not contiguous: curve {} ends at {} ; curve {} begins at {}",
                    i - 1,
                    end,
                    i,
                    start
                )));
            }
        }
        Ok(())
    }

    fn compute_envelope(curves: &[SimpleCurve]) -> Envelope {
        let mut env = Envelope::NULL;
        for curve in curves {
            env.expand_to_include_envelope(curve.envelope_internal());
        }
        env
    }

    /// Returns the slice of component [`SimpleCurve`] sections.
    #[inline]
    pub fn curves(&self) -> &[SimpleCurve] {
        &self.curves
    }

    /// Returns the number of sections in this `CompoundCurve`.
    #[inline]
    pub fn num_curves(&self) -> usize {
        self.curves.len()
    }

    /// Returns a [`SimpleCurveRef`] to the `n`-th section, or `None` if out of bounds.
    #[inline]
    pub fn curve_n(&self, n: usize) -> Option<SimpleCurveRef<'_>> {
        self.curves.get(n).map(SimpleCurve::as_ref)
    }

    /// Returns the `n`-th [`SimpleCurve`] reference, or `None` if out of bounds.
    #[inline]
    pub fn curve_n_owned_ref(&self, n: usize) -> Option<&SimpleCurve> {
        self.curves.get(n)
    }

    /// Consumes this `CompoundCurve` and returns its sections.
    #[inline]
    pub fn into_curves(self) -> Vec<SimpleCurve> {
        self.curves
    }

    /// Returns the first non-empty section's [`CoordinateSequence`], or `None` if empty.
    pub(crate) fn first_sequence(&self) -> Option<&CoordinateSequence> {
        self.curves
            .iter()
            .find(|c| !c.is_empty())
            .map(SimpleCurve::coordinates_ro)
    }

    /// Returns the last non-empty section's [`CoordinateSequence`], or `None` if empty.
    pub(crate) fn last_sequence(&self) -> Option<&CoordinateSequence> {
        self.curves
            .iter()
            .rev()
            .find(|c| !c.is_empty())
            .map(SimpleCurve::coordinates_ro)
    }

    /// Collects all coordinates of all sections into a [`CoordinateSequence`]
    /// (preserving section boundary vertices, matching `CompoundCurve::getCoordinates`).
    pub fn coordinates(&self) -> CoordinateSequence {
        let mut ret =
            CoordinateSequence::with_zm_capacity(self.num_points(), self.has_z(), self.has_m());
        for curve in &self.curves {
            ret.append(curve.coordinates_ro());
        }
        ret
    }

    /// Returns the first 2D coordinate of the first non-empty section, or `None` if empty.
    pub fn coordinate(&self) -> Option<CoordinateXY> {
        self.curves.iter().find_map(SimpleCurve::coordinate)
    }

    /// Returns the `n`-th vertex across all sections as a [`Point`], or `None` if out of bounds.
    pub fn point_n(&self, mut n: usize) -> Option<Point> {
        let factory = self.factory();
        for curve in &self.curves {
            let count = curve.num_points();
            if n < count {
                return curve.point_n(n).map(|p| p.with_factory(&factory));
            }
            n -= count;
        }
        None
    }

    /// Returns the start 2D coordinate of the first non-empty section, or `None` if empty.
    pub fn start_coordinate(&self) -> Option<CoordinateXY> {
        self.first_sequence().and_then(CoordinateSequence::front_xy)
    }

    /// Returns the end 2D coordinate of the last non-empty section, or `None` if empty.
    pub fn end_coordinate(&self) -> Option<CoordinateXY> {
        self.last_sequence().and_then(CoordinateSequence::back_xy)
    }

    /// Returns the start vertex as a [`Point`], or `None` if empty.
    pub fn start_point(&self) -> Option<Point> {
        self.curves
            .iter()
            .find(|c| !c.is_empty())
            .and_then(SimpleCurve::start_point)
    }

    /// Returns the end vertex as a [`Point`], or `None` if empty.
    pub fn end_point(&self) -> Option<Point> {
        self.curves
            .iter()
            .rev()
            .find(|c| !c.is_empty())
            .and_then(SimpleCurve::end_point)
    }

    /// Returns `true` if this compound curve is non-empty and its start and end vertices
    /// are equal in 2D.
    pub fn is_closed(&self) -> bool {
        if self.is_empty() {
            return false;
        }
        let first = &self.curves[0];
        let last = &self.curves[self.curves.len() - 1];
        first.start_coordinate() == last.end_coordinate()
    }

    /// Returns `true` if all sections are empty (or there are none).
    pub fn is_empty(&self) -> bool {
        self.curves.iter().all(SimpleCurve::is_empty)
    }

    /// Returns the total number of vertices summed across all sections.
    pub fn num_points(&self) -> usize {
        self.curves.iter().map(SimpleCurve::num_points).sum()
    }

    /// Returns [`Dimension::L`] (`1`).
    #[inline]
    pub const fn dimension(&self) -> Dimension {
        Dimension::L
    }

    /// Returns [`Dimension::False`] if closed, or [`Dimension::P`] (`0`) otherwise.
    #[inline]
    pub fn boundary_dimension(&self) -> Dimension {
        if self.is_closed() {
            Dimension::False
        } else {
            Dimension::P
        }
    }

    /// Returns the coordinate dimension (`2 + has_z + has_m`).
    #[inline]
    pub fn coordinate_dimension(&self) -> u8 {
        2 + u8::from(self.has_z()) + u8::from(self.has_m())
    }

    /// Returns `true` if any section stores Z ordinates.
    pub fn has_z(&self) -> bool {
        self.curves.iter().any(SimpleCurve::has_z)
    }

    /// Returns `true` if any section stores M ordinates.
    pub fn has_m(&self) -> bool {
        self.curves.iter().any(SimpleCurve::has_m)
    }

    /// Returns `true` if any section has curved components (i.e. contains a `CircularString`).
    pub fn has_curved_components(&self) -> bool {
        self.curves.iter().any(SimpleCurve::has_curved_components)
    }

    /// Returns `true` (`CompoundCurve` is a curved geometry type).
    #[inline]
    pub const fn has_curved_types(&self) -> bool {
        true
    }

    /// Returns `"CompoundCurve"`.
    #[inline]
    pub const fn geometry_type(&self) -> &'static str {
        COMPOUND_CURVE_TYPE_NAME
    }

    /// Returns [`GeometryTypeId::CompoundCurve`].
    #[inline]
    pub const fn geometry_type_id(&self) -> GeometryTypeId {
        GeometryTypeId::CompoundCurve
    }

    /// Returns [`GeometrySortIndex::CompoundCurve`].
    #[inline]
    pub const fn sort_index(&self) -> GeometrySortIndex {
        GeometrySortIndex::CompoundCurve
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

    /// Returns the total 2D planar length across all sections.
    pub fn length(&self) -> f64 {
        self.curves.iter().map(SimpleCurve::length).sum()
    }

    /// Returns the boundary under OGC SFS (Mod-2).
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
                return Geometry::Point(self.start_point().expect("non-empty compound curve"));
            }
            return Geometry::MultiPoint(factory.create_empty_multi_point());
        }
        let pts = vec![
            self.start_point().expect("non-empty compound curve"),
            self.end_point().expect("non-empty compound curve"),
        ];
        Geometry::MultiPoint(factory.create_multi_point(pts))
    }

    /// Converts this `CompoundCurve` into a single linearized [`LineString`] according to `params`
    /// (`CompoundCurve::getLinearizedImpl`).
    pub fn linearized(&self, params: &CurveToLineParams) -> LineString {
        let factory = self.factory();
        let mut seq = CoordinateSequence::with_zm(0, self.has_z(), self.has_m());
        for curve in &self.curves {
            let curve_seq = curve.coordinates_ro();
            if seq.is_empty() && !curve_seq.is_empty() {
                seq.append_range(curve_seq, 0, 0);
            }
            match curve {
                SimpleCurve::CircularString(cs) => {
                    for arc in cs.arcs() {
                        arc.add_linearized_points(&mut seq, params);
                    }
                }
                SimpleCurve::LineString(_) | SimpleCurve::LinearRing(_) => {
                    if curve_seq.len() > 1 {
                        seq.append_range(curve_seq, 1, curve_seq.len() - 1);
                    }
                }
            }
        }
        factory
            .create_line_string(seq)
            .expect("linearized CompoundCurve has 0 or >= 2 points")
    }

    /// Returns the SRID of this compound curve.
    #[inline]
    pub const fn srid(&self) -> i32 {
        self.srid
    }

    /// Sets the SRID of this compound curve.
    #[inline]
    pub fn set_srid(&mut self, srid: i32) {
        self.srid = srid;
    }

    /// Returns the [`PrecisionModel`] associated with this compound curve.
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        &self.precision_model
    }

    /// Returns a [`GeometryFactory`] matching this compound curve's precision model and SRID.
    #[inline]
    pub const fn factory(&self) -> GeometryFactory {
        GeometryFactory::with_precision_and_srid(self.precision_model, self.srid)
    }

    /// Returns a clone adopting `factory`'s precision model and SRID.
    pub(crate) fn with_factory(&self, factory: &GeometryFactory) -> Self {
        let curves = self
            .curves
            .iter()
            .map(|c| c.with_factory(factory))
            .collect();
        Self {
            curves,
            envelope: self.envelope,
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        }
    }

    /// Normalizes this `CompoundCurve` in place, matching GEOS 3.15.1 `CompoundCurve::normalize()`.
    pub fn normalize(&mut self) {
        if self.is_empty() {
            return;
        }
        if self.is_closed() {
            self.normalize_closed();
            return;
        }
        let first_pt = self.curves[0]
            .coordinates_ro()
            .front_xy()
            .expect("non-empty section");
        let last_pt = self.curves[self.curves.len() - 1]
            .coordinates_ro()
            .back_xy()
            .expect("non-empty section");
        if first_pt.compare_to(&last_pt) > 0 {
            self.reverse_in_place();
        }
    }

    fn normalize_closed(&mut self) {
        let orientation_points = self.coordinates();
        if orientation_points.len() >= 4 && Orientation::is_ccw(&orientation_points) {
            self.reverse_in_place();
        }

        let mut min_curve = 0usize;
        let mut min_ind = 0usize;
        let mut min_pt: Option<CoordinateXY> = None;

        for (i_curve, curve) in self.curves.iter().enumerate() {
            let curve_pts = curve.coordinates_ro();
            let n_pts = curve_pts.len();
            let step = if curve.geometry_type_id() == GeometryTypeId::CircularString {
                2
            } else {
                1
            };
            let mut i = 0;
            while i < n_pts {
                let pt = curve_pts.get_xy(i);
                if min_pt.map_or(true, |cur| pt.compare_to(&cur) < 0) {
                    min_pt = Some(pt);
                    min_curve = i_curve;
                    min_ind = i;
                }
                i += step;
            }
        }

        if min_curve == 0 && min_ind == 0 {
            return;
        }

        let old_curves = std::mem::take(&mut self.curves);
        let mut iter_curves: Vec<Option<SimpleCurve>> = old_curves.into_iter().map(Some).collect();

        let mut new_curves = Vec::with_capacity(iter_curves.len() + 1);
        let mut final_curve: Option<SimpleCurve> = None;

        let target = iter_curves[min_curve].take().expect("valid min_curve");
        if min_ind == 0 {
            new_curves.push(target);
        } else if min_ind == target.num_points() - 1 {
            final_curve = Some(target);
        } else {
            let (first, second) =
                split_simple_curve_at_vertex(&target, min_ind).expect("valid split vertex");
            new_curves.push(second);
            final_curve = Some(first);
        }

        for slot in iter_curves.iter_mut().skip(min_curve + 1) {
            if let Some(c) = slot.take() {
                new_curves.push(c);
            }
        }
        for slot in iter_curves.iter_mut().take(min_curve) {
            if let Some(c) = slot.take() {
                new_curves.push(c);
            }
        }
        if let Some(fc) = final_curve {
            new_curves.push(fc);
        }

        self.curves = new_curves;
    }

    fn reverse_in_place(&mut self) {
        self.curves.reverse();
        for curve in &mut self.curves {
            *curve = curve.reverse();
        }
    }

    /// Returns a new `CompoundCurve` with section order and each section's vertices reversed.
    pub fn reverse(&self) -> Self {
        let reversed = self.curves.iter().rev().map(SimpleCurve::reverse).collect();
        Self {
            curves: reversed,
            envelope: self.envelope,
            precision_model: self.precision_model,
            srid: self.srid,
        }
    }

    /// Tests 2D structural equality within `tolerance` against another `CompoundCurve`.
    pub fn equals_exact(&self, other: &Self, tolerance: f64) -> bool {
        if self.curves.len() != other.curves.len() {
            return false;
        }
        self.curves
            .iter()
            .zip(other.curves.iter())
            .all(|(a, b)| a.equals_exact(b, tolerance))
    }

    /// Tests strict equality across all active dimensions.
    pub fn equals_identical(&self, other: &Self) -> bool {
        if self.curves.len() != other.curves.len() {
            return false;
        }
        self.curves
            .iter()
            .zip(other.curves.iter())
            .all(|(a, b)| a.equals_identical(b))
    }

    /// Compares this compound curve against `other` (`-1`, `0`, or `1`), matching `CompoundCurve::compareToSameClass`.
    pub fn compare_to(&self, other: &Self) -> i32 {
        match self.cmp_geom(other) {
            Ordering::Less => -1,
            Ordering::Equal => 0,
            Ordering::Greater => 1,
        }
    }

    /// Compares this compound curve against `other` returning a total [`Ordering`].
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
        compare_slice(&self.curves, &other.curves, SimpleCurve::cmp_geom)
    }

    /// Applies a read-only [`CoordinateFilter`] to all sections.
    pub fn apply_ro(&self, filter: &mut (impl CoordinateFilter + ?Sized)) {
        for curve in &self.curves {
            if filter.is_done() {
                break;
            }
            curve.apply_ro(filter);
        }
    }

    /// Applies a read-write [`CoordinateMutator`] to all sections and refreshes cached envelopes.
    pub fn apply_rw(&mut self, filter: &mut (impl CoordinateMutator + ?Sized)) {
        for curve in &mut self.curves {
            if filter.is_done() {
                break;
            }
            curve.apply_rw(filter);
        }
        self.geometry_changed_action();
    }

    /// Visits every section's underlying [`CoordinateSequence`] mutably and refreshes envelopes.
    pub fn visit_sequences_mut(&mut self, f: &mut impl FnMut(&mut CoordinateSequence)) {
        for curve in &mut self.curves {
            curve.visit_sequences_mut(f);
        }
        self.geometry_changed_action();
    }

    /// Applies a read-only [`CoordinateSequenceFilter`] to all sections.
    pub fn apply_sequence_ro(&self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        for curve in &self.curves {
            let seq = curve.coordinates_ro();
            for i in 0..seq.len() {
                if filter.is_done() {
                    return;
                }
                filter.filter_ro(seq, i);
            }
        }
    }

    /// Applies a read-write [`CoordinateSequenceFilter`] to all sections and refreshes envelopes if changed.
    pub fn apply_sequence_rw(&mut self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        let mut changed = false;
        for curve in &mut self.curves {
            curve.apply_sequence_rw(filter);
            changed |= filter.is_geometry_changed();
            if filter.is_done() {
                break;
            }
        }
        if changed {
            self.geometry_changed_action();
        }
    }

    /// Refreshes all section envelopes and this compound curve's cached envelope.
    pub fn geometry_changed(&mut self) {
        self.geometry_changed_action();
    }

    /// Refreshes all section envelopes and recomputes this compound curve's cached envelope.
    pub fn geometry_changed_action(&mut self) {
        for curve in &mut self.curves {
            curve.geometry_changed();
        }
        self.envelope = Self::compute_envelope(&self.curves);
    }
}

impl GeometryTypeName for CompoundCurve {
    const NAME: &'static str = COMPOUND_CURVE_TYPE_NAME;
}

impl IntoIterator for CompoundCurve {
    type Item = SimpleCurve;
    type IntoIter = std::vec::IntoIter<SimpleCurve>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.curves.into_iter()
    }
}

impl<'a> IntoIterator for &'a CompoundCurve {
    type Item = &'a SimpleCurve;
    type IntoIter = std::slice::Iter<'a, SimpleCurve>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.curves.iter()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::constants::MATH_PI;
    use crate::geom::circular_string::CircularString;

    #[test]
    fn compound_curve_validation_length_envelope_and_linearize() {
        let gf = GeometryFactory::new();

        // Empty compound curve
        let empty = CompoundCurve::empty(&gf);
        assert!(empty.is_empty());
        assert!(!empty.is_closed());
        assert!(!empty.has_curved_components());
        assert!(empty.has_curved_types());
        assert_eq!(empty.length(), 0.0);
        assert!(empty.linearized(&CurveToLineParams::new()).is_empty());

        // Reject empty section
        let empty_ls = LineString::empty(false, false, &gf);
        assert!(CompoundCurve::new(vec![empty_ls.into()], &gf).is_err());

        // Reject non-contiguous sections
        let s1 = LineString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
            ]),
            &gf,
        )
        .unwrap();
        let s2_bad = LineString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(3.0, 0.0),
            ]),
            &gf,
        )
        .unwrap();
        assert!(CompoundCurve::new(vec![s1.clone().into(), s2_bad.into()], &gf).is_err());

        // Contiguous D-shape: line (0,0)->(0,2) + semicircle (0,2)->(1,1)->(0,0)
        let seg = LineString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(0.0, 2.0),
            ]),
            &gf,
        )
        .unwrap();
        let arc = CircularString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 2.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(0.0, 0.0),
            ]),
            &gf,
        )
        .unwrap();
        let d_shape = CompoundCurve::new(vec![seg.into(), arc.into()], &gf).unwrap();
        assert!(d_shape.is_closed());
        assert!(d_shape.has_curved_components());
        assert_eq!(d_shape.num_curves(), 2);
        assert_eq!(d_shape.num_points(), 5);
        assert!((d_shape.length() - (2.0 + MATH_PI)).abs() < 1e-12);
        assert_eq!(
            d_shape.envelope_internal(),
            &Envelope::from_xy(0.0, 1.0, 0.0, 2.0)
        );
        assert_eq!(d_shape.boundary_dimension(), Dimension::False);
        assert!(d_shape.boundary().is_empty());

        // Linearization deduplicates junction point (0,2)
        let params = CurveToLineParams::from_step_size_degrees(90.0).unwrap();
        let lin = d_shape.linearized(&params);
        assert!(lin.is_closed());
        // (0,0) -> (0,2) -> (1,1) -> (0,0) => 4 points
        assert_eq!(lin.num_points(), 4);
    }

    #[test]
    fn compound_curve_normalize_open_and_closed_with_section_split() {
        let gf = GeometryFactory::new();

        // Closed CCW compound curve with min vertex in the middle of a LineString section:
        // LineString: (10,0)->(10,10)->(0,10)->(0,0)->(5,0)
        // CircularString: (5,0)->(7.5,-2.5)->(10,0)
        let ls = LineString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
            ]),
            &gf,
        )
        .unwrap();
        let cs = CircularString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 0.0),
                CoordinateXY::new(7.5, -2.5),
                CoordinateXY::new(10.0, 0.0),
            ]),
            &gf,
        )
        .unwrap();
        let mut cc = CompoundCurve::new(vec![ls.into(), cs.into()], &gf).unwrap();
        assert!(cc.is_closed());

        cc.normalize();
        assert!(cc.is_closed());
        assert!(cc.validate_construction().is_ok());
        // Must start at (0, 0) and be oriented CW
        assert_eq!(cc.start_coordinate(), Some(CoordinateXY::new(0.0, 0.0)));
        assert_eq!(cc.end_coordinate(), Some(CoordinateXY::new(0.0, 0.0)));
        assert!(!Orientation::is_ccw(&cc.coordinates()));

        // Open compound curve with start > end reverses on normalize
        let a = LineString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
            ]),
            &gf,
        )
        .unwrap();
        let b = CircularString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(0.0, 0.0),
            ]),
            &gf,
        )
        .unwrap();
        let mut open = CompoundCurve::new(vec![a.into(), b.into()], &gf).unwrap();
        open.normalize();
        assert_eq!(open.start_coordinate(), Some(CoordinateXY::new(0.0, 0.0)));
        assert_eq!(open.end_coordinate(), Some(CoordinateXY::new(5.0, 0.0)));
        assert_eq!(
            open.curve_n(0).unwrap().geometry_type_id(),
            GeometryTypeId::CircularString
        );
        assert_eq!(
            open.curve_n(1).unwrap().geometry_type_id(),
            GeometryTypeId::LineString
        );
    }

    #[test]
    fn compound_curve_normalize_closed_splits_circular_string_section() {
        let gf = GeometryFactory::new();

        // Closed CCW compound curve whose minimum vertex (-1, 0) lies at even index 2
        // inside a 5-point CircularString section!
        // CircularString: (1, 0) -> (0, 1) -> (-1, 0) -> (0, -1) -> (1, 0) split into:
        //   LineString: (1, 0) -> (2, 0) -> (2, 2) -> (1, 2)
        //   Wait: let's build a simple closed loop:
        //   LineString: (1, 0) -> (1, 2)
        //   CircularString: (1, 2) -> (0, 3) -> (-1, 2) -> (-1, 0) -> (1, 0) -- no, 2 arcs:
        //     arc0: (1, 2) -> (0, 3) -> (-1, 2) (upper semicircle, center (0,2), r=1)
        //     arc1: (-1, 2) -> (-2, 1) -> (-1, 0) (left semicircle, center (-1,1), r=1)
        //   LineString: (-1, 0) -> (1, 0)
        //   Wait: min vertex among even vertices of cs is (-1, 0) at last index, or let's make
        //   min vertex (-2, 0) at index 2 (middle of 5-pt CircularString)!
        let cs = CircularString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 2.0),
                CoordinateXY::new(-1.0, 1.0),
                CoordinateXY::new(-2.0, 0.0),
                CoordinateXY::new(-1.0, -1.0),
                CoordinateXY::new(0.0, -2.0),
            ]),
            &gf,
        )
        .unwrap();
        let ls = LineString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, -2.0),
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(0.0, 2.0),
            ]),
            &gf,
        )
        .unwrap();
        let mut cc = CompoundCurve::new(vec![ls.into(), cs.into()], &gf).unwrap();
        assert!(cc.is_closed());

        cc.normalize();
        assert!(cc.is_closed());
        assert!(cc.validate_construction().is_ok());
        assert_eq!(cc.start_coordinate(), Some(CoordinateXY::new(-2.0, 0.0)));
        assert_eq!(cc.end_coordinate(), Some(CoordinateXY::new(-2.0, 0.0)));
        // CircularString was split into two 3-point CircularStrings around the LineString
        assert_eq!(cc.num_curves(), 3);
        assert_eq!(
            cc.curve_n(0).unwrap().geometry_type_id(),
            GeometryTypeId::CircularString
        );
        assert_eq!(
            cc.curve_n(1).unwrap().geometry_type_id(),
            GeometryTypeId::LineString
        );
        assert_eq!(
            cc.curve_n(2).unwrap().geometry_type_id(),
            GeometryTypeId::CircularString
        );
    }
}
