//! 1-dimensional collection of curves (`geos::geom::MultiCurve`) matching GEOS 3.15.1
//! (`include/geos/geom/MultiCurve.h` and `src/geom/MultiCurve.cpp`).

use std::cmp::Ordering;
use std::collections::BTreeMap;

use crate::core::{
    BoundaryNodeRule, Coord, CoordKey2D, CoordinateFilter, CoordinateMutator, CoordinateSequence,
    CoordinateSequenceFilter, CoordinateXY, CoordinateXYZM, CurveToLineParams, Dimension, Envelope,
    GeosError, GeosResult, PrecisionModel,
};

use crate::geom::collection::{compare_slice, MultiLineString};
use crate::geom::curve::Curve;
use crate::geom::factory::GeometryFactory;
use crate::geom::geometry::{Geometry, GeometrySortIndex, GeometryTypeId};
use crate::geom::line_string::point_from_seq_at;
use crate::geom::type_name::{GeometryTypeName, MULTI_CURVE_TYPE_NAME};

/// A 1-dimensional collection of [`Curve`] geometries (`LineString`, `LinearRing`,
/// `CircularString`, and/or `CompoundCurve`).
#[derive(Debug, Clone)]
pub struct MultiCurve {
    geometries: Vec<Curve>,
    envelope: Envelope,
    precision_model: PrecisionModel,
    srid: i32,
}

impl MultiCurve {
    /// Constructs a `MultiCurve` from a vector of [`Curve`]s, assigning `factory`'s SRID
    /// to all elements (matching GEOS `GeometryCollection` constructor semantics).
    pub fn new(mut geometries: Vec<Curve>, factory: &GeometryFactory) -> Self {
        let srid = factory.srid();
        let mut envelope = Envelope::NULL;
        for c in &mut geometries {
            c.set_srid(srid);
            envelope.expand_to_include_envelope(c.envelope_internal());
        }
        Self {
            geometries,
            envelope,
            precision_model: *factory.precision_model(),
            srid,
        }
    }

    /// Constructs a `MultiCurve` from heterogeneous [`Geometry`] elements, returning
    /// [`GeosError::IllegalArgument`] if any element is not a [`Curve`].
    pub fn from_geometries(geoms: Vec<Geometry>, factory: &GeometryFactory) -> GeosResult<Self> {
        let mut curves = Vec::with_capacity(geoms.len());
        for geom in geoms {
            match Curve::try_from(geom) {
                Ok(c) => curves.push(c),
                Err(_) => {
                    return Err(GeosError::illegal_argument(
                        "All elements of MultiCurve must be a Curve",
                    ));
                }
            }
        }
        Ok(Self::new(curves, factory))
    }

    /// Constructs an empty `MultiCurve`.
    pub fn empty(factory: &GeometryFactory) -> Self {
        Self::new(Vec::new(), factory)
    }

    /// Returns the slice of component [`Curve`]s.
    #[inline]
    pub fn geometries(&self) -> &[Curve] {
        &self.geometries
    }

    /// Returns the `n`-th component [`Curve`], or `None` if out of bounds.
    #[inline]
    pub fn geometry_n(&self, n: usize) -> Option<&Curve> {
        self.geometries.get(n)
    }

    /// Returns a mutable reference to the `n`-th component [`Curve`], or `None` if out of bounds.
    #[inline]
    pub fn geometry_n_mut(&mut self, n: usize) -> Option<&mut Curve> {
        self.geometries.get_mut(n)
    }

    /// Returns the number of component curves.
    #[inline]
    pub fn num_geometries(&self) -> usize {
        self.geometries.len()
    }

    /// Releases and returns the component curves, leaving this `MultiCurve` empty.
    pub fn release_geometries(&mut self) -> Vec<Curve> {
        let ret = std::mem::take(&mut self.geometries);
        self.geometry_changed_action();
        ret
    }

    /// Consumes this `MultiCurve` and returns its component curves.
    #[inline]
    pub fn into_geometries(self) -> Vec<Curve> {
        self.geometries
    }

    /// Iterates over component [`Curve`] references.
    #[inline]
    pub fn iter(&self) -> std::slice::Iter<'_, Curve> {
        self.geometries.iter()
    }

    /// Returns `true` if this `MultiCurve` is non-empty and every component curve is closed.
    pub fn is_closed(&self) -> bool {
        if self.is_empty() {
            return false;
        }
        self.geometries.iter().all(Curve::is_closed)
    }

    /// Returns the first non-empty component's first 2D coordinate, or `None` if empty.
    pub fn coordinate(&self) -> Option<CoordinateXY> {
        self.geometries.iter().find_map(Curve::coordinate)
    }

    /// Collects all coordinates of all component curves into a [`CoordinateSequence`].
    pub fn coordinates(&self) -> CoordinateSequence {
        let mut seq =
            CoordinateSequence::with_zm_capacity(self.num_points(), self.has_z(), self.has_m());
        for c in &self.geometries {
            let child = c.coordinates();
            seq.append(&child);
        }
        seq
    }

    /// Returns the total vertex count across all component curves.
    pub fn num_points(&self) -> usize {
        self.geometries.iter().map(Curve::num_points).sum()
    }

    /// Returns `true` if all component curves are empty (or there are none).
    pub fn is_empty(&self) -> bool {
        self.geometries.iter().all(Curve::is_empty)
    }

    /// Returns [`Dimension::L`] (`1`).
    #[inline]
    pub const fn dimension(&self) -> Dimension {
        Dimension::L
    }

    /// Returns `true` iff `d == Dimension::L`.
    #[inline]
    pub const fn has_dimension(&self, d: Dimension) -> bool {
        matches!(d, Dimension::L)
    }

    /// Returns `true` iff `d == Dimension::L`.
    #[inline]
    pub const fn is_dimension_strict(&self, d: Dimension) -> bool {
        matches!(d, Dimension::L)
    }

    /// Returns [`Dimension::False`] if closed, else [`Dimension::P`] (`0`).
    #[inline]
    pub fn boundary_dimension(&self) -> Dimension {
        if self.is_closed() {
            Dimension::False
        } else {
            Dimension::P
        }
    }

    /// Returns the maximum coordinate dimension (`2`, `3`, or `4`) across components (`2` if empty).
    pub fn coordinate_dimension(&self) -> u8 {
        self.geometries
            .iter()
            .map(Curve::coordinate_dimension)
            .fold(2, u8::max)
    }

    /// Returns `true` if any component curve has Z ordinates.
    pub fn has_z(&self) -> bool {
        self.geometries.iter().any(Curve::has_z)
    }

    /// Returns `true` if any component curve has M ordinates.
    pub fn has_m(&self) -> bool {
        self.geometries.iter().any(Curve::has_m)
    }

    /// Returns `true` if any component curve contains circular arc components.
    pub fn has_curved_components(&self) -> bool {
        self.geometries.iter().any(Curve::has_curved_components)
    }

    /// Returns `true` (`MultiCurve` is a curved geometry type).
    #[inline]
    pub const fn has_curved_types(&self) -> bool {
        true
    }

    /// Returns `"MultiCurve"`.
    #[inline]
    pub const fn geometry_type(&self) -> &'static str {
        MULTI_CURVE_TYPE_NAME
    }

    /// Returns [`GeometryTypeId::MultiCurve`].
    #[inline]
    pub const fn geometry_type_id(&self) -> GeometryTypeId {
        GeometryTypeId::MultiCurve
    }

    /// Returns [`GeometrySortIndex::MultiCurve`].
    #[inline]
    pub const fn sort_index(&self) -> GeometrySortIndex {
        GeometrySortIndex::MultiCurve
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

    /// Returns the boundary under the default OGC SFS (Mod-2) rule.
    pub fn boundary(&self) -> Geometry {
        self.boundary_with_rule(BoundaryNodeRule::OGC_SFS)
    }

    /// Returns the boundary under `rule`, matching `BoundaryOp::boundaryMultiCurve`.
    pub fn boundary_with_rule(&self, rule: BoundaryNodeRule) -> Geometry {
        let factory = self.factory();
        if self.is_empty() {
            return Geometry::MultiPoint(factory.create_empty_multi_point());
        }

        let mut endpoint_map: BTreeMap<CoordKey2D, (CoordinateXYZM, i32)> = BTreeMap::new();
        for curve in &self.geometries {
            if curve.num_points() == 0 {
                continue;
            }
            let Some(first_seq) = curve.as_ref().first_sequence() else {
                continue;
            };
            let Some(last_seq) = curve.as_ref().last_sequence() else {
                continue;
            };
            let start = first_seq.get_xyzm(0);
            let end = last_seq.get_xyzm(last_seq.len() - 1);
            endpoint_map
                .entry(start.key_2d())
                .and_modify(|e| e.1 += 1)
                .or_insert((start, 1));
            endpoint_map
                .entry(end.key_2d())
                .and_modify(|e| e.1 += 1)
                .or_insert((end, 1));
        }

        let mut bdy_pts = CoordinateSequence::with_zm(0, self.has_z(), self.has_m());
        for (_, (coord, valence)) in endpoint_map {
            if rule.is_in_boundary(valence) {
                bdy_pts.push(coord);
            }
        }

        if bdy_pts.len() == 1 {
            return Geometry::Point(point_from_seq_at(&bdy_pts, 0, &factory));
        }

        Geometry::MultiPoint(factory.create_multi_point_from_sequence(&bdy_pts))
    }

    /// Returns `0.0`.
    #[inline]
    pub const fn area(&self) -> f64 {
        0.0
    }

    /// Returns the total 2D planar length across all component curves.
    pub fn length(&self) -> f64 {
        self.geometries.iter().map(Curve::length).sum()
    }

    /// Converts this `MultiCurve` into a linearized [`MultiLineString`] according to `params`
    /// (`MultiCurve::getLinearizedImpl`).
    pub fn linearized(&self, params: &CurveToLineParams) -> MultiLineString {
        let lines = self
            .geometries
            .iter()
            .map(|c| c.linearized(params))
            .collect();
        self.factory().create_multi_line_string(lines)
    }

    /// Returns the SRID of this `MultiCurve`.
    #[inline]
    pub const fn srid(&self) -> i32 {
        self.srid
    }

    /// Sets the SRID of this `MultiCurve` and all component curves.
    pub fn set_srid(&mut self, srid: i32) {
        self.srid = srid;
        for c in &mut self.geometries {
            c.set_srid(srid);
        }
    }

    /// Returns the [`PrecisionModel`] associated with this `MultiCurve`.
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        &self.precision_model
    }

    /// Returns a [`GeometryFactory`] matching this `MultiCurve`'s precision model and SRID.
    #[inline]
    pub const fn factory(&self) -> GeometryFactory {
        GeometryFactory::with_precision_and_srid(self.precision_model, self.srid)
    }

    /// Returns a clone adopting `factory`'s precision model and SRID.
    pub(crate) fn with_factory(&self, factory: &GeometryFactory) -> Self {
        let geoms = self
            .geometries
            .iter()
            .map(|c| c.with_factory(factory))
            .collect();
        Self::new(geoms, factory)
    }

    /// Normalizes each component curve and sorts components in descending order.
    pub fn normalize(&mut self) {
        for c in &mut self.geometries {
            c.normalize();
        }
        self.geometries.sort_by(|a, b| b.cmp_geom(a));
    }

    /// Returns a new `MultiCurve` with every component curve reversed
    /// (preserving component order, matching `MultiCurve::reverseImpl`).
    pub fn reverse(&self) -> Self {
        if self.is_empty() {
            return self.clone();
        }
        let reversed = self.geometries.iter().map(Curve::reverse).collect();
        Self {
            geometries: reversed,
            envelope: self.envelope,
            precision_model: self.precision_model,
            srid: self.srid,
        }
    }

    /// Tests 2D structural equality within `tolerance` against another `MultiCurve`.
    pub fn equals_exact(&self, other: &Self, tolerance: f64) -> bool {
        if self.geometries.len() != other.geometries.len() {
            return false;
        }
        self.geometries
            .iter()
            .zip(other.geometries.iter())
            .all(|(a, b)| a.equals_exact(b, tolerance))
    }

    /// Tests strict equality across all active dimensions.
    pub fn equals_identical(&self, other: &Self) -> bool {
        if self.geometries.len() != other.geometries.len() {
            return false;
        }
        if self.envelope != other.envelope {
            return false;
        }
        self.geometries
            .iter()
            .zip(other.geometries.iter())
            .all(|(a, b)| a.equals_identical(b))
    }

    /// Compares this `MultiCurve` against `other` (`-1`, `0`, or `1`).
    pub fn compare_to(&self, other: &Self) -> i32 {
        match self.cmp_geom(other) {
            Ordering::Less => -1,
            Ordering::Equal => 0,
            Ordering::Greater => 1,
        }
    }

    /// Compares this `MultiCurve` against `other` returning a total [`Ordering`].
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
        compare_slice(&self.geometries, &other.geometries, Curve::cmp_geom)
    }

    /// Applies a read-only [`CoordinateFilter`] to all component curves.
    pub fn apply_ro(&self, filter: &mut (impl CoordinateFilter + ?Sized)) {
        for c in &self.geometries {
            if filter.is_done() {
                break;
            }
            c.apply_ro(filter);
        }
    }

    /// Applies a read-write [`CoordinateMutator`] to all component curves and refreshes the envelope.
    pub fn apply_rw(&mut self, filter: &mut (impl CoordinateMutator + ?Sized)) {
        for c in &mut self.geometries {
            if filter.is_done() {
                break;
            }
            c.apply_rw(filter);
        }
        self.geometry_changed_action();
    }

    /// Visits all component curves' [`CoordinateSequence`]s mutably and refreshes the envelope.
    pub fn visit_sequences_mut(&mut self, f: &mut impl FnMut(&mut CoordinateSequence)) {
        for c in &mut self.geometries {
            c.visit_sequences_mut(f);
        }
        self.geometry_changed_action();
    }

    /// Applies a read-only [`CoordinateSequenceFilter`] to all component curves.
    pub fn apply_sequence_ro(&self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        for c in &self.geometries {
            c.apply_sequence_ro(filter);
            if filter.is_done() {
                break;
            }
        }
    }

    /// Applies a read-write [`CoordinateSequenceFilter`] to all component curves.
    pub fn apply_sequence_rw(&mut self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        for c in &mut self.geometries {
            c.apply_sequence_rw(filter);
            if filter.is_done() {
                break;
            }
        }
        if filter.is_geometry_changed() {
            self.geometry_changed();
        }
    }

    /// Recomputes cached state across this collection and all component curves.
    pub fn geometry_changed(&mut self) {
        for c in &mut self.geometries {
            c.geometry_changed();
        }
        self.geometry_changed_action();
    }

    /// Recomputes this collection's cached envelope from its component envelopes.
    pub fn geometry_changed_action(&mut self) {
        let mut env = Envelope::NULL;
        for c in &self.geometries {
            env.expand_to_include_envelope(c.envelope_internal());
        }
        self.envelope = env;
    }
}

impl<'a> IntoIterator for &'a MultiCurve {
    type Item = &'a Curve;
    type IntoIter = std::slice::Iter<'a, Curve>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl IntoIterator for MultiCurve {
    type Item = Curve;
    type IntoIter = std::vec::IntoIter<Curve>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.geometries.into_iter()
    }
}

impl GeometryTypeName for MultiCurve {
    const NAME: &'static str = MULTI_CURVE_TYPE_NAME;
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::constants::MATH_PI;
    use crate::geom::circular_string::CircularString;
    use crate::geom::line_string::LineString;

    #[test]
    fn multi_curve_boundary_linearize_and_properties() {
        let gf = GeometryFactory::new();

        let ls = LineString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
            ]),
            &gf,
        )
        .unwrap();
        let cs = CircularString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(2.0, 1.0),
                CoordinateXY::new(3.0, 0.0),
            ]),
            &gf,
        )
        .unwrap();

        let mc = MultiCurve::new(vec![ls.into(), cs.into()], &gf);
        assert!(!mc.is_closed());
        assert!(mc.has_curved_components());
        assert!(mc.has_curved_types());
        assert!((mc.length() - (1.0 + MATH_PI)).abs() < 1e-12);
        assert_eq!(
            mc.envelope_internal(),
            &Envelope::from_xy(0.0, 3.0, 0.0, 1.0)
        );

        // Mod-2 boundary cancels shared endpoint (1,0), leaving {(0,0), (3,0)}
        let bdy = mc.boundary();
        let mp = bdy.as_multi_point().unwrap();
        assert_eq!(mp.num_geometries(), 2);
        assert_eq!(mp.coordinate_n(0), Some(CoordinateXY::new(0.0, 0.0)));
        assert_eq!(mp.coordinate_n(1), Some(CoordinateXY::new(3.0, 0.0)));

        // Linearize produces a MultiLineString with 2 LineStrings
        let mls = mc.linearized(&CurveToLineParams::from_step_size_degrees(90.0).unwrap());
        assert_eq!(mls.num_geometries(), 2);
        assert_eq!(mls.geometry_n(0).unwrap().num_points(), 2);
        assert_eq!(mls.geometry_n(1).unwrap().num_points(), 3);

        // Reject Point in from_geometries
        let pt = gf.create_point_xy(CoordinateXY::new(0.0, 0.0));
        assert!(MultiCurve::from_geometries(vec![pt.into()], &gf).is_err());
    }
}
