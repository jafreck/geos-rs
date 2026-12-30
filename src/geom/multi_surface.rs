//! 2-dimensional collection of surfaces (`geos::geom::MultiSurface`) matching GEOS 3.15.1
//! (`include/geos/geom/MultiSurface.h` and `src/geom/MultiSurface.cpp`).

use std::cmp::Ordering;

use crate::core::{
    CoordinateFilter, CoordinateMutator, CoordinateSequence, CoordinateSequenceFilter,
    CoordinateXY, CurveToLineParams, Dimension, Envelope, GeosError, GeosResult, PrecisionModel,
};

use crate::geom::collection::{compare_slice, MultiPolygon};
use crate::geom::curve::Curve;
use crate::geom::factory::GeometryFactory;
use crate::geom::geometry::{Geometry, GeometrySortIndex, GeometryTypeId};
use crate::geom::surface::Surface;
use crate::geom::type_name::{GeometryTypeName, MULTI_SURFACE_TYPE_NAME};

/// A 2-dimensional collection of [`Surface`] geometries (`Polygon` and/or `CurvePolygon`).
#[derive(Debug, Clone)]
pub struct MultiSurface {
    geometries: Vec<Surface>,
    envelope: Envelope,
    precision_model: PrecisionModel,
    srid: i32,
}

impl MultiSurface {
    /// Constructs a `MultiSurface` from a vector of [`Surface`]s, assigning `factory`'s SRID
    /// to all elements (matching GEOS `GeometryCollection` constructor semantics).
    pub fn new(mut geometries: Vec<Surface>, factory: &GeometryFactory) -> Self {
        let srid = factory.srid();
        let mut envelope = Envelope::NULL;
        for s in &mut geometries {
            s.set_srid(srid);
            envelope.expand_to_include_envelope(s.envelope_internal());
        }
        Self {
            geometries,
            envelope,
            precision_model: *factory.precision_model(),
            srid,
        }
    }

    /// Constructs a `MultiSurface` from heterogeneous [`Geometry`] elements, returning
    /// [`GeosError::IllegalArgument`] if any element is not a [`Surface`].
    pub fn from_geometries(geoms: Vec<Geometry>, factory: &GeometryFactory) -> GeosResult<Self> {
        let mut surfaces = Vec::with_capacity(geoms.len());
        for geom in geoms {
            match Surface::try_from(geom) {
                Ok(s) => surfaces.push(s),
                Err(_) => {
                    return Err(GeosError::illegal_argument(
                        "All elements of MultiSurface must be a Surface",
                    ));
                }
            }
        }
        Ok(Self::new(surfaces, factory))
    }

    /// Constructs an empty `MultiSurface`.
    pub fn empty(factory: &GeometryFactory) -> Self {
        Self::new(Vec::new(), factory)
    }

    /// Returns the slice of component [`Surface`]s.
    #[inline]
    pub fn geometries(&self) -> &[Surface] {
        &self.geometries
    }

    /// Returns the `n`-th component [`Surface`], or `None` if out of bounds.
    #[inline]
    pub fn geometry_n(&self, n: usize) -> Option<&Surface> {
        self.geometries.get(n)
    }

    /// Returns a mutable reference to the `n`-th component [`Surface`], or `None` if out of bounds.
    #[inline]
    pub fn geometry_n_mut(&mut self, n: usize) -> Option<&mut Surface> {
        self.geometries.get_mut(n)
    }

    /// Returns the number of component surfaces.
    #[inline]
    pub fn num_geometries(&self) -> usize {
        self.geometries.len()
    }

    /// Releases and returns the component surfaces, leaving this `MultiSurface` empty.
    pub fn release_geometries(&mut self) -> Vec<Surface> {
        let ret = std::mem::take(&mut self.geometries);
        self.geometry_changed_action();
        ret
    }

    /// Consumes this `MultiSurface` and returns its component surfaces.
    #[inline]
    pub fn into_geometries(self) -> Vec<Surface> {
        self.geometries
    }

    /// Iterates over component [`Surface`] references.
    #[inline]
    pub fn iter(&self) -> std::slice::Iter<'_, Surface> {
        self.geometries.iter()
    }

    /// Returns the first non-empty component's first 2D coordinate, or `None` if empty.
    pub fn coordinate(&self) -> Option<CoordinateXY> {
        self.geometries.iter().find_map(Surface::coordinate)
    }

    /// Collects all coordinates of all component surfaces into a [`CoordinateSequence`].
    pub fn coordinates(&self) -> CoordinateSequence {
        let mut seq =
            CoordinateSequence::with_zm_capacity(self.num_points(), self.has_z(), self.has_m());
        for s in &self.geometries {
            if !s.is_empty() {
                let child = s.coordinates();
                seq.append(&child);
            }
        }
        seq
    }

    /// Returns the total vertex count across all component surfaces.
    pub fn num_points(&self) -> usize {
        self.geometries.iter().map(Surface::num_points).sum()
    }

    /// Returns `true` if all component surfaces are empty (or there are none).
    pub fn is_empty(&self) -> bool {
        self.geometries.iter().all(Surface::is_empty)
    }

    /// Returns [`Dimension::A`] (`2`).
    #[inline]
    pub const fn dimension(&self) -> Dimension {
        Dimension::A
    }

    /// Returns `true` iff `d == Dimension::A`.
    #[inline]
    pub const fn has_dimension(&self, d: Dimension) -> bool {
        matches!(d, Dimension::A)
    }

    /// Returns `true` iff `d == Dimension::A`.
    #[inline]
    pub const fn is_dimension_strict(&self, d: Dimension) -> bool {
        matches!(d, Dimension::A)
    }

    /// Returns [`Dimension::L`] (`1`).
    #[inline]
    pub const fn boundary_dimension(&self) -> Dimension {
        Dimension::L
    }

    /// Returns the maximum coordinate dimension (`2`, `3`, or `4`) across components (`2` if empty).
    pub fn coordinate_dimension(&self) -> u8 {
        self.geometries
            .iter()
            .map(Surface::coordinate_dimension)
            .fold(2, u8::max)
    }

    /// Returns `true` if any component surface has Z ordinates.
    pub fn has_z(&self) -> bool {
        self.geometries.iter().any(Surface::has_z)
    }

    /// Returns `true` if any component surface has M ordinates.
    pub fn has_m(&self) -> bool {
        self.geometries.iter().any(Surface::has_m)
    }

    /// Returns `true` if any component surface contains circular arc components.
    pub fn has_curved_components(&self) -> bool {
        self.geometries.iter().any(Surface::has_curved_components)
    }

    /// Returns `true` (`MultiSurface` is a curved geometry type).
    #[inline]
    pub const fn has_curved_types(&self) -> bool {
        true
    }

    /// Returns `"MultiSurface"`.
    #[inline]
    pub const fn geometry_type(&self) -> &'static str {
        MULTI_SURFACE_TYPE_NAME
    }

    /// Returns [`GeometryTypeId::MultiSurface`].
    #[inline]
    pub const fn geometry_type_id(&self) -> GeometryTypeId {
        GeometryTypeId::MultiSurface
    }

    /// Returns [`GeometrySortIndex::MultiSurface`].
    #[inline]
    pub const fn sort_index(&self) -> GeometrySortIndex {
        GeometrySortIndex::MultiSurface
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

    /// Returns the boundary: a `MultiCurve` containing all exterior and interior boundary curves
    /// of every non-empty component surface (`MultiSurface::getBoundary`).
    pub fn boundary(&self) -> Geometry {
        let factory = self.factory();
        if self.is_empty() {
            return Geometry::MultiCurve(factory.create_empty_multi_curve());
        }
        let mut all_rings: Vec<Curve> = Vec::new();
        for surface in &self.geometries {
            match surface.boundary() {
                Geometry::LineString(ls) => all_rings.push(Curve::LineString(ls)),
                Geometry::LinearRing(lr) => all_rings.push(Curve::LinearRing(lr)),
                Geometry::CircularString(cs) => all_rings.push(Curve::CircularString(cs)),
                Geometry::CompoundCurve(cc) => all_rings.push(Curve::CompoundCurve(cc)),
                Geometry::MultiLineString(mls) => {
                    for ls in mls.into_geometries() {
                        all_rings.push(Curve::LineString(ls));
                    }
                }
                Geometry::MultiCurve(mc) => {
                    all_rings.extend(mc.into_geometries());
                }
                _ => {}
            }
        }
        Geometry::MultiCurve(factory.create_multi_curve(all_rings))
    }

    /// Returns the total 2D planar area across all component surfaces.
    pub fn area(&self) -> f64 {
        self.geometries.iter().map(Surface::area).sum()
    }

    /// Returns the total 2D planar perimeter across all component surfaces.
    pub fn length(&self) -> f64 {
        self.geometries.iter().map(Surface::length).sum()
    }

    /// Converts this `MultiSurface` into a linearized [`MultiPolygon`] according to `params`
    /// (`MultiSurface::getLinearizedImpl`).
    pub fn linearized(&self, params: &CurveToLineParams) -> GeosResult<MultiPolygon> {
        let mut polys = Vec::with_capacity(self.geometries.len());
        for s in &self.geometries {
            polys.push(s.linearized(params)?);
        }
        Ok(self.factory().create_multi_polygon(polys))
    }

    /// Returns the SRID of this `MultiSurface`.
    #[inline]
    pub const fn srid(&self) -> i32 {
        self.srid
    }

    /// Sets the SRID of this `MultiSurface` and all component surfaces.
    pub fn set_srid(&mut self, srid: i32) {
        self.srid = srid;
        for s in &mut self.geometries {
            s.set_srid(srid);
        }
    }

    /// Returns the [`PrecisionModel`] associated with this `MultiSurface`.
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        &self.precision_model
    }

    /// Returns a [`GeometryFactory`] matching this `MultiSurface`'s precision model and SRID.
    #[inline]
    pub const fn factory(&self) -> GeometryFactory {
        GeometryFactory::with_precision_and_srid(self.precision_model, self.srid)
    }

    /// Returns a clone adopting `factory`'s precision model and SRID.
    pub(crate) fn with_factory(&self, factory: &GeometryFactory) -> Self {
        let geoms = self
            .geometries
            .iter()
            .map(|s| s.with_factory(factory))
            .collect();
        Self::new(geoms, factory)
    }

    /// Normalizes each component surface and sorts components in descending order.
    pub fn normalize(&mut self) {
        for s in &mut self.geometries {
            s.normalize();
        }
        self.geometries.sort_by(|a, b| b.cmp_geom(a));
    }

    /// Returns a new `MultiSurface` with every component surface reversed
    /// (preserving component order, matching `MultiSurface::reverseImpl`).
    pub fn reverse(&self) -> Self {
        if self.is_empty() {
            return self.clone();
        }
        let reversed = self.geometries.iter().map(Surface::reverse).collect();
        Self {
            geometries: reversed,
            envelope: self.envelope,
            precision_model: self.precision_model,
            srid: self.srid,
        }
    }

    /// Tests 2D structural equality within `tolerance` against another `MultiSurface`.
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

    /// Compares this `MultiSurface` against `other` (`-1`, `0`, or `1`).
    pub fn compare_to(&self, other: &Self) -> i32 {
        match self.cmp_geom(other) {
            Ordering::Less => -1,
            Ordering::Equal => 0,
            Ordering::Greater => 1,
        }
    }

    /// Compares this `MultiSurface` against `other` returning a total [`Ordering`].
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
        compare_slice(&self.geometries, &other.geometries, Surface::cmp_geom)
    }

    /// Applies a read-only [`CoordinateFilter`] to all component surfaces.
    pub fn apply_ro(&self, filter: &mut (impl CoordinateFilter + ?Sized)) {
        for s in &self.geometries {
            if filter.is_done() {
                break;
            }
            s.apply_ro(filter);
        }
    }

    /// Applies a read-write [`CoordinateMutator`] to all component surfaces and refreshes the envelope.
    pub fn apply_rw(&mut self, filter: &mut (impl CoordinateMutator + ?Sized)) {
        for s in &mut self.geometries {
            if filter.is_done() {
                break;
            }
            s.apply_rw(filter);
        }
        self.geometry_changed_action();
    }

    /// Visits all component surfaces' [`CoordinateSequence`]s mutably and refreshes the envelope.
    pub fn visit_sequences_mut(&mut self, f: &mut impl FnMut(&mut CoordinateSequence)) {
        for s in &mut self.geometries {
            s.visit_sequences_mut(f);
        }
        self.geometry_changed_action();
    }

    /// Applies a read-only [`CoordinateSequenceFilter`] to all component surfaces.
    pub fn apply_sequence_ro(&self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        for s in &self.geometries {
            s.apply_sequence_ro(filter);
            if filter.is_done() {
                break;
            }
        }
    }

    /// Applies a read-write [`CoordinateSequenceFilter`] to all component surfaces.
    pub fn apply_sequence_rw(&mut self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        for s in &mut self.geometries {
            s.apply_sequence_rw(filter);
            if filter.is_done() {
                break;
            }
        }
        if filter.is_geometry_changed() {
            self.geometry_changed();
        }
    }

    /// Recomputes cached state across this collection and all component surfaces.
    pub fn geometry_changed(&mut self) {
        for s in &mut self.geometries {
            s.geometry_changed();
        }
        self.geometry_changed_action();
    }

    /// Recomputes this collection's cached envelope from its component envelopes.
    pub fn geometry_changed_action(&mut self) {
        let mut env = Envelope::NULL;
        for s in &self.geometries {
            env.expand_to_include_envelope(s.envelope_internal());
        }
        self.envelope = env;
    }
}

impl<'a> IntoIterator for &'a MultiSurface {
    type Item = &'a Surface;
    type IntoIter = std::slice::Iter<'a, Surface>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl IntoIterator for MultiSurface {
    type Item = Surface;
    type IntoIter = std::vec::IntoIter<Surface>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.geometries.into_iter()
    }
}

impl GeometryTypeName for MultiSurface {
    const NAME: &'static str = MULTI_SURFACE_TYPE_NAME;
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::constants::MATH_PI;
    use crate::geom::circular_string::CircularString;
    use crate::geom::curve_polygon::CurvePolygon;

    #[test]
    fn multi_surface_area_boundary_linearize_and_validation() {
        let gf = GeometryFactory::new();

        // Unit square Polygon + unit disk CurvePolygon
        let square = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(0.0, 2.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let disk_ring = CircularString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(12.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]),
            &gf,
        )
        .unwrap();
        let disk = CurvePolygon::from_shell(disk_ring.into(), &gf).unwrap();

        let ms = MultiSurface::new(vec![square.into(), disk.into()], &gf);
        assert!(ms.has_curved_components());
        assert!(ms.has_curved_types());
        assert!((ms.area() - (4.0 + MATH_PI)).abs() < 1e-11);
        assert!((ms.length() - (8.0 + 2.0 * MATH_PI)).abs() < 1e-11);
        assert_eq!(
            ms.envelope_internal(),
            &Envelope::from_xy(0.0, 12.0, -1.0, 2.0)
        );

        let bdy = ms.boundary();
        assert_eq!(bdy.geometry_type_id(), GeometryTypeId::MultiCurve);
        assert_eq!(bdy.num_geometries(), 2);

        let mp = ms
            .linearized(&CurveToLineParams::from_step_size_degrees(15.0).unwrap())
            .unwrap();
        assert_eq!(mp.num_geometries(), 2);
        assert!((mp.area() - (4.0 + MATH_PI)).abs() < 0.05);

        // Reject LineString in from_geometries
        let ls = gf.create_empty_line_string(false, false);
        assert!(MultiSurface::from_geometries(vec![ls.into()], &gf).is_err());
    }
}
