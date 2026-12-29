//! 2-dimensional curved polygon (`geos::geom::CurvePolygon`) matching GEOS 3.15.1
//! (`include/geos/geom/CurvePolygon.h`, `src/geom/CurvePolygon.cpp`, `src/geom/Surface.cpp`).

use std::cmp::Ordering;
use std::sync::Arc;

use crate::core::{
    CoordinateFilter, CoordinateMutator, CoordinateSequence, CoordinateSequenceFilter,
    CoordinateXY, CurveToLineParams, Dimension, Envelope, GeosError, GeosResult, PrecisionModel,
};

use crate::geom::curve::{closed_curve_area, Curve};
use crate::geom::factory::GeometryFactory;
use crate::geom::geometry::{Geometry, GeometrySortIndex, GeometryTypeId};
use crate::geom::linear_ring::LinearRing;
use crate::geom::polygon::Polygon;
use crate::geom::surface::SurfaceImpl;
use crate::geom::type_name::{GeometryTypeName, CURVE_POLYGON_TYPE_NAME};

/// A 2-dimensional surface bounded by a closed exterior [`Curve`] shell and zero or more
/// closed interior [`Curve`] holes.
#[derive(Debug, Clone)]
pub struct CurvePolygon {
    rings: SurfaceImpl<Curve>,
    precision_model: PrecisionModel,
    srid: i32,
}

impl CurvePolygon {
    /// Constructs a `CurvePolygon` from an exterior shell and interior holes.
    ///
    /// Returns [`GeosError::IllegalArgument`] if:
    /// - a non-empty shell is not closed,
    /// - the shell is empty while any hole is non-empty, or
    /// - any hole is not closed.
    pub fn new(shell: Curve, holes: Vec<Curve>, factory: &GeometryFactory) -> GeosResult<Self> {
        Self::validate_rings(&shell, &holes)?;
        Ok(Self {
            rings: SurfaceImpl::new(shell, holes),
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        })
    }

    /// Constructs a `CurvePolygon` with an exterior shell and no holes.
    pub fn from_shell(shell: Curve, factory: &GeometryFactory) -> GeosResult<Self> {
        Self::new(shell, Vec::new(), factory)
    }

    /// Constructs an empty `CurvePolygon` with explicit `(has_z, has_m)` flags
    /// (backed by an empty [`LinearRing`] shell, matching `GeometryFactory::createCurvePolygon`).
    pub fn empty(has_z: bool, has_m: bool, factory: &GeometryFactory) -> Self {
        let shell = Curve::LinearRing(LinearRing::empty(has_z, has_m, factory));
        Self {
            rings: SurfaceImpl::from_shell(shell),
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        }
    }

    /// Constructs an empty `CurvePolygon` with the given coordinate dimension (`0`, `2`, `3`, or `4`).
    pub fn empty_with_dim(coord_dim: usize, factory: &GeometryFactory) -> GeosResult<Self> {
        let shell = Curve::LinearRing(LinearRing::empty_with_dim(coord_dim, factory)?);
        Ok(Self {
            rings: SurfaceImpl::from_shell(shell),
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        })
    }

    fn validate_rings(shell: &Curve, holes: &[Curve]) -> GeosResult<()> {
        let shell_is_empty = shell.is_empty();
        if !shell_is_empty && !shell.is_closed() {
            return Err(GeosError::illegal_argument("Exterior ring is not closed"));
        }
        for hole in holes {
            if shell_is_empty && !hole.is_empty() {
                return Err(GeosError::illegal_argument(
                    "shell is empty but holes are not",
                ));
            }
            if !hole.is_closed() {
                return Err(GeosError::illegal_argument("Hole is not closed"));
            }
        }
        Ok(())
    }

    /// Returns a reference to the exterior ring (shell).
    #[inline]
    pub const fn exterior_ring(&self) -> &Curve {
        self.rings.exterior_ring()
    }

    /// Returns a mutable reference to the exterior ring (shell).
    #[inline]
    pub fn exterior_ring_mut(&mut self) -> &mut Curve {
        self.rings.exterior_ring_mut()
    }

    /// Returns the number of interior rings (holes).
    #[inline]
    pub fn num_interior_rings(&self) -> usize {
        self.rings.num_interior_rings()
    }

    /// Returns a reference to the `n`-th interior ring, or `None` if out of bounds.
    #[inline]
    pub fn interior_ring_n(&self, n: usize) -> Option<&Curve> {
        self.rings.interior_ring_n(n)
    }

    /// Returns a mutable reference to the `n`-th interior ring, or `None` if out of bounds.
    #[inline]
    pub fn interior_ring_n_mut(&mut self, n: usize) -> Option<&mut Curve> {
        self.rings.interior_ring_n_mut(n)
    }

    /// Returns the slice of all interior rings (holes).
    #[inline]
    pub fn interior_rings(&self) -> &[Curve] {
        self.rings.interior_rings()
    }

    /// Returns a mutable slice of all interior rings (holes).
    #[inline]
    pub fn interior_rings_mut(&mut self) -> &mut [Curve] {
        self.rings.interior_rings_mut()
    }

    /// Consumes this `CurvePolygon` and returns `(shell, holes)`.
    #[inline]
    pub fn into_rings(self) -> (Curve, Vec<Curve>) {
        self.rings.into_rings()
    }

    /// Returns all coordinates of this curve polygon (shell followed by holes).
    pub fn coordinates(&self) -> CoordinateSequence {
        if self.is_empty() {
            return CoordinateSequence::with_zm(0, self.has_z(), self.has_m());
        }
        let mut seq =
            CoordinateSequence::with_zm_capacity(self.num_points(), self.has_z(), self.has_m());
        let shell_coords = self.exterior_ring().coordinates();
        seq.append(&shell_coords);
        for hole in self.interior_rings() {
            if let Some(simple) = hole.as_simple_curve() {
                seq.append(simple.coordinates_ro());
            } else {
                let hole_coords = hole.coordinates();
                seq.append(&hole_coords);
            }
        }
        seq
    }

    /// Returns the first 2D coordinate of the exterior ring, or `None` if empty.
    #[inline]
    pub fn coordinate(&self) -> Option<CoordinateXY> {
        self.exterior_ring().coordinate()
    }

    /// Returns the total vertex count across the shell and all holes.
    pub fn num_points(&self) -> usize {
        let mut n = self.exterior_ring().num_points();
        for hole in self.interior_rings() {
            n += hole.num_points();
        }
        n
    }

    /// Returns `true` if the exterior ring is empty.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.exterior_ring().is_empty()
    }

    /// Returns [`Dimension::A`] (`2`).
    #[inline]
    pub const fn dimension(&self) -> Dimension {
        Dimension::A
    }

    /// Returns [`Dimension::L`] (`1`).
    #[inline]
    pub const fn boundary_dimension(&self) -> Dimension {
        Dimension::L
    }

    /// Returns the maximum coordinate dimension (`2`, `3`, or `4`) across shell and holes.
    pub fn coordinate_dimension(&self) -> u8 {
        let mut dim = 2u8.max(self.exterior_ring().coordinate_dimension());
        for hole in self.interior_rings() {
            dim = dim.max(hole.coordinate_dimension());
        }
        dim
    }

    /// Returns `true` if the shell or any hole stores Z ordinates.
    pub fn has_z(&self) -> bool {
        self.exterior_ring().has_z() || self.interior_rings().iter().any(Curve::has_z)
    }

    /// Returns `true` if the shell or any hole stores M ordinates.
    pub fn has_m(&self) -> bool {
        self.exterior_ring().has_m() || self.interior_rings().iter().any(Curve::has_m)
    }

    /// Returns `true` if the shell or any hole contains circular arc components.
    pub fn has_curved_components(&self) -> bool {
        self.exterior_ring().has_curved_components()
            || self
                .interior_rings()
                .iter()
                .any(Curve::has_curved_components)
    }

    /// Returns `true` (`CurvePolygon` is a curved geometry type).
    #[inline]
    pub const fn has_curved_types(&self) -> bool {
        true
    }

    /// Returns `"CurvePolygon"`.
    #[inline]
    pub const fn geometry_type(&self) -> &'static str {
        CURVE_POLYGON_TYPE_NAME
    }

    /// Returns [`GeometryTypeId::CurvePolygon`].
    #[inline]
    pub const fn geometry_type_id(&self) -> GeometryTypeId {
        GeometryTypeId::CurvePolygon
    }

    /// Returns [`GeometrySortIndex::CurvePolygon`].
    #[inline]
    pub const fn sort_index(&self) -> GeometrySortIndex {
        GeometrySortIndex::CurvePolygon
    }

    /// Returns the cached bounding [`Envelope`] of the exterior ring (null if empty).
    #[inline]
    pub const fn envelope_internal(&self) -> &Envelope {
        self.exterior_ring().envelope_internal()
    }

    /// Returns the bounding box as a [`Geometry`].
    pub fn envelope(&self) -> Geometry {
        self.factory().to_geometry(self.envelope_internal())
    }

    /// Returns the exact 2D planar area of this `CurvePolygon`
    /// (exterior curve area minus interior hole areas, matching `CurvePolygon::getArea`).
    pub fn area(&self) -> f64 {
        if self.is_empty() {
            return 0.0;
        }
        let mut sum = closed_curve_area(self.exterior_ring().as_ref()).unwrap_or(0.0);
        for hole in self.interior_rings() {
            if !hole.is_empty() {
                sum -= closed_curve_area(hole.as_ref()).unwrap_or(0.0);
            }
        }
        sum
    }

    /// Returns the exact 2D planar perimeter (sum of shell and hole lengths).
    pub fn length(&self) -> f64 {
        let mut len = self.exterior_ring().length();
        for hole in self.interior_rings() {
            len += hole.length();
        }
        len
    }

    /// Returns the boundary of this `CurvePolygon` (`CurvePolygon::getBoundary`):
    /// - empty `MultiCurve` if empty,
    /// - single boundary curve (`LinearRing` converted to `LineString`) if there are no holes, or
    /// - `MultiCurve` containing the shell and all holes (`LinearRing`s converted to `LineString`s).
    pub fn boundary(&self) -> Geometry {
        let factory = self.factory();
        if self.is_empty() {
            return Geometry::MultiCurve(factory.create_empty_multi_curve());
        }
        if self.interior_rings().is_empty() {
            return ring_for_boundary(self.exterior_ring(), &factory).into();
        }
        let mut rings = Vec::with_capacity(self.num_interior_rings() + 1);
        rings.push(ring_for_boundary(self.exterior_ring(), &factory));
        for hole in self.interior_rings() {
            rings.push(ring_for_boundary(hole, &factory));
        }
        Geometry::MultiCurve(factory.create_multi_curve(rings))
    }

    /// Converts this `CurvePolygon` into a linearized [`Polygon`] according to `params`
    /// (`CurvePolygon::getLinearizedImpl`).
    pub fn linearized(&self, params: &CurveToLineParams) -> GeosResult<Polygon> {
        let factory = self.factory();
        let lin_shell_ls = self.exterior_ring().linearized(params);
        let lin_shell =
            factory.create_linear_ring_shared(Arc::clone(lin_shell_ls.shared_coordinates()))?;

        if self.interior_rings().is_empty() {
            return factory.create_polygon_shell(lin_shell);
        }

        let mut lin_holes = Vec::with_capacity(self.num_interior_rings());
        for hole in self.interior_rings() {
            let lin_hole_ls = hole.linearized(params);
            lin_holes.push(
                factory.create_linear_ring_shared(Arc::clone(lin_hole_ls.shared_coordinates()))?,
            );
        }
        factory.create_polygon(lin_shell, lin_holes)
    }

    /// Returns the SRID of this curve polygon.
    #[inline]
    pub const fn srid(&self) -> i32 {
        self.srid
    }

    /// Sets the SRID of this curve polygon.
    #[inline]
    pub fn set_srid(&mut self, srid: i32) {
        self.srid = srid;
    }

    /// Returns the [`PrecisionModel`] associated with this curve polygon.
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        &self.precision_model
    }

    /// Returns a [`GeometryFactory`] matching this curve polygon's precision model and SRID.
    #[inline]
    pub const fn factory(&self) -> GeometryFactory {
        GeometryFactory::with_precision_and_srid(self.precision_model, self.srid)
    }

    /// Returns a clone adopting `factory`'s precision model and SRID.
    pub(crate) fn with_factory(&self, factory: &GeometryFactory) -> Self {
        let shell = self.exterior_ring().with_factory(factory);
        let holes = self
            .interior_rings()
            .iter()
            .map(|h| h.with_factory(factory))
            .collect();
        Self {
            rings: SurfaceImpl::new(shell, holes),
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        }
    }

    /// Normalizes this `CurvePolygon` in place, matching GEOS 3.15.1 `CurvePolygon::normalize()`:
    /// - exterior ring normalized (CW, starting at lexicographically smallest endpoint),
    /// - each interior ring normalized then reversed (CCW, starting at smallest endpoint),
    /// - interior rings sorted descending (`a.compare_to(b) > 0`).
    pub fn normalize(&mut self) {
        self.rings.exterior_ring_mut().normalize();
        for hole in self.rings.interior_rings_mut() {
            hole.normalize();
            *hole = hole.reverse();
        }
        self.rings
            .interior_rings_mut()
            .sort_by(|a, b| b.cmp_geom(a));
    }

    /// Returns a new `CurvePolygon` with its shell and every hole reversed.
    pub fn reverse(&self) -> Self {
        let rev_shell = self.exterior_ring().reverse();
        let rev_holes = self.interior_rings().iter().map(Curve::reverse).collect();
        Self {
            rings: SurfaceImpl::new(rev_shell, rev_holes),
            precision_model: self.precision_model,
            srid: self.srid,
        }
    }

    /// Tests 2D structural equality within `tolerance` against another `CurvePolygon`.
    pub fn equals_exact(&self, other: &Self, tolerance: f64) -> bool {
        if !self
            .exterior_ring()
            .equals_exact(other.exterior_ring(), tolerance)
        {
            return false;
        }
        if self.num_interior_rings() != other.num_interior_rings() {
            return false;
        }
        self.interior_rings()
            .iter()
            .zip(other.interior_rings().iter())
            .all(|(h1, h2)| h1.equals_exact(h2, tolerance))
    }

    /// Tests strict equality across all active dimensions.
    pub fn equals_identical(&self, other: &Self) -> bool {
        if self.num_interior_rings() != other.num_interior_rings() {
            return false;
        }
        if !self.exterior_ring().equals_identical(other.exterior_ring()) {
            return false;
        }
        self.interior_rings()
            .iter()
            .zip(other.interior_rings().iter())
            .all(|(h1, h2)| h1.equals_identical(h2))
    }

    /// Compares this curve polygon against `other` (`-1`, `0`, or `1`), matching `Surface::compareToSameClass`.
    pub fn compare_to(&self, other: &Self) -> i32 {
        match self.cmp_geom(other) {
            Ordering::Less => -1,
            Ordering::Equal => 0,
            Ordering::Greater => 1,
        }
    }

    /// Compares this curve polygon against `other` returning a total [`Ordering`].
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
        match self.exterior_ring().cmp_geom(other.exterior_ring()) {
            Ordering::Equal => {}
            ord => return ord,
        }
        match self.num_interior_rings().cmp(&other.num_interior_rings()) {
            Ordering::Equal => {}
            ord => return ord,
        }
        for (h1, h2) in self
            .interior_rings()
            .iter()
            .zip(other.interior_rings().iter())
        {
            match h1.cmp_geom(h2) {
                Ordering::Equal => {}
                ord => return ord,
            }
        }
        Ordering::Equal
    }

    /// Applies a read-only [`CoordinateFilter`] to shell and all holes.
    pub fn apply_ro(&self, filter: &mut (impl CoordinateFilter + ?Sized)) {
        self.exterior_ring().apply_ro(filter);
        for hole in self.interior_rings() {
            if filter.is_done() {
                break;
            }
            hole.apply_ro(filter);
        }
    }

    /// Applies a read-write [`CoordinateMutator`] to shell and all holes.
    pub fn apply_rw(&mut self, filter: &mut (impl CoordinateMutator + ?Sized)) {
        self.rings.exterior_ring_mut().apply_rw(filter);
        for hole in self.rings.interior_rings_mut() {
            if filter.is_done() {
                break;
            }
            hole.apply_rw(filter);
        }
    }

    /// Visits shell and all holes' underlying [`CoordinateSequence`]s mutably.
    pub fn visit_sequences_mut(&mut self, f: &mut impl FnMut(&mut CoordinateSequence)) {
        self.rings.exterior_ring_mut().visit_sequences_mut(f);
        for hole in self.rings.interior_rings_mut() {
            hole.visit_sequences_mut(f);
        }
    }

    /// Applies a read-only [`CoordinateSequenceFilter`] to shell and all holes.
    pub fn apply_sequence_ro(&self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        self.exterior_ring().apply_sequence_ro(filter);
        for hole in self.interior_rings() {
            if filter.is_done() {
                break;
            }
            hole.apply_sequence_ro(filter);
        }
    }

    /// Applies a read-write [`CoordinateSequenceFilter`] to shell and all holes.
    pub fn apply_sequence_rw(&mut self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        self.rings.exterior_ring_mut().apply_sequence_rw(filter);
        for hole in self.rings.interior_rings_mut() {
            if filter.is_done() {
                break;
            }
            hole.apply_sequence_rw(filter);
        }
        if filter.is_geometry_changed() {
            self.geometry_changed();
        }
    }

    /// Refreshes cached envelopes on shell and all holes.
    pub fn geometry_changed(&mut self) {
        self.rings.exterior_ring_mut().geometry_changed();
        for hole in self.rings.interior_rings_mut() {
            hole.geometry_changed();
        }
    }
}

impl GeometryTypeName for CurvePolygon {
    const NAME: &'static str = CURVE_POLYGON_TYPE_NAME;
}

/// Converts a boundary ring for `CurvePolygon::getBoundary` (`LinearRing` -> `LineString`,
/// all other curves cloned as-is).
fn ring_for_boundary(ring: &Curve, factory: &GeometryFactory) -> Curve {
    match ring {
        Curve::LinearRing(lr) => Curve::LineString(lr.to_line_string().with_factory(factory)),
        other => other.with_factory(factory),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::constants::MATH_PI;
    use crate::geom::circular_string::CircularString;

    #[test]
    fn curve_polygon_area_perimeter_boundary_linearize_and_normalize() {
        let gf = GeometryFactory::new();

        // Empty curve polygon
        let empty = CurvePolygon::empty(false, false, &gf);
        assert!(empty.is_empty());
        assert_eq!(empty.area(), 0.0);
        assert_eq!(empty.length(), 0.0);
        assert!(!empty.has_curved_components());
        assert!(empty.has_curved_types());
        let empty_bdy = empty.boundary();
        assert_eq!(empty_bdy.geometry_type_id(), GeometryTypeId::MultiCurve);
        assert!(empty_bdy.is_empty());

        // Annulus: outer circle radius 2 (centered at (0,0)), inner circular hole radius 1
        let outer = CircularString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(0.0, 2.0),
                CoordinateXY::new(-2.0, 0.0),
                CoordinateXY::new(0.0, -2.0),
                CoordinateXY::new(2.0, 0.0),
            ]),
            &gf,
        )
        .unwrap();
        let inner = CircularString::from_sequence(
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

        let mut cp = CurvePolygon::new(outer.into(), vec![inner.into()], &gf).unwrap();
        assert!(cp.has_curved_components());
        assert!((cp.area() - 3.0 * MATH_PI).abs() < 1e-11);
        assert!((cp.length() - 6.0 * MATH_PI).abs() < 1e-11);
        assert_eq!(
            cp.envelope_internal(),
            &Envelope::from_xy(-2.0, 2.0, -2.0, 2.0)
        );

        // Boundary with 1 hole is MultiCurve of 2 curves
        let bdy = cp.boundary();
        assert_eq!(bdy.geometry_type_id(), GeometryTypeId::MultiCurve);
        assert_eq!(bdy.num_geometries(), 2);

        // Linearize produces a valid Polygon with 1 hole approximating 3*PI area
        let params = CurveToLineParams::from_step_size_degrees(10.0).unwrap();
        let poly = cp.linearized(&params).unwrap();
        assert_eq!(poly.num_interior_rings(), 1);
        assert!((poly.area() - 3.0 * MATH_PI).abs() < 0.05);

        // Normalize: outer CW starting at (-2, 0), inner CCW starting at (-1, 0)
        cp.normalize();
        assert_eq!(
            cp.exterior_ring().start_coordinate(),
            Some(CoordinateXY::new(-2.0, 0.0))
        );
        assert_eq!(
            cp.interior_ring_n(0).unwrap().start_coordinate(),
            Some(CoordinateXY::new(-1.0, 0.0))
        );
        // Shell CW (goes through (0,2)), hole CCW (goes through (0,-1))
        assert_eq!(
            cp.exterior_ring().point_n(1).unwrap().coordinate(),
            Some(CoordinateXY::new(0.0, 2.0))
        );
        assert_eq!(
            cp.interior_ring_n(0)
                .unwrap()
                .point_n(1)
                .unwrap()
                .coordinate(),
            Some(CoordinateXY::new(0.0, -1.0))
        );

        // Reject unclosed shell
        let open = CircularString::from_sequence(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]),
            &gf,
        )
        .unwrap();
        assert!(CurvePolygon::from_shell(open.into(), &gf).is_err());
    }
}
