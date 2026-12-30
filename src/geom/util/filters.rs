//! Geometry visitors and filters matching GEOS 3.15.1:
//! - [`GeometryFilter`] / [`GeometryFilterMut`] (`include/geos/geom/GeometryFilter.h`)
//! - [`GeometryComponentFilter`] / [`GeometryComponentFilterMut`]
//!   (`include/geos/geom/GeometryComponentFilter.h`, `src/geom/GeometryComponentFilter.cpp`)
//! - [`ShortCircuitedGeometryVisitor`]
//!   (`include/geos/geom/util/ShortCircuitedGeometryVisitor.h`,
//!   `src/geom/util/ShortCircuitedGeometryVisitor.cpp`)

use crate::geom::curve::Curve;
use crate::geom::geometry::{Geometry, GeometryMut, GeometryRef};
use crate::geom::surface::Surface;

// ============================================================================
// GeometryFilter (read-only & read-write)
// ============================================================================

/// Read-only visitor applied to a [`Geometry`] and every element of any
/// collection/multi-geometry (`geos::geom::GeometryFilter::filter_ro`).
///
/// Unlike [`GeometryComponentFilter`], `GeometryFilter` does **not** descend
/// into a [`crate::geom::Polygon`]'s exterior or interior rings.
pub trait GeometryFilter {
    /// Performs a read-only operation on `geom`.
    fn filter_ro(&mut self, geom: GeometryRef<'_>);
}

/// Read-write visitor applied to a [`Geometry`] and every element of any
/// collection/multi-geometry (`geos::geom::GeometryFilter::filter_rw`).
pub trait GeometryFilterMut {
    /// Performs a read-write operation on `geom`.
    fn filter_rw(&mut self, geom: GeometryMut<'_>);
}

/// Closure adapter implementing [`GeometryFilter`].
pub struct FnGeometryFilter<F>(pub F);

impl<F: FnMut(GeometryRef<'_>)> FnGeometryFilter<F> {
    /// Creates a [`FnGeometryFilter`] with higher-ranked lifetime inference.
    #[inline]
    pub const fn new(f: F) -> Self {
        Self(f)
    }
}

impl<F: FnMut(GeometryRef<'_>)> GeometryFilter for FnGeometryFilter<F> {
    #[inline]
    fn filter_ro(&mut self, geom: GeometryRef<'_>) {
        (self.0)(geom);
    }
}

/// Closure adapter implementing [`GeometryFilterMut`].
pub struct FnGeometryFilterMut<F>(pub F);

impl<F: FnMut(GeometryMut<'_>)> FnGeometryFilterMut<F> {
    /// Creates a [`FnGeometryFilterMut`] with higher-ranked lifetime inference.
    #[inline]
    pub const fn new(f: F) -> Self {
        Self(f)
    }
}

impl<F: FnMut(GeometryMut<'_>)> GeometryFilterMut for FnGeometryFilterMut<F> {
    #[inline]
    fn filter_rw(&mut self, geom: GeometryMut<'_>) {
        (self.0)(geom);
    }
}

// ============================================================================
// GeometryComponentFilter (read-only & read-write)
// ============================================================================

/// Read-only visitor applied to every component of a [`Geometry`] which is
/// itself a geometry — including collection elements and [`crate::geom::Polygon`]
/// exterior/interior [`crate::geom::LinearRing`]s (`geos::geom::GeometryComponentFilter`).
pub trait GeometryComponentFilter {
    /// Performs a read-only operation on component `geom`.
    fn filter_ro(&mut self, geom: GeometryRef<'_>);

    /// Returns `true` if filtering can terminate early.
    #[inline]
    fn is_done(&self) -> bool {
        false
    }
}

/// Read-write visitor applied to every component of a [`Geometry`], including
/// collection elements and [`crate::geom::Polygon`] exterior/interior rings.
pub trait GeometryComponentFilterMut {
    /// Performs a read-write operation on component `geom`.
    fn filter_rw(&mut self, geom: GeometryMut<'_>);

    /// Returns `true` if filtering can terminate early.
    #[inline]
    fn is_done(&self) -> bool {
        false
    }
}

/// Closure adapter implementing [`GeometryComponentFilter`] without early exit.
pub struct FnGeometryComponentFilter<F>(pub F);

impl<F: FnMut(GeometryRef<'_>)> FnGeometryComponentFilter<F> {
    /// Creates a [`FnGeometryComponentFilter`] with higher-ranked lifetime inference.
    #[inline]
    pub const fn new(f: F) -> Self {
        Self(f)
    }
}

impl<F: FnMut(GeometryRef<'_>)> GeometryComponentFilter for FnGeometryComponentFilter<F> {
    #[inline]
    fn filter_ro(&mut self, geom: GeometryRef<'_>) {
        (self.0)(geom);
    }
}

/// Closure adapter implementing [`GeometryComponentFilterMut`] without early exit.
pub struct FnGeometryComponentFilterMut<F>(pub F);

impl<F: FnMut(GeometryMut<'_>)> FnGeometryComponentFilterMut<F> {
    /// Creates a [`FnGeometryComponentFilterMut`] with higher-ranked lifetime inference.
    #[inline]
    pub const fn new(f: F) -> Self {
        Self(f)
    }
}

impl<F: FnMut(GeometryMut<'_>)> GeometryComponentFilterMut for FnGeometryComponentFilterMut<F> {
    #[inline]
    fn filter_rw(&mut self, geom: GeometryMut<'_>) {
        (self.0)(geom);
    }
}

// ============================================================================
// ShortCircuitedGeometryVisitor
// ============================================================================

/// A visitor over atomic (non-collection) [`Geometry`] elements that can
/// short-circuit as soon as [`Self::is_done`] returns `true`
/// (`geos::geom::util::ShortCircuitedGeometryVisitor`).
pub trait ShortCircuitedGeometryVisitor {
    /// Visits a single atomic (non-collection) geometry element.
    fn visit(&mut self, element: GeometryRef<'_>);

    /// Reports whether visitation should stop immediately.
    fn is_done(&self) -> bool;

    /// Applies this visitor recursively to `geom`, descending into collections
    /// and short-circuiting as soon as [`Self::is_done`] becomes `true`.
    fn apply_to(&mut self, geom: GeometryRef<'_>) {
        let _ = apply_short_circuited_inner(self, geom);
    }
}

fn apply_short_circuited_inner<V: ShortCircuitedGeometryVisitor + ?Sized>(
    visitor: &mut V,
    geom: GeometryRef<'_>,
) -> bool {
    for i in 0..geom.num_geometries() {
        let Some(element) = geom.geometry_n(i) else {
            continue;
        };

        let done = if element.is_collection() {
            apply_short_circuited_inner(visitor, element)
        } else {
            visitor.visit(element);
            visitor.is_done()
        };

        if done {
            return true;
        }
    }
    false
}

/// Applies a [`ShortCircuitedGeometryVisitor`] to `geom`.
#[inline]
pub fn apply_short_circuited<V: ShortCircuitedGeometryVisitor + ?Sized>(
    geom: GeometryRef<'_>,
    visitor: &mut V,
) {
    visitor.apply_to(geom);
}

/// Applies a closure to each atomic element of `geom`, stopping as soon as the
/// closure returns `true` (indicating done).
pub fn visit_short_circuited<F>(geom: GeometryRef<'_>, mut f: F) -> bool
where
    F: FnMut(GeometryRef<'_>) -> bool,
{
    struct ClosureVisitor<F> {
        f: F,
        done: bool,
    }
    impl<F: FnMut(GeometryRef<'_>) -> bool> ShortCircuitedGeometryVisitor for ClosureVisitor<F> {
        fn visit(&mut self, element: GeometryRef<'_>) {
            if (self.f)(element) {
                self.done = true;
            }
        }
        fn is_done(&self) -> bool {
            self.done
        }
    }
    let mut v = ClosureVisitor {
        f: &mut f,
        done: false,
    };
    v.apply_to(geom);
    v.done
}

// ============================================================================
// Free traversal functions & inherent methods on Geometry / GeometryRef / GeometryMut
// ============================================================================

fn curve_as_geom_mut(curve: &mut Curve) -> GeometryMut<'_> {
    match curve {
        Curve::LineString(g) => GeometryMut::LineString(g),
        Curve::LinearRing(g) => GeometryMut::LinearRing(g),
        Curve::CircularString(g) => GeometryMut::CircularString(g),
        Curve::CompoundCurve(g) => GeometryMut::CompoundCurve(g),
    }
}

fn surface_as_geom_mut(surface: &mut Surface) -> GeometryMut<'_> {
    match surface {
        Surface::Polygon(g) => GeometryMut::Polygon(g),
        Surface::CurvePolygon(g) => GeometryMut::CurvePolygon(g),
    }
}

/// Applies a read-only [`GeometryFilter`] to `geom` and all elements of collections.
pub fn apply_geometry_filter_ro(
    geom: GeometryRef<'_>,
    filter: &mut (impl GeometryFilter + ?Sized),
) {
    filter.filter_ro(geom);
    match geom {
        GeometryRef::MultiPoint(mp) => {
            for pt in mp.geometries() {
                filter.filter_ro(GeometryRef::Point(pt));
            }
        }
        GeometryRef::MultiLineString(mls) => {
            for ls in mls.geometries() {
                filter.filter_ro(GeometryRef::LineString(ls));
            }
        }
        GeometryRef::MultiPolygon(mp) => {
            for poly in mp.geometries() {
                filter.filter_ro(GeometryRef::Polygon(poly));
            }
        }
        GeometryRef::MultiCurve(mc) => {
            for curve in mc.geometries() {
                filter.filter_ro(curve.as_ref().as_geometry_ref());
            }
        }
        GeometryRef::MultiSurface(ms) => {
            for surface in ms.geometries() {
                filter.filter_ro(surface.as_ref().as_geometry_ref());
            }
        }
        GeometryRef::GeometryCollection(gc) => {
            for sub in gc.geometries() {
                apply_geometry_filter_ro(sub.as_ref(), filter);
            }
        }
        GeometryRef::Point(_)
        | GeometryRef::LineString(_)
        | GeometryRef::LinearRing(_)
        | GeometryRef::Polygon(_)
        | GeometryRef::CircularString(_)
        | GeometryRef::CompoundCurve(_)
        | GeometryRef::CurvePolygon(_) => {}
    }
}

/// Applies a read-write [`GeometryFilterMut`] to `geom` and all elements of collections.
pub fn apply_geometry_filter_rw(
    geom: GeometryMut<'_>,
    filter: &mut (impl GeometryFilterMut + ?Sized),
) {
    match geom {
        GeometryMut::Point(p) => filter.filter_rw(GeometryMut::Point(p)),
        GeometryMut::LineString(ls) => filter.filter_rw(GeometryMut::LineString(ls)),
        GeometryMut::LinearRing(lr) => filter.filter_rw(GeometryMut::LinearRing(lr)),
        GeometryMut::Polygon(poly) => filter.filter_rw(GeometryMut::Polygon(poly)),
        GeometryMut::CircularString(cs) => filter.filter_rw(GeometryMut::CircularString(cs)),
        GeometryMut::CompoundCurve(cc) => filter.filter_rw(GeometryMut::CompoundCurve(cc)),
        GeometryMut::CurvePolygon(cp) => filter.filter_rw(GeometryMut::CurvePolygon(cp)),
        GeometryMut::MultiPoint(mp) => {
            filter.filter_rw(GeometryMut::MultiPoint(mp));
            for i in 0..mp.num_geometries() {
                if let Some(pt) = mp.geometry_n_mut(i) {
                    filter.filter_rw(GeometryMut::Point(pt));
                }
            }
        }
        GeometryMut::MultiLineString(mls) => {
            filter.filter_rw(GeometryMut::MultiLineString(mls));
            for i in 0..mls.num_geometries() {
                if let Some(ls) = mls.geometry_n_mut(i) {
                    filter.filter_rw(GeometryMut::LineString(ls));
                }
            }
        }
        GeometryMut::MultiPolygon(mp) => {
            filter.filter_rw(GeometryMut::MultiPolygon(mp));
            for i in 0..mp.num_geometries() {
                if let Some(poly) = mp.geometry_n_mut(i) {
                    filter.filter_rw(GeometryMut::Polygon(poly));
                }
            }
        }
        GeometryMut::MultiCurve(mc) => {
            filter.filter_rw(GeometryMut::MultiCurve(mc));
            for i in 0..mc.num_geometries() {
                if let Some(curve) = mc.geometry_n_mut(i) {
                    filter.filter_rw(curve_as_geom_mut(curve));
                }
            }
        }
        GeometryMut::MultiSurface(ms) => {
            filter.filter_rw(GeometryMut::MultiSurface(ms));
            for i in 0..ms.num_geometries() {
                if let Some(surface) = ms.geometry_n_mut(i) {
                    filter.filter_rw(surface_as_geom_mut(surface));
                }
            }
        }
        GeometryMut::GeometryCollection(gc) => {
            filter.filter_rw(GeometryMut::GeometryCollection(gc));
            for i in 0..gc.num_geometries() {
                if let Some(sub) = gc.geometry_n_mut(i) {
                    apply_geometry_filter_rw(sub.as_mut(), filter);
                }
            }
        }
    }
}

/// Applies a read-only [`GeometryComponentFilter`] to `geom` and all of its
/// geometric components (including collection elements and surface rings).
pub fn apply_component_filter_ro(
    geom: GeometryRef<'_>,
    filter: &mut (impl GeometryComponentFilter + ?Sized),
) {
    filter.filter_ro(geom);
    match geom {
        GeometryRef::Point(_)
        | GeometryRef::LineString(_)
        | GeometryRef::LinearRing(_)
        | GeometryRef::CircularString(_)
        | GeometryRef::CompoundCurve(_) => {}
        GeometryRef::Polygon(poly) => {
            if !filter.is_done() {
                filter.filter_ro(GeometryRef::LinearRing(poly.exterior_ring()));
            }
            for hole in poly.interior_rings() {
                if filter.is_done() {
                    return;
                }
                filter.filter_ro(GeometryRef::LinearRing(hole));
            }
        }
        GeometryRef::CurvePolygon(cp) => {
            if !filter.is_done() {
                filter.filter_ro(cp.exterior_ring().as_ref().as_geometry_ref());
            }
            for hole in cp.interior_rings() {
                if filter.is_done() {
                    return;
                }
                filter.filter_ro(hole.as_ref().as_geometry_ref());
            }
        }
        GeometryRef::MultiPoint(mp) => {
            for pt in mp.geometries() {
                if filter.is_done() {
                    return;
                }
                filter.filter_ro(GeometryRef::Point(pt));
            }
        }
        GeometryRef::MultiLineString(mls) => {
            for ls in mls.geometries() {
                if filter.is_done() {
                    return;
                }
                filter.filter_ro(GeometryRef::LineString(ls));
            }
        }
        GeometryRef::MultiPolygon(mp) => {
            for poly in mp.geometries() {
                if filter.is_done() {
                    return;
                }
                apply_component_filter_ro(GeometryRef::Polygon(poly), filter);
            }
        }
        GeometryRef::MultiCurve(mc) => {
            for curve in mc.geometries() {
                if filter.is_done() {
                    return;
                }
                apply_component_filter_ro(curve.as_ref().as_geometry_ref(), filter);
            }
        }
        GeometryRef::MultiSurface(ms) => {
            for surface in ms.geometries() {
                if filter.is_done() {
                    return;
                }
                apply_component_filter_ro(surface.as_ref().as_geometry_ref(), filter);
            }
        }
        GeometryRef::GeometryCollection(gc) => {
            for sub in gc.geometries() {
                if filter.is_done() {
                    return;
                }
                apply_component_filter_ro(sub.as_ref(), filter);
            }
        }
    }
}

/// Applies a read-write [`GeometryComponentFilterMut`] to `geom` and all of its
/// geometric components (including collection elements and surface rings).
pub fn apply_component_filter_rw(
    geom: GeometryMut<'_>,
    filter: &mut (impl GeometryComponentFilterMut + ?Sized),
) {
    match geom {
        GeometryMut::Point(p) => filter.filter_rw(GeometryMut::Point(p)),
        GeometryMut::LineString(ls) => filter.filter_rw(GeometryMut::LineString(ls)),
        GeometryMut::LinearRing(lr) => filter.filter_rw(GeometryMut::LinearRing(lr)),
        GeometryMut::CircularString(cs) => filter.filter_rw(GeometryMut::CircularString(cs)),
        GeometryMut::CompoundCurve(cc) => filter.filter_rw(GeometryMut::CompoundCurve(cc)),
        GeometryMut::Polygon(poly) => {
            filter.filter_rw(GeometryMut::Polygon(poly));
            if !filter.is_done() {
                filter.filter_rw(GeometryMut::LinearRing(poly.exterior_ring_mut()));
            }
            for hole in poly.interior_rings_mut() {
                if filter.is_done() {
                    return;
                }
                filter.filter_rw(GeometryMut::LinearRing(hole));
            }
        }
        GeometryMut::CurvePolygon(cp) => {
            filter.filter_rw(GeometryMut::CurvePolygon(cp));
            if !filter.is_done() {
                filter.filter_rw(curve_as_geom_mut(cp.exterior_ring_mut()));
            }
            for hole in cp.interior_rings_mut() {
                if filter.is_done() {
                    return;
                }
                filter.filter_rw(curve_as_geom_mut(hole));
            }
        }
        GeometryMut::MultiPoint(mp) => {
            filter.filter_rw(GeometryMut::MultiPoint(mp));
            for i in 0..mp.num_geometries() {
                if filter.is_done() {
                    return;
                }
                if let Some(pt) = mp.geometry_n_mut(i) {
                    filter.filter_rw(GeometryMut::Point(pt));
                }
            }
        }
        GeometryMut::MultiLineString(mls) => {
            filter.filter_rw(GeometryMut::MultiLineString(mls));
            for i in 0..mls.num_geometries() {
                if filter.is_done() {
                    return;
                }
                if let Some(ls) = mls.geometry_n_mut(i) {
                    filter.filter_rw(GeometryMut::LineString(ls));
                }
            }
        }
        GeometryMut::MultiPolygon(mp) => {
            filter.filter_rw(GeometryMut::MultiPolygon(mp));
            for i in 0..mp.num_geometries() {
                if filter.is_done() {
                    return;
                }
                if let Some(poly) = mp.geometry_n_mut(i) {
                    apply_component_filter_rw(GeometryMut::Polygon(poly), filter);
                }
            }
        }
        GeometryMut::MultiCurve(mc) => {
            filter.filter_rw(GeometryMut::MultiCurve(mc));
            for i in 0..mc.num_geometries() {
                if filter.is_done() {
                    return;
                }
                if let Some(curve) = mc.geometry_n_mut(i) {
                    apply_component_filter_rw(curve_as_geom_mut(curve), filter);
                }
            }
        }
        GeometryMut::MultiSurface(ms) => {
            filter.filter_rw(GeometryMut::MultiSurface(ms));
            for i in 0..ms.num_geometries() {
                if filter.is_done() {
                    return;
                }
                if let Some(surface) = ms.geometry_n_mut(i) {
                    apply_component_filter_rw(surface_as_geom_mut(surface), filter);
                }
            }
        }
        GeometryMut::GeometryCollection(gc) => {
            filter.filter_rw(GeometryMut::GeometryCollection(gc));
            for i in 0..gc.num_geometries() {
                if filter.is_done() {
                    return;
                }
                if let Some(sub) = gc.geometry_n_mut(i) {
                    apply_component_filter_rw(sub.as_mut(), filter);
                }
            }
        }
    }
}

impl Geometry {
    /// Applies a read-only `GeometryFilter` to this geometry and all collection elements.
    #[inline]
    pub(crate) fn apply_geometry_filter_ro(&self, filter: &mut (impl GeometryFilter + ?Sized)) {
        apply_geometry_filter_ro(self.as_ref(), filter);
    }

    /// Applies a read-write `GeometryFilterMut` to this geometry and all collection elements.
    #[inline]
    pub(crate) fn apply_geometry_filter_rw(
        &mut self,
        filter: &mut (impl GeometryFilterMut + ?Sized),
    ) {
        apply_geometry_filter_rw(self.as_mut(), filter);
    }

    /// Applies a read-only `GeometryComponentFilter` to this geometry and all components
    /// (including polygon rings).
    #[inline]
    pub(crate) fn apply_component_filter_ro(
        &self,
        filter: &mut (impl GeometryComponentFilter + ?Sized),
    ) {
        apply_component_filter_ro(self.as_ref(), filter);
    }

    /// Applies a read-write `GeometryComponentFilterMut` to this geometry and all components
    /// (including polygon rings).
    #[inline]
    pub(crate) fn apply_component_filter_rw(
        &mut self,
        filter: &mut (impl GeometryComponentFilterMut + ?Sized),
    ) {
        apply_component_filter_rw(self.as_mut(), filter);
    }
}

impl<'a> GeometryRef<'a> {
    /// Applies a read-only `GeometryFilter` to this geometry reference.
    #[inline]
    pub(crate) fn apply_geometry_filter_ro(self, filter: &mut (impl GeometryFilter + ?Sized)) {
        apply_geometry_filter_ro(self, filter);
    }

    /// Applies a read-only `GeometryComponentFilter` to this geometry reference.
    #[inline]
    pub(crate) fn apply_component_filter_ro(
        self,
        filter: &mut (impl GeometryComponentFilter + ?Sized),
    ) {
        apply_component_filter_ro(self, filter);
    }
}

impl<'a> GeometryMut<'a> {
    /// Applies a read-write `GeometryFilterMut` to this mutable geometry reference.
    #[inline]
    pub(crate) fn apply_geometry_filter_rw(self, filter: &mut (impl GeometryFilterMut + ?Sized)) {
        apply_geometry_filter_rw(self, filter);
    }

    /// Applies a read-write `GeometryComponentFilterMut` to this mutable geometry reference.
    #[inline]
    pub(crate) fn apply_component_filter_rw(
        self,
        filter: &mut (impl GeometryComponentFilterMut + ?Sized),
    ) {
        apply_component_filter_rw(self, filter);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::factory::GeometryFactory;
    use crate::geom::geometry::GeometryTypeId;

    fn make_square_with_hole(gf: &GeometryFactory) -> Geometry {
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
                CoordinateXY::new(2.0, 4.0),
                CoordinateXY::new(4.0, 4.0),
                CoordinateXY::new(4.0, 2.0),
                CoordinateXY::new(2.0, 2.0),
            ]))
            .unwrap();
        gf.create_polygon(shell, vec![hole]).unwrap().into()
    }

    #[test]
    fn geometry_filter_vs_component_filter_on_polygon_and_collections() {
        let gf = GeometryFactory::new();
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 1.0)).into();
        let poly = make_square_with_hole(&gf);
        let mp: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(2.0, 2.0)),
                gf.create_point_xy(CoordinateXY::new(3.0, 3.0)),
            ])
            .into();
        let gc: Geometry = gf.create_geometry_collection(vec![pt, poly, mp]).into();

        // GeometryFilter does NOT visit LinearRings inside Polygon
        let mut gf_types = Vec::new();
        gc.apply_geometry_filter_ro(&mut FnGeometryFilter::new(|g| {
            gf_types.push(g.geometry_type_id());
        }));
        assert_eq!(
            gf_types,
            vec![
                GeometryTypeId::GeometryCollection,
                GeometryTypeId::Point,
                GeometryTypeId::Polygon,
                GeometryTypeId::MultiPoint,
                GeometryTypeId::Point,
                GeometryTypeId::Point,
            ]
        );

        // GeometryComponentFilter DOES visit shell & hole LinearRings inside Polygon
        let mut comp_types = Vec::new();
        gc.apply_component_filter_ro(&mut FnGeometryComponentFilter::new(|g| {
            comp_types.push(g.geometry_type_id());
        }));
        assert_eq!(
            comp_types,
            vec![
                GeometryTypeId::GeometryCollection,
                GeometryTypeId::Point,
                GeometryTypeId::Polygon,
                GeometryTypeId::LinearRing,
                GeometryTypeId::LinearRing,
                GeometryTypeId::MultiPoint,
                GeometryTypeId::Point,
                GeometryTypeId::Point,
            ]
        );
    }

    #[test]
    fn component_filter_honors_is_done_short_circuit() {
        let gf = GeometryFactory::new();
        let poly = make_square_with_hole(&gf);
        let mp: Geometry = gf
            .create_multi_polygon(vec![
                poly.as_polygon().unwrap().clone(),
                poly.as_polygon().unwrap().clone(),
            ])
            .into();

        struct StopAfterFirstRing {
            visited: Vec<GeometryTypeId>,
        }
        impl GeometryComponentFilter for StopAfterFirstRing {
            fn filter_ro(&mut self, geom: GeometryRef<'_>) {
                self.visited.push(geom.geometry_type_id());
            }
            fn is_done(&self) -> bool {
                self.visited.contains(&GeometryTypeId::LinearRing)
            }
        }

        let mut f = StopAfterFirstRing {
            visited: Vec::new(),
        };
        mp.apply_component_filter_ro(&mut f);
        assert_eq!(
            f.visited,
            vec![
                GeometryTypeId::MultiPolygon,
                GeometryTypeId::Polygon,
                GeometryTypeId::LinearRing,
            ]
        );
    }

    #[test]
    fn short_circuited_visitor_traverses_nested_collections_and_stops_early() {
        let gf = GeometryFactory::new();
        let p1 = gf.create_point_xy(CoordinateXY::new(0.0, 0.0));
        let p2 = gf.create_point_xy(CoordinateXY::new(5.0, 5.0));
        let p3 = gf.create_point_xy(CoordinateXY::new(9.0, 9.0));
        let mp: Geometry = gf.create_multi_point(vec![p1, p2]).into();
        let gc: Geometry = gf.create_geometry_collection(vec![mp, p3.into()]).into();

        let mut seen = Vec::new();
        let stopped = visit_short_circuited(gc.as_ref(), |elem| {
            let c = elem.coordinate().unwrap();
            seen.push(c);
            c.x == 5.0
        });
        assert!(stopped);
        assert_eq!(
            seen,
            vec![CoordinateXY::new(0.0, 0.0), CoordinateXY::new(5.0, 5.0)]
        );

        // Atomic geometry visits itself once
        let single: Geometry = gf.create_point_xy(CoordinateXY::new(7.0, 8.0)).into();
        let mut count = 0usize;
        let stopped_single = visit_short_circuited(single.as_ref(), |_| {
            count += 1;
            false
        });
        assert!(!stopped_single);
        assert_eq!(count, 1);
    }

    #[test]
    fn geometry_filter_rw_mutates_elements() {
        let gf = GeometryFactory::new();
        let mut mp: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(1.0, 2.0)),
                gf.create_point_xy(CoordinateXY::new(3.0, 4.0)),
            ])
            .into();

        mp.apply_geometry_filter_rw(&mut FnGeometryFilterMut::new(|g| {
            if let GeometryMut::Point(p) = g {
                p.set_xy(p.x().unwrap() + 10.0, p.y().unwrap() + 20.0);
            }
        }));
        mp.geometry_changed();

        assert_eq!(
            mp.as_multi_point().unwrap().coordinate_n(0),
            Some(CoordinateXY::new(11.0, 22.0))
        );
        assert_eq!(
            mp.as_multi_point().unwrap().coordinate_n(1),
            Some(CoordinateXY::new(13.0, 24.0))
        );
    }
}
