//! Cascaded polygon union (`geos::operation::geounion::CascadedPolygonUnion`)
//! and default overlay strategy (`ClassicUnionStrategy`) matching GEOS 3.15.1
//! (`include/geos/operation/union/CascadedPolygonUnion.h`,
//! `src/operation/union/CascadedPolygonUnion.cpp`).

use crate::core::util::ProgressFn;
use crate::core::GeosResult;
use crate::geom::{Geometry, GeometryRef, MultiPolygon, Polygon, Surface, SurfaceRef};
use crate::index::TemplateSTRtree;

use crate::overlay::overlayng::label::OverlayOpCode;
use crate::overlay::overlayng::robust::OverlayNGRobust;

use super::UnionStrategy;

// ============================================================================
// ClassicUnionStrategy
// ============================================================================

/// Default [`UnionStrategy`] implementation delegating to [`OverlayNGRobust`]
/// (`geos::operation::geounion::ClassicUnionStrategy`).
#[derive(Debug, Clone, Copy, Default)]
pub struct ClassicUnionStrategy;

impl ClassicUnionStrategy {
    /// Creates a new [`ClassicUnionStrategy`].
    #[inline]
    pub const fn new() -> Self {
        Self
    }
}

impl UnionStrategy for ClassicUnionStrategy {
    #[inline]
    fn union(&self, g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry> {
        OverlayNGRobust::overlay(g0, g1, OverlayOpCode::Union)
    }

    #[inline]
    fn is_floating_precision(&self) -> bool {
        true
    }
}

// ============================================================================
// CascadedPolygonUnion
// ============================================================================

/// Efficiently unions a collection of polygonal (`Surface`) geometries by
/// spatially indexing them with a [`TemplateSTRtree`] and recursively performing
/// binary unions on spatially coherent subsets
/// (`geos::operation::geounion::CascadedPolygonUnion`).
pub struct CascadedPolygonUnion<'a> {
    input_polys: Vec<Geometry>,
    union_function: Option<&'a dyn UnionStrategy>,
    default_union_function: ClassicUnionStrategy,
}

impl<'a> CascadedPolygonUnion<'a> {
    /// Documented STRtree node capacity constant (`CascadedPolygonUnion::STRTREE_NODE_CAPACITY = 4`).
    pub const STRTREE_NODE_CAPACITY: usize = 4;

    /// STRtree node capacity used during spatial ordering in GEOS 3.15.1 `CascadedPolygonUnion.cpp`.
    const INDEX_NODE_CAPACITY: usize = 10;

    /// Creates a [`CascadedPolygonUnion`] over owned [`Surface`] values using
    /// [`ClassicUnionStrategy`].
    #[inline]
    pub fn new(polys: Vec<Surface>) -> Self {
        Self {
            input_polys: polys.into_iter().map(Into::into).collect(),
            union_function: None,
            default_union_function: ClassicUnionStrategy,
        }
    }

    /// Creates a [`CascadedPolygonUnion`] over owned [`Surface`] values using
    /// an explicit [`UnionStrategy`].
    #[inline]
    pub fn with_strategy(polys: Vec<Surface>, union_fun: &'a dyn UnionStrategy) -> Self {
        Self {
            input_polys: polys.into_iter().map(Into::into).collect(),
            union_function: Some(union_fun),
            default_union_function: ClassicUnionStrategy,
        }
    }

    /// Creates a [`CascadedPolygonUnion`] from surface [`Geometry`] values using
    /// [`ClassicUnionStrategy`].
    #[inline]
    pub fn from_geometries(polys: Vec<Geometry>) -> Self {
        Self {
            input_polys: polys,
            union_function: None,
            default_union_function: ClassicUnionStrategy,
        }
    }

    /// Creates a [`CascadedPolygonUnion`] from surface [`Geometry`] values using
    /// an explicit [`UnionStrategy`].
    #[inline]
    pub fn from_geometries_with_strategy(
        polys: Vec<Geometry>,
        union_fun: &'a dyn UnionStrategy,
    ) -> Self {
        Self {
            input_polys: polys,
            union_function: Some(union_fun),
            default_union_function: ClassicUnionStrategy,
        }
    }

    /// Computes the union of a slice of [`Surface`]s using [`ClassicUnionStrategy`]
    /// (`CascadedPolygonUnion::Union(const vector<const Surface*>&)`).
    ///
    /// Returns `Ok(None)` if no non-empty input surfaces were provided.
    #[inline]
    pub fn union_surfaces(polys: &[Surface]) -> GeosResult<Option<Geometry>> {
        let geoms: Vec<Geometry> = polys.iter().cloned().map(Into::into).collect();
        Self::from_geometries(geoms).union()
    }

    /// Computes the union of a slice of [`Surface`]s with a custom [`UnionStrategy`]
    /// and optional progress callback
    /// (`CascadedPolygonUnion::Union(polys, unionFun, progressFunction)`).
    #[inline]
    pub fn union_surfaces_with_strategy(
        polys: &[Surface],
        union_fun: &dyn UnionStrategy,
        progress: Option<ProgressFn<'_>>,
    ) -> GeosResult<Option<Geometry>> {
        let geoms: Vec<Geometry> = polys.iter().cloned().map(Into::into).collect();
        CascadedPolygonUnion::from_geometries_with_strategy(geoms, union_fun)
            .union_with_progress(progress)
    }

    /// Computes the union of borrowed [`SurfaceRef`]s with a custom [`UnionStrategy`]
    /// and optional progress callback.
    #[inline]
    pub fn union_surface_refs(
        polys: &[SurfaceRef<'_>],
        union_fun: &dyn UnionStrategy,
        progress: Option<ProgressFn<'_>>,
    ) -> GeosResult<Option<Geometry>> {
        let geoms: Vec<Geometry> = polys
            .iter()
            .map(|s| match *s {
                SurfaceRef::Polygon(p) => Geometry::Polygon(p.clone()),
                SurfaceRef::CurvePolygon(cp) => Geometry::CurvePolygon(cp.clone()),
            })
            .collect();
        CascadedPolygonUnion::from_geometries_with_strategy(geoms, union_fun)
            .union_with_progress(progress)
    }

    /// Computes the union of a slice of [`Polygon`]s using [`ClassicUnionStrategy`].
    #[inline]
    pub fn union_polygons(polys: &[Polygon]) -> GeosResult<Option<Geometry>> {
        let geoms: Vec<Geometry> = polys.iter().cloned().map(Into::into).collect();
        Self::from_geometries(geoms).union()
    }

    /// Computes the union of a [`MultiPolygon`] using [`ClassicUnionStrategy`]
    /// (`CascadedPolygonUnion::Union(const MultiPolygon*, nullptr)`).
    #[inline]
    pub fn union_multi_polygon(multipoly: &MultiPolygon) -> GeosResult<Option<Geometry>> {
        Self::union_multi_polygon_with_progress(multipoly, None)
    }

    /// Computes the union of a [`MultiPolygon`] with an optional progress callback
    /// (`CascadedPolygonUnion::Union(const MultiPolygon*, ProgressFunction*)`).
    #[inline]
    pub fn union_multi_polygon_with_progress(
        multipoly: &MultiPolygon,
        progress: Option<ProgressFn<'_>>,
    ) -> GeosResult<Option<Geometry>> {
        let geoms: Vec<Geometry> = multipoly
            .geometries()
            .iter()
            .cloned()
            .map(Into::into)
            .collect();
        Self::from_geometries(geoms).union_with_progress(progress)
    }

    /// Computes the union of surface [`Geometry`] values using [`ClassicUnionStrategy`].
    #[inline]
    pub fn union_geometries(polys: &[Geometry]) -> GeosResult<Option<Geometry>> {
        Self::union_geometries_with_strategy(polys, &ClassicUnionStrategy, None)
    }

    /// Computes the union of surface [`Geometry`] values using an explicit
    /// [`UnionStrategy`] and optional progress callback.
    pub fn union_geometries_with_strategy(
        polys: &[Geometry],
        union_fun: &dyn UnionStrategy,
        progress: Option<ProgressFn<'_>>,
    ) -> GeosResult<Option<Geometry>> {
        Self::union_slice(polys, union_fun, progress)
    }

    /// Computes the union of the configured input surfaces (`CascadedPolygonUnion::Union(nullptr)`).
    ///
    /// Returns `Ok(None)` if no non-empty input geometries were provided.
    #[inline]
    pub fn union(&self) -> GeosResult<Option<Geometry>> {
        self.union_with_progress(None)
    }

    /// Computes the union of the configured input surfaces, reporting incremental
    /// progress to `progress` if supplied (`CascadedPolygonUnion::Union(ProgressFunction*)`).
    ///
    /// Returns `Ok(None)` if no non-empty input geometries were provided.
    pub fn union_with_progress(
        &self,
        progress: Option<ProgressFn<'_>>,
    ) -> GeosResult<Option<Geometry>> {
        Self::union_slice(&self.input_polys, self.strategy(), progress)
    }

    #[inline]
    fn strategy(&self) -> &dyn UnionStrategy {
        self.union_function.unwrap_or(&self.default_union_function)
    }

    fn union_slice(
        polys: &[Geometry],
        strategy: &dyn UnionStrategy,
        mut progress: Option<ProgressFn<'_>>,
    ) -> GeosResult<Option<Geometry>> {
        if polys.is_empty() {
            return Ok(None);
        }

        // Organize polygons into spatially coherent order via TemplateSTRtree,
        // matching GEOS CascadedPolygonUnion.cpp.
        let mut index =
            TemplateSTRtree::<usize>::with_capacities(Self::INDEX_NODE_CAPACITY, polys.len())?;
        for (i, poly) in polys.iter().enumerate() {
            index.insert(poly.envelope_internal(), i);
        }

        let ordered: Vec<usize> = index.items().copied().collect();
        let total = ordered.len();
        let mut completed = 0usize;

        Self::binary_union(
            polys,
            &ordered,
            strategy,
            total,
            &mut completed,
            &mut progress,
        )
    }

    fn binary_union(
        polys: &[Geometry],
        indices: &[usize],
        strategy: &dyn UnionStrategy,
        total: usize,
        completed: &mut usize,
        progress: &mut Option<ProgressFn<'_>>,
    ) -> GeosResult<Option<Geometry>> {
        match indices.len() {
            0 => Ok(None),
            1 => {
                Self::report_unit_progress(total, completed, progress)?;
                Self::union_safe_ref(Some(&polys[indices[0]]), None, strategy)
            }
            2 => {
                Self::report_unit_progress(total, completed, progress)?;
                Self::report_unit_progress(total, completed, progress)?;
                Self::union_safe_ref(Some(&polys[indices[0]]), Some(&polys[indices[1]]), strategy)
            }
            n => {
                let mid = n / 2;
                let g0 = Self::binary_union(
                    polys,
                    &indices[..mid],
                    strategy,
                    total,
                    completed,
                    progress,
                )?;
                let g1 = Self::binary_union(
                    polys,
                    &indices[mid..],
                    strategy,
                    total,
                    completed,
                    progress,
                )?;
                Self::union_safe_owned(g0, g1, strategy)
            }
        }
    }

    #[inline]
    fn report_unit_progress(
        total: usize,
        completed: &mut usize,
        progress: &mut Option<ProgressFn<'_>>,
    ) -> GeosResult<()> {
        if let Some(cb) = progress.as_mut() {
            *completed += 1;
            (*cb)(*completed as f64 / total as f64, Some(""))?;
        }
        Ok(())
    }

    fn union_safe_ref(
        g0: Option<&Geometry>,
        g1: Option<&Geometry>,
        strategy: &dyn UnionStrategy,
    ) -> GeosResult<Option<Geometry>> {
        match (g0, g1) {
            (Some(a), Some(b)) => Ok(Some(Self::union_actual_ref(a, b, strategy)?)),
            (None, Some(b)) => Ok(Some(b.clone())),
            (Some(a), None) => Ok(Some(a.clone())),
            (None, None) => Ok(None),
        }
    }

    fn union_safe_owned(
        g0: Option<Geometry>,
        g1: Option<Geometry>,
        strategy: &dyn UnionStrategy,
    ) -> GeosResult<Option<Geometry>> {
        match (g0, g1) {
            (None, None) => Ok(None),
            (None, Some(b)) => Ok(Some(b)),
            (Some(a), None) => Ok(Some(a)),
            (Some(a), Some(b)) => Ok(Some(Self::union_actual_owned(a, b, strategy)?)),
        }
    }

    #[inline]
    fn union_actual_ref(
        g0: &Geometry,
        g1: &Geometry,
        strategy: &dyn UnionStrategy,
    ) -> GeosResult<Geometry> {
        let ug = strategy.union(g0, g1)?;
        Self::restrict_to_surfaces(ug)
    }

    #[inline]
    fn union_actual_owned(
        g0: Geometry,
        g1: Geometry,
        strategy: &dyn UnionStrategy,
    ) -> GeosResult<Geometry> {
        let ug = strategy.union_owned(g0, g1)?;
        Self::restrict_to_surfaces(ug)
    }

    /// Filters `g` to contain only surface (dimension 2) components
    /// (`CascadedPolygonUnion::restrictToSurfaces`).
    ///
    /// - If `g` is already polygonal (`Polygon`, `MultiPolygon`, `CurvePolygon`,
    ///   `MultiSurface`), it is returned unchanged.
    /// - If `g` is a `GeometryCollection`, non-polygonal components are dropped
    ///   and remaining surfaces are assembled into a `MultiSurface` (if any
    ///   curved components are present) or a `MultiPolygon`.
    /// - Otherwise returns an empty `Polygon` preserving `g`'s coordinate dimension.
    pub fn restrict_to_surfaces(g: Geometry) -> GeosResult<Geometry> {
        if g.is_polygonal() {
            return Ok(g);
        }

        let gf = g.factory();
        let coord_dim = g.coordinate_dimension() as usize;

        if let Geometry::GeometryCollection(gc) = g {
            let mut surfaces = Vec::new();
            let mut has_curves = false;
            collect_surfaces(
                GeometryRef::GeometryCollection(&gc),
                &mut surfaces,
                &mut has_curves,
            );

            if has_curves {
                Ok(Geometry::MultiSurface(gf.create_multi_surface(surfaces)))
            } else {
                let polys = surfaces
                    .into_iter()
                    .filter_map(|s| match s {
                        Surface::Polygon(p) => Some(p),
                        Surface::CurvePolygon(_) => None,
                    })
                    .collect();
                Ok(Geometry::MultiPolygon(gf.create_multi_polygon(polys)))
            }
        } else {
            Ok(Geometry::Polygon(gf.create_polygon_with_dim(coord_dim)?))
        }
    }
}

fn collect_surfaces(geom: GeometryRef<'_>, out: &mut Vec<Surface>, has_curves: &mut bool) {
    match geom {
        GeometryRef::Polygon(p) => out.push(Surface::Polygon(p.clone())),
        GeometryRef::CurvePolygon(cp) => {
            *has_curves = true;
            out.push(Surface::CurvePolygon(cp.clone()));
        }
        GeometryRef::MultiPolygon(_)
        | GeometryRef::MultiSurface(_)
        | GeometryRef::GeometryCollection(_) => {
            for i in 0..geom.num_geometries() {
                if let Some(sub) = geom.geometry_n(i) {
                    collect_surfaces(sub, out, has_curves);
                }
            }
        }
        _ => {}
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY, GeosError, PrecisionModel};
    use crate::geom::{GeometryFactory, GeometryTypeId};

    use crate::overlay::overlayng::robust::NGUnionStrategy;

    fn square_poly(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Polygon {
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
            CoordinateXY::new(x0, y0),
            CoordinateXY::new(x0, y1),
            CoordinateXY::new(x1, y1),
            CoordinateXY::new(x1, y0),
            CoordinateXY::new(x0, y0),
        ]))
        .unwrap()
    }

    #[test]
    fn empty_and_single_polygon_inputs() {
        let gf = GeometryFactory::new();

        // Empty slice returns None
        assert!(CascadedPolygonUnion::union_polygons(&[]).unwrap().is_none());
        let empty_mp = gf.create_empty_multi_polygon();
        assert!(CascadedPolygonUnion::union_multi_polygon(&empty_mp)
            .unwrap()
            .is_none());

        // All-empty polygons return None (filtered out by STRtree null-envelope skip)
        let empty_poly = gf.create_empty_polygon(false, false);
        assert!(CascadedPolygonUnion::union_polygons(&[empty_poly])
            .unwrap()
            .is_none());

        // Single polygon returns a clone
        let p = square_poly(&gf, 0.0, 0.0, 5.0, 5.0);
        let u = CascadedPolygonUnion::union_polygons(&[p]).unwrap().unwrap();
        assert_eq!(u.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((u.area() - 25.0).abs() < 1e-12);
    }

    #[test]
    fn cascaded_union_400_cell_grid_and_progress_reporting() {
        let gf = GeometryFactory::new();
        let mut polys = Vec::with_capacity(400);
        for ix in 0..20 {
            for iy in 0..20 {
                let x = ix as f64;
                let y = iy as f64;
                polys.push(square_poly(&gf, x, y, x + 1.0, y + 1.0));
            }
        }
        let mp = gf.create_multi_polygon(polys);

        let mut progress_steps = Vec::new();
        let mut cb = |ratio: f64, _msg: Option<&str>| -> GeosResult<()> {
            progress_steps.push(ratio);
            Ok(())
        };

        let merged = CascadedPolygonUnion::union_multi_polygon_with_progress(&mp, Some(&mut cb))
            .unwrap()
            .unwrap();
        assert_eq!(merged.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((merged.area() - 400.0).abs() < 1e-10);
        assert_eq!(progress_steps.len(), 400);
        assert!((progress_steps[0] - 1.0 / 400.0).abs() < 1e-12);
        assert!((progress_steps[399] - 1.0).abs() < 1e-12);

        // Progress cancellation stops immediately with GeosError::Interrupted
        let mut calls = 0usize;
        let mut cancel_cb = |_ratio: f64, _msg: Option<&str>| -> GeosResult<()> {
            calls += 1;
            if calls >= 5 {
                return Err(GeosError::interrupted());
            }
            Ok(())
        };
        let err =
            CascadedPolygonUnion::union_multi_polygon_with_progress(&mp, Some(&mut cancel_cb))
                .unwrap_err();
        assert_eq!(err, GeosError::interrupted());
        assert_eq!(calls, 5);
    }

    #[test]
    fn restrict_to_surfaces_filters_mixed_collection_and_non_polygonal() {
        let gf = GeometryFactory::new();

        // Strategy that injects a spurious LineString into a GeometryCollection
        struct NoisyStrategy;
        impl UnionStrategy for NoisyStrategy {
            fn union(&self, g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry> {
                let u = ClassicUnionStrategy.union(g0, g1)?;
                let gf = g0.factory();
                let line: Geometry = gf
                    .create_line_string(CoordinateSequence::from_xy(&[
                        CoordinateXY::new(100.0, 100.0),
                        CoordinateXY::new(101.0, 100.0),
                    ]))?
                    .into();
                Ok(gf.create_geometry_collection(vec![u, line]).into())
            }
            fn is_floating_precision(&self) -> bool {
                true
            }
        }

        let p0 = Surface::Polygon(square_poly(&gf, 0.0, 0.0, 2.0, 2.0));
        let p1 = Surface::Polygon(square_poly(&gf, 1.0, 0.0, 3.0, 2.0));
        let res =
            CascadedPolygonUnion::union_surfaces_with_strategy(&[p0, p1], &NoisyStrategy, None)
                .unwrap()
                .unwrap();
        assert!(res.is_polygonal());
        assert!((res.area() - 6.0).abs() < 1e-12);

        // Non-polygonal non-collection collapses to empty Polygon with same coord dim
        let line_z: Geometry = gf
            .create_line_string(CoordinateSequence::from_xyz(&[
                crate::core::Coordinate::new_xyz(0.0, 0.0, 1.0),
                crate::core::Coordinate::new_xyz(1.0, 1.0, 2.0),
            ]))
            .unwrap()
            .into();
        let filtered = CascadedPolygonUnion::restrict_to_surfaces(line_z).unwrap();
        assert_eq!(filtered.geometry_type_id(), GeometryTypeId::Polygon);
        assert!(filtered.is_empty());
        assert_eq!(filtered.coordinate_dimension(), 3);
    }

    #[test]
    fn cascaded_union_with_fixed_precision_ng_strategy() {
        let gf = GeometryFactory::new();
        let p0 = Surface::Polygon(square_poly(&gf, 0.1, 0.1, 10.2, 10.2));
        let p1 = Surface::Polygon(square_poly(&gf, 9.9, 0.1, 20.1, 10.2));
        let strat = NGUnionStrategy::new(PrecisionModel::fixed(1.0));
        assert!(!UnionStrategy::is_floating_precision(&strat));

        let op = CascadedPolygonUnion::with_strategy(vec![p0, p1], &strat);
        let res = op.union().unwrap().unwrap();
        assert_eq!(res.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((res.area() - 200.0).abs() < 1e-12);
    }

    #[test]
    fn cascaded_union_curved_surface_and_restrict_to_multisurface() {
        let gf = GeometryFactory::new();
        // Closed circle centered at (0,0), radius 2 (area = 4*pi)
        let circle_ring = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-2.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(-2.0, 0.0),
            ]))
            .unwrap();
        let cp = gf.create_curve_polygon_shell(circle_ring.into()).unwrap();
        let sq = square_poly(&gf, 0.0, -1.0, 4.0, 1.0);

        // Unioning CurvePolygon + Polygon produces a valid polygonal surface
        let surfaces = vec![Surface::CurvePolygon(cp.clone()), Surface::Polygon(sq)];
        let merged = CascadedPolygonUnion::union_surfaces(&surfaces)
            .unwrap()
            .unwrap();
        assert!(merged.is_polygonal());
        assert!(merged.area() > cp.area());

        // restrict_to_surfaces on a GeometryCollection containing a CurvePolygon + Point -> MultiSurface
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(10.0, 10.0)).into();
        let gc: Geometry = gf
            .create_geometry_collection(vec![Geometry::CurvePolygon(cp), pt])
            .into();
        let restricted = CascadedPolygonUnion::restrict_to_surfaces(gc).unwrap();
        assert_eq!(restricted.geometry_type_id(), GeometryTypeId::MultiSurface);
        assert_eq!(restricted.num_geometries(), 1);
    }
}
