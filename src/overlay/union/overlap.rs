//! Overlap-region polygon union optimization
//! (`geos::operation::geounion::OverlapUnion`) matching GEOS 3.15.1
//! (`include/geos/operation/union/OverlapUnion.h`,
//! `src/operation/union/OverlapUnion.cpp`).

use std::cmp::Ordering;

use crate::core::{
    Coord, CoordinateSequence, CoordinateSequenceFilter, Envelope, GeosResult, LineSegment,
};
use crate::geom::{Geometry, GeometryCombiner, GeometryFactory};

use super::cascaded::ClassicUnionStrategy;
use super::UnionStrategy;

/// Unions two geometries (typically `MultiPolygon`s) by running full topological
/// union only on sub-geometries intersecting the common overlap envelope, then
/// verifying that border segments crossing the overlap boundary did not move
/// (`geos::operation::geounion::OverlapUnion`).
///
/// If border segments changed (e.g., due to snapping), falls back to a full union
/// of the original inputs.
pub struct OverlapUnion<'a> {
    g0: &'a Geometry,
    g1: &'a Geometry,
    union_function: Option<&'a dyn UnionStrategy>,
    geom_factory: GeometryFactory,
    is_union_safe: bool,
    default_union_function: ClassicUnionStrategy,
}

impl<'a> OverlapUnion<'a> {
    /// Creates an [`OverlapUnion`] using [`ClassicUnionStrategy`].
    #[inline]
    pub fn new(g0: &'a Geometry, g1: &'a Geometry) -> Self {
        Self {
            g0,
            g1,
            union_function: None,
            geom_factory: g0.factory(),
            is_union_safe: false,
            default_union_function: ClassicUnionStrategy,
        }
    }

    /// Creates an [`OverlapUnion`] with an explicit [`UnionStrategy`].
    #[inline]
    pub fn with_strategy(
        g0: &'a Geometry,
        g1: &'a Geometry,
        union_fun: &'a dyn UnionStrategy,
    ) -> Self {
        Self {
            g0,
            g1,
            union_function: Some(union_fun),
            geom_factory: g0.factory(),
            is_union_safe: false,
            default_union_function: ClassicUnionStrategy,
        }
    }

    /// Convenience static entry point using [`ClassicUnionStrategy`].
    #[inline]
    pub fn union(g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry> {
        OverlapUnion::new(g0, g1).do_union()
    }

    /// Convenience static entry point using an explicit [`UnionStrategy`].
    #[inline]
    pub fn union_with_strategy(
        g0: &Geometry,
        g1: &Geometry,
        union_fun: &dyn UnionStrategy,
    ) -> GeosResult<Geometry> {
        OverlapUnion::with_strategy(g0, g1, union_fun).do_union()
    }

    /// Returns whether the last [`Self::do_union`] call passed border-segment
    /// invariance verification and took the fast path.
    #[inline]
    pub const fn is_union_safe(&self) -> bool {
        self.is_union_safe
    }

    /// Executes the overlap-optimized union (`OverlapUnion::doUnion`).
    pub fn do_union(&mut self) -> GeosResult<Geometry> {
        let overlap_env = Self::overlap_envelope(self.g0, self.g1);

        // If envelopes do not overlap at all, simply combine the geometries.
        if overlap_env.is_null() {
            self.is_union_safe = true;
            return GeometryCombiner::combine2_ref(self.g0, self.g1);
        }

        let mut disjoint_polys = Vec::new();
        let g0_overlap = self.extract_by_envelope(&overlap_env, self.g0, &mut disjoint_polys)?;
        let g1_overlap = self.extract_by_envelope(&overlap_env, self.g1, &mut disjoint_polys)?;

        let the_union = self.union_full(&g0_overlap, &g1_overlap)?;
        self.is_union_safe = self.is_border_segments_same(&the_union, &overlap_env);

        if !self.is_union_safe {
            // Overlap union altered border segments; fall back to full union.
            self.union_full(self.g0, self.g1)
        } else {
            Self::combine(the_union, disjoint_polys)
        }
    }

    #[inline]
    fn strategy(&self) -> &dyn UnionStrategy {
        self.union_function.unwrap_or(&self.default_union_function)
    }

    #[inline]
    fn overlap_envelope(geom0: &Geometry, geom1: &Geometry) -> Envelope {
        geom0
            .envelope_internal()
            .intersection(geom1.envelope_internal())
    }

    fn combine(union_geom: Geometry, mut disjoint_polys: Vec<Geometry>) -> GeosResult<Geometry> {
        if disjoint_polys.is_empty() {
            return Ok(union_geom);
        }
        disjoint_polys.push(union_geom);
        GeometryCombiner::combine_all(disjoint_polys)
    }

    fn extract_by_envelope(
        &self,
        env: &Envelope,
        geom: &Geometry,
        disjoint_geoms: &mut Vec<Geometry>,
    ) -> GeosResult<Geometry> {
        let mut intersecting_geoms = Vec::new();
        for i in 0..geom.num_geometries() {
            if let Some(elem) = geom.geometry_n(i) {
                if elem.envelope_internal().intersects(env) {
                    intersecting_geoms.push(elem.to_owned_geometry());
                } else {
                    disjoint_geoms.push(elem.to_owned_geometry());
                }
            }
        }
        self.geom_factory.build_geometry(intersecting_geoms)
    }

    fn union_full(&self, geom0: &Geometry, geom1: &Geometry) -> GeosResult<Geometry> {
        if geom0.num_geometries() == 0 && geom1.num_geometries() == 0 {
            return Ok(geom0.clone());
        }
        self.strategy().union(geom0, geom1)
    }

    fn is_border_segments_same(&self, result: &Geometry, env: &Envelope) -> bool {
        let mut segs_before = Self::extract_border_segments_pair(self.g0, Some(self.g1), env);
        let mut segs_after = Vec::new();
        Self::extract_border_segments(result, env, &mut segs_after);
        Self::is_equal(&mut segs_before, &mut segs_after)
    }

    fn is_equal(segs0: &mut [LineSegment], segs1: &mut [LineSegment]) -> bool {
        if segs0.len() != segs1.len() {
            return false;
        }

        segs0.sort_unstable_by(line_segment_cmp);
        segs1.sort_unstable_by(line_segment_cmp);

        for (a, b) in segs0.iter().zip(segs1.iter()) {
            if a.p0.x != b.p0.x || a.p0.y != b.p0.y || a.p1.x != b.p1.x || a.p1.y != b.p1.y {
                return false;
            }
        }

        true
    }

    fn extract_border_segments_pair(
        geom0: &Geometry,
        geom1: Option<&Geometry>,
        env: &Envelope,
    ) -> Vec<LineSegment> {
        let mut segs = Vec::new();
        Self::extract_border_segments(geom0, env, &mut segs);
        if let Some(g1) = geom1 {
            Self::extract_border_segments(g1, env, &mut segs);
        }
        segs
    }

    fn extract_border_segments(geom: &Geometry, env: &Envelope, segs: &mut Vec<LineSegment>) {
        struct BorderSegmentFilter<'b> {
            env: Envelope,
            segs: &'b mut Vec<LineSegment>,
        }

        impl CoordinateSequenceFilter for BorderSegmentFilter<'_> {
            #[inline]
            fn is_done(&self) -> bool {
                false
            }

            #[inline]
            fn is_geometry_changed(&self) -> bool {
                false
            }

            fn filter_ro(&mut self, seq: &CoordinateSequence, i: usize) {
                if i == 0 {
                    return;
                }
                let p0 = seq.get_xyz(i - 1);
                let p1 = seq.get_xyz(i);
                let is_border = segment_intersects_env(&self.env, &p0, &p1)
                    && !segment_inside_env(&self.env, &p0, &p1);
                if is_border {
                    self.segs.push(LineSegment::new(p0, p1));
                }
            }
        }

        let mut filter = BorderSegmentFilter { env: *env, segs };
        geom.apply_sequence_ro(&mut filter);
    }
}

#[inline]
fn segment_intersects_env(env: &Envelope, p0: &impl Coord, p1: &impl Coord) -> bool {
    env.intersects_coord(p0) || env.intersects_coord(p1)
}

#[inline]
fn segment_inside_env(env: &Envelope, p0: &impl Coord, p1: &impl Coord) -> bool {
    env.contains_properly_coord(p0) && env.contains_properly_coord(p1)
}

#[inline]
fn norm_zero(v: f64) -> f64 {
    if v == 0.0 {
        0.0
    } else {
        v
    }
}

#[inline]
fn line_segment_cmp(a: &LineSegment, b: &LineSegment) -> Ordering {
    norm_zero(a.p0.x)
        .total_cmp(&norm_zero(b.p0.x))
        .then_with(|| norm_zero(a.p0.y).total_cmp(&norm_zero(b.p0.y)))
        .then_with(|| norm_zero(a.p1.x).total_cmp(&norm_zero(b.p1.x)))
        .then_with(|| norm_zero(a.p1.y).total_cmp(&norm_zero(b.p1.y)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY, PrecisionModel};
    use crate::geom::{GeometryFactory, GeometryTypeId, Polygon};

    use crate::overlay::overlayng::robust::NGUnionStrategy;

    fn rect_poly(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Polygon {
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
    fn disjoint_envelopes_fast_combine() {
        let gf = GeometryFactory::new();
        let g0: Geometry = rect_poly(&gf, 0.0, 0.0, 5.0, 5.0).into();
        let g1: Geometry = rect_poly(&gf, 20.0, 20.0, 25.0, 25.0).into();

        let mut op = OverlapUnion::new(&g0, &g1);
        let res = op.do_union().unwrap();
        assert!(op.is_union_safe());
        assert_eq!(res.geometry_type_id(), GeometryTypeId::MultiPolygon);
        assert_eq!(res.num_geometries(), 2);
        assert!((res.area() - 50.0).abs() < 1e-12);
    }

    #[test]
    fn partial_overlap_multipolygons_preserves_disjoint_components() {
        let gf = GeometryFactory::new();
        // g0 has a disjoint parcel at [0..2]x[0..2] and an overlapping parcel at [10..20]x[10..20]
        let g0: Geometry = gf
            .create_multi_polygon(vec![
                rect_poly(&gf, 0.0, 0.0, 2.0, 2.0),
                rect_poly(&gf, 10.0, 10.0, 20.0, 20.0),
            ])
            .into();
        // g1 has an overlapping parcel at [15..25]x[10..20] and a disjoint parcel at [40..42]x[40..42]
        let g1: Geometry = gf
            .create_multi_polygon(vec![
                rect_poly(&gf, 15.0, 10.0, 25.0, 20.0),
                rect_poly(&gf, 40.0, 40.0, 42.0, 42.0),
            ])
            .into();

        let res = OverlapUnion::union(&g0, &g1).unwrap();
        assert_eq!(res.geometry_type_id(), GeometryTypeId::MultiPolygon);
        // Merged [10..25]x[10..20] (area 150) + [0..2]^2 (4) + [40..42]^2 (4) = 158
        assert_eq!(res.num_geometries(), 3);
        assert!((res.area() - 158.0).abs() < 1e-12);
    }

    #[test]
    fn overlap_union_falls_back_when_border_segments_change() {
        let gf = GeometryFactory::new();
        // Use fractional coordinates with fixed scale=1.0 so border segments shift during overlap union,
        // triggering fallback to full union across all components.
        let g0: Geometry = gf
            .create_multi_polygon(vec![
                rect_poly(&gf, 0.2, 0.2, 2.2, 2.2),
                rect_poly(&gf, 5.2, 5.2, 15.2, 15.2),
            ])
            .into();
        let g1: Geometry = gf
            .create_multi_polygon(vec![
                rect_poly(&gf, 10.2, 5.2, 20.2, 15.2),
                rect_poly(&gf, 30.2, 30.2, 32.2, 32.2),
            ])
            .into();

        let strat = NGUnionStrategy::new(PrecisionModel::fixed(1.0));
        let mut op = OverlapUnion::with_strategy(&g0, &g1, &strat);
        let res = op.do_union().unwrap();
        // Border segments shifted from *.2 to integer grid -> fallback to full union
        assert!(!op.is_union_safe());
        assert_eq!(res.geometry_type_id(), GeometryTypeId::MultiPolygon);
        // Expected snapped total area: [0..2]^2 (4) + [5..20]x[5..15] (150) + [30..32]^2 (4) = 158
        assert!((res.area() - 158.0).abs() < 1e-12);
    }
}
