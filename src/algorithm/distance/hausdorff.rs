//! Discrete Hausdorff distance (`geos::algorithm::distance::DiscreteHausdorffDistance`)
//! matching GEOS 3.15.1 (`include/geos/algorithm/distance/DiscreteHausdorffDistance.h` and
//! `src/algorithm/distance/DiscreteHausdorffDistance.cpp`).

use crate::core::util::{ensure_no_curved_types, round};
use crate::core::{
    CoordinateFilter, CoordinateSequence, CoordinateSequenceFilter, CoordinateXY, GeosError,
    GeosResult,
};
use crate::geom::{Geometry, GeometryRef};

use crate::algorithm::distance::point_pair::{DistanceToPoint, PointPairDistance};

/// Computes the Discrete Hausdorff Distance between two geometries, optionally densifying
/// line segments by a fraction in `(0.0, 1.0]`
/// (`geos::algorithm::distance::DiscreteHausdorffDistance`).
///
/// Also records the pair of points realizing the computed distance via [`Self::coordinates`].
#[derive(Debug, Clone)]
pub struct DiscreteHausdorffDistance<'a> {
    g0: GeometryRef<'a>,
    g1: GeometryRef<'a>,
    pt_dist: PointPairDistance,
    densify_frac: f64,
}

impl<'a> DiscreteHausdorffDistance<'a> {
    /// Creates a new `DiscreteHausdorffDistance` instance for `g0` and `g1`.
    #[inline]
    pub fn new(g0: &'a Geometry, g1: &'a Geometry) -> Self {
        Self::from_refs(g0.as_ref(), g1.as_ref())
    }

    /// Creates a new `DiscreteHausdorffDistance` instance from borrowed [`GeometryRef`]s.
    #[inline]
    pub fn from_refs(g0: GeometryRef<'a>, g1: GeometryRef<'a>) -> Self {
        Self {
            g0,
            g1,
            pt_dist: PointPairDistance::new(),
            densify_frac: 0.0,
        }
    }

    /// Computes the Discrete Hausdorff Distance between `g0` and `g1`.
    pub fn distance_between(g0: &Geometry, g1: &Geometry) -> GeosResult<f64> {
        let mut dhd = DiscreteHausdorffDistance::new(g0, g1);
        dhd.distance()
    }

    /// Computes the Discrete Hausdorff Distance between `g0` and `g1` with segment
    /// densification fraction `densify_frac` in `(0.0, 1.0]`.
    pub fn distance_between_densify(
        g0: &Geometry,
        g1: &Geometry,
        densify_frac: f64,
    ) -> GeosResult<f64> {
        let mut dhd = DiscreteHausdorffDistance::new(g0, g1);
        dhd.set_densify_fraction(densify_frac)?;
        dhd.distance()
    }

    /// Sets the fraction by which to virtually densify each segment (`(0.0, 1.0]`).
    ///
    /// Returns [`GeosError::IllegalArgument`] if `d_frac` is `NaN`, `<= 0.0`, `> 1.0`,
    /// or causes `round(1.0 / d_frac)` to exceed `usize::MAX`.
    pub fn set_densify_fraction(&mut self, d_frac: f64) -> GeosResult<()> {
        if d_frac.is_nan()
            || d_frac <= 0.0
            || d_frac > 1.0
            || round(1.0 / d_frac) > (usize::MAX as f64)
        {
            return Err(GeosError::illegal_argument(
                "Fraction is not in range (0.0 - 1.0]",
            ));
        }
        self.densify_frac = d_frac;
        Ok(())
    }

    /// Computes the symmetric Discrete Hausdorff Distance between `g0` and `g1`.
    ///
    /// Returns `Ok(f64::NAN)` if either geometry is empty (matching GEOS 3.15.1), and
    /// returns `Err(GeosError::UnsupportedOperation)` for curved geometry types.
    pub fn distance(&mut self) -> GeosResult<f64> {
        self.compute(self.g0, self.g1)?;
        Ok(self.pt_dist.distance())
    }

    /// Computes the oriented Discrete Hausdorff Distance from `g0` to `g1`.
    pub fn oriented_distance(&mut self) -> GeosResult<f64> {
        let g0 = self.g0;
        let g1 = self.g1;
        self.compute_oriented_distance(g0, g1)?;
        Ok(self.pt_dist.distance())
    }

    /// Returns the pair of coordinates `[p0, p1]` at which the computed distance is attained.
    #[inline]
    pub const fn coordinates(&self) -> &[CoordinateXY; 2] {
        self.pt_dist.coordinates()
    }

    /// Returns the underlying [`PointPairDistance`] result.
    #[inline]
    pub const fn point_pair_distance(&self) -> &PointPairDistance {
        &self.pt_dist
    }

    fn compute(&mut self, g0: GeometryRef<'_>, g1: GeometryRef<'_>) -> GeosResult<()> {
        self.compute_oriented_distance(g0, g1)?;
        self.compute_oriented_distance(g1, g0)?;
        Ok(())
    }

    fn compute_oriented_distance(
        &mut self,
        discrete_geom: GeometryRef<'_>,
        geom: GeometryRef<'_>,
    ) -> GeosResult<()> {
        ensure_no_curved_types(discrete_geom.has_curved_types())?;
        ensure_no_curved_types(geom.has_curved_types())?;

        // Cannot calculate distance with empty inputs (leaves pt_dist untouched -> NaN).
        if discrete_geom.is_empty() || geom.is_empty() {
            return Ok(());
        }

        let mut dist_filter = MaxPointDistanceFilter::new(geom);
        discrete_geom.apply_ro(&mut dist_filter);
        self.pt_dist
            .set_maximum_pair(dist_filter.max_point_distance());

        if self.densify_frac > 0.0 {
            let mut frac_filter =
                MaxDensifiedByFractionDistanceFilter::new(geom, self.densify_frac);
            discrete_geom.apply_sequence_ro(&mut frac_filter);
            self.pt_dist
                .set_maximum_pair(frac_filter.max_point_distance());
        }

        Ok(())
    }
}

/// [`CoordinateFilter`] computing the maximum of point-to-geometry distances across all
/// visited vertices (`DiscreteHausdorffDistance::MaxPointDistanceFilter`).
pub struct MaxPointDistanceFilter<'a> {
    max_pt_dist: PointPairDistance,
    min_pt_dist: PointPairDistance,
    geom: GeometryRef<'a>,
}

impl<'a> MaxPointDistanceFilter<'a> {
    /// Creates a filter measuring distance from each visited coordinate to `geom`.
    #[inline]
    pub fn new(geom: GeometryRef<'a>) -> Self {
        Self {
            max_pt_dist: PointPairDistance::new(),
            min_pt_dist: PointPairDistance::new(),
            geom,
        }
    }

    /// Returns the maximum point-pair distance observed so far.
    #[inline]
    pub const fn max_point_distance(&self) -> &PointPairDistance {
        &self.max_pt_dist
    }
}

impl CoordinateFilter for MaxPointDistanceFilter<'_> {
    fn filter_xy(&mut self, coord: &CoordinateXY) {
        self.min_pt_dist.initialize();
        DistanceToPoint::compute_distance_ref(self.geom, coord, &mut self.min_pt_dist);
        self.max_pt_dist.set_maximum_pair(&self.min_pt_dist);
    }
}

/// [`CoordinateSequenceFilter`] virtually subdividing each segment into `round(1.0 / fraction)`
/// equal subsegments and tracking the maximum point-to-geometry distance
/// (`DiscreteHausdorffDistance::MaxDensifiedByFractionDistanceFilter`).
pub struct MaxDensifiedByFractionDistanceFilter<'a> {
    max_pt_dist: PointPairDistance,
    min_pt_dist: PointPairDistance,
    geom: GeometryRef<'a>,
    num_sub_segs: usize,
}

impl<'a> MaxDensifiedByFractionDistanceFilter<'a> {
    /// Creates a densified distance filter for target geometry `geom` and `fraction`.
    #[inline]
    pub fn new(geom: GeometryRef<'a>, fraction: f64) -> Self {
        Self {
            max_pt_dist: PointPairDistance::new(),
            min_pt_dist: PointPairDistance::new(),
            geom,
            num_sub_segs: round(1.0 / fraction) as usize,
        }
    }

    /// Returns the maximum point-pair distance observed so far.
    #[inline]
    pub const fn max_point_distance(&self) -> &PointPairDistance {
        &self.max_pt_dist
    }
}

impl CoordinateSequenceFilter for MaxDensifiedByFractionDistanceFilter<'_> {
    fn filter_ro(&mut self, seq: &CoordinateSequence, index: usize) {
        // Also skips Point geometries (sequence length 1).
        if index == 0 {
            return;
        }

        let p0 = seq.get_xy(index - 1);
        let p1 = seq.get_xy(index);

        let denom = self.num_sub_segs as f64;
        let delx = (p1.x - p0.x) / denom;
        let dely = (p1.y - p0.y) / denom;

        for i in 0..self.num_sub_segs {
            let x = p0.x + (i as f64) * delx;
            let y = p0.y + (i as f64) * dely;
            let pt = CoordinateXY::new(x, y);
            self.min_pt_dist.initialize();
            DistanceToPoint::compute_distance_ref(self.geom, &pt, &mut self.min_pt_dist);
            self.max_pt_dist.set_maximum_pair(&self.min_pt_dist);
        }
    }

    #[inline]
    fn is_done(&self) -> bool {
        false
    }

    #[inline]
    fn is_geometry_changed(&self) -> bool {
        false
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::GeometryFactory;

    #[test]
    fn hausdorff_basic_and_densify() {
        let gf = GeometryFactory::new();

        // Classic GEOS docstring example:
        // A = LINESTRING (0 0, 100 0, 10 100, 10 100)
        // B = LINESTRING (0 100, 0 10, 80 10)
        let a: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(100.0, 0.0),
                CoordinateXY::new(10.0, 100.0),
                CoordinateXY::new(10.0, 100.0),
            ]))
            .unwrap()
            .into();
        let b: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 100.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(80.0, 10.0),
            ]))
            .unwrap()
            .into();

        let d_raw = DiscreteHausdorffDistance::distance_between(&a, &b).unwrap();
        assert!((d_raw - 22.360_679_774_997_898).abs() < 1e-12);

        let d_dense = DiscreteHausdorffDistance::distance_between_densify(&a, &b, 0.001).unwrap();
        assert!((d_dense - 47.8).abs() < 0.2);

        // Verify points match distance
        let mut dhd = DiscreteHausdorffDistance::new(&a, &b);
        let dist = dhd.distance().unwrap();
        let pts = dhd.coordinates();
        assert!((pts[0].distance(&pts[1]) - dist).abs() < 1e-12);
    }

    #[test]
    fn hausdorff_validation_empty_and_curved() {
        let gf = GeometryFactory::new();
        let p0: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        let p1: Geometry = gf.create_point_xy(CoordinateXY::new(3.0, 4.0)).into();
        let empty: Geometry = gf.create_empty_point(false, false).into();
        let curved: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();

        assert!(
            (DiscreteHausdorffDistance::distance_between(&p0, &p1).unwrap() - 5.0).abs() < 1e-12
        );
        assert!(DiscreteHausdorffDistance::distance_between(&p0, &empty)
            .unwrap()
            .is_nan());
        assert!(DiscreteHausdorffDistance::distance_between(&p0, &curved).is_err());

        // Invalid densify fractions
        assert!(DiscreteHausdorffDistance::distance_between_densify(&p0, &p1, 0.0).is_err());
        assert!(DiscreteHausdorffDistance::distance_between_densify(&p0, &p1, -0.5).is_err());
        assert!(DiscreteHausdorffDistance::distance_between_densify(&p0, &p1, 1.01).is_err());
        assert!(DiscreteHausdorffDistance::distance_between_densify(&p0, &p1, f64::NAN).is_err());
        assert!(DiscreteHausdorffDistance::distance_between_densify(&p0, &p1, 1.0).is_ok());
    }
}
