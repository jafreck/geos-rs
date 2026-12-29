//! Random point set generator within rectangular or polygonal extents
//! (`geos::shape::random::RandomPointsBuilder`) matching GEOS 3.15.1
//! (`include/geos/shape/random/RandomPointsBuilder.h` and
//! `src/shape/random/RandomPointsBuilder.cpp`).

use crate::core::{CoordinateXY, Dimension, Envelope, GeosError, GeosResult, Location};
use crate::geom::{GeometricShapeBuilder, Geometry, GeometryFactory, ShapeBuilder};

use crate::algorithm::locate::{
    IndexedPointInAreaLocator, PointOnGeometryLocator, SimplePointInAreaLocator,
};

/// Pure-Rust, zero-dependency, wasm32-compatible xoshiro256** PRNG seeded via SplitMix64.
#[derive(Debug, Clone)]
struct Xoshiro256StarStar {
    state: [u64; 4],
}

impl Xoshiro256StarStar {
    const DEFAULT_SEED: u64 = 0x517c_c1b7_2722_0a95;

    fn from_seed(mut seed: u64) -> Self {
        let mut next_sm64 = || -> u64 {
            seed = seed.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = seed;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        };
        let s = [next_sm64(), next_sm64(), next_sm64(), next_sm64()];
        Self { state: s }
    }

    #[inline]
    fn next_u64(&mut self) -> u64 {
        let result = self.state[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = self.state[1] << 17;

        self.state[2] ^= self.state[0];
        self.state[3] ^= self.state[1];
        self.state[1] ^= self.state[2];
        self.state[0] ^= self.state[3];

        self.state[2] ^= t;
        self.state[3] = self.state[3].rotate_left(45);

        result
    }

    /// Generates a uniform `f64` in `[0.0, 1.0)`.
    #[inline]
    fn next_unit_f64(&mut self) -> f64 {
        // 53-bit precision IEEE-754 mantissa scaling
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }
}

#[derive(Debug, Clone)]
enum ExtentLocator {
    Indexed(IndexedPointInAreaLocator),
    Curved,
}

/// Creates random point sets contained in a region defined by either a rectangular
/// [`Envelope`] or a polygonal [`Geometry`] extent
/// (`geos::shape::random::RandomPointsBuilder`).
///
/// Uses a zero-dependency, wasm32-compatible PRNG with no global mutable state; callers can
/// supply an explicit seed via [`Self::with_seed`] or [`Self::set_seed`] for reproducible output.
#[derive(Debug, Clone)]
pub struct RandomPointsBuilder {
    base: GeometricShapeBuilder,
    mask_poly: Option<Geometry>,
    extent_locator: Option<ExtentLocator>,
    rng: Xoshiro256StarStar,
}

impl RandomPointsBuilder {
    /// Creates a new `RandomPointsBuilder` using `gf` and a deterministic default seed.
    #[inline]
    pub fn new(gf: GeometryFactory) -> Self {
        Self::with_seed(gf, Xoshiro256StarStar::DEFAULT_SEED)
    }

    /// Creates a new `RandomPointsBuilder` using `gf` and an explicit PRNG `seed`.
    #[inline]
    pub fn with_seed(gf: GeometryFactory, seed: u64) -> Self {
        Self {
            base: GeometricShapeBuilder::new(gf),
            mask_poly: None,
            extent_locator: None,
            rng: Xoshiro256StarStar::from_seed(seed),
        }
    }

    /// Reseeds the internal PRNG.
    #[inline]
    pub fn set_seed(&mut self, seed: u64) {
        self.rng = Xoshiro256StarStar::from_seed(seed);
    }

    /// Returns a reference to the underlying [`GeometricShapeBuilder`].
    #[inline]
    pub const fn shape_builder(&self) -> &GeometricShapeBuilder {
        &self.base
    }

    /// Returns the underlying [`GeometryFactory`].
    #[inline]
    pub const fn factory(&self) -> &GeometryFactory {
        self.base.factory()
    }

    /// Returns the active bounding [`Envelope`] extent.
    #[inline]
    pub const fn extent(&self) -> &Envelope {
        self.base.extent()
    }

    /// Sets a rectangular [`Envelope`] extent, clearing any previously set polygonal mask.
    pub fn set_extent(&mut self, env: Envelope) {
        self.mask_poly = None;
        self.extent_locator = None;
        self.base.set_extent(env);
    }

    /// Sets a polygonal [`Geometry`] mask extent (`RandomPointsBuilder::setExtent(const Geometry&)`).
    ///
    /// Returns [`GeosError::IllegalArgument`] if `mask` is not strictly 2-dimensional
    /// (`!mask.is_dimension_strict(Dimension::A)`).
    pub fn set_extent_geometry(&mut self, mask: &Geometry) -> GeosResult<()> {
        if !mask.is_dimension_strict(Dimension::A) {
            return Err(GeosError::illegal_argument(
                "RandomPointsBuilder: Only polygonal extents are supported",
            ));
        }

        let cloned = mask.clone();
        self.base.set_extent(*cloned.envelope_internal());

        let locator = if cloned.has_curved_components() {
            ExtentLocator::Curved
        } else {
            ExtentLocator::Indexed(IndexedPointInAreaLocator::new(&cloned)?)
        };

        self.mask_poly = Some(cloned);
        self.extent_locator = Some(locator);
        Ok(())
    }

    /// Sets the number of random points to generate.
    #[inline]
    pub fn set_num_points(&mut self, n: usize) {
        self.base.set_num_points(n);
    }

    /// Returns the target number of points to generate.
    #[inline]
    pub const fn num_points(&self) -> usize {
        self.base.num_points()
    }

    /// Tests whether point `p` lies inside (or on the boundary of) the active extent.
    pub fn is_in_extent(&self, p: &CoordinateXY) -> bool {
        match (&self.extent_locator, &self.mask_poly) {
            (Some(ExtentLocator::Indexed(loc)), _) => loc.locate(p) != Location::Exterior,
            (Some(ExtentLocator::Curved), Some(mask)) => {
                SimplePointInAreaLocator::locate_point(p, mask) != Location::Exterior
            }
            _ => self.base.extent().contains_coord(p),
        }
    }

    /// Generates a single uniformly distributed random coordinate inside `env`, rounded to
    /// the builder's [`crate::core::PrecisionModel`].
    pub fn create_random_coord(&mut self, env: &Envelope) -> CoordinateXY {
        let x = env.min_x() + env.width() * self.rng.next_unit_f64();
        let y = env.min_y() + env.height() * self.rng.next_unit_f64();
        self.base.create_coord(x, y)
    }

    /// Generates the random `MultiPoint` [`Geometry`] containing [`Self::num_points`] points.
    ///
    /// Returns [`GeosError::IllegalArgument`] if `num_points() > 0` and the extent is null/empty.
    pub fn build_geometry(&mut self) -> GeosResult<Geometry> {
        let num_pts = self.base.num_points();
        let env = *self.base.extent();

        if num_pts == 0 {
            return Ok(self.base.factory().create_empty_multi_point().into());
        }
        if env.is_null() {
            return Err(GeosError::illegal_argument(
                "RandomPointsBuilder: Cannot generate points in an empty extent",
            ));
        }

        let mut pts = Vec::with_capacity(num_pts);
        while pts.len() < num_pts {
            let p = self.create_random_coord(&env);
            if self.extent_locator.is_some() && !self.is_in_extent(&p) {
                continue;
            }
            pts.push(self.base.factory().create_point_xy(p));
        }

        Ok(self.base.factory().create_multi_point(pts).into())
    }
}

impl ShapeBuilder for RandomPointsBuilder {
    #[inline]
    fn get_geometry(&mut self) -> GeosResult<Geometry> {
        self.build_geometry()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateSequence;
    use crate::geom::{CurveBuilder, GeometryTypeId};

    #[test]
    fn random_points_in_envelope_polygon_and_curve_polygon() {
        let gf = GeometryFactory::new();

        // Rectangular envelope extent
        let mut rpb = RandomPointsBuilder::with_seed(gf, 42);
        let env = Envelope::from_xy(10.0, 20.0, -5.0, 5.0);
        rpb.set_extent(env);
        rpb.set_num_points(50);
        let mp = rpb.get_geometry().unwrap();
        assert_eq!(mp.geometry_type_id(), GeometryTypeId::MultiPoint);
        assert_eq!(mp.num_geometries(), 50);
        for pt in mp.as_multi_point().unwrap().geometries() {
            let c = pt.coordinate().unwrap();
            assert!(env.contains_coord(&c));
        }

        // Deterministic replay with same seed
        let mut rpb2 = RandomPointsBuilder::with_seed(gf, 42);
        rpb2.set_extent(env);
        rpb2.set_num_points(50);
        let mp2 = rpb2.get_geometry().unwrap();
        assert!(mp.equals_identical(&mp2));

        // Polygonal mask with hole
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
                CoordinateXY::new(3.0, 3.0),
                CoordinateXY::new(7.0, 3.0),
                CoordinateXY::new(7.0, 7.0),
                CoordinateXY::new(3.0, 7.0),
                CoordinateXY::new(3.0, 3.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();

        let mut rpb_poly = RandomPointsBuilder::with_seed(gf, 7);
        rpb_poly.set_extent_geometry(&poly).unwrap();
        rpb_poly.set_num_points(100);
        let mp_poly = rpb_poly.get_geometry().unwrap();
        assert_eq!(mp_poly.num_geometries(), 100);
        for pt in mp_poly.as_multi_point().unwrap().geometries() {
            let c = pt.coordinate().unwrap();
            assert_ne!(
                SimplePointInAreaLocator::locate_point(&c, &poly),
                Location::Exterior
            );
        }

        // Curved polygon mask (D-shape)
        let mut cb = CurveBuilder::new(gf, false, false);
        cb.add_sequence(
            &CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 2.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(0.0, 0.0),
            ]),
            true,
        );
        cb.close_ring();
        let cp: Geometry = gf
            .create_curve_polygon_shell(cb.into_geometry().unwrap())
            .unwrap()
            .into();
        let mut rpb_cp = RandomPointsBuilder::with_seed(gf, 99);
        rpb_cp.set_extent_geometry(&cp).unwrap();
        rpb_cp.set_num_points(30);
        let mp_cp = rpb_cp.get_geometry().unwrap();
        assert_eq!(mp_cp.num_geometries(), 30);
        for pt in mp_cp.as_multi_point().unwrap().geometries() {
            let c = pt.coordinate().unwrap();
            assert_ne!(
                SimplePointInAreaLocator::locate_point(&c, &cp),
                Location::Exterior
            );
        }

        // Rejects non-polygonal extent
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert!(rpb.set_extent_geometry(&line).is_err());
    }
}
