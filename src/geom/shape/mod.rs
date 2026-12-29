//! Geometric shape factories, builders, and space-filling curves matching GEOS 3.15.1:
//! - [`GeometricShapeFactory`] (`include/geos/util/GeometricShapeFactory.h`,
//!   `src/util/GeometricShapeFactory.cpp`)
//! - [`SineStarFactory`] (`include/geos/geom/util/SineStarFactory.h`,
//!   `src/geom/util/SineStarFactory.cpp`)
//! - [`GeometricShapeBuilder`] (`include/geos/shape/GeometricShapeBuilder.h`,
//!   `src/shape/GeometricShapeBuilder.cpp`)
//! - [`fractal`] (`HilbertCode`, `HilbertEncoder`, `MortonCode`)

use crate::core::{
    constants::MATH_PI, Angle, Coordinate, CoordinateSequence, CoordinateXY, Envelope, GeosError,
    GeosResult, LineSegment,
};

use crate::geom::factory::GeometryFactory;
use crate::geom::geometry::Geometry;
use crate::geom::line_string::LineString;
use crate::geom::polygon::Polygon;

pub mod fractal;

pub use fractal::{HilbertCode, HilbertEncoder, MortonCode};

// ============================================================================
// GeometricShapeDimensions
// ============================================================================

/// Location and size specification for [`GeometricShapeFactory`]
/// (`GeometricShapeFactory::Dimensions`).
#[derive(Debug, Clone, Copy)]
pub struct GeometricShapeDimensions {
    /// Lower-left base coordinate (takes precedence over `centre` when non-null).
    pub base: CoordinateXY,
    /// Centre coordinate (used when `base` is null).
    pub centre: CoordinateXY,
    /// Shape width (X extent).
    pub width: f64,
    /// Shape height (Y extent).
    pub height: f64,
}

impl Default for GeometricShapeDimensions {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl GeometricShapeDimensions {
    /// Creates default dimensions with null `base`/`centre` and zero size.
    #[inline]
    pub const fn new() -> Self {
        Self {
            base: CoordinateXY::NULL,
            centre: CoordinateXY::NULL,
            width: 0.0,
            height: 0.0,
        }
    }

    /// Sets the lower-left base coordinate.
    #[inline]
    pub fn set_base(&mut self, base: CoordinateXY) {
        self.base = base;
    }

    /// Sets the centre coordinate.
    #[inline]
    pub fn set_centre(&mut self, centre: CoordinateXY) {
        self.centre = centre;
    }

    /// Sets both width and height to `size`.
    #[inline]
    pub fn set_size(&mut self, size: f64) {
        self.width = size;
        self.height = size;
    }

    /// Sets the width.
    #[inline]
    pub fn set_width(&mut self, width: f64) {
        self.width = width;
    }

    /// Sets the height.
    #[inline]
    pub fn set_height(&mut self, height: f64) {
        self.height = height;
    }

    /// Computes the bounding [`Envelope`] from `base` (if set), `centre` (if set),
    /// or origin `(0, 0)`.
    pub fn envelope(&self) -> Envelope {
        if !self.base.is_null() {
            return Envelope::from_xy(
                self.base.x,
                self.base.x + self.width,
                self.base.y,
                self.base.y + self.height,
            );
        }
        if !self.centre.is_null() {
            return Envelope::from_xy(
                self.centre.x - self.width / 2.0,
                self.centre.x + self.width / 2.0,
                self.centre.y - self.height / 2.0,
                self.centre.y + self.height / 2.0,
            );
        }
        Envelope::from_xy(0.0, self.width, 0.0, self.height)
    }
}

// ============================================================================
// GeometricShapeFactory
// ============================================================================

/// Computes common planar geometric shapes (rectangles, circles/ellipses,
/// elliptical arcs, and arc sectors) matching `geos::util::GeometricShapeFactory`.
#[derive(Debug, Clone, Copy)]
pub struct GeometricShapeFactory {
    factory: GeometryFactory,
    dim: GeometricShapeDimensions,
    num_points: u32,
}

impl Default for GeometricShapeFactory {
    #[inline]
    fn default() -> Self {
        Self::new(GeometryFactory::new())
    }
}

impl GeometricShapeFactory {
    /// Creates a `GeometricShapeFactory` using `factory` (default `num_points = 100`).
    #[inline]
    pub const fn new(factory: GeometryFactory) -> Self {
        Self {
            factory,
            dim: GeometricShapeDimensions::new(),
            num_points: 100,
        }
    }

    /// Returns the underlying [`GeometryFactory`].
    #[inline]
    pub const fn factory(&self) -> &GeometryFactory {
        &self.factory
    }

    /// Returns the configured [`GeometricShapeDimensions`].
    #[inline]
    pub const fn dimensions(&self) -> &GeometricShapeDimensions {
        &self.dim
    }

    /// Returns the target number of points.
    #[inline]
    pub const fn num_points(&self) -> u32 {
        self.num_points
    }

    /// Sets the lower-left base coordinate of the shape's bounding box.
    #[inline]
    pub fn set_base(&mut self, base: CoordinateXY) {
        self.dim.set_base(base);
    }

    /// Sets the centre coordinate of the shape's bounding box.
    #[inline]
    pub fn set_centre(&mut self, centre: CoordinateXY) {
        self.dim.set_centre(centre);
    }

    /// Sets the total number of points used to construct shapes.
    #[inline]
    pub fn set_num_points(&mut self, num_points: u32) {
        self.num_points = num_points;
    }

    /// Sets both width and height of the shape to `size`.
    #[inline]
    pub fn set_size(&mut self, size: f64) {
        self.dim.set_size(size);
    }

    /// Sets the width of the shape.
    #[inline]
    pub fn set_width(&mut self, width: f64) {
        self.dim.set_width(width);
    }

    /// Sets the height of the shape.
    #[inline]
    pub fn set_height(&mut self, height: f64) {
        self.dim.set_height(height);
    }

    /// Creates a 2D coordinate rounded to the factory's [`crate::core::PrecisionModel`].
    #[inline]
    pub fn coord(&self, x: f64, y: f64) -> CoordinateXY {
        let mut ret = CoordinateXY::new(x, y);
        self.factory.precision_model().make_precise_coord(&mut ret);
        ret
    }

    /// Creates a rectangular [`Polygon`].
    pub fn create_rectangle(&self) -> GeosResult<Polygon> {
        let n_side = (self.num_points / 4).max(1);
        let env = self.dim.envelope();
        let x_seg_len = env.width() / f64::from(n_side);
        let y_seg_len = env.height() / f64::from(n_side);

        let mut vc = CoordinateSequence::with_zm_capacity(4 * n_side as usize + 1, false, false);

        for i in 0..n_side {
            let x = env.min_x() + f64::from(i) * x_seg_len;
            let y = env.min_y();
            vc.push(self.coord(x, y));
        }
        for i in 0..n_side {
            let x = env.max_x();
            let y = env.min_y() + f64::from(i) * y_seg_len;
            vc.push(self.coord(x, y));
        }
        for i in 0..n_side {
            let x = env.max_x() - f64::from(i) * x_seg_len;
            let y = env.max_y();
            vc.push(self.coord(x, y));
        }
        for i in 0..n_side {
            let x = env.min_x();
            let y = env.max_y() - f64::from(i) * y_seg_len;
            vc.push(self.coord(x, y));
        }
        vc.push(vc.get_xy(0));

        let ring = self.factory.create_linear_ring(vc)?;
        self.factory.create_polygon_shell(ring)
    }

    /// Creates a circular (or elliptical, when width != height) [`Polygon`].
    pub fn create_circle(&self) -> GeosResult<Polygon> {
        if self.num_points < 3 {
            return Err(GeosError::illegal_argument(
                "GeometricShapeFactory::create_circle requires at least 3 points",
            ));
        }
        let env = self.dim.envelope();
        let x_radius = env.width() / 2.0;
        let y_radius = env.height() / 2.0;
        let centre_x = env.min_x() + x_radius;
        let centre_y = env.min_y() + y_radius;

        let mut pts =
            CoordinateSequence::with_zm_capacity(self.num_points as usize + 1, false, false);
        for i in 0..self.num_points {
            let (sin_ang, cos_ang) =
                Angle::sin_cos_snap(f64::from(i) * Angle::PI_TIMES_2 / f64::from(self.num_points));
            let x = x_radius * cos_ang + centre_x;
            let y = y_radius * sin_ang + centre_y;
            pts.push(self.coord(x, y));
        }
        pts.push(pts.get_xy(0));

        let ring = self.factory.create_linear_ring(pts)?;
        self.factory.create_polygon_shell(ring)
    }

    /// Creates a counter-clockwise elliptical arc as a [`LineString`].
    pub fn create_arc(&self, start_ang: f64, ang_extent: f64) -> GeosResult<LineString> {
        if self.num_points < 2 {
            return Err(GeosError::illegal_argument(
                "GeometricShapeFactory::create_arc requires at least 2 points",
            ));
        }
        let env = self.dim.envelope();
        let x_radius = env.width() / 2.0;
        let y_radius = env.height() / 2.0;
        let centre_x = env.min_x() + x_radius;
        let centre_y = env.min_y() + y_radius;

        let mut ang_size = ang_extent;
        if ang_size <= 0.0 || ang_size > Angle::PI_TIMES_2 {
            ang_size = Angle::PI_TIMES_2;
        }
        let ang_inc = ang_size / f64::from(self.num_points - 1);

        let mut pts = CoordinateSequence::with_zm_capacity(self.num_points as usize, false, false);
        for i in 0..self.num_points {
            let (sin_ang, cos_ang) = Angle::sin_cos_snap(start_ang + f64::from(i) * ang_inc);
            let x = x_radius * cos_ang + centre_x;
            let y = y_radius * sin_ang + centre_y;
            pts.push(self.coord(x, y));
        }

        self.factory.create_line_string(pts)
    }

    /// Creates an elliptical arc sector [`Polygon`] connecting the arc endpoints
    /// to the centre of the ellipse.
    pub fn create_arc_polygon(&self, start_ang: f64, ang_extent: f64) -> GeosResult<Polygon> {
        if self.num_points < 2 {
            return Err(GeosError::illegal_argument(
                "GeometricShapeFactory::create_arc_polygon requires at least 2 points",
            ));
        }
        let env = self.dim.envelope();
        let x_radius = env.width() / 2.0;
        let y_radius = env.height() / 2.0;
        let centre_x = env.min_x() + x_radius;
        let centre_y = env.min_y() + y_radius;

        let mut ang_size = ang_extent;
        if ang_size <= 0.0 || ang_size > Angle::PI_TIMES_2 {
            ang_size = Angle::PI_TIMES_2;
        }
        let ang_inc = ang_size / f64::from(self.num_points - 1);

        let mut pts =
            CoordinateSequence::with_zm_capacity(self.num_points as usize + 2, false, false);
        pts.push(self.coord(centre_x, centre_y));
        for i in 0..self.num_points {
            let (sin_ang, cos_ang) = Angle::sin_cos_snap(start_ang + f64::from(i) * ang_inc);
            let x = x_radius * cos_ang + centre_x;
            let y = y_radius * sin_ang + centre_y;
            pts.push(self.coord(x, y));
        }
        pts.push(self.coord(centre_x, centre_y));

        let ring = self.factory.create_linear_ring(pts)?;
        self.factory.create_polygon_shell(ring)
    }
}

// ============================================================================
// SineStarFactory
// ============================================================================

/// Creates multi-armed sine-wave star [`Polygon`] geometries
/// (`geos::geom::util::SineStarFactory`).
#[derive(Debug, Clone, Copy)]
pub struct SineStarFactory {
    base: GeometricShapeFactory,
    num_arms: i32,
    arm_length_ratio: f64,
}

impl Default for SineStarFactory {
    #[inline]
    fn default() -> Self {
        Self::new(GeometryFactory::new())
    }
}

impl SineStarFactory {
    /// Creates a `SineStarFactory` using `factory` (default `num_arms = 8`,
    /// `arm_length_ratio = 0.5`, `num_points = 100`).
    #[inline]
    pub const fn new(factory: GeometryFactory) -> Self {
        Self {
            base: GeometricShapeFactory::new(factory),
            num_arms: 8,
            arm_length_ratio: 0.5,
        }
    }

    /// Returns a reference to the underlying [`GeometricShapeFactory`].
    #[inline]
    pub const fn shape_factory(&self) -> &GeometricShapeFactory {
        &self.base
    }

    /// Returns a mutable reference to the underlying [`GeometricShapeFactory`].
    #[inline]
    pub fn shape_factory_mut(&mut self) -> &mut GeometricShapeFactory {
        &mut self.base
    }

    /// Sets the number of star arms.
    #[inline]
    pub fn set_num_arms(&mut self, num_arms: i32) {
        self.num_arms = num_arms;
    }

    /// Sets the arm length ratio in `[0.0, 1.0]` (clamped during creation).
    #[inline]
    pub fn set_arm_length_ratio(&mut self, arm_length_ratio: f64) {
        self.arm_length_ratio = arm_length_ratio;
    }

    /// Sets the lower-left base coordinate.
    #[inline]
    pub fn set_base(&mut self, base: CoordinateXY) {
        self.base.set_base(base);
    }

    /// Sets the centre coordinate.
    #[inline]
    pub fn set_centre(&mut self, centre: CoordinateXY) {
        self.base.set_centre(centre);
    }

    /// Sets both width and height to `size`.
    #[inline]
    pub fn set_size(&mut self, size: f64) {
        self.base.set_size(size);
    }

    /// Sets the width.
    #[inline]
    pub fn set_width(&mut self, width: f64) {
        self.base.set_width(width);
    }

    /// Sets the height.
    #[inline]
    pub fn set_height(&mut self, height: f64) {
        self.base.set_height(height);
    }

    /// Sets the total number of vertices around the star.
    #[inline]
    pub fn set_num_points(&mut self, num_points: u32) {
        self.base.set_num_points(num_points);
    }

    /// Generates the sine-star [`Polygon`].
    pub fn create_sine_star(&self) -> GeosResult<Polygon> {
        let n_pts = self.base.num_points();
        if n_pts < 3 {
            return Err(GeosError::illegal_argument(
                "SineStarFactory::create_sine_star requires at least 3 points",
            ));
        }

        let env = self.base.dimensions().envelope();
        let radius = env.width() / 2.0;

        let arm_ratio = self.arm_length_ratio.clamp(0.0, 1.0);
        let arm_max_len = arm_ratio * radius;
        let inside_radius = (1.0 - arm_ratio) * radius;

        let centre_x = env.min_x() + radius;
        let centre_y = env.min_y() + radius;

        let mut pts = CoordinateSequence::with_zm_capacity(n_pts as usize + 1, false, false);
        for i in 0..n_pts {
            let pt_arc_frac = (f64::from(i) / f64::from(n_pts)) * f64::from(self.num_arms);
            let arm_ang_frac = pt_arc_frac - pt_arc_frac.floor();

            let arm_ang = 2.0 * MATH_PI * arm_ang_frac;
            let arm_len_frac = (arm_ang.cos() + 1.0) / 2.0;

            let curve_radius = inside_radius + arm_max_len * arm_len_frac;

            let ang = f64::from(i) * (2.0 * MATH_PI / f64::from(n_pts));
            let x = curve_radius * ang.cos() + centre_x;
            let y = curve_radius * ang.sin() + centre_y;
            pts.push(self.base.coord(x, y));
        }
        pts.push(pts.get_xy(0));

        let ring = self.base.factory().create_linear_ring(pts)?;
        self.base.factory().create_polygon_shell(ring)
    }
}

// ============================================================================
// GeometricShapeBuilder & ShapeBuilder
// ============================================================================

/// Shared base state and extent helpers for shape generators
/// (`geos::shape::GeometricShapeBuilder`).
#[derive(Debug, Clone, Copy)]
pub struct GeometricShapeBuilder {
    factory: GeometryFactory,
    extent: Envelope,
    num_pts: usize,
}

impl Default for GeometricShapeBuilder {
    #[inline]
    fn default() -> Self {
        Self::new(GeometryFactory::new())
    }
}

impl GeometricShapeBuilder {
    /// Creates a `GeometricShapeBuilder` backed by `factory`.
    #[inline]
    pub const fn new(factory: GeometryFactory) -> Self {
        Self {
            factory,
            extent: Envelope::NULL,
            num_pts: 0,
        }
    }

    /// Returns the underlying [`GeometryFactory`].
    #[inline]
    pub const fn factory(&self) -> &GeometryFactory {
        &self.factory
    }

    /// Sets the target extent [`Envelope`].
    #[inline]
    pub fn set_extent(&mut self, env: Envelope) {
        self.extent = env;
    }

    /// Returns the target extent [`Envelope`].
    #[inline]
    pub const fn extent(&self) -> &Envelope {
        &self.extent
    }

    /// Returns the centre of the extent (or [`CoordinateXY::NULL`] if null).
    #[inline]
    pub fn centre(&self) -> CoordinateXY {
        self.extent.centre().unwrap_or(CoordinateXY::NULL)
    }

    /// Returns the inscribed square diameter (`min(height, width)`).
    #[inline]
    pub fn diameter(&self) -> f64 {
        self.extent.height().min(self.extent.width())
    }

    /// Returns half of [`Self::diameter`].
    #[inline]
    pub fn radius(&self) -> f64 {
        self.diameter() / 2.0
    }

    /// Returns the bottom horizontal edge of the inscribed square extent.
    pub fn square_base_line(&self) -> LineSegment {
        let radius = self.radius();
        let centre = self.centre();
        let p0 = Coordinate::new(centre.x - radius, centre.y - radius);
        let p1 = Coordinate::new(centre.x + radius, centre.y - radius);
        LineSegment::new(p0, p1)
    }

    /// Returns the square [`Envelope`] inscribed inside [`Self::extent`] around [`Self::centre`].
    pub fn square_extent(&self) -> Envelope {
        let radius = self.radius();
        let centre = self.centre();
        Envelope::from_xy(
            centre.x - radius,
            centre.x + radius,
            centre.y - radius,
            centre.y + radius,
        )
    }

    /// Sets the target number of points to generate.
    #[inline]
    pub fn set_num_points(&mut self, n: usize) {
        self.num_pts = n;
    }

    /// Returns the target number of points.
    #[inline]
    pub const fn num_points(&self) -> usize {
        self.num_pts
    }

    /// Creates a 2D coordinate rounded to the builder's [`crate::core::PrecisionModel`].
    #[inline]
    pub fn create_coord(&self, x: f64, y: f64) -> CoordinateXY {
        let mut pt = CoordinateXY::new(x, y);
        self.factory.precision_model().make_precise_coord(&mut pt);
        pt
    }
}

/// Trait implemented by concrete shape builders composing [`GeometricShapeBuilder`].
pub trait ShapeBuilder {
    /// Generates and returns the constructed [`Geometry`].
    fn get_geometry(&mut self) -> GeosResult<Geometry>;
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{Coord, PrecisionModel};

    #[test]
    fn geometric_shape_factory_rectangle_circle_arc_and_arc_polygon() {
        let gf = GeometryFactory::new();
        let mut gsf = GeometricShapeFactory::new(gf);
        gsf.set_base(CoordinateXY::new(10.0, 20.0));
        gsf.set_width(40.0);
        gsf.set_height(20.0);
        gsf.set_num_points(4);

        let rect = gsf.create_rectangle().unwrap();
        assert!(rect.is_rectangle());
        assert_eq!(rect.area(), 800.0);
        assert_eq!(
            rect.envelope_internal(),
            &Envelope::from_xy(10.0, 50.0, 20.0, 40.0)
        );

        // Circle centered at (0, 0) with radius 10 (size 20)
        let mut gsf_c = GeometricShapeFactory::new(gf);
        gsf_c.set_centre(CoordinateXY::new(0.0, 0.0));
        gsf_c.set_size(20.0);
        gsf_c.set_num_points(64);
        let circle = gsf_c.create_circle().unwrap();
        assert_eq!(circle.exterior_ring().num_points(), 65);
        assert!(circle.exterior_ring().is_closed());
        let expected_area = MATH_PI * 100.0;
        assert!((circle.area() - expected_area).abs() < 1.0);

        // Quarter-circle arc from 0 to pi/2
        gsf_c.set_num_points(9);
        let arc = gsf_c.create_arc(0.0, Angle::PI_OVER_2).unwrap();
        assert_eq!(arc.num_points(), 9);
        assert_eq!(arc.start_coordinate(), Some(CoordinateXY::new(10.0, 0.0)));
        assert_eq!(arc.end_coordinate(), Some(CoordinateXY::new(0.0, 10.0)));

        // Quarter-circle arc polygon (pie slice)
        let pie = gsf_c.create_arc_polygon(0.0, Angle::PI_OVER_2).unwrap();
        assert_eq!(pie.exterior_ring().num_points(), 11);
        assert_eq!(
            pie.exterior_ring().start_coordinate(),
            Some(CoordinateXY::new(0.0, 0.0))
        );
        assert!((pie.area() - expected_area / 4.0).abs() < 1.0);
    }

    #[test]
    fn sine_star_factory_generates_closed_star_polygon() {
        let gf = GeometryFactory::with_precision_model(PrecisionModel::fixed(1000.0));
        let mut ssf = SineStarFactory::new(gf);
        ssf.set_centre(CoordinateXY::new(5.0, 5.0));
        ssf.set_size(10.0);
        ssf.set_num_arms(5);
        ssf.set_arm_length_ratio(0.4);
        ssf.set_num_points(100);

        let star = ssf.create_sine_star().unwrap();
        assert_eq!(star.exterior_ring().num_points(), 101);
        assert!(star.exterior_ring().is_closed());
        assert!(star.area() > 0.0);
        // Outer tips lie at radius 5.0 around (5, 5), so envelope fits in [0, 10] x [0, 10]
        let env = star.envelope_internal();
        assert!(env.min_x() >= -1e-3 && env.max_x() <= 10.0 + 1e-3);
        assert!(env.min_y() >= -1e-3 && env.max_y() <= 10.0 + 1e-3);
    }

    #[test]
    fn geometric_shape_builder_extent_and_square_helpers() {
        let gf = GeometryFactory::with_precision_model(PrecisionModel::fixed(10.0));
        let mut builder = GeometricShapeBuilder::new(gf);
        builder.set_extent(Envelope::from_xy(0.0, 20.0, 0.0, 10.0));
        builder.set_num_points(50);

        assert_eq!(builder.num_points(), 50);
        assert_eq!(builder.centre(), CoordinateXY::new(10.0, 5.0));
        assert_eq!(builder.diameter(), 10.0);
        assert_eq!(builder.radius(), 5.0);
        assert_eq!(
            builder.square_extent(),
            Envelope::from_xy(5.0, 15.0, 0.0, 10.0)
        );
        let base_line = builder.square_base_line();
        assert_eq!(base_line.p0.to_xy(), CoordinateXY::new(5.0, 0.0));
        assert_eq!(base_line.p1.to_xy(), CoordinateXY::new(15.0, 0.0));
        assert_eq!(
            builder.create_coord(1.26, -1.25),
            CoordinateXY::new(1.3, -1.2)
        );
    }
}
