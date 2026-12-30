//! Curve discretization and reconstruction parameter structs matching GEOS 3.15.1
//! (`include/geos/algorithm/CurveToLineParams.h` and `include/geos/algorithm/LineToCurveParams.h`).

use crate::core::constants::{DOUBLE_INFINITY, MATH_PI};
use crate::core::error::{GeosError, GeosResult};

#[inline]
fn cpp_min(a: f64, b: f64) -> f64 {
    if b < a {
        b
    } else {
        a
    }
}

/// Parameters controlling conversion of curved arcs to linear approximations
/// (`geos::algorithm::CurveToLineParams`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CurveToLineParams {
    max_step_degrees: f64,
    max_deviation: f64,
}

impl CurveToLineParams {
    /// Default maximum step size in degrees (`4.0`).
    pub const DEFAULT_MAX_STEP_DEGREES: f64 = 4.0;

    /// Creates default `CurveToLineParams` (`max_step_degrees = 4.0`, `max_deviation = +inf`).
    #[inline]
    pub const fn new() -> Self {
        Self {
            max_step_degrees: Self::DEFAULT_MAX_STEP_DEGREES,
            max_deviation: DOUBLE_INFINITY,
        }
    }

    /// Creates `CurveToLineParams` constrained only by `max_deviation`
    /// (`CurveToLineParams::maxDeviation`).
    pub fn from_max_deviation(dev: f64) -> GeosResult<Self> {
        let mut params = Self {
            max_step_degrees: DOUBLE_INFINITY,
            max_deviation: DOUBLE_INFINITY,
        };
        params.set_max_deviation(dev)?;
        Ok(params)
    }

    /// Creates `CurveToLineParams` constrained only by `step_size` in degrees
    /// (`CurveToLineParams::stepSizeDegrees`).
    pub fn from_step_size_degrees(step_size: f64) -> GeosResult<Self> {
        let mut params = Self {
            max_step_degrees: Self::DEFAULT_MAX_STEP_DEGREES,
            max_deviation: DOUBLE_INFINITY,
        };
        params.set_max_step_degrees(step_size)?;
        Ok(params)
    }

    /// Sets the maximum angular step size in degrees. Must be strictly positive (`> 0.0`).
    pub fn set_max_step_degrees(&mut self, value: f64) -> GeosResult<&mut Self> {
        if value <= 0.0 || value.is_nan() {
            return Err(GeosError::illegal_argument("Step size must be positive"));
        }
        self.max_step_degrees = value;
        Ok(self)
    }

    /// Sets the maximum chord-to-arc deviation. Must be strictly positive (`> 0.0`).
    pub fn set_max_deviation(&mut self, value: f64) -> GeosResult<&mut Self> {
        if value <= 0.0 || value.is_nan() {
            return Err(GeosError::illegal_argument(
                "Max deviation must be positive",
            ));
        }
        self.max_deviation = value;
        Ok(self)
    }

    /// Builder-style setter for `max_step_degrees` (`> 0.0`).
    pub fn with_max_step_degrees(mut self, value: f64) -> GeosResult<Self> {
        self.set_max_step_degrees(value)?;
        Ok(self)
    }

    /// Builder-style setter for `max_deviation` (`> 0.0`).
    pub fn with_max_deviation(mut self, value: f64) -> GeosResult<Self> {
        self.set_max_deviation(value)?;
        Ok(self)
    }

    /// Returns the configured maximum step size in degrees.
    #[inline]
    pub const fn max_step_degrees(&self) -> f64 {
        self.max_step_degrees
    }

    /// Returns the configured maximum deviation.
    #[inline]
    pub const fn max_deviation(&self) -> f64 {
        self.max_deviation
    }

    /// Computes the effective step size in degrees for a circular arc of the given `radius`
    /// (`CurveToLineParams::getStepSizeDegrees`).
    #[inline]
    pub fn step_size_degrees_for_radius(&self, radius: f64) -> f64 {
        let deviation_ratio = 1.0 - self.max_deviation / radius;
        let max_step_from_deviation = if deviation_ratio < 0.0 {
            180.0
        } else {
            deviation_ratio.acos() * 360.0 / MATH_PI
        };
        cpp_min(self.max_step_degrees, max_step_from_deviation)
    }
}

impl Default for CurveToLineParams {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

/// Parameters controlling conversion of linear segments into circular arcs
/// (`geos::algorithm::LineToCurveParams`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LineToCurveParams {
    radius_tolerance: f64,
    max_angle_radians: f64,
    max_angle_difference_radians: f64,
}

impl LineToCurveParams {
    /// Default relative radius tolerance (`1e-6`).
    pub const DEFAULT_RADIUS_TOLERANCE: f64 = 1e-6;
    /// Default maximum angle between consecutive vertices in radians (`45.01` degrees).
    pub const DEFAULT_MAX_ANGLE_RADIANS: f64 = 45.01 * MATH_PI / 180.0;
    /// Default maximum angular difference in radians (`0.01`).
    pub const DEFAULT_MAX_ANGLE_DIFFERENCE_RADIANS: f64 = 0.01;

    /// Creates default `LineToCurveParams` matching GEOS 3.15.1 defaults.
    #[inline]
    pub const fn new() -> Self {
        Self {
            radius_tolerance: Self::DEFAULT_RADIUS_TOLERANCE,
            max_angle_radians: Self::DEFAULT_MAX_ANGLE_RADIANS,
            max_angle_difference_radians: Self::DEFAULT_MAX_ANGLE_DIFFERENCE_RADIANS,
        }
    }

    /// Returns the relative radius tolerance (`LineToCurveParams::getRadiusTolerance`).
    #[inline]
    pub const fn radius_tolerance(&self) -> f64 {
        self.radius_tolerance
    }

    /// Returns the maximum angle in degrees between successive vertices
    /// (`LineToCurveParams::getMaxAngleDegrees`).
    #[inline]
    pub fn max_angle_degrees(&self) -> f64 {
        self.max_angle_radians * 180.0 / MATH_PI
    }

    /// Returns the maximum angle in radians between successive vertices
    /// (`LineToCurveParams::getMaxAngleRadians`).
    #[inline]
    pub const fn max_angle_radians(&self) -> f64 {
        self.max_angle_radians
    }

    /// Returns the maximum difference in radians between sequential angles along the same arc
    /// (`LineToCurveParams::getMaxAngleDifferenceRadians`).
    #[inline]
    pub const fn max_angle_difference_radians(&self) -> f64 {
        self.max_angle_difference_radians
    }

    /// Returns the maximum difference in degrees between sequential angles along the same arc.
    #[inline]
    pub fn max_angle_difference_degrees(&self) -> f64 {
        self.max_angle_difference_radians * 180.0 / MATH_PI
    }

    /// Sets the relative radius tolerance. Must be strictly positive (`> 0.0`).
    pub fn set_radius_tolerance(&mut self, tol: f64) -> GeosResult<&mut Self> {
        if tol <= 0.0 || tol.is_nan() {
            return Err(GeosError::illegal_argument(
                "Radius tolerance must be positive",
            ));
        }
        self.radius_tolerance = tol;
        Ok(self)
    }

    /// Sets the maximum sequential angle difference in radians. Must be strictly positive (`> 0.0`).
    pub fn set_max_angle_difference_radians(&mut self, tol: f64) -> GeosResult<&mut Self> {
        if tol <= 0.0 || tol.is_nan() {
            return Err(GeosError::illegal_argument(
                "Angle tolerance must be positive",
            ));
        }
        self.max_angle_difference_radians = tol;
        Ok(self)
    }

    /// Sets the maximum sequential angle difference in degrees. Must be strictly positive (`> 0.0`).
    pub fn set_max_angle_difference_degrees(&mut self, tol: f64) -> GeosResult<&mut Self> {
        self.set_max_angle_difference_radians(tol * MATH_PI / 180.0)
    }

    /// Sets the maximum angular step between successive vertices in degrees.
    /// Must be strictly positive (`> 0.0`).
    pub fn set_max_step_degrees(&mut self, tol: f64) -> GeosResult<&mut Self> {
        if tol <= 0.0 || tol.is_nan() {
            return Err(GeosError::illegal_argument(
                "Angle step tolerance must be positive",
            ));
        }
        self.max_angle_radians = tol * MATH_PI / 180.0;
        Ok(self)
    }

    /// Builder-style setter for `radius_tolerance` (`> 0.0`).
    pub fn with_radius_tolerance(mut self, tol: f64) -> GeosResult<Self> {
        self.set_radius_tolerance(tol)?;
        Ok(self)
    }

    /// Builder-style setter for `max_angle_difference_radians` (`> 0.0`).
    pub fn with_max_angle_difference_radians(mut self, tol: f64) -> GeosResult<Self> {
        self.set_max_angle_difference_radians(tol)?;
        Ok(self)
    }

    /// Builder-style setter for `max_angle_difference_degrees` (`> 0.0`).
    pub fn with_max_angle_difference_degrees(mut self, tol: f64) -> GeosResult<Self> {
        self.set_max_angle_difference_degrees(tol)?;
        Ok(self)
    }

    /// Builder-style setter for `max_step_degrees` (`> 0.0`).
    pub fn with_max_step_degrees(mut self, tol: f64) -> GeosResult<Self> {
        self.set_max_step_degrees(tol)?;
        Ok(self)
    }
}

impl Default for LineToCurveParams {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn curve_to_line_params_defaults_validation_and_step_size() {
        let p = CurveToLineParams::default();
        assert_eq!(p.max_step_degrees(), 4.0);
        assert!(p.max_deviation().is_infinite());
        assert_eq!(p.step_size_degrees_for_radius(10.0), 4.0);
        assert_eq!(p.step_size_degrees_for_radius(f64::INFINITY), 4.0);

        let dev = CurveToLineParams::from_max_deviation(0.5).unwrap();
        assert!(dev.max_step_degrees().is_infinite());
        assert_eq!(dev.max_deviation(), 0.5);
        // For radius = 1.0, deviation_ratio = 0.5, acos(0.5) = pi/3 -> 120 degrees
        assert!((dev.step_size_degrees_for_radius(1.0) - 120.0).abs() < 1e-12);
        // For radius = 0.25, deviation_ratio = -1.0 < 0 -> 180 degrees
        assert_eq!(dev.step_size_degrees_for_radius(0.25), 180.0);

        let step = CurveToLineParams::from_step_size_degrees(15.0).unwrap();
        assert_eq!(step.step_size_degrees_for_radius(10.0), 15.0);

        // Non-positive and NaN rejected
        assert!(CurveToLineParams::from_step_size_degrees(0.0).is_err());
        assert!(CurveToLineParams::from_step_size_degrees(-1.0).is_err());
        assert!(CurveToLineParams::from_step_size_degrees(f64::NAN).is_err());
        assert!(CurveToLineParams::from_max_deviation(0.0).is_err());
        assert!(CurveToLineParams::from_max_deviation(-0.1).is_err());
        assert!(CurveToLineParams::from_max_deviation(f64::NAN).is_err());
    }

    #[test]
    fn line_to_curve_params_defaults_and_validation() {
        let mut p = LineToCurveParams::default();
        assert_eq!(p.radius_tolerance(), 1e-6);
        assert!((p.max_angle_degrees() - 45.01).abs() < 1e-12);
        assert_eq!(p.max_angle_difference_radians(), 0.01);

        p.set_radius_tolerance(1e-4).unwrap();
        assert_eq!(p.radius_tolerance(), 1e-4);

        p.set_max_step_degrees(30.0).unwrap();
        assert!((p.max_angle_degrees() - 30.0).abs() < 1e-12);
        assert!((p.max_angle_radians() - MATH_PI / 6.0).abs() < 1e-12);

        p.set_max_angle_difference_degrees(5.0).unwrap();
        assert!((p.max_angle_difference_degrees() - 5.0).abs() < 1e-12);

        // Non-positive and NaN rejected
        assert!(p.set_radius_tolerance(0.0).is_err());
        assert!(p.set_radius_tolerance(-1.0).is_err());
        assert!(p.set_radius_tolerance(f64::NAN).is_err());
        assert!(p.set_max_step_degrees(0.0).is_err());
        assert!(p.set_max_step_degrees(-5.0).is_err());
        assert!(p.set_max_step_degrees(f64::NAN).is_err());
        assert!(p.set_max_angle_difference_radians(0.0).is_err());
        assert!(p.set_max_angle_difference_degrees(-1.0).is_err());
        assert!(p.set_max_angle_difference_degrees(f64::NAN).is_err());
    }
}
