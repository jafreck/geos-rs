//! Coordinate precision model (`geos::geom::PrecisionModel`) matching GEOS 3.15.1
//! (`include/geos/geom/PrecisionModel.h` and `src/geom/PrecisionModel.cpp`).

use std::cmp::Ordering;
use std::fmt;

use crate::core::constants::DOUBLE_NOT_A_NUMBER;
use crate::core::coord::Coord;
use crate::core::util;

/// Tolerance used to snap nearly integral scale or grid size to exact integers
/// (`GRIDSIZE_INTEGER_TOLERANCE` in `PrecisionModel.cpp`).
const GRIDSIZE_INTEGER_TOLERANCE: f64 = 1e-5;

/// Precision model categories supported by GEOS (`PrecisionModel::Type`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum PrecisionModelType {
    /// Fixed decimal precision defined by a scale factor / grid size.
    Fixed,
    /// Full IEEE-754 double precision (default).
    #[default]
    Floating,
    /// IEEE-754 single precision (`f32`).
    FloatingSingle,
}

/// Specifies the precision model (allowable coordinate grid) of a geometry.
///
/// Supports `Floating` (full `f64`), `FloatingSingle` (`f32` rounded back to `f64`),
/// and `Fixed` (asymmetric arithmetic rounding).
#[derive(Debug, Clone, Copy)]
pub struct PrecisionModel {
    model_type: PrecisionModelType,
    scale: f64,
    grid_size: f64,
}

impl PrecisionModel {
    /// Maximum precise integer value representable in IEEE-754 double (`2^53`).
    ///
    /// Mirrors `PrecisionModel::maximumPreciseValue`.
    pub const MAXIMUM_PRECISE_VALUE: f64 = 9_007_199_254_740_992.0;

    /// Creates a `FLOATING` precision model (default).
    #[inline]
    pub const fn new() -> Self {
        Self {
            model_type: PrecisionModelType::Floating,
            scale: 0.0,
            grid_size: 0.0,
        }
    }

    /// Creates a `FLOATING` precision model.
    #[inline]
    pub const fn floating() -> Self {
        Self::new()
    }

    /// Creates a `FLOATING_SINGLE` precision model.
    #[inline]
    pub const fn floating_single() -> Self {
        Self::from_type(PrecisionModelType::FloatingSingle)
    }

    /// Creates a precision model with an explicit [`PrecisionModelType`].
    ///
    /// Matches `PrecisionModel(Type)`: sets `scale = 1.0` and `grid_size = 1.0`.
    #[inline]
    pub const fn from_type(model_type: PrecisionModelType) -> Self {
        Self {
            model_type,
            scale: 1.0,
            grid_size: 1.0,
        }
    }

    /// Creates a `FIXED` precision model with the given `scale` factor.
    ///
    /// A negative `scale` specifies an exact grid size (e.g., `-1000.0` sets grid size `1000`
    /// and scale `0.001`), matching `PrecisionModel(double newScale)`.
    pub fn fixed(scale: f64) -> Self {
        let mut pm = Self {
            model_type: PrecisionModelType::Fixed,
            scale: 0.0,
            grid_size: 0.0,
        };
        pm.set_scale(scale);
        pm
    }

    /// Creates a `FIXED` precision model with deprecated (ignored) X/Y offsets.
    ///
    /// Mirrors `PrecisionModel(double newScale, double newOffsetX, double newOffsetY)`.
    #[inline]
    pub fn fixed_with_offsets(scale: f64, _offset_x: f64, _offset_y: f64) -> Self {
        Self::fixed(scale)
    }

    /// Creates a `PrecisionModel` from a C-API `grid_size` parameter:
    /// finite `grid_size > 0.0` with a finite reciprocal scale produces
    /// `PrecisionModel::fixed(1.0 / grid_size)`, otherwise `Floating`.
    #[inline]
    pub fn from_grid_size(grid_size: f64) -> Self {
        if grid_size > 0.0 && grid_size.is_finite() {
            let scale = 1.0 / grid_size;
            if scale.is_finite() {
                return Self::fixed(scale);
            }
        }
        Self::floating()
    }

    /// Rounds `val` to this precision model's grid using exact GEOS asymmetric arithmetic rounding.
    ///
    /// Mirrors `PrecisionModel::makePrecise(double)`.
    #[inline]
    pub fn make_precise(&self, val: f64) -> f64 {
        match self.model_type {
            PrecisionModelType::FloatingSingle => (val as f32) as f64,
            PrecisionModelType::Fixed => {
                if self.grid_size > 1.0 {
                    util::round(val / self.grid_size) * self.grid_size
                } else if self.scale != 0.0 {
                    util::round(val * self.scale) / self.scale
                } else {
                    val
                }
            }
            PrecisionModelType::Floating => val,
        }
    }

    /// Rounds the X and Y ordinates of `coord` in place to this precision model's grid.
    ///
    /// Mirrors `PrecisionModel::makePrecise(CoordinateXY&)`.
    #[inline]
    pub fn make_precise_coord(&self, coord: &mut impl Coord) {
        if self.model_type == PrecisionModelType::Floating {
            return;
        }
        coord.set_x(self.make_precise(coord.x()));
        coord.set_y(self.make_precise(coord.y()));
    }

    /// Returns `true` if this precision model is `Floating` or `FloatingSingle`.
    #[inline]
    pub const fn is_floating(&self) -> bool {
        matches!(
            self.model_type,
            PrecisionModelType::Floating | PrecisionModelType::FloatingSingle
        )
    }

    /// Returns the maximum number of significant digits provided by this precision model.
    ///
    /// Mirrors `PrecisionModel::getMaximumSignificantDigits()`.
    pub fn maximum_significant_digits(&self) -> i32 {
        match self.model_type {
            PrecisionModelType::Floating => 16,
            PrecisionModelType::FloatingSingle => 6,
            PrecisionModelType::Fixed => {
                let dgtsd = self.scale.ln() / 10.0_f64.ln();
                if dgtsd > 0.0 {
                    dgtsd.ceil() as i32
                } else {
                    dgtsd.floor() as i32
                }
            }
        }
    }

    /// Returns the [`PrecisionModelType`] of this model.
    #[inline]
    pub const fn model_type(&self) -> PrecisionModelType {
        self.model_type
    }

    /// Returns the multiplying scale factor.
    #[inline]
    pub const fn scale(&self) -> f64 {
        self.scale
    }

    /// Returns the grid size for a `Fixed` precision model, or `NaN` for floating models.
    ///
    /// Mirrors `PrecisionModel::getGridSize()`.
    #[inline]
    pub fn grid_size(&self) -> f64 {
        if self.is_floating() {
            DOUBLE_NOT_A_NUMBER
        } else if self.grid_size != 0.0 {
            self.grid_size
        } else {
            1.0 / self.scale
        }
    }

    /// Deprecated X-offset (always `0.0`).
    #[inline]
    pub const fn offset_x(&self) -> f64 {
        0.0
    }

    /// Deprecated Y-offset (always `0.0`).
    #[inline]
    pub const fn offset_y(&self) -> f64 {
        0.0
    }

    /// Compares this precision model against `other` by [`Self::maximum_significant_digits`].
    ///
    /// Returns `-1`, `0`, or `1`, mirroring `PrecisionModel::compareTo`.
    #[inline]
    pub(crate) fn compare_to(&self, other: &Self) -> i32 {
        let a = self.maximum_significant_digits();
        let b = other.maximum_significant_digits();
        match a.cmp(&b) {
            Ordering::Less => -1,
            Ordering::Equal => 0,
            Ordering::Greater => 1,
        }
    }

    /// Sets `scale` and `grid_size` matching `PrecisionModel::setScale(double)`.
    fn set_scale(&mut self, new_scale: f64) {
        if new_scale == 0.0 {
            self.scale = 0.0;
            self.grid_size = 0.0;
            return;
        }
        if new_scale < 0.0 {
            self.scale = 1.0 / new_scale.abs();
        } else {
            self.scale = new_scale;
        }
        if self.scale < 1.0 {
            self.grid_size = Self::snap_to_int(1.0 / self.scale, GRIDSIZE_INTEGER_TOLERANCE);
        } else {
            self.scale = Self::snap_to_int(self.scale, GRIDSIZE_INTEGER_TOLERANCE);
            self.grid_size = 1.0 / self.scale;
        }
    }

    #[inline]
    fn snap_to_int(val: f64, tolerance: f64) -> f64 {
        let val_int = val.round();
        if (val - val_int).abs() < tolerance {
            val_int
        } else {
            val
        }
    }
}

impl Default for PrecisionModel {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl PartialEq for PrecisionModel {
    fn eq(&self, other: &Self) -> bool {
        if self.model_type != other.model_type {
            return false;
        }
        match self.model_type {
            PrecisionModelType::Floating | PrecisionModelType::FloatingSingle => true,
            PrecisionModelType::Fixed => self.scale == other.scale,
        }
    }
}

impl fmt::Display for PrecisionModel {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.model_type {
            PrecisionModelType::Floating => f.write_str("Floating"),
            PrecisionModelType::FloatingSingle => f.write_str("Floating-Single"),
            PrecisionModelType::Fixed => write!(
                f,
                "Fixed (Scale={} OffsetX={} OffsetY={})",
                self.scale,
                self.offset_x(),
                self.offset_y()
            ),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::coord::{Coordinate, CoordinateXY};

    #[test]
    fn floating_and_single_models() {
        let f = PrecisionModel::new();
        assert_eq!(f.model_type(), PrecisionModelType::Floating);
        assert!(f.is_floating());
        assert_eq!(f.maximum_significant_digits(), 16);
        assert!(f.grid_size().is_nan());
        assert_eq!(f.make_precise(1.234_567_890_123_456), 1.234_567_890_123_456);
        assert_eq!(f.to_string(), "Floating");

        let fs = PrecisionModel::floating_single();
        assert_eq!(fs.model_type(), PrecisionModelType::FloatingSingle);
        assert!(fs.is_floating());
        assert_eq!(fs.maximum_significant_digits(), 6);
        assert!(fs.grid_size().is_nan());
        let val = 1.234_567_890_123_456_f64;
        assert_eq!(fs.make_precise(val), (val as f32) as f64);
        assert_eq!(fs.to_string(), "Floating-Single");
        assert_ne!(f, fs);
    }

    #[test]
    fn fixed_make_precise_asymmetric_rounding() {
        let pm = PrecisionModel::fixed(1.0);
        assert!(!pm.is_floating());
        assert_eq!(pm.scale(), 1.0);
        assert_eq!(pm.grid_size(), 1.0);
        // Asymmetric rounding (Java Math.round): half rounds toward +inf
        assert_eq!(pm.make_precise(0.5), 1.0);
        assert_eq!(pm.make_precise(1.5), 2.0);
        assert_eq!(pm.make_precise(-0.5), 0.0);
        assert_eq!(pm.make_precise(-1.5), -1.0);
        assert_eq!(pm.make_precise(-1.6), -2.0);

        let pm10 = PrecisionModel::fixed(10.0);
        assert_eq!(pm10.make_precise(1.25), 1.3);
        assert_eq!(pm10.make_precise(-1.25), -1.2);
        assert_eq!(pm10.maximum_significant_digits(), 1);

        let pm1000 = PrecisionModel::fixed(1000.0);
        assert_eq!(pm1000.maximum_significant_digits(), 3);
        assert!((pm1000.grid_size() - 0.001).abs() < 1e-15);
    }

    #[test]
    fn fixed_large_grid_size_and_negative_scale() {
        // Negative scale sets explicit grid size
        let pm_neg = PrecisionModel::fixed(-1000.0);
        assert_eq!(pm_neg.grid_size(), 1000.0);
        assert_eq!(pm_neg.scale(), 0.001);
        assert_eq!(pm_neg.make_precise(1500.0), 2000.0);
        assert_eq!(pm_neg.make_precise(-1500.0), -1000.0);
        assert_eq!(pm_neg.maximum_significant_digits(), -3);

        // Scale < 1 snaps reciprocal grid size to exact integer
        let pm_frac = PrecisionModel::fixed(1.0 / 100.0);
        assert_eq!(pm_frac.grid_size(), 100.0);
        assert_eq!(pm_frac.make_precise(250.0), 300.0);

        // Nearly-integral scale snaps to exact integer (e.g. 1.0 / 0.1 == 10.0)
        let pm_grid = PrecisionModel::from_grid_size(0.1);
        assert_eq!(pm_grid.scale(), 10.0);
        assert_eq!(pm_grid.grid_size(), 0.1);
        assert_eq!(pm_grid.make_precise(1.25), 1.3);

        // Scale == 0 is a no-op
        let pm_zero = PrecisionModel::fixed(0.0);
        assert_eq!(pm_zero.make_precise(1.2345), 1.2345);
    }

    #[test]
    fn make_precise_coord_preserves_z() {
        let pm = PrecisionModel::fixed(10.0);
        let mut c = Coordinate::new_xyz(1.26, -1.25, 99.999);
        pm.make_precise_coord(&mut c);
        assert_eq!(c.x, 1.3);
        assert_eq!(c.y, -1.2);
        assert_eq!(c.z, 99.999);

        let mut xy = CoordinateXY::new(0.49, 0.5);
        PrecisionModel::fixed(1.0).make_precise_coord(&mut xy);
        assert_eq!(xy, CoordinateXY::new(0.0, 1.0));
    }

    #[test]
    fn compare_to_and_display() {
        let pm_float = PrecisionModel::floating();
        let pm_single = PrecisionModel::floating_single();
        let pm_fixed = PrecisionModel::fixed(100.0);
        assert_eq!(pm_float.compare_to(&pm_single), 1);
        assert_eq!(pm_single.compare_to(&pm_float), -1);
        assert_eq!(pm_fixed.compare_to(&PrecisionModel::fixed(100.0)), 0);
        assert_eq!(
            pm_fixed.to_string(),
            "Fixed (Scale=100 OffsetX=0 OffsetY=0)"
        );
    }
}
