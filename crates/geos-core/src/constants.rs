//! Foundational numerical and sentinel constants matching GEOS 3.15.1 (`include/geos/constants.h`).

/// Mathematical constant pi (`MATH_PI` in GEOS C++).
pub const MATH_PI: f64 = std::f64::consts::PI;

/// Canonical IEEE-754 quiet NaN bit pattern used by GEOS (e.g., WKB Point Empty).
pub const QUIET_NAN_BITS: u64 = 0x7ff8_0000_0000_0000;

/// Quiet NaN (`DoubleNotANumber` in GEOS C++).
pub const DOUBLE_NOT_A_NUMBER: f64 = f64::NAN;

/// Maximum finite `f64` value (`DoubleMax` in GEOS C++).
pub const DOUBLE_MAX: f64 = f64::MAX;

/// Positive infinity (`DoubleInfinity` in GEOS C++).
pub const DOUBLE_INFINITY: f64 = f64::INFINITY;

/// Negative infinity (`DoubleNegInfinity` in GEOS C++).
pub const DOUBLE_NEG_INFINITY: f64 = f64::NEG_INFINITY;

/// Machine epsilon for `f64` (`DoubleEpsilon` in GEOS C++).
pub const DOUBLE_EPSILON: f64 = f64::EPSILON;

/// Sentinel indicating an absent coordinate index (`NO_COORD_INDEX` in GEOS C++).
pub const NO_COORD_INDEX: usize = usize::MAX;

/// Sentinel indicating an unknown index (`INDEX_UNKNOWN` in GEOS C++).
pub const INDEX_UNKNOWN: usize = usize::MAX;

/// GEOS upstream library version migrated by this workspace.
pub const GEOS_VERSION: &str = "3.15.1";

/// GEOS upstream major version number.
pub const GEOS_VERSION_MAJOR: u32 = 3;

/// GEOS upstream minor version number.
pub const GEOS_VERSION_MINOR: u32 = 15;

/// GEOS upstream patch version number.
pub const GEOS_VERSION_PATCH: u32 = 1;

/// GEOS C API parity version string.
pub const GEOS_CAPI_VERSION: &str = "1.21.2";

/// Upstream JTS port version string.
pub const JTS_PORT_VERSION: &str = "1.20.0";

/// Returns an `f64` quiet NaN with the exact canonical IEEE-754 bit pattern `0x7ff8000000000000`.
#[inline]
pub fn quiet_nan() -> f64 {
    f64::from_bits(QUIET_NAN_BITS)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numeric_constants_match_ieee754_and_geos() {
        assert_eq!(MATH_PI.to_bits(), 0x4009_21fb_5444_2d18);
        assert!(DOUBLE_NOT_A_NUMBER.is_nan());
        assert!(quiet_nan().is_nan());
        assert_eq!(quiet_nan().to_bits(), QUIET_NAN_BITS);
        assert_eq!(DOUBLE_MAX, f64::MAX);
        assert!(DOUBLE_INFINITY.is_infinite() && DOUBLE_INFINITY.is_sign_positive());
        assert!(DOUBLE_NEG_INFINITY.is_infinite() && DOUBLE_NEG_INFINITY.is_sign_negative());
        assert_eq!(DOUBLE_EPSILON, f64::EPSILON);
        assert_eq!(NO_COORD_INDEX, usize::MAX);
        assert_eq!(INDEX_UNKNOWN, usize::MAX);
        assert_eq!(GEOS_VERSION, "3.15.1");
        assert_eq!(GEOS_CAPI_VERSION, "1.21.2");
        assert_eq!(JTS_PORT_VERSION, "1.20.0");
    }
}
