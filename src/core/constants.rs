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

/// `geos-rs` crate SemVer version string (`Cargo.toml`).
pub const CRATE_VERSION: &str = env!("CARGO_PKG_VERSION");

/// GEOS upstream library version migrated by this workspace (`"3.15.1"`).
pub const GEOS_VERSION: &str = "3.15.1";

/// GEOS upstream major version number (`Version.txt`: `GEOS_VERSION_MAJOR=3`).
pub const GEOS_VERSION_MAJOR: u32 = 3;

/// GEOS upstream minor version number (`Version.txt`: `GEOS_VERSION_MINOR=15`).
pub const GEOS_VERSION_MINOR: u32 = 15;

/// GEOS upstream patch version number (`Version.txt`: `GEOS_VERSION_PATCH=1`).
pub const GEOS_VERSION_PATCH: u32 = 1;

/// Major GEOS C-API version (`CURRENT - AGE = 22 - 21 = 1`).
pub const GEOS_CAPI_VERSION_MAJOR: u32 = 1;

/// Minor GEOS C-API version (`AGE = 21`).
pub const GEOS_CAPI_VERSION_MINOR: u32 = 21;

/// Patch GEOS C-API version (`REVISION = 2`).
pub const GEOS_CAPI_VERSION_PATCH: u32 = 2;

/// Combined GEOS + C-API version string returned by `GEOSversion()` (`"3.15.1-CAPI-1.21.2"`).
pub const GEOS_CAPI_VERSION: &str = "3.15.1-CAPI-1.21.2";

/// First supported C-API interface number (`GEOS_CAPI_FIRST_INTERFACE`).
pub const GEOS_CAPI_FIRST_INTERFACE: u32 = GEOS_CAPI_VERSION_MAJOR;

/// Last supported C-API interface number (`GEOS_CAPI_LAST_INTERFACE`).
pub const GEOS_CAPI_LAST_INTERFACE: u32 = GEOS_CAPI_VERSION_MAJOR + GEOS_CAPI_VERSION_MINOR;

/// Ported JTS version string returned by `GEOSjtsport()` (`"1.20.0"`).
pub const GEOS_JTS_PORT: &str = "1.20.0";

/// Alias for [`GEOS_JTS_PORT`].
pub const JTS_PORT_VERSION: &str = GEOS_JTS_PORT;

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
        assert_eq!(CRATE_VERSION, env!("CARGO_PKG_VERSION"));
        assert_eq!(GEOS_VERSION, "3.15.1");
        assert_eq!(GEOS_CAPI_VERSION, "3.15.1-CAPI-1.21.2");
        assert_eq!(GEOS_JTS_PORT, "1.20.0");
        assert_eq!(JTS_PORT_VERSION, "1.20.0");
    }
}
