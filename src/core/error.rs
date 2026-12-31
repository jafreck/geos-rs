//! Unified error hierarchy replacing all GEOS C++ exception classes.
//!
//! Covers `GEOSException`, `AssertionFailedException`, `IllegalArgumentException`,
//! `IllegalStateException`, `TopologyException`, `UnsupportedOperationException`,
//! `NotRepresentableException`, `LocateFailureException`, `ParseException`, and
//! `InterruptedException`.

use std::error::Error;
use std::fmt;

/// Convenience result alias using [`GeosError`].
pub type GeosResult<T> = std::result::Result<T, GeosError>;

/// Lightweight 2D/3D coordinate payload stored in [`GeosError::Topology`].
///
/// Mirrors `geos::util::TopologyException::pt` without creating a circular dependency
/// on geometry coordinate modules.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ErrorCoord {
    /// X coordinate value.
    pub x: f64,
    /// Y coordinate value.
    pub y: f64,
    /// Optional Z coordinate value (`None` when absent or `NaN`).
    pub z: Option<f64>,
}

impl ErrorCoord {
    /// Creates a 2D coordinate payload.
    #[inline]
    pub const fn xy(x: f64, y: f64) -> Self {
        Self { x, y, z: None }
    }

    /// Creates a 3D coordinate payload (dropping `z` when it is `NaN`, matching GEOS C++).
    #[inline]
    pub fn xyz(x: f64, y: f64, z: f64) -> Self {
        Self {
            x,
            y,
            z: if z.is_nan() { None } else { Some(z) },
        }
    }
}

impl fmt::Display for ErrorCoord {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.z {
            Some(z) if !z.is_nan() => write!(f, "{} {} {}", self.x, self.y, z),
            _ => write!(f, "{} {}", self.x, self.y),
        }
    }
}

/// Unified error type replacing all GEOS C++ exception classes.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum GeosError {
    /// Mirrors `geos::util::AssertionFailedException`.
    AssertionFailed(String),
    /// Mirrors `geos::util::IllegalArgumentException`.
    IllegalArgument(String),
    /// Mirrors `geos::util::IllegalStateException`.
    IllegalState(String),
    /// Mirrors `geos::util::TopologyException`.
    Topology {
        /// Human-readable topology error description.
        message: String,
        /// Optional coordinate where the topology error occurred.
        coord: Option<ErrorCoord>,
    },
    /// Mirrors `geos::util::UnsupportedOperationException`.
    UnsupportedOperation(String),
    /// Mirrors `geos::algorithm::NotRepresentableException`.
    NotRepresentable(String),
    /// Mirrors `geos::triangulate::quadedge::LocateFailureException`.
    LocateFailure(String),
    /// Mirrors `geos::io::ParseException`.
    Parse(String),
    /// Mirrors `geos::util::InterruptedException`.
    Interrupted(String),
    /// Mirrors base `geos::util::GEOSException`.
    Generic(String),
}

impl GeosError {
    /// Default message for `NotRepresentableException()`.
    pub const DEFAULT_NOT_REPRESENTABLE_MSG: &'static str =
        "Projective point not representable on the Cartesian plane.";

    /// Default message for `InterruptedException()`.
    pub const DEFAULT_INTERRUPTED_MSG: &'static str = "Interrupted!";

    /// Default message for `GEOSException()`.
    pub const DEFAULT_UNKNOWN_MSG: &'static str = "Unknown error";

    /// Creates an [`GeosError::AssertionFailed`] error.
    #[inline]
    pub fn assertion_failed(msg: impl Into<String>) -> Self {
        Self::AssertionFailed(msg.into())
    }

    /// Creates an [`GeosError::IllegalArgument`] error.
    #[inline]
    pub fn illegal_argument(msg: impl Into<String>) -> Self {
        Self::IllegalArgument(msg.into())
    }

    /// Creates an [`GeosError::IllegalState`] error.
    #[inline]
    pub fn illegal_state(msg: impl Into<String>) -> Self {
        Self::IllegalState(msg.into())
    }

    /// Creates a [`GeosError::Topology`] error without an associated coordinate.
    #[inline]
    pub fn topology(msg: impl Into<String>) -> Self {
        Self::Topology {
            message: msg.into(),
            coord: None,
        }
    }

    /// Creates a [`GeosError::Topology`] error at a 2D coordinate.
    #[inline]
    pub fn topology_at_xy(msg: impl Into<String>, x: f64, y: f64) -> Self {
        Self::Topology {
            message: msg.into(),
            coord: Some(ErrorCoord::xy(x, y)),
        }
    }

    /// Creates a [`GeosError::Topology`] error at a 3D coordinate.
    #[inline]
    pub fn topology_at_xyz(msg: impl Into<String>, x: f64, y: f64, z: f64) -> Self {
        Self::Topology {
            message: msg.into(),
            coord: Some(ErrorCoord::xyz(x, y, z)),
        }
    }

    /// Creates an [`GeosError::UnsupportedOperation`] error.
    #[inline]
    pub fn unsupported_operation(msg: impl Into<String>) -> Self {
        Self::UnsupportedOperation(msg.into())
    }

    /// Creates a [`GeosError::NotRepresentable`] error with GEOS's default message.
    #[inline]
    pub fn not_representable() -> Self {
        Self::NotRepresentable(Self::DEFAULT_NOT_REPRESENTABLE_MSG.to_owned())
    }

    /// Creates a [`GeosError::NotRepresentable`] error with a custom message.
    #[inline]
    pub fn not_representable_msg(msg: impl Into<String>) -> Self {
        Self::NotRepresentable(msg.into())
    }

    /// Creates a [`GeosError::LocateFailure`] error.
    #[inline]
    pub fn locate_failure(msg: impl Into<String>) -> Self {
        Self::LocateFailure(msg.into())
    }

    /// Creates a [`GeosError::Parse`] error.
    #[inline]
    pub fn parse(msg: impl Into<String>) -> Self {
        Self::Parse(msg.into())
    }

    /// Creates a [`GeosError::Parse`] error matching `ParseException(msg, var)`.
    #[inline]
    pub fn parse_with_var(msg: &str, var: &str) -> Self {
        Self::Parse(format!("{msg}: '{var}'"))
    }

    /// Creates a [`GeosError::Parse`] error matching `ParseException(msg, num)`.
    #[inline]
    pub fn parse_with_num(msg: &str, num: f64) -> Self {
        Self::Parse(format!("{msg}: '{num}'"))
    }

    /// Creates an [`GeosError::Interrupted`] error with GEOS's default message.
    #[inline]
    pub fn interrupted() -> Self {
        Self::Interrupted(Self::DEFAULT_INTERRUPTED_MSG.to_owned())
    }

    /// Creates an [`GeosError::Interrupted`] error with a custom message.
    #[inline]
    pub fn interrupted_msg(msg: impl Into<String>) -> Self {
        Self::Interrupted(msg.into())
    }

    /// Creates a [`GeosError::Generic`] error.
    #[inline]
    pub fn generic(msg: impl Into<String>) -> Self {
        Self::Generic(msg.into())
    }

    /// Creates a [`GeosError::Generic`] error matching default `GEOSException()`.
    #[inline]
    pub fn unknown() -> Self {
        Self::Generic(Self::DEFAULT_UNKNOWN_MSG.to_owned())
    }

    /// Returns the GEOS C++ exception class name corresponding to this variant.
    #[inline]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::AssertionFailed(_) => "AssertionFailedException",
            Self::IllegalArgument(_) => "IllegalArgumentException",
            Self::IllegalState(_) => "IllegalStateException",
            Self::Topology { .. } => "TopologyException",
            Self::UnsupportedOperation(_) => "UnsupportedOperationException",
            Self::NotRepresentable(_) => "NotRepresentableException",
            Self::LocateFailure(_) => "LocateFailureException",
            Self::Parse(_) => "ParseException",
            Self::Interrupted(_) => "InterruptedException",
            Self::Generic(_) => "GEOSException",
        }
    }

    /// Returns the inner error message without the exception-name prefix.
    #[inline]
    pub fn message(&self) -> &str {
        match self {
            Self::AssertionFailed(m)
            | Self::IllegalArgument(m)
            | Self::IllegalState(m)
            | Self::Topology { message: m, .. }
            | Self::UnsupportedOperation(m)
            | Self::NotRepresentable(m)
            | Self::LocateFailure(m)
            | Self::Parse(m)
            | Self::Interrupted(m)
            | Self::Generic(m) => m,
        }
    }

    /// Returns the coordinate attached to a [`GeosError::Topology`] error, if any.
    #[inline]
    pub const fn topology_coord(&self) -> Option<ErrorCoord> {
        match self {
            Self::Topology { coord, .. } => *coord,
            _ => None,
        }
    }
}

impl fmt::Display for GeosError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::AssertionFailed(msg) => write!(f, "AssertionFailedException: {msg}"),
            Self::IllegalArgument(msg) => write!(f, "IllegalArgumentException: {msg}"),
            Self::IllegalState(msg) => write!(f, "IllegalStateException: {msg}"),
            Self::Topology {
                message,
                coord: Some(pt),
            } => write!(f, "TopologyException: {message} at {pt}"),
            Self::Topology {
                message,
                coord: None,
            } => write!(f, "TopologyException: {message}"),
            Self::UnsupportedOperation(msg) => write!(f, "UnsupportedOperationException: {msg}"),
            Self::NotRepresentable(msg) => write!(f, "NotRepresentableException: {msg}"),
            Self::LocateFailure(msg) => write!(f, "LocateFailureException: {msg}"),
            Self::Parse(msg) => write!(f, "ParseException: {msg}"),
            Self::Interrupted(msg) => write!(f, "InterruptedException: {msg}"),
            Self::Generic(msg) => f.write_str(msg),
        }
    }
}

impl Error for GeosError {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn display_matches_geos_cpp_exceptions() {
        assert_eq!(
            GeosError::assertion_failed("bad state").to_string(),
            "AssertionFailedException: bad state"
        );
        assert_eq!(
            GeosError::illegal_argument("empty geometry").to_string(),
            "IllegalArgumentException: empty geometry"
        );
        assert_eq!(
            GeosError::illegal_state("not initialized").to_string(),
            "IllegalStateException: not initialized"
        );
        assert_eq!(
            GeosError::topology("side location conflict").to_string(),
            "TopologyException: side location conflict"
        );
        assert_eq!(
            GeosError::topology_at_xy("side location conflict", 1.5, 2.5).to_string(),
            "TopologyException: side location conflict at 1.5 2.5"
        );
        assert_eq!(
            GeosError::topology_at_xyz("side location conflict", 1.5, 2.5, 3.5).to_string(),
            "TopologyException: side location conflict at 1.5 2.5 3.5"
        );
        assert_eq!(
            GeosError::topology_at_xyz("side location conflict", 1.5, 2.5, f64::NAN).to_string(),
            "TopologyException: side location conflict at 1.5 2.5"
        );
        assert_eq!(
            GeosError::unsupported_operation("curved not supported").to_string(),
            "UnsupportedOperationException: curved not supported"
        );
        assert_eq!(
            GeosError::not_representable().to_string(),
            "NotRepresentableException: Projective point not representable on the Cartesian plane."
        );
        assert_eq!(
            GeosError::not_representable_msg("w is zero").to_string(),
            "NotRepresentableException: w is zero"
        );
        assert_eq!(
            GeosError::locate_failure("too many iterations").to_string(),
            "LocateFailureException: too many iterations"
        );
        assert_eq!(
            GeosError::parse("Expected number").to_string(),
            "ParseException: Expected number"
        );
        assert_eq!(
            GeosError::parse_with_var("Expected number but encountered", "FOO").to_string(),
            "ParseException: Expected number but encountered: 'FOO'"
        );
        assert_eq!(
            GeosError::parse_with_num("Invalid value", 42.5).to_string(),
            "ParseException: Invalid value: '42.5'"
        );
        assert_eq!(
            GeosError::interrupted().to_string(),
            "InterruptedException: Interrupted!"
        );
        assert_eq!(GeosError::unknown().to_string(), "Unknown error");
        assert_eq!(GeosError::generic("custom").to_string(), "custom");
    }

    #[test]
    fn accessors_and_error_trait() {
        let err = GeosError::topology_at_xy("conflict", 10.0, 20.0);
        assert_eq!(err.name(), "TopologyException");
        assert_eq!(err.message(), "conflict");
        assert_eq!(err.topology_coord(), Some(ErrorCoord::xy(10.0, 20.0)));

        let boxed: Box<dyn Error> = Box::new(err);
        assert_eq!(boxed.to_string(), "TopologyException: conflict at 10 20");
        assert!(boxed.source().is_none());

        let other = GeosError::illegal_argument("x");
        assert_eq!(other.topology_coord(), None);
        assert_eq!(other.name(), "IllegalArgumentException");
    }
}
