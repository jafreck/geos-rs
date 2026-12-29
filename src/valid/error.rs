//! Geometry topology validation errors (`geos::operation::valid::TopologyValidationError`)
//! matching GEOS 3.15.1 (`include/geos/operation/valid/TopologyValidationError.h` and
//! `src/operation/valid/TopologyValidationError.cpp`).

use std::fmt;

use crate::core::CoordinateXY;

/// Sentinel code indicating no invalid intersection was detected
/// (`TopologyValidationError::oNoInvalidIntersection`).
pub const NO_INVALID_INTERSECTION: i32 = -1;

/// Enumeration of OGC geometry topology validation error kinds
/// (`geos::operation::valid::TopologyValidationError::errorEnum`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(i32)]
pub enum TopologyValidationErrorType {
    /// Generic topology validation error (`eError = 0`).
    Error = 0,
    /// Repeated point (`eRepeatedPoint = 1`).
    RepeatedPoint = 1,
    /// Hole lies outside shell (`eHoleOutsideShell = 2`).
    HoleOutsideShell = 2,
    /// Holes are nested (`eNestedHoles = 3`).
    NestedHoles = 3,
    /// Interior is disconnected (`eDisconnectedInterior = 4`).
    DisconnectedInterior = 4,
    /// Self-intersection (`eSelfIntersection = 5`).
    SelfIntersection = 5,
    /// Ring self-intersection (`eRingSelfIntersection = 6`).
    RingSelfIntersection = 6,
    /// Nested shells (`eNestedShells = 7`).
    NestedShells = 7,
    /// Duplicate rings (`eDuplicatedRings = 8`).
    DuplicatedRings = 8,
    /// Too few points in geometry component (`eTooFewPoints = 9`).
    TooFewPoints = 9,
    /// Invalid coordinate (NaN or infinite) (`eInvalidCoordinate = 10`).
    InvalidCoordinate = 10,
    /// Ring is not closed (`eRingNotClosed = 11`).
    RingNotClosed = 11,
}

impl TopologyValidationErrorType {
    /// Returns the exact GEOS 3.15.1 diagnostic message string for this error type
    /// (`TopologyValidationError::errMsg`).
    #[inline]
    pub const fn message(self) -> &'static str {
        match self {
            Self::Error => "Topology Validation Error",
            Self::RepeatedPoint => "Repeated Point",
            Self::HoleOutsideShell => "Hole lies outside shell",
            Self::NestedHoles => "Holes are nested",
            Self::DisconnectedInterior => "Interior is disconnected",
            Self::SelfIntersection => "Self-intersection",
            Self::RingSelfIntersection => "Ring Self-intersection",
            Self::NestedShells => "Nested shells",
            Self::DuplicatedRings => "Duplicate Rings",
            Self::TooFewPoints => "Too few points in geometry component",
            Self::InvalidCoordinate => "Invalid Coordinate",
            Self::RingNotClosed => "Ring is not closed",
        }
    }

    /// Returns the integer error code matching `TopologyValidationError::errorEnum`.
    #[inline]
    pub const fn as_i32(self) -> i32 {
        self as i32
    }

    /// Converts an integer error code from `TopologyValidationError::errorEnum` to a
    /// [`TopologyValidationErrorType`], returning `None` for negative or unknown codes
    /// (including [`NO_INVALID_INTERSECTION`]).
    #[inline]
    pub const fn from_i32(code: i32) -> Option<Self> {
        match code {
            0 => Some(Self::Error),
            1 => Some(Self::RepeatedPoint),
            2 => Some(Self::HoleOutsideShell),
            3 => Some(Self::NestedHoles),
            4 => Some(Self::DisconnectedInterior),
            5 => Some(Self::SelfIntersection),
            6 => Some(Self::RingSelfIntersection),
            7 => Some(Self::NestedShells),
            8 => Some(Self::DuplicatedRings),
            9 => Some(Self::TooFewPoints),
            10 => Some(Self::InvalidCoordinate),
            11 => Some(Self::RingNotClosed),
            _ => None,
        }
    }
}

impl fmt::Display for TopologyValidationErrorType {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.message())
    }
}

/// Contains information about the nature and location of a geometry validation error
/// (`geos::operation::valid::TopologyValidationError`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TopologyValidationError {
    error_type: TopologyValidationErrorType,
    pt: CoordinateXY,
}

impl TopologyValidationError {
    /// Creates a `TopologyValidationError` with the given error type and 2D location.
    #[inline]
    pub const fn new(error_type: TopologyValidationErrorType, pt: CoordinateXY) -> Self {
        Self { error_type, pt }
    }

    /// Creates a `TopologyValidationError` with the given error type and a null coordinate
    /// (`CoordinateXY::NULL`).
    #[inline]
    pub const fn with_type(error_type: TopologyValidationErrorType) -> Self {
        Self {
            error_type,
            pt: CoordinateXY::NULL,
        }
    }

    /// Returns the validation error kind (`TopologyValidationError::getErrorType`).
    #[inline]
    pub const fn error_type(&self) -> TopologyValidationErrorType {
        self.error_type
    }

    /// Returns the integer error code matching `TopologyValidationError::getErrorType`.
    #[inline]
    pub const fn error_code(&self) -> i32 {
        self.error_type.as_i32()
    }

    /// Returns the 2D coordinate where the error occurred (may be null if unspecified)
    /// (`TopologyValidationError::getCoordinate`).
    #[inline]
    pub const fn coordinate(&self) -> &CoordinateXY {
        &self.pt
    }

    /// Returns the coordinate as `Some(CoordinateXY)` if non-null, or `None` if null.
    #[inline]
    pub fn coordinate_opt(&self) -> Option<CoordinateXY> {
        if self.pt.is_null() {
            None
        } else {
            Some(self.pt)
        }
    }

    /// Returns the exact GEOS 3.15.1 error description string
    /// (`TopologyValidationError::getMessage`).
    #[inline]
    pub const fn message(&self) -> &'static str {
        self.error_type.message()
    }
}

impl fmt::Display for TopologyValidationError {
    /// Formats the error matching `TopologyValidationError::toString()`:
    /// `"<message> at or near point <x> <y>"`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} at or near point {}", self.message(), self.pt)
    }
}

impl std::error::Error for TopologyValidationError {}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_error_types_codes_and_exact_geos_messages() {
        let cases = [
            (
                0,
                TopologyValidationErrorType::Error,
                "Topology Validation Error",
            ),
            (
                1,
                TopologyValidationErrorType::RepeatedPoint,
                "Repeated Point",
            ),
            (
                2,
                TopologyValidationErrorType::HoleOutsideShell,
                "Hole lies outside shell",
            ),
            (
                3,
                TopologyValidationErrorType::NestedHoles,
                "Holes are nested",
            ),
            (
                4,
                TopologyValidationErrorType::DisconnectedInterior,
                "Interior is disconnected",
            ),
            (
                5,
                TopologyValidationErrorType::SelfIntersection,
                "Self-intersection",
            ),
            (
                6,
                TopologyValidationErrorType::RingSelfIntersection,
                "Ring Self-intersection",
            ),
            (
                7,
                TopologyValidationErrorType::NestedShells,
                "Nested shells",
            ),
            (
                8,
                TopologyValidationErrorType::DuplicatedRings,
                "Duplicate Rings",
            ),
            (
                9,
                TopologyValidationErrorType::TooFewPoints,
                "Too few points in geometry component",
            ),
            (
                10,
                TopologyValidationErrorType::InvalidCoordinate,
                "Invalid Coordinate",
            ),
            (
                11,
                TopologyValidationErrorType::RingNotClosed,
                "Ring is not closed",
            ),
        ];

        for (code, kind, expected_msg) in cases {
            assert_eq!(kind.as_i32(), code);
            assert_eq!(TopologyValidationErrorType::from_i32(code), Some(kind));
            assert_eq!(kind.message(), expected_msg);
            assert_eq!(kind.to_string(), expected_msg);

            let err = TopologyValidationError::new(kind, CoordinateXY::new(1.5, 2.5));
            assert_eq!(err.error_type(), kind);
            assert_eq!(err.error_code(), code);
            assert_eq!(err.message(), expected_msg);
            assert_eq!(err.coordinate(), &CoordinateXY::new(1.5, 2.5));
            assert_eq!(err.coordinate_opt(), Some(CoordinateXY::new(1.5, 2.5)));
            assert_eq!(
                err.to_string(),
                format!("{expected_msg} at or near point 1.5 2.5")
            );
        }

        assert_eq!(
            TopologyValidationErrorType::from_i32(NO_INVALID_INTERSECTION),
            None
        );
        assert_eq!(TopologyValidationErrorType::from_i32(12), None);

        let no_pt = TopologyValidationError::with_type(TopologyValidationErrorType::Error);
        assert!(no_pt.coordinate().is_null());
        assert_eq!(no_pt.coordinate_opt(), None);
    }
}
