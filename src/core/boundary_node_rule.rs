//! Boundary node rules (`geos::algorithm::BoundaryNodeRule`) matching GEOS 3.15.1
//! (`include/geos/algorithm/BoundaryNodeRule.h` and `src/algorithm/BoundaryNodeRule.cpp`).

use std::fmt;

use crate::core::error::{GeosError, GeosResult};

/// Determines whether a node occurring in `boundary_count` component boundaries lies in
/// the boundary of the parent lineal geometry.
///
/// Replaces GEOS C++ virtual singletons with a zero-cost, zero-global-state `Copy` enum.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(u8)]
pub enum BoundaryNodeRule {
    /// Mod-2 rule (OGC SFS default): point is in boundary iff `boundary_count % 2 == 1`.
    ///
    /// C API code: `GEOSRELATE_BNR_MOD2 = 1` / `GEOSRELATE_BNR_OGC = 1`.
    #[default]
    Mod2 = 1,
    /// Endpoint rule: any component endpoint (`boundary_count > 0`) is in boundary.
    ///
    /// C API code: `GEOSRELATE_BNR_ENDPOINT = 2`.
    EndPoint = 2,
    /// Multivalent endpoint rule: only endpoints with `boundary_count > 1` are in boundary.
    ///
    /// C API code: `GEOSRELATE_BNR_MULTIVALENT_ENDPOINT = 3`.
    MultiValentEndPoint = 3,
    /// Monovalent endpoint rule: only endpoints with `boundary_count == 1` are in boundary.
    ///
    /// C API code: `GEOSRELATE_BNR_MONOVALENT_ENDPOINT = 4`.
    MonoValentEndPoint = 4,
}

impl BoundaryNodeRule {
    /// OGC Simple Features Specification rule (identical to [`BoundaryNodeRule::Mod2`]).
    pub const OGC_SFS: Self = Self::Mod2;

    /// Returns the Mod-2 boundary node rule (`BoundaryNodeRule::getBoundaryRuleMod2`).
    #[inline]
    pub const fn mod2() -> Self {
        Self::Mod2
    }

    /// Returns the OGC SFS boundary node rule (`BoundaryNodeRule::getBoundaryOGCSFS`).
    #[inline]
    pub const fn ogc_sfs() -> Self {
        Self::Mod2
    }

    /// Returns the Endpoint boundary node rule (`BoundaryNodeRule::getBoundaryEndPoint`).
    #[inline]
    pub const fn end_point() -> Self {
        Self::EndPoint
    }

    /// Returns the MultiValent Endpoint rule (`BoundaryNodeRule::getBoundaryMultivalentEndPoint`).
    #[inline]
    pub const fn multivalent_end_point() -> Self {
        Self::MultiValentEndPoint
    }

    /// Returns the MonoValent Endpoint rule (`BoundaryNodeRule::getBoundaryMonovalentEndPoint`).
    #[inline]
    pub const fn monovalent_end_point() -> Self {
        Self::MonoValentEndPoint
    }

    /// Converts a GEOS C-API `GEOSRelateBoundaryNodeRules` integer code (`1..=4`) into a rule.
    pub fn from_code(code: i32) -> GeosResult<Self> {
        match code {
            1 => Ok(Self::Mod2),
            2 => Ok(Self::EndPoint),
            3 => Ok(Self::MultiValentEndPoint),
            4 => Ok(Self::MonoValentEndPoint),
            _ => Err(GeosError::illegal_argument(format!(
                "Invalid BoundaryNodeRule code: {code}"
            ))),
        }
    }

    /// Returns the GEOS C-API `GEOSRelateBoundaryNodeRules` integer code (`1..=4`).
    #[inline]
    pub const fn code(self) -> i32 {
        self as i32
    }

    /// Tests whether a node incident to `boundary_count` component boundaries is in the
    /// parent geometry's boundary under this rule.
    #[inline]
    pub const fn is_in_boundary(self, boundary_count: i32) -> bool {
        match self {
            Self::Mod2 => boundary_count % 2 == 1,
            Self::EndPoint => boundary_count > 0,
            Self::MultiValentEndPoint => boundary_count > 1,
            Self::MonoValentEndPoint => boundary_count == 1,
        }
    }

    /// Returns the GEOS C++ class name matching `BoundaryNodeRule::toString()`.
    #[inline]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Mod2 => "Mod2BoundaryNodeRule",
            Self::EndPoint => "EndPointBoundaryNodeRule",
            Self::MultiValentEndPoint => "MultiValentEndPointBoundaryNodeRule",
            Self::MonoValentEndPoint => "MonoValentEndPointBoundaryNodeRule",
        }
    }
}

impl fmt::Display for BoundaryNodeRule {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_four_rules_match_geos_cpp() {
        assert_eq!(BoundaryNodeRule::default(), BoundaryNodeRule::Mod2);
        assert_eq!(BoundaryNodeRule::ogc_sfs(), BoundaryNodeRule::mod2());
        assert_eq!(BoundaryNodeRule::OGC_SFS, BoundaryNodeRule::Mod2);

        let mod2 = BoundaryNodeRule::mod2();
        assert!(!mod2.is_in_boundary(0));
        assert!(mod2.is_in_boundary(1));
        assert!(!mod2.is_in_boundary(2));
        assert!(mod2.is_in_boundary(3));
        assert_eq!(mod2.to_string(), "Mod2BoundaryNodeRule");

        let ep = BoundaryNodeRule::end_point();
        assert!(!ep.is_in_boundary(0));
        assert!(ep.is_in_boundary(1));
        assert!(ep.is_in_boundary(2));
        assert!(ep.is_in_boundary(3));
        assert_eq!(ep.to_string(), "EndPointBoundaryNodeRule");

        let mv = BoundaryNodeRule::multivalent_end_point();
        assert!(!mv.is_in_boundary(0));
        assert!(!mv.is_in_boundary(1));
        assert!(mv.is_in_boundary(2));
        assert!(mv.is_in_boundary(3));
        assert_eq!(mv.to_string(), "MultiValentEndPointBoundaryNodeRule");

        let mono = BoundaryNodeRule::monovalent_end_point();
        assert!(!mono.is_in_boundary(0));
        assert!(mono.is_in_boundary(1));
        assert!(!mono.is_in_boundary(2));
        assert!(!mono.is_in_boundary(3));
        assert_eq!(mono.to_string(), "MonoValentEndPointBoundaryNodeRule");

        for code in 1..=4 {
            let rule = BoundaryNodeRule::from_code(code).unwrap();
            assert_eq!(rule.code(), code);
        }
        assert!(BoundaryNodeRule::from_code(0).is_err());
        assert!(BoundaryNodeRule::from_code(5).is_err());
    }
}
