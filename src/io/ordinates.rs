//! Ordinate dimensionality flags and coordinate-sequence ordinate detection filter.
//!
//! Ports `include/geos/io/OrdinateSet.h` and `include/geos/io/CheckOrdinatesFilter.h`.

use std::hash::{Hash, Hasher};

use crate::core::{
    CoordinateSequence, CoordinateSequenceFilter, CoordinateType, GeosError, GeosResult,
};
use crate::geom::{Geometry, GeometryRef};

/// Bit flags indicating whether X, Y, Z, or M ordinates are present.
///
/// Mirrors `geos::io::OrdinateSet`. Equality (`PartialEq`/`Eq`) compares only the
/// active ordinate bitmask, ignoring `changes_allowed`, matching GEOS C++.
#[derive(Debug, Clone, Copy)]
pub struct OrdinateSet {
    value: u8,
    changes_allowed: bool,
}

impl OrdinateSet {
    const X: u8 = 1;
    const Y: u8 = 2;
    const Z: u8 = 4;
    const M: u8 = 8;

    const XY: u8 = Self::X | Self::Y;
    const XYZ: u8 = Self::X | Self::Y | Self::Z;
    const XYM: u8 = Self::X | Self::Y | Self::M;
    const XYZM: u8 = Self::X | Self::Y | Self::Z | Self::M;

    #[inline]
    const fn new(value: u8) -> Self {
        Self {
            value,
            changes_allowed: true,
        }
    }

    /// Creates an XY (2D) ordinate set with changes allowed.
    #[inline]
    pub const fn create_xy() -> Self {
        Self::new(Self::XY)
    }

    /// Creates an XYZ (3D) ordinate set with changes allowed.
    #[inline]
    pub const fn create_xyz() -> Self {
        Self::new(Self::XYZ)
    }

    /// Creates an XYM (3D measured) ordinate set with changes allowed.
    #[inline]
    pub const fn create_xym() -> Self {
        Self::new(Self::XYM)
    }

    /// Creates an XYZM (4D) ordinate set with changes allowed.
    #[inline]
    pub const fn create_xyzm() -> Self {
        Self::new(Self::XYZM)
    }

    /// Creates an ordinate set from `has_z` and `has_m` booleans with changes allowed.
    #[inline]
    pub const fn from_zm(has_z: bool, has_m: bool) -> Self {
        match (has_z, has_m) {
            (false, false) => Self::create_xy(),
            (true, false) => Self::create_xyz(),
            (false, true) => Self::create_xym(),
            (true, true) => Self::create_xyzm(),
        }
    }

    /// Creates an ordinate set corresponding to a [`CoordinateType`].
    #[inline]
    pub const fn from_coordinate_type(coord_type: CoordinateType) -> Self {
        match coord_type {
            CoordinateType::XY => Self::create_xy(),
            CoordinateType::XYZ => Self::create_xyz(),
            CoordinateType::XYM => Self::create_xym(),
            CoordinateType::XYZM => Self::create_xyzm(),
        }
    }

    /// Converts this ordinate set to the matching [`CoordinateType`].
    #[inline]
    pub const fn to_coordinate_type(self) -> CoordinateType {
        match (self.has_z(), self.has_m()) {
            (false, false) => CoordinateType::XY,
            (true, false) => CoordinateType::XYZ,
            (false, true) => CoordinateType::XYM,
            (true, true) => CoordinateType::XYZM,
        }
    }

    /// Sets or clears the Z ordinate flag.
    ///
    /// Returns an error if the flag value would change while [`Self::changes_allowed`] is `false`.
    #[inline]
    pub fn set_z(&mut self, value: bool) -> GeosResult<()> {
        if self.has_z() != value {
            if self.changes_allowed {
                self.value ^= Self::Z;
            } else {
                return Err(GeosError::generic("Cannot add additional ordinates."));
            }
        }
        Ok(())
    }

    /// Sets or clears the M ordinate flag.
    ///
    /// Returns an error if the flag value would change while [`Self::changes_allowed`] is `false`.
    #[inline]
    pub fn set_m(&mut self, value: bool) -> GeosResult<()> {
        if self.has_m() != value {
            if self.changes_allowed {
                self.value ^= Self::M;
            } else {
                return Err(GeosError::generic("Cannot add additional ordinates."));
            }
        }
        Ok(())
    }

    /// Returns `true` if the Z ordinate flag is set.
    #[inline]
    pub const fn has_z(self) -> bool {
        (self.value & Self::Z) != 0
    }

    /// Returns `true` if the M ordinate flag is set.
    #[inline]
    pub const fn has_m(self) -> bool {
        (self.value & Self::M) != 0
    }

    /// Returns the number of active ordinates (2, 3, or 4).
    #[inline]
    pub const fn size(self) -> u8 {
        2 + (self.has_z() as u8) + (self.has_m() as u8)
    }

    /// Returns `true` if modifying Z/M flags is currently permitted.
    #[inline]
    pub const fn changes_allowed(self) -> bool {
        self.changes_allowed
    }

    /// Controls whether subsequent calls to [`Self::set_z`] / [`Self::set_m`] may change flags.
    #[inline]
    pub fn set_changes_allowed(&mut self, allowed: bool) {
        self.changes_allowed = allowed;
    }
}

impl Default for OrdinateSet {
    #[inline]
    fn default() -> Self {
        Self::create_xy()
    }
}

impl PartialEq for OrdinateSet {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.value == other.value
    }
}

impl Eq for OrdinateSet {}

impl Hash for OrdinateSet {
    #[inline]
    fn hash<H: Hasher>(&self, state: &mut H) {
        self.value.hash(state);
    }
}

/// Read-only [`CoordinateSequenceFilter`] that inspects coordinates for non-`NaN` Z and M values.
///
/// Mirrors `geos::io::CheckOrdinatesFilter`. Short-circuits as soon as all checked ordinates
/// have been found.
#[derive(Debug, Clone)]
pub struct CheckOrdinatesFilter {
    check_flags: OrdinateSet,
    found_flags: OrdinateSet,
}

impl CheckOrdinatesFilter {
    /// Creates a new filter checking for the ordinates indicated in `check_ordinate_flags`.
    #[inline]
    pub const fn new(check_ordinate_flags: OrdinateSet) -> Self {
        Self {
            check_flags: check_ordinate_flags,
            found_flags: OrdinateSet::create_xy(),
        }
    }

    /// Returns the set of ordinates actually observed as non-`NaN` so far.
    #[inline]
    pub const fn found_ordinates(&self) -> OrdinateSet {
        self.found_flags
    }

    /// Alias for [`Self::found_ordinates`] matching GEOS C++ `getFoundOrdinates()`.
    #[inline]
    pub const fn get_found_ordinates(&self) -> OrdinateSet {
        self.found_flags
    }

    /// Convenience helper that runs this filter across all coordinate sequences in `geom`.
    pub fn check_geometry(geom: &Geometry, check_flags: OrdinateSet) -> OrdinateSet {
        let mut filter = Self::new(check_flags);
        geom.apply_sequence_ro(&mut filter);
        filter.found_ordinates()
    }

    /// Convenience helper that runs this filter across all coordinate sequences in `geom`.
    pub fn check_geometry_ref(geom: GeometryRef<'_>, check_flags: OrdinateSet) -> OrdinateSet {
        let mut filter = Self::new(check_flags);
        geom.apply_sequence_ro(&mut filter);
        filter.found_ordinates()
    }
}

impl CoordinateSequenceFilter for CheckOrdinatesFilter {
    #[inline]
    fn filter_ro(&mut self, seq: &CoordinateSequence, i: usize) {
        let check_z = self.check_flags.has_z() && !self.found_flags.has_z();
        let check_m = self.check_flags.has_m() && !self.found_flags.has_m();

        if check_z || check_m {
            let coord = seq.get_xyzm(i);
            if check_z && !coord.z.is_nan() {
                let _ = self.found_flags.set_z(true);
            }
            if check_m && !coord.m.is_nan() {
                let _ = self.found_flags.set_m(true);
            }
        }
    }

    #[inline]
    fn is_geometry_changed(&self) -> bool {
        false
    }

    #[inline]
    fn is_done(&self) -> bool {
        self.check_flags == self.found_flags
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{Coordinate, CoordinateXY, CoordinateXYM, CoordinateXYZM};
    use crate::geom::GeometryFactory;

    #[test]
    fn ordinate_set_creation_and_flags() {
        let xy = OrdinateSet::create_xy();
        assert!(!xy.has_z());
        assert!(!xy.has_m());
        assert_eq!(xy.size(), 2);
        assert!(xy.changes_allowed());
        assert_eq!(xy.to_coordinate_type(), CoordinateType::XY);

        let xyz = OrdinateSet::create_xyz();
        assert!(xyz.has_z());
        assert!(!xyz.has_m());
        assert_eq!(xyz.size(), 3);
        assert_eq!(xyz.to_coordinate_type(), CoordinateType::XYZ);

        let xym = OrdinateSet::create_xym();
        assert!(!xym.has_z());
        assert!(xym.has_m());
        assert_eq!(xym.size(), 3);
        assert_eq!(xym.to_coordinate_type(), CoordinateType::XYM);

        let xyzm = OrdinateSet::create_xyzm();
        assert!(xyzm.has_z());
        assert!(xyzm.has_m());
        assert_eq!(xyzm.size(), 4);
        assert_eq!(xyzm.to_coordinate_type(), CoordinateType::XYZM);

        assert_eq!(OrdinateSet::from_zm(true, false), xyz);
        assert_eq!(OrdinateSet::from_coordinate_type(CoordinateType::XYM), xym);
    }

    #[test]
    fn ordinate_set_mutation_and_changes_allowed() {
        let mut os = OrdinateSet::create_xy();
        os.set_z(true).unwrap();
        assert_eq!(os, OrdinateSet::create_xyz());
        os.set_m(true).unwrap();
        assert_eq!(os, OrdinateSet::create_xyzm());
        os.set_z(false).unwrap();
        assert_eq!(os, OrdinateSet::create_xym());

        // Disallow changes
        os.set_changes_allowed(false);
        assert!(!os.changes_allowed());
        // No-op calls remain allowed even when changes_allowed is false
        assert!(os.set_m(true).is_ok());
        assert!(os.set_z(false).is_ok());
        // Actual flag changes fail
        assert!(os.set_z(true).is_err());
        assert!(os.set_m(false).is_err());
        // Equality ignores changes_allowed
        assert_eq!(os, OrdinateSet::create_xym());
    }

    #[test]
    fn check_ordinates_filter_detects_non_nan_z_and_m() {
        let seq_nan_z = CoordinateSequence::from_xyz_explicit(&[
            Coordinate::new_xyz(0.0, 0.0, f64::NAN),
            Coordinate::new_xyz(1.0, 1.0, f64::NAN),
        ]);
        let mut f = CheckOrdinatesFilter::new(OrdinateSet::create_xyzm());
        seq_nan_z.apply_seq_ro(&mut f);
        assert_eq!(f.get_found_ordinates(), OrdinateSet::create_xy());
        assert!(!f.is_done());

        let seq_real_z = CoordinateSequence::from_xyz_explicit(&[
            Coordinate::new_xyz(0.0, 0.0, f64::NAN),
            Coordinate::new_xyz(1.0, 1.0, 5.0),
        ]);
        let mut fz = CheckOrdinatesFilter::new(OrdinateSet::create_xyz());
        seq_real_z.apply_seq_ro(&mut fz);
        assert_eq!(fz.found_ordinates(), OrdinateSet::create_xyz());
        assert!(fz.is_done());

        let seq_xym = CoordinateSequence::from_xym(&[CoordinateXYM::new(1.0, 2.0, 3.0)]);
        let mut fm = CheckOrdinatesFilter::new(OrdinateSet::create_xyzm());
        seq_xym.apply_seq_ro(&mut fm);
        assert_eq!(fm.found_ordinates(), OrdinateSet::create_xym());
        assert!(!fm.is_done());

        let seq_xyzm = CoordinateSequence::from_xyzm(&[
            CoordinateXYZM::new(0.0, 0.0, 1.0, f64::NAN),
            CoordinateXYZM::new(1.0, 1.0, f64::NAN, 2.0),
        ]);
        let mut fzm = CheckOrdinatesFilter::new(OrdinateSet::create_xyzm());
        seq_xyzm.apply_seq_ro(&mut fzm);
        assert_eq!(fzm.found_ordinates(), OrdinateSet::create_xyzm());
        assert!(fzm.is_done());
        assert!(!fzm.is_geometry_changed());
    }

    #[test]
    fn check_ordinates_filter_on_geometry() {
        let gf = GeometryFactory::new();
        let ls_xy: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
            ]))
            .unwrap()
            .into();
        assert_eq!(
            CheckOrdinatesFilter::check_geometry(&ls_xy, OrdinateSet::create_xyzm()),
            OrdinateSet::create_xy()
        );

        let ls_xyzm: Geometry = gf
            .create_line_string(CoordinateSequence::from_xyzm(&[
                CoordinateXYZM::new(0.0, 0.0, 10.0, 20.0),
                CoordinateXYZM::new(1.0, 1.0, 30.0, 40.0),
            ]))
            .unwrap()
            .into();
        assert_eq!(
            CheckOrdinatesFilter::check_geometry(&ls_xyzm, OrdinateSet::create_xyzm()),
            OrdinateSet::create_xyzm()
        );
        assert_eq!(
            CheckOrdinatesFilter::check_geometry_ref(ls_xyzm.as_ref(), OrdinateSet::create_xyz()),
            OrdinateSet::create_xyz()
        );
    }
}
