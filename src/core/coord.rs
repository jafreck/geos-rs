//! 2D, XYZ, XYM, and XYZM coordinate types matching GEOS 3.15.1
//! (`include/geos/geom/Coordinate.h` and `src/geom/Coordinate.cpp`).
//!
//! All four coordinate types use 2D (`x`, `y`) semantics for `PartialEq`, `PartialOrd`,
//! `compare_to`, and hashing, matching GEOS C++ and JTS. Higher-dimensional equality
//! is provided via [`Coordinate::equals_3d`], [`CoordinateXYM::equals_3d`], and
//! [`CoordinateXYZM::equals_4d`].

use std::cmp::Ordering;
use std::fmt;
use std::hash::{Hash, Hasher};

use crate::core::constants::{quiet_nan, DOUBLE_NOT_A_NUMBER, QUIET_NAN_BITS};
use crate::core::error::ErrorCoord;

/// Default X ordinate (`CoordinateXY::DEFAULT_X`).
pub const DEFAULT_X: f64 = 0.0;
/// Default Y ordinate (`CoordinateXY::DEFAULT_Y`).
pub const DEFAULT_Y: f64 = 0.0;
/// Default Z ordinate (`CoordinateXY::DEFAULT_Z`).
pub const DEFAULT_Z: f64 = DOUBLE_NOT_A_NUMBER;
/// Default M ordinate (`CoordinateXY::DEFAULT_M`).
pub const DEFAULT_M: f64 = DOUBLE_NOT_A_NUMBER;

/// Backing dimensionality of a coordinate or [`crate::core::coord_seq::CoordinateSequence`].
///
/// Mirrors `geos::geom::CoordinateType`.
#[allow(clippy::upper_case_acronyms)]
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum CoordinateType {
    /// 2D coordinates `(x, y)`.
    XY = 0,
    /// 3D coordinates `(x, y, z)`.
    XYZ = 1,
    /// 4D coordinates `(x, y, z, m)`.
    XYZM = 2,
    /// 3D measured coordinates `(x, y, m)`.
    XYM = 3,
}

impl CoordinateType {
    /// Constructs a [`CoordinateType`] from `(has_z, has_m)` flags.
    #[inline]
    pub const fn from_zm(has_z: bool, has_m: bool) -> Self {
        match (has_z, has_m) {
            (false, false) => Self::XY,
            (true, false) => Self::XYZ,
            (false, true) => Self::XYM,
            (true, true) => Self::XYZM,
        }
    }

    /// Returns `true` if this type stores a Z ordinate (`XYZ` or `XYZM`).
    #[inline]
    pub const fn has_z(self) -> bool {
        matches!(self, Self::XYZ | Self::XYZM)
    }

    /// Returns `true` if this type stores an M ordinate (`XYM` or `XYZM`).
    #[inline]
    pub const fn has_m(self) -> bool {
        matches!(self, Self::XYM | Self::XYZM)
    }

    /// Returns the number of stored `f64` ordinates per coordinate (2, 3, or 4).
    #[inline]
    pub const fn stride(self) -> usize {
        match self {
            Self::XY => 2,
            Self::XYZ | Self::XYM => 3,
            Self::XYZM => 4,
        }
    }

    /// Returns the coordinate dimension (2, 3, or 4).
    #[inline]
    pub const fn dimension(self) -> usize {
        self.stride()
    }

    /// Returns the least upper bound coordinate type able to represent both `self` and `other`,
    /// matching `std::common_type` specializations in GEOS `Coordinate.h`.
    #[inline]
    pub const fn common(self, other: Self) -> Self {
        Self::from_zm(self.has_z() || other.has_z(), self.has_m() || other.has_m())
    }
}

impl fmt::Display for CoordinateType {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::XY => f.write_str("XY"),
            Self::XYZ => f.write_str("XYZ"),
            Self::XYM => f.write_str("XYM"),
            Self::XYZM => f.write_str("XYZM"),
        }
    }
}

/// Ordinate axis identifier matching `geos::geom::Ordinate`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum Ordinate {
    /// X ordinate (index 0).
    X = 0,
    /// Y ordinate (index 1).
    Y = 1,
    /// Z ordinate (index 2).
    Z = 2,
    /// M ordinate (index 3).
    M = 3,
}

impl Ordinate {
    /// Converts a numeric ordinate index (`0..=3`) into an [`Ordinate`].
    #[inline]
    pub const fn from_index(index: usize) -> Option<Self> {
        match index {
            0 => Some(Self::X),
            1 => Some(Self::Y),
            2 => Some(Self::Z),
            3 => Some(Self::M),
            _ => None,
        }
    }

    /// Returns the numeric index (`0..=3`) of this ordinate.
    #[inline]
    pub const fn as_index(self) -> usize {
        self as usize
    }
}

/// Common interface implemented by [`CoordinateXY`], [`Coordinate`], [`CoordinateXYM`],
/// and [`CoordinateXYZM`].
pub trait Coord: Copy + Default + PartialEq + PartialOrd + fmt::Debug + fmt::Display {
    /// Backing coordinate type tag.
    const TYPE: CoordinateType;
    /// Whether this coordinate type stores an X ordinate (always `true`).
    const HAS_X: bool = true;
    /// Whether this coordinate type stores a Y ordinate (always `true`).
    const HAS_Y: bool = true;
    /// Whether this coordinate type stores a Z ordinate.
    const HAS_Z: bool;
    /// Whether this coordinate type stores an M ordinate.
    const HAS_M: bool;

    /// Returns whether this coordinate type stores `ordinate`.
    #[inline]
    fn has(ordinate: Ordinate) -> bool {
        match ordinate {
            Ordinate::X => Self::HAS_X,
            Ordinate::Y => Self::HAS_Y,
            Ordinate::Z => Self::HAS_Z,
            Ordinate::M => Self::HAS_M,
        }
    }

    /// Returns the X ordinate.
    fn x(&self) -> f64;
    /// Returns the Y ordinate.
    fn y(&self) -> f64;
    /// Returns the Z ordinate, or `NaN` if not stored by this coordinate type.
    fn z(&self) -> f64;
    /// Returns the M ordinate, or `NaN` if not stored by this coordinate type.
    fn m(&self) -> f64;

    /// Returns the specified ordinate value, or `NaN` if not stored.
    #[inline]
    fn get(&self, ordinate: Ordinate) -> f64 {
        match ordinate {
            Ordinate::X => self.x(),
            Ordinate::Y => self.y(),
            Ordinate::Z => self.z(),
            Ordinate::M => self.m(),
        }
    }

    /// Sets the X ordinate.
    fn set_x(&mut self, x: f64);
    /// Sets the Y ordinate.
    fn set_y(&mut self, y: f64);
    /// Sets the Z ordinate (no-op if not stored).
    fn set_z(&mut self, z: f64);
    /// Sets the M ordinate (no-op if not stored).
    fn set_m(&mut self, m: f64);

    /// Sets the specified ordinate (no-op if not stored by this type).
    #[inline]
    fn set(&mut self, ordinate: Ordinate, val: f64) {
        match ordinate {
            Ordinate::X => self.set_x(val),
            Ordinate::Y => self.set_y(val),
            Ordinate::Z => self.set_z(val),
            Ordinate::M => self.set_m(val),
        }
    }

    /// Constructs this coordinate type from `(x, y, z, m)`, discarding unstored ordinates.
    fn from_xyzm(x: f64, y: f64, z: f64, m: f64) -> Self;

    /// Converts this coordinate to a 2D [`CoordinateXY`].
    #[inline]
    fn to_xy(&self) -> CoordinateXY {
        CoordinateXY::new(self.x(), self.y())
    }

    /// Converts this coordinate to a 3D [`Coordinate`] (Z defaults to `NaN` if absent).
    #[inline]
    fn to_xyz(&self) -> Coordinate {
        Coordinate::new_xyz(self.x(), self.y(), self.z())
    }

    /// Converts this coordinate to a measured [`CoordinateXYM`] (M defaults to `NaN` if absent).
    #[inline]
    fn to_xym(&self) -> CoordinateXYM {
        CoordinateXYM::new(self.x(), self.y(), self.m())
    }

    /// Converts this coordinate to a 4D [`CoordinateXYZM`] (absent Z/M default to `NaN`).
    #[inline]
    fn to_xyzm(&self) -> CoordinateXYZM {
        CoordinateXYZM::new(self.x(), self.y(), self.z(), self.m())
    }

    /// Returns the canonical null coordinate (all stored ordinates `NaN`).
    fn null_coord() -> Self;

    /// Returns `true` if all stored ordinates are `NaN`.
    fn is_null(&self) -> bool;

    /// Sets all stored ordinates to `NaN`.
    fn set_null(&mut self);

    /// Returns `true` if both `x` and `y` are finite (`CoordinateXY::isValid`).
    #[inline]
    fn is_valid(&self) -> bool {
        self.x().is_finite() && self.y().is_finite()
    }

    /// 2D exact equality (`x == other.x && y == other.y`).
    #[inline]
    fn equals_2d(&self, other: &impl Coord) -> bool {
        self.x() == other.x() && self.y() == other.y()
    }

    /// 2D equality within an axis-aligned tolerance (`|dx| <= tol && |dy| <= tol`).
    ///
    /// Matches GEOS `CoordinateXY::equals2D(other, tolerance)`.
    #[inline]
    fn equals_2d_tol(&self, other: &impl Coord, tolerance: f64) -> bool {
        if (self.x() - other.x()).abs() > tolerance {
            return false;
        }
        if (self.y() - other.y()).abs() > tolerance {
            return false;
        }
        true
    }

    /// 2D lexicographic comparison returning `-1`, `0`, or `1` (`CoordinateXY::compareTo`).
    #[inline]
    fn compare_to(&self, other: &impl Coord) -> i32 {
        compare_xy(self.x(), self.y(), other.x(), other.y())
    }

    /// 2D lexicographic ordering returning [`Ordering`] (matches `compare_to`).
    #[inline]
    fn cmp_2d(&self, other: &impl Coord) -> Ordering {
        match self.compare_to(other) {
            ..=-1 => Ordering::Less,
            0 => Ordering::Equal,
            1.. => Ordering::Greater,
        }
    }

    /// Euclidean 2D distance using non-FMA IEEE-754 arithmetic (`std::sqrt(dx*dx + dy*dy)`).
    #[inline]
    fn distance(&self, other: &impl Coord) -> f64 {
        let dx = self.x() - other.x();
        let dy = self.y() - other.y();
        (dx * dx + dy * dy).sqrt()
    }

    /// Squared Euclidean 2D distance using non-FMA IEEE-754 arithmetic (`dx*dx + dy*dy`).
    #[inline]
    fn distance_squared(&self, other: &impl Coord) -> f64 {
        let dx = self.x() - other.x();
        let dy = self.y() - other.y();
        dx * dx + dy * dy
    }

    /// Returns a total-ordered, hashable 2D key suitable for `BTreeSet`/`HashSet`.
    #[inline]
    fn key_2d(&self) -> CoordKey2D {
        CoordKey2D::new(self.x(), self.y())
    }
}

/// Type-level common coordinate resolution matching `std::common_type` specializations
/// in GEOS `Coordinate.h`.
pub trait CommonCoord<Rhs: Coord>: Coord {
    /// Coordinate type capable of storing all ordinates of both `Self` and `Rhs`.
    type Output: Coord;
}

impl CommonCoord<CoordinateXY> for CoordinateXY {
    type Output = CoordinateXY;
}
impl CommonCoord<Coordinate> for CoordinateXY {
    type Output = Coordinate;
}
impl CommonCoord<CoordinateXYM> for CoordinateXY {
    type Output = CoordinateXYM;
}
impl CommonCoord<CoordinateXYZM> for CoordinateXY {
    type Output = CoordinateXYZM;
}

impl CommonCoord<CoordinateXY> for Coordinate {
    type Output = Coordinate;
}
impl CommonCoord<Coordinate> for Coordinate {
    type Output = Coordinate;
}
impl CommonCoord<CoordinateXYM> for Coordinate {
    type Output = CoordinateXYZM;
}
impl CommonCoord<CoordinateXYZM> for Coordinate {
    type Output = CoordinateXYZM;
}

impl CommonCoord<CoordinateXY> for CoordinateXYM {
    type Output = CoordinateXYM;
}
impl CommonCoord<Coordinate> for CoordinateXYM {
    type Output = CoordinateXYZM;
}
impl CommonCoord<CoordinateXYM> for CoordinateXYM {
    type Output = CoordinateXYM;
}
impl CommonCoord<CoordinateXYZM> for CoordinateXYM {
    type Output = CoordinateXYZM;
}

impl CommonCoord<CoordinateXY> for CoordinateXYZM {
    type Output = CoordinateXYZM;
}
impl CommonCoord<Coordinate> for CoordinateXYZM {
    type Output = CoordinateXYZM;
}
impl CommonCoord<CoordinateXYM> for CoordinateXYZM {
    type Output = CoordinateXYZM;
}
impl CommonCoord<CoordinateXYZM> for CoordinateXYZM {
    type Output = CoordinateXYZM;
}

#[inline]
fn compare_xy(ax: f64, ay: f64, bx: f64, by: f64) -> i32 {
    if ax < bx {
        return -1;
    }
    if ax > bx {
        return 1;
    }
    if ay < by {
        return -1;
    }
    if ay > by {
        return 1;
    }
    0
}

#[inline]
fn partial_cmp_xy(ax: f64, ay: f64, bx: f64, by: f64) -> Option<Ordering> {
    match ax.partial_cmp(&bx) {
        Some(Ordering::Equal) => ay.partial_cmp(&by),
        ord => ord,
    }
}

#[inline]
fn normalize_f64_for_key(v: f64) -> f64 {
    if v.is_nan() {
        quiet_nan()
    } else if v == 0.0 {
        0.0
    } else {
        v
    }
}

#[inline]
fn ordinate_eq_nan(a: f64, b: f64) -> bool {
    a == b || (a.is_nan() && b.is_nan())
}

// ============================================================================
// CoordinateXY
// ============================================================================

/// Lightweight 2D coordinate `(x, y)` mirroring `geos::geom::CoordinateXY`.
#[derive(Debug, Clone, Copy)]
pub struct CoordinateXY {
    /// X ordinate.
    pub x: f64,
    /// Y ordinate.
    pub y: f64,
}

impl CoordinateXY {
    /// Null 2D coordinate `(NaN, NaN)` (`CoordinateXY::getNull()`).
    pub const NULL: Self = Self {
        x: DOUBLE_NOT_A_NUMBER,
        y: DOUBLE_NOT_A_NUMBER,
    };

    /// Creates a new 2D coordinate `(x, y)`.
    #[inline]
    pub const fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }

    /// Returns the null 2D coordinate `(NaN, NaN)`.
    #[inline]
    pub const fn get_null() -> Self {
        Self::NULL
    }

    /// Returns `true` if both `x` and `y` are finite.
    #[inline]
    pub fn is_valid(&self) -> bool {
        self.x.is_finite() && self.y.is_finite()
    }

    /// Returns `true` if both `x` and `y` are `NaN`.
    #[inline]
    pub fn is_null(&self) -> bool {
        self.x.is_nan() && self.y.is_nan()
    }

    /// Sets `x` and `y` to `NaN`.
    #[inline]
    pub fn set_null(&mut self) {
        self.x = DOUBLE_NOT_A_NUMBER;
        self.y = DOUBLE_NOT_A_NUMBER;
    }

    /// 2D equality (`x == other.x && y == other.y`).
    #[inline]
    pub fn equals_2d(&self, other: &impl Coord) -> bool {
        self.x == other.x() && self.y == other.y()
    }

    /// 2D equality within tolerance.
    #[inline]
    pub fn equals_2d_tol(&self, other: &impl Coord, tolerance: f64) -> bool {
        Coord::equals_2d_tol(self, other, tolerance)
    }

    /// 2D equality alias matching `CoordinateXY::equals`.
    #[inline]
    pub fn equals(&self, other: &impl Coord) -> bool {
        self.equals_2d(other)
    }

    /// Lexicographic 2D comparison (`-1`, `0`, `1`).
    #[inline]
    pub fn compare_to(&self, other: &impl Coord) -> i32 {
        compare_xy(self.x, self.y, other.x(), other.y())
    }

    /// Euclidean 2D distance.
    #[inline]
    pub fn distance(&self, other: &impl Coord) -> f64 {
        Coord::distance(self, other)
    }

    /// Squared Euclidean 2D distance.
    #[inline]
    pub fn distance_squared(&self, other: &impl Coord) -> f64 {
        Coord::distance_squared(self, other)
    }

    /// Returns the ordinate value (`NaN` for `Z` and `M`).
    #[inline]
    pub const fn get(&self, ordinate: Ordinate) -> f64 {
        match ordinate {
            Ordinate::X => self.x,
            Ordinate::Y => self.y,
            Ordinate::Z => DEFAULT_Z,
            Ordinate::M => DEFAULT_M,
        }
    }

    /// Returns `true` for `X` and `Y`, `false` for `Z` and `M`.
    #[inline]
    pub const fn has(ordinate: Ordinate) -> bool {
        matches!(ordinate, Ordinate::X | Ordinate::Y)
    }
}

impl Default for CoordinateXY {
    #[inline]
    fn default() -> Self {
        Self {
            x: DEFAULT_X,
            y: DEFAULT_Y,
        }
    }
}

impl PartialEq for CoordinateXY {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.x == other.x && self.y == other.y
    }
}

impl PartialOrd for CoordinateXY {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        partial_cmp_xy(self.x, self.y, other.x, other.y)
    }
}

impl fmt::Display for CoordinateXY {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} {}", self.x, self.y)
    }
}

impl Coord for CoordinateXY {
    const TYPE: CoordinateType = CoordinateType::XY;
    const HAS_Z: bool = false;
    const HAS_M: bool = false;

    #[inline]
    fn x(&self) -> f64 {
        self.x
    }
    #[inline]
    fn y(&self) -> f64 {
        self.y
    }
    #[inline]
    fn z(&self) -> f64 {
        DEFAULT_Z
    }
    #[inline]
    fn m(&self) -> f64 {
        DEFAULT_M
    }
    #[inline]
    fn set_x(&mut self, x: f64) {
        self.x = x;
    }
    #[inline]
    fn set_y(&mut self, y: f64) {
        self.y = y;
    }
    #[inline]
    fn set_z(&mut self, _z: f64) {}
    #[inline]
    fn set_m(&mut self, _m: f64) {}
    #[inline]
    fn from_xyzm(x: f64, y: f64, _z: f64, _m: f64) -> Self {
        Self { x, y }
    }
    #[inline]
    fn null_coord() -> Self {
        Self::NULL
    }
    #[inline]
    fn is_null(&self) -> bool {
        CoordinateXY::is_null(self)
    }
    #[inline]
    fn set_null(&mut self) {
        CoordinateXY::set_null(self);
    }
}

// ============================================================================
// Coordinate (XYZ)
// ============================================================================

/// Lightweight 3D coordinate `(x, y, z)` mirroring `geos::geom::Coordinate`.
///
/// The default Z ordinate is `NaN`.
///
/// **Important:** Standard `PartialEq`, `PartialOrd`, and `Hash` compare and hash **only
/// 2D `(x, y)`** to match GEOS C++ and JTS (so two coordinates with the same `(x, y)` but
/// different `z` values compare equal and collide in `HashMap`/`HashSet`). Use
/// [`Coordinate::equals_3d`] when Z must also be compared.
#[derive(Debug, Clone, Copy)]
pub struct Coordinate {
    /// X ordinate.
    pub x: f64,
    /// Y ordinate.
    pub y: f64,
    /// Z ordinate (`NaN` when unset).
    pub z: f64,
}

/// Alias for [`Coordinate`] matching GEOS `using CoordinateXYZ = Coordinate`.
pub type CoordinateXYZ = Coordinate;

impl Coordinate {
    /// Null 3D coordinate `(NaN, NaN, NaN)` (`Coordinate::getNull()`).
    pub const NULL: Self = Self {
        x: DOUBLE_NOT_A_NUMBER,
        y: DOUBLE_NOT_A_NUMBER,
        z: DOUBLE_NOT_A_NUMBER,
    };

    /// Creates a new coordinate `(x, y, NaN)`.
    #[inline]
    pub const fn new(x: f64, y: f64) -> Self {
        Self { x, y, z: DEFAULT_Z }
    }

    /// Creates a new 3D coordinate `(x, y, z)`.
    #[inline]
    pub const fn new_xyz(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    /// Returns the null 3D coordinate `(NaN, NaN, NaN)`.
    #[inline]
    pub const fn get_null() -> Self {
        Self::NULL
    }

    /// Returns `true` if `x` and `y` are finite.
    #[inline]
    pub fn is_valid(&self) -> bool {
        self.x.is_finite() && self.y.is_finite()
    }

    /// Returns `true` if `x`, `y`, and `z` are all `NaN`.
    #[inline]
    pub fn is_null(&self) -> bool {
        self.x.is_nan() && self.y.is_nan() && self.z.is_nan()
    }

    /// Sets `x`, `y`, and `z` to `NaN`.
    #[inline]
    pub fn set_null(&mut self) {
        self.x = DOUBLE_NOT_A_NUMBER;
        self.y = DOUBLE_NOT_A_NUMBER;
        self.z = DOUBLE_NOT_A_NUMBER;
    }

    /// 2D equality (`x == other.x && y == other.y`).
    #[inline]
    pub fn equals_2d(&self, other: &impl Coord) -> bool {
        self.x == other.x() && self.y == other.y()
    }

    /// 2D equality within tolerance.
    #[inline]
    pub fn equals_2d_tol(&self, other: &impl Coord, tolerance: f64) -> bool {
        Coord::equals_2d_tol(self, other, tolerance)
    }

    /// 2D equality alias matching `CoordinateXY::equals`.
    #[inline]
    pub fn equals(&self, other: &impl Coord) -> bool {
        self.equals_2d(other)
    }

    /// 3D equality where `NaN == NaN` for `z` (`Coordinate::equals3D`).
    #[inline]
    pub fn equals_3d(&self, other: &Self) -> bool {
        self.x == other.x && self.y == other.y && ordinate_eq_nan(self.z, other.z)
    }

    /// Lexicographic 2D comparison (`-1`, `0`, `1`).
    #[inline]
    pub fn compare_to(&self, other: &impl Coord) -> i32 {
        compare_xy(self.x, self.y, other.x(), other.y())
    }

    /// Euclidean 2D distance.
    #[inline]
    pub fn distance(&self, other: &impl Coord) -> f64 {
        Coord::distance(self, other)
    }

    /// Squared Euclidean 2D distance.
    #[inline]
    pub fn distance_squared(&self, other: &impl Coord) -> f64 {
        Coord::distance_squared(self, other)
    }

    /// Returns the ordinate value (`NaN` for `M`).
    #[inline]
    pub const fn get(&self, ordinate: Ordinate) -> f64 {
        match ordinate {
            Ordinate::X => self.x,
            Ordinate::Y => self.y,
            Ordinate::Z => self.z,
            Ordinate::M => DEFAULT_M,
        }
    }

    /// Returns `true` for `X`, `Y`, `Z`, and `false` for `M`.
    #[inline]
    pub const fn has(ordinate: Ordinate) -> bool {
        matches!(ordinate, Ordinate::X | Ordinate::Y | Ordinate::Z)
    }
}

impl Default for Coordinate {
    #[inline]
    fn default() -> Self {
        Self {
            x: DEFAULT_X,
            y: DEFAULT_Y,
            z: DEFAULT_Z,
        }
    }
}

impl PartialEq for Coordinate {
    /// 2D equality matching GEOS C++ `operator==`.
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.x == other.x && self.y == other.y
    }
}

impl PartialOrd for Coordinate {
    /// 2D lexicographic ordering matching GEOS C++ `operator<`.
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        partial_cmp_xy(self.x, self.y, other.x, other.y)
    }
}

impl fmt::Display for Coordinate {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} {}", self.x, self.y)?;
        if !self.z.is_nan() {
            write!(f, " {}", self.z)?;
        }
        Ok(())
    }
}

impl Coord for Coordinate {
    const TYPE: CoordinateType = CoordinateType::XYZ;
    const HAS_Z: bool = true;
    const HAS_M: bool = false;

    #[inline]
    fn x(&self) -> f64 {
        self.x
    }
    #[inline]
    fn y(&self) -> f64 {
        self.y
    }
    #[inline]
    fn z(&self) -> f64 {
        self.z
    }
    #[inline]
    fn m(&self) -> f64 {
        DEFAULT_M
    }
    #[inline]
    fn set_x(&mut self, x: f64) {
        self.x = x;
    }
    #[inline]
    fn set_y(&mut self, y: f64) {
        self.y = y;
    }
    #[inline]
    fn set_z(&mut self, z: f64) {
        self.z = z;
    }
    #[inline]
    fn set_m(&mut self, _m: f64) {}
    #[inline]
    fn from_xyzm(x: f64, y: f64, z: f64, _m: f64) -> Self {
        Self { x, y, z }
    }
    #[inline]
    fn null_coord() -> Self {
        Self::NULL
    }
    #[inline]
    fn is_null(&self) -> bool {
        Coordinate::is_null(self)
    }
    #[inline]
    fn set_null(&mut self) {
        Coordinate::set_null(self);
    }
}

// ============================================================================
// CoordinateXYM
// ============================================================================

/// Lightweight 2D + measure coordinate `(x, y, m)` mirroring `geos::geom::CoordinateXYM`.
///
/// **Important:** Standard `PartialEq`, `PartialOrd`, and `Hash` compare and hash **only
/// 2D `(x, y)`** to match GEOS C++ and JTS. Use [`CoordinateXYM::equals_3d`] when M must
/// also be compared.
#[derive(Debug, Clone, Copy)]
pub struct CoordinateXYM {
    /// X ordinate.
    pub x: f64,
    /// Y ordinate.
    pub y: f64,
    /// M (measure) ordinate (`NaN` when unset).
    pub m: f64,
}

impl CoordinateXYM {
    /// Null XYM coordinate `(NaN, NaN, NaN)` (`CoordinateXYM::getNull()`).
    pub const NULL: Self = Self {
        x: DOUBLE_NOT_A_NUMBER,
        y: DOUBLE_NOT_A_NUMBER,
        m: DOUBLE_NOT_A_NUMBER,
    };

    /// Creates a new measured coordinate `(x, y, m)`.
    #[inline]
    pub const fn new(x: f64, y: f64, m: f64) -> Self {
        Self { x, y, m }
    }

    /// Creates a new measured coordinate `(x, y, NaN)`.
    #[inline]
    pub const fn new_xy(x: f64, y: f64) -> Self {
        Self { x, y, m: DEFAULT_M }
    }

    /// Returns the null XYM coordinate `(NaN, NaN, NaN)`.
    #[inline]
    pub const fn get_null() -> Self {
        Self::NULL
    }

    /// Returns `true` if `x` and `y` are finite.
    #[inline]
    pub fn is_valid(&self) -> bool {
        self.x.is_finite() && self.y.is_finite()
    }

    /// Returns `true` if `x`, `y`, and `m` are all `NaN`.
    #[inline]
    pub fn is_null(&self) -> bool {
        self.x.is_nan() && self.y.is_nan() && self.m.is_nan()
    }

    /// Sets `x`, `y`, and `m` to `NaN`.
    #[inline]
    pub fn set_null(&mut self) {
        self.x = DOUBLE_NOT_A_NUMBER;
        self.y = DOUBLE_NOT_A_NUMBER;
        self.m = DOUBLE_NOT_A_NUMBER;
    }

    /// 2D equality (`x == other.x && y == other.y`).
    #[inline]
    pub fn equals_2d(&self, other: &impl Coord) -> bool {
        self.x == other.x() && self.y == other.y()
    }

    /// 2D equality within tolerance.
    #[inline]
    pub fn equals_2d_tol(&self, other: &impl Coord, tolerance: f64) -> bool {
        Coord::equals_2d_tol(self, other, tolerance)
    }

    /// 3D (XYM) equality where `NaN == NaN` for `m` (`CoordinateXYM::equals3D`).
    #[inline]
    pub fn equals_3d(&self, other: &Self) -> bool {
        self.x == other.x && self.y == other.y && ordinate_eq_nan(self.m, other.m)
    }

    /// Lexicographic 2D comparison (`-1`, `0`, `1`).
    #[inline]
    pub fn compare_to(&self, other: &impl Coord) -> i32 {
        compare_xy(self.x, self.y, other.x(), other.y())
    }

    /// Euclidean 2D distance.
    #[inline]
    pub fn distance(&self, other: &impl Coord) -> f64 {
        Coord::distance(self, other)
    }

    /// Squared Euclidean 2D distance.
    #[inline]
    pub fn distance_squared(&self, other: &impl Coord) -> f64 {
        Coord::distance_squared(self, other)
    }

    /// Returns the ordinate value (`NaN` for `Z`).
    #[inline]
    pub const fn get(&self, ordinate: Ordinate) -> f64 {
        match ordinate {
            Ordinate::X => self.x,
            Ordinate::Y => self.y,
            Ordinate::Z => DEFAULT_Z,
            Ordinate::M => self.m,
        }
    }

    /// Returns `true` for `X`, `Y`, `M`, and `false` for `Z`.
    #[inline]
    pub const fn has(ordinate: Ordinate) -> bool {
        matches!(ordinate, Ordinate::X | Ordinate::Y | Ordinate::M)
    }
}

impl Default for CoordinateXYM {
    #[inline]
    fn default() -> Self {
        Self {
            x: DEFAULT_X,
            y: DEFAULT_Y,
            m: DEFAULT_M,
        }
    }
}

impl PartialEq for CoordinateXYM {
    /// 2D equality matching GEOS C++ `operator==`.
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.x == other.x && self.y == other.y
    }
}

impl PartialOrd for CoordinateXYM {
    /// 2D lexicographic ordering matching GEOS C++ `operator<`.
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        partial_cmp_xy(self.x, self.y, other.x, other.y)
    }
}

impl fmt::Display for CoordinateXYM {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} {}", self.x, self.y)?;
        if !self.m.is_nan() {
            write!(f, " {}", self.m)?;
        }
        Ok(())
    }
}

impl Coord for CoordinateXYM {
    const TYPE: CoordinateType = CoordinateType::XYM;
    const HAS_Z: bool = false;
    const HAS_M: bool = true;

    #[inline]
    fn x(&self) -> f64 {
        self.x
    }
    #[inline]
    fn y(&self) -> f64 {
        self.y
    }
    #[inline]
    fn z(&self) -> f64 {
        DEFAULT_Z
    }
    #[inline]
    fn m(&self) -> f64 {
        self.m
    }
    #[inline]
    fn set_x(&mut self, x: f64) {
        self.x = x;
    }
    #[inline]
    fn set_y(&mut self, y: f64) {
        self.y = y;
    }
    #[inline]
    fn set_z(&mut self, _z: f64) {}
    #[inline]
    fn set_m(&mut self, m: f64) {
        self.m = m;
    }
    #[inline]
    fn from_xyzm(x: f64, y: f64, _z: f64, m: f64) -> Self {
        Self { x, y, m }
    }
    #[inline]
    fn null_coord() -> Self {
        Self::NULL
    }
    #[inline]
    fn is_null(&self) -> bool {
        CoordinateXYM::is_null(self)
    }
    #[inline]
    fn set_null(&mut self) {
        CoordinateXYM::set_null(self);
    }
}

// ============================================================================
// CoordinateXYZM
// ============================================================================

/// Lightweight 4D coordinate `(x, y, z, m)` mirroring `geos::geom::CoordinateXYZM`.
///
/// **Important:** Standard `PartialEq`, `PartialOrd`, and `Hash` compare and hash **only
/// 2D `(x, y)`** to match GEOS C++ and JTS. Use [`CoordinateXYZM::equals_4d`] when Z and M
/// must also be compared.
#[derive(Debug, Clone, Copy)]
pub struct CoordinateXYZM {
    /// X ordinate.
    pub x: f64,
    /// Y ordinate.
    pub y: f64,
    /// Z ordinate (`NaN` when unset).
    pub z: f64,
    /// M (measure) ordinate (`NaN` when unset).
    pub m: f64,
}

impl CoordinateXYZM {
    /// Null 4D coordinate `(NaN, NaN, NaN, NaN)` (`CoordinateXYZM::getNull()`).
    pub const NULL: Self = Self {
        x: DOUBLE_NOT_A_NUMBER,
        y: DOUBLE_NOT_A_NUMBER,
        z: DOUBLE_NOT_A_NUMBER,
        m: DOUBLE_NOT_A_NUMBER,
    };

    /// Creates a new 4D coordinate `(x, y, z, m)`.
    #[inline]
    pub const fn new(x: f64, y: f64, z: f64, m: f64) -> Self {
        Self { x, y, z, m }
    }

    /// Creates a new 4D coordinate `(x, y, NaN, NaN)`.
    #[inline]
    pub const fn new_xy(x: f64, y: f64) -> Self {
        Self {
            x,
            y,
            z: DEFAULT_Z,
            m: DEFAULT_M,
        }
    }

    /// Returns the null 4D coordinate `(NaN, NaN, NaN, NaN)`.
    #[inline]
    pub const fn get_null() -> Self {
        Self::NULL
    }

    /// Returns `true` if `x` and `y` are finite.
    #[inline]
    pub fn is_valid(&self) -> bool {
        self.x.is_finite() && self.y.is_finite()
    }

    /// Returns `true` if `x`, `y`, `z`, and `m` are all `NaN`.
    #[inline]
    pub fn is_null(&self) -> bool {
        self.x.is_nan() && self.y.is_nan() && self.z.is_nan() && self.m.is_nan()
    }

    /// Sets `x`, `y`, `z`, and `m` to `NaN`.
    #[inline]
    pub fn set_null(&mut self) {
        self.x = DOUBLE_NOT_A_NUMBER;
        self.y = DOUBLE_NOT_A_NUMBER;
        self.z = DOUBLE_NOT_A_NUMBER;
        self.m = DOUBLE_NOT_A_NUMBER;
    }

    /// 2D equality (`x == other.x && y == other.y`).
    #[inline]
    pub fn equals_2d(&self, other: &impl Coord) -> bool {
        self.x == other.x() && self.y == other.y()
    }

    /// 2D equality within tolerance.
    #[inline]
    pub fn equals_2d_tol(&self, other: &impl Coord, tolerance: f64) -> bool {
        Coord::equals_2d_tol(self, other, tolerance)
    }

    /// 4D equality where `NaN == NaN` for `z` and `m` (`CoordinateXYZM::equals4D`).
    #[inline]
    pub fn equals_4d(&self, other: &Self) -> bool {
        self.x == other.x
            && self.y == other.y
            && ordinate_eq_nan(self.z, other.z)
            && ordinate_eq_nan(self.m, other.m)
    }

    /// Lexicographic 2D comparison (`-1`, `0`, `1`).
    #[inline]
    pub fn compare_to(&self, other: &impl Coord) -> i32 {
        compare_xy(self.x, self.y, other.x(), other.y())
    }

    /// Euclidean 2D distance.
    #[inline]
    pub fn distance(&self, other: &impl Coord) -> f64 {
        Coord::distance(self, other)
    }

    /// Squared Euclidean 2D distance.
    #[inline]
    pub fn distance_squared(&self, other: &impl Coord) -> f64 {
        Coord::distance_squared(self, other)
    }

    /// Returns the specified ordinate value.
    #[inline]
    pub const fn get(&self, ordinate: Ordinate) -> f64 {
        match ordinate {
            Ordinate::X => self.x,
            Ordinate::Y => self.y,
            Ordinate::Z => self.z,
            Ordinate::M => self.m,
        }
    }

    /// Returns `true` for all ordinates (`X`, `Y`, `Z`, `M`).
    #[inline]
    pub const fn has(_ordinate: Ordinate) -> bool {
        true
    }
}

impl Default for CoordinateXYZM {
    #[inline]
    fn default() -> Self {
        Self {
            x: DEFAULT_X,
            y: DEFAULT_Y,
            z: DEFAULT_Z,
            m: DEFAULT_M,
        }
    }
}

impl PartialEq for CoordinateXYZM {
    /// 2D equality matching GEOS C++ `operator==`.
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.x == other.x && self.y == other.y
    }
}

impl PartialOrd for CoordinateXYZM {
    /// 2D lexicographic ordering matching GEOS C++ `operator<`.
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        partial_cmp_xy(self.x, self.y, other.x, other.y)
    }
}

impl fmt::Display for CoordinateXYZM {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} {}", self.x, self.y)?;
        if !self.z.is_nan() || !self.m.is_nan() {
            write!(f, " {}", self.z)?;
        }
        if !self.m.is_nan() {
            write!(f, " {}", self.m)?;
        }
        Ok(())
    }
}

impl Coord for CoordinateXYZM {
    const TYPE: CoordinateType = CoordinateType::XYZM;
    const HAS_Z: bool = true;
    const HAS_M: bool = true;

    #[inline]
    fn x(&self) -> f64 {
        self.x
    }
    #[inline]
    fn y(&self) -> f64 {
        self.y
    }
    #[inline]
    fn z(&self) -> f64 {
        self.z
    }
    #[inline]
    fn m(&self) -> f64 {
        self.m
    }
    #[inline]
    fn set_x(&mut self, x: f64) {
        self.x = x;
    }
    #[inline]
    fn set_y(&mut self, y: f64) {
        self.y = y;
    }
    #[inline]
    fn set_z(&mut self, z: f64) {
        self.z = z;
    }
    #[inline]
    fn set_m(&mut self, m: f64) {
        self.m = m;
    }
    #[inline]
    fn from_xyzm(x: f64, y: f64, z: f64, m: f64) -> Self {
        Self { x, y, z, m }
    }
    #[inline]
    fn null_coord() -> Self {
        Self::NULL
    }
    #[inline]
    fn is_null(&self) -> bool {
        CoordinateXYZM::is_null(self)
    }
    #[inline]
    fn set_null(&mut self) {
        CoordinateXYZM::set_null(self);
    }
}

// ============================================================================
// Conversions between coordinate types and tuples / ErrorCoord
// ============================================================================

impl From<CoordinateXY> for Coordinate {
    #[inline]
    fn from(c: CoordinateXY) -> Self {
        Self::new(c.x, c.y)
    }
}

impl From<CoordinateXY> for CoordinateXYM {
    #[inline]
    fn from(c: CoordinateXY) -> Self {
        Self::new_xy(c.x, c.y)
    }
}

impl From<CoordinateXY> for CoordinateXYZM {
    #[inline]
    fn from(c: CoordinateXY) -> Self {
        Self::new_xy(c.x, c.y)
    }
}

impl From<Coordinate> for CoordinateXY {
    #[inline]
    fn from(c: Coordinate) -> Self {
        Self::new(c.x, c.y)
    }
}

impl From<Coordinate> for CoordinateXYZM {
    #[inline]
    fn from(c: Coordinate) -> Self {
        Self::new(c.x, c.y, c.z, DEFAULT_M)
    }
}

impl From<CoordinateXYM> for CoordinateXY {
    #[inline]
    fn from(c: CoordinateXYM) -> Self {
        Self::new(c.x, c.y)
    }
}

impl From<CoordinateXYM> for CoordinateXYZM {
    #[inline]
    fn from(c: CoordinateXYM) -> Self {
        Self::new(c.x, c.y, DEFAULT_Z, c.m)
    }
}

impl From<CoordinateXYZM> for CoordinateXY {
    #[inline]
    fn from(c: CoordinateXYZM) -> Self {
        Self::new(c.x, c.y)
    }
}

impl From<CoordinateXYZM> for Coordinate {
    #[inline]
    fn from(c: CoordinateXYZM) -> Self {
        Self::new_xyz(c.x, c.y, c.z)
    }
}

impl From<CoordinateXYZM> for CoordinateXYM {
    #[inline]
    fn from(c: CoordinateXYZM) -> Self {
        Self::new(c.x, c.y, c.m)
    }
}

impl From<(f64, f64)> for CoordinateXY {
    #[inline]
    fn from((x, y): (f64, f64)) -> Self {
        Self::new(x, y)
    }
}

impl From<(f64, f64)> for Coordinate {
    #[inline]
    fn from((x, y): (f64, f64)) -> Self {
        Self::new(x, y)
    }
}

impl From<(f64, f64, f64)> for Coordinate {
    #[inline]
    fn from((x, y, z): (f64, f64, f64)) -> Self {
        Self::new_xyz(x, y, z)
    }
}

impl From<(f64, f64, f64, f64)> for CoordinateXYZM {
    #[inline]
    fn from((x, y, z, m): (f64, f64, f64, f64)) -> Self {
        Self::new(x, y, z, m)
    }
}

impl From<CoordinateXY> for ErrorCoord {
    #[inline]
    fn from(c: CoordinateXY) -> Self {
        Self::xy(c.x, c.y)
    }
}

impl From<Coordinate> for ErrorCoord {
    #[inline]
    fn from(c: Coordinate) -> Self {
        Self::xyz(c.x, c.y, c.z)
    }
}

// ============================================================================
// Ordering & Hashing helpers (CoordinateLessThan, CoordKey2D)
// ============================================================================

/// Comparator helper mirroring `geos::geom::CoordinateLessThan`.
#[derive(Debug, Clone, Copy, Default)]
pub struct CoordinateLessThan;

impl CoordinateLessThan {
    /// Returns `true` if `a` is lexicographically less than `b` in 2D (`a.compare_to(b) < 0`).
    #[inline]
    pub fn less_than(a: &impl Coord, b: &impl Coord) -> bool {
        a.compare_to(b) < 0
    }

    /// Total 2D ordering safe for `slice::sort_by`, normalizing `-0.0` to `+0.0` and
    /// ordering all `NaN` values consistently after `+inf` while matching `compare_to`
    /// identically for all finite and infinite values.
    #[inline]
    pub fn total_cmp(a: &impl Coord, b: &impl Coord) -> Ordering {
        CoordKey2D::new(a.x(), a.y()).cmp(&CoordKey2D::new(b.x(), b.y()))
    }
}

/// Canonical 2D coordinate key implementing `Eq`, `Ord`, and `Hash`.
///
/// Mirrors the roles of `CoordinateXY::HashCode` and `CoordinateLessThan` in C++ GEOS
/// for deterministic `BTreeSet`/`BTreeMap` and `HashSet`/`HashMap` membership:
/// - `-0.0` is normalized to `+0.0` so `-0.0 == +0.0` holds for both `Eq` and `Hash`.
/// - All `NaN` bit patterns are canonicalized to [`QUIET_NAN_BITS`].
/// - Ordering matches 2D lexicographic `(x, y)` order for all finite/infinite values.
#[derive(Debug, Clone, Copy)]
pub struct CoordKey2D {
    x: f64,
    y: f64,
}

impl CoordKey2D {
    /// Creates a canonical 2D key from `(x, y)`.
    #[inline]
    pub fn new(x: f64, y: f64) -> Self {
        Self {
            x: normalize_f64_for_key(x),
            y: normalize_f64_for_key(y),
        }
    }

    /// Creates a canonical 2D key from any [`Coord`].
    #[inline]
    pub fn from_coord(c: &impl Coord) -> Self {
        Self::new(c.x(), c.y())
    }

    /// Returns the normalized X ordinate.
    #[inline]
    pub const fn x(self) -> f64 {
        self.x
    }

    /// Returns the normalized Y ordinate.
    #[inline]
    pub const fn y(self) -> f64 {
        self.y
    }

    /// Converts this key back to a [`CoordinateXY`].
    #[inline]
    pub const fn to_xy(self) -> CoordinateXY {
        CoordinateXY::new(self.x, self.y)
    }

    #[inline]
    fn canonical_bits(v: f64) -> u64 {
        if v.is_nan() {
            QUIET_NAN_BITS
        } else if v == 0.0 {
            0.0_f64.to_bits()
        } else {
            v.to_bits()
        }
    }
}

impl PartialEq for CoordKey2D {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        Self::canonical_bits(self.x) == Self::canonical_bits(other.x)
            && Self::canonical_bits(self.y) == Self::canonical_bits(other.y)
    }
}

impl Eq for CoordKey2D {}

impl PartialOrd for CoordKey2D {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for CoordKey2D {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        match self.x.total_cmp(&other.x) {
            Ordering::Equal => self.y.total_cmp(&other.y),
            ord => ord,
        }
    }
}

impl Hash for CoordKey2D {
    #[inline]
    fn hash<H: Hasher>(&self, state: &mut H) {
        Self::canonical_bits(self.x).hash(state);
        Self::canonical_bits(self.y).hash(state);
    }
}

/// Computes a 2D hash matching `CoordinateXY::HashCode` (ignoring Z/M for consistency with `==`).
#[inline]
pub fn hash_coord_2d<H: Hasher>(coord: &impl Coord, state: &mut H) {
    CoordKey2D::from_coord(coord).hash(state);
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::{BTreeSet, HashSet};

    #[test]
    fn coordinate_type_properties_and_common() {
        assert_eq!(CoordinateType::XY.to_string(), "XY");
        assert_eq!(CoordinateType::XYZ.to_string(), "XYZ");
        assert_eq!(CoordinateType::XYM.to_string(), "XYM");
        assert_eq!(CoordinateType::XYZM.to_string(), "XYZM");

        assert_eq!(CoordinateType::XY.stride(), 2);
        assert_eq!(CoordinateType::XYZ.stride(), 3);
        assert_eq!(CoordinateType::XYM.stride(), 3);
        assert_eq!(CoordinateType::XYZM.stride(), 4);

        assert_eq!(
            CoordinateType::XY.common(CoordinateType::XY),
            CoordinateType::XY
        );
        assert_eq!(
            CoordinateType::XY.common(CoordinateType::XYZ),
            CoordinateType::XYZ
        );
        assert_eq!(
            CoordinateType::XY.common(CoordinateType::XYM),
            CoordinateType::XYM
        );
        assert_eq!(
            CoordinateType::XYZ.common(CoordinateType::XYM),
            CoordinateType::XYZM
        );
        assert_eq!(
            CoordinateType::XYM.common(CoordinateType::XYZ),
            CoordinateType::XYZM
        );
        assert_eq!(
            CoordinateType::XYM.common(CoordinateType::XYZM),
            CoordinateType::XYZM
        );

        assert_eq!(Ordinate::from_index(0), Some(Ordinate::X));
        assert_eq!(Ordinate::from_index(3), Some(Ordinate::M));
        assert_eq!(Ordinate::from_index(4), None);
    }

    #[test]
    fn default_null_and_validity() {
        let d_xy = CoordinateXY::default();
        assert_eq!((d_xy.x, d_xy.y), (0.0, 0.0));
        assert!(d_xy.is_valid());
        assert!(!d_xy.is_null());

        let d_xyz = Coordinate::default();
        assert_eq!((d_xyz.x, d_xyz.y), (0.0, 0.0));
        assert!(d_xyz.z.is_nan());
        assert!(d_xyz.is_valid());
        assert!(!d_xyz.is_null());

        let d_xym = CoordinateXYM::default();
        assert!(d_xym.m.is_nan());
        assert!(!d_xym.is_null());

        let d_xyzm = CoordinateXYZM::default();
        assert!(d_xyzm.z.is_nan() && d_xyzm.m.is_nan());
        assert!(!d_xyzm.is_null());

        assert!(CoordinateXY::get_null().is_null());
        assert!(Coordinate::get_null().is_null());
        assert!(CoordinateXYM::get_null().is_null());
        assert!(CoordinateXYZM::get_null().is_null());

        let mut c = Coordinate::new_xyz(1.0, 2.0, 3.0);
        c.set_null();
        assert!(c.is_null());
        assert!(!c.is_valid());

        // Partial NaN on Z is NOT null for XYZ if X/Y are finite
        assert!(!Coordinate::new_xyz(1.0, 2.0, f64::NAN).is_null());
        // Finite Z with NaN X/Y is NOT null for XYZ (matches GEOS C++ isNull())
        assert!(!Coordinate::new_xyz(f64::NAN, f64::NAN, 5.0).is_null());
        assert!(!CoordinateXY::new(f64::INFINITY, 0.0).is_valid());
    }

    #[test]
    fn equality_ordering_and_distance() {
        let a = Coordinate::new_xyz(1.0, 2.0, 10.0);
        let b = Coordinate::new_xyz(1.0, 2.0, 99.0);
        let c = Coordinate::new_xyz(1.0, 2.0, 10.0);
        let d = Coordinate::new(1.0, 2.0);
        let e = Coordinate::new(1.0, 2.0);

        // Standard == is 2D only (matching GEOS C++)
        assert_eq!(a, b);
        assert_eq!(d, e);
        assert!(!a.equals_3d(&b));
        assert!(a.equals_3d(&c));
        assert!(d.equals_3d(&e)); // NaN == NaN in equals_3d

        let m1 = CoordinateXYM::new(1.0, 2.0, 5.0);
        let m2 = CoordinateXYM::new(1.0, 2.0, 6.0);
        assert_eq!(m1, m2);
        assert!(!m1.equals_3d(&m2));
        assert!(CoordinateXYM::new_xy(1.0, 2.0).equals_3d(&CoordinateXYM::new_xy(1.0, 2.0)));

        let zm1 = CoordinateXYZM::new(1.0, 2.0, f64::NAN, 4.0);
        let zm2 = CoordinateXYZM::new(1.0, 2.0, f64::NAN, 4.0);
        let zm3 = CoordinateXYZM::new(1.0, 2.0, 3.0, 4.0);
        assert_eq!(zm1, zm3);
        assert!(zm1.equals_4d(&zm2));
        assert!(!zm1.equals_4d(&zm3));

        // Tolerance
        assert!(CoordinateXY::new(1.0, 2.0).equals_2d_tol(&CoordinateXY::new(1.05, 1.96), 0.1));
        assert!(!CoordinateXY::new(1.0, 2.0).equals_2d_tol(&CoordinateXY::new(1.2, 2.0), 0.1));

        // Distance
        let p0 = CoordinateXY::new(0.0, 0.0);
        let p1 = CoordinateXY::new(3.0, 4.0);
        assert_eq!(p0.distance_squared(&p1), 25.0);
        assert_eq!(p0.distance(&p1), 5.0);

        // Ordering
        assert!(CoordinateXY::new(1.0, 5.0) < CoordinateXY::new(2.0, 0.0));
        assert!(CoordinateXY::new(1.0, 2.0) < CoordinateXY::new(1.0, 3.0));
        assert_eq!(
            CoordinateXY::new(1.0, 2.0).compare_to(&CoordinateXY::new(1.0, 2.0)),
            0
        );
        assert!(CoordinateLessThan::less_than(
            &Coordinate::new_xyz(0.0, 1.0, 99.0),
            &Coordinate::new_xyz(0.0, 2.0, -5.0)
        ));
    }

    #[test]
    fn display_formatting_matches_geos_cpp() {
        assert_eq!(CoordinateXY::new(1.5, 2.5).to_string(), "1.5 2.5");
        assert_eq!(Coordinate::new(1.5, 2.5).to_string(), "1.5 2.5");
        assert_eq!(
            Coordinate::new_xyz(1.5, 2.5, 3.5).to_string(),
            "1.5 2.5 3.5"
        );
        assert_eq!(CoordinateXYM::new_xy(1.5, 2.5).to_string(), "1.5 2.5");
        assert_eq!(CoordinateXYM::new(1.5, 2.5, 4.5).to_string(), "1.5 2.5 4.5");
        assert_eq!(CoordinateXYZM::new_xy(1.5, 2.5).to_string(), "1.5 2.5");
        assert_eq!(
            CoordinateXYZM::new(1.5, 2.5, 3.5, f64::NAN).to_string(),
            "1.5 2.5 3.5"
        );
        assert_eq!(
            CoordinateXYZM::new(1.5, 2.5, f64::NAN, 4.5).to_string(),
            "1.5 2.5 NaN 4.5"
        );
        assert_eq!(
            CoordinateXYZM::new(1.5, 2.5, 3.5, 4.5).to_string(),
            "1.5 2.5 3.5 4.5"
        );
    }

    #[test]
    fn key_2d_handles_signed_zero_and_nan() {
        let mut hset = HashSet::new();
        hset.insert(CoordKey2D::new(-0.0, 1.0));
        assert!(hset.contains(&CoordKey2D::new(0.0, 1.0)));

        let mut bset = BTreeSet::new();
        bset.insert(CoordKey2D::new(2.0, 0.0));
        bset.insert(CoordKey2D::new(1.0, 5.0));
        bset.insert(CoordKey2D::new(1.0, -3.0));
        bset.insert(CoordKey2D::new(-0.0, 0.0));
        bset.insert(CoordKey2D::new(0.0, -0.0));
        bset.insert(CoordKey2D::new(f64::NAN, 0.0));
        assert_eq!(bset.len(), 5);

        let ordered: Vec<CoordinateXY> = bset.into_iter().map(CoordKey2D::to_xy).collect();
        assert_eq!(ordered[0], CoordinateXY::new(0.0, 0.0));
        assert_eq!(ordered[1], CoordinateXY::new(1.0, -3.0));
        assert_eq!(ordered[2], CoordinateXY::new(1.0, 5.0));
        assert_eq!(ordered[3], CoordinateXY::new(2.0, 0.0));
        assert!(ordered[4].x.is_nan());
    }

    #[test]
    fn conversions_and_generic_accessors() {
        let zm = CoordinateXYZM::new(1.0, 2.0, 3.0, 4.0);
        assert!(CoordinateXYZM::has(Ordinate::Z) && CoordinateXYZM::has(Ordinate::M));
        assert_eq!(zm.get(Ordinate::X), 1.0);
        assert_eq!(zm.get(Ordinate::Y), 2.0);
        assert_eq!(zm.get(Ordinate::Z), 3.0);
        assert_eq!(zm.get(Ordinate::M), 4.0);

        let xym: CoordinateXYM = zm.into();
        assert_eq!((xym.x, xym.y, xym.m), (1.0, 2.0, 4.0));
        assert!(!CoordinateXYM::has(Ordinate::Z));
        assert!(xym.get(Ordinate::Z).is_nan());

        let xyz: Coordinate = zm.into();
        assert_eq!((xyz.x, xyz.y, xyz.z), (1.0, 2.0, 3.0));
        assert!(!Coordinate::has(Ordinate::M));
        assert!(xyz.get(Ordinate::M).is_nan());

        let back_zm: CoordinateXYZM = xym.into();
        assert!(back_zm.z.is_nan());
        assert_eq!(back_zm.m, 4.0);

        let err_coord: ErrorCoord = xyz.into();
        assert_eq!(err_coord, ErrorCoord::xyz(1.0, 2.0, 3.0));
    }
}
