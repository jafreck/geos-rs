//! Core topological enums matching GEOS 3.15.1:
//! - [`Dimension`] (`include/geos/geom/Dimension.h`, `src/geom/Dimension.cpp`)
//! - [`Location`] (`include/geos/geom/Location.h`, `src/geom/Location.cpp`)
//! - [`Position`] (`include/geos/geom/Position.h`, `src/geom/Position.cpp`)
//! - [`Quadrant`] (`include/geos/geom/Quadrant.h`, `src/geom/Quadrant.cpp`)

use std::fmt;

use crate::core::coord::Coord;
use crate::core::error::{GeosError, GeosResult};

// ============================================================================
// Dimension
// ============================================================================

/// Topological dimension values for geometries and DE-9IM matrices (`geos::geom::Dimension`).
///
/// The ordering `DontCare (-3) < True (-2) < False (-1) < P (0) < L (1) < A (2)`
/// matches GEOS C++ and JTS so `IntersectionMatrix::set_at_least` works directly via `<`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(i32)]
pub enum Dimension {
    /// Wildcard matching any dimension (`'*'`, `-3`).
    DontCare = -3,
    /// Non-empty geometry of any dimension (`'T'`, `-2`, matching `{P, L, A}`).
    True = -2,
    /// Empty geometry (`'F'`, `-1`).
    False = -1,
    /// Point / 0-dimensional (`'0'`, `0`).
    P = 0,
    /// Curve / Line / 1-dimensional (`'1'`, `1`).
    L = 1,
    /// Surface / Area / 2-dimensional (`'2'`, `2`).
    A = 2,
}

impl Dimension {
    /// Returns the integer discriminant matching GEOS `Dimension::DimensionType`.
    #[inline]
    pub const fn as_i32(self) -> i32 {
        self as i32
    }

    /// Converts an integer dimension value into a [`Dimension`].
    pub fn from_i32(value: i32) -> GeosResult<Self> {
        match value {
            -3 => Ok(Self::DontCare),
            -2 => Ok(Self::True),
            -1 => Ok(Self::False),
            0 => Ok(Self::P),
            1 => Ok(Self::L),
            2 => Ok(Self::A),
            _ => Err(GeosError::illegal_argument(format!(
                "Unknown dimension value: {value}"
            ))),
        }
    }

    /// Converts this dimension value to its DE-9IM symbol character (`'F'`, `'T'`, `'*'`, `'0'`, `'1'`, `'2'`).
    #[inline]
    pub const fn to_symbol(self) -> char {
        match self {
            Self::False => 'F',
            Self::True => 'T',
            Self::DontCare => '*',
            Self::P => '0',
            Self::L => '1',
            Self::A => '2',
        }
    }

    /// Parses a DE-9IM dimension symbol character (`T`/`t`, `F`/`f`, `*`, `0`, `1`, `2`).
    pub fn from_symbol(symbol: char) -> GeosResult<Self> {
        match symbol {
            'F' | 'f' => Ok(Self::False),
            'T' | 't' => Ok(Self::True),
            '*' => Ok(Self::DontCare),
            '0' => Ok(Self::P),
            '1' => Ok(Self::L),
            '2' => Ok(Self::A),
            _ => Err(GeosError::illegal_argument(format!(
                "Unknown dimension symbol: {symbol}"
            ))),
        }
    }

    /// Converts an integer dimension value to its DE-9IM symbol (`Dimension::toDimensionSymbol`).
    pub fn to_dimension_symbol(dimension_value: i32) -> GeosResult<char> {
        Ok(Self::from_i32(dimension_value)?.to_symbol())
    }

    /// Converts a DE-9IM symbol to its integer dimension value (`Dimension::toDimensionValue`).
    pub fn to_dimension_value(dimension_symbol: char) -> GeosResult<i32> {
        Ok(Self::from_symbol(dimension_symbol)?.as_i32())
    }
}

impl fmt::Display for Dimension {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.to_symbol())
    }
}

// ============================================================================
// Location
// ============================================================================

/// Topological location of a point relative to a geometry (`geos::geom::Location`).
///
/// Also serves as row/column indices (`0..=2`) into a DE-9IM [`crate::core::intersection_matrix::IntersectionMatrix`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(i8)]
pub enum Location {
    /// Uninitialized / absent location (`-1`).
    #[default]
    None = -1,
    /// Interior of a geometry (`0`).
    Interior = 0,
    /// Boundary of a geometry (`1`).
    Boundary = 1,
    /// Exterior of a geometry (`2`).
    Exterior = 2,
}

impl Location {
    /// The three valid DE-9IM locations in row/column order `[Interior, Boundary, Exterior]`.
    pub const ALL: [Self; 3] = [Self::Interior, Self::Boundary, Self::Exterior];

    /// Returns `true` if this location is `Interior`, `Boundary`, or `Exterior` (not `None`).
    #[inline]
    pub const fn is_valid(self) -> bool {
        !matches!(self, Self::None)
    }

    /// Converts a valid location to a 0-based matrix index (`0`, `1`, `2`), or `None` for `Location::None`.
    #[inline]
    pub const fn to_index(self) -> Option<usize> {
        match self {
            Self::Interior => Some(0),
            Self::Boundary => Some(1),
            Self::Exterior => Some(2),
            Self::None => None,
        }
    }

    /// Converts a 0-based matrix index (`0`, `1`, `2`) into a [`Location`].
    #[inline]
    pub const fn from_index(index: usize) -> Option<Self> {
        match index {
            0 => Some(Self::Interior),
            1 => Some(Self::Boundary),
            2 => Some(Self::Exterior),
            _ => None,
        }
    }

    /// Returns the single-character symbol matching GEOS `operator<<(ostream&, Location)`:
    /// `'i'`, `'b'`, `'e'`, or `'-'`.
    #[inline]
    pub const fn to_symbol(self) -> char {
        match self {
            Self::Interior => 'i',
            Self::Boundary => 'b',
            Self::Exterior => 'e',
            Self::None => '-',
        }
    }
}

impl fmt::Display for Location {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.to_symbol())
    }
}

// ============================================================================
// Position
// ============================================================================

/// Side position of a [`Location`] relative to a directed graph component (`geos::geom::Position`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[repr(u8)]
pub enum Position {
    /// On a graph component (`0`).
    On = 0,
    /// To the left of a directed graph component (`1`).
    Left = 1,
    /// To the right of a directed graph component (`2`).
    Right = 2,
}

impl Position {
    /// Returns `Left` for `Right`, `Right` for `Left`, and `On` for `On`.
    ///
    /// Mirrors `Position::opposite`.
    #[inline]
    pub const fn opposite(self) -> Self {
        match self {
            Self::Left => Self::Right,
            Self::Right => Self::Left,
            Self::On => Self::On,
        }
    }

    /// Returns the numeric index (`0`, `1`, or `2`).
    #[inline]
    pub const fn as_index(self) -> usize {
        self as usize
    }

    /// Converts a numeric index (`0`, `1`, `2`) into a [`Position`].
    #[inline]
    pub const fn from_index(index: usize) -> Option<Self> {
        match index {
            0 => Some(Self::On),
            1 => Some(Self::Left),
            2 => Some(Self::Right),
            _ => None,
        }
    }
}

// ============================================================================
// Quadrant
// ============================================================================

/// Cartesian quadrant codes matching `geos::geom::Quadrant`:
/// ```text
///  1 (NW) | 0 (NE)
/// --------+--------
///  2 (SW) | 3 (SE)
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
#[repr(u8)]
pub enum Quadrant {
    /// North-East (`dx >= 0, dy >= 0`), code `0`.
    NE = 0,
    /// North-West (`dx < 0, dy >= 0`), code `1`.
    NW = 1,
    /// South-West (`dx < 0, dy < 0`), code `2`.
    SW = 2,
    /// South-East (`dx >= 0, dy < 0`), code `3`.
    SE = 3,
}

impl Quadrant {
    /// Returns the integer quadrant code (`0..=3`).
    #[inline]
    pub const fn as_i32(self) -> i32 {
        self as i32
    }

    /// Converts an integer code (`0..=3`) to a [`Quadrant`].
    #[inline]
    pub const fn from_i32(code: i32) -> Option<Self> {
        match code {
            0 => Some(Self::NE),
            1 => Some(Self::NW),
            2 => Some(Self::SW),
            3 => Some(Self::SE),
            _ => None,
        }
    }

    /// Computes the quadrant of a directed displacement `(dx, dy)`.
    ///
    /// Returns `Err(GeosError::IllegalArgument)` if `dx == 0.0 && dy == 0.0`.
    pub fn from_deltas(dx: f64, dy: f64) -> GeosResult<Self> {
        if dx == 0.0 && dy == 0.0 {
            return Err(GeosError::illegal_argument(format!(
                "Cannot compute the quadrant for point ({dx},{dy})"
            )));
        }
        Ok(if dx >= 0.0 {
            if dy >= 0.0 {
                Self::NE
            } else {
                Self::SE
            }
        } else if dy >= 0.0 {
            Self::NW
        } else {
            Self::SW
        })
    }

    /// Computes the quadrant of the directed segment from `p0` to `p1`.
    ///
    /// Returns `Err(GeosError::IllegalArgument)` if `p0` and `p1` have identical 2D coordinates.
    pub fn from_coords(p0: &impl Coord, p1: &impl Coord) -> GeosResult<Self> {
        if p1.x() == p0.x() && p1.y() == p0.y() {
            return Err(GeosError::illegal_argument(format!(
                "Cannot compute the quadrant for two identical points {p0}"
            )));
        }
        Ok(if p1.x() >= p0.x() {
            if p1.y() >= p0.y() {
                Self::NE
            } else {
                Self::SE
            }
        } else if p1.y() >= p0.y() {
            Self::NW
        } else {
            Self::SW
        })
    }

    /// Returns a trigonometric-free pseudo-angle in `[0.0, 4.0)` increasing monotonically
    /// counter-clockwise and consistent with the quadrant codes (`Quadrant::pseudoAngle`).
    #[inline]
    pub fn pseudo_angle(p0: &impl Coord, p1: &impl Coord) -> f64 {
        let dx = p1.x() - p0.x();
        let dy = p1.y() - p0.y();
        let k = dx / (dx.abs() + dy.abs());
        let w = 2.0 + if dy > 0.0 { 3.0 - k } else { 1.0 + k };
        if w >= 4.0 {
            w - 4.0
        } else {
            w
        }
    }

    /// Returns `true` if `self` and `other` are diagonally opposite quadrants (`NE`/`SW` or `NW`/`SE`).
    #[inline]
    pub const fn is_opposite(self, other: Self) -> bool {
        let diff = (self as i32 - other as i32 + 4) % 4;
        diff == 2
    }

    /// Returns the right-hand quadrant of the half-plane shared by `self` and `other`,
    /// `Some(self)` if identical, or `None` if opposite (`Quadrant::commonHalfPlane`).
    #[inline]
    pub const fn common_half_plane(self, other: Self) -> Option<Self> {
        let q1 = self as i32;
        let q2 = other as i32;
        if q1 == q2 {
            return Some(self);
        }
        if (q1 - q2 + 4) % 4 == 2 {
            return None;
        }
        let min = if q1 < q2 { q1 } else { q2 };
        let max = if q1 > q2 { q1 } else { q2 };
        if min == 0 && max == 3 {
            Some(Self::SE)
        } else {
            Self::from_i32(min)
        }
    }

    /// Returns whether `self` lies within the half-plane specified by `half_plane`.
    ///
    /// Matches GEOS `Quadrant::isInHalfPlane` verbatim (including `half_plane == SE`
    /// testing `SE || SW`).
    #[inline]
    pub const fn is_in_half_plane(self, half_plane: Self) -> bool {
        if matches!(half_plane, Self::SE) {
            matches!(self, Self::SE | Self::SW)
        } else {
            let q = self as u8;
            let hp = half_plane as u8;
            q == hp || q == hp + 1
        }
    }

    /// Returns `true` if this quadrant is northern (`NE` or `NW`).
    #[inline]
    pub const fn is_northern(self) -> bool {
        matches!(self, Self::NE | Self::NW)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::coord::CoordinateXY;

    #[test]
    fn dimension_conversions_and_ordering() {
        assert!(Dimension::DontCare < Dimension::True);
        assert!(Dimension::True < Dimension::False);
        assert!(Dimension::False < Dimension::P);
        assert!(Dimension::P < Dimension::L);
        assert!(Dimension::L < Dimension::A);

        let pairs = [
            (Dimension::DontCare, -3, '*'),
            (Dimension::True, -2, 'T'),
            (Dimension::False, -1, 'F'),
            (Dimension::P, 0, '0'),
            (Dimension::L, 1, '1'),
            (Dimension::A, 2, '2'),
        ];
        for (dim, code, sym) in pairs {
            assert_eq!(dim.as_i32(), code);
            assert_eq!(Dimension::from_i32(code).unwrap(), dim);
            assert_eq!(dim.to_symbol(), sym);
            assert_eq!(dim.to_string(), sym.to_string());
            assert_eq!(Dimension::from_symbol(sym).unwrap(), dim);
            assert_eq!(Dimension::to_dimension_symbol(code).unwrap(), sym);
            assert_eq!(Dimension::to_dimension_value(sym).unwrap(), code);
        }
        assert_eq!(Dimension::from_symbol('t').unwrap(), Dimension::True);
        assert_eq!(Dimension::from_symbol('f').unwrap(), Dimension::False);
        assert!(Dimension::from_symbol('X').is_err());
        assert!(Dimension::from_i32(99).is_err());
    }

    #[test]
    fn location_and_position_semantics() {
        assert!(!Location::None.is_valid());
        assert_eq!(Location::None.to_index(), None);
        assert_eq!(Location::None.to_symbol(), '-');
        assert_eq!(Location::Interior.to_index(), Some(0));
        assert_eq!(Location::Interior.to_symbol(), 'i');
        assert_eq!(Location::Boundary.to_index(), Some(1));
        assert_eq!(Location::Boundary.to_symbol(), 'b');
        assert_eq!(Location::Exterior.to_index(), Some(2));
        assert_eq!(Location::Exterior.to_symbol(), 'e');
        assert_eq!(Location::from_index(0), Some(Location::Interior));
        assert_eq!(Location::from_index(3), None);

        assert_eq!(Position::Left.opposite(), Position::Right);
        assert_eq!(Position::Right.opposite(), Position::Left);
        assert_eq!(Position::On.opposite(), Position::On);
        assert_eq!(
            Position::from_index(Position::Right.as_index()),
            Some(Position::Right)
        );
    }

    #[test]
    fn quadrant_operations() {
        assert_eq!(Quadrant::from_deltas(1.0, 1.0).unwrap(), Quadrant::NE);
        assert_eq!(Quadrant::from_deltas(0.0, 1.0).unwrap(), Quadrant::NE);
        assert_eq!(Quadrant::from_deltas(1.0, 0.0).unwrap(), Quadrant::NE);
        assert_eq!(Quadrant::from_deltas(-1.0, 0.0).unwrap(), Quadrant::NW);
        assert_eq!(Quadrant::from_deltas(-1.0, -1.0).unwrap(), Quadrant::SW);
        assert_eq!(Quadrant::from_deltas(1.0, -1.0).unwrap(), Quadrant::SE);
        assert!(Quadrant::from_deltas(0.0, 0.0).is_err());

        let o = CoordinateXY::new(0.0, 0.0);
        assert!(Quadrant::from_coords(&o, &o).is_err());
        assert_eq!(
            Quadrant::from_coords(&o, &CoordinateXY::new(-2.0, 3.0)).unwrap(),
            Quadrant::NW
        );

        assert!(Quadrant::NE.is_opposite(Quadrant::SW));
        assert!(Quadrant::NW.is_opposite(Quadrant::SE));
        assert!(!Quadrant::NE.is_opposite(Quadrant::NW));
        assert!(!Quadrant::NE.is_opposite(Quadrant::NE));

        assert_eq!(
            Quadrant::NE.common_half_plane(Quadrant::NE),
            Some(Quadrant::NE)
        );
        assert_eq!(
            Quadrant::NE.common_half_plane(Quadrant::NW),
            Some(Quadrant::NE)
        );
        assert_eq!(
            Quadrant::NE.common_half_plane(Quadrant::SE),
            Some(Quadrant::SE)
        );
        assert_eq!(
            Quadrant::NW.common_half_plane(Quadrant::SW),
            Some(Quadrant::NW)
        );
        assert_eq!(Quadrant::NE.common_half_plane(Quadrant::SW), None);

        assert!(Quadrant::NE.is_in_half_plane(Quadrant::NE));
        assert!(Quadrant::NW.is_in_half_plane(Quadrant::NE));
        assert!(!Quadrant::SW.is_in_half_plane(Quadrant::NE));
        assert!(Quadrant::SE.is_in_half_plane(Quadrant::SE));
        assert!(Quadrant::SW.is_in_half_plane(Quadrant::SE));

        assert!(Quadrant::NE.is_northern());
        assert!(Quadrant::NW.is_northern());
        assert!(!Quadrant::SW.is_northern());
        assert!(!Quadrant::SE.is_northern());

        // Pseudo-angle monotonicity around the unit circle
        let pts = [
            CoordinateXY::new(1.0, 0.0),   // 0
            CoordinateXY::new(1.0, 1.0),   // 0.5
            CoordinateXY::new(0.0, 1.0),   // 1.0
            CoordinateXY::new(-1.0, 1.0),  // 1.5
            CoordinateXY::new(-1.0, 0.0),  // 2.0
            CoordinateXY::new(-1.0, -1.0), // 2.5
            CoordinateXY::new(0.0, -1.0),  // 3.0
            CoordinateXY::new(1.0, -1.0),  // 3.5
        ];
        let angles: Vec<f64> = pts.iter().map(|p| Quadrant::pseudo_angle(&o, p)).collect();
        for w in angles.windows(2) {
            assert!(
                w[0] < w[1],
                "pseudo_angle not monotonic: {} vs {}",
                w[0],
                w[1]
            );
        }
        assert_eq!(angles[0], 0.0);
        assert_eq!(angles[2], 1.0);
        assert_eq!(angles[4], 2.0);
        assert_eq!(angles[6], 3.0);
    }
}
