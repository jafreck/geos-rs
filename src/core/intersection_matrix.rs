//! Dimensionally Extended Nine-Intersection Model (DE-9IM) matrix
//! (`geos::geom::IntersectionMatrix`) matching GEOS 3.15.1
//! (`include/geos/geom/IntersectionMatrix.h` and `src/geom/IntersectionMatrix.cpp`).

use std::fmt;
use std::str::FromStr;

use crate::core::error::{GeosError, GeosResult};
use crate::core::topology::{Dimension, Location};

/// 3x3 DE-9IM intersection matrix indexed by `(Location, Location)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct IntersectionMatrix {
    matrix: [[Dimension; 3]; 3],
}

impl IntersectionMatrix {
    /// Creates an `IntersectionMatrix` with all 9 entries set to [`Dimension::False`] (`"FFFFFFFFF"`).
    #[inline]
    pub const fn new() -> Self {
        Self {
            matrix: [[Dimension::False; 3]; 3],
        }
    }

    /// Creates an `IntersectionMatrix` initialized from a dimension symbol string.
    ///
    /// Mirrors `IntersectionMatrix(const std::string& elements)`.
    pub fn parse(elements: &str) -> GeosResult<Self> {
        let mut im = Self::new();
        im.set_str(elements)?;
        Ok(im)
    }

    /// Tests whether a single actual [`Dimension`] satisfies a required DE-9IM pattern symbol.
    ///
    /// Mirrors `IntersectionMatrix::matches(int, char)`.
    #[inline]
    pub const fn matches_dim(actual: Dimension, required_symbol: char) -> bool {
        match required_symbol {
            '*' => true,
            'T' => matches!(
                actual,
                Dimension::True | Dimension::P | Dimension::L | Dimension::A
            ),
            'F' => matches!(actual, Dimension::False),
            '0' => matches!(actual, Dimension::P),
            '1' => matches!(actual, Dimension::L),
            '2' => matches!(actual, Dimension::A),
            _ => false,
        }
    }

    /// Tests whether this matrix matches a 9-character DE-9IM pattern string.
    ///
    /// Returns `Err(GeosError::IllegalArgument)` if `required_symbols` does not have length 9.
    pub fn matches(&self, required_symbols: &str) -> GeosResult<bool> {
        if required_symbols.chars().count() != 9 {
            return Err(GeosError::illegal_argument(format!(
                "Should be length 9, is [{required_symbols}] instead"
            )));
        }
        for (idx, req) in required_symbols.chars().enumerate() {
            let row = idx / 3;
            let col = idx % 3;
            if !Self::matches_dim(self.matrix[row][col], req) {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Tests whether `actual_symbols` matches `required_symbols`.
    ///
    /// Mirrors `IntersectionMatrix::matches(const std::string&, const std::string&)`.
    pub fn matches_strings(actual_symbols: &str, required_symbols: &str) -> GeosResult<bool> {
        let m = Self::parse(actual_symbols)?;
        m.matches(required_symbols)
    }

    /// Adds `other` to this matrix by taking the element-wise maximum dimension.
    pub fn add(&mut self, other: &Self) {
        for r in 0..3 {
            for c in 0..3 {
                if self.matrix[r][c] < other.matrix[r][c] {
                    self.matrix[r][c] = other.matrix[r][c];
                }
            }
        }
    }

    /// Sets the entry at `(row, col)` to `dim`. No-op if `row` or `col` is `Location::None`.
    #[inline]
    pub fn set(&mut self, row: Location, col: Location, dim: Dimension) {
        if let (Some(r), Some(c)) = (row.to_index(), col.to_index()) {
            self.matrix[r][c] = dim;
        }
    }

    /// Sets up to 9 entries from `dimension_symbols` in row-major order.
    ///
    /// Mirrors `IntersectionMatrix::set(const std::string&)`.
    pub fn set_str(&mut self, dimension_symbols: &str) -> GeosResult<()> {
        for (idx, ch) in dimension_symbols.chars().take(9).enumerate() {
            let dim = Dimension::from_symbol(ch)?;
            self.matrix[idx / 3][idx % 3] = dim;
        }
        Ok(())
    }

    /// Raises the entry at `(row, col)` to `min_dim` if it is currently smaller.
    #[inline]
    pub fn set_at_least(&mut self, row: Location, col: Location, min_dim: Dimension) {
        if let (Some(r), Some(c)) = (row.to_index(), col.to_index()) {
            if self.matrix[r][c] < min_dim {
                self.matrix[r][c] = min_dim;
            }
        }
    }

    /// Raises the entry at `(row, col)` to `min_dim` if both locations are valid (not `None`).
    #[inline]
    pub fn set_at_least_if_valid(&mut self, row: Location, col: Location, min_dim: Dimension) {
        if row.is_valid() && col.is_valid() {
            self.set_at_least(row, col, min_dim);
        }
    }

    /// Raises each entry to at least the corresponding symbol in `min_dimension_symbols`.
    pub fn set_at_least_str(&mut self, min_dimension_symbols: &str) -> GeosResult<()> {
        if min_dimension_symbols.chars().count() > 9 {
            return Err(GeosError::illegal_argument(format!(
                "Should have at most length 9, is [{min_dimension_symbols}] instead"
            )));
        }
        for (idx, ch) in min_dimension_symbols.chars().enumerate() {
            let dim = Dimension::from_symbol(ch)?;
            let r = idx / 3;
            let c = idx % 3;
            if self.matrix[r][c] < dim {
                self.matrix[r][c] = dim;
            }
        }
        Ok(())
    }

    /// Sets all 9 entries to `dim`.
    #[inline]
    pub fn set_all(&mut self, dim: Dimension) {
        self.matrix = [[dim; 3]; 3];
    }

    /// Gets the entry at `(row, col)` (returns `Dimension::False` if either location is `None`).
    #[inline]
    pub const fn get(&self, row: Location, col: Location) -> Dimension {
        match (row.to_index(), col.to_index()) {
            (Some(r), Some(c)) => self.matrix[r][c],
            _ => Dimension::False,
        }
    }

    /// Returns `true` if this matrix matches `FF*FF****` (geometries are disjoint).
    #[inline]
    pub const fn is_disjoint(&self) -> bool {
        matches!(
            self.get(Location::Interior, Location::Interior),
            Dimension::False
        ) && matches!(
            self.get(Location::Interior, Location::Boundary),
            Dimension::False
        ) && matches!(
            self.get(Location::Boundary, Location::Interior),
            Dimension::False
        ) && matches!(
            self.get(Location::Boundary, Location::Boundary),
            Dimension::False
        )
    }

    /// Returns `true` if `!self.is_disjoint()`.
    #[inline]
    pub const fn is_intersects(&self) -> bool {
        !self.is_disjoint()
    }

    /// Returns `true` if geometries touch (`FT*******`, `F**T*****`, or `F***T****`),
    /// always `false` for Point/Point.
    #[inline]
    pub const fn is_touches(&self, dim_a: Dimension, dim_b: Dimension) -> bool {
        let (a, b) = if (dim_a as i32) > (dim_b as i32) {
            (dim_b, dim_a)
        } else {
            (dim_a, dim_b)
        };
        let valid_pair = matches!(
            (a, b),
            (Dimension::A, Dimension::A)
                | (Dimension::L, Dimension::L)
                | (Dimension::L, Dimension::A)
                | (Dimension::P, Dimension::A)
                | (Dimension::P, Dimension::L)
        );
        if !valid_pair {
            return false;
        }
        matches!(
            self.get(Location::Interior, Location::Interior),
            Dimension::False
        ) && (Self::matches_dim(self.get(Location::Interior, Location::Boundary), 'T')
            || Self::matches_dim(self.get(Location::Boundary, Location::Interior), 'T')
            || Self::matches_dim(self.get(Location::Boundary, Location::Boundary), 'T'))
    }

    /// Returns `true` if geometries cross.
    #[inline]
    pub const fn is_crosses(&self, dim_a: Dimension, dim_b: Dimension) -> bool {
        match (dim_a, dim_b) {
            (Dimension::P, Dimension::L)
            | (Dimension::P, Dimension::A)
            | (Dimension::L, Dimension::A) => {
                Self::matches_dim(self.get(Location::Interior, Location::Interior), 'T')
                    && Self::matches_dim(self.get(Location::Interior, Location::Exterior), 'T')
            }
            (Dimension::L, Dimension::P)
            | (Dimension::A, Dimension::P)
            | (Dimension::A, Dimension::L) => {
                Self::matches_dim(self.get(Location::Interior, Location::Interior), 'T')
                    && Self::matches_dim(self.get(Location::Exterior, Location::Interior), 'T')
            }
            (Dimension::L, Dimension::L) => {
                matches!(
                    self.get(Location::Interior, Location::Interior),
                    Dimension::P
                )
            }
            _ => false,
        }
    }

    /// Returns `true` if this matrix matches `T*F**F***`.
    #[inline]
    pub const fn is_within(&self) -> bool {
        Self::matches_dim(self.get(Location::Interior, Location::Interior), 'T')
            && matches!(
                self.get(Location::Interior, Location::Exterior),
                Dimension::False
            )
            && matches!(
                self.get(Location::Boundary, Location::Exterior),
                Dimension::False
            )
    }

    /// Returns `true` if this matrix matches `T*****FF*`.
    #[inline]
    pub const fn is_contains(&self) -> bool {
        Self::matches_dim(self.get(Location::Interior, Location::Interior), 'T')
            && matches!(
                self.get(Location::Exterior, Location::Interior),
                Dimension::False
            )
            && matches!(
                self.get(Location::Exterior, Location::Boundary),
                Dimension::False
            )
    }

    /// Returns `true` if geometries are topologically equal (`T*F**FFF*` with same dimension).
    #[inline]
    pub const fn is_equals(&self, dim_a: Dimension, dim_b: Dimension) -> bool {
        if (dim_a as i32) != (dim_b as i32) {
            return false;
        }
        Self::matches_dim(self.get(Location::Interior, Location::Interior), 'T')
            && matches!(
                self.get(Location::Exterior, Location::Interior),
                Dimension::False
            )
            && matches!(
                self.get(Location::Interior, Location::Exterior),
                Dimension::False
            )
            && matches!(
                self.get(Location::Exterior, Location::Boundary),
                Dimension::False
            )
            && matches!(
                self.get(Location::Boundary, Location::Exterior),
                Dimension::False
            )
    }

    /// Returns `true` if geometries overlap (`T*T***T**` for P/P or A/A, `1*T***T**` for L/L).
    #[inline]
    pub const fn is_overlaps(&self, dim_a: Dimension, dim_b: Dimension) -> bool {
        match (dim_a, dim_b) {
            (Dimension::P, Dimension::P) | (Dimension::A, Dimension::A) => {
                Self::matches_dim(self.get(Location::Interior, Location::Interior), 'T')
                    && Self::matches_dim(self.get(Location::Interior, Location::Exterior), 'T')
                    && Self::matches_dim(self.get(Location::Exterior, Location::Interior), 'T')
            }
            (Dimension::L, Dimension::L) => {
                matches!(
                    self.get(Location::Interior, Location::Interior),
                    Dimension::L
                ) && Self::matches_dim(self.get(Location::Interior, Location::Exterior), 'T')
                    && Self::matches_dim(self.get(Location::Exterior, Location::Interior), 'T')
            }
            _ => false,
        }
    }

    /// Returns `true` if the first geometry covers the second.
    #[inline]
    pub const fn is_covers(&self) -> bool {
        let has_point_in_common =
            Self::matches_dim(self.get(Location::Interior, Location::Interior), 'T')
                || Self::matches_dim(self.get(Location::Interior, Location::Boundary), 'T')
                || Self::matches_dim(self.get(Location::Boundary, Location::Interior), 'T')
                || Self::matches_dim(self.get(Location::Boundary, Location::Boundary), 'T');
        has_point_in_common
            && matches!(
                self.get(Location::Exterior, Location::Interior),
                Dimension::False
            )
            && matches!(
                self.get(Location::Exterior, Location::Boundary),
                Dimension::False
            )
    }

    /// Returns `true` if the first geometry is covered by the second.
    #[inline]
    pub const fn is_covered_by(&self) -> bool {
        let has_point_in_common =
            Self::matches_dim(self.get(Location::Interior, Location::Interior), 'T')
                || Self::matches_dim(self.get(Location::Interior, Location::Boundary), 'T')
                || Self::matches_dim(self.get(Location::Boundary, Location::Interior), 'T')
                || Self::matches_dim(self.get(Location::Boundary, Location::Boundary), 'T');
        has_point_in_common
            && matches!(
                self.get(Location::Interior, Location::Exterior),
                Dimension::False
            )
            && matches!(
                self.get(Location::Boundary, Location::Exterior),
                Dimension::False
            )
    }

    /// Transposes this matrix in place and returns a mutable reference to `self`.
    pub fn transpose(&mut self) -> &mut Self {
        let tmp = self.matrix[1][0];
        self.matrix[1][0] = self.matrix[0][1];
        self.matrix[0][1] = tmp;

        let tmp = self.matrix[2][0];
        self.matrix[2][0] = self.matrix[0][2];
        self.matrix[0][2] = tmp;

        let tmp = self.matrix[2][1];
        self.matrix[2][1] = self.matrix[1][2];
        self.matrix[1][2] = tmp;
        self
    }

    /// Returns a transposed copy of this matrix.
    #[inline]
    pub fn transposed(&self) -> Self {
        let mut copy = *self;
        copy.transpose();
        copy
    }
}

impl Default for IntersectionMatrix {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl fmt::Display for IntersectionMatrix {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        for row in &self.matrix {
            for dim in row {
                write!(f, "{}", dim.to_symbol())?;
            }
        }
        Ok(())
    }
}

impl FromStr for IntersectionMatrix {
    type Err = GeosError;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Self::parse(s)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_parse_and_transpose() {
        let im = IntersectionMatrix::new();
        assert_eq!(im.to_string(), "FFFFFFFFF");
        assert!(im.is_disjoint());
        assert!(!im.is_intersects());

        let mut parsed: IntersectionMatrix = "212FF1FF2".parse().unwrap();
        assert_eq!(parsed.to_string(), "212FF1FF2");
        assert_eq!(
            parsed.get(Location::Interior, Location::Interior),
            Dimension::A
        );
        assert_eq!(
            parsed.get(Location::Interior, Location::Boundary),
            Dimension::L
        );
        assert_eq!(
            parsed.get(Location::Boundary, Location::Exterior),
            Dimension::L
        );

        let t = parsed.transposed();
        assert_eq!(t.to_string(), "2FF1FF212");
        parsed.transpose();
        assert_eq!(parsed, t);

        // Partial string leaves trailing entries False
        let partial = IntersectionMatrix::parse("21").unwrap();
        assert_eq!(partial.to_string(), "21FFFFFFF");

        assert!(IntersectionMatrix::parse("212XX1FF2").is_err());
    }

    #[test]
    fn matching_and_mutations() {
        let im = IntersectionMatrix::parse("212FF1FF2").unwrap();
        assert!(im.matches("T*T******").unwrap());
        assert!(im.matches("212FF1FF2").unwrap());
        assert!(!im.matches("0********").unwrap());
        assert!(im.matches("SHORT").is_err());
        assert!(IntersectionMatrix::matches_strings("0FFFFF212", "T*F**F***").unwrap());
        assert!(!IntersectionMatrix::matches_strings("0F0FFF212", "T*F**F***").unwrap());
        assert!(!IntersectionMatrix::matches_strings("0FFFFF212", "t********").unwrap());

        let mut m = IntersectionMatrix::new();
        m.set_all(Dimension::DontCare);
        assert_eq!(m.to_string(), "*********");
        m.set_at_least(Location::Interior, Location::Interior, Dimension::False);
        assert_eq!(
            m.get(Location::Interior, Location::Interior),
            Dimension::False
        );
        m.set_at_least(Location::Interior, Location::Interior, Dimension::True);
        // True (-2) < False (-1), so False is preserved
        assert_eq!(
            m.get(Location::Interior, Location::Interior),
            Dimension::False
        );
        m.set_at_least(Location::Interior, Location::Interior, Dimension::P);
        assert_eq!(m.get(Location::Interior, Location::Interior), Dimension::P);
        m.set_at_least_if_valid(Location::None, Location::Interior, Dimension::A);
        assert_eq!(m.get(Location::Interior, Location::Interior), Dimension::P);

        let mut a = IntersectionMatrix::parse("0FFFFFFFF").unwrap();
        let b = IntersectionMatrix::parse("FF2FFFFFF").unwrap();
        a.add(&b);
        assert_eq!(a.to_string(), "0F2FFFFFF");
        a.set_at_least_str("1FFFFFFFF").unwrap();
        assert_eq!(a.to_string(), "1F2FFFFFF");
        assert!(a.set_at_least_str("0123456789").is_err());
    }

    #[test]
    fn all_named_predicates() {
        // Touches
        let touch = IntersectionMatrix::parse("FTFFFFFFF").unwrap();
        assert!(touch.is_touches(Dimension::A, Dimension::A));
        assert!(touch.is_touches(Dimension::P, Dimension::L));
        assert!(touch.is_touches(Dimension::L, Dimension::P));
        assert!(!touch.is_touches(Dimension::P, Dimension::P));

        // Crosses
        let cross_ll = IntersectionMatrix::parse("0FFFFFFFF").unwrap();
        assert!(cross_ll.is_crosses(Dimension::L, Dimension::L));
        let cross_la = IntersectionMatrix::parse("1F1FFFFFF").unwrap();
        assert!(cross_la.is_crosses(Dimension::L, Dimension::A));
        assert!(!cross_la.is_crosses(Dimension::A, Dimension::A));
        let cross_al = IntersectionMatrix::parse("1FFFFF1FF").unwrap();
        assert!(cross_al.is_crosses(Dimension::A, Dimension::L));

        // Within / Contains / Covers / CoveredBy / Equals
        let within = IntersectionMatrix::parse("2FF1FF212").unwrap();
        assert!(within.is_within());
        assert!(within.is_covered_by());
        assert!(!within.is_contains());
        assert!(!within.is_covers());

        let contains = within.transposed();
        assert!(contains.is_contains());
        assert!(contains.is_covers());
        assert!(!contains.is_within());

        // Covers via boundary-boundary only (not contains)
        let boundary_cover =
            IntersectionMatrix::parse("FFFF0FFFD".replace('D', "2").as_str()).unwrap();
        assert!(boundary_cover.is_covers());
        assert!(!boundary_cover.is_contains());

        let eq = IntersectionMatrix::parse("2FFF1FFF2").unwrap();
        assert!(eq.is_equals(Dimension::A, Dimension::A));
        assert!(!eq.is_equals(Dimension::A, Dimension::L));

        // Overlaps
        let ov_aa = IntersectionMatrix::parse("212101212").unwrap();
        assert!(ov_aa.is_overlaps(Dimension::A, Dimension::A));
        assert!(!ov_aa.is_overlaps(Dimension::L, Dimension::L));
        let ov_ll = IntersectionMatrix::parse("1010F0102").unwrap();
        assert!(ov_ll.is_overlaps(Dimension::L, Dimension::L));
        assert!(!ov_ll.is_overlaps(Dimension::L, Dimension::A));
    }
}
