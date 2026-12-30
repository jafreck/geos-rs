//! Grid overlay engine for fast polygon subdivision (`subdivide_by_grid`) and
//! cell intersection fractions (`grid_intersection_fractions`) matching GEOS 3.15.1
//! (`geos::operation::grid`):
//! - [`Side`] (`Side.h`)
//! - [`Crossing`] (`Crossing.h`)
//! - [`Matrix`] (`Matrix.h`)
//! - [`PerimeterDistance`] (`PerimeterDistance.h`, `PerimeterDistance.cpp`)
//! - [`Grid`], [`BoundedExtent`], [`InfiniteExtent`], [`make_infinite`], [`make_finite`]
//!   (`Grid.h`, `Grid.cpp`)
//! - [`FloodFill`] & [`fill_values`] (`FloodFill.h`, `FloodFill.cpp`)
//! - [`Traversal`] & [`TraversalAreas`] (`traversal`)
//! - [`Cell`] (`cell`)
//! - [`GridIntersection`] (`grid_intersection`)

use std::cmp::Ordering;
use std::collections::VecDeque;
use std::fmt;
use std::marker::PhantomData;
use std::ops::{AddAssign, Index, IndexMut};

use crate::algorithm::{IndexedPointInAreaLocator, PointOnGeometryLocator};
use crate::core::{CoordinateXY, Envelope, GeosError, GeosResult, Location};
use crate::geom::{Geometry, GeometryRef};

pub mod cell;
pub mod grid_intersection;
pub mod traversal;

pub use cell::Cell;
pub use grid_intersection::GridIntersection;
pub use traversal::{Traversal, TraversalAreas};

// ============================================================================
// Side
// ============================================================================

/// Side of a rectangular grid cell (`geos::operation::grid::Side`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub enum Side {
    /// Not on any side / unspecified.
    #[default]
    None,
    /// Left edge (`x == xmin`).
    Left,
    /// Right edge (`x == xmax`).
    Right,
    /// Top edge (`y == ymax`).
    Top,
    /// Bottom edge (`y == ymin`).
    Bottom,
}

impl fmt::Display for Side {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::None => f.write_str("none"),
            Self::Left => f.write_str("left"),
            Self::Right => f.write_str("right"),
            Self::Top => f.write_str("top"),
            Self::Bottom => f.write_str("bottom"),
        }
    }
}

// ============================================================================
// Crossing
// ============================================================================

/// Boundary crossing point where a segment leaves a cell (`geos::operation::grid::Crossing`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Crossing {
    side: Side,
    coord: CoordinateXY,
}

impl Crossing {
    /// Creates a `Crossing` on `side` at `(x, y)`.
    #[inline]
    pub const fn new(side: Side, x: f64, y: f64) -> Self {
        Self {
            side,
            coord: CoordinateXY::new(x, y),
        }
    }

    /// Creates a `Crossing` on `side` at coordinate `c`.
    #[inline]
    pub const fn from_coord(side: Side, c: CoordinateXY) -> Self {
        Self { side, coord: c }
    }

    /// Returns the [`Side`] crossed.
    #[inline]
    pub const fn side(&self) -> Side {
        self.side
    }

    /// Returns the crossing [`CoordinateXY`].
    #[inline]
    pub const fn coord(&self) -> CoordinateXY {
        self.coord
    }
}

// ============================================================================
// Matrix
// ============================================================================

/// Maximum total number of cells allowed in a [`Grid`] or [`Matrix`] to prevent
/// integer overflow and unbounded memory allocation.
pub const MAX_GRID_CELLS: usize = 16_777_216;

/// Dense row-major 2D matrix (`geos::operation::grid::Matrix<T>`).
#[derive(Debug, Clone, PartialEq)]
pub struct Matrix<T> {
    data: Vec<T>,
    rows: usize,
    cols: usize,
}

impl<T: Default> Matrix<T> {
    /// Fallibly creates a `rows x cols` matrix initialized with `T::default()`.
    ///
    /// Returns an error if `rows * cols` overflows, exceeds the maximum grid cell limit, or
    /// memory allocation fails.
    pub fn try_new(rows: usize, cols: usize) -> GeosResult<Self> {
        let len = rows
            .checked_mul(cols)
            .ok_or_else(|| GeosError::illegal_argument("Matrix dimensions overflow"))?;
        if len > MAX_GRID_CELLS {
            return Err(GeosError::illegal_argument(
                "Matrix cell count exceeds maximum allowed size",
            ));
        }
        let mut data = Vec::new();
        data.try_reserve_exact(len)
            .map_err(|_| GeosError::generic("Failed to allocate matrix memory"))?;
        data.resize_with(len, T::default);
        Ok(Self { data, rows, cols })
    }

    /// Creates a `rows x cols` matrix initialized with `T::default()`.
    pub fn new(rows: usize, cols: usize) -> Self {
        Self::try_new(rows, cols).expect("Matrix dimensions overflow or allocation failed")
    }
}

impl<T: Clone> Matrix<T> {
    /// Fallibly creates a `rows x cols` matrix filled with `value`.
    ///
    /// Returns an error if `rows * cols` overflows, exceeds the maximum grid cell limit, or
    /// memory allocation fails.
    pub fn try_with_value(rows: usize, cols: usize, value: T) -> GeosResult<Self> {
        let len = rows
            .checked_mul(cols)
            .ok_or_else(|| GeosError::illegal_argument("Matrix dimensions overflow"))?;
        if len > MAX_GRID_CELLS {
            return Err(GeosError::illegal_argument(
                "Matrix cell count exceeds maximum allowed size",
            ));
        }
        let mut data = Vec::new();
        data.try_reserve_exact(len)
            .map_err(|_| GeosError::generic("Failed to allocate matrix memory"))?;
        data.resize(len, value);
        Ok(Self { data, rows, cols })
    }

    /// Creates a `rows x cols` matrix filled with `value`.
    pub fn with_value(rows: usize, cols: usize, value: T) -> Self {
        Self::try_with_value(rows, cols, value)
            .expect("Matrix dimensions overflow or allocation failed")
    }

    /// Constructs a matrix from a nested row vector.
    pub fn from_rows(rows_data: &[Vec<T>]) -> GeosResult<Self> {
        let rows = rows_data.len();
        let cols = rows_data.first().map_or(0, Vec::len);
        for row in rows_data {
            if row.len() != cols {
                return Err(GeosError::illegal_argument(
                    "Matrix rows must all have equal length",
                ));
            }
        }
        let len = rows
            .checked_mul(cols)
            .ok_or_else(|| GeosError::illegal_argument("Matrix dimensions overflow"))?;
        let mut data = Vec::new();
        data.try_reserve_exact(len)
            .map_err(|_| GeosError::generic("Failed to allocate matrix memory"))?;
        for row in rows_data {
            data.extend(row.iter().cloned());
        }
        Ok(Self { data, rows, cols })
    }

    /// Fills every element in the matrix with `val`.
    #[inline]
    pub fn fill(&mut self, val: T) {
        self.data.fill(val);
    }
}

impl<T> Matrix<T> {
    /// Constructs a matrix from a flat row-major `Vec<T>`.
    pub fn from_vec(rows: usize, cols: usize, data: Vec<T>) -> GeosResult<Self> {
        let expected = rows
            .checked_mul(cols)
            .ok_or_else(|| GeosError::illegal_argument("Matrix dimensions overflow"))?;
        if data.len() != expected {
            return Err(GeosError::illegal_argument(format!(
                "Matrix buffer length {} does not match {}x{}",
                data.len(),
                rows,
                cols
            )));
        }
        Ok(Self { data, rows, cols })
    }

    /// Returns the number of rows.
    #[inline]
    pub const fn num_rows(&self) -> usize {
        self.rows
    }

    /// Returns the number of columns.
    #[inline]
    pub const fn num_cols(&self) -> usize {
        self.cols
    }

    /// Returns the total number of cells (`rows * cols`).
    #[inline]
    pub fn len(&self) -> usize {
        self.data.len()
    }

    /// Returns `true` if the matrix contains zero elements.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.data.is_empty()
    }

    /// Returns a reference to the element at `(row, col)`.
    #[inline]
    pub fn get(&self, row: usize, col: usize) -> &T {
        &self.data[row * self.cols + col]
    }

    /// Returns a mutable reference to the element at `(row, col)`.
    #[inline]
    pub fn get_mut(&mut self, row: usize, col: usize) -> &mut T {
        &mut self.data[row * self.cols + col]
    }

    /// Sets the element at `(row, col)` to `val`.
    #[inline]
    pub fn set(&mut self, row: usize, col: usize, val: T) {
        self.data[row * self.cols + col] = val;
    }

    /// Returns a slice of `row`.
    #[inline]
    pub fn row(&self, row: usize) -> &[T] {
        let start = row * self.cols;
        &self.data[start..start + self.cols]
    }

    /// Returns a mutable slice of `row`.
    #[inline]
    pub fn row_mut(&mut self, row: usize) -> &mut [T] {
        let start = row * self.cols;
        &mut self.data[start..start + self.cols]
    }

    /// Returns the underlying flat row-major slice.
    #[inline]
    pub fn data(&self) -> &[T] {
        &self.data
    }

    /// Returns a mutable reference to the underlying flat row-major slice.
    #[inline]
    pub fn data_mut(&mut self) -> &mut [T] {
        &mut self.data
    }

    /// Consumes the matrix and returns its flat row-major `Vec<T>`.
    #[inline]
    pub fn into_vec(self) -> Vec<T> {
        self.data
    }
}

impl<T: AddAssign> Matrix<T> {
    /// Adds `val` to the element at `(row, col)`.
    #[inline]
    pub fn increment(&mut self, row: usize, col: usize, val: T) {
        self.data[row * self.cols + col] += val;
    }
}

impl<T> Index<(usize, usize)> for Matrix<T> {
    type Output = T;

    #[inline]
    fn index(&self, (row, col): (usize, usize)) -> &Self::Output {
        self.get(row, col)
    }
}

impl<T> IndexMut<(usize, usize)> for Matrix<T> {
    #[inline]
    fn index_mut(&mut self, (row, col): (usize, usize)) -> &mut Self::Output {
        self.get_mut(row, col)
    }
}

// ============================================================================
// PerimeterDistance
// ============================================================================

/// Clockwise perimeter distance utilities along the boundary of an [`Envelope`]
/// (`geos::operation::grid::PerimeterDistance`).
pub struct PerimeterDistance;

impl PerimeterDistance {
    /// Computes clockwise distance along the boundary of `env` from its lower-left
    /// corner `(minx, miny)` to boundary point `c`.
    #[inline]
    pub fn get_perimeter_distance(env: &Envelope, c: &CoordinateXY) -> GeosResult<f64> {
        Self::get_perimeter_distance_xy(
            env.min_x(),
            env.min_y(),
            env.max_x(),
            env.max_y(),
            c.x,
            c.y,
        )
    }

    /// Computes clockwise distance along the boundary of `[xmin, xmax] x [ymin, ymax]`
    /// from `(xmin, ymin)` to boundary point `(x, y)`.
    pub fn get_perimeter_distance_xy(
        xmin: f64,
        ymin: f64,
        xmax: f64,
        ymax: f64,
        x: f64,
        y: f64,
    ) -> GeosResult<f64> {
        if x == xmin {
            // Left
            return Ok(y - ymin);
        }
        if y == ymax {
            // Top
            return Ok((ymax - ymin) + (x - xmin));
        }
        if x == xmax {
            // Right
            return Ok((xmax - xmin) + (ymax - ymin) + (ymax - y));
        }
        if y == ymin {
            // Bottom
            return Ok((xmax - xmin) + 2.0 * (ymax - ymin) + (xmax - x));
        }
        Err(GeosError::generic(
            "Cannot calculate perimeter distance for point not on boundary.",
        ))
    }

    /// Computes counter-clockwise distance between two clockwise perimeter measures.
    #[inline]
    pub fn get_perimeter_distance_ccw(measure1: f64, measure2: f64, perimeter: f64) -> f64 {
        if measure2 <= measure1 {
            measure1 - measure2
        } else {
            perimeter + measure1 - measure2
        }
    }

    /// Tests whether measure `x` is encountered when traveling counter-clockwise
    /// from `a` to `b`.
    #[inline]
    pub fn is_between_ccw(x: f64, a: f64, b: f64) -> bool {
        if a < b {
            x <= a || x >= b
        } else {
            x <= a && x >= b
        }
    }

    /// Exact total ordering of boundary coordinates in clockwise perimeter order
    /// starting from the lower-left corner `(minx, miny)`.
    ///
    /// Guarantees a strict total order even when points are so close that their
    /// floating-point perimeter distances are equal.
    pub fn cmp_on_perimeter(env: &Envelope, a: &CoordinateXY, b: &CoordinateXY) -> Ordering {
        if a.equals_2d(b) {
            return Ordering::Equal;
        }
        let key = |c: &CoordinateXY| -> (u8, f64) {
            if c.x == env.min_x() && c.y < env.max_y() {
                // Left edge (including bottom-left corner, excluding top-left corner)
                (0, c.y)
            } else if c.y == env.max_y() && c.x < env.max_x() {
                // Top edge (including top-left corner, excluding top-right corner)
                (1, c.x)
            } else if c.x == env.max_x() && c.y > env.min_y() {
                // Right edge (including top-right corner, excluding bottom-right corner)
                (2, -c.y)
            } else if c.y == env.min_y() {
                // Bottom edge (including bottom-right corner)
                (3, -c.x)
            } else if c.x == env.min_x() {
                // Degenerate fallback when min_y == max_y
                (0, c.y)
            } else {
                (4, 0.0)
            }
        };
        let (ea, ka) = key(a);
        let (eb, kb) = key(b);
        ea.cmp(&eb).then_with(|| ka.total_cmp(&kb))
    }

    /// Tests whether the clockwise perimeter distance of `a` is strictly less than
    /// that of `b` along `env` (`PerimeterDistance::isLessThan`).
    #[inline]
    pub fn is_less_than(env: &Envelope, a: &CoordinateXY, b: &CoordinateXY) -> bool {
        Self::cmp_on_perimeter(env, a, b) == Ordering::Less
    }
}

// ============================================================================
// Grid (BoundedExtent & InfiniteExtent)
// ============================================================================

/// Marker trait distinguishing bounded grids (`PADDING = 0`) from padded infinite
/// grids (`PADDING = 1`).
pub trait GridExtent: Copy + Clone + fmt::Debug + PartialEq + Eq {
    /// Number of padding rows/columns added on each side (`0` or `1`).
    const PADDING: usize;
    /// Whether this grid has an outer domain padding ring.
    const IS_INFINITE: bool;
}

/// Marker type for a bounded grid without outer padding (`geos::operation::grid::bounded_extent`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct BoundedExtent;

impl GridExtent for BoundedExtent {
    const PADDING: usize = 0;
    const IS_INFINITE: bool = false;
}

/// Marker type for a padded grid covering an outer domain (`geos::operation::grid::infinite_extent`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct InfiniteExtent;

impl GridExtent for InfiniteExtent {
    const PADDING: usize = 1;
    const IS_INFINITE: bool = true;
}

/// Type alias for a bounded [`Grid`].
pub type BoundedGrid = Grid<BoundedExtent>;

/// Type alias for an infinite (padded) [`Grid`].
pub type InfiniteGrid = Grid<InfiniteExtent>;

/// Regular rectangular grid covering an [`Envelope`] extent, optionally surrounded
/// by a 1-cell padding ring covering a larger domain (`geos::operation::grid::Grid`).
#[derive(Debug, Clone)]
pub struct Grid<E: GridExtent> {
    extent: Envelope,
    domain: Envelope,
    dx: f64,
    dy: f64,
    x_orig: f64,
    y_orig: f64,
    skip_rows: usize,
    skip_cols: usize,
    num_rows: usize,
    num_cols: usize,
    _marker: PhantomData<E>,
}

fn compute_grid_dimensions(
    extent: &Envelope,
    dx: f64,
    dy: f64,
    padding: usize,
) -> GeosResult<(usize, usize)> {
    if !extent.is_null()
        && !(extent.min_x().is_finite()
            && extent.max_x().is_finite()
            && extent.min_y().is_finite()
            && extent.max_y().is_finite())
    {
        return Err(GeosError::illegal_argument(
            "Grid extent coordinates must be finite",
        ));
    }

    let has_height = !extent.is_null() && extent.max_y() > extent.min_y();
    let has_width = !extent.is_null() && extent.max_x() > extent.min_x();

    if has_width && !(dx > 0.0 && dx.is_finite()) {
        return Err(GeosError::illegal_argument(
            "Grid cell width dx must be positive and finite",
        ));
    }
    if has_height && !(dy > 0.0 && dy.is_finite()) {
        return Err(GeosError::illegal_argument(
            "Grid cell height dy must be positive and finite",
        ));
    }

    let interior_rows = if has_height {
        let raw_rows = (extent.height() / dy).round();
        if !raw_rows.is_finite() || raw_rows < 0.0 || raw_rows > (MAX_GRID_CELLS as f64) {
            return Err(GeosError::illegal_argument(
                "Grid row count is non-finite or exceeds maximum allowed size",
            ));
        }
        raw_rows as usize
    } else {
        0
    };

    let interior_cols = if has_width {
        let raw_cols = (extent.width() / dx).round();
        if !raw_cols.is_finite() || raw_cols < 0.0 || raw_cols > (MAX_GRID_CELLS as f64) {
            return Err(GeosError::illegal_argument(
                "Grid column count is non-finite or exceeds maximum allowed size",
            ));
        }
        raw_cols as usize
    } else {
        0
    };

    let pad = padding
        .checked_mul(2)
        .ok_or_else(|| GeosError::illegal_argument("Grid padding overflow"))?;
    let num_rows = interior_rows
        .checked_add(pad)
        .ok_or_else(|| GeosError::illegal_argument("Grid row count overflow"))?;
    let num_cols = interior_cols
        .checked_add(pad)
        .ok_or_else(|| GeosError::illegal_argument("Grid column count overflow"))?;

    if num_rows > MAX_GRID_CELLS || num_cols > MAX_GRID_CELLS {
        return Err(GeosError::illegal_argument(
            "Grid dimensions exceed maximum allowed size",
        ));
    }

    let total_cells = num_rows
        .checked_mul(num_cols)
        .ok_or_else(|| GeosError::illegal_argument("Grid cell count overflow"))?;
    if total_cells > MAX_GRID_CELLS {
        return Err(GeosError::illegal_argument(
            "Grid cell count exceeds maximum allowed size",
        ));
    }

    Ok((num_rows, num_cols))
}

impl Grid<BoundedExtent> {
    /// Constructs a bounded grid covering `extent` with cell size `(dx, dy)`.
    pub fn new(extent: Envelope, dx: f64, dy: f64) -> GeosResult<Self> {
        let (num_rows, num_cols) =
            compute_grid_dimensions(&extent, dx, dy, BoundedExtent::PADDING)?;

        Ok(Self {
            extent,
            domain: Envelope::NULL,
            dx,
            dy,
            x_orig: extent.min_x(),
            y_orig: extent.max_y(),
            skip_rows: 0,
            skip_cols: 0,
            num_rows,
            num_cols,
            _marker: PhantomData,
        })
    }

    /// Creates an empty bounded grid.
    pub fn make_empty() -> Self {
        Self {
            extent: Envelope::from_xy(0.0, 0.0, 0.0, 0.0),
            domain: Envelope::NULL,
            dx: 0.0,
            dy: 0.0,
            x_orig: 0.0,
            y_orig: 0.0,
            skip_rows: 0,
            skip_cols: 0,
            num_rows: 0,
            num_cols: 0,
            _marker: PhantomData,
        }
    }

    /// Returns the spatial [`Envelope`] of cell `(row, col)`.
    ///
    /// Returns [`Envelope::NULL`] if the grid has an empty axis or `(row, col)` is out of bounds.
    pub fn get_cell_envelope(&self, row: usize, col: usize) -> Envelope {
        if self.num_rows == 0 || self.num_cols == 0 || row >= self.num_rows || col >= self.num_cols
        {
            return Envelope::NULL;
        }
        let cell_xmin = self.x_orig + ((col + self.skip_cols) as f64) * self.dx;
        let cell_xmax = if col + 1 == self.num_cols {
            self.xmax()
        } else {
            self.x_orig + ((col + self.skip_cols + 1) as f64) * self.dx
        };
        let cell_ymin = if row + 1 == self.num_rows {
            self.ymin()
        } else {
            self.y_orig - ((row + self.skip_rows + 1) as f64) * self.dy
        };
        let cell_ymax = self.y_orig - ((row + self.skip_rows) as f64) * self.dy;
        Envelope::from_xy(cell_xmin, cell_xmax, cell_ymin, cell_ymax)
    }

    /// Shrinks this bounded grid to contain only `b`.
    pub fn shrink_to_fit(&self, b: &Envelope, calc_extent_from_new_grid: bool) -> GeosResult<Self> {
        let Some(reduced_box) = self.compute_reduced_box(b, calc_extent_from_new_grid)? else {
            return Ok(Self::make_empty());
        };
        let mut reduced = Self::new(reduced_box, self.dx, self.dy)?;
        if !calc_extent_from_new_grid {
            reduced.x_orig = self.x_orig;
            reduced.y_orig = self.y_orig;
            reduced.skip_rows = reduced.get_row_offset(self);
            reduced.skip_cols = reduced.get_col_offset(self);
        } else if !reduced.extent.contains(b) {
            return Err(GeosError::generic("Shrink operation failed."));
        }
        Ok(reduced)
    }

    /// Crops this grid to its intersection with `e`.
    pub fn crop(&self, e: &Envelope) -> GeosResult<Self> {
        if self.extent.intersects(e) {
            self.shrink_to_fit(&e.intersection(&self.extent), true)
        } else {
            Ok(Self::make_empty())
        }
    }
}

impl Grid<InfiniteExtent> {
    /// Constructs a padded infinite grid covering `extent` with cell size `(dx, dy)`
    /// surrounded by a padding ring extending to `domain`.
    pub fn with_domain(extent: Envelope, dx: f64, dy: f64, domain: Envelope) -> GeosResult<Self> {
        let (num_rows, num_cols) =
            compute_grid_dimensions(&extent, dx, dy, InfiniteExtent::PADDING)?;

        let ret = Self {
            extent,
            domain,
            dx,
            dy,
            x_orig: extent.min_x(),
            y_orig: extent.max_y(),
            skip_rows: 0,
            skip_cols: 0,
            num_rows,
            num_cols,
            _marker: PhantomData,
        };

        if !ret.is_empty()
            && (ret.domain.min_x() >= ret.extent.min_x()
                || ret.domain.max_x() <= ret.extent.max_x()
                || ret.domain.min_y() >= ret.extent.min_y()
                || ret.domain.max_y() <= ret.extent.max_y())
        {
            return Err(GeosError::illegal_argument(
                "Domain of infinite grid must be larger than extent",
            ));
        }

        Ok(ret)
    }

    /// Creates an empty infinite grid (`2 x 2` padding cells).
    pub fn make_empty() -> Self {
        Self {
            extent: Envelope::from_xy(0.0, 0.0, 0.0, 0.0),
            domain: Envelope::NULL,
            dx: 0.0,
            dy: 0.0,
            x_orig: 0.0,
            y_orig: 0.0,
            skip_rows: 0,
            skip_cols: 0,
            num_rows: 2,
            num_cols: 2,
            _marker: PhantomData,
        }
    }

    /// Returns the outer domain envelope.
    #[inline]
    pub const fn domain(&self) -> &Envelope {
        &self.domain
    }

    /// Returns the spatial [`Envelope`] of cell `(row, col)` including padding cells.
    ///
    /// Returns [`Envelope::NULL`] if `(row, col)` is out of bounds.
    pub fn get_cell_envelope(&self, row: usize, col: usize) -> Envelope {
        if self.num_rows == 0 || self.num_cols == 0 || row >= self.num_rows || col >= self.num_cols
        {
            return Envelope::NULL;
        }

        let cell_xmin = if col == 0 {
            self.domain.min_x()
        } else if col + 1 == self.num_cols {
            self.xmax()
        } else {
            self.x_orig + ((self.skip_cols + col - 1) as f64) * self.dx
        };

        let cell_xmax = match self.num_cols - col {
            1 => self.domain.max_x(),
            2 => self.xmax(),
            _ => self.x_orig + ((self.skip_cols + col) as f64) * self.dx,
        };

        let cell_ymax = if row == 0 {
            self.domain.max_y()
        } else if row + 1 == self.num_rows {
            self.ymin()
        } else {
            self.y_orig - ((self.skip_rows + row - 1) as f64) * self.dy
        };

        let cell_ymin = match self.num_rows - row {
            1 => self.domain.min_y(),
            2 => self.ymin(),
            _ => self.y_orig - ((self.skip_rows + row) as f64) * self.dy,
        };

        Envelope::from_xy(cell_xmin, cell_xmax, cell_ymin, cell_ymax)
    }

    /// Shrinks this infinite grid to contain only `b`.
    pub fn shrink_to_fit(&self, b: &Envelope, calc_extent_from_new_grid: bool) -> GeosResult<Self> {
        let Some(reduced_box) = self.compute_reduced_box(b, calc_extent_from_new_grid)? else {
            return Ok(Self::make_empty());
        };
        let mut reduced = Self::with_domain(reduced_box, self.dx, self.dy, self.domain)?;
        if !calc_extent_from_new_grid {
            reduced.x_orig = self.x_orig;
            reduced.y_orig = self.y_orig;
            reduced.skip_rows = reduced.get_row_offset(self);
            reduced.skip_cols = reduced.get_col_offset(self);
        } else if !reduced.extent.contains(b) {
            return Err(GeosError::generic("Shrink operation failed."));
        }
        Ok(reduced)
    }

    /// Crops this grid to its intersection with `e`.
    pub fn crop(&self, e: &Envelope) -> GeosResult<Self> {
        if self.extent.intersects(e) {
            self.shrink_to_fit(&e.intersection(&self.extent), true)
        } else {
            Ok(Self::make_empty())
        }
    }
}

impl<E: GridExtent> Grid<E> {
    /// Returns the column index containing `x`.
    pub fn get_column(&self, x: f64) -> GeosResult<usize> {
        if x.is_nan() {
            return Err(GeosError::illegal_argument("x coordinate is NaN"));
        }
        if E::PADDING > 0 {
            if self.num_cols < 2 * E::PADDING {
                return Err(GeosError::illegal_argument("Grid has invalid column count"));
            }
            if x < self.extent.min_x() {
                return Ok(0);
            }
            if x > self.extent.max_x() {
                return Ok(self.num_cols - 1);
            }
            if x == self.extent.max_x() {
                return Ok(self.num_cols - 2);
            }
            if self.num_cols == 2 * E::PADDING {
                return Ok(0);
            }
        } else {
            if self.num_cols == 0 {
                return Err(GeosError::illegal_argument("Grid has no columns"));
            }
            if x < self.extent.min_x() || x > self.extent.max_x() {
                return Err(GeosError::illegal_argument("x out of range"));
            }
            if x == self.extent.max_x() {
                return Ok(self.num_cols - 1);
            }
        }

        let max_col = self.num_cols - 1 - E::PADDING;
        let max_interior = max_col - E::PADDING;
        let offset = ((x - self.extent.min_x()) / self.dx).floor();
        let col = if offset <= 0.0 {
            E::PADDING
        } else if !offset.is_finite() || offset >= (max_interior as f64) {
            max_col
        } else {
            (E::PADDING + (offset as usize)).min(max_col)
        };
        Ok(col)
    }

    /// Returns the row index containing `y` (row `0` is at the top / `ymax`).
    pub fn get_row(&self, y: f64) -> GeosResult<usize> {
        if y.is_nan() {
            return Err(GeosError::illegal_argument("y coordinate is NaN"));
        }
        if E::PADDING > 0 {
            if self.num_rows < 2 * E::PADDING {
                return Err(GeosError::illegal_argument("Grid has invalid row count"));
            }
            if y > self.extent.max_y() {
                return Ok(0);
            }
            if y < self.extent.min_y() {
                return Ok(self.num_rows - 1);
            }
            if y == self.extent.min_y() {
                return Ok(self.num_rows - 2);
            }
            if self.num_rows == 2 * E::PADDING {
                return Ok(0);
            }
        } else {
            if self.num_rows == 0 {
                return Err(GeosError::illegal_argument("Grid has no rows"));
            }
            if y < self.extent.min_y() || y > self.extent.max_y() {
                return Err(GeosError::illegal_argument("y out of range"));
            }
            if y == self.extent.min_y() {
                return Ok(self.num_rows - 1);
            }
        }

        let max_row = self.num_rows - 1 - E::PADDING;
        let max_interior = max_row - E::PADDING;
        let offset = ((self.extent.max_y() - y) / self.dy).floor();
        let row = if offset <= 0.0 {
            E::PADDING
        } else if !offset.is_finite() || offset >= (max_interior as f64) {
            max_row
        } else {
            (E::PADDING + (offset as usize)).min(max_row)
        };
        Ok(row)
    }

    /// Returns the flat row-major cell index containing `(x, y)`.
    #[inline]
    pub fn get_cell(&self, x: f64, y: f64) -> GeosResult<usize> {
        let row = self.get_row(y)?;
        let col = self.get_column(x)?;
        row.checked_mul(self.num_cols)
            .and_then(|base| base.checked_add(col))
            .ok_or_else(|| GeosError::illegal_argument("Grid cell index overflow"))
    }

    /// Returns `true` if the interior grid has zero rows or zero columns.
    #[inline]
    pub const fn is_empty(&self) -> bool {
        self.num_rows <= 2 * E::PADDING || self.num_cols <= 2 * E::PADDING
    }

    /// Returns the total number of rows (including padding).
    #[inline]
    pub const fn num_rows(&self) -> usize {
        self.num_rows
    }

    /// Returns the total number of columns (including padding).
    #[inline]
    pub const fn num_cols(&self) -> usize {
        self.num_cols
    }

    /// Returns the total number of cells (`num_rows * num_cols`), saturating on overflow.
    #[inline]
    pub const fn size(&self) -> usize {
        match self.num_rows.checked_mul(self.num_cols) {
            Some(n) => n,
            None => usize::MAX,
        }
    }

    /// Returns `Some(num_rows * num_cols)` or `None` on arithmetic overflow.
    #[inline]
    pub const fn checked_size(&self) -> Option<usize> {
        self.num_rows.checked_mul(self.num_cols)
    }

    /// Returns the minimum X of the regular grid extent.
    #[inline]
    pub const fn xmin(&self) -> f64 {
        self.extent.min_x()
    }

    /// Returns the maximum X of the regular grid extent.
    #[inline]
    pub const fn xmax(&self) -> f64 {
        self.extent.max_x()
    }

    /// Returns the minimum Y of the regular grid extent.
    #[inline]
    pub const fn ymin(&self) -> f64 {
        self.extent.min_y()
    }

    /// Returns the maximum Y of the regular grid extent.
    #[inline]
    pub const fn ymax(&self) -> f64 {
        self.extent.max_y()
    }

    /// Returns the cell width `dx`.
    #[inline]
    pub const fn dx(&self) -> f64 {
        self.dx
    }

    /// Returns the cell height `dy`.
    #[inline]
    pub const fn dy(&self) -> f64 {
        self.dy
    }

    /// Returns the regular grid [`Envelope`].
    #[inline]
    pub const fn extent(&self) -> &Envelope {
        &self.extent
    }

    /// Returns the row offset of `self` relative to `other` (assuming equal `dy`).
    #[inline]
    pub fn get_row_offset(&self, other: &Self) -> usize {
        if self.dy == 0.0 {
            return 0;
        }
        ((other.extent.max_y() - self.extent.max_y()).abs() / self.dy).round() as usize
    }

    /// Returns the column offset of `self` relative to `other` (assuming equal `dx`).
    #[inline]
    pub fn get_col_offset(&self, other: &Self) -> usize {
        if self.dx == 0.0 {
            return 0;
        }
        ((self.extent.min_x() - other.extent.min_x()).abs() / self.dx).round() as usize
    }

    /// Returns the X coordinate at the center of column `col`.
    #[inline]
    pub fn get_col_x(&self, col: usize) -> f64 {
        self.extent.min_x() + (((col as f64) - (E::PADDING as f64)) + 0.5) * self.dx
    }

    /// Returns the Y coordinate at the center of row `row`.
    #[inline]
    pub fn get_row_y(&self, row: usize) -> f64 {
        self.extent.max_y() - (((row as f64) - (E::PADDING as f64)) + 0.5) * self.dy
    }

    fn compute_reduced_box(
        &self,
        b: &Envelope,
        calc_extent_from_new_grid: bool,
    ) -> GeosResult<Option<Envelope>> {
        if b.is_null() || b.area() == 0.0 {
            return Ok(None);
        }

        if b.min_x() < self.extent.min_x()
            || b.min_y() < self.extent.min_y()
            || b.max_x() > self.extent.max_x()
            || b.max_y() > self.extent.max_y()
        {
            return Err(GeosError::illegal_argument(
                "Cannot shrink extent to bounds larger than original.",
            ));
        }

        if self.is_empty() {
            return Ok(None);
        }

        let mut col0 = self.get_column(b.min_x())?;
        let mut row1 = self.get_row(b.max_y())?;

        let mut snapped_xmin =
            self.extent.min_x() + ((col0 as f64) - (E::PADDING as f64)) * self.dx;
        let mut snapped_ymax =
            self.extent.max_y() - ((row1 as f64) - (E::PADDING as f64)) * self.dy;

        if b.min_x() < snapped_xmin && col0 > E::PADDING {
            snapped_xmin -= self.dx;
            col0 -= 1;
        }
        if b.max_y() > snapped_ymax && row1 > E::PADDING {
            snapped_ymax += self.dy;
            row1 -= 1;
        }

        let col1 = self.get_column(b.max_x())?;
        let row0 = self.get_row(b.min_y())?;

        let mut num_rows = 1 + row0
            .checked_sub(row1)
            .ok_or_else(|| GeosError::generic("Shrink operation failed."))?;
        let mut num_cols = 1 + col1
            .checked_sub(col0)
            .ok_or_else(|| GeosError::generic("Shrink operation failed."))?;

        if num_rows > 2 && (snapped_ymax - ((num_rows - 1) as f64) * self.dy <= b.min_y()) {
            num_rows -= 1;
        }
        if num_cols > 2 && (snapped_xmin + ((num_cols - 1) as f64) * self.dx >= b.max_x()) {
            num_cols -= 1;
        }

        let snapped_xmax =
            self.extent.min_x() + (((col0 + num_cols) as f64) - (E::PADDING as f64)) * self.dx;
        let snapped_ymin =
            self.extent.max_y() - (((row1 + num_rows) as f64) - (E::PADDING as f64)) * self.dy;

        let mut reduced_box = Envelope::from_xy(
            snapped_xmin,
            if calc_extent_from_new_grid {
                (snapped_xmin + (num_cols as f64) * self.dx).max(b.max_x())
            } else {
                snapped_xmax
            },
            if calc_extent_from_new_grid {
                (snapped_ymax - (num_rows as f64) * self.dy).min(b.min_y())
            } else {
                snapped_ymin
            },
            snapped_ymax,
        );

        // Clamp computed xmax/ymin to parent extent if FP rounding overshot within the same cell count
        if reduced_box.max_x() > self.extent.max_x() {
            if (reduced_box.width() / self.dx).round()
                == ((self.extent.max_x() - reduced_box.min_x()) / self.dx).round()
            {
                reduced_box = Envelope::from_xy(
                    reduced_box.min_x(),
                    self.extent.max_x(),
                    reduced_box.min_y(),
                    reduced_box.max_y(),
                );
            } else {
                return Err(GeosError::generic("Shrink operation failed."));
            }
        }
        if reduced_box.min_y() < self.extent.min_y() {
            if (reduced_box.height() / self.dy).round()
                == ((reduced_box.max_y() - self.extent.min_y()) / self.dy).round()
            {
                reduced_box = Envelope::from_xy(
                    reduced_box.min_x(),
                    reduced_box.max_x(),
                    self.extent.min_y(),
                    reduced_box.max_y(),
                );
            } else {
                return Err(GeosError::generic("Shrink operation failed."));
            }
        }

        Ok(Some(reduced_box))
    }
}

impl<E: GridExtent> PartialEq for Grid<E> {
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.extent == other.extent && self.dx == other.dx && self.dy == other.dy
    }
}

/// Converts a bounded grid into a padded infinite grid covering `domain`
/// (`geos::operation::grid::make_infinite`).
pub fn make_infinite(grid: &BoundedGrid, domain: Envelope) -> GeosResult<InfiniteGrid> {
    let mut ret = InfiniteGrid::with_domain(*grid.extent(), grid.dx(), grid.dy(), domain)?;
    ret.x_orig = grid.x_orig;
    ret.y_orig = grid.y_orig;
    ret.skip_cols = grid.skip_cols;
    ret.skip_rows = grid.skip_rows;
    Ok(ret)
}

/// Strips the padding ring from an infinite grid to produce a bounded grid
/// (`geos::operation::grid::make_finite`).
pub fn make_finite(grid: &InfiniteGrid) -> BoundedGrid {
    let mut ret = BoundedGrid {
        extent: grid.extent,
        domain: Envelope::NULL,
        dx: grid.dx,
        dy: grid.dy,
        x_orig: grid.x_orig,
        y_orig: grid.y_orig,
        skip_rows: grid.skip_rows,
        skip_cols: grid.skip_cols,
        num_rows: grid.num_rows.saturating_sub(2 * InfiniteExtent::PADDING),
        num_cols: grid.num_cols.saturating_sub(2 * InfiniteExtent::PADDING),
        _marker: PhantomData,
    };
    if ret.num_rows == 0 && ret.num_cols == 0 {
        ret.extent = grid.extent;
    }
    ret
}

// ============================================================================
// FloodFill
// ============================================================================

/// Sentinel values used by [`FloodFill`] for float coverage matrices
/// (`geos::operation::grid::fill_values<float>`).
pub mod fill_values {
    /// Cell is known to be entirely outside the polygon (`0.0`).
    pub const EXTERIOR: f32 = 0.0;
    /// Cell is known to be entirely inside the polygon (`1.0`).
    pub const INTERIOR: f32 = 1.0;
    /// Cell state is unknown and can be propagated via flood fill (`-1.0`).
    pub const FILLABLE: f32 = -1.0;
    /// Cell state is unknown and cannot be determined by flood fill (`-2.0`).
    pub const UNKNOWN: f32 = -2.0;
}

/// Scanline flood-fill classifier for untraversed grid cells using an indexed
/// point-in-area locator (`geos::operation::grid::FloodFill`).
#[derive(Debug, Clone)]
pub struct FloodFill {
    extent: BoundedGrid,
    locator: IndexedPointInAreaLocator,
}

impl FloodFill {
    /// Creates a `FloodFill` for geometry `g` over bounded grid `extent`.
    pub fn new(g: &Geometry, extent: BoundedGrid) -> GeosResult<Self> {
        Self::from_ref(g.as_ref(), extent)
    }

    /// Creates a `FloodFill` from a borrowed [`GeometryRef`] over `extent`.
    pub fn from_ref(g: GeometryRef<'_>, extent: BoundedGrid) -> GeosResult<Self> {
        let locator = IndexedPointInAreaLocator::from_ref(g)?;
        Ok(Self { extent, locator })
    }

    /// Returns `true` if the center of cell `(i, j)` lies strictly inside the geometry.
    #[inline]
    pub fn cell_is_inside(&self, i: usize, j: usize) -> bool {
        let p = CoordinateXY::new(self.extent.get_col_x(j), self.extent.get_row_y(i));
        self.locator.locate(&p) == Location::Interior
    }

    /// Propagates [`fill_values::INTERIOR`] and [`fill_values::EXTERIOR`] into all
    /// [`fill_values::FILLABLE`] cells in `arr` (`FloodFill::flood`).
    pub fn flood(&self, arr: &mut Matrix<f32>) -> GeosResult<()> {
        let rows = arr.num_rows();
        let cols = arr.num_cols();
        for i in 0..rows {
            for j in 0..cols {
                let v = arr[(i, j)];
                if v == fill_values::UNKNOWN {
                    return Err(GeosError::generic(
                        "Cell with unknown position encountered.",
                    ));
                } else if v == fill_values::FILLABLE {
                    let fill_val = if self.cell_is_inside(i, j) {
                        fill_values::INTERIOR
                    } else {
                        fill_values::EXTERIOR
                    };
                    flood_from_pixel(arr, i, j, fill_val);
                }
            }
        }
        Ok(())
    }
}

fn flood_from_pixel(arr: &mut Matrix<f32>, start_i: usize, start_j: usize, fill_value: f32) {
    let mut locations = VecDeque::new();
    locations.push_back((start_i, start_j));

    let num_rows = arr.num_rows();
    let num_cols = arr.num_cols();

    while let Some((i, mut j)) = locations.pop_front() {
        if arr[(i, j)] == fill_value {
            continue;
        }

        // Left
        if j > 0 && arr[(i, j - 1)] == fill_values::FILLABLE {
            locations.push_back((i, j - 1));
        }

        let j0 = j;

        // Fill right along current row until a non-fillable cell is hit
        while j < num_cols && arr[(i, j)] == fill_values::FILLABLE {
            arr[(i, j)] = fill_value;
            j += 1;
        }

        let j1 = j;

        // Scanline above
        if i > 0 {
            for col in j0..j1 {
                if arr[(i - 1, col)] == fill_values::FILLABLE {
                    locations.push_back((i - 1, col));
                }
            }
        }

        // Scanline below
        if i + 1 < num_rows {
            for col in j0..j1 {
                if arr[(i + 1, col)] == fill_values::FILLABLE {
                    locations.push_back((i + 1, col));
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateSequence;
    use crate::geom::GeometryFactory;

    #[test]
    fn side_crossing_matrix_and_perimeter_distance() {
        assert_eq!(Side::None.to_string(), "none");
        assert_eq!(Side::Left.to_string(), "left");
        assert_eq!(Side::Right.to_string(), "right");
        assert_eq!(Side::Top.to_string(), "top");
        assert_eq!(Side::Bottom.to_string(), "bottom");

        let cr = Crossing::new(Side::Top, 3.0, 10.0);
        assert_eq!(cr.side(), Side::Top);
        assert_eq!(cr.coord(), CoordinateXY::new(3.0, 10.0));

        let mut mat = Matrix::<f32>::new(2, 3);
        mat.increment(1, 2, 0.75);
        assert_eq!(mat[(1, 2)], 0.75);
        assert_eq!(mat.row(1), &[0.0, 0.0, 0.75]);

        let env = Envelope::from_xy(0.0, 10.0, 0.0, 20.0);
        let bl = CoordinateXY::new(0.0, 0.0);
        let left_mid = CoordinateXY::new(0.0, 5.0);
        let tl = CoordinateXY::new(0.0, 20.0);
        let top_mid = CoordinateXY::new(4.0, 20.0);
        let tr = CoordinateXY::new(10.0, 20.0);
        let right_mid = CoordinateXY::new(10.0, 8.0);
        let br = CoordinateXY::new(10.0, 0.0);
        let bot_mid = CoordinateXY::new(3.0, 0.0);

        assert_eq!(
            PerimeterDistance::get_perimeter_distance(&env, &bl).unwrap(),
            0.0
        );
        assert_eq!(
            PerimeterDistance::get_perimeter_distance(&env, &left_mid).unwrap(),
            5.0
        );
        assert_eq!(
            PerimeterDistance::get_perimeter_distance(&env, &tl).unwrap(),
            20.0
        );
        assert_eq!(
            PerimeterDistance::get_perimeter_distance(&env, &top_mid).unwrap(),
            24.0
        );
        assert_eq!(
            PerimeterDistance::get_perimeter_distance(&env, &tr).unwrap(),
            30.0
        );
        assert_eq!(
            PerimeterDistance::get_perimeter_distance(&env, &right_mid).unwrap(),
            42.0
        );
        assert_eq!(
            PerimeterDistance::get_perimeter_distance(&env, &br).unwrap(),
            50.0
        );
        assert_eq!(
            PerimeterDistance::get_perimeter_distance(&env, &bot_mid).unwrap(),
            57.0
        );

        // Interior point errors cleanly
        assert!(
            PerimeterDistance::get_perimeter_distance(&env, &CoordinateXY::new(5.0, 5.0)).is_err()
        );

        // Strict clockwise total ordering around boundary
        let mut pts = vec![bot_mid, tr, left_mid, br, top_mid, bl, right_mid, tl];
        pts.sort_unstable_by(|a, b| PerimeterDistance::cmp_on_perimeter(&env, a, b));
        assert_eq!(
            pts,
            vec![bl, left_mid, tl, top_mid, tr, right_mid, br, bot_mid]
        );

        assert_eq!(
            PerimeterDistance::get_perimeter_distance_ccw(5.0, 2.0, 60.0),
            3.0
        );
        assert_eq!(
            PerimeterDistance::get_perimeter_distance_ccw(2.0, 5.0, 60.0),
            57.0
        );
        assert!(PerimeterDistance::is_between_ccw(1.0, 2.0, 50.0));
        assert!(PerimeterDistance::is_between_ccw(55.0, 2.0, 50.0));
        assert!(!PerimeterDistance::is_between_ccw(10.0, 2.0, 50.0));
    }

    #[test]
    fn grid_indexing_shrinking_and_flood_fill() {
        let env = Envelope::from_xy(0.0, 10.0, 0.0, 10.0);
        let grid = BoundedGrid::new(env, 2.0, 2.0).unwrap();
        assert_eq!(grid.num_rows(), 5);
        assert_eq!(grid.num_cols(), 5);
        assert_eq!(grid.get_row(10.0).unwrap(), 0);
        assert_eq!(grid.get_row(0.0).unwrap(), 4);
        assert_eq!(grid.get_column(0.0).unwrap(), 0);
        assert_eq!(grid.get_column(10.0).unwrap(), 4);
        assert!(grid.get_column(-1.0).is_err());

        let inf = make_infinite(&grid, Envelope::from_xy(-5.0, 15.0, -5.0, 15.0)).unwrap();
        assert_eq!(inf.num_rows(), 7);
        assert_eq!(inf.num_cols(), 7);
        assert_eq!(inf.get_column(-1.0).unwrap(), 0);
        assert_eq!(inf.get_column(12.0).unwrap(), 6);
        assert_eq!(inf.get_column(10.0).unwrap(), 5);
        assert_eq!(
            inf.get_cell_envelope(0, 0),
            Envelope::from_xy(-5.0, 0.0, 10.0, 15.0)
        );
        assert_eq!(
            inf.get_cell_envelope(1, 1),
            Envelope::from_xy(0.0, 2.0, 8.0, 10.0)
        );

        let shrunk = grid
            .shrink_to_fit(&Envelope::from_xy(2.5, 7.5, 2.5, 7.5), false)
            .unwrap();
        assert_eq!(shrunk.num_rows(), 3);
        assert_eq!(shrunk.num_cols(), 3);
        assert_eq!(shrunk.get_row_offset(&grid), 1);
        assert_eq!(shrunk.get_col_offset(&grid), 1);
        assert_eq!(shrunk.get_cell_envelope(0, 0), grid.get_cell_envelope(1, 1));

        let finite = make_finite(&inf);
        assert_eq!(finite, grid);

        // FloodFill on a square [2, 8] x [2, 8] over [0, 10]^2 (5x5 grid of 2x2 cells)
        let gf = GeometryFactory::new();
        let sq: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(8.0, 2.0),
                CoordinateXY::new(8.0, 8.0),
                CoordinateXY::new(2.0, 8.0),
                CoordinateXY::new(2.0, 2.0),
            ]))
            .unwrap()
            .into();
        let ff = FloodFill::new(&sq, grid).unwrap();
        let mut arr = Matrix::with_value(5, 5, fill_values::FILLABLE);
        // Mark border of [2..8]^2 as determined (partial) so flood fill separates inside from outside
        for i in 0..5 {
            arr[(0, i)] = fill_values::EXTERIOR;
            arr[(4, i)] = fill_values::EXTERIOR;
            arr[(i, 0)] = fill_values::EXTERIOR;
            arr[(i, 4)] = fill_values::EXTERIOR;
        }
        ff.flood(&mut arr).unwrap();
        for i in 1..4 {
            for j in 1..4 {
                assert_eq!(arr[(i, j)], fill_values::INTERIOR);
            }
        }
    }

    #[test]
    fn grid_and_matrix_reject_overflow_nonfinite_and_excessive_dimensions() {
        // Wide extent whose width overflows f64 to +inf
        let wide = Envelope::from_xy(-1e308, 1e308, 0.0, 10.0);
        assert!(BoundedGrid::new(wide, 1.0, 1.0).is_err());
        assert!(InfiniteGrid::with_domain(
            wide,
            1.0,
            1.0,
            Envelope::from_xy(-1e308, 1e308, -1.0, 11.0)
        )
        .is_err());

        // Tall extent whose height overflows f64 to +inf
        let tall = Envelope::from_xy(0.0, 10.0, -1e308, 1e308);
        assert!(BoundedGrid::new(tall, 1.0, 1.0).is_err());

        // Non-finite extent coordinates
        let inf_env = Envelope::from_xy(f64::NEG_INFINITY, 10.0, 0.0, 10.0);
        assert!(BoundedGrid::new(inf_env, 1.0, 1.0).is_err());

        // Tiny dx/dy causing infinite or excessive cell counts
        let unit = Envelope::from_xy(0.0, 10.0, 0.0, 10.0);
        assert!(BoundedGrid::new(unit, 1e-308, 1.0).is_err());
        assert!(BoundedGrid::new(unit, 1.0, 1e-308).is_err());
        assert!(BoundedGrid::new(unit, 1e-3, 1e-3).is_err()); // 10_000 x 10_000 = 100M > MAX_GRID_CELLS
        assert!(InfiniteGrid::with_domain(
            unit,
            1e-3,
            1e-3,
            Envelope::from_xy(-1.0, 11.0, -1.0, 11.0),
        )
        .is_err());

        // Degenerate zero-height extent with huge column count still rejected
        let huge_strip = Envelope::from_xy(0.0, 1e12, 0.0, 0.0);
        assert!(BoundedGrid::new(huge_strip, 1.0, 1.0).is_err());

        // Fallible Matrix constructors reject overflow and oversized dimensions
        assert!(Matrix::<f32>::try_new(usize::MAX, 2).is_err());
        assert!(Matrix::<f32>::try_with_value(usize::MAX, 2, 0.0).is_err());
        assert!(Matrix::<f32>::try_new(10_000, 10_000).is_err());
        assert!(Matrix::<f32>::try_with_value(10_000, 10_000, 1.0).is_err());

        let m0 = Matrix::<f32>::try_new(0, 5).unwrap();
        assert!(m0.is_empty());
        assert_eq!(m0.num_rows(), 0);
        assert_eq!(m0.num_cols(), 5);

        let m_from = Matrix::from_rows(&[vec![1, 2], vec![3, 4]]).unwrap();
        assert_eq!(m_from[(1, 0)], 3);
        assert!(Matrix::from_rows(&[vec![1, 2], vec![3]]).is_err());
    }

    #[test]
    fn grid_empty_axes_and_infinite_padding_offsets_do_not_underflow() {
        // Completely empty bounded grid
        let empty = BoundedGrid::make_empty();
        assert!(empty.is_empty());
        assert_eq!(empty.size(), 0);
        assert_eq!(empty.checked_size(), Some(0));
        assert!(empty.get_column(0.0).is_err());
        assert!(empty.get_row(0.0).is_err());
        assert!(empty.get_cell(0.0, 0.0).is_err());
        assert!(empty.get_cell_envelope(0, 0).is_null());

        // Positive-area extent where width / dx < 0.5 rounds num_cols to 0
        let thin_x = BoundedGrid::new(Envelope::from_xy(0.0, 0.2, 0.0, 10.0), 1.0, 1.0).unwrap();
        assert_eq!(thin_x.num_cols(), 0);
        assert_eq!(thin_x.num_rows(), 10);
        assert!(thin_x.is_empty());
        assert!(thin_x.get_column(0.1).is_err());
        assert_eq!(thin_x.get_row(5.0).unwrap(), 5);
        assert!(thin_x.get_cell_envelope(0, 0).is_null());
        let shrunk_x = thin_x
            .shrink_to_fit(&Envelope::from_xy(0.05, 0.15, 1.0, 5.0), true)
            .unwrap();
        assert!(shrunk_x.is_empty());

        // Positive-area extent where height / dy < 0.5 rounds num_rows to 0
        let thin_y = BoundedGrid::new(Envelope::from_xy(0.0, 10.0, 0.0, 0.2), 1.0, 1.0).unwrap();
        assert_eq!(thin_y.num_rows(), 0);
        assert_eq!(thin_y.num_cols(), 10);
        assert!(thin_y.is_empty());
        assert!(thin_y.get_row(0.1).is_err());
        assert_eq!(thin_y.get_column(5.0).unwrap(), 5);
        assert!(thin_y.get_cell_envelope(0, 0).is_null());
        let shrunk_y = thin_y
            .shrink_to_fit(&Envelope::from_xy(1.0, 5.0, 0.05, 0.15), true)
            .unwrap();
        assert!(shrunk_y.is_empty());

        // InfiniteGrid with col == 0 or row == 0 in get_col_x / get_row_y
        let base = BoundedGrid::new(Envelope::from_xy(0.0, 10.0, 0.0, 10.0), 2.0, 2.0).unwrap();
        let inf = make_infinite(&base, Envelope::from_xy(-5.0, 15.0, -5.0, 15.0)).unwrap();
        assert_eq!(inf.get_col_x(0), -1.0);
        assert_eq!(inf.get_col_x(1), 1.0);
        assert_eq!(inf.get_row_y(0), 11.0);
        assert_eq!(inf.get_row_y(1), 9.0);
        assert!(inf.get_cell_envelope(99, 99).is_null());

        // InfiniteGrid with single zero interior axis
        let inf_thin = make_infinite(&thin_x, Envelope::from_xy(-5.0, 5.0, -5.0, 15.0)).unwrap();
        assert!(inf_thin.is_empty());
        assert_eq!(inf_thin.get_column(0.1).unwrap(), 0);
        assert_eq!(inf_thin.get_column(-1.0).unwrap(), 0);
        assert_eq!(inf_thin.get_column(1.0).unwrap(), 1);
        let shrunk_inf = inf_thin
            .shrink_to_fit(&Envelope::from_xy(0.05, 0.15, 1.0, 5.0), true)
            .unwrap();
        assert!(shrunk_inf.is_empty());
    }
}
