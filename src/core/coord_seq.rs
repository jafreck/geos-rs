//! Packed coordinate sequence storage, iterators, binary dispatch helpers, and `CoordinateList`
//! matching GEOS 3.15.1 (`CoordinateSequence.h`, `CoordinateSequence.cpp`,
//! `CoordinateSequenceIterator.h`, `CoordinateSequences.h`, `CoordinateList.h`).

use std::fmt;
use std::iter::FusedIterator;
use std::marker::PhantomData;
use std::ops::{Index, IndexMut, RangeBounds};

use crate::core::constants::{DOUBLE_NOT_A_NUMBER, NO_COORD_INDEX};
use crate::core::coord::{
    Coord, Coordinate, CoordinateLessThan, CoordinateType, CoordinateXY, CoordinateXYM,
    CoordinateXYZM, Ordinate, DEFAULT_M, DEFAULT_X, DEFAULT_Y, DEFAULT_Z,
};
use crate::core::coord_filter::{CoordinateFilter, CoordinateMutator, CoordinateSequenceFilter};
use crate::core::error::{GeosError, GeosResult};

/// Structure-of-Arrays (SoA) ordinate buffers returned by [`CoordinateSequence::to_arrays`],
/// matching `GEOSCoordSeq_copyToArrays`.
#[derive(Debug, Clone, PartialEq)]
pub struct CoordinateArrays {
    /// X ordinates.
    pub xs: Vec<f64>,
    /// Y ordinates.
    pub ys: Vec<f64>,
    /// Optional Z ordinates (`Some` when `has_z()` is `true`).
    pub zs: Option<Vec<f64>>,
    /// Optional M ordinates (`Some` when `has_m()` is `true`).
    pub ms: Option<Vec<f64>>,
}

/// Packed, contiguous storage for a sequence of `XY`, `XYZ`, `XYM`, or `XYZM` coordinates.
///
/// Mirrors `geos::geom::CoordinateSequence` using safe packed `Vec<f64>` storage with
/// stride 2 (`XY`), 3 (`XYZ` or `XYM`), or 4 (`XYZM`).
///
/// Sequences created with undeclared dimension (`dim == 0`, e.g., [`CoordinateSequence::new`])
/// store 3 ordinates per coordinate (`[x, y, z]`) with `has_dim == false` so Z values
/// are preserved and `has_z()` / `dimension()` dynamically inspect the first coordinate's Z
/// (returning `true` / `3` when empty), matching GEOS C++ semantics without interior mutability.
#[derive(Debug, Clone)]
pub struct CoordinateSequence {
    data: Vec<f64>,
    stride: u8,
    has_dim: bool,
    has_z: bool,
    has_m: bool,
}

impl CoordinateSequence {
    /// Standard ordinate index for X (`0`).
    pub const X: usize = 0;
    /// Standard ordinate index for Y (`1`).
    pub const Y: usize = 1;
    /// Standard ordinate index for Z (`2`).
    pub const Z: usize = 2;
    /// Standard ordinate index for M (`3`).
    pub const M: usize = 3;

    // ------------------------------------------------------------------------
    // Constructors
    // ------------------------------------------------------------------------

    /// Creates an empty `CoordinateSequence` with undeclared dimension (`dim = 0`, stride 3),
    /// matching GEOS C++ default constructor `CoordinateSequence()`.
    #[inline]
    pub fn new() -> Self {
        Self {
            data: Vec::new(),
            stride: 3,
            has_dim: false,
            has_z: false,
            has_m: false,
        }
    }

    /// Creates a `CoordinateSequence` of length `size` with explicit dimension `dim`:
    /// - `0`: undeclared dimension (stride 3, initialized to `(0, 0, NaN)`)
    /// - `2`: XY (stride 2, initialized to `(0, 0)`)
    /// - `3`: XYZ (stride 3, initialized to `(0, 0, NaN)`)
    /// - `4`: XYZM (stride 4, initialized to `(0, 0, NaN, NaN)`)
    ///
    /// Returns [`GeosError::IllegalArgument`] if `dim == 1`, `dim > 4`, or allocation overflows.
    pub fn with_dim(size: usize, dim: usize) -> GeosResult<Self> {
        if dim == 1 || dim > 4 {
            return Err(GeosError::illegal_argument(
                "Declared dimension must be 2, 3, or 4",
            ));
        }
        let stride: u8 = if dim == 0 { 3 } else { dim as u8 };
        let total = size
            .checked_mul(stride as usize)
            .ok_or_else(|| GeosError::illegal_argument("CoordinateSequence size overflow"))?;
        let mut seq = Self {
            data: vec![0.0; total],
            stride,
            has_dim: dim > 0,
            has_z: dim >= 3,
            has_m: dim == 4,
        };
        seq.initialize_defaults();
        Ok(seq)
    }

    /// Creates a packed `CoordinateSequence` of length `size` with explicit `(has_z, has_m)`.
    ///
    /// Coordinates are initialized to `(0.0, 0.0, [NaN], [NaN])`.
    pub fn with_zm(size: usize, has_z: bool, has_m: bool) -> Self {
        Self::with_zm_init(size, has_z, has_m, true)
    }

    /// Creates a packed `CoordinateSequence` of length `size` with explicit `(has_z, has_m)`.
    ///
    /// When `initialize` is `true`, Z and M ordinates are initialized to `NaN` (matching GEOS);
    /// when `false`, all ordinates start at `0.0`.
    pub fn with_zm_init(size: usize, has_z: bool, has_m: bool, initialize: bool) -> Self {
        let stride = 2u8 + u8::from(has_z) + u8::from(has_m);
        let total = size
            .checked_mul(stride as usize)
            .expect("CoordinateSequence size overflow");
        let mut seq = Self {
            data: vec![0.0; total],
            stride,
            has_dim: true,
            has_z,
            has_m,
        };
        if initialize {
            seq.initialize_defaults();
        }
        seq
    }

    /// Creates an empty packed `CoordinateSequence` with pre-allocated coordinate capacity.
    pub fn with_zm_capacity(capacity: usize, has_z: bool, has_m: bool) -> Self {
        let stride = 2u8 + u8::from(has_z) + u8::from(has_m);
        let cap = capacity.saturating_mul(stride as usize);
        Self {
            data: Vec::with_capacity(cap),
            stride,
            has_dim: true,
            has_z,
            has_m,
        }
    }

    /// Creates a packed XY sequence of length `size`.
    #[inline]
    pub fn xy(size: usize) -> Self {
        Self::with_zm(size, false, false)
    }

    /// Creates a packed XYZ sequence of length `size`.
    #[inline]
    pub fn xyz(size: usize) -> Self {
        Self::with_zm(size, true, false)
    }

    /// Creates a packed XYM sequence of length `size`.
    #[inline]
    pub fn xym(size: usize) -> Self {
        Self::with_zm(size, false, true)
    }

    /// Creates a packed XYZM sequence of length `size`.
    #[inline]
    pub fn xyzm(size: usize) -> Self {
        Self::with_zm(size, true, true)
    }

    /// Creates a packed XY sequence from a slice of [`CoordinateXY`].
    pub fn from_xy(coords: &[CoordinateXY]) -> Self {
        let mut data = Vec::with_capacity(coords.len() * 2);
        for c in coords {
            data.push(c.x);
            data.push(c.y);
        }
        Self {
            data,
            stride: 2,
            has_dim: true,
            has_z: false,
            has_m: false,
        }
    }

    /// Creates a sequence from a slice of [`Coordinate`] with undeclared dimension
    /// (matching GEOS C++ `CoordinateSequence(std::initializer_list<Coordinate>)`),
    /// so `has_z()` inspects the first coordinate's Z ordinate.
    pub fn from_xyz(coords: &[Coordinate]) -> Self {
        let mut data = Vec::with_capacity(coords.len() * 3);
        for c in coords {
            data.push(c.x);
            data.push(c.y);
            data.push(c.z);
        }
        Self {
            data,
            stride: 3,
            has_dim: false,
            has_z: false,
            has_m: false,
        }
    }

    /// Creates a sequence from a slice of [`Coordinate`] with explicit `has_z = true, has_m = false`.
    pub fn from_xyz_explicit(coords: &[Coordinate]) -> Self {
        let mut seq = Self::from_xyz(coords);
        seq.has_dim = true;
        seq.has_z = true;
        seq
    }

    /// Creates a packed XYM sequence from a slice of [`CoordinateXYM`].
    pub fn from_xym(coords: &[CoordinateXYM]) -> Self {
        let mut data = Vec::with_capacity(coords.len() * 3);
        for c in coords {
            data.push(c.x);
            data.push(c.y);
            data.push(c.m);
        }
        Self {
            data,
            stride: 3,
            has_dim: true,
            has_z: false,
            has_m: true,
        }
    }

    /// Creates a packed XYZM sequence from a slice of [`CoordinateXYZM`].
    pub fn from_xyzm(coords: &[CoordinateXYZM]) -> Self {
        let mut data = Vec::with_capacity(coords.len() * 4);
        for c in coords {
            data.push(c.x);
            data.push(c.y);
            data.push(c.z);
            data.push(c.m);
        }
        Self {
            data,
            stride: 4,
            has_dim: true,
            has_z: true,
            has_m: true,
        }
    }

    /// Wraps a raw flat `Vec<f64>` as a packed `CoordinateSequence` with explicit `(has_z, has_m)`.
    ///
    /// Returns [`GeosError::IllegalArgument`] if `data.len()` is not a multiple of the stride.
    pub fn from_raw(data: Vec<f64>, has_z: bool, has_m: bool) -> GeosResult<Self> {
        let stride = 2u8 + u8::from(has_z) + u8::from(has_m);
        if data.len() % (stride as usize) != 0 {
            return Err(GeosError::illegal_argument(format!(
                "Raw coordinate buffer length {} is not a multiple of stride {}",
                data.len(),
                stride
            )));
        }
        Ok(Self {
            data,
            stride,
            has_dim: true,
            has_z,
            has_m,
        })
    }

    /// Constructs a `CoordinateSequence` from separate Structure-of-Arrays (SoA) ordinate slices
    /// (`GEOSCoordSeq_copyFromArrays`).
    ///
    /// Returns [`GeosError::IllegalArgument`] if `ys`, `zs`, or `ms` (when provided) do not
    /// have the same length as `xs`.
    pub fn from_arrays(
        xs: &[f64],
        ys: &[f64],
        zs: Option<&[f64]>,
        ms: Option<&[f64]>,
    ) -> GeosResult<Self> {
        let n = xs.len();
        if ys.len() != n {
            return Err(GeosError::illegal_argument(format!(
                "Coordinate array length mismatch: xs has {n} elements, ys has {}",
                ys.len()
            )));
        }
        if let Some(z) = zs {
            if z.len() != n {
                return Err(GeosError::illegal_argument(format!(
                    "Coordinate array length mismatch: xs has {n} elements, zs has {}",
                    z.len()
                )));
            }
        }
        if let Some(m) = ms {
            if m.len() != n {
                return Err(GeosError::illegal_argument(format!(
                    "Coordinate array length mismatch: xs has {n} elements, ms has {}",
                    m.len()
                )));
            }
        }

        let has_z = zs.is_some();
        let has_m = ms.is_some();
        let stride = 2u8 + u8::from(has_z) + u8::from(has_m);
        let cap = n
            .checked_mul(usize::from(stride))
            .ok_or_else(|| GeosError::illegal_argument("Coordinate array size overflow"))?;
        let mut data = Vec::with_capacity(cap);
        match (zs, ms) {
            (None, None) => {
                for i in 0..n {
                    data.push(xs[i]);
                    data.push(ys[i]);
                }
            }
            (Some(z), None) => {
                for i in 0..n {
                    data.push(xs[i]);
                    data.push(ys[i]);
                    data.push(z[i]);
                }
            }
            (None, Some(m)) => {
                for i in 0..n {
                    data.push(xs[i]);
                    data.push(ys[i]);
                    data.push(m[i]);
                }
            }
            (Some(z), Some(m)) => {
                for i in 0..n {
                    data.push(xs[i]);
                    data.push(ys[i]);
                    data.push(z[i]);
                    data.push(m[i]);
                }
            }
        }
        Ok(Self {
            data,
            stride,
            has_dim: true,
            has_z,
            has_m,
        })
    }

    /// Exports coordinates into separate Structure-of-Arrays (SoA) vectors
    /// ([`CoordinateArrays`]), matching `GEOSCoordSeq_copyToArrays`.
    #[must_use]
    pub fn to_arrays(&self) -> CoordinateArrays {
        let n = self.len();
        let s = self.stride as usize;
        let mut xs = Vec::with_capacity(n);
        let mut ys = Vec::with_capacity(n);
        match self.coordinate_type() {
            CoordinateType::XY => {
                for c in self.data.chunks_exact(s) {
                    xs.push(c[0]);
                    ys.push(c[1]);
                }
                CoordinateArrays {
                    xs,
                    ys,
                    zs: None,
                    ms: None,
                }
            }
            CoordinateType::XYZ => {
                let mut zs = Vec::with_capacity(n);
                for c in self.data.chunks_exact(s) {
                    xs.push(c[0]);
                    ys.push(c[1]);
                    zs.push(c[2]);
                }
                CoordinateArrays {
                    xs,
                    ys,
                    zs: Some(zs),
                    ms: None,
                }
            }
            CoordinateType::XYM => {
                let mut ms = Vec::with_capacity(n);
                for c in self.data.chunks_exact(s) {
                    xs.push(c[0]);
                    ys.push(c[1]);
                    ms.push(c[2]);
                }
                CoordinateArrays {
                    xs,
                    ys,
                    zs: None,
                    ms: Some(ms),
                }
            }
            CoordinateType::XYZM => {
                let mut zs = Vec::with_capacity(n);
                let mut ms = Vec::with_capacity(n);
                for c in self.data.chunks_exact(s) {
                    xs.push(c[0]);
                    ys.push(c[1]);
                    zs.push(c[2]);
                    ms.push(c[3]);
                }
                CoordinateArrays {
                    xs,
                    ys,
                    zs: Some(zs),
                    ms: Some(ms),
                }
            }
        }
    }

    /// Copies coordinates into caller-provided Structure-of-Arrays (SoA) output slices
    /// (`GEOSCoordSeq_copyToArrays`).
    ///
    /// If `zs` or `ms` is `Some` when the corresponding dimension is absent on `self`, the
    /// first `self.len()` elements of that slice are filled with `f64::NAN`, matching GEOS
    /// C-API `GEOSCoordSeq_copyToArrays`.
    ///
    /// Returns [`GeosError::IllegalArgument`] if any provided slice has length `< self.len()`.
    pub fn copy_to_arrays(
        &self,
        xs: &mut [f64],
        ys: &mut [f64],
        zs: Option<&mut [f64]>,
        ms: Option<&mut [f64]>,
    ) -> GeosResult<()> {
        let n = self.len();
        if xs.len() < n || ys.len() < n {
            return Err(GeosError::illegal_argument(format!(
                "Output coordinate slice too small: need at least {n} elements"
            )));
        }
        if let Some(ref z) = zs {
            if z.len() < n {
                return Err(GeosError::illegal_argument(format!(
                    "Output Z slice too small: need at least {n} elements"
                )));
            }
        }
        if let Some(ref m) = ms {
            if m.len() < n {
                return Err(GeosError::illegal_argument(format!(
                    "Output M slice too small: need at least {n} elements"
                )));
            }
        }
        let s = self.stride as usize;
        match self.coordinate_type() {
            CoordinateType::XY => {
                for (i, c) in self.data.chunks_exact(s).enumerate() {
                    xs[i] = c[0];
                    ys[i] = c[1];
                }
                if let Some(z) = zs {
                    z[..n].fill(f64::NAN);
                }
                if let Some(m) = ms {
                    m[..n].fill(f64::NAN);
                }
            }
            CoordinateType::XYZ => {
                match zs {
                    Some(z) => {
                        for (i, c) in self.data.chunks_exact(s).enumerate() {
                            xs[i] = c[0];
                            ys[i] = c[1];
                            z[i] = c[2];
                        }
                    }
                    None => {
                        for (i, c) in self.data.chunks_exact(s).enumerate() {
                            xs[i] = c[0];
                            ys[i] = c[1];
                        }
                    }
                }
                if let Some(m) = ms {
                    m[..n].fill(f64::NAN);
                }
            }
            CoordinateType::XYM => {
                match ms {
                    Some(m) => {
                        for (i, c) in self.data.chunks_exact(s).enumerate() {
                            xs[i] = c[0];
                            ys[i] = c[1];
                            m[i] = c[2];
                        }
                    }
                    None => {
                        for (i, c) in self.data.chunks_exact(s).enumerate() {
                            xs[i] = c[0];
                            ys[i] = c[1];
                        }
                    }
                }
                if let Some(z) = zs {
                    z[..n].fill(f64::NAN);
                }
            }
            CoordinateType::XYZM => match (zs, ms) {
                (Some(z), Some(m)) => {
                    for (i, c) in self.data.chunks_exact(s).enumerate() {
                        xs[i] = c[0];
                        ys[i] = c[1];
                        z[i] = c[2];
                        m[i] = c[3];
                    }
                }
                (Some(z), None) => {
                    for (i, c) in self.data.chunks_exact(s).enumerate() {
                        xs[i] = c[0];
                        ys[i] = c[1];
                        z[i] = c[2];
                    }
                }
                (None, Some(m)) => {
                    for (i, c) in self.data.chunks_exact(s).enumerate() {
                        xs[i] = c[0];
                        ys[i] = c[1];
                        m[i] = c[3];
                    }
                }
                (None, None) => {
                    for (i, c) in self.data.chunks_exact(s).enumerate() {
                        xs[i] = c[0];
                        ys[i] = c[1];
                    }
                }
            },
        }
        Ok(())
    }

    fn initialize_defaults(&mut self) {
        let s = self.stride as usize;
        match self.coordinate_type() {
            CoordinateType::XY => {
                for chunk in self.data.chunks_exact_mut(s) {
                    chunk[0] = DEFAULT_X;
                    chunk[1] = DEFAULT_Y;
                }
            }
            CoordinateType::XYZ => {
                for chunk in self.data.chunks_exact_mut(s) {
                    chunk[0] = DEFAULT_X;
                    chunk[1] = DEFAULT_Y;
                    chunk[2] = DEFAULT_Z;
                }
            }
            CoordinateType::XYM => {
                for chunk in self.data.chunks_exact_mut(s) {
                    chunk[0] = DEFAULT_X;
                    chunk[1] = DEFAULT_Y;
                    chunk[2] = DEFAULT_M;
                }
            }
            CoordinateType::XYZM => {
                for chunk in self.data.chunks_exact_mut(s) {
                    chunk[0] = DEFAULT_X;
                    chunk[1] = DEFAULT_Y;
                    chunk[2] = DEFAULT_Z;
                    chunk[3] = DEFAULT_M;
                }
            }
        }
    }

    // ------------------------------------------------------------------------
    // Properties
    // ------------------------------------------------------------------------

    /// Returns the number of coordinates in this sequence (`CoordinateSequence::size`).
    #[inline]
    pub fn len(&self) -> usize {
        match self.stride {
            2 => self.data.len() / 2,
            4 => self.data.len() / 4,
            _ => self.data.len() / 3,
        }
    }

    /// Returns `true` if this sequence contains no coordinates.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.data.is_empty()
    }

    /// Returns the number of stored `f64` ordinates per coordinate (2, 3, or 4).
    #[inline]
    pub fn stride(&self) -> usize {
        self.stride as usize
    }

    /// Returns `true` if the sequence has at least 4 points and its first and last
    /// coordinates are 2D-equal (`CoordinateSequence::isRing`).
    #[inline]
    pub fn is_ring(&self) -> bool {
        if self.len() < 4 {
            return false;
        }
        self.get_xy(0) == self.get_xy(self.len() - 1)
    }

    /// Returns `true` if this sequence stores Z ordinates (`CoordinateSequence::hasZ`).
    ///
    /// For undeclared-dimension sequences (`dim == 0`), returns `true` if empty or if
    /// the first coordinate's Z ordinate is not `NaN`.
    #[inline]
    pub fn has_z(&self) -> bool {
        if self.has_dim {
            self.has_z
        } else {
            self.data.is_empty() || !self.data[2].is_nan()
        }
    }

    /// Returns `true` if this sequence stores M ordinates (`CoordinateSequence::hasM`).
    #[inline]
    pub fn has_m(&self) -> bool {
        self.has_m
    }

    /// Returns the coordinate dimension (2, 3, or 4), matching `CoordinateSequence::getDimension`.
    #[inline]
    pub fn dimension(&self) -> usize {
        2 + usize::from(self.has_z()) + usize::from(self.has_m)
    }

    /// Returns the backing [`CoordinateType`] of this sequence.
    ///
    /// Note that an undeclared-dimension (`dim == 0`) sequence has backing type `XYZ`
    /// even when its coordinates have `z = NaN`, matching GEOS `getCoordinateType()`.
    #[inline]
    pub fn coordinate_type(&self) -> CoordinateType {
        match self.stride {
            4 => CoordinateType::XYZM,
            2 => CoordinateType::XY,
            _ => {
                if self.has_m {
                    CoordinateType::XYM
                } else {
                    CoordinateType::XYZ
                }
            }
        }
    }

    /// Changes the dimensionality of this sequence, reallocating and projecting or
    /// filling missing Z/M ordinates with `NaN` (`CoordinateSequence::setZM`).
    pub fn set_zm(&mut self, has_z: bool, has_m: bool) {
        let target_stride = 2u8 + u8::from(has_z) + u8::from(has_m);
        if has_z == self.has_z()
            && has_m == self.has_m
            && self.has_dim
            && self.stride == target_stride
        {
            return;
        }

        let mut new_seq = Self::with_zm_capacity(self.len(), has_z, has_m);
        let n = self.len();
        for i in 0..n {
            let x = self.get_x(i);
            let y = self.get_y(i);
            new_seq.data.push(x);
            new_seq.data.push(y);
            if has_z {
                new_seq.data.push(self.get_z(i));
            }
            if has_m {
                new_seq.data.push(self.get_m(i));
            }
        }
        *self = new_seq;
    }

    /// Returns `true` if any two consecutive coordinates are 2D-equal
    /// (`CoordinateSequence::hasRepeatedPoints`).
    pub fn has_repeated_points(&self) -> bool {
        let s = self.stride as usize;
        let mut i = s;
        while i < self.data.len() {
            if self.data[i - s] == self.data[i] && self.data[i + 1 - s] == self.data[i + 1] {
                return true;
            }
            i += s;
        }
        false
    }

    /// Returns `true` if any coordinate has non-finite `x`/`y` or if any two consecutive
    /// coordinates are 2D-equal (`CoordinateSequence::hasRepeatedOrInvalidPoints`).
    pub fn has_repeated_or_invalid_points(&self) -> bool {
        if self.data.is_empty() {
            return false;
        }
        if !(self.data[0].is_finite() && self.data[1].is_finite()) {
            return true;
        }
        let s = self.stride as usize;
        let mut i = s;
        while i < self.data.len() {
            if !(self.data[i].is_finite() && self.data[i + 1].is_finite()) {
                return true;
            }
            if self.data[i - s] == self.data[i] && self.data[i + 1 - s] == self.data[i + 1] {
                return true;
            }
            i += s;
        }
        false
    }

    /// Computes `(min_x, max_x, min_y, max_y)` over all coordinates, or `None` if empty.
    ///
    /// Matches `CoordinateSequence::getEnvelope()` bounds calculation.
    pub fn bounds(&self) -> Option<(f64, f64, f64, f64)> {
        if self.is_empty() {
            return None;
        }
        let mut xmin = f64::INFINITY;
        let mut ymin = f64::INFINITY;
        let mut xmax = f64::NEG_INFINITY;
        let mut ymax = f64::NEG_INFINITY;

        let s = self.stride as usize;
        let mut i = 0;
        while i < self.data.len() {
            let x = self.data[i];
            let y = self.data[i + 1];
            if x < xmin {
                xmin = x;
            }
            if x > xmax {
                xmax = x;
            }
            if y < ymin {
                ymin = y;
            }
            if y > ymax {
                ymax = y;
            }
            i += s;
        }
        Some((xmin, xmax, ymin, ymax))
    }

    // ------------------------------------------------------------------------
    // Accessors
    // ------------------------------------------------------------------------

    /// Returns the coordinate at index `i` converted to concrete type `T`.
    ///
    /// Missing ordinates (e.g., reading `Z` from an `XY` sequence) are populated with `NaN`.
    #[inline]
    pub fn get<T: Coord>(&self, i: usize) -> T {
        let base = i * (self.stride as usize);
        let x = self.data[base];
        let y = self.data[base + 1];
        let z = if T::HAS_Z {
            self.get_z_raw(base)
        } else {
            DEFAULT_Z
        };
        let m = if T::HAS_M {
            self.get_m_raw(base)
        } else {
            DEFAULT_M
        };
        T::from_xyzm(x, y, z, m)
    }

    /// Checked variant of [`Self::get`], returning `None` if `i >= self.len()`.
    #[inline]
    pub fn try_get<T: Coord>(&self, i: usize) -> Option<T> {
        if i < self.len() {
            Some(self.get(i))
        } else {
            None
        }
    }

    /// Returns the 2D coordinate at index `i`.
    #[inline]
    pub fn get_xy(&self, i: usize) -> CoordinateXY {
        let base = i * (self.stride as usize);
        CoordinateXY::new(self.data[base], self.data[base + 1])
    }

    /// Returns the 3D XYZ coordinate at index `i` (`z = NaN` if not stored).
    #[inline]
    pub fn get_xyz(&self, i: usize) -> Coordinate {
        let base = i * (self.stride as usize);
        Coordinate::new_xyz(self.data[base], self.data[base + 1], self.get_z_raw(base))
    }

    /// Returns the 3D XYM coordinate at index `i` (`m = NaN` if not stored).
    #[inline]
    pub fn get_xym(&self, i: usize) -> CoordinateXYM {
        let base = i * (self.stride as usize);
        CoordinateXYM::new(self.data[base], self.data[base + 1], self.get_m_raw(base))
    }

    /// Returns the 4D XYZM coordinate at index `i` (absent Z/M are `NaN`).
    #[inline]
    pub fn get_xyzm(&self, i: usize) -> CoordinateXYZM {
        let base = i * (self.stride as usize);
        CoordinateXYZM::new(
            self.data[base],
            self.data[base + 1],
            self.get_z_raw(base),
            self.get_m_raw(base),
        )
    }

    #[inline]
    fn get_z_raw(&self, base: usize) -> f64 {
        match self.coordinate_type() {
            CoordinateType::XYZ | CoordinateType::XYZM => {
                if self.has_z() {
                    self.data[base + 2]
                } else {
                    DOUBLE_NOT_A_NUMBER
                }
            }
            CoordinateType::XY | CoordinateType::XYM => DOUBLE_NOT_A_NUMBER,
        }
    }

    #[inline]
    fn get_m_raw(&self, base: usize) -> f64 {
        match self.coordinate_type() {
            CoordinateType::XYZM => self.data[base + 3],
            CoordinateType::XYM => self.data[base + 2],
            CoordinateType::XY | CoordinateType::XYZ => DOUBLE_NOT_A_NUMBER,
        }
    }

    /// Returns the X ordinate of coordinate `i`.
    #[inline]
    pub fn get_x(&self, i: usize) -> f64 {
        self.data[i * (self.stride as usize)]
    }

    /// Returns the Y ordinate of coordinate `i`.
    #[inline]
    pub fn get_y(&self, i: usize) -> f64 {
        self.data[i * (self.stride as usize) + 1]
    }

    /// Returns the Z ordinate of coordinate `i`, or `NaN` if this sequence does not store Z.
    #[inline]
    pub fn get_z(&self, i: usize) -> f64 {
        self.get_z_raw(i * (self.stride as usize))
    }

    /// Returns the M ordinate of coordinate `i`, or `NaN` if this sequence does not store M.
    #[inline]
    pub fn get_m(&self, i: usize) -> f64 {
        self.get_m_raw(i * (self.stride as usize))
    }

    /// Returns the specified [`Ordinate`] of coordinate `i` (`CoordinateSequence::getOrdinate`).
    #[inline]
    pub fn get_ordinate(&self, i: usize, ordinate: Ordinate) -> f64 {
        match ordinate {
            Ordinate::X => self.get_x(i),
            Ordinate::Y => self.get_y(i),
            Ordinate::Z => self.get_z(i),
            Ordinate::M => self.get_m(i),
        }
    }

    /// Returns ordinate `ordinate_index` (`0=X, 1=Y, 2=Z, 3=M`) of coordinate `i`, or `NaN` if unknown.
    #[inline]
    pub fn get_ordinate_index(&self, i: usize, ordinate_index: usize) -> f64 {
        match Ordinate::from_index(ordinate_index) {
            Some(ord) => self.get_ordinate(i, ord),
            None => DOUBLE_NOT_A_NUMBER,
        }
    }

    /// Returns the first coordinate as type `T`, or `None` if empty.
    #[inline]
    pub fn front<T: Coord>(&self) -> Option<T> {
        if self.is_empty() {
            None
        } else {
            Some(self.get(0))
        }
    }

    /// Returns the last coordinate as type `T`, or `None` if empty.
    #[inline]
    pub fn back<T: Coord>(&self) -> Option<T> {
        let n = self.len();
        if n == 0 {
            None
        } else {
            Some(self.get(n - 1))
        }
    }

    /// Returns the first 2D coordinate, or `None` if empty.
    #[inline]
    pub fn front_xy(&self) -> Option<CoordinateXY> {
        self.front()
    }

    /// Returns the last 2D coordinate, or `None` if empty.
    #[inline]
    pub fn back_xy(&self) -> Option<CoordinateXY> {
        self.back()
    }

    /// Returns the first 3D coordinate, or `None` if empty.
    #[inline]
    pub fn front_xyz(&self) -> Option<Coordinate> {
        self.front()
    }

    /// Returns the last 3D coordinate, or `None` if empty.
    #[inline]
    pub fn back_xyz(&self) -> Option<Coordinate> {
        self.back()
    }

    /// Appends all coordinates into `out` as [`Coordinate`] (`CoordinateSequence::toVector`).
    pub fn extend_vec_xyz(&self, out: &mut Vec<Coordinate>) {
        out.reserve(self.len());
        for c in self.iter_xyz() {
            out.push(c);
        }
    }

    /// Appends all coordinates into `out` as [`CoordinateXY`] (`CoordinateSequence::toVector`).
    pub fn extend_vec_xy(&self, out: &mut Vec<CoordinateXY>) {
        out.reserve(self.len());
        for c in self.iter_xy() {
            out.push(c);
        }
    }

    /// Collects all coordinates into a `Vec<T>`.
    pub fn to_vec<T: Coord>(&self) -> Vec<T> {
        self.iter::<T>().collect()
    }

    /// Collects all coordinates into a `Vec<Coordinate>`.
    pub fn to_vec_xyz(&self) -> Vec<Coordinate> {
        self.iter_xyz().collect()
    }

    /// Collects all coordinates into a `Vec<CoordinateXY>`.
    pub fn to_vec_xy(&self) -> Vec<CoordinateXY> {
        self.iter_xy().collect()
    }

    /// Returns the raw flat backing ordinate slice (`CoordinateSequence::data`).
    #[inline]
    pub fn as_slice(&self) -> &[f64] {
        &self.data
    }

    /// Returns a mutable reference to the raw flat backing ordinate slice.
    #[inline]
    pub fn as_mut_slice(&mut self) -> &mut [f64] {
        &mut self.data
    }

    /// Returns the raw ordinate slice for coordinate `i` (length `self.stride()`).
    #[inline]
    pub fn coord_slice(&self, i: usize) -> &[f64] {
        let s = self.stride as usize;
        &self.data[i * s..(i + 1) * s]
    }

    /// Returns a mutable raw ordinate slice for coordinate `i` (length `self.stride()`).
    #[inline]
    pub fn coord_slice_mut(&mut self, i: usize) -> &mut [f64] {
        let s = self.stride as usize;
        &mut self.data[i * s..(i + 1) * s]
    }

    // ------------------------------------------------------------------------
    // Mutators
    // ------------------------------------------------------------------------

    /// Sets the X ordinate of coordinate `i`.
    #[inline]
    pub fn set_x(&mut self, i: usize, x: f64) {
        self.data[i * (self.stride as usize)] = x;
    }

    /// Sets the Y ordinate of coordinate `i`.
    #[inline]
    pub fn set_y(&mut self, i: usize, y: f64) {
        self.data[i * (self.stride as usize) + 1] = y;
    }

    /// Sets the Z ordinate of coordinate `i`. No-op if `!self.has_z()` (`CoordinateSequence::setZ`).
    #[inline]
    pub fn set_z(&mut self, i: usize, z: f64) {
        if self.has_z() {
            let s = self.stride as usize;
            self.data[i * s + 2] = z;
        }
    }

    /// Sets the M ordinate of coordinate `i`. No-op if `!self.has_m()` (`CoordinateSequence::setM`).
    #[inline]
    pub fn set_m(&mut self, i: usize, m: f64) {
        if self.has_m {
            let base = i * (self.stride as usize);
            match self.coordinate_type() {
                CoordinateType::XYZM => self.data[base + 3] = m,
                CoordinateType::XYM => self.data[base + 2] = m,
                CoordinateType::XY | CoordinateType::XYZ => {}
            }
        }
    }

    /// Sets ordinate `ordinate` of coordinate `i`, returning [`GeosError::IllegalArgument`]
    /// if the ordinate is not stored by this sequence or `i` is out of bounds.
    ///
    /// Mirrors `CoordinateSequence::setOrdinate`.
    pub fn set_ordinate(&mut self, i: usize, ordinate: Ordinate, value: f64) -> GeosResult<()> {
        if i >= self.len() {
            return Err(GeosError::illegal_argument(format!(
                "Coordinate index {i} out of bounds for length {}",
                self.len()
            )));
        }
        let base = i * (self.stride as usize);
        match ordinate {
            Ordinate::X => self.data[base] = value,
            Ordinate::Y => self.data[base + 1] = value,
            Ordinate::Z => {
                if !self.has_z() {
                    return Err(GeosError::illegal_argument(
                        "Coordinate type is not XYZ or XYZM",
                    ));
                }
                self.data[base + 2] = value;
            }
            Ordinate::M => {
                if !self.has_m {
                    return Err(GeosError::illegal_argument(
                        "Coordinate type is not XYM or XYZM.",
                    ));
                }
                match self.coordinate_type() {
                    CoordinateType::XYZM => self.data[base + 3] = value,
                    CoordinateType::XYM => self.data[base + 2] = value,
                    CoordinateType::XY | CoordinateType::XYZ => unreachable!(),
                }
            }
        }
        Ok(())
    }

    /// Sets ordinate `ordinate_index` (`0=X, 1=Y, 2=Z, 3=M`) of coordinate `i`.
    pub fn set_ordinate_index(
        &mut self,
        i: usize,
        ordinate_index: usize,
        value: f64,
    ) -> GeosResult<()> {
        let ord = Ordinate::from_index(ordinate_index).ok_or_else(|| {
            GeosError::illegal_argument(format!("Unknown ordinate index {ordinate_index}"))
        })?;
        self.set_ordinate(i, ord, value)
    }

    /// Writes coordinate `c` to position `pos`, storing all ordinates supported by
    /// this sequence's backing type (and writing `NaN` for stored Z/M absent in `c`).
    #[inline]
    pub fn set_at<T: Coord>(&mut self, pos: usize, c: T) {
        let base = pos * (self.stride as usize);
        self.data[base] = c.x();
        self.data[base + 1] = c.y();
        match self.coordinate_type() {
            CoordinateType::XY => {}
            CoordinateType::XYZ => {
                self.data[base + 2] = c.z();
            }
            CoordinateType::XYM => {
                self.data[base + 2] = c.m();
            }
            CoordinateType::XYZM => {
                self.data[base + 2] = c.z();
                self.data[base + 3] = c.m();
            }
        }
    }

    /// Replaces this sequence with a copy of `pts` (undeclared dim, stride 3),
    /// matching `CoordinateSequence::setPoints(const vector<Coordinate>&)`.
    pub fn set_points_xyz(&mut self, pts: &[Coordinate]) {
        self.stride = 3;
        self.has_dim = false;
        self.has_z = false;
        self.has_m = false;
        self.data.clear();
        self.data.reserve(pts.len() * 3);
        for c in pts {
            self.data.push(c.x);
            self.data.push(c.y);
            self.data.push(c.z);
        }
    }

    /// Replaces this sequence with a packed XY copy of `pts`.
    pub fn set_points_xy(&mut self, pts: &[CoordinateXY]) {
        self.stride = 2;
        self.has_dim = true;
        self.has_z = false;
        self.has_m = false;
        self.data.clear();
        self.data.reserve(pts.len() * 2);
        for c in pts {
            self.data.push(c.x);
            self.data.push(c.y);
        }
    }

    // ------------------------------------------------------------------------
    // Adding / Inserting / Removing
    // ------------------------------------------------------------------------

    /// Appends coordinate `c` to the end of this sequence (`CoordinateSequence::add(c)`).
    #[inline]
    pub fn push<T: Coord>(&mut self, c: T) {
        self.data.push(c.x());
        self.data.push(c.y());
        match self.coordinate_type() {
            CoordinateType::XY => {}
            CoordinateType::XYZ => self.data.push(c.z()),
            CoordinateType::XYM => self.data.push(c.m()),
            CoordinateType::XYZM => {
                self.data.push(c.z());
                self.data.push(c.m());
            }
        }
    }

    /// Appends a 2D coordinate `(x, y)` (`CoordinateSequence::add(double, double)`).
    #[inline]
    pub fn push_xy(&mut self, x: f64, y: f64) {
        self.push(CoordinateXY::new(x, y));
    }

    /// Appends coordinate `c`, skipping it if `!allow_repeated` and it is 2D-equal
    /// to the current last coordinate (`CoordinateSequence::add(c, allowRepeated)`).
    #[inline]
    pub fn push_unique<T: Coord>(&mut self, c: T, allow_repeated: bool) {
        if !allow_repeated {
            if let Some(last) = self.back_xy() {
                if last.equals_2d(&c) {
                    return;
                }
            }
        }
        self.push(c);
    }

    /// Inserts coordinate `c` at position `pos` (`CoordinateSequence::add(c, pos)`).
    pub fn insert<T: Coord>(&mut self, pos: usize, c: T) {
        let s = self.stride as usize;
        let idx = pos * s;
        let mut buf = [DOUBLE_NOT_A_NUMBER; 4];
        buf[0] = c.x();
        buf[1] = c.y();
        match self.coordinate_type() {
            CoordinateType::XY => {}
            CoordinateType::XYZ => buf[2] = c.z(),
            CoordinateType::XYM => buf[2] = c.m(),
            CoordinateType::XYZM => {
                buf[2] = c.z();
                buf[3] = c.m();
            }
        }
        self.data.splice(idx..idx, buf[..s].iter().copied());
    }

    /// Inserts coordinate `c` at position `pos`, skipping insertion if `!allow_repeated`
    /// and either the previous (`pos - 1`) or current (`pos`) coordinate is 2D-equal to `c`.
    ///
    /// Mirrors `CoordinateSequence::add(std::size_t i, const T& coord, bool allowRepeated)`.
    pub fn insert_unique<T: Coord>(&mut self, pos: usize, c: T, allow_repeated: bool) {
        if !allow_repeated {
            let sz = self.len();
            if sz > 0 {
                if pos > 0 && self.get_xy(pos - 1).equals_2d(&c) {
                    return;
                }
                if pos < sz && self.get_xy(pos).equals_2d(&c) {
                    return;
                }
            }
        }
        self.insert(pos, c);
    }

    /// Inserts all coordinates from `coords` starting at index `pos`.
    pub fn insert_slice<T: Coord>(&mut self, pos: usize, coords: &[T]) {
        if coords.is_empty() {
            return;
        }
        let s = self.stride as usize;
        let idx = pos * s;
        let mut buf = Vec::with_capacity(coords.len() * s);
        let ctype = self.coordinate_type();
        for c in coords {
            buf.push(c.x());
            buf.push(c.y());
            match ctype {
                CoordinateType::XY => {}
                CoordinateType::XYZ => buf.push(c.z()),
                CoordinateType::XYM => buf.push(c.m()),
                CoordinateType::XYZM => {
                    buf.push(c.z());
                    buf.push(c.m());
                }
            }
        }
        self.data.splice(idx..idx, buf);
    }

    /// Appends all coordinates from `cs` (`CoordinateSequence::add(const CoordinateSequence&)`).
    pub fn append(&mut self, cs: &CoordinateSequence) {
        if !cs.is_empty() {
            self.append_range(cs, 0, cs.len() - 1);
        }
    }

    /// Appends the inclusive range `from..=to` from `cs`.
    pub fn append_range(&mut self, cs: &CoordinateSequence, from: usize, to: usize) {
        if cs.is_empty() || from > to {
            return;
        }
        assert!(to < cs.len(), "append_range end {to} >= len {}", cs.len());
        if cs.stride == self.stride && cs.has_m == self.has_m {
            let s = self.stride as usize;
            self.data
                .extend_from_slice(&cs.data[from * s..(to + 1) * s]);
        } else {
            let count = to - from + 1;
            self.reserve(count);
            for i in from..=to {
                self.push_from_seq(cs, i);
            }
        }
    }

    #[inline]
    fn push_from_seq(&mut self, cs: &CoordinateSequence, i: usize) {
        match cs.coordinate_type() {
            CoordinateType::XY => self.push(cs.get_xy(i)),
            CoordinateType::XYZ => self.push(cs.get_xyz(i)),
            CoordinateType::XYM => self.push(cs.get_xym(i)),
            CoordinateType::XYZM => self.push(cs.get_xyzm(i)),
        }
    }

    /// Appends the inclusive range `from..=to` from `cs`, collapsing consecutive 2D-equal
    /// points when `allow_repeated` is `false`.
    pub fn append_range_unique(
        &mut self,
        cs: &CoordinateSequence,
        from: usize,
        to: usize,
        allow_repeated: bool,
    ) {
        if cs.is_empty() || from > to {
            return;
        }
        assert!(
            to < cs.len(),
            "append_range_unique end {to} >= len {}",
            cs.len()
        );
        if allow_repeated {
            self.append_range(cs, from, to);
            return;
        }

        let mut first = from;
        if let Some(last_self) = self.back_xy() {
            while first <= to && cs.get_xy(first).equals_2d(&last_self) {
                first += 1;
            }
        }
        if first > to {
            return;
        }

        let mut block_start = first;
        let mut prev = cs.get_xy(first);
        let mut i = first + 1;
        while i <= to {
            let curr = cs.get_xy(i);
            if curr.equals_2d(&prev) {
                self.append_range(cs, block_start, i - 1);
                i += 1;
                while i <= to && cs.get_xy(i).equals_2d(&prev) {
                    i += 1;
                }
                if i > to {
                    return;
                }
                block_start = i;
                prev = cs.get_xy(i);
                i += 1;
            } else {
                prev = curr;
                i += 1;
            }
        }
        self.append_range(cs, block_start, to);
    }

    /// Appends all coordinates from `cs`, optionally collapsing consecutive duplicates.
    pub fn append_unique(&mut self, cs: &CoordinateSequence, allow_repeated: bool) {
        if !cs.is_empty() {
            self.append_range_unique(cs, 0, cs.len() - 1, allow_repeated);
        }
    }

    /// Appends all coordinates from `cs` in either forward or reverse order,
    /// optionally collapsing consecutive duplicates (`CoordinateSequence::add(cl, allowRepeated, forwardDirection)`).
    pub fn append_directed(
        &mut self,
        cs: &CoordinateSequence,
        allow_repeated: bool,
        forward_direction: bool,
    ) {
        if cs.is_empty() {
            return;
        }
        if forward_direction {
            self.append_unique(cs, allow_repeated);
        } else {
            self.reserve(cs.len());
            for i in (0..cs.len()).rev() {
                if !allow_repeated {
                    if let Some(last) = self.back_xy() {
                        if last.equals_2d(&cs.get_xy(i)) {
                            continue;
                        }
                    }
                }
                self.push_from_seq(cs, i);
            }
        }
    }

    /// Extends this sequence from an iterator of coordinates, optionally collapsing duplicates.
    pub fn extend_coords<T: Coord, I: IntoIterator<Item = T>>(
        &mut self,
        iter: I,
        allow_repeated: bool,
    ) {
        let iter = iter.into_iter();
        let (lower, _) = iter.size_hint();
        self.reserve(lower);
        for c in iter {
            self.push_unique(c, allow_repeated);
        }
    }

    /// Removes all coordinates from this sequence.
    #[inline]
    pub fn clear(&mut self) {
        self.data.clear();
    }

    /// Reserves capacity for at least `additional_coords` more coordinates.
    #[inline]
    pub fn reserve(&mut self, additional_coords: usize) {
        self.data
            .reserve(additional_coords.saturating_mul(self.stride as usize));
    }

    /// Resizes this sequence to contain `new_len` coordinates.
    ///
    /// Newly added coordinates are initialized to default values `(0.0, 0.0, [NaN], [NaN])`.
    pub fn resize(&mut self, new_len: usize) {
        let old_len = self.len();
        let s = self.stride as usize;
        if new_len <= old_len {
            self.data.truncate(new_len * s);
            return;
        }
        let add = new_len - old_len;
        self.data.reserve(add * s);
        let ctype = self.coordinate_type();
        for _ in 0..add {
            self.data.push(DEFAULT_X);
            self.data.push(DEFAULT_Y);
            match ctype {
                CoordinateType::XY => {}
                CoordinateType::XYZ => self.data.push(DEFAULT_Z),
                CoordinateType::XYM => self.data.push(DEFAULT_M),
                CoordinateType::XYZM => {
                    self.data.push(DEFAULT_Z);
                    self.data.push(DEFAULT_M);
                }
            }
        }
    }

    /// Removes the last coordinate if the sequence is non-empty (`CoordinateSequence::pop_back`).
    #[inline]
    pub fn pop_back(&mut self) {
        let s = self.stride as usize;
        if self.data.len() >= s {
            self.data.truncate(self.data.len() - s);
        }
    }

    /// Removes and returns the last coordinate as `T`, or `None` if empty.
    #[inline]
    pub fn pop<T: Coord>(&mut self) -> Option<T> {
        let c = self.back::<T>()?;
        self.pop_back();
        Some(c)
    }

    // ------------------------------------------------------------------------
    // Utilities
    // ------------------------------------------------------------------------

    /// Returns the lexicographically smallest 2D coordinate, or `None` if empty.
    pub fn min_coordinate(&self) -> Option<CoordinateXY> {
        self.min_coordinate_index().map(|idx| self.get_xy(idx))
    }

    /// Returns the index of the lexicographically smallest 2D coordinate, or `None` if empty.
    pub fn min_coordinate_index(&self) -> Option<usize> {
        let n = self.len();
        if n == 0 {
            return None;
        }
        let mut min_idx = 0usize;
        let mut min_c = self.get_xy(0);
        for i in 1..n {
            let c = self.get_xy(i);
            if min_c.compare_to(&c) > 0 {
                min_c = c;
                min_idx = i;
            }
        }
        Some(min_idx)
    }

    /// Returns the index of the minimum coordinate, or `NO_COORD_INDEX` (`usize::MAX`) if empty.
    #[inline]
    pub(crate) fn min_coordinate_index_or_sentinel(&self) -> usize {
        self.min_coordinate_index().unwrap_or(NO_COORD_INDEX)
    }

    /// Returns a clone of `self` if `self.len() >= n`, otherwise an empty sequence
    /// with the same dimensionality (`CoordinateSequence::atLeastNCoordinatesOrNothing`).
    pub fn at_least_n_or_empty(&self, n: usize) -> CoordinateSequence {
        if self.len() >= n {
            self.clone()
        } else {
            Self::with_zm(0, self.has_z(), self.has_m())
        }
    }

    /// Returns the first index whose coordinate is 2D-equal to `coord`, or `None` if not found.
    pub fn index_of(&self, coord: &impl Coord) -> Option<usize> {
        (0..self.len()).find(|&i| coord.equals_2d(&self.get_xy(i)))
    }

    /// Returns the first index whose coordinate is 2D-equal to `coord`, or `NO_COORD_INDEX`.
    #[inline]
    pub(crate) fn index_of_or_sentinel(&self, coord: &impl Coord) -> usize {
        self.index_of(coord).unwrap_or(NO_COORD_INDEX)
    }

    /// Returns `true` if `self` and `other` have the same length and are pointwise 2D-equal
    /// (`CoordinateSequence::equals`).
    pub fn equals_2d(&self, other: &CoordinateSequence) -> bool {
        let n = self.len();
        if n != other.len() {
            return false;
        }
        for i in 0..n {
            if self.get_xy(i) != other.get_xy(i) {
                return false;
            }
        }
        true
    }

    /// Returns `true` if `self` and `other` have identical length, `has_z`, `has_m`, and
    /// pointwise equal ordinates across all active dimensions with `NaN == NaN`
    /// (`CoordinateSequence::equalsIdentical`).
    pub fn equals_identical(&self, other: &CoordinateSequence) -> bool {
        if std::ptr::eq(self, other) {
            return true;
        }
        let n = self.len();
        if n != other.len() {
            return false;
        }
        let hz = self.has_z();
        let hm = self.has_m();
        if hz != other.has_z() || hm != other.has_m() {
            return false;
        }

        if self.stride == other.stride && self.coordinate_type() == other.coordinate_type() {
            for (&a, &b) in self.data.iter().zip(other.data.iter()) {
                if a != b && !(a.is_nan() && b.is_nan()) {
                    return false;
                }
            }
            return true;
        }

        for i in 0..n {
            let ax = self.get_x(i);
            let bx = other.get_x(i);
            if ax != bx && !(ax.is_nan() && bx.is_nan()) {
                return false;
            }
            let ay = self.get_y(i);
            let by = other.get_y(i);
            if ay != by && !(ay.is_nan() && by.is_nan()) {
                return false;
            }
            if hz {
                let az = self.get_z(i);
                let bz = other.get_z(i);
                if az != bz && !(az.is_nan() && bz.is_nan()) {
                    return false;
                }
            }
            if hm {
                let am = self.get_m(i);
                let bm = other.get_m(i);
                if am != bm && !(am.is_nan() && bm.is_nan()) {
                    return false;
                }
            }
        }
        true
    }

    /// Rotates the sequence in place so that `first_coord` becomes index 0, if found
    /// (`CoordinateSequence::scroll(const CoordinateXY*)`).
    pub fn scroll_to_coord(&mut self, first_coord: &impl Coord) {
        if let Some(ind) = self.index_of(first_coord) {
            if ind > 0 {
                self.scroll(ind);
            }
        }
    }

    /// Rotates the sequence left by `first_index` coordinates (`CoordinateSequence::scroll(size_t)`).
    pub fn scroll(&mut self, first_index: usize) {
        let n = self.len();
        if first_index == 0 || first_index >= n {
            return;
        }
        self.data.rotate_left(first_index * (self.stride as usize));
    }

    /// Determines which orientation of this sequence is (overall) increasing
    /// (`CoordinateSequence::increasingDirection`).
    ///
    /// Compares symmetric pairs `(pts[i], pts[n - 1 - i])` via `compare_to` and returns
    /// the first non-zero comparison (`-1` if start < end, `1` if start > end), or `1`
    /// if the sequence is a palindrome (matching GEOS C++ and JTS identically).
    pub fn increasing_direction(&self) -> i32 {
        let n = self.len();
        for i in 0..(n / 2) {
            let j = n - 1 - i;
            let comp = self.get_xy(i).compare_to(&self.get_xy(j));
            if comp != 0 {
                return comp;
            }
        }
        1
    }

    /// Returns `true` if this closed ring sequence is oriented counter-clockwise (CCW).
    #[inline]
    #[must_use]
    pub fn is_ccw(&self) -> bool {
        crate::core::Orientation::is_ccw(self)
    }

    /// Reverses coordinate order in place (`CoordinateSequence::reverse`).
    pub fn reverse(&mut self) {
        let n = self.len();
        let s = self.stride as usize;
        for i in 0..(n / 2) {
            let a = i * s;
            let b = (n - 1 - i) * s;
            for k in 0..s {
                self.data.swap(a + k, b + k);
            }
        }
    }

    /// Sorts coordinates in place by 2D lexicographic order while preserving Z/M ordinates
    /// (`CoordinateSequence::sort`).
    pub fn sort(&mut self) {
        if self.len() <= 1 {
            return;
        }
        match self.coordinate_type() {
            CoordinateType::XY => {
                let mut v = self.to_vec_xy();
                v.sort_by(CoordinateLessThan::total_cmp);
                self.data.clear();
                for c in v {
                    self.data.push(c.x);
                    self.data.push(c.y);
                }
            }
            CoordinateType::XYZ => {
                let mut v = self.to_vec_xyz();
                v.sort_by(CoordinateLessThan::total_cmp);
                self.data.clear();
                for c in v {
                    self.data.push(c.x);
                    self.data.push(c.y);
                    self.data.push(c.z);
                }
            }
            CoordinateType::XYM => {
                let mut v = self.to_vec::<CoordinateXYM>();
                v.sort_by(CoordinateLessThan::total_cmp);
                self.data.clear();
                for c in v {
                    self.data.push(c.x);
                    self.data.push(c.y);
                    self.data.push(c.m);
                }
            }
            CoordinateType::XYZM => {
                let mut v = self.to_vec::<CoordinateXYZM>();
                v.sort_by(CoordinateLessThan::total_cmp);
                self.data.clear();
                for c in v {
                    self.data.push(c.x);
                    self.data.push(c.y);
                    self.data.push(c.z);
                    self.data.push(c.m);
                }
            }
        }
    }

    /// Swaps the coordinates at indices `i` and `j` (`CoordinateSequence::swap`).
    pub fn swap(&mut self, i: usize, j: usize) {
        if i == j {
            return;
        }
        let s = self.stride as usize;
        let a = i * s;
        let b = j * s;
        for k in 0..s {
            self.data.swap(a + k, b + k);
        }
    }

    /// Closes this sequence as a ring by appending a copy of the first coordinate
    /// if non-empty and (`allow_repeated` or first != last in 2D)
    /// (`CoordinateSequence::closeRing`).
    pub fn close_ring(&mut self, allow_repeated: bool) {
        if !self.is_empty() && (allow_repeated || self.front_xy() != self.back_xy()) {
            let s = self.stride as usize;
            self.data.reserve(s);
            for k in 0..s {
                let v = self.data[k];
                self.data.push(v);
            }
        }
    }

    // ------------------------------------------------------------------------
    // Iteration & Filters
    // ------------------------------------------------------------------------

    /// Returns a double-ended exact-size iterator yielding coordinates as type `T`.
    #[inline]
    pub fn iter<T: Coord>(&self) -> CoordinateSequenceIter<'_, T> {
        CoordinateSequenceIter {
            seq: self,
            front: 0,
            back: self.len(),
            _marker: PhantomData,
        }
    }

    /// Returns an iterator over 2D [`CoordinateXY`] values.
    #[inline]
    pub fn iter_xy(&self) -> CoordinateSequenceIter<'_, CoordinateXY> {
        self.iter()
    }

    /// Returns an iterator over 3D [`Coordinate`] values.
    #[inline]
    pub fn iter_xyz(&self) -> CoordinateSequenceIter<'_, Coordinate> {
        self.iter()
    }

    /// Returns an iterator over 3D [`CoordinateXYM`] values.
    #[inline]
    pub fn iter_xym(&self) -> CoordinateSequenceIter<'_, CoordinateXYM> {
        self.iter()
    }

    /// Returns an iterator over 4D [`CoordinateXYZM`] values.
    #[inline]
    pub fn iter_xyzm(&self) -> CoordinateSequenceIter<'_, CoordinateXYZM> {
        self.iter()
    }

    /// Returns an iterator over consecutive coordinate pairs `(p[i], p[i + 1])`.
    #[inline]
    pub fn segments<T: Coord>(&self) -> CoordinateSequenceSegments<'_, T> {
        CoordinateSequenceSegments {
            seq: self,
            front: 0,
            back: self.len().saturating_sub(1),
            _marker: PhantomData,
        }
    }

    /// Calls `fun` on each coordinate as type `T`.
    #[inline]
    pub fn for_each<T: Coord, F: FnMut(T)>(&self, mut fun: F) {
        for i in 0..self.len() {
            fun(self.get::<T>(i));
        }
    }

    /// Calls `fun` on each coordinate in the inclusive range `from..=to`.
    #[inline]
    pub fn for_each_range<T: Coord, F: FnMut(T)>(&self, from: usize, to: usize, mut fun: F) {
        if self.is_empty() || from > to {
            return;
        }
        for i in from..=to {
            fun(self.get::<T>(i));
        }
    }

    /// Calls `fun(p0, p1)` on each consecutive segment pair in this sequence.
    #[inline]
    pub fn for_each_segment<T: Coord, F: FnMut(T, T)>(&self, mut fun: F) {
        let n = self.len();
        if n < 2 {
            return;
        }
        let mut prev = self.get::<T>(0);
        for i in 1..n {
            let curr = self.get::<T>(i);
            fun(prev, curr);
            prev = curr;
        }
    }

    /// Applies a read-only `CoordinateFilter`, dispatching on `self.coordinate_type()`
    /// and respecting `filter.is_done()`.
    pub(crate) fn apply_ro(&self, filter: &mut (impl CoordinateFilter + ?Sized)) {
        match self.coordinate_type() {
            CoordinateType::XY => {
                for c in self.iter_xy() {
                    if filter.is_done() {
                        break;
                    }
                    filter.filter_xy(&c);
                }
            }
            CoordinateType::XYZ => {
                for c in self.iter_xyz() {
                    if filter.is_done() {
                        break;
                    }
                    filter.filter_xyz(&c);
                }
            }
            CoordinateType::XYM => {
                for c in self.iter_xym() {
                    if filter.is_done() {
                        break;
                    }
                    filter.filter_xym(&c);
                }
            }
            CoordinateType::XYZM => {
                for c in self.iter_xyzm() {
                    if filter.is_done() {
                        break;
                    }
                    filter.filter_xyzm(&c);
                }
            }
        }
    }

    /// Applies a read-write `CoordinateMutator`, dispatching on `self.coordinate_type()`
    /// and respecting `filter.is_done()`.
    ///
    /// For Z-bearing sequences (`XYZ`, `XYZM`), resets `has_dim` so `has_z()` re-checks
    /// whether Z values remain present (matching GEOS trac #435).
    pub(crate) fn apply_rw(&mut self, filter: &mut (impl CoordinateMutator + ?Sized)) {
        let n = self.len();
        match self.coordinate_type() {
            CoordinateType::XY => {
                for i in 0..n {
                    if filter.is_done() {
                        break;
                    }
                    let mut c = self.get_xy(i);
                    filter.filter_xy_mut(&mut c);
                    self.set_at(i, c);
                }
            }
            CoordinateType::XYZ => {
                for i in 0..n {
                    if filter.is_done() {
                        break;
                    }
                    let mut c = self.get_xyz(i);
                    filter.filter_xyz_mut(&mut c);
                    self.set_at(i, c);
                }
                self.has_dim = false;
                self.has_z = false;
            }
            CoordinateType::XYM => {
                for i in 0..n {
                    if filter.is_done() {
                        break;
                    }
                    let mut c = self.get_xym(i);
                    filter.filter_xym_mut(&mut c);
                    self.set_at(i, c);
                }
            }
            CoordinateType::XYZM => {
                for i in 0..n {
                    if filter.is_done() {
                        break;
                    }
                    let mut c = self.get_xyzm(i);
                    filter.filter_xyzm_mut(&mut c);
                    self.set_at(i, c);
                }
                self.has_dim = false;
                self.has_z = false;
            }
        }
    }

    /// Applies a read-only `CoordinateSequenceFilter` to every index of `self`.
    pub(crate) fn apply_seq_ro(&self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        for i in 0..self.len() {
            if filter.is_done() {
                break;
            }
            filter.filter_ro(self, i);
        }
    }

    /// Applies a read-write `CoordinateSequenceFilter` to every index of `self`.
    pub(crate) fn apply_seq_rw(&mut self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        for i in 0..self.len() {
            if filter.is_done() {
                break;
            }
            filter.filter_rw(self, i);
        }
    }
}

impl Default for CoordinateSequence {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl PartialEq for CoordinateSequence {
    /// 2D pointwise equality matching GEOS C++ `operator==`.
    #[inline]
    fn eq(&self, other: &Self) -> bool {
        self.equals_2d(other)
    }
}

impl fmt::Display for CoordinateSequence {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("(")?;
        match self.coordinate_type() {
            CoordinateType::XY => {
                for (idx, c) in self.iter_xy().enumerate() {
                    if idx > 0 {
                        f.write_str(", ")?;
                    }
                    write!(f, "{c}")?;
                }
            }
            CoordinateType::XYZ => {
                for (idx, c) in self.iter_xyz().enumerate() {
                    if idx > 0 {
                        f.write_str(", ")?;
                    }
                    write!(f, "{c}")?;
                }
            }
            CoordinateType::XYM => {
                for (idx, c) in self.iter_xym().enumerate() {
                    if idx > 0 {
                        f.write_str(", ")?;
                    }
                    write!(f, "{c}")?;
                }
            }
            CoordinateType::XYZM => {
                for (idx, c) in self.iter_xyzm().enumerate() {
                    if idx > 0 {
                        f.write_str(", ")?;
                    }
                    write!(f, "{c}")?;
                }
            }
        }
        f.write_str(")")
    }
}

impl FromIterator<CoordinateXY> for CoordinateSequence {
    fn from_iter<I: IntoIterator<Item = CoordinateXY>>(iter: I) -> Self {
        let iter = iter.into_iter();
        let mut seq = Self::with_zm_capacity(iter.size_hint().0, false, false);
        for c in iter {
            seq.push(c);
        }
        seq
    }
}

impl FromIterator<Coordinate> for CoordinateSequence {
    fn from_iter<I: IntoIterator<Item = Coordinate>>(iter: I) -> Self {
        let iter = iter.into_iter();
        let mut seq = Self::new();
        seq.reserve(iter.size_hint().0);
        for c in iter {
            seq.push(c);
        }
        seq
    }
}

impl FromIterator<CoordinateXYM> for CoordinateSequence {
    fn from_iter<I: IntoIterator<Item = CoordinateXYM>>(iter: I) -> Self {
        let iter = iter.into_iter();
        let mut seq = Self::with_zm_capacity(iter.size_hint().0, false, true);
        for c in iter {
            seq.push(c);
        }
        seq
    }
}

impl FromIterator<CoordinateXYZM> for CoordinateSequence {
    fn from_iter<I: IntoIterator<Item = CoordinateXYZM>>(iter: I) -> Self {
        let iter = iter.into_iter();
        let mut seq = Self::with_zm_capacity(iter.size_hint().0, true, true);
        for c in iter {
            seq.push(c);
        }
        seq
    }
}

// ============================================================================
// CoordinateSequenceIter & CoordinateSequenceSegments
// ============================================================================

/// Double-ended, exact-size iterator over a [`CoordinateSequence`] yielding values of type `T`.
///
/// Mirrors `geos::geom::CoordinateSequenceIterator`.
#[derive(Debug)]
pub struct CoordinateSequenceIter<'a, T: Coord> {
    seq: &'a CoordinateSequence,
    front: usize,
    back: usize,
    _marker: PhantomData<T>,
}

impl<T: Coord> Clone for CoordinateSequenceIter<'_, T> {
    #[inline]
    fn clone(&self) -> Self {
        Self {
            seq: self.seq,
            front: self.front,
            back: self.back,
            _marker: PhantomData,
        }
    }
}

impl<T: Coord> Iterator for CoordinateSequenceIter<'_, T> {
    type Item = T;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if self.front < self.back {
            let item = self.seq.get::<T>(self.front);
            self.front += 1;
            Some(item)
        } else {
            None
        }
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        let remaining = self.back - self.front;
        (remaining, Some(remaining))
    }

    #[inline]
    fn nth(&mut self, n: usize) -> Option<Self::Item> {
        if n >= self.back - self.front {
            self.front = self.back;
            None
        } else {
            self.front += n;
            self.next()
        }
    }
}

impl<T: Coord> DoubleEndedIterator for CoordinateSequenceIter<'_, T> {
    #[inline]
    fn next_back(&mut self) -> Option<Self::Item> {
        if self.front < self.back {
            self.back -= 1;
            Some(self.seq.get::<T>(self.back))
        } else {
            None
        }
    }
}

impl<T: Coord> ExactSizeIterator for CoordinateSequenceIter<'_, T> {
    #[inline]
    fn len(&self) -> usize {
        self.back - self.front
    }
}

impl<T: Coord> FusedIterator for CoordinateSequenceIter<'_, T> {}

/// Double-ended, exact-size iterator over consecutive segment pairs `(p[i], p[i+1])`.
#[derive(Debug)]
pub struct CoordinateSequenceSegments<'a, T: Coord> {
    seq: &'a CoordinateSequence,
    front: usize,
    back: usize,
    _marker: PhantomData<T>,
}

impl<T: Coord> Clone for CoordinateSequenceSegments<'_, T> {
    #[inline]
    fn clone(&self) -> Self {
        Self {
            seq: self.seq,
            front: self.front,
            back: self.back,
            _marker: PhantomData,
        }
    }
}

impl<T: Coord> Iterator for CoordinateSequenceSegments<'_, T> {
    type Item = (T, T);

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if self.front < self.back {
            let p0 = self.seq.get::<T>(self.front);
            let p1 = self.seq.get::<T>(self.front + 1);
            self.front += 1;
            Some((p0, p1))
        } else {
            None
        }
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        let remaining = self.back - self.front;
        (remaining, Some(remaining))
    }
}

impl<T: Coord> DoubleEndedIterator for CoordinateSequenceSegments<'_, T> {
    #[inline]
    fn next_back(&mut self) -> Option<Self::Item> {
        if self.front < self.back {
            self.back -= 1;
            let p0 = self.seq.get::<T>(self.back);
            let p1 = self.seq.get::<T>(self.back + 1);
            Some((p0, p1))
        } else {
            None
        }
    }
}

impl<T: Coord> ExactSizeIterator for CoordinateSequenceSegments<'_, T> {
    #[inline]
    fn len(&self) -> usize {
        self.back - self.front
    }
}

impl<T: Coord> FusedIterator for CoordinateSequenceSegments<'_, T> {}

// ============================================================================
// CoordinateSequences (binary dispatch & helpers)
// ============================================================================

/// Visitor trait invoked by [`CoordinateSequences::binary_dispatch`] with the concrete
/// backing [`Coord`] types of two [`CoordinateSequence`]s.
pub trait BinarySequenceOp {
    /// Return type of the dispatched operation.
    type Output;

    /// Executes the operation specialized for backing types `C1` and `C2`.
    fn call<C1: Coord, C2: Coord>(
        &mut self,
        seq1: &CoordinateSequence,
        seq2: &CoordinateSequence,
    ) -> Self::Output;
}

/// Utility operations on [`CoordinateSequence`] mirroring `geos::geom::CoordinateSequences`.
pub struct CoordinateSequences;

impl CoordinateSequences {
    /// Dispatches `op` across all 16 pairs of backing [`CoordinateType`]s for `seq1` and `seq2`.
    ///
    /// Mirrors `geos::geom::CoordinateSequences::binaryDispatch`.
    pub fn binary_dispatch<Op: BinarySequenceOp>(
        seq1: &CoordinateSequence,
        seq2: &CoordinateSequence,
        op: &mut Op,
    ) -> Op::Output {
        use CoordinateType::{XY, XYM, XYZ, XYZM};
        match (seq1.coordinate_type(), seq2.coordinate_type()) {
            (XY, XY) => op.call::<CoordinateXY, CoordinateXY>(seq1, seq2),
            (XY, XYZ) => op.call::<CoordinateXY, Coordinate>(seq1, seq2),
            (XY, XYM) => op.call::<CoordinateXY, CoordinateXYM>(seq1, seq2),
            (XY, XYZM) => op.call::<CoordinateXY, CoordinateXYZM>(seq1, seq2),

            (XYZ, XY) => op.call::<Coordinate, CoordinateXY>(seq1, seq2),
            (XYZ, XYZ) => op.call::<Coordinate, Coordinate>(seq1, seq2),
            (XYZ, XYM) => op.call::<Coordinate, CoordinateXYM>(seq1, seq2),
            (XYZ, XYZM) => op.call::<Coordinate, CoordinateXYZM>(seq1, seq2),

            (XYM, XY) => op.call::<CoordinateXYM, CoordinateXY>(seq1, seq2),
            (XYM, XYZ) => op.call::<CoordinateXYM, Coordinate>(seq1, seq2),
            (XYM, XYM) => op.call::<CoordinateXYM, CoordinateXYM>(seq1, seq2),
            (XYM, XYZM) => op.call::<CoordinateXYM, CoordinateXYZM>(seq1, seq2),

            (XYZM, XY) => op.call::<CoordinateXYZM, CoordinateXY>(seq1, seq2),
            (XYZM, XYZ) => op.call::<CoordinateXYZM, Coordinate>(seq1, seq2),
            (XYZM, XYM) => op.call::<CoordinateXYZM, CoordinateXYM>(seq1, seq2),
            (XYZM, XYZM) => op.call::<CoordinateXYZM, CoordinateXYZM>(seq1, seq2),
        }
    }

    /// Returns the common [`CoordinateType`] covering the active dimensions of both sequences.
    #[inline]
    pub fn common_type(seq1: &CoordinateSequence, seq2: &CoordinateSequence) -> CoordinateType {
        CoordinateType::from_zm(seq1.has_z() || seq2.has_z(), seq1.has_m() || seq2.has_m())
    }

    /// Returns a reversed copy of `seq`.
    pub fn reversed(seq: &CoordinateSequence) -> CoordinateSequence {
        let mut out = seq.clone();
        out.reverse();
        out
    }

    /// Returns a copy of `seq` with consecutive 2D-duplicate coordinates removed.
    pub fn remove_repeated_points(seq: &CoordinateSequence) -> CoordinateSequence {
        if !seq.has_repeated_points() {
            return seq.clone();
        }
        let mut out = CoordinateSequence::with_zm_capacity(seq.len(), seq.has_z(), seq.has_m());
        out.append_unique(seq, false);
        out
    }
}

// ============================================================================
// CoordinateList
// ============================================================================

/// Mutable list of [`Coordinate`] values with optional duplicate suppression and ring closure.
///
/// Mirrors `geos::geom::CoordinateList`.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct CoordinateList {
    coords: Vec<Coordinate>,
}

impl CoordinateList {
    /// Creates an empty [`CoordinateList`].
    #[inline]
    pub fn new() -> Self {
        Self { coords: Vec::new() }
    }

    /// Creates a [`CoordinateList`] with pre-allocated capacity.
    #[inline]
    pub fn with_capacity(capacity: usize) -> Self {
        Self {
            coords: Vec::with_capacity(capacity),
        }
    }

    /// Creates a [`CoordinateList`] from a slice of [`Coordinate`], preserving repeated points.
    #[inline]
    pub fn from_coords(coords: &[Coordinate]) -> Self {
        Self {
            coords: coords.to_vec(),
        }
    }

    /// Creates a [`CoordinateList`] from a [`CoordinateSequence`], preserving repeated points.
    #[inline]
    pub fn from_sequence(seq: &CoordinateSequence) -> Self {
        Self {
            coords: seq.to_vec_xyz(),
        }
    }

    /// Returns the number of coordinates in the list.
    #[inline]
    pub fn len(&self) -> usize {
        self.coords.len()
    }

    /// Returns `true` if the list is empty.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.coords.is_empty()
    }

    /// Returns a slice of all coordinates in the list.
    #[inline]
    pub fn as_slice(&self) -> &[Coordinate] {
        &self.coords
    }

    /// Returns a mutable slice of all coordinates in the list.
    #[inline]
    pub fn as_mut_slice(&mut self) -> &mut [Coordinate] {
        &mut self.coords
    }

    /// Returns an iterator over references to coordinates.
    #[inline]
    pub fn iter(&self) -> std::slice::Iter<'_, Coordinate> {
        self.coords.iter()
    }

    /// Returns a mutable iterator over coordinates.
    #[inline]
    pub fn iter_mut(&mut self) -> std::slice::IterMut<'_, Coordinate> {
        self.coords.iter_mut()
    }

    /// Inserts `coord` at position `pos`.
    ///
    /// When `allow_repeated` is `false` and `pos > 0`, if `coord` is 2D-equal to the
    /// preceding coordinate `pos - 1`, insertion is skipped and `pos - 1` is returned
    /// (matching JTS and GEOS C++ `CoordinateList::insert`, which does not check the next point).
    #[inline]
    pub fn insert(&mut self, pos: usize, coord: Coordinate, allow_repeated: bool) -> usize {
        if !allow_repeated && pos > 0 && coord.equals_2d(&self.coords[pos - 1]) {
            return pos - 1;
        }
        self.coords.insert(pos, coord);
        pos
    }

    /// Unconditionally inserts `coord` at position `pos`.
    #[inline]
    pub fn insert_unchecked(&mut self, pos: usize, coord: Coordinate) -> usize {
        self.coords.insert(pos, coord);
        pos
    }

    /// Appends `coord` to the end of the list, optionally suppressing a consecutive duplicate.
    #[inline]
    pub fn add(&mut self, coord: Coordinate, allow_repeated: bool) -> usize {
        let end = self.coords.len();
        self.insert(end, coord, allow_repeated)
    }

    /// Removes and returns the coordinate at `pos`.
    #[inline]
    pub fn remove(&mut self, pos: usize) -> Coordinate {
        self.coords.remove(pos)
    }

    /// Removes coordinates in `range` (`CoordinateList::erase(first, last)`).
    #[inline]
    pub fn erase_range<R: RangeBounds<usize>>(&mut self, range: R) {
        self.coords.drain(range);
    }

    /// Clears all coordinates from the list.
    #[inline]
    pub fn clear(&mut self) {
        self.coords.clear();
    }

    /// Returns a cloned `Vec<Coordinate>` (`CoordinateList::toCoordinateArray`).
    #[inline]
    pub fn to_coordinate_array(&self) -> Vec<Coordinate> {
        self.coords.clone()
    }

    /// Converts this list into a [`CoordinateSequence`] (`CoordinateList::toCoordinateSequence`).
    #[inline]
    pub fn to_coordinate_sequence(&self) -> CoordinateSequence {
        CoordinateSequence::from_xyz(&self.coords)
    }

    /// Appends a copy of the first coordinate if the list is non-empty and not already
    /// closed in 2D (`CoordinateList::closeRing`).
    #[inline]
    pub fn close_ring(&mut self) {
        Self::close_ring_vec(&mut self.coords);
    }

    /// Closes a `Vec<Coordinate>` in place if non-empty and first != last in 2D.
    #[inline]
    pub fn close_ring_vec(coords: &mut Vec<Coordinate>) {
        if let (Some(&first), Some(&last)) = (coords.first(), coords.last()) {
            if !first.equals_2d(&last) {
                coords.push(first);
            }
        }
    }
}

impl Index<usize> for CoordinateList {
    type Output = Coordinate;

    #[inline]
    fn index(&self, index: usize) -> &Self::Output {
        &self.coords[index]
    }
}

impl IndexMut<usize> for CoordinateList {
    #[inline]
    fn index_mut(&mut self, index: usize) -> &mut Self::Output {
        &mut self.coords[index]
    }
}

impl IntoIterator for CoordinateList {
    type Item = Coordinate;
    type IntoIter = std::vec::IntoIter<Coordinate>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.coords.into_iter()
    }
}

impl<'a> IntoIterator for &'a CoordinateList {
    type Item = &'a Coordinate;
    type IntoIter = std::slice::Iter<'a, Coordinate>;

    #[inline]
    fn into_iter(self) -> Self::IntoIter {
        self.coords.iter()
    }
}

impl FromIterator<Coordinate> for CoordinateList {
    #[inline]
    fn from_iter<I: IntoIterator<Item = Coordinate>>(iter: I) -> Self {
        Self {
            coords: iter.into_iter().collect(),
        }
    }
}

impl fmt::Display for CoordinateList {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("(")?;
        for (i, c) in self.coords.iter().enumerate() {
            if i > 0 {
                f.write_str(", ")?;
            }
            write!(f, "{c}")?;
        }
        f.write_str(")")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn constructors_stride_and_dimension_semantics() {
        // Default / undeclared dimension (dim = 0)
        let mut undeclared = CoordinateSequence::new();
        assert!(undeclared.is_empty());
        assert_eq!(undeclared.stride(), 3);
        assert!(undeclared.has_z()); // empty undeclared -> hasZ() == true
        assert!(!undeclared.has_m());
        assert_eq!(undeclared.dimension(), 3);
        assert_eq!(undeclared.coordinate_type(), CoordinateType::XYZ);

        // Adding a 2D point (z = NaN) flips undeclared hasZ() -> false, dim -> 2
        undeclared.push(CoordinateXY::new(1.0, 2.0));
        assert!(!undeclared.has_z());
        assert_eq!(undeclared.dimension(), 2);

        // Adding a 3D point with finite z first -> hasZ() == true, dim == 3
        let mut undeclared_3d = CoordinateSequence::new();
        undeclared_3d.push(Coordinate::new_xyz(1.0, 2.0, 3.0));
        assert!(undeclared_3d.has_z());
        assert_eq!(undeclared_3d.dimension(), 3);

        // Invalid dimensions rejected
        assert!(CoordinateSequence::with_dim(2, 1).is_err());
        assert!(CoordinateSequence::with_dim(2, 5).is_err());

        // Packed strides
        let xy = CoordinateSequence::xy(3);
        assert_eq!(xy.stride(), 2);
        assert_eq!(xy.dimension(), 2);
        assert!(!xy.has_z() && !xy.has_m());
        assert_eq!(xy.as_slice().len(), 6);

        let xyz = CoordinateSequence::xyz(3);
        assert_eq!(xyz.stride(), 3);
        assert_eq!(xyz.dimension(), 3);
        assert!(xyz.has_z() && !xyz.has_m());
        assert!(xyz.get_z(0).is_nan());

        let xym = CoordinateSequence::xym(3);
        assert_eq!(xym.stride(), 3);
        assert_eq!(xym.dimension(), 3);
        assert!(!xym.has_z() && xym.has_m());
        assert!(xym.get_m(0).is_nan());
        assert!(xym.get_z(0).is_nan());

        let xyzm = CoordinateSequence::xyzm(3);
        assert_eq!(xyzm.stride(), 4);
        assert_eq!(xyzm.dimension(), 4);
        assert!(xyzm.has_z() && xyzm.has_m());
        assert!(xyzm.get_z(0).is_nan() && xyzm.get_m(0).is_nan());
    }

    #[test]
    fn ordinates_and_set_zm_transitions() {
        let mut seq = CoordinateSequence::from_xyzm(&[
            CoordinateXYZM::new(1.0, 2.0, 3.0, 4.0),
            CoordinateXYZM::new(5.0, 6.0, 7.0, 8.0),
        ]);
        assert_eq!(seq.get_ordinate(0, Ordinate::X), 1.0);
        assert_eq!(seq.get_ordinate(0, Ordinate::Y), 2.0);
        assert_eq!(seq.get_ordinate(0, Ordinate::Z), 3.0);
        assert_eq!(seq.get_ordinate(0, Ordinate::M), 4.0);
        assert!(seq.get_ordinate_index(0, 99).is_nan());

        seq.set_ordinate(1, Ordinate::Z, 70.0).unwrap();
        seq.set_ordinate(1, Ordinate::M, 80.0).unwrap();
        assert_eq!(seq.get_z(1), 70.0);
        assert_eq!(seq.get_m(1), 80.0);

        // Drop Z -> XYM (packed stride 3)
        seq.set_zm(false, true);
        assert_eq!(seq.stride(), 3);
        assert_eq!(seq.coordinate_type(), CoordinateType::XYM);
        assert!(!seq.has_z() && seq.has_m());
        assert!(seq.get_z(0).is_nan());
        assert_eq!(seq.get_m(0), 4.0);
        assert_eq!(seq.get_m(1), 80.0);
        assert!(seq.set_ordinate(0, Ordinate::Z, 1.0).is_err());

        // Drop M -> XY (packed stride 2)
        seq.set_zm(false, false);
        assert_eq!(seq.stride(), 2);
        assert_eq!(seq.coordinate_type(), CoordinateType::XY);
        assert!(seq.set_ordinate(0, Ordinate::M, 1.0).is_err());

        // Promote back to XYZ -> Z filled with NaN
        seq.set_zm(true, false);
        assert_eq!(seq.stride(), 3);
        assert!(seq.has_z() && !seq.has_m());
        assert!(seq.get_z(0).is_nan());
        assert_eq!(seq.get_xy(1), CoordinateXY::new(5.0, 6.0));
    }

    #[test]
    fn append_unique_directed_and_insert() {
        let mut dst = CoordinateSequence::from_xy(&[CoordinateXY::new(0.0, 0.0)]);
        let src = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(1.0, 1.0),
            CoordinateXY::new(1.0, 1.0),
            CoordinateXY::new(2.0, 2.0),
            CoordinateXY::new(3.0, 3.0),
            CoordinateXY::new(3.0, 3.0),
        ]);
        dst.append_unique(&src, false);
        assert_eq!(
            dst.to_vec_xy(),
            vec![
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(3.0, 3.0),
            ]
        );

        // Reverse append with duplicate suppression
        let tail = CoordinateSequence::from_xy(&[
            CoordinateXY::new(5.0, 5.0),
            CoordinateXY::new(4.0, 4.0),
            CoordinateXY::new(3.0, 3.0),
        ]);
        dst.append_directed(&tail, false, false);
        assert_eq!(
            dst.to_vec_xy(),
            vec![
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(3.0, 3.0),
                CoordinateXY::new(4.0, 4.0),
                CoordinateXY::new(5.0, 5.0),
            ]
        );

        // insert_unique checks both prev and next
        dst.insert_unique(2, CoordinateXY::new(1.0, 1.0), false); // matches prev
        dst.insert_unique(2, CoordinateXY::new(2.0, 2.0), false); // matches next
        assert_eq!(dst.len(), 6);
        dst.insert_unique(2, CoordinateXY::new(1.5, 1.5), false);
        assert_eq!(dst.len(), 7);
        assert_eq!(dst.get_xy(2), CoordinateXY::new(1.5, 1.5));
    }

    #[test]
    fn ring_scroll_reverse_sort_swap_and_equality() {
        let mut ring = CoordinateSequence::from_xyz(&[
            Coordinate::new_xyz(1.0, 0.0, 10.0),
            Coordinate::new_xyz(1.0, 1.0, 20.0),
            Coordinate::new_xyz(0.0, 1.0, 30.0),
            Coordinate::new_xyz(0.0, 0.0, 40.0),
        ]);
        assert!(!ring.is_ring());
        ring.close_ring(false);
        assert!(ring.is_ring());
        assert_eq!(ring.len(), 5);
        assert_eq!(ring.get_z(4), 10.0);

        // Calling close_ring(false) again is a no-op
        ring.close_ring(false);
        assert_eq!(ring.len(), 5);

        // Min coordinate and scroll
        assert_eq!(ring.min_coordinate(), Some(CoordinateXY::new(0.0, 0.0)));
        assert_eq!(ring.min_coordinate_index(), Some(3));
        assert_eq!(ring.bounds(), Some((0.0, 1.0, 0.0, 1.0)));

        let mut open = CoordinateSequence::from_xyz(&[
            Coordinate::new_xyz(2.0, 0.0, 1.0),
            Coordinate::new_xyz(0.0, 0.0, 2.0),
            Coordinate::new_xyz(1.0, 0.0, 3.0),
        ]);
        assert_eq!(open.increasing_direction(), 1); // (2,0) > (1,0) => wait: 2 > 1 returns +1!
        assert_eq!(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
            ])
            .increasing_direction(),
            -1
        );
        // Palindrome -> 1
        assert_eq!(
            CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(1.0, 1.0),
            ])
            .increasing_direction(),
            1
        );

        open.scroll_to_coord(&CoordinateXY::new(0.0, 0.0));
        assert_eq!(open.get_xyz(0).z, 2.0);
        assert_eq!(open.get_xyz(1).z, 3.0);
        assert_eq!(open.get_xyz(2).z, 1.0);

        open.reverse();
        assert_eq!(open.get_xyz(0).z, 1.0);
        assert_eq!(open.get_xyz(1).z, 3.0);
        assert_eq!(open.get_xyz(2).z, 2.0);

        open.sort();
        assert_eq!(open.get_xy(0), CoordinateXY::new(0.0, 0.0));
        assert_eq!(open.get_xyz(0).z, 2.0);
        assert_eq!(open.get_xy(1), CoordinateXY::new(1.0, 0.0));
        assert_eq!(open.get_xyz(1).z, 3.0);
        assert_eq!(open.get_xy(2), CoordinateXY::new(2.0, 0.0));
        assert_eq!(open.get_xyz(2).z, 1.0);

        open.swap(0, 2);
        assert_eq!(open.get_xy(0), CoordinateXY::new(2.0, 0.0));
        assert_eq!(open.get_xy(2), CoordinateXY::new(0.0, 0.0));

        // equals_identical across explicit XY and undeclared 2D
        let explicit_xy = CoordinateSequence::from_xy(&[CoordinateXY::new(1.0, 2.0)]);
        let undeclared_2d = CoordinateSequence::from_xyz(&[Coordinate::new(1.0, 2.0)]);
        assert_eq!(explicit_xy, undeclared_2d);
        assert!(explicit_xy.equals_identical(&undeclared_2d));

        let explicit_xyz = CoordinateSequence::from_xyz_explicit(&[Coordinate::new(1.0, 2.0)]);
        assert_eq!(explicit_xy, explicit_xyz); // 2D equality
        assert!(!explicit_xy.equals_identical(&explicit_xyz)); // hasZ differs
    }

    #[test]
    fn repeated_and_invalid_checks() {
        let empty = CoordinateSequence::xy(0);
        assert!(!empty.has_repeated_points());
        assert!(!empty.has_repeated_or_invalid_points());

        let clean = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(1.0, 1.0),
        ]);
        assert!(!clean.has_repeated_points());
        assert!(!clean.has_repeated_or_invalid_points());

        let dup = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(0.0, 0.0),
        ]);
        assert!(dup.has_repeated_points());
        assert!(dup.has_repeated_or_invalid_points());

        let invalid = CoordinateSequence::from_xy(&[
            CoordinateXY::new(f64::NAN, 0.0),
            CoordinateXY::new(1.0, 1.0),
        ]);
        assert!(!invalid.has_repeated_points());
        assert!(invalid.has_repeated_or_invalid_points());
    }

    #[test]
    fn iterators_segments_and_binary_dispatch() {
        let seq = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(1.0, 0.0),
            CoordinateXY::new(2.0, 0.0),
        ]);

        let rev: Vec<_> = seq.iter_xy().rev().collect();
        assert_eq!(
            rev,
            vec![
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]
        );

        let segs: Vec<_> = seq.segments::<CoordinateXY>().collect();
        assert_eq!(
            segs,
            vec![
                (CoordinateXY::new(0.0, 0.0), CoordinateXY::new(1.0, 0.0)),
                (CoordinateXY::new(1.0, 0.0), CoordinateXY::new(2.0, 0.0)),
            ]
        );

        struct TypePairRecorder;
        impl BinarySequenceOp for TypePairRecorder {
            type Output = (CoordinateType, CoordinateType);
            fn call<C1: Coord, C2: Coord>(
                &mut self,
                _seq1: &CoordinateSequence,
                _seq2: &CoordinateSequence,
            ) -> Self::Output {
                (C1::TYPE, C2::TYPE)
            }
        }

        let seq_m = CoordinateSequence::from_xym(&[CoordinateXYM::new(0.0, 0.0, 5.0)]);
        let mut op = TypePairRecorder;
        let pair = CoordinateSequences::binary_dispatch(&seq, &seq_m, &mut op);
        assert_eq!(pair, (CoordinateType::XY, CoordinateType::XYM));
        assert_eq!(
            CoordinateSequences::common_type(&seq, &seq_m),
            CoordinateType::XYM
        );
    }

    #[test]
    fn coordinate_list_behavior() {
        let mut list = CoordinateList::new();
        assert_eq!(list.add(Coordinate::new(0.0, 0.0), false), 0);
        assert_eq!(list.add(Coordinate::new(0.0, 0.0), false), 0); // collapsed
        assert_eq!(list.add(Coordinate::new(1.0, 0.0), false), 1);
        assert_eq!(list.add(Coordinate::new(1.0, 1.0), false), 2);
        assert_eq!(list.len(), 3);

        // insert(pos, c, false) checks only prev (matching JTS / GEOS)
        assert_eq!(list.insert(1, Coordinate::new(0.0, 0.0), false), 0);
        assert_eq!(list.len(), 3);
        // Inserting equal to next (index 1) IS allowed by CoordinateList::insert
        assert_eq!(list.insert(1, Coordinate::new(1.0, 0.0), false), 1);
        assert_eq!(list.len(), 4);
        list.remove(1);
        assert_eq!(list.len(), 3);

        list.close_ring();
        assert_eq!(list.len(), 4);
        assert_eq!(list[0], list[3]);
        assert_eq!(list.to_string(), "(0 0, 1 0, 1 1, 0 0)");

        let seq = list.to_coordinate_sequence();
        assert!(seq.is_ring());
        assert_eq!(seq.to_string(), "(0 0, 1 0, 1 1, 0 0)");
    }

    #[test]
    fn cross_type_append_resize_pop_raw_and_trac435() {
        // Compile-time Send + Sync check for thread safety across --threads N
        fn assert_send_sync<T: Send + Sync>() {}
        assert_send_sync::<CoordinateXY>();
        assert_send_sync::<Coordinate>();
        assert_send_sync::<CoordinateXYM>();
        assert_send_sync::<CoordinateXYZM>();
        assert_send_sync::<CoordinateSequence>();
        assert_send_sync::<CoordinateList>();

        // from_raw validation
        assert!(CoordinateSequence::from_raw(vec![1.0, 2.0, 3.0], false, false).is_err());
        let raw = CoordinateSequence::from_raw(vec![1.0, 2.0, 3.0, 4.0], false, false).unwrap();
        assert_eq!(raw.len(), 2);
        assert_eq!(raw.get_xy(1), CoordinateXY::new(3.0, 4.0));

        // Cross-type append: XYZM -> XYM preserves M, drops Z
        let mut xym = CoordinateSequence::xym(0);
        let xyzm = CoordinateSequence::from_xyzm(&[
            CoordinateXYZM::new(1.0, 2.0, 3.0, 4.0),
            CoordinateXYZM::new(5.0, 6.0, 7.0, 8.0),
        ]);
        xym.append(&xyzm);
        assert_eq!(xym.len(), 2);
        assert!(xym.get_xym(0).equals_3d(&CoordinateXYM::new(1.0, 2.0, 4.0)));
        assert!(xym.get_xym(1).equals_3d(&CoordinateXYM::new(5.0, 6.0, 8.0)));

        // Cross-type append: XY -> XYZM sets Z=NaN, M=NaN
        let mut dst_zm = CoordinateSequence::xyzm(0);
        dst_zm.append(&raw);
        assert_eq!(dst_zm.len(), 2);
        assert!(dst_zm.get_z(0).is_nan() && dst_zm.get_m(0).is_nan());
        assert_eq!(dst_zm.get_xy(1), CoordinateXY::new(3.0, 4.0));

        // resize grow & shrink
        dst_zm.resize(4);
        assert_eq!(dst_zm.len(), 4);
        assert_eq!(dst_zm.get_xy(3), CoordinateXY::new(0.0, 0.0));
        assert!(dst_zm.get_z(3).is_nan() && dst_zm.get_m(3).is_nan());
        dst_zm.resize(1);
        assert_eq!(dst_zm.len(), 1);
        assert_eq!(
            dst_zm.pop::<CoordinateXY>(),
            Some(CoordinateXY::new(1.0, 2.0))
        );
        assert_eq!(dst_zm.pop::<CoordinateXY>(), None);
        dst_zm.pop_back(); // safe on empty

        // insert_slice & at_least_n_or_empty
        let mut s = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(3.0, 3.0),
        ]);
        s.insert_slice(
            1,
            &[CoordinateXY::new(1.0, 1.0), CoordinateXY::new(2.0, 2.0)],
        );
        assert_eq!(s.len(), 4);
        assert_eq!(s.get_xy(2), CoordinateXY::new(2.0, 2.0));
        assert!(s.at_least_n_or_empty(5).is_empty());
        assert_eq!(s.at_least_n_or_empty(4).len(), 4);

        // CoordinateSequences helpers
        let dup = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(1.0, 1.0),
        ]);
        let dedup = CoordinateSequences::remove_repeated_points(&dup);
        assert_eq!(dedup.len(), 2);
        let rev = CoordinateSequences::reversed(&dedup);
        assert_eq!(rev.get_xy(0), CoordinateXY::new(1.0, 1.0));

        // Iterator nth & segments rev
        let mut it = s.iter_xy();
        assert_eq!(it.nth(2), Some(CoordinateXY::new(2.0, 2.0)));
        assert_eq!(it.len(), 1);
        let segs_rev: Vec<_> = s.segments::<CoordinateXY>().rev().collect();
        assert_eq!(segs_rev.len(), 3);
        assert_eq!(
            segs_rev[0],
            (CoordinateXY::new(2.0, 2.0), CoordinateXY::new(3.0, 3.0))
        );

        // GEOS trac #435: apply_rw clearing Z causes has_z() to re-evaluate
        struct ClearZ;
        impl CoordinateMutator for ClearZ {
            fn filter_xy_mut(&mut self, _coord: &mut CoordinateXY) {}
            fn filter_xyz_mut(&mut self, coord: &mut Coordinate) {
                coord.z = f64::NAN;
            }
        }
        let mut zseq = CoordinateSequence::from_xyz_explicit(&[Coordinate::new_xyz(1.0, 2.0, 5.0)]);
        assert!(zseq.has_z());
        zseq.apply_rw(&mut ClearZ);
        assert!(!zseq.has_z());
        assert_eq!(zseq.dimension(), 2);
    }
}
