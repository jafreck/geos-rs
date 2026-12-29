//! Precision reduction and common-bits enhancement matching GEOS 3.15.1:
//! - [`CommonBits`] (`include/geos/precision/CommonBits.h`, `src/precision/CommonBits.cpp`)
//! - [`CommonBitsRemover`] (`include/geos/precision/CommonBitsRemover.h`, `src/precision/CommonBitsRemover.cpp`)
//! - [`CommonBitsOp`] (`include/geos/precision/CommonBitsOp.h`, `src/precision/CommonBitsOp.cpp`)
//! - [`EnhancedPrecisionOp`] (`include/geos/precision/EnhancedPrecisionOp.h`, `src/precision/EnhancedPrecisionOp.cpp`)
//! - [`PointwisePrecisionReducerTransformer`] (`include/geos/precision/PointwisePrecisionReducerTransformer.h/.cpp`)
//! - [`PrecisionReducerTransformer`] (`include/geos/precision/PrecisionReducerTransformer.h/.cpp`)
//! - [`SimpleGeometryPrecisionReducer`] (`include/geos/precision/SimpleGeometryPrecisionReducer.h/.cpp`)
//! - [`GeometryPrecisionReducer`] (`include/geos/precision/GeometryPrecisionReducer.h/.cpp`)

use crate::core::{
    Coord, Coordinate, CoordinateFilter, CoordinateMutator, CoordinateSequence, CoordinateType,
    CoordinateXY, CoordinateXYM, CoordinateXYZM, GeosResult, PrecisionModel,
};
use crate::geom::{
    CoordinateOperation, Geometry, GeometryEditor, GeometryFactory, GeometryRef,
    GeometryTransformer, GeometryTypeId, LinearRing, MultiPolygon, NoOpGeometryOperation, Polygon,
    RepeatedPointRemover,
};
use crate::valid::IsValidOp;

use crate::overlay::heuristic::heuristic_overlay_binary;
use crate::overlay::overlayng::engine::PrecisionReducer;
use crate::overlay::overlayng::label::OverlayOpCode;

// ============================================================================
// CommonBits
// ============================================================================

/// Determines the maximum number of common most-significant bits in the mantissa
/// of one or more numbers (`geos::precision::CommonBits`).
///
/// Mirrors GEOS 3.15.1 `CommonBits.cpp` semantics exactly, including its `i64`
/// truncation behavior for `add` / `get_common`.
#[derive(Debug, Clone, Copy)]
pub struct CommonBits {
    is_first: bool,
    common_mantissa_bits_count: i32,
    common_bits: i64,
    common_sign_exp: i64,
}

impl CommonBits {
    /// Creates a new `CommonBits` accumulator (`CommonBits::CommonBits()`).
    #[inline]
    pub const fn new() -> Self {
        Self {
            is_first: true,
            common_mantissa_bits_count: 53,
            common_bits: 0,
            common_sign_exp: 0,
        }
    }

    /// Computes the bit pattern for the sign and exponent of a 64-bit value
    /// (`CommonBits::signExpBits`).
    #[inline]
    pub const fn sign_exp_bits(num: i64) -> i64 {
        num >> 52
    }

    /// Computes the number of common most-significant mantissa bits in `num1` and `num2`
    /// (`CommonBits::numCommonMostSigMantissaBits`).
    pub const fn num_common_most_sig_mantissa_bits(num1: i64, num2: i64) -> i32 {
        let mut count = 0;
        let mut i = 52;
        while i >= 0 {
            if Self::get_bit(num1, i) != Self::get_bit(num2, i) {
                return count;
            }
            count += 1;
            i -= 1;
        }
        52
    }

    /// Zeroes the lower `n_bits` bits of `bits` (`CommonBits::zeroLowerBits`).
    #[inline]
    pub const fn zero_lower_bits(bits: i64, n_bits: i32) -> i64 {
        if n_bits >= 64 || n_bits < 0 {
            return 0;
        }
        let bits_u = bits as u64;
        let inv_mask = (1u64 << (n_bits as u32)) - 1;
        let mask = !inv_mask;
        (bits_u & mask) as i64
    }

    /// Extracts the `i`'th bit of `bits` (`CommonBits::getBit`).
    #[inline]
    pub const fn get_bit(bits: i64, i: i32) -> i32 {
        if i < 0 || i >= 64 {
            return 0;
        }
        let mask = (1u64 << (i as u32)) as i64;
        if (bits & mask) != 0 {
            1
        } else {
            0
        }
    }

    /// Incorporates `num` into the accumulated common-bits estimate (`CommonBits::add`).
    pub fn add(&mut self, num: f64) {
        if !num.is_finite() || num > (i64::MAX as f64) || num < (i64::MIN as f64) {
            self.common_bits = 0;
            return;
        }

        let num_bits = num as i64;
        if self.is_first {
            self.common_bits = num_bits;
            self.common_sign_exp = Self::sign_exp_bits(self.common_bits);
            self.is_first = false;
            return;
        }

        let num_sign_exp = Self::sign_exp_bits(num_bits);
        if num_sign_exp != self.common_sign_exp {
            self.common_bits = 0;
            return;
        }

        self.common_mantissa_bits_count =
            Self::num_common_most_sig_mantissa_bits(self.common_bits, num_bits);
        self.common_bits = Self::zero_lower_bits(
            self.common_bits,
            64 - (12 + self.common_mantissa_bits_count),
        );
    }

    /// Returns the accumulated common value (`CommonBits::getCommon`).
    #[inline]
    pub const fn get_common(&self) -> f64 {
        self.common_bits as f64
    }
}

impl Default for CommonBits {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

// ============================================================================
// CommonBitsRemover
// ============================================================================

struct Translater {
    trans: Coordinate,
}

impl CoordinateMutator for Translater {
    #[inline]
    fn filter_xy_mut(&mut self, coord: &mut CoordinateXY) {
        coord.x += self.trans.x;
        coord.y += self.trans.y;
    }
}

#[derive(Debug, Clone, Default)]
struct CommonCoordinateFilter {
    common_bits_x: CommonBits,
    common_bits_y: CommonBits,
}

impl CommonCoordinateFilter {
    #[inline]
    fn common_coordinate(&self) -> Coordinate {
        Coordinate::new(
            self.common_bits_x.get_common(),
            self.common_bits_y.get_common(),
        )
    }
}

impl CoordinateFilter for CommonCoordinateFilter {
    #[inline]
    fn filter_xy(&mut self, coord: &CoordinateXY) {
        self.common_bits_x.add(coord.x);
        self.common_bits_y.add(coord.y);
    }
}

/// Computes and removes common most-significant coordinate bits from one or more
/// [`Geometry`] objects (`geos::precision::CommonBitsRemover`).
#[derive(Debug, Clone, Default)]
pub struct CommonBitsRemover {
    common_coord: Coordinate,
    cc_filter: CommonCoordinateFilter,
}

impl CommonBitsRemover {
    /// Creates a new `CommonBitsRemover`.
    #[inline]
    pub fn new() -> Self {
        Self {
            common_coord: Coordinate::new(0.0, 0.0),
            cc_filter: CommonCoordinateFilter::default(),
        }
    }

    /// Adds a geometry to the set of geometries whose common bits are being computed
    /// (`CommonBitsRemover::add`).
    pub fn add(&mut self, geom: &Geometry) {
        geom.apply_ro(&mut self.cc_filter);
        self.common_coord = self.cc_filter.common_coordinate();
    }

    /// Returns the common coordinate offset computed from all added geometries
    /// (`CommonBitsRemover::getCommonCoordinate`).
    #[inline]
    pub const fn common_coordinate(&self) -> &Coordinate {
        &self.common_coord
    }

    /// Translates `geom` in place by subtracting the common coordinate offset
    /// (`CommonBitsRemover::removeCommonBits`).
    pub fn remove_common_bits(&self, geom: &mut Geometry) {
        if self.common_coord.x == 0.0 && self.common_coord.y == 0.0 {
            return;
        }
        let inv_coord = Coordinate::new(-self.common_coord.x, -self.common_coord.y);
        let mut trans = Translater { trans: inv_coord };
        geom.apply_rw(&mut trans);
        geom.geometry_changed();
    }

    /// Translates `geom` in place by adding the common coordinate offset back
    /// (`CommonBitsRemover::addCommonBits`).
    pub fn add_common_bits<'a>(&self, geom: &'a mut Geometry) -> &'a mut Geometry {
        let mut trans = Translater {
            trans: self.common_coord,
        };
        geom.apply_rw(&mut trans);
        geom.geometry_changed();
        geom
    }
}

// ============================================================================
// CommonBitsOp
// ============================================================================

/// Provides geometry spatial operations using common-bit removal to improve
/// numerical robustness (`geos::precision::CommonBitsOp`).
#[derive(Debug, Clone)]
pub struct CommonBitsOp {
    return_to_original_precision: bool,
    cbr: Option<CommonBitsRemover>,
}

impl CommonBitsOp {
    /// Creates a `CommonBitsOp` that reshifts result geometries back to original
    /// precision (`CommonBitsOp::CommonBitsOp()`).
    #[inline]
    pub fn new() -> Self {
        Self::with_return_to_original_precision(true)
    }

    /// Creates a `CommonBitsOp` specifying whether result geometries should be
    /// reshifted (`CommonBitsOp::CommonBitsOp(bool)`).
    #[inline]
    pub fn with_return_to_original_precision(return_to_original_precision: bool) -> Self {
        Self {
            return_to_original_precision,
            cbr: None,
        }
    }

    /// Computes the set-theoretic intersection of `geom0` and `geom1` using common-bit
    /// removal (`CommonBitsOp::intersection`).
    pub fn intersection(&mut self, geom0: &Geometry, geom1: &Geometry) -> GeosResult<Geometry> {
        self.overlay_op(geom0, geom1, OverlayOpCode::Intersection)
    }

    /// Computes the set-theoretic union of `geom0` and `geom1` using common-bit
    /// removal (`CommonBitsOp::Union`).
    pub fn union(&mut self, geom0: &Geometry, geom1: &Geometry) -> GeosResult<Geometry> {
        self.overlay_op(geom0, geom1, OverlayOpCode::Union)
    }

    /// Computes the set-theoretic difference `geom0 \ geom1` using common-bit
    /// removal (`CommonBitsOp::difference`).
    pub fn difference(&mut self, geom0: &Geometry, geom1: &Geometry) -> GeosResult<Geometry> {
        self.overlay_op(geom0, geom1, OverlayOpCode::Difference)
    }

    /// Computes the set-theoretic symmetric difference of `geom0` and `geom1` using
    /// common-bit removal (`CommonBitsOp::symDifference`).
    pub fn sym_difference(&mut self, geom0: &Geometry, geom1: &Geometry) -> GeosResult<Geometry> {
        self.overlay_op(geom0, geom1, OverlayOpCode::SymDifference)
    }

    /// Applies a unary operation (such as `BufferOp::buffer` supplied by higher layers)
    /// to `geom0` after removing common bits, then optionally reshifting the result
    /// (`CommonBitsOp::buffer` counterpart preserving the acyclic crate DAG).
    pub fn buffer_with<F>(
        &mut self,
        geom0: &Geometry,
        distance: f64,
        buffer_fn: F,
    ) -> GeosResult<Geometry>
    where
        F: FnOnce(&Geometry, f64) -> GeosResult<Geometry>,
    {
        let rgeom0 = self.remove_common_bits_single(geom0);
        let result = buffer_fn(&rgeom0, distance)?;
        Ok(self.compute_result_precision(result))
    }

    /// Reshifts `result` back to original precision if configured
    /// (`CommonBitsOp::computeResultPrecision`).
    pub fn compute_result_precision(&self, mut result: Geometry) -> Geometry {
        if self.return_to_original_precision {
            if let Some(ref cbr) = self.cbr {
                cbr.add_common_bits(&mut result);
            }
        }
        result
    }

    fn overlay_op(
        &mut self,
        geom0: &Geometry,
        geom1: &Geometry,
        op_code: OverlayOpCode,
    ) -> GeosResult<Geometry> {
        let (rgeom0, rgeom1) = self.remove_common_bits_pair(geom0, geom1);
        let result = heuristic_overlay_binary(&rgeom0, &rgeom1, op_code)?;
        Ok(self.compute_result_precision(result))
    }

    fn remove_common_bits_single(&mut self, geom0: &Geometry) -> Geometry {
        let mut cbr = CommonBitsRemover::new();
        cbr.add(geom0);
        let mut rgeom0 = geom0.clone();
        cbr.remove_common_bits(&mut rgeom0);
        self.cbr = Some(cbr);
        rgeom0
    }

    fn remove_common_bits_pair(
        &mut self,
        geom0: &Geometry,
        geom1: &Geometry,
    ) -> (Geometry, Geometry) {
        let mut cbr = CommonBitsRemover::new();
        cbr.add(geom0);
        cbr.add(geom1);
        let mut rgeom0 = geom0.clone();
        let mut rgeom1 = geom1.clone();
        cbr.remove_common_bits(&mut rgeom0);
        cbr.remove_common_bits(&mut rgeom1);
        self.cbr = Some(cbr);
        (rgeom0, rgeom1)
    }
}

impl Default for CommonBitsOp {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

// ============================================================================
// EnhancedPrecisionOp
// ============================================================================

/// Provides geometry spatial operations that fall back to [`CommonBitsOp`] with
/// post-reshift validity checking when the direct operation fails
/// (`geos::precision::EnhancedPrecisionOp`).
pub struct EnhancedPrecisionOp;

impl EnhancedPrecisionOp {
    /// Computes the set-theoretic intersection of `geom0` and `geom1` with enhanced
    /// precision fallback (`EnhancedPrecisionOp::intersection`).
    pub fn intersection(geom0: &Geometry, geom1: &Geometry) -> GeosResult<Geometry> {
        Self::overlay_op(geom0, geom1, OverlayOpCode::Intersection)
    }

    /// Computes the set-theoretic union of `geom0` and `geom1` with enhanced
    /// precision fallback (`EnhancedPrecisionOp::Union`).
    pub fn union(geom0: &Geometry, geom1: &Geometry) -> GeosResult<Geometry> {
        Self::overlay_op(geom0, geom1, OverlayOpCode::Union)
    }

    /// Computes the set-theoretic difference of `geom0` and `geom1` with enhanced
    /// precision fallback (`EnhancedPrecisionOp::difference`).
    pub fn difference(geom0: &Geometry, geom1: &Geometry) -> GeosResult<Geometry> {
        Self::overlay_op(geom0, geom1, OverlayOpCode::Difference)
    }

    /// Computes the set-theoretic symmetric difference of `geom0` and `geom1` with
    /// enhanced precision fallback (`EnhancedPrecisionOp::symDifference`).
    pub fn sym_difference(geom0: &Geometry, geom1: &Geometry) -> GeosResult<Geometry> {
        Self::overlay_op(geom0, geom1, OverlayOpCode::SymDifference)
    }

    /// Computes a buffer of `geom` using `buffer_fn`, retrying with [`CommonBitsOp`]
    /// if the direct buffer fails (`EnhancedPrecisionOp::buffer` counterpart preserving
    /// the acyclic crate DAG).
    pub fn buffer_with<F>(geom: &Geometry, distance: f64, mut buffer_fn: F) -> GeosResult<Geometry>
    where
        F: FnMut(&Geometry, f64) -> GeosResult<Geometry>,
    {
        let original_err = match buffer_fn(geom, distance) {
            Ok(res) => return Ok(res),
            Err(err) => err,
        };

        let mut cbo = CommonBitsOp::with_return_to_original_precision(true);
        match cbo.buffer_with(geom, distance, buffer_fn) {
            Ok(result_ep) => match IsValidOp::check_valid(&result_ep) {
                Ok(true) => Ok(result_ep),
                _ => Err(original_err),
            },
            Err(_) => Err(original_err),
        }
    }

    fn overlay_op(
        geom0: &Geometry,
        geom1: &Geometry,
        op_code: OverlayOpCode,
    ) -> GeosResult<Geometry> {
        let original_err = match heuristic_overlay_binary(geom0, geom1, op_code) {
            Ok(res) => return Ok(res),
            Err(err) => err,
        };

        let mut cbo = CommonBitsOp::with_return_to_original_precision(true);
        let ep_res = match op_code {
            OverlayOpCode::Intersection => cbo.intersection(geom0, geom1),
            OverlayOpCode::Union => cbo.union(geom0, geom1),
            OverlayOpCode::Difference => cbo.difference(geom0, geom1),
            OverlayOpCode::SymDifference => cbo.sym_difference(geom0, geom1),
        };

        match ep_res {
            Ok(result_ep) => match IsValidOp::check_valid(&result_ep) {
                Ok(true) => Ok(result_ep),
                _ => Err(original_err),
            },
            Err(_) => Err(original_err),
        }
    }
}

// ============================================================================
// Shared Coordinate Sequence Precision Reduction Helpers
// ============================================================================

fn reduce_coords_typed<C: Coord>(
    coords: &CoordinateSequence,
    target_pm: &PrecisionModel,
    remove_repeated: bool,
) -> CoordinateSequence {
    let mut out =
        CoordinateSequence::with_zm_capacity(coords.len(), coords.has_z(), coords.has_m());
    let mut prev: Option<CoordinateXY> = None;

    for i in 0..coords.len() {
        let mut coord = coords.get::<C>(i);
        target_pm.make_precise_coord(&mut coord);
        if remove_repeated {
            if let Some(p) = prev {
                if coord.equals_2d(&p) {
                    continue;
                }
            }
        }
        prev = Some(coord.to_xy());
        out.push(coord);
    }

    out
}

fn reduce_coordinate_sequence(
    coords: &CoordinateSequence,
    target_pm: &PrecisionModel,
    remove_repeated: bool,
) -> CoordinateSequence {
    match coords.coordinate_type() {
        CoordinateType::XY => {
            reduce_coords_typed::<CoordinateXY>(coords, target_pm, remove_repeated)
        }
        CoordinateType::XYZ => {
            reduce_coords_typed::<Coordinate>(coords, target_pm, remove_repeated)
        }
        CoordinateType::XYM => {
            reduce_coords_typed::<CoordinateXYM>(coords, target_pm, remove_repeated)
        }
        CoordinateType::XYZM => {
            reduce_coords_typed::<CoordinateXYZM>(coords, target_pm, remove_repeated)
        }
    }
}

// ============================================================================
// PointwisePrecisionReducerTransformer
// ============================================================================

/// A [`GeometryTransformer`] that reduces the precision of every coordinate in a
/// geometry pointwise without deduplicating vertices or repairing polygonal topology
/// (`geos::precision::PointwisePrecisionReducerTransformer`).
#[derive(Debug, Clone, Copy)]
pub struct PointwisePrecisionReducerTransformer {
    target_pm: PrecisionModel,
}

impl PointwisePrecisionReducerTransformer {
    /// Creates a new `PointwisePrecisionReducerTransformer` targeting `target_pm`.
    #[inline]
    pub const fn new(target_pm: PrecisionModel) -> Self {
        Self { target_pm }
    }

    /// Reduces `geom` pointwise to `target_pm` (`PointwisePrecisionReducerTransformer::reduce`).
    pub fn reduce(geom: &Geometry, target_pm: &PrecisionModel) -> GeosResult<Geometry> {
        let mut trans = Self::new(*target_pm);
        trans.transform(geom)
    }

    fn reduce_pointwise(&self, coordinates: &CoordinateSequence) -> CoordinateSequence {
        reduce_coordinate_sequence(coordinates, &self.target_pm, false)
    }
}

impl GeometryTransformer for PointwisePrecisionReducerTransformer {
    fn transform_coordinates(
        &mut self,
        coords: &CoordinateSequence,
        _parent: GeometryRef<'_>,
    ) -> GeosResult<CoordinateSequence> {
        if coords.is_empty() {
            return Ok(CoordinateSequence::with_zm(
                0,
                coords.has_z(),
                coords.has_m(),
            ));
        }
        Ok(self.reduce_pointwise(coords))
    }
}

// ============================================================================
// PrecisionReducerTransformer
// ============================================================================

/// A [`GeometryTransformer`] that reduces the precision of a geometry using
/// snap-rounding ([`PrecisionReducer::reduce_precision`]) for polygonal components
/// and coordinate rounding + duplicate removal for linear and puntal components
/// (`geos::precision::PrecisionReducerTransformer`).
#[derive(Debug, Clone, Copy)]
pub struct PrecisionReducerTransformer {
    target_pm: PrecisionModel,
    is_remove_collapsed: bool,
}

impl PrecisionReducerTransformer {
    /// Creates a new `PrecisionReducerTransformer` targeting `target_pm`.
    #[inline]
    pub const fn new(target_pm: PrecisionModel, is_remove_collapsed: bool) -> Self {
        Self {
            target_pm,
            is_remove_collapsed,
        }
    }

    /// Reduces `geom` to `target_pm`, optionally removing collapsed linear components
    /// (`PrecisionReducerTransformer::reduce`).
    pub fn reduce(
        geom: &Geometry,
        target_pm: &PrecisionModel,
        is_remove_collapsed: bool,
    ) -> GeosResult<Geometry> {
        let mut trans = Self::new(*target_pm, is_remove_collapsed);
        trans.transform(geom)
    }

    fn extend(coords: &mut CoordinateSequence, min_length: usize) {
        if coords.len() >= min_length || coords.is_empty() {
            return;
        }
        let last_idx = coords.len() - 1;
        match coords.coordinate_type() {
            CoordinateType::XY => {
                let end_coord = coords.get_xy(last_idx);
                while coords.len() < min_length {
                    coords.push(end_coord);
                }
            }
            CoordinateType::XYZ => {
                let end_coord = coords.get_xyz(last_idx);
                while coords.len() < min_length {
                    coords.push(end_coord);
                }
            }
            CoordinateType::XYM => {
                let end_coord = coords.get_xym(last_idx);
                while coords.len() < min_length {
                    coords.push(end_coord);
                }
            }
            CoordinateType::XYZM => {
                let end_coord = coords.get_xyzm(last_idx);
                while coords.len() < min_length {
                    coords.push(end_coord);
                }
            }
        }
    }

    fn reduce_area(&self, geom: &Geometry) -> GeosResult<Geometry> {
        PrecisionReducer::reduce_precision(geom, &self.target_pm, false)
    }
}

impl GeometryTransformer for PrecisionReducerTransformer {
    fn transform_coordinates(
        &mut self,
        coords: &CoordinateSequence,
        parent: GeometryRef<'_>,
    ) -> GeosResult<CoordinateSequence> {
        if coords.is_empty() {
            return Ok(CoordinateSequence::xy(0));
        }

        let mut coords_reduce = reduce_coordinate_sequence(coords, &self.target_pm, true);

        let min_length = match parent.geometry_type_id() {
            GeometryTypeId::LineString => 2,
            GeometryTypeId::LinearRing => LinearRing::MINIMUM_VALID_SIZE,
            _ => 0,
        };

        if coords_reduce.len() < min_length {
            if self.is_remove_collapsed {
                // Returning empty sequence matches C++ returning nullptr into
                // factory->createLineString() / factory->createLinearRing()
                return Ok(CoordinateSequence::xy(0));
            }
            Self::extend(&mut coords_reduce, min_length);
        }

        Ok(coords_reduce)
    }

    fn transform_polygon(
        &mut self,
        geom: &Polygon,
        _parent: Option<GeometryRef<'_>>,
        _factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        self.reduce_area(&Geometry::Polygon(geom.clone())).map(Some)
    }

    fn transform_multi_polygon(
        &mut self,
        geom: &MultiPolygon,
        _parent: Option<GeometryRef<'_>>,
        _factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        self.reduce_area(&Geometry::MultiPolygon(geom.clone()))
            .map(Some)
    }
}

// ============================================================================
// SimpleGeometryPrecisionReducer
// ============================================================================

/// Reduces the precision of a [`Geometry`] according to a supplied [`PrecisionModel`]
/// without attempting to preserve valid polygonal topology
/// (`geos::precision::SimpleGeometryPrecisionReducer`).
#[derive(Debug, Clone, Copy)]
pub struct SimpleGeometryPrecisionReducer {
    new_precision_model: PrecisionModel,
    remove_collapsed: bool,
}

struct SimplePrecisionReducerOp {
    pm: PrecisionModel,
    remove_collapsed: bool,
}

impl CoordinateOperation for SimplePrecisionReducerOp {
    fn edit_coordinates(
        &mut self,
        cs: &CoordinateSequence,
        geom: GeometryRef<'_>,
    ) -> GeosResult<Option<CoordinateSequence>> {
        if cs.is_empty() {
            return Ok(None);
        }

        let reduced_coords = reduce_coordinate_sequence(cs, &self.pm, false);
        let no_repeated_coords =
            RepeatedPointRemover::remove_repeated_points_seq(&reduced_coords, 0.0);

        let min_length = match geom.geometry_type_id() {
            GeometryTypeId::LineString => 2,
            GeometryTypeId::LinearRing => 4,
            _ => 0,
        };

        if no_repeated_coords.len() < min_length {
            if self.remove_collapsed {
                return Ok(None);
            }
            return Ok(Some(reduced_coords));
        }

        Ok(Some(no_repeated_coords))
    }
}

impl SimpleGeometryPrecisionReducer {
    /// Creates a new `SimpleGeometryPrecisionReducer` with `remove_collapsed = true`.
    #[inline]
    pub const fn new(pm: &PrecisionModel) -> Self {
        Self {
            new_precision_model: *pm,
            remove_collapsed: true,
        }
    }

    /// Sets whether collapsed components are removed completely or retained with
    /// repeated rounded vertices (`SimpleGeometryPrecisionReducer::setRemoveCollapsedComponents`).
    #[inline]
    pub fn set_remove_collapsed_components(&mut self, remove_collapsed: bool) {
        self.remove_collapsed = remove_collapsed;
    }

    /// Returns the target [`PrecisionModel`] (`SimpleGeometryPrecisionReducer::getPrecisionModel`).
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        &self.new_precision_model
    }

    /// Returns whether collapsed components are removed
    /// (`SimpleGeometryPrecisionReducer::getRemoveCollapsed`).
    #[inline]
    pub const fn remove_collapsed(&self) -> bool {
        self.remove_collapsed
    }

    /// Reduces the precision of `geom` (`SimpleGeometryPrecisionReducer::reduce`).
    pub fn reduce(&self, geom: &Geometry) -> GeosResult<Geometry> {
        let editor = GeometryEditor::new();
        let mut op = SimplePrecisionReducerOp {
            pm: self.new_precision_model,
            remove_collapsed: self.remove_collapsed,
        };
        editor.edit_coordinates(geom, &mut op)
    }
}

// ============================================================================
// GeometryPrecisionReducer
// ============================================================================

/// Reduces the precision of a [`Geometry`] according to a supplied [`PrecisionModel`],
/// preserving valid polygonal topology via snap-rounding by default
/// (`geos::precision::GeometryPrecisionReducer`).
#[derive(Debug, Clone, Copy)]
pub struct GeometryPrecisionReducer {
    target_pm: PrecisionModel,
    remove_collapsed: bool,
    change_precision_model: bool,
    use_area_reducer: bool,
    is_pointwise: bool,
}

impl GeometryPrecisionReducer {
    /// Convenience method reducing `g` to `prec_model` with collapses removed,
    /// polygonal topology preserved, and precision model unchanged
    /// (`GeometryPrecisionReducer::reduce(g, precModel)`).
    pub fn reduce_geom(g: &Geometry, prec_model: &PrecisionModel) -> GeosResult<Geometry> {
        let reducer = Self::new(prec_model);
        reducer.reduce(g)
    }

    /// Convenience method reducing `g` pointwise without repairing topology
    /// (`GeometryPrecisionReducer::reducePointwise`).
    pub fn reduce_pointwise(g: &Geometry, prec_model: &PrecisionModel) -> GeosResult<Geometry> {
        let mut reducer = Self::new(prec_model);
        reducer.set_pointwise(true);
        reducer.reduce(g)
    }

    /// Convenience method reducing `g` while retaining collapsed linear components
    /// (`GeometryPrecisionReducer::reduceKeepCollapsed`).
    pub fn reduce_keep_collapsed(
        g: &Geometry,
        prec_model: &PrecisionModel,
    ) -> GeosResult<Geometry> {
        let mut reducer = Self::new(prec_model);
        reducer.set_remove_collapsed_components(false);
        reducer.reduce(g)
    }

    /// Creates a `GeometryPrecisionReducer` targeting `pm`
    /// (`GeometryPrecisionReducer(const PrecisionModel&)`).
    #[inline]
    pub const fn new(pm: &PrecisionModel) -> Self {
        Self {
            target_pm: *pm,
            remove_collapsed: true,
            change_precision_model: false,
            use_area_reducer: false,
            is_pointwise: false,
        }
    }

    /// Creates a `GeometryPrecisionReducer` using `change_factory`'s [`PrecisionModel`]
    /// (`GeometryPrecisionReducer(const GeometryFactory&)`).
    #[inline]
    pub const fn with_factory(change_factory: &GeometryFactory) -> Self {
        Self::new(change_factory.precision_model())
    }

    /// Sets whether collapsed components are removed (`setRemoveCollapsedComponents`).
    #[inline]
    pub fn set_remove_collapsed_components(&mut self, remove: bool) {
        self.remove_collapsed = remove;
    }

    /// Sets whether the returned geometry adopts the target [`PrecisionModel`]
    /// (`setChangePrecisionModel`).
    #[inline]
    pub fn set_change_precision_model(&mut self, change: bool) {
        self.change_precision_model = change;
    }

    /// Sets the area-reducer flag (`setUseAreaReducer`).
    #[inline]
    pub fn set_use_area_reducer(&mut self, use_ar: bool) {
        self.use_area_reducer = use_ar;
    }

    /// Sets whether precision reduction is performed pointwise only (`setPointwise`).
    #[inline]
    pub fn set_pointwise(&mut self, pointwise: bool) {
        self.is_pointwise = pointwise;
    }

    /// Returns whether the area reducer flag is set.
    #[inline]
    pub const fn use_area_reducer(&self) -> bool {
        self.use_area_reducer
    }

    /// Reduces `geom` according to the configured precision model and options
    /// (`GeometryPrecisionReducer::reduce`).
    pub fn reduce(&self, geom: &Geometry) -> GeosResult<Geometry> {
        let mut reduced = if self.is_pointwise {
            PointwisePrecisionReducerTransformer::reduce(geom, &self.target_pm)?
        } else {
            PrecisionReducerTransformer::reduce(geom, &self.target_pm, self.remove_collapsed)?
        };

        // Match the collection level of the output to the input if necessary
        if geom.is_collection()
            && !reduced.is_collection()
            && geom.coordinate_dimension() == reduced.coordinate_dimension()
        {
            reduced = geom.factory().create_multi(reduced)?;
        }

        if self.change_precision_model && self.target_pm != *geom.precision_model() {
            return Self::change_pm(&reduced, self.target_pm);
        }

        Ok(reduced)
    }

    fn create_factory(old_gf: &GeometryFactory, new_pm: PrecisionModel) -> GeometryFactory {
        GeometryFactory::with_precision_and_srid(new_pm, old_gf.srid())
    }

    fn change_pm(geom: &Geometry, new_pm: PrecisionModel) -> GeosResult<Geometry> {
        let previous_factory = geom.factory();
        let changed_factory = Self::create_factory(&previous_factory, new_pm);
        let editor = GeometryEditor::with_factory(changed_factory);
        editor.edit(geom, &mut NoOpGeometryOperation)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXYZM;

    fn square(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Geometry {
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
            CoordinateXY::new(x0, y0),
            CoordinateXY::new(x0, y1),
            CoordinateXY::new(x1, y1),
            CoordinateXY::new(x1, y0),
            CoordinateXY::new(x0, y0),
        ]))
        .unwrap()
        .into()
    }

    #[test]
    fn common_bits_and_remover_roundtrip() {
        let mut cb = CommonBits::new();
        cb.add(1_000_000.125);
        cb.add(1_000_001.75);
        let common = cb.get_common();
        assert!(common > 999_000.0 && common <= 1_000_000.0);

        // Static helpers
        assert_eq!(CommonBits::get_bit(0b1010, 1), 1);
        assert_eq!(CommonBits::get_bit(0b1010, 2), 0);
        assert_eq!(CommonBits::zero_lower_bits(0b1111_1111, 4), 0b1111_0000);
        assert_eq!(CommonBits::zero_lower_bits(0b1111, -1), 0);
        assert_eq!(CommonBits::zero_lower_bits(0b1111, 64), 0);

        // Overflow guard sets common_bits to 0 safely
        let mut cb_big = CommonBits::new();
        cb_big.add(1e30);
        assert_eq!(cb_big.get_common(), 0.0);

        // CommonBitsRemover removes and restores common offset
        let gf = GeometryFactory::new();
        let orig = square(&gf, 1_000_000.0, 2_000_000.0, 1_000_010.0, 2_000_010.0);
        let mut cbr = CommonBitsRemover::new();
        cbr.add(&orig);
        assert!(cbr.common_coordinate().x > 0.0);
        assert!(cbr.common_coordinate().y > 0.0);

        let mut shifted = orig.clone();
        cbr.remove_common_bits(&mut shifted);
        assert!(shifted.envelope_internal().min_x() < orig.envelope_internal().min_x());

        cbr.add_common_bits(&mut shifted);
        assert!(orig.equals_exact(&shifted, 1e-12));
    }

    #[test]
    fn common_bits_op_and_enhanced_precision_op() {
        let gf = GeometryFactory::new();
        let a = square(&gf, 1_000_000.0, 2_000_000.0, 1_000_010.0, 2_000_010.0);
        let b = square(&gf, 1_000_005.0, 2_000_005.0, 1_000_015.0, 2_000_015.0);

        let mut cbo = CommonBitsOp::new();
        let inter = cbo.intersection(&a, &b).unwrap();
        assert!((inter.area() - 25.0).abs() < 1e-9);
        assert!((inter.envelope_internal().min_x() - 1_000_005.0).abs() < 1e-9);

        let uni = cbo.union(&a, &b).unwrap();
        assert!((uni.area() - 175.0).abs() < 1e-9);

        let diff = cbo.difference(&a, &b).unwrap();
        assert!((diff.area() - 75.0).abs() < 1e-9);

        let sym = cbo.sym_difference(&a, &b).unwrap();
        assert!((sym.area() - 150.0).abs() < 1e-9);

        // EnhancedPrecisionOp delegates cleanly
        let ep_inter = EnhancedPrecisionOp::intersection(&a, &b).unwrap();
        assert!((ep_inter.area() - 25.0).abs() < 1e-9);
        let ep_uni = EnhancedPrecisionOp::union(&a, &b).unwrap();
        assert!((ep_uni.area() - 175.0).abs() < 1e-9);
        let ep_diff = EnhancedPrecisionOp::difference(&a, &b).unwrap();
        assert!((ep_diff.area() - 75.0).abs() < 1e-9);
        let ep_sym = EnhancedPrecisionOp::sym_difference(&a, &b).unwrap();
        assert!((ep_sym.area() - 150.0).abs() < 1e-9);
    }

    #[test]
    fn precision_reducers_pointwise_topological_and_collapse_modes() {
        let gf = GeometryFactory::with_srid(4326);
        let pm = PrecisionModel::fixed(1.0);

        // 4D line preserving Z and M
        let line_zm: Geometry = gf
            .create_line_string(CoordinateSequence::from_xyzm(&[
                CoordinateXYZM::new(0.1, 0.2, 10.5, 100.25),
                CoordinateXYZM::new(0.2, 0.3, 20.5, 200.25),
            ]))
            .unwrap()
            .into();

        // Pointwise preserves both vertices (now both at (0,0)) plus Z/M
        let pw = GeometryPrecisionReducer::reduce_pointwise(&line_zm, &pm).unwrap();
        assert_eq!(pw.num_points(), 2);
        assert!(pw.has_z() && pw.has_m());
        let pw_seq = pw.as_line_string().unwrap().coordinates_ro();
        assert_eq!(pw_seq.get_xy(0), CoordinateXY::new(0.0, 0.0));
        assert_eq!(pw_seq.get_xy(1), CoordinateXY::new(0.0, 0.0));
        assert_eq!(pw_seq.get_z(0), 10.5);
        assert_eq!(pw_seq.get_m(1), 200.25);

        // Default reducer removes collapsed line
        let rem = GeometryPrecisionReducer::reduce_geom(&line_zm, &pm).unwrap();
        assert_eq!(rem.geometry_type_id(), GeometryTypeId::LineString);
        assert!(rem.is_empty());

        // Keep collapsed extends single rounded vertex back to length 2
        let kept = GeometryPrecisionReducer::reduce_keep_collapsed(&line_zm, &pm).unwrap();
        assert_eq!(kept.geometry_type_id(), GeometryTypeId::LineString);
        assert_eq!(kept.num_points(), 2);
        assert_eq!(
            kept.as_line_string().unwrap().coordinates_ro().get_z(0),
            10.5
        );

        // SimpleGeometryPrecisionReducer matches collapse removal vs retention
        let mut simple = SimpleGeometryPrecisionReducer::new(&pm);
        assert!(simple.remove_collapsed());
        let s_rem = simple.reduce(&line_zm).unwrap();
        assert!(s_rem.is_empty());

        simple.set_remove_collapsed_components(false);
        let s_kept = simple.reduce(&line_zm).unwrap();
        assert_eq!(s_kept.num_points(), 2);

        // Polygonal reduction + changePrecisionModel + MultiPolygon collection preservation
        let mp: Geometry = gf
            .create_multi_polygon(vec![
                gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                    CoordinateXY::new(0.1, 0.1),
                    CoordinateXY::new(0.1, 5.2),
                    CoordinateXY::new(5.2, 5.2),
                    CoordinateXY::new(5.2, 0.1),
                    CoordinateXY::new(0.1, 0.1),
                ]))
                .unwrap(),
                // Sliver that collapses at scale 1.0
                gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                    CoordinateXY::new(10.0, 10.0),
                    CoordinateXY::new(10.0, 15.0),
                    CoordinateXY::new(10.1, 15.0),
                    CoordinateXY::new(10.1, 10.0),
                    CoordinateXY::new(10.0, 10.0),
                ]))
                .unwrap(),
            ])
            .into();

        let mut reducer = GeometryPrecisionReducer::new(&pm);
        reducer.set_change_precision_model(true);
        let reduced_mp = reducer.reduce(&mp).unwrap();
        assert_eq!(reduced_mp.geometry_type_id(), GeometryTypeId::MultiPolygon);
        assert_eq!(reduced_mp.precision_model(), &pm);
        assert_eq!(reduced_mp.srid(), 4326);
        assert!((reduced_mp.area() - 25.0).abs() < 1e-12);
        assert!(IsValidOp::check_valid(&reduced_mp).unwrap());

        // with_factory constructor and LinearRing collapse keep/remove behavior
        let gf_target = GeometryFactory::with_precision_and_srid(pm, 4326);
        let mut fac_reducer = GeometryPrecisionReducer::with_factory(&gf_target);
        fac_reducer.set_change_precision_model(true);
        fac_reducer.set_use_area_reducer(true);
        assert!(fac_reducer.use_area_reducer());
        let reduced_fac = fac_reducer.reduce(&mp).unwrap();
        assert_eq!(reduced_fac.precision_model(), &pm);

        let tiny_ring: Geometry = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.1, 0.1),
                CoordinateXY::new(0.2, 0.1),
                CoordinateXY::new(0.2, 0.2),
                CoordinateXY::new(0.1, 0.1),
            ]))
            .unwrap()
            .into();
        let ring_rem = GeometryPrecisionReducer::reduce_geom(&tiny_ring, &pm).unwrap();
        assert!(ring_rem.is_empty());
        // PrecisionReducerTransformer extends collapsed LinearRing to MINIMUM_VALID_SIZE (3),
        // which GeometryTransformer downgrades to a 3-point LineString
        let ring_kept = GeometryPrecisionReducer::reduce_keep_collapsed(&tiny_ring, &pm).unwrap();
        assert_eq!(ring_kept.geometry_type_id(), GeometryTypeId::LineString);
        assert_eq!(ring_kept.num_points(), LinearRing::MINIMUM_VALID_SIZE);

        // SimpleGeometryPrecisionReducer keep-collapsed on tiny ring returns full original 4-pt LinearRing
        let mut sgpr_keep = SimpleGeometryPrecisionReducer::new(&pm);
        sgpr_keep.set_remove_collapsed_components(false);
        let sgpr_ring = sgpr_keep.reduce(&tiny_ring).unwrap();
        assert_eq!(sgpr_ring.geometry_type_id(), GeometryTypeId::LinearRing);
        assert_eq!(sgpr_ring.num_points(), 4);
    }

    #[test]
    fn common_bits_edge_cases_and_enhanced_precision_fallback() {
        use crate::core::GeosError;

        // Opposite signs yield 0 common bits
        let mut cb_sign = CommonBits::new();
        cb_sign.add(1000.5);
        cb_sign.add(-1000.5);
        assert_eq!(cb_sign.get_common(), 0.0);

        // NaN / Inf safely yield 0
        let mut cb_nan = CommonBits::new();
        cb_nan.add(f64::NAN);
        assert_eq!(cb_nan.get_common(), 0.0);
        let mut cb_inf = CommonBits::new();
        cb_inf.add(f64::INFINITY);
        assert_eq!(cb_inf.get_common(), 0.0);

        // CommonBitsOp with return_to_original_precision = false keeps shifted coordinates
        let gf = GeometryFactory::new();
        let a = square(&gf, 1_000_000.0, 2_000_000.0, 1_000_010.0, 2_000_010.0);
        let b = square(&gf, 1_000_005.0, 2_000_005.0, 1_000_015.0, 2_000_015.0);
        let mut cbo_shifted = CommonBitsOp::with_return_to_original_precision(false);
        let shifted_inter = cbo_shifted.intersection(&a, &b).unwrap();
        assert!((shifted_inter.area() - 25.0).abs() < 1e-9);
        assert!(shifted_inter.envelope_internal().min_x() < 1_000_000.0);

        // EnhancedPrecisionOp::buffer_with retries on first failure and checks validity
        let mut calls = 0usize;
        let res = EnhancedPrecisionOp::buffer_with(&a, 1.0, |g, _d| {
            calls += 1;
            if calls == 1 {
                Err(GeosError::topology("simulated direct failure"))
            } else {
                Ok(g.clone())
            }
        })
        .unwrap();
        assert_eq!(calls, 2);
        assert!(a.equals_exact(&res, 1e-9));

        // If retry returns an invalid polygon, original error is propagated
        let bowtie: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let mut calls2 = 0usize;
        let err = EnhancedPrecisionOp::buffer_with(&a, 1.0, |_g, _d| {
            calls2 += 1;
            if calls2 == 1 {
                Err(GeosError::topology("original failure"))
            } else {
                Ok(bowtie.clone())
            }
        })
        .unwrap_err();
        assert!(err.to_string().contains("original failure"));
    }

    #[test]
    fn multithreaded_precision_reducer_determinism() {
        let run = || {
            let gf = GeometryFactory::new();
            let pm = PrecisionModel::fixed(10.0);
            let poly = square(&gf, 0.14, 0.26, 10.87, 10.92);
            let r1 = GeometryPrecisionReducer::reduce_geom(&poly, &pm).unwrap();
            let r2 = GeometryPrecisionReducer::reduce_pointwise(&poly, &pm).unwrap();
            let mut cbo = CommonBitsOp::new();
            let u = cbo.union(&r1, &r2).unwrap();
            (r1.area(), r2.area(), u.area())
        };
        let baseline = run();
        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }
}
