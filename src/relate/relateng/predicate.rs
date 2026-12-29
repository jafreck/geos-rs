//! Topological predicates for `RelateNG` matching GEOS 3.15.1:
//! - [`TopologyPredicate`] (`TopologyPredicate.h`)
//! - [`BasicPredicate`] (`BasicPredicate.h` / `BasicPredicate.cpp`)
//! - [`IMPredicate`] (`IMPredicate.h` / `IMPredicate.cpp`)
//! - [`IMPatternMatcher`] (`IMPatternMatcher.h` / `IMPatternMatcher.cpp`)
//! - [`IntersectionMatrixPattern`] (`IntersectionMatrixPattern.h`)
//! - [`RelateMatrixPredicate`] (`RelateMatrixPredicate.h`)
//! - [`RelatePredicate`] and all 10 named predicates (`RelatePredicate.h` / `RelatePredicate.cpp`)

use std::fmt;

use crate::core::{Dimension, Envelope, GeosError, GeosResult, IntersectionMatrix, Location};

use super::{GEOM_A, GEOM_B};

// ============================================================================
// TopologyPredicate trait
// ============================================================================

/// Interface for topological predicates evaluated by `RelateNG`
/// (`geos::operation::relateng::TopologyPredicate`).
pub trait TopologyPredicate {
    /// Gets the name of the predicate.
    fn name(&self) -> &'static str;

    /// Indicates that the value of the predicate can be finalized based on its current state.
    fn finish(&mut self);

    /// Tests if the predicate value is known.
    fn is_known(&self) -> bool;

    /// Gets the current value of the predicate result.
    ///
    /// The value is only valid if [`TopologyPredicate::is_known`] is `true`.
    fn value(&self) -> bool;

    /// Reports whether this predicate requires self-noding for geometries containing
    /// crossing or self-touching edges.
    fn require_self_noding(&self) -> bool {
        true
    }

    /// Reports whether this predicate requires interaction between the input geometries
    /// (`IM[I,I] >= 0 || IM[I,B] >= 0 || IM[B,I] >= 0 || IM[B,B] >= 0`).
    fn require_interaction(&self) -> bool {
        true
    }

    /// Reports whether this predicate requires that the source geometry cover the target
    /// (`IM[Ext(Src), Int(Tgt)] = F && IM[Ext(Src), Bdy(Tgt)] = F`).
    fn require_covers(&self, _is_source_a: bool) -> bool {
        false
    }

    /// Reports whether this predicate requires checking if the source input intersects
    /// the exterior of the target input.
    fn require_exterior_check(&self, _is_source_a: bool) -> bool {
        true
    }

    /// Initializes the predicate for specific real geometry dimensions.
    fn init_dims(&mut self, _dim_a: Dimension, _dim_b: Dimension) {}

    /// Initializes the predicate for specific geometry envelopes.
    fn init_envelopes(&mut self, _env_a: &Envelope, _env_b: &Envelope) {}

    /// Updates the DE-9IM intersection matrix entry for the given locations and dimension.
    ///
    /// Implementations avoid overwriting an entry with a smaller dimension value.
    fn update_dimension(&mut self, loc_a: Location, loc_b: Location, dimension: Dimension);
}

// ============================================================================
// BasicPredicate
// ============================================================================

/// Base boolean-state tracker for topological predicates
/// (`geos::operation::relateng::BasicPredicate`).
///
/// Tracks a tri-state value (`None` = unknown, `Some(false)` = false, `Some(true)` = true)
/// that becomes immutable once known.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct BasicPredicate {
    value: Option<bool>,
}

impl BasicPredicate {
    /// Creates a new `BasicPredicate` in the unknown state.
    #[inline]
    pub const fn new() -> Self {
        Self { value: None }
    }

    /// Tests if two geometries intersect based on an interaction at the given locations
    /// (`BasicPredicate::isIntersection`).
    #[inline]
    pub const fn is_intersection(loc_a: Location, loc_b: Location) -> bool {
        !matches!(loc_a, Location::Exterior) && !matches!(loc_b, Location::Exterior)
    }

    /// Returns `true` if the predicate result is already known.
    #[inline]
    pub const fn is_known(&self) -> bool {
        self.value.is_some()
    }

    /// Returns the predicate value (`false` when unknown, matching GEOS `toBoolean`).
    #[inline]
    pub const fn value(&self) -> bool {
        matches!(self.value, Some(true))
    }

    /// Updates the predicate value to `val` if it is currently unknown.
    #[inline]
    pub fn set_value(&mut self, val: bool) {
        if self.is_known() {
            return;
        }
        self.value = Some(val);
    }

    /// Updates the predicate value to `val` when `cond` holds and the value is still unknown.
    #[inline]
    pub fn set_value_if(&mut self, val: bool, cond: bool) {
        if cond {
            self.set_value(val);
        }
    }

    /// Sets the predicate value to `false` if `cond` is `false`.
    #[inline]
    pub fn require(&mut self, cond: bool) {
        if !cond {
            self.set_value(false);
        }
    }

    /// Sets the predicate value to `false` if envelope `a` does not cover envelope `b`.
    #[inline]
    pub fn require_covers(&mut self, a: &Envelope, b: &Envelope) {
        self.require(a.covers(b));
    }
}

// ============================================================================
// IMPredicate
// ============================================================================

/// Base state for predicates evaluated via a DE-9IM [`IntersectionMatrix`]
/// (`geos::operation::relateng::IMPredicate`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct IMPredicate {
    basic: BasicPredicate,
    dim_a: Dimension,
    dim_b: Dimension,
    int_matrix: IntersectionMatrix,
}

impl IMPredicate {
    /// Sentinel dimension representing an unknown matrix entry (`IMPredicate::DIM_UNKNOWN`).
    pub const DIM_UNKNOWN: Dimension = Dimension::DontCare;

    /// Creates a new `IMPredicate` with `E/E = Dimension::A` and all other entries `False`.
    #[inline]
    pub fn new() -> Self {
        let mut int_matrix = IntersectionMatrix::new();
        // E/E is always dim = 2
        int_matrix.set(Location::Exterior, Location::Exterior, Dimension::A);
        Self {
            basic: BasicPredicate::new(),
            dim_a: Self::DIM_UNKNOWN,
            dim_b: Self::DIM_UNKNOWN,
            int_matrix,
        }
    }

    /// Tests whether geometry dimensions `dim0` and `dim1` are compatible with `dim0` covering
    /// `dim1` (`IMPredicate::isDimsCompatibleWithCovers`).
    ///
    /// Allows `Point` covered by zero-length `Line` (`dim0 == P && dim1 == L`).
    #[inline]
    pub const fn is_dims_compatible_with_covers(dim0: Dimension, dim1: Dimension) -> bool {
        if matches!(dim0, Dimension::P) && matches!(dim1, Dimension::L) {
            return true;
        }
        dim0.as_i32() >= dim1.as_i32()
    }

    /// Records the input geometry dimensions (`IMPredicate::init(int, int)`).
    #[inline]
    pub fn init(&mut self, dim_a: Dimension, dim_b: Dimension) {
        self.dim_a = dim_a;
        self.dim_b = dim_b;
    }

    /// Returns the stored dimension of geometry A.
    #[inline]
    pub const fn dim_a(&self) -> Dimension {
        self.dim_a
    }

    /// Returns the stored dimension of geometry B.
    #[inline]
    pub const fn dim_b(&self) -> Dimension {
        self.dim_b
    }

    /// Returns a reference to the current DE-9IM [`IntersectionMatrix`].
    #[inline]
    pub const fn int_matrix(&self) -> &IntersectionMatrix {
        &self.int_matrix
    }

    /// Returns `true` if `dimension` is strictly greater than the current entry at `(loc_a, loc_b)`.
    #[inline]
    pub const fn is_dim_changed(
        &self,
        loc_a: Location,
        loc_b: Location,
        dimension: Dimension,
    ) -> bool {
        if !loc_a.is_valid() || !loc_b.is_valid() {
            return false;
        }
        dimension.as_i32() > self.int_matrix.get(loc_a, loc_b).as_i32()
    }

    /// Updates `(loc_a, loc_b)` to `dimension` if it increases the current entry,
    /// then short-circuits the predicate result when `is_determined` becomes `true`.
    #[inline]
    pub fn update_dimension_with<FDet, FVal>(
        &mut self,
        loc_a: Location,
        loc_b: Location,
        dimension: Dimension,
        is_determined: FDet,
        value_im: FVal,
    ) where
        FDet: FnOnce(&Self) -> bool,
        FVal: FnOnce(&Self) -> bool,
    {
        if self.is_dim_changed(loc_a, loc_b, dimension) {
            self.int_matrix.set(loc_a, loc_b, dimension);
            if is_determined(self) {
                let val = value_im(self);
                self.basic.set_value(val);
            }
        }
    }

    /// Tests whether the exterior of geometry `is_a` is intersected by the interior or boundary
    /// of the other geometry (`IMPredicate::intersectsExteriorOf`).
    #[inline]
    pub const fn intersects_exterior_of(&self, is_a: bool) -> bool {
        if is_a {
            self.is_intersects(Location::Exterior, Location::Interior)
                || self.is_intersects(Location::Exterior, Location::Boundary)
        } else {
            self.is_intersects(Location::Interior, Location::Exterior)
                || self.is_intersects(Location::Boundary, Location::Exterior)
        }
    }

    /// Tests whether the matrix entry at `(loc_a, loc_b)` represents an intersection (`>= P`).
    #[inline]
    pub const fn is_intersects(&self, loc_a: Location, loc_b: Location) -> bool {
        self.int_matrix.get(loc_a, loc_b).as_i32() >= Dimension::P.as_i32()
    }

    /// Tests whether the matrix entry at `(loc_a, loc_b)` is not [`Self::DIM_UNKNOWN`].
    #[inline]
    pub const fn is_known_location(&self, loc_a: Location, loc_b: Location) -> bool {
        self.int_matrix.get(loc_a, loc_b).as_i32() != Self::DIM_UNKNOWN.as_i32()
    }

    /// Tests whether the matrix entry at `(loc_a, loc_b)` equals `dimension`.
    #[inline]
    pub const fn is_dimension(
        &self,
        loc_a: Location,
        loc_b: Location,
        dimension: Dimension,
    ) -> bool {
        self.int_matrix.get(loc_a, loc_b).as_i32() == dimension.as_i32()
    }

    /// Gets the dimension currently stored at `(loc_a, loc_b)`.
    #[inline]
    pub const fn get_dimension(&self, loc_a: Location, loc_b: Location) -> Dimension {
        self.int_matrix.get(loc_a, loc_b)
    }

    /// Returns `true` if the predicate value has already been determined.
    #[inline]
    pub const fn is_known(&self) -> bool {
        self.basic.is_known()
    }

    /// Returns the predicate result value.
    #[inline]
    pub const fn value(&self) -> bool {
        self.basic.value()
    }

    /// Updates the predicate value if not yet known.
    #[inline]
    pub fn set_value(&mut self, val: bool) {
        self.basic.set_value(val);
    }

    /// Updates the predicate value to `val` if `cond` is `true` and value is not yet known.
    #[inline]
    pub fn set_value_if(&mut self, val: bool, cond: bool) {
        self.basic.set_value_if(val, cond);
    }

    /// Sets the predicate value to `false` if `cond` is `false`.
    #[inline]
    pub fn require(&mut self, cond: bool) {
        self.basic.require(cond);
    }

    /// Sets the predicate value to `false` if envelope `a` does not cover envelope `b`.
    #[inline]
    pub fn require_covers(&mut self, a: &Envelope, b: &Envelope) {
        self.basic.require_covers(a, b);
    }

    /// Finalizes the predicate value by evaluating `value_im` if not yet known.
    #[inline]
    pub fn finish_with<FVal>(&mut self, value_im: FVal)
    where
        FVal: FnOnce(&Self) -> bool,
    {
        if !self.is_known() {
            let val = value_im(self);
            self.basic.set_value(val);
        }
    }

    /// Formats `<name>: <matrix>` matching `IMPredicate::toString`.
    pub fn format_with_name(&self, name: &str) -> String {
        format!("{name}: {}", self.int_matrix)
    }
}

impl Default for IMPredicate {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

// ============================================================================
// IntersectionMatrixPattern
// ============================================================================

/// Standard DE-9IM pattern constants (`geos::operation::relateng::IntersectionMatrixPattern`).
pub struct IntersectionMatrixPattern;

impl IntersectionMatrixPattern {
    /// Detects whether two polygonal geometries are adjacent along an edge without overlapping.
    pub const ADJACENT: &'static str = "F***1****";

    /// Detects whether a geometry properly contains another geometry
    /// (lies entirely in the interior of the first geometry).
    pub const CONTAINS_PROPERLY: &'static str = "T**FF*FF*";

    /// Detects whether two geometries intersect in their interiors.
    pub const INTERIOR_INTERSECTS: &'static str = "T********";
}

// ============================================================================
// RelateMatrixPredicate
// ============================================================================

/// Predicate that computes the full DE-9IM [`IntersectionMatrix`] without short-circuiting
/// (`geos::operation::relateng::RelateMatrixPredicate`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RelateMatrixPredicate {
    im: IMPredicate,
}

impl RelateMatrixPredicate {
    /// Creates a new `RelateMatrixPredicate`.
    #[inline]
    pub fn new() -> Self {
        Self {
            im: IMPredicate::new(),
        }
    }

    /// Returns a copy of the computed [`IntersectionMatrix`].
    #[inline]
    pub const fn get_im(&self) -> IntersectionMatrix {
        *self.im.int_matrix()
    }

    /// Returns the underlying [`IMPredicate`] state.
    #[inline]
    pub const fn inner(&self) -> &IMPredicate {
        &self.im
    }
}

impl Default for RelateMatrixPredicate {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl TopologyPredicate for RelateMatrixPredicate {
    fn name(&self) -> &'static str {
        "relateMatrix"
    }

    fn require_interaction(&self) -> bool {
        // ensure entire matrix is computed
        false
    }

    fn init_dims(&mut self, dim_a: Dimension, dim_b: Dimension) {
        self.im.init(dim_a, dim_b);
    }

    fn update_dimension(&mut self, loc_a: Location, loc_b: Location, dimension: Dimension) {
        self.im
            .update_dimension_with(loc_a, loc_b, dimension, |_| false, |_| false);
    }

    fn finish(&mut self) {
        self.im.finish_with(|_| false);
    }

    fn is_known(&self) -> bool {
        self.im.is_known()
    }

    fn value(&self) -> bool {
        self.im.value()
    }
}

impl fmt::Display for RelateMatrixPredicate {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: {}", self.name(), self.im.int_matrix())
    }
}

// ============================================================================
// IMPatternMatcher
// ============================================================================

/// Predicate that matches a custom 9-character DE-9IM pattern with short-circuiting
/// (`geos::operation::relateng::IMPatternMatcher`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IMPatternMatcher {
    im: IMPredicate,
    im_pattern: String,
    pattern_matrix: IntersectionMatrix,
}

impl IMPatternMatcher {
    /// Creates a new `IMPatternMatcher` for the given 9-character DE-9IM pattern.
    ///
    /// Returns `Err(GeosError::IllegalArgument)` if the pattern does not have length 9 or
    /// contains invalid DE-9IM symbols.
    pub fn new(im_pattern: impl Into<String>) -> GeosResult<Self> {
        let im_pattern = im_pattern.into();
        if im_pattern.chars().count() != 9 {
            return Err(GeosError::illegal_argument(format!(
                "Should be length 9, is [{im_pattern}] instead"
            )));
        }
        let pattern_matrix = IntersectionMatrix::parse(&im_pattern)?;
        Ok(Self {
            im: IMPredicate::new(),
            im_pattern,
            pattern_matrix,
        })
    }

    /// Returns the DE-9IM pattern string being matched.
    #[inline]
    pub fn pattern(&self) -> &str {
        &self.im_pattern
    }

    /// Returns the underlying [`IMPredicate`] state.
    #[inline]
    pub const fn inner(&self) -> &IMPredicate {
        &self.im
    }

    #[inline]
    const fn is_interaction(im_dim: Dimension) -> bool {
        matches!(im_dim, Dimension::True) || im_dim.as_i32() >= Dimension::P.as_i32()
    }

    #[inline]
    const fn require_interaction_matrix(im: &IntersectionMatrix) -> bool {
        Self::is_interaction(im.get(Location::Interior, Location::Interior))
            || Self::is_interaction(im.get(Location::Interior, Location::Boundary))
            || Self::is_interaction(im.get(Location::Boundary, Location::Interior))
            || Self::is_interaction(im.get(Location::Boundary, Location::Boundary))
    }

    fn is_determined_for(pattern_matrix: &IntersectionMatrix, im: &IMPredicate) -> bool {
        // Matrix entries only increase in dimension as topology is computed.
        // The predicate can be short-circuited (as false) if any computed entry
        // is greater than the mask value.
        for i in Location::ALL {
            for j in Location::ALL {
                let pattern_entry = pattern_matrix.get(i, j);
                if pattern_entry == Dimension::DontCare {
                    continue;
                }

                let matrix_val = im.get_dimension(i, j);

                // mask entry TRUE requires a known matrix entry
                if pattern_entry == Dimension::True {
                    if matrix_val.as_i32() < 0 {
                        return false;
                    }
                }
                // result is known (false) if matrix entry has exceeded mask
                else if matrix_val > pattern_entry {
                    return true;
                }
            }
        }
        false
    }

    /// Tests whether the current matrix state determines the pattern match result.
    pub fn is_determined(&self) -> bool {
        Self::is_determined_for(&self.pattern_matrix, &self.im)
    }

    /// Evaluates whether the current matrix matches the pattern.
    pub fn value_im(&self) -> bool {
        self.im
            .int_matrix()
            .matches(&self.im_pattern)
            .unwrap_or(false)
    }
}

impl TopologyPredicate for IMPatternMatcher {
    fn name(&self) -> &'static str {
        "IMPattern"
    }

    fn require_interaction(&self) -> bool {
        Self::require_interaction_matrix(&self.pattern_matrix)
    }

    fn init_dims(&mut self, dim_a: Dimension, dim_b: Dimension) {
        self.im.init(dim_a, dim_b);
    }

    fn init_envelopes(&mut self, env_a: &Envelope, env_b: &Envelope) {
        // if pattern specifies any non-E/non-E interaction, envelopes must not be disjoint
        let requires_interaction = Self::require_interaction_matrix(&self.pattern_matrix);
        let is_disjoint = env_a.disjoint(env_b);
        self.im
            .set_value_if(false, requires_interaction && is_disjoint);
    }

    fn update_dimension(&mut self, loc_a: Location, loc_b: Location, dimension: Dimension) {
        let pattern_matrix = self.pattern_matrix;
        let im_pattern = &self.im_pattern;
        self.im.update_dimension_with(
            loc_a,
            loc_b,
            dimension,
            |im| Self::is_determined_for(&pattern_matrix, im),
            |im| im.int_matrix().matches(im_pattern).unwrap_or(false),
        );
    }

    fn finish(&mut self) {
        let im_pattern = &self.im_pattern;
        self.im
            .finish_with(|im| im.int_matrix().matches(im_pattern).unwrap_or(false));
    }

    fn is_known(&self) -> bool {
        self.im.is_known()
    }

    fn value(&self) -> bool {
        self.im.value()
    }
}

impl fmt::Display for IMPatternMatcher {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}({})", self.name(), self.im_pattern)
    }
}

// ============================================================================
// Named RelatePredicate implementations
// ============================================================================

/// Predicate determining whether two geometries intersect
/// (`RelatePredicate::IntersectsPredicate`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct IntersectsPredicate {
    basic: BasicPredicate,
}

impl IntersectsPredicate {
    /// Creates a new `IntersectsPredicate`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            basic: BasicPredicate::new(),
        }
    }
}

impl TopologyPredicate for IntersectsPredicate {
    fn name(&self) -> &'static str {
        "intersects"
    }

    fn require_self_noding(&self) -> bool {
        // self-noding is not required to check for a simple interaction
        false
    }

    fn require_exterior_check(&self, _is_source_a: bool) -> bool {
        // intersects only requires testing interaction
        false
    }

    fn init_envelopes(&mut self, env_a: &Envelope, env_b: &Envelope) {
        self.basic.require(env_a.intersects(env_b));
    }

    fn update_dimension(&mut self, loc_a: Location, loc_b: Location, _dimension: Dimension) {
        self.basic
            .set_value_if(true, BasicPredicate::is_intersection(loc_a, loc_b));
    }

    fn finish(&mut self) {
        // if no intersecting locations were found
        self.basic.set_value(false);
    }

    fn is_known(&self) -> bool {
        self.basic.is_known()
    }

    fn value(&self) -> bool {
        self.basic.value()
    }
}

impl fmt::Display for IntersectsPredicate {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// Predicate determining whether two geometries are disjoint
/// (`RelatePredicate::DisjointPredicate`).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct DisjointPredicate {
    basic: BasicPredicate,
}

impl DisjointPredicate {
    /// Creates a new `DisjointPredicate`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            basic: BasicPredicate::new(),
        }
    }
}

impl TopologyPredicate for DisjointPredicate {
    fn name(&self) -> &'static str {
        "disjoint"
    }

    fn require_self_noding(&self) -> bool {
        // self-noding is not required to check for a simple interaction
        false
    }

    fn require_interaction(&self) -> bool {
        // disjoint is true when envelopes are disjoint
        false
    }

    fn require_exterior_check(&self, _is_source_a: bool) -> bool {
        // disjoint only requires testing interaction
        false
    }

    fn init_envelopes(&mut self, env_a: &Envelope, env_b: &Envelope) {
        self.basic.set_value_if(true, env_a.disjoint(env_b));
    }

    fn update_dimension(&mut self, loc_a: Location, loc_b: Location, _dimension: Dimension) {
        self.basic
            .set_value_if(false, BasicPredicate::is_intersection(loc_a, loc_b));
    }

    fn finish(&mut self) {
        // if no intersecting locations were found
        self.basic.set_value(true);
    }

    fn is_known(&self) -> bool {
        self.basic.is_known()
    }

    fn value(&self) -> bool {
        self.basic.value()
    }
}

impl fmt::Display for DisjointPredicate {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// Predicate determining whether geometry A contains geometry B (`T*****FF*`)
/// (`RelatePredicate::ContainsPredicate`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ContainsPredicate {
    im: IMPredicate,
}

impl ContainsPredicate {
    /// Creates a new `ContainsPredicate`.
    #[inline]
    pub fn new() -> Self {
        Self {
            im: IMPredicate::new(),
        }
    }

    /// Returns the underlying [`IMPredicate`] state.
    #[inline]
    pub const fn inner(&self) -> &IMPredicate {
        &self.im
    }
}

impl Default for ContainsPredicate {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl TopologyPredicate for ContainsPredicate {
    fn name(&self) -> &'static str {
        "contains"
    }

    fn require_covers(&self, is_source_a: bool) -> bool {
        is_source_a == GEOM_A
    }

    fn require_exterior_check(&self, is_source_a: bool) -> bool {
        // only need to check B against Exterior of A
        is_source_a == GEOM_B
    }

    fn init_dims(&mut self, dim_a: Dimension, dim_b: Dimension) {
        self.im.init(dim_a, dim_b);
        self.im
            .require(IMPredicate::is_dims_compatible_with_covers(dim_a, dim_b));
    }

    fn init_envelopes(&mut self, env_a: &Envelope, env_b: &Envelope) {
        self.im.require_covers(env_a, env_b);
    }

    fn update_dimension(&mut self, loc_a: Location, loc_b: Location, dimension: Dimension) {
        self.im.update_dimension_with(
            loc_a,
            loc_b,
            dimension,
            |im| im.intersects_exterior_of(GEOM_A),
            |im| im.int_matrix().is_contains(),
        );
    }

    fn finish(&mut self) {
        self.im.finish_with(|im| im.int_matrix().is_contains());
    }

    fn is_known(&self) -> bool {
        self.im.is_known()
    }

    fn value(&self) -> bool {
        self.im.value()
    }
}

impl fmt::Display for ContainsPredicate {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: {}", self.name(), self.im.int_matrix())
    }
}

/// Predicate determining whether geometry A is within geometry B (`T*F**F***`)
/// (`RelatePredicate::WithinPredicate`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct WithinPredicate {
    im: IMPredicate,
}

impl WithinPredicate {
    /// Creates a new `WithinPredicate`.
    #[inline]
    pub fn new() -> Self {
        Self {
            im: IMPredicate::new(),
        }
    }

    /// Returns the underlying [`IMPredicate`] state.
    #[inline]
    pub const fn inner(&self) -> &IMPredicate {
        &self.im
    }
}

impl Default for WithinPredicate {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl TopologyPredicate for WithinPredicate {
    fn name(&self) -> &'static str {
        "within"
    }

    fn require_covers(&self, is_source_a: bool) -> bool {
        is_source_a == GEOM_B
    }

    fn require_exterior_check(&self, is_source_a: bool) -> bool {
        // only need to check A against Exterior of B
        is_source_a == GEOM_A
    }

    fn init_dims(&mut self, dim_a: Dimension, dim_b: Dimension) {
        self.im.init(dim_a, dim_b);
        self.im
            .require(IMPredicate::is_dims_compatible_with_covers(dim_b, dim_a));
    }

    fn init_envelopes(&mut self, env_a: &Envelope, env_b: &Envelope) {
        self.im.require_covers(env_b, env_a);
    }

    fn update_dimension(&mut self, loc_a: Location, loc_b: Location, dimension: Dimension) {
        self.im.update_dimension_with(
            loc_a,
            loc_b,
            dimension,
            |im| im.intersects_exterior_of(GEOM_B),
            |im| im.int_matrix().is_within(),
        );
    }

    fn finish(&mut self) {
        self.im.finish_with(|im| im.int_matrix().is_within());
    }

    fn is_known(&self) -> bool {
        self.im.is_known()
    }

    fn value(&self) -> bool {
        self.im.value()
    }
}

impl fmt::Display for WithinPredicate {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: {}", self.name(), self.im.int_matrix())
    }
}

/// Predicate determining whether geometry A covers geometry B
/// (`RelatePredicate::CoversPredicate`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CoversPredicate {
    im: IMPredicate,
}

impl CoversPredicate {
    /// Creates a new `CoversPredicate`.
    #[inline]
    pub fn new() -> Self {
        Self {
            im: IMPredicate::new(),
        }
    }

    /// Returns the underlying [`IMPredicate`] state.
    #[inline]
    pub const fn inner(&self) -> &IMPredicate {
        &self.im
    }
}

impl Default for CoversPredicate {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl TopologyPredicate for CoversPredicate {
    fn name(&self) -> &'static str {
        "covers"
    }

    fn require_covers(&self, is_source_a: bool) -> bool {
        is_source_a == GEOM_A
    }

    fn require_exterior_check(&self, is_source_a: bool) -> bool {
        // only need to check B against Exterior of A
        is_source_a == GEOM_B
    }

    fn init_dims(&mut self, dim_a: Dimension, dim_b: Dimension) {
        self.im.init(dim_a, dim_b);
        self.im
            .require(IMPredicate::is_dims_compatible_with_covers(dim_a, dim_b));
    }

    fn init_envelopes(&mut self, env_a: &Envelope, env_b: &Envelope) {
        self.im.require_covers(env_a, env_b);
    }

    fn update_dimension(&mut self, loc_a: Location, loc_b: Location, dimension: Dimension) {
        self.im.update_dimension_with(
            loc_a,
            loc_b,
            dimension,
            |im| im.intersects_exterior_of(GEOM_A),
            |im| im.int_matrix().is_covers(),
        );
    }

    fn finish(&mut self) {
        self.im.finish_with(|im| im.int_matrix().is_covers());
    }

    fn is_known(&self) -> bool {
        self.im.is_known()
    }

    fn value(&self) -> bool {
        self.im.value()
    }
}

impl fmt::Display for CoversPredicate {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: {}", self.name(), self.im.int_matrix())
    }
}

/// Predicate determining whether geometry A is covered by geometry B
/// (`RelatePredicate::CoveredByPredicate`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CoveredByPredicate {
    im: IMPredicate,
}

impl CoveredByPredicate {
    /// Creates a new `CoveredByPredicate`.
    #[inline]
    pub fn new() -> Self {
        Self {
            im: IMPredicate::new(),
        }
    }

    /// Returns the underlying [`IMPredicate`] state.
    #[inline]
    pub const fn inner(&self) -> &IMPredicate {
        &self.im
    }
}

impl Default for CoveredByPredicate {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl TopologyPredicate for CoveredByPredicate {
    fn name(&self) -> &'static str {
        "coveredBy"
    }

    fn require_covers(&self, is_source_a: bool) -> bool {
        is_source_a == GEOM_B
    }

    fn require_exterior_check(&self, is_source_a: bool) -> bool {
        // only need to check A against Exterior of B
        is_source_a == GEOM_A
    }

    fn init_dims(&mut self, dim_a: Dimension, dim_b: Dimension) {
        self.im.init(dim_a, dim_b);
        self.im
            .require(IMPredicate::is_dims_compatible_with_covers(dim_b, dim_a));
    }

    fn init_envelopes(&mut self, env_a: &Envelope, env_b: &Envelope) {
        self.im.require_covers(env_b, env_a);
    }

    fn update_dimension(&mut self, loc_a: Location, loc_b: Location, dimension: Dimension) {
        self.im.update_dimension_with(
            loc_a,
            loc_b,
            dimension,
            |im| im.intersects_exterior_of(GEOM_B),
            |im| im.int_matrix().is_covered_by(),
        );
    }

    fn finish(&mut self) {
        self.im.finish_with(|im| im.int_matrix().is_covered_by());
    }

    fn is_known(&self) -> bool {
        self.im.is_known()
    }

    fn value(&self) -> bool {
        self.im.value()
    }
}

impl fmt::Display for CoveredByPredicate {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: {}", self.name(), self.im.int_matrix())
    }
}

/// Predicate determining whether two geometries cross
/// (`RelatePredicate::CrossesPredicate`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CrossesPredicate {
    im: IMPredicate,
}

impl CrossesPredicate {
    /// Creates a new `CrossesPredicate`.
    #[inline]
    pub fn new() -> Self {
        Self {
            im: IMPredicate::new(),
        }
    }

    /// Returns the underlying [`IMPredicate`] state.
    #[inline]
    pub const fn inner(&self) -> &IMPredicate {
        &self.im
    }

    fn is_determined_im(im: &IMPredicate) -> bool {
        let dim_a = im.dim_a();
        let dim_b = im.dim_b();
        if dim_a == Dimension::L && dim_b == Dimension::L {
            // L/L crossing interaction can only be dim = P
            if im.get_dimension(Location::Interior, Location::Interior) > Dimension::P {
                return true;
            }
        } else if dim_a < dim_b {
            if im.is_intersects(Location::Interior, Location::Interior)
                && im.is_intersects(Location::Interior, Location::Exterior)
            {
                return true;
            }
        } else if dim_a > dim_b
            && im.is_intersects(Location::Interior, Location::Interior)
            && im.is_intersects(Location::Exterior, Location::Interior)
        {
            return true;
        }
        false
    }
}

impl Default for CrossesPredicate {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl TopologyPredicate for CrossesPredicate {
    fn name(&self) -> &'static str {
        "crosses"
    }

    fn init_dims(&mut self, dim_a: Dimension, dim_b: Dimension) {
        self.im.init(dim_a, dim_b);
        let is_both_points_or_areas = (dim_a == Dimension::P && dim_b == Dimension::P)
            || (dim_a == Dimension::A && dim_b == Dimension::A);
        self.im.require(!is_both_points_or_areas);
    }

    fn update_dimension(&mut self, loc_a: Location, loc_b: Location, dimension: Dimension) {
        self.im
            .update_dimension_with(loc_a, loc_b, dimension, Self::is_determined_im, |im| {
                im.int_matrix().is_crosses(im.dim_a(), im.dim_b())
            });
    }

    fn finish(&mut self) {
        self.im
            .finish_with(|im| im.int_matrix().is_crosses(im.dim_a(), im.dim_b()));
    }

    fn is_known(&self) -> bool {
        self.im.is_known()
    }

    fn value(&self) -> bool {
        self.im.value()
    }
}

impl fmt::Display for CrossesPredicate {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: {}", self.name(), self.im.int_matrix())
    }
}

/// Predicate determining whether two geometries are topologically equal (`T*F**FFF*`)
/// (`RelatePredicate::EqualsTopoPredicate`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EqualsTopoPredicate {
    im: IMPredicate,
}

impl EqualsTopoPredicate {
    /// Creates a new `EqualsTopoPredicate`.
    #[inline]
    pub fn new() -> Self {
        Self {
            im: IMPredicate::new(),
        }
    }

    /// Returns the underlying [`IMPredicate`] state.
    #[inline]
    pub const fn inner(&self) -> &IMPredicate {
        &self.im
    }

    #[inline]
    const fn is_determined_im(im: &IMPredicate) -> bool {
        im.is_intersects(Location::Interior, Location::Exterior)
            || im.is_intersects(Location::Boundary, Location::Exterior)
            || im.is_intersects(Location::Exterior, Location::Interior)
            || im.is_intersects(Location::Exterior, Location::Boundary)
    }
}

impl Default for EqualsTopoPredicate {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl TopologyPredicate for EqualsTopoPredicate {
    fn name(&self) -> &'static str {
        "equals"
    }

    fn require_interaction(&self) -> bool {
        // allow EMPTY = EMPTY
        false
    }

    fn init_dims(&mut self, dim_a: Dimension, dim_b: Dimension) {
        self.im.init(dim_a, dim_b);
        // don't require equal dims, because EMPTY = EMPTY for all dims
    }

    fn init_envelopes(&mut self, env_a: &Envelope, env_b: &Envelope) {
        // handle EMPTY = EMPTY cases
        self.im
            .set_value_if(true, env_a.is_null() && env_b.is_null());
        self.im.require(env_a == env_b);
    }

    fn update_dimension(&mut self, loc_a: Location, loc_b: Location, dimension: Dimension) {
        self.im
            .update_dimension_with(loc_a, loc_b, dimension, Self::is_determined_im, |im| {
                im.int_matrix().is_equals(im.dim_a(), im.dim_b())
            });
    }

    fn finish(&mut self) {
        self.im
            .finish_with(|im| im.int_matrix().is_equals(im.dim_a(), im.dim_b()));
    }

    fn is_known(&self) -> bool {
        self.im.is_known()
    }

    fn value(&self) -> bool {
        self.im.value()
    }
}

impl fmt::Display for EqualsTopoPredicate {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: {}", self.name(), self.im.int_matrix())
    }
}

/// Predicate determining whether two geometries overlap
/// (`RelatePredicate::OverlapsPredicate`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OverlapsPredicate {
    im: IMPredicate,
}

impl OverlapsPredicate {
    /// Creates a new `OverlapsPredicate`.
    #[inline]
    pub fn new() -> Self {
        Self {
            im: IMPredicate::new(),
        }
    }

    /// Returns the underlying [`IMPredicate`] state.
    #[inline]
    pub const fn inner(&self) -> &IMPredicate {
        &self.im
    }

    fn is_determined_im(im: &IMPredicate) -> bool {
        let dim_a = im.dim_a();
        if (dim_a == Dimension::A || dim_a == Dimension::P)
            && im.is_intersects(Location::Interior, Location::Interior)
            && im.is_intersects(Location::Interior, Location::Exterior)
            && im.is_intersects(Location::Exterior, Location::Interior)
        {
            return true;
        }
        if dim_a == Dimension::L
            && im.is_dimension(Location::Interior, Location::Interior, Dimension::L)
            && im.is_intersects(Location::Interior, Location::Exterior)
            && im.is_intersects(Location::Exterior, Location::Interior)
        {
            return true;
        }
        false
    }
}

impl Default for OverlapsPredicate {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl TopologyPredicate for OverlapsPredicate {
    fn name(&self) -> &'static str {
        "overlaps"
    }

    fn init_dims(&mut self, dim_a: Dimension, dim_b: Dimension) {
        self.im.init(dim_a, dim_b);
        self.im.require(dim_a == dim_b);
    }

    fn update_dimension(&mut self, loc_a: Location, loc_b: Location, dimension: Dimension) {
        self.im
            .update_dimension_with(loc_a, loc_b, dimension, Self::is_determined_im, |im| {
                im.int_matrix().is_overlaps(im.dim_a(), im.dim_b())
            });
    }

    fn finish(&mut self) {
        self.im
            .finish_with(|im| im.int_matrix().is_overlaps(im.dim_a(), im.dim_b()));
    }

    fn is_known(&self) -> bool {
        self.im.is_known()
    }

    fn value(&self) -> bool {
        self.im.value()
    }
}

impl fmt::Display for OverlapsPredicate {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: {}", self.name(), self.im.int_matrix())
    }
}

/// Predicate determining whether two geometries touch
/// (`RelatePredicate::TouchesPredicate`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TouchesPredicate {
    im: IMPredicate,
}

impl TouchesPredicate {
    /// Creates a new `TouchesPredicate`.
    #[inline]
    pub fn new() -> Self {
        Self {
            im: IMPredicate::new(),
        }
    }

    /// Returns the underlying [`IMPredicate`] state.
    #[inline]
    pub const fn inner(&self) -> &IMPredicate {
        &self.im
    }
}

impl Default for TouchesPredicate {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl TopologyPredicate for TouchesPredicate {
    fn name(&self) -> &'static str {
        "touches"
    }

    fn init_dims(&mut self, dim_a: Dimension, dim_b: Dimension) {
        self.im.init(dim_a, dim_b);
        let is_both_points = dim_a == Dimension::P && dim_b == Dimension::P;
        self.im.require(!is_both_points);
    }

    fn update_dimension(&mut self, loc_a: Location, loc_b: Location, dimension: Dimension) {
        self.im.update_dimension_with(
            loc_a,
            loc_b,
            dimension,
            |im| im.is_intersects(Location::Interior, Location::Interior),
            |im| im.int_matrix().is_touches(im.dim_a(), im.dim_b()),
        );
    }

    fn finish(&mut self) {
        self.im
            .finish_with(|im| im.int_matrix().is_touches(im.dim_a(), im.dim_b()));
    }

    fn is_known(&self) -> bool {
        self.im.is_known()
    }

    fn value(&self) -> bool {
        self.im.value()
    }
}

impl fmt::Display for TouchesPredicate {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: {}", self.name(), self.im.int_matrix())
    }
}

// ============================================================================
// RelatePredicate factory
// ============================================================================

/// Factory constructors for standard `RelateNG` topological predicates
/// (`geos::operation::relateng::RelatePredicate`).
pub struct RelatePredicate;

impl RelatePredicate {
    /// Creates an [`IntersectsPredicate`].
    #[inline]
    pub const fn intersects() -> IntersectsPredicate {
        IntersectsPredicate::new()
    }

    /// Creates a [`DisjointPredicate`].
    #[inline]
    pub const fn disjoint() -> DisjointPredicate {
        DisjointPredicate::new()
    }

    /// Creates a [`ContainsPredicate`].
    #[inline]
    pub fn contains() -> ContainsPredicate {
        ContainsPredicate::new()
    }

    /// Creates a [`WithinPredicate`].
    #[inline]
    pub fn within() -> WithinPredicate {
        WithinPredicate::new()
    }

    /// Creates a [`CoversPredicate`].
    #[inline]
    pub fn covers() -> CoversPredicate {
        CoversPredicate::new()
    }

    /// Creates a [`CoveredByPredicate`].
    #[inline]
    pub fn covered_by() -> CoveredByPredicate {
        CoveredByPredicate::new()
    }

    /// Creates a [`CrossesPredicate`].
    #[inline]
    pub fn crosses() -> CrossesPredicate {
        CrossesPredicate::new()
    }

    /// Creates an [`EqualsTopoPredicate`].
    #[inline]
    pub fn equals_topo() -> EqualsTopoPredicate {
        EqualsTopoPredicate::new()
    }

    /// Creates an [`OverlapsPredicate`].
    #[inline]
    pub fn overlaps() -> OverlapsPredicate {
        OverlapsPredicate::new()
    }

    /// Creates a [`TouchesPredicate`].
    #[inline]
    pub fn touches() -> TouchesPredicate {
        TouchesPredicate::new()
    }

    /// Creates a predicate matching the given 9-character DE-9IM pattern.
    #[inline]
    pub fn matches(im_pattern: impl Into<String>) -> GeosResult<IMPatternMatcher> {
        IMPatternMatcher::new(im_pattern)
    }

    /// Creates a [`RelateMatrixPredicate`] to compute the full DE-9IM matrix.
    #[inline]
    pub fn relate_matrix() -> RelateMatrixPredicate {
        RelateMatrixPredicate::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn basic_predicate_state_transitions() {
        let mut bp = BasicPredicate::new();
        assert!(!bp.is_known());
        assert!(!bp.value());

        bp.set_value_if(true, false);
        assert!(!bp.is_known());

        bp.set_value(true);
        assert!(bp.is_known());
        assert!(bp.value());

        // Subsequent updates must not overwrite a known value
        bp.set_value(false);
        assert!(bp.value());
        bp.require(false);
        assert!(bp.value());

        assert!(BasicPredicate::is_intersection(
            Location::Interior,
            Location::Interior
        ));
        assert!(BasicPredicate::is_intersection(
            Location::Boundary,
            Location::Interior
        ));
        assert!(!BasicPredicate::is_intersection(
            Location::Exterior,
            Location::Interior
        ));
        assert!(!BasicPredicate::is_intersection(
            Location::Interior,
            Location::Exterior
        ));
    }

    #[test]
    fn intersects_and_disjoint_short_circuit() {
        let env_a = Envelope::from_xy(0.0, 10.0, 0.0, 10.0);
        let env_b = Envelope::from_xy(20.0, 30.0, 0.0, 10.0);
        let env_c = Envelope::from_xy(5.0, 15.0, 0.0, 10.0);

        let mut inter = RelatePredicate::intersects();
        assert_eq!(inter.name(), "intersects");
        assert!(!inter.require_self_noding());
        assert!(inter.require_interaction());
        assert!(!inter.require_exterior_check(GEOM_A));
        assert!(!inter.require_exterior_check(GEOM_B));
        inter.init_envelopes(&env_a, &env_b);
        assert!(inter.is_known());
        assert!(!inter.value());

        let mut inter2 = RelatePredicate::intersects();
        inter2.init_envelopes(&env_a, &env_c);
        assert!(!inter2.is_known());
        inter2.update_dimension(Location::Exterior, Location::Interior, Dimension::A);
        assert!(!inter2.is_known());
        inter2.update_dimension(Location::Boundary, Location::Boundary, Dimension::P);
        assert!(inter2.is_known());
        assert!(inter2.value());
        inter2.finish();
        assert!(inter2.value());

        let mut inter_none = RelatePredicate::intersects();
        inter_none.init_envelopes(&env_a, &env_c);
        inter_none.finish();
        assert!(inter_none.is_known());
        assert!(!inter_none.value());

        let mut disj = RelatePredicate::disjoint();
        assert_eq!(disj.name(), "disjoint");
        assert!(!disj.require_self_noding());
        assert!(!disj.require_interaction());
        assert!(!disj.require_exterior_check(GEOM_A));
        disj.init_envelopes(&env_a, &env_b);
        assert!(disj.is_known());
        assert!(disj.value());

        let mut disj2 = RelatePredicate::disjoint();
        disj2.init_envelopes(&env_a, &env_c);
        assert!(!disj2.is_known());
        disj2.update_dimension(Location::Interior, Location::Boundary, Dimension::P);
        assert!(disj2.is_known());
        assert!(!disj2.value());
    }

    #[test]
    fn contains_within_covers_covered_by_semantics() {
        assert!(IMPredicate::is_dims_compatible_with_covers(
            Dimension::P,
            Dimension::L
        ));
        assert!(!IMPredicate::is_dims_compatible_with_covers(
            Dimension::P,
            Dimension::A
        ));
        assert!(IMPredicate::is_dims_compatible_with_covers(
            Dimension::A,
            Dimension::L
        ));

        let big = Envelope::from_xy(0.0, 10.0, 0.0, 10.0);
        let small = Envelope::from_xy(2.0, 8.0, 2.0, 8.0);

        // Contains: A must cover B; B intersecting Ext(A) short-circuits false
        let mut c = RelatePredicate::contains();
        assert!(c.require_covers(GEOM_A));
        assert!(!c.require_covers(GEOM_B));
        assert!(!c.require_exterior_check(GEOM_A));
        assert!(c.require_exterior_check(GEOM_B));
        c.init_dims(Dimension::A, Dimension::L);
        c.init_envelopes(&big, &small);
        assert!(!c.is_known());
        c.update_dimension(Location::Exterior, Location::Interior, Dimension::L);
        assert!(c.is_known());
        assert!(!c.value());

        // Contains fails fast on incompatible dimensions (L cannot contain A)
        let mut c_dim = RelatePredicate::contains();
        c_dim.init_dims(Dimension::L, Dimension::A);
        assert!(c_dim.is_known());
        assert!(!c_dim.value());

        // Covers vs Contains when only boundary/boundary interacts
        let mut cov = RelatePredicate::covers();
        let mut cont = RelatePredicate::contains();
        cov.init_dims(Dimension::A, Dimension::L);
        cont.init_dims(Dimension::A, Dimension::L);
        cov.update_dimension(Location::Boundary, Location::Interior, Dimension::L);
        cont.update_dimension(Location::Boundary, Location::Interior, Dimension::L);
        cov.finish();
        cont.finish();
        assert!(cov.value());
        assert!(!cont.value());

        // Within & CoveredBy are exact converses
        let mut w = RelatePredicate::within();
        assert!(!w.require_covers(GEOM_A));
        assert!(w.require_covers(GEOM_B));
        assert!(w.require_exterior_check(GEOM_A));
        assert!(!w.require_exterior_check(GEOM_B));
        w.init_dims(Dimension::L, Dimension::A);
        w.init_envelopes(&small, &big);
        assert!(!w.is_known());
        w.update_dimension(Location::Interior, Location::Exterior, Dimension::P);
        assert!(w.is_known());
        assert!(!w.value());

        let mut cb = RelatePredicate::covered_by();
        cb.init_dims(Dimension::L, Dimension::A);
        cb.init_envelopes(&small, &big);
        cb.update_dimension(Location::Interior, Location::Boundary, Dimension::L);
        cb.finish();
        assert!(cb.value());
    }

    #[test]
    fn crosses_overlaps_touches_equals_short_circuits() {
        // Crosses: P/P and A/A short-circuit false on init_dims
        let mut cr_pp = RelatePredicate::crosses();
        cr_pp.init_dims(Dimension::P, Dimension::P);
        assert!(cr_pp.is_known() && !cr_pp.value());

        let mut cr_aa = RelatePredicate::crosses();
        cr_aa.init_dims(Dimension::A, Dimension::A);
        assert!(cr_aa.is_known() && !cr_aa.value());

        // Crosses L/L short-circuits false when I/I becomes L
        let mut cr_ll = RelatePredicate::crosses();
        cr_ll.init_dims(Dimension::L, Dimension::L);
        cr_ll.update_dimension(Location::Interior, Location::Interior, Dimension::P);
        assert!(!cr_ll.is_known());
        cr_ll.update_dimension(Location::Interior, Location::Interior, Dimension::L);
        assert!(cr_ll.is_known() && !cr_ll.value());

        // Crosses L/A short-circuits true once I/I and I/E both intersect
        let mut cr_la = RelatePredicate::crosses();
        cr_la.init_dims(Dimension::L, Dimension::A);
        cr_la.update_dimension(Location::Interior, Location::Interior, Dimension::L);
        assert!(!cr_la.is_known());
        cr_la.update_dimension(Location::Interior, Location::Exterior, Dimension::L);
        assert!(cr_la.is_known() && cr_la.value());

        // Overlaps: different dims short-circuit false
        let mut ov_diff = RelatePredicate::overlaps();
        ov_diff.init_dims(Dimension::L, Dimension::A);
        assert!(ov_diff.is_known() && !ov_diff.value());

        // Overlaps L/L short-circuits true when I/I=L, I/E>=0, E/I>=0
        let mut ov_ll = RelatePredicate::overlaps();
        ov_ll.init_dims(Dimension::L, Dimension::L);
        ov_ll.update_dimension(Location::Interior, Location::Interior, Dimension::P);
        ov_ll.update_dimension(Location::Interior, Location::Exterior, Dimension::L);
        ov_ll.update_dimension(Location::Exterior, Location::Interior, Dimension::L);
        assert!(!ov_ll.is_known());
        ov_ll.update_dimension(Location::Interior, Location::Interior, Dimension::L);
        assert!(ov_ll.is_known() && ov_ll.value());

        // Touches: P/P fails fast; I/I intersection short-circuits false
        let mut t_pp = RelatePredicate::touches();
        t_pp.init_dims(Dimension::P, Dimension::P);
        assert!(t_pp.is_known() && !t_pp.value());

        let mut t_aa = RelatePredicate::touches();
        t_aa.init_dims(Dimension::A, Dimension::A);
        t_aa.update_dimension(Location::Boundary, Location::Boundary, Dimension::L);
        assert!(!t_aa.is_known());
        t_aa.update_dimension(Location::Interior, Location::Interior, Dimension::A);
        assert!(t_aa.is_known() && !t_aa.value());

        // EqualsTopo: EMPTY == EMPTY returns true even with differing dims
        let mut eq_empty = RelatePredicate::equals_topo();
        assert!(!eq_empty.require_interaction());
        eq_empty.init_dims(Dimension::P, Dimension::A);
        eq_empty.init_envelopes(&Envelope::NULL, &Envelope::NULL);
        assert!(eq_empty.is_known() && eq_empty.value());

        // EqualsTopo: unequal envelopes short-circuit false
        let mut eq_env = RelatePredicate::equals_topo();
        eq_env.init_dims(Dimension::A, Dimension::A);
        eq_env.init_envelopes(
            &Envelope::from_xy(0.0, 1.0, 0.0, 1.0),
            &Envelope::from_xy(0.0, 2.0, 0.0, 1.0),
        );
        assert!(eq_env.is_known() && !eq_env.value());

        // EqualsTopo: exterior intersection short-circuits false
        let mut eq_ext = RelatePredicate::equals_topo();
        let unit = Envelope::from_xy(0.0, 1.0, 0.0, 1.0);
        eq_ext.init_dims(Dimension::A, Dimension::A);
        eq_ext.init_envelopes(&unit, &unit);
        assert!(!eq_ext.is_known());
        eq_ext.update_dimension(Location::Interior, Location::Exterior, Dimension::A);
        assert!(eq_ext.is_known() && !eq_ext.value());
    }

    #[test]
    fn pattern_matcher_and_relate_matrix() {
        assert!(RelatePredicate::matches("SHORT").is_err());
        assert!(RelatePredicate::matches("T*X******").is_err());

        let mut adj = RelatePredicate::matches(IntersectionMatrixPattern::ADJACENT).unwrap();
        assert!(adj.require_interaction());
        assert_eq!(adj.to_string(), "IMPattern(F***1****)");
        // Exceeding F at I/I immediately short-circuits false
        adj.update_dimension(Location::Interior, Location::Interior, Dimension::P);
        assert!(adj.is_known());
        assert!(!adj.value());

        let mut cp =
            RelatePredicate::matches(IntersectionMatrixPattern::CONTAINS_PROPERLY).unwrap();
        assert!(cp.require_interaction());
        // Disjoint envelopes short-circuit false
        cp.init_envelopes(
            &Envelope::from_xy(0.0, 1.0, 0.0, 1.0),
            &Envelope::from_xy(5.0, 6.0, 5.0, 6.0),
        );
        assert!(cp.is_known() && !cp.value());

        // Pattern with only F/don't-care in non-E/non-E does not require interaction
        let disj_pat = RelatePredicate::matches("FF*FF****").unwrap();
        assert!(!disj_pat.require_interaction());

        // RelateMatrixPredicate collects full matrix without short-circuiting
        let mut rm = RelatePredicate::relate_matrix();
        assert!(!rm.require_interaction());
        assert_eq!(rm.get_im().to_string(), "FFFFFFFF2");
        rm.update_dimension(Location::Interior, Location::Interior, Dimension::A);
        rm.update_dimension(Location::Interior, Location::Interior, Dimension::P); // ignored (smaller)
        assert!(!rm.is_known());
        rm.finish();
        assert!(rm.is_known());
        assert!(!rm.value());
        assert_eq!(rm.get_im().to_string(), "2FFFFFFF2");
    }
}
