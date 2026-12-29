//! Geometry union operations (`geos::operation::geounion`) matching GEOS 3.15.1:
//! - [`UnionStrategy`] (`include/geos/operation/union/UnionStrategy.h`,
//!   `src/operation/union/UnionStrategy.cpp`)
//! - [`ClassicUnionStrategy`] & [`CascadedPolygonUnion`]
//!   (`include/geos/operation/union/CascadedPolygonUnion.h`,
//!   `src/operation/union/CascadedPolygonUnion.cpp`)
//! - [`OverlapUnion`] (`include/geos/operation/union/OverlapUnion.h`,
//!   `src/operation/union/OverlapUnion.cpp`)
//! - [`PointGeometryUnion`], [`UnaryUnionOp`], and [`DisjointSubsetUnion`]
//!   (`PointGeometryUnion.h/.cpp`, `UnaryUnionOp.h/.cpp`, `DisjointSubsetUnion.h`)
//! - [`CoverageUnion`] (`include/geos/operation/union/CoverageUnion.h`,
//!   `src/operation/union/CoverageUnion.cpp`)

use crate::core::GeosResult;
use crate::geom::Geometry;

use crate::overlay::overlayng::robust::{NGUnionStrategy, OverlayUnionStrategy, SRUnionStrategy};

pub mod cascaded;
pub mod coverage;
pub mod overlap;
pub mod unary;

pub use cascaded::{CascadedPolygonUnion, ClassicUnionStrategy};
pub use coverage::CoverageUnion;
pub use overlap::OverlapUnion;
pub use unary::{DisjointSubsetUnion, PointGeometryUnion, UnaryUnionOp};

/// A strategy trait that adapts unary, cascaded, and overlap union algorithms to
/// different overlay implementations (`geos::operation::geounion::UnionStrategy`).
pub trait UnionStrategy {
    /// Computes the union of two geometries (`UnionStrategy::Union(const Geometry*, const Geometry*)`).
    ///
    /// May return [`crate::core::GeosError::Topology`] if a topology error is encountered.
    fn union(&self, g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry>;

    /// Computes the union of two owned geometries
    /// (`UnionStrategy::Union(std::unique_ptr<Geometry>&&, std::unique_ptr<Geometry>&&)`).
    ///
    /// The default implementation forwards to [`Self::union`].
    #[inline]
    fn union_owned(&self, g0: Geometry, g1: Geometry) -> GeosResult<Geometry> {
        self.union(&g0, &g1)
    }

    /// Indicates whether this union strategy operates using a floating (full)
    /// precision model (`UnionStrategy::isFloatingPrecision`).
    ///
    /// When `true`, union drivers may apply extent-preserving optimizations such as
    /// [`OverlapUnion`]. When `false` (e.g. fixed precision / snap-rounding), the
    /// result extent may differ from the input extent, precluding such optimizations.
    fn is_floating_precision(&self) -> bool;
}

impl<T: UnionStrategy + ?Sized> UnionStrategy for &T {
    #[inline]
    fn union(&self, g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry> {
        (**self).union(g0, g1)
    }

    #[inline]
    fn union_owned(&self, g0: Geometry, g1: Geometry) -> GeosResult<Geometry> {
        (**self).union_owned(g0, g1)
    }

    #[inline]
    fn is_floating_precision(&self) -> bool {
        (**self).is_floating_precision()
    }
}

impl UnionStrategy for SRUnionStrategy {
    #[inline]
    fn union(&self, g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry> {
        OverlayUnionStrategy::union(self, g0, g1)
    }

    #[inline]
    fn is_floating_precision(&self) -> bool {
        OverlayUnionStrategy::is_floating_precision(self)
    }
}

impl UnionStrategy for NGUnionStrategy {
    #[inline]
    fn union(&self, g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry> {
        OverlayUnionStrategy::union(self, g0, g1)
    }

    #[inline]
    fn is_floating_precision(&self) -> bool {
        OverlayUnionStrategy::is_floating_precision(self)
    }
}
