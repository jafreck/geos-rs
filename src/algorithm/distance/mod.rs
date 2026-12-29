//! Distance algorithms and indexed facet distance operations matching GEOS 3.15.1:
//! - [`PointPairDistance`] and [`DistanceToPoint`] (`algorithm/distance/`)
//! - [`DiscreteHausdorffDistance`] (`algorithm/distance/DiscreteHausdorffDistance`)
//! - [`DiscreteFrechetDistance`] (`algorithm/distance/DiscreteFrechetDistance`)
//! - [`DistanceOp`], [`GeometryLocation`], [`ConnectedElementPointFilter`], and
//!   [`ConnectedElementLocationFilter`] (`operation/distance/`)
//! - [`FacetSequence`], [`FacetSequenceTreeBuilder`], and [`IndexedFacetDistance`]
//!   (`operation/distance/`)
//! - [`MinimumClearance`] (`precision/MinimumClearance`)

pub mod distance_op;
pub mod facet_sequence;
pub mod frechet;
pub mod hausdorff;
pub mod indexed_facet;
pub mod minimum_clearance;
pub mod point_pair;

pub use distance_op::{
    ConnectedElementLocationFilter, ConnectedElementPointFilter, DistanceOp, GeometryLocation,
};
pub use facet_sequence::{FacetSequence, FacetSequenceTreeBuilder};
pub use frechet::{CsrMatrix, DiscreteFrechetDistance, HashMapMatrix, MatrixStorage, RectMatrix};
pub use hausdorff::{
    DiscreteHausdorffDistance, MaxDensifiedByFractionDistanceFilter, MaxPointDistanceFilter,
};
pub use indexed_facet::IndexedFacetDistance;
pub use minimum_clearance::MinimumClearance;
pub use point_pair::{DistanceToPoint, PointPairDistance};
