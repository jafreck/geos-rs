//! Geometric construction algorithms matching GEOS 3.15.1 (`geos::algorithm::construct`):
//! - [`IndexedPointInPolygonsLocator`] and [`IndexedDistanceToPoint`]
//! - [`ExactMaxInscribedCircle`]
//! - [`MaximumInscribedCircle`]
//! - [`LargestEmptyCircle`]

pub mod exact_mic;
pub mod indexed_helpers;
pub mod lec;
pub mod mic;

pub use exact_mic::ExactMaxInscribedCircle;
pub use indexed_helpers::{IndexedDistanceToPoint, IndexedPointInPolygonsLocator};
pub use lec::LargestEmptyCircle;
pub use mic::MaximumInscribedCircle;
