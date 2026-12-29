//! Exact coordinate-level geometric predicates and numeric kernels matching GEOS 3.15.1.

pub mod angle;
pub mod cg_algorithms_dd;
pub mod circular_arcs;
pub mod distance;
pub mod hcoordinate;
pub mod interpolate;
pub mod intersection;
pub mod length;
pub mod orientation;
pub mod robust_determinant;
pub mod triangle_predicate;

pub use angle::Angle;
pub use cg_algorithms_dd::CGAlgorithmsDD;
pub use circular_arcs::CircularArcs;
pub use distance::Distance;
pub use hcoordinate::HCoordinate;
pub use interpolate::Interpolate;
pub use intersection::Intersection;
pub use length::Length;
pub use orientation::Orientation;
pub use robust_determinant::RobustDeterminant;
pub use triangle_predicate::TrianglePredicate;
