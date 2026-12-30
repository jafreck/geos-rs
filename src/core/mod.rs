//! Foundational constants, errors, DoubleDouble arithmetic, coordinates, envelopes, precision,
//! topology, and exact coordinate-level predicates for `geos-rs`.

#![forbid(unsafe_code)]

pub mod boundary_node_rule;
pub mod constants;
pub mod coord;
pub mod coord_filter;
pub mod coord_seq;
pub mod curve_params;
pub mod dd;
pub mod envelope;
pub mod error;
pub(crate) mod fxhash;
pub mod intersection_matrix;
pub mod line_segment;
pub mod precision;
pub mod predicates;
pub mod topology;
pub mod triangle;
pub mod util;

pub use boundary_node_rule::BoundaryNodeRule;
pub use coord::{
    CommonCoord, Coord, CoordKey2D, Coordinate, CoordinateLessThan, CoordinateType, CoordinateXY,
    CoordinateXYM, CoordinateXYZ, CoordinateXYZM, Ordinate,
};
pub use coord_filter::{
    CoordinateArrayFilter, CoordinateFilter, CoordinateMutator, CoordinateSequenceFilter,
    FnCoordinateFilter, FnCoordinateMutator, GenericCoordinateInspector, GenericCoordinateMutator,
    InspectorAdapter, MutatorAdapter, UniqueCoordinateArrayFilter,
};
pub use coord_seq::{
    BinarySequenceOp, CoordinateArrays, CoordinateList, CoordinateSequence, CoordinateSequenceIter,
    CoordinateSequenceSegments, CoordinateSequences,
};
pub use curve_params::{CurveToLineParams, LineToCurveParams};
pub use dd::DD;
pub use envelope::Envelope;
pub use error::{ErrorCoord, GeosError, GeosResult};
pub use intersection_matrix::IntersectionMatrix;
pub use line_segment::{LineSegment, Rectangle};
pub use precision::{PrecisionModel, PrecisionModelType};
pub use predicates::{
    Angle, CGAlgorithmsDD, CircularArcs, Distance, HCoordinate, Interpolate, Intersection, Length,
    Orientation, RobustDeterminant, TrianglePredicate,
};
pub use topology::{Dimension, Location, Position, Quadrant};
pub use triangle::Triangle;
pub use util::Assert;
