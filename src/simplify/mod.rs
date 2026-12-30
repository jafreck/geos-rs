//! Douglas-Peucker, topology-preserving, and polygon hull simplification for `geos-rs`.

#![forbid(unsafe_code)]

pub mod douglas_peucker;
pub mod linked_line;
pub mod polygon_hull;
pub mod ring_hull;
pub mod segment_index;
pub mod tagged_line;
pub mod topology_preserving;

pub(crate) use crate::geom::AreaFixer;
pub use douglas_peucker::{DouglasPeuckerLineSimplifier, DouglasPeuckerSimplifier};
pub use linked_line::{LinkedLine, LinkedRing};
pub use polygon_hull::PolygonHullSimplifier;
pub use ring_hull::{RingHull, RingHullIndex};
pub use segment_index::LineSegmentIndex;
pub use tagged_line::{TaggedLineSegment, TaggedLineString};
pub use topology_preserving::{
    ComponentJumpChecker, TaggedLineStringSimplifier, TaggedLinesSimplifier,
    TopologyPreservingSimplifier,
};
