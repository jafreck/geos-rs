//! Douglas-Peucker, topology-preserving, and polygon hull simplification for geos-rs.

#![forbid(unsafe_code)]

pub mod douglas_peucker;
pub mod linked_line;
pub mod polygon_hull;
pub mod ring_hull;
pub mod segment_index;
pub mod tagged_line;
pub mod topology_preserving;
