//! OGC geometry validity and simplicity checking for geos-rs.

#![forbid(unsafe_code)]

pub mod error;
pub mod is_simple;
pub mod is_valid;
pub mod nested_testers;
pub mod polygon_ring;
pub mod polygon_topology;
