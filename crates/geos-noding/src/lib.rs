//! Segment/arc noding, snap rounding, and arena-indexed geomgraph for geos-rs.

#![forbid(unsafe_code)]

pub mod arc_noder;
pub mod arc_string;
pub mod geometry_noder;
pub mod geomgraph;
pub mod intersector;
pub mod mc_index_noder;
pub mod noders;
pub mod octant;
pub mod segment_node;
pub mod segment_string;
pub mod snap;
pub mod snapround;
pub mod validator;
