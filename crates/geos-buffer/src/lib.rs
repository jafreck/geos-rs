//! GEOS 3.15.1 BufferOp and OffsetCurve implementation for geos-rs.

#![forbid(unsafe_code)]

pub mod builder;
pub mod curve_set_builder;
pub mod depth_locater;
pub mod edge_ring;
pub mod input_simplifier;
pub mod node_factory;
pub mod offset_curve;
pub mod offset_curve_builder;
pub mod offset_curve_section;
pub mod offset_segment_generator;
pub mod offset_segment_string;
pub mod op;
pub mod parameters;
pub mod polygon_builder;
pub mod rightmost_edge;
pub mod segment_mc_index;
pub mod subgraph;
