//! Foundational constants, errors, DoubleDouble arithmetic, coordinates, envelopes, precision, topology, and exact predicates for geos-rs.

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
pub mod intersection_matrix;
pub mod line_segment;
pub mod precision;
pub mod predicates;
pub mod topology;
pub mod triangle;
pub mod util;
