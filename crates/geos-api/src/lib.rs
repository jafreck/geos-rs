//! Idiomatic safe-Rust facade porting GEOS 3.15.1 C-API 1.21.2 with Result error handling.

#![forbid(unsafe_code)]

pub mod buffer;
pub mod context;
pub mod distance;
pub mod geom_ops;
pub mod io;
pub mod overlay;
pub mod predicates;
pub mod triangulate_coverage_cluster;
pub mod valid_simplify;
