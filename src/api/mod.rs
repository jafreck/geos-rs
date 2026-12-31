//! High-level safe-Rust facade modules porting GEOS 3.15.1 / C-API 1.21.2.

#![forbid(unsafe_code)]

pub mod buffer;
pub mod capi;
pub mod context;
mod context_methods;
pub mod distance;
pub mod geom_ops;
mod geometry_methods;
pub mod io;
pub mod overlay;
pub mod predicates;
pub mod triangulate_coverage_cluster;
pub mod valid_simplify;
