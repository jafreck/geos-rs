//! Composite spatial operations (BuildArea, MakeValid, GeometryFixer, SharedPaths, Split, Clustering, ConcaveHull, Coverage) for geos-rs.

#![forbid(unsafe_code)]

pub mod build_area;
pub mod cluster;
pub mod coverage;
pub mod geometry_fixer;
pub mod hull;
pub mod make_valid;
pub mod shared_paths;
pub mod split;
