//! Safe arena-indexed spatial indexing structures (STRtree, MonotoneChain, IntervalRTree, KdTree, Quadtree, Bintree, SweepLine) for geos-rs.

#![forbid(unsafe_code)]

pub mod bintree;
pub mod chain;
pub mod intervalrtree;
pub mod kdtree;
pub mod quadtree;
pub mod spatial_index;
pub mod strtree;
pub mod sweepline;
pub mod vertex_rtree;
