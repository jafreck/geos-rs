//! Spatial clustering operations (`geos::operation::cluster`) matching GEOS 3.15.1:
//! - [`UnionFind`], [`Clusters`], [`ClustersIter`], [`CLUSTER_NONE`]
//! - [`GeometryFlattener`], [`DisjointOperation`]
//! - [`AbstractClusterFinder`]
//! - [`EnvelopeIntersectsClusterFinder`], [`EnvelopeDistanceClusterFinder`]
//! - [`GeometryIntersectsClusterFinder`], [`GeometryDistanceClusterFinder`]
//! - [`DBSCANClusterFinder`]

pub mod dbscan;
pub mod finders;
pub mod union_find;

pub use dbscan::DBSCANClusterFinder;
pub use finders::{
    AbstractClusterFinder, DisjointOperation, EnvelopeDistanceClusterFinder,
    EnvelopeIntersectsClusterFinder, GeometryDistanceClusterFinder, GeometryFlattener,
    GeometryIntersectsClusterFinder,
};
pub use union_find::{Clusters, ClustersIter, UnionFind, CLUSTER_NONE};
