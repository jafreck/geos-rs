//! Legacy `geomgraph`-based DE-9IM spatial relationship engine (`geos::operation::relate`)
//! matching GEOS 3.15.1.

pub mod computer;
pub mod graph;

pub use computer::{RelateComputer, RelateOp};
pub use graph::{
    EdgeEndBuilder, EdgeEndBundle, EdgeEndBundleStar, RelateNode, RelateNodeFactory,
    RelateNodeGraph, RelateNodeMap,
};
