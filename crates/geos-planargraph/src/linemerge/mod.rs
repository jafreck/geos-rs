//! Line merging and Eulerian line sequencing matching GEOS 3.15.1
//! (`geos::operation::linemerge`).

pub mod merger;
pub mod sequencer;

pub use merger::{EdgeString, LineMergeDirectedEdge, LineMergeEdge, LineMergeGraph, LineMerger};
pub use sequencer::LineSequencer;
