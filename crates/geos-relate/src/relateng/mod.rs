//! `RelateNG` next-generation DE-9IM spatial relationship engine matching GEOS 3.15.1.

pub mod dimension_location;
pub mod edge;
pub mod engine;
pub mod geometry;
pub mod intersector;
pub mod locator;
pub mod node;
pub mod predicate;
pub mod topology_computer;

/// Selector constant identifying input geometry A (`RelateGeometry::GEOM_A`).
pub const GEOM_A: bool = true;

/// Selector constant identifying input geometry B (`RelateGeometry::GEOM_B`).
pub const GEOM_B: bool = false;

pub use dimension_location::DimensionLocation;
pub use predicate::{
    BasicPredicate, ContainsPredicate, CoveredByPredicate, CoversPredicate, CrossesPredicate,
    DisjointPredicate, EqualsTopoPredicate, IMPatternMatcher, IMPredicate,
    IntersectionMatrixPattern, IntersectsPredicate, OverlapsPredicate, RelateMatrixPredicate,
    RelatePredicate, TopologyPredicate, TouchesPredicate, WithinPredicate,
};
pub use topology_computer::{
    TopologyComputer, TopologyEdge, TopologyGeometry, TopologyNode, TopologyNodeSection,
    TopologyNodeSections,
};
