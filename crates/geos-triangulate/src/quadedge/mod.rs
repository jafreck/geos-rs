//! Arena-indexed quad-edge subdivision framework (`geos::triangulate::quadedge`).

pub mod locator;
pub mod quad_edge;
pub mod subdivision;
pub mod vertex;

pub use locator::{LastFoundQuadEdgeLocator, QuadEdgeLocator};
pub use quad_edge::{QuadEdge, QuadEdgeArena, QuadEdgeId, QuadEdgeQuartet};
pub use subdivision::{
    FnTriangleVisitor, QuadEdgeSubdivision, TriangleVisitor, VoronoiCell,
    EDGE_COINCIDENCE_TOL_FACTOR, FRAME_SIZE_FACTOR,
};
pub use vertex::{Vertex, VertexClassification};
