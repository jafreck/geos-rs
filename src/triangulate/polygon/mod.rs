//! Polygon noding, hole joining, ear-clipping, and constrained Delaunay triangulation
//! matching GEOS 3.15.1 (`geos::triangulate::polygon`).

pub mod cdt;
pub mod ear_clipper;
pub mod hole_joiner;

pub use cdt::{ConstrainedDelaunayTriangulator, PolygonTriangulator, TriDelaunayImprover};
pub use ear_clipper::PolygonEarClipper;
pub use hole_joiner::{PolygonHoleJoiner, PolygonNoder};
