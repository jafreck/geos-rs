//! Computational geometry algorithms (intersections, point location, hulls, distance, MIC/LEC) for geos-rs.

#![forbid(unsafe_code)]

pub mod area;
pub mod boundary_op;
pub mod centroid;
pub mod circular_arc_intersector;
pub mod construct;
pub mod convex_hull;
pub mod distance;
pub mod interior_point;
pub mod line_intersector;
pub mod line_to_curve;
pub mod locate;
pub mod minimum_geometry;
pub mod point_location;
pub mod point_locator;
pub mod polygon_node_topology;
pub mod predicate;
pub mod random_points;
pub mod ray_crossing;
