//! Pure safe-Rust geometry data model for all 13 GEOS 3.15.1 geometry types across 2D/Z/M/ZM and EMPTY.

#![forbid(unsafe_code)]

pub mod circular_arc;
pub mod circular_string;
pub mod collection;
pub mod compound_curve;
pub mod curve;
pub mod curve_polygon;
pub mod factory;
pub mod geometry;
pub mod line_string;
pub mod linear_ring;
pub mod multi_curve;
pub mod multi_surface;
pub mod point;
pub mod polygon;
pub mod shape;
pub mod surface;
pub mod type_name;
pub mod util;
