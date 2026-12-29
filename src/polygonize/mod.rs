//! Polygonization of linear and curved linework for `geos-rs` matching GEOS 3.15.1
//! (`geos::operation::polygonize`).

#![forbid(unsafe_code)]

pub mod edge_ring;
pub mod graph;
pub mod hole_assigner;
pub mod polygonizer;

pub use edge_ring::EdgeRing;
pub use graph::{EdgeRingId, PolygonizeDirectedEdge, PolygonizeEdge, PolygonizeGraph};
pub use hole_assigner::HoleAssigner;
pub use polygonizer::Polygonizer;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::{Geometry, GeometryFactory};

    #[test]
    fn root_exports_polygonize_polygon_with_hole() {
        let gf = GeometryFactory::new();
        let outer: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let inner: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(8.0, 2.0),
                CoordinateXY::new(8.0, 8.0),
                CoordinateXY::new(2.0, 8.0),
                CoordinateXY::new(2.0, 2.0),
            ]))
            .unwrap()
            .into();

        let mut polygonizer = Polygonizer::only_polygonal();
        polygonizer.add(&outer).unwrap();
        polygonizer.add(&inner).unwrap();
        assert!(polygonizer.all_inputs_form_polygons().unwrap());
        let polys = polygonizer.get_polygons().unwrap();
        assert_eq!(polys.len(), 1);
        assert_eq!(polys[0].num_interior_rings(), 1);
        assert!((polys[0].area() - 64.0).abs() < 1e-12);
    }
}
