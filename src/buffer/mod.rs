//! GEOS 3.15.1 `BufferOp` and `OffsetCurve` implementation for `geos-rs`.

#![forbid(unsafe_code)]

pub mod builder;
pub mod curve_set_builder;
pub mod depth_locater;
pub mod edge_ring;
pub mod input_simplifier;
pub mod node_factory;
pub mod offset_curve;
pub mod offset_curve_builder;
pub mod offset_curve_section;
pub mod offset_segment_generator;
pub mod offset_segment_string;
pub mod op;
pub mod parameters;
pub mod polygon_builder;
pub mod rightmost_edge;
pub mod segment_mc_index;
pub mod subgraph;

pub use builder::BufferBuilder;
pub use curve_set_builder::BufferCurveSetBuilder;
pub use depth_locater::SubgraphDepthLocater;
pub use edge_ring::{MaximalEdgeRing, MinimalEdgeRing};
pub use input_simplifier::BufferInputLineSimplifier;
pub use node_factory::BufferNodeFactory;
pub use offset_curve::OffsetCurve;
pub use offset_curve_builder::OffsetCurveBuilder;
pub use offset_curve_section::OffsetCurveSection;
pub use offset_segment_generator::OffsetSegmentGenerator;
pub use offset_segment_string::OffsetSegmentString;
pub use op::BufferOp;
pub use parameters::{BufferParameters, EndCapStyle, JoinStyle};
pub use polygon_builder::PolygonBuilder;
pub use rightmost_edge::RightmostEdgeFinder;
pub use segment_mc_index::SegmentMCIndex;
pub use subgraph::BufferSubgraph;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::{Geometry, GeometryFactory, GeometryTypeId};

    #[test]
    fn crate_root_buffer_and_offset_curve_exports_smoke() {
        let gf = GeometryFactory::new();
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
            ]))
            .unwrap()
            .into();

        // BufferOp via root export
        let params =
            BufferParameters::with_params(8, EndCapStyle::CapFlat, JoinStyle::JoinMitre, 5.0);
        let buf = BufferOp::buffer_op_with_params(&line, 1.0, params).unwrap();
        assert_eq!(buf.geometry_type_id(), GeometryTypeId::Polygon);
        assert!(buf.area() > 38.0 && buf.area() < 42.0);

        // BufferBuilder via root export
        let mut builder = BufferBuilder::new(BufferParameters::new());
        let ss_curve = builder.buffer_line_single_sided(&line, 1.0, true).unwrap();
        assert_eq!(ss_curve.geometry_type_id(), GeometryTypeId::LineString);
        assert!(ss_curve.length() > 16.0);

        // OffsetCurve via root export
        let oc =
            OffsetCurve::get_curve_with_params(&line, 1.0, 8, JoinStyle::JoinMitre, 5.0).unwrap();
        assert_eq!(oc.geometry_type_id(), GeometryTypeId::LineString);
        // Inside L-corner at offset +1 => 9 + 9 = 18
        assert!((oc.length() - 18.0).abs() < 1e-6);

        // SegmentMCIndex + OffsetCurveSection via root exports
        let coords = line.as_line_string().unwrap().coordinates_ro();
        let mc_index = SegmentMCIndex::new(coords);
        assert!(!mc_index.chains().is_empty());

        let sec = OffsetCurveSection::new(coords.clone(), 0.0, 1.0);
        let geom = OffsetCurveSection::to_geometry(vec![sec], &gf).unwrap();
        assert_eq!(geom.geometry_type_id(), GeometryTypeId::LineString);
    }
}
