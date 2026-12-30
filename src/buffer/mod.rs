//! Buffer parameter configuration types ([`BufferParameters`], [`EndCapStyle`], [`JoinStyle`]).

#![forbid(unsafe_code)]

#[allow(dead_code, unused_imports)]
pub(crate) mod builder;
#[allow(dead_code, unused_imports)]
pub(crate) mod curve_set_builder;
#[allow(dead_code, unused_imports)]
pub(crate) mod depth_locater;
#[allow(dead_code, unused_imports)]
pub(crate) mod edge_ring;
#[allow(dead_code, unused_imports)]
pub(crate) mod input_simplifier;
#[allow(dead_code, unused_imports)]
pub(crate) mod node_factory;
#[allow(dead_code, unused_imports)]
pub(crate) mod offset_curve;
#[allow(dead_code, unused_imports)]
pub(crate) mod offset_curve_builder;
#[allow(dead_code, unused_imports)]
pub(crate) mod offset_curve_section;
#[allow(dead_code, unused_imports)]
pub(crate) mod offset_segment_generator;
#[allow(dead_code, unused_imports)]
pub(crate) mod offset_segment_string;
#[allow(dead_code, unused_imports)]
pub(crate) mod op;
pub(crate) mod parameters;
#[allow(dead_code, unused_imports)]
pub(crate) mod polygon_builder;
#[allow(dead_code, unused_imports)]
pub(crate) mod rightmost_edge;
#[allow(dead_code, unused_imports)]
pub(crate) mod segment_mc_index;
#[allow(dead_code, unused_imports)]
pub(crate) mod subgraph;

pub(crate) use builder::BufferBuilder;
pub(crate) use offset_curve::OffsetCurve;
pub(crate) use op::BufferOp;
pub use parameters::{BufferParameters, EndCapStyle, JoinStyle};

#[cfg(test)]
mod tests {
    use super::offset_curve_section::OffsetCurveSection;
    use super::segment_mc_index::SegmentMCIndex;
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
        let params = BufferParameters::with_params(8, EndCapStyle::Flat, JoinStyle::Mitre, 5.0);
        let buf = BufferOp::buffer_op_with_params(&line, 1.0, params).unwrap();
        assert_eq!(buf.geometry_type_id(), GeometryTypeId::Polygon);
        assert!(buf.area() > 38.0 && buf.area() < 42.0);

        // BufferBuilder via root export
        let mut builder = BufferBuilder::new(BufferParameters::new());
        let ss_curve = builder.buffer_line_single_sided(&line, 1.0, true).unwrap();
        assert_eq!(ss_curve.geometry_type_id(), GeometryTypeId::LineString);
        assert!(ss_curve.length() > 16.0);

        // OffsetCurve via root export
        let oc = OffsetCurve::get_curve_with_params(&line, 1.0, 8, JoinStyle::Mitre, 5.0).unwrap();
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
