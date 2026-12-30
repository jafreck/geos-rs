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

pub use circular_arc::CircularArc;
pub use circular_string::CircularString;
pub use collection::{GeometryCollection, MultiLineString, MultiPoint, MultiPolygon};
pub use compound_curve::CompoundCurve;
pub use curve::{
    closed_curve_area, Curve, CurveMut, CurveRef, SimpleCurve, SimpleCurveMut, SimpleCurveRef,
};
pub use curve_polygon::CurvePolygon;
pub use factory::GeometryFactory;
pub use geometry::{
    equal_coords, AsGeometryRef, Geometry, GeometryIter, GeometryMut, GeometryRef,
    GeometrySortIndex, GeometryTypeId, GEOS_JTS_PORT, GEOS_VERSION,
};
pub use line_string::LineString;
pub use linear_ring::LinearRing;
pub use multi_curve::MultiCurve;
pub use multi_surface::MultiSurface;
pub use point::Point;
pub use polygon::Polygon;
pub use shape::{
    GeometricShapeBuilder, GeometricShapeDimensions, GeometricShapeFactory, HilbertCode,
    HilbertEncoder, MortonCode, ShapeBuilder, SineStarFactory,
};
pub use surface::{Surface, SurfaceImpl, SurfaceMut, SurfaceRef};
pub use type_name::GeometryTypeName;
pub use util::{
    AreaFixer, ComponentCoordinateExtracter, CoordinateEditorOp, CoordinateOperation, CurveBuilder,
    Densifier, FnCoordinateTransformer, FnGeometryComponentFilter, FnGeometryComponentFilterMut,
    FnGeometryFilter, FnGeometryFilterMut, GeometryCombiner, GeometryComponentFilter,
    GeometryComponentFilterMut, GeometryEditor, GeometryEditorOperation, GeometryExtracter,
    GeometryFilter, GeometryFilterMut, GeometryLister, GeometryMapper, GeometryTransformer,
    IdentityTransformer, LinealExtracter, LinearComponentExtracter, NoOpGeometryOperation,
    PointExtracter, PointFilter, PolygonExtracter, PolygonalExtracter, RepeatedPointRemover,
    RepeatedPointTester, ShortCircuitedGeometryVisitor, SimpleCurveExtracter, SurfaceExtracter,
    TransformerOptions,
};

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{constants::MATH_PI, CoordinateSequence, CoordinateXY, CoordinateXYZM};

    #[test]
    fn all_13_geometry_types_roundtrip_through_factory_and_utilities() {
        let gf = GeometryFactory::with_srid(4326);

        let pt = gf.create_point_xy(CoordinateXY::new(0.0, 0.0));
        let ls = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap();
        let lr = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(4.0, 0.0),
                CoordinateXY::new(4.0, 4.0),
                CoordinateXY::new(0.0, 4.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let pt2 = gf.create_point_xy(CoordinateXY::new(5.0, 5.0));
        let ls2 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(3.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
            ]))
            .unwrap();
        let poly = gf.create_polygon_shell(lr.clone()).unwrap();
        let mp = gf.create_multi_point(vec![pt.clone(), pt2]);
        let mls = gf.create_multi_line_string(vec![ls.clone(), ls2]);
        let mpoly = gf.create_multi_polygon(vec![poly.clone(), poly.clone()]);

        // Build a closed D-shaped CompoundCurve via CurveBuilder
        let mut cb = CurveBuilder::new(gf, false, false);
        cb.add_sequence(
            &CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 2.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(0.0, 0.0),
            ]),
            true,
        );
        cb.close_ring();
        let d_curve = cb.into_geometry().unwrap();
        let cc = d_curve.as_compound_curve().unwrap().clone();

        let cs = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap();
        let cp = gf.create_curve_polygon_shell(d_curve.clone()).unwrap();
        let mc = gf.create_multi_curve(vec![Curve::CircularString(cs.clone()), d_curve]);
        let ms = gf.create_multi_surface(vec![
            Surface::Polygon(poly.clone()),
            Surface::CurvePolygon(cp.clone()),
        ]);

        let all_13: Vec<Geometry> = vec![
            pt.into(),
            ls.into(),
            lr.into(),
            poly.into(),
            mp.into(),
            mls.into(),
            mpoly.into(),
            cs.into(),
            cc.into(),
            cp.into(),
            mc.into(),
            ms.into(),
        ];
        let gc: Geometry = gf.create_geometry_collection(all_13).into();
        assert_eq!(gc.geometry_type_id(), GeometryTypeId::GeometryCollection);
        assert_eq!(gc.num_geometries(), 12);

        // IdentityTransformer handles all 13 geometry types identically
        let mut id = IdentityTransformer::new();
        let transformed = id.transform(&gc).unwrap();
        assert!(gc.equals_identical(&transformed));

        // SurfaceExtracter collects Polygon (poly, mpoly[0..2], ms[0]) + CurvePolygon (cp, ms[1]) = 6
        let surfaces = SurfaceExtracter::extract(gc.as_ref());
        assert_eq!(surfaces.len(), 6);

        // SimpleCurveExtracter descends into CompoundCurve, CurvePolygon, MultiCurve, MultiSurface
        let simple_curves = SimpleCurveExtracter::extract(gc.as_ref());
        assert!(simple_curves
            .iter()
            .any(|g| g.geometry_type_id() == GeometryTypeId::CircularString));
        assert!(simple_curves
            .iter()
            .any(|g| g.geometry_type_id() == GeometryTypeId::LineString));
        assert!(simple_curves
            .iter()
            .any(|g| g.geometry_type_id() == GeometryTypeId::LinearRing));

        // LinealExtracter collects top-level ls, lr, mls, cs, cc, mc = 6
        let lineals = LinealExtracter::extract(gc.as_ref());
        assert_eq!(lineals.len(), 6);

        // GeometryLister unpacks MultiCurve and MultiSurface to atomic leaves
        let leaves = GeometryLister::to_vec(gc.as_ref());
        assert!(leaves.iter().all(|g| !g.is_collection()));
        assert_eq!(leaves.len(), 17);
    }

    #[test]
    fn curved_geometry_filters_combiner_transformer_and_editor() {
        let gf = GeometryFactory::new();
        let mut cb = CurveBuilder::new(gf, true, true);
        cb.add_sequence(
            &CoordinateSequence::from_xyzm(&[
                CoordinateXYZM::new(0.0, 2.0, 1.0, 10.0),
                CoordinateXYZM::new(1.0, 1.0, 2.0, 20.0),
                CoordinateXYZM::new(0.0, 0.0, 3.0, 30.0),
            ]),
            true,
        );
        cb.close_ring();
        let d_curve = cb.into_geometry().unwrap();
        let cp = gf.create_curve_polygon_shell(d_curve.clone()).unwrap();
        assert!((cp.area() - MATH_PI / 2.0).abs() < 1e-12);

        // GeometryComponentFilter descends into CurvePolygon shell
        let cp_geom: Geometry = cp.clone().into();
        let mut visited = Vec::new();
        cp_geom.apply_component_filter_ro(&mut FnGeometryComponentFilter::new(|g| {
            visited.push(g.geometry_type_id());
        }));
        assert_eq!(
            visited,
            vec![GeometryTypeId::CurvePolygon, GeometryTypeId::CompoundCurve]
        );

        // GeometryEditor rejects curved geometries cleanly with UnsupportedOperation
        let editor = GeometryEditor::new();
        assert!(editor.edit(&cp_geom, &mut NoOpGeometryOperation).is_err());

        // GeometryTransformer shifts coordinates of a CurvePolygon by (+10, +20)
        let mut shifter = FnCoordinateTransformer::new(|coords, _| {
            let mut out =
                CoordinateSequence::with_zm_capacity(coords.len(), coords.has_z(), coords.has_m());
            for i in 0..coords.len() {
                let mut c = coords.get_xyzm(i);
                c.x += 10.0;
                c.y += 20.0;
                out.push(c);
            }
            Ok(out)
        });
        let shifted = shifter.transform(&cp_geom).unwrap();
        assert_eq!(shifted.geometry_type_id(), GeometryTypeId::CurvePolygon);
        assert!((shifted.area() - MATH_PI / 2.0).abs() < 1e-12);
        assert_eq!(
            shifted.envelope_internal(),
            &crate::core::Envelope::from_xy(10.0, 11.0, 20.0, 22.0)
        );

        // GeometryCombiner unpacks MultiSurface into flat MultiSurface
        let ms1: Geometry = gf
            .create_multi_surface(vec![Surface::CurvePolygon(cp)])
            .into();
        let ms2: Geometry = gf
            .create_multi_surface(vec![Surface::CurvePolygon(
                shifted.as_curve_polygon().unwrap().clone(),
            )])
            .into();
        let combined = GeometryCombiner::combine2(ms1, ms2).unwrap();
        assert_eq!(combined.geometry_type_id(), GeometryTypeId::MultiSurface);
        assert_eq!(combined.num_geometries(), 2);

        // RepeatedPointTester inspects curved types
        let cs_dup: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        let mut tester = RepeatedPointTester::new();
        assert!(tester.has_repeated_point(&cs_dup));
        assert_eq!(tester.coordinate(), Some(CoordinateXY::new(0.0, 0.0)));
    }
}
