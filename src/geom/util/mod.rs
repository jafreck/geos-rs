//! Geometry utilities matching GEOS 3.15.1 `geos::geom::util` and `geos::operation::valid`
//! repeated-point helpers.

pub mod combiner;
pub mod curve_builder;
pub mod densifier;
pub mod editor;
pub mod extracters;
pub mod filters;
pub mod repeated_points;
pub mod transformer;

pub use crate::geom::shape::{GeometricShapeDimensions, GeometricShapeFactory, SineStarFactory};
pub use combiner::{GeometryCombiner, GeometryMapper};
pub use curve_builder::CurveBuilder;
pub use densifier::{AreaFixer, Densifier};
pub use editor::{
    CoordinateEditorOp, CoordinateOperation, GeometryEditor, GeometryEditorOperation,
    NoOpGeometryOperation,
};
pub use extracters::{
    ComponentCoordinateExtracter, GeometryExtracter, GeometryLister, LinealExtracter,
    LinearComponentExtracter, PointExtracter, PointFilter, PolygonExtracter, PolygonalExtracter,
    SimpleCurveExtracter, SurfaceExtracter,
};
pub use filters::{
    apply_component_filter_ro, apply_component_filter_rw, apply_geometry_filter_ro,
    apply_geometry_filter_rw, apply_short_circuited, visit_short_circuited,
    FnGeometryComponentFilter, FnGeometryComponentFilterMut, FnGeometryFilter, FnGeometryFilterMut,
    GeometryComponentFilter, GeometryComponentFilterMut, GeometryFilter, GeometryFilterMut,
    ShortCircuitedGeometryVisitor,
};
pub use repeated_points::{RepeatedPointRemover, RepeatedPointTester};
pub use transformer::{
    default_transform_circular_string, default_transform_compound_curve,
    default_transform_curve_polygon, default_transform_geometry_collection,
    default_transform_line_string, default_transform_linear_ring, default_transform_multi_curve,
    default_transform_multi_line_string, default_transform_multi_point,
    default_transform_multi_polygon, default_transform_multi_surface, default_transform_point,
    default_transform_polygon, FnCoordinateTransformer, GeometryTransformer, IdentityTransformer,
    TransformerOptions,
};
