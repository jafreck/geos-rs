//! DE-9IM spatial relationships via RelateNG, legacy RelateOp, and PreparedGeometry for `geos-rs`.

#![forbid(unsafe_code)]

pub mod classic;
pub mod prep;
pub mod relateng;

pub use classic::{
    EdgeEndBuilder, EdgeEndBundle, EdgeEndBundleStar, RelateComputer, RelateNodeFactory,
    RelateNodeGraph, RelateNodeMap, RelateOp,
};
pub(crate) use prep::PreparedGeometryOps;
pub use prep::{
    AbstractPreparedPolygonContains, BasicPreparedGeometry, OwnedPreparedGeometry,
    PolygonPointLocator, PreparedGeometry, PreparedGeometryFactory, PreparedLineString,
    PreparedLineStringDistance, PreparedLineStringIntersects, PreparedLineStringNearestPoints,
    PreparedPoint, PreparedPolygon, PreparedPolygonContains, PreparedPolygonContainsProperly,
    PreparedPolygonCovers, PreparedPolygonDistance, PreparedPolygonIntersects,
    PreparedPolygonPredicate,
};
pub use relateng::edge::RelateEdge;
pub use relateng::engine::{PreparedRelateNG, RelateNG};
pub use relateng::geometry::{RelateGeometry, RelateSegmentMeta, RelateSegmentString};
pub use relateng::intersector::{
    EdgeSegmentIntersector, EdgeSegmentOverlapAction, EdgeSetIntersector,
};
pub use relateng::locator::{
    AdjacentEdgeLocator, LineStringExtracter, LinearBoundary, RelatePointLocator,
};
pub use relateng::node::{NodeSection, NodeSections, PolygonNodeConverter, PolygonalId};
pub use relateng::{
    BasicPredicate, ContainsPredicate, CoveredByPredicate, CoversPredicate, CrossesPredicate,
    DimensionLocation, DisjointPredicate, EqualsTopoPredicate, IMPatternMatcher, IMPredicate,
    IntersectionMatrixPattern, IntersectsPredicate, OverlapsPredicate, RelateMatrixPredicate,
    RelatePredicate, TopologyComputer, TopologyEdge, TopologyGeometry, TopologyNode,
    TopologyNodeSection, TopologyNodeSections, TopologyPredicate, TouchesPredicate,
    WithinPredicate, GEOM_A, GEOM_B,
};

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{BoundaryNodeRule, CoordinateSequence, CoordinateXY};
    use crate::geom::{Geometry, GeometryFactory};

    #[test]
    fn crate_root_exports_relate_ng_legacy_and_prepared_parity() {
        let gf = GeometryFactory::new();

        let poly: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let crossing_line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-2.0, 5.0),
                CoordinateXY::new(12.0, 5.0),
            ]))
            .unwrap()
            .into();
        let inner_pt: Geometry = gf.create_point_xy(CoordinateXY::new(5.0, 5.0)).into();

        // RelateNG static + PreparedRelateNG + legacy RelateOp + PreparedGeometry agree
        let im_ng = RelateNG::relate(&poly, &crossing_line).unwrap();
        let im_legacy =
            RelateOp::relate_with_rule(&poly, &crossing_line, BoundaryNodeRule::mod2()).unwrap();
        assert_eq!(im_ng.to_string(), im_legacy.to_string());

        let mut prep_ng = PreparedRelateNG::new(&poly);
        assert_eq!(
            prep_ng.relate(&crossing_line).unwrap().to_string(),
            im_ng.to_string()
        );
        assert!(prep_ng.intersects(&crossing_line).unwrap());
        assert!(prep_ng.contains(&inner_pt).unwrap());

        let prep = PreparedGeometryFactory::prepare(&poly).unwrap();
        assert_eq!(
            prep.relate(&crossing_line).unwrap().to_string(),
            im_ng.to_string()
        );
        assert!(prep.intersects(&crossing_line).unwrap());
        assert!(prep.contains(&inner_pt).unwrap());
        assert!(prep.contains_xy(5.0, 5.0).unwrap());
        assert!(!prep.contains_xy(0.0, 5.0).unwrap());
        assert!(prep.intersects_xy(0.0, 5.0).unwrap());
        assert_eq!(prep.distance(&inner_pt).unwrap(), 0.0);
    }
}
