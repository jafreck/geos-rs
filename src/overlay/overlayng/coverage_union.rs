//! Fast union for valid polygonal coverages and vector-clean linear networks
//! (`include/geos/operation/overlayng/CoverageUnion.h`,
//! `src/operation/overlayng/CoverageUnion.cpp`).

use crate::core::{GeosError, GeosResult};
use crate::geom::Geometry;
use crate::noding::{BoundaryChainNoder, SegmentExtractingNoder};

use super::engine::OverlayNG;

/// Unions a valid polygonal coverage or vector-clean linear network in linear time
/// without general intersection noding (`geos::operation::overlayng::CoverageUnion`).
///
/// For polygonal inputs, uses [`BoundaryChainNoder`] to cancel shared interior edges;
/// for linear inputs, uses [`SegmentExtractingNoder`]. Verifies area conservation within
/// [`Self::AREA_PCT_DIFF_TOL`] to detect overlapping polygonal inputs.
pub struct CoverageUnion;

impl CoverageUnion {
    /// Maximum tolerated relative area discrepancy (`1e-6`) before flagging overlapping inputs.
    pub const AREA_PCT_DIFF_TOL: f64 = 1e-6;

    /// Unions a valid polygonal coverage or linear network (`CoverageUnion::geomunion`).
    ///
    /// Returns [`GeosError::Topology`] if incorrectly noded or overlapping polygons are detected.
    pub fn geom_union(coverage: &Geometry) -> GeosResult<Geometry> {
        let result = if coverage.dimension().as_i32() < 2 {
            let mut sen = SegmentExtractingNoder::new();
            OverlayNG::geom_union_with_noder(coverage, None, Some(&mut sen))?
        } else {
            let mut bcn = BoundaryChainNoder::new();
            match OverlayNG::geom_union_with_noder(coverage, None, Some(&mut bcn)) {
                Ok(res) => res,
                Err(GeosError::Topology { .. }) => {
                    return Err(GeosError::topology(
                        "CoverageUnion cannot process incorrectly noded inputs",
                    ));
                }
                Err(other) => return Err(other),
            }
        };

        let area_in = coverage.area();
        if area_in != 0.0 && ((result.area() - area_in) / area_in).abs() > Self::AREA_PCT_DIFF_TOL {
            return Err(GeosError::topology(
                "CoverageUnion cannot process overlapping inputs.",
            ));
        }

        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::{GeometryFactory, GeometryTypeId};

    #[test]
    fn coverage_union_valid_polygonal_grid_and_linear_network() {
        let gf = GeometryFactory::new();

        // 2x2 adjacent unit squares forming a valid polygonal coverage
        let mut squares = Vec::new();
        for ix in 0..2 {
            for iy in 0..2 {
                let x = ix as f64;
                let y = iy as f64;
                squares.push(
                    gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                        CoordinateXY::new(x, y),
                        CoordinateXY::new(x, y + 1.0),
                        CoordinateXY::new(x + 1.0, y + 1.0),
                        CoordinateXY::new(x + 1.0, y),
                        CoordinateXY::new(x, y),
                    ]))
                    .unwrap(),
                );
            }
        }
        let cov: Geometry = gf.create_multi_polygon(squares).into();
        let merged = CoverageUnion::geom_union(&cov).unwrap();
        assert_eq!(merged.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((merged.area() - 4.0).abs() < 1e-12);

        // Linear network with duplicate coincident edge dissolved
        let l1 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
            ]))
            .unwrap();
        let l2 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let l3 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap();
        let mls: Geometry = gf.create_multi_line_string(vec![l1, l2, l3]).into();
        let merged_lines = CoverageUnion::geom_union(&mls).unwrap();
        assert!((merged_lines.length() - 10.0).abs() < 1e-12);
    }

    #[test]
    fn coverage_union_rejects_overlapping_and_misnoded_polygons() {
        let gf = GeometryFactory::new();
        // 1. Two identical overlapping squares: edges merge/cancel -> area drops -> area check fails
        let p1 = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let bad_dup: Geometry = gf.create_multi_polygon(vec![p1.clone(), p1.clone()]).into();
        let err_dup = CoverageUnion::geom_union(&bad_dup).unwrap_err();
        assert!(matches!(err_dup, GeosError::Topology { .. }));

        // 2. Overlapping polygons sharing a boundary edge with same orientation -> TopologyException
        let p_half = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(0.0, 5.0),
                CoordinateXY::new(10.0, 5.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let bad_overlap: Geometry = gf.create_multi_polygon(vec![p1, p_half]).into();
        let err_ov = CoverageUnion::geom_union(&bad_overlap).unwrap_err();
        assert!(matches!(err_ov, GeosError::Topology { .. }));
    }

    #[test]
    fn coverage_union_400_cell_grid_scaling() {
        let gf = GeometryFactory::new();
        let mut cells = Vec::with_capacity(400);
        for ix in 0..20 {
            for iy in 0..20 {
                let x = ix as f64;
                let y = iy as f64;
                cells.push(
                    gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                        CoordinateXY::new(x, y),
                        CoordinateXY::new(x, y + 1.0),
                        CoordinateXY::new(x + 1.0, y + 1.0),
                        CoordinateXY::new(x + 1.0, y),
                        CoordinateXY::new(x, y),
                    ]))
                    .unwrap(),
                );
            }
        }
        let grid: Geometry = gf.create_multi_polygon(cells).into();
        let merged = CoverageUnion::geom_union(&grid).unwrap();
        assert_eq!(merged.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((merged.area() - 400.0).abs() < 1e-10);
    }
}
