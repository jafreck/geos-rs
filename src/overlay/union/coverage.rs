//! Fast segment-cancellation polygonal coverage union
//! (`geos::operation::geounion::CoverageUnion`) matching GEOS 3.15.1
//! (`include/geos/operation/union/CoverageUnion.h`,
//! `src/operation/union/CoverageUnion.cpp`).

use std::collections::BTreeMap;

use crate::core::{Coord, CoordKey2D, CoordinateSequence, GeosError, GeosResult, LineSegment};
use crate::geom::{Geometry, GeometryFactory, GeometryRef, HilbertEncoder, LinearRing, Polygon};
use crate::polygonize::Polygonizer;

/// Unions a valid polygonal coverage by extracting all ring segments, sorting
/// rings along a Hilbert curve, cancelling shared interior segments via symmetric
/// set difference, polygonizing the surviving boundary segments with
/// [`Polygonizer::only_polygonal`], and verifying area conservation
/// (`geos::operation::geounion::CoverageUnion`).
pub struct CoverageUnion<'a> {
    rings: Vec<&'a LinearRing>,
    /// Deterministic map of normalized 2D segment keys -> `LineSegment`
    /// (preserving Z if present) used to cancel shared interior coverage edges.
    segments: BTreeMap<(CoordKey2D, CoordKey2D), LineSegment>,
}

impl<'a> CoverageUnion<'a> {
    /// Maximum tolerated relative area discrepancy (`1e-6`) before reporting
    /// overlapping polygonal inputs (`CoverageUnion::AREA_PCT_DIFF_TOL`).
    pub const AREA_PCT_DIFF_TOL: f64 = 1e-6;

    /// Computes the coverage union of a polygonal geometry or collection of
    /// polygons (`CoverageUnion::Union(const Geometry*)`).
    ///
    /// # Errors
    /// - [`GeosError::IllegalArgument`] if `geom` contains non-polygonal atomic
    ///   geometries (e.g., points, lines, or curved surfaces).
    /// - [`GeosError::Topology`] if inputs are improperly noded or overlap.
    pub fn union(geom: &Geometry) -> GeosResult<Geometry> {
        let mut cu = CoverageUnion {
            rings: Vec::new(),
            segments: BTreeMap::new(),
        };

        cu.extract_rings(geom.as_ref())?;
        cu.sort_rings();

        for ring in &cu.rings {
            Self::extract_segments(&mut cu.segments, ring);
        }

        let area_in = geom.area();
        let ret = cu.polygonize(&geom.factory())?;
        let area_out = ret.area();

        if ((area_out - area_in) / area_in).abs() > Self::AREA_PCT_DIFF_TOL {
            return Err(GeosError::topology(
                "CoverageUnion cannot process overlapping inputs.",
            ));
        }

        Ok(ret)
    }

    fn extract_rings(&mut self, geom: GeometryRef<'a>) -> GeosResult<()> {
        match geom {
            GeometryRef::Polygon(p) => {
                self.extract_rings_polygon(p);
                Ok(())
            }
            GeometryRef::MultiPolygon(_)
            | GeometryRef::MultiSurface(_)
            | GeometryRef::MultiPoint(_)
            | GeometryRef::MultiLineString(_)
            | GeometryRef::MultiCurve(_)
            | GeometryRef::GeometryCollection(_) => {
                for i in 0..geom.num_geometries() {
                    if let Some(sub) = geom.geometry_n(i) {
                        self.extract_rings(sub)?;
                    }
                }
                Ok(())
            }
            _ => Err(GeosError::illegal_argument(
                "Unhandled geometry type in CoverageUnion.",
            )),
        }
    }

    fn extract_rings_polygon(&mut self, p: &'a Polygon) {
        self.rings.push(p.exterior_ring());
        for hole in p.interior_rings() {
            self.rings.push(hole);
        }
    }

    fn sort_rings(&mut self) {
        HilbertEncoder::sort_by_envelope(&mut self.rings, |r| r.envelope_internal());
    }

    fn extract_segments(
        segments: &mut BTreeMap<(CoordKey2D, CoordKey2D), LineSegment>,
        ring: &LinearRing,
    ) {
        let coords = ring.coordinates_ro();
        if coords.is_empty() {
            return;
        }

        for i in 1..coords.len() {
            let mut segment = LineSegment::new(coords.get_xyz(i), coords.get_xyz(i - 1));
            segment.normalize();

            let key = (
                CoordKey2D::from_coord(&segment.p0),
                CoordKey2D::from_coord(&segment.p1),
            );
            if segments.remove(&key).is_none() {
                segments.insert(key, segment);
            }
        }
    }

    fn polygonize(&self, gf: &GeometryFactory) -> GeosResult<Geometry> {
        let mut polygonizer = Polygonizer::only_polygonal();

        for segment in self.segments.values() {
            let seq = if segment.p0.z.is_nan() && segment.p1.z.is_nan() {
                CoordinateSequence::from_xy(&[segment.p0.to_xy(), segment.p1.to_xy()])
            } else {
                CoordinateSequence::from_xyz(&[segment.p0, segment.p1])
            };
            let seg_geom: Geometry = gf.create_line_string(seq)?.into();
            polygonizer.add(&seg_geom)?;
        }

        if !polygonizer.all_inputs_form_polygons()? {
            return Err(GeosError::topology(
                "CoverageUnion cannot process incorrectly noded inputs.",
            ));
        }

        let mut polygons = polygonizer.get_polygons()?;
        if polygons.len() == 1 {
            return Ok(Geometry::Polygon(polygons.pop().expect("len == 1")));
        }

        Ok(Geometry::MultiPolygon(gf.create_multi_polygon(polygons)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{Coordinate, CoordinateXY};
    use crate::geom::GeometryTypeId;

    fn square_poly(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Polygon {
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
            CoordinateXY::new(x0, y0),
            CoordinateXY::new(x0, y1),
            CoordinateXY::new(x1, y1),
            CoordinateXY::new(x1, y0),
            CoordinateXY::new(x0, y0),
        ]))
        .unwrap()
    }

    #[test]
    fn coverage_union_grid_holes_and_empty_inputs() {
        let gf = GeometryFactory::new();

        // 2x2 valid polygonal grid -> single 2x2 Polygon
        let mut squares = Vec::new();
        for ix in 0..2 {
            for iy in 0..2 {
                let x = ix as f64;
                let y = iy as f64;
                squares.push(square_poly(&gf, x, y, x + 1.0, y + 1.0));
            }
        }
        let cov: Geometry = gf.create_multi_polygon(squares).into();
        let merged = CoverageUnion::union(&cov).unwrap();
        assert_eq!(merged.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((merged.area() - 4.0).abs() < 1e-12);
        assert!(!merged.has_z());

        // Polygon with hole + polygon filling the hole -> hole disappears!
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(2.0, 8.0),
                CoordinateXY::new(8.0, 8.0),
                CoordinateXY::new(8.0, 2.0),
                CoordinateXY::new(2.0, 2.0),
            ]))
            .unwrap();
        let outer = gf.create_polygon(shell, vec![hole]).unwrap();
        let fill = square_poly(&gf, 2.0, 2.0, 8.0, 8.0);
        let donut_filled: Geometry = gf.create_multi_polygon(vec![outer, fill]).into();
        let filled = CoverageUnion::union(&donut_filled).unwrap();
        assert_eq!(filled.geometry_type_id(), GeometryTypeId::Polygon);
        assert_eq!(filled.as_polygon().unwrap().num_interior_rings(), 0);
        assert!((filled.area() - 100.0).abs() < 1e-12);

        // Empty MultiPolygon -> MULTIPOLYGON EMPTY
        let empty_mp: Geometry = gf.create_empty_multi_polygon().into();
        let u_empty = CoverageUnion::union(&empty_mp).unwrap();
        assert_eq!(u_empty.geometry_type_id(), GeometryTypeId::MultiPolygon);
        assert!(u_empty.is_empty());
    }

    #[test]
    fn coverage_union_preserves_z_and_rejects_invalid_inputs() {
        let gf = GeometryFactory::new();

        // 3D adjacent polygons preserve Z ordinates
        let p_left = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xyz(&[
                Coordinate::new_xyz(0.0, 0.0, 5.0),
                Coordinate::new_xyz(1.0, 0.0, 5.0),
                Coordinate::new_xyz(1.0, 1.0, 5.0),
                Coordinate::new_xyz(0.0, 1.0, 5.0),
                Coordinate::new_xyz(0.0, 0.0, 5.0),
            ]))
            .unwrap();
        let p_right = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xyz(&[
                Coordinate::new_xyz(1.0, 0.0, 5.0),
                Coordinate::new_xyz(2.0, 0.0, 5.0),
                Coordinate::new_xyz(2.0, 1.0, 5.0),
                Coordinate::new_xyz(1.0, 1.0, 5.0),
                Coordinate::new_xyz(1.0, 0.0, 5.0),
            ]))
            .unwrap();
        let cov_z: Geometry = gf.create_multi_polygon(vec![p_left, p_right]).into();
        let merged_z = CoverageUnion::union(&cov_z).unwrap();
        assert!(merged_z.has_z());
        assert!((merged_z.area() - 2.0).abs() < 1e-12);

        // Non-polygonal geometry -> IllegalArgument
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        assert!(matches!(
            CoverageUnion::union(&pt),
            Err(GeosError::IllegalArgument(_))
        ));

        // Overlapping identical polygons -> area mismatch Topology error
        let p1 = square_poly(&gf, 0.0, 0.0, 10.0, 10.0);
        let p2 = square_poly(&gf, 0.0, 0.0, 10.0, 10.0);
        let overlap_dup: Geometry = gf.create_multi_polygon(vec![p1.clone(), p2]).into();
        let err_dup = CoverageUnion::union(&overlap_dup).unwrap_err();
        assert!(matches!(err_dup, GeosError::Topology { .. }));
        assert!(err_dup.message().contains("overlapping"));

        // Nested overlapping squares -> Polygonizer turns inner into hole -> area mismatch
        let inner = square_poly(&gf, 2.0, 2.0, 8.0, 8.0);
        let overlap_nested: Geometry = gf.create_multi_polygon(vec![p1, inner]).into();
        let err_nested = CoverageUnion::union(&overlap_nested).unwrap_err();
        assert!(matches!(err_nested, GeosError::Topology { .. }));
        assert!(err_nested.message().contains("overlapping"));

        // Incorrectly noded crossing rings sharing segment (0,0)-(1,0):
        // cancelling (0,0)-(1,0) leaves a self-intersecting ring -> all_inputs_form_polygons() == false
        let p_horiz = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(2.0, 1.0),
                CoordinateXY::new(0.0, 1.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let p_vert = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(1.0, 2.0),
                CoordinateXY::new(0.0, 2.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let misnoded: Geometry = gf.create_multi_polygon(vec![p_horiz, p_vert]).into();
        let err_misnoded = CoverageUnion::union(&misnoded).unwrap_err();
        assert!(matches!(err_misnoded, GeosError::Topology { .. }));
        assert!(err_misnoded.message().contains("incorrectly noded"));
    }

    #[test]
    fn coverage_union_400_cell_grid_and_multithreaded_determinism() {
        let run = || -> (usize, f64) {
            let gf = GeometryFactory::new();
            let mut cells = Vec::with_capacity(400);
            for ix in 0..20 {
                for iy in 0..20 {
                    let x = ix as f64;
                    let y = iy as f64;
                    cells.push(square_poly(&gf, x, y, x + 1.0, y + 1.0));
                }
            }
            let grid: Geometry = gf.create_multi_polygon(cells).into();
            let merged = CoverageUnion::union(&grid).unwrap();
            assert_eq!(merged.geometry_type_id(), GeometryTypeId::Polygon);
            (merged.num_points(), merged.area())
        };

        let baseline = run();
        assert!((baseline.1 - 400.0).abs() < 1e-10);

        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }
}
