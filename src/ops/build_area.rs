//! Area construction from arbitrary constituent linework
//! (`geos::operation::polygonize::BuildArea`) matching GEOS 3.15.1
//! (`include/geos/operation/polygonize/BuildArea.h` and
//! `src/operation/polygonize/BuildArea.cpp`).

use std::cmp::Ordering;

use crate::core::GeosResult;
use crate::geom::{Geometry, LinearRing, MultiPolygon, Polygon};
use crate::overlay::CascadedPolygonUnion;
use crate::polygonize::Polygonizer;

/// Creates an areal geometry formed by the constituent linework of a given
/// [`Geometry`] (`geos::operation::polygonize::BuildArea`).
///
/// The return type can be a `Polygon`, a `MultiPolygon`, or an empty
/// `GeometryCollection` if the input linework forms no polygons. Inputs may be
/// `LineString`, `MultiLineString`, `Polygon`, `MultiPolygon`, or
/// `GeometryCollection`.
///
/// Nested rings alternate between shells and holes (faces with an even number
/// of enclosing ancestors are retained as shells and unioned via
/// [`CascadedPolygonUnion`] to dissolve shared edges), matching PostGIS
/// `ST_BuildArea()` and GEOS 3.15.1 `BuildArea`.
#[derive(Debug, Clone, Copy, Default)]
pub struct BuildArea;

struct Face {
    poly_idx: usize,
    env_area: f64,
    parent: Option<usize>,
}

impl BuildArea {
    /// Creates a new [`BuildArea`] operator.
    #[inline]
    pub const fn new() -> Self {
        Self
    }

    /// Static convenience wrapper building an areal geometry from `geom`.
    #[inline]
    pub fn build_area(geom: &Geometry) -> GeosResult<Geometry> {
        Self::new().build(geom)
    }

    /// Returns the area built from the constituent linework of `geom`
    /// (`BuildArea::build`).
    pub fn build(&self, geom: &Geometry) -> GeosResult<Geometry> {
        let mut polygonizer = Polygonizer::new();
        polygonizer.add(geom)?;
        let mut polys = polygonizer.get_polygons()?;

        // No polygons formed: return empty GeometryCollection with input SRID.
        if polys.is_empty() {
            let mut empty_gc: Geometry = geom.factory().create_empty_geometry_collection().into();
            empty_gc.set_srid(geom.srid());
            return Ok(empty_gc);
        }

        // Single polygon formed: return directly with input SRID.
        if polys.len() == 1 {
            let mut ret: Geometry = polys.pop().expect("len == 1").into();
            ret.set_srid(geom.srid());
            return Ok(ret);
        }

        // Polygonizer returns one face per topological face, so holes also appear
        // as faces. Build parent-child containment links and keep only faces with
        // an even number of ancestors (L0 = shell, L1 = hole, L2 = island, ...).
        let mut faces: Vec<Face> = polys
            .iter()
            .enumerate()
            .map(|(poly_idx, poly)| Face {
                poly_idx,
                env_area: poly.envelope_internal().area(),
                parent: None,
            })
            .collect();

        find_face_holes(&polys, &mut faces);

        let tmp = collect_faces_with_even_ancestors(&polys, &faces, geom);

        // Dissolve any shared edges across retained faces in a single cascaded union.
        let mut shp = match CascadedPolygonUnion::union_multi_polygon(&tmp)? {
            Some(g) => g,
            None => geom.factory().create_empty_geometry_collection().into(),
        };
        shp.set_srid(geom.srid());
        Ok(shp)
    }
}

/// Counts ancestors of `faces[idx]`.
#[inline]
fn count_parents(faces: &[Face], mut idx: usize) -> usize {
    let mut pcount = 0;
    while let Some(parent) = faces[idx].parent {
        pcount += 1;
        idx = parent;
    }
    pcount
}

/// Tests whether two closed [`LinearRing`]s have identical 2D vertex cycles in
/// either forward or backward traversal order (`ringsEqualAnyDirection`).
fn rings_equal_any_direction(r1: &LinearRing, r2: &LinearRing) -> bool {
    let cs1 = r1.coordinates_ro();
    let cs2 = r2.coordinates_ro();

    let npoints = cs1.len();
    if npoints != cs2.len() {
        return false;
    }

    if npoints == 0 {
        return true;
    }

    if r1.envelope_internal() != r2.envelope_internal() {
        return false;
    }

    // Ignore the closing vertex since it repeats the first vertex.
    let npoints = npoints - 1;
    if npoints == 0 {
        return true;
    }

    let first_point = cs1.get_xy(0);
    let Some(raw_offset) = cs2.index_of(&first_point) else {
        return false;
    };
    let offset = raw_offset % npoints;

    // Check forward traversal (skip index 0, already matched).
    let mut equal = true;
    for i in 1..npoints {
        let j = (i + offset) % npoints;
        if cs1.get_xy(i) != cs2.get_xy(j) {
            equal = false;
            break;
        }
    }
    if equal {
        return true;
    }

    // Check backward traversal (skip index 0, already matched).
    equal = true;
    for i in 1..npoints {
        let j = if i <= offset {
            offset - i
        } else {
            npoints - (i - offset)
        };
        if cs1.get_xy(i) != cs2.get_xy(j) {
            equal = false;
            break;
        }
    }

    equal
}

/// Links each face that matches a hole of a larger-envelope face as its child
/// (`findFaceHoles`).
fn find_face_holes(polys: &[Polygon], faces: &mut [Face]) {
    // Sort by decreasing envelope area so every hole appears strictly after its shell.
    faces.sort_by(|a, b| {
        b.env_area
            .partial_cmp(&a.env_area)
            .unwrap_or(Ordering::Equal)
    });

    let nfaces = faces.len();
    for i in 0..nfaces {
        let poly_i = &polys[faces[i].poly_idx];
        let nholes = poly_i.num_interior_rings();
        for h in 0..nholes {
            let Some(hole) = poly_i.interior_ring_n(h) else {
                continue;
            };
            for j in (i + 1)..nfaces {
                if faces[j].parent.is_some() {
                    continue;
                }
                let shell = polys[faces[j].poly_idx].exterior_ring();
                if rings_equal_any_direction(shell, hole) {
                    faces[j].parent = Some(i);
                    break;
                }
            }
        }
    }
}

/// Collects all faces with an even number of ancestors into a [`MultiPolygon`]
/// (`collectFacesWithEvenAncestors`).
fn collect_faces_with_even_ancestors(
    polys: &[Polygon],
    faces: &[Face],
    exemplar: &Geometry,
) -> MultiPolygon {
    let mut even_polys = Vec::new();
    for (idx, face) in faces.iter().enumerate() {
        if count_parents(faces, idx) % 2 == 1 {
            continue;
        }
        even_polys.push(polys[face.poly_idx].clone());
    }
    exemplar.factory().create_multi_polygon(even_polys)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::{GeometryFactory, GeometryTypeId, LineString};
    use crate::valid::IsValidOp;

    fn make_line(gf: &GeometryFactory, pts: &[(f64, f64)]) -> LineString {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_line_string(CoordinateSequence::from_xy(&coords))
            .unwrap()
    }

    fn make_ring(gf: &GeometryFactory, pts: &[(f64, f64)]) -> LinearRing {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_linear_ring(CoordinateSequence::from_xy(&coords))
            .unwrap()
    }

    fn rect_ring_line(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> LineString {
        make_line(gf, &[(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)])
    }

    #[test]
    fn build_area_empty_and_unclosed_lines_return_empty_collection_preserving_srid() {
        let gf = GeometryFactory::with_srid(3857);

        let open: Geometry = make_line(&gf, &[(0.0, 0.0), (10.0, 0.0), (10.0, 10.0)]).into();
        let res = BuildArea::build_area(&open).unwrap();
        assert!(res.is_empty());
        assert_eq!(res.geometry_type_id(), GeometryTypeId::GeometryCollection);
        assert_eq!(res.srid(), 3857);

        let empty_mls: Geometry = gf.create_empty_multi_line_string().into();
        let res_empty = BuildArea::new().build(&empty_mls).unwrap();
        assert!(res_empty.is_empty());
        assert_eq!(
            res_empty.geometry_type_id(),
            GeometryTypeId::GeometryCollection
        );
        assert_eq!(res_empty.srid(), 3857);
    }

    #[test]
    fn build_area_single_ring_and_adjacent_faces_dissolve_shared_edge() {
        let gf = GeometryFactory::with_srid(4326);

        // Single closed ring -> Polygon
        let single: Geometry = rect_ring_line(&gf, 0.0, 0.0, 10.0, 10.0).into();
        let p = BuildArea::build_area(&single).unwrap();
        assert_eq!(p.geometry_type_id(), GeometryTypeId::Polygon);
        assert_eq!(p.srid(), 4326);
        assert!((p.area() - 100.0).abs() < 1e-10);
        assert!(IsValidOp::check_valid(&p).unwrap());

        // Two adjacent 10x10 squares sharing x = 10 -> dissolved into single 20x10 Polygon
        let mls: Geometry = gf
            .create_multi_line_string(vec![
                make_line(&gf, &[(0.0, 0.0), (10.0, 0.0)]),
                make_line(&gf, &[(10.0, 0.0), (20.0, 0.0)]),
                make_line(&gf, &[(20.0, 0.0), (20.0, 10.0)]),
                make_line(&gf, &[(20.0, 10.0), (10.0, 10.0)]),
                make_line(&gf, &[(10.0, 10.0), (0.0, 10.0)]),
                make_line(&gf, &[(0.0, 10.0), (0.0, 0.0)]),
                make_line(&gf, &[(10.0, 0.0), (10.0, 10.0)]),
            ])
            .into();
        let merged = BuildArea::build_area(&mls).unwrap();
        assert_eq!(merged.geometry_type_id(), GeometryTypeId::Polygon);
        assert_eq!(merged.srid(), 4326);
        assert!((merged.area() - 200.0).abs() < 1e-10);
        assert!(IsValidOp::check_valid(&merged).unwrap());
    }

    #[test]
    fn build_area_concentric_nesting_alternates_shells_and_holes() {
        let gf = GeometryFactory::with_srid(26910);

        // 4 nested concentric squares:
        // L0: [0, 20]^2 -> area 400 (even: shell)
        // L1: [2, 18]^2 -> area 256 (odd: hole in L0)
        // L2: [4, 16]^2 -> area 144 (even: island shell inside L1)
        // L3: [6, 14]^2 -> area 64  (odd: hole in L2)
        // Expected total area = (400 - 256) + (144 - 64) = 144 + 80 = 224.
        let mls: Geometry = gf
            .create_multi_line_string(vec![
                rect_ring_line(&gf, 0.0, 0.0, 20.0, 20.0),
                rect_ring_line(&gf, 2.0, 2.0, 18.0, 18.0),
                rect_ring_line(&gf, 4.0, 4.0, 16.0, 16.0),
                rect_ring_line(&gf, 6.0, 6.0, 14.0, 14.0),
            ])
            .into();

        let area = BuildArea::build_area(&mls).unwrap();
        assert_eq!(area.geometry_type_id(), GeometryTypeId::MultiPolygon);
        assert_eq!(area.num_geometries(), 2);
        assert_eq!(area.srid(), 26910);
        assert!((area.area() - 224.0).abs() < 1e-10);
        assert!(IsValidOp::check_valid(&area).unwrap());
    }

    #[test]
    fn rings_equal_any_direction_handles_rotations_reversals_and_mismatches() {
        let gf = GeometryFactory::new();

        let r_base = make_ring(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
        );
        let r_rotated = make_ring(
            &gf,
            &[
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
            ],
        );
        let r_reversed_rotated = make_ring(
            &gf,
            &[
                (10.0, 0.0),
                (0.0, 0.0),
                (0.0, 10.0),
                (10.0, 10.0),
                (10.0, 0.0),
            ],
        );
        let r_different = make_ring(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (1.0, 10.0),
                (0.0, 0.0),
            ],
        );

        assert!(rings_equal_any_direction(&r_base, &r_base));
        assert!(rings_equal_any_direction(&r_base, &r_rotated));
        assert!(rings_equal_any_direction(&r_base, &r_reversed_rotated));
        assert!(!rings_equal_any_direction(&r_base, &r_different));
    }
}
