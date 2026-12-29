//! Structure-based geometry validity repair (`geos::geom::util::GeometryFixer`)
//! matching GEOS 3.15.1 (`include/geos/geom/util/GeometryFixer.h` and
//! `src/geom/util/GeometryFixer.cpp`).

use crate::buffer::BufferOp;
use crate::core::{Coordinate, GeosError, GeosResult};
use crate::geom::{
    Geometry, GeometryCollection, GeometryFactory, GeometryRef, GeometryTypeId, LineString,
    LinearRing, MultiLineString, MultiPoint, MultiPolygon, Point, Polygon, RepeatedPointRemover,
};
use crate::overlay::{OverlayNGRobust, UnaryUnionOp};
use crate::relate::PreparedGeometryFactory;

/// Fixes a [`Geometry`] to be OGC-valid while preserving as much of the
/// original shape and location as possible (`geos::geom::util::GeometryFixer`).
///
/// Unlike [`crate::ops::MakeValid`] (which uses linework noding), `GeometryFixer`
/// repairs geometries structurally:
/// - Non-finite X/Y vertices and consecutive repeated vertices are removed.
/// - `LinearRing`s that remain invalid are converted to `LineString`s.
/// - `Polygon` shells and holes are individually repaired via zero-distance
///   buffer in both orientations (`BufferOp::buffer_by_zero(..., true)`),
///   holes intersecting the shell are subtracted, and holes disjoint from the
///   shell are promoted to exterior shells and unioned.
/// - `MultiPolygon` components are each repaired and then unioned to remove
///   overlaps.
/// - Collapsed lines and polygons are either converted to empty geometries
///   (`keep_collapsed = false`, default) or kept as valid lower-dimensional
///   geometries (`keep_collapsed = true`).
#[derive(Debug, Clone, Copy)]
pub struct GeometryFixer<'a> {
    geom: GeometryRef<'a>,
    factory: GeometryFactory,
    is_keep_collapsed: bool,
}

impl<'a> GeometryFixer<'a> {
    /// Creates a new [`GeometryFixer`] for `geom` with `keep_collapsed = false`.
    #[inline]
    pub const fn new(geom: &'a Geometry) -> Self {
        Self::from_ref(geom.as_ref())
    }

    /// Creates a new [`GeometryFixer`] from a borrowed [`GeometryRef`] with
    /// `keep_collapsed = false`.
    #[inline]
    pub const fn from_ref(geom: GeometryRef<'a>) -> Self {
        Self {
            geom,
            factory: geom.factory(),
            is_keep_collapsed: false,
        }
    }

    /// Static convenience wrapper fixing `geom` with default settings
    /// (`keep_collapsed = false`, matching `GeometryFixer::fix`).
    #[inline]
    pub fn fix(geom: &Geometry) -> GeosResult<Geometry> {
        GeometryFixer::new(geom).get_result()
    }

    /// Static convenience wrapper fixing `geom` with an explicit
    /// `is_keep_collapsed` setting.
    #[inline]
    pub fn fix_with_keep_collapsed(
        geom: &Geometry,
        is_keep_collapsed: bool,
    ) -> GeosResult<Geometry> {
        GeometryFixer::new(geom)
            .with_keep_collapsed(is_keep_collapsed)
            .get_result()
    }

    /// Sets whether collapsed geometries are converted to empty (`false`,
    /// default) or kept as valid lower-dimensional geometries (`true`)
    /// (`GeometryFixer::setKeepCollapsed`).
    #[inline]
    pub fn set_keep_collapsed(&mut self, is_keep_collapsed: bool) {
        self.is_keep_collapsed = is_keep_collapsed;
    }

    /// Builder-style configuration for [`Self::set_keep_collapsed`].
    #[inline]
    pub const fn with_keep_collapsed(mut self, is_keep_collapsed: bool) -> Self {
        self.is_keep_collapsed = is_keep_collapsed;
        self
    }

    /// Returns whether collapsed geometries are preserved as lower-dimensional
    /// geometries.
    #[inline]
    pub const fn is_keep_collapsed(&self) -> bool {
        self.is_keep_collapsed
    }

    /// Computes and returns the fixed [`Geometry`] (`GeometryFixer::getResult`).
    pub fn get_result(&self) -> GeosResult<Geometry> {
        // Truly empty collections (0 elements) are simply copied.
        // Atomic geometries and collections with elements are evaluated per element.
        if self.geom.num_geometries() == 0 {
            return Ok(self.geom.to_owned_geometry());
        }

        match self.geom {
            GeometryRef::Point(pt) => Ok(self.fix_point(pt).into()),
            GeometryRef::LinearRing(lr) => self.fix_linear_ring(lr),
            GeometryRef::LineString(ls) => self.fix_line_string(ls),
            GeometryRef::Polygon(poly) => self.fix_polygon(poly),
            GeometryRef::MultiPoint(mp) => Ok(self.fix_multi_point(mp)),
            GeometryRef::MultiLineString(mls) => self.fix_multi_line_string(mls),
            GeometryRef::MultiPolygon(mp) => self.fix_multi_polygon(mp),
            GeometryRef::GeometryCollection(gc) => self.fix_collection(gc),
            _ => Err(GeosError::unsupported_operation(
                "GeometryFixer::getResult called on unknown geometry type",
            )),
        }
    }

    // ------------------------------------------------------------------------
    // Point & MultiPoint
    // ------------------------------------------------------------------------

    fn fix_point(&self, pt: &Point) -> Point {
        self.fix_point_element(pt)
            .unwrap_or_else(|| self.factory.create_empty_point(false, false))
    }

    fn fix_point_element(&self, pt: &Point) -> Option<Point> {
        if pt.is_empty() || !Self::is_valid_point(pt) {
            return None;
        }
        Some(pt.clone())
    }

    #[inline]
    fn is_valid_point(pt: &Point) -> bool {
        pt.coordinate().is_some_and(|c| c.is_valid())
    }

    fn fix_multi_point(&self, mp: &MultiPoint) -> Geometry {
        let mut pts = Vec::new();
        for pt in mp.geometries() {
            if pt.is_empty() {
                continue;
            }
            if let Some(fixed) = self.fix_point_element(pt) {
                pts.push(fixed);
            }
        }
        self.factory.create_multi_point(pts).into()
    }

    // ------------------------------------------------------------------------
    // LinearRing, LineString & MultiLineString
    // ------------------------------------------------------------------------

    fn fix_linear_ring(&self, lr: &LinearRing) -> GeosResult<Geometry> {
        match self.fix_linear_ring_element(lr)? {
            Some(fixed) => Ok(fixed),
            None => Ok(self.factory.create_empty_linear_ring(false, false).into()),
        }
    }

    fn fix_linear_ring_element(&self, lr: &LinearRing) -> GeosResult<Option<Geometry>> {
        if lr.is_empty() {
            return Ok(None);
        }

        let pts_fix =
            RepeatedPointRemover::remove_repeated_and_invalid_points_seq(lr.coordinates_ro(), 0.0);
        let pts_fix_sz = pts_fix.len();

        if self.is_keep_collapsed {
            if pts_fix_sz == 1 {
                let c = pts_fix.get::<Coordinate>(0);
                return Ok(Some(self.factory.create_point_xyz(c).into()));
            }
            if pts_fix_sz > 1 && pts_fix_sz <= 3 {
                return Ok(Some(self.factory.create_line_string(pts_fix)?.into()));
            }
        }

        // Too short to form a valid closed ring (<= 3 vertices).
        if pts_fix_sz <= LinearRing::MINIMUM_VALID_SIZE {
            return Ok(None);
        }

        let ring = self.factory.create_linear_ring(pts_fix)?;
        // Convert invalid rings (e.g. self-intersecting) into a LineString.
        if !crate::valid::IsValidOp::check_valid_ref(GeometryRef::LinearRing(&ring))? {
            Ok(Some(
                self.factory.create_line_string(ring.coordinates())?.into(),
            ))
        } else {
            Ok(Some(ring.into()))
        }
    }

    fn fix_line_string(&self, ls: &LineString) -> GeosResult<Geometry> {
        match self.fix_line_string_element(ls)? {
            Some(fixed) => Ok(fixed),
            None => Ok(self.factory.create_empty_line_string(false, false).into()),
        }
    }

    fn fix_line_string_element(&self, ls: &LineString) -> GeosResult<Option<Geometry>> {
        if ls.is_empty() {
            return Ok(None);
        }

        let pts_fix =
            RepeatedPointRemover::remove_repeated_and_invalid_points_seq(ls.coordinates_ro(), 0.0);
        let pts_fix_sz = pts_fix.len();

        if self.is_keep_collapsed && pts_fix_sz == 1 {
            let c = pts_fix.get::<Coordinate>(0);
            return Ok(Some(self.factory.create_point_xyz(c).into()));
        }
        if pts_fix_sz <= 1 {
            return Ok(None);
        }
        Ok(Some(self.factory.create_line_string(pts_fix)?.into()))
    }

    fn fix_multi_line_string(&self, mls: &MultiLineString) -> GeosResult<Geometry> {
        let mut fixed: Vec<Geometry> = Vec::new();
        let mut is_mixed = false;

        for line in mls.geometries() {
            if line.is_empty() {
                continue;
            }
            let Some(fixed_line) = self.fix_line_string_element(line)? else {
                continue;
            };
            if fixed_line.geometry_type_id() != GeometryTypeId::LineString {
                is_mixed = true;
            }
            fixed.push(fixed_line);
        }

        if fixed.len() == 1 {
            return Ok(fixed.pop().expect("len == 1"));
        }
        if is_mixed {
            Ok(self.factory.create_geometry_collection(fixed).into())
        } else {
            Ok(self
                .factory
                .create_multi_line_string_from_geometries(fixed)?
                .into())
        }
    }

    // ------------------------------------------------------------------------
    // Polygon & MultiPolygon
    // ------------------------------------------------------------------------

    fn fix_polygon(&self, poly: &Polygon) -> GeosResult<Geometry> {
        match self.fix_polygon_element(poly)? {
            Some(fixed) => Ok(fixed),
            None => Ok(self.factory.create_empty_polygon(false, false).into()),
        }
    }

    fn fix_polygon_element(&self, poly: &Polygon) -> GeosResult<Option<Geometry>> {
        let shell = poly.exterior_ring();
        let fix_shell = self.fix_ring(shell)?;
        if fix_shell.is_empty() {
            if self.is_keep_collapsed {
                let cs = shell.coordinates();
                let line = self.factory.create_line_string(cs)?;
                return Ok(Some(self.fix_line_string(&line)?));
            }
            return Ok(None);
        }

        // No holes: repaired shell is the complete result.
        if poly.num_interior_rings() == 0 {
            return Ok(Some(fix_shell));
        }

        // Fix holes, classify into true holes (intersecting shell) vs external shells.
        let holes_fixed = self.fix_holes(poly)?;
        let (holes, mut shells) = self.classify_holes(&fix_shell, &holes_fixed)?;

        let poly_with_holes = self.difference(&fix_shell, &holes)?;
        if shells.is_empty() {
            return Ok(Some(poly_with_holes));
        }

        // Some holes lay outside the shell and became shells: union all shells together.
        shells.push(&poly_with_holes);
        Ok(Some(self.union_geometry(&shells)?))
    }

    fn fix_holes(&self, poly: &Polygon) -> GeosResult<Vec<Geometry>> {
        let mut holes = Vec::with_capacity(poly.num_interior_rings());
        for hole in poly.interior_rings() {
            let hole_rep = self.fix_ring(hole)?;
            holes.push(hole_rep);
        }
        Ok(holes)
    }

    fn classify_holes<'h>(
        &self,
        shell: &Geometry,
        holes_fixed: &'h [Geometry],
    ) -> GeosResult<(Vec<&'h Geometry>, Vec<&'h Geometry>)> {
        let shell_prep = PreparedGeometryFactory::prepare(shell)?;
        let mut holes = Vec::new();
        let mut shells = Vec::new();

        for hole in holes_fixed {
            if shell_prep.intersects(hole)? {
                holes.push(hole);
            } else {
                shells.push(hole);
            }
        }

        Ok((holes, shells))
    }

    fn difference(&self, shell: &Geometry, holes: &[&Geometry]) -> GeosResult<Geometry> {
        if holes.is_empty() {
            return Ok(shell.clone());
        }
        if holes.len() == 1 {
            return OverlayNGRobust::difference(shell, holes[0]);
        }
        let holes_union = self.union_geometry(holes)?;
        OverlayNGRobust::difference(shell, &holes_union)
    }

    fn union_geometry(&self, polys: &[&Geometry]) -> GeosResult<Geometry> {
        if polys.is_empty() {
            return Ok(self
                .factory
                .create_polygon_with_dim(self.geom.coordinate_dimension() as usize)?
                .into());
        }
        if polys.len() == 1 {
            return Ok(polys[0].clone());
        }

        let op = UnaryUnionOp::from_geometries(polys.iter().copied());
        Ok(op
            .union()?
            .unwrap_or_else(|| self.factory.create_empty_geometry_collection().into()))
    }

    fn fix_ring(&self, ring: &LinearRing) -> GeosResult<Geometry> {
        // Always execute zero-distance buffer in both orientations so self-crossings,
        // repeated vertices, and orientation inversions are repaired consistently.
        let poly: Geometry = self.factory.create_polygon_shell(ring.clone())?.into();
        BufferOp::buffer_by_zero(&poly, true)
    }

    fn fix_multi_polygon(&self, mp: &MultiPolygon) -> GeosResult<Geometry> {
        let mut polys: Vec<Geometry> = Vec::new();

        for poly in mp.geometries() {
            if let Some(poly_fix) = self.fix_polygon_element(poly)? {
                if !poly_fix.is_empty() {
                    polys.push(poly_fix);
                }
            }
        }

        if polys.is_empty() {
            return Ok(self.factory.create_empty_multi_polygon().into());
        }

        let polys_geom: Geometry = self.factory.create_geometry_collection(polys).into();
        OverlayNGRobust::unary_union(&polys_geom)
    }

    // ------------------------------------------------------------------------
    // GeometryCollection
    // ------------------------------------------------------------------------

    fn fix_collection(&self, gc: &GeometryCollection) -> GeosResult<Geometry> {
        let mut geoms = Vec::with_capacity(gc.num_geometries());
        for sub in gc.geometries() {
            // Matches GEOS 3.15.1 GeometryFixer::fixCollection calling static GeometryFixer::fix.
            geoms.push(Self::fix(sub)?);
        }
        Ok(self.factory.create_geometry_collection(geoms).into())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::valid::IsValidOp;

    fn make_ring(gf: &GeometryFactory, pts: &[(f64, f64)]) -> LinearRing {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_linear_ring(CoordinateSequence::from_xy(&coords))
            .unwrap()
    }

    fn make_poly(gf: &GeometryFactory, shell: &[(f64, f64)], holes: &[&[(f64, f64)]]) -> Polygon {
        let ext = make_ring(gf, shell);
        let ints = holes.iter().map(|h| make_ring(gf, h)).collect();
        gf.create_polygon(ext, ints).unwrap()
    }

    #[test]
    fn fix_points_and_multipoints_removes_invalid_and_empty() {
        let gf = GeometryFactory::new();

        let nan_pt: Geometry = gf.create_point_xy(CoordinateXY::new(f64::NAN, 1.0)).into();
        let fixed_nan = GeometryFixer::fix(&nan_pt).unwrap();
        assert!(fixed_nan.is_empty());
        assert_eq!(fixed_nan.geometry_type_id(), GeometryTypeId::Point);

        let inf_pt = gf.create_point_xy(CoordinateXY::new(f64::INFINITY, 2.0));
        let valid_pt = gf.create_point_xy(CoordinateXY::new(3.0, 4.0));
        let empty_pt = gf.create_empty_point(false, false);
        let mp: Geometry = gf
            .create_multi_point(vec![inf_pt, valid_pt, empty_pt])
            .into();
        let fixed_mp = GeometryFixer::fix(&mp).unwrap();
        assert!(IsValidOp::check_valid(&fixed_mp).unwrap());
        assert_eq!(fixed_mp.geometry_type_id(), GeometryTypeId::MultiPoint);
        assert_eq!(fixed_mp.num_geometries(), 1);
        assert_eq!(fixed_mp.coordinate(), Some(CoordinateXY::new(3.0, 4.0)));
    }

    #[test]
    fn fix_linestring_and_linear_ring_and_multilinestring_keep_collapsed() {
        let gf = GeometryFactory::new();

        // LineString with only repeated points (1 unique point)
        let dup_ls = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 6.0),
                CoordinateXY::new(5.0, 6.0),
                CoordinateXY::new(f64::NAN, 6.0),
            ]))
            .unwrap();
        let dup_ls_geom: Geometry = dup_ls.clone().into();

        let dropped = GeometryFixer::fix(&dup_ls_geom).unwrap();
        assert!(dropped.is_empty());
        assert_eq!(dropped.geometry_type_id(), GeometryTypeId::LineString);

        let kept = GeometryFixer::fix_with_keep_collapsed(&dup_ls_geom, true).unwrap();
        assert_eq!(kept.geometry_type_id(), GeometryTypeId::Point);
        assert_eq!(kept.coordinate(), Some(CoordinateXY::new(5.0, 6.0)));

        // Self-intersecting LinearRing converts to LineString
        let bowtie_ring: Geometry = make_ring(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 10.0),
                (10.0, 0.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
        )
        .into();
        let fixed_ring = GeometryFixer::fix(&bowtie_ring).unwrap();
        assert!(IsValidOp::check_valid(&fixed_ring).unwrap());
        assert_eq!(fixed_ring.geometry_type_id(), GeometryTypeId::LineString);

        // Short 3-vertex closed LinearRing: dropped when keep_collapsed=false, LineString when true
        let short_ring: Geometry = make_ring(&gf, &[(0.0, 0.0), (5.0, 0.0), (0.0, 0.0)]).into();
        let fixed_short_drop = GeometryFixer::fix(&short_ring).unwrap();
        assert!(fixed_short_drop.is_empty());
        assert_eq!(
            fixed_short_drop.geometry_type_id(),
            GeometryTypeId::LinearRing
        );
        let fixed_short_keep = GeometryFixer::fix_with_keep_collapsed(&short_ring, true).unwrap();
        assert_eq!(
            fixed_short_keep.geometry_type_id(),
            GeometryTypeId::LineString
        );

        // MultiLineString with one valid line and one collapsed line
        let valid_ls = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap();
        let mls: Geometry = gf.create_multi_line_string(vec![dup_ls, valid_ls]).into();

        // keep_collapsed=false -> single surviving LineString unwrapped
        let fixed_mls_drop = GeometryFixer::fix(&mls).unwrap();
        assert_eq!(
            fixed_mls_drop.geometry_type_id(),
            GeometryTypeId::LineString
        );
        assert!((fixed_mls_drop.length() - 10.0).abs() < 1e-10);

        // keep_collapsed=true -> mixed GeometryCollection(Point, LineString)
        let fixed_mls_keep = GeometryFixer::fix_with_keep_collapsed(&mls, true).unwrap();
        assert_eq!(
            fixed_mls_keep.geometry_type_id(),
            GeometryTypeId::GeometryCollection
        );
        assert_eq!(fixed_mls_keep.num_geometries(), 2);
    }

    #[test]
    fn fix_polygon_bowtie_collapsed_and_hole_classification() {
        let gf = GeometryFactory::new();

        // 1. Bowtie polygon -> MultiPolygon of 2 triangles (area 50)
        let bowtie: Geometry = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 10.0),
                (10.0, 0.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
            &[],
        )
        .into();
        let fixed_bowtie = GeometryFixer::fix(&bowtie).unwrap();
        assert!(IsValidOp::check_valid(&fixed_bowtie).unwrap());
        assert_eq!(
            fixed_bowtie.geometry_type_id(),
            GeometryTypeId::MultiPolygon
        );
        assert_eq!(fixed_bowtie.num_geometries(), 2);
        assert!((fixed_bowtie.area() - 50.0).abs() < 1e-10);

        // 2. Collapsed zero-area polygon (collinear line): empty Polygon vs LineString
        let flat: Geometry =
            make_poly(&gf, &[(0.0, 0.0), (5.0, 0.0), (10.0, 0.0), (0.0, 0.0)], &[]).into();
        let flat_drop = GeometryFixer::fix(&flat).unwrap();
        assert!(flat_drop.is_empty());
        assert_eq!(flat_drop.geometry_type_id(), GeometryTypeId::Polygon);

        let flat_keep = GeometryFixer::fix_with_keep_collapsed(&flat, true).unwrap();
        assert!(IsValidOp::check_valid(&flat_keep).unwrap());
        assert_eq!(flat_keep.geometry_type_id(), GeometryTypeId::LineString);
        assert!((flat_keep.length() - 20.0).abs() < 1e-10);

        // 3. Polygon with one overlapping hole (subtracted) and one external hole (promoted to shell!)
        // Shell: [0, 10]^2 (area 100)
        // Hole 1: [5, 12] x [2, 8] -> overlaps [5, 10] x [2, 8] (area 30 subtracted => 70)
        // Hole 2: [20, 24] x [0, 4] -> outside shell (promoted to shell of area 16)
        // Expected total area = 70 + 16 = 86, MultiPolygon with 2 polygons.
        let weird_holes: Geometry = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
            &[
                &[(5.0, 2.0), (12.0, 2.0), (12.0, 8.0), (5.0, 8.0), (5.0, 2.0)],
                &[
                    (20.0, 0.0),
                    (24.0, 0.0),
                    (24.0, 4.0),
                    (20.0, 4.0),
                    (20.0, 0.0),
                ],
            ],
        )
        .into();
        let fixed_holes = GeometryFixer::fix(&weird_holes).unwrap();
        assert!(IsValidOp::check_valid(&fixed_holes).unwrap());
        assert_eq!(fixed_holes.geometry_type_id(), GeometryTypeId::MultiPolygon);
        assert_eq!(fixed_holes.num_geometries(), 2);
        assert!((fixed_holes.area() - 86.0).abs() < 1e-9);
    }

    #[test]
    fn fix_multipolygon_overlapping_collection_and_empty_and_curved_rejection() {
        let gf = GeometryFactory::new();

        // Overlapping MultiPolygon -> unioned into single valid Polygon (area 150)
        let p1 = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
            &[],
        );
        let p2 = make_poly(
            &gf,
            &[
                (5.0, 0.0),
                (15.0, 0.0),
                (15.0, 10.0),
                (5.0, 10.0),
                (5.0, 0.0),
            ],
            &[],
        );
        let mp: Geometry = gf.create_multi_polygon(vec![p1, p2]).into();
        let fixed_mp = GeometryFixer::fix(&mp).unwrap();
        assert!(IsValidOp::check_valid(&fixed_mp).unwrap());
        assert_eq!(fixed_mp.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((fixed_mp.area() - 150.0).abs() < 1e-9);

        // Empty MultiPolygon -> copied empty MultiPolygon
        let empty_mp: Geometry = gf.create_empty_multi_polygon().into();
        let fixed_empty_mp = GeometryFixer::fix(&empty_mp).unwrap();
        assert!(fixed_empty_mp.is_empty());
        assert_eq!(
            fixed_empty_mp.geometry_type_id(),
            GeometryTypeId::MultiPolygon
        );

        // GeometryCollection with invalid elements
        let bowtie: Geometry = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 10.0),
                (10.0, 0.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
            &[],
        )
        .into();
        let nan_pt: Geometry = gf.create_point_xy(CoordinateXY::new(f64::NAN, 0.0)).into();
        let gc: Geometry = gf.create_geometry_collection(vec![bowtie, nan_pt]).into();
        let fixed_gc = GeometryFixer::fix(&gc).unwrap();
        assert!(IsValidOp::check_valid(&fixed_gc).unwrap());
        assert_eq!(
            fixed_gc.geometry_type_id(),
            GeometryTypeId::GeometryCollection
        );
        assert!((fixed_gc.area() - 50.0).abs() < 1e-9);

        // Non-empty curved geometry returns UnsupportedOperation cleanly
        let arc: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert!(matches!(
            GeometryFixer::fix(&arc),
            Err(GeosError::UnsupportedOperation(_))
        ));
    }
}
