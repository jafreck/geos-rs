//! High-level overlay entry point with combine-disjoint optimization and
//! heterogeneous `GeometryCollection` support
//! (`include/geos/geom/HeuristicOverlay.h`, `src/geom/HeuristicOverlay.cpp`).

use crate::core::{Dimension, GeosError, GeosResult};
use crate::geom::{
    Geometry, GeometryFactory, GeometryRef, GeometryTypeId, LineString, Point, Polygon,
};

use crate::overlay::overlayng::label::OverlayOpCode;
use crate::overlay::overlayng::robust::OverlayNGRobust;
use crate::overlay::overlayng::util::OverlayUtil;

// ============================================================================
// HeuristicOverlay
// ============================================================================

fn has_single_non_empty_element(geom: GeometryRef<'_>) -> bool {
    if geom.geometry_type_id() != GeometryTypeId::GeometryCollection {
        return !geom.is_empty();
    }
    let mut found_non_empty = false;
    let num_geoms = geom.num_geometries();
    for i in 0..num_geoms {
        if let Some(sub) = geom.geometry_n(i) {
            if has_single_non_empty_element(sub) {
                if found_non_empty {
                    return false;
                }
                found_non_empty = true;
            }
        }
    }
    found_non_empty
}

fn is_combinable(g0: &Geometry, g1: &Geometry) -> bool {
    if g0.is_empty() && g1.is_empty() {
        return false;
    }
    if g0.envelope_internal().intersects(g1.envelope_internal()) {
        return false;
    }
    has_single_non_empty_element(g0.as_ref()) && has_single_non_empty_element(g1.as_ref())
}

fn extract_elements(g: GeometryRef<'_>, v: &mut Vec<Geometry>) {
    if g.is_collection() {
        let num_geoms = g.num_geometries();
        for i in 0..num_geoms {
            if let Some(sub) = g.geometry_n(i) {
                extract_elements(sub, v);
            }
        }
    } else if !g.is_empty() {
        v.push(g.to_owned_geometry());
    }
}

fn combine_reduced(g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry> {
    let mut v = Vec::with_capacity(g0.num_geometries() + g1.num_geometries());
    extract_elements(g0.as_ref(), &mut v);
    extract_elements(g1.as_ref(), &mut v);
    g0.factory().build_geometry(v)
}

fn is_handled_by_overlay_ng(geom: &Geometry) -> bool {
    if geom.is_mixed_dimension() && !geom.is_empty() {
        return false;
    }
    if geom.geometry_type_id() == GeometryTypeId::GeometryCollection
        && geom.dimension() == Dimension::A
    {
        return false;
    }
    true
}

/// Applies an overlay operation to optional geometry operands `(g0, g1)` with the
/// combine-disjoint optimization, heterogeneous `GeometryCollection` support via
/// [`StructuredCollection`], and [`OverlayNGRobust`] fallback (`geos::geom::HeuristicOverlay`).
///
/// - If both `g0` and `g1` are `None`, returns `Ok(None)`.
/// - If exactly one operand is `Some`, performs a robust unary union on it.
/// - If both are `Some`, performs the requested binary overlay operation.
pub fn heuristic_overlay(
    g0: Option<&Geometry>,
    g1: Option<&Geometry>,
    op_code: OverlayOpCode,
) -> GeosResult<Option<Geometry>> {
    match (g0, g1) {
        (None, None) => Ok(None),
        (None, Some(b)) => OverlayNGRobust::unary_union(b).map(Some),
        (Some(a), None) => OverlayNGRobust::unary_union(a).map(Some),
        (Some(a), Some(b)) => heuristic_overlay_binary(a, b, op_code).map(Some),
    }
}

/// Binary convenience wrapper for [`heuristic_overlay`] when both operands are present.
pub fn heuristic_overlay_binary(
    g0: &Geometry,
    g1: &Geometry,
    op_code: OverlayOpCode,
) -> GeosResult<Geometry> {
    if matches!(op_code, OverlayOpCode::Union | OverlayOpCode::SymDifference)
        && is_combinable(g0, g1)
    {
        return combine_reduced(g0, g1);
    }

    if !is_handled_by_overlay_ng(g0) || !is_handled_by_overlay_ng(g1) {
        return StructuredCollection::overlay(g0, g1, op_code);
    }

    OverlayNGRobust::overlay(g0, g1, op_code)
}

// ============================================================================
// StructuredCollection
// ============================================================================

/// Decomposes heterogeneous or polygonal `GeometryCollection` inputs by dimension
/// (points, lines, polygons), unions each dimension independently, performs
/// dimension-stratified overlay operations, and recombines non-redundant components
/// (`geos::geom::StructuredCollection`).
pub struct StructuredCollection {
    factory: Option<GeometryFactory>,
    pts: Vec<Point>,
    lines: Vec<LineString>,
    polys: Vec<Polygon>,
    pt_union: Option<Geometry>,
    line_union: Option<Geometry>,
    poly_union: Option<Geometry>,
    dimension: Dimension,
}

impl StructuredCollection {
    /// Overlays `g0` and `g1` by stratifying each input into puntal, lineal, and
    /// polygonal layers (`StructuredCollection::overlay`).
    pub fn overlay(g0: &Geometry, g1: &Geometry, op_code: OverlayOpCode) -> GeosResult<Geometry> {
        let s0 = Self::from_geometry(g0)?;
        let s1 = Self::from_geometry(g1)?;

        match op_code {
            OverlayOpCode::Union => s0.do_union(&s1),
            OverlayOpCode::Difference => s0.do_difference(&s1),
            OverlayOpCode::SymDifference => s0.do_sym_difference(&s1),
            OverlayOpCode::Intersection => s0.do_intersection(&s1),
        }
    }

    fn empty() -> Self {
        Self {
            factory: None,
            pts: Vec::new(),
            lines: Vec::new(),
            polys: Vec::new(),
            pt_union: None,
            line_union: None,
            poly_union: None,
            dimension: Dimension::DontCare,
        }
    }

    fn from_geometry(g: &Geometry) -> GeosResult<Self> {
        let mut sc = Self {
            factory: Some(g.factory()),
            pts: Vec::new(),
            lines: Vec::new(),
            polys: Vec::new(),
            pt_union: None,
            line_union: None,
            poly_union: None,
            dimension: Dimension::DontCare,
        };
        sc.read_collection(g.as_ref())?;
        sc.union_by_dimension()?;
        Ok(sc)
    }

    #[inline]
    const fn dimension(&self) -> Dimension {
        self.dimension
    }

    #[inline]
    fn add_dimension(&mut self, dim: Dimension) {
        if self.dimension.as_i32() < dim.as_i32() {
            self.dimension = dim;
        }
    }

    fn read_collection(&mut self, g: GeometryRef<'_>) -> GeosResult<()> {
        if self.factory.is_none() {
            self.factory = Some(g.factory());
        }
        if g.is_collection() {
            for i in 0..g.num_geometries() {
                if let Some(sub) = g.geometry_n(i) {
                    self.read_collection(sub)?;
                }
            }
            return Ok(());
        }
        if g.is_empty() {
            return Ok(());
        }
        match g {
            GeometryRef::Point(pt) => {
                self.pts.push(pt.clone());
                self.add_dimension(Dimension::P);
                Ok(())
            }
            GeometryRef::LineString(ls) => {
                self.lines.push(ls.clone());
                self.add_dimension(Dimension::L);
                Ok(())
            }
            GeometryRef::Polygon(poly) => {
                self.polys.push(poly.clone());
                self.add_dimension(Dimension::A);
                Ok(())
            }
            _ => Err(GeosError::illegal_argument(
                "cannot process unexpected collection",
            )),
        }
    }

    fn to_vector(g: GeometryRef<'_>, v: &mut Vec<Geometry>) {
        if g.is_empty() {
            return;
        }
        if g.is_collection() {
            for i in 0..g.num_geometries() {
                if let Some(sub) = g.geometry_n(i) {
                    Self::to_vector(sub, v);
                }
            }
            return;
        }
        match g {
            GeometryRef::Point(p) => v.push(Geometry::Point(p.clone())),
            GeometryRef::LineString(l) => v.push(Geometry::LineString(l.clone())),
            GeometryRef::Polygon(p) => v.push(Geometry::Polygon(p.clone())),
            _ => {}
        }
    }

    fn union_by_dimension(&mut self) -> GeosResult<()> {
        let gf = self.factory.unwrap_or_default();
        let pt_col: Geometry = gf.create_multi_point(std::mem::take(&mut self.pts)).into();
        let line_col: Geometry = gf
            .create_multi_line_string(std::mem::take(&mut self.lines))
            .into();
        let poly_col: Geometry = gf
            .create_multi_polygon(std::mem::take(&mut self.polys))
            .into();

        let pt_union = OverlayNGRobust::unary_union(&pt_col)?;
        let line_union = OverlayNGRobust::unary_union(&line_col)?;
        let poly_union = OverlayNGRobust::unary_union(&poly_col)?;

        if !pt_union.is_puntal() {
            return Err(GeosError::illegal_argument("union of points not puntal"));
        }
        if !line_union.is_lineal() {
            return Err(GeosError::illegal_argument("union of lines not lineal"));
        }
        if !poly_union.is_polygonal() {
            return Err(GeosError::illegal_argument(
                "union of polygons not polygonal",
            ));
        }

        self.pt_union = Some(pt_union);
        self.line_union = Some(line_union);
        self.poly_union = Some(poly_union);
        Ok(())
    }

    #[inline]
    fn poly_union(&self) -> &Geometry {
        self.poly_union.as_ref().expect("union_by_dimension called")
    }

    #[inline]
    fn line_union(&self) -> &Geometry {
        self.line_union.as_ref().expect("union_by_dimension called")
    }

    #[inline]
    fn point_union(&self) -> &Geometry {
        self.pt_union.as_ref().expect("union_by_dimension called")
    }

    fn do_unary_union(&self, result_dim: i32) -> GeosResult<Geometry> {
        let gf = self.factory.unwrap_or_default();

        let pts_less_lines = OverlayNGRobust::overlay(
            self.point_union(),
            self.line_union(),
            OverlayOpCode::Difference,
        )?;
        let pts_less_polys_lines = OverlayNGRobust::overlay(
            &pts_less_lines,
            self.poly_union(),
            OverlayOpCode::Difference,
        )?;
        let lines_less_polys = OverlayNGRobust::overlay(
            self.line_union(),
            self.poly_union(),
            OverlayOpCode::Difference,
        )?;

        let mut geoms = Vec::new();
        Self::to_vector(pts_less_polys_lines.as_ref(), &mut geoms);
        Self::to_vector(lines_less_polys.as_ref(), &mut geoms);
        Self::to_vector(self.poly_union().as_ref(), &mut geoms);

        if geoms.is_empty() {
            let result_coord_dim2 = OverlayUtil::result_coordinate_dimension(
                pts_less_polys_lines.coordinate_dimension(),
                lines_less_polys.coordinate_dimension(),
            );
            let result_coord_dim = OverlayUtil::result_coordinate_dimension(
                result_coord_dim2,
                self.poly_union().coordinate_dimension(),
            );
            let clamped_dim = result_dim.max(-1);
            return OverlayUtil::create_empty_result(clamped_dim, result_coord_dim as usize, &gf);
        }

        gf.build_geometry(geoms)
    }

    fn compute_result(
        &self,
        mut coll: Self,
        op_code: OverlayOpCode,
        dim_a: Dimension,
        dim_b: Dimension,
    ) -> GeosResult<Geometry> {
        coll.union_by_dimension()?;
        let result_dim = OverlayUtil::result_dimension(op_code, dim_a.as_i32(), dim_b.as_i32());
        coll.do_unary_union(result_dim)
    }

    fn do_union(&self, a: &Self) -> GeosResult<Geometry> {
        let poly_union_poly =
            OverlayNGRobust::overlay(a.poly_union(), self.poly_union(), OverlayOpCode::Union)?;
        let line_union_line =
            OverlayNGRobust::overlay(a.line_union(), self.line_union(), OverlayOpCode::Union)?;
        let pt_union_pt =
            OverlayNGRobust::overlay(a.point_union(), self.point_union(), OverlayOpCode::Union)?;

        let mut c = Self::empty();
        c.read_collection(poly_union_poly.as_ref())?;
        c.read_collection(line_union_line.as_ref())?;
        c.read_collection(pt_union_pt.as_ref())?;
        self.compute_result(c, OverlayOpCode::Union, self.dimension(), a.dimension())
    }

    fn do_intersection(&self, a: &Self) -> GeosResult<Geometry> {
        let poly_inter_poly = OverlayNGRobust::overlay(
            self.poly_union(),
            a.poly_union(),
            OverlayOpCode::Intersection,
        )?;
        let poly_inter_line = OverlayNGRobust::overlay(
            self.poly_union(),
            a.line_union(),
            OverlayOpCode::Intersection,
        )?;
        let poly_inter_pt = OverlayNGRobust::overlay(
            self.poly_union(),
            a.point_union(),
            OverlayOpCode::Intersection,
        )?;
        let line_inter_poly = OverlayNGRobust::overlay(
            self.line_union(),
            a.poly_union(),
            OverlayOpCode::Intersection,
        )?;
        let line_inter_line = OverlayNGRobust::overlay(
            self.line_union(),
            a.line_union(),
            OverlayOpCode::Intersection,
        )?;
        let line_inter_pt = OverlayNGRobust::overlay(
            self.line_union(),
            a.point_union(),
            OverlayOpCode::Intersection,
        )?;
        let pt_inter_pt = OverlayNGRobust::overlay(
            self.point_union(),
            a.point_union(),
            OverlayOpCode::Intersection,
        )?;
        let pt_inter_line = OverlayNGRobust::overlay(
            self.point_union(),
            a.line_union(),
            OverlayOpCode::Intersection,
        )?;
        let pt_inter_poly = OverlayNGRobust::overlay(
            self.point_union(),
            a.poly_union(),
            OverlayOpCode::Intersection,
        )?;

        let mut c = Self::empty();
        c.read_collection(poly_inter_poly.as_ref())?;
        c.read_collection(poly_inter_line.as_ref())?;
        c.read_collection(poly_inter_pt.as_ref())?;
        c.read_collection(line_inter_poly.as_ref())?;
        c.read_collection(line_inter_line.as_ref())?;
        c.read_collection(line_inter_pt.as_ref())?;
        c.read_collection(pt_inter_poly.as_ref())?;
        c.read_collection(pt_inter_line.as_ref())?;
        c.read_collection(pt_inter_pt.as_ref())?;
        self.compute_result(
            c,
            OverlayOpCode::Intersection,
            self.dimension(),
            a.dimension(),
        )
    }

    fn do_difference(&self, a: &Self) -> GeosResult<Geometry> {
        let poly_diff_poly =
            OverlayNGRobust::overlay(self.poly_union(), a.poly_union(), OverlayOpCode::Difference)?;
        let line_diff_poly =
            OverlayNGRobust::overlay(self.line_union(), a.poly_union(), OverlayOpCode::Difference)?;
        let pt_diff_poly = OverlayNGRobust::overlay(
            self.point_union(),
            a.poly_union(),
            OverlayOpCode::Difference,
        )?;
        let line_diff_poly_line =
            OverlayNGRobust::overlay(&line_diff_poly, a.line_union(), OverlayOpCode::Difference)?;
        let pt_diff_poly_line = OverlayNGRobust::overlay(
            &pt_diff_poly,
            &line_diff_poly_line,
            OverlayOpCode::Difference,
        )?;
        let pt_diff_poly_line_pt = OverlayNGRobust::overlay(
            &pt_diff_poly_line,
            a.point_union(),
            OverlayOpCode::Difference,
        )?;

        let mut c = Self::empty();
        c.read_collection(poly_diff_poly.as_ref())?;
        c.read_collection(line_diff_poly_line.as_ref())?;
        c.read_collection(pt_diff_poly_line_pt.as_ref())?;
        self.compute_result(
            c,
            OverlayOpCode::Difference,
            self.dimension(),
            a.dimension(),
        )
    }

    fn do_sym_difference(&self, a: &Self) -> GeosResult<Geometry> {
        let poly_symdiff_poly = OverlayNGRobust::overlay(
            self.poly_union(),
            a.poly_union(),
            OverlayOpCode::SymDifference,
        )?;
        let line_symdiff_line =
            OverlayNGRobust::overlay(self.line_union(), a.line_union(), OverlayOpCode::Difference)?;
        let pt_symdiff_pt = OverlayNGRobust::overlay(
            self.point_union(),
            a.point_union(),
            OverlayOpCode::Difference,
        )?;

        let mut c = Self::empty();
        c.read_collection(poly_symdiff_poly.as_ref())?;
        c.read_collection(line_symdiff_line.as_ref())?;
        c.read_collection(pt_symdiff_pt.as_ref())?;
        self.compute_result(
            c,
            OverlayOpCode::SymDifference,
            self.dimension(),
            a.dimension(),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};

    fn square(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Geometry {
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
            CoordinateXY::new(x0, y0),
            CoordinateXY::new(x0, y1),
            CoordinateXY::new(x1, y1),
            CoordinateXY::new(x1, y0),
            CoordinateXY::new(x0, y0),
        ]))
        .unwrap()
        .into()
    }

    #[test]
    fn heuristic_overlay_combine_disjoint_fast_path() {
        let gf = GeometryFactory::new();
        let a = square(&gf, 0.0, 0.0, 5.0, 5.0);
        let b = square(&gf, 20.0, 20.0, 25.0, 25.0);

        let u = heuristic_overlay_binary(&a, &b, OverlayOpCode::Union).unwrap();
        assert_eq!(u.geometry_type_id(), GeometryTypeId::MultiPolygon);
        assert_eq!(u.num_geometries(), 2);
        assert!((u.area() - 50.0).abs() < 1e-12);

        let sym = heuristic_overlay_binary(&a, &b, OverlayOpCode::SymDifference).unwrap();
        assert_eq!(sym.geometry_type_id(), GeometryTypeId::MultiPolygon);
        assert_eq!(sym.num_geometries(), 2);

        // Single-operand calls route to unary union; None/None returns None
        assert!(heuristic_overlay(None, None, OverlayOpCode::Union)
            .unwrap()
            .is_none());
        let single = heuristic_overlay(Some(&a), None, OverlayOpCode::Union)
            .unwrap()
            .unwrap();
        assert!((single.area() - 25.0).abs() < 1e-12);
    }

    #[test]
    fn structured_collection_mixed_dimension_overlay() {
        let gf = GeometryFactory::new();
        let poly_a = square(&gf, 0.0, 0.0, 10.0, 10.0);
        let line_a: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 5.0),
                CoordinateXY::new(20.0, 5.0),
            ]))
            .unwrap()
            .into();
        let pt_a: Geometry = gf.create_point_xy(CoordinateXY::new(30.0, 30.0)).into();
        let gc_a: Geometry = gf
            .create_geometry_collection(vec![poly_a, line_a, pt_a])
            .into();

        let poly_b = square(&gf, 5.0, 0.0, 15.0, 10.0);
        let pt_b: Geometry = gf.create_point_xy(CoordinateXY::new(30.0, 30.0)).into();
        let gc_b: Geometry = gf.create_geometry_collection(vec![poly_b, pt_b]).into();

        let inter = heuristic_overlay_binary(&gc_a, &gc_b, OverlayOpCode::Intersection).unwrap();
        // Intersection contains overlapping 5x10 polygon (area 50), line segment (10,5)-(15,5) absorbed?
        // Wait: (10,5)-(15,5) is inside poly_b and poly_b\poly_a is NOT in poly_inter_poly, so line (10,5)-(15,5) remains, plus point (30,30)!
        assert!((inter.area() - 50.0).abs() < 1e-12);

        let union = heuristic_overlay_binary(&gc_a, &gc_b, OverlayOpCode::Union).unwrap();
        assert!((union.area() - 150.0).abs() < 1e-12);

        let diff = heuristic_overlay_binary(&gc_a, &gc_b, OverlayOpCode::Difference).unwrap();
        assert!((diff.area() - 50.0).abs() < 1e-12);

        let sym = heuristic_overlay_binary(&gc_a, &gc_b, OverlayOpCode::SymDifference).unwrap();
        assert!((sym.area() - 100.0).abs() < 1e-12);
    }
}
