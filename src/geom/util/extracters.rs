//! Geometry component extracters matching GEOS 3.15.1:
//! - [`GeometryExtracter`] (`GeometryExtracter.h`)
//! - [`GeometryLister`] (`GeometryLister.h`)
//! - [`PointExtracter`] (`PointExtracter.h/.cpp`)
//! - [`LinearComponentExtracter`] (`LinearComponentExtracter.h/.cpp`)
//! - [`LinealExtracter`] (`LinealExtracter.h/.cpp`)
//! - [`PolygonExtracter`] (`PolygonExtracter.h/.cpp`)
//! - [`PolygonalExtracter`] (`PolygonalExtracter.h/.cpp`)
//! - [`SimpleCurveExtracter`] (`SimpleCurveExtracter.h/.cpp`)
//! - [`SurfaceExtracter`] (`SurfaceExtracter.h/.cpp`)
//! - [`ComponentCoordinateExtracter`] (`ComponentCoordinateExtracter.h/.cpp`)

use crate::core::{CoordinateXY, Dimension};

use crate::geom::geometry::{GeometryRef, GeometryTypeId};
use crate::geom::line_string::LineString;
use crate::geom::point::Point;
use crate::geom::polygon::Polygon;
use crate::geom::util::filters::{
    apply_component_filter_ro, apply_geometry_filter_ro, GeometryComponentFilter, GeometryFilter,
};

// ============================================================================
// GeometryExtracter
// ============================================================================

/// Extracts components of a specified geometry type or matching predicate from a
/// [`Geometry`](crate::geom::Geometry) (`geos::geom::util::GeometryExtracter`).
pub struct GeometryExtracter;

impl GeometryExtracter {
    /// Extracts all sub-geometries matching `matcher` into `out`.
    ///
    /// Matches GEOS `GeometryExtracter::extract`: if `geom` itself matches `matcher`,
    /// it is pushed directly without descending further; otherwise if `geom` is a
    /// collection, a [`GeometryFilter`] traversal collects every matching element.
    pub fn extract<'a, T, F>(geom: GeometryRef<'a>, matcher: F, out: &mut Vec<T>)
    where
        F: Fn(GeometryRef<'a>) -> Option<T>,
    {
        if let Some(matched) = matcher(geom) {
            out.push(matched);
            return;
        }
        if geom.is_collection() {
            extract_collection_rec(geom, &matcher, out);
        }
    }

    /// Extracts all sub-geometries having the given [`GeometryTypeId`] into `out`.
    pub fn extract_by_type<'a>(
        geom: GeometryRef<'a>,
        type_id: GeometryTypeId,
        out: &mut Vec<GeometryRef<'a>>,
    ) {
        Self::extract(
            geom,
            |g| (g.geometry_type_id() == type_id).then_some(g),
            out,
        );
    }

    /// Convenience returning a new `Vec` of sub-geometries with the given [`GeometryTypeId`].
    pub fn get_by_type<'a>(geom: GeometryRef<'a>, type_id: GeometryTypeId) -> Vec<GeometryRef<'a>> {
        let mut out = Vec::new();
        Self::extract_by_type(geom, type_id, &mut out);
        out
    }
}

fn extract_collection_rec<'a, T, F>(geom: GeometryRef<'a>, matcher: &F, out: &mut Vec<T>)
where
    F: Fn(GeometryRef<'a>) -> Option<T>,
{
    if let Some(matched) = matcher(geom) {
        out.push(matched);
    }
    match geom {
        GeometryRef::MultiPoint(mp) => {
            for pt in mp.geometries() {
                if let Some(m) = matcher(GeometryRef::Point(pt)) {
                    out.push(m);
                }
            }
        }
        GeometryRef::MultiLineString(mls) => {
            for ls in mls.geometries() {
                if let Some(m) = matcher(GeometryRef::LineString(ls)) {
                    out.push(m);
                }
            }
        }
        GeometryRef::MultiPolygon(mp) => {
            for poly in mp.geometries() {
                if let Some(m) = matcher(GeometryRef::Polygon(poly)) {
                    out.push(m);
                }
            }
        }
        GeometryRef::MultiCurve(mc) => {
            for curve in mc.geometries() {
                if let Some(m) = matcher(curve.as_ref().as_geometry_ref()) {
                    out.push(m);
                }
            }
        }
        GeometryRef::MultiSurface(ms) => {
            for surface in ms.geometries() {
                if let Some(m) = matcher(surface.as_ref().as_geometry_ref()) {
                    out.push(m);
                }
            }
        }
        GeometryRef::GeometryCollection(gc) => {
            for sub in gc.geometries() {
                extract_collection_rec(sub.as_ref(), matcher, out);
            }
        }
        GeometryRef::Point(_)
        | GeometryRef::LineString(_)
        | GeometryRef::LinearRing(_)
        | GeometryRef::Polygon(_)
        | GeometryRef::CircularString(_)
        | GeometryRef::CompoundCurve(_)
        | GeometryRef::CurvePolygon(_) => {}
    }
}

// ============================================================================
// GeometryLister
// ============================================================================

/// Extracts all atomic (non-collection) elements from a geometry, or echoes a
/// singleton directly (`geos::geom::util::GeometryLister`).
pub struct GeometryLister;

impl GeometryLister {
    /// Appends all non-collection leaf geometries of `geom` into `out`.
    pub fn list<'a>(geom: GeometryRef<'a>, out: &mut Vec<GeometryRef<'a>>) {
        if geom.is_collection() {
            list_collection_rec(geom, out);
        } else {
            out.push(geom);
        }
    }

    /// Returns all non-collection leaf geometries of `geom`.
    pub fn to_vec<'a>(geom: GeometryRef<'a>) -> Vec<GeometryRef<'a>> {
        let mut out = Vec::new();
        Self::list(geom, &mut out);
        out
    }
}

fn list_collection_rec<'a>(geom: GeometryRef<'a>, out: &mut Vec<GeometryRef<'a>>) {
    match geom {
        GeometryRef::MultiPoint(mp) => {
            for pt in mp.geometries() {
                out.push(GeometryRef::Point(pt));
            }
        }
        GeometryRef::MultiLineString(mls) => {
            for ls in mls.geometries() {
                out.push(GeometryRef::LineString(ls));
            }
        }
        GeometryRef::MultiPolygon(mp) => {
            for poly in mp.geometries() {
                out.push(GeometryRef::Polygon(poly));
            }
        }
        GeometryRef::MultiCurve(mc) => {
            for curve in mc.geometries() {
                out.push(curve.as_ref().as_geometry_ref());
            }
        }
        GeometryRef::MultiSurface(ms) => {
            for surface in ms.geometries() {
                out.push(surface.as_ref().as_geometry_ref());
            }
        }
        GeometryRef::GeometryCollection(gc) => {
            for sub in gc.geometries() {
                let sub_ref = sub.as_ref();
                if sub_ref.is_collection() {
                    list_collection_rec(sub_ref, out);
                } else {
                    out.push(sub_ref);
                }
            }
        }
        other => out.push(other),
    }
}

// ============================================================================
// PointExtracter
// ============================================================================

/// Extracts all 0-dimensional ([`Point`]) components from a geometry
/// (`geos::geom::util::PointExtracter`).
pub struct PointExtracter;

impl PointExtracter {
    /// Pushes all [`Point`] elements in `geom` into `ret`.
    ///
    /// Short-circuits immediately if `!geom.has_dimension(Dimension::P)`.
    pub fn get_points<'a>(geom: GeometryRef<'a>, ret: &mut Vec<&'a Point>) {
        if !geom.has_dimension(Dimension::P) {
            return;
        }
        collect_points_rec(geom, ret);
    }

    /// Returns all [`Point`] elements in `geom`.
    pub fn extract<'a>(geom: GeometryRef<'a>) -> Vec<&'a Point> {
        let mut ret = Vec::new();
        Self::get_points(geom, &mut ret);
        ret
    }
}

fn collect_points_rec<'a>(geom: GeometryRef<'a>, ret: &mut Vec<&'a Point>) {
    match geom {
        GeometryRef::Point(pt) => ret.push(pt),
        GeometryRef::MultiPoint(mp) => {
            for pt in mp.geometries() {
                ret.push(pt);
            }
        }
        GeometryRef::GeometryCollection(gc) => {
            for sub in gc.geometries() {
                collect_points_rec(sub.as_ref(), ret);
            }
        }
        _ => {}
    }
}

/// Owned-output [`GeometryFilter`] collecting cloned [`Point`] elements across
/// multiple geometries (for callers needing a `GeometryFilter` trait object).
#[derive(Debug, Default)]
pub struct PointFilter {
    /// Collected points.
    pub points: Vec<Point>,
}

impl GeometryFilter for PointFilter {
    fn filter_ro(&mut self, geom: GeometryRef<'_>) {
        if let GeometryRef::Point(pt) = geom {
            self.points.push(pt.clone());
        }
    }
}

// ============================================================================
// LinearComponentExtracter
// ============================================================================

/// Extracts all non-empty 1-dimensional ([`LineString`] and [`crate::geom::LinearRing`]
/// viewed as `LineString`) components from a geometry, including polygon rings
/// (`geos::geom::util::LinearComponentExtracter`).
pub struct LinearComponentExtracter;

impl LinearComponentExtracter {
    /// Pushes all non-empty [`LineString`] / [`crate::geom::LinearRing`] components of
    /// `geom` (including polygon exterior and interior rings) into `ret`.
    pub fn get_lines<'a>(geom: GeometryRef<'a>, ret: &mut Vec<&'a LineString>) {
        if geom.dimension() == Dimension::P {
            return;
        }
        collect_linear_components_rec(geom, ret);
    }

    /// Returns all non-empty [`LineString`] components of `geom`.
    pub fn extract<'a>(geom: GeometryRef<'a>) -> Vec<&'a LineString> {
        let mut ret = Vec::new();
        Self::get_lines(geom, &mut ret);
        ret
    }
}

fn collect_linear_components_rec<'a>(geom: GeometryRef<'a>, ret: &mut Vec<&'a LineString>) {
    match geom {
        GeometryRef::LineString(ls) => {
            if !ls.is_empty() {
                ret.push(ls);
            }
        }
        GeometryRef::LinearRing(lr) => {
            if !lr.is_empty() {
                ret.push(lr.as_line_string());
            }
        }
        GeometryRef::Polygon(poly) => {
            if !poly.exterior_ring().is_empty() {
                ret.push(poly.exterior_ring().as_line_string());
            }
            for hole in poly.interior_rings() {
                if !hole.is_empty() {
                    ret.push(hole.as_line_string());
                }
            }
        }
        GeometryRef::MultiLineString(mls) => {
            for ls in mls.geometries() {
                if !ls.is_empty() {
                    ret.push(ls);
                }
            }
        }
        GeometryRef::MultiPolygon(mp) => {
            for poly in mp.geometries() {
                collect_linear_components_rec(GeometryRef::Polygon(poly), ret);
            }
        }
        GeometryRef::CurvePolygon(cp) => {
            collect_linear_components_rec(cp.exterior_ring().as_ref().as_geometry_ref(), ret);
            for hole in cp.interior_rings() {
                collect_linear_components_rec(hole.as_ref().as_geometry_ref(), ret);
            }
        }
        GeometryRef::MultiCurve(mc) => {
            for curve in mc.geometries() {
                collect_linear_components_rec(curve.as_ref().as_geometry_ref(), ret);
            }
        }
        GeometryRef::MultiSurface(ms) => {
            for surface in ms.geometries() {
                collect_linear_components_rec(surface.as_ref().as_geometry_ref(), ret);
            }
        }
        GeometryRef::GeometryCollection(gc) => {
            for sub in gc.geometries() {
                collect_linear_components_rec(sub.as_ref(), ret);
            }
        }
        GeometryRef::Point(_)
        | GeometryRef::MultiPoint(_)
        | GeometryRef::CircularString(_)
        | GeometryRef::CompoundCurve(_) => {}
    }
}

// ============================================================================
// LinealExtracter
// ============================================================================

/// Extracts top-level lineal elements (`LineString`, `LinearRing`, `MultiLineString`,
/// and curve/multicurve types) from a geometry without decomposing `MultiLineString`
/// or descending into polygon rings (`geos::geom::util::LinealExtracter`).
pub struct LinealExtracter;

impl LinealExtracter {
    /// Appends all lineal elements in `geom` into `lineals`.
    pub fn get_lineals<'a>(geom: GeometryRef<'a>, lineals: &mut Vec<GeometryRef<'a>>) {
        match geom {
            GeometryRef::LineString(_)
            | GeometryRef::LinearRing(_)
            | GeometryRef::CircularString(_)
            | GeometryRef::CompoundCurve(_)
            | GeometryRef::MultiLineString(_)
            | GeometryRef::MultiCurve(_) => {
                lineals.push(geom);
            }
            GeometryRef::GeometryCollection(gc) => {
                for sub in gc.geometries() {
                    Self::get_lineals(sub.as_ref(), lineals);
                }
            }
            _ => {}
        }
    }

    /// Returns all lineal elements in `geom`.
    pub fn extract<'a>(geom: GeometryRef<'a>) -> Vec<GeometryRef<'a>> {
        let mut ret = Vec::new();
        Self::get_lineals(geom, &mut ret);
        ret
    }
}

// ============================================================================
// PolygonExtracter
// ============================================================================

/// Extracts all 2-dimensional ([`Polygon`]) components from a geometry
/// (`geos::geom::util::PolygonExtracter`).
pub struct PolygonExtracter;

impl PolygonExtracter {
    /// Pushes all [`Polygon`] elements in `geom` into `ret`.
    ///
    /// Short-circuits immediately if `!geom.has_dimension(Dimension::A)`.
    pub fn get_polygons<'a>(geom: GeometryRef<'a>, ret: &mut Vec<&'a Polygon>) {
        if !geom.has_dimension(Dimension::A) {
            return;
        }
        collect_polygons_rec(geom, ret);
    }

    /// Returns all [`Polygon`] elements in `geom`.
    pub fn extract<'a>(geom: GeometryRef<'a>) -> Vec<&'a Polygon> {
        let mut ret = Vec::new();
        Self::get_polygons(geom, &mut ret);
        ret
    }
}

fn collect_polygons_rec<'a>(geom: GeometryRef<'a>, ret: &mut Vec<&'a Polygon>) {
    match geom {
        GeometryRef::Polygon(p) => ret.push(p),
        GeometryRef::MultiPolygon(mp) => {
            for p in mp.geometries() {
                ret.push(p);
            }
        }
        GeometryRef::MultiSurface(ms) => {
            for s in ms.geometries() {
                if let Some(p) = s.as_polygon() {
                    ret.push(p);
                }
            }
        }
        GeometryRef::GeometryCollection(gc) => {
            for sub in gc.geometries() {
                collect_polygons_rec(sub.as_ref(), ret);
            }
        }
        _ => {}
    }
}

// ============================================================================
// PolygonalExtracter
// ============================================================================

/// Extracts top-level polygonal elements (`Polygon` and `MultiPolygon`) from a
/// geometry without decomposing `MultiPolygon` (`geos::geom::util::PolygonalExtracter`).
pub struct PolygonalExtracter;

impl PolygonalExtracter {
    /// Appends all `Polygon` and `MultiPolygon` elements in `geom` into `polys`.
    pub fn get_polygonals<'a>(geom: GeometryRef<'a>, polys: &mut Vec<GeometryRef<'a>>) {
        match geom {
            GeometryRef::Polygon(_) | GeometryRef::MultiPolygon(_) => {
                polys.push(geom);
            }
            GeometryRef::GeometryCollection(gc) => {
                for sub in gc.geometries() {
                    Self::get_polygonals(sub.as_ref(), polys);
                }
            }
            _ => {}
        }
    }

    /// Returns all polygonal elements in `geom`.
    pub fn extract<'a>(geom: GeometryRef<'a>) -> Vec<GeometryRef<'a>> {
        let mut ret = Vec::new();
        Self::get_polygonals(geom, &mut ret);
        ret
    }
}

// ============================================================================
// SimpleCurveExtracter
// ============================================================================

/// Extracts all non-empty simple curve components (`LineString`, `LinearRing`,
/// and `CircularString` once wired, including components of polygons and compound
/// curves) from a geometry (`geos::geom::util::SimpleCurveExtracter`).
pub struct SimpleCurveExtracter;

impl SimpleCurveExtracter {
    /// Appends all non-empty simple curve components of `geom` into `ret`.
    pub fn get_curves<'a>(geom: GeometryRef<'a>, ret: &mut Vec<GeometryRef<'a>>) {
        if geom.dimension() == Dimension::P {
            return;
        }
        collect_simple_curves_rec(geom, ret);
    }

    /// Returns all non-empty simple curve components of `geom`.
    pub fn extract<'a>(geom: GeometryRef<'a>) -> Vec<GeometryRef<'a>> {
        let mut ret = Vec::new();
        Self::get_curves(geom, &mut ret);
        ret
    }
}

fn collect_simple_curves_rec<'a>(geom: GeometryRef<'a>, ret: &mut Vec<GeometryRef<'a>>) {
    match geom {
        GeometryRef::LineString(ls) => {
            if !ls.is_empty() {
                ret.push(GeometryRef::LineString(ls));
            }
        }
        GeometryRef::LinearRing(lr) => {
            if !lr.is_empty() {
                ret.push(GeometryRef::LinearRing(lr));
            }
        }
        GeometryRef::CircularString(cs) => {
            if !cs.is_empty() {
                ret.push(GeometryRef::CircularString(cs));
            }
        }
        GeometryRef::CompoundCurve(cc) => {
            if !cc.is_empty() {
                for curve in cc.curves() {
                    ret.push(curve.as_ref().as_geometry_ref());
                }
            }
        }
        GeometryRef::Polygon(poly) => {
            if !poly.exterior_ring().is_empty() {
                ret.push(GeometryRef::LinearRing(poly.exterior_ring()));
            }
            for hole in poly.interior_rings() {
                if !hole.is_empty() {
                    ret.push(GeometryRef::LinearRing(hole));
                }
            }
        }
        GeometryRef::CurvePolygon(cp) => {
            collect_simple_curves_rec(cp.exterior_ring().as_ref().as_geometry_ref(), ret);
            for hole in cp.interior_rings() {
                collect_simple_curves_rec(hole.as_ref().as_geometry_ref(), ret);
            }
        }
        GeometryRef::MultiLineString(mls) => {
            for ls in mls.geometries() {
                if !ls.is_empty() {
                    ret.push(GeometryRef::LineString(ls));
                }
            }
        }
        GeometryRef::MultiCurve(mc) => {
            for curve in mc.geometries() {
                collect_simple_curves_rec(curve.as_ref().as_geometry_ref(), ret);
            }
        }
        GeometryRef::MultiPolygon(mp) => {
            for poly in mp.geometries() {
                collect_simple_curves_rec(GeometryRef::Polygon(poly), ret);
            }
        }
        GeometryRef::MultiSurface(ms) => {
            for surface in ms.geometries() {
                collect_simple_curves_rec(surface.as_ref().as_geometry_ref(), ret);
            }
        }
        GeometryRef::GeometryCollection(gc) => {
            for sub in gc.geometries() {
                collect_simple_curves_rec(sub.as_ref(), ret);
            }
        }
        GeometryRef::Point(_) | GeometryRef::MultiPoint(_) => {}
    }
}

// ============================================================================
// SurfaceExtracter
// ============================================================================

/// Extracts all 2-dimensional surface components (`Polygon`, and `CurvePolygon`
/// once wired) from a geometry (`geos::geom::util::SurfaceExtracter`).
pub struct SurfaceExtracter;

impl SurfaceExtracter {
    /// Appends all surface components in `geom` into `ret`.
    pub fn get_surfaces<'a>(geom: GeometryRef<'a>, ret: &mut Vec<GeometryRef<'a>>) {
        if !geom.has_dimension(Dimension::A) {
            return;
        }
        collect_surfaces_rec(geom, ret);
    }

    /// Returns all surface components in `geom`.
    pub fn extract<'a>(geom: GeometryRef<'a>) -> Vec<GeometryRef<'a>> {
        let mut ret = Vec::new();
        Self::get_surfaces(geom, &mut ret);
        ret
    }
}

fn collect_surfaces_rec<'a>(geom: GeometryRef<'a>, ret: &mut Vec<GeometryRef<'a>>) {
    match geom {
        GeometryRef::Polygon(p) => ret.push(GeometryRef::Polygon(p)),
        GeometryRef::CurvePolygon(cp) => ret.push(GeometryRef::CurvePolygon(cp)),
        GeometryRef::MultiPolygon(mp) => {
            for p in mp.geometries() {
                ret.push(GeometryRef::Polygon(p));
            }
        }
        GeometryRef::MultiSurface(ms) => {
            for s in ms.geometries() {
                ret.push(s.as_ref().as_geometry_ref());
            }
        }
        GeometryRef::GeometryCollection(gc) => {
            for sub in gc.geometries() {
                collect_surfaces_rec(sub.as_ref(), ret);
            }
        }
        _ => {}
    }
}

// ============================================================================
// ComponentCoordinateExtracter
// ============================================================================

/// Extracts a single representative 2D [`CoordinateXY`] from each non-empty
/// `Point`, `LineString`, and `LinearRing` component of a geometry
/// (`geos::geom::util::ComponentCoordinateExtracter`).
pub struct ComponentCoordinateExtracter<'a> {
    comps: &'a mut Vec<CoordinateXY>,
}

impl<'a> ComponentCoordinateExtracter<'a> {
    /// Constructs a filter appending representative coordinates into `comps`.
    #[inline]
    pub fn new(comps: &'a mut Vec<CoordinateXY>) -> Self {
        Self { comps }
    }

    /// Extracts one representative coordinate from each non-empty connected
    /// component (`Point`, `LineString`, `LinearRing`) of `geom` into `ret`.
    pub fn get_coordinates(geom: GeometryRef<'_>, ret: &mut Vec<CoordinateXY>) {
        let mut extracter = ComponentCoordinateExtracter::new(ret);
        apply_component_filter_ro(geom, &mut extracter);
    }

    /// Returns representative coordinates from all non-empty components of `geom`.
    pub fn extract(geom: GeometryRef<'_>) -> Vec<CoordinateXY> {
        let mut ret = Vec::new();
        Self::get_coordinates(geom, &mut ret);
        ret
    }
}

impl GeometryComponentFilter for ComponentCoordinateExtracter<'_> {
    fn filter_ro(&mut self, geom: GeometryRef<'_>) {
        if geom.is_empty() {
            return;
        }
        match geom.geometry_type_id() {
            GeometryTypeId::LinearRing | GeometryTypeId::LineString | GeometryTypeId::Point => {
                if let Some(c) = geom.coordinate() {
                    self.comps.push(c);
                }
            }
            _ => {}
        }
    }
}

/// Applies a [`PointFilter`] over `geom` using [`apply_geometry_filter_ro`].
pub fn collect_points_with_filter(geom: GeometryRef<'_>, filter: &mut PointFilter) {
    apply_geometry_filter_ro(geom, filter);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateSequence;
    use crate::geom::factory::GeometryFactory;
    use crate::geom::geometry::Geometry;

    fn sample_mixed_collection(gf: &GeometryFactory) -> Geometry {
        let pt1: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        let mp: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(3.0, 4.0)),
                gf.create_empty_point(false, false),
            ])
            .into();
        let ls1: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
            ]))
            .unwrap()
            .into();
        let mls: Geometry = gf
            .create_multi_line_string(vec![
                gf.create_line_string(CoordinateSequence::from_xy(&[
                    CoordinateXY::new(6.0, 0.0),
                    CoordinateXY::new(7.0, 0.0),
                ]))
                .unwrap(),
                gf.create_empty_line_string(false, false),
            ])
            .into();
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(20.0, 10.0),
                CoordinateXY::new(20.0, 20.0),
                CoordinateXY::new(10.0, 20.0),
                CoordinateXY::new(10.0, 10.0),
            ]))
            .unwrap();
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(12.0, 12.0),
                CoordinateXY::new(12.0, 14.0),
                CoordinateXY::new(14.0, 14.0),
                CoordinateXY::new(14.0, 12.0),
                CoordinateXY::new(12.0, 12.0),
            ]))
            .unwrap();
        let poly = gf.create_polygon(shell, vec![hole]).unwrap();
        let mpoly: Geometry = gf.create_multi_polygon(vec![poly.clone()]).into();

        gf.create_geometry_collection(vec![pt1, mp, ls1, mls, poly.into(), mpoly])
            .into()
    }

    #[test]
    fn extracters_match_geos_semantics_on_mixed_collection() {
        let gf = GeometryFactory::new();
        let gc = sample_mixed_collection(&gf);

        // PointExtracter: pt1 + 2 points in mp (including empty point, matching C++)
        let pts = PointExtracter::extract(gc.as_ref());
        assert_eq!(pts.len(), 3);
        assert_eq!(pts[0].coordinate(), Some(CoordinateXY::new(1.0, 2.0)));
        assert_eq!(pts[1].coordinate(), Some(CoordinateXY::new(3.0, 4.0)));
        assert!(pts[2].is_empty());

        // LinearComponentExtracter: ls1 + non-empty ls in mls + (shell+hole) * 2 polygons = 6
        let lines = LinearComponentExtracter::extract(gc.as_ref());
        assert_eq!(lines.len(), 6);

        // LinealExtracter: top-level ls1 + mls (does NOT decompose mls or enter polygons)
        let lineals = LinealExtracter::extract(gc.as_ref());
        assert_eq!(lineals.len(), 2);
        assert_eq!(lineals[0].geometry_type_id(), GeometryTypeId::LineString);
        assert_eq!(
            lineals[1].geometry_type_id(),
            GeometryTypeId::MultiLineString
        );

        // PolygonExtracter: poly + poly inside mpoly = 2
        let polys = PolygonExtracter::extract(gc.as_ref());
        assert_eq!(polys.len(), 2);

        // PolygonalExtracter: poly + mpoly (does NOT decompose mpoly)
        let polygonals = PolygonalExtracter::extract(gc.as_ref());
        assert_eq!(polygonals.len(), 2);
        assert_eq!(polygonals[0].geometry_type_id(), GeometryTypeId::Polygon);
        assert_eq!(
            polygonals[1].geometry_type_id(),
            GeometryTypeId::MultiPolygon
        );

        // SimpleCurveExtracter: same 6 non-empty curves (2 LineString + 4 LinearRing)
        let curves = SimpleCurveExtracter::extract(gc.as_ref());
        assert_eq!(curves.len(), 6);

        // SurfaceExtracter: 2 Polygons
        let surfaces = SurfaceExtracter::extract(gc.as_ref());
        assert_eq!(surfaces.len(), 2);

        // GeometryLister: pt1, mp[0], mp[1], ls1, mls[0], mls[1], poly, mpoly[0] = 8 leaves
        let leaves = GeometryLister::to_vec(gc.as_ref());
        assert_eq!(leaves.len(), 8);
        assert!(leaves.iter().all(|g| !g.is_collection()));

        // ComponentCoordinateExtracter: non-empty Point(1,2), Point(3,4), ls1(0,0), mls[0](6,0),
        // poly shell(10,10), poly hole(12,12), mpoly shell(10,10), mpoly hole(12,12) = 8
        let coords = ComponentCoordinateExtracter::extract(gc.as_ref());
        assert_eq!(
            coords,
            vec![
                CoordinateXY::new(1.0, 2.0),
                CoordinateXY::new(3.0, 4.0),
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(6.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(12.0, 12.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(12.0, 12.0),
            ]
        );
    }

    #[test]
    fn geometry_extracter_does_not_descend_when_root_matches() {
        let gf = GeometryFactory::new();
        let mp: Geometry = gf
            .create_multi_point(vec![gf.create_point_xy(CoordinateXY::new(1.0, 1.0))])
            .into();
        let matched = GeometryExtracter::get_by_type(mp.as_ref(), GeometryTypeId::MultiPoint);
        assert_eq!(matched.len(), 1);
        assert_eq!(matched[0].geometry_type_id(), GeometryTypeId::MultiPoint);

        let inner_pts = GeometryExtracter::get_by_type(mp.as_ref(), GeometryTypeId::Point);
        assert_eq!(inner_pts.len(), 1);

        // Short-circuit on non-matching dimension
        assert!(PolygonExtracter::extract(mp.as_ref()).is_empty());
        assert!(LinearComponentExtracter::extract(mp.as_ref()).is_empty());
        assert!(SimpleCurveExtracter::extract(mp.as_ref()).is_empty());
        assert!(SurfaceExtracter::extract(mp.as_ref()).is_empty());
    }
}
