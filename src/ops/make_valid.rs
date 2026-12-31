//! Linework-based geometry validity repair (`geos::operation::valid::MakeValid`)
//! matching GEOS 3.15.1 (`include/geos/operation/valid/MakeValid.h` and
//! `src/operation/valid/MakeValid.cpp`).

use crate::core::{GeosError, GeosResult, UniqueCoordinateArrayFilter};
use crate::geom::{Geometry, GeometryCollection, LineString, MultiLineString, Point};
use crate::overlay::{OverlayNGRobust, OverlayOpCode};
use crate::valid::IsValidOp;

use crate::ops::build_area::BuildArea;
use crate::ops::geometry_fixer::GeometryFixer;

/// Algorithm selection for parameterized `MakeValid` matching
/// `GEOSMakeValidMethods` in `capi/geos_c.h.in`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum MakeValidMethod {
    /// Original linework-noding algorithm (`GEOS_MAKE_VALID_LINEWORK = 0`),
    /// preserving all input vertices and retaining dimensional collapses.
    #[default]
    Linework,
    /// Structured ring-repair algorithm (`GEOS_MAKE_VALID_STRUCTURE = 1`),
    /// backed by `GeometryFixer`.
    Structure,
}

/// Parameters controlling [`Geometry::make_valid_with_params`](crate::Geometry::make_valid_with_params),
/// matching `GEOSMakeValidParams` in `capi/geos_c.h.in`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub struct MakeValidParams {
    /// Repair algorithm to apply (default: [`MakeValidMethod::Linework`]).
    pub method: MakeValidMethod,
    /// When using [`MakeValidMethod::Structure`], whether collapsed elements
    /// are converted to lower-dimensional valid geometries (`true`) or dropped
    /// / converted to empty (`false`, default).
    pub keep_collapsed: bool,
}

impl Default for MakeValidParams {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl MakeValidParams {
    /// Creates default [`MakeValidParams`] (`Linework`, `keep_collapsed = false`),
    /// matching `GEOSMakeValidParams_create_r`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            method: MakeValidMethod::Linework,
            keep_collapsed: false,
        }
    }

    /// Sets the repair [`MakeValidMethod`].
    #[inline]
    #[must_use]
    pub const fn with_method(mut self, method: MakeValidMethod) -> Self {
        self.method = method;
        self
    }

    /// Sets whether collapsed elements are kept as lower-dimensional geometries.
    #[inline]
    #[must_use]
    pub const fn with_keep_collapsed(mut self, keep_collapsed: bool) -> Self {
        self.keep_collapsed = keep_collapsed;
        self
    }
}

/// Attempts to create a valid representation of an invalid [`Geometry`] without
/// losing any input vertices (`geos::operation::valid::MakeValid`).
///
/// Already-valid geometries are cloned unchanged. Supported inputs are
/// `Point`, `MultiPoint`, `LineString`, `MultiLineString`, `Polygon`,
/// `MultiPolygon`, and `GeometryCollection` containing any mix of them.
/// Full or partial dimensional collapses may produce lower-dimensional
/// components or a `GeometryCollection`.
#[derive(Debug, Clone, Copy, Default)]
pub struct MakeValid;

impl MakeValid {
    /// Creates a new [`MakeValid`] operator.
    #[inline]
    pub const fn new() -> Self {
        Self
    }

    /// Static convenience wrapper repairing `geom` with the linework algorithm.
    #[inline]
    pub fn make_valid(geom: &Geometry) -> GeosResult<Geometry> {
        Self::new().build(geom)
    }

    /// Repairs `geom` according to `params`, dispatching to [`MakeValid`] for
    /// [`MakeValidMethod::Linework`] and [`GeometryFixer`] for
    /// [`MakeValidMethod::Structure`].
    pub fn make_valid_with_params(
        geom: &Geometry,
        params: MakeValidParams,
    ) -> GeosResult<Geometry> {
        match params.method {
            MakeValidMethod::Linework => Self::new().build(geom),
            MakeValidMethod::Structure => GeometryFixer::new(geom)
                .with_keep_collapsed(params.keep_collapsed)
                .get_result(),
        }
    }

    /// Returns a valid version of `geom` using the linework method
    /// (`MakeValid::build`).
    pub fn build(&self, geom: &Geometry) -> GeosResult<Geometry> {
        if IsValidOp::validate(geom)?.is_none() {
            return Ok(geom.clone());
        }

        match geom {
            Geometry::LineString(ls) => make_valid_line(ls),
            Geometry::MultiLineString(mls) => make_valid_multi_line(mls),
            Geometry::Polygon(_) | Geometry::MultiPolygon(_) => make_valid_poly(geom),
            Geometry::GeometryCollection(gc) => make_valid_collection(gc),
            _ => Err(GeosError::unsupported_operation(
                "MakeValid does not support this geometry type",
            )),
        }
    }
}

#[inline]
fn make_valid_sym_difference(g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry> {
    OverlayNGRobust::overlay(g0, g1, OverlayOpCode::SymDifference)
}

#[inline]
fn make_valid_difference(g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry> {
    OverlayNGRobust::overlay(g0, g1, OverlayOpCode::Difference)
}

#[inline]
fn make_valid_union(g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry> {
    OverlayNGRobust::overlay(g0, g1, OverlayOpCode::Union)
}

/// Fully nodes linear linework by unioning it with its first vertex
/// (`nodeLineWithFirstCoordinate`).
fn node_line_with_first_coordinate(geom: &Geometry) -> GeosResult<Option<Geometry>> {
    if geom.is_empty() {
        return Ok(None);
    }

    let first_point: Option<Point> = match geom {
        Geometry::LineString(line) => line.point_n(0),
        Geometry::MultiLineString(mls) => mls
            .geometry_n(0)
            .and_then(|l| l.point_n(0))
            .or_else(|| mls.geometries().iter().find_map(|l| l.point_n(0))),
        _ => {
            return Err(GeosError::unsupported_operation(
                "nodeLineWithFirstCoordinate requires LineString or MultiLineString",
            ));
        }
    };

    let Some(pt) = first_point else {
        return Ok(None);
    };

    let pt_geom: Geometry = pt.into();
    make_valid_union(geom, &pt_geom).map(Some)
}

fn make_valid_line(line: &LineString) -> GeosResult<Geometry> {
    let line_geom: Geometry = line.clone().into();
    match node_line_with_first_coordinate(&line_geom)? {
        Some(g) => Ok(g),
        None => Ok(line
            .factory()
            .create_empty_line_string(line.has_z(), line.has_m())
            .into()),
    }
}

fn make_valid_multi_line(mls: &MultiLineString) -> GeosResult<Geometry> {
    let mut points: Vec<Point> = Vec::new();
    let mut lines: Vec<LineString> = Vec::new();

    for subgeom in mls.geometries() {
        let sub_geom: Geometry = subgeom.clone().into();
        let Some(valid_sub) = node_line_with_first_coordinate(&sub_geom)? else {
            continue;
        };
        if valid_sub.is_empty() {
            continue;
        }

        match valid_sub {
            Geometry::Point(pt) => points.push(pt),
            Geometry::LineString(ls) => lines.push(ls),
            Geometry::MultiLineString(valid_mls) => {
                lines.extend(valid_mls.into_geometries());
            }
            _ => {
                return Err(GeosError::unsupported_operation(
                    "MakeValidMultiLine produced unexpected component geometry type",
                ));
            }
        }
    }

    let factory = mls.factory();

    let points_ret: Option<Geometry> = if points.len() > 1 {
        Some(factory.create_multi_point(points).into())
    } else {
        points.pop().map(Geometry::Point)
    };

    let lines_ret: Option<Geometry> = if lines.len() > 1 {
        Some(factory.create_multi_line_string(lines).into())
    } else {
        lines.pop().map(Geometry::LineString)
    };

    match (points_ret, lines_ret) {
        (Some(pts), Some(lns)) => Ok(factory.create_geometry_collection(vec![pts, lns]).into()),
        (Some(pts), None) => Ok(pts),
        (None, Some(lns)) => Ok(lns),
        (None, None) => Ok(factory.create_empty_multi_line_string().into()),
    }
}

/// Extracts all unique 2D coordinates of `geom` into a `MultiPoint`
/// (`extractUniquePoints`).
fn extract_unique_points(geom: &Geometry) -> Geometry {
    let mut filter = UniqueCoordinateArrayFilter::new();
    geom.apply_ro(&mut filter);

    let factory = geom.factory();
    let points: Vec<Point> = filter
        .into_coords()
        .into_iter()
        .map(|c| factory.create_point_xyz(c))
        .collect();

    factory.create_multi_point(points).into()
}

fn make_valid_poly(geom: &Geometry) -> GeosResult<Geometry> {
    let factory = geom.factory();
    let bound = geom.boundary()?;

    // Use noded boundaries as initial cut edges.
    let Some(mut cut_edges) = node_line_with_first_coordinate(&bound)? else {
        return Ok(factory.create_empty_polygon(false, false).into());
    };

    // Retrieve any vertices dropped when linework collapsed to points during noding.
    let pi = extract_unique_points(&bound);
    let po = extract_unique_points(&cut_edges);
    let collapse_points = make_valid_difference(&pi, &po)?;

    // Start with an empty Polygon as the accumulated valid area.
    let mut area: Geometry = factory.create_empty_polygon(false, false).into();

    // Iteratively polygonize remaining edges, toggling coverage via symmetric
    // difference, and subtracting the newly formed ring boundaries from cut_edges.
    while cut_edges.num_geometries() > 0 {
        let new_area = BuildArea::build_area(&cut_edges)?;
        if new_area.is_empty() {
            break;
        }

        let new_area_bound = new_area.boundary()?;
        area = make_valid_sym_difference(&area, &new_area)?;
        cut_edges = make_valid_difference(&cut_edges, &new_area_bound)?;
    }

    let mut vgeoms: Vec<Geometry> = Vec::with_capacity(3);
    if !area.is_empty() {
        vgeoms.push(area);
    }
    if !cut_edges.is_empty() {
        vgeoms.push(cut_edges);
    }
    if !collapse_points.is_empty() {
        vgeoms.push(collapse_points);
    }

    if vgeoms.len() == 1 {
        return Ok(vgeoms.pop().expect("len == 1"));
    }

    Ok(factory.create_geometry_collection(vgeoms).into())
}

fn make_valid_collection(coll: &GeometryCollection) -> GeosResult<Geometry> {
    let mut valid_geoms = Vec::with_capacity(coll.num_geometries());
    let mv = MakeValid::new();
    for geom in coll.geometries() {
        valid_geoms.push(mv.build(geom)?);
    }
    Ok(coll
        .factory()
        .create_geometry_collection(valid_geoms)
        .into())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::{GeometryFactory, GeometryTypeId, LinearRing, Polygon};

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
    fn make_valid_preserves_already_valid_and_empty_geometries() {
        let gf = GeometryFactory::with_srid(4326);

        let valid_poly: Geometry = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
            &[],
        )
        .into();
        let out = MakeValid::make_valid(&valid_poly).unwrap();
        assert!(out.equals_identical(&valid_poly));
        assert_eq!(out.srid(), 4326);

        let empty_poly: Geometry = gf.create_empty_polygon(false, false).into();
        let out_empty = MakeValid::make_valid(&empty_poly).unwrap();
        assert!(out_empty.is_empty());
        assert_eq!(out_empty.geometry_type_id(), GeometryTypeId::Polygon);
    }

    #[test]
    fn make_valid_bowtie_polygon_splits_into_valid_multipolygon() {
        let gf = GeometryFactory::new();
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
        assert!(!IsValidOp::check_valid(&bowtie).unwrap());

        let valid = MakeValid::make_valid(&bowtie).unwrap();
        assert!(IsValidOp::check_valid(&valid).unwrap());
        assert_eq!(valid.geometry_type_id(), GeometryTypeId::MultiPolygon);
        assert_eq!(valid.num_geometries(), 2);
        assert!((valid.area() - 50.0).abs() < 1e-10);
    }

    #[test]
    fn make_valid_polygon_with_spike_retains_area_and_cut_edge() {
        let gf = GeometryFactory::new();
        // 10x10 square with a zero-width spike protruding from (10,5) to (15,5) and back.
        let spiky: Geometry = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 5.0),
                (15.0, 5.0),
                (10.0, 5.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
            &[],
        )
        .into();
        assert!(!IsValidOp::check_valid(&spiky).unwrap());

        let valid = MakeValid::make_valid(&spiky).unwrap();
        assert!(IsValidOp::check_valid(&valid).unwrap());
        assert_eq!(valid.geometry_type_id(), GeometryTypeId::GeometryCollection);
        assert_eq!(valid.num_geometries(), 2);
        assert!((valid.area() - 100.0).abs() < 1e-10);
        // Linework preserves the 5-unit spike as a LineString component.
        let spike_len: f64 = (0..valid.num_geometries())
            .filter_map(|i| valid.geometry_n(i))
            .filter(|g| g.geometry_type_id() == GeometryTypeId::LineString)
            .map(|g| g.length())
            .sum();
        assert!((spike_len - 5.0).abs() < 1e-10);
    }

    #[test]
    fn make_valid_collapsed_linestring_and_multilinestring() {
        let gf = GeometryFactory::new();

        // Degenerate LineString with repeated vertices collapses to Point.
        let collapsed_ls = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(3.0, 4.0),
                CoordinateXY::new(3.0, 4.0),
            ]))
            .unwrap();
        let ls_geom: Geometry = collapsed_ls.clone().into();
        assert!(!IsValidOp::check_valid(&ls_geom).unwrap());

        let fixed_ls = MakeValid::make_valid(&ls_geom).unwrap();
        assert!(IsValidOp::check_valid(&fixed_ls).unwrap());
        assert_eq!(fixed_ls.geometry_type_id(), GeometryTypeId::Point);
        assert_eq!(fixed_ls.coordinate(), Some(CoordinateXY::new(3.0, 4.0)));

        // MultiLineString with one collapsed line and one valid line -> GeometryCollection(Point, LineString).
        let valid_ls = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
            ]))
            .unwrap();
        let mls: Geometry = gf
            .create_multi_line_string(vec![collapsed_ls, valid_ls])
            .into();
        assert!(!IsValidOp::check_valid(&mls).unwrap());

        let fixed_mls = MakeValid::make_valid(&mls).unwrap();
        assert!(IsValidOp::check_valid(&fixed_mls).unwrap());
        assert_eq!(
            fixed_mls.geometry_type_id(),
            GeometryTypeId::GeometryCollection
        );
        assert_eq!(fixed_mls.num_geometries(), 2);
    }

    #[test]
    fn make_valid_polygon_collapsed_to_point_recovers_collapse_point() {
        let gf = GeometryFactory::new();
        // Polygon whose ring is 4 copies of the same point.
        let pt_poly: Geometry =
            make_poly(&gf, &[(2.0, 3.0), (2.0, 3.0), (2.0, 3.0), (2.0, 3.0)], &[]).into();
        assert!(!IsValidOp::check_valid(&pt_poly).unwrap());

        let fixed = MakeValid::make_valid(&pt_poly).unwrap();
        assert!(IsValidOp::check_valid(&fixed).unwrap());
        assert_eq!(fixed.geometry_type_id(), GeometryTypeId::Point);
        assert_eq!(fixed.coordinate(), Some(CoordinateXY::new(2.0, 3.0)));
    }

    #[test]
    fn make_valid_overlapping_multipolygon_and_collection_and_unsupported() {
        let gf = GeometryFactory::new();

        // 1. Horizontally overlapping MultiPolygon sharing top/bottom edges:
        //    Iteration 1 unions into [0,15]x[0,10] (area 150), leaving the two internal
        //    vertical segments as cut edges -> GeometryCollection(Polygon, MultiLineString).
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
        let mp_horiz: Geometry = gf.create_multi_polygon(vec![p1.clone(), p2]).into();
        assert!(!IsValidOp::check_valid(&mp_horiz).unwrap());

        let fixed_horiz = MakeValid::make_valid(&mp_horiz).unwrap();
        assert!(IsValidOp::check_valid(&fixed_horiz).unwrap());
        assert_eq!(
            fixed_horiz.geometry_type_id(),
            GeometryTypeId::GeometryCollection
        );
        assert!((fixed_horiz.area() - 150.0).abs() < 1e-10);

        // 2. Diagonally overlapping MultiPolygon ([0,10]^2 and [5,15]^2):
        //    Iteration 1 builds the outer union (area 175), leaving the closed inner square
        //    [5,10]^2 (area 25); iteration 2 polygonizes [5,10]^2 and sym-diffs it out -> area 150.
        let p3 = make_poly(
            &gf,
            &[
                (5.0, 5.0),
                (15.0, 5.0),
                (15.0, 15.0),
                (5.0, 15.0),
                (5.0, 5.0),
            ],
            &[],
        );
        let mp_diag: Geometry = gf.create_multi_polygon(vec![p1, p3]).into();
        assert!(!IsValidOp::check_valid(&mp_diag).unwrap());

        let fixed_diag = MakeValid::make_valid(&mp_diag).unwrap();
        assert!(IsValidOp::check_valid(&fixed_diag).unwrap());
        assert!((fixed_diag.area() - 150.0).abs() < 1e-10);

        // 3. MakeValidParams with Structure method fixes diagonally overlapping MultiPolygon
        //    by unioning both shells (area 175).
        let fixed_struct = MakeValid::make_valid_with_params(
            &mp_diag,
            MakeValidParams::new()
                .with_method(MakeValidMethod::Structure)
                .with_keep_collapsed(false),
        )
        .unwrap();
        assert!(IsValidOp::check_valid(&fixed_struct).unwrap());
        assert!((fixed_struct.area() - 175.0).abs() < 1e-10);

        // 4. GeometryCollection containing a bowtie and a valid point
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
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        let gc: Geometry = gf.create_geometry_collection(vec![bowtie, pt]).into();
        let fixed_gc = MakeValid::make_valid(&gc).unwrap();
        assert!(IsValidOp::check_valid(&fixed_gc).unwrap());
        assert_eq!(
            fixed_gc.geometry_type_id(),
            GeometryTypeId::GeometryCollection
        );
        assert!((fixed_gc.area() - 50.0).abs() < 1e-10);

        // 5. Invalid Point (NaN) is unsupported by MakeValid linework
        let nan_pt: Geometry = gf.create_point_xy(CoordinateXY::new(f64::NAN, 0.0)).into();
        assert!(matches!(
            MakeValid::make_valid(&nan_pt),
            Err(GeosError::UnsupportedOperation(_))
        ));
    }
}
