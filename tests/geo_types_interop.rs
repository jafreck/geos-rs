#![cfg(feature = "geo-types")]

use geo_types::{
    coord, line_string, point, polygon, Coord, Geometry as GeoGeom, GeometryCollection as GeoGC,
    Line as GeoLine, LineString as GeoLineString, MultiLineString as GeoMLS, MultiPoint as GeoMP,
    MultiPolygon as GeoMPoly, Point as GeoPoint, Polygon as GeoPolygon, Rect as GeoRect,
    Triangle as GeoTriangle,
};
use geos_rs::{
    CoordinateXY, Geometry, GeometryCollection, GeometryTypeId, GeosError, LineString,
    MultiLineString, MultiPoint, MultiPolygon, Point, Polygon,
};

#[test]
fn coord_and_point_roundtrips() {
    let gc = coord! { x: 1.5, y: -2.25 };
    let c: CoordinateXY = gc.into();
    assert_eq!(c, CoordinateXY::new(1.5, -2.25));
    let gc_back: Coord<f64> = c.into();
    assert_eq!(gc_back, gc);

    let gp = point! { x: 3.0, y: 4.0 };
    let p: Point = gp.into();
    assert_eq!(p.x().unwrap(), 3.0);
    assert_eq!(p.y().unwrap(), 4.0);
    let gp_back: GeoPoint<f64> = (&p).try_into().unwrap();
    assert_eq!(gp_back, gp);
    let gp_owned: GeoPoint<f64> = p.try_into().unwrap();
    assert_eq!(gp_owned, gp);

    let g: Geometry = gp.into();
    let gg: GeoGeom<f64> = g.try_into().unwrap();
    assert_eq!(gg, GeoGeom::Point(gp));
}

#[test]
fn line_rect_triangle_conversions() {
    let line = GeoLine::new(coord! { x: 0.0, y: 0.0 }, coord! { x: 10.0, y: 5.0 });
    let ls: LineString = line.into();
    assert_eq!(ls.num_points(), 2);
    let gls: GeoLineString<f64> = ls.into();
    assert_eq!(gls, line_string![(x: 0.0, y: 0.0), (x: 10.0, y: 5.0)]);

    let rect = GeoRect::new(coord! { x: 1.0, y: 2.0 }, coord! { x: 5.0, y: 6.0 });
    let poly: Polygon = rect.into();
    assert!((poly.area() - 16.0).abs() < 1e-12);
    assert!(Geometry::from(rect).is_valid().unwrap());

    let tri = GeoTriangle::new(
        coord! { x: 0.0, y: 0.0 },
        coord! { x: 4.0, y: 0.0 },
        coord! { x: 0.0, y: 3.0 },
    );
    let tri_geom: Geometry = tri.into();
    assert!((tri_geom.area() - 6.0).abs() < 1e-12);
    assert!(tri_geom.is_valid().unwrap());
}

#[test]
fn linestring_polygon_and_collections_roundtrip() {
    let gls = line_string![(x: 0.0, y: 0.0), (x: 5.0, y: 5.0), (x: 10.0, y: 0.0)];
    let ls: LineString = (&gls).try_into().unwrap();
    assert_eq!(GeoLineString::from(ls), gls);

    // Empty linestring roundtrips cleanly
    let empty_gls: GeoLineString<f64> = GeoLineString(vec![]);
    let empty_ls: LineString = (&empty_gls).try_into().unwrap();
    assert!(empty_ls.is_empty());
    assert_eq!(GeoLineString::from(empty_ls), empty_gls);

    // 1-point linestring is rejected by GEOS invariants
    let bad_gls = GeoLineString(vec![coord! { x: 1.0, y: 2.0 }]);
    assert!(matches!(
        LineString::try_from(bad_gls),
        Err(GeosError::IllegalArgument(_))
    ));

    // Polygon with hole
    let gpoly = polygon!(
        exterior: [
            (x: 0.0, y: 0.0),
            (x: 10.0, y: 0.0),
            (x: 10.0, y: 10.0),
            (x: 0.0, y: 10.0),
            (x: 0.0, y: 0.0),
        ],
        interiors: [[
            (x: 2.0, y: 2.0),
            (x: 2.0, y: 8.0),
            (x: 8.0, y: 8.0),
            (x: 8.0, y: 2.0),
            (x: 2.0, y: 2.0),
        ]],
    );
    let poly: Polygon = (&gpoly).try_into().unwrap();
    assert!((poly.area() - 64.0).abs() < 1e-12);
    assert_eq!(GeoPolygon::from(poly), gpoly);

    // Empty polygon roundtrips cleanly
    let empty_gpoly: GeoPolygon<f64> = GeoPolygon::new(GeoLineString(vec![]), vec![]);
    let empty_poly: Polygon = (&empty_gpoly).try_into().unwrap();
    assert!(empty_poly.is_empty());
    assert_eq!(GeoPolygon::from(empty_poly), empty_gpoly);

    // MultiPoint, MultiLineString, MultiPolygon, GeometryCollection
    let gmp = GeoMP(vec![point! { x: 1.0, y: 2.0 }, point! { x: 3.0, y: 4.0 }]);
    let mp: MultiPoint = (&gmp).into();
    assert_eq!(GeoMP::try_from(mp).unwrap(), gmp);

    let gmls = GeoMLS(vec![gls.clone()]);
    let mls: MultiLineString = (&gmls).try_into().unwrap();
    assert_eq!(GeoMLS::from(mls), gmls);

    let gmpoly = GeoMPoly(vec![gpoly.clone()]);
    let mpoly: MultiPolygon = (&gmpoly).try_into().unwrap();
    assert_eq!(GeoMPoly::from(mpoly), gmpoly);

    let ggc = GeoGC(vec![
        GeoGeom::Point(point! { x: 0.0, y: 0.0 }),
        GeoGeom::LineString(gls),
        GeoGeom::Polygon(gpoly),
    ]);
    let gc: GeometryCollection = (&ggc).try_into().unwrap();
    assert_eq!(GeoGC::try_from(gc).unwrap(), ggc);
}

#[test]
fn empty_point_and_curved_geometries_return_clear_errors() {
    let empty_pt = Geometry::empty(GeometryTypeId::Point);
    assert!(matches!(
        GeoGeom::try_from(&empty_pt),
        Err(GeosError::IllegalArgument(_))
    ));

    let arc: Geometry = "CIRCULARSTRING (0 0, 1 1, 2 0)".parse().unwrap();
    assert!(matches!(
        GeoGeom::try_from(&arc),
        Err(GeosError::UnsupportedOperation(_))
    ));

    // Linearizing first succeeds cleanly
    let linear = arc
        .curve_to_line(geos_rs::CurveToLineParams::default())
        .unwrap();
    let geo_linear: GeoGeom<f64> = linear.try_into().unwrap();
    assert!(matches!(geo_linear, GeoGeom::LineString(_)));
}

#[test]
fn overlay_workflow_with_geo_types() {
    let a = GeoRect::new(coord! { x: 0.0, y: 0.0 }, coord! { x: 10.0, y: 10.0 });
    let b = GeoRect::new(coord! { x: 5.0, y: 5.0 }, coord! { x: 15.0, y: 15.0 });

    let ga: Geometry = a.into();
    let gb: Geometry = b.into();
    let inter = ga.intersection(&gb).unwrap();
    assert!((inter.area() - 25.0).abs() < 1e-12);

    let inter_geo: GeoGeom<f64> = inter.try_into().unwrap();
    assert!(matches!(inter_geo, GeoGeom::Polygon(_)));
}
