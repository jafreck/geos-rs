//! Linear-to-curved geometry reconstruction (`geos::algorithm::LineToCurveConverter`)
//! matching GEOS 3.15.1 (`include/geos/algorithm/LineToCurveConverter.h` and
//! `src/algorithm/LineToCurveConverter.cpp`).

use std::sync::Arc;

use crate::core::{
    Angle, CircularArcs, Coord, CoordinateSequence, CoordinateXY, CoordinateXYZM, GeosResult,
    LineToCurveParams,
};
use crate::geom::{
    CircularArc, Curve, CurveBuilder, Geometry, GeometryFactory, LineString, Surface,
};

/// Reconstructs curved geometries (`CircularString`, `CompoundCurve`, `CurvePolygon`,
/// `MultiCurve`, `MultiSurface`) from discretized linear geometries
/// (`geos::algorithm::LineToCurveConverter`).
pub struct LineToCurveConverter {
    curve_builder: CurveBuilder,
}

impl LineToCurveConverter {
    fn new(factory: GeometryFactory, output_z: bool, output_m: bool) -> Self {
        let mut curve_builder = CurveBuilder::new(factory, output_z, output_m);
        // CurvePolygon uses a closed LineString rather than LinearRing
        curve_builder.set_output_linear_ring(false);
        Self { curve_builder }
    }

    /// Constructs a [`Curve`] from `ls`, interpreting successive vertices matching `params`
    /// as circular arcs (`LineToCurveConverter::getCurved`).
    pub fn get_curved(ls: &LineString, params: &LineToCurveParams) -> GeosResult<Curve> {
        let mut converter = Self::new(ls.factory(), ls.has_z(), ls.has_m());
        converter.compute(ls, params)
    }

    /// Converts any [`Geometry`] into its curved counterpart matching GEOS 3.15.1
    /// `Geometry::getCurved(const LineToCurveParams&)`.
    pub fn get_curved_geometry(
        geom: &Geometry,
        params: &LineToCurveParams,
    ) -> GeosResult<Geometry> {
        let factory = geom.factory();
        match geom {
            Geometry::Point(_)
            | Geometry::MultiPoint(_)
            | Geometry::CircularString(_)
            | Geometry::CompoundCurve(_)
            | Geometry::CurvePolygon(_)
            | Geometry::MultiCurve(_)
            | Geometry::MultiSurface(_) => Ok(geom.clone()),
            Geometry::LineString(ls) => Ok(Self::get_curved(ls, params)?.into()),
            Geometry::LinearRing(lr) => Ok(Self::get_curved(lr.as_line_string(), params)?.into()),
            Geometry::Polygon(poly) => {
                let curved_shell = Self::get_curved(poly.exterior_ring().as_line_string(), params)?;
                let mut is_curved = curved_shell.has_curved_components();
                if poly.num_interior_rings() == 0 {
                    if is_curved {
                        return Ok(factory.create_curve_polygon_shell(curved_shell)?.into());
                    }
                    return Ok(geom.clone());
                }
                let mut curved_holes = Vec::with_capacity(poly.num_interior_rings());
                for hole in poly.interior_rings() {
                    let ch = Self::get_curved(hole.as_line_string(), params)?;
                    is_curved |= ch.has_curved_components();
                    curved_holes.push(ch);
                }
                if is_curved {
                    Ok(factory
                        .create_curve_polygon(curved_shell, curved_holes)?
                        .into())
                } else {
                    Ok(geom.clone())
                }
            }
            Geometry::MultiLineString(mls) => {
                let mut curved_geoms = Vec::with_capacity(mls.num_geometries());
                let mut has_curves = false;
                for ls in mls.geometries() {
                    let c = Self::get_curved(ls, params)?;
                    has_curves |= c.has_curved_components();
                    curved_geoms.push(c);
                }
                if has_curves {
                    Ok(factory.create_multi_curve(curved_geoms).into())
                } else {
                    let lines = curved_geoms
                        .into_iter()
                        .map(|c| match c {
                            Curve::LineString(ls) => ls,
                            Curve::LinearRing(lr) => lr.into_line_string(),
                            _ => unreachable!("checked has_curves == false"),
                        })
                        .collect();
                    Ok(factory.create_multi_line_string(lines).into())
                }
            }
            Geometry::MultiPolygon(mp) => {
                let mut curved_geoms = Vec::with_capacity(mp.num_geometries());
                let mut has_curves = false;
                for poly in mp.geometries() {
                    let g = Self::get_curved_geometry(&Geometry::Polygon(poly.clone()), params)?;
                    if g.has_curved_components() {
                        has_curves = true;
                    }
                    curved_geoms.push(g);
                }
                if has_curves {
                    let surfaces = curved_geoms
                        .into_iter()
                        .map(Surface::try_from)
                        .collect::<GeosResult<Vec<_>>>()?;
                    Ok(factory.create_multi_surface(surfaces).into())
                } else {
                    Ok(factory
                        .create_multi_polygon_from_geometries(curved_geoms)?
                        .into())
                }
            }
            Geometry::GeometryCollection(gc) => {
                let mut curved_geoms = Vec::with_capacity(gc.num_geometries());
                for sub in gc.geometries() {
                    curved_geoms.push(Self::get_curved_geometry(sub, params)?);
                }
                Ok(factory.create_geometry_collection(curved_geoms).into())
            }
        }
    }

    // ------------------------------------------------------------------------
    // Core line-to-curve algorithm
    // ------------------------------------------------------------------------

    fn compute(&mut self, ls: &LineString, params: &LineToCurveParams) -> GeosResult<Curve> {
        if ls.is_empty() {
            return Ok(Curve::LineString(ls.clone()));
        }

        let points = ls.shared_coordinates();
        let mut start = 0usize;

        while start + 1 < points.len() {
            if start + 2 >= points.len() {
                self.add_line_coords(points, start, start + 1);
                break;
            }

            let arc = CircularArc::new(Arc::clone(points), start);

            if arc.is_linear() {
                self.add_line_coords(points, start, start + 2);
                start += 2;
                continue;
            }

            if arc.angle() > 2.0 * params.max_angle_radians() {
                self.add_line_coords(points, start, start + 1);
                start += 1;
                continue;
            }

            let mut stop = start + 3;
            let mut found_arc = false;

            // Consume points while they remain on the same circular arc within tolerances.
            // At least one additional point beyond the initial 3 is required to form an arc.
            while stop < points.len() {
                let pt = points.get_xy(stop);
                let center = arc.center();
                let radius = arc.radius();
                let distance = pt.distance(&center);

                // Does the radius match?
                if (distance - radius).abs() > params.radius_tolerance() * radius {
                    break;
                }

                let prev1 = points.get_xy(stop - 1);
                let prev2 = points.get_xy(stop - 2);

                // Check angular step p[stop-1] /_ center /_ p[stop] <= max_angle
                let curr_angle = Angle::angle_between_oriented(&prev1, &center, &pt).abs();
                if curr_angle > params.max_angle_radians() {
                    break;
                }

                // Check consistency with previous angular step
                let prev_angle = Angle::angle_between_oriented(&prev2, &center, &prev1).abs();
                if (curr_angle - prev_angle).abs() > params.max_angle_difference_radians() {
                    break;
                }

                found_arc = true;
                stop += 1;
            }

            if found_arc {
                self.add_arc(&arc, stop - 1);
                start = stop - 1;
            } else {
                self.add_line_coords(points, start, start + 1);
                start += 1;
            }
        }

        self.curve_builder.get_geometry()
    }

    fn add_line_coords(&mut self, points: &CoordinateSequence, from: usize, to: usize) {
        self.curve_builder.add_range(points, from, to, false);
    }

    fn add_arc(&mut self, arc: &CircularArc, stop: usize) {
        let points = arc.shared_coordinate_sequence();
        let start = arc.coordinate_position();

        let dst_coords = self.curve_builder.get_seq(true);

        let mut x_sum = 0.0;
        let mut y_sum = 0.0;
        let mut n_arc_approximations = 0usize;

        for i in start..=(stop - 2) {
            let a = CircularArc::new(Arc::clone(points), i);
            let center = a.center();
            x_sum += center.x;
            y_sum += center.y;
            n_arc_approximations += 1;
        }

        let average_center = CoordinateXY::new(
            x_sum / (n_arc_approximations as f64),
            y_sum / (n_arc_approximations as f64),
        );

        let p0 = points.get_xyzm(start);
        let p2 = points.get_xyzm(stop);

        let average_radius = 0.5 * (p0.distance(&average_center) + p2.distance(&average_center));

        if p0.equals_2d(&p2) {
            // Arc forms a complete circle
            let is_ccw = CircularArc::new(Arc::clone(points), start).is_ccw();

            let mut p1 =
                CircularArcs::get_midpoint(&p0, &p0, &average_center, average_radius, is_ccw)
                    .to_xyzm();
            let mut p01 =
                CircularArcs::get_midpoint(&p0, &p1, &average_center, average_radius, is_ccw)
                    .to_xyzm();
            let mut p12 =
                CircularArcs::get_midpoint(&p1, &p2, &average_center, average_radius, is_ccw)
                    .to_xyzm();

            dst_coords.push(p0);

            if points.has_z() || points.has_m() {
                let n_points = stop - start + 1;
                if (n_points - 1) % 4 == 0 {
                    let i01 = start + (n_points - 1) / 4;
                    p01.z = points.get_z(i01);
                    p01.m = points.get_m(i01);

                    let i1 = start + (n_points - 1) / 2;
                    p1.z = points.get_z(i1);
                    p1.m = points.get_m(i1);

                    let i12 = start + 3 * (n_points - 1) / 4;
                    p12.z = points.get_z(i12);
                    p12.m = points.get_m(i12);
                } else {
                    get_or_interpolate_midpoint_zm(&mut p1, arc, stop, &average_center);
                    p01.z = 0.5 * (p0.z + p1.z);
                    p01.m = 0.5 * (p0.m + p1.m);
                    p12.z = 0.5 * (p1.z + p2.z);
                    p12.m = 0.5 * (p1.m + p2.m);
                }
            }

            dst_coords.push(p01);
            dst_coords.push(p1);
            dst_coords.push(p12);
            dst_coords.push(p2);
        } else {
            let mut p1 =
                CircularArcs::get_midpoint(&p0, &p2, &average_center, average_radius, arc.is_ccw())
                    .to_xyzm();

            if points.has_z() || points.has_m() {
                get_or_interpolate_midpoint_zm(&mut p1, arc, stop, &average_center);
            }

            dst_coords.push_unique(p0, false);
            dst_coords.push(p1);
            dst_coords.push(p2);
        }
    }
}

/// Interpolates Z and M values at the midpoint of a linearized arc with an even number of vertices.
fn interpolate_midpoint_zm(
    p1: &mut CoordinateXYZM,
    arc: &CircularArc,
    stop: usize,
    center: &CoordinateXY,
) {
    let start = arc.coordinate_position();
    let n_points = stop - start + 1;
    let points = arc.coordinate_sequence();

    let a = points.get_xyzm(start + n_points / 2 - 1);
    let b = points.get_xyzm(start + n_points / 2);

    let theta_a = CircularArcs::get_angle(&a, center);
    let theta_0 = arc.theta0();
    let theta_1 = CircularArcs::get_angle(p1, center);

    let f = if arc.is_ccw() {
        Angle::fraction_ccw(theta_a, theta_0, theta_1)
    } else {
        1.0 - Angle::fraction_ccw(theta_a, theta_1, theta_0)
    };

    let z0 = points.get_z(start);
    let z2 = points.get_z(stop);

    let m0 = points.get_m(start);
    let m2 = points.get_m(stop);

    p1.z = (a.z + b.z - z0 * (1.0 - f) - z2 * (1.0 - f)) / (2.0 * f);
    p1.m = (a.m + b.m - m0 * (1.0 - f) - m2 * (1.0 - f)) / (2.0 * f);
}

/// Assigns Z and M values to the midpoint of an arc reconstructed from a linearized section.
fn get_or_interpolate_midpoint_zm(
    p1: &mut CoordinateXYZM,
    arc: &CircularArc,
    stop: usize,
    center: &CoordinateXY,
) {
    let start = arc.coordinate_position();
    let n_points = stop - start + 1;
    let points = arc.coordinate_sequence();

    if n_points % 2 == 1 {
        let midpoint_index = start + n_points / 2;
        p1.z = points.get_z(midpoint_index);
        p1.m = points.get_m(midpoint_index);
    } else {
        interpolate_midpoint_zm(p1, arc, stop, center);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{constants::MATH_PI, CurveToLineParams};
    use crate::geom::GeometryTypeId;

    #[test]
    fn roundtrip_circular_string_with_zm_and_compound_curve() {
        let gf = GeometryFactory::new();

        // Upper semicircle with Z and M ordinates
        let orig_cs = gf
            .create_circular_string(CoordinateSequence::from_xyzm(&[
                CoordinateXYZM::new(1.0, 0.0, 10.0, 100.0),
                CoordinateXYZM::new(0.0, 1.0, 20.0, 200.0),
                CoordinateXYZM::new(-1.0, 0.0, 30.0, 300.0),
            ]))
            .unwrap();

        let ctl_params = CurveToLineParams::from_step_size_degrees(10.0).unwrap();
        let linearized = orig_cs.linearized(&ctl_params);
        assert!(linearized.num_points() > 10);

        let ltc_params = LineToCurveParams::default();
        let curved = LineToCurveConverter::get_curved(&linearized, &ltc_params).unwrap();
        assert_eq!(curved.geometry_type_id(), GeometryTypeId::CircularString);
        let recovered = curved.as_circular_string().unwrap();
        assert_eq!(recovered.num_points(), 3);
        let seq = recovered.coordinates_ro();
        assert!(seq.get_xy(0).distance(&CoordinateXY::new(1.0, 0.0)) < 1e-12);
        assert!(seq.get_xy(1).distance(&CoordinateXY::new(0.0, 1.0)) < 1e-12);
        assert!(seq.get_xy(2).distance(&CoordinateXY::new(-1.0, 0.0)) < 1e-12);
        assert!((seq.get_z(1) - 20.0).abs() < 1e-9);
        assert!((seq.get_m(1) - 200.0).abs() < 1e-9);

        // Full circle linearized -> recovered as 5-point CircularString
        let full_circle = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let circle_lin = full_circle.linearized(&ctl_params);
        let circle_curved = LineToCurveConverter::get_curved(&circle_lin, &ltc_params).unwrap();
        assert_eq!(
            circle_curved.geometry_type_id(),
            GeometryTypeId::CircularString
        );
        assert_eq!(circle_curved.num_points(), 5);
        assert!((circle_curved.length() - 2.0 * MATH_PI).abs() < 1e-9);

        // D-shaped Polygon (linearized CurvePolygon) -> recovers CurvePolygon
        let mut cb = CurveBuilder::new(gf, false, false);
        cb.add_sequence(
            &CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 2.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(0.0, 0.0),
            ]),
            true,
        );
        cb.close_ring();
        let d_curve = cb.into_geometry().unwrap();
        let cp: Geometry = gf.create_curve_polygon_shell(d_curve).unwrap().into();
        let poly = cp.linearized(&ctl_params).unwrap();
        assert_eq!(poly.geometry_type_id(), GeometryTypeId::Polygon);

        let curved_back = LineToCurveConverter::get_curved_geometry(&poly, &ltc_params).unwrap();
        assert_eq!(curved_back.geometry_type_id(), GeometryTypeId::CurvePolygon);
        assert!((curved_back.area() - MATH_PI / 2.0).abs() < 1e-6);

        // Straight rectangle stays Polygon
        let rect: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
                CoordinateXY::new(5.0, 5.0),
                CoordinateXY::new(0.0, 5.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let rect_curved = LineToCurveConverter::get_curved_geometry(&rect, &ltc_params).unwrap();
        assert_eq!(rect_curved.geometry_type_id(), GeometryTypeId::Polygon);

        // Empty LineString stays empty LineString
        let empty = gf.create_empty_line_string(true, false);
        let empty_curved = LineToCurveConverter::get_curved(&empty, &ltc_params).unwrap();
        assert!(empty_curved.is_empty());
        assert!(empty_curved.has_z());

        // Even-vertex-count linearized arc with Z/M exercises interpolate_midpoint_zm
        let even_params = CurveToLineParams::from_step_size_degrees(36.0).unwrap(); // 180/36 = 5 segs => 6 pts (even)
        let lin_even = orig_cs.linearized(&even_params);
        assert_eq!(lin_even.num_points(), 6);
        let curved_even = LineToCurveConverter::get_curved(&lin_even, &ltc_params).unwrap();
        assert_eq!(
            curved_even.geometry_type_id(),
            GeometryTypeId::CircularString
        );
        let seq_even = curved_even.as_circular_string().unwrap().coordinates_ro();
        assert!((seq_even.get_z(1) - 20.0).abs() < 1e-9);
        assert!((seq_even.get_m(1) - 200.0).abs() < 1e-9);

        // MultiLineString and MultiPolygon upgrade to MultiCurve / MultiSurface when curved
        let mls: Geometry = gf.create_multi_line_string(vec![linearized.clone()]).into();
        let mc = LineToCurveConverter::get_curved_geometry(&mls, &ltc_params).unwrap();
        assert_eq!(mc.geometry_type_id(), GeometryTypeId::MultiCurve);

        let mpoly: Geometry = gf
            .create_multi_polygon(vec![poly.as_polygon().unwrap().clone()])
            .into();
        let ms = LineToCurveConverter::get_curved_geometry(&mpoly, &ltc_params).unwrap();
        assert_eq!(ms.geometry_type_id(), GeometryTypeId::MultiSurface);
    }
}
