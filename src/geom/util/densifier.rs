//! Geometry densifier (`geos::geom::util::Densifier`) matching GEOS 3.15.1
//! (`include/geos/geom/util/Densifier.h` and `src/geom/util/Densifier.cpp`).

use crate::core::{
    Coord, Coordinate, CoordinateSequence, CoordinateType, CoordinateXY, CoordinateXYM,
    CoordinateXYZM, GeosError, GeosResult, LineSegment, PrecisionModel,
};

use crate::geom::collection::MultiPolygon;
use crate::geom::factory::GeometryFactory;
use crate::geom::geometry::{Geometry, GeometryRef, GeometryTypeId};
use crate::geom::polygon::Polygon;
use crate::geom::util::transformer::{
    default_transform_multi_polygon, default_transform_polygon, GeometryTransformer,
};

/// Callback type for validating and repairing rough densified polygonal areas
/// (allows higher-layer crates such as `geos-ops` / `geos-api` to inject
/// `IsValidOp` + `GeometryFixer::fix` without introducing cyclic crate dependencies).
pub type AreaFixer<'a> = &'a mut dyn FnMut(Geometry) -> GeosResult<Geometry>;

/// Densifies a [`Geometry`] by inserting extra vertices along line segments so
/// that no resulting segment exceeds a specified distance tolerance
/// (`geos::geom::util::Densifier`).
///
/// Newly inserted coordinates respect the input geometry's [`PrecisionModel`] and
/// linearly interpolate Z and M ordinates when present.
pub struct Densifier<'a> {
    distance_tolerance: f64,
    input_geom: &'a Geometry,
}

impl<'a> Densifier<'a> {
    /// Creates a new `Densifier` for `input_geom`.
    ///
    /// Returns [`GeosError::UnsupportedOperation`] if `input_geom` contains curved
    /// geometry types (matching `geos::util::ensureNoCurvedTypes`).
    pub fn new(input_geom: &'a Geometry) -> GeosResult<Self> {
        if input_geom.has_curved_types() {
            return Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            ));
        }
        Ok(Self {
            distance_tolerance: 0.0,
            input_geom,
        })
    }

    /// Sets the maximum allowed distance between consecutive vertices.
    ///
    /// Returns [`GeosError::IllegalArgument`] if `distance_tolerance` is not strictly
    /// positive (`!(distance_tolerance > 0.0)`, which also rejects `NaN`).
    pub fn set_distance_tolerance(&mut self, distance_tolerance: f64) -> GeosResult<()> {
        if distance_tolerance <= 0.0 || distance_tolerance.is_nan() {
            return Err(GeosError::illegal_argument("Tolerance must be positive"));
        }
        self.distance_tolerance = distance_tolerance;
        Ok(())
    }

    /// Convenience function densifying `geom` using `distance_tolerance`.
    pub fn densify(geom: &Geometry, distance_tolerance: f64) -> GeosResult<Geometry> {
        let mut densifier = Densifier::new(geom)?;
        densifier.set_distance_tolerance(distance_tolerance)?;
        densifier.get_result_geometry()
    }

    /// Convenience function densifying `geom` using `distance_tolerance` and a
    /// custom polygonal area validator/fixer callback (used by higher layers to
    /// wire `IsValidOp` + `GeometryFixer::fix` matching C++ `createValidArea`).
    pub fn densify_with_area_fixer<F>(
        geom: &Geometry,
        distance_tolerance: f64,
        mut area_fixer: F,
    ) -> GeosResult<Geometry>
    where
        F: FnMut(Geometry) -> GeosResult<Geometry>,
    {
        let mut densifier = Densifier::new(geom)?;
        densifier.set_distance_tolerance(distance_tolerance)?;
        densifier.get_result_geometry_with_area_fixer(&mut area_fixer)
    }

    /// Computes and returns the densified geometry.
    pub fn get_result_geometry(&self) -> GeosResult<Geometry> {
        if self.distance_tolerance <= 0.0 || self.distance_tolerance.is_nan() {
            return Err(GeosError::illegal_argument("Tolerance must be positive"));
        }
        if self.input_geom.is_empty() {
            return Ok(self.input_geom.clone());
        }
        let mut transformer = DensifyTransformer {
            distance_tolerance: self.distance_tolerance,
            area_fixer: None,
        };
        transformer.transform(self.input_geom)
    }

    /// Computes and returns the densified geometry, invoking `area_fixer` on
    /// top-level transformed `Polygon` and `MultiPolygon` results.
    pub fn get_result_geometry_with_area_fixer(
        &self,
        area_fixer: AreaFixer<'_>,
    ) -> GeosResult<Geometry> {
        if self.distance_tolerance <= 0.0 || self.distance_tolerance.is_nan() {
            return Err(GeosError::illegal_argument("Tolerance must be positive"));
        }
        if self.input_geom.is_empty() {
            return Ok(self.input_geom.clone());
        }
        let mut transformer = DensifyTransformer {
            distance_tolerance: self.distance_tolerance,
            area_fixer: Some(area_fixer),
        };
        transformer.transform(self.input_geom)
    }

    /// Densifies `pts` so that every segment has length `<= distance_tolerance`,
    /// rounding newly interpolated vertices with `prec_model` and preserving Z/M.
    pub fn densify_points(
        pts: &CoordinateSequence,
        distance_tolerance: f64,
        prec_model: &PrecisionModel,
    ) -> GeosResult<CoordinateSequence> {
        if distance_tolerance <= 0.0 || distance_tolerance.is_nan() {
            return Err(GeosError::illegal_argument("Tolerance must be positive"));
        }

        let has_z = pts.has_z();
        let has_m = pts.has_m();
        let mut coord_list = CoordinateSequence::with_zm(0, has_z, has_m);

        if pts.is_empty() {
            return Ok(coord_list);
        }

        match CoordinateType::from_zm(has_z, has_m) {
            CoordinateType::XY => densify_typed::<CoordinateXY>(
                pts,
                distance_tolerance,
                prec_model,
                &mut coord_list,
                LineSegment::point_along_xy,
            )?,
            CoordinateType::XYZ => densify_typed::<Coordinate>(
                pts,
                distance_tolerance,
                prec_model,
                &mut coord_list,
                LineSegment::point_along_xyz,
            )?,
            CoordinateType::XYM => densify_typed::<CoordinateXYM>(
                pts,
                distance_tolerance,
                prec_model,
                &mut coord_list,
                LineSegment::point_along_xym,
            )?,
            CoordinateType::XYZM => densify_typed::<CoordinateXYZM>(
                pts,
                distance_tolerance,
                prec_model,
                &mut coord_list,
                LineSegment::point_along_xyzm,
            )?,
        }

        Ok(coord_list)
    }
}

fn densify_typed<C: Coord>(
    pts: &CoordinateSequence,
    distance_tolerance: f64,
    prec_model: &PrecisionModel,
    coord_list: &mut CoordinateSequence,
    point_along: fn(f64, &C, &C) -> C,
) -> GeosResult<()> {
    let n = pts.len();
    for i in 1..n {
        let p0 = pts.get::<C>(i - 1);
        let p1 = pts.get::<C>(i);
        coord_list.push_unique(p0, false);

        let len = p0.distance(&p1);
        let densified_seg_count_dbl = (len / distance_tolerance).ceil();
        if densified_seg_count_dbl > f64::from(i32::MAX) {
            return Err(GeosError::generic(
                "Tolerance is too small compared to geometry length",
            ));
        }

        let densified_seg_count = densified_seg_count_dbl as i32;
        if densified_seg_count > 1 {
            let densified_seg_len = len / f64::from(densified_seg_count);
            for j in 1..densified_seg_count {
                let seg_fract = (f64::from(j) * densified_seg_len) / len;
                let mut p = point_along(seg_fract, &p0, &p1);
                prec_model.make_precise_coord(&mut p);
                coord_list.push_unique(p, false);
            }
        } else {
            coord_list.push_unique(p1, false);
        }
    }

    let last = pts.get::<C>(n - 1);
    coord_list.push_unique(last, false);
    Ok(())
}

struct DensifyTransformer<'a> {
    distance_tolerance: f64,
    area_fixer: Option<AreaFixer<'a>>,
}

impl DensifyTransformer<'_> {
    fn create_valid_area(
        &mut self,
        rough_area_geom: Option<Geometry>,
    ) -> GeosResult<Option<Geometry>> {
        match (rough_area_geom, &mut self.area_fixer) {
            (Some(geom), Some(fixer)) => Ok(Some(fixer(geom)?)),
            (geom, _) => Ok(geom),
        }
    }
}

impl GeometryTransformer for DensifyTransformer<'_> {
    fn transform_coordinates(
        &mut self,
        coords: &CoordinateSequence,
        parent: GeometryRef<'_>,
    ) -> GeosResult<CoordinateSequence> {
        let mut new_pts =
            Densifier::densify_points(coords, self.distance_tolerance, parent.precision_model())?;

        if matches!(
            parent,
            GeometryRef::LineString(_) | GeometryRef::LinearRing(_)
        ) && parent.num_points() <= 1
        {
            new_pts.clear();
        }

        Ok(new_pts)
    }

    fn transform_polygon(
        &mut self,
        geom: &Polygon,
        parent: Option<GeometryRef<'_>>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        let rough_geom = default_transform_polygon(self, geom, parent, factory)?;
        // Don't try to correct if the parent MultiPolygon will do this.
        if let Some(p) = parent {
            if p.geometry_type_id() == GeometryTypeId::MultiPolygon {
                return Ok(rough_geom);
            }
        }
        self.create_valid_area(rough_geom)
    }

    fn transform_multi_polygon(
        &mut self,
        geom: &MultiPolygon,
        parent: Option<GeometryRef<'_>>,
        factory: &GeometryFactory,
    ) -> GeosResult<Option<Geometry>> {
        let rough_geom = default_transform_multi_polygon(self, geom, parent, factory)?;
        self.create_valid_area(rough_geom)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn densify_linestring_interpolates_xy_z_m_and_respects_precision_model() {
        let gf = GeometryFactory::new();
        let ls: Geometry = gf
            .create_line_string(CoordinateSequence::from_xyzm(&[
                CoordinateXYZM::new(0.0, 0.0, 10.0, 100.0),
                CoordinateXYZM::new(10.0, 0.0, 20.0, 200.0),
            ]))
            .unwrap()
            .into();

        let dense = Densifier::densify(&ls, 3.0).unwrap();
        let out_ls = dense.as_line_string().unwrap();
        // ceil(10 / 3) = 4 segments => 5 vertices at x = 0, 2.5, 5, 7.5, 10
        assert_eq!(out_ls.num_points(), 5);
        assert!(out_ls.has_z());
        assert!(out_ls.has_m());
        assert_eq!(
            out_ls.coordinates_ro().get_xyzm(2),
            CoordinateXYZM::new(5.0, 0.0, 15.0, 150.0)
        );

        // Fixed precision model rounds inserted X/Y
        let gf_fixed = GeometryFactory::with_precision_model(PrecisionModel::fixed(1.0));
        let ls_fixed: Geometry = gf_fixed
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
            ]))
            .unwrap()
            .into();
        let dense_fixed = Densifier::densify(&ls_fixed, 2.0).unwrap();
        // ceil(5/2)=3 segs => x = 0, round(5/3)=2, round(10/3)=3, 5
        let seq = dense_fixed.as_line_string().unwrap().coordinates_ro();
        assert_eq!(seq.len(), 4);
        assert_eq!(seq.get_xy(1), CoordinateXY::new(2.0, 0.0));
        assert_eq!(seq.get_xy(2), CoordinateXY::new(3.0, 0.0));
    }

    #[test]
    fn densify_validation_empty_point_and_polygon_area_fixer_hook() {
        let gf = GeometryFactory::new();
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();

        // Non-positive or NaN tolerance rejected
        assert!(Densifier::densify(&pt, 0.0).is_err());
        assert!(Densifier::densify(&pt, -1.0).is_err());
        assert!(Densifier::densify(&pt, f64::NAN).is_err());

        // Point and empty geometries preserved
        let dense_pt = Densifier::densify(&pt, 1.0).unwrap();
        assert!(dense_pt.equals_identical(&pt));
        let empty: Geometry = gf.create_empty_line_string(true, false).into();
        let dense_empty = Densifier::densify(&empty, 1.0).unwrap();
        assert!(dense_empty.is_empty());
        assert!(dense_empty.has_z());

        // Tolerance way too small returns clean error (no OOM)
        let huge_ls: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1e12, 0.0),
            ]))
            .unwrap()
            .into();
        assert!(Densifier::densify(&huge_ls, 1.0).is_err());

        // MultiPolygon invokes area fixer once (at MultiPolygon level, not per child Polygon)
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(4.0, 0.0),
                CoordinateXY::new(4.0, 4.0),
                CoordinateXY::new(0.0, 4.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let p = gf.create_polygon_shell(shell).unwrap();
        let mp: Geometry = gf.create_multi_polygon(vec![p.clone(), p]).into();

        let mut fixer_calls = 0usize;
        let dense_mp = Densifier::densify_with_area_fixer(&mp, 2.0, |g| {
            fixer_calls += 1;
            Ok(g)
        })
        .unwrap();
        assert_eq!(fixer_calls, 1);
        assert_eq!(dense_mp.geometry_type_id(), GeometryTypeId::MultiPolygon);
        assert_eq!(
            dense_mp
                .as_multi_polygon()
                .unwrap()
                .geometry_n(0)
                .unwrap()
                .exterior_ring()
                .num_points(),
            9
        );
    }
}
