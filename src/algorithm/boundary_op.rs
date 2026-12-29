//! Topological boundary computation with configurable [`BoundaryNodeRule`]
//! (`geos::operation::BoundaryOp`) matching GEOS 3.15.1
//! (`include/geos/operation/BoundaryOp.h` and `src/operation/BoundaryOp.cpp`).

use std::collections::BTreeMap;

use crate::core::{
    BoundaryNodeRule, CoordKey2D, CoordinateSequence, CoordinateXYZM, Dimension, GeosResult,
};
use crate::geom::{
    CurveRef, Geometry, GeometryFactory, GeometryRef, MultiCurve, MultiLineString, Point,
};

/// Computes the topological boundary of a [`Geometry`] using an explicit [`BoundaryNodeRule`]
/// (`geos::operation::BoundaryOp`).
///
/// Always returns a geometry of the appropriate dimension for the boundary (even if the input
/// is empty). The boundary of 0-dimensional geometries (`Point`, `MultiPoint`) is always an
/// empty `GeometryCollection`.
#[derive(Debug, Clone, Copy)]
pub struct BoundaryOp<'a> {
    geom: GeometryRef<'a>,
    factory: GeometryFactory,
    bn_rule: BoundaryNodeRule,
}

impl<'a> BoundaryOp<'a> {
    /// Creates a new `BoundaryOp` using the default OGC SFS Mod-2 [`BoundaryNodeRule`].
    #[inline]
    pub const fn new(geom: &'a Geometry) -> Self {
        Self::with_rule(geom, BoundaryNodeRule::Mod2)
    }

    /// Creates a new `BoundaryOp` for `geom` with the specified `bn_rule`.
    #[inline]
    pub const fn with_rule(geom: &'a Geometry, bn_rule: BoundaryNodeRule) -> Self {
        Self::from_ref(geom.as_ref(), bn_rule)
    }

    /// Creates a new `BoundaryOp` from a borrowed [`GeometryRef`] and `bn_rule`.
    #[inline]
    pub const fn from_ref(geom: GeometryRef<'a>, bn_rule: BoundaryNodeRule) -> Self {
        Self {
            geom,
            factory: geom.factory(),
            bn_rule,
        }
    }

    /// Computes the boundary of `g` using the default OGC SFS Mod-2 rule.
    pub fn get_boundary_default(g: &'a Geometry) -> GeosResult<Geometry> {
        Self::new(g).get_boundary()
    }

    /// Computes the boundary of `g` using an explicit `bn_rule`.
    pub fn get_boundary_with_rule(
        g: &'a Geometry,
        bn_rule: BoundaryNodeRule,
    ) -> GeosResult<Geometry> {
        Self::with_rule(g, bn_rule).get_boundary()
    }

    /// Tests whether `geom` has a non-empty boundary under `boundary_node_rule`
    /// (`BoundaryOp::hasBoundary`).
    pub fn has_boundary(
        geom: &'a Geometry,
        boundary_node_rule: BoundaryNodeRule,
    ) -> GeosResult<bool> {
        if geom.is_empty() {
            return Ok(false);
        }
        match geom.dimension() {
            Dimension::P => Ok(false),
            Dimension::L => {
                let boundary = Self::get_boundary_with_rule(geom, boundary_node_rule)?;
                Ok(!boundary.is_empty())
            }
            _ => Ok(true),
        }
    }

    /// Computes and returns the boundary [`Geometry`].
    pub fn get_boundary(&self) -> GeosResult<Geometry> {
        match self.geom {
            GeometryRef::LineString(ls) => Ok(self.boundary_curve(CurveRef::LineString(ls))),
            GeometryRef::LinearRing(lr) => Ok(self.boundary_curve(CurveRef::LinearRing(lr))),
            GeometryRef::CircularString(cs) => {
                Ok(self.boundary_curve(CurveRef::CircularString(cs)))
            }
            GeometryRef::CompoundCurve(cc) => Ok(self.boundary_curve(CurveRef::CompoundCurve(cc))),
            GeometryRef::MultiLineString(mls) => self.boundary_multi_line_string(mls),
            GeometryRef::MultiCurve(mc) => self.boundary_multi_curve(mc),
            other => other.boundary(),
        }
    }

    // ------------------------------------------------------------------------
    // Internal curve & multi-curve boundary helpers
    // ------------------------------------------------------------------------

    fn boundary_curve(&self, line: CurveRef<'_>) -> Geometry {
        if self.geom.is_empty() {
            return self.factory.create_empty_multi_point().into();
        }

        if line.is_closed() {
            let closed_endpoint_on_boundary = self.bn_rule.is_in_boundary(2);
            if closed_endpoint_on_boundary {
                return line.start_point().map_or_else(
                    || self.factory.create_empty_multi_point().into(),
                    Geometry::Point,
                );
            }
            return self.factory.create_empty_multi_point().into();
        }

        let mut pts: Vec<Point> = Vec::with_capacity(2);
        if let Some(start) = line.start_point() {
            pts.push(start);
        }
        if let Some(end) = line.end_point() {
            pts.push(end);
        }
        self.factory.create_multi_point(pts).into()
    }

    fn boundary_multi_line_string(&self, mls: &MultiLineString) -> GeosResult<Geometry> {
        if mls.is_empty() {
            return Ok(self.factory.create_empty_multi_point().into());
        }
        let curves = mls.geometries().iter().map(CurveRef::LineString);
        let bdy_pts = self.compute_boundary_coordinates(curves, mls.has_z(), mls.has_m());
        self.build_boundary_points(&bdy_pts)
    }

    fn boundary_multi_curve(&self, mc: &MultiCurve) -> GeosResult<Geometry> {
        if mc.is_empty() {
            return Ok(self.factory.create_empty_multi_point().into());
        }
        let curves = mc.geometries().iter().map(|c| c.as_ref());
        let bdy_pts = self.compute_boundary_coordinates(curves, mc.has_z(), mc.has_m());
        self.build_boundary_points(&bdy_pts)
    }

    fn build_boundary_points(&self, bdy_pts: &CoordinateSequence) -> GeosResult<Geometry> {
        if bdy_pts.len() == 1 {
            let mut single =
                CoordinateSequence::with_zm_capacity(1, bdy_pts.has_z(), bdy_pts.has_m());
            single.append_range(bdy_pts, 0, 0);
            return Ok(self.factory.create_point_from_sequence(single)?.into());
        }
        Ok(self
            .factory
            .create_multi_point_from_sequence(bdy_pts)
            .into())
    }

    fn compute_boundary_coordinates<'b>(
        &self,
        curves: impl Iterator<Item = CurveRef<'b>>,
        has_z: bool,
        has_m: bool,
    ) -> CoordinateSequence {
        let mut bdy_pts = CoordinateSequence::with_zm(0, has_z, has_m);
        let mut endpoint_map: BTreeMap<CoordKey2D, (CoordinateXYZM, i32)> = BTreeMap::new();

        for line in curves {
            if line.num_points() == 0 {
                continue;
            }
            let Some(first_pts) = first_sequence(line) else {
                continue;
            };
            let Some(last_pts) = last_sequence(line) else {
                continue;
            };

            let start = first_pts.get_xyzm(0);
            let end = last_pts.get_xyzm(last_pts.len() - 1);

            endpoint_map
                .entry(CoordKey2D::from_coord(&start))
                .and_modify(|entry| entry.1 += 1)
                .or_insert((start, 1));
            endpoint_map
                .entry(CoordKey2D::from_coord(&end))
                .and_modify(|entry| entry.1 += 1)
                .or_insert((end, 1));
        }

        for &(coord, valence) in endpoint_map.values() {
            if self.bn_rule.is_in_boundary(valence) {
                bdy_pts.push(coord);
            }
        }

        bdy_pts
    }
}

fn first_sequence(curve: CurveRef<'_>) -> Option<&CoordinateSequence> {
    match curve {
        CurveRef::CompoundCurve(cc) => {
            for section in cc.curves() {
                if !section.is_empty() {
                    return Some(section.coordinates_ro());
                }
            }
            None
        }
        CurveRef::LineString(ls) => (!ls.is_empty()).then(|| ls.coordinates_ro()),
        CurveRef::LinearRing(lr) => (!lr.is_empty()).then(|| lr.coordinates_ro()),
        CurveRef::CircularString(cs) => (!cs.is_empty()).then(|| cs.coordinates_ro()),
    }
}

fn last_sequence(curve: CurveRef<'_>) -> Option<&CoordinateSequence> {
    match curve {
        CurveRef::CompoundCurve(cc) => {
            for section in cc.curves().iter().rev() {
                if !section.is_empty() {
                    return Some(section.coordinates_ro());
                }
            }
            None
        }
        CurveRef::LineString(ls) => (!ls.is_empty()).then(|| ls.coordinates_ro()),
        CurveRef::LinearRing(lr) => (!lr.is_empty()).then(|| lr.coordinates_ro()),
        CurveRef::CircularString(cs) => (!cs.is_empty()).then(|| cs.coordinates_ro()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;
    use crate::geom::{Curve, CurveBuilder, GeometryTypeId};

    #[test]
    fn boundary_op_all_four_rules_on_curves_and_multilinestrings() {
        let gf = GeometryFactory::new();

        // Closed ring: Mod2 -> empty, EndPoint -> start point, MultiValent -> start point, MonoValent -> empty
        let ring: Geometry = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(4.0, 0.0),
                CoordinateXY::new(4.0, 4.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert!(!BoundaryOp::has_boundary(&ring, BoundaryNodeRule::Mod2).unwrap());
        assert!(BoundaryOp::has_boundary(&ring, BoundaryNodeRule::EndPoint).unwrap());
        assert!(BoundaryOp::has_boundary(&ring, BoundaryNodeRule::MultiValentEndPoint).unwrap());
        assert!(!BoundaryOp::has_boundary(&ring, BoundaryNodeRule::MonoValentEndPoint).unwrap());

        let ep_bdy = BoundaryOp::get_boundary_with_rule(&ring, BoundaryNodeRule::EndPoint).unwrap();
        assert_eq!(ep_bdy.geometry_type_id(), GeometryTypeId::Point);
        assert_eq!(ep_bdy.coordinate(), Some(CoordinateXY::new(0.0, 0.0)));

        // Y-junction MultiLineString: 3 lines meeting at (1, 0) (valence 3), outer ends valence 1
        let l1 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
            ]))
            .unwrap();
        let l2 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(2.0, 1.0),
            ]))
            .unwrap();
        let l3 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(2.0, -1.0),
            ]))
            .unwrap();
        let mls: Geometry = gf.create_multi_line_string(vec![l1, l2, l3]).into();

        // Mod2: all 4 endpoints have odd valence (1, 3, 1, 1) -> 4 points
        assert_eq!(
            BoundaryOp::get_boundary_with_rule(&mls, BoundaryNodeRule::Mod2)
                .unwrap()
                .num_geometries(),
            4
        );
        // MultiValent: only (1, 0) has valence > 1 -> single Point(1, 0)
        let mv = BoundaryOp::get_boundary_with_rule(&mls, BoundaryNodeRule::MultiValentEndPoint)
            .unwrap();
        assert_eq!(mv.geometry_type_id(), GeometryTypeId::Point);
        assert_eq!(mv.coordinate(), Some(CoordinateXY::new(1.0, 0.0)));
        // MonoValent: only the 3 outer endpoints have valence == 1 -> 3-point MultiPoint
        assert_eq!(
            BoundaryOp::get_boundary_with_rule(&mls, BoundaryNodeRule::MonoValentEndPoint)
                .unwrap()
                .num_geometries(),
            3
        );
    }

    #[test]
    fn boundary_op_multicurve_and_points_and_polygons() {
        let gf = GeometryFactory::new();

        // Two curves meeting at (2, 0) in a MultiCurve -> Mod2 boundary is (0, 0) and (4, 0)
        let arc = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap();
        let mut cb = CurveBuilder::new(gf, false, false);
        cb.add_sequence(
            &CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(3.0, 1.0),
                CoordinateXY::new(4.0, 0.0),
            ]),
            true,
        );
        let c2 = cb.into_geometry().unwrap();
        let mc: Geometry = gf
            .create_multi_curve(vec![Curve::CircularString(arc), c2])
            .into();

        let bdy = BoundaryOp::get_boundary_default(&mc).unwrap();
        assert_eq!(bdy.geometry_type_id(), GeometryTypeId::MultiPoint);
        assert_eq!(bdy.num_geometries(), 2);

        // Point has no boundary
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 1.0)).into();
        assert!(!BoundaryOp::has_boundary(&pt, BoundaryNodeRule::Mod2).unwrap());

        // Polygon always has boundary
        let poly: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(0.0, 2.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert!(BoundaryOp::has_boundary(&poly, BoundaryNodeRule::Mod2).unwrap());
        assert_eq!(
            BoundaryOp::get_boundary_default(&poly)
                .unwrap()
                .geometry_type_id(),
            GeometryTypeId::LineString
        );

        // MultiLineString with XYZM single-point boundary preserves Z and M
        let z1 = gf
            .create_line_string(CoordinateSequence::from_xyzm(&[
                CoordinateXYZM::new(0.0, 0.0, 1.0, 10.0),
                CoordinateXYZM::new(1.0, 0.0, 2.0, 20.0),
            ]))
            .unwrap();
        let z2 = gf
            .create_line_string(CoordinateSequence::from_xyzm(&[
                CoordinateXYZM::new(1.0, 0.0, 3.0, 30.0),
                CoordinateXYZM::new(0.0, 1.0, 4.0, 40.0),
            ]))
            .unwrap();
        let mls_zm: Geometry = gf.create_multi_line_string(vec![z1, z2]).into();
        let bdy_mv =
            BoundaryOp::get_boundary_with_rule(&mls_zm, BoundaryNodeRule::MultiValentEndPoint)
                .unwrap();
        assert_eq!(bdy_mv.geometry_type_id(), GeometryTypeId::Point);
        let pt_zm = bdy_mv.as_point().unwrap();
        assert!(pt_zm.has_z());
        assert!(pt_zm.has_m());
        assert_eq!(
            pt_zm.coordinates_ro().get_xyzm(0),
            CoordinateXYZM::new(1.0, 0.0, 2.0, 20.0)
        );
    }
}
