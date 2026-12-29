//! Topological point-in-geometry locator (`geos::algorithm::PointLocator`) matching GEOS 3.15.1
//! (`include/geos/algorithm/PointLocator.h` and `src/algorithm/PointLocator.cpp`).

use crate::core::{BoundaryNodeRule, Coord, Location};
use crate::geom::{
    CircularString, CompoundCurve, CurveRef, Geometry, GeometryRef, LineString, Point,
    SimpleCurveRef, SurfaceRef,
};

use crate::algorithm::point_location::PointLocation;
use crate::algorithm::ray_crossing::arc_contains_point;

/// Computes the topological relationship ([`Location`]) of a single point relative to a
/// [`Geometry`], obeying the OGC SFS Mod-2 Boundary Determination rule for multi-element
/// geometries (`geos::algorithm::PointLocator`).
///
/// Notes:
/// - Unlike GEOS C++, this Rust implementation holds no mutable traversal state and is
///   fully reentrant and thread-safe (`Send + Sync`).
/// - `LinearRing` objects are 1-dimensional curves and do not enclose an area (points
///   strictly inside a `LinearRing` are in its [`Location::Exterior`]).
#[derive(Debug, Clone, Copy, Default)]
pub struct PointLocator;

impl PointLocator {
    /// Creates a new `PointLocator`.
    #[inline]
    pub const fn new() -> Self {
        Self
    }

    /// Computes the [`Location`] of point `p` relative to `geom`.
    #[inline]
    pub fn locate(&self, p: &impl Coord, geom: &Geometry) -> Location {
        self.locate_ref(p, geom.as_ref())
    }

    /// Computes the [`Location`] of point `p` relative to a borrowed [`GeometryRef`].
    pub fn locate_ref(&self, p: &impl Coord, geom: GeometryRef<'_>) -> Location {
        if geom.is_empty() {
            return Location::Exterior;
        }

        match geom {
            GeometryRef::LineString(ls) => Self::locate_line_string(p, ls),
            GeometryRef::Polygon(poly) => Self::locate_surface(p, SurfaceRef::Polygon(poly)),
            GeometryRef::CurvePolygon(cp) => Self::locate_surface(p, SurfaceRef::CurvePolygon(cp)),
            _ => {
                let mut state = LocateState {
                    is_in: false,
                    num_boundaries: 0,
                };
                Self::compute_location(p, geom, &mut state);
                if BoundaryNodeRule::Mod2.is_in_boundary(state.num_boundaries) {
                    return Location::Boundary;
                }
                if state.num_boundaries > 0 || state.is_in {
                    return Location::Interior;
                }
                Location::Exterior
            }
        }
    }

    /// Convenience method testing whether point `p` intersects `geom`
    /// (`locate(p, geom) != Location::Exterior`).
    #[inline]
    pub fn intersects(&self, p: &impl Coord, geom: &Geometry) -> bool {
        self.locate(p, geom) != Location::Exterior
    }

    /// Convenience method testing whether point `p` intersects `geom`.
    #[inline]
    pub fn intersects_ref(&self, p: &impl Coord, geom: GeometryRef<'_>) -> bool {
        self.locate_ref(p, geom) != Location::Exterior
    }

    /// Locates point `p` relative to a [`SurfaceRef`] (`Polygon` or `CurvePolygon`).
    pub fn locate_surface(p: &impl Coord, poly: SurfaceRef<'_>) -> Location {
        if poly.is_empty() {
            return Location::Exterior;
        }

        let shell = poly.exterior_ring();
        let shell_loc = Self::locate_in_polygon_ring(p, shell);
        if shell_loc == Location::Exterior {
            return Location::Exterior;
        }
        if shell_loc == Location::Boundary {
            return Location::Boundary;
        }

        // Now test if the point lies in or on any interior ring (hole)
        for i in 0..poly.num_interior_rings() {
            if let Some(hole) = poly.interior_ring_n(i) {
                let hole_loc = Self::locate_in_polygon_ring(p, hole);
                if hole_loc == Location::Interior {
                    return Location::Exterior;
                }
                if hole_loc == Location::Boundary {
                    return Location::Boundary;
                }
            }
        }

        Location::Interior
    }

    // ------------------------------------------------------------------------
    // Internal per-type locators
    // ------------------------------------------------------------------------

    fn compute_location(p: &impl Coord, geom: GeometryRef<'_>, state: &mut LocateState) {
        if geom.is_empty() {
            return;
        }

        match geom {
            GeometryRef::Point(pt) => state.update(Self::locate_point(p, pt)),
            GeometryRef::LineString(ls) => state.update(Self::locate_line_string(p, ls)),
            GeometryRef::LinearRing(lr) => {
                state.update(Self::locate_line_string(p, lr.as_line_string()));
            }
            GeometryRef::CircularString(cs) => state.update(Self::locate_circular_string(p, cs)),
            GeometryRef::CompoundCurve(cc) => state.update(Self::locate_compound_curve(p, cc)),
            GeometryRef::Polygon(po) => {
                state.update(Self::locate_surface(p, SurfaceRef::Polygon(po)));
            }
            GeometryRef::CurvePolygon(cp) => {
                state.update(Self::locate_surface(p, SurfaceRef::CurvePolygon(cp)));
            }
            GeometryRef::MultiPoint(mp) => {
                for pt in mp.geometries() {
                    if !pt.is_empty() {
                        state.update(Self::locate_point(p, pt));
                    }
                }
            }
            GeometryRef::MultiLineString(mls) => {
                for ls in mls.geometries() {
                    if !ls.is_empty() {
                        state.update(Self::locate_line_string(p, ls));
                    }
                }
            }
            GeometryRef::MultiPolygon(mpo) => {
                for po in mpo.geometries() {
                    if !po.is_empty() {
                        state.update(Self::locate_surface(p, SurfaceRef::Polygon(po)));
                    }
                }
            }
            GeometryRef::MultiCurve(mc) => {
                for curve in mc.geometries() {
                    Self::compute_location(p, curve.as_ref().as_geometry_ref(), state);
                }
            }
            GeometryRef::MultiSurface(ms) => {
                for surface in ms.geometries() {
                    if !surface.is_empty() {
                        state.update(Self::locate_surface(p, surface.as_ref()));
                    }
                }
            }
            GeometryRef::GeometryCollection(col) => {
                for sub in col.geometries() {
                    Self::compute_location(p, sub.as_ref(), state);
                }
            }
        }
    }

    #[inline]
    fn locate_point(p: &impl Coord, pt: &Point) -> Location {
        if let Some(pt_coord) = pt.coordinate() {
            if pt_coord.equals_2d(p) {
                return Location::Interior;
            }
        }
        Location::Exterior
    }

    fn locate_line_string(p: &impl Coord, l: &LineString) -> Location {
        if !l.envelope_internal().intersects_coord(p) {
            return Location::Exterior;
        }

        let seq = l.coordinates_ro();
        if !l.is_closed() && !seq.is_empty() {
            let first = seq.get_xy(0);
            let last = seq.get_xy(seq.len() - 1);
            if p.equals_2d(&first) || p.equals_2d(&last) {
                return Location::Boundary;
            }
        }
        if PointLocation::is_on_line(p, seq) {
            return Location::Interior;
        }
        Location::Exterior
    }

    fn locate_circular_string(p: &impl Coord, cs: &CircularString) -> Location {
        if !cs.envelope_internal().intersects_coord(p) {
            return Location::Exterior;
        }

        if !cs.is_closed() {
            if let Some(front) = cs.start_coordinate() {
                if p.equals_2d(&front) {
                    return Location::Boundary;
                }
            }
            if let Some(back) = cs.end_coordinate() {
                if p.equals_2d(&back) {
                    return Location::Boundary;
                }
            }
        }

        for arc in cs.arcs() {
            if arc_contains_point(arc, p) {
                return Location::Interior;
            }
        }

        Location::Exterior
    }

    fn locate_compound_curve(p: &impl Coord, cc: &CompoundCurve) -> Location {
        if !cc.envelope_internal().intersects_coord(p) {
            return Location::Exterior;
        }

        if !cc.is_closed() {
            if let Some(front) = cc.start_coordinate() {
                if p.equals_2d(&front) {
                    return Location::Boundary;
                }
            }
            if let Some(back) = cc.end_coordinate() {
                if p.equals_2d(&back) {
                    return Location::Boundary;
                }
            }
        }

        for i in 0..cc.num_curves() {
            if let Some(curve) = cc.curve_n(i) {
                match curve {
                    SimpleCurveRef::CircularString(cs) => {
                        for arc in cs.arcs() {
                            if arc_contains_point(arc, p) {
                                return Location::Interior;
                            }
                        }
                    }
                    SimpleCurveRef::LineString(ls) => {
                        if PointLocation::is_on_line(p, ls.coordinates_ro()) {
                            return Location::Interior;
                        }
                    }
                    SimpleCurveRef::LinearRing(lr) => {
                        if PointLocation::is_on_line(p, lr.coordinates_ro()) {
                            return Location::Interior;
                        }
                    }
                }
            }
        }

        Location::Exterior
    }

    #[inline]
    fn locate_in_polygon_ring(p: &impl Coord, ring: CurveRef<'_>) -> Location {
        if !ring.envelope_internal().intersects_coord(p) {
            return Location::Exterior;
        }
        PointLocation::locate_in_ring_curve(p, ring)
    }
}

struct LocateState {
    is_in: bool,
    num_boundaries: i32,
}

impl LocateState {
    #[inline]
    fn update(&mut self, loc: Location) {
        match loc {
            Location::Interior => self.is_in = true,
            Location::Boundary => self.num_boundaries += 1,
            Location::Exterior | Location::None => {}
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::{Curve, CurveBuilder, GeometryFactory, Surface};

    #[test]
    fn locate_points_lines_rings_and_mod2_boundary_rule() {
        let gf = GeometryFactory::new();
        let pl = PointLocator::new();

        // Point
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        assert_eq!(
            pl.locate(&CoordinateXY::new(1.0, 2.0), &pt),
            Location::Interior
        );
        assert_eq!(
            pl.locate(&CoordinateXY::new(1.0, 3.0), &pt),
            Location::Exterior
        );

        // Open LineString
        let ls1 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap();
        let ls1_geom: Geometry = ls1.clone().into();
        assert_eq!(
            pl.locate(&CoordinateXY::new(0.0, 0.0), &ls1_geom),
            Location::Boundary
        );
        assert_eq!(
            pl.locate(&CoordinateXY::new(10.0, 0.0), &ls1_geom),
            Location::Boundary
        );
        assert_eq!(
            pl.locate(&CoordinateXY::new(5.0, 0.0), &ls1_geom),
            Location::Interior
        );
        assert_eq!(
            pl.locate(&CoordinateXY::new(5.0, 1.0), &ls1_geom),
            Location::Exterior
        );

        // MultiLineString Mod-2 rule: 2 endpoints meeting at (10, 0) become Interior;
        // 3 endpoints meeting at (10, 0) become Boundary.
        let ls2 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(20.0, 0.0),
            ]))
            .unwrap();
        let mls2: Geometry = gf
            .create_multi_line_string(vec![ls1.clone(), ls2.clone()])
            .into();
        assert_eq!(
            pl.locate(&CoordinateXY::new(10.0, 0.0), &mls2),
            Location::Interior
        );
        assert_eq!(
            pl.locate(&CoordinateXY::new(0.0, 0.0), &mls2),
            Location::Boundary
        );

        let ls3 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
            ]))
            .unwrap();
        let mls3: Geometry = gf.create_multi_line_string(vec![ls1, ls2, ls3]).into();
        assert_eq!(
            pl.locate(&CoordinateXY::new(10.0, 0.0), &mls3),
            Location::Boundary
        );

        // LinearRing does not enclose area: interior of ring is Exterior
        let ring: Geometry = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(4.0, 0.0),
                CoordinateXY::new(4.0, 4.0),
                CoordinateXY::new(0.0, 4.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert_eq!(
            pl.locate(&CoordinateXY::new(2.0, 2.0), &ring),
            Location::Exterior
        );
        assert_eq!(
            pl.locate(&CoordinateXY::new(0.0, 0.0), &ring),
            Location::Interior
        );
        assert_eq!(
            pl.locate(&CoordinateXY::new(2.0, 0.0), &ring),
            Location::Interior
        );
    }

    #[test]
    fn locate_polygon_with_hole_and_curved_geometries() {
        let gf = GeometryFactory::new();
        let pl = PointLocator::new();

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
                CoordinateXY::new(3.0, 3.0),
                CoordinateXY::new(7.0, 3.0),
                CoordinateXY::new(7.0, 7.0),
                CoordinateXY::new(3.0, 7.0),
                CoordinateXY::new(3.0, 3.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();

        assert_eq!(
            pl.locate(&CoordinateXY::new(1.0, 1.0), &poly),
            Location::Interior
        );
        assert_eq!(
            pl.locate(&CoordinateXY::new(5.0, 5.0), &poly),
            Location::Exterior
        );
        assert_eq!(
            pl.locate(&CoordinateXY::new(3.0, 5.0), &poly),
            Location::Boundary
        );
        assert_eq!(
            pl.locate(&CoordinateXY::new(0.0, 5.0), &poly),
            Location::Boundary
        );
        assert_eq!(
            pl.locate(&CoordinateXY::new(11.0, 5.0), &poly),
            Location::Exterior
        );

        // Open CircularString
        let cs = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(0.0, 1.0),
                CoordinateXY::new(-1.0, 0.0),
            ]))
            .unwrap();
        let cs_geom: Geometry = cs.clone().into();
        assert_eq!(
            pl.locate(&CoordinateXY::new(1.0, 0.0), &cs_geom),
            Location::Boundary
        );
        assert_eq!(
            pl.locate(&CoordinateXY::new(0.0, 1.0), &cs_geom),
            Location::Interior
        );
        assert_eq!(
            pl.locate(&CoordinateXY::new(0.0, 0.0), &cs_geom),
            Location::Exterior
        );

        // CurvePolygon (D-shape) wrapped in MultiSurface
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
        let cp = gf.create_curve_polygon_shell(d_curve.clone()).unwrap();
        let ms: Geometry = gf
            .create_multi_surface(vec![Surface::CurvePolygon(cp)])
            .into();
        assert_eq!(
            pl.locate(&CoordinateXY::new(0.5, 1.0), &ms),
            Location::Interior
        );
        assert_eq!(
            pl.locate(&CoordinateXY::new(1.0, 1.0), &ms),
            Location::Boundary
        );
        assert_eq!(
            pl.locate(&CoordinateXY::new(-0.5, 1.0), &ms),
            Location::Exterior
        );

        // Closed full-circle CircularString: no boundary, center is Exterior, circle pts are Interior
        let full_circle: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert_eq!(
            pl.locate(&CoordinateXY::new(0.0, 0.0), &full_circle),
            Location::Interior
        );
        assert_eq!(
            pl.locate(&CoordinateXY::new(1.0, 1.0), &full_circle),
            Location::Interior
        );
        assert_eq!(
            pl.locate(&CoordinateXY::new(1.0, 0.0), &full_circle),
            Location::Exterior
        );

        // MultiCurve
        let mc: Geometry = gf
            .create_multi_curve(vec![Curve::CircularString(cs), d_curve])
            .into();
        assert!(pl.intersects(&CoordinateXY::new(0.0, 1.0), &mc));
        assert!(!pl.intersects(&CoordinateXY::new(5.0, 5.0), &mc));
    }
}
