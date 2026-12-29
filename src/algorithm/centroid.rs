//! Centroid computation for geometries of any dimension (`geos::algorithm::Centroid`)
//! matching GEOS 3.15.1 (`include/geos/algorithm/Centroid.h` and `src/algorithm/Centroid.cpp`).

use crate::core::{CoordinateSequence, CoordinateXY, GeosError, GeosResult, Orientation};
use crate::geom::{Geometry, GeometryRef, Point, Polygon};

/// Computes the centroid of a [`Geometry`] of any dimension (`geos::algorithm::Centroid`).
///
/// If a geometry is nominally of higher dimension, but contains only components having a lower
/// effective dimension (i.e., zero area or zero length), the centroid falls back to the
/// lower-dimensional accumulator matching GEOS 3.15.1 / JTS semantics:
/// - **Dimension 2**: area-weighted sum of triangle centroids (handling shells, holes, and multipolygons).
/// - **Dimension 1**: length-weighted average of segment midpoints.
/// - **Dimension 0**: arithmetic mean of all point coordinates.
#[derive(Debug, Clone)]
pub struct Centroid {
    area_base_pt: Option<CoordinateXY>,
    cg3: CoordinateXY,
    line_cent_sum: CoordinateXY,
    pt_cent_sum: CoordinateXY,
    areasum2: f64,
    total_length: f64,
    pt_count: usize,
}

impl Centroid {
    /// Creates a new `Centroid` accumulator populated with `geom`.
    ///
    /// Returns [`GeosError::UnsupportedOperation`] if `geom` contains curved geometry types,
    /// matching GEOS `util::ensureNoCurvedTypes(geom)`.
    pub fn new(geom: &Geometry) -> GeosResult<Self> {
        Self::from_ref(geom.as_ref())
    }

    /// Creates a new `Centroid` accumulator populated with a borrowed [`GeometryRef`].
    pub fn from_ref(geom: GeometryRef<'_>) -> GeosResult<Self> {
        let mut cent = Self {
            area_base_pt: None,
            cg3: CoordinateXY::new(0.0, 0.0),
            line_cent_sum: CoordinateXY::new(0.0, 0.0),
            pt_cent_sum: CoordinateXY::new(0.0, 0.0),
            areasum2: 0.0,
            total_length: 0.0,
            pt_count: 0,
        };
        cent.add(geom)?;
        Ok(cent)
    }

    /// Computes the unrounded centroid coordinate of `geom`, returning `Ok(None)` if empty
    /// (`Centroid::getCentroid(const Geometry&, CoordinateXY&)`).
    pub fn centroid_of(geom: &Geometry) -> GeosResult<Option<CoordinateXY>> {
        let cent = Self::new(geom)?;
        Ok(cent.get_centroid())
    }

    /// Computes the unrounded centroid coordinate of a borrowed [`GeometryRef`].
    pub fn centroid_of_ref(geom: GeometryRef<'_>) -> GeosResult<Option<CoordinateXY>> {
        let cent = Self::from_ref(geom)?;
        Ok(cent.get_centroid())
    }

    /// Computes the centroid coordinate of `geom` rounded to `geom`'s precision model,
    /// matching `Geometry::getCentroid(CoordinateXY&)`.
    pub fn geometry_centroid_coord(geom: &Geometry) -> GeosResult<Option<CoordinateXY>> {
        if geom.is_empty() {
            return Ok(None);
        }
        let Some(mut pt) = Self::centroid_of(geom)? else {
            return Ok(None);
        };
        geom.precision_model().make_precise_coord(&mut pt);
        Ok(Some(pt))
    }

    /// Computes the centroid [`Point`] of `geom`, returning an empty `Point` when `geom` is empty
    /// and rounding non-empty results with `geom`'s precision model, matching `Geometry::getCentroid()`.
    pub fn geometry_centroid_point(geom: &Geometry) -> GeosResult<Point> {
        match Self::geometry_centroid_coord(geom)? {
            Some(pt) => Ok(geom.factory().create_point_xy(pt)),
            None => Ok(geom
                .factory()
                .create_empty_point(geom.has_z(), geom.has_m())),
        }
    }

    /// Returns the computed centroid coordinate, or `None` if no non-empty geometry was added.
    pub fn get_centroid(&self) -> Option<CoordinateXY> {
        if self.areasum2.abs() > 0.0 {
            Some(CoordinateXY::new(
                self.cg3.x / 3.0 / self.areasum2,
                self.cg3.y / 3.0 / self.areasum2,
            ))
        } else if self.total_length > 0.0 {
            // If polygon was degenerate, compute linear centroid instead
            Some(CoordinateXY::new(
                self.line_cent_sum.x / self.total_length,
                self.line_cent_sum.y / self.total_length,
            ))
        } else if self.pt_count > 0 {
            Some(CoordinateXY::new(
                self.pt_cent_sum.x / (self.pt_count as f64),
                self.pt_cent_sum.y / (self.pt_count as f64),
            ))
        } else {
            None
        }
    }

    // ------------------------------------------------------------------------
    // Internal accumulation helpers
    // ------------------------------------------------------------------------

    fn add(&mut self, geom: GeometryRef<'_>) -> GeosResult<()> {
        if geom.has_curved_types() {
            return Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            ));
        }

        if geom.is_empty() {
            return Ok(());
        }

        match geom {
            GeometryRef::Point(pt) => {
                if let Some(c) = pt.coordinate() {
                    self.add_point(c);
                }
            }
            GeometryRef::LineString(ls) => {
                self.add_line_segments(ls.coordinates_ro());
            }
            GeometryRef::LinearRing(lr) => {
                self.add_line_segments(lr.coordinates_ro());
            }
            GeometryRef::Polygon(p) => {
                self.add_polygon(p);
            }
            GeometryRef::MultiPoint(mp) => {
                for pt in mp.geometries() {
                    self.add(GeometryRef::Point(pt))?;
                }
            }
            GeometryRef::MultiLineString(mls) => {
                for ls in mls.geometries() {
                    self.add(GeometryRef::LineString(ls))?;
                }
            }
            GeometryRef::MultiPolygon(mp) => {
                for p in mp.geometries() {
                    self.add(GeometryRef::Polygon(p))?;
                }
            }
            GeometryRef::GeometryCollection(gc) => {
                for sub in gc.geometries() {
                    self.add(sub.as_ref())?;
                }
            }
            GeometryRef::CircularString(_)
            | GeometryRef::CompoundCurve(_)
            | GeometryRef::CurvePolygon(_)
            | GeometryRef::MultiCurve(_)
            | GeometryRef::MultiSurface(_) => {
                return Err(GeosError::unsupported_operation(
                    "Curved geometry types are not supported.",
                ));
            }
        }
        Ok(())
    }

    fn set_area_base_point(&mut self, base_pt: CoordinateXY) {
        self.area_base_pt = Some(base_pt);
    }

    fn add_polygon(&mut self, poly: &Polygon) {
        self.add_shell(poly.exterior_ring().coordinates_ro());
        for hole in poly.interior_rings() {
            self.add_hole(hole.coordinates_ro());
        }
    }

    fn add_shell(&mut self, pts: &CoordinateSequence) {
        let len = pts.len();
        if len > 0 {
            self.set_area_base_point(pts.get_xy(0));
        }
        let is_positive_area = !Orientation::is_ccw(pts);
        if let Some(base) = self.area_base_pt {
            for i in 0..len.saturating_sub(1) {
                self.add_triangle(base, pts.get_xy(i), pts.get_xy(i + 1), is_positive_area);
            }
        }
        self.add_line_segments(pts);
    }

    fn add_hole(&mut self, pts: &CoordinateSequence) {
        if pts.is_empty() {
            return;
        }

        let is_positive_area = Orientation::is_ccw(pts);
        let base = self.area_base_pt.unwrap_or_else(|| pts.get_xy(0));
        for i in 0..pts.len().saturating_sub(1) {
            self.add_triangle(base, pts.get_xy(i), pts.get_xy(i + 1), is_positive_area);
        }
        self.add_line_segments(pts);
    }

    fn add_triangle(
        &mut self,
        p0: CoordinateXY,
        p1: CoordinateXY,
        p2: CoordinateXY,
        is_positive_area: bool,
    ) {
        let sign = if is_positive_area { 1.0 } else { -1.0 };
        let triangle_cent3 = Self::centroid3(p0, p1, p2);
        let a2 = Self::area2(p0, p1, p2);
        self.cg3.x += sign * a2 * triangle_cent3.x;
        self.cg3.y += sign * a2 * triangle_cent3.y;
        self.areasum2 += sign * a2;
    }

    #[inline]
    fn centroid3(p1: CoordinateXY, p2: CoordinateXY, p3: CoordinateXY) -> CoordinateXY {
        CoordinateXY::new(p1.x + p2.x + p3.x, p1.y + p2.y + p3.y)
    }

    #[inline]
    fn area2(p1: CoordinateXY, p2: CoordinateXY, p3: CoordinateXY) -> f64 {
        (p2.x - p1.x) * (p3.y - p1.y) - (p3.x - p1.x) * (p2.y - p1.y)
    }

    fn add_line_segments(&mut self, pts: &CoordinateSequence) {
        let npts = pts.len();
        let mut line_len = 0.0;
        for i in 0..npts.saturating_sub(1) {
            let p0 = pts.get_xy(i);
            let p1 = pts.get_xy(i + 1);
            let segment_len = p0.distance(&p1);
            if segment_len == 0.0 {
                continue;
            }

            line_len += segment_len;

            let midx = (p0.x + p1.x) / 2.0;
            self.line_cent_sum.x += segment_len * midx;
            let midy = (p0.y + p1.y) / 2.0;
            self.line_cent_sum.y += segment_len * midy;
        }
        self.total_length += line_len;
        if line_len == 0.0 && npts > 0 {
            self.add_point(pts.get_xy(0));
        }
    }

    #[inline]
    fn add_point(&mut self, pt: CoordinateXY) {
        self.pt_count += 1;
        self.pt_cent_sum.x += pt.x;
        self.pt_cent_sum.y += pt.y;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::PrecisionModel;
    use crate::geom::GeometryFactory;

    #[test]
    fn centroid_of_points_lines_polygons_with_holes_and_degenerates() {
        let gf = GeometryFactory::new();

        // Empty geometry -> None / empty Point
        let empty: Geometry = gf.create_empty_polygon(false, false).into();
        assert_eq!(Centroid::centroid_of(&empty).unwrap(), None);
        assert!(Centroid::geometry_centroid_point(&empty)
            .unwrap()
            .is_empty());

        // MultiPoint average
        let mp: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(0.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(4.0, 6.0)),
            ])
            .into();
        assert_eq!(
            Centroid::centroid_of(&mp).unwrap(),
            Some(CoordinateXY::new(2.0, 3.0))
        );

        // Weighted L-shaped LineString: (0,0)-(4,0) len 4 mid (2,0); (4,0)-(4,2) len 2 mid (4,1)
        // x = (4*2 + 2*4)/6 = 16/6, y = (4*0 + 2*1)/6 = 2/6
        let ls: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(4.0, 0.0),
                CoordinateXY::new(4.0, 2.0),
            ]))
            .unwrap()
            .into();
        let c_ls = Centroid::centroid_of(&ls).unwrap().unwrap();
        assert!((c_ls.x - 16.0 / 6.0).abs() < 1e-12);
        assert!((c_ls.y - 2.0 / 6.0).abs() < 1e-12);

        // Polygon [0,10]x[0,10] (area 100, cent (5,5)) minus hole [0,2]x[0,2] (area 4, cent (1,1))
        // x = (100*5 - 4*1)/96 = 496/96 = 31/6, y = 31/6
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
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(0.0, 2.0),
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();
        let c_poly = Centroid::centroid_of(&poly).unwrap().unwrap();
        assert!((c_poly.x - 496.0 / 96.0).abs() < 1e-12);
        assert!((c_poly.y - 496.0 / 96.0).abs() < 1e-12);

        // Zero-area degenerate polygon falls back to linear centroid
        let degen_shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(6.0, 0.0),
                CoordinateXY::new(3.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let degen_poly: Geometry = gf.create_polygon_shell(degen_shell).unwrap().into();
        let c_degen = Centroid::centroid_of(&degen_poly).unwrap().unwrap();
        assert!((c_degen.x - 3.0).abs() < 1e-12);
        assert!(c_degen.y.abs() < 1e-12);

        // Zero-length degenerate LineString falls back to point centroid
        let zero_ls: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(7.0, 9.0),
                CoordinateXY::new(7.0, 9.0),
            ]))
            .unwrap()
            .into();
        assert_eq!(
            Centroid::centroid_of(&zero_ls).unwrap(),
            Some(CoordinateXY::new(7.0, 9.0))
        );

        // Fixed precision rounding in geometry_centroid_point
        let gf_fixed = GeometryFactory::with_precision_model(PrecisionModel::fixed(10.0));
        let mp_fixed: Geometry = gf_fixed
            .create_multi_point(vec![
                gf_fixed.create_point_xy(CoordinateXY::new(0.0, 0.0)),
                gf_fixed.create_point_xy(CoordinateXY::new(1.0, 0.0)),
                gf_fixed.create_point_xy(CoordinateXY::new(0.0, 1.0)),
            ])
            .into();
        let pt_fixed = Centroid::geometry_centroid_point(&mp_fixed).unwrap();
        assert_eq!(pt_fixed.coordinate(), Some(CoordinateXY::new(0.3, 0.3)));

        // Rejects curved geometry
        let cs: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert!(Centroid::centroid_of(&cs).is_err());
    }
}
