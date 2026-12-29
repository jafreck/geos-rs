//! Buffer raw offset curve set builder (`geos::operation::buffer::BufferCurveSetBuilder`)
//! matching GEOS 3.15.1 (`include/geos/operation/buffer/BufferCurveSetBuilder.h`,
//! `src/operation/buffer/BufferCurveSetBuilder.cpp`).

use crate::core::{
    CoordinateSequence, Distance, Envelope, GeosError, GeosResult, LineSegment, Location,
    Orientation, Position, PrecisionModel, Triangle,
};
use crate::geom::{
    Geometry, GeometryRef, LineString, LinearRing, Point, Polygon, RepeatedPointRemover,
};
use crate::noding::geomgraph::Label;
use crate::noding::{ContextData, NodedSegmentString};

use crate::buffer::offset_curve_builder::OffsetCurveBuilder;
use crate::buffer::parameters::BufferParameters;

/// Creates all the raw offset curves for a buffer of a [`Geometry`].
///
/// Each raw curve is returned as a [`NodedSegmentString`] carrying a [`Label`] inside its
/// [`ContextData`] (`ContextData::downcast_ref::<Label>()`) giving its left and right
/// topological locations. Raw curves need to be noded together and polygonized to form
/// the final buffer area.
pub struct BufferCurveSetBuilder<'a> {
    input_geom: GeometryRef<'a>,
    distance: f64,
    curve_builder: OffsetCurveBuilder,
    curve_list: Vec<NodedSegmentString>,
    is_invert_orientation: bool,
}

impl<'a> BufferCurveSetBuilder<'a> {
    const MAX_INVERTED_RING_SIZE: usize = 9;
    const INVERTED_CURVE_VERTEX_FACTOR: usize = 4;
    const NEARNESS_FACTOR: f64 = 0.99;

    /// Creates a new `BufferCurveSetBuilder` for a borrowed [`GeometryRef`].
    #[inline]
    pub fn new(
        input_geom: GeometryRef<'a>,
        distance: f64,
        precision_model: PrecisionModel,
        buf_params: BufferParameters,
    ) -> Self {
        Self {
            input_geom,
            distance,
            curve_builder: OffsetCurveBuilder::new(precision_model, buf_params),
            curve_list: Vec::new(),
            is_invert_orientation: false,
        }
    }

    /// Creates a new `BufferCurveSetBuilder` for an owned [`Geometry`] reference.
    #[inline]
    pub fn from_geometry(
        input_geom: &'a Geometry,
        distance: f64,
        precision_model: PrecisionModel,
        buf_params: BufferParameters,
    ) -> Self {
        Self::new(input_geom.as_ref(), distance, precision_model, buf_params)
    }

    /// Sets whether the offset curve is generated using the inverted orientation of input rings.
    ///
    /// This allows generating a `buffer(0)` polygon from the smaller lobes of self-crossing rings.
    #[inline]
    pub fn set_invert_orientation(&mut self, is_invert_orientation: bool) {
        self.is_invert_orientation = is_invert_orientation;
    }

    /// Returns whether ring orientation is inverted.
    #[inline]
    pub const fn is_invert_orientation(&self) -> bool {
        self.is_invert_orientation
    }

    /// Computes the set of raw offset curves for the buffer and returns a slice of them.
    pub fn get_curves(&mut self) -> GeosResult<&[NodedSegmentString]> {
        self.add(self.input_geom)?;
        Ok(&self.curve_list)
    }

    /// Computes and returns ownership of the raw offset curves.
    pub fn into_curves(mut self) -> GeosResult<Vec<NodedSegmentString>> {
        self.add(self.input_geom)?;
        Ok(self.curve_list)
    }

    /// Adds raw curves for a set of [`CoordinateSequence`]s with the given topological
    /// left and right locations.
    pub fn add_curves(
        &mut self,
        line_list: Vec<CoordinateSequence>,
        left_loc: Location,
        right_loc: Location,
    ) {
        for coord in line_list {
            self.add_curve(coord, left_loc, right_loc);
        }
    }

    fn add_curve(&mut self, coord: CoordinateSequence, left_loc: Location, right_loc: Location) {
        // Don't add null or single-vertex curves
        if coord.len() < 2 {
            return;
        }

        let new_label = Label::with_geom_area(0, Location::Boundary, left_loc, right_loc);
        let has_z = coord.has_z();
        let has_m = coord.has_m();
        let seg_str =
            NodedSegmentString::from_sequence(coord, has_z, has_m, ContextData::new(new_label));
        self.curve_list.push(seg_str);
    }

    fn add(&mut self, g: GeometryRef<'_>) -> GeosResult<()> {
        if g.is_empty() {
            return Ok(());
        }

        match g {
            GeometryRef::Polygon(poly) => {
                self.add_polygon(poly);
                Ok(())
            }
            GeometryRef::LineString(line) => {
                self.add_line_string(line);
                Ok(())
            }
            GeometryRef::LinearRing(ring) => {
                self.add_line_string(ring.as_line_string());
                Ok(())
            }
            GeometryRef::Point(pt) => {
                self.add_point(pt);
                Ok(())
            }
            GeometryRef::MultiPoint(_)
            | GeometryRef::MultiLineString(_)
            | GeometryRef::MultiPolygon(_)
            | GeometryRef::GeometryCollection(_)
            | GeometryRef::MultiCurve(_)
            | GeometryRef::MultiSurface(_) => self.add_collection(g),
            GeometryRef::CircularString(_)
            | GeometryRef::CompoundCurve(_)
            | GeometryRef::CurvePolygon(_) => Err(GeosError::unsupported_operation(format!(
                "GeometryGraph::add(Geometry &): unknown geometry type: {}",
                g.geometry_type_id()
            ))),
        }
    }

    fn add_collection(&mut self, gc: GeometryRef<'_>) -> GeosResult<()> {
        for i in 0..gc.num_geometries() {
            if let Some(child) = gc.geometry_n(i) {
                self.add(child)?;
            }
        }
        Ok(())
    }

    fn add_point(&mut self, p: &Point) {
        // A zero or negative width buffer of a point is empty
        if self.distance <= 0.0 {
            return;
        }
        let coord = p.coordinates_ro();
        if !coord.is_empty() && !coord.get_xy(0).is_valid() {
            return;
        }
        let mut line_list = Vec::new();
        self.curve_builder
            .get_line_curve_into(coord, self.distance, &mut line_list);
        self.add_curves(line_list, Location::Exterior, Location::Interior);
    }

    fn add_line_string(&mut self, line: &LineString) {
        if self.curve_builder.is_line_offset_empty(self.distance) {
            return;
        }

        let coord = RepeatedPointRemover::remove_repeated_and_invalid_points_seq(
            line.coordinates_ro(),
            0.0,
        );
        if coord.is_empty() {
            return;
        }

        // Rings (closed lines) are generated with a continuous curve, with no end arcs.
        // Single-sided buffers treat rings as if they are lines.
        if coord.is_ring() && !self.curve_builder.buffer_parameters().is_single_sided() {
            self.add_linear_ring_sides(&coord, self.distance);
        } else {
            let mut line_list = Vec::new();
            self.curve_builder
                .get_line_curve_into(&coord, self.distance, &mut line_list);
            self.add_curves(line_list, Location::Exterior, Location::Interior);
        }
    }

    fn add_linear_ring_sides(&mut self, coord: &CoordinateSequence, distance: f64) {
        // If "hole" side will be eroded completely, avoid generating it to prevent artifacts.
        let mut env = Envelope::new();
        for c in coord.iter_xy() {
            env.expand_to_include_coord(&c);
        }
        let is_hole_computed = !self.is_ring_fully_eroded_seq(coord, &env, true, self.distance);

        let is_ccw = self.is_ring_ccw(coord);

        let is_shell_left = !is_ccw;
        if is_shell_left || is_hole_computed {
            self.add_ring_side(
                coord,
                distance,
                Position::Left,
                Location::Exterior,
                Location::Interior,
            );
        }

        let is_shell_right = is_ccw;
        if is_shell_right || is_hole_computed {
            self.add_ring_side(
                coord,
                distance,
                Position::Right,
                Location::Interior,
                Location::Exterior,
            );
        }
    }

    fn add_polygon(&mut self, p: &Polygon) {
        let mut offset_distance = self.distance;
        let mut offset_side = Position::Left;
        if self.distance < 0.0 {
            offset_distance = -self.distance;
            offset_side = Position::Right;
        }

        let shell = p.exterior_ring();

        // Optimization: skip if the polygon would be completely eroded
        if self.distance < 0.0 && self.is_ring_fully_eroded(shell, false, self.distance) {
            return;
        }

        let shell_coords = RepeatedPointRemover::remove_repeated_and_invalid_points_seq(
            shell.coordinates_ro(),
            0.0,
        );
        if shell_coords.is_empty() {
            return;
        }

        // Don't attempt to buffer a polygon with too few distinct vertices
        if self.distance <= 0.0 && shell_coords.len() < 3 {
            return;
        }

        self.add_polygon_ring_side(
            &shell_coords,
            offset_distance,
            offset_side,
            Location::Exterior,
            Location::Interior,
        );

        for i in 0..p.num_interior_rings() {
            let hole = p.interior_ring_n(i).expect("interior ring index in bounds");

            // Optimization: skip hole if it would be completely covered
            if self.distance > 0.0 && self.is_ring_fully_eroded(hole, true, self.distance) {
                continue;
            }

            let hole_coords = RepeatedPointRemover::remove_repeated_and_invalid_points_seq(
                hole.coordinates_ro(),
                0.0,
            );
            if hole_coords.is_empty() {
                continue;
            }

            // Holes are topologically labelled opposite to the shell
            self.add_polygon_ring_side(
                &hole_coords,
                offset_distance,
                offset_side.opposite(),
                Location::Interior,
                Location::Exterior,
            );
        }
    }

    fn add_polygon_ring_side(
        &mut self,
        coord: &CoordinateSequence,
        offset_distance: f64,
        mut side: Position,
        cw_left_loc: Location,
        cw_right_loc: Location,
    ) {
        // Don't bother adding ring if it is flat and will disappear in the output
        if offset_distance == 0.0 && coord.len() < LinearRing::MINIMUM_VALID_SIZE {
            return;
        }

        let mut left_loc = cw_left_loc;
        let mut right_loc = cw_right_loc;

        let is_ccw = self.is_ring_ccw(coord);
        if coord.len() >= LinearRing::MINIMUM_VALID_SIZE && is_ccw {
            left_loc = cw_right_loc;
            right_loc = cw_left_loc;
            side = side.opposite();
        }
        self.add_ring_side(coord, offset_distance, side, left_loc, right_loc);
    }

    fn add_ring_side(
        &mut self,
        coord: &CoordinateSequence,
        offset_distance: f64,
        side: Position,
        left_loc: Location,
        right_loc: Location,
    ) {
        let mut line_list = Vec::new();
        self.curve_builder
            .get_ring_curve_into(coord, side, offset_distance, &mut line_list);

        if let Some(curve) = line_list.first() {
            // If the offset curve has inverted completely, discard it to avoid artifacts.
            if Self::is_ring_curve_inverted(coord, offset_distance, curve) {
                return;
            }
        }
        self.add_curves(line_list, left_loc, right_loc);
    }

    fn is_ring_curve_inverted(
        input_ring: &CoordinateSequence,
        dist: f64,
        curve_ring: &CoordinateSequence,
    ) -> bool {
        if dist == 0.0 {
            return false;
        }
        // Only proper rings can invert
        if input_ring.len() <= 3 {
            return false;
        }
        // Heuristic: low chance a ring with many vertices will invert
        if input_ring.len() >= Self::MAX_INVERTED_RING_SIZE {
            return false;
        }
        // An inverted curve has no more points than the input ring (up to factor)
        if curve_ring.len() > Self::INVERTED_CURVE_VERTEX_FACTOR * input_ring.len() {
            return false;
        }
        // If curve contains points on the buffer, it is not inverted
        if Self::has_point_on_buffer(input_ring, dist, curve_ring) {
            return false;
        }
        true
    }

    fn has_point_on_buffer(
        input_ring: &CoordinateSequence,
        dist: f64,
        curve_ring: &CoordinateSequence,
    ) -> bool {
        let dist_tol = Self::NEARNESS_FACTOR * dist.abs();
        let n = curve_ring.len();
        for i in 0..n {
            let v = curve_ring.get_xy(i);

            // Check curve vertices
            let dist_vertex = Distance::point_to_segment_string(&v, input_ring).unwrap_or(0.0);
            if dist_vertex > dist_tol {
                return true;
            }

            // Check curve segment midpoints
            let i_next = if i < n - 1 { i + 1 } else { 0 };
            let v_next = curve_ring.get_xy(i_next);
            let mid_pt = LineSegment::mid_point_of(&v, &v_next);

            let dist_mid = Distance::point_to_segment_string(&mid_pt, input_ring).unwrap_or(0.0);
            if dist_mid > dist_tol {
                return true;
            }
        }
        false
    }

    fn is_ring_fully_eroded(&self, ring: &LinearRing, is_hole: bool, buffer_distance: f64) -> bool {
        let ring_coord = ring.coordinates_ro();
        let env = ring.envelope_internal();
        self.is_ring_fully_eroded_seq(ring_coord, env, is_hole, buffer_distance)
    }

    fn is_ring_fully_eroded_seq(
        &self,
        ring_coord: &CoordinateSequence,
        env: &Envelope,
        is_hole: bool,
        buffer_distance: f64,
    ) -> bool {
        // Degenerate ring has no area
        if ring_coord.len() < 4 {
            return true;
        }

        // Exact erosion test for triangles (also eliminates inverted triangle artifacts)
        if ring_coord.len() == 4 {
            return Self::is_triangle_eroded_completely(ring_coord, buffer_distance);
        }

        let is_erodable = (is_hole && buffer_distance > 0.0) || (!is_hole && buffer_distance < 0.0);
        if is_erodable {
            let env_min_dimension = env.height().min(env.width());
            if 2.0 * buffer_distance.abs() > env_min_dimension {
                return true;
            }
        }
        false
    }

    fn is_triangle_eroded_completely(
        triangle_coord: &CoordinateSequence,
        buffer_distance: f64,
    ) -> bool {
        let tri = Triangle::new(
            triangle_coord.get_xy(0),
            triangle_coord.get_xy(1),
            triangle_coord.get_xy(2),
        );
        let in_centre = tri.in_centre();
        let dist_to_centre = Distance::point_to_segment(&in_centre, &tri.p0, &tri.p1);
        dist_to_centre < buffer_distance.abs()
    }

    #[inline]
    fn is_ring_ccw(&self, coords: &CoordinateSequence) -> bool {
        let is_ccw = Orientation::is_ccw_area(coords);
        if self.is_invert_orientation {
            !is_ccw
        } else {
            is_ccw
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;
    use crate::geom::GeometryFactory;
    use crate::noding::{PathString, SegmentString};

    fn square_ring(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> LinearRing {
        gf.create_linear_ring(CoordinateSequence::from_xy(&[
            CoordinateXY::new(x0, y0),
            CoordinateXY::new(x1, y0),
            CoordinateXY::new(x1, y1),
            CoordinateXY::new(x0, y1),
            CoordinateXY::new(x0, y0),
        ]))
        .unwrap()
    }

    #[test]
    fn point_linestring_and_closed_ring_curves() {
        let gf = GeometryFactory::new();

        // Point positive vs zero/negative distance
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        let curves_pos = BufferCurveSetBuilder::from_geometry(
            &pt,
            3.0,
            PrecisionModel::floating(),
            BufferParameters::new(),
        )
        .into_curves()
        .unwrap();
        assert_eq!(curves_pos.len(), 1);
        let lbl = curves_pos[0].data().downcast_ref::<Label>().unwrap();
        assert_eq!(lbl.get_location(0, Position::Left), Location::Exterior);
        assert_eq!(lbl.get_location(0, Position::Right), Location::Interior);

        let curves_zero = BufferCurveSetBuilder::from_geometry(
            &pt,
            0.0,
            PrecisionModel::floating(),
            BufferParameters::new(),
        )
        .into_curves()
        .unwrap();
        assert!(curves_zero.is_empty());

        // Open LineString
        let ls: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap()
            .into();
        let ls_curves = BufferCurveSetBuilder::from_geometry(
            &ls,
            1.0,
            PrecisionModel::floating(),
            BufferParameters::new(),
        )
        .into_curves()
        .unwrap();
        assert_eq!(ls_curves.len(), 1);
        assert!(ls_curves[0].is_closed());

        // Closed LinearRing with large interior => produces both outer and inner curves
        let lr: Geometry = square_ring(&gf, 0.0, 0.0, 20.0, 20.0).into();
        let lr_curves = BufferCurveSetBuilder::from_geometry(
            &lr,
            2.0,
            PrecisionModel::floating(),
            BufferParameters::new(),
        )
        .into_curves()
        .unwrap();
        assert_eq!(lr_curves.len(), 2);

        // Closed LinearRing with small interior => inner hole fully eroded, only outer curve emitted
        let small_lr: Geometry = square_ring(&gf, 0.0, 0.0, 4.0, 4.0).into();
        let small_curves = BufferCurveSetBuilder::from_geometry(
            &small_lr,
            3.0,
            PrecisionModel::floating(),
            BufferParameters::new(),
        )
        .into_curves()
        .unwrap();
        assert_eq!(small_curves.len(), 1);
    }

    #[test]
    fn polygon_erosion_triangle_and_holes() {
        let gf = GeometryFactory::new();

        // 10x10 square with 2x2 hole
        let shell = square_ring(&gf, 0.0, 0.0, 10.0, 10.0);
        let hole = square_ring(&gf, 4.0, 4.0, 6.0, 6.0);
        let poly: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();

        // Positive buffer of 0.5 keeps both shell and hole (2 curves)
        let c_small = BufferCurveSetBuilder::from_geometry(
            &poly,
            0.5,
            PrecisionModel::floating(),
            BufferParameters::new(),
        )
        .into_curves()
        .unwrap();
        assert_eq!(c_small.len(), 2);

        // Positive buffer of 1.5 completely covers the 2x2 hole (1 curve)
        let c_cover = BufferCurveSetBuilder::from_geometry(
            &poly,
            1.5,
            PrecisionModel::floating(),
            BufferParameters::new(),
        )
        .into_curves()
        .unwrap();
        assert_eq!(c_cover.len(), 1);

        // Negative buffer of -6 completely erodes the 10x10 shell (0 curves)
        let c_erode = BufferCurveSetBuilder::from_geometry(
            &poly,
            -6.0,
            PrecisionModel::floating(),
            BufferParameters::new(),
        )
        .into_curves()
        .unwrap();
        assert!(c_erode.is_empty());

        // 3-4-5 right triangle has inradius 1.0:
        // negative buffer -0.5 survives, negative buffer -1.1 is completely eroded
        let tri_ring = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(3.0, 0.0),
                CoordinateXY::new(0.0, 4.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let tri_poly: Geometry = gf.create_polygon_shell(tri_ring).unwrap().into();

        let tri_keep = BufferCurveSetBuilder::from_geometry(
            &tri_poly,
            -0.5,
            PrecisionModel::floating(),
            BufferParameters::new(),
        )
        .into_curves()
        .unwrap();
        assert_eq!(tri_keep.len(), 1);

        let tri_gone = BufferCurveSetBuilder::from_geometry(
            &tri_poly,
            -1.1,
            PrecisionModel::floating(),
            BufferParameters::new(),
        )
        .into_curves()
        .unwrap();
        assert!(tri_gone.is_empty());
    }

    #[test]
    fn invert_orientation_collections_and_curved_error() {
        let gf = GeometryFactory::new();

        // CCW square shell: normal labels flip (Left=Interior, Right=Exterior);
        // with invert_orientation = true, labels stay (Left=Exterior, Right=Interior)
        let poly: Geometry = gf
            .create_polygon_shell(square_ring(&gf, 0.0, 0.0, 10.0, 10.0))
            .unwrap()
            .into();

        let normal = BufferCurveSetBuilder::from_geometry(
            &poly,
            0.0,
            PrecisionModel::floating(),
            BufferParameters::new(),
        )
        .into_curves()
        .unwrap();
        let normal_lbl = normal[0].data().downcast_ref::<Label>().unwrap();
        assert_eq!(
            normal_lbl.get_location(0, Position::Left),
            Location::Interior
        );
        assert_eq!(
            normal_lbl.get_location(0, Position::Right),
            Location::Exterior
        );

        let mut inv_builder = BufferCurveSetBuilder::from_geometry(
            &poly,
            0.0,
            PrecisionModel::floating(),
            BufferParameters::new(),
        );
        inv_builder.set_invert_orientation(true);
        let inverted = inv_builder.into_curves().unwrap();
        let inv_lbl = inverted[0].data().downcast_ref::<Label>().unwrap();
        assert_eq!(inv_lbl.get_location(0, Position::Left), Location::Exterior);
        assert_eq!(inv_lbl.get_location(0, Position::Right), Location::Interior);

        // MultiPoint / GeometryCollection
        let mp: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(0.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(5.0, 5.0)),
            ])
            .into();
        let mp_curves = BufferCurveSetBuilder::from_geometry(
            &mp,
            1.0,
            PrecisionModel::floating(),
            BufferParameters::new(),
        )
        .into_curves()
        .unwrap();
        assert_eq!(mp_curves.len(), 2);

        // Non-empty curved geometry returns UnsupportedOperation error
        let cs: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        let res = BufferCurveSetBuilder::from_geometry(
            &cs,
            1.0,
            PrecisionModel::floating(),
            BufferParameters::new(),
        )
        .into_curves();
        assert!(res.is_err());

        // Empty geometry produces zero curves
        let empty_poly: Geometry = gf.create_empty_polygon(false, false).into();
        let empty_curves = BufferCurveSetBuilder::from_geometry(
            &empty_poly,
            1.0,
            PrecisionModel::floating(),
            BufferParameters::new(),
        )
        .into_curves()
        .unwrap();
        assert!(empty_curves.is_empty());

        // Inverted ring curve check: small narrow trapezoid eroded just past inradius
        // where envelope check (2*|d| <= min_dim) passes but offset curve inverts
        let trap_ring = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(5.5, 4.0),
                CoordinateXY::new(4.5, 4.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let trap_poly: Geometry = gf.create_polygon_shell(trap_ring).unwrap().into();
        // Envelope min dimension is 4.0, so 2*1.99 = 3.98 <= 4.0 passes envelope check,
        // while actual trapezoid inradius is < 1.99 so curve inverts and is discarded.
        let inv_discarded = BufferCurveSetBuilder::from_geometry(
            &trap_poly,
            -1.99,
            PrecisionModel::floating(),
            BufferParameters::new(),
        )
        .into_curves()
        .unwrap();
        assert!(inv_discarded.is_empty());
    }
}
