//! Polygon ear-clipping triangulation matching GEOS 3.15.1
//! (`include/geos/triangulate/polygon/PolygonEarClipper.h`,
//! `src/triangulate/polygon/PolygonEarClipper.cpp`).

use crate::core::constants::NO_COORD_INDEX;
use crate::core::{
    Angle, Coord, Coordinate, CoordinateSequence, Envelope, GeosError, GeosResult, Orientation,
    Triangle,
};
use crate::geom::{GeometryFactory, Polygon};
use crate::index::VertexSequencePackedRtree;

use crate::triangulate::tri::{TriLike, TriList};

/// Triangulates a single clockwise polygon boundary ring using ear-clipping
/// (`geos::triangulate::polygon::PolygonEarClipper`).
///
/// The input ring must be closed and oriented clockwise, and must not self-cross
/// (self-touching at vertices or along edges, such as rings produced by
/// [`crate::triangulate::polygon::PolygonHoleJoiner`], is supported).
///
/// By default, all input vertices (including collinear "flat" corners) are retained
/// in the output triangulation; call [`Self::set_skip_flat_corners`] with `true` to
/// omit collinear vertices. Repeated consecutive vertices are always skipped.
pub struct PolygonEarClipper<'a> {
    is_flat_corners_skipped: bool,
    vertex: &'a CoordinateSequence,
    vertex_next: Vec<usize>,
    vertex_size: usize,
    vertex_first: usize,
    corner_index: [usize; 3],
    vertex_coord_index: VertexSequencePackedRtree,
    query_buf: Vec<usize>,
}

impl<'a> PolygonEarClipper<'a> {
    /// Creates a new ear-clipper over the closed clockwise ring `poly_shell`.
    pub fn new(poly_shell: &'a CoordinateSequence) -> Self {
        let vertex_size = poly_shell.len().saturating_sub(1);
        let vertex_next = Self::create_next_links(vertex_size);
        let vertex_coord_index = VertexSequencePackedRtree::new(poly_shell);
        let corner_index = if vertex_size >= 3 {
            [0, 1, 2]
        } else {
            [0, 0, 0]
        };
        Self {
            is_flat_corners_skipped: false,
            vertex: poly_shell,
            vertex_next,
            vertex_size,
            vertex_first: 0,
            corner_index,
            vertex_coord_index,
            query_buf: Vec::new(),
        }
    }

    /// Triangulates `poly_shell` via ear-clipping and appends the resulting triangles
    /// to `tri_list_result` (`PolygonEarClipper::triangulate`).
    pub fn triangulate<T: TriLike>(
        poly_shell: &CoordinateSequence,
        tri_list_result: &mut TriList<T>,
    ) -> GeosResult<()> {
        let mut clipper = PolygonEarClipper::new(poly_shell);
        clipper.compute(tri_list_result)
    }

    /// Sets whether collinear ("flat") corners are skipped during ear-clipping
    /// (`PolygonEarClipper::setSkipFlatCorners`).
    #[inline]
    pub fn set_skip_flat_corners(&mut self, is_flat_corners_skipped: bool) {
        self.is_flat_corners_skipped = is_flat_corners_skipped;
    }

    /// Returns whether flat corners are configured to be skipped.
    #[inline]
    pub const fn is_flat_corners_skipped(&self) -> bool {
        self.is_flat_corners_skipped
    }

    /// Runs the ear-clipping loop and appends all clipped triangles to `tri_list`
    /// (`PolygonEarClipper::compute`).
    pub fn compute<T: TriLike>(&mut self, tri_list: &mut TriList<T>) -> GeosResult<()> {
        if self.vertex_size < 3 {
            return Ok(());
        }

        // Count scanned corners to guard against infinite loops on invalid inputs.
        let mut corner_scan_count = 0usize;
        let mut corner = [Coordinate::NULL; 3];
        self.fetch_corner(&mut corner);

        loop {
            if !Self::is_convex(&corner) {
                // Remove the corner if it is invalid (repeated/collapsed) or flat (if configured).
                let is_corner_removed = Self::is_corner_invalid(&corner)
                    || (self.is_flat_corners_skipped && Self::is_flat(&corner));
                if is_corner_removed {
                    self.remove_corner();
                }
                corner_scan_count += 1;
                if corner_scan_count > 2 * self.vertex_size {
                    return Err(GeosError::illegal_state("Unable to find a convex corner"));
                }
            } else if self.is_valid_ear(self.corner_index[1], &corner) {
                tri_list.add(corner[0], corner[1], corner[2]);
                self.remove_corner();
                corner_scan_count = 0;
            } else {
                corner_scan_count += 1;
            }

            if corner_scan_count > 2 * self.vertex_size {
                return Err(GeosError::illegal_state("Unable to find a valid ear"));
            }

            if self.vertex_size < 3 {
                return Ok(());
            }

            // Advance to next corner even after an ear is clipped to produce fewer skinny triangles.
            self.next_corner(&mut corner);
        }
    }

    /// Returns the remaining unclipped ring as a [`Polygon`] using `gf`
    /// (`PolygonEarClipper::toGeometry`).
    pub fn to_geometry(&self, gf: &GeometryFactory) -> GeosResult<Polygon> {
        let mut cs = CoordinateSequence::with_zm_capacity(
            self.vertex_size + 1,
            self.vertex.has_z(),
            self.vertex.has_m(),
        );
        let mut index = self.vertex_first;
        for _ in 0..self.vertex_size {
            let v = self.vertex.get_xyzm(index);
            index = self.next_index(index);
            cs.push(v);
        }
        cs.close_ring(false);
        let lr = gf.create_linear_ring(cs)?;
        gf.create_polygon_shell(lr)
    }

    fn create_next_links(size: usize) -> Vec<usize> {
        if size == 0 {
            return Vec::new();
        }
        let mut next = Vec::with_capacity(size);
        for i in 0..size {
            next.push(i + 1);
        }
        next[size - 1] = 0;
        next
    }

    fn is_valid_ear(&mut self, corner_idx: usize, corner: &[Coordinate; 3]) -> bool {
        let int_apex_index = self.find_intersecting_vertex(corner_idx, corner);
        if int_apex_index == NO_COORD_INDEX {
            return true;
        }
        if self.vertex.get_xy(int_apex_index).equals_2d(&corner[1]) {
            return self.is_valid_ear_scan(corner_idx, corner);
        }
        false
    }

    fn find_intersecting_vertex(&mut self, corner_idx: usize, corner: &[Coordinate; 3]) -> usize {
        let corner_env = Self::envelope(corner);
        self.query_buf.clear();
        self.vertex_coord_index
            .query(&corner_env, &mut self.query_buf);

        let last_idx = self.vertex.len() - 1;
        let c0 = corner[0].to_xy();
        let c1 = corner[1].to_xy();
        let c2 = corner[2].to_xy();

        let mut dup_apex_index = NO_COORD_INDEX;
        for &vert_index in &self.query_buf {
            if vert_index == corner_idx || vert_index == last_idx || self.is_removed(vert_index) {
                continue;
            }

            let v = self.vertex.get_xy(vert_index);
            if v.equals_2d(&c1) {
                dup_apex_index = vert_index;
            } else if v.equals_2d(&c0) || v.equals_2d(&c2) {
                continue;
            } else if Triangle::intersects_of(&c0, &c1, &c2, &v) {
                return vert_index;
            }
        }
        dup_apex_index
    }

    fn is_valid_ear_scan(&self, corner_idx: usize, corner: &[Coordinate; 3]) -> bool {
        let corner_angle = Angle::angle_between_oriented(&corner[0], &corner[1], &corner[2]);

        let mut curr_index = self.next_index(self.vertex_first);
        let mut prev_index = self.vertex_first;
        for _ in 0..self.vertex_size {
            let v_prev = self.vertex.get_xy(prev_index);
            let v = self.vertex.get_xy(curr_index);

            // Because of hole-joining, vertices can appear more than once.
            // If another vertex coincides with corner[1], verify that neither incident
            // segment enters the interior of the ear corner.
            if curr_index != corner_idx && v.equals_2d(&corner[1]) {
                let v_next = self.vertex.get_xy(self.next_index(curr_index));

                let a_out = Angle::angle_between_oriented(&corner[0], &corner[1], &v_next);
                let a_in = Angle::angle_between_oriented(&corner[0], &corner[1], &v_prev);
                if a_out > 0.0 && a_out < corner_angle {
                    return false;
                }
                if a_in > 0.0 && a_in < corner_angle {
                    return false;
                }
                if a_out == 0.0 && a_in == corner_angle {
                    return false;
                }
            }

            prev_index = curr_index;
            curr_index = self.next_index(curr_index);
        }
        true
    }

    #[inline]
    fn envelope(corner: &[Coordinate; 3]) -> Envelope {
        let mut env = Envelope::from_coords(&corner[0], &corner[1]);
        env.expand_to_include_coord(&corner[2]);
        env
    }

    fn remove_corner(&mut self) {
        let corner_apex_index = self.corner_index[1];
        if self.vertex_first == corner_apex_index {
            self.vertex_first = self.vertex_next[corner_apex_index];
        }
        self.vertex_next[self.corner_index[0]] = self.vertex_next[corner_apex_index];
        self.vertex_coord_index.remove(corner_apex_index);
        self.vertex_next[corner_apex_index] = NO_COORD_INDEX;
        self.vertex_size -= 1;

        self.corner_index[1] = self.next_index(self.corner_index[0]);
        self.corner_index[2] = self.next_index(self.corner_index[1]);
    }

    #[inline]
    fn is_removed(&self, vertex_index: usize) -> bool {
        self.vertex_next[vertex_index] == NO_COORD_INDEX
    }

    #[inline]
    fn fetch_corner(&self, corner_vertex: &mut [Coordinate; 3]) {
        corner_vertex[0] = self.vertex.get_xyz(self.corner_index[0]);
        corner_vertex[1] = self.vertex.get_xyz(self.corner_index[1]);
        corner_vertex[2] = self.vertex.get_xyz(self.corner_index[2]);
    }

    fn next_corner(&mut self, corner_vertex: &mut [Coordinate; 3]) {
        if self.vertex_size < 3 {
            return;
        }
        self.corner_index[0] = self.next_index(self.corner_index[0]);
        self.corner_index[1] = self.next_index(self.corner_index[0]);
        self.corner_index[2] = self.next_index(self.corner_index[1]);
        self.fetch_corner(corner_vertex);
    }

    #[inline]
    fn next_index(&self, index: usize) -> usize {
        self.vertex_next[index]
    }

    #[inline]
    fn is_convex(pts: &[Coordinate; 3]) -> bool {
        Orientation::index(&pts[0], &pts[1], &pts[2]) == Orientation::CLOCKWISE
    }

    #[inline]
    fn is_flat(pts: &[Coordinate; 3]) -> bool {
        Orientation::index(&pts[0], &pts[1], &pts[2]) == Orientation::COLLINEAR
    }

    #[inline]
    fn is_corner_invalid(pts: &[Coordinate; 3]) -> bool {
        pts[1].equals_2d(&pts[0]) || pts[1].equals_2d(&pts[2]) || pts[0].equals_2d(&pts[2])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;
    use crate::triangulate::tri::{Tri, TriangulationBuilder};

    fn ring_xy(pts: &[(f64, f64)]) -> CoordinateSequence {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        CoordinateSequence::from_xy(&coords)
    }

    #[test]
    fn ear_clips_concave_l_shape_and_validates() {
        // Clockwise L-shape of area 75 (10x10 minus 5x5 top-right)
        let shell = ring_xy(&[
            (0.0, 0.0),
            (0.0, 10.0),
            (5.0, 10.0),
            (5.0, 5.0),
            (10.0, 5.0),
            (10.0, 0.0),
            (0.0, 0.0),
        ]);
        let mut tris = TriList::<Tri>::new();
        PolygonEarClipper::triangulate(&shell, &mut tris).unwrap();
        assert_eq!(tris.len(), 4);
        assert!((tris.area() - 75.0).abs() < 1e-12);

        TriangulationBuilder::build(&mut tris).unwrap();
        tris.validate().unwrap();
    }

    #[test]
    fn flat_corners_retained_by_default_and_skipped_when_configured() {
        // CW square with a collinear ("flat") vertex at index 1 on the left edge
        let shell = ring_xy(&[
            (0.0, 0.0),
            (0.0, 5.0),
            (0.0, 10.0),
            (10.0, 10.0),
            (10.0, 0.0),
            (0.0, 0.0),
        ]);

        let mut kept = TriList::<Tri>::new();
        PolygonEarClipper::triangulate(&shell, &mut kept).unwrap();
        assert_eq!(kept.len(), 3);
        assert!((kept.area() - 100.0).abs() < 1e-12);
        TriangulationBuilder::build(&mut kept).unwrap();
        kept.validate().unwrap();

        let mut skipped = TriList::<Tri>::new();
        let mut clipper = PolygonEarClipper::new(&shell);
        clipper.set_skip_flat_corners(true);
        assert!(clipper.is_flat_corners_skipped());
        clipper.compute(&mut skipped).unwrap();
        assert_eq!(skipped.len(), 2);
        assert!((skipped.area() - 100.0).abs() < 1e-12);
        TriangulationBuilder::build(&mut skipped).unwrap();
        skipped.validate().unwrap();

        // Check to_geometry on a fresh clipper returns the unclipped polygon
        let fresh = PolygonEarClipper::new(&shell);
        let poly = fresh.to_geometry(&GeometryFactory::new()).unwrap();
        assert!((poly.area() - 100.0).abs() < 1e-12);
    }

    #[test]
    fn repeated_vertices_and_empty_ring_handled_cleanly() {
        let empty = CoordinateSequence::xy(0);
        let mut tris = TriList::<Tri>::new();
        PolygonEarClipper::triangulate(&empty, &mut tris).unwrap();
        assert!(tris.is_empty());

        let with_dups = ring_xy(&[
            (0.0, 0.0),
            (0.0, 10.0),
            (0.0, 10.0),
            (10.0, 10.0),
            (10.0, 0.0),
            (10.0, 0.0),
            (0.0, 0.0),
        ]);
        PolygonEarClipper::triangulate(&with_dups, &mut tris).unwrap();
        assert_eq!(tris.len(), 2);
        assert!((tris.area() - 100.0).abs() < 1e-12);
    }

    #[test]
    fn ccw_or_self_crossing_ring_errors_without_infinite_loop() {
        // CCW ring (wrong orientation: all corners are reflex/CCW)
        let ccw = ring_xy(&[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 10.0),
            (0.0, 10.0),
            (0.0, 0.0),
        ]);
        let mut tris = TriList::<Tri>::new();
        assert!(PolygonEarClipper::triangulate(&ccw, &mut tris).is_err());

        // Self-crossing pentagram star where every corner is CW convex but invalid ear
        let pentagram = ring_xy(&[
            (0.0, 10.0),
            (6.0, -8.0),
            (-9.5, 3.0),
            (9.5, 3.0),
            (-6.0, -8.0),
            (0.0, 10.0),
        ]);
        let mut tris2 = TriList::<Tri>::new();
        assert!(PolygonEarClipper::triangulate(&pentagram, &mut tris2).is_err());
    }
}
