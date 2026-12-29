//! Polygon ring noding and hole joining matching GEOS 3.15.1:
//! - [`PolygonNoder`] (`include/geos/triangulate/polygon/PolygonNoder.h`,
//!   `src/triangulate/polygon/PolygonNoder.cpp`)
//! - [`PolygonHoleJoiner`] (`include/geos/triangulate/polygon/PolygonHoleJoiner.h`,
//!   `src/triangulate/polygon/PolygonHoleJoiner.cpp`)

use std::cmp::Ordering;
use std::collections::BTreeSet;
use std::sync::Arc;

use crate::algorithm::{LineIntersector, PolygonNodeTopology};
use crate::core::{
    Coord, CoordKey2D, Coordinate, CoordinateSequence, GeosError, GeosResult, Orientation,
};
use crate::geom::{LinearRing, Polygon};
use crate::noding::{
    BasicSegmentString, ContextData, MCIndexNoder, MCIndexSegmentSetMutualIntersector, NodablePath,
    NodedSegmentString, ReadOnlySegmentIntersector, SegmentIntersector, SegmentString,
};

// ============================================================================
// PolygonNoder
// ============================================================================

/// Adds node vertices to the rings of a polygon where holes touch the shell or each other
/// (`geos::triangulate::polygon::PolygonNoder`).
///
/// The structure of the polygon is preserved. This does not fix invalid polygon topology
/// (such as self-touching or crossing rings); invalid input remains invalid after noding
/// and does not trigger an error.
#[derive(Debug)]
pub struct PolygonNoder {
    is_hole_touching: Vec<bool>,
    noded_rings: Vec<NodedSegmentString>,
}

impl PolygonNoder {
    /// Creates a [`PolygonNoder`] over `shell_ring` and `hole_rings`.
    pub fn new(
        shell_ring: Arc<CoordinateSequence>,
        hole_rings: Vec<Arc<CoordinateSequence>>,
    ) -> Self {
        let is_hole_touching = vec![false; hole_rings.len()];
        let mut noded_rings = Vec::with_capacity(1 + hole_rings.len());
        noded_rings.push(Self::create_noded_seg_string(shell_ring, 0));
        for (i, hole) in hole_rings.into_iter().enumerate() {
            noded_rings.push(Self::create_noded_seg_string(hole, i + 1));
        }
        Self {
            is_hole_touching,
            noded_rings,
        }
    }

    #[inline]
    fn create_noded_seg_string(
        ring_pts: Arc<CoordinateSequence>,
        idx: usize,
    ) -> NodedSegmentString {
        NodedSegmentString::new(ring_pts, false, false, ContextData::index(idx))
    }

    /// Computes intersection nodes between distinct rings (`PolygonNoder::node`).
    pub fn node(&mut self) -> GeosResult<()> {
        let mut node_adder = NodeAdder {
            li: LineIntersector::new(),
            is_hole_touching: &mut self.is_hole_touching,
        };
        let mut noder = MCIndexNoder::new();
        noder.compute_nodes_in_place(&mut self.noded_rings, &mut node_adder)
    }

    /// Returns `true` if any nodes were added to the shell ring (`PolygonNoder::isShellNoded`).
    #[inline]
    pub fn is_shell_noded(&self) -> bool {
        self.noded_rings[0].has_nodes()
    }

    /// Returns `true` if any nodes were added to hole `i` (`PolygonNoder::isHoleNoded`).
    #[inline]
    pub fn is_hole_noded(&self, i: usize) -> bool {
        self.noded_rings[i + 1].has_nodes()
    }

    /// Returns the noded shell ring coordinates (`PolygonNoder::getNodedShell`).
    #[inline]
    pub fn get_noded_shell(&mut self) -> CoordinateSequence {
        self.noded_rings[0].noded_coordinates()
    }

    /// Returns the noded coordinates for hole `i` (`PolygonNoder::getNodedHole`).
    #[inline]
    pub fn get_noded_hole(&mut self, i: usize) -> CoordinateSequence {
        self.noded_rings[i + 1].noded_coordinates()
    }

    /// Returns a slice indicating which holes touch the shell or another hole
    /// (`PolygonNoder::getHolesTouching`).
    #[inline]
    pub fn holes_touching(&self) -> &[bool] {
        &self.is_hole_touching
    }
}

/// Segment intersector adding node vertices where a segment of one ring touches another
/// ring's segment in its interior (`PolygonNoder::NodeAdder`).
struct NodeAdder<'a> {
    li: LineIntersector,
    is_hole_touching: &'a mut [bool],
}

impl SegmentIntersector for NodeAdder<'_> {
    fn process_intersections(
        &mut self,
        seg_strings: &mut [NodedSegmentString],
        ss_idx0: usize,
        seg_idx0: usize,
        ss_idx1: usize,
        seg_idx1: usize,
    ) -> GeosResult<()> {
        // Input is assumed valid, so rings do not self-intersect.
        if ss_idx0 == ss_idx1 {
            return Ok(());
        }

        let p00 = seg_strings[ss_idx0].coordinate_xyz(seg_idx0);
        let p01 = seg_strings[ss_idx0].coordinate_xyz(seg_idx0 + 1);
        let p10 = seg_strings[ss_idx1].coordinate_xyz(seg_idx1);
        let p11 = seg_strings[ss_idx1].coordinate_xyz(seg_idx1 + 1);

        self.li.compute_intersection(&p00, &p01, &p10, &p11);

        // There should never be 2 intersection points since that implies collinear
        // segments (an invalid polygon).
        if self.li.get_intersection_num() == 1 {
            if ss_idx0 > 0 {
                self.is_hole_touching[ss_idx0 - 1] = true;
            }
            if ss_idx1 > 0 {
                self.is_hole_touching[ss_idx1 - 1] = true;
            }
            let int_pt = *self.li.get_intersection(0);
            if self.li.is_interior_intersection_for(0) {
                seg_strings[ss_idx0].add_intersection_xyzm(int_pt, seg_idx0)?;
            } else if self.li.is_interior_intersection_for(1) {
                seg_strings[ss_idx1].add_intersection_xyzm(int_pt, seg_idx1)?;
            }
        }

        Ok(())
    }
}

// ============================================================================
// PolygonHoleJoiner
// ============================================================================

/// Detects if a candidate join segment has an interior or collinear intersection with
/// any polygon boundary segment (`PolygonHoleJoiner::InteriorIntersectionDetector`).
struct InteriorIntersectionDetector {
    li: LineIntersector,
    has_intersection: bool,
}

impl InteriorIntersectionDetector {
    #[inline]
    const fn new() -> Self {
        Self {
            li: LineIntersector::new(),
            has_intersection: false,
        }
    }

    #[inline]
    const fn has_intersection(&self) -> bool {
        self.has_intersection
    }
}

impl ReadOnlySegmentIntersector for InteriorIntersectionDetector {
    fn process_segment_pair(
        &mut self,
        e0: &dyn SegmentString,
        seg_idx0: usize,
        e1: &dyn SegmentString,
        seg_idx1: usize,
        _same_string: bool,
    ) {
        let p00 = e0.coordinate_xy(seg_idx0);
        let p01 = e0.coordinate_xy(seg_idx0 + 1);
        let p10 = e1.coordinate_xy(seg_idx1);
        let p11 = e1.coordinate_xy(seg_idx1 + 1);

        self.li.compute_intersection(&p00, &p01, &p10, &p11);
        match self.li.get_intersection_num() {
            0 => {}
            1 => {
                if self.li.is_interior_intersection() {
                    self.has_intersection = true;
                }
            }
            _ => {
                // >= 2 intersections: collinear overlap
                self.has_intersection = true;
            }
        }
    }

    #[inline]
    fn is_done(&self) -> bool {
        self.has_intersection
    }
}

/// Transforms a [`Polygon`] with holes into a single self-touching (invalid) clockwise
/// ring by joining holes to the exterior shell or to previously joined holes with
/// out-and-back line segments (`geos::triangulate::polygon::PolygonHoleJoiner`).
///
/// Holes are added in order of their bounding envelopes (leftmost/lowest first).
/// Holes that touch the shell or other holes are joined directly at the touch vertex
/// without inserting zero-length bridges.
pub struct PolygonHoleJoiner<'a> {
    input_polygon: &'a Polygon,
    shell_ring: Arc<CoordinateSequence>,
    hole_rings: Vec<Arc<CoordinateSequence>>,
    is_hole_touching_hint: Vec<bool>,
    joined_ring: CoordinateSequence,
    joined_pts: BTreeSet<CoordKey2D>,
    boundary_intersector: Option<MCIndexSegmentSetMutualIntersector<BasicSegmentString>>,
}

impl<'a> PolygonHoleJoiner<'a> {
    /// Constructs a new [`PolygonHoleJoiner`] for `input_polygon`.
    pub fn new(input_polygon: &'a Polygon) -> Self {
        Self {
            input_polygon,
            shell_ring: Arc::new(CoordinateSequence::new()),
            hole_rings: Vec::new(),
            is_hole_touching_hint: Vec::new(),
            joined_ring: CoordinateSequence::new(),
            joined_pts: BTreeSet::new(),
            boundary_intersector: None,
        }
    }

    /// Joins the shell and holes of `polygon` and returns the result as a (possibly
    /// self-touching) [`Polygon`] (`PolygonHoleJoiner::joinAsPolygon`).
    pub fn join_as_polygon(polygon: &Polygon) -> GeosResult<Polygon> {
        let joined = PolygonHoleJoiner::join(polygon)?;
        let factory = polygon.factory();
        let lr = factory.create_linear_ring(joined)?;
        factory.create_polygon_shell(lr)
    }

    /// Joins the shell and holes of `polygon` and returns the resulting clockwise ring
    /// coordinates (`PolygonHoleJoiner::join`).
    pub fn join(polygon: &Polygon) -> GeosResult<CoordinateSequence> {
        let mut joiner = PolygonHoleJoiner::new(polygon);
        joiner.compute()
    }

    /// Computes and returns the joined clockwise ring (`PolygonHoleJoiner::compute`).
    pub fn compute(&mut self) -> GeosResult<CoordinateSequence> {
        self.extract_oriented_rings();
        if !self.hole_rings.is_empty() {
            self.node_rings()?;
        }
        self.joined_ring = (*self.shell_ring).clone();
        if !self.hole_rings.is_empty() {
            self.join_holes()?;
        }
        Ok(self.joined_ring.clone())
    }

    fn extract_oriented_rings(&mut self) {
        self.shell_ring = Self::extract_oriented_ring(self.input_polygon.exterior_ring(), true);
        let holes = Self::sort_holes(self.input_polygon);
        self.hole_rings.clear();
        self.hole_rings.reserve(holes.len());
        for hole in holes {
            if hole.is_empty() {
                continue;
            }
            self.hole_rings
                .push(Self::extract_oriented_ring(hole, false));
        }
    }

    fn extract_oriented_ring(ring: &LinearRing, is_cw: bool) -> Arc<CoordinateSequence> {
        let pts = ring.shared_coordinates();
        let is_ring_cw = !Orientation::is_ccw(pts);
        if is_cw != is_ring_cw {
            let mut reversed = (**pts).clone();
            reversed.reverse();
            Arc::new(reversed)
        } else {
            Arc::clone(pts)
        }
    }

    fn node_rings(&mut self) -> GeosResult<()> {
        let mut noder = PolygonNoder::new(Arc::clone(&self.shell_ring), self.hole_rings.clone());
        noder.node()?;
        self.shell_ring = Arc::new(noder.get_noded_shell());
        for i in 0..self.hole_rings.len() {
            self.hole_rings[i] = Arc::new(noder.get_noded_hole(i));
        }
        self.is_hole_touching_hint = noder.holes_touching().to_vec();
        Ok(())
    }

    fn join_holes(&mut self) -> GeosResult<()> {
        self.boundary_intersector = Some(self.create_boundary_intersector());

        self.joined_pts.clear();
        for c in self.joined_ring.iter_xy() {
            self.joined_pts.insert(CoordKey2D::from_coord(&c));
        }

        let num_holes = self.hole_rings.len();
        for i in 0..num_holes {
            let hole = Arc::clone(&self.hole_rings[i]);
            self.join_hole(i, &hole)?;
        }
        Ok(())
    }

    fn join_hole(&mut self, index: usize, hole_coords: &CoordinateSequence) -> GeosResult<()> {
        if hole_coords.len() < 4 {
            return Ok(());
        }
        if self
            .is_hole_touching_hint
            .get(index)
            .copied()
            .unwrap_or(false)
            && self.join_touching_hole(hole_coords)?
        {
            return Ok(());
        }
        self.join_non_touching_hole(hole_coords)
    }

    fn join_touching_hole(&mut self, hole_coords: &CoordinateSequence) -> GeosResult<bool> {
        let Some(hole_touch_index) = self.find_hole_touch_index(hole_coords) else {
            return Ok(false);
        };

        // Find the shell corner containing the hole by locating the corner whose
        // interior contains the adjacent hole segment at the touch vertex.
        let join_pt = hole_coords.get_xyz(hole_touch_index);
        let hole_seg_pt = hole_coords.get_xyz(Self::prev(hole_touch_index, hole_coords.len()));

        let join_index = self.find_join_index(&join_pt, &hole_seg_pt)?;
        self.add_joined_hole(join_index, hole_coords, hole_touch_index);
        Ok(true)
    }

    fn find_hole_touch_index(&self, hole_coords: &CoordinateSequence) -> Option<usize> {
        for (i, coord) in hole_coords.iter_xy().enumerate() {
            if self.joined_pts.contains(&CoordKey2D::from_coord(&coord)) {
                return Some(i);
            }
        }
        None
    }

    fn join_non_touching_hole(&mut self, hole_coords: &CoordinateSequence) -> GeosResult<()> {
        let hole_join_index = Self::find_lowest_left_vertex_index(hole_coords)
            .ok_or_else(|| GeosError::illegal_state("Unable to find lowest-left vertex in hole"))?;
        let hole_join_coord = hole_coords.get_xyz(hole_join_index);
        let join_coord = self.find_joinable_vertex(&hole_join_coord)?;
        let join_index = self.find_join_index(&join_coord, &hole_join_coord)?;
        self.add_joined_hole(join_index, hole_coords, hole_join_index);
        Ok(())
    }

    /// Finds the rightmost shell vertex in the half-plane `x <= hole_join_coord.x`
    /// that can be connected to `hole_join_coord` without intersecting the polygon
    /// boundary (`PolygonHoleJoiner::findJoinableVertex`).
    fn find_joinable_vertex(&self, hole_join_coord: &Coordinate) -> GeosResult<Coordinate> {
        let upper = CoordKey2D::new(hole_join_coord.x, f64::INFINITY);
        let mut last_candidate: Option<CoordKey2D> = None;

        for &cand in self.joined_pts.range(..=upper).rev() {
            last_candidate = Some(cand);
            let cand_coord = Coordinate::new(cand.x(), cand.y());
            if !self.intersects_boundary(hole_join_coord, &cand_coord) {
                return Ok(cand_coord);
            }
        }

        if let Some(cand) = last_candidate {
            Ok(Coordinate::new(cand.x(), cand.y()))
        } else {
            self.joined_pts
                .iter()
                .next()
                .map(|c| Coordinate::new(c.x(), c.y()))
                .ok_or_else(|| GeosError::illegal_state("Unable to find joinable shell vertex"))
        }
    }

    fn find_join_index(
        &self,
        join_coord: &Coordinate,
        hole_join_coord: &Coordinate,
    ) -> GeosResult<usize> {
        // Linear scan is acceptable because it runs only once per hole.
        let n = self.joined_ring.len().saturating_sub(1);
        for i in 0..n {
            if join_coord.equals_2d(&self.joined_ring.get_xy(i))
                && Self::is_line_interior(&self.joined_ring, i, hole_join_coord)
            {
                return Ok(i);
            }
        }
        Err(GeosError::illegal_state(
            "Unable to find shell join index with interior join line",
        ))
    }

    fn is_line_interior(
        ring: &CoordinateSequence,
        ring_index: usize,
        line_pt: &Coordinate,
    ) -> bool {
        let node_pt = ring.get_xy(ring_index);
        let shell0 = ring.get_xy(Self::prev(ring_index, ring.len()));
        let shell1 = ring.get_xy(Self::next(ring_index, ring.len()));
        PolygonNodeTopology::is_interior_segment(&node_pt, &shell0, &shell1, line_pt)
    }

    #[inline]
    fn prev(i: usize, size: usize) -> usize {
        if i == 0 {
            size.saturating_sub(2)
        } else {
            i - 1
        }
    }

    #[inline]
    fn next(i: usize, size: usize) -> usize {
        let next = i + 1;
        if size < 2 || next > size - 2 {
            0
        } else {
            next
        }
    }

    fn add_joined_hole(
        &mut self,
        join_index: usize,
        hole_coords: &CoordinateSequence,
        hole_join_index: usize,
    ) {
        let join_pt = self.joined_ring.get_xyz(join_index);
        let hole_join_pt = hole_coords.get_xyz(hole_join_index);

        // Check for touching (zero-length) join to avoid inserting duplicate vertices.
        let is_vertex_touch = join_pt.equals_2d(&hole_join_pt);
        let add_join_pt = if is_vertex_touch { None } else { Some(join_pt) };

        let new_section = Self::create_hole_section(hole_coords, hole_join_index, add_join_pt);

        let add_index = join_index + 1;
        self.joined_ring.insert_slice(add_index, &new_section);
        for c in &new_section {
            self.joined_pts.insert(CoordKey2D::from_coord(c));
        }
    }

    fn create_hole_section(
        hole_coords: &CoordinateSequence,
        hole_join_index: usize,
        join_pt: Option<Coordinate>,
    ) -> Vec<Coordinate> {
        let mut section = Vec::with_capacity(hole_coords.len() + 1);
        let is_non_touching = join_pt.is_some();

        // Add all hole vertices, including duplicate at hole join vertex, unless the
        // hole touches the shell (where the join vertex is already present).
        if is_non_touching {
            section.push(hole_coords.get_xyz(hole_join_index));
        }

        let hole_size = hole_coords.len() - 1;
        let mut index = hole_join_index;
        for _ in 0..hole_size {
            index = (index + 1) % hole_size;
            section.push(hole_coords.get_xyz(index));
        }

        // Add duplicate shell vertex at end of return join line for non-touching holes.
        if let Some(jp) = join_pt {
            section.push(jp);
        }

        section
    }

    fn sort_holes(poly: &Polygon) -> Vec<&LinearRing> {
        let mut holes: Vec<&LinearRing> = poly.interior_rings().iter().collect();
        holes.sort_by(|a, b| {
            a.envelope_internal()
                .partial_cmp(b.envelope_internal())
                .unwrap_or(Ordering::Equal)
        });
        holes
    }

    fn find_lowest_left_vertex_index(hole_coords: &CoordinateSequence) -> Option<usize> {
        let n = hole_coords.len().saturating_sub(1);
        if n == 0 {
            return None;
        }
        let mut lowest_left_coord = hole_coords.get_xy(0);
        let mut lowest_left_index = 0usize;
        for i in 1..n {
            let c = hole_coords.get_xy(i);
            if c.compare_to(&lowest_left_coord) < 0 {
                lowest_left_coord = c;
                lowest_left_index = i;
            }
        }
        Some(lowest_left_index)
    }

    fn intersects_boundary(&self, p0: &Coordinate, p1: &Coordinate) -> bool {
        let Some(ref intersector) = self.boundary_intersector else {
            return false;
        };
        let cs = CoordinateSequence::from_xy(&[p0.to_xy(), p1.to_xy()]);
        let bss = BasicSegmentString::from_sequence(cs, ContextData::None);
        let mut detector = InteriorIntersectionDetector::new();
        intersector.process_built(&[bss], &mut detector);
        detector.has_intersection()
    }

    fn create_boundary_intersector(
        &self,
    ) -> MCIndexSegmentSetMutualIntersector<BasicSegmentString> {
        let mut seg_strings = Vec::with_capacity(1 + self.hole_rings.len());
        seg_strings.push(BasicSegmentString::new(
            Arc::clone(&self.shell_ring),
            ContextData::None,
        ));
        for hole in &self.hole_rings {
            seg_strings.push(BasicSegmentString::new(Arc::clone(hole), ContextData::None));
        }
        let mut intersector = MCIndexSegmentSetMutualIntersector::new();
        intersector.set_base_segments_owned(seg_strings);
        intersector.build();
        intersector
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::algorithm::Area;
    use crate::core::CoordinateXY;
    use crate::geom::GeometryFactory;

    fn make_ring(gf: &GeometryFactory, pts: &[(f64, f64)]) -> LinearRing {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_linear_ring(CoordinateSequence::from_xy(&coords))
            .unwrap()
    }

    #[test]
    fn polygon_noder_nodes_hole_touching_shell_segment_interior() {
        let shell = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(0.0, 10.0),
            CoordinateXY::new(10.0, 10.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(0.0, 0.0),
        ]));
        // Hole touches shell top edge at (5, 10) which is in the interior of (0,10)-(10,10)
        let hole = Arc::new(CoordinateSequence::from_xy(&[
            CoordinateXY::new(5.0, 10.0),
            CoordinateXY::new(3.0, 5.0),
            CoordinateXY::new(7.0, 5.0),
            CoordinateXY::new(5.0, 10.0),
        ]));

        let mut noder = PolygonNoder::new(shell, vec![hole]);
        noder.node().unwrap();

        assert!(noder.is_shell_noded());
        assert!(!noder.is_hole_noded(0));
        assert_eq!(noder.holes_touching(), &[true]);

        let noded_shell = noder.get_noded_shell();
        assert_eq!(noded_shell.len(), 6);
        assert!(noded_shell
            .index_of(&CoordinateXY::new(5.0, 10.0))
            .is_some());
    }

    #[test]
    fn hole_joiner_preserves_area_and_cw_orientation_for_single_and_multiple_holes() {
        let gf = GeometryFactory::new();
        // CCW shell to verify automatic CW normalization
        let shell = make_ring(
            &gf,
            &[
                (0.0, 0.0),
                (20.0, 0.0),
                (20.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
        );
        // Two disjoint holes (also intentionally given CW to verify orientation normalization)
        let hole1 = make_ring(
            &gf,
            &[(2.0, 2.0), (2.0, 8.0), (8.0, 8.0), (8.0, 2.0), (2.0, 2.0)],
        );
        let hole2 = make_ring(
            &gf,
            &[
                (12.0, 2.0),
                (12.0, 8.0),
                (18.0, 8.0),
                (18.0, 2.0),
                (12.0, 2.0),
            ],
        );
        let poly = gf.create_polygon(shell, vec![hole2, hole1]).unwrap();
        let expected_area = poly.area(); // 200 - 36 - 36 = 128

        let joined = PolygonHoleJoiner::join(&poly).unwrap();
        assert!(joined.is_ring());
        // Signed area of CW ring is positive
        let signed_area = Area::of_ring_signed(&joined);
        assert!(
            (signed_area - expected_area).abs() < 1e-12,
            "expected signed CW area {expected_area}, got {signed_area}"
        );

        let joined_poly = PolygonHoleJoiner::join_as_polygon(&poly).unwrap();
        assert_eq!(joined_poly.num_interior_rings(), 0);
        assert!((joined_poly.area() - expected_area).abs() < 1e-12);
    }

    #[test]
    fn hole_joiner_handles_touching_hole_without_duplicate_vertices() {
        let gf = GeometryFactory::new();
        let shell = make_ring(
            &gf,
            &[
                (0.0, 0.0),
                (0.0, 10.0),
                (10.0, 10.0),
                (10.0, 0.0),
                (0.0, 0.0),
            ],
        );
        // Hole touches shell at (5, 10) on the top edge
        let hole = make_ring(&gf, &[(5.0, 10.0), (3.0, 4.0), (7.0, 4.0), (5.0, 10.0)]);
        let poly = gf.create_polygon(shell, vec![hole]).unwrap();
        let expected_area = poly.area();

        let joined = PolygonHoleJoiner::join(&poly).unwrap();
        assert!(joined.is_ring());
        assert!(!joined.has_repeated_points());
        let signed_area = Area::of_ring_signed(&joined);
        assert!((signed_area - expected_area).abs() < 1e-12);
    }
}
