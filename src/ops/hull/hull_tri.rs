//! Hull triangulation structures (`HullTri` and `HullTriangulation`) matching GEOS 3.15.1
//! (`include/geos/algorithm/hull/HullTri.h`, `src/algorithm/hull/HullTri.cpp`,
//! `include/geos/algorithm/hull/HullTriangulation.h`,
//! `src/algorithm/hull/HullTriangulation.cpp`).

use std::cmp::Ordering;
use std::collections::VecDeque;
use std::fmt;

use crate::core::{Coord, Coordinate, CoordinateSequence, GeosError, GeosResult, Triangle};
use crate::geom::{Geometry, GeometryFactory};
use crate::overlay::CoverageUnion;
use crate::triangulate::{
    DelaunayTriangulationBuilder, FnTriangleVisitor, QuadEdgeArena, QuadEdgeId,
    QuadEdgeSubdivision, Tri, TriId, TriIndex, TriLike, TriList, TriangulationBuilder,
};

/// A triangle in a hull triangulation augmenting [`Tri`] with a mutable size metric
/// and a traversal mark flag (`geos::algorithm::hull::HullTri`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HullTri {
    tri: Tri,
    size: f64,
    is_marked: bool,
}

impl HullTri {
    /// Creates a new [`HullTri`] with initial size equal to its longest side length.
    #[inline]
    pub fn new(c0: Coordinate, c1: Coordinate, c2: Coordinate) -> Self {
        let size = Triangle::longest_side_length_of(&c0.to_xy(), &c1.to_xy(), &c2.to_xy());
        Self {
            tri: Tri::new(c0, c1, c2),
            size,
            is_marked: false,
        }
    }

    /// Returns the current size metric of this triangle (`HullTri::getSize`).
    #[inline]
    pub const fn size(&self) -> f64 {
        self.size
    }

    /// Returns the area of this triangle (`Tri::getArea`).
    #[inline]
    pub fn area(&self) -> f64 {
        self.tri.area()
    }

    /// Sets the size to the total length of this triangle's boundary edges
    /// (`HullTri::setSizeToBoundary`).
    #[inline]
    pub fn set_size_to_boundary(&mut self) {
        self.size = self.length_of_boundary();
    }

    /// Sets the size to the length of this triangle's longest edge
    /// (`HullTri::setSizeToLongestEdge`).
    #[inline]
    pub fn set_size_to_longest_edge(&mut self) {
        self.size = self.length_of_longest_edge();
    }

    /// Sets the size to this triangle's circumradius
    /// (`HullTri::setSizeToCircumradius`).
    #[inline]
    pub fn set_size_to_circumradius(&mut self) {
        self.size = Triangle::circumradius_of(
            &self.tri.p2.to_xy(),
            &self.tri.p1.to_xy(),
            &self.tri.p0.to_xy(),
        );
    }

    /// Returns whether this triangle is currently marked (`HullTri::isMarked`).
    #[inline]
    pub const fn is_marked(&self) -> bool {
        self.is_marked
    }

    /// Sets this triangle's mark flag (`HullTri::setMarked`).
    #[inline]
    pub fn set_marked(&mut self, marked: bool) {
        self.is_marked = marked;
    }

    /// Returns `true` if this triangle has no adjacent triangles (`HullTri::isRemoved`).
    #[inline]
    pub fn is_removed(&self) -> bool {
        !self.tri.has_adjacent()
    }

    /// Returns the first boundary edge index (`0`, `1`, or `2`), or `None` if interior
    /// (`HullTri::boundaryIndex`).
    #[inline]
    pub fn boundary_index(&self) -> Option<TriIndex> {
        if self.tri.is_boundary(0) {
            Some(0)
        } else if self.tri.is_boundary(1) {
            Some(1)
        } else if self.tri.is_boundary(2) {
            Some(2)
        } else {
            None
        }
    }

    /// Returns the boundary edge index that comes first in CCW order around the border
    /// (`HullTri::boundaryIndexCCW`).
    #[inline]
    pub fn boundary_index_ccw(&self) -> Option<TriIndex> {
        let index = self.boundary_index()?;
        let prev_index = Tri::prev(index);
        if self.tri.is_boundary(prev_index) {
            Some(prev_index)
        } else {
            Some(index)
        }
    }

    /// Returns the boundary edge index that comes first in CW order around the border
    /// (`HullTri::boundaryIndexCW`).
    #[inline]
    pub fn boundary_index_cw(&self) -> Option<TriIndex> {
        let index = self.boundary_index()?;
        let next_index = Tri::next(index);
        if self.tri.is_boundary(next_index) {
            Some(next_index)
        } else {
            Some(index)
        }
    }

    /// Gets the index of a vertex adjacent to two other triangles, if any
    /// (`HullTri::adjacent2VertexIndex`).
    #[inline]
    pub fn adjacent2_vertex_index(&self) -> Option<TriIndex> {
        if self.tri.has_adjacent_at(0) && self.tri.has_adjacent_at(1) {
            Some(1)
        } else if self.tri.has_adjacent_at(1) && self.tri.has_adjacent_at(2) {
            Some(2)
        } else if self.tri.has_adjacent_at(2) && self.tri.has_adjacent_at(0) {
            Some(0)
        } else {
            None
        }
    }

    /// Computes the length of the longest edge of this triangle
    /// (`HullTri::lengthOfLongestEdge`).
    #[inline]
    pub fn length_of_longest_edge(&self) -> f64 {
        Triangle::longest_side_length_of(
            &self.tri.p0.to_xy(),
            &self.tri.p1.to_xy(),
            &self.tri.p2.to_xy(),
        )
    }

    /// Computes the sum of lengths of all boundary edges of this triangle
    /// (`HullTri::lengthOfBoundary`).
    #[inline]
    pub fn length_of_boundary(&self) -> f64 {
        let mut len = 0.0;
        for i in 0..3 {
            if !self.tri.has_adjacent_at(i) {
                len += self
                    .tri
                    .get_coordinate(i)
                    .distance(&self.tri.get_coordinate(Tri::next(i)));
            }
        }
        len
    }

    /// Compares two [`HullTri`] instances by size then area, matching C++
    /// `HullTri::HullTriCompare`.
    #[inline]
    pub fn cmp_size_area(a: &Self, b: &Self) -> Ordering {
        if a.size == b.size {
            a.tri.area().total_cmp(&b.tri.area())
        } else {
            a.size.total_cmp(&b.size)
        }
    }

    /// Tests if `tri_id` is the only triangle connecting its 2 adjacent triangles
    /// (`HullTri::isConnecting`).
    ///
    /// Assumes `tri_id` is on the border of a hole-free triangulation with 2 adjacent
    /// triangles.
    pub fn is_connecting(tri_list: &TriList<Self>, tri_id: TriId) -> GeosResult<bool> {
        let adj2_index = tri_list
            .get(tri_id)
            .adjacent2_vertex_index()
            .ok_or_else(|| {
                GeosError::illegal_argument("HullTri::isConnecting - tri does not have 2 adjacents")
            })?;
        let is_interior = tri_list.is_interior_vertex(tri_id, adj2_index)?;
        Ok(!is_interior)
    }

    /// Returns the index of a vertex of `tri_id` with degree <= 1 in `tri_list`, if any
    /// (`HullTri::isolatedVertexIndex`).
    pub fn isolated_vertex_index(tri_list: &TriList<Self>, tri_id: TriId) -> Option<TriIndex> {
        (0..3).find(|&i| tri_list.degree(tri_id, i) <= 1)
    }

    /// Tests if `tri_id` has a vertex that lies on the triangulation boundary without
    /// belonging to a boundary edge of `tri_id` (`HullTri::hasBoundaryTouch`).
    pub fn has_boundary_touch(tri_list: &TriList<Self>, tri_id: TriId) -> GeosResult<bool> {
        for i in 0..3 {
            if Self::is_boundary_touch(tri_list, tri_id, i)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    fn is_boundary_touch(
        tri_list: &TriList<Self>,
        tri_id: TriId,
        index: TriIndex,
    ) -> GeosResult<bool> {
        let tri = tri_list.get(tri_id).tri();
        // If vertex is in a boundary edge it is not a touch
        if tri.is_boundary(index) {
            return Ok(false);
        }
        if tri.is_boundary(Tri::prev(index)) {
            return Ok(false);
        }
        // If vertex is not in interior it is on boundary
        Ok(!tri_list.is_interior_vertex(tri_id, index)?)
    }

    /// Finds any active triangle in `tri_list` other than `except_tri`
    /// (`HullTri::findTri`).
    pub fn find_tri(tri_list: &TriList<Self>, except_tri: Option<TriId>) -> Option<TriId> {
        tri_list
            .ids()
            .iter()
            .copied()
            .find(|&id| Some(id) != except_tri)
    }

    /// Returns `true` if every active triangle in `tri_list` is marked
    /// (`HullTri::isAllMarked`).
    pub fn is_all_marked(tri_list: &TriList<Self>) -> bool {
        tri_list.iter_tris().all(Self::is_marked)
    }

    /// Clears the mark flag on every active triangle in `tri_list`
    /// (`HullTri::clearMarks`).
    pub fn clear_marks(tri_list: &mut TriList<Self>) {
        let n = tri_list.len();
        for i in 0..n {
            let id = tri_list.id_at(i);
            tri_list.get_mut(id).set_marked(false);
        }
    }

    /// Breadth-first marks all triangles connected to `tri_start` without crossing
    /// `except_tri` (`HullTri::markConnected`).
    pub fn mark_connected(
        tri_list: &mut TriList<Self>,
        tri_start: TriId,
        except_tri: Option<TriId>,
    ) {
        let mut queue = VecDeque::new();
        tri_list.get_mut(tri_start).set_marked(true);
        queue.push_back(tri_start);
        while let Some(tri_id) = queue.pop_front() {
            let adjacents = {
                let t = tri_list.get(tri_id).tri();
                [t.get_adjacent(0), t.get_adjacent(1), t.get_adjacent(2)]
            };
            for adj_opt in adjacents {
                let Some(adj_id) = adj_opt else {
                    continue;
                };
                // Don't connect through except_tri
                if Some(adj_id) == except_tri {
                    continue;
                }
                if !tri_list.get(adj_id).is_marked() {
                    tri_list.get_mut(adj_id).set_marked(true);
                    queue.push_back(adj_id);
                }
            }
        }
    }

    /// Tests whether all active triangles in `tri_list` remain connected if `except_tri`
    /// is ignored (`HullTri::isConnected`).
    pub fn is_connected(tri_list: &mut TriList<Self>, except_tri: Option<TriId>) -> bool {
        if tri_list.is_empty() {
            return false;
        }
        Self::clear_marks(tri_list);
        let Some(tri_start) = Self::find_tri(tri_list, except_tri) else {
            return false;
        };
        Self::mark_connected(tri_list, tri_start, except_tri);
        if let Some(ex) = except_tri {
            if let Some(ex_tri) = tri_list.try_get_mut(ex) {
                ex_tri.set_marked(true);
            }
        }
        Self::is_all_marked(tri_list)
    }

    /// Unlinks `tri_id` from all adjacent triangles and removes it from `tri_list`
    /// (`HullTri::remove`).
    #[inline]
    pub fn remove(tri_list: &mut TriList<Self>, tri_id: TriId) -> GeosResult<()> {
        tri_list.remove(tri_id)
    }
}

impl TriLike for HullTri {
    #[inline]
    fn from_coords(c0: Coordinate, c1: Coordinate, c2: Coordinate) -> Self {
        Self::new(c0, c1, c2)
    }

    #[inline]
    fn tri(&self) -> &Tri {
        &self.tri
    }

    #[inline]
    fn tri_mut(&mut self) -> &mut Tri {
        &mut self.tri
    }
}

impl fmt::Display for HullTri {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "({},{},{}) {:?} {:?} {:?} {}",
            self.tri.p0,
            self.tri.p1,
            self.tri.p2,
            self.tri.get_adjacent(0),
            self.tri.get_adjacent(1),
            self.tri.get_adjacent(2),
            self.size
        )
    }
}

/// Operations on a [`TriList`] of [`HullTri`] triangles for constructing concave hulls
/// (`geos::algorithm::hull::HullTriangulation`).
pub struct HullTriangulation;

impl HullTriangulation {
    /// Creates a Delaunay triangulation of all unique vertices of `geom` and populates
    /// `tri_list` with clockwise-oriented, mutually linked [`HullTri`] triangles
    /// (`HullTriangulation::createDelaunayTriangulation`).
    pub fn create_delaunay_triangulation(
        geom: &Geometry,
        tri_list: &mut TriList<HullTri>,
    ) -> GeosResult<()> {
        let mut dt = DelaunayTriangulationBuilder::new();
        dt.set_sites(geom);
        if let Some(subdiv) = dt.get_subdivision_mut()? {
            Self::to_tris(subdiv, tri_list)?;
        }
        Ok(())
    }

    fn to_tris(
        subdiv: &mut QuadEdgeSubdivision,
        tri_list: &mut TriList<HullTri>,
    ) -> GeosResult<()> {
        let mut visitor =
            FnTriangleVisitor::new(|arena: &mut QuadEdgeArena, tri_edges: [QuadEdgeId; 3]| {
                let p0 = *arena.orig(tri_edges[0]).coordinate();
                let p1 = *arena.orig(tri_edges[1]).coordinate();
                let p2 = *arena.orig(tri_edges[2]).coordinate();
                if Triangle::is_ccw_of(&p0.to_xy(), &p1.to_xy(), &p2.to_xy()) {
                    tri_list.add(p0, p2, p1);
                } else {
                    tri_list.add(p0, p1, p2);
                }
            });
        subdiv.visit_triangles(&mut visitor, false);
        TriangulationBuilder::build(tri_list)
    }

    /// Creates a polygonal geometry representing the area of a triangulation that may be
    /// disconnected or contain holes (`HullTriangulation::geomunion`).
    pub fn geom_union(
        tri_list: &TriList<HullTri>,
        factory: &GeometryFactory,
    ) -> GeosResult<Geometry> {
        let mut polys = Vec::with_capacity(tri_list.len());
        for tri in tri_list.iter_tris() {
            polys.push(tri.tri().to_polygon(factory)?);
        }
        let geom = factory.build_geometry_from_polygons(polys);
        CoverageUnion::geom_union(&geom)
    }

    /// Creates a [`Geometry::Polygon`] representing the area of a triangulation that is
    /// connected and contains no holes (`HullTriangulation::traceBoundaryPolygon`).
    pub fn trace_boundary_polygon(
        tri_list: &TriList<HullTri>,
        factory: &GeometryFactory,
    ) -> GeosResult<Geometry> {
        if tri_list.len() == 1 {
            let tri = tri_list.get(tri_list.id_at(0));
            return Ok(Geometry::Polygon(tri.tri().to_polygon(factory)?));
        }
        let pts = Self::trace_boundary(tri_list)?;
        Ok(Geometry::Polygon(
            factory.create_polygon_from_sequence(pts)?,
        ))
    }

    /// Extracts the coordinates along the boundary of a connected, hole-free triangulation
    /// by tracing CW around border triangles (`HullTriangulation::traceBoundary`).
    fn trace_boundary(tri_list: &TriList<HullTri>) -> GeosResult<CoordinateSequence> {
        let tri_start = Self::find_border_tri(tri_list)?;
        let mut coord_list = CoordinateSequence::new();
        let mut tri_id = tri_start;
        let max_steps = tri_list.len().saturating_mul(3).saturating_add(1);

        for _ in 0..max_steps {
            let hull_tri = tri_list.get(tri_id);
            let border_index = hull_tri.boundary_index_ccw().ok_or_else(|| {
                GeosError::illegal_state("HullTriangulation::traceBoundary - non-border triangle")
            })?;
            // Add border vertex
            coord_list.push_unique(hull_tri.tri().get_coordinate(border_index), false);
            let next_index = Tri::next(border_index);
            // If next edge is also border, add it and move to next
            if hull_tri.tri().is_boundary(next_index) {
                coord_list.push_unique(hull_tri.tri().get_coordinate(next_index), false);
            }
            // Find next border tri CCW around non-border edge
            tri_id = Self::next_border_tri(tri_list, tri_id)?;
            if tri_id == tri_start {
                coord_list.close_ring(false);
                return Ok(coord_list);
            }
        }

        Err(GeosError::illegal_state(
            "HullTriangulation::traceBoundary - failed to close boundary ring",
        ))
    }

    fn find_border_tri(tri_list: &TriList<HullTri>) -> GeosResult<TriId> {
        for (id, tri) in tri_list.iter() {
            if tri.tri().is_border() {
                return Ok(id);
            }
        }
        Err(GeosError::illegal_state("No border triangles found"))
    }

    /// Finds the next border triangle following `tri_start` around the outer boundary
    /// (`HullTriangulation::nextBorderTri`).
    pub fn next_border_tri(tri_list: &TriList<HullTri>, tri_start: TriId) -> GeosResult<TriId> {
        let mut tri_id = tri_start;
        // Start at first non-border edge CW
        let bw = tri_list
            .get(tri_id)
            .boundary_index_cw()
            .ok_or_else(|| GeosError::illegal_state("No outgoing border edge found"))?;
        let mut index = Tri::next(bw);
        let max_steps = tri_list.len().saturating_add(1);

        // Scan CCW around vertex for next border tri
        for _ in 0..max_steps {
            let adj_tri = tri_list
                .get(tri_id)
                .tri()
                .get_adjacent(index)
                .ok_or_else(|| GeosError::illegal_state("No outgoing border edge found"))?;
            if adj_tri == tri_id {
                return Err(GeosError::illegal_state("No outgoing border edge found"));
            }
            let adj_index = tri_list
                .get(adj_tri)
                .tri()
                .get_index_of_tri(tri_id)
                .ok_or_else(|| GeosError::illegal_state("No outgoing border edge found"))?;
            index = Tri::next(adj_index);
            tri_id = adj_tri;
            if tri_list.get(tri_id).tri().is_boundary(index) {
                return Ok(tri_id);
            }
        }

        Err(GeosError::illegal_state("No outgoing border edge found"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;

    fn c(x: f64, y: f64) -> Coordinate {
        Coordinate::new(x, y)
    }

    #[test]
    fn hull_tri_metrics_boundary_indices_and_connectivity() {
        // 4 CW triangles meeting at interior center (1, 1) inside square [0,2]x[0,2]
        let center = c(1.0, 1.0);
        let bl = c(0.0, 0.0);
        let tl = c(0.0, 2.0);
        let tr = c(2.0, 2.0);
        let br = c(2.0, 0.0);

        let mut list = TriList::<HullTri>::new();
        let t_left = list.add(center, bl, tl);
        let t_top = list.add(center, tl, tr);
        let t_right = list.add(center, tr, br);
        let t_bottom = list.add(center, br, bl);
        TriangulationBuilder::build(&mut list).unwrap();

        // Each triangle has 1 boundary edge of length 2.0 (edge 1)
        assert_eq!(list.get(t_left).boundary_index(), Some(1));
        assert_eq!(list.get(t_left).boundary_index_ccw(), Some(1));
        assert_eq!(list.get(t_left).boundary_index_cw(), Some(1));
        assert_eq!(list.get(t_left).adjacent2_vertex_index(), Some(0));
        assert!((list.get(t_left).length_of_longest_edge() - 2.0).abs() < 1e-12);
        assert!((list.get(t_left).length_of_boundary() - 2.0).abs() < 1e-12);

        // Size setters
        list.get_mut(t_left).set_size_to_boundary();
        assert!((list.get(t_left).size() - 2.0).abs() < 1e-12);
        list.get_mut(t_left).set_size_to_longest_edge();
        assert!((list.get(t_left).size() - 2.0).abs() < 1e-12);
        list.get_mut(t_left).set_size_to_circumradius();
        // Right isosceles triangle with hypotenuse 2 -> circumradius = 1.0
        assert!((list.get(t_left).size() - 1.0).abs() < 1e-12);

        // Center vertex is interior -> removing t_left does NOT disconnect mesh
        assert!(!HullTri::is_connecting(&list, t_left).unwrap());
        assert!(!HullTri::has_boundary_touch(&list, t_left).unwrap());
        assert_eq!(HullTri::isolated_vertex_index(&list, t_left), None);
        assert!(HullTri::is_connected(&mut list, Some(t_left)));

        // Trace boundary polygon of full 2x2 square
        let gf = GeometryFactory::new();
        let poly = HullTriangulation::trace_boundary_polygon(&list, &gf).unwrap();
        assert!((poly.area() - 4.0).abs() < 1e-12);

        // Remove t_top -> center is now on boundary; t_bottom connects t_left and t_right!
        HullTri::remove(&mut list, t_top).unwrap();
        assert!(list.get(t_top).is_removed());
        assert!(HullTri::is_connecting(&list, t_bottom).unwrap());
        assert!(!HullTri::is_connected(&mut list, Some(t_bottom)));

        // Union and boundary trace agree on remaining 3 triangles (area = 3.0)
        let poly_traced = HullTriangulation::trace_boundary_polygon(&list, &gf).unwrap();
        let poly_union = HullTriangulation::geom_union(&list, &gf).unwrap();
        assert!((poly_traced.area() - 3.0).abs() < 1e-12);
        assert!((poly_union.area() - 3.0).abs() < 1e-12);

        // Remaining single triangle after removing t_left and t_right
        HullTri::remove(&mut list, t_left).unwrap();
        HullTri::remove(&mut list, t_right).unwrap();
        assert_eq!(list.len(), 1);
        let single_poly = HullTriangulation::trace_boundary_polygon(&list, &gf).unwrap();
        assert!((single_poly.area() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn hull_triangulation_from_delaunay_sites() {
        let gf = GeometryFactory::new();
        let mp: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(0.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(10.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(10.0, 10.0)),
                gf.create_point_xy(CoordinateXY::new(0.0, 10.0)),
                gf.create_point_xy(CoordinateXY::new(5.0, 5.0)),
            ])
            .into();

        let mut tris = TriList::<HullTri>::new();
        HullTriangulation::create_delaunay_triangulation(&mp, &mut tris).unwrap();
        assert_eq!(tris.len(), 4);
        let traced = HullTriangulation::trace_boundary_polygon(&tris, &gf).unwrap();
        assert!((traced.area() - 100.0).abs() < 1e-12);
    }
}
