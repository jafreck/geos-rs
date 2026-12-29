//! Outer shell extraction and concave hull of polygonal geometries matching GEOS 3.15.1:
//! - [`OuterShellsExtracter`] (`include/geos/algorithm/hull/OuterShellsExtracter.h`,
//!   `src/algorithm/hull/OuterShellsExtracter.cpp`)
//! - [`ConcaveHullOfPolygons`] (`include/geos/algorithm/hull/ConcaveHullOfPolygons.h`,
//!   `src/algorithm/hull/ConcaveHullOfPolygons.cpp`)

use std::collections::{BTreeMap, BTreeSet, HashSet, VecDeque};

use crate::algorithm::PointLocation;
use crate::core::{Coord, CoordKey2D, CoordinateSequence, Envelope, GeosError, GeosResult};
use crate::geom::{Geometry, GeometryFactory, LinearRing, Polygon, PolygonExtracter};
use crate::overlay::CoverageUnion;
use crate::triangulate::{ConstrainedDelaunayTriangulator, Tri, TriId, TriIndex, TriList};

// ============================================================================
// OuterShellsExtracter
// ============================================================================

/// Extracts the exterior rings of outer shells from a polygonal geometry
/// (`geos::algorithm::hull::OuterShellsExtracter`).
///
/// Outer shells are the exterior rings of polygon elements that are not nested inside
/// holes of other polygons in the input.
pub struct OuterShellsExtracter<'a> {
    geom: &'a Geometry,
}

impl<'a> OuterShellsExtracter<'a> {
    /// Extracts the outer shell [`LinearRing`] references from `polygons`
    /// (`OuterShellsExtracter::extractShells`).
    pub fn extract_shells(polygons: &'a Geometry) -> Vec<&'a LinearRing> {
        let extracter = Self { geom: polygons };
        extracter.extract_outer_shells()
    }

    fn extract_outer_shells(&self) -> Vec<&'a LinearRing> {
        let mut shells = Self::extract_shell_rings(self.geom);
        // Sort shells in order of increasing envelope area
        shells.sort_by(|g1, g2| {
            let area1 = g1.envelope_internal().area();
            let area2 = g2.envelope_internal().area();
            area1.total_cmp(&area2)
        });

        // Scan shells by decreasing area to ensure outer shells are added before any nested shells
        let mut outer_shells: Vec<&'a LinearRing> = Vec::with_capacity(shells.len());
        for &shell in shells.iter().rev() {
            if outer_shells.is_empty() || Self::is_outer(shell, &outer_shells) {
                outer_shells.push(shell);
            }
        }
        outer_shells
    }

    fn is_outer(shell: &LinearRing, outer_shells: &[&LinearRing]) -> bool {
        for &out_shell in outer_shells {
            if Self::covers(out_shell, shell) {
                return false;
            }
        }
        true
    }

    fn covers(shell_a: &LinearRing, shell_b: &LinearRing) -> bool {
        // If shell_b envelope is not covered then shell is not covered
        if !shell_a
            .envelope_internal()
            .covers(shell_b.envelope_internal())
        {
            return false;
        }
        // If a shell_b point lies inside shell_a, shell is covered (since shells do not overlap)
        Self::is_point_in_ring(shell_b, shell_a)
    }

    fn is_point_in_ring(shell: &LinearRing, shell_ring: &LinearRing) -> bool {
        let Some(pt) = shell.coordinate() else {
            return false;
        };
        PointLocation::is_in_ring(&pt, shell_ring.coordinates_ro())
    }

    fn extract_shell_rings(polygons: &'a Geometry) -> Vec<&'a LinearRing> {
        let polys = PolygonExtracter::extract(polygons.as_ref());
        let mut shells = Vec::with_capacity(polys.len());
        for poly in polys {
            let lr = poly.exterior_ring();
            if !lr.is_empty() {
                shells.push(lr);
            }
        }
        shells
    }
}

// ============================================================================
// ConcaveHullOfPolygons
// ============================================================================

/// Constructs a concave hull (or concave fill) of a set of non-overlapping polygons,
/// respecting the input polygons as constraints
/// (`geos::algorithm::hull::ConcaveHullOfPolygons`).
///
/// The input must be a valid polygonal geometry (e.g. `Polygon` or `MultiPolygon`).
/// Supports both maximum edge length and scale-free maximum edge length ratio (`[0, 1]`),
/// tight boundary mode (`is_tight`), and interior holes (`is_holes_allowed`).
pub struct ConcaveHullOfPolygons<'a> {
    input_polygons: &'a Geometry,
    geom_factory: GeometryFactory,
    max_edge_length: f64,
    max_edge_length_ratio: f64,
    is_holes_allowed: bool,
    is_tight: bool,

    hull_tris: BTreeSet<TriId>,
    border_tri_que: VecDeque<TriId>,
    polygon_rings: Vec<&'a LinearRing>,
    ring_vertex_sets: Vec<HashSet<CoordKey2D>>,
    tri_list: TriList<Tri>,
    /// Records the edge index of the border edge for border triangles so it can be tested
    /// for length and possible removal.
    border_edge_map: BTreeMap<TriId, TriIndex>,
}

impl<'a> ConcaveHullOfPolygons<'a> {
    const FRAME_EXPAND_FACTOR: f64 = 4.0;

    /// Computes a concave hull of `polygons` using a target maximum edge length
    /// with `is_tight = false` and `is_holes_allowed = false`
    /// (`ConcaveHullOfPolygons::concaveHullByLength`).
    pub fn concave_hull_by_length(polygons: &Geometry, max_length: f64) -> GeosResult<Geometry> {
        Self::concave_hull_by_length_with_options(polygons, max_length, false, false)
    }

    /// Computes a concave hull of `polygons` using a target maximum edge length with
    /// explicit `is_tight` and `is_holes_allowed` flags
    /// (`ConcaveHullOfPolygons::concaveHullByLength`).
    pub fn concave_hull_by_length_with_options(
        polygons: &Geometry,
        max_length: f64,
        is_tight: bool,
        is_holes_allowed: bool,
    ) -> GeosResult<Geometry> {
        let mut hull = ConcaveHullOfPolygons::new(polygons)?;
        hull.set_maximum_edge_length(max_length)?;
        hull.set_holes_allowed(is_holes_allowed);
        hull.set_tight(is_tight);
        hull.get_hull()
    }

    /// Computes a concave hull of `polygons` using a target maximum edge length ratio
    /// with `is_tight = false` and `is_holes_allowed = false`
    /// (`ConcaveHullOfPolygons::concaveHullByLengthRatio`).
    pub fn concave_hull_by_length_ratio(
        polygons: &Geometry,
        length_ratio: f64,
    ) -> GeosResult<Geometry> {
        Self::concave_hull_by_length_ratio_with_options(polygons, length_ratio, false, false)
    }

    /// Computes a concave hull of `polygons` using a target maximum edge length ratio with
    /// explicit `is_tight` and `is_holes_allowed` flags
    /// (`ConcaveHullOfPolygons::concaveHullByLengthRatio`).
    pub fn concave_hull_by_length_ratio_with_options(
        polygons: &Geometry,
        length_ratio: f64,
        is_tight: bool,
        is_holes_allowed: bool,
    ) -> GeosResult<Geometry> {
        let mut hull = ConcaveHullOfPolygons::new(polygons)?;
        hull.set_maximum_edge_length_ratio(length_ratio)?;
        hull.set_holes_allowed(is_holes_allowed);
        hull.set_tight(is_tight);
        hull.get_hull()
    }

    /// Computes the concave fill area between `polygons` using a target maximum edge length
    /// (`ConcaveHullOfPolygons::concaveFillByLength`).
    pub fn concave_fill_by_length(polygons: &Geometry, max_length: f64) -> GeosResult<Geometry> {
        let mut hull = ConcaveHullOfPolygons::new(polygons)?;
        hull.set_maximum_edge_length(max_length)?;
        hull.get_fill()
    }

    /// Computes the concave fill area between `polygons` using a target maximum edge length
    /// ratio (`ConcaveHullOfPolygons::concaveFillByLengthRatio`).
    pub fn concave_fill_by_length_ratio(
        polygons: &Geometry,
        length_ratio: f64,
    ) -> GeosResult<Geometry> {
        let mut hull = ConcaveHullOfPolygons::new(polygons)?;
        hull.set_maximum_edge_length_ratio(length_ratio)?;
        hull.get_fill()
    }

    /// Creates a new [`ConcaveHullOfPolygons`] instance for a polygonal geometry `geom`.
    ///
    /// Returns [`GeosError::UnsupportedOperation`] if `geom` contains curved types, or
    /// [`GeosError::IllegalArgument`] if `geom` is not polygonal.
    pub fn new(geom: &'a Geometry) -> GeosResult<Self> {
        if geom.has_curved_types() {
            return Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            ));
        }
        if !geom.is_polygonal() {
            return Err(GeosError::illegal_argument("Input must be polygonal"));
        }
        Ok(Self {
            input_polygons: geom,
            geom_factory: geom.factory(),
            max_edge_length: -1.0,
            max_edge_length_ratio: -1.0,
            is_holes_allowed: false,
            is_tight: false,
            hull_tris: BTreeSet::new(),
            border_tri_que: VecDeque::new(),
            polygon_rings: Vec::new(),
            ring_vertex_sets: Vec::new(),
            tri_list: TriList::new(),
            border_edge_map: BTreeMap::new(),
        })
    }

    /// Sets the target maximum edge length (`>= 0.0`)
    /// (`ConcaveHullOfPolygons::setMaximumEdgeLength`).
    pub fn set_maximum_edge_length(&mut self, edge_length: f64) -> GeosResult<()> {
        if edge_length < 0.0 || edge_length.is_nan() {
            return Err(GeosError::illegal_argument(
                "Edge length must be non-negative",
            ));
        }
        self.max_edge_length = edge_length;
        self.max_edge_length_ratio = -1.0;
        Ok(())
    }

    /// Sets the target maximum edge length ratio (`0.0..=1.0`)
    /// (`ConcaveHullOfPolygons::setMaximumEdgeLengthRatio`).
    pub fn set_maximum_edge_length_ratio(&mut self, edge_length_ratio: f64) -> GeosResult<()> {
        if !(0.0..=1.0).contains(&edge_length_ratio) {
            return Err(GeosError::illegal_argument(
                "Edge length ratio must be in range [0,1]",
            ));
        }
        self.max_edge_length_ratio = edge_length_ratio;
        Ok(())
    }

    /// Sets whether interior holes are allowed in the computed hull
    /// (`ConcaveHullOfPolygons::setHolesAllowed`).
    #[inline]
    pub fn set_holes_allowed(&mut self, is_holes_allowed: bool) {
        self.is_holes_allowed = is_holes_allowed;
    }

    /// Sets whether the hull boundary is kept tight to the outer edges of the input
    /// polygons (`ConcaveHullOfPolygons::setTight`).
    #[inline]
    pub fn set_tight(&mut self, is_tight: bool) {
        self.is_tight = is_tight;
    }

    /// Computes and returns the concave hull geometry (`ConcaveHullOfPolygons::getHull`).
    pub fn get_hull(&mut self) -> GeosResult<Geometry> {
        if self.input_polygons.is_empty() || self.input_polygons.area() == 0.0 {
            return Ok(self.create_empty_hull());
        }
        if !self.build_hull_tris()? {
            return Ok(self.create_empty_hull());
        }
        self.create_hull_geometry(true)
    }

    /// Computes and returns the concave fill area between the input polygons
    /// (`ConcaveHullOfPolygons::getFill`).
    pub fn get_fill(&mut self) -> GeosResult<Geometry> {
        self.is_tight = true;
        if self.input_polygons.is_empty() {
            return Ok(self.create_empty_hull());
        }
        if !self.build_hull_tris()? {
            return Ok(self.create_empty_hull());
        }
        self.create_hull_geometry(false)
    }

    #[inline]
    fn create_empty_hull(&self) -> Geometry {
        Geometry::Polygon(self.geom_factory.create_empty_polygon(false, false))
    }

    /// Builds and erodes the hull triangulation. Returns `Ok(false)` if no non-degenerate
    /// frame can be formed.
    fn build_hull_tris(&mut self) -> GeosResult<bool> {
        self.hull_tris.clear();
        self.border_tri_que.clear();
        self.border_edge_map.clear();
        self.tri_list = TriList::new();
        self.polygon_rings = OuterShellsExtracter::extract_shells(self.input_polygons);
        if self.polygon_rings.is_empty() {
            return Ok(false);
        }

        // Pre-index each outer shell's unique vertices for O(1) tightness checks
        self.ring_vertex_sets = self
            .polygon_rings
            .iter()
            .map(|ring| {
                let cs = ring.coordinates_ro();
                let mut set = HashSet::with_capacity(cs.len());
                for i in 1..cs.len() {
                    set.insert(cs.get_xy(i).key_2d());
                }
                set
            })
            .collect();

        let Some(frame) = self.create_frame(self.input_polygons.envelope_internal())? else {
            return Ok(false);
        };
        ConstrainedDelaunayTriangulator::triangulate_polygon(&frame, &mut self.tri_list)?;

        let frame_pts = frame.exterior_ring().coordinates_ro();
        if self.max_edge_length_ratio >= 0.0 {
            self.max_edge_length = Self::compute_target_edge_length(
                &self.tri_list,
                frame_pts,
                self.max_edge_length_ratio,
            );
        }

        self.remove_frame_corner_tris(frame_pts)?;
        self.remove_border_tris()?;
        if self.is_holes_allowed {
            self.remove_hole_tris()?;
        }
        Ok(true)
    }

    fn create_frame(&self, polygons_env: &Envelope) -> GeosResult<Option<Polygon>> {
        let diam = polygons_env.diameter();
        let mut env_frame = *polygons_env;
        env_frame.expand_by_distance(Self::FRAME_EXPAND_FACTOR * diam);
        let frame_geom = self.geom_factory.to_geometry(&env_frame);
        let Some(frame_poly) = frame_geom.as_polygon() else {
            return Ok(None);
        };
        let shell = frame_poly.exterior_ring().clone();
        let holes: Vec<LinearRing> = self.polygon_rings.iter().map(|&lr| lr.clone()).collect();
        Ok(Some(self.geom_factory.create_polygon(shell, holes)?))
    }

    fn compute_target_edge_length(
        tris: &TriList<Tri>,
        frame_corners: &CoordinateSequence,
        edge_length_ratio: f64,
    ) -> f64 {
        if edge_length_ratio == 0.0 {
            return 0.0;
        }
        let mut max_edge_len = -1.0_f64;
        let mut min_edge_len = -1.0_f64;
        for tri in tris.iter_tris() {
            // Don't include frame triangles
            if Self::is_frame_tri(tri, frame_corners) {
                continue;
            }
            for i in 0..3 {
                // Constraint edges are not used to determine ratio
                if !tri.has_adjacent_at(i) {
                    continue;
                }
                let len = tri.edge_length(i);
                if len > max_edge_len {
                    max_edge_len = len;
                }
                if min_edge_len < 0.0 || len < min_edge_len {
                    min_edge_len = len;
                }
            }
        }
        // If ratio = 1 ensure all edges are included
        if edge_length_ratio == 1.0 {
            return 2.0 * max_edge_len;
        }
        edge_length_ratio * (max_edge_len - min_edge_len) + min_edge_len
    }

    #[inline]
    fn is_frame_tri(tri: &Tri, frame_corners: &CoordinateSequence) -> bool {
        Self::vertex_index(tri, frame_corners).is_some()
    }

    fn remove_frame_corner_tris(&mut self, frame_corners: &CoordinateSequence) -> GeosResult<()> {
        self.hull_tris.clear();
        self.border_tri_que.clear();
        let all_ids: Vec<TriId> = self.tri_list.ids().to_vec();
        for tri_id in all_ids {
            let index = Self::vertex_index(self.tri_list.get(tri_id), frame_corners);
            if let Some(idx) = index {
                // Frame tris are adjacent to at most one border tri, opposite the frame corner.
                let opp_index = Tri::opp_edge(idx);
                let opp_tri = self.tri_list.get(tri_id).get_adjacent(opp_index);
                let is_border_tri = opp_tri.is_some_and(|opp_id| {
                    !Self::is_frame_tri(self.tri_list.get(opp_id), frame_corners)
                });
                if is_border_tri {
                    self.add_border_tri(tri_id, opp_index);
                }
                self.tri_list.unlink(tri_id)?;
            } else {
                self.hull_tris.insert(tri_id);
            }
        }
        Ok(())
    }

    fn vertex_index(tri: &Tri, pts: &CoordinateSequence) -> Option<TriIndex> {
        for i in 0..pts.len() {
            let p = pts.get_xy(i);
            if let Some(idx) = tri.get_index_of_coord(&p) {
                return Some(idx);
            }
        }
        None
    }

    fn remove_border_tris(&mut self) -> GeosResult<()> {
        while let Some(tri_id) = self.border_tri_que.pop_back() {
            // Tri might have been removed already
            if !self.hull_tris.contains(&tri_id) {
                continue;
            }
            if self.is_removable(tri_id) {
                self.add_border_tris(tri_id);
                self.remove_border_tri(tri_id)?;
            }
        }
        Ok(())
    }

    fn remove_hole_tris(&mut self) -> GeosResult<()> {
        while let Some(hole_tri) = self.find_hole_seed_tri() {
            self.add_border_tris(hole_tri);
            self.remove_border_tri(hole_tri)?;
            self.remove_border_tris()?;
        }
        Ok(())
    }

    fn find_hole_seed_tri(&self) -> Option<TriId> {
        self.hull_tris
            .iter()
            .copied()
            .find(|&tri_id| self.is_hole_seed_tri(self.tri_list.get(tri_id)))
    }

    fn is_hole_seed_tri(&self, tri: &Tri) -> bool {
        if Self::is_border_tri(tri) {
            return false;
        }
        for i in 0..3 {
            if tri.has_adjacent_at(i) && tri.edge_length(i) > self.max_edge_length {
                return true;
            }
        }
        false
    }

    #[inline]
    fn is_border_tri(tri: &Tri) -> bool {
        !tri.has_adjacent_at(0) || !tri.has_adjacent_at(1) || !tri.has_adjacent_at(2)
    }

    fn is_removable(&self, tri_id: TriId) -> bool {
        let tri = self.tri_list.get(tri_id);
        // Remove non-bridging tris if keeping hull boundary tight
        if self.is_tight && self.is_touching_single_polygon(tri) {
            return true;
        }
        // Check if outside edge is longer than threshold
        if let Some(&border_edge_index) = self.border_edge_map.get(&tri_id) {
            let edge_len = tri.edge_length(border_edge_index);
            if edge_len > self.max_edge_length {
                return true;
            }
        }
        false
    }

    fn is_touching_single_polygon(&self, tri: &Tri) -> bool {
        let env_tri = Self::tri_envelope(tri);
        for (ring, vertex_set) in self.polygon_rings.iter().zip(self.ring_vertex_sets.iter()) {
            // Optimization heuristic: a touching tri must intersect ring envelope
            if ring.envelope_internal().intersects(&env_tri)
                && Self::has_all_vertices(vertex_set, tri)
            {
                return true;
            }
        }
        false
    }

    fn add_border_tris(&mut self, tri_id: TriId) {
        self.add_border_tri(tri_id, 0);
        self.add_border_tri(tri_id, 1);
        self.add_border_tri(tri_id, 2);
    }

    fn add_border_tri(&mut self, tri_id: TriId, index: TriIndex) {
        let Some(adj_id) = self.tri_list.get(tri_id).get_adjacent(index) else {
            return;
        };
        self.border_tri_que.push_back(adj_id);
        if let Some(border_edge_index) = self.tri_list.get(adj_id).get_index_of_tri(tri_id) {
            // Match C++ std::map::insert semantics: keep existing entry if already present
            self.border_edge_map
                .entry(adj_id)
                .or_insert(border_edge_index);
        }
    }

    fn remove_border_tri(&mut self, tri_id: TriId) -> GeosResult<()> {
        self.tri_list.unlink(tri_id)?;
        self.hull_tris.remove(&tri_id);
        self.border_edge_map.remove(&tri_id);
        Ok(())
    }

    #[inline]
    fn has_all_vertices(vertex_set: &HashSet<CoordKey2D>, tri: &Tri) -> bool {
        vertex_set.contains(&tri.p0.key_2d())
            && vertex_set.contains(&tri.p1.key_2d())
            && vertex_set.contains(&tri.p2.key_2d())
    }

    #[inline]
    fn tri_envelope(tri: &Tri) -> Envelope {
        let mut env = Envelope::from_coords(&tri.p0, &tri.p1);
        env.expand_to_include_coord(&tri.p2);
        env
    }

    fn create_hull_geometry(&self, is_include_input: bool) -> GeosResult<Geometry> {
        if !is_include_input && self.hull_tris.is_empty() {
            return Ok(self.create_empty_hull());
        }

        // Union triangulation
        let tri_coverage = self
            .tri_list
            .to_geometry_subset(self.hull_tris.iter().copied(), &self.geom_factory)?;
        let fill_geometry = CoverageUnion::geom_union(&tri_coverage)?;

        if !is_include_input {
            return Ok(fill_geometry);
        }
        if fill_geometry.is_empty() {
            return Ok(self.input_polygons.clone());
        }

        // Union with input polygons
        let geom_coll = Geometry::GeometryCollection(
            self.geom_factory
                .create_geometry_collection(vec![fill_geometry, self.input_polygons.clone()]),
        );
        CoverageUnion::geom_union(&geom_coll)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;
    use crate::geom::GeometryTypeId;
    use crate::valid::IsValidOp;

    fn make_ring(gf: &GeometryFactory, pts: &[(f64, f64)]) -> LinearRing {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_linear_ring(CoordinateSequence::from_xy(&coords))
            .unwrap()
    }

    fn make_rect_poly(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Polygon {
        gf.create_polygon_shell(make_ring(
            gf,
            &[(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)],
        ))
        .unwrap()
    }

    #[test]
    fn outer_shells_extracter_filters_nested_islands() {
        let gf = GeometryFactory::new();

        // Outer donut: [0, 20]^2 with hole [2, 18]^2
        let outer = gf
            .create_polygon(
                make_ring(
                    &gf,
                    &[
                        (0.0, 0.0),
                        (20.0, 0.0),
                        (20.0, 20.0),
                        (0.0, 20.0),
                        (0.0, 0.0),
                    ],
                ),
                vec![make_ring(
                    &gf,
                    &[
                        (2.0, 2.0),
                        (2.0, 18.0),
                        (18.0, 18.0),
                        (18.0, 2.0),
                        (2.0, 2.0),
                    ],
                )],
            )
            .unwrap();
        // Island nested inside the hole of outer: [6, 14]^2
        let island = make_rect_poly(&gf, 6.0, 6.0, 14.0, 14.0);
        // Separate disjoint polygon: [30, 40] x [0, 10]
        let separate = make_rect_poly(&gf, 30.0, 0.0, 40.0, 10.0);

        let mp: Geometry = gf
            .create_multi_polygon(vec![island, separate, outer])
            .into();
        let shells = OuterShellsExtracter::extract_shells(&mp);
        assert_eq!(shells.len(), 2);

        let mut env_areas: Vec<f64> = shells
            .iter()
            .map(|r| r.envelope_internal().area())
            .collect();
        env_areas.sort_by(f64::total_cmp);
        assert!((env_areas[0] - 100.0).abs() < 1e-12);
        assert!((env_areas[1] - 400.0).abs() < 1e-12);
    }

    #[test]
    fn concave_hull_of_polygons_validation_and_empty_inputs() {
        let gf = GeometryFactory::with_srid(3857);

        // Non-polygonal -> IllegalArgument
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        assert!(matches!(
            ConcaveHullOfPolygons::concave_hull_by_length_ratio(&pt, 0.5),
            Err(GeosError::IllegalArgument(_))
        ));

        // Curved -> UnsupportedOperation
        let cp: Geometry = gf.create_empty_curve_polygon(false, false).into();
        assert!(matches!(
            ConcaveHullOfPolygons::concave_hull_by_length_ratio(&cp, 0.5),
            Err(GeosError::UnsupportedOperation(_))
        ));

        // Empty polygon -> EMPTY POLYGON with preserved SRID
        let empty_poly: Geometry = gf.create_empty_polygon(false, false).into();
        let h_empty =
            ConcaveHullOfPolygons::concave_hull_by_length_ratio(&empty_poly, 0.5).unwrap();
        assert!(h_empty.is_empty());
        assert_eq!(h_empty.geometry_type_id(), GeometryTypeId::Polygon);
        assert_eq!(h_empty.srid(), 3857);

        let f_empty =
            ConcaveHullOfPolygons::concave_fill_by_length_ratio(&empty_poly, 0.5).unwrap();
        assert!(f_empty.is_empty());

        // Invalid ratio/length
        let sq: Geometry = make_rect_poly(&gf, 0.0, 0.0, 10.0, 10.0).into();
        assert!(matches!(
            ConcaveHullOfPolygons::concave_hull_by_length_ratio(&sq, -0.1),
            Err(GeosError::IllegalArgument(_))
        ));
        assert!(matches!(
            ConcaveHullOfPolygons::concave_hull_by_length_ratio(&sq, 1.5),
            Err(GeosError::IllegalArgument(_))
        ));
        assert!(matches!(
            ConcaveHullOfPolygons::concave_hull_by_length(&sq, -2.0),
            Err(GeosError::IllegalArgument(_))
        ));
    }

    #[test]
    fn concave_hull_of_polygons_ratio_zero_one_tight_and_fill() {
        let gf = GeometryFactory::new();

        // Two L-shaped/square polygons separated by a 4-unit gap:
        // Left: [0, 10] x [0, 10] (area 100)
        // Right: [14, 24] x [0, 10] (area 100)
        // Gap between them: [10, 14] x [0, 10] (area 40)
        // Convex hull: [0, 24] x [0, 10] (area 240)
        let p1 = make_rect_poly(&gf, 0.0, 0.0, 10.0, 10.0);
        let p2 = make_rect_poly(&gf, 14.0, 0.0, 24.0, 10.0);
        let mp: Geometry = gf.create_multi_polygon(vec![p1, p2]).into();

        // Ratio 0.0 -> original input polygons (area = 200)
        let h0 = ConcaveHullOfPolygons::concave_hull_by_length_ratio(&mp, 0.0).unwrap();
        assert!(IsValidOp::check_valid(&h0).unwrap());
        assert!((h0.area() - 200.0).abs() < 1e-10);

        // Ratio 1.0 -> convex hull (area = 240)
        let h1 = ConcaveHullOfPolygons::concave_hull_by_length_ratio(&mp, 1.0).unwrap();
        assert!(IsValidOp::check_valid(&h1).unwrap());
        assert!((h1.area() - 240.0).abs() < 1e-10);
        assert_eq!(h1.geometry_type_id(), GeometryTypeId::Polygon);

        // Concave fill with length 15 fills the 4x10 gap (area = 40)
        let fill = ConcaveHullOfPolygons::concave_fill_by_length(&mp, 15.0).unwrap();
        assert!(IsValidOp::check_valid(&fill).unwrap());
        assert!((fill.area() - 40.0).abs() < 1e-10);

        // Concave fill with length 0 -> empty polygon
        let fill_zero = ConcaveHullOfPolygons::concave_fill_by_length(&mp, 0.0).unwrap();
        assert!(fill_zero.is_empty());

        // Single non-convex U-shaped polygon:
        // Outer [0, 10] x [0, 10] minus notch [3, 7] x [3, 10] -> area = 100 - 28 = 72
        let u_poly: Geometry = gf
            .create_polygon_shell(make_ring(
                &gf,
                &[
                    (0.0, 0.0),
                    (10.0, 0.0),
                    (10.0, 10.0),
                    (7.0, 10.0),
                    (7.0, 3.0),
                    (3.0, 3.0),
                    (3.0, 10.0),
                    (0.0, 10.0),
                    (0.0, 0.0),
                ],
            ))
            .unwrap()
            .into();

        // Not tight with ratio 1.0 fills the notch -> convex hull area 100
        let u_loose = ConcaveHullOfPolygons::concave_hull_by_length_ratio_with_options(
            &u_poly, 1.0, false, false,
        )
        .unwrap();
        assert!(IsValidOp::check_valid(&u_loose).unwrap());
        assert!((u_loose.area() - 100.0).abs() < 1e-10);

        // Tight with ratio 1.0 removes triangles touching only the single U polygon -> area 72
        let u_tight = ConcaveHullOfPolygons::concave_hull_by_length_ratio_with_options(
            &u_poly, 1.0, true, false,
        )
        .unwrap();
        assert!(IsValidOp::check_valid(&u_tight).unwrap());
        assert!((u_tight.area() - 72.0).abs() < 1e-10);
    }

    #[test]
    fn concave_hull_of_polygons_ring_of_squares_with_holes_and_determinism() {
        let gf = GeometryFactory::new();

        // 8 squares arranged in a ring around a large central courtyard
        // Each square is 2x2; neighbors separated by 1 unit; central hole ~ 6x6
        let coords = [
            (0.0, 0.0),
            (3.0, 0.0),
            (6.0, 0.0),
            (6.0, 3.0),
            (6.0, 6.0),
            (3.0, 6.0),
            (0.0, 6.0),
            (0.0, 3.0),
        ];
        let polys: Vec<Polygon> = coords
            .iter()
            .map(|&(x, y)| make_rect_poly(&gf, x, y, x + 2.0, y + 2.0))
            .collect();
        let mp: Geometry = gf.create_multi_polygon(polys).into();

        let run = || {
            let mut no_holes =
                ConcaveHullOfPolygons::concave_hull_by_length_with_options(&mp, 2.5, false, false)
                    .unwrap();
            no_holes.normalize();

            let mut with_holes =
                ConcaveHullOfPolygons::concave_hull_by_length_with_options(&mp, 2.5, false, true)
                    .unwrap();
            with_holes.normalize();

            // Tighter length (1.2, between gap width 1.0 and inner corner diagonal sqrt(2) ~= 1.414)
            // carves out the full 4x4 courtyard (area 16) leaving 64 - 16 = 48.
            let mut with_full_hole =
                ConcaveHullOfPolygons::concave_hull_by_length_with_options(&mp, 1.2, false, true)
                    .unwrap();
            with_full_hole.normalize();

            assert!(IsValidOp::check_valid(&no_holes).unwrap());
            assert!(IsValidOp::check_valid(&with_holes).unwrap());
            assert!(IsValidOp::check_valid(&with_full_hole).unwrap());
            assert_eq!(no_holes.as_polygon().unwrap().num_interior_rings(), 0);
            assert_eq!(with_holes.as_polygon().unwrap().num_interior_rings(), 1);
            assert_eq!(with_full_hole.as_polygon().unwrap().num_interior_rings(), 1);
            // Total bounding box is [0, 8] x [0, 8] (area 64); at length 2.5 the 4 corner
            // bevel triangles (area 0.5 each) remain, giving area 64 - 14 = 50.
            assert!((no_holes.area() - 64.0).abs() < 1e-10);
            assert!((with_holes.area() - 50.0).abs() < 1e-10);
            assert!((with_full_hole.area() - 48.0).abs() < 1e-10);

            (
                no_holes.area().to_bits(),
                with_holes.area().to_bits(),
                with_full_hole.area().to_bits(),
                with_holes.num_points(),
            )
        };

        let baseline = run();
        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }

    #[test]
    fn concave_hull_of_polygons_preserves_nested_island_inside_donut() {
        let gf = GeometryFactory::new();

        // Outer donut [0, 20]^2 with hole [3, 17]^2 (area 400 - 196 = 204)
        let donut = gf
            .create_polygon(
                make_ring(
                    &gf,
                    &[
                        (0.0, 0.0),
                        (20.0, 0.0),
                        (20.0, 20.0),
                        (0.0, 20.0),
                        (0.0, 0.0),
                    ],
                ),
                vec![make_ring(
                    &gf,
                    &[
                        (3.0, 3.0),
                        (3.0, 17.0),
                        (17.0, 17.0),
                        (17.0, 3.0),
                        (3.0, 3.0),
                    ],
                )],
            )
            .unwrap();
        // Nested island [8, 12]^2 inside the donut hole (area 16)
        let island = make_rect_poly(&gf, 8.0, 8.0, 12.0, 12.0);
        // Adjacent disjoint polygon [24, 34] x [0, 20] (area 200), gap is [20, 24] x [0, 20] (area 80)
        let right = make_rect_poly(&gf, 24.0, 0.0, 34.0, 20.0);

        let mp: Geometry = gf.create_multi_polygon(vec![donut, island, right]).into();
        let hull = ConcaveHullOfPolygons::concave_hull_by_length_ratio(&mp, 1.0).unwrap();
        assert!(IsValidOp::check_valid(&hull).unwrap());
        // Expected area = donut (204) + island (16) + right (200) + gap fill (80) = 500
        assert!(
            (hull.area() - 500.0).abs() < 1e-10,
            "expected area 500.0, got {}",
            hull.area()
        );
        // MultiPolygon: merged outer polygon (with hole) + preserved island
        assert_eq!(hull.num_geometries(), 2);
    }
}
