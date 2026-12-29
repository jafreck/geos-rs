//! Concave hull of point sets and arbitrary geometries (`geos::algorithm::hull::ConcaveHull`)
//! matching GEOS 3.15.1 (`include/geos/algorithm/hull/ConcaveHull.h` and
//! `src/algorithm/hull/ConcaveHull.cpp`).

use std::cmp::Ordering;
use std::collections::BinaryHeap;

use crate::algorithm::ConvexHull;
use crate::core::{GeosError, GeosResult};
use crate::geom::{Geometry, GeometryFactory};
use crate::triangulate::{Tri, TriId, TriLike, TriList};

use crate::ops::hull::hull_tri::{HullTri, HullTriangulation};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CriteriaType {
    EdgeLength,
    Alpha,
}

#[derive(Debug, Clone, Copy)]
struct HullTriQueueEntry {
    size: f64,
    area: f64,
    id: TriId,
}

impl PartialEq for HullTriQueueEntry {
    fn eq(&self, other: &Self) -> bool {
        self.size.to_bits() == other.size.to_bits()
            && self.area.to_bits() == other.area.to_bits()
            && self.id == other.id
    }
}

impl Eq for HullTriQueueEntry {}

impl PartialOrd for HullTriQueueEntry {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for HullTriQueueEntry {
    #[inline]
    fn cmp(&self, other: &Self) -> Ordering {
        let ord = if self.size == other.size {
            self.area.total_cmp(&other.area)
        } else {
            self.size.total_cmp(&other.size)
        };
        ord.then_with(|| self.id.cmp(&other.id))
    }
}

/// Constructs a concave hull of the vertices of a [`Geometry`] by eroding border
/// triangles of its Delaunay triangulation (`geos::algorithm::hull::ConcaveHull`).
///
/// Supports three target criteria:
/// - **Maximum Edge Length Ratio** (`[0, 1]`): scale-independent fraction of the range
///   between shortest and longest Delaunay edge lengths (`0` = minimum connected hull,
///   `1` = convex hull).
/// - **Maximum Edge Length** (`>= 0`): absolute maximum boundary edge length.
/// - **Alpha**: circumradius threshold producing alpha shapes.
///
/// Optionally allows interior holes via [`Self::set_holes_allowed`].
pub struct ConcaveHull<'a> {
    input_geometry: &'a Geometry,
    max_edge_length_ratio: f64,
    alpha: f64,
    is_holes_allowed: bool,
    criteria_type: CriteriaType,
    max_size_in_hull: f64,
    geom_factory: GeometryFactory,
}

impl<'a> ConcaveHull<'a> {
    /// Creates a new [`ConcaveHull`] builder for `geom`.
    ///
    /// Returns [`GeosError::UnsupportedOperation`] if `geom` contains curved geometry types.
    pub fn new(geom: &'a Geometry) -> GeosResult<Self> {
        if geom.has_curved_types() {
            return Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            ));
        }
        Ok(Self {
            input_geometry: geom,
            max_edge_length_ratio: -1.0,
            alpha: -1.0,
            is_holes_allowed: false,
            criteria_type: CriteriaType::EdgeLength,
            max_size_in_hull: 0.0,
            geom_factory: geom.factory(),
        })
    }

    /// Computes the approximate edge length of a uniform square grid having the same
    /// number of points as `geom` and the same area as its convex hull
    /// (`ConcaveHull::uniformEdgeLength`).
    pub fn uniform_edge_length(geom: &Geometry) -> GeosResult<f64> {
        let area_ch = ConvexHull::compute(geom)?.area();
        let num_pts = geom.num_points() as f64;
        Ok((area_ch / num_pts).sqrt())
    }

    /// Computes the concave hull of `geom` using a target maximum edge length with holes
    /// disallowed (`ConcaveHull::concaveHullByLength(geom, maxLength)`).
    pub fn concave_hull_by_length(geom: &Geometry, max_length: f64) -> GeosResult<Geometry> {
        Self::concave_hull_by_length_with_holes(geom, max_length, false)
    }

    /// Computes the concave hull of `geom` using a target maximum edge length, optionally
    /// allowing holes (`ConcaveHull::concaveHullByLength(geom, maxLength, isHolesAllowed)`).
    pub fn concave_hull_by_length_with_holes(
        geom: &Geometry,
        max_length: f64,
        is_holes_allowed: bool,
    ) -> GeosResult<Geometry> {
        let mut hull = ConcaveHull::new(geom)?;
        hull.set_maximum_edge_length(max_length)?;
        hull.set_holes_allowed(is_holes_allowed);
        hull.get_hull()
    }

    /// Computes the concave hull of `geom` using a target maximum edge length ratio with
    /// holes disallowed (`ConcaveHull::concaveHullByLengthRatio(geom, lengthRatio)`).
    pub fn concave_hull_by_length_ratio(
        geom: &Geometry,
        length_ratio: f64,
    ) -> GeosResult<Geometry> {
        Self::concave_hull_by_length_ratio_with_holes(geom, length_ratio, false)
    }

    /// Computes the concave hull of `geom` using a target maximum edge length ratio,
    /// optionally allowing holes
    /// (`ConcaveHull::concaveHullByLengthRatio(geom, lengthRatio, isHolesAllowed)`).
    pub fn concave_hull_by_length_ratio_with_holes(
        geom: &Geometry,
        length_ratio: f64,
        is_holes_allowed: bool,
    ) -> GeosResult<Geometry> {
        let mut hull = ConcaveHull::new(geom)?;
        hull.set_maximum_edge_length_ratio(length_ratio)?;
        hull.set_holes_allowed(is_holes_allowed);
        hull.get_hull()
    }

    /// Computes the alpha shape of `geom` with eroding-disc radius `alpha`, optionally
    /// allowing holes (`ConcaveHull::alphaShape`).
    pub fn alpha_shape(
        geom: &Geometry,
        alpha: f64,
        is_holes_allowed: bool,
    ) -> GeosResult<Geometry> {
        let mut hull = ConcaveHull::new(geom)?;
        hull.set_alpha(alpha);
        hull.set_holes_allowed(is_holes_allowed);
        hull.get_hull()
    }

    /// Sets the target maximum edge length (`>= 0.0`) (`ConcaveHull::setMaximumEdgeLength`).
    pub fn set_maximum_edge_length(&mut self, edge_length: f64) -> GeosResult<()> {
        if edge_length < 0.0 || edge_length.is_nan() {
            return Err(GeosError::illegal_argument(
                "Edge length must be non-negative",
            ));
        }
        self.max_size_in_hull = edge_length;
        self.max_edge_length_ratio = -1.0;
        self.criteria_type = CriteriaType::EdgeLength;
        Ok(())
    }

    /// Sets the target maximum edge length ratio (`0.0..=1.0`)
    /// (`ConcaveHull::setMaximumEdgeLengthRatio`).
    pub fn set_maximum_edge_length_ratio(&mut self, edge_length_ratio: f64) -> GeosResult<()> {
        if !(0.0..=1.0).contains(&edge_length_ratio) {
            return Err(GeosError::illegal_argument(
                "Edge length ratio must be in range [0,1]",
            ));
        }
        self.max_edge_length_ratio = edge_length_ratio;
        self.criteria_type = CriteriaType::EdgeLength;
        Ok(())
    }

    /// Sets whether interior holes are allowed in the computed hull
    /// (`ConcaveHull::setHolesAllowed`).
    #[inline]
    pub fn set_holes_allowed(&mut self, holes_allowed: bool) {
        self.is_holes_allowed = holes_allowed;
    }

    /// Sets the alpha parameter (circumradius threshold) to compute an alpha shape
    /// (`ConcaveHull::setAlpha`).
    #[inline]
    pub fn set_alpha(&mut self, new_alpha: f64) {
        self.alpha = new_alpha;
        self.max_size_in_hull = new_alpha;
        self.criteria_type = CriteriaType::Alpha;
    }

    /// Computes and returns the concave hull geometry (`ConcaveHull::getHull`).
    pub fn get_hull(&mut self) -> GeosResult<Geometry> {
        if self.input_geometry.is_empty() {
            return Ok(Geometry::Polygon(
                self.geom_factory.create_empty_polygon(false, false),
            ));
        }

        let mut tri_list = TriList::<HullTri>::new();
        HullTriangulation::create_delaunay_triangulation(self.input_geometry, &mut tri_list)?;
        self.set_all_sizes(&mut tri_list);

        if self.max_edge_length_ratio >= 0.0 {
            self.max_size_in_hull =
                Self::compute_target_edge_length(&tri_list, self.max_edge_length_ratio);
        }
        if tri_list.is_empty() {
            return ConvexHull::compute(self.input_geometry);
        }

        self.compute_hull(&mut tri_list)?;
        self.to_geometry(&tri_list)
    }

    fn set_all_sizes(&self, tri_list: &mut TriList<HullTri>) {
        let n = tri_list.len();
        for i in 0..n {
            let id = tri_list.id_at(i);
            let tri = tri_list.get_mut(id);
            match self.criteria_type {
                CriteriaType::EdgeLength => tri.set_size_to_longest_edge(),
                CriteriaType::Alpha => tri.set_size_to_circumradius(),
            }
        }
    }

    #[inline]
    fn is_in_hull(&self, tri: &HullTri) -> bool {
        tri.size() < self.max_size_in_hull
    }

    fn compute_target_edge_length(tri_list: &TriList<HullTri>, edge_length_ratio: f64) -> f64 {
        if edge_length_ratio == 0.0 {
            return 0.0;
        }
        let mut max_edge_len = -1.0_f64;
        let mut min_edge_len = -1.0_f64;
        for tri in tri_list.iter_tris() {
            let t = tri.tri();
            for i in 0..3 {
                let len = t
                    .get_coordinate(i)
                    .distance(&t.get_coordinate(Tri::next(i)));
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

    fn compute_hull(&self, tri_list: &mut TriList<HullTri>) -> GeosResult<()> {
        self.compute_hull_border(tri_list)?;
        if self.is_holes_allowed {
            self.compute_hull_holes(tri_list)?;
        }
        Ok(())
    }

    fn compute_hull_border(&self, tri_list: &mut TriList<HullTri>) -> GeosResult<()> {
        // Sort the HullTri from largest (at head) to smallest
        let mut queue = BinaryHeap::new();
        self.create_border_queue(&mut queue, tri_list);

        // Process tris in order of decreasing size (edge length or circumradius)
        while let Some(entry) = queue.pop() {
            let tri_id = entry.id;
            if tri_list.is_removed(tri_id) {
                continue;
            }
            if self.is_in_hull(tri_list.get(tri_id)) {
                break;
            }
            if self.is_removable_border(tri_list, tri_id)? {
                // The non-null adjacents are now on the border
                let (adj0, adj1, adj2) = {
                    let t = tri_list.get(tri_id).tri();
                    (t.get_adjacent(0), t.get_adjacent(1), t.get_adjacent(2))
                };

                HullTri::remove(tri_list, tri_id)?;

                // Add border adjacents to queue
                if let Some(a0) = adj0 {
                    self.add_border_tri(a0, tri_list, &mut queue);
                }
                if let Some(a1) = adj1 {
                    self.add_border_tri(a1, tri_list, &mut queue);
                }
                if let Some(a2) = adj2 {
                    self.add_border_tri(a2, tri_list, &mut queue);
                }
            }
        }
        Ok(())
    }

    fn create_border_queue(
        &self,
        queue: &mut BinaryHeap<HullTriQueueEntry>,
        tri_list: &mut TriList<HullTri>,
    ) {
        let n = tri_list.len();
        for i in 0..n {
            let id = tri_list.id_at(i);
            self.add_border_tri(id, tri_list, queue);
        }
    }

    /// Adds a border triangle with a single boundary edge (`num_adjacent == 2`) to `queue`,
    /// updating its size according to the active criterion.
    fn add_border_tri(
        &self,
        tri_id: TriId,
        tri_list: &mut TriList<HullTri>,
        queue: &mut BinaryHeap<HullTriQueueEntry>,
    ) {
        if tri_list.get(tri_id).tri().num_adjacent() != 2 {
            return;
        }
        let tri = tri_list.get_mut(tri_id);
        match self.criteria_type {
            CriteriaType::EdgeLength => tri.set_size_to_boundary(),
            CriteriaType::Alpha => tri.set_size_to_circumradius(),
        }
        queue.push(HullTriQueueEntry {
            size: tri.size(),
            area: tri.area(),
            id: tri_id,
        });
    }

    fn compute_hull_holes(&self, tri_list: &mut TriList<HullTri>) -> GeosResult<()> {
        let candidate_holes = Self::find_candidate_holes(tri_list, self.max_size_in_hull)?;
        for tri_id in candidate_holes {
            if tri_list.is_removed(tri_id)
                || tri_list.get(tri_id).is_removed()
                || tri_list.get(tri_id).tri().is_border()
                || HullTri::has_boundary_touch(tri_list, tri_id)?
            {
                continue;
            }
            self.remove_hole(tri_list, tri_id)?;
        }
        Ok(())
    }

    fn find_candidate_holes(
        tri_list: &TriList<HullTri>,
        max_size_in_hull: f64,
    ) -> GeosResult<Vec<TriId>> {
        let mut candidates = Vec::new();
        for &tri_id in tri_list.ids() {
            let tri = tri_list.get(tri_id);
            // Tris below the size threshold are in the hull, so NOT in a hole
            if tri.size() < max_size_in_hull {
                continue;
            }
            let is_touching_boundary =
                tri.tri().is_border() || HullTri::has_boundary_touch(tri_list, tri_id)?;
            if !is_touching_boundary {
                candidates.push(tri_id);
            }
        }
        // Match GEOS 3.15.1 C++ `std::sort(candidates.begin(), candidates.end(), HullTriCompare())`
        candidates.sort_by(|&a, &b| {
            HullTri::cmp_size_area(tri_list.get(a), tri_list.get(b)).then_with(|| a.cmp(&b))
        });
        Ok(candidates)
    }

    /// Erodes a hole starting at `tri_hole`, removing adjacent triangles whose size exceeds
    /// the hull threshold while preserving connectedness.
    fn remove_hole(&self, tri_list: &mut TriList<HullTri>, tri_hole: TriId) -> GeosResult<()> {
        let mut queue = BinaryHeap::new();
        let hole_tri = tri_list.get(tri_hole);
        queue.push(HullTriQueueEntry {
            size: hole_tri.size(),
            area: hole_tri.area(),
            id: tri_hole,
        });

        while let Some(entry) = queue.pop() {
            let tri_id = entry.id;
            if tri_list.is_removed(tri_id) {
                continue;
            }
            if tri_id != tri_hole && self.is_in_hull(tri_list.get(tri_id)) {
                break;
            }
            if tri_id == tri_hole || self.is_removable_hole(tri_list, tri_id)? {
                let (adj0, adj1, adj2) = {
                    let t = tri_list.get(tri_id).tri();
                    (t.get_adjacent(0), t.get_adjacent(1), t.get_adjacent(2))
                };

                HullTri::remove(tri_list, tri_id)?;

                if let Some(a0) = adj0 {
                    self.add_border_tri(a0, tri_list, &mut queue);
                }
                if let Some(a1) = adj1 {
                    self.add_border_tri(a1, tri_list, &mut queue);
                }
                if let Some(a2) = adj2 {
                    self.add_border_tri(a2, tri_list, &mut queue);
                }
            }
        }
        Ok(())
    }

    fn is_removable_border(&self, tri_list: &TriList<HullTri>, tri_id: TriId) -> GeosResult<bool> {
        // Tri must have exactly 2 adjacent tris (single boundary edge).
        if tri_list.get(tri_id).tri().num_adjacent() != 2 {
            return Ok(false);
        }
        // Cannot be removed if it is connecting (would split into multiple polygons).
        Ok(!HullTri::is_connecting(tri_list, tri_id)?)
    }

    fn is_removable_hole(&self, tri_list: &TriList<HullTri>, tri_id: TriId) -> GeosResult<bool> {
        // Tri must have exactly 2 adjacent tris (single boundary edge).
        if tri_list.get(tri_id).tri().num_adjacent() != 2 {
            return Ok(false);
        }
        // Ensure removal does not touch another boundary/hole at a vertex.
        Ok(!HullTri::has_boundary_touch(tri_list, tri_id)?)
    }

    fn to_geometry(&self, tri_list: &TriList<HullTri>) -> GeosResult<Geometry> {
        if !self.is_holes_allowed {
            return HullTriangulation::trace_boundary_polygon(tri_list, &self.geom_factory);
        }
        // In case holes are present use union (handles holes)
        HullTriangulation::geom_union(tri_list, &self.geom_factory)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::constants::MATH_PI;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::GeometryTypeId;
    use crate::valid::IsValidOp;

    fn make_mp(gf: &GeometryFactory, pts: &[(f64, f64)]) -> Geometry {
        gf.create_multi_point(
            pts.iter()
                .map(|&(x, y)| gf.create_point_xy(CoordinateXY::new(x, y)))
                .collect(),
        )
        .into()
    }

    #[test]
    fn empty_degenerate_curved_and_invalid_params() {
        let gf = GeometryFactory::with_srid(4326);

        // Empty -> EMPTY POLYGON with preserved SRID
        let empty: Geometry = gf.create_empty_multi_point().into();
        let h_empty = ConcaveHull::concave_hull_by_length_ratio(&empty, 0.5).unwrap();
        assert!(h_empty.is_empty());
        assert_eq!(h_empty.geometry_type_id(), GeometryTypeId::Polygon);
        assert_eq!(h_empty.srid(), 4326);

        // Single point -> Point (convex hull fallback)
        let one_pt: Geometry = gf.create_point_xy(CoordinateXY::new(3.0, 4.0)).into();
        let h_one = ConcaveHull::concave_hull_by_length_ratio(&one_pt, 0.5).unwrap();
        assert_eq!(h_one.geometry_type_id(), GeometryTypeId::Point);
        assert_eq!(h_one.coordinate(), Some(CoordinateXY::new(3.0, 4.0)));

        // Two points -> LineString
        let two_pts = make_mp(&gf, &[(0.0, 0.0), (10.0, 0.0)]);
        let h_two = ConcaveHull::concave_hull_by_length_ratio(&two_pts, 0.5).unwrap();
        assert_eq!(h_two.geometry_type_id(), GeometryTypeId::LineString);
        assert!((h_two.length() - 10.0).abs() < 1e-12);

        // Collinear points -> LineString
        let col = make_mp(&gf, &[(0.0, 0.0), (5.0, 5.0), (10.0, 10.0)]);
        let h_col = ConcaveHull::concave_hull_by_length_ratio(&col, 0.2).unwrap();
        assert_eq!(h_col.geometry_type_id(), GeometryTypeId::LineString);

        // Invalid parameters -> IllegalArgument
        assert!(matches!(
            ConcaveHull::concave_hull_by_length_ratio(&two_pts, -0.1),
            Err(GeosError::IllegalArgument(_))
        ));
        assert!(matches!(
            ConcaveHull::concave_hull_by_length_ratio(&two_pts, 1.1),
            Err(GeosError::IllegalArgument(_))
        ));
        assert!(matches!(
            ConcaveHull::concave_hull_by_length_ratio(&two_pts, f64::NAN),
            Err(GeosError::IllegalArgument(_))
        ));
        assert!(matches!(
            ConcaveHull::concave_hull_by_length(&two_pts, -1.0),
            Err(GeosError::IllegalArgument(_))
        ));
        assert!(matches!(
            ConcaveHull::concave_hull_by_length(&two_pts, f64::NAN),
            Err(GeosError::IllegalArgument(_))
        ));

        // Curved geometry -> UnsupportedOperation
        let arc: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert!(matches!(
            ConcaveHull::concave_hull_by_length_ratio(&arc, 0.5),
            Err(GeosError::UnsupportedOperation(_))
        ));
    }

    #[test]
    fn c_shaped_point_cloud_ratio_length_and_alpha() {
        let gf = GeometryFactory::new();
        // Dense C-shaped point cloud around a large open bay on the right
        let mut pts = Vec::new();
        // Bottom arm: x in [0..=10], y in {0, 1}
        for x in 0..=10 {
            pts.push((x as f64, 0.0));
            pts.push((x as f64, 1.0));
        }
        // Left spine: x in {0, 1}, y in [2..=8]
        for y in 2..=8 {
            pts.push((0.0, y as f64));
            pts.push((1.0, y as f64));
        }
        // Top arm: x in [0..=10], y in {9, 10}
        for x in 0..=10 {
            pts.push((x as f64, 9.0));
            pts.push((x as f64, 10.0));
        }
        let mp = make_mp(&gf, &pts);

        // Ratio 1.0 -> convex hull (area = 100)
        let hull_convex = ConcaveHull::concave_hull_by_length_ratio(&mp, 1.0).unwrap();
        assert!(IsValidOp::check_valid(&hull_convex).unwrap());
        assert!((hull_convex.area() - 100.0).abs() < 1e-10);

        // Ratio 0.2 erodes the open bay (leaving small bevels at inner corners -> area = 30);
        // Ratio 0.0 erodes all the way down to the exact C-shape (area = 28)
        let hull_concave_02 = ConcaveHull::concave_hull_by_length_ratio(&mp, 0.2).unwrap();
        assert!(IsValidOp::check_valid(&hull_concave_02).unwrap());
        assert!(
            (hull_concave_02.area() - 30.0).abs() < 1e-10,
            "expected area 30.0 at ratio 0.2, got {}",
            hull_concave_02.area()
        );

        let hull_concave_00 = ConcaveHull::concave_hull_by_length_ratio(&mp, 0.0).unwrap();
        assert!(IsValidOp::check_valid(&hull_concave_00).unwrap());
        assert!(
            (hull_concave_00.area() - 28.0).abs() < 1e-10,
            "expected exact C-shape area 28.0 at ratio 0.0, got {}",
            hull_concave_00.area()
        );

        // Length criterion 1.2 (< sqrt(2)) erodes inner corner bevels -> exact C-shape (area = 28)
        let hull_len = ConcaveHull::concave_hull_by_length(&mp, 1.2).unwrap();
        assert!(IsValidOp::check_valid(&hull_len).unwrap());
        assert!((hull_len.area() - 28.0).abs() < 1e-10);

        // Alpha shape with radius 0.75 (just above 1x1 right-triangle circumradius sqrt(2)/2 ~= 0.707)
        // erodes the bay while keeping the two 0.5-area inner corner triangles (area 29.0);
        // alpha = 0.5 erodes down to exact C-shape (area 28.0); large alpha recovers convex hull.
        let hull_alpha_mid = ConcaveHull::alpha_shape(&mp, 0.75, false).unwrap();
        assert!(IsValidOp::check_valid(&hull_alpha_mid).unwrap());
        assert!((hull_alpha_mid.area() - 29.0).abs() < 1e-10);

        let hull_alpha_small = ConcaveHull::alpha_shape(&mp, 0.5, false).unwrap();
        assert!(IsValidOp::check_valid(&hull_alpha_small).unwrap());
        assert!((hull_alpha_small.area() - 28.0).abs() < 1e-10);

        let hull_alpha_large = ConcaveHull::alpha_shape(&mp, 100.0, false).unwrap();
        assert!((hull_alpha_large.area() - 100.0).abs() < 1e-10);

        // uniform_edge_length = sqrt(100 / num_pts)
        let uel = ConcaveHull::uniform_edge_length(&mp).unwrap();
        let expected_uel = (100.0 / (pts.len() as f64)).sqrt();
        assert!((uel - expected_uel).abs() < 1e-12);

        // Single triangle (3 non-collinear points) works with both allow_holes = false and true
        let tri_mp = make_mp(&gf, &[(0.0, 0.0), (4.0, 0.0), (0.0, 3.0)]);
        for allow_holes in [false, true] {
            for ratio in [0.0, 0.5, 1.0] {
                let h = ConcaveHull::concave_hull_by_length_ratio_with_holes(
                    &tri_mp,
                    ratio,
                    allow_holes,
                )
                .unwrap();
                assert!(IsValidOp::check_valid(&h).unwrap());
                assert!((h.area() - 6.0).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn ring_point_cloud_produces_hole_only_when_allowed() {
        let gf = GeometryFactory::new();
        // Two concentric rings of densely sampled points: r = 10 and r = 12
        let mut pts = Vec::new();
        let n = 40usize;
        for i in 0..n {
            let theta = 2.0 * MATH_PI * (i as f64) / (n as f64);
            pts.push((10.0 * theta.cos(), 10.0 * theta.sin()));
            pts.push((12.0 * theta.cos(), 12.0 * theta.sin()));
        }
        let mp = make_mp(&gf, &pts);

        let no_holes =
            ConcaveHull::concave_hull_by_length_ratio_with_holes(&mp, 0.25, false).unwrap();
        let with_holes =
            ConcaveHull::concave_hull_by_length_ratio_with_holes(&mp, 0.25, true).unwrap();

        assert!(IsValidOp::check_valid(&no_holes).unwrap());
        assert!(IsValidOp::check_valid(&with_holes).unwrap());
        assert_eq!(no_holes.as_polygon().unwrap().num_interior_rings(), 0);
        assert_eq!(with_holes.as_polygon().unwrap().num_interior_rings(), 1);
        assert!(with_holes.area() < no_holes.area() * 0.5);
    }

    #[test]
    fn scales_to_1500_points_deterministically_across_threads() {
        let gf = GeometryFactory::new();
        let mut state: u64 = 0x1234_5678_9ABC_DEF0;
        let mut next_f64 = || -> f64 {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            ((state >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
        };

        // 1,500 points in an annulus (radius 30..100) so concave hull with holes carves center
        let mut pts = Vec::with_capacity(1_500);
        while pts.len() < 1_500 {
            let x = (next_f64() * 2.0 - 1.0) * 100.0;
            let y = (next_f64() * 2.0 - 1.0) * 100.0;
            let r2 = x * x + y * y;
            if (30.0 * 30.0..=100.0 * 100.0).contains(&r2) {
                pts.push((x, y));
            }
        }
        let mp = make_mp(&gf, &pts);

        let run = || {
            let mut h1 =
                ConcaveHull::concave_hull_by_length_ratio_with_holes(&mp, 0.3, false).unwrap();
            h1.normalize();
            let mut h2 =
                ConcaveHull::concave_hull_by_length_ratio_with_holes(&mp, 0.3, true).unwrap();
            h2.normalize();
            assert!(IsValidOp::check_valid(&h1).unwrap());
            assert!(IsValidOp::check_valid(&h2).unwrap());
            assert!(h2.area() < h1.area());
            (
                h1.area().to_bits(),
                h1.num_points(),
                h2.area().to_bits(),
                h2.num_points(),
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
}
