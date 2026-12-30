//! OGC geometry simplicity checking (`geos::operation::valid::IsSimpleOp`) matching GEOS 3.15.1
//! (`include/geos/operation/valid/IsSimpleOp.h` and `src/operation/valid/IsSimpleOp.cpp`).

use std::sync::Arc;

use crate::algorithm::LineIntersector;
use crate::core::fxhash::fx_hash_set;
use crate::core::{
    BoundaryNodeRule, Coord, CoordKey2D, CoordinateSequence, CoordinateXY, GeosError, GeosResult,
};
use crate::geom::{
    Geometry, GeometryCollection, GeometryRef, LinearComponentExtracter, MultiPoint,
    RepeatedPointRemover, SimpleCurve,
};
use crate::noding::{
    BasicSegmentString, ContextData, MCIndexNoder, ReadOnlySegmentIntersector, SegmentString,
};

/// Tests whether a geometry is simple as defined by the OGC SFS specification
/// (`geos::operation::valid::IsSimpleOp`).
///
/// Simplicity rules:
/// - Empty geometries (of any type) are simple.
/// - `Point` geometries are simple.
/// - `MultiPoint` geometries are simple iff every non-empty point is unique in 2D.
/// - `LineString` geometries are simple iff they do not self-intersect at interior points.
/// - `MultiLineString` geometries are simple iff all elements are simple and intersect only at
///   boundary points of both elements (as determined by the [`BoundaryNodeRule`]).
/// - `LinearRing`, `Polygon`, and `MultiPolygon` are simple iff all component rings are simple.
/// - `GeometryCollection` is simple iff all component geometries are simple.
/// - Non-curved `CompoundCurve` (linear sections only) is tested as a linear geometry;
///   all other non-empty curved geometries return [`GeosError::UnsupportedOperation`].
#[derive(Debug, Clone)]
pub struct IsSimpleOp<'a> {
    input_geom: GeometryRef<'a>,
    is_closed_endpoints_in_interior: bool,
    is_find_all_locations: bool,
    is_simple_result: bool,
    non_simple_pts: Vec<CoordinateXY>,
    computed: bool,
}

impl<'a> IsSimpleOp<'a> {
    /// Creates a simplicity checker using the default OGC SFS Mod-2 [`BoundaryNodeRule`].
    #[inline]
    pub const fn new(input_geom: GeometryRef<'a>) -> Self {
        Self::with_boundary_node_rule(input_geom, BoundaryNodeRule::mod2())
    }

    /// Creates a simplicity checker for an owned [`Geometry`] using the default Mod-2 rule.
    #[inline]
    pub const fn from_geometry(input_geom: &'a Geometry) -> Self {
        Self::new(input_geom.as_ref())
    }

    /// Creates a simplicity checker using a custom [`BoundaryNodeRule`].
    #[inline]
    pub const fn with_boundary_node_rule(
        input_geom: GeometryRef<'a>,
        boundary_node_rule: BoundaryNodeRule,
    ) -> Self {
        Self {
            input_geom,
            is_closed_endpoints_in_interior: !boundary_node_rule.is_in_boundary(2),
            is_find_all_locations: false,
            is_simple_result: false,
            non_simple_pts: Vec::new(),
            computed: false,
        }
    }

    /// Creates a simplicity checker for an owned [`Geometry`] using a custom [`BoundaryNodeRule`].
    #[inline]
    pub const fn from_geometry_with_rule(
        input_geom: &'a Geometry,
        boundary_node_rule: BoundaryNodeRule,
    ) -> Self {
        Self::with_boundary_node_rule(input_geom.as_ref(), boundary_node_rule)
    }

    /// Sets whether all non-simple intersection locations should be collected
    /// (`IsSimpleOp::setFindAllLocations`).
    #[inline]
    pub fn set_find_all_locations(&mut self, is_find_all: bool) {
        if self.is_find_all_locations != is_find_all {
            self.is_find_all_locations = is_find_all;
            self.computed = false;
            self.non_simple_pts.clear();
        }
    }

    /// Builder-style configuration for [`Self::set_find_all_locations`].
    #[inline]
    pub const fn with_find_all_locations(mut self, is_find_all: bool) -> Self {
        self.is_find_all_locations = is_find_all;
        self
    }

    /// Returns whether all non-simple locations are being collected.
    #[inline]
    pub const fn is_find_all_locations(&self) -> bool {
        self.is_find_all_locations
    }

    /// Convenience helper testing whether `geom` is simple under the default Mod-2 rule.
    #[inline]
    pub fn check_simple(geom: &Geometry) -> GeosResult<bool> {
        IsSimpleOp::check_simple_ref(geom.as_ref())
    }

    /// Convenience helper testing whether borrowed `geom` is simple under the default Mod-2 rule.
    #[inline]
    pub fn check_simple_ref(geom: GeometryRef<'_>) -> GeosResult<bool> {
        IsSimpleOp::new(geom).is_simple()
    }

    /// Convenience helper testing whether borrowed `geom` is simple under `rule`.
    #[inline]
    pub fn check_simple_with_rule(
        geom: GeometryRef<'_>,
        rule: BoundaryNodeRule,
    ) -> GeosResult<bool> {
        IsSimpleOp::with_boundary_node_rule(geom, rule).is_simple()
    }

    /// Convenience helper returning a single non-simple location (if any) under the default rule.
    #[inline]
    pub fn find_non_simple_location(geom: GeometryRef<'_>) -> GeosResult<Option<CoordinateXY>> {
        IsSimpleOp::new(geom).non_simple_location()
    }

    /// Convenience helper returning non-simple locations under `rule`.
    #[inline]
    pub fn find_non_simple_locations(
        geom: GeometryRef<'_>,
        rule: BoundaryNodeRule,
        find_all: bool,
    ) -> GeosResult<Vec<CoordinateXY>> {
        let mut op =
            IsSimpleOp::with_boundary_node_rule(geom, rule).with_find_all_locations(find_all);
        op.compute()?;
        Ok(op.non_simple_pts)
    }

    /// Tests whether the geometry is simple (`IsSimpleOp::isSimple`).
    pub fn is_simple(&mut self) -> GeosResult<bool> {
        self.compute()?;
        Ok(self.is_simple_result)
    }

    /// Returns a 2D coordinate where the geometry fails to be simple, or `None` if simple
    /// (`IsSimpleOp::getNonSimpleLocation`).
    pub fn non_simple_location(&mut self) -> GeosResult<Option<CoordinateXY>> {
        self.compute()?;
        Ok(self.non_simple_pts.first().copied())
    }

    /// Returns all collected non-simple 2D locations (`IsSimpleOp::getNonSimpleLocations`).
    pub fn non_simple_locations(&mut self) -> GeosResult<&[CoordinateXY]> {
        self.compute()?;
        Ok(&self.non_simple_pts)
    }

    // ------------------------------------------------------------------------
    // Private implementation
    // ------------------------------------------------------------------------

    fn compute(&mut self) -> GeosResult<()> {
        if self.computed || !self.non_simple_pts.is_empty() {
            return Ok(());
        }
        self.is_simple_result = self.compute_simple(self.input_geom)?;
        self.computed = true;
        Ok(())
    }

    fn compute_simple(&mut self, geom: GeometryRef<'_>) -> GeosResult<bool> {
        if geom.is_empty() {
            return Ok(true);
        }

        match geom {
            GeometryRef::Point(_) => Ok(true),
            GeometryRef::MultiPoint(mp) => Ok(self.is_simple_multi_point(mp)),
            GeometryRef::LineString(_) | GeometryRef::MultiLineString(_) => {
                Ok(self.is_simple_linear_geometry(geom))
            }
            GeometryRef::LinearRing(_) | GeometryRef::Polygon(_) | GeometryRef::MultiPolygon(_) => {
                Ok(self.is_simple_polygonal(geom))
            }
            GeometryRef::GeometryCollection(gc) => self.is_simple_geometry_collection(gc),
            GeometryRef::CompoundCurve(cc) => {
                if !cc.has_curved_components() {
                    Ok(self.is_simple_linear_geometry(geom))
                } else {
                    Err(GeosError::unsupported_operation(
                        "Curved types not supported in IsSimpleOp.",
                    ))
                }
            }
            GeometryRef::CircularString(_)
            | GeometryRef::MultiCurve(_)
            | GeometryRef::CurvePolygon(_)
            | GeometryRef::MultiSurface(_) => Err(GeosError::unsupported_operation(
                "Curved types not supported in IsSimpleOp.",
            )),
        }
    }

    fn is_simple_multi_point(&mut self, mp: &MultiPoint) -> bool {
        if mp.is_empty() {
            return true;
        }
        let mut is_simple = true;
        let mut points = fx_hash_set::<CoordKey2D>();

        for pt in mp.geometries() {
            if pt.is_empty() {
                continue;
            }
            let p = pt.coordinates_ro().get_xy(0);
            // Match C++ CoordinateXY::operator== semantics: NaN never equals another NaN.
            if p.x.is_nan() || p.y.is_nan() {
                continue;
            }
            let key = CoordKey2D::from_coord(&p);
            if points.contains(&key) {
                self.non_simple_pts.push(p);
                is_simple = false;
                if !self.is_find_all_locations {
                    break;
                }
            } else {
                points.insert(key);
            }
        }
        is_simple
    }

    fn is_simple_polygonal(&mut self, geom: GeometryRef<'_>) -> bool {
        let mut is_simple = true;
        let rings = LinearComponentExtracter::extract(geom);

        for ring in rings {
            if !self.is_simple_linear_geometry(GeometryRef::LineString(ring)) {
                is_simple = false;
                if !self.is_find_all_locations {
                    break;
                }
            }
        }
        is_simple
    }

    fn is_simple_geometry_collection(&mut self, gc: &GeometryCollection) -> GeosResult<bool> {
        let mut is_simple = true;
        for comp in gc.geometries() {
            if !self.compute_simple(comp.as_ref())? {
                is_simple = false;
                if !self.is_find_all_locations {
                    break;
                }
            }
        }
        Ok(is_simple)
    }

    fn is_simple_linear_geometry(&mut self, geom: GeometryRef<'_>) -> bool {
        if geom.is_empty() {
            return true;
        }

        let no_repeated_seqs = Self::remove_repeated_pts(geom);
        let seg_strings = Self::create_segment_strings(no_repeated_seqs);

        let mut seg_int = NonSimpleIntersectionFinder::new(
            self.is_closed_endpoints_in_interior,
            self.is_find_all_locations,
            &mut self.non_simple_pts,
        );
        let mut noder = MCIndexNoder::new();
        noder.compute_nodes_readonly(&seg_strings, &mut seg_int);

        !seg_int.has_intersection()
    }

    fn remove_repeated_pts(geom: GeometryRef<'_>) -> Vec<Arc<CoordinateSequence>> {
        let mut coordseqs = Vec::new();
        let mut push_seq = |pts: &Arc<CoordinateSequence>| {
            if pts.has_repeated_points() {
                coordseqs.push(Arc::new(RepeatedPointRemover::remove_repeated_points_seq(
                    pts, 0.0,
                )));
            } else {
                coordseqs.push(Arc::clone(pts));
            }
        };

        match geom {
            GeometryRef::LineString(ls) => push_seq(ls.shared_coordinates()),
            GeometryRef::LinearRing(lr) => push_seq(lr.shared_coordinates()),
            GeometryRef::MultiLineString(mls) => {
                for ls in mls.geometries() {
                    push_seq(ls.shared_coordinates());
                }
            }
            GeometryRef::CompoundCurve(cc) => {
                for curve in cc.curves() {
                    match curve {
                        SimpleCurve::LineString(ls) => push_seq(ls.shared_coordinates()),
                        SimpleCurve::LinearRing(lr) => push_seq(lr.shared_coordinates()),
                        SimpleCurve::CircularString(_) => {}
                    }
                }
            }
            _ => {}
        }
        coordseqs
    }

    fn create_segment_strings(seqs: Vec<Arc<CoordinateSequence>>) -> Vec<BasicSegmentString> {
        seqs.into_iter()
            .map(|seq| BasicSegmentString::new(seq, ContextData::None))
            .collect()
    }
}

// ============================================================================
// NonSimpleIntersectionFinder
// ============================================================================

struct NonSimpleIntersectionFinder<'a> {
    is_closed_endpoints_in_interior: bool,
    is_find_all: bool,
    intersection_pts: &'a mut Vec<CoordinateXY>,
    li: LineIntersector,
}

impl<'a> NonSimpleIntersectionFinder<'a> {
    fn new(
        is_closed_endpoints_in_interior: bool,
        is_find_all: bool,
        intersection_pts: &'a mut Vec<CoordinateXY>,
    ) -> Self {
        Self {
            is_closed_endpoints_in_interior,
            is_find_all,
            intersection_pts,
            li: LineIntersector::new(),
        }
    }

    #[inline]
    fn has_intersection(&self) -> bool {
        !self.intersection_pts.is_empty()
    }

    #[allow(clippy::too_many_arguments)]
    fn find_intersection(
        &mut self,
        ss0: &dyn SegmentString,
        seg_index0: usize,
        ss1: &dyn SegmentString,
        seg_index1: usize,
        is_same_seg_string: bool,
        p00: &CoordinateXY,
        p01: &CoordinateXY,
        p10: &CoordinateXY,
        p11: &CoordinateXY,
    ) -> bool {
        self.li.compute_intersection(p00, p01, p10, p11);
        if !self.li.has_intersection() {
            return false;
        }

        // Check for an intersection in the interior of a segment.
        if self.li.is_interior_intersection() {
            return true;
        }

        // Check for equal segments (which produce two intersection points).
        // These intersect in interior points as well, so are non-simple.
        if self.li.get_intersection_num() >= 2 {
            return true;
        }

        // Following tests assume non-adjacent segments.
        let seg_index_diff = seg_index0.abs_diff(seg_index1);
        if is_same_seg_string && seg_index_diff <= 1 {
            return false;
        }

        // Now there is a single intersection point which is a vertex in each segment string.
        // Classify them as endpoints or interior vertices.
        let is_intersection_endpt0 = Self::is_intersection_endpoint(ss0, seg_index0, &self.li, 0);
        let is_intersection_endpt1 = Self::is_intersection_endpoint(ss1, seg_index1, &self.li, 1);

        if !(is_intersection_endpt0 && is_intersection_endpt1) {
            return true;
        }

        // Both intersection vertices are endpoints. Check whether one or both are interior
        // due to being the endpoint of a closed ring (applies only across distinct lines).
        if self.is_closed_endpoints_in_interior && !is_same_seg_string {
            return ss0.is_closed() || ss1.is_closed();
        }
        false
    }

    fn is_intersection_endpoint(
        ss: &dyn SegmentString,
        ss_index: usize,
        line_inter: &LineIntersector,
        li_segment_index: usize,
    ) -> bool {
        let vertex_index = Self::intersection_vertex_index(line_inter, li_segment_index);
        if vertex_index == 0 {
            ss_index == 0
        } else {
            ss_index + 2 == ss.size()
        }
    }

    fn intersection_vertex_index(line_inter: &LineIntersector, segment_index: usize) -> usize {
        let int_pt = line_inter.get_intersection(0);
        let end_pt0 = line_inter
            .get_endpoint(segment_index, 0)
            .expect("LineIntersector endpoints populated after compute_intersection");
        if int_pt.equals_2d(&end_pt0) {
            0
        } else {
            1
        }
    }
}

impl ReadOnlySegmentIntersector for NonSimpleIntersectionFinder<'_> {
    fn process_segment_pair(
        &mut self,
        ss0: &dyn SegmentString,
        seg_index0: usize,
        ss1: &dyn SegmentString,
        seg_index1: usize,
        same_string: bool,
    ) {
        // Don't test a segment with itself.
        if same_string && seg_index0 == seg_index1 {
            return;
        }

        let p00 = ss0.coordinate_xy(seg_index0);
        let p01 = ss0.coordinate_xy(seg_index0 + 1);
        let p10 = ss1.coordinate_xy(seg_index1);
        let p11 = ss1.coordinate_xy(seg_index1 + 1);

        let has_int = self.find_intersection(
            ss0,
            seg_index0,
            ss1,
            seg_index1,
            same_string,
            &p00,
            &p01,
            &p10,
            &p11,
        );

        if has_int {
            let int_pt = self.li.get_intersection(0).to_xy();
            // Deduplicate reported non-simple points.
            if self.intersection_pts.iter().any(|pt| int_pt.equals_2d(pt)) {
                return;
            }
            self.intersection_pts.push(int_pt);
        }
    }

    #[inline]
    fn is_done(&self) -> bool {
        if self.is_find_all {
            false
        } else {
            !self.intersection_pts.is_empty()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::{Curve, GeometryFactory, LineString, LinearRing, Polygon};

    fn make_seq(pts: &[(f64, f64)]) -> CoordinateSequence {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        CoordinateSequence::from_xy(&coords)
    }

    fn make_line(gf: &GeometryFactory, pts: &[(f64, f64)]) -> LineString {
        gf.create_line_string(make_seq(pts)).unwrap()
    }

    fn make_ring(gf: &GeometryFactory, pts: &[(f64, f64)]) -> LinearRing {
        gf.create_linear_ring(make_seq(pts)).unwrap()
    }

    fn make_poly(gf: &GeometryFactory, shell: &[(f64, f64)], holes: &[&[(f64, f64)]]) -> Polygon {
        let shell_ring = make_ring(gf, shell);
        let hole_rings = holes.iter().map(|h| make_ring(gf, h)).collect();
        gf.create_polygon(shell_ring, hole_rings).unwrap()
    }

    #[test]
    fn empty_and_point_and_multipoint_simplicity() {
        let gf = GeometryFactory::new();

        // Empty geometries (including empty curved types) are simple
        for g in [
            Geometry::from(gf.create_empty_point(false, false)),
            Geometry::from(gf.create_empty_line_string(false, false)),
            Geometry::from(gf.create_empty_polygon(false, false)),
            Geometry::from(gf.create_empty_circular_string(false, false)),
            Geometry::from(gf.create_empty_compound_curve()),
            Geometry::from(gf.create_empty_curve_polygon(false, false)),
        ] {
            assert!(IsSimpleOp::check_simple(&g).unwrap());
            assert_eq!(
                IsSimpleOp::find_non_simple_location(g.as_ref()).unwrap(),
                None
            );
        }

        // Point is always simple
        let pt = gf.create_point_xy(CoordinateXY::new(1.0, 2.0));
        assert!(IsSimpleOp::check_simple_ref(GeometryRef::Point(&pt)).unwrap());

        // MultiPoint without duplicates is simple
        let mp_ok = gf.create_multi_point(vec![
            gf.create_point_xy(CoordinateXY::new(0.0, 0.0)),
            gf.create_point_xy(CoordinateXY::new(1.0, 1.0)),
            gf.create_empty_point(false, false),
        ]);
        assert!(IsSimpleOp::check_simple_ref(GeometryRef::MultiPoint(&mp_ok)).unwrap());

        // MultiPoint with duplicates: single location vs findAllLocations
        let mp_dup = gf.create_multi_point(vec![
            gf.create_point_xy(CoordinateXY::new(1.0, 1.0)),
            gf.create_point_xy(CoordinateXY::new(2.0, 2.0)),
            gf.create_point_xy(CoordinateXY::new(1.0, 1.0)),
            gf.create_point_xy(CoordinateXY::new(2.0, 2.0)),
        ]);
        let mut op_one = IsSimpleOp::new(GeometryRef::MultiPoint(&mp_dup));
        assert!(!op_one.is_simple().unwrap());
        assert_eq!(
            op_one.non_simple_location().unwrap(),
            Some(CoordinateXY::new(1.0, 1.0))
        );
        assert_eq!(op_one.non_simple_locations().unwrap().len(), 1);

        let mut op_all =
            IsSimpleOp::new(GeometryRef::MultiPoint(&mp_dup)).with_find_all_locations(true);
        assert!(!op_all.is_simple().unwrap());
        assert_eq!(
            op_all.non_simple_locations().unwrap(),
            &[CoordinateXY::new(1.0, 1.0), CoordinateXY::new(2.0, 2.0)]
        );
    }

    #[test]
    fn line_string_simplicity_and_find_all_locations() {
        let gf = GeometryFactory::new();

        // Simple open line and simple closed ring
        let open = make_line(&gf, &[(0.0, 0.0), (5.0, 0.0), (5.0, 5.0)]);
        assert!(IsSimpleOp::check_simple_ref(GeometryRef::LineString(&open)).unwrap());

        let ring_line = make_line(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
        );
        assert!(IsSimpleOp::check_simple_ref(GeometryRef::LineString(&ring_line)).unwrap());

        // Repeated consecutive points do not make a line non-simple
        let rep = make_line(&gf, &[(0.0, 0.0), (0.0, 0.0), (5.0, 0.0), (5.0, 0.0)]);
        assert!(IsSimpleOp::check_simple_ref(GeometryRef::LineString(&rep)).unwrap());

        // Self-crossing "bowtie" line -> non-simple at (5, 5)
        let cross = make_line(&gf, &[(0.0, 0.0), (10.0, 10.0), (10.0, 0.0), (0.0, 10.0)]);
        let mut op = IsSimpleOp::new(GeometryRef::LineString(&cross));
        assert!(!op.is_simple().unwrap());
        assert_eq!(
            op.non_simple_location().unwrap(),
            Some(CoordinateXY::new(5.0, 5.0))
        );

        // Lollipop ("6"-shape): touches its start vertex in the interior -> non-simple at (0, 0)
        let lollipop = make_line(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
                (-5.0, 0.0),
            ],
        );
        assert_eq!(
            IsSimpleOp::find_non_simple_location(GeometryRef::LineString(&lollipop)).unwrap(),
            Some(CoordinateXY::new(0.0, 0.0))
        );

        // Backtracking collinear segment -> non-simple
        let backtrack = make_line(&gf, &[(0.0, 0.0), (10.0, 0.0), (5.0, 0.0)]);
        assert!(!IsSimpleOp::check_simple_ref(GeometryRef::LineString(&backtrack)).unwrap());

        // MultiLineString with two crossing points -> find_all=false returns 1, find_all=true returns 2
        let two_crossings = gf.create_multi_line_string(vec![
            make_line(&gf, &[(0.0, 5.0), (20.0, 5.0)]),
            make_line(&gf, &[(5.0, 0.0), (5.0, 10.0)]),
            make_line(&gf, &[(15.0, 0.0), (15.0, 10.0)]),
        ]);
        let locs_one = IsSimpleOp::find_non_simple_locations(
            GeometryRef::MultiLineString(&two_crossings),
            BoundaryNodeRule::mod2(),
            false,
        )
        .unwrap();
        assert_eq!(locs_one.len(), 1);

        let mut locs_all = IsSimpleOp::find_non_simple_locations(
            GeometryRef::MultiLineString(&two_crossings),
            BoundaryNodeRule::mod2(),
            true,
        )
        .unwrap();
        locs_all.sort_unstable_by(|a, b| a.x.total_cmp(&b.x).then_with(|| a.y.total_cmp(&b.y)));
        assert_eq!(
            locs_all,
            vec![CoordinateXY::new(5.0, 5.0), CoordinateXY::new(15.0, 5.0)]
        );
    }

    #[test]
    fn boundary_node_rules_on_ring_and_line_touching_at_endpoint() {
        let gf = GeometryFactory::new();

        // Closed ring + open line touching at ring's start/end vertex (0, 0)
        let mls = gf.create_multi_line_string(vec![
            make_line(
                &gf,
                &[
                    (0.0, 0.0),
                    (10.0, 0.0),
                    (10.0, 10.0),
                    (0.0, 10.0),
                    (0.0, 0.0),
                ],
            ),
            make_line(&gf, &[(0.0, 0.0), (-5.0, -5.0)]),
        ]);

        // Mod2 & MonoValentEndPoint: boundary_count=2 is NOT in boundary -> closed endpoints in interior -> NON-SIMPLE
        assert!(!IsSimpleOp::check_simple_with_rule(
            GeometryRef::MultiLineString(&mls),
            BoundaryNodeRule::mod2()
        )
        .unwrap());
        assert_eq!(
            IsSimpleOp::find_non_simple_location(GeometryRef::MultiLineString(&mls)).unwrap(),
            Some(CoordinateXY::new(0.0, 0.0))
        );
        assert!(!IsSimpleOp::check_simple_with_rule(
            GeometryRef::MultiLineString(&mls),
            BoundaryNodeRule::monovalent_end_point()
        )
        .unwrap());

        // EndPoint & MultiValentEndPoint: boundary_count=2 IS in boundary -> SIMPLE
        assert!(IsSimpleOp::check_simple_with_rule(
            GeometryRef::MultiLineString(&mls),
            BoundaryNodeRule::end_point()
        )
        .unwrap());
        assert!(IsSimpleOp::check_simple_with_rule(
            GeometryRef::MultiLineString(&mls),
            BoundaryNodeRule::multivalent_end_point()
        )
        .unwrap());

        // Open lines touching only at their endpoints are simple under ALL 4 rules
        let open_touch = gf.create_multi_line_string(vec![
            make_line(&gf, &[(0.0, 0.0), (5.0, 0.0)]),
            make_line(&gf, &[(5.0, 0.0), (5.0, 5.0)]),
        ]);
        for rule in [
            BoundaryNodeRule::Mod2,
            BoundaryNodeRule::EndPoint,
            BoundaryNodeRule::MultiValentEndPoint,
            BoundaryNodeRule::MonoValentEndPoint,
        ] {
            assert!(IsSimpleOp::check_simple_with_rule(
                GeometryRef::MultiLineString(&open_touch),
                rule
            )
            .unwrap());
        }

        // Two equal segments in a MultiLineString -> NON-SIMPLE
        let equal_segs = gf.create_multi_line_string(vec![
            make_line(&gf, &[(0.0, 0.0), (5.0, 0.0)]),
            make_line(&gf, &[(0.0, 0.0), (5.0, 0.0)]),
        ]);
        assert!(!IsSimpleOp::check_simple_ref(GeometryRef::MultiLineString(&equal_segs)).unwrap());
    }

    #[test]
    fn polygonal_geometry_collection_and_compound_curve_simplicity() {
        let gf = GeometryFactory::new();

        // Polygon with simple shell and self-intersecting hole
        let poly_bad_hole = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (20.0, 0.0),
                (20.0, 20.0),
                (0.0, 20.0),
                (0.0, 0.0),
            ],
            &[&[(2.0, 2.0), (8.0, 8.0), (8.0, 2.0), (2.0, 8.0), (2.0, 2.0)]],
        );
        let mut op_poly = IsSimpleOp::new(GeometryRef::Polygon(&poly_bad_hole));
        assert!(!op_poly.is_simple().unwrap());
        assert_eq!(
            op_poly.non_simple_location().unwrap(),
            Some(CoordinateXY::new(5.0, 5.0))
        );

        // GeometryCollection combining non-simple MultiPoint and non-simple LineString
        let gc = gf.create_geometry_collection(vec![
            gf.create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(1.0, 1.0)),
                gf.create_point_xy(CoordinateXY::new(1.0, 1.0)),
            ])
            .into(),
            make_line(&gf, &[(0.0, 0.0), (10.0, 10.0), (10.0, 0.0), (0.0, 10.0)]).into(),
        ]);
        let mut op_gc =
            IsSimpleOp::new(GeometryRef::GeometryCollection(&gc)).with_find_all_locations(true);
        assert!(!op_gc.is_simple().unwrap());
        assert_eq!(
            op_gc.non_simple_locations().unwrap(),
            &[CoordinateXY::new(1.0, 1.0), CoordinateXY::new(5.0, 5.0)]
        );

        // Linear-only CompoundCurve is supported
        let cc_simple = gf
            .create_compound_curve(vec![
                SimpleCurve::LineString(make_line(&gf, &[(0.0, 0.0), (5.0, 0.0)])),
                SimpleCurve::LineString(make_line(&gf, &[(5.0, 0.0), (5.0, 5.0)])),
            ])
            .unwrap();
        assert!(IsSimpleOp::check_simple_ref(GeometryRef::CompoundCurve(&cc_simple)).unwrap());

        let cc_cross = gf
            .create_compound_curve(vec![
                SimpleCurve::LineString(make_line(&gf, &[(0.0, 0.0), (10.0, 10.0)])),
                SimpleCurve::LineString(make_line(&gf, &[(10.0, 10.0), (10.0, 0.0), (0.0, 10.0)])),
            ])
            .unwrap();
        assert_eq!(
            IsSimpleOp::find_non_simple_location(GeometryRef::CompoundCurve(&cc_cross)).unwrap(),
            Some(CoordinateXY::new(5.0, 5.0))
        );

        // Curved CompoundCurve and CircularString / MultiCurve return UnsupportedOperation
        let cs = gf
            .create_circular_string(make_seq(&[(0.0, 0.0), (1.0, 1.0), (2.0, 0.0)]))
            .unwrap();
        let cc_curved = gf
            .create_compound_curve(vec![SimpleCurve::CircularString(cs.clone())])
            .unwrap();
        let mc = gf.create_multi_curve(vec![Curve::CircularString(cs.clone())]);

        for g in [
            Geometry::from(cs),
            Geometry::from(cc_curved),
            Geometry::from(mc),
        ] {
            let err = IsSimpleOp::check_simple(&g).unwrap_err();
            assert!(matches!(err, GeosError::UnsupportedOperation(_)));
        }
    }
}
