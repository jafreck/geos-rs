//! Next-generation DE-9IM spatial relationship engine (`geos::operation::relateng::RelateNG`)
//! matching GEOS 3.15.1 (`include/geos/operation/relateng/RelateNG.h` and
//! `src/operation/relateng/RelateNG.cpp`).

use crate::core::{
    BoundaryNodeRule, CoordinateXY, Dimension, Envelope, GeosError, GeosResult, IntersectionMatrix,
    Location,
};
use crate::geom::{Geometry, GeometryLister, GeometryRef, LinearRing};
use crate::noding::MCIndexSegmentSetMutualIntersector;

use super::geometry::{
    DynTopologyGeometry, OwnedRelateGeometryCache, RelateGeometry, RelateSegmentString,
};
use super::intersector::{EdgeSegmentIntersector, EdgeSetIntersector};
use super::node::NodeSections;
use super::predicate::{RelatePredicate, TopologyPredicate};
use super::topology_computer::TopologyComputer;
use super::{GEOM_A, GEOM_B};

/// Owned, `'static` cache of a prepared [`RelateNG`] instance's spatial indexes.
#[derive(Debug, Clone)]
pub(crate) struct OwnedRelateNGCache {
    geom_a: OwnedRelateGeometryCache,
    edge_mutual_int: Option<MCIndexSegmentSetMutualIntersector<RelateSegmentString>>,
}

/// Next-generation DE-9IM spatial relationship evaluator (`geos::operation::relateng::RelateNG`).
///
/// Supports:
/// - short-circuited evaluation of standard and custom DE-9IM predicates;
/// - prepared mode ([`RelateNG::prepare`] / [`RelateNG::prepare_with_rule`]) reusing cached
///   point-in-area and monotone-chain spatial indexes across repeated queries against geometry A;
/// - union semantics for mixed-dimension and overlapping-polygon `GeometryCollection`s;
/// - zero-length `LineString`s treated as topologically identical to `Point`s;
/// - all four [`BoundaryNodeRule`] variants.
#[derive(Debug, Clone)]
pub struct RelateNG<'a> {
    boundary_node_rule: BoundaryNodeRule,
    geom_a: RelateGeometry<'a>,
    edge_mutual_int: Option<MCIndexSegmentSetMutualIntersector<RelateSegmentString>>,
}

impl<'a> RelateNG<'a> {
    // ------------------------------------------------------------------------
    // Constructors / Prepared factory
    // ------------------------------------------------------------------------

    fn new_unprepared(input_a: GeometryRef<'a>, bn_rule: BoundaryNodeRule) -> Self {
        Self {
            boundary_node_rule: bn_rule,
            geom_a: RelateGeometry::with_options(input_a, false, bn_rule),
            edge_mutual_int: None,
        }
    }

    /// Creates a prepared `RelateNG` instance for `a` using the default Mod-2
    /// [`BoundaryNodeRule`] (`RelateNG::prepare`).
    #[inline]
    pub fn prepare(a: &'a Geometry) -> Self {
        Self::prepare_with_rule(a, BoundaryNodeRule::mod2())
    }

    /// Creates a prepared `RelateNG` instance for `a` using `bn_rule`
    /// (`RelateNG::prepare`).
    #[inline]
    pub fn prepare_with_rule(a: &'a Geometry, bn_rule: BoundaryNodeRule) -> Self {
        Self::prepare_ref(a.as_ref(), bn_rule)
    }

    /// Creates a prepared `RelateNG` instance from a borrowed [`GeometryRef`].
    #[inline]
    pub fn prepare_ref(a: GeometryRef<'a>, bn_rule: BoundaryNodeRule) -> Self {
        Self {
            boundary_node_rule: bn_rule,
            geom_a: RelateGeometry::with_options(a, true, bn_rule),
            edge_mutual_int: None,
        }
    }

    /// Moves all cached prepared indexes out of `self` in O(1).
    pub(crate) fn into_owned_cache(self) -> OwnedRelateNGCache {
        OwnedRelateNGCache {
            geom_a: self.geom_a.into_owned_cache(),
            edge_mutual_int: self.edge_mutual_int,
        }
    }

    /// Clones all cached prepared indexes out of `self`.
    pub(crate) fn to_owned_cache(&self) -> OwnedRelateNGCache {
        OwnedRelateNGCache {
            geom_a: self.geom_a.to_owned_cache(),
            edge_mutual_int: self.edge_mutual_int.clone(),
        }
    }

    /// Reconstructs a prepared `RelateNG` from a persisted [`OwnedRelateNGCache`].
    pub(crate) fn from_owned_cache(
        a: GeometryRef<'a>,
        bn_rule: BoundaryNodeRule,
        cache: OwnedRelateNGCache,
    ) -> Self {
        Self {
            boundary_node_rule: bn_rule,
            geom_a: RelateGeometry::from_owned_cache(a, true, bn_rule, cache.geom_a),
            edge_mutual_int: cache.edge_mutual_int,
        }
    }

    /// Returns the active [`BoundaryNodeRule`].
    #[inline]
    pub const fn boundary_node_rule(&self) -> BoundaryNodeRule {
        self.boundary_node_rule
    }

    /// Returns the borrowed base geometry A.
    #[inline]
    pub const fn geometry_a(&self) -> GeometryRef<'a> {
        self.geom_a.geometry()
    }

    // ------------------------------------------------------------------------
    // Static one-shot API
    // ------------------------------------------------------------------------

    /// Tests whether geometries `a` and `b` satisfy `pred` using the Mod-2 boundary rule.
    #[inline]
    pub fn relate_predicate(
        a: &Geometry,
        b: &Geometry,
        pred: &mut (impl TopologyPredicate + ?Sized),
    ) -> GeosResult<bool> {
        Self::relate_predicate_with_rule(a, b, pred, BoundaryNodeRule::mod2())
    }

    /// Tests whether geometries `a` and `b` satisfy `pred` under `bn_rule`.
    #[inline]
    pub fn relate_predicate_with_rule(
        a: &Geometry,
        b: &Geometry,
        pred: &mut (impl TopologyPredicate + ?Sized),
        bn_rule: BoundaryNodeRule,
    ) -> GeosResult<bool> {
        Self::relate_predicate_with_rule_ref(a.as_ref(), b.as_ref(), pred, bn_rule)
    }

    /// Zero-copy [`GeometryRef`] variant of [`Self::relate_predicate_with_rule`].
    #[inline]
    pub fn relate_predicate_with_rule_ref(
        a: GeometryRef<'_>,
        b: GeometryRef<'_>,
        pred: &mut (impl TopologyPredicate + ?Sized),
        bn_rule: BoundaryNodeRule,
    ) -> GeosResult<bool> {
        let mut rng = RelateNG::new_unprepared(a, bn_rule);
        rng.evaluate_ref(b, pred)
    }

    /// Zero-copy [`GeometryRef`] variant of [`Self::relate_predicate`].
    #[inline]
    pub fn relate_predicate_ref(
        a: GeometryRef<'_>,
        b: GeometryRef<'_>,
        pred: &mut (impl TopologyPredicate + ?Sized),
    ) -> GeosResult<bool> {
        Self::relate_predicate_with_rule_ref(a, b, pred, BoundaryNodeRule::mod2())
    }

    /// Tests whether the DE-9IM relationship between `a` and `b` matches `im_pattern`
    /// under the Mod-2 boundary rule.
    #[inline]
    pub fn relate_pattern(a: &Geometry, b: &Geometry, im_pattern: &str) -> GeosResult<bool> {
        Self::relate_pattern_with_rule(a, b, im_pattern, BoundaryNodeRule::mod2())
    }

    /// Tests whether the DE-9IM relationship between `a` and `b` matches `im_pattern`
    /// under `bn_rule`.
    #[inline]
    pub fn relate_pattern_with_rule(
        a: &Geometry,
        b: &Geometry,
        im_pattern: &str,
        bn_rule: BoundaryNodeRule,
    ) -> GeosResult<bool> {
        Self::relate_pattern_with_rule_ref(a.as_ref(), b.as_ref(), im_pattern, bn_rule)
    }

    /// Zero-copy [`GeometryRef`] variant of [`Self::relate_pattern_with_rule`].
    #[inline]
    pub fn relate_pattern_with_rule_ref(
        a: GeometryRef<'_>,
        b: GeometryRef<'_>,
        im_pattern: &str,
        bn_rule: BoundaryNodeRule,
    ) -> GeosResult<bool> {
        let mut rng = RelateNG::new_unprepared(a, bn_rule);
        rng.evaluate_pattern_ref(b, im_pattern)
    }

    /// Computes the full DE-9IM [`IntersectionMatrix`] for `a` and `b` under the Mod-2 rule.
    #[inline]
    pub fn relate(a: &Geometry, b: &Geometry) -> GeosResult<IntersectionMatrix> {
        Self::relate_with_rule(a, b, BoundaryNodeRule::mod2())
    }

    /// Computes the full DE-9IM [`IntersectionMatrix`] for `a` and `b` under `bn_rule`.
    #[inline]
    pub fn relate_with_rule(
        a: &Geometry,
        b: &Geometry,
        bn_rule: BoundaryNodeRule,
    ) -> GeosResult<IntersectionMatrix> {
        Self::relate_with_rule_ref(a.as_ref(), b.as_ref(), bn_rule)
    }

    /// Zero-copy [`GeometryRef`] variant of [`Self::relate_with_rule`].
    #[inline]
    pub fn relate_with_rule_ref(
        a: GeometryRef<'_>,
        b: GeometryRef<'_>,
        bn_rule: BoundaryNodeRule,
    ) -> GeosResult<IntersectionMatrix> {
        let mut rng = RelateNG::new_unprepared(a, bn_rule);
        rng.evaluate_matrix_ref(b)
    }

    /// Tests `intersects(a, b)`.
    #[inline]
    pub fn intersects(a: &Geometry, b: &Geometry) -> GeosResult<bool> {
        let mut pred = RelatePredicate::intersects();
        Self::relate_predicate(a, b, &mut pred)
    }

    /// Tests `crosses(a, b)`.
    #[inline]
    pub fn crosses(a: &Geometry, b: &Geometry) -> GeosResult<bool> {
        let mut pred = RelatePredicate::crosses();
        Self::relate_predicate(a, b, &mut pred)
    }

    /// Tests `disjoint(a, b)`.
    #[inline]
    pub fn disjoint(a: &Geometry, b: &Geometry) -> GeosResult<bool> {
        let mut pred = RelatePredicate::disjoint();
        Self::relate_predicate(a, b, &mut pred)
    }

    /// Tests `touches(a, b)`.
    #[inline]
    pub fn touches(a: &Geometry, b: &Geometry) -> GeosResult<bool> {
        let mut pred = RelatePredicate::touches();
        Self::relate_predicate(a, b, &mut pred)
    }

    /// Tests `within(a, b)`.
    #[inline]
    pub fn within(a: &Geometry, b: &Geometry) -> GeosResult<bool> {
        let mut pred = RelatePredicate::within();
        Self::relate_predicate(a, b, &mut pred)
    }

    /// Tests `contains(a, b)`.
    #[inline]
    pub fn contains(a: &Geometry, b: &Geometry) -> GeosResult<bool> {
        let mut pred = RelatePredicate::contains();
        Self::relate_predicate(a, b, &mut pred)
    }

    /// Tests `overlaps(a, b)`.
    #[inline]
    pub fn overlaps(a: &Geometry, b: &Geometry) -> GeosResult<bool> {
        let mut pred = RelatePredicate::overlaps();
        Self::relate_predicate(a, b, &mut pred)
    }

    /// Tests `covers(a, b)`.
    #[inline]
    pub fn covers(a: &Geometry, b: &Geometry) -> GeosResult<bool> {
        let mut pred = RelatePredicate::covers();
        Self::relate_predicate(a, b, &mut pred)
    }

    /// Tests `coveredBy(a, b)`.
    #[inline]
    pub fn covered_by(a: &Geometry, b: &Geometry) -> GeosResult<bool> {
        let mut pred = RelatePredicate::covered_by();
        Self::relate_predicate(a, b, &mut pred)
    }

    /// Tests `equalsTopo(a, b)`.
    #[inline]
    pub fn equals_topo(a: &Geometry, b: &Geometry) -> GeosResult<bool> {
        let mut pred = RelatePredicate::equals_topo();
        Self::relate_predicate(a, b, &mut pred)
    }

    // ------------------------------------------------------------------------
    // Instance / Prepared evaluation API
    // ------------------------------------------------------------------------

    /// Computes the full DE-9IM [`IntersectionMatrix`] against `b` (`RelateNG::evaluate(b)`).
    #[inline]
    pub fn evaluate_matrix(&mut self, b: &Geometry) -> GeosResult<IntersectionMatrix> {
        self.evaluate_matrix_ref(b.as_ref())
    }

    /// Computes the full DE-9IM [`IntersectionMatrix`] against borrowed `b`.
    pub fn evaluate_matrix_ref(&mut self, b: GeometryRef<'_>) -> GeosResult<IntersectionMatrix> {
        let mut rel = RelatePredicate::relate_matrix();
        self.evaluate_ref(b, &mut rel)?;
        Ok(rel.get_im())
    }

    /// Tests whether the relationship against `b` matches `im_pattern`.
    #[inline]
    pub fn evaluate_pattern(&mut self, b: &Geometry, im_pattern: &str) -> GeosResult<bool> {
        self.evaluate_pattern_ref(b.as_ref(), im_pattern)
    }

    /// Tests whether the relationship against borrowed `b` matches `im_pattern`.
    pub fn evaluate_pattern_ref(
        &mut self,
        b: GeometryRef<'_>,
        im_pattern: &str,
    ) -> GeosResult<bool> {
        let mut pred = RelatePredicate::matches(im_pattern)?;
        self.evaluate_ref(b, &mut pred)
    }

    /// Evaluates an arbitrary [`TopologyPredicate`] against `b`.
    #[inline]
    pub fn evaluate(
        &mut self,
        b: &Geometry,
        predicate: &mut (impl TopologyPredicate + ?Sized),
    ) -> GeosResult<bool> {
        self.evaluate_ref(b.as_ref(), predicate)
    }

    /// Evaluates an arbitrary [`TopologyPredicate`] against borrowed `b`
    /// (`RelateNG::evaluate(const Geometry*, TopologyPredicate&)`).
    pub fn evaluate_ref<P: TopologyPredicate + ?Sized>(
        &mut self,
        b: GeometryRef<'_>,
        predicate: &mut P,
    ) -> GeosResult<bool> {
        // Fast envelope checks
        if !self.has_required_envelope_interaction(b, predicate) {
            return Ok(false);
        }

        if self.geom_a.geometry().has_curved_types() || b.has_curved_types() {
            return Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            ));
        }

        let mut geom_b = RelateGeometry::with_rule(b, self.boundary_node_rule);

        let dim_a = self.geom_a.get_dimension_real();
        let dim_b = geom_b.get_dimension_real();

        // Check if predicate is determined by dimension or envelope
        predicate.init_dims(dim_a, dim_b);
        if predicate.is_known() {
            return Ok(Self::finish_value(predicate));
        }

        predicate.init_envelopes(self.geom_a.envelope(), geom_b.envelope());
        if predicate.is_known() {
            return Ok(Self::finish_value(predicate));
        }

        let mut topo_computer = {
            let mut ga = DynTopologyGeometry(&mut self.geom_a);
            let mut gb = DynTopologyGeometry(&mut geom_b);
            TopologyComputer::<P, NodeSections>::new(predicate, &mut ga, &mut gb)
        };

        // Optimized P/P evaluation
        if dim_a == Dimension::P && dim_b == Dimension::P {
            self.compute_pp(&mut geom_b, &mut topo_computer);
            topo_computer.finish();
            return Ok(topo_computer.get_result());
        }

        // Test points against (potentially) indexed geometry A first
        Self::compute_at_points(&mut geom_b, GEOM_B, &mut self.geom_a, &mut topo_computer)?;
        if topo_computer.is_result_known() {
            return Ok(topo_computer.get_result());
        }
        Self::compute_at_points(&mut self.geom_a, GEOM_A, &mut geom_b, &mut topo_computer)?;
        if topo_computer.is_result_known() {
            return Ok(topo_computer.get_result());
        }

        if self.geom_a.has_edges() && geom_b.has_edges() {
            self.compute_at_edges(&mut geom_b, &mut topo_computer);
        }

        // After all processing, set remaining unknown values in IM
        topo_computer.finish();
        Ok(topo_computer.get_result())
    }

    /// Evaluates `intersects(self, b)`.
    #[inline]
    pub fn eval_intersects(&mut self, b: &Geometry) -> GeosResult<bool> {
        let mut pred = RelatePredicate::intersects();
        self.evaluate(b, &mut pred)
    }

    /// Evaluates `crosses(self, b)`.
    #[inline]
    pub fn eval_crosses(&mut self, b: &Geometry) -> GeosResult<bool> {
        let mut pred = RelatePredicate::crosses();
        self.evaluate(b, &mut pred)
    }

    /// Evaluates `disjoint(self, b)`.
    #[inline]
    pub fn eval_disjoint(&mut self, b: &Geometry) -> GeosResult<bool> {
        let mut pred = RelatePredicate::disjoint();
        self.evaluate(b, &mut pred)
    }

    /// Evaluates `touches(self, b)`.
    #[inline]
    pub fn eval_touches(&mut self, b: &Geometry) -> GeosResult<bool> {
        let mut pred = RelatePredicate::touches();
        self.evaluate(b, &mut pred)
    }

    /// Evaluates `within(self, b)`.
    #[inline]
    pub fn eval_within(&mut self, b: &Geometry) -> GeosResult<bool> {
        let mut pred = RelatePredicate::within();
        self.evaluate(b, &mut pred)
    }

    /// Evaluates `contains(self, b)`.
    #[inline]
    pub fn eval_contains(&mut self, b: &Geometry) -> GeosResult<bool> {
        let mut pred = RelatePredicate::contains();
        self.evaluate(b, &mut pred)
    }

    /// Evaluates `overlaps(self, b)`.
    #[inline]
    pub fn eval_overlaps(&mut self, b: &Geometry) -> GeosResult<bool> {
        let mut pred = RelatePredicate::overlaps();
        self.evaluate(b, &mut pred)
    }

    /// Evaluates `covers(self, b)`.
    #[inline]
    pub fn eval_covers(&mut self, b: &Geometry) -> GeosResult<bool> {
        let mut pred = RelatePredicate::covers();
        self.evaluate(b, &mut pred)
    }

    /// Evaluates `coveredBy(self, b)`.
    #[inline]
    pub fn eval_covered_by(&mut self, b: &Geometry) -> GeosResult<bool> {
        let mut pred = RelatePredicate::covered_by();
        self.evaluate(b, &mut pred)
    }

    /// Evaluates `equalsTopo(self, b)`.
    #[inline]
    pub fn eval_equals_topo(&mut self, b: &Geometry) -> GeosResult<bool> {
        let mut pred = RelatePredicate::equals_topo();
        self.evaluate(b, &mut pred)
    }

    // ------------------------------------------------------------------------
    // Private evaluation stages
    // ------------------------------------------------------------------------

    fn has_required_envelope_interaction<P: TopologyPredicate + ?Sized>(
        &self,
        b: GeometryRef<'_>,
        predicate: &P,
    ) -> bool {
        let env_b = b.envelope_internal();
        let env_a = self.geom_a.envelope();
        let mut is_interacts = false;
        if predicate.require_covers(GEOM_A) {
            if !env_a.covers(env_b) {
                return false;
            }
            is_interacts = true;
        } else if predicate.require_covers(GEOM_B) {
            if !env_b.covers(env_a) {
                return false;
            }
            is_interacts = true;
        }
        is_interacts || !predicate.require_interaction() || env_a.intersects(env_b)
    }

    #[inline]
    fn finish_value<P: TopologyPredicate + ?Sized>(predicate: &mut P) -> bool {
        predicate.finish();
        predicate.value()
    }

    fn compute_pp<P: TopologyPredicate + ?Sized>(
        &mut self,
        geom_b: &mut RelateGeometry<'_>,
        topo_computer: &mut TopologyComputer<'_, P, NodeSections>,
    ) {
        let pts_a = self.geom_a.get_unique_points();
        let pts_b = geom_b.get_unique_points();

        let mut num_b_in_a = 0usize;
        for pt_b_key in pts_b {
            let pt_b = pt_b_key.to_xy();
            if pts_a.contains(pt_b_key) {
                num_b_in_a += 1;
                topo_computer.add_point_on_point_interior(&pt_b);
            } else {
                topo_computer.add_point_on_point_exterior(GEOM_B, Some(&pt_b));
            }
            if topo_computer.is_result_known() {
                return;
            }
        }
        // If fewer than |pts_a| points of B matched A, at least one A point lies in B's exterior.
        if num_b_in_a < pts_a.len() {
            topo_computer.add_point_on_point_exterior(GEOM_A, None);
        }
    }

    fn compute_at_points<P: TopologyPredicate + ?Sized>(
        geom: &mut RelateGeometry<'_>,
        is_a: bool,
        geom_target: &mut RelateGeometry<'_>,
        topo_computer: &mut TopologyComputer<'_, P, NodeSections>,
    ) -> GeosResult<()> {
        if Self::compute_points(geom, is_a, geom_target, topo_computer)? {
            return Ok(());
        }

        // Performance optimization: only check disjoint points against target if target
        // has areas OR the predicate requires checking for exterior interaction.
        let check_disjoint_points = geom_target.has_dimension(Dimension::A)
            || topo_computer.is_exterior_check_required(is_a);
        if !check_disjoint_points {
            return Ok(());
        }

        if Self::compute_line_ends(geom, is_a, geom_target, topo_computer)? {
            return Ok(());
        }

        let _ = Self::compute_area_vertex(geom, is_a, geom_target, topo_computer)?;
        Ok(())
    }

    fn compute_points<P: TopologyPredicate + ?Sized>(
        geom: &mut RelateGeometry<'_>,
        is_a: bool,
        geom_target: &mut RelateGeometry<'_>,
        topo_computer: &mut TopologyComputer<'_, P, NodeSections>,
    ) -> GeosResult<bool> {
        if !geom.has_dimension(Dimension::P) {
            return Ok(false);
        }

        let points = geom.get_effective_points();
        for point in points {
            let Some(pt) = point.coordinate() else {
                continue;
            };
            Self::compute_point(is_a, &pt, geom_target, topo_computer)?;
            if topo_computer.is_result_known() {
                return Ok(true);
            }
        }
        Ok(false)
    }

    fn compute_point<P: TopologyPredicate + ?Sized>(
        is_a: bool,
        pt: &CoordinateXY,
        geom_target: &mut RelateGeometry<'_>,
        topo_computer: &mut TopologyComputer<'_, P, NodeSections>,
    ) -> GeosResult<()> {
        let loc_dim_target = geom_target.locate_with_dim(pt);
        let loc_target = loc_dim_target.location();
        let dim_target = loc_dim_target.dimension_with_exterior(topo_computer.get_dimension(!is_a));
        topo_computer.add_point_on_geometry(is_a, loc_target, dim_target, pt)
    }

    fn compute_line_ends<P: TopologyPredicate + ?Sized>(
        geom: &mut RelateGeometry<'_>,
        is_a: bool,
        geom_target: &mut RelateGeometry<'_>,
        topo_computer: &mut TopologyComputer<'_, P, NodeSections>,
    ) -> GeosResult<bool> {
        if !geom.has_dimension(Dimension::L) {
            return Ok(false);
        }

        let mut has_exterior_intersection = false;
        let elems = GeometryLister::to_vec(geom.geometry());
        for elem in elems {
            if elem.is_empty() {
                continue;
            }
            let line = match elem {
                GeometryRef::LineString(ls) => ls,
                GeometryRef::LinearRing(lr) => lr.as_line_string(),
                _ => continue,
            };

            // Once an intersection with target exterior is recorded, skip further known-exterior lines
            if has_exterior_intersection
                && line.envelope_internal().disjoint(geom_target.envelope())
            {
                continue;
            }

            let cs = line.coordinates_ro();
            if cs.is_empty() {
                continue;
            }

            let e0 = cs.get_xy(0);
            has_exterior_intersection |=
                Self::compute_line_end(geom, is_a, &e0, geom_target, topo_computer)?;
            if topo_computer.is_result_known() {
                return Ok(true);
            }

            if !line.is_closed() {
                let e1 = cs.get_xy(cs.len() - 1);
                has_exterior_intersection |=
                    Self::compute_line_end(geom, is_a, &e1, geom_target, topo_computer)?;
                if topo_computer.is_result_known() {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    fn compute_line_end<P: TopologyPredicate + ?Sized>(
        geom: &mut RelateGeometry<'_>,
        is_a: bool,
        pt: &CoordinateXY,
        geom_target: &mut RelateGeometry<'_>,
        topo_computer: &mut TopologyComputer<'_, P, NodeSections>,
    ) -> GeosResult<bool> {
        let loc_dim_line_end = geom.locate_line_end_with_dim(pt);
        let dim_line_end =
            loc_dim_line_end.dimension_with_exterior(topo_computer.get_dimension(is_a));
        // Skip line ends which are in a GC area
        if dim_line_end != Dimension::L {
            return Ok(false);
        }
        let loc_line_end = loc_dim_line_end.location();
        let loc_dim_target = geom_target.locate_with_dim(pt);
        let loc_target = loc_dim_target.location();
        let dim_target = loc_dim_target.dimension_with_exterior(topo_computer.get_dimension(!is_a));
        topo_computer.add_line_end_on_geometry(is_a, loc_line_end, loc_target, dim_target, pt)?;
        Ok(loc_target == Location::Exterior)
    }

    fn compute_area_vertex<P: TopologyPredicate + ?Sized>(
        geom: &mut RelateGeometry<'_>,
        is_a: bool,
        geom_target: &mut RelateGeometry<'_>,
        topo_computer: &mut TopologyComputer<'_, P, NodeSections>,
    ) -> GeosResult<bool> {
        if !geom.has_dimension(Dimension::A) {
            return Ok(false);
        }
        // Evaluate for line and area targets only; points are handled in the reverse direction
        if geom_target.get_dimension() < Dimension::L {
            return Ok(false);
        }

        let mut has_exterior_intersection = false;
        let elems = GeometryLister::to_vec(geom.geometry());
        for elem in elems {
            if elem.is_empty() {
                continue;
            }
            let GeometryRef::Polygon(poly) = elem else {
                continue;
            };
            if has_exterior_intersection
                && poly.envelope_internal().disjoint(geom_target.envelope())
            {
                continue;
            }

            has_exterior_intersection |= Self::compute_area_vertex_ring(
                geom,
                is_a,
                poly.exterior_ring(),
                geom_target,
                topo_computer,
            )?;
            if topo_computer.is_result_known() {
                return Ok(true);
            }

            for hole in poly.interior_rings() {
                if hole.is_empty() {
                    continue;
                }
                has_exterior_intersection |=
                    Self::compute_area_vertex_ring(geom, is_a, hole, geom_target, topo_computer)?;
                if topo_computer.is_result_known() {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    fn compute_area_vertex_ring<P: TopologyPredicate + ?Sized>(
        geom: &mut RelateGeometry<'_>,
        is_a: bool,
        ring: &LinearRing,
        geom_target: &mut RelateGeometry<'_>,
        topo_computer: &mut TopologyComputer<'_, P, NodeSections>,
    ) -> GeosResult<bool> {
        let Some(pt) = ring.coordinate() else {
            return Ok(false);
        };
        let loc_area = geom.locate_area_vertex(&pt);
        let loc_dim_target = geom_target.locate_with_dim(&pt);
        let loc_target = loc_dim_target.location();
        let dim_target = loc_dim_target.dimension_with_exterior(topo_computer.get_dimension(!is_a));
        topo_computer.add_area_vertex(is_a, loc_area, loc_target, dim_target, &pt)?;
        Ok(loc_target == Location::Exterior)
    }

    fn compute_at_edges<P: TopologyPredicate + ?Sized>(
        &mut self,
        geom_b: &mut RelateGeometry<'_>,
        topo_computer: &mut TopologyComputer<'_, P, NodeSections>,
    ) {
        let env_int = self.geom_a.envelope().intersection(geom_b.envelope());
        if env_int.is_null() {
            return;
        }

        let edges_b = geom_b.extract_segment_strings(GEOM_B, Some(&env_int));

        if topo_computer.is_self_noding_required() {
            self.compute_edges_all(edges_b, &env_int, geom_b, topo_computer);
        } else {
            self.compute_edges_mutual(edges_b, &env_int, geom_b, topo_computer);
        }

        if topo_computer.is_result_known() {
            return;
        }

        let mut ga = DynTopologyGeometry(&mut self.geom_a);
        let mut gb = DynTopologyGeometry(geom_b);
        topo_computer.evaluate_nodes(&mut ga, &mut gb);
    }

    fn compute_edges_all<P: TopologyPredicate + ?Sized>(
        &mut self,
        edges_b: Vec<RelateSegmentString>,
        env_int: &Envelope,
        geom_b: &mut RelateGeometry<'_>,
        topo_computer: &mut TopologyComputer<'_, P, NodeSections>,
    ) {
        let edges_a = self.geom_a.extract_segment_strings(GEOM_A, Some(env_int));
        let mut edge_int = EdgeSetIntersector::new(edges_a, edges_b, Some(*env_int));
        let mut intersector = EdgeSegmentIntersector::new(topo_computer, &mut self.geom_a, geom_b);
        edge_int.process(&mut intersector);
    }

    fn compute_edges_mutual<P: TopologyPredicate + ?Sized>(
        &mut self,
        edges_b: Vec<RelateSegmentString>,
        env_int: &Envelope,
        geom_b: &mut RelateGeometry<'_>,
        topo_computer: &mut TopologyComputer<'_, P, NodeSections>,
    ) {
        // In prepared mode the A edge index is built once and reused across queries.
        if self.edge_mutual_int.is_none() || !self.geom_a.is_prepared() {
            let env_extract = if self.geom_a.is_prepared() {
                None
            } else {
                Some(*env_int)
            };
            let edges_a = self
                .geom_a
                .extract_segment_strings(GEOM_A, env_extract.as_ref());
            let mut mut_int = match env_extract {
                Some(env) => MCIndexSegmentSetMutualIntersector::with_envelope(env),
                None => MCIndexSegmentSetMutualIntersector::new(),
            };
            mut_int.set_base_segments_owned(edges_a);
            mut_int.build();
            self.edge_mutual_int = Some(mut_int);
        }

        if let Some(mut_int) = &self.edge_mutual_int {
            let mut intersector =
                EdgeSegmentIntersector::new(topo_computer, &mut self.geom_a, geom_b);
            mut_int.process_built(&edges_b, &mut intersector);
        }
    }
}

// ============================================================================
// PreparedRelateNG convenience wrapper
// ============================================================================

/// Ergonomic prepared-mode wrapper around [`RelateNG`] providing unprefixed predicate
/// methods (`intersects`, `contains`, `relate`, etc.) against a prepared base geometry A.
#[derive(Debug, Clone)]
pub struct PreparedRelateNG<'a> {
    inner: RelateNG<'a>,
}

impl<'a> PreparedRelateNG<'a> {
    /// Creates a prepared `RelateNG` for `a` using the Mod-2 [`BoundaryNodeRule`].
    #[inline]
    pub fn new(a: &'a Geometry) -> Self {
        Self {
            inner: RelateNG::prepare(a),
        }
    }

    /// Creates a prepared `RelateNG` for `a` using `bn_rule`.
    #[inline]
    pub fn with_rule(a: &'a Geometry, bn_rule: BoundaryNodeRule) -> Self {
        Self {
            inner: RelateNG::prepare_with_rule(a, bn_rule),
        }
    }

    /// Returns a shared reference to the underlying [`RelateNG`].
    #[inline]
    pub const fn as_relate_ng(&self) -> &RelateNG<'a> {
        &self.inner
    }

    /// Returns a mutable reference to the underlying [`RelateNG`].
    #[inline]
    pub fn as_relate_ng_mut(&mut self) -> &mut RelateNG<'a> {
        &mut self.inner
    }

    /// Evaluates a custom [`TopologyPredicate`] against `b`.
    #[inline]
    pub fn evaluate(
        &mut self,
        b: &Geometry,
        predicate: &mut (impl TopologyPredicate + ?Sized),
    ) -> GeosResult<bool> {
        self.inner.evaluate(b, predicate)
    }

    /// Computes the full DE-9IM [`IntersectionMatrix`] against `b`.
    #[inline]
    pub fn relate(&mut self, b: &Geometry) -> GeosResult<IntersectionMatrix> {
        self.inner.evaluate_matrix(b)
    }

    /// Tests whether the DE-9IM matrix against `b` matches `im_pattern`.
    #[inline]
    pub fn relate_pattern(&mut self, b: &Geometry, im_pattern: &str) -> GeosResult<bool> {
        self.inner.evaluate_pattern(b, im_pattern)
    }

    /// Tests `intersects(self, b)`.
    #[inline]
    pub fn intersects(&mut self, b: &Geometry) -> GeosResult<bool> {
        self.inner.eval_intersects(b)
    }

    /// Tests `crosses(self, b)`.
    #[inline]
    pub fn crosses(&mut self, b: &Geometry) -> GeosResult<bool> {
        self.inner.eval_crosses(b)
    }

    /// Tests `disjoint(self, b)`.
    #[inline]
    pub fn disjoint(&mut self, b: &Geometry) -> GeosResult<bool> {
        self.inner.eval_disjoint(b)
    }

    /// Tests `touches(self, b)`.
    #[inline]
    pub fn touches(&mut self, b: &Geometry) -> GeosResult<bool> {
        self.inner.eval_touches(b)
    }

    /// Tests `within(self, b)`.
    #[inline]
    pub fn within(&mut self, b: &Geometry) -> GeosResult<bool> {
        self.inner.eval_within(b)
    }

    /// Tests `contains(self, b)`.
    #[inline]
    pub fn contains(&mut self, b: &Geometry) -> GeosResult<bool> {
        self.inner.eval_contains(b)
    }

    /// Tests `overlaps(self, b)`.
    #[inline]
    pub fn overlaps(&mut self, b: &Geometry) -> GeosResult<bool> {
        self.inner.eval_overlaps(b)
    }

    /// Tests `covers(self, b)`.
    #[inline]
    pub fn covers(&mut self, b: &Geometry) -> GeosResult<bool> {
        self.inner.eval_covers(b)
    }

    /// Tests `coveredBy(self, b)`.
    #[inline]
    pub fn covered_by(&mut self, b: &Geometry) -> GeosResult<bool> {
        self.inner.eval_covered_by(b)
    }

    /// Tests `equalsTopo(self, b)`.
    #[inline]
    pub fn equals_topo(&mut self, b: &Geometry) -> GeosResult<bool> {
        self.inner.eval_equals_topo(b)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::constants::MATH_PI;
    use crate::core::CoordinateSequence;
    use crate::geom::GeometryFactory;
    use crate::relate::relateng::IntersectionMatrixPattern;

    fn rect(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Geometry {
        let ring = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(x0, y0),
                CoordinateXY::new(x1, y0),
                CoordinateXY::new(x1, y1),
                CoordinateXY::new(x0, y1),
                CoordinateXY::new(x0, y0),
            ]))
            .unwrap();
        gf.create_polygon_shell(ring).unwrap().into()
    }

    fn line(gf: &GeometryFactory, coords: &[(f64, f64)]) -> Geometry {
        let pts: Vec<CoordinateXY> = coords
            .iter()
            .map(|&(x, y)| CoordinateXY::new(x, y))
            .collect();
        gf.create_line_string(CoordinateSequence::from_xy(&pts))
            .unwrap()
            .into()
    }

    fn pt(gf: &GeometryFactory, x: f64, y: f64) -> Geometry {
        gf.create_point_xy(CoordinateXY::new(x, y)).into()
    }

    #[test]
    fn polygon_polygon_predicates_and_de9im() {
        let gf = GeometryFactory::new();
        let a = rect(&gf, 0.0, 0.0, 10.0, 10.0);
        let b_overlap = rect(&gf, 5.0, 5.0, 15.0, 15.0);
        let b_inside = rect(&gf, 2.0, 2.0, 8.0, 8.0);
        let b_touch_edge = rect(&gf, 10.0, 0.0, 20.0, 10.0);
        let b_touch_corner = rect(&gf, 10.0, 10.0, 20.0, 20.0);
        let b_disjoint = rect(&gf, 20.0, 20.0, 30.0, 30.0);
        let b_same = rect(&gf, 0.0, 0.0, 10.0, 10.0);

        // Overlapping squares: 212101212
        assert_eq!(
            RelateNG::relate(&a, &b_overlap).unwrap().to_string(),
            "212101212"
        );
        assert!(RelateNG::intersects(&a, &b_overlap).unwrap());
        assert!(RelateNG::overlaps(&a, &b_overlap).unwrap());
        assert!(!RelateNG::contains(&a, &b_overlap).unwrap());
        assert!(!RelateNG::touches(&a, &b_overlap).unwrap());
        assert!(!RelateNG::crosses(&a, &b_overlap).unwrap());

        // Strict interior containment: 212FF1FF2
        assert_eq!(
            RelateNG::relate(&a, &b_inside).unwrap().to_string(),
            "212FF1FF2"
        );
        assert!(RelateNG::contains(&a, &b_inside).unwrap());
        assert!(RelateNG::covers(&a, &b_inside).unwrap());
        assert!(RelateNG::within(&b_inside, &a).unwrap());
        assert!(RelateNG::covered_by(&b_inside, &a).unwrap());
        assert!(RelateNG::relate_pattern(
            &a,
            &b_inside,
            IntersectionMatrixPattern::CONTAINS_PROPERLY
        )
        .unwrap());

        // Adjacent along edge: FF2F11212
        assert_eq!(
            RelateNG::relate(&a, &b_touch_edge).unwrap().to_string(),
            "FF2F11212"
        );
        assert!(RelateNG::touches(&a, &b_touch_edge).unwrap());
        assert!(
            RelateNG::relate_pattern(&a, &b_touch_edge, IntersectionMatrixPattern::ADJACENT)
                .unwrap()
        );
        assert!(!RelateNG::overlaps(&a, &b_touch_edge).unwrap());

        // Touching at corner only: FF2F01212
        assert_eq!(
            RelateNG::relate(&a, &b_touch_corner).unwrap().to_string(),
            "FF2F01212"
        );
        assert!(RelateNG::touches(&a, &b_touch_corner).unwrap());
        assert!(!RelateNG::relate_pattern(
            &a,
            &b_touch_corner,
            IntersectionMatrixPattern::ADJACENT
        )
        .unwrap());

        // Disjoint: FF2FF1212
        assert_eq!(
            RelateNG::relate(&a, &b_disjoint).unwrap().to_string(),
            "FF2FF1212"
        );
        assert!(RelateNG::disjoint(&a, &b_disjoint).unwrap());
        assert!(!RelateNG::intersects(&a, &b_disjoint).unwrap());

        // Equal polygons: 2FFF1FFF2
        assert_eq!(
            RelateNG::relate(&a, &b_same).unwrap().to_string(),
            "2FFF1FFF2"
        );
        assert!(RelateNG::equals_topo(&a, &b_same).unwrap());
        assert!(RelateNG::contains(&a, &b_same).unwrap());
        assert!(RelateNG::within(&a, &b_same).unwrap());
        assert!(RelateNG::covers(&a, &b_same).unwrap());
        assert!(RelateNG::covered_by(&a, &b_same).unwrap());
    }

    #[test]
    fn line_line_and_boundary_node_rules() {
        let gf = GeometryFactory::new();
        // Closed square ring as LineString (degree 2 at (0,0))
        let ring_ls = line(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
        );
        // Point at the start/end vertex (0,0)
        let p = pt(&gf, 0.0, 0.0);

        // Mod2: degree 2 => interior of ring (I/I=0, no boundary, point is on ring so E/I=F)
        assert_eq!(
            RelateNG::relate_with_rule(&ring_ls, &p, BoundaryNodeRule::Mod2)
                .unwrap()
                .to_string(),
            "0F1FFFFF2"
        );
        // EndPoint: degree 2 > 0 => boundary of ring (B/I=0, only boundary pt is p so B/E=F)
        assert_eq!(
            RelateNG::relate_with_rule(&ring_ls, &p, BoundaryNodeRule::EndPoint)
                .unwrap()
                .to_string(),
            "FF10FFFF2"
        );
        // MultiValentEndPoint: degree 2 > 1 => boundary of ring
        assert_eq!(
            RelateNG::relate_with_rule(&ring_ls, &p, BoundaryNodeRule::MultiValentEndPoint)
                .unwrap()
                .to_string(),
            "FF10FFFF2"
        );
        // MonoValentEndPoint: degree 2 != 1 => interior of ring
        assert_eq!(
            RelateNG::relate_with_rule(&ring_ls, &p, BoundaryNodeRule::MonoValentEndPoint)
                .unwrap()
                .to_string(),
            "0F1FFFFF2"
        );

        // Open 3-branch Y-junction at (0,0): degree(0,0) = 3
        let y_junction: Geometry = gf
            .create_multi_line_string(vec![
                gf.create_line_string(CoordinateSequence::from_xy(&[
                    CoordinateXY::new(0.0, 0.0),
                    CoordinateXY::new(1.0, 0.0),
                ]))
                .unwrap(),
                gf.create_line_string(CoordinateSequence::from_xy(&[
                    CoordinateXY::new(0.0, 0.0),
                    CoordinateXY::new(0.0, 1.0),
                ]))
                .unwrap(),
                gf.create_line_string(CoordinateSequence::from_xy(&[
                    CoordinateXY::new(0.0, 0.0),
                    CoordinateXY::new(-1.0, 0.0),
                ]))
                .unwrap(),
            ])
            .into();
        // Mod2: deg 3 is odd => boundary
        assert!(RelateNG::relate_pattern_with_rule(
            &y_junction,
            &p,
            "FF10F0FF2",
            BoundaryNodeRule::Mod2
        )
        .unwrap());
        // MonoValent: deg 3 != 1 => interior
        assert!(RelateNG::relate_pattern_with_rule(
            &y_junction,
            &p,
            "0F1FF0FF2",
            BoundaryNodeRule::MonoValentEndPoint
        )
        .unwrap());
        // MultiValent: deg 3 > 1 => boundary (and deg-1 ends are not boundary, so B/E=F)
        assert!(RelateNG::relate_pattern_with_rule(
            &y_junction,
            &p,
            "FF10FFFF2",
            BoundaryNodeRule::MultiValentEndPoint
        )
        .unwrap());

        // Crossing lines
        let l1 = line(&gf, &[(0.0, 0.0), (10.0, 10.0)]);
        let l2 = line(&gf, &[(0.0, 10.0), (10.0, 0.0)]);
        assert_eq!(RelateNG::relate(&l1, &l2).unwrap().to_string(), "0F1FF0102");
        assert!(RelateNG::crosses(&l1, &l2).unwrap());
        assert!(!RelateNG::overlaps(&l1, &l2).unwrap());

        // Overlapping collinear lines
        let l3 = line(&gf, &[(0.0, 0.0), (6.0, 0.0)]);
        let l4 = line(&gf, &[(4.0, 0.0), (10.0, 0.0)]);
        assert_eq!(RelateNG::relate(&l3, &l4).unwrap().to_string(), "1010F0102");
        assert!(RelateNG::overlaps(&l3, &l4).unwrap());
        assert!(!RelateNG::crosses(&l3, &l4).unwrap());
    }

    #[test]
    fn polygon_with_hole_and_shell_hole_touch() {
        let gf = GeometryFactory::new();
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        // Hole touching shell at (5, 0)
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 0.0),
                CoordinateXY::new(3.0, 5.0),
                CoordinateXY::new(7.0, 5.0),
                CoordinateXY::new(5.0, 0.0),
            ]))
            .unwrap();
        let poly_with_hole: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();

        // Point inside hole is exterior to polygon
        assert!(RelateNG::disjoint(&poly_with_hole, &pt(&gf, 5.0, 3.0)).unwrap());
        // Point at shell-hole touch point (5, 0) is on boundary
        assert!(RelateNG::touches(&poly_with_hole, &pt(&gf, 5.0, 0.0)).unwrap());
        // Line from (5, 0) going straight into hole interior (5, 3) only touches boundary at (5,0)
        let into_hole = line(&gf, &[(5.0, 0.0), (5.0, 3.0)]);
        assert!(RelateNG::touches(&poly_with_hole, &into_hole).unwrap());
        // Line from (5, 0) going into polygon interior (2, 2) intersects interior
        let into_poly = line(&gf, &[(5.0, 0.0), (2.0, 2.0)]);
        assert!(!RelateNG::touches(&poly_with_hole, &into_poly).unwrap());
        assert!(RelateNG::contains(&poly_with_hole, &into_poly).unwrap());
    }

    #[test]
    fn geometry_collection_union_semantics_adjacent_polygons() {
        let gf = GeometryFactory::new();
        let left = rect(&gf, 0.0, 0.0, 10.0, 10.0);
        let right = rect(&gf, 10.0, 0.0, 20.0, 10.0);
        let gc: Geometry = gf.create_geometry_collection(vec![left, right]).into();
        let whole = rect(&gf, 0.0, 0.0, 20.0, 10.0);

        // Union of two adjacent squares is topologically equal to the combined rectangle
        assert!(RelateNG::equals_topo(&gc, &whole).unwrap());
        assert_eq!(
            RelateNG::relate(&gc, &whole).unwrap().to_string(),
            "2FFF1FFF2"
        );

        // Point on shared edge (10, 5) is in the INTERIOR of the GC
        assert!(RelateNG::contains(&gc, &pt(&gf, 10.0, 5.0)).unwrap());
        // Line crossing shared edge inside GC is contained in GC
        let cross_shared = line(&gf, &[(5.0, 5.0), (15.0, 5.0)]);
        assert!(RelateNG::contains(&gc, &cross_shared).unwrap());
    }

    #[test]
    fn point_point_empty_zero_length_and_curved_error() {
        let gf = GeometryFactory::new();
        let mp1: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(0.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(1.0, 1.0)),
            ])
            .into();
        let mp2: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(1.0, 1.0)),
                gf.create_point_xy(CoordinateXY::new(2.0, 2.0)),
            ])
            .into();
        assert_eq!(
            RelateNG::relate(&mp1, &mp2).unwrap().to_string(),
            "0F0FFF0F2"
        );
        assert!(RelateNG::overlaps(&mp1, &mp2).unwrap());

        // EMPTY = EMPTY is true for equalsTopo and disjoint
        let empty_pt: Geometry = gf.create_empty_point(false, false).into();
        let empty_poly: Geometry = gf.create_empty_polygon(false, false).into();
        assert!(RelateNG::equals_topo(&empty_pt, &empty_poly).unwrap());
        assert!(RelateNG::disjoint(&empty_pt, &empty_poly).unwrap());
        assert!(!RelateNG::intersects(&empty_pt, &empty_poly).unwrap());
        assert_eq!(
            RelateNG::relate(&empty_pt, &rect(&gf, 0.0, 0.0, 5.0, 5.0))
                .unwrap()
                .to_string(),
            "FFFFFF212"
        );

        // Zero-length LineString behaves like a Point
        let zero_line = line(&gf, &[(5.0, 5.0), (5.0, 5.0)]);
        let p55 = pt(&gf, 5.0, 5.0);
        assert!(RelateNG::equals_topo(&zero_line, &p55).unwrap());

        // Curved geometry returns UnsupportedOperation when envelopes interact
        let cs: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        let err = RelateNG::intersects(&cs, &rect(&gf, 0.0, 0.0, 2.0, 2.0));
        assert!(err.is_err());
    }

    #[test]
    fn prepared_relate_ng_matches_unprepared_on_many_queries() {
        let gf = GeometryFactory::new();
        // Build a 200-vertex circular polygon with a hole
        let n = 200usize;
        let mut shell_pts = Vec::with_capacity(n + 1);
        for i in 0..n {
            let theta = 2.0 * MATH_PI * (i as f64) / (n as f64);
            shell_pts.push(CoordinateXY::new(100.0 * theta.cos(), 100.0 * theta.sin()));
        }
        shell_pts.push(shell_pts[0]);
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&shell_pts))
            .unwrap();
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-20.0, -20.0),
                CoordinateXY::new(-20.0, 20.0),
                CoordinateXY::new(20.0, 20.0),
                CoordinateXY::new(20.0, -20.0),
                CoordinateXY::new(-20.0, -20.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();

        let mut prep = PreparedRelateNG::new(&poly);

        let probes = [
            pt(&gf, 0.0, 0.0),   // inside hole
            pt(&gf, 50.0, 0.0),  // inside polygon
            pt(&gf, 100.0, 0.0), // on shell boundary
            pt(&gf, 150.0, 0.0), // exterior
            line(&gf, &[(-120.0, 0.0), (120.0, 0.0)]),
            line(&gf, &[(30.0, 0.0), (80.0, 0.0)]),
            rect(&gf, 30.0, -10.0, 70.0, 10.0),
            rect(&gf, -10.0, -10.0, 10.0, 10.0),
            rect(&gf, 80.0, -10.0, 120.0, 10.0),
        ];

        for q in &probes {
            assert_eq!(
                prep.intersects(q).unwrap(),
                RelateNG::intersects(&poly, q).unwrap()
            );
            assert_eq!(
                prep.contains(q).unwrap(),
                RelateNG::contains(&poly, q).unwrap()
            );
            assert_eq!(prep.covers(q).unwrap(), RelateNG::covers(&poly, q).unwrap());
            assert_eq!(
                prep.disjoint(q).unwrap(),
                RelateNG::disjoint(&poly, q).unwrap()
            );
            assert_eq!(
                prep.touches(q).unwrap(),
                RelateNG::touches(&poly, q).unwrap()
            );
            assert_eq!(
                prep.overlaps(q).unwrap(),
                RelateNG::overlaps(&poly, q).unwrap()
            );
            assert_eq!(
                prep.crosses(q).unwrap(),
                RelateNG::crosses(&poly, q).unwrap()
            );
            assert_eq!(
                prep.relate(q).unwrap().to_string(),
                RelateNG::relate(&poly, q).unwrap().to_string()
            );
        }

        // Verify transient short-lived query geometry works with long-lived PreparedRelateNG
        {
            let transient_b = pt(&gf, 50.0, 0.0);
            assert!(prep.contains(&transient_b).unwrap());
        }
    }

    #[test]
    fn touching_holes_overlapping_gc_and_envelope_filtered_polygonal_ids() {
        let gf = GeometryFactory::new();

        // Polygon with two holes touching each other at (5, 5)
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let hole1 = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(5.0, 5.0),
                CoordinateXY::new(2.0, 8.0),
                CoordinateXY::new(2.0, 2.0),
            ]))
            .unwrap();
        let hole2 = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(8.0, 2.0),
                CoordinateXY::new(8.0, 8.0),
                CoordinateXY::new(5.0, 5.0),
                CoordinateXY::new(8.0, 2.0),
            ]))
            .unwrap();
        let poly_two_holes: Geometry = gf.create_polygon(shell, vec![hole1, hole2]).unwrap().into();

        // Line passing vertically through (5, 5) stays inside polygon except touching boundary at (5, 5)
        let vert = line(&gf, &[(5.0, 1.0), (5.0, 5.0), (5.0, 9.0)]);
        assert!(RelateNG::covers(&poly_two_holes, &vert).unwrap());
        assert!(!RelateNG::touches(&poly_two_holes, &vert).unwrap());

        // Line passing horizontally from hole1 (3, 5) through (5, 5) into hole2 (7, 5) only touches at (5, 5)
        let horiz_holes = line(&gf, &[(3.0, 5.0), (5.0, 5.0), (7.0, 5.0)]);
        assert!(RelateNG::touches(&poly_two_holes, &horiz_holes).unwrap());

        // GC with far-away polygon (filtered out by env_int) + two overlapping polygons:
        // tests PolygonalId alignment when envelope filtering skips Poly0!
        let far_poly = rect(&gf, 100.0, 100.0, 110.0, 110.0);
        let poly1 = rect(&gf, 0.0, 0.0, 10.0, 10.0);
        let poly2 = rect(&gf, 5.0, 0.0, 15.0, 10.0);
        let gc: Geometry = gf
            .create_geometry_collection(vec![far_poly, poly1, poly2])
            .into();

        // Line crossing the interior overlap boundary x=10 inside [5..15]x[0..10]
        let probe = line(&gf, &[(7.0, 5.0), (12.0, 5.0)]);
        assert!(RelateNG::contains(&gc, &probe).unwrap());
        assert_eq!(
            RelateNG::relate(&gc, &probe).unwrap().to_string(),
            "102FF1FF2"
        );
    }

    #[test]
    fn self_intersecting_lines_repeated_points_and_symmetry_invariants() {
        let gf = GeometryFactory::new();

        // Figure-8 self-intersecting line
        let fig8 = line(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 10.0),
                (10.0, 0.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
        );
        // Polygon with repeated consecutive vertices
        let dup_shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(8.0, 2.0),
                CoordinateXY::new(8.0, 8.0),
                CoordinateXY::new(8.0, 8.0),
                CoordinateXY::new(2.0, 8.0),
                CoordinateXY::new(2.0, 2.0),
            ]))
            .unwrap();
        let dup_poly: Geometry = gf.create_polygon_shell(dup_shell).unwrap().into();

        // Fold-back line (self-overlapping)
        let fold = line(&gf, &[(0.0, 5.0), (10.0, 5.0), (5.0, 5.0)]);

        // Mixed GC with point inside polygon and line extending outside
        let mixed_gc: Geometry = gf
            .create_geometry_collection(vec![
                pt(&gf, 5.0, 5.0),
                rect(&gf, 0.0, 0.0, 10.0, 10.0),
                line(&gf, &[(5.0, 5.0), (15.0, 5.0)]),
            ])
            .into();

        let geoms = [
            fig8,
            dup_poly,
            fold,
            mixed_gc,
            pt(&gf, 5.0, 5.0),
            rect(&gf, 0.0, 0.0, 10.0, 10.0),
            line(&gf, &[(0.0, 0.0), (10.0, 0.0)]),
            gf.create_empty_geometry_collection().into(),
        ];

        for a in &geoms {
            let dim_a = RelateGeometry::new(a).get_dimension_real();
            for b in &geoms {
                let dim_b = RelateGeometry::new(b).get_dimension_real();
                let im_ab = RelateNG::relate(a, b).unwrap();
                let im_ba = RelateNG::relate(b, a).unwrap();

                // Transpose symmetry
                let mut transposed = im_ab;
                transposed.transpose();
                assert_eq!(transposed, im_ba, "transpose mismatch");

                // All 10 short-circuiting predicates must match the full DE-9IM matrix
                assert_eq!(RelateNG::intersects(a, b).unwrap(), im_ab.is_intersects());
                assert_eq!(RelateNG::disjoint(a, b).unwrap(), im_ab.is_disjoint());
                assert_eq!(RelateNG::contains(a, b).unwrap(), im_ab.is_contains());
                assert_eq!(RelateNG::within(a, b).unwrap(), im_ab.is_within());
                assert_eq!(RelateNG::covers(a, b).unwrap(), im_ab.is_covers());
                assert_eq!(RelateNG::covered_by(a, b).unwrap(), im_ab.is_covered_by());
                assert_eq!(
                    RelateNG::touches(a, b).unwrap(),
                    im_ab.is_touches(dim_a, dim_b)
                );
                assert_eq!(
                    RelateNG::crosses(a, b).unwrap(),
                    im_ab.is_crosses(dim_a, dim_b)
                );
                assert_eq!(
                    RelateNG::overlaps(a, b).unwrap(),
                    im_ab.is_overlaps(dim_a, dim_b)
                );
                if a.is_empty() && b.is_empty() {
                    // EMPTY == EMPTY is topologically equal even though IM[I,I] == F
                    assert!(RelateNG::equals_topo(a, b).unwrap());
                } else {
                    assert_eq!(
                        RelateNG::equals_topo(a, b).unwrap(),
                        im_ab.is_equals(dim_a, dim_b)
                    );
                }

                // Cross-pair symmetry
                assert_eq!(
                    RelateNG::contains(a, b).unwrap(),
                    RelateNG::within(b, a).unwrap()
                );
                assert_eq!(
                    RelateNG::covers(a, b).unwrap(),
                    RelateNG::covered_by(b, a).unwrap()
                );
            }
        }
    }
}
