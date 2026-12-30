//! Legacy `geomgraph`-based DE-9IM relationship computer and operation matching GEOS 3.15.1:
//! - [`RelateComputer`] (`include/geos/operation/relate/RelateComputer.h`, `.cpp`)
//! - [`RelateOp`] (`include/geos/operation/relate/RelateOp.h`, `.cpp`)

use crate::algorithm::{BoundaryOp, LineIntersector, PointLocator};
use crate::core::{
    BoundaryNodeRule, Dimension, GeosError, GeosResult, IntersectionMatrix, Location,
};
use crate::geom::{Geometry, GeometryRef};
use crate::noding::geomgraph::{
    EdgeEnd, EdgeId, GeometryGraph, GeometryGraphOperation, GraphComponent, NodeId,
};

use crate::relate::classic::graph::{EdgeEndBuilder, RelateNodeMap};

// ============================================================================
// RelateComputer
// ============================================================================

/// Computes the DE-9IM [`IntersectionMatrix`] describing the topological relationship
/// between two geometries represented by [`GeometryGraph`]s
/// (`geos::operation::relate::RelateComputer`).
#[derive(Debug)]
pub struct RelateComputer<'a, 'b> {
    li: LineIntersector,
    pt_locator: PointLocator,
    arg: &'b mut [GeometryGraph<'a>],
    nodes: RelateNodeMap,
    isolated_edges: Vec<(usize, EdgeId)>,
}

impl<'a: 'b, 'b> RelateComputer<'a, 'b> {
    /// Creates a new `RelateComputer` over the two argument [`GeometryGraph`]s.
    pub fn new(arg: &'b mut [GeometryGraph<'a>]) -> Self {
        Self {
            li: LineIntersector::new(),
            pt_locator: PointLocator::new(),
            arg,
            nodes: RelateNodeMap::new(),
            isolated_edges: Vec::new(),
        }
    }

    /// Computes and returns the DE-9IM [`IntersectionMatrix`] (`RelateComputer::computeIM`).
    pub fn compute_im(&mut self) -> GeosResult<IntersectionMatrix> {
        if self.arg.len() < 2 {
            return Err(GeosError::illegal_argument(
                "RelateComputer requires two GeometryGraph arguments",
            ));
        }
        let g0 = self.arg[0]
            .geometry()
            .ok_or_else(|| GeosError::illegal_argument("RelateComputer arg[0] has no geometry"))?;
        let g1 = self.arg[1]
            .geometry()
            .ok_or_else(|| GeosError::illegal_argument("RelateComputer arg[1] has no geometry"))?;

        let mut im = IntersectionMatrix::new();
        // Since Geometries are finite and embedded in 2-D space, the EE element is always 2.
        im.set(Location::Exterior, Location::Exterior, Dimension::A);

        // If the Geometries' envelopes don't overlap there is nothing to do.
        let e1 = g0.envelope_internal();
        let e2 = g1.envelope_internal();
        if !e1.intersects(e2) {
            let bnr = self.arg[0].boundary_node_rule();
            Self::compute_disjoint_im(g0, g1, &mut im, bnr)?;
            return Ok(im);
        }

        // Compute self-nodes on each input geometry graph.
        let _si1 = self.arg[0].compute_self_nodes(&mut self.li, false, None);
        let _si2 = self.arg[1].compute_self_nodes(&mut self.li, false, None);

        // Compute intersections between edges of the two input geometries.
        let (has_proper, has_proper_interior) = {
            let (left, right) = self.arg.split_at_mut(1);
            let intersector =
                left[0].compute_edge_intersections(&mut right[0], &mut self.li, false, None);
            (
                intersector.has_proper_intersection(),
                intersector.has_proper_interior_intersection(),
            )
        };

        self.compute_intersection_nodes(0);
        self.compute_intersection_nodes(1);

        // Copy the labelling for nodes in the parent Geometries (overrides intersection labels).
        self.copy_nodes_and_labels(0);
        self.copy_nodes_and_labels(1);

        // Complete the labelling for any nodes which only have a label for a single geometry.
        self.label_isolated_nodes();

        // If a proper intersection was found, set a lower bound on the IM.
        Self::compute_proper_intersection_im(g0, g1, has_proper, has_proper_interior, &mut im);

        // Process improper intersections: build EdgeEnds for all intersections and attach to nodes.
        let ee0 = EdgeEndBuilder::compute_edge_ends(self.arg[0].edges_mut())?;
        self.insert_edge_ends(ee0)?;
        let ee1 = EdgeEndBuilder::compute_edge_ends(self.arg[1].edges_mut())?;
        self.insert_edge_ends(ee1)?;

        self.label_node_edges()?;

        // Compute labelling for isolated components (edges that did not intersect any other edge).
        self.label_isolated_edges(0, 1);
        self.label_isolated_edges(1, 0);

        // Update the IM from all components.
        self.update_im(&mut im);

        Ok(im)
    }

    fn insert_edge_ends(&mut self, ee: Vec<EdgeEnd>) -> GeosResult<()> {
        for e in ee {
            self.nodes.add_edge_end(e)?;
        }
        Ok(())
    }

    fn compute_proper_intersection_im(
        g0: GeometryRef<'_>,
        g1: GeometryRef<'_>,
        has_proper: bool,
        has_proper_interior: bool,
        im: &mut IntersectionMatrix,
    ) {
        let dim_a = g0.dimension();
        let dim_b = g1.dimension();

        // For Geometries of dim 0 there can never be proper intersections.
        if dim_a == Dimension::A && dim_b == Dimension::A {
            if has_proper {
                let _ = im.set_at_least_str("212101212");
            }
        } else if dim_a == Dimension::A && dim_b == Dimension::L {
            if has_proper {
                let _ = im.set_at_least_str("FFF0FFFF2");
            }
            if has_proper_interior {
                let _ = im.set_at_least_str("1FFFFF1FF");
            }
        } else if dim_a == Dimension::L && dim_b == Dimension::A {
            if has_proper {
                let _ = im.set_at_least_str("F0FFFFFF2");
            }
            if has_proper_interior {
                let _ = im.set_at_least_str("1F1FFFFFF");
            }
        } else if dim_a == Dimension::L && dim_b == Dimension::L && has_proper_interior {
            let _ = im.set_at_least_str("0FFFFFFFF");
        }
    }

    fn copy_nodes_and_labels(&mut self, arg_index: usize) {
        for (_, graph_node) in self.arg[arg_index].node_map().iter() {
            let id = self.nodes.add_node_coord(*graph_node.coordinate());
            if let Some(new_node) = self.nodes.get_mut(id) {
                new_node.set_label_for_geom(arg_index, graph_node.label().get_on(arg_index));
            }
        }
    }

    fn compute_intersection_nodes(&mut self, arg_index: usize) {
        for e in self.arg[arg_index].edges() {
            let e_loc = e.label().get_on(arg_index);
            for ei in e.edge_intersection_list().sorted_view().iter() {
                let id = self.nodes.add_node_coord(ei.coord);
                if let Some(n) = self.nodes.get_mut(id) {
                    if e_loc == Location::Boundary {
                        n.set_label_boundary(arg_index);
                    } else if n.label().is_null_for(arg_index) {
                        n.set_label_for_geom(arg_index, Location::Interior);
                    }
                }
            }
        }
    }

    fn compute_disjoint_im(
        ga: GeometryRef<'_>,
        gb: GeometryRef<'_>,
        im: &mut IntersectionMatrix,
        boundary_node_rule: BoundaryNodeRule,
    ) -> GeosResult<()> {
        if !ga.is_empty() {
            im.set(Location::Interior, Location::Exterior, ga.dimension());
            im.set(
                Location::Boundary,
                Location::Exterior,
                Self::get_boundary_dim(ga, boundary_node_rule)?,
            );
        }
        if !gb.is_empty() {
            im.set(Location::Exterior, Location::Interior, gb.dimension());
            im.set(
                Location::Exterior,
                Location::Boundary,
                Self::get_boundary_dim(gb, boundary_node_rule)?,
            );
        }
        Ok(())
    }

    fn get_boundary_dim(
        geom: GeometryRef<'_>,
        boundary_node_rule: BoundaryNodeRule,
    ) -> GeosResult<Dimension> {
        if Self::has_boundary(geom, boundary_node_rule)? {
            // Special case for lines, since Geometry::boundary_dimension is not aware
            // of BoundaryNodeRule.
            if geom.dimension() == Dimension::L {
                return Ok(Dimension::P);
            }
            return Ok(geom.boundary_dimension());
        }
        Ok(Dimension::False)
    }

    fn has_boundary(
        geom: GeometryRef<'_>,
        boundary_node_rule: BoundaryNodeRule,
    ) -> GeosResult<bool> {
        if geom.is_empty() {
            return Ok(false);
        }
        match geom.dimension() {
            Dimension::P => Ok(false),
            Dimension::L => {
                let boundary = BoundaryOp::from_ref(geom, boundary_node_rule).get_boundary()?;
                Ok(!boundary.is_empty())
            }
            _ => Ok(true),
        }
    }

    fn label_node_edges(&mut self) -> GeosResult<()> {
        let geom_graphs: [&GeometryGraph<'_>; 2] = [&self.arg[0], &self.arg[1]];
        let node_ids: Vec<NodeId> = self.nodes.iter_ids().collect();
        for id in node_ids {
            if let Some(node) = self.nodes.get_mut(id) {
                node.edges_mut().compute_labelling(&geom_graphs)?;
            }
        }
        Ok(())
    }

    fn update_im(&self, im: &mut IntersectionMatrix) {
        for &(arg_index, edge_id) in &self.isolated_edges {
            let e = &self.arg[arg_index].edges()[edge_id.0];
            e.update_im(im);
        }
        for (_, node) in self.nodes.iter() {
            node.update_im(im);
            node.update_im_from_edges(im);
        }
    }

    fn label_isolated_edges(&mut self, this_index: usize, target_index: usize) {
        let target = self.arg[target_index].geometry();
        let num_edges = self.arg[this_index].edges().len();
        for i in 0..num_edges {
            if self.arg[this_index].edges()[i].is_isolated() {
                if let Some(target_geom) = target {
                    let loc = if target_geom.dimension() > Dimension::P {
                        let pt = self.arg[this_index].edges()[i].first_coordinate();
                        self.pt_locator.locate_ref(&pt, target_geom)
                    } else {
                        Location::Exterior
                    };
                    self.arg[this_index].edges_mut()[i]
                        .label_mut()
                        .set_all_locations(target_index, loc);
                }
                self.isolated_edges.push((this_index, EdgeId(i)));
            }
        }
    }

    fn label_isolated_nodes(&mut self) {
        let node_ids: Vec<NodeId> = self.nodes.iter_ids().collect();
        for id in node_ids {
            let (is_isolated, is_null_0, coord) = {
                let Some(n) = self.nodes.get(id) else {
                    continue;
                };
                let label = n.label();
                debug_assert!(label.geometry_count() > 0, "node with empty label found");
                (n.is_isolated(), label.is_null_for(0), *n.coordinate())
            };
            if is_isolated {
                let target_index = if is_null_0 { 0 } else { 1 };
                self.label_isolated_node(id, coord, target_index);
            }
        }
    }

    fn label_isolated_node(
        &mut self,
        node_id: NodeId,
        coord: crate::core::Coordinate,
        target_index: usize,
    ) {
        if let Some(target) = self.arg[target_index].geometry() {
            let loc = self.pt_locator.locate_ref(&coord, target);
            if let Some(n) = self.nodes.get_mut(node_id) {
                n.label_mut().set_all_locations(target_index, loc);
            }
        }
    }
}

// ============================================================================
// RelateOp
// ============================================================================

/// Implements the legacy OGC SFS `relate()` operation on two geometries using
/// [`GeometryGraph`] and [`RelateComputer`] (`geos::operation::relate::RelateOp`).
///
/// Supports specifying a custom [`BoundaryNodeRule`] during the relate computation.
#[derive(Debug, Clone)]
pub struct RelateOp<'a> {
    op: GeometryGraphOperation<'a>,
}

impl RelateOp<'_> {
    /// Computes the DE-9IM [`IntersectionMatrix`] between `a` and `b` using the default
    /// OGC SFS (Mod-2) [`BoundaryNodeRule`] (`RelateOp::relate(a, b)`).
    pub fn relate(a: &Geometry, b: &Geometry) -> GeosResult<IntersectionMatrix> {
        Self::relate_ref(a.as_ref(), b.as_ref())
    }

    /// Computes the DE-9IM [`IntersectionMatrix`] between borrowed `a` and `b` using the
    /// default OGC SFS (Mod-2) [`BoundaryNodeRule`].
    pub fn relate_ref(a: GeometryRef<'_>, b: GeometryRef<'_>) -> GeosResult<IntersectionMatrix> {
        let mut rel_op = RelateOp::from_refs(a, b)?;
        rel_op.get_intersection_matrix()
    }

    /// Computes the DE-9IM [`IntersectionMatrix`] between `a` and `b` using `boundary_node_rule`
    /// (`RelateOp::relate(a, b, boundaryNodeRule)`).
    pub fn relate_with_rule(
        a: &Geometry,
        b: &Geometry,
        boundary_node_rule: BoundaryNodeRule,
    ) -> GeosResult<IntersectionMatrix> {
        Self::relate_ref_with_rule(a.as_ref(), b.as_ref(), boundary_node_rule)
    }

    /// Computes the DE-9IM [`IntersectionMatrix`] between borrowed `a` and `b` using
    /// `boundary_node_rule`.
    pub fn relate_ref_with_rule(
        a: GeometryRef<'_>,
        b: GeometryRef<'_>,
        boundary_node_rule: BoundaryNodeRule,
    ) -> GeosResult<IntersectionMatrix> {
        let mut rel_op = RelateOp::from_refs_with_rule(a, b, boundary_node_rule)?;
        rel_op.get_intersection_matrix()
    }
}

impl<'a> RelateOp<'a> {
    /// Creates a new `RelateOp` using the default OGC SFS (Mod-2) [`BoundaryNodeRule`].
    pub fn new(g0: &'a Geometry, g1: &'a Geometry) -> GeosResult<Self> {
        Self::from_refs(g0.as_ref(), g1.as_ref())
    }

    /// Creates a new `RelateOp` from borrowed [`GeometryRef`]s using the default OGC SFS rule.
    pub fn from_refs(g0: GeometryRef<'a>, g1: GeometryRef<'a>) -> GeosResult<Self> {
        Ok(Self {
            op: GeometryGraphOperation::new_binary(g0, g1)?,
        })
    }

    /// Creates a new `RelateOp` with a specified [`BoundaryNodeRule`].
    pub fn with_boundary_node_rule(
        g0: &'a Geometry,
        g1: &'a Geometry,
        boundary_node_rule: BoundaryNodeRule,
    ) -> GeosResult<Self> {
        Self::from_refs_with_rule(g0.as_ref(), g1.as_ref(), boundary_node_rule)
    }

    /// Creates a new `RelateOp` from borrowed [`GeometryRef`]s with a specified
    /// [`BoundaryNodeRule`].
    pub fn from_refs_with_rule(
        g0: GeometryRef<'a>,
        g1: GeometryRef<'a>,
        boundary_node_rule: BoundaryNodeRule,
    ) -> GeosResult<Self> {
        Ok(Self {
            op: GeometryGraphOperation::new_binary_with_rule(g0, g1, boundary_node_rule)?,
        })
    }

    /// Computes and returns the DE-9IM [`IntersectionMatrix`] for the input geometries
    /// (`RelateOp::getIntersectionMatrix`).
    pub fn get_intersection_matrix(&mut self) -> GeosResult<IntersectionMatrix> {
        let mut computer = RelateComputer::new(self.op.args_mut());
        computer.compute_im()
    }

    /// Returns the underlying [`GeometryGraphOperation`].
    #[inline]
    pub const fn graph_operation(&self) -> &GeometryGraphOperation<'a> {
        &self.op
    }

    /// Returns the input [`GeometryRef`] for argument `i` (`0` or `1`).
    #[inline]
    pub fn arg_geometry(&self, i: usize) -> Option<GeometryRef<'a>> {
        self.op.arg_geometry(i)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::GeometryFactory;

    fn gf() -> GeometryFactory {
        GeometryFactory::new()
    }

    fn pt(x: f64, y: f64) -> Geometry {
        gf().create_point_xy(CoordinateXY::new(x, y)).into()
    }

    fn line(coords: &[(f64, f64)]) -> Geometry {
        let seq = CoordinateSequence::from_xy(
            &coords
                .iter()
                .map(|&(x, y)| CoordinateXY::new(x, y))
                .collect::<Vec<_>>(),
        );
        gf().create_line_string(seq).unwrap().into()
    }

    fn poly(shell: &[(f64, f64)], holes: &[&[(f64, f64)]]) -> Geometry {
        let mk_ring = |pts: &[(f64, f64)]| {
            let seq = CoordinateSequence::from_xy(
                &pts.iter()
                    .map(|&(x, y)| CoordinateXY::new(x, y))
                    .collect::<Vec<_>>(),
            );
            gf().create_linear_ring(seq).unwrap()
        };
        let ext = mk_ring(shell);
        let ints = holes.iter().map(|h| mk_ring(h)).collect();
        gf().create_polygon(ext, ints).unwrap().into()
    }

    fn square(x0: f64, y0: f64, x1: f64, y1: f64) -> Geometry {
        poly(&[(x0, y0), (x1, y0), (x1, y1), (x0, y1), (x0, y0)], &[])
    }

    fn assert_relate(a: &Geometry, b: &Geometry, expected: &str) {
        let im = RelateOp::relate(a, b).unwrap();
        assert_eq!(im.to_string(), expected, "relate(a, b) mismatch");
        // DE-9IM transpose symmetry: relate(b, a) == relate(a, b)^T
        let im_rev = RelateOp::relate(b, a).unwrap();
        assert_eq!(
            im_rev,
            im.transposed(),
            "transpose symmetry mismatch: a->b={im}, b->a={im_rev}"
        );
    }

    fn assert_relate_rule(a: &Geometry, b: &Geometry, rule: BoundaryNodeRule, expected: &str) {
        let im = RelateOp::relate_with_rule(a, b, rule).unwrap();
        assert_eq!(im.to_string(), expected, "relate(a, b, {rule:?}) mismatch");
        let im_rev = RelateOp::relate_with_rule(b, a, rule).unwrap();
        assert_eq!(
            im_rev,
            im.transposed(),
            "transpose symmetry mismatch under {rule:?}: a->b={im}, b->a={im_rev}"
        );
    }

    #[test]
    fn relate_points_and_multipoints() {
        let p0 = pt(1.0, 2.0);
        let p1 = pt(1.0, 2.0);
        let p2 = pt(5.0, 6.0);
        assert_relate(&p0, &p1, "0FFFFFFF2");
        assert_relate(&p0, &p2, "FF0FFF0F2");

        let mp: Geometry = gf()
            .create_multi_point(vec![
                gf().create_point_xy(CoordinateXY::new(1.0, 2.0)),
                gf().create_point_xy(CoordinateXY::new(5.0, 6.0)),
            ])
            .into();
        assert_relate(&p0, &mp, "0FFFFF0F2");
        let im = RelateOp::relate(&p0, &mp).unwrap();
        assert!(im.is_within());
        assert!(!im.is_contains());
    }

    #[test]
    fn relate_empty_geometries() {
        let empty_pt: Geometry = gf().create_empty_point(false, false).into();
        let empty_line: Geometry = gf().create_empty_line_string(false, false).into();
        let empty_poly: Geometry = gf().create_empty_polygon(false, false).into();
        let p = pt(1.0, 1.0);
        let l = line(&[(0.0, 0.0), (10.0, 0.0)]);
        let s = square(0.0, 0.0, 10.0, 10.0);

        assert_relate(&empty_pt, &empty_poly, "FFFFFFFF2");
        assert_relate(&empty_pt, &p, "FFFFFF0F2");
        assert_relate(&empty_line, &l, "FFFFFF102");
        assert_relate(&empty_poly, &s, "FFFFFF212");
    }

    #[test]
    fn relate_lines_crossing_touching_overlapping_and_equal() {
        let h = line(&[(0.0, 0.0), (10.0, 0.0)]);
        let v = line(&[(5.0, -5.0), (5.0, 5.0)]);
        // Proper interior crossing
        assert_relate(&h, &v, "0F1FF0102");
        assert!(RelateOp::relate(&h, &v)
            .unwrap()
            .is_crosses(Dimension::L, Dimension::L));

        // T-junction: endpoint of v touches interior of h
        let t = line(&[(5.0, 0.0), (5.0, 5.0)]);
        assert_relate(&h, &t, "F01FF0102");
        assert!(RelateOp::relate(&h, &t)
            .unwrap()
            .is_touches(Dimension::L, Dimension::L));

        // Endpoints touch
        let cont = line(&[(10.0, 0.0), (20.0, 0.0)]);
        assert_relate(&h, &cont, "FF1F00102");

        // Partial collinear overlap
        let ov = line(&[(5.0, 0.0), (15.0, 0.0)]);
        assert_relate(&h, &ov, "1010F0102");
        assert!(RelateOp::relate(&h, &ov)
            .unwrap()
            .is_overlaps(Dimension::L, Dimension::L));

        // Equal lines (reversed vertex order)
        let h_rev = line(&[(10.0, 0.0), (0.0, 0.0)]);
        assert_relate(&h, &h_rev, "1FFF0FFF2");
        assert!(RelateOp::relate(&h, &h_rev)
            .unwrap()
            .is_equals(Dimension::L, Dimension::L));

        // Disjoint lines
        let far = line(&[(0.0, 10.0), (10.0, 10.0)]);
        assert_relate(&h, &far, "FF1FF0102");
        assert!(RelateOp::relate(&h, &far).unwrap().is_disjoint());
    }

    #[test]
    fn relate_boundary_node_rules_on_closed_line_and_junction() {
        let closed = line(&[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 10.0),
            (0.0, 10.0),
            (0.0, 0.0),
        ]);
        let corner = pt(0.0, 0.0);
        let far_pt = pt(50.0, 50.0);

        // Intersecting envelopes: corner (0,0) has valence 2 on closed ring.
        // Note: legacy GeometryGraph::insertBoundaryPoint tracks a single Boundary/Interior
        // state rather than exact valence counts, so under MultiValentEndPoint the first
        // endpoint sets Interior and the second keeps boundaryCount=1 -> Interior (matching
        // C++ GEOS 3.15.1 RelateOp verbatim).
        assert_relate_rule(&closed, &corner, BoundaryNodeRule::Mod2, "0F1FFFFF2");
        assert_relate_rule(&closed, &corner, BoundaryNodeRule::EndPoint, "FF10FFFF2");
        assert_relate_rule(
            &closed,
            &corner,
            BoundaryNodeRule::MultiValentEndPoint,
            "0F1FFFFF2",
        );
        assert_relate_rule(
            &closed,
            &corner,
            BoundaryNodeRule::MonoValentEndPoint,
            "0F1FFFFF2",
        );

        // Disjoint envelopes: computeDisjointIM uses BoundaryOp::hasBoundary (exact valences).
        assert_relate_rule(&closed, &far_pt, BoundaryNodeRule::Mod2, "FF1FFF0F2");
        assert_relate_rule(&closed, &far_pt, BoundaryNodeRule::EndPoint, "FF1FF00F2");
        assert_relate_rule(
            &closed,
            &far_pt,
            BoundaryNodeRule::MultiValentEndPoint,
            "FF1FF00F2",
        );
        assert_relate_rule(
            &closed,
            &far_pt,
            BoundaryNodeRule::MonoValentEndPoint,
            "FF1FFF0F2",
        );

        // MultiLineString Y-junction at (1,0) with valence 3 (outer endpoints have valence 1).
        let l1 = gf()
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
            ]))
            .unwrap();
        let l2 = gf()
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(2.0, 1.0),
            ]))
            .unwrap();
        let l3 = gf()
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(2.0, -1.0),
            ]))
            .unwrap();
        let mls: Geometry = gf().create_multi_line_string(vec![l1, l2, l3]).into();
        let junction = pt(1.0, 0.0);

        // Under Mod2 and EndPoint, valence 3 is Boundary and outer endpoints are Boundary.
        assert_relate_rule(&mls, &junction, BoundaryNodeRule::Mod2, "FF10F0FF2");
        assert_relate_rule(&mls, &junction, BoundaryNodeRule::EndPoint, "FF10F0FF2");
    }

    #[test]
    fn relate_line_and_polygon_cases() {
        let s = square(0.0, 0.0, 10.0, 10.0);

        // Line wholly inside polygon
        let inside = line(&[(2.0, 2.0), (8.0, 8.0)]);
        assert_relate(&inside, &s, "1FF0FF212");
        assert!(RelateOp::relate(&inside, &s).unwrap().is_within());

        // Line crossing polygon completely
        let crossing = line(&[(-5.0, 5.0), (15.0, 5.0)]);
        assert_relate(&crossing, &s, "101FF0212");
        assert!(RelateOp::relate(&crossing, &s)
            .unwrap()
            .is_crosses(Dimension::L, Dimension::A));

        // Line lying strictly along polygon boundary edge
        let on_edge = line(&[(2.0, 0.0), (8.0, 0.0)]);
        assert_relate(&on_edge, &s, "F1FF0F212");
        let im_edge = RelateOp::relate(&on_edge, &s).unwrap();
        assert!(im_edge.is_touches(Dimension::L, Dimension::A));
        assert!(im_edge.is_covered_by());
        assert!(!im_edge.is_within());

        // Line touching polygon at a single exterior vertex
        let touch_vtx = line(&[(-5.0, 0.0), (0.0, 0.0)]);
        assert_relate(&touch_vtx, &s, "FF1F00212");
        assert!(RelateOp::relate(&touch_vtx, &s)
            .unwrap()
            .is_touches(Dimension::L, Dimension::A));

        // Line starting on boundary and going inside
        let bdy_to_in = line(&[(0.0, 5.0), (5.0, 5.0)]);
        assert_relate(&bdy_to_in, &s, "1FF00F212");
        assert!(RelateOp::relate(&bdy_to_in, &s).unwrap().is_within());
    }

    #[test]
    fn relate_polygons_and_holes() {
        let a = square(0.0, 0.0, 10.0, 10.0);
        let b_equal = square(0.0, 0.0, 10.0, 10.0);
        let b_overlap = square(5.0, 5.0, 15.0, 15.0);
        let b_touch_edge = square(10.0, 0.0, 20.0, 10.0);
        let b_touch_vtx = square(10.0, 10.0, 20.0, 20.0);
        let b_disjoint = square(20.0, 20.0, 30.0, 30.0);
        let b_inner = square(2.0, 2.0, 8.0, 8.0);
        let b_inner_touch = square(0.0, 2.0, 8.0, 8.0);

        assert_relate(&a, &b_equal, "2FFF1FFF2");
        assert_relate(&a, &b_overlap, "212101212");
        assert_relate(&a, &b_touch_edge, "FF2F11212");
        assert_relate(&a, &b_touch_vtx, "FF2F01212");
        assert_relate(&a, &b_disjoint, "FF2FF1212");
        assert_relate(&a, &b_inner, "212FF1FF2");
        assert_relate(&a, &b_inner_touch, "212F11FF2");

        // Polygon with hole [3,7]^2
        let donut = poly(
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
            &[&[(3.0, 3.0), (7.0, 3.0), (7.0, 7.0), (3.0, 7.0), (3.0, 3.0)]],
        );
        // Point inside hole is exterior to donut
        assert_relate(&pt(5.0, 5.0), &donut, "FF0FFF212");
        // Point on hole boundary is on boundary of donut
        assert_relate(&pt(3.0, 5.0), &donut, "F0FFFF212");
        // Point between shell and hole is in interior of donut
        assert_relate(&pt(1.0, 1.0), &donut, "0FFFFF212");

        // Small square strictly inside the hole is disjoint from donut
        let in_hole = square(4.0, 4.0, 6.0, 6.0);
        assert_relate(&donut, &in_hole, "FF2FF1212");

        // Exact hole filler touches donut along entire hole boundary
        let hole_filler = square(3.0, 3.0, 7.0, 7.0);
        assert_relate(&donut, &hole_filler, "FF2F112F2");

        // MultiPolygon where one shell overlaps and one shell is completely isolated
        let mp: Geometry = gf()
            .create_multi_polygon(vec![
                gf().create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                    CoordinateXY::new(0.0, 0.0),
                    CoordinateXY::new(5.0, 0.0),
                    CoordinateXY::new(5.0, 5.0),
                    CoordinateXY::new(0.0, 5.0),
                    CoordinateXY::new(0.0, 0.0),
                ]))
                .unwrap(),
                gf().create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                    CoordinateXY::new(20.0, 20.0),
                    CoordinateXY::new(25.0, 20.0),
                    CoordinateXY::new(25.0, 25.0),
                    CoordinateXY::new(20.0, 25.0),
                    CoordinateXY::new(20.0, 20.0),
                ]))
                .unwrap(),
            ])
            .into();
        // Big square encloses the first shell completely and is disjoint from the second
        // (all edges are isolated; I(mp) does not intersect B(big)).
        let big = square(-1.0, -1.0, 10.0, 10.0);
        assert_relate(&mp, &big, "2F21F1212");

        // Self-intersecting bowtie line crossing a polygon + V-touch at polygon corner
        let bowtie = line(&[(0.0, 0.0), (10.0, 10.0), (10.0, 0.0), (0.0, 10.0)]);
        let center_box = square(3.0, 3.0, 7.0, 7.0);
        assert_relate(&bowtie, &center_box, "101FF0212");

        let v_touch = line(&[(-5.0, 5.0), (0.0, 0.0), (5.0, -5.0)]);
        assert_relate(&v_touch, &a, "F01FF0212");
        assert!(RelateOp::relate(&v_touch, &a)
            .unwrap()
            .is_touches(Dimension::L, Dimension::A));

        // RelateOp instance inspection
        let mut op = RelateOp::new(&a, &b_inner).unwrap();
        assert!(op.arg_geometry(0).is_some());
        assert!(op.arg_geometry(1).is_some());
        assert_eq!(op.graph_operation().args().len(), 2);
        assert_eq!(
            op.get_intersection_matrix().unwrap().to_string(),
            "212FF1FF2"
        );
    }

    #[test]
    fn relate_rejects_curved_and_is_multithread_deterministic() {
        let cs: Geometry = gf()
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        let p = pt(1.0, 1.0);
        assert!(RelateOp::relate(&cs, &p).is_err());

        // Multi-threaded determinism across 4 OS threads
        let donut = poly(
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
            &[&[(3.0, 3.0), (7.0, 3.0), (7.0, 7.0), (3.0, 7.0), (3.0, 3.0)]],
        );
        let slash = line(&[(-1.0, 5.0), (11.0, 5.0)]);
        let expected = RelateOp::relate(&donut, &slash).unwrap().to_string();
        assert_eq!(expected, "1F20F1102");

        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4)
                .map(|_| {
                    s.spawn(|| {
                        let mut out = Vec::with_capacity(20);
                        for _ in 0..20 {
                            out.push(RelateOp::relate(&donut, &slash).unwrap().to_string());
                        }
                        out
                    })
                })
                .collect();
            for h in handles {
                let res = h.join().unwrap();
                assert!(res.iter().all(|s| s == &expected));
            }
        });
    }
}
