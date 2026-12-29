//! STRtree-accelerated hole-to-shell assignment (`geos::operation::polygonize::HoleAssigner`)
//! matching GEOS 3.15.1 (`include/geos/operation/polygonize/HoleAssigner.h` and
//! `src/operation/polygonize/HoleAssigner.cpp`).

use crate::core::Envelope;
use crate::index::TemplateSTRtree;

use crate::polygonize::edge_ring::EdgeRing;
use crate::polygonize::graph::EdgeRingId;

/// Assigns hole [`EdgeRing`]s to their innermost enclosing shell [`EdgeRing`]s during
/// polygonization using a [`TemplateSTRtree`] spatial index
/// (`geos::operation::polygonize::HoleAssigner`).
#[derive(Debug)]
pub struct HoleAssigner {
    shell_index: TemplateSTRtree<EdgeRingId>,
}

impl HoleAssigner {
    /// Builds a [`HoleAssigner`] indexing all `shells` by their bounding envelopes.
    pub fn new(shells: &[EdgeRingId], rings: &[EdgeRing]) -> Self {
        let mut shell_index = TemplateSTRtree::<EdgeRingId>::with_capacities(10, shells.len())
            .expect("node capacity 10 is always valid");
        for &shell_id in shells {
            shell_index.insert(rings[shell_id.index()].envelope(), shell_id);
        }
        shell_index.build();
        Self { shell_index }
    }

    /// Assigns every hole in `holes` to its innermost containing shell in `shells`
    /// (`HoleAssigner::assignHolesToShells`).
    ///
    /// Holes not contained by any shell remain unassigned (outer holes with `shell() == None`).
    pub fn assign_holes_to_shells(
        holes: &[EdgeRingId],
        shells: &[EdgeRingId],
        rings: &mut [EdgeRing],
    ) {
        if holes.is_empty() || shells.is_empty() {
            return;
        }
        let assigner = Self::new(shells, rings);
        assigner.assign_holes(holes, rings);
    }

    /// Assigns all `holes` using this pre-built spatial index.
    pub fn assign_holes(&self, holes: &[EdgeRingId], rings: &mut [EdgeRing]) {
        for &hole_id in holes {
            self.assign_hole_to_shell(hole_id, rings);
        }
    }

    /// Finds the innermost containing shell for `hole_id` and attaches the hole to it.
    pub fn assign_hole_to_shell(&self, hole_id: EdgeRingId, rings: &mut [EdgeRing]) {
        if let Some(shell_id) = self.find_edge_ring_containing(hole_id, rings) {
            EdgeRing::add_hole_ring(shell_id, hole_id, rings);
        }
    }

    /// Queries candidate shell handles whose bounding envelopes intersect `ring_env`
    /// (`HoleAssigner::findShells`).
    pub fn find_shells(&self, ring_env: &Envelope) -> Vec<EdgeRingId> {
        let mut shells = Vec::new();
        self.shell_index.query_built_with(ring_env, |&shell_id| {
            shells.push(shell_id);
        });
        shells
    }

    /// Finds the innermost containing shell for `test_id`, or `None` if none contains it
    /// (`HoleAssigner::findEdgeRingContaining`).
    pub fn find_edge_ring_containing(
        &self,
        test_id: EdgeRingId,
        rings: &[EdgeRing],
    ) -> Option<EdgeRingId> {
        let env = rings[test_id.index()].envelope();
        let candidate_shells = self.find_shells(env);
        rings[test_id.index()].find_edge_ring_containing(&candidate_shells, rings)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::{Curve, CurveBuilder, GeometryFactory};

    fn xy(x: f64, y: f64) -> CoordinateXY {
        CoordinateXY::new(x, y)
    }

    fn make_rect_ring(
        gf: &GeometryFactory,
        x0: f64,
        y0: f64,
        x1: f64,
        y1: f64,
        ccw: bool,
    ) -> EdgeRing {
        let pts = if ccw {
            vec![xy(x0, y0), xy(x1, y0), xy(x1, y1), xy(x0, y1), xy(x0, y0)]
        } else {
            vec![xy(x0, y0), xy(x0, y1), xy(x1, y1), xy(x1, y0), xy(x0, y0)]
        };
        let lr = gf
            .create_linear_ring(CoordinateSequence::from_xy(&pts))
            .unwrap();
        let mut er = EdgeRing::from_curve(Curve::LinearRing(lr));
        er.compute_valid();
        er.compute_hole();
        er
    }

    #[test]
    fn hole_assigner_picks_innermost_enclosing_shell() {
        let gf = GeometryFactory::new();

        // Three concentric shells: S0 [0..100], S1 [10..90], S2 [20..80]
        // Plus disjoint shell S3 [200..250]
        // Holes:
        //   H_outer [0..100] CCW (same envelope as S0 -> NOT properly contained -> outer hole!)
        //   H_in_s0 [2..8]x[2..8] CCW -> inside S0 only
        //   H_in_s1 [12..18]x[12..18] CCW -> inside S0 and S1 -> innermost is S1
        //   H_in_s2 [30..70]x[30..70] CCW -> inside S0, S1, S2 -> innermost is S2
        //   H_in_s3 [210..240]x[210..240] CCW -> inside S3
        let mut rings = vec![
            make_rect_ring(&gf, 0.0, 0.0, 100.0, 100.0, false), // 0: S0
            make_rect_ring(&gf, 10.0, 10.0, 90.0, 90.0, false), // 1: S1
            make_rect_ring(&gf, 20.0, 20.0, 80.0, 80.0, false), // 2: S2
            make_rect_ring(&gf, 200.0, 200.0, 250.0, 250.0, false), // 3: S3
            make_rect_ring(&gf, 0.0, 0.0, 100.0, 100.0, true),  // 4: H_outer
            make_rect_ring(&gf, 2.0, 2.0, 8.0, 8.0, true),      // 5: H_in_s0
            make_rect_ring(&gf, 12.0, 12.0, 18.0, 18.0, true),  // 6: H_in_s1
            make_rect_ring(&gf, 30.0, 30.0, 70.0, 70.0, true),  // 7: H_in_s2
            make_rect_ring(&gf, 210.0, 210.0, 240.0, 240.0, true), // 8: H_in_s3
        ];

        let shells: Vec<EdgeRingId> = (0..4).map(EdgeRingId::new).collect();
        let holes: Vec<EdgeRingId> = (4..9).map(EdgeRingId::new).collect();

        HoleAssigner::assign_holes_to_shells(&holes, &shells, &mut rings);

        assert!(rings[4].is_outer_hole());
        assert_eq!(rings[4].shell(), None);
        assert_eq!(rings[5].shell(), Some(EdgeRingId::new(0)));
        assert_eq!(rings[6].shell(), Some(EdgeRingId::new(1)));
        assert_eq!(rings[7].shell(), Some(EdgeRingId::new(2)));
        assert_eq!(rings[8].shell(), Some(EdgeRingId::new(3)));

        for ring in rings.iter_mut().take(4) {
            assert_eq!(ring.holes().len(), 1);
            let poly = ring.get_polygon().unwrap().unwrap();
            assert_eq!(poly.num_interior_rings(), 1);
        }
    }

    #[test]
    fn hole_assigner_curved_shell_with_linear_hole() {
        let gf = GeometryFactory::new();

        // Large D-shaped curved shell: chord (0,0)-(0,10) + semicircle (0,10)-(5,5)-(0,0) (CW)
        let mut cb = CurveBuilder::new(gf, false, false);
        cb.add_sequence(
            &CoordinateSequence::from_xy(&[xy(0.0, 0.0), xy(0.0, 10.0)]),
            false,
        );
        cb.add_sequence(
            &CoordinateSequence::from_xy(&[xy(0.0, 10.0), xy(5.0, 5.0), xy(0.0, 0.0)]),
            true,
        );
        let d_curve = cb.into_geometry().unwrap();
        let mut curved_shell = EdgeRing::from_curve(d_curve);
        curved_shell.compute_valid();
        curved_shell.compute_hole();
        assert!(curved_shell.is_valid());
        assert!(!curved_shell.is_hole());

        // Small CCW square hole inside the D-shape, and one outside the curved boundary
        let hole_inside = make_rect_ring(&gf, 1.0, 4.0, 3.0, 6.0, true);
        let hole_outside = make_rect_ring(&gf, 4.0, 8.5, 4.8, 9.5, true);

        let mut rings = vec![curved_shell, hole_inside, hole_outside];
        let shells = vec![EdgeRingId::new(0)];
        let holes = vec![EdgeRingId::new(1), EdgeRingId::new(2)];

        HoleAssigner::assign_holes_to_shells(&holes, &shells, &mut rings);

        assert_eq!(rings[1].shell(), Some(EdgeRingId::new(0)));
        assert_eq!(rings[2].shell(), None);
        assert!(rings[2].is_outer_hole());

        let surf = rings[0].get_polygon().unwrap().unwrap();
        assert!(surf.has_curved_types());
        assert_eq!(surf.num_interior_rings(), 1);
    }

    #[test]
    fn hole_assigner_scales_across_400_grid_cells() {
        let gf = GeometryFactory::new();
        let mut rings = Vec::with_capacity(800);
        let mut shells = Vec::with_capacity(400);
        let mut holes = Vec::with_capacity(400);

        for row in 0..20 {
            for col in 0..20 {
                let x0 = (col * 10) as f64;
                let y0 = (row * 10) as f64;
                let sid = EdgeRingId::new(rings.len());
                rings.push(make_rect_ring(&gf, x0, y0, x0 + 8.0, y0 + 8.0, false));
                shells.push(sid);

                let hid = EdgeRingId::new(rings.len());
                rings.push(make_rect_ring(
                    &gf,
                    x0 + 2.0,
                    y0 + 2.0,
                    x0 + 6.0,
                    y0 + 6.0,
                    true,
                ));
                holes.push(hid);
            }
        }

        HoleAssigner::assign_holes_to_shells(&holes, &shells, &mut rings);

        for (s, h) in shells.iter().zip(&holes) {
            assert_eq!(rings[h.index()].shell(), Some(*s));
            assert_eq!(rings[s.index()].holes().len(), 1);
        }
    }
}
