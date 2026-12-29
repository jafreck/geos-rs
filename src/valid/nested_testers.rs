//! Spatially indexed nested-ring and nested-polygon testers matching GEOS 3.15.1:
//! - [`IndexedNestedHoleTester`] (`include/geos/operation/valid/IndexedNestedHoleTester.h`,
//!   `src/operation/valid/IndexedNestedHoleTester.cpp`)
//! - [`IndexedNestedPolygonTester`] (`include/geos/operation/valid/IndexedNestedPolygonTester.h`,
//!   `src/operation/valid/IndexedNestedPolygonTester.cpp`)

use crate::algorithm::{IndexedPointInAreaLocator, PointOnGeometryLocator};
use crate::core::{CoordinateXY, Location};
use crate::geom::{GeometryRef, LinearRing, MultiPolygon, Polygon};
use crate::index::TemplateSTRtree;

use crate::valid::polygon_topology::PolygonTopologyAnalyzer;

// ============================================================================
// IndexedNestedHoleTester
// ============================================================================

/// Tests whether any hole of a [`Polygon`] is nested inside another hole, using a
/// [`TemplateSTRtree`] spatial index (`geos::operation::valid::IndexedNestedHoleTester`).
#[derive(Debug)]
pub struct IndexedNestedHoleTester<'a> {
    polygon: &'a Polygon,
    index: TemplateSTRtree<usize>,
    nested_pt: CoordinateXY,
}

impl<'a> IndexedNestedHoleTester<'a> {
    /// Constructs a tester for `polygon` and indexes all of its interior rings.
    pub fn new(polygon: &'a Polygon) -> Self {
        let num_holes = polygon.num_interior_rings();
        let mut index = TemplateSTRtree::with_capacities(
            TemplateSTRtree::<usize>::DEFAULT_NODE_CAPACITY,
            num_holes,
        )
        .unwrap_or_else(|_| TemplateSTRtree::new());

        for (i, hole) in polygon.interior_rings().iter().enumerate() {
            index.insert(hole.envelope_internal(), i);
        }
        index.build();

        Self {
            polygon,
            index,
            nested_pt: CoordinateXY::NULL,
        }
    }

    /// Returns a 2D point on a nested hole, or `CoordinateXY::NULL` if none was found
    /// (`IndexedNestedHoleTester::getNestedPoint`).
    #[inline]
    pub const fn nested_point(&self) -> &CoordinateXY {
        &self.nested_pt
    }

    /// Returns a 2D point on a nested hole as `Option<CoordinateXY>`.
    #[inline]
    pub fn nested_point_opt(&self) -> Option<CoordinateXY> {
        if self.nested_pt.is_null() {
            None
        } else {
            Some(self.nested_pt)
        }
    }

    /// Tests whether any hole is nested (contained) within another hole
    /// (`IndexedNestedHoleTester::isNested`).
    ///
    /// If `true`, [`Self::nested_point`] is set to the first vertex of the nested hole.
    pub fn is_nested(&mut self) -> bool {
        let holes = self.polygon.interior_rings();
        let mut found: Option<CoordinateXY> = None;

        for (i, hole) in holes.iter().enumerate() {
            if hole.is_empty() {
                continue;
            }
            let hole_env = hole.envelope_internal();
            self.index.query_built_while(hole_env, |&test_idx| {
                if i == test_idx {
                    return true;
                }
                let test_hole = &holes[test_idx];
                // Hole is not fully covered by test_hole's envelope, so cannot be nested.
                if !test_hole.envelope_internal().covers(hole_env) {
                    return true;
                }
                // Check nesting via point-in-ring test (and incident edge topology if on boundary).
                if PolygonTopologyAnalyzer::is_ring_nested(hole, test_hole) {
                    found = Some(hole.coordinates_ro().get_xy(0));
                    return false;
                }
                true
            });

            if let Some(pt) = found {
                self.nested_pt = pt;
                return true;
            }
        }
        false
    }
}

// ============================================================================
// IndexedNestedPolygonTester
// ============================================================================

/// Tests whether any component [`Polygon`] of a [`MultiPolygon`] is nested inside
/// another component polygon (outside of any hole), using a [`TemplateSTRtree`] and
/// lazy per-polygon [`IndexedPointInAreaLocator`]s
/// (`geos::operation::valid::IndexedNestedPolygonTester`).
#[derive(Debug)]
pub struct IndexedNestedPolygonTester<'a> {
    multi_poly: &'a MultiPolygon,
    index: TemplateSTRtree<usize>,
    locators: Vec<Option<IndexedPointInAreaLocator>>,
    nested_pt: CoordinateXY,
}

impl<'a> IndexedNestedPolygonTester<'a> {
    /// Constructs a tester for `multi_poly` and indexes all component polygons.
    pub fn new(multi_poly: &'a MultiPolygon) -> Self {
        let num_polys = multi_poly.num_geometries();
        let mut index = TemplateSTRtree::with_capacities(
            TemplateSTRtree::<usize>::DEFAULT_NODE_CAPACITY,
            num_polys,
        )
        .unwrap_or_else(|_| TemplateSTRtree::new());

        for (i, poly) in multi_poly.geometries().iter().enumerate() {
            index.insert(poly.envelope_internal(), i);
        }
        index.build();

        Self {
            multi_poly,
            index,
            locators: vec![None; num_polys],
            nested_pt: CoordinateXY::NULL,
        }
    }

    /// Returns a 2D point on a nested polygon, or `CoordinateXY::NULL` if none was found
    /// (`IndexedNestedPolygonTester::getNestedPoint`).
    #[inline]
    pub const fn nested_point(&self) -> &CoordinateXY {
        &self.nested_pt
    }

    /// Returns a 2D point on a nested polygon as `Option<CoordinateXY>`.
    #[inline]
    pub fn nested_point_opt(&self) -> Option<CoordinateXY> {
        if self.nested_pt.is_null() {
            None
        } else {
            Some(self.nested_pt)
        }
    }

    /// Tests whether any polygon in the [`MultiPolygon`] is nested inside another polygon
    /// (`IndexedNestedPolygonTester::isNested`).
    ///
    /// A polygon lying strictly inside a hole of another polygon is valid and returns `false`.
    /// If `true`, [`Self::nested_point`] is set to a witness coordinate of the nested shell.
    pub fn is_nested(&mut self) -> bool {
        let polys = self.multi_poly.geometries();
        let index = &self.index;
        let locators = &mut self.locators;
        let mut found: Option<CoordinateXY> = None;

        for (i, poly) in polys.iter().enumerate() {
            if poly.is_empty() {
                continue;
            }
            let shell = poly.exterior_ring();
            let poly_env = poly.envelope_internal();

            index.query_built_while(poly_env, |&outer_idx| {
                if i == outer_idx {
                    return true;
                }
                let possible_outer = &polys[outer_idx];
                // If polygon envelope is not fully covered by candidate, it cannot be nested.
                if !possible_outer.envelope_internal().covers(poly_env) {
                    return true;
                }

                let locator = locators[outer_idx].get_or_insert_with(|| {
                    IndexedPointInAreaLocator::from_ref(GeometryRef::Polygon(possible_outer))
                        .expect("Polygon contains no curved types")
                });

                if let Some(pt) = Self::find_nested_point(shell, possible_outer, locator) {
                    found = Some(pt);
                    return false;
                }
                true
            });

            if let Some(pt) = found {
                self.nested_pt = pt;
                return true;
            }
        }
        false
    }

    fn find_nested_point(
        shell: &LinearRing,
        possible_outer_poly: &Polygon,
        locator: &IndexedPointInAreaLocator,
    ) -> Option<CoordinateXY> {
        let shell_coords = shell.coordinates_ro();
        if shell_coords.is_empty() {
            return None;
        }

        // Fast path: check first two shell vertices with the indexed point-in-area locator.
        let shell_pt0 = shell_coords.get_xy(0);
        match locator.locate(&shell_pt0) {
            Location::Exterior => return None,
            Location::Interior => return Some(shell_pt0),
            Location::Boundary | Location::None => {}
        }

        if shell_coords.len() >= 2 {
            let shell_pt1 = shell_coords.get_xy(1);
            match locator.locate(&shell_pt1) {
                Location::Exterior => return None,
                Location::Interior => return Some(shell_pt1),
                Location::Boundary | Location::None => {}
            }
        }

        // Both tested shell points lie on the boundary of possible_outer_poly; resolve
        // nesting via the topology of the incident shell edge.
        Self::find_incident_segment_nested_point(shell, possible_outer_poly)
    }

    /// Finds a point of a shell segment lying inside `poly`, if any
    /// (`IndexedNestedPolygonTester::findIncidentSegmentNestedPoint`).
    ///
    /// Assumes `shell` touches `poly` only at shell vertices and does not cross `poly`.
    fn find_incident_segment_nested_point(
        shell: &LinearRing,
        poly: &Polygon,
    ) -> Option<CoordinateXY> {
        let poly_shell = poly.exterior_ring();
        if poly_shell.is_empty() {
            return None;
        }

        if !PolygonTopologyAnalyzer::is_ring_nested(shell, poly_shell) {
            return None;
        }

        // If the shell is contained inside a hole of poly, nesting is valid.
        let shell_env = shell.envelope_internal();
        for hole in poly.interior_rings() {
            if hole.envelope_internal().covers(shell_env)
                && PolygonTopologyAnalyzer::is_ring_nested(shell, hole)
            {
                return None;
            }
        }

        // Contained in poly's exterior ring and not in any hole => invalid nested shell.
        Some(shell.coordinates_ro().get_xy(0))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateSequence;
    use crate::geom::GeometryFactory;

    fn make_ring(gf: &GeometryFactory, pts: &[(f64, f64)]) -> LinearRing {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_linear_ring(CoordinateSequence::from_xy(&coords))
            .unwrap()
    }

    fn make_poly(gf: &GeometryFactory, shell: &[(f64, f64)], holes: &[&[(f64, f64)]]) -> Polygon {
        let shell_ring = make_ring(gf, shell);
        let hole_rings = holes.iter().map(|h| make_ring(gf, h)).collect();
        gf.create_polygon(shell_ring, hole_rings).unwrap()
    }

    #[test]
    fn nested_hole_tester_disjoint_touching_and_nested() {
        let gf = GeometryFactory::new();
        let outer = [
            (0.0, 0.0),
            (20.0, 0.0),
            (20.0, 20.0),
            (0.0, 20.0),
            (0.0, 0.0),
        ];

        // Disjoint + single-vertex externally touching holes -> NOT nested
        let poly_ok = make_poly(
            &gf,
            &outer,
            &[
                &[(1.0, 1.0), (5.0, 1.0), (5.0, 5.0), (1.0, 5.0), (1.0, 1.0)],
                &[(5.0, 5.0), (9.0, 5.0), (9.0, 9.0), (5.0, 9.0), (5.0, 5.0)],
            ],
        );
        let mut tester_ok = IndexedNestedHoleTester::new(&poly_ok);
        assert!(!tester_ok.is_nested());
        assert_eq!(tester_ok.nested_point_opt(), None);

        // Strictly nested hole -> nested
        let poly_nested = make_poly(
            &gf,
            &outer,
            &[
                &[
                    (2.0, 2.0),
                    (12.0, 2.0),
                    (12.0, 12.0),
                    (2.0, 12.0),
                    (2.0, 2.0),
                ],
                &[(4.0, 4.0), (8.0, 4.0), (8.0, 8.0), (4.0, 8.0), (4.0, 4.0)],
            ],
        );
        let mut tester_nested = IndexedNestedHoleTester::new(&poly_nested);
        assert!(tester_nested.is_nested());
        assert_eq!(
            tester_nested.nested_point_opt(),
            Some(CoordinateXY::new(4.0, 4.0))
        );

        // Nested hole touching outer hole at a single vertex (2, 2) -> nested
        let poly_touch_nested = make_poly(
            &gf,
            &outer,
            &[
                &[
                    (2.0, 2.0),
                    (12.0, 2.0),
                    (12.0, 12.0),
                    (2.0, 12.0),
                    (2.0, 2.0),
                ],
                &[(2.0, 2.0), (6.0, 3.0), (3.0, 6.0), (2.0, 2.0)],
            ],
        );
        let mut tester_tn = IndexedNestedHoleTester::new(&poly_touch_nested);
        assert!(tester_tn.is_nested());
        assert_eq!(
            tester_tn.nested_point_opt(),
            Some(CoordinateXY::new(2.0, 2.0))
        );
    }

    #[test]
    fn nested_polygon_tester_island_in_hole_vs_invalid_nesting() {
        let gf = GeometryFactory::new();

        // Outer polygon [0, 20]^2 with hole [4, 16]^2
        let outer_with_hole = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (20.0, 0.0),
                (20.0, 20.0),
                (0.0, 20.0),
                (0.0, 0.0),
            ],
            &[&[
                (4.0, 4.0),
                (16.0, 4.0),
                (16.0, 16.0),
                (4.0, 16.0),
                (4.0, 4.0),
            ]],
        );
        // Island strictly inside hole -> VALID
        let island = make_poly(
            &gf,
            &[
                (6.0, 6.0),
                (14.0, 6.0),
                (14.0, 14.0),
                (6.0, 14.0),
                (6.0, 6.0),
            ],
            &[],
        );
        // Island touching hole boundary at two discrete vertices (4, 4) and (16, 16)
        // without sharing an edge (exercises find_incident_segment_nested_point) -> VALID
        let island_touching_hole = make_poly(
            &gf,
            &[(4.0, 4.0), (16.0, 16.0), (6.0, 12.0), (4.0, 4.0)],
            &[],
        );

        let mp_island = gf.create_multi_polygon(vec![outer_with_hole.clone(), island]);
        let mut t_island = IndexedNestedPolygonTester::new(&mp_island);
        assert!(!t_island.is_nested());
        assert_eq!(t_island.nested_point_opt(), None);

        let mp_touch_hole =
            gf.create_multi_polygon(vec![outer_with_hole.clone(), island_touching_hole]);
        let mut t_touch_hole = IndexedNestedPolygonTester::new(&mp_touch_hole);
        assert!(!t_touch_hole.is_nested());

        // Polygon strictly inside solid exterior band [1, 3]^2 -> INVALID
        let nested_in_band = make_poly(
            &gf,
            &[(1.0, 1.0), (3.0, 1.0), (3.0, 3.0), (1.0, 3.0), (1.0, 1.0)],
            &[],
        );
        let mp_bad = gf.create_multi_polygon(vec![outer_with_hole.clone(), nested_in_band]);
        let mut t_bad = IndexedNestedPolygonTester::new(&mp_bad);
        assert!(t_bad.is_nested());
        assert_eq!(t_bad.nested_point_opt(), Some(CoordinateXY::new(1.0, 1.0)));

        // Triangle inside solid polygon touching shell at first TWO vertices (0,0) and (10,10)
        // without sharing an edge -> forces find_incident_segment_nested_point -> INVALID
        let solid = make_poly(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
            &[],
        );
        let inner_touch2 = make_poly(
            &gf,
            &[(0.0, 0.0), (10.0, 10.0), (2.0, 8.0), (0.0, 0.0)],
            &[],
        );
        let mp_touch2 = gf.create_multi_polygon(vec![solid, inner_touch2]);
        let mut t_touch2 = IndexedNestedPolygonTester::new(&mp_touch2);
        assert!(t_touch2.is_nested());
        assert_eq!(
            t_touch2.nested_point_opt(),
            Some(CoordinateXY::new(0.0, 0.0))
        );
    }

    #[test]
    fn nested_testers_handle_100_holes_efficiently() {
        let gf = GeometryFactory::new();
        let shell = make_ring(
            &gf,
            &[
                (-1.0, -1.0),
                (101.0, -1.0),
                (101.0, 101.0),
                (-1.0, 101.0),
                (-1.0, -1.0),
            ],
        );
        let mut holes = Vec::with_capacity(100);
        for gx in 0..10 {
            for gy in 0..10 {
                let x0 = (gx * 10) as f64 + 1.0;
                let y0 = (gy * 10) as f64 + 1.0;
                holes.push(make_ring(
                    &gf,
                    &[
                        (x0, y0),
                        (x0 + 5.0, y0),
                        (x0 + 5.0, y0 + 5.0),
                        (x0, y0 + 5.0),
                        (x0, y0),
                    ],
                ));
            }
        }
        let poly = gf.create_polygon(shell, holes).unwrap();
        let mut tester = IndexedNestedHoleTester::new(&poly);
        assert!(!tester.is_nested());
    }
}
