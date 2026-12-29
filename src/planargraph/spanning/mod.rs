//! Kruskal Minimum Spanning Tree (MST) over curves matching GEOS 3.15.1
//! (`include/geos/operation/spanning/SpanningTree.h` and
//! `src/operation/spanning/SpanningTree.cpp`).

use std::collections::HashMap;

use crate::core::{CoordKey2D, CoordinateXY};
use crate::geom::{Curve, CurveRef, Geometry};

/// Internal weighted edge representation for Kruskal's algorithm.
#[derive(Debug, Clone, Copy)]
struct MstEdge {
    u: usize,
    v: usize,
    weight: f64,
    original_index: usize,
}

/// Disjoint-set (Union-Find) data structure with union by rank and iterative path compression.
#[derive(Debug)]
struct UnionFind {
    parent: Vec<usize>,
    rank: Vec<u32>,
}

impl UnionFind {
    fn new(n: usize) -> Self {
        Self {
            parent: (0..n).collect(),
            rank: vec![0; n],
        }
    }

    fn find(&mut self, mut i: usize) -> usize {
        let mut root = i;
        while self.parent[root] != root {
            root = self.parent[root];
        }
        while self.parent[i] != root {
            let next = self.parent[i];
            self.parent[i] = root;
            i = next;
        }
        root
    }

    fn unite(&mut self, i: usize, j: usize) -> bool {
        let root_i = self.find(i);
        let root_j = self.find(j);
        if root_i == root_j {
            return false;
        }
        if self.rank[root_i] < self.rank[root_j] {
            self.parent[root_i] = root_j;
        } else if self.rank[root_i] > self.rank[root_j] {
            self.parent[root_j] = root_i;
        } else {
            self.parent[root_i] = root_j;
            self.rank[root_j] += 1;
        }
        true
    }
}

/// Maps 2D endpoint coordinates to contiguous zero-based node indices.
#[derive(Debug, Default)]
struct NodeMapping {
    coord_to_id: HashMap<CoordKey2D, usize>,
}

impl NodeMapping {
    fn get_id(&mut self, coord: CoordinateXY) -> usize {
        let key = CoordKey2D::from_coord(&coord);
        let next_id = self.coord_to_id.len();
        *self.coord_to_id.entry(key).or_insert(next_id)
    }

    #[inline]
    fn len(&self) -> usize {
        self.coord_to_id.len()
    }
}

/// Constructs a Minimum Spanning Tree (or Minimum Spanning Forest for disconnected inputs)
/// from a set of curves using Kruskal's algorithm (`geos::operation::spanning::SpanningTree`).
///
/// The nodes of the graph are the 2D endpoints of the curves; coincident 2D endpoints share
/// the same node. Edge weights are the curves' lengths (`Curve::length()`). Empty curves,
/// `None` entries, and closed curves whose start and end coordinates are 2D-equal are
/// ignored and receive component ID `0` in the output.
#[derive(Debug, Clone, Copy, Default)]
pub struct SpanningTree;

impl SpanningTree {
    /// Computes the Minimum Spanning Tree / Forest of `curves` (`SpanningTree::mst`).
    ///
    /// Returns a `Vec<usize>` of length `curves.len()`:
    /// - `0` if the corresponding curve is not in the MST (or is `None`, empty, or closed).
    /// - A 1-based component ID (`>= 1`) identifying the connected MST subtree to which
    ///   each selected edge belongs.
    pub fn mst(curves: &[Option<CurveRef<'_>>]) -> Vec<usize> {
        let mut result = vec![0usize; curves.len()];
        if curves.is_empty() {
            return result;
        }

        let mut mapping = NodeMapping::default();
        let mut edges: Vec<MstEdge> = Vec::new();

        for (i, maybe_curve) in curves.iter().enumerate() {
            let Some(curve) = maybe_curve else {
                continue;
            };
            if curve.is_empty() {
                continue;
            }
            let (Some(start_coord), Some(end_coord)) =
                (curve.start_coordinate(), curve.end_coordinate())
            else {
                continue;
            };

            // Ignore zero-length / closed loop edges (where start == end in 2D).
            if start_coord.equals_2d(&end_coord) {
                continue;
            }

            let u = mapping.get_id(start_coord);
            let v = mapping.get_id(end_coord);
            let weight = curve.length();

            edges.push(MstEdge {
                u,
                v,
                weight,
                original_index: i,
            });
        }

        if edges.is_empty() {
            return result;
        }

        // Sort edges by ascending length (breaking ties deterministically by input index).
        edges.sort_by(|a, b| {
            a.weight
                .total_cmp(&b.weight)
                .then_with(|| a.original_index.cmp(&b.original_index))
        });

        // Kruskal's algorithm.
        let mut uf = UnionFind::new(mapping.len());
        let mut tree_edges: Vec<MstEdge> = Vec::new();

        for edge in edges {
            if uf.unite(edge.u, edge.v) {
                tree_edges.push(edge);
            }
        }

        // Assign 1-based component IDs in order of encounter in `tree_edges`.
        let mut component_id: usize = 0;
        let mut root_to_component_id: HashMap<usize, usize> = HashMap::new();

        for edge in tree_edges {
            let root = uf.find(edge.u);
            let cid = *root_to_component_id.entry(root).or_insert_with(|| {
                component_id += 1;
                component_id
            });
            result[edge.original_index] = cid;
        }

        result
    }

    /// Convenience wrapper over a slice of owned [`Curve`]s.
    pub fn mst_curves(curves: &[Curve]) -> Vec<usize> {
        let refs: Vec<Option<CurveRef<'_>>> = curves.iter().map(|c| Some(c.as_ref())).collect();
        Self::mst(&refs)
    }

    /// Convenience wrapper over a slice of [`Geometry`] values matching C API
    /// `GEOSMinimumSpanningTree`: only `LineString`, `CircularString`, and `CompoundCurve`
    /// inputs participate as edges; all other geometry types are ignored (mapped to `0`).
    pub fn mst_geometries(geoms: &[Geometry]) -> Vec<usize> {
        let refs: Vec<Option<CurveRef<'_>>> = geoms
            .iter()
            .map(|g| match g {
                Geometry::LineString(ls) => Some(CurveRef::LineString(ls)),
                Geometry::CircularString(cs) => Some(CurveRef::CircularString(cs)),
                Geometry::CompoundCurve(cc) => Some(CurveRef::CompoundCurve(cc)),
                _ => None,
            })
            .collect();
        Self::mst(&refs)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::GeometryFactory;

    fn make_ls(gf: &GeometryFactory, pts: &[(f64, f64)]) -> Geometry {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_line_string(CoordinateSequence::from_xy(&coords))
            .unwrap()
            .into()
    }

    #[test]
    fn empty_and_non_curve_inputs_return_zeros() {
        let gf = GeometryFactory::new();
        assert!(SpanningTree::mst(&[]).is_empty());
        assert!(SpanningTree::mst_geometries(&[]).is_empty());

        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        let empty_ls: Geometry = gf.create_empty_line_string(false, false).into();
        let closed_ls = make_ls(&gf, &[(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (0.0, 0.0)]);
        assert_eq!(
            SpanningTree::mst_geometries(&[pt, empty_ls, closed_ls]),
            vec![0, 0, 0]
        );
    }

    #[test]
    fn kruskal_selects_minimum_weight_edges_in_triangle_and_square() {
        let gf = GeometryFactory::new();
        // Right triangle with legs 3, 4 and hypotenuse 5
        let hyp = make_ls(&gf, &[(0.0, 0.0), (3.0, 4.0)]); // length 5
        let leg1 = make_ls(&gf, &[(0.0, 0.0), (3.0, 0.0)]); // length 3
        let leg2 = make_ls(&gf, &[(3.0, 0.0), (3.0, 4.0)]); // length 4

        let res = SpanningTree::mst_geometries(&[hyp, leg1, leg2]);
        assert_eq!(res, vec![0, 1, 1]);
    }

    #[test]
    fn disconnected_forest_assigns_distinct_component_ids() {
        let gf = GeometryFactory::new();
        // Component A: edges of length 10 and 12 (plus cycle edge 20)
        let a1 = make_ls(&gf, &[(0.0, 0.0), (10.0, 0.0)]);
        let a2 = make_ls(&gf, &[(10.0, 0.0), (10.0, 12.0)]);
        let a3 = make_ls(&gf, &[(0.0, 0.0), (10.0, 12.0)]); // ~15.62, dropped
                                                            // Component B: shorter edge of length 1 -> gets component ID 1 because it's sorted first
        let b1 = make_ls(&gf, &[(100.0, 0.0), (101.0, 0.0)]);
        // Non-curve entry in the middle
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(50.0, 50.0)).into();

        let res = SpanningTree::mst_geometries(&[a1, a2, a3, pt, b1]);
        assert_eq!(res, vec![2, 2, 0, 0, 1]);
    }

    #[test]
    fn handles_circular_string_arc_length_and_negative_zero_endpoints() {
        let gf = GeometryFactory::new();
        // Semicircle from (0,0) through (1,1) to (2,0): arc length = pi (~3.14159)
        let arc: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        // Straight chord from (+0,0) to (2,0): length = 2.0 (shorter -> wins!)
        let chord = make_ls(&gf, &[(0.0, 0.0), (2.0, 0.0)]);
        // Detour from (2,0) to (3,0): length = 1.0
        let tail = make_ls(&gf, &[(2.0, 0.0), (3.0, 0.0)]);

        let res = SpanningTree::mst_geometries(&[arc, chord, tail]);
        assert_eq!(res, vec![0, 1, 1]);
    }

    #[test]
    fn grid_mst_selects_v_minus_1_edges_and_compound_curve_works() {
        let gf = GeometryFactory::new();
        // 10x10 grid = 100 vertices -> MST must select exactly 99 edges in 1 component
        let mut curves: Vec<Curve> = Vec::new();
        let n = 10usize;
        for y in 0..n {
            for x in 0..n {
                if x + 1 < n {
                    let ls = gf
                        .create_line_string(CoordinateSequence::from_xy(&[
                            CoordinateXY::new(x as f64, y as f64),
                            CoordinateXY::new((x + 1) as f64, y as f64),
                        ]))
                        .unwrap();
                    curves.push(Curve::LineString(ls));
                }
                if y + 1 < n {
                    let ls = gf
                        .create_line_string(CoordinateSequence::from_xy(&[
                            CoordinateXY::new(x as f64, y as f64),
                            CoordinateXY::new(x as f64, (y + 1) as f64),
                        ]))
                        .unwrap();
                    curves.push(Curve::LineString(ls));
                }
            }
        }
        let mst = SpanningTree::mst_curves(&curves);
        assert_eq!(mst.len(), curves.len());
        let selected: usize = mst.iter().filter(|&&c| c > 0).count();
        assert_eq!(selected, n * n - 1);
        assert!(mst.iter().all(|&c| c == 0 || c == 1));

        // CompoundCurve participates with its exact total length
        let cc = gf
            .create_compound_curve(vec![
                crate::geom::SimpleCurve::LineString(
                    gf.create_line_string(CoordinateSequence::from_xy(&[
                        CoordinateXY::new(0.0, 0.0),
                        CoordinateXY::new(1.0, 0.0),
                    ]))
                    .unwrap(),
                ),
                crate::geom::SimpleCurve::CircularString(
                    gf.create_circular_string(CoordinateSequence::from_xy(&[
                        CoordinateXY::new(1.0, 0.0),
                        CoordinateXY::new(2.0, 1.0),
                        CoordinateXY::new(3.0, 0.0),
                    ]))
                    .unwrap(),
                ),
            ])
            .unwrap();
        let long_detour = make_ls(&gf, &[(0.0, 0.0), (0.0, 10.0), (3.0, 10.0), (3.0, 0.0)]);
        let res = SpanningTree::mst_geometries(&[cc.into(), long_detour]);
        assert_eq!(res, vec![1, 0]);
    }
}
