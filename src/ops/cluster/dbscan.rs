//! Density-Based Spatial Clustering of Applications with Noise (`DbscanClusterFinder`)
//! matching GEOS 3.15.1 (`include/geos/operation/cluster/DbscanClusterFinder.h` and
//! `src/operation/cluster/DbscanClusterFinder.cpp`).

use crate::core::{Envelope, GeosError, GeosResult};
use crate::geom::GeometryRef;
use crate::index::TemplateSTRtree;
use crate::relate::{PreparedGeometry, PreparedGeometryFactory};

use crate::ops::cluster::finders::AbstractClusterFinder;
use crate::ops::cluster::union_find::{Clusters, UnionFind};

/// Clusters geometries according to the DBSCAN density-based clustering algorithm
/// (`geos::operation::cluster::DBSCANClusterFinder`).
///
/// A geometry is a *core* element if at least `min_points` input geometries (including
/// itself) lie within Euclidean distance `<= eps`. Core elements within `eps` of each
/// other belong to the same cluster; non-core *border* elements within `eps` of a core
/// element are assigned to the first core cluster that reaches them; remaining elements
/// are classified as noise and excluded from the returned [`Clusters`].
///
/// Uses [`TemplateSTRtree`] for spatial candidate filtering and lazily prepared
/// [`PreparedGeometry`] (with a zero-allocation fast path for `Point`-to-`Point` pairs),
/// scaling cleanly to 1,500+ points.
#[derive(Debug, Clone, Copy)]
pub struct DbscanClusterFinder {
    eps: f64,
    min_points: usize,
}

impl DbscanClusterFinder {
    /// Creates a new `DbscanClusterFinder` with neighborhood radius `eps` and density
    /// threshold `min_points`.
    #[inline]
    pub const fn new(eps: f64, min_points: usize) -> Self {
        Self { eps, min_points }
    }

    /// Returns the neighborhood distance radius `eps`.
    #[inline]
    pub const fn eps(&self) -> f64 {
        self.eps
    }

    /// Returns the minimum neighborhood size `min_points` required to form a core point.
    #[inline]
    pub const fn min_points(&self) -> usize {
        self.min_points
    }
}

#[inline]
fn union_if_available(
    uf: &mut UnionFind,
    p: usize,
    q: usize,
    is_in_core: &[bool],
    in_a_cluster: &mut [bool],
) {
    if in_a_cluster[q] {
        // Merge p's cluster with q's cluster only if both p and q are core elements of
        // their respective clusters.
        if is_in_core[q] {
            uf.join(p, q);
        }
    } else {
        uf.join(p, q);
        in_a_cluster[q] = true;
    }
}

impl AbstractClusterFinder for DbscanClusterFinder {
    #[inline]
    fn query_envelope(&self, a: GeometryRef<'_>) -> Envelope {
        let mut env = *a.envelope_internal();
        env.expand_by_distance(self.eps);
        env
    }

    fn should_join(&self, _a: GeometryRef<'_>, _b: GeometryRef<'_>) -> GeosResult<bool> {
        Err(GeosError::unsupported_operation(
            "DbscanClusterFinder does not support pairwise should_join; use cluster/process instead",
        ))
    }

    fn process(
        &self,
        components: &[GeometryRef<'_>],
        tree: &TemplateSTRtree<usize>,
        uf: &mut UnionFind,
    ) -> GeosResult<Clusters> {
        let n = components.len();
        let all_inputs_in_cluster = self.min_points <= 1;

        let mut in_a_cluster = vec![all_inputs_in_cluster; n];
        let mut is_in_core = vec![all_inputs_in_cluster; n];

        let mut hits: Vec<usize> = Vec::new();
        let mut neighbors: Vec<usize> = Vec::new();

        for (p, &gp) in components.iter().enumerate() {
            hits.clear();
            neighbors.clear();

            let qenv = self.query_envelope(gp);
            tree.query_built_with(&qenv, |&hit| hits.push(hit));

            if hits.len() < self.min_points {
                // Not enough candidates within the expanded envelope even if all are within eps.
                continue;
            }

            let mut prep: Option<PreparedGeometry<'_>> = None;

            for &q in &hits {
                if neighbors.len() >= self.min_points {
                    // Already identified p as a core element; skip if already in the same
                    // cluster as q.
                    if uf.same(p, q) {
                        continue;
                    }

                    // If q is already assigned as a border element of another cluster,
                    // no need to compute distance.
                    if in_a_cluster[q] && !is_in_core[q] {
                        continue;
                    }
                }

                let dist = if p == q {
                    0.0
                } else if let (GeometryRef::Point(pa), GeometryRef::Point(pb)) = (gp, components[q])
                {
                    match (pa.coordinate(), pb.coordinate()) {
                        (Some(ca), Some(cb)) => ca.distance(&cb),
                        _ => f64::INFINITY,
                    }
                } else {
                    let prepared = match prep.as_ref() {
                        Some(existing) => existing,
                        None => prep.insert(PreparedGeometryFactory::prepare_ref(gp)?),
                    };
                    prepared.distance_ref(components[q])?
                };

                if dist <= self.eps {
                    if neighbors.len() < self.min_points {
                        neighbors.push(q);

                        // Once p reaches min_points neighbors, mark p as core and join
                        // all saved neighbors.
                        if neighbors.len() == self.min_points {
                            is_in_core[p] = true;
                            in_a_cluster[p] = true;
                            for &nb in &neighbors {
                                union_if_available(uf, p, nb, &is_in_core, &mut in_a_cluster);
                            }
                        }
                    } else {
                        union_if_available(uf, p, q, &is_in_core, &mut in_a_cluster);
                    }
                }
            }
        }

        let mut included_in_cluster = Vec::with_capacity(n);
        for (p, &included) in in_a_cluster.iter().enumerate() {
            if included {
                included_in_cluster.push(p);
            }
        }

        Ok(uf.get_clusters_for(included_in_cluster))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateSequence, CoordinateXY};
    use crate::geom::{Geometry, GeometryFactory};
    use crate::ops::cluster::union_find::CLUSTER_NONE;

    fn points_geom(gf: &GeometryFactory, coords: &[(f64, f64)]) -> Geometry {
        let pts = coords
            .iter()
            .map(|&(x, y)| gf.create_point_xy(CoordinateXY::new(x, y)))
            .collect();
        gf.create_multi_point(pts).into()
    }

    #[test]
    fn dbscan_clusters_core_border_and_noise() {
        let gf = GeometryFactory::new();
        // Cluster 0: (0,0), (0,1), (1,0) [all pairwise <= sqrt(2) <= 1.5; min_points=3 => all core]
        // Border of cluster 0: (2,0) [within 1.0 of (1,0), only 2 neighbors {(1,0),(2,0)} < 3]
        // Noise: (10,10) and (10,10.5) [only 2 points < 3]
        let mp = points_geom(
            &gf,
            &[
                (0.0, 0.0),
                (0.0, 1.0),
                (1.0, 0.0),
                (2.0, 0.0),
                (10.0, 10.0),
                (10.0, 10.5),
            ],
        );

        let finder = DbscanClusterFinder::new(1.5, 3);
        let clusters = finder.cluster_geometry(&mp).unwrap();
        assert_eq!(clusters.num_clusters(), 1);
        assert_eq!(clusters.cluster_slice(0), &[0, 1, 2, 3]);
        assert_eq!(
            clusters.cluster_ids(),
            vec![0, 0, 0, 0, CLUSTER_NONE, CLUSTER_NONE]
        );
    }

    #[test]
    fn dbscan_border_point_does_not_bridge_two_clusters() {
        let gf = GeometryFactory::new();
        // Left core cluster (indices 0,1,2) around x=0 (all within eps=1.0 of each other)
        // Shared border point (index 3) at (1.0, 0.0) [within 1.0 of (0,0) and (2,0),
        //   only 3 neighbors {(0,0),(1,0),(2,0)} -> wait, with min_points=4 index 3 is border!]
        // Right core cluster (indices 4,5,6,7) around x=2
        let mp = points_geom(
            &gf,
            &[
                (0.0, 0.0),  // 0 - core (neighbors: 0,1,2,3 = 4)
                (-0.5, 0.0), // 1 - border/core
                (0.0, 0.5),  // 2
                (0.0, -0.5), // 3
                (1.0, 0.0),  // 4 - bridge point: neighbors = {0, 4, 5} = 3 < 4 => BORDER!
                (2.0, 0.0),  // 5 - core (neighbors: 4,5,6,7,8 = 5)
                (2.5, 0.0),  // 6
                (2.0, 0.5),  // 7
                (2.0, -0.5), // 8
            ],
        );

        let finder = DbscanClusterFinder::new(1.0, 4);
        let clusters = finder.cluster_geometry(&mp).unwrap();
        assert_eq!(clusters.num_clusters(), 2);
        let ids = clusters.cluster_ids();
        // Left cluster {0,1,2,3} and right cluster {5,6,7,8} must stay distinct!
        assert_ne!(ids[0], ids[5]);
        assert_eq!(ids[0], ids[1]);
        assert_eq!(ids[0], ids[2]);
        assert_eq!(ids[0], ids[3]);
        assert_eq!(ids[5], ids[6]);
        assert_eq!(ids[5], ids[7]);
        assert_eq!(ids[5], ids[8]);
        // Border point 4 was claimed by the first core cluster (index 0) and NOT merged with 5
        assert_eq!(ids[4], ids[0]);
    }

    #[test]
    fn dbscan_min_points_zero_one_empty_and_polygons() {
        let gf = GeometryFactory::new();
        let p0: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        let p1: Geometry = gf.create_point_xy(CoordinateXY::new(10.0, 0.0)).into();
        let empty_pt: Geometry = gf.create_empty_point(false, false).into();
        let gc: Geometry = gf.create_geometry_collection(vec![p0, p1, empty_pt]).into();

        // min_points = 1: all inputs (including empty) are in clusters
        let c1 = DbscanClusterFinder::new(1.0, 1)
            .cluster_geometry(&gc)
            .unwrap();
        assert_eq!(c1.num_clusters(), 3);
        assert_eq!(c1.cluster_ids(), vec![0, 1, 2]);

        // min_points = 0: same behavior for isolated inputs
        let c0 = DbscanClusterFinder::new(1.0, 0)
            .cluster_geometry(&gc)
            .unwrap();
        assert_eq!(c0.num_clusters(), 3);

        // min_points = 2: isolated points and empty point are all noise
        let c2 = DbscanClusterFinder::new(1.0, 2)
            .cluster_geometry(&gc)
            .unwrap();
        assert_eq!(c2.num_clusters(), 0);
        assert_eq!(
            c2.cluster_ids(),
            vec![CLUSTER_NONE, CLUSTER_NONE, CLUSTER_NONE]
        );

        // Polygons and lines with eps=0.5, min_points=2
        let sq1: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(0.0, 2.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let sq2: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.4, 0.0),
                CoordinateXY::new(4.0, 0.0),
                CoordinateXY::new(4.0, 2.0),
                CoordinateXY::new(2.4, 2.0),
                CoordinateXY::new(2.4, 0.0),
            ]))
            .unwrap()
            .into();
        let far_line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(20.0, 20.0),
                CoordinateXY::new(22.0, 20.0),
            ]))
            .unwrap()
            .into();
        let mixed: Geometry = gf
            .create_geometry_collection(vec![sq1, sq2, far_line])
            .into();
        let c_poly = DbscanClusterFinder::new(0.5, 2)
            .cluster_geometry(&mixed)
            .unwrap();
        assert_eq!(c_poly.num_clusters(), 1);
        assert_eq!(c_poly.cluster_slice(0), &[0, 1]);
        assert_eq!(c_poly.cluster_ids(), vec![0, 0, CLUSTER_NONE]);

        // cluster_to_vector drops noise elements
        let vec_clusters = DbscanClusterFinder::new(0.5, 2)
            .cluster_to_vector(&mixed)
            .unwrap();
        assert_eq!(vec_clusters.len(), 1);
        assert_eq!(vec_clusters[0].num_geometries(), 2);
    }

    #[test]
    fn dbscan_1500_points_scaling_and_multithreaded_determinism() {
        let gf = GeometryFactory::new();
        // 15 dense clusters of 100 points each + 50 isolated noise points = 1,550 points
        let mut pts = Vec::with_capacity(1_550);
        for c in 0..15usize {
            let cx = (c % 5) as f64 * 100.0;
            let cy = (c / 5) as f64 * 100.0;
            for k in 0..100usize {
                let dx = (k % 10) as f64 * 0.5;
                let dy = (k / 10) as f64 * 0.5;
                pts.push(gf.create_point_xy(CoordinateXY::new(cx + dx, cy + dy)));
            }
        }
        for n in 0..50usize {
            pts.push(gf.create_point_xy(CoordinateXY::new(1000.0 + (n as f64) * 20.0, 1000.0)));
        }
        let mp: Geometry = gf.create_multi_point(pts).into();

        let finder = DbscanClusterFinder::new(0.75, 4);
        let baseline = finder.cluster_geometry(&mp).unwrap();
        assert_eq!(baseline.num_clusters(), 15);
        for cluster in baseline.iter() {
            assert_eq!(cluster.len(), 100);
        }
        let ids = baseline.cluster_ids();
        assert_eq!(ids.len(), 1_550);
        for &noise_id in &ids[1_500..] {
            assert_eq!(noise_id, CLUSTER_NONE);
        }

        // Verify deterministic identical results across 4 OS threads
        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4)
                .map(|_| s.spawn(|| finder.cluster_geometry(&mp).unwrap()))
                .collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }

    #[test]
    fn dbscan_edge_cases_zero_negative_nan_eps_and_curved_error() {
        let gf = GeometryFactory::new();

        // Coincident points with eps = 0.0, min_points = 2
        let coincident = points_geom(&gf, &[(1.0, 1.0), (1.0, 1.0), (5.0, 5.0)]);
        let c_zero = DbscanClusterFinder::new(0.0, 2)
            .cluster_geometry(&coincident)
            .unwrap();
        assert_eq!(c_zero.num_clusters(), 1);
        assert_eq!(c_zero.cluster_slice(0), &[0, 1]);
        assert_eq!(c_zero.cluster_ids(), vec![0, 0, CLUSTER_NONE]);

        // Negative or NaN eps with min_points >= 2 yields 0 clusters
        let c_neg = DbscanClusterFinder::new(-1.0, 2)
            .cluster_geometry(&coincident)
            .unwrap();
        assert_eq!(c_neg.num_clusters(), 0);
        let c_nan = DbscanClusterFinder::new(f64::NAN, 2)
            .cluster_geometry(&coincident)
            .unwrap();
        assert_eq!(c_nan.num_clusters(), 0);

        // Pairwise should_join is unsupported and returns Err without panicking
        let p0: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        let finder = DbscanClusterFinder::new(1.0, 2);
        assert!(finder.should_join(p0.as_ref(), p0.as_ref()).is_err());

        // Curved geometries return Err cleanly
        let cs1: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        let cs2: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.5, 0.0),
                CoordinateXY::new(1.5, 1.0),
                CoordinateXY::new(2.5, 0.0),
            ]))
            .unwrap()
            .into();
        let curved_gc: Geometry = gf.create_geometry_collection(vec![cs1, cs2]).into();
        assert!(finder.cluster_geometry(&curved_gc).is_err());
    }
}
