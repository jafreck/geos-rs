//! Indexed branch-and-bound facet distance (`geos::operation::distance::IndexedFacetDistance`)
//! matching GEOS 3.15.1 (`include/geos/operation/distance/IndexedFacetDistance.h` and
//! `src/operation/distance/IndexedFacetDistance.cpp`).

use crate::core::util::ensure_no_curved_types;
use crate::core::{CoordinateSequence, Envelope, GeosError, GeosResult};
use crate::geom::{Geometry, GeometryRef};
use crate::index::{ItemDistance, TemplateSTRtree};

use crate::algorithm::distance::facet_sequence::{
    FacetSequence, FacetSequenceRef, FacetSequenceTreeBuilder,
};

/// Computes the distance between the facets (segments and vertices) of two geometries using
/// a Branch-and-Bound traversal over packed R-trees
/// (`geos::operation::distance::IndexedFacetDistance`).
///
/// The spatial index on the base geometry is cached inside `IndexedFacetDistance` with no
/// borrowed lifetimes (`'static + Send + Sync + Clone`), allowing repeated lock-free
/// queries across threads (e.g. inside `PreparedGeometry`).
#[derive(Debug, Clone)]
pub struct IndexedFacetDistance {
    cached_tree: TemplateSTRtree<FacetSequence>,
    base_envelope: Envelope,
    base_num_geometries: usize,
}

#[derive(Debug, Clone, Copy, Default)]
struct FacetDistance;

impl ItemDistance<FacetSequence> for FacetDistance {
    #[inline]
    fn distance(&mut self, a: &FacetSequence, b: &FacetSequence) -> f64 {
        a.distance(b)
    }
}

#[derive(Debug, Clone, Copy)]
struct TrackingFacetDistance {
    min_dist: f64,
}

impl TrackingFacetDistance {
    #[inline]
    const fn new() -> Self {
        Self {
            min_dist: f64::INFINITY,
        }
    }
}

impl ItemDistance<FacetSequence> for TrackingFacetDistance {
    #[inline]
    fn distance(&mut self, a: &FacetSequence, b: &FacetSequence) -> f64 {
        let d = a.distance(b);
        if d < self.min_dist {
            self.min_dist = d;
        }
        d
    }
}

#[derive(Debug, Clone, Copy)]
struct BorrowedFacetDistance {
    min_dist: f64,
}

impl BorrowedFacetDistance {
    #[inline]
    const fn new() -> Self {
        Self {
            min_dist: f64::INFINITY,
        }
    }
}

impl ItemDistance<FacetSequenceRef<'_>> for BorrowedFacetDistance {
    #[inline]
    fn distance(&mut self, a: &FacetSequenceRef<'_>, b: &FacetSequenceRef<'_>) -> f64 {
        let d = a.distance(b);
        if d < self.min_dist {
            self.min_dist = d;
        }
        d
    }
}

impl IndexedFacetDistance {
    /// Creates a new `IndexedFacetDistance` indexing all facets of `g`.
    ///
    /// Returns [`GeosError::UnsupportedOperation`] if `g` contains curved geometry types.
    #[inline]
    pub fn new(g: &Geometry) -> GeosResult<Self> {
        Self::from_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] constructor.
    pub fn from_ref(g: GeometryRef<'_>) -> GeosResult<Self> {
        let cached_tree = FacetSequenceTreeBuilder::build_ref(g)?;
        Ok(Self {
            cached_tree,
            base_envelope: *g.envelope_internal(),
            base_num_geometries: g.num_geometries(),
        })
    }

    /// Computes the facet distance between `g1` and `g2`.
    #[inline]
    pub fn distance_between(g1: &Geometry, g2: &Geometry) -> GeosResult<f64> {
        Self::distance_between_refs(g1.as_ref(), g2.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::distance_between`].
    pub fn distance_between_refs(g1: GeometryRef<'_>, g2: GeometryRef<'_>) -> GeosResult<f64> {
        if let (Some(t1), Some(t2)) = (
            FacetSequenceTreeBuilder::try_build_borrowed(g1)?,
            FacetSequenceTreeBuilder::try_build_borrowed(g2)?,
        ) {
            let mut dist = BorrowedFacetDistance::new();
            let Some((fs1, fs2)) = t1.nearest_neighbour_tree_built(&t2, &mut dist) else {
                return Err(GeosError::Generic(
                    "Cannot calculate IndexedFacetDistance on empty geometries.".to_owned(),
                ));
            };
            return Ok(if dist.min_dist.is_finite() {
                dist.min_dist
            } else {
                fs1.distance(fs2)
            });
        }
        let ifd = Self::from_ref(g1)?;
        ifd.distance_ref(g2)
    }

    /// Tests whether the facets of `g1` and `g2` lie within `distance` of each other.
    #[inline]
    pub fn is_within_distance_between(
        g1: &Geometry,
        g2: &Geometry,
        distance: f64,
    ) -> GeosResult<bool> {
        Self::is_within_distance_between_refs(g1.as_ref(), g2.as_ref(), distance)
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::is_within_distance_between`].
    pub fn is_within_distance_between_refs(
        g1: GeometryRef<'_>,
        g2: GeometryRef<'_>,
        distance: f64,
    ) -> GeosResult<bool> {
        let ifd = Self::from_ref(g1)?;
        ifd.is_within_distance_ref(g2, distance)
    }

    /// Computes the nearest pair of points on the facets of `g1` and `g2`.
    #[inline]
    pub fn nearest_points_between(g1: &Geometry, g2: &Geometry) -> GeosResult<CoordinateSequence> {
        Self::nearest_points_between_refs(g1.as_ref(), g2.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::nearest_points_between`].
    pub fn nearest_points_between_refs(
        g1: GeometryRef<'_>,
        g2: GeometryRef<'_>,
    ) -> GeosResult<CoordinateSequence> {
        if let (Some(t1), Some(t2)) = (
            FacetSequenceTreeBuilder::try_build_borrowed(g1)?,
            FacetSequenceTreeBuilder::try_build_borrowed(g2)?,
        ) {
            let mut dist = BorrowedFacetDistance::new();
            let Some((fs1, fs2)) = t1.nearest_neighbour_tree_built(&t2, &mut dist) else {
                return Err(GeosError::Generic(
                    "Cannot calculate IndexedFacetDistance on empty geometries.".to_owned(),
                ));
            };
            return Ok(fs1.nearest_locations_sequence(fs2));
        }
        let ifd = Self::from_ref(g1)?;
        ifd.nearest_points_ref(g2)
    }

    /// Computes the facet distance from the indexed base geometry to `g`.
    ///
    /// Returns an error if either geometry is empty or contains curved types.
    #[inline]
    pub fn distance(&self, g: &Geometry) -> GeosResult<f64> {
        self.distance_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::distance`].
    pub fn distance_ref(&self, g: GeometryRef<'_>) -> GeosResult<f64> {
        let tree2 = FacetSequenceTreeBuilder::build_ref(g)?;
        let mut dist = TrackingFacetDistance::new();
        let Some((fs1, fs2)) = self
            .cached_tree
            .nearest_neighbour_tree_built(&tree2, &mut dist)
        else {
            return Err(GeosError::Generic(
                "Cannot calculate IndexedFacetDistance on empty geometries.".to_owned(),
            ));
        };
        Ok(if dist.min_dist.is_finite() {
            dist.min_dist
        } else {
            fs1.distance(fs2)
        })
    }

    /// Computes the nearest points on the facets of the indexed base geometry and `g`.
    ///
    /// Returns an error if either geometry is empty or contains curved types.
    #[inline]
    pub fn nearest_points(&self, g: &Geometry) -> GeosResult<CoordinateSequence> {
        self.nearest_points_ref(g.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::nearest_points`].
    pub fn nearest_points_ref(&self, g: GeometryRef<'_>) -> GeosResult<CoordinateSequence> {
        let tree2 = FacetSequenceTreeBuilder::build_ref(g)?;
        let mut dist = FacetDistance;
        let Some((fs1, fs2)) = self
            .cached_tree
            .nearest_neighbour_tree_built(&tree2, &mut dist)
        else {
            return Err(GeosError::Generic(
                "Cannot calculate IndexedFacetDistance on empty geometries.".to_owned(),
            ));
        };
        Ok(fs1.nearest_locations_sequence(fs2))
    }

    /// Tests whether the indexed base geometry's facets lie within `max_distance` of `g`'s facets.
    #[inline]
    pub fn is_within_distance(&self, g: &Geometry, max_distance: f64) -> GeosResult<bool> {
        self.is_within_distance_ref(g.as_ref(), max_distance)
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::is_within_distance`].
    pub fn is_within_distance_ref(
        &self,
        g: GeometryRef<'_>,
        max_distance: f64,
    ) -> GeosResult<bool> {
        ensure_no_curved_types(g.has_curved_types())?;
        if self.cached_tree.is_empty() || g.is_empty() || max_distance.is_nan() {
            return Ok(false);
        }
        let max_distance = if max_distance < 0.0 {
            0.0
        } else {
            max_distance
        };

        // Short-circuit check on envelopes.
        let env_dist = self.base_envelope.distance(g.envelope_internal());
        if env_dist > max_distance {
            return Ok(false);
        }

        // Heuristic: for atomic indexed geometry, test distance to envelope of test geometry.
        if self.base_num_geometries == 1 && !g.envelope_internal().contains(&self.base_envelope) {
            let env2 = g.envelope();
            if self.distance(&env2)? > max_distance {
                return Ok(false);
            }
        }

        let tree2 = FacetSequenceTreeBuilder::build_ref(g)?;
        let mut dist = FacetDistance;
        Ok(self
            .cached_tree
            .is_within_distance_built(&tree2, &mut dist, max_distance))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::algorithm::distance::distance_op::DistanceOp;
    use crate::core::CoordinateXY;
    use crate::geom::GeometryFactory;

    #[test]
    fn indexed_facet_distance_matches_distance_op_and_handles_empty() {
        let gf = GeometryFactory::new();

        // Build two large polylines (500 vertices each)
        let pts0: Vec<CoordinateXY> = (0..500)
            .map(|i| {
                let x = i as f64 * 0.5;
                let y = (x * 0.2).sin() * 2.0;
                CoordinateXY::new(x, y)
            })
            .collect();
        let pts1: Vec<CoordinateXY> = (0..500)
            .map(|i| {
                let x = i as f64 * 0.5;
                let y = 10.0 + (x * 0.3).cos() * 2.0;
                CoordinateXY::new(x, y)
            })
            .collect();
        let l0: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&pts0))
            .unwrap()
            .into();
        let l1: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&pts1))
            .unwrap()
            .into();

        let expected = DistanceOp::distance_between(&l0, &l1);
        let ifd = IndexedFacetDistance::new(&l0).unwrap();
        let got = ifd.distance(&l1).unwrap();
        assert!((got - expected).abs() < 1e-12);

        let np = ifd.nearest_points(&l1).unwrap();
        assert_eq!(np.len(), 2);
        assert!((np.get_xy(0).distance(&np.get_xy(1)) - expected).abs() < 1e-12);

        assert!(ifd.is_within_distance(&l1, expected + 1e-6).unwrap());
        assert!(!ifd.is_within_distance(&l1, expected - 1e-3).unwrap());

        // Empty geometries
        let empty: Geometry = gf.create_empty_line_string(false, false).into();
        assert!(ifd.distance(&empty).is_err());
        assert!(ifd.nearest_points(&empty).is_err());
        assert!(!ifd.is_within_distance(&empty, 100.0).unwrap());
    }

    #[test]
    fn indexed_facet_distance_concurrent_queries_are_deterministic() {
        let gf = GeometryFactory::new();
        let shell_pts: Vec<CoordinateXY> = (0..=200)
            .map(|i| {
                let angle = (i % 200) as f64 * std::f64::consts::TAU / 200.0;
                CoordinateXY::new(angle.cos() * 50.0, angle.sin() * 50.0)
            })
            .collect();
        let ring = gf
            .create_linear_ring(CoordinateSequence::from_xy(&shell_pts))
            .unwrap();
        let poly: Geometry = gf.create_polygon_shell(ring).unwrap().into();
        let ifd = IndexedFacetDistance::new(&poly).unwrap();

        let queries: Vec<Geometry> = (0..50)
            .map(|i| {
                let angle = i as f64 * 0.13;
                let r = 60.0 + (i % 7) as f64 * 5.0;
                gf.create_point_xy(CoordinateXY::new(angle.cos() * r, angle.sin() * r))
                    .into()
            })
            .collect();

        let baseline: Vec<f64> = queries.iter().map(|q| ifd.distance(q).unwrap()).collect();

        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4)
                .map(|_| {
                    let ifd_ref = &ifd;
                    let q_ref = &queries;
                    s.spawn(move || {
                        q_ref
                            .iter()
                            .map(|q| ifd_ref.distance(q).unwrap())
                            .collect::<Vec<f64>>()
                    })
                })
                .collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }

    #[test]
    fn distance_indexed_uses_borrowed_tree_fast_path_and_matches_owned_fallback() {
        let poly_a = Geometry::rectangle(0.0, 0.0, 4.0, 4.0);
        let poly_b = Geometry::rectangle(7.0, 0.0, 11.0, 4.0);

        // Standard polygonal inputs must qualify for the zero-copy borrowed-tree fast path
        assert!(
            FacetSequenceTreeBuilder::try_build_borrowed(poly_a.as_ref())
                .unwrap()
                .is_some()
        );
        assert!(
            FacetSequenceTreeBuilder::try_build_borrowed(poly_b.as_ref())
                .unwrap()
                .is_some()
        );

        let via_geom = poly_a.distance_indexed(&poly_b).unwrap();
        let via_owned = IndexedFacetDistance::new(&poly_a)
            .unwrap()
            .distance(&poly_b)
            .unwrap();
        assert!((via_geom - 3.0).abs() < 1e-12);
        assert!((via_geom - via_owned).abs() < 1e-12);

        // GeometryCollection fallback still matches IndexedFacetDistance::distance_between
        let gf = GeometryFactory::new();
        let gc: Geometry = gf
            .create_geometry_collection(vec![poly_a.clone(), Geometry::point(5.0, 2.0)])
            .into();
        let gc_dist = gc.distance_indexed(&poly_b).unwrap();
        let gc_expected = IndexedFacetDistance::distance_between(&gc, &poly_b).unwrap();
        assert!((gc_dist - 2.0).abs() < 1e-12);
        assert!((gc_dist - gc_expected).abs() < 1e-12);
    }
}
