//! Delaunay triangulation builder (`geos::triangulate::DelaunayTriangulationBuilder`)
//! matching GEOS 3.15.1 (`include/geos/triangulate/DelaunayTriangulationBuilder.h` and
//! `src/triangulate/DelaunayTriangulationBuilder.cpp`).

use crate::core::{CoordinateSequence, Envelope, GeosError, GeosResult};
use crate::geom::{
    Geometry, GeometryCollection, GeometryFactory, MultiLineString, RepeatedPointRemover,
    RepeatedPointTester,
};

use crate::triangulate::incremental::IncrementalDelaunayTriangulator;
use crate::triangulate::quadedge::{QuadEdgeSubdivision, Vertex};

/// Creates Delaunay triangulations from collections of points and extracts the
/// resulting triangulation edges or triangles as geometries
/// (`geos::triangulate::DelaunayTriangulationBuilder`).
pub struct DelaunayTriangulationBuilder {
    site_coords: Option<CoordinateSequence>,
    tolerance: f64,
    subdiv: Option<QuadEdgeSubdivision>,
}

impl Default for DelaunayTriangulationBuilder {
    #[inline]
    fn default() -> Self {
        Self::new()
    }
}

impl DelaunayTriangulationBuilder {
    /// Extracts the unique sorted coordinates from `geom`
    /// (`DelaunayTriangulationBuilder::extractUniqueCoordinates`).
    pub fn extract_unique_coordinates(geom: &Geometry) -> CoordinateSequence {
        let seq = geom.coordinates();
        Self::unique(&seq)
    }

    /// Returns a sorted [`CoordinateSequence`] containing only the unique 2D coordinates of `seq`
    /// (`DelaunayTriangulationBuilder::unique`).
    pub fn unique(seq: &CoordinateSequence) -> CoordinateSequence {
        let mut sorted_seq = seq.clone();
        sorted_seq.sort();

        let mut rpt = RepeatedPointTester::new();
        if rpt.has_repeated_point_seq(&sorted_seq) {
            RepeatedPointRemover::remove_repeated_points_seq(&sorted_seq, 0.0)
        } else {
            sorted_seq
        }
    }

    /// Converts all coordinates in `coords` into [`Vertex`] values, preserving Z ordinates
    /// (`DelaunayTriangulationBuilder::toVertices`).
    pub fn to_vertices(coords: &CoordinateSequence) -> Vec<Vertex> {
        let mut vertex_list = Vec::with_capacity(coords.len());
        for i in 0..coords.len() {
            vertex_list.push(Vertex::from_coordinate(coords.get_xyz(i)));
        }
        vertex_list
    }

    /// Computes the [`Envelope`] enclosing `coords`
    /// (`DelaunayTriangulationBuilder::envelope`).
    pub fn envelope(coords: &CoordinateSequence) -> Envelope {
        let mut env = Envelope::NULL;
        for c in coords.iter_xy() {
            env.expand_to_include_coord(&c);
        }
        env
    }

    /// Creates a new [`DelaunayTriangulationBuilder`] with `tolerance = 0.0`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            site_coords: None,
            tolerance: 0.0,
            subdiv: None,
        }
    }

    /// Sets the sites (vertices) to be triangulated from all vertices of `geom`
    /// (`DelaunayTriangulationBuilder::setSites(const Geometry&)`).
    pub fn set_sites(&mut self, geom: &Geometry) {
        self.site_coords = Some(Self::extract_unique_coordinates(geom));
        self.subdiv = None;
    }

    /// Sets the sites (vertices) to be triangulated from `coords`
    /// (`DelaunayTriangulationBuilder::setSites(const CoordinateSequence&)`).
    pub fn set_sites_coords(&mut self, coords: &CoordinateSequence) {
        self.site_coords = Some(Self::unique(coords));
        self.subdiv = None;
    }

    /// Sets the snapping tolerance used to improve triangulation robustness
    /// (`DelaunayTriangulationBuilder::setTolerance`).
    ///
    /// A tolerance of `0.0` disables snapping.
    #[inline]
    pub fn set_tolerance(&mut self, tolerance: f64) {
        self.tolerance = tolerance;
        self.subdiv = None;
    }

    /// Returns the configured snapping tolerance.
    #[inline]
    pub const fn tolerance(&self) -> f64 {
        self.tolerance
    }

    fn create(&mut self) -> GeosResult<()> {
        if self.subdiv.is_some() {
            return Ok(());
        }
        let Some(site_coords) = &self.site_coords else {
            return Ok(());
        };
        if site_coords.is_empty() {
            return Ok(());
        }

        for c in site_coords.iter_xy() {
            if !c.x.is_finite() || !c.y.is_finite() {
                return Err(GeosError::illegal_argument(
                    "Cannot triangulate non-finite coordinates.",
                ));
            }
        }

        let site_env = Self::envelope(site_coords);
        let mut vertices = Self::to_vertices(site_coords);
        // Best performance from locator when inserting nearby points consecutively
        vertices.sort_by(Vertex::cmp_2d);

        let mut subdiv = QuadEdgeSubdivision::new(&site_env, self.tolerance)?;
        let mut triangulator = IncrementalDelaunayTriangulator::new(&mut subdiv);
        triangulator.insert_sites(&vertices)?;
        self.subdiv = Some(subdiv);
        Ok(())
    }

    /// Gets a shared reference to the computed [`QuadEdgeSubdivision`], or `None` if no
    /// sites were provided (`DelaunayTriangulationBuilder::getSubdivision`).
    pub fn get_subdivision(&mut self) -> GeosResult<Option<&QuadEdgeSubdivision>> {
        self.create()?;
        Ok(self.subdiv.as_ref())
    }

    /// Gets a mutable reference to the computed [`QuadEdgeSubdivision`], or `None` if no
    /// sites were provided.
    pub fn get_subdivision_mut(&mut self) -> GeosResult<Option<&mut QuadEdgeSubdivision>> {
        self.create()?;
        Ok(self.subdiv.as_mut())
    }

    /// Computes and returns ownership of the [`QuadEdgeSubdivision`], if sites were provided.
    pub fn take_subdivision(&mut self) -> GeosResult<Option<QuadEdgeSubdivision>> {
        self.create()?;
        Ok(self.subdiv.take())
    }

    /// Gets the edges of the computed triangulation as a [`MultiLineString`]
    /// (`DelaunayTriangulationBuilder::getEdges`).
    pub fn get_edges(&mut self, geom_fact: &GeometryFactory) -> GeosResult<MultiLineString> {
        self.create()?;
        let Some(subdiv) = &mut self.subdiv else {
            return Ok(geom_fact.create_empty_multi_line_string());
        };
        subdiv.get_edges(geom_fact)
    }

    /// Gets the triangular faces of the computed triangulation as a [`GeometryCollection`]
    /// of [`crate::geom::Polygon`]s (`DelaunayTriangulationBuilder::getTriangles`).
    pub fn get_triangles(&mut self, geom_fact: &GeometryFactory) -> GeosResult<GeometryCollection> {
        self.create()?;
        let Some(subdiv) = &mut self.subdiv else {
            return Ok(geom_fact.create_empty_geometry_collection());
        };
        subdiv.get_triangles(geom_fact)
    }
}

#[cfg(test)]
mod tests {
    use crate::core::{Coordinate, CoordinateXY, Location, TrianglePredicate};

    use super::*;

    #[test]
    fn empty_and_minimal_inputs() {
        let gf = GeometryFactory::new();

        // No sites set
        let mut builder = DelaunayTriangulationBuilder::new();
        assert!(builder.get_triangles(&gf).unwrap().is_empty());
        assert!(builder.get_edges(&gf).unwrap().is_empty());
        assert!(builder.get_subdivision().unwrap().is_none());

        // Empty geometry
        let empty_mp: Geometry = gf.create_empty_multi_point().into();
        builder.set_sites(&empty_mp);
        assert!(builder.get_triangles(&gf).unwrap().is_empty());
        assert!(builder.get_edges(&gf).unwrap().is_empty());

        // 1 point -> no edges, no triangles
        let p1: Geometry = gf.create_point_xy(CoordinateXY::new(5.0, 5.0)).into();
        builder.set_sites(&p1);
        assert!(builder.get_triangles(&gf).unwrap().is_empty());
        assert!(builder.get_edges(&gf).unwrap().is_empty());

        // 2 points -> 1 edge, 0 triangles
        let two_pts: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(0.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(10.0, 0.0)),
            ])
            .into();
        builder.set_sites(&two_pts);
        assert_eq!(builder.get_edges(&gf).unwrap().num_geometries(), 1);
        assert_eq!(builder.get_triangles(&gf).unwrap().num_geometries(), 0);
    }

    #[test]
    fn deduplicates_sites_preserves_z_and_respects_tolerance() {
        let gf = GeometryFactory::new();
        let coords = CoordinateSequence::from_xyz_explicit(&[
            Coordinate::new_xyz(0.0, 0.0, 1.0),
            Coordinate::new_xyz(10.0, 0.0, 2.0),
            Coordinate::new_xyz(0.0, 0.0, 99.0), // exact duplicate
            Coordinate::new_xyz(10.0, 10.0, 3.0),
            Coordinate::new_xyz(0.0, 10.0, 4.0),
            Coordinate::new_xyz(5.0, 5.0, 5.0),
            Coordinate::new_xyz(5.02, 5.01, 6.0), // within tolerance 0.1 of (5, 5)
        ]);

        let unique = DelaunayTriangulationBuilder::unique(&coords);
        assert_eq!(unique.len(), 6);
        assert_eq!(
            DelaunayTriangulationBuilder::envelope(&unique),
            Envelope::from_xy(0.0, 10.0, 0.0, 10.0)
        );

        let mut builder = DelaunayTriangulationBuilder::new();
        builder.set_sites_coords(&coords);
        builder.set_tolerance(0.1);
        assert_eq!(builder.tolerance(), 0.1);

        let tris = builder.get_triangles(&gf).unwrap();
        assert_eq!(tris.num_geometries(), 4);
        assert!(tris.has_z());
        let total_area: f64 = (0..tris.num_geometries())
            .map(|i| tris.geometry_n(i).unwrap().area())
            .sum();
        assert!((total_area - 100.0).abs() < 1e-10);

        let edges = builder.get_edges(&gf).unwrap();
        assert_eq!(edges.num_geometries(), 8);
        assert!(edges.has_z());
    }

    #[test]
    fn rejects_non_finite_coordinates_cleanly() {
        let gf = GeometryFactory::new();
        let bad = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(f64::NAN, 1.0),
            CoordinateXY::new(2.0, 0.0),
        ]);
        let mut builder = DelaunayTriangulationBuilder::new();
        builder.set_sites_coords(&bad);
        assert!(matches!(
            builder.get_triangles(&gf),
            Err(GeosError::IllegalArgument(_))
        ));
    }

    #[test]
    fn scales_to_1500_points_and_satisfies_euler_formula() {
        // Deterministic LCG point cloud of 1,500 points in [0, 1000] x [0, 1000]
        let mut state: u64 = 0x5EED_CAFE_1234_5678;
        let mut next_f64 = || -> f64 {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((state >> 11) as f64) * (1.0 / ((1u64 << 53) as f64)) * 1000.0
        };

        let mut seq = CoordinateSequence::xy(0);
        for _ in 0..1500 {
            seq.push(CoordinateXY::new(next_f64(), next_f64()));
        }

        let gf = GeometryFactory::new();
        let mut builder = DelaunayTriangulationBuilder::new();
        builder.set_sites_coords(&seq);

        let tris = builder.get_triangles(&gf).unwrap();
        let edges = builder.get_edges(&gf).unwrap();
        let n = DelaunayTriangulationBuilder::unique(&seq).len();
        let f = tris.num_geometries();
        let e = edges.num_geometries();

        // Euler's formula for planar triangulation: V - E + F = 1 (excluding unbounded face)
        assert_eq!(n + f, e + 1, "Euler invariant V + F == E + 1 failed");
        assert!(f >= 2900);

        // Spot-check Delaunay empty-circumcircle condition on first 20 triangles
        let unique_pts = DelaunayTriangulationBuilder::unique(&seq).to_vec_xy();
        for i in 0..20.min(f) {
            let poly = tris.geometry_n(i).unwrap().as_polygon().unwrap();
            let ring = poly.exterior_ring().coordinates_ro();
            let a = ring.get_xy(0);
            let b = ring.get_xy(1);
            let c = ring.get_xy(2);
            for p in &unique_pts {
                if p.equals_2d(&a) || p.equals_2d(&b) || p.equals_2d(&c) {
                    continue;
                }
                assert_ne!(
                    TrianglePredicate::is_in_circle_robust(&a, &b, &c, p),
                    Location::Interior
                );
            }
        }
    }

    #[test]
    fn regular_cocircular_grid_and_collinear_points() {
        let gf = GeometryFactory::new();

        // 5x5 regular grid (25 cocircular vertices) => 16 squares => 32 triangles, area = 16
        let mut grid = CoordinateSequence::xy(0);
        for x in 0..5 {
            for y in 0..5 {
                grid.push(CoordinateXY::new(f64::from(x), f64::from(y)));
            }
        }
        let mut builder = DelaunayTriangulationBuilder::new();
        builder.set_sites_coords(&grid);
        let tris = builder.get_triangles(&gf).unwrap();
        let edges = builder.get_edges(&gf).unwrap();
        assert_eq!(tris.num_geometries(), 32);
        assert_eq!(edges.num_geometries(), 56);
        assert!((tris.area() - 16.0).abs() < 1e-10);

        // Collinear diagonal points => 3 edges, 0 triangles
        let col = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(1.0, 1.0),
            CoordinateXY::new(2.0, 2.0),
            CoordinateXY::new(3.0, 3.0),
        ]);
        builder.set_sites_coords(&col);
        assert_eq!(builder.get_edges(&gf).unwrap().num_geometries(), 3);
        assert_eq!(builder.get_triangles(&gf).unwrap().num_geometries(), 0);
    }
}
