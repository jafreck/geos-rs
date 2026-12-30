//! Point-in-area locators (`PointOnGeometryLocator`, `SimplePointInAreaLocator`,
//! and `IndexedPointInAreaLocator`) matching GEOS 3.15.1 (`geos::algorithm::locate`).

use std::sync::{Arc, OnceLock};

use crate::core::{
    Coord, CoordinateSequence, CoordinateXY, Dimension, Envelope, GeosError, GeosResult, Location,
};
use crate::geom::{Geometry, GeometryRef, LinearComponentExtracter, SurfaceRef};
use crate::index::strtree::{Interval, IntervalTraits, TemplateSTRtree};

use crate::algorithm::point_location::PointLocation;
use crate::algorithm::ray_crossing::RayCrossingCounter;

// ============================================================================
// PointOnGeometryLocator
// ============================================================================

/// Interface for classes which determine the [`Location`] of points in polygonal
/// or areal geometries (`geos::algorithm::locate::PointOnGeometryLocator`).
pub trait PointOnGeometryLocator {
    /// Determines the [`Location`] of point `p` in the target geometry.
    fn locate(&self, p: &CoordinateXY) -> Location;
}

// ============================================================================
// SimplePointInAreaLocator
// ============================================================================

/// Computes the location of points relative to a polygonal [`Geometry`] using a simple
/// `O(n)` ray-crossing scan (`geos::algorithm::locate::SimplePointInAreaLocator`).
///
/// Supports both linear (`Polygon`, `MultiPolygon`) and curved (`CurvePolygon`,
/// `MultiSurface`) areal geometries, as well as nested `GeometryCollection`s.
#[derive(Debug, Clone, Copy)]
pub struct SimplePointInAreaLocator<'a> {
    geom: GeometryRef<'a>,
}

impl<'a> SimplePointInAreaLocator<'a> {
    /// Creates a new `SimplePointInAreaLocator` referencing `geom`.
    #[inline]
    pub const fn new(geom: &'a Geometry) -> Self {
        Self {
            geom: geom.as_ref(),
        }
    }

    /// Creates a new `SimplePointInAreaLocator` from a borrowed [`GeometryRef`].
    #[inline]
    pub const fn from_ref(geom: GeometryRef<'a>) -> Self {
        Self { geom }
    }

    /// Returns the target geometry reference.
    #[inline]
    pub const fn geometry(&self) -> GeometryRef<'a> {
        self.geom
    }

    /// Determines the [`Location`] of point `p` relative to `geom`
    /// (`SimplePointInAreaLocator::locate`).
    #[inline]
    pub fn locate_point(p: &impl Coord, geom: &Geometry) -> Location {
        Self::locate_in_geometry(p, geom.as_ref())
    }

    /// Determines the [`Location`] of point `p` relative to a borrowed [`GeometryRef`].
    #[inline]
    pub fn locate_ref(p: &impl Coord, geom: GeometryRef<'_>) -> Location {
        Self::locate_in_geometry(p, geom)
    }

    /// Determines whether point `p` is contained in or lies on the boundary of `geom`
    /// (`Location::Exterior != locate(p, geom)`).
    #[inline]
    pub fn is_contained(p: &impl Coord, geom: &Geometry) -> bool {
        Self::locate_point(p, geom) != Location::Exterior
    }

    /// Determines whether point `p` is contained in or lies on the boundary of `geom`.
    #[inline]
    pub fn is_contained_ref(p: &impl Coord, geom: GeometryRef<'_>) -> bool {
        Self::locate_ref(p, geom) != Location::Exterior
    }

    /// Tests whether any point in puntal geometry `pt` is contained in or on areal geometry `area`
    /// (`SimplePointInAreaLocator::isAnyPointContained`).
    pub fn is_any_point_contained(pt: &Geometry, area: &Geometry) -> bool {
        Self::is_any_point_contained_ref(pt.as_ref(), area.as_ref())
    }

    /// Borrowed-[`GeometryRef`] variant of [`Self::is_any_point_contained`].
    pub fn is_any_point_contained_ref(pt: GeometryRef<'_>, area: GeometryRef<'_>) -> bool {
        debug_assert_eq!(area.dimension(), Dimension::A);
        debug_assert_eq!(pt.dimension(), Dimension::P);

        if pt.is_empty() || area.is_empty() {
            return false;
        }

        if pt.num_geometries() > 1 {
            for i in 0..pt.num_geometries() {
                if let Some(sub) = pt.geometry_n(i) {
                    if Self::is_any_point_contained_ref(sub, area) {
                        return true;
                    }
                }
            }
            return false;
        }

        match pt.coordinate() {
            Some(c) => Self::is_contained_ref(&c, area),
            None => false,
        }
    }

    /// Determines the [`Location`] of point `p` relative to a [`SurfaceRef`]
    /// (`Polygon` or `CurvePolygon`) (`SimplePointInAreaLocator::locatePointInSurface`).
    pub fn locate_point_in_surface(p: &impl Coord, surface: SurfaceRef<'_>) -> Location {
        if surface.is_empty() {
            return Location::Exterior;
        }
        if !surface.envelope_internal().contains_coord(p) {
            return Location::Exterior;
        }

        let shell = surface.exterior_ring();
        let shell_loc = PointLocation::locate_in_ring_curve(p, shell);
        if shell_loc != Location::Interior {
            return shell_loc;
        }

        // Test if the point lies in or on any hole
        for i in 0..surface.num_interior_rings() {
            if let Some(hole) = surface.interior_ring_n(i) {
                if hole.envelope_internal().contains_coord(p) {
                    let hole_loc = RayCrossingCounter::locate_point_in_ring_curve(p, hole);
                    if hole_loc == Location::Boundary {
                        return Location::Boundary;
                    }
                    if hole_loc == Location::Interior {
                        return Location::Exterior;
                    }
                }
            }
        }

        Location::Interior
    }

    fn locate_in_geometry(p: &impl Coord, geom: GeometryRef<'_>) -> Location {
        // Fast check against the geometry envelope first
        if !geom.envelope_internal().intersects_coord(p) {
            return Location::Exterior;
        }

        if geom.dimension().as_i32() < 2 {
            return Location::Exterior;
        }

        match geom {
            GeometryRef::Polygon(poly) => {
                Self::locate_point_in_surface(p, SurfaceRef::Polygon(poly))
            }
            GeometryRef::CurvePolygon(cp) => {
                Self::locate_point_in_surface(p, SurfaceRef::CurvePolygon(cp))
            }
            _ => {
                for i in 0..geom.num_geometries() {
                    if let Some(gi) = geom.geometry_n(i) {
                        let loc = Self::locate_in_geometry(p, gi);
                        if loc != Location::Exterior {
                            return loc;
                        }
                    }
                }
                Location::Exterior
            }
        }
    }
}

impl PointOnGeometryLocator for SimplePointInAreaLocator<'_> {
    #[inline]
    fn locate(&self, p: &CoordinateXY) -> Location {
        Self::locate_in_geometry(p, self.geom)
    }
}

// ============================================================================
// IndexedPointInAreaLocator
// ============================================================================

/// Packed X endpoints `[x_lo, x_hi]` ordered so `y_lo <= y_hi` matches the
/// leaf's [`Interval`] (`[y_lo, y_hi]`), eliminating all ring/Arc indirection
/// during ray-crossing queries.
#[derive(Debug, Clone)]
struct IntervalIndexedGeometry {
    tree: TemplateSTRtree<[f64; 2], IntervalTraits>,
}

impl IntervalIndexedGeometry {
    fn build(rings: &[Arc<CoordinateSequence>]) -> Self {
        let mut nsegs = 0usize;
        for pts in rings {
            nsegs += pts.len().saturating_sub(1);
        }

        let mut tree = TemplateSTRtree::<[f64; 2], IntervalTraits>::with_capacities(10, nsegs)
            .expect("node capacity 10 is always valid");

        for pts in rings {
            let stride = pts.stride();
            let mut chunks = pts.as_slice().chunks_exact(stride);
            let Some(first) = chunks.next() else {
                continue;
            };
            let mut prev_x = first[0];
            let mut prev_y = first[1];
            for curr in chunks {
                let cx = curr[0];
                let cy = curr[1];
                if prev_y <= cy {
                    tree.insert(&Interval::new(prev_y, cy), [prev_x, cx]);
                } else {
                    tree.insert(&Interval::new(cy, prev_y), [cx, prev_x]);
                }
                prev_x = cx;
                prev_y = cy;
            }
        }
        tree.build();
        Self { tree }
    }

    #[inline]
    fn query_y(&self, y: f64, rcc: &mut RayCrossingCounter) {
        let query = Interval::point(y);
        self.tree.query_built_with_bounds(&query, |iv, &[x0, x1]| {
            rcc.count_segment_ordered_y(x0, iv.min(), x1, iv.max());
            !rcc.is_on_segment()
        });
    }
}

/// Determines the [`Location`] of points relative to an areal geometry (or closed
/// `LinearRing`) using a lazy-loaded 1D Y-interval [`TemplateSTRtree`] index
/// (`geos::algorithm::locate::IndexedPointInAreaLocator`).
///
/// Shares the underlying `Arc<CoordinateSequence>` buffers of closed rings without
/// copying vertex data, so instances are `'static`, `Clone`, `Send`, and `Sync`.
#[derive(Debug, Clone)]
pub struct IndexedPointInAreaLocator {
    rings: Vec<Arc<CoordinateSequence>>,
    envelope: Envelope,
    index: OnceLock<IntervalIndexedGeometry>,
}

impl IndexedPointInAreaLocator {
    /// Creates a new lazy-indexed locator for `geom`.
    ///
    /// Polygonal and closed linear (`LinearRing`) geometries are supported.
    /// Returns [`GeosError::UnsupportedOperation`] if `geom` contains curved geometry types,
    /// matching GEOS `util::ensureNoCurvedTypes(g)`.
    pub fn new(geom: &Geometry) -> GeosResult<Self> {
        Self::from_ref(geom.as_ref())
    }

    /// Creates a new lazy-indexed locator from a borrowed [`GeometryRef`].
    pub fn from_ref(geom: GeometryRef<'_>) -> GeosResult<Self> {
        if geom.has_curved_types() {
            return Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            ));
        }

        let lines = LinearComponentExtracter::extract(geom);
        let mut rings = Vec::with_capacity(lines.len());
        let mut envelope = Envelope::NULL;

        for line in lines {
            // Only include rings of Polygons or closed LinearRings/LineStrings
            if !line.is_closed() {
                continue;
            }
            envelope.expand_to_include_envelope(line.envelope_internal());
            rings.push(Arc::clone(line.shared_coordinates()));
        }

        Ok(Self {
            rings,
            envelope,
            index: OnceLock::new(),
        })
    }

    /// Determines the [`Location`] of any [`Coord`] `p` in the indexed geometry.
    pub fn locate_coord(&self, p: &impl Coord) -> Location {
        if self.rings.is_empty() || !self.envelope.intersects_coord(p) {
            return Location::Exterior;
        }

        self.locate_xy_unchecked_env(p.x(), p.y())
    }

    /// Fast path when the caller has already verified that `(x, y)` lies inside
    /// the target geometry's bounding envelope.
    #[inline]
    pub(crate) fn locate_xy_unchecked_env(&self, x: f64, y: f64) -> Location {
        if self.rings.is_empty() {
            return Location::Exterior;
        }

        let indexed = self
            .index
            .get_or_init(|| IntervalIndexedGeometry::build(&self.rings));

        let mut rcc = RayCrossingCounter::new(&CoordinateXY::new(x, y));
        indexed.query_y(y, &mut rcc);
        rcc.location()
    }

    /// Returns `true` if the internal Y-interval spatial index has been initialized.
    #[inline]
    pub fn is_built(&self) -> bool {
        self.index.get().is_some()
    }
}

impl PointOnGeometryLocator for IndexedPointInAreaLocator {
    #[inline]
    fn locate(&self, p: &CoordinateXY) -> Location {
        self.locate_coord(p)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::constants::MATH_PI;
    use crate::geom::{CurveBuilder, GeometryFactory, Polygon, Surface};

    fn make_circle_ring(
        gf: &GeometryFactory,
        cx: f64,
        cy: f64,
        r: f64,
        n: usize,
    ) -> crate::geom::LinearRing {
        let mut coords = Vec::with_capacity(n + 1);
        for i in 0..n {
            let theta = 2.0 * MATH_PI * (i as f64) / (n as f64);
            coords.push(CoordinateXY::new(
                cx + r * theta.cos(),
                cy + r * theta.sin(),
            ));
        }
        coords.push(coords[0]);
        gf.create_linear_ring(CoordinateSequence::from_xy(&coords))
            .unwrap()
    }

    fn make_2000_vertex_5_hole_polygon(gf: &GeometryFactory) -> Polygon {
        let shell = make_circle_ring(gf, 0.0, 0.0, 100.0, 1500);
        let hole_centers = [
            (-45.0, -45.0, 15.0),
            (45.0, -45.0, 15.0),
            (45.0, 45.0, 15.0),
            (-45.0, 45.0, 15.0),
            (0.0, 0.0, 20.0),
        ];
        let holes = hole_centers
            .iter()
            .map(|&(cx, cy, r)| make_circle_ring(gf, cx, cy, r, 100))
            .collect();
        gf.create_polygon(shell, holes).unwrap()
    }

    #[test]
    fn simple_locator_surfaces_collections_and_curved() {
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
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(3.0, 3.0),
                CoordinateXY::new(7.0, 3.0),
                CoordinateXY::new(7.0, 7.0),
                CoordinateXY::new(3.0, 7.0),
                CoordinateXY::new(3.0, 3.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();

        let locator = SimplePointInAreaLocator::new(&poly);
        assert_eq!(
            locator.locate(&CoordinateXY::new(1.0, 1.0)),
            Location::Interior
        );
        assert_eq!(
            locator.locate(&CoordinateXY::new(5.0, 5.0)),
            Location::Exterior
        );
        assert_eq!(
            locator.locate(&CoordinateXY::new(3.0, 5.0)),
            Location::Boundary
        );
        assert_eq!(
            locator.locate(&CoordinateXY::new(0.0, 0.0)),
            Location::Boundary
        );
        assert!(SimplePointInAreaLocator::is_contained(
            &CoordinateXY::new(1.0, 1.0),
            &poly
        ));
        assert!(!SimplePointInAreaLocator::is_contained(
            &CoordinateXY::new(5.0, 5.0),
            &poly
        ));

        // is_any_point_contained
        let mp: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(5.0, 5.0)),
                gf.create_point_xy(CoordinateXY::new(1.0, 1.0)),
            ])
            .into();
        assert!(SimplePointInAreaLocator::is_any_point_contained(&mp, &poly));
        let mp_out: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(5.0, 5.0)),
                gf.create_point_xy(CoordinateXY::new(20.0, 20.0)),
            ])
            .into();
        assert!(!SimplePointInAreaLocator::is_any_point_contained(
            &mp_out, &poly
        ));

        // CurvePolygon in MultiSurface
        let mut cb = CurveBuilder::new(gf, false, false);
        cb.add_sequence(
            &CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 2.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(0.0, 0.0),
            ]),
            true,
        );
        cb.close_ring();
        let d_curve = cb.into_geometry().unwrap();
        let cp = gf.create_curve_polygon_shell(d_curve).unwrap();
        let ms: Geometry = gf
            .create_multi_surface(vec![Surface::CurvePolygon(cp)])
            .into();
        assert_eq!(
            SimplePointInAreaLocator::locate_point(&CoordinateXY::new(0.5, 1.0), &ms),
            Location::Interior
        );
        assert_eq!(
            SimplePointInAreaLocator::locate_point(&CoordinateXY::new(1.0, 1.0), &ms),
            Location::Boundary
        );
        assert_eq!(
            SimplePointInAreaLocator::locate_point(&CoordinateXY::new(-0.5, 1.0), &ms),
            Location::Exterior
        );
    }

    #[test]
    fn indexed_locator_lazy_init_rejects_curved_and_handles_open_lines() {
        let gf = GeometryFactory::new();

        // Rejects curved geometries cleanly
        let cs: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert!(IndexedPointInAreaLocator::new(&cs).is_err());

        // Open LineString has no closed rings -> always Exterior
        let open_ls: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap()
            .into();
        let open_loc = IndexedPointInAreaLocator::new(&open_ls).unwrap();
        assert_eq!(
            open_loc.locate(&CoordinateXY::new(5.0, 0.0)),
            Location::Exterior
        );

        // LinearRing is supported as a closed ring
        let lr: Geometry = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let lr_loc = IndexedPointInAreaLocator::new(&lr).unwrap();
        assert!(!lr_loc.is_built());
        assert_eq!(
            lr_loc.locate(&CoordinateXY::new(5.0, 5.0)),
            Location::Interior
        );
        assert!(lr_loc.is_built());
        assert_eq!(
            lr_loc.locate(&CoordinateXY::new(0.0, 5.0)),
            Location::Boundary
        );
        assert_eq!(
            lr_loc.locate(&CoordinateXY::new(15.0, 5.0)),
            Location::Exterior
        );
    }

    #[test]
    fn indexed_2000_vertex_5_hole_1000_queries_parity_and_multithreaded() {
        let gf = GeometryFactory::new();
        let poly: Geometry = make_2000_vertex_5_hole_polygon(&gf).into();

        let indexed = IndexedPointInAreaLocator::new(&poly).unwrap();
        let simple = SimplePointInAreaLocator::new(&poly);

        // Deterministic 1,000 query points covering interior, holes, boundary vertices, and exterior
        let mut queries = Vec::with_capacity(1_000);
        // Include exact boundary vertices of shell and holes
        queries.push(CoordinateXY::new(100.0, 0.0));
        queries.push(CoordinateXY::new(20.0, 0.0));
        queries.push(CoordinateXY::new(0.0, 0.0)); // inside central hole
        queries.push(CoordinateXY::new(45.0, 45.0)); // inside NE hole
        queries.push(CoordinateXY::new(75.0, 0.0)); // inside polygon shell outside holes

        let mut seed: u64 = 0x1234_5678_9abc_def1;
        while queries.len() < 1_000 {
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            let x = (((seed >> 33) % 2400) as f64) * 0.1 - 120.0;
            seed = seed
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            let y = (((seed >> 33) % 2400) as f64) * 0.1 - 120.0;
            queries.push(CoordinateXY::new(x, y));
        }

        // Exact parity between IndexedPointInAreaLocator and SimplePointInAreaLocator
        let baseline: Vec<Location> = queries
            .iter()
            .map(|pt| {
                let loc_idx = indexed.locate(pt);
                let loc_smp = simple.locate(pt);
                assert_eq!(loc_idx, loc_smp, "mismatch at {pt}");
                loc_idx
            })
            .collect();

        // Confirm deterministic shared-reference queries across 4 threads
        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4)
                .map(|_| {
                    s.spawn(|| {
                        queries
                            .iter()
                            .map(|pt| indexed.locate(pt))
                            .collect::<Vec<_>>()
                    })
                })
                .collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }
}
