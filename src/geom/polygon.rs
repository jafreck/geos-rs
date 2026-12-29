//! 2-dimensional linear polygon geometry (`geos::geom::Polygon`) matching GEOS 3.15.1
//! (`include/geos/geom/Polygon.h`, `src/geom/Polygon.cpp`, `include/geos/geom/SurfaceImpl.h`,
//! and `src/geom/Surface.cpp`).

use std::cmp::Ordering;

use crate::core::{
    CoordinateFilter, CoordinateMutator, CoordinateSequence, CoordinateSequenceFilter,
    CoordinateXY, Dimension, Envelope, GeosError, GeosResult, Orientation, PrecisionModel,
};

use crate::geom::factory::GeometryFactory;
use crate::geom::geometry::{Geometry, GeometrySortIndex, GeometryTypeId};
use crate::geom::linear_ring::LinearRing;
use crate::geom::type_name::{GeometryTypeName, POLYGON_TYPE_NAME};

/// A 2-dimensional linear polygon defined by an exterior [`LinearRing`] shell
/// and zero or more interior [`LinearRing`] holes.
#[derive(Debug, Clone)]
pub struct Polygon {
    shell: LinearRing,
    holes: Vec<LinearRing>,
    precision_model: PrecisionModel,
    srid: i32,
}

impl Polygon {
    /// Constructs a `Polygon` from an exterior shell and interior holes.
    ///
    /// Returns [`GeosError::IllegalArgument`] if:
    /// - a non-empty shell is not closed,
    /// - the shell is empty while any hole is non-empty, or
    /// - any hole is not closed.
    pub fn new(
        shell: LinearRing,
        holes: Vec<LinearRing>,
        factory: &GeometryFactory,
    ) -> GeosResult<Self> {
        Self::validate_rings(&shell, &holes)?;
        Ok(Self {
            shell,
            holes,
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        })
    }

    /// Constructs a `Polygon` with an exterior shell and no holes.
    pub fn from_shell(shell: LinearRing, factory: &GeometryFactory) -> GeosResult<Self> {
        Self::new(shell, Vec::new(), factory)
    }

    /// Constructs an empty `Polygon` with explicit `(has_z, has_m)` flags.
    pub fn empty(has_z: bool, has_m: bool, factory: &GeometryFactory) -> Self {
        let shell = LinearRing::empty(has_z, has_m, factory);
        Self {
            shell,
            holes: Vec::new(),
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        }
    }

    /// Constructs an empty `Polygon` with the given coordinate dimension (`0`, `2`, `3`, or `4`).
    pub fn empty_with_dim(coord_dim: usize, factory: &GeometryFactory) -> GeosResult<Self> {
        let shell = LinearRing::empty_with_dim(coord_dim, factory)?;
        Ok(Self {
            shell,
            holes: Vec::new(),
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        })
    }

    fn validate_rings(shell: &LinearRing, holes: &[LinearRing]) -> GeosResult<()> {
        let shell_is_empty = shell.is_empty();
        if !shell_is_empty && !shell.is_closed() {
            return Err(GeosError::illegal_argument("Exterior ring is not closed"));
        }
        for hole in holes {
            if shell_is_empty && !hole.is_empty() {
                return Err(GeosError::illegal_argument(
                    "shell is empty but holes are not",
                ));
            }
            if !hole.is_closed() {
                return Err(GeosError::illegal_argument("Hole is not closed"));
            }
        }
        Ok(())
    }

    /// Returns a reference to the exterior ring (shell).
    #[inline]
    pub const fn exterior_ring(&self) -> &LinearRing {
        &self.shell
    }

    /// Returns a mutable reference to the exterior ring (shell).
    #[inline]
    pub fn exterior_ring_mut(&mut self) -> &mut LinearRing {
        &mut self.shell
    }

    /// Returns the number of interior rings (holes).
    #[inline]
    pub fn num_interior_rings(&self) -> usize {
        self.holes.len()
    }

    /// Returns a reference to the `n`-th interior ring, or `None` if out of bounds.
    #[inline]
    pub fn interior_ring_n(&self, n: usize) -> Option<&LinearRing> {
        self.holes.get(n)
    }

    /// Returns a mutable reference to the `n`-th interior ring, or `None` if out of bounds.
    #[inline]
    pub fn interior_ring_n_mut(&mut self, n: usize) -> Option<&mut LinearRing> {
        self.holes.get_mut(n)
    }

    /// Returns the slice of all interior rings (holes).
    #[inline]
    pub fn interior_rings(&self) -> &[LinearRing] {
        &self.holes
    }

    /// Returns a mutable slice of all interior rings (holes).
    #[inline]
    pub fn interior_rings_mut(&mut self) -> &mut [LinearRing] {
        &mut self.holes
    }

    /// Consumes this polygon and returns its `(shell, holes)`.
    #[inline]
    pub fn into_rings(self) -> (LinearRing, Vec<LinearRing>) {
        (self.shell, self.holes)
    }

    /// Returns all coordinates of this polygon (shell followed by holes) in a single [`CoordinateSequence`].
    pub fn coordinates(&self) -> CoordinateSequence {
        if self.is_empty() {
            return CoordinateSequence::with_zm(0, self.has_z(), self.has_m());
        }
        let mut seq =
            CoordinateSequence::with_zm_capacity(self.num_points(), self.has_z(), self.has_m());
        seq.append(self.shell.coordinates_ro());
        for hole in &self.holes {
            seq.append(hole.coordinates_ro());
        }
        seq
    }

    /// Returns the first 2D coordinate of the exterior ring, or `None` if empty.
    #[inline]
    pub fn coordinate(&self) -> Option<CoordinateXY> {
        self.shell.coordinate()
    }

    /// Returns the total number of vertices across the shell and all holes.
    pub fn num_points(&self) -> usize {
        let mut n = self.shell.num_points();
        for hole in &self.holes {
            n += hole.num_points();
        }
        n
    }

    /// Returns `true` if the exterior ring is empty.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.shell.is_empty()
    }

    /// Returns [`Dimension::A`] (`2`).
    #[inline]
    pub const fn dimension(&self) -> Dimension {
        Dimension::A
    }

    /// Returns [`Dimension::L`] (`1`).
    #[inline]
    pub const fn boundary_dimension(&self) -> Dimension {
        Dimension::L
    }

    /// Returns the maximum coordinate dimension (`2`, `3`, or `4`) across shell and holes.
    pub fn coordinate_dimension(&self) -> u8 {
        let mut dim = 2u8.max(self.shell.coordinate_dimension());
        for hole in &self.holes {
            dim = dim.max(hole.coordinate_dimension());
        }
        dim
    }

    /// Returns `true` if the shell or any hole stores Z ordinates.
    pub fn has_z(&self) -> bool {
        self.shell.has_z() || self.holes.iter().any(LinearRing::has_z)
    }

    /// Returns `true` if the shell or any hole stores M ordinates.
    pub fn has_m(&self) -> bool {
        self.shell.has_m() || self.holes.iter().any(LinearRing::has_m)
    }

    /// Returns `"Polygon"`.
    #[inline]
    pub const fn geometry_type(&self) -> &'static str {
        POLYGON_TYPE_NAME
    }

    /// Returns [`GeometryTypeId::Polygon`].
    #[inline]
    pub const fn geometry_type_id(&self) -> GeometryTypeId {
        GeometryTypeId::Polygon
    }

    /// Returns [`GeometrySortIndex::Polygon`].
    #[inline]
    pub const fn sort_index(&self) -> GeometrySortIndex {
        GeometrySortIndex::Polygon
    }

    /// Returns the cached bounding [`Envelope`] of the exterior ring (null if empty).
    #[inline]
    pub const fn envelope_internal(&self) -> &Envelope {
        self.shell.envelope_internal()
    }

    /// Returns the bounding box as a [`Geometry`].
    pub fn envelope(&self) -> Geometry {
        self.factory().to_geometry(self.envelope_internal())
    }

    /// Returns the 2D planar area of this polygon (exterior ring area minus hole areas).
    pub fn area(&self) -> f64 {
        let mut area = ring_area(self.shell.coordinates_ro());
        for hole in &self.holes {
            area -= ring_area(hole.coordinates_ro());
        }
        area
    }

    /// Returns the 2D planar perimeter of this polygon (sum of shell and hole lengths).
    pub fn length(&self) -> f64 {
        let mut len = self.shell.length();
        for hole in &self.holes {
            len += hole.length();
        }
        len
    }

    /// Returns `true` if this polygon is an axis-aligned rectangle with no holes and 5 vertices,
    /// matching GEOS `Polygon::isRectangle()`.
    pub fn is_rectangle(&self) -> bool {
        if !self.holes.is_empty() {
            return false;
        }
        if self.shell.num_points() != 5 {
            return false;
        }

        let seq = self.shell.coordinates_ro();
        let env = self.envelope_internal();

        // Check vertices lie on envelope corners
        for i in 0..5 {
            let x = seq.get_x(i);
            if !(x == env.min_x() || x == env.max_x()) {
                return false;
            }
            let y = seq.get_y(i);
            if !(y == env.min_y() || y == env.max_y()) {
                return false;
            }
        }

        // Check vertices alternate strictly horizontal / vertical steps
        let mut prev_x = seq.get_x(0);
        let mut prev_y = seq.get_y(0);
        for i in 1..=4 {
            let x = seq.get_x(i);
            let y = seq.get_y(i);
            let x_changed = x != prev_x;
            let y_changed = y != prev_y;
            if x_changed == y_changed {
                return false;
            }
            prev_x = x;
            prev_y = y;
        }
        true
    }

    /// Returns the boundary of this polygon:
    /// - an empty `MultiLineString` if empty,
    /// - a single `LineString` (converted from `shell`) if there are no holes, or
    /// - a `MultiLineString` containing `LineString`s for the shell and every hole.
    pub fn boundary(&self) -> Geometry {
        let factory = self.factory();
        if self.is_empty() {
            return Geometry::MultiLineString(factory.create_empty_multi_line_string());
        }
        if self.holes.is_empty() {
            return Geometry::LineString(self.shell.to_line_string().with_factory(&factory));
        }
        let mut rings = Vec::with_capacity(self.holes.len() + 1);
        rings.push(self.shell.to_line_string().with_factory(&factory));
        for hole in &self.holes {
            rings.push(hole.to_line_string().with_factory(&factory));
        }
        Geometry::MultiLineString(factory.create_multi_line_string(rings))
    }

    /// Returns the SRID of this polygon.
    #[inline]
    pub const fn srid(&self) -> i32 {
        self.srid
    }

    /// Sets the SRID of this polygon.
    #[inline]
    pub fn set_srid(&mut self, srid: i32) {
        self.srid = srid;
    }

    /// Returns the [`PrecisionModel`] associated with this polygon.
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        &self.precision_model
    }

    /// Returns a [`GeometryFactory`] matching this polygon's precision model and SRID.
    #[inline]
    pub const fn factory(&self) -> GeometryFactory {
        GeometryFactory::with_precision_and_srid(self.precision_model, self.srid)
    }

    /// Returns a clone adopting `factory`'s precision model and SRID.
    pub(crate) fn with_factory(&self, factory: &GeometryFactory) -> Self {
        Self {
            shell: self.shell.with_factory(factory),
            holes: self.holes.iter().map(|h| h.with_factory(factory)).collect(),
            precision_model: *factory.precision_model(),
            srid: factory.srid(),
        }
    }

    /// Applies a ring orientation convention: exterior ring is oriented clockwise if
    /// `exterior_cw` is `true` (else CCW), and interior rings are oriented oppositely.
    pub fn orient_rings(&mut self, exterior_cw: bool) {
        self.shell.orient(exterior_cw);
        for hole in &mut self.holes {
            hole.orient(!exterior_cw);
        }
    }

    /// Normalizes this polygon in place matching GEOS 3.15.1 `Polygon::normalize()`:
    /// - exterior ring starts at its lexicographically smallest 2D vertex, oriented clockwise,
    /// - each interior ring starts at its lexicographically smallest 2D vertex, oriented CCW,
    /// - interior rings are sorted in descending order (`a.compare_to(b) > 0`).
    pub fn normalize(&mut self) {
        Self::normalize_ring(&mut self.shell, true);
        for hole in &mut self.holes {
            Self::normalize_ring(hole, false);
        }
        self.holes.sort_by(|a, b| b.cmp_geom(a));
    }

    fn normalize_ring(ring: &mut LinearRing, clockwise: bool) {
        if ring.is_empty() {
            return;
        }
        let ring_coords = ring.coordinates_ro();
        let min_index = ring_coords.min_coordinate_index().unwrap_or(0);
        let switch_orientation = Orientation::is_ccw(ring_coords) == clockwise;

        if min_index == 0 && !switch_orientation {
            return;
        }

        let mut coords = CoordinateSequence::with_zm_capacity(
            ring_coords.len(),
            ring_coords.has_z(),
            ring_coords.has_m(),
        );
        // Exclude last (repeated) point, rotate, close ring with allow_repeated=false
        coords.append_range(ring_coords, 0, ring_coords.len() - 2);
        coords.scroll(min_index);
        coords.close_ring(false);
        if switch_orientation {
            coords.reverse();
        }
        ring.set_points(coords);
    }

    /// Returns a new `Polygon` with its shell and every hole reversed.
    pub fn reverse(&self) -> Self {
        if self.is_empty() {
            return self.clone();
        }
        let shell = self.shell.reverse();
        let holes = self.holes.iter().map(LinearRing::reverse).collect();
        Self {
            shell,
            holes,
            precision_model: self.precision_model,
            srid: self.srid,
        }
    }

    /// Tests 2D structural equality within `tolerance` against another `Polygon`.
    pub fn equals_exact(&self, other: &Self, tolerance: f64) -> bool {
        if !self.shell.equals_exact(&other.shell, tolerance) {
            return false;
        }
        if self.holes.len() != other.holes.len() {
            return false;
        }
        for (h1, h2) in self.holes.iter().zip(other.holes.iter()) {
            if !h1.equals_exact(h2, tolerance) {
                return false;
            }
        }
        true
    }

    /// Tests strict equality across all active dimensions (X, Y, Z, M, with `NaN == NaN`).
    pub fn equals_identical(&self, other: &Self) -> bool {
        if self.holes.len() != other.holes.len() {
            return false;
        }
        if !self.shell.equals_identical(&other.shell) {
            return false;
        }
        for (h1, h2) in self.holes.iter().zip(other.holes.iter()) {
            if !h1.equals_identical(h2) {
                return false;
            }
        }
        true
    }

    /// Compares this polygon to another (`-1`, `0`, or `1`), matching `Surface::compareToSameClass`.
    pub fn compare_to(&self, other: &Self) -> i32 {
        match self.cmp_geom(other) {
            Ordering::Less => -1,
            Ordering::Equal => 0,
            Ordering::Greater => 1,
        }
    }

    /// Compares this polygon to another returning a total [`Ordering`].
    ///
    /// Matches GEOS `Surface::compareToSameClass`: compares empty state, then shell,
    /// then hole count, then each hole in order.
    pub fn cmp_geom(&self, other: &Self) -> Ordering {
        if self.is_empty() && other.is_empty() {
            return Ordering::Equal;
        }
        if self.is_empty() {
            return Ordering::Less;
        }
        if other.is_empty() {
            return Ordering::Greater;
        }
        match self.shell.cmp_geom(&other.shell) {
            Ordering::Equal => {}
            ord => return ord,
        }
        match self.holes.len().cmp(&other.holes.len()) {
            Ordering::Equal => {}
            ord => return ord,
        }
        for (h1, h2) in self.holes.iter().zip(other.holes.iter()) {
            match h1.cmp_geom(h2) {
                Ordering::Equal => {}
                ord => return ord,
            }
        }
        Ordering::Equal
    }

    /// Applies a read-only [`CoordinateFilter`] to shell and all holes.
    pub fn apply_ro(&self, filter: &mut (impl CoordinateFilter + ?Sized)) {
        self.shell.apply_ro(filter);
        for hole in &self.holes {
            if filter.is_done() {
                break;
            }
            hole.apply_ro(filter);
        }
    }

    /// Applies a read-write [`CoordinateMutator`] to shell and all holes, refreshing envelopes.
    pub fn apply_rw(&mut self, filter: &mut (impl CoordinateMutator + ?Sized)) {
        self.shell.apply_rw(filter);
        for hole in &mut self.holes {
            if filter.is_done() {
                break;
            }
            hole.apply_rw(filter);
        }
    }

    /// Visits shell and all holes' underlying [`CoordinateSequence`]s mutably (including when empty).
    pub fn visit_sequences_mut(&mut self, f: &mut impl FnMut(&mut CoordinateSequence)) {
        self.shell.visit_sequences_mut(f);
        for hole in &mut self.holes {
            hole.visit_sequences_mut(f);
        }
    }

    /// Applies a read-only [`CoordinateSequenceFilter`] to shell and all holes.
    pub fn apply_sequence_ro(&self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        self.shell.apply_sequence_ro(filter);
        for hole in &self.holes {
            if filter.is_done() {
                break;
            }
            hole.apply_sequence_ro(filter);
        }
    }

    /// Applies a read-write [`CoordinateSequenceFilter`] to shell and all holes.
    pub fn apply_sequence_rw(&mut self, filter: &mut (impl CoordinateSequenceFilter + ?Sized)) {
        self.shell.apply_sequence_rw(filter);
        for hole in &mut self.holes {
            if filter.is_done() {
                break;
            }
            hole.apply_sequence_rw(filter);
        }
        if filter.is_geometry_changed() {
            self.geometry_changed();
        }
    }

    /// Recomputes cached state (ring envelopes) after coordinate modifications.
    pub fn geometry_changed(&mut self) {
        self.shell.geometry_changed();
        for hole in &mut self.holes {
            hole.geometry_changed();
        }
    }

    /// Local geometry-changed hook (shell holds the polygon envelope).
    #[inline]
    pub fn geometry_changed_action(&mut self) {
        self.shell.geometry_changed_action();
    }
}

impl GeometryTypeName for Polygon {
    const NAME: &'static str = POLYGON_TYPE_NAME;
}

/// Computes the unsigned planar area of a closed ring via the GEOS Shoelace formula
/// (`geos::algorithm::Area::ofRing(const CoordinateSequence*)`).
pub(crate) fn ring_area(ring: &CoordinateSequence) -> f64 {
    signed_ring_area(ring).abs()
}

/// Computes the signed planar area of a ring matching `geos::algorithm::Area::ofRingSigned`.
fn signed_ring_area(ring: &CoordinateSequence) -> f64 {
    let n = ring.len();
    if n < 3 {
        return 0.0;
    }
    let mut p1 = ring.get_xy(0);
    let mut p2 = ring.get_xy(1);
    let x0 = p1.x;
    p2.x -= x0;
    let mut sum = 0.0;
    for i in 1..(n - 1) {
        let p0_y = p1.y;
        p1.x = p2.x;
        p1.y = p2.y;
        p2 = ring.get_xy(i + 1);
        p2.x -= x0;
        sum += p1.x * (p0_y - p2.y);
    }
    sum / 2.0
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{Coordinate, FnCoordinateMutator};

    fn make_ring(gf: &GeometryFactory, pts: &[(f64, f64)]) -> LinearRing {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_linear_ring(CoordinateSequence::from_xy(&coords))
            .unwrap()
    }

    #[test]
    fn polygon_validation_area_perimeter_and_rectangle() {
        let gf = GeometryFactory::new();

        // Empty polygon
        let empty = gf.create_empty_polygon(true, false);
        assert!(empty.is_empty());
        assert!(empty.has_z());
        assert!(!empty.has_m());
        assert_eq!(empty.coordinate_dimension(), 3);
        assert_eq!(empty.area(), 0.0);
        assert_eq!(empty.length(), 0.0);
        assert!(!empty.is_rectangle());
        assert!(empty.envelope_internal().is_null());
        assert_eq!(
            empty.boundary().geometry_type_id(),
            GeometryTypeId::MultiLineString
        );
        assert!(empty.boundary().is_empty());

        // Empty shell + non-empty hole must error
        let empty_shell = gf.create_empty_linear_ring(false, false);
        let hole = make_ring(
            &gf,
            &[(2.0, 2.0), (4.0, 2.0), (4.0, 4.0), (2.0, 4.0), (2.0, 2.0)],
        );
        assert!(gf
            .create_polygon(empty_shell.clone(), vec![hole.clone()])
            .is_err());
        // Empty shell + empty hole is allowed
        let empty_hole = gf.create_empty_linear_ring(false, false);
        assert!(gf.create_polygon(empty_shell, vec![empty_hole]).is_ok());

        // 10x10 rectangle
        let shell = make_ring(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
        );
        let rect = gf.create_polygon_shell(shell.clone()).unwrap();
        assert!(rect.is_rectangle());
        assert_eq!(rect.area(), 100.0);
        assert_eq!(rect.length(), 40.0);
        assert_eq!(
            rect.envelope_internal(),
            &Envelope::from_xy(0.0, 10.0, 0.0, 10.0)
        );
        // Boundary without holes is a LineString (not LinearRing)
        let bdy = rect.boundary();
        assert_eq!(bdy.geometry_type_id(), GeometryTypeId::LineString);
        assert_eq!(bdy.num_points(), 5);

        // Rectangle with a 2x2 hole is no longer is_rectangle, area = 96, perimeter = 48
        let with_hole = gf.create_polygon(shell, vec![hole]).unwrap();
        assert!(!with_hole.is_rectangle());
        assert_eq!(with_hole.area(), 96.0);
        assert_eq!(with_hole.length(), 48.0);
        assert_eq!(with_hole.num_points(), 10);
        assert_eq!(with_hole.coordinates().len(), 10);
        let bdy_h = with_hole.boundary();
        assert_eq!(bdy_h.geometry_type_id(), GeometryTypeId::MultiLineString);
        assert_eq!(bdy_h.num_geometries(), 2);

        // Rotated diamond is NOT a rectangle
        let diamond = gf
            .create_polygon_shell(make_ring(
                &gf,
                &[(5.0, 0.0), (10.0, 5.0), (5.0, 10.0), (0.0, 5.0), (5.0, 0.0)],
            ))
            .unwrap();
        assert!(!diamond.is_rectangle());
        assert_eq!(diamond.area(), 50.0);

        // Degenerate zero-width box is NOT a rectangle
        let degen = gf
            .create_polygon_shell(make_ring(
                &gf,
                &[(0.0, 0.0), (0.0, 0.0), (0.0, 5.0), (0.0, 5.0), (0.0, 0.0)],
            ))
            .unwrap();
        assert!(!degen.is_rectangle());
    }

    #[test]
    fn polygon_normalize_orient_reverse_and_equality() {
        let gf = GeometryFactory::new();
        // CCW shell starting at (10, 10)
        let shell = make_ring(
            &gf,
            &[
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
            ],
        );
        // Two CW holes: hole_a at x=1..2, hole_b at x=5..6
        let hole_a = make_ring(
            &gf,
            &[(1.0, 1.0), (1.0, 2.0), (2.0, 2.0), (2.0, 1.0), (1.0, 1.0)],
        );
        let hole_b = make_ring(
            &gf,
            &[(5.0, 5.0), (5.0, 6.0), (6.0, 6.0), (6.0, 5.0), (5.0, 5.0)],
        );
        let mut poly = gf.create_polygon(shell, vec![hole_a, hole_b]).unwrap();
        poly.normalize();

        // Shell must be CW starting at (0, 0)
        assert!(!Orientation::is_ccw(poly.exterior_ring().coordinates_ro()));
        assert_eq!(
            poly.exterior_ring().start_coordinate(),
            Some(CoordinateXY::new(0.0, 0.0))
        );
        // Holes must be CCW and sorted DESCENDING (hole_b before hole_a!)
        assert!(Orientation::is_ccw(
            poly.interior_ring_n(0).unwrap().coordinates_ro()
        ));
        assert!(Orientation::is_ccw(
            poly.interior_ring_n(1).unwrap().coordinates_ro()
        ));
        assert_eq!(
            poly.interior_ring_n(0).unwrap().start_coordinate(),
            Some(CoordinateXY::new(5.0, 5.0))
        );
        assert_eq!(
            poly.interior_ring_n(1).unwrap().start_coordinate(),
            Some(CoordinateXY::new(1.0, 1.0))
        );

        // orient_rings(false) => exterior CCW, holes CW
        poly.orient_rings(false);
        assert!(Orientation::is_ccw(poly.exterior_ring().coordinates_ro()));
        assert!(!Orientation::is_ccw(
            poly.interior_ring_n(0).unwrap().coordinates_ro()
        ));

        // reverse flips orientations
        let rev = poly.reverse();
        assert!(!Orientation::is_ccw(rev.exterior_ring().coordinates_ro()));
        assert!(Orientation::is_ccw(
            rev.interior_ring_n(0).unwrap().coordinates_ro()
        ));

        // apply_rw updates shell envelope
        let mut shift = FnCoordinateMutator(|c: &mut CoordinateXY| {
            c.x += 50.0;
            c.y += 25.0;
        });
        poly.apply_rw(&mut shift);
        assert_eq!(
            poly.envelope_internal(),
            &Envelope::from_xy(50.0, 60.0, 25.0, 35.0)
        );

        // equals_exact ignores Z, equals_identical checks Z
        let p2d = gf
            .create_polygon_shell(make_ring(
                &gf,
                &[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 0.0)],
            ))
            .unwrap();
        let p3d = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xyz(&[
                Coordinate::new_xyz(0.0, 0.0, 5.0),
                Coordinate::new_xyz(1.0, 0.0, 5.0),
                Coordinate::new_xyz(1.0, 1.0, 5.0),
                Coordinate::new_xyz(0.0, 0.0, 5.0),
            ]))
            .unwrap();
        assert!(p2d.equals_exact(&p3d, 0.0));
        assert!(!p2d.equals_identical(&p3d));
    }
}
