//! Fast rectangle spatial predicates and segment intersection testing matching GEOS 3.15.1
//! (`geos::operation::predicate`):
//! - [`RectangleContains`] (`RectangleContains.h/.cpp`)
//! - [`RectangleIntersects`] (`RectangleIntersects.h/.cpp`)
//! - [`SegmentIntersectionTester`] (`SegmentIntersectionTester.h/.cpp`)

use crate::core::{CoordinateXY, Envelope, GeosError, GeosResult, Location};
use crate::geom::{
    Geometry, GeometryRef, LineString, LinearComponentExtracter, Point, Polygon,
    ShortCircuitedGeometryVisitor, SurfaceRef,
};

use crate::algorithm::line_intersector::LineIntersector;
use crate::algorithm::locate::SimplePointInAreaLocator;

// ============================================================================
// SegmentIntersectionTester
// ============================================================================

/// Tests whether any line segments in two [`LineString`] sets intersect, short-circuiting
/// as soon as an intersection is found (`geos::operation::predicate::SegmentIntersectionTester`).
#[derive(Debug, Clone, Default)]
pub struct SegmentIntersectionTester {
    li: LineIntersector,
    has_intersection: bool,
}

impl SegmentIntersectionTester {
    /// Creates a new `SegmentIntersectionTester`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            li: LineIntersector::new(),
            has_intersection: false,
        }
    }

    /// Resets the internal intersection state to `false`.
    #[inline]
    pub fn reset(&mut self) {
        self.has_intersection = false;
    }

    /// Tests whether `line` intersects any line string in `lines`, resetting state before
    /// scanning (`SegmentIntersectionTester::hasIntersectionWithLineStrings`).
    pub fn has_intersection_with_line_strings(
        &mut self,
        line: &LineString,
        lines: &[&LineString],
    ) -> bool {
        self.has_intersection = false;
        for &test_line in lines {
            self.has_intersection(line, test_line);
            if self.has_intersection {
                break;
            }
        }
        self.has_intersection
    }

    /// Tests whether any segment of `line` intersects any segment of `test_line`
    /// (`SegmentIntersectionTester::hasIntersection`).
    pub fn has_intersection(&mut self, line: &LineString, test_line: &LineString) -> bool {
        let seq0 = line.coordinates_ro();
        let seq0_size = seq0.len();

        let seq1 = test_line.coordinates_ro();
        let seq1_size = seq1.len();

        let mut i = 1;
        while i < seq0_size && !self.has_intersection {
            let pt00 = seq0.get_xyz(i - 1);
            let pt01 = seq0.get_xyz(i);

            let mut j = 1;
            while j < seq1_size && !self.has_intersection {
                let pt10 = seq1.get_xyz(j - 1);
                let pt11 = seq1.get_xyz(j);

                self.li.compute_intersection(&pt00, &pt01, &pt10, &pt11);
                if self.li.has_intersection() {
                    self.has_intersection = true;
                }
                j += 1;
            }
            i += 1;
        }

        self.has_intersection
    }

    /// Tests whether any segment of `line` intersects any segment of `test_line`, using
    /// `line`'s bounding envelope to filter segments of `test_line` before exact tests
    /// (`SegmentIntersectionTester::hasIntersectionWithEnvelopeFilter`).
    pub fn has_intersection_with_envelope_filter(
        &mut self,
        line: &LineString,
        test_line: &LineString,
    ) -> bool {
        let seq0 = line.coordinates_ro();
        let seq0_size = seq0.len();

        let seq1 = test_line.coordinates_ro();
        let seq1_size = seq1.len();

        let line_env = line.envelope_internal();

        let mut i = 1;
        while i < seq1_size && !self.has_intersection {
            let pt10 = seq1.get_xyz(i - 1);
            let pt11 = seq1.get_xyz(i);

            // Skip test if segment envelope does not intersect query envelope
            if !line_env.intersects(&Envelope::from_coords(&pt10, &pt11)) {
                i += 1;
                continue;
            }

            let mut j = 1;
            while j < seq0_size && !self.has_intersection {
                let pt00 = seq0.get_xyz(j - 1);
                let pt01 = seq0.get_xyz(j);

                self.li.compute_intersection(&pt00, &pt01, &pt10, &pt11);
                if self.li.has_intersection() {
                    self.has_intersection = true;
                }
                j += 1;
            }
            i += 1;
        }

        self.has_intersection
    }
}

// ============================================================================
// RectangleContains
// ============================================================================

/// Optimized implementation of the spatial predicate `contains` when the first geometry is
/// an axis-aligned rectangular [`Polygon`] (`geos::operation::predicate::RectangleContains`).
#[derive(Debug, Clone, Copy)]
pub struct RectangleContains<'a> {
    rect_env: &'a Envelope,
}

impl<'a> RectangleContains<'a> {
    /// Creates a new `RectangleContains` tester for rectangular polygon `rect`.
    #[inline]
    pub const fn new(rect: &'a Polygon) -> Self {
        Self {
            rect_env: rect.envelope_internal(),
        }
    }

    /// Convenience static wrapper testing whether rectangular polygon `rect` contains `b`.
    pub fn contains_geometry(rect: &'a Polygon, b: &Geometry) -> GeosResult<bool> {
        Self::new(rect).contains(b)
    }

    /// Tests whether the rectangle contains `geom`.
    ///
    /// Returns [`GeosError::UnsupportedOperation`] if `geom` contains curved geometry types.
    #[inline]
    pub fn contains(&self, geom: &Geometry) -> GeosResult<bool> {
        self.contains_ref(geom.as_ref())
    }

    /// Tests whether the rectangle contains borrowed [`GeometryRef`] `geom`.
    pub fn contains_ref(&self, geom: GeometryRef<'_>) -> GeosResult<bool> {
        if geom.has_curved_types() {
            return Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            ));
        }

        if !self.rect_env.contains(geom.envelope_internal()) {
            return Ok(false);
        }

        // Check that geom is not contained entirely in the rectangle boundary
        if self.is_contained_in_boundary(geom) {
            return Ok(false);
        }

        Ok(true)
    }

    fn is_contained_in_boundary(&self, geom: GeometryRef<'_>) -> bool {
        match geom {
            // Polygons can never be wholly contained in the boundary
            GeometryRef::Polygon(_) => false,
            GeometryRef::Point(p) => self.is_point_contained_in_boundary(p),
            GeometryRef::LineString(l) => self.is_line_string_contained_in_boundary(l),
            GeometryRef::LinearRing(lr) => {
                self.is_line_string_contained_in_boundary(lr.as_line_string())
            }
            _ => {
                for i in 0..geom.num_geometries() {
                    if let Some(comp) = geom.geometry_n(i) {
                        if !comp.is_empty() && !self.is_contained_in_boundary(comp) {
                            return false;
                        }
                    }
                }
                true
            }
        }
    }

    fn is_point_contained_in_boundary(&self, point: &Point) -> bool {
        match point.coordinate() {
            Some(pt) => self.is_coord_contained_in_boundary(&pt),
            None => true,
        }
    }

    #[inline]
    fn is_coord_contained_in_boundary(&self, pt: &CoordinateXY) -> bool {
        pt.x == self.rect_env.min_x()
            || pt.x == self.rect_env.max_x()
            || pt.y == self.rect_env.min_y()
            || pt.y == self.rect_env.max_y()
    }

    fn is_line_string_contained_in_boundary(&self, line: &LineString) -> bool {
        let seq = line.coordinates_ro();
        for i in 0..seq.len().saturating_sub(1) {
            let p0 = seq.get_xy(i);
            let p1 = seq.get_xy(i + 1);
            if !self.is_line_segment_contained_in_boundary(&p0, &p1) {
                return false;
            }
        }
        true
    }

    fn is_line_segment_contained_in_boundary(&self, p0: &CoordinateXY, p1: &CoordinateXY) -> bool {
        if p0.equals_2d(p1) {
            return self.is_coord_contained_in_boundary(p0);
        }

        // Segment is already known to lie inside the rectangle envelope
        if p0.x == p1.x {
            if p0.x == self.rect_env.min_x() || p0.x == self.rect_env.max_x() {
                return true;
            }
        } else if p0.y == p1.y && (p0.y == self.rect_env.min_y() || p0.y == self.rect_env.max_y()) {
            return true;
        }

        false
    }
}

// ============================================================================
// RectangleIntersects
// ============================================================================

struct EnvelopeIntersectsVisitor<'a> {
    rect_env: &'a Envelope,
    intersects: bool,
}

impl ShortCircuitedGeometryVisitor for EnvelopeIntersectsVisitor<'_> {
    fn visit(&mut self, element: GeometryRef<'_>) {
        let element_env = element.envelope_internal();

        if !self.rect_env.intersects(element_env) {
            return;
        }

        // Fully contained -> must intersect
        if self.rect_env.contains(element_env) {
            self.intersects = true;
            return;
        }

        // If the connected element's envelope is completely bisected along either axis,
        // the element must touch/cross the rectangle (Jordan Curve Theorem).
        if element_env.min_x() >= self.rect_env.min_x()
            && element_env.max_x() <= self.rect_env.max_x()
        {
            self.intersects = true;
            return;
        }
        if element_env.min_y() >= self.rect_env.min_y()
            && element_env.max_y() <= self.rect_env.max_y()
        {
            self.intersects = true;
        }
    }

    #[inline]
    fn is_done(&self) -> bool {
        self.intersects
    }
}

struct ContainsPointVisitor<'a> {
    rect_env: &'a Envelope,
    rect_seq: &'a crate::core::CoordinateSequence,
    contains_point: bool,
}

impl ShortCircuitedGeometryVisitor for ContainsPointVisitor<'_> {
    fn visit(&mut self, geom: GeometryRef<'_>) {
        let GeometryRef::Polygon(poly) = geom else {
            return;
        };

        let element_env = poly.envelope_internal();
        if !self.rect_env.intersects(element_env) {
            return;
        }

        // Test each of the 4 corners of the rectangle for inclusion in poly
        let n_corners = self.rect_seq.len().min(4);
        for i in 0..n_corners {
            let rect_pt = self.rect_seq.get_xy(i);
            if !element_env.contains_coord(&rect_pt) {
                continue;
            }
            if SimplePointInAreaLocator::locate_point_in_surface(
                &rect_pt,
                SurfaceRef::Polygon(poly),
            ) != Location::Exterior
            {
                self.contains_point = true;
                return;
            }
        }
    }

    #[inline]
    fn is_done(&self) -> bool {
        self.contains_point
    }
}

struct LineIntersectsVisitor<'a> {
    rect_env: &'a Envelope,
    rect_line: &'a LineString,
    intersects: bool,
}

impl ShortCircuitedGeometryVisitor for LineIntersectsVisitor<'_> {
    fn visit(&mut self, geom: GeometryRef<'_>) {
        let element_env = geom.envelope_internal();
        if !self.rect_env.intersects(element_env) {
            return;
        }

        let lines = LinearComponentExtracter::extract(geom);
        let mut si = SegmentIntersectionTester::new();
        if si.has_intersection_with_line_strings(self.rect_line, &lines) {
            self.intersects = true;
        }
    }

    #[inline]
    fn is_done(&self) -> bool {
        self.intersects
    }
}

/// Optimized implementation of the spatial predicate `intersects` when the first geometry is
/// an axis-aligned rectangular [`Polygon`] (`geos::operation::predicate::RectangleIntersects`).
#[derive(Debug, Clone, Copy)]
pub struct RectangleIntersects<'a> {
    rectangle: &'a Polygon,
    rect_env: &'a Envelope,
}

impl<'a> RectangleIntersects<'a> {
    /// Creates a new `RectangleIntersects` tester for rectangular polygon `new_rect`.
    #[inline]
    pub const fn new(new_rect: &'a Polygon) -> Self {
        Self {
            rectangle: new_rect,
            rect_env: new_rect.envelope_internal(),
        }
    }

    /// Convenience static wrapper testing whether rectangular polygon `rectangle` intersects `b`.
    pub fn intersects_geometry(rectangle: &'a Polygon, b: &Geometry) -> GeosResult<bool> {
        Self::new(rectangle).intersects(b)
    }

    /// Tests whether the rectangle intersects `geom`.
    ///
    /// Returns [`GeosError::UnsupportedOperation`] if `geom` contains curved geometry types.
    #[inline]
    pub fn intersects(&self, geom: &Geometry) -> GeosResult<bool> {
        self.intersects_ref(geom.as_ref())
    }

    /// Tests whether the rectangle intersects borrowed [`GeometryRef`] `geom`.
    pub fn intersects_ref(&self, geom: GeometryRef<'_>) -> GeosResult<bool> {
        if geom.has_curved_types() {
            return Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            ));
        }

        if !self.rect_env.intersects(geom.envelope_internal()) {
            return Ok(false);
        }

        // 1. Test fast envelope relationships
        let mut env_visitor = EnvelopeIntersectsVisitor {
            rect_env: self.rect_env,
            intersects: false,
        };
        env_visitor.apply_to(geom);
        if env_visitor.intersects {
            return Ok(true);
        }

        // 2. Test if any rectangle corner is contained in a target polygon
        let mut cp_visitor = ContainsPointVisitor {
            rect_env: self.rect_env,
            rect_seq: self.rectangle.exterior_ring().coordinates_ro(),
            contains_point: false,
        };
        cp_visitor.apply_to(geom);
        if cp_visitor.contains_point {
            return Ok(true);
        }

        // 3. Test if any line segments intersect the rectangle boundary
        let mut li_visitor = LineIntersectsVisitor {
            rect_env: self.rect_env,
            rect_line: self.rectangle.exterior_ring().as_line_string(),
            intersects: false,
        };
        li_visitor.apply_to(geom);
        Ok(li_visitor.intersects)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateSequence;
    use crate::geom::GeometryFactory;

    fn make_rect(gf: &GeometryFactory, xmin: f64, ymin: f64, xmax: f64, ymax: f64) -> Polygon {
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
            CoordinateXY::new(xmin, ymin),
            CoordinateXY::new(xmax, ymin),
            CoordinateXY::new(xmax, ymax),
            CoordinateXY::new(xmin, ymax),
            CoordinateXY::new(xmin, ymin),
        ]))
        .unwrap()
    }

    #[test]
    fn rectangle_contains_points_lines_polygons_and_boundary_cases() {
        let gf = GeometryFactory::new();
        let rect = make_rect(&gf, 0.0, 0.0, 10.0, 10.0);

        // Interior point -> true; boundary point -> false; exterior point -> false
        let pt_in: Geometry = gf.create_point_xy(CoordinateXY::new(5.0, 5.0)).into();
        let pt_bdy: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 5.0)).into();
        let pt_out: Geometry = gf.create_point_xy(CoordinateXY::new(15.0, 5.0)).into();
        assert!(RectangleContains::contains_geometry(&rect, &pt_in).unwrap());
        assert!(!RectangleContains::contains_geometry(&rect, &pt_bdy).unwrap());
        assert!(!RectangleContains::contains_geometry(&rect, &pt_out).unwrap());

        // Line wholly on boundary -> false; line touching boundary with interior portion -> true
        let line_bdy: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
            ]))
            .unwrap()
            .into();
        let line_diag: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
            ]))
            .unwrap()
            .into();
        assert!(!RectangleContains::contains_geometry(&rect, &line_bdy).unwrap());
        assert!(RectangleContains::contains_geometry(&rect, &line_diag).unwrap());

        // Identical polygon -> true (polygons are never wholly in boundary)
        let rect_geom: Geometry = rect.clone().into();
        assert!(RectangleContains::contains_geometry(&rect, &rect_geom).unwrap());

        // Empty geometry -> false
        let empty: Geometry = gf.create_empty_point(false, false).into();
        assert!(!RectangleContains::contains_geometry(&rect, &empty).unwrap());
    }

    #[test]
    fn rectangle_intersects_envelope_corner_and_segment_paths() {
        let gf = GeometryFactory::new();
        let rect = make_rect(&gf, 0.0, 0.0, 10.0, 10.0);

        // Diagonal line crossing the corner of the rectangle (hits line intersection path)
        let diag_hit: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-2.0, 8.0),
                CoordinateXY::new(2.0, 12.0),
            ]))
            .unwrap()
            .into();
        assert!(RectangleIntersects::intersects_geometry(&rect, &diag_hit).unwrap());

        // Diagonal line passing outside the corner (envelopes intersect, segments do not)
        let diag_miss: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-2.0, 11.0),
                CoordinateXY::new(1.0, 14.0),
            ]))
            .unwrap()
            .into();
        assert!(!RectangleIntersects::intersects_geometry(&rect, &diag_miss).unwrap());

        // Diagonal line whose envelope covers a corner without hitting rect
        let corner_miss: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-5.0, 5.0),
                CoordinateXY::new(5.0, 16.0),
            ]))
            .unwrap()
            .into();
        assert!(!RectangleIntersects::intersects_geometry(&rect, &corner_miss).unwrap());

        // Huge polygon containing the entire rectangle (hits ContainsPointVisitor path)
        let huge: Geometry = make_rect(&gf, -50.0, -50.0, 50.0, 50.0).into();
        assert!(RectangleIntersects::intersects_geometry(&rect, &huge).unwrap());

        // Polygon with a hole completely surrounding the rectangle -> disjoint!
        let outer = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-50.0, -50.0),
                CoordinateXY::new(50.0, -50.0),
                CoordinateXY::new(50.0, 50.0),
                CoordinateXY::new(-50.0, 50.0),
                CoordinateXY::new(-50.0, -50.0),
            ]))
            .unwrap();
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(-5.0, -5.0),
                CoordinateXY::new(-5.0, 15.0),
                CoordinateXY::new(15.0, 15.0),
                CoordinateXY::new(15.0, -5.0),
                CoordinateXY::new(-5.0, -5.0),
            ]))
            .unwrap();
        let donut: Geometry = gf.create_polygon(outer, vec![hole]).unwrap().into();
        assert!(!RectangleIntersects::intersects_geometry(&rect, &donut).unwrap());

        // Curved geometry rejected
        let cs: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert!(RectangleIntersects::intersects_geometry(&rect, &cs).is_err());
        assert!(RectangleContains::contains_geometry(&rect, &cs).is_err());
    }

    #[test]
    fn segment_intersection_tester_direct_and_envelope_filtered() {
        let gf = GeometryFactory::new();
        let l1 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
            ]))
            .unwrap();
        let l2 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap();
        let l3 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(20.0, 20.0),
                CoordinateXY::new(30.0, 30.0),
            ]))
            .unwrap();

        let mut tester = SegmentIntersectionTester::new();
        assert!(!tester.has_intersection_with_line_strings(&l1, &[&l3]));
        assert!(tester.has_intersection_with_line_strings(&l1, &[&l3, &l2]));

        tester.reset();
        assert!(tester.has_intersection_with_envelope_filter(&l1, &l2));
        tester.reset();
        assert!(!tester.has_intersection_with_envelope_filter(&l1, &l3));
    }
}
