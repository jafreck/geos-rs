//! Incremental horizontal ray-crossing counter (`geos::algorithm::RayCrossingCounter`)
//! matching GEOS 3.15.1 (`include/geos/algorithm/RayCrossingCounter.h` and
//! `src/algorithm/RayCrossingCounter.cpp`).

use std::sync::Arc;

use crate::core::{
    CGAlgorithmsDD, CircularArcs, Coord, CoordinateSequence, CoordinateXY, Envelope, Location,
    TrianglePredicate,
};
use crate::geom::{CircularArc, CurveRef, SimpleCurveRef};

/// Checks whether point `p` lies on `arc`, safely handling 3-point full circles (`p0 == p2`)
/// where `TrianglePredicate::is_in_circle_robust(p0, p1, p2, p)` would degenerate.
#[inline]
pub(crate) fn arc_contains_point(arc: &CircularArc, p: &impl Coord) -> bool {
    if arc.is_circle() {
        let c = arc.center();
        let p0 = arc.p0();
        let p1 = arc.p1();
        let p_orth = CoordinateXY::new(c.x - (p0.y - c.y), c.y + (p0.x - c.x));
        p.equals_2d(&p0)
            || p.equals_2d(&p1)
            || TrianglePredicate::is_in_circle_robust(&p0, &p1, &p_orth, p) == Location::Boundary
    } else {
        arc.contains_point(p)
    }
}

/// Counts the number of segments or circular arcs crossed by a horizontal ray extending
/// to the right (`+X`) from a test point, in an incremental fashion.
///
/// Mirrors `geos::algorithm::RayCrossingCounter`.
#[derive(Debug, Clone)]
pub struct RayCrossingCounter {
    point: CoordinateXY,
    crossing_count: usize,
    is_point_on_segment: bool,
}

impl RayCrossingCounter {
    /// Creates a new `RayCrossingCounter` for the given test point.
    #[inline]
    pub fn new(point: &impl Coord) -> Self {
        Self {
            point: point.to_xy(),
            crossing_count: 0,
            is_point_on_segment: false,
        }
    }

    /// Determines the [`Location`] of point `p` relative to a closed linear ring
    /// represented as a [`CoordinateSequence`] (`RayCrossingCounter::locatePointInRing`).
    pub fn locate_point_in_ring(p: &impl Coord, ring: &CoordinateSequence) -> Location {
        let mut rcc = Self::new(p);
        let n = ring.len();
        for i in 1..n {
            let p1 = ring.get_xy(i - 1);
            let p2 = ring.get_xy(i);
            rcc.count_segment(&p1, &p2);
            if rcc.is_on_segment() {
                return rcc.location();
            }
        }
        rcc.location()
    }

    /// Determines the [`Location`] of point `p` relative to a closed linear ring
    /// represented as a slice of coordinates.
    pub fn locate_point_in_ring_coords<C: Coord>(p: &impl Coord, ring: &[C]) -> Location {
        let mut rcc = Self::new(p);
        for i in 1..ring.len() {
            rcc.count_segment(&ring[i - 1], &ring[i]);
            if rcc.is_on_segment() {
                return rcc.location();
            }
        }
        rcc.location()
    }

    /// Determines the [`Location`] of point `p` relative to a closed [`CurveRef`] ring
    /// (supporting `LinearRing`, `LineString`, `CircularString`, and `CompoundCurve`).
    pub fn locate_point_in_ring_curve(p: &impl Coord, ring: CurveRef<'_>) -> Location {
        let mut rcc = Self::new(p);
        for i in 0..ring.num_curves() {
            if let Some(curve) = ring.curve_n(i) {
                match curve {
                    SimpleCurveRef::CircularString(cs) => {
                        for arc in cs.arcs() {
                            rcc.count_arc(arc);
                            if rcc.is_on_segment() {
                                return rcc.location();
                            }
                        }
                    }
                    SimpleCurveRef::LineString(ls) => {
                        rcc.process_sequence(ls.coordinates_ro(), true);
                    }
                    SimpleCurveRef::LinearRing(lr) => {
                        rcc.process_sequence(lr.coordinates_ro(), true);
                    }
                }
                if rcc.is_on_segment() {
                    return rcc.location();
                }
            }
        }
        rcc.location()
    }

    /// Counts all segments (`is_linear == true`) or 3-point circular arcs (`is_linear == false`)
    /// in `seq` (`RayCrossingCounter::processSequence`).
    pub fn process_sequence(&mut self, seq: &CoordinateSequence, is_linear: bool) {
        if self.is_on_segment() {
            return;
        }
        if is_linear {
            for i in 1..seq.len() {
                let p1 = seq.get_xy(i - 1);
                let p2 = seq.get_xy(i);
                self.count_segment(&p1, &p2);
                if self.is_on_segment() {
                    return;
                }
            }
        } else if seq.len() >= 3 {
            let shared = Arc::new(seq.clone());
            self.process_shared_arc_sequence(&shared);
        }
    }

    /// Counts all 3-point circular arcs in an already-shared `Arc<CoordinateSequence>`
    /// without cloning the underlying buffer.
    pub fn process_shared_arc_sequence(&mut self, seq: &Arc<CoordinateSequence>) {
        if self.is_on_segment() {
            return;
        }
        let mut i = 2;
        while i < seq.len() {
            let arc = CircularArc::new(Arc::clone(seq), i - 2);
            self.count_arc(&arc);
            if self.is_on_segment() {
                return;
            }
            i += 2;
        }
    }

    /// Counts a single linear segment `p1 -> p2` (`RayCrossingCounter::countSegment`).
    pub fn count_segment(&mut self, p1: &impl Coord, p2: &impl Coord) {
        let p1x = p1.x();
        let p1y = p1.y();
        let p2x = p2.x();
        let p2y = p2.y();

        // Check if the segment is strictly to the left of the test point
        if p1x < self.point.x && p2x < self.point.x {
            return;
        }

        // Check if the point is equal to the current ring vertex
        if self.point.x == p2x && self.point.y == p2y {
            self.is_point_on_segment = true;
            return;
        }

        // For horizontal segments, check if the point is on the segment.
        // Otherwise, horizontal segments are not counted.
        if p1y == self.point.y && p2y == self.point.y {
            let (minx, maxx) = if p1x > p2x { (p2x, p1x) } else { (p1x, p2x) };
            if self.point.x >= minx && self.point.x <= maxx {
                self.is_point_on_segment = true;
            }
            return;
        }

        // Evaluate all non-horizontal segments which cross a horizontal ray
        // to the right of the test pt.
        // Convention to avoid double-counting shared vertices:
        // - upward edge includes starting endpoint, excludes final endpoint
        // - downward edge excludes starting endpoint, includes final endpoint
        if (p1y > self.point.y && p2y <= self.point.y)
            || (p2y > self.point.y && p1y <= self.point.y)
        {
            if p1x > self.point.x && p2x > self.point.x {
                self.crossing_count += 1;
                return;
            }
            let mut sign = CGAlgorithmsDD::orientation_index_xy_unchecked(
                p1x,
                p1y,
                p2x,
                p2y,
                self.point.x,
                self.point.y,
            );
            if sign == 0 {
                self.is_point_on_segment = true;
                return;
            }
            if p2y < p1y {
                sign = -sign;
            }
            if sign > 0 {
                self.crossing_count += 1;
            }
        }
    }

    /// Fast-path segment counter for Y-interval-indexed queries where `y0 <= y1`
    /// and `y0 <= self.point.y <= y1` are guaranteed by the interval tree.
    #[inline]
    pub(crate) fn count_segment_ordered_y(&mut self, x0: f64, y0: f64, x1: f64, y1: f64) {
        let px = self.point.x;
        let py = self.point.y;

        if x0 < px && x1 < px {
            return;
        }

        if (px == x0 && py == y0) || (px == x1 && py == y1) {
            self.is_point_on_segment = true;
            return;
        }

        if y0 == y1 {
            let (minx, maxx) = if x0 > x1 { (x1, x0) } else { (x0, x1) };
            if px >= minx && px <= maxx {
                self.is_point_on_segment = true;
            }
            return;
        }

        // Since y0 <= py <= y1 and y0 < y1, the upward segment crosses the ray
        // iff y1 > py (lower endpoint y0 included, upper endpoint y1 excluded).
        if y1 > py {
            if x0 > px && x1 > px {
                self.crossing_count += 1;
                return;
            }
            let sign = CGAlgorithmsDD::orientation_index_xy_unchecked(x0, y0, x1, y1, px, py);
            if sign == 0 {
                self.is_point_on_segment = true;
            } else if sign > 0 {
                self.crossing_count += 1;
            }
        }
    }

    /// Counts a single [`CircularArc`] (`RayCrossingCounter::countArc`).
    pub fn count_arc(&mut self, arc: &CircularArc) {
        // If the arc is degenerate, process it as two line segments
        if arc.is_linear() {
            self.count_segment(&arc.p0(), &arc.p1());
            self.count_segment(&arc.p1(), &arc.p2());
            return;
        }

        // Check if the arc is strictly to the left of the test point
        let mut arc_envelope = Envelope::NULL;
        CircularArcs::expand_envelope(&mut arc_envelope, &arc.p0(), &arc.p1(), &arc.p2());

        if arc_envelope.max_x() < self.point.x {
            return;
        }

        // Evaluate all arcs whose envelope spans point.y
        if arc_envelope.max_y() >= self.point.y && arc_envelope.min_y() <= self.point.y {
            if arc_contains_point(arc, &self.point) {
                self.is_point_on_segment = true;
                return;
            }

            let int_pts = Self::points_intersecting_horizontal_ray(arc, &self.point);
            if !int_pts[0].is_null() && Self::should_count_crossing(arc, &int_pts[0]) {
                self.crossing_count += 1;
            }
            if !int_pts[1].is_null() && Self::should_count_crossing(arc, &int_pts[1]) {
                self.crossing_count += 1;
            }
        }
    }

    /// Returns whether a ray-arc intersection at `q` should be counted as a crossing
    /// (`RayCrossingCounter::shouldCountCrossing`).
    pub fn should_count_crossing(arc: &CircularArc, q: &impl Coord) -> bool {
        let c = arc.center();
        let qx = q.x();
        let qy = q.y();

        // Count an intersection point if:
        // a) it is in the interior of the arc (and not a horizontal tangent at x == c.x),
        // b) it is at the start of the arc and the arc is directed upward there, or
        // c) it is at the end of the arc and the arc is directed downward there.
        if q.equals_2d(&arc.p0()) {
            if arc.is_ccw() {
                qx > c.x || (qx == c.x && qy < c.y)
            } else {
                qx < c.x || (qx == c.x && qy < c.y)
            }
        } else if q.equals_2d(&arc.p2()) {
            if arc.is_ccw() {
                qx < c.x || (qx == c.x && qy < c.y)
            } else {
                qx > c.x || (qx == c.x && qy < c.y)
            }
        } else {
            // Ignore rays tangent to the arc interior (top/bottom extrema)
            qx != c.x
        }
    }

    /// Returns 0–2 unique intersection points between `arc` and a horizontal ray extending
    /// rightward from `origin` (`RayCrossingCounter::pointsIntersectingHorizontalRay`).
    ///
    /// Unused slots are set to [`CoordinateXY::NULL`].
    pub fn points_intersecting_horizontal_ray(
        arc: &CircularArc,
        origin: &impl Coord,
    ) -> [CoordinateXY; 2] {
        let c = arc.center();
        let r = arc.radius();

        let dy = origin.y() - c.y;
        let dx = (r * r - dy * dy).sqrt();

        let mut int_pt1 = CoordinateXY::new(c.x - dx, origin.y());
        let mut int_pt2 = CoordinateXY::new(c.x + dx, origin.y());

        // Snap computed points to control points of the arc when within eps
        let eps = 1e-14;
        for pt in arc.iter() {
            if origin.y() == pt.y {
                if int_pt1.distance(&pt) < eps {
                    int_pt1 = pt;
                }
                if int_pt2.distance(&pt) < eps {
                    int_pt2 = pt;
                }
            }
        }

        let mut ret = [CoordinateXY::NULL, CoordinateXY::NULL];
        let mut pos = 0;
        if int_pt1.x >= origin.x() && arc.contains_point_on_circle(&int_pt1) {
            ret[pos] = int_pt1;
            pos += 1;
        }
        if int_pt2 != int_pt1 && int_pt2.x >= origin.x() && arc.contains_point_on_circle(&int_pt2) {
            ret[pos] = int_pt2;
        }
        ret
    }

    /// Reports whether the test point lies exactly on one of the supplied segments/arcs.
    #[inline]
    pub const fn is_on_segment(&self) -> bool {
        self.is_point_on_segment
    }

    /// Returns the computed [`Location`] of the test point relative to the processed ring/polygon.
    #[inline]
    pub const fn location(&self) -> Location {
        if self.is_point_on_segment {
            return Location::Boundary;
        }
        if (self.crossing_count % 2) == 1 {
            return Location::Interior;
        }
        Location::Exterior
    }

    /// Returns `true` if the test point lies in or on the ring/polygon (`location() != Exterior`).
    #[inline]
    pub const fn is_point_in_polygon(&self) -> bool {
        !matches!(self.location(), Location::Exterior)
    }

    /// Returns the raw crossing count accumulated so far.
    #[inline]
    pub const fn count(&self) -> usize {
        self.crossing_count
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::{CurveBuilder, GeometryFactory};

    #[test]
    fn linear_ring_interior_boundary_exterior_and_vertices() {
        // Concave L-shaped ring
        let ring = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(10.0, 4.0),
            CoordinateXY::new(4.0, 4.0),
            CoordinateXY::new(4.0, 10.0),
            CoordinateXY::new(0.0, 10.0),
            CoordinateXY::new(0.0, 0.0),
        ]);

        // Strictly interior
        assert_eq!(
            RayCrossingCounter::locate_point_in_ring(&CoordinateXY::new(2.0, 2.0), &ring),
            Location::Interior
        );
        // Ray passes horizontally through reflex vertex (4, 4) and horizontal edge (4,4)-(10,4)
        assert_eq!(
            RayCrossingCounter::locate_point_in_ring(&CoordinateXY::new(2.0, 4.0), &ring),
            Location::Interior
        );
        // Inside concave notch -> exterior
        assert_eq!(
            RayCrossingCounter::locate_point_in_ring(&CoordinateXY::new(6.0, 6.0), &ring),
            Location::Exterior
        );
        // On horizontal boundary edge
        assert_eq!(
            RayCrossingCounter::locate_point_in_ring(&CoordinateXY::new(7.0, 4.0), &ring),
            Location::Boundary
        );
        // On vertices
        assert_eq!(
            RayCrossingCounter::locate_point_in_ring(&CoordinateXY::new(0.0, 0.0), &ring),
            Location::Boundary
        );
        assert_eq!(
            RayCrossingCounter::locate_point_in_ring(&CoordinateXY::new(4.0, 4.0), &ring),
            Location::Boundary
        );
        // Strictly outside
        assert_eq!(
            RayCrossingCounter::locate_point_in_ring(&CoordinateXY::new(-1.0, 4.0), &ring),
            Location::Exterior
        );
        assert_eq!(
            RayCrossingCounter::locate_point_in_ring(&CoordinateXY::new(12.0, 2.0), &ring),
            Location::Exterior
        );
    }

    #[test]
    fn curved_rings_circle_and_d_shape() {
        let gf = GeometryFactory::new();

        // Full circle centered at (1, 0), radius 1: (0,0) -> (2,0) -> (0,0)
        let circle = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(2.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let circle_ref = CurveRef::CircularString(&circle);

        assert_eq!(
            RayCrossingCounter::locate_point_in_ring_curve(
                &CoordinateXY::new(1.0, 0.0),
                circle_ref
            ),
            Location::Interior
        );
        assert_eq!(
            RayCrossingCounter::locate_point_in_ring_curve(
                &CoordinateXY::new(1.0, 0.5),
                circle_ref
            ),
            Location::Interior
        );
        // Ray tangent to top of circle at (1, 1) from (-1, 1) must not count as crossing
        assert_eq!(
            RayCrossingCounter::locate_point_in_ring_curve(
                &CoordinateXY::new(-1.0, 1.0),
                circle_ref
            ),
            Location::Exterior
        );
        // Ray tangent to bottom of circle at (1, -1) from (-1, -1) must not count as crossing
        assert_eq!(
            RayCrossingCounter::locate_point_in_ring_curve(
                &CoordinateXY::new(-1.0, -1.0),
                circle_ref
            ),
            Location::Exterior
        );
        // Point on circle boundary
        assert_eq!(
            RayCrossingCounter::locate_point_in_ring_curve(
                &CoordinateXY::new(1.0, 1.0),
                circle_ref
            ),
            Location::Boundary
        );
        assert_eq!(
            RayCrossingCounter::locate_point_in_ring_curve(
                &CoordinateXY::new(0.0, 0.0),
                circle_ref
            ),
            Location::Boundary
        );

        // Closed D-shaped CompoundCurve: arc (0,2)->(1,1)->(0,0) + straight (0,0)->(0,2)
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
        let d_ref = d_curve.as_ref();

        assert_eq!(
            RayCrossingCounter::locate_point_in_ring_curve(&CoordinateXY::new(0.5, 1.0), d_ref),
            Location::Interior
        );
        assert_eq!(
            RayCrossingCounter::locate_point_in_ring_curve(&CoordinateXY::new(0.0, 1.0), d_ref),
            Location::Boundary
        );
        assert_eq!(
            RayCrossingCounter::locate_point_in_ring_curve(&CoordinateXY::new(1.0, 1.0), d_ref),
            Location::Boundary
        );
        assert_eq!(
            RayCrossingCounter::locate_point_in_ring_curve(&CoordinateXY::new(-0.5, 1.0), d_ref),
            Location::Exterior
        );
        assert_eq!(
            RayCrossingCounter::locate_point_in_ring_curve(&CoordinateXY::new(0.9, 1.9), d_ref),
            Location::Exterior
        );
    }
}
