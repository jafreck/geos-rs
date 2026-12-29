//! Topology-preserving geometry simplification
//! (`ComponentJumpChecker`, `TaggedLineStringSimplifier`, `TaggedLinesSimplifier`,
//! `TopologyPreservingSimplifier`) matching GEOS 3.15.1.

use crate::algorithm::{LineIntersector, RayCrossingCounter};
use crate::core::{
    Coordinate, CoordinateSequence, Envelope, GeosError, GeosResult, LineSegment, Orientation,
};
use crate::geom::{
    util::{GeometryComponentFilter, GeometryTransformer},
    Geometry, GeometryRef,
};

use crate::simplify::segment_index::LineSegmentIndex;
use crate::simplify::tagged_line::{TaggedLineSegment, TaggedLineString};

/// Checks whether flattening a line section would jump over another linear component
/// (`geos::simplify::ComponentJumpChecker`).
#[derive(Debug, Clone)]
pub struct ComponentJumpChecker {
    components: Vec<(usize, Option<Coordinate>)>,
}

impl ComponentJumpChecker {
    /// Creates a `ComponentJumpChecker` initialized from the representative component points
    /// of `tagged_lines`.
    pub fn new(tagged_lines: &[TaggedLineString]) -> Self {
        let components = tagged_lines
            .iter()
            .map(|tls| (tls.parent_id(), tls.component_point()))
            .collect();
        Self { components }
    }

    /// Updates the stored representative component point for component `index` after that
    /// component has been simplified.
    #[inline]
    pub fn update_component_point(&mut self, index: usize, point: Option<Coordinate>) {
        if let Some(entry) = self.components.get_mut(index) {
            entry.1 = point;
        }
    }

    /// Checks whether flattening the section `start..=end` of `line` into `seg` jumps
    /// another component (`ComponentJumpChecker::hasJump(line, start, end, seg)`).
    pub fn has_jump_section(
        &self,
        line: &TaggedLineString,
        start: usize,
        end: usize,
        seg: &LineSegment,
    ) -> bool {
        let section_env = Self::compute_section_envelope(line, start, end);
        let line_id = line.parent_id();
        for &(comp_id, comp_pt) in &self.components {
            if comp_id == line_id {
                continue;
            }
            let Some(comp_pt) = comp_pt else {
                continue;
            };
            if section_env.intersects_coord(&comp_pt)
                && Self::has_jump_at_component_section(&comp_pt, line, start, end, seg)
            {
                return true;
            }
        }
        false
    }

    /// Checks whether flattening two consecutive segments `seg1` and `seg2` of `line` into
    /// `seg` jumps another component (`ComponentJumpChecker::hasJump(line, seg1, seg2, seg)`).
    pub fn has_jump_segments(
        &self,
        line: &TaggedLineString,
        seg1: &LineSegment,
        seg2: &LineSegment,
        seg: &LineSegment,
    ) -> bool {
        let section_env = Self::compute_segments_envelope(seg1, seg2);
        let line_id = line.parent_id();
        for &(comp_id, comp_pt) in &self.components {
            if comp_id == line_id {
                continue;
            }
            let Some(comp_pt) = comp_pt else {
                continue;
            };
            if section_env.intersects_coord(&comp_pt)
                && Self::has_jump_at_component_segments(&comp_pt, seg1, seg2, seg)
            {
                return true;
            }
        }
        false
    }

    fn has_jump_at_component_section(
        comp_pt: &Coordinate,
        line: &TaggedLineString,
        start: usize,
        end: usize,
        seg: &LineSegment,
    ) -> bool {
        let section_count = Self::crossing_count_section(comp_pt, line, start, end);
        let seg_count = Self::crossing_count_segment(comp_pt, seg);
        (section_count % 2) != (seg_count % 2)
    }

    fn has_jump_at_component_segments(
        comp_pt: &Coordinate,
        seg1: &LineSegment,
        seg2: &LineSegment,
        seg: &LineSegment,
    ) -> bool {
        let section_count = Self::crossing_count_segments(comp_pt, seg1, seg2);
        let seg_count = Self::crossing_count_segment(comp_pt, seg);
        (section_count % 2) != (seg_count % 2)
    }

    fn crossing_count_segment(comp_pt: &Coordinate, seg: &LineSegment) -> usize {
        let mut rcc = RayCrossingCounter::new(comp_pt);
        rcc.count_segment(&seg.p0, &seg.p1);
        rcc.count()
    }

    fn crossing_count_segments(
        comp_pt: &Coordinate,
        seg1: &LineSegment,
        seg2: &LineSegment,
    ) -> usize {
        let mut rcc = RayCrossingCounter::new(comp_pt);
        rcc.count_segment(&seg1.p0, &seg1.p1);
        rcc.count_segment(&seg2.p0, &seg2.p1);
        rcc.count()
    }

    fn crossing_count_section(
        comp_pt: &Coordinate,
        line: &TaggedLineString,
        start: usize,
        end: usize,
    ) -> usize {
        let mut rcc = RayCrossingCounter::new(comp_pt);
        for i in start..end {
            rcc.count_segment(&line.coordinate(i), &line.coordinate(i + 1));
        }
        rcc.count()
    }

    fn compute_segments_envelope(seg1: &LineSegment, seg2: &LineSegment) -> Envelope {
        let mut env = Envelope::NULL;
        env.expand_to_include_coord(&seg1.p0);
        env.expand_to_include_coord(&seg1.p1);
        env.expand_to_include_coord(&seg2.p0);
        env.expand_to_include_coord(&seg2.p1);
        env
    }

    fn compute_section_envelope(line: &TaggedLineString, start: usize, end: usize) -> Envelope {
        let mut env = Envelope::NULL;
        for i in start..=end {
            env.expand_to_include_coord(&line.coordinate(i));
        }
        env
    }
}

/// Simplifies a single [`TaggedLineString`] while preserving topology (no new intersections
/// or component jumps) (`geos::simplify::TaggedLineStringSimplifier`).
pub struct TaggedLineStringSimplifier<'a> {
    input_index: &'a mut LineSegmentIndex,
    output_index: &'a mut LineSegmentIndex,
    jump_checker: &'a ComponentJumpChecker,
    li: LineIntersector,
    query_buf: Vec<TaggedLineSegment>,
}

impl<'a> TaggedLineStringSimplifier<'a> {
    /// Creates a `TaggedLineStringSimplifier` using shared input/output segment indexes
    /// and a [`ComponentJumpChecker`].
    pub fn new(
        input_index: &'a mut LineSegmentIndex,
        output_index: &'a mut LineSegmentIndex,
        jump_checker: &'a ComponentJumpChecker,
    ) -> Self {
        Self {
            input_index,
            output_index,
            jump_checker,
            li: LineIntersector::new(),
            query_buf: Vec::new(),
        }
    }

    /// Simplifies `line` using `distance_tolerance`.
    pub fn simplify(&mut self, line: &mut TaggedLineString, distance_tolerance: f64) {
        if line.len() < 2 {
            return;
        }

        self.simplify_section_iterative(line, 0, line.len() - 1, 0, distance_tolerance);

        if line.is_ring() && line.parent_coordinates().is_ring() {
            self.simplify_ring_endpoint(line, distance_tolerance);
        }
    }

    /// Iterative equivalent of recursive `TaggedLineStringSimplifier::simplifySection`
    /// preserving exact left-to-right DFS evaluation order.
    fn simplify_section_iterative(
        &mut self,
        line: &mut TaggedLineString,
        start: usize,
        end: usize,
        initial_depth: usize,
        distance_tolerance: f64,
    ) {
        let mut stack = vec![(start, end, initial_depth)];

        while let Some((i, j, mut depth)) = stack.pop() {
            depth += 1;

            if i + 1 == j {
                let new_seg = *line.segment(i);
                line.add_to_result(new_seg);
                // Leave this segment in the input index for efficiency.
                continue;
            }

            let mut is_valid_to_simplify = true;

            // Ensure output line meets its minimum size constraint.
            if line.result_size() < line.minimum_size() {
                let worst_case_size = depth + 1;
                if worst_case_size < line.minimum_size() {
                    is_valid_to_simplify = false;
                }
            }

            let (furthest_pt_index, distance) =
                Self::find_furthest_point(line.parent_coordinates(), i, j);

            if distance < 0.0 {
                // Negative distance indicates invalid/infinite distance computation;
                // emit original segments verbatim without simplifying this section.
                for k in i..j {
                    let new_seg = *line.segment(k);
                    line.add_to_result(new_seg);
                }
                continue;
            }

            if distance > distance_tolerance {
                is_valid_to_simplify = false;
            }

            if is_valid_to_simplify {
                let flat_seg = LineSegment::new(line.coordinate(i), line.coordinate(j));
                is_valid_to_simplify = self.is_topology_valid_section(line, i, j, &flat_seg);
            }

            if is_valid_to_simplify {
                let new_seg = self.flatten(line, i, j);
                line.add_to_result(new_seg);
                continue;
            }

            // Push right child first so left child (i, furthest_pt_index) is processed first.
            stack.push((furthest_pt_index, j, depth));
            stack.push((i, furthest_pt_index, depth));
        }
    }

    fn simplify_ring_endpoint(&mut self, line: &mut TaggedLineString, distance_tolerance: f64) {
        if line.result_size() > line.minimum_size() {
            let first_seg = line.result_segments()[0];
            let last_seg = *line
                .result_segments()
                .last()
                .expect("result_segments non-empty when result_size > minimum_size");

            let simp_seg = LineSegment::new(*last_seg.p0(), *first_seg.p1());
            let end_pt = *first_seg.p0();

            if simp_seg.distance_point(&end_pt) <= distance_tolerance
                && self.is_topology_valid_segments(
                    line,
                    first_seg.segment(),
                    last_seg.segment(),
                    &simp_seg,
                )
            {
                // Don't know if segments are original or new, so remove from both indexes.
                self.input_index.remove(&first_seg);
                self.input_index.remove(&last_seg);
                self.output_index.remove(&first_seg);
                self.output_index.remove(&last_seg);

                if let Some(&flat_seg) = line.remove_ring_endpoint() {
                    self.output_index.add(flat_seg);
                }
            }
        }
    }

    fn flatten(&mut self, line: &TaggedLineString, start: usize, end: usize) -> TaggedLineSegment {
        let p0 = line.coordinate(start);
        let p1 = line.coordinate(end);
        let new_seg = TaggedLineSegment::untagged(p0, p1);
        self.output_index.add(new_seg);
        self.remove_section(line, start, end);
        new_seg
    }

    fn is_topology_valid_section(
        &mut self,
        line_in: &TaggedLineString,
        section_start: usize,
        section_end: usize,
        flat_seg: &LineSegment,
    ) -> bool {
        if self.has_output_intersection(flat_seg) {
            return false;
        }
        if self.has_input_intersection_excluding(
            Some(line_in),
            section_start,
            section_end,
            flat_seg,
        ) {
            return false;
        }
        if self
            .jump_checker
            .has_jump_section(line_in, section_start, section_end, flat_seg)
        {
            return false;
        }
        true
    }

    fn is_topology_valid_segments(
        &mut self,
        line_in: &TaggedLineString,
        seg1: &LineSegment,
        seg2: &LineSegment,
        flat_seg: &LineSegment,
    ) -> bool {
        // If segments are already flat, topology is unchanged and valid
        // (otherwise output/input intersection checks would report a false positive).
        if Self::is_collinear(&seg1.p0, flat_seg) {
            return true;
        }
        if self.has_output_intersection(flat_seg) {
            return false;
        }
        if self.has_input_intersection_excluding(None, 0, 0, flat_seg) {
            return false;
        }
        if self
            .jump_checker
            .has_jump_segments(line_in, seg1, seg2, flat_seg)
        {
            return false;
        }
        true
    }

    #[inline]
    fn is_collinear(pt: &Coordinate, seg: &LineSegment) -> bool {
        seg.orientation_index(pt) == Orientation::COLLINEAR
    }

    fn has_output_intersection(&mut self, flat_seg: &LineSegment) -> bool {
        self.output_index.query_into(flat_seg, &mut self.query_buf);
        for idx in 0..self.query_buf.len() {
            let query_seg = self.query_buf[idx];
            if self.has_invalid_intersection(query_seg.segment(), flat_seg) {
                return true;
            }
        }
        false
    }

    fn has_invalid_intersection(&mut self, seg0: &LineSegment, seg1: &LineSegment) -> bool {
        if seg0.equals_topo(seg1) {
            return true;
        }
        self.li
            .compute_intersection(&seg0.p0, &seg0.p1, &seg1.p0, &seg1.p1);
        self.li.is_interior_intersection()
    }

    fn has_input_intersection_excluding(
        &mut self,
        parent_line: Option<&TaggedLineString>,
        exclude_start: usize,
        exclude_end: usize,
        flat_seg: &LineSegment,
    ) -> bool {
        self.input_index.query_into(flat_seg, &mut self.query_buf);
        for idx in 0..self.query_buf.len() {
            let query_seg = self.query_buf[idx];
            if self.has_invalid_intersection(query_seg.segment(), flat_seg) {
                if let Some(line_in) = parent_line {
                    if Self::is_in_line_section(line_in, exclude_start, exclude_end, &query_seg) {
                        continue;
                    }
                }
                return true;
            }
        }
        false
    }

    fn is_in_line_section(
        line_in: &TaggedLineString,
        exclude_start: usize,
        exclude_end: usize,
        seg: &TaggedLineSegment,
    ) -> bool {
        if seg.parent_id() != Some(line_in.parent_id()) {
            return false;
        }

        let seg_index = seg.index();
        if exclude_start <= exclude_end {
            seg_index >= exclude_start && seg_index < exclude_end
        } else {
            seg_index >= exclude_start || seg_index <= exclude_end
        }
    }

    fn remove_section(&mut self, line: &TaggedLineString, start: usize, end: usize) {
        debug_assert!(end <= line.segments().len());
        debug_assert!(start < end);
        for i in start..end {
            self.input_index.remove(line.segment(i));
        }
    }

    fn find_furthest_point(pts: &CoordinateSequence, i: usize, j: usize) -> (usize, f64) {
        let seg = LineSegment::from_coords(&pts.get_xy(i), &pts.get_xy(j));
        let mut max_dist = -1.0_f64;
        let mut max_index = i;
        for k in (i + 1)..j {
            let distance = seg.distance_point(&pts.get_xy(k));
            if distance > max_dist {
                max_dist = distance;
                max_index = k;
            }
        }
        (max_index, max_dist)
    }
}

/// Simplifies a collection of [`TaggedLineString`]s while preserving topology across all
/// components (`geos::simplify::TaggedLinesSimplifier`).
#[derive(Debug, Clone, Default)]
pub struct TaggedLinesSimplifier {
    input_index: LineSegmentIndex,
    output_index: LineSegmentIndex,
    distance_tolerance: f64,
}

impl TaggedLinesSimplifier {
    /// Creates a new `TaggedLinesSimplifier` with tolerance `0.0`.
    #[inline]
    pub fn new() -> Self {
        Self {
            input_index: LineSegmentIndex::new(),
            output_index: LineSegmentIndex::new(),
            distance_tolerance: 0.0,
        }
    }

    /// Sets the distance tolerance for simplification.
    #[inline]
    pub fn set_distance_tolerance(&mut self, tolerance: f64) {
        self.distance_tolerance = tolerance;
    }

    /// Returns the configured distance tolerance.
    #[inline]
    pub const fn distance_tolerance(&self) -> f64 {
        self.distance_tolerance
    }

    /// Simplifies every [`TaggedLineString`] in `tagged_lines` in deterministic slice order.
    pub fn simplify(&mut self, tagged_lines: &mut [TaggedLineString]) {
        let mut jump_checker = ComponentJumpChecker::new(tagged_lines);

        for tls in tagged_lines.iter() {
            self.input_index.add_line(tls);
        }

        for (idx, tls) in tagged_lines.iter_mut().enumerate() {
            let mut tlss = TaggedLineStringSimplifier::new(
                &mut self.input_index,
                &mut self.output_index,
                &jump_checker,
            );
            tlss.simplify(tls, self.distance_tolerance);
            jump_checker.update_component_point(idx, tls.component_point());
        }
    }
}

/// Simplifies a [`Geometry`] while ensuring that the result is valid and preserves the
/// dimension, component count, and topological relationships of the input
/// (`geos::simplify::TopologyPreservingSimplifier`).
pub struct TopologyPreservingSimplifier<'a> {
    input_geom: &'a Geometry,
    line_simplifier: TaggedLinesSimplifier,
}

impl<'a> TopologyPreservingSimplifier<'a> {
    /// Simplifies `geom` while preserving topology using `tolerance`.
    pub fn simplify(geom: &Geometry, tolerance: f64) -> GeosResult<Geometry> {
        let mut simp = TopologyPreservingSimplifier::new(geom)?;
        simp.set_distance_tolerance(tolerance)?;
        simp.get_result_geometry()
    }

    /// Creates a new `TopologyPreservingSimplifier` for `input_geom`.
    ///
    /// Returns [`GeosError::UnsupportedOperation`] if `input_geom` contains curved
    /// geometry types (matching `geos::util::ensureNoCurvedTypes`).
    pub fn new(input_geom: &'a Geometry) -> GeosResult<Self> {
        if input_geom.has_curved_types() {
            return Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            ));
        }
        Ok(Self {
            input_geom,
            line_simplifier: TaggedLinesSimplifier::new(),
        })
    }

    /// Sets the distance tolerance for simplification.
    ///
    /// Returns [`GeosError::IllegalArgument`] if `tolerance < 0.0`.
    pub fn set_distance_tolerance(&mut self, tolerance: f64) -> GeosResult<()> {
        if tolerance < 0.0 {
            return Err(GeosError::illegal_argument(
                "Tolerance must be non-negative",
            ));
        }
        self.line_simplifier.set_distance_tolerance(tolerance);
        Ok(())
    }

    /// Returns the configured distance tolerance.
    #[inline]
    pub const fn distance_tolerance(&self) -> f64 {
        self.line_simplifier.distance_tolerance()
    }

    /// Computes and returns the topology-preserving simplified geometry.
    pub fn get_result_geometry(&mut self) -> GeosResult<Geometry> {
        if self.input_geom.is_empty() {
            return Ok(self.input_geom.clone());
        }

        let mut collector = LineStringCollector {
            tagged_lines: Vec::new(),
        };
        self.input_geom.apply_component_filter_ro(&mut collector);

        self.line_simplifier.simplify(&mut collector.tagged_lines);

        let mut transformer = LineStringTransformer {
            tagged_lines: &collector.tagged_lines,
            next_index: 0,
        };
        transformer.transform(self.input_geom)
    }
}

struct LineStringCollector {
    tagged_lines: Vec<TaggedLineString>,
}

impl GeometryComponentFilter for LineStringCollector {
    fn filter_ro(&mut self, geom: GeometryRef<'_>) {
        if geom.is_empty() {
            return;
        }
        match geom {
            GeometryRef::LinearRing(lr) => {
                let id = self.tagged_lines.len();
                let min_size = if lr.is_closed() { 4 } else { 2 };
                self.tagged_lines
                    .push(TaggedLineString::from_linear_ring(lr, id, min_size));
            }
            GeometryRef::LineString(ls) => {
                let id = self.tagged_lines.len();
                let min_size = if ls.is_closed() { 4 } else { 2 };
                self.tagged_lines
                    .push(TaggedLineString::new(ls, id, min_size, false));
            }
            _ => {}
        }
    }
}

struct LineStringTransformer<'a> {
    tagged_lines: &'a [TaggedLineString],
    next_index: usize,
}

impl GeometryTransformer for LineStringTransformer<'_> {
    fn transform_coordinates(
        &mut self,
        coords: &CoordinateSequence,
        parent: GeometryRef<'_>,
    ) -> GeosResult<CoordinateSequence> {
        if coords.is_empty() {
            return Ok(CoordinateSequence::with_zm(
                0,
                coords.has_z(),
                coords.has_m(),
            ));
        }

        match parent {
            GeometryRef::LineString(ls) => {
                let tagged = &self.tagged_lines[self.next_index];
                debug_assert!(std::sync::Arc::ptr_eq(
                    tagged.shared_coordinates(),
                    ls.shared_coordinates()
                ));
                self.next_index += 1;
                Ok(tagged.result_coordinates())
            }
            GeometryRef::LinearRing(lr) => {
                let tagged = &self.tagged_lines[self.next_index];
                debug_assert!(std::sync::Arc::ptr_eq(
                    tagged.shared_coordinates(),
                    lr.shared_coordinates()
                ));
                self.next_index += 1;
                Ok(tagged.result_coordinates())
            }
            _ => Ok(coords.clone()),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{Coordinate, CoordinateXY};
    use crate::geom::{GeometryFactory, GeometryTypeId};

    #[test]
    fn tp_simplifier_preserves_polygon_and_hole_topology() {
        let gf = GeometryFactory::with_srid(3857);
        // Outer square with an inward spike at (5, 2) and a small hole right next to (5, 3..4)
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 2.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(4.5, 0.5),
                CoordinateXY::new(5.5, 0.5),
                CoordinateXY::new(5.5, 1.2),
                CoordinateXY::new(4.5, 1.2),
                CoordinateXY::new(4.5, 0.5),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();

        // Flattening (0,0)->(5,2)->(10,0) directly to (0,0)->(10,0) would jump the hole!
        let simplified = TopologyPreservingSimplifier::simplify(&poly, 5.0).unwrap();
        let out_poly = simplified.as_polygon().unwrap();
        assert_eq!(out_poly.srid(), 3857);
        assert_eq!(out_poly.num_interior_rings(), 1);
        // The shell MUST keep vertex (5, 2) so it doesn't jump across the hole
        let shell_coords = out_poly.exterior_ring().coordinates_ro();
        assert!(shell_coords
            .index_of(&CoordinateXY::new(5.0, 2.0))
            .is_some());
        // The hole must still have at least 4 vertices (triangle minimum)
        assert!(out_poly.interior_ring_n(0).unwrap().num_points() >= 4);
    }

    #[test]
    fn tp_simplifier_prevents_self_intersection_and_preserves_minimum_ring_size() {
        let gf = GeometryFactory::new();
        // Tiny polygon: even with huge tolerance, TP keeps a valid 4-point triangle ring
        let tiny_shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(0.0, 1.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon_shell(tiny_shell).unwrap().into();

        let simp = TopologyPreservingSimplifier::simplify(&poly, 100.0).unwrap();
        let out_poly = simp.as_polygon().unwrap();
        assert_eq!(out_poly.exterior_ring().num_points(), 4);

        // Two close parallel lines that would cross if simplified independently
        let l1 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 2.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap();
        let l2 = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 1.0),
                CoordinateXY::new(5.0, 3.0),
                CoordinateXY::new(10.0, 1.0),
            ]))
            .unwrap();
        let mls: Geometry = gf.create_multi_line_string(vec![l1, l2]).into();

        // With tolerance 5.0:
        // l1 flattens to (0,0)-(10,0) (doesn't cross l2)
        // l2 flattens to (0,1)-(10,1) (doesn't cross l1)
        let simp_mls = TopologyPreservingSimplifier::simplify(&mls, 5.0).unwrap();
        let out_mls = simp_mls.as_multi_line_string().unwrap();
        assert_eq!(out_mls.geometry_n(0).unwrap().num_points(), 2);
        assert_eq!(out_mls.geometry_n(1).unwrap().num_points(), 2);

        // Now place a vertical barrier segment blocking l1 from flattening to (0,0)-(10,0)
        let barrier = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, -1.0),
                CoordinateXY::new(5.0, 1.0),
            ]))
            .unwrap();
        let blocked: Geometry = gf
            .create_multi_line_string(vec![
                mls.as_multi_line_string()
                    .unwrap()
                    .geometry_n(0)
                    .unwrap()
                    .clone(),
                barrier,
            ])
            .into();
        let simp_blocked = TopologyPreservingSimplifier::simplify(&blocked, 5.0).unwrap();
        // l1 cannot flatten through the barrier, so it retains all 3 vertices
        assert_eq!(
            simp_blocked
                .as_multi_line_string()
                .unwrap()
                .geometry_n(0)
                .unwrap()
                .num_points(),
            3
        );
    }

    #[test]
    fn tp_simplifier_ring_endpoint_and_3d_z_and_curved_rejection() {
        let gf = GeometryFactory::new();

        // Ring with collinear start/end point at (5, 0) simplifies endpoint away
        let ring = gf
            .create_linear_ring(CoordinateSequence::from_xyz_explicit(&[
                Coordinate::new_xyz(5.0, 0.0, 10.0),
                Coordinate::new_xyz(10.0, 0.0, 20.0),
                Coordinate::new_xyz(10.0, 10.0, 30.0),
                Coordinate::new_xyz(0.0, 10.0, 40.0),
                Coordinate::new_xyz(0.0, 0.0, 50.0),
                Coordinate::new_xyz(5.0, 0.0, 10.0),
            ]))
            .unwrap();
        let poly: Geometry = gf.create_polygon_shell(ring).unwrap().into();
        let simp = TopologyPreservingSimplifier::simplify(&poly, 0.1).unwrap();
        let out_ring = simp.as_polygon().unwrap().exterior_ring();
        assert_eq!(out_ring.num_points(), 5);
        assert!(out_ring.has_z());
        // Start/end vertex (5, 0) was removed, replaced by (0, 0, 50)
        assert_eq!(
            out_ring.coordinates_ro().get_xyz(0),
            Coordinate::new_xyz(0.0, 0.0, 50.0)
        );
        assert_eq!(
            out_ring.coordinates_ro().get_xyz(4),
            Coordinate::new_xyz(0.0, 0.0, 50.0)
        );

        // Curved geometries rejected cleanly
        let cs: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert!(TopologyPreservingSimplifier::simplify(&cs, 1.0).is_err());

        // Negative tolerance rejected
        assert!(TopologyPreservingSimplifier::simplify(&poly, -0.5).is_err());

        // Empty and Point preserved
        let empty: Geometry = gf.create_empty_polygon(false, false).into();
        let res_empty = TopologyPreservingSimplifier::simplify(&empty, 1.0).unwrap();
        assert_eq!(res_empty.geometry_type_id(), GeometryTypeId::Polygon);
        assert!(res_empty.is_empty());

        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 2.0)).into();
        let res_pt = TopologyPreservingSimplifier::simplify(&pt, 1.0).unwrap();
        assert!(res_pt.equals_identical(&pt));
    }

    #[test]
    fn tp_simplifier_component_jump_polygon_inside_u_shape() {
        let gf = GeometryFactory::new();
        // U-shaped line wrapping around a small separate line component
        let u_line = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(10.0, 0.0),
            ]))
            .unwrap();
        let inner_line = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(4.0, 5.0),
                CoordinateXY::new(6.0, 5.0),
            ]))
            .unwrap();
        let mls: Geometry = gf.create_multi_line_string(vec![u_line, inner_line]).into();

        // Even with huge tolerance 100.0, u_line must NOT flatten directly from (0,0) to (10,0)
        // because that would jump over inner_line at (6, 5)
        let simp = TopologyPreservingSimplifier::simplify(&mls, 100.0).unwrap();
        let out_u = simp.as_multi_line_string().unwrap().geometry_n(0).unwrap();
        assert!(out_u.num_points() >= 3);
    }

    #[test]
    fn tp_simplifier_ring_endpoint_jump_and_intersection_blocking() {
        let gf = GeometryFactory::new();

        // Ring with start/end vertex at (5, 2) forming a triangle peak over a hole at (5, 1).
        // The rest of the ring has >= 4 vertices so result_size > minimum_size (4).
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 2.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, -10.0),
                CoordinateXY::new(0.0, -10.0),
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 2.0),
            ]))
            .unwrap();
        // A separate component placed inside the triangle (0,0)-(5,2)-(10,0)
        let inner = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(4.5, 1.0),
                CoordinateXY::new(5.5, 1.0),
            ]))
            .unwrap();
        let gc: Geometry = gf
            .create_geometry_collection(vec![
                gf.create_polygon_shell(shell.clone()).unwrap().into(),
                inner.into(),
            ])
            .into();

        // Without the inner component, (5, 2) is within tolerance 3.0 of (0,0)-(10,0) and is removed
        let poly_only: Geometry = gf.create_polygon_shell(shell).unwrap().into();
        let simp_only = TopologyPreservingSimplifier::simplify(&poly_only, 3.0).unwrap();
        assert_eq!(
            simp_only.as_polygon().unwrap().exterior_ring().num_points(),
            5
        );
        assert!(simp_only
            .as_polygon()
            .unwrap()
            .exterior_ring()
            .coordinates_ro()
            .index_of(&CoordinateXY::new(5.0, 2.0))
            .is_none());

        // With the inner component, removing ring endpoint (5, 2) would jump over (5.5, 1.0),
        // so ComponentJumpChecker::has_jump_segments blocks it and (5, 2) is retained!
        let simp_gc = TopologyPreservingSimplifier::simplify(&gc, 3.0).unwrap();
        let out_poly = simp_gc
            .as_geometry_collection()
            .unwrap()
            .geometry_n(0)
            .unwrap()
            .as_polygon()
            .unwrap();
        assert!(out_poly
            .exterior_ring()
            .coordinates_ro()
            .index_of(&CoordinateXY::new(5.0, 2.0))
            .is_some());
    }

    #[test]
    fn tp_simplifier_mixed_geometry_collection_closed_linestring_and_determinism() {
        let gf = GeometryFactory::new();

        // Closed LineString (not LinearRing) keeps minimum 4 points and preserves endpoint
        let closed_ls: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(5.0, 0.0),
            ]))
            .unwrap()
            .into();
        let simp_closed = TopologyPreservingSimplifier::simplify(&closed_ls, 0.1).unwrap();
        let out_ls = simp_closed.as_line_string().unwrap();
        assert_eq!(out_ls.num_points(), 6);
        assert_eq!(out_ls.start_coordinate(), Some(CoordinateXY::new(5.0, 0.0)));

        // Nested GeometryCollection with empty elements, points, lines, polygons
        let empty_ls: Geometry = gf.create_empty_line_string(false, false).into();
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(42.0, 42.0)).into();
        let open_ls: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 20.0),
                CoordinateXY::new(5.0, 20.05),
                CoordinateXY::new(10.0, 20.0),
            ]))
            .unwrap()
            .into();
        let gc: Geometry = gf
            .create_geometry_collection(vec![empty_ls, pt, open_ls, closed_ls])
            .into();

        let baseline = TopologyPreservingSimplifier::simplify(&gc, 0.5).unwrap();
        let gc_out = baseline.as_geometry_collection().unwrap();
        // Empty sub-geometry pruned by default GeometryTransformer
        assert_eq!(gc_out.num_geometries(), 3);
        assert_eq!(
            gc_out
                .geometry_n(1)
                .unwrap()
                .as_line_string()
                .unwrap()
                .num_points(),
            2
        );

        // Concurrent calls produce identical results
        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4)
                .map(|_| s.spawn(|| TopologyPreservingSimplifier::simplify(&gc, 0.5).unwrap()))
                .collect();
            for h in handles {
                assert!(h.join().unwrap().equals_identical(&baseline));
            }
        });
    }

    #[test]
    fn tp_simplifier_large_polygon_with_holes_scaling() {
        let gf = GeometryFactory::new();
        let n = 1_000usize;
        let mut shell_coords = Vec::with_capacity(n + 1);
        for i in 0..n {
            let angle = 2.0 * std::f64::consts::PI * (i as f64) / (n as f64);
            let r = 100.0 + 0.05 * (angle * 20.0).sin();
            shell_coords.push(CoordinateXY::new(r * angle.cos(), r * angle.sin()));
        }
        shell_coords.push(shell_coords[0]);
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&shell_coords))
            .unwrap();

        let mut holes = Vec::new();
        for h in 0..5 {
            let cx = -40.0 + (h as f64) * 20.0;
            let mut h_coords = Vec::with_capacity(41);
            for i in 0..40 {
                let angle = -2.0 * std::f64::consts::PI * (i as f64) / 40.0;
                h_coords.push(CoordinateXY::new(cx + 5.0 * angle.cos(), 5.0 * angle.sin()));
            }
            h_coords.push(h_coords[0]);
            holes.push(
                gf.create_linear_ring(CoordinateSequence::from_xy(&h_coords))
                    .unwrap(),
            );
        }

        let poly: Geometry = gf.create_polygon(shell, holes).unwrap().into();
        let simplified = TopologyPreservingSimplifier::simplify(&poly, 0.5).unwrap();
        let out_poly = simplified.as_polygon().unwrap();
        assert_eq!(out_poly.num_interior_rings(), 5);
        assert!(out_poly.exterior_ring().num_points() < 200);
        assert!(out_poly.exterior_ring().num_points() >= 10);
        for i in 0..5 {
            let ring = out_poly.interior_ring_n(i).unwrap();
            assert!(ring.num_points() >= 4);
            assert!(ring.num_points() < 41);
        }
    }
}
