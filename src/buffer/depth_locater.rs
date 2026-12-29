//! Subgraph outside-depth locater (`geos::operation::buffer::SubgraphDepthLocater`) matching
//! GEOS 3.15.1 (`include/geos/operation/buffer/SubgraphDepthLocater.h`,
//! `src/operation/buffer/SubgraphDepthLocater.cpp`).

use crate::core::{Coordinate, LineSegment, Orientation, Position};
use crate::noding::geomgraph::{DirectedEdgeId, PlanarGraph};

use crate::buffer::subgraph::BufferSubgraph;

/// A segment from a directed edge which has been assigned a depth value for its sides.
#[derive(Debug, Clone, Copy)]
struct DepthSegment {
    upward_seg: LineSegment,
    left_depth: i32,
}

impl DepthSegment {
    #[inline]
    const fn new(seg: LineSegment, left_depth: i32) -> Self {
        Self {
            upward_seg: seg,
            left_depth,
        }
    }

    /// Compares a point to a segment for left/right position, as long as the point lies
    /// within the segment Y extent. Otherwise returns `0`.
    #[inline]
    fn compare_point_in_y_extent(p: &Coordinate, seg: &LineSegment) -> i32 {
        if p.y >= seg.min_y() && p.y <= seg.max_y() {
            // Flip sign, since orientation and order relation are opposite
            match seg.orientation_index(p) {
                Orientation::LEFT => return -1,
                Orientation::RIGHT => return 1,
                _ => {}
            }
        }
        0
    }

    /// Orders segments left to right along a horizontal stabbing line.
    ///
    /// Returns `< 0` if `self` is left of `other`, `> 0` if right of `other`, `0` if equal.
    fn compare_to(&self, other: &Self) -> i32 {
        // If segments are disjoint in X, X values provide ordering.
        if self.upward_seg.min_x() > other.upward_seg.max_x() {
            return 1;
        }
        if self.upward_seg.max_x() < other.upward_seg.min_x() {
            return -1;
        }

        // The segments' Y ranges should intersect since they lie on the same stabbing line.
        // Check anyway and provide a result based on Y ordering.
        if self.upward_seg.min_y() > other.upward_seg.max_y() {
            return 1;
        }
        if self.upward_seg.max_y() < other.upward_seg.min_y() {
            return -1;
        }

        // Check if some segment point is left or right of the other segment in its Y extent.
        let comp00 = Self::compare_point_in_y_extent(&self.upward_seg.p0, &other.upward_seg);
        if comp00 != 0 {
            return comp00;
        }
        let comp01 = Self::compare_point_in_y_extent(&self.upward_seg.p1, &other.upward_seg);
        if comp01 != 0 {
            return comp01;
        }
        // Negate orientation for other/this checks.
        let comp10 = -Self::compare_point_in_y_extent(&other.upward_seg.p0, &self.upward_seg);
        if comp10 != 0 {
            return comp10;
        }
        let comp11 = -Self::compare_point_in_y_extent(&other.upward_seg.p1, &self.upward_seg);
        if comp11 != 0 {
            return comp11;
        }

        // If point checks in Y range are indeterminate, segments touch at a point
        // and lie above and below that point, or are horizontal. Order by max Y.
        if self.upward_seg.max_y() > other.upward_seg.max_y() {
            return 1;
        }
        if self.upward_seg.max_y() < other.upward_seg.max_y() {
            return -1;
        }

        // If both are horizontal, order by X.
        if self.upward_seg.is_horizontal() && other.upward_seg.is_horizontal() {
            if self.upward_seg.min_x() < other.upward_seg.min_x() {
                return -1;
            }
            if self.upward_seg.min_x() > other.upward_seg.min_x() {
                return 1;
            }
        }

        0
    }
}

/// Locates a subgraph inside a set of already-processed subgraphs to determine its
/// outside depth (`geos::operation::buffer::SubgraphDepthLocater`).
///
/// The input subgraphs are assumed to have had depths already calculated for their edges.
pub struct SubgraphDepthLocater<'a> {
    subgraphs: &'a [BufferSubgraph],
}

impl<'a> SubgraphDepthLocater<'a> {
    /// Creates a new `SubgraphDepthLocater` querying the processed `subgraphs`.
    #[inline]
    pub const fn new(subgraphs: &'a [BufferSubgraph]) -> Self {
        Self { subgraphs }
    }

    /// Determines the depth at coordinate `p` by casting a horizontal stabbing ray to the right
    /// (`SubgraphDepthLocater::getDepth`).
    pub fn get_depth(&self, p: &Coordinate, graph: &PlanarGraph) -> i32 {
        let mut stabbed_segments = Vec::new();
        self.find_stabbed_segments(p, &mut stabbed_segments, graph);

        // If no segments on stabbing line, subgraph must be outside all others.
        let Some(mut min_ds) = stabbed_segments.first().copied() else {
            return 0;
        };

        for &ds in &stabbed_segments[1..] {
            if ds.compare_to(&min_ds) < 0 {
                min_ds = ds;
            }
        }

        min_ds.left_depth
    }

    fn find_stabbed_segments(
        &self,
        stabbing_ray_left_pt: &Coordinate,
        stabbed_segments: &mut Vec<DepthSegment>,
        graph: &PlanarGraph,
    ) {
        for bsg in self.subgraphs {
            // Optimization: skip subgraphs which the ray does not intersect.
            if let Some(env) = bsg.cached_envelope() {
                if stabbing_ray_left_pt.y < env.min_y()
                    || stabbing_ray_left_pt.y > env.max_y()
                    || stabbing_ray_left_pt.x > env.max_x()
                {
                    continue;
                }
            }

            Self::find_stabbed_segments_in_dir_edges(
                stabbing_ray_left_pt,
                bsg.directed_edges(),
                stabbed_segments,
                graph,
            );
        }
    }

    fn find_stabbed_segments_in_dir_edges(
        stabbing_ray_left_pt: &Coordinate,
        dir_edges: &[DirectedEdgeId],
        stabbed_segments: &mut Vec<DepthSegment>,
        graph: &PlanarGraph,
    ) {
        // Check all forward DirectedEdges only. This is still general,
        // because each Edge has a forward DirectedEdge.
        for &de_id in dir_edges {
            let Some(de) = graph.directed_edge(de_id) else {
                continue;
            };
            if !de.is_forward() {
                continue;
            }
            let Some(edge) = graph.edge(de.edge()) else {
                continue;
            };
            let env = edge.envelope();
            if stabbing_ray_left_pt.y < env.min_y()
                || stabbing_ray_left_pt.y > env.max_y()
                || stabbing_ray_left_pt.x > env.max_x()
            {
                continue;
            }

            Self::find_stabbed_segments_in_edge(
                stabbing_ray_left_pt,
                de_id,
                stabbed_segments,
                graph,
            );
        }
    }

    fn find_stabbed_segments_in_edge(
        stabbing_ray_left_pt: &Coordinate,
        de_id: DirectedEdgeId,
        stabbed_segments: &mut Vec<DepthSegment>,
        graph: &PlanarGraph,
    ) {
        let Some(de) = graph.directed_edge(de_id) else {
            return;
        };
        let Some(edge) = graph.edge(de.edge()) else {
            return;
        };
        let pts = edge.coordinates();
        let n = pts.len().saturating_sub(1);

        for i in 0..n {
            let mut low = pts.get_xyz(i);
            let mut high = pts.get_xyz(i + 1);
            let mut swapped = false;

            if low.y > high.y {
                std::mem::swap(&mut low, &mut high);
                swapped = true;
            }

            // Skip segment if it is left of the stabbing line.
            let maxx = low.x.max(high.x);
            if maxx < stabbing_ray_left_pt.x {
                continue;
            }

            // Skip horizontal segments (there will be a non-horizontal one carrying the same depth).
            if low.y == high.y {
                continue;
            }

            // Skip if segment is above or below stabbing line.
            if stabbing_ray_left_pt.y < low.y || stabbing_ray_left_pt.y > high.y {
                continue;
            }

            // Skip if stabbing ray is right of the segment.
            if Orientation::index(&low, &high, stabbing_ray_left_pt) == Orientation::RIGHT {
                continue;
            }

            // Stabbing line cuts this segment: record left depth of upward-oriented segment.
            let depth = if swapped {
                de.get_depth(Position::Right)
            } else {
                de.get_depth(Position::Left)
            };

            stabbed_segments.push(DepthSegment::new(LineSegment::new(low, high), depth));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::buffer::node_factory::BufferNodeFactory;
    use crate::core::{CoordinateSequence, CoordinateXY, Location};
    use crate::noding::geomgraph::{Edge, Label};

    #[test]
    fn depth_locater_detects_nested_subgraphs() {
        let mut graph = PlanarGraph::with_factory(BufferNodeFactory::instance());
        let lbl = Label::with_geom_area(
            0,
            Location::Boundary,
            Location::Exterior,
            Location::Interior,
        );

        // Outer CW square [0, 20]^2 with interior depth 1 on RHS (depth_delta = -1)
        let outer_segs = [
            (CoordinateXY::new(0.0, 0.0), CoordinateXY::new(0.0, 20.0)),
            (CoordinateXY::new(0.0, 20.0), CoordinateXY::new(20.0, 20.0)),
            (CoordinateXY::new(20.0, 20.0), CoordinateXY::new(20.0, 0.0)),
            (CoordinateXY::new(20.0, 0.0), CoordinateXY::new(0.0, 0.0)),
        ];
        let edges: Vec<Edge> = outer_segs
            .iter()
            .map(|&(a, b)| {
                let mut e = Edge::from_sequence(CoordinateSequence::from_xy(&[a, b]), lbl);
                e.set_depth_delta(-1);
                e
            })
            .collect();
        graph.add_edges(edges).unwrap();

        let node0 = graph.get_nodes()[0];
        let mut outer_sg = BufferSubgraph::new();
        outer_sg.create(node0, &mut graph).unwrap();
        outer_sg.compute_depth(0, &mut graph).unwrap();

        let processed = vec![outer_sg];
        let locater = SubgraphDepthLocater::new(&processed);

        // Point inside outer square has depth 1; point outside has depth 0
        assert_eq!(locater.get_depth(&Coordinate::new(10.0, 10.0), &graph), 1);
        assert_eq!(locater.get_depth(&Coordinate::new(25.0, 10.0), &graph), 0);
        assert_eq!(locater.get_depth(&Coordinate::new(-5.0, 10.0), &graph), 0);
        assert_eq!(locater.get_depth(&Coordinate::new(10.0, 25.0), &graph), 0);
    }

    #[test]
    fn depth_segment_ordering_handles_disjoint_and_touching_segments() {
        let left = DepthSegment::new(
            LineSegment::new(Coordinate::new(2.0, 0.0), Coordinate::new(2.0, 10.0)),
            1,
        );
        let right = DepthSegment::new(
            LineSegment::new(Coordinate::new(5.0, 0.0), Coordinate::new(5.0, 10.0)),
            0,
        );
        assert!(left.compare_to(&right) < 0);
        assert!(right.compare_to(&left) > 0);
        assert_eq!(left.compare_to(&left), 0);

        // V-shaped segments meeting at (5, 5): upper-left vs upper-right
        let diag_left = DepthSegment::new(
            LineSegment::new(Coordinate::new(5.0, 5.0), Coordinate::new(3.0, 10.0)),
            2,
        );
        let diag_right = DepthSegment::new(
            LineSegment::new(Coordinate::new(5.0, 5.0), Coordinate::new(7.0, 10.0)),
            1,
        );
        assert!(diag_left.compare_to(&diag_right) < 0);
        assert!(diag_right.compare_to(&diag_left) > 0);
    }
}
