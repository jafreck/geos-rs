//! Point-location strategy traits and [`LastFoundQuadEdgeLocator`] matching GEOS 3.15.1
//! (`include/geos/triangulate/quadedge/QuadEdgeLocator.h`,
//! `include/geos/triangulate/quadedge/LastFoundQuadEdgeLocator.h`, and
//! `src/triangulate/quadedge/LastFoundQuadEdgeLocator.cpp`).

use crate::core::GeosResult;

use crate::triangulate::quadedge::quad_edge::QuadEdgeId;
use crate::triangulate::quadedge::subdivision::QuadEdgeSubdivision;
use crate::triangulate::quadedge::vertex::Vertex;

/// Strategy interface for locating an edge in a [`QuadEdgeSubdivision`] which either
/// contains a given [`Vertex`] `v` or is an edge of a triangle containing `v`
/// (`geos::triangulate::quadedge::QuadEdgeLocator`).
pub trait QuadEdgeLocator: Send + Sync {
    /// Locates an edge in `subdiv` containing or bounding a triangle that contains `v`.
    fn locate(
        &mut self,
        subdiv: &QuadEdgeSubdivision,
        v: &Vertex,
    ) -> GeosResult<Option<QuadEdgeId>>;
}

/// Locates [`QuadEdgeId`]s in a [`QuadEdgeSubdivision`], caching the last located edge
/// (`geos::triangulate::quadedge::LastFoundQuadEdgeLocator`).
#[derive(Debug, Clone, Default)]
pub struct LastFoundQuadEdgeLocator {
    last_edge: Option<QuadEdgeId>,
}

impl LastFoundQuadEdgeLocator {
    /// Creates a new [`LastFoundQuadEdgeLocator`] with no cached edge.
    #[inline]
    pub const fn new() -> Self {
        Self { last_edge: None }
    }

    /// Returns the last located edge handle, if any.
    #[inline]
    pub const fn last_edge(&self) -> Option<QuadEdgeId> {
        self.last_edge
    }

    /// Clears the cached last edge.
    #[inline]
    pub fn reset(&mut self) {
        self.last_edge = None;
    }

    fn init(&mut self, subdiv: &QuadEdgeSubdivision) {
        self.last_edge = self.find_edge(subdiv);
    }

    fn find_edge(&self, subdiv: &QuadEdgeSubdivision) -> Option<QuadEdgeId> {
        if subdiv.arena().is_empty() {
            None
        } else {
            Some(QuadEdgeId::from_quartet(0))
        }
    }
}

impl QuadEdgeLocator for LastFoundQuadEdgeLocator {
    fn locate(
        &mut self,
        subdiv: &QuadEdgeSubdivision,
        v: &Vertex,
    ) -> GeosResult<Option<QuadEdgeId>> {
        if !self.last_edge.is_some_and(|e| subdiv.arena().is_live(e)) {
            self.init(subdiv);
        }

        let Some(start) = self.last_edge else {
            return Ok(None);
        };

        let e = subdiv.locate_from_edge(v, start)?;
        self.last_edge = Some(e);
        Ok(Some(e))
    }
}

#[cfg(test)]
mod tests {
    use crate::core::Envelope;

    use super::*;

    #[test]
    fn last_found_locator_caches_and_recovers_from_deleted_edge() {
        let env = Envelope::from_xy(0.0, 10.0, 0.0, 10.0);
        let mut subdiv = QuadEdgeSubdivision::new(&env, 0.0).unwrap();

        let p0 = Vertex::new(1.0, 1.0);
        let p1 = Vertex::new(9.0, 1.0);
        let p2 = Vertex::new(5.0, 9.0);
        subdiv.insert_site(p0).unwrap();
        subdiv.insert_site(p1).unwrap();
        subdiv.insert_site(p2).unwrap();

        let mut locator = LastFoundQuadEdgeLocator::new();
        assert_eq!(locator.last_edge(), None);

        let e0 = locator.locate(&subdiv, &p0).unwrap().unwrap();
        assert_eq!(locator.last_edge(), Some(e0));

        // Delete cached edge; locator should automatically re-initialize on next locate()
        subdiv.remove(e0);
        assert!(!subdiv.arena().is_live(e0));
        let e1 = locator.locate(&subdiv, &p1).unwrap().unwrap();
        assert!(subdiv.arena().is_live(e1));
        assert_eq!(locator.last_edge(), Some(e1));

        locator.reset();
        assert_eq!(locator.last_edge(), None);
    }
}
