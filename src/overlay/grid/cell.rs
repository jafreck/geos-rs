//! Individual grid cell traversal tracking (`geos::operation::grid::Cell`)
//! matching GEOS 3.15.1 (`Cell.h`, `Cell.cpp`).

use crate::core::{CoordinateXY, Envelope, GeosError, GeosResult, Length};
use crate::geom::{AreaFixer, Geometry, GeometryFactory};

use super::traversal::{Traversal, TraversalAreas};
use super::{Crossing, Side};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CellLocation {
    Inside,
    Outside,
    Boundary,
}

/// Computes where a segment moving from `c1` to `c2` exits envelope `e`.
///
/// For downward segments (`c2.y < c1.y`), coordinates are computed relative to `c2`
/// rather than `c1` so that shared edges traversed in opposite directions produce
/// bit-identical crossing coordinates.
fn crossing(e: &Envelope, c1: &CoordinateXY, c2: &CoordinateXY) -> GeosResult<Crossing> {
    // Vertical line
    if c1.x == c2.x {
        if c2.y >= e.max_y() {
            return Ok(Crossing::new(Side::Top, c1.x, e.max_y()));
        } else if c2.y <= e.min_y() {
            return Ok(Crossing::new(Side::Bottom, c1.x, e.min_y()));
        } else {
            return Err(GeosError::generic("Never get here."));
        }
    }

    // Horizontal line
    if c1.y == c2.y {
        if c2.x >= e.max_x() {
            return Ok(Crossing::new(Side::Right, e.max_x(), c1.y));
        } else if c2.x <= e.min_x() {
            return Ok(Crossing::new(Side::Left, e.min_x(), c1.y));
        } else {
            return Err(GeosError::generic("Never get here"));
        }
    }

    // Interpolate with fraction of segment extent rather than slope to avoid overflow/underflow.
    let dx = (c2.x - c1.x).abs();
    let dy = (c2.y - c1.y).abs();

    let up = c2.y > c1.y;
    let right = c2.x > c1.x;

    if up {
        if right {
            // 1st quadrant
            let y2 = c1.y + dy * ((e.max_x() - c1.x) / dx);
            if y2 < e.max_y() {
                Ok(Crossing::new(
                    Side::Right,
                    e.max_x(),
                    y2.clamp(e.min_y(), e.max_y()),
                ))
            } else {
                let x2 = c1.x + dx * ((e.max_y() - c1.y) / dy);
                Ok(Crossing::new(
                    Side::Top,
                    x2.clamp(e.min_x(), e.max_x()),
                    e.max_y(),
                ))
            }
        } else {
            // 2nd quadrant
            let y2 = c1.y + dy * ((c1.x - e.min_x()) / dx);
            if y2 < e.max_y() {
                Ok(Crossing::new(
                    Side::Left,
                    e.min_x(),
                    y2.clamp(e.min_y(), e.max_y()),
                ))
            } else {
                let x2 = c1.x - dx * ((e.max_y() - c1.y) / dy);
                Ok(Crossing::new(
                    Side::Top,
                    x2.clamp(e.min_x(), e.max_x()),
                    e.max_y(),
                ))
            }
        }
    } else if right {
        // 4th quadrant (computed relative to c2)
        let y2 = c2.y + dy * ((c2.x - e.max_x()) / dx);
        if y2 > e.min_y() {
            Ok(Crossing::new(
                Side::Right,
                e.max_x(),
                y2.clamp(e.min_y(), e.max_y()),
            ))
        } else {
            let x2 = c2.x - dx * ((e.min_y() - c2.y) / dy);
            Ok(Crossing::new(
                Side::Bottom,
                x2.clamp(e.min_x(), e.max_x()),
                e.min_y(),
            ))
        }
    } else {
        // 3rd quadrant (computed relative to c2)
        let y2 = c2.y + dy * ((e.min_x() - c2.x) / dx);
        if y2 > e.min_y() {
            Ok(Crossing::new(
                Side::Left,
                e.min_x(),
                y2.clamp(e.min_y(), e.max_y()),
            ))
        } else {
            let x2 = c2.x + dx * ((e.min_y() - c2.y) / dy);
            Ok(Crossing::new(
                Side::Bottom,
                x2.clamp(e.min_x(), e.max_x()),
                e.min_y(),
            ))
        }
    }
}

/// Stores the spatial extent of a single grid cell and all line/ring [`Traversal`]s
/// crossing it (`geos::operation::grid::Cell`).
#[derive(Debug, Clone)]
pub struct Cell {
    box_env: Envelope,
    traversals: Vec<Traversal>,
}

impl Cell {
    /// Creates a `Cell` with bounds `[xmin, xmax] x [ymin, ymax]`.
    #[inline]
    pub fn new(xmin: f64, ymin: f64, xmax: f64, ymax: f64) -> Self {
        Self {
            box_env: Envelope::from_xy(xmin, xmax, ymin, ymax),
            traversals: Vec::new(),
        }
    }

    /// Creates a `Cell` covering `box_env`.
    #[inline]
    pub const fn from_envelope(box_env: Envelope) -> Self {
        Self {
            box_env,
            traversals: Vec::new(),
        }
    }

    /// Returns the cell's [`Envelope`].
    #[inline]
    pub const fn box_envelope(&self) -> &Envelope {
        &self.box_env
    }

    /// Returns the cell width.
    #[inline]
    pub fn width(&self) -> f64 {
        self.box_env.width()
    }

    /// Returns the cell height.
    #[inline]
    pub fn height(&self) -> f64 {
        self.box_env.height()
    }

    /// Returns the cell area.
    #[inline]
    pub fn area(&self) -> f64 {
        self.box_env.area()
    }

    /// Appends all traversal coordinates lying on `side` of this cell into `edge_points`.
    pub fn get_edge_points(&self, side: Side, edge_points: &mut Vec<CoordinateXY>) {
        for t in &self.traversals {
            for &c in t.coordinates() {
                if (side == Side::Left && c.x == self.box_env.min_x())
                    || (side == Side::Right && c.x == self.box_env.max_x())
                    || (side == Side::Bottom && c.y == self.box_env.min_y())
                    || (side == Side::Top && c.y == self.box_env.max_y())
                {
                    edge_points.push(c);
                }
            }
        }
    }

    /// Forces the most recent traversal to exit if its last coordinate lies on the
    /// cell boundary (`Cell::forceExit`).
    pub fn force_exit(&mut self) {
        let Some(last) = self.traversals.last() else {
            return;
        };
        if last.is_exited() {
            return;
        }
        if let Some(coord) = last.last_coordinate() {
            if self.get_location(&coord) == CellLocation::Boundary {
                let side = self.get_side(&coord);
                if let Some(last_mut) = self.traversals.last_mut() {
                    last_mut.force_exit(side);
                }
            }
        }
    }

    /// Returns whether this cell has enough traversal information to determine its
    /// covered fraction without a point-in-polygon fallback (`Cell::isDetermined`).
    pub fn is_determined(&self) -> bool {
        for t in &self.traversals {
            if t.is_closed_ring() {
                if !t.is_closed_ring_with_area() {
                    continue;
                }
            } else if !t.is_traversed() {
                continue;
            }

            if t.has_multiple_unique_coordinates() {
                return true;
            }
        }
        false
    }

    /// Returns the total Euclidean length of all traversals inside this cell
    /// (`Cell::getTraversalLength`).
    pub fn traversal_length(&self) -> f64 {
        self.traversals
            .iter()
            .map(|t| Length::of_line_slice(t.coordinates()))
            .sum()
    }

    /// Returns the fraction of this cell's area covered by polygons (`Cell::getCoveredFraction`).
    pub fn covered_fraction(&self) -> GeosResult<f64> {
        let coord_lists = self.get_traversals();
        Ok(TraversalAreas::get_left_hand_area(&self.box_env, &coord_lists)? / self.area())
    }

    /// Constructs the polygonal geometry representing the covered portion of this cell
    /// (`Cell::getCoveredPolygons`).
    pub fn covered_polygons(&self, factory: &GeometryFactory) -> GeosResult<Geometry> {
        self.covered_polygons_with_fixer(factory, None)
    }

    /// Variant of [`Self::covered_polygons`] accepting an optional [`AreaFixer`] callback.
    pub fn covered_polygons_with_fixer(
        &self,
        factory: &GeometryFactory,
        area_fixer: Option<AreaFixer<'_>>,
    ) -> GeosResult<Geometry> {
        let coord_lists = self.get_traversals();
        TraversalAreas::get_left_hand_rings_with_fixer(
            factory,
            &self.box_env,
            &coord_lists,
            area_fixer,
        )
    }

    /// Returns a reference to the most recent traversal, if any.
    #[inline]
    pub fn last_traversal(&self) -> Option<&Traversal> {
        self.traversals.last()
    }

    /// Returns a mutable reference to the most recent traversal, if any.
    #[inline]
    pub fn last_traversal_mut(&mut self) -> Option<&mut Traversal> {
        self.traversals.last_mut()
    }

    /// Attempts to incorporate `c` into the traversal in progress (or begin a new one),
    /// computing an interpolated boundary crossing when leaving the cell (`Cell::take`).
    ///
    /// Returns `Ok(true)` if `c` was accepted into the cell, `Ok(false)` if the traversal exited.
    pub fn take(
        &mut self,
        c: CoordinateXY,
        prev_original: Option<CoordinateXY>,
        exit_on_boundary: bool,
        parentage: Option<usize>,
    ) -> GeosResult<bool> {
        let box_env = self.box_env;
        let loc = self.get_location(&c);
        let side_for_enter = self.get_side(&c);
        let t = self.traversal_in_progress();

        if t.is_empty() {
            t.enter(c, side_for_enter, parentage)?;
            return Ok(true);
        }

        let can_take = if exit_on_boundary {
            loc == CellLocation::Inside
        } else {
            loc != CellLocation::Outside
        };

        if can_take {
            t.add(c);
            if t.is_closed_ring() {
                t.force_exit(Side::None);
            }
            return Ok(true);
        } else if loc == CellLocation::Boundary {
            let side = if c.x == box_env.max_x() {
                Side::Right
            } else if c.y == box_env.max_y() {
                Side::Top
            } else if c.x == box_env.min_x() {
                Side::Left
            } else {
                Side::Bottom
            };
            t.exit(c, side);
            return Ok(false);
        }

        let from = prev_original
            .or_else(|| t.last_coordinate())
            .ok_or_else(|| GeosError::generic("Traversal has no previous coordinate"))?;
        let x = crossing(&box_env, &from, &c)?;
        t.exit(x.coord(), x.side());
        Ok(false)
    }

    fn get_traversals(&self) -> Vec<&Traversal> {
        let mut out = Vec::with_capacity(self.traversals.len());
        for t in &self.traversals {
            if t.is_traversed() || t.is_closed_ring_with_area() {
                out.push(t);
            }
        }
        out
    }

    #[inline]
    fn get_side(&self, c: &CoordinateXY) -> Side {
        if c.x == self.box_env.min_x() {
            Side::Left
        } else if c.x == self.box_env.max_x() {
            Side::Right
        } else if c.y == self.box_env.min_y() {
            Side::Bottom
        } else if c.y == self.box_env.max_y() {
            Side::Top
        } else {
            Side::None
        }
    }

    #[inline]
    fn get_location(&self, c: &CoordinateXY) -> CellLocation {
        if self.box_env.contains_properly_coord(c) {
            CellLocation::Inside
        } else if self.box_env.contains_coord(c) {
            CellLocation::Boundary
        } else {
            CellLocation::Outside
        }
    }

    fn traversal_in_progress(&mut self) -> &mut Traversal {
        let need_new = self
            .traversals
            .last()
            .map_or(true, |t| t.is_exited() || t.is_closed_ring());
        if need_new {
            self.traversals.push(Traversal::new());
        }
        self.traversals.last_mut().expect("non-empty traversals")
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn crossing_is_orientation_invariant_for_shared_edges() {
        let env = Envelope::from_xy(0.0, 10.0, 0.0, 10.0);

        // Diagonal entering right & leaving top (Q1 upward) vs reversed (Q3 downward)
        let a = CoordinateXY::new(3.0, 2.0);
        let b = CoordinateXY::new(13.0, 17.0);
        let up = crossing(&env, &a, &b).unwrap();
        let down = crossing(&env, &b, &a).unwrap();
        assert_eq!(up.side(), Side::Top);
        // For upward a->b, exits Top at x = 3 + 10*(8/15). For downward b->a, exits Left/Bottom or same Top?
        // Wait: b is outside, a is inside, so crossing(b->a) tests leaving env from b toward a; test symmetric boundary exit:
        let c1 = CoordinateXY::new(2.0, 1.0);
        let c2 = CoordinateXY::new(12.0, 7.0);
        let up_right = crossing(&env, &c1, &c2).unwrap();
        assert_eq!(up_right.side(), Side::Right);
        assert_eq!(up_right.coord().x, 10.0);
        // Reversed segment exiting left edge of adjacent cell [10,20]x[0,10]:
        let adj = Envelope::from_xy(10.0, 20.0, 0.0, 10.0);
        let down_left = crossing(&adj, &c2, &c1).unwrap();
        assert_eq!(down_left.side(), Side::Left);
        // Bit-identical Y coordinate across shared cell boundary x = 10.0!
        assert_eq!(up_right.coord().y.to_bits(), down_left.coord().y.to_bits());

        // Vertical and horizontal crossings
        let v_top = crossing(
            &env,
            &CoordinateXY::new(5.0, 5.0),
            &CoordinateXY::new(5.0, 12.0),
        )
        .unwrap();
        assert_eq!(v_top, Crossing::new(Side::Top, 5.0, 10.0));
        let h_left = crossing(
            &env,
            &CoordinateXY::new(5.0, 5.0),
            &CoordinateXY::new(-2.0, 5.0),
        )
        .unwrap();
        assert_eq!(h_left, Crossing::new(Side::Left, 0.0, 5.0));
        let _ = down;
    }

    #[test]
    fn cell_take_traversal_fraction_and_length() {
        let mut cell = Cell::new(0.0, 0.0, 10.0, 10.0);
        // Diagonal from (0, 0) to (10, 10) leaving the left-hand triangle of area 50 (fraction 0.5)
        assert!(cell
            .take(CoordinateXY::new(0.0, 0.0), None, false, Some(1))
            .unwrap());
        assert!(cell
            .take(
                CoordinateXY::new(10.0, 10.0),
                Some(CoordinateXY::new(0.0, 0.0)),
                false,
                Some(1)
            )
            .unwrap());
        cell.force_exit();
        assert!(cell.is_determined());
        assert!((cell.covered_fraction().unwrap() - 0.5).abs() < 1e-12);
        assert!((cell.traversal_length() - 200.0_f64.sqrt()).abs() < 1e-12);

        let gf = GeometryFactory::new();
        let poly = cell.covered_polygons(&gf).unwrap();
        assert!((poly.area() - 50.0).abs() < 1e-12);
    }
}
