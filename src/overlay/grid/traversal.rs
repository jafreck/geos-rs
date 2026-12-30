//! Grid cell traversals and left-hand area / polygon ring reconstruction
//! (`geos::operation::grid::Traversal`, `geos::operation::grid::TraversalAreas`)
//! matching GEOS 3.15.1 (`Traversal.h`, `Traversal.cpp`, `TraversalAreas.h`,
//! `TraversalAreas.cpp`).

use crate::algorithm::Area;
use crate::core::{CoordinateSequence, CoordinateXY, Envelope, GeosError, GeosResult, Orientation};
use crate::geom::{
    AreaFixer, Geometry, GeometryFactory, GeometryRef, LinearRing, RepeatedPointRemover,
};
use crate::polygonize::Polygonizer;
use crate::valid::{IsSimpleOp, IsValidOp};

use crate::overlay::overlayng::robust::OverlayNGRobust;
use crate::overlay::snap::fix_polygonal_geometry;

use super::{PerimeterDistance, Side};

// ============================================================================
// Traversal
// ============================================================================

/// Records the coordinates of a line path inside a single grid cell along with its
/// entry/exit [`Side`] and source parentage ID (`geos::operation::grid::Traversal`).
#[derive(Debug, Clone, Default)]
pub struct Traversal {
    coords: Vec<CoordinateXY>,
    entry: Side,
    exit: Side,
    parentage: Option<usize>,
}

impl Traversal {
    /// Creates a new empty `Traversal`.
    #[inline]
    pub const fn new() -> Self {
        Self {
            coords: Vec::new(),
            entry: Side::None,
            exit: Side::None,
            parentage: None,
        }
    }

    /// Appends `c` if the traversal is empty or `c` differs from the last coordinate.
    #[inline]
    pub fn add(&mut self, c: CoordinateXY) {
        if self.coords.last().map_or(true, |last| *last != c) {
            self.coords.push(c);
        }
    }

    /// Returns `true` if no coordinates have been added.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.coords.is_empty()
    }

    /// Begins a traversal on `side` at coordinate `c` with optional ring `parentage`.
    pub fn enter(
        &mut self,
        c: CoordinateXY,
        side: Side,
        parentage: Option<usize>,
    ) -> GeosResult<()> {
        if !self.coords.is_empty() {
            return Err(GeosError::generic("Traversal already started"));
        }
        self.add(c);
        self.entry = side;
        self.parentage = parentage;
        Ok(())
    }

    /// Completes a traversal on `side` at coordinate `c`.
    #[inline]
    pub fn exit(&mut self, c: CoordinateXY, side: Side) {
        self.add(c);
        self.exit = side;
    }

    /// Forces the exit side without adding a new coordinate.
    #[inline]
    pub fn force_exit(&mut self, side: Side) {
        self.exit = side;
    }

    /// Returns `true` if the traversal has at least 3 coordinates and starts and ends
    /// at the same 2D point.
    #[inline]
    pub fn is_closed_ring(&self) -> bool {
        self.coords.len() >= 3 && self.coords[0] == self.coords[self.coords.len() - 1]
    }

    /// Returns `true` if the traversal is a closed ring with positive area.
    #[inline]
    pub fn is_closed_ring_with_area(&self) -> bool {
        self.is_closed_ring() && Area::of_ring_coords(&self.coords) > 0.0
    }

    /// Returns `true` if the traversal has a recorded entry side.
    #[inline]
    pub const fn is_entered(&self) -> bool {
        !matches!(self.entry, Side::None)
    }

    /// Returns `true` if the traversal has a recorded exit side.
    #[inline]
    pub const fn is_exited(&self) -> bool {
        !matches!(self.exit, Side::None)
    }

    /// Returns `true` if both entry and exit sides are set.
    #[inline]
    pub const fn is_traversed(&self) -> bool {
        self.is_entered() && self.is_exited()
    }

    /// Returns `true` if the traversal contains at least two distinct coordinates.
    pub fn has_multiple_unique_coordinates(&self) -> bool {
        has_multiple_unique_coordinates(&self.coords)
    }

    /// Returns the entry [`Side`].
    #[inline]
    pub const fn entry_side(&self) -> Side {
        self.entry
    }

    /// Returns the exit [`Side`].
    #[inline]
    pub const fn exit_side(&self) -> Side {
        self.exit
    }

    /// Returns the first coordinate, if any.
    #[inline]
    pub fn first_coordinate(&self) -> Option<CoordinateXY> {
        self.coords.first().copied()
    }

    /// Returns the last coordinate, if any.
    #[inline]
    pub fn last_coordinate(&self) -> Option<CoordinateXY> {
        self.coords.last().copied()
    }

    /// Returns the exit coordinate, or an error if the traversal has not exited.
    pub fn exit_coordinate(&self) -> GeosResult<CoordinateXY> {
        if !self.is_exited() {
            return Err(GeosError::generic(
                "Can't get exit coordinate from incomplete traversal.",
            ));
        }
        self.last_coordinate()
            .ok_or_else(|| GeosError::generic("Traversal has no coordinates."))
    }

    /// Returns the slice of recorded coordinates.
    #[inline]
    pub fn coordinates(&self) -> &[CoordinateXY] {
        &self.coords
    }

    /// Returns the source ring parentage ID, if any.
    #[inline]
    pub const fn parentage(&self) -> Option<usize> {
        self.parentage
    }
}

// ============================================================================
// CoordinateChain & visit_rings helpers
// ============================================================================

#[derive(Debug, Clone)]
enum ChainSlice<'a> {
    /// Borrowed slice directly from a `Traversal`'s coordinate buffer.
    Borrowed(&'a [CoordinateXY]),
    /// Sub-range `(store_idx, from, to_inclusive)` inside `coord_store`.
    Stored(usize, usize, usize),
    /// Single boundary point (corners and edge nodes) without heap allocation.
    Single(CoordinateXY),
}

#[derive(Debug, Clone)]
struct CoordinateChain<'a> {
    start: f64,
    stop: f64,
    parentage: Option<usize>,
    visited: bool,
    slice: ChainSlice<'a>,
}

impl<'a> CoordinateChain<'a> {
    #[inline]
    fn from_borrowed(
        start: f64,
        stop: f64,
        coords: &'a [CoordinateXY],
        parentage: Option<usize>,
    ) -> Self {
        Self {
            start,
            stop,
            parentage,
            visited: false,
            slice: ChainSlice::Borrowed(coords),
        }
    }

    #[inline]
    fn from_stored(
        start: f64,
        stop: f64,
        store_idx: usize,
        from: usize,
        to: usize,
        parentage: Option<usize>,
    ) -> Self {
        Self {
            start,
            stop,
            parentage,
            visited: false,
            slice: ChainSlice::Stored(store_idx, from, to),
        }
    }

    #[inline]
    fn single(m: f64, coord: CoordinateXY) -> Self {
        Self {
            start: m,
            stop: m,
            parentage: None,
            visited: false,
            slice: ChainSlice::Single(coord),
        }
    }

    #[inline]
    fn len(&self) -> usize {
        match self.slice {
            ChainSlice::Borrowed(s) => s.len(),
            ChainSlice::Stored(_, from, to) => to - from + 1,
            ChainSlice::Single(_) => 1,
        }
    }

    #[inline]
    fn extend_into(&self, store: &[Vec<CoordinateXY>], out: &mut Vec<CoordinateXY>) {
        match self.slice {
            ChainSlice::Borrowed(s) => out.extend_from_slice(s),
            ChainSlice::Stored(idx, from, to) => out.extend_from_slice(&store[idx][from..=to]),
            ChainSlice::Single(c) => out.push(c),
        }
    }
}

#[inline]
fn has_multiple_unique_coordinates(vec: &[CoordinateXY]) -> bool {
    let Some(&first) = vec.first() else {
        return false;
    };
    vec[1..].iter().any(|&c| c != first)
}

#[inline]
fn is_ring(coords: &[CoordinateXY]) -> bool {
    coords.len() >= 2
        && coords[0] == coords[coords.len() - 1]
        && has_multiple_unique_coordinates(coords)
}

#[inline]
fn is_ring_ccw(coords: &[CoordinateXY]) -> bool {
    let seq = CoordinateSequence::from_xy(coords);
    Orientation::is_ccw(&seq)
}

#[inline]
fn contains_properly(env: &Envelope, coords: &[CoordinateXY]) -> bool {
    coords.iter().all(|c| env.contains_properly_coord(c))
}

fn scroll_ring_to_start_on_edge(
    box_env: &Envelope,
    coords: &[CoordinateXY],
) -> GeosResult<Vec<CoordinateXY>> {
    for (i, c) in coords.iter().enumerate() {
        if !box_env.contains_properly_coord(c) {
            let mut mod_coords = Vec::with_capacity(coords.len() + 1);
            for &pt in &coords[i..] {
                if mod_coords.last().map_or(true, |&last| last != pt) {
                    mod_coords.push(pt);
                }
            }
            for &pt in &coords[..i] {
                if mod_coords.last().map_or(true, |&last| last != pt) {
                    mod_coords.push(pt);
                }
            }
            if let Some(&first) = mod_coords.first() {
                mod_coords.push(first);
            }
            return Ok(mod_coords);
        }
    }
    Err(GeosError::generic("Ring does not touch box"))
}

fn has_edge_segment(box_env: &Envelope, coords: &[CoordinateXY]) -> bool {
    for i in 1..coords.len() {
        let p0 = coords[i - 1];
        let p1 = coords[i];
        if p0.x == p1.x && (p0.x == box_env.min_x() || p0.x == box_env.max_x()) {
            return true;
        }
        if p0.y == p1.y && (p0.y == box_env.min_y() || p0.y == box_env.max_y()) {
            return true;
        }
    }
    false
}

fn get_next_chain(
    chains: &[CoordinateChain<'_>],
    chain_idx: usize,
    kill_idx: usize,
    perimeter: f64,
) -> GeosResult<usize> {
    let chain = &chains[chain_idx];
    let kill = &chains[kill_idx];
    let mut min_idx: Option<usize> = None;
    let mut min_distance = f64::MAX;

    for (idx, candidate) in chains.iter().enumerate() {
        if candidate.visited && idx != kill_idx {
            continue;
        }

        let distance =
            PerimeterDistance::get_perimeter_distance_ccw(chain.stop, candidate.start, perimeter);

        if distance == 0.0
            && idx != kill_idx
            && !PerimeterDistance::is_between_ccw(candidate.stop, chain.stop, kill.start)
        {
            continue;
        }

        if distance < min_distance {
            min_distance = distance;
            min_idx = Some(idx);
        }
    }

    min_idx.ok_or_else(|| GeosError::generic("Failed to find next CoordinateChain"))
}

fn visit_rings<const VALID_POLYGONS_AND_COVERAGE: bool, F>(
    box_env: &Envelope,
    traversals: &[&Traversal],
    mut visitor: F,
) -> GeosResult<()>
where
    F: FnMut(&[CoordinateXY], bool, bool) -> GeosResult<()>,
{
    let mut chains: Vec<CoordinateChain<'_>> = Vec::with_capacity(traversals.len() + 4);
    let mut coord_store: Vec<Vec<CoordinateXY>> = Vec::new();
    let mut box_points: Vec<CoordinateXY> = Vec::new();
    let mut is_interior: Option<bool> = None;

    let mut area_ccw = 0.0;
    let mut area_cw = 0.0;

    for &traversal in traversals {
        if !traversal.has_multiple_unique_coordinates() {
            if VALID_POLYGONS_AND_COVERAGE {
                if let Some(&first) = traversal.coordinates().first() {
                    let m = PerimeterDistance::get_perimeter_distance(box_env, &first)?;
                    chains.push(CoordinateChain::single(m, first));
                    box_points.push(first);
                }
            }
            continue;
        }

        let raw_coords = traversal.coordinates();
        let mut stored_idx: Option<usize> = None;

        if is_ring(raw_coords) {
            if !VALID_POLYGONS_AND_COVERAGE {
                let is_ccw = is_ring_ccw(raw_coords);
                visitor(raw_coords, is_ccw, false)?;
                let area = Area::of_ring_coords(raw_coords);
                if is_ccw {
                    area_ccw += area;
                } else {
                    area_cw += area;
                }
                continue;
            }

            if contains_properly(box_env, raw_coords) || !has_edge_segment(box_env, raw_coords) {
                let is_ccw = is_ring_ccw(raw_coords);

                for &c in raw_coords {
                    if !box_env.contains_properly_coord(&c) {
                        box_points.push(c);
                        let m = PerimeterDistance::get_perimeter_distance(box_env, &c)?;
                        chains.push(CoordinateChain::single(m, c));
                    }
                }

                visitor(raw_coords, is_ccw, false)?;
                let area = Area::of_ring_coords(raw_coords);
                if is_ccw {
                    area_ccw += area;
                } else {
                    area_cw += area;
                }
                continue;
            }

            let mod_coords = scroll_ring_to_start_on_edge(box_env, raw_coords)?;
            let idx = coord_store.len();
            coord_store.push(mod_coords);
            stored_idx = Some(idx);
        }

        if VALID_POLYGONS_AND_COVERAGE {
            let coords_slice: &[CoordinateXY] = match stored_idx {
                Some(idx) => &coord_store[idx],
                None => raw_coords,
            };

            let mut from = 0usize;
            let mut unique_points = 1usize;

            for to in 1..coords_slice.len() {
                let prev = coords_slice[from];
                let c = coords_slice[to];

                if !c.equals_2d(&prev) {
                    unique_points += 1;
                }

                let pt_on_top = c.y == box_env.max_y();
                let pt_on_bottom = c.y == box_env.min_y();
                let pt_on_left = c.x == box_env.min_x();
                let pt_on_right = c.x == box_env.max_x();

                if pt_on_top || pt_on_bottom || pt_on_left || pt_on_right {
                    let mut is_edge_segment = false;
                    if unique_points == 2 {
                        if pt_on_top && prev.y == c.y {
                            is_edge_segment = true;
                            is_interior = Some(c.x < prev.x);
                        } else if pt_on_bottom && prev.y == c.y {
                            is_edge_segment = true;
                            is_interior = Some(c.x > prev.x);
                        } else if pt_on_left && prev.x == c.x {
                            is_edge_segment = true;
                            is_interior = Some(c.y < prev.y);
                        } else if pt_on_right && prev.x == c.x {
                            is_edge_segment = true;
                            is_interior = Some(c.y > prev.y);
                        }
                    }

                    if is_edge_segment {
                        box_points.push(c);
                        box_points.push(prev);

                        let mc = PerimeterDistance::get_perimeter_distance(box_env, &c)?;
                        chains.push(CoordinateChain::single(mc, c));

                        let mp = PerimeterDistance::get_perimeter_distance(box_env, &prev)?;
                        chains.push(CoordinateChain::single(mp, prev));
                    } else {
                        let start = PerimeterDistance::get_perimeter_distance(
                            box_env,
                            &coords_slice[from],
                        )?;
                        let stop =
                            PerimeterDistance::get_perimeter_distance(box_env, &coords_slice[to])?;
                        match stored_idx {
                            Some(idx) => chains.push(CoordinateChain::from_stored(
                                start,
                                stop,
                                idx,
                                from,
                                to,
                                traversal.parentage(),
                            )),
                            None => chains.push(CoordinateChain::from_borrowed(
                                start,
                                stop,
                                &raw_coords[from..=to],
                                traversal.parentage(),
                            )),
                        }
                    }
                    from = to;
                    unique_points = 1;
                }
            }
        } else {
            let start = PerimeterDistance::get_perimeter_distance(box_env, &raw_coords[0])?;
            let stop = PerimeterDistance::get_perimeter_distance(
                box_env,
                &raw_coords[raw_coords.len() - 1],
            )?;
            chains.push(CoordinateChain::from_borrowed(
                start, stop, raw_coords, None,
            ));
        }
    }

    let height = box_env.height();
    let width = box_env.width();
    let perimeter = box_env.perimeter();

    // Add single-point chains for the 4 corners
    chains.push(CoordinateChain::single(
        0.0,
        CoordinateXY::new(box_env.min_x(), box_env.min_y()),
    ));
    chains.push(CoordinateChain::single(
        height,
        CoordinateXY::new(box_env.min_x(), box_env.max_y()),
    ));
    chains.push(CoordinateChain::single(
        height + width,
        CoordinateXY::new(box_env.max_x(), box_env.max_y()),
    ));
    chains.push(CoordinateChain::single(
        2.0 * height + width,
        CoordinateXY::new(box_env.max_x(), box_env.min_y()),
    ));

    let mut coords: Vec<CoordinateXY> = Vec::new();

    for first_idx in 0..chains.len() {
        if chains[first_idx].visited || chains[first_idx].len() == 1 {
            continue;
        }

        coords.clear();
        let mut cur_idx = first_idx;
        let first_parentage = chains[first_idx].parentage;
        let mut has_multiple_parents = false;

        loop {
            chains[cur_idx].visited = true;
            chains[cur_idx].extend_into(&coord_store, &mut coords);

            if let Some(p) = chains[cur_idx].parentage {
                if first_parentage != Some(p) {
                    has_multiple_parents = true;
                }
            }

            cur_idx = get_next_chain(&chains, cur_idx, first_idx, perimeter)?;
            if cur_idx == first_idx {
                break;
            }
        }

        if let Some(&first_pt) = coords.first() {
            coords.push(first_pt);
        }

        if has_multiple_unique_coordinates(&coords) {
            visitor(&coords, true, has_multiple_parents)?;
            let area = Area::of_ring_coords(&coords);
            area_ccw += area;
            if area == 0.0 {
                is_interior = Some(false);
            }
        }
    }

    if area_ccw == 0.0 && area_cw == 0.0 && is_interior.is_none() {
        return Err(GeosError::generic(
            "Cannot determine coverage fraction (it is either 0 or 100%)",
        ));
    }

    if area_cw > area_ccw || (area_ccw == 0.0 && area_cw == 0.0 && is_interior == Some(true)) {
        // Cell envelope itself forms an exterior shell
        let sort_is_needed = !box_points.is_empty();

        box_points.push(CoordinateXY::new(box_env.min_x(), box_env.min_y()));
        box_points.push(CoordinateXY::new(box_env.max_x(), box_env.min_y()));
        box_points.push(CoordinateXY::new(box_env.max_x(), box_env.max_y()));
        box_points.push(CoordinateXY::new(box_env.min_x(), box_env.max_y()));

        if sort_is_needed {
            box_points.sort_unstable_by(|lhs, rhs| {
                PerimeterDistance::cmp_on_perimeter(box_env, lhs, rhs)
            });
        }

        let first = box_points[0];
        box_points.push(first);
        visitor(&box_points, true, false)?;
    }

    Ok(())
}

// ============================================================================
// TraversalAreas
// ============================================================================

/// Computes covered areas and constructs valid polygonal rings from cell [`Traversal`]s
/// (`geos::operation::grid::TraversalAreas`).
pub struct TraversalAreas;

impl TraversalAreas {
    /// Returns the total area of counter-clockwise closed rings (minus clockwise hole
    /// rings) formed by `box_env` and `traversals` (`TraversalAreas::getLeftHandArea`).
    pub fn get_left_hand_area(box_env: &Envelope, traversals: &[&Traversal]) -> GeosResult<f64> {
        let mut ccw_sum = 0.0;
        let mut cw_sum = 0.0;

        visit_rings::<false, _>(box_env, traversals, |coords, is_ccw, _| {
            if is_ccw {
                ccw_sum += Area::of_ring_coords(coords);
            } else {
                cw_sum += Area::of_ring_coords(coords);
            }
            Ok(())
        })?;

        Ok(ccw_sum - cw_sum)
    }

    /// Constructs a valid `Polygon` or `MultiPolygon` representing the covered area inside
    /// `box_env` (`TraversalAreas::getLeftHandRings`).
    pub fn get_left_hand_rings(
        factory: &GeometryFactory,
        box_env: &Envelope,
        traversals: &[&Traversal],
    ) -> GeosResult<Geometry> {
        Self::get_left_hand_rings_with_fixer(factory, box_env, traversals, None)
    }

    /// Variant of [`Self::get_left_hand_rings`] accepting an optional [`AreaFixer`]
    /// callback (e.g., `GeometryFixer::fix` from `geos-ops`).
    pub fn get_left_hand_rings_with_fixer(
        factory: &GeometryFactory,
        box_env: &Envelope,
        traversals: &[&Traversal],
        area_fixer: Option<AreaFixer<'_>>,
    ) -> GeosResult<Geometry> {
        let mut shells: Vec<LinearRing> = Vec::new();
        let mut holes: Vec<LinearRing> = Vec::new();
        let mut check_validity = false;

        visit_rings::<true, _>(
            box_env,
            traversals,
            |coords, is_ccw, has_multiple_parents| {
                check_validity |= has_multiple_parents;

                if Area::of_ring_coords(coords) == 0.0 {
                    return Ok(());
                }

                let mut seq = CoordinateSequence::from_xy(coords);
                if seq.has_repeated_points() {
                    seq = RepeatedPointRemover::remove_repeated_points_seq(&seq, 0.0);
                }
                let ring = factory.create_linear_ring(seq)?;

                if is_ccw {
                    shells.push(ring);
                } else {
                    holes.push(ring);
                }
                Ok(())
            },
        )?;

        if shells.is_empty() && holes.is_empty() {
            return Ok(Geometry::Polygon(
                factory.create_empty_polygon(false, false),
            ));
        }

        let mut result = if holes.is_empty() {
            let mut polygons = Vec::with_capacity(shells.len());
            for shell in shells {
                polygons.push(factory.create_polygon_shell(shell)?);
            }
            factory.build_geometry_from_polygons(polygons)
        } else if shells.len() == 1 {
            let shell = shells.pop().expect("len == 1");
            Geometry::Polygon(factory.create_polygon(shell, holes)?)
        } else {
            let mut polygonizer = Polygonizer::only_polygonal();

            for shell in &shells {
                if check_validity && !IsSimpleOp::new(GeometryRef::LinearRing(shell)).is_simple()? {
                    let noded = OverlayNGRobust::unary_union(&Geometry::LinearRing(shell.clone()))?;
                    polygonizer.add(&noded)?;
                } else {
                    polygonizer.add_ref(GeometryRef::LinearRing(shell))?;
                }
            }
            for hole in &holes {
                if check_validity && !IsSimpleOp::new(GeometryRef::LinearRing(hole)).is_simple()? {
                    let noded = OverlayNGRobust::unary_union(&Geometry::LinearRing(hole.clone()))?;
                    polygonizer.add(&noded)?;
                } else {
                    polygonizer.add_ref(GeometryRef::LinearRing(hole))?;
                }
            }

            let polygonized = polygonizer.get_polygons()?;
            check_validity = false;
            Geometry::MultiPolygon(factory.create_multi_polygon(polygonized))
        };

        if check_validity && !IsValidOp::from_geometry(&result).is_valid()? {
            result = match area_fixer {
                Some(fixer) => fixer(result)?,
                None => fix_polygonal_geometry(&result)?,
            };
        }

        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn traversal_areas_ccw_ring_cw_hole_and_edge_segment() {
        let gf = GeometryFactory::new();
        let box_env = Envelope::from_xy(0.0, 10.0, 0.0, 10.0);

        // Closed CW hole [2..8]^2 inside cell => covered area is 100 - 36 = 64
        let mut hole = Traversal::new();
        hole.enter(CoordinateXY::new(2.0, 2.0), Side::None, Some(1))
            .unwrap();
        hole.add(CoordinateXY::new(2.0, 8.0));
        hole.add(CoordinateXY::new(8.0, 8.0));
        hole.add(CoordinateXY::new(8.0, 2.0));
        hole.add(CoordinateXY::new(2.0, 2.0));
        assert!(hole.is_closed_ring_with_area());

        let area = TraversalAreas::get_left_hand_area(&box_env, &[&hole]).unwrap();
        assert!((area - 64.0).abs() < 1e-12);

        let poly = TraversalAreas::get_left_hand_rings(&gf, &box_env, &[&hole]).unwrap();
        assert!((poly.area() - 64.0).abs() < 1e-12);
        assert!(IsValidOp::from_geometry(&poly).is_valid().unwrap());

        // Traversal running along the bottom edge from (0,0) to (10,0): left-hand side is interior => area 100
        let mut bottom_edge = Traversal::new();
        bottom_edge
            .enter(CoordinateXY::new(0.0, 0.0), Side::Left, Some(2))
            .unwrap();
        bottom_edge.exit(CoordinateXY::new(10.0, 0.0), Side::Right);
        let edge_poly =
            TraversalAreas::get_left_hand_rings(&gf, &box_env, &[&bottom_edge]).unwrap();
        assert!((edge_poly.area() - 100.0).abs() < 1e-12);
    }

    #[test]
    fn traversal_areas_repairs_invalid_multi_parent_and_touching_hole_cells() {
        let gf = GeometryFactory::new();
        let box_env = Envelope::from_xy(0.0, 10.0, 0.0, 10.0);

        // Multi-parent traversals pinching together at interior point (5,5):
        // Parent 1 enters Left (0,2), dips up to (5,5), exits Right (10,2).
        // Parent 2 enters Right (10,8), dips down to (5,5), exits Left (0,8).
        // Combined with cell sides, visit_rings produces a single self-touching ring
        // with has_multiple_parents=true enclosing two triangles of area 15 each (total 30).
        let mut t1 = Traversal::new();
        t1.enter(CoordinateXY::new(0.0, 2.0), Side::Left, Some(1))
            .unwrap();
        t1.add(CoordinateXY::new(5.0, 5.0));
        t1.exit(CoordinateXY::new(10.0, 2.0), Side::Right);

        let mut t2 = Traversal::new();
        t2.enter(CoordinateXY::new(10.0, 8.0), Side::Right, Some(2))
            .unwrap();
        t2.add(CoordinateXY::new(5.0, 5.0));
        t2.exit(CoordinateXY::new(0.0, 8.0), Side::Left);

        let poly = TraversalAreas::get_left_hand_rings(&gf, &box_env, &[&t1, &t2]).unwrap();
        assert!(IsValidOp::check_valid(&poly).unwrap());
        let expected_area = TraversalAreas::get_left_hand_area(&box_env, &[&t1, &t2]).unwrap();
        assert!((expected_area - 30.0).abs() < 1e-9);
        assert!((poly.area() - expected_area).abs() < 1e-9);

        // Multi-parent traversals sharing a collapsed 1D segment (4,5)-(6,5) in the interior
        let mut s1 = Traversal::new();
        s1.enter(CoordinateXY::new(0.0, 2.0), Side::Left, Some(1))
            .unwrap();
        s1.add(CoordinateXY::new(4.0, 5.0));
        s1.add(CoordinateXY::new(6.0, 5.0));
        s1.exit(CoordinateXY::new(10.0, 2.0), Side::Right);

        let mut s2 = Traversal::new();
        s2.enter(CoordinateXY::new(10.0, 8.0), Side::Right, Some(2))
            .unwrap();
        s2.add(CoordinateXY::new(6.0, 5.0));
        s2.add(CoordinateXY::new(4.0, 5.0));
        s2.exit(CoordinateXY::new(0.0, 8.0), Side::Left);

        let poly_neck = TraversalAreas::get_left_hand_rings(&gf, &box_env, &[&s1, &s2]).unwrap();
        assert!(IsValidOp::check_valid(&poly_neck).unwrap());
        assert!((poly_neck.area() - 24.0).abs() < 1e-9);

        // Multi-parent cell where a hole traversal shares a 1D segment (2,1)-(8,1)
        // with the shell traversal along y=1, splitting the covered area into two
        // valid rectangles [0,2]x[1,10] (area 18) and [8,10]x[1,10] (area 18).
        let mut shell_bottom = Traversal::new();
        shell_bottom
            .enter(CoordinateXY::new(0.0, 1.0), Side::Left, Some(1))
            .unwrap();
        shell_bottom.exit(CoordinateXY::new(10.0, 1.0), Side::Right);

        let mut hole_cut = Traversal::new();
        hole_cut
            .enter(CoordinateXY::new(8.0, 10.0), Side::Top, Some(2))
            .unwrap();
        hole_cut.add(CoordinateXY::new(8.0, 1.0));
        hole_cut.add(CoordinateXY::new(2.0, 1.0));
        hole_cut.exit(CoordinateXY::new(2.0, 10.0), Side::Top);

        let split_cell =
            TraversalAreas::get_left_hand_rings(&gf, &box_env, &[&shell_bottom, &hole_cut])
                .unwrap();
        assert!(IsValidOp::check_valid(&split_cell).unwrap());
        let expected_split_area =
            TraversalAreas::get_left_hand_area(&box_env, &[&shell_bottom, &hole_cut]).unwrap();
        assert!((expected_split_area - 36.0).abs() < 1e-9);
        assert!((split_cell.area() - expected_split_area).abs() < 1e-9);

        // GridIntersection::subdivide_polygon on a polygon whose hole touches the shell
        // at a cell corner / boundary, verifying every output cell is OGC-valid.
        let grid = crate::overlay::grid::BoundedGrid::new(
            Envelope::from_xy(0.0, 10.0, 0.0, 10.0),
            5.0,
            5.0,
        )
        .unwrap();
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
                CoordinateXY::new(5.0, 2.0),
                CoordinateXY::new(2.0, 5.0),
                CoordinateXY::new(5.0, 8.0),
                CoordinateXY::new(8.0, 5.0),
                CoordinateXY::new(5.0, 2.0),
            ]))
            .unwrap();
        let poly_with_diamond_hole: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();
        let subdivided = crate::overlay::grid::GridIntersection::subdivide_polygon(
            &grid,
            &poly_with_diamond_hole,
            false,
        )
        .unwrap();
        assert!((subdivided.area() - poly_with_diamond_hole.area()).abs() < 1e-9);
        for i in 0..subdivided.num_geometries() {
            let cell_geom = subdivided.geometry_n(i).unwrap().to_owned_geometry();
            assert!(IsValidOp::check_valid(&cell_geom).unwrap());
        }
    }
}
