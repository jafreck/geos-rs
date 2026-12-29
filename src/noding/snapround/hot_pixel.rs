//! Hot-pixel primitive and arena-indexed spatial index for Snap Rounding matching
//! GEOS 3.15.1:
//! - [`HotPixel`] (`include/geos/noding/snapround/HotPixel.h`,
//!   `src/noding/snapround/HotPixel.cpp`)
//! - [`HotPixelIndex`] (`include/geos/noding/snapround/HotPixelIndex.h`,
//!   `src/noding/snapround/HotPixelIndex.cpp`)

use std::fmt;

use crate::core::{
    CGAlgorithmsDD, Coord, Coordinate, CoordinateSequence, CoordinateXYZM, Envelope, GeosError,
    GeosResult, PrecisionModel,
};
use crate::index::KdTree;

// ============================================================================
// HotPixel
// ============================================================================

/// Implements a "hot pixel" as used in the Snap Rounding algorithm
/// (`geos::noding::snapround::HotPixel`).
///
/// A hot pixel represents the half-open unit square
/// `[hpx - 0.5, hpx + 0.5) × [hpy - 0.5, hpy + 0.5)` in the scaled integer
/// domain: it contains its interior, its Left and Bottom edges, and its
/// Lower-Left corner, while excluding its Top and Right edges (and the other
/// three corners).
///
/// All intersection predicates are evaluated in the scaled domain using exact
/// 106-bit `DD` orientation tests ([`CGAlgorithmsDD`]) to avoid rounding errors.
#[derive(Debug, Clone)]
pub struct HotPixel {
    original_pt: CoordinateXYZM,
    scale_factor: f64,
    hpx: f64,
    hpy: f64,
    hp_is_node: bool,
}

impl HotPixel {
    /// Half-width of a hot pixel in the scaled integer domain (`0.5`).
    pub const TOLERANCE: f64 = 0.5;

    /// Creates a new `HotPixel` centered at `pt` with grid scale `scale_factor`.
    ///
    /// Returns [`GeosError::IllegalArgument`] if `scale_factor <= 0.0` or is non-finite.
    pub fn new(pt: impl Coord, scale_factor: f64) -> GeosResult<Self> {
        if !(scale_factor > 0.0 && scale_factor.is_finite()) {
            return Err(GeosError::illegal_argument("Scale factor must be non-zero"));
        }
        let original_pt = pt.to_xyzm();
        let (hpx, hpy) = if scale_factor != 1.0 {
            (
                crate::core::util::round(original_pt.x * scale_factor),
                crate::core::util::round(original_pt.y * scale_factor),
            )
        } else {
            (original_pt.x, original_pt.y)
        };
        Ok(Self {
            original_pt,
            scale_factor,
            hpx,
            hpy,
            hp_is_node: false,
        })
    }

    /// Returns the width of this hot pixel in the original coordinate system
    /// (`1.0 / scale_factor`).
    #[inline]
    pub fn width(&self) -> f64 {
        1.0 / self.scale_factor
    }

    /// Returns the scale factor determining the hot pixel size.
    #[inline]
    pub const fn scale_factor(&self) -> f64 {
        self.scale_factor
    }

    /// Returns the coordinate this hot pixel is based at (`HotPixel::getCoordinate`).
    #[inline]
    pub const fn coordinate(&self) -> &CoordinateXYZM {
        &self.original_pt
    }

    /// Returns `true` if this hot pixel must be a node in the output arrangement.
    #[inline]
    pub const fn is_node(&self) -> bool {
        self.hp_is_node
    }

    /// Marks this hot pixel as a required node in the output arrangement.
    #[inline]
    pub fn set_to_node(&mut self) {
        self.hp_is_node = true;
    }

    #[inline]
    fn scale(&self, val: f64) -> f64 {
        val * self.scale_factor
    }

    /// Tests whether coordinate `p` lies in (intersects) this hot pixel
    /// (`HotPixel::intersects(const CoordinateXY&)`).
    #[inline]
    pub fn intersects_point(&self, p: &impl Coord) -> bool {
        let x = self.scale(p.x());
        let y = self.scale(p.y());
        x >= self.hpx - Self::TOLERANCE
            && x < self.hpx + Self::TOLERANCE
            && y >= self.hpy - Self::TOLERANCE
            && y < self.hpy + Self::TOLERANCE
    }

    /// Tests whether line segment `(p0, p1)` intersects this hot pixel
    /// (`HotPixel::intersects(const CoordinateXY&, const CoordinateXY&)`).
    pub fn intersects(&self, p0: &impl Coord, p1: &impl Coord) -> bool {
        if self.scale_factor == 1.0 {
            return self.intersects_scaled(p0.x(), p0.y(), p1.x(), p1.y());
        }
        let sp0x = self.scale(p0.x());
        let sp0y = self.scale(p0.y());
        let sp1x = self.scale(p1.x());
        let sp1y = self.scale(p1.y());
        self.intersects_scaled(sp0x, sp0y, sp1x, sp1y)
    }

    fn intersects_scaled(&self, p0x: f64, p0y: f64, p1x: f64, p1y: f64) -> bool {
        if !p0x.is_finite() || !p0y.is_finite() || !p1x.is_finite() || !p1y.is_finite() {
            return false;
        }

        // Determine oriented segment pointing in positive X direction
        let (px, py, qx, qy) = if p0x > p1x {
            (p1x, p1y, p0x, p0y)
        } else {
            (p0x, p0y, p1x, p1y)
        };

        // Report false if segment envelope does not intersect pixel envelope.
        // Reflects that the pixel Top and Right sides are open (excluded).
        let maxx = self.hpx + Self::TOLERANCE;
        let seg_minx = px.min(qx);
        if seg_minx >= maxx {
            return false;
        }
        let minx = self.hpx - Self::TOLERANCE;
        let seg_maxx = px.max(qx);
        if seg_maxx < minx {
            return false;
        }
        let maxy = self.hpy + Self::TOLERANCE;
        let seg_miny = py.min(qy);
        if seg_miny >= maxy {
            return false;
        }
        let miny = self.hpy - Self::TOLERANCE;
        let seg_maxy = py.max(qy);
        if seg_maxy < miny {
            return false;
        }

        // Vertical or horizontal segments must now intersect the pixel interior
        // or its closed Left or Bottom sides.
        if px == qx || py == qy {
            return true;
        }

        // Segment is neither horizontal nor vertical.
        // Compute exact orientation of each pixel corner relative to directed segment p -> q.
        let orient_ul = CGAlgorithmsDD::orientation_index_xy_unchecked(px, py, qx, qy, minx, maxy);
        if orient_ul == 0 {
            // Upward segment grazes UL outside pixel; downward segment enters pixel interior.
            return py >= qy;
        }

        let orient_ur = CGAlgorithmsDD::orientation_index_xy_unchecked(px, py, qx, qy, maxx, maxy);
        if orient_ur == 0 {
            // Downward segment grazes UR outside pixel; upward segment enters pixel interior.
            return py <= qy;
        }
        // Check crossing Top side
        if orient_ul != orient_ur {
            return true;
        }

        let orient_ll = CGAlgorithmsDD::orientation_index_xy_unchecked(px, py, qx, qy, minx, miny);
        if orient_ll == 0 {
            // LL corner is the only corner included in the pixel
            return true;
        }
        // Check crossing Left side
        if orient_ll != orient_ul {
            return true;
        }

        let orient_lr = CGAlgorithmsDD::orientation_index_xy_unchecked(px, py, qx, qy, maxx, miny);
        if orient_lr == 0 {
            // Upward segment grazes LR outside pixel; downward segment enters pixel interior.
            return py >= qy;
        }

        // Check crossing Bottom side
        if orient_ll != orient_lr {
            return true;
        }
        // Check crossing Right side
        if orient_lr != orient_ur {
            return true;
        }

        false
    }
}

impl fmt::Display for HotPixel {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "HP(POINT ({} {}))",
            self.original_pt.x, self.original_pt.y
        )
    }
}

// ============================================================================
// HotPixelIndex
// ============================================================================

/// Safe arena-indexed spatial index of [`HotPixel`]s backed by a [`KdTree`]
/// (`geos::noding::snapround::HotPixelIndex`).
///
/// Replaces the C++ `std::deque<HotPixel>` + raw `HotPixel*` pointers in `KdTree`
/// with a flat `Vec<HotPixel>` arena indexed by `usize` handles stored in
/// `KdTree<usize>`.
#[derive(Debug, Clone)]
pub struct HotPixelIndex {
    pm: PrecisionModel,
    scale_factor: f64,
    index: KdTree<usize>,
    hot_pixels: Vec<HotPixel>,
}

impl HotPixelIndex {
    /// Creates a new empty `HotPixelIndex` for the given [`PrecisionModel`].
    #[inline]
    pub fn new(pm: PrecisionModel) -> Self {
        Self {
            pm,
            scale_factor: pm.scale(),
            index: KdTree::new(),
            hot_pixels: Vec::new(),
        }
    }

    /// Returns the configured [`PrecisionModel`].
    #[inline]
    pub const fn precision_model(&self) -> &PrecisionModel {
        &self.pm
    }

    /// Returns the grid scale factor (`precision_model().scale()`).
    #[inline]
    pub const fn scale_factor(&self) -> f64 {
        self.scale_factor
    }

    /// Returns the number of distinct hot pixels stored in the index.
    #[inline]
    pub fn len(&self) -> usize {
        self.hot_pixels.len()
    }

    /// Returns `true` if no hot pixels have been added.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.hot_pixels.is_empty()
    }

    /// Returns a shared reference to the [`HotPixel`] at arena slot `idx`.
    #[inline]
    pub fn get(&self, idx: usize) -> Option<&HotPixel> {
        self.hot_pixels.get(idx)
    }

    /// Returns a mutable reference to the [`HotPixel`] at arena slot `idx`.
    #[inline]
    pub fn get_mut(&mut self, idx: usize) -> Option<&mut HotPixel> {
        self.hot_pixels.get_mut(idx)
    }

    /// Looks up the arena index of an existing hot pixel at exact 2D coordinate
    /// `pixel_pt`, if present.
    #[inline]
    pub fn find(&self, pixel_pt: &impl Coord) -> Option<usize> {
        self.index.query_point_node(pixel_pt).map(|n| *n.data())
    }

    #[inline]
    fn round_coord(&self, pt: impl Coord) -> CoordinateXYZM {
        let mut p2 = pt.to_xyzm();
        self.pm.make_precise_coord(&mut p2);
        p2
    }

    /// Adds an already grid-rounded coordinate to the index, returning its
    /// [`HotPixel`] arena index (`HotPixelIndex::addRounded`).
    ///
    /// If a hot pixel already exists at `p_round`, it is marked as a node
    /// (`HotPixel::set_to_node`) because more than one vertex falls in it.
    pub fn add_rounded(&mut self, p_round: CoordinateXYZM) -> GeosResult<usize> {
        if let Some(idx) = self.find(&p_round) {
            self.hot_pixels[idx].set_to_node();
            return Ok(idx);
        }

        let hp = HotPixel::new(p_round, self.scale_factor)?;
        let idx = self.hot_pixels.len();
        let coord = *hp.coordinate();
        self.hot_pixels.push(hp);
        self.index.insert(coord, idx);
        Ok(idx)
    }

    /// Rounds `p` using the configured [`PrecisionModel`] and inserts it into
    /// the index (`HotPixelIndex::add(const CoordType&)`).
    pub fn add_coord(&mut self, p: impl Coord) -> GeosResult<usize> {
        let p_round = self.round_coord(p);
        self.add_rounded(p_round)
    }

    /// Adds all coordinates from `pts` in a deterministic pseudo-random order
    /// to avoid building an unbalanced KD-tree on spatially autocorrelated
    /// coordinate sequences (`HotPixelIndex::add(const CoordinateSequence*)`).
    pub fn add_sequence(&mut self, pts: &CoordinateSequence) -> GeosResult<()> {
        let idxs = deterministic_shuffled_indices(pts.len());
        for i in idxs {
            self.add_coord(pts.get_xyzm(i))?;
        }
        Ok(())
    }

    /// Adds all coordinates from `pts` in a deterministic pseudo-random order
    /// (`HotPixelIndex::add(const std::vector<Coordinate>&)`).
    pub fn add_coords(&mut self, pts: &[Coordinate]) -> GeosResult<()> {
        let idxs = deterministic_shuffled_indices(pts.len());
        for i in idxs {
            self.add_coord(pts[i])?;
        }
        Ok(())
    }

    /// Adds all coordinates from `pts` and unconditionally marks each resulting
    /// [`HotPixel`] as a node (`HotPixelIndex::addNodes(const CoordinateSequence*)`).
    pub fn add_nodes_sequence(&mut self, pts: &CoordinateSequence) -> GeosResult<()> {
        for i in 0..pts.len() {
            let idx = self.add_coord(pts.get_xyzm(i))?;
            self.hot_pixels[idx].set_to_node();
        }
        Ok(())
    }

    /// Adds all coordinates from `pts` and unconditionally marks each resulting
    /// [`HotPixel`] as a node (`HotPixelIndex::addNodes(const std::vector<Coordinate>&)`).
    pub fn add_nodes_coords(&mut self, pts: &[Coordinate]) -> GeosResult<()> {
        for &pt in pts {
            let idx = self.add_coord(pt)?;
            self.hot_pixels[idx].set_to_node();
        }
        Ok(())
    }

    /// Visits all hot pixels whose envelopes may intersect segment `(p0, p1)`
    /// (`HotPixelIndex::query`).
    pub fn query<F>(&self, p0: &impl Coord, p1: &impl Coord, mut visit: F)
    where
        F: FnMut(&HotPixel),
    {
        let mut query_env = Envelope::from_coords(p0, p1);
        query_env.expand_by_distance(1.0 / self.scale_factor);
        self.index.query_with(&query_env, |node| {
            let idx = *node.data();
            visit(&self.hot_pixels[idx]);
        });
    }

    /// Visits all hot pixels whose envelopes may intersect segment `(p0, p1)`
    /// with mutable access to each [`HotPixel`].
    pub fn query_mut<F>(&mut self, p0: &impl Coord, p1: &impl Coord, mut visit: F)
    where
        F: FnMut(&mut HotPixel),
    {
        let mut query_env = Envelope::from_coords(p0, p1);
        query_env.expand_by_distance(1.0 / self.scale_factor);
        let hot_pixels = &mut self.hot_pixels;
        self.index.query_with(&query_env, |node| {
            let idx = *node.data();
            visit(&mut hot_pixels[idx]);
        });
    }

    /// Appends arena indices of all hot pixels whose envelopes may intersect
    /// segment `(p0, p1)` into `result`.
    pub fn query_ids(&self, p0: &impl Coord, p1: &impl Coord, result: &mut Vec<usize>) {
        let mut query_env = Envelope::from_coords(p0, p1);
        query_env.expand_by_distance(1.0 / self.scale_factor);
        self.index.query_with(&query_env, |node| {
            result.push(*node.data());
        });
    }
}

/// Generates a deterministic Fisher-Yates permutation of `0..len` using a fixed-seed
/// splitmix64 PRNG (zero global state, 100% reproducible across runs and threads).
fn deterministic_shuffled_indices(len: usize) -> Vec<usize> {
    let mut idxs: Vec<usize> = (0..len).collect();
    if len <= 1 {
        return idxs;
    }

    let mut state: u64 = (len as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ 0x517C_C1B7_2722_0A95;
    for i in (1..len).rev() {
        state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        let j = (z as usize) % (i + 1);
        idxs.swap(i, j);
    }
    idxs
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::CoordinateXY;

    #[test]
    fn hot_pixel_rejects_non_positive_or_non_finite_scale() {
        assert!(HotPixel::new(CoordinateXY::new(0.0, 0.0), 0.0).is_err());
        assert!(HotPixel::new(CoordinateXY::new(0.0, 0.0), -1.0).is_err());
        assert!(HotPixel::new(CoordinateXY::new(0.0, 0.0), f64::NAN).is_err());
        assert!(HotPixel::new(CoordinateXY::new(0.0, 0.0), f64::INFINITY).is_err());
    }

    #[test]
    fn hot_pixel_point_half_open_boundaries() {
        let hp = HotPixel::new(CoordinateXY::new(1.0, 1.0), 1.0).unwrap();
        assert_eq!(hp.width(), 1.0);
        assert_eq!(hp.scale_factor(), 1.0);
        assert!(!hp.is_node());

        // Interior & center
        assert!(hp.intersects_point(&CoordinateXY::new(1.0, 1.0)));
        // Closed Left & Bottom edges and LL corner
        assert!(hp.intersects_point(&CoordinateXY::new(0.5, 0.5)));
        assert!(hp.intersects_point(&CoordinateXY::new(0.5, 1.0)));
        assert!(hp.intersects_point(&CoordinateXY::new(1.0, 0.5)));
        // Open Top & Right edges and UL/UR/LR corners
        assert!(!hp.intersects_point(&CoordinateXY::new(0.5, 1.5)));
        assert!(!hp.intersects_point(&CoordinateXY::new(1.5, 1.5)));
        assert!(!hp.intersects_point(&CoordinateXY::new(1.5, 0.5)));
        assert!(!hp.intersects_point(&CoordinateXY::new(1.5, 1.0)));
        assert!(!hp.intersects_point(&CoordinateXY::new(1.0, 1.5)));
        // Non-finite
        assert!(!hp.intersects_point(&CoordinateXY::new(f64::NAN, 1.0)));
    }

    #[test]
    fn hot_pixel_segment_corners_and_sides() {
        // Pixel centered at (1, 1) with scale 1 => [0.5, 1.5) x [0.5, 1.5)
        // UL=(0.5,1.5), UR=(1.5,1.5), LL=(0.5,0.5), LR=(1.5,0.5)
        let hp = HotPixel::new(CoordinateXY::new(1.0, 1.0), 1.0).unwrap();

        // Horizontal segments on Bottom (included) vs Top (excluded)
        assert!(hp.intersects(&CoordinateXY::new(0.0, 0.5), &CoordinateXY::new(2.0, 0.5)));
        assert!(!hp.intersects(&CoordinateXY::new(0.0, 1.5), &CoordinateXY::new(2.0, 1.5)));

        // Vertical segments on Left (included) vs Right (excluded)
        assert!(hp.intersects(&CoordinateXY::new(0.5, 0.0), &CoordinateXY::new(0.5, 2.0)));
        assert!(!hp.intersects(&CoordinateXY::new(1.5, 0.0), &CoordinateXY::new(1.5, 2.0)));

        // Through UL (0.5, 1.5): upward misses interior, downward enters interior
        assert!(!hp.intersects(&CoordinateXY::new(0.0, 1.0), &CoordinateXY::new(1.0, 2.0)));
        assert!(hp.intersects(&CoordinateXY::new(0.0, 2.0), &CoordinateXY::new(1.0, 1.0)));

        // Through UR (1.5, 1.5): downward misses interior, upward enters interior
        assert!(!hp.intersects(&CoordinateXY::new(1.0, 2.0), &CoordinateXY::new(2.0, 1.0)));
        assert!(hp.intersects(&CoordinateXY::new(1.0, 1.0), &CoordinateXY::new(2.0, 2.0)));

        // Through LL (0.5, 0.5): always intersects (LL is in pixel)
        assert!(hp.intersects(&CoordinateXY::new(0.0, 1.0), &CoordinateXY::new(1.0, 0.0)));
        assert!(hp.intersects(&CoordinateXY::new(0.0, 0.0), &CoordinateXY::new(1.0, 1.0)));

        // Through LR (1.5, 0.5): upward misses interior, downward enters interior
        assert!(!hp.intersects(&CoordinateXY::new(1.0, 0.0), &CoordinateXY::new(2.0, 1.0)));
        assert!(hp.intersects(&CoordinateXY::new(1.0, 1.0), &CoordinateXY::new(2.0, 0.0)));

        // Reversed direction must produce identical results
        assert!(!hp.intersects(&CoordinateXY::new(1.0, 2.0), &CoordinateXY::new(0.0, 1.0)));
        assert!(hp.intersects(&CoordinateXY::new(1.0, 1.0), &CoordinateXY::new(0.0, 2.0)));

        // Scaled hot pixel (scale = 10 => pixel width 0.1 around (1.0, 1.0) => [0.95, 1.05))
        let hp10 = HotPixel::new(CoordinateXY::new(1.0, 1.0), 10.0).unwrap();
        assert_eq!(hp10.width(), 0.1);
        assert!(hp10.intersects(&CoordinateXY::new(0.0, 1.04), &CoordinateXY::new(2.0, 1.04)));
        assert!(!hp10.intersects(&CoordinateXY::new(0.0, 1.05), &CoordinateXY::new(2.0, 1.05)));
        assert_eq!(hp10.to_string(), "HP(POINT (1 1))");
    }

    #[test]
    fn hot_pixel_index_deduplication_node_promotion_and_query_mut() {
        let pm = PrecisionModel::fixed(10.0);
        let mut index = HotPixelIndex::new(pm);
        assert!(index.is_empty());

        let idx0 = index
            .add_coord(CoordinateXYZM::new(1.04, 2.04, 5.0, 9.0))
            .unwrap();
        assert_eq!(index.len(), 1);
        let hp0 = index.get(idx0).unwrap();
        assert_eq!(hp0.coordinate().x, 1.0);
        assert_eq!(hp0.coordinate().y, 2.0);
        assert_eq!(hp0.coordinate().z, 5.0);
        assert_eq!(hp0.coordinate().m, 9.0);
        assert!(!hp0.is_node());

        // Adding another point that rounds to the same grid cell promotes to node
        let idx1 = index.add_coord(CoordinateXY::new(0.96, 2.02)).unwrap();
        assert_eq!(idx0, idx1);
        assert_eq!(index.len(), 1);
        assert!(index.get(idx0).unwrap().is_node());

        // Add sequence of points including a distinct point (5.0, 5.0)
        let seq = CoordinateSequence::from_xy(&[
            CoordinateXY::new(5.01, 5.02),
            CoordinateXY::new(10.0, 10.0),
        ]);
        index.add_sequence(&seq).unwrap();
        assert_eq!(index.len(), 3);
        let idx_five = index.find(&CoordinateXY::new(5.0, 5.0)).unwrap();
        assert!(!index.get(idx_five).unwrap().is_node());

        // Mutate via query_mut
        let mut visited = 0usize;
        index.query_mut(
            &CoordinateXY::new(4.95, 4.95),
            &CoordinateXY::new(5.05, 5.05),
            |hp| {
                visited += 1;
                hp.set_to_node();
            },
        );
        assert_eq!(visited, 1);
        assert!(index.get(idx_five).unwrap().is_node());
    }
}
