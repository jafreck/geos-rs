//! Discrete Fréchet distance (`geos::algorithm::distance::DiscreteFrechetDistance`)
//! matching GEOS 3.15.1 (`include/geos/algorithm/distance/DiscreteFrechetDistance.h` and
//! `src/algorithm/distance/DiscreteFrechetDistance.cpp`).

use std::collections::HashMap;

use crate::core::util::{ensure_no_curved_types, round};
use crate::core::{
    CoordinateSequence, CoordinateSequenceFilter, CoordinateXY, GeosError, GeosResult,
};
use crate::geom::{Geometry, GeometryRef};

use crate::algorithm::distance::point_pair::PointPairDistance;

/// Canonical bit key for looking up a non-NaN distance in `HashMap`, normalizing `-0.0` to `+0.0`.
#[inline]
fn dist_key(d: f64) -> u64 {
    if d == 0.0 {
        0.0f64.to_bits()
    } else {
        d.to_bits()
    }
}

/// Abstract 2D matrix storage interface used by [`DiscreteFrechetDistance`]
/// (`DiscreteFrechetDistance::MatrixStorage`).
pub trait MatrixStorage {
    /// Returns the number of rows.
    fn num_rows(&self) -> usize;

    /// Returns the number of columns.
    fn num_cols(&self) -> usize;

    /// Returns the default value for unset cells.
    fn default_value(&self) -> f64;

    /// Gets the matrix value at `(i, j)`.
    fn get(&self, i: usize, j: usize) -> f64;

    /// Sets the matrix value at `(i, j)`.
    fn set(&mut self, i: usize, j: usize, value: f64);

    /// Returns `true` if `(i, j)` has a value set distinct from the default.
    fn is_value_set(&self, i: usize, j: usize) -> bool;
}

/// Dense rectangular matrix storage (`DiscreteFrechetDistance::RectMatrix`).
#[derive(Debug, Clone)]
pub struct RectMatrix {
    num_rows: usize,
    num_cols: usize,
    default_value: f64,
    matrix: Vec<f64>,
}

impl RectMatrix {
    /// Creates a dense `num_rows x num_cols` matrix filled with `default_value`.
    pub fn new(num_rows: usize, num_cols: usize, default_value: f64) -> Self {
        Self {
            num_rows,
            num_cols,
            default_value,
            matrix: vec![default_value; num_rows * num_cols],
        }
    }
}

impl MatrixStorage for RectMatrix {
    #[inline]
    fn num_rows(&self) -> usize {
        self.num_rows
    }

    #[inline]
    fn num_cols(&self) -> usize {
        self.num_cols
    }

    #[inline]
    fn default_value(&self) -> f64 {
        self.default_value
    }

    #[inline]
    fn get(&self, i: usize, j: usize) -> f64 {
        self.matrix[i * self.num_cols + j]
    }

    #[inline]
    fn set(&mut self, i: usize, j: usize, value: f64) {
        self.matrix[i * self.num_cols + j] = value;
    }

    #[inline]
    fn is_value_set(&self, i: usize, j: usize) -> bool {
        self.get(i, j) != self.default_value
    }
}

/// Compressed Sparse Row (CSR) matrix storage (`DiscreteFrechetDistance::CsrMatrix`).
#[derive(Debug, Clone)]
pub struct CsrMatrix {
    num_rows: usize,
    num_cols: usize,
    default_value: f64,
    v: Vec<f64>,
    ri: Vec<usize>,
    ci: Vec<usize>,
}

impl CsrMatrix {
    /// Creates a CSR matrix with explicit initial `expected_values` capacity.
    pub fn with_expected(
        num_rows: usize,
        num_cols: usize,
        default_value: f64,
        expected_values: usize,
    ) -> Self {
        let cap = expected_values.max(1);
        Self {
            num_rows,
            num_cols,
            default_value,
            v: vec![0.0; cap],
            ri: vec![0; num_rows + 1],
            ci: vec![0; cap],
        }
    }

    /// Creates a CSR matrix using GEOS's heuristic initial capacity.
    pub fn new(num_rows: usize, num_cols: usize, default_value: f64) -> Self {
        let expected = Self::expected_values_heuristic(num_rows, num_cols);
        Self::with_expected(num_rows, num_cols, default_value, expected)
    }

    /// Heuristic estimate of non-default entries (`max(num_rows, num_cols)^2 / 10`).
    #[inline]
    pub fn expected_values_heuristic(num_rows: usize, num_cols: usize) -> usize {
        let max = num_rows.max(num_cols);
        max.saturating_mul(max) / 10
    }

    #[inline]
    fn index_of(&self, i: usize, j: usize) -> Result<usize, usize> {
        let c_low = self.ri[i];
        let c_high = self.ri[i + 1];
        if c_high <= c_low {
            return Err(c_low);
        }
        match self.ci[c_low..c_high].binary_search(&j) {
            Ok(rel) => Ok(c_low + rel),
            Err(rel) => Err(c_low + rel),
        }
    }

    fn ensure_capacity(&mut self, required: usize) {
        if required <= self.v.len() {
            return;
        }
        let increment = self.num_rows.max(self.num_cols).max(1);
        let new_len = (self.v.len() + increment).max(required);
        self.v.resize(new_len, 0.0);
        self.ci.resize(new_len, 0);
    }
}

impl MatrixStorage for CsrMatrix {
    #[inline]
    fn num_rows(&self) -> usize {
        self.num_rows
    }

    #[inline]
    fn num_cols(&self) -> usize {
        self.num_cols
    }

    #[inline]
    fn default_value(&self) -> f64 {
        self.default_value
    }

    fn get(&self, i: usize, j: usize) -> f64 {
        match self.index_of(i, j) {
            Ok(idx) => self.v[idx],
            Err(_) => self.default_value,
        }
    }

    fn set(&mut self, i: usize, j: usize, value: f64) {
        match self.index_of(i, j) {
            Ok(idx) => {
                self.v[idx] = value;
            }
            Err(insert_pos) => {
                let new_count = self.ri[self.num_rows] + 1;
                self.ensure_capacity(new_count);

                for row in &mut self.ri[(i + 1)..=self.num_rows] {
                    *row += 1;
                }

                for ii in (insert_pos + 1..new_count).rev() {
                    self.ci[ii] = self.ci[ii - 1];
                    self.v[ii] = self.v[ii - 1];
                }

                self.ci[insert_pos] = j;
                self.v[insert_pos] = value;
            }
        }
    }

    #[inline]
    fn is_value_set(&self, i: usize, j: usize) -> bool {
        self.index_of(i, j).is_ok()
    }
}

/// Hash-map backed sparse matrix storage (`DiscreteFrechetDistance::HashMapMatrix`).
#[derive(Debug, Clone)]
pub struct HashMapMatrix {
    num_rows: usize,
    num_cols: usize,
    default_value: f64,
    matrix: HashMap<(usize, usize), f64>,
}

impl HashMapMatrix {
    /// Creates an empty sparse hash-map matrix.
    pub fn new(num_rows: usize, num_cols: usize, default_value: f64) -> Self {
        Self {
            num_rows,
            num_cols,
            default_value,
            matrix: HashMap::new(),
        }
    }
}

impl MatrixStorage for HashMapMatrix {
    #[inline]
    fn num_rows(&self) -> usize {
        self.num_rows
    }

    #[inline]
    fn num_cols(&self) -> usize {
        self.num_cols
    }

    #[inline]
    fn default_value(&self) -> f64 {
        self.default_value
    }

    #[inline]
    fn get(&self, i: usize, j: usize) -> f64 {
        self.matrix
            .get(&(i, j))
            .copied()
            .unwrap_or(self.default_value)
    }

    #[inline]
    fn set(&mut self, i: usize, j: usize, value: f64) {
        self.matrix.insert((i, j), value);
    }

    #[inline]
    fn is_value_set(&self, i: usize, j: usize) -> bool {
        self.matrix.contains_key(&(i, j))
    }
}

/// Computes the Discrete Fréchet Distance between two geometries using the
/// Devogele-Esnault-Etienne (2016) diagonal-pruned algorithm matching GEOS 3.15.1
/// (`geos::algorithm::distance::DiscreteFrechetDistance`).
#[derive(Debug, Clone)]
pub struct DiscreteFrechetDistance<'a> {
    g0: GeometryRef<'a>,
    g1: GeometryRef<'a>,
    pt_dist: Option<PointPairDistance>,
    densify_fraction: Option<f64>,
}

type DistanceToPairMap = HashMap<u64, [usize; 2]>;

impl<'a> DiscreteFrechetDistance<'a> {
    /// Creates a new `DiscreteFrechetDistance` instance for `g0` and `g1`.
    #[inline]
    pub fn new(g0: &'a Geometry, g1: &'a Geometry) -> Self {
        Self::from_refs(g0.as_ref(), g1.as_ref())
    }

    /// Creates a new `DiscreteFrechetDistance` instance from borrowed [`GeometryRef`]s.
    #[inline]
    pub fn from_refs(g0: GeometryRef<'a>, g1: GeometryRef<'a>) -> Self {
        Self {
            g0,
            g1,
            pt_dist: None,
            densify_fraction: None,
        }
    }

    /// Computes the Discrete Fréchet Distance between `geom0` and `geom1`.
    pub fn distance_between(geom0: &Geometry, geom1: &Geometry) -> GeosResult<f64> {
        let mut dfd = DiscreteFrechetDistance::new(geom0, geom1);
        dfd.distance()
    }

    /// Computes the Discrete Fréchet Distance between `geom0` and `geom1` with edge
    /// densification fraction `densify_frac` in `(0.001, 1.0]`.
    pub fn distance_between_densify(
        geom0: &Geometry,
        geom1: &Geometry,
        densify_frac: f64,
    ) -> GeosResult<f64> {
        let mut dfd = DiscreteFrechetDistance::new(geom0, geom1);
        dfd.set_densify_fraction(densify_frac)?;
        dfd.distance()
    }

    /// Sets the fraction by which to densify edges (`(0.001, 1.0]`).
    ///
    /// Returns [`GeosError::IllegalArgument`] if `d_frac` is `NaN`, `<= 0.001`, or `> 1.0`.
    pub fn set_densify_fraction(&mut self, d_frac: f64) -> GeosResult<()> {
        if d_frac.is_nan() || d_frac > 1.0 || d_frac <= 0.001 {
            return Err(GeosError::illegal_argument(
                "Fraction is not in range (0.001 - 1.0]",
            ));
        }
        self.densify_fraction = Some(d_frac);
        Ok(())
    }

    /// Computes (or recomputes) and returns the Discrete Fréchet Distance.
    pub fn distance(&mut self) -> GeosResult<f64> {
        if self.g0.is_empty() || self.g1.is_empty() {
            return Err(GeosError::illegal_argument(
                "DiscreteFrechetDistance called with empty inputs.",
            ));
        }

        ensure_no_curved_types(self.g0.has_curved_types())?;
        ensure_no_curved_types(self.g1.has_curved_types())?;

        let (coords0, coords1) = match self.densify_fraction {
            None => (self.g0.coordinates(), self.g1.coordinates()),
            Some(frac) => (
                Self::get_densified_coordinates(self.g0, frac),
                Self::get_densified_coordinates(self.g1, frac),
            ),
        };

        let mut distances = Self::create_matrix_storage(coords0.len(), coords1.len());
        let diagonal = Self::bresenham_diagonal(coords0.len(), coords1.len());
        let mut distance_to_pair: DistanceToPairMap = HashMap::new();

        Self::compute_coordinate_distances(
            &coords0,
            &coords1,
            &diagonal,
            distances.as_mut(),
            &mut distance_to_pair,
        );
        let pair = Self::compute_frechet(
            &coords0,
            &coords1,
            &diagonal,
            distances.as_mut(),
            &distance_to_pair,
        )?;
        let d = pair.distance();
        self.pt_dist = Some(pair);
        Ok(d)
    }

    /// Returns the pair of coordinates at which the Discrete Fréchet Distance is attained,
    /// computing it lazily if not yet computed.
    pub fn coordinates(&mut self) -> GeosResult<[CoordinateXY; 2]> {
        if self.pt_dist.is_none() {
            self.distance()?;
        }
        Ok(*self
            .pt_dist
            .as_ref()
            .expect("distance() initializes pt_dist")
            .coordinates())
    }

    fn create_matrix_storage(rows: usize, cols: usize) -> Box<dyn MatrixStorage> {
        let max_dim = rows.max(cols);
        if max_dim < 1024 {
            Box::new(RectMatrix::new(rows, cols, f64::INFINITY))
        } else {
            Box::new(HashMapMatrix::new(rows, cols, f64::INFINITY))
        }
    }

    fn compute_frechet(
        coords0: &CoordinateSequence,
        coords1: &CoordinateSequence,
        diagonal: &[usize],
        distances: &mut dyn MatrixStorage,
        distance_to_pair: &DistanceToPairMap,
    ) -> GeosResult<PointPairDistance> {
        let mut d = 0;
        while d < diagonal.len() {
            let i0 = diagonal[d];
            let j0 = diagonal[d + 1];

            for i in i0..coords0.len() {
                if distances.is_value_set(i, j0) {
                    let dist = Self::get_min_distance_at_corner(distances, i, j0);
                    if dist > distances.get(i, j0) {
                        distances.set(i, j0, dist);
                    }
                } else {
                    break;
                }
            }

            for j in (j0 + 1)..coords1.len() {
                if distances.is_value_set(i0, j) {
                    let dist = Self::get_min_distance_at_corner(distances, i0, j);
                    if dist > distances.get(i0, j) {
                        distances.set(i0, j, dist);
                    }
                } else {
                    break;
                }
            }

            d += 2;
        }

        let distance = distances.get(coords0.len() - 1, coords1.len() - 1);
        if distance.is_nan() {
            return Err(GeosError::illegal_state(
                "Pair of points not recorded for computed distance",
            ));
        }
        let Some(&index) = distance_to_pair.get(&dist_key(distance)) else {
            return Err(GeosError::illegal_state(
                "Pair of points not recorded for computed distance",
            ));
        };

        let c0 = coords0.get_xy(index[0]);
        let c1 = coords1.get_xy(index[1]);
        let mut result = PointPairDistance::new();
        result.initialize_with_distance_squared(c0, c1, distance * distance);
        Ok(result)
    }

    fn get_min_distance_at_corner(matrix: &dyn MatrixStorage, i: usize, j: usize) -> f64 {
        if i > 0 && j > 0 {
            let d0 = matrix.get(i - 1, j - 1);
            let d1 = matrix.get(i - 1, j);
            let d2 = matrix.get(i, j - 1);
            return d0.min(d1).min(d2);
        }
        if i == 0 && j == 0 {
            return matrix.get(0, 0);
        }
        if i == 0 {
            return matrix.get(0, j - 1);
        }
        matrix.get(i - 1, 0)
    }

    fn compute_coordinate_distances(
        coords0: &CoordinateSequence,
        coords1: &CoordinateSequence,
        diagonal: &[usize],
        distances: &mut dyn MatrixStorage,
        distance_to_pair: &mut DistanceToPairMap,
    ) {
        let num_diag = diagonal.len();
        let mut max_dist_on_diag = 0.0_f64;
        let mut imin = 0usize;
        let mut jmin = 0usize;
        let num_coords0 = coords0.len();
        let num_coords1 = coords1.len();

        // First compute all distances along the Bresenham diagonal and track maximum.
        let mut k = 0;
        while k < num_diag {
            let i0 = diagonal[k];
            let j0 = diagonal[k + 1];
            let diag_dist = coords0.get_xy(i0).distance(&coords1.get_xy(j0));
            if diag_dist > max_dist_on_diag {
                max_dist_on_diag = diag_dist;
            }
            distances.set(i0, j0, diag_dist);
            if !diag_dist.is_nan() {
                distance_to_pair
                    .entry(dist_key(diag_dist))
                    .or_insert([i0, j0]);
            }
            k += 2;
        }

        // Check for distances shorter than max_dist_on_diag outward from the diagonal.
        let limit = num_diag.saturating_sub(2);
        let mut k = 0;
        while k < limit {
            let i0 = diagonal[k];
            let j0 = diagonal[k + 1];

            let coord0 = coords0.get_xy(i0);
            let coord1 = coords1.get_xy(j0);

            let mut i = i0 + 1;
            while i < num_coords0 {
                if !distances.is_value_set(i, j0) {
                    let dist = coords0.get_xy(i).distance(&coord1);
                    if dist < max_dist_on_diag || i < imin {
                        distances.set(i, j0, dist);
                        if !dist.is_nan() {
                            distance_to_pair.entry(dist_key(dist)).or_insert([i, j0]);
                        }
                    } else {
                        break;
                    }
                } else {
                    break;
                }
                i += 1;
            }
            imin = i;

            let mut j = j0 + 1;
            while j < num_coords1 {
                if !distances.is_value_set(i0, j) {
                    let dist = coord0.distance(&coords1.get_xy(j));
                    if dist < max_dist_on_diag || j < jmin {
                        distances.set(i0, j, dist);
                        if !dist.is_nan() {
                            distance_to_pair.entry(dist_key(dist)).or_insert([i0, j]);
                        }
                    } else {
                        break;
                    }
                } else {
                    break;
                }
                j += 1;
            }
            jmin = j;

            k += 2;
        }
    }

    fn bresenham_diagonal(num_cols: usize, num_rows: usize) -> Vec<usize> {
        let dim = num_cols.max(num_rows);
        let mut diag_xy = Vec::with_capacity(2 * dim);

        let dx = num_cols as i64 - 1;
        let dy = num_rows as i64 - 1;

        if num_cols > num_rows {
            let mut y = 0usize;
            let mut err = 2 * dy - dx;
            for x in 0..num_cols {
                diag_xy.push(x);
                diag_xy.push(y);
                if err > 0 {
                    y += 1;
                    err -= 2 * dx;
                }
                err += 2 * dy;
            }
        } else {
            let mut x = 0usize;
            let mut err = 2 * dx - dy;
            for y in 0..num_rows {
                diag_xy.push(x);
                diag_xy.push(y);
                if err > 0 {
                    x += 1;
                    err -= 2 * dy;
                }
                err += 2 * dx;
            }
        }

        diag_xy
    }

    fn get_densified_coordinates(geom: GeometryRef<'_>, densify_frac: f64) -> CoordinateSequence {
        let mut coords = CoordinateSequence::xy(0);
        let mut filter = DensifiedCoordinatesFilter {
            num_sub_segs: round(1.0 / densify_frac) as u32,
            coords: &mut coords,
        };
        geom.apply_sequence_ro(&mut filter);
        coords
    }
}

struct DensifiedCoordinatesFilter<'a> {
    num_sub_segs: u32,
    coords: &'a mut CoordinateSequence,
}

impl CoordinateSequenceFilter for DensifiedCoordinatesFilter<'_> {
    fn filter_ro(&mut self, seq: &CoordinateSequence, index: usize) {
        if index == 0 {
            if seq.len() == 1 {
                self.coords.push(seq.get_xy(0));
            }
            return;
        }

        let p0 = seq.get_xy(index - 1);
        let p1 = seq.get_xy(index);

        let denom = f64::from(self.num_sub_segs);
        let dx = (p1.x - p0.x) / denom;
        let dy = (p1.y - p0.y) / denom;

        for i in 0..self.num_sub_segs {
            self.coords
                .push_xy(p0.x + f64::from(i) * dx, p0.y + f64::from(i) * dy);
        }

        if index == seq.len() - 1 {
            self.coords.push(p1);
        }
    }

    #[inline]
    fn is_done(&self) -> bool {
        false
    }

    #[inline]
    fn is_geometry_changed(&self) -> bool {
        false
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::GeometryFactory;

    #[test]
    fn frechet_direction_sensitivity_and_densify() {
        let gf = GeometryFactory::new();

        // Forward and reversed lines have Hausdorff 0 but Fréchet 100
        let fwd: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(100.0, 0.0),
            ]))
            .unwrap()
            .into();
        let rev: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(100.0, 0.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();

        assert!((DiscreteFrechetDistance::distance_between(&fwd, &fwd).unwrap()).abs() < 1e-12);
        assert!(
            (DiscreteFrechetDistance::distance_between(&fwd, &rev).unwrap() - 100.0).abs() < 1e-12
        );

        // Two offset polylines with densification
        let a: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(50.0, 200.0),
                CoordinateXY::new(100.0, 0.0),
                CoordinateXY::new(200.0, 100.0),
                CoordinateXY::new(300.0, 50.0),
            ]))
            .unwrap()
            .into();
        let b: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 100.0),
                CoordinateXY::new(50.0, 50.0),
                CoordinateXY::new(100.0, 100.0),
                CoordinateXY::new(200.0, 0.0),
                CoordinateXY::new(300.0, 50.0),
            ]))
            .unwrap()
            .into();
        let mut dfd = DiscreteFrechetDistance::new(&a, &b);
        let d = dfd.distance().unwrap();
        let expected_d = 50.0_f64.hypot(100.0); // simultaneous diagonal step (0,1)->(1,2)
        assert!((d - expected_d).abs() < 1e-12);
        let coords = dfd.coordinates().unwrap();
        assert!((coords[0].distance(&coords[1]) - d).abs() < 1e-12);

        let d_dense = DiscreteFrechetDistance::distance_between_densify(&a, &b, 0.1).unwrap();
        assert!(d_dense > 0.0 && d_dense <= d + 1e-9);

        // Verify parity against O(n*m) exact DP across square and rectangular polylines
        let brute_force_frechet = |c0: &[CoordinateXY], c1: &[CoordinateXY]| -> f64 {
            let n = c0.len();
            let m = c1.len();
            let mut dp = vec![vec![0.0_f64; m]; n];
            for i in 0..n {
                for j in 0..m {
                    let dist = c0[i].distance(&c1[j]);
                    dp[i][j] = match (i, j) {
                        (0, 0) => dist,
                        (0, j) => dist.max(dp[0][j - 1]),
                        (i, 0) => dist.max(dp[i - 1][0]),
                        (i, j) => dist.max(dp[i - 1][j - 1].min(dp[i - 1][j]).min(dp[i][j - 1])),
                    };
                }
            }
            dp[n - 1][m - 1]
        };

        let a_xy: Vec<CoordinateXY> = (0..a.coordinates().len())
            .map(|i| a.coordinates().get_xy(i))
            .collect();
        let b_xy: Vec<CoordinateXY> = (0..b.coordinates().len())
            .map(|i| b.coordinates().get_xy(i))
            .collect();
        assert!((d - brute_force_frechet(&a_xy, &b_xy)).abs() < 1e-12);

        let p_a = vec![
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(2.0, 5.0),
            CoordinateXY::new(4.0, -3.0),
            CoordinateXY::new(7.0, 1.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(12.0, 4.0),
            CoordinateXY::new(15.0, 2.0),
        ];
        let p_b = vec![
            CoordinateXY::new(0.0, 1.0),
            CoordinateXY::new(5.0, 2.0),
            CoordinateXY::new(11.0, -1.0),
            CoordinateXY::new(15.0, 3.0),
        ];
        let ga: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&p_a))
            .unwrap()
            .into();
        let gb: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&p_b))
            .unwrap()
            .into();
        let expected_ab = brute_force_frechet(&p_a, &p_b);
        assert!(
            (DiscreteFrechetDistance::distance_between(&ga, &gb).unwrap() - expected_ab).abs()
                < 1e-12
        );
        assert!(
            (DiscreteFrechetDistance::distance_between(&gb, &ga).unwrap() - expected_ab).abs()
                < 1e-12
        );
    }

    #[test]
    fn frechet_errors_points_and_sparse_matrix_implementations() {
        let gf = GeometryFactory::new();
        let p0: Geometry = gf.create_point_xy(CoordinateXY::new(0.0, 0.0)).into();
        let p1: Geometry = gf.create_point_xy(CoordinateXY::new(3.0, 4.0)).into();
        let empty: Geometry = gf.create_empty_point(false, false).into();

        assert!((DiscreteFrechetDistance::distance_between(&p0, &p1).unwrap() - 5.0).abs() < 1e-12);
        assert!(
            (DiscreteFrechetDistance::distance_between_densify(&p0, &p1, 0.5).unwrap() - 5.0).abs()
                < 1e-12
        );
        assert!(DiscreteFrechetDistance::distance_between(&p0, &empty).is_err());
        assert!(DiscreteFrechetDistance::distance_between_densify(&p0, &p1, 0.001).is_err());
        assert!(DiscreteFrechetDistance::distance_between_densify(&p0, &p1, 1.1).is_err());
        assert!(DiscreteFrechetDistance::distance_between_densify(&p0, &p1, f64::NAN).is_err());

        // Exercise CsrMatrix and HashMapMatrix directly
        let mut csr = CsrMatrix::with_expected(4, 4, f64::INFINITY, 1);
        assert!(!csr.is_value_set(1, 2));
        assert_eq!(csr.get(1, 2), f64::INFINITY);
        csr.set(2, 3, 7.5);
        csr.set(0, 1, 2.5);
        csr.set(2, 1, 4.0);
        csr.set(2, 3, 9.0);
        assert!(csr.is_value_set(2, 3));
        assert_eq!(csr.get(2, 3), 9.0);
        assert_eq!(csr.get(2, 1), 4.0);
        assert_eq!(csr.get(0, 1), 2.5);
        assert!(!csr.is_value_set(1, 1));

        let mut hm = HashMapMatrix::new(4, 4, f64::INFINITY);
        assert!(!hm.is_value_set(0, 0));
        hm.set(0, 0, 1.25);
        assert!(hm.is_value_set(0, 0));
        assert_eq!(hm.get(0, 0), 1.25);
    }

    #[test]
    fn frechet_large_curves_use_sparse_storage() {
        let gf = GeometryFactory::new();
        let n = 1100;
        let pts0: Vec<CoordinateXY> = (0..n).map(|i| CoordinateXY::new(i as f64, 0.0)).collect();
        let pts1: Vec<CoordinateXY> = (0..n).map(|i| CoordinateXY::new(i as f64, 2.0)).collect();
        let l0: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&pts0))
            .unwrap()
            .into();
        let l1: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&pts1))
            .unwrap()
            .into();
        let d = DiscreteFrechetDistance::distance_between(&l0, &l1).unwrap();
        assert!((d - 2.0).abs() < 1e-12);
    }
}
