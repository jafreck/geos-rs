//! Grid-based Z elevation interpolation model for OverlayNG
//! (`include/geos/operation/overlayng/ElevationModel.h`,
//! `src/operation/overlayng/ElevationModel.cpp`).

use crate::core::constants::DOUBLE_NOT_A_NUMBER;
use crate::core::{CoordinateSequence, CoordinateSequenceFilter, Envelope};
use crate::geom::Geometry;

#[derive(Debug, Clone, Copy)]
struct ElevationCell {
    num_z: usize,
    sum_z: f64,
    avg_z: f64,
}

impl Default for ElevationCell {
    #[inline]
    fn default() -> Self {
        Self {
            num_z: 0,
            sum_z: 0.0,
            avg_z: DOUBLE_NOT_A_NUMBER,
        }
    }
}

impl ElevationCell {
    #[inline]
    const fn is_null(&self) -> bool {
        self.num_z == 0
    }

    #[inline]
    fn add(&mut self, z: f64) {
        self.num_z += 1;
        self.sum_z += z;
    }

    #[inline]
    fn compute(&mut self) {
        self.avg_z = DOUBLE_NOT_A_NUMBER;
        if self.num_z > 0 {
            self.avg_z = self.sum_z / (self.num_z as f64);
        }
    }

    #[inline]
    const fn z(&self) -> f64 {
        self.avg_z
    }
}

/// A simple NxM grid elevation model used to populate missing (`NaN`) Z ordinates
/// in OverlayNG results (`geos::operation::overlayng::ElevationModel`).
///
/// The model divides the input extent into an `num_cell_x x num_cell_y` grid (default 3x3).
/// Each cell stores the arithmetic mean of Z ordinates of input vertices falling inside it;
/// empty cells fall back to the global mean across populated cells. If no finite Z values
/// are present in the input geometries, [`Self::populate_z`] is a no-op.
#[derive(Debug, Clone)]
pub struct ElevationModel {
    extent: Envelope,
    num_cell_x: usize,
    num_cell_y: usize,
    cell_size_x: f64,
    cell_size_y: f64,
    cells: Vec<ElevationCell>,
    is_initialized: bool,
    has_z_value: bool,
    average_z: f64,
}

impl ElevationModel {
    /// Default grid dimension along each axis (`3`).
    pub const DEFAULT_CELL_NUM: usize = 3;

    /// Creates an `ElevationModel` covering `geom1` and optional `geom2`
    /// (`ElevationModel::create`).
    pub fn create(geom1: &Geometry, geom2: Option<&Geometry>) -> Self {
        let mut extent = Envelope::NULL;
        if !geom1.is_empty() {
            extent.expand_to_include_envelope(geom1.envelope_internal());
        }
        if let Some(g2) = geom2 {
            if !g2.is_empty() {
                extent.expand_to_include_envelope(g2.envelope_internal());
            }
        }
        let mut model = Self::new(extent, Self::DEFAULT_CELL_NUM, Self::DEFAULT_CELL_NUM);
        if !geom1.is_empty() {
            model.add_geometry(geom1);
        }
        if let Some(g2) = geom2 {
            if !g2.is_empty() {
                model.add_geometry(g2);
            }
        }
        model
    }

    /// Creates an `ElevationModel` from two geometries (`ElevationModel::create(g1, g2)`).
    #[inline]
    pub fn create_pair(geom1: &Geometry, geom2: &Geometry) -> Self {
        Self::create(geom1, Some(geom2))
    }

    /// Creates an `ElevationModel` from a single geometry (`ElevationModel::create(g1)`).
    #[inline]
    pub fn create_single(geom1: &Geometry) -> Self {
        Self::create(geom1, None)
    }

    /// Constructs an empty `ElevationModel` over `extent` with `num_cell_x x num_cell_y` cells.
    pub fn new(extent: Envelope, num_cell_x: usize, num_cell_y: usize) -> Self {
        let mut nx = num_cell_x.max(1);
        let mut ny = num_cell_y.max(1);
        let cell_size_x = extent.width() / (nx as f64);
        let cell_size_y = extent.height() / (ny as f64);
        if cell_size_x <= 0.0 || cell_size_x.is_nan() {
            nx = 1;
        }
        if cell_size_y <= 0.0 || cell_size_y.is_nan() {
            ny = 1;
        }
        Self {
            extent,
            num_cell_x: nx,
            num_cell_y: ny,
            cell_size_x,
            cell_size_y,
            cells: vec![ElevationCell::default(); nx * ny],
            is_initialized: false,
            has_z_value: false,
            average_z: DOUBLE_NOT_A_NUMBER,
        }
    }

    /// Returns `true` if at least one non-`NaN` Z ordinate has been added to the model.
    #[inline]
    pub const fn has_z(&self) -> bool {
        self.has_z_value
    }

    /// Adds all Z coordinates from `geom` into the model (`ElevationModel::add(const Geometry&)`).
    pub fn add_geometry(&mut self, geom: &Geometry) {
        struct AddFilter<'a> {
            model: &'a mut ElevationModel,
            has_z: bool,
        }

        impl CoordinateSequenceFilter for AddFilter<'_> {
            fn filter_ro(&mut self, seq: &CoordinateSequence, i: usize) {
                if !seq.has_z() {
                    self.has_z = false;
                    return;
                }
                let c = seq.get_xyz(i);
                self.model.add_xyz(c.x, c.y, c.z);
            }

            fn is_done(&self) -> bool {
                !self.has_z
            }

            fn is_geometry_changed(&self) -> bool {
                false
            }
        }

        let mut filter = AddFilter {
            model: self,
            has_z: true,
        };
        geom.apply_sequence_ro(&mut filter);
    }

    /// Adds a single `(x, y, z)` sample to the model (ignoring `NaN` Z values).
    pub fn add_xyz(&mut self, x: f64, y: f64, z: f64) {
        if z.is_nan() {
            return;
        }
        self.has_z_value = true;
        self.is_initialized = false;
        let offset = self.cell_offset_for(x, y);
        self.cells[offset].add(z);
    }

    fn init(&mut self) {
        self.is_initialized = true;
        let mut num_cells = 0usize;
        let mut sum_z = 0.0;

        for cell in &mut self.cells {
            if !cell.is_null() {
                cell.compute();
                num_cells += 1;
                sum_z += cell.z();
            }
        }

        self.average_z = DOUBLE_NOT_A_NUMBER;
        if num_cells > 0 {
            self.average_z = sum_z / (num_cells as f64);
        }
    }

    /// Returns the model Z value at `(x, y)` (nearest grid cell, falling back to
    /// the global average Z, or `NaN` if the model has no Z values).
    pub fn get_z(&mut self, x: f64, y: f64) -> f64 {
        if !self.is_initialized {
            self.init();
        }
        let offset = self.cell_offset_for(x, y);
        let cell = &self.cells[offset];
        if cell.is_null() {
            self.average_z
        } else {
            cell.z()
        }
    }

    /// Populates any missing (`NaN` or absent) Z ordinates in `geom` using this model
    /// (`ElevationModel::populateZ`).
    ///
    /// Mirrors C++ GEOS `ElevationModel::populateZ` with `GEOS_COORDSEQ_PADZ`: if the model
    /// has Z values, every visited `CoordinateSequence` (including 2D/XYM and empty atomic
    /// sequences) is promoted to include Z and any missing (`NaN`) Z ordinate is interpolated.
    /// If the model has no Z values, no action is taken.
    pub fn populate_z(&mut self, geom: &mut Geometry) {
        if !self.has_z_value {
            return;
        }
        if !self.is_initialized {
            self.init();
        }

        geom.visit_sequences_mut(&mut |seq: &mut CoordinateSequence| {
            if !seq.has_z() {
                seq.set_zm(true, seq.has_m());
            }
            for i in 0..seq.len() {
                if seq.get_z(i).is_nan() {
                    let xy = seq.get_xy(i);
                    let z = self.get_z(xy.x, xy.y);
                    seq.set_z(i, z);
                }
            }
        });
    }

    #[inline]
    fn cell_offset(&self, ix: usize, iy: usize) -> usize {
        self.num_cell_x * iy + ix
    }

    #[inline]
    fn cell_offset_for(&self, x: f64, y: f64) -> usize {
        let ix = if self.num_cell_x > 1 {
            let raw = ((x - self.extent.min_x()) / self.cell_size_x) as isize;
            raw.clamp(0, (self.num_cell_x - 1) as isize) as usize
        } else {
            0
        };
        let iy = if self.num_cell_y > 1 {
            let raw = ((y - self.extent.min_y()) / self.cell_size_y) as isize;
            raw.clamp(0, (self.num_cell_y - 1) as isize) as usize
        } else {
            0
        };
        self.cell_offset(ix, iy)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{Coordinate, CoordinateXY, CoordinateXYZM};
    use crate::geom::GeometryFactory;

    #[test]
    fn elevation_model_grid_and_populate_z() {
        let gf = GeometryFactory::new();
        let line_z: Geometry = gf
            .create_line_string(CoordinateSequence::from_xyz(&[
                Coordinate::new_xyz(0.0, 0.0, 10.0),
                Coordinate::new_xyz(0.5, 0.5, 20.0),
                Coordinate::new_xyz(9.0, 9.0, 100.0),
            ]))
            .unwrap()
            .into();

        let mut model = ElevationModel::create_single(&line_z);
        assert!(model.has_z());
        // Bottom-left cell (0..3, 0..3) averages 10 and 20 => 15.0
        assert!((model.get_z(1.0, 1.0) - 15.0).abs() < 1e-12);
        // Top-right cell (6..9, 6..9) has 100.0
        assert!((model.get_z(8.5, 8.5) - 100.0).abs() < 1e-12);
        // Empty center cell (3..6, 3..6) falls back to average of populated cells: (15 + 100)/2 = 57.5
        assert!((model.get_z(4.5, 4.5) - 57.5).abs() < 1e-12);
        // Clamping outside extent uses nearest border cell
        assert!((model.get_z(-50.0, -50.0) - 15.0).abs() < 1e-12);
        assert!((model.get_z(50.0, 50.0) - 100.0).abs() < 1e-12);

        // populate_z fills only NaN Z ordinates, preserving existing Z and M
        let mut target: Geometry = gf
            .create_line_string(CoordinateSequence::from_xyzm(&[
                CoordinateXYZM::new(1.0, 1.0, f64::NAN, 7.0),
                CoordinateXYZM::new(4.5, 4.5, 42.0, 8.0),
                CoordinateXYZM::new(8.5, 8.5, f64::NAN, 9.0),
            ]))
            .unwrap()
            .into();
        model.populate_z(&mut target);
        let seq = target.coordinates();
        assert!((seq.get_z(0) - 15.0).abs() < 1e-12);
        assert!((seq.get_z(1) - 42.0).abs() < 1e-12);
        assert!((seq.get_z(2) - 100.0).abs() < 1e-12);
        assert_eq!(seq.get_m(0), 7.0);
        assert_eq!(seq.get_m(2), 9.0);
    }

    #[test]
    fn elevation_model_2d_input_is_noop() {
        let gf = GeometryFactory::new();
        let line_2d: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
            ]))
            .unwrap()
            .into();
        let mut model = ElevationModel::create_single(&line_2d);
        assert!(!model.has_z());
        assert!(model.get_z(5.0, 5.0).is_nan());

        let mut target = line_2d.clone();
        model.populate_z(&mut target);
        assert!(!target.has_z());
    }

    #[test]
    fn elevation_model_promotes_2d_and_empty_atomic_geometries_to_z() {
        let gf = GeometryFactory::new();
        let line_z: Geometry = gf
            .create_line_string(CoordinateSequence::from_xyz(&[
                Coordinate::new_xyz(0.0, 0.0, 10.0),
                Coordinate::new_xyz(10.0, 10.0, 10.0),
            ]))
            .unwrap()
            .into();
        let mut model = ElevationModel::create_single(&line_z);

        // Non-empty 2D polygon promoted to 3D Z with interpolated Z = 10
        let mut poly_2d: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(2.0, 2.0),
                CoordinateXY::new(2.0, 8.0),
                CoordinateXY::new(8.0, 8.0),
                CoordinateXY::new(8.0, 2.0),
                CoordinateXY::new(2.0, 2.0),
            ]))
            .unwrap()
            .into();
        model.populate_z(&mut poly_2d);
        assert!(poly_2d.has_z());
        let seq = poly_2d.coordinates();
        for i in 0..seq.len() {
            assert!((seq.get_z(i) - 10.0).abs() < 1e-12);
        }

        // Empty 2D linestring promoted to LINESTRING Z EMPTY (matching C++ GEOS issue-geos-990)
        let mut empty_line: Geometry = gf.create_line_string_with_dim(2).unwrap().into();
        assert!(!empty_line.has_z());
        model.populate_z(&mut empty_line);
        assert!(empty_line.has_z());
        assert!(empty_line.is_empty());
    }
}
