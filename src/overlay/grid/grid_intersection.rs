//! Grid-geometry intersection engine for `grid_intersection_fractions` and
//! `subdivide_by_grid` (`geos::operation::grid::GridIntersection`) matching
//! GEOS 3.15.1 (`GridIntersection.h`, `GridIntersection.cpp`).

use crate::algorithm::Area;
use crate::core::{
    CoordinateSequence, CoordinateXY, Dimension, Envelope, GeosError, GeosResult, Length,
    Orientation,
};
use crate::geom::{AreaFixer, Geometry, GeometryFactory, GeometryRef, LineString};

use crate::overlay::overlayng::coverage_union::CoverageUnion;

use super::cell::Cell;
use super::{
    fill_values, make_finite, make_infinite, BoundedGrid, FloodFill, GridExtent, InfiniteExtent,
    InfiniteGrid, Matrix, PerimeterDistance, Side,
};

const PADDED_CELL_SIZE: f64 = 1.0;
const PADDED_CELL_RELATIVE_SIZE: f64 = 1e-12;

fn get_domain(grid_extent: &Envelope, geom_extent: &Envelope) -> Envelope {
    let mut padded = *grid_extent;
    padded.expand_to_include_envelope(geom_extent);

    let xmag = padded.min_x().abs().max(padded.max_x().abs());
    let ymag = padded.min_y().abs().max(padded.max_y().abs());

    padded.expand_by(
        PADDED_CELL_SIZE.max(PADDED_CELL_RELATIVE_SIZE * xmag),
        PADDED_CELL_SIZE.max(PADDED_CELL_RELATIVE_SIZE * ymag),
    );
    padded
}

fn get_cell<'a>(
    cells: &'a mut Matrix<Option<Box<Cell>>>,
    ex: &InfiniteGrid,
    row: usize,
    col: usize,
) -> GeosResult<&'a mut Cell> {
    if row >= cells.num_rows() || col >= cells.num_cols() {
        return Err(GeosError::generic("Grid traversal left the grid."));
    }
    let slot = cells.get_mut(row, col);
    if slot.is_none() {
        *slot = Some(Box::new(Cell::from_envelope(
            ex.get_cell_envelope(row, col),
        )));
    }
    Ok(slot.as_deref_mut().expect("initialized above"))
}

fn get_subgrid_box(box_env: &Envelope, geometry_grid: &InfiniteGrid) -> GeosResult<InfiniteGrid> {
    let cropped_ring_extent = geometry_grid.extent().intersection(box_env);
    geometry_grid.shrink_to_fit(&cropped_ring_extent, true)
}

fn get_subgrid_geom(g: &Geometry, geometry_grid: &InfiniteGrid) -> GeosResult<InfiniteGrid> {
    get_subgrid_box(g.envelope_internal(), geometry_grid)
}

fn initialize_matrix_for_box(
    box_env: &Envelope,
    geom_grid: &InfiniteGrid,
    cov: &mut Matrix<f32>,
) -> GeosResult<()> {
    let subgrid = get_subgrid_box(box_env, geom_grid)?;
    if subgrid.num_rows() < geom_grid.num_rows() || subgrid.num_cols() < geom_grid.num_cols() {
        cov.fill(0.0);
    }
    Ok(())
}

fn initialize_matrix_for_geom(
    g: &Geometry,
    geom_grid: &InfiniteGrid,
    cov: &mut Matrix<f32>,
) -> GeosResult<()> {
    let subgrid = get_subgrid_geom(g, geom_grid)?;
    if subgrid.num_rows() < geom_grid.num_rows() || subgrid.num_cols() < geom_grid.num_cols() {
        cov.fill(0.0);
    }
    Ok(())
}

fn collect_areas(
    cells: &Matrix<Option<Box<Cell>>>,
    finite_ring_grid: BoundedGrid,
    g: GeometryRef<'_>,
) -> GeosResult<Matrix<f32>> {
    let rows = cells
        .num_rows()
        .checked_sub(2)
        .ok_or_else(|| GeosError::illegal_argument("Cell matrix missing padding rows"))?;
    let cols = cells
        .num_cols()
        .checked_sub(2)
        .ok_or_else(|| GeosError::illegal_argument("Cell matrix missing padding columns"))?;
    let mut areas = Matrix::try_with_value(rows, cols, fill_values::FILLABLE)?;

    let ff = FloodFill::from_ref(g, finite_ring_grid)?;

    for i in 1..=areas.num_rows() {
        for j in 1..=areas.num_cols() {
            if let Some(cell) = cells[(i, j)].as_deref() {
                if !cell.is_determined() {
                    areas[(i - 1, j - 1)] = if ff.cell_is_inside(i - 1, j - 1) {
                        fill_values::INTERIOR
                    } else {
                        fill_values::EXTERIOR
                    };
                } else {
                    areas[(i - 1, j - 1)] = cell.covered_fraction()? as f32;
                }
            }
        }
    }

    ff.flood(&mut areas)?;
    Ok(areas)
}

fn collect_lengths(cells: &Matrix<Option<Box<Cell>>>) -> GeosResult<Matrix<f32>> {
    let rows = cells
        .num_rows()
        .checked_sub(2)
        .ok_or_else(|| GeosError::illegal_argument("Cell matrix missing padding rows"))?;
    let cols = cells
        .num_cols()
        .checked_sub(2)
        .ok_or_else(|| GeosError::illegal_argument("Cell matrix missing padding columns"))?;
    let mut lengths = Matrix::try_with_value(rows, cols, fill_values::EXTERIOR)?;

    for i in 1..=lengths.num_rows() {
        for j in 1..=lengths.num_cols() {
            if let Some(cell) = cells[(i, j)].as_deref() {
                lengths[(i - 1, j - 1)] = cell.traversal_length() as f32;
            }
        }
    }

    Ok(lengths)
}

fn traverse_cells(
    cells: &mut Matrix<Option<Box<Cell>>>,
    coords: &mut Vec<CoordinateXY>,
    ring_grid: &InfiniteGrid,
    areal: bool,
    exit_on_boundary: bool,
    parentage: Option<usize>,
) -> GeosResult<()> {
    let Some(&first) = coords.first() else {
        return Ok(());
    };

    let mut pos = 0usize;
    let mut row = ring_grid.get_row(first.y)?;
    let mut col = ring_grid.get_column(first.x)?;
    let mut last_exit: Option<CoordinateXY> = None;

    while pos < coords.len() {
        let cell = get_cell(cells, ring_grid, row, col)?;

        while pos < coords.len() {
            let next_coord = last_exit.unwrap_or(coords[pos]);
            let prev_coord = if pos > 0 { Some(coords[pos - 1]) } else { None };

            cell.take(next_coord, prev_coord, exit_on_boundary, parentage)?;

            if cell.last_traversal().is_some_and(|t| t.is_exited()) {
                let exc = cell
                    .last_traversal()
                    .expect("traversal exists")
                    .exit_coordinate()?;
                if exc != next_coord {
                    last_exit = Some(exc);
                }
                break;
            } else if last_exit.is_some() {
                last_exit = None;
            } else {
                pos += 1;
            }
        }

        cell.force_exit();

        if let Some(last) = cell.last_traversal() {
            if last.is_exited() {
                if areal && !last.is_traversed() {
                    coords.extend_from_slice(last.coordinates());
                }

                match last.exit_side() {
                    Side::Top => row = row.wrapping_sub(1),
                    Side::Bottom => row += 1,
                    Side::Left => col = col.wrapping_sub(1),
                    Side::Right => col += 1,
                    Side::None => return Err(GeosError::generic("Invalid traversal")),
                }
            }
        }
    }

    Ok(())
}

fn traverse_ring(
    cells: &mut Matrix<Option<Box<Cell>>>,
    grid: &InfiniteGrid,
    ring: &LineString,
    want_ccw: bool,
    exit_on_boundary: bool,
    next_parentage: &mut usize,
) -> GeosResult<()> {
    let seq = ring.coordinates_ro();
    if seq.is_empty() {
        return Ok(());
    }

    let mut coords = Vec::with_capacity(seq.len());
    for i in 0..seq.len() {
        coords.push(seq.get_xy(i));
    }

    if want_ccw != Orientation::is_ccw(seq) {
        coords.reverse();
    }

    let parentage = *next_parentage;
    *next_parentage += 1;

    traverse_cells(
        cells,
        &mut coords,
        grid,
        true,
        exit_on_boundary,
        Some(parentage),
    )
}

fn traverse_polygons(
    cells: &mut Matrix<Option<Box<Cell>>>,
    grid: &InfiniteGrid,
    g: GeometryRef<'_>,
    exit_on_boundary: bool,
    next_parentage: &mut usize,
) -> GeosResult<()> {
    match g {
        GeometryRef::Polygon(poly) => {
            if poly.is_empty() {
                return Ok(());
            }
            traverse_ring(
                cells,
                grid,
                poly.exterior_ring().as_line_string(),
                true,
                exit_on_boundary,
                next_parentage,
            )?;
            for hole in poly.interior_rings() {
                traverse_ring(
                    cells,
                    grid,
                    hole.as_line_string(),
                    false,
                    exit_on_boundary,
                    next_parentage,
                )?;
            }
            Ok(())
        }
        GeometryRef::MultiPolygon(mp) => {
            for poly in mp.geometries() {
                traverse_polygons(
                    cells,
                    grid,
                    GeometryRef::Polygon(poly),
                    exit_on_boundary,
                    next_parentage,
                )?;
            }
            Ok(())
        }
        GeometryRef::GeometryCollection(gc) => {
            for sub in gc.geometries() {
                traverse_polygons(cells, grid, sub.as_ref(), exit_on_boundary, next_parentage)?;
            }
            Ok(())
        }
        _ => Err(GeosError::generic("Unsupported geometry type")),
    }
}

fn create_rectangle(
    factory: &GeometryFactory,
    env: &Envelope,
    mut points: Vec<CoordinateXY>,
) -> GeosResult<Geometry> {
    if points.is_empty() {
        return Ok(factory.to_geometry(env));
    }

    points.push(CoordinateXY::new(env.min_x(), env.min_y()));
    points.push(CoordinateXY::new(env.min_x(), env.max_y()));
    points.push(CoordinateXY::new(env.max_x(), env.min_y()));
    points.push(CoordinateXY::new(env.max_x(), env.max_y()));

    points.sort_unstable_by(|a, b| PerimeterDistance::cmp_on_perimeter(env, a, b));
    let first = points[0];
    points.push(first);

    let mut seq = CoordinateSequence::with_zm_capacity(points.len(), false, false);
    for c in points {
        seq.push_unique(c, false);
    }

    let ring = factory.create_linear_ring(seq)?;
    Ok(Geometry::Polygon(factory.create_polygon_shell(ring)?))
}

fn get_extra_nodes(cells: &Matrix<Option<Box<Cell>>>, i: usize, j: usize) -> Vec<CoordinateXY> {
    let mut points = Vec::new();
    if let Some(above) = cells[(i - 1, j)].as_deref() {
        above.get_edge_points(Side::Bottom, &mut points);
    }
    if let Some(below) = cells[(i + 1, j)].as_deref() {
        below.get_edge_points(Side::Top, &mut points);
    }
    if let Some(left) = cells[(i, j - 1)].as_deref() {
        left.get_edge_points(Side::Right, &mut points);
    }
    if let Some(right) = cells[(i, j + 1)].as_deref() {
        right.get_edge_points(Side::Left, &mut points);
    }
    points
}

// ============================================================================
// GridIntersection
// ============================================================================

/// Computes cell intersection fractions (for polygons) or lengths (for lines) and
/// subdivides polygonal geometries against a regular [`BoundedGrid`]
/// (`geos::operation::grid::GridIntersection`).
#[derive(Debug, Clone)]
pub struct GridIntersection {
    geometry_grid: InfiniteGrid,
    results: Matrix<f32>,
    first_geom: bool,
    areal: bool,
    next_parentage: usize,
}

impl GridIntersection {
    /// Computes the intersection of `g` with `raster_grid` into a newly allocated
    /// [`Matrix<f32>`].
    pub fn new(raster_grid: &BoundedGrid, g: &Geometry) -> GeosResult<Self> {
        let cov = Matrix::try_new(raster_grid.num_rows(), raster_grid.num_cols())?;
        Self::new_inner(raster_grid, g, cov, false)
    }

    /// Computes the intersection of `g` with `raster_grid`, writing/accumulating into `cov`.
    pub fn with_matrix(
        raster_grid: &BoundedGrid,
        g: &Geometry,
        cov: Matrix<f32>,
    ) -> GeosResult<Self> {
        if cov.num_rows() != raster_grid.num_rows() || cov.num_cols() != raster_grid.num_cols() {
            return Err(GeosError::illegal_argument(
                "Coverage matrix dimensions must match grid dimensions",
            ));
        }
        Self::new_inner(raster_grid, g, cov, true)
    }

    fn new_inner(
        raster_grid: &BoundedGrid,
        g: &Geometry,
        cov: Matrix<f32>,
        has_external_cov: bool,
    ) -> GeosResult<Self> {
        if g.dimension() == Dimension::P {
            return Err(GeosError::illegal_argument("Unsupported geometry type."));
        }

        let domain = get_domain(raster_grid.extent(), g.envelope_internal());
        let geometry_grid = make_infinite(raster_grid, domain)?;

        let mut this = Self {
            geometry_grid,
            results: cov,
            first_geom: true,
            areal: false,
            next_parentage: 1,
        };

        if !this.geometry_grid.is_empty() {
            if has_external_cov {
                initialize_matrix_for_geom(g, &this.geometry_grid, &mut this.results)?;
            }
            this.process(g.as_ref())?;
        }

        Ok(this)
    }

    /// Computes the intersection of rectangular `box_env` with `raster_grid` into a
    /// newly allocated [`Matrix<f32>`].
    pub fn from_envelope(raster_grid: &BoundedGrid, box_env: &Envelope) -> GeosResult<Self> {
        let cov = Matrix::try_new(raster_grid.num_rows(), raster_grid.num_cols())?;
        Self::from_envelope_inner(raster_grid, box_env, cov, false)
    }

    /// Computes the intersection of rectangular `box_env` with `raster_grid`,
    /// writing/accumulating into `cov`.
    pub fn from_envelope_with_matrix(
        raster_grid: &BoundedGrid,
        box_env: &Envelope,
        cov: Matrix<f32>,
    ) -> GeosResult<Self> {
        if cov.num_rows() != raster_grid.num_rows() || cov.num_cols() != raster_grid.num_cols() {
            return Err(GeosError::illegal_argument(
                "Coverage matrix dimensions must match grid dimensions",
            ));
        }
        Self::from_envelope_inner(raster_grid, box_env, cov, true)
    }

    fn from_envelope_inner(
        raster_grid: &BoundedGrid,
        box_env: &Envelope,
        cov: Matrix<f32>,
        has_external_cov: bool,
    ) -> GeosResult<Self> {
        let domain = get_domain(raster_grid.extent(), box_env);
        let geometry_grid = make_infinite(raster_grid, domain)?;

        let mut this = Self {
            geometry_grid,
            results: cov,
            first_geom: true,
            areal: false,
            next_parentage: 1,
        };

        if !this.geometry_grid.is_empty() {
            if has_external_cov {
                initialize_matrix_for_box(box_env, &this.geometry_grid, &mut this.results)?;
            }
            this.process_rectangular_ring(box_env, true)?;
        }

        Ok(this)
    }

    /// Returns a reference to the computed intersection matrix.
    #[inline]
    pub fn results(&self) -> &Matrix<f32> {
        &self.results
    }

    /// Consumes `self` and returns the computed intersection matrix.
    #[inline]
    pub fn into_results(self) -> Matrix<f32> {
        self.results
    }

    /// Computes cell coverage fractions (for polygonal inputs) or intersection lengths
    /// (for linear inputs) across `grid` (`GridIntersection::getIntersectionFractions`).
    pub fn get_intersection_fractions(grid: &BoundedGrid, g: &Geometry) -> GeosResult<Matrix<f32>> {
        Ok(Self::new(grid, g)?.into_results())
    }

    /// Computes cell coverage fractions for rectangular `box_env` across `grid`.
    pub fn get_intersection_fractions_envelope(
        grid: &BoundedGrid,
        box_env: &Envelope,
    ) -> GeosResult<Matrix<f32>> {
        Ok(Self::from_envelope(grid, box_env)?.into_results())
    }

    /// Determines the minimal sub-envelope of `raster_extent` intersecting any component
    /// of `g` (`GridIntersection::processingRegion`).
    pub fn processing_region(raster_extent: &Envelope, g: &Geometry) -> Envelope {
        let mut ret = Envelope::NULL;
        let ngeoms = g.num_geometries();
        for i in 0..ngeoms {
            if ret == *raster_extent {
                return ret;
            }
            if let Some(sub) = g.geometry_n(i) {
                let isect = raster_extent.intersection(sub.envelope_internal());
                if ret.is_null() {
                    ret = isect;
                } else if !ret.contains(&isect) {
                    ret.expand_to_include_envelope(&isect);
                }
            }
        }
        ret
    }

    /// Partitions a polygonal geometry `g` by `grid`, returning a `GeometryCollection`
    /// forming a properly noded polygonal coverage (`GridIntersection::subdividePolygon`).
    pub fn subdivide_polygon(
        grid: &BoundedGrid,
        g: &Geometry,
        include_exterior: bool,
    ) -> GeosResult<Geometry> {
        Self::subdivide_polygon_with_fixer(grid, g, include_exterior, None)
    }

    /// Variant of [`Self::subdivide_polygon`] accepting an optional [`AreaFixer`]
    /// callback (e.g., `GeometryFixer::fix` from `geos-ops`).
    pub fn subdivide_polygon_with_fixer(
        grid: &BoundedGrid,
        g: &Geometry,
        include_exterior: bool,
        mut area_fixer: Option<AreaFixer<'_>>,
    ) -> GeosResult<Geometry> {
        if g.has_curved_types() {
            return Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            ));
        }

        let factory = g.factory();
        let cropped_grid =
            grid.shrink_to_fit(&grid.extent().intersection(g.envelope_internal()), false)?;

        let grid_extent = get_domain(cropped_grid.extent(), g.envelope_internal());
        let cell_grid = make_infinite(&cropped_grid, grid_extent)?;

        let mut cells: Matrix<Option<Box<Cell>>> =
            Matrix::try_new(cell_grid.num_rows(), cell_grid.num_cols())?;

        let mut next_parentage = 1usize;
        traverse_polygons(
            &mut cells,
            &cell_grid,
            g.as_ref(),
            true,
            &mut next_parentage,
        )?;

        let areas = collect_areas(&cells, cropped_grid, g.as_ref())?;

        let mut geoms: Vec<Geometry> = Vec::new();
        let mut edge_geoms: Vec<Geometry> = Vec::new();

        let num_rows = cells.num_rows();
        let num_cols = cells.num_cols();

        for i in 0..num_rows {
            let row_edge = i == 0 || i == num_rows - 1;
            for j in 0..num_cols {
                let col_edge = j == 0 || j == num_cols - 1;
                let edge = row_edge || col_edge;

                if let Some(cell) = cells[(i, j)].as_deref() {
                    if cell.is_determined() {
                        if edge {
                            if include_exterior {
                                let fixer_reborrow =
                                    area_fixer.as_mut().map(|f| &mut **f as AreaFixer<'_>);
                                let poly =
                                    cell.covered_polygons_with_fixer(&factory, fixer_reborrow)?;
                                edge_geoms.push(poly);
                            }
                        } else if areas[(i - 1, j - 1)] != fill_values::EXTERIOR {
                            let fixer_reborrow =
                                area_fixer.as_mut().map(|f| &mut **f as AreaFixer<'_>);
                            let poly =
                                cell.covered_polygons_with_fixer(&factory, fixer_reborrow)?;
                            geoms.push(poly);
                        }
                        continue;
                    }
                }

                if !edge && areas[(i - 1, j - 1)] == fill_values::INTERIOR {
                    let env = cell_grid.get_cell_envelope(i, j);
                    let points = get_extra_nodes(&cells, i, j);
                    geoms.push(create_rectangle(&factory, &env, points)?);
                }
            }
        }

        if !edge_geoms.is_empty() {
            let edge_coll: Geometry = factory.create_geometry_collection(edge_geoms).into();
            geoms.push(CoverageUnion::geom_union(&edge_coll)?);
        }

        Ok(Geometry::GeometryCollection(
            factory.create_geometry_collection(geoms),
        ))
    }

    fn set_areal(&mut self, areal: bool) -> GeosResult<()> {
        if self.first_geom {
            self.first_geom = false;
            self.areal = areal;
            Ok(())
        } else if self.areal != areal {
            Err(GeosError::generic("Mixed-type geometries not supported."))
        } else {
            Ok(())
        }
    }

    fn process(&mut self, g: GeometryRef<'_>) -> GeosResult<()> {
        match g {
            GeometryRef::Polygon(poly) => {
                self.set_areal(true)?;
                if poly.is_empty() {
                    return Ok(());
                }
                self.process_line(poly.exterior_ring().as_line_string(), true)?;
                for hole in poly.interior_rings() {
                    self.process_line(hole.as_line_string(), false)?;
                }
                Ok(())
            }
            GeometryRef::LineString(ls) => {
                self.set_areal(false)?;
                self.process_line(ls, true)
            }
            GeometryRef::LinearRing(lr) => {
                self.set_areal(false)?;
                self.process_line(lr.as_line_string(), true)
            }
            GeometryRef::MultiLineString(mls) => {
                for ls in mls.geometries() {
                    self.process(GeometryRef::LineString(ls))?;
                }
                Ok(())
            }
            GeometryRef::MultiPolygon(mp) => {
                for poly in mp.geometries() {
                    self.process(GeometryRef::Polygon(poly))?;
                }
                Ok(())
            }
            GeometryRef::GeometryCollection(gc) => {
                for sub in gc.geometries() {
                    self.process(sub.as_ref())?;
                }
                Ok(())
            }
            _ => Err(GeosError::illegal_argument("Unsupported geometry type.")),
        }
    }

    fn process_rectangular_ring(
        &mut self,
        box_env: &Envelope,
        exterior_ring: bool,
    ) -> GeosResult<()> {
        if !box_env.intersects(self.geometry_grid.extent()) {
            return Ok(());
        }

        let ring_grid = get_subgrid_box(box_env, &self.geometry_grid)?;
        if ring_grid.is_empty() {
            return Ok(());
        }

        let row_min = ring_grid.get_row(box_env.max_y())?;
        let row_max = ring_grid.get_row(box_env.min_y())?;
        let col_min = ring_grid.get_column(box_env.min_x())?;
        let col_max = ring_grid.get_column(box_env.max_x())?;

        let num_rows = ring_grid.num_rows();
        let num_cols = ring_grid.num_cols();
        let mut areas = Matrix::try_new(num_rows - 2, num_cols - 2)?;

        // Upper-left
        if row_min > 0 && col_min > 0 {
            let ul = ring_grid.get_cell_envelope(row_min, col_min);
            areas[(row_min - 1, col_min - 1)] =
                (ul.intersection(box_env).area() / ul.area()) as f32;
        }

        // Upper-right
        if row_min > 0 && col_max < num_cols - 1 {
            let ur = ring_grid.get_cell_envelope(row_min, col_max);
            areas[(row_min - 1, col_max - 1)] =
                (ur.intersection(box_env).area() / ur.area()) as f32;
        }

        // Lower-left
        if row_max < num_rows - 1 && col_min > 0 {
            let ll = ring_grid.get_cell_envelope(row_max, col_min);
            areas[(row_max - 1, col_min - 1)] =
                (ll.intersection(box_env).area() / ll.area()) as f32;
        }

        // Lower-right
        if row_max < num_rows - 1 && col_max < num_cols - 1 {
            let lr = ring_grid.get_cell_envelope(row_max, col_max);
            areas[(row_max - 1, col_max - 1)] =
                (lr.intersection(box_env).area() / lr.area()) as f32;
        }

        // Left
        if col_min > 0 && row_min + 1 < row_max {
            let left = ring_grid.get_cell_envelope(row_min + 1, col_min);
            let frac = (left.intersection(box_env).area() / left.area()) as f32;
            for row in (row_min + 1)..row_max {
                areas[(row - 1, col_min - 1)] = frac;
            }
        }

        // Right
        if col_max < num_cols - 1 && row_min + 1 < row_max {
            let right = ring_grid.get_cell_envelope(row_min + 1, col_max);
            let frac = (right.intersection(box_env).area() / right.area()) as f32;
            for row in (row_min + 1)..row_max {
                areas[(row - 1, col_max - 1)] = frac;
            }
        }

        // Top
        if row_min > 0 && col_min + 1 < col_max {
            let top = ring_grid.get_cell_envelope(row_min, col_min + 1);
            let frac = (top.intersection(box_env).area() / top.area()) as f32;
            for col in (col_min + 1)..col_max {
                areas[(row_min - 1, col - 1)] = frac;
            }
        }

        // Bottom
        if row_max < num_rows - 1 && col_min + 1 < col_max {
            let bottom = ring_grid.get_cell_envelope(row_max, col_min + 1);
            let frac = (bottom.intersection(box_env).area() / bottom.area()) as f32;
            for col in (col_min + 1)..col_max {
                areas[(row_max - 1, col - 1)] = frac;
            }
        }

        // Interior
        for row in (row_min + 1)..row_max {
            for col in (col_min + 1)..col_max {
                areas[(row - 1, col - 1)] = 1.0f32;
            }
        }

        let i0 = ring_grid.get_row_offset(&self.geometry_grid);
        let j0 = ring_grid.get_col_offset(&self.geometry_grid);
        self.add_ring_results(i0, j0, &areas, exterior_ring);
        Ok(())
    }

    fn process_line(&mut self, ls: &LineString, exterior_ring: bool) -> GeosResult<()> {
        let geom_box = *ls.envelope_internal();
        let intersection = geom_box.intersection(self.geometry_grid.extent());
        if intersection.area() == 0.0 {
            return Ok(());
        }

        let coords = ls.coordinates_ro();

        if self.areal {
            if coords.len() < 4 {
                return Ok(());
            }
            if coords.len() == 5 && Area::of_ring(coords) == geom_box.area() {
                return self.process_rectangular_ring(&geom_box, exterior_ring);
            }
        }

        let ring_grid = get_subgrid_box(&geom_box, &self.geometry_grid)?;
        if ring_grid.is_empty() {
            return Ok(());
        }
        let rows = ring_grid.num_rows();
        let cols = ring_grid.num_cols();

        // Short-circuit for small geometries contained within a single interior grid cell
        if rows == (1 + 2 * InfiniteExtent::PADDING)
            && cols == (1 + 2 * InfiniteExtent::PADDING)
            && ring_grid.get_cell_envelope(1, 1).contains(&geom_box)
        {
            let i0 = ring_grid.get_row_offset(&self.geometry_grid);
            let j0 = ring_grid.get_col_offset(&self.geometry_grid);

            if self.areal {
                let ring_area =
                    (Area::of_ring(coords) / ring_grid.get_cell_envelope(1, 1).area()) as f32;
                if exterior_ring {
                    self.results.increment(i0, j0, ring_area);
                } else {
                    self.results.increment(i0, j0, -ring_area);
                }
            } else {
                self.results
                    .increment(i0, j0, Length::of_line(coords) as f32);
            }
            return Ok(());
        }

        let mut coords_vec = Vec::with_capacity(coords.len());
        for i in 0..coords.len() {
            coords_vec.push(coords.get_xy(i));
        }

        if self.areal && !Orientation::is_ccw(coords) {
            coords_vec.reverse();
        }

        let mut cells: Matrix<Option<Box<Cell>>> = Matrix::try_new(rows, cols)?;
        let parentage = self.next_parentage;
        self.next_parentage += 1;

        traverse_cells(
            &mut cells,
            &mut coords_vec,
            &ring_grid,
            self.areal,
            false,
            Some(parentage),
        )?;

        let areas = if self.areal {
            collect_areas(&cells, make_finite(&ring_grid), GeometryRef::LineString(ls))?
        } else {
            collect_lengths(&cells)?
        };

        let i0 = ring_grid.get_row_offset(&self.geometry_grid);
        let j0 = ring_grid.get_col_offset(&self.geometry_grid);
        self.add_ring_results(i0, j0, &areas, exterior_ring || !self.areal);
        Ok(())
    }

    fn add_ring_results(&mut self, i0: usize, j0: usize, areas: &Matrix<f32>, exterior_ring: bool) {
        let factor = if exterior_ring { 1.0f32 } else { -1.0f32 };
        for i in 0..areas.num_rows() {
            for j in 0..areas.num_cols() {
                self.results
                    .increment(i0 + i, j0 + j, factor * areas[(i, j)]);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::constants::MATH_PI;
    use crate::geom::GeometryTypeId;
    use crate::valid::IsValidOp;

    fn poly_from_coords(gf: &GeometryFactory, pts: &[(f64, f64)]) -> Geometry {
        let coords: Vec<CoordinateXY> = pts.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&coords))
            .unwrap()
            .into()
    }

    fn make_circle_poly(gf: &GeometryFactory, cx: f64, cy: f64, r: f64, n: usize) -> Geometry {
        let mut coords = Vec::with_capacity(n + 1);
        for i in 0..n {
            let theta = 2.0 * MATH_PI * (i as f64) / (n as f64);
            coords.push(CoordinateXY::new(
                cx + r * theta.cos(),
                cy + r * theta.sin(),
            ));
        }
        coords.push(coords[0]);
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&coords))
            .unwrap()
            .into()
    }

    #[test]
    fn grid_intersection_fractions_polygon_with_hole_and_linestring() {
        let gf = GeometryFactory::new();
        let grid = BoundedGrid::new(Envelope::from_xy(0.0, 4.0, 0.0, 4.0), 1.0, 1.0).unwrap();

        // Diagonal triangle covering bottom-right half of [0..4]^2 (total area = 8)
        let tri = poly_from_coords(&gf, &[(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 0.0)]);
        let fracs = GridIntersection::get_intersection_fractions(&grid, &tri).unwrap();
        assert_eq!(fracs.num_rows(), 4);
        assert_eq!(fracs.num_cols(), 4);
        let sum: f64 = fracs.data().iter().map(|&v| v as f64).sum();
        assert!((sum - 8.0).abs() < 1e-5, "sum={sum}");
        // Diagonal cells (row 0, col 3), (1, 2), (2, 1), (3, 0) should each be 0.5
        for k in 0..4 {
            assert!((fracs[(k, 3 - k)] - 0.5).abs() < 1e-6);
        }
        // Bottom-right cell (row 3, col 3) is 1.0; top-left cell (row 0, col 0) is 0.0
        assert!((fracs[(3, 3)] - 1.0).abs() < 1e-6);
        assert!((fracs[(0, 0)] - 0.0).abs() < 1e-6);

        // Polygon with hole: [0.5..3.5]^2 minus [1.5..2.5]^2 => total area = 9 - 1 = 8
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.5, 0.5),
                CoordinateXY::new(3.5, 0.5),
                CoordinateXY::new(3.5, 3.5),
                CoordinateXY::new(0.5, 3.5),
                CoordinateXY::new(0.5, 0.5),
            ]))
            .unwrap();
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.5, 1.5),
                CoordinateXY::new(2.5, 1.5),
                CoordinateXY::new(2.5, 2.5),
                CoordinateXY::new(1.5, 2.5),
                CoordinateXY::new(1.5, 1.5),
            ]))
            .unwrap();
        let donut: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();
        let donut_fracs = GridIntersection::get_intersection_fractions(&grid, &donut).unwrap();
        let donut_sum: f64 = donut_fracs.data().iter().map(|&v| v as f64).sum();
        assert!((donut_sum - 8.0).abs() < 1e-5, "donut_sum={donut_sum}");
        // Four central cells each have 1.0 - 0.25 = 0.75
        assert!((donut_fracs[(1, 1)] - 0.75).abs() < 1e-6);
        assert!((donut_fracs[(1, 2)] - 0.75).abs() < 1e-6);
        assert!((donut_fracs[(2, 1)] - 0.75).abs() < 1e-6);
        assert!((donut_fracs[(2, 2)] - 0.75).abs() < 1e-6);

        // Diagonal LineString across the 4x4 grid: total length = sqrt(32)
        let line: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(4.0, 4.0),
            ]))
            .unwrap()
            .into();
        let line_lens = GridIntersection::get_intersection_fractions(&grid, &line).unwrap();
        let len_sum: f64 = line_lens.data().iter().map(|&v| v as f64).sum();
        assert!(
            (len_sum - 32.0_f64.sqrt()).abs() < 1e-5,
            "len_sum={len_sum}"
        );

        // Rectangular envelope overload
        let env_fracs = GridIntersection::get_intersection_fractions_envelope(
            &grid,
            &Envelope::from_xy(0.5, 2.5, 0.5, 2.5),
        )
        .unwrap();
        let env_sum: f64 = env_fracs.data().iter().map(|&v| v as f64).sum();
        assert!((env_sum - 4.0).abs() < 1e-5);

        // Point and mixed-dimension GeometryCollection are rejected cleanly
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(1.0, 1.0)).into();
        assert!(GridIntersection::get_intersection_fractions(&grid, &pt).is_err());
        let mixed: Geometry = gf.create_geometry_collection(vec![tri, line]).into();
        assert!(GridIntersection::get_intersection_fractions(&grid, &mixed).is_err());
    }

    #[test]
    fn subdivide_polygon_interior_exterior_coverage_noding_and_holes() {
        let gf = GeometryFactory::new();
        let grid = BoundedGrid::new(Envelope::from_xy(0.0, 10.0, 0.0, 10.0), 2.5, 2.5).unwrap();

        // Circle extending slightly outside the grid on the right (center (7,5), r=5)
        let circle = make_circle_poly(&gf, 7.0, 5.0, 5.0, 64);

        // include_exterior = false: clips to grid and forms valid noded coverage
        let sub_in = GridIntersection::subdivide_polygon(&grid, &circle, false).unwrap();
        assert_eq!(
            sub_in.geometry_type_id(),
            GeometryTypeId::GeometryCollection
        );
        assert!(sub_in.num_geometries() > 1);
        for i in 0..sub_in.num_geometries() {
            let part = sub_in.geometry_n(i).unwrap();
            assert!(IsValidOp::new(part).is_valid().unwrap());
        }
        // CoverageUnion must succeed without error, proving the subdivided pieces are properly noded
        let merged_in = CoverageUnion::geom_union(&sub_in).unwrap();
        assert!((merged_in.area() - sub_in.area()).abs() < 1e-7);

        // include_exterior = true: preserves total area of original circle!
        let sub_all = GridIntersection::subdivide_polygon(&grid, &circle, true).unwrap();
        assert!((sub_all.area() - circle.area()).abs() < 1e-6);
        let merged_all = CoverageUnion::geom_union(&sub_all).unwrap();
        assert!((merged_all.area() - circle.area()).abs() < 1e-6);

        // Polygon with hole spanning multiple cells (including interior full cell & hole inside cell)
        let shell = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(9.0, 1.0),
                CoordinateXY::new(9.0, 9.0),
                CoordinateXY::new(1.0, 9.0),
                CoordinateXY::new(1.0, 1.0),
            ]))
            .unwrap();
        let hole = gf
            .create_linear_ring(CoordinateSequence::from_xy(&[
                CoordinateXY::new(3.0, 3.0),
                CoordinateXY::new(7.0, 3.0),
                CoordinateXY::new(7.0, 7.0),
                CoordinateXY::new(3.0, 7.0),
                CoordinateXY::new(3.0, 3.0),
            ]))
            .unwrap();
        let donut: Geometry = gf.create_polygon(shell, vec![hole]).unwrap().into();
        let sub_donut = GridIntersection::subdivide_polygon(&grid, &donut, false).unwrap();
        assert!((sub_donut.area() - donut.area()).abs() < 1e-8);
        let merged_donut = CoverageUnion::geom_union(&sub_donut).unwrap();
        assert!((merged_donut.area() - 48.0).abs() < 1e-8);

        // Polygon completely disjoint from grid
        let far = poly_from_coords(
            &gf,
            &[
                (20.0, 20.0),
                (25.0, 20.0),
                (25.0, 25.0),
                (20.0, 25.0),
                (20.0, 20.0),
            ],
        );
        let sub_far_no_ext = GridIntersection::subdivide_polygon(&grid, &far, false).unwrap();
        assert!(sub_far_no_ext.is_empty());
        let sub_far_ext = GridIntersection::subdivide_polygon(&grid, &far, true).unwrap();
        assert!((sub_far_ext.area() - 25.0).abs() < 1e-8);

        // Empty polygon
        let empty_poly: Geometry = gf.create_empty_polygon(false, false).into();
        let sub_empty = GridIntersection::subdivide_polygon(&grid, &empty_poly, true).unwrap();
        assert!(sub_empty.is_empty());
    }

    #[test]
    fn grid_400_cell_scaling_and_multithreaded_determinism() {
        let gf = GeometryFactory::new();
        let grid = BoundedGrid::new(Envelope::from_xy(0.0, 20.0, 0.0, 20.0), 1.0, 1.0).unwrap();
        assert_eq!(grid.size(), 400);

        let circle = make_circle_poly(&gf, 10.0, 10.0, 8.75, 128);

        let run = || {
            let fracs = GridIntersection::get_intersection_fractions(&grid, &circle).unwrap();
            let sub = GridIntersection::subdivide_polygon(&grid, &circle, false).unwrap();
            let frac_sum: f64 = fracs.data().iter().map(|&v| v as f64).sum();
            (fracs.into_vec(), sub.num_geometries(), sub.area(), frac_sum)
        };

        let baseline = run();
        assert!((baseline.2 - circle.area()).abs() < 1e-6);
        assert!((baseline.3 - circle.area()).abs() < 1e-3);

        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }

    #[test]
    fn grid_intersection_handles_empty_axis_grids_without_panic() {
        let gf = GeometryFactory::new();
        let poly = poly_from_coords(
            &gf,
            &[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)],
        );

        // Positive-area extent with width / dx < 0.5 => num_cols == 0, num_rows == 10
        let thin_x = BoundedGrid::new(Envelope::from_xy(0.0, 0.2, 0.0, 10.0), 1.0, 1.0).unwrap();
        let fracs = GridIntersection::get_intersection_fractions(&thin_x, &poly).unwrap();
        assert!(fracs.is_empty());
        assert_eq!(fracs.num_rows(), 10);
        assert_eq!(fracs.num_cols(), 0);

        let env_fracs = GridIntersection::get_intersection_fractions_envelope(
            &thin_x,
            &Envelope::from_xy(0.0, 1.0, 0.0, 1.0),
        )
        .unwrap();
        assert!(env_fracs.is_empty());

        let sub_no_ext = GridIntersection::subdivide_polygon(&thin_x, &poly, false).unwrap();
        assert!(sub_no_ext.is_empty());
        let sub_ext = GridIntersection::subdivide_polygon(&thin_x, &poly, true).unwrap();
        assert!((sub_ext.area() - 1.0).abs() < 1e-8);

        // Completely empty grid
        let empty = BoundedGrid::make_empty();
        let empty_fracs = GridIntersection::get_intersection_fractions(&empty, &poly).unwrap();
        assert!(empty_fracs.is_empty());
    }
}
