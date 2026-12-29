//! Minimum enclosing geometries matching GEOS 3.15.1:
//! - [`MinimumBoundingCircle`] (`MinimumBoundingCircle.h/.cpp`)
//! - [`MinimumDiameter`] (`MinimumDiameter.h/.cpp`)
//! - [`MinimumAreaRectangle`] (`MinimumAreaRectangle.h/.cpp`)

use crate::core::constants::{DOUBLE_INFINITY, DOUBLE_MAX, DOUBLE_NEG_INFINITY, NO_COORD_INDEX};
use crate::core::{
    Angle, Coordinate, CoordinateSequence, CoordinateXY, GeosError, GeosResult, LineSegment,
    Rectangle, Triangle,
};
use crate::geom::{Geometry, GeometryFactory, LineString, Polygon};

use crate::algorithm::convex_hull::ConvexHull;

// ============================================================================
// MinimumBoundingCircle
// ============================================================================

/// Computes the Minimum Bounding Circle (MBC) of a [`Geometry`]
/// (`geos::algorithm::MinimumBoundingCircle`).
///
/// The MBC is the smallest circle that contains all vertices of the input geometry,
/// defined by 0, 1, 2, or 3 extremal points lying on the convex hull.
#[derive(Debug)]
pub struct MinimumBoundingCircle<'a> {
    input: &'a Geometry,
    extremal_pts: Vec<CoordinateXY>,
    centre: CoordinateXY,
    radius: f64,
    computed: bool,
}

impl<'a> MinimumBoundingCircle<'a> {
    /// Default number of segments per quadrant used when approximating the circle polygon
    /// (matching GEOS `BufferParameters::DEFAULT_QUADRANT_SEGMENTS = 8`).
    const DEFAULT_QUADRANT_SEGMENTS: usize = 8;

    /// Creates a new `MinimumBoundingCircle` computer for `geom`.
    #[inline]
    pub const fn new(geom: &'a Geometry) -> Self {
        Self {
            input: geom,
            extremal_pts: Vec::new(),
            centre: CoordinateXY::NULL,
            radius: 0.0,
            computed: false,
        }
    }

    /// Returns a [`Geometry`] representing the Minimum Bounding Circle:
    /// - Empty input -> empty `Polygon`
    /// - Single unique point (`radius == 0.0`) -> `Point`
    /// - Otherwise -> 32-segment CW `Polygon` approximating the circle (matching GEOS
    ///   `centrePoint->buffer(radius)` with default 8 quadrant segments).
    pub fn get_circle(&mut self) -> GeosResult<Geometry> {
        self.compute()?;
        let factory = self.input.factory();
        if self.centre.is_null() {
            return Ok(factory.create_empty_polygon(false, false).into());
        }
        if self.radius == 0.0 {
            return Ok(factory.create_point_xy(self.centre).into());
        }
        Ok(Self::create_circle_polygon(&factory, self.centre, self.radius)?.into())
    }

    /// Returns a geometry representing the line between the two farthest extremal points
    /// (`MinimumBoundingCircle::getMaximumDiameter`).
    ///
    /// - Empty input -> empty `LineString`
    /// - 1 extremal point -> `Point`
    /// - 2 or 3 extremal points -> 2-vertex `LineString`
    pub fn get_maximum_diameter(&mut self) -> GeosResult<Geometry> {
        self.compute()?;
        let factory = self.input.factory();
        match self.extremal_pts.len() {
            0 => Ok(factory.create_empty_line_string(false, false).into()),
            1 => Ok(factory.create_point_xy(self.centre).into()),
            2 => {
                let mut cs = CoordinateSequence::with_zm_init(
                    2,
                    self.input.has_z(),
                    self.input.has_m(),
                    false,
                );
                cs.set_at(0, self.extremal_pts[0]);
                cs.set_at(1, self.extremal_pts[1]);
                Ok(factory.create_line_string(cs)?.into())
            }
            _ => {
                let [a, b] = Self::farthest_points(&self.extremal_pts);
                let mut cs = CoordinateSequence::with_zm_init(
                    2,
                    self.input.has_z(),
                    self.input.has_m(),
                    false,
                );
                cs.set_at(0, a);
                cs.set_at(1, b);
                Ok(factory.create_line_string(cs)?.into())
            }
        }
    }

    /// Returns a geometry representing the diameter of the computed Minimum Bounding Circle
    /// (`MinimumBoundingCircle::getDiameter`).
    pub fn get_diameter(&mut self) -> GeosResult<Geometry> {
        self.compute()?;
        let factory = self.input.factory();
        match self.extremal_pts.len() {
            0 => Ok(factory.create_empty_line_string(false, false).into()),
            1 => Ok(factory.create_point_xy(self.centre).into()),
            _ => {
                let mut cs = CoordinateSequence::with_zm_init(
                    2,
                    self.input.has_z(),
                    self.input.has_m(),
                    false,
                );
                cs.set_at(0, self.extremal_pts[0]);
                cs.set_at(1, self.extremal_pts[1]);
                Ok(factory.create_line_string(cs)?.into())
            }
        }
    }

    /// Returns the 0, 1, 2, or 3 extremal points defining the Minimum Bounding Circle.
    pub fn get_extremal_points(&mut self) -> GeosResult<&[CoordinateXY]> {
        self.compute()?;
        Ok(&self.extremal_pts)
    }

    /// Returns the centre point of the Minimum Bounding Circle, or `None` if input is empty.
    pub fn get_centre(&mut self) -> GeosResult<Option<CoordinateXY>> {
        self.compute()?;
        if self.centre.is_null() {
            Ok(None)
        } else {
            Ok(Some(self.centre))
        }
    }

    /// Returns the radius of the Minimum Bounding Circle (`0.0` if empty or single point).
    pub fn get_radius(&mut self) -> GeosResult<f64> {
        self.compute()?;
        Ok(self.radius)
    }

    // ------------------------------------------------------------------------
    // Internal MBC algorithm
    // ------------------------------------------------------------------------

    fn compute(&mut self) -> GeosResult<()> {
        if self.computed {
            return Ok(());
        }
        self.compute_circle_points()?;
        self.compute_centre()?;
        if !self.centre.is_null() {
            self.radius = self.centre.distance(&self.extremal_pts[0]);
        }
        self.computed = true;
        Ok(())
    }

    fn compute_centre(&mut self) -> GeosResult<()> {
        match self.extremal_pts.len() {
            0 => self.centre = CoordinateXY::NULL,
            1 => self.centre = self.extremal_pts[0],
            2 => {
                let x_avg = (self.extremal_pts[0].x + self.extremal_pts[1].x) / 2.0;
                let y_avg = (self.extremal_pts[0].y + self.extremal_pts[1].y) / 2.0;
                self.centre = CoordinateXY::new(x_avg, y_avg);
            }
            3 => {
                self.centre = Triangle::circumcentre_of(
                    &self.extremal_pts[0],
                    &self.extremal_pts[1],
                    &self.extremal_pts[2],
                );
            }
            _ => {
                return Err(GeosError::generic(
                    "Logic failure in MinimumBoundingCircle algorithm!",
                ));
            }
        }
        Ok(())
    }

    fn compute_circle_points(&mut self) -> GeosResult<()> {
        if self.input.is_empty() {
            return Ok(());
        }
        if self.input.num_points() == 1 {
            if let Some(c) = self.input.coordinate() {
                self.extremal_pts.push(c);
            }
            return Ok(());
        }

        // Reduce problem to convex hull vertices (eliminating duplicate & interior points)
        let convex_hull = ConvexHull::compute(self.input)?;
        let mut pts = convex_hull.coordinates().to_vec_xy();

        // Strip duplicate closing vertex if present
        if pts.len() >= 2 && pts.first().unwrap().equals_2d(pts.last().unwrap()) {
            pts.pop();
        }

        // Trivial case: fewer than 3 unique hull vertices
        if pts.len() <= 2 {
            self.extremal_pts = pts;
            return Ok(());
        }

        // Find point P with minimum Y ordinate
        let mut p = Self::lowest_point(&pts);

        // Find point Q minimizing the angle PQ makes with the X axis
        let mut q = Self::point_with_min_angle_with_x(&pts, &p);

        // Iterate at most pts.len() times to locate the defining pair or acute triplet
        for _ in 0..pts.len() {
            let r = Self::point_with_min_angle_with_segment(&pts, &p, &q);

            // If PRQ is obtuse, MBC is determined by diameter PQ
            if Angle::is_obtuse(&p, &r, &q) {
                self.extremal_pts.push(p);
                self.extremal_pts.push(q);
                return Ok(());
            }
            // If RPQ is obtuse, replace P with R and iterate
            if Angle::is_obtuse(&r, &p, &q) {
                p = r;
                continue;
            }
            // If RQP is obtuse, replace Q with R and iterate
            if Angle::is_obtuse(&r, &q, &p) {
                q = r;
                continue;
            }
            // All angles are acute (or right): MBC is circumcircle of PQR
            self.extremal_pts.push(p);
            self.extremal_pts.push(q);
            self.extremal_pts.push(r);
            return Ok(());
        }

        Err(GeosError::generic(
            "Logic failure in MinimumBoundingCircle algorithm!",
        ))
    }

    fn lowest_point(pts: &[CoordinateXY]) -> CoordinateXY {
        let mut min = pts[0];
        for &pt in pts {
            if pt.y < min.y {
                min = pt;
            }
        }
        min
    }

    fn point_with_min_angle_with_x(pts: &[CoordinateXY], p: &CoordinateXY) -> CoordinateXY {
        let mut min_sin = DOUBLE_INFINITY;
        let mut min_ang_pt = CoordinateXY::NULL;
        for &pt in pts {
            if pt == *p {
                continue;
            }
            let dx = pt.x - p.x;
            let mut dy = pt.y - p.y;
            if dy < 0.0 {
                dy = -dy;
            }
            let len = (dx * dx + dy * dy).sqrt();
            let sin = dy / len;
            if sin < min_sin {
                min_sin = sin;
                min_ang_pt = pt;
            }
        }
        min_ang_pt
    }

    fn point_with_min_angle_with_segment(
        pts: &[CoordinateXY],
        p: &CoordinateXY,
        q: &CoordinateXY,
    ) -> CoordinateXY {
        let mut min_ang = DOUBLE_INFINITY;
        let mut min_ang_pt = pts[0];
        for &pt in pts {
            if pt == *p || pt == *q {
                continue;
            }
            let ang = Angle::angle_between(p, &pt, q);
            if ang < min_ang {
                min_ang = ang;
                min_ang_pt = pt;
            }
        }
        min_ang_pt
    }

    fn farthest_points(pts: &[CoordinateXY]) -> [CoordinateXY; 2] {
        let dist01 = pts[0].distance(&pts[1]);
        let dist12 = pts[1].distance(&pts[2]);
        let dist20 = pts[2].distance(&pts[0]);
        if dist01 >= dist12 && dist01 >= dist20 {
            return [pts[0], pts[1]];
        }
        if dist12 >= dist01 && dist12 >= dist20 {
            return [pts[1], pts[2]];
        }
        [pts[2], pts[0]]
    }

    /// Generates a clockwise circle polygon around `centre` with `radius` matching GEOS
    /// `OffsetSegmentGenerator::createCircle` (default 8 quadrant segments => 32 segments).
    fn create_circle_polygon(
        factory: &GeometryFactory,
        centre: CoordinateXY,
        radius: f64,
    ) -> GeosResult<Polygon> {
        let n_segs = 4 * Self::DEFAULT_QUADRANT_SEGMENTS;
        let angle_inc = Angle::PI_TIMES_2 / (n_segs as f64);
        let pm = factory.precision_model();

        let mut seq = CoordinateSequence::with_zm_capacity(n_segs + 1, false, false);
        let mut start_pt = CoordinateXY::new(centre.x + radius, centre.y);
        pm.make_precise_coord(&mut start_pt);
        seq.push(start_pt);

        for i in 1..n_segs {
            let (sin_ang, cos_ang) = Angle::sin_cos_snap(-(i as f64) * angle_inc);
            let mut pt =
                CoordinateXY::new(centre.x + radius * cos_ang, centre.y + radius * sin_ang);
            pm.make_precise_coord(&mut pt);
            seq.push_unique(pt, false);
        }
        seq.close_ring(false);

        if seq.len() < 4 {
            return Ok(factory.create_empty_polygon(false, false));
        }
        factory.create_polygon_from_sequence(seq)
    }
}

// ============================================================================
// MinimumDiameter
// ============================================================================

/// Computes the minimum diameter (minimum width) of a [`Geometry`], along with its
/// supporting segment, diameter line, and minimum-width enclosing rectangle
/// (`geos::algorithm::MinimumDiameter`).
#[derive(Debug)]
pub struct MinimumDiameter<'a> {
    input_geom: &'a Geometry,
    is_convex: bool,
    convex_hull_pts: Option<CoordinateSequence>,
    min_base_seg: LineSegment,
    min_width_pt: Coordinate,
    min_pt_index: usize,
    min_width: f64,
}

impl<'a> MinimumDiameter<'a> {
    /// Creates a new `MinimumDiameter` computer for `new_input_geom`.
    #[inline]
    pub const fn new(new_input_geom: &'a Geometry) -> Self {
        Self::with_is_convex(new_input_geom, false)
    }

    /// Creates a new `MinimumDiameter` computer with a hint specifying whether the input
    /// geometry is already convex.
    #[inline]
    pub const fn with_is_convex(new_input_geom: &'a Geometry, is_convex: bool) -> Self {
        Self {
            input_geom: new_input_geom,
            is_convex,
            convex_hull_pts: None,
            min_base_seg: LineSegment::from_xy(0.0, 0.0, 0.0, 0.0),
            min_width_pt: Coordinate::NULL,
            min_pt_index: 0,
            min_width: 0.0,
        }
    }

    /// Convenience static wrapper returning the minimum-width rectangle enclosing `geom`.
    pub fn get_minimum_rectangle_of(geom: &'a Geometry) -> GeosResult<Geometry> {
        let mut md = Self::new(geom);
        md.get_minimum_rectangle()
    }

    /// Convenience static wrapper returning the minimum diameter [`LineString`] of `geom`.
    pub fn get_minimum_diameter_of(geom: &'a Geometry) -> GeosResult<LineString> {
        let mut md = Self::new(geom);
        md.get_diameter()
    }

    /// Returns the length of the minimum diameter of the input geometry.
    pub fn get_length(&mut self) -> GeosResult<f64> {
        self.compute_minimum_diameter()?;
        Ok(self.min_width)
    }

    /// Returns the [`Coordinate`] forming one end of the minimum diameter.
    pub fn get_width_coordinate(&mut self) -> GeosResult<Coordinate> {
        self.compute_minimum_diameter()?;
        Ok(self.min_width_pt)
    }

    /// Returns the [`LineString`] forming the base supporting segment of the minimum diameter.
    pub fn get_supporting_segment(&mut self) -> GeosResult<LineString> {
        self.compute_minimum_diameter()?;
        let fact = self.input_geom.factory();
        let seq = self.min_base_seg.to_coordinate_sequence();
        fact.create_line_string(seq)
    }

    /// Returns a [`LineString`] representing the minimum diameter (empty if input is empty).
    pub fn get_diameter(&mut self) -> GeosResult<LineString> {
        self.compute_minimum_diameter()?;
        let fact = self.input_geom.factory();
        if self.min_width_pt.is_null() {
            return Ok(fact.create_empty_line_string(false, false));
        }

        let base_pt = self.min_base_seg.project_coord(&self.min_width_pt);
        let cl = CoordinateSequence::from_xyz(&[base_pt, self.min_width_pt]);
        fact.create_line_string(cl)
    }

    /// Returns the minimum-width enclosing rectangle (`Polygon`), or a `LineString`/`Point`/
    /// empty `Polygon` in degenerate cases.
    pub fn get_minimum_rectangle(&mut self) -> GeosResult<Geometry> {
        self.compute_minimum_diameter()?;
        let factory = self.input_geom.factory();

        let Some(ref pts) = self.convex_hull_pts else {
            return Ok(factory.create_empty_polygon(false, false).into());
        };
        if self.min_width_pt.is_null() {
            return Ok(factory.create_empty_polygon(false, false).into());
        }

        // Check if minimum rectangle is degenerate (point or line segment)
        if self.min_width == 0.0 {
            if self.min_base_seg.p0.equals_2d(&self.min_base_seg.p1) {
                return Ok(factory.create_point_xyz(self.min_base_seg.p0).into());
            }
            return Self::compute_maximum_line(pts, &factory);
        }

        // Deltas for the base segment of the minimum diameter
        let dx = self.min_base_seg.p1.x - self.min_base_seg.p0.x;
        let dy = self.min_base_seg.p1.y - self.min_base_seg.p0.y;

        let mut min_para = DOUBLE_INFINITY;
        let mut max_para = DOUBLE_NEG_INFINITY;
        let mut min_perp = DOUBLE_INFINITY;
        let mut max_perp = DOUBLE_NEG_INFINITY;

        for i in 0..pts.len() {
            let p = pts.get_xyz(i);
            let para_c = Self::compute_c(dx, dy, &p);
            if para_c > max_para {
                max_para = para_c;
            }
            if para_c < min_para {
                min_para = para_c;
            }

            let perp_c = Self::compute_c(-dy, dx, &p);
            if perp_c > max_perp {
                max_perp = perp_c;
            }
            if perp_c < min_perp {
                min_perp = perp_c;
            }
        }

        let max_perp_line = Self::compute_segment_for_line(-dx, -dy, max_perp);
        let min_perp_line = Self::compute_segment_for_line(-dx, -dy, min_perp);
        let max_para_line = Self::compute_segment_for_line(-dy, dx, max_para);
        let min_para_line = Self::compute_segment_for_line(-dy, dx, min_para);

        let p0 = max_para_line
            .line_intersection(&max_perp_line)
            .unwrap_or(CoordinateXY::NULL);
        let p1 = min_para_line
            .line_intersection(&max_perp_line)
            .unwrap_or(CoordinateXY::NULL);
        let p2 = min_para_line
            .line_intersection(&min_perp_line)
            .unwrap_or(CoordinateXY::NULL);
        let p3 = max_para_line
            .line_intersection(&min_perp_line)
            .unwrap_or(CoordinateXY::NULL);

        let seq = CoordinateSequence::from_xy(&[p0, p1, p2, p3, p0]);
        Ok(factory.create_polygon_from_sequence(seq)?.into())
    }

    // ------------------------------------------------------------------------
    // Internal helpers
    // ------------------------------------------------------------------------

    fn compute_minimum_diameter(&mut self) -> GeosResult<()> {
        if !self.min_width_pt.is_null() {
            return Ok(());
        }
        if self.is_convex {
            self.compute_width_convex(self.input_geom);
        } else {
            let convex_geom = ConvexHull::compute(self.input_geom)?;
            self.compute_width_convex(&convex_geom);
        }
        Ok(())
    }

    fn compute_width_convex(&mut self, geom: &Geometry) {
        let pts = match geom {
            Geometry::Polygon(p) => p.exterior_ring().coordinates(),
            _ => geom.coordinates(),
        };

        match pts.len() {
            0 => {
                self.min_width = 0.0;
                self.min_width_pt = Coordinate::NULL;
            }
            1 => {
                self.min_width = 0.0;
                let p0 = pts.get_xyz(0);
                self.min_width_pt = p0;
                self.min_base_seg = LineSegment::new(p0, p0);
            }
            2 | 3 => {
                self.min_width = 0.0;
                let p0 = pts.get_xyz(0);
                let p1 = pts.get_xyz(1);
                self.min_width_pt = p0;
                self.min_base_seg = LineSegment::new(p0, p1);
            }
            _ => {
                self.compute_convex_ring_min_diameter(&pts);
            }
        }
        self.convex_hull_pts = Some(pts);
    }

    fn compute_convex_ring_min_diameter(&mut self, pts: &CoordinateSequence) {
        self.min_width = DOUBLE_INFINITY;
        let mut curr_max_index = 1usize;

        for i in 1..pts.len() {
            let seg = LineSegment::new(pts.get_xyz(i - 1), pts.get_xyz(i));
            curr_max_index = self.find_max_perp_distance(pts, &seg, curr_max_index);
        }
    }

    fn find_max_perp_distance(
        &mut self,
        pts: &CoordinateSequence,
        seg: &LineSegment,
        start_index: usize,
    ) -> usize {
        let mut max_perp_distance = seg.distance_perpendicular(&pts.get_xyz(start_index));
        let mut next_perp_distance = max_perp_distance;
        let mut max_index = start_index;
        let mut next_index = max_index;

        while next_perp_distance >= max_perp_distance {
            max_perp_distance = next_perp_distance;
            max_index = next_index;
            next_index = Self::get_next_index(pts, max_index);
            if next_index == start_index {
                break;
            }
            next_perp_distance = seg.distance_perpendicular(&pts.get_xyz(next_index));
        }

        if max_perp_distance < self.min_width {
            self.min_pt_index = max_index;
            self.min_width = max_perp_distance;
            self.min_width_pt = pts.get_xyz(self.min_pt_index);
            self.min_base_seg = *seg;
        }
        max_index
    }

    #[inline]
    fn get_next_index(pts: &CoordinateSequence, index: usize) -> usize {
        let next = index + 1;
        if next >= pts.len() {
            0
        } else {
            next
        }
    }

    fn compute_maximum_line(
        pts: &CoordinateSequence,
        factory: &GeometryFactory,
    ) -> GeosResult<Geometry> {
        let mut pt_min_x = pts.get_xy(0);
        let mut pt_max_x = pts.get_xy(0);
        let mut pt_min_y = pts.get_xy(0);
        let mut pt_max_y = pts.get_xy(0);

        for i in 1..pts.len() {
            let p = pts.get_xy(i);
            if p.x < pt_min_x.x {
                pt_min_x = p;
            }
            if p.x > pt_max_x.x {
                pt_max_x = p;
            }
            if p.y < pt_min_y.y {
                pt_min_y = p;
            }
            if p.y > pt_max_y.y {
                pt_max_y = p;
            }
        }

        let (p0, p1) = if pt_min_x.x == pt_max_x.x {
            (pt_min_y, pt_max_y)
        } else {
            (pt_min_x, pt_max_x)
        };

        let seq = CoordinateSequence::from_xy(&[p0, p1]);
        Ok(factory.create_line_string(seq)?.into())
    }

    #[inline]
    fn compute_c(a: f64, b: f64, p: &Coordinate) -> f64 {
        a * p.y - b * p.x
    }

    fn compute_segment_for_line(a: f64, b: f64, c: f64) -> LineSegment {
        if b.abs() > a.abs() {
            LineSegment::new(
                Coordinate::new(0.0, c / b),
                Coordinate::new(1.0, c / b - a / b),
            )
        } else {
            LineSegment::new(
                Coordinate::new(c / a, 0.0),
                Coordinate::new(c / a - b / a, 1.0),
            )
        }
    }
}

// ============================================================================
// MinimumAreaRectangle
// ============================================================================

/// Computes the minimum-area oriented bounding rectangle enclosing a [`Geometry`]
/// using dual rotating calipers (`geos::algorithm::MinimumAreaRectangle`).
///
/// In degenerate cases (collinear or single-point convex hull), returns a `LineString` or `Point`
/// (or an empty `Polygon` if the input is empty).
#[derive(Debug, Clone, Copy)]
pub struct MinimumAreaRectangle<'a> {
    input_geom: &'a Geometry,
    is_convex: bool,
}

impl<'a> MinimumAreaRectangle<'a> {
    /// Creates a new `MinimumAreaRectangle` computer for `input_geom`.
    #[inline]
    pub const fn new(input_geom: &'a Geometry) -> Self {
        Self {
            input_geom,
            is_convex: false,
        }
    }

    /// Creates a new `MinimumAreaRectangle` computer with a hint indicating whether
    /// `input_geom` is already a convex CW polygon, line, or point.
    #[inline]
    pub const fn with_is_convex(input_geom: &'a Geometry, is_convex: bool) -> Self {
        Self {
            input_geom,
            is_convex,
        }
    }

    /// Convenience static wrapper computing the minimum-area rectangle enclosing `geom`.
    pub fn get_minimum_rectangle_of(geom: &'a Geometry) -> GeosResult<Geometry> {
        Self::new(geom).get_minimum_rectangle()
    }

    /// Computes and returns the minimum-area enclosing rectangle (or degenerate `LineString` /
    /// `Point` / empty `Polygon`).
    pub fn get_minimum_rectangle(&self) -> GeosResult<Geometry> {
        if self.input_geom.is_empty() {
            return Ok(self
                .input_geom
                .factory()
                .create_empty_polygon(false, false)
                .into());
        }
        if self.is_convex {
            return self.compute_convex(self.input_geom);
        }
        let convex_geom = ConvexHull::compute(self.input_geom)?;
        self.compute_convex(&convex_geom)
    }

    fn compute_convex(&self, convex_geom: &Geometry) -> GeosResult<Geometry> {
        let factory = self.input_geom.factory();
        let convex_hull_pts: &CoordinateSequence = match convex_geom {
            Geometry::Polygon(poly) => poly.exterior_ring().coordinates_ro(),
            Geometry::LineString(line) => line.coordinates_ro(),
            Geometry::Point(pt) => pt.coordinates_ro(),
            _ => {
                return Err(GeosError::illegal_argument(
                    "computeConvex called with unsupported geometry type",
                ));
            }
        };

        match convex_hull_pts.len() {
            0 => Ok(factory.create_empty_polygon(false, false).into()),
            1 => Ok(factory.create_point_xy(convex_hull_pts.get_xy(0)).into()),
            2 | 3 => Ok(Self::compute_maximum_line(convex_hull_pts, &factory)?.into()),
            _ => Ok(self.compute_convex_ring(convex_hull_pts)?.into()),
        }
    }

    fn compute_convex_ring(&self, ring: &CoordinateSequence) -> GeosResult<Polygon> {
        // Assert: ring is oriented CW
        let mut min_rectangle_area = DOUBLE_MAX;
        let mut min_rectangle_base_index = NO_COORD_INDEX;
        let mut min_rectangle_diam_index = NO_COORD_INDEX;
        let mut min_rectangle_left_index = NO_COORD_INDEX;
        let mut min_rectangle_right_index = NO_COORD_INDEX;

        let mut diameter_index = 1usize;
        let mut left_side_index = 1usize;
        let mut right_side_index = NO_COORD_INDEX;

        for i in 0..(ring.len() - 1) {
            let seg_base = LineSegment::from_coords(&ring.get_xy(i), &ring.get_xy(i + 1));
            diameter_index = Self::find_furthest_vertex(ring, &seg_base, diameter_index, 0)?;

            let diam_pt = ring.get_xy(diameter_index);
            let diam_base_pt = seg_base.project_point(&diam_pt);
            let seg_diam = LineSegment::from_coords(&diam_base_pt, &diam_pt);

            left_side_index = Self::find_furthest_vertex(ring, &seg_diam, left_side_index, 1)?;

            if i == 0 {
                right_side_index = diameter_index;
            }
            right_side_index = Self::find_furthest_vertex(ring, &seg_diam, right_side_index, -1)?;

            let rect_width = seg_diam.distance_perpendicular(&ring.get_xy(left_side_index))
                + seg_diam.distance_perpendicular(&ring.get_xy(right_side_index));
            let rect_area = seg_diam.length() * rect_width;

            if rect_area < min_rectangle_area {
                min_rectangle_area = rect_area;
                min_rectangle_base_index = i;
                min_rectangle_diam_index = diameter_index;
                min_rectangle_left_index = left_side_index;
                min_rectangle_right_index = right_side_index;
            }
        }

        if min_rectangle_base_index == NO_COORD_INDEX {
            return Err(GeosError::illegal_state(
                "Unable to compute minimum area rectangle for ring",
            ));
        }

        let rect_ring = Rectangle::ring_from_side_pts(
            &ring.get_xy(min_rectangle_base_index),
            &ring.get_xy(min_rectangle_base_index + 1),
            &ring.get_xy(min_rectangle_diam_index),
            &ring.get_xy(min_rectangle_left_index),
            &ring.get_xy(min_rectangle_right_index),
        );
        self.input_geom
            .factory()
            .create_polygon_from_sequence(rect_ring)
    }

    fn find_furthest_vertex(
        pts: &CoordinateSequence,
        base_seg: &LineSegment,
        start_index: usize,
        orient: i32,
    ) -> GeosResult<usize> {
        let mut max_distance = Self::oriented_distance(base_seg, &pts.get_xy(start_index), orient);
        let mut next_distance = max_distance;
        let mut max_index = start_index;
        let mut next_index = max_index;

        while Self::is_further_or_equal(next_distance, max_distance, orient)? {
            max_distance = next_distance;
            max_index = next_index;

            next_index = Self::get_next_index(pts, max_index);
            if next_index == start_index {
                break;
            }
            next_distance = Self::oriented_distance(base_seg, &pts.get_xy(next_index), orient);
        }
        Ok(max_index)
    }

    #[inline]
    fn is_further_or_equal(d1: f64, d2: f64, orient: i32) -> GeosResult<bool> {
        match orient {
            0 => Ok(d1.abs() >= d2.abs()),
            1 => Ok(d1 >= d2),
            -1 => Ok(d1 <= d2),
            _ => Err(GeosError::illegal_argument("Invalid orientation index")),
        }
    }

    #[inline]
    fn oriented_distance(seg: &LineSegment, p: &CoordinateXY, orient: i32) -> f64 {
        let dist = seg.distance_perpendicular_oriented(p);
        if orient == 0 {
            dist.abs()
        } else {
            dist
        }
    }

    #[inline]
    fn get_next_index(ring: &CoordinateSequence, index: usize) -> usize {
        let next = if index == NO_COORD_INDEX {
            0
        } else {
            index + 1
        };
        if next >= ring.len() - 1 {
            0
        } else {
            next
        }
    }

    fn compute_maximum_line(
        pts: &CoordinateSequence,
        factory: &GeometryFactory,
    ) -> GeosResult<LineString> {
        let mut pt_min_x = CoordinateXY::NULL;
        let mut pt_max_x = CoordinateXY::NULL;
        let mut pt_min_y = CoordinateXY::NULL;
        let mut pt_max_y = CoordinateXY::NULL;

        for p in pts.iter_xy() {
            if pt_min_x.is_null() || p.x < pt_min_x.x {
                pt_min_x = p;
            }
            if pt_max_x.is_null() || p.x > pt_max_x.x {
                pt_max_x = p;
            }
            if pt_min_y.is_null() || p.y < pt_min_y.y {
                pt_min_y = p;
            }
            if pt_max_y.is_null() || p.y > pt_max_y.y {
                pt_max_y = p;
            }
        }

        let (p0, p1) = if pt_min_x.x == pt_max_x.x {
            (pt_min_y, pt_max_y)
        } else {
            (pt_min_x, pt_max_x)
        };

        let cs = CoordinateSequence::from_xy(&[p0, p1]);
        factory.create_line_string(cs)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::constants::MATH_PI;
    use crate::geom::GeometryTypeId;

    #[test]
    fn minimum_bounding_circle_points_triangles_and_empty() {
        let gf = GeometryFactory::new();

        // Empty -> empty polygon, radius 0, centre None
        let empty: Geometry = gf.create_empty_point(false, false).into();
        let mut mbc_empty = MinimumBoundingCircle::new(&empty);
        assert_eq!(mbc_empty.get_centre().unwrap(), None);
        assert_eq!(mbc_empty.get_radius().unwrap(), 0.0);
        assert_eq!(
            mbc_empty.get_circle().unwrap().geometry_type_id(),
            GeometryTypeId::Polygon
        );
        assert!(mbc_empty.get_circle().unwrap().is_empty());

        // Single point -> radius 0, circle is Point
        let pt: Geometry = gf.create_point_xy(CoordinateXY::new(3.0, 4.0)).into();
        let mut mbc_pt = MinimumBoundingCircle::new(&pt);
        assert_eq!(
            mbc_pt.get_centre().unwrap(),
            Some(CoordinateXY::new(3.0, 4.0))
        );
        assert_eq!(mbc_pt.get_radius().unwrap(), 0.0);
        assert_eq!(
            mbc_pt.get_circle().unwrap().geometry_type_id(),
            GeometryTypeId::Point
        );

        // Obtuse triangle: (0,0), (10,0), (5,1) -> MBC determined by 2 points (0,0)-(10,0)
        let obtuse: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(5.0, 1.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let mut mbc_obt = MinimumBoundingCircle::new(&obtuse);
        assert_eq!(mbc_obt.get_extremal_points().unwrap().len(), 2);
        let c = mbc_obt.get_centre().unwrap().unwrap();
        assert!((c.x - 5.0).abs() < 1e-12 && c.y.abs() < 1e-12);
        assert!((mbc_obt.get_radius().unwrap() - 5.0).abs() < 1e-12);

        let circle = mbc_obt.get_circle().unwrap();
        assert_eq!(circle.geometry_type_id(), GeometryTypeId::Polygon);
        assert_eq!(
            circle.as_polygon().unwrap().exterior_ring().num_points(),
            33
        );
        let approx_area = circle.area();
        assert!((approx_area - 25.0 * MATH_PI).abs() < 1.0);

        // Equilateral triangle: 3 extremal points, circumradius = side / sqrt(3)
        let h = 3.0_f64.sqrt();
        let acute: Geometry = gf
            .create_multi_point(vec![
                gf.create_point_xy(CoordinateXY::new(0.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(2.0, 0.0)),
                gf.create_point_xy(CoordinateXY::new(1.0, h)),
            ])
            .into();
        let mut mbc_ac = MinimumBoundingCircle::new(&acute);
        assert_eq!(mbc_ac.get_extremal_points().unwrap().len(), 3);
        let expected_r = 2.0 / 3.0_f64.sqrt();
        assert!((mbc_ac.get_radius().unwrap() - expected_r).abs() < 1e-12);
        let max_diam = mbc_ac.get_maximum_diameter().unwrap();
        assert!((max_diam.length() - 2.0).abs() < 1e-12);
    }

    #[test]
    fn minimum_diameter_and_minimum_area_rectangle() {
        let gf = GeometryFactory::new();

        // 45-degree rotated 10x2 rectangle
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let p0 = CoordinateXY::new(0.0, 0.0);
        let p1 = CoordinateXY::new(10.0 * s, 10.0 * s);
        let p2 = CoordinateXY::new(10.0 * s - 2.0 * s, 10.0 * s + 2.0 * s);
        let p3 = CoordinateXY::new(-2.0 * s, 2.0 * s);
        let rot_rect: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[p0, p1, p2, p3, p0]))
            .unwrap()
            .into();

        // MinimumDiameter should find width = 2.0 and enclosing rectangle area = 20.0
        let mut md = MinimumDiameter::new(&rot_rect);
        assert!((md.get_length().unwrap() - 2.0).abs() < 1e-12);
        let diam = md.get_diameter().unwrap();
        assert!((diam.length() - 2.0).abs() < 1e-12);
        let md_rect = md.get_minimum_rectangle().unwrap();
        assert_eq!(md_rect.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((md_rect.area() - 20.0).abs() < 1e-10);

        // MinimumAreaRectangle should also find area = 20.0
        let mar = MinimumAreaRectangle::get_minimum_rectangle_of(&rot_rect).unwrap();
        assert_eq!(mar.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((mar.area() - 20.0).abs() < 1e-10);

        // Right triangle with legs 3 and 4, hypotenuse 5:
        // Axis-aligned rect has area 12, hypotenuse-aligned rect has height 12/5 = 2.4 and width 5 => area 12!
        // Use a skewed triangle (0,0), (4,0), (1,2):
        // Base (0,0)-(4,0) -> width 4, height 2 -> area 8
        let tri: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(4.0, 0.0),
                CoordinateXY::new(1.0, 2.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let mar_tri = MinimumAreaRectangle::get_minimum_rectangle_of(&tri).unwrap();
        assert!((mar_tri.area() - 8.0).abs() < 1e-10);

        // Degenerate collinear vertical line
        let vline: Geometry = gf
            .create_line_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(5.0, 1.0),
                CoordinateXY::new(5.0, 9.0),
                CoordinateXY::new(5.0, 4.0),
            ]))
            .unwrap()
            .into();
        let md_line = MinimumDiameter::get_minimum_rectangle_of(&vline).unwrap();
        assert_eq!(md_line.geometry_type_id(), GeometryTypeId::LineString);
        assert!((md_line.length() - 8.0).abs() < 1e-12);

        let mar_line = MinimumAreaRectangle::get_minimum_rectangle_of(&vline).unwrap();
        assert_eq!(mar_line.geometry_type_id(), GeometryTypeId::LineString);
        assert!((mar_line.length() - 8.0).abs() < 1e-12);

        // Empty input
        let empty: Geometry = gf.create_empty_polygon(false, false).into();
        assert!(MinimumDiameter::get_minimum_rectangle_of(&empty)
            .unwrap()
            .is_empty());
        assert!(MinimumAreaRectangle::get_minimum_rectangle_of(&empty)
            .unwrap()
            .is_empty());
    }
}
