//! Geometry and LineString snapping and snap-overlay operations matching GEOS 3.15.1:
//! - [`LineStringSnapper`] (`include/geos/operation/overlay/snap/LineStringSnapper.h/.cpp`)
//! - [`GeometrySnapper`] (`include/geos/operation/overlay/snap/GeometrySnapper.h/.cpp`)
//! - [`SnapOverlayOp`] (`include/geos/operation/overlay/snap/SnapOverlayOp.h/.cpp`)

use crate::algorithm::{Area, InteriorPointArea};
use crate::core::{
    Coordinate, CoordinateList, CoordinateSequence, CoordinateXY, Envelope, GeosError, GeosResult,
    LineSegment, Orientation, PrecisionModelType, UniqueCoordinateArrayFilter,
};
use crate::geom::{
    AreaFixer, Geometry, GeometryFactory, GeometryRef, GeometryTransformer, GeometryTypeId,
    LinearRing, MultiPolygon, Polygon, RepeatedPointRemover,
};
use crate::polygonize::Polygonizer;
use crate::relate::PreparedGeometryFactory;
use crate::valid::IsValidOp;

use crate::overlay::overlayng::engine::OverlayNG;
use crate::overlay::overlayng::label::OverlayOpCode;
use crate::overlay::overlayng::robust::OverlayNGRobust;
use crate::overlay::precision::CommonBitsRemover;

// ============================================================================
// LineStringSnapper
// ============================================================================

/// Snaps the vertices and segments of a [`CoordinateSequence`] to a set of target
/// snap vertices within a specified tolerance
/// (`geos::operation::overlay::snap::LineStringSnapper`).
#[derive(Debug, Clone)]
pub struct LineStringSnapper<'a> {
    src_pts: &'a CoordinateSequence,
    snap_tolerance: f64,
    allow_snapping_to_source_vertices: bool,
    is_closed: bool,
}

impl<'a> LineStringSnapper<'a> {
    /// Creates a new snapper using `src_pts` and `snap_tolerance`
    /// (`LineStringSnapper::LineStringSnapper`).
    pub fn new(src_pts: &'a CoordinateSequence, snap_tolerance: f64) -> Self {
        let len = src_pts.len();
        let is_closed = len >= 2 && src_pts.get_xy(0).equals_2d(&src_pts.get_xy(len - 1));
        Self {
            src_pts,
            snap_tolerance,
            allow_snapping_to_source_vertices: false,
            is_closed,
        }
    }

    /// Configures whether segments may snap to vertices that already occur in the
    /// source coordinate sequence (`LineStringSnapper::setAllowSnappingToSourceVertices`).
    #[inline]
    pub fn set_allow_snapping_to_source_vertices(&mut self, allow: bool) {
        self.allow_snapping_to_source_vertices = allow;
    }

    /// Snaps the source vertices and segments to `snap_pts`, returning the snapped
    /// [`CoordinateSequence`] (`LineStringSnapper::snapTo`).
    pub fn snap_to(&self, snap_pts: &[Coordinate]) -> CoordinateSequence {
        let mut coords: Vec<Coordinate> = CoordinateList::from_sequence(self.src_pts)
            .into_iter()
            .collect();

        self.snap_vertices(&mut coords, snap_pts);
        self.snap_segments(&mut coords, snap_pts);

        CoordinateSequence::from_xyz(&coords)
    }

    fn find_vertex_to_snap(
        &self,
        snap_pt: &Coordinate,
        src_coords: &[Coordinate],
    ) -> Option<usize> {
        let mut min_dist = self.snap_tolerance;
        let mut matched = None;

        for (i, c0) in src_coords.iter().enumerate() {
            let dist = c0.distance(snap_pt);
            if dist >= min_dist || dist.is_nan() {
                continue;
            }
            if dist == 0.0 {
                return Some(i);
            }
            matched = Some(i);
            min_dist = dist;
        }

        matched
    }

    fn snap_vertices(&self, src_coords: &mut [Coordinate], snap_pts: &[Coordinate]) {
        if src_coords.is_empty() {
            return;
        }

        let end_idx = if self.is_closed {
            src_coords.len() - 1
        } else {
            src_coords.len()
        };

        for snap_pt in snap_pts {
            let Some(vertpos) = self.find_vertex_to_snap(snap_pt, &src_coords[..end_idx]) else {
                continue;
            };
            src_coords[vertpos] = *snap_pt;

            // Keep final closing point in sync (rings only)
            if vertpos == 0 && self.is_closed {
                let last = src_coords.len() - 1;
                src_coords[last] = *snap_pt;
            }
        }
    }

    fn snap_segments(&self, src_coords: &mut Vec<Coordinate>, snap_pts: &[Coordinate]) {
        if src_coords.len() < 2 {
            return;
        }

        for snap_pt in snap_pts {
            let too_far = src_coords.len() - 1;
            let Some(mut segpos) = self.find_segment_to_snap(snap_pt, src_coords, too_far) else {
                continue;
            };

            let mut to = segpos + 1;
            let mut seg = LineSegment::new(src_coords[segpos], src_coords[to]);
            let pf = seg.projection_factor(snap_pt);

            if pf >= 1.0 {
                let new_snap_pt = seg.p1;
                seg.p1 = *snap_pt;
                src_coords[to] = *snap_pt;

                if to == too_far {
                    if self.is_closed {
                        src_coords[0] = *snap_pt;
                        to = 0;
                    } else {
                        src_coords.insert(to, new_snap_pt);
                        continue;
                    }
                }

                to += 1;
                let next_seg = LineSegment::new(seg.p1, src_coords[to]);
                if next_seg.distance_point(&new_snap_pt) < seg.distance_point(&new_snap_pt) {
                    src_coords.insert(to, new_snap_pt);
                } else {
                    segpos += 1;
                    src_coords.insert(segpos, new_snap_pt);
                }
            } else if pf <= 0.0 {
                let new_snap_pt = seg.p0;
                seg.p0 = *snap_pt;
                src_coords[segpos] = *snap_pt;

                if segpos == 0 {
                    if self.is_closed {
                        segpos = src_coords.len() - 1;
                        src_coords[segpos] = *snap_pt;
                    } else {
                        src_coords.insert(1, new_snap_pt);
                        continue;
                    }
                }

                segpos -= 1;
                let prev_seg = LineSegment::new(src_coords[segpos], seg.p0);
                if prev_seg.distance_point(&new_snap_pt) < seg.distance_point(&new_snap_pt) {
                    segpos += 1;
                    src_coords.insert(segpos, new_snap_pt);
                } else {
                    src_coords.insert(to, new_snap_pt);
                }
            } else {
                src_coords.insert(segpos + 1, *snap_pt);
            }
        }
    }

    fn find_segment_to_snap(
        &self,
        snap_pt: &Coordinate,
        src_coords: &[Coordinate],
        too_far: usize,
    ) -> Option<usize> {
        let mut min_dist = self.snap_tolerance;
        let mut matched = None;

        for i in 0..too_far {
            let p0 = src_coords[i];
            let p1 = src_coords[i + 1];

            if p0.equals_2d(snap_pt) || p1.equals_2d(snap_pt) {
                if self.allow_snapping_to_source_vertices {
                    continue;
                }
                return None;
            }

            if Envelope::distance_squared_to_coordinate(snap_pt, &p0, &p1) >= min_dist * min_dist {
                continue;
            }

            let seg = LineSegment::new(p0, p1);
            let dist = seg.distance_point(snap_pt);
            if dist >= min_dist || dist.is_nan() {
                continue;
            }

            if dist == 0.0 {
                return Some(i);
            }

            matched = Some(i);
            min_dist = dist;
        }

        matched
    }
}

// ============================================================================
// GeometrySnapper
// ============================================================================

struct SnapTransformer<'a> {
    snap_tol: f64,
    snap_pts: &'a [Coordinate],
}

impl GeometryTransformer for SnapTransformer<'_> {
    fn transform_coordinates(
        &mut self,
        coords: &CoordinateSequence,
        _parent: GeometryRef<'_>,
    ) -> GeosResult<CoordinateSequence> {
        let snapper = LineStringSnapper::new(coords, self.snap_tol);
        Ok(snapper.snap_to(self.snap_pts))
    }
}

/// Snaps the vertices and segments of a [`Geometry`] to another geometry's vertices
/// (`geos::operation::overlay::snap::GeometrySnapper`).
#[derive(Debug, Clone, Copy)]
pub struct GeometrySnapper<'a> {
    src_geom: &'a Geometry,
}

impl<'a> GeometrySnapper<'a> {
    /// Precision factor used to estimate size-based snap tolerances (`1e-9`).
    pub const SNAP_PRECISION_FACTOR: f64 = 1e-9;

    /// Creates a new `GeometrySnapper` acting on `g` (`GeometrySnapper::GeometrySnapper`).
    ///
    /// Returns [`GeosError::UnsupportedOperation`] if `g` contains curved geometry types.
    pub fn new(g: &'a Geometry) -> GeosResult<Self> {
        if g.has_curved_types() {
            return Err(GeosError::unsupported_operation(
                "Curved geometry types are not supported.",
            ));
        }
        Ok(Self { src_geom: g })
    }

    /// Snaps two geometries together with `snap_tolerance` (`GeometrySnapper::snap`).
    ///
    /// First snaps `g0` to `g1`, then snaps `g1` to the snapped `g0`.
    pub fn snap(
        g0: &Geometry,
        g1: &Geometry,
        snap_tolerance: f64,
    ) -> GeosResult<(Geometry, Geometry)> {
        let snapper0 = GeometrySnapper::new(g0)?;
        let snapped0 = snapper0.snap_to(g1, snap_tolerance)?;

        let snapper1 = GeometrySnapper::new(g1)?;
        let snapped1 = snapper1.snap_to(&snapped0, snap_tolerance)?;

        Ok((snapped0, snapped1))
    }

    /// Snaps `g0` to itself with `snap_tolerance`, optionally cleaning polygonal results
    /// (`GeometrySnapper::snapToSelf(g0, snapTolerance, cleanResult)`).
    pub fn snap_geom_to_self(
        g0: &Geometry,
        snap_tolerance: f64,
        clean_result: bool,
    ) -> GeosResult<Geometry> {
        let snapper = GeometrySnapper::new(g0)?;
        snapper.snap_to_self(snap_tolerance, clean_result)
    }

    /// Snaps the source geometry's vertices and segments to the vertices of `g`
    /// (`GeometrySnapper::snapTo`).
    pub fn snap_to(&self, g: &Geometry, snap_tolerance: f64) -> GeosResult<Geometry> {
        let snap_pts = Self::extract_target_coordinates(g);
        let mut trans = SnapTransformer {
            snap_tol: snap_tolerance,
            snap_pts: &snap_pts,
        };
        trans.transform(self.src_geom)
    }

    /// Snaps the source geometry to its own vertices, optionally cleaning invalid
    /// polygonal output (`GeometrySnapper::snapToSelf`).
    pub fn snap_to_self(&self, snap_tolerance: f64, clean_result: bool) -> GeosResult<Geometry> {
        self.snap_to_self_with_fixer(snap_tolerance, clean_result, None)
    }

    /// Snaps the source geometry to its own vertices, invoking an optional higher-layer
    /// [`AreaFixer`] (such as `GeometryFixer::fix` from `geos-ops`) when `clean_result`
    /// is `true` on polygonal output.
    pub fn snap_to_self_with_fixer(
        &self,
        snap_tolerance: f64,
        clean_result: bool,
        area_fixer: Option<AreaFixer<'_>>,
    ) -> GeosResult<Geometry> {
        let snap_pts = Self::extract_target_coordinates(self.src_geom);
        let mut trans = SnapTransformer {
            snap_tol: snap_tolerance,
            snap_pts: &snap_pts,
        };
        let result = trans.transform(self.src_geom)?;

        if clean_result
            && matches!(
                result.geometry_type_id(),
                GeometryTypeId::Polygon | GeometryTypeId::MultiPolygon
            )
        {
            if let Some(fixer) = area_fixer {
                return fixer(result);
            }
            return Self::clean_polygonal_result(result);
        }

        Ok(result)
    }

    /// Computes a size-based snap tolerance from `g`'s bounding envelope
    /// (`GeometrySnapper::computeSizeBasedSnapTolerance`).
    pub fn compute_size_based_snap_tolerance(g: &Geometry) -> f64 {
        let env = g.envelope_internal();
        let min_dimension = env.height().min(env.width());
        min_dimension * Self::SNAP_PRECISION_FACTOR
    }

    /// Estimates the overlay snap tolerance for `g`, accounting for fixed precision
    /// models (`GeometrySnapper::computeOverlaySnapTolerance(g)`).
    pub fn compute_overlay_snap_tolerance(g: &Geometry) -> f64 {
        let mut snap_tolerance = Self::compute_size_based_snap_tolerance(g);
        let pm = g.precision_model();
        if pm.model_type() == PrecisionModelType::Fixed {
            let fixed_snap_tol = (1.0 / pm.scale()) * 2.0 / 1.415;
            if fixed_snap_tol > snap_tolerance {
                snap_tolerance = fixed_snap_tol;
            }
        }
        snap_tolerance
    }

    /// Estimates the overlay snap tolerance for a pair of geometries
    /// (`GeometrySnapper::computeOverlaySnapTolerance(g1, g2)`).
    pub fn compute_overlay_snap_tolerance_pair(g1: &Geometry, g2: &Geometry) -> f64 {
        Self::compute_overlay_snap_tolerance(g1).min(Self::compute_overlay_snap_tolerance(g2))
    }

    fn extract_target_coordinates(g: &Geometry) -> Vec<Coordinate> {
        let mut filter = UniqueCoordinateArrayFilter::new();
        g.apply_ro(&mut filter);
        filter.into_coords()
    }

    fn clean_polygonal_result(result: Geometry) -> GeosResult<Geometry> {
        if result.is_empty() || IsValidOp::check_valid(&result)? {
            return Ok(result);
        }
        fix_polygonal_geometry(&result)
    }
}

// ============================================================================
// Polygonal Validity Repair (matching C++ GeometryFixer::fix semantics)
// ============================================================================

/// Repairs an invalid polygonal [`Geometry`] (`Polygon`, `MultiPolygon`, or
/// `GeometryCollection` containing polygonal components) matching GEOS 3.15.1
/// `GeometryFixer::fix` semantics:
///
/// 1. Each ring is repaired independently: consecutive repeated and non-finite
///    coordinates are stripped, the ring linework is noded via
///    [`OverlayNGRobust::unary_union`], elementary faces are extracted with
///    [`Polygonizer::new`], faces with non-zero winding number with respect to
///    the ring (matching `BufferOp::bufferByZero(poly, true)`) are retained,
///    and adjacent/edge-sharing faces are dissolved via
///    [`OverlayNGRobust::unary_union`].
/// 2. For each polygon, repaired holes are classified against the repaired
///    shell via [`PreparedGeometryFactory::prepare`]: intersecting holes are
///    subtracted with [`OverlayNGRobust::difference`] (discarding protruding
///    exterior hole lobes), while completely disjoint holes are promoted to
///    shells and unioned.
/// 3. MultiPolygon components are repaired independently and merged via
///    [`OverlayNGRobust::unary_union`] to dissolve overlapping or edge-sharing
///    components.
pub(crate) fn fix_polygonal_geometry(geom: &Geometry) -> GeosResult<Geometry> {
    if geom.is_empty() {
        return Ok(geom.clone());
    }

    let gf = geom.factory();
    match geom.as_ref() {
        GeometryRef::Polygon(poly) => match fix_polygon_element(poly, &gf)? {
            Some(fixed) => Ok(fixed),
            None => Ok(Geometry::Polygon(
                gf.create_empty_polygon(geom.has_z(), geom.has_m()),
            )),
        },
        GeometryRef::MultiPolygon(mp) => fix_multi_polygon(mp, &gf),
        GeometryRef::GeometryCollection(gc) => {
            let mut fixed = Vec::with_capacity(gc.num_geometries());
            for sub in gc.geometries() {
                fixed.push(fix_polygonal_geometry(sub)?);
            }
            Ok(Geometry::GeometryCollection(
                gf.create_geometry_collection(fixed),
            ))
        }
        _ => Ok(geom.clone()),
    }
}

fn fix_multi_polygon(mp: &MultiPolygon, gf: &GeometryFactory) -> GeosResult<Geometry> {
    let mut polys = Vec::with_capacity(mp.num_geometries());
    for poly in mp.geometries() {
        if let Some(fixed) = fix_polygon_element(poly, gf)? {
            if !fixed.is_empty() {
                polys.push(fixed);
            }
        }
    }
    if polys.is_empty() {
        return Ok(Geometry::MultiPolygon(gf.create_empty_multi_polygon()));
    }
    union_polygonal(polys, gf)
}

fn fix_polygon_element(poly: &Polygon, gf: &GeometryFactory) -> GeosResult<Option<Geometry>> {
    if poly.is_empty() {
        return Ok(None);
    }

    let Some(fix_shell) = fix_ring(poly.exterior_ring(), gf)? else {
        return Ok(None);
    };
    if fix_shell.is_empty() {
        return Ok(None);
    }

    if poly.num_interior_rings() == 0 {
        return Ok(Some(fix_shell));
    }

    let mut holes_fixed = Vec::with_capacity(poly.num_interior_rings());
    for hole in poly.interior_rings() {
        if let Some(hole_rep) = fix_ring(hole, gf)? {
            if !hole_rep.is_empty() {
                holes_fixed.push(hole_rep);
            }
        }
    }

    if holes_fixed.is_empty() {
        return Ok(Some(fix_shell));
    }

    let shell_prep = PreparedGeometryFactory::prepare(&fix_shell)?;
    let mut holes = Vec::new();
    let mut shells = Vec::new();
    for hole in holes_fixed {
        if shell_prep.intersects(&hole)? {
            holes.push(hole);
        } else {
            shells.push(hole);
        }
    }

    let poly_with_holes = if holes.is_empty() {
        fix_shell
    } else if holes.len() == 1 {
        OverlayNGRobust::difference(&fix_shell, &holes[0])?
    } else {
        let holes_union = union_polygonal(holes, gf)?;
        OverlayNGRobust::difference(&fix_shell, &holes_union)?
    };

    if shells.is_empty() {
        if poly_with_holes.is_empty() {
            return Ok(None);
        }
        return Ok(Some(poly_with_holes));
    }

    if !poly_with_holes.is_empty() {
        shells.push(poly_with_holes);
    }
    let combined = union_polygonal(shells, gf)?;
    if combined.is_empty() {
        Ok(None)
    } else {
        Ok(Some(combined))
    }
}

fn fix_ring(ring: &LinearRing, gf: &GeometryFactory) -> GeosResult<Option<Geometry>> {
    if ring.is_empty() {
        return Ok(None);
    }

    let mut cleaned =
        RepeatedPointRemover::remove_repeated_and_invalid_points_seq(ring.coordinates_ro(), 0.0);
    if cleaned.len() < 3 {
        return Ok(None);
    }
    if !cleaned
        .get_xy(0)
        .equals_2d(&cleaned.get_xy(cleaned.len() - 1))
    {
        cleaned.push(cleaned.get_xyzm(0));
    }
    if cleaned.len() < 4 {
        return Ok(None);
    }

    // Fast path: ring is already a valid simple polygon shell
    if Area::of_ring(&cleaned) > 0.0 {
        let clean_ring = gf.create_linear_ring(cleaned.clone())?;
        let candidate = Geometry::Polygon(gf.create_polygon_shell(clean_ring)?);
        if IsValidOp::check_valid(&candidate)? {
            return Ok(Some(candidate));
        }
    }

    let line = Geometry::LineString(gf.create_line_string(cleaned.clone())?);
    let noded = OverlayNGRobust::unary_union(&line)?;
    if noded.is_empty() {
        return Ok(None);
    }

    let mut polygonizer = Polygonizer::new();
    polygonizer.add(&noded)?;
    let faces = polygonizer.get_polygons()?;
    if faces.is_empty() {
        return Ok(None);
    }

    let mut kept = Vec::with_capacity(faces.len());
    for face in faces {
        if face.is_empty() || face.area() == 0.0 {
            continue;
        }
        let Some(interior_pt) =
            InteriorPointArea::from_ref(GeometryRef::Polygon(&face)).get_interior_point_xy()
        else {
            continue;
        };
        if winding_number(interior_pt, &cleaned) != 0 {
            kept.push(Geometry::Polygon(face));
        }
    }

    if kept.is_empty() {
        return Ok(None);
    }

    let repaired = union_polygonal(kept, gf)?;
    if repaired.is_empty() {
        Ok(None)
    } else {
        Ok(Some(repaired))
    }
}

fn union_polygonal(mut geoms: Vec<Geometry>, gf: &GeometryFactory) -> GeosResult<Geometry> {
    if geoms.is_empty() {
        return Ok(Geometry::Polygon(gf.create_empty_polygon(false, false)));
    }
    if geoms.len() == 1 {
        return Ok(geoms.pop().expect("len == 1"));
    }
    let gc = Geometry::GeometryCollection(gf.create_geometry_collection(geoms));
    OverlayNGRobust::unary_union(&gc)
}

/// Computes the exact winding number of closed ring `ring` around `p` using
/// 106-bit DoubleDouble orientation predicates.
fn winding_number(p: CoordinateXY, ring: &CoordinateSequence) -> i32 {
    let n = ring.len();
    if n < 2 {
        return 0;
    }
    let mut wn = 0i32;
    for i in 0..(n - 1) {
        let p0 = ring.get_xy(i);
        let p1 = ring.get_xy(i + 1);
        if p0.y <= p.y {
            if p1.y > p.y && Orientation::index(&p0, &p1, &p) == Orientation::COUNTERCLOCKWISE {
                wn += 1;
            }
        } else if p1.y <= p.y && Orientation::index(&p0, &p1, &p) == Orientation::CLOCKWISE {
            wn -= 1;
        }
    }
    wn
}

// ============================================================================
// SnapOverlayOp
// ============================================================================

/// Performs an overlay operation using common-bit removal and geometry snapping
/// (`geos::operation::overlay::snap::SnapOverlayOp`).
#[derive(Debug, Clone)]
pub struct SnapOverlayOp<'a> {
    geom0: &'a Geometry,
    geom1: &'a Geometry,
    snap_tolerance: f64,
    cbr: Option<CommonBitsRemover>,
}

impl<'a> SnapOverlayOp<'a> {
    /// Performs a snap-overlay operation with `op_code` (`SnapOverlayOp::overlayOp`).
    pub fn overlay_op(
        g0: &Geometry,
        g1: &Geometry,
        op_code: OverlayOpCode,
    ) -> GeosResult<Geometry> {
        let mut op = SnapOverlayOp::new(g0, g1);
        op.get_result_geometry(op_code)
    }

    /// Computes snap-overlay intersection (`SnapOverlayOp::intersection`).
    #[inline]
    pub fn intersection(g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry> {
        Self::overlay_op(g0, g1, OverlayOpCode::Intersection)
    }

    /// Computes snap-overlay union (`SnapOverlayOp::Union`).
    #[inline]
    pub fn union(g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry> {
        Self::overlay_op(g0, g1, OverlayOpCode::Union)
    }

    /// Computes snap-overlay difference (`SnapOverlayOp::difference`).
    #[inline]
    pub fn difference(g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry> {
        Self::overlay_op(g0, g1, OverlayOpCode::Difference)
    }

    /// Computes snap-overlay symmetric difference (`SnapOverlayOp::symDifference`).
    #[inline]
    pub fn sym_difference(g0: &Geometry, g1: &Geometry) -> GeosResult<Geometry> {
        Self::overlay_op(g0, g1, OverlayOpCode::SymDifference)
    }

    /// Creates a new `SnapOverlayOp` for `g0` and `g1`, computing the overlay snap
    /// tolerance automatically (`SnapOverlayOp::SnapOverlayOp`).
    pub fn new(g0: &'a Geometry, g1: &'a Geometry) -> Self {
        let snap_tolerance = GeometrySnapper::compute_overlay_snap_tolerance_pair(g0, g1);
        Self {
            geom0: g0,
            geom1: g1,
            snap_tolerance,
            cbr: None,
        }
    }

    /// Executes the snapped overlay operation and restores common bits to the result
    /// (`SnapOverlayOp::getResultGeometry`).
    pub fn get_result_geometry(&mut self, op_code: OverlayOpCode) -> GeosResult<Geometry> {
        let (snap0, snap1) = self.snap()?;
        let mut result = OverlayNG::overlay(&snap0, &snap1, op_code)?;
        self.prepare_result(&mut result);
        Ok(result)
    }

    fn snap(&mut self) -> GeosResult<(Geometry, Geometry)> {
        let (rem0, rem1) = self.remove_common_bits();
        GeometrySnapper::snap(&rem0, &rem1, self.snap_tolerance)
    }

    fn remove_common_bits(&mut self) -> (Geometry, Geometry) {
        let mut cbr = CommonBitsRemover::new();
        cbr.add(self.geom0);
        cbr.add(self.geom1);

        let mut rem0 = self.geom0.clone();
        cbr.remove_common_bits(&mut rem0);
        let mut rem1 = self.geom1.clone();
        cbr.remove_common_bits(&mut rem1);

        self.cbr = Some(cbr);
        (rem0, rem1)
    }

    fn prepare_result(&self, geom: &mut Geometry) {
        if let Some(ref cbr) = self.cbr {
            cbr.add_common_bits(geom);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::core::{CoordinateXY, PrecisionModel};
    use crate::geom::GeometryFactory;

    fn square(gf: &GeometryFactory, x0: f64, y0: f64, x1: f64, y1: f64) -> Geometry {
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&[
            CoordinateXY::new(x0, y0),
            CoordinateXY::new(x0, y1),
            CoordinateXY::new(x1, y1),
            CoordinateXY::new(x1, y0),
            CoordinateXY::new(x0, y0),
        ]))
        .unwrap()
        .into()
    }

    #[test]
    fn linestring_snapper_vertices_segments_and_closed_rings() {
        // Vertex snapping + segment cracking on an open line
        let src = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
        ]);
        let snap_pts = [
            Coordinate::new(0.1, 0.0),
            Coordinate::new(5.0, 0.2),
            Coordinate::new(10.1, 0.0),
        ];
        let snapper = LineStringSnapper::new(&src, 0.5);
        let out = snapper.snap_to(&snap_pts);
        assert_eq!(out.len(), 3);
        assert_eq!(out.get_xy(0), CoordinateXY::new(0.1, 0.0));
        assert_eq!(out.get_xy(1), CoordinateXY::new(5.0, 0.2));
        assert_eq!(out.get_xy(2), CoordinateXY::new(10.1, 0.0));

        // Closed ring keeps first and last vertex synchronized
        let ring = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(10.0, 10.0),
            CoordinateXY::new(0.0, 10.0),
            CoordinateXY::new(0.0, 0.0),
        ]);
        let ring_snapper = LineStringSnapper::new(&ring, 0.5);
        let ring_out = ring_snapper.snap_to(&[Coordinate::new(0.1, 0.1)]);
        assert_eq!(ring_out.len(), 5);
        assert_eq!(ring_out.get_xy(0), CoordinateXY::new(0.1, 0.1));
        assert_eq!(ring_out.get_xy(4), CoordinateXY::new(0.1, 0.1));

        // Segment projection outside endpoint (pf >= 1.0 and pf <= 0.0) on open & closed lines
        let seg_open = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(5.0, 0.0),
        ]);
        let mut s_open = LineStringSnapper::new(&seg_open, 1.0);
        s_open.set_allow_snapping_to_source_vertices(false);
        let open_end = s_open.snap_to(&[Coordinate::new(5.2, 0.0), Coordinate::new(5.6, 0.0)]);
        assert_eq!(open_end.len(), 3);
        assert_eq!(open_end.get_xy(1), CoordinateXY::new(5.2, 0.0));
        assert_eq!(open_end.get_xy(2), CoordinateXY::new(5.6, 0.0));

        let open_start = s_open.snap_to(&[Coordinate::new(-0.2, 0.0), Coordinate::new(-0.6, 0.0)]);
        assert_eq!(open_start.len(), 3);
        assert_eq!(open_start.get_xy(0), CoordinateXY::new(-0.6, 0.0));
        assert_eq!(open_start.get_xy(1), CoordinateXY::new(-0.2, 0.0));

        // Closed ring pf >= 1.0 / pf <= 0.0 wrapping across start/end vertex
        let ring2 = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(10.0, 10.0),
            CoordinateXY::new(0.0, 10.0),
            CoordinateXY::new(0.0, 0.0),
        ]);
        let ring2_snapper = LineStringSnapper::new(&ring2, 1.0);
        let ring_wrap =
            ring2_snapper.snap_to(&[Coordinate::new(-0.2, -0.2), Coordinate::new(-0.5, -0.1)]);
        assert_eq!(ring_wrap.get_xy(0), ring_wrap.get_xy(ring_wrap.len() - 1));

        // allow_snapping_to_source_vertices: false aborts segment seek when snapPt is a vertex,
        // true continues checking other segments
        let self_close = CoordinateSequence::from_xy(&[
            CoordinateXY::new(0.0, 0.0),
            CoordinateXY::new(10.0, 0.0),
            CoordinateXY::new(10.0, 0.2),
            CoordinateXY::new(5.0, 0.2),
        ]);
        let no_self = LineStringSnapper::new(&self_close, 0.5);
        let res_no_self = no_self.snap_to(&[Coordinate::new(5.0, 0.2)]);
        assert_eq!(res_no_self.len(), 4);

        let mut allow_self = LineStringSnapper::new(&self_close, 0.5);
        allow_self.set_allow_snapping_to_source_vertices(true);
        let res_allow_self = allow_self.snap_to(&[Coordinate::new(5.0, 0.2)]);
        assert_eq!(res_allow_self.len(), 5);
        assert_eq!(res_allow_self.get_xy(1), CoordinateXY::new(5.0, 0.2));

        // Empty and single-point sequences are handled safely
        let empty = CoordinateSequence::xy(0);
        assert!(LineStringSnapper::new(&empty, 1.0)
            .snap_to(&[Coordinate::new(0.0, 0.0)])
            .is_empty());
        let single = CoordinateSequence::from_xy(&[CoordinateXY::new(0.0, 0.0)]);
        let single_out = LineStringSnapper::new(&single, 1.0).snap_to(&[Coordinate::new(0.2, 0.3)]);
        assert_eq!(single_out.len(), 1);
        assert_eq!(single_out.get_xy(0), CoordinateXY::new(0.2, 0.3));
    }

    #[test]
    fn multithreaded_snap_overlay_determinism() {
        let run = || {
            let gf = GeometryFactory::new();
            let a = square(&gf, 100_000.0, 200_000.0, 100_010.0, 200_010.0);
            let b = square(&gf, 100_005.0, 200_005.0, 100_015.0, 200_015.0);
            let (sa, sb) = GeometrySnapper::snap(&a, &b, 0.01).unwrap();
            let inter = SnapOverlayOp::intersection(&a, &b).unwrap();
            (sa.area(), sb.area(), inter.area(), inter.num_points())
        };
        let baseline = run();
        std::thread::scope(|s| {
            let handles: Vec<_> = (0..4).map(|_| s.spawn(run)).collect();
            for h in handles {
                assert_eq!(h.join().unwrap(), baseline);
            }
        });
    }

    #[test]
    fn geometry_snapper_pair_tolerances_and_curved_rejection() {
        let gf = GeometryFactory::new();
        let a = square(&gf, 0.0, 0.0, 10.0, 10.0);
        let b = square(&gf, 10.05, 0.0, 20.0, 10.0);

        let (sa, sb) = GeometrySnapper::snap(&a, &b, 0.1).unwrap();
        assert_eq!(sa.envelope_internal().max_x(), 10.05);
        assert_eq!(sb.envelope_internal().min_x(), 10.05);

        // Size-based and fixed-PM overlay snap tolerances
        let size_tol = GeometrySnapper::compute_size_based_snap_tolerance(&a);
        assert!((size_tol - 10.0 * 1e-9).abs() < 1e-20);

        let gf_fixed = GeometryFactory::with_precision_model(PrecisionModel::fixed(10.0));
        let fixed_poly = square(&gf_fixed, 0.0, 0.0, 10.0, 10.0);
        let fixed_tol = GeometrySnapper::compute_overlay_snap_tolerance(&fixed_poly);
        assert!((fixed_tol - (0.1 * 2.0 / 1.415)).abs() < 1e-12);

        // Rejects curved geometries cleanly
        let arc: Geometry = gf
            .create_circular_string(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(1.0, 1.0),
                CoordinateXY::new(2.0, 0.0),
            ]))
            .unwrap()
            .into();
        assert!(GeometrySnapper::new(&arc).is_err());

        // Self-snapping with clean_result=true produces a valid polygon
        let bowtie: Geometry = gf
            .create_polygon_from_sequence(CoordinateSequence::from_xy(&[
                CoordinateXY::new(0.0, 0.0),
                CoordinateXY::new(10.0, 10.0),
                CoordinateXY::new(10.0, 0.0),
                CoordinateXY::new(0.0, 10.0),
                CoordinateXY::new(0.0, 0.0),
            ]))
            .unwrap()
            .into();
        let cleaned = GeometrySnapper::snap_geom_to_self(&bowtie, 0.01, true).unwrap();
        assert!(IsValidOp::check_valid(&cleaned).unwrap());
        assert!((cleaned.area() - 50.0).abs() < 1e-9);
    }

    #[test]
    fn snap_overlay_op_boolean_operations() {
        let gf = GeometryFactory::new();
        let a = square(&gf, 1_000_000.0, 2_000_000.0, 1_000_010.0, 2_000_010.0);
        let b = square(&gf, 1_000_005.0, 2_000_005.0, 1_000_015.0, 2_000_015.0);

        let inter = SnapOverlayOp::intersection(&a, &b).unwrap();
        assert!((inter.area() - 25.0).abs() < 1e-9);
        assert!((inter.envelope_internal().min_x() - 1_000_005.0).abs() < 1e-9);

        let uni = SnapOverlayOp::union(&a, &b).unwrap();
        assert!((uni.area() - 175.0).abs() < 1e-9);

        let diff = SnapOverlayOp::difference(&a, &b).unwrap();
        assert!((diff.area() - 75.0).abs() < 1e-9);

        let sym = SnapOverlayOp::sym_difference(&a, &b).unwrap();
        assert!((sym.area() - 150.0).abs() < 1e-9);
    }

    fn ring_poly(gf: &GeometryFactory, coords: &[(f64, f64)]) -> Polygon {
        let pts: Vec<CoordinateXY> = coords
            .iter()
            .map(|&(x, y)| CoordinateXY::new(x, y))
            .collect();
        gf.create_polygon_from_sequence(CoordinateSequence::from_xy(&pts))
            .unwrap()
    }

    fn poly_with_holes(
        gf: &GeometryFactory,
        shell: &[(f64, f64)],
        holes: &[&[(f64, f64)]],
    ) -> Geometry {
        let shell_pts: Vec<CoordinateXY> = shell
            .iter()
            .map(|&(x, y)| CoordinateXY::new(x, y))
            .collect();
        let shell_ring = gf
            .create_linear_ring(CoordinateSequence::from_xy(&shell_pts))
            .unwrap();
        let hole_rings = holes
            .iter()
            .map(|h| {
                let h_pts: Vec<CoordinateXY> =
                    h.iter().map(|&(x, y)| CoordinateXY::new(x, y)).collect();
                gf.create_linear_ring(CoordinateSequence::from_xy(&h_pts))
                    .unwrap()
            })
            .collect();
        gf.create_polygon(shell_ring, hole_rings).unwrap().into()
    }

    #[test]
    fn snap_to_self_clean_merges_overlapping_and_edge_sharing_multipolygons() {
        let gf = GeometryFactory::new();

        // Two squares snapped across a narrow gap so they share a 1D boundary edge
        let adjacent_mp: Geometry = gf
            .create_multi_polygon(vec![
                ring_poly(
                    &gf,
                    &[
                        (0.0, 0.0),
                        (10.0, 0.0),
                        (10.0, 10.0),
                        (0.0, 10.0),
                        (0.0, 0.0),
                    ],
                ),
                ring_poly(
                    &gf,
                    &[
                        (10.05, 0.0),
                        (20.0, 0.0),
                        (20.0, 10.0),
                        (10.05, 10.0),
                        (10.05, 0.0),
                    ],
                ),
            ])
            .into();
        let cleaned_adj = GeometrySnapper::snap_geom_to_self(&adjacent_mp, 0.1, true).unwrap();
        assert!(IsValidOp::check_valid(&cleaned_adj).unwrap());
        assert_eq!(cleaned_adj.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((cleaned_adj.area() - 200.0).abs() < 1e-9);

        // Two overlapping squares in a MultiPolygon must merge rather than emit
        // edge-sharing elementary faces or punch a hole in the overlap
        let overlapping_mp: Geometry = gf
            .create_multi_polygon(vec![
                ring_poly(
                    &gf,
                    &[
                        (0.0, 0.0),
                        (10.0, 0.0),
                        (10.0, 10.0),
                        (0.0, 10.0),
                        (0.0, 0.0),
                    ],
                ),
                ring_poly(
                    &gf,
                    &[
                        (5.0, 0.0),
                        (15.0, 0.0),
                        (15.0, 10.0),
                        (5.0, 10.0),
                        (5.0, 0.0),
                    ],
                ),
            ])
            .into();
        let cleaned_ov = GeometrySnapper::snap_geom_to_self(&overlapping_mp, 0.01, true).unwrap();
        assert!(IsValidOp::check_valid(&cleaned_ov).unwrap());
        assert_eq!(cleaned_ov.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((cleaned_ov.area() - 150.0).abs() < 1e-9);
    }

    #[test]
    fn snap_to_self_clean_preserves_shell_vs_hole_semantics() {
        let gf = GeometryFactory::new();

        // Hole protruding outside shell: exterior lobe [10..12]x[4..6] must be discarded,
        // NOT turned into a filled face; interior cut [4..10]x[4..6] (area 12) removed from 100.
        let protruding_hole = poly_with_holes(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
            &[&[(4.0, 4.0), (4.0, 6.0), (12.0, 6.0), (12.0, 4.0), (4.0, 4.0)]],
        );
        let cleaned_protruding =
            GeometrySnapper::snap_geom_to_self(&protruding_hole, 0.01, true).unwrap();
        assert!(IsValidOp::check_valid(&cleaned_protruding).unwrap());
        assert_eq!(
            cleaned_protruding.geometry_type_id(),
            GeometryTypeId::Polygon
        );
        assert!((cleaned_protruding.area() - 88.0).abs() < 1e-9);
        assert!(cleaned_protruding.envelope_internal().max_x() <= 10.0 + 1e-9);

        // Hole whose right edge snaps onto the shell's right edge (sharing a 1D segment)
        let snapping_hole = poly_with_holes(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 4.0),
                (10.0, 6.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
            &[&[(4.0, 4.0), (4.0, 6.0), (9.95, 6.0), (9.95, 4.0), (4.0, 4.0)]],
        );
        let cleaned_touch = GeometrySnapper::snap_geom_to_self(&snapping_hole, 0.1, true).unwrap();
        assert!(IsValidOp::check_valid(&cleaned_touch).unwrap());
        assert_eq!(cleaned_touch.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((cleaned_touch.area() - 88.0).abs() < 1e-9);

        // Disjoint exterior hole is converted to a shell and unioned (GeometryFixer::classifyHoles)
        let disjoint_hole = poly_with_holes(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
            &[&[
                (20.0, 0.0),
                (20.0, 4.0),
                (24.0, 4.0),
                (24.0, 0.0),
                (20.0, 0.0),
            ]],
        );
        let cleaned_disjoint =
            GeometrySnapper::snap_geom_to_self(&disjoint_hole, 0.01, true).unwrap();
        assert!(IsValidOp::check_valid(&cleaned_disjoint).unwrap());
        assert_eq!(
            cleaned_disjoint.geometry_type_id(),
            GeometryTypeId::MultiPolygon
        );
        assert!((cleaned_disjoint.area() - 116.0).abs() < 1e-9);
    }

    #[test]
    fn snap_to_self_clean_repairs_self_overlapping_and_pinched_rings() {
        let gf = GeometryFactory::new();

        // U-shape with a zero-width interior slit whose tip snaps onto the bottom edge,
        // forming a shared 1D interior chord (5,0.05)-(5,10) between left and right halves
        let pinched_u: Geometry = ring_poly(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (5.0, 10.0),
                (5.0, 0.05),
                (5.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
        )
        .into();
        let cleaned_u = GeometrySnapper::snap_geom_to_self(&pinched_u, 0.1, true).unwrap();
        assert!(IsValidOp::check_valid(&cleaned_u).unwrap());
        assert_eq!(cleaned_u.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((cleaned_u.area() - 100.0).abs() < 1e-9);

        // Ring with an exact shared 1D interior chord (5,0)-(5,10) dissolves cleanly to [0,10]^2
        let shared_chord: Geometry = ring_poly(
            &gf,
            &[
                (0.0, 0.0),
                (5.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (5.0, 10.0),
                (5.0, 0.0),
                (5.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
        )
        .into();
        let cleaned_chord = fix_polygonal_geometry(&shared_chord).unwrap();
        assert!(IsValidOp::check_valid(&cleaned_chord).unwrap());
        assert_eq!(cleaned_chord.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((cleaned_chord.area() - 100.0).abs() < 1e-9);

        // Self-overlapping ring with double-wrapped overlap lobe [4..6]x[4..10]
        let overlap_loop: Geometry = ring_poly(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (4.0, 10.0),
                (4.0, 4.0),
                (6.0, 4.0),
                (6.0, 12.0),
                (0.0, 12.0),
                (0.0, 0.0),
            ],
        )
        .into();
        let cleaned_loop = GeometrySnapper::snap_geom_to_self(&overlap_loop, 0.01, true).unwrap();
        assert!(IsValidOp::check_valid(&cleaned_loop).unwrap());
        assert_eq!(cleaned_loop.geometry_type_id(), GeometryTypeId::Polygon);
        assert!((cleaned_loop.area() - 112.0).abs() < 1e-9);

        // Self-touching inward CW loop creates a hole (area 100 - 15 = 85)
        let inward_hole: Geometry = ring_poly(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (5.0, 10.0),
                (8.0, 5.0),
                (2.0, 5.0),
                (5.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
        )
        .into();
        let cleaned_inward_hole =
            GeometrySnapper::snap_geom_to_self(&inward_hole, 0.01, true).unwrap();
        assert!(IsValidOp::check_valid(&cleaned_inward_hole).unwrap());
        assert!((cleaned_inward_hole.area() - 85.0).abs() < 1e-9);

        // Self-touching inward CCW double-wrapped loop stays solid (area 100)
        let inward_double: Geometry = ring_poly(
            &gf,
            &[
                (0.0, 0.0),
                (10.0, 0.0),
                (10.0, 10.0),
                (5.0, 10.0),
                (2.0, 5.0),
                (8.0, 5.0),
                (5.0, 10.0),
                (0.0, 10.0),
                (0.0, 0.0),
            ],
        )
        .into();
        let cleaned_inward_double =
            GeometrySnapper::snap_geom_to_self(&inward_double, 0.01, true).unwrap();
        assert!(IsValidOp::check_valid(&cleaned_inward_double).unwrap());
        assert!((cleaned_inward_double.area() - 100.0).abs() < 1e-9);
    }
}
