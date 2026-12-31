//! Polygonal coverage cleaning (`geos::coverage::CoverageCleaner`,
//! `GEOSCoverageCleanParams`, `GEOSOverlapMerge`) matching GEOS 3.15.1.

use std::collections::BTreeMap;

use crate::algorithm::{
    IndexedPointInAreaLocator, InteriorPoint, MaximumInscribedCircle, PointOnGeometryLocator,
};
use crate::core::{CoordinateSequence, Envelope, GeosError, GeosResult, Location};
use crate::geom::{
    Geometry, GeometryFactory, LineString, LinearRing, Polygon, RepeatedPointRemover,
};
use crate::index::TemplateSTRtree;
use crate::noding::{
    ContextData, FastNodingValidator, IteratedNoder, MCIndexNoder, NodedSegmentString, Noder,
    SegmentString, SnappingNoder,
};
use crate::overlay::{CascadedPolygonUnion, CoverageUnion as OverlayCoverageUnion};
use crate::planargraph::LineDissolver;
use crate::polygonize::Polygonizer;
use crate::valid::IsValidOp;

use crate::ops::geometry_fixer::GeometryFixer;

use super::edges::{is_polygonal_geom, CoverageElements, UndirectedSegKey};

/// Strategy for selecting which parent polygon receives an overlapping area
/// during coverage cleaning (`enum GEOSOverlapMerge` in GEOS 3.15.1).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[repr(i32)]
pub enum OverlapMergeStrategy {
    /// Merge overlap with the parent polygon sharing the longest border (`0`, default).
    #[default]
    LongestBorder = 0,
    /// Merge overlap with the parent polygon having the largest area (`1`).
    MaxArea = 1,
    /// Merge overlap with the parent polygon having the smallest area (`2`).
    MinArea = 2,
    /// Merge overlap with the parent polygon having the lowest input index (`3`).
    MinIndex = 3,
}

impl OverlapMergeStrategy {
    /// Converts a C-API integer strategy code (`0..=3`) into [`OverlapMergeStrategy`].
    pub fn from_i32(value: i32) -> GeosResult<Self> {
        match value {
            0 => Ok(Self::LongestBorder),
            1 => Ok(Self::MaxArea),
            2 => Ok(Self::MinArea),
            3 => Ok(Self::MinIndex),
            _ => Err(GeosError::illegal_argument(format!(
                "Invalid overlapMergeStrategy: {value}"
            ))),
        }
    }

    /// Returns the C-API integer code (`0..=3`).
    #[inline]
    pub const fn as_i32(self) -> i32 {
        self as i32
    }
}

/// Snapping tolerance mode for [`CoverageCleanParams`], replacing C-API sentinel floats
/// (`< 0.0` = automatic, `0.0` = disabled, `> 0.0` = explicit distance).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum SnappingDistance {
    /// Automatic tolerance derived from the input extent (`extent / 1e8`, default).
    #[default]
    Auto,
    /// Disable boundary snapping.
    Disabled,
    /// Explicit positive snapping distance.
    Distance(f64),
}

impl SnappingDistance {
    /// Converts a GEOS C-API floating-point snapping distance sentinel into [`SnappingDistance`].
    ///
    /// Rejects non-finite values (`NaN`, `+inf`, `-inf`).
    pub fn from_raw(value: f64) -> GeosResult<Self> {
        if !value.is_finite() {
            return Err(GeosError::illegal_argument(
                "snappingDistance must be finite",
            ));
        }
        if value < 0.0 {
            Ok(Self::Auto)
        } else if value == 0.0 {
            Ok(Self::Disabled)
        } else {
            Ok(Self::Distance(value))
        }
    }

    /// Converts this snapping mode to its raw GEOS sentinel float (`-1.0`, `0.0`, or `d > 0.0`).
    ///
    /// Rejects non-finite or non-positive values in [`SnappingDistance::Distance`]
    /// (use [`SnappingDistance::Disabled`] for `0.0` and [`SnappingDistance::Auto`] for automatic).
    pub fn to_raw(self) -> GeosResult<f64> {
        match self {
            Self::Auto => Ok(-1.0),
            Self::Disabled => Ok(0.0),
            Self::Distance(d) => {
                if !d.is_finite() || d <= 0.0 {
                    return Err(GeosError::illegal_argument(
                        "SnappingDistance::Distance must be strictly positive and finite",
                    ));
                }
                Ok(d)
            }
        }
    }
}

/// Parameters controlling coverage cleaning (`GEOSCoverageCleanParams` in GEOS 3.15.1).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CoverageCleanParams {
    snapping_distance: f64,
    gap_maximum_width: f64,
    overlap_merge_strategy: OverlapMergeStrategy,
}

impl Default for CoverageCleanParams {
    #[inline]
    fn default() -> Self {
        Self {
            snapping_distance: -1.0,
            gap_maximum_width: 0.0,
            overlap_merge_strategy: OverlapMergeStrategy::LongestBorder,
        }
    }
}

impl CoverageCleanParams {
    /// Creates default parameters (`SnappingDistance::Auto`, `gap_maximum_width = 0.0`,
    /// `overlap_merge_strategy = LongestBorder`).
    #[inline]
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Returns the raw GEOS snapping distance sentinel (`< 0.0` = auto, `0.0` = disabled, `> 0.0` = explicit).
    #[inline]
    #[must_use]
    pub const fn snapping_distance(&self) -> f64 {
        self.snapping_distance
    }

    /// Returns the maximum width of enclosed gaps to merge (`0.0` = disabled).
    #[inline]
    #[must_use]
    pub const fn gap_maximum_width(&self) -> f64 {
        self.gap_maximum_width
    }

    /// Returns the configured [`OverlapMergeStrategy`].
    #[inline]
    #[must_use]
    pub const fn overlap_merge_strategy(&self) -> OverlapMergeStrategy {
        self.overlap_merge_strategy
    }

    /// Sets `snapping_distance` (`0.0` disables snapping, `< 0.0` uses automatic default).
    pub fn set_snapping_distance(&mut self, snapping_distance: f64) -> GeosResult<()> {
        if !snapping_distance.is_finite() {
            return Err(GeosError::illegal_argument(
                "snappingDistance must be finite",
            ));
        }
        self.snapping_distance = snapping_distance;
        Ok(())
    }

    /// Builder-style setter for `snapping_distance`.
    pub fn with_snapping_distance(mut self, snapping_distance: f64) -> GeosResult<Self> {
        self.set_snapping_distance(snapping_distance)?;
        Ok(self)
    }

    /// Returns the typed [`SnappingDistance`] mode corresponding to `self.snapping_distance`.
    #[inline]
    #[must_use]
    pub fn snapping(&self) -> SnappingDistance {
        if self.snapping_distance < 0.0 {
            SnappingDistance::Auto
        } else if self.snapping_distance == 0.0 {
            SnappingDistance::Disabled
        } else {
            SnappingDistance::Distance(self.snapping_distance)
        }
    }

    /// Sets the snapping tolerance using a typed [`SnappingDistance`].
    pub fn set_snapping(&mut self, snapping: SnappingDistance) -> GeosResult<()> {
        self.snapping_distance = snapping.to_raw()?;
        Ok(())
    }

    /// Builder-style setter using a typed [`SnappingDistance`].
    pub fn with_snapping(mut self, snapping: SnappingDistance) -> GeosResult<Self> {
        self.set_snapping(snapping)?;
        Ok(self)
    }

    /// Sets `gap_maximum_width` (`0.0` disables gap merging; negative values clamp to `0.0`).
    pub fn set_gap_maximum_width(&mut self, gap_maximum_width: f64) -> GeosResult<()> {
        if !gap_maximum_width.is_finite() {
            return Err(GeosError::illegal_argument(
                "gapMaximumWidth must be finite",
            ));
        }
        self.gap_maximum_width = if gap_maximum_width < 0.0 {
            0.0
        } else {
            gap_maximum_width
        };
        Ok(())
    }

    /// Builder-style setter for `gap_maximum_width`.
    pub fn with_gap_maximum_width(mut self, gap_maximum_width: f64) -> GeosResult<Self> {
        self.set_gap_maximum_width(gap_maximum_width)?;
        Ok(self)
    }

    /// Sets `overlap_merge_strategy`.
    #[inline]
    pub fn set_overlap_merge_strategy(&mut self, strategy: OverlapMergeStrategy) {
        self.overlap_merge_strategy = strategy;
    }

    /// Sets `overlap_merge_strategy` from a C-API integer code (`0..=3`).
    pub fn set_overlap_merge_strategy_i32(&mut self, strategy: i32) -> GeosResult<()> {
        self.overlap_merge_strategy = OverlapMergeStrategy::from_i32(strategy)?;
        Ok(())
    }

    /// Builder-style setter for `overlap_merge_strategy`.
    #[inline]
    #[must_use]
    pub fn with_overlap_merge_strategy(mut self, strategy: OverlapMergeStrategy) -> Self {
        self.overlap_merge_strategy = strategy;
        self
    }
}

/// Cleans a dirty polygonal coverage by snapping/noding boundaries, resolving
/// overlaps according to an [`OverlapMergeStrategy`], and optionally merging narrow
/// enclosed gaps (`geos::coverage::CoverageCleaner`, `GEOSCoverageCleanWithParams_r`).
#[derive(Debug)]
pub struct CoverageCleaner<'a> {
    coverage: Vec<&'a Geometry>,
    params: CoverageCleanParams,
    result: Vec<Geometry>,
    overlaps: Vec<Polygon>,
    merged_gaps: Vec<Polygon>,
}

impl<'a> CoverageCleaner<'a> {
    /// C-API constant for longest-border overlap merge (`0`).
    pub const MERGE_LONGEST_BORDER: i32 = OverlapMergeStrategy::LongestBorder as i32;
    /// C-API constant for maximum-area overlap merge (`1`).
    pub const MERGE_MAX_AREA: i32 = OverlapMergeStrategy::MaxArea as i32;
    /// C-API constant for minimum-area overlap merge (`2`).
    pub const MERGE_MIN_AREA: i32 = OverlapMergeStrategy::MinArea as i32;
    /// C-API constant for minimum-index overlap merge (`3`).
    pub const MERGE_MIN_INDEX: i32 = OverlapMergeStrategy::MinIndex as i32;

    /// Extent divisor used when `snapping_distance < 0.0` (matches GEOS 3.15.1 `1e8`).
    const DEFAULT_SNAPPING_DISTANCE_FACTOR: f64 = 1.0e8;

    /// Creates a new [`CoverageCleaner`] with default [`CoverageCleanParams`].
    pub fn new(coverage: &[&'a Geometry]) -> Self {
        Self {
            coverage: coverage.to_vec(),
            params: CoverageCleanParams::default(),
            result: Vec::new(),
            overlaps: Vec::new(),
            merged_gaps: Vec::new(),
        }
    }

    /// Sets all cleaner parameters at once.
    pub fn set_params(&mut self, params: CoverageCleanParams) -> GeosResult<()> {
        self.set_snapping_distance(params.snapping_distance)?;
        self.set_gap_maximum_width(params.gap_maximum_width)?;
        self.set_overlap_merge_strategy(params.overlap_merge_strategy);
        Ok(())
    }

    /// Sets the snapping distance (`< 0.0` auto, `0.0` off, `> 0.0` explicit).
    pub fn set_snapping_distance(&mut self, snapping_distance: f64) -> GeosResult<()> {
        self.params.set_snapping_distance(snapping_distance)
    }

    /// Sets the maximum width (MIC diameter) of enclosed gaps to merge.
    pub fn set_gap_maximum_width(&mut self, gap_maximum_width: f64) -> GeosResult<()> {
        self.params.set_gap_maximum_width(gap_maximum_width)
    }

    /// Sets the overlap merge strategy.
    #[inline]
    pub fn set_overlap_merge_strategy(&mut self, strategy: OverlapMergeStrategy) {
        self.params.set_overlap_merge_strategy(strategy);
    }

    /// Sets the overlap merge strategy from a C-API integer (`0..=3`).
    pub fn set_overlap_merge_strategy_i32(&mut self, strategy: i32) -> GeosResult<()> {
        self.params.set_overlap_merge_strategy_i32(strategy)
    }

    /// Returns the cleaned coverage geometries in original input order (after [`Self::clean`]).
    #[inline]
    pub fn result(&self) -> &[Geometry] {
        &self.result
    }

    /// Consumes the cleaner and returns the cleaned coverage geometries.
    #[inline]
    pub fn into_result(self) -> Vec<Geometry> {
        self.result
    }

    /// Returns the overlapping face polygons discovered during cleaning.
    #[inline]
    pub fn overlaps(&self) -> &[Polygon] {
        &self.overlaps
    }

    /// Returns the narrow gap polygons that were merged into adjacent polygons.
    #[inline]
    pub fn merged_gaps(&self) -> &[Polygon] {
        &self.merged_gaps
    }

    /// Executes the coverage cleaning pipeline.
    pub fn clean(&mut self) -> GeosResult<()> {
        self.result.clear();
        self.overlaps.clear();
        self.merged_gaps.clear();

        let n = self.coverage.len();
        if n == 0 {
            return Ok(());
        }

        let gf = self.coverage[0].factory();

        // Step 1: Validate input types and repair any individually invalid polygons for reliable PIP.
        let mut prepared_inputs: Vec<Option<Geometry>> = Vec::with_capacity(n);
        let mut input_areas: Vec<f64> = vec![0.0; n];
        let mut input_srids: Vec<i32> = Vec::with_capacity(n);
        let mut extent = Envelope::new();

        for &geom in &self.coverage {
            input_srids.push(geom.srid());
            if geom.is_empty() {
                if !is_polygonal_geom(geom) && !geom.is_collection() {
                    return Err(GeosError::illegal_argument(
                        "Coverage cleaner requires polygonal geometries",
                    ));
                }
                prepared_inputs.push(None);
                continue;
            }
            if !is_polygonal_geom(geom) {
                return Err(GeosError::illegal_argument(
                    "Coverage cleaner requires polygonal geometries",
                ));
            }
            let valid_geom = if IsValidOp::check_valid(geom)? {
                geom.clone()
            } else {
                let fixed = GeometryFixer::fix(geom)?;
                if fixed.is_empty() || !is_polygonal_geom(&fixed) {
                    prepared_inputs.push(None);
                    continue;
                }
                fixed
            };
            extent.expand_to_include_envelope(valid_geom.envelope_internal());
            input_areas[prepared_inputs.len()] = valid_geom.area();
            prepared_inputs.push(Some(valid_geom));
        }

        // Step 2: Extract ring linework from all non-empty polygons.
        let mut seg_strings: Vec<NodedSegmentString> = Vec::new();
        for (idx, opt_g) in prepared_inputs.iter().enumerate() {
            if let Some(g) = opt_g {
                extract_ring_segment_strings(g, idx, &mut seg_strings);
            }
        }

        if seg_strings.is_empty() {
            for srid in input_srids {
                let mut empty: Geometry = gf.create_empty_polygon(false, false).into();
                empty.set_srid(srid);
                self.result.push(empty);
            }
            return Ok(());
        }

        // Step 3: Node linework (with SnappingNoder when snap_dist > 0, else MCIndexNoder).
        let snap_dist = compute_snapping_distance(self.params.snapping_distance, &extent);
        let noded_substrings = node_coverage_segments(seg_strings, snap_dist)?;

        // Step 4: Dissolve duplicate noded segments and polygonize into minimal faces.
        let faces = polygonize_noded_substrings(&noded_substrings, &gf)?;

        // Step 5: Build face adjacency graph with exact shared border lengths.
        let face_adj = build_face_adjacency(&faces);

        // Step 6: Classify every face against input polygons via STRtree + IndexedPointInAreaLocator.
        let mut input_tree = TemplateSTRtree::<usize>::with_capacities(10, n)?;
        for (i, opt_g) in prepared_inputs.iter().enumerate() {
            if let Some(g) = opt_g {
                input_tree.insert(g.envelope_internal(), i);
            }
        }
        input_tree.build();

        let mut locators: Vec<Option<IndexedPointInAreaLocator>> = (0..n).map(|_| None).collect();
        let mut owner: Vec<Option<usize>> = vec![None; faces.len()];
        let mut overlap_entries: Vec<(usize, Vec<usize>)> = Vec::new();
        let mut gap_faces: Vec<usize> = Vec::new();

        for (f_idx, face) in faces.iter().enumerate() {
            let face_geom: Geometry = face.clone().into();
            let int_pt = InteriorPoint::get_interior_point(&face_geom)?;
            let Some(coord) = int_pt.coordinate() else {
                continue;
            };
            let pt_env = Envelope::from_coord(&coord);
            let mut candidates: Vec<usize> = input_tree
                .query_built_to_vec(&pt_env)
                .into_iter()
                .copied()
                .collect();
            candidates.sort_unstable();

            let mut parents = Vec::new();
            for k in candidates {
                let Some(ref g) = prepared_inputs[k] else {
                    continue;
                };
                if locators[k].is_none() {
                    locators[k] = Some(IndexedPointInAreaLocator::new(g)?);
                }
                if locators[k]
                    .as_ref()
                    .expect("initialized above")
                    .locate(&coord)
                    == Location::Interior
                {
                    parents.push(k);
                }
            }

            match parents.len() {
                0 => gap_faces.push(f_idx),
                1 => owner[f_idx] = Some(parents[0]),
                _ => {
                    self.overlaps.push(face.clone());
                    overlap_entries.push((f_idx, parents));
                }
            }
        }

        // Step 7: Resolve overlaps according to overlap_merge_strategy.
        merge_overlaps(
            &overlap_entries,
            &face_adj,
            &input_areas,
            self.params.overlap_merge_strategy,
            &mut owner,
        );

        // Step 8: Merge narrow enclosed gaps (MIC diameter <= gap_maximum_width) by longest border.
        if self.params.gap_maximum_width > 0.0 && !gap_faces.is_empty() {
            let max_radius = self.params.gap_maximum_width / 2.0;
            let mut narrow_gaps = Vec::new();
            for f_idx in gap_faces {
                let face_geom: Geometry = faces[f_idx].clone().into();
                if MaximumInscribedCircle::is_radius_within_of(&face_geom, max_radius)? {
                    narrow_gaps.push(f_idx);
                }
            }
            merge_narrow_gaps(
                &narrow_gaps,
                &faces,
                &face_adj,
                &mut owner,
                &mut self.merged_gaps,
            );
        }

        // Step 9: Assemble cleaned polygons in input order, merging adjacent faces per owner.
        let mut grouped: Vec<Vec<Polygon>> = vec![Vec::new(); n];
        for (f_idx, face) in faces.into_iter().enumerate() {
            if let Some(k) = owner[f_idx] {
                grouped[k].push(face);
            }
        }

        self.result = Vec::with_capacity(n);
        for (k, mut poly_list) in grouped.into_iter().enumerate() {
            let srid = input_srids[k];
            let mut geom: Geometry = match poly_list.len() {
                0 => gf.create_empty_polygon(false, false).into(),
                1 => poly_list.pop().expect("len == 1").into(),
                _ => {
                    let mp = gf.create_multi_polygon(poly_list);
                    let mp_geom: Geometry = mp.clone().into();
                    match OverlayCoverageUnion::geom_union(&mp_geom) {
                        Ok(u) => u,
                        Err(_) => match CascadedPolygonUnion::union_multi_polygon(&mp)? {
                            Some(u) => u,
                            None => gf.create_empty_polygon(false, false).into(),
                        },
                    }
                }
            };
            geom.set_srid(srid);
            self.result.push(geom);
        }

        Ok(())
    }
}

impl CoverageCleaner<'_> {
    /// Static convenience wrapper cleaning a slice of geometries.
    pub fn clean_slice(
        coverage: &[&Geometry],
        params: Option<&CoverageCleanParams>,
    ) -> GeosResult<Vec<Geometry>> {
        let mut cleaner = CoverageCleaner::new(coverage);
        if let Some(p) = params {
            cleaner.set_params(*p)?;
        }
        cleaner.clean()?;
        Ok(cleaner.into_result())
    }

    /// C-API compatible wrapper matching `GEOSCoverageClean_r` / `GEOSCoverageCleanWithParams_r`.
    ///
    /// Expects a collection geometry (`GeometryCollection` or `MultiPolygon`). Returns
    /// a `GeometryCollection` with the same number of polygons in input order (collapsed
    /// polygons become `POLYGON EMPTY`), preserving input SRID.
    pub fn clean_collection(
        input: &Geometry,
        params: Option<&CoverageCleanParams>,
    ) -> GeosResult<Geometry> {
        let elems = CoverageElements::from_collection(input)?;
        let refs = elems.as_refs();
        let cleaned = Self::clean_slice(&refs, params)?;
        let gf = input.factory();
        let mut col: Geometry = gf.create_geometry_collection(cleaned).into();
        col.set_srid(input.srid());
        Ok(col)
    }
}

// ============================================================================
// Internal helpers
// ============================================================================

fn compute_snapping_distance(configured: f64, extent: &Envelope) -> f64 {
    if configured >= 0.0 {
        return configured;
    }
    if extent.is_null() {
        return 0.0;
    }
    let diam = extent.diameter();
    if diam > 0.0 && diam.is_finite() {
        diam / CoverageCleaner::DEFAULT_SNAPPING_DISTANCE_FACTOR
    } else {
        0.0
    }
}

fn push_ring_segment_string(ring: &LinearRing, elem_idx: usize, out: &mut Vec<NodedSegmentString>) {
    let raw = ring.coordinates_ro();
    if raw.len() < 4 {
        return;
    }
    let cleaned = RepeatedPointRemover::remove_repeated_points_seq(raw, 0.0);
    if cleaned.len() < 4 {
        return;
    }
    out.push(NodedSegmentString::from_sequence(
        cleaned,
        false,
        false,
        ContextData::index(elem_idx),
    ));
}

fn extract_ring_segment_strings(
    geom: &Geometry,
    elem_idx: usize,
    out: &mut Vec<NodedSegmentString>,
) {
    match geom {
        Geometry::Polygon(p) => {
            if !p.is_empty() {
                push_ring_segment_string(p.exterior_ring(), elem_idx, out);
                for h in 0..p.num_interior_rings() {
                    if let Some(hole) = p.interior_ring_n(h) {
                        push_ring_segment_string(hole, elem_idx, out);
                    }
                }
            }
        }
        Geometry::MultiPolygon(mp) => {
            for p in mp.geometries() {
                if !p.is_empty() {
                    push_ring_segment_string(p.exterior_ring(), elem_idx, out);
                    for h in 0..p.num_interior_rings() {
                        if let Some(hole) = p.interior_ring_n(h) {
                            push_ring_segment_string(hole, elem_idx, out);
                        }
                    }
                }
            }
        }
        _ => {}
    }
}

fn node_coverage_segments(
    seg_strings: Vec<NodedSegmentString>,
    snap_dist: f64,
) -> GeosResult<Vec<NodedSegmentString>> {
    if snap_dist > 0.0 {
        let mut snap_noder = SnappingNoder::new(snap_dist);
        snap_noder.compute_nodes(seg_strings)?;
        let noded = snap_noder.get_noded_substrings()?;
        if FastNodingValidator::new(&noded).check_valid().is_ok() {
            return Ok(noded);
        }
        // Fallback pass to resolve any residual floating-point crossings created by snapping.
        let mut iter_noder = IteratedNoder::floating();
        iter_noder.compute_nodes(noded)?;
        return iter_noder.get_noded_substrings();
    }

    let mut mc = MCIndexNoder::new();
    mc.compute_nodes(seg_strings)?;
    let noded = Noder::get_noded_substrings(&mut mc)?;
    if FastNodingValidator::new(&noded).check_valid().is_ok() {
        return Ok(noded);
    }
    let mut iter_noder = IteratedNoder::floating();
    iter_noder.compute_nodes(noded)?;
    iter_noder.get_noded_substrings()
}

fn polygonize_noded_substrings(
    substrings: &[NodedSegmentString],
    gf: &GeometryFactory,
) -> GeosResult<Vec<Polygon>> {
    let mut raw_lines: Vec<LineString> = Vec::with_capacity(substrings.len());
    for ss in substrings {
        let cleaned = RepeatedPointRemover::remove_repeated_points_seq(ss.coordinates(), 0.0);
        if cleaned.len() >= 2 {
            raw_lines.push(gf.create_line_string(cleaned)?);
        }
    }
    if raw_lines.is_empty() {
        return Ok(Vec::new());
    }

    let mls: Geometry = gf.create_multi_line_string(raw_lines).into();
    let dissolved = LineDissolver::dissolve(&mls);

    let mut polygonizer = Polygonizer::new();
    polygonizer.add(&dissolved)?;
    polygonizer.get_polygons()
}

fn build_face_adjacency(faces: &[Polygon]) -> Vec<Vec<(usize, f64)>> {
    let mut seg_map: BTreeMap<UndirectedSegKey, (usize, Option<usize>, f64)> = BTreeMap::new();

    let mut register_ring = |face_idx: usize, seq: &CoordinateSequence| {
        if seq.len() < 2 {
            return;
        }
        for i in 0..(seq.len() - 1) {
            let p0 = seq.get_xy(i);
            let p1 = seq.get_xy(i + 1);
            if p0 == p1 {
                continue;
            }
            let key = UndirectedSegKey::new(p0, p1);
            let len = p0.distance(&p1);
            seg_map
                .entry(key)
                .and_modify(|e| {
                    if e.0 != face_idx && e.1.is_none() {
                        e.1 = Some(face_idx);
                    }
                })
                .or_insert((face_idx, None, len));
        }
    };

    for (f_idx, poly) in faces.iter().enumerate() {
        register_ring(f_idx, poly.exterior_ring().coordinates_ro());
        for h in 0..poly.num_interior_rings() {
            if let Some(hole) = poly.interior_ring_n(h) {
                register_ring(f_idx, hole.coordinates_ro());
            }
        }
    }

    let mut adj_maps: Vec<BTreeMap<usize, f64>> = vec![BTreeMap::new(); faces.len()];
    for &(f0, opt_f1, len) in seg_map.values() {
        if let Some(f1) = opt_f1 {
            *adj_maps[f0].entry(f1).or_insert(0.0) += len;
            *adj_maps[f1].entry(f0).or_insert(0.0) += len;
        }
    }

    adj_maps
        .into_iter()
        .map(|m| m.into_iter().collect())
        .collect()
}

fn merge_overlaps(
    overlap_entries: &[(usize, Vec<usize>)],
    face_adj: &[Vec<(usize, f64)>],
    input_areas: &[f64],
    strategy: OverlapMergeStrategy,
    owner: &mut [Option<usize>],
) {
    if overlap_entries.is_empty() {
        return;
    }

    match strategy {
        OverlapMergeStrategy::MinIndex => {
            for (f_idx, parents) in overlap_entries {
                owner[*f_idx] = Some(parents[0]);
            }
        }
        OverlapMergeStrategy::MaxArea => {
            for (f_idx, parents) in overlap_entries {
                let mut best = parents[0];
                let mut best_area = input_areas[best];
                for &p in &parents[1..] {
                    if input_areas[p] > best_area {
                        best_area = input_areas[p];
                        best = p;
                    }
                }
                owner[*f_idx] = Some(best);
            }
        }
        OverlapMergeStrategy::MinArea => {
            for (f_idx, parents) in overlap_entries {
                let mut best = parents[0];
                let mut best_area = input_areas[best];
                for &p in &parents[1..] {
                    if input_areas[p] < best_area {
                        best_area = input_areas[p];
                        best = p;
                    }
                }
                owner[*f_idx] = Some(best);
            }
        }
        OverlapMergeStrategy::LongestBorder => {
            // Sequential assignment matching GEOS 3.15.1 CoverageCleaner / CleanCoverage:
            // each overlap polygon is immediately merged into its winning parent CleanArea
            // so subsequent adjacent overlaps see the updated shared border lengths.
            let mut remaining: Vec<usize> = (0..overlap_entries.len()).collect();
            while !remaining.is_empty() {
                let mut assigned_any = false;
                let mut next_remaining = Vec::new();

                for entry_idx in remaining {
                    let (f_idx, ref parents) = overlap_entries[entry_idx];
                    let mut best_parent: Option<usize> = None;
                    let mut best_len = 0.0_f64;

                    for &p in parents {
                        let shared = shared_border_with_owner(f_idx, p, face_adj, owner);
                        if shared > best_len {
                            best_len = shared;
                            best_parent = Some(p);
                        }
                    }

                    if let Some(winner) = best_parent {
                        owner[f_idx] = Some(winner);
                        assigned_any = true;
                    } else {
                        next_remaining.push(entry_idx);
                    }
                }

                if !assigned_any {
                    // Remaining overlaps have no assigned neighbors at all (e.g., identical
                    // overlapping polygons with zero non-overlapping area): tie-break by min index.
                    for entry_idx in next_remaining {
                        let (f_idx, ref parents) = overlap_entries[entry_idx];
                        owner[f_idx] = Some(parents[0]);
                    }
                    break;
                }
                remaining = next_remaining;
            }
        }
    }
}

#[inline]
fn shared_border_with_owner(
    face_idx: usize,
    target_owner: usize,
    face_adj: &[Vec<(usize, f64)>],
    owner: &[Option<usize>],
) -> f64 {
    let mut total = 0.0;
    for &(nb_face, len) in &face_adj[face_idx] {
        if owner[nb_face] == Some(target_owner) {
            total += len;
        }
    }
    total
}

fn merge_narrow_gaps(
    narrow_gaps: &[usize],
    faces: &[Polygon],
    face_adj: &[Vec<(usize, f64)>],
    owner: &mut [Option<usize>],
    merged_gaps: &mut Vec<Polygon>,
) {
    let mut remaining: Vec<usize> = narrow_gaps.to_vec();
    while !remaining.is_empty() {
        let mut assigned_any = false;
        let mut next_remaining = Vec::new();

        for f_idx in remaining {
            let mut border_by_owner: BTreeMap<usize, f64> = BTreeMap::new();
            for &(nb_face, len) in &face_adj[f_idx] {
                if let Some(k) = owner[nb_face] {
                    *border_by_owner.entry(k).or_insert(0.0) += len;
                }
            }

            let mut best_owner: Option<usize> = None;
            let mut best_len = -1.0_f64;
            for (k, len) in border_by_owner {
                if len >= best_len {
                    best_len = len;
                    best_owner = Some(k);
                }
            }

            if let Some(winner) = best_owner {
                owner[f_idx] = Some(winner);
                merged_gaps.push(faces[f_idx].clone());
                assigned_any = true;
            } else {
                next_remaining.push(f_idx);
            }
        }

        if !assigned_any {
            break;
        }
        remaining = next_remaining;
    }
}
