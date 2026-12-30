//! Compound oracle-protocol helper types and functions used exclusively by `geos-oracle-runner`.
//!
//! These helpers bundle multiple GEOS operations (roundtrips, geometry metadata dumps,
//! prepared suites/batches, `STRtree` scenario scripts, affine transforms, MST summaries,
//! and Morton/nearest-point formatting) to satisfy the `geos-oracle-v1` NDJSON contract
//! without polluting `geos-rs`'s public library API.

use geos_rs::algorithm::DistanceOp;
use geos_rs::core::{GeosResult, Orientation};
use geos_rs::geom::{Geometry, GeometryFactory, GeometryTypeId};
use geos_rs::io::{
    ByteOrder, GeoJSONReader, GeoJSONType, GeoJSONWriter, WKBReader, WKBWriter, WKTReader,
    WKTWriter, WkbFlavor,
};
use geos_rs::{
    geom_get_extent, is_closed, is_ring, minimum_spanning_tree, prepare, prepared_contains,
    prepared_contains_properly, prepared_contains_xy, prepared_covered_by, prepared_covers,
    prepared_crosses, prepared_disjoint, prepared_distance, prepared_distance_within,
    prepared_intersects, prepared_intersects_xy, prepared_nearest_points, prepared_overlaps,
    prepared_relate_pattern, prepared_relate_string, prepared_touches, prepared_within,
    write_canonical_wkt, StrTree,
};

// ============================================================================
// Roundtrip Helpers
// ============================================================================

/// Configuration for `wkt_roundtrip`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct WktRoundtripOptions {
    pub fix_structure: bool,
    pub output_dim: Option<u8>,
    pub old_3d: Option<bool>,
    pub rounding_precision: Option<i32>,
    pub trim: Option<bool>,
}

impl WktRoundtripOptions {
    pub fn build_writer(&self) -> GeosResult<WKTWriter> {
        let mut writer = WKTWriter::new();
        if let Some(dim) = self.output_dim {
            writer.set_output_dimension(dim)?;
        }
        if let Some(old_3d) = self.old_3d {
            writer.set_old_3d(old_3d);
        }
        if let Some(prec) = self.rounding_precision {
            writer.set_rounding_precision(prec);
        }
        if let Some(trim) = self.trim {
            writer.set_trim(trim);
        }
        Ok(writer)
    }

    #[inline]
    pub fn build_reader(&self, factory: GeometryFactory) -> WKTReader {
        let mut reader = WKTReader::with_factory(factory);
        reader.set_fix_structure(self.fix_structure);
        reader
    }
}

/// Configuration for `wkb_roundtrip`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub struct WkbRoundtripOptions {
    pub fix_structure: bool,
    pub srid: Option<i32>,
    pub byte_order: Option<ByteOrder>,
    pub flavor: Option<WkbFlavor>,
    pub include_srid: Option<bool>,
    pub output_dim: Option<u8>,
}

impl WkbRoundtripOptions {
    pub fn build_writer(&self) -> GeosResult<WKBWriter> {
        let mut writer = WKBWriter::new();
        if let Some(dim) = self.output_dim {
            writer.set_output_dimension(dim)?;
        }
        if let Some(order) = self.byte_order {
            writer.set_byte_order(order);
        }
        if let Some(flavor) = self.flavor {
            writer.set_flavor(flavor);
        }
        if let Some(include_srid) = self.include_srid {
            writer.set_include_srid(include_srid);
        }
        Ok(writer)
    }

    #[inline]
    pub fn build_reader(&self, factory: GeometryFactory) -> WKBReader {
        let mut reader = WKBReader::with_factory(factory);
        reader.set_fix_structure(self.fix_structure);
        reader
    }
}

/// Result of a WKB/HEXWKB write-and-read-back roundtrip.
#[derive(Debug, Clone)]
pub struct WkbRoundtripResult {
    pub hexwkb: String,
    pub srid: i32,
    pub has_z: bool,
    pub has_m: bool,
    pub coord_dim: u8,
    pub wkt: String,
}

/// Configuration for `geojson_roundtrip`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct GeoJsonRoundtripOptions {
    pub output_dim: Option<u8>,
    pub indent: i32,
}

impl GeoJsonRoundtripOptions {
    pub fn build_writer(&self) -> GeosResult<GeoJSONWriter> {
        let mut writer = GeoJSONWriter::new();
        if let Some(dim) = self.output_dim {
            writer.set_output_dimension(dim)?;
        }
        Ok(writer)
    }
}

/// Result of a GeoJSON write-and-read-back roundtrip.
#[derive(Debug, Clone)]
pub struct GeoJsonRoundtripResult {
    pub geojson: String,
    pub wkt: String,
}

pub fn wkb_roundtrip_with_factory(
    geom: &Geometry,
    read_factory: GeometryFactory,
    opts: &WkbRoundtripOptions,
) -> GeosResult<WkbRoundtripResult> {
    let writer = opts.build_writer()?;
    let reader = opts.build_reader(read_factory);

    let wkb = if let Some(srid) = opts.srid {
        let mut owned = geom.clone();
        owned.set_srid(srid);
        writer.write(&owned)?
    } else {
        writer.write(geom)?
    };

    let hexwkb = WKBReader::print_hex(&wkb);
    let roundtripped = reader.read_hex(&hexwkb)?;
    let wkt = write_canonical_wkt(&roundtripped);

    Ok(WkbRoundtripResult {
        hexwkb,
        srid: roundtripped.srid(),
        has_z: roundtripped.has_z(),
        has_m: roundtripped.has_m(),
        coord_dim: roundtripped.coordinate_dimension(),
        wkt,
    })
}

pub fn geojson_roundtrip_with_factory(
    geom: &Geometry,
    read_factory: GeometryFactory,
    opts: &GeoJsonRoundtripOptions,
) -> GeosResult<GeoJsonRoundtripResult> {
    let writer = opts.build_writer()?;
    let geojson = writer.write_formatted(geom, GeoJSONType::Geometry, opts.indent)?;

    let reader = GeoJSONReader::with_factory(read_factory);
    let roundtripped = reader.read(&geojson)?;
    let wkt = write_canonical_wkt(&roundtripped);

    Ok(GeoJsonRoundtripResult { geojson, wkt })
}

// ============================================================================
// Geometry Info, Affine Transforms, Nearest Points Coords, Morton & MST Summary
// ============================================================================

/// Summary metadata for a [`Geometry`], matching the `geom_info` oracle op.
#[derive(Debug, Clone, PartialEq)]
pub struct GeometryInfo {
    pub type_id: GeometryTypeId,
    pub type_name: &'static str,
    pub dim: i32,
    pub coord_dim: u8,
    pub has_z: bool,
    pub has_m: bool,
    pub is_empty: bool,
    pub num_coords: usize,
    pub num_geometries: usize,
    pub srid: i32,
    pub area: f64,
    pub length: f64,
    pub extent: Option<[f64; 4]>,
    pub is_closed: Option<bool>,
    pub is_ring: Option<bool>,
    pub is_ccw: Option<bool>,
    pub num_interior_rings: Option<usize>,
}

pub fn geom_info(geom: &Geometry, srid_override: Option<i32>) -> GeometryInfo {
    let srid = srid_override.unwrap_or_else(|| geom.srid());
    let is_closed_val = match geom {
        Geometry::LineString(_)
        | Geometry::LinearRing(_)
        | Geometry::CircularString(_)
        | Geometry::CompoundCurve(_)
        | Geometry::MultiLineString(_)
        | Geometry::MultiCurve(_) => is_closed(geom).ok(),
        _ => None,
    };

    let is_ring_val = match geom {
        Geometry::LineString(_) | Geometry::LinearRing(_) => is_ring(geom).ok(),
        _ => None,
    };

    let is_ccw_val = match geom {
        Geometry::LinearRing(lr) if !lr.is_empty() => {
            Some(Orientation::is_ccw(lr.coordinates_ro()))
        }
        Geometry::LineString(ls) if ls.is_closed() && !ls.is_empty() => {
            Some(Orientation::is_ccw(ls.coordinates_ro()))
        }
        _ => None,
    };

    let num_interior_rings = geom.as_surface().map(|s| s.num_interior_rings());

    GeometryInfo {
        type_id: geom.geometry_type_id(),
        type_name: geom.geometry_type(),
        dim: geom.dimension().as_i32(),
        coord_dim: geom.coordinate_dimension(),
        has_z: geom.has_z(),
        has_m: geom.has_m(),
        is_empty: geom.is_empty(),
        num_coords: geom.num_points(),
        num_geometries: geom.num_geometries(),
        srid,
        area: geom.area(),
        length: geom.length(),
        extent: geom_get_extent(geom),
        is_closed: is_closed_val,
        is_ring: is_ring_val,
        is_ccw: is_ccw_val,
        num_interior_rings,
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct MinimumSpanningTreeResult {
    pub selected_count: usize,
    pub selected: Vec<usize>,
    pub component_groups: Vec<Vec<usize>>,
    pub total_length: f64,
}

pub fn minimum_spanning_tree_summary(geoms: &[Geometry]) -> MinimumSpanningTreeResult {
    let component_ids = minimum_spanning_tree(geoms);
    let max_cid = component_ids.iter().copied().max().unwrap_or(0);
    let mut component_groups = vec![Vec::new(); max_cid];
    let mut selected = Vec::new();
    let mut total_length = 0.0;

    for (idx, &cid) in component_ids.iter().enumerate() {
        if cid > 0 {
            selected.push(idx);
            component_groups[cid - 1].push(idx);
            total_length += geoms[idx].length();
        }
    }

    MinimumSpanningTreeResult {
        selected_count: selected.len(),
        selected,
        component_groups,
        total_length,
    }
}

// ============================================================================
// Prepared Suite & Batch Helpers
// ============================================================================

#[derive(Debug, Clone, PartialEq)]
pub struct PreparedSuiteResult {
    pub contains: bool,
    pub contains_properly: bool,
    pub covered_by: bool,
    pub covers: bool,
    pub crosses: bool,
    pub disjoint: bool,
    pub intersects: bool,
    pub overlaps: bool,
    pub touches: bool,
    pub within: bool,
    pub relate: String,
    pub relate_pattern: bool,
    pub distance: f64,
    pub distance_within: bool,
    pub nearest_points: Option<[f64; 4]>,
    pub contains_xy: Option<bool>,
    pub intersects_xy: Option<bool>,
}

pub fn prepared_suite(
    g1: &Geometry,
    g2: &Geometry,
    distance_threshold: f64,
    pattern: Option<&str>,
    xy: Option<(f64, f64)>,
) -> GeosResult<PreparedSuiteResult> {
    let pg = prepare(g1)?;

    let contains = prepared_contains(&pg, g2)?;
    let contains_properly = prepared_contains_properly(&pg, g2)?;
    let covered_by = prepared_covered_by(&pg, g2)?;
    let covers = prepared_covers(&pg, g2)?;
    let crosses = prepared_crosses(&pg, g2)?;
    let disjoint = prepared_disjoint(&pg, g2)?;
    let intersects = prepared_intersects(&pg, g2)?;
    let overlaps = prepared_overlaps(&pg, g2)?;
    let touches = prepared_touches(&pg, g2)?;
    let within = prepared_within(&pg, g2)?;
    let relate_str = prepared_relate_string(&pg, g2)?;
    let pat = pattern.unwrap_or(&relate_str);
    let relate_pattern = prepared_relate_pattern(&pg, g2, pat)?;
    let distance = prepared_distance(&pg, g2)?;
    let distance_within = prepared_distance_within(&pg, g2, distance_threshold)?;
    let nearest_points = prepared_nearest_points(&pg, g2)?.and_then(|seq| {
        if seq.len() >= 2 {
            let p0 = seq.get_xy(0);
            let p1 = seq.get_xy(1);
            Some([p0.x, p0.y, p1.x, p1.y])
        } else {
            None
        }
    });
    let (contains_xy, intersects_xy) = match xy {
        Some((x, y)) => (
            Some(prepared_contains_xy(&pg, x, y)?),
            Some(prepared_intersects_xy(&pg, x, y)?),
        ),
        None => (None, None),
    };

    Ok(PreparedSuiteResult {
        contains,
        contains_properly,
        covered_by,
        covers,
        crosses,
        disjoint,
        intersects,
        overlaps,
        touches,
        within,
        relate: relate_str,
        relate_pattern,
        distance,
        distance_within,
        nearest_points,
        contains_xy,
        intersects_xy,
    })
}

#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct PreparedBatchResult {
    pub intersects: Vec<bool>,
    pub contains: Vec<bool>,
    pub covers: Vec<bool>,
    pub disjoint: Vec<bool>,
    pub contains_xy: Vec<bool>,
    pub intersects_xy: Vec<bool>,
}

pub fn prepared_batch(
    base: &Geometry,
    queries: &[Geometry],
    xy_queries: &[(f64, f64)],
) -> GeosResult<PreparedBatchResult> {
    let pg = prepare(base)?;

    let mut intersects_vec = Vec::with_capacity(queries.len());
    let mut contains_vec = Vec::with_capacity(queries.len());
    let mut covers_vec = Vec::with_capacity(queries.len());
    let mut disjoint_vec = Vec::with_capacity(queries.len());

    for q in queries {
        intersects_vec.push(pg.intersects(q)?);
        contains_vec.push(pg.contains(q)?);
        covers_vec.push(pg.covers(q)?);
        disjoint_vec.push(pg.disjoint(q)?);
    }

    let mut contains_xy_vec = Vec::with_capacity(xy_queries.len());
    let mut intersects_xy_vec = Vec::with_capacity(xy_queries.len());
    for &(x, y) in xy_queries {
        contains_xy_vec.push(pg.contains_xy(x, y)?);
        intersects_xy_vec.push(pg.intersects_xy(x, y)?);
    }

    Ok(PreparedBatchResult {
        intersects: intersects_vec,
        contains: contains_vec,
        covers: covers_vec,
        disjoint: disjoint_vec,
        contains_xy: contains_xy_vec,
        intersects_xy: intersects_xy_vec,
    })
}

// ============================================================================
// STRtree Scenario Helper
// ============================================================================

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StrTreeScenarioResult {
    pub removed: Vec<bool>,
    pub queries: Vec<Vec<usize>>,
    pub nearest: Vec<Option<usize>>,
    pub remaining: Vec<usize>,
}

pub fn strtree_scenario(
    geoms: &[Geometry],
    node_capacity: usize,
    use_simple_nearest: bool,
    removes: &[usize],
    queries: &[Geometry],
    nearest_queries: &[Geometry],
) -> GeosResult<StrTreeScenarioResult> {
    if use_simple_nearest {
        #[derive(Clone)]
        struct IndexedGeom {
            idx: usize,
            geom: Geometry,
        }
        impl PartialEq for IndexedGeom {
            fn eq(&self, other: &Self) -> bool {
                self.idx == other.idx
            }
        }

        let mut tree = StrTree::<IndexedGeom>::with_capacities(node_capacity, geoms.len())?;
        for (idx, g) in geoms.iter().enumerate() {
            tree.insert(
                g,
                IndexedGeom {
                    idx,
                    geom: g.clone(),
                },
            )?;
        }
        tree.build();

        let mut removed = Vec::with_capacity(removes.len());
        for &idx in removes {
            if let Some(g) = geoms.get(idx) {
                let probe = IndexedGeom {
                    idx,
                    geom: g.clone(),
                };
                removed.push(tree.remove(g, &probe));
            } else {
                removed.push(false);
            }
        }

        let mut query_results = Vec::with_capacity(queries.len());
        for q in queries {
            let mut hits: Vec<usize> = tree.query_to_vec(q).into_iter().map(|ig| ig.idx).collect();
            hits.sort_unstable();
            query_results.push(hits);
        }

        let mut nearest_results = Vec::with_capacity(nearest_queries.len());
        for q in nearest_queries {
            let probe = IndexedGeom {
                idx: usize::MAX,
                geom: q.clone(),
            };
            let found = tree
                .nearest_generic_infallible(q, &probe, |a, b| {
                    DistanceOp::distance_between(&a.geom, &b.geom)
                })
                .map(|ig| ig.idx);
            nearest_results.push(found);
        }

        let mut remaining: Vec<usize> = tree.items().into_iter().map(|ig| ig.idx).collect();
        remaining.sort_unstable();

        return Ok(StrTreeScenarioResult {
            removed,
            queries: query_results,
            nearest: nearest_results,
            remaining,
        });
    }

    let mut tree = StrTree::<usize>::with_capacities(node_capacity, geoms.len())?;
    for (idx, g) in geoms.iter().enumerate() {
        tree.insert(g, idx)?;
    }
    tree.build();

    let mut removed = Vec::with_capacity(removes.len());
    for &idx in removes {
        if let Some(g) = geoms.get(idx) {
            removed.push(tree.remove(g, &idx));
        } else {
            removed.push(false);
        }
    }

    let mut query_results = Vec::with_capacity(queries.len());
    for q in queries {
        let mut hits: Vec<usize> = tree.query_to_vec(q).into_iter().copied().collect();
        hits.sort_unstable();
        query_results.push(hits);
    }

    let mut nearest_results = Vec::with_capacity(nearest_queries.len());
    for q in nearest_queries {
        let found = tree
            .nearest_generic_infallible(q, &usize::MAX, |&a, &b| {
                let ga = if a == usize::MAX { q } else { &geoms[a] };
                let gb = if b == usize::MAX { q } else { &geoms[b] };
                DistanceOp::distance_between(ga, gb)
            })
            .copied();
        nearest_results.push(found);
    }

    let mut remaining: Vec<usize> = tree.items().into_iter().copied().collect();
    remaining.sort_unstable();

    Ok(StrTreeScenarioResult {
        removed,
        queries: query_results,
        nearest: nearest_results,
        remaining,
    })
}
