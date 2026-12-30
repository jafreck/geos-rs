use std::ffi::{c_char, c_int, c_void, CString};
use std::hint::black_box;
use std::slice;
use std::sync::OnceLock;

use geos_rs::{
    buffer, clip_by_rect, concave_hull, convex_hull, create_point_from_xy, create_rectangle,
    delaunay_triangulation, difference, distance, distance_indexed, hausdorff_distance,
    intersection, is_valid, make_valid, polygonize, prepare, relate_string, simplify,
    topology_preserve_simplify, unary_union, voronoi_diagram, ByteOrder, Geometry,
    PreparedGeometry, StrTree, WKBReader, WKBWriter, WKTReader, WKTWriter,
};

#[repr(C)]
#[derive(Clone, Copy)]
pub struct ByteSlice {
    data: *const u8,
    len: usize,
}

impl ByteSlice {
    unsafe fn as_bytes(&self) -> &[u8] {
        if self.len == 0 {
            &[]
        } else {
            slice::from_raw_parts(self.data, self.len)
        }
    }
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct Point2D {
    x: f64,
    y: f64,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct Box2D {
    minx: f64,
    miny: f64,
    maxx: f64,
    maxy: f64,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct WkbList {
    items: *const ByteSlice,
    count: usize,
}

impl WkbList {
    unsafe fn as_slice(&self) -> &[ByteSlice] {
        if self.count == 0 {
            &[]
        } else {
            slice::from_raw_parts(self.items, self.count)
        }
    }
}

#[repr(C)]
pub struct FixturePack {
    dense_poly_wkt: ByteSlice,
    dense_poly_wkb: ByteSlice,
    mc_wkt: ByteSlice,
    mc_wkb: ByteSlice,

    query_pts_100k: *const Point2D,
    query_pts_100k_len: usize,
    query_pts_400k: *const Point2D,
    query_pts_400k_len: usize,

    overlay_a_wkb: ByteSlice,
    overlay_b_wkb: ByteSlice,
    union_batch_wkb: ByteSlice,
    dense_line_wkb: ByteSlice,
    buffer_poly_wkb: ByteSlice,

    sites_2k_wkb: ByteSlice,
    sites_10k_wkb: ByteSlice,

    str_items_boxes: *const Box2D,
    str_items_len: usize,
    str_queries_boxes: *const Box2D,
    str_queries_len: usize,

    invalid_wkbs: WkbList,
    mixed_valid_wkbs: WkbList,
    mt_buf_wkbs: WkbList,

    dist_a_wkb: ByteSlice,
    dist_b_wkb: ByteSlice,
    hausdorff_a_wkb: ByteSlice,
    hausdorff_b_wkb: ByteSlice,
    polygonize_wkbs: WkbList,
    pred_poly_wkbs: WkbList,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct EngineChecksum {
    i64: i64,
    u64: u64,
    f64: f64,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct WorkloadParams {
    param_f64: f64,
    rect: [f64; 4],
    param_i32: i32,
    count: u64,
}

#[repr(C)]
#[derive(Clone, Copy, PartialEq, Eq)]
#[allow(dead_code)]
pub enum OpId {
    IoWktParseDensePoly = 0,
    IoWktWriteDensePoly,
    IoWkbParseDensePoly,
    IoWkbWriteDensePoly,
    IoWktParseCollection,
    IoWktWriteCollection,
    IoWkbParseCollection,
    IoWkbWriteCollection,

    PredPreparedBuildDense,
    PredPreparedIntersects100k,
    PredPreparedContains100k,
    PredPreparedContainsXy100k,
    PredUnpreparedIntersects500,
    PredUnpreparedContains500,
    PredRelatePolyPoly,
    PredPreparedPolyIntersectsBatch,

    OverlayIntersection,
    OverlayDifference,
    OverlayUnaryUnion,
    OverlayClipByRect,

    BufferLinestringPos,
    BufferPolygonPos,
    BufferPolygonNeg,

    DistPolygonPair,
    DistIndexedPolygonPair,
    DistHausdorffLinestrings,

    SimplifyDpDensePoly,
    SimplifyTpDensePoly,

    HullConvex10k,
    HullConcave2k,
    ConstructPolygonizeGrid,

    TriDelaunay2k,
    TriDelaunay10k,
    TriVoronoi2k,
    TriVoronoi10k,

    StrtreeBuild50k,
    StrtreeQuery50k,
    StrtreeNearest10k,

    ValidIsValidComplex,
    ValidIsValidMixedBatch,
    ValidMakeValidBatch,
}

#[repr(C)]
pub struct EngineVTable {
    name: *const c_char,
    version: extern "C" fn() -> *const c_char,
    create: unsafe extern "C" fn(*const FixturePack) -> *mut c_void,
    destroy: unsafe extern "C" fn(*mut c_void),
    run_op: unsafe extern "C" fn(
        *mut c_void,
        OpId,
        *const WorkloadParams,
        c_int,
        *mut EngineChecksum,
    ) -> u64,
    mt_prep_worker_create: unsafe extern "C" fn(*mut c_void, usize, usize) -> *mut c_void,
    mt_prep_worker_run: unsafe extern "C" fn(*mut c_void, *mut i64, *mut u64),
    mt_prep_worker_destroy: unsafe extern "C" fn(*mut c_void),
    mt_buf_worker_create: unsafe extern "C" fn(*mut c_void) -> *mut c_void,
    mt_buf_worker_run_item:
        unsafe extern "C" fn(*mut c_void, usize, f64, i32, c_int, *mut i64, *mut f64) -> u64,
    mt_buf_worker_destroy: unsafe extern "C" fn(*mut c_void),
}

// SAFETY: Function pointers and static NUL-terminated string literals are thread-safe.
unsafe impl Sync for EngineVTable {}

#[inline]
fn fnv1a_64(data: &[u8]) -> u64 {
    let mut h: u64 = 14695981039346656037;
    for &b in data {
        h ^= b as u64;
        h = h.wrapping_mul(1099511628211);
    }
    h
}

#[inline]
fn box_distance(a: Box2D, b: Box2D) -> f64 {
    let dx = if a.maxx < b.minx {
        b.minx - a.maxx
    } else if b.maxx < a.minx {
        a.minx - b.maxx
    } else {
        0.0
    };
    let dy = if a.maxy < b.miny {
        b.miny - a.maxy
    } else if b.maxy < a.miny {
        a.miny - b.maxy
    } else {
        0.0
    };
    (dx * dx + dy * dy).sqrt()
}

fn parse_wkb(wkb: &[u8]) -> Geometry {
    WKBReader::new().read(wkb).expect("WKB parse failed")
}

struct RustState {
    // Declared BEFORE `dense_poly` so `prep_dense` drops before its borrowed geometry.
    prep_dense: PreparedGeometry<'static>,
    dense_poly: Box<Geometry>,

    dense_poly_wkt: String,
    dense_poly_wkb: Vec<u8>,
    mc_wkt: String,
    mc_wkb: Vec<u8>,
    query_pts_100k: Vec<(f64, f64)>,
    query_pts_400k: Vec<(f64, f64)>,
    mt_buf_wkbs: Vec<Vec<u8>>,

    mc_geom: Geometry,
    overlay_a: Geometry,
    overlay_b: Geometry,
    union_batch: Geometry,
    dense_line: Geometry,
    buffer_poly: Geometry,
    sites_2k: Geometry,
    sites_10k: Geometry,
    dist_poly_a: Geometry,
    dist_poly_b: Geometry,
    hausdorff_a: Geometry,
    hausdorff_b: Geometry,

    invalid_polys: Vec<Geometry>,
    mixed_valid_polys: Vec<Geometry>,
    polygonize_lines: Vec<Geometry>,
    pred_poly_batch: Vec<Geometry>,

    pt_geoms_100k: Vec<Geometry>,
    warm_pt0: Geometry,
    warm_pt1: Geometry,

    wkt_r: WKTReader,
    wkt_w: WKTWriter,
    wkb_r: WKBReader,
    wkb_w: WKBWriter,

    str_item_geoms: Vec<Geometry>,
    str_query_geoms: Vec<Geometry>,
    all_boxes: Vec<Box2D>,
    n_str_items: usize,
    prebuilt_tree: StrTree<usize>,
}

struct RustPrepWorker {
    // Declared BEFORE `_poly` so `prep` drops before its borrowed geometry.
    prep: PreparedGeometry<'static>,
    _poly: Box<Geometry>,
    local_pts: Vec<Geometry>,
    lo: usize,
}

struct RustBufWorker {
    local_geoms: Vec<Geometry>,
}

extern "C" fn rust_version() -> *const c_char {
    static VER: OnceLock<CString> = OnceLock::new();
    VER.get_or_init(|| CString::new(geos_rs::geos_version()).expect("valid version CString"))
        .as_ptr()
}

unsafe extern "C" fn rust_create(fx_ptr: *const FixturePack) -> *mut c_void {
    let fx = &*fx_ptr;

    let dense_poly_wkt = std::str::from_utf8(fx.dense_poly_wkt.as_bytes())
        .expect("dense_poly.wkt UTF-8")
        .to_owned();
    let dense_poly_wkb = fx.dense_poly_wkb.as_bytes().to_vec();
    let mc_wkt = std::str::from_utf8(fx.mc_wkt.as_bytes())
        .expect("multi_collection.wkt UTF-8")
        .to_owned();
    let mc_wkb = fx.mc_wkb.as_bytes().to_vec();

    let query_pts_100k: Vec<(f64, f64)> =
        slice::from_raw_parts(fx.query_pts_100k, fx.query_pts_100k_len)
            .iter()
            .map(|p| (p.x, p.y))
            .collect();
    let query_pts_400k: Vec<(f64, f64)> =
        slice::from_raw_parts(fx.query_pts_400k, fx.query_pts_400k_len)
            .iter()
            .map(|p| (p.x, p.y))
            .collect();

    let mt_buf_wkbs: Vec<Vec<u8>> = fx
        .mt_buf_wkbs
        .as_slice()
        .iter()
        .map(|s| s.as_bytes().to_vec())
        .collect();

    let dense_poly = Box::new(parse_wkb(&dense_poly_wkb));
    let mc_geom = parse_wkb(&mc_wkb);
    let overlay_a = parse_wkb(fx.overlay_a_wkb.as_bytes());
    let overlay_b = parse_wkb(fx.overlay_b_wkb.as_bytes());
    let union_batch = parse_wkb(fx.union_batch_wkb.as_bytes());
    let dense_line = parse_wkb(fx.dense_line_wkb.as_bytes());
    let buffer_poly = parse_wkb(fx.buffer_poly_wkb.as_bytes());
    let sites_2k = parse_wkb(fx.sites_2k_wkb.as_bytes());
    let sites_10k = parse_wkb(fx.sites_10k_wkb.as_bytes());
    let dist_poly_a = parse_wkb(fx.dist_a_wkb.as_bytes());
    let dist_poly_b = parse_wkb(fx.dist_b_wkb.as_bytes());
    let hausdorff_a = parse_wkb(fx.hausdorff_a_wkb.as_bytes());
    let hausdorff_b = parse_wkb(fx.hausdorff_b_wkb.as_bytes());

    let invalid_polys: Vec<Geometry> = fx
        .invalid_wkbs
        .as_slice()
        .iter()
        .map(|s| parse_wkb(s.as_bytes()))
        .collect();
    let mixed_valid_polys: Vec<Geometry> = fx
        .mixed_valid_wkbs
        .as_slice()
        .iter()
        .map(|s| parse_wkb(s.as_bytes()))
        .collect();
    let polygonize_lines: Vec<Geometry> = fx
        .polygonize_wkbs
        .as_slice()
        .iter()
        .map(|s| parse_wkb(s.as_bytes()))
        .collect();
    let pred_poly_batch: Vec<Geometry> = fx
        .pred_poly_wkbs
        .as_slice()
        .iter()
        .map(|s| parse_wkb(s.as_bytes()))
        .collect();

    let pt_geoms_100k: Vec<Geometry> = query_pts_100k
        .iter()
        .map(|&(x, y)| create_point_from_xy(x, y))
        .collect();
    let warm_pt0 = create_point_from_xy(500.0, 500.0);
    let warm_pt1 = create_point_from_xy(510.0, 510.0);

    // SAFETY: `dense_poly` is heap-allocated in a Box that stays pinned inside RustState
    // and is declared after `prep_dense`, so `prep_dense` always drops first.
    let dense_ref: &'static Geometry = &*(&*dense_poly as *const Geometry);
    let prep_dense = prepare(dense_ref).unwrap();
    let _ = prep_dense.contains(&warm_pt0).unwrap();
    let _ = prep_dense.contains(&warm_pt1).unwrap();
    let _ = prep_dense.intersects(&pred_poly_batch[0]).unwrap();

    let wkt_r = WKTReader::new();
    let mut wkt_w = WKTWriter::new();
    wkt_w.set_trim(true);
    wkt_w.set_rounding_precision(-1);

    let wkb_r = WKBReader::new();
    let mut wkb_w = WKBWriter::new();
    wkb_w.set_output_dimension(2).unwrap();
    wkb_w.set_byte_order(ByteOrder::LittleEndian);
    wkb_w.set_include_srid(false);

    let item_boxes = slice::from_raw_parts(fx.str_items_boxes, fx.str_items_len);
    let query_boxes = slice::from_raw_parts(fx.str_queries_boxes, fx.str_queries_len);

    let str_item_geoms: Vec<Geometry> = item_boxes
        .iter()
        .map(|b| create_rectangle(b.minx, b.miny, b.maxx, b.maxy))
        .collect();
    let str_query_geoms: Vec<Geometry> = query_boxes
        .iter()
        .map(|b| create_rectangle(b.minx, b.miny, b.maxx, b.maxy))
        .collect();

    let mut all_boxes = Vec::with_capacity(item_boxes.len() + query_boxes.len());
    all_boxes.extend_from_slice(item_boxes);
    all_boxes.extend_from_slice(query_boxes);
    let n_str_items = item_boxes.len();

    let mut prebuilt_tree = StrTree::<usize>::with_capacity(10).unwrap();
    for (idx, g) in str_item_geoms.iter().enumerate() {
        prebuilt_tree.insert(g, idx).unwrap();
    }
    prebuilt_tree.build();

    let state = Box::new(RustState {
        prep_dense,
        dense_poly,
        dense_poly_wkt,
        dense_poly_wkb,
        mc_wkt,
        mc_wkb,
        query_pts_100k,
        query_pts_400k,
        mt_buf_wkbs,
        mc_geom,
        overlay_a,
        overlay_b,
        union_batch,
        dense_line,
        buffer_poly,
        sites_2k,
        sites_10k,
        dist_poly_a,
        dist_poly_b,
        hausdorff_a,
        hausdorff_b,
        invalid_polys,
        mixed_valid_polys,
        polygonize_lines,
        pred_poly_batch,
        pt_geoms_100k,
        warm_pt0,
        warm_pt1,
        wkt_r,
        wkt_w,
        wkb_r,
        wkb_w,
        str_item_geoms,
        str_query_geoms,
        all_boxes,
        n_str_items,
        prebuilt_tree,
    });
    Box::into_raw(state) as *mut c_void
}

unsafe extern "C" fn rust_destroy(raw_state: *mut c_void) {
    drop(Box::from_raw(raw_state as *mut RustState));
}

#[inline]
unsafe fn write_cs(verify: c_int, out: *mut EngineChecksum, i64: i64, u64: u64, f64: f64) -> u64 {
    if verify != 0 && !out.is_null() {
        *out = EngineChecksum { i64, u64, f64 };
    }
    (i64 as u64) ^ u64
}

#[inline]
unsafe fn geom_result(verify: c_int, out: *mut EngineChecksum, g: &Geometry) -> u64 {
    if verify != 0 && !out.is_null() {
        *out = EngineChecksum {
            i64: g.num_points() as i64,
            u64: 0,
            f64: g.area(),
        };
    }
    black_box(g as *const Geometry as usize as u64)
}

unsafe extern "C" fn rust_run_op(
    raw_state: *mut c_void,
    op: OpId,
    params_ptr: *const WorkloadParams,
    verify: c_int,
    out: *mut EngineChecksum,
) -> u64 {
    let st = &*(raw_state as *const RustState);
    let params = &*params_ptr;

    match op {
        OpId::IoWktParseDensePoly => {
            let g = st.wkt_r.read(&st.dense_poly_wkt).unwrap();
            geom_result(verify, out, &g)
        }
        OpId::IoWktWriteDensePoly => {
            let s = st.wkt_w.write(&st.dense_poly);
            if verify != 0 && !out.is_null() {
                let h = fnv1a_64(s.as_bytes());
                let back = st.wkt_r.read(&s).unwrap();
                *out = EngineChecksum {
                    i64: s.len() as i64,
                    u64: h,
                    f64: back.area(),
                };
            }
            (s.len() as u64) ^ u64::from(s.as_bytes()[0])
        }
        OpId::IoWkbParseDensePoly => {
            let g = st.wkb_r.read(&st.dense_poly_wkb).unwrap();
            geom_result(verify, out, &g)
        }
        OpId::IoWkbWriteDensePoly => {
            let buf = st.wkb_w.write(&st.dense_poly).unwrap();
            if verify != 0 && !out.is_null() {
                *out = EngineChecksum {
                    i64: buf.len() as i64,
                    u64: fnv1a_64(&buf),
                    f64: 0.0,
                };
            }
            (buf.len() as u64) ^ u64::from(buf[0])
        }
        OpId::IoWktParseCollection => {
            let g = st.wkt_r.read(&st.mc_wkt).unwrap();
            if verify != 0 && !out.is_null() {
                *out = EngineChecksum {
                    i64: g.num_points() as i64,
                    u64: g.num_geometries() as u64,
                    f64: g.area(),
                };
            }
            black_box(&g as *const Geometry as usize as u64)
        }
        OpId::IoWktWriteCollection => {
            let s = st.wkt_w.write(&st.mc_geom);
            if verify != 0 && !out.is_null() {
                let h = fnv1a_64(s.as_bytes());
                let back = st.wkt_r.read(&s).unwrap();
                *out = EngineChecksum {
                    i64: s.len() as i64,
                    u64: h,
                    f64: back.area(),
                };
            }
            (s.len() as u64) ^ u64::from(s.as_bytes()[0])
        }
        OpId::IoWkbParseCollection => {
            let g = st.wkb_r.read(&st.mc_wkb).unwrap();
            if verify != 0 && !out.is_null() {
                *out = EngineChecksum {
                    i64: g.num_points() as i64,
                    u64: g.num_geometries() as u64,
                    f64: g.area(),
                };
            }
            black_box(&g as *const Geometry as usize as u64)
        }
        OpId::IoWkbWriteCollection => {
            let buf = st.wkb_w.write(&st.mc_geom).unwrap();
            if verify != 0 && !out.is_null() {
                *out = EngineChecksum {
                    i64: buf.len() as i64,
                    u64: fnv1a_64(&buf),
                    f64: 0.0,
                };
            }
            (buf.len() as u64) ^ u64::from(buf[0])
        }
        OpId::PredPreparedBuildDense => {
            let p = prepare(&st.dense_poly).unwrap();
            let r = i64::from(p.contains(&st.warm_pt0).unwrap())
                + i64::from(p.contains(&st.warm_pt1).unwrap());
            write_cs(verify, out, r, 0, 0.0)
        }
        OpId::PredPreparedIntersects100k => {
            let mut hits: i64 = 0;
            let mut weighted: u64 = 0;
            for (i, pt) in st.pt_geoms_100k.iter().enumerate() {
                if st.prep_dense.intersects(pt).unwrap() {
                    hits += 1;
                    weighted = weighted.wrapping_add((i as u64) + 1);
                }
            }
            write_cs(verify, out, hits, weighted, 0.0)
        }
        OpId::PredPreparedContains100k => {
            let mut hits: i64 = 0;
            let mut weighted: u64 = 0;
            for (i, pt) in st.pt_geoms_100k.iter().enumerate() {
                if st.prep_dense.contains(pt).unwrap() {
                    hits += 1;
                    weighted = weighted.wrapping_add((i as u64) + 1);
                }
            }
            write_cs(verify, out, hits, weighted, 0.0)
        }
        OpId::PredPreparedContainsXy100k => {
            let mut hits: i64 = 0;
            let mut weighted: u64 = 0;
            for (i, &(x, y)) in st.query_pts_100k.iter().enumerate() {
                if st.prep_dense.contains_xy(x, y).unwrap() {
                    hits += 1;
                    weighted = weighted.wrapping_add((i as u64) + 1);
                }
            }
            write_cs(verify, out, hits, weighted, 0.0)
        }
        OpId::PredUnpreparedIntersects500 => {
            let mut hits: i64 = 0;
            let mut weighted: u64 = 0;
            for (i, pt) in st
                .pt_geoms_100k
                .iter()
                .take(params.count as usize)
                .enumerate()
            {
                if geos_rs::intersects(&st.dense_poly, pt).unwrap() {
                    hits += 1;
                    weighted = weighted.wrapping_add((i as u64) + 1);
                }
            }
            write_cs(verify, out, hits, weighted, 0.0)
        }
        OpId::PredUnpreparedContains500 => {
            let mut hits: i64 = 0;
            let mut weighted: u64 = 0;
            for (i, pt) in st
                .pt_geoms_100k
                .iter()
                .take(params.count as usize)
                .enumerate()
            {
                if geos_rs::contains(&st.dense_poly, pt).unwrap() {
                    hits += 1;
                    weighted = weighted.wrapping_add((i as u64) + 1);
                }
            }
            write_cs(verify, out, hits, weighted, 0.0)
        }
        OpId::PredRelatePolyPoly => {
            let im = relate_string(&st.overlay_a, &st.overlay_b).unwrap();
            if verify != 0 && !out.is_null() {
                *out = EngineChecksum {
                    i64: im.len() as i64,
                    u64: fnv1a_64(im.as_bytes()),
                    f64: 0.0,
                };
            }
            (im.len() as u64) ^ u64::from(im.as_bytes()[0])
        }
        OpId::PredPreparedPolyIntersectsBatch => {
            let mut hits: i64 = 0;
            let mut weighted: u64 = 0;
            for (i, poly) in st.pred_poly_batch.iter().enumerate() {
                if st.prep_dense.intersects(poly).unwrap() {
                    hits += 1;
                    weighted = weighted.wrapping_add((i as u64) + 1);
                }
            }
            write_cs(verify, out, hits, weighted, 0.0)
        }
        OpId::OverlayIntersection => {
            let g = intersection(&st.overlay_a, &st.overlay_b).unwrap();
            geom_result(verify, out, &g)
        }
        OpId::OverlayDifference => {
            let g = difference(&st.overlay_a, &st.overlay_b).unwrap();
            geom_result(verify, out, &g)
        }
        OpId::OverlayUnaryUnion => {
            let g = unary_union(&st.union_batch).unwrap();
            geom_result(verify, out, &g)
        }
        OpId::OverlayClipByRect => {
            let g = clip_by_rect(
                &st.dense_poly,
                params.rect[0],
                params.rect[1],
                params.rect[2],
                params.rect[3],
            )
            .unwrap();
            geom_result(verify, out, &g)
        }
        OpId::BufferLinestringPos => {
            let g = buffer(&st.dense_line, params.param_f64, params.param_i32).unwrap();
            geom_result(verify, out, &g)
        }
        OpId::BufferPolygonPos | OpId::BufferPolygonNeg => {
            let g = buffer(&st.buffer_poly, params.param_f64, params.param_i32).unwrap();
            geom_result(verify, out, &g)
        }
        OpId::DistPolygonPair => {
            let d = distance(&st.dist_poly_a, &st.dist_poly_b).unwrap();
            if verify != 0 && !out.is_null() {
                *out = EngineChecksum {
                    i64: 0,
                    u64: 0,
                    f64: d,
                };
            }
            d.to_bits()
        }
        OpId::DistIndexedPolygonPair => {
            let d = distance_indexed(&st.dist_poly_a, &st.dist_poly_b).unwrap();
            if verify != 0 && !out.is_null() {
                *out = EngineChecksum {
                    i64: 0,
                    u64: 0,
                    f64: d,
                };
            }
            d.to_bits()
        }
        OpId::DistHausdorffLinestrings => {
            let d = hausdorff_distance(&st.hausdorff_a, &st.hausdorff_b).unwrap();
            if verify != 0 && !out.is_null() {
                *out = EngineChecksum {
                    i64: 0,
                    u64: 0,
                    f64: d,
                };
            }
            d.to_bits()
        }
        OpId::SimplifyDpDensePoly => {
            let g = simplify(&st.dense_poly, params.param_f64).unwrap();
            geom_result(verify, out, &g)
        }
        OpId::SimplifyTpDensePoly => {
            let g = topology_preserve_simplify(&st.dense_poly, params.param_f64).unwrap();
            geom_result(verify, out, &g)
        }
        OpId::HullConvex10k => {
            let g = convex_hull(&st.sites_10k).unwrap();
            geom_result(verify, out, &g)
        }
        OpId::HullConcave2k => {
            let g = concave_hull(&st.sites_2k, params.param_f64, params.param_i32 != 0).unwrap();
            geom_result(verify, out, &g)
        }
        OpId::ConstructPolygonizeGrid => {
            let refs: Vec<&Geometry> = st.polygonize_lines.iter().collect();
            let g = polygonize(&refs).unwrap();
            if verify != 0 && !out.is_null() {
                *out = EngineChecksum {
                    i64: g.num_geometries() as i64,
                    u64: g.num_points() as u64,
                    f64: g.area(),
                };
            }
            black_box(&g as *const Geometry as usize as u64)
        }
        OpId::TriDelaunay2k | OpId::TriDelaunay10k => {
            let sites = if op == OpId::TriDelaunay2k {
                &st.sites_2k
            } else {
                &st.sites_10k
            };
            let g = delaunay_triangulation(sites, params.param_f64, false).unwrap();
            if verify != 0 && !out.is_null() {
                *out = EngineChecksum {
                    i64: g.num_geometries() as i64,
                    u64: 0,
                    f64: g.area(),
                };
            }
            black_box(&g as *const Geometry as usize as u64)
        }
        OpId::TriVoronoi2k | OpId::TriVoronoi10k => {
            let sites = if op == OpId::TriVoronoi2k {
                &st.sites_2k
            } else {
                &st.sites_10k
            };
            let g = voronoi_diagram(sites, None, params.param_f64, false, false).unwrap();
            if verify != 0 && !out.is_null() {
                *out = EngineChecksum {
                    i64: g.num_geometries() as i64,
                    u64: 0,
                    f64: g.area(),
                };
            }
            black_box(&g as *const Geometry as usize as u64)
        }
        OpId::StrtreeBuild50k => {
            let mut tree = StrTree::<usize>::with_capacity(params.param_i32 as usize).unwrap();
            for (idx, g) in st.str_item_geoms.iter().enumerate() {
                tree.insert(g, idx).unwrap();
            }
            tree.build();
            let mut hits: i64 = 0;
            let mut hash: u64 = 0;
            tree.query_built(&st.str_query_geoms[0], |&item_idx| {
                hits += 1;
                hash = hash.wrapping_add((item_idx as u64) + 1);
            });
            write_cs(verify, out, hits, hash, 0.0)
        }
        OpId::StrtreeQuery50k => {
            let mut hits: i64 = 0;
            let mut hash: u64 = 0;
            for (q, qg) in st.str_query_geoms.iter().enumerate() {
                let q1 = (q as u64) + 1;
                st.prebuilt_tree.query_built(qg, |&item_idx| {
                    hits += 1;
                    hash = hash.wrapping_add(q1.wrapping_mul((item_idx as u64) + 1));
                });
            }
            write_cs(verify, out, hits, hash, 0.0)
        }
        OpId::StrtreeNearest10k => {
            let mut zero_hits: i64 = 0;
            let mut total_dist: f64 = 0.0;
            for (q, qg) in st
                .str_query_geoms
                .iter()
                .take(params.count as usize)
                .enumerate()
            {
                let q_item = st.n_str_items + q;
                let nearest = *st
                    .prebuilt_tree
                    .nearest_generic_built(qg, &q_item, |&a, &b| {
                        box_distance(st.all_boxes[a], st.all_boxes[b])
                    })
                    .expect("non-empty STRtree nearest");
                let d = box_distance(st.all_boxes[nearest], st.all_boxes[q_item]);
                if d == 0.0 {
                    zero_hits += 1;
                }
                total_dist += d;
            }
            write_cs(verify, out, zero_hits, 0, total_dist)
        }
        OpId::ValidIsValidComplex => {
            let v = is_valid(&st.dense_poly).unwrap();
            write_cs(verify, out, i64::from(v), 0, 0.0)
        }
        OpId::ValidIsValidMixedBatch => {
            let mut valid_cnt: i64 = 0;
            let mut weighted: u64 = 0;
            for (i, g) in st.mixed_valid_polys.iter().enumerate() {
                if is_valid(g).unwrap() {
                    valid_cnt += 1;
                    weighted = weighted.wrapping_add((i as u64) + 1);
                }
            }
            write_cs(verify, out, valid_cnt, weighted, 0.0)
        }
        OpId::ValidMakeValidBatch => {
            let mut total_coords: i64 = 0;
            let mut valid_repaired: u64 = 0;
            let mut total_area: f64 = 0.0;
            let mut sink: u64 = 0;
            for g in &st.invalid_polys {
                let r = make_valid(g).unwrap();
                if verify != 0 {
                    total_coords += r.num_points() as i64;
                    total_area += r.area();
                    if is_valid(&r).unwrap() {
                        valid_repaired += 1;
                    }
                } else {
                    sink ^= black_box(&r as *const Geometry as usize as u64);
                }
            }
            if verify != 0 && !out.is_null() {
                *out = EngineChecksum {
                    i64: total_coords,
                    u64: valid_repaired,
                    f64: total_area,
                };
            }
            sink
        }
    }
}

unsafe extern "C" fn rust_mt_prep_worker_create(
    raw_state: *mut c_void,
    lo: usize,
    hi: usize,
) -> *mut c_void {
    let st = &*(raw_state as *const RustState);
    let poly = Box::new(parse_wkb(&st.dense_poly_wkb));
    let poly_ref: &'static Geometry = &*(&*poly as *const Geometry);
    let prep = prepare(poly_ref).unwrap();
    let w0 = create_point_from_xy(500.0, 500.0);
    let w1 = create_point_from_xy(510.0, 510.0);
    let _ = prep.contains(&w0).unwrap();
    let _ = prep.contains(&w1).unwrap();

    let local_pts: Vec<Geometry> = st.query_pts_400k[lo..hi]
        .iter()
        .map(|&(x, y)| create_point_from_xy(x, y))
        .collect();

    let worker = Box::new(RustPrepWorker {
        prep,
        _poly: poly,
        local_pts,
        lo,
    });
    Box::into_raw(worker) as *mut c_void
}

unsafe extern "C" fn rust_mt_prep_worker_run(
    raw_worker: *mut c_void,
    out_hits: *mut i64,
    out_weighted: *mut u64,
) {
    let w = &*(raw_worker as *const RustPrepWorker);
    let mut hits: i64 = 0;
    let mut weighted: u64 = 0;
    for (j, pt) in w.local_pts.iter().enumerate() {
        if w.prep.contains(pt).unwrap() {
            hits += 1;
            weighted = weighted.wrapping_add(((w.lo + j) as u64) + 1);
        }
    }
    *out_hits = hits;
    *out_weighted = weighted;
}

unsafe extern "C" fn rust_mt_prep_worker_destroy(raw_worker: *mut c_void) {
    drop(Box::from_raw(raw_worker as *mut RustPrepWorker));
}

unsafe extern "C" fn rust_mt_buf_worker_create(raw_state: *mut c_void) -> *mut c_void {
    let st = &*(raw_state as *const RustState);
    let local_geoms: Vec<Geometry> = st.mt_buf_wkbs.iter().map(|w| parse_wkb(w)).collect();
    Box::into_raw(Box::new(RustBufWorker { local_geoms })) as *mut c_void
}

unsafe extern "C" fn rust_mt_buf_worker_run_item(
    raw_worker: *mut c_void,
    idx: usize,
    width: f64,
    quad_segs: i32,
    verify: c_int,
    out_coords: *mut i64,
    out_area: *mut f64,
) -> u64 {
    let w = &*(raw_worker as *const RustBufWorker);
    let r = buffer(&w.local_geoms[idx], width, quad_segs).unwrap();
    if verify != 0 {
        *out_coords = r.num_points() as i64;
        *out_area = r.area();
    }
    black_box(&r as *const Geometry as usize as u64)
}

unsafe extern "C" fn rust_mt_buf_worker_destroy(raw_worker: *mut c_void) {
    drop(Box::from_raw(raw_worker as *mut RustBufWorker));
}

static RUST_VTABLE: EngineVTable = EngineVTable {
    name: c"rust".as_ptr(),
    version: rust_version,
    create: rust_create,
    destroy: rust_destroy,
    run_op: rust_run_op,
    mt_prep_worker_create: rust_mt_prep_worker_create,
    mt_prep_worker_run: rust_mt_prep_worker_run,
    mt_prep_worker_destroy: rust_mt_prep_worker_destroy,
    mt_buf_worker_create: rust_mt_buf_worker_create,
    mt_buf_worker_run_item: rust_mt_buf_worker_run_item,
    mt_buf_worker_destroy: rust_mt_buf_worker_destroy,
};

#[no_mangle]
pub extern "C" fn geos_rust_engine_vtable() -> *const EngineVTable {
    &RUST_VTABLE
}
