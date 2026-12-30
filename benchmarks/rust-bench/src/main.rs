use std::env;
use std::fs;
use std::hint::black_box;
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Barrier, Mutex};
use std::thread;
use std::time::Instant;

use geos_rs::{
    buffer, clip_by_rect, concave_hull, contains, convex_hull, create_point_from_xy,
    create_rectangle, delaunay_triangulation, difference, distance, distance_indexed,
    hausdorff_distance, intersection, intersects, is_valid, make_valid, polygonize, prepare,
    relate_string, simplify, topology_preserve_simplify, unary_union, voronoi_diagram, ByteOrder,
    Geometry, PreparedGeometry, StrTree, WKBReader, WKBWriter, WKTReader, WKTWriter,
};

#[derive(Clone, Copy)]
struct Box2D {
    minx: f64,
    miny: f64,
    maxx: f64,
    maxy: f64,
}

#[derive(Clone, Copy, Default)]
struct Checksum {
    i64: i64,
    u64: u64,
    f64: f64,
}

struct Workload {
    name: String,
    category: String,
    op: String,
    ops_per_call: u64,
    iters: usize,
    threads: usize,
    param_f64: f64,
    param_i32: i32,
    count: usize,
    rect: [f64; 4],
    meta: String,
}

#[inline]
fn fnv1a_64(data: &[u8]) -> u64 {
    let mut h: u64 = 14695981039346656037;
    for &b in data {
        h ^= u64::from(b);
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

fn read_bytes(dir: &Path, name: &str) -> Vec<u8> {
    fs::read(dir.join(name)).unwrap_or_else(|e| panic!("Failed to read {name}: {e}"))
}

fn read_text(dir: &Path, name: &str) -> String {
    fs::read_to_string(dir.join(name)).unwrap_or_else(|e| panic!("Failed to read {name}: {e}"))
}

fn read_u64_le(bytes: &[u8], off: usize) -> u64 {
    u64::from_le_bytes(bytes[off..off + 8].try_into().unwrap())
}

fn read_f64_le(bytes: &[u8], off: usize) -> f64 {
    f64::from_le_bytes(bytes[off..off + 8].try_into().unwrap())
}

fn read_points_bin(dir: &Path, name: &str) -> Vec<(f64, f64)> {
    let bytes = read_bytes(dir, name);
    let count = read_u64_le(&bytes, 0) as usize;
    assert_eq!(bytes.len(), 8 + count * 16, "Corrupt points fixture {name}");
    (0..count)
        .map(|i| {
            let off = 8 + i * 16;
            (read_f64_le(&bytes, off), read_f64_le(&bytes, off + 8))
        })
        .collect()
}

fn read_boxes_bin(dir: &Path, name: &str) -> Vec<Box2D> {
    let bytes = read_bytes(dir, name);
    let count = read_u64_le(&bytes, 0) as usize;
    assert_eq!(bytes.len(), 8 + count * 32, "Corrupt boxes fixture {name}");
    (0..count)
        .map(|i| {
            let off = 8 + i * 32;
            Box2D {
                minx: read_f64_le(&bytes, off),
                miny: read_f64_le(&bytes, off + 8),
                maxx: read_f64_le(&bytes, off + 16),
                maxy: read_f64_le(&bytes, off + 24),
            }
        })
        .collect()
}

fn read_wkb_list(dir: &Path, name: &str) -> Vec<Vec<u8>> {
    let bytes = read_bytes(dir, name);
    let count = read_u64_le(&bytes, 0) as usize;
    let mut off = 8;
    let mut items = Vec::with_capacity(count);
    for _ in 0..count {
        let len = read_u64_le(&bytes, off) as usize;
        off += 8;
        items.push(bytes[off..off + len].to_vec());
        off += len;
    }
    items
}

fn parse_wkb(wkb: &[u8]) -> Geometry {
    WKBReader::new().read(wkb).expect("WKB parse failed")
}

fn parse_wkb_list(wkbs: &[Vec<u8>]) -> Vec<Geometry> {
    wkbs.iter().map(|w| parse_wkb(w)).collect()
}

fn load_spec(path: &Path) -> Vec<Workload> {
    let text = fs::read_to_string(path).unwrap_or_else(|e| panic!("Failed to read spec: {e}"));
    let mut out = Vec::new();
    for line in text.lines() {
        let line = line.trim_end_matches('\r');
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols.len(), 11, "Malformed spec line: {line}");
        let mut rect = [0.0; 4];
        if cols[9] != "-" {
            for (k, part) in cols[9].split(',').enumerate() {
                rect[k] = part.parse().unwrap();
            }
        }
        out.push(Workload {
            name: cols[0].to_owned(),
            category: cols[1].to_owned(),
            op: cols[2].to_owned(),
            ops_per_call: cols[3].parse().unwrap(),
            iters: cols[4].parse().unwrap(),
            threads: cols[5].parse().unwrap(),
            param_f64: cols[6].parse().unwrap(),
            param_i32: cols[7].parse().unwrap(),
            count: cols[8].parse().unwrap(),
            rect,
            meta: cols[10].to_owned(),
        });
    }
    out
}

struct OwnedFixtures {
    dense_poly_wkt: String,
    dense_poly_wkb: Vec<u8>,
    mc_wkt: String,
    mc_wkb: Vec<u8>,
    query_pts_100k: Vec<(f64, f64)>,
    query_pts_400k: Vec<(f64, f64)>,
    mt_buf_wkbs: Vec<Vec<u8>>,

    dense_poly: Geometry,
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

impl OwnedFixtures {
    fn load(dir: &Path) -> Self {
        let dense_poly_wkt = read_text(dir, "dense_poly.wkt");
        let dense_poly_wkb = read_bytes(dir, "dense_poly.wkb");
        let mc_wkt = read_text(dir, "multi_collection.wkt");
        let mc_wkb = read_bytes(dir, "multi_collection.wkb");
        let query_pts_100k = read_points_bin(dir, "query_points_100k.bin");
        let query_pts_400k = read_points_bin(dir, "query_points_400k.bin");
        let mt_buf_wkbs = read_wkb_list(dir, "mt_buffer_batch.wkb_list");

        let load_wkb = |name: &str| parse_wkb(&read_bytes(dir, name));
        let dense_poly = parse_wkb(&dense_poly_wkb);
        let mc_geom = parse_wkb(&mc_wkb);
        let overlay_a = load_wkb("overlay_poly_a.wkb");
        let overlay_b = load_wkb("overlay_poly_b.wkb");
        let union_batch = load_wkb("union_batch.wkb");
        let dense_line = load_wkb("dense_linestring.wkb");
        let buffer_poly = load_wkb("buffer_poly.wkb");
        let sites_2k = load_wkb("sites_2k.wkb");
        let sites_10k = load_wkb("sites_10k.wkb");
        let dist_poly_a = load_wkb("dist_poly_a.wkb");
        let dist_poly_b = load_wkb("dist_poly_b.wkb");
        let hausdorff_a = load_wkb("hausdorff_line_a.wkb");
        let hausdorff_b = load_wkb("hausdorff_line_b.wkb");

        let invalid_polys = parse_wkb_list(&read_wkb_list(dir, "invalid_polys_batch.wkb_list"));
        let mixed_valid_polys = parse_wkb_list(&read_wkb_list(dir, "mixed_valid_batch.wkb_list"));
        let polygonize_lines = parse_wkb_list(&read_wkb_list(dir, "polygonize_lines.wkb_list"));
        let pred_poly_batch = parse_wkb_list(&read_wkb_list(dir, "pred_poly_batch.wkb_list"));

        let pt_geoms_100k = query_pts_100k
            .iter()
            .map(|&(x, y)| create_point_from_xy(x, y))
            .collect();
        let warm_pt0 = create_point_from_xy(500.0, 500.0);
        let warm_pt1 = create_point_from_xy(510.0, 510.0);

        let wkt_r = WKTReader::new();
        let mut wkt_w = WKTWriter::new();
        wkt_w.set_trim(true);
        wkt_w.set_rounding_precision(-1);

        let wkb_r = WKBReader::new();
        let mut wkb_w = WKBWriter::new();
        wkb_w.set_output_dimension(2).unwrap();
        wkb_w.set_byte_order(ByteOrder::LittleEndian);
        wkb_w.set_include_srid(false);

        let item_boxes = read_boxes_bin(dir, "strtree_items_50k.bin");
        let query_boxes = read_boxes_bin(dir, "strtree_queries_50k.bin");
        let str_item_geoms: Vec<Geometry> = item_boxes
            .iter()
            .map(|b| create_rectangle(b.minx, b.miny, b.maxx, b.maxy))
            .collect();
        let str_query_geoms: Vec<Geometry> = query_boxes
            .iter()
            .map(|b| create_rectangle(b.minx, b.miny, b.maxx, b.maxy))
            .collect();

        let n_str_items = item_boxes.len();
        let mut all_boxes = Vec::with_capacity(item_boxes.len() + query_boxes.len());
        all_boxes.extend_from_slice(&item_boxes);
        all_boxes.extend_from_slice(&query_boxes);

        let mut prebuilt_tree = StrTree::<usize>::with_capacity(10).unwrap();
        for (idx, g) in str_item_geoms.iter().enumerate() {
            prebuilt_tree.insert(g, idx).unwrap();
        }
        prebuilt_tree.build();

        Self {
            dense_poly_wkt,
            dense_poly_wkb,
            mc_wkt,
            mc_wkb,
            query_pts_100k,
            query_pts_400k,
            mt_buf_wkbs,
            dense_poly,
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
        }
    }
}

struct BenchCtx<'a> {
    st: &'a OwnedFixtures,
    prep_dense: PreparedGeometry<'a>,
    polygonize_refs: Vec<&'a Geometry>,
}

#[inline]
fn count_weighted<F: FnMut(usize) -> bool>(
    n: usize,
    mut pred: F,
    out: Option<&mut Checksum>,
) -> u64 {
    let mut hits: i64 = 0;
    let mut weighted: u64 = 0;
    for i in 0..n {
        if pred(i) {
            hits += 1;
            weighted = weighted.wrapping_add((i as u64) + 1);
        }
    }
    if let Some(cs) = out {
        *cs = Checksum {
            i64: hits,
            u64: weighted,
            f64: 0.0,
        };
    }
    (hits as u64) ^ weighted
}

#[inline]
fn geom_sink(g: &Geometry, out: Option<&mut Checksum>, with_geoms: bool) -> u64 {
    if let Some(cs) = out {
        *cs = Checksum {
            i64: g.num_points() as i64,
            u64: if with_geoms {
                g.num_geometries() as u64
            } else {
                0
            },
            f64: g.area(),
        };
    }
    g.geometry_type_id() as u64
}

#[inline]
fn wkt_write_sink(st: &OwnedFixtures, g: &Geometry, out: Option<&mut Checksum>) -> u64 {
    let s = st.wkt_w.write(g);
    if let Some(cs) = out {
        let h = fnv1a_64(s.as_bytes());
        let back = st.wkt_r.read(&s).unwrap();
        *cs = Checksum {
            i64: s.len() as i64,
            u64: h,
            f64: back.area(),
        };
    }
    (s.len() as u64) ^ u64::from(s.as_bytes()[0])
}

#[inline]
fn wkb_write_sink(st: &OwnedFixtures, g: &Geometry, out: Option<&mut Checksum>) -> u64 {
    let buf = st.wkb_w.write(g).unwrap();
    if let Some(cs) = out {
        *cs = Checksum {
            i64: buf.len() as i64,
            u64: fnv1a_64(&buf),
            f64: 0.0,
        };
    }
    (buf.len() as u64) ^ u64::from(buf[0])
}

#[inline]
fn dist_sink(d: f64, out: Option<&mut Checksum>) -> u64 {
    if let Some(cs) = out {
        *cs = Checksum {
            i64: 0,
            u64: 0,
            f64: d,
        };
    }
    d.to_bits()
}

fn run_single_op(ctx: &BenchCtx<'_>, w: &Workload, out: Option<&mut Checksum>) -> u64 {
    let st = ctx.st;
    match w.op.as_str() {
        "io_wkt_parse_dense_poly" => {
            geom_sink(&st.wkt_r.read(&st.dense_poly_wkt).unwrap(), out, false)
        }
        "io_wkt_write_dense_poly" => wkt_write_sink(st, &st.dense_poly, out),
        "io_wkb_parse_dense_poly" => {
            geom_sink(&st.wkb_r.read(&st.dense_poly_wkb).unwrap(), out, false)
        }
        "io_wkb_write_dense_poly" => wkb_write_sink(st, &st.dense_poly, out),
        "io_wkt_parse_collection" => geom_sink(&st.wkt_r.read(&st.mc_wkt).unwrap(), out, true),
        "io_wkt_write_collection" => wkt_write_sink(st, &st.mc_geom, out),
        "io_wkb_parse_collection" => geom_sink(&st.wkb_r.read(&st.mc_wkb).unwrap(), out, true),
        "io_wkb_write_collection" => wkb_write_sink(st, &st.mc_geom, out),

        "pred_prepared_build_dense" => {
            let p = prepare(&st.dense_poly).unwrap();
            let r = i64::from(p.contains(&st.warm_pt0).unwrap())
                + i64::from(p.contains(&st.warm_pt1).unwrap());
            if let Some(cs) = out {
                *cs = Checksum {
                    i64: r,
                    u64: 0,
                    f64: 0.0,
                };
            }
            r as u64
        }
        "pred_prepared_intersects_100k" => count_weighted(
            st.pt_geoms_100k.len(),
            |i| ctx.prep_dense.intersects(&st.pt_geoms_100k[i]).unwrap(),
            out,
        ),
        "pred_prepared_contains_100k" => count_weighted(
            st.pt_geoms_100k.len(),
            |i| ctx.prep_dense.contains(&st.pt_geoms_100k[i]).unwrap(),
            out,
        ),
        "pred_prepared_contains_xy_100k" => count_weighted(
            st.query_pts_100k.len(),
            |i| {
                let (x, y) = st.query_pts_100k[i];
                ctx.prep_dense.contains_xy(x, y).unwrap()
            },
            out,
        ),
        "pred_unprepared_intersects_500" => count_weighted(
            w.count,
            |i| intersects(&st.dense_poly, &st.pt_geoms_100k[i]).unwrap(),
            out,
        ),
        "pred_unprepared_contains_500" => count_weighted(
            w.count,
            |i| contains(&st.dense_poly, &st.pt_geoms_100k[i]).unwrap(),
            out,
        ),
        "pred_relate_poly_poly" => {
            let im = relate_string(&st.overlay_a, &st.overlay_b).unwrap();
            if let Some(cs) = out {
                *cs = Checksum {
                    i64: im.len() as i64,
                    u64: fnv1a_64(im.as_bytes()),
                    f64: 0.0,
                };
            }
            (im.len() as u64) ^ u64::from(im.as_bytes()[0])
        }
        "pred_prepared_poly_intersects_batch" => count_weighted(
            st.pred_poly_batch.len(),
            |i| ctx.prep_dense.intersects(&st.pred_poly_batch[i]).unwrap(),
            out,
        ),

        "overlay_intersection" => geom_sink(
            &intersection(&st.overlay_a, &st.overlay_b).unwrap(),
            out,
            false,
        ),
        "overlay_difference" => geom_sink(
            &difference(&st.overlay_a, &st.overlay_b).unwrap(),
            out,
            false,
        ),
        "overlay_unary_union" => geom_sink(&unary_union(&st.union_batch).unwrap(), out, false),
        "overlay_clip_by_rect" => geom_sink(
            &clip_by_rect(&st.dense_poly, w.rect[0], w.rect[1], w.rect[2], w.rect[3]).unwrap(),
            out,
            false,
        ),

        "buffer_linestring_pos" => geom_sink(
            &buffer(&st.dense_line, w.param_f64, w.param_i32).unwrap(),
            out,
            false,
        ),
        "buffer_polygon" => geom_sink(
            &buffer(&st.buffer_poly, w.param_f64, w.param_i32).unwrap(),
            out,
            false,
        ),

        "dist_polygon_pair" => dist_sink(distance(&st.dist_poly_a, &st.dist_poly_b).unwrap(), out),
        "dist_indexed_polygon_pair" => dist_sink(
            distance_indexed(&st.dist_poly_a, &st.dist_poly_b).unwrap(),
            out,
        ),
        "dist_hausdorff_linestrings" => dist_sink(
            hausdorff_distance(&st.hausdorff_a, &st.hausdorff_b).unwrap(),
            out,
        ),

        "simplify_dp_dense_poly" => {
            geom_sink(&simplify(&st.dense_poly, w.param_f64).unwrap(), out, false)
        }
        "simplify_tp_dense_poly" => geom_sink(
            &topology_preserve_simplify(&st.dense_poly, w.param_f64).unwrap(),
            out,
            false,
        ),

        "hull_convex_10k" => geom_sink(&convex_hull(&st.sites_10k).unwrap(), out, false),
        "hull_concave_2k" => geom_sink(
            &concave_hull(&st.sites_2k, w.param_f64, w.param_i32 != 0).unwrap(),
            out,
            false,
        ),
        "construct_polygonize_grid" => {
            let g = polygonize(&ctx.polygonize_refs).unwrap();
            if let Some(cs) = out {
                *cs = Checksum {
                    i64: g.num_geometries() as i64,
                    u64: g.num_points() as u64,
                    f64: g.area(),
                };
            }
            g.geometry_type_id() as u64
        }

        "tri_delaunay_2k" | "tri_delaunay_10k" => {
            let sites = if w.op == "tri_delaunay_2k" {
                &st.sites_2k
            } else {
                &st.sites_10k
            };
            let g = delaunay_triangulation(sites, w.param_f64, false).unwrap();
            if let Some(cs) = out {
                *cs = Checksum {
                    i64: g.num_geometries() as i64,
                    u64: 0,
                    f64: g.area(),
                };
            }
            g.geometry_type_id() as u64
        }
        "tri_voronoi_2k" | "tri_voronoi_10k" => {
            let sites = if w.op == "tri_voronoi_2k" {
                &st.sites_2k
            } else {
                &st.sites_10k
            };
            let g = voronoi_diagram(sites, None, w.param_f64, false, false).unwrap();
            if let Some(cs) = out {
                *cs = Checksum {
                    i64: g.num_geometries() as i64,
                    u64: 0,
                    f64: g.area(),
                };
            }
            g.geometry_type_id() as u64
        }

        "strtree_build_50k" => {
            let mut tree = StrTree::<usize>::with_capacity(w.param_i32 as usize).unwrap();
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
            if let Some(cs) = out {
                *cs = Checksum {
                    i64: hits,
                    u64: hash,
                    f64: 0.0,
                };
            }
            (hits as u64) ^ hash
        }
        "strtree_query_50k" => {
            let mut hits: i64 = 0;
            let mut hash: u64 = 0;
            for (q, qg) in st.str_query_geoms.iter().enumerate() {
                let q1 = (q as u64) + 1;
                st.prebuilt_tree.query_built(qg, |&item_idx| {
                    hits += 1;
                    hash = hash.wrapping_add(q1.wrapping_mul((item_idx as u64) + 1));
                });
            }
            if let Some(cs) = out {
                *cs = Checksum {
                    i64: hits,
                    u64: hash,
                    f64: 0.0,
                };
            }
            (hits as u64) ^ hash
        }
        "strtree_nearest_10k" => {
            let mut zero_hits: i64 = 0;
            let mut total_dist: f64 = 0.0;
            for (q, qg) in st.str_query_geoms.iter().take(w.count).enumerate() {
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
            if let Some(cs) = out {
                *cs = Checksum {
                    i64: zero_hits,
                    u64: 0,
                    f64: total_dist,
                };
            }
            zero_hits as u64
        }

        "valid_is_valid_complex" => {
            let v = is_valid(&st.dense_poly).unwrap();
            if let Some(cs) = out {
                *cs = Checksum {
                    i64: i64::from(v),
                    u64: 0,
                    f64: 0.0,
                };
            }
            u64::from(v)
        }
        "valid_is_valid_mixed_batch" => count_weighted(
            st.mixed_valid_polys.len(),
            |i| is_valid(&st.mixed_valid_polys[i]).unwrap(),
            out,
        ),
        "valid_make_valid_batch" => {
            let mut total_coords: i64 = 0;
            let mut valid_repaired: u64 = 0;
            let mut total_area: f64 = 0.0;
            let mut sink: u64 = 0;
            let verify = out.is_some();
            for g in &st.invalid_polys {
                let r = make_valid(g).unwrap();
                if verify {
                    total_coords += r.num_points() as i64;
                    total_area += r.area();
                    if is_valid(&r).unwrap() {
                        valid_repaired += 1;
                    }
                } else {
                    sink ^= r.geometry_type_id() as u64;
                }
            }
            if let Some(cs) = out {
                *cs = Checksum {
                    i64: total_coords,
                    u64: valid_repaired,
                    f64: total_area,
                };
            }
            sink
        }
        other => panic!("Unknown op: {other}"),
    }
}

/// Runs a barrier-synchronized worker body across 1 or N threads cleanly in safe Rust.
fn run_mt<BeforeRound, WorkerBody, CollectCs>(
    n_threads: usize,
    warmup: usize,
    samples: usize,
    before_round: BeforeRound,
    worker_body: WorkerBody,
    collect_cs: CollectCs,
) -> (Vec<u64>, Checksum)
where
    BeforeRound: Fn(bool),
    WorkerBody: Fn(usize, &mut dyn FnMut(&mut dyn FnMut(bool) -> u64)) + Sync,
    CollectCs: Fn() -> Checksum,
{
    let mut times_ns = Vec::with_capacity(samples);

    if n_threads == 1 {
        let mut cs = Checksum::default();
        worker_body(0, &mut |step| {
            before_round(true);
            black_box(step(true));
            cs = collect_cs();
            for _ in 0..warmup {
                before_round(false);
                black_box(step(false));
            }
            for _ in 0..samples {
                before_round(false);
                let t0 = Instant::now();
                black_box(step(false));
                times_ns.push(t0.elapsed().as_nanos() as u64);
            }
        });
        return (times_ns, cs);
    }

    let stop = AtomicBool::new(false);
    let verify_flag = AtomicBool::new(false);
    let start_bar = Barrier::new(n_threads + 1);
    let end_bar = Barrier::new(n_threads + 1);

    let cs = thread::scope(|s| {
        for tid in 0..n_threads {
            let stop = &stop;
            let verify_flag = &verify_flag;
            let start_bar = &start_bar;
            let end_bar = &end_bar;
            let worker_body = &worker_body;
            s.spawn(move || {
                worker_body(tid, &mut |step| loop {
                    start_bar.wait();
                    if stop.load(Ordering::Relaxed) {
                        break;
                    }
                    black_box(step(verify_flag.load(Ordering::Relaxed)));
                    end_bar.wait();
                });
            });
        }

        let dispatch = |verify: bool| {
            verify_flag.store(verify, Ordering::Relaxed);
            before_round(verify);
            start_bar.wait();
            end_bar.wait();
        };

        dispatch(true);
        let cs = collect_cs();
        for _ in 0..warmup {
            dispatch(false);
        }
        for _ in 0..samples {
            verify_flag.store(false, Ordering::Relaxed);
            before_round(false);
            let t0 = Instant::now();
            start_bar.wait();
            end_bar.wait();
            times_ns.push(t0.elapsed().as_nanos() as u64);
        }

        stop.store(true, Ordering::Relaxed);
        start_bar.wait();
        cs
    });

    (times_ns, cs)
}

fn run_mt_prepared_contains(
    st: &OwnedFixtures,
    n_threads: usize,
    warmup: usize,
    samples: usize,
) -> (Vec<u64>, Checksum) {
    let total = st.query_pts_400k.len();
    let slots: Vec<Mutex<(i64, u64)>> = (0..n_threads).map(|_| Mutex::new((0, 0))).collect();

    run_mt(
        n_threads,
        warmup,
        samples,
        |_| {},
        |tid, drive| {
            let poly = parse_wkb(&st.dense_poly_wkb);
            let prep = prepare(&poly).unwrap();
            let w0 = create_point_from_xy(500.0, 500.0);
            let w1 = create_point_from_xy(510.0, 510.0);
            let _ = prep.contains(&w0).unwrap();
            let _ = prep.contains(&w1).unwrap();

            let lo = (total * tid) / n_threads;
            let hi = (total * (tid + 1)) / n_threads;
            let local_pts: Vec<Geometry> = st.query_pts_400k[lo..hi]
                .iter()
                .map(|&(x, y)| create_point_from_xy(x, y))
                .collect();

            drive(&mut |verify| {
                let mut hits: i64 = 0;
                let mut weighted: u64 = 0;
                for (j, pt) in local_pts.iter().enumerate() {
                    if prep.contains(pt).unwrap() {
                        hits += 1;
                        weighted = weighted.wrapping_add(((lo + j) as u64) + 1);
                    }
                }
                if verify {
                    *slots[tid].lock().unwrap() = (hits, weighted);
                }
                (hits as u64) ^ weighted
            });
        },
        || {
            let mut cs = Checksum::default();
            for slot in &slots {
                let (h, w) = *slot.lock().unwrap();
                cs.i64 += h;
                cs.u64 = cs.u64.wrapping_add(w);
            }
            cs
        },
    )
}

fn run_mt_buffer_batch(
    st: &OwnedFixtures,
    wl: &Workload,
    warmup: usize,
    samples: usize,
) -> (Vec<u64>, Checksum) {
    let n_items = st.mt_buf_wkbs.len();
    let next_idx = AtomicUsize::new(0);
    let results: Mutex<Vec<(i64, f64)>> = Mutex::new(vec![(0, 0.0); n_items]);

    run_mt(
        wl.threads,
        warmup,
        samples,
        |_| next_idx.store(0, Ordering::Relaxed),
        |_, drive| {
            let local_geoms = parse_wkb_list(&st.mt_buf_wkbs);
            drive(&mut |verify| {
                let mut sink: u64 = 0;
                let mut local_verify: Vec<(usize, i64, f64)> = Vec::new();
                loop {
                    let idx = next_idx.fetch_add(1, Ordering::Relaxed);
                    if idx >= n_items {
                        break;
                    }
                    let r = buffer(&local_geoms[idx], wl.param_f64, wl.param_i32).unwrap();
                    if verify {
                        local_verify.push((idx, r.num_points() as i64, r.area()));
                    }
                    sink ^= r.geometry_type_id() as u64;
                }
                if verify {
                    let mut guard = results.lock().unwrap();
                    for (idx, c, a) in local_verify {
                        guard[idx] = (c, a);
                    }
                }
                sink
            });
        },
        || {
            let guard = results.lock().unwrap();
            let mut cs = Checksum::default();
            for &(c, a) in guard.iter() {
                cs.i64 += c;
                cs.f64 += a;
            }
            cs
        },
    )
}

fn emit_result(w: &Workload, iters: usize, samples_ns: &[u64], cs: Checksum) {
    let mut out = io::stdout().lock();
    write!(
        out,
        "{{\"name\":\"{}\",\"category\":\"{}\",\"engine\":\"rust\",\"ops_per_call\":{},\"iters_per_sample\":{},\"samples_ns\":[",
        w.name, w.category, w.ops_per_call, iters
    )
    .unwrap();
    for (i, ns) in samples_ns.iter().enumerate() {
        if i > 0 {
            write!(out, ",").unwrap();
        }
        write!(out, "{ns}").unwrap();
    }
    writeln!(
        out,
        "],\"checksum_i64\":{},\"checksum_u64\":{},\"checksum_f64\":{},\"meta\":\"{}\"}}",
        cs.i64, cs.u64, cs.f64, w.meta
    )
    .unwrap();
    out.flush().unwrap();
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut fixtures_dir: Option<PathBuf> = None;
    let mut spec_path: Option<PathBuf> = None;
    let mut smoke = false;
    let mut warmup_override: Option<usize> = None;
    let mut samples_override: Option<usize> = None;
    let mut filter = String::new();
    let mut print_version = false;

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--fixtures" if i + 1 < args.len() => {
                fixtures_dir = Some(PathBuf::from(&args[i + 1]));
                i += 2;
            }
            "--spec" if i + 1 < args.len() => {
                spec_path = Some(PathBuf::from(&args[i + 1]));
                i += 2;
            }
            "--mode" if i + 1 < args.len() => {
                smoke = args[i + 1] == "smoke";
                i += 2;
            }
            "--warmup" if i + 1 < args.len() => {
                warmup_override = Some(args[i + 1].parse().unwrap());
                i += 2;
            }
            "--samples" if i + 1 < args.len() => {
                samples_override = Some(args[i + 1].parse().unwrap());
                i += 2;
            }
            "--filter" if i + 1 < args.len() => {
                filter = args[i + 1].clone();
                i += 2;
            }
            "--version" => {
                print_version = true;
                i += 1;
            }
            other => {
                eprintln!("Unknown arg: {other}");
                std::process::exit(2);
            }
        }
    }

    if print_version {
        println!("{}", geos_rs::geos_version());
        return;
    }

    let (Some(fixtures_dir), Some(spec_path)) = (fixtures_dir, spec_path) else {
        eprintln!("Missing --fixtures <dir> or --spec <workloads.tsv>");
        std::process::exit(2);
    };

    let workloads = load_spec(&spec_path);
    let owned = OwnedFixtures::load(&fixtures_dir);
    let prep_dense = prepare(&owned.dense_poly).unwrap();
    let _ = prep_dense.contains(&owned.warm_pt0).unwrap();
    let _ = prep_dense.contains(&owned.warm_pt1).unwrap();
    let _ = prep_dense.intersects(&owned.pred_poly_batch[0]).unwrap();
    let polygonize_refs: Vec<&Geometry> = owned.polygonize_lines.iter().collect();
    let ctx = BenchCtx {
        st: &owned,
        prep_dense,
        polygonize_refs,
    };

    for w in &workloads {
        if !filter.is_empty() && !w.name.contains(&filter) {
            continue;
        }
        let warmup = warmup_override.unwrap_or(if smoke { 1 } else { 3 });
        let samples = samples_override.unwrap_or(if smoke { 2 } else { 20 });
        let iters = if smoke { 1 } else { w.iters };

        if w.op == "mt_prepared_contains" {
            let (times, cs) = run_mt_prepared_contains(&owned, w.threads, warmup, samples);
            emit_result(w, 1, &times, cs);
            continue;
        }
        if w.op == "mt_buffer_batch" {
            let (times, cs) = run_mt_buffer_batch(&owned, w, warmup, samples);
            emit_result(w, 1, &times, cs);
            continue;
        }

        let mut cs = Checksum::default();
        black_box(run_single_op(&ctx, w, Some(&mut cs)));
        for _ in 0..warmup {
            for _ in 0..iters {
                black_box(run_single_op(&ctx, w, None));
            }
        }

        let mut times_ns = Vec::with_capacity(samples);
        for _ in 0..samples {
            let t0 = Instant::now();
            for _ in 0..iters {
                black_box(run_single_op(&ctx, w, None));
            }
            times_ns.push(t0.elapsed().as_nanos() as u64);
        }
        emit_result(w, iters, &times_ns, cs);
    }
}
