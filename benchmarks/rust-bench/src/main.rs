#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::hint::black_box;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicI64, AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Barrier, Mutex};
use std::thread;
use std::time::Instant;

use geos_rs::{
    buffer, clip_by_rect, concave_hull, convex_hull, create_point_from_xy, create_rectangle,
    delaunay_triangulation, difference, distance, distance_indexed, hausdorff_distance,
    intersection, is_valid, make_valid, polygonize, prepare, relate_string, simplify,
    topology_preserve_simplify, unary_union, voronoi_diagram, ByteOrder, Geometry, StrTree,
    WKBReader, WKBWriter, WKTReader, WKTWriter,
};

#[repr(align(64))]
struct AlignedSlot {
    hits: AtomicI64,
    weighted: AtomicU64,
}

impl AlignedSlot {
    fn new() -> Self {
        Self {
            hits: AtomicI64::new(0),
            weighted: AtomicU64::new(0),
        }
    }
}

#[derive(Clone, Copy)]
struct Box2D {
    minx: f64,
    miny: f64,
    maxx: f64,
    maxy: f64,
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

fn fnv1a_64(data: &[u8]) -> u64 {
    let mut h: u64 = 14695981039346656037;
    for &b in data {
        h ^= b as u64;
        h = h.wrapping_mul(1099511628211);
    }
    h
}

fn read_bytes(path: &Path) -> Vec<u8> {
    fs::read(path).unwrap_or_else(|e| panic!("failed to read {}: {e}", path.display()))
}

fn read_text(path: &Path) -> String {
    fs::read_to_string(path).unwrap_or_else(|e| panic!("failed to read {}: {e}", path.display()))
}

fn read_points_bin(path: &Path) -> Vec<(f64, f64)> {
    let bytes = read_bytes(path);
    let count = u64::from_le_bytes(bytes[0..8].try_into().unwrap()) as usize;
    assert_eq!(bytes.len(), 8 + count * 16);
    let mut out = Vec::with_capacity(count);
    let mut off = 8;
    for _ in 0..count {
        let x = f64::from_le_bytes(bytes[off..off + 8].try_into().unwrap());
        let y = f64::from_le_bytes(bytes[off + 8..off + 16].try_into().unwrap());
        out.push((x, y));
        off += 16;
    }
    out
}

fn read_boxes_bin(path: &Path) -> Vec<Box2D> {
    let bytes = read_bytes(path);
    let count = u64::from_le_bytes(bytes[0..8].try_into().unwrap()) as usize;
    assert_eq!(bytes.len(), 8 + count * 32);
    let mut out = Vec::with_capacity(count);
    let mut off = 8;
    for _ in 0..count {
        let minx = f64::from_le_bytes(bytes[off..off + 8].try_into().unwrap());
        let miny = f64::from_le_bytes(bytes[off + 8..off + 16].try_into().unwrap());
        let maxx = f64::from_le_bytes(bytes[off + 16..off + 24].try_into().unwrap());
        let maxy = f64::from_le_bytes(bytes[off + 24..off + 32].try_into().unwrap());
        out.push(Box2D {
            minx,
            miny,
            maxx,
            maxy,
        });
        off += 32;
    }
    out
}

fn read_wkb_list(path: &Path) -> Vec<Vec<u8>> {
    let bytes = read_bytes(path);
    let mut off = 0;
    let count = u64::from_le_bytes(bytes[off..off + 8].try_into().unwrap()) as usize;
    off += 8;
    let mut out = Vec::with_capacity(count);
    for _ in 0..count {
        let len = u64::from_le_bytes(bytes[off..off + 8].try_into().unwrap()) as usize;
        off += 8;
        out.push(bytes[off..off + len].to_vec());
        off += len;
    }
    out
}

fn parse_wkb(wkb: &[u8]) -> Geometry {
    WKBReader::new().read(wkb).expect("WKB parse failed")
}

struct Checksum {
    i64: i64,
    u64: u64,
    f64: f64,
    meta: String,
}

struct Config {
    fixtures_dir: PathBuf,
    smoke: bool,
    warmup_override: Option<usize>,
    samples_override: Option<usize>,
    filter: String,
}

fn emit_result(
    name: &str,
    category: &str,
    ops_per_call: u64,
    iters_per_sample: usize,
    samples_ns: &[u64],
    cs: &Checksum,
) {
    let mut s = String::with_capacity(256 + samples_ns.len() * 12);
    s.push_str("{\"name\":\"");
    s.push_str(name);
    s.push_str("\",\"category\":\"");
    s.push_str(category);
    s.push_str("\",\"engine\":\"rust\",\"ops_per_call\":");
    s.push_str(&ops_per_call.to_string());
    s.push_str(",\"iters_per_sample\":");
    s.push_str(&iters_per_sample.to_string());
    s.push_str(",\"samples_ns\":[");
    for (i, ns) in samples_ns.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        s.push_str(&ns.to_string());
    }
    s.push_str("],\"checksum_i64\":");
    s.push_str(&cs.i64.to_string());
    s.push_str(",\"checksum_u64\":");
    s.push_str(&cs.u64.to_string());
    s.push_str(&format!(",\"checksum_f64\":{:.15}", cs.f64));
    s.push_str(",\"meta\":\"");
    s.push_str(&cs.meta);
    s.push_str("\"}");
    println!("{s}");
}

#[allow(clippy::too_many_arguments)]
fn run_bench<F, V>(
    cfg: &Config,
    name: &str,
    category: &str,
    ops_per_call: u64,
    full_iters: usize,
    full_samples: usize,
    mut timed_fn: F,
    mut verify_fn: V,
) where
    F: FnMut(),
    V: FnMut() -> Checksum,
{
    if !cfg.filter.is_empty() && !name.contains(&cfg.filter) {
        return;
    }
    let warmup = cfg.warmup_override.unwrap_or(if cfg.smoke { 1 } else { 3 });
    let samples = cfg
        .samples_override
        .unwrap_or(if cfg.smoke { 2 } else { full_samples });
    let iters = if cfg.smoke { 1 } else { full_iters };

    let cs = verify_fn();

    for _ in 0..warmup {
        for _ in 0..iters {
            timed_fn();
        }
    }

    let mut times_ns = Vec::with_capacity(samples);
    for _ in 0..samples {
        let t0 = Instant::now();
        for _ in 0..iters {
            timed_fn();
        }
        let elapsed = t0.elapsed().as_nanos() as u64;
        times_ns.push(elapsed);
    }

    emit_result(name, category, ops_per_call, iters, &times_ns, &cs);
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut cfg = Config {
        fixtures_dir: PathBuf::new(),
        smoke: false,
        warmup_override: None,
        samples_override: None,
        filter: String::new(),
    };

    let mut i = 1;
    while i < args.len() {
        match args[i].as_str() {
            "--fixtures" if i + 1 < args.len() => {
                i += 1;
                cfg.fixtures_dir = PathBuf::from(&args[i]);
            }
            "--mode" if i + 1 < args.len() => {
                i += 1;
                cfg.smoke = args[i] == "smoke";
            }
            "--warmup" if i + 1 < args.len() => {
                i += 1;
                cfg.warmup_override = Some(args[i].parse().unwrap());
            }
            "--samples" if i + 1 < args.len() => {
                i += 1;
                cfg.samples_override = Some(args[i].parse().unwrap());
            }
            "--filter" if i + 1 < args.len() => {
                i += 1;
                cfg.filter = args[i].clone();
            }
            "--version" => {
                println!("{}", geos_rs::geos_version());
                return;
            }
            other => {
                eprintln!("Unknown or incomplete arg: {other}");
                std::process::exit(2);
            }
        }
        i += 1;
    }

    if cfg.fixtures_dir.as_os_str().is_empty() {
        eprintln!("Missing --fixtures <dir>");
        std::process::exit(2);
    }

    let fpath = |name: &str| cfg.fixtures_dir.join(name);

    // Load raw fixtures outside timed loops.
    let dense_poly_wkt = read_text(&fpath("dense_poly.wkt"));
    let dense_poly_wkb = read_bytes(&fpath("dense_poly.wkb"));
    let mc_wkt = read_text(&fpath("multi_collection.wkt"));
    let mc_wkb = read_bytes(&fpath("multi_collection.wkb"));

    let query_pts_100k = read_points_bin(&fpath("query_points_100k.bin"));
    let query_pts_400k = read_points_bin(&fpath("query_points_400k.bin"));

    let overlay_a_wkb = read_bytes(&fpath("overlay_poly_a.wkb"));
    let overlay_b_wkb = read_bytes(&fpath("overlay_poly_b.wkb"));
    let union_batch_wkb = read_bytes(&fpath("union_batch.wkb"));
    let dense_line_wkb = read_bytes(&fpath("dense_linestring.wkb"));
    let buffer_poly_wkb = read_bytes(&fpath("buffer_poly.wkb"));

    let sites_2k_wkb = read_bytes(&fpath("sites_2k.wkb"));
    let sites_10k_wkb = read_bytes(&fpath("sites_10k.wkb"));

    let str_items_boxes = read_boxes_bin(&fpath("strtree_items_50k.bin"));
    let str_queries_boxes = read_boxes_bin(&fpath("strtree_queries_50k.bin"));

    let invalid_wkbs = read_wkb_list(&fpath("invalid_polys_batch.wkb_list"));
    let mixed_valid_wkbs = read_wkb_list(&fpath("mixed_valid_batch.wkb_list"));
    let mt_buf_wkbs = read_wkb_list(&fpath("mt_buffer_batch.wkb_list"));

    let dist_a_wkb = read_bytes(&fpath("dist_poly_a.wkb"));
    let dist_b_wkb = read_bytes(&fpath("dist_poly_b.wkb"));
    let hausdorff_a_wkb = read_bytes(&fpath("hausdorff_line_a.wkb"));
    let hausdorff_b_wkb = read_bytes(&fpath("hausdorff_line_b.wkb"));
    let polygonize_wkbs = read_wkb_list(&fpath("polygonize_lines.wkb_list"));
    let pred_poly_wkbs = read_wkb_list(&fpath("pred_poly_batch.wkb_list"));

    // Pre-parse shared geometries outside timed loops.
    let dense_poly = parse_wkb(&dense_poly_wkb);
    let mc_geom = parse_wkb(&mc_wkb);
    let overlay_a = parse_wkb(&overlay_a_wkb);
    let overlay_b = parse_wkb(&overlay_b_wkb);
    let union_batch = parse_wkb(&union_batch_wkb);
    let dense_line = parse_wkb(&dense_line_wkb);
    let buffer_poly = parse_wkb(&buffer_poly_wkb);
    let sites_2k = parse_wkb(&sites_2k_wkb);
    let sites_10k = parse_wkb(&sites_10k_wkb);
    let dist_poly_a = parse_wkb(&dist_a_wkb);
    let dist_poly_b = parse_wkb(&dist_b_wkb);
    let hausdorff_a = parse_wkb(&hausdorff_a_wkb);
    let hausdorff_b = parse_wkb(&hausdorff_b_wkb);
    let invalid_polys: Vec<Geometry> = invalid_wkbs.iter().map(|w| parse_wkb(w)).collect();
    let mixed_valid_polys: Vec<Geometry> = mixed_valid_wkbs.iter().map(|w| parse_wkb(w)).collect();
    let polygonize_lines: Vec<Geometry> = polygonize_wkbs.iter().map(|w| parse_wkb(w)).collect();
    let pred_poly_batch: Vec<Geometry> = pred_poly_wkbs.iter().map(|w| parse_wkb(w)).collect();

    // =========================================================================
    // 1. I/O Benchmarks
    // =========================================================================
    {
        let wkt_r = WKTReader::new();
        let mut wkt_w = WKTWriter::new();
        wkt_w.set_trim(true);
        wkt_w.set_rounding_precision(-1);

        let wkb_r = WKBReader::new();
        let mut wkb_w = WKBWriter::new();
        wkb_w.set_output_dimension(2).unwrap();
        wkb_w.set_byte_order(ByteOrder::LittleEndian);
        wkb_w.set_include_srid(false);

        run_bench(
            &cfg,
            "io_wkt_parse_dense_poly",
            "io",
            1,
            5,
            18,
            || {
                let g = wkt_r.read(&dense_poly_wkt).unwrap();
                black_box(&g);
            },
            || {
                let g = wkt_r.read(&dense_poly_wkt).unwrap();
                Checksum {
                    i64: g.num_points() as i64,
                    u64: 0,
                    f64: g.area(),
                    meta: "14k_vert_poly".to_owned(),
                }
            },
        );

        run_bench(
            &cfg,
            "io_wkt_write_dense_poly",
            "io",
            1,
            5,
            18,
            || {
                let s = wkt_w.write(&dense_poly);
                black_box(s.len());
                black_box(s.as_bytes()[0]);
            },
            || {
                let s = wkt_w.write(&dense_poly);
                let h = fnv1a_64(s.as_bytes());
                let back = wkt_r.read(&s).unwrap();
                Checksum {
                    i64: s.len() as i64,
                    u64: h,
                    f64: back.area(),
                    meta: "exact_wkt_fnv1a".to_owned(),
                }
            },
        );

        run_bench(
            &cfg,
            "io_wkb_parse_dense_poly",
            "io",
            1,
            50,
            21,
            || {
                let g = wkb_r.read(&dense_poly_wkb).unwrap();
                black_box(&g);
            },
            || {
                let g = wkb_r.read(&dense_poly_wkb).unwrap();
                Checksum {
                    i64: g.num_points() as i64,
                    u64: 0,
                    f64: g.area(),
                    meta: "14k_vert_poly".to_owned(),
                }
            },
        );

        run_bench(
            &cfg,
            "io_wkb_write_dense_poly",
            "io",
            1,
            50,
            21,
            || {
                let buf = wkb_w.write(&dense_poly).unwrap();
                black_box(buf.len());
                black_box(buf[0]);
            },
            || {
                let buf = wkb_w.write(&dense_poly).unwrap();
                Checksum {
                    i64: buf.len() as i64,
                    u64: fnv1a_64(&buf),
                    f64: 0.0,
                    meta: "exact_wkb_fnv1a".to_owned(),
                }
            },
        );

        run_bench(
            &cfg,
            "io_wkt_parse_collection",
            "io",
            1,
            5,
            18,
            || {
                let g = wkt_r.read(&mc_wkt).unwrap();
                black_box(&g);
            },
            || {
                let g = wkt_r.read(&mc_wkt).unwrap();
                Checksum {
                    i64: g.num_points() as i64,
                    u64: g.num_geometries() as u64,
                    f64: g.area(),
                    meta: "700_geoms".to_owned(),
                }
            },
        );

        run_bench(
            &cfg,
            "io_wkt_write_collection",
            "io",
            1,
            5,
            18,
            || {
                let s = wkt_w.write(&mc_geom);
                black_box(s.len());
                black_box(s.as_bytes()[0]);
            },
            || {
                let s = wkt_w.write(&mc_geom);
                let h = fnv1a_64(s.as_bytes());
                let back = wkt_r.read(&s).unwrap();
                Checksum {
                    i64: s.len() as i64,
                    u64: h,
                    f64: back.area(),
                    meta: "exact_wkt_fnv1a".to_owned(),
                }
            },
        );

        run_bench(
            &cfg,
            "io_wkb_parse_collection",
            "io",
            1,
            50,
            21,
            || {
                let g = wkb_r.read(&mc_wkb).unwrap();
                black_box(&g);
            },
            || {
                let g = wkb_r.read(&mc_wkb).unwrap();
                Checksum {
                    i64: g.num_points() as i64,
                    u64: g.num_geometries() as u64,
                    f64: g.area(),
                    meta: "700_geoms".to_owned(),
                }
            },
        );

        run_bench(
            &cfg,
            "io_wkb_write_collection",
            "io",
            1,
            50,
            21,
            || {
                let buf = wkb_w.write(&mc_geom).unwrap();
                black_box(buf.len());
                black_box(buf[0]);
            },
            || {
                let buf = wkb_w.write(&mc_geom).unwrap();
                Checksum {
                    i64: buf.len() as i64,
                    u64: fnv1a_64(&buf),
                    f64: 0.0,
                    meta: "exact_wkb_fnv1a".to_owned(),
                }
            },
        );
    }

    // =========================================================================
    // 2. Predicates Benchmarks
    // =========================================================================
    {
        let pt_geoms_100k: Vec<Geometry> = query_pts_100k
            .iter()
            .map(|&(x, y)| create_point_from_xy(x, y))
            .collect();

        let warm_pt0 = create_point_from_xy(500.0, 500.0);
        let warm_pt1 = create_point_from_xy(510.0, 510.0);

        run_bench(
            &cfg,
            "pred_prepared_build_dense",
            "predicates",
            1,
            5,
            18,
            || {
                let p = prepare(&dense_poly).unwrap();
                let r0 = p.contains(&warm_pt0).unwrap();
                let r1 = p.contains(&warm_pt1).unwrap();
                black_box(r0);
                black_box(r1);
            },
            || {
                let p = prepare(&dense_poly).unwrap();
                let r0 = i64::from(p.contains(&warm_pt0).unwrap());
                let r1 = i64::from(p.contains(&warm_pt1).unwrap());
                Checksum {
                    i64: r0 + r1,
                    u64: 0,
                    f64: 0.0,
                    meta: "prepare_plus_pia_index".to_owned(),
                }
            },
        );

        let prep = prepare(&dense_poly).unwrap();
        let _ = prep.contains(&warm_pt0).unwrap();
        let _ = prep.contains(&warm_pt1).unwrap();
        let _ = prep.intersects(&pred_poly_batch[0]).unwrap();

        let run_prep_intersects = || -> Checksum {
            let mut hits: i64 = 0;
            let mut weighted: u64 = 0;
            for (i, pt) in pt_geoms_100k.iter().enumerate() {
                if prep.intersects(pt).unwrap() {
                    hits += 1;
                    weighted = weighted.wrapping_add((i as u64) + 1);
                }
            }
            black_box(hits);
            black_box(weighted);
            Checksum {
                i64: hits,
                u64: weighted,
                f64: 0.0,
                meta: "100k_pts_vs_14k_poly".to_owned(),
            }
        };

        let run_prep_contains = || -> Checksum {
            let mut hits: i64 = 0;
            let mut weighted: u64 = 0;
            for (i, pt) in pt_geoms_100k.iter().enumerate() {
                if prep.contains(pt).unwrap() {
                    hits += 1;
                    weighted = weighted.wrapping_add((i as u64) + 1);
                }
            }
            black_box(hits);
            black_box(weighted);
            Checksum {
                i64: hits,
                u64: weighted,
                f64: 0.0,
                meta: "100k_pts_vs_14k_poly".to_owned(),
            }
        };

        let run_prep_contains_xy = || -> Checksum {
            let mut hits: i64 = 0;
            let mut weighted: u64 = 0;
            for (i, &(x, y)) in query_pts_100k.iter().enumerate() {
                if prep.contains_xy(x, y).unwrap() {
                    hits += 1;
                    weighted = weighted.wrapping_add((i as u64) + 1);
                }
            }
            black_box(hits);
            black_box(weighted);
            Checksum {
                i64: hits,
                u64: weighted,
                f64: 0.0,
                meta: "100k_xy_vs_14k_poly".to_owned(),
            }
        };

        let unprep_n = 500usize;
        let run_unprep_intersects = || -> Checksum {
            let mut hits: i64 = 0;
            let mut weighted: u64 = 0;
            for (i, pt) in pt_geoms_100k.iter().take(unprep_n).enumerate() {
                if geos_rs::intersects(&dense_poly, pt).unwrap() {
                    hits += 1;
                    weighted = weighted.wrapping_add((i as u64) + 1);
                }
            }
            black_box(hits);
            black_box(weighted);
            Checksum {
                i64: hits,
                u64: weighted,
                f64: 0.0,
                meta: "500_pts_vs_14k_poly".to_owned(),
            }
        };

        let run_unprep_contains = || -> Checksum {
            let mut hits: i64 = 0;
            let mut weighted: u64 = 0;
            for (i, pt) in pt_geoms_100k.iter().take(unprep_n).enumerate() {
                if geos_rs::contains(&dense_poly, pt).unwrap() {
                    hits += 1;
                    weighted = weighted.wrapping_add((i as u64) + 1);
                }
            }
            black_box(hits);
            black_box(weighted);
            Checksum {
                i64: hits,
                u64: weighted,
                f64: 0.0,
                meta: "500_pts_vs_14k_poly".to_owned(),
            }
        };

        let run_prep_poly_intersects = || -> Checksum {
            let mut hits: i64 = 0;
            let mut weighted: u64 = 0;
            for (i, poly) in pred_poly_batch.iter().enumerate() {
                if prep.intersects(poly).unwrap() {
                    hits += 1;
                    weighted = weighted.wrapping_add((i as u64) + 1);
                }
            }
            black_box(hits);
            black_box(weighted);
            Checksum {
                i64: hits,
                u64: weighted,
                f64: 0.0,
                meta: "200_polys_vs_14k_poly".to_owned(),
            }
        };

        run_bench(
            &cfg,
            "pred_prepared_intersects_100k",
            "predicates",
            100_000,
            1,
            18,
            || {
                let _ = run_prep_intersects();
            },
            run_prep_intersects,
        );
        run_bench(
            &cfg,
            "pred_prepared_contains_100k",
            "predicates",
            100_000,
            1,
            18,
            || {
                let _ = run_prep_contains();
            },
            run_prep_contains,
        );
        run_bench(
            &cfg,
            "pred_prepared_contains_xy_100k",
            "predicates",
            100_000,
            1,
            18,
            || {
                let _ = run_prep_contains_xy();
            },
            run_prep_contains_xy,
        );
        run_bench(
            &cfg,
            "pred_unprepared_intersects_500",
            "predicates",
            unprep_n as u64,
            1,
            15,
            || {
                let _ = run_unprep_intersects();
            },
            run_unprep_intersects,
        );
        run_bench(
            &cfg,
            "pred_unprepared_contains_500",
            "predicates",
            unprep_n as u64,
            1,
            15,
            || {
                let _ = run_unprep_contains();
            },
            run_unprep_contains,
        );

        run_bench(
            &cfg,
            "pred_relate_poly_poly",
            "predicates",
            1,
            5,
            18,
            || {
                let im = relate_string(&overlay_a, &overlay_b).unwrap();
                black_box(im.len());
                black_box(im.as_bytes()[0]);
            },
            || {
                let im = relate_string(&overlay_a, &overlay_b).unwrap();
                Checksum {
                    i64: im.len() as i64,
                    u64: fnv1a_64(im.as_bytes()),
                    f64: 0.0,
                    meta: "3.6k_x_3.6k_de9im".to_owned(),
                }
            },
        );

        run_bench(
            &cfg,
            "pred_prepared_poly_intersects_batch",
            "predicates",
            pred_poly_batch.len() as u64,
            5,
            18,
            || {
                let _ = run_prep_poly_intersects();
            },
            run_prep_poly_intersects,
        );
    }

    // =========================================================================
    // 3. Overlay Benchmarks
    // =========================================================================
    run_bench(
        &cfg,
        "overlay_intersection",
        "overlay",
        1,
        5,
        18,
        || {
            let g = intersection(&overlay_a, &overlay_b).unwrap();
            black_box(&g);
        },
        || {
            let g = intersection(&overlay_a, &overlay_b).unwrap();
            Checksum {
                i64: g.num_points() as i64,
                u64: 0,
                f64: g.area(),
                meta: "3.6k_x_3.6k_polys".to_owned(),
            }
        },
    );

    run_bench(
        &cfg,
        "overlay_difference",
        "overlay",
        1,
        5,
        18,
        || {
            let g = difference(&overlay_a, &overlay_b).unwrap();
            black_box(&g);
        },
        || {
            let g = difference(&overlay_a, &overlay_b).unwrap();
            Checksum {
                i64: g.num_points() as i64,
                u64: 0,
                f64: g.area(),
                meta: "3.6k_x_3.6k_polys".to_owned(),
            }
        },
    );

    run_bench(
        &cfg,
        "overlay_unary_union",
        "overlay",
        1,
        1,
        15,
        || {
            let g = unary_union(&union_batch).unwrap();
            black_box(&g);
        },
        || {
            let g = unary_union(&union_batch).unwrap();
            Checksum {
                i64: g.num_points() as i64,
                u64: 0,
                f64: g.area(),
                meta: "200_overlapping_polys".to_owned(),
            }
        },
    );

    run_bench(
        &cfg,
        "overlay_clip_by_rect",
        "overlay",
        1,
        10,
        18,
        || {
            let g = clip_by_rect(&dense_poly, 200.0, 200.0, 800.0, 800.0).unwrap();
            black_box(&g);
        },
        || {
            let g = clip_by_rect(&dense_poly, 200.0, 200.0, 800.0, 800.0).unwrap();
            Checksum {
                i64: g.num_points() as i64,
                u64: 0,
                f64: g.area(),
                meta: "14k_poly_clip_rect".to_owned(),
            }
        },
    );

    // =========================================================================
    // 4. Buffer Benchmarks
    // =========================================================================
    run_bench(
        &cfg,
        "buffer_linestring_pos",
        "buffer",
        1,
        1,
        15,
        || {
            let g = buffer(&dense_line, 2.5, 8).unwrap();
            black_box(&g);
        },
        || {
            let g = buffer(&dense_line, 2.5, 8).unwrap();
            Checksum {
                i64: g.num_points() as i64,
                u64: 0,
                f64: g.area(),
                meta: "2k_line_w2.5_q8".to_owned(),
            }
        },
    );

    run_bench(
        &cfg,
        "buffer_polygon_pos",
        "buffer",
        1,
        5,
        18,
        || {
            let g = buffer(&buffer_poly, 3.0, 8).unwrap();
            black_box(&g);
        },
        || {
            let g = buffer(&buffer_poly, 3.0, 8).unwrap();
            Checksum {
                i64: g.num_points() as i64,
                u64: 0,
                f64: g.area(),
                meta: "1.9k_poly_w+3.0_q8".to_owned(),
            }
        },
    );

    run_bench(
        &cfg,
        "buffer_polygon_neg",
        "buffer",
        1,
        5,
        18,
        || {
            let g = buffer(&buffer_poly, -2.0, 8).unwrap();
            black_box(&g);
        },
        || {
            let g = buffer(&buffer_poly, -2.0, 8).unwrap();
            Checksum {
                i64: g.num_points() as i64,
                u64: 0,
                f64: g.area(),
                meta: "1.9k_poly_w-2.0_q8".to_owned(),
            }
        },
    );

    // =========================================================================
    // 5. Distance Benchmarks
    // =========================================================================
    run_bench(
        &cfg,
        "dist_polygon_pair",
        "distance",
        1,
        5,
        18,
        || {
            let d = distance(&dist_poly_a, &dist_poly_b).unwrap();
            black_box(d);
        },
        || {
            let d = distance(&dist_poly_a, &dist_poly_b).unwrap();
            Checksum {
                i64: 0,
                u64: 0,
                f64: d,
                meta: "2k_x_2k_disjoint_polys".to_owned(),
            }
        },
    );

    run_bench(
        &cfg,
        "dist_indexed_polygon_pair",
        "distance",
        1,
        5,
        18,
        || {
            let d = distance_indexed(&dist_poly_a, &dist_poly_b).unwrap();
            black_box(d);
        },
        || {
            let d = distance_indexed(&dist_poly_a, &dist_poly_b).unwrap();
            Checksum {
                i64: 0,
                u64: 0,
                f64: d,
                meta: "2k_x_2k_indexed_facet".to_owned(),
            }
        },
    );

    run_bench(
        &cfg,
        "dist_hausdorff_linestrings",
        "distance",
        1,
        1,
        15,
        || {
            let d = hausdorff_distance(&hausdorff_a, &hausdorff_b).unwrap();
            black_box(d);
        },
        || {
            let d = hausdorff_distance(&hausdorff_a, &hausdorff_b).unwrap();
            Checksum {
                i64: 0,
                u64: 0,
                f64: d,
                meta: "1k_x_1k_lines".to_owned(),
            }
        },
    );

    // =========================================================================
    // 6. Simplify Benchmarks
    // =========================================================================
    run_bench(
        &cfg,
        "simplify_dp_dense_poly",
        "simplify",
        1,
        10,
        18,
        || {
            let g = simplify(&dense_poly, 2.0).unwrap();
            black_box(&g);
        },
        || {
            let g = simplify(&dense_poly, 2.0).unwrap();
            Checksum {
                i64: g.num_points() as i64,
                u64: 0,
                f64: g.area(),
                meta: "14k_poly_dp_tol2".to_owned(),
            }
        },
    );

    run_bench(
        &cfg,
        "simplify_tp_dense_poly",
        "simplify",
        1,
        5,
        18,
        || {
            let g = topology_preserve_simplify(&dense_poly, 2.0).unwrap();
            black_box(&g);
        },
        || {
            let g = topology_preserve_simplify(&dense_poly, 2.0).unwrap();
            Checksum {
                i64: g.num_points() as i64,
                u64: 0,
                f64: g.area(),
                meta: "14k_poly_tp_tol2".to_owned(),
            }
        },
    );

    // =========================================================================
    // 7. Construction (Hulls & Polygonize) Benchmarks
    // =========================================================================
    run_bench(
        &cfg,
        "hull_convex_10k",
        "construction",
        10_000,
        10,
        18,
        || {
            let g = convex_hull(&sites_10k).unwrap();
            black_box(&g);
        },
        || {
            let g = convex_hull(&sites_10k).unwrap();
            Checksum {
                i64: g.num_points() as i64,
                u64: 0,
                f64: g.area(),
                meta: "10k_sites_convex".to_owned(),
            }
        },
    );

    run_bench(
        &cfg,
        "hull_concave_2k",
        "construction",
        2000,
        1,
        15,
        || {
            let g = concave_hull(&sites_2k, 0.15, false).unwrap();
            black_box(&g);
        },
        || {
            let g = concave_hull(&sites_2k, 0.15, false).unwrap();
            Checksum {
                i64: g.num_points() as i64,
                u64: 0,
                f64: g.area(),
                meta: "2k_sites_ratio0.15".to_owned(),
            }
        },
    );

    {
        let line_refs: Vec<&Geometry> = polygonize_lines.iter().collect();
        run_bench(
            &cfg,
            "construct_polygonize_grid",
            "construction",
            line_refs.len() as u64,
            5,
            18,
            || {
                let g = polygonize(&line_refs).unwrap();
                black_box(&g);
            },
            || {
                let g = polygonize(&line_refs).unwrap();
                Checksum {
                    i64: g.num_geometries() as i64,
                    u64: g.num_points() as u64,
                    f64: g.area(),
                    meta: "840_segs_400_faces".to_owned(),
                }
            },
        );
    }

    // =========================================================================
    // 8. Triangulation Benchmarks
    // =========================================================================
    run_bench(
        &cfg,
        "tri_delaunay_2k",
        "triangulation",
        2000,
        3,
        18,
        || {
            let g = delaunay_triangulation(&sites_2k, 0.0, false).unwrap();
            black_box(&g);
        },
        || {
            let g = delaunay_triangulation(&sites_2k, 0.0, false).unwrap();
            Checksum {
                i64: g.num_geometries() as i64,
                u64: 0,
                f64: g.area(),
                meta: "2k_sites_triangles".to_owned(),
            }
        },
    );

    run_bench(
        &cfg,
        "tri_delaunay_10k",
        "triangulation",
        10_000,
        1,
        15,
        || {
            let g = delaunay_triangulation(&sites_10k, 0.0, false).unwrap();
            black_box(&g);
        },
        || {
            let g = delaunay_triangulation(&sites_10k, 0.0, false).unwrap();
            Checksum {
                i64: g.num_geometries() as i64,
                u64: 0,
                f64: g.area(),
                meta: "10k_sites_triangles".to_owned(),
            }
        },
    );

    run_bench(
        &cfg,
        "tri_voronoi_2k",
        "triangulation",
        2000,
        1,
        18,
        || {
            let g = voronoi_diagram(&sites_2k, None, 0.0, false, false).unwrap();
            black_box(&g);
        },
        || {
            let g = voronoi_diagram(&sites_2k, None, 0.0, false, false).unwrap();
            Checksum {
                i64: g.num_geometries() as i64,
                u64: 0,
                f64: g.area(),
                meta: "2k_sites_cells".to_owned(),
            }
        },
    );

    run_bench(
        &cfg,
        "tri_voronoi_10k",
        "triangulation",
        10_000,
        1,
        15,
        || {
            let g = voronoi_diagram(&sites_10k, None, 0.0, false, false).unwrap();
            black_box(&g);
        },
        || {
            let g = voronoi_diagram(&sites_10k, None, 0.0, false, false).unwrap();
            Checksum {
                i64: g.num_geometries() as i64,
                u64: 0,
                f64: g.area(),
                meta: "10k_sites_cells".to_owned(),
            }
        },
    );

    // =========================================================================
    // 9. Spatial Index (STRtree) Benchmarks
    // =========================================================================
    {
        let item_geoms: Vec<Geometry> = str_items_boxes
            .iter()
            .map(|b| create_rectangle(b.minx, b.miny, b.maxx, b.maxy))
            .collect();
        let query_geoms: Vec<Geometry> = str_queries_boxes
            .iter()
            .map(|b| create_rectangle(b.minx, b.miny, b.maxx, b.maxy))
            .collect();

        let mut all_boxes = Vec::with_capacity(str_items_boxes.len() + str_queries_boxes.len());
        all_boxes.extend_from_slice(&str_items_boxes);
        all_boxes.extend_from_slice(&str_queries_boxes);
        let n_items = str_items_boxes.len();

        let run_str_build = || -> Checksum {
            let mut tree = StrTree::<usize>::with_capacity(10).unwrap();
            for (idx, g) in item_geoms.iter().enumerate() {
                tree.insert(g, idx).unwrap();
            }
            tree.build();
            let mut hits: i64 = 0;
            let mut hash: u64 = 0;
            tree.query_built(&query_geoms[0], |&item_idx| {
                hits += 1;
                hash = hash.wrapping_add((item_idx as u64) + 1);
            });
            black_box(hits);
            black_box(hash);
            Checksum {
                i64: hits,
                u64: hash,
                f64: 0.0,
                meta: "50k_items_cap10".to_owned(),
            }
        };

        run_bench(
            &cfg,
            "strtree_build_50k",
            "spatial_index",
            50_000,
            1,
            18,
            || {
                let _ = run_str_build();
            },
            run_str_build,
        );

        let mut prebuilt = StrTree::<usize>::with_capacity(10).unwrap();
        for (idx, g) in item_geoms.iter().enumerate() {
            prebuilt.insert(g, idx).unwrap();
        }
        prebuilt.build();

        let run_str_query = || -> Checksum {
            let mut hits: i64 = 0;
            let mut hash: u64 = 0;
            for (q, qg) in query_geoms.iter().enumerate() {
                let q1 = (q as u64) + 1;
                prebuilt.query_built(qg, |&item_idx| {
                    hits += 1;
                    hash = hash.wrapping_add(q1.wrapping_mul((item_idx as u64) + 1));
                });
            }
            black_box(hits);
            black_box(hash);
            Checksum {
                i64: hits,
                u64: hash,
                f64: 0.0,
                meta: "50k_queries_vs_50k_items".to_owned(),
            }
        };

        run_bench(
            &cfg,
            "strtree_query_50k",
            "spatial_index",
            50_000,
            1,
            18,
            || {
                let _ = run_str_query();
            },
            run_str_query,
        );

        let nn_queries = 10_000usize;
        let run_str_nearest = || -> Checksum {
            let mut zero_hits: i64 = 0;
            let mut total_dist: f64 = 0.0;
            for (q, qg) in query_geoms.iter().take(nn_queries).enumerate() {
                let q_item = n_items + q;
                let nearest = *prebuilt
                    .nearest_generic_built(qg, &q_item, |&a, &b| {
                        box_distance(all_boxes[a], all_boxes[b])
                    })
                    .expect("non-empty STRtree nearest");
                let d = box_distance(all_boxes[nearest], all_boxes[q_item]);
                if d == 0.0 {
                    zero_hits += 1;
                }
                total_dist += d;
            }
            black_box(zero_hits);
            black_box(total_dist);
            Checksum {
                i64: zero_hits,
                u64: 0,
                f64: total_dist,
                meta: "10k_nn_vs_50k_items".to_owned(),
            }
        };

        run_bench(
            &cfg,
            "strtree_nearest_10k",
            "spatial_index",
            nn_queries as u64,
            1,
            18,
            || {
                let _ = run_str_nearest();
            },
            run_str_nearest,
        );
    }

    // =========================================================================
    // 10. Validation Benchmarks
    // =========================================================================
    run_bench(
        &cfg,
        "valid_is_valid_complex",
        "validation",
        1,
        5,
        18,
        || {
            let v = is_valid(&dense_poly).unwrap();
            black_box(v);
        },
        || {
            let v = is_valid(&dense_poly).unwrap();
            Checksum {
                i64: i64::from(v),
                u64: 0,
                f64: 0.0,
                meta: "14k_valid_poly".to_owned(),
            }
        },
    );

    let run_is_valid_mixed = || -> Checksum {
        let mut valid_cnt: i64 = 0;
        let mut weighted: u64 = 0;
        for (i, g) in mixed_valid_polys.iter().enumerate() {
            if is_valid(g).unwrap() {
                valid_cnt += 1;
                weighted = weighted.wrapping_add((i as u64) + 1);
            }
        }
        black_box(valid_cnt);
        black_box(weighted);
        Checksum {
            i64: valid_cnt,
            u64: weighted,
            f64: 0.0,
            meta: "50_valid_50_invalid_polys".to_owned(),
        }
    };

    run_bench(
        &cfg,
        "valid_is_valid_mixed_batch",
        "validation",
        mixed_valid_polys.len() as u64,
        5,
        18,
        || {
            let _ = run_is_valid_mixed();
        },
        run_is_valid_mixed,
    );

    run_bench(
        &cfg,
        "valid_make_valid_batch",
        "validation",
        invalid_polys.len() as u64,
        1,
        15,
        || {
            for g in &invalid_polys {
                let r = make_valid(g).unwrap();
                black_box(&r);
            }
        },
        || {
            let mut total_coords: i64 = 0;
            let mut valid_repaired: u64 = 0;
            let mut total_area: f64 = 0.0;
            for g in &invalid_polys {
                let r = make_valid(g).unwrap();
                total_coords += r.num_points() as i64;
                total_area += r.area();
                if is_valid(&r).unwrap() {
                    valid_repaired += 1;
                }
            }
            Checksum {
                i64: total_coords,
                u64: valid_repaired,
                f64: total_area,
                meta: "100_invalid_repaired".to_owned(),
            }
        },
    );

    // =========================================================================
    // 11. Multithreaded Scaling Benchmarks (1 vs 4 vs 8 threads)
    // =========================================================================
    // Workload A: Prepared Contains on 400k points (lock-free cache-line-aligned slots).
    {
        let query_pts_400k_arc = Arc::new(query_pts_400k);
        let dense_poly_wkb_arc = Arc::new(dense_poly_wkb.clone());

        for n_threads in [1usize, 4, 8] {
            let bname = format!("mt_prepared_contains_{n_threads}t");
            if !cfg.filter.is_empty() && !bname.contains(&cfg.filter) {
                continue;
            }
            if n_threads == 1 {
                let pt_geoms_400k: Vec<Geometry> = query_pts_400k_arc
                    .iter()
                    .map(|&(x, y)| create_point_from_xy(x, y))
                    .collect();
                let prep = prepare(&dense_poly).unwrap();
                let w0 = create_point_from_xy(500.0, 500.0);
                let w1 = create_point_from_xy(510.0, 510.0);
                let _ = prep.contains(&w0).unwrap();
                let _ = prep.contains(&w1).unwrap();
                let run_fn = || -> Checksum {
                    let mut hits: i64 = 0;
                    let mut weighted: u64 = 0;
                    for (i, pt) in pt_geoms_400k.iter().enumerate() {
                        if prep.contains(pt).unwrap() {
                            hits += 1;
                            weighted = weighted.wrapping_add((i as u64) + 1);
                        }
                    }
                    black_box(hits);
                    black_box(weighted);
                    Checksum {
                        i64: hits,
                        u64: weighted,
                        f64: 0.0,
                        meta: "400k_pts_1t".to_owned(),
                    }
                };
                run_bench(
                    &cfg,
                    &bname,
                    "multithreaded",
                    400_000,
                    1,
                    15,
                    || {
                        let _ = run_fn();
                    },
                    run_fn,
                );
            } else {
                let warmup = cfg.warmup_override.unwrap_or(if cfg.smoke { 1 } else { 3 });
                let samples = cfg
                    .samples_override
                    .unwrap_or(if cfg.smoke { 2 } else { 15 });

                let stop = Arc::new(AtomicBool::new(false));
                let start_bar = Arc::new(Barrier::new(n_threads + 1));
                let end_bar = Arc::new(Barrier::new(n_threads + 1));
                let slots: Arc<Vec<AlignedSlot>> =
                    Arc::new((0..n_threads).map(|_| AlignedSlot::new()).collect());

                let total = query_pts_400k_arc.len();
                let mut handles = Vec::with_capacity(n_threads);
                for tid in 0..n_threads {
                    let stop = Arc::clone(&stop);
                    let start_bar = Arc::clone(&start_bar);
                    let end_bar = Arc::clone(&end_bar);
                    let slots = Arc::clone(&slots);
                    let pts_xy = Arc::clone(&query_pts_400k_arc);
                    let poly_wkb = Arc::clone(&dense_poly_wkb_arc);
                    handles.push(thread::spawn(move || {
                        let tpoly = parse_wkb(&poly_wkb);
                        let tprep = prepare(&tpoly).unwrap();
                        let w0 = create_point_from_xy(500.0, 500.0);
                        let w1 = create_point_from_xy(510.0, 510.0);
                        let _ = tprep.contains(&w0).unwrap();
                        let _ = tprep.contains(&w1).unwrap();

                        let lo = (total * tid) / n_threads;
                        let hi = (total * (tid + 1)) / n_threads;
                        let local_pts: Vec<Geometry> = pts_xy[lo..hi]
                            .iter()
                            .map(|&(x, y)| create_point_from_xy(x, y))
                            .collect();

                        loop {
                            start_bar.wait();
                            if stop.load(Ordering::Relaxed) {
                                break;
                            }
                            let mut hits: i64 = 0;
                            let mut weighted: u64 = 0;
                            for (j, pt) in local_pts.iter().enumerate() {
                                if tprep.contains(pt).unwrap() {
                                    hits += 1;
                                    weighted = weighted.wrapping_add(((lo + j) as u64) + 1);
                                }
                            }
                            slots[tid].hits.store(hits, Ordering::Relaxed);
                            slots[tid].weighted.store(weighted, Ordering::Relaxed);
                            end_bar.wait();
                        }
                    }));
                }

                let run_once = || -> Checksum {
                    start_bar.wait();
                    end_bar.wait();
                    let mut hits: i64 = 0;
                    let mut weighted: u64 = 0;
                    for slot in slots.iter() {
                        hits += slot.hits.load(Ordering::Relaxed);
                        weighted = weighted.wrapping_add(slot.weighted.load(Ordering::Relaxed));
                    }
                    black_box(hits);
                    black_box(weighted);
                    Checksum {
                        i64: hits,
                        u64: weighted,
                        f64: 0.0,
                        meta: format!("400k_pts_{n_threads}t"),
                    }
                };

                let cs = run_once();
                for _ in 0..warmup {
                    let _ = run_once();
                }

                let mut times_ns = Vec::with_capacity(samples);
                for _ in 0..samples {
                    let t0 = Instant::now();
                    start_bar.wait();
                    end_bar.wait();
                    let elapsed = t0.elapsed().as_nanos() as u64;
                    let sink: i64 = slots.iter().map(|s| s.hits.load(Ordering::Relaxed)).sum();
                    black_box(sink);
                    times_ns.push(elapsed);
                }

                stop.store(true, Ordering::Relaxed);
                start_bar.wait();
                for h in handles {
                    h.join().unwrap();
                }

                emit_result(&bname, "multithreaded", 400_000, 1, &times_ns, &cs);
            }
        }
    }

    // Workload B: Parallel Buffer Batch (64 interleaved complex geometries across 1, 4, 8 threads)
    {
        let mt_buf_wkbs_arc = Arc::new(mt_buf_wkbs);
        let n_items = mt_buf_wkbs_arc.len();

        for n_threads in [1usize, 4, 8] {
            let bname = format!("mt_buffer_batch_{n_threads}t");
            if !cfg.filter.is_empty() && !bname.contains(&cfg.filter) {
                continue;
            }
            if n_threads == 1 {
                let buf_geoms: Vec<Geometry> =
                    mt_buf_wkbs_arc.iter().map(|w| parse_wkb(w)).collect();
                run_bench(
                    &cfg,
                    &bname,
                    "multithreaded",
                    n_items as u64,
                    1,
                    15,
                    || {
                        for g in &buf_geoms {
                            let r = buffer(g, 2.0, 8).unwrap();
                            black_box(&r);
                        }
                    },
                    || {
                        let mut total_coords: i64 = 0;
                        let mut total_area: f64 = 0.0;
                        for g in &buf_geoms {
                            let r = buffer(g, 2.0, 8).unwrap();
                            total_coords += r.num_points() as i64;
                            total_area += r.area();
                        }
                        Checksum {
                            i64: total_coords,
                            u64: 0,
                            f64: total_area,
                            meta: "64_geoms_1t".to_owned(),
                        }
                    },
                );
            } else {
                let warmup = cfg.warmup_override.unwrap_or(if cfg.smoke { 1 } else { 3 });
                let samples = cfg
                    .samples_override
                    .unwrap_or(if cfg.smoke { 2 } else { 15 });

                let stop = Arc::new(AtomicBool::new(false));
                let collect_verify = Arc::new(AtomicBool::new(false));
                let next_idx = Arc::new(AtomicUsize::new(0));
                let start_bar = Arc::new(Barrier::new(n_threads + 1));
                let end_bar = Arc::new(Barrier::new(n_threads + 1));
                let item_results: Arc<Mutex<Vec<(i64, f64)>>> =
                    Arc::new(Mutex::new(vec![(0, 0.0); n_items]));

                let mut handles = Vec::with_capacity(n_threads);
                for _ in 0..n_threads {
                    let stop = Arc::clone(&stop);
                    let collect_verify = Arc::clone(&collect_verify);
                    let next_idx = Arc::clone(&next_idx);
                    let start_bar = Arc::clone(&start_bar);
                    let end_bar = Arc::clone(&end_bar);
                    let item_results = Arc::clone(&item_results);
                    let wkbs = Arc::clone(&mt_buf_wkbs_arc);
                    handles.push(thread::spawn(move || {
                        let local_geoms: Vec<Geometry> =
                            wkbs.iter().map(|w| parse_wkb(w)).collect();
                        loop {
                            start_bar.wait();
                            if stop.load(Ordering::Relaxed) {
                                break;
                            }
                            let verify = collect_verify.load(Ordering::Relaxed);
                            loop {
                                let idx = next_idx.fetch_add(1, Ordering::Relaxed);
                                if idx >= n_items {
                                    break;
                                }
                                let r = buffer(&local_geoms[idx], 2.0, 8).unwrap();
                                if verify {
                                    let coords = r.num_points() as i64;
                                    let area = r.area();
                                    item_results.lock().unwrap()[idx] = (coords, area);
                                } else {
                                    black_box(&r);
                                }
                            }
                            end_bar.wait();
                        }
                    }));
                }

                // Deterministic index-ordered verification pass
                collect_verify.store(true, Ordering::Relaxed);
                next_idx.store(0, Ordering::Relaxed);
                start_bar.wait();
                end_bar.wait();
                let (total_coords, total_area) = {
                    let guard = item_results.lock().unwrap();
                    let mut c = 0i64;
                    let mut a = 0.0f64;
                    for &(ic, ia) in guard.iter() {
                        c += ic;
                        a += ia;
                    }
                    (c, a)
                };
                let cs = Checksum {
                    i64: total_coords,
                    u64: 0,
                    f64: total_area,
                    meta: format!("64_geoms_{n_threads}t"),
                };

                collect_verify.store(false, Ordering::Relaxed);
                for _ in 0..warmup {
                    next_idx.store(0, Ordering::Relaxed);
                    start_bar.wait();
                    end_bar.wait();
                }

                let mut times_ns = Vec::with_capacity(samples);
                for _ in 0..samples {
                    next_idx.store(0, Ordering::Relaxed);
                    let t0 = Instant::now();
                    start_bar.wait();
                    end_bar.wait();
                    times_ns.push(t0.elapsed().as_nanos() as u64);
                }

                stop.store(true, Ordering::Relaxed);
                start_bar.wait();
                for h in handles {
                    h.join().unwrap();
                }

                emit_result(&bname, "multithreaded", n_items as u64, 1, &times_ns, &cs);
            }
        }
    }
}
