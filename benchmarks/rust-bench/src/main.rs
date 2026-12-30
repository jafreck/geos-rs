use std::env;
use std::fs;
use std::hint::black_box;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Barrier, Mutex};
use std::thread;
use std::time::Instant;

use geos_rs::{
    buffer, create_point_from_xy, create_rectangle, delaunay_triangulation, difference,
    intersection, is_valid, make_valid, prepare, unary_union, voronoi_diagram, ByteOrder,
    Geometry, StrTree, WKBReader, WKBWriter, WKTReader, WKTWriter,
};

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

fn read_boxes_bin(path: &Path) -> Vec<(f64, f64, f64, f64)> {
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
        out.push((minx, miny, maxx, maxy));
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
    WKBReader::new()
        .read(wkb)
        .expect("WKB parse failed")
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
            "--fixtures" => {
                i += 1;
                cfg.fixtures_dir = PathBuf::from(&args[i]);
            }
            "--mode" => {
                i += 1;
                cfg.smoke = args[i] == "smoke";
            }
            "--warmup" => {
                i += 1;
                cfg.warmup_override = Some(args[i].parse().unwrap());
            }
            "--samples" => {
                i += 1;
                cfg.samples_override = Some(args[i].parse().unwrap());
            }
            "--filter" => {
                i += 1;
                cfg.filter = args[i].clone();
            }
            "--version" => {
                println!("{}", geos_rs::geos_version());
                return;
            }
            other => {
                eprintln!("Unknown arg: {other}");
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
    let mt_buf_wkbs = read_wkb_list(&fpath("mt_buffer_batch.wkb_list"));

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
    let invalid_polys: Vec<Geometry> = invalid_wkbs.iter().map(|w| parse_wkb(w)).collect();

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
            21,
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
            21,
            || {
                let s = wkt_w.write(&dense_poly);
                black_box(s.len());
                black_box(s.as_bytes()[0]);
            },
            || {
                let s = wkt_w.write(&dense_poly);
                let back = wkt_r.read(&s).unwrap();
                Checksum {
                    i64: back.num_points() as i64,
                    u64: s.len() as u64,
                    f64: back.area(),
                    meta: "wkt_len_in_u64".to_owned(),
                }
            },
        );

        run_bench(
            &cfg,
            "io_wkb_parse_dense_poly",
            "io",
            1,
            50,
            25,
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
            25,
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
            21,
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
            21,
            || {
                let s = wkt_w.write(&mc_geom);
                black_box(s.len());
                black_box(s.as_bytes()[0]);
            },
            || {
                let s = wkt_w.write(&mc_geom);
                let back = wkt_r.read(&s).unwrap();
                Checksum {
                    i64: back.num_points() as i64,
                    u64: s.len() as u64,
                    f64: back.area(),
                    meta: "wkt_len_in_u64".to_owned(),
                }
            },
        );

        run_bench(
            &cfg,
            "io_wkb_parse_collection",
            "io",
            1,
            50,
            25,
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
            25,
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

        let prep = prepare(&dense_poly).unwrap();
        for pt in pt_geoms_100k.iter().take(4) {
            let _ = prep.intersects(pt).unwrap();
            let _ = prep.contains(pt).unwrap();
        }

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

        run_bench(
            &cfg,
            "pred_prepared_intersects_100k",
            "predicates",
            100_000,
            1,
            21,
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
            21,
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
            21,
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
        19,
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
        19,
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
        17,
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
        19,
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
        19,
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
    // 5. Triangulation Benchmarks
    // =========================================================================
    run_bench(
        &cfg,
        "tri_delaunay_2k",
        "triangulation",
        2000,
        3,
        19,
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
        19,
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
    // 6. Spatial Index (STRtree) Benchmarks
    // =========================================================================
    {
        let item_geoms: Vec<Geometry> = str_items_boxes
            .iter()
            .map(|&(minx, miny, maxx, maxy)| create_rectangle(minx, miny, maxx, maxy))
            .collect();
        let query_geoms: Vec<Geometry> = str_queries_boxes
            .iter()
            .map(|&(minx, miny, maxx, maxy)| create_rectangle(minx, miny, maxx, maxy))
            .collect();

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
            19,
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
            19,
            || {
                let _ = run_str_query();
            },
            run_str_query,
        );
    }

    // =========================================================================
    // 7. Validation Benchmarks
    // =========================================================================
    run_bench(
        &cfg,
        "valid_is_valid_complex",
        "validation",
        1,
        5,
        21,
        || {
            let v = is_valid(&dense_poly).unwrap();
            black_box(v);
        },
        || {
            let v = is_valid(&dense_poly).unwrap();
            Checksum {
                i64: if v { 1 } else { 0 },
                u64: 0,
                f64: 0.0,
                meta: "14k_valid_poly".to_owned(),
            }
        },
    );

    let run_is_valid_batch = || -> Checksum {
        let mut valid_cnt: i64 = 0;
        let mut weighted: u64 = 0;
        for (i, g) in invalid_polys.iter().enumerate() {
            if is_valid(g).unwrap() {
                valid_cnt += 1;
                weighted = weighted.wrapping_add((i as u64) + 1);
            }
        }
        black_box(valid_cnt);
        Checksum {
            i64: valid_cnt,
            u64: weighted,
            f64: 0.0,
            meta: "100_invalid_polys".to_owned(),
        }
    };

    run_bench(
        &cfg,
        "valid_is_valid_invalid_batch",
        "validation",
        invalid_polys.len() as u64,
        5,
        21,
        || {
            let _ = run_is_valid_batch();
        },
        run_is_valid_batch,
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
    // 8. Multithreaded Scaling Benchmarks (1 vs 4 vs 8 threads)
    // =========================================================================
    // Workload A: Prepared Contains on 400k points
    {
        let pt_geoms_400k: Arc<Vec<Geometry>> = Arc::new(
            query_pts_400k
                .iter()
                .map(|&(x, y)| create_point_from_xy(x, y))
                .collect(),
        );
        let dense_poly_wkb_arc = Arc::new(dense_poly_wkb.clone());

        for n_threads in [1usize, 4, 8] {
            let bname = format!("mt_prepared_contains_{n_threads}t");
            if !cfg.filter.is_empty() && !bname.contains(&cfg.filter) {
                continue;
            }
            if n_threads == 1 {
                let prep = prepare(&dense_poly).unwrap();
                for pt in pt_geoms_400k.iter().take(4) {
                    let _ = prep.contains(pt).unwrap();
                }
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
                let samples = cfg.samples_override.unwrap_or(if cfg.smoke { 2 } else { 15 });

                let stop = Arc::new(AtomicBool::new(false));
                let start_bar = Arc::new(Barrier::new(n_threads + 1));
                let end_bar = Arc::new(Barrier::new(n_threads + 1));
                let results: Arc<Mutex<Vec<(i64, u64)>>> =
                    Arc::new(Mutex::new(vec![(0, 0); n_threads]));

                let total = pt_geoms_400k.len();
                let mut handles = Vec::with_capacity(n_threads);
                for tid in 0..n_threads {
                    let stop = Arc::clone(&stop);
                    let start_bar = Arc::clone(&start_bar);
                    let end_bar = Arc::clone(&end_bar);
                    let results = Arc::clone(&results);
                    let pts = Arc::clone(&pt_geoms_400k);
                    let poly_wkb = Arc::clone(&dense_poly_wkb_arc);
                    handles.push(thread::spawn(move || {
                        let tpoly = parse_wkb(&poly_wkb);
                        let tprep = prepare(&tpoly).unwrap();
                        for pt in pts.iter().take(4) {
                            let _ = tprep.contains(pt).unwrap();
                        }
                        let lo = (total * tid) / n_threads;
                        let hi = (total * (tid + 1)) / n_threads;
                        loop {
                            start_bar.wait();
                            if stop.load(Ordering::Relaxed) {
                                break;
                            }
                            let mut hits: i64 = 0;
                            let mut weighted: u64 = 0;
                            for i in lo..hi {
                                if tprep.contains(&pts[i]).unwrap() {
                                    hits += 1;
                                    weighted = weighted.wrapping_add((i as u64) + 1);
                                }
                            }
                            results.lock().unwrap()[tid] = (hits, weighted);
                            end_bar.wait();
                        }
                    }));
                }

                let run_once = || -> Checksum {
                    start_bar.wait();
                    end_bar.wait();
                    let guard = results.lock().unwrap();
                    let mut hits: i64 = 0;
                    let mut weighted: u64 = 0;
                    for &(h, w) in guard.iter() {
                        hits += h;
                        weighted = weighted.wrapping_add(w);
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
                    let guard = results.lock().unwrap();
                    let sink: i64 = guard.iter().map(|&(h, _)| h).sum();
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

    // Workload B: Parallel Buffer Batch (64 complex geometries across 1, 4, 8 threads)
    {
        let buf_geoms: Arc<Vec<Geometry>> =
            Arc::new(mt_buf_wkbs.iter().map(|w| parse_wkb(w)).collect());
        let n_items = buf_geoms.len();

        for n_threads in [1usize, 4, 8] {
            let bname = format!("mt_buffer_batch_{n_threads}t");
            if !cfg.filter.is_empty() && !bname.contains(&cfg.filter) {
                continue;
            }
            if n_threads == 1 {
                run_bench(
                    &cfg,
                    &bname,
                    "multithreaded",
                    n_items as u64,
                    1,
                    15,
                    || {
                        for g in buf_geoms.iter() {
                            let r = buffer(g, 2.0, 8).unwrap();
                            black_box(&r);
                        }
                    },
                    || {
                        let mut total_coords: i64 = 0;
                        let mut total_area: f64 = 0.0;
                        for g in buf_geoms.iter() {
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
                let samples = cfg.samples_override.unwrap_or(if cfg.smoke { 2 } else { 15 });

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
                    let geoms = Arc::clone(&buf_geoms);
                    handles.push(thread::spawn(move || loop {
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
                            let r = buffer(&geoms[idx], 2.0, 8).unwrap();
                            if verify {
                                let coords = r.num_points() as i64;
                                let area = r.area();
                                item_results.lock().unwrap()[idx] = (coords, area);
                            } else {
                                black_box(&r);
                            }
                        }
                        end_bar.wait();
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
