# geos-rs 0.2.0 vs C++ GEOS 3.15.1 Performance Benchmark Report (full)

## Environment

- **timestamp_utc**: `2026-12-31T01:24:38.819157+00:00`
- **os**: `Darwin 25.6.0 (arm64)`
- **cpu**: `Apple M2 Max`
- **logical_cpus**: `12`
- **rustc**: `rustc 1.100.1 (20ddd0171 2026-11-25)`
- **geos_cpp_version**: `3.15.1 (C++ native API)`
- **geos_cpp_git_sha**: `355bdf141fbe22ba87d80c8324fc23213bfe7bcd`
- **geos_rs_crate_version**: `0.2.0` (`3.15.1-CAPI-1.21.2`)
- **fixtures**: `verified 24 fixtures (generator SHA-256 + sizes OK)`
- **interleaved_rounds**: `4` (20 pooled samples per workload)
- **cxx**: `Apple clang version 21.0.0 (clang-2100.4.1.1)`
- **cpp_build_cmd**: `clang++ -std=c++17 -O3 -DNDEBUG -ffp-contract=off -pthread -flto -mcpu=native -Ibenchmarks/.baseline/geos-build/include -Ibenchmarks/.baseline/geos/include benchmarks/cpp_bench.cpp benchmarks/.baseline/geos-build/lib/libgeos.a -o benchmarks/build/cpp-bench`
- **rust_build_cmd**: `RUSTFLAGS='-C target-cpu=native' cargo build --release -p geos-rs-bench --locked --config profile.release.lto="fat" --config profile.release.codegen-units=1 --config profile.release.panic="abort"`

## Parity (`cpp == rust`): **ALL PASS** (max `f64` rel err: `3.33e-15`)

## Headline Summary (Geometric Mean of Median Ratios; `< 1.00x` = Rust Faster)

| Scope | Workloads | Rust / C++ |
| --- | ---: | --- |
| **Core Computational Geometry (single-threaded)** | 33 | 1.19x faster (0.84x) |
| I/O (WKT/WKB parse & write) | 8 | 1.86x faster (0.54x) |
| Multithreaded (1T / 4T / 8T) | 6 | 1.23x faster (0.81x) |
| **All Workloads Combined** | **47** | **1.29x faster (0.77x)** |

## Category Geometric Mean

| Category | Workloads | Rust / C++ |
| --- | ---: | --- |
| io | 8 | 1.86x faster (0.54x) |
| triangulation | 4 | 1.33x faster (0.75x) |
| spatial_index | 3 | 1.28x faster (0.78x) |
| multithreaded | 6 | 1.23x faster (0.81x) |
| construction | 3 | 1.22x faster (0.82x) |
| buffer | 3 | 1.21x faster (0.83x) |
| predicates | 8 | 1.18x faster (0.85x) |
| validation | 3 | 1.16x faster (0.86x) |
| distance | 3 | 1.14x faster (0.88x) |
| simplify | 2 | 1.14x faster (0.87x) |
| overlay | 4 | 1.08x faster (0.92x) |

## Per-Benchmark Results (Median / IQR / p95 in ms)

| Category | Benchmark | C++ med / IQR / p95 | Rust med / IQR / p95 | Rust / C++ [95% CI] | Parity |
| --- | --- | ---: | ---: | --- | --- |
| io | `io_wkt_parse_dense_poly` | 1.241 / 0.0610 / 3.321 | 0.8069 / 0.0355 / 3.611 | 0.65x [0.64-0.67] | PASS |
| io | `io_wkt_write_dense_poly` | 1.244 / 0.0301 / 1.874 | 1.100 / 0.0869 / 4.018 | 0.88x [0.87-0.92] | PASS |
| io | `io_wkb_parse_dense_poly` | 0.0819 / 0.0047 / 0.0939 | 0.0748 / 0.0046 / 0.0913 | 0.91x [0.88-0.93] | PASS |
| io | `io_wkb_write_dense_poly` | 0.2544 / 0.0180 / 0.3857 | 0.0390 / 0.0034 / 0.0729 | 0.15x [0.15-0.16] | PASS |
| io | `io_wkt_parse_collection` | 1.103 / 0.0830 / 1.673 | 0.7626 / 0.0345 / 2.990 | 0.69x [0.66-0.72] | PASS |
| io | `io_wkt_write_collection` | 1.006 / 0.0490 / 1.361 | 0.8986 / 0.0182 / 1.019 | 0.89x [0.87-0.92] | PASS |
| io | `io_wkb_parse_collection` | 0.1284 / 0.0310 / 0.2947 | 0.0999 / 0.0095 / 0.1512 | 0.78x [0.74-0.83] | PASS |
| io | `io_wkb_write_collection` | 0.2144 / 0.0095 / 0.2277 | 0.0392 / 0.0028 / 0.0474 | 0.18x [0.18-0.19] | PASS |
| predicates | `pred_prepared_build_dense` | 0.4134 / 0.0541 / 0.4953 | 0.5000 / 0.0400 / 0.7140 | 1.21x [1.12-1.27] | PASS |
| predicates | `pred_prepared_intersects_100k` | 20.42 / 1.530 / 21.93 | 17.94 / 2.136 / 25.80 | 0.88x [0.81-0.93] | PASS |
| predicates | `pred_prepared_contains_100k` | 21.13 / 1.166 / 22.32 | 16.64 / 1.121 / 19.27 | 0.79x [0.77-0.82] | PASS |
| predicates | `pred_prepared_contains_xy_100k` | 20.84 / 0.3555 / 22.62 | 15.91 / 0.4573 / 16.92 | 0.76x [0.76-0.78] | PASS |
| predicates | `pred_unprepared_intersects_500` | 10.69 / 0.2804 / 11.75 | 9.161 / 0.3440 / 9.674 | 0.86x [0.84-0.87] | PASS |
| predicates | `pred_unprepared_contains_500` | 10.58 / 0.1368 / 10.79 | 9.201 / 0.3324 / 9.524 | 0.87x [0.86-0.89] | PASS |
| predicates | `pred_relate_poly_poly` | 0.3597 / 0.0141 / 0.3863 | 0.3270 / 0.0107 / 0.3551 | 0.91x [0.89-0.94] | PASS |
| predicates | `pred_prepared_poly_intersects_batch` | 0.2048 / 0.0043 / 0.2284 | 0.1266 / 0.0050 / 0.1334 | 0.62x [0.61-0.63] | PASS |
| overlay | `overlay_intersection` | 1.003 / 0.0313 / 1.137 | 0.9321 / 0.0446 / 1.021 | 0.93x [0.92-0.96] | PASS |
| overlay | `overlay_difference` | 0.9283 / 0.0516 / 0.9865 | 0.8522 / 0.1116 / 1.119 | 0.92x [0.89-1.01] | PASS |
| overlay | `overlay_unary_union` | 10.15 / 0.1597 / 10.53 | 9.425 / 0.8530 / 12.55 | 0.93x [0.91-0.97] | PASS |
| overlay | `overlay_clip_by_rect` | 0.0569 / 0.0023 / 0.0617 | 0.0519 / 0.0044 / 0.0564 | 0.91x [0.88-0.95] | PASS |
| buffer | `buffer_linestring_pos` | 2.507 / 0.0731 / 2.659 | 2.201 / 0.1674 / 2.790 | 0.88x [0.84-0.90] | PASS |
| buffer | `buffer_polygon_pos` | 0.4518 / 0.0088 / 0.5365 | 0.3624 / 0.0126 / 0.3839 | 0.80x [0.79-0.81] | PASS |
| buffer | `buffer_polygon_neg` | 0.4448 / 0.0141 / 0.4841 | 0.3579 / 0.0135 / 0.4010 | 0.80x [0.78-0.82] | PASS |
| distance | `dist_polygon_pair` | 0.2046 / 0.0052 / 0.2073 | 0.1684 / 0.0078 / 0.1837 | 0.82x [0.80-0.84] | PASS |
| distance | `dist_indexed_polygon_pair` | 0.0364 / 0.0018 / 0.0394 | 0.0416 / 0.0020 / 0.0441 | 1.14x [1.12-1.18] | PASS |
| distance | `dist_hausdorff_linestrings` | 10.33 / 0.1780 / 10.70 | 7.390 / 0.3774 / 7.859 | 0.72x [0.70-0.73] | PASS |
| simplify | `simplify_dp_dense_poly` | 0.4409 / 0.0178 / 0.4584 | 0.3126 / 0.0058 / 0.3471 | 0.71x [0.69-0.72] | PASS |
| simplify | `simplify_tp_dense_poly` | 5.820 / 0.3020 / 6.735 | 6.272 / 0.6054 / 7.028 | 1.08x [1.05-1.15] | PASS |
| construction | `hull_convex_10k` | 0.3444 / 0.0093 / 0.3626 | 0.3083 / 0.0131 / 0.4788 | 0.90x [0.87-0.91] | PASS |
| construction | `hull_concave_2k` | 1.929 / 0.0536 / 2.179 | 1.816 / 0.0702 / 2.030 | 0.94x [0.92-0.96] | PASS |
| construction | `construct_polygonize_grid` | 0.7562 / 0.0537 / 0.8426 | 0.4902 / 0.0111 / 0.5033 | 0.65x [0.63-0.67] | PASS |
| triangulation | `tri_delaunay_2k` | 1.790 / 0.1810 / 2.005 | 1.449 / 0.0434 / 1.556 | 0.81x [0.75-0.83] | PASS |
| triangulation | `tri_delaunay_10k` | 10.99 / 0.9568 / 12.39 | 8.759 / 1.765 / 12.13 | 0.80x [0.73-0.90] | PASS |
| triangulation | `tri_voronoi_2k` | 2.903 / 0.1962 / 3.391 | 1.981 / 0.1073 / 2.122 | 0.68x [0.65-0.71] | PASS |
| triangulation | `tri_voronoi_10k` | 15.47 / 3.451 / 18.82 | 11.28 / 0.8685 / 11.95 | 0.73x [0.64-0.78] | PASS |
| spatial_index | `strtree_build_50k` | 5.828 / 0.2409 / 6.122 | 3.677 / 0.1415 / 3.833 | 0.63x [0.62-0.64] | PASS |
| spatial_index | `strtree_query_50k` | 30.46 / 2.605 / 35.13 | 34.65 / 2.768 / 48.57 | 1.14x [1.07-1.21] | PASS |
| spatial_index | `strtree_nearest_10k` | 20.67 / 3.255 / 23.15 | 13.70 / 0.9016 / 15.46 | 0.66x [0.61-0.72] | PASS |
| validation | `valid_is_valid_complex` | 0.5634 / 0.0266 / 0.6193 | 0.5363 / 0.0243 / 0.6023 | 0.95x [0.93-0.98] | PASS |
| validation | `valid_is_valid_mixed_batch` | 0.8008 / 0.0510 / 0.8636 | 0.6643 / 0.1410 / 3.323 | 0.83x [0.78-0.90] | PASS |
| validation | `valid_make_valid_batch` | 500.1 / 27.97 / 689.3 | 401.1 / 12.99 / 422.4 | 0.80x [0.78-0.82] | PASS |
| multithreaded | `mt_prepared_contains_1t` | 82.16 / 3.467 / 95.03 | 70.73 / 1.974 / 73.11 | 0.86x [0.84-0.87] | PASS |
| multithreaded | `mt_prepared_contains_4t` | 22.04 / 8.421 / 87.80 | 17.62 / 0.8368 / 19.33 | 0.80x [0.65-0.83] | PASS |
| multithreaded | `mt_prepared_contains_8t` | 19.57 / 12.04 / 55.27 | 14.31 / 2.631 / 18.54 | 0.73x [0.59-0.92] | PASS |
| multithreaded | `mt_buffer_batch_1t` | 26.20 / 2.692 / 47.39 | 23.07 / 1.133 / 24.02 | 0.88x [0.81-0.90] | PASS |
| multithreaded | `mt_buffer_batch_4t` | 7.865 / 1.395 / 15.55 | 6.975 / 0.5175 / 8.495 | 0.89x [0.80-0.94] | PASS |
| multithreaded | `mt_buffer_batch_8t` | 6.361 / 2.157 / 9.451 | 4.638 / 0.3853 / 5.024 | 0.73x [0.61-0.84] | PASS |

## Multithreaded Scaling (1 vs 4 vs 8 Threads)

| Workload | Threads | C++ (ms / scale) | Rust (ms / scale) | Rust / C++ |
| --- | ---: | ---: | ---: | --- |
| Prepared Contains (400k pts) | 1 | 82.16 (1.00x) | 70.73 (1.00x) | 1.16x faster (0.86x) |
| Prepared Contains (400k pts) | 4 | 22.04 (3.73x) | 17.62 (4.01x) | 1.25x faster (0.80x) |
| Prepared Contains (400k pts) | 8 | 19.57 (4.20x) | 14.31 (4.94x) | 1.37x faster (0.73x) |
| Buffer Batch (64 interleaved geoms) | 1 | 26.20 (1.00x) | 23.07 (1.00x) | 1.14x faster (0.88x) |
| Buffer Batch (64 interleaved geoms) | 4 | 7.865 (3.33x) | 6.975 (3.31x) | 1.13x faster (0.89x) |
| Buffer Batch (64 interleaved geoms) | 8 | 6.361 (4.12x) | 4.638 (4.97x) | 1.37x faster (0.73x) |
