# geos-rs

[![Crates.io](https://img.shields.io/crates/v/geos-rs.svg)](https://crates.io/crates/geos-rs)
[![docs.rs](https://docs.rs/geos-rs/badge.svg)](https://docs.rs/geos-rs)
[![CI](https://github.com/jafreck/geos-rs/actions/workflows/ci.yml/badge.svg)](https://github.com/jafreck/geos-rs/actions/workflows/ci.yml)
[![Release](https://github.com/jafreck/geos-rs/actions/workflows/release.yml/badge.svg)](https://github.com/jafreck/geos-rs/actions/workflows/release.yml)
[![MSRV 1.75+](https://img.shields.io/badge/rustc-1.75+-orange.svg)](Cargo.toml)
[![License: LGPL-2.1-only](https://img.shields.io/badge/license-LGPL--2.1--only-blue.svg)](LICENSE)

A zero-dependency, 100% safe-Rust (`#![forbid(unsafe_code)]`), `wasm32`-compatible port of **GEOS 3.15.1** (C API 1.21.2 / JTS 1.20.0).

Migrated autonomously from upstream C++ GEOS 3.15.1 using [Rewrite Almost Anything (RAA)](https://github.com/jafreck/RewriteAlmostAnything) and verified against a 19-suite, 12,305-check differential oracle compiled directly from pinned C++ GEOS 3.15.1.

## Highlights

- **100% safe Rust:** `#![forbid(unsafe_code)]` enforced across the entire crate — zero `unsafe` blocks, zero raw pointers, zero FFI/C bindings.
- **Zero external dependencies:** Pure Rust `std` only (`Cargo.toml` has no third-party dependencies).
- **`wasm32`-ready:** Free of `std::fs`, `std::process`, `std::net`, and `std::env`.
- **Thread-safe & deterministic:** Zero shared mutable global state; multi-threaded runs produce byte-identical output to single-threaded execution.
- **Full GEOS 3.15.1 surface:**
  - All 13 geometry types (`Point`, `LineString`, `LinearRing`, `Polygon`, `MultiPoint`, `MultiLineString`, `MultiPolygon`, `GeometryCollection`, `CircularString`, `CompoundCurve`, `CurvePolygon`, `MultiCurve`, `MultiSurface`) across `2D`/`Z`/`M`/`ZM` and `EMPTY`
  - WKT (ISO / Old3D, rounding, trimming, `fixStructure`), WKB / HEXWKB (NDR/XDR, ISO/Extended, SRID, quiet-NaN `POINT EMPTY`), and GeoJSON (`Feature` / `FeatureCollection`, indentation) with nesting-depth and OOM guards
  - 106-bit `DoubleDouble` exact geometric predicates
  - `RelateNG` (all 4 `BoundaryNodeRule`s) and `PreparedGeometry`
  - `OverlayNG` (floating, single, and fixed precision, snap-rounding, cascaded union, grid subdivision, rectangle clipping)
  - `BufferOp`, `OffsetCurve`, single-sided buffers, `CurveToLine`, and `LineToCurve`
  - `Distance`, `IndexedFacetDistance`, `NearestPoints`, discrete Hausdorff & Fréchet distances, linear referencing
  - `IsValid` / `IsSimple` diagnostics, `MakeValid` (linework & structure), simplification (Douglas-Peucker, topology-preserving, polygon hull, Visvalingam-Whyatt coverage)
  - Hulls (convex & concave), minimum rotated rectangle, minimum bounding circle, minimum width, maximum inscribed circle, largest empty circle, minimum clearance, Hilbert/Morton codes, minimum spanning tree
  - Delaunay triangulation, constrained Delaunay triangulation, and Voronoi diagrams
  - Polygonal coverage operations (`IsValid`, `Union`, `SimplifyVW`, `Edges`, `Clean`), clustering (`DBSCAN`, geometry/envelope intersects & distance), and `STRtree` spatial indexing

## Quickstart

Add `geos-rs` to your `Cargo.toml`:

```sh
cargo add geos-rs
```

```rust
use geos_rs::{geom_from_wkt, GeometryExt};

fn main() -> geos_rs::GeosResult<()> {
    let a = geom_from_wkt("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))")?;
    let b = geom_from_wkt("POLYGON ((5 5, 15 5, 15 15, 5 15, 5 5))")?;

    let intersection = a.intersection(&b)?;
    let buffered = intersection.buffer(1.0, 8)?;
    let prepared = a.prepare()?;

    assert!(prepared.intersects(&b)?);
    assert!((intersection.area() - 25.0).abs() < 1e-12);
    println!("{}", buffered.to_wkt());
    Ok(())
}
```

`geos-rs` exports the full safe-Rust facade and `GeometryExt` trait directly at the crate root, alongside clean internal subsystem modules (`geos_rs::core`, `geos_rs::geom`, `geos_rs::io`, `geos_rs::overlay`, etc.) and `geos_rs::api`.

### Versioning

`geos-rs` uses independent crate SemVer (`0.x.y` -> `1.0.0`, exposed via `geos_rs::crate_version()`) decoupled from upstream GEOS's version numbers so Rust performance improvements, bug fixes, and API changes can ship without colliding with upstream GEOS releases. `geos_rs::geos_version()` continues to report the targeted upstream GEOS specification (`3.15.1-CAPI-1.21.2`).

## Module Architecture

Mirroring upstream GEOS's namespace layout, `geos-rs` ships as a single library crate organized into focused subsystem modules (with `crates/geos-oracle-runner` kept as an internal `publish = false` verification binary):

| Module | Purpose |
| --- | --- |
| `core` | Constants, errors, 106-bit `DoubleDouble` math, coordinates, envelopes, precision models, exact predicates |
| `geom` | All 13 geometry types (2D/Z/M/ZM/EMPTY), coordinate sequences, factories, curve primitives |
| `index` | `STRtree`, quadtree, monotone chains, bintree, interval/sweepline spatial indexes |
| `io` | WKT, WKB/HEXWKB, and GeoJSON readers/writers with nesting and allocation guards |
| `planargraph` | Arena-backed planar graph primitives |
| `linearref` | Length- and location-indexed linear referencing and substring extraction |
| `algorithm` | Orientation, intersections, centroids, interior points, convex/concave hulls, diameters, MIC/LEC, Hausdorff/Fréchet, distance |
| `noding` | MCIndex, snap-rounding, and sweep-line segment noding |
| `relate` | `RelateNG`, boundary node rules, DE-9IM evaluation, and `PreparedGeometry` |
| `valid` | `IsValidOp`, `IsSimpleOp`, and `MakeValid` (linework and structure modes) |
| `polygonize` | Polygonizer, dangles, cut edges, invalid rings, and `buildArea` |
| `simplify` | Douglas-Peucker, topology-preserving, and polygon hull simplification |
| `triangulate` | Incremental Delaunay, constrained Delaunay (CDT), and Voronoi diagrams |
| `overlay` | `OverlayNG`, precision/grid overlay, cascaded union, snapping, rectangle clipping |
| `buffer` | `BufferOp`, `OffsetCurve`, single-sided buffers, and curve/line conversions |
| `ops` | Coverage validation/union/cleaning/simplification, DBSCAN & geometry clustering, line merge/dissolve, shared paths |
| `api` | High-level safe-Rust C-API 1.21.2 facade modules (also re-exported at the crate root alongside `GeometryExt`) |

## Migration Provenance ([RAA](https://github.com/jafreck/RewriteAlmostAnything))

This repository was generated end-to-end by **[Rewrite Almost Anything (RAA)](https://github.com/jafreck/RewriteAlmostAnything)** using the GEOS migration configuration (`examples/geos/migration.config.json`), then consolidated from its 17 modular migration units into a single publishable `geos-rs` crate.

### Migration Statistics

| Metric | Value |
| --- | --- |
| Upstream reference | [libgeos/geos](https://github.com/libgeos/geos) `3.15.1` (`355bdf141fbe22ba87d80c8324fc23213bfe7bcd`) |
| C++ source scope | 974 files (452 `.cpp`, 522 `.h`), 173,233 lines |
| Generated Rust codebase | ~190k lines across 298 `.rs` files (`0` `unsafe`, `0` external deps) |
| Migration plan & execution | 18 units, 70 tasks, 22 Git checkpoints |
| Agent calls | 108 calls (1 finalization repair to pass all 19 differential suites) |
| End-to-end duration | 8h 37m 54s |
| Rust unit tests | 993 passed (953 library + 40 runner) |
| Differential oracle | **19/19 suites passed (12,305/12,305 checks)** |

### Differential Oracle Results (`--release`)

Every check was verified against a two-run deterministic baseline captured from C++ GEOS 3.15.1 compiled with `-O2 -ffp-contract=off`:

| Suite | Checks | Runtime |
| --- | ---: | ---: |
| `xml-general-overlay` | 1,008 | 52 ms |
| `xml-general-predicates` | 1,516 | 41 ms |
| `xml-general-buffer-construct` | 1,082 | 17 ms |
| `xml-validate-relate` | 5,326 | 130 ms |
| `xml-issue-regressions` | 42 | 89 ms |
| `xml-misc` | 478 | 817 ms |
| `xml-robust` | 2,075 | 1,884 ms |
| `capi-io-dimensions` | 52 | 3 ms |
| `capi-predicates-prepared` | 27 | 4 ms |
| `capi-overlay-precision-grid` | 24 | 4 ms |
| `capi-buffer-curves-distance` | 29 | 4 ms |
| `capi-valid-simplify-hulls-construct` | 28 | 4 ms |
| `capi-triangulate-coverage-cluster-index` | 27 | 4 ms |
| `capi-zm-preservation` | 37 | 3 ms |
| `capi-curved-geometries` | 49 | 3 ms |
| `capi-edge-cases-and-errors` | 78 | 9 ms |
| `scaling-and-stress` | 18 | 52 ms |
| `robust-dd-and-adversarial` | 29 | 3 ms |
| `concurrency-and-determinism` (4t x2 + 1t) | 380 | 24 ms |
| **Total** | **12,305** | **~3.1 s** |

## Performance Benchmarks

Native in-process benchmarks ([`benchmarks/`](benchmarks/README.md), standalone `cpp-bench` and safe-Rust `geos-rs-bench` binaries driven by a shared `workloads.tsv` spec) compare `geos-rs` (`#![forbid(unsafe_code)]`, zero deps) directly against pinned C++ GEOS 3.15.1 (`libgeos` native C++ API) across **47 workloads in 11 categories** and **4 symmetric interleaved rounds** (20 pooled samples/workload) on an Apple M2 Max (12 cores, 64 GiB RAM, macOS arm64, `rustc 1.100.1`, `Apple clang 21.0.0`) under two build profiles:

- **`default`:** Cargo `--release` (`opt-level=3`, `lto=false`, `codegen-units=16`) vs upstream CMake Release (`-O3 -DNDEBUG`, shared `libgeos`, upstream `-ffp-contract=off`).
- **`max`:** Cargo `--profile max` (`opt-level=3`, `lto="fat"`, `codegen-units=1`, `panic="abort"`, `-C target-cpu=native`) vs static C++ GEOS (`-DBUILD_SHARED_LIBS=OFF`, `-O3 -DNDEBUG -flto -mcpu=native`, upstream `-ffp-contract=off`).

All **47/47 parity checks pass** in both profiles (exact integer, WKB/WKT FNV-1a, DE-9IM, and mixed validity bitmask parity; max `f64` relative error `3.33e-15`).

**Scope Breakdown (Geometric Mean, `Rust / C++`; `< 1.00×` = Rust faster):**

| Scope | Workloads | `default` (`Rust / C++`) | `max` (`Rust / C++`) |
| --- | ---: | ---: | ---: |
| **Core Computational Geometry (single-threaded)** | 33 | `0.83×` (**1.20× faster**) | `0.85×` (**1.18× faster**) |
| I/O (WKT/WKB parse & write) | 8 | `0.49×` (**2.03× faster**) | `0.54×` (**1.85× faster**) |
| Multithreaded (1/4/8T) | 6 | `0.85×` (**1.18× faster**) | `0.86×` (**1.16× faster**) |
| **All Workloads Combined** | **47** | **`0.76×` (1.31× faster)** | **`0.79×` (1.27× faster)** |

**Category Breakdown (`max` and `default` profiles, Rust vs C++ `libgeos`; Rust wins all 11/11 categories in both profiles):**

| Category | Workloads | `max` (`Rust / C++`) | `default` (`Rust / C++`) | Highlights (`max` profile) |
| --- | ---: | ---: | ---: | --- |
| I/O | 8 | `0.54×` (**1.85× faster**) | `0.49×` | WKB write **5.54–6.25× faster** (`0.039` vs `0.245 ms`), WKT parse **1.46–1.50× faster**, WKT write **1.11–1.13× faster** (`1.076` vs `1.197 ms`) |
| Predicates | 8 | `0.85×` (**1.17× faster**) | `0.84×` | Prepared poly-poly batch **1.76× faster**, `contains_xy` **1.25× faster**, prepared `contains`/`intersects` **1.18–1.20× faster**, unprepared **1.13–1.14× faster**; prepare build `1.18× slower` |
| OverlayNG | 4 | `0.93×` (**1.08× faster**) | `0.95×` | Wins all 4/4: `clip_by_rect` **1.10× faster**, `unary_union` **1.09× faster** (`8.76` vs `9.57 ms`), `difference` **1.08× faster**, `intersection` **1.05× faster** |
| Buffer (`BufferOp`) | 3 | `0.83×` (**1.21× faster**) | `0.77×` | Dense linestring **1.13× faster** (`2.08` vs `2.36 ms`), poly pos/neg **1.24–1.25× faster** (`0.343` vs `0.427 ms`) |
| Distance | 3 | `0.88×` (**1.14× faster**) | `0.91×` | Hausdorff **1.39× faster** (`7.13` vs `9.88 ms`), `distance` **1.22× faster** (`0.161` vs `0.197 ms`); `distance_indexed` `1.16× slower` (`0.040` vs `0.035 ms`) |
| Simplify | 2 | `0.91×` (**1.10× faster**) | `0.89×` | Douglas-Peucker **1.34× faster** (`0.307` vs `0.412 ms`); topology-preserving `1.11× slower` |
| Construction | 3 | `0.83×` (**1.21× faster**) | `0.78×` | `polygonize` (400 faces) **1.49× faster** (`0.477` vs `0.711 ms`), `convex_hull` **1.11× faster**, `concave_hull` **1.06× faster** |
| Triangulation | 4 | `0.78×` (**1.28× faster**) | `0.74×` | Delaunay 2k/10k **1.20–1.21× faster**, Voronoi 2k/10k **1.30–1.42× faster** |
| Spatial Index (`STRtree`) | 3 | `0.80×` (**1.25× faster**) | `0.80×` | 50k build **1.56× faster** (`3.46` vs `5.41 ms`), 10k nearest-neighbor **1.46× faster** (`12.37` vs `18.07 ms`); 50k range join `1.16× slower` |
| Validation | 3 | `0.87×` (**1.15× faster**) | `0.86×` | Mixed 50/50 valid-invalid batch **1.24× faster**, `make_valid` **1.21× faster** (`384.3` vs `464.8 ms`), complex valid poly **1.02× faster** (`0.98×`) |
| Multithreaded (1/4/8T) | 6 | `0.86×` (**1.16× faster**) | `0.85×` | Prepared contains **1.17–1.19× faster** across 1/4/8T (`5.85×` scaling @ 8T); buffer batch **1.13–1.14× faster** across 1/4/8T (`5.54×` scaling @ 8T) |

Reproduce locally:

```sh
python3 benchmarks/run.py --smoke                 # fast parity verification
python3 benchmarks/run.py                         # full 4-round suite (default release)
python3 benchmarks/run.py --profile max           # full 4-round suite (static LTO + native CPU)
```

## Development

```sh
cargo fmt --all --check
cargo clippy --workspace --all-targets --all-features --locked -- -D warnings -F unsafe_code
cargo test --workspace --all-features --locked
cargo check -p geos-rs --target wasm32-unknown-unknown --locked
cargo package -p geos-rs --locked
```

## License

Licensed under the **GNU Lesser General Public License v2.1 only** (`LGPL-2.1-only`), matching upstream GEOS. See [LICENSE](LICENSE) for the full text.
