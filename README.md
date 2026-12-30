# geos-rs

[![CI](https://github.com/jafreck/geos-rs/actions/workflows/ci.yml/badge.svg)](https://github.com/jafreck/geos-rs/actions/workflows/ci.yml)
[![Release](https://github.com/jafreck/geos-rs/actions/workflows/release.yml/badge.svg)](https://github.com/jafreck/geos-rs/actions/workflows/release.yml)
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
| Rust unit tests | 991 passed (951 library + 40 runner) |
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

A single unified native harness ([`benchmarks/`](benchmarks/README.md), `geos-bench --engine cpp|rust`) compares `geos-rs` (`#![forbid(unsafe_code)]`, zero deps) directly against pinned C++ GEOS 3.15.1 (`libgeos` native C++ API) across **47 workloads in 11 categories** and **4 symmetric interleaved rounds** (20 pooled samples/workload) on an Apple M2 Max (12 cores, 64 GiB RAM, macOS arm64, `rustc 1.100.1`, `Apple clang 21.0.0`) under two build profiles:

- **`default`:** Cargo `--release` (`opt-level=3`, `lto=false`, `codegen-units=16`) vs upstream CMake Release (`-O3 -DNDEBUG`, shared `libgeos`, upstream `-ffp-contract=off`).
- **`max`:** Cargo `--profile max` (`opt-level=3`, `lto="fat"`, `codegen-units=1`, `panic="abort"`, `-C target-cpu=native`) vs static C++ GEOS (`-DBUILD_SHARED_LIBS=OFF`, `-O3 -DNDEBUG -flto -mcpu=native`, upstream `-ffp-contract=off`).

All **47/47 parity checks pass** in both profiles (exact integer, WKB/WKT FNV-1a, DE-9IM, and mixed validity bitmask parity; max `f64` relative error `0.00e+00` to 15 significant digits).

**Scope Breakdown (Geometric Mean, `Rust / C++`; `< 1.00×` = Rust faster):**

| Scope | Workloads | `default` (`Rust / C++`) | `max` (`Rust / C++`) |
| --- | ---: | ---: | ---: |
| **Core Computational Geometry (single-threaded)** | 33 | `0.95×` (**1.05× faster**) | `0.98×` (**1.02× faster**) |
| I/O (WKT/WKB parse & write) | 8 | `0.69×` (**1.45× faster**) | `0.75×` (**1.33× faster**) |
| Multithreaded (1/4/8T) | 6 | `1.02×` (`1.02× slower`) | `1.07×` (`1.07× slower`) |
| **All Workloads Combined** | **47** | **`0.91×` (1.10× faster)** | **`0.95×` (1.05× faster)** |

**Category Breakdown (`max` and `default` profiles, Rust vs C++ `libgeos`):**

| Category | Workloads | `max` (`Rust / C++`) | `default` (`Rust / C++`) | Highlights (`max` profile) |
| --- | ---: | ---: | ---: | --- |
| I/O | 8 | `0.75×` (**1.33× faster**) | `0.69×` | WKB write **5.44–6.15× faster** (`0.040` vs `0.244 ms`), WKT/WKB parse **1.10–1.54× faster**; WKT write **3.16–3.40× slower** (`4.13` vs `1.21 ms`) |
| Predicates | 8 | `1.03×` (`1.03× slower`) | `0.99×` | Prepared poly-poly batch **1.59× faster**, unprepared **1.15× faster**, DE-9IM **1.03× faster**; prepared point-in-poly `1.09–1.16× slower`; prepare build `1.92× slower` |
| OverlayNG | 4 | `1.03×` (`1.03× slower`) | `1.04×` | `unary_union` **1.04× faster** (`9.16` vs `9.56 ms`), `clip_by_rect` **1.06× faster**; `intersection` & `difference` `1.10–1.14× slower` |
| Buffer (`BufferOp`) | 3 | `0.97×` (**1.03× faster**) | `0.88×` | Dense linestring (`0.98×`) and poly pos (`1.00×`) at parity; poly neg **1.07× faster** (`0.395` vs `0.424 ms`) |
| Distance | 3 | `1.39×` (`1.39× slower`) | `1.47×` | `distance` `1.18× slower`, `distance_indexed` `1.82× slower` (`0.063` vs `0.035 ms`), Hausdorff `1.25× slower` |
| Simplify | 2 | `0.93×` (**1.07× faster**) | `0.90×` | Douglas-Peucker **1.28× faster** (`0.321` vs `0.411 ms`); topology-preserving `1.11× slower` |
| Construction | 3 | `0.85×` (**1.17× faster**) | `0.79×` | `polygonize` (400 faces) **1.44× faster** (`0.491` vs `0.705 ms`), `convex_hull` **1.07× faster**, `concave_hull` **1.06× faster** |
| Triangulation | 4 | `0.78×` (**1.29× faster**) | `0.73×` | Delaunay 2k/10k **1.20–1.22× faster**, Voronoi 2k/10k **1.31–1.45× faster** |
| Spatial Index (`STRtree`) | 3 | `1.04×` (`1.04× slower`) | `1.02×` | 50k build **1.24× faster** (`4.42` vs `5.50 ms`), 50k range join `1.06× slower`, 10k nearest-neighbor `1.32× slower` |
| Validation | 3 | `0.89×` (**1.12× faster**) | `0.89×` | Complex valid poly **1.05× faster** (`0.522` vs `0.548 ms`), mixed 50/50 valid-invalid batch **1.21× faster**, `make_valid` **1.11× faster** (`417` vs `464 ms`) |
| Multithreaded (1/4/8T) | 6 | `1.07×` (`1.07× slower`) | `1.02×` | Buffer batch **1.00–1.04× faster** (`5.13×` @ 8T); prepared contains `1.16–1.19× slower` (`6.12×` @ 8T) |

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
