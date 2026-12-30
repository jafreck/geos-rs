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

Native in-process benchmarks ([`benchmarks/`](benchmarks/README.md)) compare `geos-rs` (`--release`, default `lto=false`, `#![forbid(unsafe_code)]`, zero deps) directly against pinned C++ GEOS 3.15.1 (`-O3 -DNDEBUG -ffp-contract=off`, `libgeos_c` 1.21.2) across **34 workloads in 8 categories** on an Apple M2 Max (12 cores, 64 GiB RAM, macOS arm64, `rustc 1.100.1`, `Apple clang 21.0.0`). All **34/34 parity checks pass** (exact integer/hash parity; area relative error `≤ 3.3e-15`).

| Category | Workloads | Category Geomean (`Rust / C++`) | Highlights |
| --- | ---: | ---: | --- |
| I/O | 8 | `0.68×` (**1.46× faster**) | WKB write **5.74–6.75× faster** (`0.038` vs `0.253 ms`), WKB/WKT parse **1.37–1.74× faster**; WKT write **3.04–3.44× slower** (`4.35` vs `1.27 ms`) |
| Predicates | 5 | `0.99×` (**1.01× faster**) | Unprepared **1.15× faster**; `PreparedGeometry` 100k pts `1.06–1.10× slower` (`21.6–22.1` vs `20.1–20.4 ms`) |
| OverlayNG | 3 | `1.05×` (`1.05× slower`) | `unary_union` **1.04× faster** (`9.45` vs `9.86 ms`); `intersection` & `difference` `1.10× slower` |
| Buffer (`BufferOp`) | 3 | `0.85×` (**1.17× faster**) | Dense linestring **1.12× faster**, polygon pos/neg **1.18–1.22× faster** |
| Triangulation | 4 | `0.74×` (**1.35× faster**) | Delaunay 2k/10k **1.26–1.28× faster**, Voronoi 2k/10k **1.37–1.49× faster** |
| Spatial Index (`STRtree`) | 2 | `0.92×` (**1.08× faster**) | 50k build **1.23× faster** (`4.45` vs `5.47 ms`), 50k bulk join `1.05× slower` (`33.0` vs `31.5 ms`) |
| Validation | 3 | `0.55×` (**1.82× faster**) | Complex valid polygon **1.03× faster** (`0.533` vs `0.550 ms`); invalid batch **5.16× faster** (earlier `MCIndexNoder` abort); `make_valid` **1.14× faster** |
| Multithreaded (1/4/8T) | 6 | `1.04×` (`1.04× slower`) | Buffer batch **1.01–1.08× faster** (`5.04×` @ 8T); prepared contains `1.10–1.17× slower` (`5.25×` @ 8T) |
| **Overall** | **34** | **`0.83×` (1.20× faster)** | **Core computational geometry (excluding I/O & invalid early-exit): ~1.05× faster than `-O3` C++** |

Reproduce locally:

```sh
python3 benchmarks/run.py --smoke   # fast parity verification
python3 benchmarks/run.py           # full timed suite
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
