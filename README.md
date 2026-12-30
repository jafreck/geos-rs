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

All **47/47 parity checks pass** in both profiles (exact integer, WKB/WKT FNV-1a, DE-9IM, and mixed validity bitmask parity; max `f64` relative error `0.00e+00` to 15 significant digits).

**Scope Breakdown (Geometric Mean, `Rust / C++`; `< 1.00×` = Rust faster):**

| Scope | Workloads | `default` (`Rust / C++`) | `max` (`Rust / C++`) |
| --- | ---: | ---: | ---: |
| **Core Computational Geometry (single-threaded)** | 33 | `0.81×` (**1.23× faster**) | `0.88×` (**1.13× faster**) |
| I/O (WKT/WKB parse & write) | 8 | `0.49×` (**2.05× faster**) | `0.54×` (**1.84× faster**) |
| Multithreaded (1/4/8T) | 6 | `0.88×` (**1.13× faster**) | `0.93×` (**1.07× faster**) |
| **All Workloads Combined** | **47** | **`0.75×` (1.33× faster)** | **`0.82×` (1.22× faster)** |

**Category Breakdown (`max` and `default` profiles, Rust vs C++ `libgeos`; Rust wins all 11/11 categories in both profiles):**

| Category | Workloads | `max` (`Rust / C++`) | `default` (`Rust / C++`) | Highlights (`max` profile) |
| --- | ---: | ---: | ---: | --- |
| I/O | 8 | `0.54×` (**1.84× faster**) | `0.49×` | WKB write **5.40–6.40× faster** (`0.038` vs `0.246 ms`), WKT parse **1.45–1.53× faster**, WKT write **1.10–1.11× faster** (`1.097` vs `1.212 ms`) |
| Predicates | 8 | `0.90×` (**1.11× faster**) | `0.83×` | Prepared poly-poly batch **1.66× faster**, `contains_xy` **1.20× faster**, prepared `contains`/`intersects` **1.06× faster**, unprepared **1.11–1.12× faster**; prepare build `1.29× slower` |
| OverlayNG | 4 | `0.97×` (**1.03× faster**) | `0.93×` | `unary_union` **1.07× faster** (`9.07` vs `9.71 ms`), `clip_by_rect` **1.05× faster**, `difference` **1.04× faster**; `intersection` `1.04× slower` |
| Buffer (`BufferOp`) | 3 | `0.84×` (**1.19× faster**) | `0.78×` | Dense linestring **1.11× faster** (`2.18` vs `2.42 ms`), poly pos **1.23× faster**, poly neg **1.23× faster** (`0.352` vs `0.431 ms`) |
| Distance | 3 | `0.89×` (**1.13× faster**) | `0.90×` | Hausdorff **1.42× faster** (`7.08` vs `10.07 ms`), `distance` **1.20× faster** (`0.168` vs `0.202 ms`); `distance_indexed` `1.20× slower` (`0.042` vs `0.035 ms`) |
| Simplify | 2 | `0.92×` (**1.09× faster**) | `0.86×` | Douglas-Peucker **1.31× faster** (`0.316` vs `0.416 ms`); topology-preserving `1.11× slower` |
| Construction | 3 | `0.84×` (**1.19× faster**) | `0.71×` | `polygonize` (400 faces) **1.41× faster** (`0.506` vs `0.713 ms`), `convex_hull` **1.15× faster**, `concave_hull` **1.03× faster** |
| Triangulation | 4 | `0.83×` (**1.21× faster**) | `0.74×` | Delaunay 2k/10k **1.07–1.14× faster**, Voronoi 2k/10k **1.25–1.40× faster** |
| Spatial Index (`STRtree`) | 3 | `0.80×` (**1.25× faster**) | `0.76×` | 50k build **1.47× faster** (`3.87` vs `5.67 ms`), 10k nearest-neighbor **1.44× faster** (`12.77` vs `18.45 ms`); 50k range join `1.08× slower` |
| Validation | 3 | `0.94×` (**1.06× faster**) | `0.82×` | Mixed 50/50 valid-invalid batch **1.23× faster**, complex valid poly at parity (`1.00×`), `make_valid` at parity (`1.03×`, `0.75×` in `default`) |
| Multithreaded (1/4/8T) | 6 | `0.93×` (**1.07× faster**) | `0.88×` | Prepared contains **1.37× faster** @ 4T (`4.55×` scaling) and parity @ 8T (`5.14×`); buffer batch **1.08–1.10× faster** @ 1–4T |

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
