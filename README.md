# geos-rs

[![Crates.io](https://img.shields.io/crates/v/geos-rs.svg)](https://crates.io/crates/geos-rs)
[![docs.rs](https://docs.rs/geos-rs/badge.svg)](https://docs.rs/geos-rs)
[![CI](https://github.com/jafreck/geos-rs/actions/workflows/ci.yml/badge.svg)](https://github.com/jafreck/geos-rs/actions/workflows/ci.yml)
[![Release](https://github.com/jafreck/geos-rs/actions/workflows/release.yml/badge.svg)](https://github.com/jafreck/geos-rs/actions/workflows/release.yml)
[![MSRV 1.75+](https://img.shields.io/badge/rustc-1.75+-orange.svg)](Cargo.toml)
[![License: LGPL-2.1-only](https://img.shields.io/badge/license-LGPL--2.1--only-blue.svg)](LICENSE)

A zero-dependency, 100% safe-Rust port of **GEOS 3.15.1** (C-API 1.21.2 / JTS 1.20.0).

- **100% safe Rust, zero default dependencies:** `#![forbid(unsafe_code)]` across the entire crate, built on Rust `std` alone with no C/C++ toolchain or FFI bindings (optional `geo-types` feature available).
- **Portable and thread-safe:** Compiles to `wasm32-unknown-unknown` (no filesystem, network, process, or env access) with no shared mutable global state.
- **Full GEOS 3.15.1 engine:** Supports 2D/Z/M/ZM and curved geometries, WKT/WKB/GeoJSON I/O, exact predicates (`RelateNG`, `PreparedGeometry`), `OverlayNG`, buffering, distance, validation (`MakeValid`), simplification, triangulation, coverages, clustering, and `STRtree` spatial indexing.
- **Verified and fast:** Validated against C++ GEOS 3.15.1 via 12,305 differential oracle checks and ASAN libFuzzer testing, and faster than C++ `libgeos` across all benchmark category geometric means.

## Quickstart

Add `geos-rs` to your project:

```sh
cargo add geos-rs
```

```rust
use geos_rs::{BufferParameters, EndCapStyle, Geometry};

fn main() -> geos_rs::GeosResult<()> {
    let a: Geometry = "POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))".parse()?;
    let b = Geometry::rectangle(5.0, 5.0, 15.0, 15.0);

    let intersection = a.intersection(&b)?;
    let buffered = intersection.buffer_with_params(
        1.0,
        BufferParameters::new().with_end_cap_style(EndCapStyle::Flat),
    )?;
    let prepared = a.into_prepared()?;

    assert!(prepared.intersects(&b)?);
    assert!((intersection.area() - 25.0).abs() < 1e-12);
    println!("{buffered}");
    Ok(())
}
```

All high-level operations are inherent methods on `Geometry`, `PreparedGeometry` / `OwnedPreparedGeometry`, and `StrTree`. Topic modules are organized under `geom`, `coord`, `io`, `prep`, `index`, `buffer`, `coverage`, `cluster`, `context`, `error`, and a 1:1 C-API compatibility layer under `capi`. See [docs.rs/geos-rs](https://docs.rs/geos-rs) for the full API reference, or explore runnable examples under [`examples/`](examples/) (`cargo run --example overlay_and_buffer`, `prepared_multithreaded`, `spatial_index`, `coverage_clean`).

### Optional `geo-types` Interop

Enable the opt-in `geo-types` feature (`default = []`) for `From` / `TryFrom` conversions with `geo-types` `0.7` geometries:

```sh
cargo add geos-rs --features geo-types
```

```rust
use geos_rs::Geometry;

let rect = geo_types::Rect::new(
    geo_types::coord! { x: 0.0, y: 0.0 },
    geo_types::coord! { x: 10.0, y: 10.0 },
);
let buffered = Geometry::from(rect).buffer_default(1.0)?;
let geo_out: geo_types::Geometry<f64> = buffered.try_into()?;
```

## Choosing Between `geos-rs`, `geo`, and `geos`

| Crate | Implementation | License | Best fit |
| --- | --- | --- | --- |
| **`geos-rs`** | Pure safe Rust port of GEOS 3.15.1 (`#![forbid(unsafe_code)]`, zero default deps, `wasm32`) | `LGPL-2.1-only` | Full GEOS/JTS parity (`OverlayNG`, `MakeValid`, full `BufferOp`, `RelateNG`, coverages, curved geometries, Z/M/ZM, WKT/WKB/GeoJSON) matching PostGIS/Shapely/QGIS without C/C++ build or FFI headaches |
| **[`geo`](https://crates.io/crates/geo)** | Idiomatic pure Rust (GeoRust ecosystem) | `MIT OR Apache-2.0` | Permissively licensed Rust projects, spherical/geodesic algorithms, smaller compile footprint |
| **[`geos`](https://crates.io/crates/geos)** | C-API FFI bindings to system/bundled `libgeos` | `MIT` (links `LGPL-2.1` `libgeos`) | Projects that must dynamically link a system-provided `libgeos.so` |

## Migration Provenance & Verification

`geos-rs` was ported autonomously from upstream C++ [libgeos/geos](https://github.com/libgeos/geos) `3.15.1` ([`355bdf141`](https://github.com/libgeos/geos/commit/355bdf141fbe22ba87d80c8324fc23213bfe7bcd)) using [RewriteAlmostAnything](https://github.com/jafreck/RewriteAlmostAnything), then consolidated and curated into a single publishable Rust crate.

- **Scope:** 974 upstream C++ files (173k lines) ported to ~188k lines of safe Rust across 295 files in `src/`.
- **Test & differential oracle suite:** Verified with **975** crate tests (956 unit + 14 integration + 5 doctests, plus 47 tests in [`geos-oracle-runner`](crates/geos-oracle-runner/README.md)) and a 19-suite, **12,305-check** differential oracle compiled directly from pinned C++ GEOS 3.15.1 (`-O2 -ffp-contract=off`), covering XML overlay, predicates, buffers, validation, regressions, robustness, C-API edge cases, Z/M preservation, curved geometries, and multithreaded determinism.
- **Fuzzing:** WKT, WKB/HEXWKB, GeoJSON, and core geometry operation targets live under [`fuzz/`](fuzz/) (670k+ ASAN-instrumented `libFuzzer` executions with zero crashes or panics).
- **Upstream maintenance:** Behavioral divergences from C++ GEOS 3.15.1 are treated as bugs — please open an issue with a minimal WKT/WKB reproducer. Future upstream GEOS 3.15.x fixes and minor releases will be tracked selectively as the crate evolves.

## Benchmarks

Native in-process benchmarks compare `geos-rs 0.2.0` directly against pinned C++ GEOS 3.15.1 (`libgeos` native C++ API) across **47 workloads in 11 categories** (4 interleaved rounds, 20 pooled samples per workload) on an Apple M2 Max (macOS arm64, `rustc 1.100.1`, `Apple clang 21.0.0`). All 47/47 parity checks pass (`max f64 rel err: 3.33e-15`).

Both engines are statically linked with full link-time optimization and native CPU tuning:

- **Rust (`geos-rs`):** Cargo `--release` (`opt-level = 3`, `lto = "fat"`, `codegen-units = 1`, `panic = "abort"`) with `-C target-cpu=native`.
- **C++ (GEOS 3.15.1):** Static `libgeos.a` (`-DBUILD_SHARED_LIBS=OFF`, `-DCMAKE_BUILD_TYPE=Release`) compiled with `-O3 -DNDEBUG -flto -mcpu=native` (`-march=native` on x86_64) and upstream `-ffp-contract=off`.

Results below show the geometric mean speedup of `geos-rs` over C++ GEOS (see [`benchmarks/RESULTS.md`](benchmarks/RESULTS.md) for all 47 individual workloads, medians, IQR, p95, and 95% confidence intervals — including the 4 individual workloads where C++ GEOS currently leads):

### Summary

| Scope | Workloads | Speedup vs C++ GEOS |
| --- | ---: | ---: |
| Core geometry (single-threaded) | 33 | 1.19× faster |
| I/O (WKT / WKB parse & write) | 8 | 1.86× faster |
| Multithreaded (1 / 4 / 8 threads) | 6 | 1.23× faster |
| **All workloads combined** | **47** | **1.29× faster** |

### By Category

| Category | Workloads | Speedup vs C++ GEOS |
| --- | ---: | ---: |
| I/O (WKT / WKB) | 8 | 1.86× faster |
| Triangulation (Delaunay / Voronoi) | 4 | 1.33× faster |
| Spatial index (`STRtree`) | 3 | 1.28× faster |
| Multithreaded (1 / 4 / 8 threads) | 6 | 1.23× faster |
| Construction (hulls / `polygonize`) | 3 | 1.22× faster |
| Buffer (`BufferOp`) | 3 | 1.21× faster |
| Predicates & `PreparedGeometry` | 8 | 1.18× faster |
| Validation & `MakeValid` | 3 | 1.16× faster |
| Distance & Hausdorff | 3 | 1.14× faster |
| Simplification | 2 | 1.14× faster |
| `OverlayNG` | 4 | 1.08× faster |

The largest I/O gains come from writing WKB directly to `Vec<u8>` (vs. C++ GEOS's `std::ostream`-based `WKBWriter`) and safe-Rust Ryu float formatting in `WktWriter`. Core geometry gains come from cache-friendly arena layouts in `STRtree`, `PreparedPolygon` point-in-area fast paths, `FxHasher` + unstable sorts in hot loops, and reduced per-coordinate heap churn.

See [`benchmarks/README.md`](benchmarks/README.md) for methodology, C++ baseline build steps, and full details. To reproduce locally:

```sh
python3 benchmarks/run.py --smoke  # quick parity check
python3 benchmarks/run.py          # full 4-round suite
```

## License

Licensed under the **GNU Lesser General Public License v2.1 only** (`LGPL-2.1-only`), matching upstream GEOS. See [LICENSE](LICENSE) for the full text and [NOTICE](NOTICE) for upstream GEOS, JTS, and Ryu copyright attributions.

> **Static linking note:** Because Rust links crate dependencies statically by default, proprietary/closed-source applications embedding `geos-rs` should account for LGPL-2.1 Section 6 requirements (such as providing relinkable object files or isolating `geos-rs` behind a dynamically linked boundary). If you require a permissive license (`MIT`/`Apache-2.0`), consider GeoRust's [`geo`](https://crates.io/crates/geo).
