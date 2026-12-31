# geos-rs

[![Crates.io](https://img.shields.io/crates/v/geos-rs.svg)](https://crates.io/crates/geos-rs)
[![docs.rs](https://docs.rs/geos-rs/badge.svg)](https://docs.rs/geos-rs)
[![CI](https://github.com/jafreck/geos-rs/actions/workflows/ci.yml/badge.svg)](https://github.com/jafreck/geos-rs/actions/workflows/ci.yml)
[![Release](https://github.com/jafreck/geos-rs/actions/workflows/release.yml/badge.svg)](https://github.com/jafreck/geos-rs/actions/workflows/release.yml)
[![MSRV 1.75+](https://img.shields.io/badge/rustc-1.75+-orange.svg)](Cargo.toml)
[![License: LGPL-2.1-only](https://img.shields.io/badge/license-LGPL--2.1--only-blue.svg)](LICENSE)

A zero-dependency, 100% safe-Rust port of **GEOS 3.15.1** (C-API 1.21.2 / JTS 1.20.0).

- **100% safe Rust, zero dependencies:** `#![forbid(unsafe_code)]` across the entire crate, built on Rust `std` alone with no C/C++ toolchain or FFI bindings.
- **Portable and thread-safe:** Compiles to `wasm32` (no filesystem, network, process, or env access) with no shared mutable global state.
- **Full GEOS 3.15.1 engine:** Supports 2D/Z/M/ZM and curved geometries, WKT/WKB/GeoJSON I/O, exact predicates (`RelateNG`, `PreparedGeometry`), `OverlayNG`, buffering, distance, validation (`MakeValid`), simplification, triangulation, coverages, clustering, and `STRtree` spatial indexing.
- **Verified and fast:** Validated against C++ GEOS 3.15.1 via differential testing and faster than C++ `libgeos` across all benchmark categories.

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

All high-level operations are inherent methods on `Geometry`, `PreparedGeometry` / `OwnedPreparedGeometry`, `GeosContext`, and `StrTree`. Topic modules are organized under `geom`, `coord`, `io`, `prep`, `index`, `buffer`, `coverage`, `cluster`, `context`, `error`, and a 1:1 C-API compatibility layer under `capi`. See [docs.rs/geos-rs](https://docs.rs/geos-rs) for the full API reference.

## Migration Provenance

`geos-rs` was ported autonomously from upstream C++ [libgeos/geos](https://github.com/libgeos/geos) `3.15.1` ([`355bdf141`](https://github.com/libgeos/geos/commit/355bdf141fbe22ba87d80c8324fc23213bfe7bcd)) using [RewriteAlmostAnything](https://github.com/jafreck/RewriteAlmostAnything), then consolidated into a single publishable crate.

- **Scope:** 974 upstream C++ files (173k lines) ported to ~190k lines of safe Rust across 298 files in 8h 38m (108 agent calls).
- **Verification:** Validated with 993 Rust unit tests and a 19-suite, **12,305-check** differential oracle compiled directly from pinned C++ GEOS 3.15.1 (`-O2 -ffp-contract=off`), covering XML overlay, predicates, buffers, validation, regressions, robustness, C-API edge cases, Z/M preservation, curved geometries, and multithreaded determinism.

## Benchmarks

Native in-process benchmarks compare `geos-rs` directly against pinned C++ GEOS 3.15.1 (`libgeos` native C++ API) across **47 workloads in 11 categories** (4 interleaved rounds, 20 samples per workload) on an Apple M2 Max (macOS arm64, `rustc 1.100.1`, `Apple clang 21.0.0`). All 47/47 parity checks pass.

Both engines are statically linked with full link-time optimization and native CPU tuning:

- **Rust (`geos-rs`):** Cargo `--release` (`opt-level = 3`, `lto = "fat"`, `codegen-units = 1`, `panic = "abort"`) with `-C target-cpu=native`.
- **C++ (GEOS 3.15.1):** Static `libgeos.a` (`-DBUILD_SHARED_LIBS=OFF`, `-DCMAKE_BUILD_TYPE=Release`) compiled with `-O3 -DNDEBUG -flto -mcpu=native` (`-march=native` on x86_64) and upstream `-ffp-contract=off`.

Results below show the geometric mean speedup of `geos-rs` over C++ GEOS:

### Summary

| Scope | Workloads | Speedup vs C++ GEOS |
| --- | ---: | ---: |
| Core geometry (single-threaded) | 33 | 1.18× faster |
| I/O (WKT / WKB parse & write) | 8 | 1.85× faster |
| Multithreaded (1 / 4 / 8 threads) | 6 | 1.16× faster |
| **All workloads combined** | **47** | **1.27× faster** |

### By Category

| Category | Workloads | Speedup vs C++ GEOS |
| --- | ---: | ---: |
| I/O (WKT / WKB) | 8 | 1.85× faster |
| Triangulation (Delaunay / Voronoi) | 4 | 1.28× faster |
| Spatial index (`STRtree`) | 3 | 1.25× faster |
| Buffer (`BufferOp`) | 3 | 1.21× faster |
| Construction (hulls / `polygonize`) | 3 | 1.21× faster |
| Predicates & `PreparedGeometry` | 8 | 1.17× faster |
| Multithreaded (1 / 4 / 8 threads) | 6 | 1.16× faster |
| Validation & `MakeValid` | 3 | 1.15× faster |
| Distance & Hausdorff | 3 | 1.14× faster |
| Simplification | 2 | 1.10× faster |
| `OverlayNG` | 4 | 1.08× faster |

See [`benchmarks/README.md`](benchmarks/README.md) for methodology, C++ baseline build steps, and full details. To reproduce locally:

```sh
python3 benchmarks/run.py --smoke  # quick parity check
python3 benchmarks/run.py          # full 4-round suite
```

## License

Licensed under the **GNU Lesser General Public License v2.1 only** (`LGPL-2.1-only`), matching upstream GEOS. See [LICENSE](LICENSE) for the full text and [NOTICE](NOTICE) for upstream GEOS, JTS, and Ryu copyright attributions.
