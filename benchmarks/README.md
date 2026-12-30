# geos-rs Performance Benchmarks

Three-way native in-process benchmarks comparing `geos-rs` (`--release`, `#![forbid(unsafe_code)]`, zero external dependencies) against pinned C++ **GEOS 3.15.1** compiled with its upstream Release CMake configuration (`-O3 -DNDEBUG`, with upstream `CMakeLists.txt` setting `-ffp-contract=off`):

- **`cpp_native`** (`benchmarks/cpp-native-bench/main.cpp`): linked directly against `libgeos`, calling the C++ `geos::*` APIs directly (eliminates C-API `try`/`catch` wrapping, C callback indirection in `TemplateSTRtree`, and C-API `malloc`/`memcpy` buffer wrappers).
- **`cpp_capi`** (`benchmarks/cpp-bench/main.cpp`): linked against `libgeos_c` (official stable GEOS C-API 1.21.2 used by PostGIS, Shapely, GDAL, and FFI wrappers).
- **`rust`** (`benchmarks/rust-bench/src/main.rs`): standalone Cargo binary (`#![forbid(unsafe_code)]`, zero external deps) supporting both `--profile default` (`--release`: `opt-level=3`, `lto=false`, `codegen-units=16`, `panic=unwind`) and `--profile max` (`opt-level=3`, `lto=fat`, `codegen-units=1`, `panic=abort`, `-C target-cpu=native`).

## Methodology & Fairness Guarantees

- **47 Workloads Across 11 Categories:** Covers I/O (WKT/WKB parse and write), Predicates (prepared build, point-in-polygon, unprepared `RelateNG`, polygon-polygon `relate`, prepared polygon-polygon batch), OverlayNG (`intersection`, `difference`, `unary_union`, `clip_by_rect`), Buffer (`BufferOp`), Distance (`DistanceOp`, `IndexedFacetDistance`, Hausdorff), Simplification (Douglas-Peucker, topology-preserving), Construction (`convex_hull`, `concave_hull`, `polygonize`), Triangulation (Delaunay, Voronoi), Spatial Indexing (`STRtree` build, range join, nearest-neighbor), Validation (complex valid polygon, mixed 50-valid/50-invalid batch, `make_valid`), and Multithreaded Scaling (1/4/8 threads).
- **SHA-256-Verified Bit-Identical Inputs:** `benchmarks/gen_fixtures.py` deterministically generates 24 WKB/WKT/binary fixtures and records every file's SHA-256 plus `generator_sha256` in `manifest.json`. `benchmarks/run.py` verifies every file's SHA-256 before every run and auto-regenerates if stale or modified.
- **Interleaved Multi-Round Execution:** Full runs execute 3 interleaved rounds rotating engine order (`cpp_capi -> cpp_native -> rust`, `cpp_native -> rust -> cpp_capi`, `rust -> cpp_capi -> cpp_native`), pooling 21 samples per workload and reporting medians, IQR, p95, and deterministic 95% bootstrap confidence intervals for `Rust / C++ Native`.
- **Mandatory 3-Way Parity & Anti-DCE:** Every benchmark verifies `cpp_capi == cpp_native == rust` (exact `i64` counts, exact `u64` hashes including WKB and WKT FNV-1a hashes, DE-9IM string hashes, mixed validity bitmasks, and floating-point parity within `1e-10`; observed max relative error `3.33e-15`) and sinks results via `std::hint::black_box` / inline-asm `do_not_optimize`.
- **Isolated Multithreading:** Each C++ worker thread owns its own `GEOSContextHandle_t` (or `GeometryFactory`) and thread-local geometries with zero cross-context sharing, writing to cache-line-aligned per-thread slots without locks in the timed window. Workloads in `mt_buffer_batch` interleave polygons and linestrings for balanced dynamic scheduling.
- **Actual Build Metadata Capture:** `benchmarks/run.py` inspects `CMakeCache.txt` and `git rev-parse HEAD` in the baseline GEOS checkout rather than hardcoding compiler flags.

## Building the Pinned C++ GEOS 3.15.1 Baseline

By default, `benchmarks/run.py` looks for the pinned C++ GEOS 3.15.1 checkout at `benchmarks/.baseline/geos` and CMake Release builds at `benchmarks/.baseline/geos-build` (`--profile default`) or `benchmarks/.baseline/geos-build-max` (`--profile max`), all gitignored:

```sh
git clone https://github.com/libgeos/geos.git benchmarks/.baseline/geos
git -C benchmarks/.baseline/geos checkout 355bdf141fbe22ba87d80c8324fc23213bfe7bcd

# Standard Release build (--profile default)
cmake -S benchmarks/.baseline/geos -B benchmarks/.baseline/geos-build \
  -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_TESTING=OFF
cmake --build benchmarks/.baseline/geos-build --parallel

# Static full-LTO + native CPU build (--profile max; use -march=native on x86_64)
cmake -S benchmarks/.baseline/geos -B benchmarks/.baseline/geos-build-max \
  -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_SHARED_LIBS=OFF \
  -DCMAKE_CXX_FLAGS="-flto -mcpu=native" \
  -DCMAKE_C_FLAGS="-flto -mcpu=native" \
  -DCMAKE_EXE_LINKER_FLAGS="-flto" \
  -DBUILD_TESTING=OFF
cmake --build benchmarks/.baseline/geos-build-max --parallel
```

You can also point to an existing checkout/build with `--geos-src <path>` and `--geos-build <path>` (or the `GEOS_SRC`, `GEOS_BUILD`, and `GEOS_BUILD_MAX` environment variables), and choose the C++ compiler via `CXX`.

## Usage

Run fast smoke test and 3-way parity verification:

```sh
python3 benchmarks/run.py --smoke
python3 benchmarks/run.py --profile max --smoke
```

Run the full 3-round interleaved benchmark suite (21 pooled samples per workload):

```sh
python3 benchmarks/run.py                 # default release profile
python3 benchmarks/run.py --profile max   # max-opt (static LTO + native CPU)
```

Filter to a subset of workloads or customize rounds:

```sh
python3 benchmarks/run.py --profile max --filter strtree --rounds 3
```

Results are written to `benchmarks/results/{full,smoke}[_max]_{results.json,report.md}`.
