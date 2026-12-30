# geos-rs Performance Benchmarks

Unified native in-process benchmarks comparing `geos-rs` (`#![forbid(unsafe_code)]`, zero external dependencies) directly against pinned C++ **GEOS 3.15.1** (`libgeos` native C++ API).

## Single-Harness Architecture (Zero Harness Drift)

A single compiled executable (`geos-bench --engine cpp|rust`) drives both engines through a shared C ABI (`EngineVTable`) so timing, parameters, and concurrency code cannot drift between implementations:

- **`benchmarks/harness/engine.h` & `benchmarks/harness/main.cpp`**: Owns the single CLI, fixture loader, authoritative 47-workload registry (names, categories, `iters`, `samples`, buffer widths, tolerances, clip rectangles, thread counts), warmup and timing loop, multithreaded `ReusableBarrier` + work-stealing pool, and JSON emitter.
- **`benchmarks/harness/cpp_adapter.cpp`**: Thin C++17 adapter calling direct `geos::*` APIs in `libgeos` (no C-API `try`/`catch` or callback indirection).
- **`benchmarks/rust-adapter/`**: Thin Rust `staticlib` adapter calling `geos-rs` directly (`geos-rs` itself remains 100% `#![forbid(unsafe_code)]`).

Batch workloads (`100k` points, `50k` STRtree queries, `10k` nearest-neighbor queries) keep their tight loops inside each adapter so there is only one dispatch call per sample (zero FFI overhead in inner loops and full LTO/inlining on both sides).

## Methodology & Fairness Guarantees

- **47 Workloads Across 11 Categories:** Covers I/O (WKT/WKB parse and write), Predicates (prepared build, point-in-polygon, unprepared `RelateNG`, polygon-polygon `relate`, prepared polygon-polygon batch), OverlayNG (`intersection`, `difference`, `unary_union`, `clip_by_rect`), Buffer (`BufferOp`), Distance (`DistanceOp`, `IndexedFacetDistance`, Hausdorff), Simplification (Douglas-Peucker, topology-preserving), Construction (`convex_hull`, `concave_hull`, `polygonize`), Triangulation (Delaunay, Voronoi), Spatial Indexing (`STRtree` build, range join, nearest-neighbor), Validation (complex valid polygon, mixed 50-valid/50-invalid batch, `make_valid`), and Multithreaded Scaling (1/4/8 threads).
- **Two Symmetric Build Profiles:**
  - `--profile default`: Cargo `--release` (`opt-level=3`, `lto=false`, `codegen-units=16`) vs standard CMake Release (`-O3 -DNDEBUG`, shared `libgeos`, upstream `-ffp-contract=off`).
  - `--profile max`: Cargo `--profile max` (`opt-level=3`, `lto="fat"`, `codegen-units=1`, `panic="abort"`, `-C target-cpu=native`) vs static C++ GEOS (`-DBUILD_SHARED_LIBS=OFF`, `-O3 -DNDEBUG -flto -mcpu=native`, upstream `-ffp-contract=off`).
- **SHA-256-Verified Bit-Identical Inputs:** `benchmarks/gen_fixtures.py` deterministically generates 24 WKB/WKT/binary fixtures and records every file's SHA-256 plus `generator_sha256` in `manifest.json`. `benchmarks/run.py` verifies every file's SHA-256 before every run and auto-regenerates if stale.
- **Symmetric Interleaved Rounds:** Full runs execute 4 alternating rounds (`cpp -> rust`, `rust -> cpp`, `cpp -> rust`, `rust -> cpp`), pooling 20 samples per workload and reporting medians, IQR, p95, and deterministic 95% bootstrap confidence intervals.
- **Mandatory Parity & Actual Build Introspection:** Every workload verifies exact `i64` counts, exact `u64` hashes (WKB/WKT FNV-1a, DE-9IM, mixed validity bitmasks), and floating-point parity within `1e-10`. `benchmarks/run.py` reads actual CMake flags from `CMakeCache.txt` and git SHA from the GEOS baseline checkout.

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

Run fast smoke test and parity verification:

```sh
python3 benchmarks/run.py --smoke
python3 benchmarks/run.py --profile max --smoke
```

Run the full 4-round interleaved benchmark suite (20 pooled samples per workload):

```sh
python3 benchmarks/run.py                 # default release profile
python3 benchmarks/run.py --profile max   # max-opt (static LTO + native CPU)
```

Filter to a subset of workloads or customize rounds:

```sh
python3 benchmarks/run.py --profile max --filter strtree --rounds 4
```

Results are written to `benchmarks/results/{full,smoke}[_max]_{results.json,report.md}`.
