# geos-rs Performance Benchmarks

Native in-process benchmarks comparing `geos-rs` (`#![forbid(unsafe_code)]`, zero external dependencies) directly against pinned C++ **GEOS 3.15.1** (`libgeos` native C++ API).

## Architecture

Two standalone native binaries are driven from a single authoritative workload specification (`benchmarks/workloads.tsv`) and bit-identical fixtures, with zero C/Rust FFI or `unsafe` code:

- **`benchmarks/workloads.tsv`**: Single source of truth for all 47 workloads (names, categories, `ops_per_call`, `iters`, thread counts, buffer widths, tolerances, clip rectangles, and metadata).
- **`benchmarks/cpp_bench.cpp`**: Direct C++17 benchmark binary calling `geos::*` APIs in `libgeos` (no C-API `try`/`catch` indirection).
- **`benchmarks/rust-bench/`**: Safe-Rust workspace member (`geos-rs-bench`, inheriting `unsafe_code = "forbid"`) calling `geos-rs` directly.
- **`benchmarks/gen_fixtures.py` & `benchmarks/run.py`**: Deterministic SplitMix64 fixture generator, build/interleaved runner, lockstep parity verifier, and report generator.

## Methodology & Fairness Guarantees

- **47 Workloads Across 11 Categories:** Covers I/O (WKT/WKB parse and write), Predicates (prepared build, point-in-polygon, unprepared `RelateNG`, polygon-polygon `relate`, prepared polygon-polygon batch), OverlayNG (`intersection`, `difference`, `unary_union`, `clip_by_rect`), Buffer (`BufferOp`), Distance (`DistanceOp`, `IndexedFacetDistance`, Hausdorff), Simplification (Douglas-Peucker, topology-preserving), Construction (`convex_hull`, `concave_hull`, `polygonize`), Triangulation (Delaunay, Voronoi), Spatial Indexing (`STRtree` build, range join, nearest-neighbor), Validation (complex valid polygon, mixed 50-valid/50-invalid batch, `make_valid`), and Multithreaded Scaling (1/4/8 threads).
- **Two Symmetric Build Profiles:**
  - `--profile default`: Cargo `--release` (`opt-level=3`, `lto=false`, `codegen-units=16`) vs standard CMake Release (`-O3 -DNDEBUG`, shared `libgeos`, upstream `-ffp-contract=off`).
  - `--profile max`: Cargo `--profile max` (`opt-level=3`, `lto="fat"`, `codegen-units=1`, `panic="abort"`, `-C target-cpu=native`) vs static C++ GEOS (`-DBUILD_SHARED_LIBS=OFF`, `-O3 -DNDEBUG -flto -mcpu=native`, upstream `-ffp-contract=off`).
- **Bit-Identical Inputs:** `benchmarks/gen_fixtures.py` deterministically generates 24 WKB/WKT/binary fixtures and records `generator_sha256` plus file sizes/SHA-256s in `manifest.json`. `benchmarks/run.py` checks `generator_sha256` and fixture sizes before every run and auto-regenerates if stale.
- **Symmetric Interleaved Rounds & Mandatory Parity:** Full runs execute 4 alternating rounds (`cpp -> rust`, `rust -> cpp`, `cpp -> rust`, `rust -> cpp`), pooling 20 samples per workload and reporting medians, IQR, p95, and deterministic 95% bootstrap confidence intervals. Every workload verifies lockstep metadata (`category`, `ops_per_call`, `iters_per_sample`, sample count), exact `i64` counts, exact `u64` hashes (WKB/WKT FNV-1a, DE-9IM, mixed validity bitmasks), and `f64` parity within `1e-10`.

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
