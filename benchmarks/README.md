# geos-rs Performance Benchmarks

Side-by-side native benchmarks comparing `geos-rs` (`--release`, `#![forbid(unsafe_code)]`, zero dependencies) against pinned C++ **GEOS 3.15.1** (`-O3 -DNDEBUG -ffp-contract=off`).

## Methodology & Fairness Guarantees

- **Zero IPC Overhead:** Both `benchmarks/cpp-bench` (C++17 linked directly against `libgeos_c` 3.15.1) and `benchmarks/rust-bench` (standalone Cargo `--release` binary with default `opt-level=3`, `lto=false`, `codegen-units=16`) execute natively in-process on identical pre-loaded fixtures.
- **Bit-Identical Inputs:** `benchmarks/gen_fixtures.py` deterministically generates 17 WKB/WKT/binary fixtures verified by SHA-256; both engines load and parse shared inputs outside timed loops (except for I/O benchmarks).
- **Mandatory Parity & Anti-DCE:** Every benchmark verifies Rust vs C++ output parity (exact WKT byte lengths, WKB FNV-1a 64-bit hashes, predicate/STRtree/triangulation/`make_valid` counts, and floating-point area within machine epsilon `≤ 3.3e-15`) and sinks results via `std::hint::black_box` / inline-asm `do_not_optimize`.
- **Fair Multithreading:** Each C++ worker thread owns its own reentrant `GEOSContextHandle_t` (`GEOS_init_r` / `*_r`) and pre-warmed `GEOSPreparedGeometry`, mirrored identically in Rust.

## Building the Pinned C++ GEOS 3.15.1 Baseline

By default, `benchmarks/run.py` looks for the pinned C++ GEOS 3.15.1 checkout and CMake Release build at `benchmarks/.baseline/geos` and `benchmarks/.baseline/geos-build` (both gitignored):

```sh
git clone https://github.com/libgeos/geos.git benchmarks/.baseline/geos
git -C benchmarks/.baseline/geos checkout 355bdf141fbe22ba87d80c8324fc23213bfe7bcd
cmake -S benchmarks/.baseline/geos -B benchmarks/.baseline/geos-build \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS="-ffp-contract=off" \
  -DBUILD_TESTING=OFF
cmake --build benchmarks/.baseline/geos-build --parallel
```

You can also point to an existing checkout/build with `--geos-src <path>` and `--geos-build <path>` (or the `GEOS_SRC` and `GEOS_BUILD` environment variables).

## Usage

Run fast parity + smoke verification:

```sh
python3 benchmarks/run.py --smoke
```

Run the full timed benchmark suite (3 warmup + 15–25 samples per workload):

```sh
python3 benchmarks/run.py
```

Results are written to `benchmarks/results/{full,smoke}_results.json` and `benchmarks/results/{full,smoke}_report.md`.
