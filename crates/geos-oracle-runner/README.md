# `geos-oracle-runner`

Workspace-internal binary implementing the `geos-oracle-v1` NDJSON differential testing protocol used to verify `geos-rs` against pinned upstream C++ **GEOS 3.15.1** (`355bdf141fbe22ba87d80c8324fc23213bfe7bcd`).

This crate is marked `publish = false` and is excluded from the `geos-rs` crates.io package.

## How Differential Verification Works

During verification, identical NDJSON test cases (derived from upstream GEOS XMLTest suites, C-API regression suites, Z/M preservation tests, curved geometry tests, and multithreaded determinism suites — 19 suites, 12,305 checks total) are piped over `stdin` to:

1. A C++ oracle binary linked against pinned upstream GEOS 3.15.1 (`-O2 -ffp-contract=off`), and
2. `geos-oracle-runner` linked against `geos-rs`.

Both runners emit one JSON response line per request (`geos-oracle-v1` schema), and the harness compares normalized geometry WKT/WKB, boolean predicates, numeric tolerances, error/exception status, and SRID/dimension preservation.

## Usage

Build the runner:

```sh
cargo build --release -p geos-oracle-runner
```

Print the protocol version:

```sh
cargo run -p geos-oracle-runner -- --version
# geos-oracle-v1
```

Execute NDJSON requests from `stdin` (single-threaded or with worker threads):

```sh
cargo run --release -p geos-oracle-runner -- --threads 4 < requests.ndjson > responses.ndjson
```

Run the runner's own unit tests (47 tests covering protocol parsing, dispatch, and formatting):

```sh
cargo test -p geos-oracle-runner
```

## Supported Operations

- **XMLTester operations (`src/xmltester_ops.rs`):** Predicates (`RelateNG`, `PreparedGeometry`), `OverlayNG` (with optional precision model), `BufferOp`, distance/Hausdorff/Fréchet, validation (`IsValid`/`MakeValid`), simplification, hulls, triangulation/Voronoi, coverages, and polygonization.
- **C-API operations (`src/capi_ops/`):** 1:1 coverage of GEOS C-API 1.21.2 entry points, including context-configured curve linearization, `STRtree`, clustering, WKT/WKB/GeoJSON codecs, and coordinate sequences.
