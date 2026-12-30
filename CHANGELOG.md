# Changelog

All notable changes to `geos-rs` will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).
Crate versions (`geos_rs::crate_version()`) follow independent SemVer decoupled from
upstream GEOS versions (`geos_rs::geos_version()`).

## [Unreleased]

## [0.1.1] - 2026-12-30

### Added
- `NOTICE` file with upstream GEOS 3.15.1, JTS 1.20.0, and Ryu (Boost Software License 1.0) copyright attributions.
- `SECURITY.md`, crate root quickstart doctest, README badges, and CI MSRV 1.75 + Dependabot checks.

### Changed
- Streamlined `README.md` for release readiness and simplified the benchmark suite (`benchmarks/run.py`) to a single symmetric static full-LTO + native CPU build configuration (removing `[profile.max]` from `Cargo.toml`).
- Made macOS release verification non-blocking so releases publish reliably regardless of macOS runner capacity.

## [0.1.0] - 2026-12-30

### Added
- Initial independent SemVer release of `geos-rs` (superseding the yanked initial `3.15.1` publication).
- Complete zero-dependency, 100% safe-Rust (`#![forbid(unsafe_code)]`), `wasm32`-compatible port of GEOS 3.15.1 (C-API 1.21.2 / JTS 1.20.0), consolidated into a single `geos-rs` crate and verified against 12,305 C++ GEOS 3.15.1 differential oracle checks across 19 suites.
- `crate_version()` / `CRATE_VERSION` and `VersionInfo::crate_version` APIs separating crate SemVer from upstream GEOS specification version metadata.
- 47-workload native in-process performance benchmark suite comparing `geos-rs` against pinned C++ GEOS 3.15.1 (`benchmarks/`).

### Changed
- Optimized `WKTWriter` with a zero-allocation safe-Rust Ryu float formatter.
- Optimized `TemplateSTRtree` node layout, sorting, and nearest-neighbor search.
- Optimized `IndexedPointInAreaLocator`, `RayCrossingCounter`, and `PreparedPolygon` point queries.
- Optimized `IndexedFacetDistance`, `DistanceOp`, and `DistanceToPoint` hot loops.
- Adopted internal `FxHasher` and unstable sorts in overlay, noding, and validation hot paths.

[Unreleased]: https://github.com/jafreck/geos-rs/compare/v0.1.1...HEAD
[0.1.1]: https://github.com/jafreck/geos-rs/compare/v0.1.0...v0.1.1
[0.1.0]: https://github.com/jafreck/geos-rs/releases/tag/v0.1.0
