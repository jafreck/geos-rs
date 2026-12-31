# Changelog

All notable changes to `geos-rs` will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).
Crate versions (`geos_rs::crate_version()`) follow independent SemVer decoupled from
upstream GEOS versions (`geos_rs::geos_version()`).

## [Unreleased]

## [0.2.0] - 2026-12-30

### Added
- Optional `geo-types` Cargo feature (`default = []`, zero default dependencies preserved) providing `From`/`TryFrom` conversions between `geos-rs` and `geo-types` `0.7` geometries.
- `OwnedPreparedGeometry` (`'static + Send + Sync`) and `Geometry::into_prepared` / `PreparedGeometry::to_owned_prepared` for storing prepared geometries without borrowed lifetimes.
- Standard Rust traits and iterators: `Display` on `Geometry`, `GeometryRef`, and all 13 concrete geometry types; `FromStr` on `Geometry`; `TryFrom<Geometry>` and `into_*` downcasts for all 13 geometry types; `Geometry::geometries()`; `IntoIterator` on collections, `CompoundCurve`, `ClusterInfo`, and `&StrTree`; `StrTree::iter()`; and sealed `AsGeometryRef` for zero-copy concrete geometry arguments.
- `Geometry::polygonize_all` for polygonizing any iterator of geometries without falling back to `capi`.
- Fluent `#[must_use]` `with_*` builders across `BufferParameters`, `CurveToLineParams`, `LineToCurveParams`, `WktReader`, `WktWriter`, `WkbReader`, `WkbWriter`, `GeoJsonWriter`, `VoronoiOptions`, `MakeValidParams`, `CoverageCleanParams`, and `GeosContext`.
- Typed options and results replacing raw C bitmasks and sentinels: `PrecisionOptions`, `Validity`, `IsValidOptions`, `Simplicity`, `ConcaveHullOfPolygonsOptions`, `SnappingDistance`.
- Structure-of-Arrays coordinate sequence interop (`CoordinateSequence::from_arrays`, `to_arrays -> CoordinateArrays`, `copy_to_arrays`) and `CoordinateSequence::is_ccw`.
- Dedicated `geos_rs::capi` module isolating 1:1 C-API free functions, `*_with_context` shims, and `GEOS*` integer constants.
- `Geometry::hausdorff_distance_densify_with_points` and `GeoJsonWriter::{write_feature_pretty, write_feature_collection_pretty}`.
- Runnable examples under `examples/` (`overlay_and_buffer`, `prepared_multithreaded`, `spatial_index`, `coverage_clean`), crate-level `#![warn(missing_docs)]` enforcement, `cargo-fuzz` targets under `fuzz/`, full checked-in benchmark report (`benchmarks/RESULTS.md`), `CONTRIBUTING.md`, GitHub issue templates, and `crates/geos-oracle-runner/README.md`.

### Breaking Changes
- **Curated public module surface**: Internal C++ port modules (`algorithm`, `core`, `linearref`, `noding`, `ops`, `overlay`, `planargraph`, `polygonize`, `relate`, `simplify`, `triangulate`, `valid`, and low-level `buffer`/`geom`/`index`/`io` internals) are now `pub(crate)`. Public APIs are organized under `geom`, `coord`, `io`, `prep`, `index`, `buffer`, `coverage`, `cluster`, `context`, `error`, and `capi`, with curated crate-root re-exports.
- **Oracle harness helpers removed from `geos-rs`**: Oracle-protocol helper functions and DTOs were moved out of the library crate into `crates/geos-oracle-runner`.
- **`GeometryExt` collapsed into `Geometry`**: Replaced the sealed `GeometryExt` trait with inherent methods and associated constructors on `Geometry`, using concrete return types (`Point`, `MultiPoint`, `LineString`) where GEOS guarantees a specific geometry type.
- **C-API free functions moved to `geos_rs::capi`**: Top-level C-API free functions and `GEOS*` integer constants are now under `geos_rs::capi` instead of the crate root.
- **Renamed types, methods, and enum variants**:
  - Acronym casing standardized: `WKTReader`/`WKTWriter`/`WKTStreamReader` → `WktReader`/`WktWriter`/`WktStreamReader`, `WKBReader`/`WKBWriter`/`WKBStreamReader` → `WkbReader`/`WkbWriter`/`WkbStreamReader`, `GeoJSON*` → `GeoJson*`, `STRtree`/`WKBFlavor` → `StrTree`/`WkbFlavor`.
  - Enum variants de-stuttered: `EndCapStyle::{Round, Flat, Square}`, `JoinStyle::{Round, Mitre, Bevel}`, `OverlapMergeStrategy::{LongestBorder, MaxArea, MinArea, MinIndex}`.
  - `WkbWriter::get_wkb_type*` renamed to `wkb_type_code*`, `BufferParameters::with_quad_segs` replaced by `with_quadrant_segments`, `WktWriter::rounding_precision` / `set_rounding_precision` switched to `Option<u32>`, `WktWriter::write*_to` removed, and `compare_to -> i32` removed on geometry types (use `cmp_geom -> Ordering`).
  - `PreparedGeometry` is now an opaque struct instead of a public enum exposing internal prepared variants, and `PreparedGeometryOps` is crate-internal.
- **Signature and return-type updates**:
  - Infallible Euclidean distance methods on `Geometry`: `distance -> f64`, `distance_within -> bool`, `nearest_points -> Option<CoordinateSequence>` (plus `nearest_points_pair`).
  - Parameter order aligned to `(width, params)` on `buffer_with_params` / `offset_curve_with_params`.
  - `GeosError` marked `#[non_exhaustive]`.
  - `CoverageCleanParams` snapping distance uses typed `SnappingDistance` and rejects non-finite values.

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

[Unreleased]: https://github.com/jafreck/geos-rs/compare/v0.2.0...HEAD
[0.2.0]: https://github.com/jafreck/geos-rs/compare/v0.1.1...v0.2.0
[0.1.1]: https://github.com/jafreck/geos-rs/compare/v0.1.0...v0.1.1
[0.1.0]: https://github.com/jafreck/geos-rs/releases/tag/v0.1.0
