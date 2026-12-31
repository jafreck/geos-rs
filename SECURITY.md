# Security Policy

## Supported Versions

Security fixes are applied to the latest published `geos-rs` release on `main`.

## Security Architecture

- `geos-rs` enforces `#![forbid(unsafe_code)]` across the entire crate and has zero default third-party runtime dependencies.
- Input parsers (WKT, WKB/HEXWKB, GeoJSON) include explicit nesting-depth and allocation guards against malformed or adversarial inputs.
- Fuzz targets for WKT, WKB/HEXWKB, GeoJSON, and core geometry operations live under `fuzz/` (`cargo +nightly fuzz run <target>`).

## Reporting a Vulnerability

Please **do not** open a public GitHub issue for suspected security vulnerabilities (such as parser panics/DoS, unbounded allocations, or infinite loops on untrusted input).

Instead, report vulnerabilities privately via [GitHub Security Advisories](https://github.com/jafreck/geos-rs/security/advisories/new). Include:

- A minimal reproducer (e.g., WKT, WKB/HEXWKB, or GeoJSON payload and API call)
- The affected `geos-rs` version
- Expected vs. observed behavior

You can expect an acknowledgment within 5 business days and a coordinated fix and release once confirmed.
