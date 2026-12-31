# Contributing to `geos-rs`

Thank you for your interest in contributing to `geos-rs`!

## Development Prerequisites

- Rust **1.75+** (MSRV checked in CI)
- `rustfmt` and `clippy` components (`rustup component add rustfmt clippy`)
- Optional for `wasm32` checks: `rustup target add wasm32-unknown-unknown`

## Core Invariants

1. **100% Safe Rust:** `#![forbid(unsafe_code)]` is enforced workspace-wide. Do not add `unsafe` blocks or FFI bindings.
2. **Zero Default Dependencies:** Default builds of `geos-rs` depend only on Rust `std`. Ecosystem integrations (such as `geo-types`) must remain opt-in Cargo features (`default = []`).
3. **GEOS 3.15.1 Behavioral Parity:** `geos-rs` mirrors upstream C++ GEOS 3.15.1 semantics. Bug fixes to geometric algorithms should include a test comparing against expected C++ GEOS 3.15.1 behavior (WKT/WKB reproducer).
4. **No Panics on Untrusted Input:** Parsers (WKT, WKB/HEXWKB, GeoJSON) and public geometry operations must return `GeosError` rather than panicking on malformed, degenerate, or adversarial inputs.
5. **Documentation Coverage:** `#![warn(missing_docs)]` is enabled at the crate root; all new public items must be documented and pass `RUSTDOCFLAGS="-D warnings" cargo doc`.

## Local Verification Checklist

Before opening a pull request, run:

```sh
cargo fmt --all --check
cargo clippy --workspace --all-targets --all-features --locked -- -D warnings -F unsafe_code
cargo test --workspace --all-features --locked
RUSTDOCFLAGS="-D warnings" cargo doc -p geos-rs --no-deps --all-features --locked
cargo check -p geos-rs --target wasm32-unknown-unknown --locked
```

## Reporting Bugs or GEOS Divergences

When reporting a bug or behavioral discrepancy against C++ GEOS, please include:

- Minimal WKT, WKB/HEXWKB, or GeoJSON input(s)
- The exact `geos-rs` API call and parameters
- Observed `geos-rs` output (or error/panic) vs. expected C++ GEOS 3.15.1 output

For suspected security issues (DoS, unbounded allocation, or panics on untrusted input), please follow [SECURITY.md](SECURITY.md) and report privately via GitHub Security Advisories.

## Licensing

By contributing to `geos-rs`, you agree that your contributions will be licensed under **LGPL-2.1-only**, matching [LICENSE](LICENSE).
