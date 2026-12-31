//! Validating, cleaning, and simplifying a polygonal coverage.
//!
//! Run with:
//! ```sh
//! cargo run --example coverage_clean
//! ```

use geos_rs::{
    CoverageCleanParams, CoverageEdgeType, Geometry, GeosResult, OverlapMergeStrategy,
    SnappingDistance,
};

fn main() -> GeosResult<()> {
    // Two adjacent parcels with a tiny sliver overlap along x = 5.
    let dirty_coverage: Geometry = "GEOMETRYCOLLECTION (
        POLYGON ((0 0, 5.05 0, 5.05 10, 0 10, 0 0)),
        POLYGON ((5 0, 10 0, 10 10, 5 10, 5 0))
    )"
    .parse()?;

    let check = dirty_coverage.coverage_is_valid(0.0)?;
    println!("Before cleaning — valid: {}", check.valid);

    let cleaned = dirty_coverage.coverage_clean_with_params(
        CoverageCleanParams::new()
            .with_snapping(SnappingDistance::Auto)?
            .with_overlap_merge_strategy(OverlapMergeStrategy::LongestBorder),
    )?;

    let check_after = cleaned.coverage_is_valid(0.0)?;
    let exterior_edges = cleaned.coverage_edges(CoverageEdgeType::Exterior)?;
    let unified = cleaned.coverage_union()?;

    println!("After cleaning  — valid: {}", check_after.valid);
    println!("Exterior edge length:    {:.2}", exterior_edges.length());
    println!("Coverage union area:     {:.2}", unified.area());
    Ok(())
}
