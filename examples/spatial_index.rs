//! Building an `StrTree` spatial index for bounding-box range queries and nearest-neighbor search.
//!
//! Run with:
//! ```sh
//! cargo run --example spatial_index
//! ```

use geos_rs::{Geometry, GeosResult, StrTree};

fn main() -> GeosResult<()> {
    let cities = [
        ("Alpha", Geometry::point(0.0, 0.0)),
        ("Beta", Geometry::point(10.0, 2.0)),
        ("Gamma", Geometry::point(5.0, 6.0)),
        ("Delta", Geometry::point(25.0, 30.0)),
    ];

    let mut tree: StrTree<(&str, Geometry)> = StrTree::new();
    for (name, geom) in &cities {
        tree.insert(geom, (*name, geom.clone()))?;
    }
    tree.build();

    // Immutable range query on the built tree (safe for concurrent reads).
    let search_window = Geometry::rectangle(-1.0, -1.0, 11.0, 7.0);
    let hits: Vec<&str> = tree
        .query_built_to_vec(&search_window)
        .into_iter()
        .map(|(name, _)| *name)
        .collect();
    println!("Cities inside search window: {hits:?}");

    // Exact nearest-neighbor search using Euclidean distance.
    let target = ("Target", Geometry::point(6.0, 5.0));
    let nearest = tree.nearest_generic_built(&target.1, &target, |a, b| a.1.distance(&b.1));
    if let Some((name, geom)) = nearest {
        println!(
            "Nearest city to (6, 5): {name} (distance = {:.3})",
            geom.distance(&target.1)
        );
    }

    Ok(())
}
