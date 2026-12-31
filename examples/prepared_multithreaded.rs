//! Concurrent point-in-polygon queries using `OwnedPreparedGeometry` across threads.
//!
//! Run with:
//! ```sh
//! cargo run --example prepared_multithreaded
//! ```

use std::sync::Arc;

use geos_rs::{Geometry, GeosResult, OwnedPreparedGeometry};

fn main() -> GeosResult<()> {
    // Polygon with a central hole.
    let region: Geometry =
        "POLYGON ((0 0, 100 0, 100 100, 0 100, 0 0), (30 30, 30 70, 70 70, 70 30, 30 30))"
            .parse()?;

    // OwnedPreparedGeometry is 'static + Send + Sync and can be shared via Arc.
    let prepared: Arc<OwnedPreparedGeometry> = Arc::new(region.into_prepared()?);

    let num_threads = 4usize;
    let total_hits: usize = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..num_threads)
            .map(|tid| {
                let pg = Arc::clone(&prepared);
                scope.spawn(move || {
                    let mut hits = 0usize;
                    let y_start = tid * 25;
                    let y_end = y_start + 25;
                    for y in y_start..y_end {
                        for x in 0..100 {
                            if pg.contains_xy(x as f64 + 0.5, y as f64 + 0.5).unwrap() {
                                hits += 1;
                            }
                        }
                    }
                    hits
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).sum()
    });

    // 100x100 outer square minus 40x40 hole = 8,400 interior grid cell centers.
    println!("Points inside region across {num_threads} threads: {total_hits}");
    assert_eq!(total_hits, 8_400);
    Ok(())
}
