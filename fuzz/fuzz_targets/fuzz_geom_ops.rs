#![no_main]

use geos_rs::{Geometry, WkbReader, WktReader};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let geom = match WkbReader::new().read(data) {
        Ok(g) => g,
        Err(_) => match std::str::from_utf8(data) {
            Ok(s) => match WktReader::new().read(s) {
                Ok(g) => g,
                Err(_) => return,
            },
            Err(_) => return,
        },
    };

    // Cap geometry complexity so libFuzzer explores diverse topologies quickly.
    if geom.num_points() > 256 || geom.num_geometries() > 64 {
        return;
    }

    let square = Geometry::rectangle(0.0, 0.0, 10.0, 10.0);
    let _ = geom.is_valid();
    let _ = geom.is_simple();
    let _ = geom.make_valid();
    let _ = geom.convex_hull();
    let _ = geom.simplify(0.25);
    let _ = geom.centroid();
    let _ = geom.intersects(&square);
    let _ = geom.intersection(&square);
    let _ = geom.buffer(0.5, 4);
    let _ = geom.distance(&square);
    let _ = geom.to_wkt();
    let _ = geom.to_wkb();
    let _ = geom.to_geojson();
});
