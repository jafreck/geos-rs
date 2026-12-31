#![no_main]

use geos_rs::{GeoJsonReader, GeoJsonWriter};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    if let Ok(s) = std::str::from_utf8(data) {
        let reader = GeoJsonReader::new();
        let writer = GeoJsonWriter::new();
        if let Ok(g) = reader.read(s) {
            let _ = writer.write(&g);
        }
        if let Ok(fc) = reader.read_features(s) {
            let _ = writer.write_feature_collection(&fc);
        }
    }
});
