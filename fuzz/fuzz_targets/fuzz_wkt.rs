#![no_main]

use geos_rs::{WkbWriter, WktReader, WktWriter};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    if let Ok(s) = std::str::from_utf8(data) {
        if let Ok(g) = WktReader::new().read(s) {
            let _ = WktWriter::new().write(&g);
            let _ = WkbWriter::new().write(&g);
        }
        let _ = WktReader::new().with_fix_structure(true).read(s);
    }
});
