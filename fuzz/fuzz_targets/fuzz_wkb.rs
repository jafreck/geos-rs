#![no_main]

use geos_rs::{WkbReader, WkbWriter, WktWriter};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    if let Ok(g) = WkbReader::new().read(data) {
        let _ = WktWriter::new().write(&g);
        let _ = WkbWriter::new().write(&g);
    }
    let _ = WkbReader::new().with_fix_structure(true).read(data);
    if let Ok(s) = std::str::from_utf8(data) {
        let _ = WkbReader::new().read_hex(s);
    }
});
