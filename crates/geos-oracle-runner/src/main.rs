//! GEOS 3.15.1 oracle runner binary implementing the geos-oracle-v1 NDJSON contract.

#![forbid(unsafe_code)]

mod capi_ops;
mod dispatch;
mod format;
mod protocol;
mod xmltester_ops;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.iter().any(|arg| arg == "--version") {
        println!("geos-oracle-v1");
    }
}
