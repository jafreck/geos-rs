//! GEOS 3.15.1 oracle runner binary implementing the `geos-oracle-v1` NDJSON contract.

#![forbid(unsafe_code)]

mod capi_ops;
mod dispatch;
mod format;
mod helpers;
mod protocol;
mod xmltester_ops;

use geos_rs::_internal_json as json;

use std::collections::BTreeMap;
use std::io::{self, BufRead, BufReader, BufWriter, ErrorKind, Write};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{mpsc, Mutex};

use crate::json::JsonValue;

use crate::dispatch::process_ndjson_line_to_json;
use crate::protocol::{Response, ORACLE_PROTOCOL_VERSION};

/// Parsed command-line action for `geos-oracle-runner`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum CliAction {
    /// Print protocol version (`geos-oracle-v1`) and exit 0.
    Version,
    /// Print CLI usage and exit 0.
    Help,
    /// Execute NDJSON requests from stdin using `threads` OS worker threads.
    Run { threads: usize },
}

/// Parses command-line arguments (excluding `argv[0]`).
fn parse_cli_args<I, S>(args: I) -> Result<CliAction, String>
where
    I: IntoIterator<Item = S>,
    S: AsRef<str>,
{
    let mut threads: usize = 1;
    let mut iter = args.into_iter();
    while let Some(arg) = iter.next() {
        let arg = arg.as_ref();
        match arg {
            "--version" => return Ok(CliAction::Version),
            "--help" | "-h" => return Ok(CliAction::Help),
            "--threads" => {
                let next = iter
                    .next()
                    .ok_or_else(|| "missing value for --threads".to_owned())?;
                threads = parse_threads_value(next.as_ref())?;
            }
            _ if arg.starts_with("--threads=") => {
                let val = &arg["--threads=".len()..];
                threads = parse_threads_value(val)?;
            }
            other => {
                return Err(format!("unrecognized argument: `{other}`"));
            }
        }
    }
    Ok(CliAction::Run { threads })
}

fn parse_threads_value(raw: &str) -> Result<usize, String> {
    let n: usize = raw
        .parse()
        .map_err(|_| format!("invalid --threads value `{raw}`: expected a positive integer"))?;
    if n == 0 {
        return Err("invalid --threads value `0`: must be >= 1".to_owned());
    }
    Ok(n)
}

/// Processes a non-blank byte slice (already stripped of its single trailing line ending),
/// allowing invalid UTF-8 lines to fail cleanly with `ok:false`.
fn process_trimmed_line_with<F>(trimmed: &[u8], handler: &F) -> String
where
    F: Fn(&str) -> String + Sync,
{
    match std::str::from_utf8(trimmed) {
        Ok(text) => handler(text),
        Err(err) => Response::error(JsonValue::Null, format!("invalid UTF-8 input line: {err}"))
            .to_json_line(),
    }
}

#[inline]
fn strip_line_ending(mut line: &[u8]) -> &[u8] {
    if let Some(rest) = line.strip_suffix(b"\n") {
        line = rest;
    }
    if let Some(rest) = line.strip_suffix(b"\r") {
        line = rest;
    }
    line
}

/// Executes an NDJSON stream with `threads` OS worker threads, emitting one response line
/// per non-blank input line in exact input order.
fn run_stream_with_handler<R, W, F>(
    mut reader: R,
    mut writer: W,
    threads: usize,
    handler: F,
) -> io::Result<()>
where
    R: BufRead + Send,
    W: Write,
    F: Fn(&str) -> String + Sync,
{
    let threads = threads.max(1);
    if threads == 1 {
        let mut buf = Vec::new();
        loop {
            buf.clear();
            let n = reader.read_until(b'\n', &mut buf)?;
            if n == 0 {
                break;
            }
            let trimmed = strip_line_ending(&buf);
            if trimmed.iter().all(|b| b.is_ascii_whitespace()) {
                continue;
            }
            let resp_line = process_trimmed_line_with(trimmed, &handler);
            write_response_line(&mut writer, &resp_line)?;
            writer.flush()?;
        }
        return writer.flush();
    }

    // Bounded input queue keeps memory bounded on huge streams while keeping workers busy.
    let queue_capacity = threads.saturating_mul(16).max(16);
    let (work_tx, work_rx) = mpsc::sync_channel::<(usize, Vec<u8>)>(queue_capacity);
    let (result_tx, result_rx) = mpsc::channel::<(usize, String)>();
    let shared_rx = Mutex::new(Some(work_rx));
    let cancelled = AtomicBool::new(false);
    let handler_ref = &handler;
    let shared_rx_ref = &shared_rx;
    let cancelled_ref = &cancelled;

    let mut read_err: Option<io::Error> = None;
    let mut write_err: Option<io::Error> = None;

    std::thread::scope(|scope| {
        // Spawn N OS worker threads.
        let mut worker_handles = Vec::with_capacity(threads);
        for _ in 0..threads {
            let res_tx = result_tx.clone();
            worker_handles.push(scope.spawn(move || loop {
                if cancelled_ref.load(Ordering::Acquire) {
                    break;
                }
                let job = {
                    let guard = match shared_rx_ref.lock() {
                        Ok(g) => g,
                        Err(poisoned) => poisoned.into_inner(),
                    };
                    match guard.as_ref() {
                        Some(rx) => rx.recv(),
                        None => break,
                    }
                };
                let (seq, trimmed_line) = match job {
                    Ok(item) => item,
                    Err(_) => break,
                };
                let resp_line = process_trimmed_line_with(&trimmed_line, handler_ref);
                if res_tx.send((seq, resp_line)).is_err() {
                    break;
                }
            }));
        }
        // Drop the parent's sender so `result_rx` closes as soon as all workers exit.
        drop(result_tx);

        // Spawn reader thread feeding non-blank lines with monotonic sequence numbers.
        let reader_handle = scope.spawn(move || -> io::Result<()> {
            let mut seq: usize = 0;
            let mut buf = Vec::new();
            loop {
                if cancelled_ref.load(Ordering::Acquire) {
                    break;
                }
                buf.clear();
                let n = reader.read_until(b'\n', &mut buf)?;
                if n == 0 {
                    break;
                }
                let trimmed = strip_line_ending(&buf);
                if trimmed.iter().all(|b| b.is_ascii_whitespace()) {
                    continue;
                }
                let line_bytes = trimmed.to_vec();
                if work_tx.send((seq, line_bytes)).is_err() {
                    break;
                }
                seq = seq.saturating_add(1);
            }
            drop(work_tx);
            Ok(())
        });

        // Reorder-buffered writer on the current thread guarantees exact input order.
        let mut next_seq: usize = 0;
        let mut pending: BTreeMap<usize, String> = BTreeMap::new();

        while let Ok((seq, resp_line)) = result_rx.recv() {
            if seq == next_seq {
                if let Err(err) = write_response_line(&mut writer, &resp_line) {
                    write_err = Some(err);
                    break;
                }
                next_seq = next_seq.saturating_add(1);
                while let Some(queued) = pending.remove(&next_seq) {
                    if let Err(err) = write_response_line(&mut writer, &queued) {
                        write_err = Some(err);
                        break;
                    }
                    next_seq = next_seq.saturating_add(1);
                }
                if write_err.is_some() {
                    break;
                }
                if let Err(err) = writer.flush() {
                    write_err = Some(err);
                    break;
                }
            } else {
                pending.insert(seq, resp_line);
            }
        }

        // Signal cancellation and drop `result_rx` so workers exit cleanly on early write failure.
        if write_err.is_some() {
            cancelled_ref.store(true, Ordering::Release);
        }
        drop(result_rx);

        // Wait for workers to exit, then drop `work_rx` so a full-channel `work_tx.send()`
        // in the reader unblocks immediately instead of deadlocking.
        for handle in worker_handles {
            let _ = handle.join();
        }
        match shared_rx_ref.lock() {
            Ok(mut guard) => {
                let _ = guard.take();
            }
            Err(poisoned) => {
                let _ = poisoned.into_inner().take();
            }
        }

        if let Ok(Err(err)) = reader_handle.join() {
            read_err = Some(err);
        }
    });

    if let Some(err) = write_err {
        return Err(err);
    }
    if let Some(err) = read_err {
        return Err(err);
    }
    writer.flush()
}

fn write_response_line<W: Write>(writer: &mut W, line: &str) -> io::Result<()> {
    writer.write_all(line.as_bytes())?;
    writer.write_all(b"\n")
}

/// Runs the production `geos-oracle-v1` NDJSON stream processor across `threads` OS threads.
fn run_ndjson_stream<R, W>(reader: R, writer: W, threads: usize) -> io::Result<()>
where
    R: BufRead + Send,
    W: Write,
{
    run_stream_with_handler(reader, writer, threads, process_ndjson_line_to_json)
}

fn main() {
    match parse_cli_args(std::env::args().skip(1)) {
        Ok(CliAction::Version) => {
            println!("{ORACLE_PROTOCOL_VERSION}");
        }
        Ok(CliAction::Help) => {
            println!(
                "Usage: geos-oracle-runner [--version] [--threads N]\n\
                 Reads geos-oracle-v1 NDJSON requests from stdin and writes ordered NDJSON responses to stdout."
            );
        }
        Ok(CliAction::Run { threads }) => {
            let stdin = BufReader::new(io::stdin());
            let stdout = BufWriter::new(io::stdout().lock());
            if let Err(err) = run_ndjson_stream(stdin, stdout, threads) {
                if err.kind() != ErrorKind::BrokenPipe {
                    eprintln!("geos-oracle-runner I/O error: {err}");
                    std::process::exit(1);
                }
            }
        }
        Err(msg) => {
            eprintln!("geos-oracle-runner: {msg}");
            std::process::exit(2);
        }
    }
}

#[cfg(test)]
mod tests {
    use std::fmt::Write as _;
    use std::io::Cursor;

    use crate::json::parse_json;
    use geos_rs::io::{WkbWriter, WktReader};

    use super::*;
    use crate::dispatch::test_vectors::build_all_142_valid_requests;
    use crate::protocol::parse_request_line;

    #[test]
    fn cli_argument_parsing_covers_version_threads_and_errors() {
        assert_eq!(
            parse_cli_args::<[&str; 0], _>([]),
            Ok(CliAction::Run { threads: 1 })
        );
        assert_eq!(parse_cli_args(["--version"]), Ok(CliAction::Version));
        assert_eq!(parse_cli_args(["--help"]), Ok(CliAction::Help));
        assert_eq!(
            parse_cli_args(["--threads", "4"]),
            Ok(CliAction::Run { threads: 4 })
        );
        assert_eq!(
            parse_cli_args(["--threads=8"]),
            Ok(CliAction::Run { threads: 8 })
        );

        assert!(parse_cli_args(["--threads", "0"]).is_err());
        assert!(parse_cli_args(["--threads=0"]).is_err());
        assert!(parse_cli_args(["--threads"]).is_err());
        assert!(parse_cli_args(["--threads", "abc"]).is_err());
        assert!(parse_cli_args(["--bogus"]).is_err());
    }

    #[test]
    fn multithreaded_stream_is_byte_identical_and_preserves_input_order() {
        // Build 120 mixed lines (valid requests, malformed requests, blank lines).
        let mut input = String::new();
        for i in 0..120 {
            if i % 15 == 0 {
                input.push_str("\n   \r\n");
            }
            if i % 11 == 0 {
                input.push_str("{broken json\n");
            } else {
                let _ = writeln!(
                    input,
                    r#"{{"id":"item-{i}","op":"test_op","params":{{"idx":{i}}}}}"#
                );
            }
        }

        // Custom handler that introduces deterministic work skew so later items finish earlier,
        // exercising the out-of-order reorder buffer thoroughly.
        let handler = |line: &str| -> String {
            match parse_request_line(line) {
                Ok(req) => {
                    let idx = req.param_i64("idx").unwrap_or(None).unwrap_or(0);
                    let work_iters = ((120 - idx.rem_euclid(120)) * 200) as usize;
                    let mut acc: u64 = 0;
                    for k in 0..work_iters {
                        acc = acc.wrapping_add(k as u64);
                    }
                    std::hint::black_box(acc);
                    Response::int(req.id, idx).to_json_line()
                }
                Err(err) => err.into_response().to_json_line(),
            }
        };

        let mut out_1 = Vec::new();
        run_stream_with_handler(Cursor::new(input.as_bytes()), &mut out_1, 1, handler).unwrap();

        let mut out_4 = Vec::new();
        run_stream_with_handler(Cursor::new(input.as_bytes()), &mut out_4, 4, handler).unwrap();

        let mut out_8 = Vec::new();
        run_stream_with_handler(Cursor::new(input.as_bytes()), &mut out_8, 8, handler).unwrap();

        assert_eq!(out_1, out_4);
        assert_eq!(out_1, out_8);

        let lines: Vec<&str> = std::str::from_utf8(&out_1).unwrap().lines().collect();
        assert_eq!(lines.len(), 120);
        for (i, line) in lines.iter().enumerate() {
            let parsed = parse_json(line).unwrap();
            if i % 11 == 0 {
                assert_eq!(parsed.get("ok").and_then(JsonValue::as_bool), Some(false));
                assert!(parsed.get("id").is_some_and(JsonValue::is_null));
            } else {
                assert_eq!(parsed.get("ok").and_then(JsonValue::as_bool), Some(true));
                assert_eq!(
                    parsed.get("id").and_then(JsonValue::as_str),
                    Some(format!("item-{i}").as_str())
                );
                assert_eq!(
                    parsed.get("value").and_then(JsonValue::as_i64),
                    Some(i as i64)
                );
            }
        }
    }

    #[test]
    fn all_142_ops_stream_threads_1_vs_4_vs_8_byte_identical() {
        let mut lines = build_all_142_valid_requests();
        assert_eq!(lines.len(), 142);

        // Add HEXWKB auto-detected, GeoJSON explicit, FIXED precision, and error lines.
        let poly = WktReader::new()
            .read("POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))")
            .unwrap();
        let hex = WkbWriter::new().write_hex(&poly).unwrap();
        lines.push(format!(
            r#"{{"id":"extra-hex","op":"getcentroid","a":"{hex}"}}"#
        ));
        lines.push(
            r#"{"id":"extra-gj","op":"isvalid","a":"{\"type\":\"Point\",\"coordinates\":[1,2]}","formatA":"geojson"}"#
                .to_owned(),
        );
        lines.push(
            r#"{"id":"extra-fixed","op":"intersection","a":"POLYGON ((0.1 0.1, 10.1 0.1, 10.1 10.1, 0.1 10.1, 0.1 0.1))","b":"POLYGON ((5.1 5.1, 15.1 5.1, 15.1 15.1, 5.1 15.1, 5.1 5.1))","precision":{"type":"FIXED","scale":1.0}}"#
                .to_owned(),
        );
        lines.push(r#"{"id":"extra-unknown","op":"no_such_op"}"#.to_owned());

        let mut input = String::new();
        for (idx, line) in lines.iter().enumerate() {
            if idx % 20 == 0 {
                input.push_str("\n   \r\n");
            }
            input.push_str(line);
            if idx % 3 == 0 {
                input.push_str("\r\n");
            } else {
                input.push('\n');
            }
        }

        let mut out_1 = Vec::new();
        run_ndjson_stream(Cursor::new(input.as_bytes()), &mut out_1, 1).unwrap();

        let mut out_4_a = Vec::new();
        run_ndjson_stream(Cursor::new(input.as_bytes()), &mut out_4_a, 4).unwrap();

        let mut out_4_b = Vec::new();
        run_ndjson_stream(Cursor::new(input.as_bytes()), &mut out_4_b, 4).unwrap();

        let mut out_8 = Vec::new();
        run_ndjson_stream(Cursor::new(input.as_bytes()), &mut out_8, 8).unwrap();

        assert_eq!(
            out_1, out_4_a,
            "--threads 4 must be byte-identical to --threads 1"
        );
        assert_eq!(
            out_4_a, out_4_b,
            "--threads 4 must be deterministic across runs"
        );
        assert_eq!(
            out_1, out_8,
            "--threads 8 must be byte-identical to --threads 1"
        );

        let out_lines: Vec<&str> = std::str::from_utf8(&out_1).unwrap().lines().collect();
        assert_eq!(out_lines.len(), lines.len());

        // First 142 + 3 valid extra requests must all succeed; final unknown op returns ok:false.
        for (idx, out_line) in out_lines.iter().enumerate() {
            let parsed = parse_json(out_line).unwrap();
            if idx + 1 == out_lines.len() {
                assert_eq!(parsed.get("ok").and_then(JsonValue::as_bool), Some(false));
                assert_eq!(
                    parsed.get("id").and_then(JsonValue::as_str),
                    Some("extra-unknown")
                );
            } else {
                assert_eq!(
                    parsed.get("ok").and_then(JsonValue::as_bool),
                    Some(true),
                    "expected ok:true for line #{idx}: {out_line}"
                );
            }
        }
    }

    #[test]
    fn invalid_utf8_line_returns_clean_error_and_continues() {
        let mut raw_input = Vec::new();
        raw_input.extend_from_slice(b"{\"id\":\"a\",\"op\":\"isvalid\",\"a\":\"POINT (1 2)\"}\n");
        raw_input.extend_from_slice(&[0xFF, 0xFE, b'\n']);
        raw_input.extend_from_slice(b"{\"id\":\"b\",\"op\":\"isvalid\",\"a\":\"POINT (3 4)\"}\n");

        let mut out_1 = Vec::new();
        run_ndjson_stream(Cursor::new(&raw_input), &mut out_1, 1).unwrap();
        let mut out_4 = Vec::new();
        run_ndjson_stream(Cursor::new(&raw_input), &mut out_4, 4).unwrap();
        assert_eq!(out_1, out_4);

        let text = String::from_utf8(out_1).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines.len(), 3);

        let r0 = parse_json(lines[0]).unwrap();
        assert_eq!(r0.get("id").and_then(JsonValue::as_str), Some("a"));
        assert_eq!(r0.get("ok").and_then(JsonValue::as_bool), Some(true));

        let r1 = parse_json(lines[1]).unwrap();
        assert!(r1.get("id").is_some_and(JsonValue::is_null));
        assert_eq!(r1.get("ok").and_then(JsonValue::as_bool), Some(false));
        assert!(r1
            .get("error")
            .and_then(JsonValue::as_str)
            .unwrap()
            .contains("UTF-8"));

        let r2 = parse_json(lines[2]).unwrap();
        assert_eq!(r2.get("id").and_then(JsonValue::as_str), Some("b"));
        assert_eq!(r2.get("ok").and_then(JsonValue::as_bool), Some(true));
    }

    #[test]
    fn malformed_inputs_and_oom_bombs_never_panic_across_threads() {
        let deep_wkt = format!(
            "{}POINT (0 0){}",
            "GEOMETRYCOLLECTION (".repeat(105),
            ")".repeat(105)
        );
        let mut deep_hex = String::new();
        for _ in 0..105 {
            deep_hex.push_str("010700000001000000");
        }
        deep_hex.push_str("010100000000000000000000000000000000000000");

        let deep_geojson = format!("{}{}", "[".repeat(505), "]".repeat(505));
        let deep_req_json = format!(
            r#"{{"id":"deep-req","op":"isvalid","params":{{"x":{}{}}}}}"#,
            "[".repeat(505),
            "]".repeat(505)
        );

        let error_lines: Vec<String> = vec![
            "{malformed json".to_owned(),
            "[1, 2, 3]".to_owned(),
            r#"{"id":"no-op"}"#.to_owned(),
            r#"{"id":"empty-op","op":""}"#.to_owned(),
            r#"{"id":"unknown-op","op":"does_not_exist"}"#.to_owned(),
            r#"{"id":"bad-fmt","op":"isvalid","a":"POINT (0 0)","formatA":"xml"}"#.to_owned(),
            r#"{"id":"bad-prec","op":"isvalid","a":"POINT (0 0)","precision":{"type":"BOGUS"}}"#.to_owned(),
            r#"{"id":"bad-wkt","op":"isvalid","a":"POINT (1"}"#.to_owned(),
            r#"{"id":"bad-wkt-ring","op":"isvalid","a":"POLYGON ((0 0, 1 0))"}"#.to_owned(),
            r#"{"id":"bad-hex-odd","op":"isvalid","a":"01010","formatA":"hexwkb"}"#.to_owned(),
            r#"{"id":"bad-hex-chars","op":"isvalid","a":"01ZZ000000","formatA":"hexwkb"}"#.to_owned(),
            // OOM-bomb HEXWKB counts (NDR and XDR)
            r#"{"id":"oom-wkb-ls","op":"isvalid","a":"0102000000FFFFFFFF","formatA":"hexwkb"}"#.to_owned(),
            r#"{"id":"oom-wkb-poly","op":"isvalid","a":"0103000000FFFFFFFF","formatA":"hexwkb"}"#.to_owned(),
            r#"{"id":"oom-wkb-gc","op":"isvalid","a":"0107000000FFFFFFFF","formatA":"hexwkb"}"#.to_owned(),
            r#"{"id":"oom-wkb-be","op":"isvalid","a":"0000000002FFFFFFFF","formatA":"hexwkb"}"#.to_owned(),
            // OOM-bomb grid dimensions
            r#"{"id":"oom-grid","op":"grid_intersection_fractions","a":"POLYGON ((0 0, 10 0, 10 10, 0 10, 0 0))","params":{"xmin":0,"ymin":0,"xmax":10,"ymax":10,"nx":100000,"ny":100000}}"#.to_owned(),
            // Malformed GeoJSON
            r#"{"id":"bad-gj-json","op":"isvalid","a":"{not json","formatA":"geojson"}"#.to_owned(),
            r#"{"id":"bad-gj-type","op":"isvalid","a":"{\"type\":\"Polygon\",\"coordinates\":\"bad\"}","formatA":"geojson"}"#.to_owned(),
            // Nesting limits (>100 WKT/WKB, >500 GeoJSON/JSON)
            format!(r#"{{"id":"nest-wkt","op":"isvalid","a":"{deep_wkt}"}}"#),
            format!(r#"{{"id":"nest-wkb","op":"isvalid","a":"{deep_hex}","formatA":"hexwkb"}}"#),
            format!(r#"{{"id":"nest-gj","op":"isvalid","a":"{deep_geojson}","formatA":"geojson"}}"#),
            deep_req_json,
            // Invalid operation parameters
            r#"{"id":"bad-buf","op":"buffer","a":"POINT (0 0)","params":{"distance":"NaN"}}"#.to_owned(),
            r#"{"id":"bad-strtree","op":"strtree_scenario","geoms":["POINT (0 0)"],"params":{"nodeCapacity":1}}"#.to_owned(),
        ];

        let mut input = String::new();
        for line in &error_lines {
            input.push_str(line);
            input.push('\n');
        }
        // Trailing valid request verifies the stream never aborts on errors.
        input.push_str(r#"{"id":"tail-ok","op":"distance","a":"POINT (0 0)","b":"POINT (3 4)"}"#);
        input.push('\n');

        let mut out_1 = Vec::new();
        run_ndjson_stream(Cursor::new(input.as_bytes()), &mut out_1, 1).unwrap();
        let mut out_4 = Vec::new();
        run_ndjson_stream(Cursor::new(input.as_bytes()), &mut out_4, 4).unwrap();
        assert_eq!(out_1, out_4);

        let lines: Vec<&str> = std::str::from_utf8(&out_1).unwrap().lines().collect();
        assert_eq!(lines.len(), error_lines.len() + 1);

        for (idx, line) in lines[..error_lines.len()].iter().enumerate() {
            let val = parse_json(line).unwrap();
            assert_eq!(
                val.get("ok").and_then(JsonValue::as_bool),
                Some(false),
                "expected ok:false for adversarial input #{idx}: {line}"
            );
            assert!(
                val.get("error")
                    .and_then(JsonValue::as_str)
                    .is_some_and(|s| !s.is_empty()),
                "expected non-empty error string for #{idx}: {line}"
            );
        }

        let tail = parse_json(lines[error_lines.len()]).unwrap();
        assert_eq!(tail.get("id").and_then(JsonValue::as_str), Some("tail-ok"));
        assert_eq!(tail.get("ok").and_then(JsonValue::as_bool), Some(true));
        assert_eq!(tail.get("value").and_then(JsonValue::as_f64), Some(5.0));
    }

    #[test]
    fn broken_pipe_early_exit_does_not_deadlock_multithreaded_stream() {
        struct FailAfterOneLine {
            lines_written: usize,
        }

        impl Write for FailAfterOneLine {
            fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
                if self.lines_written >= 1 {
                    return Err(io::Error::new(
                        ErrorKind::BrokenPipe,
                        "simulated broken pipe",
                    ));
                }
                if buf.contains(&b'\n') {
                    self.lines_written += 1;
                }
                Ok(buf.len())
            }

            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }

        // More lines than `queue_capacity` (4 * 16 = 64) so reader blocks on `work_tx.send`.
        let mut input = String::new();
        for i in 0..200 {
            let _ = writeln!(input, r#"{{"id":{i},"op":"isvalid","a":"POINT ({i} 0)"}}"#);
        }

        let writer = FailAfterOneLine { lines_written: 0 };
        let err = run_ndjson_stream(Cursor::new(input.as_bytes()), writer, 4).unwrap_err();
        assert_eq!(err.kind(), ErrorKind::BrokenPipe);
    }

    #[test]
    fn scaling_smoke_tests_strtree_prepared_grid_triangulation_and_dbscan() {
        // 1. 5,000-item STRtree scenario with removals, window queries, and nearest queries
        let strtree_geoms: Vec<String> = (0..5_000)
            .map(|i| {
                let x = (i % 100) as f64;
                let y = (i / 100) as f64;
                format!(r#""POINT ({x} {y})""#)
            })
            .collect();
        let strtree_req = format!(
            r#"{{"id":"scale-strtree","op":"strtree_scenario","geoms":[{}],"params":{{"nodeCapacity":10,"removes":[0,2500,4999],"queries":["POLYGON ((10 10, 20 10, 20 20, 10 20, 10 10))"],"nearestQueries":["POINT (50.2 25.1)"]}}}}"#,
            strtree_geoms.join(",")
        );

        // 2. 2,000-vertex polygon with 5 holes + prepared_batch of 1,000 queries
        let mut poly_wkt = String::from("POLYGON ((");
        let outer_n = 1_900_usize;
        for i in 0..=outer_n {
            let idx = i % outer_n;
            let angle = 2.0 * std::f64::consts::PI * (idx as f64) / (outer_n as f64);
            let x = 100.0 + 90.0 * angle.cos();
            let y = 100.0 + 90.0 * angle.sin();
            if i > 0 {
                poly_wkt.push_str(", ");
            }
            let _ = write!(poly_wkt, "{x:.6} {y:.6}");
        }
        poly_wkt.push(')');
        let hole_centers = [
            (60.0, 60.0),
            (140.0, 60.0),
            (140.0, 140.0),
            (60.0, 140.0),
            (100.0, 100.0),
        ];
        let hole_n = 20_usize;
        for (cx, cy) in hole_centers {
            poly_wkt.push_str(", (");
            for i in 0..=hole_n {
                let idx = i % hole_n;
                // Clockwise hole ring
                let angle = -2.0 * std::f64::consts::PI * (idx as f64) / (hole_n as f64);
                let x = cx + 10.0 * angle.cos();
                let y = cy + 10.0 * angle.sin();
                if i > 0 {
                    poly_wkt.push_str(", ");
                }
                let _ = write!(poly_wkt, "{x:.6} {y:.6}");
            }
            poly_wkt.push(')');
        }
        poly_wkt.push(')');

        let batch_queries: Vec<String> = (0..1_000)
            .map(|i| {
                let x = ((i * 37) % 200) as f64;
                let y = ((i * 53) % 200) as f64;
                format!(r#""POINT ({x} {y})""#)
            })
            .collect();
        let batch_xy: Vec<String> = (0..1_000)
            .map(|i| {
                let x = ((i * 37) % 200) as f64;
                let y = ((i * 53) % 200) as f64;
                format!("[{x},{y}]")
            })
            .collect();
        let prepared_req = format!(
            r#"{{"id":"scale-prepared","op":"prepared_batch","a":"{poly_wkt}","params":{{"queries":[{}],"xyQueries":[{}]}}}}"#,
            batch_queries.join(","),
            batch_xy.join(",")
        );

        // 3. 400-cell (20x20) grid subdivision, fractions, and polygonal coverage
        let grid_sub_req = r#"{"id":"scale-grid-sub","op":"subdivide_by_grid","a":"POLYGON ((0 0, 20 0, 20 20, 0 20, 0 0))","params":{"xmin":0,"ymin":0,"xmax":20,"ymax":20,"nx":20,"ny":20,"includeExterior":false}}"#.to_owned();
        let grid_frac_req = r#"{"id":"scale-grid-frac","op":"grid_intersection_fractions","a":"POLYGON ((0 0, 20 0, 20 20, 0 20, 0 0))","params":{"xmin":0,"ymin":0,"xmax":20,"ymax":20,"nx":20,"ny":20}}"#.to_owned();
        let mut grid_cells = Vec::with_capacity(400);
        for r in 0..20 {
            for c in 0..20 {
                let x0 = c;
                let y0 = r;
                let x1 = c + 1;
                let y1 = r + 1;
                grid_cells.push(format!(
                    "POLYGON (({x0} {y0}, {x1} {y0}, {x1} {y1}, {x0} {y1}, {x0} {y0}))"
                ));
            }
        }
        let cov_grid_wkt = format!("GEOMETRYCOLLECTION ({})", grid_cells.join(", "));
        let cov_valid_req =
            format!(r#"{{"id":"scale-cov-valid","op":"coverage_is_valid","a":"{cov_grid_wkt}"}}"#);
        let cov_union_req =
            format!(r#"{{"id":"scale-cov-union","op":"coverage_union","a":"{cov_grid_wkt}"}}"#);

        // 4. 1,500-point Delaunay triangulation, Voronoi diagram, & DBSCAN clustering
        let pt_count: usize = 1_500;
        let mut mpt_coords = Vec::with_capacity(pt_count);
        let mut gc_pts = Vec::with_capacity(pt_count);
        for i in 0..pt_count {
            // Deterministic quasi-grid with slight jitter to avoid extreme collinearity.
            let col = (i % 50) as f64;
            let row = (i / 50) as f64;
            let jx = (((i * 17) % 11) as f64) * 0.03;
            let jy = (((i * 29) % 13) as f64) * 0.03;
            let x = col * 2.0 + jx;
            let y = row * 2.0 + jy;
            mpt_coords.push(format!("({x:.3} {y:.3})"));
            gc_pts.push(format!("POINT ({x:.3} {y:.3})"));
        }
        let delaunay_req = format!(
            r#"{{"id":"scale-delaunay","op":"delaunay_triangulation","a":"MULTIPOINT ({})","params":{{"onlyEdges":true}}}}"#,
            mpt_coords.join(", ")
        );
        let voronoi_req = format!(
            r#"{{"id":"scale-voronoi","op":"voronoi_diagram","a":"MULTIPOINT ({})","params":{{"onlyEdges":true}}}}"#,
            mpt_coords.join(", ")
        );
        let dbscan_req = format!(
            r#"{{"id":"scale-dbscan","op":"cluster_dbscan","a":"GEOMETRYCOLLECTION ({})","params":{{"eps":2.5,"minPoints":4}}}}"#,
            gc_pts.join(", ")
        );

        let stream = format!(
            "{strtree_req}\n{prepared_req}\n{grid_sub_req}\n{grid_frac_req}\n{cov_valid_req}\n{cov_union_req}\n{delaunay_req}\n{voronoi_req}\n{dbscan_req}\n"
        );

        let mut out_1 = Vec::new();
        run_ndjson_stream(Cursor::new(stream.as_bytes()), &mut out_1, 1).unwrap();
        let mut out_4 = Vec::new();
        run_ndjson_stream(Cursor::new(stream.as_bytes()), &mut out_4, 4).unwrap();
        assert_eq!(out_1, out_4);

        let responses: Vec<JsonValue> = std::str::from_utf8(&out_1)
            .unwrap()
            .lines()
            .map(|l| parse_json(l).unwrap())
            .collect();
        assert_eq!(responses.len(), 9);
        for resp in &responses {
            assert_eq!(
                resp.get("ok").and_then(JsonValue::as_bool),
                Some(true),
                "scaling smoke request failed: {resp}"
            );
        }

        // Verify key invariants on each scaling result
        let st_val = responses[0].get("value").unwrap();
        assert_eq!(
            st_val
                .get("remaining")
                .and_then(JsonValue::as_array)
                .map(<[_]>::len),
            Some(4_997)
        );
        let pb_val = responses[1].get("value").unwrap();
        assert_eq!(
            pb_val
                .get("contains")
                .and_then(JsonValue::as_array)
                .map(<[_]>::len),
            Some(1_000)
        );
        assert_eq!(
            pb_val.get("contains"),
            pb_val.get("containsXY"),
            "prepared_batch contains and containsXY must match"
        );
        let frac_arr = responses[3]
            .get("value")
            .and_then(JsonValue::as_array)
            .unwrap();
        assert_eq!(frac_arr.len(), 400);
        assert_eq!(
            responses[4]
                .get("value")
                .and_then(|v| v.get("valid"))
                .and_then(JsonValue::as_bool),
            Some(true)
        );
        let cov_union_wkt = responses[5].get("wkt").and_then(JsonValue::as_str).unwrap();
        let cov_union_geom = WktReader::new().read(cov_union_wkt).unwrap();
        assert!((cov_union_geom.area() - 400.0).abs() < 1e-10);
        let db_val = responses[8].get("value").unwrap();
        assert_eq!(
            db_val
                .get("assignments")
                .and_then(JsonValue::as_array)
                .map(<[_]>::len),
            Some(pt_count)
        );
    }
}
