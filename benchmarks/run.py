#!/usr/bin/env python3
"""Unified benchmark runner, parity verifier, and report generator for geos-rs vs C++ GEOS 3.15.1."""

from __future__ import annotations

import argparse
import datetime as dt
import json
import math
import os
import platform
import statistics
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

BENCH_DIR = Path(__file__).resolve().parent
REPO_DIR = BENCH_DIR.parent
DEFAULT_GEOS_SRC = (
    Path(os.environ["GEOS_SRC"]) if "GEOS_SRC" in os.environ else BENCH_DIR / ".baseline" / "geos"
)
DEFAULT_GEOS_BUILD = (
    Path(os.environ["GEOS_BUILD"])
    if "GEOS_BUILD" in os.environ
    else BENCH_DIR / ".baseline" / "geos-build"
)


def run_cmd(cmd: List[str], cwd: Optional[Path] = None, capture: bool = False) -> subprocess.CompletedProcess:
    res = subprocess.run(
        cmd,
        cwd=str(cwd) if cwd else None,
        text=True,
        stdout=subprocess.PIPE if capture else None,
        stderr=subprocess.PIPE if capture else None,
    )
    if res.returncode != 0:
        if capture:
            sys.stderr.write(res.stdout or "")
            sys.stderr.write(res.stderr or "")
        raise RuntimeError(f"Command failed ({res.returncode}): {' '.join(cmd)}")
    return res


def cmd_output(cmd: List[str], cwd: Optional[Path] = None) -> str:
    return subprocess.check_output(cmd, cwd=str(cwd) if cwd else None, text=True).strip()


def percentile(sorted_vals: List[float], p: float) -> float:
    if not sorted_vals:
        return 0.0
    if len(sorted_vals) == 1:
        return sorted_vals[0]
    k = (len(sorted_vals) - 1) * p
    lo = math.floor(k)
    hi = math.ceil(k)
    if lo == hi:
        return sorted_vals[lo]
    return sorted_vals[lo] + (sorted_vals[hi] - sorted_vals[lo]) * (k - lo)


def compute_stats(rec: Dict[str, Any]) -> Dict[str, Any]:
    iters = rec["iters_per_sample"]
    ops_per_call = rec["ops_per_call"]
    per_call_ms = sorted((ns / iters) / 1e6 for ns in rec["samples_ns"])
    med_ms = percentile(per_call_ms, 0.50)
    p25_ms = percentile(per_call_ms, 0.25)
    p75_ms = percentile(per_call_ms, 0.75)
    p95_ms = percentile(per_call_ms, 0.95)
    min_ms = per_call_ms[0]
    max_ms = per_call_ms[-1]
    mean_ms = statistics.fmean(per_call_ms)
    ops_per_sec = (ops_per_call / (med_ms / 1000.0)) if med_ms > 0 else 0.0
    return {
        "n_samples": len(per_call_ms),
        "iters_per_sample": iters,
        "ops_per_call": ops_per_call,
        "median_ms": med_ms,
        "mean_ms": mean_ms,
        "min_ms": min_ms,
        "max_ms": max_ms,
        "p25_ms": p25_ms,
        "p75_ms": p75_ms,
        "iqr_ms": p75_ms - p25_ms,
        "p95_ms": p95_ms,
        "ops_per_sec": ops_per_sec,
        "samples_ms": per_call_ms,
    }


def check_parity(name: str, cpp: Dict[str, Any], rust: Dict[str, Any]) -> Tuple[bool, str]:
    c_i, r_i = cpp["checksum_i64"], rust["checksum_i64"]
    c_u, r_u = cpp["checksum_u64"], rust["checksum_u64"]
    c_f, r_f = cpp["checksum_f64"], rust["checksum_f64"]

    notes: List[str] = []
    ok = True

    # For WKT write, u64 is WKT string byte length while i64/f64 are re-parsed coords & area.
    wkt_write = name.startswith("io_wkt_write_")

    if c_i != r_i:
        # Allow tiny coordinate-count diffs only if explicitly noted? No — enforce strict check first!
        ok = False
        notes.append(f"i64 mismatch: cpp={c_i} vs rust={r_i}")

    if not wkt_write:
        if c_u != r_u:
            ok = False
            notes.append(f"u64 mismatch: cpp={c_u} vs rust={r_u}")
    else:
        if c_u != r_u:
            notes.append(f"wkt_len cpp={c_u} rust={r_u} (re-parsed coords & area verified)")

    denom = max(1.0, abs(c_f), abs(r_f))
    rel_err = abs(c_f - r_f) / denom
    if rel_err > 1e-6:
        ok = False
        notes.append(f"f64 mismatch: cpp={c_f:.12g} vs rust={r_f:.12g} (rel={rel_err:.2e})")

    if ok and not notes:
        if c_f != 0.0:
            return True, f"PASS (i64={c_i}, u64={c_u}, f64_rel={rel_err:.1e})"
        return True, f"PASS (i64={c_i}, u64={c_u})"
    if ok:
        return True, "PASS (" + "; ".join(notes) + ")"
    return False, "FAIL (" + "; ".join(notes) + ")"


def build_cpp(geos_build: Path, geos_src: Path, out_bin: Path) -> List[str]:
    out_bin.parent.mkdir(parents=True, exist_ok=True)
    lib_dir = geos_build / "lib"
    capi_inc = geos_build / "capi"
    build_inc = geos_build / "include"
    src_inc = geos_src / "include"
    cpp_src = BENCH_DIR / "cpp-bench" / "main.cpp"

    cmd = [
        "clang++",
        "-std=c++17",
        "-O3",
        "-DNDEBUG",
        "-ffp-contract=off",
        "-pthread",
        f"-I{capi_inc}",
        f"-I{build_inc}",
        f"-I{src_inc}",
        str(cpp_src),
        f"-L{lib_dir}",
        f"-Wl,-rpath,{lib_dir}",
        "-lgeos_c",
        "-o",
        str(out_bin),
    ]
    print(f"[build] C++ baseline: {' '.join(cmd)}")
    run_cmd(cmd)
    return cmd


def build_rust() -> Tuple[Path, List[str]]:
    rust_dir = BENCH_DIR / "rust-bench"
    cmd = ["cargo", "build", "--release", "--manifest-path", str(rust_dir / "Cargo.toml")]
    print(f"[build] Rust geos-rs: {' '.join(cmd)}")
    run_cmd(cmd)
    return rust_dir / "target" / "release" / "geos-rs-bench", cmd


def run_engine(
    bin_path: Path,
    fixtures_dir: Path,
    mode: str,
    warmup: Optional[int],
    samples: Optional[int],
    filt: str,
) -> List[Dict[str, Any]]:
    cmd = [str(bin_path), "--fixtures", str(fixtures_dir), "--mode", mode]
    if warmup is not None:
        cmd += ["--warmup", str(warmup)]
    if samples is not None:
        cmd += ["--samples", str(samples)]
    if filt:
        cmd += ["--filter", filt]
    res = run_cmd(cmd, capture=True)
    records = []
    for line in res.stdout.splitlines():
        line = line.strip()
        if not line:
            continue
        records.append(json.loads(line))
    return records


def collect_env_info(cpp_bin: Path, rust_bin: Path, cpp_cmd: List[str], rust_cmd: List[str]) -> Dict[str, Any]:
    cpu = cmd_output(["sysctl", "-n", "machdep.cpu.brand_string"]) if sys.platform == "darwin" else platform.processor()
    ncpu = os.cpu_count()
    mem_gb = round(int(cmd_output(["sysctl", "-n", "hw.memsize"])) / (1024 ** 3), 1) if sys.platform == "darwin" else None
    os_ver = cmd_output(["sw_vers", "-productVersion"]) if sys.platform == "darwin" else platform.release()
    rustc_v = cmd_output(["rustc", "--version"])
    clang_v = cmd_output(["clang++", "--version"]).splitlines()[0]
    git_sha = cmd_output(["git", "rev-parse", "HEAD"], cwd=REPO_DIR)
    git_branch = cmd_output(["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=REPO_DIR)
    cpp_geos_v = cmd_output([str(cpp_bin), "--version"])
    rust_geos_v = cmd_output([str(rust_bin), "--version"])
    return {
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "os": f"{platform.system()} {os_ver} ({platform.machine()})",
        "cpu": cpu,
        "logical_cpus": ncpu,
        "ram_gib": mem_gb,
        "rustc": rustc_v,
        "clangxx": clang_v,
        "geos_cpp_version": cpp_geos_v,
        "geos_cpp_lib_flags": "-O3 -DNDEBUG -ffp-contract=off (CMake Release)",
        "geos_rs_version": rust_geos_v,
        "geos_rs_git_sha": git_sha,
        "geos_rs_branch": git_branch,
        "rust_profile": "default --release (opt-level=3, codegen-units=16, lto=false)",
        "cpp_bench_build_cmd": " ".join(cpp_cmd),
        "rust_bench_build_cmd": " ".join(rust_cmd),
    }


def fmt_ms(v: float) -> str:
    if v >= 100.0:
        return f"{v:.1f}"
    if v >= 10.0:
        return f"{v:.2f}"
    if v >= 1.0:
        return f"{v:.3f}"
    return f"{v:.4f}"


def fmt_ratio(rust_ms: float, cpp_ms: float) -> str:
    if rust_ms <= 0 or cpp_ms <= 0:
        return "n/a"
    ratio = rust_ms / cpp_ms
    if ratio < 1.0:
        return f"{1.0 / ratio:.2f}x faster ({ratio:.2f}x time)"
    return f"{ratio:.2f}x slower ({ratio:.2f}x time)"


def render_markdown(
    mode: str,
    env_info: Dict[str, Any],
    comparisons: List[Dict[str, Any]],
    all_parity_ok: bool,
) -> str:
    lines: List[str] = []
    lines.append(f"# geos-rs vs C++ GEOS 3.15.1 Performance Benchmark Report ({mode})")
    lines.append("")
    lines.append("## Environment & Build Configuration")
    lines.append("")
    for k, v in env_info.items():
        lines.append(f"- **{k}**: `{v}`")
    lines.append("")
    lines.append(f"## Parity Verification: **{'ALL PASS' if all_parity_ok else 'FAILURES DETECTED'}**")
    lines.append("")
    lines.append("## Summary Table (Median Time per Call)")
    lines.append("")
    lines.append(
        "| Category | Benchmark | C++ GEOS med (ms) | C++ IQR (ms) | Rust geos-rs med (ms) | Rust IQR (ms) | Rust / C++ | Parity |"
    )
    lines.append("|---|---|---:|---:|---:|---:|---|---|")
    for row in comparisons:
        c = row["cpp_stats"]
        r = row["rust_stats"]
        ratio = r["median_ms"] / c["median_ms"] if c["median_ms"] > 0 else 0.0
        rel = f"{1.0 / ratio:.2f}x faster" if 0 < ratio < 1.0 else f"{ratio:.2f}x slower"
        p_badge = "PASS" if row["parity_ok"] else "FAIL"
        lines.append(
            f"| {row['category']} | `{row['name']}` | {fmt_ms(c['median_ms'])} | "
            f"{fmt_ms(c['iqr_ms'])} | {fmt_ms(r['median_ms'])} | {fmt_ms(r['iqr_ms'])} | "
            f"{rel} ({ratio:.2f}x) | {p_badge} |"
        )
    lines.append("")

    # Multithreaded scaling table if present
    by_name = {row["name"]: row for row in comparisons}
    mt_groups = [
        ("Prepared Contains (400k pts)", "mt_prepared_contains"),
        ("Buffer Batch (64 complex geoms)", "mt_buffer_batch"),
    ]
    has_mt = any(f"{prefix}_1t" in by_name for _, prefix in mt_groups)
    if has_mt:
        lines.append("## Multithreaded Scaling (1 vs 4 vs 8 Threads)")
        lines.append("")
        lines.append("| Workload | Threads | C++ med (ms) | C++ Scaling | Rust med (ms) | Rust Scaling | Rust / C++ |")
        lines.append("|---|---:|---:|---:|---:|---:|---|")
        for label, prefix in mt_groups:
            base = by_name.get(f"{prefix}_1t")
            if not base:
                continue
            c1 = base["cpp_stats"]["median_ms"]
            r1 = base["rust_stats"]["median_ms"]
            for t in (1, 4, 8):
                row = by_name.get(f"{prefix}_{t}t")
                if not row:
                    continue
                cm = row["cpp_stats"]["median_ms"]
                rm = row["rust_stats"]["median_ms"]
                c_scale = c1 / cm if cm > 0 else 0.0
                r_scale = r1 / rm if rm > 0 else 0.0
                ratio = rm / cm if cm > 0 else 0.0
                rel = f"{1.0 / ratio:.2f}x faster" if 0 < ratio < 1.0 else f"{ratio:.2f}x slower"
                lines.append(
                    f"| {label} | {t} | {fmt_ms(cm)} | {c_scale:.2f}x | {fmt_ms(rm)} | {r_scale:.2f}x | {rel} |"
                )
        lines.append("")

    # Geometric mean by category
    cats: Dict[str, List[float]] = {}
    all_ratios: List[float] = []
    for row in comparisons:
        cm = row["cpp_stats"]["median_ms"]
        rm = row["rust_stats"]["median_ms"]
        if cm > 0 and rm > 0:
            ratio = rm / cm
            cats.setdefault(row["category"], []).append(ratio)
            all_ratios.append(ratio)

    if all_ratios:
        lines.append("## Category Geometric Mean (Rust Time / C++ Time; < 1.00x = Rust Faster)")
        lines.append("")
        lines.append("| Category | Benchmarks | Geomean (Rust / C++) | Interpretation |")
        lines.append("|---|---:|---:|---|")
        for cat, vals in cats.items():
            gm = math.exp(sum(math.log(v) for v in vals) / len(vals))
            interp = f"Rust {1.0/gm:.2f}x faster" if gm < 1.0 else f"Rust {gm:.2f}x slower"
            lines.append(f"| {cat} | {len(vals)} | {gm:.2f}x | {interp} |")
        overall_gm = math.exp(sum(math.log(v) for v in all_ratios) / len(all_ratios))
        overall_interp = f"Rust {1.0/overall_gm:.2f}x faster" if overall_gm < 1.0 else f"Rust {overall_gm:.2f}x slower"
        lines.append(f"| **Overall** | **{len(all_ratios)}** | **{overall_gm:.2f}x** | **{overall_interp}** |")
        lines.append("")

    lines.append("## Detailed Parity, Throughput & Percentiles")
    lines.append("")
    lines.append(
        "| Benchmark | C++ min / p25 / med / p75 / p95 (ms) | C++ ops/s | Rust min / p25 / med / p75 / p95 (ms) | Rust ops/s | Parity Details |"
    )
    lines.append("|---|---|---:|---|---:|---|")
    for row in comparisons:
        c = row["cpp_stats"]
        r = row["rust_stats"]
        cs = f"{fmt_ms(c['min_ms'])} / {fmt_ms(c['p25_ms'])} / {fmt_ms(c['median_ms'])} / {fmt_ms(c['p75_ms'])} / {fmt_ms(c['p95_ms'])}"
        rs = f"{fmt_ms(r['min_ms'])} / {fmt_ms(r['p25_ms'])} / {fmt_ms(r['median_ms'])} / {fmt_ms(r['p75_ms'])} / {fmt_ms(r['p95_ms'])}"
        lines.append(
            f"| `{row['name']}` | {cs} | {c['ops_per_sec']:,.1f} | {rs} | {r['ops_per_sec']:,.1f} | {row['parity_detail']} |"
        )
    lines.append("")
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run geos-rs vs C++ GEOS 3.15.1 benchmarks.")
    parser.add_argument("--smoke", action="store_true", help="Fast smoke test + parity verification")
    parser.add_argument("--build-only", action="store_true", help="Generate fixtures and compile only")
    parser.add_argument("--skip-build", action="store_true", help="Skip fixture gen & compilation")
    parser.add_argument("--warmup", type=int, default=None, help="Override warmup count")
    parser.add_argument("--samples", type=int, default=None, help="Override sample count")
    parser.add_argument("--filter", type=str, default="", help="Substring filter for benchmark names")
    parser.add_argument("--geos-build", type=Path, default=DEFAULT_GEOS_BUILD)
    parser.add_argument("--geos-src", type=Path, default=DEFAULT_GEOS_SRC)
    parser.add_argument("--out-dir", type=Path, default=BENCH_DIR / "results")
    args = parser.parse_args()

    mode = "smoke" if args.smoke else "full"
    fixtures_dir = BENCH_DIR / "fixtures"
    cpp_bin = BENCH_DIR / "cpp-bench" / "build" / "cpp-bench"
    rust_bin = BENCH_DIR / "rust-bench" / "target" / "release" / "geos-rs-bench"

    cpp_cmd: List[str] = []
    rust_cmd: List[str] = []
    if not args.skip_build:
        if not args.geos_build.exists() or not args.geos_src.exists():
            raise FileNotFoundError(
                f"Missing C++ GEOS 3.15.1 baseline (geos_src={args.geos_src}, geos_build={args.geos_build}). "
                "See benchmarks/README.md to build into benchmarks/.baseline/ or pass --geos-src / --geos-build "
                "(or set GEOS_SRC / GEOS_BUILD)."
            )
        if not (fixtures_dir / "manifest.json").exists():
            print("[fixtures] Generating deterministic fixture pack...")
            run_cmd([sys.executable, str(BENCH_DIR / "gen_fixtures.py"), "--out", str(fixtures_dir)])
        else:
            print(f"[fixtures] Reusing existing fixtures in {fixtures_dir}")
        cpp_cmd = build_cpp(args.geos_build, args.geos_src, cpp_bin)
        rust_bin, rust_cmd = build_rust()

    if args.build_only:
        print("[done] Build-only complete.")
        return

    env_info = collect_env_info(cpp_bin, rust_bin, cpp_cmd, rust_cmd)

    print(f"[run] Executing C++ GEOS 3.15.1 ({mode} mode)...")
    cpp_records = run_engine(cpp_bin, fixtures_dir, mode, args.warmup, args.samples, args.filter)
    print(f"[run] C++ completed ({len(cpp_records)} benchmarks). Executing Rust geos-rs ({mode} mode)...")
    rust_records = run_engine(rust_bin, fixtures_dir, mode, args.warmup, args.samples, args.filter)
    print(f"[run] Rust completed ({len(rust_records)} benchmarks).")

    cpp_by_name = {r["name"]: r for r in cpp_records}
    rust_by_name = {r["name"]: r for r in rust_records}

    if list(cpp_by_name.keys()) != list(rust_by_name.keys()):
        raise RuntimeError(
            f"Benchmark list mismatch: cpp={list(cpp_by_name.keys())} vs rust={list(rust_by_name.keys())}"
        )

    comparisons: List[Dict[str, Any]] = []
    all_parity_ok = True
    for name in cpp_by_name:
        c = cpp_by_name[name]
        r = rust_by_name[name]
        ok, detail = check_parity(name, c, r)
        if not ok:
            all_parity_ok = False
        c_stats = compute_stats(c)
        r_stats = compute_stats(r)
        ratio = r_stats["median_ms"] / c_stats["median_ms"] if c_stats["median_ms"] > 0 else 0.0
        comparisons.append(
            {
                "name": name,
                "category": c["category"],
                "meta": c["meta"],
                "cpp_stats": c_stats,
                "rust_stats": r_stats,
                "rust_over_cpp_ratio": ratio,
                "parity_ok": ok,
                "parity_detail": detail,
                "cpp_checksum": {
                    "i64": c["checksum_i64"],
                    "u64": c["checksum_u64"],
                    "f64": c["checksum_f64"],
                },
                "rust_checksum": {
                    "i64": r["checksum_i64"],
                    "u64": r["checksum_u64"],
                    "f64": r["checksum_f64"],
                },
            }
        )

    args.out_dir.mkdir(parents=True, exist_ok=True)
    json_path = args.out_dir / f"{mode}_results.json"
    md_path = args.out_dir / f"{mode}_report.md"

    payload = {
        "mode": mode,
        "env": env_info,
        "all_parity_ok": all_parity_ok,
        "benchmarks": comparisons,
    }
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    md_text = render_markdown(mode, env_info, comparisons, all_parity_ok)
    md_path.write_text(md_text + "\n", encoding="utf-8")

    print("")
    print(md_text)
    print(f"[saved] JSON: {json_path}")
    print(f"[saved] Markdown: {md_path}")

    if not all_parity_ok:
        print("[ERROR] One or more parity checks FAILED!", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
