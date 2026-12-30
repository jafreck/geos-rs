#!/usr/bin/env python3
"""Unified benchmark runner, parity verifier, and report generator for geos-rs vs C++ GEOS 3.15.1.

Builds a single shared harness executable (`geos-bench`) linking two thin native engine adapters:
  - cpp:  direct C++17 GEOS 3.15.1 API (`libgeos`)
  - rust: geos-rs (`#![forbid(unsafe_code)]`, zero external deps) via staticlib adapter

Both engines share one CLI, fixture loader, authoritative 47-workload table, timing loop,
multithreaded barrier/work-stealing pool, and JSON emitter to eliminate harness drift.
"""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import math
import os
import platform
import random
import shutil
import statistics
import subprocess
import sys
import time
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
DEFAULT_GEOS_BUILD_MAX = (
    Path(os.environ["GEOS_BUILD_MAX"])
    if "GEOS_BUILD_MAX" in os.environ
    else BENCH_DIR / ".baseline" / "geos-build-max"
)
CORE_GEOM_CATEGORIES = {
    "predicates",
    "overlay",
    "buffer",
    "distance",
    "simplify",
    "construction",
    "triangulation",
    "spatial_index",
    "validation",
}
ENGINES = ("cpp", "rust")
REL_ERR_TOL = 1e-10


def run_cmd(
    cmd: List[str],
    cwd: Optional[Path] = None,
    capture: bool = False,
    env: Optional[Dict[str, str]] = None,
) -> subprocess.CompletedProcess:
    res = subprocess.run(
        cmd,
        cwd=str(cwd) if cwd else None,
        env=env,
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


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_fixtures(fixtures_dir: Path) -> Tuple[bool, str]:
    manifest_path = fixtures_dir / "manifest.json"
    if not manifest_path.exists():
        return False, "manifest.json missing"
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except Exception as exc:
        return False, f"corrupt manifest.json: {exc}"

    if manifest.get("version") != 2:
        return False, f"manifest version {manifest.get('version')} != 2"

    expected_gen_sha = sha256_file(BENCH_DIR / "gen_fixtures.py")
    if manifest.get("generator_sha256") != expected_gen_sha:
        return False, "gen_fixtures.py changed since fixtures were generated"

    files = manifest.get("files", {})
    if not files:
        return False, "manifest has no files"

    for fname, meta in files.items():
        p = fixtures_dir / fname
        if not p.exists():
            return False, f"missing fixture file: {fname}"
        if p.stat().st_size != meta.get("bytes"):
            return False, f"size mismatch for {fname}"
        if sha256_file(p) != meta.get("sha256"):
            return False, f"SHA-256 mismatch for {fname}"

    return True, f"verified {len(files)} fixture files (SHA-256 OK)"


def ensure_fixtures(fixtures_dir: Path) -> str:
    ok, reason = verify_fixtures(fixtures_dir)
    if not ok:
        print(f"[fixtures] Regenerating fixtures ({reason})...")
        run_cmd([sys.executable, str(BENCH_DIR / "gen_fixtures.py"), "--out", str(fixtures_dir)])
        ok2, reason2 = verify_fixtures(fixtures_dir)
        if not ok2:
            raise RuntimeError(f"Fixture verification failed after regeneration: {reason2}")
        print(f"[fixtures] {reason2}")
        return reason2
    print(f"[fixtures] Reusing fixtures in {fixtures_dir}: {reason}")
    return reason


def pick_cxx() -> str:
    if "CXX" in os.environ and os.environ["CXX"].strip():
        return os.environ["CXX"].strip()
    if sys.platform == "darwin" and shutil.which("clang++"):
        return "clang++"
    for cand in ("clang++", "g++", "c++"):
        if shutil.which(cand):
            return cand
    raise RuntimeError("No C++ compiler found (set CXX or install clang++/g++)")


def native_cpu_flag() -> str:
    if platform.machine().lower() in ("arm64", "aarch64"):
        return "-mcpu=native"
    return "-march=native"


def parse_cmake_cache(geos_build: Path) -> Dict[str, str]:
    cache_path = geos_build / "CMakeCache.txt"
    want = {
        "CMAKE_BUILD_TYPE",
        "CMAKE_CXX_COMPILER",
        "CMAKE_CXX_FLAGS",
        "CMAKE_CXX_FLAGS_RELEASE",
        "BUILD_SHARED_LIBS",
    }
    out: Dict[str, str] = {}
    if not cache_path.exists():
        return out
    for line in cache_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line or line.startswith("#") or line.startswith("//") or "=" not in line:
            continue
        lhs, rhs = line.split("=", 1)
        key = lhs.split(":", 1)[0]
        if key in want:
            out[key] = rhs.strip()
    return out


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


def bootstrap_ratio_ci(
    rust_samples: List[float],
    cpp_samples: List[float],
    seed: int = 0x5EED1234,
    n_boot: int = 2000,
) -> Tuple[float, float]:
    """Deterministic 95% percentile bootstrap CI for median(rust) / median(cpp)."""
    if not rust_samples or not cpp_samples:
        return (0.0, 0.0)
    rng = random.Random(seed)
    nr = len(rust_samples)
    nc = len(cpp_samples)
    ratios: List[float] = []
    for _ in range(n_boot):
        rs = sorted(rust_samples[rng.randrange(nr)] for _ in range(nr))
        cs = sorted(cpp_samples[rng.randrange(nc)] for _ in range(nc))
        rm = percentile(rs, 0.50)
        cm = percentile(cs, 0.50)
        if cm > 0.0:
            ratios.append(rm / cm)
    if not ratios:
        return (0.0, 0.0)
    ratios.sort()
    return (percentile(ratios, 0.025), percentile(ratios, 0.975))


def compute_stats(rec: Dict[str, Any]) -> Dict[str, Any]:
    iters = rec["iters_per_sample"]
    ops_per_call = rec["ops_per_call"]
    per_call_ms = sorted((ns / iters) / 1e6 for ns in rec["samples_ns"])
    med_ms = percentile(per_call_ms, 0.50)
    p25_ms = percentile(per_call_ms, 0.25)
    p75_ms = percentile(per_call_ms, 0.75)
    p95_ms = percentile(per_call_ms, 0.95)
    return {
        "n_samples": len(per_call_ms),
        "iters_per_sample": iters,
        "ops_per_call": ops_per_call,
        "median_ms": med_ms,
        "mean_ms": statistics.fmean(per_call_ms),
        "min_ms": per_call_ms[0],
        "max_ms": per_call_ms[-1],
        "p25_ms": p25_ms,
        "p75_ms": p75_ms,
        "iqr_ms": p75_ms - p25_ms,
        "p95_ms": p95_ms,
        "ops_per_sec": (ops_per_call / (med_ms / 1000.0)) if med_ms > 0 else 0.0,
        "samples_ms": per_call_ms,
    }


def check_parity(cpp: Dict[str, Any], rust: Dict[str, Any]) -> Tuple[bool, str, float]:
    c_i, r_i = cpp["checksum_i64"], rust["checksum_i64"]
    c_u, r_u = cpp["checksum_u64"], rust["checksum_u64"]
    c_f, r_f = cpp["checksum_f64"], rust["checksum_f64"]

    notes: List[str] = []
    ok = True
    if c_i != r_i:
        ok = False
        notes.append(f"i64 mismatch: cpp={c_i} rust={r_i}")
    if c_u != r_u:
        ok = False
        notes.append(f"u64 mismatch: cpp={c_u} rust={r_u}")

    denom = max(1.0, abs(c_f), abs(r_f))
    rel_err = abs(c_f - r_f) / denom
    if rel_err > REL_ERR_TOL:
        ok = False
        notes.append(f"f64 mismatch: cpp={c_f:.15g} rust={r_f:.15g} (rel={rel_err:.2e})")

    if ok:
        if c_f != 0.0:
            return True, f"PASS (i64={c_i}, u64={c_u}, f64_rel={rel_err:.1e})", rel_err
        return True, f"PASS (i64={c_i}, u64={c_u})", rel_err
    return False, "FAIL (" + "; ".join(notes) + ")", rel_err


def build_rust_adapter(profile: str) -> Tuple[Path, str]:
    rust_dir = BENCH_DIR / "rust-adapter"
    env = os.environ.copy()
    rustflags_note = ""
    if profile == "max":
        existing = env.get("RUSTFLAGS", "").strip()
        extra = "-C target-cpu=native"
        env["RUSTFLAGS"] = f"{existing} {extra}".strip() if existing else extra
        rustflags_note = f"RUSTFLAGS='{env['RUSTFLAGS']}' "
        cmd = ["cargo", "build", "--profile", "max", "--manifest-path", str(rust_dir / "Cargo.toml")]
        lib_path = rust_dir / "target" / "max" / "libgeos_rs_bench_adapter.a"
    else:
        cmd = ["cargo", "build", "--release", "--manifest-path", str(rust_dir / "Cargo.toml")]
        lib_path = rust_dir / "target" / "release" / "libgeos_rs_bench_adapter.a"
    cmd_str = f"{rustflags_note}{' '.join(cmd)}"
    print(f"[build] rust-adapter ({profile}): {cmd_str}")
    run_cmd(cmd, env=env)
    return lib_path, cmd_str


def build_unified_harness(
    cxx: str,
    geos_build: Path,
    geos_src: Path,
    rust_lib: Path,
    out_bin: Path,
    profile: str,
) -> List[str]:
    out_bin.parent.mkdir(parents=True, exist_ok=True)
    lib_dir = geos_build / "lib"
    build_inc = geos_build / "include"
    src_inc = geos_src / "include"
    harness_dir = BENCH_DIR / "harness"

    cmake_info = parse_cmake_cache(geos_build)
    is_static = cmake_info.get("BUILD_SHARED_LIBS", "").upper() == "OFF" or (
        (lib_dir / "libgeos.a").exists()
        and not (lib_dir / "libgeos.dylib").exists()
        and not (lib_dir / "libgeos.so").exists()
    )

    cmd = [
        cxx,
        "-std=c++17",
        "-O3",
        "-DNDEBUG",
        "-ffp-contract=off",
        "-pthread",
    ]
    if profile == "max":
        cmd += ["-flto", native_cpu_flag()]

    cmd += [
        f"-I{harness_dir}",
        f"-I{build_inc}",
        f"-I{src_inc}",
        str(harness_dir / "main.cpp"),
        str(harness_dir / "cpp_adapter.cpp"),
    ]

    if is_static:
        cmd += [str(lib_dir / "libgeos.a")]
    else:
        cmd += [f"-L{lib_dir}", f"-Wl,-rpath,{lib_dir}", "-lgeos"]

    cmd += [str(rust_lib)]
    if sys.platform != "darwin":
        cmd += ["-ldl", "-lm"]

    cmd += ["-o", str(out_bin)]
    print(f"[build] geos-bench ({profile}, {'static' if is_static else 'shared'}): {' '.join(cmd)}")
    run_cmd(cmd)
    return cmd


def run_engine(
    bin_path: Path,
    engine: str,
    fixtures_dir: Path,
    mode: str,
    warmup: Optional[int],
    samples: Optional[int],
    filt: str,
) -> List[Dict[str, Any]]:
    cmd = [str(bin_path), "--engine", engine, "--fixtures", str(fixtures_dir), "--mode", mode]
    if warmup is not None:
        cmd += ["--warmup", str(warmup)]
    if samples is not None:
        cmd += ["--samples", str(samples)]
    if filt:
        cmd += ["--filter", filt]
    res = run_cmd(cmd, capture=True)
    return [json.loads(line) for line in res.stdout.splitlines() if line.strip()]


def read_linux_cpu_and_mem() -> Tuple[str, Optional[float]]:
    cpu = platform.processor() or platform.machine()
    mem_gb: Optional[float] = None
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.exists():
        for line in cpuinfo.read_text(encoding="utf-8", errors="replace").splitlines():
            if line.lower().startswith("model name") and ":" in line:
                cpu = line.split(":", 1)[1].strip()
                break
    meminfo = Path("/proc/meminfo")
    if meminfo.exists():
        for line in meminfo.read_text(encoding="utf-8", errors="replace").splitlines():
            if line.startswith("MemTotal:"):
                parts = line.split()
                if len(parts) >= 2:
                    mem_gb = round(int(parts[1]) / (1024 * 1024), 1)
                break
    return cpu, mem_gb


def collect_env_info(
    cxx: str,
    profile: str,
    geos_src: Path,
    geos_build: Path,
    bench_bin: Path,
    harness_cmd: List[str],
    rust_cmd_str: str,
    fixture_status: str,
    rounds: int,
) -> Dict[str, Any]:
    if sys.platform == "darwin":
        cpu = cmd_output(["sysctl", "-n", "machdep.cpu.brand_string"])
        mem_gb: Optional[float] = round(int(cmd_output(["sysctl", "-n", "hw.memsize"])) / (1024 ** 3), 1)
        os_ver = cmd_output(["sw_vers", "-productVersion"])
    else:
        cpu, mem_gb = read_linux_cpu_and_mem()
        os_ver = platform.release()

    rustc_v = cmd_output(["rustc", "--version"])
    cxx_v = cmd_output([cxx, "--version"]).splitlines()[0]
    git_sha = cmd_output(["git", "rev-parse", "HEAD"], cwd=REPO_DIR)
    git_branch = cmd_output(["git", "rev-parse", "--abbrev-ref", "HEAD"], cwd=REPO_DIR)
    cpp_v = cmd_output([str(bench_bin), "--engine", "cpp", "--version"])
    rust_v = cmd_output([str(bench_bin), "--engine", "rust", "--version"])

    geos_git_sha = "unknown"
    if (geos_src / ".git").exists():
        try:
            geos_git_sha = cmd_output(["git", "rev-parse", "HEAD"], cwd=geos_src)
        except Exception:
            pass

    cmake_info = parse_cmake_cache(geos_build)
    cmake_summary = (
        f"CMAKE_BUILD_TYPE={cmake_info.get('CMAKE_BUILD_TYPE', 'unknown')}, "
        f"BUILD_SHARED_LIBS={cmake_info.get('BUILD_SHARED_LIBS', 'unknown')}, "
        f"CMAKE_CXX_FLAGS_RELEASE='{cmake_info.get('CMAKE_CXX_FLAGS_RELEASE', '')}', "
        f"CMAKE_CXX_FLAGS='{cmake_info.get('CMAKE_CXX_FLAGS', '')}' "
        "(upstream CMakeLists.txt adds -ffp-contract=off)"
    )

    rust_profile = (
        "max (opt-level=3, lto=fat, codegen-units=1, panic=abort, -C target-cpu=native)"
        if profile == "max"
        else "default --release (opt-level=3, codegen-units=16, lto=false, panic=unwind)"
    )

    return {
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "profile": profile,
        "harness": "unified single binary (benchmarks/harness/main.cpp + C++/Rust EngineVTable adapters)",
        "os": f"{platform.system()} {os_ver} ({platform.machine()})",
        "cpu": cpu,
        "logical_cpus": os.cpu_count(),
        "ram_gib": mem_gb,
        "rustc": rustc_v,
        "cxx": cxx_v,
        "geos_cpp_version": cpp_v,
        "geos_cpp_git_sha": geos_git_sha,
        "geos_cpp_cmake_cache": cmake_summary,
        "geos_rs_version": rust_v,
        "geos_rs_git_sha": git_sha,
        "geos_rs_branch": git_branch,
        "rust_profile": rust_profile,
        "fixtures": fixture_status,
        "interleaved_rounds": rounds,
        "harness_build_cmd": " ".join(harness_cmd),
        "rust_adapter_build_cmd": rust_cmd_str,
    }


def fmt_ms(v: float) -> str:
    if v >= 100.0:
        return f"{v:.1f}"
    if v >= 10.0:
        return f"{v:.2f}"
    if v >= 1.0:
        return f"{v:.3f}"
    return f"{v:.4f}"


def fmt_ratio(ratio: float) -> str:
    if ratio <= 0.0:
        return "n/a"
    if ratio < 1.0:
        return f"{1.0 / ratio:.2f}x faster ({ratio:.2f}x)"
    return f"{ratio:.2f}x slower ({ratio:.2f}x)"


def geomean(vals: List[float]) -> float:
    pos = [v for v in vals if v > 0.0]
    if not pos:
        return 0.0
    return math.exp(sum(math.log(v) for v in pos) / len(pos))


def merge_rounds(round_records: List[List[Dict[str, Any]]]) -> Dict[str, Dict[str, Any]]:
    merged: Dict[str, Dict[str, Any]] = {}
    for records in round_records:
        for rec in records:
            name = rec["name"]
            if name not in merged:
                merged[name] = {**rec, "samples_ns": list(rec["samples_ns"])}
            else:
                prev = merged[name]
                if prev["iters_per_sample"] != rec["iters_per_sample"]:
                    raise RuntimeError(f"iters_per_sample mismatch across rounds for {name}")
                if prev["checksum_i64"] != rec["checksum_i64"] or prev["checksum_u64"] != rec["checksum_u64"]:
                    raise RuntimeError(f"Non-deterministic checksum across rounds for {name}")
                prev["samples_ns"].extend(rec["samples_ns"])
    return merged


def render_markdown(
    mode: str,
    profile: str,
    env_info: Dict[str, Any],
    comparisons: List[Dict[str, Any]],
    all_parity_ok: bool,
    max_f64_rel: float,
) -> str:
    lines: List[str] = []
    lines.append(f"# geos-rs vs C++ GEOS 3.15.1 Performance Benchmark Report ({mode}, profile={profile})")
    lines.append("")
    lines.append("## Environment & Build Configuration")
    lines.append("")
    for k, v in env_info.items():
        lines.append(f"- **{k}**: `{v}`")
    lines.append("")
    lines.append(
        f"## Parity Verification (`cpp == rust`): "
        f"**{'ALL PASS' if all_parity_ok else 'FAILURES DETECTED'}** "
        f"(max `f64` rel err: `{max_f64_rel:.2e}`)"
    )
    lines.append("")

    core_rows = [r for r in comparisons if r["category"] in CORE_GEOM_CATEGORIES]
    io_rows = [r for r in comparisons if r["category"] == "io"]
    mt_rows = [r for r in comparisons if r["category"] == "multithreaded"]

    lines.append("## Headline Summary (Geometric Mean of Median Ratios; `< 1.00x` = Rust Faster)")
    lines.append("")
    lines.append("| Scope | Workloads | Rust / C++ |")
    lines.append("| --- | ---: | --- |")
    for label, subset in (
        ("**Core Computational Geometry (single-threaded)**", core_rows),
        ("I/O (WKT/WKB parse & write)", io_rows),
        ("Multithreaded (1T / 4T / 8T)", mt_rows),
        ("All Workloads Combined", comparisons),
    ):
        if not subset:
            continue
        gm = geomean([r["rust_over_cpp_ratio"] for r in subset])
        lines.append(f"| {label} | {len(subset)} | {fmt_ratio(gm)} |")
    lines.append("")

    cats: Dict[str, List[Dict[str, Any]]] = {}
    for row in comparisons:
        cats.setdefault(row["category"], []).append(row)

    lines.append("## Category Geometric Mean")
    lines.append("")
    lines.append("| Category | Workloads | Rust / C++ |")
    lines.append("| --- | ---: | --- |")
    for cat, rows in cats.items():
        gm = geomean([r["rust_over_cpp_ratio"] for r in rows])
        lines.append(f"| {cat} | {len(rows)} | {fmt_ratio(gm)} |")
    lines.append("")

    lines.append("## Per-Benchmark Results (Median Time per Call)")
    lines.append("")
    lines.append("| Category | Benchmark | C++ (ms) | C++ IQR | Rust (ms) | Rust IQR | Rust / C++ [95% CI] | Parity |")
    lines.append("| --- | --- | ---: | ---: | ---: | ---: | --- | --- |")
    for row in comparisons:
        c = row["cpp_stats"]
        r = row["rust_stats"]
        ratio = row["rust_over_cpp_ratio"]
        ci_lo, ci_hi = row["rust_over_cpp_ci95"]
        badge = "PASS" if row["parity_ok"] else "FAIL"
        lines.append(
            f"| {row['category']} | `{row['name']}` | {fmt_ms(c['median_ms'])} | {fmt_ms(c['iqr_ms'])} | "
            f"{fmt_ms(r['median_ms'])} | {fmt_ms(r['iqr_ms'])} | {ratio:.2f}x [{ci_lo:.2f}–{ci_hi:.2f}] | {badge} |"
        )
    lines.append("")

    by_name = {row["name"]: row for row in comparisons}
    mt_groups = [
        ("Prepared Contains (400k pts)", "mt_prepared_contains"),
        ("Buffer Batch (64 interleaved geoms)", "mt_buffer_batch"),
    ]
    if any(f"{prefix}_1t" in by_name for _, prefix in mt_groups):
        lines.append("## Multithreaded Scaling (1 vs 4 vs 8 Threads)")
        lines.append("")
        lines.append("| Workload | Threads | C++ (ms / scale) | Rust (ms / scale) | Rust / C++ |")
        lines.append("| --- | ---: | ---: | ---: | --- |")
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
                lines.append(
                    f"| {label} | {t} | {fmt_ms(cm)} ({c1 / cm:.2f}x) | "
                    f"{fmt_ms(rm)} ({r1 / rm:.2f}x) | {fmt_ratio(rm / cm)} |"
                )
        lines.append("")

    lines.append("## Detailed Distribution (p95) and Parity Checksums")
    lines.append("")
    lines.append("| Benchmark | Samples | C++ med / IQR / p95 (ms) | Rust med / IQR / p95 (ms) | Parity Details |")
    lines.append("| --- | ---: | --- | --- | --- |")
    for row in comparisons:
        c = row["cpp_stats"]
        r = row["rust_stats"]
        cs = f"{fmt_ms(c['median_ms'])} / {fmt_ms(c['iqr_ms'])} / {fmt_ms(c['p95_ms'])}"
        rs = f"{fmt_ms(r['median_ms'])} / {fmt_ms(r['iqr_ms'])} / {fmt_ms(r['p95_ms'])}"
        lines.append(f"| `{row['name']}` | {r['n_samples']} | {cs} | {rs} | {row['parity_detail']} |")
    lines.append("")
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run unified geos-rs vs C++ GEOS 3.15.1 benchmarks.")
    parser.add_argument("--smoke", action="store_true", help="Fast smoke test + parity verification")
    parser.add_argument(
        "--profile",
        choices=("default", "max"),
        default="default",
        help="Build profile: 'default' (standard release) or 'max' (static full LTO + native CPU + Rust panic=abort)",
    )
    parser.add_argument("--build-only", action="store_true", help="Generate/verify fixtures and compile only")
    parser.add_argument("--skip-build", action="store_true", help="Skip compilation (still verifies fixtures)")
    parser.add_argument(
        "--rounds",
        type=int,
        default=None,
        help="Interleaved A/B rounds (default: 4 full = 2 cpp-first + 2 rust-first, 1 smoke)",
    )
    parser.add_argument("--warmup", type=int, default=None, help="Override warmup count per round")
    parser.add_argument("--samples", type=int, default=None, help="Override sample count per round")
    parser.add_argument("--filter", type=str, default="", help="Substring filter for benchmark names")
    parser.add_argument("--geos-build", type=Path, default=None)
    parser.add_argument("--geos-src", type=Path, default=DEFAULT_GEOS_SRC)
    parser.add_argument("--out-dir", type=Path, default=BENCH_DIR / "results")
    args = parser.parse_args()

    profile = args.profile
    geos_build = args.geos_build or (DEFAULT_GEOS_BUILD_MAX if profile == "max" else DEFAULT_GEOS_BUILD)

    mode = "smoke" if args.smoke else "full"
    rounds = args.rounds if args.rounds is not None else (1 if args.smoke else 4)
    if rounds < 1:
        raise ValueError("--rounds must be >= 1")

    samples_per_round = args.samples
    if samples_per_round is None and not args.smoke and rounds > 1:
        samples_per_round = max(3, math.ceil(20 / rounds))

    fixtures_dir = BENCH_DIR / "fixtures"
    build_subdir = "build-max" if profile == "max" else "build"
    bench_bin = BENCH_DIR / "harness" / build_subdir / "geos-bench"

    cxx = pick_cxx()
    fixture_status = ensure_fixtures(fixtures_dir)

    harness_cmd: List[str] = []
    rust_cmd_str = ""
    if not args.skip_build:
        if not geos_build.exists() or not args.geos_src.exists():
            raise FileNotFoundError(
                f"Missing C++ GEOS 3.15.1 baseline for profile='{profile}' "
                f"(geos_src={args.geos_src}, geos_build={geos_build}). "
                "See benchmarks/README.md to build into benchmarks/.baseline/ or pass --geos-src / --geos-build."
            )
        rust_lib, rust_cmd_str = build_rust_adapter(profile)
        harness_cmd = build_unified_harness(cxx, geos_build, args.geos_src, rust_lib, bench_bin, profile)
        if not args.build_only and not args.smoke:
            time.sleep(1.0)

    if args.build_only:
        print("[done] Build-only complete.")
        return

    env_info = collect_env_info(
        cxx,
        profile,
        args.geos_src,
        geos_build,
        bench_bin,
        harness_cmd,
        rust_cmd_str,
        fixture_status,
        rounds,
    )

    rounds_by_engine: Dict[str, List[List[Dict[str, Any]]]] = {e: [] for e in ENGINES}
    for r_idx in range(rounds):
        order = ENGINES if (r_idx % 2 == 0) else tuple(reversed(ENGINES))
        print(f"[round {r_idx + 1}/{rounds}] Execution order: {' -> '.join(order)}")
        for eng in order:
            print(f"  [run] {eng} ({mode}, samples/round={samples_per_round or 'default'})...")
            recs = run_engine(bench_bin, eng, fixtures_dir, mode, args.warmup, samples_per_round, args.filter)
            rounds_by_engine[eng].append(recs)

    merged = {eng: merge_rounds(rounds_by_engine[eng]) for eng in ENGINES}
    names_cpp = list(merged["cpp"].keys())
    names_rust = list(merged["rust"].keys())
    if names_cpp != names_rust:
        raise RuntimeError(f"Benchmark list mismatch: cpp={names_cpp} vs rust={names_rust}")

    comparisons: List[Dict[str, Any]] = []
    all_parity_ok = True
    max_f64_rel = 0.0
    for idx, name in enumerate(names_cpp):
        c = merged["cpp"][name]
        r = merged["rust"][name]
        ok, detail, rel = check_parity(c, r)
        if rel > max_f64_rel:
            max_f64_rel = rel
        if not ok:
            all_parity_ok = False
        c_stats = compute_stats(c)
        r_stats = compute_stats(r)
        ratio = r_stats["median_ms"] / c_stats["median_ms"] if c_stats["median_ms"] > 0 else 0.0
        ci = bootstrap_ratio_ci(r_stats["samples_ms"], c_stats["samples_ms"], seed=1000 + idx)
        comparisons.append(
            {
                "name": name,
                "category": c["category"],
                "meta": c["meta"],
                "cpp_stats": c_stats,
                "rust_stats": r_stats,
                "rust_over_cpp_ratio": ratio,
                "rust_over_cpp_ci95": list(ci),
                "parity_ok": ok,
                "parity_detail": detail,
                "checksums": {
                    "cpp": {"i64": c["checksum_i64"], "u64": c["checksum_u64"], "f64": c["checksum_f64"]},
                    "rust": {"i64": r["checksum_i64"], "u64": r["checksum_u64"], "f64": r["checksum_f64"]},
                },
            }
        )

    args.out_dir.mkdir(parents=True, exist_ok=True)
    suffix = "" if profile == "default" else f"_{profile}"
    json_path = args.out_dir / f"{mode}{suffix}_results.json"
    md_path = args.out_dir / f"{mode}{suffix}_report.md"

    payload = {
        "mode": mode,
        "profile": profile,
        "env": env_info,
        "all_parity_ok": all_parity_ok,
        "max_f64_rel_err": max_f64_rel,
        "benchmarks": comparisons,
    }
    json_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    md_text = render_markdown(mode, profile, env_info, comparisons, all_parity_ok, max_f64_rel)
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
