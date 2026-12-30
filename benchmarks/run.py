#!/usr/bin/env python3
"""Unified benchmark runner, 3-way parity verifier, and report generator for geos-rs vs C++ GEOS 3.15.1.

Compares three native in-process engines on SHA-256-verified, bit-identical fixtures:
  - cpp_capi:   C++17 linked against libgeos_c (official stable GEOS C-API)
  - cpp_native: C++17 linked directly against libgeos (direct geos::* C++ API)
  - rust:       geos-rs (--release, #![forbid(unsafe_code)], zero external deps)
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
ENGINES = ("cpp_capi", "cpp_native", "rust")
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
        actual_sha = sha256_file(p)
        if actual_sha != meta.get("sha256"):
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


def check_three_way_parity(
    name: str,
    capi: Dict[str, Any],
    native: Dict[str, Any],
    rust: Dict[str, Any],
) -> Tuple[bool, str, float]:
    notes: List[str] = []
    ok = True

    c_i, n_i, r_i = capi["checksum_i64"], native["checksum_i64"], rust["checksum_i64"]
    c_u, n_u, r_u = capi["checksum_u64"], native["checksum_u64"], rust["checksum_u64"]
    c_f, n_f, r_f = capi["checksum_f64"], native["checksum_f64"], rust["checksum_f64"]

    if not (c_i == n_i == r_i):
        ok = False
        notes.append(f"i64 mismatch: capi={c_i} native={n_i} rust={r_i}")

    if not (c_u == n_u == r_u):
        ok = False
        notes.append(f"u64 mismatch: capi={c_u} native={n_u} rust={r_u}")

    max_rel = 0.0
    for label, a, b in (("capi_vs_rust", c_f, r_f), ("native_vs_rust", n_f, r_f), ("capi_vs_native", c_f, n_f)):
        denom = max(1.0, abs(a), abs(b))
        rel_err = abs(a - b) / denom
        if rel_err > max_rel:
            max_rel = rel_err
        if rel_err > REL_ERR_TOL:
            ok = False
            notes.append(f"f64 {label}: {a:.15g} vs {b:.15g} (rel={rel_err:.2e})")

    if ok:
        if c_f != 0.0:
            return True, f"PASS (i64={c_i}, u64={c_u}, max_f64_rel={max_rel:.1e})", max_rel
        return True, f"PASS (i64={c_i}, u64={c_u})", max_rel
    return False, "FAIL (" + "; ".join(notes) + ")", max_rel


def native_cpu_flag() -> str:
    mach = platform.machine().lower()
    if mach in ("arm64", "aarch64"):
        return "-mcpu=native"
    return "-march=native"


def build_cpp_target(
    cxx: str,
    geos_build: Path,
    geos_src: Path,
    cpp_src: Path,
    out_bin: Path,
    link_lib: str,
    profile: str,
) -> List[str]:
    out_bin.parent.mkdir(parents=True, exist_ok=True)
    lib_dir = geos_build / "lib"
    capi_inc = geos_build / "capi"
    build_inc = geos_build / "include"
    src_inc = geos_src / "include"

    cmake_info = parse_cmake_cache(geos_build)
    is_static = cmake_info.get("BUILD_SHARED_LIBS", "").upper() == "OFF" or (
        (lib_dir / "libgeos.a").exists() and not (lib_dir / "libgeos.dylib").exists() and not (lib_dir / "libgeos.so").exists()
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
        f"-I{capi_inc}",
        f"-I{build_inc}",
        f"-I{src_inc}",
        str(cpp_src),
    ]

    if is_static:
        if link_lib == "geos_c":
            cmd += [str(lib_dir / "libgeos_c.a"), str(lib_dir / "libgeos.a")]
        else:
            cmd += [str(lib_dir / "libgeos.a")]
        if sys.platform != "darwin":
            cmd += ["-lm"]
    else:
        cmd += [
            f"-L{lib_dir}",
            f"-Wl,-rpath,{lib_dir}",
            f"-l{link_lib}",
        ]

    cmd += ["-o", str(out_bin)]
    print(f"[build] {out_bin.name} ({profile}, {'static' if is_static else 'shared'}): {' '.join(cmd)}")
    run_cmd(cmd)
    return cmd


def build_rust(profile: str) -> Tuple[Path, List[str], str]:
    rust_dir = BENCH_DIR / "rust-bench"
    env = os.environ.copy()
    rustflags_note = ""
    if profile == "max":
        existing = env.get("RUSTFLAGS", "").strip()
        extra = "-C target-cpu=native"
        env["RUSTFLAGS"] = f"{existing} {extra}".strip() if existing else extra
        rustflags_note = f"RUSTFLAGS='{env['RUSTFLAGS']}' "
        cmd = ["cargo", "build", "--profile", "max", "--manifest-path", str(rust_dir / "Cargo.toml")]
        bin_path = rust_dir / "target" / "max" / "geos-rs-bench"
    else:
        cmd = ["cargo", "build", "--release", "--manifest-path", str(rust_dir / "Cargo.toml")]
        bin_path = rust_dir / "target" / "release" / "geos-rs-bench"
    print(f"[build] geos-rs-bench ({profile}): {rustflags_note}{' '.join(cmd)}")
    run_cmd(cmd, env=env)
    return bin_path, cmd, f"{rustflags_note}{' '.join(cmd)}"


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
    capi_bin: Path,
    native_bin: Path,
    rust_bin: Path,
    capi_cmd: List[str],
    native_cmd: List[str],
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
    cpp_capi_v = cmd_output([str(capi_bin), "--version"])
    cpp_native_v = cmd_output([str(native_bin), "--version"])
    rust_geos_v = cmd_output([str(rust_bin), "--version"])

    geos_git_sha = "unknown"
    if (geos_src / ".git").exists():
        try:
            geos_git_sha = cmd_output(["git", "rev-parse", "HEAD"], cwd=geos_src)
        except Exception:
            pass

    cmake_info = parse_cmake_cache(geos_build)
    build_type = cmake_info.get("CMAKE_BUILD_TYPE", "unknown")
    cxx_flags_rel = cmake_info.get("CMAKE_CXX_FLAGS_RELEASE", "")
    cxx_flags_extra = cmake_info.get("CMAKE_CXX_FLAGS", "")
    shared_libs = cmake_info.get("BUILD_SHARED_LIBS", "unknown")
    cmake_summary = (
        f"CMAKE_BUILD_TYPE={build_type}, BUILD_SHARED_LIBS={shared_libs}, "
        f"CMAKE_CXX_FLAGS_RELEASE='{cxx_flags_rel}', CMAKE_CXX_FLAGS='{cxx_flags_extra}' "
        "(upstream CMakeLists.txt adds -ffp-contract=off)"
    )

    if profile == "max":
        rust_profile = "max (opt-level=3, lto=fat, codegen-units=1, panic=abort, -C target-cpu=native)"
    else:
        rust_profile = "default --release (opt-level=3, codegen-units=16, lto=false, panic=unwind)"

    return {
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "profile": profile,
        "os": f"{platform.system()} {os_ver} ({platform.machine()})",
        "cpu": cpu,
        "logical_cpus": os.cpu_count(),
        "ram_gib": mem_gb,
        "rustc": rustc_v,
        "cxx": cxx_v,
        "geos_cpp_capi_version": cpp_capi_v,
        "geos_cpp_native_version": cpp_native_v,
        "geos_cpp_git_sha": geos_git_sha,
        "geos_cpp_cmake_cache": cmake_summary,
        "geos_rs_version": rust_geos_v,
        "geos_rs_git_sha": git_sha,
        "geos_rs_branch": git_branch,
        "rust_profile": rust_profile,
        "fixtures": fixture_status,
        "interleaved_rounds": rounds,
        "cpp_capi_build_cmd": " ".join(capi_cmd),
        "cpp_native_build_cmd": " ".join(native_cmd),
        "rust_bench_build_cmd": rust_cmd_str,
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
                merged[name] = {
                    **rec,
                    "samples_ns": list(rec["samples_ns"]),
                }
            else:
                prev = merged[name]
                if prev["iters_per_sample"] != rec["iters_per_sample"]:
                    raise RuntimeError(f"iters_per_sample mismatch across rounds for {name}")
                if (
                    prev["checksum_i64"] != rec["checksum_i64"]
                    or prev["checksum_u64"] != rec["checksum_u64"]
                ):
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
        f"## 3-Way Parity Verification (`cpp_capi == cpp_native == rust`): "
        f"**{'ALL PASS' if all_parity_ok else 'FAILURES DETECTED'}** "
        f"(max `f64` rel err: `{max_f64_rel:.2e}`)"
    )
    lines.append("")

    # Headline breakdown: Core Geometry vs I/O vs Multithreaded vs Overall
    core_rows = [r for r in comparisons if r["category"] in CORE_GEOM_CATEGORIES]
    io_rows = [r for r in comparisons if r["category"] == "io"]
    mt_rows = [r for r in comparisons if r["category"] == "multithreaded"]

    lines.append("## Headline Summary (Geometric Mean of Median Ratios; `< 1.00x` = Rust Faster)")
    lines.append("")
    lines.append("| Scope | Workloads | Rust / C++ Native | Rust / C++ C-API |")
    lines.append("| --- | ---: | --- | --- |")
    for label, subset in (
        ("**Core Computational Geometry (single-threaded)**", core_rows),
        ("I/O (WKT/WKB parse & write)", io_rows),
        ("Multithreaded (1T / 4T / 8T)", mt_rows),
        ("All Workloads Combined", comparisons),
    ):
        if not subset:
            continue
        gm_native = geomean([r["rust_over_native_ratio"] for r in subset])
        gm_capi = geomean([r["rust_over_capi_ratio"] for r in subset])
        lines.append(f"| {label} | {len(subset)} | {fmt_ratio(gm_native)} | {fmt_ratio(gm_capi)} |")
    lines.append("")

    # Category geomean table
    cats: Dict[str, List[Dict[str, Any]]] = {}
    for row in comparisons:
        cats.setdefault(row["category"], []).append(row)

    lines.append("## Category Geometric Mean")
    lines.append("")
    lines.append("| Category | Workloads | Rust / C++ Native | Rust / C++ C-API |")
    lines.append("| --- | ---: | --- | --- |")
    for cat, rows in cats.items():
        gm_n = geomean([r["rust_over_native_ratio"] for r in rows])
        gm_c = geomean([r["rust_over_capi_ratio"] for r in rows])
        lines.append(f"| {cat} | {len(rows)} | {fmt_ratio(gm_n)} | {fmt_ratio(gm_c)} |")
    lines.append("")

    # Full per-benchmark summary table
    lines.append("## Per-Benchmark Results (Median Time per Call)")
    lines.append("")
    lines.append(
        "| Category | Benchmark | C++ C-API (ms) | C++ Native (ms) | Rust (ms) | Rust / Native [95% CI] | Rust / C-API | Parity |"
    )
    lines.append("| --- | --- | ---: | ---: | ---: | --- | --- | --- |")
    for row in comparisons:
        cc = row["cpp_capi_stats"]
        cn = row["cpp_native_stats"]
        rs = row["rust_stats"]
        rn = row["rust_over_native_ratio"]
        rc = row["rust_over_capi_ratio"]
        ci_lo, ci_hi = row["rust_over_native_ci95"]
        p_badge = "PASS" if row["parity_ok"] else "FAIL"
        lines.append(
            f"| {row['category']} | `{row['name']}` | {fmt_ms(cc['median_ms'])} | "
            f"{fmt_ms(cn['median_ms'])} | {fmt_ms(rs['median_ms'])} | "
            f"{rn:.2f}x [{ci_lo:.2f}–{ci_hi:.2f}] | {rc:.2f}x | {p_badge} |"
        )
    lines.append("")

    # Multithreaded scaling table
    by_name = {row["name"]: row for row in comparisons}
    mt_groups = [
        ("Prepared Contains (400k pts)", "mt_prepared_contains"),
        ("Buffer Batch (64 interleaved geoms)", "mt_buffer_batch"),
    ]
    if any(f"{prefix}_1t" in by_name for _, prefix in mt_groups):
        lines.append("## Multithreaded Scaling (1 vs 4 vs 8 Threads)")
        lines.append("")
        lines.append(
            "| Workload | Threads | C++ C-API (ms / scale) | C++ Native (ms / scale) | Rust (ms / scale) | Rust / Native |"
        )
        lines.append("| --- | ---: | ---: | ---: | ---: | --- |")
        for label, prefix in mt_groups:
            base = by_name.get(f"{prefix}_1t")
            if not base:
                continue
            c1 = base["cpp_capi_stats"]["median_ms"]
            n1 = base["cpp_native_stats"]["median_ms"]
            r1 = base["rust_stats"]["median_ms"]
            for t in (1, 4, 8):
                row = by_name.get(f"{prefix}_{t}t")
                if not row:
                    continue
                cm = row["cpp_capi_stats"]["median_ms"]
                nm = row["cpp_native_stats"]["median_ms"]
                rm = row["rust_stats"]["median_ms"]
                lines.append(
                    f"| {label} | {t} | {fmt_ms(cm)} ({c1 / cm:.2f}x) | "
                    f"{fmt_ms(nm)} ({n1 / nm:.2f}x) | {fmt_ms(rm)} ({r1 / rm:.2f}x) | "
                    f"{fmt_ratio(rm / nm)} |"
                )
        lines.append("")

    lines.append("## Detailed Distribution (IQR & p95) and Parity Checksums")
    lines.append("")
    lines.append(
        "| Benchmark | Samples | C++ Native med / IQR / p95 (ms) | Rust med / IQR / p95 (ms) | Parity Details |"
    )
    lines.append("| --- | ---: | --- | --- | --- |")
    for row in comparisons:
        cn = row["cpp_native_stats"]
        rs = row["rust_stats"]
        ns_str = f"{fmt_ms(cn['median_ms'])} / {fmt_ms(cn['iqr_ms'])} / {fmt_ms(cn['p95_ms'])}"
        rs_str = f"{fmt_ms(rs['median_ms'])} / {fmt_ms(rs['iqr_ms'])} / {fmt_ms(rs['p95_ms'])}"
        lines.append(
            f"| `{row['name']}` | {rs['n_samples']} | {ns_str} | {rs_str} | {row['parity_detail']} |"
        )
    lines.append("")
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run 3-way geos-rs vs C++ GEOS 3.15.1 benchmarks.")
    parser.add_argument("--smoke", action="store_true", help="Fast smoke test + 3-way parity verification")
    parser.add_argument(
        "--profile",
        choices=("default", "max"),
        default="default",
        help="Build profile: 'default' (standard release) or 'max' (full LTO + native CPU + static C++ / panic=abort Rust)",
    )
    parser.add_argument("--build-only", action="store_true", help="Generate/verify fixtures and compile only")
    parser.add_argument("--skip-build", action="store_true", help="Skip compilation (still verifies fixtures)")
    parser.add_argument("--rounds", type=int, default=None, help="Interleaved A/B/C rounds (default: 3 full, 1 smoke)")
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
    rounds = args.rounds if args.rounds is not None else (1 if args.smoke else 3)
    if rounds < 1:
        raise ValueError("--rounds must be >= 1")

    # When interleaving multiple rounds in full mode without explicit --samples, take 7 samples/round
    # (3 rounds * 7 = 21 pooled samples per benchmark) to balance runtime and statistical power.
    samples_per_round = args.samples
    if samples_per_round is None and not args.smoke and rounds > 1:
        samples_per_round = max(3, math.ceil(21 / rounds))

    fixtures_dir = BENCH_DIR / "fixtures"
    cpp_build_subdir = "build-max" if profile == "max" else "build"
    capi_bin = BENCH_DIR / "cpp-bench" / cpp_build_subdir / "cpp-bench"
    native_bin = BENCH_DIR / "cpp-native-bench" / cpp_build_subdir / "cpp-native-bench"
    rust_bin = (
        BENCH_DIR / "rust-bench" / "target" / ("max" if profile == "max" else "release") / "geos-rs-bench"
    )

    cxx = pick_cxx()
    fixture_status = ensure_fixtures(fixtures_dir)

    capi_cmd: List[str] = []
    native_cmd: List[str] = []
    rust_cmd_str = ""
    if not args.skip_build:
        if not geos_build.exists() or not args.geos_src.exists():
            raise FileNotFoundError(
                f"Missing C++ GEOS 3.15.1 baseline for profile='{profile}' "
                f"(geos_src={args.geos_src}, geos_build={geos_build}). "
                "See benchmarks/README.md to build into benchmarks/.baseline/ or pass --geos-src / --geos-build."
            )
        capi_cmd = build_cpp_target(
            cxx,
            geos_build,
            args.geos_src,
            BENCH_DIR / "cpp-bench" / "main.cpp",
            capi_bin,
            "geos_c",
            profile,
        )
        native_cmd = build_cpp_target(
            cxx,
            geos_build,
            args.geos_src,
            BENCH_DIR / "cpp-native-bench" / "main.cpp",
            native_bin,
            "geos",
            profile,
        )
        rust_bin, _, rust_cmd_str = build_rust(profile)
        if not args.build_only and not args.smoke:
            # Brief settle pause after compilation so CPU frequency / scheduler state stabilizes.
            time.sleep(1.0)

    if args.build_only:
        print("[done] Build-only complete.")
        return

    env_info = collect_env_info(
        cxx,
        profile,
        args.geos_src,
        geos_build,
        capi_bin,
        native_bin,
        rust_bin,
        capi_cmd,
        native_cmd,
        rust_cmd_str,
        fixture_status,
        rounds,
    )

    bins = {
        "cpp_capi": capi_bin,
        "cpp_native": native_bin,
        "rust": rust_bin,
    }
    rounds_by_engine: Dict[str, List[List[Dict[str, Any]]]] = {e: [] for e in ENGINES}

    for r_idx in range(rounds):
        order = [ENGINES[(r_idx + k) % len(ENGINES)] for k in range(len(ENGINES))]
        print(f"[round {r_idx + 1}/{rounds}] Execution order: {' -> '.join(order)}")
        for eng in order:
            print(f"  [run] {eng} ({mode}, samples/round={samples_per_round or 'default'})...")
            recs = run_engine(bins[eng], fixtures_dir, mode, args.warmup, samples_per_round, args.filter)
            rounds_by_engine[eng].append(recs)

    merged = {eng: merge_rounds(rounds_by_engine[eng]) for eng in ENGINES}

    names_capi = list(merged["cpp_capi"].keys())
    names_native = list(merged["cpp_native"].keys())
    names_rust = list(merged["rust"].keys())
    if not (names_capi == names_native == names_rust):
        raise RuntimeError(
            f"Benchmark list mismatch:\n  cpp_capi={names_capi}\n  cpp_native={names_native}\n  rust={names_rust}"
        )

    comparisons: List[Dict[str, Any]] = []
    all_parity_ok = True
    max_f64_rel = 0.0
    for idx, name in enumerate(names_capi):
        cc = merged["cpp_capi"][name]
        cn = merged["cpp_native"][name]
        rs = merged["rust"][name]
        ok, detail, rel = check_three_way_parity(name, cc, cn, rs)
        if rel > max_f64_rel:
            max_f64_rel = rel
        if not ok:
            all_parity_ok = False
        cc_stats = compute_stats(cc)
        cn_stats = compute_stats(cn)
        rs_stats = compute_stats(rs)
        rn = rs_stats["median_ms"] / cn_stats["median_ms"] if cn_stats["median_ms"] > 0 else 0.0
        rc = rs_stats["median_ms"] / cc_stats["median_ms"] if cc_stats["median_ms"] > 0 else 0.0
        ci_native = bootstrap_ratio_ci(rs_stats["samples_ms"], cn_stats["samples_ms"], seed=1000 + idx)
        ci_capi = bootstrap_ratio_ci(rs_stats["samples_ms"], cc_stats["samples_ms"], seed=2000 + idx)
        comparisons.append(
            {
                "name": name,
                "category": cc["category"],
                "meta": cc["meta"],
                "cpp_capi_stats": cc_stats,
                "cpp_native_stats": cn_stats,
                "rust_stats": rs_stats,
                "rust_over_capi_ratio": rc,
                "rust_over_native_ratio": rn,
                "rust_over_capi_ci95": list(ci_capi),
                "rust_over_native_ci95": list(ci_native),
                "parity_ok": ok,
                "parity_detail": detail,
                "checksums": {
                    "cpp_capi": {
                        "i64": cc["checksum_i64"],
                        "u64": cc["checksum_u64"],
                        "f64": cc["checksum_f64"],
                    },
                    "cpp_native": {
                        "i64": cn["checksum_i64"],
                        "u64": cn["checksum_u64"],
                        "f64": cn["checksum_f64"],
                    },
                    "rust": {
                        "i64": rs["checksum_i64"],
                        "u64": rs["checksum_u64"],
                        "f64": rs["checksum_f64"],
                    },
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
        print("[ERROR] One or more 3-way parity checks FAILED!", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
