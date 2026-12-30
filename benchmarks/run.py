#!/usr/bin/env python3
"""Benchmark runner, parity verifier, and report generator for geos-rs vs C++ GEOS 3.15.1.

Builds and runs two standalone native binaries driven by a single shared workload spec
(`benchmarks/workloads.tsv`) and bit-identical fixtures:
  - cpp:  benchmarks/cpp_bench.cpp linked directly against C++ GEOS 3.15.1 (`libgeos`)
  - rust: benchmarks/rust-bench (`geos-rs-bench`, 100% safe Rust workspace member)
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
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

BENCH_DIR = Path(__file__).resolve().parent
REPO_DIR = BENCH_DIR.parent
SPEC_PATH = BENCH_DIR / "workloads.tsv"
DEFAULT_GEOS_SRC = Path(os.environ.get("GEOS_SRC", BENCH_DIR / ".baseline" / "geos"))
DEFAULT_GEOS_BUILD = Path(os.environ.get("GEOS_BUILD", BENCH_DIR / ".baseline" / "geos-build"))
DEFAULT_GEOS_BUILD_MAX = Path(os.environ.get("GEOS_BUILD_MAX", BENCH_DIR / ".baseline" / "geos-build-max"))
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
    return hashlib.sha256(path.read_bytes()).hexdigest()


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
    if manifest.get("generator_sha256") != sha256_file(BENCH_DIR / "gen_fixtures.py"):
        return False, "gen_fixtures.py changed since fixtures were generated"

    files = manifest.get("files", {})
    if not files:
        return False, "manifest has no files"
    for fname, meta in files.items():
        p = fixtures_dir / fname
        if not p.exists() or p.stat().st_size != meta.get("bytes"):
            return False, f"missing or size-mismatched fixture: {fname}"
    return True, f"verified {len(files)} fixtures (generator SHA-256 + sizes OK)"


def ensure_fixtures(fixtures_dir: Path) -> str:
    ok, reason = verify_fixtures(fixtures_dir)
    if not ok:
        print(f"[fixtures] Regenerating fixtures ({reason})...")
        run_cmd([sys.executable, str(BENCH_DIR / "gen_fixtures.py"), "--out", str(fixtures_dir)])
        ok, reason = verify_fixtures(fixtures_dir)
        if not ok:
            raise RuntimeError(f"Fixture verification failed after regeneration: {reason}")
    print(f"[fixtures] {fixtures_dir}: {reason}")
    return reason


def pick_cxx() -> str:
    if os.environ.get("CXX", "").strip():
        return os.environ["CXX"].strip()
    for cand in ("clang++", "g++", "c++"):
        if shutil.which(cand):
            return cand
    raise RuntimeError("No C++ compiler found (set CXX or install clang++/g++)")


def native_cpu_flag() -> str:
    return "-mcpu=native" if platform.machine().lower() in ("arm64", "aarch64") else "-march=native"


def is_static_geos(geos_build: Path) -> bool:
    cache = geos_build / "CMakeCache.txt"
    if cache.exists():
        for line in cache.read_text(encoding="utf-8", errors="replace").splitlines():
            if line.startswith("BUILD_SHARED_LIBS:"):
                return line.split("=", 1)[1].strip().upper() == "OFF"
    lib_dir = geos_build / "lib"
    return (lib_dir / "libgeos.a").exists() and not any((lib_dir / f).exists() for f in ("libgeos.dylib", "libgeos.so"))


def build_rust_bench(profile: str) -> Tuple[Path, str]:
    env = os.environ.copy()
    exe = ".exe" if sys.platform == "win32" else ""
    prefix = ""
    if profile == "max":
        existing = env.get("RUSTFLAGS", "").strip()
        env["RUSTFLAGS"] = f"{existing} -C target-cpu=native".strip()
        prefix = f"RUSTFLAGS='{env['RUSTFLAGS']}' "
        cmd = ["cargo", "build", "--profile", "max", "-p", "geos-rs-bench", "--locked"]
        bin_path = REPO_DIR / "target" / "max" / f"geos-rs-bench{exe}"
    else:
        cmd = ["cargo", "build", "--release", "-p", "geos-rs-bench", "--locked"]
        bin_path = REPO_DIR / "target" / "release" / f"geos-rs-bench{exe}"
    cmd_str = f"{prefix}{' '.join(cmd)}"
    print(f"[build] geos-rs-bench ({profile}): {cmd_str}")
    run_cmd(cmd, cwd=REPO_DIR, env=env)
    return bin_path, cmd_str


def build_cpp_bench(cxx: str, geos_build: Path, geos_src: Path, out_bin: Path, profile: str) -> str:
    out_bin.parent.mkdir(parents=True, exist_ok=True)
    lib_dir = geos_build / "lib"
    static = is_static_geos(geos_build)

    cmd = [cxx, "-std=c++17", "-O3", "-DNDEBUG", "-ffp-contract=off", "-pthread"]
    if profile == "max":
        cmd += ["-flto", native_cpu_flag()]
    cmd += [f"-I{geos_build / 'include'}", f"-I{geos_src / 'include'}", str(BENCH_DIR / "cpp_bench.cpp")]
    if static:
        cmd += [str(lib_dir / "libgeos.a")]
    else:
        cmd += [f"-L{lib_dir}", f"-Wl,-rpath,{lib_dir}", "-lgeos"]
    cmd += ["-o", str(out_bin)]

    cmd_str = " ".join(cmd)
    print(f"[build] cpp-bench ({profile}, {'static' if static else 'shared'}): {cmd_str}")
    run_cmd(cmd)
    return cmd_str


def run_binary(
    bin_path: Path,
    fixtures_dir: Path,
    mode: str,
    warmup: Optional[int],
    samples: Optional[int],
    filt: str,
) -> List[Dict[str, Any]]:
    cmd = [str(bin_path), "--fixtures", str(fixtures_dir), "--spec", str(SPEC_PATH), "--mode", mode]
    if warmup is not None:
        cmd += ["--warmup", str(warmup)]
    if samples is not None:
        cmd += ["--samples", str(samples)]
    if filt:
        cmd += ["--filter", filt]
    res = run_cmd(cmd, capture=True)
    return [json.loads(line) for line in res.stdout.splitlines() if line.strip()]


def percentile(sorted_vals: List[float], p: float) -> float:
    if not sorted_vals:
        return 0.0
    if len(sorted_vals) == 1:
        return sorted_vals[0]
    k = (len(sorted_vals) - 1) * p
    lo, hi = math.floor(k), math.ceil(k)
    return sorted_vals[lo] if lo == hi else sorted_vals[lo] + (sorted_vals[hi] - sorted_vals[lo]) * (k - lo)


def bootstrap_ratio_ci(
    rust_samples: List[float],
    cpp_samples: List[float],
    seed: int,
    n_boot: int = 2000,
) -> Tuple[float, float]:
    """Deterministic 95% percentile bootstrap CI for median(rust) / median(cpp)."""
    if not rust_samples or not cpp_samples:
        return (0.0, 0.0)
    rng = random.Random(seed)
    nr, nc = len(rust_samples), len(cpp_samples)
    ratios = []
    for _ in range(n_boot):
        rs = sorted(rust_samples[rng.randrange(nr)] for _ in range(nr))
        cs = sorted(cpp_samples[rng.randrange(nc)] for _ in range(nc))
        cm = percentile(cs, 0.50)
        if cm > 0.0:
            ratios.append(percentile(rs, 0.50) / cm)
    if not ratios:
        return (0.0, 0.0)
    ratios.sort()
    return (percentile(ratios, 0.025), percentile(ratios, 0.975))


def compute_stats(rec: Dict[str, Any]) -> Dict[str, Any]:
    iters = rec["iters_per_sample"]
    per_call_ms = sorted((ns / iters) / 1e6 for ns in rec["samples_ns"])
    p25 = percentile(per_call_ms, 0.25)
    p75 = percentile(per_call_ms, 0.75)
    return {
        "n_samples": len(per_call_ms),
        "iters_per_sample": iters,
        "median_ms": percentile(per_call_ms, 0.50),
        "iqr_ms": p75 - p25,
        "p95_ms": percentile(per_call_ms, 0.95),
        "samples_ms": per_call_ms,
    }


def check_parity(cpp: Dict[str, Any], rust: Dict[str, Any]) -> Tuple[bool, str, float]:
    notes: List[str] = []
    for field in ("category", "iters_per_sample"):
        if cpp[field] != rust[field]:
            notes.append(f"{field} mismatch: cpp={cpp[field]} rust={rust[field]}")
    if len(cpp["samples_ns"]) != len(rust["samples_ns"]):
        notes.append(f"sample count mismatch: cpp={len(cpp['samples_ns'])} rust={len(rust['samples_ns'])}")

    c_i, r_i = cpp["checksum_i64"], rust["checksum_i64"]
    c_u, r_u = cpp["checksum_u64"], rust["checksum_u64"]
    c_f, r_f = cpp["checksum_f64"], rust["checksum_f64"]
    if c_i != r_i:
        notes.append(f"i64 mismatch: cpp={c_i} rust={r_i}")
    if c_u != r_u:
        notes.append(f"u64 mismatch: cpp={c_u} rust={r_u}")
    rel_err = abs(c_f - r_f) / max(1.0, abs(c_f), abs(r_f))
    if rel_err > REL_ERR_TOL:
        notes.append(f"f64 mismatch: cpp={c_f:.15g} rust={r_f:.15g} (rel={rel_err:.2e})")

    if not notes:
        return True, f"PASS (i64={c_i}, u64={c_u}, f64_rel={rel_err:.1e})", rel_err
    return False, "FAIL (" + "; ".join(notes) + ")", rel_err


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
                if (
                    prev["checksum_i64"] != rec["checksum_i64"]
                    or prev["checksum_u64"] != rec["checksum_u64"]
                    or prev["checksum_f64"] != rec["checksum_f64"]
                ):
                    raise RuntimeError(f"Non-deterministic checksum across rounds for {name}")
                prev["samples_ns"].extend(rec["samples_ns"])
    return merged


def collect_env_info(
    cxx: Optional[str],
    profile: str,
    geos_src: Path,
    cpp_bin: Path,
    rust_bin: Path,
    cpp_cmd: str,
    rust_cmd: str,
    fixture_status: str,
    rounds: int,
) -> Dict[str, Any]:
    cpu = (
        cmd_output(["sysctl", "-n", "machdep.cpu.brand_string"])
        if sys.platform == "darwin"
        else (platform.processor() or platform.machine())
    )
    geos_sha = cmd_output(["git", "rev-parse", "HEAD"], cwd=geos_src) if (geos_src / ".git").exists() else "unknown"
    info: Dict[str, Any] = {
        "timestamp_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "profile": profile,
        "os": f"{platform.system()} {platform.release()} ({platform.machine()})",
        "cpu": cpu,
        "logical_cpus": os.cpu_count(),
        "rustc": cmd_output(["rustc", "--version"]),
        "geos_cpp_version": cmd_output([str(cpp_bin), "--version"]),
        "geos_cpp_git_sha": geos_sha,
        "geos_rs_version": cmd_output([str(rust_bin), "--version"]),
        "geos_rs_git_sha": cmd_output(["git", "rev-parse", "HEAD"], cwd=REPO_DIR),
        "fixtures": fixture_status,
        "interleaved_rounds": rounds,
    }
    if cxx:
        info["cxx"] = cmd_output([cxx, "--version"]).splitlines()[0]
    if cpp_cmd:
        info["cpp_build_cmd"] = cpp_cmd
    if rust_cmd:
        info["rust_build_cmd"] = rust_cmd
    return info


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
    return f"{1.0 / ratio:.2f}x faster ({ratio:.2f}x)" if ratio < 1.0 else f"{ratio:.2f}x slower ({ratio:.2f}x)"


def geomean(vals: List[float]) -> float:
    pos = [v for v in vals if v > 0.0]
    return math.exp(sum(math.log(v) for v in pos) / len(pos)) if pos else 0.0


def render_markdown(
    mode: str,
    profile: str,
    env_info: Dict[str, Any],
    comparisons: List[Dict[str, Any]],
    all_parity_ok: bool,
    max_f64_rel: float,
) -> str:
    lines = [
        f"# geos-rs vs C++ GEOS 3.15.1 Performance Benchmark Report ({mode}, profile={profile})",
        "",
        "## Environment",
        "",
        *[f"- **{k}**: `{v}`" for k, v in env_info.items()],
        "",
        f"## Parity (`cpp == rust`): **{'ALL PASS' if all_parity_ok else 'FAILURES DETECTED'}** "
        f"(max `f64` rel err: `{max_f64_rel:.2e}`)",
        "",
    ]

    scopes = (
        ("**Core Computational Geometry (single-threaded)**", [r for r in comparisons if r["category"] in CORE_GEOM_CATEGORIES]),
        ("I/O (WKT/WKB parse & write)", [r for r in comparisons if r["category"] == "io"]),
        ("Multithreaded (1T / 4T / 8T)", [r for r in comparisons if r["category"] == "multithreaded"]),
        ("All Workloads Combined", comparisons),
    )
    lines += [
        "## Headline Summary (Geometric Mean of Median Ratios; `< 1.00x` = Rust Faster)",
        "",
        "| Scope | Workloads | Rust / C++ |",
        "| --- | ---: | --- |",
    ]
    for label, subset in scopes:
        if subset:
            lines.append(f"| {label} | {len(subset)} | {fmt_ratio(geomean([r['rust_over_cpp_ratio'] for r in subset]))} |")

    cats: Dict[str, List[Dict[str, Any]]] = {}
    for row in comparisons:
        cats.setdefault(row["category"], []).append(row)
    lines += ["", "## Category Geometric Mean", "", "| Category | Workloads | Rust / C++ |", "| --- | ---: | --- |"]
    for cat, rows in cats.items():
        lines.append(f"| {cat} | {len(rows)} | {fmt_ratio(geomean([r['rust_over_cpp_ratio'] for r in rows]))} |")

    lines += [
        "",
        "## Per-Benchmark Results (Median / IQR / p95 in ms)",
        "",
        "| Category | Benchmark | C++ med / IQR / p95 | Rust med / IQR / p95 | Rust / C++ [95% CI] | Parity |",
        "| --- | --- | ---: | ---: | --- | --- |",
    ]
    for row in comparisons:
        c, r = row["cpp_stats"], row["rust_stats"]
        ci_lo, ci_hi = row["rust_over_cpp_ci95"]
        cs = f"{fmt_ms(c['median_ms'])} / {fmt_ms(c['iqr_ms'])} / {fmt_ms(c['p95_ms'])}"
        rs = f"{fmt_ms(r['median_ms'])} / {fmt_ms(r['iqr_ms'])} / {fmt_ms(r['p95_ms'])}"
        lines.append(
            f"| {row['category']} | `{row['name']}` | {cs} | {rs} | "
            f"{row['rust_over_cpp_ratio']:.2f}x [{ci_lo:.2f}-{ci_hi:.2f}] | {'PASS' if row['parity_ok'] else 'FAIL'} |"
        )

    by_name = {row["name"]: row for row in comparisons}
    mt_groups = (
        ("Prepared Contains (400k pts)", "mt_prepared_contains"),
        ("Buffer Batch (64 interleaved geoms)", "mt_buffer_batch"),
    )
    if any(f"{prefix}_1t" in by_name for _, prefix in mt_groups):
        lines += [
            "",
            "## Multithreaded Scaling (1 vs 4 vs 8 Threads)",
            "",
            "| Workload | Threads | C++ (ms / scale) | Rust (ms / scale) | Rust / C++ |",
            "| --- | ---: | ---: | ---: | --- |",
        ]
        for label, prefix in mt_groups:
            base = by_name.get(f"{prefix}_1t")
            if not base:
                continue
            c1, r1 = base["cpp_stats"]["median_ms"], base["rust_stats"]["median_ms"]
            for t in (1, 4, 8):
                row = by_name.get(f"{prefix}_{t}t")
                if not row:
                    continue
                cm, rm = row["cpp_stats"]["median_ms"], row["rust_stats"]["median_ms"]
                lines.append(f"| {label} | {t} | {fmt_ms(cm)} ({c1 / cm:.2f}x) | {fmt_ms(rm)} ({r1 / rm:.2f}x) | {fmt_ratio(rm / cm)} |")

    failures = [row for row in comparisons if not row["parity_ok"]]
    if failures:
        lines += ["", "## Parity Failures", ""]
        for row in failures:
            lines.append(f"- `{row['name']}`: {row['parity_detail']}")

    lines.append("")
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description="Run geos-rs vs C++ GEOS 3.15.1 benchmarks.")
    parser.add_argument("--smoke", action="store_true", help="Fast smoke test + parity verification")
    parser.add_argument("--profile", choices=("default", "max"), default="default")
    parser.add_argument("--build-only", action="store_true", help="Verify fixtures and compile binaries only")
    parser.add_argument("--skip-build", action="store_true", help="Skip compilation (still verifies fixtures)")
    parser.add_argument("--rounds", type=int, default=None, help="Interleaved A/B rounds (default: 4 full, 1 smoke)")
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
    exe = ".exe" if sys.platform == "win32" else ""
    cpp_bin = BENCH_DIR / ("build-max" if profile == "max" else "build") / f"cpp-bench{exe}"
    rust_bin = REPO_DIR / "target" / ("max" if profile == "max" else "release") / f"geos-rs-bench{exe}"

    fixture_status = ensure_fixtures(fixtures_dir)

    cxx: Optional[str] = None
    cpp_cmd, rust_cmd = "", ""
    if not args.skip_build:
        cxx = pick_cxx()
        if not geos_build.exists() or not args.geos_src.exists():
            raise FileNotFoundError(
                f"Missing C++ GEOS 3.15.1 baseline for profile='{profile}' "
                f"(geos_src={args.geos_src}, geos_build={geos_build}). "
                "See benchmarks/README.md to build into benchmarks/.baseline/ or pass --geos-src / --geos-build."
            )
        rust_bin, rust_cmd = build_rust_bench(profile)
        cpp_cmd = build_cpp_bench(cxx, geos_build, args.geos_src, cpp_bin, profile)

    if args.build_only:
        print("[done] Build-only complete.")
        return

    env_info = collect_env_info(cxx, profile, args.geos_src, cpp_bin, rust_bin, cpp_cmd, rust_cmd, fixture_status, rounds)
    bins = {"cpp": cpp_bin, "rust": rust_bin}
    rounds_by_engine: Dict[str, List[List[Dict[str, Any]]]] = {"cpp": [], "rust": []}

    for r_idx in range(rounds):
        order = ("cpp", "rust") if (r_idx % 2 == 0) else ("rust", "cpp")
        print(f"[round {r_idx + 1}/{rounds}] Execution order: {' -> '.join(order)}")
        for eng in order:
            print(f"  [run] {eng} ({mode}, samples/round={samples_per_round or 'default'})...")
            rounds_by_engine[eng].append(
                run_binary(bins[eng], fixtures_dir, mode, args.warmup, samples_per_round, args.filter)
            )

    merged_cpp = merge_rounds(rounds_by_engine["cpp"])
    merged_rust = merge_rounds(rounds_by_engine["rust"])
    if list(merged_cpp.keys()) != list(merged_rust.keys()):
        raise RuntimeError(f"Benchmark list mismatch: cpp={list(merged_cpp)} vs rust={list(merged_rust)}")

    comparisons: List[Dict[str, Any]] = []
    all_parity_ok = True
    max_f64_rel = 0.0
    for idx, name in enumerate(merged_cpp):
        c, r = merged_cpp[name], merged_rust[name]
        ok, detail, rel = check_parity(c, r)
        max_f64_rel = max(max_f64_rel, rel)
        all_parity_ok &= ok
        c_stats, r_stats = compute_stats(c), compute_stats(r)
        ratio = r_stats["median_ms"] / c_stats["median_ms"] if c_stats["median_ms"] > 0 else 0.0
        ci = bootstrap_ratio_ci(r_stats["samples_ms"], c_stats["samples_ms"], seed=1000 + idx)
        comparisons.append(
            {
                "name": name,
                "category": c["category"],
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
