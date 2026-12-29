#!/usr/bin/env python3
"""5-run median Release benchmark across js, wasm-gc, and native backends."""

from __future__ import annotations

import json
import os
import statistics
import subprocess
import sys
import time
from pathlib import Path

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

REPO_ROOT = Path(__file__).resolve().parent.parent
RUNS = 5


def build_release(target: str) -> None:
    cp = subprocess.run(
        ["moon", "build", "--target", target, "--release", "--deny-warn"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    if cp.returncode != 0:
        raise RuntimeError(f"moon build --target {target} --release failed:\n{cp.stdout}\n{cp.stderr}")


def find_artifact(target: str, binary: str) -> list[str]:
    base = REPO_ROOT / "_build" / target / "release" / "build" / "cmd" / binary
    if target == "js":
        p = base / f"{binary}.js"
        if not p.is_file():
            raise FileNotFoundError(f"Missing JS artifact: {p}")
        return ["node", str(p)]
    if target == "wasm-gc":
        p = base / f"{binary}.wasm"
        if not p.is_file():
            raise FileNotFoundError(f"Missing wasm-gc artifact: {p}")
        return ["moonrun", str(p)]
    if target == "native":
        for cand in (base / f"{binary}.exe", base / binary):
            if cand.is_file():
                return [str(cand)]
        raise FileNotFoundError(f"Missing native artifact in {base}")
    raise ValueError(f"Unknown target: {target}")


def time_cmd(cmd: list[str], runs: int) -> dict[str, float]:
    # 1 warmup run
    w = subprocess.run(cmd, cwd=str(REPO_ROOT), capture_output=True, text=True, encoding="utf-8", errors="replace")
    if w.returncode != 0:
        raise RuntimeError(f"Warmup failed for {cmd}: {w.stderr}")
    samples_ms: list[float] = []
    for _ in range(runs):
        t0 = time.perf_counter()
        cp = subprocess.run(cmd, cwd=str(REPO_ROOT), capture_output=True, text=True, encoding="utf-8", errors="replace")
        dt_ms = (time.perf_counter() - t0) * 1000.0
        if cp.returncode != 0:
            raise RuntimeError(f"Benchmark run failed for {cmd}: {cp.stderr}")
        samples_ms.append(dt_ms)
    return {
        "median_ms": round(statistics.median(samples_ms), 2),
        "min_ms": round(min(samples_ms), 2),
        "max_ms": round(max(samples_ms), 2),
    }


def main() -> int:
    targets = ("js", "wasm-gc", "native")
    binaries = ("main", "audit_suite")
    for t in targets:
        build_release(t)

    results: dict[str, dict[str, dict[str, float]]] = {}
    for b in binaries:
        results[b] = {}
        for t in targets:
            cmd = find_artifact(t, b)
            results[b][t] = time_cmd(cmd, RUNS)

    print(f"=== moonbit-spectrum Release Benchmark ({RUNS}-run median, wall-clock incl. runtime startup) ===")
    print(f"{'Workload':<14} {'Target':<10} {'Median (ms)':>12} {'Min (ms)':>10} {'Max (ms)':>10}")
    print("-" * 60)
    for b in binaries:
        for t in targets:
            r = results[b][t]
            print(f"{b:<14} {t:<10} {r['median_ms']:>12.2f} {r['min_ms']:>10.2f} {r['max_ms']:>10.2f}")
    print("\nJSON:", json.dumps(results))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
