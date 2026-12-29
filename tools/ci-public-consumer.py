#!/usr/bin/env python3
"""Compile and execute examples/public_consumer across js, wasm-gc, and native with --deny-warn."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

REPO_ROOT = Path(__file__).resolve().parent.parent
CONSUMER_DIR = REPO_ROOT / "examples" / "public_consumer"


def main() -> int:
    outputs: dict[str, dict] = {}
    for target in ("js", "wasm-gc", "native"):
        cp = subprocess.run(
            ["moon", "run", ".", "--target", target, "--deny-warn"],
            cwd=str(CONSUMER_DIR),
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
        )
        if cp.returncode != 0:
            print(f"FAIL: public_consumer failed on {target} (rc={cp.returncode}):\n{cp.stdout}\n{cp.stderr}", file=sys.stderr)
            return 1
        lines = [ln.strip() for ln in cp.stdout.splitlines() if ln.strip().startswith("{")]
        if not lines:
            print(f"FAIL: no JSON output from public_consumer on {target}:\n{cp.stdout}", file=sys.stderr)
            return 1
        data = json.loads(lines[-1])
        if not data.get("consumer_ok"):
            print(f"FAIL: consumer_ok is False on {target}: {data}", file=sys.stderr)
            return 1
        outputs[target] = data
        print(f"PASS [public_consumer | {target:7s}]: {lines[-1]}")

    # Cross-backend numerical parity
    ref = outputs["js"]
    for target in ("wasm-gc", "native"):
        cur = outputs[target]
        for key in ("lomb_peak_hz", "dpss_lambda0", "esprit_f0", "esprit_f1"):
            diff = abs(float(ref[key]) - float(cur[key]))
            if diff > 1e-13:
                print(f"FAIL: drift between js and {target} on {key}: {diff}", file=sys.stderr)
                return 1
    print("PASS: examples/public_consumer verified across js, wasm-gc, and native (drift < 1e-13).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
