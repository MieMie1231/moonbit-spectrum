#!/usr/bin/env python3
"""Enforce minimum MoonBit compiler floor: moonc >= 1.0.0-rc3."""

from __future__ import annotations

import re
import subprocess
import sys

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

MIN_FLOOR = (1, 0, 0, 0, 3)  # (major, minor, patch, is_final, rc_num)


def parse_moonc_version(text: str) -> tuple[int, int, int, int, int] | None:
    m = re.search(
        r"moonc\s+v?(\d+)\.(\d+)\.(\d+)(?:-(rc|alpha|beta)\.?(\d+))?",
        text,
        re.IGNORECASE,
    )
    if not m:
        return None
    major, minor, patch = int(m.group(1)), int(m.group(2)), int(m.group(3))
    pre_kind = (m.group(4) or "").lower()
    pre_num = int(m.group(5)) if m.group(5) else 0
    if not pre_kind:
        return (major, minor, patch, 1, 0)
    if pre_kind == "rc":
        return (major, minor, patch, 0, pre_num)
    return (major, minor, patch, -1, pre_num)


def main() -> int:
    cp = subprocess.run(
        ["moon", "version", "--all"],
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    if cp.returncode != 0:
        print(f"ERROR: `moon version --all` failed (rc={cp.returncode}): {cp.stderr}", file=sys.stderr)
        return 1
    out = cp.stdout.strip()
    parsed = parse_moonc_version(out)
    if parsed is None:
        print(f"ERROR: could not parse moonc version from:\n{out}", file=sys.stderr)
        return 1
    if parsed < MIN_FLOOR:
        print(f"FAIL: moonc {parsed} is below required floor 1.0.0-rc3.\n{out}", file=sys.stderr)
        return 1
    first_moonc = next((ln for ln in out.splitlines() if "moonc" in ln.lower()), out)
    print(f"PASS: compiler floor satisfied (>= 1.0.0-rc3): {first_moonc.strip()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
