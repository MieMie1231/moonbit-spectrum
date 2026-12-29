#!/usr/bin/env python3
"""Verify moon package ZIP archive integrity, required 8 artifacts, OSI LICENSE SHA-256, and zero leakage."""

from __future__ import annotations

import argparse
import hashlib
import sys
import zipfile
from pathlib import Path

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

APACHE2_SHA256_LF = "cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30"
APACHE2_BYTE_LEN = 11358

REQUIRED_ARTIFACTS = [
    "LICENSE",
    "NOTICE",
    "SOURCES.md",
    "VALIDATION.md",
    "PROPOSAL.md",
    "README.md",
    "README.mbt.md",
    "tools/bench_perf.py",
    "moon.mod",
    "moon.pkg",
    "pkg.generated.mbti",
]

FORBIDDEN_PREFIXES = (
    ".git/",
    ".github/",
    "_build/",
    "target/",
    ".mooncakes/",
    "verification/",
    "examples/public_consumer/",
    "__pycache__/",
    "node_modules/",
)

FORBIDDEN_SUFFIXES = (".pyc", ".zip", ".o", ".obj", ".exe", ".dll")


def verify_zip(zip_path: Path) -> tuple[bool, list[str]]:
    errors: list[str] = []
    if not zip_path.is_file():
        return False, [f"ZIP archive does not exist: {zip_path}"]

    try:
        with zipfile.ZipFile(zip_path, "r") as zf:
            names = zf.namelist()
            seen: set[str] = set()
            for name in names:
                if name in seen:
                    errors.append(f"duplicate ZIP entry: {name}")
                seen.add(name)
                if "\\" in name or name.startswith("/") or ".." in Path(name).parts:
                    errors.append(f"non-canonical or unsafe path in archive: {name}")
                for pref in FORBIDDEN_PREFIXES:
                    if name == pref.rstrip("/") or name.startswith(pref):
                        errors.append(f"leaked forbidden artifact in archive: {name}")
                if name.endswith(FORBIDDEN_SUFFIXES):
                    errors.append(f"leaked forbidden binary/cache file: {name}")

            for req in REQUIRED_ARTIFACTS:
                if req not in seen:
                    errors.append(f"missing required artifact: {req}")

            if "LICENSE" in seen:
                raw_lic = zf.read("LICENSE")
                lf_lic = raw_lic.replace(b"\r\n", b"\n")
                sha = hashlib.sha256(lf_lic).hexdigest()
                if b"\r\n" in raw_lic:
                    errors.append("LICENSE inside package uses CRLF instead of LF")
                if len(lf_lic) != APACHE2_BYTE_LEN or sha != APACHE2_SHA256_LF:
                    errors.append(
                        f"LICENSE SHA-256 mismatch: expected {APACHE2_SHA256_LF} ({APACHE2_BYTE_LEN} B), "
                        f"got {sha} ({len(lf_lic)} B)"
                    )
    except zipfile.BadZipFile as exc:
        return False, [f"corrupt ZIP archive: {exc}"]

    return len(errors) == 0, errors


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify moon package archive integrity.")
    parser.add_argument("zip_path", help="Path to moon package .zip archive.")
    args = parser.parse_args()

    ok, errors = verify_zip(Path(args.zip_path))
    if ok:
        print(f"PASS: verified package archive {args.zip_path}")
        return 0
    print(f"FAIL: package archive {args.zip_path} failed verification:")
    for err in errors:
        print(f"  - {err}")
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
