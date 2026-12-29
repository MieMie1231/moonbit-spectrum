#!/usr/bin/env python3
"""Package integrity gate + 9 adversarial ZIP mutant rejection tests."""

from __future__ import annotations

import importlib.util
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

TOOLS_DIR = Path(__file__).resolve().parent
REPO_ROOT = TOOLS_DIR.parent

_spec = importlib.util.spec_from_file_location("verify_package", TOOLS_DIR / "verify-package.py")
assert _spec is not None and _spec.loader is not None
vp = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(vp)


def run_moon_package() -> Path:
    cp = subprocess.run(
        ["moon", "package", "--list"],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    if cp.returncode != 0:
        raise RuntimeError(f"moon package --list failed (rc={cp.returncode}):\n{cp.stdout}\n{cp.stderr}")
    publish_dir = REPO_ROOT / "_build" / "publish"
    zips = sorted(publish_dir.glob("*.zip"))
    if not zips:
        raise RuntimeError(f"no .zip produced in {publish_dir}")
    return zips[-1]


def build_mutant(src_zip: Path, dst_zip: Path, *, drop: set[str] | None = None,
                 replace: dict[str, bytes] | None = None,
                 inject: list[tuple[str, bytes]] | None = None) -> None:
    drop = drop or set()
    replace = replace or {}
    inject = inject or []
    with zipfile.ZipFile(src_zip, "r") as zin, zipfile.ZipFile(dst_zip, "w", zipfile.ZIP_DEFLATED) as zout:
        for info in zin.infolist():
            name = info.filename
            if name in drop:
                continue
            data = replace[name] if name in replace else zin.read(name)
            zout.writestr(name, data)
        for name, data in inject:
            zout.writestr(name, data)


def main() -> int:
    zip_path = run_moon_package()
    ok, errs = vp.verify_zip(zip_path)
    if not ok:
        print(f"FAIL: genuine archive {zip_path} failed verification:", file=sys.stderr)
        for e in errs:
            print(f"  - {e}", file=sys.stderr)
        return 1
    print(f"PASS: genuine package archive {zip_path.name} verified (all 11 required artifacts + OSI LICENSE SHA-256).")

    with zipfile.ZipFile(zip_path, "r") as zf:
        orig_lic = zf.read("LICENSE")
    tampered_lic = orig_lic[:-2] + b"X\n"

    mutants = [
        ("M1_missing_LICENSE", {"drop": {"LICENSE"}}),
        ("M2_tampered_LICENSE_byte", {"replace": {"LICENSE": tampered_lic}}),
        ("M3_missing_NOTICE", {"drop": {"NOTICE"}}),
        ("M4_missing_README_md", {"drop": {"README.md"}}),
        ("M5_missing_VALIDATION_and_PROPOSAL", {"drop": {"VALIDATION.md", "PROPOSAL.md"}}),
        ("M6_missing_bench_perf", {"drop": {"tools/bench_perf.py"}}),
        ("M7_leaked_verification_oracle", {"inject": [("verification/verify_oracle.py", b"# leaked\n")]}),
        ("M8_leaked_git_and_build", {"inject": [(".git/HEAD", b"ref: refs/heads/main\n"), ("_build/tmp.o", b"00")]}),
        ("M9_non_canonical_path_traversal", {"inject": [("../escape.txt", b"bad"), ("sub\\backslash.mbt", b"// bad")]}),
    ]

    rejected = 0
    with tempfile.TemporaryDirectory(prefix="spectrum_pkg_mutants_") as td:
        tdir = Path(td)
        for name, spec in mutants:
            mpath = tdir / f"{name}.zip"
            build_mutant(zip_path, mpath, **spec)
            mok, merrs = vp.verify_zip(mpath)
            if mok:
                print(f"FAIL: mutant {name} was NOT rejected!", file=sys.stderr)
                return 1
            rejected += 1
            print(f"  [REJECTED {rejected}/{len(mutants)}] {name} -> {merrs[0]}")

    print(f"PASS: {rejected}/{len(mutants)} adversarial package mutants rejected.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
