#!/usr/bin/env python3
"""Optional upstream cross-verifier against astropy.timeseries.LombScargle and cokelaer/spectrum.

Runs in CI when `astropy` (and optionally `spectrum`) are installed. Locally, exits 0 with a
clear SKIP notice unless `--strict` is passed, and is always syntax-verified via `py_compile`.
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

REPO_ROOT = Path(__file__).resolve().parent.parent
CLI = REPO_ROOT / "tools" / "spectrum.cjs"
EX = REPO_ROOT / "examples"


def run_cli_json(args: list[str]) -> dict:
    cp = subprocess.run(
        ["node", str(CLI), *args],
        cwd=str(REPO_ROOT),
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    if cp.returncode != 0:
        raise RuntimeError(f"CLI failed ({args}): {cp.stderr}")
    return json.loads(cp.stdout)


def load_irregular_csv(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    ts, ys, dys = [], [], []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or line.startswith("t,"):
            continue
        a, b, c = [float(x) for x in line.split(",")]
        ts.append(a)
        ys.append(b)
        dys.append(c)
    return np.array(ts), np.array(ys), np.array(dys)


def verify_astropy(strict: bool) -> bool:
    try:
        from astropy.timeseries import LombScargle  # type: ignore[import-not-found]
    except ImportError:
        msg = "SKIP: optional upstream `astropy` not installed in current Python environment."
        if strict:
            print("FAIL: " + msg, file=sys.stderr)
            return False
        print(msg)
        return True

    t, y, dy = load_irregular_csv(EX / "irregular_gapped_s.csv")
    for norm in ("standard", "model", "log", "psd"):
        res = run_cli_json(["lomb", str(EX / "irregular_gapped_s.csv"), "--norm", norm])
        freqs = np.array(res["frequencies_hz"], dtype=np.float64)
        mbt_power = np.array(res["power"], dtype=np.float64)
        ls = LombScargle(t, y, dy, fit_mean=True, center_data=True, normalization=norm)
        ref_power = ls.power(freqs, method="slow")
        rel_err = float(np.max(np.abs(mbt_power - ref_power)) / (np.max(np.abs(ref_power)) + 1.0))
        assert rel_err < 1e-11, f"Astropy LombScargle({norm}) mismatch: {rel_err}"

        ref_fap = float(ls.false_alarm_probability(float(res["peak_power"]), maximum_frequency=float(res["max_frequency_hz"]), method="baluev"))
        fap_rel = abs(float(res["peak_fap"]) - ref_fap) / (abs(ref_fap) + 1e-300)
        assert fap_rel < 1e-10, f"Astropy Baluev FAP({norm}) mismatch: {fap_rel}"

        ref_lvl = float(ls.false_alarm_level(0.01, maximum_frequency=float(res["max_frequency_hz"]), method="baluev"))
        lvl_rel = abs(float(res["fap_level_01"]) - ref_lvl) / (abs(ref_lvl) + 1e-30)
        assert lvl_rel < 1e-8, f"Astropy Baluev FAL({norm}) mismatch: {lvl_rel}"
        print(
            f"[ASTROPY PASS | norm={norm:<8s}] power_rel={rel_err:.3e}, "
            f"fap_rel={fap_rel:.3e}, fal01_rel={lvl_rel:.3e}"
        )
    return True


def verify_cokelaer_spectrum(strict: bool) -> bool:
    try:
        import spectrum as sp  # type: ignore[import-not-found]
    except ImportError:
        msg = "SKIP: optional upstream `spectrum` (cokelaer/spectrum) not installed."
        if strict:
            print("FAIL: " + msg, file=sys.stderr)
            return False
        print(msg)
        return True

    ys = []
    for raw in (EX / "ar4_process.csv").read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or line.startswith("t,"):
            continue
        ys.append(float(line.split(",")[1]))
    x = np.array(ys) - np.mean(ys)

    res_b = run_cli_json(["burg", str(EX / "ar4_process.csv"), "--order", "4"])
    ar_ref, p_ref, k_ref = sp.arburg(x, 4)
    err_a = float(np.max(np.abs(np.array(res_b["ar_coeffs"]) - np.real(ar_ref))))
    err_p = abs(float(res_b["variance"]) - float(np.real(p_ref)))
    err_k = float(np.max(np.abs(np.array(res_b["reflection_coeffs"]) - np.real(k_ref))))
    assert err_a < 1e-12 and err_p < 1e-12 and err_k < 1e-12
    print(f"[SPECTRUM PASS | arburg] coeff_err={err_a:.3e}, var_err={err_p:.3e}, refl_err={err_k:.3e}")
    return True


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify moonbit-spectrum against upstream astropy & spectrum.")
    parser.add_argument("--strict", action="store_true", help="Fail if optional upstream packages are missing.")
    args = parser.parse_args()
    ok1 = verify_astropy(args.strict)
    ok2 = verify_cokelaer_spectrum(False)
    return 0 if (ok1 and ok2) else 1


if __name__ == "__main__":
    raise SystemExit(main())
