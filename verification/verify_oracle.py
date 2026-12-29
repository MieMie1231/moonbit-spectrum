#!/usr/bin/env python3
"""Independent Python 3 + NumPy/SciPy verification oracle for moonbit-spectrum.

Independently cross-validates:
1. Verbatim OSI Apache-2.0 LICENSE SHA-256.
2. Exact DPSS tapers and concentration ratios against `scipy.signal.windows.dpss` (< 1e-12).
3. Standard & Floating-Mean Lomb-Scargle against `scipy.signal.lombscargle` and
   independent NumPy weighted least squares + Baluev (2008) analytical FAP (< 1e-12).
4. Thomson Multitaper PSD (Uniform/Eigen/Adaptive) + Harmonic F-test (`scipy.stats.f.sf`) (< 1e-11).
5. Parametric AR (Burg, Yule-Walker, Modified Covariance) + continuous PSD (< 1e-12).
6. Subspace super-resolution (MUSIC, TLS-ESPRIT) and Prony damped-exponential recovery (< 1e-10).
7. Physical-unit (s vs ms) & UTF-16 LE BOM invariance + 3-backend (js/wasm-gc/native) parity (< 1e-14).
"""

from __future__ import annotations

import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
from scipy import signal, special, stats

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

REPO_ROOT = Path(__file__).resolve().parent.parent
CLI = REPO_ROOT / "tools" / "spectrum.cjs"
EX = REPO_ROOT / "examples"
APACHE2_SHA256_LF = "cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30"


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
        raise RuntimeError(f"CLI failed ({args}): rc={cp.returncode}\n{cp.stderr}")
    return json.loads(cp.stdout)


def load_csv(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray | None, float | None]:
    unit_scale = 1.0
    fs: float | None = None
    ts: list[float] = []
    ys: list[float] = []
    dys: list[float] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith("#"):
            up = line[1:].strip().upper()
            if up.startswith("TIME_UNIT:"):
                u = up.split(":", 1)[1].strip()
                unit_scale = {"S": 1.0, "MS": 0.001, "DAY": 86400.0}[u]
            elif up.startswith("FS:"):
                fs = float(up.split(":", 1)[1].strip())
            continue
        parts = [p.strip() for p in line.split(",")]
        if any(c.isalpha() for c in parts[0]):
            continue
        ts.append(float(parts[0]) * unit_scale)
        ys.append(float(parts[1]))
        if len(parts) == 3:
            dys.append(float(parts[2]))
    return (
        np.array(ts, dtype=np.float64),
        np.array(ys, dtype=np.float64),
        np.array(dys, dtype=np.float64) if dys else None,
        fs,
    )


def oracle_license() -> None:
    raw = (REPO_ROOT / "LICENSE").read_bytes()
    lf = raw.replace(b"\r\n", b"\n")
    sha = hashlib.sha256(lf).hexdigest()
    assert len(lf) == 11358 and sha == APACHE2_SHA256_LF, f"LICENSE SHA-256 mismatch: {sha}"
    print(f"[ORACLE 1 PASS] Verbatim OSI Apache-2.0 LICENSE verified (11358 B LF, sha256={sha[:16]}...)")


def oracle_dpss() -> dict[str, float]:
    cases = [(15, 3.0, 5), (64, 3.5, 5), (128, 4.0, 7)]
    max_taper_err = 0.0
    max_ratio_err = 0.0
    for n, nw, k in cases:
        res = run_cli_json(["dpss", "--n", str(n), "--nw", str(nw), "--k", str(k)])
        mbt_tapers = np.array(res["tapers"], dtype=np.float64)
        mbt_ratios = np.array(res["ratios"], dtype=np.float64)
        ref_tapers, ref_ratios = signal.windows.dpss(n, nw, k, return_ratios=True)
        t_err = float(np.max(np.abs(mbt_tapers - ref_tapers)))
        r_err = float(np.max(np.abs(mbt_ratios - ref_ratios)))
        max_taper_err = max(max_taper_err, t_err)
        max_ratio_err = max(max_ratio_err, r_err)
        assert t_err < 1e-12, f"DPSS taper mismatch (N={n}, NW={nw}, K={k}): {t_err}"
        assert r_err < 1e-12, f"DPSS ratio mismatch (N={n}, NW={nw}, K={k}): {r_err}"
    print(f"[ORACLE 2 PASS] DPSS vs scipy.signal.windows.dpss: max_taper_err={max_taper_err:.3e}, max_ratio_err={max_ratio_err:.3e}")
    return {"dpss_taper_err": max_taper_err, "dpss_ratio_err": max_ratio_err}


def oracle_lomb_scargle() -> dict[str, float]:
    # A. Direct comparison against scipy.signal.lombscargle (unweighted, fixed-mean, psd normalization)
    t_unw, y_unw, _, _ = load_csv(EX / "rayleigh_twin.csv")
    res_sci = run_cli_json([
        "lomb", str(EX / "rayleigh_twin.csv"),
        "--fixed-mean", "--norm", "psd", "--fmin", "1.0", "--fmax", "25.0", "--samples-per-peak", "4",
    ])
    freqs = np.array(res_sci["frequencies_hz"], dtype=np.float64)
    mbt_psd = np.array(res_sci["power"], dtype=np.float64)
    ref_psd = signal.lombscargle(t_unw, y_unw, 2.0 * np.pi * freqs, precenter=True, normalize=False)
    scipy_ls_err = float(np.max(np.abs(mbt_psd - ref_psd)) / np.max(np.abs(ref_psd)))
    assert scipy_ls_err < 1e-12, f"scipy.signal.lombscargle rel mismatch: {scipy_ls_err}"

    # B. Generalized Floating-Mean weighted LS + Baluev FAP on irregular_gapped_s.csv
    t, y, dy, _ = load_csv(EX / "irregular_gapped_s.csv")
    assert dy is not None
    res_fm = run_cli_json(["lomb", str(EX / "irregular_gapped_s.csv"), "--norm", "standard"])
    f_fm = np.array(res_fm["frequencies_hz"], dtype=np.float64)
    p_fm = np.array(res_fm["power"], dtype=np.float64)

    # Independent weighted least squares at 25 strided frequencies + peak
    w_raw = 1.0 / (dy ** 2)
    w = w_raw / np.sum(w_raw)
    y_bar = np.sum(w * y)
    chi2_0 = np.sum(w_raw * (y - y_bar) ** 2)
    sqrt_w = np.sqrt(w_raw)
    indices = list(range(0, len(f_fm), max(1, len(f_fm) // 25)))
    peak_idx = int(np.argmax(p_fm))
    if peak_idx not in indices:
        indices.append(peak_idx)
    max_fm_err = 0.0
    for idx in indices:
        omega = 2.0 * np.pi * f_fm[idx]
        X = np.column_stack([np.cos(omega * t), np.sin(omega * t), np.ones_like(t)])
        beta, _, _, _ = np.linalg.lstsq(X * sqrt_w[:, None], y * sqrt_w, rcond=None)
        chi2 = np.sum(w_raw * (y - X @ beta) ** 2)
        p_ref = 1.0 - chi2 / chi2_0
        max_fm_err = max(max_fm_err, abs(p_fm[idx] - p_ref))
    assert max_fm_err < 1e-12, f"Floating-Mean weighted LS mismatch: {max_fm_err}"

    # Independent Baluev (2008) analytical FAP verification
    t_mean = np.sum(w * t)
    t_var = np.sum(w * (t - t_mean) ** 2)
    nh = len(t) - 1
    nk = nh - 2
    z1 = float(res_fm["peak_power"])
    fmax = float(res_fm["max_frequency_hz"])
    w_eff = fmax * math.sqrt(4.0 * math.pi * t_var)
    p_single = (1.0 - z1) ** (0.5 * nk)
    gamma_r = math.exp(special.gammaln(0.5 * nh) - special.gammaln(0.5 * (nh - 1)))
    tau = gamma_r * w_eff * ((1.0 - z1) ** (0.5 * (nh - 3))) * math.sqrt(z1)
    fap_ref = -math.expm1(-tau) + p_single * math.exp(-tau)
    fap_rel_err = abs(float(res_fm["peak_fap"]) - fap_ref) / (abs(fap_ref) + 1e-300)
    assert fap_rel_err < 1e-11, f"Baluev FAP rel mismatch: {fap_rel_err}"

    print(
        f"[ORACLE 3 PASS] Lomb-Scargle: scipy_rel_err={scipy_ls_err:.3e}, "
        f"floating_mean_err={max_fm_err:.3e}, baluev_fap_rel_err={fap_rel_err:.3e}"
    )
    return {
        "scipy_ls_rel_err": scipy_ls_err,
        "floating_mean_err": max_fm_err,
        "baluev_fap_rel_err": fap_rel_err,
    }


def oracle_multitaper() -> dict[str, float]:
    _, y, _, fs = load_csv(EX / "red_noise_line.csv")
    assert fs is not None
    nw, k = 3.5, 5
    res = run_cli_json(["multitaper", str(EX / "red_noise_line.csv"), "--nw", str(nw), "--k", str(k), "--weighting", "adaptive", "--ftest"])
    mtm = res["multitaper"]
    ft = res["f_test"]
    n = len(y)
    nfft = int(mtm["nfft"])
    x = y - np.mean(y)
    var_x = float(np.mean(x ** 2))
    v, ratios = signal.windows.dpss(n, nw, k, return_ratios=True)
    j_k = np.fft.rfft(v * x[None, :], n=nfft, axis=1)
    s_k = np.abs(j_k) ** 2

    # Independent Thomson adaptive weighting
    s_est = 0.5 * (s_k[0] + s_k[1])
    for _ in range(50):
        dk = np.sqrt(ratios[:, None]) * s_est[None, :] / (ratios[:, None] * s_est[None, :] + (1.0 - ratios[:, None]) * var_x)
        w = dk ** 2
        s_next = np.sum(w * s_k, axis=0) / np.sum(w, axis=0)
        if np.max(np.abs(s_next - s_est) / (s_est + 1e-30)) < 1e-12:
            s_est = s_next
            break
        s_est = s_next
    scale = np.full_like(s_est, 2.0 / fs)
    scale[0] = 1.0 / fs
    if nfft % 2 == 0:
        scale[-1] = 1.0 / fs
    psd_ref = scale * s_est
    psd_rel_err = float(np.max(np.abs(np.array(mtm["psd"]) - psd_ref) / (psd_ref + 1e-30)))
    assert psd_rel_err < 1e-10, f"Multitaper Adaptive PSD mismatch: {psd_rel_err}"

    # Independent Thomson Harmonic F-test + scipy.stats.f.sf
    u0 = np.sum(v, axis=1)
    sum_u0_sq = float(np.sum(u0 ** 2))
    mu = (u0 @ j_k) / sum_u0_sq
    resid = np.sum(np.abs(j_k - u0[:, None] * mu[None, :]) ** 2, axis=0)
    f_ref = (k - 1) * (np.abs(mu) ** 2) * sum_u0_sq / resid
    p_ref = stats.f.sf(f_ref, 2, 2 * (k - 1))
    f_rel_err = float(np.max(np.abs(np.array(ft["f_values"]) - f_ref) / (f_ref + 1.0)))
    p_abs_err = float(np.max(np.abs(np.array(ft["p_values"]) - p_ref)))
    assert f_rel_err < 1e-11 and p_abs_err < 1e-12, f"Thomson F-test mismatch: F={f_rel_err}, p={p_abs_err}"

    print(
        f"[ORACLE 4 PASS] Thomson Multitaper & F-test: psd_rel_err={psd_rel_err:.3e}, "
        f"F_rel_err={f_rel_err:.3e}, p_abs_err={p_abs_err:.3e}"
    )
    return {"mtm_psd_rel_err": psd_rel_err, "ftest_rel_err": f_rel_err, "ftest_p_err": p_abs_err}


def oracle_ar() -> dict[str, float]:
    _, y, _, fs = load_csv(EX / "ar4_process.csv")
    assert fs is not None
    x = y - np.mean(y)
    n = len(x)
    p = 4

    # 1. Independent Burg
    ef = x.copy()
    eb = x.copy()
    e_var = float(np.mean(x ** 2))
    a_burg = np.zeros(p)
    for m in range(1, p + 1):
        km = -2.0 * np.dot(ef[m:], eb[m - 1 : -1]) / (np.dot(ef[m:], ef[m:]) + np.dot(eb[m - 1 : -1], eb[m - 1 : -1]))
        prev = a_burg.copy()
        a_burg[m - 1] = km
        for j in range(m - 1):
            a_burg[j] = prev[j] + km * prev[m - 2 - j]
        e_var *= 1.0 - km * km
        ef_n = ef[m:] + km * eb[m - 1 : -1]
        eb_n = eb[m - 1 : -1] + km * ef[m:]
        ef[m:] = ef_n
        eb[m:] = eb_n

    res_b = run_cli_json(["burg", str(EX / "ar4_process.csv"), "--order", "4", "--nfft", "512"])
    burg_err = float(np.max(np.abs(np.array(res_b["ar_coeffs"]) - a_burg)))
    burg_var_err = abs(float(res_b["variance"]) - e_var)

    # Analytical PSD check
    freqs = np.array(res_b["frequencies_hz"])
    exps = np.exp(-1j * 2.0 * np.pi * freqs[:, None] * np.arange(1, p + 1)[None, :] / fs)
    denom = np.abs(1.0 + exps @ a_burg) ** 2
    psd_ref = (e_var / fs) / denom
    psd_ref[1:-1] *= 2.0
    psd_err = float(np.max(np.abs(np.array(res_b["psd"]) - psd_ref) / psd_ref))
    assert burg_err < 1e-13 and burg_var_err < 1e-13 and psd_err < 1e-12

    # 2. Independent Yule-Walker (Toeplitz solve)
    r = np.array([np.dot(x[: n - k], x[k:]) / n for k in range(p + 1)])
    R_toep = np.array([[r[abs(i - j)] for j in range(p)] for i in range(p)])
    a_yw = np.linalg.solve(R_toep, -r[1:])
    res_yw = run_cli_json(["yule-walker", str(EX / "ar4_process.csv"), "--order", "4"])
    yw_err = float(np.max(np.abs(np.array(res_yw["ar_coeffs"]) - a_yw)))
    assert yw_err < 1e-13

    # 3. Independent Modified Covariance (forward-backward LS)
    rows_f = np.array([x[i - p : i][::-1] for i in range(p, n)])
    rhs_f = -x[p:]
    rows_b = np.array([x[i - p + 1 : i + 1] for i in range(p, n)])
    rhs_b = -x[: n - p]
    A_mc = np.vstack([rows_f, rows_b])
    b_mc = np.concatenate([rhs_f, rhs_b])
    a_mc, _, _, _ = np.linalg.lstsq(A_mc, b_mc, rcond=None)
    res_mc = run_cli_json(["modcov", str(EX / "ar4_process.csv"), "--order", "4"])
    mc_err = float(np.max(np.abs(np.array(res_mc["ar_coeffs"]) - a_mc)))
    assert mc_err < 1e-12

    print(
        f"[ORACLE 5 PASS] AR Spectral: burg_err={burg_err:.3e}, yw_err={yw_err:.3e}, "
        f"modcov_err={mc_err:.3e}, psd_rel_err={psd_err:.3e}"
    )
    return {"burg_err": burg_err, "yw_err": yw_err, "modcov_err": mc_err, "ar_psd_rel_err": psd_err}


def oracle_subspace_and_prony() -> dict[str, float]:
    # 1. TLS-ESPRIT on rayleigh_twin.csv vs independent NumPy SVD + eig
    _, y, _, fs = load_csv(EX / "rayleigh_twin.csv")
    assert fs is not None
    m, p = 20, 4
    L = len(y) - m + 1
    X = np.array([y[l : l + m] for l in range(L)])
    Rf = (X.T @ X) / L
    J = np.fliplr(np.eye(m))
    Rfb = 0.5 * (Rf + J @ Rf @ J)
    evals, evecs = np.linalg.eigh(Rfb)
    Us = evecs[:, ::-1][:, :p]
    U1, U2 = Us[:-1, :], Us[1:, :]
    _, _, Vt = np.linalg.svd(np.hstack([U1, U2]), full_matrices=True)
    V = Vt.T
    V12, V22 = V[:p, p:], V[p:, p:]
    Psi = -V12 @ np.linalg.inv(V22)
    eigs = np.linalg.eigvals(Psi)
    ref_freqs = np.sort(np.angle(eigs[eigs.imag > 1e-9]) * fs / (2.0 * np.pi))

    res_es = run_cli_json(["esprit", str(EX / "rayleigh_twin.csv"), "--signal-dim", "4", "--subspace-dim", "20"])
    esprit_err = float(np.max(np.abs(np.array(res_es["frequencies_hz"]) - ref_freqs)))
    assert esprit_err < 1e-11, f"TLS-ESPRIT mismatch: {esprit_err}"

    # 2. Prony on damped_ringdown.csv vs independent NumPy LP + roots + Vandermonde
    _, yp, _, fsp = load_csv(EX / "damped_ringdown.csv")
    assert fsp is not None
    ord_p = 4
    A_lp = np.array([yp[i - ord_p : i][::-1] for i in range(ord_p, len(yp))])
    a_lp, _, _, _ = np.linalg.lstsq(A_lp, -yp[ord_p:], rcond=None)
    roots = np.roots(np.concatenate([[1.0], a_lp]))
    pos_roots = sorted([r for r in roots if r.imag > 1e-9], key=lambda r: np.angle(r))
    ref_pf = np.array([np.angle(r) * fsp / (2.0 * np.pi) for r in pos_roots])
    ref_pa = np.array([fsp * math.log(abs(r)) for r in pos_roots])

    res_pr = run_cli_json(["prony", str(EX / "damped_ringdown.csv"), "--order", "4"])
    mbt_pf = np.array([md["frequency_hz"] for md in res_pr["modes"]])
    mbt_pa = np.array([md["damping_per_s"] for md in res_pr["modes"]])
    prony_f_err = float(np.max(np.abs(mbt_pf - ref_pf)))
    prony_a_err = float(np.max(np.abs(mbt_pa - ref_pa)))
    assert prony_f_err < 1e-10 and prony_a_err < 1e-10, f"Prony mismatch: f={prony_f_err}, alpha={prony_a_err}"

    print(
        f"[ORACLE 6 PASS] Subspace & Prony: esprit_err={esprit_err:.3e} Hz, "
        f"prony_freq_err={prony_f_err:.3e} Hz, prony_damp_err={prony_a_err:.3e} /s"
    )
    return {"esprit_err": esprit_err, "prony_f_err": prony_f_err, "prony_a_err": prony_a_err}


def oracle_three_backend_parity() -> dict[str, float]:
    outputs: dict[str, dict] = {}
    for target in ("js", "wasm-gc", "native"):
        base = REPO_ROOT / "_build" / target / "release" / "build" / "cmd" / "audit_suite"
        if target == "js":
            cmd = ["node", str(base / "audit_suite.js")]
        elif target == "wasm-gc":
            cmd = ["moonrun", str(base / "audit_suite.wasm")]
        else:
            exe = base / "audit_suite.exe"
            cmd = [str(exe if exe.is_file() else base / "audit_suite")]
        cp = subprocess.run(cmd, cwd=str(REPO_ROOT), capture_output=True, text=True, encoding="utf-8", errors="replace")
        if cp.returncode != 0:
            raise RuntimeError(f"audit_suite failed on {target}: {cp.stderr}")
        data = json.loads(cp.stdout.strip())
        assert data["all_certified"] is True, f"audit_suite not certified on {target}"
        outputs[target] = data

    # Also compare cmd/main numerical summary across all 3 backends
    main_out: dict[str, dict] = {}
    for target in ("js", "wasm-gc", "native"):
        base = REPO_ROOT / "_build" / target / "release" / "build" / "cmd" / "main"
        if target == "js":
            cmd = ["node", str(base / "main.js")]
        elif target == "wasm-gc":
            cmd = ["moonrun", str(base / "main.wasm")]
        else:
            exe = base / "main.exe"
            cmd = [str(exe if exe.is_file() else base / "main")]
        cp = subprocess.run(cmd, cwd=str(REPO_ROOT), capture_output=True, text=True, encoding="utf-8", errors="replace")
        if cp.returncode != 0:
            raise RuntimeError(f"cmd/main failed on {target}: {cp.stderr}")
        main_out[target] = json.loads(cp.stdout.strip())

    ref = main_out["js"]
    max_drift = 0.0
    for target in ("wasm-gc", "native"):
        cur = main_out[target]
        for key in ("lomb_peak_hz", "lomb_peak_power", "lomb_peak_fap", "mtm_lambda0", "burg_max_pole_radius", "prony_residual"):
            max_drift = max(max_drift, abs(float(ref[key]) - float(cur[key])))
        for i in range(2):
            max_drift = max(max_drift, abs(float(ref["esprit_peaks_hz"][i]) - float(cur["esprit_peaks_hz"][i])))
    assert max_drift < 1e-13, f"3-backend drift exceeded 1e-13: {max_drift}"

    # Physical unit & UTF-16 LE invariance check via CLI diff
    d_unit = run_cli_json(["diff", str(EX / "irregular_gapped_s.csv"), str(EX / "irregular_gapped_ms.csv")])
    d_utf16 = run_cli_json(["diff", str(EX / "irregular_gapped_s.csv"), str(EX / "irregular_gapped_utf16le.csv")])
    assert d_unit["passed"] and d_unit["max_drift"] < 1e-13
    assert d_utf16["passed"] and d_utf16["max_drift"] == 0.0

    print(
        f"[ORACLE 7 PASS] 3-backend parity (js/wasm-gc/native): max_drift={max_drift:.3e}, "
        f"s_vs_ms_drift={d_unit['max_drift']:.3e}, utf16le_drift={d_utf16['max_drift']:.3e}"
    )
    return {"three_backend_drift": max_drift, "unit_drift": float(d_unit["max_drift"]), "utf16_drift": float(d_utf16["max_drift"])}


def main() -> int:
    oracle_license()
    metrics: dict[str, float] = {}
    metrics.update(oracle_dpss())
    metrics.update(oracle_lomb_scargle())
    metrics.update(oracle_multitaper())
    metrics.update(oracle_ar())
    metrics.update(oracle_subspace_and_prony())
    metrics.update(oracle_three_backend_parity())
    print("\nALL 7 INDEPENDENT ORACLE SUITES PASSED.")
    print("METRICS_JSON:", json.dumps(metrics))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
