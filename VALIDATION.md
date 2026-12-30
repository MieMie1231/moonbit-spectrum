# Validation, Numerical Accuracy & Benchmarks (`VALIDATION.md`)

All measurements below were recorded directly against `moonbit-spectrum` (`MieMie1231/spectrum@0.1.2`) on the exact verification toolchain listed in §1 (enforcing `moonc >= 1.0.0-rc3`).

---

## 1. Verified Environment

| Component | Measured Version |
|---|---|
| `moonc` | `v1.0.0-rc3+59b6157b9 (2026-12-22)` |
| `moon` / `moonrun` | `0.1.20261218 (6ec65ea 2026-12-18)` |
| Node.js | `v24.18.0` |
| Python / NumPy / SciPy | `Python 3.13.9`, `NumPy 2.5.1`, `SciPy 1.18.1` |
| OSI `LICENSE` Integrity | Verbatim Apache-2.0 (`11,358 B` LF, SHA-256 `cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30`) |

---

## 2. Independent Python/NumPy/SciPy Oracle Parity (`verification/verify_oracle.py`)

Every core numerical algorithm is cross-validated end-to-end against an independent Python 3 + NumPy/SciPy solver (executed offline on the real fixtures in `examples/`):

| Suite | Algorithm / Quantity | Reference Engine | Measured Max Drift | Gate Threshold | Result |
|---|---|---|---|---|---|
| Oracle 1 | Verbatim Apache-2.0 `LICENSE` | OSI SHA-256 (`cfc7749b...`) | `0` bytes | exact | **PASS** |
| Oracle 2 | DPSS Slepian Tapers (`N=15, 64, 128`) | `scipy.signal.windows.dpss` | **`9.853e-16`** | `< 1e-12` | **PASS** |
| Oracle 2 | DPSS Concentration Ratios `λ_k` | `scipy.signal.windows.dpss(..., return_ratios=True)` | **`1.554e-15`** | `< 1e-12` | **PASS** |
| Oracle 3 | Standard Lomb-Scargle (`psd`, fixed-mean) | `scipy.signal.lombscargle` | **`2.093e-15`** (rel) | `< 1e-12` | **PASS** |
| Oracle 3 | Floating-Mean Weighted Lomb-Scargle | Independent NumPy weighted `lstsq` | **`1.625e-15`** | `< 1e-12` | **PASS** |
| Oracle 3 | Baluev (2008) Analytical FAP | `scipy.special.gammaln` analytical formula | **`8.573e-14`** (rel) | `< 1e-11` | **PASS** |
| Oracle 4 | Thomson Adaptive Multitaper PSD | SciPy DPSS + NumPy `rfft` + Thomson fixed point | **`1.311e-11`** (rel) | `< 1e-10` | **PASS** |
| Oracle 4 | Thomson Harmonic F-test (`F` / `p`) | NumPy projection + `scipy.stats.f.sf(F, 2, 2K-2)` | **`9.379e-14`** / **`4.347e-14`** | `< 1e-11` | **PASS** |
| Oracle 5 | Burg AR(4) (`ar4_process.csv`) | Independent NumPy Burg recursion | **`1.110e-15`** | `< 1e-13` | **PASS** |
| Oracle 5 | Yule-Walker AR(4) (`ar4_process.csv`) | NumPy Toeplitz `linalg.solve` | **`1.887e-15`** | `< 1e-13` | **PASS** |
| Oracle 5 | Modified Covariance AR(4) | NumPy forward-backward `lstsq` | **`1.221e-15`** | `< 1e-12` | **PASS** |
| Oracle 5 | Continuous Analytical AR PSD | NumPy complex transfer evaluation | **`7.162e-15`** (rel) | `< 1e-12` | **PASS** |
| Oracle 6 | TLS-ESPRIT (`rayleigh_twin.csv`, `Δf < 1/T`) | NumPy `eigh` + `svd` + `eigvals` | **`1.599e-14 Hz`** | `< 1e-11` | **PASS** |
| Oracle 6 | Prony (`damped_ringdown.csv`) freq / damping | NumPy LP `lstsq` + `np.roots` | **`2.842e-14 Hz`** / **`1.599e-13 /s`** | `< 1e-10` | **PASS** |
| Oracle 7 | 3-Backend Parity (`js` / `wasm-gc` / `native`) | `cmd/main` + `cmd/audit_suite` Release outputs | **`1.776e-15`** | `< 1e-13` | **PASS** |
| Oracle 7 | Physical-Unit Invariance (`s` vs `ms`) | `irregular_gapped_s.csv` vs `irregular_gapped_ms.csv` | **`8.778e-15`** | `< 1e-13` | **PASS** |
| Oracle 7 | Encoding Invariance (`UTF-8` vs `UTF-16 LE BOM`) | `irregular_gapped_s.csv` vs `irregular_gapped_utf16le.csv` | **`0.000e+00`** | `== 0.0` | **PASS** |

### Upstream Dual-Authority Oracle Parity (`verification/verify_astropy.py --strict`)

Direct cross-verification against both upstream reference libraries (`astropy 8.0.3` and `cokelaer/spectrum 0.10.0`), executed offline and enforced in GitHub Actions CI:

| Upstream Library | Routine / Mode | Power / Coeff / Taper Drift | FAP / Variance / Ratio Drift | 1% FAL / Reflection Drift | Result |
|---|---|---|---|---|---|
| `astropy.timeseries.LombScargle` | Floating-Mean (`standard` / `model` / `log` / `psd`) | `1.45e-15` – `4.48e-15` | `0.00e+00` – `8.57e-14` | `9.14e-16` – `1.52e-14` | **PASS** |
| `astropy.timeseries.LombScargle` | Fixed-Mean (`standard` / `model` / `log` / `psd`) | `1.43e-15` – `3.55e-15` | `0.00e+00` – `8.55e-14` | `9.14e-16` – `1.52e-14` | **PASS** |
| `cokelaer/spectrum` | `arburg` (`ar4_process.csv`, `p=4`) | **`1.332e-15`** | **`1.332e-15`** | **`6.661e-16`** | **PASS** |
| `cokelaer/spectrum` | `aryule` (`ar4_process.csv`, `p=4`, biased) | **`0.000e+00`** | **`0.000e+00`** | **`0.000e+00`** | **PASS** |
| `cokelaer/spectrum` | `modcovar` (`ar4_process.csv`, `p=4`) | **`1.776e-15`** | **`4.441e-16`** | — | **PASS** |
| `cokelaer/spectrum` | `dpss` (`N=64, NW=3.5, K=5`) | **`3.537e-13`** | **`6.661e-16`** | — | **PASS** |

---

## 3. Release Performance Benchmarks (`tools/bench_perf.py`)

Measured as 5-run wall-clock median (including runtime/process startup, after 1 warmup run) on Release builds (`moon build --release --deny-warn`):

| Workload | Backend | Median (ms) | Min (ms) | Max (ms) |
|---|---|---:|---:|---:|
| `cmd/main` (Lomb-Scargle + DPSS/MTM + Burg AR + TLS-ESPRIT + Prony) | `native` | **15.51** | 15.17 | 15.80 |
| `cmd/main` | `wasm-gc` | **48.04** | 47.49 | 49.02 |
| `cmd/main` | `js` | **80.45** | 79.16 | 82.09 |
| `cmd/audit_suite` (6 Audit Certificates, 23 independent checks) | `native` | **16.57** | 16.41 | 17.33 |
| `cmd/audit_suite` | `wasm-gc` | **54.31** | 52.77 | 54.66 |
| `cmd/audit_suite` | `js` | **95.34** | 93.48 | 96.26 |

---

## 4. Test Coverage, Static Safety & P0-5 Tamper-Detection Negative Controls

| Verification Gate | Result | Notes |
|---|---|---|
| Static Safety Scan (all 21 non-test `.mbt` files) | **0 violations** | 0 `.unwrap()`, 0 `panic()`, 0 `abort()`, 0 `todo()`, 0 `Err(_) => ()`, 0 `_ => ()` |
| `moon fmt --check` & `.mbti` diff check | **PASS** | `// Generated file, DON'T EDIT IT` (`moonc v1.0.0-rc3`) |
| `moon check --target all --deny-warn` | **PASS** | 0 warnings, 0 errors across `js`, `wasm-gc`, `native` |
| `moon test --deny-warn` × 3 backends (debug + `--release`) | **73 / 73 × 6 = 438 PASS** | 4 `linalg_wbtest.mbt` + 63 `spectrum_test.mbt` + 6 `README.mbt.md` `mbt check` doc-tests across `js`/`wasm-gc`/`native` in both debug and `--release` modes |
| `tools/ci-consumers.py` CLI Contracts | **40 / 40 PASS** | Exit codes `0`/`2`/`3`, `--stdin`, UTF-16 LE/BE BOM, `s`/`ms`/`day` diff, 16 MiB cap, `--out --exclusive`, auto-MDL, strict non-positive flag rejection, HTML escaping |
| `tools/ci-public-consumer.py` External Consumer | **3 / 3 Backends PASS** | `examples/public_consumer/` verified bit-identical across `js`, `wasm-gc`, `native` |
| `tools/ci-package.py` Archive & Mutant Gate | **PASS + 9 / 9 Mutants Rejected** | Verifies all 11 required artifacts + OSI `LICENSE` SHA-256 + rejects missing/tampered/leaked/traversal mutants |

### P0-5 Negative-Control Tamper Detection Summary

Seven dedicated negative-control tests in `spectrum_test.mbt` prove that no audit routine can be fooled by subtly falsified outputs:

1. `audit_lomb` rejects nudging `peak_power` (`+0.005`), faking `peak_fap` (including tiny `1e-38` → `5e-11` relative shifts), altering `best_fit.amplitude`, swapping `peak_frequency_hz`, tampering `time_variance_s2`, or tampering `fap_level_001`.
2. `audit_dpss` rejects perturbing a single taper entry (`+0.002`) or shifting a concentration ratio (`-0.001`).
3. `audit_multitaper` rejects inflating a single PSD bin (`×1.02`) or falsifying `eigenspectra_mean_power` (`×1.05`).
4. `audit_ar` rejects perturbing `ar_coeffs[0]` (`+0.001`), injecting an unstable reflection coefficient (`|k| >= 1`), flipping `is_stable`, shifting `max_pole_radius`, or tampering an evaluated `ar_psd` bin.
5. `audit_subspace` fails closed (`certified = false`) on empty input (no silent empty-pass illusion), shifted `esprit.frequencies_hz[0]` (`+0.02 Hz`), shifted `music.peak_frequencies_hz[0]`, or tampered `prony.relative_residual`.

---

## 5. Out-of-Spec Non-Goals

The following items are intentionally outside the scope of `MieMie1231/spectrum@0.1.2` and are explicitly documented rather than silently approximated:

- **Native C/Fortran FFI (FFTW, LAPACK, BLAS, CUDA)**: All transforms and eigensolvers are implemented in clean-room pure MoonBit for portable `js`, `wasm-gc`, and `native` execution without native shared libraries.
- **2D / Spatial-Image Spectral Estimation & Beamforming Arrays**: This release targets 1D time-series signals (unevenly or uniformly sampled).
- **Uniform-Grid FIR/IIR Filtering, STFT, MFCC, CQT, and Griffin-Lim**: Already served in the Mooncakes ecosystem by `moonbitstack/moondsp` and `HK-SHAO/dsp`.
- **Interactive Desktop GUI / Matplotlib Plotting**: Visualization is delivered as deterministic, zero-dependency offline SVG and HTML5 outputs.
- **Hardware Audio/DAQ Streaming Drivers**: File and `--stdin` batch/streaming I/O is handled at the CLI boundary (`tools/spectrum.cjs`), keeping the MoonBit library pure and sandbox-safe.
