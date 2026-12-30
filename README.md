# moonbit-spectrum (`MieMie1231/spectrum`)

Clean-room spectral analysis library and CLI in pure MoonBit targeting **`js`**, **`wasm-gc`**, and **`native`** with zero third-party runtime dependencies.

`moonbit-spectrum` brings advanced uneven-sampling, multitaper, parametric autoregressive, and subspace super-resolution spectral estimation to MoonBit:

- **Lomb-Scargle Uneven-Sampling Periodogram** (`lomb_scargle.mbt`): Standard and **Generalized Floating-Mean** (Zechmeister & Kürster 2009) with per-point uncertainties `dy`, all 4 standard normalizations (`standard`, `model`, `log`, `psd`), exact **Baluev (2008)** analytical False Alarm Probability (`false_alarm_probability` & `false_alarm_level`), sinusoid reconstruction, and automatic frequency grids.
- **Thomson Multitaper Spectral Estimation** (`multitaper.mbt`): Exact **DPSS (Slepian tapers)** via Slepian's (1978) commuting symmetric tridiagonal matrix (Sturm bisection + inverse iteration + Toeplitz sinc concentration ratios `λ_k`, verified to **`9.85e-16`** against `scipy.signal.windows.dpss`), Uniform / Eigenvalue / **Thomson Adaptive** weighting, and **Thomson's Harmonic F-test** with exact closed-form `F_{2, 2K-2}` tail probabilities.
- **Parametric Autoregressive (AR) Spectral Estimation** (`ar_spectral.mbt`): **Burg Maximum-Entropy** (guaranteed `|k_m| < 1` stable minimum-phase poles), **Yule-Walker** (biased autocorrelation + Levinson-Durbin), **Modified Covariance** (Marple forward-backward least squares), automatic order selection (**AIC, AICc, BIC, FPE**), companion-matrix Francis QR + Aberth pole extraction, and continuous analytical PSD evaluation.
- **Subspace Super-Resolution & Damped-Exponential Decomposition** (`subspace.mbt`): **MUSIC** pseudospectrum, gridless **TLS-ESPRIT** (resolving twin sinusoids closer than the Fourier Rayleigh `1/T` limit to `< 1e-12 Hz`), **Wax-Kailath MDL / AIC** automatic signal-subspace order estimation, and **Prony's method** recovering both frequencies and exponential damping factors.
- **Fail-Closed Encoding, Physical-Unit Invariance, Independent Audits & Offline Visuals** (`encoding.mbt`, `parser.mbt`, `audit.mbt`, `svg.mbt`, `report.mbt`): Pure-MoonBit strict `Bytes` decoder (UTF-8, UTF-8 BOM, UTF-16 LE/BE BOM), `# TIME_UNIT: s | ms | day` scaling invariance, independent fail-closed mathematical audit certificates, offline multi-panel SVG, and self-contained HTML5 dashboards.

> **Live on Mooncakes**: `MieMie1231/spectrum@0.1.2` is published on [mooncakes.io](https://mooncakes.io/docs/MieMie1231/spectrum) (`moon add MieMie1231/spectrum@0.1.2`), targeting **`moonc >= 1.0.0-rc3`** with 3-backend debug & `--release` CI verification plus strict Astropy + `cokelaer/spectrum` oracles.

---

## Ecosystem Context & Differentiation

Based on a catalog scan of `mooncakes.io` (**5,021 packages** as of `2026-12-29`) and GitHub (`language:MoonBit`), existing DSP packages focus on uniform-grid filtering and audio/STFT transforms, while `moonbit-spectrum` covers irregular-time, multitaper, parametric AR, and subspace super-resolution estimation:

| Capability | `moonbitstack/moondsp@0.1.7` | `HK-SHAO/dsp@0.2.0` | `MieMie1231/spectrum@0.1.2` |
|---|---|---|---|
| Uniform FIR/IIR filtering, STFT, MFCC, CQT, Griffin-Lim | Yes | Yes (FFT/STFT/Griffin-Lim) | Out of scope (complementary) |
| Uneven/gapped Lomb-Scargle + Floating-Mean + Baluev FAP | No | No | **Yes** |
| Exact DPSS Slepian tapers + Thomson Adaptive PSD + F-test | No | No | **Yes** |
| Parametric AR (Burg / Yule-Walker / Modified Covariance + AICc/BIC) | No | No | **Yes** |
| Sub-Rayleigh MUSIC / TLS-ESPRIT / MDL & Prony damped modes | No | No | **Yes** |
| Strict UTF-8/UTF-16 BOM byte parser + physical-unit invariance + audit certificates | No | No | **Yes** |

---

## Architecture & Module Map

```text
moonbit-spectrum/
├── types.mbt                # Structured SpectrumError, Complex, configs, result & audit structs
├── encoding.mbt             # Pure-MoonBit strict Bytes decoder (UTF-8/BOM, UTF-16 LE/BE BOM, 16 MiB cap)
├── parser.mbt               # Fail-closed CSV parser (# TIME_UNIT: s|ms|day, # FS:, CRLF, Fortran D-exp)
├── linalg.mbt               # Clean-room FFT/DFT, Sturm tridiagonal, Jacobi eig/SVD, Householder QR, Francis QR + Aberth roots
├── lomb_scargle.mbt         # Standard & Floating-Mean Lomb-Scargle, 4 normalizations, Baluev FAP/FAL, autofrequency
├── multitaper.mbt           # Exact DPSS Slepian tapers, Uniform/Eigen/Adaptive Multitaper PSD, Thomson Harmonic F-test
├── ar_spectral.mbt          # Burg, Yule-Walker, Modified Covariance AR, AIC/AICc/BIC/FPE, poles, continuous AR PSD
├── subspace.mbt             # MUSIC pseudospectrum, TLS-ESPRIT, Wax-Kailath MDL/AIC order, Prony decomposition
├── audit.mbt                # Independent fail-closed audit_lomb, audit_dpss, audit_multitaper, audit_ar, audit_subspace
├── svg.mbt                  # Multi-panel offline SVG visualization (Lomb-Scargle + FAP, MTM vs AR dB, MUSIC + ESPRIT)
├── report.mbt               # Offline HTML5 dashboard & versioned canonical JSON emitters
├── pkg.generated.mbti       # Frozen MoonBit 1.0 public interface snapshot
├── cmd/
│   ├── main/                # End-to-end 5-method spectral summary executable
│   ├── audit_suite/         # Independent 6-certificate mathematical audit runner
│   ├── render_svg/          # Multi-panel SVG generator executable
│   └── render_html/         # Offline HTML5 dashboard generator executable
├── js/                      # CJS foreign library exports (`pkgtype(kind: "foreign_library")`)
├── tools/
│   ├── spectrum.cjs         # Production Node CLI (13 subcommands, 16 MiB cap, atomic --out --exclusive)
│   ├── check-moonc-version.py
│   ├── verify-package.py    # Archive integrity & OSI LICENSE SHA-256 verifier
│   ├── ci-package.py        # Genuine archive check + 9 adversarial ZIP mutant rejections
│   ├── ci-consumers.py      # 40 subprocess CLI contract tests
│   ├── ci-public-consumer.py
│   └── bench_perf.py        # 5-run median Release benchmark across js, wasm-gc, native
├── examples/                # 7 deterministic CSV fixtures + standalone examples/public_consumer/
└── verification/            # Offline Python+NumPy/SciPy & optional Astropy/spectrum oracles
```

All core math, parsing, decoding, auditing, JSON formatting, SVG rendering, and HTML generation execute in pure MoonBit. The Node wrapper (`tools/spectrum.cjs`) performs only CLI argument parsing, bounded byte I/O, atomic file creation, and process exit-code mapping.

---

## Quickstart

### Prerequisites
- MoonBit toolchain **`moonc >= 1.0.0-rc3`** (verified on `moonc v1.0.0-rc3+59b6157b9`)
- Node.js `>= 20` (for `tools/spectrum.cjs` CLI and JS backend)
- Python `>= 3.11` with `numpy` and `scipy` (for offline oracle verification only)

### Install via Mooncakes.io

```bash
moon add MieMie1231/spectrum@0.1.2
```

### Build & Test Locally

```bash
git clone https://github.com/MieMie1231/moonbit-spectrum.git
cd moonbit-spectrum

# Compiler floor (>= 1.0.0-rc3), format, frozen public interface, and static check
python3 tools/check-moonc-version.py
moon fmt --check
moon info --target wasm-gc
moon check --target all --deny-warn

# Full test suite (73 tests incl. 6 README.mbt.md doc-tests) on all 3 backends (debug + --release)
moon test --target js --deny-warn
moon test --target wasm-gc --deny-warn
moon test --target native --deny-warn
moon test --target js --release --deny-warn
moon test --target wasm-gc --release --deny-warn
moon test --target native --release --deny-warn

# Release builds for all 3 backends (generates js CJS bundle + 4 cmd/* executables)
moon build --target js --release --deny-warn
moon build --target wasm-gc --release --deny-warn
moon build --target native --release --deny-warn
```

### Consuming as a Local Workspace Dependency (`moon.work`)

See `examples/public_consumer/` for a complete standalone consumer module that imports `MieMie1231/spectrum@0.1.2` via a local `moon.work` workspace and runs identically across `js`, `wasm-gc`, and `native`:

```moonbit
// examples/public_consumer/moon.mod
name = "MieMie1231/spectrum_consumer"
version = "0.1.2"
license = "Apache-2.0"
preferred_target = "wasm-gc"

import {
  "MieMie1231/spectrum@0.1.2",
}
```

```bash
python3 tools/ci-public-consumer.py
```

---

## Public Library API Reference

Every fallible API returns `Result[T, SpectrumError]` with structured error variants (`InvalidInput`, `EncodingError`, `ParseError(line, msg)`, `NumericalError`, `SizeLimitExceeded(actual, limit)`). Zero `.unwrap()`, `panic()`, `abort()`, `todo()`, or silent wildcard ignores exist across all non-test `.mbt` files.

### 1. Strict Byte Decoding & CSV Signal Parsing
- `decode_text_bytes(bytes : Bytes) -> Result[String, SpectrumError]`
  - Strict pure-MoonBit decoder supporting UTF-8 (with optional `EF BB BF` BOM), UTF-16 LE BOM (`FF FE`), and UTF-16 BE BOM (`FE FF`). Enforces `MAX_INPUT_BYTES = 16,777,216` (16 MiB) and rejects invalid/overlong UTF-8, lone surrogates, odd-length UTF-16 streams, and embedded NUL bytes.
- `parse_signal_bytes(bytes : Bytes) -> Result[SignalDataset, SpectrumError]`
- `parse_signal_csv(text : String) -> Result[SignalDataset, SpectrumError]`
  - Parses 1-column (`y` with `# FS:`), 2-column (`t,y`), and 3-column (`t,y,dy`) CSV files with CRLF/LF and Fortran `D`-exponents.
  - Explicitly honors `# TIME_UNIT: s | ms | day` (scaling all timestamps to SI seconds) and `# FS: <hz>`, rejecting unrecognized semantic directives (e.g. `# SCALE:`, `# ENDIAN:`) with 1-based line numbers.

### 2. Lomb-Scargle Uneven-Sampling Spectral Analysis
- `autofrequency(times_s, samples_per_peak?, nyquist_factor?, minimum_frequency?, maximum_frequency?) -> Result[Array[Double], SpectrumError]`
- `lomb_scargle_power(times_s, values, frequencies_hz, dy?, config?) -> Result[Array[Double], SpectrumError]`
- `lomb_scargle_model(times_s, values, frequency_hz, dy?, config?) -> Result[SinusoidFit, SpectrumError]`
- `evaluate_sinusoid(fit, times_s) -> Array[Double]`
- `false_alarm_probability(power, max_frequency_hz, sample_count, time_variance_s2, normalization?, floating_mean?) -> Result[Double, SpectrumError]`
- `false_alarm_level(fap, max_frequency_hz, sample_count, time_variance_s2, normalization?, floating_mean?) -> Result[Double, SpectrumError]`
- `lomb_scargle(times_s, values, frequencies_hz?, dy?, config?) -> Result[LombResult, SpectrumError]`

### 3. Thomson Multitaper & DPSS Slepian Tapers
- `dpss(n, nw, k?) -> Result[DpssResult, SpectrumError]`
  - Computes orthonormal Slepian tapers `V` (`||V^T V - I||_F < 1e-14`), tridiagonal eigenvalues, and exact Toeplitz sinc spectral concentration ratios `λ_k`.
- `multitaper_psd(values, sample_rate_hz, nw?, k?, nfft?, weighting?, demean?) -> Result[MultitaperResult, SpectrumError]`
  - Supports `Uniform`, `Eigen`, and `Adaptive` (Thomson 1982 fixed-point leakage suppression), returning one-sided PSD (`unit^2/Hz`), effective degrees of freedom `dof[j] ∈ [2, 2K]`, and Parseval eigenspectra mean power.
- `thomson_f_test(values, sample_rate_hz, nw?, k?, nfft?, demean?) -> Result[HarmonicFTestResult, SpectrumError]`
  - Computes Thomson's line-component F-statistic and exact closed-form `F_{2, 2K-2}` survival probability `p = (1 + F / (K - 1))^{-(K - 1)}`.

### 4. Parametric Autoregressive (AR) Spectral Estimation
- `ar_burg(values, order, sample_rate_hz?, demean?) -> Result[ArModel, SpectrumError]`
- `ar_yule_walker(values, order, sample_rate_hz?, demean?) -> Result[ArModel, SpectrumError]`
- `ar_modcov(values, order, sample_rate_hz?, demean?) -> Result[ArModel, SpectrumError]`
- `ar_fit(values, order, estimator?, sample_rate_hz?, demean?) -> Result[ArModel, SpectrumError]`
- `ar_criterion_score(model, criterion) -> Result[Double, SpectrumError]`
- `select_ar_order(values, max_order, estimator?, criterion?, sample_rate_hz?, demean?) -> Result[ArOrderSelection, SpectrumError]`
- `ar_psd_at(model, frequency_hz, one_sided?) -> Result[Double, SpectrumError]`
- `ar_psd(model, nfft?, frequencies_hz?) -> Result[ArPsdResult, SpectrumError]`

### 5. Subspace Super-Resolution & Prony Damped Exponentials
- `estimate_subspace_order(values, subspace_dim?, demean?) -> Result[SubspaceOrderResult, SpectrumError]` (Wax-Kailath MDL & AIC)
- `music_spectrum(values, sample_rate_hz, signal_dim, subspace_dim?, nfft?, demean?) -> Result[MusicResult, SpectrumError]`
- `esprit_frequencies(values, sample_rate_hz, signal_dim, subspace_dim?, demean?) -> Result[EspritResult, SpectrumError]`
- `prony_decompose(values, order, sample_rate_hz?) -> Result[PronyResult, SpectrumError]`

### 6. Independent Audit Certificates, Visualization & Canonical JSON
- `audit_lomb`, `audit_dpss`, `audit_multitaper`, `audit_ar`, `audit_subspace` -> `AuditCertificate`
- `render_dashboard_svg`, `render_lomb_svg`, `render_dashboard_html` -> `String`
- `lomb_result_to_json`, `dpss_result_to_json`, `multitaper_result_to_json`, `harmonic_ftest_to_json`, `ar_result_to_json`, `ar_order_selection_to_json`, `subspace_order_to_json`, `music_result_to_json`, `esprit_result_to_json`, `prony_result_to_json`, `audit_certificate_to_json`

See [`README.mbt.md`](README.mbt.md) for 6 executable `mbt check` code examples covering every domain.

---

## CLI Reference (`tools/spectrum.cjs`)

After building the JS target (`moon build --target js --release --deny-warn`), run any of the 13 subcommands from any working directory:

```bash
# 1. Generalized Floating-Mean Lomb-Scargle + Baluev FAP on uneven gapped timestamps
node tools/spectrum.cjs lomb examples/irregular_gapped_s.csv --norm standard

# 2. Exact DPSS Slepian tapers (N=64, NW=3.5, K=5)
node tools/spectrum.cjs dpss --n 64 --nw 3.5 --k 5

# 3. Thomson Adaptive Multitaper PSD + Harmonic F-test on red noise + coherent line
node tools/spectrum.cjs multitaper examples/red_noise_line.csv --nw 3.5 --k 5 --weighting adaptive --ftest

# 4. Burg AR with automatic AICc order selection (selects order 4 on ar4_process.csv)
node tools/spectrum.cjs burg examples/ar4_process.csv --auto-order aicc --max-order 8

# 5. Yule-Walker & Modified Covariance (Marple) AR estimators
node tools/spectrum.cjs yule-walker examples/ar4_process.csv --order 4
node tools/spectrum.cjs modcov examples/ar4_process.csv --order 4

# 6. Sub-Rayleigh super-resolution with MUSIC and gridless TLS-ESPRIT (10.0 & 10.55 Hz, df < 1/T)
node tools/spectrum.cjs music examples/rayleigh_twin.csv --signal-dim 4 --subspace-dim 20
node tools/spectrum.cjs esprit examples/rayleigh_twin.csv --signal-dim 4 --subspace-dim 20

# 7. Prony damped-exponential frequency & damping recovery
node tools/spectrum.cjs prony examples/damped_ringdown.csv --order 4

# 8. Fail-closed mathematical audit certificate (exit 0 certified, exit 3 failed)
node tools/spectrum.cjs audit examples/ar4_process.csv --mode burg --order 4

# 9. Physical-unit (s vs ms) & encoding (UTF-8 vs UTF-16 LE BOM) invariance diff gate
node tools/spectrum.cjs diff examples/irregular_gapped_s.csv examples/irregular_gapped_ms.csv
node tools/spectrum.cjs diff examples/irregular_gapped_s.csv examples/irregular_gapped_utf16le.csv

# 10. Offline multi-panel SVG & HTML5 dashboard with atomic exclusive output
node tools/spectrum.cjs render-svg examples/ar4_process.csv --out spectrum.svg --exclusive
node tools/spectrum.cjs render-html examples/ar4_process.csv --out dashboard.html --exclusive

# 11. Raw binary --stdin streaming (UTF-8 or UTF-16 LE/BE BOM, 16 MiB cap)
node tools/spectrum.cjs lomb --stdin < examples/irregular_gapped_utf16le.csv
```

### Deterministic CLI Exit Codes

| Exit Code | Meaning |
|---|---|
| `0` | Command succeeded, audit certified (`certified: true`), or `diff` within `--tol` |
| `2` | Invalid arguments, I/O error, >16 MiB payload, invalid UTF-8/UTF-16/NUL, parse error, or `--exclusive` file collision |
| `3` | Audit certification failed (`certified: false`) or `diff` drift exceeded `--tol` |

---

## Verified Numerical Accuracy & Release Timings

Full tables and reproduction commands are recorded in [`VALIDATION.md`](VALIDATION.md).

### Independent Python 3 + NumPy/SciPy Oracle Summary (`verification/verify_oracle.py`)

| Algorithm | Independent Reference | Max Measured Drift |
|---|---|---|
| DPSS Slepian Tapers & Ratios (`N=15, 64, 128`) | `scipy.signal.windows.dpss` | **`9.85e-16`** (tapers) / **`1.55e-15`** (ratios) |
| Standard & Floating-Mean Lomb-Scargle + Baluev FAP | `scipy.signal.lombscargle` + NumPy weighted `lstsq` + `gammaln` | **`2.09e-15`** / **`1.63e-15`** / **`8.57e-14`** |
| Thomson Adaptive Multitaper PSD & Harmonic F-test | SciPy DPSS + NumPy `rfft` + `scipy.stats.f.sf` | **`1.31e-11`** / **`9.38e-14`** (`p`: **`4.35e-14`**) |
| Burg / Yule-Walker / Modified Covariance AR + PSD | Independent NumPy solvers | **`1.11e-15`** / **`1.89e-15`** / **`1.22e-15`** (`PSD`: **`7.16e-15`**) |
| TLS-ESPRIT (`rayleigh_twin.csv`) & Prony (`damped_ringdown.csv`) | Independent NumPy `eigh`/`svd`/`roots` | **`1.60e-14 Hz`** / **`2.84e-14 Hz`**, **`1.60e-13 /s`** |
| 3-Backend Parity (`js` / `wasm-gc` / `native`) | Release `cmd/main` + `cmd/audit_suite` | **`1.78e-15`** |
| Unit (`s` vs `ms`) & Encoding (`UTF-8` vs `UTF-16 LE BOM`) Invariance | `tools/spectrum.cjs diff` | **`8.78e-15`** / **`0.00e+00`** |

### Release Performance (`tools/bench_perf.py`, 5-run median wall-clock incl. startup)

| Workload | `native` | `wasm-gc` | `js` |
|---|---:|---:|---:|
| `cmd/main` (full 5-method spectral pipeline) | **15.51 ms** | **48.04 ms** | **80.45 ms** |
| `cmd/audit_suite` (6 certificates, 23 independent checks) | **16.57 ms** | **54.31 ms** | **95.34 ms** |

---

## Verification & Quality Gates

Run the complete local verification suite matching `.github/workflows/ci.yml`:

```bash
python3 tools/check-moonc-version.py              # moonc >= 1.0.0-rc3
moon fmt --check
moon info --target wasm-gc && git diff --exit-code -- '*.mbti'
moon check --target all --deny-warn
moon test --target js --deny-warn                 # 73/73 debug (incl. 6 README.mbt.md + 7 P0-5 controls)
moon test --target wasm-gc --deny-warn            # 73/73 debug
moon test --target native --deny-warn             # 73/73 debug
moon test --target js --release --deny-warn       # 73/73 release
moon test --target wasm-gc --release --deny-warn  # 73/73 release
moon test --target native --release --deny-warn   # 73/73 release
python3 tools/ci-package.py                       # genuine archive + 9/9 adversarial mutants rejected
python3 tools/ci-consumers.py                     # 40/40 CLI subprocess contract tests
python3 tools/ci-public-consumer.py               # standalone consumer across js/wasm-gc/native
python3 verification/verify_oracle.py             # 7/7 independent NumPy/SciPy oracle suites
python3 verification/verify_astropy.py --strict   # Astropy (float/fixed × 4 norms) + cokelaer/spectrum (arburg/aryule/modcovar/dpss)
python3 tools/bench_perf.py                       # 5-run median Release benchmark
```

---

## License & Provenance

- Licensed under verbatim OSI **Apache License 2.0** — see [`LICENSE`](LICENSE) and [`NOTICE`](NOTICE).
- Detailed fixture and peer-reviewed literature provenance is documented in [`SOURCES.md`](SOURCES.md).
- Project scope and concise registration summary are documented in [`PROPOSAL.md`](PROPOSAL.md).
