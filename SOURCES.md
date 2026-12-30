# Legal Provenance & Sources (`SOURCES.md`)

`moonbit-spectrum` (`MieMie1231/spectrum@0.1.2`) is an original clean-room MoonBit implementation licensed under verbatim OSI **Apache License 2.0** (`LICENSE`, 11,358 bytes LF, SHA-256 `cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30`).

No third-party source code, compiled binaries, or copyrighted datasets are copied into this repository or packaged archive (`moon package --list` excludes `verification/` and `examples/public_consumer/`).

---

## Tier 1 — Original Synthetic Fixtures (Apache-2.0, Created for This Repository)

All 7 CSV datasets in `examples/` are deterministically generated synthetic mathematical signals created from first principles specifically for unit, invariance, CLI, and independent oracle testing:

| Fixture Path | Encoding / Units | Mathematical Construction | Purpose |
|---|---|---|---|
| `examples/irregular_gapped_s.csv` | UTF-8, `# TIME_UNIT: s` | 120 uneven timestamps in `[0, 18]` s with gaps `[4.5, 7.2]` s and `[12.1, 14.3]` s; `1.5 + 2.0 cos(2π·0.35t - 0.4) + 0.9 sin(2π·0.85t + 0.3) + N(0, 0.08)` with per-point `dy` | Floating-Mean Lomb-Scargle + Baluev FAP benchmark |
| `examples/irregular_gapped_ms.csv` | UTF-8, `# TIME_UNIT: ms` | Exact millisecond scaling (`t_ms = 1000 * t_s`) of `irregular_gapped_s.csv` | Physical-unit invariance twin (`s` vs `ms`) |
| `examples/irregular_gapped_utf16le.csv` | UTF-16 LE BOM (`FF FE`), `# TIME_UNIT: s` | Exact UTF-16 LE BOM re-encoding of `irregular_gapped_s.csv` | Vendor text-encoding invariance twin (`UTF-8` vs `UTF-16 LE BOM`) |
| `examples/rayleigh_twin.csv` | UTF-8, `# TIME_UNIT: s`, `# FS: 64.0` | 64 samples (`T = 1.0 s`, Rayleigh limit `1/T = 1.0 Hz`); `1.2 cos(2π·10.0t + 0.25) + 1.0 cos(2π·10.55t - 0.6) + N(0, 0.005)` (`Δf = 0.55 Hz < 1/T`) | Sub-Rayleigh super-resolution benchmark for MUSIC & TLS-ESPRIT |
| `examples/red_noise_line.csv` | UTF-8, `# TIME_UNIT: s`, `# FS: 100.0` | 256 samples of AR(1) red noise (`φ = 0.85`, `σ = 0.35`) plus coherent `0.9 cos(2π·18.75t + 0.5)` line | Thomson Multitaper Adaptive PSD & Harmonic F-test benchmark |
| `examples/ar4_process.csv` | UTF-8, `# TIME_UNIT: s`, `# FS: 100.0` | 256 post-burn-in samples of stable AR(4) with poles at `r₁ = 0.92 @ 12 Hz` and `r₂ = 0.88 @ 31 Hz` (`a = [-0.69340, 0.75177, -0.49032, 0.65545]`) | Burg / Yule-Walker / Modified Covariance AR & AICc/BIC order selection |
| `examples/damped_ringdown.csv` | UTF-8, `# TIME_UNIT: s`, `# FS: 100.0` | 96 samples of `2.0 exp(-2.5t) cos(2π·8.0t + 0.3) + 1.2 exp(-4.0t) cos(2π·22.5t - 0.7)` | Prony frequency & exponential damping recovery |

---

## Tier 2 — Public Domain Data

None bundled. All bundled fixtures belong to Tier 1 above.

---

## Tier 3 — Peer-Reviewed Literature & Permissive Upstream References (Clean-Room & Offline Oracle Isolation)

### Algorithmic & API Scope Inspirations (Permissive Licenses Preserved in `NOTICE`)
1. **`cokelaer/spectrum`** — <https://github.com/cokelaer/spectrum> (BSD-3-Clause; Copyright (c) 2011–2025 Thomas Cokelaer and contributors). Used as API/convention inspiration for Burg (`arburg`), Yule-Walker (`aryule`), Modified Covariance (`modcovar`), DPSS/Multitaper (`dpss`, `pmtm`), and MUSIC/EV subspace estimators. Optional offline cross-check isolated in `verification/verify_astropy.py`.
2. **`astropy/astropy` (`astropy.timeseries.LombScargle`)** — <https://github.com/astropy/astropy> (BSD-3-Clause; Copyright (c) 2011–2025 The Astropy Developers). Used as mathematical convention reference for the 4 normalizations (`standard`, `model`, `log`, `psd`), `autofrequency`, and Baluev (2008) analytical FAP / FAL. Offline cross-check isolated in `verification/verify_astropy.py`.
3. **`scipy/scipy`** — <https://github.com/scipy/scipy> (BSD-3-Clause; Copyright (c) 2001–2025 SciPy Developers). Used strictly offline in `verification/verify_oracle.py` (`scipy.signal.windows.dpss`, `scipy.signal.lombscargle`, `scipy.special.gammaln`, `scipy.stats.f.sf`). Never linked or bundled in the MoonBit library or package archive.

### Primary Peer-Reviewed Mathematical Literature
- Lomb, N. R. (1976). *Least-squares frequency analysis of unequally spaced data*. Ap&SS 39, 447–462.
- Scargle, J. D. (1982). *Studies in astronomical time series analysis. II*. ApJ 263, 835–853.
- Zechmeister, M. & Kürster, M. (2009). *The generalised Lomb-Scargle periodogram*. A&A 496, 577–584.
- Baluev, R. V. (2008). *Assessing the statistical significance of periodogram peaks*. MNRAS 385, 1279–1285.
- Slepian, D. (1978). *Prolate spheroidal wave functions, Fourier analysis, and uncertainty — V: The discrete case*. Bell Syst. Tech. J. 57(5), 1371–1430.
- Thomson, D. J. (1982). *Spectrum estimation and harmonic analysis*. Proc. IEEE 70(9), 1055–1096.
- Percival, D. B. & Walden, A. T. (1993). *Spectral Analysis for Physical Applications*. Cambridge University Press.
- Burg, J. P. (1975). *Maximum Entropy Spectral Analysis*. Ph.D. thesis, Stanford University.
- Marple, S. L. (1987). *Digital Spectral Analysis with Applications*. Prentice-Hall.
- Schmidt, R. O. (1986). *Multiple emitter location and signal parameter estimation*. IEEE Trans. Antennas Propag. 34(3), 276–280.
- Roy, R. & Kailath, T. (1989). *ESPRIT — estimation of signal parameters via rotational invariance techniques*. IEEE Trans. ASSP 37(7), 984–995.
- Wax, M. & Kailath, T. (1985). *Detection of signals by information theoretic criteria*. IEEE Trans. ASSP 33(2), 387–392.
- Prony, G. R. de (1795). *Essai expérimental et analytique*. J. École Polytechnique 1(2), 24–76.
- Golub, G. H. & Van Loan, C. F. (2013). *Matrix Computations* (4th ed.). Johns Hopkins University Press (Francis double-shift QR, Householder QR, Jacobi eigensolver/SVD).
