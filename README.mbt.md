# `MieMie1231/spectrum` — Pure MoonBit Spectral Analysis Library

Clean-room spectral analysis library in pure MoonBit 1.0 (`moonc >= 1.0.0-rc3`) targeting **`js`**, **`wasm-gc`**, and **`native`** with zero third-party runtime dependencies.

- **Mooncakes.io**: https://mooncakes.io/docs/MieMie1231/spectrum (`MieMie1231/spectrum@0.1.2`)
- **Repository**: https://github.com/MieMie1231/moonbit-spectrum
- **License**: Apache-2.0 (see `LICENSE`, `NOTICE`, `SOURCES.md`)

## Installation

```bash
moon add MieMie1231/spectrum@0.1.2
```

## Feature Matrix

| Module | Key Public APIs | Capabilities & Verified Accuracy |
|---|---|---|
| `lomb_scargle.mbt` | `lomb_scargle`, `lomb_scargle_power`, `lomb_scargle_model`, `autofrequency`, `false_alarm_probability`, `false_alarm_level` | Standard & Floating-Mean Lomb-Scargle, per-point `dy`, 4 normalizations (`standard`/`model`/`log`/`psd`), Baluev (2008) FAP/FAL (`1.43e-15`–`8.57e-14` vs Astropy 8.0.3) |
| `multitaper.mbt` | `dpss`, `multitaper_psd`, `thomson_f_test` | Exact Slepian tridiagonal DPSS (`9.85e-16` vs SciPy), Uniform/Eigen/Thomson Adaptive PSD, closed-form `F_{2,2K-2}` Harmonic F-test (`9.38e-14`) |
| `ar_spectral.mbt` | `ar_burg`, `ar_yule_walker`, `ar_modcov`, `select_ar_order`, `ar_psd`, `ar_psd_at` | Burg (`|k_m| < 1` stable), Yule-Walker (`0.00e+00` vs `cokelaer/spectrum`), Modified Covariance, AIC/AICc/BIC/FPE order selection, Francis QR + Aberth poles |
| `subspace.mbt` | `music_spectrum`, `esprit_frequencies`, `estimate_subspace_order`, `prony_decompose` | Sub-Rayleigh MUSIC, gridless TLS-ESPRIT (`1.60e-14 Hz`), Wax-Kailath MDL/AIC order detection, Prony damped frequency + damping (`2.84e-14 Hz`) |
| `encoding.mbt`, `parser.mbt` | `decode_text_bytes`, `parse_signal_bytes`, `parse_signal_csv` | Fail-closed UTF-8/UTF-8 BOM/UTF-16 LE/BE BOM (`0.00e+00` drift), `# TIME_UNIT: s\|ms\|day` unit invariance (`8.78e-15`), `# FS:` validation, 16 MiB cap |
| `audit.mbt`, `svg.mbt`, `report.mbt` | `audit_lomb`, `audit_dpss`, `audit_multitaper`, `audit_ar`, `audit_subspace`, `render_dashboard_svg`, `render_lomb_svg`, `render_dashboard_html` | Independent fail-closed mathematical certificates (7 P0-5 tamper negative controls), offline SVG/HTML5 dashboards, versioned JSON serializers |

## Executable API Examples (`README.mbt.md`)

All 6 examples below are executed on `js`, `wasm-gc`, and `native` in both debug and `--release` modes via `moon test --deny-warn`.

## 1. Generalized Floating-Mean Lomb-Scargle & Baluev FAP

```mbt check
///|
test "doc: Lomb-Scargle uneven sampling and Baluev FAP" {
  let times : Array[Double] = []
  let values : Array[Double] = []
  for i = 0; i < 64; i = i + 1 {
    let gap = if i >= 24 && i < 36 { 2.5 } else { 0.0 }
    let t = i.to_double() * 0.25 + gap + 0.02 * @math.sin(i.to_double())
    times.push(t)
    values.push(3.0 + 2.0 * @math.cos(2.0 * @math.PI * 0.35 * t - 0.3))
  }
  let res = match @spectrum.lomb_scargle(times, values) {
    Ok(r) => r
    Err(_) => fail("lomb_scargle failed")
  }
  assert_true((res.peak_frequency_hz - 0.35).abs() < 0.01)
  assert_true(res.peak_fap < 1.0e-12)
  assert_true(@spectrum.audit_lomb(times, values, res).certified)
}
```

## 2. Exact DPSS Slepian Tapers & Thomson Adaptive Multitaper PSD

```mbt check
///|
test "doc: DPSS Slepian tapers and Thomson Multitaper PSD" {
  let tapers = match @spectrum.dpss(64, 3.5, k=5) {
    Ok(r) => r
    Err(_) => fail("dpss failed")
  }
  assert_true(tapers.ratios[0] > 0.999999)
  assert_true(@spectrum.audit_dpss(tapers).certified)

  let sig : Array[Double] = Array::makei(64, fn(i) {
    let t = i.to_double() / 100.0
    @math.cos(2.0 * @math.PI * 15.0 * t)
  })
  let mtm = match
    @spectrum.multitaper_psd(sig, 100.0, nw=3.5, k=5, weighting=Adaptive) {
    Ok(r) => r
    Err(_) => fail("multitaper failed")
  }
  assert_true(@spectrum.audit_multitaper(sig, mtm).certified)
}
```

## 3. Thomson Harmonic F-test for Coherent Lines in Colored Noise

```mbt check
///|
test "doc: Thomson Harmonic F-test" {
  let sig : Array[Double] = Array::makei(128, fn(i) {
    let t = i.to_double() / 100.0
    0.4 * @math.cos(2.0 * @math.PI * 2.0 * t) +
    1.0 * @math.cos(2.0 * @math.PI * 18.75 * t + 0.4)
  })
  let ftest = match @spectrum.thomson_f_test(sig, 100.0, nw=3.5, k=5) {
    Ok(r) => r
    Err(_) => fail("thomson_f_test failed")
  }
  assert_true(ftest.peak_f_value > 100.0)
  assert_true(ftest.peak_p_value < 1.0e-5)
}
```

## 4. Burg Maximum-Entropy AR Estimation & Analytical PSD

```mbt check
///|
test "doc: Burg AR estimation, pole stability, and analytical PSD" {
  let sig : Array[Double] = Array::makei(128, fn(i) {
    let t = i.to_double() / 100.0
    1.4 * @math.cos(2.0 * @math.PI * 12.0 * t) +
    0.7 * @math.cos(2.0 * @math.PI * 31.0 * t + 0.3)
  })
  let model = match @spectrum.ar_burg(sig, 6, sample_rate_hz=100.0) {
    Ok(m) => m
    Err(_) => fail("ar_burg failed")
  }
  assert_true(model.is_stable)
  assert_true(model.max_pole_radius < 1.0)
  let psd = match @spectrum.ar_psd(model, nfft=256) {
    Ok(p) => p
    Err(_) => fail("ar_psd failed")
  }
  assert_true(@spectrum.audit_ar(sig, model, psd_result=psd).certified)
}
```

## 5. Sub-Rayleigh Super-Resolution with MUSIC and TLS-ESPRIT

```mbt check
///|
test "doc: MUSIC and TLS-ESPRIT resolve twin tones below 1/T Rayleigh limit" {
  // Duration T = 1.0 s -> Rayleigh limit 1/T = 1.0 Hz; tones separated by 0.55 Hz
  let twin : Array[Double] = Array::makei(64, fn(i) {
    let t = i.to_double() / 64.0
    1.2 * @math.cos(2.0 * @math.PI * 10.0 * t + 0.25) +
    1.0 * @math.cos(2.0 * @math.PI * 10.55 * t - 0.6)
  })
  let esprit = match
    @spectrum.esprit_frequencies(twin, 64.0, 4, subspace_dim=20) {
    Ok(r) => r
    Err(_) => fail("esprit failed")
  }
  assert_true((esprit.frequencies_hz[0] - 10.0).abs() < 1.0e-11)
  assert_true((esprit.frequencies_hz[1] - 10.55).abs() < 1.0e-11)
  let music = match
    @spectrum.music_spectrum(twin, 64.0, 4, subspace_dim=20, nfft=2048) {
    Ok(r) => r
    Err(_) => fail("music failed")
  }
  assert_true(@spectrum.audit_subspace(twin, music~, esprit~).certified)
}
```

## 6. Prony Damped-Exponential Frequency & Damping Recovery

```mbt check
///|
test "doc: Prony damped ringdown decomposition" {
  let ring : Array[Double] = Array::makei(64, fn(i) {
    let t = i.to_double() / 100.0
    2.0 * @math.exp(-2.5 * t) * @math.cos(2.0 * @math.PI * 8.0 * t + 0.3) +
    1.2 * @math.exp(-4.0 * t) * @math.cos(2.0 * @math.PI * 22.5 * t - 0.7)
  })
  let prony = match @spectrum.prony_decompose(ring, 4, sample_rate_hz=100.0) {
    Ok(r) => r
    Err(_) => fail("prony failed")
  }
  assert_true(prony.relative_residual < 1.0e-11)
  assert_true((prony.modes[0].frequency_hz - 8.0).abs() < 1.0e-9)
  assert_true((prony.modes[0].damping_per_s - -2.5).abs() < 1.0e-9)
  assert_true(@spectrum.audit_subspace(ring, prony~).certified)
}
```

## CLI & Full Verification Reproduction

```bash
python3 tools/check-moonc-version.py              # moonc >= 1.0.0-rc3
moon fmt --check && moon info --target wasm-gc && moon check --target all --deny-warn
moon test --target js --deny-warn && moon test --target wasm-gc --deny-warn && moon test --target native --deny-warn
moon test --target js --release --deny-warn && moon test --target wasm-gc --release --deny-warn && moon test --target native --release --deny-warn
moon build --target js --release --deny-warn
node tools/spectrum.cjs lomb examples/irregular_gapped_s.csv
node tools/spectrum.cjs audit examples/ar4_process.csv --mode burg --order 4
node tools/spectrum.cjs diff examples/irregular_gapped_s.csv examples/irregular_gapped_ms.csv
```
