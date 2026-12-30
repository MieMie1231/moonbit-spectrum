# `MieMie1231/spectrum` Executable API Examples (`README.mbt.md`)

All examples below are verified across `js`, `wasm-gc`, and `native` by `moon test --deny-warn`.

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
