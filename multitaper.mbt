///|
/// Compute the exact spectral concentration ratio `lambda` of a unit-norm DPSS taper `v`
/// on the frequency band `[-W, W]` via the Toeplitz sinc Rayleigh quotient
/// `lambda = v^T A v`, where `A_{nm} = sin(2*pi*W*(n-m)) / (pi*(n-m))`.
fn dpss_concentration_ratio(v : Array[Double], half_bw : Double) -> Double {
  let n = v.length()
  let mut norm2 = 0.0
  for x in v {
    norm2 = norm2 + x * x
  }
  let mut acc = 2.0 * half_bw * norm2
  let two_pi_w = two_pi * half_bw
  for d = 1; d < n; d = d + 1 {
    let mut r_d = 0.0
    for i = 0; i < n - d; i = i + 1 {
      r_d = r_d + v[i] * v[i + d]
    }
    let sinc_d = @math.sin(two_pi_w * d.to_double()) / (pi * d.to_double())
    acc = acc + 2.0 * sinc_d * r_d
  }
  if acc > 1.0 && acc < 1.0 + 1.0e-11 {
    1.0
  } else if acc < 0.0 {
    0.0
  } else {
    acc
  }
}

///|
/// Compute exact Discrete Prolate Spheroidal Sequences (DPSS / Slepian tapers)
/// via Slepian's (1978) commuting symmetric tridiagonal matrix.
///
/// Matches `scipy.signal.windows.dpss(n, nw, k, return_ratios=True)` in both
/// taper values (including parity sign conventions) and concentration ratios.
pub fn dpss(
  n : Int32,
  nw : Double,
  k? : Int32,
) -> Result[DpssResult, SpectrumError] {
  if n < 2 {
    return Err(InvalidInput("DPSS requires sequence length n >= 2, got \{n}"))
  }
  if nw.is_nan() || nw.is_inf() || nw <= 0.0 || nw >= 0.5 * n.to_double() {
    return Err(
      InvalidInput(
        "DPSS time-half-bandwidth product nw must satisfy 0 < nw < n/2, got \{nw}",
      ),
    )
  }
  let default_k = {
    let raw = (2.0 * nw).floor().to_int() - 1
    if raw < 1 {
      1
    } else if raw > n {
      n
    } else {
      raw
    }
  }
  let kmax = match k {
    Some(v) => v
    None => default_k
  }
  if kmax < 1 || kmax > n {
    return Err(
      InvalidInput("DPSS taper count k must satisfy 1 <= k <= n, got \{kmax}"),
    )
  }

  let half_bw = nw / n.to_double()
  let cos_2pi_w = @math.cos(two_pi * half_bw)
  let center = 0.5 * (n - 1).to_double()
  let diag : Array[Double] = Array::makei(n, fn(i) {
    let d = center - i.to_double()
    d * d * cos_2pi_w
  })
  let offdiag : Array[Double] = Array::makei(n - 1, fn(i) {
    0.5 * (i + 1).to_double() * (n - 1 - i).to_double()
  })

  let tridiag_eigs = match tridiag_largest_eigenvalues(diag, offdiag, kmax) {
    Err(e) => return Err(e)
    Ok(e) => e
  }

  let tapers : Array[Array[Double]] = []
  let ratios : Array[Double] = []
  for m = 0; m < kmax; m = m + 1 {
    let parity = if m % 2 == 0 { 1 } else { -1 }
    let v = match
      tridiag_inverse_iteration(diag, offdiag, tridiag_eigs[m], parity, tapers) {
      Err(e) => return Err(e)
      Ok(vec) => vec
    }
    // Enforce Slepian (1978) / SciPy canonical sign convention:
    // even tapers have positive sum; odd tapers have positive weighted first-half slope
    if m % 2 == 0 {
      let mut s = 0.0
      for x in v {
        s = s + x
      }
      if s < 0.0 {
        for i = 0; i < n; i = i + 1 {
          v[i] = -v[i]
        }
      }
    } else {
      let mut slope = 0.0
      for i = 0; i < n; i = i + 1 {
        slope = slope + (n - 1 - 2 * i).to_double() * v[i]
      }
      if slope < 0.0 {
        for i = 0; i < n; i = i + 1 {
          v[i] = -v[i]
        }
      }
    }
    let ratio = dpss_concentration_ratio(v, half_bw)
    tapers.push(v)
    ratios.push(ratio)
  }

  Ok({ n, nw, k: kmax, tapers, ratios, tridiag_eigenvalues: tridiag_eigs, })
}

///|
fn validate_uniform_signal(
  values : Array[Double],
  sample_rate_hz : Double,
  min_len : Int32,
  op_name : String,
) -> Result[Unit, SpectrumError] {
  if values.length() < min_len {
    return Err(
      InvalidInput(
        "\{op_name} requires at least \{min_len} samples, got \{values.length()}",
      ),
    )
  }
  if sample_rate_hz.is_nan() || sample_rate_hz.is_inf() || sample_rate_hz <= 0.0 {
    return Err(
      InvalidInput("\{op_name} requires finite positive sample_rate_hz"),
    )
  }
  for i = 0; i < values.length(); i = i + 1 {
    if values[i].is_nan() || values[i].is_inf() {
      return Err(
        InvalidInput("\{op_name} received non-finite value at index \{i}"),
      )
    }
  }
  Ok(())
}

///|
/// Thomson Multitaper one-sided Power Spectral Density estimator (`Uniform`, `Eigen`, `Adaptive`).
///
/// Implements Slepian DPSS tapering followed by Thomson (1982) / Percival & Walden (1993)
/// adaptive leakage-minimizing weighting, returning one-sided PSD (`unit^2 / Hz`) and
/// effective degrees of freedom per frequency bin.
pub fn multitaper_psd(
  values : Array[Double],
  sample_rate_hz : Double,
  nw~ : Double = 3.5,
  k? : Int32,
  nfft? : Int32,
  weighting~ : MultitaperWeighting = Adaptive,
  demean~ : Bool = true,
) -> Result[MultitaperResult, SpectrumError] {
  match validate_uniform_signal(values, sample_rate_hz, 4, "multitaper_psd") {
    Err(e) => return Err(e)
    Ok(_) => ()
  }
  let n = values.length()
  let fft_len = match nfft {
    Some(v) =>
      if v < n {
        return Err(InvalidInput("nfft (\{v}) must be >= signal length (\{n})"))
      } else {
        v
      }
    None => next_power_of_two(n)
  }
  let dpss_res = match dpss(n, nw, k?) {
    Err(e) => return Err(e)
    Ok(r) => r
  }
  let kmax = dpss_res.k

  // Optional demean and signal variance
  let mut mean = 0.0
  if demean {
    for v in values {
      mean = mean + v
    }
    mean = mean / n.to_double()
  }
  let x : Array[Double] = Array::makei(n, fn(i) { values[i] - mean })
  let mut var_x = 0.0
  for v in x {
    var_x = var_x + v * v
  }
  var_x = var_x / n.to_double()

  // Compute tapered DFT eigenspectra S_m[j] = |J_m[j]|^2
  let n_bins = fft_len / 2 + 1
  let eigenspectra : Array[Array[Double]] = []
  let mut total_parseval_power = 0.0
  for m = 0; m < kmax; m = m + 1 {
    let taper = dpss_res.tapers[m]
    let tapered : Array[Double] = Array::makei(n, fn(i) { taper[i] * x[i] })
    let spec = match dft_real(tapered, fft_len) {
      Err(e) => return Err(e)
      Ok(s) => s
    }
    let mut full_sum = 0.0
    for c in spec {
      full_sum = full_sum + c.norm2()
    }
    total_parseval_power = total_parseval_power + full_sum / fft_len.to_double()
    let half_s : Array[Double] = Array::makei(n_bins, fn(j) { spec[j].norm2() })
    eigenspectra.push(half_s)
  }
  let eigenspectra_mean_power = total_parseval_power / kmax.to_double()

  let freqs : Array[Double] = Array::makei(n_bins, fn(j) {
    j.to_double() * sample_rate_hz / fft_len.to_double()
  })
  let psd : Array[Double] = Array::make(n_bins, 0.0)
  let dof : Array[Double] = Array::make(n_bins, 0.0)

  let mut sum_lam = 0.0
  let mut sum_lam2 = 0.0
  for lam in dpss_res.ratios {
    sum_lam = sum_lam + lam
    sum_lam2 = sum_lam2 + lam * lam
  }

  for j = 0; j < n_bins; j = j + 1 {
    let (s_two_sided, nu_j) = match weighting {
      Uniform => {
        let mut acc = 0.0
        for m = 0; m < kmax; m = m + 1 {
          acc = acc + eigenspectra[m][j]
        }
        (acc / kmax.to_double(), 2.0 * kmax.to_double())
      }
      Eigen => {
        let mut acc = 0.0
        for m = 0; m < kmax; m = m + 1 {
          acc = acc + dpss_res.ratios[m] * eigenspectra[m][j]
        }
        let nu = if sum_lam2 > 0.0 {
          2.0 * sum_lam * sum_lam / sum_lam2
        } else {
          2.0
        }
        (acc / sum_lam, nu)
      }
      Adaptive =>
        if kmax == 1 || var_x <= 1.0e-30 {
          (eigenspectra[0][j], 2.0)
        } else {
          let mut s_est = 0.5 * (eigenspectra[0][j] + eigenspectra[1][j])
          if s_est <= 0.0 {
            s_est = 1.0e-30
          }
          let d2 = Array::make(kmax, 1.0)
          for _iter = 0; _iter < 50; _iter = _iter + 1 {
            let mut num = 0.0
            let mut den = 0.0
            for m = 0; m < kmax; m = m + 1 {
              let lam = dpss_res.ratios[m]
              let denom_m = lam * s_est + (1.0 - lam) * var_x
              let dk = if denom_m > 1.0e-30 {
                lam.sqrt() * s_est / denom_m
              } else {
                0.0
              }
              let w_m = dk * dk
              d2[m] = w_m
              num = num + w_m * eigenspectra[m][j]
              den = den + w_m
            }
            if den <= 1.0e-30 {
              break
            }
            let s_next = num / den
            let rel = (s_next - s_est).abs() / (s_est + 1.0e-30)
            s_est = s_next
            if rel <= 1.0e-10 {
              break
            }
          }
          let mut sum_w = 0.0
          let mut sum_w2 = 0.0
          for m = 0; m < kmax; m = m + 1 {
            sum_w = sum_w + d2[m]
            sum_w2 = sum_w2 + d2[m] * d2[m]
          }
          let nu = if sum_w2 > 1.0e-30 {
            2.0 * sum_w * sum_w / sum_w2
          } else {
            2.0
          }
          (s_est, nu)
        }
    }
    let is_endpoint = j == 0 || (fft_len % 2 == 0 && j == fft_len / 2)
    let scale = if is_endpoint {
      1.0 / sample_rate_hz
    } else {
      2.0 / sample_rate_hz
    }
    psd[j] = scale * s_two_sided
    dof[j] = nu_j
  }

  Ok({
    frequencies_hz: freqs,
    psd,
    dof,
    taper_ratios: dpss_res.ratios,
    nw,
    k: kmax,
    nfft: fft_len,
    sample_rate_hz,
    weighting,
    eigenspectra_mean_power,
    signal_variance: var_x,
  })
}

///|
/// Thomson's (1982) Harmonic F-test for detecting phase-coherent sinusoidal line
/// components embedded in locally smooth colored/red noise.
///
/// Uses the exact closed-form `F_{2, 2K-2}` tail probability
/// `p = (1 + F / (K - 1))^{-(K - 1)}`.
pub fn thomson_f_test(
  values : Array[Double],
  sample_rate_hz : Double,
  nw~ : Double = 3.5,
  k? : Int32,
  nfft? : Int32,
  demean~ : Bool = true,
) -> Result[HarmonicFTestResult, SpectrumError] {
  match validate_uniform_signal(values, sample_rate_hz, 6, "thomson_f_test") {
    Err(e) => return Err(e)
    Ok(_) => ()
  }
  let n = values.length()
  let fft_len = match nfft {
    Some(v) =>
      if v < n {
        return Err(InvalidInput("nfft (\{v}) must be >= signal length (\{n})"))
      } else {
        v
      }
    None => next_power_of_two(n)
  }
  let dpss_res = match dpss(n, nw, k?) {
    Err(e) => return Err(e)
    Ok(r) => r
  }
  let kmax = dpss_res.k
  if kmax < 2 {
    return Err(
      InvalidInput(
        "Thomson Harmonic F-test requires at least k >= 2 tapers, got \{kmax}",
      ),
    )
  }

  let mut mean = 0.0
  if demean {
    for v in values {
      mean = mean + v
    }
    mean = mean / n.to_double()
  }
  let x : Array[Double] = Array::makei(n, fn(i) { values[i] - mean })

  // Taper zero-frequency sums U_k(0) = sum_n v_k[n] (zero for odd tapers by antisymmetry)
  let u0 : Array[Double] = []
  let mut sum_u0_sq = 0.0
  for m = 0; m < kmax; m = m + 1 {
    let mut s = 0.0
    for val in dpss_res.tapers[m] {
      s = s + val
    }
    u0.push(s)
    sum_u0_sq = sum_u0_sq + s * s
  }
  if sum_u0_sq <= 1.0e-30 {
    return Err(NumericalError("degenerate DPSS zero-frequency sum in F-test"))
  }

  let n_bins = fft_len / 2 + 1
  let j_specs : Array[Array[Complex]] = []
  for m = 0; m < kmax; m = m + 1 {
    let taper = dpss_res.tapers[m]
    let tapered : Array[Double] = Array::makei(n, fn(i) { taper[i] * x[i] })
    let spec = match dft_real(tapered, fft_len) {
      Err(e) => return Err(e)
      Ok(s) => s
    }
    j_specs.push(spec)
  }

  let freqs : Array[Double] = Array::makei(n_bins, fn(j) {
    j.to_double() * sample_rate_hz / fft_len.to_double()
  })
  let f_values : Array[Double] = Array::make(n_bins, 0.0)
  let p_values : Array[Double] = Array::make(n_bins, 1.0)
  let line_amps : Array[Double] = Array::make(n_bins, 0.0)
  let km1 = (kmax - 1).to_double()

  let mut peak_idx = 0
  let mut peak_f = -1.0
  for j = 0; j < n_bins; j = j + 1 {
    let mut mu_re = 0.0
    let mut mu_im = 0.0
    for m = 0; m < kmax; m = m + 1 {
      mu_re = mu_re + u0[m] * j_specs[m][j].re
      mu_im = mu_im + u0[m] * j_specs[m][j].im
    }
    let mu = Complex::new(mu_re / sum_u0_sq, mu_im / sum_u0_sq)
    let mut resid = 0.0
    for m = 0; m < kmax; m = m + 1 {
      let pred = Complex::new(mu.re * u0[m], mu.im * u0[m])
      let diff = j_specs[m][j].sub(pred)
      resid = resid + diff.norm2()
    }
    let num = km1 * mu.norm2() * sum_u0_sq
    let f_val = if resid <= 1.0e-30 {
      if num > 1.0e-30 {
        1.0e12
      } else {
        0.0
      }
    } else {
      num / resid
    }
    // Exact F_{2, 2(K-1)} survival function: (1 + F / (K - 1))^{-(K - 1)}
    let p_val = @math.pow(1.0 + f_val / km1, -km1)
    let is_endpoint = j == 0 || (fft_len % 2 == 0 && j == fft_len / 2)
    let amp = if is_endpoint { mu.abs() } else { 2.0 * mu.abs() }
    f_values[j] = f_val
    p_values[j] = p_val
    line_amps[j] = amp
    if j > 0 && f_val > peak_f {
      peak_f = f_val
      peak_idx = j
    }
  }
  if peak_f < 0.0 {
    peak_idx = 0
    peak_f = f_values[0]
  }

  Ok({
    frequencies_hz: freqs,
    f_values,
    p_values,
    line_amplitudes: line_amps,
    peak_frequency_hz: freqs[peak_idx],
    peak_f_value: peak_f,
    peak_p_value: p_values[peak_idx],
    dof_num: 2,
    dof_den: 2 * (kmax - 1),
  })
}
