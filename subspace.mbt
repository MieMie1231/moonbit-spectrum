///|
/// Build the `m x m` forward-backward sample covariance matrix `R_fb`
/// from uniformly sampled sequence `x`.
fn build_fb_covariance(
  x : Array[Double],
  m : Int32,
) -> (Array[Array[Double]], Int32) {
  let n = x.length()
  let snapshots = n - m + 1
  let rf : Array[Array[Double]] = Array::makei(m, fn(_) { Array::make(m, 0.0) })
  let inv_l = 1.0 / snapshots.to_double()
  for r = 0; r < m; r = r + 1 {
    for c = r; c < m; c = c + 1 {
      let mut acc = 0.0
      for l = 0; l < snapshots; l = l + 1 {
        acc = acc + x[l + r] * x[l + c]
      }
      let val = acc * inv_l
      rf[r][c] = val
      rf[c][r] = val
    }
  }
  let rfb : Array[Array[Double]] = Array::makei(m, fn(r) {
    Array::makei(m, fn(c) { 0.5 * (rf[r][c] + rf[m - 1 - r][m - 1 - c]) })
  })
  (rfb, snapshots)
}

///|
fn resolve_subspace_dim(
  n : Int32,
  min_dim : Int32,
  requested : Int32?,
) -> Result[Int32, SpectrumError] {
  let max_allowed = n - 2
  if max_allowed < min_dim {
    return Err(
      InvalidInput(
        "signal length N=\{n} too short for required subspace dimension >= \{min_dim}",
      ),
    )
  }
  match requested {
    Some(m) =>
      if m < min_dim || m > max_allowed {
        Err(
          InvalidInput(
            "subspace_dim must satisfy \{min_dim} <= M <= \{max_allowed}, got \{m}",
          ),
        )
      } else {
        Ok(m)
      }
    None => {
      let third = n / 3
      let clamped_lo = if third < min_dim { min_dim } else { third }
      let capped = if clamped_lo > 48 { 48 } else { clamped_lo }
      if capped > max_allowed {
        Ok(max_allowed)
      } else {
        Ok(capped)
      }
    }
  }
}

///|
/// Wax & Kailath (1985) MDL and AIC automatic signal-subspace order estimation.
///
/// For real sinusoids in white noise, each sinusoid contributes 2 complex conjugate
/// exponentials, so `estimated_sinusoids = mdl_signal_dim / 2`.
pub fn estimate_subspace_order(
  values : Array[Double],
  subspace_dim? : Int32,
  demean~ : Bool = false,
) -> Result[SubspaceOrderResult, SpectrumError] {
  match validate_uniform_signal(values, 1.0, 8, "estimate_subspace_order") {
    Err(e) => return Err(e)
    Ok(_) => ()
  }
  let x = demean_copy(values, demean)
  let m = match resolve_subspace_dim(x.length(), 4, subspace_dim) {
    Err(e) => return Err(e)
    Ok(v) => v
  }
  let (rfb, snapshots) = build_fb_covariance(x, m)
  let (eigvals, _) = match symmetric_eigen_jacobi(rfb) {
    Err(e) => return Err(e)
    Ok(res) => res
  }
  let floor_val = {
    let base = eigvals[0].abs() * 1.0e-15
    if base > 1.0e-300 {
      base
    } else {
      1.0e-300
    }
  }
  let safe_eigs : Array[Double] = Array::makei(m, fn(i) {
    if eigvals[i] < floor_val {
      floor_val
    } else {
      eigvals[i]
    }
  })

  let mdl_scores : Array[Double] = []
  let aic_scores : Array[Double] = []
  let ln_l = @math.ln(snapshots.to_double())
  let mut best_mdl_k = 0
  let mut best_mdl = 0.0
  let mut best_aic_k = 0
  let mut best_aic = 0.0

  for k = 0; k < m - 1; k = k + 1 {
    let rem = (m - k).to_double()
    let mut sum_a = 0.0
    let mut sum_ln = 0.0
    for j = k; j < m; j = j + 1 {
      sum_a = sum_a + safe_eigs[j]
      sum_ln = sum_ln + @math.ln(safe_eigs[j])
    }
    let ln_arith = @math.ln(sum_a / rem)
    let ln_geom = sum_ln / rem
    let diff = ln_arith - ln_geom
    let l_term = snapshots.to_double() *
      rem *
      (if diff < 0.0 { 0.0 } else { diff })
    let dof_pen = k.to_double() * (2 * m - k).to_double()
    let aic_k = 2.0 * l_term + 2.0 * dof_pen
    let mdl_k = l_term + 0.5 * dof_pen * ln_l
    aic_scores.push(aic_k)
    mdl_scores.push(mdl_k)
    if k == 0 || mdl_k < best_mdl {
      best_mdl = mdl_k
      best_mdl_k = k
    }
    if k == 0 || aic_k < best_aic {
      best_aic = aic_k
      best_aic_k = k
    }
  }

  Ok({
    subspace_dim: m,
    snapshots,
    eigenvalues: eigvals,
    mdl_scores,
    aic_scores,
    mdl_signal_dim: best_mdl_k,
    aic_signal_dim: best_aic_k,
    estimated_sinusoids: best_mdl_k / 2,
  })
}

///|
/// MUSIC (Multiple Signal Classification) super-resolution pseudospectrum.
///
/// Resolves closely spaced sinusoids closer than the Fourier Rayleigh `1/T` limit
/// by projecting complex steering vectors onto the orthogonal noise subspace.
/// Note: for `K` real sinusoids, set `signal_dim = 2 * K`.
pub fn music_spectrum(
  values : Array[Double],
  sample_rate_hz : Double,
  signal_dim : Int32,
  subspace_dim? : Int32,
  nfft~ : Int32 = 2048,
  demean~ : Bool = false,
) -> Result[MusicResult, SpectrumError] {
  match validate_uniform_signal(values, sample_rate_hz, 8, "music_spectrum") {
    Err(e) => return Err(e)
    Ok(_) => ()
  }
  if signal_dim < 1 {
    return Err(InvalidInput("signal_dim must be >= 1, got \{signal_dim}"))
  }
  if nfft < 32 {
    return Err(InvalidInput("nfft must be >= 32, got \{nfft}"))
  }
  let x = demean_copy(values, demean)
  let m = match resolve_subspace_dim(x.length(), signal_dim + 2, subspace_dim) {
    Err(e) => return Err(e)
    Ok(v) => v
  }
  if signal_dim >= m {
    return Err(
      InvalidInput(
        "signal_dim (\{signal_dim}) must be strictly less than subspace_dim (\{m})",
      ),
    )
  }

  let (rfb, _) = build_fb_covariance(x, m)
  let (eigvals, eigvecs) = match symmetric_eigen_jacobi(rfb) {
    Err(e) => return Err(e)
    Ok(res) => res
  }

  let n_bins = nfft / 2 + 1
  let freqs : Array[Double] = Array::makei(n_bins, fn(j) {
    j.to_double() * sample_rate_hz / nfft.to_double()
  })
  let pseudo : Array[Double] = Array::make(n_bins, 0.0)

  for j = 0; j < n_bins; j = j + 1 {
    let omega = two_pi * freqs[j] / sample_rate_hz
    let cos_v : Array[Double] = Array::makei(m, fn(k) {
      @math.cos(omega * k.to_double())
    })
    let sin_v : Array[Double] = Array::makei(m, fn(k) {
      @math.sin(omega * k.to_double())
    })
    let mut denom = 0.0
    for q = signal_dim; q < m; q = q + 1 {
      let vec = eigvecs[q]
      let mut re_dot = 0.0
      let mut im_dot = 0.0
      for k = 0; k < m; k = k + 1 {
        re_dot = re_dot + vec[k] * cos_v[k]
        im_dot = im_dot + vec[k] * sin_v[k]
      }
      denom = denom + re_dot * re_dot + im_dot * im_dot
    }
    pseudo[j] = if denom <= 1.0e-30 { 1.0e30 } else { 1.0 / denom }
  }

  // Extract local maxima with 3-point parabolic log-peak interpolation
  let cand_freqs : Array[Double] = []
  let cand_vals : Array[Double] = []
  let df = sample_rate_hz / nfft.to_double()
  for j = 1; j < n_bins - 1; j = j + 1 {
    if pseudo[j] > pseudo[j - 1] && pseudo[j] >= pseudo[j + 1] {
      let y0 = @math.ln(pseudo[j - 1] + 1.0e-30)
      let y1 = @math.ln(pseudo[j] + 1.0e-30)
      let y2 = @math.ln(pseudo[j + 1] + 1.0e-30)
      let d_parab = y0 - 2.0 * y1 + y2
      let delta = if d_parab.abs() > 1.0e-15 {
        let raw = 0.5 * (y0 - y2) / d_parab
        if raw > 0.5 {
          0.5
        } else if raw < -0.5 {
          -0.5
        } else {
          raw
        }
      } else {
        0.0
      }
      cand_freqs.push(freqs[j] + delta * df)
      cand_vals.push(pseudo[j])
    }
  }
  // Sort candidate peaks by descending pseudospectrum height
  let order : Array[Int32] = Array::makei(cand_vals.length(), fn(i) { i })
  for i = 0; i < order.length(); i = i + 1 {
    let mut best = i
    for j = i + 1; j < order.length(); j = j + 1 {
      if cand_vals[order[j]] > cand_vals[order[best]] {
        best = j
      }
    }
    if best != i {
      let tmp = order[i]
      order[i] = order[best]
      order[best] = tmp
    }
  }
  let target_peaks = {
    let k_est = signal_dim / 2
    if k_est < 1 {
      1
    } else {
      k_est
    }
  }
  let take = if cand_freqs.length() < target_peaks {
    cand_freqs.length()
  } else {
    target_peaks
  }
  let peaks : Array[Double] = Array::makei(take, fn(i) { cand_freqs[order[i]] })
  // Sort selected peak frequencies ascending
  for i = 0; i < peaks.length(); i = i + 1 {
    for j = i + 1; j < peaks.length(); j = j + 1 {
      if peaks[j] < peaks[i] {
        let tmp = peaks[i]
        peaks[i] = peaks[j]
        peaks[j] = tmp
      }
    }
  }

  Ok({
    frequencies_hz: freqs,
    pseudospectrum: pseudo,
    peak_frequencies_hz: peaks,
    eigenvalues: eigvals,
    subspace_dim: m,
    signal_dim,
    sample_rate_hz,
  })
}

///|
/// TLS-ESPRIT (Total Least Squares Estimation of Signal Parameters via Rotational
/// Invariance Techniques) for gridless continuous super-resolution frequency estimation.
///
/// For `K` real sinusoids, pass `signal_dim = 2 * K`. Automatically falls back to
/// LS-ESPRIT only if the TLS lower-right block `V_22` is numerically singular.
pub fn esprit_frequencies(
  values : Array[Double],
  sample_rate_hz : Double,
  signal_dim : Int32,
  subspace_dim? : Int32,
  demean~ : Bool = false,
) -> Result[EspritResult, SpectrumError] {
  match
    validate_uniform_signal(values, sample_rate_hz, 8, "esprit_frequencies") {
    Err(e) => return Err(e)
    Ok(_) => ()
  }
  if signal_dim < 1 {
    return Err(InvalidInput("signal_dim must be >= 1, got \{signal_dim}"))
  }
  let x = demean_copy(values, demean)
  let min_m = signal_dim + 2
  let m = match resolve_subspace_dim(x.length(), min_m, subspace_dim) {
    Err(e) => return Err(e)
    Ok(v) => v
  }

  let (rfb, _) = build_fb_covariance(x, m)
  let (_, eigvecs) = match symmetric_eigen_jacobi(rfb) {
    Err(e) => return Err(e)
    Ok(res) => res
  }

  // Signal subspace U_s is m x p; U1 = U_s[0..m-2], U2 = U_s[1..m-1]
  let p = signal_dim
  let rows = m - 1
  let c_mat : Array[Array[Double]] = Array::makei(rows, fn(r) {
    Array::makei(2 * p, fn(col) {
      if col < p {
        eigvecs[col][r]
      } else {
        eigvecs[col - p][r + 1]
      }
    })
  })

  // Compute right singular vectors V (2p x 2p) of [U1, U2]
  let v_mat : Array[Array[Double]] = if rows >= 2 * p {
    match svd_right_vectors_jacobi(c_mat) {
      Err(e) => return Err(e)
      Ok((_, vm)) => vm
    }
  } else {
    // Fallback to Gram matrix G = C^T C when m - 1 < 2p
    let g : Array[Array[Double]] = Array::makei(2 * p, fn(r) {
      Array::makei(2 * p, fn(c) {
        let mut s = 0.0
        for i = 0; i < rows; i = i + 1 {
          s = s + c_mat[i][r] * c_mat[i][c]
        }
        s
      })
    })
    match symmetric_eigen_jacobi(g) {
      Err(e) => return Err(e)
      Ok((_, vecs)) =>
        Array::makei(2 * p, fn(r) { Array::makei(2 * p, fn(k) { vecs[k][r] }) })
    }
  }

  // Solve Psi_TLS = -V12 * V22^{-1} via V22^T * row_r(Psi)^T = -row_r(V12)^T
  let v22_t : Array[Array[Double]] = Array::makei(p, fn(r) {
    Array::makei(p, fn(c) { v_mat[p + c][p + r] })
  })
  let mut used_tls = true
  let psi : Array[Array[Double]] = Array::makei(p, fn(_) { Array::make(p, 0.0) })
  for r = 0; r < p; r = r + 1 {
    let rhs : Array[Double] = Array::makei(p, fn(c) { -v_mat[r][p + c] })
    match solve_real_linear(v22_t, rhs) {
      Ok(row_sol) => psi[r] = row_sol
      Err(_) => {
        used_tls = false
        break
      }
    }
  }

  if !used_tls {
    // LS-ESPRIT fallback: Psi_LS = (U1^T U1)^{-1} (U1^T U2)
    let u1tu1 : Array[Array[Double]] = Array::makei(p, fn(r) {
      Array::makei(p, fn(c) {
        let mut s = 0.0
        for i = 0; i < rows; i = i + 1 {
          s = s + c_mat[i][r] * c_mat[i][c]
        }
        s
      })
    })
    for col = 0; col < p; col = col + 1 {
      let rhs : Array[Double] = Array::makei(p, fn(r) {
        let mut s = 0.0
        for i = 0; i < rows; i = i + 1 {
          s = s + c_mat[i][r] * c_mat[i][p + col]
        }
        s
      })
      match solve_real_linear(u1tu1, rhs) {
        Err(e) => return Err(e)
        Ok(col_sol) =>
          for r = 0; r < p; r = r + 1 {
            psi[r][col] = col_sol[r]
          }
      }
    }
  }

  let eigs = match real_matrix_eigenvalues(psi) {
    Err(e) => return Err(e)
    Ok(ev) => ev
  }

  // Extract positive physical frequencies in (0, fs/2) from complex conjugate pairs
  let freqs : Array[Double] = []
  for ev in eigs {
    if ev.im > 1.0e-9 {
      let ang = ev.arg()
      if ang > 0.0 && ang < pi {
        freqs.push(ang * sample_rate_hz / two_pi)
      }
    }
  }
  // Sort frequencies ascending
  for i = 0; i < freqs.length(); i = i + 1 {
    for j = i + 1; j < freqs.length(); j = j + 1 {
      if freqs[j] < freqs[i] {
        let tmp = freqs[i]
        freqs[i] = freqs[j]
        freqs[j] = tmp
      }
    }
  }

  // Estimate linear least-squares amplitudes and phases at recovered frequencies
  let k_freq = freqs.length()
  let amplitudes : Array[Double] = []
  let phases : Array[Double] = []
  if k_freq > 0 && x.length() >= 2 * k_freq {
    let n = x.length()
    let design : Array[Array[Double]] = Array::makei(n, fn(i) {
      let t = i.to_double() / sample_rate_hz
      Array::makei(2 * k_freq, fn(col) {
        let f_idx = col / 2
        let ang = two_pi * freqs[f_idx] * t
        if col % 2 == 0 {
          @math.cos(ang)
        } else {
          @math.sin(ang)
        }
      })
    })
    match solve_real_ls_qr(design, x) {
      Ok(coeffs) =>
        for k = 0; k < k_freq; k = k + 1 {
          let a_c = coeffs[2 * k]
          let b_s = coeffs[2 * k + 1]
          amplitudes.push((a_c * a_c + b_s * b_s).sqrt())
          phases.push(@math.atan2(-b_s, a_c))
        }
      Err(e) => return Err(e)
    }
  }

  Ok({
    frequencies_hz: freqs,
    amplitudes,
    phases_rad: phases,
    eigenvalues: eigs,
    subspace_dim: m,
    signal_dim: p,
    sample_rate_hz,
    used_tls,
  })
}

///|
/// Prony's least-squares damped-exponential decomposition:
/// `x[n] ~ sum_k A_k * exp(alpha_k * n / fs) * cos(2*pi*f_k*n/fs + phi_k)`.
///
/// Recovers both physical oscillation frequencies `f_k` (Hz) AND exponential
/// damping factors `alpha_k` (1/s) along with amplitudes, phases, and residual error.
/// For `K` damped real sinusoids, pass `order = 2 * K`.
pub fn prony_decompose(
  values : Array[Double],
  order : Int32,
  sample_rate_hz~ : Double = 1.0,
) -> Result[PronyResult, SpectrumError] {
  match validate_uniform_signal(values, sample_rate_hz, 4, "prony_decompose") {
    Err(e) => return Err(e)
    Ok(_) => ()
  }
  let n = values.length()
  if order < 1 || 2 * order >= n {
    return Err(
      InvalidInput(
        "Prony order must satisfy 1 <= order and 2*order < N (got order=\{order}, N=\{n})",
      ),
    )
  }

  // Step 1: Linear prediction least squares via Householder QR:
  // sum_{k=0}^{p-1} a[k] * x[i - 1 - k] = -x[i]  for i = p..N-1
  let rows = n - order
  let lp_mat : Array[Array[Double]] = Array::makei(rows, fn(r) {
    let i = r + order
    Array::makei(order, fn(k) { values[i - 1 - k] })
  })
  let lp_rhs : Array[Double] = Array::makei(rows, fn(r) { -values[r + order] })
  let ar_coeffs = match solve_real_ls_qr(lp_mat, lp_rhs) {
    Err(e) => return Err(e)
    Ok(sol) => sol
  }

  // Step 2: Characteristic polynomial roots z_0..z_{p-1}
  let poles = match poly_roots_monic(ar_coeffs) {
    Err(e) => return Err(e)
    Ok(r) => r
  }

  // Step 3: Build complex Vandermonde matrix V[i][k] = z_k^i and solve V * c = x
  let vand : Array[Array[Complex]] = Array::makei(n, fn(_) {
    Array::make(order, Complex::new(0.0, 0.0))
  })
  for k = 0; k < order; k = k + 1 {
    let zk = poles[k]
    if zk.abs() <= 1.0e-15 {
      return Err(NumericalError("Prony encountered zero characteristic pole"))
    }
    let mut zpow = Complex::new(1.0, 0.0)
    for i = 0; i < n; i = i + 1 {
      if zpow.re.is_nan() ||
        zpow.im.is_nan() ||
        zpow.re.is_inf() ||
        zpow.im.is_inf() ||
        zpow.abs() > 1.0e150 {
        return Err(
          NumericalError("Prony Vandermonde overflow (unstable growing pole)"),
        )
      }
      vand[i][k] = zpow
      zpow = zpow.mul(zk)
    }
  }
  let rhs_c : Array[Complex] = Array::makei(n, fn(i) {
    Complex::new(values[i], 0.0)
  })
  let complex_amps = match solve_complex_ls_qr(vand, rhs_c) {
    Err(e) => return Err(e)
    Ok(c) => c
  }

  // Step 4: Reconstruct signal and compute relative L2 residual
  let reconstructed : Array[Double] = Array::make(n, 0.0)
  let mut err2 = 0.0
  let mut sig2 = 0.0
  for i = 0; i < n; i = i + 1 {
    let mut sum_re = 0.0
    for k = 0; k < order; k = k + 1 {
      let term = complex_amps[k].mul(vand[i][k])
      sum_re = sum_re + term.re
    }
    reconstructed[i] = sum_re
    let diff = values[i] - sum_re
    err2 = err2 + diff * diff
    sig2 = sig2 + values[i] * values[i]
  }
  let rel_residual = if sig2 <= 1.0e-30 {
    err2.sqrt()
  } else {
    (err2 / sig2).sqrt()
  }

  // Step 5: Group conjugate pairs into physical damped modes
  let modes : Array[PronyMode] = []
  for k = 0; k < order; k = k + 1 {
    let zk = poles[k]
    let ck = complex_amps[k]
    let rad = zk.abs()
    let damping = sample_rate_hz * @math.ln(rad)
    if zk.im > 1.0e-9 {
      let freq = zk.arg() * sample_rate_hz / two_pi
      modes.push({
        frequency_hz: freq,
        damping_per_s: damping,
        amplitude: 2.0 * ck.abs(),
        phase_rad: ck.arg(),
        pole: zk,
        is_real_mode: false,
      })
    } else if zk.im.abs() <= 1.0e-9 {
      let freq = if zk.re < 0.0 { 0.5 * sample_rate_hz } else { 0.0 }
      modes.push({
        frequency_hz: freq,
        damping_per_s: damping,
        amplitude: ck.re,
        phase_rad: 0.0,
        pole: zk,
        is_real_mode: true,
      })
    }
  }
  // Sort modes ascending by frequency
  for i = 0; i < modes.length(); i = i + 1 {
    for j = i + 1; j < modes.length(); j = j + 1 {
      if modes[j].frequency_hz < modes[i].frequency_hz {
        let tmp = modes[i]
        modes[i] = modes[j]
        modes[j] = tmp
      }
    }
  }

  Ok({
    order,
    sample_rate_hz,
    modes,
    ar_coeffs,
    reconstructed,
    relative_residual: rel_residual,
  })
}
