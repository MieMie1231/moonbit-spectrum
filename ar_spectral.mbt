///|
fn demean_copy(values : Array[Double], demean : Bool) -> Array[Double] {
  let n = values.length()
  if !demean {
    return values.copy()
  }
  let mut mean = 0.0
  for v in values {
    mean = mean + v
  }
  mean = mean / n.to_double()
  Array::makei(n, fn(i) { values[i] - mean })
}

///|
fn finalize_ar_model(
  estimator : ArMethod,
  ar_coeffs : Array[Double],
  variance : Double,
  reflection_coeffs : Array[Double],
  sample_count : Int32,
  sample_rate_hz : Double,
) -> Result[ArModel, SpectrumError] {
  let poles = match poly_roots_monic(ar_coeffs) {
    Err(e) => return Err(e)
    Ok(r) => r
  }
  let mut max_r = 0.0
  for p in poles {
    let rad = p.abs()
    if rad > max_r {
      max_r = rad
    }
  }
  Ok({
    estimator,
    order: ar_coeffs.length(),
    ar_coeffs,
    variance,
    reflection_coeffs,
    poles,
    max_pole_radius: max_r,
    is_stable: max_r < 1.0 - 1.0e-12,
    sample_count,
    sample_rate_hz,
  })
}

///|
/// Burg's Maximum-Entropy Autoregressive (AR) estimator.
///
/// Guarantees reflection coefficients `|k_m| < 1` (minimum-phase stable poles
/// strictly inside the unit circle) and high spectral resolution on short records.
/// Matches `cokelaer/spectrum.arburg` conventions: `A(z) = 1 + sum_{k=1}^p a_k z^{-k}`.
pub fn ar_burg(
  values : Array[Double],
  order : Int32,
  sample_rate_hz~ : Double = 1.0,
  demean~ : Bool = true,
) -> Result[ArModel, SpectrumError] {
  match validate_uniform_signal(values, sample_rate_hz, 3, "ar_burg") {
    Err(e) => return Err(e)
    Ok(_) => ()
  }
  let n = values.length()
  if order < 1 || order >= n {
    return Err(
      InvalidInput(
        "Burg AR order must satisfy 1 <= order < N (got order=\{order}, N=\{n})",
      ),
    )
  }
  let x = demean_copy(values, demean)
  let mut e_var = 0.0
  for v in x {
    e_var = e_var + v * v
  }
  e_var = e_var / n.to_double()
  if e_var <= 1.0e-30 {
    return Err(NumericalError("Burg AR received zero-variance constant signal"))
  }

  let mut ef = x.copy()
  let mut eb = x.copy()
  let a = Array::make(order, 0.0)
  let refl = Array::make(order, 0.0)

  for m = 1; m <= order; m = m + 1 {
    let mut num = 0.0
    let mut den = 0.0
    for i = m; i < n; i = i + 1 {
      let f_i = ef[i]
      let b_prev = eb[i - 1]
      num = num + f_i * b_prev
      den = den + f_i * f_i + b_prev * b_prev
    }
    if den <= 1.0e-30 {
      return Err(
        NumericalError("Burg denominator vanished at recursion order \{m}"),
      )
    }
    let km = -2.0 * num / den
    if km.abs() >= 1.0 {
      return Err(
        NumericalError(
          "Burg reflection coefficient |k_\{m}| = \{km.abs()} reached unit boundary",
        ),
      )
    }
    refl[m - 1] = km
    let prev_a = a.copy()
    a[m - 1] = km
    for j = 0; j < m - 1; j = j + 1 {
      a[j] = prev_a[j] + km * prev_a[m - 2 - j]
    }
    e_var = e_var * (1.0 - km * km)

    let next_ef = ef.copy()
    let next_eb = eb.copy()
    for i = m; i < n; i = i + 1 {
      next_ef[i] = ef[i] + km * eb[i - 1]
      next_eb[i] = eb[i - 1] + km * ef[i]
    }
    ef = next_ef
    eb = next_eb
  }

  finalize_ar_model(Burg, a, e_var, refl, n, sample_rate_hz)
}

///|
/// Yule-Walker Autoregressive (AR) estimator using biased autocorrelation
/// and Levinson-Durbin recursion (guaranteed positive-definite Toeplitz system).
pub fn ar_yule_walker(
  values : Array[Double],
  order : Int32,
  sample_rate_hz~ : Double = 1.0,
  demean~ : Bool = true,
) -> Result[ArModel, SpectrumError] {
  match validate_uniform_signal(values, sample_rate_hz, 3, "ar_yule_walker") {
    Err(e) => return Err(e)
    Ok(_) => ()
  }
  let n = values.length()
  if order < 1 || order >= n {
    return Err(
      InvalidInput(
        "Yule-Walker AR order must satisfy 1 <= order < N (got order=\{order}, N=\{n})",
      ),
    )
  }
  let x = demean_copy(values, demean)
  let r = Array::make(order + 1, 0.0)
  for lag = 0; lag <= order; lag = lag + 1 {
    let mut sum = 0.0
    for i = 0; i < n - lag; i = i + 1 {
      sum = sum + x[i] * x[i + lag]
    }
    r[lag] = sum / n.to_double()
  }
  if r[0] <= 1.0e-30 {
    return Err(
      NumericalError("Yule-Walker AR received zero-variance constant signal"),
    )
  }

  let a = Array::make(order, 0.0)
  let refl = Array::make(order, 0.0)
  let mut e_var = r[0]

  for m = 1; m <= order; m = m + 1 {
    let mut acc = r[m]
    for j = 0; j < m - 1; j = j + 1 {
      acc = acc + a[j] * r[m - 1 - j]
    }
    if e_var <= 1.0e-30 {
      return Err(
        NumericalError("Levinson-Durbin error variance vanished at order \{m}"),
      )
    }
    let km = -acc / e_var
    if km.abs() >= 1.0 {
      return Err(
        NumericalError(
          "Yule-Walker reflection coefficient |k_\{m}| = \{km.abs()} reached unit boundary",
        ),
      )
    }
    refl[m - 1] = km
    let prev_a = a.copy()
    a[m - 1] = km
    for j = 0; j < m - 1; j = j + 1 {
      a[j] = prev_a[j] + km * prev_a[m - 2 - j]
    }
    e_var = e_var * (1.0 - km * km)
  }

  finalize_ar_model(YuleWalker, a, e_var, refl, n, sample_rate_hz)
}

///|
/// Modified Covariance (Marple forward-backward least squares) AR estimator.
///
/// Minimizes the joint forward and backward linear prediction squared error
/// without windowing endpoints, eliminating spectral line splitting.
pub fn ar_modcov(
  values : Array[Double],
  order : Int32,
  sample_rate_hz~ : Double = 1.0,
  demean~ : Bool = true,
) -> Result[ArModel, SpectrumError] {
  match validate_uniform_signal(values, sample_rate_hz, 4, "ar_modcov") {
    Err(e) => return Err(e)
    Ok(_) => ()
  }
  let n = values.length()
  if order < 1 || 2 * order >= n {
    return Err(
      InvalidInput(
        "Modified Covariance AR requires 1 <= order and 2*order < N (got order=\{order}, N=\{n})",
      ),
    )
  }
  let x = demean_copy(values, demean)
  let mat : Array[Array[Double]] = Array::makei(order, fn(_) {
    Array::make(order, 0.0)
  })
  let rhs = Array::make(order, 0.0)

  for i = order; i < n; i = i + 1 {
    for j = 0; j < order; j = j + 1 {
      let xf_j = x[i - 1 - j]
      let xb_j = x[i - order + 1 + j]
      rhs[j] = rhs[j] - (x[i] * xf_j + x[i - order] * xb_j)
      for k = j; k < order; k = k + 1 {
        let xf_k = x[i - 1 - k]
        let xb_k = x[i - order + 1 + k]
        mat[j][k] = mat[j][k] + xf_j * xf_k + xb_j * xb_k
      }
    }
  }
  for j = 0; j < order; j = j + 1 {
    for k = 0; k < j; k = k + 1 {
      mat[j][k] = mat[k][j]
    }
  }

  let a = match solve_real_linear(mat, rhs) {
    Err(e) => return Err(e)
    Ok(sol) => sol
  }

  // Direct non-negative forward-backward prediction error variance
  let mut err_sq = 0.0
  for i = order; i < n; i = i + 1 {
    let mut ef_i = x[i]
    let mut eb_i = x[i - order]
    for j = 0; j < order; j = j + 1 {
      ef_i = ef_i + a[j] * x[i - 1 - j]
      eb_i = eb_i + a[j] * x[i - order + 1 + j]
    }
    err_sq = err_sq + ef_i * ef_i + eb_i * eb_i
  }
  let variance = err_sq / (2.0 * (n - order).to_double())

  // Backward Levinson step-down to compute reflection coefficients (when non-singular)
  let refl = Array::make(order, 0.0)
  let mut cur = a.copy()
  let mut m = order
  while m >= 1 {
    let km = cur[m - 1]
    refl[m - 1] = km
    let denom = 1.0 - km * km
    if m > 1 && denom.abs() > 1.0e-12 {
      let prev = Array::make(m - 1, 0.0)
      for j = 0; j < m - 1; j = j + 1 {
        prev[j] = (cur[j] - km * cur[m - 2 - j]) / denom
      }
      cur = prev
    } else if m > 1 {
      break
    }
    m = m - 1
  }

  finalize_ar_model(ModifiedCovariance, a, variance, refl, n, sample_rate_hz)
}

///|
/// Unified AR model fitting dispatcher (`Burg`, `YuleWalker`, `ModifiedCovariance`).
pub fn ar_fit(
  values : Array[Double],
  order : Int32,
  estimator~ : ArMethod = Burg,
  sample_rate_hz~ : Double = 1.0,
  demean~ : Bool = true,
) -> Result[ArModel, SpectrumError] {
  match estimator {
    Burg => ar_burg(values, order, sample_rate_hz~, demean~)
    YuleWalker => ar_yule_walker(values, order, sample_rate_hz~, demean~)
    ModifiedCovariance => ar_modcov(values, order, sample_rate_hz~, demean~)
  }
}

///|
/// Evaluate information criterion (`AIC`, `AICc`, `BIC`, `FPE`) for an AR model.
pub fn ar_criterion_score(
  model : ArModel,
  criterion : ArOrderCriterion,
) -> Result[Double, SpectrumError] {
  let n = model.sample_count.to_double()
  let p = model.order.to_double()
  let sigma2 = if model.variance <= 1.0e-300 {
    1.0e-300
  } else {
    model.variance
  }
  match criterion {
    Aic => Ok(n * @math.ln(sigma2) + 2.0 * p)
    Aicc => {
      let denom = n - p - 1.0
      if denom <= 0.0 {
        return Err(
          InvalidInput(
            "AICc requires N > p + 1 (got N=\{model.sample_count}, p=\{model.order})",
          ),
        )
      }
      Ok(n * @math.ln(sigma2) + 2.0 * p + 2.0 * p * (p + 1.0) / denom)
    }
    Bic => Ok(n * @math.ln(sigma2) + p * @math.ln(n))
    Fpe => {
      let denom = n - p - 1.0
      if denom <= 0.0 {
        return Err(
          InvalidInput(
            "FPE requires N > p + 1 (got N=\{model.sample_count}, p=\{model.order})",
          ),
        )
      }
      Ok(sigma2 * (n + p + 1.0) / denom)
    }
  }
}

///|
/// Automatic AR model order selection across `1..=max_order` via AIC, AICc, BIC, or FPE.
pub fn select_ar_order(
  values : Array[Double],
  max_order : Int32,
  estimator~ : ArMethod = Burg,
  criterion~ : ArOrderCriterion = Aicc,
  sample_rate_hz~ : Double = 1.0,
  demean~ : Bool = true,
) -> Result[ArOrderSelection, SpectrumError] {
  if max_order < 1 {
    return Err(InvalidInput("max_order must be >= 1, got \{max_order}"))
  }
  let orders : Array[Int32] = []
  let scores : Array[Double] = []
  let mut best_model_opt : ArModel? = None
  let mut best_score = 0.0
  let mut best_order = 1

  for p = 1; p <= max_order; p = p + 1 {
    let model = match ar_fit(values, p, estimator~, sample_rate_hz~, demean~) {
      Err(e) => return Err(e)
      Ok(m) => m
    }
    let score = match ar_criterion_score(model, criterion) {
      Err(e) => return Err(e)
      Ok(s) => s
    }
    orders.push(p)
    scores.push(score)
    match best_model_opt {
      None => {
        best_model_opt = Some(model)
        best_score = score
        best_order = p
      }
      Some(_) =>
        if score < best_score {
          best_model_opt = Some(model)
          best_score = score
          best_order = p
        }
    }
  }
  match best_model_opt {
    None => Err(NumericalError("no AR candidate order evaluated"))
    Some(best_model) =>
      Ok({ estimator, criterion, best_order, orders, scores, best_model, })
  }
}

///|
/// Evaluate the continuous analytical AR PSD at a single physical frequency `frequency_hz`:
/// `P_two_sided(f) = (sigma_p^2 / fs) / |1 + sum_{k=1}^p a_k exp(-i 2 pi k f / fs)|^2`.
pub fn ar_psd_at(
  model : ArModel,
  frequency_hz : Double,
  one_sided~ : Bool = true,
) -> Result[Double, SpectrumError] {
  if model.sample_rate_hz.is_nan() ||
    model.sample_rate_hz.is_inf() ||
    model.sample_rate_hz <= 0.0 ||
    model.variance.is_nan() ||
    model.variance.is_inf() ||
    model.variance < 0.0 {
    return Err(InvalidInput("AR model has invalid sample_rate_hz or variance"))
  }
  if frequency_hz.is_nan() ||
    frequency_hz.is_inf() ||
    frequency_hz < 0.0 ||
    frequency_hz > 0.5 * model.sample_rate_hz + 1.0e-12 {
    return Err(
      InvalidInput(
        "frequency_hz must lie in [0, fs/2] (got \{frequency_hz}, fs=\{model.sample_rate_hz})",
      ),
    )
  }
  let omega = two_pi * frequency_hz / model.sample_rate_hz
  let mut den_re = 1.0
  let mut den_im = 0.0
  for k = 0; k < model.ar_coeffs.length(); k = k + 1 {
    let ang = omega * (k + 1).to_double()
    den_re = den_re + model.ar_coeffs[k] * @math.cos(ang)
    den_im = den_im - model.ar_coeffs[k] * @math.sin(ang)
  }
  let den2 = den_re * den_re + den_im * den_im
  if den2 <= 1.0e-30 {
    return Err(NumericalError("AR denominator vanished on unit circle"))
  }
  let two_sided = model.variance / (model.sample_rate_hz * den2)
  if !one_sided {
    return Ok(two_sided)
  }
  let nyq = 0.5 * model.sample_rate_hz
  let is_endpoint = frequency_hz <= 1.0e-12 ||
    (frequency_hz - nyq).abs() <= 1.0e-12
  if is_endpoint {
    Ok(two_sided)
  } else {
    Ok(2.0 * two_sided)
  }
}

///|
/// Evaluate the one-sided continuous analytical AR PSD on a frequency grid
/// (defaults to `nfft / 2 + 1` uniformly spaced bins in `[0, fs / 2]`).
pub fn ar_psd(
  model : ArModel,
  nfft~ : Int32 = 512,
  frequencies_hz? : Array[Double],
) -> Result[ArPsdResult, SpectrumError] {
  let freqs = match frequencies_hz {
    Some(f) => {
      if f.length() == 0 {
        return Err(InvalidInput("frequencies_hz must not be empty"))
      }
      f
    }
    None => {
      if nfft < 4 {
        return Err(InvalidInput("nfft must be >= 4, got \{nfft}"))
      }
      let n_bins = nfft / 2 + 1
      Array::makei(n_bins, fn(j) {
        j.to_double() * model.sample_rate_hz / nfft.to_double()
      })
    }
  }
  let psd : Array[Double] = []
  let mut best_idx = 0
  let mut best_val = -1.0
  for i = 0; i < freqs.length(); i = i + 1 {
    let val = match ar_psd_at(model, freqs[i], one_sided=true) {
      Err(e) => return Err(e)
      Ok(v) => v
    }
    psd.push(val)
    if val > best_val {
      best_val = val
      best_idx = i
    }
  }
  Ok({
    model,
    frequencies_hz: freqs,
    psd,
    peak_frequency_hz: freqs[best_idx],
    peak_psd: best_val,
  })
}
