///|
/// Validate Lomb-Scargle input arrays and return normalized weights `(w, total_weight, time_var_s2)`.
fn validate_lomb_inputs(
  times_s : Array[Double],
  values : Array[Double],
  dy : Array[Double]?,
) -> Result[(Array[Double], Double, Double), SpectrumError] {
  let n = times_s.length()
  if n < 4 {
    return Err(
      InvalidInput("Lomb-Scargle requires at least 4 samples, got \{n}"),
    )
  }
  if values.length() != n {
    return Err(
      InvalidInput(
        "times_s (\{n}) and values (\{values.length()}) must have equal length",
      ),
    )
  }
  for i = 0; i < n; i = i + 1 {
    if times_s[i].is_nan() ||
      times_s[i].is_inf() ||
      values[i].is_nan() ||
      values[i].is_inf() {
      return Err(InvalidInput("non-finite value at sample index \{i}"))
    }
  }
  let raw_w : Array[Double] = match dy {
    None => Array::make(n, 1.0)
    Some(sigmas) => {
      if sigmas.length() != n {
        return Err(
          InvalidInput(
            "dy (\{sigmas.length()}) must match times_s length (\{n})",
          ),
        )
      }
      let out : Array[Double] = []
      for i = 0; i < n; i = i + 1 {
        let s = sigmas[i]
        if s.is_nan() || s.is_inf() || s <= 0.0 {
          return Err(
            InvalidInput("uncertainty dy[\{i}] must be finite and positive"),
          )
        }
        out.push(1.0 / (s * s))
      }
      out
    }
  }
  let mut w_sum = 0.0
  for rw in raw_w {
    w_sum = w_sum + rw
  }
  if w_sum <= 0.0 || w_sum.is_nan() || w_sum.is_inf() {
    return Err(NumericalError("invalid total weight in Lomb-Scargle"))
  }
  let w : Array[Double] = Array::makei(n, fn(i) { raw_w[i] / w_sum })
  let mut t_mean = 0.0
  for i = 0; i < n; i = i + 1 {
    t_mean = t_mean + w[i] * times_s[i]
  }
  let mut t_var = 0.0
  for i = 0; i < n; i = i + 1 {
    let dt = times_s[i] - t_mean
    t_var = t_var + w[i] * dt * dt
  }
  if t_var <= 0.0 {
    return Err(InvalidInput("timestamps have zero time span"))
  }
  Ok((w, w_sum, t_var))
}

///|
/// Automatic frequency grid heuristic for unevenly sampled timestamps (Astropy convention).
///
/// Computes baseline `T = max(t) - min(t)`, step `df = 1 / (samples_per_peak * T)`,
/// and average Nyquist `f_nyq = N / (2 * T)`.
pub fn autofrequency(
  times_s : Array[Double],
  samples_per_peak~ : Double = 5.0,
  nyquist_factor~ : Double = 5.0,
  minimum_frequency? : Double,
  maximum_frequency? : Double,
) -> Result[Array[Double], SpectrumError] {
  let n = times_s.length()
  if n < 2 {
    return Err(InvalidInput("autofrequency requires at least 2 timestamps"))
  }
  if samples_per_peak <= 0.0 || nyquist_factor <= 0.0 {
    return Err(
      InvalidInput("samples_per_peak and nyquist_factor must be positive"),
    )
  }
  let mut t_min = times_s[0]
  let mut t_max = times_s[0]
  for t in times_s {
    if t.is_nan() || t.is_inf() {
      return Err(InvalidInput("non-finite timestamp in autofrequency"))
    }
    if t < t_min {
      t_min = t
    }
    if t > t_max {
      t_max = t
    }
  }
  let baseline = t_max - t_min
  if baseline <= 0.0 {
    return Err(InvalidInput("timestamps must span a positive duration"))
  }
  let df = 1.0 / (samples_per_peak * baseline)
  let f_nyq = 0.5 * n.to_double() / baseline
  let f_min = match minimum_frequency {
    Some(v) => v
    None => 0.5 * df
  }
  let f_max = match maximum_frequency {
    Some(v) => v
    None => nyquist_factor * f_nyq
  }
  if f_min <= 0.0 || f_max <= f_min {
    return Err(
      InvalidInput("invalid frequency bounds: min=\{f_min}, max=\{f_max}"),
    )
  }
  let count = ((f_max - f_min) / df).floor().to_int() + 1
  if count <= 0 || count > 200000 {
    return Err(
      InvalidInput(
        "autofrequency grid size \{count} out of safe bounds [1, 200000]",
      ),
    )
  }
  let freqs : Array[Double] = Array::makei(count, fn(i) {
    f_min + i.to_double() * df
  })
  Ok(freqs)
}

///|
fn apply_lomb_normalization(
  p_std : Double,
  w_sum : Double,
  yy : Double,
  norm : LombNormalization,
) -> Double {
  let clamped = if p_std < 0.0 {
    0.0
  } else if p_std > 1.0 {
    1.0
  } else {
    p_std
  }
  match norm {
    Standard => clamped
    Model =>
      if clamped >= 1.0 - 1.0e-15 {
        1.0e15
      } else {
        clamped / (1.0 - clamped)
      }
    Log =>
      if clamped >= 1.0 - 1.0e-15 {
        34.538776394910684
      } else {
        -@math.ln_1p(-clamped)
      }
    Psd => 0.5 * w_sum * yy * clamped
  }
}

///|
/// Core single-frequency evaluation returning `(p_std, cos_coeff, sin_coeff, offset)`.
fn lomb_eval_single(
  times_s : Array[Double],
  y_centered : Array[Double],
  y_mean : Double,
  w : Array[Double],
  yy : Double,
  freq_hz : Double,
  floating_mean : Bool,
  center_data : Bool,
) -> (Double, Double, Double, Double) {
  let n = times_s.length()
  let omega = two_pi * freq_hz
  let base_offset = if center_data || floating_mean { y_mean } else { 0.0 }
  let scale_tol = 1.0e-26 * (y_mean * y_mean + 1.0)
  if yy <= scale_tol || omega <= 0.0 {
    return (0.0, 0.0, 0.0, base_offset)
  }
  let mut c_sum = 0.0
  let mut s_sum = 0.0
  let mut cc = 0.0
  let mut ss = 0.0
  let mut cs = 0.0
  for i = 0; i < n; i = i + 1 {
    let ang = omega * times_s[i]
    let ci = @math.cos(ang)
    let si = @math.sin(ang)
    let wi = w[i]
    c_sum = c_sum + wi * ci
    s_sum = s_sum + wi * si
    cc = cc + wi * ci * ci
    ss = ss + wi * si * si
    cs = cs + wi * ci * si
  }
  let omega_tau = if floating_mean {
    let h_cc = cc - c_sum * c_sum
    let h_ss = ss - s_sum * s_sum
    let h_cs = cs - c_sum * s_sum
    0.5 * @math.atan2(2.0 * h_cs, h_cc - h_ss)
  } else {
    0.5 * @math.atan2(2.0 * cs, cc - ss)
  }

  let mut c_tau = 0.0
  let mut s_tau = 0.0
  if floating_mean {
    for i = 0; i < n; i = i + 1 {
      let phi = omega * times_s[i] - omega_tau
      c_tau = c_tau + w[i] * @math.cos(phi)
      s_tau = s_tau + w[i] * @math.sin(phi)
    }
  }

  let mut yc_tau = 0.0
  let mut ys_tau = 0.0
  let mut cc_tau = 0.0
  let mut ss_tau = 0.0
  for i = 0; i < n; i = i + 1 {
    let phi = omega * times_s[i] - omega_tau
    let dc = @math.cos(phi) - c_tau
    let ds = @math.sin(phi) - s_tau
    let wi = w[i]
    let yi = y_centered[i]
    yc_tau = yc_tau + wi * yi * dc
    ys_tau = ys_tau + wi * yi * ds
    cc_tau = cc_tau + wi * dc * dc
    ss_tau = ss_tau + wi * ds * ds
  }

  let a_tau = if cc_tau > 1.0e-30 { yc_tau / cc_tau } else { 0.0 }
  let b_tau = if ss_tau > 1.0e-30 { ys_tau / ss_tau } else { 0.0 }
  let term_c = if cc_tau > 1.0e-30 { yc_tau * yc_tau / cc_tau } else { 0.0 }
  let term_s = if ss_tau > 1.0e-30 { ys_tau * ys_tau / ss_tau } else { 0.0 }
  let raw_p = (term_c + term_s) / yy
  let p_std = if raw_p < 0.0 { 0.0 } else if raw_p > 1.0 { 1.0 } else { raw_p }

  let cos_t = @math.cos(omega_tau)
  let sin_t = @math.sin(omega_tau)
  let cos_coeff = a_tau * cos_t - b_tau * sin_t
  let sin_coeff = a_tau * sin_t + b_tau * cos_t
  let offset = if floating_mean {
    base_offset - a_tau * c_tau - b_tau * s_tau
  } else {
    base_offset
  }
  (p_std, cos_coeff, sin_coeff, offset)
}

///|
/// Evaluate Standard or Generalized Floating-Mean Lomb-Scargle power on `frequencies_hz`.
pub fn lomb_scargle_power(
  times_s : Array[Double],
  values : Array[Double],
  frequencies_hz : Array[Double],
  dy? : Array[Double],
  config~ : LombConfig = LombConfig::default(),
) -> Result[Array[Double], SpectrumError] {
  if frequencies_hz.length() == 0 {
    return Err(InvalidInput("frequencies_hz must not be empty"))
  }
  let (w, w_sum, _) = match validate_lomb_inputs(times_s, values, dy) {
    Err(e) => return Err(e)
    Ok(v) => v
  }
  let n = times_s.length()
  let mut y_mean = 0.0
  for i = 0; i < n; i = i + 1 {
    y_mean = y_mean + w[i] * values[i]
  }
  let do_center = config.center_data || config.floating_mean
  let y_work : Array[Double] = Array::makei(n, fn(i) {
    if do_center {
      values[i] - y_mean
    } else {
      values[i]
    }
  })
  let mut yy = 0.0
  for i = 0; i < n; i = i + 1 {
    yy = yy + w[i] * y_work[i] * y_work[i]
  }
  let out : Array[Double] = []
  for f in frequencies_hz {
    if f.is_nan() || f.is_inf() || f <= 0.0 {
      return Err(
        InvalidInput("frequency must be finite and strictly positive, got \{f}"),
      )
    }
    let (p_std, _, _, _) = lomb_eval_single(
      times_s,
      y_work,
      y_mean,
      w,
      yy,
      f,
      config.floating_mean,
      config.center_data,
    )
    out.push(apply_lomb_normalization(p_std, w_sum, yy, config.normalization))
  }
  Ok(out)
}

///|
/// Fit the best weighted sinusoid `a*cos(2*pi*f*t) + b*sin(2*pi*f*t) + offset` at `frequency_hz`.
pub fn lomb_scargle_model(
  times_s : Array[Double],
  values : Array[Double],
  frequency_hz : Double,
  dy? : Array[Double],
  config~ : LombConfig = LombConfig::default(),
) -> Result[SinusoidFit, SpectrumError] {
  if frequency_hz.is_nan() || frequency_hz.is_inf() || frequency_hz <= 0.0 {
    return Err(
      InvalidInput("frequency_hz must be finite and strictly positive"),
    )
  }
  let (w, w_sum, _) = match validate_lomb_inputs(times_s, values, dy) {
    Err(e) => return Err(e)
    Ok(v) => v
  }
  let n = times_s.length()
  let mut y_mean = 0.0
  for i = 0; i < n; i = i + 1 {
    y_mean = y_mean + w[i] * values[i]
  }
  let do_center = config.center_data || config.floating_mean
  let y_work : Array[Double] = Array::makei(n, fn(i) {
    if do_center {
      values[i] - y_mean
    } else {
      values[i]
    }
  })
  let mut yy = 0.0
  for i = 0; i < n; i = i + 1 {
    yy = yy + w[i] * y_work[i] * y_work[i]
  }
  let (p_std, cos_coeff, sin_coeff, offset) = lomb_eval_single(
    times_s,
    y_work,
    y_mean,
    w,
    yy,
    frequency_hz,
    config.floating_mean,
    config.center_data,
  )
  let amplitude = (cos_coeff * cos_coeff + sin_coeff * sin_coeff).sqrt()
  let phase_rad = @math.atan2(-sin_coeff, cos_coeff)
  let power = apply_lomb_normalization(p_std, w_sum, yy, config.normalization)
  Ok({
    frequency_hz,
    cos_coeff,
    sin_coeff,
    offset,
    amplitude,
    phase_rad,
    power,
  })
}

///|
/// Reconstruct time-domain values of a fitted `SinusoidFit` on `times_s`.
pub fn evaluate_sinusoid(
  fit : SinusoidFit,
  times_s : Array[Double],
) -> Array[Double] {
  let omega = two_pi * fit.frequency_hz
  Array::makei(times_s.length(), fn(i) {
    let ang = omega * times_s[i]
    fit.cos_coeff * @math.cos(ang) + fit.sin_coeff * @math.sin(ang) + fit.offset
  })
}

///|
/// Analytical Baluev (2008, MNRAS 385, 1279) False Alarm Probability upper bound.
///
/// Matches `astropy.timeseries.LombScargle.false_alarm_probability(method='baluev')`.
pub fn false_alarm_probability(
  power : Double,
  max_frequency_hz : Double,
  sample_count : Int32,
  time_variance_s2 : Double,
  normalization~ : LombNormalization = Standard,
  floating_mean~ : Bool = true,
) -> Result[Double, SpectrumError] {
  if power.is_nan() || power.is_inf() || power < 0.0 {
    return Err(InvalidInput("power must be finite and non-negative"))
  }
  if max_frequency_hz <= 0.0 ||
    max_frequency_hz.is_nan() ||
    max_frequency_hz.is_inf() {
    return Err(InvalidInput("max_frequency_hz must be finite and positive"))
  }
  if time_variance_s2 <= 0.0 ||
    time_variance_s2.is_nan() ||
    time_variance_s2.is_inf() {
    return Err(InvalidInput("time_variance_s2 must be finite and positive"))
  }
  let dh = if floating_mean { 1 } else { 0 }
  let nh = sample_count - dh
  let nk = nh - 2
  if nk <= 1 {
    return Err(
      InvalidInput(
        "insufficient degrees of freedom for Baluev FAP (N=\{sample_count})",
      ),
    )
  }
  if power == 0.0 {
    return Ok(1.0)
  }
  let w_eff = max_frequency_hz * (4.0 * pi * time_variance_s2).sqrt()
  let nh_d = nh.to_double()
  let nk_d = nk.to_double()
  let (p_single, tau) = match normalization {
    Psd => {
      let ez = @math.exp(-power)
      (ez, w_eff * power.sqrt() * ez)
    }
    Standard => {
      if power >= 1.0 {
        return Ok(0.0)
      }
      let one_minus_z = 1.0 - power
      let p_s = @math.pow(one_minus_z, 0.5 * nk_d)
      let gamma_ratio = @math.exp(
        ln_gamma(0.5 * nh_d) - ln_gamma(0.5 * (nh_d - 1.0)),
      )
      let tau_val = gamma_ratio *
        w_eff *
        @math.pow(one_minus_z, 0.5 * (nk_d - 1.0)) *
        power.sqrt()
      (p_s, tau_val)
    }
    Model => {
      // Baluev (2008) Table 1 z_2 normalization: gamma(N_K) * W * (1 + Z)^(-N_K/2) * sqrt(N_K * Z / 2)
      let one_plus_z = 1.0 + power
      let p_s = @math.pow(one_plus_z, -0.5 * nk_d)
      let gamma_ratio = @math.exp(
        ln_gamma(0.5 * nk_d) - ln_gamma(0.5 * (nk_d - 1.0)),
      )
      let tau_val = gamma_ratio * w_eff * p_s * power.sqrt()
      (p_s, tau_val)
    }
    Log => {
      // Baluev (2008) Table 1 z_3 normalization written overflow-free via exp(-0.5*(N_K-1)*Z) * sqrt(-expm1(-Z))
      let p_s = @math.exp(-0.5 * nk_d * power)
      let gamma_ratio = @math.exp(
        ln_gamma(0.5 * nk_d) - ln_gamma(0.5 * (nk_d - 1.0)),
      )
      let one_minus_emz = -@math.expm1(-power)
      let tau_val = gamma_ratio *
        w_eff *
        @math.exp(-0.5 * (nk_d - 1.0) * power) *
        one_minus_emz.sqrt()
      (p_s, tau_val)
    }
  }
  // Numerically stable evaluation of 1 - (1 - p_single) * exp(-tau)
  let fap = -@math.expm1(-tau) + p_single * @math.exp(-tau)
  if fap < 0.0 {
    Ok(0.0)
  } else if fap > 1.0 {
    Ok(1.0)
  } else {
    Ok(fap)
  }
}

///|
/// Invert Baluev (2008) FAP to compute the power threshold for a target `fap` in `(0, 1)`.
pub fn false_alarm_level(
  fap : Double,
  max_frequency_hz : Double,
  sample_count : Int32,
  time_variance_s2 : Double,
  normalization~ : LombNormalization = Standard,
  floating_mean~ : Bool = true,
) -> Result[Double, SpectrumError] {
  if fap.is_nan() || fap.is_inf() || fap <= 0.0 || fap >= 1.0 {
    return Err(InvalidInput("target fap must lie strictly inside (0, 1)"))
  }
  // Validate arguments and solve in Standard [0, 1] or Psd [0, inf) domain
  match normalization {
    Psd => {
      let mut lo = 0.0
      let mut hi = 1.0
      // Expand upper bracket until FAP(hi) <= fap
      for _k = 0; _k < 40; _k = _k + 1 {
        match
          false_alarm_probability(
            hi,
            max_frequency_hz,
            sample_count,
            time_variance_s2,
            normalization=Psd,
            floating_mean~,
          ) {
          Err(e) => return Err(e)
          Ok(val) => if val <= fap { break } else { hi = hi * 2.0 }
        }
      }
      for _iter = 0; _iter < 80; _iter = _iter + 1 {
        let mid = 0.5 * (lo + hi)
        if mid == lo || mid == hi {
          break
        }
        match
          false_alarm_probability(
            mid,
            max_frequency_hz,
            sample_count,
            time_variance_s2,
            normalization=Psd,
            floating_mean~,
          ) {
          Err(e) => return Err(e)
          Ok(val) => if val > fap { lo = mid } else { hi = mid }
        }
        if (hi - lo).abs() <= 1.0e-14 * (hi + 1.0) {
          break
        }
      }
      Ok(0.5 * (lo + hi))
    }
    Standard | Model | Log => {
      let mut lo = 0.0
      let mut hi = 1.0 - 1.0e-15
      for _iter = 0; _iter < 80; _iter = _iter + 1 {
        let mid = 0.5 * (lo + hi)
        if mid == lo || mid == hi {
          break
        }
        let probe = match normalization {
          Standard => mid
          Model => mid / (1.0 - mid)
          Log => -@math.ln_1p(-mid)
          Psd => mid
        }
        match
          false_alarm_probability(
            probe,
            max_frequency_hz,
            sample_count,
            time_variance_s2,
            normalization~,
            floating_mean~,
          ) {
          Err(e) => return Err(e)
          Ok(val) => if val > fap { lo = mid } else { hi = mid }
        }
        if (hi - lo).abs() <= 1.0e-14 {
          break
        }
      }
      let z1 = 0.5 * (lo + hi)
      match normalization {
        Standard => Ok(z1)
        Model => Ok(z1 / (1.0 - z1))
        Log => Ok(-@math.ln_1p(-z1))
        Psd => Ok(z1)
      }
    }
  }
}

///|
/// High-level Lomb-Scargle periodogram with Baluev FAP, 1%/0.1% significance levels,
/// and best-fit sinusoidal model reconstruction.
pub fn lomb_scargle(
  times_s : Array[Double],
  values : Array[Double],
  frequencies_hz? : Array[Double],
  dy? : Array[Double],
  config~ : LombConfig = LombConfig::default(),
) -> Result[LombResult, SpectrumError] {
  let (_, _, time_var) = match validate_lomb_inputs(times_s, values, dy) {
    Err(e) => return Err(e)
    Ok(v) => v
  }
  let freqs = match frequencies_hz {
    Some(f) => f
    None =>
      match autofrequency(times_s) {
        Err(e) => return Err(e)
        Ok(f) => f
      }
  }
  let power = match lomb_scargle_power(times_s, values, freqs, dy?, config~) {
    Err(e) => return Err(e)
    Ok(p) => p
  }
  let mut best_idx = 0
  let mut best_pow = power[0]
  let mut max_freq = freqs[0]
  for i = 0; i < power.length(); i = i + 1 {
    if power[i] > best_pow {
      best_pow = power[i]
      best_idx = i
    }
    if freqs[i] > max_freq {
      max_freq = freqs[i]
    }
  }
  let peak_freq = freqs[best_idx]
  // Subtracting the sample mean via center_data consumes 1 null-hypothesis DOF (d_H = 1),
  // matching astropy.timeseries.LombScargle(fit_mean=..., center_data=True).
  let has_mean_dof = config.floating_mean || config.center_data
  let peak_fap = match
    false_alarm_probability(
      best_pow,
      max_freq,
      times_s.length(),
      time_var,
      normalization=config.normalization,
      floating_mean=has_mean_dof,
    ) {
    Err(e) => return Err(e)
    Ok(v) => v
  }
  let fap_level_01 = match
    false_alarm_level(
      0.01,
      max_freq,
      times_s.length(),
      time_var,
      normalization=config.normalization,
      floating_mean=has_mean_dof,
    ) {
    Err(e) => return Err(e)
    Ok(v) => v
  }
  let fap_level_001 = match
    false_alarm_level(
      0.001,
      max_freq,
      times_s.length(),
      time_var,
      normalization=config.normalization,
      floating_mean=has_mean_dof,
    ) {
    Err(e) => return Err(e)
    Ok(v) => v
  }
  let best_fit = match
    lomb_scargle_model(times_s, values, peak_freq, dy?, config~) {
    Err(e) => return Err(e)
    Ok(fit) => fit
  }
  Ok({
    frequencies_hz: freqs,
    power,
    peak_frequency_hz: peak_freq,
    peak_power: best_pow,
    peak_fap,
    fap_level_01,
    fap_level_001,
    best_fit,
    normalization: config.normalization,
    floating_mean: config.floating_mean,
    sample_count: times_s.length(),
    max_frequency_hz: max_freq,
    time_variance_s2: time_var,
  })
}
