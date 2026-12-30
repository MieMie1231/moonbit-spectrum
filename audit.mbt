///|
fn finalize_certificate(
  domain : String,
  checks : Array[AuditCheck],
) -> AuditCertificate {
  if checks.length() == 0 {
    return {
      domain,
      certified: false,
      checks: [
        {
          name: "non_empty_audit",
          passed: false,
          measured: 0.0,
          tolerance: 1.0,
          detail: "audit certificate must execute at least one check",
        },
      ],
      summary: "FAILED (0 checks executed)",
    }
  }
  let mut passed_count = 0
  for c in checks {
    if c.passed {
      passed_count = passed_count + 1
    }
  }
  let all_ok = passed_count == checks.length()
  let status = if all_ok { "CERTIFIED" } else { "FAILED" }
  {
    domain,
    certified: all_ok,
    checks,
    summary: "\{status}: \{passed_count}/\{checks.length()} checks passed",
  }
}

///|
/// Independent fail-closed mathematical audit of a `LombResult`.
///
/// Independently re-evaluates the peak periodogram value, weighted sinusoid model,
/// SSE variance reduction, normalization bounds, and Baluev FAP consistency.
pub fn audit_lomb(
  times_s : Array[Double],
  values : Array[Double],
  result : LombResult,
  dy? : Array[Double],
  config? : LombConfig,
) -> AuditCertificate {
  let checks : Array[AuditCheck] = []
  let cfg = match config {
    Some(c) => c
    None =>
      {
        floating_mean: result.floating_mean,
        center_data: true,
        normalization: result.normalization,
      }
  }
  let n_freq = result.frequencies_hz.length()
  let grid_ok = n_freq > 0 &&
    n_freq == result.power.length() &&
    result.sample_count == times_s.length()
  checks.push({
    name: "grid_and_sample_count",
    passed: grid_ok,
    measured: n_freq.to_double(),
    tolerance: 1.0,
    detail: "frequency grid length matches power array and sample count",
  })
  if !grid_ok {
    return finalize_certificate("lomb_scargle", checks)
  }

  // Check normalization bounds and peak argmax consistency
  let mut bounds_ok = true
  let mut max_p = result.power[0]
  let mut max_idx = 0
  let mut max_f = result.frequencies_hz[0]
  for i = 0; i < n_freq; i = i + 1 {
    let p = result.power[i]
    let f = result.frequencies_hz[i]
    if p.is_nan() || p.is_inf() || f.is_nan() || f.is_inf() || p < -1.0e-12 {
      bounds_ok = false
    }
    match result.normalization {
      Standard => if p > 1.0 + 1.0e-12 { bounds_ok = false }
      Model | Log | Psd => ()
    }
    if p > max_p {
      max_p = p
      max_idx = i
    }
    if f > max_f {
      max_f = f
    }
  }
  let peak_match_err = (result.peak_power - max_p).abs() +
    (result.peak_frequency_hz - result.frequencies_hz[max_idx]).abs()
  checks.push({
    name: "normalization_bounds_and_argmax",
    passed: bounds_ok && peak_match_err <= 1.0e-10,
    measured: peak_match_err,
    tolerance: 1.0e-10,
    detail: "all power values satisfy normalization bounds and peak matches grid argmax",
  })

  // Independent recomputation of peak power and best-fit sinusoid
  let mut recomp_err = 1.0e9
  let mut fit_err = 1.0e9
  let mut sse_err = 1.0e9
  let mut recomp_detail = "recomputed Lomb-Scargle peak power agrees with claimed peak"
  match
    lomb_scargle_model(
      times_s,
      values,
      result.peak_frequency_hz,
      dy?,
      config=cfg,
    ) {
    Err(err) => recomp_detail = "recomputation failed: \{err.message()}"
    Ok(recomp_fit) => {
      recomp_err = (result.peak_power - recomp_fit.power).abs() /
        (recomp_fit.power.abs() + 1.0)
      fit_err = (result.best_fit.amplitude - recomp_fit.amplitude).abs() +
        (result.best_fit.cos_coeff - recomp_fit.cos_coeff).abs() +
        (result.best_fit.sin_coeff - recomp_fit.sin_coeff).abs() +
        (result.best_fit.offset - recomp_fit.offset).abs()
      // Independent SSE reduction check against raw data
      match validate_lomb_inputs(times_s, values, dy) {
        Err(err) => recomp_detail = "input validation failed: \{err.message()}"
        Ok((w, _, _)) => {
          let mut y_mean = 0.0
          for i = 0; i < times_s.length(); i = i + 1 {
            y_mean = y_mean + w[i] * values[i]
          }
          let pred = evaluate_sinusoid(result.best_fit, times_s)
          let mut sse0 = 0.0
          let mut sse1 = 0.0
          let base = if cfg.center_data || cfg.floating_mean {
            y_mean
          } else {
            0.0
          }
          for i = 0; i < times_s.length(); i = i + 1 {
            let d0 = values[i] - base
            let d1 = values[i] - pred[i]
            sse0 = sse0 + w[i] * d0 * d0
            sse1 = sse1 + w[i] * d1 * d1
          }
          let empirical_p_std = if sse0 > 1.0e-30 {
            (sse0 - sse1) / sse0
          } else {
            0.0
          }
          let claimed_p_std = match result.normalization {
            Standard => result.peak_power
            Model => result.peak_power / (1.0 + result.peak_power)
            Log => -@math.expm1(-result.peak_power)
            Psd => {
              let mut w_sum = 0.0
              match dy {
                None => w_sum = times_s.length().to_double()
                Some(sigmas) =>
                  for s in sigmas {
                    w_sum = w_sum + 1.0 / (s * s)
                  }
              }
              if w_sum * sse0 > 1.0e-30 {
                2.0 * result.peak_power / (w_sum * sse0)
              } else {
                0.0
              }
            }
          }
          sse_err = (empirical_p_std - claimed_p_std).abs()
        }
      }
    }
  }
  checks.push({
    name: "independent_peak_power_parity",
    passed: recomp_err <= 1.0e-10,
    measured: recomp_err,
    tolerance: 1.0e-10,
    detail: recomp_detail,
  })
  checks.push({
    name: "sinusoid_model_and_sse_reduction",
    passed: fit_err <= 1.0e-9 && sse_err <= 1.0e-9,
    measured: if fit_err > sse_err {
      fit_err
    } else {
      sse_err
    },
    tolerance: 1.0e-9,
    detail: "best-fit sinusoid coefficients and weighted SSE reduction match periodogram power",
  })

  // Independent Baluev FAP & threshold level consistency using recomputed time variance
  let mut fap_rel_err = 1.0e9
  let mut lvl01_err = 1.0e9
  let mut lvl001_err = 1.0e9
  let mut meta_err = 1.0e9
  let mut fap_detail = "Baluev analytical FAP, 1%/0.1% threshold levels, and time variance are mutually consistent"
  let has_mean_dof = cfg.floating_mean || cfg.center_data
  match validate_lomb_inputs(times_s, values, dy) {
    Err(err) => fap_detail = "input validation failed: \{err.message()}"
    Ok((_, _, true_t_var)) => {
      let tvar_rel = (result.time_variance_s2 - true_t_var).abs() /
        (true_t_var.abs() + 1.0e-30)
      let fmax_rel = (result.max_frequency_hz - max_f).abs() /
        (max_f.abs() + 1.0e-30)
      meta_err = if tvar_rel > fmax_rel { tvar_rel } else { fmax_rel }
      match
        false_alarm_probability(
          result.peak_power,
          max_f,
          times_s.length(),
          true_t_var,
          normalization=result.normalization,
          floating_mean=has_mean_dof,
        ) {
        Err(err) => fap_detail = "FAP recomputation failed: \{err.message()}"
        Ok(fap_recomp) => {
          fap_rel_err = if fap_recomp > 1.0e-300 {
            (result.peak_fap - fap_recomp).abs() / fap_recomp
          } else {
            result.peak_fap.abs()
          }
          match
            false_alarm_probability(
              result.fap_level_01,
              max_f,
              times_s.length(),
              true_t_var,
              normalization=result.normalization,
              floating_mean=has_mean_dof,
            ) {
            Err(err) =>
              fap_detail = "FAP 1% level verification failed: \{err.message()}"
            Ok(fap_at_01) => lvl01_err = (fap_at_01 - 0.01).abs()
          }
          match
            false_alarm_probability(
              result.fap_level_001,
              max_f,
              times_s.length(),
              true_t_var,
              normalization=result.normalization,
              floating_mean=has_mean_dof,
            ) {
            Err(err) =>
              fap_detail = "FAP 0.1% level verification failed: \{err.message()}"
            Ok(fap_at_001) => lvl001_err = (fap_at_001 - 0.001).abs()
          }
        }
      }
    }
  }
  let worst_fap = {
    let m1 = if fap_rel_err > meta_err { fap_rel_err } else { meta_err }
    let m2 = if lvl01_err > lvl001_err { lvl01_err } else { lvl001_err }
    if m1 > m2 {
      m1
    } else {
      m2
    }
  }
  checks.push({
    name: "baluev_fap_consistency",
    passed: fap_rel_err <= 1.0e-8 &&
    meta_err <= 1.0e-10 &&
    lvl01_err <= 1.0e-6 &&
    lvl001_err <= 1.0e-6 &&
    result.peak_fap >= 0.0 &&
    result.peak_fap <= 1.0,
    measured: worst_fap,
    tolerance: 1.0e-6,
    detail: fap_detail,
  })

  finalize_certificate("lomb_scargle", checks)
}

///|
/// Independent fail-closed mathematical audit of DPSS Slepian tapers:
/// verifies `||V^T V - I||_F`, concentration bounds `0 < lambda_k <= 1`,
/// Toeplitz sinc Rayleigh quotient parity, and Slepian tridiagonal eigen-residual.
pub fn audit_dpss(res : DpssResult) -> AuditCertificate {
  let checks : Array[AuditCheck] = []
  let shape_ok = res.k >= 1 &&
    res.n >= 2 &&
    res.tapers.length() == res.k &&
    res.ratios.length() == res.k &&
    res.tridiag_eigenvalues.length() == res.k
  checks.push({
    name: "dpss_dimensions",
    passed: shape_ok,
    measured: res.k.to_double(),
    tolerance: 1.0,
    detail: "taper count, ratio array, and tridiagonal eigenvalue lengths match",
  })
  if !shape_ok {
    return finalize_certificate("dpss", checks)
  }
  for t in res.tapers {
    if t.length() != res.n {
      checks.push({
        name: "taper_length",
        passed: false,
        measured: t.length().to_double(),
        tolerance: 0.0,
        detail: "taper length does not match declared n",
      })
      return finalize_certificate("dpss", checks)
    }
  }

  // Orthonormality ||V^T V - I||_F
  let mut frob2 = 0.0
  for i = 0; i < res.k; i = i + 1 {
    for j = 0; j < res.k; j = j + 1 {
      let mut dot = 0.0
      for idx = 0; idx < res.n; idx = idx + 1 {
        dot = dot + res.tapers[i][idx] * res.tapers[j][idx]
      }
      let target = if i == j { 1.0 } else { 0.0 }
      let diff = dot - target
      frob2 = frob2 + diff * diff
    }
  }
  let ortho_err = frob2.sqrt()
  checks.push({
    name: "taper_orthonormality_frobenius",
    passed: ortho_err <= 1.0e-10,
    measured: ortho_err,
    tolerance: 1.0e-10,
    detail: "Frobenius norm ||V^T V - I_K||_F <= 1e-10",
  })

  // Concentration bounds, monotonicity, and independent Toeplitz Rayleigh quotient
  let half_bw = res.nw / res.n.to_double()
  let mut ratio_ok = true
  let mut max_ratio_drift = 0.0
  for m = 0; m < res.k; m = m + 1 {
    let r = res.ratios[m]
    if r.is_nan() || r <= 0.0 || r > 1.0 + 1.0e-12 {
      ratio_ok = false
    }
    if m > 0 && r > res.ratios[m - 1] + 1.0e-10 {
      ratio_ok = false
    }
    let recomp = dpss_concentration_ratio(res.tapers[m], half_bw)
    let drift = (r - recomp).abs()
    if drift > max_ratio_drift {
      max_ratio_drift = drift
    }
  }
  checks.push({
    name: "concentration_bounds_and_rayleigh_parity",
    passed: ratio_ok && max_ratio_drift <= 1.0e-10,
    measured: max_ratio_drift,
    tolerance: 1.0e-10,
    detail: "0 < lambda_k <= 1, monotonically ordered, matching Toeplitz sinc Rayleigh quotient",
  })

  // Slepian commuting tridiagonal eigen-residual ||T v_m - mu_m v_m||_2 / ||T||_inf
  let cos_2pi_w = @math.cos(two_pi * half_bw)
  let center = 0.5 * (res.n - 1).to_double()
  let diag : Array[Double] = Array::makei(res.n, fn(i) {
    let d = center - i.to_double()
    d * d * cos_2pi_w
  })
  let off : Array[Double] = Array::makei(res.n - 1, fn(i) {
    0.5 * (i + 1).to_double() * (res.n - 1 - i).to_double()
  })
  let mut t_inf = 1.0
  for i = 0; i < res.n; i = i + 1 {
    let row_sum = diag[i].abs() +
      (if i > 0 { off[i - 1].abs() } else { 0.0 }) +
      (if i + 1 < res.n { off[i].abs() } else { 0.0 })
    if row_sum > t_inf {
      t_inf = row_sum
    }
  }
  let mut max_rel_res = 0.0
  for m = 0; m < res.k; m = m + 1 {
    let v = res.tapers[m]
    let mu = res.tridiag_eigenvalues[m]
    let mut r2 = 0.0
    for i = 0; i < res.n; i = i + 1 {
      let mut tv = diag[i] * v[i]
      if i > 0 {
        tv = tv + off[i - 1] * v[i - 1]
      }
      if i + 1 < res.n {
        tv = tv + off[i] * v[i + 1]
      }
      let diff = tv - mu * v[i]
      r2 = r2 + diff * diff
    }
    let rel = r2.sqrt() / t_inf
    if rel > max_rel_res {
      max_rel_res = rel
    }
  }
  checks.push({
    name: "slepian_tridiagonal_eigen_residual",
    passed: max_rel_res <= 1.0e-9,
    measured: max_rel_res,
    tolerance: 1.0e-9,
    detail: "relative residual ||T v_k - mu_k v_k||_2 / ||T||_inf <= 1e-9",
  })

  finalize_certificate("dpss", checks)
}

///|
/// Independent fail-closed mathematical audit of a `MultitaperResult`:
/// verifies non-negativity, effective DOF bounds, Parseval tapered energy conservation,
/// and independent PSD parity across frequency bins.
pub fn audit_multitaper(
  values : Array[Double],
  result : MultitaperResult,
  demean~ : Bool = true,
) -> AuditCertificate {
  let checks : Array[AuditCheck] = []
  let n_bins = result.frequencies_hz.length()
  let shape_ok = n_bins > 0 &&
    n_bins == result.psd.length() &&
    n_bins == result.dof.length() &&
    result.taper_ratios.length() == result.k &&
    result.k >= 1
  checks.push({
    name: "multitaper_shape_and_coverage",
    passed: shape_ok,
    measured: n_bins.to_double(),
    tolerance: 1.0,
    detail: "frequency, PSD, DOF, and taper ratio arrays are non-empty and aligned",
  })
  if !shape_ok {
    return finalize_certificate("multitaper", checks)
  }

  let mut nonneg_ok = true
  let mut dof_ok = true
  let max_dof = 2.0 * result.k.to_double() + 1.0e-6
  for i = 0; i < n_bins; i = i + 1 {
    let p = result.psd[i]
    let d = result.dof[i]
    if p.is_nan() || p.is_inf() || p < 0.0 {
      nonneg_ok = false
    }
    if d.is_nan() || d.is_inf() || d < 2.0 - 1.0e-6 || d > max_dof {
      dof_ok = false
    }
  }
  checks.push({
    name: "psd_nonnegative_and_dof_bounds",
    passed: nonneg_ok && dof_ok,
    measured: if nonneg_ok && dof_ok {
      0.0
    } else {
      1.0
    },
    tolerance: 0.0,
    detail: "all PSD bins >= 0 and effective DOF in [2, 2K]",
  })

  // Independent DPSS + Parseval tapered energy conservation check
  let mut parseval_rel_err = 1.0e9
  let mut psd_max_rel_err = 1.0e9
  let mut mtm_detail = "frequency-domain eigenspectra mean power equals time-domain tapered energy"
  let mut psd_detail = "claimed multitaper PSD matches independent recomputation across all bins"
  match dpss(values.length(), result.nw, k=result.k) {
    Err(err) => mtm_detail = "DPSS recomputation failed: \{err.message()}"
    Ok(dpss_res) => {
      let x = demean_copy(values, demean)
      let mut time_energy = 0.0
      for m = 0; m < dpss_res.k; m = m + 1 {
        let t = dpss_res.tapers[m]
        for i = 0; i < x.length(); i = i + 1 {
          let tx = t[i] * x[i]
          time_energy = time_energy + tx * tx
        }
      }
      time_energy = time_energy / dpss_res.k.to_double()
      parseval_rel_err = (result.eigenspectra_mean_power - time_energy).abs() /
        (time_energy + 1.0e-30)
      // Re-run multitaper_psd independently to verify PSD values are untampered
      match
        multitaper_psd(
          values,
          result.sample_rate_hz,
          nw=result.nw,
          k=result.k,
          nfft=result.nfft,
          weighting=result.weighting,
          demean~,
        ) {
        Err(err) =>
          psd_detail = "multitaper recomputation failed: \{err.message()}"
        Ok(recomp) => {
          let mut max_rel = 0.0
          for i = 0; i < n_bins; i = i + 1 {
            let rel = (result.psd[i] - recomp.psd[i]).abs() /
              (recomp.psd[i].abs() + 1.0e-30)
            if rel > max_rel {
              max_rel = rel
            }
          }
          psd_max_rel_err = max_rel
        }
      }
    }
  }
  checks.push({
    name: "parseval_tapered_energy_conservation",
    passed: parseval_rel_err <= 1.0e-10,
    measured: parseval_rel_err,
    tolerance: 1.0e-10,
    detail: mtm_detail,
  })
  checks.push({
    name: "independent_psd_parity",
    passed: psd_max_rel_err <= 1.0e-9,
    measured: psd_max_rel_err,
    tolerance: 1.0e-9,
    detail: psd_detail,
  })

  finalize_certificate("multitaper", checks)
}

///|
/// Independent fail-closed mathematical audit of a parametric `ArModel` (and optional `ArPsdResult`):
/// verifies Burg/YW reflection stability `|k_m| < 1`, Levinson consistency, characteristic
/// polynomial pole residuals `|P(z_k)|`, prediction-error variance, and analytical PSD parity.
pub fn audit_ar(
  values : Array[Double],
  model : ArModel,
  psd_result? : ArPsdResult,
  demean~ : Bool = true,
) -> AuditCertificate {
  let checks : Array[AuditCheck] = []
  let shape_ok = model.order >= 1 &&
    model.ar_coeffs.length() == model.order &&
    model.poles.length() == model.order &&
    model.variance > 0.0 &&
    !model.variance.is_nan() &&
    !model.variance.is_inf() &&
    model.sample_count == values.length()
  checks.push({
    name: "ar_model_structure",
    passed: shape_ok,
    measured: model.order.to_double(),
    tolerance: 1.0,
    detail: "order, coefficients, poles, and positive variance are well-formed",
  })
  if !shape_ok {
    return finalize_certificate("ar_spectral", checks)
  }

  // Check pole polynomial residuals and stability flag consistency
  let mut max_poly_res = 0.0
  let mut max_rad = 0.0
  for p in model.poles {
    let (pv, _) = eval_monic_poly_deriv(model.ar_coeffs, p)
    let r = pv.abs()
    if r > max_poly_res {
      max_poly_res = r
    }
    let rad = p.abs()
    if rad > max_rad {
      max_rad = rad
    }
  }
  let rad_err = (model.max_pole_radius - max_rad).abs()
  let expected_stable = max_rad < 1.0 - 1.0e-12
  let stability_consistent = model.is_stable == expected_stable &&
    rad_err <= 1.0e-10
  checks.push({
    name: "characteristic_pole_residuals",
    passed: max_poly_res <= 1.0e-9 && stability_consistent,
    measured: max_poly_res,
    tolerance: 1.0e-9,
    detail: "every pole satisfies |P(z_k)| <= 1e-9 and max_pole_radius/is_stable are exact",
  })

  // Check reflection coefficient stability & Levinson reconstruction for Burg / Yule-Walker
  match model.estimator {
    Burg | YuleWalker => {
      let mut max_k = 0.0
      let mut refl_ok = model.reflection_coeffs.length() == model.order
      if refl_ok {
        for km in model.reflection_coeffs {
          if km.is_nan() || km.is_inf() || km.abs() >= 1.0 {
            refl_ok = false
          }
          if km.abs() > max_k {
            max_k = km.abs()
          }
        }
      }
      // Forward Levinson reconstruction from reflection_coeffs -> ar_coeffs
      let mut lev_err = 1.0e9
      if refl_ok {
        let rec = Array::make(model.order, 0.0)
        for m = 1; m <= model.order; m = m + 1 {
          let km = model.reflection_coeffs[m - 1]
          let prev = rec.copy()
          rec[m - 1] = km
          for j = 0; j < m - 1; j = j + 1 {
            rec[j] = prev[j] + km * prev[m - 2 - j]
          }
        }
        let mut diff_max = 0.0
        for i = 0; i < model.order; i = i + 1 {
          let d = (rec[i] - model.ar_coeffs[i]).abs()
          if d > diff_max {
            diff_max = d
          }
        }
        lev_err = diff_max
      }
      checks.push({
        name: "reflection_stability_and_levinson",
        passed: refl_ok && model.is_stable && lev_err <= 1.0e-10,
        measured: max_k,
        tolerance: 1.0,
        detail: "all reflection coefficients satisfy |k_m| < 1 and reconstruct ar_coeffs",
      })
    }
    ModifiedCovariance => {
      // Independent forward-backward prediction error variance check
      let x = demean_copy(values, demean)
      let p = model.order
      let n = x.length()
      let mut err_sq = 0.0
      for i = p; i < n; i = i + 1 {
        let mut ef = x[i]
        let mut eb = x[i - p]
        for j = 0; j < p; j = j + 1 {
          ef = ef + model.ar_coeffs[j] * x[i - 1 - j]
          eb = eb + model.ar_coeffs[j] * x[i - p + 1 + j]
        }
        err_sq = err_sq + ef * ef + eb * eb
      }
      let emp_var = err_sq / (2.0 * (n - p).to_double())
      let var_rel = (emp_var - model.variance).abs() / (emp_var + 1.0e-30)
      checks.push({
        name: "modcov_fb_error_variance",
        passed: var_rel <= 1.0e-10,
        measured: var_rel,
        tolerance: 1.0e-10,
        detail: "empirical forward-backward residual variance matches model.variance",
      })
    }
  }

  // Independent model refit parity against raw signal
  let mut refit_err = 1.0e9
  let mut refit_detail = "AR coefficients and innovation variance match independent fit on raw signal"
  match
    ar_fit(
      values,
      model.order,
      estimator=model.estimator,
      sample_rate_hz=model.sample_rate_hz,
      demean~,
    ) {
    Err(err) => refit_detail = "independent AR refit failed: \{err.message()}"
    Ok(recomp) => {
      let mut max_d = (model.variance - recomp.variance).abs() /
        (recomp.variance.abs() + 1.0e-30)
      for i = 0; i < model.order; i = i + 1 {
        let d = (model.ar_coeffs[i] - recomp.ar_coeffs[i]).abs()
        if d > max_d {
          max_d = d
        }
      }
      refit_err = max_d
    }
  }
  checks.push({
    name: "independent_ar_fit_parity",
    passed: refit_err <= 1.0e-10,
    measured: refit_err,
    tolerance: 1.0e-10,
    detail: refit_detail,
  })

  // Optional analytical PSD check
  match psd_result {
    None => ()
    Some(pr) => {
      let mut psd_err = 0.0
      let mut psd_ok = pr.frequencies_hz.length() > 0 &&
        pr.frequencies_hz.length() == pr.psd.length()
      let mut ar_psd_detail = "evaluated AR PSD matches exact analytical transfer formula at every frequency"
      if psd_ok {
        for i = 0; i < pr.frequencies_hz.length(); i = i + 1 {
          match ar_psd_at(model, pr.frequencies_hz[i], one_sided=true) {
            Err(err) => {
              psd_ok = false
              ar_psd_detail = "analytical AR PSD failed: \{err.message()}"
            }
            Ok(v) => {
              let rel = (pr.psd[i] - v).abs() / (v.abs() + 1.0e-30)
              if rel > psd_err {
                psd_err = rel
              }
            }
          }
        }
      }
      checks.push({
        name: "analytical_ar_psd_parity",
        passed: psd_ok && psd_err <= 1.0e-10,
        measured: psd_err,
        tolerance: 1.0e-10,
        detail: ar_psd_detail,
      })
    }
  }

  finalize_certificate("ar_spectral", checks)
}

///|
/// Independent fail-closed mathematical audit for subspace & Prony estimators
/// (`MusicResult`, `EspritResult`, `PronyResult`). Fails closed if no result is supplied.
pub fn audit_subspace(
  values : Array[Double],
  music? : MusicResult,
  esprit? : EspritResult,
  prony? : PronyResult,
  demean~ : Bool = false,
) -> AuditCertificate {
  let checks : Array[AuditCheck] = []
  let x = demean_copy(values, demean)

  match music {
    None => ()
    Some(mres) => {
      let m = mres.subspace_dim
      let (rfb, _) = build_fb_covariance(x, m)
      let mut trace_rfb = 0.0
      for i = 0; i < m; i = i + 1 {
        trace_rfb = trace_rfb + rfb[i][i]
      }
      let mut sum_eig = 0.0
      let mut desc_ok = mres.eigenvalues.length() == m
      for i = 0; i < mres.eigenvalues.length(); i = i + 1 {
        sum_eig = sum_eig + mres.eigenvalues[i]
        if mres.eigenvalues[i] < -1.0e-9 {
          desc_ok = false
        }
        if i > 0 && mres.eigenvalues[i] > mres.eigenvalues[i - 1] + 1.0e-10 {
          desc_ok = false
        }
      }
      let trace_rel = (trace_rfb - sum_eig).abs() / (trace_rfb.abs() + 1.0e-30)
      checks.push({
        name: "music_covariance_trace_and_spectrum",
        passed: desc_ok && trace_rel <= 1.0e-9,
        measured: trace_rel,
        tolerance: 1.0e-9,
        detail: "sum of covariance eigenvalues equals trace(R_fb) and eigenvalues are descending PSD",
      })
      let mut peaks_ok = mres.peak_frequencies_hz.length() > 0 &&
        mres.frequencies_hz.length() == mres.pseudospectrum.length()
      for f in mres.peak_frequencies_hz {
        if f.is_nan() || f <= 0.0 || f >= 0.5 * mres.sample_rate_hz {
          peaks_ok = false
        }
      }
      // Verify pseudospectrum peak integrity by independent recomputation
      let mut music_parity_err = 1.0e9
      let mut music_detail = "MUSIC peak frequencies lie in (0, fs/2) and match independent subspace projection"
      let nfft_est = (mres.frequencies_hz.length() - 1) * 2
      if peaks_ok && nfft_est >= 32 {
        match
          music_spectrum(
            values,
            mres.sample_rate_hz,
            mres.signal_dim,
            subspace_dim=mres.subspace_dim,
            nfft=nfft_est,
            demean~,
          ) {
          Err(err) =>
            music_detail = "MUSIC recomputation failed: \{err.message()}"
          Ok(recomp) =>
            if recomp.peak_frequencies_hz.length() ==
              mres.peak_frequencies_hz.length() {
              let mut max_df = 0.0
              for i = 0; i < recomp.peak_frequencies_hz.length(); i = i + 1 {
                let d = (recomp.peak_frequencies_hz[i] -
                mres.peak_frequencies_hz[i]).abs()
                if d > max_df {
                  max_df = d
                }
              }
              music_parity_err = max_df
            }
        }
      }
      checks.push({
        name: "music_peak_frequency_parity",
        passed: peaks_ok && music_parity_err <= 1.0e-9,
        measured: music_parity_err,
        tolerance: 1.0e-9,
        detail: music_detail,
      })
    }
  }

  match esprit {
    None => ()
    Some(eres) => {
      // Re-derive frequencies directly from rotational invariance eigenvalues
      let derived : Array[Double] = []
      for ev in eres.eigenvalues {
        if ev.im > 1.0e-9 {
          let ang = ev.arg()
          if ang > 0.0 && ang < pi {
            derived.push(ang * eres.sample_rate_hz / two_pi)
          }
        }
      }
      for i = 0; i < derived.length(); i = i + 1 {
        for j = i + 1; j < derived.length(); j = j + 1 {
          if derived[j] < derived[i] {
            let tmp = derived[i]
            derived[i] = derived[j]
            derived[j] = tmp
          }
        }
      }
      let mut freq_err = 1.0e9
      if derived.length() == eres.frequencies_hz.length() &&
        derived.length() > 0 {
        let mut max_d = 0.0
        for i = 0; i < derived.length(); i = i + 1 {
          let d = (derived[i] - eres.frequencies_hz[i]).abs()
          if d > max_d {
            max_d = d
          }
        }
        freq_err = max_d
      }
      // Independent TLS-ESPRIT recomputation check
      let mut esprit_parity = 1.0e9
      let mut esprit_detail = "ESPRIT frequencies match rotational eigenvalues and independent subspace estimate"
      match
        esprit_frequencies(
          values,
          eres.sample_rate_hz,
          eres.signal_dim,
          subspace_dim=eres.subspace_dim,
          demean~,
        ) {
        Err(err) =>
          esprit_detail = "ESPRIT recomputation failed: \{err.message()}"
        Ok(recomp) =>
          if recomp.frequencies_hz.length() == eres.frequencies_hz.length() {
            let mut max_d = 0.0
            for i = 0; i < recomp.frequencies_hz.length(); i = i + 1 {
              let d = (recomp.frequencies_hz[i] - eres.frequencies_hz[i]).abs()
              if d > max_d {
                max_d = d
              }
            }
            esprit_parity = max_d
          }
      }
      let worst = if freq_err > esprit_parity {
        freq_err
      } else {
        esprit_parity
      }
      checks.push({
        name: "esprit_eigenvalue_and_frequency_parity",
        passed: worst <= 1.0e-9,
        measured: worst,
        tolerance: 1.0e-9,
        detail: esprit_detail,
      })
    }
  }

  match prony {
    None => ()
    Some(pres) => {
      // Check every mode pole satisfies P(z_k) = 0
      let mut max_pole_res = 0.0
      let poles_nonempty = pres.modes.length() > 0 &&
        pres.ar_coeffs.length() == pres.order &&
        pres.reconstructed.length() == values.length()
      for mode in pres.modes {
        let (pv, _) = eval_monic_poly_deriv(pres.ar_coeffs, mode.pole)
        if pv.abs() > max_pole_res {
          max_pole_res = pv.abs()
        }
      }
      checks.push({
        name: "prony_characteristic_pole_roots",
        passed: poles_nonempty && max_pole_res <= 1.0e-9,
        measured: max_pole_res,
        tolerance: 1.0e-9,
        detail: "all Prony damped-mode poles satisfy characteristic polynomial |P(z_k)| <= 1e-9",
      })

      // Independently reconstruct time-domain signal from physical Prony modes
      let mut err2 = 0.0
      let mut sig2 = 0.0
      let mut rec_diff = 0.0
      for i = 0; i < values.length(); i = i + 1 {
        let t = i.to_double() / pres.sample_rate_hz
        let mut y_hat = 0.0
        for mode in pres.modes {
          let env = @math.exp(mode.damping_per_s * t)
          if mode.is_real_mode {
            let sign = if mode.pole.re < 0.0 && i % 2 == 1 { -1.0 } else { 1.0 }
            y_hat = y_hat + mode.amplitude * env * sign
          } else {
            y_hat = y_hat +
              mode.amplitude *
              env *
              @math.cos(two_pi * mode.frequency_hz * t + mode.phase_rad)
          }
        }
        if i < pres.reconstructed.length() {
          let d_rec = (y_hat - pres.reconstructed[i]).abs()
          if d_rec > rec_diff {
            rec_diff = d_rec
          }
        }
        let d_val = values[i] - y_hat
        err2 = err2 + d_val * d_val
        sig2 = sig2 + values[i] * values[i]
      }
      let indep_rel = if sig2 > 1.0e-30 {
        (err2 / sig2).sqrt()
      } else {
        err2.sqrt()
      }
      let res_mismatch = (indep_rel - pres.relative_residual).abs()
      checks.push({
        name: "prony_reconstruction_and_residual_parity",
        passed: poles_nonempty && res_mismatch <= 1.0e-8 && rec_diff <= 1.0e-7,
        measured: if res_mismatch > rec_diff {
          res_mismatch
        } else {
          rec_diff
        },
        tolerance: 1.0e-7,
        detail: "independent damped-sinusoid synthesis matches reconstructed waveform and residual",
      })
    }
  }

  finalize_certificate("subspace", checks)
}
