///|
fn esc_html(s : String) -> String {
  let buf = StringBuilder()
  for ch in s {
    match ch {
      '&' => buf.write_string("&amp;")
      '<' => buf.write_string("&lt;")
      '>' => buf.write_string("&gt;")
      '"' => buf.write_string("&quot;")
      '\'' => buf.write_string("&#39;")
      other => buf.write_char(other)
    }
  }
  buf.to_string()
}

///|
fn esc(s : String) -> String {
  let buf = StringBuilder()
  buf.write_char('"')
  for ch in s {
    match ch {
      '"' => buf.write_string("\\\"")
      '\\' => buf.write_string("\\\\")
      '\n' => buf.write_string("\\n")
      '\r' => buf.write_string("\\r")
      '\t' => buf.write_string("\\t")
      other => buf.write_char(other)
    }
  }
  buf.write_char('"')
  buf.to_string()
}

///|
fn ok_json(payload : String) -> String {
  "{\"ok\":true,\"code\":0,\"data\":\{payload}}"
}

///|
fn ok_text(payload : String) -> String {
  "{\"ok\":true,\"code\":0,\"text\":\{esc(payload)}}"
}

///|
fn err_json(code : Int32, msg : String) -> String {
  "{\"ok\":false,\"code\":\{code},\"error\":\{esc(msg)}}"
}

///|
fn parse_norm(name : String) -> Result[@spectrum.LombNormalization, String] {
  match name {
    "standard" => Ok(@spectrum.Standard)
    "model" => Ok(@spectrum.Model)
    "log" => Ok(@spectrum.Log)
    "psd" => Ok(@spectrum.Psd)
    other =>
      Err("unsupported normalization '\{other}' (use standard|model|log|psd)")
  }
}

///|
fn parse_weighting(
  name : String,
) -> Result[@spectrum.MultitaperWeighting, String] {
  match name {
    "adaptive" => Ok(@spectrum.Adaptive)
    "eigen" => Ok(@spectrum.Eigen)
    "uniform" => Ok(@spectrum.Uniform)
    other =>
      Err("unsupported weighting '\{other}' (use adaptive|eigen|uniform)")
  }
}

///|
fn parse_ar_method(name : String) -> Result[@spectrum.ArMethod, String] {
  match name {
    "burg" => Ok(@spectrum.Burg)
    "yule-walker" => Ok(@spectrum.YuleWalker)
    "modcov" => Ok(@spectrum.ModifiedCovariance)
    other =>
      Err("unsupported AR estimator '\{other}' (use burg|yule-walker|modcov)")
  }
}

///|
fn parse_criterion(name : String) -> Result[@spectrum.ArOrderCriterion, String] {
  match name {
    "aic" => Ok(@spectrum.Aic)
    "aicc" => Ok(@spectrum.Aicc)
    "bic" => Ok(@spectrum.Bic)
    "fpe" => Ok(@spectrum.Fpe)
    other => Err("unsupported AR criterion '\{other}' (use aic|aicc|bic|fpe)")
  }
}

///|
fn require_sample_rate(
  ds : @spectrum.SignalDataset,
  op : String,
) -> Result[Double, String] {
  if !ds.is_uniform {
    return Err("\{op} requires uniformly sampled input timestamps")
  }
  match ds.sample_rate_hz {
    Some(fs) => Ok(fs)
    None =>
      Err("\{op} requires a valid sample rate (# FS: or uniform timestamps)")
  }
}

///|
/// Run Lomb-Scargle periodogram directly on raw input bytes.
#export_name("cli_lomb_bytes")
pub fn cli_lomb_bytes(
  raw : Bytes,
  norm_name : String,
  floating_mean : Bool,
  samples_per_peak : Double,
  nyquist_factor : Double,
  fmin : Double,
  fmax : Double,
) -> String {
  let ds = match @spectrum.parse_signal_bytes(raw) {
    Err(e) => return err_json(2, e.message())
    Ok(d) => d
  }
  let normalization = match parse_norm(norm_name) {
    Err(msg) => return err_json(2, msg)
    Ok(n) => n
  }
  let min_opt : Double? = if fmin > 0.0 { Some(fmin) } else { None }
  let max_opt : Double? = if fmax > 0.0 { Some(fmax) } else { None }
  let freqs = match
    @spectrum.autofrequency(
      ds.times_s,
      samples_per_peak~,
      nyquist_factor~,
      minimum_frequency?=min_opt,
      maximum_frequency?=max_opt,
    ) {
    Err(e) => return err_json(2, e.message())
    Ok(f) => f
  }
  let cfg : @spectrum.LombConfig = {
    floating_mean,
    center_data: true,
    normalization,
  }
  match
    @spectrum.lomb_scargle(
      ds.times_s,
      ds.values,
      frequencies_hz=freqs,
      dy?=ds.uncertainties,
      config=cfg,
    ) {
    Err(e) => err_json(2, e.message())
    Ok(res) => ok_json(@spectrum.lomb_result_to_json(res))
  }
}

///|
/// Generate DPSS Slepian tapers and concentration ratios.
#export_name("cli_dpss")
pub fn cli_dpss(n : Int32, nw : Double, k : Int32) -> String {
  let k_opt : Int32? = if k > 0 { Some(k) } else { None }
  match @spectrum.dpss(n, nw, k?=k_opt) {
    Err(e) => err_json(2, e.message())
    Ok(res) => ok_json(@spectrum.dpss_result_to_json(res))
  }
}

///|
/// Run Thomson Multitaper PSD (and optional Harmonic F-test) on raw input bytes.
#export_name("cli_multitaper_bytes")
pub fn cli_multitaper_bytes(
  raw : Bytes,
  nw : Double,
  k : Int32,
  nfft : Int32,
  weighting_name : String,
  run_ftest : Bool,
) -> String {
  let ds = match @spectrum.parse_signal_bytes(raw) {
    Err(e) => return err_json(2, e.message())
    Ok(d) => d
  }
  let fs = match require_sample_rate(ds, "multitaper") {
    Err(msg) => return err_json(2, msg)
    Ok(v) => v
  }
  let weighting = match parse_weighting(weighting_name) {
    Err(msg) => return err_json(2, msg)
    Ok(w) => w
  }
  let k_opt : Int32? = if k > 0 { Some(k) } else { None }
  let nfft_opt : Int32? = if nfft > 0 { Some(nfft) } else { None }
  let mtm = match
    @spectrum.multitaper_psd(
      ds.values,
      fs,
      nw~,
      k?=k_opt,
      nfft?=nfft_opt,
      weighting~,
    ) {
    Err(e) => return err_json(2, e.message())
    Ok(r) => r
  }
  if !run_ftest {
    return ok_json(@spectrum.multitaper_result_to_json(mtm))
  }
  match @spectrum.thomson_f_test(ds.values, fs, nw~, k?=k_opt, nfft?=nfft_opt) {
    Err(e) => err_json(2, e.message())
    Ok(ft) =>
      ok_json(
        "{\"schema\":\"miemie1231.spectrum.multitaper_ftest.v1\",\"multitaper\":\{@spectrum.multitaper_result_to_json(mtm)},\"f_test\":\{@spectrum.harmonic_ftest_to_json(ft)}}",
      )
  }
}

///|
/// Run Burg, Yule-Walker, or Modified Covariance AR spectral estimation on raw bytes.
#export_name("cli_ar_bytes")
pub fn cli_ar_bytes(
  raw : Bytes,
  estimator_name : String,
  order : Int32,
  auto_criterion : String,
  max_order : Int32,
  nfft : Int32,
) -> String {
  let ds = match @spectrum.parse_signal_bytes(raw) {
    Err(e) => return err_json(2, e.message())
    Ok(d) => d
  }
  let fs = match require_sample_rate(ds, estimator_name) {
    Err(msg) => return err_json(2, msg)
    Ok(v) => v
  }
  let estimator = match parse_ar_method(estimator_name) {
    Err(msg) => return err_json(2, msg)
    Ok(m) => m
  }
  let fft_len = if nfft > 0 { nfft } else { 512 }
  if auto_criterion.length() > 0 {
    let criterion = match parse_criterion(auto_criterion) {
      Err(msg) => return err_json(2, msg)
      Ok(c) => c
    }
    let m_ord = if max_order > 0 { max_order } else { 12 }
    let sel = match
      @spectrum.select_ar_order(
        ds.values,
        m_ord,
        estimator~,
        criterion~,
        sample_rate_hz=fs,
      ) {
      Err(e) => return err_json(2, e.message())
      Ok(s) => s
    }
    let psd_res = match @spectrum.ar_psd(sel.best_model, nfft=fft_len) {
      Err(e) => return err_json(2, e.message())
      Ok(p) => p
    }
    return ok_json(
      "{\"schema\":\"miemie1231.spectrum.ar_auto.v1\",\"selection\":\{@spectrum.ar_order_selection_to_json(sel)},\"model\":\{@spectrum.ar_result_to_json(sel.best_model, psd_res~)}}",
    )
  }
  let p = if order > 0 { order } else { 4 }
  let model = match
    @spectrum.ar_fit(ds.values, p, estimator~, sample_rate_hz=fs) {
    Err(e) => return err_json(2, e.message())
    Ok(m) => m
  }
  let psd_res = match @spectrum.ar_psd(model, nfft=fft_len) {
    Err(e) => return err_json(2, e.message())
    Ok(pr) => pr
  }
  ok_json(@spectrum.ar_result_to_json(model, psd_res~))
}

///|
/// Run MUSIC super-resolution pseudospectrum on raw input bytes.
#export_name("cli_music_bytes")
pub fn cli_music_bytes(
  raw : Bytes,
  signal_dim : Int32,
  subspace_dim : Int32,
  nfft : Int32,
) -> String {
  let ds = match @spectrum.parse_signal_bytes(raw) {
    Err(e) => return err_json(2, e.message())
    Ok(d) => d
  }
  let fs = match require_sample_rate(ds, "music") {
    Err(msg) => return err_json(2, msg)
    Ok(v) => v
  }
  let sub_opt : Int32? = if subspace_dim > 0 {
    Some(subspace_dim)
  } else {
    None
  }
  let s_dim = if signal_dim > 0 {
    signal_dim
  } else {
    match @spectrum.estimate_subspace_order(ds.values, subspace_dim?=sub_opt) {
      Err(e) => return err_json(2, e.message())
      Ok(ord) => if ord.mdl_signal_dim >= 2 { ord.mdl_signal_dim } else { 2 }
    }
  }
  let fft_len = if nfft > 0 { nfft } else { 2048 }
  match
    @spectrum.music_spectrum(
      ds.values,
      fs,
      s_dim,
      subspace_dim?=sub_opt,
      nfft=fft_len,
    ) {
    Err(e) => err_json(2, e.message())
    Ok(res) => ok_json(@spectrum.music_result_to_json(res))
  }
}

///|
/// Run TLS-ESPRIT gridless super-resolution frequency estimation on raw bytes.
#export_name("cli_esprit_bytes")
pub fn cli_esprit_bytes(
  raw : Bytes,
  signal_dim : Int32,
  subspace_dim : Int32,
) -> String {
  let ds = match @spectrum.parse_signal_bytes(raw) {
    Err(e) => return err_json(2, e.message())
    Ok(d) => d
  }
  let fs = match require_sample_rate(ds, "esprit") {
    Err(msg) => return err_json(2, msg)
    Ok(v) => v
  }
  let sub_opt : Int32? = if subspace_dim > 0 {
    Some(subspace_dim)
  } else {
    None
  }
  let s_dim = if signal_dim > 0 {
    signal_dim
  } else {
    match @spectrum.estimate_subspace_order(ds.values, subspace_dim?=sub_opt) {
      Err(e) => return err_json(2, e.message())
      Ok(ord) => if ord.mdl_signal_dim >= 2 { ord.mdl_signal_dim } else { 2 }
    }
  }
  match
    @spectrum.esprit_frequencies(ds.values, fs, s_dim, subspace_dim?=sub_opt) {
    Err(e) => err_json(2, e.message())
    Ok(res) => ok_json(@spectrum.esprit_result_to_json(res))
  }
}

///|
/// Run Prony damped-exponential decomposition on raw input bytes.
#export_name("cli_prony_bytes")
pub fn cli_prony_bytes(raw : Bytes, order : Int32) -> String {
  let ds = match @spectrum.parse_signal_bytes(raw) {
    Err(e) => return err_json(2, e.message())
    Ok(d) => d
  }
  let fs = match require_sample_rate(ds, "prony") {
    Err(msg) => return err_json(2, msg)
    Ok(v) => v
  }
  let p = if order > 0 { order } else { 4 }
  match @spectrum.prony_decompose(ds.values, p, sample_rate_hz=fs) {
    Err(e) => err_json(2, e.message())
    Ok(res) => ok_json(@spectrum.prony_result_to_json(res))
  }
}

///|
/// Run independent fail-closed mathematical audit on raw input bytes.
/// Returns exit code 0 when certified, code 3 when certification fails, code 2 on invalid input.
#export_name("cli_audit_bytes")
pub fn cli_audit_bytes(
  raw : Bytes,
  mode : String,
  order : Int32,
  nw : Double,
  k : Int32,
  signal_dim : Int32,
) -> String {
  let ds = match @spectrum.parse_signal_bytes(raw) {
    Err(e) => return err_json(2, e.message())
    Ok(d) => d
  }
  let resolved_mode = if mode == "auto" {
    if ds.is_uniform {
      "multitaper"
    } else {
      "lomb"
    }
  } else {
    mode
  }
  let cert : @spectrum.AuditCertificate = match resolved_mode {
    "lomb" => {
      let res = match
        @spectrum.lomb_scargle(ds.times_s, ds.values, dy?=ds.uncertainties) {
        Err(e) => return err_json(2, e.message())
        Ok(r) => r
      }
      @spectrum.audit_lomb(ds.times_s, ds.values, res, dy?=ds.uncertainties)
    }
    "multitaper" => {
      let fs = match require_sample_rate(ds, "audit multitaper") {
        Err(msg) => return err_json(2, msg)
        Ok(v) => v
      }
      let k_opt : Int32? = if k > 0 { Some(k) } else { None }
      let res = match @spectrum.multitaper_psd(ds.values, fs, nw~, k?=k_opt) {
        Err(e) => return err_json(2, e.message())
        Ok(r) => r
      }
      @spectrum.audit_multitaper(ds.values, res)
    }
    "burg" | "yule-walker" | "modcov" => {
      let fs = match require_sample_rate(ds, "audit " + resolved_mode) {
        Err(msg) => return err_json(2, msg)
        Ok(v) => v
      }
      let est = match parse_ar_method(resolved_mode) {
        Err(msg) => return err_json(2, msg)
        Ok(m) => m
      }
      let p = if order > 0 { order } else { 4 }
      let model = match
        @spectrum.ar_fit(ds.values, p, estimator=est, sample_rate_hz=fs) {
        Err(e) => return err_json(2, e.message())
        Ok(m) => m
      }
      let psd_res = match @spectrum.ar_psd(model, nfft=256) {
        Err(e) => return err_json(2, e.message())
        Ok(pr) => pr
      }
      @spectrum.audit_ar(ds.values, model, psd_result=psd_res)
    }
    "music" | "esprit" => {
      let fs = match require_sample_rate(ds, "audit " + resolved_mode) {
        Err(msg) => return err_json(2, msg)
        Ok(v) => v
      }
      let s_dim = if signal_dim > 0 { signal_dim } else { 4 }
      let mres = match @spectrum.music_spectrum(ds.values, fs, s_dim) {
        Err(e) => return err_json(2, e.message())
        Ok(r) => r
      }
      let eres = match @spectrum.esprit_frequencies(ds.values, fs, s_dim) {
        Err(e) => return err_json(2, e.message())
        Ok(r) => r
      }
      @spectrum.audit_subspace(ds.values, music=mres, esprit=eres)
    }
    "prony" => {
      let fs = match require_sample_rate(ds, "audit prony") {
        Err(msg) => return err_json(2, msg)
        Ok(v) => v
      }
      let p = if order > 0 { order } else { 4 }
      let pres = match
        @spectrum.prony_decompose(ds.values, p, sample_rate_hz=fs) {
        Err(e) => return err_json(2, e.message())
        Ok(r) => r
      }
      @spectrum.audit_subspace(ds.values, prony=pres)
    }
    other =>
      return err_json(
        2,
        "unsupported audit mode '\{other}' (use auto|lomb|multitaper|burg|yule-walker|modcov|music|esprit|prony)",
      )
  }
  let payload = @spectrum.audit_certificate_to_json(cert)
  if cert.certified {
    ok_json(payload)
  } else {
    "{\"ok\":false,\"code\":3,\"data\":\{payload},\"error\":\{esc(cert.summary)}}"
  }
}

///|
/// Compare two raw time-series payloads in the physical frequency domain (Hz)
/// for physical-unit (`s` vs `ms` vs `day`) and encoding (`UTF-8` vs `UTF-16`) invariance.
/// Returns exit code 0 if drift <= tol, code 3 if drift > tol, code 2 on parse/IO error.
#export_name("cli_diff_bytes")
pub fn cli_diff_bytes(raw_a : Bytes, raw_b : Bytes, tol : Double) -> String {
  if tol.is_nan() || tol.is_inf() || tol < 0.0 {
    return err_json(2, "diff tolerance must be finite and non-negative")
  }
  let a = match @spectrum.parse_signal_bytes(raw_a) {
    Err(e) => return err_json(2, "input A: " + e.message())
    Ok(d) => d
  }
  let b = match @spectrum.parse_signal_bytes(raw_b) {
    Err(e) => return err_json(2, "input B: " + e.message())
    Ok(d) => d
  }
  let freqs = match @spectrum.autofrequency(a.times_s) {
    Err(e) => return err_json(2, e.message())
    Ok(f) => f
  }
  let la = match
    @spectrum.lomb_scargle(
      a.times_s,
      a.values,
      frequencies_hz=freqs,
      dy?=a.uncertainties,
    ) {
    Err(e) => return err_json(2, e.message())
    Ok(r) => r
  }
  let lb = match
    @spectrum.lomb_scargle(
      b.times_s,
      b.values,
      frequencies_hz=freqs,
      dy?=b.uncertainties,
    ) {
    Err(e) => return err_json(2, e.message())
    Ok(r) => r
  }
  let mut max_power_drift = 0.0
  for i = 0; i < freqs.length(); i = i + 1 {
    let d = (la.power[i] - lb.power[i]).abs()
    if d > max_power_drift {
      max_power_drift = d
    }
  }
  let peak_freq_drift = (la.peak_frequency_hz - lb.peak_frequency_hz).abs()
  let peak_power_drift = (la.peak_power - lb.peak_power).abs()
  let fap_drift = (la.peak_fap - lb.peak_fap).abs()
  let max_drift = {
    let m1 = if max_power_drift > peak_freq_drift {
      max_power_drift
    } else {
      peak_freq_drift
    }
    let m2 = if peak_power_drift > fap_drift {
      peak_power_drift
    } else {
      fap_drift
    }
    if m1 > m2 {
      m1
    } else {
      m2
    }
  }
  let passed = max_drift <= tol
  let payload = "{\"schema\":\"miemie1231.spectrum.diff.v1\",\"passed\":\{passed},\"tolerance\":\{tol},\"unit_a\":\{esc(a.time_unit.label())},\"unit_b\":\{esc(b.time_unit.label())},\"peak_freq_drift_hz\":\{peak_freq_drift},\"peak_power_drift\":\{peak_power_drift},\"max_power_drift\":\{max_power_drift},\"fap_drift\":\{fap_drift},\"max_drift\":\{max_drift}}"
  if passed {
    ok_json(payload)
  } else {
    "{\"ok\":false,\"code\":3,\"data\":\{payload},\"error\":\"spectral drift \{max_drift} exceeds tolerance \{tol}\"}"
  }
}

///|
/// Render SVG from raw input bytes (multi-panel dashboard for uniform signals,
/// Lomb-Scargle periodogram chart for unevenly sampled signals).
#export_name("cli_render_svg_bytes")
pub fn cli_render_svg_bytes(raw : Bytes, title : String) -> String {
  let ds = match @spectrum.parse_signal_bytes(raw) {
    Err(e) => return err_json(2, e.message())
    Ok(d) => d
  }
  let label = if title.length() > 0 { title } else { ds.name }
  let lomb = match
    @spectrum.lomb_scargle(ds.times_s, ds.values, dy?=ds.uncertainties) {
    Err(e) => return err_json(2, e.message())
    Ok(r) => r
  }
  if !ds.is_uniform {
    return ok_text(@spectrum.render_lomb_svg(label, lomb))
  }
  let fs = match ds.sample_rate_hz {
    Some(v) => v
    None => return ok_text(@spectrum.render_lomb_svg(label, lomb))
  }
  let n_sig = ds.values.length()
  if n_sig < 12 {
    return ok_text(@spectrum.render_lomb_svg(label, lomb))
  }
  let mtm_nw = if n_sig >= 16 { 3.5 } else { 2.0 }
  let mtm_k = if n_sig >= 16 { 5 } else { 3 }
  let mtm = match @spectrum.multitaper_psd(ds.values, fs, nw=mtm_nw, k=mtm_k) {
    Err(e) => return err_json(2, e.message())
    Ok(r) => r
  }
  let ar_ord = if ds.values.length() > 24 { 6 } else { 2 }
  let burg = match @spectrum.ar_burg(ds.values, ar_ord, sample_rate_hz=fs) {
    Err(e) => return err_json(2, e.message())
    Ok(r) => r
  }
  let ar_psd = match @spectrum.ar_psd(burg, nfft=256) {
    Err(e) => return err_json(2, e.message())
    Ok(r) => r
  }
  let s_dim = if ds.values.length() >= 24 { 4 } else { 2 }
  let music = match @spectrum.music_spectrum(ds.values, fs, s_dim, nfft=512) {
    Err(e) => return err_json(2, e.message())
    Ok(r) => r
  }
  let esprit = match @spectrum.esprit_frequencies(ds.values, fs, s_dim) {
    Err(e) => return err_json(2, e.message())
    Ok(r) => r
  }
  ok_text(
    @spectrum.render_dashboard_svg(label, lomb, mtm, ar_psd, music, esprit),
  )
}

///|
/// Render self-contained offline HTML5 dashboard from raw input bytes.
#export_name("cli_render_html_bytes")
pub fn cli_render_html_bytes(raw : Bytes, title : String) -> String {
  let ds = match @spectrum.parse_signal_bytes(raw) {
    Err(e) => return err_json(2, e.message())
    Ok(d) => d
  }
  let label = if title.length() > 0 { title } else { ds.name }
  let lomb = match
    @spectrum.lomb_scargle(ds.times_s, ds.values, dy?=ds.uncertainties) {
    Err(e) => return err_json(2, e.message())
    Ok(r) => r
  }
  let c_lomb = @spectrum.audit_lomb(
    ds.times_s,
    ds.values,
    lomb,
    dy?=ds.uncertainties,
  )
  if !ds.is_uniform || ds.values.length() < 12 {
    let svg = @spectrum.render_lomb_svg(label, lomb)
    let badge = if c_lomb.certified { "CERTIFIED" } else { "FAILED" }
    let safe_label = esc_html(label)
    let safe_summary = esc_html(c_lomb.summary)
    let html = "<!DOCTYPE html>\n<html lang=\"en\"><head><meta charset=\"utf-8\"/><title>\{safe_label}</title></head><body><h1>\{safe_label}</h1><p>Lomb-Scargle Audit: \{badge} (\{safe_summary})</p>\{svg}</body></html>\n"
    return ok_text(html)
  }
  let fs = match ds.sample_rate_hz {
    Some(v) => v
    None => return err_json(2, "missing sample rate")
  }
  let n_sig = ds.values.length()
  let mtm_nw = if n_sig >= 16 { 3.5 } else { 2.0 }
  let mtm_k = if n_sig >= 16 { 5 } else { 3 }
  let mtm = match @spectrum.multitaper_psd(ds.values, fs, nw=mtm_nw, k=mtm_k) {
    Err(e) => return err_json(2, e.message())
    Ok(r) => r
  }
  let ar_ord = if ds.values.length() > 24 { 6 } else { 2 }
  let burg = match @spectrum.ar_burg(ds.values, ar_ord, sample_rate_hz=fs) {
    Err(e) => return err_json(2, e.message())
    Ok(r) => r
  }
  let ar_psd = match @spectrum.ar_psd(burg, nfft=256) {
    Err(e) => return err_json(2, e.message())
    Ok(r) => r
  }
  let s_dim = if ds.values.length() >= 24 { 4 } else { 2 }
  let music = match @spectrum.music_spectrum(ds.values, fs, s_dim, nfft=512) {
    Err(e) => return err_json(2, e.message())
    Ok(r) => r
  }
  let esprit = match @spectrum.esprit_frequencies(ds.values, fs, s_dim) {
    Err(e) => return err_json(2, e.message())
    Ok(r) => r
  }
  let certs = [
    c_lomb,
    @spectrum.audit_multitaper(ds.values, mtm),
    @spectrum.audit_ar(ds.values, burg, psd_result=ar_psd),
    @spectrum.audit_subspace(ds.values, music~, esprit~),
  ]
  ok_text(
    @spectrum.render_dashboard_html(
      label, lomb, mtm, ar_psd, music, esprit, certs,
    ),
  )
}
