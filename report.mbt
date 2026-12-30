///|
fn json_escape(s : String) -> String {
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
fn json_num(v : Double) -> String {
  if v.is_nan() || v.is_inf() {
    "null"
  } else {
    v.to_string()
  }
}

///|
fn json_double_array(xs : Array[Double]) -> String {
  let buf = StringBuilder()
  buf.write_char('[')
  for i = 0; i < xs.length(); i = i + 1 {
    if i > 0 {
      buf.write_char(',')
    }
    buf.write_string(json_num(xs[i]))
  }
  buf.write_char(']')
  buf.to_string()
}

///|
fn json_int_array(xs : Array[Int32]) -> String {
  let buf = StringBuilder()
  buf.write_char('[')
  for i = 0; i < xs.length(); i = i + 1 {
    if i > 0 {
      buf.write_char(',')
    }
    buf.write_string(xs[i].to_string())
  }
  buf.write_char(']')
  buf.to_string()
}

///|
fn json_complex(c : Complex) -> String {
  "{\"re\":\{json_num(c.re)},\"im\":\{json_num(c.im)}}"
}

///|
fn json_complex_array(xs : Array[Complex]) -> String {
  let buf = StringBuilder()
  buf.write_char('[')
  for i = 0; i < xs.length(); i = i + 1 {
    if i > 0 {
      buf.write_char(',')
    }
    buf.write_string(json_complex(xs[i]))
  }
  buf.write_char(']')
  buf.to_string()
}

///|
fn norm_label(n : LombNormalization) -> String {
  match n {
    Standard => "standard"
    Model => "model"
    Log => "log"
    Psd => "psd"
  }
}

///|
fn weighting_label(w : MultitaperWeighting) -> String {
  match w {
    Uniform => "uniform"
    Eigen => "eigen"
    Adaptive => "adaptive"
  }
}

///|
fn ar_method_label(m : ArMethod) -> String {
  match m {
    Burg => "burg"
    YuleWalker => "yule-walker"
    ModifiedCovariance => "modcov"
  }
}

///|
/// Serialize a `LombResult` into versioned canonical JSON (`schema = "miemie1231.spectrum.lomb.v1"`).
pub fn lomb_result_to_json(res : LombResult) -> String {
  let buf = StringBuilder()
  buf.write_string("{\"schema\":\"miemie1231.spectrum.lomb.v1\",")
  buf.write_string(
    "\"normalization\":\{json_escape(norm_label(res.normalization))},",
  )
  buf.write_string("\"floating_mean\":\{res.floating_mean},")
  buf.write_string("\"sample_count\":\{res.sample_count},")
  buf.write_string("\"peak_frequency_hz\":\{json_num(res.peak_frequency_hz)},")
  buf.write_string("\"peak_power\":\{json_num(res.peak_power)},")
  buf.write_string("\"peak_fap\":\{json_num(res.peak_fap)},")
  buf.write_string("\"fap_level_01\":\{json_num(res.fap_level_01)},")
  buf.write_string("\"fap_level_001\":\{json_num(res.fap_level_001)},")
  buf.write_string("\"max_frequency_hz\":\{json_num(res.max_frequency_hz)},")
  buf.write_string("\"time_variance_s2\":\{json_num(res.time_variance_s2)},")
  buf.write_string(
    "\"best_fit\":{\"frequency_hz\":\{json_num(res.best_fit.frequency_hz)},\"cos_coeff\":\{json_num(res.best_fit.cos_coeff)},\"sin_coeff\":\{json_num(res.best_fit.sin_coeff)},\"offset\":\{json_num(res.best_fit.offset)},\"amplitude\":\{json_num(res.best_fit.amplitude)},\"phase_rad\":\{json_num(res.best_fit.phase_rad)}},",
  )
  buf.write_string(
    "\"frequencies_hz\":\{json_double_array(res.frequencies_hz)},",
  )
  buf.write_string("\"power\":\{json_double_array(res.power)}}")
  buf.to_string()
}

///|
/// Serialize a `DpssResult` into versioned canonical JSON (`schema = "miemie1231.spectrum.dpss.v1"`).
pub fn dpss_result_to_json(res : DpssResult) -> String {
  let buf = StringBuilder()
  buf.write_string("{\"schema\":\"miemie1231.spectrum.dpss.v1\",")
  buf.write_string("\"n\":\{res.n},\"nw\":\{json_num(res.nw)},\"k\":\{res.k},")
  buf.write_string("\"ratios\":\{json_double_array(res.ratios)},")
  buf.write_string(
    "\"tridiag_eigenvalues\":\{json_double_array(res.tridiag_eigenvalues)},",
  )
  buf.write_string("\"tapers\":[")
  for i = 0; i < res.tapers.length(); i = i + 1 {
    if i > 0 {
      buf.write_char(',')
    }
    buf.write_string(json_double_array(res.tapers[i]))
  }
  buf.write_string("]}")
  buf.to_string()
}

///|
/// Serialize a `MultitaperResult` into versioned canonical JSON.
pub fn multitaper_result_to_json(res : MultitaperResult) -> String {
  let buf = StringBuilder()
  buf.write_string("{\"schema\":\"miemie1231.spectrum.multitaper.v1\",")
  buf.write_string(
    "\"nw\":\{json_num(res.nw)},\"k\":\{res.k},\"nfft\":\{res.nfft},",
  )
  buf.write_string("\"sample_rate_hz\":\{json_num(res.sample_rate_hz)},")
  buf.write_string(
    "\"weighting\":\{json_escape(weighting_label(res.weighting))},",
  )
  buf.write_string(
    "\"eigenspectra_mean_power\":\{json_num(res.eigenspectra_mean_power)},",
  )
  buf.write_string("\"signal_variance\":\{json_num(res.signal_variance)},")
  buf.write_string("\"taper_ratios\":\{json_double_array(res.taper_ratios)},")
  buf.write_string(
    "\"frequencies_hz\":\{json_double_array(res.frequencies_hz)},",
  )
  buf.write_string("\"psd\":\{json_double_array(res.psd)},")
  buf.write_string("\"dof\":\{json_double_array(res.dof)}}")
  buf.to_string()
}

///|
/// Serialize a `HarmonicFTestResult` into versioned canonical JSON.
pub fn harmonic_ftest_to_json(res : HarmonicFTestResult) -> String {
  let buf = StringBuilder()
  buf.write_string("{\"schema\":\"miemie1231.spectrum.ftest.v1\",")
  buf.write_string("\"peak_frequency_hz\":\{json_num(res.peak_frequency_hz)},")
  buf.write_string("\"peak_f_value\":\{json_num(res.peak_f_value)},")
  buf.write_string("\"peak_p_value\":\{json_num(res.peak_p_value)},")
  buf.write_string("\"dof_num\":\{res.dof_num},\"dof_den\":\{res.dof_den},")
  buf.write_string(
    "\"frequencies_hz\":\{json_double_array(res.frequencies_hz)},",
  )
  buf.write_string("\"f_values\":\{json_double_array(res.f_values)},")
  buf.write_string("\"p_values\":\{json_double_array(res.p_values)},")
  buf.write_string(
    "\"line_amplitudes\":\{json_double_array(res.line_amplitudes)}}",
  )
  buf.to_string()
}

///|
/// Serialize an `ArModel` (plus optional evaluated `ArPsdResult`) into versioned canonical JSON.
pub fn ar_result_to_json(model : ArModel, psd_res? : ArPsdResult) -> String {
  let buf = StringBuilder()
  buf.write_string("{\"schema\":\"miemie1231.spectrum.ar.v1\",")
  buf.write_string(
    "\"estimator\":\{json_escape(ar_method_label(model.estimator))},",
  )
  buf.write_string("\"order\":\{model.order},")
  buf.write_string("\"variance\":\{json_num(model.variance)},")
  buf.write_string("\"max_pole_radius\":\{json_num(model.max_pole_radius)},")
  buf.write_string("\"is_stable\":\{model.is_stable},")
  buf.write_string("\"sample_count\":\{model.sample_count},")
  buf.write_string("\"sample_rate_hz\":\{json_num(model.sample_rate_hz)},")
  buf.write_string("\"ar_coeffs\":\{json_double_array(model.ar_coeffs)},")
  buf.write_string(
    "\"reflection_coeffs\":\{json_double_array(model.reflection_coeffs)},",
  )
  buf.write_string("\"poles\":\{json_complex_array(model.poles)}")
  match psd_res {
    None => ()
    Some(pr) => {
      buf.write_string(
        ",\"peak_frequency_hz\":\{json_num(pr.peak_frequency_hz)}",
      )
      buf.write_string(",\"peak_psd\":\{json_num(pr.peak_psd)}")
      buf.write_string(
        ",\"frequencies_hz\":\{json_double_array(pr.frequencies_hz)}",
      )
      buf.write_string(",\"psd\":\{json_double_array(pr.psd)}")
    }
  }
  buf.write_char('}')
  buf.to_string()
}

///|
/// Serialize a `MusicResult` into versioned canonical JSON.
pub fn music_result_to_json(res : MusicResult) -> String {
  let buf = StringBuilder()
  buf.write_string("{\"schema\":\"miemie1231.spectrum.music.v1\",")
  buf.write_string(
    "\"subspace_dim\":\{res.subspace_dim},\"signal_dim\":\{res.signal_dim},",
  )
  buf.write_string("\"sample_rate_hz\":\{json_num(res.sample_rate_hz)},")
  buf.write_string(
    "\"peak_frequencies_hz\":\{json_double_array(res.peak_frequencies_hz)},",
  )
  buf.write_string("\"eigenvalues\":\{json_double_array(res.eigenvalues)},")
  buf.write_string(
    "\"frequencies_hz\":\{json_double_array(res.frequencies_hz)},",
  )
  buf.write_string(
    "\"pseudospectrum\":\{json_double_array(res.pseudospectrum)}}",
  )
  buf.to_string()
}

///|
/// Serialize an `EspritResult` into versioned canonical JSON.
pub fn esprit_result_to_json(res : EspritResult) -> String {
  let buf = StringBuilder()
  buf.write_string("{\"schema\":\"miemie1231.spectrum.esprit.v1\",")
  buf.write_string(
    "\"subspace_dim\":\{res.subspace_dim},\"signal_dim\":\{res.signal_dim},",
  )
  buf.write_string("\"sample_rate_hz\":\{json_num(res.sample_rate_hz)},")
  buf.write_string("\"used_tls\":\{res.used_tls},")
  buf.write_string(
    "\"frequencies_hz\":\{json_double_array(res.frequencies_hz)},",
  )
  buf.write_string("\"amplitudes\":\{json_double_array(res.amplitudes)},")
  buf.write_string("\"phases_rad\":\{json_double_array(res.phases_rad)},")
  buf.write_string("\"eigenvalues\":\{json_complex_array(res.eigenvalues)}}")
  buf.to_string()
}

///|
/// Serialize a `PronyResult` into versioned canonical JSON.
pub fn prony_result_to_json(res : PronyResult) -> String {
  let buf = StringBuilder()
  buf.write_string("{\"schema\":\"miemie1231.spectrum.prony.v1\",")
  buf.write_string("\"order\":\{res.order},")
  buf.write_string("\"sample_rate_hz\":\{json_num(res.sample_rate_hz)},")
  buf.write_string("\"relative_residual\":\{json_num(res.relative_residual)},")
  buf.write_string("\"ar_coeffs\":\{json_double_array(res.ar_coeffs)},")
  buf.write_string("\"modes\":[")
  for i = 0; i < res.modes.length(); i = i + 1 {
    if i > 0 {
      buf.write_char(',')
    }
    let m = res.modes[i]
    buf.write_string(
      "{\"frequency_hz\":\{json_num(m.frequency_hz)},\"damping_per_s\":\{json_num(m.damping_per_s)},\"amplitude\":\{json_num(m.amplitude)},\"phase_rad\":\{json_num(m.phase_rad)},\"is_real_mode\":\{m.is_real_mode},\"pole\":\{json_complex(m.pole)}}",
    )
  }
  buf.write_string("]}")
  buf.to_string()
}

///|
/// Serialize a `SubspaceOrderResult` into versioned canonical JSON.
pub fn subspace_order_to_json(res : SubspaceOrderResult) -> String {
  let buf = StringBuilder()
  buf.write_string("{\"schema\":\"miemie1231.spectrum.subspace_order.v1\",")
  buf.write_string(
    "\"subspace_dim\":\{res.subspace_dim},\"snapshots\":\{res.snapshots},",
  )
  buf.write_string(
    "\"mdl_signal_dim\":\{res.mdl_signal_dim},\"aic_signal_dim\":\{res.aic_signal_dim},",
  )
  buf.write_string("\"estimated_sinusoids\":\{res.estimated_sinusoids},")
  buf.write_string("\"eigenvalues\":\{json_double_array(res.eigenvalues)},")
  buf.write_string("\"mdl_scores\":\{json_double_array(res.mdl_scores)},")
  buf.write_string("\"aic_scores\":\{json_double_array(res.aic_scores)}}")
  buf.to_string()
}

///|
/// Serialize an `ArOrderSelection` into versioned canonical JSON.
pub fn ar_order_selection_to_json(res : ArOrderSelection) -> String {
  let buf = StringBuilder()
  buf.write_string("{\"schema\":\"miemie1231.spectrum.ar_order.v1\",")
  buf.write_string(
    "\"estimator\":\{json_escape(ar_method_label(res.estimator))},",
  )
  buf.write_string("\"best_order\":\{res.best_order},")
  buf.write_string("\"orders\":\{json_int_array(res.orders)},")
  buf.write_string("\"scores\":\{json_double_array(res.scores)}}")
  buf.to_string()
}

///|
/// Serialize an `AuditCertificate` into versioned canonical JSON.
pub fn audit_certificate_to_json(cert : AuditCertificate) -> String {
  let buf = StringBuilder()
  buf.write_string("{\"schema\":\"miemie1231.spectrum.audit.v1\",")
  buf.write_string("\"domain\":\{json_escape(cert.domain)},")
  buf.write_string("\"certified\":\{cert.certified},")
  buf.write_string("\"summary\":\{json_escape(cert.summary)},")
  buf.write_string("\"checks\":[")
  for i = 0; i < cert.checks.length(); i = i + 1 {
    if i > 0 {
      buf.write_char(',')
    }
    let c = cert.checks[i]
    buf.write_string(
      "{\"name\":\{json_escape(c.name)},\"passed\":\{c.passed},\"measured\":\{json_num(c.measured)},\"tolerance\":\{json_num(c.tolerance)},\"detail\":\{json_escape(c.detail)}}",
    )
  }
  buf.write_string("]}")
  buf.to_string()
}

///|
/// Render a complete self-contained offline HTML5 spectral analysis dashboard
/// with embedded multi-panel SVG, summary cards, and audit certificate table.
pub fn render_dashboard_html(
  title : String,
  lomb : LombResult,
  mtm : MultitaperResult,
  ar_psd_res : ArPsdResult,
  music : MusicResult,
  esprit : EspritResult,
  certs : Array[AuditCertificate],
) -> String {
  let svg = render_dashboard_svg(title, lomb, mtm, ar_psd_res, music, esprit)
  let buf = StringBuilder()
  buf.write_string("<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n")
  buf.write_string("<meta charset=\"utf-8\"/>\n")
  buf.write_string(
    "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\"/>\n",
  )
  buf.write_string("<title>\{escape_xml(title)}</title>\n")
  buf.write_string(
    "<style>body{margin:0;padding:24px;background:#f1f5f9;color:#0f172a;font-family:ui-sans-serif,system-ui,-apple-system,Segoe UI,Roboto,sans-serif}.wrap{max-width:1140px;margin:0 auto}.cards{display:grid;grid-template-columns:repeat(4,1fr);gap:12px;margin:16px 0}.card{background:#fff;border:1px solid #cbd5e1;border-radius:8px;padding:12px 14px}.k{font-size:11px;color:#64748b;text-transform:uppercase}.v{font-size:18px;font-weight:700;margin-top:4px}.svgbox{background:#fff;border:1px solid #cbd5e1;border-radius:8px;padding:12px;overflow-x:auto}table{width:100%;border-collapse:collapse;background:#fff;border:1px solid #cbd5e1;margin-top:16px;font-size:13px}th,td{padding:8px 12px;border-bottom:1px solid #e2e8f0;text-align:left}th{background:#f8fafc}.ok{color:#15803d;font-weight:700}.fail{color:#b91c1c;font-weight:700}</style>\n",
  )
  buf.write_string("</head>\n<body>\n<div class=\"wrap\">\n")
  buf.write_string("<h1>\{escape_xml(title)}</h1>\n")
  buf.write_string("<div class=\"cards\">\n")
  buf.write_string(
    "<div class=\"card\"><div class=\"k\">Lomb-Scargle Peak</div><div class=\"v\">\{fmt_fixed(lomb.peak_frequency_hz, 4)} Hz</div></div>\n",
  )
  buf.write_string(
    "<div class=\"card\"><div class=\"k\">DPSS Tapers (NW=\{fmt_fixed(mtm.nw, 1)})</div><div class=\"v\">K=\{mtm.k}, &lambda;0=\{fmt_fixed(mtm.taper_ratios[0], 6)}</div></div>\n",
  )
  buf.write_string(
    "<div class=\"card\"><div class=\"k\">Burg AR(\{ar_psd_res.model.order}) Max Pole</div><div class=\"v\">|z|=\{fmt_fixed(ar_psd_res.model.max_pole_radius, 5)}</div></div>\n",
  )
  let es_str = if esprit.frequencies_hz.length() > 0 {
    let eb = StringBuilder()
    for i = 0; i < esprit.frequencies_hz.length(); i = i + 1 {
      if i > 0 {
        eb.write_string(", ")
      }
      eb.write_string(fmt_fixed(esprit.frequencies_hz[i], 3))
    }
    eb.to_string() + " Hz"
  } else {
    "n/a"
  }
  buf.write_string(
    "<div class=\"card\"><div class=\"k\">TLS-ESPRIT Peaks</div><div class=\"v\">\{escape_xml(es_str)}</div></div>\n",
  )
  buf.write_string("</div>\n")
  buf.write_string("<div class=\"svgbox\">\n")
  buf.write_string(svg)
  buf.write_string("</div>\n")
  buf.write_string(
    "<h2>Independent Mathematical Audit Certificates</h2>\n<table><thead><tr><th>Domain</th><th>Status</th><th>Summary</th></tr></thead><tbody>\n",
  )
  for cert in certs {
    let cls = if cert.certified { "ok" } else { "fail" }
    let badge = if cert.certified { "CERTIFIED" } else { "FAILED" }
    buf.write_string(
      "<tr><td>\{escape_xml(cert.domain)}</td><td class=\"\{cls}\">\{badge}</td><td>\{escape_xml(cert.summary)}</td></tr>\n",
    )
  }
  buf.write_string("</tbody></table>\n</div>\n</body>\n</html>\n")
  buf.to_string()
}
