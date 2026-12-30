///|
fn escape_xml(s : String) -> String {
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
fn fmt_fixed(x : Double, decimals : Int32) -> String {
  if x.is_nan() {
    return "NaN"
  }
  if x.is_inf() {
    return if x > 0.0 { "Inf" } else { "-Inf" }
  }
  let mut scale = 1.0
  for _i = 0; _i < decimals; _i = _i + 1 {
    scale = scale * 10.0
  }
  let neg = x < 0.0
  let scaled = (x.abs() * scale + 0.5).floor().to_int64()
  let scale_i = scale.to_int64()
  let int_part = scaled / scale_i
  let frac_part = scaled % scale_i
  let buf = StringBuilder()
  if neg && (int_part != 0L || frac_part != 0L) {
    buf.write_char('-')
  }
  buf.write_string(int_part.to_string())
  if decimals > 0 {
    buf.write_char('.')
    let frac_str = frac_part.to_string()
    let pad = decimals - frac_str.length()
    for _p = 0; _p < pad; _p = _p + 1 {
      buf.write_char('0')
    }
    buf.write_string(frac_str)
  }
  buf.to_string()
}

///|
fn to_db(val : Double, floor_db : Double) -> Double {
  if val <= 1.0e-30 {
    floor_db
  } else {
    let db = 10.0 * @math.log10(val)
    if db < floor_db {
      floor_db
    } else {
      db
    }
  }
}

///|
fn build_polyline_points(
  xs : Array[Double],
  ys : Array[Double],
  x_min : Double,
  x_max : Double,
  y_min : Double,
  y_max : Double,
  plot_x : Double,
  plot_y : Double,
  plot_w : Double,
  plot_h : Double,
) -> String {
  let n = xs.length()
  if n == 0 || ys.length() != n {
    return ""
  }
  let dx = if x_max > x_min { x_max - x_min } else { 1.0 }
  let dy = if y_max > y_min { y_max - y_min } else { 1.0 }
  // Downsample to <= 420 vertices for compact, sharp SVG paths
  let step = if n > 420 { n / 420 } else { 1 }
  let buf = StringBuilder()
  let mut first = true
  let mut i = 0
  while i < n {
    let px = plot_x + (xs[i] - x_min) / dx * plot_w
    let mut y_clamped = ys[i]
    if y_clamped < y_min {
      y_clamped = y_min
    }
    if y_clamped > y_max {
      y_clamped = y_max
    }
    let py = plot_y + plot_h - (y_clamped - y_min) / dy * plot_h
    if !first {
      buf.write_char(' ')
    }
    buf.write_string(fmt_fixed(px, 1))
    buf.write_char(',')
    buf.write_string(fmt_fixed(py, 1))
    first = false
    i = i + step
  }
  if (n - 1) % step != 0 {
    let last = n - 1
    let px = plot_x + (xs[last] - x_min) / dx * plot_w
    let mut y_clamped = ys[last]
    if y_clamped < y_min {
      y_clamped = y_min
    }
    if y_clamped > y_max {
      y_clamped = y_max
    }
    let py = plot_y + plot_h - (y_clamped - y_min) / dy * plot_h
    buf.write_char(' ')
    buf.write_string(fmt_fixed(px, 1))
    buf.write_char(',')
    buf.write_string(fmt_fixed(py, 1))
  }
  buf.to_string()
}

///|
fn write_panel_frame(
  buf : StringBuilder,
  title : String,
  x_label : String,
  y_label : String,
  x0 : Double,
  y0 : Double,
  w : Double,
  h : Double,
  x_min : Double,
  x_max : Double,
  y_min : Double,
  y_max : Double,
) -> Unit {
  buf.write_string(
    "<rect x=\"\{fmt_fixed(x0, 1)}\" y=\"\{fmt_fixed(y0, 1)}\" width=\"\{fmt_fixed(w, 1)}\" height=\"\{fmt_fixed(h, 1)}\" fill=\"#ffffff\" stroke=\"#cbd5e1\" stroke-width=\"1\" rx=\"4\"/>\n",
  )
  buf.write_string(
    "<text x=\"\{fmt_fixed(x0 + 8.0, 1)}\" y=\"\{fmt_fixed(y0 - 10.0, 1)}\" font-size=\"13\" font-weight=\"600\" fill=\"#0f172a\">\{escape_xml(title)}</text>\n",
  )
  // Horizontal & vertical gridlines (4 divisions)
  for k = 1; k <= 3; k = k + 1 {
    let frac = k.to_double() * 0.25
    let gy = y0 + h - frac * h
    let gx = x0 + frac * w
    buf.write_string(
      "<line x1=\"\{fmt_fixed(x0, 1)}\" y1=\"\{fmt_fixed(gy, 1)}\" x2=\"\{fmt_fixed(x0 + w, 1)}\" y2=\"\{fmt_fixed(gy, 1)}\" stroke=\"#e2e8f0\" stroke-width=\"1\" stroke-dasharray=\"3,3\"/>\n",
    )
    buf.write_string(
      "<line x1=\"\{fmt_fixed(gx, 1)}\" y1=\"\{fmt_fixed(y0, 1)}\" x2=\"\{fmt_fixed(gx, 1)}\" y2=\"\{fmt_fixed(y0 + h, 1)}\" stroke=\"#e2e8f0\" stroke-width=\"1\" stroke-dasharray=\"3,3\"/>\n",
    )
  }
  // Axis ticks & labels
  for k = 0; k <= 4; k = k + 1 {
    let frac = k.to_double() * 0.25
    let xv = x_min + frac * (x_max - x_min)
    let gx = x0 + frac * w
    buf.write_string(
      "<text x=\"\{fmt_fixed(gx, 1)}\" y=\"\{fmt_fixed(y0 + h + 16.0, 1)}\" font-size=\"10\" text-anchor=\"middle\" fill=\"#475569\">\{fmt_fixed(xv, 2)}</text>\n",
    )
    let yv = y_min + frac * (y_max - y_min)
    let gy = y0 + h - frac * h
    buf.write_string(
      "<text x=\"\{fmt_fixed(x0 - 6.0, 1)}\" y=\"\{fmt_fixed(gy + 3.0, 1)}\" font-size=\"10\" text-anchor=\"end\" fill=\"#475569\">\{fmt_fixed(yv, 1)}</text>\n",
    )
  }
  buf.write_string(
    "<text x=\"\{fmt_fixed(x0 + w * 0.5, 1)}\" y=\"\{fmt_fixed(y0 + h + 32.0, 1)}\" font-size=\"11\" text-anchor=\"middle\" fill=\"#334155\">\{escape_xml(x_label)}</text>\n",
  )
  buf.write_string(
    "<text x=\"\{fmt_fixed(x0 - 42.0, 1)}\" y=\"\{fmt_fixed(y0 + h * 0.5, 1)}\" font-size=\"11\" text-anchor=\"middle\" fill=\"#334155\" transform=\"rotate(-90 \{fmt_fixed(x0 - 42.0, 1)} \{fmt_fixed(y0 + h * 0.5, 1)})\">\{escape_xml(y_label)}</text>\n",
  )
}

///|
/// Render a standalone offline multi-panel SVG visualization showing:
/// 1. Top panel: Lomb-Scargle periodogram with Baluev 1% and 0.1% FAP thresholds.
/// 2. Bottom-left panel: Thomson Multitaper PSD vs. Burg Parametric AR PSD (dB).
/// 3. Bottom-right panel: MUSIC super-resolution pseudospectrum (dB) with TLS-ESPRIT markers.
pub fn render_dashboard_svg(
  title : String,
  lomb : LombResult,
  mtm : MultitaperResult,
  ar_psd_res : ArPsdResult,
  music : MusicResult,
  esprit : EspritResult,
) -> String {
  let buf = StringBuilder()
  buf.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 1100 760\" width=\"1100\" height=\"760\" font-family=\"ui-sans-serif, system-ui, -apple-system, Segoe UI, Roboto, sans-serif\">\n",
  )
  buf.write_string("<rect width=\"1100\" height=\"760\" fill=\"#f8fafc\"/>\n")
  buf.write_string(
    "<text x=\"28\" y=\"34\" font-size=\"18\" font-weight=\"700\" fill=\"#0f172a\">\{escape_xml(title)}</text>\n",
  )
  buf.write_string(
    "<text x=\"28\" y=\"52\" font-size=\"11\" fill=\"#64748b\">MieMie1231/spectrum v0.1.1 | Pure MoonBit Spectral Analysis (Lomb-Scargle + Baluev FAP | DPSS Multitaper vs Burg AR | MUSIC &amp; TLS-ESPRIT)</text>\n",
  )

  // --- Panel 1 (Top): Lomb-Scargle Periodogram ---
  let p1_x = 76.0
  let p1_y = 88.0
  let p1_w = 992.0
  let p1_h = 250.0
  let ls_fmin = if lomb.frequencies_hz.length() > 0 {
    lomb.frequencies_hz[0]
  } else {
    0.0
  }
  let ls_fmax = lomb.max_frequency_hz
  let mut ls_ymax = lomb.peak_power * 1.12
  if lomb.fap_level_001 * 1.1 > ls_ymax {
    ls_ymax = lomb.fap_level_001 * 1.1
  }
  if ls_ymax <= 0.0 {
    ls_ymax = 1.0
  }
  write_panel_frame(
    buf,
    "1. Lomb-Scargle Uneven-Sampling Periodogram (Peak = \{fmt_fixed(lomb.peak_frequency_hz, 4)} Hz, Power = \{fmt_fixed(lomb.peak_power, 4)})",
    "Frequency (Hz)",
    "LS Power",
    p1_x,
    p1_y,
    p1_w,
    p1_h,
    ls_fmin,
    ls_fmax,
    0.0,
    ls_ymax,
  )
  let ls_pts = build_polyline_points(
    lomb.frequencies_hz,
    lomb.power,
    ls_fmin,
    ls_fmax,
    0.0,
    ls_ymax,
    p1_x,
    p1_y,
    p1_w,
    p1_h,
  )
  buf.write_string(
    "<polyline fill=\"none\" stroke=\"#2563eb\" stroke-width=\"1.6\" points=\"\{ls_pts}\"/>\n",
  )
  // Baluev 1% and 0.1% FAP horizontal thresholds
  let y_fap01 = p1_y + p1_h - lomb.fap_level_01 / ls_ymax * p1_h
  let y_fap001 = p1_y + p1_h - lomb.fap_level_001 / ls_ymax * p1_h
  if y_fap01 >= p1_y && y_fap01 <= p1_y + p1_h {
    buf.write_string(
      "<line x1=\"\{fmt_fixed(p1_x, 1)}\" y1=\"\{fmt_fixed(y_fap01, 1)}\" x2=\"\{fmt_fixed(p1_x + p1_w, 1)}\" y2=\"\{fmt_fixed(y_fap01, 1)}\" stroke=\"#f59e0b\" stroke-width=\"1.3\" stroke-dasharray=\"6,4\"/>\n",
    )
    buf.write_string(
      "<text x=\"\{fmt_fixed(p1_x + p1_w - 6.0, 1)}\" y=\"\{fmt_fixed(y_fap01 - 4.0, 1)}\" font-size=\"10\" text-anchor=\"end\" fill=\"#b45309\">Baluev FAP 1% (\{fmt_fixed(lomb.fap_level_01, 3)})</text>\n",
    )
  }
  if y_fap001 >= p1_y && y_fap001 <= p1_y + p1_h {
    buf.write_string(
      "<line x1=\"\{fmt_fixed(p1_x, 1)}\" y1=\"\{fmt_fixed(y_fap001, 1)}\" x2=\"\{fmt_fixed(p1_x + p1_w, 1)}\" y2=\"\{fmt_fixed(y_fap001, 1)}\" stroke=\"#dc2626\" stroke-width=\"1.3\" stroke-dasharray=\"4,3\"/>\n",
    )
    buf.write_string(
      "<text x=\"\{fmt_fixed(p1_x + p1_w - 6.0, 1)}\" y=\"\{fmt_fixed(y_fap001 - 4.0, 1)}\" font-size=\"10\" text-anchor=\"end\" fill=\"#b91c1c\">Baluev FAP 0.1% (\{fmt_fixed(lomb.fap_level_001, 3)})</text>\n",
    )
  }
  // Peak circle marker
  let pk_x = p1_x +
    (lomb.peak_frequency_hz - ls_fmin) /
    (if ls_fmax > ls_fmin { ls_fmax - ls_fmin } else { 1.0 }) *
    p1_w
  let pk_y = p1_y + p1_h - lomb.peak_power / ls_ymax * p1_h
  buf.write_string(
    "<circle cx=\"\{fmt_fixed(pk_x, 1)}\" cy=\"\{fmt_fixed(pk_y, 1)}\" r=\"4.5\" fill=\"#dc2626\" stroke=\"#ffffff\" stroke-width=\"1.5\"/>\n",
  )

  // --- Panel 2 (Bottom-Left): Thomson Multitaper vs Burg AR PSD (dB) ---
  let p2_x = 76.0
  let p2_y = 420.0
  let p2_w = 465.0
  let p2_h = 275.0
  let mtm_db : Array[Double] = Array::makei(mtm.psd.length(), fn(i) {
    to_db(mtm.psd[i], -100.0)
  })
  let ar_db : Array[Double] = Array::makei(ar_psd_res.psd.length(), fn(i) {
    to_db(ar_psd_res.psd[i], -100.0)
  })
  let mut db_min = 1.0e9
  let mut db_max = -1.0e9
  for v in mtm_db {
    if v < db_min {
      db_min = v
    }
    if v > db_max {
      db_max = v
    }
  }
  for v in ar_db {
    if v < db_min {
      db_min = v
    }
    if v > db_max {
      db_max = v
    }
  }
  if db_max <= db_min {
    db_min = -60.0
    db_max = 10.0
  }
  let p2_fmax = 0.5 * mtm.sample_rate_hz
  write_panel_frame(
    buf,
    "2. Thomson Multitaper (K=\{mtm.k}) vs Burg AR(\{ar_psd_res.model.order}) PSD",
    "Frequency (Hz)",
    "PSD (dB/Hz)",
    p2_x,
    p2_y,
    p2_w,
    p2_h,
    0.0,
    p2_fmax,
    db_min - 3.0,
    db_max + 4.0,
  )
  let mtm_pts = build_polyline_points(
    mtm.frequencies_hz,
    mtm_db,
    0.0,
    p2_fmax,
    db_min - 3.0,
    db_max + 4.0,
    p2_x,
    p2_y,
    p2_w,
    p2_h,
  )
  let ar_pts = build_polyline_points(
    ar_psd_res.frequencies_hz,
    ar_db,
    0.0,
    p2_fmax,
    db_min - 3.0,
    db_max + 4.0,
    p2_x,
    p2_y,
    p2_w,
    p2_h,
  )
  buf.write_string(
    "<polyline fill=\"none\" stroke=\"#0d9488\" stroke-width=\"1.6\" points=\"\{mtm_pts}\"/>\n",
  )
  buf.write_string(
    "<polyline fill=\"none\" stroke=\"#7c3aed\" stroke-width=\"1.6\" stroke-dasharray=\"5,3\" points=\"\{ar_pts}\"/>\n",
  )
  buf.write_string(
    "<text x=\"\{fmt_fixed(p2_x + p2_w - 8.0, 1)}\" y=\"\{fmt_fixed(p2_y + 18.0, 1)}\" font-size=\"10\" text-anchor=\"end\" fill=\"#0f766e\">— Thomson Multitaper</text>\n",
  )
  buf.write_string(
    "<text x=\"\{fmt_fixed(p2_x + p2_w - 8.0, 1)}\" y=\"\{fmt_fixed(p2_y + 32.0, 1)}\" font-size=\"10\" text-anchor=\"end\" fill=\"#6d28d9\">-- Burg AR(\{ar_psd_res.model.order})</text>\n",
  )

  // --- Panel 3 (Bottom-Right): MUSIC Pseudospectrum + TLS-ESPRIT Overlay ---
  let p3_x = 603.0
  let p3_y = 420.0
  let p3_w = 465.0
  let p3_h = 275.0
  let mus_db : Array[Double] = Array::makei(music.pseudospectrum.length(), fn(
    i,
  ) {
    to_db(music.pseudospectrum[i], -40.0)
  })
  let mut m_min = 1.0e9
  let mut m_max = -1.0e9
  for v in mus_db {
    if v < m_min {
      m_min = v
    }
    if v > m_max {
      m_max = v
    }
  }
  if m_max <= m_min {
    m_min = -20.0
    m_max = 40.0
  }
  let p3_fmax = 0.5 * music.sample_rate_hz
  write_panel_frame(
    buf,
    "3. MUSIC Super-Resolution (M=\{music.subspace_dim}, p=\{music.signal_dim}) + TLS-ESPRIT",
    "Frequency (Hz)",
    "MUSIC (dB)",
    p3_x,
    p3_y,
    p3_w,
    p3_h,
    0.0,
    p3_fmax,
    m_min - 2.0,
    m_max + 4.0,
  )
  let mus_pts = build_polyline_points(
    music.frequencies_hz,
    mus_db,
    0.0,
    p3_fmax,
    m_min - 2.0,
    m_max + 4.0,
    p3_x,
    p3_y,
    p3_w,
    p3_h,
  )
  buf.write_string(
    "<polyline fill=\"none\" stroke=\"#0284c7\" stroke-width=\"1.6\" points=\"\{mus_pts}\"/>\n",
  )
  for f_es in esprit.frequencies_hz {
    let ex = p3_x + f_es / (if p3_fmax > 0.0 { p3_fmax } else { 1.0 }) * p3_w
    buf.write_string(
      "<line x1=\"\{fmt_fixed(ex, 1)}\" y1=\"\{fmt_fixed(p3_y, 1)}\" x2=\"\{fmt_fixed(ex, 1)}\" y2=\"\{fmt_fixed(p3_y + p3_h, 1)}\" stroke=\"#e11d48\" stroke-width=\"1.3\" stroke-dasharray=\"4,3\"/>\n",
    )
    buf.write_string(
      "<text x=\"\{fmt_fixed(ex + 3.0, 1)}\" y=\"\{fmt_fixed(p3_y + 15.0, 1)}\" font-size=\"9.5\" fill=\"#be123c\">\{fmt_fixed(f_es, 3)} Hz</text>\n",
    )
  }
  buf.write_string(
    "<text x=\"\{fmt_fixed(p3_x + p3_w - 8.0, 1)}\" y=\"\{fmt_fixed(p3_y + 32.0, 1)}\" font-size=\"10\" text-anchor=\"end\" fill=\"#be123c\">| TLS-ESPRIT peaks</text>\n",
  )

  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Render a focused single-panel Lomb-Scargle SVG chart with Baluev FAP lines.
pub fn render_lomb_svg(title : String, lomb : LombResult) -> String {
  let buf = StringBuilder()
  buf.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 920 380\" width=\"920\" height=\"380\" font-family=\"ui-sans-serif, system-ui, sans-serif\">\n",
  )
  buf.write_string("<rect width=\"920\" height=\"380\" fill=\"#f8fafc\"/>\n")
  let x0 = 76.0
  let y0 = 56.0
  let w = 812.0
  let h = 265.0
  let fmin = if lomb.frequencies_hz.length() > 0 {
    lomb.frequencies_hz[0]
  } else {
    0.0
  }
  let fmax = lomb.max_frequency_hz
  let mut ymax = lomb.peak_power * 1.12
  if lomb.fap_level_001 * 1.1 > ymax {
    ymax = lomb.fap_level_001 * 1.1
  }
  if ymax <= 0.0 {
    ymax = 1.0
  }
  write_panel_frame(
    buf, title, "Frequency (Hz)", "Lomb-Scargle Power", x0, y0, w, h, fmin, fmax,
    0.0, ymax,
  )
  let pts = build_polyline_points(
    lomb.frequencies_hz,
    lomb.power,
    fmin,
    fmax,
    0.0,
    ymax,
    x0,
    y0,
    w,
    h,
  )
  buf.write_string(
    "<polyline fill=\"none\" stroke=\"#2563eb\" stroke-width=\"1.7\" points=\"\{pts}\"/>\n",
  )
  let y_01 = y0 + h - lomb.fap_level_01 / ymax * h
  if y_01 >= y0 && y_01 <= y0 + h {
    buf.write_string(
      "<line x1=\"\{fmt_fixed(x0, 1)}\" y1=\"\{fmt_fixed(y_01, 1)}\" x2=\"\{fmt_fixed(x0 + w, 1)}\" y2=\"\{fmt_fixed(y_01, 1)}\" stroke=\"#f59e0b\" stroke-width=\"1.3\" stroke-dasharray=\"6,4\"/>\n",
    )
    buf.write_string(
      "<text x=\"\{fmt_fixed(x0 + w - 6.0, 1)}\" y=\"\{fmt_fixed(y_01 - 4.0, 1)}\" font-size=\"10\" text-anchor=\"end\" fill=\"#b45309\">Baluev FAP 1% (\{fmt_fixed(lomb.fap_level_01, 3)})</text>\n",
    )
  }
  let y_001 = y0 + h - lomb.fap_level_001 / ymax * h
  if y_001 >= y0 && y_001 <= y0 + h {
    buf.write_string(
      "<line x1=\"\{fmt_fixed(x0, 1)}\" y1=\"\{fmt_fixed(y_001, 1)}\" x2=\"\{fmt_fixed(x0 + w, 1)}\" y2=\"\{fmt_fixed(y_001, 1)}\" stroke=\"#dc2626\" stroke-width=\"1.3\" stroke-dasharray=\"4,3\"/>\n",
    )
    buf.write_string(
      "<text x=\"\{fmt_fixed(x0 + w - 6.0, 1)}\" y=\"\{fmt_fixed(y_001 - 4.0, 1)}\" font-size=\"10\" text-anchor=\"end\" fill=\"#b91c1c\">Baluev FAP 0.1% (\{fmt_fixed(lomb.fap_level_001, 3)})</text>\n",
    )
  }
  let pk_x = x0 +
    (lomb.peak_frequency_hz - fmin) /
    (if fmax > fmin { fmax - fmin } else { 1.0 }) *
    w
  let pk_y = y0 + h - lomb.peak_power / ymax * h
  buf.write_string(
    "<circle cx=\"\{fmt_fixed(pk_x, 1)}\" cy=\"\{fmt_fixed(pk_y, 1)}\" r=\"4.5\" fill=\"#dc2626\" stroke=\"#ffffff\" stroke-width=\"1.5\"/>\n",
  )
  buf.write_string("</svg>\n")
  buf.to_string()
}
