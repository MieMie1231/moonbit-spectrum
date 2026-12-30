///|
/// Parse a strict finite IEEE-754 floating-point literal (supporting optional
/// scientific `e`/`E` and Fortran `d`/`D` exponents, rejecting NaN/Inf/garbage).
fn parse_finite_double(
  raw : String,
  line_no : Int32,
) -> Result[Double, SpectrumError] {
  let trimmed = trim_ascii(raw)
  if trimmed.length() == 0 {
    return Err(ParseError(line_no, "empty numeric token"))
  }
  let buf = StringBuilder()
  let mut idx = 0
  let n = trimmed.length()
  let chars = trimmed.to_array()
  if chars[0] == '+' || chars[0] == '-' {
    buf.write_char(chars[0])
    idx = 1
  }
  let mut saw_digit = false
  let mut saw_dot = false
  let mut saw_exp = false
  while idx < n {
    let ch = chars[idx]
    if ch >= '0' && ch <= '9' {
      saw_digit = true
      buf.write_char(ch)
      idx = idx + 1
    } else if ch == '.' && !saw_dot && !saw_exp {
      saw_dot = true
      buf.write_char('.')
      idx = idx + 1
    } else if (ch == 'e' || ch == 'E' || ch == 'd' || ch == 'D') &&
      saw_digit &&
      !saw_exp {
      saw_exp = true
      buf.write_char('e')
      idx = idx + 1
      if idx < n && (chars[idx] == '+' || chars[idx] == '-') {
        buf.write_char(chars[idx])
        idx = idx + 1
      }
      let mut exp_digits = 0
      while idx < n && chars[idx] >= '0' && chars[idx] <= '9' {
        buf.write_char(chars[idx])
        exp_digits = exp_digits + 1
        idx = idx + 1
      }
      if exp_digits == 0 {
        return Err(
          ParseError(line_no, "missing exponent digits in '\{trimmed}'"),
        )
      }
    } else {
      return Err(ParseError(line_no, "invalid numeric literal '\{trimmed}'"))
    }
  }
  if !saw_digit {
    return Err(ParseError(line_no, "invalid numeric literal '\{trimmed}'"))
  }
  let normalized = buf.to_string()
  let parsed = try {
    let v = @string.parse_double(normalized)
    Ok(v)
  } catch {
    err =>
      Err(ParseError(line_no, "failed to parse float '\{trimmed}': \{err}"))
  }
  match parsed {
    Err(e) => Err(e)
    Ok(v) =>
      if v.is_nan() || v.is_inf() {
        Err(ParseError(line_no, "non-finite numeric value '\{trimmed}'"))
      } else {
        Ok(v)
      }
  }
}

///|
fn trim_ascii(s : String) -> String {
  let chars = s.to_array()
  let n = chars.length()
  let mut start = 0
  while start < n && is_ascii_space(chars[start]) {
    start = start + 1
  }
  let mut end = n
  while end > start && is_ascii_space(chars[end - 1]) {
    end = end - 1
  }
  let buf = StringBuilder()
  for i = start; i < end; i = i + 1 {
    buf.write_char(chars[i])
  }
  buf.to_string()
}

///|
fn is_ascii_space(ch : Char) -> Bool {
  ch == ' ' || ch == '\t' || ch == '\r' || ch == '\n'
}

///|
fn to_ascii_upper(s : String) -> String {
  let buf = StringBuilder()
  for ch in s {
    if ch >= 'a' && ch <= 'z' {
      let code = ch.to_int() - 32
      match code.to_char() {
        Some(up) => buf.write_char(up)
        None => buf.write_char(ch)
      }
    } else {
      buf.write_char(ch)
    }
  }
  buf.to_string()
}

///|
fn split_lines(text : String) -> Array[String] {
  let lines : Array[String] = []
  let buf = StringBuilder()
  let chars = text.to_array()
  let n = chars.length()
  let mut i = 0
  while i < n {
    if chars[i] == '\r' {
      lines.push(buf.to_string())
      buf.reset()
      if i + 1 < n && chars[i + 1] == '\n' {
        i = i + 2
      } else {
        i = i + 1
      }
    } else if chars[i] == '\n' {
      lines.push(buf.to_string())
      buf.reset()
      i = i + 1
    } else {
      buf.write_char(chars[i])
      i = i + 1
    }
  }
  lines.push(buf.to_string())
  lines
}

///|
fn split_csv_fields(line : String) -> Array[String] {
  let fields : Array[String] = []
  let buf = StringBuilder()
  for ch in line {
    if ch == ',' {
      fields.push(trim_ascii(buf.to_string()))
      buf.reset()
    } else {
      buf.write_char(ch)
    }
  }
  fields.push(trim_ascii(buf.to_string()))
  fields
}

///|
fn split_directive_kv(comment_body : String) -> (String, String)? {
  let chars = comment_body.to_array()
  let n = chars.length()
  let mut colon = -1
  for i = 0; i < n; i = i + 1 {
    if chars[i] == ':' {
      colon = i
      break
    }
  }
  if colon <= 0 {
    return None
  }
  let kbuf = StringBuilder()
  for i = 0; i < colon; i = i + 1 {
    kbuf.write_char(chars[i])
  }
  let vbuf = StringBuilder()
  for i = colon + 1; i < n; i = i + 1 {
    vbuf.write_char(chars[i])
  }
  let key = to_ascii_upper(trim_ascii(kbuf.to_string()))
  let val = trim_ascii(vbuf.to_string())
  // Only treat single-identifier keys (letters/digits/underscore) as structured directives
  if key.length() == 0 {
    return None
  }
  for ch in key {
    let ok = (ch >= 'A' && ch <= 'Z') || (ch >= '0' && ch <= '9') || ch == '_'
    if !ok {
      return None
    }
  }
  Some((key, val))
}

///|
fn parse_time_unit(
  raw : String,
  line_no : Int32,
) -> Result[TimeUnit, SpectrumError] {
  match to_ascii_upper(trim_ascii(raw)) {
    "S" | "SEC" | "SECOND" | "SECONDS" => Ok(Seconds)
    "MS" | "MSEC" | "MILLISECOND" | "MILLISECONDS" => Ok(Milliseconds)
    "D" | "DAY" | "DAYS" => Ok(Days)
    other =>
      Err(
        ParseError(
          line_no,
          "unsupported TIME_UNIT '\{other}' (supported: s, ms, day)",
        ),
      )
  }
}

///|
fn is_header_token(tok : String) -> Bool {
  let trimmed = trim_ascii(tok)
  if trimmed.length() == 0 {
    return false
  }
  let chars = trimmed.to_array()
  let c0 = chars[0]
  let starts_ident = (c0 >= 'a' && c0 <= 'z') ||
    (c0 >= 'A' && c0 <= 'Z') ||
    c0 == '_'
  if !starts_ident {
    return false
  }
  let upper = to_ascii_upper(trimmed)
  if upper == "NAN" || upper == "INF" || upper == "INFINITY" {
    return false
  }
  true
}

///|
fn is_header_row(fields : Array[String]) -> Bool {
  if fields.length() == 0 {
    return false
  }
  for f in fields {
    if !is_header_token(f) {
      return false
    }
  }
  true
}

///|
/// Parse a CSV time-series payload from raw `Bytes` (UTF-8 / UTF-8 BOM / UTF-16 LE/BE BOM).
pub fn parse_signal_bytes(
  bytes : Bytes,
) -> Result[SignalDataset, SpectrumError] {
  match decode_text_bytes(bytes) {
    Err(e) => Err(e)
    Ok(text) => parse_signal_csv(text)
  }
}

///|
/// Fail-closed parser for CSV spectral time-series files.
///
/// Supported directives (comment lines starting with `#`):
/// - `# NAME: <dataset_name>`
/// - `# TIME_UNIT: s | ms | day` (timestamps scaled internally to SI seconds)
/// - `# FS: <positive_hz>` (required for 1-column signals; cross-checked for uniform 2/3-col signals)
/// - `# DESCRIPTION: ...` / `# NOTE: ...` / `# SOURCE: ...` (informational comments)
///
/// Unknown directive keys (e.g. `# UNIT:`, `# SCALE:`, `# ENDIAN:`, `# MODE:`)
/// fail closed with a 1-based line number so semantic metadata is never silently ignored.
pub fn parse_signal_csv(text : String) -> Result[SignalDataset, SpectrumError] {
  if text.length() > MAX_INPUT_BYTES {
    return Err(SizeLimitExceeded(text.length(), MAX_INPUT_BYTES))
  }
  let lines = split_lines(text)
  let mut name = "signal"
  let mut time_unit : TimeUnit = Seconds
  let mut explicit_unit = false
  let mut declared_fs : Double? = None
  let mut expected_cols = 0
  let mut saw_header = false
  let raw_times : Array[Double] = []
  let values : Array[Double] = []
  let uncertainties : Array[Double] = []
  let mut has_uncertainties = false
  let mut has_explicit_times = false

  for idx = 0; idx < lines.length(); idx = idx + 1 {
    let line_no = idx + 1
    let line = trim_ascii(lines[idx])
    if line.length() == 0 {
      continue
    }
    let chars = line.to_array()
    if chars[0] == '#' {
      let body_buf = StringBuilder()
      for k = 1; k < chars.length(); k = k + 1 {
        body_buf.write_char(chars[k])
      }
      let body = trim_ascii(body_buf.to_string())
      match split_directive_kv(body) {
        None => continue
        Some((key, val)) =>
          match key {
            "NAME" | "TITLE" =>
              if val.length() == 0 {
                return Err(ParseError(line_no, "empty NAME directive"))
              } else {
                name = val
              }
            "TIME_UNIT" =>
              if values.length() > 0 {
                return Err(
                  ParseError(
                    line_no, "TIME_UNIT directive must appear before data rows",
                  ),
                )
              } else {
                match parse_time_unit(val, line_no) {
                  Err(e) => return Err(e)
                  Ok(u) =>
                    if explicit_unit && u != time_unit {
                      return Err(
                        ParseError(
                          line_no, "conflicting duplicate TIME_UNIT directive",
                        ),
                      )
                    } else {
                      time_unit = u
                      explicit_unit = true
                    }
                }
              }
            "FS" | "SAMPLE_RATE" | "SAMPLE_RATE_HZ" =>
              if values.length() > 0 {
                return Err(
                  ParseError(
                    line_no, "FS directive must appear before data rows",
                  ),
                )
              } else {
                match parse_finite_double(val, line_no) {
                  Err(e) => return Err(e)
                  Ok(fs) =>
                    if fs <= 0.0 {
                      return Err(
                        ParseError(
                          line_no,
                          "FS must be strictly positive, got \{fs}",
                        ),
                      )
                    } else {
                      match declared_fs {
                        Some(prev_fs) =>
                          if (prev_fs - fs).abs() > 1.0e-12 * (prev_fs + 1.0) {
                            return Err(
                              ParseError(
                                line_no,
                                "conflicting duplicate FS directive (\{prev_fs} vs \{fs})",
                              ),
                            )
                          }
                        None => declared_fs = Some(fs)
                      }
                    }
                }
              }
            "DESCRIPTION" | "NOTE" | "SOURCE" | "AUTHOR" | "LICENSE" => ()
            other =>
              return Err(
                ParseError(
                  line_no,
                  "unrecognized metadata directive '# \{other}:' (fail-closed: unsupported semantic directives are rejected)",
                ),
              )
          }
      }
      continue
    }
    let fields = split_csv_fields(line)
    let ncols = fields.length()
    if ncols < 1 || ncols > 3 {
      return Err(
        ParseError(
          line_no,
          "expected 1 (y), 2 (t,y), or 3 (t,y,dy) columns, found \{ncols}",
        ),
      )
    }
    if expected_cols == 0 && !saw_header && is_header_row(fields) {
      expected_cols = ncols
      saw_header = true
      continue
    }
    if expected_cols == 0 {
      expected_cols = ncols
    } else if ncols != expected_cols {
      return Err(
        ParseError(
          line_no,
          "inconsistent column count: expected \{expected_cols}, found \{ncols}",
        ),
      )
    }
    if ncols == 1 {
      match parse_finite_double(fields[0], line_no) {
        Err(e) => return Err(e)
        Ok(y) => values.push(y)
      }
    } else if ncols == 2 {
      has_explicit_times = true
      match parse_finite_double(fields[0], line_no) {
        Err(e) => return Err(e)
        Ok(t) =>
          match parse_finite_double(fields[1], line_no) {
            Err(e) => return Err(e)
            Ok(y) => {
              raw_times.push(t)
              values.push(y)
            }
          }
      }
    } else {
      has_explicit_times = true
      has_uncertainties = true
      match parse_finite_double(fields[0], line_no) {
        Err(e) => return Err(e)
        Ok(t) =>
          match parse_finite_double(fields[1], line_no) {
            Err(e) => return Err(e)
            Ok(y) =>
              match parse_finite_double(fields[2], line_no) {
                Err(e) => return Err(e)
                Ok(dy) =>
                  if dy <= 0.0 {
                    return Err(
                      ParseError(
                        line_no,
                        "measurement uncertainty dy must be strictly positive, got \{dy}",
                      ),
                    )
                  } else {
                    raw_times.push(t)
                    values.push(y)
                    uncertainties.push(dy)
                  }
              }
          }
      }
    }
  }

  let n = values.length()
  if n < 2 {
    return Err(
      InvalidInput("signal must contain at least 2 samples, found \{n}"),
    )
  }

  let times_s : Array[Double] = []
  let mut is_uniform = false
  let mut final_fs = declared_fs

  if !has_explicit_times {
    match declared_fs {
      None =>
        return Err(
          InvalidInput(
            "1-column CSV requires '# FS: <hz>' directive so physical frequencies are well-defined",
          ),
        )
      Some(fs) => {
        if explicit_unit && time_unit != Seconds {
          return Err(
            InvalidInput(
              "1-column CSV uses '# FS:' in Hz (1/s) and cannot declare non-second TIME_UNIT '\{time_unit.label()}'",
            ),
          )
        }
        let dt = 1.0 / fs
        for i = 0; i < n; i = i + 1 {
          times_s.push(i.to_double() * dt)
        }
        is_uniform = true
        final_fs = Some(fs)
      }
    }
  } else {
    let scale = time_unit.to_seconds_scale()
    for i = 0; i < n; i = i + 1 {
      let ts = raw_times[i] * scale
      if i > 0 && ts <= times_s[i - 1] {
        return Err(
          InvalidInput(
            "timestamps must be strictly increasing (index \{i}: \{ts} <= \{times_s[i - 1]})",
          ),
        )
      }
      times_s.push(ts)
    }
    let dt0 = times_s[1] - times_s[0]
    let mut sum_dt = 0.0
    for i = 1; i < n; i = i + 1 {
      sum_dt = sum_dt + (times_s[i] - times_s[i - 1])
    }
    let mean_dt = sum_dt / (n - 1).to_double()
    let mut max_rel_dev = 0.0
    for i = 1; i < n; i = i + 1 {
      let dt = times_s[i] - times_s[i - 1]
      let rel = (dt - mean_dt).abs() / mean_dt
      if rel > max_rel_dev {
        max_rel_dev = rel
      }
    }
    is_uniform = dt0 > 0.0 && max_rel_dev <= 1.0e-5
    if is_uniform {
      let inferred_fs = 1.0 / mean_dt
      match declared_fs {
        None => final_fs = Some(inferred_fs)
        Some(fs) => {
          let rel_fs = (fs - inferred_fs).abs() / inferred_fs
          if rel_fs > 1.0e-3 {
            return Err(
              InvalidInput(
                "declared '# FS: \{fs}' contradicts timestamp spacing (inferred \{inferred_fs} Hz)",
              ),
            )
          }
          final_fs = Some(fs)
        }
      }
    }
  }

  Ok({
    name,
    time_unit,
    sample_rate_hz: final_fs,
    times_s,
    values,
    uncertainties: if has_uncertainties {
      Some(uncertainties)
    } else {
      None
    },
    is_uniform,
  })
}
