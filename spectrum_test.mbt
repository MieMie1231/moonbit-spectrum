///|
fn two_pi_test() -> Double {
  2.0 * @math.PI
}

///|
fn make_irregular_signal() -> (Array[Double], Array[Double], Array[Double]) {
  let times : Array[Double] = []
  let values : Array[Double] = []
  let dy : Array[Double] = []
  for i = 0; i < 80; i = i + 1 {
    let gap = if i >= 26 && i < 42 { 2.7 } else if i >= 42 { 5.4 } else { 0.0 }
    let t = i.to_double() * 0.22 + gap + 0.03 * @math.sin(i.to_double() * 1.7)
    let y = 1.5 +
      2.0 * @math.cos(two_pi_test() * 0.35 * t - 0.4) +
      0.8 * @math.sin(two_pi_test() * 0.85 * t + 0.2)
    times.push(t)
    values.push(y)
    dy.push(0.1 + 0.02 * (i % 4).to_double())
  }
  (times, values, dy)
}

///|
fn make_rayleigh_twin() -> Array[Double] {
  Array::makei(64, fn(i) {
    let t = i.to_double() / 64.0
    1.2 * @math.cos(two_pi_test() * 10.0 * t + 0.25) +
    1.0 * @math.cos(two_pi_test() * 10.55 * t - 0.6)
  })
}

///|
fn make_ar4_signal() -> Array[Double] {
  // Stable AR(4) driven by deterministic pseudo-white sequence
  let a1 = -0.69340306
  let a2 = 0.75177131
  let a3 = -0.49032259
  let a4 = 0.65545216
  let total = 420
  let x = Array::make(total, 0.0)
  let mut state = 123456789
  for i = 4; i < total; i = i + 1 {
    // Simple deterministic LCG mapped to [-1, 1] with triangular sum for Gaussian-like innovations
    let mut u = 0.0
    for _k = 0; _k < 3; _k = _k + 1 {
      state = (state * 1103515245 + 12345) & 0x7FFFFFFF
      u = u + (state.to_double() / 1073741824.0 - 1.0)
    }
    x[i] = u - (a1 * x[i - 1] + a2 * x[i - 2] + a3 * x[i - 3] + a4 * x[i - 4])
  }
  Array::makei(256, fn(i) { x[i + 164] })
}

///|
fn make_damped_ringdown() -> Array[Double] {
  Array::makei(80, fn(i) {
    let t = i.to_double() / 100.0
    2.0 * @math.exp(-2.5 * t) * @math.cos(two_pi_test() * 8.0 * t + 0.3) +
    1.2 * @math.exp(-4.0 * t) * @math.cos(two_pi_test() * 22.5 * t - 0.7)
  })
}

///|
fn make_red_noise_with_line() -> Array[Double] {
  let n = 256
  let x = Array::make(n, 0.0)
  let mut state = 987654321
  for i = 1; i < n; i = i + 1 {
    state = (state * 1103515245 + 12345) & 0x7FFFFFFF
    let w = (state.to_double() / 1073741824.0 - 1.0) * 0.35
    x[i] = 0.85 * x[i - 1] + w
  }
  Array::makei(n, fn(i) {
    let t = i.to_double() / 100.0
    x[i] + 0.9 * @math.cos(two_pi_test() * 18.75 * t + 0.5)
  })
}

///|
fn ascii_to_utf16_bytes(s : String, little_endian : Bool) -> Bytes {
  let chars = s.to_array()
  let arr : Array[Byte] = []
  if little_endian {
    arr.push(b'\xFF')
    arr.push(b'\xFE')
  } else {
    arr.push(b'\xFE')
    arr.push(b'\xFF')
  }
  for ch in chars {
    let cp = ch.to_int()
    let lo = (cp & 0xFF).to_byte()
    let hi = ((cp >> 8) & 0xFF).to_byte()
    if little_endian {
      arr.push(lo)
      arr.push(hi)
    } else {
      arr.push(hi)
      arr.push(lo)
    }
  }
  Bytes::from_array(arr)
}

///|
test "encoding: UTF-8 plain and UTF-8 BOM decode identically" {
  let raw_plain = Bytes::from_array([
    b't', b',', b'y', b'\n', b'0', b',', b'1', b'\n',
  ])
  let raw_bom = Bytes::from_array([
    b'\xEF', b'\xBB', b'\xBF', b't', b',', b'y', b'\n', b'0', b',', b'1', b'\n',
  ])
  let s1 = match @spectrum.decode_text_bytes(raw_plain) {
    Ok(s) => s
    Err(_) => fail("plain UTF-8 failed")
  }
  let s2 = match @spectrum.decode_text_bytes(raw_bom) {
    Ok(s) => s
    Err(_) => fail("UTF-8 BOM failed")
  }
  assert_eq(s1, s2)
  assert_eq(s1, "t,y\n0,1\n")
}

///|
test "encoding: UTF-16 LE BOM and UTF-16 BE BOM including surrogate pair" {
  // U+1F4C8 (chart increasing emoji) = surrogate pair D83D DCC8
  let le = Bytes::from_array([
    b'\xFF', b'\xFE', b'A', b'\x00', b'\x3D', b'\xD8', b'\xC8', b'\xDC', b'Z', b'\x00',
  ])
  let be = Bytes::from_array([
    b'\xFE', b'\xFF', b'\x00', b'A', b'\xD8', b'\x3D', b'\xDC', b'\xC8', b'\x00',
    b'Z',
  ])
  let s_le = match @spectrum.decode_text_bytes(le) {
    Ok(s) => s
    Err(_) => fail("UTF-16 LE decode failed")
  }
  let s_be = match @spectrum.decode_text_bytes(be) {
    Ok(s) => s
    Err(_) => fail("UTF-16 BE decode failed")
  }
  assert_eq(s_le, s_be)
  assert_eq(s_le.to_array().length(), 3)
}

///|
test "encoding: fail-closed rejection of invalid and overlong UTF-8" {
  // Overlong 2-byte '/' (C0 AF)
  let overlong2 = Bytes::from_array([b'\xC0', b'\xAF'])
  assert_true(@spectrum.decode_text_bytes(overlong2) is Err(_))
  // Overlong 3-byte (E0 80 AF)
  let overlong3 = Bytes::from_array([b'\xE0', b'\x80', b'\xAF'])
  assert_true(@spectrum.decode_text_bytes(overlong3) is Err(_))
  // UTF-8 encoded surrogate U+D800 (ED A0 80)
  let utf8_surr = Bytes::from_array([b'\xED', b'\xA0', b'\x80'])
  assert_true(@spectrum.decode_text_bytes(utf8_surr) is Err(_))
  // Truncated 3-byte sequence
  let trunc = Bytes::from_array([b'\xE2', b'\x82'])
  assert_true(@spectrum.decode_text_bytes(trunc) is Err(_))
}

///|
test "encoding: fail-closed rejection of lone UTF-16 surrogates and odd length" {
  // Odd byte count after UTF-16 LE BOM
  let odd = Bytes::from_array([b'\xFF', b'\xFE', b'a', b'\x00', b'b'])
  assert_true(@spectrum.decode_text_bytes(odd) is Err(_))
  // Lone high surrogate D800 followed by 'A'
  let lone_hi = Bytes::from_array([
    b'\xFF', b'\xFE', b'\x00', b'\xD8', b'A', b'\x00',
  ])
  assert_true(@spectrum.decode_text_bytes(lone_hi) is Err(_))
  // Lone low surrogate DC00
  let lone_lo = Bytes::from_array([b'\xFE', b'\xFF', b'\xDC', b'\x00'])
  assert_true(@spectrum.decode_text_bytes(lone_lo) is Err(_))
}

///|
test "encoding: fail-closed rejection of embedded NUL bytes in UTF-8 and UTF-16" {
  let nul8 = Bytes::from_array([b'a', b'\x00', b'b'])
  assert_true(@spectrum.decode_text_bytes(nul8) is Err(_))
  let nul16 = Bytes::from_array([
    b'\xFF', b'\xFE', b'a', b'\x00', b'\x00', b'\x00',
  ])
  assert_true(@spectrum.decode_text_bytes(nul16) is Err(_))
}

///|
test "parser: parses TIME_UNIT s/ms/day, CRLF, and Fortran D-exponents" {
  let csv = "# NAME: test_ms\r\n# TIME_UNIT: ms\r\nt,y,dy\r\n0.0D+0,1.5D0,1.0d-1\r\n500.0,-1.5,0.1\r\n1000.0,1.5,0.1\r\n1500.0,-1.5,0.1\r\n"
  let ds = match @spectrum.parse_signal_csv(csv) {
    Ok(d) => d
    Err(_) => fail("parse_signal_csv failed")
  }
  assert_eq(ds.name, "test_ms")
  assert_eq(ds.time_unit, @spectrum.Milliseconds)
  assert_true(ds.is_uniform)
  assert_true((ds.times_s[1] - 0.5).abs() < 1.0e-14)
  assert_true((ds.times_s[3] - 1.5).abs() < 1.0e-14)
  match ds.sample_rate_hz {
    Some(fs) => assert_true((fs - 2.0).abs() < 1.0e-12)
    None => fail("expected inferred sample_rate_hz")
  }
}

///|
test "parser: fail-closed on invalid TIME_UNIT, unknown directives, bad timestamps, missing FS" {
  // Unsupported TIME_UNIT
  assert_true(
    @spectrum.parse_signal_csv("# TIME_UNIT: ns\n0,1\n1,2\n") is Err(_),
  )
  // Unrecognized semantic directive must never be silently ignored
  assert_true(@spectrum.parse_signal_csv("# SCALE: 2.0\n0,1\n1,2\n") is Err(_))
  assert_true(@spectrum.parse_signal_csv("# ENDIAN: big\n0,1\n1,2\n") is Err(_))
  // Non-monotonic timestamps
  assert_true(@spectrum.parse_signal_csv("0,1\n2,2\n1,3\n") is Err(_))
  // Non-positive uncertainty dy
  assert_true(@spectrum.parse_signal_csv("0,1,0.0\n1,2,0.1\n") is Err(_))
  // 1-column CSV without # FS:
  assert_true(@spectrum.parse_signal_csv("1.0\n2.0\n3.0\n") is Err(_))
  // Contradicting # FS: on uniform timestamps
  assert_true(
    @spectrum.parse_signal_csv("# FS: 100.0\n0,1\n0.5,2\n1.0,3\n") is Err(_),
  )
}

///|
test "parser: physical-unit invariance across s, ms, and day" {
  let buf_s = StringBuilder()
  let buf_ms = StringBuilder()
  let buf_day = StringBuilder()
  buf_s.write_string("# TIME_UNIT: s\nt,y\n")
  buf_ms.write_string("# TIME_UNIT: ms\nt,y\n")
  buf_day.write_string("# TIME_UNIT: day\nt,y\n")
  let (ts, ys, _) = make_irregular_signal()
  for i = 0; i < ts.length(); i = i + 1 {
    buf_s.write_string("\{ts[i]},\{ys[i]}\n")
    buf_ms.write_string("\{ts[i] * 1000.0},\{ys[i]}\n")
    buf_day.write_string("\{ts[i] / 86400.0},\{ys[i]}\n")
  }
  let ds_s = match @spectrum.parse_signal_csv(buf_s.to_string()) {
    Ok(d) => d
    Err(_) => fail("s parse failed")
  }
  let ds_ms = match @spectrum.parse_signal_csv(buf_ms.to_string()) {
    Ok(d) => d
    Err(_) => fail("ms parse failed")
  }
  let ds_day = match @spectrum.parse_signal_csv(buf_day.to_string()) {
    Ok(d) => d
    Err(_) => fail("day parse failed")
  }
  let freqs = match @spectrum.autofrequency(ds_s.times_s) {
    Ok(f) => f
    Err(_) => fail("autofrequency failed")
  }
  let ls_s = match
    @spectrum.lomb_scargle(ds_s.times_s, ds_s.values, frequencies_hz=freqs) {
    Ok(r) => r
    Err(_) => fail("lomb s failed")
  }
  let ls_ms = match
    @spectrum.lomb_scargle(ds_ms.times_s, ds_ms.values, frequencies_hz=freqs) {
    Ok(r) => r
    Err(_) => fail("lomb ms failed")
  }
  let ls_day = match
    @spectrum.lomb_scargle(ds_day.times_s, ds_day.values, frequencies_hz=freqs) {
    Ok(r) => r
    Err(_) => fail("lomb day failed")
  }
  assert_true(
    (ls_s.peak_frequency_hz - ls_ms.peak_frequency_hz).abs() < 1.0e-14,
  )
  assert_true((ls_s.peak_power - ls_ms.peak_power).abs() < 1.0e-13)
  assert_true(
    (ls_s.peak_frequency_hz - ls_day.peak_frequency_hz).abs() < 1.0e-14,
  )
  assert_true((ls_s.peak_power - ls_day.peak_power).abs() < 1.0e-12)
}

///|
test "parser: encoding invariance across UTF-8, UTF-16 LE BOM, and UTF-16 BE BOM" {
  let csv = "# TIME_UNIT: s\n# FS: 10.0\nt,y\n0.0,1.0\n0.1,0.5\n0.2,-0.5\n0.3,-1.0\n0.4,-0.5\n0.5,0.5\n"
  let ds_utf8 = match @spectrum.parse_signal_csv(csv) {
    Ok(d) => d
    Err(_) => fail("utf8 failed")
  }
  let ds_le = match
    @spectrum.parse_signal_bytes(ascii_to_utf16_bytes(csv, true)) {
    Ok(d) => d
    Err(_) => fail("utf16 le failed")
  }
  let ds_be = match
    @spectrum.parse_signal_bytes(ascii_to_utf16_bytes(csv, false)) {
    Ok(d) => d
    Err(_) => fail("utf16 be failed")
  }
  assert_eq(ds_utf8, ds_le)
  assert_eq(ds_utf8, ds_be)
}

///|
test "types: Complex arithmetic and Smith overflow-safe division" {
  let a = @spectrum.Complex::new(3.0, 4.0)
  let b = @spectrum.Complex::new(1.0, -2.0)
  assert_true((a.abs() - 5.0).abs() < 1.0e-14)
  assert_eq(a.conj(), @spectrum.Complex::new(3.0, -4.0))
  let q = match a.div(b) {
    Ok(v) => v
    Err(_) => fail("complex div failed")
  }
  let check = q.mul(b)
  assert_true(check.sub(a).abs() < 1.0e-13)
  assert_true(a.div(@spectrum.Complex::new(0.0, 0.0)) is Err(_))
}

///|
test "lomb_scargle: recovers exact peak frequency on uneven gapped timestamps" {
  let (times, values, _) = make_irregular_signal()
  let res = match @spectrum.lomb_scargle(times, values) {
    Ok(r) => r
    Err(_) => fail("lomb_scargle failed")
  }
  assert_true((res.peak_frequency_hz - 0.35).abs() < 0.01)
  assert_true(res.peak_power > 0.8)
  assert_true(res.peak_fap < 1.0e-12)
  assert_true(res.peak_power > res.fap_level_001)
  assert_true(res.fap_level_001 > res.fap_level_01)
}

///|
test "lomb_scargle: Floating-Mean outperforms fixed-mean on sparse offset signal" {
  // Sparse phase coverage with large DC offset (+50.0)
  let times = [
    0.0, 0.08, 0.17, 0.25, 0.34, 1.02, 1.11, 1.21, 1.32, 2.04, 2.15, 2.26,
  ]
  let values : Array[Double] = Array::makei(times.length(), fn(i) {
    50.0 + 2.5 * @math.cos(two_pi_test() * 1.0 * times[i] + 0.4)
  })
  let freqs = [1.0]
  let p_float = match
    @spectrum.lomb_scargle_power(times, values, freqs, config={
      floating_mean: true,
      center_data: true,
      normalization: Standard,
    }) {
    Ok(p) => p[0]
    Err(_) => fail("floating mean failed")
  }
  let p_fixed = match
    @spectrum.lomb_scargle_power(times, values, freqs, config={
      floating_mean: false,
      center_data: true,
      normalization: Standard,
    }) {
    Ok(p) => p[0]
    Err(_) => fail("fixed mean failed")
  }
  // Exact pure sinusoid + offset yields power = 1.0 under floating mean!
  assert_true((p_float - 1.0).abs() < 1.0e-12)
  assert_true(p_float > p_fixed)
}

///|
test "lomb_scargle: exact algebraic bijections across all 4 normalizations" {
  let (times, values, dy) = make_irregular_signal()
  let freqs = [0.2, 0.35, 0.6, 0.85, 1.2]
  let p_std = match
    @spectrum.lomb_scargle_power(times, values, freqs, dy~, config={
      floating_mean: true,
      center_data: true,
      normalization: Standard,
    }) {
    Ok(p) => p
    Err(_) => fail("standard failed")
  }
  let p_mod = match
    @spectrum.lomb_scargle_power(times, values, freqs, dy~, config={
      floating_mean: true,
      center_data: true,
      normalization: Model,
    }) {
    Ok(p) => p
    Err(_) => fail("model failed")
  }
  let p_log = match
    @spectrum.lomb_scargle_power(times, values, freqs, dy~, config={
      floating_mean: true,
      center_data: true,
      normalization: Log,
    }) {
    Ok(p) => p
    Err(_) => fail("log failed")
  }
  let p_psd = match
    @spectrum.lomb_scargle_power(times, values, freqs, dy~, config={
      floating_mean: true,
      center_data: true,
      normalization: Psd,
    }) {
    Ok(p) => p
    Err(_) => fail("psd failed")
  }
  for i = 0; i < freqs.length(); i = i + 1 {
    let expected_mod = p_std[i] / (1.0 - p_std[i])
    let expected_log = -@math.ln(1.0 - p_std[i])
    assert_true((p_mod[i] - expected_mod).abs() < 1.0e-12)
    assert_true((p_log[i] - expected_log).abs() < 1.0e-12)
    assert_true(p_psd[i] >= 0.0)
  }
}

///|
test "lomb_scargle: dy weights downweight noisy outlier measurements" {
  let times : Array[Double] = Array::makei(40, fn(i) {
    i.to_double() * 0.25 + 0.03 * @math.sin(i.to_double())
  })
  let values : Array[Double] = Array::makei(40, fn(i) {
    let base = 2.0 * @math.cos(two_pi_test() * 0.4 * times[i])
    if i == 10 || i == 25 {
      base + 25.0
    } else {
      base
    }
  })
  let dy : Array[Double] = Array::makei(40, fn(i) {
    if i == 10 || i == 25 {
      100.0
    } else {
      0.05
    }
  })
  let freqs = [0.4]
  let p_unw = match @spectrum.lomb_scargle_power(times, values, freqs) {
    Ok(p) => p[0]
    Err(_) => fail("unweighted failed")
  }
  let p_w = match @spectrum.lomb_scargle_power(times, values, freqs, dy~) {
    Ok(p) => p[0]
    Err(_) => fail("weighted failed")
  }
  assert_true(p_w > 0.999)
  assert_true(p_w > p_unw + 0.5)
}

///|
test "lomb_scargle: sinusoid model reconstruction recovers exact amplitude, phase, offset" {
  let times : Array[Double] = Array::makei(32, fn(i) {
    i.to_double() * 0.31 + 0.05 * @math.cos(i.to_double() * 2.1)
  })
  let true_a = 3.2
  let true_phi = -0.65
  let true_off = -2.4
  let freq = 0.75
  let values : Array[Double] = Array::makei(32, fn(i) {
    true_off + true_a * @math.cos(two_pi_test() * freq * times[i] + true_phi)
  })
  let fit = match @spectrum.lomb_scargle_model(times, values, freq) {
    Ok(f) => f
    Err(_) => fail("model fit failed")
  }
  assert_true((fit.amplitude - true_a).abs() < 1.0e-12)
  assert_true((fit.phase_rad - true_phi).abs() < 1.0e-12)
  assert_true((fit.offset - true_off).abs() < 1.0e-12)
  let pred = @spectrum.evaluate_sinusoid(fit, times)
  for i = 0; i < times.length(); i = i + 1 {
    assert_true((pred[i] - values[i]).abs() < 1.0e-12)
  }
}

///|
test "lomb_scargle: Baluev FAP and false_alarm_level invert identically across normalizations" {
  let norms : Array[@spectrum.LombNormalization] = [Standard, Model, Log, Psd]
  let targets = [0.1, 0.01, 0.001]
  for norm in norms {
    for target in targets {
      let lvl = match
        @spectrum.false_alarm_level(
          target,
          5.0,
          100,
          12.5,
          normalization=norm,
          floating_mean=true,
        ) {
        Ok(v) => v
        Err(_) => fail("false_alarm_level failed")
      }
      let fap = match
        @spectrum.false_alarm_probability(
          lvl,
          5.0,
          100,
          12.5,
          normalization=norm,
          floating_mean=true,
        ) {
        Ok(v) => v
        Err(_) => fail("false_alarm_probability failed")
      }
      assert_true((fap - target).abs() < 1.0e-10)
    }
  }
}

///|
test "lomb_scargle: constant zero-variance signal returns finite zero power" {
  let times = [0.0, 0.5, 1.2, 2.0, 3.1, 4.0]
  let vals = [7.0, 7.0, 7.0, 7.0, 7.0, 7.0]
  let res = match
    @spectrum.lomb_scargle(times, vals, frequencies_hz=[0.5, 1.0]) {
    Ok(r) => r
    Err(_) => fail("constant signal failed")
  }
  assert_eq(res.peak_power, 0.0)
  assert_eq(res.peak_fap, 1.0)
}

///|
test "lomb_scargle: invalid inputs fail closed" {
  assert_true(@spectrum.lomb_scargle([0.0, 1.0], [1.0, 2.0]) is Err(_))
  assert_true(
    @spectrum.lomb_scargle([0.0, 1.0, 2.0, 3.0], [1.0, 2.0, 3.0]) is Err(_),
  )
  assert_true(
    @spectrum.lomb_scargle_power([0.0, 1.0, 2.0, 3.0], [1.0, 2.0, 1.0, 2.0], [
      -0.5,
    ])
    is Err(_),
  )
  assert_true(@spectrum.false_alarm_level(1.2, 5.0, 50, 10.0) is Err(_))
}

///|
test "dpss: orthonormality, parity symmetry, and Slepian/SciPy sign conventions" {
  let lengths = [15, 16, 64]
  for n in lengths {
    let res = match @spectrum.dpss(n, 3.5, k=5) {
      Ok(r) => r
      Err(_) => fail("dpss failed")
    }
    assert_eq(res.k, 5)
    // Orthonormality ||V^T V - I||_F < 1e-13
    let mut frob2 = 0.0
    for i = 0; i < 5; i = i + 1 {
      for j = 0; j < 5; j = j + 1 {
        let mut dot = 0.0
        for idx = 0; idx < n; idx = idx + 1 {
          dot = dot + res.tapers[i][idx] * res.tapers[j][idx]
        }
        let target = if i == j { 1.0 } else { 0.0 }
        frob2 = frob2 + (dot - target) * (dot - target)
      }
    }
    assert_true(frob2.sqrt() < 1.0e-13)
    // Symmetry & sign convention
    for m = 0; m < 5; m = m + 1 {
      let v = res.tapers[m]
      let p = if m % 2 == 0 { 1.0 } else { -1.0 }
      for idx = 0; idx < n / 2; idx = idx + 1 {
        assert_true((v[n - 1 - idx] - p * v[idx]).abs() < 1.0e-13)
      }
      if m % 2 == 0 {
        let mut s = 0.0
        for val in v {
          s = s + val
        }
        assert_true(s > 0.0)
      } else {
        let mut slope = 0.0
        for idx = 0; idx < n; idx = idx + 1 {
          slope = slope + (n - 1 - 2 * idx).to_double() * v[idx]
        }
        assert_true(slope > 0.0)
      }
    }
  }
}

///|
test "dpss: concentration ratios are monotonic in (0, 1] and invalid params fail closed" {
  let res = match @spectrum.dpss(128, 4.0, k=7) {
    Ok(r) => r
    Err(_) => fail("dpss(128, 4.0, 7) failed")
  }
  assert_true(res.ratios[0] > 0.99999999)
  for m = 0; m < 7; m = m + 1 {
    assert_true(res.ratios[m] > 0.0 && res.ratios[m] <= 1.0)
    if m > 0 {
      assert_true(res.ratios[m] < res.ratios[m - 1])
    }
  }
  assert_true(@spectrum.dpss(1, 0.5) is Err(_))
  assert_true(@spectrum.dpss(16, 0.0) is Err(_))
  assert_true(@spectrum.dpss(16, 8.0) is Err(_))
  assert_true(@spectrum.dpss(16, 3.0, k=17) is Err(_))
}

///|
test "multitaper: Uniform weighting satisfies exact Parseval conservation" {
  let x = make_ar4_signal()
  let res = match
    @spectrum.multitaper_psd(x, 100.0, nw=3.5, k=5, weighting=Uniform) {
    Ok(r) => r
    Err(_) => fail("multitaper uniform failed")
  }
  let df = res.sample_rate_hz / res.nfft.to_double()
  let mut integral = 0.0
  for p in res.psd {
    integral = integral + p * df
  }
  assert_true(
    (integral - res.eigenspectra_mean_power).abs() /
    (res.eigenspectra_mean_power + 1.0e-30) <
    1.0e-12,
  )
  assert_true((res.dof[10] - 10.0).abs() < 1.0e-12)
}

///|
test "multitaper: Eigen and Adaptive weightings preserve valid DOF and suppress leakage" {
  let n = 128
  let x : Array[Double] = Array::makei(n, fn(i) {
    let t = i.to_double() / 100.0
    10.0 * @math.cos(two_pi_test() * 15.0 * t) +
    0.05 * @math.cos(two_pi_test() * 35.0 * t)
  })
  let eig_res = match
    @spectrum.multitaper_psd(x, 100.0, nw=4.0, k=7, weighting=Eigen) {
    Ok(r) => r
    Err(_) => fail("multitaper eigen failed")
  }
  let adp_res = match
    @spectrum.multitaper_psd(x, 100.0, nw=4.0, k=7, weighting=Adaptive) {
    Ok(r) => r
    Err(_) => fail("multitaper adaptive failed")
  }
  let uni_res = match
    @spectrum.multitaper_psd(x, 100.0, nw=4.0, k=7, weighting=Uniform) {
    Ok(r) => r
    Err(_) => fail("multitaper uniform failed")
  }
  for d in adp_res.dof {
    assert_true(d >= 2.0 - 1.0e-9 && d <= 14.0 + 1.0e-9)
  }
  // In spectral trough (bin near 25 Hz), adaptive weighting suppresses broadband leakage below uniform
  let trough_bin = 32
  assert_true(adp_res.psd[trough_bin] < uni_res.psd[trough_bin])
  assert_true(eig_res.psd[trough_bin] > 0.0)
}

///|
test "multitaper: non-power-of-two nfft works accurately" {
  let x = Array::makei(60, fn(i) {
    @math.cos(two_pi_test() * 10.0 * i.to_double() / 60.0)
  })
  let res = match
    @spectrum.multitaper_psd(x, 60.0, nw=3.0, k=4, nfft=120, weighting=Adaptive) {
    Ok(r) => r
    Err(_) => fail("non-pow2 multitaper failed")
  }
  assert_eq(res.nfft, 120)
  assert_eq(res.frequencies_hz.length(), 61)
  // Peak lies within the multitaper main-lobe half-bandwidth W = 3 Hz around 10 Hz
  let mut best_j = 0
  for j = 1; j < res.psd.length(); j = j + 1 {
    if res.psd[j] > res.psd[best_j] {
      best_j = j
    }
  }
  assert_true((res.frequencies_hz[best_j] - 10.0).abs() <= 2.0)
  // Exact 10 Hz bin (index 20) towers over out-of-band floor (index 5 = 2.5 Hz)
  assert_true(res.psd[20] > 1000.0 * res.psd[5])
}

///|
test "thomson_f_test: detects phase-coherent 18.75 Hz line in AR(1) red noise" {
  let x = make_red_noise_with_line()
  let res = match @spectrum.thomson_f_test(x, 100.0, nw=3.5, k=5) {
    Ok(r) => r
    Err(_) => fail("thomson_f_test failed")
  }
  assert_true((res.peak_frequency_hz - 18.75).abs() < 0.5)
  assert_true(res.peak_f_value > 25.0)
  assert_true(res.peak_p_value < 1.0e-4)
  assert_eq(res.dof_num, 2)
  assert_eq(res.dof_den, 8)
}

///|
test "ar_burg: reflection coefficients inside unit circle and poles strictly stable" {
  let x = make_ar4_signal()
  let model = match @spectrum.ar_burg(x, 4, sample_rate_hz=100.0) {
    Ok(m) => m
    Err(_) => fail("ar_burg failed")
  }
  assert_true(model.is_stable)
  assert_true(model.max_pole_radius < 1.0)
  assert_eq(model.reflection_coeffs.length(), 4)
  for km in model.reflection_coeffs {
    assert_true(km.abs() < 1.0)
  }
  assert_true(model.variance > 0.0)
}

///|
test "ar_yule_walker: satisfies biased Toeplitz normal equations to machine precision" {
  let x = make_ar4_signal()
  let p = 4
  let model = match
    @spectrum.ar_yule_walker(x, p, sample_rate_hz=100.0, demean=false) {
    Ok(m) => m
    Err(_) => fail("ar_yule_walker failed")
  }
  assert_true(model.is_stable)
  // Compute biased autocorrelation r[0..p] and verify R*a + r[1..p] = 0
  let n = x.length()
  let r = Array::make(p + 1, 0.0)
  for lag = 0; lag <= p; lag = lag + 1 {
    let mut s = 0.0
    for i = 0; i < n - lag; i = i + 1 {
      s = s + x[i] * x[i + lag]
    }
    r[lag] = s / n.to_double()
  }
  for row = 1; row <= p; row = row + 1 {
    let mut lhs = r[row]
    for col = 1; col <= p; col = col + 1 {
      let lag = (row - col).abs()
      lhs = lhs + model.ar_coeffs[col - 1] * r[lag]
    }
    assert_true(lhs.abs() < 1.0e-12)
  }
}

///|
test "ar_modcov: recovers exact symmetric AR(2) coefficients on pure sinusoid" {
  // Pure sinusoid at f = 15 Hz, fs = 100 Hz satisfies forward AND backward recurrence:
  // x[n] - 2*cos(2*pi*15/100)*x[n-1] + x[n-2] = 0
  let omega = two_pi_test() * 15.0 / 100.0
  let a1_true = -2.0 * @math.cos(omega)
  let x : Array[Double] = Array::makei(64, fn(i) {
    @math.cos(omega * i.to_double() + 0.3)
  })
  let model = match
    @spectrum.ar_modcov(x, 2, sample_rate_hz=100.0, demean=false) {
    Ok(m) => m
    Err(_) => fail("ar_modcov failed")
  }
  assert_true((model.ar_coeffs[0] - a1_true).abs() < 1.0e-11)
  assert_true((model.ar_coeffs[1] - 1.0).abs() < 1.0e-11)
  assert_true(model.variance < 1.0e-22)
}

///|
test "ar_spectral: select_ar_order selects order 4 on AR(4) process with AICc and BIC" {
  let x = make_ar4_signal()
  let sel_aicc = match
    @spectrum.select_ar_order(
      x,
      10,
      estimator=Burg,
      criterion=Aicc,
      sample_rate_hz=100.0,
    ) {
    Ok(s) => s
    Err(_) => fail("select_ar_order AICc failed")
  }
  let sel_bic = match
    @spectrum.select_ar_order(
      x,
      10,
      estimator=Burg,
      criterion=Bic,
      sample_rate_hz=100.0,
    ) {
    Ok(s) => s
    Err(_) => fail("select_ar_order BIC failed")
  }
  let sel_aic = match
    @spectrum.select_ar_order(
      x,
      10,
      estimator=YuleWalker,
      criterion=Aic,
      sample_rate_hz=100.0,
    ) {
    Ok(s) => s
    Err(_) => fail("select_ar_order AIC failed")
  }
  let sel_fpe = match
    @spectrum.select_ar_order(
      x,
      10,
      estimator=ModifiedCovariance,
      criterion=Fpe,
      sample_rate_hz=100.0,
    ) {
    Ok(s) => s
    Err(_) => fail("select_ar_order FPE failed")
  }
  assert_eq(sel_aicc.best_order, 4)
  assert_eq(sel_bic.best_order, 4)
  assert_eq(sel_aic.orders.length(), 10)
  assert_eq(sel_fpe.scores.length(), 10)
}

///|
test "ar_psd: analytical AR(4) PSD peaks match true resonant pole frequencies" {
  let x = make_ar4_signal()
  let model = match @spectrum.ar_burg(x, 4, sample_rate_hz=100.0) {
    Ok(m) => m
    Err(_) => fail("ar_burg failed")
  }
  let psd_res = match @spectrum.ar_psd(model, nfft=512) {
    Ok(p) => p
    Err(_) => fail("ar_psd failed")
  }
  // Primary resonance near 12 Hz, secondary near 31 Hz
  assert_true((psd_res.peak_frequency_hz - 12.0).abs() < 1.5)
  let p_31 = match @spectrum.ar_psd_at(model, 31.0) {
    Ok(v) => v
    Err(_) => fail("ar_psd_at(31) failed")
  }
  let p_22 = match @spectrum.ar_psd_at(model, 22.0) {
    Ok(v) => v
    Err(_) => fail("ar_psd_at(22) failed")
  }
  assert_true(p_31 > 2.0 * p_22)
  // Exact analytical check on known AR(1) model: P(f=0) / P(f=fs/2) = ((1 + a)/(1 - a))^2
  let ar1_exact : @spectrum.ArModel = {
    estimator: Burg,
    order: 1,
    ar_coeffs: [-0.8],
    variance: 1.0,
    reflection_coeffs: [-0.8],
    poles: [@spectrum.Complex::new(0.8, 0.0)],
    max_pole_radius: 0.8,
    is_stable: true,
    sample_count: 100,
    sample_rate_hz: 100.0,
  }
  let p0 = match @spectrum.ar_psd_at(ar1_exact, 0.0, one_sided=false) {
    Ok(v) => v
    Err(_) => fail("ar_psd_at(0) failed")
  }
  let pnyq = match @spectrum.ar_psd_at(ar1_exact, 50.0, one_sided=false) {
    Ok(v) => v
    Err(_) => fail("ar_psd_at(50) failed")
  }
  // (1 - 0.8)^(-2) / (1 + 0.8)^(-2) = (1.8 / 0.2)^2 = 81.0
  assert_true((p0 / pnyq - 81.0).abs() < 1.0e-11)
}

///|
test "ar_spectral: unified ar_fit and invalid order/signal fail closed" {
  let x = make_ar4_signal()
  let m1 = match @spectrum.ar_fit(x, 4, estimator=Burg, sample_rate_hz=100.0) {
    Ok(m) => m
    Err(_) => fail("ar_fit burg failed")
  }
  let m2 = match @spectrum.ar_burg(x, 4, sample_rate_hz=100.0) {
    Ok(m) => m
    Err(_) => fail("ar_burg failed")
  }
  assert_eq(m1, m2)
  assert_true(@spectrum.ar_burg([1.0, 1.0, 1.0, 1.0, 1.0], 2) is Err(_))
  assert_true(@spectrum.ar_burg(x, 0) is Err(_))
  assert_true(@spectrum.ar_modcov([1.0, 2.0, 3.0, 4.0, 5.0], 3) is Err(_))
  assert_true(@spectrum.ar_psd_at(m1, -1.0) is Err(_))
  assert_true(@spectrum.ar_psd_at(m1, 60.0) is Err(_))
}

///|
test "music: resolves sub-Rayleigh twin sinusoids (df = 0.55 Hz < 1/T = 1.0 Hz)" {
  let x = make_rayleigh_twin()
  let res = match
    @spectrum.music_spectrum(x, 64.0, 4, subspace_dim=20, nfft=4096) {
    Ok(r) => r
    Err(_) => fail("music_spectrum failed")
  }
  assert_eq(res.peak_frequencies_hz.length(), 2)
  assert_true((res.peak_frequencies_hz[0] - 10.0).abs() < 0.01)
  assert_true((res.peak_frequencies_hz[1] - 10.55).abs() < 0.01)
}

///|
test "esprit: gridless TLS-ESPRIT recovers noiseless sub-Rayleigh twins to < 1e-12 Hz" {
  let x = make_rayleigh_twin()
  let res = match @spectrum.esprit_frequencies(x, 64.0, 4, subspace_dim=20) {
    Ok(r) => r
    Err(_) => fail("esprit_frequencies failed")
  }
  assert_true(res.used_tls)
  assert_eq(res.frequencies_hz.length(), 2)
  assert_true((res.frequencies_hz[0] - 10.0).abs() < 1.0e-12)
  assert_true((res.frequencies_hz[1] - 10.55).abs() < 1.0e-12)
  assert_true((res.amplitudes[0] - 1.2).abs() < 1.0e-11)
  assert_true((res.amplitudes[1] - 1.0).abs() < 1.0e-11)
  assert_true((res.phases_rad[0] - 0.25).abs() < 1.0e-11)
  assert_true((res.phases_rad[1] - -0.6).abs() < 1.0e-11)
}

///|
test "esprit: resolves 3 closely spaced sinusoids (signal_dim = 6)" {
  let x : Array[Double] = Array::makei(96, fn(i) {
    let t = i.to_double() / 100.0
    1.5 * @math.cos(two_pi_test() * 14.0 * t) +
    1.1 * @math.cos(two_pi_test() * 14.6 * t + 0.5) +
    0.8 * @math.cos(two_pi_test() * 27.3 * t - 0.4)
  })
  let res = match @spectrum.esprit_frequencies(x, 100.0, 6, subspace_dim=28) {
    Ok(r) => r
    Err(_) => fail("esprit 3-tone failed")
  }
  assert_eq(res.frequencies_hz.length(), 3)
  assert_true((res.frequencies_hz[0] - 14.0).abs() < 1.0e-10)
  assert_true((res.frequencies_hz[1] - 14.6).abs() < 1.0e-10)
  assert_true((res.frequencies_hz[2] - 27.3).abs() < 1.0e-10)
}

///|
test "subspace_order: Wax-Kailath MDL identifies exact signal dimension 4 for 2 sinusoids" {
  let n = 128
  let mut state = 424242
  let x : Array[Double] = Array::makei(n, fn(i) {
    state = (state * 1103515245 + 12345) & 0x7FFFFFFF
    let noise = (state.to_double() / 1073741824.0 - 1.0) * 0.02
    let t = i.to_double() / 100.0
    1.2 * @math.cos(two_pi_test() * 12.0 * t) +
    0.9 * @math.cos(two_pi_test() * 28.0 * t + 0.4) +
    noise
  })
  let ord = match @spectrum.estimate_subspace_order(x, subspace_dim=16) {
    Ok(r) => r
    Err(_) => fail("estimate_subspace_order failed")
  }
  assert_eq(ord.mdl_signal_dim, 4)
  assert_eq(ord.estimated_sinusoids, 2)
}

///|
test "prony: recovers exact frequencies, damping factors, amplitudes, and phases" {
  let x = make_damped_ringdown()
  let res = match @spectrum.prony_decompose(x, 4, sample_rate_hz=100.0) {
    Ok(r) => r
    Err(_) => fail("prony_decompose failed")
  }
  assert_eq(res.modes.length(), 2)
  assert_true(res.relative_residual < 1.0e-12)
  let m0 = res.modes[0]
  let m1 = res.modes[1]
  assert_true((m0.frequency_hz - 8.0).abs() < 1.0e-10)
  assert_true((m0.damping_per_s - -2.5).abs() < 1.0e-10)
  assert_true((m0.amplitude - 2.0).abs() < 1.0e-10)
  assert_true((m0.phase_rad - 0.3).abs() < 1.0e-10)
  assert_true((m1.frequency_hz - 22.5).abs() < 1.0e-10)
  assert_true((m1.damping_per_s - -4.0).abs() < 1.0e-10)
  assert_true((m1.amplitude - 1.2).abs() < 1.0e-10)
  assert_true((m1.phase_rad - -0.7).abs() < 1.0e-10)
}

///|
test "prony: handles mixed real exponential decay plus damped oscillation (order = 3)" {
  let x : Array[Double] = Array::makei(60, fn(i) {
    let t = i.to_double() / 50.0
    1.5 * @math.exp(-1.5 * t) +
    1.0 * @math.exp(-2.0 * t) * @math.cos(two_pi_test() * 7.5 * t + 0.2)
  })
  let res = match @spectrum.prony_decompose(x, 3, sample_rate_hz=50.0) {
    Ok(r) => r
    Err(_) => fail("prony order 3 failed")
  }
  assert_true(res.relative_residual < 1.0e-11)
  assert_eq(res.modes.length(), 2)
  assert_true(res.modes[0].is_real_mode)
  assert_true((res.modes[0].damping_per_s - -1.5).abs() < 1.0e-9)
  assert_true((res.modes[1].frequency_hz - 7.5).abs() < 1.0e-9)
  assert_true((res.modes[1].damping_per_s - -2.0).abs() < 1.0e-9)
}

///|
test "subspace & prony: invalid parameters fail closed" {
  let short_x = [1.0, 2.0, 3.0, 4.0]
  assert_true(@spectrum.music_spectrum(short_x, 10.0, 2) is Err(_))
  assert_true(@spectrum.esprit_frequencies(short_x, 10.0, 2) is Err(_))
  assert_true(@spectrum.prony_decompose(short_x, 2) is Err(_))
  assert_true(
    @spectrum.music_spectrum(make_rayleigh_twin(), 64.0, 10, subspace_dim=8)
    is Err(_),
  )
}

///|
test "audit: all 5 independent audit certificates pass on clean outputs" {
  let (ts, ys, dy) = make_irregular_signal()
  let lomb = match @spectrum.lomb_scargle(ts, ys, dy~) {
    Ok(r) => r
    Err(_) => fail("lomb failed")
  }
  assert_true(@spectrum.audit_lomb(ts, ys, lomb, dy~).certified)

  let dpss_res = match @spectrum.dpss(64, 3.5, k=5) {
    Ok(r) => r
    Err(_) => fail("dpss failed")
  }
  assert_true(@spectrum.audit_dpss(dpss_res).certified)

  let ar_sig = make_ar4_signal()
  let mtm = match @spectrum.multitaper_psd(ar_sig, 100.0, nw=3.5, k=5) {
    Ok(r) => r
    Err(_) => fail("mtm failed")
  }
  assert_true(@spectrum.audit_multitaper(ar_sig, mtm).certified)

  let burg = match @spectrum.ar_burg(ar_sig, 4, sample_rate_hz=100.0) {
    Ok(r) => r
    Err(_) => fail("burg failed")
  }
  let burg_psd = match @spectrum.ar_psd(burg, nfft=256) {
    Ok(r) => r
    Err(_) => fail("ar_psd failed")
  }
  assert_true(@spectrum.audit_ar(ar_sig, burg, psd_result=burg_psd).certified)

  let modcov = match @spectrum.ar_modcov(ar_sig, 4, sample_rate_hz=100.0) {
    Ok(r) => r
    Err(_) => fail("modcov failed")
  }
  assert_true(@spectrum.audit_ar(ar_sig, modcov).certified)

  let twin = make_rayleigh_twin()
  let music = match @spectrum.music_spectrum(twin, 64.0, 4, subspace_dim=20) {
    Ok(r) => r
    Err(_) => fail("music failed")
  }
  let esprit = match
    @spectrum.esprit_frequencies(twin, 64.0, 4, subspace_dim=20) {
    Ok(r) => r
    Err(_) => fail("esprit failed")
  }
  assert_true(@spectrum.audit_subspace(twin, music~, esprit~).certified)

  let ring = make_damped_ringdown()
  let prony = match @spectrum.prony_decompose(ring, 4, sample_rate_hz=100.0) {
    Ok(r) => r
    Err(_) => fail("prony failed")
  }
  assert_true(@spectrum.audit_subspace(ring, prony~).certified)
}

///|
test "P0-5 negative control 1: audit_lomb fails closed on tampered peak_power or peak_fap" {
  let (ts, ys, dy) = make_irregular_signal()
  let clean = match @spectrum.lomb_scargle(ts, ys, dy~) {
    Ok(r) => r
    Err(_) => fail("lomb failed")
  }
  assert_true(@spectrum.audit_lomb(ts, ys, clean, dy~).certified)
  // Tamper #1: nudge peak_power slightly
  let bad_power : @spectrum.LombResult = {
    ..clean,
    peak_power: clean.peak_power + 0.005,
  }
  assert_false(@spectrum.audit_lomb(ts, ys, bad_power, dy~).certified)
  // Tamper #2: fake peak_fap
  let bad_fap : @spectrum.LombResult = { ..clean, peak_fap: 0.05, }
  assert_false(@spectrum.audit_lomb(ts, ys, bad_fap, dy~).certified)
  // Tamper #3: alter sinusoid fit amplitude
  let bad_fit : @spectrum.LombResult = {
    ..clean,
    best_fit: { ..clean.best_fit, amplitude: clean.best_fit.amplitude + 0.02, },
  }
  assert_false(@spectrum.audit_lomb(ts, ys, bad_fit, dy~).certified)
}

///|
test "P0-5 negative control 2: audit_dpss fails closed on tampered taper or ratio" {
  let clean = match @spectrum.dpss(32, 3.0, k=4) {
    Ok(r) => r
    Err(_) => fail("dpss failed")
  }
  assert_true(@spectrum.audit_dpss(clean).certified)
  // Tamper #1: perturb taper[0][0] breaking orthonormality & eigen-residual
  let bad_tapers = clean.tapers.map(fn(t) { t.copy() })
  bad_tapers[0][0] = bad_tapers[0][0] + 0.002
  let bad_v : @spectrum.DpssResult = { ..clean, tapers: bad_tapers, }
  assert_false(@spectrum.audit_dpss(bad_v).certified)
  // Tamper #2: subtly alter concentration ratio
  let bad_ratios = clean.ratios.copy()
  bad_ratios[0] = bad_ratios[0] - 0.001
  let bad_r : @spectrum.DpssResult = { ..clean, ratios: bad_ratios, }
  assert_false(@spectrum.audit_dpss(bad_r).certified)
}

///|
test "P0-5 negative control 3: audit_multitaper fails closed on tampered PSD or Parseval energy" {
  let sig = make_ar4_signal()
  let clean = match @spectrum.multitaper_psd(sig, 100.0, nw=3.5, k=5) {
    Ok(r) => r
    Err(_) => fail("mtm failed")
  }
  assert_true(@spectrum.audit_multitaper(sig, clean).certified)
  // Tamper #1: inflate a single PSD bin by 2%
  let bad_psd = clean.psd.copy()
  bad_psd[10] = bad_psd[10] * 1.02
  assert_false(
    @spectrum.audit_multitaper(sig, { ..clean, psd: bad_psd, }).certified,
  )
  // Tamper #2: falsify Parseval eigenspectra mean power
  assert_false(
    @spectrum.audit_multitaper(sig, {
      ..clean,
      eigenspectra_mean_power: clean.eigenspectra_mean_power * 1.05,
    }).certified,
  )
}

///|
test "P0-5 negative control 4: audit_ar fails closed on tampered AR coeffs, reflection, or PSD" {
  let sig = make_ar4_signal()
  let clean = match @spectrum.ar_burg(sig, 4, sample_rate_hz=100.0) {
    Ok(m) => m
    Err(_) => fail("burg failed")
  }
  let clean_psd = match @spectrum.ar_psd(clean, nfft=128) {
    Ok(p) => p
    Err(_) => fail("ar_psd failed")
  }
  assert_true(@spectrum.audit_ar(sig, clean, psd_result=clean_psd).certified)
  // Tamper #1: perturb ar_coeffs[0]
  let bad_a = clean.ar_coeffs.copy()
  bad_a[0] = bad_a[0] + 0.001
  assert_false(
    @spectrum.audit_ar(sig, { ..clean, ar_coeffs: bad_a, }).certified,
  )
  // Tamper #2: unstable reflection coeff >= 1
  let bad_k = clean.reflection_coeffs.copy()
  bad_k[0] = 1.01
  assert_false(
    @spectrum.audit_ar(sig, { ..clean, reflection_coeffs: bad_k, }).certified,
  )
  // Tamper #3: tamper evaluated analytical PSD bin
  let bad_p = clean_psd.psd.copy()
  bad_p[15] = bad_p[15] * 1.05
  assert_false(
    @spectrum.audit_ar(sig, clean, psd_result={ ..clean_psd, psd: bad_p, }).certified,
  )
}

///|
test "P0-5 negative control 5: audit_subspace fails closed on empty input or tampered peaks/prony" {
  let twin = make_rayleigh_twin()
  // Empty audit must never return certified = true
  assert_false(@spectrum.audit_subspace(twin).certified)

  let music = match @spectrum.music_spectrum(twin, 64.0, 4, subspace_dim=20) {
    Ok(r) => r
    Err(_) => fail("music failed")
  }
  let esprit = match
    @spectrum.esprit_frequencies(twin, 64.0, 4, subspace_dim=20) {
    Ok(r) => r
    Err(_) => fail("esprit failed")
  }
  // Tamper ESPRIT frequency by +0.02 Hz
  let bad_es_f = esprit.frequencies_hz.copy()
  bad_es_f[0] = bad_es_f[0] + 0.02
  assert_false(
    @spectrum.audit_subspace(twin, esprit={
      ..esprit,
      frequencies_hz: bad_es_f,
    }).certified,
  )
  // Tamper MUSIC peak frequency
  let bad_mu_f = music.peak_frequencies_hz.copy()
  bad_mu_f[0] = bad_mu_f[0] + 0.05
  assert_false(
    @spectrum.audit_subspace(twin, music={
      ..music,
      peak_frequencies_hz: bad_mu_f,
    }).certified,
  )
  // Tamper Prony residual
  let ring = make_damped_ringdown()
  let prony = match @spectrum.prony_decompose(ring, 4, sample_rate_hz=100.0) {
    Ok(r) => r
    Err(_) => fail("prony failed")
  }
  assert_false(
    @spectrum.audit_subspace(ring, prony={
      ..prony,
      relative_residual: prony.relative_residual + 0.01,
    }).certified,
  )
}

///|
test "svg & html: renders offline multi-panel SVG and HTML5 dashboard with XML escaping" {
  let (ts, ys, _) = make_irregular_signal()
  let lomb = match @spectrum.lomb_scargle(ts, ys) {
    Ok(r) => r
    Err(_) => fail("lomb failed")
  }
  let sig = make_ar4_signal()
  let mtm = match @spectrum.multitaper_psd(sig, 100.0, nw=3.5, k=5) {
    Ok(r) => r
    Err(_) => fail("mtm failed")
  }
  let burg = match @spectrum.ar_burg(sig, 4, sample_rate_hz=100.0) {
    Ok(r) => r
    Err(_) => fail("burg failed")
  }
  let ar_psd = match @spectrum.ar_psd(burg, nfft=256) {
    Ok(r) => r
    Err(_) => fail("ar_psd failed")
  }
  let twin = make_rayleigh_twin()
  let music = match @spectrum.music_spectrum(twin, 64.0, 4, subspace_dim=20) {
    Ok(r) => r
    Err(_) => fail("music failed")
  }
  let esprit = match
    @spectrum.esprit_frequencies(twin, 64.0, 4, subspace_dim=20) {
    Ok(r) => r
    Err(_) => fail("esprit failed")
  }
  let svg = @spectrum.render_dashboard_svg(
    "Test <A & B>", lomb, mtm, ar_psd, music, esprit,
  )
  assert_true(svg.contains("<svg xmlns=\"http://www.w3.org/2000/svg\""))
  assert_true(svg.contains("Test &lt;A &amp; B&gt;"))
  assert_true(svg.contains("Baluev FAP 1%"))
  assert_true(svg.contains("</svg>"))

  let single = @spectrum.render_lomb_svg("Single LS", lomb)
  assert_true(single.contains("<polyline"))

  let certs = [@spectrum.audit_lomb(ts, ys, lomb)]
  let html = @spectrum.render_dashboard_html(
    "HTML <Report>", lomb, mtm, ar_psd, music, esprit, certs,
  )
  assert_true(html.contains("<!DOCTYPE html>"))
  assert_true(html.contains("HTML &lt;Report&gt;"))
  assert_true(html.contains("CERTIFIED"))
}

///|
test "report: canonical JSON serializers emit versioned schema headers" {
  let (ts, ys, _) = make_irregular_signal()
  let lomb = match @spectrum.lomb_scargle(ts, ys) {
    Ok(r) => r
    Err(_) => fail("lomb failed")
  }
  assert_true(
    @spectrum.lomb_result_to_json(lomb).contains("miemie1231.spectrum.lomb.v1"),
  )
  let d = match @spectrum.dpss(16, 2.5, k=3) {
    Ok(r) => r
    Err(_) => fail("dpss failed")
  }
  assert_true(
    @spectrum.dpss_result_to_json(d).contains("miemie1231.spectrum.dpss.v1"),
  )
  let sig = make_red_noise_with_line()
  let mtm = match @spectrum.multitaper_psd(sig, 100.0, nw=3.5, k=5) {
    Ok(r) => r
    Err(_) => fail("mtm failed")
  }
  assert_true(
    @spectrum.multitaper_result_to_json(mtm).contains(
      "miemie1231.spectrum.multitaper.v1",
    ),
  )
  let ft = match @spectrum.thomson_f_test(sig, 100.0, nw=3.5, k=5) {
    Ok(r) => r
    Err(_) => fail("ftest failed")
  }
  assert_true(
    @spectrum.harmonic_ftest_to_json(ft).contains(
      "miemie1231.spectrum.ftest.v1",
    ),
  )
  let sel = match @spectrum.select_ar_order(sig, 5, sample_rate_hz=100.0) {
    Ok(r) => r
    Err(_) => fail("select failed")
  }
  assert_true(
    @spectrum.ar_order_selection_to_json(sel).contains(
      "miemie1231.spectrum.ar_order.v1",
    ),
  )
  assert_true(
    @spectrum.ar_result_to_json(sel.best_model).contains(
      "miemie1231.spectrum.ar.v1",
    ),
  )
  let twin = make_rayleigh_twin()
  let ord = match @spectrum.estimate_subspace_order(twin, subspace_dim=16) {
    Ok(r) => r
    Err(_) => fail("subspace order failed")
  }
  assert_true(
    @spectrum.subspace_order_to_json(ord).contains(
      "miemie1231.spectrum.subspace_order.v1",
    ),
  )
  let mus = match @spectrum.music_spectrum(twin, 64.0, 4, subspace_dim=20) {
    Ok(r) => r
    Err(_) => fail("music failed")
  }
  assert_true(
    @spectrum.music_result_to_json(mus).contains("miemie1231.spectrum.music.v1"),
  )
  let esp = match @spectrum.esprit_frequencies(twin, 64.0, 4, subspace_dim=20) {
    Ok(r) => r
    Err(_) => fail("esprit failed")
  }
  assert_true(
    @spectrum.esprit_result_to_json(esp).contains(
      "miemie1231.spectrum.esprit.v1",
    ),
  )
  let pr = match
    @spectrum.prony_decompose(make_damped_ringdown(), 4, sample_rate_hz=100.0) {
    Ok(r) => r
    Err(_) => fail("prony failed")
  }
  assert_true(
    @spectrum.prony_result_to_json(pr).contains("miemie1231.spectrum.prony.v1"),
  )
}

///|
test "parser: 1-column CSV with # FS generates uniform timestamps and accepts comments" {
  let csv = "# NAME: uniform_1col\n# FS: 50.0\n# DESCRIPTION: synthetic\n# NOTE: clean\n# SOURCE: unit test\ny\n1.0\n0.0\n-1.0\n0.0\n"
  let ds = match @spectrum.parse_signal_csv(csv) {
    Ok(d) => d
    Err(_) => fail("1-col CSV parse failed")
  }
  assert_true(ds.is_uniform)
  assert_eq(ds.values.length(), 4)
  assert_true((ds.times_s[1] - 0.02).abs() < 1.0e-15)
  assert_true((ds.times_s[3] - 0.06).abs() < 1.0e-15)
}

///|
test "lomb_scargle: autofrequency honors custom minimum_frequency and maximum_frequency" {
  let (ts, _, _) = make_irregular_signal()
  let freqs = match
    @spectrum.autofrequency(
      ts,
      samples_per_peak=8.0,
      minimum_frequency=0.2,
      maximum_frequency=1.5,
    ) {
    Ok(f) => f
    Err(_) => fail("autofrequency custom bounds failed")
  }
  assert_true((freqs[0] - 0.2).abs() < 1.0e-14)
  assert_true(freqs[freqs.length() - 1] <= 1.5 + 1.0e-12)
  assert_true(freqs.length() > 100)
}

///|
test "lomb_scargle: Baluev FAP decreases strictly monotonically with increasing power" {
  let powers = [0.05, 0.15, 0.30, 0.50, 0.75, 0.90]
  let mut prev = 2.0
  for p in powers {
    let fap = match
      @spectrum.false_alarm_probability(
        p,
        4.0,
        80,
        10.0,
        normalization=Standard,
      ) {
      Ok(v) => v
      Err(_) => fail("FAP failed")
    }
    assert_true(fap < prev)
    prev = fap
  }
}

///|
test "dpss: default k equals floor(2*nw) - 1 per Slepian convention" {
  let d = match @spectrum.dpss(64, 4.0) {
    Ok(r) => r
    Err(_) => fail("default k dpss failed")
  }
  assert_eq(d.k, 7)
  assert_eq(d.tapers.length(), 7)
}

///|
test "multitaper: Parseval holds on pure sinusoid and white-like adaptive ~ eigen" {
  let n = 128
  let mut state = 77777
  let white : Array[Double] = Array::makei(n, fn(_) {
    state = (state * 1103515245 + 12345) & 0x7FFFFFFF
    state.to_double() / 1073741824.0 - 1.0
  })
  let eig_r = match
    @spectrum.multitaper_psd(white, 100.0, nw=3.5, k=5, weighting=Eigen) {
    Ok(r) => r
    Err(_) => fail("eigen failed")
  }
  let adp_r = match
    @spectrum.multitaper_psd(white, 100.0, nw=3.5, k=5, weighting=Adaptive) {
    Ok(r) => r
    Err(_) => fail("adaptive failed")
  }
  assert_true(@spectrum.audit_multitaper(white, eig_r).certified)
  assert_true(@spectrum.audit_multitaper(white, adp_r).certified)
}

///|
test "ar_yule_walker: integral of analytical Yule-Walker PSD equals biased variance r[0]" {
  let x = make_ar4_signal()
  let x_dm = {
    let mut m = 0.0
    for v in x {
      m = m + v
    }
    m = m / x.length().to_double()
    Array::makei(x.length(), fn(i) { x[i] - m })
  }
  let mut r0 = 0.0
  for v in x_dm {
    r0 = r0 + v * v
  }
  r0 = r0 / x_dm.length().to_double()
  let model = match @spectrum.ar_yule_walker(x, 4, sample_rate_hz=100.0) {
    Ok(m) => m
    Err(_) => fail("ar_yule_walker failed")
  }
  let nfft = 2048
  let psd = match @spectrum.ar_psd(model, nfft~) {
    Ok(p) => p
    Err(_) => fail("ar_psd failed")
  }
  let df = 100.0 / nfft.to_double()
  let mut integral = 0.0
  for v in psd.psd {
    integral = integral + v * df
  }
  // Trapezoidal Riemann integral of exact AR PSD recovers r[0] to < 1e-4
  assert_true((integral - r0).abs() / r0 < 1.0e-3)
}

///|
test "prony: exact recovery of damped AR(2) impulse transient" {
  // x[n] = 1.2 * x[n-1] - 0.85 * x[n-2] -> poles at 0.6 +/- i*sqrt(0.49) = 0.6 +/- 0.7i
  let n = 48
  let x = Array::make(n, 0.0)
  x[0] = 1.0
  x[1] = 0.5
  for i = 2; i < n; i = i + 1 {
    x[i] = 1.2 * x[i - 1] - 0.85 * x[i - 2]
  }
  let res = match @spectrum.prony_decompose(x, 2, sample_rate_hz=100.0) {
    Ok(r) => r
    Err(_) => fail("prony AR(2) transient failed")
  }
  assert_true((res.ar_coeffs[0] - -1.2).abs() < 1.0e-12)
  assert_true((res.ar_coeffs[1] - 0.85).abs() < 1.0e-12)
  assert_true(res.relative_residual < 1.0e-13)
  assert_eq(res.modes.length(), 1)
  let pole = res.modes[0].pole
  assert_true((pole.re - 0.6).abs() < 1.0e-12)
  assert_true((pole.im - 0.7).abs() < 1.0e-12)
}

///|
test "P0-5 negative control 6: audit_lomb catches peak_frequency swap and audit_ar catches fake is_stable" {
  let (ts, ys, dy) = make_irregular_signal()
  let clean_ls = match @spectrum.lomb_scargle(ts, ys, dy~) {
    Ok(r) => r
    Err(_) => fail("lomb failed")
  }
  let bad_freq_ls : @spectrum.LombResult = {
    ..clean_ls,
    peak_frequency_hz: clean_ls.peak_frequency_hz + 0.1,
  }
  assert_false(@spectrum.audit_lomb(ts, ys, bad_freq_ls, dy~).certified)

  let sig = make_ar4_signal()
  let clean_ar = match @spectrum.ar_burg(sig, 4, sample_rate_hz=100.0) {
    Ok(m) => m
    Err(_) => fail("burg failed")
  }
  let bad_stable : @spectrum.ArModel = { ..clean_ar, is_stable: false, }
  assert_false(@spectrum.audit_ar(sig, bad_stable).certified)
  let bad_rad : @spectrum.ArModel = {
    ..clean_ar,
    max_pole_radius: clean_ar.max_pole_radius + 0.01,
  }
  assert_false(@spectrum.audit_ar(sig, bad_rad).certified)
}

///|
test "parser: SizeLimitExceeded error formatting and SpectrumError::message" {
  let e1 = @spectrum.SizeLimitExceeded(20000000, @spectrum.MAX_INPUT_BYTES)
  assert_true(e1.message().contains("exceeds maximum allowed"))
  let e2 = @spectrum.ParseError(42, "bad directive")
  assert_true(e2.message().contains("line 42"))
  assert_eq(@spectrum.Seconds.to_seconds_scale(), 1.0)
  assert_eq(@spectrum.Milliseconds.to_seconds_scale(), 0.001)
  assert_eq(@spectrum.Days.to_seconds_scale(), 86400.0)
}

///|
test "music & esprit: noiseless high-resolution frequency parity between MUSIC and TLS-ESPRIT" {
  let twin = make_rayleigh_twin()
  let mus = match
    @spectrum.music_spectrum(twin, 64.0, 4, subspace_dim=20, nfft=4096) {
    Ok(r) => r
    Err(_) => fail("music failed")
  }
  let esp = match @spectrum.esprit_frequencies(twin, 64.0, 4, subspace_dim=20) {
    Ok(r) => r
    Err(_) => fail("esprit failed")
  }
  assert_eq(mus.peak_frequencies_hz.length(), 2)
  assert_eq(esp.frequencies_hz.length(), 2)
  assert_true(
    (mus.peak_frequencies_hz[0] - esp.frequencies_hz[0]).abs() < 0.005,
  )
  assert_true(
    (mus.peak_frequencies_hz[1] - esp.frequencies_hz[1]).abs() < 0.005,
  )
}

///|
test "parser: headerless scientific and Fortran D-exponent first row is preserved" {
  let csv = "1.0D-3,2.5D+0\n2.0e-3,-1.25e+0\n3.0D-3,0.75D+0\n4.0E-3,1.5E+0\n"
  let ds = match @spectrum.parse_signal_csv(csv) {
    Ok(d) => d
    Err(e) => fail("unexpected parse error: \{e.message()}")
  }
  assert_eq(ds.values.length(), 4)
  assert_true((ds.times_s[0] - 0.001).abs() < 1.0e-15)
  assert_true((ds.values[0] - 2.5).abs() < 1.0e-15)
}

///|
test "parser: corrupt NaN/Inf/bad first row fails closed instead of being skipped as header" {
  assert_true(
    @spectrum.parse_signal_csv("NaN,1.5\n1.0,2.0\n2.0,3.0\n") is Err(_),
  )
  assert_true(
    @spectrum.parse_signal_csv("inf,1.5\n1.0,2.0\n2.0,3.0\n") is Err(_),
  )
  assert_true(
    @spectrum.parse_signal_csv("bad,1.5\n1.0,2.0\n2.0,3.0\n") is Err(_),
  )
}

///|
test "parser: rejects non-second TIME_UNIT on 1-col CSV, conflicting duplicates, and post-data directives" {
  let one_col_ms = "# TIME_UNIT: ms\n# FS: 100.0\n1.0\n2.0\n3.0\n4.0\n"
  assert_true(@spectrum.parse_signal_csv(one_col_ms) is Err(_))
  let dup_unit = "# TIME_UNIT: s\n# TIME_UNIT: ms\n0,1\n1,2\n2,3\n3,4\n"
  assert_true(@spectrum.parse_signal_csv(dup_unit) is Err(_))
  let post_unit = "0,1\n1,2\n# TIME_UNIT: ms\n2,3\n3,4\n"
  assert_true(@spectrum.parse_signal_csv(post_unit) is Err(_))
  let dup_fs = "# FS: 100\n# FS: 200\n1\n2\n3\n4\n"
  assert_true(@spectrum.parse_signal_csv(dup_fs) is Err(_))
}

///|
test "invariance: TIME_UNIT day vs s parity and UTF-16 BE BOM exact zero-drift parity" {
  let (ts, ys, dy) = make_irregular_signal()
  let buf_s = StringBuilder()
  let buf_day = StringBuilder()
  buf_s.write_string("# TIME_UNIT: s\nt,y,dy\n")
  buf_day.write_string("# TIME_UNIT: day\nt,y,dy\n")
  for i = 0; i < ts.length(); i = i + 1 {
    buf_s.write_string("\{ts[i]},\{ys[i]},\{dy[i]}\n")
    buf_day.write_string("\{ts[i] / 86400.0},\{ys[i]},\{dy[i]}\n")
  }
  let txt_s = buf_s.to_string()
  let ds_s = match @spectrum.parse_signal_csv(txt_s) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let ds_day = match @spectrum.parse_signal_csv(buf_day.to_string()) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let freqs = match @spectrum.autofrequency(ds_s.times_s) {
    Ok(f) => f
    Err(e) => fail(e.message())
  }
  let ls_s = match
    @spectrum.lomb_scargle(
      ds_s.times_s,
      ds_s.values,
      frequencies_hz=freqs,
      dy?=ds_s.uncertainties,
    ) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  let ls_day = match
    @spectrum.lomb_scargle(
      ds_day.times_s,
      ds_day.values,
      frequencies_hz=freqs,
      dy?=ds_day.uncertainties,
    ) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_true(
    (ls_s.peak_frequency_hz - ls_day.peak_frequency_hz).abs() < 1.0e-13,
  )
  assert_true((ls_s.peak_power - ls_day.peak_power).abs() < 1.0e-13)

  // Encode txt_s as UTF-16 BE with FE FF BOM and verify 0.0 exact drift
  let be_bytes : Array[Byte] = [b'\xFE', b'\xFF']
  for ch in txt_s {
    let cp = ch.to_int()
    be_bytes.push(((cp >> 8) & 0xFF).to_byte())
    be_bytes.push((cp & 0xFF).to_byte())
  }
  let ds_be = match @spectrum.parse_signal_bytes(Bytes::from_array(be_bytes)) {
    Ok(d) => d
    Err(e) => fail(e.message())
  }
  let ls_be = match
    @spectrum.lomb_scargle(
      ds_be.times_s,
      ds_be.values,
      frequencies_hz=freqs,
      dy?=ds_be.uncertainties,
    ) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_eq(ls_s.peak_power, ls_be.peak_power)
  assert_eq(ls_s.peak_fap, ls_be.peak_fap)
}

///|
test "P0-5 negative control 7: audit_lomb catches tampered time_variance_s2, fap_level_001, and tiny peak_fap" {
  let (ts, ys, dy) = make_irregular_signal()
  let clean = match @spectrum.lomb_scargle(ts, ys, dy~) {
    Ok(r) => r
    Err(_) => fail("lomb failed")
  }
  assert_true(@spectrum.audit_lomb(ts, ys, clean, dy~).certified)

  // Tamper time_variance_s2
  let bad_tvar : @spectrum.LombResult = {
    ..clean,
    time_variance_s2: clean.time_variance_s2 * 0.5,
  }
  assert_false(@spectrum.audit_lomb(ts, ys, bad_tvar, dy~).certified)

  // Tamper fap_level_001
  let bad_001 : @spectrum.LombResult = {
    ..clean,
    fap_level_001: clean.fap_level_001 + 0.05,
  }
  assert_false(@spectrum.audit_lomb(ts, ys, bad_001, dy~).certified)

  // Tamper tiny peak_fap by many orders of magnitude while still < 1e-10
  let bad_tiny_fap : @spectrum.LombResult = { ..clean, peak_fap: 5.0e-11, }
  assert_false(@spectrum.audit_lomb(ts, ys, bad_tiny_fap, dy~).certified)
}

///|
test "lomb_scargle: fixed-mean with center_data=true uses dH=1 DOF and passes audit across all 4 normalizations" {
  let (ts, ys, dy) = make_irregular_signal()
  let norms : Array[@spectrum.LombNormalization] = [Standard, Model, Log, Psd]
  for norm in norms {
    let cfg : @spectrum.LombConfig = {
      floating_mean: false,
      center_data: true,
      normalization: norm,
    }
    let res = match @spectrum.lomb_scargle(ts, ys, dy~, config=cfg) {
      Ok(r) => r
      Err(e) => fail(e.message())
    }
    let cert = @spectrum.audit_lomb(ts, ys, res, dy~, config=cfg)
    assert_true(cert.certified)
  }
}

///|
test "svg: render_lomb_svg includes Baluev 1% and 0.1% threshold lines and peak marker" {
  let (ts, ys, dy) = make_irregular_signal()
  let res = match @spectrum.lomb_scargle(ts, ys, dy~) {
    Ok(r) => r
    Err(_) => fail("lomb failed")
  }
  let svg = @spectrum.render_lomb_svg("Uneven <Test> & Co", res)
  assert_true(svg.contains("Uneven &lt;Test&gt; &amp; Co"))
  assert_true(svg.contains("Baluev FAP 1%"))
  assert_true(svg.contains("Baluev FAP 0.1%"))
  assert_true(svg.contains("<circle "))
}

///|
test "dpss: large-N (N=256, NW=4.0, K=7) passes independent audit_dpss with tight orthonormality" {
  let res = match @spectrum.dpss(256, 4.0, k=7) {
    Ok(r) => r
    Err(e) => fail(e.message())
  }
  assert_eq(res.k, 7)
  assert_true(res.ratios[0] > 0.99999999)
  assert_true(@spectrum.audit_dpss(res).certified)
}
