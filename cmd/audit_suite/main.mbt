///|
fn main {
  let two_pi = 2.0 * @math.PI
  let t_irr : Array[Double] = []
  let y_irr : Array[Double] = []
  for i = 0; i < 80; i = i + 1 {
    let gap = if i >= 28 && i < 44 { 2.5 } else { 0.0 }
    let t = i.to_double() * 0.21 + gap + 0.03 * @math.sin(i.to_double() * 1.9)
    t_irr.push(t)
    y_irr.push(
      1.0 +
      2.0 * @math.cos(two_pi * 0.35 * t - 0.4) +
      0.7 * @math.sin(two_pi * 0.85 * t + 0.2),
    )
  }
  let y_unif : Array[Double] = Array::makei(128, fn(i) {
    let t = i.to_double() / 100.0
    1.5 * @math.cos(two_pi * 12.0 * t) +
    0.8 * @math.cos(two_pi * 31.0 * t + 0.4) +
    0.1 * @math.sin(two_pi * 41.0 * t)
  })
  let y_twin : Array[Double] = Array::makei(64, fn(i) {
    let t = i.to_double() / 64.0
    1.2 * @math.cos(two_pi * 10.0 * t + 0.25) +
    1.0 * @math.cos(two_pi * 10.55 * t - 0.6)
  })
  let y_prony : Array[Double] = Array::makei(64, fn(i) {
    let t = i.to_double() / 100.0
    2.0 * @math.exp(-2.5 * t) * @math.cos(two_pi * 8.0 * t + 0.3) +
    1.2 * @math.exp(-4.0 * t) * @math.cos(two_pi * 22.5 * t - 0.7)
  })

  let lomb = match @spectrum.lomb_scargle(t_irr, y_irr) {
    Ok(r) => r
    Err(e) => {
      println("{\"all_certified\":false,\"error\":\"\{e.message()}\"}")
      return
    }
  }
  let dpss_res = match @spectrum.dpss(128, 3.5, k=5) {
    Ok(r) => r
    Err(e) => {
      println("{\"all_certified\":false,\"error\":\"\{e.message()}\"}")
      return
    }
  }
  let mtm = match @spectrum.multitaper_psd(y_unif, 100.0, nw=3.5, k=5) {
    Ok(r) => r
    Err(e) => {
      println("{\"all_certified\":false,\"error\":\"\{e.message()}\"}")
      return
    }
  }
  let burg = match @spectrum.ar_burg(y_unif, 6, sample_rate_hz=100.0) {
    Ok(r) => r
    Err(e) => {
      println("{\"all_certified\":false,\"error\":\"\{e.message()}\"}")
      return
    }
  }
  let burg_psd = match @spectrum.ar_psd(burg, nfft=256) {
    Ok(r) => r
    Err(e) => {
      println("{\"all_certified\":false,\"error\":\"\{e.message()}\"}")
      return
    }
  }
  let music = match
    @spectrum.music_spectrum(y_twin, 64.0, 4, subspace_dim=20, nfft=2048) {
    Ok(r) => r
    Err(e) => {
      println("{\"all_certified\":false,\"error\":\"\{e.message()}\"}")
      return
    }
  }
  let esprit = match
    @spectrum.esprit_frequencies(y_twin, 64.0, 4, subspace_dim=20) {
    Ok(r) => r
    Err(e) => {
      println("{\"all_certified\":false,\"error\":\"\{e.message()}\"}")
      return
    }
  }
  let prony = match
    @spectrum.prony_decompose(y_prony, 4, sample_rate_hz=100.0) {
    Ok(r) => r
    Err(e) => {
      println("{\"all_certified\":false,\"error\":\"\{e.message()}\"}")
      return
    }
  }

  let c_lomb = @spectrum.audit_lomb(t_irr, y_irr, lomb)
  let c_dpss = @spectrum.audit_dpss(dpss_res)
  let c_mtm = @spectrum.audit_multitaper(y_unif, mtm)
  let c_ar = @spectrum.audit_ar(y_unif, burg, psd_result=burg_psd)
  let c_sub = @spectrum.audit_subspace(y_twin, music~, esprit~)
  let c_prony = @spectrum.audit_subspace(y_prony, prony~)
  let certs = [c_lomb, c_dpss, c_mtm, c_ar, c_sub, c_prony]
  let mut all_ok = true
  for c in certs {
    if !c.certified {
      all_ok = false
    }
  }
  let buf = StringBuilder()
  buf.write_string("{\"schema\":\"miemie1231.spectrum.audit_suite.v1\",")
  buf.write_string("\"all_certified\":\{all_ok},\"certificates\":[")
  for i = 0; i < certs.length(); i = i + 1 {
    if i > 0 {
      buf.write_char(',')
    }
    buf.write_string(@spectrum.audit_certificate_to_json(certs[i]))
  }
  buf.write_string("]}")
  println(buf.to_string())
}
