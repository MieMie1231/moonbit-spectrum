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
      0.8 * @math.sin(two_pi * 0.85 * t + 0.2),
    )
  }
  let y_unif : Array[Double] = Array::makei(128, fn(i) {
    let t = i.to_double() / 100.0
    1.5 * @math.cos(two_pi * 12.0 * t) +
    0.9 * @math.cos(two_pi * 31.0 * t + 0.4) +
    0.15 * @math.sin(two_pi * 43.0 * t)
  })
  let y_twin : Array[Double] = Array::makei(64, fn(i) {
    let t = i.to_double() / 64.0
    1.2 * @math.cos(two_pi * 10.0 * t + 0.25) +
    1.0 * @math.cos(two_pi * 10.55 * t - 0.6)
  })

  let lomb = match @spectrum.lomb_scargle(t_irr, y_irr) {
    Ok(r) => r
    Err(e) => {
      println("<!-- error: \{e.message()} -->")
      return
    }
  }
  let mtm = match @spectrum.multitaper_psd(y_unif, 100.0, nw=3.5, k=5) {
    Ok(r) => r
    Err(e) => {
      println("<!-- error: \{e.message()} -->")
      return
    }
  }
  let burg = match @spectrum.ar_burg(y_unif, 8, sample_rate_hz=100.0) {
    Ok(r) => r
    Err(e) => {
      println("<!-- error: \{e.message()} -->")
      return
    }
  }
  let ar_psd = match @spectrum.ar_psd(burg, nfft=256) {
    Ok(r) => r
    Err(e) => {
      println("<!-- error: \{e.message()} -->")
      return
    }
  }
  let music = match
    @spectrum.music_spectrum(y_twin, 64.0, 4, subspace_dim=20, nfft=1024) {
    Ok(r) => r
    Err(e) => {
      println("<!-- error: \{e.message()} -->")
      return
    }
  }
  let esprit = match
    @spectrum.esprit_frequencies(y_twin, 64.0, 4, subspace_dim=20) {
    Ok(r) => r
    Err(e) => {
      println("<!-- error: \{e.message()} -->")
      return
    }
  }
  let certs = [
    @spectrum.audit_lomb(t_irr, y_irr, lomb),
    @spectrum.audit_multitaper(y_unif, mtm),
    @spectrum.audit_ar(y_unif, burg, psd_result=ar_psd),
    @spectrum.audit_subspace(y_twin, music~, esprit~),
  ]
  let html = @spectrum.render_dashboard_html(
    "moonbit-spectrum Offline Spectral Analysis Dashboard", lomb, mtm, ar_psd, music,
    esprit, certs,
  )
  println(html)
}
