///|
fn build_demo_signals() -> (
  Array[Double],
  Array[Double],
  Array[Double],
  Array[Double],
  Array[Double],
) {
  let two_pi = 2.0 * @math.PI
  // Unevenly gapped timestamps for Lomb-Scargle (0.35 Hz + 0.85 Hz)
  let t_irr : Array[Double] = []
  let y_irr : Array[Double] = []
  for i = 0; i < 96; i = i + 1 {
    let base = i.to_double() * 0.19
    let gap = if i >= 30 && i < 50 { 2.4 } else if i >= 70 { 4.1 } else { 0.0 }
    let jitter = 0.04 * @math.sin(i.to_double() * 1.7)
    let t = base + gap + jitter
    t_irr.push(t)
    y_irr.push(
      1.2 +
      2.0 * @math.cos(two_pi * 0.35 * t - 0.3) +
      0.8 * @math.sin(two_pi * 0.85 * t + 0.2),
    )
  }
  // Sub-Rayleigh closely spaced twin sinusoids (N=64, fs=64 Hz -> 1/T=1 Hz; 10.0 & 10.55 Hz)
  let y_twin : Array[Double] = Array::makei(64, fn(i) {
    let t = i.to_double() / 64.0
    1.2 * @math.cos(two_pi * 10.0 * t + 0.25) +
    1.0 * @math.cos(two_pi * 10.55 * t - 0.6)
  })
  // Uniform signal for Multitaper & Burg AR (N=128, fs=100 Hz)
  let y_unif : Array[Double] = Array::makei(128, fn(i) {
    let t = i.to_double() / 100.0
    1.5 * @math.cos(two_pi * 12.0 * t) +
    0.9 * @math.cos(two_pi * 31.0 * t + 0.4) +
    0.15 * @math.sin(two_pi * 43.0 * t)
  })
  // Dual damped ringdown for Prony (N=64, fs=100 Hz)
  let y_prony : Array[Double] = Array::makei(64, fn(i) {
    let t = i.to_double() / 100.0
    2.0 * @math.exp(-2.5 * t) * @math.cos(two_pi * 8.0 * t + 0.3) +
    1.2 * @math.exp(-4.0 * t) * @math.cos(two_pi * 22.5 * t - 0.7)
  })
  (t_irr, y_irr, y_twin, y_unif, y_prony)
}

///|
fn main {
  let (t_irr, y_irr, y_twin, y_unif, y_prony) = build_demo_signals()
  let lomb = match @spectrum.lomb_scargle(t_irr, y_irr) {
    Ok(r) => r
    Err(e) => {
      println("{\"ok\":false,\"error\":\"\{e.message()}\"}")
      return
    }
  }
  let mtm = match @spectrum.multitaper_psd(y_unif, 100.0, nw=3.5, k=5) {
    Ok(r) => r
    Err(e) => {
      println("{\"ok\":false,\"error\":\"\{e.message()}\"}")
      return
    }
  }
  let burg = match @spectrum.ar_burg(y_unif, 6, sample_rate_hz=100.0) {
    Ok(r) => r
    Err(e) => {
      println("{\"ok\":false,\"error\":\"\{e.message()}\"}")
      return
    }
  }
  let esprit = match
    @spectrum.esprit_frequencies(y_twin, 64.0, 4, subspace_dim=20) {
    Ok(r) => r
    Err(e) => {
      println("{\"ok\":false,\"error\":\"\{e.message()}\"}")
      return
    }
  }
  let prony = match
    @spectrum.prony_decompose(y_prony, 4, sample_rate_hz=100.0) {
    Ok(r) => r
    Err(e) => {
      println("{\"ok\":false,\"error\":\"\{e.message()}\"}")
      return
    }
  }
  println(
    "{\"ok\":true,\"schema\":\"miemie1231.spectrum.summary.v1\",\"lomb_peak_hz\":\{lomb.peak_frequency_hz},\"lomb_peak_power\":\{lomb.peak_power},\"lomb_peak_fap\":\{lomb.peak_fap},\"mtm_k\":\{mtm.k},\"mtm_lambda0\":\{mtm.taper_ratios[0]},\"burg_stable\":\{burg.is_stable},\"burg_max_pole_radius\":\{burg.max_pole_radius},\"esprit_peaks_hz\":[\{esprit.frequencies_hz[0]},\{esprit.frequencies_hz[1]}],\"prony_modes\":\{prony.modes.length()},\"prony_residual\":\{prony.relative_residual}}",
  )
}
