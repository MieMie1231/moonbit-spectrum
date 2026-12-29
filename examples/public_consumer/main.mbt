///|
fn main {
  // Exercise public APIs from an external consumer module across all 3 backends
  let csv = "# NAME: consumer_ms\n# TIME_UNIT: ms\nt,y\n0,1.0\n250,0.0\n500,-1.0\n750,0.0\n1000,1.0\n1250,0.0\n1500,-1.0\n1750,0.0\n"
  let ds = match @spectrum.parse_signal_csv(csv) {
    Ok(d) => d
    Err(e) => {
      println("FAIL parse: \{e.message()}")
      return
    }
  }
  let freqs = match @spectrum.autofrequency(ds.times_s, maximum_frequency=2.0) {
    Ok(f) => f
    Err(e) => {
      println("FAIL autofreq: \{e.message()}")
      return
    }
  }
  let ls = match
    @spectrum.lomb_scargle(ds.times_s, ds.values, frequencies_hz=freqs) {
    Ok(r) => r
    Err(e) => {
      println("FAIL lomb: \{e.message()}")
      return
    }
  }
  let d = match @spectrum.dpss(32, 3.0, k=4) {
    Ok(r) => r
    Err(e) => {
      println("FAIL dpss: \{e.message()}")
      return
    }
  }
  let twin : Array[Double] = Array::makei(64, fn(i) {
    let t = i.to_double() / 64.0
    1.2 * @math.cos(2.0 * @math.PI * 10.0 * t) +
    1.0 * @math.cos(2.0 * @math.PI * 10.55 * t)
  })
  let es = match @spectrum.esprit_frequencies(twin, 64.0, 4, subspace_dim=20) {
    Ok(r) => r
    Err(e) => {
      println("FAIL esprit: \{e.message()}")
      return
    }
  }
  let burg = match @spectrum.ar_burg(twin, 6, sample_rate_hz=64.0) {
    Ok(m) => m
    Err(e) => {
      println("FAIL burg: \{e.message()}")
      return
    }
  }
  let ok = @spectrum.audit_lomb(ds.times_s, ds.values, ls).certified &&
    @spectrum.audit_dpss(d).certified &&
    @spectrum.audit_ar(twin, burg).certified &&
    @spectrum.audit_subspace(twin, esprit=es).certified
  println(
    "{\"consumer_ok\":\{ok},\"lomb_peak_hz\":\{ls.peak_frequency_hz},\"dpss_lambda0\":\{d.ratios[0]},\"esprit_f0\":\{es.frequencies_hz[0]},\"esprit_f1\":\{es.frequencies_hz[1]},\"burg_stable\":\{burg.is_stable}}",
  )
}
