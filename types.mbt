///|
/// Structured fail-closed error type for all `MieMie1231/spectrum` operations.
#derive(Debug, Eq)
pub(all) enum SpectrumError {
  InvalidInput(String)
  EncodingError(String)
  ParseError(Int32, String)
  NumericalError(String)
  SizeLimitExceeded(Int32, Int32)
}

///|
/// Human-readable error message for diagnostics and CLI reporting.
pub fn SpectrumError::message(self : SpectrumError) -> String {
  match self {
    InvalidInput(msg) => "invalid input: \{msg}"
    EncodingError(msg) => "encoding error: \{msg}"
    ParseError(line, msg) => "parse error at line \{line}: \{msg}"
    NumericalError(msg) => "numerical error: \{msg}"
    SizeLimitExceeded(actual, limit) =>
      "input size \{actual} bytes exceeds maximum allowed \{limit} bytes"
  }
}

///|
pub impl Show for SpectrumError with fn output(self, logger) {
  logger.write_string(self.message())
}

///|
/// Maximum accepted raw input byte size (16 MiB), matching the CLI fail-closed cap.
pub const MAX_INPUT_BYTES : Int32 = 16777216

///|
/// Double-precision complex number for FFT, AR pole extraction, ESPRIT, and Prony.
#derive(Debug, Eq)
pub(all) struct Complex {
  re : Double
  im : Double
}

///|
/// Construct a complex number `re + i * im`.
pub fn Complex::new(re : Double, im : Double) -> Complex {
  { re, im, }
}

///|
/// Complex magnitude squared `re^2 + im^2`.
pub fn Complex::norm2(self : Complex) -> Double {
  self.re * self.re + self.im * self.im
}

///|
/// Complex magnitude `sqrt(re^2 + im^2)`.
pub fn Complex::abs(self : Complex) -> Double {
  self.norm2().sqrt()
}

///|
/// Complex argument `atan2(im, re)` in radians `[-pi, pi]`.
pub fn Complex::arg(self : Complex) -> Double {
  @math.atan2(self.im, self.re)
}

///|
/// Complex conjugate `re - i * im`.
pub fn Complex::conj(self : Complex) -> Complex {
  { re: self.re, im: -self.im, }
}

///|
/// Complex addition.
pub fn Complex::add(self : Complex, other : Complex) -> Complex {
  { re: self.re + other.re, im: self.im + other.im, }
}

///|
/// Complex subtraction.
pub fn Complex::sub(self : Complex, other : Complex) -> Complex {
  { re: self.re - other.re, im: self.im - other.im, }
}

///|
/// Complex multiplication.
pub fn Complex::mul(self : Complex, other : Complex) -> Complex {
  {
    re: self.re * other.re - self.im * other.im,
    im: self.re * other.im + self.im * other.re,
  }
}

///|
/// Complex division using Smith's overflow-safe scaling.
pub fn Complex::div(
  self : Complex,
  other : Complex,
) -> Result[Complex, SpectrumError] {
  let ar = other.re.abs()
  let ai = other.im.abs()
  if ar == 0.0 && ai == 0.0 {
    return Err(NumericalError("complex division by zero"))
  }
  if ar >= ai {
    let r = other.im / other.re
    let denom = other.re + other.im * r
    Ok({
      re: (self.re + self.im * r) / denom,
      im: (self.im - self.re * r) / denom,
    })
  } else {
    let r = other.re / other.im
    let denom = other.im + other.re * r
    Ok({
      re: (self.re * r + self.im) / denom,
      im: (self.im * r - self.re) / denom,
    })
  }
}

///|
/// Supported physical time units for CSV time-series datasets.
/// All timestamps are normalized internally to seconds (Hz frequency domain).
#derive(Debug, Eq)
pub(all) enum TimeUnit {
  Seconds
  Milliseconds
  Days
}

///|
/// Conversion factor from a `TimeUnit` to SI seconds.
pub fn TimeUnit::to_seconds_scale(self : TimeUnit) -> Double {
  match self {
    Seconds => 1.0
    Milliseconds => 0.001
    Days => 86400.0
  }
}

///|
/// Canonical header string for a `TimeUnit`.
pub fn TimeUnit::label(self : TimeUnit) -> String {
  match self {
    Seconds => "s"
    Milliseconds => "ms"
    Days => "day"
  }
}

///|
/// Parsed time-series signal with physical timestamps normalized to seconds.
#derive(Debug, Eq)
pub(all) struct SignalDataset {
  name : String
  time_unit : TimeUnit
  sample_rate_hz : Double?
  times_s : Array[Double]
  values : Array[Double]
  uncertainties : Array[Double]?
  is_uniform : Bool
}

///|
/// Normalization modes for the Lomb-Scargle periodogram (matching Astropy).
#derive(Debug, Eq)
pub(all) enum LombNormalization {
  Standard
  Model
  Log
  Psd
}

///|
/// Configuration for Standard or Floating-Mean Lomb-Scargle periodogram.
#derive(Debug, Eq)
pub(all) struct LombConfig {
  floating_mean : Bool
  center_data : Bool
  normalization : LombNormalization
}

///|
/// Default Lomb-Scargle config: Generalized Floating-Mean (Zechmeister & Kurster 2009),
/// centered data, Standard `[0, 1]` normalization.
pub fn LombConfig::default() -> LombConfig {
  { floating_mean: true, center_data: true, normalization: Standard, }
}

///|
/// Best-fit sinusoidal model `a * cos(2*pi*f*t) + b * sin(2*pi*f*t) + offset`.
#derive(Debug, Eq)
pub(all) struct SinusoidFit {
  frequency_hz : Double
  cos_coeff : Double
  sin_coeff : Double
  offset : Double
  amplitude : Double
  phase_rad : Double
  power : Double
}

///|
/// Output of a Lomb-Scargle periodogram evaluation.
#derive(Debug, Eq)
pub(all) struct LombResult {
  frequencies_hz : Array[Double]
  power : Array[Double]
  peak_frequency_hz : Double
  peak_power : Double
  peak_fap : Double
  fap_level_01 : Double
  fap_level_001 : Double
  best_fit : SinusoidFit
  normalization : LombNormalization
  floating_mean : Bool
  sample_count : Int32
  max_frequency_hz : Double
  time_variance_s2 : Double
}

///|
/// Discrete Prolate Spheroidal Sequences (Slepian tapers) and concentration ratios.
#derive(Debug, Eq)
pub(all) struct DpssResult {
  n : Int32
  nw : Double
  k : Int32
  tapers : Array[Array[Double]]
  ratios : Array[Double]
  tridiag_eigenvalues : Array[Double]
}

///|
/// Weighting scheme for Thomson Multitaper PSD estimation.
#derive(Debug, Eq)
pub(all) enum MultitaperWeighting {
  Uniform
  Eigen
  Adaptive
}

///|
/// Output of Thomson Multitaper spectral estimation.
#derive(Debug, Eq)
pub(all) struct MultitaperResult {
  frequencies_hz : Array[Double]
  psd : Array[Double]
  dof : Array[Double]
  taper_ratios : Array[Double]
  nw : Double
  k : Int32
  nfft : Int32
  sample_rate_hz : Double
  weighting : MultitaperWeighting
  eigenspectra_mean_power : Double
  signal_variance : Double
}

///|
/// Output of Thomson's Harmonic F-test for detecting phase-coherent lines in colored noise.
#derive(Debug, Eq)
pub(all) struct HarmonicFTestResult {
  frequencies_hz : Array[Double]
  f_values : Array[Double]
  p_values : Array[Double]
  line_amplitudes : Array[Double]
  peak_frequency_hz : Double
  peak_f_value : Double
  peak_p_value : Double
  dof_num : Int32
  dof_den : Int32
}

///|
/// Supported parametric Autoregressive (AR) estimators.
#derive(Debug, Eq)
pub(all) enum ArMethod {
  Burg
  YuleWalker
  ModifiedCovariance
}

///|
/// Information criterion for automatic AR order selection.
#derive(Debug, Eq)
pub(all) enum ArOrderCriterion {
  Aic
  Aicc
  Bic
  Fpe
}

///|
/// Estimated Autoregressive model `x[n] + sum_{k=1}^p a_k x[n-k] = e[n]`.
#derive(Debug, Eq)
pub(all) struct ArModel {
  estimator : ArMethod
  order : Int32
  ar_coeffs : Array[Double]
  variance : Double
  reflection_coeffs : Array[Double]
  poles : Array[Complex]
  max_pole_radius : Double
  is_stable : Bool
  sample_count : Int32
  sample_rate_hz : Double
}

///|
/// Evaluated continuous analytical AR PSD on a frequency grid.
#derive(Debug, Eq)
pub(all) struct ArPsdResult {
  model : ArModel
  frequencies_hz : Array[Double]
  psd : Array[Double]
  peak_frequency_hz : Double
  peak_psd : Double
}

///|
/// Automatic AR order selection summary across candidate orders `1..=max_order`.
#derive(Debug, Eq)
pub(all) struct ArOrderSelection {
  estimator : ArMethod
  criterion : ArOrderCriterion
  best_order : Int32
  orders : Array[Int32]
  scores : Array[Double]
  best_model : ArModel
}

///|
/// MDL / AIC subspace signal dimension estimate (Wax & Kailath 1985).
#derive(Debug, Eq)
pub(all) struct SubspaceOrderResult {
  subspace_dim : Int32
  snapshots : Int32
  eigenvalues : Array[Double]
  mdl_scores : Array[Double]
  aic_scores : Array[Double]
  mdl_signal_dim : Int32
  aic_signal_dim : Int32
  estimated_sinusoids : Int32
}

///|
/// MUSIC super-resolution pseudospectrum output.
#derive(Debug, Eq)
pub(all) struct MusicResult {
  frequencies_hz : Array[Double]
  pseudospectrum : Array[Double]
  peak_frequencies_hz : Array[Double]
  eigenvalues : Array[Double]
  subspace_dim : Int32
  signal_dim : Int32
  sample_rate_hz : Double
}

///|
/// TLS-ESPRIT gridless continuous frequency estimate.
#derive(Debug, Eq)
pub(all) struct EspritResult {
  frequencies_hz : Array[Double]
  amplitudes : Array[Double]
  phases_rad : Array[Double]
  eigenvalues : Array[Complex]
  subspace_dim : Int32
  signal_dim : Int32
  sample_rate_hz : Double
  used_tls : Bool
}

///|
/// Single physical damped-exponential component recovered by Prony's method:
/// `amplitude * exp(damping_per_s * t) * cos(2*pi*frequency_hz*t + phase_rad)`.
#derive(Debug, Eq)
pub(all) struct PronyMode {
  frequency_hz : Double
  damping_per_s : Double
  amplitude : Double
  phase_rad : Double
  pole : Complex
  is_real_mode : Bool
}

///|
/// Prony damped-exponential decomposition result.
#derive(Debug, Eq)
pub(all) struct PronyResult {
  order : Int32
  sample_rate_hz : Double
  modes : Array[PronyMode]
  ar_coeffs : Array[Double]
  reconstructed : Array[Double]
  relative_residual : Double
}

///|
/// Single named diagnostic check inside an independent audit certificate.
#derive(Debug, Eq)
pub(all) struct AuditCheck {
  name : String
  passed : Bool
  measured : Double
  tolerance : Double
  detail : String
}

///|
/// Independent fail-closed mathematical audit certificate.
#derive(Debug, Eq)
pub(all) struct AuditCertificate {
  domain : String
  certified : Bool
  checks : Array[AuditCheck]
  summary : String
}
