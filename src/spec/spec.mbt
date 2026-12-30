// Shared DSP contracts: structured `Refused` errors, `DspConfig` with
// three-tier `@moonknob.Merge` resolution, and the open `StreamProcessor` trait.

///|
/// Structured error raised when DSP parameters or signals violate invariants.
pub(all) suberror Refused {
  InvalidSampleRate(sr~ : Double, loc~ : String)
  InvalidCutoff(value~ : Double, reason~ : String, loc~ : String)
  InvalidOrder(order~ : Int32, reason~ : String, loc~ : String)
  InvalidBand(low~ : Double, high~ : Double, reason~ : String, loc~ : String)
  InvalidWindow(reason~ : String, loc~ : String)
  InvalidLength(len~ : Int32, reason~ : String, loc~ : String)
  InvalidRatio(up~ : Int32, down~ : Int32, loc~ : String)
  ColaViolation(n_fft~ : Int32, hop~ : Int32, loc~ : String)
  UnstableFilter(section~ : Int32, a1~ : Double, a2~ : Double, loc~ : String)
}

///|
pub fn Refused::message(self : Refused) -> String {
  match self {
    InvalidSampleRate(sr~, loc~) =>
      "invalid sample rate \{sr} (must be finite and > 0) at \{loc}"
    InvalidCutoff(value~, reason~, loc~) =>
      "invalid cutoff \{value}: \{reason} at \{loc}"
    InvalidOrder(order~, reason~, loc~) =>
      "invalid filter order \{order}: \{reason} at \{loc}"
    InvalidBand(low~, high~, reason~, loc~) =>
      "invalid frequency band [\{low}, \{high}]: \{reason} at \{loc}"
    InvalidWindow(reason~, loc~) => "invalid window: \{reason} at \{loc}"
    InvalidLength(len~, reason~, loc~) =>
      "invalid length \{len}: \{reason} at \{loc}"
    InvalidRatio(up~, down~, loc~) =>
      "invalid resampling ratio \{up}/\{down} (must be > 0) at \{loc}"
    ColaViolation(n_fft~, hop~, loc~) =>
      "COLA constraint violated for n_fft=\{n_fft}, hop=\{hop} at \{loc}"
    UnstableFilter(section~, a1~, a2~, loc~) =>
      "unstable SOS section \{section}: a1=\{a1}, a2=\{a2} at \{loc}"
  }
}

///|
pub impl Show for Refused with fn output(self, logger) {
  logger.write_string(self.message())
}

///|
pub impl @moonward.ErrorClassified for Refused with fn error_class(_self) {
  @moonward.ErrorClass::Refused
}

///|
/// Validates that a sample rate is finite and strictly positive.
#callsite(autofill(loc))
pub fn require_sample_rate(sr : Double, loc~ : SourceLoc) -> Unit raise Refused {
  if !(sr > 0.0) || sr.is_inf() || sr.is_nan() {
    raise InvalidSampleRate(sr~, loc=loc.to_string())
  }
}

///|
/// Validates a normalised cutoff frequency strictly inside `(0, 1)`.
#callsite(autofill(loc))
pub fn require_cutoff(
  cutoff_norm : Double,
  loc~ : SourceLoc,
) -> Unit raise Refused {
  if !(cutoff_norm > 0.0 && cutoff_norm < 1.0) {
    raise InvalidCutoff(
      value=cutoff_norm,
      reason="must be strictly in (0, 1)",
      loc=loc.to_string(),
    )
  }
}

///|
/// Validates a normalised frequency band `0 < low < high < 1`.
#callsite(autofill(loc))
pub fn require_band(
  low_norm : Double,
  high_norm : Double,
  loc~ : SourceLoc,
) -> Unit raise Refused {
  if !(low_norm > 0.0 && low_norm < high_norm && high_norm < 1.0) {
    raise InvalidBand(
      low=low_norm,
      high=high_norm,
      reason="must satisfy 0 < low < high < 1",
      loc=loc.to_string(),
    )
  }
}

///|
/// Validates a strictly positive filter order.
#callsite(autofill(loc))
pub fn require_order(order : Int32, loc~ : SourceLoc) -> Unit raise Refused {
  if order <= 0 {
    raise InvalidOrder(
      order~,
      reason="must be strictly positive",
      loc=loc.to_string(),
    )
  }
}

///|
/// Open protocol implemented by all stateful streaming DSP processors.
/// Callers can chain built-in filters, resamplers, denoisers, loudness meters,
/// or custom third-party effects uniformly without heap churn per sample.
pub(open) trait StreamProcessor {
  /// Advances state by one input sample and returns one output sample.
  fn step(Self, Double) -> Double
  /// Processes `input` into `output`, returning the number of samples written.
  fn process_into(Self, ArrayView[Double], Array[Double]) -> Int32
  /// Clears all internal delay lines and adaptive state.
  fn reset(Self) -> Unit
  /// Nominal algorithmic delay in samples.
  fn latency_samples(Self) -> Int32
}

///|
/// Convenience helper processing a slice through any `&StreamProcessor`.
pub fn process_stream(
  proc : &StreamProcessor,
  input : ArrayView[Double],
) -> Array[Double] {
  let out : Array[Double] = []
  let _ = proc.process_into(input, out)
  out
}

///|
/// Shared spectral & framing configuration resolved via `@moonknob.Merge`.
#derive(Eq, Debug)
pub(all) struct DspConfig {
  sample_rate : Double
  n_fft : Int32
  hop_length : Int32
  strict_cola : Bool
  cola_tol : Double
  center : Bool
}

///|
/// Default DSP configuration (`16 kHz`, `n_fft = 512`, `hop = 128`).
pub fn DspConfig::default() -> DspConfig {
  {
    sample_rate: 16000.0,
    n_fft: 512,
    hop_length: 128,
    strict_cola: true,
    cola_tol: 1.0e-6,
    center: false,
  }
}

///|
/// Constructs a `DspConfig` with optional overrides over defaults.
pub fn DspConfig::new(
  sample_rate~ : Double = 16000.0,
  n_fft~ : Int32 = 512,
  hop_length~ : Int32 = 128,
  strict_cola~ : Bool = true,
  cola_tol~ : Double = 1.0e-6,
  center~ : Bool = false,
) -> DspConfig {
  { sample_rate, n_fft, hop_length, strict_cola, cola_tol, center, }
}

///|
/// Resolves `DspConfig` across `Preset < Config < Flat` using `@moonknob.Merge`.
#callsite(autofill(loc))
pub fn DspConfig::resolve(
  base? : DspConfig,
  sample_rate? : Double,
  n_fft? : Int32,
  hop_length? : Int32,
  strict_cola? : Bool,
  cola_tol? : Double,
  center? : Bool,
  wins~ : @moonknob.Wins = @moonknob.Wins::Extra,
  clash~ : @moonknob.OnClash[DspConfig] = @moonknob.OnClash::Ignore,
  loc~ : SourceLoc,
) -> DspConfig {
  let preset = DspConfig::default()
  let cfg = match base {
    Some(b) => b
    None => preset
  }
  let m = @moonknob.Merge::new(wins)
  let merged : DspConfig = {
    sample_rate: m.pick("sample_rate", cfg.sample_rate, sample_rate),
    n_fft: m.pick("n_fft", cfg.n_fft, n_fft),
    hop_length: m.pick("hop_length", cfg.hop_length, hop_length),
    strict_cola: m.pick("strict_cola", cfg.strict_cola, strict_cola),
    cola_tol: m.pick("cola_tol", cfg.cola_tol, cola_tol),
    center: m.pick("center", cfg.center, center),
  }
  m.settle(clash, cfg, merged, "DspConfig::resolve", loc~)
}

///|
/// Validates configuration invariants, raising `Refused` on violations.
#callsite(autofill(loc))
pub fn DspConfig::validate(
  self : DspConfig,
  loc~ : SourceLoc,
) -> Unit raise Refused {
  require_sample_rate(self.sample_rate, loc~)
  if self.n_fft <= 0 {
    raise InvalidLength(
      len=self.n_fft,
      reason="n_fft must be positive",
      loc=loc.to_string(),
    )
  }
  if self.hop_length <= 0 || self.hop_length > self.n_fft {
    raise InvalidLength(
      len=self.hop_length,
      reason="hop_length must be in 1..=n_fft",
      loc=loc.to_string(),
    )
  }
  if !(self.cola_tol > 0.0) || self.cola_tol.is_nan() {
    raise InvalidWindow(
      reason="cola_tol must be finite and positive",
      loc=loc.to_string(),
    )
  }
}
