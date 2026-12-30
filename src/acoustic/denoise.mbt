// Online non-stationary speech denoising (Cohen MCRA noise tracking + Ephraim-Malah
// MMSE-LSA / Wiener gain) and multi-feature hangover state-machine VAD.

///|
/// Gain suppression rule used by `DenoiseStream` and `denoise_wiener`.
#derive(Eq)
pub(all) enum DenoiseMode {
  Wiener
  MmseLsa
}

///|
/// Exponential integral E1(x) approximation for MMSE-LSA log-spectral amplitude gain.
fn exp_int_e1(x : Double) -> Double {
  if x <= 1.0e-12 {
    return 27.0
  }
  if x > 30.0 {
    return 0.0
  }
  if x <= 1.0 {
    let mut sum = 0.0
    let mut term = 1.0
    for k = 1; k <= 20; k = k + 1 {
      term = -term * x / k.to_double()
      sum += term / k.to_double()
    }
    (-0.5772156649015329 - @math.ln(x) - sum).max(0.0)
  } else {
    // Abramowitz & Stegun rational approximation for x > 1.
    let num = x * x + 2.334733 * x + 0.250621
    let den = x * x + 3.330657 * x + 1.681534
    @math.exp(-x) / x * (num / den)
  }
}

///|
/// Streaming non-stationary speech denoiser using MCRA noise estimation and
/// Ephraim-Malah decision-directed prior SNR with MMSE-LSA or Wiener gain.
pub struct DenoiseStream {
  n_fft : Int32
  hop_length : Int32
  bins : Int32
  mode : DenoiseMode
  gain_floor : Double
  alpha_dd : Double
  win : Array[Double]
  in_buf : Array[Double]
  out_buf : Array[Double]
  mut in_pos : Int32
  mut out_read : Int32
  noise_psd : Array[Double]
  smooth_psd : Array[Double]
  min_psd : Array[Double]
  prev_gain_psd : Array[Double]
  mut frame_idx : Int32
}

///|
pub fn DenoiseStream::new(
  n_fft~ : Int32 = 256,
  hop_length~ : Int32 = 128,
  mode~ : DenoiseMode = MmseLsa,
  gain_floor~ : Double = 0.05,
  alpha_dd~ : Double = 0.96,
) -> DenoiseStream {
  let n = n_fft.max(16)
  let hop = hop_length.max(1).min(n)
  let bins = n / 2 + 1
  {
    n_fft: n,
    hop_length: hop,
    bins,
    mode,
    gain_floor: gain_floor.max(0.001).min(1.0),
    alpha_dd: alpha_dd.max(0.0).min(0.999),
    win: @window.generate(@window.WindowKind::Hann, n, periodic=true),
    in_buf: Array::make(n, 0.0),
    out_buf: Array::make(n + hop, 0.0),
    in_pos: 0,
    out_read: 0,
    noise_psd: Array::make(bins, 1.0e-6),
    smooth_psd: Array::make(bins, 1.0e-6),
    min_psd: Array::make(bins, 1.0e-6),
    prev_gain_psd: Array::make(bins, 1.0e-6),
    frame_idx: 0,
  }
}

///|
pub fn DenoiseStream::reset(self : DenoiseStream) -> Unit {
  for i = 0; i < self.in_buf.length(); i = i + 1 {
    self.in_buf[i] = 0.0
  }
  for i = 0; i < self.out_buf.length(); i = i + 1 {
    self.out_buf[i] = 0.0
  }
  for k = 0; k < self.bins; k = k + 1 {
    self.noise_psd[k] = 1.0e-6
    self.smooth_psd[k] = 1.0e-6
    self.min_psd[k] = 1.0e-6
    self.prev_gain_psd[k] = 1.0e-6
  }
  self.in_pos = 0
  self.out_read = 0
  self.frame_idx = 0
}

///|
fn DenoiseStream::process_frame(self : DenoiseStream) -> Unit {
  let n = self.n_fft
  let hop = self.hop_length
  let seg = Array::makei(n, fn(i) { self.in_buf[i] * self.win[i] })
  let spec = @fft.rfft(seg)
  let out_spec = Array::make(self.bins, @moonnum.Complex::new(0.0, 0.0))
  let is_init = self.frame_idx < 4
  for k = 0; k < self.bins; k = k + 1 {
    let c = spec[k]
    let p = (c.re * c.re + c.im * c.im).max(1.0e-12)
    // MCRA-style smoothed power and recursive minima tracking.
    if self.frame_idx == 0 {
      self.smooth_psd[k] = p
      self.min_psd[k] = p
      self.noise_psd[k] = p
    } else {
      let s_prev = self.smooth_psd[k]
      let s_cur = 0.8 * s_prev + 0.2 * p
      self.smooth_psd[k] = s_cur
      // Track minimum slowly downward, gently relax upward.
      let m_cur = if s_cur < self.min_psd[k] {
        0.7 * self.min_psd[k] + 0.3 * s_cur
      } else {
        0.998 * self.min_psd[k] + 0.002 * s_cur
      }
      self.min_psd[k] = m_cur.max(1.0e-12)
      let speech_ratio = s_cur / self.min_psd[k]
      // Probability of speech presence rises smoothly with ratio.
      let p_speech = if speech_ratio > 2.5 {
        0.92
      } else if speech_ratio > 1.5 {
        (speech_ratio - 1.5) * 0.92
      } else {
        0.05
      }
      let alpha_n = if is_init { 0.5 } else { 0.85 + 0.15 * p_speech }
      self.noise_psd[k] = alpha_n * self.noise_psd[k] + (1.0 - alpha_n) * p
    }
    let lam_n = self.noise_psd[k].max(1.0e-12)
    let gamma = (p / lam_n).min(1000.0) // a-posteriori SNR
    let xi_dd = self.alpha_dd * (self.prev_gain_psd[k] / lam_n) +
      (1.0 - self.alpha_dd) * (gamma - 1.0).max(0.0)
    let xi = xi_dd.max(1.0e-4) // a-priori SNR
    let g = match self.mode {
      Wiener => (xi / (1.0 + xi)).max(self.gain_floor).min(1.0)
      MmseLsa => {
        let ratio = xi / (1.0 + xi)
        let v = (ratio * gamma).max(1.0e-12)
        let g_lsa = ratio * @math.exp(0.5 * exp_int_e1(v))
        g_lsa.max(self.gain_floor).min(1.0)
      }
    }
    self.prev_gain_psd[k] = g * g * p
    out_spec[k] = @moonnum.Complex::new(c.re * g, c.im * g)
  }
  self.frame_idx += 1
  let time_seg = @fft.irfft(out_spec, n~)
  let ola_scale = hop.to_double() / (n.to_double() * 0.5)
  for i = 0; i < n; i = i + 1 {
    self.out_buf[i] += time_seg[i] * self.win[i] * ola_scale
  }
}

///|
pub fn DenoiseStream::step(self : DenoiseStream, x : Double) -> Double {
  let y = self.out_buf[self.out_read]
  self.out_buf[self.out_read] = 0.0
  self.in_buf[self.in_pos] = x
  self.in_pos += 1
  self.out_read += 1
  if self.out_read >= self.hop_length {
    self.process_frame()
    // Shift input buffer left by hop_length.
    let keep = self.n_fft - self.hop_length
    for i = 0; i < keep; i = i + 1 {
      self.in_buf[i] = self.in_buf[i + self.hop_length]
    }
    self.in_pos = keep
    // Shift output buffer left by hop_length.
    for i = 0; i < self.n_fft; i = i + 1 {
      self.out_buf[i] = self.out_buf[i + self.hop_length]
    }
    for i = self.n_fft; i < self.out_buf.length(); i = i + 1 {
      self.out_buf[i] = 0.0
    }
    self.out_read = 0
  }
  y
}

///|
pub impl @spec.StreamProcessor for DenoiseStream with fn step(self, x) {
  self.step(x)
}

///|
pub impl @spec.StreamProcessor for DenoiseStream with fn process_into(
  self,
  input,
  output,
) {
  for i = 0; i < input.length(); i = i + 1 {
    output.push(self.step(input[i]))
  }
  input.length()
}

///|
pub impl @spec.StreamProcessor for DenoiseStream with fn reset(self) {
  self.reset()
}

///|
pub impl @spec.StreamProcessor for DenoiseStream with fn latency_samples(self) {
  self.n_fft
}

///|
/// Offline non-stationary Wiener / MMSE-LSA denoising wrapper.
pub fn denoise_wiener(
  x : ArrayView[Double],
  n_fft~ : Int32 = 256,
  hop_length~ : Int32 = 128,
  mode~ : DenoiseMode = MmseLsa,
  gain_floor~ : Double = 0.05,
) -> Array[Double] {
  if x.length() == 0 {
    return []
  }
  let ds = DenoiseStream::new(n_fft~, hop_length~, mode~, gain_floor~)
  let out : Array[Double] = []
  let _ = @spec.StreamProcessor::process_into(ds, x, out)
  out
}

///|
/// Voice Activity Detection state.
#derive(Eq, Debug)
pub(all) enum VadState {
  Silence
  Speech
}

///|
/// Multi-feature streaming Voice Activity Detector combining frame RMS energy,
/// spectral flatness measure (SFM), and zero-crossing rate with attack/hangover hysteresis.
pub struct VadStream {
  frame_len : Int32
  energy_threshold : Double
  sfm_threshold : Double
  attack_frames : Int32
  hangover_frames : Int32
  buf : Array[Double]
  mut pos : Int32
  mut state : VadState
  mut attack_cnt : Int32
  mut hangover_cnt : Int32
}

///|
pub fn VadStream::new(
  frame_len~ : Int32 = 256,
  energy_threshold~ : Double = 0.015,
  sfm_threshold~ : Double = 0.65,
  attack_frames~ : Int32 = 2,
  hangover_frames~ : Int32 = 6,
) -> VadStream {
  let n = frame_len.max(16)
  {
    frame_len: n,
    energy_threshold,
    sfm_threshold,
    attack_frames: attack_frames.max(1),
    hangover_frames: hangover_frames.max(0),
    buf: Array::make(n, 0.0),
    pos: 0,
    state: Silence,
    attack_cnt: 0,
    hangover_cnt: 0,
  }
}

///|
pub fn VadStream::state(self : VadStream) -> VadState {
  self.state
}

///|
pub fn VadStream::reset(self : VadStream) -> Unit {
  for i = 0; i < self.buf.length(); i = i + 1 {
    self.buf[i] = 0.0
  }
  self.pos = 0
  self.state = Silence
  self.attack_cnt = 0
  self.hangover_cnt = 0
}

///|
fn VadStream::classify_frame(self : VadStream) -> Bool {
  let n = self.frame_len
  let mut e = 0.0
  let mut zc = 0
  for i = 0; i < n; i = i + 1 {
    let v = self.buf[i]
    e += v * v
    if i > 0 {
      let prev = self.buf[i - 1]
      if (prev >= 0.0 && v < 0.0) || (prev < 0.0 && v >= 0.0) {
        zc += 1
      }
    }
  }
  let rms = (e / n.to_double()).sqrt()
  if rms < self.energy_threshold {
    return false
  }
  // Spectral flatness measure (geometric mean / arithmetic mean of power spectrum).
  let win = @window.generate(@window.WindowKind::Hann, n, periodic=true)
  let seg = Array::makei(n, fn(i) { self.buf[i] * win[i] })
  let spec = @fft.rfft(seg)
  let mut log_sum = 0.0
  let mut lin_sum = 0.0
  let bins = spec.length()
  for k = 1; k < bins; k = k + 1 {
    let p = (spec[k].re * spec[k].re + spec[k].im * spec[k].im).max(1.0e-18)
    log_sum += @math.ln(p)
    lin_sum += p
  }
  let eff_bins = (bins - 1).max(1).to_double()
  let geo = @math.exp(log_sum / eff_bins)
  let arith = lin_sum / eff_bins
  let sfm = if arith > 1.0e-18 { geo / arith } else { 1.0 }
  let zcr = zc.to_double() / (n - 1).max(1).to_double()
  // Tonal / harmonic speech has lower flatness than white noise and moderate ZCR.
  sfm < self.sfm_threshold || (rms > self.energy_threshold * 3.0 && zcr < 0.45)
}

///|
/// Feeds one sample and returns `1.0` when currently in `Speech`, `0.0` in `Silence`.
pub fn VadStream::step(self : VadStream, x : Double) -> Double {
  self.buf[self.pos] = x
  self.pos += 1
  if self.pos >= self.frame_len {
    self.pos = 0
    let active = self.classify_frame()
    match self.state {
      Silence =>
        if active {
          self.attack_cnt += 1
          if self.attack_cnt >= self.attack_frames {
            self.state = Speech
            self.hangover_cnt = self.hangover_frames
            self.attack_cnt = 0
          }
        } else {
          self.attack_cnt = 0
        }
      Speech =>
        if active {
          self.hangover_cnt = self.hangover_frames
        } else if self.hangover_cnt > 0 {
          self.hangover_cnt -= 1
        } else {
          self.state = Silence
        }
    }
  }
  match self.state {
    Speech => 1.0
    Silence => 0.0
  }
}

///|
pub impl @spec.StreamProcessor for VadStream with fn step(self, x) {
  self.step(x)
}

///|
pub impl @spec.StreamProcessor for VadStream with fn process_into(
  self,
  input,
  output,
) {
  for i = 0; i < input.length(); i = i + 1 {
    output.push(self.step(input[i]))
  }
  input.length()
}

///|
pub impl @spec.StreamProcessor for VadStream with fn reset(self) {
  self.reset()
}

///|
pub impl @spec.StreamProcessor for VadStream with fn latency_samples(self) {
  self.frame_len
}
