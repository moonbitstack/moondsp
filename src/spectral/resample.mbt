// Polyphase rational resampling and streaming Kaiser-sinc arbitrary fractional resampler.

///|
/// Rational resampling by the factor `up / down` using a Kaiser-windowed polyphase FIR.
pub fn resample_poly(
  x : ArrayView[Double],
  up : Int32,
  down : Int32,
) -> Array[Double] {
  if x.length() == 0 || up <= 0 || down <= 0 {
    return []
  }
  let up_len = x.length() * up
  let upsampled = Array::make(up_len, 0.0)
  for i = 0; i < x.length(); i = i + 1 {
    upsampled[i * up] = x[i] * up.to_double()
  }
  let max_factor = if up >= down { up } else { down }
  let half_len = 4 * max_factor
  let numtaps = 2 * half_len + 1
  let cutoff = 1.0 / max_factor.to_double()
  let win = @window.generate(@window.WindowKind::Kaiser(5.0), numtaps)
  let h = Array::make(numtaps, 0.0)
  let mut hsum = 0.0
  for i = 0; i < numtaps; i = i + 1 {
    let t = (i - half_len).to_double()
    let sinc_v = if t == 0.0 {
      cutoff
    } else {
      @math.sin(@math.PI * cutoff * t) / (@math.PI * t)
    }
    h[i] = sinc_v * win[i]
    hsum = hsum + h[i]
  }
  if hsum != 0.0 {
    for i = 0; i < numtaps; i = i + 1 {
      h[i] = h[i] / hsum
    }
  }
  let out : Array[Double] = []
  let mut idx = 0
  while idx < up_len {
    let mut acc = 0.0
    for k = 0; k < numtaps; k = k + 1 {
      let src = idx + half_len - k
      if src >= 0 && src < up_len {
        acc = acc + upsampled[src] * h[k]
      }
    }
    out.push(acc)
    idx = idx + down
  }
  out
}

///|
/// High-density polyphase Kaiser-sinc streaming resampler supporting both exact
/// rational ratios `up / down` and dynamic fractional ratios for clock-drift recovery.
pub struct Resampler {
  phases : Array[Array[Double]]
  taps_per_phase : Int32
  n_phases : Int32
  mut ratio : Double // output_rate / input_rate
  mut step_in : Double // input samples consumed per output sample = 1 / ratio
  ring : Array[Double]
  mut pos : Int32
  mut phase_acc : Double
}

///|
fn build_kaiser_bank(
  n_phases : Int32,
  taps_per_phase : Int32,
  cutoff : Double,
  beta : Double,
) -> Array[Array[Double]] {
  let total_taps = n_phases * taps_per_phase
  let win = @window.generate(@window.WindowKind::Kaiser(beta), total_taps)
  let center = (taps_per_phase - 1).to_double() * 0.5
  let bank : Array[Array[Double]] = []
  for p = 0; p < n_phases; p = p + 1 {
    let frac = p.to_double() / n_phases.to_double()
    let row = Array::make(taps_per_phase, 0.0)
    let mut sum = 0.0
    for t = 0; t < taps_per_phase; t = t + 1 {
      let u = t.to_double() - center - frac
      let sinc_v = if u.abs() < 1.0e-12 {
        cutoff
      } else {
        @math.sin(@math.PI * cutoff * u) / (@math.PI * u)
      }
      // Index into prototype Kaiser window corresponding to fractional position.
      let win_pos = (t * n_phases + p) *
        (total_taps - 1) /
        (total_taps - 1).max(1)
      let widx = win_pos.max(0).min(total_taps - 1)
      // Mirror symmetric indexing so each branch peaks at its own center.
      let sym_u = (t.to_double() - frac) / taps_per_phase.to_double()
      let w_sym = (sym_u * (total_taps - 1).to_double())
        .round()
        .to_int()
        .max(0)
        .min(total_taps - 1)
      let _ = widx
      row[t] = sinc_v * win[w_sym]
      sum += row[t]
    }
    if sum.abs() > 1.0e-15 {
      for t = 0; t < taps_per_phase; t = t + 1 {
        row[t] /= sum
      }
    }
    bank.push(row)
  }
  bank
}

///|
/// Creates a streaming Kaiser-sinc resampler with output/input rate ratio `ratio`.
pub fn Resampler::new(
  ratio : Double,
  taps_per_phase~ : Int32 = 32,
  n_phases~ : Int32 = 256,
  beta~ : Double = 8.5,
) -> Resampler {
  let r = ratio.max(0.01).min(256.0)
  let tpp = taps_per_phase.max(8)
  let np = n_phases.max(16)
  // Anti-alias cutoff strictly below Nyquist when downsampling.
  let cutoff = if r < 1.0 { 0.92 * r } else { 0.96 }
  {
    phases: build_kaiser_bank(np, tpp, cutoff, beta),
    taps_per_phase: tpp,
    n_phases: np,
    ratio: r,
    step_in: 1.0 / r,
    ring: Array::make(tpp, 0.0),
    pos: 0,
    phase_acc: 0.0,
  }
}

///|
/// Creates a streaming Kaiser-sinc resampler for exact rational ratio `up / down`.
pub fn Resampler::rational(
  up : Int32,
  down : Int32,
  taps_per_phase~ : Int32 = 32,
  n_phases~ : Int32 = 256,
  beta~ : Double = 8.5,
) -> Resampler {
  let r = if down > 0 && up > 0 {
    up.to_double() / down.to_double()
  } else {
    1.0
  }
  Resampler::new(r, taps_per_phase~, n_phases~, beta~)
}

///|
/// Updates the dynamic resampling ratio (`output_rate / input_rate`) live.
pub fn Resampler::set_ratio(self : Resampler, ratio : Double) -> Unit {
  let r = ratio.max(0.01).min(256.0)
  self.ratio = r
  self.step_in = 1.0 / r
}

///|
/// Clears internal delay line and fractional phase accumulator.
pub fn Resampler::reset(self : Resampler) -> Unit {
  for i = 0; i < self.ring.length(); i = i + 1 {
    self.ring[i] = 0.0
  }
  self.pos = 0
  self.phase_acc = 0.0
}

///|
fn Resampler::eval_phase(self : Resampler, frac : Double) -> Double {
  let n = self.taps_per_phase
  let scaled = frac * self.n_phases.to_double()
  let idx0 = scaled.floor().to_int().max(0).min(self.n_phases - 1)
  let idx1 = (idx0 + 1) % self.n_phases
  let alpha = scaled - idx0.to_double()
  let b0 = self.phases[idx0]
  let b1 = self.phases[idx1]
  // Note: when wrapping past last branch, branch 0 shifts by 1 input sample.
  let wrap = if idx0 + 1 == self.n_phases { 1 } else { 0 }
  let mut acc = 0.0
  for k = 0; k < n; k = k + 1 {
    let r_idx = (self.pos - n + k + n) % n
    let c0 = b0[k]
    let c1 = if wrap == 0 { b1[k] } else if k == 0 { 0.0 } else { b1[k - 1] }
    acc += self.ring[r_idx] * (c0 + alpha * (c1 - c0))
  }
  acc
}

///|
/// Feeds one input sample and appends any produced output samples to `out`.
pub fn Resampler::push_sample(
  self : Resampler,
  x : Double,
  out : Array[Double],
) -> Unit {
  let n = self.taps_per_phase
  self.ring[self.pos] = x
  self.pos = (self.pos + 1) % n
  while self.phase_acc < 1.0 {
    out.push(self.eval_phase(self.phase_acc))
    self.phase_acc += self.step_in
  }
  self.phase_acc -= 1.0
}

///|
/// Processes an input chunk, returning all produced resampled outputs.
pub fn Resampler::process_chunk(
  self : Resampler,
  input : ArrayView[Double],
) -> Array[Double] {
  let out : Array[Double] = []
  for i = 0; i < input.length(); i = i + 1 {
    self.push_sample(input[i], out)
  }
  out
}

///|
/// Flushes filter delay tail samples so output covers the full input duration.
pub fn Resampler::flush(self : Resampler, out : Array[Double]) -> Unit {
  let pad = self.taps_per_phase / 2
  for _i = 0; _i < pad; _i = _i + 1 {
    self.push_sample(0.0, out)
  }
}

///|
pub impl @spec.StreamProcessor for Resampler with fn step(self, x) {
  let buf : Array[Double] = []
  self.push_sample(x, buf)
  if buf.length() > 0 {
    buf[0]
  } else {
    0.0
  }
}

///|
pub impl @spec.StreamProcessor for Resampler with fn process_into(
  self,
  input,
  output,
) {
  let before = output.length()
  for i = 0; i < input.length(); i = i + 1 {
    self.push_sample(input[i], output)
  }
  output.length() - before
}

///|
pub impl @spec.StreamProcessor for Resampler with fn reset(self) {
  self.reset()
}

///|
pub impl @spec.StreamProcessor for Resampler with fn latency_samples(self) {
  self.taps_per_phase / 2
}

///|
/// Offline high-quality Kaiser-sinc fractional resampling by `ratio = out_rate / in_rate`.
pub fn resample_fractional(
  x : ArrayView[Double],
  ratio : Double,
  taps_per_phase~ : Int32 = 32,
  beta~ : Double = 8.5,
) -> Array[Double] {
  if x.length() == 0 || !(ratio > 0.0) {
    return []
  }
  let target_len = (x.length().to_double() * ratio).round().to_int().max(1)
  let rs = Resampler::new(ratio, taps_per_phase~, beta~)
  let raw = rs.process_chunk(x)
  rs.flush(raw)
  let delay = ((taps_per_phase / 2).to_double() * ratio).floor().to_int()
  let start = delay.max(0).min(raw.length())
  Array::makei(target_len, fn(i) {
    let idx = start + i
    if idx < raw.length() {
      raw[idx]
    } else {
      0.0
    }
  })
}

///|
/// Offline exact rational Kaiser-sinc resampling by factor `up / down`.
pub fn resample_sinc(
  x : ArrayView[Double],
  up : Int32,
  down : Int32,
  taps_per_phase~ : Int32 = 32,
  beta~ : Double = 8.5,
) -> Array[Double] {
  if x.length() == 0 || up <= 0 || down <= 0 {
    return []
  }
  resample_fractional(
    x,
    up.to_double() / down.to_double(),
    taps_per_phase~,
    beta~,
  )
}
