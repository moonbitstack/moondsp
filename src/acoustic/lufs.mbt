// ITU-R BS.1770-5 / EBU R128 multi-channel loudness (LUFS/LKFS), Loudness Range (LRA),
// and 4x oversampled inter-sample true peak (dBTP) metering.

///|
/// Summary loudness report complying with ITU-R BS.1770-5 and EBU Tech 3341/3342.
#derive(Eq, Debug)
pub(all) struct LoudnessReport {
  integrated_lufs : Double
  short_term_lufs : Double
  momentary_lufs : Double
  lra_lu : Double
  true_peak_dbtp : Double
}

///|
/// Returns the two-stage BS.1770-5 K-weighting biquad cascade for any sample rate `fs`.
/// Stage 1: high-frequency shelf pre-filter (+4 dB). Stage 2: RLB high-pass filter.
pub fn k_weighting_sos(fs : Double) -> Array[@filter.SosSection] {
  // Exact analog pre-filter parameters from ITU-R BS.1770-4/5 Annex 1.
  let db = 3.999843853973347
  let f0 = 1681.974450955533
  let q_s = 0.7071752369554196
  let k1 = @math.tan(@math.PI * f0 / fs)
  let vh = @math.pow(10.0, db / 20.0)
  let vb = @math.pow(vh, 0.4996667741545416)
  let a0_1 = 1.0 + k1 / q_s + k1 * k1
  let s1 : @filter.SosSection = {
    b0: (vh + vb * k1 / q_s + k1 * k1) / a0_1,
    b1: 2.0 * (k1 * k1 - vh) / a0_1,
    b2: (vh - vb * k1 / q_s + k1 * k1) / a0_1,
    a0: 1.0,
    a1: 2.0 * (k1 * k1 - 1.0) / a0_1,
    a2: (1.0 - k1 / q_s + k1 * k1) / a0_1,
  }
  // Stage 2: Revised Low-frequency B-weighting (RLB) high-pass.
  let f0_2 = 38.13547087602444
  let q2 = 0.5003270373238773
  let k2 = @math.tan(@math.PI * f0_2 / fs)
  let a0_2 = 1.0 + k2 / q2 + k2 * k2
  let s2 : @filter.SosSection = {
    b0: 1.0 / a0_2,
    b1: -2.0 / a0_2,
    b2: 1.0 / a0_2,
    a0: 1.0,
    a1: 2.0 * (k2 * k2 - 1.0) / a0_2,
    a2: (1.0 - k2 / q2 + k2 * k2) / a0_2,
  }
  [s1, s2]
}

///|
fn energy_to_lufs(z : Double) -> Double {
  if z <= 1.0e-12 {
    -120.0
  } else {
    -0.691 + 10.0 * @math.log10(z)
  }
}

///|
fn lufs_to_energy(lufs : Double) -> Double {
  @math.pow(10.0, (lufs + 0.691) / 10.0)
}

///|
/// Default BS.1770-5 channel weighting factors (L, R, C = 1.0; Ls, Rs = 1.41).
pub fn default_channel_weights(channels : Int32) -> Array[Double] {
  Array::makei(channels, fn(ch) { if ch == 3 || ch == 4 { 1.41 } else { 1.0 } })
}

///|
/// Computes 4x oversampled inter-sample true peak in dBTP using a 4-phase Kaiser-sinc FIR.
pub fn true_peak_dbtp(x : ArrayView[Double]) -> Double {
  let n = x.length()
  if n == 0 {
    return -120.0
  }
  let up = 4
  let taps_per_phase = 12
  let total_taps = up * taps_per_phase
  let win = @window.generate(@window.WindowKind::Kaiser(6.0), total_taps)
  let center = (taps_per_phase - 1).to_double() * 0.5
  let phases : Array[Array[Double]] = []
  for p = 0; p < up; p = p + 1 {
    let frac = p.to_double() / up.to_double()
    let row = Array::make(taps_per_phase, 0.0)
    let mut sum = 0.0
    for t = 0; t < taps_per_phase; t = t + 1 {
      let u = t.to_double() - center - frac
      let sinc_v = if u.abs() < 1.0e-12 {
        1.0
      } else {
        @math.sin(@math.PI * u) / (@math.PI * u)
      }
      let widx = (t * up + p).max(0).min(total_taps - 1)
      row[t] = sinc_v * win[widx]
      sum += row[t]
    }
    if sum.abs() > 1.0e-12 {
      for t = 0; t < taps_per_phase; t = t + 1 {
        row[t] /= sum
      }
    }
    phases.push(row)
  }
  let mut max_peak = 0.0
  for i = 0; i < n; i = i + 1 {
    let av = x[i].abs()
    if av > max_peak {
      max_peak = av
    }
    for p = 1; p < up; p = p + 1 {
      let taps = phases[p]
      let mut acc = 0.0
      for t = 0; t < taps_per_phase; t = t + 1 {
        let idx = i - taps_per_phase / 2 + t
        if idx >= 0 && idx < n {
          acc += x[idx] * taps[t]
        }
      }
      let ap = acc.abs()
      if ap > max_peak {
        max_peak = ap
      }
    }
  }
  if max_peak <= 1.0e-12 {
    -120.0
  } else {
    20.0 * @math.log10(max_peak)
  }
}

///|
/// Stateful streaming ITU-R BS.1770-5 loudness meter supporting arbitrary channel counts.
pub struct LufsMeter {
  sample_rate : Double
  channels : Int32
  weights : Array[Double]
  filters : Array[@filter.SosStream]
  block_len : Int32 // 400 ms in samples
  hop_len : Int32 // 100 ms in samples
  ring : Array[Double] // per-sample weighted mean-square energy ring (3 s)
  mut ring_pos : Int32
  mut ring_filled : Int32
  mut hop_acc : Int32
  mut block_sum : Double
  mut block_count : Int32
  block_energies : Array[Double] // 400 ms blocks (100 ms step)
  short_energies : Array[Double] // 3 s blocks (100 ms step)
  mut peak_abs : Double
}

///|
pub fn LufsMeter::new(
  sample_rate~ : Double = 48000.0,
  channels~ : Int32 = 2,
  weights? : Array[Double],
) -> LufsMeter {
  let ch = channels.max(1)
  let sos = k_weighting_sos(sample_rate)
  let w = match weights {
    Some(ws) => ws
    None => default_channel_weights(ch)
  }
  let block_len = (0.4 * sample_rate).round().to_int().max(1)
  let hop_len = (0.1 * sample_rate).round().to_int().max(1)
  let st_len = (3.0 * sample_rate).round().to_int().max(block_len)
  {
    sample_rate,
    channels: ch,
    weights: w,
    filters: Array::makei(ch, fn(_) { @filter.SosStream::new(sos[:]) }),
    block_len,
    hop_len,
    ring: Array::make(st_len, 0.0),
    ring_pos: 0,
    ring_filled: 0,
    hop_acc: 0,
    block_sum: 0.0,
    block_count: 0,
    block_energies: [],
    short_energies: [],
    peak_abs: 0.0,
  }
}

///|
/// Clears all accumulated energy blocks, ring buffers, and K-weighting filter state.
pub fn LufsMeter::reset(self : LufsMeter) -> Unit {
  for f in self.filters {
    f.reset()
  }
  for i = 0; i < self.ring.length(); i = i + 1 {
    self.ring[i] = 0.0
  }
  self.ring_pos = 0
  self.ring_filled = 0
  self.hop_acc = 0
  self.block_sum = 0.0
  self.block_count = 0
  self.block_energies.clear()
  self.short_energies.clear()
  self.peak_abs = 0.0
}

///|
/// Feeds one multi-channel interleaved sample frame `[ch0, ch1, ...]`.
pub fn LufsMeter::process_frame(
  self : LufsMeter,
  frame : ArrayView[Double],
) -> Unit {
  let mut w_energy = 0.0
  for c = 0; c < self.channels && c < frame.length(); c = c + 1 {
    let raw = frame[c]
    let av = raw.abs()
    if av > self.peak_abs {
      self.peak_abs = av
    }
    let kw = self.filters[c].step(raw)
    let wt = if c < self.weights.length() { self.weights[c] } else { 1.0 }
    w_energy += wt * kw * kw
  }
  let ring_len = self.ring.length()
  let old = self.ring[self.ring_pos]
  self.ring[self.ring_pos] = w_energy
  self.ring_pos = (self.ring_pos + 1) % ring_len
  if self.ring_filled < ring_len {
    self.ring_filled += 1
  }
  let _ = old
  self.block_sum += w_energy
  self.block_count += 1
  self.hop_acc += 1
  if self.hop_acc >= self.hop_len {
    self.hop_acc = 0
    if self.ring_filled >= self.block_len {
      let mut m_sum = 0.0
      for i = 0; i < self.block_len; i = i + 1 {
        let idx = (self.ring_pos - 1 - i + ring_len) % ring_len
        m_sum += self.ring[idx]
      }
      self.block_energies.push(m_sum / self.block_len.to_double())
    }
    if self.ring_filled >= ring_len {
      let mut s_sum = 0.0
      for i = 0; i < ring_len; i = i + 1 {
        s_sum += self.ring[i]
      }
      self.short_energies.push(s_sum / ring_len.to_double())
    }
  }
}

///|
/// Computes the current ITU-R BS.1770-5 loudness summary.
pub fn LufsMeter::report(self : LufsMeter) -> LoudnessReport {
  let abs_gate = lufs_to_energy(-70.0)
  // Momentary (latest 400 ms block)
  let momentary_e = if self.block_energies.length() > 0 {
    self.block_energies[self.block_energies.length() - 1]
  } else if self.block_count > 0 {
    self.block_sum / self.block_count.to_double()
  } else {
    0.0
  }
  // Short-term (latest 3 s block)
  let short_term_e = if self.short_energies.length() > 0 {
    self.short_energies[self.short_energies.length() - 1]
  } else {
    momentary_e
  }
  // Integrated loudness with dual gating (-70 LKFS absolute, -10 dB relative).
  let gated_abs : Array[Double] = []
  let mut abs_sum = 0.0
  for e in self.block_energies {
    if e >= abs_gate {
      gated_abs.push(e)
      abs_sum += e
    }
  }
  let integrated_lufs = if gated_abs.length() == 0 {
    energy_to_lufs(momentary_e)
  } else {
    let mean_abs = abs_sum / gated_abs.length().to_double()
    let rel_gate = mean_abs * 0.1 // -10 dB relative threshold
    let mut rel_sum = 0.0
    let mut rel_cnt = 0
    for e in gated_abs {
      if e >= rel_gate {
        rel_sum += e
        rel_cnt += 1
      }
    }
    if rel_cnt > 0 {
      energy_to_lufs(rel_sum / rel_cnt.to_double())
    } else {
      energy_to_lufs(mean_abs)
    }
  }
  // Loudness Range (LRA) per EBU Tech 3342 on 3 s short-term blocks (-70 abs, -20 rel).
  let st_abs : Array[Double] = []
  let mut st_sum = 0.0
  for e in self.short_energies {
    if e >= abs_gate {
      st_abs.push(e)
      st_sum += e
    }
  }
  let lra_lu = if st_abs.length() >= 2 {
    let rel20 = st_sum / st_abs.length().to_double() * 0.01 // -20 dB
    let kept = st_abs.filter(fn(e) { e >= rel20 })
    if kept.length() >= 2 {
      kept.sort()
      let lo_idx = (kept.length().to_double() * 0.10).floor().to_int()
      let hi_idx = (kept.length().to_double() * 0.95)
        .floor()
        .to_int()
        .min(kept.length() - 1)
      (energy_to_lufs(kept[hi_idx]) - energy_to_lufs(kept[lo_idx])).max(0.0)
    } else {
      0.0
    }
  } else {
    0.0
  }
  let true_peak = if self.peak_abs <= 1.0e-12 {
    -120.0
  } else {
    20.0 * @math.log10(self.peak_abs)
  }
  {
    integrated_lufs,
    short_term_lufs: energy_to_lufs(short_term_e),
    momentary_lufs: energy_to_lufs(momentary_e),
    lra_lu,
    true_peak_dbtp: true_peak,
  }
}

///|
pub impl @spec.StreamProcessor for LufsMeter with fn step(self, x) {
  self.process_frame([x][:])
  x
}

///|
pub impl @spec.StreamProcessor for LufsMeter with fn process_into(
  self,
  input,
  output,
) {
  for i = 0; i < input.length(); i = i + 1 {
    self.process_frame([input[i]][:])
    output.push(input[i])
  }
  input.length()
}

///|
pub impl @spec.StreamProcessor for LufsMeter with fn reset(self) {
  self.reset()
}

///|
pub impl @spec.StreamProcessor for LufsMeter with fn latency_samples(self) {
  self.block_len
}

///|
/// Offline ITU-R BS.1770-5 loudness measurement over planar multi-channel audio `[ch][sample]`.
pub fn measure_lufs(
  channels : ArrayView[Array[Double]],
  sample_rate~ : Double = 48000.0,
) -> LoudnessReport {
  let n_ch = channels.length()
  if n_ch == 0 {
    return {
      integrated_lufs: -120.0,
      short_term_lufs: -120.0,
      momentary_lufs: -120.0,
      lra_lu: 0.0,
      true_peak_dbtp: -120.0,
    }
  }
  let mut max_len = 0
  let mut max_tp = -120.0
  for ch in channels {
    if ch.length() > max_len {
      max_len = ch.length()
    }
    let tp = true_peak_dbtp(ch[:])
    if tp > max_tp {
      max_tp = tp
    }
  }
  let meter = LufsMeter::new(sample_rate~, channels=n_ch)
  let frame = Array::make(n_ch, 0.0)
  for i = 0; i < max_len; i = i + 1 {
    for c = 0; c < n_ch; c = c + 1 {
      frame[c] = if i < channels[c].length() { channels[c][i] } else { 0.0 }
    }
    meter.process_frame(frame[:])
  }
  let rep = meter.report()
  { ..rep, true_peak_dbtp: max_tp, }
}
