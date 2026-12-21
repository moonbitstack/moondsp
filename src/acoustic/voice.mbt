// Voice/speech primitives: energy VAD segments, spectral gating noise reduction,
// and Linear Predictive Coding (LPC) via Levinson-Durbin recursion.

///|
/// Energy-based voice activity detection returning active `(start_sample, end_sample)` spans.
pub fn vad_segments(
  x : ArrayView[Double],
  frame_length~ : Int32 = 256,
  hop_length~ : Int32 = 128,
  threshold~ : Double = 0.02,
) -> Array[(Int32, Int32)] {
  let n = x.length()
  let segs : Array[(Int32, Int32)] = []
  let mut active = false
  let mut start = 0
  let mut pos = 0
  while pos < n {
    let end = (pos + frame_length).min(n)
    let len = end - pos
    let mut e = 0.0
    for i = pos; i < end; i = i + 1 {
      e += x[i] * x[i]
    }
    let rms = (e / len.max(1).to_double()).sqrt()
    if rms >= threshold {
      if !active {
        active = true
        start = pos
      }
    } else if active {
      active = false
      segs.push((start, pos))
    }
    pos += hop_length
  }
  if active {
    segs.push((start, n))
  }
  segs
}

///|
/// STFT spectral gating noise reduction suppressing bins below `gain_floor` * noise estimate.
pub fn spectral_gate(
  x : ArrayView[Double],
  noise : ArrayView[Double],
  n_fft~ : Int32 = 256,
  hop_length~ : Int32 = 128,
  attenuation~ : Double = 0.1,
  threshold_ratio~ : Double = 1.5,
) -> Array[Double] {
  let win = @window.generate(@window.WindowKind::Hann, n_fft, periodic=true)
  let n_frames = @spectral.stft(noise, n_fft, hop_length, win[:])
  let bins = n_fft / 2 + 1
  let n_profile = Array::make(bins, 0.0)
  if n_frames.length() > 0 {
    for f in n_frames {
      for k = 0; k < bins; k = k + 1 {
        let m = (f[k].re * f[k].re + f[k].im * f[k].im).sqrt()
        n_profile[k] += m
      }
    }
    for k = 0; k < bins; k = k + 1 {
      n_profile[k] /= n_frames.length().to_double()
    }
  }
  let s_frames = @spectral.stft(x, n_fft, hop_length, win[:])
  let gated = s_frames.map(fn(f) {
    Array::makei(f.length(), fn(k) {
      let m = (f[k].re * f[k].re + f[k].im * f[k].im).sqrt()
      if m < n_profile[k] * threshold_ratio {
        @moonnum.Complex::new(f[k].re * attenuation, f[k].im * attenuation)
      } else {
        f[k]
      }
    })
  })
  @spectral.istft(gated[:], n_fft, hop_length, win[:], length=x.length())
}

///|
/// Linear Predictive Coding coefficients `[1.0, a_1, ..., a_order]` via Levinson-Durbin
/// recursion over the biased autocorrelation sequence.
pub fn lpc(x : ArrayView[Double], order : Int32) -> Array[Double] {
  let n = x.length()
  if order <= 0 || n == 0 {
    return [1.0]
  }
  let r = Array::make(order + 1, 0.0)
  for lag = 0; lag <= order; lag = lag + 1 {
    let mut s = 0.0
    for i = 0; i < n - lag; i = i + 1 {
      s += x[i] * x[i + lag]
    }
    r[lag] = s
  }
  let a = Array::make(order + 1, 0.0)
  a[0] = 1.0
  let mut err = r[0]
  if err <= 1.0e-30 {
    return a
  }
  for k = 1; k <= order; k = k + 1 {
    let mut acc = r[k]
    for j = 1; j < k; j = j + 1 {
      acc += a[j] * r[k - j]
    }
    let kappa = -acc / err
    let a_prev = a.copy()
    for j = 1; j < k; j = j + 1 {
      a[j] = a_prev[j] + kappa * a_prev[k - j]
    }
    a[k] = kappa
    err *= 1.0 - kappa * kappa
    if err <= 1.0e-30 {
      break
    }
  }
  a
}
