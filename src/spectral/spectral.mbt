///|
/// Short-time Fourier transform of `x`: frames of length `n_fft`, hop `hop_length`, multiplied by `win` and transformed with a one-sided real FFT.
pub fn stft(
  x : ArrayView[Double],
  n_fft : Int32,
  hop_length : Int32,
  win : ArrayView[Double],
) -> Array[Array[@moonnum.Complex]] {
  if n_fft <= 0 || hop_length <= 0 || x.length() < n_fft {
    return []
  }
  let frames : Array[Array[@moonnum.Complex]] = []
  let mut pos = 0
  while pos + n_fft <= x.length() {
    let seg = Array::make(n_fft, 0.0)
    for i = 0; i < n_fft; i = i + 1 {
      let w = if i < win.length() { win[i] } else { 1.0 }
      seg[i] = x[pos + i] * w
    }
    frames.push(@fft.rfft(seg))
    pos = pos + hop_length
  }
  frames
}

///|
/// Inverse STFT with overlap-add normalisation; non-negative `length` trims the result to that many samples.
pub fn istft(
  frames : ArrayView[Array[@moonnum.Complex]],
  n_fft : Int32,
  hop_length : Int32,
  win : ArrayView[Double],
  length~ : Int32 = -1,
) -> Array[Double] {
  if frames.length() == 0 || n_fft <= 0 || hop_length <= 0 {
    return []
  }
  let total_len = (frames.length() - 1) * hop_length + n_fft
  let num = Array::make(total_len, 0.0)
  let denom = Array::make(total_len, 0.0)
  for f_idx = 0; f_idx < frames.length(); f_idx = f_idx + 1 {
    let time_seg = @fft.irfft(frames[f_idx], n=n_fft)
    let start = f_idx * hop_length
    for i = 0; i < n_fft; i = i + 1 {
      let w = if i < win.length() { win[i] } else { 1.0 }
      let s = if i < time_seg.length() { time_seg[i] } else { 0.0 }
      num[start + i] = num[start + i] + s * w
      denom[start + i] = denom[start + i] + w * w
    }
  }
  let out_len = if length >= 0 && length <= total_len {
    length
  } else {
    total_len
  }
  let out = Array::make(out_len, 0.0)
  for i = 0; i < out_len; i = i + 1 {
    if denom[i] > 1.0e-12 {
      out[i] = num[i] / denom[i]
    }
  }
  out
}

///|
/// Hann-windowed periodogram estimate of one-sided power spectral density; returns frequency bins and PSD values.
pub fn periodogram(
  x : ArrayView[Double],
  fs~ : Double = 1.0,
) -> (Array[Double], Array[Double]) {
  let n = x.length()
  if n == 0 {
    return ([], [])
  }
  let win = @window.generate(@window.WindowKind::Hann, n, periodic=true)
  let mut w2_sum = 0.0
  let seg = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    seg[i] = x[i] * win[i]
    w2_sum = w2_sum + win[i] * win[i]
  }
  let spec = @fft.rfft(seg)
  let freqs = @fft.rfftfreq(n, d=1.0 / fs)
  let psd = Array::make(spec.length(), 0.0)
  let scale = 1.0 / (fs * w2_sum)
  for k = 0; k < spec.length(); k = k + 1 {
    let c = spec[k]
    let p = (c.re * c.re + c.im * c.im) * scale
    let onesided = if k > 0 && (n % 2 == 1 || k < spec.length() - 1) {
      2.0
    } else {
      1.0
    }
    psd[k] = p * onesided
  }
  (freqs, psd)
}

///|
/// Welch averaged periodogram over Hann-windowed frames; returns frequencies and PSD values.
pub fn welch(
  x : ArrayView[Double],
  n_fft : Int32,
  hop_length : Int32,
  fs~ : Double = 1.0,
) -> (Array[Double], Array[Double]) {
  if n_fft <= 0 || hop_length <= 0 || x.length() < n_fft {
    return ([], [])
  }
  let win = @window.generate(@window.WindowKind::Hann, n_fft, periodic=true)
  let mut w2_sum = 0.0
  for w in win {
    w2_sum = w2_sum + w * w
  }
  let frames = stft(x, n_fft, hop_length, win[:])
  let freqs = @fft.rfftfreq(n_fft, d=1.0 / fs)
  let bins = freqs.length()
  let psd = Array::make(bins, 0.0)
  let scale = 1.0 / (fs * w2_sum * frames.length().to_double())
  for frame in frames {
    for k = 0; k < bins; k = k + 1 {
      let c = frame[k]
      let p = (c.re * c.re + c.im * c.im) * scale
      let onesided = if k > 0 && (n_fft % 2 == 1 || k < bins - 1) {
        2.0
      } else {
        1.0
      }
      psd[k] = psd[k] + p * onesided
    }
  }
  (freqs, psd)
}

///|
/// Instantaneous amplitude envelope of `x` via the analytic signal.
pub fn hilbert_envelope(x : ArrayView[Double]) -> Array[Double] {
  let n = x.length()
  if n == 0 {
    return []
  }
  let cx : Array[@moonnum.Complex] = []
  for v in x {
    cx.push(@moonnum.Complex::new(v, 0.0))
  }
  let spec = @fft.fft(cx)
  let h = Array::make(n, 0.0)
  h[0] = 1.0
  if n % 2 == 0 {
    h[n / 2] = 1.0
    for k = 1; k < n / 2; k = k + 1 {
      h[k] = 2.0
    }
  } else {
    for k = 1; k <= (n - 1) / 2; k = k + 1 {
      h[k] = 2.0
    }
  }
  for k = 0; k < n; k = k + 1 {
    spec[k] = @moonnum.Complex::new(spec[k].re * h[k], spec[k].im * h[k])
  }
  let analytic = @fft.ifft(spec)
  analytic.map(fn(c) { (c.re * c.re + c.im * c.im).sqrt() })
}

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
