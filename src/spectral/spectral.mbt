// Time-frequency analysis: STFT/ISTFT, periodogram, Welch PSD, CSD, coherence, and Griffin-Lim.

///|
/// Short-time Fourier transform of `x`: frames of length `n_fft`, hop `hop_length`,
/// multiplied by `win` and transformed with a one-sided real FFT.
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
/// Config-validated STFT checking `DspConfig` invariants and COLA compliance when enabled.
#callsite(autofill(loc))
pub fn stft_config(
  x : ArrayView[Double],
  config : @spec.DspConfig,
  win : ArrayView[Double],
  loc~ : SourceLoc,
) -> Array[Array[@moonnum.Complex]] raise @spec.Refused {
  config.validate(loc~)
  if config.strict_cola &&
    win.length() > 0 &&
    !@window.check_cola(win, config.hop_length, tol=config.cola_tol) {
    raise @spec.Refused::ColaViolation(
      n_fft=config.n_fft,
      hop=config.hop_length,
      loc=loc.to_string(),
    )
  }
  stft(x, config.n_fft, config.hop_length, win)
}

///|
/// Inverse STFT with overlap-add normalisation; non-negative `length` trims the result.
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
/// Config-validated inverse STFT checking `DspConfig` invariants and NOLA compliance.
#callsite(autofill(loc))
pub fn istft_config(
  frames : ArrayView[Array[@moonnum.Complex]],
  config : @spec.DspConfig,
  win : ArrayView[Double],
  length~ : Int32 = -1,
  loc~ : SourceLoc,
) -> Array[Double] raise @spec.Refused {
  config.validate(loc~)
  if config.strict_cola &&
    win.length() > 0 &&
    !@window.check_nola(win, config.hop_length, tol=config.cola_tol) {
    raise @spec.Refused::ColaViolation(
      n_fft=config.n_fft,
      hop=config.hop_length,
      loc=loc.to_string(),
    )
  }
  istft(frames, config.n_fft, config.hop_length, win, length~)
}

///|
/// Hann-windowed periodogram estimate of one-sided power spectral density.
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
/// Welch averaged periodogram over Hann-windowed frames.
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
/// Cross power spectral density (Welch-averaged) between `x` and `y`.
pub fn csd(
  x : ArrayView[Double],
  y : ArrayView[Double],
  n_fft : Int32,
  hop_length : Int32,
  fs~ : Double = 1.0,
) -> (Array[Double], Array[@moonnum.Complex]) {
  if n_fft <= 0 || hop_length <= 0 || x.length() < n_fft || y.length() < n_fft {
    return ([], [])
  }
  let win = @window.generate(@window.WindowKind::Hann, n_fft, periodic=true)
  let mut w2_sum = 0.0
  for w in win {
    w2_sum += w * w
  }
  let fx = stft(x, n_fft, hop_length, win[:])
  let fy = stft(y, n_fft, hop_length, win[:])
  let n_frames = if fx.length() < fy.length() {
    fx.length()
  } else {
    fy.length()
  }
  let freqs = @fft.rfftfreq(n_fft, d=1.0 / fs)
  let bins = freqs.length()
  let pxy = Array::make(bins, @moonnum.Complex::new(0.0, 0.0))
  let scale = 1.0 / (fs * w2_sum * n_frames.to_double())
  for f = 0; f < n_frames; f = f + 1 {
    for k = 0; k < bins; k = k + 1 {
      let c = fx[f][k].conjugate() * fy[f][k]
      let onesided = if k > 0 && (n_fft % 2 == 1 || k < bins - 1) {
        2.0
      } else {
        1.0
      }
      pxy[k] = @moonnum.Complex::new(
        pxy[k].re + c.re * scale * onesided,
        pxy[k].im + c.im * scale * onesided,
      )
    }
  }
  (freqs, pxy)
}

///|
/// Magnitude squared coherence `|Pxy|^2 / (Pxx * Pyy)` between `x` and `y`.
pub fn coherence(
  x : ArrayView[Double],
  y : ArrayView[Double],
  n_fft : Int32,
  hop_length : Int32,
  fs~ : Double = 1.0,
) -> (Array[Double], Array[Double]) {
  let (freqs, pxx) = welch(x, n_fft, hop_length, fs~)
  let (_, pyy) = welch(y, n_fft, hop_length, fs~)
  let (_, pxy) = csd(x, y, n_fft, hop_length, fs~)
  let bins = freqs.length()
  let coh = Array::makei(bins, fn(k) {
    let den = pxx[k] * pyy[k]
    if den <= 1.0e-30 {
      0.0
    } else {
      let mag2 = pxy[k].re * pxy[k].re + pxy[k].im * pxy[k].im
      (mag2 / den).min(1.0)
    }
  })
  (freqs, coh)
}

///|
/// Reconstructs a time-domain signal from a magnitude spectrogram via fast Griffin-Lim iteration.
pub fn griffinlim(
  mag : ArrayView[Array[Double]],
  n_fft : Int32,
  hop_length : Int32,
  win : ArrayView[Double],
  iters~ : Int32 = 16,
  momentum~ : Double = 0.0,
) -> Array[Double] {
  let n_frames = mag.length()
  if n_frames == 0 || n_fft <= 0 || hop_length <= 0 {
    return []
  }
  let bins = mag[0].length()
  let mut spec = Array::makei(n_frames, fn(f) {
    Array::makei(bins, fn(k) { @moonnum.Complex::new(mag[f][k], 0.0) })
  })
  let mut tprev = Array::makei(n_frames, fn(f) {
    Array::makei(bins, fn(k) { @moonnum.Complex::new(mag[f][k], 0.0) })
  })
  let sig_len = (n_frames - 1) * hop_length + n_fft
  for _it = 0; _it < iters; _it = _it + 1 {
    let y = istft(spec[:], n_fft, hop_length, win, length=sig_len)
    let est = stft(y[:], n_fft, hop_length, win)
    let next_spec = Array::makei(n_frames, fn(f) {
      Array::makei(bins, fn(k) {
        let e = if f < est.length() && k < est[f].length() {
          est[f][k]
        } else {
          @moonnum.Complex::new(1.0, 0.0)
        }
        let ex = @moonnum.Complex::new(
          e.re + momentum * (e.re - tprev[f][k].re),
          e.im + momentum * (e.im - tprev[f][k].im),
        )
        let m = (ex.re * ex.re + ex.im * ex.im).sqrt()
        if m <= 1.0e-12 {
          @moonnum.Complex::new(mag[f][k], 0.0)
        } else {
          @moonnum.Complex::new(mag[f][k] * ex.re / m, mag[f][k] * ex.im / m)
        }
      })
    })
    tprev = est
    spec = next_spec
  }
  istft(spec[:], n_fft, hop_length, win, length=sig_len)
}
