///|
/// Mel frequency scale formula.
#derive(Eq)
pub(all) enum MelScale {
  Htk
  Slaney
}

///|
/// Convert Hertz to the logarithmic 2595 Mel scale.
pub fn hz_to_mel(hz : Double) -> Double {
  2595.0 * @math.log10(1.0 + hz / 700.0)
}

///|
/// Convert Mel back to Hertz.
pub fn mel_to_hz(mel : Double) -> Double {
  700.0 * (@math.pow(10.0, mel / 2595.0) - 1.0)
}

///|
fn hz_to_mel_scale(hz : Double, scale : MelScale) -> Double {
  match scale {
    Htk => hz_to_mel(hz)
    Slaney => {
      let f_sp = 200.0 / 3.0
      let min_log_hz = 1000.0
      let min_log_mel = min_log_hz / f_sp
      let logstep = @math.ln(6.4) / 27.0
      if hz >= min_log_hz {
        min_log_mel + @math.ln(hz / min_log_hz) / logstep
      } else {
        hz / f_sp
      }
    }
  }
}

///|
fn mel_to_hz_scale(mel : Double, scale : MelScale) -> Double {
  match scale {
    Htk => mel_to_hz(mel)
    Slaney => {
      let f_sp = 200.0 / 3.0
      let min_log_hz = 1000.0
      let min_log_mel = min_log_hz / f_sp
      let logstep = @math.ln(6.4) / 27.0
      if mel >= min_log_mel {
        min_log_hz * @math.exp(logstep * (mel - min_log_mel))
      } else {
        f_sp * mel
      }
    }
  }
}

///|
/// Triangular Mel filterbank with `n_mels` rows and `n_fft / 2 + 1` columns; `fmin` and `fmax` default to 0 Hz and Nyquist.
pub fn mel_filterbank(
  sr : Double,
  n_fft : Int32,
  n_mels : Int32,
  fmin~ : Double = 0.0,
  fmax~ : Double = -1.0,
  scale~ : MelScale = Htk,
  norm~ : Bool = false,
) -> Array[Array[Double]] {
  let nyq = sr * 0.5
  let hi_hz = if fmax > 0.0 { fmax } else { nyq }
  let mel_lo = hz_to_mel_scale(fmin, scale)
  let mel_hi = hz_to_mel_scale(hi_hz, scale)
  let n_bins = n_fft / 2 + 1
  let pts = Array::make(n_mels + 2, 0.0)
  for i = 0; i < n_mels + 2; i = i + 1 {
    let m = mel_lo +
      (mel_hi - mel_lo) * i.to_double() / (n_mels + 1).to_double()
    pts[i] = mel_to_hz_scale(m, scale)
  }
  let bank : Array[Array[Double]] = []
  for m = 0; m < n_mels; m = m + 1 {
    let f_l = pts[m]
    let f_c = pts[m + 1]
    let f_r = pts[m + 2]
    let row = Array::make(n_bins, 0.0)
    let enorm = if norm && f_r > f_l { 2.0 / (f_r - f_l) } else { 1.0 }
    for k = 0; k < n_bins; k = k + 1 {
      let fk = k.to_double() * sr / n_fft.to_double()
      if fk >= f_l && fk <= f_c && f_c > f_l {
        row[k] = (fk - f_l) / (f_c - f_l) * enorm
      } else if fk > f_c && fk <= f_r && f_r > f_c {
        row[k] = (f_r - fk) / (f_r - f_c) * enorm
      }
    }
    bank.push(row)
  }
  bank
}

///|
/// Mel-band power spectrogram of `x`, one row per STFT frame.
pub fn melspectrogram(
  x : ArrayView[Double],
  sr : Double,
  n_fft : Int32,
  hop_length : Int32,
  n_mels : Int32,
) -> Array[Array[Double]] {
  let win = @window.generate(@window.WindowKind::Hann, n_fft, periodic=true)
  let frames = @spectral.stft(x, n_fft, hop_length, win[:])
  let bank = mel_filterbank(sr, n_fft, n_mels)
  let out : Array[Array[Double]] = []
  for frame in frames {
    let mel_vec = Array::make(n_mels, 0.0)
    for m = 0; m < n_mels; m = m + 1 {
      let mut acc = 0.0
      let row = bank[m]
      for k = 0; k < row.length() && k < frame.length(); k = k + 1 {
        let c = frame[k]
        acc = acc + row[k] * (c.re * c.re + c.im * c.im)
      }
      mel_vec[m] = acc
    }
    out.push(mel_vec)
  }
  out
}

///|
/// Mel-frequency cepstral coefficients of `x` with `n_mels` bands and `n_mfcc` output coefficients.
pub fn mfcc(
  x : ArrayView[Double],
  sr : Double,
  n_fft : Int32,
  hop_length : Int32,
  n_mels : Int32,
  n_mfcc : Int32,
) -> Array[Array[Double]] {
  let mel_spec = melspectrogram(x, sr, n_fft, hop_length, n_mels)
  let out : Array[Array[Double]] = []
  for frame in mel_spec {
    let log_m = frame.map(fn(v) {
      let clamped = if v > 1.0e-10 { v } else { 1.0e-10 }
      @math.ln(clamped)
    })
    let full = @fft.dct(log_m, kind=@fft.Type2, norm=@fft.Ortho)
    let cap = if n_mfcc < full.length() { n_mfcc } else { full.length() }
    out.push(Array::makei(cap, fn(i) { full[i] }))
  }
  out
}

///|
/// First-order temporal difference of a feature matrix with edge replication.
pub fn delta(feats : ArrayView[Array[Double]]) -> Array[Array[Double]] {
  let t_len = feats.length()
  if t_len == 0 {
    return []
  }
  let dim = feats[0].length()
  let out : Array[Array[Double]] = []
  for t = 0; t < t_len; t = t + 1 {
    let prev = if t > 0 { t - 1 } else { 0 }
    let next = if t + 1 < t_len { t + 1 } else { t_len - 1 }
    let row = Array::make(dim, 0.0)
    for d = 0; d < dim; d = d + 1 {
      row[d] = 0.5 * (feats[next][d] - feats[prev][d])
    }
    out.push(row)
  }
  out
}

///|
/// Fundamental frequency estimate in Hertz using the YIN cumulative mean normalised difference function; returns 0 when the lag range is empty.
pub fn yin_pitch(
  x : ArrayView[Double],
  sr : Double,
  fmin~ : Double = 50.0,
  fmax~ : Double = 500.0,
) -> Double {
  let tau_min = (sr / fmax).to_int()
  let tau_max_raw = (sr / fmin).to_int()
  let tau_max = if tau_max_raw < x.length() / 2 {
    tau_max_raw
  } else {
    x.length() / 2
  }
  if tau_min < 1 || tau_max <= tau_min {
    return 0.0
  }
  let diff = Array::make(tau_max + 1, 0.0)
  for tau = 1; tau <= tau_max; tau = tau + 1 {
    let mut sum = 0.0
    for j = 0; j < x.length() - tau_max; j = j + 1 {
      let d = x[j] - x[j + tau]
      sum = sum + d * d
    }
    diff[tau] = sum
  }
  let cmndf = Array::make(tau_max + 1, 1.0)
  let mut running = 0.0
  for tau = 1; tau <= tau_max; tau = tau + 1 {
    running = running + diff[tau]
    if running > 0.0 {
      cmndf[tau] = diff[tau] * tau.to_double() / running
    }
  }
  let mut best_tau = tau_min
  let mut best_val = cmndf[tau_min]
  for tau = tau_min; tau <= tau_max; tau = tau + 1 {
    if cmndf[tau] < 0.15 {
      best_tau = tau
      break
    }
    if cmndf[tau] < best_val {
      best_val = cmndf[tau]
      best_tau = tau
    }
  }
  sr / best_tau.to_double()
}

///|
/// Linear triangular filterbank with `n_filters` rows and `n_fft / 2 + 1` columns.
pub fn linear_filterbank(
  sr : Double,
  n_fft : Int32,
  n_filters : Int32,
  fmin~ : Double = 0.0,
  fmax~ : Double = -1.0,
) -> Array[Array[Double]] {
  let nyq = sr * 0.5
  let hi_hz = if fmax > 0.0 { fmax } else { nyq }
  let n_bins = n_fft / 2 + 1
  if n_filters <= 0 || n_bins <= 0 {
    return []
  }
  let pts = Array::makei(n_filters + 2, fn(i) {
    fmin + (hi_hz - fmin) * i.to_double() / (n_filters + 1).to_double()
  })
  let bank : Array[Array[Double]] = []
  for m = 0; m < n_filters; m = m + 1 {
    let f_l = pts[m]
    let f_c = pts[m + 1]
    let f_r = pts[m + 2]
    let row = Array::make(n_bins, 0.0)
    for k = 0; k < n_bins; k = k + 1 {
      let fk = k.to_double() * sr / n_fft.to_double()
      if fk >= f_l && fk <= f_c && f_c > f_l {
        row[k] = (fk - f_l) / (f_c - f_l)
      } else if fk > f_c && fk <= f_r && f_r > f_c {
        row[k] = (f_r - fk) / (f_r - f_c)
      }
    }
    bank.push(row)
  }
  bank
}

///|
/// Linear-frequency cepstral coefficients (LFCC) using linearly spaced triangular filters
/// followed by log compression and orthonormal Type-II DCT (matching `torchaudio.transforms.LFCC`).
pub fn lfcc(
  x : ArrayView[Double],
  sr : Double,
  n_fft : Int32,
  hop_length : Int32,
  n_filters : Int32,
  n_lfcc : Int32,
  fmin~ : Double = 0.0,
  fmax~ : Double = -1.0,
) -> Array[Array[Double]] {
  let win = @window.generate(@window.WindowKind::Hann, n_fft, periodic=true)
  let frames = @spectral.stft(x, n_fft, hop_length, win[:])
  let bank = linear_filterbank(sr, n_fft, n_filters, fmin~, fmax~)
  let out : Array[Array[Double]] = []
  for frame in frames {
    let log_lin = Array::make(n_filters, 0.0)
    for m = 0; m < n_filters; m = m + 1 {
      let mut acc = 0.0
      let row = bank[m]
      for k = 0; k < row.length() && k < frame.length(); k = k + 1 {
        let c = frame[k]
        acc += row[k] * (c.re * c.re + c.im * c.im)
      }
      log_lin[m] = @math.ln(acc.max(1.0e-10))
    }
    let full = @fft.dct(log_lin, kind=@fft.Type2, norm=@fft.Ortho)
    let cap = if n_lfcc < full.length() { n_lfcc } else { full.length() }
    out.push(Array::makei(cap, fn(i) { full[i] }))
  }
  out
}

///|
/// Auditory ERB-spaced 4th-order Gammatone magnitude filterbank (`n_bands` x `n_fft/2 + 1`).
pub fn gammatone_filterbank(
  sr : Double,
  n_fft : Int32,
  n_bands : Int32,
  fmin~ : Double = 50.0,
  fmax~ : Double = -1.0,
) -> Array[Array[Double]] {
  let nyq = sr * 0.5
  let hi = if fmax > 0.0 { fmax } else { nyq }
  let n_bins = n_fft / 2 + 1
  if n_bands <= 0 || n_bins <= 0 {
    return []
  }
  // Glasberg & Moore ERB-rate scale: E(f) = 21.4 * log10(1 + 0.00437 * f)
  let erb_lo = 21.4 * @math.log10(1.0 + 0.00437 * fmin.max(1.0))
  let erb_hi = 21.4 * @math.log10(1.0 + 0.00437 * hi.max(fmin + 1.0))
  let bank : Array[Array[Double]] = []
  for b = 0; b < n_bands; b = b + 1 {
    let e = if n_bands == 1 {
      0.5 * (erb_lo + erb_hi)
    } else {
      erb_lo + (erb_hi - erb_lo) * b.to_double() / (n_bands - 1).to_double()
    }
    let fc = (@math.pow(10.0, e / 21.4) - 1.0) / 0.00437
    let bw = 1.019 * 24.7 * (0.00437 * fc + 1.0)
    let row = Array::make(n_bins, 0.0)
    for k = 0; k < n_bins; k = k + 1 {
      let fk = k.to_double() * sr / n_fft.to_double()
      let u = (fk - fc) / bw.max(1.0)
      row[k] = @math.pow(1.0 + u * u, -2.0)
    }
    bank.push(row)
  }
  bank
}

///|
/// Cepstral Mean and Variance Normalization (CMVN) across time frames.
pub fn cmvn(
  feats : ArrayView[Array[Double]],
  variance~ : Bool = true,
  eps~ : Double = 1.0e-8,
) -> Array[Array[Double]] {
  let t_len = feats.length()
  if t_len == 0 {
    return []
  }
  let dim = feats[0].length()
  let mean = Array::make(dim, 0.0)
  for t = 0; t < t_len; t = t + 1 {
    for d = 0; d < dim; d = d + 1 {
      mean[d] += feats[t][d]
    }
  }
  let inv_t = 1.0 / t_len.to_double()
  for d = 0; d < dim; d = d + 1 {
    mean[d] *= inv_t
  }
  let std = Array::make(dim, 1.0)
  if variance {
    for d = 0; d < dim; d = d + 1 {
      let mut s2 = 0.0
      for t = 0; t < t_len; t = t + 1 {
        let diff = feats[t][d] - mean[d]
        s2 += diff * diff
      }
      std[d] = (s2 * inv_t + eps).sqrt()
    }
  }
  Array::makei(t_len, fn(t) {
    Array::makei(dim, fn(d) { (feats[t][d] - mean[d]) / std[d] })
  })
}

///|
/// Single-level Haar discrete wavelet transform returning `(approximation, detail)`.
pub fn dwt_haar(x : ArrayView[Double]) -> (Array[Double], Array[Double]) {
  @wavelet.dwt(x, kind=@wavelet.Haar)
}

///|
/// Inverse single-level Haar transform from approximation and detail bands.
pub fn idwt_haar(
  approx : ArrayView[Double],
  detail : ArrayView[Double],
) -> Array[Double] {
  @wavelet.idwt(approx, detail, kind=@wavelet.Haar)
}

///|
/// Single-level 2D Haar transform returning `(LL, LH, HL, HH)` subbands.
pub fn dwt2_haar(
  mat : ArrayView[Array[Double]],
) -> (
  Array[Array[Double]],
  Array[Array[Double]],
  Array[Array[Double]],
  Array[Array[Double]],
) {
  @wavelet.dwt2(mat, kind=@wavelet.Haar)
}
