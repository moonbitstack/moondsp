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
/// Triangular Mel filterbank with `n_mels` rows and `n_fft / 2 + 1` columns; `fmin` and `fmax` default to 0 Hz and Nyquist.
pub fn mel_filterbank(
  sr : Double,
  n_fft : Int32,
  n_mels : Int32,
  fmin~ : Double = 0.0,
  fmax~ : Double = -1.0,
) -> Array[Array[Double]] {
  let nyq = sr * 0.5
  let hi_hz = if fmax > 0.0 { fmax } else { nyq }
  let mel_lo = hz_to_mel(fmin)
  let mel_hi = hz_to_mel(hi_hz)
  let n_bins = n_fft / 2 + 1
  let pts = Array::make(n_mels + 2, 0.0)
  for i = 0; i < n_mels + 2; i = i + 1 {
    let m = mel_lo +
      (mel_hi - mel_lo) * i.to_double() / (n_mels + 1).to_double()
    pts[i] = mel_to_hz(m)
  }
  let bank : Array[Array[Double]] = []
  for m = 0; m < n_mels; m = m + 1 {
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
  let scale = (2.0 / n_mels.to_double()).sqrt()
  let out : Array[Array[Double]] = []
  for frame in mel_spec {
    let log_m = frame.map(fn(v) {
      let clamped = if v > 1.0e-10 { v } else { 1.0e-10 }
      @math.ln(clamped)
    })
    let coeffs = Array::make(n_mfcc, 0.0)
    for c = 0; c < n_mfcc; c = c + 1 {
      let mut sum = 0.0
      for m = 0; m < n_mels; m = m + 1 {
        sum = sum +
          log_m[m] *
          @math.cos(
            @math.PI *
            c.to_double() *
            (m.to_double() + 0.5) /
            n_mels.to_double(),
          )
      }
      let norm = if c == 0 { (1.0 / n_mels.to_double()).sqrt() } else { scale }
      coeffs[c] = norm * sum
    }
    out.push(coeffs)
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
/// Single-level Haar discrete wavelet transform returning `(approximation, detail)`.
pub fn dwt_haar(x : ArrayView[Double]) -> (Array[Double], Array[Double]) {
  let half = x.length() / 2
  let inv_s2 = 0.7071067811865475
  let approx = Array::make(half, 0.0)
  let detail = Array::make(half, 0.0)
  for i = 0; i < half; i = i + 1 {
    let a = x[2 * i]
    let b = x[2 * i + 1]
    approx[i] = (a + b) * inv_s2
    detail[i] = (a - b) * inv_s2
  }
  (approx, detail)
}

///|
/// Inverse single-level Haar transform from approximation and detail bands.
pub fn idwt_haar(
  approx : ArrayView[Double],
  detail : ArrayView[Double],
) -> Array[Double] {
  let half = if approx.length() < detail.length() {
    approx.length()
  } else {
    detail.length()
  }
  let inv_s2 = 0.7071067811865475
  let out = Array::make(half * 2, 0.0)
  for i = 0; i < half; i = i + 1 {
    out[2 * i] = (approx[i] + detail[i]) * inv_s2
    out[2 * i + 1] = (approx[i] - detail[i]) * inv_s2
  }
  out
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
  let rows = mat.length()
  if rows < 2 {
    return ([], [], [], [])
  }
  let cols = mat[0].length()
  let half_c = cols / 2
  let half_r = rows / 2
  let row_a : Array[Array[Double]] = []
  let row_d : Array[Array[Double]] = []
  for r = 0; r < rows; r = r + 1 {
    let (a, d) = dwt_haar(mat[r][:])
    row_a.push(a)
    row_d.push(d)
  }
  let ll = Array::makei(half_r, fn(_) { Array::make(half_c, 0.0) })
  let lh = Array::makei(half_r, fn(_) { Array::make(half_c, 0.0) })
  let hl = Array::makei(half_r, fn(_) { Array::make(half_c, 0.0) })
  let hh = Array::makei(half_r, fn(_) { Array::make(half_c, 0.0) })
  let inv_s2 = 0.7071067811865475
  for c = 0; c < half_c; c = c + 1 {
    for r = 0; r < half_r; r = r + 1 {
      ll[r][c] = (row_a[2 * r][c] + row_a[2 * r + 1][c]) * inv_s2
      lh[r][c] = (row_a[2 * r][c] - row_a[2 * r + 1][c]) * inv_s2
      hl[r][c] = (row_d[2 * r][c] + row_d[2 * r + 1][c]) * inv_s2
      hh[r][c] = (row_d[2 * r][c] - row_d[2 * r + 1][c]) * inv_s2
    }
  }
  (ll, lh, hl, hh)
}
