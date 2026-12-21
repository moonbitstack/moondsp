///|
/// One second-order section `(b0 + b1 z^-1 + b2 z^-2) / (a0 + a1 z^-1 + a2 z^-2)`.
#derive(Eq, Debug)
pub(all) struct SosSection {
  b0 : Double
  b1 : Double
  b2 : Double
  a0 : Double
  a1 : Double
  a2 : Double
}

///|
/// Full discrete convolution of `a` and `b`.
pub fn convolve(a : ArrayView[Double], b : ArrayView[Double]) -> Array[Double] {
  if a.length() == 0 || b.length() == 0 {
    return []
  }
  let out = Array::make(a.length() + b.length() - 1, 0.0)
  for i = 0; i < a.length(); i = i + 1 {
    for j = 0; j < b.length(); j = j + 1 {
      out[i + j] = out[i + j] + a[i] * b[j]
    }
  }
  out
}

///|
/// Cross-correlation of `a` with `b`, computed as convolution with reversed `b`.
pub fn correlate(a : ArrayView[Double], b : ArrayView[Double]) -> Array[Double] {
  if a.length() == 0 || b.length() == 0 {
    return []
  }
  let n = b.length()
  let rev = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    rev[i] = b[n - 1 - i]
  }
  convolve(a, rev[:])
}

///|
/// Windowed-sinc low-pass FIR filter with `numtaps` taps, normalised to unit DC gain.
pub fn firwin_lowpass(
  numtaps : Int32,
  cutoff_norm : Double,
  win~ : @window.WindowKind = @window.WindowKind::Hamming,
) -> Array[Double] {
  if numtaps <= 0 {
    return []
  }
  let w = @window.generate(win, numtaps, periodic=false)
  let m = (numtaps - 1).to_double() * 0.5
  let h : Array[Double] = []
  let mut sum = 0.0
  for i = 0; i < numtaps; i = i + 1 {
    let x = i.to_double() - m
    let sinc_v = if x == 0.0 {
      cutoff_norm
    } else {
      @math.sin(@math.PI * cutoff_norm * x) / (@math.PI * x)
    }
    let val = sinc_v * w[i]
    h.push(val)
    sum = sum + val
  }
  if sum != 0.0 {
    for i = 0; i < numtaps; i = i + 1 {
      h[i] = h[i] / sum
    }
  }
  h
}

///|
/// Second-order low-pass biquad designed with the Audio EQ Cookbook formulas.
pub fn biquad_lowpass(
  cutoff_norm : Double,
  q~ : Double = 0.7071067811865476,
) -> SosSection {
  let w0 = @math.PI * cutoff_norm
  let cos_w0 = @math.cos(w0)
  let alpha = @math.sin(w0) / (2.0 * q)
  let a0 = 1.0 + alpha
  let b1 = (1.0 - cos_w0) / a0
  let b0 = b1 * 0.5
  { b0, b1, b2: b0, a0: 1.0, a1: -2.0 * cos_w0 / a0, a2: (1.0 - alpha) / a0, }
}

///|
/// Second-order high-pass biquad designed with the Audio EQ Cookbook formulas.
pub fn biquad_highpass(
  cutoff_norm : Double,
  q~ : Double = 0.7071067811865476,
) -> SosSection {
  let w0 = @math.PI * cutoff_norm
  let cos_w0 = @math.cos(w0)
  let alpha = @math.sin(w0) / (2.0 * q)
  let a0 = 1.0 + alpha
  let b0 = (1.0 + cos_w0) * 0.5 / a0
  {
    b0,
    b1: -(1.0 + cos_w0) / a0,
    b2: b0,
    a0: 1.0,
    a1: -2.0 * cos_w0 / a0,
    a2: (1.0 - alpha) / a0,
  }
}

///|
/// Second-order band-pass biquad with centre `cutoff_norm` and quality factor `q`.
pub fn biquad_bandpass(cutoff_norm : Double, q~ : Double = 1.0) -> SosSection {
  let w0 = @math.PI * cutoff_norm
  let cos_w0 = @math.cos(w0)
  let alpha = @math.sin(w0) / (2.0 * q)
  let a0 = 1.0 + alpha
  {
    b0: alpha / a0,
    b1: 0.0,
    b2: -alpha / a0,
    a0: 1.0,
    a1: -2.0 * cos_w0 / a0,
    a2: (1.0 - alpha) / a0,
  }
}

///|
/// Butterworth low-pass filter of `order` as cascaded second-order sections.
pub fn butter_lowpass_sos(
  order : Int32,
  cutoff_norm : Double,
) -> Array[SosSection] {
  if order <= 0 {
    return []
  }
  let k = @math.tan(@math.PI * cutoff_norm * 0.5)
  let k2 = k * k
  let sos : Array[SosSection] = []
  let pairs = order / 2
  for i = 0; i < pairs; i = i + 1 {
    let angle = @math.PI * (2 * i + 1).to_double() / (2 * order).to_double() +
      @math.PI * 0.5
    let cos_p = @math.cos(angle)
    // Analog pole s_k = cos(angle) + i*sin(angle), |s_k|^2 = 1
    // Bilinear transform: (1 - 2*cos(angle)*k + k^2) * z^0 + ...
    let a0 = 1.0 - 2.0 * cos_p * k + k2
    let a1 = 2.0 * (k2 - 1.0) / a0
    let a2 = (1.0 + 2.0 * cos_p * k + k2) / a0
    let gain = k2 / a0
    sos.push({ b0: gain, b1: 2.0 * gain, b2: gain, a0: 1.0, a1, a2, })
  }
  if order % 2 == 1 {
    let a0 = 1.0 + k
    let gain = k / a0
    sos.push({
      b0: gain,
      b1: gain,
      b2: 0.0,
      a0: 1.0,
      a1: (k - 1.0) / a0,
      a2: 0.0,
    })
  }
  sos
}

///|
/// Direct-form II transposed filtering of `x` with numerator `b` and denominator `a`.
pub fn lfilter(
  b : ArrayView[Double],
  a : ArrayView[Double],
  x : ArrayView[Double],
) -> Array[Double] {
  let n = x.length()
  if n == 0 || b.length() == 0 || a.length() == 0 || a[0] == 0.0 {
    return []
  }
  let a0 = a[0]
  let y = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let mut acc = 0.0
    for j = 0; j < b.length(); j = j + 1 {
      if i - j >= 0 {
        acc = acc + b[j] / a0 * x[i - j]
      }
    }
    for j = 1; j < a.length(); j = j + 1 {
      if i - j >= 0 {
        acc = acc - a[j] / a0 * y[i - j]
      }
    }
    y[i] = acc
  }
  y
}

///|
/// Filter `x` through cascaded second-order sections in transposed direct form II.
pub fn sosfilt(
  sos : ArrayView[SosSection],
  x : ArrayView[Double],
) -> Array[Double] {
  let mut cur : Array[Double] = []
  for v in x {
    cur.push(v)
  }
  for s in sos {
    let inv_a0 = if s.a0 == 0.0 { 1.0 } else { 1.0 / s.a0 }
    let b0 = s.b0 * inv_a0
    let b1 = s.b1 * inv_a0
    let b2 = s.b2 * inv_a0
    let a1 = s.a1 * inv_a0
    let a2 = s.a2 * inv_a0
    let mut z1 = 0.0
    let mut z2 = 0.0
    let next = Array::make(cur.length(), 0.0)
    for i = 0; i < cur.length(); i = i + 1 {
      let xi = cur[i]
      let yi = b0 * xi + z1
      z1 = b1 * xi - a1 * yi + z2
      z2 = b2 * xi - a2 * yi
      next[i] = yi
    }
    cur = next
  }
  cur
}

///|
/// Zero-phase forward-backward filtering through cascaded second-order sections
/// using odd-reflection padding (matching `scipy.signal.sosfiltfilt`).
pub fn filtfilt_sos(
  sos : ArrayView[SosSection],
  x : ArrayView[Double],
) -> Array[Double] {
  let n = x.length()
  if n == 0 || sos.length() == 0 {
    return Array::makei(n, fn(i) { x[i] })
  }
  let padlen = (3 * (2 * sos.length() + 1)).min(n - 1)
  if padlen <= 0 {
    let fwd = sosfilt(sos, x)
    let rev = Array::makei(n, fn(i) { fwd[n - 1 - i] })
    let bwd = sosfilt(sos, rev[:])
    return Array::makei(n, fn(i) { bwd[n - 1 - i] })
  }
  let ext_len = n + 2 * padlen
  let ext = Array::make(ext_len, 0.0)
  // Left odd reflection: 2*x[0] - x[padlen..1]
  for i = 0; i < padlen; i = i + 1 {
    ext[i] = 2.0 * x[0] - x[padlen - i]
  }
  for i = 0; i < n; i = i + 1 {
    ext[padlen + i] = x[i]
  }
  // Right odd reflection: 2*x[n-1] - x[n-2..n-1-padlen]
  for i = 0; i < padlen; i = i + 1 {
    ext[padlen + n + i] = 2.0 * x[n - 1] - x[n - 2 - i]
  }
  let fwd = sosfilt(sos, ext[:])
  let rev = Array::makei(ext_len, fn(i) { fwd[ext_len - 1 - i] })
  let bwd = sosfilt(sos, rev[:])
  Array::makei(n, fn(i) { bwd[ext_len - 1 - (padlen + i)] })
}

///|
/// Full discrete convolution of `a` and `b` via zero-padded real FFT.
pub fn fftconvolve(
  a : ArrayView[Double],
  b : ArrayView[Double],
) -> Array[Double] {
  if a.length() == 0 || b.length() == 0 {
    return []
  }
  let out_len = a.length() + b.length() - 1
  let mut n = 1
  while n < out_len {
    n = n << 1
  }
  let pa = Array::make(n, 0.0)
  let pb = Array::make(n, 0.0)
  for i = 0; i < a.length(); i = i + 1 {
    pa[i] = a[i]
  }
  for i = 0; i < b.length(); i = i + 1 {
    pb[i] = b[i]
  }
  let fa = @fft.rfft(pa)
  let fb = @fft.rfft(pb)
  let fc = Array::makei(fa.length(), fn(i) { fa[i] * fb[i] })
  let full = @fft.irfft(fc, n~)
  Array::makei(out_len, fn(i) { full[i] })
}

///|
/// 1D median filter with odd `kernel_size` (zero-padded boundaries, matching `scipy.signal.medfilt`).
pub fn medfilt(
  x : ArrayView[Double],
  kernel_size~ : Int32 = 3,
) -> Array[Double] {
  let n = x.length()
  if n == 0 {
    return []
  }
  let k = if kernel_size <= 1 {
    1
  } else if kernel_size % 2 == 0 {
    kernel_size + 1
  } else {
    kernel_size
  }
  let half = k / 2
  Array::makei(n, fn(i) {
    let win = Array::makei(k, fn(j) {
      let idx = i + j - half
      if idx < 0 || idx >= n {
        0.0
      } else {
        x[idx]
      }
    })
    win.sort()
    win[half]
  })
}

///|
/// Savitzky-Golay polynomial smoothing filter (edge-replicated boundaries).
pub fn savgol_filter(
  x : ArrayView[Double],
  window_length : Int32,
  polyorder : Int32,
) -> Array[Double] {
  let n = x.length()
  if n == 0 {
    return []
  }
  let w = if window_length % 2 == 0 { window_length + 1 } else { window_length }
  let p = polyorder.min(w - 1).max(0)
  let half = w / 2
  let k = p + 1
  // Build Vandermonde matrix A (w x k) with rows t^j for t = -half..half
  let ata = Array::makei(k, fn(_) { Array::make(k, 0.0) })
  for ti = 0; ti < w; ti = ti + 1 {
    let t = (ti - half).to_double()
    let powers = Array::make(k, 1.0)
    for j = 1; j < k; j = j + 1 {
      powers[j] = powers[j - 1] * t
    }
    for r = 0; r < k; r = r + 1 {
      for c = 0; c < k; c = c + 1 {
        ata[r][c] += powers[r] * powers[c]
      }
    }
  }
  // Invert ata via Gauss-Jordan to get row 0 of (A^T A)^{-1} A^T (smoothing weights).
  let aug = Array::makei(k, fn(r) {
    let row = Array::make(2 * k, 0.0)
    for c = 0; c < k; c = c + 1 {
      row[c] = ata[r][c]
    }
    row[k + r] = 1.0
    row
  })
  for col = 0; col < k; col = col + 1 {
    let mut piv = col
    for r = col + 1; r < k; r = r + 1 {
      if aug[r][col].abs() > aug[piv][col].abs() {
        piv = r
      }
    }
    if piv != col {
      let tr = aug[col]
      aug[col] = aug[piv]
      aug[piv] = tr
    }
    let d = aug[col][col]
    for c = 0; c < 2 * k; c = c + 1 {
      aug[col][c] /= d
    }
    for r = 0; r < k; r = r + 1 {
      if r != col {
        let f = aug[r][col]
        for c = 0; c < 2 * k; c = c + 1 {
          aug[r][c] -= f * aug[col][c]
        }
      }
    }
  }
  let coeffs = Array::makei(w, fn(ti) {
    let t = (ti - half).to_double()
    let mut acc = 0.0
    let mut tp = 1.0
    for c = 0; c < k; c = c + 1 {
      acc += aug[0][k + c] * tp
      tp *= t
    }
    acc
  })
  Array::makei(n, fn(i) {
    let mut s = 0.0
    for ti = 0; ti < w; ti = ti + 1 {
      let idx = (i + ti - half).max(0).min(n - 1)
      s += coeffs[ti] * x[idx]
    }
    s
  })
}
