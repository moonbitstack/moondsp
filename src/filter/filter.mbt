// Core filtering, convolution, correlation, FFT convolution, median, and Savitzky-Golay smoothing.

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
  let stream = SosStream::new(sos)
  stream.process(x)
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
  for i = 0; i < padlen; i = i + 1 {
    ext[i] = 2.0 * x[0] - x[padlen - i]
  }
  for i = 0; i < n; i = i + 1 {
    ext[padlen + i] = x[i]
  }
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
