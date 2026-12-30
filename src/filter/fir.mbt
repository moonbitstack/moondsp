// FIR filter design: windowed-sinc (`firwin_lowpass`, `firwin`), Kaiser order
// estimation (`kaiserord`), and least-squares (`firls`).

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
/// General windowed-sinc FIR filter design (`Lowpass`, `Highpass`, `Bandpass`, `Bandstop`).
pub fn firwin(
  numtaps : Int32,
  cutoff_norm : Double,
  mode~ : BandMode = Lowpass,
  high_norm~ : Double = 0.0,
  win~ : @window.WindowKind = @window.WindowKind::Hamming,
) -> Array[Double] {
  if numtaps <= 0 {
    return []
  }
  match mode {
    Lowpass => firwin_lowpass(numtaps, cutoff_norm, win~)
    Highpass => {
      let n = if numtaps % 2 == 0 { numtaps + 1 } else { numtaps }
      let lp = firwin_lowpass(n, cutoff_norm, win~)
      let mid = n / 2
      Array::makei(n, fn(i) { (if i == mid { 1.0 } else { 0.0 }) - lp[i] })
    }
    Bandpass => {
      if !(high_norm > cutoff_norm && high_norm < 1.0) {
        return []
      }
      let lp_hi = firwin_lowpass(numtaps, high_norm, win~)
      let lp_lo = firwin_lowpass(numtaps, cutoff_norm, win~)
      Array::makei(numtaps, fn(i) { lp_hi[i] - lp_lo[i] })
    }
    Bandstop => {
      if !(high_norm > cutoff_norm && high_norm < 1.0) {
        return []
      }
      let n = if numtaps % 2 == 0 { numtaps + 1 } else { numtaps }
      let bp = firwin(n, cutoff_norm, mode=Bandpass, high_norm~, win~)
      let mid = n / 2
      Array::makei(n, fn(i) { (if i == mid { 1.0 } else { 0.0 }) - bp[i] })
    }
  }
}

///|
/// Kaiser window parameter estimation returning `(numtaps, beta)` matching `scipy.signal.kaiserord`.
pub fn kaiserord(ripple_db : Double, width : Double) -> (Int32, Double) {
  let a = ripple_db.abs()
  let beta = if a > 50.0 {
    0.1102 * (a - 8.7)
  } else if a >= 21.0 {
    0.5842 * @math.pow(a - 21.0, 0.4) + 0.07886 * (a - 21.0)
  } else {
    0.0
  }
  let m = (a - 7.95) / (2.285 * @math.PI * width.max(1.0e-6))
  let n = m.ceil().to_int().max(1) + 1
  (n, beta)
}

///|
fn solve_linear(
  a_in : Array[Array[Double]],
  b_in : Array[Double],
) -> Array[Double] {
  let k = b_in.length()
  let a = a_in.map(fn(r) { r.copy() })
  let b = b_in.copy()
  for p = 0; p < k; p = p + 1 {
    let mut piv = p
    let mut best = a[p][p].abs()
    for r = p + 1; r < k; r = r + 1 {
      if a[r][p].abs() > best {
        best = a[r][p].abs()
        piv = r
      }
    }
    if piv != p {
      let tr = a[p]
      a[p] = a[piv]
      a[piv] = tr
      let tb = b[p]
      b[p] = b[piv]
      b[piv] = tb
    }
    let d = if a[p][p].abs() > 1.0e-18 { a[p][p] } else { 1.0e-18 }
    for r = p + 1; r < k; r = r + 1 {
      let fac = a[r][p] / d
      for c = p + 1; c < k; c = c + 1 {
        a[r][c] -= fac * a[p][c]
      }
      b[r] -= fac * b[p]
    }
  }
  let sol = Array::make(k, 0.0)
  let mut r = k - 1
  while r >= 0 {
    let mut s = b[r]
    for c = r + 1; c < k; c = c + 1 {
      s -= a[r][c] * sol[c]
    }
    let d = if a[r][r].abs() > 1.0e-18 { a[r][r] } else { 1.0e-18 }
    sol[r] = s / d
    r -= 1
  }
  sol
}

///|
/// Least-squares linear-phase Type-I FIR filter design (`scipy.signal.firls` equivalent).
pub fn firls(
  numtaps : Int32,
  bands : ArrayView[Double],
  desired : ArrayView[Double],
  weight~ : ArrayView[Double] = [],
) -> Array[Double] {
  let n = if numtaps < 3 {
    3
  } else if numtaps % 2 == 0 {
    numtaps + 1
  } else {
    numtaps
  }
  let m = (n - 1) / 2
  let k = m + 1
  let nb = desired.length()
  if nb == 0 || bands.length() < 2 * nb {
    return Array::make(n, 0.0)
  }
  let pts_per_band = 64
  let ata = Array::makei(k, fn(_) { Array::make(k, 0.0) })
  let atd = Array::make(k, 0.0)
  for b = 0; b < nb; b = b + 1 {
    let f0 = bands[2 * b]
    let f1 = bands[2 * b + 1]
    let d_val = desired[b]
    let wt = if b < weight.length() { weight[b] } else { 1.0 }
    let wt2 = wt * wt
    let df = (f1 - f0) / (pts_per_band - 1).to_double()
    for j = 0; j < pts_per_band; j = j + 1 {
      let trap = if j == 0 || j == pts_per_band - 1 { 0.5 } else { 1.0 }
      let wg = wt2 * trap * df
      let omega = @math.PI *
        (f0 + (f1 - f0) * j.to_double() / (pts_per_band - 1).to_double())
      let row = Array::makei(k, fn(c) { @math.cos(c.to_double() * omega) })
      for r = 0; r < k; r = r + 1 {
        atd[r] += wg * row[r] * d_val
        for c = 0; c < k; c = c + 1 {
          ata[r][c] += wg * row[r] * row[c]
        }
      }
    }
  }
  for r = 0; r < k; r = r + 1 {
    ata[r][r] += 1.0e-12
  }
  let a = solve_linear(ata, atd)
  Array::makei(n, fn(i) {
    let d = (i - m).abs()
    if d == 0 {
      a[0]
    } else {
      0.5 * a[d]
    }
  })
}
