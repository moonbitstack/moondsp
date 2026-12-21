// Discrete and continuous wavelet transforms (Haar, Db2/4/6/8, Sym4, Coif2),
// multi-level 1D/2D decomposition & reconstruction, denoising, and CWT (Morlet, Ricker).

///|
/// Supported orthogonal wavelet filter families.
#derive(Eq)
pub(all) enum WaveletKind {
  Haar
  Db2
  Db4
  Db6
  Db8
  Sym4
  Coif2
}

///|
/// Continuous wavelet kernel family.
#derive(Eq)
pub(all) enum CwtKind {
  Morlet
  Ricker
}

///|
/// Shrinkage rule for wavelet denoising.
#derive(Eq)
pub(all) enum ThresholdMode {
  Soft
  Hard
}

///|
/// Returns the orthonormal decomposition low-pass and high-pass filters `(dec_lo, dec_hi)`.
pub fn filters(kind : WaveletKind) -> (Array[Double], Array[Double]) {
  let lo : Array[Double] = match kind {
    Haar => [0.7071067811865476, 0.7071067811865476]
    Db2 =>
      [
        -0.12940952255126037, 0.2241438680420134, 0.8365163037378079, 0.48296291314453416,
      ]
    Db4 =>
      [
        -0.010597401785069032, 0.0328830116668852, 0.030841381835560764, -0.18703481171909309,
        -0.027983769416859854, 0.6308807679298589, 0.7148465705529157, 0.2303778133088965,
      ]
    Db6 =>
      [
        -0.0010773010853084796, 0.004777257510945511, 0.0005538422011614961, -0.03158203931748603,
        0.027522865530305727, 0.09750160558732304, -0.12976686756726194, -0.22626469396544006,
        0.31525035170919763, 0.7511339080210954, 0.49462389039845306, 0.11154074335010947,
      ]
    Db8 =>
      [
        -0.00011747678412476953, 0.0006754494064505693, -0.00039174037337694705,
        -0.004870352993451974, 0.008746094047406081, 0.013981027917399518, -0.0440882539307952,
        -0.017369301001808346, 0.1287474266204837, 0.0004724845739124322, -0.2840155429615709,
        -0.015829105256381606, 0.5853546836541907, 0.6756307362972904, 0.3128715909143031,
        0.05441584224310401,
      ]
    Sym4 =>
      [
        -0.07576571478927333, -0.02963552764599851, 0.49761866763201545, 0.8037387518059161,
        0.29785779560527736, -0.09921954357684722, -0.012603967262037833, 0.0322231006040427,
      ]
    Coif2 =>
      [
        -0.0007205494453645122, -0.0018232088707029932, 0.0056114348193944995, 0.023680171946334084,
        -0.0594344186464569, -0.076488599078311, 0.41700518442169254, 0.8127236354455423,
        0.3861100668211622, -0.06737255472196302, -0.04146493678175915, 0.016387336463522112,
      ]
  }
  let n = lo.length()
  let hi = Array::makei(n, fn(k) {
    let sign = if k % 2 == 0 { 1.0 } else { -1.0 }
    sign * lo[n - 1 - k]
  })
  (lo, hi)
}

///|
/// Periodized single-level 1D Discrete Wavelet Transform (exact energy-preserving).
pub fn dwt(
  x : ArrayView[Double],
  kind~ : WaveletKind = Haar,
) -> (Array[Double], Array[Double]) {
  let n = x.length()
  let half = n / 2
  if half == 0 {
    return ([], [])
  }
  let n_even = half * 2
  let (lo, hi) = filters(kind)
  let flen = lo.length()
  let approx = Array::make(half, 0.0)
  let detail = Array::make(half, 0.0)
  for k = 0; k < half; k = k + 1 {
    let base = 2 * k
    let mut sa = 0.0
    let mut sd = 0.0
    for j = 0; j < flen; j = j + 1 {
      let idx = (base + j) % n_even
      sa += lo[j] * x[idx]
      sd += hi[j] * x[idx]
    }
    approx[k] = sa
    detail[k] = sd
  }
  (approx, detail)
}

///|
/// Exact inverse of periodized single-level 1D DWT.
pub fn idwt(
  approx : ArrayView[Double],
  detail : ArrayView[Double],
  kind~ : WaveletKind = Haar,
) -> Array[Double] {
  let half = if approx.length() < detail.length() {
    approx.length()
  } else {
    detail.length()
  }
  if half == 0 {
    return []
  }
  let n = half * 2
  let (lo, hi) = filters(kind)
  let flen = lo.length()
  let out = Array::make(n, 0.0)
  for k = 0; k < half; k = k + 1 {
    let base = 2 * k
    let ak = approx[k]
    let dk = detail[k]
    for j = 0; j < flen; j = j + 1 {
      let idx = (base + j) % n
      out[idx] += lo[j] * ak + hi[j] * dk
    }
  }
  out
}

///|
/// Multi-level 1D decomposition returning `[cA_L, cD_L, ..., cD_1]`.
pub fn wavedec(
  x : ArrayView[Double],
  kind~ : WaveletKind = Haar,
  level~ : Int32 = 1,
) -> Array[Array[Double]] {
  let mut cur = Array::makei(x.length(), fn(i) { x[i] })
  let details : Array[Array[Double]] = []
  for _l = 0; _l < level; _l = _l + 1 {
    if cur.length() < 2 {
      break
    }
    let (a, d) = dwt(cur[:], kind~)
    cur = a
    details.push(d)
  }
  let coeffs : Array[Array[Double]] = [cur]
  let mut i = details.length() - 1
  while i >= 0 {
    coeffs.push(details[i])
    i -= 1
  }
  coeffs
}

///|
/// Multi-level 1D reconstruction from `[cA_L, cD_L, ..., cD_1]`.
pub fn waverec(
  coeffs : ArrayView[Array[Double]],
  kind~ : WaveletKind = Haar,
) -> Array[Double] {
  if coeffs.length() == 0 {
    return []
  }
  let mut cur = coeffs[0].copy()
  for i = 1; i < coeffs.length(); i = i + 1 {
    cur = idwt(cur[:], coeffs[i][:], kind~)
  }
  cur
}

///|
/// Single-level 2D DWT returning `(LL, LH, HL, HH)` subbands.
pub fn dwt2(
  mat : ArrayView[Array[Double]],
  kind~ : WaveletKind = Haar,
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
    let (a, d) = dwt(mat[r][:], kind~)
    row_a.push(a)
    row_d.push(d)
  }
  let ll = Array::makei(half_r, fn(_) { Array::make(half_c, 0.0) })
  let lh = Array::makei(half_r, fn(_) { Array::make(half_c, 0.0) })
  let hl = Array::makei(half_r, fn(_) { Array::make(half_c, 0.0) })
  let hh = Array::makei(half_r, fn(_) { Array::make(half_c, 0.0) })
  for c = 0; c < half_c; c = c + 1 {
    let col_a = Array::makei(rows, fn(r) { row_a[r][c] })
    let col_d = Array::makei(rows, fn(r) { row_d[r][c] })
    let (ca, cd) = dwt(col_a[:], kind~)
    let (da, dd) = dwt(col_d[:], kind~)
    for r = 0; r < half_r; r = r + 1 {
      ll[r][c] = ca[r]
      lh[r][c] = cd[r]
      hl[r][c] = da[r]
      hh[r][c] = dd[r]
    }
  }
  (ll, lh, hl, hh)
}

///|
/// Exact inverse single-level 2D DWT from `(LL, LH, HL, HH)`.
pub fn idwt2(
  ll : ArrayView[Array[Double]],
  lh : ArrayView[Array[Double]],
  hl : ArrayView[Array[Double]],
  hh : ArrayView[Array[Double]],
  kind~ : WaveletKind = Haar,
) -> Array[Array[Double]] {
  let half_r = ll.length()
  if half_r == 0 {
    return []
  }
  let half_c = ll[0].length()
  let rows = half_r * 2
  let row_a = Array::makei(rows, fn(_) { Array::make(half_c, 0.0) })
  let row_d = Array::makei(rows, fn(_) { Array::make(half_c, 0.0) })
  for c = 0; c < half_c; c = c + 1 {
    let ca = Array::makei(half_r, fn(r) { ll[r][c] })
    let cd = Array::makei(half_r, fn(r) { lh[r][c] })
    let da = Array::makei(half_r, fn(r) { hl[r][c] })
    let dd = Array::makei(half_r, fn(r) { hh[r][c] })
    let ra = idwt(ca[:], cd[:], kind~)
    let rd = idwt(da[:], dd[:], kind~)
    for r = 0; r < rows; r = r + 1 {
      row_a[r][c] = ra[r]
      row_d[r][c] = rd[r]
    }
  }
  Array::makei(rows, fn(r) { idwt(row_a[r][:], row_d[r][:], kind~) })
}

///|
/// Multi-level 2D decomposition returning `(cA_L, [(LH, HL, HH)_L, ..., (LH, HL, HH)_1])`.
pub fn wavedec2(
  mat : ArrayView[Array[Double]],
  kind~ : WaveletKind = Haar,
  level~ : Int32 = 1,
) -> (
  Array[Array[Double]],
  Array[(Array[Array[Double]], Array[Array[Double]], Array[Array[Double]])],
) {
  let mut cur = Array::makei(mat.length(), fn(i) { mat[i].copy() })
  let rev_details : Array[
    (Array[Array[Double]], Array[Array[Double]], Array[Array[Double]]),
  ] = []
  for _l = 0; _l < level; _l = _l + 1 {
    if cur.length() < 2 || cur[0].length() < 2 {
      break
    }
    let (ll, lh, hl, hh) = dwt2(cur[:], kind~)
    cur = ll
    rev_details.push((lh, hl, hh))
  }
  let details : Array[
    (Array[Array[Double]], Array[Array[Double]], Array[Array[Double]]),
  ] = []
  let mut i = rev_details.length() - 1
  while i >= 0 {
    details.push(rev_details[i])
    i -= 1
  }
  (cur, details)
}

///|
/// Multi-level 2D reconstruction.
pub fn waverec2(
  approx : ArrayView[Array[Double]],
  details : ArrayView[
    (Array[Array[Double]], Array[Array[Double]], Array[Array[Double]]),
  ],
  kind~ : WaveletKind = Haar,
) -> Array[Array[Double]] {
  let mut cur = Array::makei(approx.length(), fn(i) { approx[i].copy() })
  for i = 0; i < details.length(); i = i + 1 {
    let (lh, hl, hh) = details[i]
    cur = idwt2(cur[:], lh[:], hl[:], hh[:], kind~)
  }
  cur
}

///|
/// VisuShrink wavelet denoising using MAD noise estimate on the finest detail band.
pub fn wavelet_denoise(
  x : ArrayView[Double],
  kind~ : WaveletKind = Db4,
  level~ : Int32 = 1,
  mode~ : ThresholdMode = Soft,
) -> Array[Double] {
  if x.length() < 2 {
    return Array::makei(x.length(), fn(i) { x[i] })
  }
  let coeffs = wavedec(x, kind~, level~)
  let finest = coeffs[coeffs.length() - 1]
  let abs_d = finest.map(fn(v) { v.abs() })
  abs_d.sort()
  let med = if abs_d.length() == 0 { 0.0 } else { abs_d[abs_d.length() / 2] }
  let sigma = med / 0.6744897501960817
  let thr = sigma * (2.0 * @math.ln(x.length().to_double())).sqrt()
  for lvl = 1; lvl < coeffs.length(); lvl = lvl + 1 {
    let band = coeffs[lvl]
    for i = 0; i < band.length(); i = i + 1 {
      let v = band[i]
      band[i] = match mode {
        Hard => if v.abs() < thr { 0.0 } else { v }
        Soft =>
          if v.abs() <= thr {
            0.0
          } else if v > 0.0 {
            v - thr
          } else {
            v + thr
          }
      }
    }
  }
  waverec(coeffs[:], kind~)
}

///|
/// Continuous Wavelet Transform over `scales` using Morlet or Ricker (Mexican hat) wavelet.
pub fn cwt(
  x : ArrayView[Double],
  scales : ArrayView[Double],
  kind~ : CwtKind = Ricker,
  omega0~ : Double = 5.0,
) -> Array[Array[@moonnum.Complex]] {
  let n = x.length()
  let out : Array[Array[@moonnum.Complex]] = []
  for sc in scales {
    let row = Array::make(n, @moonnum.Complex::new(0.0, 0.0))
    let inv_sqrt_s = 1.0 / sc.sqrt()
    let half_w = (4.0 * sc).ceil().to_int().min(n)
    for t = 0; t < n; t = t + 1 {
      let mut re = 0.0
      let mut im = 0.0
      let lo = (t - half_w).max(0)
      let hi = (t + half_w).min(n - 1)
      for tau = lo; tau <= hi; tau = tau + 1 {
        let u = (tau - t).to_double() / sc
        match kind {
          Ricker => {
            let norm = 2.0 / (3.0.sqrt() * @math.pow(@math.PI, 0.25))
            let psi = norm *
              (1.0 - u * u) *
              @math.exp(-0.5 * u * u) *
              inv_sqrt_s
            re += x[tau] * psi
          }
          Morlet => {
            let env = @math.pow(@math.PI, -0.25) *
              @math.exp(-0.5 * u * u) *
              inv_sqrt_s
            re += x[tau] * env * @math.cos(omega0 * u)
            im -= x[tau] * env * @math.sin(omega0 * u)
          }
        }
      }
      row[t] = @moonnum.Complex::new(re, im)
    }
    out.push(row)
  }
  out
}
