// Undecimated shift-invariant Stationary Wavelet Transform (à trous algorithm),
// translation-invariant denoising, and full binary Wavelet Packet decomposition.

///|
/// Upsamples filter `h` by inserting `2^level - 1` zeros between adjacent taps (stride `step = 1 << level`).
fn upsample_filter(h : Array[Double], step : Int32) -> Array[Double] {
  if step <= 1 {
    return h.copy()
  }
  let n = h.length()
  let out = Array::make((n - 1) * step + 1, 0.0)
  for i = 0; i < n; i = i + 1 {
    out[i * step] = h[i]
  }
  out
}

///|
/// Single-level undecimated forward transform returning `(approx, detail)` of the same length as `x`.
fn swt_step(
  x : ArrayView[Double],
  lo : ArrayView[Double],
  hi : ArrayView[Double],
  step : Int32,
) -> (Array[Double], Array[Double]) {
  let n = x.length()
  let flen = lo.length()
  let approx = Array::make(n, 0.0)
  let detail = Array::make(n, 0.0)
  for k = 0; k < n; k = k + 1 {
    let mut sa = 0.0
    let mut sd = 0.0
    for j = 0; j < flen; j = j + 1 {
      let idx = (k + j * step) % n
      sa += lo[j] * x[idx]
      sd += hi[j] * x[idx]
    }
    approx[k] = sa
    detail[k] = sd
  }
  (approx, detail)
}

///|
/// Single-level undecimated inverse transform averaging both even and odd shift phases.
fn iswt_step(
  approx : ArrayView[Double],
  detail : ArrayView[Double],
  lo : ArrayView[Double],
  hi : ArrayView[Double],
  step : Int32,
) -> Array[Double] {
  let n = approx.length()
  let flen = lo.length()
  let out = Array::make(n, 0.0)
  for k = 0; k < n; k = k + 1 {
    let ak = approx[k]
    let dk = detail[k]
    for j = 0; j < flen; j = j + 1 {
      let idx = (k + j * step) % n
      out[idx] += 0.5 * (lo[j] * ak + hi[j] * dk)
    }
  }
  out
}

///|
/// Undecimated 1D Stationary Wavelet Transform (*à trous* algorithm).
/// Returns `[(cA_1, cD_1), ..., (cA_L, cD_L)]` with every band equal in length to `x`.
pub fn swt(
  x : ArrayView[Double],
  kind~ : WaveletKind = Haar,
  level~ : Int32 = 1,
) -> Array[(Array[Double], Array[Double])] {
  let n = x.length()
  if n == 0 || level <= 0 {
    return []
  }
  let (lo, hi) = filters(kind)
  let _ = upsample_filter // retained for explicit à trous filter visualization if needed
  let mut cur = Array::makei(n, fn(i) { x[i] })
  let out : Array[(Array[Double], Array[Double])] = []
  let mut step = 1
  for _l = 0; _l < level; _l = _l + 1 {
    let (a, d) = swt_step(cur[:], lo[:], hi[:], step)
    out.push((a, d))
    cur = a
    step = step << 1
  }
  out
}

///|
/// Exact inverse of the undecimated 1D Stationary Wavelet Transform.
pub fn iswt(
  coeffs : ArrayView[(Array[Double], Array[Double])],
  kind~ : WaveletKind = Haar,
) -> Array[Double] {
  let levels = coeffs.length()
  if levels == 0 {
    return []
  }
  let (lo, hi) = filters(kind)
  let mut cur = coeffs[levels - 1].0.copy()
  let mut lvl = levels - 1
  while lvl >= 0 {
    let step = 1 << lvl
    let (_, d) = coeffs[lvl]
    cur = iswt_step(cur[:], d[:], lo[:], hi[:], step)
    lvl -= 1
  }
  cur
}

///|
/// Translation-invariant VisuShrink denoising via the undecimated SWT.
/// Suppresses pseudo-Gibbs ringing near step edges compared to decimated `wavelet_denoise`.
pub fn swt_denoise(
  x : ArrayView[Double],
  kind~ : WaveletKind = Db4,
  level~ : Int32 = 2,
  mode~ : ThresholdMode = Soft,
) -> Array[Double] {
  let n = x.length()
  if n < 2 || level <= 0 {
    return Array::makei(n, fn(i) { x[i] })
  }
  let bands = swt(x, kind~, level~)
  let finest = bands[0].1
  let abs_d = finest.map(fn(v) { v.abs() })
  abs_d.sort()
  let med = if abs_d.length() == 0 { 0.0 } else { abs_d[abs_d.length() / 2] }
  let sigma = med / 0.6744897501960817
  let thr = sigma * (2.0 * @math.ln(n.to_double())).sqrt()
  let shrunk : Array[(Array[Double], Array[Double])] = []
  for b in bands {
    let (a, d) = b
    let d_new = d.map(fn(v) {
      match mode {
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
    })
    shrunk.push((a, d_new))
  }
  iswt(shrunk[:], kind~)
}

///|
/// Full binary Wavelet Packet decomposition tree.
/// `levels[l]` holds the `2^l` subbands at depth `l` in natural frequency order.
pub struct WaveletPacket {
  kind : WaveletKind
  max_level : Int32
  levels : Array[Array[Array[Double]]]
}

///|
/// Builds a full binary Wavelet Packet tree up to depth `max_level`.
pub fn WaveletPacket::decompose(
  x : ArrayView[Double],
  kind~ : WaveletKind = Haar,
  max_level~ : Int32 = 2,
) -> WaveletPacket {
  let root = Array::makei(x.length(), fn(i) { x[i] })
  let levels : Array[Array[Array[Double]]] = [[root]]
  let mut actual = 0
  for _l = 0; _l < max_level; _l = _l + 1 {
    let prev = levels[levels.length() - 1]
    if prev.length() == 0 || prev[0].length() < 2 {
      break
    }
    let next : Array[Array[Double]] = []
    for node in prev {
      let (a, d) = dwt(node[:], kind~)
      next.push(a)
      next.push(d)
    }
    levels.push(next)
    actual += 1
  }
  { kind, max_level: actual, levels, }
}

///|
/// Returns the subband coefficients at `(level, index)`.
pub fn WaveletPacket::node(
  self : WaveletPacket,
  level : Int32,
  index : Int32,
) -> Array[Double] {
  if level < 0 || level >= self.levels.length() {
    return []
  }
  let row = self.levels[level]
  if index < 0 || index >= row.length() {
    return []
  }
  row[index].copy()
}

///|
/// Returns the energy (`sum(c^2)`) of each subband at `level`.
pub fn WaveletPacket::band_energies(
  self : WaveletPacket,
  level : Int32,
) -> Array[Double] {
  if level < 0 || level >= self.levels.length() {
    return []
  }
  self.levels[level].map(fn(band) {
    let mut e = 0.0
    for v in band {
      e += v * v
    }
    e
  })
}

///|
fn shannon_entropy(coeffs : ArrayView[Double]) -> Double {
  let mut sum = 0.0
  for v in coeffs {
    let e = v * v
    if e > 1.0e-30 {
      sum -= e * @math.ln(e)
    }
  }
  sum
}

///|
/// Computes the minimum Shannon entropy across the packet tree (Coifman-Wickerhauser best basis).
pub fn WaveletPacket::best_basis_entropy(self : WaveletPacket) -> Double {
  fn cost(self : WaveletPacket, lvl : Int32, idx : Int32) -> Double {
    let here = shannon_entropy(self.levels[lvl][idx][:])
    if lvl >= self.max_level {
      return here
    }
    let children = cost(self, lvl + 1, 2 * idx) +
      cost(self, lvl + 1, 2 * idx + 1)
    if children < here {
      children
    } else {
      here
    }
  }
  cost(self, 0, 0)
}

///|
/// Reconstructs the time-domain signal from all subbands at `level`.
pub fn WaveletPacket::reconstruct_level(
  self : WaveletPacket,
  level : Int32,
) -> Array[Double] {
  if level < 0 || level >= self.levels.length() {
    return []
  }
  let mut cur = self.levels[level].map(fn(b) { b.copy() })
  while cur.length() > 1 {
    let next : Array[Array[Double]] = []
    let mut i = 0
    while i + 1 < cur.length() {
      next.push(idwt(cur[i][:], cur[i + 1][:], kind=self.kind))
      i += 2
    }
    cur = next
  }
  if cur.length() == 1 {
    cur[0]
  } else {
    []
  }
}
