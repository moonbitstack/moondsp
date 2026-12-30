///|
/// Window families accepted by `generate`.
pub(all) enum WindowKind {
  Hann
  Hamming
  Blackman
  BlackmanHarris
  FlatTop
  Bartlett
  Gaussian(Double)
  Kaiser(Double)
  Tukey(Double)
  Custom((Int32, Int32) -> Double)
}

///|
fn bessel_i0(x : Double) -> Double {
  let half = x * 0.5
  let mut sum = 1.0
  let mut term = 1.0
  for k = 1; k <= 25; k = k + 1 {
    let kf = k.to_double()
    term = term * (half / kf) * (half / kf)
    sum = sum + term
    if term < 1.0e-15 * sum {
      break
    }
  }
  sum
}

///|
/// Evaluate `n` samples of `kind`; `periodic=true` divides by `n` (DFT-even) instead of `n - 1`.
pub fn generate(
  kind : WindowKind,
  n : Int32,
  periodic~ : Bool = false,
) -> Array[Double] {
  if n <= 0 {
    return []
  }
  if n == 1 {
    return [1.0]
  }
  let denom = if periodic { n.to_double() } else { (n - 1).to_double() }
  let pi2 = 2.0 * @math.PI
  let pi4 = 4.0 * @math.PI
  let pi6 = 6.0 * @math.PI
  let out : Array[Double] = []
  match kind {
    Hann =>
      for i = 0; i < n; i = i + 1 {
        let r = i.to_double() / denom
        out.push(0.5 - 0.5 * @math.cos(pi2 * r))
      }
    Hamming =>
      for i = 0; i < n; i = i + 1 {
        let r = i.to_double() / denom
        out.push(0.54 - 0.46 * @math.cos(pi2 * r))
      }
    Blackman =>
      for i = 0; i < n; i = i + 1 {
        let r = i.to_double() / denom
        out.push(0.42 - 0.5 * @math.cos(pi2 * r) + 0.08 * @math.cos(pi4 * r))
      }
    BlackmanHarris =>
      for i = 0; i < n; i = i + 1 {
        let r = i.to_double() / denom
        out.push(
          0.35875 -
          0.48829 * @math.cos(pi2 * r) +
          0.14128 * @math.cos(pi4 * r) -
          0.01168 * @math.cos(pi6 * r),
        )
      }
    FlatTop =>
      for i = 0; i < n; i = i + 1 {
        let r = i.to_double() / denom
        out.push(
          0.21557895 -
          0.41663158 * @math.cos(pi2 * r) +
          0.277263158 * @math.cos(pi4 * r) -
          0.083578947 * @math.cos(pi6 * r) +
          0.006947368 * @math.cos(8.0 * @math.PI * r),
        )
      }
    Bartlett => {
      let half = denom * 0.5
      for i = 0; i < n; i = i + 1 {
        let t = (i.to_double() - half).abs() / half
        out.push(1.0 - t)
      }
    }
    Gaussian(std) => {
      let half = denom * 0.5
      let denom2 = 2.0 * std * std
      for i = 0; i < n; i = i + 1 {
        let d = i.to_double() - half
        out.push(@math.exp(-(d * d) / denom2))
      }
    }
    Kaiser(beta) => {
      let i0_beta = bessel_i0(beta)
      let half = denom * 0.5
      for i = 0; i < n; i = i + 1 {
        let t = (i.to_double() - half) / half
        let arg = 1.0 - t * t
        let s = if arg > 0.0 { arg.sqrt() } else { 0.0 }
        out.push(bessel_i0(beta * s) / i0_beta)
      }
    }
    Tukey(alpha) =>
      if alpha <= 0.0 {
        for _i = 0; _i < n; _i = _i + 1 {
          out.push(1.0)
        }
      } else if alpha >= 1.0 {
        return generate(WindowKind::Hann, n, periodic~)
      } else {
        let edge = alpha * denom * 0.5
        for i = 0; i < n; i = i + 1 {
          let x = i.to_double()
          if x < edge {
            out.push(0.5 * (1.0 + @math.cos(@math.PI * (x / edge - 1.0))))
          } else if x <= denom - edge {
            out.push(1.0)
          } else {
            out.push(
              0.5 * (1.0 + @math.cos(@math.PI * ((denom - x) / edge - 1.0))),
            )
          }
        }
      }
    Custom(f) =>
      for i = 0; i < n; i = i + 1 {
        out.push(f(i, n))
      }
  }
  out
}

///|
/// Discrete prolate spheroidal sequences (Slepian tapers) computed via the
/// symmetric tridiagonal eigenproblem (`@linalg.eigh`).
pub fn dpss(n : Int32, nw : Double, kmax~ : Int32 = 1) -> Array[Array[Double]] {
  if n <= 0 || kmax <= 0 {
    return []
  }
  let k_ret = if kmax < n { kmax } else { n }
  if n == 1 {
    return [[1.0]]
  }
  let w = nw / n.to_double()
  let cos_2pi_w = @math.cos(2.0 * @math.PI * w)
  let mat = Array::make(n * n, 0.0)
  let center = (n - 1).to_double() * 0.5
  for i = 0; i < n; i = i + 1 {
    let d = center - i.to_double()
    mat[i * n + i] = d * d * cos_2pi_w
    if i + 1 < n {
      let off = 0.5 * ((i + 1) * (n - 1 - i)).to_double()
      mat[i * n + i + 1] = off
      mat[(i + 1) * n + i] = off
    }
  }
  let arr = @moonvec.from_doubles(mat, [n, n]) catch { _ => return [] }
  let (evals, evecs) = @linalg.eigh(arr) catch { _ => return [] }
  let ev = evals.to_doubles() catch { _ => return [] }
  let ec = evecs.to_doubles() catch { _ => return [] }
  // Sort eigenvalues descending (largest concentration first).
  let idxs = Array::makei(n, fn(i) { i })
  idxs.sort_by(fn(a, b) { ev[b].compare(ev[a]) })
  let tapers : Array[Array[Double]] = []
  for k = 0; k < k_ret; k = k + 1 {
    let col = idxs[k]
    let v = Array::makei(n, fn(r) { ec[r * n + col] })
    // Enforce positive sum/center sign convention matching SciPy.
    let mut sum = 0.0
    for x in v {
      sum += x
    }
    let flip = if k % 2 == 0 {
      sum < 0.0
    } else {
      let mut wsum = 0.0
      for i = 0; i < n; i = i + 1 {
        wsum += (center - i.to_double()) * v[i]
      }
      wsum < 0.0
    }
    if flip {
      for i = 0; i < n; i = i + 1 {
        v[i] = -v[i]
      }
    }
    tapers.push(v)
  }
  tapers
}

///|
/// Checks the Constant Overlap-Add (COLA) constraint for window `win` and hop `hop`.
pub fn check_cola(
  win : ArrayView[Double],
  hop : Int32,
  tol~ : Double = 1.0e-10,
) -> Bool {
  let n = win.length()
  if n == 0 || hop <= 0 || hop > n {
    return false
  }
  let sums = Array::make(hop, 0.0)
  for i = 0; i < n; i = i + 1 {
    sums[i % hop] += win[i]
  }
  let mean = sums.fold(init=0.0, fn(a, b) { a + b }) / hop.to_double()
  if mean.abs() <= 1.0e-15 {
    return false
  }
  for s in sums {
    if (s - mean).abs() > tol * mean.abs() {
      return false
    }
  }
  true
}

///|
/// Symmetric (`periodic=false`) or DFT-even (`periodic=true`) Hann window of `n` samples.
pub fn hann(n : Int32, periodic~ : Bool = false) -> Array[Double] {
  generate(Hann, n, periodic~)
}

///|
/// Symmetric or periodic Hamming window of `n` samples.
pub fn hamming(n : Int32, periodic~ : Bool = false) -> Array[Double] {
  generate(Hamming, n, periodic~)
}

///|
/// Symmetric or periodic Kaiser window of `n` samples with shape parameter `beta`.
pub fn kaiser(
  n : Int32,
  beta : Double,
  periodic~ : Bool = false,
) -> Array[Double] {
  generate(Kaiser(beta), n, periodic~)
}

///|
/// Checks the Non-zero Overlap-Add (NOLA) constraint for squared window `win` and hop `hop`.
pub fn check_nola(
  win : ArrayView[Double],
  hop : Int32,
  tol~ : Double = 1.0e-10,
) -> Bool {
  let n = win.length()
  if n == 0 || hop <= 0 || hop > n {
    return false
  }
  let sums = Array::make(hop, 0.0)
  for i = 0; i < n; i = i + 1 {
    sums[i % hop] += win[i] * win[i]
  }
  for s in sums {
    if s <= tol {
      return false
    }
  }
  true
}
