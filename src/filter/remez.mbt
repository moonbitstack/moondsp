// Parks-McClellan Remez extremal-exchange equiripple linear-phase FIR design.

///|
fn barycentric_weights(x : ArrayView[Double]) -> Array[Double] {
  let n = x.length()
  let ad = Array::make(n, 1.0)
  for j = 0; j < n; j = j + 1 {
    let mut prod = 1.0
    let xj = x[j]
    for k = 0; k < n; k = k + 1 {
      if k != j {
        let diff = xj - x[k]
        prod *= if diff.abs() < 1.0e-12 {
          if diff >= 0.0 {
            1.0e-12
          } else {
            -1.0e-12
          }
        } else {
          diff
        }
      }
    }
    ad[j] = 1.0 / prod
  }
  ad
}

///|
fn barycentric_eval(
  x_val : Double,
  xk : ArrayView[Double],
  yk : ArrayView[Double],
  ad : ArrayView[Double],
) -> Double {
  let mut num = 0.0
  let mut den = 0.0
  for j = 0; j < xk.length(); j = j + 1 {
    let diff = x_val - xk[j]
    if diff.abs() < 1.0e-12 {
      return yk[j]
    }
    let w = ad[j] / diff
    num += w * yk[j]
    den += w
  }
  if den.abs() > 1.0e-30 {
    num / den
  } else {
    0.0
  }
}

///|
/// True Parks-McClellan Remez extremal-exchange equiripple Type-I linear-phase FIR design.
/// Uses barycentric Lagrange interpolation for exact deviation `delta` and alternating-sign
/// local extrema exchange until the Chebyshev alternation condition holds on `m + 2` points.
pub fn remez(
  numtaps : Int32,
  bands : ArrayView[Double],
  desired : ArrayView[Double],
  weight~ : ArrayView[Double] = [],
  iters~ : Int32 = 40,
) -> Array[Double] {
  let n = if numtaps < 3 {
    3
  } else if numtaps % 2 == 0 {
    numtaps + 1
  } else {
    numtaps
  }
  let m = (n - 1) / 2
  let r = m + 1
  let n_ext = r + 1
  let nb = desired.length()
  if nb == 0 || bands.length() < 2 * nb {
    return Array::make(n, 0.0)
  }
  let grid_x : Array[Double] = []
  let grid_d : Array[Double] = []
  let grid_w : Array[Double] = []
  let density = 16
  for b = 0; b < nb; b = b + 1 {
    let f0 = bands[2 * b]
    let f1 = bands[2 * b + 1]
    let d_val = desired[b]
    let w_val = if b < weight.length() { weight[b] } else { 1.0 }
    let span = (f1 - f0).max(1.0e-6)
    let pts = (span * density.to_double() * r.to_double())
      .ceil()
      .to_int()
      .max(8)
    for j = 0; j < pts; j = j + 1 {
      let f = f0 + span * j.to_double() / (pts - 1).to_double()
      grid_x.push(@math.cos(@math.PI * f))
      grid_d.push(d_val)
      grid_w.push(w_val)
    }
  }
  let g = grid_x.length()
  if g < n_ext {
    return firls(n, bands, desired, weight~)
  }
  let ext = Array::makei(n_ext, fn(i) { i * (g - 1) / (n_ext - 1) })
  let mut best_yk = Array::make(n_ext, 0.0)
  let mut best_xk = Array::make(n_ext, 0.0)
  let mut best_ad = Array::make(n_ext, 0.0)
  let mut prev_delta = 1.0e30
  for _it = 0; _it < iters; _it = _it + 1 {
    let xk = Array::makei(n_ext, fn(j) { grid_x[ext[j]] })
    let ad = barycentric_weights(xk[:])
    let mut num = 0.0
    let mut den = 0.0
    for j = 0; j < n_ext; j = j + 1 {
      let sgn = if j % 2 == 0 { 1.0 } else { -1.0 }
      num += ad[j] * grid_d[ext[j]]
      den += sgn * ad[j] / grid_w[ext[j]]
    }
    let delta = if den.abs() > 1.0e-30 { num / den } else { 0.0 }
    let yk = Array::makei(n_ext, fn(j) {
      let sgn = if j % 2 == 0 { 1.0 } else { -1.0 }
      grid_d[ext[j]] - sgn * delta / grid_w[ext[j]]
    })
    best_xk = xk
    best_yk = yk
    best_ad = ad
    let err = Array::makei(g, fn(i) {
      let a_val = barycentric_eval(
        grid_x[i],
        best_xk[:],
        best_yk[:],
        best_ad[:],
      )
      grid_w[i] * (grid_d[i] - a_val)
    })
    let cands : Array[Int32] = []
    for i = 0; i < g; i = i + 1 {
      let ei = err[i].abs()
      let is_left = i == 0 || ei >= err[i - 1].abs()
      let is_right = i == g - 1 || ei >= err[i + 1].abs()
      if is_left && is_right {
        cands.push(i)
      }
    }
    let alt : Array[Int32] = []
    for idx in cands {
      if alt.length() == 0 {
        alt.push(idx)
      } else {
        let last = alt[alt.length() - 1]
        let same_sign = (err[idx] >= 0.0 && err[last] >= 0.0) ||
          (err[idx] < 0.0 && err[last] < 0.0)
        if same_sign {
          if err[idx].abs() > err[last].abs() {
            alt[alt.length() - 1] = idx
          }
        } else {
          alt.push(idx)
        }
      }
    }
    while alt.length() > n_ext {
      let mut min_pos = 0
      for j = 1; j < alt.length(); j = j + 1 {
        if err[alt[j]].abs() < err[alt[min_pos]].abs() {
          min_pos = j
        }
      }
      let _ = alt.remove(min_pos)
    }
    if alt.length() != n_ext {
      break
    }
    let mut changed = false
    for j = 0; j < n_ext; j = j + 1 {
      if alt[j] != ext[j] {
        ext[j] = alt[j]
        changed = true
      }
    }
    let rel = (delta.abs() - prev_delta.abs()).abs() / delta.abs().max(1.0e-12)
    prev_delta = delta
    if !changed || rel < 1.0e-10 {
      break
    }
  }
  let coeffs = Array::make(r, 0.0)
  for c = 0; c < r; c = c + 1 {
    let mut sum = 0.0
    for j = 0; j < n; j = j + 1 {
      let w = 2.0 * @math.PI * j.to_double() / n.to_double()
      let val = barycentric_eval(
        @math.cos(w),
        best_xk[:],
        best_yk[:],
        best_ad[:],
      )
      sum += val * @math.cos(c.to_double() * w)
    }
    coeffs[c] = if c == 0 {
      sum / n.to_double()
    } else {
      2.0 * sum / n.to_double()
    }
  }
  Array::makei(n, fn(i) {
    let d = (i - m).abs()
    if d == 0 {
      coeffs[0]
    } else {
      0.5 * coeffs[d]
    }
  })
}
