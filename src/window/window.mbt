///|
/// Window families accepted by `generate`.
pub(all) enum WindowKind {
  Hann
  Hamming
  Blackman
  BlackmanHarris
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
