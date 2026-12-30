// Stateful streaming filters (`SosStream`, `FirStream`) and adaptive filters
// (`NlmsFilter`, `RlsFilter`).

///|
/// Stateful streaming cascaded SOS filter processing one sample or chunk at a time.
pub struct SosStream {
  sos : Array[SosSection]
  z1 : Array[Double]
  z2 : Array[Double]
}

///|
pub fn SosStream::new(sos : ArrayView[SosSection]) -> SosStream {
  let secs = Array::makei(sos.length(), fn(i) { sos[i] })
  {
    sos: secs,
    z1: Array::make(sos.length(), 0.0),
    z2: Array::make(sos.length(), 0.0),
  }
}

///|
pub fn SosStream::reset(self : SosStream) -> Unit {
  for i = 0; i < self.z1.length(); i = i + 1 {
    self.z1[i] = 0.0
    self.z2[i] = 0.0
  }
}

///|
pub fn SosStream::step(self : SosStream, x : Double) -> Double {
  let mut cur = x
  for i = 0; i < self.sos.length(); i = i + 1 {
    let s = self.sos[i]
    let inv_a0 = if s.a0 == 0.0 { 1.0 } else { 1.0 / s.a0 }
    let b0 = s.b0 * inv_a0
    let b1 = s.b1 * inv_a0
    let b2 = s.b2 * inv_a0
    let a1 = s.a1 * inv_a0
    let a2 = s.a2 * inv_a0
    let y = b0 * cur + self.z1[i]
    self.z1[i] = b1 * cur - a1 * y + self.z2[i]
    self.z2[i] = b2 * cur - a2 * y
    cur = y
  }
  cur
}

///|
pub fn SosStream::process(
  self : SosStream,
  xs : ArrayView[Double],
) -> Array[Double] {
  Array::makei(xs.length(), fn(i) { self.step(xs[i]) })
}

///|
pub fn SosStream::process_into(
  self : SosStream,
  input : ArrayView[Double],
  output : Array[Double],
) -> Int32 {
  for i = 0; i < input.length(); i = i + 1 {
    output.push(self.step(input[i]))
  }
  input.length()
}

///|
pub fn SosStream::latency_samples(_self : SosStream) -> Int32 {
  0
}

///|
pub impl @spec.StreamProcessor for SosStream with fn step(self, x) {
  self.step(x)
}

///|
pub impl @spec.StreamProcessor for SosStream with fn process_into(
  self,
  input,
  output,
) {
  self.process_into(input, output)
}

///|
pub impl @spec.StreamProcessor for SosStream with fn reset(self) {
  self.reset()
}

///|
pub impl @spec.StreamProcessor for SosStream with fn latency_samples(self) {
  self.latency_samples()
}

///|
/// Stateful streaming FIR filter backed by a circular delay line.
pub struct FirStream {
  taps : Array[Double]
  buf : Array[Double]
  mut pos : Int32
}

///|
pub fn FirStream::new(taps : ArrayView[Double]) -> FirStream {
  {
    taps: Array::makei(taps.length(), fn(i) { taps[i] }),
    buf: Array::make(taps.length().max(1), 0.0),
    pos: 0,
  }
}

///|
pub fn FirStream::step(self : FirStream, x : Double) -> Double {
  let n = self.taps.length()
  if n == 0 {
    return 0.0
  }
  self.buf[self.pos] = x
  let mut acc = 0.0
  for k = 0; k < n; k = k + 1 {
    let idx = (self.pos - k + n) % n
    acc += self.taps[k] * self.buf[idx]
  }
  self.pos = (self.pos + 1) % n
  acc
}

///|
pub fn FirStream::reset(self : FirStream) -> Unit {
  for i = 0; i < self.buf.length(); i = i + 1 {
    self.buf[i] = 0.0
  }
  self.pos = 0
}

///|
pub fn FirStream::process_into(
  self : FirStream,
  input : ArrayView[Double],
  output : Array[Double],
) -> Int32 {
  for i = 0; i < input.length(); i = i + 1 {
    output.push(self.step(input[i]))
  }
  input.length()
}

///|
pub fn FirStream::latency_samples(self : FirStream) -> Int32 {
  self.taps.length() / 2
}

///|
pub impl @spec.StreamProcessor for FirStream with fn step(self, x) {
  self.step(x)
}

///|
pub impl @spec.StreamProcessor for FirStream with fn process_into(
  self,
  input,
  output,
) {
  self.process_into(input, output)
}

///|
pub impl @spec.StreamProcessor for FirStream with fn reset(self) {
  self.reset()
}

///|
pub impl @spec.StreamProcessor for FirStream with fn latency_samples(self) {
  self.latency_samples()
}

///|
/// Normalized Least Mean Squares (NLMS) adaptive FIR filter.
pub struct NlmsFilter {
  weights : Array[Double]
  buf : Array[Double]
  mu : Double
  eps : Double
}

///|
pub fn NlmsFilter::new(
  numtaps : Int32,
  mu~ : Double = 0.5,
  eps~ : Double = 1.0e-6,
) -> NlmsFilter {
  let n = numtaps.max(1)
  { weights: Array::make(n, 0.0), buf: Array::make(n, 0.0), mu, eps, }
}

///|
/// Updates filter with input sample `x` and desired target `d`; returns `(y_hat, error)`.
pub fn NlmsFilter::step(
  self : NlmsFilter,
  x : Double,
  d : Double,
) -> (Double, Double) {
  let n = self.weights.length()
  let mut i = n - 1
  while i > 0 {
    self.buf[i] = self.buf[i - 1]
    i -= 1
  }
  self.buf[0] = x
  let mut y = 0.0
  let mut norm = self.eps
  for k = 0; k < n; k = k + 1 {
    y += self.weights[k] * self.buf[k]
    norm += self.buf[k] * self.buf[k]
  }
  let err = d - y
  let gain = self.mu * err / norm
  for k = 0; k < n; k = k + 1 {
    self.weights[k] += gain * self.buf[k]
  }
  (y, err)
}

///|
/// Recursive Least Squares (RLS) adaptive FIR filter with forgetting factor `lam`.
pub struct RlsFilter {
  weights : Array[Double]
  buf : Array[Double]
  p : Array[Array[Double]]
  lam : Double
}

///|
pub fn RlsFilter::new(
  numtaps : Int32,
  lam~ : Double = 0.99,
  delta~ : Double = 1.0e2,
) -> RlsFilter {
  let n = numtaps.max(1)
  let p = Array::makei(n, fn(i) {
    let row = Array::make(n, 0.0)
    row[i] = delta
    row
  })
  { weights: Array::make(n, 0.0), buf: Array::make(n, 0.0), p, lam, }
}

///|
/// Updates RLS filter with input sample `x` and desired target `d`; returns `(y_hat, error)`.
pub fn RlsFilter::step(
  self : RlsFilter,
  x : Double,
  d : Double,
) -> (Double, Double) {
  let n = self.weights.length()
  let mut i = n - 1
  while i > 0 {
    self.buf[i] = self.buf[i - 1]
    i -= 1
  }
  self.buf[0] = x
  let mut y = 0.0
  for k = 0; k < n; k = k + 1 {
    y += self.weights[k] * self.buf[k]
  }
  let px = Array::make(n, 0.0)
  let mut denom = self.lam
  for r = 0; r < n; r = r + 1 {
    let mut s = 0.0
    for c = 0; c < n; c = c + 1 {
      s += self.p[r][c] * self.buf[c]
    }
    px[r] = s
    denom += self.buf[r] * s
  }
  let k_gain = Array::makei(n, fn(r) { px[r] / denom })
  let err = d - y
  for r = 0; r < n; r = r + 1 {
    self.weights[r] += k_gain[r] * err
  }
  let inv_lam = 1.0 / self.lam
  let p_next = Array::makei(n, fn(r) {
    Array::makei(n, fn(c) {
      let mut kxp = 0.0
      for j = 0; j < n; j = j + 1 {
        kxp += k_gain[r] * self.buf[j] * self.p[j][c]
      }
      (self.p[r][c] - kxp) * inv_lam
    })
  })
  for r = 0; r < n; r = r + 1 {
    for c = 0; c < n; c = c + 1 {
      self.p[r][c] = p_next[r][c]
    }
  }
  (y, err)
}
