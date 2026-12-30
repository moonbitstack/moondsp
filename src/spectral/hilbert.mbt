// Analytic signal (Hilbert transform), phase unwrapping, instantaneous phase
// & frequency, and real cepstrum.

///|
/// Complex analytic signal `x_a = x + j * H(x)` computed via one-sided FFT weighting.
pub fn hilbert_analytic(x : ArrayView[Double]) -> Array[@moonnum.Complex] {
  let n = x.length()
  if n == 0 {
    return []
  }
  let cx = Array::makei(n, fn(i) { @moonnum.Complex::new(x[i], 0.0) })
  let spec = @fft.fft(cx)
  let h = Array::make(n, 0.0)
  h[0] = 1.0
  if n % 2 == 0 {
    h[n / 2] = 1.0
    for k = 1; k < n / 2; k = k + 1 {
      h[k] = 2.0
    }
  } else {
    for k = 1; k <= (n - 1) / 2; k = k + 1 {
      h[k] = 2.0
    }
  }
  for k = 0; k < n; k = k + 1 {
    spec[k] = @moonnum.Complex::new(spec[k].re * h[k], spec[k].im * h[k])
  }
  @fft.ifft(spec)
}

///|
/// Instantaneous amplitude envelope of `x` via the analytic signal.
pub fn hilbert_envelope(x : ArrayView[Double]) -> Array[Double] {
  hilbert_analytic(x).map(fn(c) { (c.re * c.re + c.im * c.im).sqrt() })
}

///|
/// Unwraps phase jumps larger than `pi` into a continuous trajectory (matching `numpy.unwrap`).
pub fn unwrap_phase(phase : ArrayView[Double]) -> Array[Double] {
  let n = phase.length()
  if n == 0 {
    return []
  }
  let out = Array::make(n, 0.0)
  out[0] = phase[0]
  let two_pi = 2.0 * @math.PI
  for i = 1; i < n; i = i + 1 {
    let mut d = phase[i] - phase[i - 1]
    while d > @math.PI {
      d -= two_pi
    }
    while d < -@math.PI {
      d += two_pi
    }
    out[i] = out[i - 1] + d
  }
  out
}

///|
/// Unwrapped instantaneous phase (radians) of `x` from its analytic signal.
pub fn instantaneous_phase(x : ArrayView[Double]) -> Array[Double] {
  let wrapped = hilbert_analytic(x).map(fn(c) { @math.atan2(c.im, c.re) })
  unwrap_phase(wrapped[:])
}

///|
/// Instantaneous frequency (Hertz) computed as the phase derivative divided by `2 * pi / fs`.
pub fn instantaneous_frequency(
  x : ArrayView[Double],
  fs~ : Double = 1.0,
) -> Array[Double] {
  let ph = instantaneous_phase(x)
  let n = ph.length()
  if n < 2 {
    return []
  }
  let scale = fs / (2.0 * @math.PI)
  Array::makei(n - 1, fn(i) { (ph[i + 1] - ph[i]) * scale })
}

///|
/// Real cepstrum `ifft(log(|fft(x)|)).real`.
pub fn real_cepstrum(x : ArrayView[Double]) -> Array[Double] {
  let n = x.length()
  if n == 0 {
    return []
  }
  let cx = Array::makei(n, fn(i) { @moonnum.Complex::new(x[i], 0.0) })
  let spec = @fft.fft(cx)
  let log_mag = spec.map(fn(c) {
    let m = (c.re * c.re + c.im * c.im).sqrt().max(1.0e-20)
    @moonnum.Complex::new(@math.ln(m), 0.0)
  })
  @fft.ifft(log_mag).map(fn(c) { c.re })
}
