// Frequency response, group delay, phase delay, and Jury stability checks for SOS cascades.

///|
/// Frequency response `(worN_radians, H(e^{jw}))` of cascaded second-order sections.
pub fn sosfreqz(
  sos : ArrayView[SosSection],
  wor_n~ : Int32 = 512,
) -> (Array[Double], Array[@moonnum.Complex]) {
  let ws : Array[Double] = []
  let hs : Array[@moonnum.Complex] = []
  for i = 0; i < wor_n; i = i + 1 {
    let w = @math.PI * i.to_double() / wor_n.to_double()
    let z1 = @moonnum.Complex::new(@math.cos(-w), @math.sin(-w))
    let z2 = z1 * z1
    let mut h = @moonnum.Complex::new(1.0, 0.0)
    for s in sos {
      let num = @moonnum.Complex::new(s.b0, 0.0) +
        @moonnum.Complex::new(s.b1, 0.0) * z1 +
        @moonnum.Complex::new(s.b2, 0.0) * z2
      let den = @moonnum.Complex::new(s.a0, 0.0) +
        @moonnum.Complex::new(s.a1, 0.0) * z1 +
        @moonnum.Complex::new(s.a2, 0.0) * z2
      let dd = den.re * den.re + den.im * den.im
      let quot = @moonnum.Complex::new(
        (num.re * den.re + num.im * den.im) / dd,
        (num.im * den.re - num.re * den.im) / dd,
      )
      h = h * quot
    }
    ws.push(w)
    hs.push(h)
  }
  (ws, hs)
}

///|
/// Numerical group delay `-d(phase)/dw` (in samples) for cascaded SOS sections.
pub fn group_delay(
  sos : ArrayView[SosSection],
  wor_n~ : Int32 = 512,
) -> (Array[Double], Array[Double]) {
  let (ws, hs) = sosfreqz(sos, wor_n~)
  let gd = Array::make(wor_n, 0.0)
  let dw = @math.PI / wor_n.to_double()
  let mut prev_ph = @math.atan2(hs[0].im, hs[0].re)
  for i = 1; i < wor_n; i = i + 1 {
    let ph = @math.atan2(hs[i].im, hs[i].re)
    let mut dph = ph - prev_ph
    while dph > @math.PI {
      dph -= 2.0 * @math.PI
    }
    while dph < -@math.PI {
      dph += 2.0 * @math.PI
    }
    gd[i] = -dph / dw
    prev_ph = ph
  }
  if wor_n > 1 {
    gd[0] = gd[1]
  }
  (ws, gd)
}

///|
/// Numerical phase delay `-phase(w)/w` (in samples) for cascaded SOS sections.
pub fn phase_delay(
  sos : ArrayView[SosSection],
  wor_n~ : Int32 = 512,
) -> (Array[Double], Array[Double]) {
  let (ws, hs) = sosfreqz(sos, wor_n~)
  let pd = Array::make(wor_n, 0.0)
  let mut unwrapped = @math.atan2(hs[0].im, hs[0].re)
  let mut prev = unwrapped
  for i = 1; i < wor_n; i = i + 1 {
    let ph = @math.atan2(hs[i].im, hs[i].re)
    let mut dph = ph - prev
    while dph > @math.PI {
      dph -= 2.0 * @math.PI
    }
    while dph < -@math.PI {
      dph += 2.0 * @math.PI
    }
    unwrapped += dph
    prev = ph
    pd[i] = if ws[i] > 1.0e-12 { -unwrapped / ws[i] } else { 0.0 }
  }
  if wor_n > 1 {
    pd[0] = pd[1]
  }
  (ws, pd)
}

///|
/// Verifies every section in an SOS cascade lies strictly inside the Jury
/// stability triangle: `|a2| < 1 && |a1| < 1 + a2` (poles strictly inside unit circle).
pub fn verify_sos_stable(sos : ArrayView[SosSection]) -> Bool {
  for s in sos {
    if s.a0 == 0.0 || s.a0.is_nan() || s.a1.is_nan() || s.a2.is_nan() {
      return false
    }
    let a1 = s.a1 / s.a0
    let a2 = s.a2 / s.a0
    if !(a2.abs() < 1.0 && a1.abs() < 1.0 + a2) {
      return false
    }
  }
  true
}

///|
/// Checks Jury stability across all sections, raising `@spec.Refused::UnstableFilter` otherwise.
#callsite(autofill(loc))
pub fn check_sos_stable(
  sos : ArrayView[SosSection],
  loc~ : SourceLoc,
) -> Unit raise @spec.Refused {
  for i = 0; i < sos.length(); i = i + 1 {
    let s = sos[i]
    if s.a0 == 0.0 || s.a0.is_nan() || s.a1.is_nan() || s.a2.is_nan() {
      raise @spec.Refused::UnstableFilter(
        section=i,
        a1=s.a1,
        a2=s.a2,
        loc=loc.to_string(),
      )
    }
    let a1 = s.a1 / s.a0
    let a2 = s.a2 / s.a0
    if !(a2.abs() < 1.0 && a1.abs() < 1.0 + a2) {
      raise @spec.Refused::UnstableFilter(
        section=i,
        a1~,
        a2~,
        loc=loc.to_string(),
      )
    }
  }
}
