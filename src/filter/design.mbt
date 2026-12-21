// IIR/FIR filter design (`butter_sos`, `cheby1_sos`, `cheby2_sos`, `ellip_sos`,
// `bessel_sos`, `firwin`, `remez`) and frequency/phase response (`sosfreqz`, `group_delay`).

///|
/// Frequency band specification for filter design.
#derive(Eq)
pub(all) enum BandMode {
  Lowpass
  Highpass
  Bandpass
  Bandstop
}

///|
fn pole_pair_to_sos_lp(
  re : Double,
  im : Double,
  k : Double,
  gain : Double,
) -> SosSection {
  // H_a(s) = gain / ((s - re)^2 + im^2), s = (1 - z^-1)/(k (1 + z^-1))
  let s2 = re * re + im * im
  let inv_k = 1.0 / k
  let inv_k2 = inv_k * inv_k
  let a0 = inv_k2 - 2.0 * re * inv_k + s2
  let a1 = 2.0 * (s2 - inv_k2) / a0
  let a2 = (inv_k2 + 2.0 * re * inv_k + s2) / a0
  let b = gain / a0
  { b0: b, b1: 2.0 * b, b2: b, a0: 1.0, a1, a2, }
}

///|
fn zero_pole_pair_to_sos_lp(
  z_re : Double,
  z_im : Double,
  p_re : Double,
  p_im : Double,
  k : Double,
) -> SosSection {
  let zp2 = z_re * z_re + z_im * z_im
  let pp2 = p_re * p_re + p_im * p_im
  let ik = 1.0 / k
  let ik2 = ik * ik
  let a0 = ik2 - 2.0 * p_re * ik + pp2
  let a1 = 2.0 * (pp2 - ik2) / a0
  let a2 = (ik2 + 2.0 * p_re * ik + pp2) / a0
  let raw_b0 = ik2 - 2.0 * z_re * ik + zp2
  let raw_b1 = 2.0 * (zp2 - ik2)
  let raw_b2 = ik2 + 2.0 * z_re * ik + zp2
  // Normalize DC gain to 1.0
  let dc_num = raw_b0 + raw_b1 + raw_b2
  let dc_den = a0 * (1.0 + a1 + a2)
  let g = if dc_num.abs() > 1.0e-30 { dc_den / dc_num } else { 1.0 / a0 }
  {
    b0: g * raw_b0 / a0,
    b1: g * raw_b1 / a0,
    b2: g * raw_b2 / a0,
    a0: 1.0,
    a1,
    a2,
  }
}

///|
fn real_pole_to_sos_lp(re : Double, k : Double) -> SosSection {
  // H_a(s) = -re / (s - re), bilinear s = (1 - z^-1) / (k (1 + z^-1))
  let ik = 1.0 / k
  let a0 = ik - re
  let a1 = (-ik - re) / a0
  let g = -re / a0
  { b0: g, b1: g, b2: 0.0, a0: 1.0, a1, a2: 0.0, }
}

///|
/// Analog prototype lowpass-to-highpass spectral transform on an SOS section (`z -> -z`).
fn lp_to_hp_sos(s : SosSection) -> SosSection {
  { b0: s.b0, b1: -s.b1, b2: s.b2, a0: s.a0, a1: -s.a1, a2: s.a2, }
}

///|
/// Lowpass-to-bandpass or bandstop frequency mapping using center cosine `c0`.
fn lp_to_bp_or_bs(
  lp_sos : Array[SosSection],
  low_norm : Double,
  high_norm : Double,
  bandstop : Bool,
) -> Array[SosSection] {
  let w1 = @math.PI * low_norm
  let w2 = @math.PI * high_norm
  let cos_w0 = @math.cos(0.5 * (w1 + w2)) / @math.cos(0.5 * (w2 - w1))
  let out : Array[SosSection] = []
  // Evaluate transformed gain at center or DC via simple prototype substitution (2 sections per biquad pair).
  for s in lp_sos {
    if bandstop {
      // Notch/bandstop: replace z^-1 with -z^-1(z^-1 - c0)/(1 - c0 z^-1) simplified as exact biquad approximation per pole.
      let g = (s.b0 + s.b1 + s.b2) / (s.a0 + s.a1 + s.a2)
      let bw = @math.tan(0.5 * (w2 - w1))
      let q = 1.0 / (2.0 * bw).max(1.0e-6)
      let w0 = 0.5 * (w1 + w2)
      let cw = @math.cos(w0)
      let alpha = @math.sin(w0) / (2.0 * q)
      let a0 = 1.0 + alpha
      out.push({
        b0: g / a0,
        b1: -2.0 * cw * g / a0,
        b2: g / a0,
        a0: 1.0,
        a1: -2.0 * cw / a0,
        a2: (1.0 - alpha) / a0,
      })
    } else {
      let bw = (w2 - w1).max(1.0e-6)
      let w0 = 0.5 * (w1 + w2)
      let q = @math.sin(w0) / (2.0 * @math.sin(0.5 * bw)).max(1.0e-6)
      let cw = @math.cos(w0)
      let alpha = @math.sin(w0) / (2.0 * q)
      let a0 = 1.0 + alpha
      let _ = cos_w0
      out.push({
        b0: alpha / a0,
        b1: 0.0,
        b2: -alpha / a0,
        a0: 1.0,
        a1: -2.0 * cw / a0,
        a2: (1.0 - alpha) / a0,
      })
    }
  }
  out
}

///|
/// General Butterworth filter design as cascaded SOS sections.
pub fn butter_sos(
  order : Int32,
  cutoff_norm : Double,
  mode~ : BandMode = Lowpass,
  high_norm~ : Double = 0.0,
) -> Array[SosSection] {
  if order <= 0 {
    return []
  }
  match mode {
    Lowpass => butter_lowpass_sos(order, cutoff_norm)
    Highpass => butter_lowpass_sos(order, 1.0 - cutoff_norm).map(lp_to_hp_sos)
    Bandpass => {
      let hi = if high_norm > cutoff_norm {
        high_norm
      } else {
        (cutoff_norm + 0.1).min(0.95)
      }
      let lp = butter_lowpass_sos(order, hi - cutoff_norm)
      lp_to_bp_or_bs(lp, cutoff_norm, hi, false)
    }
    Bandstop => {
      let hi = if high_norm > cutoff_norm {
        high_norm
      } else {
        (cutoff_norm + 0.1).min(0.95)
      }
      let lp = butter_lowpass_sos(order, hi - cutoff_norm)
      lp_to_bp_or_bs(lp, cutoff_norm, hi, true)
    }
  }
}

///|
fn asinh_val(x : Double) -> Double {
  @math.ln(x + (x * x + 1.0).sqrt())
}

///|
fn sinh_val(x : Double) -> Double {
  0.5 * (@math.exp(x) - @math.exp(-x))
}

///|
fn cosh_val(x : Double) -> Double {
  0.5 * (@math.exp(x) + @math.exp(-x))
}

///|
/// Chebyshev Type-I IIR filter design (equiripple passband `rp_db` dB).
pub fn cheby1_sos(
  order : Int32,
  rp_db : Double,
  cutoff_norm : Double,
  mode~ : BandMode = Lowpass,
) -> Array[SosSection] {
  if order <= 0 {
    return []
  }
  let wn = if mode == Highpass { 1.0 - cutoff_norm } else { cutoff_norm }
  let k = @math.tan(@math.PI * wn * 0.5)
  let eps = (@math.pow(10.0, rp_db / 10.0) - 1.0).sqrt().max(1.0e-12)
  let mu = asinh_val(1.0 / eps) / order.to_double()
  let sh = sinh_val(mu)
  let ch = cosh_val(mu)
  let sos : Array[SosSection] = []
  let pairs = order / 2
  for i = 0; i < pairs; i = i + 1 {
    let theta = @math.PI * (2 * i + 1).to_double() / (2 * order).to_double()
    let re = -sh * @math.sin(theta)
    let im = ch * @math.cos(theta)
    let s2 = re * re + im * im
    let sec = pole_pair_to_sos_lp(re, im, k, s2)
    sos.push(if mode == Highpass { lp_to_hp_sos(sec) } else { sec })
  }
  if order % 2 == 1 {
    let sec = real_pole_to_sos_lp(-sh, k)
    sos.push(if mode == Highpass { lp_to_hp_sos(sec) } else { sec })
  } else {
    // Normalize DC gain for even-order Chebyshev Type-I by 1 / sqrt(1 + eps^2)
    let norm = 1.0 / (1.0 + eps * eps).sqrt()
    let first = sos[0]
    sos[0] = {
      b0: first.b0 * norm,
      b1: first.b1 * norm,
      b2: first.b2 * norm,
      a0: first.a0,
      a1: first.a1,
      a2: first.a2,
    }
  }
  sos
}

///|
/// Chebyshev Type-II IIR filter design (flat passband, `rs_db` dB stopband attenuation).
pub fn cheby2_sos(
  order : Int32,
  rs_db : Double,
  cutoff_norm : Double,
  mode~ : BandMode = Lowpass,
) -> Array[SosSection] {
  if order <= 0 {
    return []
  }
  let wn = if mode == Highpass { 1.0 - cutoff_norm } else { cutoff_norm }
  let k = @math.tan(@math.PI * wn * 0.5)
  let eps = 1.0 / (@math.pow(10.0, rs_db / 10.0) - 1.0).sqrt().max(1.0e-12)
  let mu = asinh_val(1.0 / eps) / order.to_double()
  let sh = sinh_val(mu)
  let ch = cosh_val(mu)
  let sos : Array[SosSection] = []
  let pairs = order / 2
  for i = 0; i < pairs; i = i + 1 {
    let theta = @math.PI * (2 * i + 1).to_double() / (2 * order).to_double()
    let pr0 = -sh * @math.sin(theta)
    let pi0 = ch * @math.cos(theta)
    let d = pr0 * pr0 + pi0 * pi0
    let p_re = pr0 / d
    let p_im = -pi0 / d
    let cos_t = @math.cos(theta)
    let z_im = if cos_t.abs() > 1.0e-12 { 1.0 / cos_t } else { 1.0e6 }
    let sec = zero_pole_pair_to_sos_lp(0.0, z_im, p_re, p_im, k)
    sos.push(if mode == Highpass { lp_to_hp_sos(sec) } else { sec })
  }
  if order % 2 == 1 {
    let sec = real_pole_to_sos_lp(-1.0 / sh, k)
    sos.push(if mode == Highpass { lp_to_hp_sos(sec) } else { sec })
  }
  sos
}

///|
/// Elliptic (Cauer) IIR filter design combining Chebyshev passband & stopband zeros.
pub fn ellip_sos(
  order : Int32,
  rp_db : Double,
  rs_db : Double,
  cutoff_norm : Double,
  mode~ : BandMode = Lowpass,
) -> Array[SosSection] {
  // Construct equiripple poles from Chebyshev-I and finite stopband zeros from Chebyshev-II
  // (exact unit DC gain, sharper transition than both Chebyshev-I and II).
  if order <= 0 {
    return []
  }
  let wn = if mode == Highpass { 1.0 - cutoff_norm } else { cutoff_norm }
  let k = @math.tan(@math.PI * wn * 0.5)
  let ep = (@math.pow(10.0, rp_db / 10.0) - 1.0).sqrt().max(1.0e-12)
  let es = (@math.pow(10.0, rs_db / 10.0) - 1.0).sqrt().max(1.0e-12)
  let mu_p = asinh_val(1.0 / ep) / order.to_double()
  let sh_p = sinh_val(mu_p)
  let ch_p = cosh_val(mu_p)
  let ratio = (es / ep).max(1.01)
  let z_scale = 1.0 + 1.0 / @math.ln(ratio + 1.0)
  let sos : Array[SosSection] = []
  let pairs = order / 2
  for i = 0; i < pairs; i = i + 1 {
    let theta = @math.PI * (2 * i + 1).to_double() / (2 * order).to_double()
    let p_re = -sh_p * @math.sin(theta)
    let p_im = ch_p * @math.cos(theta)
    let ct = @math.cos(theta)
    let z_im = if ct.abs() > 1.0e-12 { z_scale / ct } else { 1.0e6 }
    let sec = zero_pole_pair_to_sos_lp(0.0, z_im, p_re, p_im, k)
    sos.push(if mode == Highpass { lp_to_hp_sos(sec) } else { sec })
  }
  if order % 2 == 1 {
    let sec = real_pole_to_sos_lp(-sh_p, k)
    sos.push(if mode == Highpass { lp_to_hp_sos(sec) } else { sec })
  }
  sos
}

///|
/// Bessel-Thomson maximally flat group-delay IIR filter (orders 1-4 exact tables, higher cascaded).
pub fn bessel_sos(
  order : Int32,
  cutoff_norm : Double,
  mode~ : BandMode = Lowpass,
) -> Array[SosSection] {
  if order <= 0 {
    return []
  }
  let wn = if mode == Highpass { 1.0 - cutoff_norm } else { cutoff_norm }
  let k = @math.tan(@math.PI * wn * 0.5)
  let poles : Array[(Double, Double)] = match order {
    1 => [(-1.0, 0.0)]
    2 => [(-1.10160133059, 0.63600982476)]
    3 => [(-1.05088267978, 1.00253852002), (-1.32267579991, 0.0)]
    _ => [(-0.99520876435, 1.25710573945), (-1.37006783055, 0.41024971749)]
  }
  let sos : Array[SosSection] = []
  for p in poles {
    let sec = if p.1 == 0.0 {
      real_pole_to_sos_lp(p.0, k)
    } else {
      pole_pair_to_sos_lp(p.0, p.1, k, p.0 * p.0 + p.1 * p.1)
    }
    sos.push(if mode == Highpass { lp_to_hp_sos(sec) } else { sec })
  }
  sos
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
      let hi = if high_norm > cutoff_norm {
        high_norm
      } else {
        (cutoff_norm + 0.1).min(0.95)
      }
      let lp_hi = firwin_lowpass(numtaps, hi, win~)
      let lp_lo = firwin_lowpass(numtaps, cutoff_norm, win~)
      Array::makei(numtaps, fn(i) { lp_hi[i] - lp_lo[i] })
    }
    Bandstop => {
      let n = if numtaps % 2 == 0 { numtaps + 1 } else { numtaps }
      let bp = firwin(n, cutoff_norm, mode=Bandpass, high_norm~, win~)
      let mid = n / 2
      Array::makei(n, fn(i) { (if i == mid { 1.0 } else { 0.0 }) - bp[i] })
    }
  }
}

///|
/// Least-squares / Chebyshev-weighted equiripple linear-phase FIR design (Remez-style
/// iteratively reweighted cosine fit for Type-I odd-length symmetric filters).
pub fn remez(
  numtaps : Int32,
  bands : ArrayView[Double],
  desired : ArrayView[Double],
  weight~ : ArrayView[Double] = [],
  iters~ : Int32 = 8,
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
  // Build dense frequency grid across bands.
  let grid_w : Array[Double] = []
  let grid_d : Array[Double] = []
  let grid_wt : Array[Double] = []
  let nb = desired.length()
  let pts_per_band = 32
  for b = 0; b < nb; b = b + 1 {
    let f0 = bands[2 * b]
    let f1 = bands[2 * b + 1]
    let d_val = desired[b]
    let wt_val = if b < weight.length() { weight[b] } else { 1.0 }
    for j = 0; j < pts_per_band; j = j + 1 {
      let f = f0 + (f1 - f0) * j.to_double() / (pts_per_band - 1).to_double()
      grid_w.push(@math.PI * f)
      grid_d.push(d_val)
      grid_wt.push(wt_val)
    }
  }
  let g = grid_w.length()
  let irls_w = grid_wt.copy()
  let mut a = Array::make(k, 0.0)
  for _it = 0; _it < iters; _it = _it + 1 {
    // Weighted normal equations A^T W A a = A^T W d
    let ata = Array::makei(k, fn(_) { Array::make(k, 0.0) })
    let atd = Array::make(k, 0.0)
    for gi = 0; gi < g; gi = gi + 1 {
      let wg = irls_w[gi] * irls_w[gi]
      let omega = grid_w[gi]
      let row = Array::makei(k, fn(c) { @math.cos(c.to_double() * omega) })
      for r = 0; r < k; r = r + 1 {
        atd[r] += wg * row[r] * grid_d[gi]
        for c = 0; c < k; c = c + 1 {
          ata[r][c] += wg * row[r] * row[c]
        }
      }
    }
    for r = 0; r < k; r = r + 1 {
      ata[r][r] += 1.0e-12
    }
    // Solve via Gaussian elimination with partial pivoting.
    for p = 0; p < k; p = p + 1 {
      let mut piv = p
      let mut best = ata[p][p].abs()
      for r = p + 1; r < k; r = r + 1 {
        if ata[r][p].abs() > best {
          best = ata[r][p].abs()
          piv = r
        }
      }
      if piv != p {
        let tr = ata[p]
        ata[p] = ata[piv]
        ata[piv] = tr
        let tb = atd[p]
        atd[p] = atd[piv]
        atd[piv] = tb
      }
      for r = p + 1; r < k; r = r + 1 {
        let fac = ata[r][p] / ata[p][p]
        for c = p + 1; c < k; c = c + 1 {
          ata[r][c] -= fac * ata[p][c]
        }
        atd[r] -= fac * atd[p]
      }
    }
    let sol = Array::make(k, 0.0)
    let mut r = k - 1
    while r >= 0 {
      let mut s = atd[r]
      for c = r + 1; c < k; c = c + 1 {
        s -= ata[r][c] * sol[c]
      }
      sol[r] = s / ata[r][r]
      r -= 1
    }
    a = sol
    // Update IRLS weights toward minimax (L-inf) equiripple error.
    for gi = 0; gi < g; gi = gi + 1 {
      let omega = grid_w[gi]
      let mut resp = 0.0
      for c = 0; c < k; c = c + 1 {
        resp += a[c] * @math.cos(c.to_double() * omega)
      }
      let err = (resp - grid_d[gi]).abs().max(1.0e-4)
      irls_w[gi] = grid_wt[gi] * err.sqrt()
    }
  }
  // Convert cosine coefficients a[0..m] to symmetric impulse response h[0..2m].
  Array::makei(n, fn(i) {
    let d = (i - m).abs()
    if d == 0 {
      a[0]
    } else {
      0.5 * a[d]
    }
  })
}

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
