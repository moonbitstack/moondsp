// IIR filter design in ZPK -> SOS canonical form (Butterworth, Chebyshev I/II,
// Elliptic, and Bessel-Thomson).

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
  let ik = 1.0 / k
  let a0 = ik - re
  let a1 = (-ik - re) / a0
  let g = -re / a0
  { b0: g, b1: g, b2: 0.0, a0: 1.0, a1, a2: 0.0, }
}

///|
fn lp_to_hp_sos(s : SosSection) -> SosSection {
  { b0: s.b0, b1: -s.b1, b2: s.b2, a0: s.a0, a1: -s.a1, a2: s.a2, }
}

///|
fn lp_to_bp_or_bs(
  lp_sos : Array[SosSection],
  low_norm : Double,
  high_norm : Double,
  bandstop : Bool,
) -> Array[SosSection] {
  let w1 = @math.PI * low_norm
  let w2 = @math.PI * high_norm
  let out : Array[SosSection] = []
  for s in lp_sos {
    if bandstop {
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
/// Butterworth low-pass filter of `order` as cascaded second-order sections.
pub fn butter_lowpass_sos(
  order : Int32,
  cutoff_norm : Double,
) -> Array[SosSection] {
  if order <= 0 {
    return []
  }
  let k = @math.tan(@math.PI * cutoff_norm * 0.5)
  let k2 = k * k
  let sos : Array[SosSection] = []
  let pairs = order / 2
  for i = 0; i < pairs; i = i + 1 {
    let angle = @math.PI * (2 * i + 1).to_double() / (2 * order).to_double() +
      @math.PI * 0.5
    let cos_p = @math.cos(angle)
    let a0 = 1.0 - 2.0 * cos_p * k + k2
    let a1 = 2.0 * (k2 - 1.0) / a0
    let a2 = (1.0 + 2.0 * cos_p * k + k2) / a0
    let gain = k2 / a0
    sos.push({ b0: gain, b1: 2.0 * gain, b2: gain, a0: 1.0, a1, a2, })
  }
  if order % 2 == 1 {
    let a0 = 1.0 + k
    let gain = k / a0
    sos.push({
      b0: gain,
      b1: gain,
      b2: 0.0,
      a0: 1.0,
      a1: (k - 1.0) / a0,
      a2: 0.0,
    })
  }
  sos
}

///|
/// General Butterworth filter design as cascaded SOS sections.
pub fn butter_sos(
  order : Int32,
  cutoff_norm : Double,
  mode~ : BandMode = Lowpass,
  high_norm~ : Double = 0.0,
) -> Array[SosSection] {
  if order <= 0 || !(cutoff_norm > 0.0 && cutoff_norm < 1.0) {
    return []
  }
  match mode {
    Lowpass => butter_lowpass_sos(order, cutoff_norm)
    Highpass => butter_lowpass_sos(order, 1.0 - cutoff_norm).map(lp_to_hp_sos)
    Bandpass => {
      if !(high_norm > cutoff_norm && high_norm < 1.0) {
        return []
      }
      let lp = butter_lowpass_sos(order, high_norm - cutoff_norm)
      lp_to_bp_or_bs(lp, cutoff_norm, high_norm, false)
    }
    Bandstop => {
      if !(high_norm > cutoff_norm && high_norm < 1.0) {
        return []
      }
      let lp = butter_lowpass_sos(order, high_norm - cutoff_norm)
      lp_to_bp_or_bs(lp, cutoff_norm, high_norm, true)
    }
  }
}

///|
/// Strict Butterworth SOS design raising `@spec.Refused` on invalid parameters.
#callsite(autofill(loc))
pub fn butter_sos_checked(
  order : Int32,
  cutoff_norm : Double,
  mode~ : BandMode = Lowpass,
  high_norm~ : Double = 0.0,
  loc~ : SourceLoc,
) -> Array[SosSection] raise @spec.Refused {
  @spec.require_order(order, loc~)
  match mode {
    Lowpass | Highpass => @spec.require_cutoff(cutoff_norm, loc~)
    Bandpass | Bandstop => @spec.require_band(cutoff_norm, high_norm, loc~)
  }
  let sos = butter_sos(order, cutoff_norm, mode~, high_norm~)
  check_sos_stable(sos[:], loc~)
  sos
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
/// Bessel-Thomson maximally flat group-delay IIR filter.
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
