// Audio EQ Cookbook second-order biquad filter designs.

///|
/// Second-order low-pass biquad designed with the Audio EQ Cookbook formulas.
pub fn biquad_lowpass(
  cutoff_norm : Double,
  q~ : Double = 0.7071067811865476,
) -> SosSection {
  let w0 = @math.PI * cutoff_norm
  let cos_w0 = @math.cos(w0)
  let alpha = @math.sin(w0) / (2.0 * q)
  let a0 = 1.0 + alpha
  let b1 = (1.0 - cos_w0) / a0
  let b0 = b1 * 0.5
  { b0, b1, b2: b0, a0: 1.0, a1: -2.0 * cos_w0 / a0, a2: (1.0 - alpha) / a0, }
}

///|
/// Second-order high-pass biquad designed with the Audio EQ Cookbook formulas.
pub fn biquad_highpass(
  cutoff_norm : Double,
  q~ : Double = 0.7071067811865476,
) -> SosSection {
  let w0 = @math.PI * cutoff_norm
  let cos_w0 = @math.cos(w0)
  let alpha = @math.sin(w0) / (2.0 * q)
  let a0 = 1.0 + alpha
  let b0 = (1.0 + cos_w0) * 0.5 / a0
  {
    b0,
    b1: -(1.0 + cos_w0) / a0,
    b2: b0,
    a0: 1.0,
    a1: -2.0 * cos_w0 / a0,
    a2: (1.0 - alpha) / a0,
  }
}

///|
/// Second-order band-pass biquad with centre `cutoff_norm` and quality factor `q`.
pub fn biquad_bandpass(cutoff_norm : Double, q~ : Double = 1.0) -> SosSection {
  let w0 = @math.PI * cutoff_norm
  let cos_w0 = @math.cos(w0)
  let alpha = @math.sin(w0) / (2.0 * q)
  let a0 = 1.0 + alpha
  {
    b0: alpha / a0,
    b1: 0.0,
    b2: -alpha / a0,
    a0: 1.0,
    a1: -2.0 * cos_w0 / a0,
    a2: (1.0 - alpha) / a0,
  }
}

///|
/// Second-order band-stop (notch) biquad from the Audio EQ Cookbook.
pub fn biquad_notch(cutoff_norm : Double, q~ : Double = 1.0) -> SosSection {
  let w0 = @math.PI * cutoff_norm
  let cos_w0 = @math.cos(w0)
  let alpha = @math.sin(w0) / (2.0 * q)
  let a0 = 1.0 + alpha
  {
    b0: 1.0 / a0,
    b1: -2.0 * cos_w0 / a0,
    b2: 1.0 / a0,
    a0: 1.0,
    a1: -2.0 * cos_w0 / a0,
    a2: (1.0 - alpha) / a0,
  }
}

///|
/// Second-order peaking EQ biquad with boost/cut `gain_db` dB.
pub fn biquad_peaking(
  cutoff_norm : Double,
  gain_db : Double,
  q~ : Double = 1.0,
) -> SosSection {
  let a = @math.pow(10.0, gain_db / 40.0)
  let w0 = @math.PI * cutoff_norm
  let cos_w0 = @math.cos(w0)
  let alpha = @math.sin(w0) / (2.0 * q)
  let a0 = 1.0 + alpha / a
  {
    b0: (1.0 + alpha * a) / a0,
    b1: -2.0 * cos_w0 / a0,
    b2: (1.0 - alpha * a) / a0,
    a0: 1.0,
    a1: -2.0 * cos_w0 / a0,
    a2: (1.0 - alpha / a) / a0,
  }
}

///|
/// Second-order low-shelf EQ biquad with gain `gain_db` dB and slope/Q factor `q`.
pub fn biquad_lowshelf(
  cutoff_norm : Double,
  gain_db : Double,
  q~ : Double = 0.7071067811865476,
) -> SosSection {
  let a = @math.pow(10.0, gain_db / 40.0)
  let w0 = @math.PI * cutoff_norm
  let cos_w0 = @math.cos(w0)
  let alpha = @math.sin(w0) / (2.0 * q)
  let two_sqrt_a_alpha = 2.0 * a.sqrt() * alpha
  let a0 = a + 1.0 + (a - 1.0) * cos_w0 + two_sqrt_a_alpha
  {
    b0: a * (a + 1.0 - (a - 1.0) * cos_w0 + two_sqrt_a_alpha) / a0,
    b1: 2.0 * a * (a - 1.0 - (a + 1.0) * cos_w0) / a0,
    b2: a * (a + 1.0 - (a - 1.0) * cos_w0 - two_sqrt_a_alpha) / a0,
    a0: 1.0,
    a1: -2.0 * (a - 1.0 + (a + 1.0) * cos_w0) / a0,
    a2: (a + 1.0 + (a - 1.0) * cos_w0 - two_sqrt_a_alpha) / a0,
  }
}

///|
/// Second-order high-shelf EQ biquad with gain `gain_db` dB and slope/Q factor `q`.
pub fn biquad_highshelf(
  cutoff_norm : Double,
  gain_db : Double,
  q~ : Double = 0.7071067811865476,
) -> SosSection {
  let a = @math.pow(10.0, gain_db / 40.0)
  let w0 = @math.PI * cutoff_norm
  let cos_w0 = @math.cos(w0)
  let alpha = @math.sin(w0) / (2.0 * q)
  let two_sqrt_a_alpha = 2.0 * a.sqrt() * alpha
  let a0 = a + 1.0 - (a - 1.0) * cos_w0 + two_sqrt_a_alpha
  {
    b0: a * (a + 1.0 + (a - 1.0) * cos_w0 + two_sqrt_a_alpha) / a0,
    b1: -2.0 * a * (a - 1.0 + (a + 1.0) * cos_w0) / a0,
    b2: a * (a + 1.0 + (a - 1.0) * cos_w0 - two_sqrt_a_alpha) / a0,
    a0: 1.0,
    a1: 2.0 * (a - 1.0 - (a + 1.0) * cos_w0) / a0,
    a2: (a + 1.0 - (a - 1.0) * cos_w0 - two_sqrt_a_alpha) / a0,
  }
}

///|
/// Second-order all-pass phase-shifting biquad.
pub fn biquad_allpass(
  cutoff_norm : Double,
  q~ : Double = 0.7071067811865476,
) -> SosSection {
  let w0 = @math.PI * cutoff_norm
  let cos_w0 = @math.cos(w0)
  let alpha = @math.sin(w0) / (2.0 * q)
  let a0 = 1.0 + alpha
  {
    b0: (1.0 - alpha) / a0,
    b1: -2.0 * cos_w0 / a0,
    b2: 1.0,
    a0: 1.0,
    a1: -2.0 * cos_w0 / a0,
    a2: (1.0 - alpha) / a0,
  }
}
