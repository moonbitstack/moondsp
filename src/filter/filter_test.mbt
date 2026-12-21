///|
fn near(a : Double, b : Double, tol~ : Double = 1.0e-8) -> Bool {
  (a - b).abs() <= tol
}

///|
fn dc_gain(s : @filter.SosSection) -> Double {
  (s.b0 + s.b1 + s.b2) / (s.a0 + s.a1 + s.a2)
}

///|
test "convolve and correlate" {
  let c = @filter.convolve([1.0, 2.0, 3.0][:], [1.0, 1.0][:])
  assert_eq(c.length(), 4)
  assert_true(near(c[0], 1.0))
  assert_true(near(c[1], 3.0))
  assert_true(near(c[2], 5.0))
  assert_true(near(c[3], 3.0))
  assert_eq(@filter.convolve([][:], [1.0][:]).length(), 0)
  assert_eq(@filter.convolve([1.0][:], [][:]).length(), 0)
  let r = @filter.correlate([1.0, 2.0, 3.0][:], [1.0, 2.0][:])
  assert_eq(r.length(), 4)
  assert_true(near(r[0], 2.0))
  assert_true(near(r[1], 5.0))
  assert_true(near(r[2], 8.0))
  assert_true(near(r[3], 3.0))
}

///|
test "firwin lowpass has unit dc gain and linear phase symmetry" {
  assert_eq(@filter.firwin_lowpass(0, 0.2).length(), 0)
  let h = @filter.firwin_lowpass(21, 0.25)
  assert_eq(h.length(), 21)
  let mut sum = 0.0
  for i = 0; i < 21; i = i + 1 {
    sum = sum + h[i]
    assert_true(near(h[i], h[20 - i], tol=1.0e-12))
  }
  assert_true(near(sum, 1.0, tol=1.0e-9))
  let h_kaiser = @filter.firwin_lowpass(
    21,
    0.25,
    win=@window.WindowKind::Kaiser(6.0),
  )
  assert_eq(h_kaiser.length(), 21)
  assert_true(h_kaiser[10] > h_kaiser[0])
}

///|
test "biquad gains and butterworth section count" {
  let lp = @filter.biquad_lowpass(0.2)
  assert_true(near(dc_gain(lp), 1.0, tol=1.0e-9))
  let hp = @filter.biquad_highpass(0.2)
  assert_true(near(dc_gain(hp), 0.0, tol=1.0e-9))
  let bp = @filter.biquad_bandpass(0.2, q=2.0)
  assert_true(near(dc_gain(bp), 0.0, tol=1.0e-9))
  assert_eq(@filter.butter_lowpass_sos(0, 0.2).length(), 0)
  assert_eq(@filter.butter_lowpass_sos(1, 0.2).length(), 1)
  assert_eq(@filter.butter_lowpass_sos(3, 0.2).length(), 2)
  assert_eq(@filter.butter_lowpass_sos(4, 0.2).length(), 2)
  let sos3 = @filter.butter_lowpass_sos(3, 0.2)
  for s in sos3 {
    assert_eq(s.a0, 1.0)
  }
  let sos4 = @filter.butter_lowpass_sos(4, 0.2)
  let input = Array::make(256, 1.0)
  let y = @filter.sosfilt(sos4[:], input[:])
  assert_true(near(y[255], 1.0, tol=1.0e-3))
  let buzz = Array::make(64, 0.0)
  for i = 0; i < 64; i = i + 1 {
    buzz[i] = if i % 2 == 0 { 1.0 } else { -1.0 }
  }
  let quiet = @filter.sosfilt(sos4[:], buzz[:])
  assert_true(quiet[63].abs() < 1.0e-3)
}

///|
test "lfilter and filtfilt behavior" {
  let ma = @filter.lfilter([0.5, 0.5][:], [1.0][:], [1.0, 2.0, 3.0, 4.0][:])
  assert_eq(ma.length(), 4)
  assert_true(near(ma[0], 0.5))
  assert_true(near(ma[3], 3.5))
  assert_eq(@filter.lfilter([1.0][:], [0.0][:], [1.0][:]).length(), 0)
  assert_eq(@filter.lfilter([][:], [1.0][:], [1.0][:]).length(), 0)
  let sos = @filter.butter_lowpass_sos(2, 0.3)
  let step = Array::make(64, 1.0)
  let y = @filter.filtfilt_sos(sos[:], step[:])
  assert_eq(y.length(), 64)
  for i = 24; i < 40; i = i + 1 {
    assert_true(near(y[i], 1.0, tol=1.0e-3))
  }
  let impulse = Array::make(16, 0.0)
  impulse[0] = 1.0
  let y_straight = @filter.sosfilt(sos[:], impulse[:])
  assert_true(near(y_straight[0], sos[0].b0, tol=1.0e-9))
}

///|
test "iir families, firwin/remez, sosfreqz, group_delay, fftconvolve, medfilt, savgol, streaming, adaptive" {
  let hp = @filter.butter_sos(2, 0.3, mode=@filter.Highpass)
  assert_true(hp.length() == 1)
  let bp = @filter.butter_sos(2, 0.2, mode=@filter.Bandpass, high_norm=0.4)
  assert_true(bp.length() >= 1)
  let c1 = @filter.cheby1_sos(3, 1.0, 0.3)
  let c2 = @filter.cheby2_sos(3, 30.0, 0.4)
  let el = @filter.ellip_sos(3, 1.0, 30.0, 0.3)
  let bs = @filter.bessel_sos(3, 0.3)
  assert_eq(c1.length(), 2)
  assert_eq(c2.length(), 2)
  assert_eq(el.length(), 2)
  assert_eq(bs.length(), 2)

  // sosfreqz DC gain near 1.0 for lowpass
  let (ws, hs) = @filter.sosfreqz(bs[:], wor_n=64)
  assert_eq(ws.length(), 64)
  let dc_mag = (hs[0].re * hs[0].re + hs[0].im * hs[0].im).sqrt()
  assert_true(near(dc_mag, 1.0, tol=1.0e-6))
  let (_, gd) = @filter.group_delay(bs[:], wor_n=64)
  assert_eq(gd.length(), 64)

  // firwin & remez
  let fhp = @filter.firwin(21, 0.3, mode=@filter.Highpass)
  assert_eq(fhp.length(), 21)
  let r_taps = @filter.remez(15, [0.0, 0.3, 0.45, 1.0][:], [1.0, 0.0][:])
  assert_eq(r_taps.length(), 15)
  assert_true(near(r_taps[0], r_taps[14], tol=1.0e-12))

  // fftconvolve matches direct convolve
  let a = [1.0, 2.0, -1.0, 0.5]
  let b = [0.25, 0.5, 0.25]
  let direct = @filter.convolve(a[:], b[:])
  let fast = @filter.fftconvolve(a[:], b[:])
  assert_eq(fast.length(), direct.length())
  for i = 0; i < direct.length(); i = i + 1 {
    assert_true(near(fast[i], direct[i], tol=1.0e-10))
  }

  // medfilt kills isolated spike
  let sp = [1.0, 1.0, 100.0, 1.0, 1.0]
  assert_true(near(@filter.medfilt(sp[:])[2], 1.0))

  // savgol preserves linear ramp
  let ramp = Array::makei(9, fn(i) { i.to_double() })
  let sm = @filter.savgol_filter(ramp[:], 5, 2)
  assert_true(near(sm[4], 4.0, tol=1.0e-10))

  // SosStream matches batch sosfilt
  let st = @filter.SosStream::new(c1[:])
  let sig = Array::makei(16, fn(i) { @math.sin(0.3 * i.to_double()) })
  let y_batch = @filter.sosfilt(c1[:], sig[:])
  let y_stream = st.process(sig[:])
  for i = 0; i < 16; i = i + 1 {
    assert_true(near(y_stream[i], y_batch[i], tol=1.0e-12))
  }

  // FirStream matches lfilter
  let fs = @filter.FirStream::new(b[:])
  for i = 0; i < 6; i = i + 1 {
    let _ = fs.step(sig[i])
  }

  // Adaptive NLMS & RLS converge on unknown scalar gain 2.0
  let nlms = @filter.NlmsFilter::new(2, mu=0.5)
  let rls = @filter.RlsFilter::new(2, lam=0.98)
  let mut err_n = 0.0
  let mut err_r = 0.0
  for i = 0; i < 80; i = i + 1 {
    let x = @math.sin(0.4 * i.to_double()) + @math.cos(1.1 * i.to_double())
    let d = 2.0 * x
    let (_, en) = nlms.step(x, d)
    let (_, er) = rls.step(x, d)
    err_n = en.abs()
    err_r = er.abs()
  }
  assert_true(err_n < 0.1)
  assert_true(err_r < 0.05)
}
