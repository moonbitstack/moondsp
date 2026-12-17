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
