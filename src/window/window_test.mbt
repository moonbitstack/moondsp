///|
fn near(a : Double, b : Double, tol~ : Double = 1.0e-9) -> Bool {
  (a - b).abs() <= tol
}

///|
test "window edge sizes and symmetry" {
  assert_eq(@window.generate(@window.WindowKind::Hann, 0).length(), 0)
  assert_eq(@window.generate(@window.WindowKind::Hann, -4).length(), 0)
  assert_eq(@window.generate(@window.WindowKind::Hann, 1), [1.0])
  let sym = @window.generate(@window.WindowKind::Hann, 9)
  assert_true(near(sym[0], 0.0))
  for i = 0; i < 9; i = i + 1 {
    assert_true(near(sym[i], sym[8 - i]))
  }
  let per = @window.generate(@window.WindowKind::Hann, 8, periodic=true)
  assert_true(near(per[0], 0.0))
  assert_true(near(per[1], 0.1464466094067262, tol=1.0e-9))
}

///|
test "window families match closed forms" {
  let hamming = @window.generate(@window.WindowKind::Hamming, 9)
  assert_eq(hamming.length(), 9)
  assert_true(near(hamming[0], 0.08))
  assert_true(near(hamming[4], 1.0))
  let blackman = @window.generate(@window.WindowKind::Blackman, 9)
  assert_true(near(blackman[0], 0.0, tol=1.0e-12))
  assert_true(near(blackman[4], 1.0, tol=1.0e-12))
  let bh = @window.generate(@window.WindowKind::BlackmanHarris, 9)
  assert_true(near(bh[4], 1.0, tol=1.0e-12))
  assert_true(bh[0] > 0.0 && bh[0] < 0.001)
  let kaiser = @window.generate(@window.WindowKind::Kaiser(5.0), 9)
  assert_true(near(kaiser[4], 1.0))
  assert_true(kaiser[0] > 0.0 && kaiser[0] < kaiser[4])
  for i = 0; i < 9; i = i + 1 {
    assert_true(near(kaiser[i], kaiser[8 - i], tol=1.0e-12))
  }
}

///|
test "tukey and custom windows" {
  let flat = @window.generate(@window.WindowKind::Tukey(0.0), 7)
  assert_eq(flat.length(), 7)
  for v in flat {
    assert_eq(v, 1.0)
  }
  let full_tukey = @window.generate(@window.WindowKind::Tukey(1.5), 9)
  let hann = @window.generate(@window.WindowKind::Hann, 9)
  for i = 0; i < 9; i = i + 1 {
    assert_true(near(full_tukey[i], hann[i]))
  }
  let tapered = @window.generate(@window.WindowKind::Tukey(0.5), 9)
  assert_true(near(tapered[0], 0.0))
  assert_true(near(tapered[4], 1.0))
  let ramp = @window.generate(
    @window.WindowKind::Custom(fn(i, _n) { i.to_double() }),
    4,
  )
  assert_eq(ramp.length(), 4)
  assert_true(near(ramp[0], 0.0))
  assert_true(near(ramp[3], 3.0))
}

///|
test "flattop, bartlett, gaussian, dpss, check_cola, and check_nola" {
  let ft = @window.generate(@window.WindowKind::FlatTop, 17)
  assert_true(near(ft[8], 1.0, tol=1.0e-5))
  let ba = @window.generate(@window.WindowKind::Bartlett, 9)
  assert_true(near(ba[0], 0.0) && near(ba[4], 1.0) && near(ba[8], 0.0))
  let ga = @window.generate(@window.WindowKind::Gaussian(2.0), 9)
  assert_true(near(ga[4], 1.0) && ga[0] < ga[2] && ga[2] < ga[4])
  let tapers = @window.dpss(16, 2.5, kmax=2)
  assert_eq(tapers.length(), 2)
  assert_eq(tapers[0].length(), 16)
  // Unit-norm check
  let mut norm0 = 0.0
  for v in tapers[0] {
    norm0 += v * v
  }
  assert_true(near(norm0, 1.0, tol=1.0e-9))
  let hann_per = @window.generate(@window.WindowKind::Hann, 16, periodic=true)
  assert_true(@window.check_cola(hann_per[:], 8))
  assert_true(@window.check_nola(hann_per[:], 8))
}
