///|
fn near(a : Double, b : Double, tol~ : Double = 1.0e-9) -> Bool {
  (a - b).abs() <= tol
}

///|
test "facade forwards windows and filter design" {
  let hann = @moondsp.hann(16, periodic=true)
  let raw_hann = @window.generate(@window.WindowKind::Hann, 16, periodic=true)
  assert_eq(hann.length(), raw_hann.length())
  for i = 0; i < 16; i = i + 1 {
    assert_true(near(hann[i], raw_hann[i], tol=1.0e-12))
  }
  let hamming = @moondsp.hamming(16)
  assert_true(hamming[0] > 0.0)
  let kaiser = @moondsp.kaiser(16, 4.0)
  assert_true(kaiser.length() == 16 && kaiser[8] > kaiser[0])
  let sos = @moondsp.butter_lowpass_sos(4, 0.2)
  let direct = @filter.butter_lowpass_sos(4, 0.2)
  assert_eq(sos.length(), direct.length())
  assert_true(near(sos[0].b0, direct[0].b0, tol=1.0e-12))
  assert_true(near(sos[0].a1, direct[0].a1, tol=1.0e-12))
  let x = Array::make(64, 1.0)
  let y = @moondsp.sosfilt(sos[:], x[:])
  let y_direct = @filter.sosfilt(sos[:], x[:])
  for i = 0; i < 64; i = i + 1 {
    assert_true(near(y[i], y_direct[i], tol=1.0e-12))
  }
  let y_ff = @moondsp.filtfilt_sos(sos[:], x[:])
  assert_eq(y_ff.length(), 64)
  assert_true(near(y_ff[32], 1.0, tol=1.0e-3))
}

///|
test "facade stft/istft/mfcc complete a processing chain" {
  let pi2 = 2.0 * @math.PI
  let x : Array[Double] = []
  for i = 0; i < 512; i = i + 1 {
    let t = i.to_double()
    x.push(
      @math.sin(pi2 * 440.0 * t / 16000.0) +
      0.25 * @math.sin(pi2 * 1320.0 * t / 16000.0),
    )
  }
  let sos = @moondsp.butter_lowpass_sos(2, 0.25)
  let y = @moondsp.sosfilt(sos[:], x[:])
  let win = @moondsp.hann(256, periodic=true)
  let frames = @moondsp.stft(y[:], 256, 64, win[:])
  assert_true(frames.length() > 0)
  assert_eq(frames[0].length(), 129)
  let rec = @moondsp.istft(frames[:], 256, 64, win[:], length=512)
  assert_eq(rec.length(), 512)
  let coeffs = @moondsp.mfcc(y[:], 16000.0, 256, 64, 24, 13)
  assert_eq(coeffs.length(), frames.length())
  for row in coeffs {
    assert_eq(row.length(), 13)
  }
  let dwin = @window.generate(@window.WindowKind::Hann, 256, periodic=true)
  let conv = @filter.convolve(y[:], y[:])
  assert_eq(conv.length(), 1023)
  let spec = @spectral.stft(y[:], 256, 64, dwin[:])
  assert_eq(spec.length(), frames.length())
}
