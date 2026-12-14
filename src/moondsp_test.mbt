///|
fn approx_eq(a : Double, b : Double, tol~ : Double = 1.0e-6) -> Bool {
  (a - b).abs() <= tol
}

///|
test "windows and butterworth sosfilt match scipy reference" {
  let h = @moondsp.hann(8)
  assert_true(approx_eq(h[1], 0.1882550991))
  let k = @moondsp.kaiser(8, 4.0)
  assert_true(approx_eq(k[0], 0.0884805261))

  let sos = @moondsp.butter_lowpass_sos(2, 0.25)
  assert_eq(sos.length(), 1)
  assert_true(approx_eq(sos[0].b0, 0.09763107293781749))
  assert_true(approx_eq(sos[0].a1, -0.9428090415820631))
  assert_true(approx_eq(sos[0].a2, 0.33333333333333326))

  let x : Array[Double] = []
  let pi2 = 2.0 * 3.141592653589793
  for i = 0; i < 32; i = i + 1 {
    let t = i.to_double()
    x.push(@math.sin(pi2 * 0.05 * t) + 0.5 * @math.sin(pi2 * 0.4 * t))
  }
  let y_filt = @moondsp.sosfilt(sos[:], x[:])
  assert_true(approx_eq(y_filt[10], 0.5297940244))
  let y_ff = @moondsp.filtfilt_sos(sos[:], x[:])
  assert_eq(y_ff.length(), 32)
}

///|
test "stft/istft reconstruction, welch psd, resample, mfcc and haar dwt" {
  let pi2 = 2.0 * 3.141592653589793
  let x : Array[Double] = []
  for i = 0; i < 64; i = i + 1 {
    let t = i.to_double()
    x.push(@math.sin(pi2 * 0.125 * t))
  }
  let win = @moondsp.hann(16, periodic=true)
  let frames = @moondsp.stft(x[:], 16, 8, win[:])
  let rec = @moondsp.istft(frames[:], 16, 8, win[:], length=64)
  assert_eq(rec.length(), 64)
  for i = 8; i < 56; i = i + 1 {
    assert_true(approx_eq(rec[i], x[i], tol=1.0e-9))
  }

  let (freqs, psd) = @spectral.welch(x[:], 16, 8, fs=1.0)
  let mut max_bin = 0
  for k = 1; k < psd.length(); k = k + 1 {
    if psd[k] > psd[max_bin] {
      max_bin = k
    }
  }
  assert_true(approx_eq(freqs[max_bin], 0.125))

  let resampled = @spectral.resample_poly(x[:], 3, 2)
  assert_eq(resampled.length(), 96)

  let m = @moondsp.mfcc(x[:], 16000.0, 16, 8, 8, 4)
  assert_true(m.length() > 0)
  assert_eq(m[0].length(), 4)

  let (approx, detail) = @acoustic.dwt_haar([1.0, 3.0, 5.0, 7.0])
  let inv = @acoustic.idwt_haar(approx[:], detail[:])
  assert_true(approx_eq(inv[0], 1.0))
  assert_true(approx_eq(inv[3], 7.0))
}
