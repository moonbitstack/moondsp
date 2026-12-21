///|
fn near(a : Double, b : Double, tol~ : Double = 1.0e-8) -> Bool {
  (a - b).abs() <= tol
}

///|
test "stft frame geometry and istft round trip" {
  let x = Array::make(32, 1.0)
  let win = @window.generate(@window.WindowKind::Hann, 16, periodic=true)
  assert_eq(@spectral.stft(x[:], 16, 8, win[:]).length(), 3)
  assert_eq(@spectral.stft(x[:], 16, 8, win[:])[0].length(), 9)
  assert_eq(@spectral.stft(x[:], 16, 8, []).length(), 3)
  assert_eq(@spectral.stft(x[:], 0, 8, win[:]).length(), 0)
  assert_eq(@spectral.stft(x[:], 16, 0, win[:]).length(), 0)
  let short = Array::make(8, 1.0)
  assert_eq(@spectral.stft(short[:], 16, 8, win[:]).length(), 0)
  let frames = @spectral.stft(x[:], 16, 8, win[:])
  let rec = @spectral.istft(frames[:], 16, 8, win[:])
  assert_eq(rec.length(), 32)
  let trimmed = @spectral.istft(frames[:], 16, 8, win[:], length=20)
  assert_eq(trimmed.length(), 20)
  assert_eq(@spectral.istft([][:], 16, 8, win[:]).length(), 0)
}

///|
test "periodogram and welch locate a tone" {
  let pi2 = 2.0 * @math.PI
  let x : Array[Double] = []
  for i = 0; i < 64; i = i + 1 {
    x.push(@math.sin(pi2 * 0.2 * i.to_double()))
  }
  let (freqs, psd) = @spectral.periodogram(x[:], fs=1.0)
  assert_eq(freqs.length(), 33)
  assert_eq(psd.length(), 33)
  let mut best = 0
  for k = 1; k < psd.length(); k = k + 1 {
    if psd[k] > psd[best] {
      best = k
    }
  }
  assert_true(near(freqs[best], 0.2, tol=0.04))
  for v in psd {
    assert_true(v >= 0.0)
  }
  let (empty_f, empty_p) = @spectral.periodogram([][:])
  assert_eq(empty_f.length(), 0)
  assert_eq(empty_p.length(), 0)
  let (wf, wp) = @spectral.welch(x[:], 16, 8, fs=1.0)
  assert_eq(wf.length(), 9)
  assert_eq(wp.length(), 9)
  let mut wbest = 0
  for k = 1; k < wp.length(); k = k + 1 {
    if wp[k] > wp[wbest] {
      wbest = k
    }
  }
  assert_true(near(wf[wbest], 0.1875, tol=0.05))
  let (none_f, none_p) = @spectral.welch(x[:8], 16, 8)
  assert_eq(none_f.length(), 0)
  assert_eq(none_p.length(), 0)
}

///|
test "hilbert envelope and polyphase resampling" {
  let dc = Array::make(16, 2.0)
  let env = @spectral.hilbert_envelope(dc[:])
  assert_eq(env.length(), 16)
  for v in env {
    assert_true(near(v, 2.0, tol=1.0e-9))
  }
  assert_eq(@spectral.hilbert_envelope([][:]).length(), 0)
  let pi2 = 2.0 * @math.PI
  let sine : Array[Double] = []
  for i = 0; i < 64; i = i + 1 {
    sine.push(3.0 * @math.sin(pi2 * 0.0625 * i.to_double()))
  }
  let sine_env = @spectral.hilbert_envelope(sine[:])
  assert_true(near(sine_env[16], 3.0, tol=0.05))
  let up = @spectral.resample_poly(Array::make(8, 1.0)[:], 2, 1)
  assert_eq(up.length(), 16)
  let down = @spectral.resample_poly(Array::make(8, 1.0)[:], 1, 2)
  assert_eq(down.length(), 4)
  let ratio = @spectral.resample_poly(Array::make(8, 1.0)[:], 3, 4)
  assert_eq(ratio.length(), 6)
  assert_eq(@spectral.resample_poly([][:], 2, 1).length(), 0)
  assert_eq(@spectral.resample_poly(Array::make(4, 1.0)[:], 0, 1).length(), 0)
  assert_eq(@spectral.resample_poly(Array::make(4, 1.0)[:], 1, 0).length(), 0)
}

///|
test "csd, coherence, real_cepstrum, griffinlim, and find_peaks" {
  let pi2 = 2.0 * @math.PI
  let x = Array::makei(64, fn(i) { @math.sin(pi2 * 0.125 * i.to_double()) })
  let (_, pxy) = @spectral.csd(x[:], x[:], 16, 8)
  assert_eq(pxy.length(), 9)
  let (_, coh) = @spectral.coherence(x[:], x[:], 16, 8)
  assert_eq(coh.length(), 9)
  assert_true(near(coh[2], 1.0, tol=1.0e-6))

  let cep = @spectral.real_cepstrum(x[:])
  assert_eq(cep.length(), 64)

  let win = @window.generate(@window.WindowKind::Hann, 16, periodic=true)
  let frames = @spectral.stft(x[:], 16, 8, win[:])
  let mag = frames.map(fn(f) {
    f.map(fn(c) { (c.re * c.re + c.im * c.im).sqrt() })
  })
  let rec = @spectral.griffinlim(mag[:], 16, 8, win[:], iters=6)
  assert_eq(rec.length(), 64)

  let wave = [0.0, 1.0, 3.0, 1.0, 0.0, 0.5, 2.0, 0.5, 0.0]
  let (idx, props) = @spectral.find_peaks(
    wave[:],
    height=1.5,
    distance=2,
    prominence=1.0,
  )
  assert_eq(idx, [2, 6])
  assert_true(near(props.heights[0], 3.0))
  assert_true(props.prominences[0] >= 2.0)
  assert_true(props.widths[0] > 0.0)
}
