///|
fn near(a : Double, b : Double, tol~ : Double = 1.0e-6) -> Bool {
  (a - b).abs() <= tol
}

///|
test "mel scale round trip and filterbank shape" {
  assert_true(near(@acoustic.hz_to_mel(0.0), 0.0))
  assert_true(near(@acoustic.mel_to_hz(0.0), 0.0))
  for hz in [100.0, 440.0, 1000.0, 8000.0] {
    assert_true(
      near(@acoustic.mel_to_hz(@acoustic.hz_to_mel(hz)), hz, tol=1.0e-9),
    )
  }
  assert_true(@acoustic.hz_to_mel(1000.0) > @acoustic.hz_to_mel(500.0))
  let bank = @acoustic.mel_filterbank(16000.0, 256, 8)
  assert_eq(bank.length(), 8)
  for row in bank {
    assert_eq(row.length(), 129)
    let mut energy = 0.0
    for v in row {
      assert_true(v >= 0.0)
      energy = energy + v
    }
    assert_true(energy > 0.0)
  }
  let narrow = @acoustic.mel_filterbank(
    16000.0,
    256,
    8,
    fmin=300.0,
    fmax=3400.0,
  )
  assert_eq(narrow.length(), 8)
  assert_true(narrow[0][0] + narrow[0][1] < bank[0][0] + bank[0][1] + 1.0)
}

///|
test "mel spectrogram and mfcc shapes" {
  let pi2 = 2.0 * @math.PI
  let x : Array[Double] = []
  for i = 0; i < 1024; i = i + 1 {
    x.push(@math.sin(pi2 * 440.0 * i.to_double() / 16000.0))
  }
  let frames = @acoustic.melspectrogram(x[:], 16000.0, 256, 64, 16)
  assert_true(frames.length() > 0)
  for frame in frames {
    assert_eq(frame.length(), 16)
    for v in frame {
      assert_true(v >= 0.0)
    }
  }
  let coeffs = @acoustic.mfcc(x[:], 16000.0, 256, 64, 16, 8)
  assert_eq(coeffs.length(), frames.length())
  for row in coeffs {
    assert_eq(row.length(), 8)
  }
}

///|
test "delta of constant features is zero" {
  let feats = [[1.0, 2.0, 3.0], [1.0, 2.0, 3.0], [1.0, 2.0, 3.0]]
  let d = @acoustic.delta(feats[:])
  assert_eq(d.length(), 3)
  for row in d {
    for v in row {
      assert_true(near(v, 0.0, tol=1.0e-12))
    }
  }
  let ramp = @acoustic.delta([[0.0], [1.0], [2.0]][:])
  assert_true(near(ramp[0][0], 0.5))
  assert_true(near(ramp[1][0], 1.0))
  assert_true(near(ramp[2][0], 0.5))
  assert_eq(@acoustic.delta([][:]).length(), 0)
}

///|
test "yin estimates pitch and handles empty lag range" {
  let sr = 8000.0
  let pi2 = 2.0 * @math.PI
  let x : Array[Double] = []
  for i = 0; i < 1024; i = i + 1 {
    x.push(@math.sin(pi2 * 400.0 * i.to_double() / sr))
  }
  let pitch = @acoustic.yin_pitch(x[:], sr, fmin=100.0, fmax=400.0)
  assert_true(near(pitch, 400.0, tol=5.0))
  let none = @acoustic.yin_pitch([0.0, 1.0][:], sr, fmin=50.0, fmax=1000.0)
  assert_true(near(none, 0.0, tol=1.0e-12))
}

///|
test "haar wavelet transforms preserve energy and round trip" {
  let (a, d) = @acoustic.dwt_haar([1.0, 3.0, 5.0, 7.0][:])
  assert_eq(a.length(), 2)
  assert_eq(d.length(), 2)
  assert_true(near(a[0], 2.8284271247461903, tol=1.0e-9))
  assert_true(near(a[1], 8.485281374238571, tol=1.0e-9))
  assert_true(near(d[0], -1.4142135623730951, tol=1.0e-9))
  let inv = @acoustic.idwt_haar(a[:], d[:])
  assert_eq(inv.length(), 4)
  for i = 0; i < 4; i = i + 1 {
    assert_true(near(inv[i], [1.0, 3.0, 5.0, 7.0][i], tol=1.0e-9))
  }
  let odd = [1.0, 2.0, 3.0, 4.0, 5.0]
  let (oa, od) = @acoustic.dwt_haar(odd[:])
  assert_eq(oa.length(), 2)
  assert_eq(od.length(), 2)
  let mat = [
    [1.0, 2.0, 3.0, 4.0],
    [5.0, 6.0, 7.0, 8.0],
    [9.0, 10.0, 11.0, 12.0],
    [13.0, 14.0, 15.0, 16.0],
  ]
  let (ll, lh, hl, hh) = @acoustic.dwt2_haar(mat[:])
  assert_eq(ll.length(), 2)
  assert_eq(ll[0].length(), 2)
  assert_eq(lh.length(), 2)
  assert_eq(hl.length(), 2)
  assert_eq(hh.length(), 2)
  let mut in_energy = 0.0
  let mut out_energy = 0.0
  for row in mat {
    for v in row {
      in_energy = in_energy + v * v
    }
  }
  for band in [ll, lh, hl, hh] {
    for row in band {
      for v in row {
        out_energy = out_energy + v * v
      }
    }
  }
  assert_true(near(out_energy, in_energy, tol=1.0e-9))
  let (e1, e2, e3, e4) = @acoustic.dwt2_haar([[1.0, 2.0]][:])
  assert_eq(e1.length(), 0)
  assert_eq(e2.length(), 0)
  assert_eq(e3.length(), 0)
  assert_eq(e4.length(), 0)
}

///|
test "slaney mel, cqt, chroma, pyin, spectral stats, vad, spectral_gate, and lpc" {
  let slaney = @acoustic.mel_filterbank(
    16000.0,
    256,
    8,
    scale=@acoustic.Slaney,
    norm=true,
  )
  assert_eq(slaney.length(), 8)

  let sr = 8000.0
  let pi2 = 2.0 * @math.PI
  let x = Array::makei(1024, fn(i) {
    @math.sin(pi2 * 440.0 * i.to_double() / sr)
  })
  let cq = @acoustic.cqt(x[:], sr, hop_length=256, n_bins=12)
  assert_true(cq.length() > 0 && cq[0].length() == 12)
  let ch = @acoustic.chroma_stft(x[:], sr, n_fft=512, hop_length=256)
  assert_true(ch.length() > 0 && ch[0].length() == 12)
  let track = @acoustic.pyin(
    x[:],
    sr,
    frame_length=512,
    hop_length=256,
    fmin=100.0,
    fmax=600.0,
  )
  assert_true(track.f0.length() > 0)
  let cent = @acoustic.spectral_centroid(x[:], sr, n_fft=256, hop_length=128)
  assert_true(cent.length() > 0 && cent[0] > 300.0 && cent[0] < 600.0)
  let roll = @acoustic.spectral_rolloff(x[:], sr, n_fft=256, hop_length=128)
  assert_true(roll.length() > 0)
  let zcr = @acoustic.zero_crossing_rate(x[:], frame_length=256, hop_length=128)
  assert_true(zcr.length() > 0 && zcr[0] > 0.05)

  let sil = Array::make(512, 0.0)
  let combo = sil + x
  let segs = @acoustic.vad_segments(combo[:], threshold=0.1)
  assert_true(segs.length() >= 1)
  let gated = @acoustic.spectral_gate(x[:], sil[:])
  assert_eq(gated.length(), x.length())
  let coeffs = @acoustic.lpc(x[:], 4)
  assert_eq(coeffs.length(), 5)
  assert_true(near(coeffs[0], 1.0, tol=1.0e-12))
}
