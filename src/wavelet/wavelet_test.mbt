///|
test "wavelet filters, dwt/idwt, wavedec/waverec, dwt2/idwt2, denoise, and cwt" {
  let sig = Array::makei(32, fn(i) {
    @math.sin(0.25 * i.to_double()) + 0.3 * @math.cos(0.7 * i.to_double())
  })
  for
    kind in [
      @wavelet.Haar,
      @wavelet.Db2,
      @wavelet.Db4,
      @wavelet.Db6,
      @wavelet.Db8,
      @wavelet.Sym4,
      @wavelet.Coif2,
    ] {
    let (a, d) = @wavelet.dwt(sig[:], kind~)
    let rec = @wavelet.idwt(a[:], d[:], kind~)
    assert_eq(rec.length(), sig.length())
    let mut max_err = 0.0
    for i = 0; i < sig.length(); i = i + 1 {
      let e = (rec[i] - sig[i]).abs()
      if e > max_err {
        max_err = e
      }
    }
    assert_true(max_err < 1.0e-5)
    let coeffs = @wavelet.wavedec(sig[:], kind~, level=2)
    let rec2 = @wavelet.waverec(coeffs[:], kind~)
    assert_eq(rec2.length(), sig.length())
    let mut max_err2 = 0.0
    for i = 0; i < sig.length(); i = i + 1 {
      let e = (rec2[i] - sig[i]).abs()
      if e > max_err2 {
        max_err2 = e
      }
    }
    assert_true(max_err2 < 1.0e-5)
  }

  // 2D round-trip
  let mat = Array::makei(8, fn(r) {
    Array::makei(8, fn(c) { (r * 8 + c).to_double() })
  })
  let (approx, details) = @wavelet.wavedec2(mat[:], kind=@wavelet.Db2, level=2)
  let rec_m = @wavelet.waverec2(approx[:], details[:], kind=@wavelet.Db2)
  for r = 0; r < 8; r = r + 1 {
    for c = 0; c < 8; c = c + 1 {
      assert_true((rec_m[r][c] - mat[r][c]).abs() < 1.0e-5)
    }
  }

  // Denoise & CWT shapes
  let dn = @wavelet.wavelet_denoise(sig[:], kind=@wavelet.Db4, level=1)
  assert_eq(dn.length(), sig.length())
  let cw_m = @wavelet.cwt(sig[:], [1.0, 2.0, 4.0][:], kind=@wavelet.Morlet)
  assert_eq(cw_m.length(), 3)
  assert_eq(cw_m[0].length(), sig.length())
  let cw_r = @wavelet.cwt(sig[:], [1.0, 2.0][:], kind=@wavelet.Ricker)
  assert_eq(cw_r.length(), 2)
}

///|
test "swt/iswt perfect reconstruction, swt_denoise, and WaveletPacket" {
  let sig = Array::makei(32, fn(i) {
    @math.sin(0.25 * i.to_double()) + 0.3 * @math.cos(0.7 * i.to_double())
  })
  for kind in [@wavelet.Haar, @wavelet.Db2, @wavelet.Db4] {
    let bands = @wavelet.swt(sig[:], kind~, level=2)
    assert_eq(bands.length(), 2)
    assert_eq(bands[0].0.length(), sig.length())
    assert_eq(bands[1].1.length(), sig.length())
    let rec = @wavelet.iswt(bands[:], kind~)
    assert_eq(rec.length(), sig.length())
    let mut max_err = 0.0
    for i = 0; i < sig.length(); i = i + 1 {
      let e = (rec[i] - sig[i]).abs()
      if e > max_err {
        max_err = e
      }
    }
    assert_true(max_err < 1.0e-5)
  }

  let dn = @wavelet.swt_denoise(sig[:], kind=@wavelet.Db4, level=2)
  assert_eq(dn.length(), sig.length())

  // WaveletPacket full binary tree: level 2 has 4 subbands and reconstructs cleanly.
  let wp = @wavelet.WaveletPacket::decompose(
    sig[:],
    kind=@wavelet.Haar,
    max_level=2,
  )
  let energies = wp.band_energies(2)
  assert_eq(energies.length(), 4)
  assert_eq(wp.node(2, 0).length(), 8)
  let rec_wp = wp.reconstruct_level(2)
  assert_eq(rec_wp.length(), sig.length())
  for i = 0; i < sig.length(); i = i + 1 {
    assert_true((rec_wp[i] - sig[i]).abs() < 1.0e-9)
  }
  let _ = wp.best_basis_entropy()
}
