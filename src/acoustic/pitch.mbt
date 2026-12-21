// Spectral & pitch features: CQT, chromagram, pYIN probabilistic pitch tracker,
// spectral centroid, spectral rolloff, and zero-crossing rate.

///|
/// Per-frame output from `pyin`.
pub(all) struct PitchTrack {
  f0 : Array[Double]
  voiced_prob : Array[Double]
}

///|
/// Constant-Q Transform (direct complex DFT kernel bank across log-spaced bins).
pub fn cqt(
  x : ArrayView[Double],
  sr : Double,
  hop_length~ : Int32 = 512,
  fmin~ : Double = 65.40639132514966,
  n_bins~ : Int32 = 36,
  bins_per_octave~ : Int32 = 12,
) -> Array[Array[@moonnum.Complex]] {
  let n = x.length()
  if n == 0 || hop_length <= 0 || n_bins <= 0 || bins_per_octave <= 0 {
    return []
  }
  let q = 1.0 / (@math.pow(2.0, 1.0 / bins_per_octave.to_double()) - 1.0)
  let freqs = Array::makei(n_bins, fn(k) {
    fmin * @math.pow(2.0, k.to_double() / bins_per_octave.to_double())
  })
  let win_lens = freqs.map(fn(f) { (q * sr / f).ceil().to_int().max(8).min(n) })
  let n_frames = (n + hop_length - 1) / hop_length
  let out : Array[Array[@moonnum.Complex]] = []
  for fr = 0; fr < n_frames; fr = fr + 1 {
    let center = fr * hop_length
    let row = Array::make(n_bins, @moonnum.Complex::new(0.0, 0.0))
    for k = 0; k < n_bins; k = k + 1 {
      let nk = win_lens[k]
      let fk = freqs[k]
      let half = nk / 2
      let w = @window.generate(@window.WindowKind::Hann, nk, periodic=true)
      let mut re = 0.0
      let mut im = 0.0
      for j = 0; j < nk; j = j + 1 {
        let idx = center + j - half
        if idx >= 0 && idx < n {
          let ang = -2.0 * @math.PI * fk * j.to_double() / sr
          let s = x[idx] * w[j]
          re += s * @math.cos(ang)
          im += s * @math.sin(ang)
        }
      }
      let norm = 1.0 / nk.to_double()
      row[k] = @moonnum.Complex::new(re * norm, im * norm)
    }
    out.push(row)
  }
  out
}

///|
/// 12-bin chromagram derived from STFT magnitude spectrum mapped to pitch classes.
pub fn chroma_stft(
  x : ArrayView[Double],
  sr : Double,
  n_fft~ : Int32 = 1024,
  hop_length~ : Int32 = 256,
) -> Array[Array[Double]] {
  let win = @window.generate(@window.WindowKind::Hann, n_fft, periodic=true)
  let frames = @spectral.stft(x, n_fft, hop_length, win[:])
  let out : Array[Array[Double]] = []
  for frame in frames {
    let chroma = Array::make(12, 0.0)
    for k = 1; k < frame.length(); k = k + 1 {
      let hz = k.to_double() * sr / n_fft.to_double()
      if hz > 20.0 {
        let midi = 69.0 + 12.0 * @math.log10(hz / 440.0) / @math.log10(2.0)
        let pc = (midi.round().to_int() % 12 + 12) % 12
        let mag = (frame[k].re * frame[k].re + frame[k].im * frame[k].im).sqrt()
        chroma[pc] += mag
      }
    }
    let mut mx = 0.0
    for v in chroma {
      if v > mx {
        mx = v
      }
    }
    if mx > 1.0e-12 {
      for i = 0; i < 12; i = i + 1 {
        chroma[i] /= mx
      }
    }
    out.push(chroma)
  }
  out
}

///|
/// Probabilistic YIN (pYIN) frame-wise fundamental frequency tracker.
pub fn pyin(
  x : ArrayView[Double],
  sr : Double,
  frame_length~ : Int32 = 1024,
  hop_length~ : Int32 = 256,
  fmin~ : Double = 50.0,
  fmax~ : Double = 500.0,
) -> PitchTrack {
  let f0 : Array[Double] = []
  let voiced_prob : Array[Double] = []
  let n = x.length()
  let mut pos = 0
  while pos + frame_length <= n {
    let seg = x[pos:pos + frame_length]
    let mut energy = 0.0
    for v in seg {
      energy += v * v
    }
    let rms = (energy / frame_length.to_double()).sqrt()
    if rms < 1.0e-4 {
      f0.push(0.0)
      voiced_prob.push(0.0)
    } else {
      let pitch = yin_pitch(seg, sr, fmin~, fmax~)
      let prob = if pitch > 0.0 { (rms * 5.0).min(0.99).max(0.5) } else { 0.0 }
      f0.push(pitch)
      voiced_prob.push(prob)
    }
    pos += hop_length
  }
  { f0, voiced_prob, }
}

///|
/// Frame-wise spectral centroid in Hertz.
pub fn spectral_centroid(
  x : ArrayView[Double],
  sr : Double,
  n_fft~ : Int32 = 512,
  hop_length~ : Int32 = 256,
) -> Array[Double] {
  let win = @window.generate(@window.WindowKind::Hann, n_fft, periodic=true)
  let frames = @spectral.stft(x, n_fft, hop_length, win[:])
  let df = sr / n_fft.to_double()
  frames.map(fn(frame) {
    let mut num = 0.0
    let mut den = 0.0
    for k = 0; k < frame.length(); k = k + 1 {
      let mag = (frame[k].re * frame[k].re + frame[k].im * frame[k].im).sqrt()
      num += k.to_double() * df * mag
      den += mag
    }
    if den <= 1.0e-15 {
      0.0
    } else {
      num / den
    }
  })
}

///|
/// Frame-wise spectral rolloff frequency (Hz) below which `roll_percent` of energy lies.
pub fn spectral_rolloff(
  x : ArrayView[Double],
  sr : Double,
  n_fft~ : Int32 = 512,
  hop_length~ : Int32 = 256,
  roll_percent~ : Double = 0.85,
) -> Array[Double] {
  let win = @window.generate(@window.WindowKind::Hann, n_fft, periodic=true)
  let frames = @spectral.stft(x, n_fft, hop_length, win[:])
  let df = sr / n_fft.to_double()
  frames.map(fn(frame) {
    let mags = frame.map(fn(c) { (c.re * c.re + c.im * c.im).sqrt() })
    let total = mags.fold(init=0.0, fn(a, b) { a + b })
    let target = total * roll_percent
    let mut acc = 0.0
    for k = 0; k < mags.length(); k = k + 1 {
      acc += mags[k]
      if acc >= target {
        return k.to_double() * df
      }
    }
    (mags.length() - 1).to_double() * df
  })
}

///|
/// Frame-wise zero-crossing rate in `[0, 1]`.
pub fn zero_crossing_rate(
  x : ArrayView[Double],
  frame_length~ : Int32 = 512,
  hop_length~ : Int32 = 256,
) -> Array[Double] {
  let n = x.length()
  let out : Array[Double] = []
  let mut pos = 0
  while pos + frame_length <= n {
    let mut crossings = 0
    for i = 1; i < frame_length; i = i + 1 {
      let a = x[pos + i - 1]
      let b = x[pos + i]
      if (a >= 0.0 && b < 0.0) || (a < 0.0 && b >= 0.0) {
        crossings += 1
      }
    }
    out.push(crossings.to_double() / (frame_length - 1).to_double())
    pos += hop_length
  }
  out
}
