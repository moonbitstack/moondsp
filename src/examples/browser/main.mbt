// Glue package for the documentation site: the browser only maps the numbers
// returned here onto canvases. Every window, filter, STFT, Mel and MFCC value
// comes from the library packages.

///|
const SAMPLE_COUNT : Int32 = 4096

///|
const FFT_SIZE : Int32 = 256

///|
const HOP_SIZE : Int32 = 64

///|
const MEL_BANDS : Int32 = 24

///|
const MFCC_COEFFS : Int32 = 13

///|
const DISPLAY_POINTS : Int32 = 512

///|
fn pick_window(kind : Int32, n : Int32) -> Array[Double] {
  match kind {
    1 => @window.generate(@window.WindowKind::Hamming, n, periodic=true)
    2 => @window.generate(@window.WindowKind::Blackman, n, periodic=true)
    _ => @window.generate(@window.WindowKind::Hann, n, periodic=true)
  }
}

///|
fn pick_name(kind : Int32, names : Array[String]) -> String {
  if kind >= 0 && kind < names.length() {
    names[kind]
  } else {
    names[0]
  }
}

///|
fn synth(signal : Int32, sr : Double) -> Array[Double] {
  let n = SAMPLE_COUNT
  let out : Array[Double] = []
  let pi2 = 2.0 * @math.PI
  let duration = n.to_double() / sr
  let mut state : Int64 = 48271
  for i = 0; i < n; i = i + 1 {
    let t = i.to_double() / sr
    match signal {
      1 => {
        let f0 = 140.0
        let f1 = 3600.0
        let phase = pi2 * (f0 * t + (f1 - f0) * t * t / (2.0 * duration))
        out.push(0.85 * @math.sin(phase))
      }
      2 => {
        state = (state * 16807 + 12345) % 2147483647
        let noise = state.to_double() / 1073741823.5 - 1.0
        out.push(0.55 * @math.sin(pi2 * 500.0 * t) + 0.28 * noise)
      }
      _ =>
        out.push(
          0.85 * @math.sin(pi2 * 500.0 * t) +
          0.55 * @math.sin(pi2 * 1500.0 * t) +
          0.40 * @math.sin(pi2 * 2500.0 * t) +
          0.25 * @math.sin(pi2 * 4000.0 * t),
        )
    }
  }
  out
}

///|
fn apply_filter(
  x : ArrayView[Double],
  filter : Int32,
  sr : Double,
  cutoff_hz : Double,
) -> Array[Double] {
  let nyquist = sr * 0.5
  let mut norm = cutoff_hz / nyquist
  if norm < 0.01 {
    norm = 0.01
  }
  if norm > 0.45 {
    norm = 0.45
  }
  match filter {
    1 => {
      let sos = @filter.butter_lowpass_sos(4, norm)
      @filter.sosfilt(sos[:], x)
    }
    _ => {
      let taps = 65
      let h = @filter.firwin_lowpass(
        taps,
        norm,
        win=@window.WindowKind::Hamming,
      )
      let full = @filter.convolve(x, h[:])
      let delay = taps / 2
      let out = Array::make(x.length(), 0.0)
      for i = 0; i < x.length(); i = i + 1 {
        if i + delay < full.length() {
          out[i] = full[i + delay]
        }
      }
      out
    }
  }
}

///|
fn head_samples(values : ArrayView[Double], points : Int32) -> Array[Double] {
  let n = values.length()
  let out : Array[Double] = []
  let limit = if n < points { n } else { points }
  for i = 0; i < limit; i = i + 1 {
    out.push(values[i])
  }
  out
}

///|
fn fnum(value : Double) -> String {
  let rounded = (value * 100000.0).round() / 100000.0
  if rounded == 0.0 {
    "0"
  } else {
    "\{rounded}"
  }
}

///|
fn write_doubles(sb : StringBuilder, values : ArrayView[Double]) -> Unit {
  sb.write_string("[")
  let mut first = true
  for v in values {
    if !first {
      sb.write_string(",")
    }
    first = false
    sb.write_string(fnum(v))
  }
  sb.write_string("]")
}

///|
fn write_matrix(sb : StringBuilder, rows : Array[Array[Double]]) -> Unit {
  sb.write_string("[")
  let mut first = true
  for row in rows {
    if !first {
      sb.write_string(",")
    }
    first = false
    write_doubles(sb, row[:])
  }
  sb.write_string("]")
}

///|
fn magnitude_matrix(
  frames : Array[Array[@moonnum.Complex]],
) -> Array[Array[Double]] {
  let out : Array[Array[Double]] = []
  for frame in frames {
    let row = Array::make(frame.length(), 0.0)
    for k = 0; k < frame.length(); k = k + 1 {
      let c = frame[k]
      row[k] = (c.re * c.re + c.im * c.im).sqrt()
    }
    out.push(row)
  }
  out
}

///|
fn peak_frequency(
  mags : Array[Array[Double]],
  sr : Double,
  n_fft : Int32,
) -> Double {
  if mags.length() == 0 {
    return 0.0
  }
  let bins = mags[0].length()
  let avg = Array::make(bins, 0.0)
  for row in mags {
    for k = 0; k < bins && k < row.length(); k = k + 1 {
      avg[k] = avg[k] + row[k]
    }
  }
  let mut peak = 1
  for k = 2; k < bins; k = k + 1 {
    if avg[k] > avg[peak] {
      peak = k
    }
  }
  peak.to_double() * sr / n_fft.to_double()
}

///|
/// Runs the full demonstration bench for one parameter set and returns a JSON
/// document with the decimated time traces, STFT magnitudes, log-Mel powers and
/// MFCC frames.
#export_name("analyze")
pub fn analyze(
  sr : Double,
  cutoff_hz : Double,
  window_kind : Int32,
  filter_kind : Int32,
  signal_kind : Int32,
) -> String {
  let raw = synth(signal_kind, sr)
  let filtered = apply_filter(raw[:], filter_kind, sr, cutoff_hz)
  let win = pick_window(window_kind, FFT_SIZE)
  let frames = @spectral.stft(filtered[:], FFT_SIZE, HOP_SIZE, win[:])
  let mags = magnitude_matrix(frames)
  let peak_hz = peak_frequency(mags, sr, FFT_SIZE)
  let mel_raw = @acoustic.melspectrogram(
    filtered[:],
    sr,
    FFT_SIZE,
    HOP_SIZE,
    MEL_BANDS,
  )
  let mel_log : Array[Array[Double]] = []
  for row in mel_raw {
    mel_log.push(row.map(fn(v) { @math.ln(1.0 + v) }))
  }
  let mfcc = @acoustic.mfcc(
    filtered[:],
    sr,
    FFT_SIZE,
    HOP_SIZE,
    MEL_BANDS,
    MFCC_COEFFS,
  )
  let nyquist = sr * 0.5
  let mut norm = cutoff_hz / nyquist
  if norm < 0.01 {
    norm = 0.01
  }
  if norm > 0.45 {
    norm = 0.45
  }
  let sb = StringBuilder()
  sb.write_string("{\"sr\":")
  sb.write_string(fnum(sr))
  sb.write_string(",\"cutoffHz\":")
  sb.write_string(fnum(cutoff_hz))
  sb.write_string(",\"cutoffNorm\":")
  sb.write_string(fnum(norm))
  sb.write_string(",\"window\":\"")
  sb.write_string(pick_name(window_kind, ["Hann", "Hamming", "Blackman"]))
  sb.write_string("\",\"filter\":\"")
  sb.write_string(pick_name(filter_kind, ["FIR", "IIR"]))
  sb.write_string("\",\"signal\":\"")
  sb.write_string(
    pick_name(signal_kind, [
      "Harmonic stack", "Chirp 140-3600 Hz", "Tone + noise",
    ]),
  )
  sb.write_string("\",\"nFft\":256,\"hop\":64,\"nSamples\":4096,\"nFrames\":")
  sb.write_string(frames.length().to_string())
  sb.write_string(",\"nMels\":24,\"nMfcc\":13,\"peakHz\":")
  sb.write_string(fnum(peak_hz))
  sb.write_string(",\"time\":")
  write_doubles(sb, head_samples(raw[:], DISPLAY_POINTS)[:])
  sb.write_string(",\"filtered\":")
  write_doubles(sb, head_samples(filtered[:], DISPLAY_POINTS)[:])
  sb.write_string(",\"stft\":")
  write_matrix(sb, mags)
  sb.write_string(",\"mel\":")
  write_matrix(sb, mel_log)
  sb.write_string(",\"mfcc\":")
  write_matrix(sb, mfcc)
  sb.write_string("}")
  sb.to_string()
}

///|
/// Shapes of the four classic windows at `n` samples, for the overview page's
/// specimen gallery.
#export_name("windows")
pub fn windows(n : Int32) -> String {
  let count = if n < 8 { 8 } else if n > 512 { 512 } else { n }
  let sb = StringBuilder()
  sb.write_string("{\"n\":")
  sb.write_string(count.to_string())
  sb.write_string(",\"hann\":")
  write_doubles(sb, @window.generate(@window.WindowKind::Hann, count)[:])
  sb.write_string(",\"hamming\":")
  write_doubles(sb, @window.generate(@window.WindowKind::Hamming, count)[:])
  sb.write_string(",\"blackman\":")
  write_doubles(sb, @window.generate(@window.WindowKind::Blackman, count)[:])
  sb.write_string(",\"kaiser\":")
  write_doubles(sb, @window.generate(@window.WindowKind::Kaiser(6.0), count)[:])
  sb.write_string("}")
  sb.to_string()
}
