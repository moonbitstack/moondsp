///|
/// Symmetric (`periodic=false`) or DFT-even (`periodic=true`) Hann window of `n` samples.
pub fn hann(n : Int32, periodic~ : Bool = false) -> Array[Double] {
  @window.generate(@window.WindowKind::Hann, n, periodic~)
}

///|
/// Symmetric or periodic Hamming window of `n` samples.
pub fn hamming(n : Int32, periodic~ : Bool = false) -> Array[Double] {
  @window.generate(@window.WindowKind::Hamming, n, periodic~)
}

///|
/// Symmetric or periodic Kaiser window of `n` samples with shape parameter `beta`.
pub fn kaiser(
  n : Int32,
  beta : Double,
  periodic~ : Bool = false,
) -> Array[Double] {
  @window.generate(@window.WindowKind::Kaiser(beta), n, periodic~)
}

///|
/// Design an `order`-th order Butterworth low-pass filter as cascaded second-order sections; `cutoff_norm` is the normalised cutoff in `(0, 1)` relative to Nyquist.
pub fn butter_lowpass_sos(
  order : Int32,
  cutoff_norm : Double,
) -> Array[@filter.SosSection] {
  @filter.butter_lowpass_sos(order, cutoff_norm)
}

///|
/// Filter `x` through cascaded second-order sections in transposed direct form II.
pub fn sosfilt(
  sos : ArrayView[@filter.SosSection],
  x : ArrayView[Double],
) -> Array[Double] {
  @filter.sosfilt(sos, x)
}

///|
/// Zero-phase forward-backward filtering through cascaded second-order sections.
pub fn filtfilt_sos(
  sos : ArrayView[@filter.SosSection],
  x : ArrayView[Double],
) -> Array[Double] {
  @filter.filtfilt_sos(sos, x)
}

///|
/// Short-time Fourier transform of `x`: frames of length `n_fft`, hop `hop_length`, multiplied by `win` and transformed with a one-sided real FFT.
pub fn stft(
  x : ArrayView[Double],
  n_fft : Int32,
  hop_length : Int32,
  win : ArrayView[Double],
) -> Array[Array[@moonnum.Complex]] {
  @spectral.stft(x, n_fft, hop_length, win)
}

///|
/// Inverse STFT with overlap-add normalisation; non-negative `length` trims the result to that many samples.
pub fn istft(
  frames : ArrayView[Array[@moonnum.Complex]],
  n_fft : Int32,
  hop_length : Int32,
  win : ArrayView[Double],
  length~ : Int32 = -1,
) -> Array[Double] {
  @spectral.istft(frames, n_fft, hop_length, win, length~)
}

///|
/// Mel-frequency cepstral coefficients of `x` for the given sample rate, frame size, hop, mel band count and output coefficient count.
pub fn mfcc(
  x : ArrayView[Double],
  sr : Double,
  n_fft : Int32,
  hop_length : Int32,
  n_mels : Int32,
  n_mfcc : Int32,
) -> Array[Array[Double]] {
  @acoustic.mfcc(x, sr, n_fft, hop_length, n_mels, n_mfcc)
}
