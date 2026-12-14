///|
pub fn hann(n : Int32, periodic~ : Bool = false) -> Array[Double] {
  @window.generate(@window.WindowKind::Hann, n, periodic~)
}

///|
pub fn hamming(n : Int32, periodic~ : Bool = false) -> Array[Double] {
  @window.generate(@window.WindowKind::Hamming, n, periodic~)
}

///|
pub fn kaiser(
  n : Int32,
  beta : Double,
  periodic~ : Bool = false,
) -> Array[Double] {
  @window.generate(@window.WindowKind::Kaiser(beta), n, periodic~)
}

///|
pub fn butter_lowpass_sos(
  order : Int32,
  cutoff_norm : Double,
) -> Array[@filter.SosSection] {
  @filter.butter_lowpass_sos(order, cutoff_norm)
}

///|
pub fn sosfilt(
  sos : ArrayView[@filter.SosSection],
  x : ArrayView[Double],
) -> Array[Double] {
  @filter.sosfilt(sos, x)
}

///|
pub fn filtfilt_sos(
  sos : ArrayView[@filter.SosSection],
  x : ArrayView[Double],
) -> Array[Double] {
  @filter.filtfilt_sos(sos, x)
}

///|
pub fn stft(
  x : ArrayView[Double],
  n_fft : Int32,
  hop_length : Int32,
  win : ArrayView[Double],
) -> Array[Array[@moonnum.Complex]] {
  @spectral.stft(x, n_fft, hop_length, win)
}

///|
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
