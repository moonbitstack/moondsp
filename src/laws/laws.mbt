///|
/// STFT frame count is at least 1 when signal length >= n_fft and hop > 0.
pub fn law_stft_frame_count(
  sig_len : Int32,
  n_fft : Int32,
  hop : Int32,
) -> Bool where {
  proof_require: sig_len >= n_fft &&
  n_fft >= 1 &&
  hop >= 1 &&
  sig_len <= 10000000,
  proof_ensure: res => res,
} {
  let frames = (sig_len - n_fft) / hop + 1
  frames >= 1
}

///|
/// Real-to-complex FFT produces n_fft / 2 + 1 non-redundant frequency bins.
pub fn law_rfft_bin_count(
  n_fft : Int32,
) -> Bool where {
  proof_require: n_fft >= 2 && n_fft <= 1000000,
  proof_ensure: res => res,
} {
  let bins = n_fft / 2 + 1
  bins >= 2 && bins <= n_fft
}

///|
/// Hop length stays strictly positive and bounded by n_fft.
pub fn law_hop_positive(
  n_fft : Int32,
  hop : Int32,
) -> Bool where {
  proof_require: n_fft >= 1 && hop >= 1 && hop <= n_fft,
  proof_ensure: res => res,
} {
  hop >= 1 && hop <= n_fft
}

///|
/// Polyphase resampling output length is non-negative for positive up/down factors.
pub fn law_resample_ratio_pos(
  n : Int32,
  up : Int32,
  down : Int32,
) -> Bool where {
  proof_require: n >= 0 && up >= 1 && down >= 1 && n <= 100000 && up <= 1000,
  proof_ensure: res => res,
} {
  let out_len = (n * up + down - 1) / down
  out_len >= 0
}

///|
/// Single-level Haar DWT splits an even-length signal into two equal half-length subbands.
pub fn law_haar_even_len(
  half : Int32,
) -> Bool where {
  proof_require: half >= 1 && half <= 1000000,
  proof_ensure: res => res,
} {
  let n = half * 2
  n / 2 == half && n % 2 == 0
}
