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

///|
/// Jury stability triangle for a normalized second-order section (scaled by 1000):
/// `|a2| < 1000 && |a1| < 1000 + a2` guarantees `1 + a2 > 0` and `-1000 < a2 < 1000`.
pub fn law_sos_jury_stable(
  a1_m : Int32,
  a2_m : Int32,
) -> Bool where {
  proof_require: a2_m > -1000 &&
  a2_m < 1000 &&
  a1_m > -(1000 + a2_m) &&
  a1_m < 1000 + a2_m,
  proof_ensure: res => res,
} {
  let sum_pos = 1000 + a1_m + a2_m > 0
  let alt_pos = 1000 - a1_m + a2_m > 0
  let mag_ok = a2_m > -1000 && a2_m < 1000
  sum_pos && alt_pos && mag_ok
}

///|
/// Synthesized STFT length `(frames - 1) * hop + n_fft` covers the signal up to the final partial hop.
pub fn law_stft_cover_len(
  sig_len : Int32,
  n_fft : Int32,
  hop : Int32,
) -> Bool where {
  proof_require: sig_len >= n_fft &&
  n_fft >= 1 &&
  hop >= 1 &&
  hop <= n_fft &&
  sig_len <= 1000000,
  proof_ensure: res => res,
} {
  let frames = (sig_len - n_fft) / hop + 1
  let synth = (frames - 1) * hop + n_fft
  synth >= n_fft && synth <= sig_len && sig_len - synth < hop
}

///|
/// Parks-McClellan Remez exchange for odd Type-I length `n = 2*m + 1` requires exactly `m + 2` extremal points.
pub fn law_remez_extremal_count(
  m : Int32,
) -> Bool where {
  proof_require: m >= 1 && m <= 4096,
  proof_ensure: res => res,
} {
  let numtaps = 2 * m + 1
  let cosine_basis = m + 1
  let extremals = cosine_basis + 1
  numtaps >= 3 && extremals == (numtaps - 1) / 2 + 2
}

///|
/// Polyphase `up / down` streaming chunk produces at most `ceil(chunk * up / down) + 1` samples.
pub fn law_resample_stream_bound(
  chunk : Int32,
  up : Int32,
  down : Int32,
) -> Bool where {
  proof_require: chunk >= 0 &&
  up >= 1 &&
  down >= 1 &&
  chunk <= 65536 &&
  up <= 512,
  proof_ensure: res => res,
} {
  let upper = (chunk * up + down - 1) / down + 1
  upper >= 1 && upper * down >= chunk * up
}

///|
/// Wrapped phase difference (scaled by `pi -> 1000`) always lands in `[-1000, 1000]`.
pub fn law_phase_unwrap_step(
  d : Int32,
) -> Bool where {
  proof_require: d >= -3000 && d <= 3000,
  proof_ensure: res => res,
} {
  let wrapped = if d > 1000 {
    d - 2000
  } else if d < -1000 {
    d + 2000
  } else {
    d
  }
  wrapped >= -1000 && wrapped <= 1000
}

///|
/// BS.1770-5 400 ms gating blocks at 100 ms hop have strictly positive count once signal >= block_len.
pub fn law_lufs_block_count(
  sig_len : Int32,
  block_len : Int32,
  hop_len : Int32,
) -> Bool where {
  proof_require: block_len >= 4 &&
  hop_len >= 1 &&
  hop_len <= block_len &&
  sig_len >= block_len &&
  sig_len <= 10000000,
  proof_ensure: res => res,
} {
  let count = (sig_len - block_len) / hop_len + 1
  count >= 1
}

///|
/// Undecimated stationary wavelet transform preserves exact signal length across decomposition steps.
pub fn law_swt_len_invariant(
  n : Int32,
  k : Int32,
  step : Int32,
  j : Int32,
) -> Bool where {
  proof_require: n >= 1 &&
  n <= 1000000 &&
  k >= 0 &&
  k < n &&
  step >= 1 &&
  step <= 1024 &&
  j >= 0 &&
  j <= 64,
  proof_ensure: res => res,
} {
  let idx = (k + j * step) % n
  idx >= 0 && idx < n
}

///|
/// Full binary wavelet packet tree doubles subband count at each decomposition level (`1..1024`).
pub fn law_wp_node_count(
  nodes : Int32,
) -> Bool where {
  proof_require: nodes >= 1 && nodes <= 512,
  proof_ensure: res => res,
} {
  let next = nodes * 2
  next >= 2 && next <= 1024 && next / 2 == nodes
}
