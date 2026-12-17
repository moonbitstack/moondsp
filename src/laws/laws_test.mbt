///|
test "proved laws hold at their boundaries" {
  assert_true(@laws.law_stft_frame_count(16, 16, 1))
  assert_true(@laws.law_stft_frame_count(100, 16, 8))
  assert_true(@laws.law_rfft_bin_count(2))
  assert_true(@laws.law_rfft_bin_count(1000000))
  assert_true(@laws.law_hop_positive(16, 1))
  assert_true(@laws.law_hop_positive(16, 16))
  assert_true(@laws.law_resample_ratio_pos(0, 1, 1))
  assert_true(@laws.law_resample_ratio_pos(100000, 1000, 1))
  assert_true(@laws.law_haar_even_len(1))
  assert_true(@laws.law_haar_even_len(1000000))
}
