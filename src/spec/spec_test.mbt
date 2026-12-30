///|
test "DspConfig resolves with moonknob precedence and validates invariants" {
  let base = @spec.DspConfig::new(
    sample_rate=48000.0,
    n_fft=1024,
    hop_length=256,
  )
  let cfg = @spec.DspConfig::resolve(base~, hop_length=512)
  assert_eq(cfg.sample_rate, 48000.0)
  assert_eq(cfg.n_fft, 1024)
  assert_eq(cfg.hop_length, 512)
  cfg.validate()

  let bad_sr = @spec.DspConfig::new(sample_rate=-1.0)
  let mut caught_sr = false
  bad_sr.validate() catch {
    err => {
      caught_sr = true
      assert_eq(
        @moonward.ErrorClassified::error_class(err),
        @moonward.ErrorClass::Refused,
      )
    }
  }
  assert_true(caught_sr)

  let mut caught_cut = false
  @spec.require_cutoff(1.2) catch {
    err => {
      caught_cut = true
      assert_true(err.message().contains("cutoff"))
    }
  }
  assert_true(caught_cut)
}
