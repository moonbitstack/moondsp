<p align="center"><img src="docs/assets/logo.svg" width="104" alt="moondsp logo"></p>

# moondsp

One-dimensional signal processing for MoonBit: spectral windows, FIR/IIR/Biquad/SOS filters, zero-phase filtering, STFT and ISTFT, periodogram and Welch PSD, polyphase resampling, Mel/MFCC acoustic features, YIN pitch estimation and Haar wavelets. A small `laws` package holds machine-checked bounds for frame counts, bin counts, hop lengths, resampling lengths and Haar splitting.

<p><a href="https://moonbitstack.github.io/moondsp/">Homepage</a> · <a href="https://moonbitstack.github.io/moondsp/guide.html">Guide</a> · <a href="https://moonbitstack.github.io/moondsp/api.html">API reference</a> · <a href="https://mooncakes.io/docs/moonbitstack/moondsp">mooncakes</a></p>

## Install

```sh
moon add moonbitstack/moondsp
```

Import the root package for the common calls, or import a sub-package when you need the full toolbox:

| Package | Role | Highlights |
|:--|:--|:--|
| `moonbitstack/moondsp` | Root facade | `hann`, `hamming`, `kaiser`, `butter_lowpass_sos`, `sosfilt`, `filtfilt_sos`, `stft`, `istft`, `mfcc` |
| `moonbitstack/moondsp/window` | Spectral windows | `WindowKind`: Hann, Hamming, Blackman, BlackmanHarris, Kaiser, Tukey, Custom |
| `moonbitstack/moondsp/filter` | Time-domain filters | `firwin_lowpass`, `biquad_lowpass`, `biquad_highpass`, `biquad_bandpass`, `butter_lowpass_sos`, `lfilter`, `sosfilt`, `filtfilt_sos`, `convolve`, `correlate`, `SosSection` |
| `moonbitstack/moondsp/spectral` | Spectra and rates | `stft`, `istft`, `periodogram`, `welch`, `hilbert_envelope`, `resample_poly` |
| `moonbitstack/moondsp/acoustic` | Acoustic features | `hz_to_mel`, `mel_to_hz`, `mel_filterbank`, `melspectrogram`, `mfcc`, `delta`, `yin_pitch`, `dwt_haar`, `idwt_haar`, `dwt2_haar` |
| `moonbitstack/moondsp/laws` | Machine-checked bounds | `law_stft_frame_count`, `law_rfft_bin_count`, `law_hop_positive`, `law_resample_ratio_pos`, `law_haar_even_len` |

Every package builds on all four targets: `wasm`, `wasm-gc`, `js` and `native`.

## Quick start

```moonbit
test "readme_quick_start" {
  let sr = 16000.0
  let pi2 = 2.0 * 3.141592653589793
  let x : Array[Double] = []
  for i = 0; i < 128; i = i + 1 {
    x.push(@math.sin(pi2 * 250.0 * i.to_double() / sr))
  }
  let sos = @moondsp.butter_lowpass_sos(2, 0.2)
  let y = @moondsp.sosfilt(sos[:], x[:])
  let win = @moondsp.hann(64, periodic=true)
  let frames = @moondsp.stft(y[:], 64, 32, win[:])
  let cepstra = @moondsp.mfcc(y[:], sr, 64, 32, 16, 8)
  assert_eq(y.length(), 128)
  assert_eq(frames.length(), 3)
  assert_eq(cepstra[0].length(), 8)
}
```

## Windows and filters

`window.generate` evaluates any `WindowKind` for `n` samples, symmetric by default and DFT-even with `periodic=true` for spectral work. `filter` turns designs into samples: `firwin_lowpass` returns windowed-sinc taps for `convolve`, `butter_lowpass_sos` returns cascaded `SosSection` records for `sosfilt` or `filtfilt_sos`, and the three `biquad_*` functions build single sections when you want to compose your own cascade.

```moonbit
test "readme_filters" {
  let taps = @filter.firwin_lowpass(31, 0.2, win=@window.WindowKind::Hamming)
  let impulse = Array::make(31, 0.0)
  impulse[15] = 1.0
  let out = @filter.convolve(impulse[:], taps[:])
  assert_eq(out.length(), 61)

  let sos = @filter.butter_lowpass_sos(4, 0.2)
  assert_eq(sos.length(), 2)
  let step = Array::make(64, 1.0)
  let settled = @moondsp.filtfilt_sos(sos[:], step[:])
  assert_true(settled[32] > 0.99)
  let tuned = @filter.biquad_bandpass(0.2, q=2.0)
  assert_true(tuned.a0 == 1.0)
}
```

## Time-frequency and acoustic features

`stft` returns one array of one-sided complex bins per frame; with a periodic Hann window and overlap, `istft` reconstructs the signal. `periodogram` and `welch` return `(frequencies, psd)` pairs, `hilbert_envelope` returns the analytic amplitude, and `resample_poly` changes the rate by any positive `up / down` ratio. On the acoustic side, `melspectrogram` and `mfcc` return one row per frame, `delta` differentiates feature trajectories, and the Haar transforms split a signal or matrix into approximation and detail bands.

```moonbit
test "readme_spectra" {
  let sr = 16000.0
  let pi2 = 2.0 * 3.141592653589793
  let x : Array[Double] = []
  for i = 0; i < 512; i = i + 1 {
    x.push(@math.sin(pi2 * 250.0 * i.to_double() / sr))
  }
  let win = @moondsp.hann(64, periodic=true)
  let frames = @moondsp.stft(x[:], 64, 32, win[:])
  let back = @moondsp.istft(frames[:], 64, 32, win[:], length=512)
  assert_eq(back.length(), 512)
  for i = 64; i < 448; i = i + 1 {
    assert_true((back[i] - x[i]).abs() < 1.0e-9)
  }
  let (freqs, psd) = @spectral.welch(x[:], 64, 32, fs=sr)
  let mut peak = 0
  for k = 1; k < psd.length(); k = k + 1 {
    if psd[k] > psd[peak] {
      peak = k
    }
  }
  assert_true((freqs[peak] - 250.0).abs() < 1.0e-6)
  let resampled = @spectral.resample_poly(x[:], 3, 2)
  assert_eq(resampled.length(), 768)
  let mel = @acoustic.melspectrogram(x[:], sr, 64, 32, 16)
  assert_eq(mel.length(), frames.length())
  let coeffs = @moondsp.mfcc(x[:], sr, 64, 32, 16, 8)
  assert_eq(coeffs[0].length(), 8)
  let (approx, detail) = @acoustic.dwt_haar([1.0, 3.0, 5.0, 7.0][:])
  let restored = @acoustic.idwt_haar(approx[:], detail[:])
  assert_eq(restored.length(), 4)
}
```

## Documentation

- [Homepage](https://moonbitstack.github.io/moondsp/) — overview with a live scope and LED level meters, calibrated rotary dials, window keys, an interactive trace gallery, the signal chain and a closing bench CTA.
- [Guide](https://moonbitstack.github.io/moondsp/guide.html) — seven progressive sections with compilable snippets and real outputs.
- [API reference](https://moonbitstack.github.io/moondsp/api.html) — every public declaration, generated from the package interfaces.
- [Analyzer](https://moonbitstack.github.io/moondsp/analyzer.html) — turn the sample rate, window, filter topology and cutoff live on the bench, hover the scope, log-frequency STFT and Log-Mel/MFCC maps for exact readouts; every trace and heatmap is computed by the compiled library.
- [mooncakes](https://mooncakes.io/docs/moonbitstack/moondsp) — package page.

## Conformance

CI verifies all targets on `ubuntu-26.04`, `macos-26`, and `windows-2025`, and runs a parallel `conformance` job covering `moon prove src/laws` formal invariants, `scripts/verify_dsp_ref.py`, `moon test` conformance suite.

## License

Apache-2.0. See [LICENSE](LICENSE).
