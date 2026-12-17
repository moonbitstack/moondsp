---
name: moondsp
description: "1D/2D DSP in MoonBit: spectral windows, FIR/IIR/Biquad/SOS filters, zero-phase filtfilt, STFT/ISTFT, Welch PSD, polyphase resampling, Mel/MFCC, YIN pitch and Haar wavelets."
---

# moondsp

Use `@moondsp` for spectral windows, FIR/IIR filtering, STFT/ISTFT, spectral density, polyphase resampling and acoustic feature extraction. Every stage takes and returns plain `Array[Double]` values; complex STFT bins are `@moonnum.Complex`.

## Filter a signal and rebuild its frames

```moonbit
test "skill_stft_roundtrip" {
  let win = @moondsp.hann(32, periodic=true)
  let sos = @moondsp.butter_lowpass_sos(2, 0.25)
  let sig : Array[Double] = []
  for i = 0; i < 128; i = i + 1 {
    sig.push(@math.sin(2.0 * 3.141592653589793 * 250.0 * i.to_double() / 16000.0))
  }
  let y = @moondsp.sosfilt(sos[:], sig[:])
  let frames = @moondsp.stft(y[:], 32, 16, win[:])
  let rec = @moondsp.istft(frames[:], 32, 16, win[:], length=128)
  assert_eq(rec.length(), 128)
}
```

## Extract acoustic features and wavelet bands

```moonbit
test "skill_features" {
  let x = Array::make(256, 0.25)
  let coeffs = @moondsp.mfcc(x[:], 16000.0, 64, 32, 16, 8)
  assert_eq(coeffs.length(), 7)
  assert_eq(coeffs[0].length(), 8)
  let taps = @filter.firwin_lowpass(15, 0.2, win=@window.WindowKind::Hamming)
  assert_eq(taps.length(), 15)
  let (approx, detail) = @acoustic.dwt_haar([1.0, 3.0, 5.0, 7.0][:])
  let restored = @acoustic.idwt_haar(approx[:], detail[:])
  assert_eq(restored.length(), 4)
  let env = @spectral.hilbert_envelope(x[:])
  assert_eq(env.length(), 256)
}
```

## Conventions worth knowing

- `cutoff_norm` in `butter_lowpass_sos`, `firwin_lowpass` and `biquad_*` is a fraction of Nyquist in `(0, 1)`.
- Use `periodic=true` on windows before `stft` / `melspectrogram`; leave it `false` (default) for filter design.
- `filtfilt_sos` runs forward then backward with zero initial state; use `sosfilt` for causal streaming output.
- `istft` needs a COLA window and matching hop; non-negative `length` trims the result.
- The `laws` package exposes the proved frame, bin, hop, resampling and Haar bounds as plain `Bool` functions.
