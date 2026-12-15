---
name: moondsp
description: "1D/2D DSP in MoonBit: windows, Butterworth/Biquad/SOS filters, STFT/ISTFT, Welch PSD, polyphase resampling, Mel/MFCC and Haar DWT."
---

# moondsp

Use `@moondsp` for spectral windows, IIR/FIR filtering, STFT/ISTFT, and acoustic feature extraction.

```moonbit
test "skill_stft_roundtrip" {
  let win = @moondsp.hann(16, periodic=true)
  let sig = Array::make(32, 0.5)
  let frames = @moondsp.stft(sig[:], 16, 8, win[:])
  let rec = @moondsp.istft(frames[:], 16, 8, win[:], length=32)
  assert_eq(rec.length(), 32)
}
```
