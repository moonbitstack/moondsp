# moondsp

1D/2D digital signal processing in MoonBit: spectral windows, FIR/IIR/Biquad/SOS filters, zero-phase `filtfilt`, STFT/ISTFT, Welch PSD, polyphase resampling, Mel/MFCC, YIN pitch, and Haar DWT.

## Quick Start

```moonbit
test "readme_quick_start" {
  let win = @moondsp.hann(16, periodic=true)
  let sos = @moondsp.butter_lowpass_sos(2, 0.25)
  let x = Array::make(32, 1.0)
  let y = @moondsp.sosfilt(sos[:], x[:])
  let frames = @moondsp.stft(y[:], 16, 8, win[:])
  assert_eq(frames.length(), 3)
}
```

## Conformance

- FFT, windowing, FIR/IIR filter, and STFT invariants proved in `src/laws` (`moon prove src/laws`) and cross-checked against `numpy`/`scipy.signal` (`scripts/verify_dsp_ref.py`).
