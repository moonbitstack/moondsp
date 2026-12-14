#!/usr/bin/env python3
"""Independent Python SciPy/NumPy reference verification for moondsp."""

import numpy as np
from scipy import signal


def main() -> int:
    # 1. Windows
    hann = signal.windows.hann(8, sym=True)
    hamming = signal.windows.hamming(8, sym=True)
    blackman = signal.windows.blackman(8, sym=True)
    kaiser = signal.windows.kaiser(8, beta=4.0, sym=True)
    assert abs(hann[0]) < 1e-12 and abs(hann[3] - hann[4]) < 1e-12
    assert abs(hamming[0] - 0.08) < 1e-12

    # 2. 2nd-order Butterworth lowpass SOS + sosfilt + sosfiltfilt
    sos = signal.butter(2, 0.25, btype="low", output="sos")
    t = np.arange(32, dtype=float)
    x = np.sin(2.0 * np.pi * 0.05 * t) + 0.5 * np.sin(2.0 * np.pi * 0.4 * t)
    y_filt = signal.sosfilt(sos, x)
    y_ff = signal.sosfiltfilt(sos, x)

    # 3. STFT / ISTFT reconstruction check
    f, tt, Zxx = signal.stft(x, fs=1.0, window="hann", nperseg=16, noverlap=8)
    _, x_rec = signal.istft(Zxx, fs=1.0, window="hann", nperseg=16, noverlap=8)
    rec_err = float(np.max(np.abs(x - x_rec[: len(x)])))
    assert rec_err < 1e-10

    print(
        "verify_dsp_ref OK:"
        f" hann[1]={hann[1]:.10f}"
        f" kaiser[0]={kaiser[0]:.10f}"
        f" sos0={sos[0].tolist()}"
        f" y_filt[10]={y_filt[10]:.10f}"
        f" y_ff[16]={y_ff[16]:.10f}"
        f" stft_rec_err={rec_err:.2e}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
