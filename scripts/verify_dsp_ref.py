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

    # 4. Windows (flattop, bartlett, gaussian), find_peaks, and medfilt
    ft = signal.windows.flattop(17, sym=True)
    ba = signal.windows.bartlett(9, sym=True)
    ga = signal.windows.gaussian(9, std=2.0, sym=True)
    assert abs(ft[8] - 1.0) < 1e-5 and abs(ba[4] - 1.0) < 1e-12 and abs(ga[4] - 1.0) < 1e-12
    wave = np.array([0.0, 1.0, 3.0, 1.0, 0.0, 0.5, 2.0, 0.5, 0.0])
    peaks, _ = signal.find_peaks(wave, height=1.5, distance=2, prominence=1.0)
    assert peaks.tolist() == [2, 6]
    mf = signal.medfilt([1.0, 1.0, 100.0, 1.0, 1.0], kernel_size=3)
    assert abs(mf[2] - 1.0) < 1e-12
    print(
        "verify_dsp_ref OK:"
        f" hann[1]={hann[1]:.10f}"
        f" kaiser[0]={kaiser[0]:.10f}"
        f" sos0={sos[0].tolist()}"
        f" y_filt[10]={y_filt[10]:.10f}"
        f" y_ff[16]={y_ff[16]:.10f}"
        f" stft_rec_err={rec_err:.2e}"
        f" peaks={peaks.tolist()}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
