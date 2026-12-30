name = "moonbitstack/moondsp"

version = "0.3.0"

readme = "README.md"

repository = "https://github.com/moonbitstack/moondsp"

license = "Apache-2.0"

keywords = [
  "dsp",
  "signal-processing",
  "window",
  "fir",
  "iir",
  "biquad",
  "sos",
  "fft",
  "stft",
  "psd",
  "welch",
  "resample",
  "mel",
  "mfcc",
  "wavelet",
  "filter",
  "scipy",
  "librosa",
  "pywavelets",
  "remez",
  "savgol",
  "lpc",
  "vad",
  "cqt",
]

description = "1D/2D digital signal processing: window functions, FIR/IIR/Biquad/SOS filters, filtfilt, STFT/ISTFT, Welch PSD, polyphase resampling, Mel/MFCC and Haar DWT."

source = "src"

import {
  "moonbitstack/moonvec@0.4.0",
  "moonbitstack/moonmath@0.6.2",
  "moonbitstack/moonnum@0.7.1",
  "moonbitstack/moonknob@0.5.1",
  "moonbitstack/moonward@0.5.1",
}
