name = "moonbitstack/moondsp"

version = "0.1.0"

readme = "README.md"

repository = "https://github.com/moonbitstack/moondsp"

license = "Apache-2.0"

keywords = [
  "dsp",
  "signal-processing",
  "fft",
  "stft",
  "filter",
  "mfcc",
  "wavelet",
  "moonbit",
]

description = "1D/2D digital signal processing: window functions, FIR/IIR/Biquad/SOS filters, filtfilt, STFT/ISTFT, Welch PSD, polyphase resampling, Mel/MFCC and Haar DWT."

source = "src"

import {
  "moonbitstack/moonvec@0.2.1",
  "moonbitstack/moonmath@0.4.0",
  "moonbitstack/moonnum@0.4.2",
}
