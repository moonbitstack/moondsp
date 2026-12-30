// Pure zero-implementation root facade re-exporting core DSP entry points.

///|
pub using @spec {type DspConfig, type Refused, trait StreamProcessor}

///|
pub using @window {hann, hamming, kaiser}

///|
pub using @filter {butter_lowpass_sos, butter_sos, sosfilt, filtfilt_sos}

///|
pub using @spectral {stft, istft, find_peaks}

///|
pub using @acoustic {mfcc, cqt, lpc}

///|
pub using @wavelet {dwt, idwt}
