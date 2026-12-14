///|
fn main {
  let x : Array[Double] = []
  let pi2 = 2.0 * @math.PI
  for i = 0; i < 64; i = i + 1 {
    let t = i.to_double()
    x.push(@math.sin(pi2 * 0.125 * t))
  }
  let sos = @moondsp.butter_lowpass_sos(2, 0.25)
  let y = @moondsp.sosfilt(sos[:], x[:])
  let win = @moondsp.hann(16, periodic=true)
  let frames = @moondsp.stft(y[:], 16, 8, win[:])
  let rec = @moondsp.istft(frames[:], 16, 8, win[:], length=64)
  let mfccs = @moondsp.mfcc(y[:], 16000.0, 16, 8, 8, 4)
  println(
    "01-dsp-pipeline OK: frames=\{frames.length()}, rec_len=\{rec.length()}, mfcc_frames=\{mfccs.length()}",
  )
}
