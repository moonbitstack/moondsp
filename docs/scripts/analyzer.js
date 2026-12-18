// Bench page renderer. The compiled engine returns JSON; this file only maps
// values to coordinates and colours. No DSP stage is reimplemented here.

const statusEl = document.getElementById("engine-status");
const scopeCanvas = document.getElementById("scope-canvas");
const spectrogramCanvas = document.getElementById("spectrogram-canvas");
const featuresCanvas = document.getElementById("features-canvas");

const params = { sr: 16000, cutoff: 2000, window: 0, filter: 1, signal: 0 };
const WINDOW_NAMES = ["Hann", "Hamming", "Blackman"];
const F_MIN = 40;
const SCOPE_PAD = { l: 44, r: 16, t: 31, b: 28 };
const SPEC_PAD = { l: 52, r: 16, t: 31, b: 28 };
const FEAT_PAD = { l: 46, r: 16, t: 31, b: 28 };

const hover = { scope: null, spectrum: null, features: null };
let featureMode = "mel";
let payload = null;
let engine = null;
let scheduleTimer = 0;
let resizeFrame = 0;

function readPalette() {
  const style = getComputedStyle(document.documentElement);
  const token = (name) => style.getPropertyValue(name).trim();
  return {
    grid: token("--canvas-grid"),
    gridStrong: token("--canvas-grid-strong"),
    raw: token("--canvas-raw"),
    trace: token("--canvas-trace"),
    glow: token("--canvas-glow"),
    text: token("--canvas-text"),
    map: [
      token("--canvas-map-0"),
      token("--canvas-map-1"),
      token("--canvas-map-2"),
    ],
    warm: token("--canvas-map-warm"),
  };
}

function parseColor(text) {
  if (!text) return [128, 128, 128];
  const raw = text.trim();
  if (raw.startsWith("#")) {
    const hex = raw.slice(1);
    if (hex.length === 3) {
      return [0, 1, 2].map((i) => parseInt(hex[i] + hex[i], 16));
    }
    return [0, 2, 4].map((i) => parseInt(hex.slice(i, i + 2), 16));
  }
  const match = raw.match(/rgba?\(([^)]+)\)/);
  if (!match) return [128, 128, 128];
  const parts = match[1].split(/[,\s/]+/).filter(Boolean).map(Number);
  return [parts[0] || 0, parts[1] || 0, parts[2] || 0];
}

function mix(a, b, t) {
  return [
    Math.round(a[0] + (b[0] - a[0]) * t),
    Math.round(a[1] + (b[1] - a[1]) * t),
    Math.round(a[2] + (b[2] - a[2]) * t),
  ];
}

function rampColor(t, colors) {
  const clamped = Math.max(0, Math.min(1, t));
  if (clamped < 0.5) return mix(colors[0], colors[1], clamped * 2);
  return mix(colors[1], colors[2], (clamped - 0.5) * 2);
}

function fitCanvas(canvas) {
  const rect = canvas.getBoundingClientRect();
  const width = Math.max(1, Math.round(rect.width));
  const height = Math.max(1, Math.round(rect.height));
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  const targetW = Math.round(width * dpr);
  const targetH = Math.round(height * dpr);
  if (canvas.width !== targetW || canvas.height !== targetH) {
    canvas.width = targetW;
    canvas.height = targetH;
  }
  const ctx = canvas.getContext("2d");
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return { ctx, w: width, h: height };
}

function setProbe(id, text) {
  const el = document.getElementById(id);
  if (el && el.textContent !== text) el.textContent = text;
}

function clearStage(ctx, w, h) {
  ctx.clearRect(0, 0, w, h);
}

function messageStage(ctx, w, h, pal, text) {
  ctx.save();
  ctx.fillStyle = pal.text;
  ctx.font = "500 11px 'IBM Plex Mono', monospace";
  ctx.textAlign = "center";
  ctx.textBaseline = "middle";
  ctx.fillText(text, w / 2, h / 2);
  ctx.restore();
}

function frameTicks(ctx, x, y, w, h, pal, cols, rows) {
  ctx.save();
  ctx.strokeStyle = pal.gridStrong;
  ctx.lineWidth = 1;
  const sub = 5;
  for (let i = 0; i <= cols * sub; i += 1) {
    const tx = Math.round(x + (w * i) / (cols * sub)) + 0.5;
    const len = i % sub === 0 ? 7 : 3;
    ctx.beginPath();
    ctx.moveTo(tx, y);
    ctx.lineTo(tx, y + len);
    ctx.moveTo(tx, y + h);
    ctx.lineTo(tx, y + h - len);
    ctx.stroke();
  }
  for (let i = 0; i <= rows * sub; i += 1) {
    const ty = Math.round(y + (h * i) / (rows * sub)) + 0.5;
    const len = i % sub === 0 ? 7 : 3;
    ctx.beginPath();
    ctx.moveTo(x, ty);
    ctx.lineTo(x + len, ty);
    ctx.moveTo(x + w, ty);
    ctx.lineTo(x + w - len, ty);
    ctx.stroke();
  }
  ctx.restore();
}

function strokeTrace(ctx, values, x0, w, mid, h, scale, color, width, glowColor, glowBlur, alpha) {
  if (!values || values.length < 2) return;
  ctx.beginPath();
  for (let i = 0; i < values.length; i += 1) {
    const x = x0 + (w * i) / (values.length - 1);
    const y = mid - (values[i] / scale) * (h / 2);
    if (i === 0) ctx.moveTo(x, y);
    else ctx.lineTo(x, y);
  }
  ctx.globalAlpha = alpha === undefined ? 1 : alpha;
  ctx.strokeStyle = color;
  ctx.lineWidth = width;
  ctx.lineJoin = "round";
  ctx.lineCap = "round";
  ctx.shadowColor = glowColor || "transparent";
  ctx.shadowBlur = glowColor ? glowBlur || 10 : 0;
  ctx.stroke();
  ctx.shadowBlur = 0;
  ctx.globalAlpha = 1;
}

function drawScope(scope, pal) {
  const { ctx, w, h } = fitCanvas(scopeCanvas);
  clearStage(ctx, w, h);
  if (!scope) {
    messageStage(ctx, w, h, pal, "COMPILED ENGINE NOT LOADED");
    setProbe("scope-probe", "Point at the trace");
    return;
  }
  const pad = SCOPE_PAD;
  const pw = Math.max(10, w - pad.l - pad.r);
  const ph = Math.max(10, h - pad.t - pad.b);
  const raw = scope.time || [];
  const filtered = scope.filtered || [];
  let peak = 0.001;
  for (const v of raw) peak = Math.max(peak, Math.abs(v));
  for (const v of filtered) peak = Math.max(peak, Math.abs(v));
  const scale = peak * 1.1;
  const mid = pad.t + ph / 2;

  // Graticule.
  ctx.save();
  ctx.strokeStyle = pal.grid;
  ctx.lineWidth = 1;
  for (let i = 0; i <= 10; i += 1) {
    const gx = Math.round(pad.l + (pw * i) / 10) + 0.5;
    ctx.beginPath();
    ctx.moveTo(gx, pad.t);
    ctx.lineTo(gx, pad.t + ph);
    ctx.stroke();
  }
  for (let i = 0; i <= 8; i += 1) {
    const gy = Math.round(pad.t + (ph * i) / 8) + 0.5;
    ctx.beginPath();
    ctx.moveTo(pad.l, gy);
    ctx.lineTo(pad.l + pw, gy);
    ctx.stroke();
  }
  ctx.strokeStyle = pal.gridStrong;
  ctx.beginPath();
  ctx.moveTo(pad.l + pw / 2, pad.t);
  ctx.lineTo(pad.l + pw / 2, pad.t + ph);
  ctx.moveTo(pad.l, mid);
  ctx.lineTo(pad.l + pw, mid);
  ctx.stroke();
  ctx.strokeRect(pad.l + 0.5, pad.t + 0.5, pw - 1, ph - 1);
  frameTicks(ctx, pad.l, pad.t, pw, ph, pal, 10, 8);
  ctx.restore();

  // Trigger marker on the top edge.
  ctx.save();
  ctx.fillStyle = pal.warm;
  ctx.globalAlpha = 0.78;
  ctx.beginPath();
  ctx.moveTo(pad.l + pw / 2, pad.t);
  ctx.lineTo(pad.l + pw / 2 - 4, pad.t + 7);
  ctx.lineTo(pad.l + pw / 2 + 4, pad.t + 7);
  ctx.closePath();
  ctx.fill();
  ctx.restore();

  // Traces.
  ctx.save();
  strokeTrace(ctx, raw, pad.l, pw, mid, ph, scale, pal.raw, 1.05, null, 0, 0.78);
  strokeTrace(ctx, filtered, pad.l, pw, mid, ph, scale, pal.trace, 4.4, null, 0, 0.14);
  strokeTrace(ctx, filtered, pad.l, pw, mid, ph, scale, pal.trace, 1.85, pal.glow, 13, 1);
  ctx.restore();

  // Hover cursor and per-channel values.
  let probeText = "Point at the trace";
  if (hover.scope) {
    const hx = hover.scope.x;
    const hy = hover.scope.y;
    if (hx >= pad.l && hx <= pad.l + pw && hy >= pad.t && hy <= pad.t + ph) {
      const idx = Math.min(
        raw.length - 1,
        Math.max(0, Math.round(((hx - pad.l) / pw) * (raw.length - 1))),
      );
      const px = pad.l + (pw * idx) / (raw.length - 1);
      const rawVal = raw[idx] || 0;
      const filtVal = filtered[idx] || 0;
      const ry = mid - (rawVal / scale) * (ph / 2);
      const fy = mid - (filtVal / scale) * (ph / 2);
      ctx.save();
      ctx.strokeStyle = pal.warm;
      ctx.globalAlpha = 0.62;
      ctx.lineWidth = 1;
      ctx.setLineDash([4, 4]);
      ctx.beginPath();
      ctx.moveTo(Math.round(px) + 0.5, pad.t);
      ctx.lineTo(Math.round(px) + 0.5, pad.t + ph);
      ctx.stroke();
      ctx.setLineDash([]);
      ctx.globalAlpha = 1;
      ctx.fillStyle = pal.raw;
      ctx.beginPath();
      ctx.arc(px, ry, 2.8, 0, Math.PI * 2);
      ctx.fill();
      ctx.fillStyle = pal.trace;
      ctx.shadowColor = pal.glow;
      ctx.shadowBlur = 10;
      ctx.beginPath();
      ctx.arc(px, fy, 3, 0, Math.PI * 2);
      ctx.fill();
      ctx.restore();
      const ms = (idx / (scope.sr || 1)) * 1000;
      probeText =
        "t " +
        ms.toFixed(2) +
        " ms · CH1 " +
        rawVal.toFixed(3) +
        " · CH2 " +
        filtVal.toFixed(3);
    }
  }
  setProbe("scope-probe", probeText);

  // Axis scale and time division labels.
  ctx.save();
  ctx.fillStyle = pal.text;
  ctx.font = "500 9px 'IBM Plex Mono', monospace";
  ctx.textAlign = "right";
  ctx.textBaseline = "middle";
  ctx.fillText("+" + scale.toFixed(1), pad.l - 6, pad.t + 2);
  ctx.fillText("0", pad.l - 6, mid);
  ctx.fillText("-" + scale.toFixed(1), pad.l - 6, pad.t + ph - 2);
  const duration = (raw.length / (scope.sr || 1)) * 1000;
  ctx.textBaseline = "top";
  ctx.textAlign = "left";
  ctx.fillText("0 ms", pad.l, pad.t + ph + 8);
  ctx.textAlign = "center";
  ctx.fillText(
    (duration / 10).toFixed(2) + " ms/div",
    pad.l + pw / 2,
    pad.t + ph + 8,
  );
  ctx.textAlign = "right";
  ctx.fillText(duration.toFixed(1) + " ms", pad.l + pw, pad.t + ph + 8);
  ctx.restore();
}

function freqNorm(freq, sr) {
  const fmax = Math.max(100, sr / 2);
  const clamped = Math.min(fmax, Math.max(F_MIN, freq));
  return Math.log(clamped / F_MIN) / Math.log(fmax / F_MIN);
}

function freqToY(freq, sr, top, height) {
  return top + height - freqNorm(freq, sr) * height;
}

function yToFreq(y, sr, top, height) {
  const fmax = Math.max(100, sr / 2);
  const t = 1 - (y - top) / height;
  return F_MIN * Math.pow(fmax / F_MIN, Math.max(0, Math.min(1, t)));
}

function formatHz(v) {
  if (v >= 1000) {
    const k = v / 1000;
    return (k >= 10 ? k.toFixed(0) : k.toFixed(k % 1 === 0 ? 0 : 1)) + "k";
  }
  return Math.round(v) + "";
}

function sampleSpectrogram(scope, frame, freq) {
  const mat = scope.stft;
  const frames = mat.length;
  const bins = mat[0].length;
  const f = Math.min(frames - 1, Math.max(0, frame));
  const binPos = (freq * (scope.nFft || 256)) / (scope.sr || 1);
  const b0 = Math.min(bins - 1, Math.max(0, Math.floor(binPos)));
  const b1 = Math.min(bins - 1, b0 + 1);
  const frac = Math.max(0, Math.min(1, binPos - b0));
  return mat[f][b0] * (1 - frac) + mat[f][b1] * frac;
}

function drawSpectrogram(scope, pal) {
  const { ctx, w, h } = fitCanvas(spectrogramCanvas);
  clearStage(ctx, w, h);
  if (!scope || !scope.stft || scope.stft.length === 0) {
    messageStage(ctx, w, h, pal, "COMPILED ENGINE NOT LOADED");
    setProbe("spectrum-probe", "Point at the map");
    return;
  }
  const mat = scope.stft;
  const frames = mat.length;
  const bins = mat[0].length;
  const sr = scope.sr || 16000;
  const nyq = Math.max(100, sr / 2);
  const pad = SPEC_PAD;
  const pw = Math.max(10, w - pad.l - pad.r);
  const ph = Math.max(10, h - pad.t - pad.b);

  let max = 1e-9;
  for (const row of mat) {
    for (const v of row) {
      if (v > max) max = v;
    }
  }
  const colors = pal.map.map(parseColor);
  const rows = Math.max(120, Math.min(260, Math.round(ph * 1.05)));
  const off = document.createElement("canvas");
  off.width = frames;
  off.height = rows;
  const octx = off.getContext("2d");
  const img = octx.createImageData(frames, rows);
  for (let r = 0; r < rows; r += 1) {
    const t = 1 - r / (rows - 1);
    const freq = F_MIN * Math.pow(nyq / F_MIN, t);
    const binPos = (freq * (scope.nFft || 256)) / sr;
    const b0 = Math.min(bins - 1, Math.max(0, Math.floor(binPos)));
    const b1 = Math.min(bins - 1, b0 + 1);
    const frac = Math.max(0, Math.min(1, binPos - b0));
    for (let f = 0; f < frames; f += 1) {
      const mag = mat[f][b0] * (1 - frac) + mat[f][b1] * frac;
      const rel = Math.max(mag / max, 1e-6);
      const db = 20 * Math.log10(rel);
      const v = Math.max(0, Math.min(1, (db + 48) / 48));
      const rgb = rampColor(v, colors);
      const idx = (r * frames + f) * 4;
      img.data[idx] = rgb[0];
      img.data[idx + 1] = rgb[1];
      img.data[idx + 2] = rgb[2];
      img.data[idx + 3] = 255;
    }
  }
  octx.putImageData(img, 0, 0);

  ctx.save();
  ctx.imageSmoothingEnabled = true;
  ctx.drawImage(off, pad.l, pad.t, pw, ph);

  // Log-frequency graticule.
  ctx.lineWidth = 1;
  ctx.strokeStyle = pal.grid;
  for (const f of [100, 250, 500, 1000, 2000, 4000, 8000]) {
    if (f > nyq) continue;
    const gy = Math.round(freqToY(f, sr, pad.t, ph)) + 0.5;
    ctx.beginPath();
    ctx.moveTo(pad.l, gy);
    ctx.lineTo(pad.l + pw, gy);
    ctx.stroke();
  }
  for (let i = 1; i < 4; i += 1) {
    const gx = Math.round(pad.l + (pw * i) / 4) + 0.5;
    ctx.beginPath();
    ctx.moveTo(gx, pad.t);
    ctx.lineTo(gx, pad.t + ph);
    ctx.stroke();
  }
  ctx.strokeStyle = pal.gridStrong;
  ctx.strokeRect(pad.l + 0.5, pad.t + 0.5, pw - 1, ph - 1);

  // Cutoff marker.
  const cutoffY = freqToY(scope.cutoffHz, sr, pad.t, ph);
  ctx.strokeStyle = pal.warm;
  ctx.lineWidth = 1.2;
  ctx.setLineDash([5, 4]);
  ctx.beginPath();
  ctx.moveTo(pad.l, cutoffY);
  ctx.lineTo(pad.l + pw, cutoffY);
  ctx.stroke();
  ctx.setLineDash([]);
  ctx.fillStyle = pal.warm;
  ctx.font = "600 9px 'IBM Plex Mono', monospace";
  ctx.textAlign = "right";
  const labelBelow = cutoffY < pad.t + 16;
  ctx.textBaseline = labelBelow ? "top" : "bottom";
  ctx.fillText(
    "cutoff " + Math.round(scope.cutoffHz) + " Hz",
    pad.l + pw - 5,
    labelBelow ? cutoffY + 4 : cutoffY - 4,
  );

  // Hover probe.
  let probeText = "Point at the map";
  if (hover.spectrum) {
    const hx = hover.spectrum.x;
    const hy = hover.spectrum.y;
    if (hx >= pad.l && hx <= pad.l + pw && hy >= pad.t && hy <= pad.t + ph) {
      const frame = Math.min(
        frames - 1,
        Math.max(0, Math.floor(((hx - pad.l) / pw) * frames)),
      );
      const freq = yToFreq(hy, sr, pad.t, ph);
      const mag = sampleSpectrogram(scope, frame, freq);
      const db = 20 * Math.log10(Math.max(mag / max, 1e-6));
      const cx = pad.l + ((frame + 0.5) / frames) * pw;
      ctx.strokeStyle = pal.warm;
      ctx.globalAlpha = 0.68;
      ctx.lineWidth = 1;
      ctx.setLineDash([3, 4]);
      ctx.beginPath();
      ctx.moveTo(Math.round(cx) + 0.5, pad.t);
      ctx.lineTo(Math.round(cx) + 0.5, pad.t + ph);
      ctx.moveTo(pad.l, Math.round(hy) + 0.5);
      ctx.lineTo(pad.l + pw, Math.round(hy) + 0.5);
      ctx.stroke();
      ctx.setLineDash([]);
      ctx.globalAlpha = 1;
      probeText =
        "frame " +
        frame +
        " · " +
        Math.round(freq) +
        " Hz · " +
        (db <= -48 ? "below -48 dB" : db.toFixed(1) + " dB");
    }
  }
  setProbe("spectrum-probe", probeText);

  // Axes.
  ctx.fillStyle = pal.text;
  ctx.font = "500 9px 'IBM Plex Mono', monospace";
  ctx.textAlign = "right";
  ctx.textBaseline = "middle";
  for (const f of [100, 250, 500, 1000, 2000, 4000, 8000]) {
    if (f > nyq) continue;
    const gy = freqToY(f, sr, pad.t, ph);
    ctx.fillText(formatHz(f), pad.l - 6, gy);
  }
  ctx.textBaseline = "top";
  ctx.textAlign = "left";
  ctx.fillText("frame 0", pad.l, pad.t + ph + 8);
  ctx.textAlign = "center";
  ctx.fillText(bins + " bins", pad.l + pw / 2, pad.t + ph + 8);
  ctx.textAlign = "right";
  ctx.fillText("frame " + frames, pad.l + pw, pad.t + ph + 8);
  ctx.restore();
}

function drawFeatures(scope, pal) {
  const { ctx, w, h } = fitCanvas(featuresCanvas);
  clearStage(ctx, w, h);
  if (!scope) {
    messageStage(ctx, w, h, pal, "COMPILED ENGINE NOT LOADED");
    setProbe("feature-probe", "Point at the map");
    return;
  }
  const mat = featureMode === "mel" ? scope.mel : scope.mfcc;
  if (!mat || mat.length === 0) return;
  const frames = mat.length;
  const dim = mat[0].length;
  const pad = FEAT_PAD;
  const pw = Math.max(10, w - pad.l - pad.r);
  const ph = Math.max(10, h - pad.t - pad.b);

  const flat = [];
  for (const row of mat) {
    for (let j = 0; j < dim; j += 1) flat.push(row[j]);
  }
  flat.sort((a, b) => a - b);
  const lowIndex = Math.floor((flat.length - 1) * 0.05);
  const highIndex = Math.ceil((flat.length - 1) * 0.95);
  const min = flat[lowIndex];
  const max = flat[highIndex];
  const span = max - min;
  const colors = pal.map.map(parseColor);

  const off = document.createElement("canvas");
  off.width = frames;
  off.height = dim;
  const octx = off.getContext("2d");
  const img = octx.createImageData(frames, dim);
  for (let f = 0; f < frames; f += 1) {
    const row = mat[f];
    for (let j = 0; j < dim; j += 1) {
      const t = span > 1e-12 ? (row[j] - min) / span : 0.5;
      const rgb = rampColor(t, colors);
      const imageRow = featureMode === "mel" ? dim - 1 - j : j;
      const idx = (imageRow * frames + f) * 4;
      img.data[idx] = rgb[0];
      img.data[idx + 1] = rgb[1];
      img.data[idx + 2] = rgb[2];
      img.data[idx + 3] = 255;
    }
  }
  octx.putImageData(img, 0, 0);

  ctx.save();
  ctx.imageSmoothingEnabled = false;
  ctx.drawImage(off, pad.l, pad.t, pw, ph);
  ctx.imageSmoothingEnabled = true;

  // Grid and border.
  ctx.strokeStyle = pal.grid;
  ctx.lineWidth = 1;
  for (let i = 1; i < 4; i += 1) {
    const gx = Math.round(pad.l + (pw * i) / 4) + 0.5;
    ctx.beginPath();
    ctx.moveTo(gx, pad.t);
    ctx.lineTo(gx, pad.t + ph);
    ctx.stroke();
  }
  ctx.strokeStyle = pal.gridStrong;
  ctx.strokeRect(pad.l + 0.5, pad.t + 0.5, pw - 1, ph - 1);

  // Hover probe and cell highlight.
  let probeText = "Point at the map";
  if (hover.features) {
    const hx = hover.features.x;
    const hy = hover.features.y;
    if (hx >= pad.l && hx <= pad.l + pw && hy >= pad.t && hy <= pad.t + ph) {
      const frame = Math.min(
        frames - 1,
        Math.max(0, Math.floor(((hx - pad.l) / pw) * frames)),
      );
      const yNorm = (hy - pad.t) / ph;
      const j =
        featureMode === "mel"
          ? Math.min(dim - 1, Math.floor((1 - yNorm) * dim))
          : Math.min(dim - 1, Math.floor(yNorm * dim));
      const value = mat[frame][j];
      const cx = pad.l + ((frame + 0.5) / frames) * pw;
      const cy =
        featureMode === "mel"
          ? pad.t + (1 - (j + 0.5) / dim) * ph
          : pad.t + ((j + 0.5) / dim) * ph;
      ctx.strokeStyle = pal.warm;
      ctx.lineWidth = 1.2;
      ctx.strokeRect(
        pad.l + (frame / frames) * pw + 0.5,
        featureMode === "mel"
          ? pad.t + (1 - (j + 1) / dim) * ph + 0.5
          : pad.t + (j / dim) * ph + 0.5,
        pw / frames,
        ph / dim,
      );
      ctx.globalAlpha = 0.6;
      ctx.setLineDash([3, 4]);
      ctx.beginPath();
      ctx.moveTo(Math.round(cx) + 0.5, pad.t);
      ctx.lineTo(Math.round(cx) + 0.5, pad.t + ph);
      ctx.moveTo(pad.l, Math.round(cy) + 0.5);
      ctx.lineTo(pad.l + pw, Math.round(cy) + 0.5);
      ctx.stroke();
      ctx.setLineDash([]);
      ctx.globalAlpha = 1;
      probeText =
        "frame " +
        frame +
        " · " +
        (featureMode === "mel" ? "m" : "c") +
        j +
        " · " +
        value.toFixed(2);
    }
  }
  setProbe("feature-probe", probeText);

  // Axis labels.
  ctx.fillStyle = pal.text;
  ctx.font = "500 9px 'IBM Plex Mono', monospace";
  ctx.textAlign = "right";
  ctx.textBaseline = "middle";
  const topLabel = featureMode === "mel" ? "m" + (dim - 1) : "c0";
  const midLabel = featureMode === "mel" ? "m" + Math.floor(dim / 2) : "c" + Math.floor(dim / 2);
  const bottomLabel = featureMode === "mel" ? "m0" : "c" + (dim - 1);
  ctx.fillText(topLabel, pad.l - 6, pad.t + 4);
  ctx.fillText(midLabel, pad.l - 6, pad.t + ph / 2);
  ctx.fillText(bottomLabel, pad.l - 6, pad.t + ph - 4);
  ctx.textBaseline = "top";
  ctx.textAlign = "left";
  ctx.fillText("frame 0", pad.l, pad.t + ph + 8);
  ctx.textAlign = "center";
  ctx.fillText(
    dim + (featureMode === "mel" ? " bands" : " coeffs"),
    pad.l + pw / 2,
    pad.t + ph + 8,
  );
  ctx.textAlign = "right";
  ctx.fillText("frame " + frames, pad.l + pw, pad.t + ph + 8);
  ctx.restore();
}

function drawAll() {
  const pal = readPalette();
  drawScope(payload, pal);
  drawSpectrogram(payload, pal);
  drawFeatures(payload, pal);
}

function updateReadouts() {
  if (!payload) return;
  const windowName = payload.window || WINDOW_NAMES[0];
  const cell = (id, text) => {
    const el = document.getElementById(id);
    if (el) el.textContent = text;
  };
  cell("cell-engine", "Live · js");
  cell("cell-sr", Math.round(payload.sr) + " Hz");
  cell(
    "cell-cutoff",
    Math.round(payload.cutoffHz) + " Hz · " + payload.cutoffNorm.toFixed(4),
  );
  cell("cell-stages", windowName + " · " + payload.filter);
  cell("cell-stft", payload.nFrames + "f · " + payload.stft[0].length + " bins");
  cell("scope-readout", payload.nSamples + " samples · " + payload.nFrames + " frames");
  cell("peak-readout", "Peak " + Math.round(payload.peakHz) + " Hz");
  cell(
    "filter-note",
    payload.filter === "FIR"
      ? "FIR · 65 taps · Hamming"
      : "IIR · 4th-order Butterworth SOS",
  );
  cell("cutoff-note", "Cutoff " + Math.round(payload.cutoffHz) + " Hz");
  cell(
    "feature-note",
    featureMode === "mel"
      ? "Log-Mel · " + payload.nMels + " bands"
      : "MFCC · " + payload.nMfcc + " coefficients",
  );
}

function renderStatus(text, kind) {
  if (!statusEl) return;
  statusEl.textContent = text;
  statusEl.className = "status-lamp " + (kind || "");
}

function updateParamOutputs() {
  const srOut = document.getElementById("sr-output");
  const cutOut = document.getElementById("cutoff-output");
  if (srOut) srOut.textContent = params.sr + " Hz";
  if (cutOut) cutOut.textContent = params.cutoff + " Hz";
}

function runAnalysis() {
  if (!engine) return;
  try {
    const next = JSON.parse(
      engine.analyze(
        params.sr,
        params.cutoff,
        params.window,
        params.filter,
        params.signal,
      ),
    );
    payload = next;
    updateReadouts();
    drawAll();
  } catch (error) {
    renderStatus(
      "Engine error: " + String(error && error.message ? error.message : error),
      "offline",
    );
  }
}

function scheduleAnalysis() {
  window.clearTimeout(scheduleTimer);
  scheduleTimer = window.setTimeout(runAnalysis, 35);
}

function bindSegmented(containerId, attr, onPick) {
  const group = document.getElementById(containerId);
  if (!group) return;
  group.addEventListener("click", (event) => {
    const button = event.target.closest("button[" + attr + "]");
    if (!button || !group.contains(button)) return;
    group.querySelectorAll("button[" + attr + "]").forEach((other) => {
      other.setAttribute("aria-pressed", String(other === button));
    });
    onPick(button.getAttribute(attr));
  });
}

bindSegmented("signal-keys", "data-signal", (value) => {
  params.signal = Number(value);
  scheduleAnalysis();
});
bindSegmented("window-keys", "data-window", (value) => {
  params.window = Number(value);
  scheduleAnalysis();
});
bindSegmented("filter-keys", "data-filter", (value) => {
  params.filter = Number(value);
  scheduleAnalysis();
});
bindSegmented("feature-keys", "data-feature", (value) => {
  featureMode = value;
  updateReadouts();
  drawAll();
});

const srInput = document.getElementById("sr-input");
const cutoffInput = document.getElementById("cutoff-input");
if (srInput) {
  srInput.addEventListener("input", () => {
    params.sr = Number(srInput.value);
    updateParamOutputs();
    scheduleAnalysis();
  });
}
if (cutoffInput) {
  cutoffInput.addEventListener("input", () => {
    params.cutoff = Number(cutoffInput.value);
    updateParamOutputs();
    scheduleAnalysis();
  });
}

function wireProbe(canvas, key, redraw) {
  if (!canvas) return;
  canvas.addEventListener("pointermove", (event) => {
    if (!payload) return;
    const rect = canvas.getBoundingClientRect();
    hover[key] = { x: event.clientX - rect.left, y: event.clientY - rect.top };
    redraw(payload);
  });
  canvas.addEventListener("pointerleave", () => {
    hover[key] = null;
    redraw(payload);
  });
}

wireProbe(scopeCanvas, "scope", (data) => drawScope(data, readPalette()));
wireProbe(spectrogramCanvas, "spectrum", (data) =>
  drawSpectrogram(data, readPalette()),
);
wireProbe(featuresCanvas, "features", (data) => drawFeatures(data, readPalette()));

window.addEventListener("moondsp-theme", () => drawAll());
window.addEventListener("moondsp-fonts", () => drawAll());
function resizeAll() {
  hover.scope = null;
  hover.spectrum = null;
  hover.features = null;
  window.cancelAnimationFrame(resizeFrame);
  resizeFrame = window.requestAnimationFrame(drawAll);
}
window.addEventListener("resize", resizeAll);
if ("ResizeObserver" in window) {
  const observer = new ResizeObserver(resizeAll);
  [scopeCanvas, spectrogramCanvas, featuresCanvas].forEach((canvas) => {
    if (canvas) observer.observe(canvas);
  });
}

updateParamOutputs();
drawAll();

(async () => {
  try {
    engine = await import("../engine/moondsp.js");
    renderStatus("Engine live · compiled from MoonBit", "ready");
    runAnalysis();
  } catch (error) {
    renderStatus(
      "Compiled engine not loaded — build src/examples/browser in the Docs workflow",
      "offline",
    );
    const cell = document.getElementById("cell-engine");
    if (cell) cell.textContent = "Offline";
    drawAll();
  }
})();
