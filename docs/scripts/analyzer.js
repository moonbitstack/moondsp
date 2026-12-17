// Bench page renderer. The compiled engine returns JSON; this file only maps
// values to coordinates and colours. No DSP stage is reimplemented here.

const statusEl = document.getElementById("engine-status");
const scopeCanvas = document.getElementById("scope-canvas");
const spectrogramCanvas = document.getElementById("spectrogram-canvas");
const featuresCanvas = document.getElementById("features-canvas");

const params = { sr: 16000, cutoff: 2000, window: 0, filter: 1, signal: 0 };
let featureMode = "mel";
let payload = null;
let engine = null;
let scheduleTimer = 0;
let resizeFrame = 0;

const WINDOW_NAMES = ["Hann", "Hamming", "Blackman"];

function readPalette() {
  const style = getComputedStyle(document.documentElement);
  const token = (name) => style.getPropertyValue(name).trim();
  return {
    bg: token("--canvas-bg") || token("--screen-bg"),
    grid: token("--canvas-grid"),
    gridStrong: token("--canvas-grid-strong"),
    raw: token("--canvas-raw"),
    trace: token("--canvas-trace"),
    glow: token("--canvas-glow"),
    text: token("--canvas-text"),
    map: [token("--canvas-map-0"), token("--canvas-map-1"), token("--canvas-map-2")],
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

function clearStage(ctx, w, h, pal) {
  ctx.save();
  ctx.fillStyle = pal.bg;
  ctx.fillRect(0, 0, w, h);
  ctx.restore();
}

function drawScope(scope, pal) {
  const { ctx, w, h } = fitCanvas(scopeCanvas);
  clearStage(ctx, w, h, pal);
  if (!scope) return;
  const pad = { l: 44, r: 16, t: 14, b: 28 };
  const pw = Math.max(10, w - pad.l - pad.r);
  const ph = Math.max(10, h - pad.t - pad.b);
  const raw = scope.time || [];
  const filtered = scope.filtered || [];
  ctx.save();
  // Graticule.
  ctx.strokeStyle = pal.grid;
  ctx.lineWidth = 1;
  for (let i = 0; i <= 10; i += 1) {
    const x = pad.l + (pw * i) / 10;
    ctx.beginPath();
    ctx.moveTo(x + 0.5, pad.t);
    ctx.lineTo(x + 0.5, pad.t + ph);
    ctx.stroke();
  }
  for (let i = 0; i <= 8; i += 1) {
    const y = pad.t + (ph * i) / 8;
    ctx.beginPath();
    ctx.moveTo(pad.l, y + 0.5);
    ctx.lineTo(pad.l + pw, y + 0.5);
    ctx.stroke();
  }
  ctx.strokeStyle = pal.gridStrong;
  ctx.beginPath();
  ctx.moveTo(pad.l + pw / 2, pad.t);
  ctx.lineTo(pad.l + pw / 2, pad.t + ph);
  ctx.moveTo(pad.l, pad.t + ph / 2);
  ctx.lineTo(pad.l + pw, pad.t + ph / 2);
  ctx.strokeStyle = pal.gridStrong;
  ctx.stroke();
  ctx.strokeRect(pad.l + 0.5, pad.t + 0.5, pw - 1, ph - 1);

  let peak = 0.001;
  for (const v of raw) peak = Math.max(peak, Math.abs(v));
  for (const v of filtered) peak = Math.max(peak, Math.abs(v));
  const scale = peak * 1.1;
  const midY = pad.t + ph / 2;
  const path = (values, style, width, glow) => {
    if (values.length < 2) return;
    ctx.beginPath();
    for (let i = 0; i < values.length; i += 1) {
      const x = pad.l + (pw * i) / (values.length - 1);
      const y = midY - (values[i] / scale) * (ph / 2);
      if (i === 0) ctx.moveTo(x, y);
      else ctx.lineTo(x, y);
    }
    ctx.strokeStyle = style;
    ctx.lineWidth = width;
    ctx.lineJoin = "round";
    if (glow) {
      ctx.shadowColor = pal.glow;
      ctx.shadowBlur = 12;
    } else {
      ctx.shadowBlur = 0;
    }
    ctx.stroke();
    ctx.shadowBlur = 0;
  };
  path(raw, pal.raw, 1.1, false);
  path(filtered, pal.trace, 1.8, true);

  // Axis legends.
  ctx.fillStyle = pal.text;
  ctx.font = "500 9.5px 'IBM Plex Mono', monospace";
  ctx.textAlign = "right";
  ctx.textBaseline = "middle";
  ctx.fillText("+" + scale.toFixed(1), pad.l - 6, pad.t + 2);
  ctx.fillText("0", pad.l - 6, midY);
  ctx.fillText("-" + scale.toFixed(1), pad.l - 6, pad.t + ph - 2);
  ctx.textAlign = "left";
  ctx.textBaseline = "top";
  const durationMs = (raw.length / scope.sr) * 1000;
  ctx.fillText("0 ms", pad.l, pad.t + ph + 8);
  ctx.textAlign = "center";
  ctx.fillText(
    (durationMs / 2).toFixed(1) + " ms",
    pad.l + pw / 2,
    pad.t + ph + 8,
  );
  ctx.textAlign = "right";
  ctx.fillText(durationMs.toFixed(1) + " ms", pad.l + pw, pad.t + ph + 8);
  ctx.restore();
}

function drawSpectrogram(scope, pal) {
  const { ctx, w, h } = fitCanvas(spectrogramCanvas);
  clearStage(ctx, w, h, pal);
  if (!scope || !scope.stft || scope.stft.length === 0) return;
  const mat = scope.stft;
  const frames = mat.length;
  const bins = mat[0].length;
  const pad = { l: 44, r: 16, t: 14, b: 28 };
  const pw = Math.max(10, w - pad.l - pad.r);
  const ph = Math.max(10, h - pad.t - pad.b);

  let max = 1e-9;
  for (const row of mat) {
    for (const v of row) {
      if (v > max) max = v;
    }
  }
  const colors = pal.map.map(parseColor);
  const off = document.createElement("canvas");
  off.width = frames;
  off.height = bins;
  const octx = off.getContext("2d");
  const img = octx.createImageData(frames, bins);
  for (let f = 0; f < frames; f += 1) {
    const row = mat[f];
    for (let k = 0; k < bins; k += 1) {
      const rel = Math.max(row[k] / max, 1e-6);
      const db = 20 * Math.log10(rel);
      const t = Math.max(0, Math.min(1, (db + 48) / 48));
      const rgb = rampColor(t, colors);
      const y = bins - 1 - k;
      const idx = (y * frames + f) * 4;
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

  // Graticule over the map.
  ctx.strokeStyle = pal.grid;
  ctx.lineWidth = 1;
  for (let i = 1; i < 4; i += 1) {
    const x = pad.l + (pw * i) / 4;
    ctx.beginPath();
    ctx.moveTo(x + 0.5, pad.t);
    ctx.lineTo(x + 0.5, pad.t + ph);
    ctx.stroke();
  }
  for (let i = 1; i < 4; i += 1) {
    const y = pad.t + (ph * i) / 4;
    ctx.beginPath();
    ctx.moveTo(pad.l, y + 0.5);
    ctx.lineTo(pad.l + pw, y + 0.5);
    ctx.stroke();
  }
  ctx.strokeStyle = pal.gridStrong;
  ctx.strokeRect(pad.l + 0.5, pad.t + 0.5, pw - 1, ph - 1);

  // Cutoff marker.
  const norm = Math.max(0, Math.min(1, scope.cutoffNorm));
  const cy = pad.t + ph - norm * ph;
  ctx.strokeStyle = pal.warm;
  ctx.lineWidth = 1.2;
  ctx.setLineDash([5, 4]);
  ctx.beginPath();
  ctx.moveTo(pad.l, cy);
  ctx.lineTo(pad.l + pw, cy);
  ctx.stroke();
  ctx.setLineDash([]);
  ctx.fillStyle = pal.warm;
  ctx.font = "600 9px 'IBM Plex Mono', monospace";
  ctx.textAlign = "right";
  ctx.textBaseline = "bottom";
  ctx.fillText("cutoff " + Math.round(scope.cutoffHz) + " Hz", pad.l + pw - 5, Math.max(pad.t + 12, cy - 4));

  // Axes.
  ctx.fillStyle = pal.text;
  ctx.font = "500 9.5px 'IBM Plex Mono', monospace";
  ctx.textAlign = "right";
  ctx.textBaseline = "middle";
  ctx.fillText(scope.sr ? Math.round(scope.sr / 2) + " Hz" : "nyq", pad.l - 6, pad.t + 4);
  ctx.fillText("0 Hz", pad.l - 6, pad.t + ph);
  ctx.textAlign = "left";
  ctx.textBaseline = "top";
  ctx.fillText("frame 0", pad.l, pad.t + ph + 8);
  ctx.textAlign = "right";
  ctx.fillText("frame " + frames, pad.l + pw, pad.t + ph + 8);
  ctx.textAlign = "center";
  ctx.fillText(bins + " bins", pad.l + pw / 2, pad.t + ph + 8);
  ctx.restore();
}

function drawFeatures(scope, pal) {
  const { ctx, w, h } = fitCanvas(featuresCanvas);
  clearStage(ctx, w, h, pal);
  if (!scope) return;
  const mat = featureMode === "mel" ? scope.mel : scope.mfcc;
  if (!mat || mat.length === 0) return;
  const frames = mat.length;
  const dim = mat[0].length;
  const pad = { l: 46, r: 16, t: 14, b: 28 };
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
  const colors = pal.map.map(parseColor);
  const off = document.createElement("canvas");
  off.width = frames;
  off.height = dim;
  const octx = off.getContext("2d");
  const img = octx.createImageData(frames, dim);
  for (let f = 0; f < frames; f += 1) {
    const row = mat[f];
    for (let j = 0; j < dim; j += 1) {
      const span = max - min;
      const t = span > 1e-12 ? (row[j] - min) / span : 0.5;
      const rgb = rampColor(t, colors);
      const idx = (j * frames + f) * 4;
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
  ctx.strokeStyle = pal.grid;
  ctx.lineWidth = 1;
  for (let i = 1; i < 4; i += 1) {
    const x = pad.l + (pw * i) / 4;
    ctx.beginPath();
    ctx.moveTo(x + 0.5, pad.t);
    ctx.lineTo(x + 0.5, pad.t + ph);
    ctx.stroke();
  }
  ctx.strokeStyle = pal.gridStrong;
  ctx.strokeRect(pad.l + 0.5, pad.t + 0.5, pw - 1, ph - 1);

  ctx.fillStyle = pal.text;
  ctx.font = "500 9.5px 'IBM Plex Mono', monospace";
  ctx.textAlign = "right";
  ctx.textBaseline = "middle";
  const topLabel = featureMode === "mel" ? "m" + (dim - 1) : "c0";
  const bottomLabel = featureMode === "mel" ? "m0" : "c" + (dim - 1);
  ctx.fillText(topLabel, pad.l - 6, pad.t + 4);
  ctx.fillText(bottomLabel, pad.l - 6, pad.t + ph - 4);
  ctx.textAlign = "left";
  ctx.textBaseline = "top";
  ctx.fillText("frame 0", pad.l, pad.t + ph + 8);
  ctx.textAlign = "right";
  ctx.fillText("frame " + frames, pad.l + pw, pad.t + ph + 8);
  ctx.textAlign = "center";
  ctx.fillText(dim + (featureMode === "mel" ? " mel bands" : " coefficients"), pad.l + pw / 2, pad.t + ph + 8);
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
  cell("cell-cutoff", Math.round(payload.cutoffHz) + " Hz · " + payload.cutoffNorm.toFixed(4));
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
      engine.analyze(params.sr, params.cutoff, params.window, params.filter, params.signal),
    );
    payload = next;
    updateReadouts();
    drawAll();
  } catch (error) {
    renderStatus("Engine error: " + String(error && error.message ? error.message : error), "offline");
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

window.addEventListener("moondsp-theme", () => drawAll());
window.addEventListener("moondsp-fonts", () => drawAll());
window.addEventListener("resize", () => {
  window.cancelAnimationFrame(resizeFrame);
  resizeFrame = window.requestAnimationFrame(drawAll);
});
if ("ResizeObserver" in window) {
  const observer = new ResizeObserver(() => {
    window.cancelAnimationFrame(resizeFrame);
    resizeFrame = window.requestAnimationFrame(drawAll);
  });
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
  }
})();
