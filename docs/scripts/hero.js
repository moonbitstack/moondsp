// Overview page traces and calibration dials. The compiled engine supplies
// every sample; this file only maps values to coordinates and colours.
const heroCanvas = document.getElementById("hero-scope");
const galleryCanvas = document.getElementById("window-gallery");
const srOut = document.getElementById("hero-sr");
const winOut = document.getElementById("hero-win");
const cutOut = document.getElementById("hero-cut");
const dialSr = document.getElementById("hero-sr-dial");
const dialCut = document.getElementById("hero-cut-dial");
const heroWindowKeys = document.getElementById("hero-window-keys");
const heroLevel = document.getElementById("hero-level");
const heroLevelValue = document.getElementById("hero-level-value");
const heroPeak = document.getElementById("hero-peak");
const heroFrames = document.getElementById("hero-frames");
const galleryLegend = document.getElementById("gallery-legend");
const reduceMotionQuery = window.matchMedia
  ? window.matchMedia("(prefers-reduced-motion: reduce)")
  : null;

const WINDOW_NAMES = ["HANN", "HAMMING", "BLACKMAN"];
const state = { sr: 16000, cutoff: 2000, windowKind: 0, filter: 1, signal: 0 };
const GALLERY_NAMES = {
  hann: "Hann",
  hamming: "Hamming",
  blackman: "Blackman",
  kaiser: "Kaiser",
};
let engine = null;
let heroScope = null;
let windowSet = null;
let cachedPal = null;
let animationId = 0;
let lastFrameTime = 0;
let sweepPhase = 0;
let reducedMotion = reduceMotionQuery ? reduceMotionQuery.matches : false;
let galleryFocus = "hann";
let galleryHover = null;

function token(name) {
  return getComputedStyle(document.documentElement).getPropertyValue(name).trim();
}

function palette() {
  return {
    bg: token("--canvas-bg") || token("--screen-bg"),
    grid: token("--canvas-grid"),
    gridStrong: token("--canvas-grid-strong"),
    raw: token("--canvas-raw"),
    trace: token("--canvas-trace"),
    glow: token("--canvas-glow"),
    text: token("--canvas-text"),
    warm: token("--canvas-map-warm"),
  };
}

function setProbe(id, text) {
  const el = document.getElementById(id);
  if (el && el.textContent !== text) el.textContent = text;
}

function parseRgb(text) {
  if (!text) return [128, 128, 128];
  const raw = text.trim();
  if (raw.startsWith("#")) {
    const hex = raw.slice(1);
    const size = hex.length === 3 ? 1 : 2;
    const parts = [];
    for (let i = 0; i < 3; i += 1) {
      const chunk = hex.slice(i * size, i * size + size);
      parts.push(parseInt(size === 1 ? chunk + chunk : chunk, 16));
    }
    return parts;
  }
  const hit = raw.match(/rgba?\(([^)]+)\)/);
  if (!hit) return [128, 128, 128];
  const parts = hit[1].split(/[,\s/]+/).filter(Boolean).map(Number);
  return [parts[0] || 0, parts[1] || 0, parts[2] || 0];
}

function fade(color, alpha) {
  const c = parseRgb(color);
  return "rgba(" + c[0] + "," + c[1] + "," + c[2] + "," + alpha + ")";
}

function mixRgb(a, b, t) {
  return [
    Math.round(a[0] + (b[0] - a[0]) * t),
    Math.round(a[1] + (b[1] - a[1]) * t),
    Math.round(a[2] + (b[2] - a[2]) * t),
  ];
}

function rgbText(c) {
  return "rgb(" + c.join(",") + ")";
}

function fit(canvas) {
  const rect = canvas.getBoundingClientRect();
  const w = Math.max(1, Math.round(rect.width));
  const h = Math.max(1, Math.round(rect.height));
  const dpr = Math.min(window.devicePixelRatio || 1, 2);
  if (
    canvas.width !== Math.round(w * dpr) ||
    canvas.height !== Math.round(h * dpr)
  ) {
    canvas.width = Math.round(w * dpr);
    canvas.height = Math.round(h * dpr);
  }
  const ctx = canvas.getContext("2d");
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return { ctx, w, h };
}

function drawGrid(ctx, x, y, w, h, pal, cols, rows) {
  ctx.save();
  ctx.lineWidth = 1;
  ctx.strokeStyle = pal.grid;
  for (let i = 0; i <= cols; i += 1) {
    const gx = Math.round(x + (w * i) / cols) + 0.5;
    ctx.beginPath();
    ctx.moveTo(gx, y);
    ctx.lineTo(gx, y + h);
    ctx.stroke();
  }
  for (let i = 0; i <= rows; i += 1) {
    const gy = Math.round(y + (h * i) / rows) + 0.5;
    ctx.beginPath();
    ctx.moveTo(x, gy);
    ctx.lineTo(x + w, gy);
    ctx.stroke();
  }
  ctx.strokeStyle = pal.gridStrong;
  ctx.beginPath();
  ctx.moveTo(x + w / 2, y);
  ctx.lineTo(x + w / 2, y + h);
  ctx.moveTo(x, y + h / 2);
  ctx.lineTo(x + w, y + h / 2);
  ctx.stroke();
  ctx.strokeRect(x + 0.5, y + 0.5, w - 1, h - 1);

  // Minor division ticks around the graticule frame.
  ctx.strokeStyle = pal.gridStrong;
  const subdivisions = 5;
  for (let i = 0; i <= cols * subdivisions; i += 1) {
    const tx = Math.round(x + (w * i) / (cols * subdivisions)) + 0.5;
    const len = i % subdivisions === 0 ? 6 : 3;
    ctx.beginPath();
    ctx.moveTo(tx, y);
    ctx.lineTo(tx, y + len);
    ctx.moveTo(tx, y + h);
    ctx.lineTo(tx, y + h - len);
    ctx.stroke();
  }
  for (let i = 0; i <= rows * subdivisions; i += 1) {
    const ty = Math.round(y + (h * i) / (rows * subdivisions)) + 0.5;
    const len = i % subdivisions === 0 ? 6 : 3;
    ctx.beginPath();
    ctx.moveTo(x, ty);
    ctx.lineTo(x + len, ty);
    ctx.moveTo(x + w, ty);
    ctx.lineTo(x + w - len, ty);
    ctx.stroke();
  }
  ctx.restore();
}

function strokeCurve(ctx, values, color, width, glowColor, glowBlur, alpha) {
  if (!values || values.length < 2) return;
  ctx.beginPath();
  for (let i = 0; i < values.length; i += 1) {
    const x = values.x0 + (values.w * i) / (values.length - 1);
    const y = values.mid - (values[i] / values.scale) * (values.h / 2);
    if (i === 0) ctx.moveTo(x, y);
    else ctx.lineTo(x, y);
  }
  ctx.globalAlpha = alpha === undefined ? 1 : alpha;
  ctx.strokeStyle = color;
  ctx.lineWidth = width;
  ctx.lineJoin = "round";
  ctx.lineCap = "round";
  if (glowColor) {
    ctx.shadowColor = glowColor;
    ctx.shadowBlur = glowBlur || 10;
  } else {
    ctx.shadowBlur = 0;
  }
  ctx.stroke();
  ctx.shadowBlur = 0;
  ctx.globalAlpha = 1;
}

function drawHeroSpectrum(ctx, scope, pal, pad, pw, ph) {
  if (!scope.stft || scope.stft.length === 0 || pw < 320 || ph < 130) return;
  const iw = Math.min(156, pw * 0.36);
  const ih = Math.min(78, ph * 0.4);
  const ix = pad.l + pw - iw - 8;
  const iy = pad.t + 8;
  const mat = scope.stft;
  const bins = mat[0].length;
  const frames = mat.length;
  const avg = new Array(bins).fill(0);
  for (const row of mat) {
    for (let k = 0; k < bins; k += 1) avg[k] += row[k];
  }
  let max = 1e-9;
  for (let k = 0; k < bins; k += 1) {
    avg[k] /= frames;
    if (avg[k] > max) max = avg[k];
  }
  const fmin = 40;
  const fmax = Math.max(100, scope.sr / 2);
  const steps = Math.max(48, Math.floor(iw));
  const sample = (freq) => {
    const pos = (freq * (scope.nFft || 256)) / scope.sr;
    const b0 = Math.min(bins - 1, Math.max(0, Math.floor(pos)));
    const b1 = Math.min(bins - 1, b0 + 1);
    const frac = Math.max(0, Math.min(1, pos - b0));
    return avg[b0] * (1 - frac) + avg[b1] * frac;
  };
  ctx.save();
  ctx.fillStyle = fade(pal.bg, 0.9);
  ctx.fillRect(ix, iy, iw, ih);
  ctx.strokeStyle = pal.gridStrong;
  ctx.lineWidth = 1;
  ctx.strokeRect(ix + 0.5, iy + 0.5, iw - 1, ih - 1);
  // Mid graticule line.
  ctx.strokeStyle = pal.grid;
  ctx.beginPath();
  ctx.moveTo(ix + 1, Math.round(iy + ih / 2) + 0.5);
  ctx.lineTo(ix + iw - 1, Math.round(iy + ih / 2) + 0.5);
  ctx.stroke();

  ctx.beginPath();
  for (let i = 0; i <= steps; i += 1) {
    const t = i / steps;
    const freq = fmin * Math.pow(fmax / fmin, t);
    const mag = sample(freq);
    const db = 20 * Math.log10(Math.max(mag / max, 1e-6));
    const v = Math.max(0, Math.min(1, (db + 54) / 54));
    const x = ix + 4 + (iw - 8) * t;
    const y = iy + ih - 5 - v * (ih - 13);
    if (i === 0) ctx.moveTo(x, y);
    else ctx.lineTo(x, y);
  }
  ctx.strokeStyle = pal.trace;
  ctx.lineWidth = 1.25;
  ctx.lineJoin = "round";
  ctx.shadowColor = pal.glow;
  ctx.shadowBlur = 8;
  ctx.stroke();
  ctx.shadowBlur = 0;

  const cutoff = Math.min(fmax, Math.max(fmin, scope.cutoffHz || 2000));
  const ct = Math.log(cutoff / fmin) / Math.log(fmax / fmin);
  const cx = ix + 4 + (iw - 8) * ct;
  ctx.strokeStyle = pal.warm;
  ctx.globalAlpha = 0.75;
  ctx.setLineDash([3, 3]);
  ctx.beginPath();
  ctx.moveTo(Math.round(cx) + 0.5, iy + 2);
  ctx.lineTo(Math.round(cx) + 0.5, iy + ih - 2);
  ctx.stroke();
  ctx.setLineDash([]);
  ctx.globalAlpha = 1;
  ctx.fillStyle = pal.text;
  ctx.font = "600 8px 'IBM Plex Mono', monospace";
  ctx.textAlign = "left";
  ctx.textBaseline = "top";
  ctx.fillText("FFT", ix + 6, iy + 5);
  ctx.restore();
}

function drawHero() {
  if (!heroCanvas) return;
  const { ctx, w, h } = fit(heroCanvas);
  const pal = cachedPal || (cachedPal = palette());
  ctx.clearRect(0, 0, w, h);
  const pad = { l: 42, r: 16, t: 16, b: 26 };
  const pw = Math.max(10, w - pad.l - pad.r);
  const ph = Math.max(10, h - pad.t - pad.b);
  drawGrid(ctx, pad.l, pad.t, pw, ph, pal, 10, 8);

  if (!heroScope) {
    ctx.fillStyle = pal.text;
    ctx.font = "500 11px 'IBM Plex Mono', monospace";
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.fillText("compiled engine not loaded", pad.l + pw / 2, pad.t + ph / 2);
    return;
  }
  const raw = heroScope.time || [];
  const filtered = heroScope.filtered || [];
  let peak = 0.001;
  for (const v of raw) peak = Math.max(peak, Math.abs(v));
  for (const v of filtered) peak = Math.max(peak, Math.abs(v));
  const mid = pad.t + ph / 2;
  const scale = peak * 1.12;

  const rawTrace = raw.slice();
  rawTrace.x0 = pad.l;
  rawTrace.w = pw;
  rawTrace.mid = mid;
  rawTrace.h = ph;
  rawTrace.scale = scale;
  const filtTrace = filtered.slice();
  filtTrace.x0 = pad.l;
  filtTrace.w = pw;
  filtTrace.mid = mid;
  filtTrace.h = ph;
  filtTrace.scale = scale;

  ctx.save();
  strokeCurve(ctx, rawTrace, pal.raw, 1.05, null, 0, 0.78);
  strokeCurve(ctx, filtTrace, pal.trace, 4.6, null, 0, 0.15);
  strokeCurve(ctx, filtTrace, pal.trace, 1.85, pal.glow, 13, 1);
  ctx.restore();

  if (!reducedMotion && filtered.length > 1) {
    const idx = Math.min(
      filtered.length - 1,
      Math.max(0, Math.round(sweepPhase * (filtered.length - 1))),
    );
    const px = pad.l + (pw * idx) / (filtered.length - 1);
    const py = mid - (filtered[idx] / scale) * (ph / 2);
    ctx.save();
    const beam = ctx.createLinearGradient(px - 18, 0, px + 3, 0);
    beam.addColorStop(0, fade(pal.trace, 0));
    beam.addColorStop(0.85, fade(pal.trace, 0.13));
    beam.addColorStop(1, fade(pal.trace, 0.02));
    ctx.fillStyle = beam;
    ctx.fillRect(px - 18, pad.t, 21, ph);
    ctx.shadowColor = pal.glow;
    ctx.shadowBlur = 16;
    ctx.fillStyle = pal.trace;
    ctx.beginPath();
    ctx.arc(px, py, 2.4, 0, Math.PI * 2);
    ctx.fill();
    ctx.restore();
  }

  drawHeroSpectrum(ctx, heroScope, pal, pad, pw, ph);

  // Trigger marker at the top edge.
  ctx.save();
  ctx.fillStyle = fade(pal.warm, 0.75);
  ctx.beginPath();
  ctx.moveTo(pad.l + pw / 2, pad.t);
  ctx.lineTo(pad.l + pw / 2 - 4, pad.t + 7);
  ctx.lineTo(pad.l + pw / 2 + 4, pad.t + 7);
  ctx.closePath();
  ctx.fill();
  ctx.restore();

  ctx.fillStyle = pal.text;
  ctx.font = "500 9px 'IBM Plex Mono', monospace";
  ctx.textAlign = "right";
  ctx.textBaseline = "middle";
  ctx.fillText("+" + scale.toFixed(1), pad.l - 6, pad.t + 2);
  ctx.fillText("0", pad.l - 6, mid);
  ctx.fillText("-" + scale.toFixed(1), pad.l - 6, pad.t + ph - 2);

  const duration = (raw.length / heroScope.sr) * 1000;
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
}

function drawGallery() {
  if (!galleryCanvas) return;
  const { ctx, w, h } = fit(galleryCanvas);
  const pal = cachedPal || (cachedPal = palette());
  ctx.clearRect(0, 0, w, h);
  const pad = { l: 20, r: 18, t: 31, b: 24 };
  const pw = Math.max(10, w - pad.l - pad.r);
  const ph = Math.max(10, h - pad.t - pad.b);
  drawGrid(ctx, pad.l, pad.t, pw, ph, pal, 10, 4);
  if (!windowSet) {
    ctx.fillStyle = pal.text;
    ctx.font = "500 11px 'IBM Plex Mono', monospace";
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.fillText("compiled engine not loaded", pad.l + pw / 2, pad.t + ph / 2);
    setProbe("gallery-probe", "Point at the curves");
    return;
  }
  const trace = parseRgb(pal.trace);
  const warm = parseRgb(pal.warm);
  const text = parseRgb(pal.text);
  const series = [
    ["hann", rgbText(trace), 2.0, pal.glow],
    ["hamming", rgbText(warm), 1.6, null],
    ["blackman", rgbText(mixRgb(trace, warm, 0.5)), 1.5, null],
    ["kaiser", rgbText(text), 1.2, null],
  ];
  series.forEach(([key, color, width, glow]) => {
    const values = windowSet[key];
    if (!Array.isArray(values) || values.length < 2) return;
    const active = key === galleryFocus;
    ctx.beginPath();
    for (let i = 0; i < values.length; i += 1) {
      const x = pad.l + (pw * i) / (values.length - 1);
      const y = pad.t + ph - values[i] * (ph - 10) - 5;
      if (i === 0) ctx.moveTo(x, y);
      else ctx.lineTo(x, y);
    }
    ctx.globalAlpha = active ? 1 : 0.2;
    ctx.strokeStyle = color;
    ctx.lineWidth = active ? width + 0.5 : width * 0.8;
    ctx.lineJoin = "round";
    if (glow && active) {
      ctx.shadowColor = glow;
      ctx.shadowBlur = 12;
    } else {
      ctx.shadowBlur = 0;
    }
    ctx.stroke();
    ctx.shadowBlur = 0;
    ctx.globalAlpha = 1;
  });

  // Hover cursor: sample index and selected window value.
  let probeText = "Point at the curves";
  const activeValues = windowSet[galleryFocus];
  if (galleryHover && Array.isArray(activeValues) && activeValues.length > 1) {
    const hx = galleryHover.x;
    const hy = galleryHover.y;
    if (hx >= pad.l && hx <= pad.l + pw && hy >= pad.t && hy <= pad.t + ph) {
      const idx = Math.min(
        activeValues.length - 1,
        Math.max(0, Math.round(((hx - pad.l) / pw) * (activeValues.length - 1))),
      );
      const px = pad.l + (pw * idx) / (activeValues.length - 1);
      const py = pad.t + ph - activeValues[idx] * (ph - 10) - 5;
      ctx.save();
      ctx.strokeStyle = pal.warm;
      ctx.globalAlpha = 0.65;
      ctx.lineWidth = 1;
      ctx.setLineDash([4, 4]);
      ctx.beginPath();
      ctx.moveTo(Math.round(px) + 0.5, pad.t);
      ctx.lineTo(Math.round(px) + 0.5, pad.t + ph);
      ctx.stroke();
      ctx.setLineDash([]);
      ctx.globalAlpha = 1;
      ctx.fillStyle = pal.trace;
      ctx.shadowColor = pal.glow;
      ctx.shadowBlur = 10;
      ctx.beginPath();
      ctx.arc(px, py, 3, 0, Math.PI * 2);
      ctx.fill();
      ctx.restore();
      probeText =
        "n " +
        idx +
        " · " +
        (GALLERY_NAMES[galleryFocus] || galleryFocus) +
        " " +
        activeValues[idx].toFixed(3);
    }
  }
  setProbe("gallery-probe", probeText);

  ctx.fillStyle = pal.text;
  ctx.font = "500 9px 'IBM Plex Mono', monospace";
  ctx.textAlign = "left";
  ctx.textBaseline = "top";
  ctx.fillText("1.0", pad.l + 4, pad.t + 4);
  ctx.fillText("0.0", pad.l + 4, pad.t + ph - 12);
  ctx.textAlign = "right";
  ctx.fillText("n = " + (windowSet.n || 160), pad.l + pw - 4, pad.t + ph - 12);
}

function drawBoth() {
  drawHero();
  drawGallery();
}

function syncReadouts() {
  if (srOut) srOut.textContent = String(state.sr);
  if (winOut) winOut.textContent = WINDOW_NAMES[state.windowKind];
  if (cutOut) cutOut.textContent = String(state.cutoff);
}

function syncMeters() {
  if (!heroScope) return;
  const filtered = heroScope.filtered || [];
  let peakAbs = 0;
  for (const v of filtered) peakAbs = Math.max(peakAbs, Math.abs(v));
  const segments = document.querySelectorAll("#hero-level .led-seg");
  const lit = Math.min(
    segments.length,
    Math.max(0, Math.round((peakAbs / 2.0) * segments.length)),
  );
  segments.forEach((segment, index) => {
    segment.classList.toggle("on", index < lit);
  });
  if (heroLevel) heroLevel.setAttribute("aria-valuenow", String(lit));
  if (heroLevelValue) heroLevelValue.textContent = peakAbs.toFixed(2);
  if (heroPeak) heroPeak.textContent = String(Math.round(heroScope.peakHz || 0));
  if (heroFrames) heroFrames.textContent = String(heroScope.nFrames || 0);
}

let analysisTimer = 0;

function runAnalysis() {
  if (!engine) return;
  try {
    heroScope = JSON.parse(
      engine.analyze(state.sr, state.cutoff, state.windowKind, state.filter, state.signal),
    );
    syncMeters();
    drawHero();
  } catch (error) {
    // Keep the previous trace when the engine refuses a parameter set.
  }
}

function scheduleAnalysis() {
  window.clearTimeout(analysisTimer);
  analysisTimer = window.setTimeout(runAnalysis, 26);
}

function createDial(el, options) {
  const { min, max, step, value, unit, onInput } = options;
  let current = value;
  const clamp = (v) =>
    Math.min(max, Math.max(min, Math.round(v / step) * step));
  const paint = () => {
    const t = (current - min) / (max - min);
    el.style.setProperty("--dial-angle", (-135 + t * 270).toFixed(2) + "deg");
    el.setAttribute("aria-valuenow", String(current));
    el.setAttribute("aria-valuetext", current + " " + (unit || ""));
  };
  const set = (next) => {
    const clamped = clamp(next);
    if (clamped === current) return;
    current = clamped;
    paint();
    onInput(current);
  };
  el.addEventListener("pointerdown", (event) => {
    event.preventDefault();
    if (el.focus) el.focus({ preventScroll: true });
    if (el.setPointerCapture) {
      try {
        el.setPointerCapture(event.pointerId);
      } catch (_) {}
    }
    const startX = event.clientX;
    const startY = event.clientY;
    const startVal = current;
    const move = (ev) => {
      const delta = (startY - ev.clientY) + (ev.clientX - startX) * 0.35;
      set(startVal + (delta / 220) * (max - min));
    };
    const up = () => {
      el.removeEventListener("pointermove", move);
      el.removeEventListener("pointerup", up);
      el.removeEventListener("pointercancel", up);
    };
    el.addEventListener("pointermove", move);
    el.addEventListener("pointerup", up);
    el.addEventListener("pointercancel", up);
  });
  el.addEventListener(
    "wheel",
    (event) => {
      event.preventDefault();
      const direction = event.deltaY > 0 ? -1 : 1;
      set(current + direction * step * (event.shiftKey ? 10 : 1));
    },
    { passive: false },
  );
  el.addEventListener("keydown", (event) => {
    let delta = 0;
    if (event.key === "ArrowRight" || event.key === "ArrowUp") delta = step;
    else if (event.key === "ArrowLeft" || event.key === "ArrowDown") delta = -step;
    else if (event.key === "PageUp") delta = step * 10;
    else if (event.key === "PageDown") delta = -step * 10;
    else if (event.key === "Home") {
      event.preventDefault();
      set(min);
      return;
    } else if (event.key === "End") {
      event.preventDefault();
      set(max);
      return;
    }
    if (delta !== 0) {
      event.preventDefault();
      set(current + (event.shiftKey ? delta * 10 : delta));
    }
  });
  paint();
  return {
    setValue(next) {
      current = clamp(next);
      paint();
    },
    value() {
      return current;
    },
  };
}

if (dialSr) {
  createDial(dialSr, {
    min: 8000,
    max: 48000,
    step: 1000,
    value: state.sr,
    unit: "hertz",
    onInput(value) {
      state.sr = value;
      syncReadouts();
      scheduleAnalysis();
    },
  });
}

if (dialCut) {
  createDial(dialCut, {
    min: 200,
    max: 6000,
    step: 25,
    value: state.cutoff,
    unit: "hertz",
    onInput(value) {
      state.cutoff = value;
      syncReadouts();
      scheduleAnalysis();
    },
  });
}

if (heroWindowKeys) {
  heroWindowKeys.addEventListener("click", (event) => {
    const button = event.target.closest("button[data-hero-window]");
    if (!button || !heroWindowKeys.contains(button)) return;
    heroWindowKeys.querySelectorAll("button[data-hero-window]").forEach((other) => {
      other.setAttribute("aria-pressed", String(other === button));
    });
    state.windowKind = Number(button.dataset.heroWindow);
    syncReadouts();
    scheduleAnalysis();
  });
}

if (galleryLegend) {
  galleryLegend.addEventListener("click", (event) => {
    const button = event.target.closest("button[data-gallery-key]");
    if (!button || !galleryLegend.contains(button)) return;
    galleryLegend.querySelectorAll("button[data-gallery-key]").forEach((other) => {
      other.setAttribute("aria-pressed", String(other === button));
    });
    galleryFocus = button.dataset.galleryKey;
    drawGallery();
  });
}

if (galleryCanvas) {
  galleryCanvas.addEventListener("pointermove", (event) => {
    if (!windowSet) return;
    const rect = galleryCanvas.getBoundingClientRect();
    galleryHover = { x: event.clientX - rect.left, y: event.clientY - rect.top };
    drawGallery();
  });
  galleryCanvas.addEventListener("pointerleave", () => {
    galleryHover = null;
    drawGallery();
  });
}

function startSweepLoop() {
  if (reducedMotion || animationId) return;
  lastFrameTime = 0;
  const tick = (time) => {
    animationId = window.requestAnimationFrame(tick);
    if (reducedMotion) return;
    if (time - lastFrameTime < 30) return;
    lastFrameTime = time;
    sweepPhase = ((time % 9000) / 9000);
    drawHero();
  };
  animationId = window.requestAnimationFrame(tick);
}

function applyMotionPreference() {
  reducedMotion = reduceMotionQuery ? reduceMotionQuery.matches : false;
  if (reducedMotion) {
    if (animationId) window.cancelAnimationFrame(animationId);
    animationId = 0;
    drawBoth();
  } else {
    startSweepLoop();
  }
}

if (reduceMotionQuery) {
  if (reduceMotionQuery.addEventListener) {
    reduceMotionQuery.addEventListener("change", applyMotionPreference);
  } else if (reduceMotionQuery.addListener) {
    reduceMotionQuery.addListener(applyMotionPreference);
  }
}

window.addEventListener("moondsp-theme", () => {
  cachedPal = palette();
  drawBoth();
});
window.addEventListener("moondsp-fonts", () => {
  drawBoth();
});
window.addEventListener("resize", () => {
  galleryHover = null;
  drawBoth();
});
if ("ResizeObserver" in window) {
  const observer = new ResizeObserver(drawBoth);
  if (heroCanvas) observer.observe(heroCanvas);
  if (galleryCanvas) observer.observe(galleryCanvas);
}

syncReadouts();
drawBoth();
if (!reducedMotion) startSweepLoop();

(async () => {
  try {
    engine = await import("../engine/moondsp.js");
    heroScope = JSON.parse(
      engine.analyze(state.sr, state.cutoff, state.windowKind, state.filter, state.signal),
    );
    windowSet = JSON.parse(engine.windows(160));
    syncReadouts();
    syncMeters();
    drawBoth();
  } catch (error) {
    drawBoth();
  }
})();
