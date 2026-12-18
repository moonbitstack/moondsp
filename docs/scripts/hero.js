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
const reduceMotionQuery = window.matchMedia
  ? window.matchMedia("(prefers-reduced-motion: reduce)")
  : null;

const WINDOW_NAMES = ["HANN", "HAMMING", "BLACKMAN"];
const state = { sr: 16000, cutoff: 2000, windowKind: 0, filter: 1, signal: 0 };
let engine = null;
let heroScope = null;
let windowSet = null;
let cachedPal = null;
let animationId = 0;
let lastFrameTime = 0;
let sweepPhase = 0;
let reducedMotion = reduceMotionQuery ? reduceMotionQuery.matches : false;

function token(name) {
  return getComputedStyle(document.documentElement).getPropertyValue(name).trim();
}

function palette() {
  return {
    grid: token("--canvas-grid"),
    gridStrong: token("--canvas-grid-strong"),
    raw: token("--canvas-raw"),
    trace: token("--canvas-trace"),
    glow: token("--canvas-glow"),
    text: token("--canvas-text"),
    warm: token("--canvas-map-warm"),
  };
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
  const pad = { l: 20, r: 18, t: 16, b: 24 };
  const pw = Math.max(10, w - pad.l - pad.r);
  const ph = Math.max(10, h - pad.t - pad.b);
  drawGrid(ctx, pad.l, pad.t, pw, ph, pal, 10, 4);
  if (!windowSet) {
    ctx.fillStyle = pal.text;
    ctx.font = "500 11px 'IBM Plex Mono', monospace";
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.fillText("compiled engine not loaded", pad.l + pw / 2, pad.t + ph / 2);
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
    ctx.beginPath();
    for (let i = 0; i < values.length; i += 1) {
      const x = pad.l + (pw * i) / (values.length - 1);
      const y = pad.t + ph - values[i] * (ph - 10) - 5;
      if (i === 0) ctx.moveTo(x, y);
      else ctx.lineTo(x, y);
    }
    ctx.globalAlpha = key === "kaiser" ? 0.75 : 0.95;
    ctx.strokeStyle = color;
    ctx.lineWidth = width;
    ctx.lineJoin = "round";
    if (glow) {
      ctx.shadowColor = glow;
      ctx.shadowBlur = 10;
    } else {
      ctx.shadowBlur = 0;
    }
    ctx.stroke();
    ctx.shadowBlur = 0;
    ctx.globalAlpha = 1;
  });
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

let analysisTimer = 0;

function runAnalysis() {
  if (!engine) return;
  try {
    heroScope = JSON.parse(
      engine.analyze(state.sr, state.cutoff, state.windowKind, state.filter, state.signal),
    );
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
window.addEventListener("resize", drawBoth);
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
    drawBoth();
  } catch (error) {
    drawBoth();
  }
})();
