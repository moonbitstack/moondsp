// Overview page traces. The compiled engine supplies both datasets.
const heroCanvas = document.getElementById("hero-scope");
const galleryCanvas = document.getElementById("window-gallery");
let heroScope = null;
let windowSet = null;
let heroFrame = 0;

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
  if (canvas.width !== Math.round(w * dpr) || canvas.height !== Math.round(h * dpr)) {
    canvas.width = Math.round(w * dpr);
    canvas.height = Math.round(h * dpr);
  }
  const ctx = canvas.getContext("2d");
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return { ctx, w, h };
}

function grid(ctx, x, y, w, h, pal, cols, rows) {
  ctx.save();
  ctx.strokeStyle = pal.grid;
  ctx.lineWidth = 1;
  for (let i = 0; i <= cols; i += 1) {
    const gx = x + (w * i) / cols;
    ctx.beginPath();
    ctx.moveTo(gx + 0.5, y);
    ctx.lineTo(gx + 0.5, y + h);
    ctx.stroke();
  }
  for (let i = 0; i <= rows; i += 1) {
    const gy = y + (h * i) / rows;
    ctx.beginPath();
    ctx.moveTo(x, gy + 0.5);
    ctx.lineTo(x + w, gy + 0.5);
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
  ctx.restore();
}

function drawHero() {
  if (!heroCanvas) return;
  const { ctx, w, h } = fit(heroCanvas);
  const pal = palette();
  ctx.fillStyle = pal.bg;
  ctx.fillRect(0, 0, w, h);
  const pad = { l: 40, r: 14, t: 14, b: 24 };
  const pw = Math.max(10, w - pad.l - pad.r);
  const ph = Math.max(10, h - pad.t - pad.b);
  grid(ctx, pad.l, pad.t, pw, ph, pal, 10, 8);
  if (!heroScope) {
    ctx.fillStyle = pal.text;
    ctx.font = "500 11px 'IBM Plex Mono', monospace";
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.fillText("engine not built", pad.l + pw / 2, pad.t + ph / 2);
    return;
  }
  const raw = heroScope.time || [];
  const filtered = heroScope.filtered || [];
  let peak = 0.001;
  for (const v of raw) peak = Math.max(peak, Math.abs(v));
  for (const v of filtered) peak = Math.max(peak, Math.abs(v));
  const mid = pad.t + ph / 2;
  const scale = peak * 1.12;
  const stroke = (values, color, width, glow) => {
    if (values.length < 2) return;
    ctx.beginPath();
    for (let i = 0; i < values.length; i += 1) {
      const x = pad.l + (pw * i) / (values.length - 1);
      const y = mid - (values[i] / scale) * (ph / 2);
      if (i === 0) ctx.moveTo(x, y);
      else ctx.lineTo(x, y);
    }
    ctx.strokeStyle = color;
    ctx.lineWidth = width;
    ctx.lineJoin = "round";
    ctx.shadowColor = glow ? pal.glow : "transparent";
    ctx.shadowBlur = glow ? 10 : 0;
    ctx.stroke();
    ctx.shadowBlur = 0;
  };
  stroke(raw, pal.raw, 1.1, false);
  stroke(filtered, pal.trace, 1.7, true);

  ctx.fillStyle = pal.text;
  ctx.font = "500 9px 'IBM Plex Mono', monospace";
  ctx.textAlign = "right";
  ctx.textBaseline = "middle";
  ctx.fillText("+" + scale.toFixed(1), pad.l - 6, pad.t + 2);
  ctx.fillText("0", pad.l - 6, mid);
  ctx.fillText("-" + scale.toFixed(1), pad.l - 6, pad.t + ph - 2);
  const duration = (raw.length / heroScope.sr) * 1000;
  ctx.textAlign = "left";
  ctx.textBaseline = "top";
  ctx.fillText("0 ms", pad.l, pad.t + ph + 7);
  ctx.textAlign = "center";
  ctx.fillText((duration / 2).toFixed(1) + " ms", pad.l + pw / 2, pad.t + ph + 7);
  ctx.textAlign = "right";
  ctx.fillText(duration.toFixed(1) + " ms", pad.l + pw, pad.t + ph + 7);
}

function drawGallery() {
  if (!galleryCanvas) return;
  const { ctx, w, h } = fit(galleryCanvas);
  const pal = palette();
  ctx.fillStyle = pal.bg;
  ctx.fillRect(0, 0, w, h);
  const pad = { l: 18, r: 18, t: 16, b: 22 };
  const pw = Math.max(10, w - pad.l - pad.r);
  const ph = Math.max(10, h - pad.t - pad.b);
  grid(ctx, pad.l, pad.t, pw, ph, pal, 10, 4);
  if (!windowSet) {
    ctx.fillStyle = pal.text;
    ctx.font = "500 11px 'IBM Plex Mono', monospace";
    ctx.textAlign = "center";
    ctx.textBaseline = "middle";
    ctx.fillText("engine not built", pad.l + pw / 2, pad.t + ph / 2);
    return;
  }
  const trace = parseRgb(pal.trace);
  const warm = parseRgb(pal.warm);
  const text = parseRgb(pal.text);
  const series = [
    ["hann", rgbText(trace), 1.9],
    ["hamming", rgbText(warm), 1.6],
    ["blackman", rgbText(mixRgb(trace, warm, 0.5)), 1.5],
    ["kaiser", rgbText(text), 1.2],
  ];
  series.forEach(([key, color, width], index) => {
    const values = windowSet[key];
    if (!Array.isArray(values) || values.length < 2) return;
    ctx.beginPath();
    for (let i = 0; i < values.length; i += 1) {
      const x = pad.l + (pw * i) / (values.length - 1);
      const y = pad.t + ph - values[i] * (ph - 8) - 4;
      if (i === 0) ctx.moveTo(x, y);
      else ctx.lineTo(x, y);
    }
    ctx.strokeStyle = color;
    ctx.lineWidth = width;
    ctx.lineJoin = "round";
    if (index === 0) {
      ctx.shadowColor = pal.glow;
      ctx.shadowBlur = 10;
    }
    ctx.stroke();
    ctx.shadowBlur = 0;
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
  window.cancelAnimationFrame(heroFrame);
  heroFrame = window.requestAnimationFrame(() => {
    drawHero();
    drawGallery();
  });
}

window.addEventListener("moondsp-theme", drawBoth);
window.addEventListener("moondsp-fonts", drawBoth);
window.addEventListener("resize", drawBoth);
if ("ResizeObserver" in window) {
  const observer = new ResizeObserver(drawBoth);
  if (heroCanvas) observer.observe(heroCanvas);
  if (galleryCanvas) observer.observe(galleryCanvas);
}
drawBoth();

(async () => {
  try {
    const engine = await import("../engine/moondsp.js");
    heroScope = JSON.parse(engine.analyze(16000, 2000, 0, 1, 0));
    windowSet = JSON.parse(engine.windows(160));
    const sr = document.getElementById("hero-sr");
    const win = document.getElementById("hero-win");
    const cut = document.getElementById("hero-cut");
    if (sr) sr.textContent = String(Math.round(heroScope.sr));
    if (win) win.textContent = heroScope.window.toUpperCase();
    if (cut) cut.textContent = String(Math.round(heroScope.cutoffHz));
    drawBoth();
  } catch (error) {
    drawBoth();
  }
})();
