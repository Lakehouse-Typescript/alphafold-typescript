import type { ReportData } from "./report.js";

const el = (id: string) => document.getElementById(id)!;
const text = (id: string, value: string) => {
  el(id).textContent = value;
};
const data: ReportData = JSON.parse(el("data").textContent!);
const { summary, points, labels, scores, pae } = data;
const { structure, summary: global } = summary;
const canvas = (id: string) => el(id) as HTMLCanvasElement;
const trace = canvas("trace"),
  map = canvas("map"),
  profile = canvas("profile");
text("title", data.title);
text("credit", data.credit);
document.title = data.title + " · AlphaFold";
text(
  "sub",
  structure
    ? [
        structure.format === "pdb" ? "PDB" : "mmCIF",
        structure.chains.length +
          " chain" +
          (structure.chains.length === 1 ? "" : "s"),
        structure.residueCount + " residues",
        structure.atomCount.toLocaleString("en-US") + " atoms",
      ].join("  ·  ")
    : "Confidence report",
);
function metric(label: string, value: string) {
  const cell = document.createElement("div");
  const title = document.createElement("small"),
    number = document.createElement("b");
  title.textContent = label;
  number.textContent = value;
  cell.append(number, title);
  el("metrics").append(cell);
}
const local =
  summary.atomConfidence ??
  summary.residueConfidence ??
  structure?.residueConfidence;
if (local)
  metric(
    summary.atomConfidence ? "Mean atom pLDDT" : "Mean pLDDT",
    local.mean.toFixed(2),
  );
if (summary.pae) metric("Mean PAE", summary.pae.mean.toFixed(2) + " Å");
if (summary.af2Scores) {
  const { ptm, iptm, rankingConfidence } = summary.af2Scores;
  if (ptm !== undefined) metric("pTM", ptm.toFixed(3));
  if (iptm !== undefined) metric("ipTM", iptm.toFixed(3));
  if (rankingConfidence !== undefined)
    metric("Ranking confidence", rankingConfidence.toFixed(3));
}
if (global) {
  if (global.ptm !== null) metric("pTM", global.ptm.toFixed(2));
  if (global.iptm !== null) metric("ipTM", global.iptm.toFixed(2));
  metric("Ranking score", global.rankingScore.toFixed(3));
  metric("Disordered", (global.fractionDisordered * 100).toFixed(1) + "%");
  metric("Clash", global.hasClash ? "Yes" : "No");
}
const hasScores = scores.some((x) => x !== null);
el("map-panel").hidden = !pae;
el("trace-panel").hidden = !points.length;
el("profile-panel").hidden = !hasScores;
if (!points.length && hasScores) el("profile-panel").append(el("legend"));
el("unscored").hidden = !scores.includes(null);
if (!pae || !points.length) el("views").classList.add("single");
if (data.axis === "Atom") text("profile-title", "Confidence by atom");
const clamp = (v: number, min: number, max: number) =>
  Math.max(min, Math.min(max, v));
const color = (s: number | null) =>
  s === null
    ? "#899aa5"
    : s >= 90
      ? "#0053d6"
      : s >= 70
        ? "#27b9e7"
        : s >= 50
          ? "#f0c631"
          : "#f58235";
function surface(c: HTMLCanvasElement) {
  const w = c.clientWidth,
    h = c.clientHeight,
    dpr = Math.min(devicePixelRatio || 1, 2);
  if (c.width !== Math.round(w * dpr) || c.height !== Math.round(h * dpr)) {
    c.width = Math.round(w * dpr);
    c.height = Math.round(h * dpr);
  }
  const ctx = c.getContext("2d")!;
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, w, h);
  return { ctx, w, h };
}
let active = 0,
  angle = 0.38,
  pitch = -0.28,
  zoom = 1;
let projected: number[][] = [];
let traceImage: ImageData | undefined;
let markerRadius = 5;
const center = [0, 1, 2].map(
  (k) => points.reduce((sum, p) => sum + p.xyz[k], 0) / points.length,
);
const coords = points.map((p) => p.xyz.map((v, k) => v - center[k]));
const radius = coords.reduce((r, p) => Math.max(r, Math.hypot(...p)), 1);
function drawTrace() {
  if (!points.length) return;
  const { ctx, w, h } = surface(trace);
  if (!w || !h) return;
  const ca = Math.cos(angle),
    sa = Math.sin(angle),
    cb = Math.cos(pitch),
    sb = Math.sin(pitch);
  const scale = (zoom * Math.min(w * 0.46, h * 0.53)) / radius;
  projected = coords.map(([x, y, z]) => {
    const u = x * ca + z * sa,
      v = z * ca - x * sa;
    return [
      w / 2 + scale * u,
      h / 2 - scale * (y * cb - v * sb),
      (y * sb + v * cb) / radius,
    ];
  });
  const thickness = clamp(scale * 1.6, 2, 20);
  const parts: {
    start: number[];
    end: number[];
    depth: number;
    score: number | null;
  }[] = [];
  for (let i = 0; i < points.length; i++) {
    const end = projected[i];
    if (!points[i].link) {
      if (!points[i + 1]?.link)
        parts.push({ start: end, end, depth: end[2], score: scores[i] });
      continue;
    }
    const a = projected[i - 1],
      b = end;
    const p = points[i - 1].link ? projected[i - 2] : a;
    const q = points[i + 1]?.link ? projected[i + 1] : b;
    const steps = points.length > 2000 ? 1 : 6;
    let last = a;
    for (let k = 1; k <= steps; k++) {
      const t = k / steps;
      const cur = a.map(
        (x, j) =>
          0.5 *
          (2 * x +
            (-p[j] + b[j]) * t +
            (2 * p[j] - 5 * x + 4 * b[j] - q[j]) * t * t +
            (-p[j] + 3 * x - 3 * b[j] + q[j]) * t * t * t),
      );
      parts.push({
        start: last,
        end: cur,
        depth: (last[2] + cur[2]) / 2,
        score: scores[t < 0.5 ? i - 1 : i],
      });
      last = cur;
    }
  }
  // Rasterize the swept backbone with a depth buffer so crossings stay
  // continuous even when two projected segments share the same midpoint.
  const ratio = trace.width / w,
    width = trace.width,
    height = trace.height;
  const pixels = ctx.createImageData(width, height);
  const zbuffer = new Float32Array(width * height).fill(-Infinity);
  const r = thickness * ratio * 0.5;
  const depthScale = radius * scale * ratio;
  for (const part of parts) {
    const { start: a, end: b, score } = part;
    const dx = ratio * (b[0] - a[0]),
      dy = ratio * (b[1] - a[1]),
      dz = (b[2] - a[2]) * depthScale;
    const samples = Math.max(
      1,
      Math.ceil(Math.hypot(dx, dy, dz) / Math.max(0.8, r * 0.18)),
    );
    const base = parseInt(color(score).slice(1), 16);
    const red = base >> 16,
      green = (base >> 8) & 255,
      blue = base & 255;
    for (let step = 0; step <= samples; step++) {
      const t = step / samples,
        cx = a[0] * ratio + t * dx,
        cy = a[1] * ratio + t * dy,
        cz = a[2] * depthScale + t * dz;
      const minX = Math.max(0, Math.floor(cx - r)),
        maxX = Math.min(width - 1, Math.ceil(cx + r));
      const minY = Math.max(0, Math.floor(cy - r)),
        maxY = Math.min(height - 1, Math.ceil(cy + r));
      for (let y = minY; y <= maxY; y++) {
        const ny = (y + 0.5 - cy) / r,
          ny2 = ny * ny;
        for (let x = minX; x <= maxX; x++) {
          const nx = (x + 0.5 - cx) / r,
            d2 = nx * nx + ny2;
          if (d2 > 1) continue;
          const nz = Math.sqrt(1 - d2),
            z = cz + r * nz,
            k = y * width + x;
          if (z <= zbuffer[k]) continue;
          zbuffer[k] = z;
          const light = Math.max(0, -0.32 * nx - 0.57 * ny + 0.76 * nz);
          const brightness = 0.61 + 0.49 * light;
          const highlight =
            85 * Math.max(0, -0.17 * nx - 0.3 * ny + 0.939 * nz) ** 24;
          const fog = clamp(0.14 - 0.17 * part.depth, 0, 0.42);
          pixels.data[k * 4] =
            (red * brightness + highlight) * (1 - fog) + 245 * fog;
          pixels.data[k * 4 + 1] =
            (green * brightness + highlight) * (1 - fog) + 248 * fog;
          pixels.data[k * 4 + 2] =
            (blue * brightness + highlight) * (1 - fog) + 255 * fog;
          pixels.data[k * 4 + 3] = 255;
        }
      }
    }
  }
  traceImage = pixels;
  markerRadius = Math.max(5, thickness * 0.55);
  drawMarker();
}

// Moving the selection only changes the marker on the current projection.
function drawMarker() {
  if (!traceImage) return;
  const ctx = trace.getContext("2d")!;
  ctx.putImageData(traceImage, 0, 0);
  const [x, y] = projected[active];
  ctx.beginPath();
  ctx.arc(x, y, markerRadius, 0, 2 * Math.PI);
  ctx.fillStyle = color(scores[active]);
  ctx.fill();
  ctx.lineWidth = 5;
  ctx.strokeStyle = "white";
  ctx.stroke();
  ctx.lineWidth = 2;
  ctx.strokeStyle = "#072c40";
  ctx.stroke();
  text("point", labels[active]);
}

function drawProfile() {
  if (!hasScores) return;
  const { ctx, w, h } = surface(profile);
  const left = 31,
    width = w - left - 10,
    base = h - 22,
    top = 9;
  ctx.font = "11px system-ui";
  ctx.textAlign = "left";
  ctx.fillStyle = "#526b75";
  const y = (v: number) => base - (v * (base - top)) / 100;
  for (const tick of [0, 50, 100]) {
    ctx.fillText(String(tick), 1, y(tick) + 3);
    ctx.fillStyle = "#e1e9ea";
    ctx.fillRect(left, y(tick), width, 1);
    ctx.fillStyle = "#526b75";
  }
  const step = width / scores.length;
  for (const [i, v] of scores.entries())
    if (v !== null) {
      ctx.fillStyle = color(v);
      ctx.fillRect(
        left + i * step,
        y(v),
        Math.max(0.7, step - 0.6),
        base - y(v),
      );
    }
  ctx.fillStyle = "#526b75";
  const ticks = Math.min(Math.floor(width / 65), scores.length - 1);
  for (let i = 0; i <= ticks; i++) {
    const pos = Math.round((i * (scores.length - 1)) / (ticks || 1));
    ctx.textAlign = i === 0 ? "left" : i === ticks ? "right" : "center";
    ctx.fillText(
      String(pos + 1),
      left + step * (pos + (i === ticks ? 1 : 0)),
      h - 4,
    );
  }
  ctx.fillStyle = "#102e3d";
  ctx.fillRect(left + step * (active + 0.5) - 1, 3, 2, base);
  text(
    "profile-detail",
    labels[active] + " · " + (scores[active]?.toFixed(2) ?? "—") + " pLDDT",
  );
}

let row = 0,
  col = 0;
const heat = document.createElement("canvas");
if (pae) {
  const n = pae.length;
  const size = (heat.width = heat.height = Math.min(n, 1536));
  const context = heat.getContext("2d")!;
  const img = context.createImageData(size, size);
  const stops = [
    [3, 79, 74],
    [64, 173, 148],
    [211, 238, 225],
    [252, 252, 246],
  ];
  for (let i = 0; i < size; i++)
    for (let j = 0; j < size; j++) {
      const value = pae[Math.floor((i * n) / size)][Math.floor((j * n) / size)];
      const f = clamp(value / (data.maxPae || 1), 0, 1) * 3;
      const k = Math.min(2, Math.floor(f)),
        index = (i * size + j) * 4;
      for (let c = 0; c < 3; c++)
        img.data[index + c] =
          stops[k][c] + (stops[k + 1][c] - stops[k][c]) * (f - k);
      img.data[index + 3] = 255;
    }
  context.putImageData(img, 0, 0);
  text("dimensions", n + " × " + n);
  text("ceiling", data.maxPae!.toFixed(2) + " Å");
}
function drawMap() {
  if (!pae) return;
  const { ctx, w, h } = surface(map),
    n = pae.length;
  ctx.imageSmoothingEnabled = false;
  ctx.drawImage(heat, 0, 0, w, h);
  const x = ((col + 0.5) * w) / n,
    y = ((row + 0.5) * h) / n;
  ctx.lineWidth = 1;
  ctx.strokeStyle = "#f4c346";
  ctx.beginPath();
  ctx.moveTo(x, 0);
  ctx.lineTo(x, h);
  ctx.moveTo(0, y);
  ctx.lineTo(w, y);
  ctx.stroke();
  const name = (i: number) => data.tokenLabels?.[i] ?? String(i + 1);
  text(
    "map-detail",
    "Row " +
      name(row) +
      " · Col " +
      name(col) +
      " · " +
      pae[row][col].toFixed(2) +
      " Å",
  );
}
function select(index: number) {
  const next = clamp(index, 0, scores.length - 1);
  if (next === active) return;
  active = next;
  drawMarker();
  drawProfile();
}
function selectPair(i: number, j: number) {
  row = clamp(i, 0, pae!.length - 1);
  col = clamp(j, 0, pae!.length - 1);
  if (!data.tokenLabels && scores.length === pae!.length) select(col);
  drawMap();
}
map.onpointerdown = map.onpointermove = (e) =>
  selectPair(
    Math.floor((e.offsetY / map.clientHeight) * pae!.length),
    Math.floor((e.offsetX / map.clientWidth) * pae!.length),
  );
profile.onpointerdown = profile.onpointermove = (e) =>
  select(
    Math.floor(((e.offsetX - 31) / (profile.clientWidth - 41)) * scores.length),
  );
function selectNearest(e: PointerEvent) {
  let nearest = 22,
    next = active;
  for (const [i, [x, y]] of projected.entries()) {
    const d = Math.hypot(e.offsetX - x, e.offsetY - y);
    if (d < nearest) {
      nearest = d;
      next = i;
    }
  }
  select(next);
}
let drag: number[] | null = null;
trace.onpointerdown = (e) => {
  selectNearest(e);
  drag = [e.clientX, e.clientY];
  trace.setPointerCapture(e.pointerId);
};
trace.onlostpointercapture = () => {
  drag = null;
};
trace.onpointermove = (e) => {
  if (drag) {
    angle += (e.clientX - drag[0]) * 0.012;
    pitch += (e.clientY - drag[1]) * 0.012;
    drag = [e.clientX, e.clientY];
    drawTrace();
  } else selectNearest(e);
};
trace.addEventListener(
  "wheel",
  (e) => {
    if (e.ctrlKey || e.metaKey || e.altKey) return;
    e.preventDefault();
    zoom = clamp(zoom * Math.exp(-0.001 * e.deltaY), 0.3, 6);
    drawTrace();
  },
  { passive: false },
);
el("reset").onclick = () => {
  angle = 0.38;
  pitch = -0.28;
  zoom = 1;
  drawTrace();
};
for (const c of [trace, profile, map])
  c.onkeydown = (e) => {
    if (e.ctrlKey || e.metaKey || e.altKey || e.isComposing) return;
    const dx = Number(e.key === "ArrowRight") - Number(e.key === "ArrowLeft");
    const dy = Number(e.key === "ArrowDown") - Number(e.key === "ArrowUp");
    if (e.key === "Home" || e.key === "End") {
      const first = e.key === "Home";
      if (c === map) selectPair(row, first ? 0 : pae!.length - 1);
      else select(first ? 0 : scores.length - 1);
      e.preventDefault();
      return;
    }
    if (c === trace && ["+", "=", "-"].includes(e.key)) {
      zoom = clamp(zoom * (e.key === "-" ? 0.85 : 1.15), 0.3, 6);
      drawTrace();
      e.preventDefault();
      return;
    }
    if (!dx && !dy) return;
    e.preventDefault();
    if (c === trace && !e.shiftKey) {
      angle += 0.14 * dx;
      pitch += 0.14 * dy;
      drawTrace();
    } else if (c === map) selectPair(row + dy, col + dx);
    else select(active + dx + dy);
  };
const resize = () => {
  drawTrace();
  drawMap();
  drawProfile();
};
new ResizeObserver(resize).observe(el("views"));
window.addEventListener("resize", resize);
resize();
