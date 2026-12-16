// Lightweight SVG charts and shared result widgets.
import { h, fmt, dcrClass } from "./core.js";

export function niceTicks(lo, hi, n = 5) {
  if (!Number.isFinite(lo) || !Number.isFinite(hi)) return [0, 1];
  if (hi - lo < 1e-12) { hi = lo + 1; }
  const span = hi - lo;
  const step0 = span / n;
  const mag = Math.pow(10, Math.floor(Math.log10(step0)));
  const err = step0 / mag;
  const step = (err >= 7.5 ? 10 : err >= 3.5 ? 5 : err >= 1.5 ? 2 : 1) * mag;
  const t = [];
  for (let v = Math.ceil(lo / step - 1e-9) * step; v <= hi + step * 1e-9; v += step) t.push(Math.abs(v) < step * 1e-9 ? 0 : v);
  return t;
}

let tipEl;
function tip() { if (!tipEl) { tipEl = h("div", { class: "tip" }); document.body.appendChild(tipEl); } return tipEl; }

/**
 * Line / area chart.
 * series: [{x:[], y:[], color, fill:true|false, label, width, dash, y0}]  (y0: baseline series for band fill)
 * opts: {height, xLabel, yUnit, xUnit, invertY, marks:[{x,y,label,color}], xDomain, yDomain, zero:true, points}
 */
export function lineChart(series, opts = {}) {
  const W = 760, H = opts.height || 210, m = { l: 54, r: 16, t: 14, b: 30 };
  const iw = W - m.l - m.r, ih = H - m.t - m.b;
  let xs = [], ys = [];
  series.forEach(s => { xs = xs.concat(s.x); ys = ys.concat(s.y.filter(Number.isFinite)); if (s.y0) ys = ys.concat(s.y0); });
  (opts.marks || []).forEach(mk => ys.push(mk.y));
  let [x0, x1] = opts.xDomain || [Math.min(...xs), Math.max(...xs)];
  let y0 = Math.min(0, ...ys), y1 = Math.max(0, ...ys);
  if (opts.yDomain) [y0, y1] = opts.yDomain;
  if (y1 - y0 < 1e-9) { y1 = y0 + 1; }
  const pad = (y1 - y0) * 0.12; y1 += pad; if (y0 < 0) y0 -= pad;
  const yt = niceTicks(y0, y1, 4), xt = niceTicks(x0, x1, 8);
  y0 = Math.min(y0, yt[0]); y1 = Math.max(y1, yt[yt.length - 1]);
  const inv = !!opts.invertY;
  const X = v => m.l + (v - x0) / (x1 - x0 || 1) * iw;
  const Y = v => inv ? m.t + (v - y0) / (y1 - y0) * ih : m.t + ih - (v - y0) / (y1 - y0) * ih;
  const svg = h("svg", { class: "chart", viewBox: `0 0 ${W} ${H}`, preserveAspectRatio: "none", style: { height: H + "px" } });
  const g = h("g", { class: "grid" });
  yt.forEach(v => { g.append(h("line", { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v) }), h("text", { x: m.l - 6, y: Y(v) + 4, "text-anchor": "end" }, fmt(v, Math.abs(yt[1] - yt[0]) < 1 ? 2 : 0))); });
  xt.forEach(v => { g.append(h("text", { x: X(v), y: H - 10, "text-anchor": "middle" }, fmt(v, Math.abs(xt[1] - xt[0]) < 1 ? 1 : 0))); });
  svg.append(g);
  if (opts.xLabel) svg.append(h("text", { x: W - m.r, y: H - 10, "text-anchor": "end" }, opts.xLabel));
  svg.append(h("line", { class: "zero", x1: m.l, x2: W - m.r, y1: Y(0), y2: Y(0) }));
  for (const s of series) {
    const pts = s.x.map((x, i) => [X(x), Y(s.y[i])]).filter(p => Number.isFinite(p[1]));
    if (!pts.length) continue;
    if (s.fill) {
      const base = s.y0 ? s.x.map((x, i) => [X(x), Y(s.y0[i])]).reverse() : [[pts[pts.length - 1][0], Y(0)], [pts[0][0], Y(0)]];
      svg.append(h("polygon", { points: pts.concat(base).map(p => p.join(",")).join(" "), fill: s.color, "fill-opacity": s.fillOpacity ?? 0.13, stroke: "none" }));
    }
    svg.append(h("polyline", { points: pts.map(p => p.join(",")).join(" "), fill: "none", stroke: s.color, "stroke-width": s.width || 1.8, "stroke-dasharray": s.dash || null, "vector-effect": "non-scaling-stroke", "stroke-linejoin": "round" }));
  }
  for (const mk of opts.marks || []) {
    const cx = X(mk.x), cy = Y(mk.y);
    svg.append(h("circle", { cx, cy, r: 3.5, fill: mk.color || "#0f172a" }));
    const right = cx < m.l + iw * 0.7;
    const above = inv ? mk.y < 0 : mk.y >= 0;
    svg.append(h("text", { class: "lbl", x: cx + (right ? 7 : -7), y: cy + (above ? -7 : 14), "text-anchor": right ? "start" : "end" }, mk.label));
  }
  // hover
  const cross = h("line", { x1: 0, x2: 0, y1: m.t, y2: m.t + ih, stroke: "#94a3b8", "stroke-dasharray": "3 3", visibility: "hidden" });
  svg.append(cross);
  const ov = h("rect", { x: m.l, y: m.t, width: iw, height: ih, fill: "transparent" });
  ov.addEventListener("mousemove", ev => {
    const r = svg.getBoundingClientRect();
    const px = (ev.clientX - r.left) / r.width * W;
    const xv = x0 + (px - m.l) / iw * (x1 - x0);
    cross.setAttribute("x1", px); cross.setAttribute("x2", px); cross.setAttribute("visibility", "visible");
    const lines = [`${opts.xName || "x"} = ${fmt(xv, 2)} ${opts.xUnit || ""}`];
    for (const s of series) {
      if (!s.label) continue;
      let best = 0, bd = Infinity;
      s.x.forEach((x, i) => { const d = Math.abs(x - xv); if (d < bd) { bd = d; best = i; } });
      lines.push(`${s.label}: ${fmt(s.y[best], opts.yDigits ?? 2)} ${opts.yUnit || ""}`);
    }
    const t = tip(); t.innerHTML = lines.join("<br>"); t.style.display = "block";
    t.style.left = ev.clientX + 14 + "px"; t.style.top = ev.clientY + 12 + "px";
  });
  ov.addEventListener("mouseleave", () => { tip().style.display = "none"; cross.setAttribute("visibility", "hidden"); });
  svg.append(ov);
  return svg;
}

/** XY chart with arbitrary curves and point markers (interaction diagrams, column curves). */
export function xyChart({ curves = [], points = [], xLabel = "", yLabel = "", height = 260, xMin = 0, yMin = 0, xDec = 0, yDec = 0 }) {
  const W = 420, H = height, m = { l: 50, r: 12, t: 12, b: 40 };
  const iw = W - m.l - m.r, ih = H - m.t - m.b;
  const all = curves.flatMap(c => c.pts).concat(points.map(p => [p.x, p.y]));
  let x1 = Math.max(1e-6, ...all.map(p => p[0])) * 1.08, y1 = Math.max(1e-6, ...all.map(p => p[1])) * 1.08;
  const x0 = Math.min(xMin, ...all.map(p => p[0])), y0 = Math.min(yMin, ...all.map(p => p[1]));
  const xt = niceTicks(x0, x1, 5), yt = niceTicks(y0, y1, 5);
  x1 = Math.max(x1, xt[xt.length - 1]); y1 = Math.max(y1, yt[yt.length - 1]);
  const X = v => m.l + (v - x0) / (x1 - x0) * iw, Y = v => m.t + ih - (v - y0) / (y1 - y0) * ih;
  const svg = h("svg", { class: "chart xy", viewBox: `0 0 ${W} ${H}` });
  const g = h("g", { class: "grid" });
  yt.forEach(v => g.append(h("line", { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v) }), h("text", { x: m.l - 6, y: Y(v) + 4, "text-anchor": "end" }, fmt(v, yDec))));
  xt.forEach(v => g.append(h("line", { x1: X(v), x2: X(v), y1: m.t, y2: m.t + ih }), h("text", { x: X(v), y: H - 22, "text-anchor": "middle" }, fmt(v, xDec))));
  svg.append(g);
  svg.append(h("text", { x: m.l + iw / 2, y: H - 5, "text-anchor": "middle" }, xLabel));
  svg.append(h("text", { x: 12, y: m.t + ih / 2, "text-anchor": "middle", transform: `rotate(-90 12 ${m.t + ih / 2})` }, yLabel));
  for (const c of curves) {
    const d = c.pts.map(p => `${X(p[0])},${Y(p[1])}`).join(" ");
    if (c.fill) svg.append(h("polygon", { points: d + ` ${X(c.pts[c.pts.length - 1][0])},${Y(0)} ${X(c.pts[0][0])},${Y(0)}`, fill: c.color, "fill-opacity": .1 }));
    svg.append(h("polyline", { points: d, fill: "none", stroke: c.color, "stroke-width": 2, "stroke-dasharray": c.dash || null }));
  }
  for (const p of points) {
    const c = h("circle", { cx: X(p.x), cy: Y(p.y), r: p.r || 4, fill: p.color || "#f97316", stroke: "#fff", "stroke-width": 1.2 });
    if (p.title) c.append(h("title", {}, p.title));
    svg.append(c);
    if (p.label) svg.append(h("text", { class: "lbl", x: X(p.x) + 7, y: Y(p.y) - 6 }, p.label));
  }
  return svg;
}

// ------------------------------------------------------------ result widgets
export function banner(ok, title, meta, dcr, label = "Max DCR", info = null) {
  // info: {badge, value} for modules that report loads rather than a pass/fail check
  if (info) return h("div", { class: "banner info" },
    h("span", { class: "badge" }, info.badge),
    h("div", {}, h("div", { class: "title" }, title), h("div", { class: "meta" }, meta)),
    h("div", { class: "big" }, h("div", { class: "v" }, info.value), h("div", { class: "l" }, label)));
  return h("div", { class: "banner " + (ok ? "ok" : "bad") },
    h("span", { class: "badge" }, ok ? "PASS" : "FAIL"),
    h("div", {}, h("div", { class: "title" }, title), h("div", { class: "meta" }, meta)),
    h("div", { class: "big" }, h("div", { class: "v c-" + dcrClass(dcr) }, fmt(dcr, 2)), h("div", { class: "l" }, label)));
}

export function dcrBars(items) {
  return h("div", { class: "dcr-list" }, items.filter(Boolean).map(([name, d, sub]) => {
    const c = dcrClass(d);
    const w = Math.min(Math.max(d || 0, 0), 1.25) / 1.25 * 100;
    return h("div", { class: "dcr", title: sub || "" },
      h("div", { class: "n" }, name),
      h("div", { class: "bar" }, h("i", { class: "bg-" + c, style: { width: w + "%" } }), h("span", { class: "lim", style: { left: (100 / 1.25) + "%" } })),
      h("div", { class: "v c-" + c }, fmt(d, 2)));
  }));
}

export function checksTable(checks) {
  return h("div", { class: "scroll-x" }, h("table", { class: "data" },
    h("thead", {}, h("tr", {}, h("th", {}, "Check"), h("th", { class: "num" }, "Demand"), h("th", { class: "num" }, "Capacity / limit"), h("th", { class: "num" }, "DCR"), h("th", {}, ""), h("th", {}, "Reference"))),
    h("tbody", {}, checks.map(c => h("tr", {},
      h("td", {}, c.name, c.note ? h("div", { class: "ref" }, c.note) : null),
      h("td", { class: "num" }, fmt(c.demand, 2), " ", h("span", { class: "ref" }, c.unit || "")),
      h("td", { class: "num" }, (c.kind === "max" ? "≤ " : c.kind === "min" ? "≥ " : ""), fmt(c.capacity, 2), " ", h("span", { class: "ref" }, c.unit || "")),
      h("td", { class: "num" }, c.dcr === null || c.dcr === undefined ? "" : h("b", { class: "c-" + dcrClass(c.dcr) }, fmt(c.dcr, 2))),
      h("td", {}, h("span", { class: "pill " + (c.ok ? "ok" : "bad") }, c.ok ? "OK" : "NG")),
      h("td", { class: "ref" }, c.ref || ""))))));
}

export function stepsView(steps) {
  return h("div", { class: "steps" }, steps.map(s => s.heading ? h("div", { class: "sh" }, s.heading) :
    h("div", { class: "st" },
      h("div", {}, s.label, s.expr ? h("div", { class: "x" }, s.expr) : null),
      h("div", { class: "val" }, typeof s.value === "number" ? fmt(s.value, Math.abs(s.value) >= 100 ? 1 : Math.abs(s.value) >= 1 ? 2 : 3) : s.value, " ", h("span", { class: "ref" }, s.unit || "")),
      h("div", { class: "r" }, s.ref || ""))));
}

export function kv(pairs) {
  return h("dl", { class: "kv" }, pairs.filter(Boolean).flatMap(([k, v]) => [h("dt", {}, k), h("dd", {}, v)]));
}

export function stat(label, value, sub) {
  return h("div", { class: "stat" }, h("div", { class: "l" }, label), h("div", { class: "v" }, value), sub ? h("div", { class: "s" }, sub) : null);
}

export function notesList(notes) {
  return h("ul", { class: "notes" }, (notes || []).map(n => h("li", {}, n)));
}

export function propsTable(sec, keys) {
  const LABELS = { W: "Weight (plf)", A: "A (in²)", d: "d (in)", bf: "bf (in)", tw: "tw (in)", tf: "tf (in)", Ht: "H (in)", B: "B (in)",
    tdes: "t design (in)", OD: "OD (in)", Ix: "Ix (in⁴)", Zx: "Zx (in³)", Sx: "Sx (in³)", rx: "rx (in)", Iy: "Iy (in⁴)", Zy: "Zy (in³)",
    Sy: "Sy (in³)", ry: "ry (in)", J: "J (in⁴)", Cw: "Cw (in⁶)", rts: "rts (in)", ho: "ho (in)", kdes: "kdes (in)", "bf/2tf": "bf/2tf",
    "h/tw": "h/tw", "b/t": "b/t", "h/t": "h/t", "D/t": "D/t", b: "b (in)", t: "t (in)", y: "ȳ (in)", x: "x̄ (in)", rz: "rz (in)", ro: "r̄o (in)", H: "H" };
  keys = keys || Object.keys(LABELS);
  return kv(keys.filter(k => sec[k] !== undefined && sec[k] !== null).map(k => [LABELS[k] || k, fmt(sec[k], Math.abs(sec[k]) >= 100 ? 0 : Math.abs(sec[k]) >= 10 ? 1 : 3)]));
}
