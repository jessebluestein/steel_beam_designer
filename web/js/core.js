// Core helpers: DOM builder, API, formatting, persistence.

export function h(tag, attrs = {}, ...kids) {
  const ns = ["svg", "path", "line", "rect", "circle", "g", "text", "polygon", "polyline", "defs", "marker", "pattern", "tspan", "clipPath", "linearGradient", "stop", "ellipse"].includes(tag);
  const e = ns ? document.createElementNS("http://www.w3.org/2000/svg", tag) : document.createElement(tag);
  for (const [k, v] of Object.entries(attrs || {})) {
    if (v === null || v === undefined || v === false) continue;
    if (k === "class") e.setAttribute("class", v);
    else if (k === "style" && typeof v === "object") Object.assign(e.style, v);
    else if (k.startsWith("on") && typeof v === "function") e.addEventListener(k.slice(2).toLowerCase(), v);
    else if (k === "html") e.innerHTML = v;
    else if (k === "value" && !ns) e.value = v;
    else if (k === "checked" && !ns) e.checked = !!v;
    else e.setAttribute(k, v === true ? "" : v);
  }
  for (const k of kids.flat(Infinity)) {
    if (k === null || k === undefined || k === false) continue;
    e.appendChild(k instanceof Node ? k : document.createTextNode(String(k)));
  }
  return e;
}

export const $ = (s, r = document) => r.querySelector(s);

export async function api(path, body) {
  const opts = body === undefined ? {} : { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) };
  const r = await fetch(path, opts);
  let data;
  try { data = await r.json(); } catch { data = {}; }
  if (!r.ok) {
    let msg = data.error || data.detail || `Request failed (${r.status})`;
    if (Array.isArray(msg)) msg = msg.map(m => m.msg || JSON.stringify(m)).join("; ");
    throw new Error(msg);
  }
  return data;
}

const cache = {};
export async function cached(path) {
  if (!cache[path]) cache[path] = api(path).catch(e => { delete cache[path]; throw e; });
  return cache[path];
}

export function fmt(v, d = 2) {
  if (v === null || v === undefined || v === "" || Number.isNaN(v)) return "–";
  if (typeof v !== "number") return String(v);
  if (!Number.isFinite(v)) return "∞";
  const a = Math.abs(v);
  if (a !== 0 && a < 0.001) return v.toExponential(2);
  return v.toLocaleString("en-US", { minimumFractionDigits: d, maximumFractionDigits: d });
}
export const f0 = v => fmt(v, 0), f1 = v => fmt(v, 1), f2 = v => fmt(v, 2), f3 = v => fmt(v, 3);

export function frac(x, den = 16) {
  if (x === null || x === undefined || x === "") return "–";
  const whole = Math.floor(x + 1e-9);
  let n = Math.round((x - whole) * den), d = den;
  while (n && n % 2 === 0 && d > 1) { n /= 2; d /= 2; }
  if (n === 0) return `${whole}`;
  return whole ? `${whole}-${n}/${d}` : `${n}/${d}`;
}

export function dcrClass(d) {
  if (d === null || d === undefined) return "neutral";
  return d > 1.0 + 1e-9 ? "bad" : d > 0.9 ? "warn" : "ok";
}

export function debounce(fn, ms = 300) {
  let t;
  return (...a) => { clearTimeout(t); t = setTimeout(() => fn(...a), ms); };
}

export const store = {
  get(k, def) { try { const v = localStorage.getItem("sd:" + k); return v ? JSON.parse(v) : def; } catch { return def; } },
  set(k, v) { try { localStorage.setItem("sd:" + k, JSON.stringify(v)); } catch { /* full */ } },
};

export function clone(o) { return JSON.parse(JSON.stringify(o)); }

export function toast(msg) {
  let t = document.querySelector(".toast");
  if (!t) { t = h("div", { class: "toast" }); document.body.appendChild(t); }
  t.textContent = msg;
  t.classList.add("show");
  clearTimeout(t._t);
  t._t = setTimeout(() => t.classList.remove("show"), 2200);
}

export function download(name, text, type = "application/json") {
  const a = h("a", { href: URL.createObjectURL(new Blob([text], { type })), download: name });
  document.body.appendChild(a); a.click(); a.remove();
}

export function pickFile(accept = ".json") {
  return new Promise(res => {
    const i = h("input", { type: "file", accept });
    i.addEventListener("change", async () => { const f = i.files[0]; res(f ? await f.text() : null); });
    i.click();
  });
}

export const today = () => { const d = new Date(); return `${d.getMonth() + 1}/${d.getDate()}/${String(d.getFullYear()).slice(2)}`; };

// Icons (stroke, 24x24)
const P = {
  beam: "M3 8h18M3 16h18M7 8v8M17 8v8",
  composite: "M3 5h18v4H3zM7 9v2M12 9v2M17 9v2M5 11h14M12 11v8M5 19h14",
  wave: "M2 12c2-5 4-5 6 0s4 5 6 0 4-5 6 0M2 19h20",
  footing: "M9 3h6v11H9zM3 14h18v6H3z",
  wallfooting: "M10 3h4v11h-4zM5 14h14v6H5zM2 20h20",
  pole: "M12 2v20M9 10h6v12H9zM3 10h18",
  genbeam: "M3 9h18M5 9l-2 5h4zM19 9l-2 5h4zM3 18c4 3 14 3 18 0",
  woodcolumn: "M9 3h6v15H9zM5 18h14v3H5zM11 6v9M13 8v7",
  shearwall: "M4 7h16v13H4zM9.3 7v13M14.7 7v13M2 4h8M7.5 2L10 4 7.5 6M2 22h4M18 22h4",
  piles: "M3 5h18v4H3zM6 9v11M12 9v11M18 9v11",
  slab: "M2 14h20v4H2zM12 3v9M9 9l3 3 3-3",
  boef: "M3 8h18v3H3zM5 13v3M9 13v4M13 13v4M17 13v3M21 13v2M12 2v5",
  retwall: "M9 3h3v14H9zM4 17h16v4H4zM12 6l8-2M12 10h7M12 14h7M4 14h5",
  twist: "M4 6h16M4 18h16M12 6v12M17 9a6 6 0 0 1 0 6M19 13l-2 2-2-2",
  tiltwall: "M11 3h3v18h-3zM7 21h12M3 8h6M9 8l-2-2M9 8l-2 2M3 14h6M9 14l-2-2M9 14l-2 2",
  cmuwall: "M4 3h16v18H4zM4 9h16M4 15h16M12 3v6M8 9v6M16 9v6M12 15v6",
  layers: "M12 3l9 5-9 5-9-5zM3 12l9 5 9-5M3 16l9 5 9-5",
  ccolumn: "M6 3h12v18H6zM9.5 6.5h.01M14.5 6.5h.01M9.5 12h.01M14.5 12h.01M9.5 17.5h.01M14.5 17.5h.01",
  rebar: "M3 9h13a3 3 0 0 1 3 3v3M3 15h12M6 7v4M10 7v4M14 7v4M6 13v4M10 13v4",
  snow: "M12 2v20M4.5 6.5l15 11M19.5 6.5l-15 11M9 4l3 2 3-2M9 20l3-2 3 2",
  cladding: "M4 4h16v16H4zM4 9h16M4 14h16M9 4v16M15 4v16",
  truss: "M2 19h20M2 19l5-12h10l5 12M7 7v12M17 7v12M12 7v12M7 7l5 12M17 7l-5 12",
  flitch: "M5 4h4v16H5zM15 4h4v16h-4zM11 3h2v18h-2zM3 8h18M3 16h18",
  ledger: "M4 3h4v18H4zM8 8h5v8H8zM6 12h9M13 8h8M13 16h8",
  section: "M5 4h14v3h-5v10h5v3H5v-3h5V7H5zM2 12h3M19 12h3",
  cbeam: "M3 8h18v8H3zM6.5 13.5h.01M10 13.5h.01M14 13.5h.01M17.5 13.5h.01M7 10.5h.01M17 10.5h.01",
  torsion: "M4 4h16v16H4zM12 8a4 4 0 1 1-4 4M8 12l-2-2M8 12l2-2",
  anchor: "M6 3v18M6 8h9M15 5v6M15 8h5M6 16h6",
  box: "M4 9l8-4 8 4v8l-8 4-8-4zM4 9l8 4 8-4M12 13v8",
  reduce: "M4 5h16M4 5v14h16M8 9l4 4 3-2 4 5",
  quake: "M2 12h3l2-6 3 12 3-9 2 6 2-3h5M4 21h16",
  wind: "M3 8h10a3 3 0 1 0-3-3M3 12h15a3 3 0 1 1-3 3M3 16h7a2.5 2.5 0 1 1-2.5 2.5",
  lintel: "M3 4h18v6H3zM3 7h18M9 4v3M15 7v3M5 10v10M19 10v10M5 12h14",
  column: "M8 3h8M8 21h8M12 3v18M9 7h6M9 17h6",
  tension: "M12 3v18M8 7l4-4 4 4M8 17l4 4 4-4",
  dbl: "M4 4v16M4 4h3v16H4M20 4v16M20 4h-3v16h3M10 4v16h4V4M8.5 8h7M8.5 12h7M8.5 16h7",
  moment: "M4 3v18M7 3v18M7 7h13M7 17h13M7 5h6M7 19h6M10 4v2M10 18v2",
  mframe: "M4 21V4h16v17M4 12h16M2 21h4M18 21h4M4 4l2 2M20 4l-2 2M4 12l2 2M20 12l-2 2",
  bframe: "M4 21V4h16v17M4 12h16M4 21l16-9M4 12l16-8M2 21h4M18 21h4",
  tab: "M4 4v16M4 8h8v8H4M9 10h0M9 14h0M14 6h6v12h-6",
  bolts: "M6 6h.01M12 6h.01M18 6h.01M6 12h.01M12 12h.01M18 12h.01M6 18h.01M12 18h.01M18 18h.01",
  weld: "M4 20L20 4M4 14l6 6M14 4l6 6",
  base: "M4 18h16M6 14h12v4H6zM10 4h4v10h-4z",
  bearing: "M3 8h18M3 12h18M8 12v4h8v-4M4 20h16",
  shapes: "M4 5h16M4 19h16M12 5v14M7 5v0M17 5v0",
  print: "M7 9V3h10v6M7 17H4v-6h16v6h-3M7 14h10v7H7z",
  save: "M5 3h11l3 3v15H5zM8 3v5h8M8 21v-7h8v7",
  open: "M3 7h6l2 2h10v10H3z",
  plus: "M12 5v14M5 12h14",
  trash: "M4 7h16M10 11v6M14 11v6M6 7l1 13h10l1-13M9 7V4h6v3",
  copy: "M8 8h12v12H8zM4 16V4h12",
  bolt: "M13 2L4 14h7l-1 8 9-12h-7z",
  moon: "M21 12.8A9 9 0 1111.2 3 7 7 0 0021 12.8z",
  chev: "M6 9l6 6 6-6",
  home: "M3 11l9-8 9 8M5 10v10h14V10",
  book: "M4 4h10a4 4 0 014 4v12H8a4 4 0 01-4-4zM4 16a4 4 0 014-4h10",
};
export function icon(name, cls = "") {
  return h("svg", { viewBox: "0 0 24 24", fill: "none", stroke: "currentColor", "stroke-width": name === "bolts" ? 3.2 : 1.8, "stroke-linecap": "round", "stroke-linejoin": "round", class: cls },
    h("path", { d: P[name] || "" }));
}
