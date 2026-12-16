// Snow loads, ASCE 7-22 Chapter 7: flat and sloped roof loads, unbalanced gable loads, drifts, sliding snow.
import { h, f1, f2, f3, fmt } from "../core.js";
import { fields, card, rowTable } from "../form.js";
import { banner, stepsView, notesList, stat, kv } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

const TERRAIN = [["B", "B: urban, suburban, wooded"], ["C", "C: open terrain, scattered obstructions"], ["D", "D: flat, unobstructed, water"],
  ["above_treeline", "Above the treeline, windswept mountains"], ["alaska_treeless", "Alaska, no trees within 2 miles"]];
const THERMAL = [["standard", "All other structures (Ct 1.0)"], ["unventilated", "Heated, unventilated roof: Table 7.3-3 by roof R-value"],
  ["cold_ventilated", "Just above freezing, or cold ventilated roof R > 25 (1.1)"], ["unheated", "Unheated or open-air (1.2)"],
  ["freezer", "Freezer building (1.3)"], ["greenhouse", "Continuously heated greenhouse (0.85)"], ["custom", "Enter Ct"]];
const KIND = { step: "Roof step", parapet: "Parapet", projection: "Roof projection" };

function table(heads, rows) {
  return h("div", { class: "scroll-x" }, h("table", { class: "data" },
    h("thead", {}, h("tr", {}, heads.map((t, i) => h("th", { class: i ? "num" : "" }, t)))),
    h("tbody", {}, rows.map(r => h("tr", {}, r.map((c, i) => h("td", { class: i ? "num" : "" }, c)))))));
}
const txt = (x, y, s, o = {}) => h("text", { x, y, "font-size": 11, fill: "#475569", "text-anchor": "middle", ...o }, s);
function dim(svg, x1, y1, x2, y2, label, off = 0) {
  svg.append(h("line", { x1, y1, x2, y2, stroke: "#64748b", "stroke-width": 1 }));
  const vert = Math.abs(x2 - x1) < 1;
  for (const [x, y] of [[x1, y1], [x2, y2]]) svg.append(vert ? h("line", { x1: x - 4, y1: y, x2: x + 4, y2: y, stroke: "#64748b" }) : h("line", { x1: x, y1: y - 4, x2: x, y2: y + 4, stroke: "#64748b" }));
  svg.append(vert ? txt(x1 + off, (y1 + y2) / 2 + 4, label, { "text-anchor": off < 0 ? "end" : "start" }) : txt((x1 + x2) / 2, y1 + off, label));
}

// Drift profile at a wall, parapet or projection, drawn to one scale in both directions.
function driftSketch(d, r) {
  const W = 560, padL = 140, padR = 30, padT = 26, padB = 44;
  const shown = d.required ? d.w_used : Math.max(4 * d.h, 8);
  const span = Math.max(shown * 1.25, d.h * 1.6, 6), tall = Math.max(d.h * 1.15, d.hb + d.hd + 0.5, 2, span * 0.16);
  const sc = Math.min((W - padL - padR) / span, 230 / tall), Ht = tall * sc + padT + padB;
  const X = x => padL + x * sc, Y = y => Ht - padB - y * sc;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${Ht}`, style: { maxWidth: "620px", margin: "0 auto 10px" } });
  const xr = X(span);
  // obstruction: upper building, parapet or projection
  const wallW = d.type === "step" ? 46 : 12;
  svg.append(h("rect", { x: X(0) - wallW, y: Y(d.h), width: wallW, height: d.h * sc, fill: "#cbd5e1", stroke: "#475569", "stroke-width": 1.4 }));
  if (d.type === "step") svg.append(h("line", { x1: X(0) - wallW - 14, y1: Y(d.h), x2: X(0), y2: Y(d.h), stroke: "#475569", "stroke-width": 2.2 }));
  // lower roof
  svg.append(h("line", { x1: X(0), y1: Y(0), x2: xr, y2: Y(0), stroke: "#1e293b", "stroke-width": 2.4 }));
  // balanced snow
  svg.append(h("rect", { x: X(0), y: Y(d.hb), width: xr - X(0), height: d.hb * sc, fill: "#e0f2fe", stroke: "#7dd3fc", "stroke-width": 1 }));
  if (d.required) {
    const hEnd = d.pd > 0 ? d.hd * d.pd_end / d.pd : 0;
    const pts = [[X(0), Y(d.hb)], [X(0), Y(d.hb + d.hd)], [X(d.w_used), Y(d.hb + hEnd)], [X(d.w_used), Y(d.hb)]];
    svg.append(h("polygon", { points: pts.map(p => p.join(",")).join(" "), fill: "#bfdbfe", stroke: "#2563eb", "stroke-width": 1.6 }));
    dim(svg, X(0), Y(0) + 16, X(d.w_used), Y(0) + 16, `w = ${f1(d.w_used)} ft${d.w_used < d.w - 1e-6 ? ` (of ${f1(d.w)}, truncated)` : ""}`, 16);
    svg.append(txt(X(0) + 8, Y(d.hb + d.hd) - 6, `pd = ${f1(d.pd)} psf`, { fill: "#1d4ed8", "font-weight": 600, "text-anchor": "start" }));
    dim(svg, X(0) - wallW - 26, Y(d.hb), X(0) - wallW - 26, Y(d.hb + d.hd), `hd ${f2(d.hd)}`, -6);
  } else svg.append(txt((X(0) + xr) / 2, Y(d.hb) - 10, "no drift required"));
  if (d.hb * sc > 4) dim(svg, X(0) - wallW - 26, Y(0), X(0) - wallW - 26, Y(d.hb), `hb ${f2(d.hb)}`, -6);
  dim(svg, xr + 8, Y(0), xr + 8, Y(d.h), "", 0);
  svg.append(txt(xr + 4, Y(d.h) - 6, `h ${f1(d.h)} ft`, { "text-anchor": "end" }));
  svg.append(txt(xr - 4, Y(d.hb / 2) + 4, `balanced ${f1(r.ps)} psf`, { "text-anchor": "end", fill: "#0369a1" }));
  svg.append(txt(X(0), padT - 10, `${KIND[d.type]}: ${d.name}${d.required ? ` · ${d.governing.toLowerCase()} drift · peak ${f1(d.p_peak)} psf` : ""}`, { "text-anchor": "start", "font-weight": 600, fill: "#1e293b" }));
  return svg;
}

// Gable roof with balanced and unbalanced load diagrams (roof to scale, load blocks proportional to psf).
function gableSketch(r) {
  const u = r.unbalanced, W = 520, pad = 40, Wd = r.W, rise = Wd * Math.tan(r.slope * Math.PI / 180);
  const sc = Math.min((W - 2 * pad) / (2 * Wd), 110 / Math.max(rise, 0.5));
  const pmax = Math.max(r.ps, u.leeward + (u.surcharge || 0), 1), ps = 70 / pmax, top = 100;
  const Ht = top + rise * sc + 40, cx = W / 2, yE = Ht - 30, yR = yE - rise * sc;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${Ht}`, style: { maxHeight: "300px" } });
  const xL = cx - Wd * sc, xR = cx + Wd * sc;
  svg.append(h("polyline", { points: `${xL},${yE} ${cx},${yR} ${xR},${yE}`, fill: "none", stroke: "#1e293b", "stroke-width": 2.4 }));
  const base = 86;
  const block = (x1, x2, p, col, label) => {
    if (p <= 0) return;
    svg.append(h("rect", { x: Math.min(x1, x2), y: base - p * ps, width: Math.abs(x2 - x1), height: p * ps, fill: col, stroke: "#2563eb", "stroke-width": 1 }));
    svg.append(txt((x1 + x2) / 2, base - p * ps - 4, label, { fill: "#1d4ed8" }));
  };
  svg.append(h("line", { x1: xL, y1: base, x2: xR, y2: base, stroke: "#94a3b8" }));
  block(xL, cx, u.windward, "#e0f2fe", `${f1(u.windward)} psf`);
  if (u.case === "general") {
    block(cx, xR, u.leeward, "#e0f2fe", "");
    const xs = cx + u.width * sc;
    svg.append(h("rect", { x: cx, y: base - (u.leeward + u.surcharge) * ps, width: xs - cx, height: u.surcharge * ps, fill: "#bfdbfe", stroke: "#2563eb", "stroke-width": 1.4 }));
    svg.append(txt((cx + xs) / 2, base - (u.leeward + u.surcharge) * ps - 4, `${f1(u.leeward + u.surcharge)} psf over ${f1(u.width)} ft`, { fill: "#1d4ed8", "font-weight": 600 }));
    if (xR - xs > 40) svg.append(txt((xs + xR) / 2, base - u.leeward * ps - 4, `${f1(u.leeward)} psf`, { fill: "#1d4ed8" }));
  } else block(cx, xR, u.leeward, "#bfdbfe", `${f1(u.leeward)} psf (pg)`);
  if (u.windward <= 0) svg.append(txt((xL + cx) / 2, base - 5, "unloaded"));
  svg.append(txt(xL, 14, "wind →", { "text-anchor": "start", "font-weight": 600 }));
  svg.append(txt((xL + cx) / 2, yE + 16, `windward · W = ${f1(Wd)} ft`), txt((cx + xR) / 2, yE + 16, "leeward"));
  return svg;
}

const driftTable = r => table(["Location", "hc (ft)", "Case", "Fetch lu (ft)", "Drift height (ft)", "Width w (ft)", "pd (psf)", "Peak load (psf)", "Surcharge (plf)"],
  r.drifts.flatMap(d => !d.required ? [[h("span", {}, `${KIND[d.type]}: ${d.name}`, h("div", { class: "ref" }, d.reason)), f2(d.hc), "none", "", "", "", "", f1(d.p_peak), ""]] :
    d.cases.map(c => { const g = c.case === d.governing; return [h("span", {}, `${KIND[d.type]}: ${d.name}`), f2(d.hc), g ? h("b", {}, c.case) : c.case, f1(c.lu), f2(c.hd) + (c.capped ? " (hc)" : ""),
      g && d.w_used < c.w - 1e-6 ? `${f1(d.w_used)} of ${f1(c.w)}` : f1(c.w), g ? h("b", {}, f1(c.pd)) : f1(c.pd), g ? h("b", {}, f1(r.ps + c.pd)) : f1(r.ps + c.pd), g ? fmt(d.load_plf, 0) : ""]; })));

const summary = r => kv([
  ["Flat roof load pf = 0.7 Ce Ct pg", `${f1(r.pf)} psf`], ["Slope factor Cs", f3(r.Cs)], ["Sloped roof load ps", `${f1(r.ps)} psf`],
  r.low_slope ? ["Low-slope minimum pm", `${f1(r.pm)} psf`] : null, ["Rain-on-snow surcharge", r.rain_on_snow ? `${f1(r.rain_on_snow)} psf` : "not required"],
  ["Governing uniform load", `${f1(r.design_uniform)} psf (${r.governs})`], ["ASD 0.7S", `${f1(r.design_uniform_asd)} psf`],
  ["Snow density γ", `${f1(r.gamma)} pcf`], ["Balanced depth hb", `${f2(r.hb)} ft`]]);

function unbalancedCard(r) {
  const u = r.unbalanced;
  if (!u) return null;
  if (!u.required) return card("Unbalanced load (7.6.1)", h("div", { class: "ref" }, `Not required. ${u.reason}`));
  return card("Unbalanced load, gable roof (7.6.1)", h("div", {}, gableSketch(r),
    kv(u.case === "general" ? [["Windward side", `${f1(u.windward)} psf (0.3 ps)`], ["Leeward side", `${f1(u.leeward)} psf (ps)`],
      ["Surcharge hd γ / √S", `${f1(u.surcharge)} psf, hd = ${f2(u.hd)} ft`], ["Surcharge width 8 hd √S / 3", `${f1(u.width)} ft from the ridge`], ["Leeward peak", `${f1(u.leeward_peak)} psf`]]
      : [["Windward side", "unloaded"], ["Leeward side", `${f1(u.leeward)} psf (pg)`], ["Basis", u.reason]])));
}
function slidingCard(r) {
  const s = r.sliding;
  if (!s) return null;
  if (!s.required) return card("Sliding snow (7.9)", h("div", { class: "ref" }, `Not required. ${s.reason}`));
  return card("Sliding snow on the lower roof (7.9)", kv([["Sliding load 0.4 pf W", `${fmt(s.total_plf, 0)} plf of eave`], ["Surcharge", `${f1(s.p)} psf over ${f1(s.length)} ft from the upper eave`],
    ["Load landing on the lower roof", `${fmt(s.on_roof_plf, 0)} plf`], ["Balanced plus sliding", `${f1(s.p_total)} psf (${f2(s.depth)} ft deep)`]]));
}

export const snow = simpleModule({
  id: "snow", title: "Snow loads", icon: "snow", group: "Loads", endpoint: "/api/loads/snow",
  sub: "ASCE 7-22 Chapter 7: flat and sloped roof snow, minimum and rain-on-snow, unbalanced gable loads, drifts and sliding snow",
  defaults: () => ({ name: "Snow", risk: "II", pg: 40, W2: 0.45, terrain: "C", roof_exposure: "partial", thermal: "standard", R_roof: 30, Ct: 1.0,
    roof: "gable", slope: 4.76, W: 30, slippery: false, simple_rafters: true,
    drifts: [{ name: "High roof wall", type: "step", h: 10, lu: 100, lu2: 50, width: "", side: "" }, { name: "Parapet", type: "parapet", h: 3, lu: 80, lu2: "", width: "", side: "" }],
    slide_on: false, slide_W: 20, slide_slope: 18.43, slide_slippery: false, slide_width: 15 }),
  payload: s => ({ ...s, sliding: { enabled: !!s.slide_on, W: s.slide_W, slope: s.slide_slope, slippery: !!s.slide_slippery, width: s.slide_width } }),
  inputs(s, ctx) {
    const on = () => ctx.changed(false), redraw = () => ctx.changed(true);
    return [
      card("Site", fields(s, [
        { key: "name", label: "Mark", type: "text", cls: "full" },
        { key: "risk", label: "Risk category", type: "seg", options: ["I", "II", "III", "IV"] },
        { key: "pg", label: "Ground snow load pg", type: "num", unit: "psf" },
        { key: "W2", label: "Winter wind parameter W2", type: "num" },
        { key: "roof_exposure", label: "Roof exposure", type: "select", options: [["full", "Fully exposed"], ["partial", "Partially exposed"], ["sheltered", "Sheltered"]] },
        { key: "terrain", label: "Terrain", type: "select", options: TERRAIN, cls: "full" },
        { key: "thermal", label: "Thermal condition", type: "select", options: THERMAL, cls: "full" },
        { key: "R_roof", label: "Roof R-value", type: "num", unit: "h·ft²·°F/Btu", show: x => x.thermal === "unventilated" },
        { key: "Ct", label: "Ct", type: "num", show: x => x.thermal === "custom" },
      ], redraw), { hint: "pg and W2 for the risk category from the ASCE 7 Hazard Tool" }),
      card("Roof", fields(s, [
        { key: "roof", label: "Roof", type: "select", options: [["flat", "Flat"], ["monoslope", "Monoslope"], ["gable", "Gable or hip"]] },
        { key: "slope", label: "Slope", type: "num", unit: "°", show: x => x.roof !== "flat", help: "1 on 12 = 4.76°, 4 on 12 = 18.43°, 6 on 12 = 26.57°" },
        { key: "W", label: "Eave to ridge distance W", type: "num", unit: "ft", help: "Horizontal. Monoslope: eave to eave." },
        { key: "slippery", label: "Unobstructed slippery surface", type: "check" },
        { key: "simple_rafters", label: "Simply supported prismatic members eave to ridge", type: "check", show: x => x.roof === "gable" && Number(x.W) <= 20 },
      ], redraw)),
      card("Drift locations", rowTable(s.drifts, [
        { key: "name", label: "Mark", type: "text" },
        { key: "type", label: "Type", type: "select", options: Object.entries(KIND) },
        { key: "h", label: "Height (ft)", type: "num" },
        { key: "lu", label: "lu upwind / upper roof (ft)", type: "num" },
        { key: "lu2", label: "Lower roof / downwind (ft)", type: "num" },
        { key: "width", label: "Roof width (ft)", type: "num", placeholder: "no limit" },
        { key: "side", label: "Projection side (ft)", type: "num", placeholder: "" },
      ], on, { addLabel: "Drift", empty: "No drift locations", newRow: rows => ({ name: `Drift ${rows.length + 1}`, type: "parapet", h: 3, lu: 60, lu2: "", width: "", side: "" }) }),
      { hint: "height of the step, parapet or projection above the roof with the drift" }),
      card("Sliding snow from an upper roof", fields(s, [
        { key: "slide_on", label: "Upper roof slopes toward this roof", type: "check", cls: "full" },
        { key: "slide_W", label: "Upper roof eave to ridge W", type: "num", unit: "ft", show: x => x.slide_on },
        { key: "slide_slope", label: "Upper roof slope", type: "num", unit: "°", show: x => x.slide_on },
        { key: "slide_width", label: "Lower roof width", type: "num", unit: "ft", show: x => x.slide_on },
        { key: "slide_slippery", label: "Upper roof is slippery", type: "check", show: x => x.slide_on },
      ], redraw), { collapsible: true, collapsed: !s.slide_on }),
    ];
  },
  results(r, s) {
    const worst = r.drifts.filter(d => d.required).sort((a, b) => b.p_peak - a.p_peak)[0];
    return [
      banner(true, `${s.name}: roof snow ${f1(r.design_uniform)} psf`, `pg = ${fmt(r.pg, 0)} psf (Risk Category ${r.risk}) · Ce ${r.Ce} · Ct ${r.Ct} · Cs ${f2(r.Cs)} · governed by ${r.governs}`, 0, "psf", { badge: "ASCE 7-22", value: f1(r.design_uniform) }),
      card("Key results", h("div", { class: "stat-row", style: { gridTemplateColumns: "repeat(4, 1fr)" } },
        stat("Flat roof pf", f1(r.pf), `psf · ps = ${f1(r.ps)}`), stat("Uniform design load", f1(r.design_uniform), `psf · ASD 0.7S = ${f1(r.design_uniform_asd)}`),
        stat("Density γ / depth hb", `${f1(r.gamma)} / ${f2(r.hb)}`, "pcf / ft"),
        stat("Peak drift load", worst ? f1(worst.p_peak) : "none", worst ? `psf at ${worst.name}` : "no drift required"))),
      h("div", { class: "cols2" }, card("Roof snow load", summary(r)), unbalancedCard(r) || slidingCard(r)),
      r.drifts.length ? card("Drift profiles", h("div", {}, r.drifts.map(d => driftSketch(d, r))), { hint: "to scale, surcharge on top of the balanced snow" }) : null,
      r.drifts.length ? card("Drift loads (7.7, 7.8)", driftTable(r), { hint: "strength level; governing case in bold" }) : null,
      r.unbalanced ? slidingCard(r) : null,
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Snow Loads", ok: true, code: "ASCE 7-22 Chapter 7",
      summary: `pg = ${fmt(r.pg, 0)} psf, Risk Category ${r.risk} · pf = ${f1(r.pf)} psf · ps = ${f1(r.ps)} psf · design uniform ${f1(r.design_uniform)} psf (${r.governs})`,
      foot: "Generated by Steel Designer. Snow loads per ASCE 7-22 Chapter 7, strength level (load factor 1.0 on S, 0.7S for ASD). The engineer of record is responsible for verifying inputs, assumptions and results.",
      sections: [{ title: "Roof snow load", node: summary(r) },
        r.unbalanced ? { title: "Unbalanced load", node: unbalancedCard(r) } : null,
        r.drifts.length ? { title: "Drift profiles", node: h("div", {}, r.drifts.map(d => driftSketch(d, r))) } : null,
        r.drifts.length ? { title: "Drift loads", node: driftTable(r) } : null,
        r.sliding ? { title: "Sliding snow", node: slidingCard(r) } : null,
        { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
