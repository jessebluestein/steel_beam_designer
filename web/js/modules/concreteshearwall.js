// Concrete shear wall (in-plane), ACI 318-19 Chapters 11 and 18.10.
// The level table, elevation sketch and interaction chart are shared with masonryshearwall.js.
import { h, f1, f2, f3, fmt } from "../core.js";
import { fields, card, rowTable } from "../form.js";
import { banner, checksTable, stepsView, notesList, kv, xyChart } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";
import { table } from "./slenderwall.js";

const SIZES = ["#3", "#4", "#5", "#6", "#7", "#8", "#9", "#10", "#11"];

// ---------------------------------------------------------------- shared pieces
export const LEVEL_COLS = [
  { key: "h", label: "Height (ft)", type: "num" }, { key: "W", label: "Wind (k)", type: "num" }, { key: "E", label: "Seismic (k)", type: "num" },
  { key: "D", label: "D (k)", type: "num" }, { key: "L", label: "L (k)", type: "num" }, { key: "Lr", label: "Lr (k)", type: "num" }, { key: "S", label: "S (k)", type: "num" },
];

export function levelsCard(s, on) {
  if (!Array.isArray(s.levels)) s.levels = [];
  return card("Levels", rowTable(s.levels, LEVEL_COLS, on, { addLabel: "Level", empty: "Add at least one level",
    newRow: rows => ({ h: rows.length ? Number(rows[rows.length - 1].h || 0) + 12 : 12, W: 0, E: 0, D: 0, L: 0, Lr: 0, S: 0 }) }),
    { hint: "height above the base; unfactored lateral force and gravity load on this pier at each level" });
}

export function seismicCard(s, on) {
  return card("Combination settings", fields(s, [
    { key: "SDS", label: "SDS", type: "num", help: "Ev = 0.2 SDS D is added to the dead load factor in seismic combinations" },
    { key: "rho", label: "Redundancy ρ", type: "num" },
    { key: "self_weight", label: "Include the wall self weight", type: "check", cls: "full" },
    { key: "live_half", label: "Use 0.5L as the companion live load", type: "check", cls: "full" },
  ], on), { hint: "ASCE 7-22 strength combinations" });
}

// Elevation drawn to scale (same scale both ways) with the level loads, and a plan strip of the vertical bars.
export function shearWallElevation(r, o = {}) {
  const sec = r.section, W = 420, H = 372, top = 44, bot = 84, side = 122;
  const sc = Math.min((W - 2 * side) / sec.lw, (H - top - bot) / sec.hw);
  const ww = sec.lw * sc, wh = sec.hw * sc, xl = (W - ww) / 2, xr = xl + ww, yB = H - bot, yT = yB - wh;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${H}`, style: { maxHeight: "400px" } });
  const line = (x1, y1, x2, y2, a = {}) => svg.append(h("line", { x1, y1, x2, y2, stroke: "#475569", "stroke-width": 1.2, ...a }));
  const text = (x, y, t, a = {}) => svg.append(h("text", { x, y, "font-size": 11, fill: "#334155", ...a }, t));
  // ground
  line(xl - 40, yB, xr + 40, yB, { stroke: "#94a3b8" });
  for (let x = xl - 34; x < xr + 40; x += 12) line(x, yB, x - 7, yB + 7, { stroke: "#cbd5e1", "stroke-width": 1 });
  svg.append(h("rect", { x: xl, y: yT, width: ww, height: wh, fill: o.fill || "#e2e8f0", stroke: "#475569", "stroke-width": 1.5 }));
  if (o.courses) for (let y = yB - 8 / 12 * sc; y > yT + 1; y -= 8 / 12 * sc) line(xl, y, xr, y, { stroke: "#94a3b8", "stroke-width": 0.4 });
  // reinforcement: every vertical bar position, thinned out when too dense to read; horizontal bars schematic
  const px = x => xl + x / 12 * sc;
  const web = r.bars.filter(b => b.kind === "web"), ends = r.bars.filter(b => b.kind === "end");
  const skip = web.length > 1 ? Math.max(1, Math.ceil(5 / ((web[1].x - web[0].x) / 12 * sc))) : 1;
  web.forEach((b, i) => { if (i % skip === 0) line(px(b.x), yT + 3, px(b.x), yB - 2, { stroke: "#60a5fa", "stroke-width": 0.8 }); });
  const hstep = Math.max(sec.h_spacing / 12 * sc, 6);
  for (let y = yB - hstep / 2; y > yT + 2; y -= hstep) line(xl + 2, y, xr - 2, y, { stroke: "#60a5fa", "stroke-width": 0.6, "stroke-dasharray": "4 3" });
  ends.forEach(b => line(px(b.x), yT + 2, px(b.x), yB - 1, { stroke: "#1d4ed8", "stroke-width": 2.4 }));
  // special boundary elements
  const be = r.boundary;
  if (be && be.required) {
    const bw = be.length / 12 * sc, bh = Math.min(wh, (be.method === "displacement" ? be.extent : sec.hw) * sc);
    [xl, xr - bw].forEach(x => svg.append(h("rect", { x, y: yB - bh, width: bw, height: bh, fill: "#f59e0b", "fill-opacity": 0.28, stroke: "#b45309", "stroke-width": 1 })));
  }
  // levels
  r.levels.forEach(lv => {
    const y = yB - lv.h * sc;
    line(xl - 6, y, xr + 6, y, { stroke: "#64748b", "stroke-width": 1, "stroke-dasharray": "6 3" });
    const lat = [lv.W ? `W ${fmt(lv.W, 1)}` : null, lv.E ? `E ${fmt(lv.E, 1)}` : null].filter(Boolean).join(" · ");
    if (lat) {
      line(xl - 44, y, xl - 8, y, { stroke: "#0891b2", "stroke-width": 1.6 });
      svg.append(h("polygon", { points: `${xl - 6},${y} ${xl - 13},${y - 3.5} ${xl - 13},${y + 3.5}`, fill: "#0891b2" }));
      text(xl - 46, y - 4, `${lat} k`, { "text-anchor": "end", fill: "#0e7490", "font-weight": 600, "font-size": 10.5 });
    }
    const grav = ["D", "L", "Lr", "S"].filter(k => lv[k] > 0).map(k => `${k} ${fmt(lv[k], 0)}`).join(" · ");
    if (grav) {
      const xa = xr - Math.min(14, ww / 3);
      line(xa, y - 20, xa, y - 3, { stroke: "#b91c1c", "stroke-width": 1.5 });
      svg.append(h("polygon", { points: `${xa},${y - 1} ${xa - 3.2},${y - 8} ${xa + 3.2},${y - 8}`, fill: "#b91c1c" }));
      text(xr + 10, y - 6, `${grav} k`, { fill: "#b91c1c", "font-size": 10.5 });
    }
    text(xr + 10, y + 9, `${fmt(lv.h, 1)} ft`, { fill: "#64748b", "font-size": 10 });
  });
  text(W / 2, yT - 28, o.title || "", { "text-anchor": "middle", "font-weight": 600 });
  // plan strip with the bars at their positions
  const yp = yB + 26, ph = Math.max(7, Math.min(14, sec.t / 12 * sc));
  svg.append(h("rect", { x: xl, y: yp, width: ww, height: ph, fill: o.fill || "#e2e8f0", stroke: "#475569", "stroke-width": 1 }));
  r.bars.forEach(b => {
    const two = sec.curtains === 2 && b.kind === "web";
    (two ? [yp + 2.6, yp + ph - 2.6] : [yp + ph / 2]).forEach(cy => svg.append(h("circle", { cx: px(b.x), cy, r: b.kind === "end" ? 2.4 : 1.4, fill: b.kind === "end" ? "#1d4ed8" : "#3b82f6" })));
  });
  text(xl - 6, yp + ph / 2 + 4, "plan", { "text-anchor": "end", fill: "#64748b", "font-size": 10 });
  // dimensions
  const yd = yp + ph + 14;
  line(xl, yd, xr, yd, { stroke: "#94a3b8" }); line(xl, yd - 4, xl, yd + 4, { stroke: "#94a3b8" }); line(xr, yd - 4, xr, yd + 4, { stroke: "#94a3b8" });
  text(W / 2, yd + 14, `lw = ${fmt(sec.lw, 2)} ft · hw = ${fmt(sec.hw, 2)} ft · hw/lw = ${fmt(sec.ratio, 2)}`, { "text-anchor": "middle" });
  const b = r.base, tot = k => (b.V[k] ? `${k}: V ${fmt(b.V[k], 1)} k, M ${fmt(b.M[k], 0)} k-ft` : null);
  text(W / 2, H - 6, [tot("W"), tot("E"), `PD ${fmt(b.P.D, 1)} k`].filter(Boolean).join(" · "), { "text-anchor": "middle", fill: "#475569", "font-size": 10.5 });
  return svg;
}

export function pmChart(r) {
  const gov = r.governing_combo.flexure;
  const pts = r.combos.filter(c => c.Mu > 0 || c.Pu !== 0).map(c => ({ x: c.Mu, y: c.Pu, r: c.name === gov ? 5 : 3, color: c.name === gov ? "#dc2626" : "#f97316",
    title: `${c.name}: Pu ${fmt(c.Pu, 1)} k, Mu ${fmt(c.Mu, 0)} k-ft`, label: c.name === gov ? c.name : "" }));
  return xyChart({ curves: [{ pts: r.curve.nominal, color: "#94a3b8", dash: "5 4" }, { pts: r.curve.design, color: "#2563eb", fill: true }], points: pts,
    xLabel: "Moment (kip-ft)", yLabel: "Axial load (kip)", height: 300 });
}

export const baseTable = r => table(["Base action (unfactored)", "D", "L", "Lr", "S", "W", "E"], [
  ["Axial P (kip)", ...["D", "L", "Lr", "S"].map(k => f1(r.base.P[k])), "–", "–"],
  ["Shear V (kip)", "–", "–", "–", "–", f1(r.base.V.W), f1(r.base.V.E)],
  ["Moment M (k-ft)", "–", "–", "–", "–", fmt(r.base.M.W, 0), fmt(r.base.M.E, 0)]]);

const nm = (c, g) => h("span", { title: c.ref }, Object.values(g).includes(c.name) ? h("b", {}, c.name) : c.name);

// ---------------------------------------------------------------- module
const comboTable = r => {
  const sp = r.section.special, sf = r.combos.some(c => c.Vn_sf !== undefined);
  return table(["Combination", "Pu (kip)", "Vu (kip)", ...(sp ? ["Ve (kip)"] : []), "φ", "φVn (kip)", "V ratio", ...(sf ? ["Friction ratio"] : []), "Mu (k-ft)", "φMn (k-ft)", "M ratio"],
    r.combos.map(c => [nm(c, r.governing_combo), f1(c.Pu), f1(c.Vu), ...(sp ? [f1(c.Ve)] : []), f2(c.phi_v), f1(c.phiVn), h("b", {}, f2(c.shear_dcr)),
      ...(sf ? [f2(c.sf_dcr)] : []), fmt(c.Mu, 0), fmt(c.phiMn, 0), h("b", {}, f2(c.flex_dcr))]));
};

function boundaryCard(r) {
  const b = r.boundary;
  if (!r.section.special) return null;
  if (!b) return card("Special boundary elements", h("div", { class: "help" }, "No seismic load is entered, so the triggers of 18.10.6 were not evaluated."));
  return card("Special boundary elements", kv([
    ["Result", h("b", {}, b.required ? `Required (${b.method} method)` : `Not required (${b.method} method)`)],
    ["Largest neutral axis depth c", `${f2(b.c)} in (${b.combo}, Pu ${f1(b.Pu)} kip), c/lw = ${f3(b.c_over_lw)}`],
    ["18.10.6.2 limit lw / (600 × 1.5 δu/hw)", `${f2(b.c_limit)} in with δu/hw = ${fmt(b.du_ratio, 4)}${b.displacement_applies ? "" : " (hw/lw < 2: method does not apply)"}`],
    ["18.10.6.3 extreme fibre stress", `${fmt(b.stress, 0)} psi vs 0.2 f'c = ${fmt(b.stress_limit, 0)} psi (${b.stress_combo})`],
    ["Length from each end, 18.10.6.4(a)", `${f1(b.length)} in = max(c − 0.1 lw, c/2)`],
    b.method === "displacement" ? ["Height above the base", `${f1(b.extent)} ft = max(lw, Mu/4Vu)`] : ["May stop where the stress is below", `${fmt(b.stress_stop, 0)} psi (0.15 f'c)`],
    ["Minimum width", `hu/16 = ${f2(b.b_min_hu)} in · √(0.025 c lw) = ${f2(b.b_min_c)} in`],
    ["Drift capacity δc/hw", `${fmt(100 * b.drift_capacity, 2)}%`],
  ]), { hint: "ACI 318-19 18.10.6: tie detailing is not designed here" });
}

export const concreteShearWall = simpleModule({
  id: "concreteshearwall", title: "Concrete shear wall", icon: "shearwall", group: "Walls", endpoint: "/api/walls/concrete-shear",
  sub: "ACI 318-19: in-plane shear, P-M interaction by strain compatibility, minimum steel and spacing, shear friction, special wall shear amplification and boundary element triggers",
  defaults: () => ({ name: "SW-1", lw: 16, t: 12, hw: "", fc: 4000, fy: 60, lambda: 1, wc: 150,
    v_size: "#5", v_spacing: 12, h_size: "#5", h_spacing: 12, curtains: 2, end_count: 6, end_size: "#8", end_dist: 6,
    levels: [{ h: 12, W: 18, E: 35, D: 70, L: 30, Lr: 0, S: 0 }, { h: 24, W: 18, E: 55, D: 70, L: 30, Lr: 0, S: 0 }, { h: 36, W: 12, E: 60, D: 50, L: 0, Lr: 15, S: 0 }],
    SDS: 1.0, rho: 1.0, self_weight: true, live_half: false,
    special: true, phi_shear_060: false, individual_pier: false, du_ratio: 0.007, be_method: "auto", stories: "", shear_amp: "",
    shear_friction: true, sf_surface: "roughened" }),
  inputs(s, ctx) {
    const on = () => ctx.changed(false), redraw = () => ctx.changed(true);
    return [
      card("Wall", fields(s, [
        { key: "name", label: "Mark", type: "text" }, { key: "lw", label: "Length lw", type: "num", unit: "ft" },
        { key: "t", label: "Thickness h", type: "num", unit: "in" }, { key: "hw", label: "Height hw (blank = top level)", type: "num", unit: "ft", placeholder: "auto" },
      ], on)),
      card("Materials", fields(s, [
        { key: "fc", label: "f'c", type: "num", unit: "psi" }, { key: "fy", label: "fy", type: "num", unit: "ksi" },
        { key: "lambda", label: "λ", type: "num" }, { key: "wc", label: "Unit weight", type: "num", unit: "pcf" },
      ], on)),
      card("Reinforcement", fields(s, [
        { key: "curtains", label: "Web reinforcement", type: "seg", numeric: true, options: [[1, "One curtain"], [2, "Two curtains"]], cls: "full" },
        { key: "v_size", label: "Vertical web bar", type: "select", options: SIZES }, { key: "v_spacing", label: "Spacing", type: "num", unit: "in" },
        { key: "h_size", label: "Horizontal web bar", type: "select", options: SIZES }, { key: "h_spacing", label: "Spacing", type: "num", unit: "in" },
        { key: "end_count", label: "End bars at each end", type: "num" }, { key: "end_size", label: "End bar", type: "select", options: SIZES },
        { key: "end_dist", label: "Wall end to the centroid of the end bars", type: "num", unit: "in", cls: "full" },
      ], on), { hint: "web bars are kept clear of the end bar zones" }),
      levelsCard(s, on),
      seismicCard(s, on),
      card("Seismic design and options", fields(s, [
        { key: "special", label: "Special structural wall (18.10)", type: "check", cls: "full" },
        { key: "du_ratio", label: "Design displacement δu/hw", type: "num", show: x => x.special },
        { key: "be_method", label: "Boundary element method", type: "select", options: [["auto", "Automatic"], ["displacement", "Displacement, 18.10.6.2"], ["stress", "Stress, 18.10.6.3"]], show: x => x.special },
        { key: "stories", label: "Stories above the base (blank = levels)", type: "num", placeholder: "auto", show: x => x.special },
        { key: "shear_amp", label: "Shear amplification Ωv ωv (blank = automatic)", type: "num", placeholder: "auto", show: x => x.special },
        { key: "individual_pier", label: "One of several piers sharing the shear: 10√f'c limit", type: "check", cls: "full", show: x => x.special },
        { key: "phi_shear_060", label: "φ = 0.60 for seismic shear (21.2.4.1)", type: "check", cls: "full" },
        { key: "shear_friction", label: "Check shear friction at the base", type: "check", cls: "full" },
        { key: "sf_surface", label: "Base joint", type: "select", cls: "full", show: x => x.shear_friction,
          options: [["roughened", "Hardened concrete, roughened (μ = 1.0λ)"], ["smooth", "Hardened concrete, not roughened (μ = 0.6λ)"], ["monolithic", "Monolithic (μ = 1.4λ)"]] },
      ], redraw)),
    ];
  },
  payload: s => ({ ...s, curtains: Number(s.curtains) }),
  results(r, s) {
    const sec = r.section, gc = r.governing_combo;
    const gv = r.combos.find(c => c.name === gc.shear), gm = r.combos.find(c => c.name === gc.flexure);
    return [
      banner(r.ok, `${s.name}: ${fmt(sec.t, 2)} in × ${fmt(sec.lw, 2)} ft wall`, `${r.governing} governs · ${sec.vertical} vertical, ${sec.horizontal} horizontal, ${sec.end}`, r.dcr),
      h("div", { class: "cols2" }, card("Elevation", shearWallElevation(r, { title: `${fmt(sec.t, 2)} in wall` })),
        card("Interaction diagram", pmChart(r), { hint: "solid: φPn-φMn · dashed: nominal · points: load combinations" })),
      h("div", { class: "cols2" },
        card("Key results", kv([
          ["Shear: governing combination", gc.shear], ["Vu / design shear", `${f1(gv.Vu)} / ${f1(gv.Ve)} kip`],
          ["Vn / φVn", `${f1(gv.Vn)} / ${f1(gv.phiVn)} kip (limit ${f1(sec.Vn_limit)} kip)`], ["αc", f2(gv.alpha_c)],
          ["Flexure: governing combination", gc.flexure], ["Pu / Mu", `${f1(gm.Pu)} kip / ${fmt(gm.Mu, 0)} k-ft`], ["φMn at Pu", `${fmt(gm.phiMn, 0)} k-ft`],
          ["φPn,max", `${fmt(sec.phiPn_max, 0)} kip`], ["ρl / ρt (web)", `${fmt(100 * sec.rho_l, 3)}% / ${fmt(100 * sec.rho_t, 3)}%`],
          ["Ast (all vertical bars)", `${f2(sec.Ast)} in²`], ["Acv", `${fmt(sec.Acv, 0)} in²`]])),
        card("Base actions", baseTable(r), { hint: `self weight ${f1(r.base.self_weight)} kip is in the dead load` })),
      card("Strength checks", checksTable(r.checks)),
      card("Minimum steel, spacing and detailing limits", checksTable(r.limits)),
      boundaryCard(r),
      card("By load combination", comboTable(r)),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    const sec = r.section, be = boundaryCard(r);
    printReport({ title: s.name, kind: "Concrete Shear Wall", ok: r.ok, code: "ACI 318-19 · ASCE 7-22",
      summary: `${fmt(sec.t, 2)} in × ${fmt(sec.lw, 2)} ft wall, hw ${fmt(sec.hw, 2)} ft · ${sec.vertical} vertical, ${sec.horizontal} horizontal, ${sec.end} · ${r.governing} governs · max DCR ${f2(r.dcr)}`,
      foot: "Generated by Steel Designer. In-plane wall design per ACI 318-19 Chapters 11 and 18. The engineer of record is responsible for verifying inputs, assumptions and results.",
      sections: [{ title: "Elevation", node: shearWallElevation(r, { title: `${fmt(sec.t, 2)} in wall` }) }, { title: "Interaction diagram", node: pmChart(r) },
        { title: "Base actions", node: baseTable(r) }, { title: "Strength checks", node: checksTable(r.checks) },
        { title: "Minimum steel, spacing and detailing limits", node: checksTable(r.limits) },
        ...(be ? [{ title: "Special boundary elements", node: be }] : []),
        { title: "By load combination", node: comboTable(r) }, { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
