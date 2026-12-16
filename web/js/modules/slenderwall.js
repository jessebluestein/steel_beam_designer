// Slender concrete wall (tilt-up panel), out-of-plane, ACI 318-19 Section 11.8.
import { h, f1, f2, f3, fmt } from "../core.js";
import { fields, card } from "../form.js";
import { banner, checksTable, stepsView, notesList, kv } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

const SIZES = ["#3", "#4", "#5", "#6", "#7", "#8", "#9"];

export function table(heads, rows) {
  return h("div", { class: "scroll-x" }, h("table", { class: "data" },
    h("thead", {}, h("tr", {}, heads.map((t, i) => h("th", { class: i ? "num" : "" }, t)))),
    h("tbody", {}, rows.map(r => h("tr", {}, r.map((c, i) => h("td", { class: i ? "num" : "" }, c)))))));
}

// Elevation of the wall strip seen on edge. Heights are to scale; the thickness is drawn to scale
// when it stays readable and is otherwise widened (the label gives the real value).
export function wallElevation(r, s, o = {}) {
  const g = r.geometry, W = 340, H = 330, top = 34, bot = 40;
  const total = g.lc + g.parapet, sc = (H - top - bot) / total;
  const tw = Math.max(12, Math.min(26, g.h / 12 * sc)), x0 = 170, xl = x0 - tw / 2, xr = x0 + tw / 2;
  const yB = H - bot, yR = yB - g.lc * sc, yT = yB - total * sc, yM = (yB + yR) / 2;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${H}`, style: { maxHeight: "360px" } });
  const line = (x1, y1, x2, y2, a = {}) => svg.append(h("line", { x1, y1, x2, y2, stroke: "#475569", "stroke-width": 1.2, ...a }));
  const text = (x, y, t, a = {}) => svg.append(h("text", { x, y, "font-size": 11.5, fill: "#334155", ...a }, t));
  const arrow = (x1, y, x2, col) => {            // horizontal arrow from x1 to x2
    const d = x2 > x1 ? -1 : 1;
    line(x1, y, x2, y, { stroke: col, "stroke-width": 1.4 });
    svg.append(h("polygon", { points: `${x2},${y} ${x2 + 6 * d},${y - 3.2} ${x2 + 6 * d},${y + 3.2}`, fill: col }));
  };
  // ground and wall
  line(40, yB, W - 40, yB, { stroke: "#94a3b8" });
  for (let x = 46; x < W - 40; x += 12) line(x, yB, x - 7, yB + 7, { stroke: "#cbd5e1", "stroke-width": 1 });
  svg.append(h("rect", { x: xl, y: yT, width: tw, height: yB - yT, fill: o.fill || "#e2e8f0", stroke: "#475569", "stroke-width": 1.5 }));
  if (o.courses) for (let y = yB - 8 / 12 * sc; y > yT + 1; y -= 8 / 12 * sc) line(xl, y, xr, y, { stroke: "#94a3b8", "stroke-width": 0.5 });
  // reinforcement
  const two = r.section.layers === "each_face";
  (two ? [xl + 4, xr - 4] : [x0]).forEach(x => line(x, yT + 4, x, yB - 3, { stroke: "#1d4ed8", "stroke-width": 1.4, "stroke-dasharray": "5 3" }));
  // supports: pin at the base, roof diaphragm at the roof line
  svg.append(h("polygon", { points: `${x0},${yB} ${x0 - 8},${yB + 12} ${x0 + 8},${yB + 12}`, fill: "#fff", stroke: "#475569", "stroke-width": 1.3 }));
  line(xr, yR, xr + 82, yR, { "stroke-width": 3, stroke: "#64748b" });
  svg.append(h("polygon", { points: `${xr},${yR} ${xr + 11},${yR + 7} ${xr + 11},${yR - 7}`, fill: "#fff", stroke: "#475569", "stroke-width": 1.3 }));
  text(xr + 86, yR + 4, "roof");
  // roof load at its eccentricity
  const P = r.loads.P, ptxt = ["D", "Lr", "L", "S"].filter(k => P[k] > 0).map(k => `${k} ${fmt(P[k], 0)}`).join(" · ");
  if (ptxt) {
    const xe = xr + 20;
    line(xe, yR - 34, xe, yR - 4, { stroke: "#b91c1c", "stroke-width": 1.6 });
    svg.append(h("polygon", { points: `${xe},${yR - 2} ${xe - 3.5},${yR - 9} ${xe + 3.5},${yR - 9}`, fill: "#b91c1c" }));
    text(xe + 6, yR - 24, `${ptxt} plf`, { fill: "#b91c1c", "font-weight": 600 });
    text(xe + 6, yR - 11, `e = ${fmt(r.loads.ecc, 2)} in`, { fill: "#b91c1c" });
  }
  // lateral pressure on the outside face
  const lat = [r.loads.wind > 0 ? `W ${fmt(r.loads.wind, 1)} psf` : null, r.loads.seismic > 0 ? `E ${fmt(r.loads.seismic, 1)} psf` : null].filter(Boolean);
  if (lat.length) {
    const xa = xl - 34, n = Math.max(4, Math.round((yB - yT) / 26));
    line(xa, yT, xa, yB, { stroke: "#0891b2" });
    for (let i = 0; i <= n; i++) arrow(xa, yT + (yB - yT) * i / n, xl - 2, "#0891b2");
    lat.forEach((t, i) => text(xa - 6, yM - 6 + i * 14, t, { "text-anchor": "end", fill: "#0e7490", "font-weight": 600 }));
  }
  // deflected shape (schematic) and the design section
  const bow = 14;
  svg.append(h("path", { d: `M${x0},${yB} Q${x0 + 2 * bow},${yM} ${x0},${yR}`, fill: "none", stroke: "#7c3aed", "stroke-width": 1.2, "stroke-dasharray": "3 3" }));
  line(xl - 6, yM, xr + 30, yM, { stroke: "#7c3aed", "stroke-width": 0.8, "stroke-dasharray": "2 3" });
  text(xr + 34, yM + 4, "design section", { fill: "#6d28d9" });
  // dimensions
  const xd = W - 44;
  const dim = (ya, yb, t) => {
    line(xd, ya, xd, yb, { stroke: "#94a3b8" }); line(xd - 4, ya, xd + 4, ya, { stroke: "#94a3b8" }); line(xd - 4, yb, xd + 4, yb, { stroke: "#94a3b8" });
    text(xd + 8, (ya + yb) / 2, t, { "text-anchor": "middle", transform: `rotate(-90 ${xd + 8} ${(ya + yb) / 2})`, "dominant-baseline": "hanging" });
  };
  dim(yB, yR, `${o.hLabel || "lc"} = ${fmt(g.lc, 2)} ft`);
  if (g.parapet > 0) dim(yR, yT, `${fmt(g.parapet, 2)} ft`);
  text(x0, yT - 18, o.title || `h = ${fmt(g.h, 2)} in`, { "text-anchor": "middle", "font-weight": 600 });
  text(x0, yT - 5, r.section.bars, { "text-anchor": "middle", fill: "#1d4ed8" });
  text(x0, yB + 28, `roof reaction ${fmt(r.reactions.roof, 0)} plf · base ${fmt(r.reactions.base, 0)} plf (factored)`, { "text-anchor": "middle", fill: "#475569" });
  return svg;
}

// Shared load inputs for the wall modules.
export function loadCards(s, on, redraw) {
  return [
    card("Roof or ledger loads", fields(s, [
      { key: "PD", label: "Dead", type: "num", unit: "plf" }, { key: "PLr", label: "Roof live", type: "num", unit: "plf" },
      { key: "PL", label: "Floor live", type: "num", unit: "plf" }, { key: "PS", label: "Snow", type: "num", unit: "plf" },
      { key: "ecc", label: "Eccentricity from the wall centre", type: "num", unit: "in", cls: "full" },
      { key: "live_half", label: "Use 0.5L as the companion live load", type: "check", cls: "full" },
    ], on), { hint: "service loads per foot of wall" }),
    card("Lateral loads", fields(s, [
      { key: "wind", label: "Wind pressure (strength level)", type: "num", unit: "psf", cls: "full" },
      { key: "seismic_mode", label: "Seismic out-of-plane", type: "seg", options: [["none", "None"], ["computed", "Computed"], ["typed", "Typed"]], cls: "full" },
      { key: "SDS", label: "SDS", type: "num", show: x => x.seismic_mode !== "none" },
      { key: "Ie", label: "Ie", type: "num", show: x => x.seismic_mode === "computed" },
      { key: "seismic", label: "Seismic pressure", type: "num", unit: "psf", show: x => x.seismic_mode === "typed" },
      { key: "parapet_relief", label: "Let parapet pressure reduce the mid-height moment", type: "check", cls: "full", show: x => Number(x.parapet) > 0 },
    ], redraw), { hint: "computed: max(0.4 SDS Ie, 0.1) × wall weight" }),
    card("Service deflection factors", fields(s, [
      { key: "wind_service", label: "Wind", type: "num", help: "Factor on the strength-level wind pressure for the deflection check" },
      { key: "seismic_service", label: "Seismic", type: "num" }, { key: "live_service", label: "Floor live", type: "num" },
    ], on, 3), { collapsible: true, collapsed: true }),
  ];
}

const comboTable = r => table(["Combination", "Pu (kip)", "Mua (k-ft)", "Ase,w (in²)", "c (in)", "Icr (in⁴)", "Magnifier", "Mu (k-ft)", "φMn (k-ft)", "Mu/φMn", "Pu/Ag (psi)", "Roof reaction (plf)"],
  r.combos.map(c => [h("span", { title: c.ref }, c.name === r.governing_combo ? h("b", {}, c.name) : c.name), f2(c.Pu), f2(c.Mua), f3(c.Ase), f2(c.c), f1(c.Icr),
    c.stable ? f3(c.magnifier) : "unstable", c.stable ? f2(c.Mu) : "–", f2(c.phiMn), h("b", {}, c.stable ? f2(c.dcr) : "NG"), f1(c.stress), fmt(c.R_roof, 0)]));
const serviceTable = r => table(["Service loads", "Ps (kip)", "Msa (k-ft)", "Ma (k-ft)", "Mn (k-ft)", "Δcr (in)", "Δn (in)", "Δs (in)", "lc/150 (in)"],
  r.service.map(x => [x.name, f2(x.Ps), f2(x.Msa), f2(x.Ma), f2(x.Mn), f3(x.delta_cr), f2(x.delta_n), x.converged ? h("b", {}, f3(x.delta_s)) : "no solution", f2(x.limit)]));

export const slenderWall = simpleModule({
  id: "slenderwall", title: "Concrete slender wall", icon: "tiltwall", group: "Walls", endpoint: "/api/walls/concrete-slender",
  sub: "ACI 318-19 Section 11.8: tilt-up or cast-in-place panel out-of-plane, P-delta moment by combination, φMn with axial load, cracking, axial stress and service deflection",
  defaults: () => ({ name: "W-1", lc: 24, parapet: 3, h: 7.25, strip: 12, fc: 4000, fy: 60, wc: 150, lambda: 1, construction: "precast",
    bar_size: "#5", bar_spacing: 12, layers: "center", cover: 1, d: "", horiz_size: "#4", horiz_spacing: 12,
    PD: 400, PLr: 300, PL: 0, PS: 0, ecc: 3, live_half: false, wind: 30, seismic_mode: "computed", SDS: 1.0, Ie: 1.0, seismic: 30,
    parapet_relief: false, wind_service: 0.42, seismic_service: 0.7, live_service: 0.5 }),
  inputs(s, ctx) {
    const on = () => ctx.changed(false), redraw = () => ctx.changed(true);
    return [
      card("Panel", fields(s, [
        { key: "name", label: "Mark", type: "text" }, { key: "construction", label: "Construction", type: "select", options: [["precast", "Tilt-up / precast"], ["cast", "Cast-in-place"]] },
        { key: "lc", label: "Unsupported height lc", type: "num", unit: "ft" }, { key: "parapet", label: "Parapet above the roof", type: "num", unit: "ft" },
        { key: "h", label: "Thickness h", type: "num", unit: "in" }, { key: "strip", label: "Design strip width", type: "num", unit: "in" },
      ], redraw)),
      card("Materials", fields(s, [
        { key: "fc", label: "f'c", type: "num", unit: "psi" }, { key: "fy", label: "fy", type: "num", unit: "ksi" },
        { key: "wc", label: "Unit weight", type: "num", unit: "pcf" }, { key: "lambda", label: "λ", type: "num" },
      ], on)),
      card("Reinforcement", fields(s, [
        { key: "layers", label: "Vertical bars", type: "seg", options: [["center", "One layer at the centre"], ["each_face", "Each face"]], cls: "full" },
        { key: "bar_size", label: "Vertical bar", type: "select", options: SIZES }, { key: "bar_spacing", label: "Spacing", type: "num", unit: "in" },
        { key: "cover", label: "Clear cover to vertical bars", type: "num", unit: "in", show: x => x.layers === "each_face" },
        { key: "d", label: "Effective depth d (blank = automatic)", type: "num", unit: "in", placeholder: "auto" },
        { key: "horiz_size", label: "Horizontal bar", type: "select", options: SIZES }, { key: "horiz_spacing", label: "Spacing", type: "num", unit: "in" },
      ], redraw), { hint: "each face: spacing is per face" }),
      ...loadCards(s, on, redraw),
    ];
  },
  results(r, s) {
    const sec = r.section, g = r.combos.find(c => c.name === r.governing_combo);
    return [
      banner(r.ok, `${s.name}: ${fmt(sec.h, 2)} in wall, ${sec.bars}`, `${r.governing} governs · ${r.governing_combo} · lc/h = ${f1(sec.slenderness)} · ${f1(sec.wall_psf)} psf`, r.dcr),
      h("div", { class: "cols2" }, card("Elevation", wallElevation(r, s)),
        card("Key results", kv([["Governing combination", r.governing_combo],
          ["Pu at mid-height", `${f2(g.Pu)} kip`], ["Mua / Mu", `${f2(g.Mua)} / ${g.stable ? f2(g.Mu) : "unstable"} k-ft`],
          ["φMn / Mcr", `${f2(g.phiMn)} / ${f2(sec.Mcr)} k-ft`], ["Ase,w / As", `${f3(g.Ase)} / ${f3(sec.As)} in²`],
          ["d / c", `${f2(sec.d)} / ${f2(g.c)} in`], ["Icr / Ig", `${f1(g.Icr)} / ${fmt(sec.Ig, 0)} in⁴`],
          ["ρl / ρt", `${fmt(sec.rho_l, 4)} / ${fmt(sec.rho_t, 4)}`],
          ["Out-of-plane pressure W / E", `${f1(r.loads.wind)} / ${f1(r.loads.seismic)} psf`],
          ["Roof reaction (factored)", `${fmt(r.reactions.roof, 0)} plf, ${r.reactions.roof_combo}`],
          ["Base reaction (factored)", `${fmt(r.reactions.base, 0)} plf`]]))),
      card("Strength and deflection checks", checksTable(r.checks)),
      card("Section conditions, minimum steel and spacing", checksTable(r.limits)),
      card("By load combination", comboTable(r), { hint: `values for the ${fmt(sec.b, 0)} in strip` }),
      card("Service deflection", serviceTable(r)),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Concrete Slender Wall", ok: r.ok, code: "ACI 318-19 · ASCE 7-22",
      summary: `${fmt(r.section.h, 2)} in wall · lc ${fmt(r.geometry.lc, 2)} ft · ${r.section.bars} vertical, ${r.section.horizontal} horizontal · ${r.governing_combo} · max DCR ${f2(r.dcr)}`,
      foot: "Generated by Steel Designer. Out-of-plane slender wall analysis per ACI 318-19 Section 11.8. The engineer of record is responsible for verifying inputs, assumptions and results.",
      sections: [{ title: "Elevation", node: wallElevation(r, s) }, { title: "Checks", node: checksTable(r.checks) }, { title: "Section conditions, minimum steel and spacing", node: checksTable(r.limits) },
        { title: "By load combination", node: comboTable(r) }, { title: "Service deflection", node: serviceTable(r) },
        { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
