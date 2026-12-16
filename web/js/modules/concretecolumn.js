// Reinforced concrete column, ACI 318-19: P-M-M interaction by strain compatibility and nonsway slenderness.
import { h, f1, f2, f3, fmt } from "../core.js";
import { fields, card, rowTable } from "../form.js";
import { banner, checksTable, stepsView, notesList, kv, xyChart } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

const SIZES = ["#5", "#6", "#7", "#8", "#9", "#10", "#11", "#14", "#18"];

function table(heads, rows) {
  return h("div", { class: "scroll-x" }, h("table", { class: "data" },
    h("thead", {}, h("tr", {}, heads.map((t, i) => h("th", { class: i ? "num" : "" }, t)))),
    h("tbody", {}, rows.map(r => h("tr", {}, r.map((c, i) => h("td", { class: i ? "num" : "" }, c)))))));
}

// Cross-section with bars and tie drawn to scale; x to the right, y up.
function sectionSketch(r) {
  const s = r.section, W = 300, H = 290, pad = 40;
  const sc = Math.min((W - 2 * pad) / s.b, (H - 2 * pad) / s.h);
  const cx = W / 2, cy = H / 2;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${H}`, style: { maxHeight: "300px" } });
  const tw = Math.max(1.2, s.tie_db * sc), off = (s.cover + s.tie_db / 2) * sc;
  if (s.kind === "circ") {
    svg.append(h("circle", { cx, cy, r: s.b * sc / 2, fill: "#e2e8f0", stroke: "#475569", "stroke-width": 1.5 }));
    svg.append(h("circle", { cx, cy, r: s.b * sc / 2 - off, fill: "none", stroke: "#64748b", "stroke-width": tw, "stroke-dasharray": s.spiral ? "7 3" : null }));
  } else {
    svg.append(h("rect", { x: cx - s.b * sc / 2, y: cy - s.h * sc / 2, width: s.b * sc, height: s.h * sc, fill: "#e2e8f0", stroke: "#475569", "stroke-width": 1.5 }));
    svg.append(h("rect", { x: cx - s.b * sc / 2 + off, y: cy - s.h * sc / 2 + off, width: s.b * sc - 2 * off, height: s.h * sc - 2 * off, rx: Math.max(3, 2 * s.tie_db * sc), fill: "none", stroke: "#64748b", "stroke-width": tw }));
  }
  for (const [x, y] of s.bars) svg.append(h("circle", { cx: cx + x * sc, cy: cy - y * sc, r: Math.max(2.5, s.bar_db * sc / 2), fill: "#1d4ed8" }));
  // axes
  const ax = { stroke: "#94a3b8", "stroke-width": 1, "stroke-dasharray": "4 3" };
  svg.append(h("line", { x1: cx - s.b * sc / 2 - 14, x2: cx + s.b * sc / 2 + 14, y1: cy, y2: cy, ...ax }), h("line", { x1: cx, x2: cx, y1: cy - s.h * sc / 2 - 14, y2: cy + s.h * sc / 2 + 14, ...ax }));
  svg.append(h("text", { x: cx + s.b * sc / 2 + 18, y: cy + 4, "font-size": 11, fill: "#64748b" }, "x"), h("text", { x: cx + 4, y: cy - s.h * sc / 2 - 16, "font-size": 11, fill: "#64748b" }, "y"));
  const lbl = s.kind === "circ" ? `D ${fmt(s.b, 1)} in · ${s.n_bars} ${s.bar_size}` : `b ${fmt(s.b, 1)} in · ${s.n_bars} ${s.bar_size}`;
  svg.append(h("text", { x: cx, y: cy + s.h * sc / 2 + 30, "text-anchor": "middle", "font-size": 12, fill: "#1d4ed8", "font-weight": 600 }, lbl));
  if (s.kind !== "circ") {
    const lx = cx - s.b * sc / 2 - 22;
    svg.append(h("text", { x: lx, y: cy, "text-anchor": "middle", "font-size": 12, fill: "#475569", transform: `rotate(-90 ${lx} ${cy})` }, `h ${fmt(s.h, 1)} in`));
  }
  return svg;
}

const COL = { nominal: "#94a3b8", design: "#2563eb", ok: "#16a34a", bad: "#dc2626", gov: "#f97316" };

function pmChart(r, axis) {
  const d = r.diagram[axis], key = axis === "x" ? "Mcx" : "Mcy", raw = axis === "x" ? "Mux" : "Muy";
  const pts = r.cases.map(c => {
    const gov = c.name === r.governing_case, M = c[key] ?? Math.abs(c[raw]);
    return { x: M, y: c.Pu, r: gov ? 5 : 3.5, color: gov ? COL.gov : c.ratio <= 1 ? COL.ok : COL.bad, label: gov ? c.name : "",
      title: `${c.name}: Pu ${f1(c.Pu)} kip, M ${f1(M)} k-ft, ratio ${f2(c.ratio)}` };
  });
  return h("div", {}, h("div", { class: "ref" }, `Bending about ${axis}: φPn (kip) against φMn${axis} (k-ft)`),
    xyChart({ curves: [{ pts: d.nominal, color: COL.nominal, dash: "5 4" }, { pts: d.design, color: COL.design }], points: pts,
      xLabel: `M${axis} (k-ft)`, yLabel: "P (kip)", height: 300 }));
}

function contourChart(r) {
  const c = r.contour; if (!c) return null;
  return h("div", {}, h("div", { class: "ref" }, `Biaxial contour at Pu = ${f1(c.Pu)} kip (${r.governing_case}): φMnx against φMny (k-ft)`),
    xyChart({ curves: [{ pts: c.pts, color: COL.design, fill: true }], points: [{ x: c.Mcx, y: c.Mcy, color: COL.gov, r: 5, label: "Mu" }],
      xLabel: "Mx (k-ft)", yLabel: "My (k-ft)", height: 300 }));
}

function charts(r) {
  return h("div", {}, h("div", { class: "cols2" }, pmChart(r, "x"), pmChart(r, "y")),
    h("div", { class: "ref", style: { margin: "6px 0" } }, "Solid: design strength with φ and the φPn,max cut-off. Dashed: nominal strength. Points: factored loads with magnified moments; the governing case is orange. Cases with moments about both axes are judged on the biaxial surface, not on these two curves."),
    r.contour ? h("div", { style: { maxWidth: "460px" } }, contourChart(r)) : null);
}

const d2 = v => (v == null ? "–" : f2(v));
const casesTable = r => table(["Case", "Pu (kip)", "Mux (k-ft)", "Muy (k-ft)", "δx", "δy", "Mcx (k-ft)", "Mcy (k-ft)", "φ", "φPn (kip)", "φMnx (k-ft)", "φMny (k-ft)", "Ratio"],
  r.cases.map(c => [h("span", {}, c.name === r.governing_case ? h("b", {}, c.name) : c.name, c.unstable ? h("div", { class: "ref" }, "Pu ≥ 0.75 Pc") : c.axial_cap ? h("div", { class: "ref" }, "φPn,max governs") : null),
    f1(c.Pu), f1(c.Mux), f1(c.Muy), d2(c.delta_x), d2(c.delta_y),
    c.Mcx == null ? "–" : h("span", { title: c.min_x ? "M2,min governs" : "" }, f1(c.Mcx), c.min_x ? "*" : ""), c.Mcy == null ? "–" : h("span", { title: c.min_y ? "M2,min governs" : "" }, f1(c.Mcy), c.min_y ? "*" : ""),
    d2(c.phi), f1(c.phiPn), f1(c.phiMnx), f1(c.phiMny), h("b", { class: c.ratio <= 1 ? "c-ok" : "c-bad" }, f2(c.ratio))]));

const controlTable = (r, axis) => table([`About ${axis}`, "c (in)", "εt", "φ", "Pn (kip)", "Mn (k-ft)", "φPn (kip)", "φMn (k-ft)"],
  r.diagram[axis].control.map(c => [c.name, d2(c.c), c.eps_t == null ? "–" : fmt(c.eps_t, 5), f2(c.phi), f1(c.Pn), f1(c.Mn), h("b", {}, f1(c.phiPn)), h("b", {}, f1(c.phiMn))]));

const slenderTable = r => table(["Axis", "lu (ft)", "k", "r (in)", "k lu / r", "Limit", "M1/M2", "Cm", "Slenderness"],
  ["x", "y"].map(a => { const s = r.slenderness[a]; return [`About ${a}`, f2(s.lu), f2(s.k), f2(s.r), f1(s.klr), f1(s.klr_limit), f2(s.m1m2), f2(s.Cm), s.slender ? "considered" : "neglected"]; }));

export const concreteColumn = simpleModule({
  id: "concretecolumn", title: "Concrete column", icon: "ccolumn", group: "Concrete", endpoint: "/api/concrete/column",
  sub: "ACI 318-19: P-M interaction by strain compatibility, true biaxial bending, nonsway moment magnification and detailing limits for rectangular and circular columns",
  defaults: () => ({ name: "C-1", shape: "rect", b: 18, h: 18, D: 20, fc: 4000, fy: 60, cover: 1.5, bar_size: "#8", nx: 3, ny: 3, n_bars: 8,
    transverse: "ties", tie_size: "#3", tie_spacing: 16, lu_x: 12, k_x: 1, m1m2_x: -1, lu_y: 12, k_y: 1, m1m2_y: -1, beta_dns: "",
    load_mode: "service",
    loads: [{ type: "D", P: 200, Mx: 40, My: 10, desc: "Dead" }, { type: "L", P: 120, Mx: 30, My: 10, desc: "Floor live" }],
    cases: [{ name: "U1", Pu: 430, Mux: 100, Muy: 30 }, { name: "U2", Pu: 180, Mux: 120, Muy: 0 }],
    Vu_x: "", Vu_y: "", settings: { SDS: 1.0, rho: 1.0 } }),
  inputs(s, ctx) {
    const on = () => ctx.changed(false), redraw = () => ctx.changed(true);
    s.settings = s.settings || {};
    const circ = s.shape === "circ", spiral = circ && s.transverse === "spiral";
    return [
      card("Column", fields(s, [
        { key: "name", label: "Mark", type: "text" },
        { key: "shape", label: "Section", type: "seg", options: [["rect", "Rectangular"], ["circ", "Circular"]] },
        { key: "b", label: "Width b (along x)", type: "num", unit: "in", show: x => x.shape !== "circ" }, { key: "h", label: "Depth h (along y)", type: "num", unit: "in", show: x => x.shape !== "circ" },
        { key: "D", label: "Diameter", type: "num", unit: "in", show: x => x.shape === "circ" },
        { key: "transverse", label: "Transverse steel", type: "seg", options: [["ties", "Ties"], ["spiral", "Spiral"]], show: x => x.shape === "circ" },
        { key: "fc", label: "f'c", type: "num", unit: "psi" }, { key: "fy", label: "fy", type: "num", unit: "ksi" },
      ], redraw)),
      card("Reinforcement", fields(s, [
        { key: "bar_size", label: "Longitudinal bars", type: "select", options: SIZES },
        { key: "n_bars", label: "Number of bars", type: "num", show: x => x.shape === "circ" },
        { key: "nx", label: "Bars on each b face", type: "num", help: "Along the top and the bottom face, corners included", show: x => x.shape !== "circ" },
        { key: "ny", label: "Bars on each h face", type: "num", help: "Along each side face, corners included", show: x => x.shape !== "circ" },
        { key: "tie_size", label: spiral ? "Spiral bar" : "Ties", type: "select", options: ["#3", "#4", "#5"] },
        { key: "tie_spacing", label: spiral ? "Spiral pitch" : "Tie spacing", type: "num", unit: "in" },
        { key: "cover", label: `Clear cover to ${spiral ? "spiral" : "ties"}`, type: "num", unit: "in" },
      ], on), { hint: circ ? "bars equally spaced on a circle" : "perimeter layout; total = 2 nx + 2 ny − 4" }),
      card("Slenderness (braced frame)", fields(s, [
        { key: "lu_x", label: "lu, bending about x", type: "num", unit: "ft" }, { key: "lu_y", label: "lu, bending about y", type: "num", unit: "ft" },
        { key: "k_x", label: "k about x", type: "num" }, { key: "k_y", label: "k about y", type: "num" },
        { key: "m1m2_x", label: "M1/M2 about x", type: "num", help: "−1 = single curvature with equal end moments, +1 = full double curvature" },
        { key: "m1m2_y", label: "M1/M2 about y", type: "num", help: "−1 = single curvature with equal end moments, +1 = full double curvature" },
        { key: "beta_dns", label: "βdns (sustained fraction)", type: "num", placeholder: s.load_mode === "service" ? "from dead load" : "0.6", cls: "full" },
      ], on), { hint: "M1/M2 negative for single curvature; lu = 0 ignores slenderness" }),
      card("Loads", [fields(s, [{ key: "load_mode", label: "Enter loads as", type: "seg", options: [["service", "Service loads by type"], ["factored", "Factored cases"]], cls: "full" }], redraw),
        s.load_mode === "factored"
          ? rowTable(s.cases, [{ key: "name", label: "Case", type: "text" }, { key: "Pu", label: "Pu (kip)", type: "num" }, { key: "Mux", label: "Mux (k-ft)", type: "num" }, { key: "Muy", label: "Muy (k-ft)", type: "num" }],
            on, { addLabel: "Case", newRow: rows => ({ name: `U${rows.length + 1}`, Pu: 200, Mux: 50, Muy: 0 }) })
          : rowTable(s.loads, [{ key: "type", label: "Type", type: "type" }, { key: "P", label: "P (kip)", type: "num" }, { key: "Mx", label: "Mx (k-ft)", type: "num" }, { key: "My", label: "My (k-ft)", type: "num" }, { key: "desc", label: "Description", type: "text" }],
            on, { addLabel: "Load", newRow: () => ({ type: "L", P: 50, Mx: 0, My: 0, desc: "" }) })],
        { hint: s.load_mode === "factored" ? "compression positive; first-order moments" : "compression positive; combined per ASCE 7-22" }),
      card("Shear and combination settings", [fields(s, [
        { key: "Vu_y", label: "Vu along y (optional)", type: "num", unit: "kip" }, { key: "Vu_x", label: "Vu along x (optional)", type: "num", unit: "kip" },
      ], on), s.load_mode === "service" ? fields(s, [
        { key: "settings.SDS", label: "SDS (for E)", type: "num", unit: "g" }, { key: "settings.rho", label: "ρ (for E)", type: "num" },
      ], on) : null], { collapsible: true, collapsed: !(s.Vu_x || s.Vu_y) }),
    ];
  },
  results(r, s) {
    const sec = r.section, a = r.axial, g = r.cases.find(c => c.name === r.governing_case) || r.cases[0];
    return [
      banner(r.ok, `${s.name}: ${sec.desc}`, `${r.governing} governs · case ${r.governing_case} · ρg ${f2(sec.rho * 100)}% · ${sec.spiral ? "spiral" : "tied"}, φPn,max ${f1(a.phiPn_max)} kip`, r.dcr),
      h("div", { class: "cols2" }, card("Section", sectionSketch(r)),
        card("Key results", kv([["Governing case", r.governing_case], ["Pu / φPn at the same eccentricity", `${f1(g.Pu)} / ${f1(g.phiPn)} kip`],
          ["Mcx / φMnx", g.Mcx == null ? "–" : `${f1(g.Mcx)} / ${f1(g.phiMnx)} k-ft`], ["Mcy / φMny", g.Mcy == null ? "–" : `${f1(g.Mcy)} / ${f1(g.phiMny)} k-ft`],
          ["δx / δy", `${d2(g.delta_x)} / ${d2(g.delta_y)}`], ["φ · εt", g.eps_t == null ? f2(g.phi) : `${f2(g.phi)} · ${fmt(g.eps_t, 5)}`],
          ["Po / φPn,max", `${f1(a.Po)} / ${f1(a.phiPn_max)} kip`], ["Ag / Ast", `${f1(sec.Ag)} / ${f2(sec.Ast)} in²`],
          ["Clear bar spacing", `${f2(sec.clear_spacing)} in`], ["Self weight", `${fmt(sec.plf, 0)} plf (not included)`]]))),
      card("Strength checks", checksTable(r.checks)),
      card("Slenderness and detailing limits", checksTable(r.limits)),
      card("Interaction diagrams", charts(r)),
      card("Load cases", casesTable(r), { hint: "Mc = δ × M2 · * = minimum moment M2,min · ratio along the load ray" }),
      card("Slenderness", slenderTable(r)),
      card("Interaction control points", [controlTable(r, "x"), h("div", { style: { height: "10px" } }), controlTable(r, "y")]),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Reinforced Concrete Column", ok: r.ok, code: "ACI 318-19 · ASCE 7-22",
      summary: `${r.section.desc} · f'c ${fmt(s.fc, 0)} psi, fy ${fmt(s.fy, 0)} ksi · governing case ${r.governing_case} · max DCR ${f2(r.dcr)}`,
      foot: "Generated by Steel Designer. Strength design per ACI 318-19 with nonsway moment magnification. The engineer of record is responsible for verifying inputs, assumptions and results.",
      sections: [{ title: "Section", node: sectionSketch(r) }, { title: "Checks", node: checksTable(r.checks) }, { title: "Slenderness and detailing limits", node: checksTable(r.limits) },
        { title: "Interaction diagrams", node: charts(r) }, { title: "Load cases", node: casesTable(r) }, { title: "Slenderness", node: slenderTable(r) },
        { title: "Control points, about x", node: controlTable(r, "x") }, { title: "Control points, about y", node: controlTable(r, "y") },
        { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
