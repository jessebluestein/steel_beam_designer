// Flitch beam: steel plate(s) bolted between or alongside wood plies (NDS + AISC 360-22 ASD).
import { h, f0, f1, f2, f3, fmt, frac } from "../core.js";
import { fields, card, rowTable } from "../form.js";
import { banner, checksTable, stepsView, notesList, stat, kv, lineChart } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

const KINDS = [["sawn", "Sawn lumber (DF-L)"], ["timber", "Timber (DF-L B&S)"], ["lvl", "LVL 2.0E (generic)"], ["psl", "PSL 2.2E (generic)"]];
const GRADES = {
  sawn: ["DF-L No.2", "DF-L No.1", "DF-L Select Structural"],
  timber: ["DF-L No.2 B&S", "DF-L No.1 B&S", "DF-L Select Structural B&S"],
  lvl: ["2.0E LVL"], psl: ["2.2E PSL"],
};
const TYPES = ["D", "L", "Lr", "S"];
const WOOD = "#e7c08a", WOOD_LINE = "#8a5a2b", STEEL = "#64748b";
const lb = v => `${f0(v)} lb`;

// Cross-section drawn to scale: wood plies, plates and the two bolt lines.
function sectionSketch(r) {
  const w = r.wood, st = r.steel, bo = r.bolts, layers = bo.layers.split("");
  const total = layers.reduce((a, c) => a + (c === "w" ? w.t : st.t), 0);
  const W = 320, H = 300, pad = 46;
  const sc = Math.min((W - 2 * pad) / (total + 2), (H - 2 * pad) / w.d);
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${H}`, style: { maxHeight: "320px" } });
  const top = (H - w.d * sc) / 2 - 6;
  let x = (W - total * sc) / 2;
  const x0 = x;
  for (const c of layers) {
    if (c === "w") {
      svg.append(h("rect", { x, y: top, width: w.t * sc, height: w.d * sc, fill: WOOD, stroke: WOOD_LINE, "stroke-width": 1.3 }));
      for (let i = 1; i < 5; i++) svg.append(h("path", { d: `M${x + 2},${top + w.d * sc * i / 5} q${w.t * sc / 2 - 2},${i % 2 ? 5 : -5} ${w.t * sc - 4},0`, fill: "none", stroke: "#d2a56b", "stroke-width": 0.7 }));
      x += w.t * sc;
    } else {
      svg.append(h("rect", { x, y: top + (w.d - st.d) / 2 * sc, width: Math.max(st.t * sc, 2.5), height: st.d * sc, fill: STEEL, stroke: "#1e293b", "stroke-width": 0.8 }));
      x += st.t * sc;
    }
  }
  // bolts
  for (const yb of [top + bo.edge * sc, top + (w.d - bo.edge) * sc]) {
    svg.append(h("line", { x1: x0 - 7, x2: x + 7, y1: yb, y2: yb, stroke: "#0f172a", "stroke-width": Math.max(1.6, bo.D * sc * 0.55) }));
    svg.append(h("rect", { x: x0 - 11, y: yb - 5, width: 4, height: 10, fill: "#0f172a" }), h("rect", { x: x + 7, y: yb - 5, width: 4, height: 10, fill: "#0f172a" }));
  }
  const t = (xx, yy, s, o = {}) => svg.append(h("text", { x: xx, y: yy, "text-anchor": "middle", "font-size": 12, fill: "#475569", ...o }, s));
  t(W / 2, top - 10, `${w.plies > 1 ? `(${w.plies}) ` : ""}${frac(w.t)} × ${frac(w.d)} ${w.grade}`, { fill: "#7c4a1e", "font-weight": 600 });
  t(W / 2, top + w.d * sc + 18, `(${st.n}) PL ${frac(st.t)} × ${frac(st.d)}, Fy ${fmt(st.Fy, 0)} ksi`, { fill: "#334155", "font-weight": 600 });
  t(W / 2, top + w.d * sc + 34, `${frac(bo.D)} in bolts at ${fmt(bo.spacing, 0)} in, ${bo.per_station} per station`);
  const xl = x0 - 26, ym = top + w.d * sc / 2;
  svg.append(h("text", { x: xl, y: ym, "text-anchor": "middle", "font-size": 12, fill: "#475569", transform: `rotate(-90 ${xl} ${ym})` }, `${frac(w.d)} in`));
  return svg;
}

function shareBar(r) {
  const s = r.share, bar = (lbl, a) => h("div", { style: { margin: "6px 0" } }, h("div", { class: "ref" }, lbl),
    h("div", { style: { display: "flex", height: "18px", borderRadius: "4px", overflow: "hidden", fontSize: "11px", color: "#fff", lineHeight: "18px", textAlign: "center" } },
      h("div", { style: { width: `${(1 - a) * 100}%`, background: "#b7791f" } }, `wood ${f0((1 - a) * 100)}%`),
      h("div", { style: { width: `${a * 100}%`, background: STEEL } }, `steel ${f0(a * 100)}%`)));
  return h("div", {}, bar("Short-term loads", s.steel), bar(`Dead load after creep (Kcr = ${fmt(r.deflection.kcr, 2)})`, s.steel_long));
}

const momentChart = r => h("div", {}, h("div", { class: "ref" }, "Governing ASD moment on the whole beam (lb-ft)"),
  lineChart([{ x: r.diagram.x, y: r.diagram.M, color: "#2563eb", fill: true, label: "M" }], { invertY: true, xLabel: "ft", xUnit: "ft", height: 170 }));

const comboTable = r => h("div", { class: "scroll-x" }, h("table", { class: "data" },
  h("thead", {}, h("tr", {}, ["Combination", "CD", "M (lb-ft)", "V (lb)", "Wood M (lb-ft)", "Plate M (lb-ft)"].map((t, i) => h("th", { class: i ? "num" : "" }, t)))),
  h("tbody", {}, r.combos.map(c => h("tr", {}, [c.combo, f2(c.CD), f0(c.M), f0(c.V), f0(c.M_wood), f0(c.M_steel)].map((v, i) => h("td", { class: i ? "num" : "" }, v)))))));

export const flitchBeam = simpleModule({
  id: "flitchbeam", title: "Flitch beam", icon: "flitch", group: "Wood", endpoint: "/api/wood/flitch",
  sub: "Steel plates bolted to wood plies: load shared by stiffness, NDS wood checks, AISC plate bending, creep deflection and the bolts that transfer the load",
  defaults: () => ({ name: "FB-1", span: 14, kind: "sawn", grade: "DF-L No.2", b: 1.5, d: 11.25, plies: 2, n_plates: 1, tp: 0.5, dp: 11, Fy: 36,
    dist_loads: [{ type: "D", w: 200, desc: "Floor dead" }, { type: "L", w: 400, desc: "Floor live" }], point_loads: [],
    self_weight: true, lu: 0, bolt_dia: 0.5, bolt_spacing: 16, bolts_per_station: 2, bolt_edge: 2, end_bolts: 4, plate_bears: true,
    bearing: 3.5, defl_limit_LL: 360, defl_limit_TL: 240, kcr: 1.5 }),
  inputs(s, ctx) {
    const on = () => ctx.changed(false), redraw = () => ctx.changed(true);
    if (!GRADES[s.kind]) s.kind = "sawn";
    if (!GRADES[s.kind].includes(s.grade)) s.grade = GRADES[s.kind][0];
    return [
      card("Beam", fields(s, [
        { key: "name", label: "Mark", type: "text" }, { key: "span", label: "Span", type: "num", unit: "ft" },
        { key: "lu", label: "Unbraced length (0 = continuous)", type: "num", unit: "ft" }, { key: "self_weight", label: "Include self weight", type: "check" },
      ], on)),
      card("Wood plies", fields(s, [
        { key: "kind", label: "Product", type: "select", options: KINDS, cls: "full" },
        { key: "grade", label: "Grade", type: "select", options: GRADES[s.kind] }, { key: "plies", label: "Number of plies", type: "num" },
        { key: "b", label: "Thickness of one ply", type: "num", unit: "in" }, { key: "d", label: "Depth", type: "num", unit: "in" },
      ], (k) => (k === "kind" ? redraw() : on())), { hint: "2x = 1.5 in, LVL = 1.75 in" }),
      card("Steel plates", fields(s, [
        { key: "n_plates", label: "Number of plates", type: "num" }, { key: "Fy", label: "Fy", type: "select", numeric: true, options: [[36, "36 ksi (A36)"], [50, "50 ksi (A572 Gr. 50)"]] },
        { key: "tp", label: "Thickness", type: "num", unit: "in" }, { key: "dp", label: "Depth", type: "num", unit: "in" },
      ], on), { hint: "plates alternate with the plies" }),
      card("Uniform loads", rowTable(s.dist_loads, [
        { key: "type", label: "Type", type: "select", options: TYPES }, { key: "w", label: "w (plf)", type: "num" }, { key: "desc", label: "Description", type: "text" },
      ], on, { addLabel: "Load", newRow: () => ({ type: "D", w: 100, desc: "" }) }), { hint: "service loads over the full span" }),
      card("Point loads", rowTable(s.point_loads, [
        { key: "type", label: "Type", type: "select", options: TYPES }, { key: "P", label: "P (lb)", type: "num" }, { key: "x", label: "x (ft)", type: "num" }, { key: "desc", label: "Description", type: "text" },
      ], on, { addLabel: "Load", newRow: () => ({ type: "D", P: 1000, x: s.span / 2, desc: "" }) })),
      card("Bolts and supports", fields(s, [
        { key: "bolt_dia", label: "Bolt diameter", type: "select", numeric: true, options: [[0.5, "1/2 in"], [0.625, "5/8 in"], [0.75, "3/4 in"], [0.875, "7/8 in"], [1, "1 in"]] },
        { key: "bolt_spacing", label: "Spacing along the span", type: "num", unit: "in" },
        { key: "bolts_per_station", label: "Bolts at each spacing", type: "select", numeric: true, options: [[1, "1 (staggered top / bottom)"], [2, "2 (top and bottom)"]] },
        { key: "bolt_edge", label: "Bolt to wood edge", type: "num", unit: "in" },
        { key: "plate_bears", label: "Plate bears on the support", type: "check" },
        { key: "end_bolts", label: "End bolts each end", type: "num", show: x => !x.plate_bears },
        { key: "bearing", label: "Bearing length", type: "num", unit: "in" },
      ], (k) => (k === "plate_bears" ? redraw() : on()))),
      card("Deflection", fields(s, [
        { key: "defl_limit_LL", label: "Live limit L /", type: "num" }, { key: "defl_limit_TL", label: "Total limit L /", type: "num" },
        { key: "kcr", label: "Creep factor Kcr", type: "num", help: "NDS 3.5.2: 1.5 seasoned lumber, glulam and SCL in dry service; 2.0 unseasoned or wet" },
      ], on), { collapsible: true, collapsed: true }),
    ];
  },
  results(r, s) {
    const b = r.bolts, dfl = r.deflection;
    return [
      banner(r.ok, `${s.name}: ${r.wood.name} + (${r.steel.n}) PL ${frac(r.steel.t)} × ${frac(r.steel.d)}`,
        `${f1(r.span)} ft span · ${r.governing} governs · ${fmt(r.plf, 1)} plf self weight`, r.max_dcr),
      card("Key results", h("div", { class: "stat-row", style: { gridTemplateColumns: "repeat(4, 1fr)" } },
        stat("Steel share", `${f0(r.share.steel * 100)}%`, `${f0(r.share.steel_long * 100)}% of dead after creep`),
        stat("Bolt spacing", `${fmt(b.spacing, 0)} in`, b.s_required ? `${f1(b.s_required)} in allowed by load` : ""),
        stat("Δ live / total", `${f3(dfl.live)}" / ${f3(dfl.total)}"`, `limits ${f3(dfl.live_limit)}" / ${f3(dfl.total_limit)}"`),
        stat("Reaction", lb(r.reaction), `bearing ${f2(r.bearing_required)} in needed`))),
      h("div", { class: "cols2" }, card("Section", sectionSketch(r)),
        card("Load sharing and bolts", [shareBar(r), kv([
          ["E·I wood / steel", `${f0(r.share.EI * r.share.wood / 1e6)} / ${f0(r.share.EI * r.share.steel / 1e6)} ×10⁶ lb-in²`],
          ["Modular ratio Es/E'", f1(r.share.n)],
          ["Plate Mn/Ω", `${f0(r.steel.Ma)} lb-ft (${r.steel.state})`],
          ["Bolt Z⊥ (reference)", `${f0(b.Z)} lb, ${b.desc}, mode ${b.mode}`],
          b.end_required != null ? ["End bolts needed / provided", `${b.end_required} / ${b.end}`] : null,
          b.point_bolts ? ["Extra bolts at the largest point load", `${b.point_bolts} at x = ${f2(b.point_x)} ft`] : null,
          ["Plate d/t", f0(r.steel.d_t)]])])),
      card("Checks", checksTable(r.checks)),
      card("Detailing limits", checksTable(r.limits)),
      h("div", { class: "cols2" }, card("Moment", momentChart(r)), card("Load combinations", comboTable(r))),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Flitch Beam", ok: r.ok, code: "NDS 2018 · AISC 360-22 (ASD) · ASCE 7-22",
      summary: `${r.wood.name} + (${r.steel.n}) PL ${frac(r.steel.t)} × ${frac(r.steel.d)} · ${f1(r.span)} ft span · ${frac(r.bolts.D)} in bolts at ${fmt(r.bolts.spacing, 0)} in · max DCR ${f2(r.max_dcr)}`,
      foot: "Generated by Steel Designer. Allowable stress design per the NDS and AISC 360-22. The engineer of record is responsible for verifying inputs, assumptions and results.",
      sections: [{ title: "Section", node: sectionSketch(r) }, { title: "Load sharing", node: shareBar(r) }, { title: "Checks", node: checksTable(r.checks) },
        { title: "Detailing limits", node: checksTable(r.limits) }, { title: "Load combinations", node: comboTable(r) },
        { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
