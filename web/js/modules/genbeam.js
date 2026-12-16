// General beam analysis: any material, typed E and I, no design check.
import { h, f1, f2, f3, fmt } from "../core.js";
import { fields, card, rowTable } from "../form.js";
import { banner, notesList, stat, lineChart } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

function table(heads, rows) {
  return h("div", { class: "scroll-x" }, h("table", { class: "data" },
    h("thead", {}, h("tr", {}, heads.map((t, i) => h("th", { class: i ? "num" : "" }, t)))),
    h("tbody", {}, rows.map(r => h("tr", {}, r.map((c, i) => h("td", { class: i ? "num" : "" }, c)))))));
}
const charts = r => { const d = r.diagrams; return h("div", {},
  h("div", { class: "ref" }, "Moment envelope (k-ft), sagging plotted downward"),
  lineChart([{ x: d.x, y: d.M_max.map(v => Math.max(v, 0)), color: "#2563eb", fill: true, label: "M+" }, { x: d.x, y: d.M_min.map(v => Math.min(v, 0)), color: "#7c3aed", fill: true, label: "M−" }], { invertY: true, xLabel: "ft", xUnit: "ft", height: 180 }),
  h("div", { class: "ref", style: { marginTop: "8px" } }, "Shear envelope (kip)"),
  lineChart([{ x: d.x, y: d.V_max, color: "#0891b2", fill: true, label: "V max" }, { x: d.x, y: d.V_min, color: "#0d9488", fill: true, label: "V min" }], { xLabel: "ft", xUnit: "ft", height: 160 }),
  h("div", { class: "ref", style: { marginTop: "8px" } }, "Deflection envelope (in), downward plotted downward"),
  lineChart([{ x: d.xd, y: d.D_max, color: "#ea580c", fill: true, label: "Δ down" }, { x: d.xd, y: d.D_min, color: "#65a30d", fill: true, label: "Δ up" }], { invertY: true, xLabel: "ft", xUnit: "ft", height: 160 })); };
const spanTable = r => table(["Span", "Length (ft)", "M+ (k-ft)", "M− (k-ft)", "V (kip)", "Δ (in)", "at x (ft)", "L / Δ", "Combination"],
  r.spans.map(s => [`${s.span}${s.cantilever ? " (cantilever)" : ""}`, f1(s.L), f1(s.M_max), f1(s.M_min), f1(s.V_max), h("b", {}, f3(s.defl)), f2(s.defl_x), s.ratio ? `L/${fmt(s.ratio, 0)}` : "–", s.defl_combo]));
const reactTable = r => table(["Support x (ft)", "Type", "By load type (kip)", "R max (kip)", "R min (kip)", "Fixing moment (k-ft)"],
  r.reactions.map(x => [f2(x.x), x.type, Object.entries(x.by_type).map(([k, v]) => `${k} ${f2(v)}`).join(" · "), h("b", {}, f2(x.R_max)), f2(x.R_min), x.M_max == null ? "–" : `${f1(x.M_min)} to ${f1(x.M_max)}`]));
const comboTable = r => table(["Combination", "M+ (k-ft)", "M− (k-ft)", "V (kip)", ...r.reactions.map((x, i) => `R${i + 1} (kip)`)],
  r.combos.map(c => [c.combo, f1(c.M_max), f1(c.M_min), f1(c.V_max), ...c.R.map(v => f2(v))]));

export const generalBeam = simpleModule({
  id: "generalbeam", title: "General beam analysis", icon: "genbeam", group: "Analysis", endpoint: "/api/general-beam",
  sub: "Moments, shears, reactions and deflections for a beam of any material with a typed E and I; multi-span, cantilevers, pattern live load",
  defaults: () => ({ name: "GB-1", length: 30, E: 10100, I: 250, weight: 12, combos: "asd",
    supports: [{ x: 0, type: "pin" }, { x: 20, type: "pin" }], dist_loads: [{ type: "D", w1: 0.2, x1: "", x2: "", desc: "" }, { type: "L", w1: 0.4, x1: "", x2: "", desc: "" }],
    point_loads: [{ type: "L", P: 1.5, x: 30, desc: "Tip load" }], settings: { pattern: ["L"] } }),
  inputs(s, ctx) {
    const on = () => ctx.changed(false);
    return [
      card("Member", [fields(s, [
        { key: "name", label: "Mark", type: "text" }, { key: "length", label: "Total length", type: "num", unit: "ft" },
        { key: "E", label: "E", type: "num", unit: "ksi" }, { key: "I", label: "I", type: "num", unit: "in⁴" },
        { key: "weight", label: "Self weight", type: "num", unit: "plf" },
        { key: "combos", label: "Combinations", type: "select", options: [["asd", "ASD (ASCE 7 2.4)"], ["lrfd", "LRFD (ASCE 7 2.3)"], ["sum", "Sum of loads as entered"]] },
      ], on), h("div", { class: "ref", style: { margin: "6px 0" } }, "Supports"), rowTable(s.supports, [
        { key: "x", label: "x (ft)", type: "num" }, { key: "type", label: "Type", type: "select", options: [["pin", "Pinned"], ["fixed", "Fixed (ends only)"]] },
      ], on, { addLabel: "Support", newRow: () => ({ x: s.length, type: "pin" }) })], { hint: "aluminum 10,100 · wood about 1,600 · steel 29,000 ksi" }),
      card("Distributed loads", rowTable(s.dist_loads, [
        { key: "type", label: "Type", type: "type" }, { key: "w1", label: "w (klf)", type: "num" },
        { key: "x1", label: "From (ft)", type: "num", placeholder: "0" }, { key: "x2", label: "To (ft)", type: "num", placeholder: "end" }, { key: "desc", label: "Description", type: "text" },
      ], on, { addLabel: "Load", newRow: () => ({ type: "D", w1: 0.2, x1: "", x2: "", desc: "" }) })),
      card("Point loads and moments", rowTable(s.point_loads, [
        { key: "type", label: "Type", type: "type" }, { key: "P", label: "P (kip)", type: "num" }, { key: "M", label: "M (k-ft)", type: "num" }, { key: "x", label: "x (ft)", type: "num" }, { key: "desc", label: "Description", type: "text" },
      ], on, { addLabel: "Load", newRow: () => ({ type: "D", P: 1, M: 0, x: s.length / 2, desc: "" }) })),
    ];
  },
  results(r, s) {
    return [
      banner(true, `${s.name}: M = ${f1(Math.max(r.M_pos.value, -r.M_neg.value))} k-ft, Δ = ${f3(r.defl.value)} in`, `EI = ${fmt(r.EI, 0)} k-in² · ${r.mode === "lrfd" ? "LRFD" : r.mode === "sum" ? "loads as entered" : "ASD"} combinations`, 0, "V (kip)", { badge: "Analysis", value: f1(r.V.value) }),
      card("Key results", h("div", { class: "stat-row", style: { gridTemplateColumns: "repeat(4, 1fr)" } },
        stat("M+ (sagging)", f1(r.M_pos.value), `k-ft at ${f1(r.M_pos.x)} ft`), stat("M− (hogging)", f1(r.M_neg.value), `k-ft at ${f1(r.M_neg.x)} ft`),
        stat("Shear", f1(r.V.value), `kip at ${f1(r.V.x)} ft`), stat("Deflection", f3(r.defl.value), `in down at ${f1(r.defl.x)} ft · up ${f3(r.defl_up.value)}`))),
      card("Diagrams", charts(r)), card("Spans", spanTable(r)), card("Reactions", reactTable(r)), card("By combination", comboTable(r)), card("Notes", notesList(r.notes)),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "General Beam Analysis", ok: true, code: "Elastic analysis · ASCE 7-22 combinations", summary: `E = ${fmt(r.E, 0)} ksi · I = ${fmt(r.I, 1)} in⁴ · M+ ${f1(r.M_pos.value)} · M− ${f1(r.M_neg.value)} k-ft · Δ ${f3(r.defl.value)} in`,
      foot: "Generated by Steel Designer. Analysis only: no strength check is made. The engineer of record is responsible for verifying inputs, assumptions and results.",
      sections: [{ title: "Diagrams", node: charts(r) }, { title: "Spans", node: spanTable(r) }, { title: "Reactions", node: reactTable(r) }, { title: "By combination", node: comboTable(r) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
