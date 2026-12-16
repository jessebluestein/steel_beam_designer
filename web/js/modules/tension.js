// Tension member module.
import { h, f1, f2 } from "../core.js";
import { fields, card, rowTable } from "../form.js";
import { banner, dcrBars, checksTable, stepsView, notesList, propsTable } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

const FAMILIES = [["L", "Single angles"], ["2L", "Double angles"], ["WT", "WT tees"], ["W", "W shapes"], ["HSS", "Rectangular HSS"], ["HSSR", "Round HSS"], ["PIPE", "Pipe"], ["C", "C channels"]];
const DEF = { L: "L4x4x3/8", "2L": "2L4x4x3/8x3/8", WT: "WT6x20", W: "W8x31", HSS: "HSS4x4x1/4", HSSR: "HSS4.500x0.237", PIPE: "Pipe4STD", C: "C8x11.5" };
const UOPTS = [[1.0, "1.00 — all elements connected / welded all around"], [0.9, "0.90 — W/tee flange, ≥3 bolts, bf ≥ 2/3d"], [0.85, "0.85 — W/tee flange, ≥3 bolts, bf < 2/3d"], [0.7, "0.70 — W web, ≥4 bolts"], [0.8, "0.80 — angles, ≥4 bolts per line"], [0.6, "0.60 — angles, 3 bolts per line"]];

export default simpleModule({
  id: "tension", title: "Tension member", icon: "tension", group: "Members", endpoint: "/api/tension/analyze",
  sub: "Tensile yielding and rupture with shear lag (AISC 360-22 Chapter D)",
  defaults: () => ({ name: "BR-1", family: "L", shape: "L4x4x3/8", grade: "", length: 14, U: 0.8, holes: { n: 1, dia: 0.8125 },
    loads: [{ type: "D", P: 6 }, { type: "W", P: 28 }], settings: {} }),
  payload: s => ({ ...s, grade: s.grade || null }),
  inputs(s, ctx) {
    const onCh = k => { if (k === "family") { s.shape = DEF[s.family]; ctx.changed(true); return; } ctx.changed(false); };
    return [
      card("Member", fields(s, [
        { key: "name", label: "Mark", type: "text" },
        { key: "family", label: "Shape type", type: "select", options: FAMILIES },
        { key: "shape", label: "Shape", type: "shape", families: st => [st.family] },
        { key: "grade", label: "Steel", type: "select", options: [["", "Default for shape"], "A36", "A572 Gr. 50", "A992", "A500 Gr. C", "A53 Gr. B"] },
        { key: "length", label: "Length", type: "num", unit: "ft" },
      ], onCh, 2)),
      card("Net section", fields(s, [
        { key: "U", label: "Shear lag factor U (Table D3.1)", type: "select", options: UOPTS, numeric: true, cls: "full" },
        { key: "holes.n", label: "Holes across net section", type: "num" },
        { key: "holes.dia", label: "Hole diameter", type: "num", unit: "in" },
      ], onCh), { hint: "An = Ag − n(dh + 1/16)t" }),
      card("Tension loads (unfactored)", rowTable(s.loads, [{ key: "type", label: "Type", type: "type", width: "70px" }, { key: "P", label: "P tension (kip)", type: "num" }, { key: "desc", label: "Description", type: "text" }],
        () => ctx.changed(), { addLabel: "Load", newRow: () => ({ type: "D", P: 0 }) })),
    ];
  },
  results(r, s) {
    return [
      banner(r.ok, `${r.section.name} · ${s.name}`, `${r.section.grade} (Fy = ${r.section.Fy}, Fu = ${r.section.Fu} ksi) · Pu = ${f1(r.gov.Pu)} kip (${r.gov.combo})`, r.max_dcr),
      card("Demand / capacity", dcrBars(r.checks.filter(c => c.dcr !== null).map(c => [c.name.replace(/\s*\(.*\)/, ""), c.dcr]))),
      card("Checks", checksTable(r.checks)),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)),
        h("div", {}, card(`Section · ${r.section.name}`, propsTable(r.section, ["W", "A", "d", "b", "t", "bf", "tw", "tf", "rx", "ry", "rz", "Ht", "B", "tdes", "OD"])), card("Notes", notesList(r.notes)))),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Tension Member", ok: r.ok, summary: `${r.section.name} · ${r.section.grade} · L = ${s.length} ft`,
      sections: [{ title: "Checks", node: checksTable(r.checks) }, { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
