// Bolted flange-plate moment connection (AISC Manual Part 12) with column J10 checks.
import { h, f0, f1, f2, frac } from "../core.js";
import { fields, card } from "../form.js";
import { banner, dcrBars, checksTable, stepsView, notesList } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

const DIAS = [[0.75, "3/4\""], [0.875, "7/8\""], [1.0, "1\""], [1.125, "1-1/8\""]];
const THK = [0.5, 0.625, 0.75, 0.875, 1, 1.125, 1.25, 1.5, 1.75, 2].map(t => [t, frac(t) + "\""]);

function drawing(r) {
  const g = r.geometry, sc = 13;
  const colW = g.dc * sc, plen = g.plate_len * sc, beamL = plen + 5 * sc;
  const W = 40 + colW + beamL + 40, Hh = (g.d + 2 * g.tp) * sc + 110;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${Hh}`, style: { maxHeight: "400px" } });
  const x0 = 30, y0 = 45, cx1 = x0 + colW;
  const T = (x, y, s, o = {}) => svg.append(h("text", { x, y, "font-size": 12, fill: "#475569", ...o }, s));
  // column (elevation: flanges as vertical strips)
  svg.append(h("rect", { x: x0, y: 8, width: colW, height: Hh - 20, fill: "#f1f5f9", stroke: "#334155" }));
  svg.append(h("rect", { x: x0, y: 8, width: Math.max(3, g.tfc * sc), height: Hh - 20, fill: "#cbd5e1", stroke: "#334155" }));
  svg.append(h("rect", { x: cx1 - Math.max(3, g.tfc * sc), y: 8, width: Math.max(3, g.tfc * sc), height: Hh - 20, fill: "#cbd5e1", stroke: "#334155" }));
  T(x0 + colW / 2, Hh - 2, r.column.name, { "text-anchor": "middle", "font-weight": 700, fill: "#0f172a" });
  // beam
  const tp = Math.max(4, g.tp * sc), bt = y0 + tp, d = g.d * sc, tf = Math.max(3, g.tf * sc);
  const bx = cx1 + 0.75 * sc;
  svg.append(h("rect", { x: bx, y: bt, width: beamL, height: d, fill: "#f8fafc", stroke: "#334155", "stroke-width": 1.3 }));
  svg.append(h("rect", { x: bx, y: bt, width: beamL, height: tf, fill: "#cbd5e1" }));
  svg.append(h("rect", { x: bx, y: bt + d - tf, width: beamL, height: tf, fill: "#cbd5e1" }));
  T(bx + beamL - 6, bt + d / 2 + 4, r.beam.name, { "text-anchor": "end", "font-weight": 700, fill: "#0f172a" });
  // plates
  for (const y of [bt - tp, bt + d]) {
    svg.append(h("rect", { x: cx1, y, width: plen, height: tp, fill: "#93c5fd", stroke: "#1d4ed8" }));
    for (let i = 0; i < g.nr; i++) {
      const xb = cx1 + (g.gap + i * g.s) * sc;
      svg.append(h("rect", { x: xb - g.db * sc / 2, y: y - (y < bt ? 5 : tf + 1), width: g.db * sc, height: tp + tf + 6, fill: "#0f172a", rx: 1 }));
    }
    svg.append(h("path", { d: g.weld === "CJP" ? `M${cx1},${y} l7,0 l-7,${tp}z` : `M${cx1},${y - 5} l6,5 l-6,0z M${cx1},${y + tp + 5} l6,-5 l-6,0z`, fill: "#f97316" }));
  }
  // force arrows
  const ax = cx1 + plen + 34;
  const arrow = (y, dir) => svg.append(h("path", { d: `M${ax - 26 * dir},${y} H${ax + 10 * dir} m${-7 * dir},-5 l${7 * dir},5 l${-7 * dir},5`, stroke: "#dc2626", "stroke-width": 2, fill: "none" }));
  arrow(bt - tp / 2, 1); arrow(bt + d + tp / 2, -1);
  T(ax - 20, bt - tp - 8, `T = ${f0(r.Puf)} k`, { fill: "#dc2626", "font-weight": 700 });
  T(ax - 20, bt + d + tp + 18, `C = ${f0(r.Puf)} k`, { fill: "#dc2626", "font-weight": 700 });
  T(cx1 + 4, bt - tp - 8, `PL ${g.tp_frac}" × ${f2(g.bp)}" × ${f2(g.plate_len)}"`, { fill: "#1d4ed8", "font-weight": 600 });
  T(cx1 + 4, bt + d + tp + 36, `${2 * g.nr} – ${g.db_frac}" bolts per flange @ ${f2(g.s)}", g = ${f2(g.g)}"`);
  return svg;
}

export default simpleModule({
  id: "momentbfp", title: "Moment connection", icon: "moment", group: "Connections", endpoint: "/api/connections/moment-bfp",
  sub: "Bolted flange-plate moment connection to a column flange, with column panel zone and J10 checks",
  defaults: () => ({ name: "MC-1", beam: "W18x50", column: "W14x90", Mu: 200, plate_t: 0.75, plate_b: 8, plate_grade: "A572 Gr. 50",
    db: 0.875, bolt: "A325", threads: "N", rows: 4, s: 3, g: 4, Le: 1.5, gap: 2, weld: "CJP", w: 0.5, FEXX: 70,
    two_sided: false, Pu_col: 0, Vu_col: 0 }),
  inputs(s, ctx) {
    const on = () => ctx.changed(false);
    return [
      card("Members & moment", fields(s, [
        { key: "name", label: "Mark", type: "text" }, { key: "Mu", label: "Factored moment Mu", type: "num", unit: "kip-ft" },
        { key: "beam", label: "Beam", type: "shape", families: ["W"] }, { key: "column", label: "Column", type: "shape", families: ["W", "HP"] },
      ], on), { hint: "Shear goes through a separate web connection" }),
      card("Flange plates", fields(s, [
        { key: "plate_t", label: "Thickness", type: "select", options: THK, numeric: true },
        { key: "plate_b", label: "Width", type: "num", unit: "in" },
        { key: "plate_grade", label: "Grade", type: "select", options: ["A572 Gr. 50", "A36"] },
        { key: "gap", label: "Column face to 1st row", type: "num", unit: "in" },
        { key: "weld", label: "Weld to column", type: "select", options: [["CJP", "CJP groove"], ["fillet", "Fillets both sides"]] },
        { key: "w", label: "Fillet size", type: "select", options: [0.3125, 0.375, 0.4375, 0.5, 0.5625, 0.625, 0.75].map(t => [t, frac(t) + "\""]), numeric: true, show: st => st.weld === "fillet" },
      ], (k) => k === "weld" ? ctx.changed(true) : on(), 3)),
      card("Bolts", fields(s, [
        { key: "db", label: "Diameter", type: "select", options: DIAS, numeric: true },
        { key: "bolt", label: "Grade", type: "select", options: [["A325", "Group A"], ["A490", "Group B"]] },
        { key: "threads", label: "Threads", type: "select", options: [["N", "Included (N)"], ["X", "Excluded (X)"]] },
        { key: "rows", label: "Rows (2 bolts each)", type: "num" }, { key: "s", label: "Row spacing", type: "num", unit: "in" },
        { key: "g", label: "Gage", type: "num", unit: "in" }, { key: "Le", label: "End edge distance", type: "num", unit: "in" },
      ], on, 3)),
      card("Column", fields(s, [
        { key: "two_sided", label: "Beams on both flanges", type: "check" },
        { key: "Pu_col", label: "Column axial Pu", type: "num", unit: "kip" },
        { key: "Vu_col", label: "Column story shear", type: "num", unit: "kip" },
      ], on, 3)),
    ];
  },
  results(r, s) {
    return [
      banner(r.ok, `${s.name}: ${r.beam.name} to ${r.column.name}, PL ${r.geometry.tp_frac}" × ${f2(r.geometry.bp)}"`,
        `Mu = ${f1(s.Mu)} kip-ft · Puf = ${f1(r.Puf)} kip · ${r.col_reinforcement ? "column needs stiffeners/doubler" : "no column reinforcement needed"} · governed by ${r.governing.charAt(0).toLowerCase() + r.governing.slice(1)}`, r.max_dcr),
      card("Elevation", drawing(r)),
      h("div", { class: "cols2" }, card("Demand / capacity", dcrBars(r.checks.filter(c => c.dcr !== null).map(c => [c.name, c.dcr]))), card("Notes", notesList(r.notes))),
      card("Checks", checksTable(r.checks)),
      card("Calculation", stepsView(r.steps)),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Bolted Flange-Plate Moment Connection", ok: r.ok, summary: `${r.beam.name} to ${r.column.name} · Mu = ${f1(s.Mu)} kip-ft`,
      sections: [{ title: "Elevation", node: drawing(r) }, { title: "Checks", node: checksTable(r.checks) }, { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
