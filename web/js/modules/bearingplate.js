// Beam bearing plate (AISC Manual Part 14).
import { h, f1, f2, frac } from "../core.js";
import { fields, card } from "../form.js";
import { banner, dcrBars, checksTable, stepsView, notesList } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

function sketch(g) {
  const sc = 18, W = 420, H = 260;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${H}`, style: { maxHeight: "260px" } });
  const cx = W / 2, base = 200;
  svg.append(h("rect", { x: 20, y: base, width: W - 40, height: 40, fill: "#e5e7eb", stroke: "#94a3b8" }));
  svg.append(h("text", { x: 30, y: base + 26, "font-size": 11, fill: "#475569" }, "concrete / masonry"));
  const bw = g.B * sc, tp = Math.max(4, g.tp * sc);
  svg.append(h("rect", { x: cx - bw / 2, y: base - tp, width: bw, height: tp, fill: "#93c5fd", stroke: "#1d4ed8" }));
  const bf = g.bf * sc, tf = Math.max(3, g.tf * sc), d = Math.min(g.d * sc, 150), tw = Math.max(3, g.tw * sc);
  const y0 = base - tp - d;
  svg.append(h("path", { d: `M${cx - bf / 2},${y0} h${bf} v${tf} h${-(bf - tw) / 2} v${d - 2 * tf} h${(bf - tw) / 2} v${tf} h${-bf} v${-tf} h${(bf - tw) / 2} v${-(d - 2 * tf)} h${-(bf - tw) / 2} z`, fill: "#cbd5e1", stroke: "#334155" }));
  svg.append(h("text", { x: cx, y: base - tp - 8 - d / 2, "text-anchor": "middle", "font-size": 12, "font-weight": 700 }, ""));
  svg.append(h("text", { x: cx, y: base + 58 - 40 + 40, "text-anchor": "middle", "font-size": 12, "font-weight": 700, fill: "#1d4ed8" }, ""));
  svg.append(h("text", { x: cx + bw / 2 + 6, y: base - 2, "font-size": 11, fill: "#1d4ed8", "font-weight": 600 }, `PL ${g.tp_frac}" × ${f2(g.B)}" (N = ${f2(g.N)}")`));
  return svg;
}

export default simpleModule({
  id: "bearingplate", title: "Bearing plate", icon: "bearing", group: "Connections", endpoint: "/api/connections/bearing-plate",
  sub: "Beam end bearing on concrete or masonry with web yielding and crippling (Manual Part 14, J10)",
  defaults: () => ({ name: "BRG-1", beam: "W18x50", Ru: 60, N: 6, B: 10, tp: 1.125, plate_grade: "A36", fc: 3, A2_ratio: 1, support: "concrete", at_end: true }),
  inputs(s, ctx) {
    return [card("Beam & reaction", fields(s, [
      { key: "name", label: "Mark", type: "text" }, { key: "beam", label: "Beam", type: "shape", families: ["W", "M", "S", "HP", "C", "MC"] },
      { key: "Ru", label: "Factored reaction Ru", type: "num", unit: "kip" }, { key: "at_end", label: "Reaction at member end", type: "check" },
    ], () => ctx.changed())),
    card("Plate & support", fields(s, [
      { key: "N", label: "N (bearing length)", type: "num", unit: "in" }, { key: "B", label: "B (width)", type: "num", unit: "in" },
      { key: "tp", label: "Thickness", type: "select", options: [0.5, 0.625, 0.75, 0.875, 1, 1.25, 1.5, 1.75, 2].map(t => [t, frac(t) + "\""]), numeric: true },
      { key: "plate_grade", label: "Grade", type: "select", options: ["A36", "A572 Gr. 50"] },
      { key: "support", label: "Support", type: "select", options: ["concrete", "masonry"] }, { key: "fc", label: "f'c / f'm", type: "num", unit: "ksi" },
      { key: "A2_ratio", label: "√(A2/A1) (1 to 2)", type: "num" },
    ], () => ctx.changed()))];
  },
  results(r, s) {
    return [
      banner(r.ok, `${s.name}: PL ${r.geometry.tp_frac}" × ${f2(r.geometry.B)}" × ${f2(r.geometry.N)}"`, `${r.beam.name} · Ru = ${f1(s.Ru)} kip · t required ${f2(r.t_required)}"`, r.max_dcr),
      h("div", { class: "cols2" }, card("Section at bearing", sketch(r.geometry)), card("Demand / capacity", dcrBars(r.checks.filter(c => c.dcr !== null).map(c => [c.name, c.dcr])))),
      card("Checks", checksTable(r.checks)),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Beam Bearing Plate", ok: r.ok, summary: `${r.beam.name} · Ru = ${s.Ru} k`,
      sections: [{ title: "Section", node: sketch(r.geometry) }, { title: "Checks", node: checksTable(r.checks) }, { title: "Calculation", node: stepsView(r.steps) }] });
  },
});
