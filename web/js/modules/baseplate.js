// Column base plate (AISC Design Guide 1).
import { h, api, f1, f2, frac, icon, toast } from "../core.js";
import { fields, card } from "../form.js";
import { banner, dcrBars, checksTable, stepsView, notesList, stat } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

export function planView(g) {
  const pad = 40;
  const sc = Math.min(360 / Math.max(g.N, g.B), 22);
  const W = Math.max(g.A2_N, g.N) * sc + pad * 2, H = Math.max(g.A2_B, g.B) * sc + pad * 2;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${H}`, style: { maxHeight: "420px" } });
  const cx = W / 2, cy = H / 2;
  // pedestal
  svg.append(h("rect", { x: cx - g.A2_N * sc / 2, y: cy - g.A2_B * sc / 2, width: g.A2_N * sc, height: g.A2_B * sc, fill: "#f1f5f9", stroke: "#94a3b8", "stroke-dasharray": "5 4" }));
  // plate
  svg.append(h("rect", { x: cx - g.N * sc / 2, y: cy - g.B * sc / 2, width: g.N * sc, height: g.B * sc, fill: "#bfdbfe", stroke: "#1d4ed8", "stroke-width": 1.6 }));
  // column
  if (g.family === "HSS") {
    svg.append(h("rect", { x: cx - g.d * sc / 2, y: cy - g.bf * sc / 2, width: g.d * sc, height: g.bf * sc, fill: "none", stroke: "#0f172a", "stroke-width": Math.max(2, g.t * sc) }));
  } else if (g.family === "HSSR" || g.family === "PIPE") {
    svg.append(h("circle", { cx, cy, r: g.d * sc / 2, fill: "none", stroke: "#0f172a", "stroke-width": Math.max(2, g.t * sc) }));
  } else {
    const d = g.d * sc, bf = g.bf * sc, tf = Math.max(2, g.tf * sc), tw = Math.max(2, g.tw * sc);
    svg.append(h("path", { d: `M${cx - d / 2},${cy - bf / 2} h${tf} v${bf} h${-tf} z M${cx + d / 2 - tf},${cy - bf / 2} h${tf} v${bf} h${-tf} z M${cx - d / 2 + tf},${cy - tw / 2} h${d - 2 * tf} v${tw} h${-(d - 2 * tf)} z`, fill: "#0f172a" }));
  }
  // rods (4 at corners, more along N edges)
  const per = Math.max(2, Math.round(g.n_rods / 2));
  for (const side of [-1, 1]) for (let i = 0; i < per; i++) {
    const y = cy - g.B * sc / 2 + g.rod_edge * sc + (per > 1 ? i * (g.B - 2 * g.rod_edge) * sc / (per - 1) : 0);
    const x = cx + side * (g.N / 2 - g.rod_edge) * sc;
    svg.append(h("circle", { cx: x, cy: y, r: Math.max(3, g.rod_dia * sc / 2), fill: "#f97316", stroke: "#9a3412" }));
  }
  svg.append(h("text", { x: cx, y: cy + g.B * sc / 2 + 18, "text-anchor": "middle", "font-size": 12, "font-weight": 700, fill: "#1d4ed8" }, `PL ${g.tp_frac}" × ${f2(g.B)}" × ${f2(g.N)}"`));
  svg.append(h("text", { x: cx, y: cy - g.B * sc / 2 - 8, "text-anchor": "middle", "font-size": 11, fill: "#475569" }, `N = ${f2(g.N)}" (strong axis)`));
  return svg;
}

export default simpleModule({
  id: "baseplate", title: "Base plate", icon: "base", group: "Connections", endpoint: "/api/connections/base-plate",
  sub: "Column base plates on concrete — axial, moment and uplift (AISC Design Guide 1, 3rd Ed.)",
  defaults: () => ({ name: "BP-1", column: "W10x33", Pu: 150, Mu: 0, Vu: 0, Tu: 0, B: 14, N: 14, tp: 0.875, plate_grade: "A36", fc: 4, A2_B: 24, A2_N: 24,
    rod_dia: 0.75, rod_grade: "F1554 Gr. 36", n_rods: 4, rod_edge: 1.5 }),
  inputs(s, ctx) {
    const sizeIt = async () => { try { const r = await api("/api/connections/base-plate/size", s); Object.assign(s, { B: r.B, N: r.N, tp: r.tp }); toast(`Sized: PL ${r.tp_frac}" × ${r.B}" × ${r.N}"`); ctx.changed(true); } catch (e) { toast(e.message); } };
    return [
      card("Column & loads", fields(s, [
        { key: "name", label: "Mark", type: "text" }, { key: "column", label: "Column", type: "shape", families: ["W", "HP", "HSS", "HSSR", "PIPE"] },
        { key: "Pu", label: "Pu (compression +)", type: "num", unit: "kip" }, { key: "Mu", label: "Mu (strong axis)", type: "num", unit: "k-ft" },
        { key: "Vu", label: "Vu", type: "num", unit: "kip" }, { key: "Tu", label: "Uplift Tu", type: "num", unit: "kip" },
      ], () => ctx.changed()), { hint: "factored (LRFD)", right: [h("button", { class: "btn sm primary", onclick: sizeIt }, icon("bolt"), "Size it")] }),
      card("Plate", fields(s, [
        { key: "B", label: "B (across)", type: "num", unit: "in" }, { key: "N", label: "N (along d)", type: "num", unit: "in" },
        { key: "tp", label: "Thickness", type: "select", options: [0.5, 0.625, 0.75, 0.875, 1, 1.125, 1.25, 1.375, 1.5, 1.75, 2, 2.25, 2.5, 2.75, 3].map(t => [t, frac(t) + "\""]), numeric: true },
        { key: "plate_grade", label: "Grade", type: "select", options: ["A36", "A572 Gr. 50"] },
      ], () => ctx.changed())),
      card("Concrete & anchor rods", fields(s, [
        { key: "fc", label: "f'c", type: "num", unit: "ksi" }, { key: "A2_B", label: "Pedestal width", type: "num", unit: "in" }, { key: "A2_N", label: "Pedestal length", type: "num", unit: "in" },
        { key: "rod_dia", label: "Rod diameter", type: "select", options: [0.625, 0.75, 0.875, 1, 1.25, 1.5].map(t => [t, frac(t) + "\""]), numeric: true },
        { key: "rod_grade", label: "Rod grade", type: "select", options: ["F1554 Gr. 36", "F1554 Gr. 55", "F1554 Gr. 105"] },
        { key: "n_rods", label: "Number of rods", type: "num" }, { key: "rod_edge", label: "Rod edge distance", type: "num", unit: "in" },
      ], () => ctx.changed(), 2)),
    ];
  },
  results(r, s) {
    return [
      banner(r.ok, `${s.name}: PL ${r.geometry.tp_frac}" × ${f2(r.geometry.B)}" × ${f2(r.geometry.N)}"`, `${r.column.name} · ${r.mode} · t required ${f2(r.t_required)}"`, r.max_dcr),
      h("div", { class: "cols2" }, card("Plan", planView(r.geometry), { hint: "dashed: pedestal (A2)" }),
        h("div", {}, card("Key results", h("div", { class: "stat-row" }, stat("t required", `${f2(r.t_required)}"`, `provided ${r.geometry.tp_frac}"`), stat("m / n", `${f2(r.geometry.m)} / ${f2(r.geometry.n)}`, "in"), stat("φfp,max", f2(r.fpmax), "ksi"))),
          card("Demand / capacity", dcrBars(r.checks.filter(c => c.dcr !== null).map(c => [c.name, c.dcr]))))),
      card("Checks", checksTable(r.checks)),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Column Base Plate", ok: r.ok, summary: `${r.column.name} · Pu = ${s.Pu} k, Mu = ${s.Mu} k-ft · PL ${r.geometry.tp_frac}" × ${r.geometry.B}" × ${r.geometry.N}"`,
      sections: [{ title: "Plan", node: planView(r.geometry) }, { title: "Checks", node: checksTable(r.checks) }, { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
