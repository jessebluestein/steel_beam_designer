// Torsion of I-shaped steel beams with warping (AISC Design Guide 9).
import { h, f1, f2, f3, fmt } from "../core.js";
import { fields, card, rowTable } from "../form.js";
import { banner, checksTable, stepsView, notesList, stat, lineChart } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

const ENDS = [["pinned", "Pinned (twist held, free to warp)"], ["fixed", "Fixed (twist and warping held)"], ["free", "Free"]];
const charts = r => { const d = r.diagrams; return h("div", {},
  h("div", { class: "ref" }, "Rotation under factored loads (degrees)"), lineChart([{ x: d.x, y: d.theta, color: "#ea580c", fill: true, label: "θ" }], { xLabel: "ft", xUnit: "ft", height: 150 }),
  h("div", { class: "ref", style: { marginTop: "8px" } }, "Normal stress at the flange tip (ksi)"),
  lineChart([{ x: d.x, y: d.sig, color: "#dc2626", label: "total" }, { x: d.x, y: d.sig_w, color: "#7c3aed", fill: true, label: "warping" }, { x: d.x, y: d.sig_b, color: "#2563eb", dash: "5 4", label: "bending" }], { xLabel: "ft", xUnit: "ft", height: 180 }),
  h("div", { class: "ref", style: { marginTop: "8px" } }, "Shear stress (ksi)"),
  lineChart([{ x: d.x, y: d.tau_f, color: "#0891b2", fill: true, label: "flange" }, { x: d.x, y: d.tau_web, color: "#0d9488", label: "web" }], { xLabel: "ft", xUnit: "ft", height: 160 })); };

export const steelTorsion = simpleModule({
  id: "torsion", title: "Beam torsion", icon: "twist", group: "Members", endpoint: "/api/torsion",
  sub: "AISC Design Guide 9: W-shape beams with eccentric loads. Warping and pure torsion stresses combined with bending, and the angle of twist",
  defaults: () => ({ name: "TB-1", shape: "W12x58", Fy: 50, length: 16, end_left: "pinned", end_right: "pinned", load_factor: 1.5, rotation_limit: 1.5,
    point_loads: [{ x: 8, P: 8, e: 4, T: 0 }], dist_loads: [{ w: 0.6, e: 3, x1: "", x2: "" }] }),
  inputs(s, ctx) {
    const on = () => ctx.changed(false);
    return [card("Beam", fields(s, [
      { key: "name", label: "Mark", type: "text" }, { key: "shape", label: "Shape", type: "shape", families: ["W", "S", "M", "HP"] },
      { key: "Fy", label: "Fy", type: "num", unit: "ksi" }, { key: "length", label: "Span", type: "num", unit: "ft" },
      { key: "end_left", label: "Torsional restraint, left", type: "select", options: ENDS, cls: "full" },
      { key: "end_right", label: "Torsional restraint, right", type: "select", options: ENDS, cls: "full" },
      { key: "load_factor", label: "Average load factor", type: "num" }, { key: "rotation_limit", label: "Service rotation limit", type: "num", unit: "°" },
    ], on), { hint: "simply supported for bending" }),
    card("Point loads (factored)", rowTable(s.point_loads, [{ key: "P", label: "Pu (kip)", type: "num" }, { key: "e", label: "Eccentricity (in)", type: "num" }, { key: "T", label: "Torque (k-ft)", type: "num" }, { key: "x", label: "x (ft)", type: "num" }], on,
      { addLabel: "Load", newRow: () => ({ x: s.length / 2, P: 5, e: 3, T: 0 }) }), { hint: "eccentricity from the web centreline" }),
    card("Distributed loads (factored)", rowTable(s.dist_loads, [{ key: "w", label: "wu (klf)", type: "num" }, { key: "e", label: "Eccentricity (in)", type: "num" },
      { key: "x1", label: "From (ft)", type: "num", placeholder: "0" }, { key: "x2", label: "To (ft)", type: "num", placeholder: "end" }], on, { addLabel: "Load", newRow: () => ({ w: 0.5, e: 3, x1: "", x2: "" }) }))];
  },
  results(r, s) {
    return [banner(r.ok, `${r.shape} · ${s.name}`, `${r.governing} governs · total torque ${f1(r.T_total)} k-ft · L/a = ${f2(r.L_over_a)}`, r.dcr),
      card("Key results", h("div", { class: "stat-row", style: { gridTemplateColumns: "repeat(4, 1fr)" } },
        stat("Normal stress", f1(r.sigma.total), `ksi · bending ${f1(r.sigma.bending)} + warping ${f1(r.sigma.warping)}`), stat("Service rotation", f2(r.rotation_deg), "degrees"),
        stat("Mu / Vu", `${f1(r.M_max)} / ${f1(r.V_max)}`, "k-ft / kip"), stat("a = √(ECw/GJ)", f1(r.a), "in"))),
      card("Checks", checksTable(r.checks)), card("Diagrams", charts(r)),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes)))];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Steel Beam Torsion", ok: r.ok, code: "AISC 360-22 H3.3 · Design Guide 9", summary: `${r.shape} · max DCR ${f2(r.dcr)} (${r.governing}) · rotation ${f2(r.rotation_deg)}°`,
      sections: [{ title: "Checks", node: checksTable(r.checks) }, { title: "Diagrams", node: charts(r) }, { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
