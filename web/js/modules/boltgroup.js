// Eccentric bolt group (instantaneous center of rotation).
import { h, f1, f2, f3, frac } from "../core.js";
import { fields, card } from "../form.js";
import { banner, checksTable, kv, stat } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

function drawing(r, s) {
  const pts = r.bolts;
  const xs = pts.map(p => p[0]), ys = pts.map(p => p[1]);
  const ex = Number(s.ex) || 0;
  const ic = r.IC;
  let xmin = Math.min(...xs, ex, ic ? ic[0] : 0) - 3, xmax = Math.max(...xs, ex, ic ? ic[0] : 0) + 3;
  let ymin = Math.min(...ys, ic ? ic[1] : 0) - 3, ymax = Math.max(...ys, ic ? ic[1] : 0) + 3;
  const span = Math.max(xmax - xmin, ymax - ymin);
  const W = 460, H = 380, sc = Math.min(W / (xmax - xmin), H / (ymax - ymin)) * 0.9;
  const cx = W / 2 - (xmin + xmax) / 2 * sc, cy = H / 2 + (ymin + ymax) / 2 * sc;
  const X = x => cx + x * sc, Y = y => cy - y * sc;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${H}`, style: { maxHeight: "380px" } });
  svg.append(h("defs", {}, h("marker", { id: "barr", viewBox: "0 0 10 10", refX: 5, refY: 9, markerWidth: 8, markerHeight: 8, orient: "auto" }, h("path", { d: "M0,0 L10,0 L5,10 z", fill: "#dc2626" }))));
  const g = h("g", { stroke: "#e2e8f0" });
  for (let x = Math.ceil(xmin); x <= xmax; x++) g.append(h("line", { x1: X(x), x2: X(x), y1: 0, y2: H }));
  for (let y = Math.ceil(ymin); y <= ymax; y++) g.append(h("line", { y1: Y(y), y2: Y(y), x1: 0, x2: W }));
  svg.append(g);
  pts.forEach(p => svg.append(h("circle", { cx: X(p[0]), cy: Y(p[1]), r: Math.max(5, s.db * sc / 2), fill: "#0f172a" })));
  svg.append(h("path", { d: `M${X(0) - 6},${Y(0)} h12 M${X(0)},${Y(0) - 6} v12`, stroke: "#1d4ed8", "stroke-width": 2 }));
  svg.append(h("text", { x: X(0) + 8, y: Y(0) - 8, "font-size": 11, fill: "#1d4ed8" }, "c.g."));
  const th = (Number(s.angle) || 0) * Math.PI / 180;
  const L = Math.min(span * 0.35, 6);
  const x2 = ex, y2 = 0;
  svg.append(h("line", { x1: X(x2 - Math.sin(th) * L), y1: Y(y2 + Math.cos(th) * L), x2: X(x2), y2: Y(y2) - 6, stroke: "#dc2626", "stroke-width": 2.6, "marker-end": "url(#barr)" }));
  svg.append(h("text", { x: X(x2) + 8, y: Y(y2 + L * .8), "font-size": 12, "font-weight": 700, fill: "#dc2626" }, `Pu, ex = ${f2(ex)}"`));
  if (ic) {
    svg.append(h("circle", { cx: X(ic[0]), cy: Y(ic[1]), r: 5, fill: "#f97316" }));
    svg.append(h("text", { x: X(ic[0]) + 8, y: Y(ic[1]) + 14, "font-size": 11, fill: "#c2410c", "font-weight": 600 }, "IC"));
  }
  return svg;
}

export default simpleModule({
  id: "boltgroup", title: "Bolt group", icon: "bolts", group: "Connections", endpoint: "/api/connections/bolt-group",
  sub: "Eccentrically loaded bolt groups — instantaneous center of rotation and elastic methods (AISC Manual Part 7)",
  defaults: () => ({ nrows: 4, ncols: 2, s: 3, g: 3, db: 0.75, grade: "A325", threads: "N", ex: 8, angle: 0, Pu: 40, method: "IC", planes: 1, t_ply: 0.375, Fu_ply: 58 }),
  inputs(s, ctx) {
    return [card("Bolt pattern", fields(s, [
      { key: "nrows", label: "Rows (vertical)", type: "num" }, { key: "ncols", label: "Columns", type: "num" },
      { key: "s", label: "Row spacing s", type: "num", unit: "in" }, { key: "g", label: "Gage g", type: "num", unit: "in" },
      { key: "db", label: "Diameter", type: "select", options: [[0.625, "5/8\""], [0.75, "3/4\""], [0.875, "7/8\""], [1, "1\""], [1.125, "1-1/8\""]], numeric: true },
      { key: "grade", label: "Grade", type: "select", options: [["A325", "Group A"], ["A490", "Group B"], ["A307", "A307"]] },
      { key: "threads", label: "Threads", type: "select", options: [["N", "Included"], ["X", "Excluded"]] },
      { key: "planes", label: "Shear planes", type: "select", options: [[1, "Single"], [2, "Double"]], numeric: true },
    ], () => ctx.changed())),
    card("Load", fields(s, [
      { key: "Pu", label: "Pu", type: "num", unit: "kip" }, { key: "ex", label: "Eccentricity ex", type: "num", unit: "in" },
      { key: "angle", label: "Angle from vertical", type: "num", unit: "°" },
      { key: "method", label: "Method", type: "select", options: [["IC", "Instantaneous center"], ["elastic", "Elastic"]] },
    ], () => ctx.changed())),
    card("Connected ply (bearing)", fields(s, [{ key: "t_ply", label: "Thinnest ply t", type: "num", unit: "in" }, { key: "Fu_ply", label: "Fu", type: "num", unit: "ksi" }, { key: "le", label: "End edge distance", type: "num", unit: "in", placeholder: "none", help: "Distance from the end bolts to the ply edge in the direction of load (tearout)" }], () => ctx.changed()), { hint: "optional" })];
  },
  results(r, s) {
    return [
      banner(r.ok, `${r.n} bolts — C = ${f2(r.C)}`, `φRn = C × φrn = ${f2(r.C)} × ${f2(r.phi_rn)} = ${f1(r.phiRn)} kip`, r.max_dcr),
      h("div", { class: "cols2" }, card("Bolt group", drawing(r, s), { hint: "orange: instantaneous center" }),
        h("div", {}, card("Results", h("div", { class: "stat-row" }, stat("C (IC)", f3(r.C)), stat("C (elastic)", f3(r.C_elastic)), stat("φrn/bolt", f2(r.phi_rn), "kip"), stat("φRn", f1(r.phiRn), "kip"))),
          card("Per bolt", kv([["Shear φrn", `${f2(r.phi_rn_shear)} kip`], ["Bearing/tearout φrn", r.phi_rn_bearing ? `${f2(r.phi_rn_bearing)} kip` : "not checked"], ["Bolt", `${frac(s.db)}" ${s.grade === "A490" ? "Group B" : s.grade === "A307" ? "A307" : "Group A"}-${s.threads}`]])),
          card("Checks", checksTable(r.checks)))),
    ];
  },
  print(r, s) {
    printReport({ title: `${r.n}-bolt group`, kind: "Eccentric Bolt Group", ok: r.ok, summary: `${s.nrows} rows × ${s.ncols} cols, ex = ${s.ex}", C = ${f2(r.C)}`,
      sections: [{ title: "Bolt group", node: drawing(r, s) }, { title: "Checks", node: checksTable(r.checks) }] });
  },
});
