// Eccentric weld group (instantaneous center of rotation).
import { h, f1, f2, f3, frac } from "../core.js";
import { fields, card } from "../form.js";
import { banner, checksTable, stat } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

function drawing(r, s) {
  const lines = r.lines;
  const c = r.info.centroid;
  const xs = lines.flatMap(l => [l[0][0], l[1][0]]).concat([Number(s.ex) + c[0]]), ys = lines.flatMap(l => [l[0][1], l[1][1]]);
  const xmin = Math.min(...xs) - 2, xmax = Math.max(...xs) + 2, ymin = Math.min(...ys) - 2, ymax = Math.max(...ys) + 2;
  const W = 460, H = 360, sc = Math.min(W / (xmax - xmin), H / (ymax - ymin)) * 0.88;
  const ox = W / 2 - (xmin + xmax) / 2 * sc, oy = H / 2 + (ymin + ymax) / 2 * sc;
  const X = x => ox + x * sc, Y = y => oy - y * sc;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${H}`, style: { maxHeight: "360px" } });
  svg.append(h("defs", {}, h("marker", { id: "warr", viewBox: "0 0 10 10", refX: 5, refY: 9, markerWidth: 8, markerHeight: 8, orient: "auto" }, h("path", { d: "M0,0 L10,0 L5,10 z", fill: "#dc2626" }))));
  lines.forEach(l => svg.append(h("line", { x1: X(l[0][0]), y1: Y(l[0][1]), x2: X(l[1][0]), y2: Y(l[1][1]), stroke: "#f97316", "stroke-width": 7, "stroke-linecap": "round" })));
  svg.append(h("path", { d: `M${X(c[0]) - 6},${Y(c[1])} h12 M${X(c[0])},${Y(c[1]) - 6} v12`, stroke: "#1d4ed8", "stroke-width": 2 }));
  svg.append(h("text", { x: X(c[0]) + 8, y: Y(c[1]) - 8, "font-size": 11, fill: "#1d4ed8" }, "c.g."));
  const px = c[0] + Number(s.ex);
  svg.append(h("line", { x1: X(px), y1: 12, x2: X(px), y2: Y(c[1]) - 6, stroke: "#dc2626", "stroke-width": 2.6, "marker-end": "url(#warr)" }));
  svg.append(h("text", { x: X(px) + 8, y: 26, "font-size": 12, "font-weight": 700, fill: "#dc2626" }, `Pu, ex = ${f2(s.ex)}"`));
  if (r.info.IC) {
    const ic = r.info.IC;
    svg.append(h("circle", { cx: X(ic[0]), cy: Y(ic[1]), r: 5, fill: "#0f172a" }), h("text", { x: X(ic[0]) + 8, y: Y(ic[1]) + 14, "font-size": 11, "font-weight": 600 }, "IC"));
  }
  return svg;
}

export default simpleModule({
  id: "weldgroup", title: "Weld group", icon: "weld", group: "Connections", endpoint: "/api/connections/weld-group",
  sub: "Eccentrically loaded fillet weld groups with directional strength (AISC Manual Part 8)",
  defaults: () => ({ pattern: "C", b: 4, d: 10, w: 0.25, FEXX: 70, ex: 6, angle: 0, Pu: 45, method: "IC", t_base: 0.375, Fy_base: 36, Fu_base: 58 }),
  inputs(s, ctx) {
    return [card("Weld pattern", fields(s, [
      { key: "pattern", label: "Pattern", type: "select", options: [["line", "Single vertical line"], ["two_vertical", "Two vertical lines ||"], ["two_horizontal", "Two horizontal lines ="], ["C", "C-shape ⊐"], ["L", "L-shape"], ["box", "Box ▢"]], cls: "full" },
      { key: "d", label: "Vertical length d", type: "num", unit: "in" }, { key: "b", label: "Horizontal length b", type: "num", unit: "in" },
      { key: "w", label: "Fillet size", type: "select", options: [0.1875, 0.25, 0.3125, 0.375, 0.5, 0.625].map(t => [t, frac(t) + "\""]), numeric: true },
      { key: "FEXX", label: "FEXX", type: "num", unit: "ksi" },
    ], () => ctx.changed())),
    card("Load", fields(s, [
      { key: "Pu", label: "Pu", type: "num", unit: "kip" }, { key: "ex", label: "ex from c.g.", type: "num", unit: "in" },
      { key: "angle", label: "Angle from vertical", type: "num", unit: "°" }, { key: "method", label: "Method", type: "select", options: [["IC", "Instantaneous center"], ["elastic", "Elastic"]] },
    ], () => ctx.changed())),
    card("Base metal", fields(s, [{ key: "t_base", label: "Thickness", type: "num", unit: "in" }, { key: "Fy_base", label: "Fy", type: "num", unit: "ksi" }, { key: "Fu_base", label: "Fu", type: "num", unit: "ksi" }], () => ctx.changed()), { hint: "optional" })];
  },
  results(r, s) {
    return [
      banner(r.ok, `${frac(s.w)}" E${s.FEXX} fillet — φRn = ${f1(r.phiRn)} kip`, `${r.info.method === "IC" ? "Instantaneous center" : "Elastic"} method · total weld ${f1(r.info.Ltot)} in`, r.max_dcr),
      h("div", { class: "cols2" }, card("Weld group", drawing(r, s)),
        h("div", {}, card("Results", h("div", { class: "stat-row" }, stat("φRn", f1(r.phiRn), "kip"), stat("φRn elastic", f1(r.phiRn_elastic), "kip"), stat("C", f3(r.C), "Manual Table 8 basis"))),
          card("Checks", checksTable(r.checks)))),
    ];
  },
  print(r, s) {
    printReport({ title: `${s.pattern} weld group`, kind: "Eccentric Weld Group", ok: r.ok, summary: `${frac(s.w)}" fillet, ex = ${s.ex}", φRn = ${f1(r.phiRn)} kip`,
      sections: [{ title: "Weld group", node: drawing(r, s) }, { title: "Checks", node: checksTable(r.checks) }] });
  },
});
