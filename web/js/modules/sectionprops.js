// Built-up section properties from rolled shapes, plates and rounds.
import { h, f1, f2, f3, fmt } from "../core.js";
import { fields, card, rowTable } from "../form.js";
import { banner, notesList, stat, kv } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

const COLORS = ["#2563eb", "#0d9488", "#b45309", "#7c3aed", "#dc2626", "#0891b2", "#4d7c0f", "#be185d"];

function table(heads, rows) {
  return h("div", { class: "scroll-x" }, h("table", { class: "data" },
    h("thead", {}, h("tr", {}, heads.map((t, i) => h("th", { class: i ? "num" : "" }, t)))),
    h("tbody", {}, rows.map(r => h("tr", {}, r.map((c, i) => h("td", { class: i ? "num" : "" }, c)))))));
}

function sketch(r) {
  const e = r.extents, W = 520, pad = 46;
  const w = e.xmax - e.xmin, ht = e.ymax - e.ymin;
  const sc = Math.min((W - 2 * pad) / w, 340 / ht), Ht = ht * sc + 2 * pad;
  const X = x => pad + (x - e.xmin) * sc + ((W - 2 * pad) - w * sc) / 2, Y = y => Ht - pad - (y - e.ymin) * sc;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${Ht}`, style: { maxHeight: "440px", width: "100%" } });
  r.components.forEach((c, i) => {
    const d = c.polys.map(p => "M" + p.pts.map(q => `${X(q[0]).toFixed(1)},${Y(q[1]).toFixed(1)}`).join("L") + "Z").join(" ");
    svg.append(h("path", { d, fill: COLORS[i % COLORS.length], "fill-opacity": 0.22, stroke: COLORS[i % COLORS.length], "stroke-width": 1.4, "fill-rule": "evenodd" }));
  });
  const cx = X(r.xbar), cy = Y(r.ybar);
  svg.append(h("line", { x1: pad / 2, x2: W - pad / 2, y1: cy, y2: cy, stroke: "#0f172a", "stroke-width": 1, "stroke-dasharray": "8 4 2 4" }));
  svg.append(h("line", { x1: cx, x2: cx, y1: pad / 2, y2: Ht - pad / 2, stroke: "#0f172a", "stroke-width": 1, "stroke-dasharray": "8 4 2 4" }));
  svg.append(h("text", { x: W - pad / 2, y: cy - 5, "text-anchor": "end", "font-size": 12, fill: "#0f172a", "font-weight": 600 }, "X"));
  svg.append(h("text", { x: cx + 6, y: pad / 2 + 10, "font-size": 12, fill: "#0f172a", "font-weight": 600 }, "Y"));
  if (Math.abs(r.theta_p) > 0.5 && Math.abs(Math.abs(r.theta_p) - 90) > 0.5) {
    const a = r.theta_p * Math.PI / 180, L = Math.max(w, ht) * sc * 0.55;
    svg.append(h("line", { x1: cx - L * Math.cos(a), y1: cy + L * Math.sin(a), x2: cx + L * Math.cos(a), y2: cy - L * Math.sin(a), stroke: "#dc2626", "stroke-width": 1.2, "stroke-dasharray": "4 3" }));
    svg.append(h("text", { x: cx + L * Math.cos(a) + 4, y: cy - L * Math.sin(a), "font-size": 11, fill: "#dc2626" }, "1 (major)"));
  }
  svg.append(h("circle", { cx, cy, r: 4, fill: "#0f172a" }));
  svg.append(h("text", { x: cx + 8, y: cy + 16, "font-size": 11, fill: "#0f172a" }, `(${f2(r.xbar)}, ${f2(r.ybar)})`));
  return svg;
}

const partsTable = r => table(["Part", "A (in²)", "x (in)", "y (in)", "dx (in)", "dy (in)", "Ix own (in⁴)", "Iy own (in⁴)", "Ix about centroid (in⁴)", "Iy about centroid (in⁴)"],
  r.components.map((c, i) => [h("span", {}, h("span", { style: { display: "inline-block", width: "10px", height: "10px", background: COLORS[i % COLORS.length], borderRadius: "2px", marginRight: "6px" } }), c.name),
    f2(c.A), f2(c.x), f2(c.y), f2(c.dx), f2(c.dy), f1(c.Ix), f1(c.Iy), f1(c.Ix_total), f1(c.Iy_total)]));
const propList = r => kv([["Area A", `${f2(r.A)} in²`], ["Weight (steel)", `${f1(r.weight)} plf`], ["Centroid x̄, ȳ", `${f3(r.xbar)}, ${f3(r.ybar)} in`],
  ["Ix / Iy", `${fmt(r.Ix, 1)} / ${fmt(r.Iy, 1)} in⁴`], ["Ixy", `${fmt(r.Ixy, 1)} in⁴`], ["rx / ry", `${f2(r.rx)} / ${f2(r.ry)} in`],
  ["Sx top / bottom", `${f1(r.Sx_top)} / ${f1(r.Sx_bot)} in³`], ["Sy right / left", `${f1(r.Sy_right)} / ${f1(r.Sy_left)} in³`],
  ["Zx / Zy", `${f1(r.Zx)} / ${f1(r.Zy)} in³`], ["Extreme fibres top / bottom", `${f2(r.c_top)} / ${f2(r.c_bot)} in`], ["Extreme fibres right / left", `${f2(r.c_right)} / ${f2(r.c_left)} in`],
  ["Principal I1 / I2", `${fmt(r.I1, 1)} / ${fmt(r.I2, 1)} in⁴`], ["Major principal axis from X", `${f1(r.theta_p)}°`], ["Minimum radius of gyration", `${f2(r.r_min)} in`], ["Polar Ix + Iy", `${fmt(r.Ip, 1)} in⁴`]]);

export const sectionProps = simpleModule({
  id: "sectionprops", title: "Section properties", icon: "section", group: "Analysis", endpoint: "/api/section-properties",
  sub: "Built-up sections from rolled shapes, plates and rounds: centroid, moments of inertia, elastic and plastic moduli, principal axes",
  defaults: () => ({ name: "Cover-plated beam", components: [
    { type: "shape", shape: "W12x26", b: "", h: "", x: 0, y: 0, angle: 0, n: 1 },
    { type: "plate", shape: "", b: 8, h: 0.5, x: 0, y: 6.35, angle: 0, n: 1 },
    { type: "shape", shape: "C10x20", b: "", h: "", x: 0, y: -6.2, angle: 90, n: 1 }] }),
  payload: s => ({ ...s, components: s.components.map(c => ({ ...c, D: c.b, t: c.h })) }),
  inputs(s, ctx) {
    const on = () => ctx.changed(false);
    return [card("Section", [fields(s, [{ key: "name", label: "Mark", type: "text", cls: "full" }], on),
      h("div", { class: "scroll-x wide-rows" }, rowTable(s.components, [
        { key: "type", label: "Type", type: "select", options: [["shape", "Rolled shape"], ["plate", "Plate"], ["round", "Round / tube"]] },
        { key: "shape", label: "Shape", type: "text", placeholder: "W12x26" },
        { key: "b", label: "Width or D (in)", type: "num" }, { key: "h", label: "Height or wall t (in)", type: "num" },
        { key: "x", label: "x (in)", type: "num" }, { key: "y", label: "y (in)", type: "num" }, { key: "angle", label: "Rotate (°)", type: "num" },
        { key: "n", label: "n", type: "num", width: "48px" },
      ], on, { addLabel: "Part", newRow: () => ({ type: "plate", shape: "", b: 6, h: 0.5, x: 0, y: 0, angle: 0, n: 1 }) }))],
    { hint: "x, y locate each part's own centroid; rotation is counter-clockwise; n is the modular ratio (1 for steel)" })];
  },
  results(r, s) {
    return [
      banner(true, `${s.name}: Ix = ${fmt(r.Ix, 1)} in⁴`, `A = ${f2(r.A)} in² · ${f1(r.weight)} plf · centroid (${f2(r.xbar)}, ${f2(r.ybar)}) in`, 0, "Iy (in⁴)", { badge: "Section", value: fmt(r.Iy, 0) }),
      card("Key results", h("div", { class: "stat-row", style: { gridTemplateColumns: "repeat(4, 1fr)" } },
        stat("Sx min", f1(Math.min(r.Sx_top, r.Sx_bot)), "in³"), stat("Zx", f1(r.Zx), "in³"), stat("rx / ry", `${f2(r.rx)} / ${f2(r.ry)}`, "in"), stat("r min", f2(r.r_min), `in · axis at ${f1(r.theta_p + 90)}°`))),
      h("div", { class: "cols2" }, card("Section", sketch(r), { hint: "centroidal axes dash-dot" }), card("Properties", propList(r))),
      card("Parts", partsTable(r)), card("Notes", notesList(r.notes)),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Section Properties", ok: true, code: "Parallel-axis theorem", summary: `A = ${f2(r.A)} in² · Ix = ${fmt(r.Ix, 1)} in⁴ · Iy = ${fmt(r.Iy, 1)} in⁴`,
      foot: "Generated by Steel Designer. The engineer of record is responsible for verifying inputs, assumptions and results.",
      sections: [{ title: "Section", node: sketch(r) }, { title: "Properties", node: propList(r) }, { title: "Parts", node: partsTable(r) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
