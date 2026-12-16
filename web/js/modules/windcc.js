// Wind on components and cladding, ASCE 7-22 Chapter 30 Part 1 (low-rise buildings, h ≤ 60 ft).
import { h, f1, f2, f3, fmt } from "../core.js";
import { fields, card, rowTable } from "../form.js";
import { banner, stepsView, notesList, stat, kv } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

const ZONES = [["1'", "Roof 1' (interior, θ ≤ 7°)"], ["1", "Roof 1 (field)"], ["2", "Roof 2 (edge)"], ["3", "Roof 3 (corner)"], ["4", "Wall 4"], ["5", "Wall 5 (corner)"]];
const COL = { "1'": "#f1f5f9", 1: "#dbeafe", 2: "#93c5fd", 3: "#3b82f6", 4: "#fde68a", 5: "#f59e0b" };

function table(heads, rows) {
  return h("div", { class: "scroll-x" }, h("table", { class: "data" },
    h("thead", {}, h("tr", {}, heads.map((t, i) => h("th", { class: i ? "num" : "" }, t)))),
    h("tbody", {}, rows.map(r => h("tr", {}, r.map((c, i) => h("td", { class: i ? "num" : "" }, c)))))));
}
const sg = v => (v > 0 ? "+" : "") + f1(v);

// Roof plan to scale with C&C zones, and wall zones shown as a band around the perimeter.
function zonePlan(r) {
  const Wv = 520, pad = 56, band = 12;
  const long = Math.max(r.B, r.L), short = Math.min(r.B, r.L);
  const sc = Math.min((Wv - 2 * pad) / long, 300 / short), w = long * sc, d = short * sc, Ht = d + 2 * pad + 18;
  const x0 = (Wv - w) / 2, y0 = pad;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${Wv} ${Ht}`, style: { maxHeight: "420px" } });
  const R = (x, y, ww, hh, z, extra = {}) => { if (ww > 0.5 && hh > 0.5) svg.append(h("rect", { x, y, width: ww, height: hh, fill: COL[z], stroke: "#64748b", "stroke-width": 0.6, ...extra })); };
  const T = (x, y, s, o = {}) => svg.append(h("text", { x, y, "font-size": 11, "text-anchor": "middle", fill: "#1e293b", ...o }, s));
  if (r.figure === "2A") {
    const e = Math.min(r.edge_06h * sc, d / 2, w / 2), e2 = Math.min(2 * r.edge_06h * sc, d / 2, w / 2), c = Math.min(r.corner_02h * sc, e);
    R(x0, y0, w, d, 2); R(x0 + e, y0 + e, w - 2 * e, d - 2 * e, 1); R(x0 + e2, y0 + e2, w - 2 * e2, d - 2 * e2, "1'");
    for (const [cx, cy, sx, sy] of [[x0, y0, 1, 1], [x0 + w, y0, -1, 1], [x0, y0 + d, 1, -1], [x0 + w, y0 + d, -1, -1]]) {
      // L-shaped corner: legs 0.6h long, 0.2h wide
      R(Math.min(cx, cx + sx * e), Math.min(cy, cy + sy * c), e, c, 3); R(Math.min(cx, cx + sx * c), Math.min(cy, cy + sy * e), c, e, 3);
    }
    if (w - 2 * e2 > 30 && d - 2 * e2 > 14) T(x0 + w / 2, y0 + d / 2 + 4, "1'");
    if (e2 - e > 10) T(x0 + w / 2, y0 + (e + e2) / 2 + 4, "1");
    if (e > 10) T(x0 + w / 2, y0 + e / 2 + 4, "2");
    T(x0 + w / 2, y0 + d + band + 30, `0.6h = ${f1(r.edge_06h)} ft edge zone · 0.2h = ${f1(r.corner_02h)} ft corner leg width · zone 1 to 1.2h`, { fill: "#475569" });
  } else {
    // ridge along the long dimension; strips of width a at eaves, rakes and each side of the ridge (schematic)
    const a = Math.min(r.a * sc, d / 4, w / 2);
    R(x0, y0, w, d, 1);
    R(x0, y0, w, a, 2); R(x0, y0 + d - a, w, a, 2); R(x0, y0, a, d, 2); R(x0 + w - a, y0, a, d, 2); R(x0, y0 + d / 2 - a, w, 2 * a, 2);
    for (const cx of [x0, x0 + w - a]) { R(cx, y0, a, a, 3); R(cx, y0 + d - a, a, a, 3); R(cx, y0 + d / 2 - a, a, 2 * a, 3); }
    svg.append(h("line", { x1: x0, y1: y0 + d / 2, x2: x0 + w, y2: y0 + d / 2, stroke: "#1e293b", "stroke-width": 1.4, "stroke-dasharray": "7 4" }));
    if (d / 4 - a > 6) T(x0 + w / 2, y0 + (a + d / 2 - a) / 2 + 4, "1");
    if (a > 10) { T(x0 + w / 2, y0 + a / 2 + 4, "2"); T(x0 + a / 2, y0 + a / 2 + 4, "3", { fill: "#fff" }); }
    T(x0 + w / 2, y0 + d + band + 30, `a = ${f1(r.a)} ft · ridge dashed · schematic zone layout, see ${r.figure_label.split(",")[0]}`, { fill: "#475569" });
  }
  // wall zones: band outside the roof outline, zone 5 within a of each corner
  const aw = Math.min(r.a * sc, w / 2, d / 2);
  R(x0, y0 - band, w, band - 2, 4); R(x0, y0 + d + 2, w, band - 2, 4); R(x0 - band, y0, band - 2, d, 4); R(x0 + w + 2, y0, band - 2, d, 4);
  for (const x of [x0, x0 + w - aw]) { R(x, y0 - band, aw, band - 2, 5); R(x, y0 + d + 2, aw, band - 2, 5); }
  for (const y of [y0, y0 + d - aw]) { R(x0 - band, y, band - 2, aw, 5); R(x0 + w + 2, y, band - 2, aw, 5); }
  svg.append(h("rect", { x: x0, y: y0, width: w, height: d, fill: "none", stroke: "#1e293b", "stroke-width": 1.6 }));
  T(x0 + w / 2, y0 - band - 6, `${f1(long)} ft · walls: zone 5 within a = ${f1(r.a)} ft of each corner, zone 4 between`, { fill: "#475569" });
  T(x0 - band - 8, y0 + d / 2, `${f1(short)} ft`, { fill: "#475569", transform: `rotate(-90 ${x0 - band - 8} ${y0 + d / 2})` });
  // legend
  let lx = x0;
  for (const z of (r.figure === "2A" ? ["1'", "1", "2", "3", "4", "5"] : ["1", "2", "3", "4", "5"])) {
    svg.append(h("rect", { x: lx, y: Ht - 14, width: 12, height: 10, fill: COL[z], stroke: "#64748b", "stroke-width": 0.6 }));
    T(lx + 16, Ht - 5, `zone ${z}`, { "text-anchor": "start", fill: "#475569" }); lx += 68;
  }
  return svg;
}

const compTable = r => table(["Component", "Zone", "Area (ft²)", "GCp +", "GCp −", "p + (psf)", "p − (psf)", "ASD 0.6W + / − (psf)"],
  r.components.map(c => [h("span", {}, c.name, c.remarks.length ? h("div", { class: "ref" }, c.remarks.join("; ")) : null), `${c.zone} ${c.surface}`,
    h("span", {}, f1(c.area), c.area_expr !== "entered" ? h("div", { class: "ref" }, c.area_expr) : null), f3(c.GCp_pos), f3(c.GCp_neg),
    h("b", {}, sg(c.p_pos)), h("b", {}, sg(c.p_neg)), `${sg(c.p_pos_asd)} / ${sg(c.p_neg_asd)}`]));
const zoneTable = r => table(["Zone", ...r.sample_areas.map(a => `${a} ft²`)],
  r.zone_table.map(z => [`${z.zone} ${z.surface}`, ...z.values.map(v => h("span", {}, `${sg(v.p_pos)} / ${sg(v.p_neg)}`, h("div", { class: "ref" }, `${f2(v.GCp_pos)} / ${f2(v.GCp_neg)}`)))]));
const curveTable = r => table(["Figure", "Curve", "Breakpoints (area ft², GCp)", "Status"],
  r.curves.flatMap(t => Object.entries(t.curves).map(([k, pts]) => [t.table, k, pts.map(p => `(${p[0]}, ${p[1] > 0 ? "+" : ""}${p[1]})`).join(" → "),
    h("span", { class: "pill " + (t.verified ? "ok" : "bad") }, t.verified ? "high confidence" : "unverified")])));

export const windcc = simpleModule({
  id: "windcc", title: "Wind C&C", icon: "cladding", group: "Loads", endpoint: "/api/loads/windcc",
  sub: "ASCE 7-22 Chapter 30 Part 1: wind pressures on components and cladding of low-rise buildings, walls and flat or gable roofs",
  defaults: () => ({ name: "Wind C&C", V: 115, exposure: "C", Kzt: 1.0, Kd: 0.85, elevation: 0, enclosure: "enclosed", h: 20, B: 60, L: 100,
    roof: "flat", roof_angle: 18.4, parapet: false,
    components: [{ name: "Roof deck fastener", zone: "3", area: 10, span: "", width: "" }, { name: "Roof joist", zone: "1", area: "", span: 30, width: 5 },
      { name: "Edge joist", zone: "2", area: "", span: 30, width: 5 }, { name: "Wall stud", zone: "4", area: "", span: 14, width: 1.33 },
      { name: "Corner cladding panel", zone: "5", area: 20, span: "", width: "" }] }),
  inputs(s, ctx) {
    const on = () => ctx.changed(false), redraw = () => ctx.changed(true);
    return [
      card("Wind", fields(s, [
        { key: "name", label: "Mark", type: "text", cls: "full" },
        { key: "V", label: "Basic wind speed V", type: "num", unit: "mph" },
        { key: "exposure", label: "Exposure", type: "seg", options: ["B", "C", "D"] },
        { key: "Kzt", label: "Topographic Kzt", type: "num" }, { key: "Kd", label: "Directionality Kd", type: "num" },
        { key: "elevation", label: "Ground elevation", type: "num", unit: "ft" },
        { key: "enclosure", label: "Enclosure", type: "select", options: [["enclosed", "Enclosed (GCpi ±0.18)"], ["partially_enclosed", "Partially enclosed (±0.55)"], ["partially_open", "Partially open (±0.18)"]] },
      ], on), { hint: "strength-level V from the ASCE 7 Hazard Tool" }),
      card("Building", fields(s, [
        { key: "h", label: "Mean roof height h", type: "num", unit: "ft", help: "Eave height where the roof slope is 10° or less." },
        { key: "roof", label: "Roof", type: "select", options: [["flat", "Flat (θ ≤ 7°)"], ["gable", "Gable"]] },
        { key: "B", label: "Plan width", type: "num", unit: "ft" }, { key: "L", label: "Plan length", type: "num", unit: "ft" },
        { key: "roof_angle", label: "Roof angle", type: "num", unit: "°", show: x => x.roof === "gable" },
        { key: "parapet", label: "Perimeter parapet 3 ft or higher", type: "check", show: x => x.roof === "flat" || Number(x.roof_angle) <= 7 },
      ], redraw)),
      card("Components", rowTable(s.components, [
        { key: "name", label: "Component", type: "text" },
        { key: "zone", label: "Zone", type: "select", options: ZONES },
        { key: "area", label: "Area (ft²)", type: "num", placeholder: "or span × width" },
        { key: "span", label: "Span (ft)", type: "num" },
        { key: "width", label: "Width (ft)", type: "num" },
      ], on, { addLabel: "Component", newRow: rows => ({ name: `Component ${rows.length + 1}`, zone: "1", area: 10, span: "", width: "" }) }),
      { hint: "enter an effective wind area, or leave it blank and give span and tributary width (width ≥ span/3)" }),
    ];
  },
  results(r, s) {
    return [
      banner(true, `${s.name}: qh = ${f1(r.qh)} psf`, `V = ${r.V} mph · exposure ${r.exposure} · h = ${f1(r.h)} ft · a = ${f1(r.a)} ft · ${r.figure_label}`, 0, "worst suction (psf)", { badge: "ASCE 7-22", value: f1(r.worst_suction) }),
      r.figure_verified ? null : h("div", { class: "err" }, `Unverified table: the GCp breakpoints for ${r.figure_label} have not been checked against the printed standard. Confirm them before using the roof pressures.`),
      card("Key results", h("div", { class: "stat-row", style: { gridTemplateColumns: "repeat(4, 1fr)" } },
        stat("qh", f1(r.qh), `psf · qh Kd = ${f1(r.qhKd)}`), stat("Kh / Ke", `${f3(r.Kh)} / ${f3(r.Ke)}`, `Kzt ${r.Kzt} · Kd ${r.Kd}`),
        stat("Edge distance a", f1(r.a), r.figure === "2A" ? `ft · roof edge 0.6h = ${f1(r.edge_06h)}` : "ft"), stat("Internal pressure", `±${f1(r.p_int)}`, `psf · GCpi ±${r.GCpi}`))),
      card("Component pressures (+ toward the surface)", compTable(r), { hint: `strength level, minimum ${r.p_min} psf` }),
      h("div", { class: "cols2" }, card("Zone plan", zonePlan(r), { hint: "roof plan to scale, wall zones as the outer band" }),
        card("Basis", kv([["Velocity pressure qh", `${f2(r.qh)} psf`], ["qh Kd", `${f2(r.qhKd)} psf`], ["GCpi", `±${r.GCpi}`], ["Least horizontal dimension", `${f1(r.least)} ft`],
          ["Edge distance a", `${f2(r.a)} ft`], ["Roof figure", r.figure_label], ["Minimum pressure", `${r.p_min} psf (30.2.2)`]]))),
      card("Pressures by zone and effective wind area", zoneTable(r), { hint: "p + / p − in psf, GCp below" }),
      card("GCp breakpoints used", curveTable(r), { collapsible: true, collapsed: r.figure_verified }),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Wind on Components and Cladding", ok: true, code: "ASCE 7-22 Chapter 30 Part 1",
      summary: `V = ${r.V} mph · exposure ${r.exposure} · h = ${f1(r.h)} ft · qh = ${f1(r.qh)} psf · a = ${f1(r.a)} ft${r.figure_verified ? "" : " · roof GCp table unverified"}`,
      foot: "Generated by Steel Designer. Components and cladding, ASCE 7-22 Chapter 30 Part 1 (h ≤ 60 ft). The engineer of record is responsible for verifying inputs, assumptions and results.",
      sections: [{ title: "Component pressures", node: compTable(r) }, { title: "Zone plan", node: zonePlan(r) }, { title: "Pressures by zone and area", node: zoneTable(r) },
        { title: "GCp breakpoints used", node: curveTable(r) }, { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
