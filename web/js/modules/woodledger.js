// Wood ledger bolted or lag screwed to a wall (NDS yield limit equations, ASD).
import { h, f0, f1, f2, fmt, frac } from "../core.js";
import { fields, card } from "../form.js";
import { banner, checksTable, stepsView, notesList, stat, kv } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

const SIZES = [2, 3, 4].flatMap(t => [6, 8, 10, 12, 14].map(n => `${t}x${n}`));
const GRADES = ["DF-L No.2", "DF-L No.1", "DF-L Select Structural", "Hem-Fir No.2", "SPF No.1/No.2"];
const SPECIES = ["DF-L", "Hem-Fir", "SPF", "Southern Pine"];
const BOLTS = [[0.5, "1/2 in"], [0.625, "5/8 in"], [0.75, "3/4 in"], [0.875, "7/8 in"], [1, "1 in"]];
const LAGS = [[0.375, "3/8 in"], [0.5, "1/2 in"], [0.625, "5/8 in"], [0.75, "3/4 in"]];
const WOOD = "#e7c08a", WOOD_LINE = "#8a5a2b";
const lb = v => `${f0(v)} lb`;

// Section through the wall and ledger (to scale) with a short elevation showing the spacing.
function sketch(r) {
  const L = r.ledger, f = r.fastener, wood = f.support === "studs" || f.support === "rim";
  const W = 460, H = 270, sc = Math.min(11, 170 / L.d);
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${H}`, style: { maxHeight: "300px" } });
  svg.append(h("defs", {}, h("pattern", { id: "wl-conc", width: 10, height: 10, patternUnits: "userSpaceOnUse" },
    h("rect", { width: 10, height: 10, fill: "#e2e8f0" }), h("path", { d: "M2 3h.01M7 6h.01M4 8h.01", stroke: "#94a3b8", "stroke-width": 1.6, "stroke-linecap": "round" }))));
  const wallT = (wood ? (f.support === "studs" ? 3.5 : Math.max(f.lm, 1.5)) : 8) * sc, xw = 30, yTop = 40, yLed = 70;
  const xf = xw + wallT;                                   // wall face
  if (wood && f.support === "rim") svg.append(h("rect", { x: xw, y: yLed - 0.5 * sc, width: wallT, height: (L.d + 1) * sc, fill: WOOD, stroke: WOOD_LINE }));
  else svg.append(h("rect", { x: xw, y: yTop - 20, width: wallT, height: H - yTop - 10, fill: wood ? "#f4dcb4" : "url(#wl-conc)", stroke: wood ? WOOD_LINE : "#64748b" }));
  svg.append(h("rect", { x: xf, y: yLed, width: L.t * sc, height: L.d * sc, fill: WOOD, stroke: WOOD_LINE, "stroke-width": 1.3 }));
  // joist stub
  svg.append(h("rect", { x: xf + L.t * sc, y: yLed, width: 60, height: L.d * sc, fill: "#f8ecd4", stroke: "#c9a36a", "stroke-dasharray": "5 4" }));
  svg.append(h("text", { x: xf + L.t * sc + 32, y: yLed + L.d * sc / 2 + 4, "text-anchor": "middle", "font-size": 11, fill: "#8a5a2b" }, "joists"));
  const ys = f.rows === 2 ? [yLed + f.edge_top * sc, yLed + (L.d - f.edge_bot) * sc] : [yLed + f.edge_top * sc];
  for (const y of ys) {
    const x1 = xf - Math.min(f.lm * sc, wallT - 3);
    svg.append(h("line", { x1, x2: xf + L.t * sc + 5, y1: y, y2: y, stroke: "#0f172a", "stroke-width": Math.max(2, f.D * sc * 0.7) }));
    svg.append(h("rect", { x: xf + L.t * sc + 5, y: y - 6, width: 4, height: 12, fill: "#0f172a" }));
  }
  svg.append(h("text", { x: xf + L.t * sc / 2, y: yLed - 8, "text-anchor": "middle", "font-size": 12, "font-weight": 600, fill: "#7c4a1e" }, `${L.size}`));
  svg.append(h("text", { x: xw + wallT / 2, y: H - 14, "text-anchor": "middle", "font-size": 11, fill: "#475569" }, f.support_label));
  // elevation
  const ex = 275, ew = 170, ey = yLed, eh = Math.min(L.d * sc, 120), k = eh / L.d;
  svg.append(h("rect", { x: ex, y: ey, width: ew, height: eh, fill: WOOD, stroke: WOOD_LINE }));
  const n = 4, dx = ew / n;
  for (let i = 0; i < n; i++) {
    const y = f.rows === 2 ? (i % 2 ? ey + (L.d - f.edge_bot) * k : ey + f.edge_top * k) : ey + f.edge_top * k;
    svg.append(h("circle", { cx: ex + dx / 2 + i * dx, cy: y, r: Math.max(3, f.D * k / 2 + 1.5), fill: "#0f172a" }));
  }
  const yd = ey + eh + 16;
  svg.append(h("path", { d: `M${ex + dx / 2},${yd}h${dx}M${ex + dx / 2},${yd - 4}v8M${ex + dx * 1.5},${yd - 4}v8`, stroke: "#475569", fill: "none" }));
  svg.append(h("text", { x: ex + dx, y: yd + 16, "text-anchor": "middle", "font-size": 12, fill: "#475569" }, `${fmt(f.spacing, 1)} in`));
  svg.append(h("text", { x: ex + ew / 2, y: ey - 8, "text-anchor": "middle", "font-size": 12, "font-weight": 600, fill: "#334155" }, f.label));
  const g = r.governing_combo;
  svg.append(h("text", { x: ex + ew / 2, y: yd + 38, "text-anchor": "middle", "font-size": 11, fill: "#2563eb" }, `gravity ${f0(g.wg)} plf ↓${g.v > 0 ? ` · shear ${f0(g.v)} plf →` : ""}`));
  return svg;
}

const comboTable = r => h("div", { class: "scroll-x" }, h("table", { class: "data" },
  h("thead", {}, h("tr", {}, ["Combination", "Gravity (plf)", "Shear (plf)", "θ (°)", "CD", "Per fastener (lb)", "Z' (lb)", "Ratio", "Max spacing (in)"].map((t, i) => h("th", { class: i ? "num" : "" }, t)))),
  h("tbody", {}, r.combos.map(c => h("tr", {}, [c.combo, f0(c.wg), f0(c.v), f0(c.theta), f2(c.CD), f0(c.P), f0(c.Zp), f2(c.ratio), f1(c.s_max)].map((v, i) => h("td", { class: i ? "num" : "" }, v)))))));

export const woodLedger = simpleModule({
  id: "woodledger", title: "Wood ledger", icon: "ledger", group: "Wood", endpoint: "/api/wood/ledger",
  sub: "Ledger bolted to concrete or masonry, or lag screwed to studs: NDS yield limit values for gravity and diaphragm shear, ledger bending and shear, required spacing",
  defaults: () => ({ name: "LG-1", size: "3x10", grade: "DF-L No.2", wet: false, wD: 150, wL: 400, wLr: 0, wS: 0, v: 0, v_type: "E", sds: 1.0,
    fastener: "bolt", diameter: 0.625, spacing: 12, rows: 1, edge_top: "", edge_bot: 2, support: "concrete", embed: 6, Fe_support: 7500,
    main_species: "DF-L", main_thickness: 1.5, lag_length: 6 }),
  inputs(s, ctx) {
    const on = () => ctx.changed(false), redraw = () => ctx.changed(true);
    const lag = s.fastener === "lag";
    if (lag && (s.support === "concrete" || s.support === "masonry")) s.support = "studs";
    const dias = lag ? LAGS : BOLTS;
    if (!dias.some(d => d[0] === Number(s.diameter))) s.diameter = 0.5;
    const woodSup = s.support === "studs" || s.support === "rim";
    return [
      card("Ledger", fields(s, [
        { key: "name", label: "Mark", type: "text" }, { key: "size", label: "Size", type: "select", options: SIZES },
        { key: "grade", label: "Grade", type: "select", options: GRADES }, { key: "wet", label: "Wet service (exterior)", type: "check" },
      ], on)),
      card("Loads on the ledger", fields(s, [
        { key: "wD", label: "Dead", type: "num", unit: "plf" }, { key: "wL", label: "Live", type: "num", unit: "plf" },
        { key: "wLr", label: "Roof live", type: "num", unit: "plf" }, { key: "wS", label: "Snow", type: "num", unit: "plf" },
        { key: "v", label: "Diaphragm shear along the ledger", type: "num", unit: "plf", help: "Strength-level wind or seismic unit shear" },
        { key: "v_type", label: "Shear from", type: "select", options: [["E", "Seismic (0.7E)"], ["W", "Wind (0.6W)"]] },
        { key: "sds", label: "SDS", type: "num", show: x => x.v > 0 && x.v_type === "E" },
      ], (k) => (k === "v" || k === "v_type" ? redraw() : on())), { hint: "joist reactions as a line load" }),
      card("Fasteners", fields(s, [
        { key: "fastener", label: "Type", type: "seg", options: [["bolt", "Bolts"], ["lag", "Lag screws"]], cls: "full" },
        { key: "support", label: "Into", type: "select", options: lag ? [["studs", "Wood studs"], ["rim", "Wood rim or beam"]]
          : [["concrete", "Concrete"], ["masonry", "Grouted masonry"], ["rim", "Wood rim or beam (through bolt)"], ["studs", "Wood studs (through bolt)"]] },
        { key: "diameter", label: "Diameter", type: "select", numeric: true, options: dias },
        { key: "spacing", label: "Spacing", type: "num", unit: "in" },
        { key: "rows", label: "Rows", type: "select", numeric: true, options: [[1, "1 row"], [2, "2 rows, staggered"]] },
        { key: "edge_top", label: s.rows === 2 ? "Top row to top edge" : "Fastener to top edge", type: "num", unit: "in", placeholder: s.rows === 2 ? "4D" : "mid-depth" },
        { key: "edge_bot", label: "Bottom row to bottom edge", type: "num", unit: "in", show: x => Number(x.rows) === 2 },
        { key: "embed", label: "Embedment", type: "num", unit: "in", show: () => !woodSup },
        { key: "Fe_support", label: "Dowel bearing strength", type: "num", unit: "psi", show: () => !woodSup, help: "7500 psi for concrete, f'c ≥ 2500 psi (NDS Table 12E)" },
        { key: "main_species", label: "Support species", type: "select", options: SPECIES, show: () => woodSup },
        { key: "main_thickness", label: "Support thickness", type: "num", unit: "in", show: () => woodSup && !lag },
        { key: "lag_length", label: "Lag screw length", type: "num", unit: "in", show: () => lag },
      ], (k) => (["fastener", "support", "rows"].includes(k) ? redraw() : on()))),
    ];
  },
  results(r, s) {
    const f = r.fastener, g = r.governing_combo, p = r.per_fastener;
    return [
      banner(r.ok, `${s.name}: ${r.ledger.size} ${r.ledger.grade}, ${f.label}s at ${fmt(f.spacing, 1)} in`,
        `${f.support_label} · ${r.governing} governs · largest spacing that works ${f1(r.s_max)} in`, r.max_dcr),
      card("Key results", h("div", { class: "stat-row", style: { gridTemplateColumns: "repeat(4, 1fr)" } },
        stat("Per fastener", lb(p.resultant), `${lb(p.gravity)} gravity${p.shear > 0 ? `, ${lb(p.shear)} shear` : ""}`),
        stat("Z' at the resultant", lb(g.Zp), `θ ${f0(g.theta)}°, CD ${f2(g.CD)}, mode ${g.mode}`),
        stat("Z∥ / Z⊥", `${f0(f.Z_par)} / ${f0(f.Z_perp)}`, "lb, reference values"),
        stat("Max spacing", `${f1(r.s_max)} in`, `provided ${fmt(f.spacing, 1)} in`))),
      h("div", { class: "cols2" }, card("Section and elevation", sketch(r)),
        card("Fastener", kv([["Fastener", f.label], ["Diameter in the yield equations", `${fmt(f.Dr, 3)} in`], ["Bending yield strength Fyb", `${f0(f.Fyb)} psi`],
          ["Bearing length, ledger / support", `${f2(f.ls)} / ${f2(f.lm)} in`], ["Ledger specific gravity", f2(r.ledger.G)],
          ["Governing combination", g.combo], ["Top / bottom edge distance", `${f2(f.edge_top)} / ${f2(f.edge_bot)} in`],
          r.gravity ? ["Ledger fb / F'b", `${f0(r.gravity.fb)} / ${f0(r.gravity.Fbp)} psi`] : null]))),
      card("Checks", checksTable(r.checks)),
      card("Geometry limits", checksTable(r.limits)),
      card("Load combinations", comboTable(r)),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    const f = r.fastener;
    printReport({ title: s.name, kind: "Wood Ledger", ok: r.ok, code: "NDS 2018 · ASCE 7-22",
      summary: `${r.ledger.size} ${r.ledger.grade} · ${f.label}s at ${fmt(f.spacing, 1)} in into ${f.support_label.toLowerCase()} · max DCR ${f2(r.max_dcr)}`,
      foot: "Generated by Steel Designer. Allowable stress design per the NDS. The engineer of record is responsible for verifying inputs, assumptions and results.",
      sections: [{ title: "Section and elevation", node: sketch(r) }, { title: "Checks", node: checksTable(r.checks) }, { title: "Geometry limits", node: checksTable(r.limits) },
        { title: "Load combinations", node: comboTable(r) }, { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
