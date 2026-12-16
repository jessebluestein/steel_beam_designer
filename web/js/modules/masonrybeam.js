// Reinforced CMU lintel, TMS 402-16 strength design.
import { h, f0, f1, f2, f3, fmt } from "../core.js";
import { fields, card, rowTable } from "../form.js";
import { banner, checksTable, stepsView, notesList, stat, kv, lineChart } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

const SIZES = ["#3", "#4", "#5", "#6", "#7", "#8", "#9"];
const TYPES = ["D", "L", "Lr", "S"];
const MORTARS = [["PCL_MS", "Type M or S, portland cement-lime"], ["PCL_N", "Type N, portland cement-lime"], ["MC_MS", "Type M or S, masonry cement"], ["MC_N", "Type N, masonry cement"]];

// Elevation: opening, lintel courses, bearing and the wall load (arching triangle or full height).
function elevation(r) {
  const W = 460, H = 270, s = r.section, total = r.clear + 2 * r.bearing / 12 + 2.5;
  const sc = Math.min(390 / total, 60), x0 = (W - r.clear * sc) / 2, x1 = x0 + r.clear * sc, y = 150;
  const hl = Math.max(s.h / 12 * sc, 10), bl = r.bearing / 12 * sc;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${H}` });
  svg.append(h("defs", {}, h("pattern", { id: "mb-cmu", width: 32, height: 16, patternUnits: "userSpaceOnUse" },
    h("rect", { width: 32, height: 16, fill: "#eef1f5" }), h("path", { d: "M0 0H32M0 8H32M8 0V8M24 8V16", stroke: "#c3cbd6", "stroke-width": 1 }))));
  svg.append(h("rect", { x: 12, y: 14, width: W - 24, height: H - 44, fill: "url(#mb-cmu)", stroke: "#94a3b8" }));
  svg.append(h("rect", { x: x0, y, width: r.clear * sc, height: H - 30 - y, fill: "#fff", stroke: "#94a3b8" }));
  svg.append(h("rect", { x: x0 - bl, y: y - hl, width: r.clear * sc + 2 * bl, height: hl, fill: "#cbd5e1", stroke: "#334155", "stroke-width": 1.4 }));
  svg.append(h("line", { x1: x0 - bl + 4, x2: x1 + bl - 4, y1: y - Math.max(3, (s.h - s.d) / 12 * sc), y2: y - Math.max(3, (s.h - s.d) / 12 * sc), stroke: "#1d4ed8", "stroke-width": 2.2 }));
  const xa = x0 - bl / 2, xb = x1 + bl / 2, yt = y - hl;
  if (r.arching) {
    const th = Math.min((xb - xa) / 2, yt - 36);
    svg.append(h("path", { d: `M${xa},${yt} L${(xa + xb) / 2},${yt - th} L${xb},${yt} Z`, fill: "rgba(37,99,235,.16)", stroke: "#2563eb", "stroke-dasharray": "5 4" }));
    svg.append(h("text", { x: W / 2, y: yt - th - 7, "text-anchor": "middle", "font-size": 12, fill: "#1d4ed8", "font-weight": 600 }, `45° arching, peak ${f0(r.wall.w0)} plf`));
  } else {
    const th = Math.min(46, yt - 24);
    svg.append(h("rect", { x: xa, y: yt - th, width: xb - xa, height: th, fill: "rgba(37,99,235,.16)", stroke: "#2563eb", "stroke-dasharray": "5 4" }));
    svg.append(h("text", { x: W / 2, y: yt - th - 5, "text-anchor": "middle", "font-size": 12, fill: "#1d4ed8", "font-weight": 600 }, `full wall height, ${f0(r.wall.w0)} plf`));
  }
  svg.append(h("text", { x: W / 2, y: y + 22, "text-anchor": "middle", "font-size": 12, fill: "#475569" }, `clear ${f2(r.clear)} ft · span ${f2(r.L)} ft · bearing ${fmt(r.bearing, 1)} in`));
  svg.append(h("text", { x: W / 2, y: y + 40, "text-anchor": "middle", "font-size": 13, fill: "#0f172a", "font-weight": 700 }, `${s.width} in CMU × ${fmt(s.h, 0)} in · ${r.bars.label}`));
  return svg;
}

// Section through the lintel to scale.
function section(r) {
  const s = r.section, b = r.bars, W = 240, H = 260, sc = Math.min(150 / s.b, 190 / s.h);
  const x = (W - s.b * sc) / 2, y = (H - s.h * sc) / 2 - 8;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${H}`, style: { maxHeight: "280px" } });
  svg.append(h("rect", { x, y, width: s.b * sc, height: s.h * sc, fill: "#cbd5e1", stroke: "#334155", "stroke-width": 1.4 }));
  for (let i = 1; i < s.courses; i++) svg.append(h("line", { x1: x, x2: x + s.b * sc, y1: y + i * 8 * sc, y2: y + i * 8 * sc, stroke: "#94a3b8" }));
  svg.append(h("rect", { x: x + 1.25 * sc, y: y + 1.25 * sc, width: (s.b - 2.5) * sc, height: (s.h - 2.5) * sc, fill: "#e2e8f0", stroke: "#94a3b8", "stroke-dasharray": "3 3" }));
  if (b.st_db) svg.append(h("line", { x1: W / 2, x2: W / 2, y1: y + 2 * sc, y2: y + s.d * sc, stroke: "#64748b", "stroke-width": Math.max(1.5, b.st_db * sc) }));
  const xa = x + 2.2 * sc, xb = x + (s.b - 2.2) * sc;
  for (let i = 0; i < b.n; i++) svg.append(h("circle", { cx: b.n > 1 ? xa + (xb - xa) * i / (b.n - 1) : W / 2, cy: y + s.d * sc, r: Math.max(3, b.db * sc / 2), fill: "#1d4ed8" }));
  svg.append(h("text", { x: W / 2, y: y + s.h * sc + 18, "text-anchor": "middle", "font-size": 12, fill: "#1d4ed8", "font-weight": 600 }, `${b.label}, d = ${fmt(s.d, 2)} in`));
  svg.append(h("text", { x: W / 2, y: y - 8, "text-anchor": "middle", "font-size": 12, fill: "#475569" }, `b = ${fmt(s.b, 3)} in`));
  const xl = x - 12, ym = y + s.h * sc / 2;
  svg.append(h("text", { x: xl, y: ym, "text-anchor": "middle", "font-size": 12, fill: "#475569", transform: `rotate(-90 ${xl} ${ym})` }, `h = ${fmt(s.h, 0)} in`));
  return svg;
}

const momentChart = r => h("div", {}, h("div", { class: "ref" }, `Mu (kip-ft), ${r.flexure.combo}; dashed line φMn`),
  lineChart([{ x: r.diagram.x, y: r.diagram.Mu, color: "#2563eb", fill: true, label: "Mu" },
    { x: r.diagram.x, y: r.diagram.x.map(() => r.flexure.phiMn), color: "#16a34a", dash: "6 4", label: "φMn" }], { invertY: true, xLabel: "ft", xUnit: "ft", height: 180 }));

export const masonryBeam = simpleModule({
  id: "masonrybeam", title: "Masonry lintel", icon: "lintel", group: "Walls", endpoint: "/api/walls/masonry-beam",
  sub: "Reinforced CMU lintel, TMS 402-16 strength design: arching wall load, flexure, maximum and minimum steel, shear, effective-inertia deflection and bearing",
  defaults: () => ({ name: "ML-1", clear_span: 6, bearing: 8, width: 8, courses: 2, fm: 2000, fy: 60, bars_n: 2, bar_size: "#5", d: 13, mortar: "PCL_MS",
    wall_psf: 50, wall_height: 10, arching: true, dist_loads: [{ type: "D", w: 300, desc: "Floor dead" }, { type: "L", w: 400, desc: "Floor live" }], point_loads: [],
    stirrup_size: "#3", stirrup_spacing: 0, unreinforced_above: true, defl_limit: 240 }),
  inputs(s, ctx) {
    const on = () => ctx.changed(false), redraw = () => ctx.changed(true);
    return [
      card("Lintel", fields(s, [
        { key: "name", label: "Mark", type: "text" }, { key: "clear_span", label: "Clear opening", type: "num", unit: "ft" },
        { key: "bearing", label: "Bearing each end", type: "num", unit: "in" },
        { key: "width", label: "Nominal width", type: "select", numeric: true, options: [[6, "6 in"], [8, "8 in"], [10, "10 in"], [12, "12 in"]] },
        { key: "courses", label: "Depth, 8 in courses", type: "num" }, { key: "fm", label: "f'm", type: "num", unit: "psi" },
        { key: "mortar", label: "Mortar", type: "select", options: MORTARS, cls: "full" },
      ], on)),
      card("Reinforcement", fields(s, [
        { key: "bars_n", label: "Bottom bars", type: "num" }, { key: "bar_size", label: "Size", type: "select", options: SIZES },
        { key: "d", label: "Effective depth d", type: "num", unit: "in", placeholder: "h − 3" }, { key: "fy", label: "fy", type: "num", unit: "ksi" },
        { key: "stirrup_size", label: "Stirrups (single leg)", type: "select", options: ["#3", "#4", "#5"] },
        { key: "stirrup_spacing", label: "Stirrup spacing (0 = none)", type: "num", unit: "in" },
      ], on)),
      card("Wall above", fields(s, [
        { key: "wall_psf", label: "Wall weight", type: "num", unit: "psf" }, { key: "wall_height", label: "Masonry above the lintel", type: "num", unit: "ft" },
        { key: "arching", label: "Allow arching (45°)", type: "check" }, { key: "unreinforced_above", label: "Supports unreinforced masonry (L/600)", type: "check" },
        { key: "defl_limit", label: "Deflection limit L /", type: "num", show: x => !x.unreinforced_above },
      ], (k) => (k === "unreinforced_above" ? redraw() : on())), { hint: "lintel self weight is added" }),
      card("Uniform loads", rowTable(s.dist_loads, [
        { key: "type", label: "Type", type: "select", options: TYPES }, { key: "w", label: "w (plf)", type: "num" }, { key: "desc", label: "Description", type: "text" },
      ], on, { addLabel: "Load", newRow: () => ({ type: "D", w: 100, desc: "" }) }), { hint: "service floor or roof load on the lintel" }),
      card("Point loads", rowTable(s.point_loads, [
        { key: "type", label: "Type", type: "select", options: TYPES }, { key: "P", label: "P (kip)", type: "num" }, { key: "x", label: "x from left bearing (ft)", type: "num" }, { key: "desc", label: "Description", type: "text" },
      ], on, { addLabel: "Load", newRow: () => ({ type: "D", P: 1, x: Number(s.clear_span) / 2, desc: "" }) })),
    ];
  },
  results(r, s) {
    const fx = r.flexure, sh = r.shear, df = r.deflection;
    return [
      banner(r.ok, `${s.name}: ${r.section.width} in CMU × ${fmt(r.section.h, 0)} in, ${r.bars.label}`,
        `${f2(r.L)} ft span · ${r.arching ? "arching wall load" : "full-height wall load"} · ${r.governing} governs`, r.max_dcr),
      card("Key results", h("div", { class: "stat-row", style: { gridTemplateColumns: "repeat(4, 1fr)" } },
        stat("Mu", f2(fx.Mu), `φMn ${f2(fx.phiMn)} kip-ft`), stat("Vu", f2(sh.Vu), `φVn ${f2(sh.phiVn)} kip`),
        stat("Δ (D + L)", `${f3(df.defl)}"`, `${df.limit_text} = ${f3(df.limit)}"`), stat("Reaction", f2(r.R_service), "kip, service"))),
      h("div", { class: "cols2" }, card("Elevation", elevation(r)), card("Section", section(r))),
      card("Strength and deflection checks", checksTable(r.checks)),
      card("Reinforcement and geometry limits", checksTable(r.limits)),
      h("div", { class: "cols2" }, card("Moment", momentChart(r)),
        card("Section values", kv([["As / As,max", `${f2(r.bars.As)} / ${f2(fx.As_max)} in²`], ["As required for Mu", fx.As_req == null ? "section too small" : `${f2(fx.As_req)} in²`],
          ["a / c", `${f2(fx.a)} / ${f2(fx.c)} in`], ["Steel strain at εmu", fmt(fx.eps_s, 4)], ["Mcr (fr = " + f0(fx.fr) + " psi)", `${f2(fx.Mcr)} kip-ft`],
          ["Vnm / Vns", `${f2(sh.Vnm)} / ${f2(sh.Vns)} kip`], ["Stirrups", r.bars.stirrups + (sh.stirrups_needed && r.bars.stirrups === "none" ? " (needed)" : "")],
          ["In / Icr / Ieff", `${f0(df.In)} / ${f0(df.Icr)} / ${f0(df.Ieff)} in⁴`], ["Self weight", `${f0(r.section.plf)} plf`]]))),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Reinforced Masonry Lintel", ok: r.ok, code: "TMS 402-16 · ASCE 7-22",
      summary: `${r.section.width} in CMU × ${fmt(r.section.h, 0)} in · ${r.bars.label} · ${f2(r.L)} ft span · f'm ${f0(r.section.fm)} psi · max DCR ${f2(r.max_dcr)}`,
      foot: "Generated by Steel Designer. Strength design per TMS 402-16. The engineer of record is responsible for verifying inputs, assumptions and results.",
      sections: [{ title: "Elevation", node: elevation(r) }, { title: "Section", node: section(r) }, { title: "Checks", node: checksTable(r.checks) },
        { title: "Reinforcement and geometry limits", node: checksTable(r.limits) }, { title: "Moment", node: momentChart(r) },
        { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
