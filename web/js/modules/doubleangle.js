// All-bolted double-angle shear connection (AISC Manual Part 10).
import { h, api, f1, f2, frac, icon, toast } from "../core.js";
import { fields, card } from "../form.js";
import { banner, dcrBars, checksTable, stepsView, notesList } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

const DIAS = [[0.625, "5/8\""], [0.75, "3/4\""], [0.875, "7/8\""], [1.0, "1\""]];
const ANGLES = ["L3x3x1/4", "L3x3x5/16", "L3x3x3/8", "L3-1/2x3x5/16", "L3-1/2x3-1/2x5/16", "L3-1/2x3-1/2x3/8",
  "L4x3x5/16", "L4x3x3/8", "L4x3-1/2x1/4", "L4x3-1/2x5/16", "L4x3-1/2x3/8", "L4x3-1/2x1/2", "L4x4x5/16", "L4x4x3/8", "L4x4x1/2",
  "L5x3-1/2x5/16", "L5x3-1/2x3/8", "L6x4x3/8"];

// Elevation (one angle on the beam web) and plan (section through the bolts), to scale.
function drawing(g) {
  const sc = 15;                                   // px per inch, both views
  const elevW = (g.setback + g.leg_b + 3.5) * sc;
  const planW = (g.setback + g.leg_b + 4) * sc;
  const planH = (2 * g.leg_s + g.beam_tw + 2) * sc;
  const x0 = 34, y0 = 26, d = g.beam_d * sc;
  const W = x0 + elevW + 50 + planW + 20, Hh = Math.max(d, planH) + y0 + 58;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${Hh}`, style: { maxHeight: "440px" } });
  const T = (x, y, s, o = {}) => svg.append(h("text", { x, y, "font-size": 12, fill: "#475569", ...o }, s));
  T(x0, 14, "ELEVATION", { "font-weight": 700, "font-size": 11 });
  // support and beam
  svg.append(h("rect", { x: x0 - 14, y: y0 - 6, width: 14, height: d + 12, fill: "#e2e8f0", stroke: "#475569" }));
  const tf = Math.max(3, g.beam_tf * sc), bx = x0 + g.setback * sc, ex = x0 + elevW;
  const cc = (g.cope_c || 0) * sc, cd = (g.cope_dc || 0) * sc;
  const pts = [[bx + cc, y0], [ex, y0], [ex, y0 + d], [bx, y0 + d], [bx, y0 + cd], [bx + cc, y0 + cd]];
  svg.append(h("polygon", { points: pts.map(p => p.join(",")).join(" "), fill: "#f1f5f9", stroke: "#334155", "stroke-width": 1.3 }));
  svg.append(h("line", { x1: bx + cc, x2: ex, y1: y0 + tf, y2: y0 + tf, stroke: "#334155" }));
  svg.append(h("line", { x1: bx, x2: ex, y1: y0 + d - tf, y2: y0 + d - tf, stroke: "#334155" }));
  const L = g.L * sc, top = y0 + Math.max(cd, g.kdes * sc) + 3;
  svg.append(h("rect", { x: x0, y: top, width: g.leg_b * sc, height: L, fill: "#93c5fd", "fill-opacity": .65, stroke: "#1d4ed8", "stroke-width": 1.3 }));
  svg.append(h("rect", { x: x0, y: top, width: Math.max(3, g.ta * sc), height: L, fill: "#1d4ed8" }));
  for (let i = 0; i < g.n; i++) svg.append(h("circle", { cx: x0 + g.g_b * sc, cy: top + (g.Lev + i * g.s) * sc, r: Math.max(4, g.db * sc / 2), fill: "#0f172a" }));
  T(x0, y0 + d + 20, `2${g.angle} × ${f2(g.L)}"`, { fill: "#1d4ed8", "font-weight": 700 });
  T(x0, y0 + d + 36, `${g.n} – ${g.db_frac}" bolts @ ${g.s}", g = ${f2(g.g_b)}"`);

  // plan
  const px = x0 + elevW + 50, sx = px + 12;
  T(px, 14, "PLAN", { "font-weight": 700, "font-size": 11 });
  svg.append(h("rect", { x: px, y: y0, width: 12, height: planH, fill: "#e2e8f0", stroke: "#475569" }));
  const midY = y0 + planH / 2, tw = Math.max(3, g.beam_tw * sc), ta = Math.max(3, g.ta * sc);
  svg.append(h("rect", { x: sx + g.setback * sc, y: midY - tw / 2, width: planW - g.setback * sc - 12, height: tw, fill: "#cbd5e1", stroke: "#334155" }));
  const boltW = Math.max(4, g.db * sc * 0.8);
  for (const sgn of [-1, 1]) {
    const yIn = midY + sgn * tw / 2, legS = g.leg_s * sc, legB = g.leg_b * sc;
    svg.append(h("rect", { x: sx, y: sgn < 0 ? yIn - legS : yIn, width: ta, height: legS, fill: "#93c5fd", stroke: "#1d4ed8" }));
    svg.append(h("rect", { x: sx, y: sgn < 0 ? yIn - ta : yIn, width: legB, height: ta, fill: "#93c5fd", stroke: "#1d4ed8" }));
    const by = yIn + sgn * g.g_s * sc;
    svg.append(h("rect", { x: sx - 22, y: by - boltW / 2, width: ta + 34, height: boltW, fill: "#0f172a", rx: 1 }));
  }
  svg.append(h("rect", { x: sx + g.g_b * sc - boltW / 2, y: midY - tw / 2 - ta - 10, width: boltW, height: tw + 2 * ta + 20, fill: "#0f172a", rx: 1 }));
  T(px, y0 + planH + 20, `gage across ${f2(g.gage_across)}"`);
  T(px, y0 + planH + 36, `setback ${f2(g.setback)}"`);
  return svg;
}

export default simpleModule({
  id: "doubleangle", title: "Double angle", icon: "dbl", group: "Connections", endpoint: "/api/connections/double-angle",
  sub: "All-bolted double-angle shear connection (AISC Manual Part 10)",
  defaults: () => ({ name: "Typ. 2L", beam: "W18x50", Ru: 60, n: 4, s: 3, db: 0.75, bolt: "A325", threads: "N",
    angle: "L4x3-1/2x5/16", angle_grade: "A36", osl: "long", Lev: 1.25, g_beam: 2.25, g_support: 2.5, setback: 0.5,
    support_t: 0.5, support_Fu: 65, cope_top: 0, cope_depth: 0 }),
  inputs(s, ctx) {
    const onCh = () => ctx.changed(false);
    const size = async () => {
      try {
        const list = await api("/api/connections/double-angle/design", { model: s });
        ctx.setExtra(card("Fewest bolts and lightest angles that work", list.length ? h("div", { class: "opt-list" }, list.map(o => h("div", { class: "opt", onclick: () => { Object.assign(s, { n: o.n, angle: o.angle }); ctx.setExtra(null); ctx.changed(true); } },
          h("b", {}, `${o.n} rows, 2${o.angle}`), h("span", { class: "m" }, `L = ${f2(o.L)}" · DCR ${f2(o.max_dcr)} · ${o.governing}`), h("span", { class: "btn sm" }, "Use")))) : h("div", { class: "help" }, "Nothing works with these angle legs. Try larger bolts or a different angle size."),
          { hint: "Same leg sizes, thickness up to 5/8 in", right: [h("button", { class: "btn sm ghost", onclick: () => ctx.setExtra(null) }, "Close")] }));
      } catch (e) { toast(e.message); }
    };
    return [
      card("Beam & reaction", fields(s, [
        { key: "name", label: "Mark", type: "text" }, { key: "beam", label: "Beam", type: "shape", families: ["W", "M", "S", "C", "MC"] },
        { key: "Ru", label: "Factored reaction Ru", type: "num", unit: "kip" }, { key: "setback", label: "Setback", type: "num", unit: "in" },
        { key: "cope_top", label: "Top cope length", type: "num", unit: "in" }, { key: "cope_depth", label: "Top cope depth", type: "num", unit: "in" },
      ], onCh), { right: [h("button", { class: "btn sm primary", onclick: size }, icon("bolt"), "Size it")] }),
      card("Bolts", fields(s, [
        { key: "n", label: "Rows", type: "num" }, { key: "s", label: "Spacing", type: "num", unit: "in" },
        { key: "db", label: "Diameter", type: "select", options: DIAS, numeric: true },
        { key: "bolt", label: "Grade", type: "select", options: [["A325", "Group A"], ["A490", "Group B"]] },
        { key: "threads", label: "Threads", type: "select", options: [["N", "Included (N)"], ["X", "Excluded (X)"]] },
      ], onCh, 3)),
      card("Angles", fields(s, [
        { key: "angle", label: "Angle (each)", type: "select", options: ANGLES },
        { key: "angle_grade", label: "Grade", type: "select", options: ["A36", "A572 Gr. 50"] },
        { key: "osl", label: "Outstanding leg", type: "select", options: [["long", "Long leg on support"], ["short", "Short leg on support"]] },
        { key: "Lev", label: "Lev (top/bottom)", type: "num", unit: "in" },
        { key: "g_beam", label: "Gage, beam-web leg", type: "num", unit: "in" },
        { key: "g_support", label: "Gage, support leg", type: "num", unit: "in" },
      ], onCh)),
      card("Support", fields(s, [
        { key: "support_t", label: "Flange / web thickness", type: "num", unit: "in" },
        { key: "support_Fu", label: "Fu", type: "num", unit: "ksi" },
      ], onCh)),
    ];
  },
  results(r, s) {
    const g = r.geometry;
    return [
      banner(r.ok, `${s.name}: 2${g.angle} × ${f2(g.L)}", ${g.n} – ${g.db_frac}" bolts`, `${r.beam.name} · Ru = ${f1(s.Ru)} kip · capacity ${f1(r.capacity)} kip · governed by ${r.governing.charAt(0).toLowerCase() + r.governing.slice(1)}`, r.max_dcr),
      h("div", { class: "cols2" }, card("Elevation and plan", drawing(g)), card("Demand / capacity", dcrBars(r.checks.filter(c => c.dcr !== null).map(c => [c.name, c.dcr])))),
      card("Checks", checksTable(r.checks)),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    const g = r.geometry;
    printReport({ title: s.name, kind: "Double-Angle Connection", ok: r.ok, summary: `${r.beam.name} · Ru = ${f1(s.Ru)} kip · 2${g.angle} × ${f2(g.L)}"`,
      sections: [{ title: "Elevation and plan", node: drawing(g) }, { title: "Checks", node: checksTable(r.checks) }, { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
