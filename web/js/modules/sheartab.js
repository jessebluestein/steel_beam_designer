// Single-plate shear connection module with a scaled elevation drawing.
import { h, api, f1, f2, frac, icon, toast } from "../core.js";
import { fields, card } from "../form.js";
import { banner, dcrBars, checksTable, stepsView, notesList } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

const DIAS = [[0.625, "5/8\""], [0.75, "3/4\""], [0.875, "7/8\""], [1.0, "1\""]];
const THK = [0.25, 0.3125, 0.375, 0.4375, 0.5, 0.5625, 0.625, 0.75].map(t => [t, frac(t) + "\""]);
const WELD = [0.1875, 0.25, 0.3125, 0.375, 0.4375, 0.5].map(t => [t, frac(t) + "\""]);

export function shearTabDrawing(g) {
  const sc = 22; // px per inch
  const bw = Math.max(10, g.Leh_beam + g.a + 6) * sc;
  const W = 120 + bw + 60, Hh = g.beam_d * sc + 90;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${Hh}`, style: { maxHeight: "460px" } });
  const x0 = 80, y0 = 40; // weld line at x0
  const d = g.beam_d * sc, tf = Math.max(g.beam_tf * sc, 3);
  // support (column flange)
  svg.append(h("rect", { x: x0 - 26, y: 8, width: 26, height: Hh - 20, fill: "#e2e8f0", stroke: "#475569" }));
  svg.append(h("text", { x: x0 - 13, y: Hh - 16, "text-anchor": "middle", "font-size": 10, fill: "#475569" }, "support"));
  // beam (starts at gap 1/2")
  const gapPx = 0.5 * sc;
  const bx = x0 + gapPx;
  const copeC = (g.cope_c || 0) * sc, copeD = (g.cope_dc || 0) * sc;
  const pts = [[bx + copeC, y0], [bx + bw, y0], [bx + bw, y0 + d], [bx, y0 + d], [bx, y0 + copeD], [bx + copeC, y0 + copeD]];
  svg.append(h("polygon", { points: pts.map(p => p.join(",")).join(" "), fill: "#f1f5f9", stroke: "#334155", "stroke-width": 1.4 }));
  svg.append(h("line", { x1: bx + copeC, x2: bx + bw, y1: y0 + tf, y2: y0 + tf, stroke: "#334155" }));
  svg.append(h("line", { x1: bx, x2: bx + bw, y1: y0 + d - tf, y2: y0 + d - tf, stroke: "#334155" }));
  // plate
  const L = g.L * sc;
  const top = y0 + (copeD ? copeD + 0 : (g.kdes) * sc) + 2;
  const pw = (g.a + g.Leh) * sc;
  svg.append(h("rect", { x: x0, y: top, width: pw, height: L, fill: "#93c5fd", "fill-opacity": .55, stroke: "#1d4ed8", "stroke-width": 1.4 }));
  // weld
  svg.append(h("rect", { x: x0, y: top, width: 4, height: L, fill: "#f97316" }));
  // bolts
  for (let i = 0; i < g.n; i++) {
    const cy = top + (g.Lev + i * g.s) * sc, cx = x0 + g.a * sc;
    svg.append(h("circle", { cx, cy, r: g.db * sc / 2, fill: "#0f172a" }), h("circle", { cx, cy, r: g.dh * sc / 2, fill: "none", stroke: "#0f172a" }));
  }
  // dims
  const dim = (x1, y1, x2, y2, t, off = 0, vert = false) => {
    svg.append(h("line", { x1, y1, x2, y2, stroke: "#3b82f6" }));
    svg.append(h("text", { x: (x1 + x2) / 2 + (vert ? -6 : 0), y: (y1 + y2) / 2 + (vert ? 4 : -4) + off, "text-anchor": vert ? "end" : "middle", "font-size": 11, fill: "#1d4ed8", "font-weight": 600 }, t));
  };
  dim(x0, top + L + 16, x0 + g.a * sc, top + L + 16, `a = ${f2(g.a)}"`);
  dim(x0 + g.a * sc, top + L + 16, x0 + pw, top + L + 16, `${f2(g.Leh)}"`);
  dim(x0 + pw + 14, top, x0 + pw + 14, top + L, "", 0, true);
  svg.append(h("text", { x: x0 + pw + 20, y: top + L / 2 + 4, "font-size": 11, fill: "#1d4ed8", "font-weight": 600 }, `PL ${g.tp_frac}" × ${f2(g.L)}"`));
  svg.append(h("text", { x: x0 + pw + 20, y: top + L / 2 + 19, "font-size": 11, fill: "#475569" }, `${g.n} – ${g.db_frac}" bolts @ ${g.s}"`));
  svg.append(h("text", { x: x0 + 6, y: top - 6, "font-size": 11, fill: "#c2410c", "font-weight": 600 }, `${g.w_frac}" fillet, both sides`));
  return svg;
}

export default simpleModule({
  id: "sheartab", title: "Shear tab", icon: "tab", group: "Connections", endpoint: "/api/connections/shear-tab",
  sub: "Single-plate shear connection, conventional configuration (AISC Manual Part 10)",
  defaults: () => ({ name: "Typ. shear tab", beam: "W16x50", Ru: 49.6, n: 4, s: 3, db: 0.75, bolt: "A325", threads: "N", holes: "SSL", tp: 0.375, plate_grade: "A36",
    Lev: 1.25, Leh: 1.5, a: 3.0, Leh_beam: 1.75, w: 0.3125, FEXX: 70, cope_top: 0, cope_depth: 0, support: "column flange" }),
  inputs(s, ctx) {
    const onCh = () => ctx.changed(false);
    const size = async () => {
      try {
        const list = await api("/api/connections/shear-tab/design", { model: s });
        ctx.setExtra(card("Lightest shear tabs that work", list.length ? h("div", { class: "opt-list" }, list.map(o => h("div", { class: "opt", onclick: () => { Object.assign(s, { n: o.n, tp: o.tp, w: o.w }); ctx.setExtra(null); ctx.changed(true); } },
          h("b", {}, `${o.n} bolts, PL ${o.tp_frac}"`), h("span", { class: "m" }, `${o.w_frac}" fillets · L = ${f2(o.L)}" · DCR ${f2(o.max_dcr)} · ${o.governing}`), h("span", { class: "btn sm" }, "Use")))) : h("div", { class: "help" }, "No conventional shear tab works for this beam and reaction. Try larger or Group B bolts, or an extended configuration."),
          { right: [h("button", { class: "btn sm ghost", onclick: () => ctx.setExtra(null) }, "Close")] }));
      } catch (e) { toast(e.message); }
    };
    return [
      card("Beam & reaction", fields(s, [
        { key: "name", label: "Mark", type: "text" }, { key: "beam", label: "Beam", type: "shape", families: ["W", "M", "S", "C", "MC"] },
        { key: "Ru", label: "Factored reaction Ru", type: "num", unit: "kip" },
        { key: "support", label: "Support", type: "select", options: ["column flange", "column web", "girder web"] },
        { key: "cope_top", label: "Top cope length", type: "num", unit: "in" }, { key: "cope_depth", label: "Top cope depth", type: "num", unit: "in" },
      ], onCh), { right: [h("button", { class: "btn sm primary", onclick: size }, icon("bolt"), "Size it")] }),
      card("Bolts", fields(s, [
        { key: "n", label: "Rows", type: "num" }, { key: "s", label: "Spacing", type: "num", unit: "in" },
        { key: "db", label: "Diameter", type: "select", options: DIAS, numeric: true },
        { key: "bolt", label: "Grade", type: "select", options: [["A325", "Group A"], ["A490", "Group B"]] },
        { key: "threads", label: "Threads", type: "select", options: [["N", "Included (N)"], ["X", "Excluded (X)"]] },
        { key: "holes", label: "Plate holes", type: "select", options: [["SSL", "Short-slotted (horiz.)"], ["STD", "Standard"]] },
      ], onCh, 3)),
      card("Plate & weld", fields(s, [
        { key: "tp", label: "Plate thickness", type: "select", options: THK, numeric: true },
        { key: "plate_grade", label: "Plate grade", type: "select", options: ["A36", "A572 Gr. 50"] },
        { key: "a", label: "a (weld to bolts)", type: "num", unit: "in" }, { key: "Lev", label: "Lev (plate)", type: "num", unit: "in" },
        { key: "Leh", label: "Leh (plate)", type: "num", unit: "in" }, { key: "Leh_beam", label: "Leh (beam end)", type: "num", unit: "in" },
        { key: "w", label: "Fillet weld", type: "select", options: WELD, numeric: true }, { key: "FEXX", label: "FEXX", type: "num", unit: "ksi" },
      ], onCh)),
    ];
  },
  results(r, s) {
    return [
      banner(r.ok, `${s.name}: ${r.geometry.n} – ${r.geometry.db_frac}" ${s.bolt === "A490" ? "Group B" : "Group A"}-${s.threads}, PL ${r.geometry.tp_frac}" × ${f2(r.geometry.L)}"`, `${r.beam.name} · Ru = ${f1(s.Ru)} kip · governed by ${r.governing.charAt(0).toLowerCase() + r.governing.slice(1)}`, r.max_dcr),
      h("div", { class: "cols2" }, card("Elevation", shearTabDrawing(r.geometry)), card("Demand / capacity", dcrBars(r.checks.filter(c => c.dcr !== null).map(c => [c.name, c.dcr])))),
      card("Checks", checksTable(r.checks)),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Shear Tab", ok: r.ok, summary: `${r.beam.name} · Ru = ${f1(s.Ru)} kip · ${r.geometry.n} bolts, PL ${r.geometry.tp_frac}" × ${f2(r.geometry.L)}"`,
      sections: [{ title: "Elevation", node: shearTabDrawing(r.geometry) }, { title: "Checks", node: checksTable(r.checks) }, { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
