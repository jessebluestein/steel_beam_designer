// Steel angle lintel over a masonry opening (AISC 360-22 F10, TMS 402 deflection).
import { h, api, f1, f2, f3, icon, toast } from "../core.js";
import { fields, card } from "../form.js";
import { banner, checksTable, stepsView, notesList, stat } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

const ANGLES = ["L3x3x1/4", "L3-1/2x3-1/2x1/4", "L3-1/2x3-1/2x5/16", "L4x3-1/2x1/4", "L4x3-1/2x5/16", "L4x4x1/4", "L4x4x5/16", "L4x4x3/8",
  "L5x3-1/2x5/16", "L5x3-1/2x3/8", "L5x5x3/8", "L6x3-1/2x5/16", "L6x3-1/2x3/8", "L6x4x5/16", "L6x4x3/8", "L6x4x1/2", "L6x6x3/8", "L7x4x3/8", "L7x4x1/2", "L8x4x1/2", "L8x6x1/2"];

// Elevation of the opening with the load diagram, plus the angle section.
function elevation(r) {
  const W = 460, H = 250, L = r.L, sc = Math.min(340 / L, 60);
  const x0 = (W - L * sc) / 2, y = 170;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${H}` });
  // masonry
  svg.append(h("defs", {}, h("pattern", { id: "brick", width: 24, height: 12, patternUnits: "userSpaceOnUse" },
    h("rect", { width: 24, height: 12, fill: "#fde7dc" }), h("path", { d: "M0 0H24M0 6H24M6 0V6M18 6V12", stroke: "#e8b7a0", "stroke-width": 1 }))));
  svg.append(h("rect", { x: 10, y: 20, width: W - 20, height: y - 20, fill: "url(#brick)" }));
  svg.append(h("rect", { x: x0 + 4 / 12 * sc / 2, y, width: (L - 4 / 12) * sc, height: H - y - 10, fill: "#fff", stroke: "#94a3b8" }));
  // load: triangle or uniform
  const lh = 70;
  if (r.arching) {
    svg.append(h("path", { d: `M${x0},${y} L${x0 + L * sc / 2},${y - Math.min(lh, L * sc / 2)} L${x0 + L * sc},${y} Z`, fill: "rgba(37,99,235,.18)", stroke: "#2563eb", "stroke-dasharray": "5 4" }));
    svg.append(h("text", { x: x0 + L * sc / 2, y: y - Math.min(lh, L * sc / 2) - 6, "text-anchor": "middle", "font-size": 12, fill: "#1d4ed8", "font-weight": 600 }, "45° arching triangle"));
  } else {
    svg.append(h("rect", { x: x0, y: y - 40, width: L * sc, height: 40, fill: "rgba(37,99,235,.18)", stroke: "#2563eb", "stroke-dasharray": "5 4" }));
    svg.append(h("text", { x: x0 + L * sc / 2, y: y - 46, "text-anchor": "middle", "font-size": 12, fill: "#1d4ed8", "font-weight": 600 }, "full masonry height"));
  }
  svg.append(h("rect", { x: x0, y, width: L * sc, height: 6, fill: "#334155" }));
  svg.append(h("text", { x: W / 2, y: y + 30, "text-anchor": "middle", "font-size": 12, fill: "#475569" }, `opening ${f2(L - 4 / 12)} ft · span ${f2(L)} ft`));
  svg.append(h("text", { x: W / 2, y: y + 48, "text-anchor": "middle", "font-size": 13, fill: "#0f172a", "font-weight": 700 }, `${r.angle.name} (${r.angle.vertical} leg vertical)`));
  return svg;
}

function section(r) {
  const a = r.angle;
  const v = a.vertical === "long" ? a.long : a.short, hz = a.vertical === "long" ? a.short : a.long;
  const sc = 150 / Math.max(v, hz, 4), W = hz * sc + 110, H = v * sc + 70;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${H}`, style: { maxHeight: "250px" } });
  const x0 = 60, yb = H - 30, t = Math.max(3, a.t * sc);
  svg.append(h("path", { d: `M${x0},${yb} h${hz * sc} v${-t} h${-(hz * sc - t)} v${-(v * sc - t)} h${-t} z`, fill: "#cbd5e1", stroke: "#334155", "stroke-width": 1.3 }));
  // brick on horizontal leg
  svg.append(h("rect", { x: x0 + t + 2, y: yb - t - Math.min(50, v * sc - t - 6), width: Math.min(hz * sc - t - 2, 3.5 * sc), height: Math.min(50, v * sc - t - 6), fill: "#fde7dc", stroke: "#e8b7a0" }));
  svg.append(h("text", { x: x0 - 8, y: yb - v * sc / 2, "text-anchor": "end", "font-size": 11, fill: "#475569" }, `${f2(v)}"`));
  svg.append(h("text", { x: x0 + hz * sc / 2, y: yb + 16, "text-anchor": "middle", "font-size": 11, fill: "#475569" }, `${f2(hz)}"`));
  return svg;
}

export default simpleModule({
  id: "lintel", title: "Angle lintel", icon: "lintel", group: "Members", endpoint: "/api/lintel",
  sub: "Steel angle over a masonry opening: single-angle flexure (AISC 360-22 F10), shear, L/600 deflection",
  defaults: () => ({ name: "LL-1", angle: "L4x3-1/2x5/16", grade: "A36", vertical: "long", opening: 6, bearing: 4, wall_psf: 40,
    wall_height: 8, arching: true, dead_plf: 0, live_plf: 0, braced: true, seat: 3.5 }),
  inputs(s, ctx) {
    const on = () => ctx.changed(false);
    const size = async () => {
      try {
        const list = await api("/api/lintel/design", { model: s, count: 8 });
        ctx.setExtra(card("Lightest angles that work", list.length ? h("div", { class: "opt-list" }, list.map(o => h("div", { class: "opt", onclick: () => { s.angle = o.angle; s.vertical = o.vertical; ctx.setExtra(null); ctx.changed(true); } },
          h("b", {}, o.angle), h("span", { class: "m" }, `${o.vertical} leg vertical · ${f1(o.W)} plf · DCR ${f2(o.max_dcr)}`), h("span", { class: "btn sm" }, "Use")))) : h("div", { class: "help" }, "No single angle works. Consider a built-up lintel or a W/C with a plate."),
          { right: [h("button", { class: "btn sm ghost", onclick: () => ctx.setExtra(null) }, "Close")] }));
      } catch (e) { toast(e.message); }
    };
    return [
      card("Lintel", fields(s, [
        { key: "name", label: "Mark", type: "text" },
        { key: "angle", label: "Angle", type: "select", options: ANGLES.includes(s.angle) ? ANGLES : [s.angle, ...ANGLES] },
        { key: "grade", label: "Steel", type: "select", options: ["A36", "A572 Gr. 50"] },
        { key: "vertical", label: "Vertical leg", type: "select", options: [["long", "Long leg vertical"], ["short", "Short leg vertical"]] },
        { key: "opening", label: "Clear opening", type: "num", unit: "ft" },
        { key: "bearing", label: "Bearing each end", type: "num", unit: "in" },
        { key: "braced", label: "Braced by masonry", type: "check" },
        { key: "seat", label: "Masonry seat needed", type: "num", unit: "in" },
      ], on), { right: [h("button", { class: "btn sm primary", onclick: size }, icon("bolt"), "Size it")] }),
      card("Loads", fields(s, [
        { key: "wall_psf", label: "Wall weight", type: "num", unit: "psf" },
        { key: "wall_height", label: "Masonry above", type: "num", unit: "ft" },
        { key: "arching", label: "Allow arching (45°)", type: "check" },
        { key: "dead_plf", label: "Other dead", type: "num", unit: "plf" },
        { key: "live_plf", label: "Other live", type: "num", unit: "plf" },
      ], on), { hint: "Wall psf is the weight of the wythe the angle carries" }),
    ];
  },
  results(r, s) {
    return [
      banner(r.ok, `${s.name}: ${r.angle.name}, ${r.angle.vertical} leg vertical`, `${f2(r.L)} ft span · ${r.arching ? "arching load" : "full-height load"} · governing: ${r.governing}`, r.max_dcr),
      card("Key results", h("div", { class: "stat-row", style: { gridTemplateColumns: "repeat(4, 1fr)" } },
        stat("Mu", f2(r.Mu), `φMn ${f2(r.phiMn)} kip-ft`), stat("Vu", f2(r.Vu), "kip"),
        stat("Δ (D + L)", `${f3(r.defl)}"`, `limit ${f3(r.lim)}"`), stat("Reaction", f2(r.R_service), "kip, service"))),
      h("div", { class: "cols2" }, card("Elevation", elevation(r)), card("Section", section(r))),
      card("Checks", checksTable(r.checks)),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Steel Angle Lintel", ok: r.ok, summary: `${r.angle.name} · ${f2(r.L)} ft span`,
      sections: [{ title: "Elevation", node: elevation(r) }, { title: "Checks", node: checksTable(r.checks) }, { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
