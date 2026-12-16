// Floor vibration from walking, AISC Design Guide 11 (2nd Ed.), Chapter 4.
import { h, f0, f1, f2, f3 } from "../core.js";
import { fields, card } from "../form.js";
import { banner, checksTable, stepsView, notesList, stat, xyChart } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

const OCC = [["office", "Office / residence"], ["mall", "Shopping mall"], ["footbridge_in", "Indoor footbridge"], ["footbridge_out", "Outdoor footbridge"]];
const DEF_OCC = { office: [0.03, 0.5], mall: [0.02, 1.5], footbridge_in: [0.01, 1.5], footbridge_out: [0.01, 5] };

function chart(r) {
  const lim = r.curve.map(p => [p.f, r.ao]);
  return xyChart({
    curves: [{ pts: r.curve.map(p => [p.f, p.ap]), color: "#2563eb", fill: true }, { pts: lim, color: "#dc2626", dash: "6 4" }],
    points: [{ x: r.fn, y: r.ap, label: `${f2(r.fn)} Hz, ${f3(r.ap)} %g`, color: r.ok ? "#16a34a" : "#dc2626", r: 5 }],
    xLabel: "Natural frequency fn (Hz)", yLabel: "ap/g (%)", height: 280, yDec: 2, xMin: 2,
  });
}

function bay(r) {
  const W = 360, H = 220, b = r.beam, g = r.girder;
  const Lj = b.L, Lg = g ? g.L : Math.max(20, b.L);
  const sc = Math.min((W - 80) / Lg, (H - 70) / Lj);
  const x0 = (W - Lg * sc) / 2, y0 = 30, w = Lg * sc, hgt = Lj * sc;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${H}` });
  svg.append(h("rect", { x: x0, y: y0, width: w, height: hgt, fill: "#f8fafc", stroke: "#cbd5e1" }));
  const S = r.S || 10;
  for (let x = 0; x <= Lg + 1e-6; x += S) svg.append(h("line", { x1: x0 + x * sc, x2: x0 + x * sc, y1: y0, y2: y0 + hgt, stroke: "#2563eb", "stroke-width": 2 }));
  for (const y of [y0, y0 + hgt]) svg.append(h("line", { x1: x0, x2: x0 + w, y1: y, y2: y, stroke: g ? "#0f172a" : "#94a3b8", "stroke-width": g ? 4 : 2, "stroke-dasharray": g ? null : "6 4" }));
  svg.append(h("text", { x: x0 + w / 2, y: y0 - 10, "text-anchor": "middle", "font-size": 12, "font-weight": 700, fill: "#0f172a" }, g ? `${g.name} girders, ${f0(Lg)} ft` : "walls / rigid supports"));
  svg.append(h("text", { x: x0 + w + 6, y: y0 + hgt / 2, "font-size": 12, fill: "#1d4ed8", "font-weight": 700, transform: `rotate(90 ${x0 + w + 6} ${y0 + hgt / 2})`, "text-anchor": "middle" }, `${b.name} @ ${f1(S)} ft, ${f0(Lj)} ft`));
  svg.append(h("text", { x: x0 + w / 2, y: y0 + hgt + 22, "text-anchor": "middle", "font-size": 12, fill: "#475569" }, `fn ${f2(r.fn)} Hz · W ${f0(r.W)} kip · β ${r.beta}`));
  return svg;
}

export default simpleModule({
  id: "vibration", title: "Floor vibration", icon: "wave", group: "Members", endpoint: "/api/vibration",
  sub: "Walking excitation of a composite floor bay (AISC Design Guide 11, 2nd Ed., Chapter 4)",
  defaults: () => ({ name: "Typ. bay", beam: "W18x35", Lj: 30, S: 10, girder: "W24x55", Lg: 30,
    slab: { tc: 6.25, hr: 3, deck: "perpendicular", fc: 4, wc: 110, deck_psf: 2 },
    sdl: 4, live: 11, occupancy: "office", beta: 0.03, ao: 0.5, Cj: 2.0, Cg: 1.6, floor_width: 90, floor_length: 90 }),
  inputs(s, ctx) {
    const on = (k) => {
      if (k === "occupancy") { [s.beta, s.ao] = DEF_OCC[s.occupancy]; return ctx.changed(true); }
      ctx.changed(false);
    };
    return [
      card("Framing", fields(s, [
        { key: "name", label: "Mark", type: "text" },
        { key: "beam", label: "Beams (joists)", type: "shape", families: ["W"] },
        { key: "Lj", label: "Beam span", type: "num", unit: "ft" }, { key: "S", label: "Beam spacing", type: "num", unit: "ft" },
        { key: "girder", label: "Girders", type: "shape", families: ["W"], help: "Leave blank for beams on walls" },
        { key: "Lg", label: "Girder span", type: "num", unit: "ft" },
      ], on)),
      card("Slab", fields(s, [
        { key: "slab.tc", label: "Total thickness", type: "num", unit: "in" },
        { key: "slab.hr", label: "Deck rib height", type: "num", unit: "in" },
        { key: "slab.deck", label: "Deck vs beams", type: "select", options: [["perpendicular", "⟂ to beams"], ["parallel", "∥ to beams"], ["none", "None (solid)"]] },
        { key: "slab.fc", label: "f'c", type: "num", unit: "ksi" },
        { key: "slab.wc", label: "Concrete", type: "select", options: [[145, "NW 145 pcf"], [115, "LW 115 pcf"], [110, "LW 110 pcf"]], numeric: true },
        { key: "slab.deck_psf", label: "Deck weight", type: "num", unit: "psf" },
      ], on, 3)),
      card("Service loads & criteria", fields(s, [
        { key: "sdl", label: "SDL present", type: "num", unit: "psf" },
        { key: "live", label: "Live present", type: "num", unit: "psf" },
        { key: "occupancy", label: "Occupancy", type: "select", options: OCC },
        { key: "beta", label: "Damping β", type: "num" },
        { key: "ao", label: "Limit ao/g", type: "num", unit: "%" },
        { key: "Cj", label: "Cj (2.0 interior, 1.0 edge)", type: "num" },
        { key: "Cg", label: "Cg (1.6 / 1.8)", type: "num", help: "1.6 when beams frame into the girder web (clip angles, shear tabs); 1.8 for joist seats on the girder flange" },
        { key: "floor_width", label: "Floor width ⟂ beams", type: "num", unit: "ft" },
        { key: "floor_length", label: "Floor length ∥ beams", type: "num", unit: "ft" },
      ], on, 3), { hint: "Loads actually present, not design loads" }),
    ];
  },
  payload: s => ({ ...s, girder: s.girder || null }),
  results(r, s) {
    r.S = s.S;
    const g = r.girder;
    return [
      banner(r.ok, `${s.name}: ap/g = ${f3(r.ap)} % ≤ ${r.ao} %`, `fn = ${f2(r.fn)} Hz · effective weight W = ${f0(r.W)} kip · w = ${f1(r.w_psf)} psf`, r.max_dcr),
      card("Key results", h("div", { class: "stat-row", style: { gridTemplateColumns: "repeat(3, 1fr)" } },
        stat("Beam mode", `${f2(r.beam.f)} Hz`, `Δj ${f3(r.beam.defl)}" · Bj ${f1(r.beam.B)} ft`),
        stat("Girder mode", g ? `${f2(g.f)} Hz` : "—", g ? `Δg ${f3(g.defl)}" · Bg ${f1(g.B)} ft` : "rigid supports"),
        stat("Combined fn", `${f2(r.fn)} Hz`, `W ${f0(r.W)} kip`))),
      h("div", { class: "cols2" }, card("Acceleration vs frequency", chart(r), { hint: "same W and β" }), card("Bay", bay(r))),
      card("Checks", checksTable(r.checks)),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    r.S = s.S;
    printReport({ title: s.name, kind: "Floor Vibration (DG11)", ok: r.ok, summary: `${r.beam.name} @ ${s.S} ft, ${s.Lj} ft · ${r.girder ? r.girder.name + " girders" : "no girders"} · fn ${f2(r.fn)} Hz`,
      sections: [{ title: "Bay", node: bay(r) }, { title: "Acceleration vs frequency", node: chart(r) }, { title: "Checks", node: checksTable(r.checks) },
        { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
