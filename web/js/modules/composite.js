// Composite beam (AISC 360-22 Chapter I): W-shape with studs under a slab on metal deck.
import { h, api, f0, f1, f2, icon, toast } from "../core.js";
import { fields, card } from "../form.js";
import { banner, dcrBars, checksTable, stepsView, notesList, stat } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

// Cross-section through the slab and beam, drawn to scale, with the PNA and the
// concrete compression block.
function section(r) {
  const b = r.beam, sl = r.slab, cp = r.composite, sd = r.studs;
  const W = 440, H = 300;
  const showB = Math.min(sl.b, Math.max(2.2 * b.d, 3 * b.bf, 30));
  const sc = Math.min((W - 60) / showB, (H - 50) / (b.d + sl.tc));
  const cx = W / 2, top = 18 + Math.max(0, (H - 40 - (b.d + sl.tc) * sc) / 2);
  const ts = top + sl.tc * sc;                      // top of steel
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${H}`, style: { maxHeight: "300px" } });
  const x0 = cx - showB * sc / 2, x1 = cx + showB * sc / 2;
  // slab
  if (sl.deck === "perpendicular" || sl.deck === "parallel") {
    const ytop = top + (sl.tc - sl.hr) * sc;
    svg.append(h("rect", { x: x0, y: top, width: x1 - x0, height: (sl.tc - sl.hr) * sc, fill: "#e2e8f0", stroke: "#94a3b8" }));
    // ribs (section cut, so ribs shown as trapezoids when deck is parallel; perpendicular = hatched band)
    if (sl.deck === "parallel") {
      const p = sl.pitch * sc, wr = sl.wr * sc;
      for (let x = cx - Math.floor((cx - x0) / p) * p; x < x1; x += p) {
        const a = Math.max(x0, x - wr / 2 - 4), c = Math.min(x1, x + wr / 2 + 4);
        if (c - a > 4) svg.append(h("path", { d: `M${a},${ytop} L${a + 4},${ts} L${c - 4},${ts} L${c},${ytop} Z`, fill: "#e2e8f0", stroke: "#94a3b8" }));
      }
    } else {
      svg.append(h("rect", { x: x0, y: ytop, width: x1 - x0, height: sl.hr * sc, fill: "url(#ribs)", stroke: "#94a3b8" }));
    }
    svg.append(h("path", { d: `M${x0},${ts} H${x1}`, stroke: "#64748b", "stroke-width": 1.5 }));
  } else {
    svg.append(h("rect", { x: x0, y: top, width: x1 - x0, height: sl.tc * sc, fill: "#e2e8f0", stroke: "#94a3b8" }));
  }
  svg.prepend(h("defs", {}, h("pattern", { id: "ribs", width: 8, height: 8, patternUnits: "userSpaceOnUse", patternTransform: "rotate(45)" },
    h("rect", { width: 8, height: 8, fill: "#eef2f7" }), h("path", { d: "M0 0v8", stroke: "#cbd5e1", "stroke-width": 3 }))));
  // compression block
  const a = Math.min(cp.a, sl.tc - sl.hr);
  svg.append(h("rect", { x: x0, y: top, width: x1 - x0, height: a * sc, fill: "rgba(37,99,235,.22)", stroke: "#2563eb", "stroke-dasharray": "4 3" }));
  // W shape
  const bf = b.bf * sc, tf = Math.max(2.5, b.tf * sc), d = b.d * sc, tw = Math.max(2.5, b.tw * sc);
  svg.append(h("path", { d: `M${cx - bf / 2},${ts} h${bf} v${tf} h${-(bf - tw) / 2} v${d - 2 * tf} h${(bf - tw) / 2} v${tf} h${-bf} v${-tf} h${(bf - tw) / 2} v${-(d - 2 * tf)} h${-(bf - tw) / 2} z`, fill: "#cbd5e1", stroke: "#334155", "stroke-width": 1.2 }));
  // studs
  const nRow = Math.max(1, sd.per_rib || 1);
  for (let i = 0; i < nRow; i++) {
    const xs = cx + (i - (nRow - 1) / 2) * Math.max(10, 3 * sd.dia * sc);
    const hs = sd.length * sc, ds = Math.max(3, sd.dia * sc);
    svg.append(h("rect", { x: xs - ds / 2, y: ts - hs, width: ds, height: hs, fill: "#475569" }));
    svg.append(h("rect", { x: xs - ds, y: ts - hs - 3, width: 2 * ds, height: 4, fill: "#475569" }));
  }
  // PNA line
  let yP;
  if (cp.pna === "in slab") yP = top + a * sc; else { const m = /([\d.]+) in below/.exec(cp.pna); yP = ts + (m ? Number(m[1]) : 0) * sc; }
  svg.append(h("path", { d: `M${x0 - 6},${yP} H${x1 + 6}`, stroke: "#dc2626", "stroke-width": 1.4, "stroke-dasharray": "6 4" }));
  svg.append(h("text", { x: x1 + 4, y: yP - 4, "text-anchor": "end", "font-size": 11, fill: "#dc2626", "font-weight": 700 }, "PNA"));
  // labels
  svg.append(h("text", { x: x0 + 4, y: top + a * sc / 2 + 4, "font-size": 11, fill: "#1d4ed8", "font-weight": 600 }, `a = ${f2(cp.a)}"`));
  svg.append(h("text", { x: cx + bf / 2 + 8, y: ts + d / 2, "font-size": 12, "font-weight": 700, fill: "#0f172a" }, b.name));
  svg.append(h("text", { x: cx + bf / 2 + 8, y: ts + d / 2 + 15, "font-size": 11, fill: "#475569" }, `${b.grade}`));
  svg.append(h("text", { x: cx, y: H - 6, "text-anchor": "middle", "font-size": 11, fill: "#475569" },
    `b_eff = ${f1(sl.b)}"${sl.b > showB + 0.1 ? " (shown cut)" : ""} · ${sd.n} studs ${sd.dia_frac}" ⌀ · ΣQn ${f0(sd.sumQn)} k`));
  // slab dimension
  svg.append(h("path", { d: `M${x0 - 14},${top} V${ts} M${x0 - 18},${top} h8 M${x0 - 18},${ts} h8`, stroke: "#64748b" }));
  svg.append(h("text", { x: x0 - 18, y: (top + ts) / 2 + 4, "text-anchor": "end", "font-size": 11, fill: "#475569" }, `${f2(sl.tc)}"`));
  return svg;
}

const DECKS = [["perpendicular", "⟂ to beam"], ["parallel", "∥ to beam"], ["none", "None (solid)"]];

export default simpleModule({
  id: "composite", title: "Composite beam", icon: "composite", group: "Members", endpoint: "/api/composite/analyze",
  sub: "Simple-span W-shape with headed studs under a slab on metal deck (AISC 360-22 Chapter I)",
  defaults: () => ({
    name: "CB-1", shape: "W18x35", grade: "A992", L: 30, spacing: 10,
    slab: { tc: 6.25, hr: 3, wr: 6, pitch: 12, deck: "perpendicular", fc: 3, wc: 110, deck_psf: 2 },
    studs: { dia: 0.75, Fu: 65, per_rib: 1, position: "weak", n: 20, length: 5 },
    loads: { sdl: 15, live: 100, const_live: 20, line_dead: 0, line_live: 0 },
    camber: "auto", limits: { live: 360, total: 240 }, Lb_const: 0,
  }),
  inputs(s, ctx) {
    const on = () => ctx.changed(false);
    const size = async () => {
      try {
        const list = await api("/api/composite/design", { model: s, count: 8 });
        ctx.setExtra(card("Lightest beams with minimum studs", list.length ? h("div", { class: "opt-list" }, list.map(o => h("div", { class: "opt", onclick: () => { s.shape = o.shape; s.studs.n = o.studs; ctx.setExtra(null); ctx.changed(true); } },
          h("b", {}, `${o.shape} (${o.studs})`), h("span", { class: "m" }, `${f0(o.pct)} % composite · camber ${o.camber ? f2(o.camber) + '"' : "none"} · DCR ${f2(o.max_dcr)} · ${o.governing}`), h("span", { class: "btn sm" }, "Use")))) : h("div", { class: "help" }, "No W-shape works with the studs that fit. Check the slab, loads or span."),
          { hint: "Ranked by steel weight plus 10 lb per stud", right: [h("button", { class: "btn sm ghost", onclick: () => ctx.setExtra(null) }, "Close")] }));
      } catch (e) { toast(e.message); }
    };
    const deck = s.slab.deck;
    return [
      card("Beam", fields(s, [
        { key: "name", label: "Mark", type: "text" },
        { key: "shape", label: "W-shape", type: "shape", families: ["W"] },
        { key: "grade", label: "Steel", type: "select", options: ["A992", "A572 Gr. 50", "A36"] },
        { key: "L", label: "Span", type: "num", unit: "ft" },
        { key: "spacing", label: "Beam spacing", type: "num", unit: "ft" },
        { key: "Lb_const", label: "Lb, construction", type: "num", unit: "ft", help: "0 = deck braces the top flange while the concrete is wet" },
      ], on, 3), { right: [h("button", { class: "btn sm primary", onclick: size }, icon("bolt"), "Size it")] }),
      card("Slab and deck", h("div", {}, fields(s, [
        { key: "slab.deck", label: "Deck", type: "select", options: DECKS },
        { key: "slab.tc", label: "Total slab thickness", type: "num", unit: "in" },
        { key: "slab.hr", label: "Rib height hr", type: "num", unit: "in", show: () => deck !== "none" },
        { key: "slab.wr", label: "Avg rib width wr", type: "num", unit: "in", show: () => deck !== "none" },
        { key: "slab.pitch", label: "Rib pitch", type: "num", unit: "in", show: () => deck !== "none" },
        { key: "slab.deck_psf", label: "Deck weight", type: "num", unit: "psf", show: () => deck !== "none" },
        { key: "slab.fc", label: "f'c", type: "num", unit: "ksi" },
        { key: "slab.wc", label: "Concrete weight", type: "select", options: [[145, "NW 145 pcf"], [115, "LW 115 pcf"], [110, "LW 110 pcf"]], numeric: true },
      ], (k) => k === "slab.deck" ? ctx.changed(true) : on(), 3))),
      card("Studs", fields(s, [
        { key: "studs.n", label: "Studs on the span", type: "num", help: "Total along the full span; half on each side of midspan" },
        { key: "studs.dia", label: "Diameter", type: "select", options: [[0.5, "1/2\""], [0.625, "5/8\""], [0.75, "3/4\""], [0.875, "7/8\""]], numeric: true },
        { key: "studs.length", label: "Length after welding", type: "num", unit: "in" },
        { key: "studs.per_rib", label: "Studs per rib", type: "select", options: [1, 2, 3], numeric: true, show: () => deck === "perpendicular" },
        { key: "studs.position", label: "Position in rib", type: "select", options: [["weak", "Weak"], ["strong", "Strong"]], help: "Weak: e mid-ht < 2 in (Rp = 0.6). Strong: e mid-ht ≥ 2 in (Rp = 0.75)", show: () => deck === "perpendicular" },
        { key: "studs.Fu", label: "Stud Fu", type: "num", unit: "ksi" },
      ], on, 3)),
      card("Loads", fields(s, [
        { key: "loads.sdl", label: "Superimposed dead", type: "num", unit: "psf" },
        { key: "loads.live", label: "Live", type: "num", unit: "psf" },
        { key: "loads.const_live", label: "Construction live", type: "num", unit: "psf" },
        { key: "loads.line_dead", label: "Extra dead (line)", type: "num", unit: "klf" },
        { key: "loads.line_live", label: "Extra live (line)", type: "num", unit: "klf" },
        { key: "camber", label: "Camber", type: "text", unit: "in", placeholder: "auto" },
        { key: "limits.live", label: "Live limit L/", type: "num" },
        { key: "limits.total", label: "Total limit L/", type: "num" },
      ], on, 3), { hint: "Slab and beam self weight are added automatically" }),
    ];
  },
  results(r, s) {
    const cp = r.composite, dl = r.deflection, dm = r.demand;
    const cam = dl.camber ? `c = ${f2(dl.camber)}"` : "no camber";
    return [
      banner(r.ok, `${s.name}: ${r.beam.name} (${r.studs.n}) ${cam}`, `${f1(r.L)} ft span · ${f1(r.spacing)} ft spacing · ${f0(cp.pct)} % composite · governing: ${r.governing}`, r.max_dcr),
      card("Key results", h("div", { class: "stat-row", style: { gridTemplateColumns: "repeat(3, 1fr)" } },
        stat("Mu", f1(dm.Mu), `φMn ${f1(cp.phiMn)} kip-ft`),
        stat("Mu construction", f1(dm.Mu_const), `φMn steel ${f1(cp.phiMn_steel)}`),
        stat("ΣQn", f0(r.studs.sumQn), `Qn ${f2(r.studs.Qn)} k/stud`),
        stat("Δ live", `${f2(dl.live)}"`, `limit ${f2(dl.lim_live)}"`),
        stat("Δ wet concrete", `${f2(dl.wet)}"`, cam),
        stat("ILB", f0(cp.ILB), `Is ${f0(r.beam.Ix)} in⁴`))),
      h("div", { class: "cols2" }, card("Section", section(r)), card("Demand / capacity", dcrBars(r.checks.filter(c => c.dcr !== null).map(c => [c.name, c.dcr])))),
      card("Checks", checksTable(r.checks)),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Composite Beam", ok: r.ok,
      summary: `${r.beam.name} (${r.studs.n}) ${r.deflection.camber ? "c=" + f2(r.deflection.camber) + '"' : ""} · L = ${f1(r.L)} ft · ${f0(r.composite.pct)} % composite`,
      sections: [{ title: "Section", node: section(r) }, { title: "Design checks (AISC 360-22 Chapter I)", node: checksTable(r.checks) },
        { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
