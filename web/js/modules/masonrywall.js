// Reinforced masonry wall, out-of-plane, TMS 402-16 strength design Section 9.3.5.
import { h, f1, f2, f3, fmt } from "../core.js";
import { fields, card } from "../form.js";
import { banner, checksTable, stepsView, notesList, kv } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";
import { table, wallElevation, loadCards } from "./slenderwall.js";

const SIZES = ["#3", "#4", "#5", "#6", "#7", "#8", "#9"];
const SPACINGS = [8, 16, 24, 32, 40, 48, 56, 64, 72, 96].map(v => [v, `${v} in`]);

const elevation = (r, s) => wallElevation(r, s, { fill: "#e7e5e4", courses: true, hLabel: "h",
  title: `${r.section.t_nominal} in CMU, ${r.section.grouting === "full" ? "fully grouted" : "partially grouted"}` });

// Plan of one foot-plus of wall at the bar spacing: face shells, grouted cells and bars, to scale.
function planSketch(r) {
  const sec = r.section, sp = sec.spacing, len = Math.max(32, Math.min(sp * 2, 96)), W = 340, pad = 22;
  const sc = (W - 2 * pad) / len, t = sec.t * sc, H = t + 58, y0 = 22;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${H}`, style: { maxHeight: "150px" } });
  svg.append(h("rect", { x: pad, y: y0, width: len * sc, height: t, fill: "#e7e5e4", stroke: "#57534e", "stroke-width": 1.3 }));
  const full = sec.grouting === "full", fs = sec.tfs * sc;
  for (let x = 0; x < len - 1e-6; x += 8) {
    const hasBar = Math.abs((x / sp) - Math.round(x / sp)) < 1e-6, grouted = full || hasBar;
    svg.append(h("rect", { x: pad + (x + 1.1) * sc, y: y0 + fs, width: 5.8 * sc, height: t - 2 * fs, rx: 2, fill: grouted ? "#a8a29e" : "#fff", stroke: "#78716c", "stroke-width": 0.8 }));
    if (hasBar) svg.append(h("circle", { cx: pad + (x + 4) * sc, cy: y0 + t / 2, r: 3.2, fill: "#1d4ed8" }));
  }
  svg.append(h("text", { x: W / 2, y: 13, "text-anchor": "middle", "font-size": 11.5, fill: "#334155", "font-weight": 600 }, `Plan: ${sec.bars}, t = ${fmt(sec.t, 3)} in, face shell ${fmt(sec.tfs, 2)} in`));
  svg.append(h("text", { x: W / 2, y: y0 + t + 18, "text-anchor": "middle", "font-size": 11, fill: "#57534e" }, full ? "all cells grouted" : "grey cells grouted, white cells open"));
  return svg;
}

const comboTable = r => table(["Combination", "Pu (kip/ft)", "Pu/An (psi)", "First-order M (k-ft)", "c (in)", "Icr (in⁴)", "δu (in)", "Mu (k-ft)", "φMn (k-ft)", "Mu/φMn", "Roof reaction (plf)"],
  r.combos.map(c => [h("span", { title: c.ref }, c.name === r.governing_combo ? h("b", {}, c.name) : c.name), f2(c.Pu), f1(c.stress), f2(c.Mu0), f2(c.c), f1(c.Icr),
    c.stable ? f3(c.delta_u) : "–", c.stable ? `${f2(c.Mu)}${c.cracked ? "" : " (uncracked)"}` : "unstable", f2(c.phiMn), h("b", {}, c.stable ? f2(c.dcr) : "NG"), fmt(c.R_roof, 0)]));
const serviceTable = r => table(["Service loads", "Ps (kip/ft)", "First-order M (k-ft)", "Mser (k-ft)", "State", "δs (in)", "0.007 h (in)"],
  r.service.map(x => [x.name, f2(x.Ps), f2(x.Ms0), x.converged ? f2(x.Mser) : "–", x.cracked ? "cracked" : "uncracked", x.converged ? h("b", {}, f3(x.delta_s)) : "no solution", f2(x.limit)]));

export const masonryWall = simpleModule({
  id: "masonrywall", title: "Masonry wall", icon: "cmuwall", group: "Walls", endpoint: "/api/walls/masonry",
  sub: "TMS 402-16 Section 9.3.5: reinforced CMU wall out-of-plane, second-order moment, φMn with axial load, axial stress limit, maximum reinforcement and service deflection",
  defaults: () => ({ name: "MW-1", lc: 24, parapet: 3, t_nominal: 8, grouting: "full", fm: 2000, fy: 60, mortar: "PCL_MS", bar_size: "#5", bar_spacing: 16, wall_psf: "",
    method: "second_order", PD: 400, PLr: 300, PL: 0, PS: 0, ecc: 3, live_half: false, wind: 30, seismic_mode: "computed", SDS: 1.0, Ie: 1.0, seismic: 30,
    parapet_relief: false, wind_service: 0.6, seismic_service: 0.7, live_service: 0.5 }),
  inputs(s, ctx) {
    const on = () => ctx.changed(false), redraw = () => ctx.changed(true);
    return [
      card("Wall", fields(s, [
        { key: "name", label: "Mark", type: "text" }, { key: "t_nominal", label: "CMU nominal thickness", type: "select", numeric: true, options: [6, 8, 10, 12].map(v => [v, `${v} in`]) },
        { key: "lc", label: "Height between supports h", type: "num", unit: "ft" }, { key: "parapet", label: "Parapet above the roof", type: "num", unit: "ft" },
        { key: "grouting", label: "Grouting", type: "seg", options: [["full", "Fully grouted"], ["partial", "Bar cells only"]], cls: "full" },
        { key: "wall_psf", label: "Wall weight (blank = table)", type: "num", unit: "psf", placeholder: "auto", cls: "full" },
      ], redraw)),
      card("Materials and reinforcement", fields(s, [
        { key: "fm", label: "f'm", type: "num", unit: "psi" }, { key: "fy", label: "fy", type: "num", unit: "ksi" },
        { key: "mortar", label: "Mortar", type: "select", cls: "full", options: [["PCL_MS", "Type M or S, portland cement-lime or mortar cement"], ["PCL_N", "Type N, portland cement-lime or mortar cement"],
          ["MC_MS", "Type M or S, masonry cement"], ["MC_N", "Type N, masonry cement"]] },
        { key: "bar_size", label: "Vertical bar at the centre", type: "select", options: SIZES }, { key: "bar_spacing", label: "Spacing", type: "select", numeric: true, options: SPACINGS },
        { key: "method", label: "Second-order method", type: "seg", options: [["second_order", "9.3.5.4.2 deflection"], ["magnifier", "9.3.5.4.3 magnifier"]], cls: "full" },
      ], on)),
      ...loadCards(s, on, redraw),
    ];
  },
  results(r, s) {
    const sec = r.section, g = r.combos.find(c => c.name === r.governing_combo);
    return [
      banner(r.ok, `${s.name}: ${sec.t_nominal} in CMU, ${sec.bars}`, `${r.governing} governs · ${r.governing_combo} · h/t = ${f1(sec.h_over_t)} · ${f1(sec.wall_psf)} psf`, r.dcr),
      h("div", { class: "cols2" }, card("Elevation", [elevation(r, s), planSketch(r)]),
        card("Key results", kv([["Governing combination", r.governing_combo],
          ["Pu at mid-height", `${f2(g.Pu)} kip/ft`], ["First-order M / Mu", `${f2(g.Mu0)} / ${g.stable ? f2(g.Mu) : "unstable"} k-ft`],
          ["φMn / Mcr", `${f2(g.phiMn)} / ${f2(sec.Mcr)} k-ft`], ["As / As,max", `${f3(sec.As)} / ${f3(sec.As_max)} in²/ft`],
          ["An / In / Sn", `${f1(sec.An)} in² / ${f1(sec.In)} in⁴ / ${f1(sec.Sn)} in³`], ["Icr (governing)", `${f1(g.Icr)} in⁴`],
          ["Em / n / fr", `${fmt(sec.Em, 0)} ksi / ${f1(sec.n)} / ${fmt(sec.fr, 0)} psi`],
          ["Axial stress limit", `${fmt(sec.stress_limit, 0)} psi`],
          ["Out-of-plane pressure W / E", `${f1(r.loads.wind)} / ${f1(r.loads.seismic)} psf`],
          ["Roof reaction (factored)", `${fmt(r.reactions.roof, 0)} plf, ${r.reactions.roof_combo}`],
          ["Base reaction (factored)", `${fmt(r.reactions.base, 0)} plf`]]))),
      card("Strength and deflection checks", checksTable(r.checks)),
      card("Reinforcement limits", checksTable(r.limits)),
      card("By load combination", comboTable(r), { hint: "per foot of wall" }),
      card("Service deflection", serviceTable(r)),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Masonry Wall, Out-of-Plane", ok: r.ok, code: "TMS 402-16 · ASCE 7-22",
      summary: `${r.section.t_nominal} in CMU ${r.section.grouting === "full" ? "fully grouted" : "partially grouted"} · h ${fmt(r.geometry.lc, 2)} ft · ${r.section.bars} · ${r.governing_combo} · max DCR ${f2(r.dcr)}`,
      foot: "Generated by Steel Designer. Strength design per TMS 402-16 Section 9.3.5. The engineer of record is responsible for verifying inputs, assumptions and results.",
      sections: [{ title: "Elevation", node: elevation(r, s) }, { title: "Plan", node: planSketch(r) }, { title: "Checks", node: checksTable(r.checks) }, { title: "Reinforcement limits", node: checksTable(r.limits) },
        { title: "By load combination", node: comboTable(r) }, { title: "Service deflection", node: serviceTable(r) },
        { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
