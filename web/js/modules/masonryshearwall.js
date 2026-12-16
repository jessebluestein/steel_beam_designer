// Masonry shear wall (in-plane), TMS 402-16 strength design.
import { h, f1, f2, f3, fmt } from "../core.js";
import { fields, card } from "../form.js";
import { banner, checksTable, stepsView, notesList, kv } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";
import { table } from "./slenderwall.js";
import { levelsCard, seismicCard, shearWallElevation, pmChart, baseTable } from "./concreteshearwall.js";

const SIZES = ["#3", "#4", "#5", "#6", "#7", "#8", "#9"];
const SPACINGS = [8, 16, 24, 32, 40, 48, 56, 64, 72, 80, 96, 120].map(v => [v, `${v} in`]);
const TYPES = { ordinary: "Ordinary reinforced", intermediate: "Intermediate reinforced", special: "Special reinforced" };

const sketch = r => shearWallElevation(r, { fill: r.section.grouting === "full" ? "#d6d3d1" : "#e7e5e4", courses: true,
  title: `${r.section.t_nominal} in CMU, ${r.section.grouting === "full" ? "fully grouted" : "partially grouted"}` });

const comboTable = r => {
  const cap = r.combos.some(c => c.Vcap !== null && c.Vcap !== undefined);
  return table(["Combination", "Pu (kip)", "Vu (kip)", "Mu/(Vu dv)", "Vnm (kip)", "φVn (kip)", "V ratio", ...(cap ? ["Shear at 1.25 Mn (kip)"] : []), "Mu (k-ft)", "φMn (k-ft)", "M ratio"],
    r.combos.map(c => [h("span", { title: c.ref }, Object.values(r.governing_combo).includes(c.name) ? h("b", {}, c.name) : c.name), f1(c.Pu), f1(c.Vu),
      c.MVd === null || c.MVd === undefined ? "–" : f2(c.MVd), f1(c.Vnm), f1(c.phiVn), h("b", {}, f2(c.shear_dcr)),
      ...(cap ? [c.Vcap === null || c.Vcap === undefined ? "–" : f1(c.Vcap)] : []), fmt(c.Mu, 0), fmt(c.phiMn, 0), h("b", {}, f2(c.flex_dcr))]));
};

export const masonryShearWall = simpleModule({
  id: "masonryshearwall", title: "Masonry shear wall", icon: "cmuwall", group: "Walls", endpoint: "/api/walls/masonry-shear",
  sub: "TMS 402-16 strength design: in-plane flexure with axial load by strain compatibility, shear with partial-grout factor, capacity design shear, maximum reinforcement and seismic prescriptive steel",
  defaults: () => ({ name: "MW-1", lw: 16, hw: "", hu: "", t_nominal: 8, grouting: "full", wall_type: "special", fm: 2000, fy: 60, wall_psf: "",
    v_size: "#5", v_spacing: 32, end_count: 2, end_size: "#5", h_size: "#5", h_spacing: 32, h_count: 1,
    levels: [{ h: 10, W: 8, E: 14, D: 30, L: 12, Lr: 0, S: 0 }, { h: 20, W: 6, E: 22, D: 22, L: 0, Lr: 8, S: 0 }],
    SDS: 1.0, rho: 1.0, self_weight: true, live_half: false }),
  inputs(s, ctx) {
    const on = () => ctx.changed(false);
    return [
      card("Wall", fields(s, [
        { key: "name", label: "Mark", type: "text" }, { key: "lw", label: "Length lw", type: "num", unit: "ft" },
        { key: "t_nominal", label: "CMU nominal thickness", type: "select", numeric: true, options: [[8, "8 in"], [10, "10 in"], [12, "12 in"]] },
        { key: "wall_type", label: "Shear wall type", type: "select", options: Object.entries(TYPES) },
        { key: "hw", label: "Height hw (blank = top level)", type: "num", unit: "ft", placeholder: "auto" },
        { key: "hu", label: "Unsupported height (blank = first level)", type: "num", unit: "ft", placeholder: "auto" },
        { key: "grouting", label: "Grouting", type: "seg", options: [["full", "Fully grouted"], ["partial", "Bar cells only"]], cls: "full" },
        { key: "wall_psf", label: "Wall weight (blank = table)", type: "num", unit: "psf", placeholder: "auto", cls: "full" },
      ], on)),
      card("Materials and reinforcement", fields(s, [
        { key: "fm", label: "f'm", type: "num", unit: "psi" }, { key: "fy", label: "fy", type: "num", unit: "ksi" },
        { key: "end_count", label: "End cells with a bar, each end", type: "num" }, { key: "end_size", label: "End bar", type: "select", options: SIZES },
        { key: "v_size", label: "Vertical web bar", type: "select", options: SIZES }, { key: "v_spacing", label: "Maximum spacing", type: "select", numeric: true, options: SPACINGS },
        { key: "h_size", label: "Horizontal bar", type: "select", options: SIZES }, { key: "h_spacing", label: "Spacing", type: "select", numeric: true, options: SPACINGS },
        { key: "h_count", label: "Bars per bond beam", type: "seg", numeric: true, options: [[1, "One"], [2, "Two"]], cls: "full" },
      ], on), { hint: "end bars sit 4 in from the wall end, then 8 in on centre" }),
      levelsCard(s, on),
      seismicCard(s, on),
    ];
  },
  payload: s => ({ ...s, h_count: Number(s.h_count) }),
  results(r, s) {
    const sec = r.section, gc = r.governing_combo;
    const gv = r.combos.find(c => c.name === gc.shear), gm = r.combos.find(c => c.name === gc.flexure);
    return [
      banner(r.ok, `${s.name}: ${sec.t_nominal} in CMU × ${fmt(sec.lw, 2)} ft`, `${r.governing} governs · ${TYPES[sec.wall_type]} · ${sec.end}, ${sec.vertical} · ${sec.horizontal}`, r.dcr),
      h("div", { class: "cols2" }, card("Elevation", sketch(r)),
        card("Interaction diagram", pmChart(r), { hint: "solid: φPn-φMn · dashed: nominal · points: load combinations" })),
      h("div", { class: "cols2" },
        card("Key results", kv([
          ["Shear: governing combination", gc.shear], ["Vu / φVn", `${f1(gv.Vu)} / ${f1(gv.phiVn)} kip`],
          ["Vnm / Vns / γg", `${f1(gv.Vnm)} / ${f1(gv.Vns)} kip / ${f2(sec.gamma_g)}`], ["Upper limit on Vn", `${f1(gv.Vn_limit)} kip`],
          ["Flexure: governing combination", gc.flexure], ["Pu / Mu", `${f1(gm.Pu)} kip / ${fmt(gm.Mu, 0)} k-ft`], ["φMn at Pu", `${fmt(gm.phiMn, 0)} k-ft`],
          ["φPn (h/r = " + f1(sec.slenderness) + ")", `${fmt(sec.phiPn_max, 0)} kip`], ["An / grouted length", `${fmt(sec.An, 0)} in² / ${fmt(sec.Lg, 0)} in`],
          ["ρv / ρh", `${fmt(100 * sec.rho_v, 3)}% / ${fmt(100 * sec.rho_h, 3)}%`], ["Ast (all vertical bars)", `${f2(sec.Ast)} in²`],
          ["Wall weight", `${f1(sec.wall_psf)} psf`]])),
        card("Base actions", baseTable(r), { hint: `self weight ${f1(r.base.self_weight)} kip is in the dead load` })),
      card("Strength checks", checksTable(r.checks)),
      card("Maximum reinforcement and prescriptive limits", checksTable(r.limits)),
      card("By load combination", comboTable(r)),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    const sec = r.section;
    printReport({ title: s.name, kind: "Masonry Shear Wall", ok: r.ok, code: "TMS 402-16 · ASCE 7-22",
      summary: `${sec.t_nominal} in CMU ${sec.grouting === "full" ? "fully grouted" : "partially grouted"} × ${fmt(sec.lw, 2)} ft, hw ${fmt(sec.hw, 2)} ft · ${TYPES[sec.wall_type]} · ${sec.end}, ${sec.vertical} · ${sec.horizontal} · ${r.governing} governs · max DCR ${f2(r.dcr)}`,
      foot: "Generated by Steel Designer. In-plane strength design per TMS 402-16 Chapter 9 and Section 7.3.2. The engineer of record is responsible for verifying inputs, assumptions and results.",
      sections: [{ title: "Elevation", node: sketch(r) }, { title: "Interaction diagram", node: pmChart(r) }, { title: "Base actions", node: baseTable(r) },
        { title: "Strength checks", node: checksTable(r.checks) }, { title: "Maximum reinforcement and prescriptive limits", node: checksTable(r.limits) },
        { title: "By load combination", node: comboTable(r) }, { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
