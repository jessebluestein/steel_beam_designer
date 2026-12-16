// ASCE 7-22 lateral loads: seismic base shear (ELF) and wind MWFRS (Directional Procedure).
import { h, api, f1, f2, f3, fmt } from "../core.js";
import { fields, card, rowTable } from "../form.js";
import { banner, stepsView, notesList, stat, kv } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

let META = null;
const metaReady = api("/api/loads/seismic/meta").then(m => { META = m; }).catch(() => {});

// Building elevation with a force arrow at each level; bars scaled to the largest force.
function forceElevation(levels, { key = "Fx", zkey = "h", unit = "k", title = "" } = {}) {
  const lv = levels.slice().sort((a, b) => a[zkey] - b[zkey]);
  const H = lv[lv.length - 1][zkey], W = 380, Ht = 280, x0 = 150, bw = 100, y0 = 250, sc = 205 / H;
  const fmax = Math.max(1e-9, ...lv.map(l => Math.abs(l[key])));
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${Ht}`, style: { maxHeight: "320px" } });
  svg.append(h("rect", { x: x0, y: y0 - H * sc, width: bw, height: H * sc, fill: "#f1f5f9", stroke: "#475569", "stroke-width": 1.5 }));
  svg.append(h("line", { x1: 30, x2: W - 30, y1: y0, y2: y0, stroke: "#475569", "stroke-width": 2 }));
  for (const l of lv) {
    const y = y0 - l[zkey] * sc, len = 18 + 60 * Math.abs(l[key]) / fmax;
    svg.append(h("line", { x1: x0, x2: x0 + bw, y1: y, y2: y, stroke: "#475569", "stroke-width": 2.5 }));
    svg.append(h("path", { d: `M${x0 - len - 6},${y} H${x0 - 6} m-8,-5 l8,5 l-8,5`, stroke: "#dc2626", fill: "none", "stroke-width": 2 }));
    svg.append(h("text", { x: x0 - len - 10, y: y + 4, "text-anchor": "end", "font-size": 13, fill: "#b91c1c", "font-weight": 600 }, `${f1(l[key])} ${unit}`));
    svg.append(h("text", { x: x0 + bw + 8, y: y + 4, "font-size": 12, fill: "#475569" }, `${l.name} · ${f1(l[zkey])} ft`));
  }
  if (title) svg.append(h("text", { x: W / 2, y: 16, "text-anchor": "middle", "font-size": 12, fill: "#0f172a", "font-weight": 600 }, title));
  return svg;
}

function table(heads, rows) {
  return h("div", { class: "scroll-x" }, h("table", { class: "data" },
    h("thead", {}, h("tr", {}, heads.map((t, i) => h("th", { class: i ? "num" : "" }, t)))),
    h("tbody", {}, rows.map(r => h("tr", {}, r.map((c, i) => h("td", { class: i ? "num" : "" }, c)))))));
}

// ------------------------------------------------------------------ seismic
const seisLevels = r => table(["Level", "hx (ft)", "wx (k)", "wx hx^k", "Cvx", "Fx (k)", "Story shear Vx (k)", "Overturning (k-ft)", "Diaphragm Fpx (k)"],
  r.levels.map(l => [l.name, f1(l.h), fmt(l.w, 1), fmt(l.whk, 0), f3(l.Cvx), h("b", {}, f2(l.Fx)), f2(l.Vx), fmt(l.M_ot, 0), f2(l.Fpx)]));

export const seismic = simpleModule({
  id: "seismic", title: "Seismic base shear", icon: "quake", group: "Loads", endpoint: "/api/loads/seismic",
  sub: "ASCE 7-22 Equivalent Lateral Force: Cs, base shear, vertical distribution, diaphragm forces, Seismic Design Category",
  defaults: () => ({ name: "Seismic", SDS: 1.0, SD1: 0.6, S1: 0.6, TL: 8, risk: "II", system: "wood_wsp_bearing", R: 6.5, omega0: 3, Cd: 4,
    period_type: "other", T: "", levels: [{ name: "Roof", h: 20, w: 80 }, { name: "2nd floor", h: 10, w: 100 }] }),
  inputs(s, ctx) {
    const on = () => ctx.changed(false), redraw = () => ctx.changed(true);
    if (!META) metaReady.then(() => ctx.changed(true));
    const sys = META ? META.systems.map(x => [x.key, x.label + (x.R ? ` · R ${x.R}` : "")]) : [[s.system, s.system]];
    const per = META ? META.period_types.map(x => [x.key, `${x.label} (Ct ${x.Ct}, x ${x.x})`]) : [[s.period_type, s.period_type]];
    return [
      card("Site", fields(s, [
        { key: "name", label: "Mark", type: "text", cls: "full" },
        { key: "SDS", label: "SDS", type: "num", unit: "g" }, { key: "SD1", label: "SD1", type: "num", unit: "g" },
        { key: "S1", label: "S1", type: "num", unit: "g" }, { key: "TL", label: "TL", type: "num", unit: "s" },
        { key: "risk", label: "Risk category", type: "seg", options: ["I", "II", "III", "IV"], cls: "full" },
      ], on), { hint: "design values from the ASCE 7 Hazard Tool" }),
      card("Structural system", fields(s, [
        { key: "system", label: "Seismic force-resisting system", type: "select", options: sys, cls: "full" },
        { key: "R", label: "R", type: "num", show: x => x.system === "custom" },
        { key: "omega0", label: "Ω0", type: "num", show: x => x.system === "custom" },
        { key: "Cd", label: "Cd", type: "num", show: x => x.system === "custom" },
        { key: "period_type", label: "Structure type for Ta", type: "select", options: per, cls: "full" },
        { key: "T", label: "Calculated period T (optional)", type: "num", unit: "s", cls: "full" },
      ], redraw)),
      card("Levels", rowTable(s.levels, [
        { key: "name", label: "Level", type: "text" },
        { key: "h", label: "Height above base (ft)", type: "num" },
        { key: "w", label: "Seismic weight (kip)", type: "num" },
      ], on, { addLabel: "Level", newRow: rows => ({ name: `Level ${rows.length + 1}`, h: (Math.max(0, ...rows.map(r => Number(r.h) || 0))) + 10, w: 100 }) }),
      { hint: "effective seismic weight per 12.7.2" }),
    ];
  },
  results(r, s) {
    return [
      banner(true, `${s.name}: V = ${f1(r.V)} kip`, `Cs = ${fmt(r.Cs, 4)} (${r.Cs_governs}) · W = ${fmt(r.W, 1)} kip · Seismic Design Category ${r.sdc}`, 0, "Cs", { badge: "ASCE 7-22", value: fmt(r.Cs, 3) }),
      card("Key results", h("div", { class: "stat-row", style: { gridTemplateColumns: "repeat(4, 1fr)" } },
        stat("Base shear V", f1(r.V), `kip · ASD 0.7V = ${f1(r.V_asd)}`), stat("Period T", f3(r.T), `s · Ta = ${f3(r.Ta)}`),
        stat("R / Ω0 / Cd", `${r.R} / ${r.omega0} / ${r.Cd}`, `Ie = ${r.Ie}`), stat("Base overturning", fmt(r.M_base, 0), "kip-ft"))),
      h("div", { class: "cols2" }, card("Story forces", forceElevation(r.levels)),
        card("Response coefficient", kv([["Cs = SDS / (R/Ie)", fmt(r.Cs_eq, 4)], ["Upper limit", fmt(r.Cs_max, 4)], ["Minimum", fmt(r.Cs_min, 4)], ["Cs used", fmt(r.Cs, 4)],
          ["Distribution exponent k", f2(r.k)], ["Vertical effect Ev", `${f2(r.Ev_factor)} D`], ["Seismic Design Category", r.sdc]]))),
      card("Vertical distribution", seisLevels(r)),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Seismic Base Shear", ok: true, code: "ASCE 7-22 Section 12.8",
      summary: `V = ${f1(r.V)} kip · Cs = ${fmt(r.Cs, 4)} · SDC ${r.sdc} · ${r.system_label}`,
      foot: "Generated by Steel Designer. Equivalent Lateral Force procedure, ASCE 7-22 Section 12.8. The engineer of record is responsible for verifying inputs, assumptions and results.",
      sections: [{ title: "Story forces", node: forceElevation(r.levels) }, { title: "Vertical distribution", node: seisLevels(r) },
        { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});

// ------------------------------------------------------------------ wind
const windSurfaces = r => table(["Surface", "q (psf)", "Cp", "q Kd G Cp (psf)", "with +GCpi (psf)", "with −GCpi (psf)"],
  r.surfaces.map(x => [h("span", {}, x.surface, x.note ? h("div", { class: "ref" }, x.note) : null), f1(x.q), f2(x.Cp), f1(x.p_ext), f1(x.p_pos_int), f1(x.p_neg_int)]));
const windProfile = r => table(["z (ft)", "Kz", "qz (psf)", "Windward wall (psf)", "Windward + leeward (psf)"],
  r.profile.map(x => [f1(x.z), f3(x.Kz), f1(x.qz), f1(x.p_ww), f1(x.p_net)]));
const windLevels = r => table(["Level", "z (ft)", "Tributary height (ft)", "Force (k)", "Minimum 27.1.5 (k)", "Design F (k)", "Story shear (k)"],
  r.levels.map(l => [l.name, f1(l.z), `${f1(l.trib_from)}–${f1(l.trib_to)}`, f2(l.F), f2(l.F_min), h("b", {}, f2(l.F_design)), f2(l.V)]));

export const wind = simpleModule({
  id: "wind", title: "Wind loads", icon: "wind", group: "Loads", endpoint: "/api/loads/wind",
  sub: "ASCE 7-22 Directional Procedure for the main wind force resisting system: velocity pressure, wall and roof pressures, story forces",
  defaults: () => ({ name: "Wind", V: 95, exposure: "C", Kzt: 1.0, Kd: 0.85, elevation: 0, G: 0.85, enclosure: "enclosed", B: 60, L: 40,
    eave_height: 20, roof: "gable", roof_angle: 18.4, ridge: "normal", levels: [{ name: "Roof", z: 20 }, { name: "2nd floor", z: 10 }] }),
  inputs(s, ctx) {
    const on = () => ctx.changed(false), redraw = () => ctx.changed(true);
    return [
      card("Wind", fields(s, [
        { key: "name", label: "Mark", type: "text", cls: "full" },
        { key: "V", label: "Basic wind speed V", type: "num", unit: "mph" },
        { key: "exposure", label: "Exposure", type: "seg", options: ["B", "C", "D"] },
        { key: "Kzt", label: "Topographic Kzt", type: "num" }, { key: "Kd", label: "Directionality Kd", type: "num" },
        { key: "elevation", label: "Ground elevation", type: "num", unit: "ft" }, { key: "G", label: "Gust factor G", type: "num" },
        { key: "enclosure", label: "Enclosure", type: "select", cls: "full", options: [["enclosed", "Enclosed (GCpi ±0.18)"], ["partially_enclosed", "Partially enclosed (±0.55)"], ["partially_open", "Partially open (±0.18)"], ["open", "Open (0)"]] },
      ], on), { hint: "strength-level V from the ASCE 7 Hazard Tool" }),
      card("Building", fields(s, [
        { key: "B", label: "Width normal to wind B", type: "num", unit: "ft" },
        { key: "L", label: "Length parallel to wind L", type: "num", unit: "ft" },
        { key: "eave_height", label: "Eave height", type: "num", unit: "ft" },
        { key: "roof", label: "Roof", type: "select", options: [["flat", "Flat"], ["gable", "Gable"], ["monoslope", "Monoslope"]] },
        { key: "roof_angle", label: "Roof angle", type: "num", unit: "°", show: x => x.roof !== "flat" },
        { key: "ridge", label: "Wind direction", type: "select", options: [["normal", "Normal to ridge"], ["parallel", "Parallel to ridge"]], show: x => x.roof !== "flat" },
      ], redraw)),
      card("Levels", rowTable(s.levels, [
        { key: "name", label: "Level", type: "text" }, { key: "z", label: "Height (ft)", type: "num" },
      ], on, { addLabel: "Level", newRow: rows => ({ name: `Level ${rows.length + 1}`, z: 10 }) }), { hint: "diaphragm heights; the top level is the eave" }),
    ];
  },
  results(r, s) {
    const lv = r.levels.map(l => ({ ...l, Fx: l.F_design, h: l.z }));
    return [
      banner(true, `${s.name}: base shear ${f1(r.base_shear)} kip`, `qh = ${f1(r.qh)} psf at h = ${f1(r.h)} ft · exposure ${r.exposure} · V = ${r.V} mph${r.min_governs ? " · minimum loads govern" : ""}`, 0, "qh (psf)", { badge: "ASCE 7-22", value: f1(r.qh) }),
      card("Key results", h("div", { class: "stat-row", style: { gridTemplateColumns: "repeat(4, 1fr)" } },
        stat("Base shear", f1(r.base_shear), `kip · ASD 0.6W = ${f1(r.base_shear_asd)}`), stat("Overturning", fmt(r.M_ot, 0), "kip-ft"),
        stat("Kh / Ke", `${f3(r.Kh)} / ${f3(r.Ke)}`, `Kzt ${r.Kzt} · Kd ${r.Kd}`),
        stat("Roof (average)", r.roof_uplift.map(v => f1(v)).join(" / "), "psf external, − is uplift"))),
      h("div", { class: "cols2" }, card("Story forces", forceElevation(lv)), card("Velocity pressure profile", windProfile(r))),
      card("Design pressures (+ toward the surface)", windSurfaces(r), { hint: `internal pressure ±${f1(r.p_int)} psf` }),
      card("Level forces on the lateral system", windLevels(r)),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    const lv = r.levels.map(l => ({ ...l, Fx: l.F_design, h: l.z }));
    printReport({ title: s.name, kind: "Wind Loads (MWFRS)", ok: true, code: "ASCE 7-22 Chapters 26, 27",
      summary: `V = ${r.V} mph · exposure ${r.exposure} · qh = ${f1(r.qh)} psf · base shear ${f1(r.base_shear)} kip`,
      foot: "Generated by Steel Designer. Directional Procedure, ASCE 7-22 Chapter 27 Part 1. The engineer of record is responsible for verifying inputs, assumptions and results.",
      sections: [{ title: "Story forces", node: forceElevation(lv) }, { title: "Design pressures", node: windSurfaces(r) }, { title: "Velocity pressure profile", node: windProfile(r) },
        { title: "Level forces", node: windLevels(r) }, { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
