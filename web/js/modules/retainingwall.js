// Cantilevered or restrained retaining wall: stability (IBC 1807.2.3), concrete stem and footing
// (ACI 318-19) or CMU stem (TMS 402 strength design). All values per foot of wall.
import { h, api, fmt, f0, f1, f2, icon, toast } from "../core.js";
import { fields, card, rowTable } from "../form.js";
import { banner, checksTable, stepsView, notesList, stat, lineChart } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

const BARS = ["#3", "#4", "#5", "#6", "#7", "#8", "#9", "#10", "#11"];
const INK = "#334155", MUTED = "#475569", BLUE = "#1d4ed8", RED = "#b91c1c", GREEN = "#047857", PURPLE = "#7c3aed";
const lb = v => (v === null || v === undefined ? "—" : Math.round(v).toLocaleString("en-US"));
const ftin = v => { const i = Math.round(v * 12 * 100) / 100; return i % 12 === 0 ? `${i / 12}'` : `${Math.floor(i / 12)}'-${fmt(i % 12, i % 1 ? 1 : 0)}"`; };

// ------------------------------------------------------------------ cross-section sketch
function section(r) {
  const g = r.geometry, pr = r.pressure, W = 660, Hpx = 500;
  const B = g.B, tf = g.tf, kd = g.key_d, tanb = Math.tan(g.beta * Math.PI / 180);
  const top = Math.max(g.hstem + (g.ext_type === "fence" ? g.ext : 0), g.H + g.rise);
  const wl = Math.max(0.3 * B, 2.2), wr = Math.max(0.45 * B, 3.2);
  const padT = 34, padB = 104, sc = Math.min((W - 20) / (wl + B + wr), (Hpx - padT - padB) / (top + tf + kd));
  const x0 = (W - (wl + B + wr) * sc) / 2 + wl * sc, yT = padT;
  const X = x => x0 + x * sc, Y = y => yT + (top - y) * sc;
  const xL = -wl, xR = B + wr, yb = -tf - kd, ytoe = g.toe_soil;
  const surf = x => g.H + Math.max(x - g.xb_H, 0) * tanb;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${Hpx}`, style: { maxHeight: "520px" } });
  const P = pts => pts.map(([x, y]) => `${X(x).toFixed(1)},${Y(y).toFixed(1)}`).join(" ");
  const line = (x1, y1, x2, y2, a = {}) => svg.append(h("line", { x1, y1, x2, y2, stroke: INK, "stroke-width": 1, ...a }));
  const text = (x, y, s, a = {}) => svg.append(h("text", { x, y, "font-size": 11, fill: MUTED, "text-anchor": "middle", ...a }, s));
  const arrow = (x1, y1, x2, y2, color) => {
    const ang = Math.atan2(y2 - y1, x2 - x1), s = 5;
    line(x1, y1, x2, y2, { stroke: color, "stroke-width": 1.4 });
    svg.append(h("path", { d: `M${x2},${y2} L${x2 - s * Math.cos(ang - 0.45)},${y2 - s * Math.sin(ang - 0.45)} L${x2 - s * Math.cos(ang + 0.45)},${y2 - s * Math.sin(ang + 0.45)} Z`, fill: color }));
  };
  svg.append(h("defs", {},
    h("pattern", { id: "rw-soil", width: 9, height: 9, patternUnits: "userSpaceOnUse" },
      h("rect", { width: 9, height: 9, fill: "#f3ead7" }), h("circle", { cx: 2, cy: 2, r: .7, fill: "#cdb891" }), h("circle", { cx: 6.5, cy: 6, r: .7, fill: "#cdb891" })),
    h("pattern", { id: "rw-cmu", width: 16, height: Math.max(8 / 12 * sc, 3), patternUnits: "userSpaceOnUse" },
      h("rect", { width: 16, height: Math.max(8 / 12 * sc, 3), fill: "#e2e8f0" }), h("path", { d: "M0 0.5H16", stroke: "#94a3b8", "stroke-width": 1 }))));
  // soil: backfill, below the footing and over the toe
  svg.append(h("polygon", { points: P([[g.xb_bot, 0], [g.xb_H, g.H], [xR, surf(xR)], [xR, yb - 0.4], [xL, yb - 0.4], [xL, ytoe], [g.xf_bot, ytoe], [g.xf_bot, 0]]), fill: "url(#rw-soil)" }));
  svg.append(h("polyline", { points: P([[g.xb_H, g.H], [xR, surf(xR)]]), fill: "none", stroke: "#8a7448", "stroke-width": 1.4 }));
  svg.append(h("polyline", { points: P([[xL, ytoe], [g.xf_bot, ytoe]]), fill: "none", stroke: "#8a7448", "stroke-width": 1.4 }));
  // footing, key and stem
  const conc = { fill: "#cbd5e1", stroke: INK, "stroke-width": 1.3, "stroke-linejoin": "round" };
  const foot = [[0, 0], [B, 0], [B, -tf]];
  if (kd > 0) foot.push([g.key_x + g.key_w, -tf], [g.key_x + g.key_w, yb], [g.key_x, yb], [g.key_x, -tf]);
  foot.push([0, -tf]);
  svg.append(h("polygon", { points: P(foot), ...conc }));
  svg.append(h("polygon", { points: P([[g.xf_bot, 0], [g.xb_bot, 0], [g.xb_top, g.hstem], [g.xf_top, g.hstem]]), ...conc, fill: g.material === "cmu" ? "url(#rw-cmu)" : conc.fill }));
  if (g.ext > 0 && g.ext_type === "fence") {
    const xm = (g.xf_top + g.xb_top) / 2;
    line(X(xm), Y(g.hstem), X(xm), Y(g.hstem + g.ext), { stroke: INK, "stroke-width": 2.2, "stroke-dasharray": "2 3" });
    text(X(xm) - 8, Y(g.hstem + g.ext / 2), "fence", { "text-anchor": "end" });
  }
  // reinforcement
  const bar = { fill: "none", stroke: RED, "stroke-width": 1.8, "stroke-linecap": "round", "stroke-linejoin": "round" };
  const cb = r.bars.cover_bot / 12, ct = r.bars.cover_top / 12;
  const off = (g.t_bot - r.bars.stem_d) / 12;                       // bar to the soil face at the base
  const xbar = y => g.xb_bot + (g.xb_top - g.xb_bot) * y / g.hstem - off;
  const hookEnd = Math.max(xbar(0) - Math.min(1.2, Math.max(g.toe - 0.3, 0.5)), 0.25);
  const sec = r.bars.sections || [], cut = sec.length ? sec[0].y : null;
  const pinnedBase = g.mode === "restrained" && g.fixity === "pinned";
  svg.append(h("polyline", { points: P([[xbar(g.hstem - 0.2), g.hstem - 0.2], [xbar(0), 0], [xbar(0), -tf + cb + 0.08]].concat(pinnedBase ? [] : [[hookEnd, -tf + cb + 0.08]])), ...bar }));
  if (r.bars.front) {
    const xfb = y => g.xf_bot + (g.xf_top - g.xf_bot) * y / g.hstem + r.bars.stem_cover / 12 + 0.03;
    svg.append(h("polyline", { points: P([[xfb(g.hstem - 0.2), g.hstem - 0.2], [xfb(0.15), 0.15]]), ...bar, stroke: "#ea580c" }));
  }
  if (cut !== null) line(X(xbar(cut)) - 5, Y(cut), X(xbar(cut)) + 5, Y(cut), { stroke: RED, "stroke-width": 1.6 });
  if (g.toe > 0 || g.mode === "restrained") svg.append(h("polyline", { points: P([[0.25, -tf + cb], [B - 0.25, -tf + cb]]), ...bar }));
  if (g.heel > 0) svg.append(h("polyline", { points: P([[Math.max(g.xf_bot - 1, 0.25), -ct], [B - 0.25, -ct]]), ...bar }));
  // bar callouts (legend in the open corner above the toe)
  const leg = [`Stem: ${r.bars.stem}${g.material === "cmu" ? "" : " soil face"}`, ...sec.map(q => `Stem above ${f1(q.y)} ft: ${q.bars}`), r.bars.front ? `Stem front face: ${r.bars.front}` : null,
    g.toe > 0 ? `Toe: ${r.bars.toe} bottom` : null, g.heel > 0 ? `Heel: ${r.bars.heel} top` : null].filter(Boolean);
  leg.forEach((t, i) => text(12, 18 + 14 * i, t, { "text-anchor": "start", fill: RED, "font-weight": 600 }));
  // pressure plane and active / at-rest diagram
  const yTopA = g.H + g.rise, k = 58 / Math.max(pr.p_base + pr.p_surcharge, 1);
  line(X(B), Y(yTopA), X(B), Y(-tf), { stroke: BLUE, "stroke-dasharray": "5 4" });
  svg.append(h("polygon", { points: `${X(B)},${Y(yTopA)} ${X(B) + pr.p_surcharge * k},${Y(yTopA)} ${X(B) + (pr.p_base + pr.p_surcharge) * k},${Y(-tf)} ${X(B)},${Y(-tf)}`, fill: "rgba(37,99,235,.16)", stroke: BLUE }));
  const yA = Y(-tf + pr.Ha / 3), xa = X(B) + (pr.p_base * 2 / 3 + pr.p_surcharge) * k;
  arrow(xa + 30, yA, xa + 2, yA, BLUE);
  text(xa + 34, yA - 3, `${lb(pr.Ph)} lb/ft`, { "text-anchor": "start", fill: BLUE, "font-weight": 700 });
  text(xa + 34, yA + 10, `${pr.method === "at-rest" ? "at rest" : "active"}, ${f2(pr.Ha / 3)} ft up`, { "text-anchor": "start", fill: BLUE });
  text(X(B) + (pr.p_base + pr.p_surcharge) * k + 5, Y(-tf) - 2, `${lb(pr.p_base + pr.p_surcharge)} psf`, { "text-anchor": "start", fill: BLUE });
  if (pr.Pv > 0) { arrow(X(B) - 7, yA - 30, X(B) - 7, yA - 6, BLUE); text(X(B) - 12, yA - 14, `Pv ${lb(pr.Pv)} lb/ft`, { "text-anchor": "end", fill: BLUE }); }
  if (pr.seismic) {
    const s = pr.seismic;
    svg.append(h("polygon", { points: `${X(B)},${Y(yTopA)} ${X(B) + s.p_top * k},${Y(yTopA)} ${X(B) + s.p_bot * k},${Y(-tf)} ${X(B)},${Y(-tf)}`, fill: "rgba(124,58,237,.10)", stroke: PURPLE, "stroke-dasharray": "4 3" }));
    text(X(B) + s.p_top * k + 4, Y(yTopA) + 12, `ΔPae ${lb(s.P)} lb/ft @ ${f2(s.r)}·Ha`, { "text-anchor": "start", fill: PURPLE, "font-weight": 600 });
  }
  if (g.surcharge > 0) {
    for (let x = g.xb_H + 0.35; x < xR - 0.2; x += Math.max((xR - g.xb_H) / 7, 0.5)) arrow(X(x), Y(surf(x)) - 18, X(x), Y(surf(x)) - 2, GREEN);
    text(X((g.xb_H + xR) / 2), Y(surf((g.xb_H + xR) / 2)) - 22, `surcharge ${lb(g.surcharge)} psf`, { fill: GREEN, "font-weight": 600 });
  }
  // passive
  const pa = pr.passive;
  if (pa.Pp > 0) {
    const kp = 38 / Math.max(pa.p_bot, 1), y1 = pa.surf - pa.z1, y2 = pa.surf - pa.z2;
    svg.append(h("polygon", { points: `${X(0)},${Y(y1)} ${X(0) - pa.p_top * kp},${Y(y1)} ${X(0) - pa.p_bot * kp},${Y(y2)} ${X(0)},${Y(y2)}`, fill: "rgba(4,120,87,.16)", stroke: GREEN }));
    text(X(0) - pa.p_bot * kp - 4, Y(y2) - 2, `passive ${lb(pa.Pp)} lb/ft`, { "text-anchor": "end", fill: GREEN, "font-weight": 600 });
  }
  // bearing pressure under the footing
  const yq = Y(yb) + 12, [s0, s1, q0, q1] = r.bearing_seg, kq = 30 / Math.max(q0, q1, 1);
  line(X(0), yq, X(B), yq, { stroke: "#b45309" });
  if (r.q_max !== null) {
    svg.append(h("polygon", { points: `${X(s0)},${yq} ${X(s0)},${yq + q0 * kq} ${X(s1)},${yq + q1 * kq} ${X(s1)},${yq}`, fill: "rgba(217,119,6,.20)", stroke: "#b45309" }));
    text(X(0) - 4, yq + Math.max(q0 * kq, 10), `${lb(r.q_toe)} psf`, { "text-anchor": "end", fill: "#b45309", "font-weight": 700 });
    text(X(B) + 4, yq + Math.max(q1 * kq, 10), `${lb(r.q_heel)} psf`, { "text-anchor": "start", fill: "#b45309", "font-weight": 700 });
  } else text(X(B / 2), yq + 14, "resultant outside the base", { fill: RED, "font-weight": 700 });
  // top restraint
  if (g.mode === "restrained") {
    const yp = Y(g.hs), xp = X(g.xf_bot + (g.xf_top - g.xf_bot) * g.hs / g.hstem);
    svg.append(h("path", { d: `M${xp},${yp} l-12,-7 v14 z`, fill: "#fff", stroke: INK, "stroke-width": 1.3 }));
    line(xp - 15, yp - 10, xp - 15, yp + 10, { "stroke-width": 1.6 });
    const rx = r.stem.reaction;
    if (rx) text(xp - 20, yp + 4, `R = ${lb(rx.service_total)} lb/ft (service)`, { "text-anchor": "end", fill: INK, "font-weight": 700 });
    if (g.slab) { svg.append(h("rect", { x: X(xL), y: Y(ytoe + 0.33), width: X(g.xf_bot) - X(xL), height: 0.33 * sc, fill: "#e2e8f0", stroke: INK })); }
  }
  // dimensions
  const dimH = (xa1, xb1, y, label) => {
    line(X(xa1), y, X(xb1), y, { stroke: MUTED }); line(X(xa1), y - 4, X(xa1), y + 4, { stroke: MUTED }); line(X(xb1), y - 4, X(xb1), y + 4, { stroke: MUTED });
    text((X(xa1) + X(xb1)) / 2, y + 13, label);
  };
  const yd = yq + 44;
  if (g.toe > 0) dimH(0, g.xf_bot, yd, ftin(g.toe));
  dimH(g.xf_bot, g.xb_bot, yd, `${fmt(g.t_bot, g.t_bot % 1 ? 2 : 0)}"`);
  if (g.heel > 0) dimH(g.xb_bot, B, yd, ftin(g.heel));
  dimH(0, B, yd + 24, `B = ${ftin(B)}`);
  const xd = X(g.xf_top) - (g.mode === "restrained" ? 6 : 16), xdv = Math.min(xd, X(g.xf_bot) - 16);
  line(xdv, Y(0), xdv, Y(g.H), { stroke: MUTED }); line(xdv - 4, Y(0), xdv + 4, Y(0), { stroke: MUTED }); line(xdv - 4, Y(g.H), xdv + 4, Y(g.H), { stroke: MUTED });
  text(xdv - 5, Y(g.H / 2 + (ytoe > 0 ? ytoe / 2 : 0)), `H = ${ftin(g.H)}`, { "text-anchor": "end", "font-weight": 600, fill: "#0f172a" });
  text(X(g.xf_top), Y(g.hstem) - 6, `${fmt(g.t_top, g.t_top % 1 ? 2 : 0)}"${g.material === "cmu" ? " CMU" : ""}`, { "text-anchor": "start" });
  text(X(B) - 6, Y(-tf / 2) + 4, `${fmt(g.footing_t, 0)}"`, { "text-anchor": "end", fill: "#0f172a" });
  if (kd > 0) text(X(g.key_x + g.key_w) + 4, Y(yb) - 3, `key ${fmt(g.key_depth, 0)}" × ${fmt(g.key_width, 0)}"`, { "text-anchor": "start" });
  if (g.beta > 0) text(X(xR) - 4, Y(surf(xR)) - 6, `β = ${f1(g.beta)}°`, { "text-anchor": "end" });
  return svg;
}

// ------------------------------------------------------------------ tables
function forceTable(rows, colF, colArm, colM, total) {
  const sF = rows.reduce((a, x) => a + x.F, 0), sM = rows.reduce((a, x) => a + x.M, 0);
  return h("div", { class: "scroll-x" }, h("table", { class: "data" },
    h("thead", {}, h("tr", {}, h("th", {}, "Component"), h("th", {}, "Type"), h("th", { class: "num" }, colF), h("th", { class: "num" }, colArm), h("th", { class: "num" }, colM))),
    h("tbody", {}, rows.map(x => h("tr", {}, h("td", {}, x.name), h("td", { class: "ref" }, x.type), h("td", { class: "num" }, lb(x.F)), h("td", { class: "num" }, f2(x.arm)), h("td", { class: "num" }, lb(x.M)))),
      h("tr", { class: "hl" }, h("td", {}, h("b", {}, total)), h("td"), h("td", { class: "num" }, h("b", {}, lb(sF))), h("td"), h("td", { class: "num" }, h("b", {}, lb(sM)))))));
}

function casesTable(r) {
  const gv = r.stability.governing;
  const fs = (v, req) => h("b", { class: v >= req ? "c-ok" : "c-bad" }, v >= 99 ? "—" : f2(v));
  return h("div", { class: "scroll-x" }, h("table", { class: "data" },
    h("thead", {}, h("tr", {}, ["Service case", "ΣV lb", "ΣH lb", "M_R ft-lb", "M_OT ft-lb", "FS overt.", "FS slide", "q toe / heel psf", "e in", ""].map((t, i) => h("th", { class: i ? "num" : "" }, t)))),
    h("tbody", {}, r.stability.cases.map(c => h("tr", {},
      h("td", {}, c.name, h("div", { class: "ref" }, [gv.overturning === c.name ? "governs overturning" : "", gv.sliding === c.name ? "governs sliding" : "", gv.bearing === c.name ? "governs bearing" : ""].filter(Boolean).join(" · "))),
      h("td", { class: "num" }, lb(c.V)), h("td", { class: "num" }, lb(c.H)), h("td", { class: "num" }, lb(c.MR)), h("td", { class: "num" }, lb(c.MOT)),
      h("td", { class: "num" }, fs(c.fs_ot, c.fs_ot_req), h("div", { class: "ref" }, `≥ ${c.fs_ot_req}`)),
      h("td", { class: "num" }, fs(c.fs_sl, c.fs_sl_req), h("div", { class: "ref" }, `≥ ${c.fs_sl_req}`)),
      h("td", { class: "num" }, c.stable ? `${lb(c.q_toe)} / ${lb(c.q_heel)}` : "—", h("div", { class: "ref" }, `allow ${lb(c.q_allow)}`)),
      h("td", { class: "num" }, f1(c.e), c.stable && !c.kern ? h("div", { class: "ref" }, "outside ⅓") : null),
      h("td", {}, h("span", { class: "pill " + (c.ok ? "ok" : "bad") }, c.ok ? "OK" : "NG")))))));
}

function stemCharts(r) {
  const d = r.stem.diagram;
  const mom = [{ x: d.y, y: d.Mpos, color: "#2563eb", fill: true, label: "Mu, soil face in tension" }];
  if (d.Mneg.some(v => v < -1e-6)) mom.push({ x: d.y, y: d.Mneg, color: "#ea580c", fill: true, label: "Mu, front face in tension" });
  const marks = r.stem.sections.filter(s => s.label !== "top support" && s.Mu > 1e-6).map(s => ({ x: s.y, y: s.face === "soil" ? s.Mu : -s.Mu, label: `${f2(s.Mu)} (φMn ${f2(s.phiMn)})`, color: s.face === "soil" ? "#1d4ed8" : "#c2410c" }));
  return h("div", {},
    h("div", { class: "chart-title" }, h("b", {}, "Factored moment"), h("span", {}, "kip-ft/ft vs. height above the footing (ft)")),
    lineChart(mom, { height: 170, xName: "y", xUnit: "ft", yUnit: "kip-ft/ft", marks }),
    h("div", { class: "chart-title", style: { marginTop: "8px" } }, h("b", {}, "Factored shear"), h("span", {}, "kip/ft")),
    lineChart([{ x: d.y, y: d.V, color: "#0f766e", fill: true, label: "Vu" }], { height: 130, xName: "y", xUnit: "ft", yUnit: "kip/ft" }));
}

function sectionsTable(r) {
  return h("div", { class: "scroll-x" }, h("table", { class: "data" },
    h("thead", {}, h("tr", {}, ["Section", "t in", "Bars", "d in", "Mu kip-ft", "φMn kip-ft", "Vu kip", "φVn kip"].map((t, i) => h("th", { class: i && i !== 2 ? "num" : "" }, t)))),
    h("tbody", {}, r.stem.sections.map(s => h("tr", {}, h("td", {}, s.label, h("div", { class: "ref" }, s.face === "soil" ? "soil face" : "front face")),
      h("td", { class: "num" }, f2(s.t)), h("td", {}, `#${s.bar} @ ${fmt(s.sp, 0)}`), h("td", { class: "num" }, f2(s.d)),
      h("td", { class: "num" }, f2(s.Mu)), h("td", { class: "num" }, f2(s.phiMn)), h("td", { class: "num" }, f2(s.Vu)), h("td", { class: "num" }, f2(s.phiVn)))))));
}

const summaryLine = (r, s) => `${ftin(r.geometry.H)} retained · ${r.geometry.material === "cmu" ? `${r.geometry.cmu_t}" CMU` : `${fmt(r.geometry.t_bot, 0)}" concrete`} stem · footing ${ftin(r.geometry.B)} × ${fmt(r.geometry.footing_t, 0)}"`;

export default simpleModule({
  id: "retainingwall", title: "Retaining wall", icon: "retwall", group: "Earth retention", endpoint: "/api/retainingwall",
  sub: "Cantilevered or restrained wall: overturning, sliding, bearing (IBC 1807.2.3); concrete stem and footing (ACI 318-19) or CMU stem (TMS 402)",
  defaults: () => ({ name: "RW-1", mode: "cantilever", base_fixity: "fixed", support_height: "", slab_restraint: false, H: 8, ext_height: 0, ext_type: "stem", wind_psf: 0,
    stem_material: "concrete", t_top: 8, t_bot: 12, batter: "front", fc: 3000, fy: 60000, cmu_t: 8, fm: 2000, grout: "solid", cmu_d: "",
    stem_bar: "#5", stem_spacing: 12, stem_cover: 2, front_bar: "", front_spacing: 12, stem_sections: [],
    toe: 2, heel: 3.5, footing_t: 14, fc_ftg: 3000, toe_bar: "#5", toe_spacing: 12, heel_bar: "#5", heel_spacing: 12, cover_bot: 3, cover_top: 2,
    key_depth: 12, key_width: 12, key_x: "", heel_upward: false,
    gamma: 120, beta: 0, pressure: "efp", efp: 35, efp_rest: 55, phi: 34, delta: 0, use_pv: true,
    passive: 250, passive_neglect: 12, toe_soil: 1, use_toe_soil: true, mu: 0.35, q_allow: 2000,
    surcharge: 0, surcharge_type: "L", adj_type: "none", adj_load: 0, adj_dist: 3, adj_width: 4, axial_D: 0, axial_L: 0, axial_e: 0,
    seismic: "none", dkae: 0.15, seis_pcf: 20, kh: 0.15, seis_r: 0.6, seis_h_factor: 1.6,
    fs_ot: 1.5, fs_sl: 1.5, fs_seis: 1.1, bearing_increase: 1.33, middle_third: false }),
  inputs(s, ctx) {
    const REDRAW = new Set(["mode", "stem_material", "pressure", "seismic", "adj_type", "ext_height", "use_toe_soil", "key_depth"]);
    const on = key => {
      if (key === "stem_material" && s.stem_material === "cmu") {          // CMU bars sit on the 8 in cell module
        if (s.stem_spacing % 8) s.stem_spacing = 16;
        s.stem_sections.forEach(q => { if (q.spacing % 8) q.spacing = Math.max(8, Math.round(q.spacing / 8) * 8); });
      }
      ctx.changed(REDRAW.has(key));
    };
    const cmu = st => st.stem_material === "cmu", conc = st => st.stem_material !== "cmu", restr = st => st.mode === "restrained";
    const size = async () => {
      try {
        const list = await api("/api/retainingwall/design", { model: s, count: 6 });
        const use = o => {
          for (const k of ["toe", "heel", "footing_t", "key_depth", "key_width", "stem_bar", "stem_spacing", "toe_bar", "toe_spacing", "heel_bar", "heel_spacing", "t_bot", "cmu_t", "front_bar", "front_spacing"]) if (o[k] !== undefined && o[k] !== null) s[k] = o[k];
          s.key_x = ""; if (o.cmu_t) s.cmu_d = "";
          ctx.setExtra(null); ctx.changed(true);
        };
        ctx.setExtra(card("Footings and bars that work", list.length ? h("div", { class: "opt-list" }, list.map(o => h("div", { class: "opt", onclick: () => use(o) },
          h("b", {}, `B = ${ftin(o.B)}`),
          h("span", { class: "m" }, `toe ${ftin(o.toe)} · heel ${ftin(o.heel)} · ${o.footing_t}" thick${o.key_depth ? ` · ${o.key_depth}" key` : ""} · stem ${o.cmu_t ? `${o.cmu_t}" CMU` : `${fmt(o.t_bot, 0)}"`} ${o.stem_bar} @ ${o.stem_spacing} · toe ${o.toe_bar} @ ${o.toe_spacing} · heel ${o.heel_bar} @ ${o.heel_spacing} · FS ${f2(o.fs_ot)} / ${o.fs_sl >= 99 ? "slab" : f2(o.fs_sl)} · ${lb(o.q_max)} psf · DCR ${f2(o.max_dcr)}`),
          h("span", { class: "btn sm" }, "Use")))) : h("div", { class: "help" }, "No footing up to 1.6·H + 8 ft wide works with these soil values. Check the allowable bearing, friction and passive values, or thicken the stem."),
          { hint: "least concrete first", right: [h("button", { class: "btn sm ghost", onclick: () => ctx.setExtra(null) }, "Close")] }));
      } catch (e) { toast(e.message); }
    };
    const barSel = (key, label, none) => ({ key, label, type: "select", options: none ? [["", "None"], ...BARS] : BARS });
    return [
      card("Wall", fields(s, [
        { key: "name", label: "Mark", type: "text" },
        { key: "mode", label: "Type", type: "select", options: [["cantilever", "Cantilevered"], ["restrained", "Restrained at top"]] },
        { key: "H", label: "Retained height", type: "num", unit: "ft", help: "Top of footing to the backfill at the stem" },
        { key: "ext_height", label: "Height above backfill", type: "num", unit: "ft" },
        { key: "ext_type", label: "Above backfill", type: "select", options: [["stem", "Wall continues"], ["fence", "Fence on the wall"]], show: st => st.ext_height > 0 },
        { key: "wind_psf", label: "Wind on that height", type: "num", unit: "psf", help: "Strength-level (ASCE 7) pressure", show: st => st.ext_height > 0 },
        { key: "base_fixity", label: "Stem base", type: "select", options: [["fixed", "Fixed to footing"], ["pinned", "Pinned"]], show: restr },
        { key: "support_height", label: "Prop height", type: "num", unit: "ft", placeholder: "top of stem", help: "Height of the floor/diaphragm above the top of footing", show: restr },
        { key: "slab_restraint", label: "Slab on grade resists sliding", type: "check", show: restr },
      ], on), { right: [h("button", { class: "btn sm primary", onclick: size }, icon("bolt"), "Size it")] }),
      card("Stem", [fields(s, [
        { key: "stem_material", label: "Material", type: "select", options: [["concrete", "Concrete"], ["cmu", "CMU (masonry)"]] },
        { key: "fy", label: "fy", type: "num", unit: "psi" },
        { key: "t_bot", label: "Thickness at base", type: "num", unit: "in", show: conc },
        { key: "t_top", label: "Thickness at top", type: "num", unit: "in", show: conc },
        { key: "batter", label: "Tapered face", type: "select", options: [["front", "Front (exposed) face"], ["back", "Back (soil) face"]], show: st => conc(st) && st.t_top < st.t_bot },
        { key: "fc", label: "f'c", type: "num", unit: "psi", show: conc },
        { key: "cmu_t", label: "CMU thickness", type: "select", numeric: true, options: [[8, "8 in"], [10, "10 in"], [12, "12 in"]], show: cmu },
        { key: "fm", label: "f'm", type: "num", unit: "psi", show: cmu },
        { key: "grout", label: "Grouting", type: "select", options: [["solid", "Solid grouted"], ["partial", "Grouted at bars only"]], show: cmu },
        { key: "cmu_d", label: "Bar depth d", type: "num", unit: "in", placeholder: "centred", help: "From the front (compression) face to the bars", show: cmu },
        barSel("stem_bar", "Vertical bars (soil face)"),
        { key: "stem_spacing", label: "Spacing", type: "num", unit: "in" },
        { key: "stem_cover", label: "Cover", type: "num", unit: "in", show: conc },
        { ...barSel("front_bar", "Front-face bars", true), show: st => conc(st) && restr(st) },
        { key: "front_spacing", label: "Front spacing", type: "num", unit: "in", show: st => conc(st) && restr(st) && st.front_bar },
      ], on),
      h("div", { class: "help", style: { margin: "10px 0 4px" } }, "Bars above a height (curtailment) are checked at that height:"),
      rowTable(s.stem_sections, [{ key: "height", label: "Height (ft)", type: "num" }, { key: "bar", label: "Bars", type: "select", options: BARS }, { key: "spacing", label: "Spacing (in)", type: "num" }],
        () => ctx.changed(false), { addLabel: "Add section", newRow: () => ({ height: Math.round(s.H / 2), bar: s.stem_bar, spacing: s.stem_spacing * 2 }), empty: "Same bars full height" })]),
      card("Footing", fields(s, [
        { key: "toe", label: "Toe", type: "num", unit: "ft" }, { key: "heel", label: "Heel", type: "num", unit: "ft" },
        { key: "footing_t", label: "Thickness", type: "num", unit: "in" }, { key: "fc_ftg", label: "f'c", type: "num", unit: "psi" },
        barSel("toe_bar", "Toe bars (bottom)"), { key: "toe_spacing", label: "Spacing", type: "num", unit: "in" },
        barSel("heel_bar", "Heel bars (top)"), { key: "heel_spacing", label: "Spacing", type: "num", unit: "in" },
        { key: "key_depth", label: "Key depth", type: "num", unit: "in", help: "0 for no key" },
        { key: "key_width", label: "Key width", type: "num", unit: "in", show: st => st.key_depth > 0 },
        { key: "key_x", label: "Key from toe edge", type: "num", unit: "ft", placeholder: "under stem", show: st => st.key_depth > 0 },
        { key: "heel_upward", label: "Count upward soil pressure on the heel", type: "check" },
      ], on)),
      card("Soil", fields(s, [
        { key: "gamma", label: "Unit weight", type: "num", unit: "pcf" }, { key: "beta", label: "Backfill slope β", type: "num", unit: "deg" },
        { key: "pressure", label: "Lateral pressure", type: "select", options: [["efp", "Equivalent fluid pressure"], ["rankine", "Rankine (from φ)"], ["coulomb", "Coulomb (φ, δ)"]] },
        { key: "efp", label: "Active EFP", type: "num", unit: "pcf", show: st => st.pressure === "efp" && !restr(st) },
        { key: "efp_rest", label: "At-rest EFP", type: "num", unit: "pcf", show: st => st.pressure === "efp" && restr(st) },
        { key: "phi", label: "Friction angle φ", type: "num", unit: "deg", show: st => st.pressure !== "efp" || st.seismic === "mo" },
        { key: "delta", label: "Wall friction δ", type: "num", unit: "deg", show: st => (st.pressure === "coulomb" && !restr(st)) || st.seismic === "mo" },
        { key: "use_pv", label: "Count vertical component of active", type: "check", show: st => st.pressure !== "efp" && !restr(st) },
        { key: "passive", label: "Passive pressure", type: "num", unit: "pcf" }, { key: "passive_neglect", label: "Neglect top", type: "num", unit: "in" },
        { key: "toe_soil", label: "Soil over toe", type: "num", unit: "ft" }, { key: "use_toe_soil", label: "Count soil over the toe", type: "check" },
        { key: "mu", label: "Friction coefficient", type: "num" }, { key: "q_allow", label: "Allowable bearing", type: "num", unit: "psf" },
      ], on)),
      card("Loads", fields(s, [
        { key: "surcharge", label: "Surcharge over heel", type: "num", unit: "psf" },
        { key: "surcharge_type", label: "Surcharge type", type: "select", options: [["L", "Live"], ["D", "Dead"]] },
        { key: "adj_type", label: "Adjacent load", type: "select", options: [["none", "None"], ["line", "Line load"], ["strip", "Strip load"]] },
        { key: "adj_load", label: "Magnitude", type: "num", unit: s.adj_type === "strip" ? "psf" : "plf", show: st => st.adj_type !== "none" },
        { key: "adj_dist", label: "Distance from wall", type: "num", unit: "ft", show: st => st.adj_type !== "none" },
        { key: "adj_width", label: "Strip width", type: "num", unit: "ft", show: st => st.adj_type === "strip" },
        { key: "axial_D", label: "Axial dead on stem", type: "num", unit: "plf" }, { key: "axial_L", label: "Axial live on stem", type: "num", unit: "plf" },
        { key: "axial_e", label: "Eccentricity (+ toward toe)", type: "num", unit: "in" },
        { key: "seismic", label: "Seismic earth pressure", type: "select", options: [["none", "None"], ["kae", "ΔKae coefficient"], ["pcf", "Equivalent fluid increment"], ["mo", "Mononobe-Okabe from kh"]] },
        { key: "dkae", label: "ΔKae", type: "num", help: "ΔPae = ½·ΔKae·γ·H²", show: st => st.seismic === "kae" },
        { key: "seis_pcf", label: "Seismic increment", type: "num", unit: "pcf", help: "ΔPae = ½·(pcf)·H²", show: st => st.seismic === "pcf" },
        { key: "kh", label: "kh", type: "num", show: st => st.seismic === "mo" },
        { key: "seis_r", label: "Resultant height / H", type: "num", help: "0.6 typical; 0.667 inverted triangle, 0.5 uniform, 0.333 triangle", show: st => st.seismic !== "none" },
      ], on)),
      card("Criteria", fields(s, [
        { key: "fs_ot", label: "FS overturning", type: "num" }, { key: "fs_sl", label: "FS sliding", type: "num" },
        { key: "fs_seis", label: "FS with seismic", type: "num" }, { key: "bearing_increase", label: "Bearing × for wind/seismic", type: "num" },
        { key: "seis_h_factor", label: "H factor with E (strength)", type: "num", help: "1.6 per ASCE 7-22 2.3.6" },
        { key: "cover_bot", label: "Footing bottom cover", type: "num", unit: "in" }, { key: "cover_top", label: "Footing top cover", type: "num", unit: "in" },
        { key: "middle_third", label: "Require resultant in middle third", type: "check" },
      ], on), { collapsible: true, collapsed: true }),
    ];
  },
  results(r, s) {
    const rx = r.stem.reaction;
    return [
      banner(r.ok, `${s.name}: ${r.geometry.mode === "restrained" ? "restrained" : "cantilevered"} retaining wall`, `${summaryLine(r, s)} · governing: ${r.governing}`, r.max_dcr),
      card("Key results", h("div", { class: "stat-row", style: { gridTemplateColumns: `repeat(${rx ? 5 : 4}, 1fr)` } },
        stat("FS overturning", r.fs_ot >= 99 ? "—" : f2(r.fs_ot), `≥ ${r.fs_ot_req} · ${r.stability.governing.overturning}`),
        stat("FS sliding", r.fs_sl >= 99 ? "—" : f2(r.fs_sl), r.fs_sl >= 99 ? "restrained" : `≥ ${r.fs_sl_req} · ${r.stability.governing.sliding}`),
        stat("Max bearing", r.q_max === null ? "—" : `${lb(r.q_max)} psf`, `allow ${lb(r.q_allow)} · e = ${f1(r.e)} in${r.kern ? "" : " (outside ⅓)"}`),
        stat("Stem DCR", f2(r.stem_dcr), `${r.bars.stem} · ${r.stem.code}`),
        rx ? stat("Top reaction", `${lb(rx.service_total)} lb/ft`, `factored ${lb(rx.factored)} at ${f1(rx.height)} ft`) : null)),
      card("Section, pressures and bearing", section(r), { hint: "per foot of wall" }),
      card("Service load cases", casesTable(r)),
      h("div", { class: "cols2" },
        card("Resisting forces", forceTable(r.stability.resisting, "W lb/ft", "x ft", "M ft-lb", "Total"), { hint: "x from the toe" }),
        card("Overturning forces", forceTable(r.stability.overturning, "F lb/ft", "y ft", "M ft-lb", "Total"), { hint: "y above the base" })),
      card("Stem", [stemCharts(r), h("div", { style: { marginTop: "10px" } }, sectionsTable(r))], { hint: "factored, per foot of wall" }),
      card("Checks", checksTable(r.checks)),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Retaining Wall", ok: r.ok, summary: summaryLine(r, s),
      code: r.geometry.material === "cmu" ? "IBC / ASCE 7-22 / TMS 402 / ACI 318-19" : "IBC / ASCE 7-22 / ACI 318-19",
      foot: "Generated by Steel Designer. Stability with service loads per IBC 1807.2.3; strength design with ASCE 7-22 load combinations. The engineer of record is responsible for verifying inputs, assumptions and results.",
      sections: [{ title: "Section, pressures and bearing (per foot of wall)", node: section(r) }, { title: "Service load cases", node: casesTable(r) },
        { title: "Resisting forces", node: forceTable(r.stability.resisting, "W lb/ft", "x ft", "M ft-lb", "Total") },
        { title: "Overturning forces", node: forceTable(r.stability.overturning, "F lb/ft", "y ft", "M ft-lb", "Total") },
        { title: "Stem sections (per foot of wall)", node: sectionsTable(r) },
        { title: "Checks", node: checksTable(r.checks) }, { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
