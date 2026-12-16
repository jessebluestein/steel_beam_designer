// Wood column / stud / post (AWC NDS 2018/2024, ASD with ASCE 7-22 combinations).
import { h, api, cached, f0, f1, f2, f3, fmt, frac, icon, toast, dcrClass } from "../core.js";
import { fields, card } from "../form.js";
import { banner, checksTable, stepsView, notesList, stat } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

const KINDS = [["sawn", "Dimension lumber"], ["timber", "Posts & Timbers"], ["glulam", "Glulam"], ["lvl", "LVL (generic)"], ["psl", "PSL (generic)"]];
const TYPES = ["D", "L", "Lr", "S", "W", "E"];
const WOOD = "#e7c08a", WOOD_LINE = "#8a5a2b";
let CAT = null;                      // catalog from the server, loaded once

const lb = v => `${f0(v)} lb`;

function arrowDefs(id, color) {
  return h("defs", {}, h("marker", { id, viewBox: "0 0 10 10", refX: 5, refY: 9, markerWidth: 7, markerHeight: 7, orient: "auto" },
    h("path", { d: "M0,0 L10,0 L5,10 z", fill: color })));
}

// Elevation: column with axial load, lateral load, weak-axis braces and the bearing plate.
function elevation(r, s) {
  const W = 320, H = 380, x = 170, top = 60, bot = 310, m = r.member;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${H}`, style: { maxHeight: "380px" } });
  svg.append(arrowDefs("wc-red", "#dc2626"), arrowDefs("wc-blue", "#2563eb"));
  const w = Math.max(10, Math.min(34, m.d * 3.2));
  svg.append(h("rect", { x: x - w / 2, y: top, width: w, height: bot - top, fill: WOOD, stroke: WOOD_LINE, "stroke-width": 1.3 }));
  for (let i = 1; i < 6; i++) svg.append(h("line", { x1: x - w / 2 + w * i / 6, x2: x - w / 2 + w * i / 6, y1: top + 3, y2: bot - 3, stroke: "#d2a56b", "stroke-width": 0.6 }));
  // plate or support
  if (r.plate && r.plate !== "none") {
    svg.append(h("rect", { x: x - 70, y: bot, width: 140, height: 12, fill: "#f1d9b0", stroke: WOOD_LINE }));
    svg.append(h("text", { x: x + 76, y: bot + 10, "font-size": 11, fill: "#7c4a1e" }, `${r.plate} plate`));
  } else {
    svg.append(h("path", { d: `M${x - 34},${bot + 1}h68`, stroke: "#475569", "stroke-width": 3 }));
  }
  // axial load
  const up = r.P_max <= 0 && r.P_min < 0;
  svg.append(h("line", up ? { x1: x, x2: x, y1: top - 4, y2: 22, stroke: "#dc2626", "stroke-width": 2.4, "marker-end": "url(#wc-red)" }
    : { x1: x, x2: x, y1: 14, y2: top - 4, stroke: "#dc2626", "stroke-width": 2.4, "marker-end": "url(#wc-red)" }));
  svg.append(h("text", { x: x + 12, y: 26, "font-size": 12, "font-weight": 700, fill: "#dc2626" }, `P = ${lb(up ? r.P_min : r.P_max)}`));
  if (r.P_min < 0 && !up) svg.append(h("text", { x: x + 12, y: 40, "font-size": 11, fill: "#dc2626" }, `uplift ${lb(-r.P_min)}`));
  if (r.ecc.x || r.ecc.y) svg.append(h("text", { x: x + 12, y: 53, "font-size": 11, fill: "#7c3aed" }, `e = ${[r.ecc.x ? `${f2(r.ecc.x)}" (x)` : "", r.ecc.y ? `${f2(r.ecc.y)}" (y)` : ""].filter(Boolean).join(", ")}`));
  // lateral load about x
  const wx = Object.values(r.loads).reduce((a, v) => a + Math.abs(v.wx), 0);
  if (wx > 0) {
    const xl = x - w / 2 - 46;
    for (let i = 0; i <= 8; i++) {
      const y = top + (bot - top) * i / 8;
      svg.append(h("line", { x1: xl, x2: x - w / 2 - 4, y1: y, y2: y, stroke: "#2563eb", "stroke-width": 1.4, "marker-end": "url(#wc-blue)" }));
    }
    svg.append(h("line", { x1: xl, x2: xl, y1: top, y2: bot, stroke: "#2563eb", "stroke-width": 1.4 }));
    svg.append(h("text", { x: xl - 4, y: top - 8, "font-size": 11, "font-weight": 700, fill: "#1d4ed8", "text-anchor": "middle" }, `w = ${f1(wx)} plf`));
  }
  // braces about the weak axis
  const ly = Number(r.ly), Hh = r.height;
  if (ly === 0) {
    svg.append(h("line", { x1: x + w / 2 + 5, x2: x + w / 2 + 5, y1: top, y2: bot, stroke: "#16a34a", "stroke-width": 3, "stroke-dasharray": "2 4" }));
    svg.append(h("text", { x: x + w / 2 + 12, y: (top + bot) / 2 + 30, "font-size": 11, fill: "#16a34a" }, "braced about y"));
  } else {
    const n = Math.max(0, Math.round(Hh / ly) - 1);
    for (let i = 1; i <= n; i++) {
      const y = top + (bot - top) * i / (n + 1);
      svg.append(h("line", { x1: x + w / 2, x2: x + w / 2 + 40, y1: y, y2: y, stroke: "#16a34a", "stroke-width": 2 }));
      svg.append(h("text", { x: x + w / 2 + 44, y: y + 4, "font-size": 11, fill: "#16a34a" }, "y brace"));
    }
  }
  // height dimension
  const xd = 40;
  svg.append(h("path", { d: `M${xd},${top}V${bot}M${xd - 6},${top}h12M${xd - 6},${bot}h12`, stroke: "#64748b", fill: "none" }));
  svg.append(h("text", { x: xd - 6, y: (top + bot) / 2, "font-size": 12, "font-weight": 700, fill: "#334155", "text-anchor": "middle", transform: `rotate(-90 ${xd - 6} ${(top + bot) / 2})` }, `${fmt(Hh, 2)} ft`));
  svg.append(h("text", { x: W / 2, y: bot + 38, "text-anchor": "middle", "font-size": 13, "font-weight": 700, fill: "#0f172a" }, m.name));
  svg.append(h("text", { x: W / 2, y: bot + 54, "text-anchor": "middle", "font-size": 11, fill: "#64748b" },
    `le/d = ${f1(r.sl_x)} (x)${r.sl_y ? ` · le/b = ${f1(r.sl_y)} (y)` : ""}`));
  return svg;
}

// Cross-section with plies, axes and the load eccentricity.
function section(r) {
  const m = r.member, sc = 150 / Math.max(m.b, m.d, 5.5), bw = m.b * sc, dh = m.d * sc;
  const W = 300, H = 250, x0 = (W - bw) / 2, y0 = (H - 30 - dh) / 2 + 6, cx = x0 + bw / 2, cy = y0 + dh / 2;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${H}`, style: { maxHeight: "250px" } });
  svg.append(h("rect", { x: x0, y: y0, width: bw, height: dh, fill: WOOD, stroke: WOOD_LINE, "stroke-width": 1.4 }));
  for (let i = 1; i < m.plies; i++) svg.append(h("line", { x1: x0 + bw * i / m.plies, x2: x0 + bw * i / m.plies, y1: y0, y2: y0 + dh, stroke: WOOD_LINE, "stroke-width": 1.2 }));
  if (m.kind === "glulam") for (let y = y0 + 1.5 * sc; y < y0 + dh - 1; y += 1.5 * sc) svg.append(h("line", { x1: x0, x2: x0 + bw, y1: y, y2: y, stroke: "#b98a52", "stroke-width": 0.8 }));
  svg.append(h("line", { x1: x0 - 22, x2: x0 + bw + 22, y1: cy, y2: cy, stroke: "#2563eb", "stroke-dasharray": "6 3 1 3" }));
  svg.append(h("line", { x1: cx, x2: cx, y1: y0 - 14, y2: y0 + dh + 14, stroke: "#16a34a", "stroke-dasharray": "6 3 1 3" }));
  svg.append(h("text", { x: x0 + bw + 26, y: cy + 4, "font-size": 12, "font-weight": 700, fill: "#2563eb" }, "x"));
  svg.append(h("text", { x: cx + 5, y: y0 - 8, "font-size": 12, "font-weight": 700, fill: "#16a34a" }, "y"));
  const ey = Math.min(r.ecc.x, m.d / 2) * sc, ex = Math.min(r.ecc.y, m.b / 2) * sc;
  if (r.ecc.x || r.ecc.y) svg.append(h("circle", { cx: cx + ex, cy: cy - ey, r: 4.5, fill: "#dc2626" }),
    h("text", { x: cx + ex + 8, y: cy - ey - 6, "font-size": 11, fill: "#dc2626", "font-weight": 700 }, "P"));
  svg.append(h("text", { x: cx, y: y0 + dh + 30, "text-anchor": "middle", "font-size": 12, fill: "#475569" }, `b = ${frac(m.b)}"`));
  svg.append(h("text", { x: x0 - 28, y: cy + 4, "text-anchor": "end", "font-size": 12, fill: "#475569" }, `d = ${frac(m.d)}"`));
  return svg;
}

function combosTable(r) {
  const gov = Math.max(...r.combos.map(c => Math.max(c.axial || 0, c.combined || 0)));
  return h("div", { class: "scroll-x" }, h("table", { class: "data" },
    h("thead", {}, h("tr", {}, h("th", {}, "Combination"), h("th", { class: "num" }, "CD"), h("th", { class: "num" }, "P (lb)"), h("th", { class: "num" }, "Mx (lb-ft)"), h("th", { class: "num" }, "My (lb-ft)"), h("th", { class: "num" }, "Axial"), h("th", { class: "num" }, "Combined"))),
    h("tbody", {}, r.combos.map(c => {
      const worst = Math.max(c.axial || 0, c.combined || 0);
      const cell = v => v === null || v === undefined ? "–" : h("b", { class: "c-" + dcrClass(v) }, f2(v));
      return h("tr", { class: worst === gov && gov > 0 ? "hl" : "" }, h("td", {}, c.combo, " ", h("span", { class: "ref" }, c.ref)), h("td", { class: "num" }, fmt(c.CD, 2)),
        h("td", { class: "num" }, f0(c.P)), h("td", { class: "num" }, f0(c.Mx)), h("td", { class: "num" }, f0(c.My)), h("td", { class: "num" }, cell(c.axial)), h("td", { class: "num" }, cell(c.combined)));
    }))));
}

export default simpleModule({
  id: "woodcolumn", title: "Wood column", icon: "woodcolumn", group: "Wood", endpoint: "/api/woodcolumn",
  sub: "Studs, posts, glulam and SCL columns per the NDS (ASD): column stability CP, combined bending + axial, eccentric load, bearing",
  defaults: () => ({ name: "P-1", kind: "sawn", member: "4x6 DF-L No.2", custom: false, grade: "DF-L No.2", b: 1.5, d: 5.5, plies: 2,
    height: 10, lx: 10, ly: 10, Kex: 1, Key: 1, P: { D: 2500, L: 4000, Lr: 0, S: 0, W: 0, E: 0 }, ex: 0, ey: 0,
    wx_psf: 0, trib_in: 16, wx_plf: 0, wx_type: "W", wy_plf: 0, wy_type: "W", Mx: 0, Mx_type: "D", My: 0, My_type: "D",
    wet: false, temp: "normal", repetitive: false, builtup: "nailed", plate: "none", plate_end: false, self_weight: true, SDS: 1.0, defl_limit: 240 }),
  inputs(s, ctx) {
    if (!CAT) cached("/api/woodcolumn/catalog").then(c => { CAT = c; ctx.changed(true); }).catch(() => {});
    const names = CAT ? CAT.members.filter(m => m.kind === s.kind).map(m => m.name) : [];
    if (!names.includes(s.member)) names.unshift(s.member);
    const grades = CAT ? CAT.grades[s.kind] || [] : [s.grade];
    const on = k => {
      if (k === "kind") {
        const first = CAT && CAT.members.find(m => m.kind === s.kind);
        if (first) s.member = first.name;
        if (CAT) s.grade = CAT.grades[s.kind][0];
        if (s.kind !== "sawn") s.plies = 1;
        return ctx.changed(true);
      }
      if (k === "height") { if (Number(s.lx) > 0) s.lx = s.height; if (Number(s.ly) > 0) s.ly = s.height; return ctx.changed(true); }
      ctx.changed(k === "custom" || k === "plate" || k === "member");
    };
    const size = async () => {
      try {
        const list = await api("/api/woodcolumn/design", { model: s });
        ctx.setExtra(card("Lightest members that work", list.length ? h("div", { class: "opt-list" }, list.map(o => h("div", { class: "opt", style: { gridTemplateColumns: "minmax(170px, 1.3fr) 1.4fr auto" },
          onclick: () => { s.custom = false; s.kind = o.kind; s.member = o.member; ctx.setExtra(null); ctx.changed(true); } },
          h("b", {}, o.member), h("span", { class: "m" }, `${o.kind_label} · ${f1(o.plf)} plf · DCR ${f2(o.max_dcr)}`), h("span", { class: "btn sm" }, "Use"))))
          : h("div", { class: "help" }, "No catalog member works. Reduce the unbraced length or the load, or check the slenderness limit."),
          { hint: "two lightest per product, same bracing and loads", right: [h("button", { class: "btn sm ghost", onclick: () => ctx.setExtra(null) }, "Close")] }));
      } catch (e) { toast(e.message); }
    };
    const builtup = s.custom ? Number(s.plies) > 1 : /^\(\d\)/.test(s.member);
    return [
      card("Member", fields(s, [
        { key: "name", label: "Mark", type: "text" },
        { key: "kind", label: "Product", type: "select", options: KINDS },
        { key: "member", label: "Member", type: "select", options: names, cls: "span2", show: st => !st.custom },
        { key: "grade", label: "Grade", type: "select", options: grades, cls: "span2", show: st => st.custom },
        { key: "b", label: "b (one ply)", type: "num", unit: "in", show: st => st.custom, help: "Width along the wall; thickness of one ply for built-up members" },
        { key: "d", label: "d", type: "num", unit: "in", show: st => st.custom, help: "Depth for bending about x" },
        { key: "plies", label: "Plies", type: "select", numeric: true, options: [1, 2, 3, 4, 5], show: st => st.custom && st.kind === "sawn" },
        { key: "custom", label: "Custom size", type: "check" },
        { key: "builtup", label: "Plies fastened", type: "select", options: [["nailed", "Nailed (Kf 0.6)"], ["bolted", "Bolted (Kf 0.75)"]], show: () => builtup },
        { key: "repetitive", label: "Repetitive member (Cr)", type: "check", show: st => st.kind === "sawn" },
      ], on), { right: [h("button", { class: "btn sm primary", onclick: size }, icon("bolt"), "Size it")] }),
      card("Height and bracing", fields(s, [
        { key: "height", label: "Height", type: "num", unit: "ft" },
        { key: "defl_limit", label: "Lateral deflection L/", type: "select", numeric: true, options: [120, 180, 240, 360, 600] },
        { key: "lx", label: "Unbraced lx", type: "num", unit: "ft", help: "Buckling about x (uses d)" },
        { key: "ly", label: "Unbraced ly", type: "num", unit: "ft", help: "Buckling about y (uses b); 0 when sheathing braces the weak axis" },
        { key: "Kex", label: "Ke (x)", type: "num" },
        { key: "Key", label: "Ke (y)", type: "num" },
      ], on), { hint: "ly = 0 for a sheathed stud" }),
      card("Axial load", fields(s, [
        ...TYPES.map(t => ({ key: "P." + t, label: `P ${t}`, type: "num", unit: "lb" })),
        { key: "ex", label: "Eccentricity ex", type: "num", unit: "in", help: "Offset along d, bending about x" },
        { key: "ey", label: "Eccentricity ey", type: "num", unit: "in", help: "Offset along b, bending about y" },
        { key: "self_weight", label: "Add self weight", type: "check" },
        { key: "SDS", label: "SDS", type: "num", show: st => Number((st.P || {}).E) > 0 || Number((st.P || {}).E) < 0 || [st.wx_type, st.wy_type, st.Mx_type, st.My_type].includes("E") },
      ], on, 3), { hint: "+ compression, − uplift · W and E at strength level" }),
      card("Lateral load and moments", fields(s, [
        { key: "wx_psf", label: "Pressure on wall", type: "num", unit: "psf" },
        { key: "trib_in", label: "Tributary width", type: "num", unit: "in" },
        { key: "wx_plf", label: "Line load, about x", type: "num", unit: "plf" },
        { key: "wx_type", label: "Type", type: "select", options: TYPES },
        { key: "wy_plf", label: "Line load, about y", type: "num", unit: "plf" },
        { key: "wy_type", label: "Type", type: "select", options: TYPES },
        { key: "Mx", label: "End moment Mx", type: "num", unit: "lb-ft" },
        { key: "Mx_type", label: "Type", type: "select", options: TYPES },
        { key: "My", label: "End moment My", type: "num", unit: "lb-ft" },
        { key: "My_type", label: "Type", type: "select", options: TYPES },
      ], on), { collapsible: true, collapsed: !(s.wx_psf || s.wx_plf || s.wy_plf || s.Mx || s.My), hint: "psf × tributary width is added to the line load" }),
      card("Service conditions and bearing", fields(s, [
        { key: "wet", label: "Wet service", type: "check" },
        { key: "temp", label: "Temperature", type: "select", options: [["normal", "T ≤ 100°F"], ["100-125", "100–125°F"], ["125-150", "125–150°F"]] },
        { key: "plate", label: "Bears on plate", type: "select", options: [["none", "No wood plate"], ["DF-L", "DF-L plate"], ["Hem-Fir", "Hem-Fir plate"], ["SPF", "SPF plate"], ["Southern Pine", "Southern Pine plate"]] },
        { key: "plate_end", label: "Within 3 in of plate end", type: "check", show: st => st.plate !== "none" },
      ], on)),
    ];
  },
  results(r, s) {
    const m = r.member;
    return [
      banner(r.ok, `${s.name}: ${m.name}`, `${m.kind_label} · ${fmt(r.height, 2)} ft · governing: ${r.governing}`, r.max_dcr),
      card("Key results", h("div", { class: "stat-row", style: { gridTemplateColumns: "repeat(4, 1fr)" } },
        stat("P max", f0(r.P_max), r.P_min < 0 ? `lb · uplift ${f0(-r.P_min)} lb` : "lb, ASD"),
        stat("P allow (CD = 1.0)", f0(r.P_allow_CD1), `lb · CP ${f3(r.CP_CD1)}`),
        stat("le/d", `${f1(Math.max(r.sl_x, r.sl_y))}`, `x ${f1(r.sl_x)} · y ${f1(r.sl_y)} · limit 50`),
        r.M_max.x || r.M_max.y ? stat("M max", f0(Math.max(r.M_max.x, r.M_max.y)), `lb-ft about ${r.M_max.x >= r.M_max.y ? "x" : "y"}`)
          : stat("F'c (CD = 1.0)", f0(r.Fc_p_CD1), "psi"))),
      h("div", { class: "cols2" }, card("Elevation", elevation(r, s)), card("Section", section(r))),
      card("Checks", checksTable(r.checks)),
      card("Load combinations", combosTable(r), { collapsible: true, hint: "ratios of the governing check in each ASD combination" }),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Wood Column", ok: r.ok, summary: `${r.member.name} · ${fmt(r.height, 2)} ft`, code: "NDS 2018 / ASCE 7-22 (ASD)",
      foot: "Generated by Steel Designer. Allowable stress design per the AWC NDS with ASCE 7-22 load combinations. The engineer of record is responsible for verifying inputs, assumptions and results.",
      sections: [{ title: "Elevation", node: elevation(r, s) }, { title: "Checks", node: checksTable(r.checks) }, { title: "Load combinations", node: combosTable(r) },
        { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
