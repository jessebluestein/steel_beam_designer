// Column / beam-column module.
import { h, api, fmt, f1, f2, icon, toast } from "../core.js";
import { fields, card, rowTable } from "../form.js";
import { banner, dcrBars, checksTable, stepsView, kv, stat, notesList, propsTable, xyChart } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

const FAMILIES = [["W", "W shapes"], ["HSS", "Rectangular HSS"], ["HSSR", "Round HSS"], ["PIPE", "Pipe"], ["HP", "HP shapes"], ["WT", "WT tees"], ["C", "C channels"], ["MC", "MC channels"], ["L", "Single angles"], ["2L", "Double angles"]];
const GRADES = { W: ["A992", "A572 Gr. 50", "A913 Gr. 65", "A36"], HP: ["A572 Gr. 50", "A992"], HSS: ["A500 Gr. C", "A500 Gr. B", "A1085"], HSSR: ["A500 Gr. C", "A500 Gr. B", "A1085"], PIPE: ["A53 Gr. B", "A500 Gr. C"], WT: ["A992", "A36"], C: ["A36", "A572 Gr. 50"], MC: ["A36", "A572 Gr. 50"], L: ["A36", "A572 Gr. 50", "A529 Gr. 50"], "2L": ["A36", "A572 Gr. 50"] };
const DEF_SHAPE = { W: "W10x33", HP: "HP10x42", HSS: "HSS6x6x1/4", HSSR: "HSS6.625x0.250", PIPE: "Pipe5STD", WT: "WT6x20", C: "C8x11.5", MC: "MC8x20", L: "L4x4x3/8", "2L": "2L4x4x3/8x3/8" };

function sketch(s, r) {
  const W = 300, H = 380, x = 150, top = 40, bot = 320;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${H}`, style: { maxHeight: "380px" } });
  svg.append(h("defs", {}, h("marker", { id: "carr", viewBox: "0 0 10 10", refX: 5, refY: 9, markerWidth: 8, markerHeight: 8, orient: "auto" }, h("path", { d: "M0,0 L10,0 L5,10 z", fill: "#0f172a" })),
    h("pattern", { id: "chatch", width: 6, height: 6, patternUnits: "userSpaceOnUse", patternTransform: "rotate(45)" }, h("line", { x1: 0, y1: 0, x2: 0, y2: 6, stroke: "#64748b", "stroke-width": 1.5 }))));
  svg.append(h("rect", { x: x - 9, y: top, width: 18, height: bot - top, fill: "#cbd5e1", stroke: "#334155", "stroke-width": 1.2 }));
  svg.append(h("rect", { x: x - 40, y: bot, width: 80, height: 10, fill: "url(#chatch)", stroke: "#64748b" }));
  const P = r ? r.gov.Pu : null;
  svg.append(h("line", { x1: x, x2: x, y1: 2, y2: top - 4, stroke: "#dc2626", "stroke-width": 2.4, "marker-end": "url(#carr)" }));
  svg.append(h("text", { x: x + 10, y: 16, "font-size": 12, "font-weight": 700, fill: "#dc2626" }, P !== null ? `Pu = ${f1(P)} k` : "P"));
  const Hh = Number(s.height) || 1;
  const Ly = Number(s.Ly) || Hh;
  const n = Math.max(0, Math.round(Hh / Ly) - 1);
  for (let i = 1; i <= n; i++) {
    const y = top + (bot - top) * i / (n + 1);
    svg.append(h("line", { x1: x + 9, x2: x + 60, y1: y, y2: y, stroke: "#16a34a", "stroke-width": 2 }), h("text", { x: x + 64, y: y + 4, "font-size": 11, fill: "#16a34a" }, "weak-axis brace"));
  }
  svg.append(h("line", { x1: 60, x2: 60, y1: top, y2: bot, stroke: "#3b82f6" }), h("line", { x1: 54, x2: 66, y1: top, y2: top, stroke: "#3b82f6" }), h("line", { x1: 54, x2: 66, y1: bot, y2: bot, stroke: "#3b82f6" }));
  svg.append(h("text", { x: 52, y: (top + bot) / 2, "text-anchor": "end", "font-size": 12, "font-weight": 700, fill: "#1d4ed8" }, `${fmt(Hh, 1)} ft`));
  svg.append(h("text", { x: x, y: bot + 28, "text-anchor": "middle", "font-size": 12, "font-weight": 700 }, s.shape));
  svg.append(h("text", { x: x, y: bot + 42, "text-anchor": "middle", "font-size": 11, fill: "#64748b" }, `Kx = ${s.Kx}, Ky = ${s.Ky}`));
  if (r && (r.gov.Mux > 0 || r.gov.Muy > 0)) svg.append(h("text", { x: x + 16, y: top + 18, "font-size": 11, fill: "#7c3aed" }, `Mux = ${f1(r.gov.Mux)} k-ft`));
  return svg;
}

export default simpleModule({
  id: "column", title: "Column", icon: "column", group: "Members", endpoint: "/api/column/analyze",
  sub: "Axial compression and combined axial + bending, with B1 second-order amplification",
  defaults: () => ({
    name: "C-1", family: "W", shape: "W10x33", grade: "A992", height: 12, Kx: 1, Ky: 1, Kz: 1, Lx: 12, Ly: 12, Lz: "", Lb: "", Cb: 1.0, self_weight: true,
    loads: [{ type: "D", P: 45, Mx_top: 0, Mx_bot: 0, My_top: 0, My_bot: 0, Vx: 0, Vy: 0, desc: "floor + roof dead" },
      { type: "L", P: 60, Mx_top: 12, Mx_bot: 0, My_top: 0, My_bot: 0, Vx: 0, Vy: 0, desc: "floor live, beam eccentricity" },
      { type: "Lr", P: 15, Mx_top: 0, Mx_bot: 0, My_top: 0, My_bot: 0, Vx: 0, Vy: 0, desc: "roof live" }],
    settings: { second_order: "B1", method: "ELM", transverse_x: false, transverse_y: false, L_companion: 1.0, SDS: 1.0, seismic_factor: "rho", rho: 1.3, omega0: 2.5, angle_conn: "concentric" },
  }),
  payload: s => s,
  inputs(s, ctx) {
    const onCh = k => {
      if (k === "family") { s.shape = DEF_SHAPE[s.family]; s.grade = GRADES[s.family][0]; ctx.changed(true); return; }
      if (k === "height") { s.Lx = s.height; s.Ly = s.height; ctx.changed(true); return; }
      ctx.changed(false);
    };
    const opt = async () => {
      try {
        const list = await api("/api/column/design", { model: s, families: [s.family], count: 8, square_only: s.family === "HSS" && s._square });
        ctx.setExtra(card("Lightest passing shapes", list.length ? h("div", { class: "opt-list" }, list.map(o => h("div", { class: "opt", onclick: () => { s.shape = o.shape; ctx.setExtra(null); ctx.changed(true); } },
          h("b", {}, o.shape), h("span", { class: "m" }, `${f1(o.W)} plf · φPn ${f1(o.phiPn)} k · DCR ${f2(o.max_dcr)}`), h("span", { class: "btn sm" }, "Use")))) : h("div", { class: "help" }, "No passing shape in this family."),
          { right: [h("button", { class: "btn sm ghost", onclick: () => ctx.setExtra(null) }, "Close")] }));
      } catch (e) { toast(e.message); }
    };
    return [
      card("Member", fields(s, [
        { key: "name", label: "Mark", type: "text" },
        { key: "family", label: "Shape type", type: "select", options: FAMILIES },
        { key: "shape", label: "Shape", type: "shape", families: st => [st.family] },
        { key: "grade", label: "Steel", type: "select", options: st => GRADES[st.family] || ["A992"] },
        { key: "height", label: "Height", type: "num", unit: "ft" },
        { key: "self_weight", label: "Self weight", type: "check" },
      ], onCh, 3), { right: [h("button", { class: "btn sm primary", onclick: opt }, icon("bolt"), "Size it")] }),
      card("Effective length", h("div", {}, fields(s, [
        { key: "Kx", label: "Kx", type: "num" }, { key: "Lx", label: "Lx (strong)", type: "num", unit: "ft" },
        { key: "Ky", label: "Ky", type: "num" }, { key: "Ly", label: "Ly (weak)", type: "num", unit: "ft" },
        { key: "Kz", label: "Kz", type: "num" }, { key: "Lz", label: "Lz (torsion)", type: "num", unit: "ft", placeholder: "= Ly" },
        { key: "Lb", label: "Lb for flexure", type: "num", unit: "ft", placeholder: "= Ly" }, { key: "Cb", label: "Cb", type: "num" },
        { key: "settings.angle_conn", label: "Single angle connection", type: "select", options: [["concentric", "Concentric"], ["long", "Through long leg (E5)"], ["short", "Through short leg (E5)"]], show: st => st.family === "L", cls: "full" },
      ], onCh, 2), h("div", { class: "help", style: { marginTop: "8px" } }, "K = 1.0 for pinned-end members in braced frames. Use the direct analysis method for sway frames."))),
      card("Loads (unfactored, by type)", rowTable(s.loads, [
        { key: "type", label: "Type", type: "type", width: "60px" },
        { key: "P", label: "P (k)", type: "num" }, { key: "Mx_top", label: "Mx top", type: "num" }, { key: "Mx_bot", label: "Mx bot", type: "num" },
        { key: "My_top", label: "My top", type: "num" }, { key: "My_bot", label: "My bot", type: "num" },
        { key: "Vx", label: "Vx", type: "num" },
      ], () => ctx.changed(), { addLabel: "Load", newRow: () => ({ type: "D", P: 0, Mx_top: 0, Mx_bot: 0, My_top: 0, My_bot: 0, Vx: 0, Vy: 0 }) }),
      { hint: "P compression +; moments in k-ft, same sign top & bottom = single curvature" }),
      card("Analysis settings", fields(s, [
        { key: "settings.second_order", label: "Second-order effects", type: "select", options: [["B1", "Amplify with B1 (App. 8)"], ["none", "Moments already 2nd order"]] },
        { key: "settings.method", label: "Stability method", type: "select", options: [["ELM", "Effective length"], ["DAM", "Direct analysis"]] },
        { key: "settings.transverse_x", label: "Transverse load between supports (Cm = 1)", type: "check", cls: "full" },
        { key: "settings.L_companion", label: "Companion L factor", type: "select", options: [[1.0, "1.0"], [0.5, "0.5"]], numeric: true },
        { key: "settings.SDS", label: "SDS", type: "num" },
        { key: "settings.seismic_factor", label: "Seismic factor", type: "select", options: [["rho", "ρ"], ["omega", "Ω0"]] },
        { key: "settings.rho", label: "ρ / Ω0", type: "num" },
      ], onCh), { collapsible: true, collapsed: true }),
    ];
  },
  results(r, s) {
    const c = r.compression;
    const pts = r.combos.map(x => ({ x: x.Mux, y: Math.max(x.Pu, 0), color: x === r.gov ? "#dc2626" : "#f97316", r: x === r.gov ? 5.5 : 3.5, title: `${x.combo}: Pu ${f1(x.Pu)} k, Mux ${f1(x.Mux)} k-ft, DCR ${f2(x.dcr)}` }));
    const Lc = Math.max(s.Kx * s.Lx, s.Ky * s.Ly);
    return [
      banner(r.ok, `${r.section.name} · ${s.name}`, `${r.section.grade} (Fy = ${r.section.Fy} ksi) · governed by ${r.governing.charAt(0).toLowerCase() + r.governing.slice(1)}`, r.max_dcr),
      h("div", { class: "cols2" },
        card("Demand / capacity", dcrBars(r.checks.filter(x => x.dcr !== null).map(x => [x.name.replace(/\s*\(.*\)/, ""), x.dcr, x.name]))),
        card("Key results", h("div", { class: "stat-row" },
          stat("φc Pn", f1(c.phiPn), `${c.mode} · Fcr ${f1(c.Fcr)} ksi`),
          stat("Pu (gov.)", f1(r.gov.Pu), r.gov.combo),
          r.flexure_x ? stat("φb Mnx", f1(r.flexure_x.phiMn_kft), r.flexure_x.limit_state) : null,
          r.flexure_y ? stat("φb Mny", f1(r.flexure_y.phiMn_kft), r.flexure_y.limit_state) : null,
          stat("Lc/r", f1(c.KL_r_max), c.slender ? "slender elements (E7)" : "nonslender")))),
      h("div", { class: "cols3" },
        card("Elevation", sketch(s, r)),
        card("P–M interaction (x-axis)", r.charts.pm.length ? xyChart({ curves: [{ pts: r.charts.pm, color: "#2563eb", fill: true }], points: pts, xLabel: "Mux (kip-ft)", yLabel: "Pu (kip)" }) : h("div", { class: "help" }, "No flexure for this shape.")),
        card("Column curve φcPn vs Lc", xyChart({ curves: [{ pts: r.charts.column_curve, color: "#0891b2", fill: true }], points: [{ x: Lc, y: c.phiPn, label: `${f1(c.phiPn)} k`, color: "#dc2626" }], xLabel: "Lc (ft)", yLabel: "φcPn (kip)" }))),
      card("Checks", checksTable(r.checks)),
      card("Load combinations (ASCE 7-22 LRFD)", h("div", { class: "scroll-x scroll-y" }, h("table", { class: "data" },
        h("thead", {}, h("tr", {}, ["Combination", "Pu (k)", "Mux (k-ft)", "Muy (k-ft)", "Cmx", "B1x", "B1y", "Eq.", "DCR"].map(t => h("th", { class: t === "Combination" ? "" : "num" }, t)))),
        h("tbody", {}, r.combos.map(x => h("tr", { class: x === r.gov || (x.combo === r.gov.combo && x.dcr === r.gov.dcr) ? "hl" : "" },
          h("td", {}, x.combo), h("td", { class: "num" }, f1(x.Pu)), h("td", { class: "num" }, f1(x.Mux)), h("td", { class: "num" }, f1(x.Muy)),
          h("td", { class: "num" }, f2(x.Cmx)), h("td", { class: "num" }, f2(x.B1x)), h("td", { class: "num" }, f2(x.B1y)), h("td", { class: "num" }, x.eq), h("td", { class: "num" }, h("b", {}, f2(x.dcr))))))))),
      h("div", { class: "cols2" },
        card("Calculation", stepsView(r.steps)),
        h("div", {},
          card(`Section · ${r.section.name}`, propsTable(r.section, ["W", "A", "d", "bf", "tw", "tf", "Ht", "B", "tdes", "OD", "b", "t", "Ix", "Zx", "rx", "Iy", "Zy", "ry", "J", "Cw", "rz", "ro", "H"])),
          card("Element slenderness (Table B4.1a)", h("table", { class: "data" }, h("thead", {}, h("tr", {}, ["Element", "λ", "λr", ""].map(t => h("th", {}, t)))),
            h("tbody", {}, r.elements.map(e => h("tr", {}, h("td", {}, e.name), h("td", { class: "num" }, f2(e.lam)), h("td", { class: "num" }, f2(e.lam_r)), h("td", {}, h("span", { class: "pill " + (e.slender ? "bad" : "ok") }, e.slender ? "slender" : "nonslender"))))))),
          card("Notes", notesList([...r.notes, c.note].filter(Boolean))))),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Steel Column", ok: r.ok, summary: `${r.section.name} · ${r.section.grade} · H = ${s.height} ft · Kx = ${s.Kx}, Ky = ${s.Ky}`,
      sections: [
        { title: "Checks", node: checksTable(r.checks) },
        { title: "Governing combination", node: kv([["Combination", r.gov.combo], ["Pu", `${f1(r.gov.Pu)} kip`], ["Mux / Muy (amplified)", `${f1(r.gov.Mux)} / ${f1(r.gov.Muy)} kip-ft`], ["B1x / B1y", `${f2(r.gov.B1x)} / ${f2(r.gov.B1y)}`], ["Interaction", `Eq. ${r.gov.eq} = ${f2(r.gov.dcr)}`]]) },
        { title: "Calculation", node: stepsView(r.steps) },
        { title: "Notes", node: notesList(r.notes) },
      ] });
  },
});
