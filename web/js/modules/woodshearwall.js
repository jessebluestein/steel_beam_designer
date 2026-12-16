// Wood-frame shear wall, segmented method (AWC SDPWS-2021, ASD with LRFD reported).
import { h, api, cached, f0, f1, f2, f3, fmt, icon, toast, dcrClass } from "../core.js";
import { fields, card, rowTable } from "../form.js";
import { banner, checksTable, stepsView, notesList, stat } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

// Tabulated wood structural panel combinations (SDPWS-2021 Table 4.3A rows carried by the engine)
const WSP = {
  "Sheathing": { "3/8": ["6d", "8d"], "7/16": ["8d"], "15/32": ["8d", "10d"], "19/32": ["10d"] },
  "Structural I": { "3/8": ["8d"], "7/16": ["8d"], "15/32": ["8d", "10d"] },
};
const SPECIES = ["DF-L", "Southern Pine", "Hem-Fir", "SPF"];
const CASE = { wind: "Wind", seismic: "Seismic" };
let OPT = null;                      // chord list from the server, loaded once

function defs() {
  const mk = (id, color) => h("marker", { id, viewBox: "0 0 10 10", refX: 5, refY: 9, markerWidth: 7, markerHeight: 7, orient: "auto" }, h("path", { d: "M0,0 L10,0 L5,10 z", fill: color }));
  return h("defs", {}, mk("sw-red", "#dc2626"), mk("sw-blue", "#2563eb"), mk("sw-grn", "#15803d"),
    h("pattern", { id: "sw-ply", width: 14, height: 14, patternUnits: "userSpaceOnUse" },
      h("rect", { width: 14, height: 14, fill: "#f3dcb5" }), h("path", { d: "M0 14L14 0M-3 3L3 -3M11 17L17 11", stroke: "#dcb984", "stroke-width": 1 })),
    h("pattern", { id: "sw-hatch", width: 6, height: 6, patternUnits: "userSpaceOnUse", patternTransform: "rotate(45)" }, h("line", { x1: 0, y1: 0, x2: 0, y2: 6, stroke: "#94a3b8", "stroke-width": 1.4 })));
}

// Elevation: segments, openings, holdowns, story shear and the chord forces of the governing case.
function elevation(r) {
  const W = 640, H = 330, L = r.length, hh = r.height;
  const sc = Math.min(540 / L, 190 / hh), x0 = (W - L * sc) / 2, yb = 262, yt = yb - hh * sc;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${H}`, style: { maxHeight: "360px" } });
  svg.append(defs());
  const gov = Object.entries(r.cases).sort((a, b) => Math.max(...b[1].segments.map(s => s.dcr)) - Math.max(...a[1].segments.map(s => s.dcr)))[0];
  const [lc, cs] = gov;
  const byId = Object.fromEntries(cs.segments.map(s => [s.id, s]));
  // foundation and wall outline (plates)
  svg.append(h("rect", { x: x0 - 24, y: yb, width: L * sc + 48, height: 12, fill: "url(#sw-hatch)", stroke: "#94a3b8" }));
  svg.append(h("rect", { x: x0, y: yt, width: L * sc, height: hh * sc, fill: "#fff", stroke: "#94a3b8", "stroke-dasharray": "4 3" }));
  svg.append(h("rect", { x: x0, y: yt - 5, width: L * sc, height: 5, fill: "#e7c08a", stroke: "#8a5a2b" }));
  svg.append(h("rect", { x: x0, y: yb - 4, width: L * sc, height: 4, fill: "#e7c08a", stroke: "#8a5a2b" }));
  // openings between segments: header line
  let prev = 0;
  const gap = (a, b) => { if (b - a > 0.05) svg.append(h("rect", { x: x0 + a * sc + 3, y: yt + hh * sc * 0.2, width: (b - a) * sc - 6, height: hh * sc * 0.8 - 4, fill: "#f8fafc", stroke: "#cbd5e1" }),
    h("text", { x: x0 + (a + b) / 2 * sc, y: yt + hh * sc * 0.62, "text-anchor": "middle", "font-size": 10, fill: "#94a3b8" }, (b - a) * sc > 44 ? "opening" : "")); };
  for (const s of r.segments) {
    gap(prev, s.x); prev = s.x + s.b;
    const xs = x0 + s.x * sc, ws = s.b * sc, g = byId[s.id];
    svg.append(h("rect", { x: xs, y: yt, width: ws, height: hh * sc - 4, fill: s.active ? "url(#sw-ply)" : "#f1f5f9", stroke: s.active ? "#8a5a2b" : "#94a3b8", "stroke-width": 1.3, "stroke-dasharray": s.active ? null : "5 4" }));
    svg.append(h("text", { x: xs + ws / 2, y: yt + 16, "text-anchor": "middle", "font-size": 11, "font-weight": 700, fill: "#7c4a1e" }, ws > 30 ? `${s.id}: ${fmt(s.b, 2)} ft` : `${s.id}`));
    if (!s.active) { svg.append(h("text", { x: xs + ws / 2, y: (yt + yb) / 2, "text-anchor": "middle", "font-size": 10, fill: "#94a3b8" }, "ignored")); continue; }
    if (ws > 46) {
      svg.append(h("text", { x: xs + ws / 2, y: (yt + yb) / 2 - 2, "text-anchor": "middle", "font-size": 12, "font-weight": 700, fill: "#0f172a" }, `${f0(g.v)} plf`));
      svg.append(h("text", { x: xs + ws / 2, y: (yt + yb) / 2 + 13, "text-anchor": "middle", "font-size": 10, fill: "#64748b" }, `h/b ${f2(s.ar)}`));
    }
    // chords, holdowns and chord forces (lateral load pushing to the right)
    svg.append(h("rect", { x: xs, y: yt, width: 4, height: hh * sc - 4, fill: "#c79a5d" }), h("rect", { x: xs + ws - 4, y: yt, width: 4, height: hh * sc - 4, fill: "#c79a5d" }));
    for (const xe of [xs + 6, xs + ws - 6]) svg.append(h("path", { d: `M${xe - 5},${yb - 4}h10v-14h-4v10h-6z`, fill: g.T_net > 0 ? "#475569" : "#cbd5e1", stroke: "#334155", "stroke-width": 0.8 }));
    if (g.T_net > 0) svg.append(h("line", { x1: xs + 2, x2: xs + 2, y1: yb + 30, y2: yb + 14, stroke: "#dc2626", "stroke-width": 2, "marker-end": "url(#sw-red)" }));
    svg.append(h("line", { x1: xs + ws - 2, x2: xs + ws - 2, y1: yb + 14, y2: yb + 30, stroke: "#2563eb", "stroke-width": 2, "marker-end": "url(#sw-blue)" }));
    if (ws > 60) {
      svg.append(h("text", { x: xs + 8, y: yb + 30, "font-size": 10, fill: "#dc2626", "font-weight": 700 }, g.T_net > 0 ? `T ${f0(g.T_net)}` : "no uplift"));
      svg.append(h("text", { x: xs + ws - 8, y: yb + 42, "font-size": 10, fill: "#2563eb", "font-weight": 700, "text-anchor": "end" }, `C ${f0(g.C)}`));
    }
  }
  gap(prev, L);
  // story shear
  svg.append(h("line", { x1: x0 - 62, x2: x0 - 6, y1: yt - 2, y2: yt - 2, stroke: "#15803d", "stroke-width": 2.6, "marker-end": "url(#sw-grn)" }));
  svg.append(h("text", { x: x0 - 16, y: yt - 12, "font-size": 12, "font-weight": 700, fill: "#15803d", "text-anchor": "end" }, `V = ${f0(cs.V_asd)} lb`));
  svg.append(h("text", { x: x0 - 6, y: yt + 14, "font-size": 10, fill: "#15803d", "text-anchor": "end" }, `${CASE[lc]} (ASD)`));
  // dimensions
  svg.append(h("path", { d: `M${x0},${yb + 52}H${x0 + L * sc}M${x0},${yb + 47}v10M${x0 + L * sc},${yb + 47}v10`, stroke: "#64748b", fill: "none" }));
  svg.append(h("text", { x: W / 2, y: yb + 66, "text-anchor": "middle", "font-size": 12, fill: "#334155", "font-weight": 700 }, `${fmt(L, 2)} ft wall · Σbs = ${fmt(r.sum_b, 2)} ft`));
  const xr = x0 + L * sc + 30;
  svg.append(h("path", { d: `M${xr},${yt}V${yb}M${xr - 5},${yt}h10M${xr - 5},${yb}h10`, stroke: "#64748b", fill: "none" }));
  svg.append(h("text", { x: xr + 14, y: (yt + yb) / 2, "text-anchor": "middle", "font-size": 12, fill: "#334155", "font-weight": 700, transform: `rotate(-90 ${xr + 14} ${(yt + yb) / 2})` }, `${fmt(hh, 2)} ft`));
  svg.append(h("text", { x: W / 2, y: 18, "text-anchor": "middle", "font-size": 12, fill: "#0f172a", "font-weight": 700 }, r.sheathing.label));
  return svg;
}

function segmentTable(r) {
  const rows = [];
  for (const [lc, cs] of Object.entries(r.cases)) {
    cs.segments.forEach((g, i) => {
      const d = cs.deflection ? cs.deflection[i] : null;
      rows.push(h("tr", {}, h("td", {}, i === 0 ? h("b", {}, CASE[lc]) : ""), h("td", { class: "num" }, g.id), h("td", { class: "num" }, fmt(g.b, 2)), h("td", { class: "num" }, f2(g.ar)),
        h("td", { class: "num" }, f3(g.factor)), h("td", { class: "num" }, f0(g.F)), h("td", { class: "num" }, f0(g.v)), h("td", { class: "num" }, f0(g.v_allow)),
        h("td", { class: "num" }, h("b", { class: "c-" + dcrClass(g.dcr) }, f2(g.dcr))), h("td", { class: "num" }, f0(g.T_net)), h("td", { class: "num" }, f0(g.C)), h("td", { class: "num" }, d ? f3(d.total) : "–")));
    });
  }
  return h("div", { class: "scroll-x" }, h("table", { class: "data" },
    h("thead", {}, h("tr", {}, ["Case", "Seg.", "bs (ft)", "h/bs", "Factor", "F (lb)", "v (plf)", "Allow. (plf)", "DCR", "Uplift T (lb)", "Chord C (lb)", "δ (in)"].map((t, i) => h("th", { class: i ? "num" : "" }, t)))),
    h("tbody", {}, rows)));
}

function lrfdTable(r) {
  return h("table", { class: "data" },
    h("thead", {}, h("tr", {}, h("th", {}, "LRFD"), h("th", { class: "num" }, "vu (plf)"), h("th", { class: "num" }, "φD·vn (plf)"), h("th", { class: "num" }, "Ratio"), h("th", {}, ""))),
    h("tbody", {}, r.lrfd.map(l => h("tr", {}, h("td", {}, `${CASE[l.case]} (φD = ${l.phi})`), h("td", { class: "num" }, f0(l.vu)), h("td", { class: "num" }, f0(l.phi_vn)),
      h("td", { class: "num" }, h("b", { class: "c-" + dcrClass(l.dcr) }, f2(l.dcr))), h("td", {}, h("span", { class: "pill " + (l.ok ? "ok" : "bad") }, l.ok ? "OK" : "NG"))))));
}

export default simpleModule({
  id: "woodshearwall", title: "Wood shear wall", icon: "shearwall", group: "Wood", endpoint: "/api/woodshearwall",
  sub: "Segmented wood-frame shear wall per SDPWS-2021: unit shear, aspect ratio, chords and holdowns, deflection and drift, anchor bolts",
  defaults: () => ({ name: "SW-1", length: 24, height: 9, segments: [{ x: 0, b: 6 }, { x: 16, b: 8 }], V_wind: 4200, V_seismic: 5600,
    material: "wsp", grade: "Sheathing", thickness: "15/32", panel: "OSB", nail: "8d", spacing: 4, sides: "one", blocked: true, field_spacing: 12,
    stud_spacing: 16, species: "DF-L", method: "capacity", w_dead: 200, wall_psf: 10, w_live: 0, w_roof: 0, roof_type: "S", chord_trib: 1.33, SDS: 1.0,
    chord: "(2) 2x6 DF-L No.2", chord_at_end: true, holdown_cap: 4500, holdown_defl: 0.125, Cd: 4, Ie: 1, drift_limit: 0.025, sdc_def: true,
    framing_3x: true, bolt: "5/8", bolt_spacing: 32, sill: "2x", sill_species: "DF-L" }),
  inputs(s, ctx) {
    if (!OPT) cached("/api/woodshearwall/options").then(o => { OPT = o; ctx.changed(true); }).catch(() => {});
    const chords = OPT ? OPT.chords.slice() : [];
    if (!chords.includes(s.chord)) chords.unshift(s.chord);
    const wsp = s.material !== "gypsum";
    const fix = () => {              // keep grade / thickness / nail on a tabulated row
      if (!wsp) { if (![7, 4].includes(Number(s.spacing))) s.spacing = 7; if (s.sides === "gyp") s.sides = "one"; return; }
      if (!WSP[s.grade]) s.grade = "Sheathing";
      if (!WSP[s.grade][s.thickness]) s.thickness = Object.keys(WSP[s.grade])[1];
      if (!WSP[s.grade][s.thickness].includes(s.nail)) s.nail = WSP[s.grade][s.thickness][0];
      if (![6, 4, 3, 2].includes(Number(s.spacing))) s.spacing = 6;
      if (!s.blocked) s.spacing = 6;
    };
    const on = k => { const redraw = ["material", "grade", "thickness", "nail", "blocked", "sides"].includes(k); if (redraw) fix(); ctx.changed(redraw); };
    const size = async () => {
      try {
        const list = await api("/api/woodshearwall/design", { model: s, count: 6 });
        ctx.setExtra(card("Lightest sheathing that works", list.length ? h("div", { class: "opt-list" }, list.map(o => h("div", { class: "opt", style: { gridTemplateColumns: "minmax(230px, 1.6fr) 1.2fr auto" },
          onclick: () => { Object.assign(s, { material: "wsp", blocked: true, sides: o.sides, spacing: o.spacing, grade: o.grade, thickness: o.thickness, nail: o.nail }); if (o.needs_3x) s.framing_3x = true; ctx.setExtra(null); ctx.changed(true); } },
          h("b", {}, o.label), h("span", { class: "m" }, `vn ${f0(o.vn)} plf · DCR ${f2(o.max_dcr)}${o.needs_3x ? " · 3x framing" : ""} · bolts ≤ ${o.bolt_spacing} in`), h("span", { class: "btn sm" }, "Use"))))
          : h("div", { class: "help" }, "No tabulated sheathing works on these segments. Add wall length or reduce the aspect ratios."),
          { hint: "shear and drift checks, blocked wood structural panels", right: [h("button", { class: "btn sm ghost", onclick: () => ctx.setExtra(null) }, "Close")] }));
      } catch (e) { toast(e.message); }
    };
    return [
      card("Wall", [fields(s, [
        { key: "name", label: "Mark", type: "text" },
        { key: "method", label: "Shear to segments", type: "select", options: [["capacity", "By capacity (2bs/h)"], ["deflection", "Equal deflection"]] },
        { key: "length", label: "Wall line length", type: "num", unit: "ft" },
        { key: "height", label: "Wall height", type: "num", unit: "ft" },
      ], on),
      h("div", { class: "help", style: { margin: "10px 0 4px" } }, "Full-height segments (start measured from the left end)"),
      rowTable(s.segments, [{ key: "x", label: "Start (ft)", type: "num" }, { key: "b", label: "Length bs (ft)", type: "num" }], () => ctx.changed(false),
        { addLabel: "Add segment", newRow: rows => { const l = rows[rows.length - 1]; return { x: l ? Number(l.x || 0) + Number(l.b || 0) + 4 : 0, b: 4 }; }, empty: "No segments: the whole wall length is used" })]),
      card("Story shear on this wall line", fields(s, [
        { key: "V_wind", label: "Wind W", type: "num", unit: "lb" },
        { key: "V_seismic", label: "Seismic E (incl. ρ)", type: "num", unit: "lb" },
        { key: "SDS", label: "SDS", type: "num" },
        { key: "sdc_def", label: "SDC D, E or F", type: "check" },
      ], on), { hint: "strength level; ASD uses 0.6W and 0.7E" }),
      card("Sheathing and nailing", fields(s, [
        { key: "material", label: "Sheathing", type: "select", options: [["wsp", "Wood structural panel"], ["gypsum", "1/2 in gypsum wallboard"]], cls: "span2" },
        { key: "grade", label: "Panel grade", type: "select", options: Object.keys(WSP), show: () => wsp },
        { key: "thickness", label: "Thickness", type: "select", options: Object.keys(WSP[s.grade] || WSP.Sheathing).map(t => [t, t + " in"]), show: () => wsp },
        { key: "nail", label: "Nail (common)", type: "select", options: ((WSP[s.grade] || {})[s.thickness] || ["8d"]), show: () => wsp },
        { key: "spacing", label: wsp ? "Edge nail spacing" : "Fastener spacing", type: "select", numeric: true, options: (wsp ? (s.blocked ? [6, 4, 3, 2] : [6]) : [7, 4]).map(v => [v, v + " in o.c."]) },
        { key: "panel", label: "Panel type", type: "select", options: ["OSB", ["Plywood", "Plywood (3-ply)"]], show: () => wsp },
        { key: "sides", label: "Faces sheathed", type: "select", options: wsp ? [["one", "One face"], ["two", "Both faces, same"], ["gyp", "Panel + gypsum back"]] : [["one", "One face"], ["two", "Both faces"]] },
        { key: "blocked", label: "Blocked panel edges", type: "check" },
        { key: "gyp_blocked", label: "Gypsum face blocked", type: "check", show: st => wsp && st.sides === "gyp" },
        { key: "field_spacing", label: "Field nail spacing", type: "select", numeric: true, options: [[12, "12 in o.c."], [6, "6 in o.c."]], show: st => wsp && !st.blocked },
        { key: "stud_spacing", label: "Stud spacing", type: "select", numeric: true, options: [12, 16, 24].map(v => [v, v + " in o.c."]) },
        { key: "species", label: "Framing species", type: "select", options: SPECIES, show: () => wsp },
        { key: "framing_3x", label: "3x framing at panel joints", type: "check", show: () => wsp },
      ], on), { right: [h("button", { class: "btn sm primary", onclick: size }, icon("bolt"), "Size it")] }),
      card("Gravity load on the wall", fields(s, [
        { key: "w_dead", label: "Dead on wall", type: "num", unit: "plf" },
        { key: "wall_psf", label: "Wall weight", type: "num", unit: "psf" },
        { key: "w_live", label: "Floor live", type: "num", unit: "plf" },
        { key: "w_roof", label: "Roof load", type: "num", unit: "plf" },
        { key: "roof_type", label: "Roof load type", type: "select", options: [["S", "Snow"], ["Lr", "Roof live"]] },
        { key: "chord_trib", label: "Chord tributary", type: "num", unit: "ft", help: "Length of wall whose gravity load the end post carries" },
      ], on), { hint: "dead load resists uplift" }),
      card("Chords and holdowns", fields(s, [
        { key: "chord", label: "End post (chord)", type: "select", options: chords, cls: "span2" },
        { key: "holdown_cap", label: "Holdown allowable", type: "num", unit: "lb", help: "ASD allowable tension; 0 to skip the check" },
        { key: "holdown_defl", label: "Deflection at allowable", type: "num", unit: "in", help: "Total vertical elongation Δa of the holdown assembly at its allowable load" },
        { key: "chord_at_end", label: "Post at end of sill plate (Cb = 1)", type: "check", cls: "span2" },
      ], on)),
      card("Drift", fields(s, [
        { key: "Cd", label: "Cd", type: "num" },
        { key: "Ie", label: "Ie", type: "num" },
        { key: "drift_limit", label: "Allowable drift / hsx", type: "select", numeric: true, options: [0.025, 0.02, 0.015, 0.01] },
      ], on, 3), { collapsible: true, collapsed: true }),
      card("Sill plate anchor bolts", fields(s, [
        { key: "bolt", label: "Bolt diameter", type: "select", options: [["1/2", "1/2 in"], ["5/8", "5/8 in"]] },
        { key: "bolt_spacing", label: "Spacing", type: "num", unit: "in" },
        { key: "sill", label: "Sill plate", type: "select", options: [["2x", "2x (1-1/2 in)"], ["3x", "3x (2-1/2 in)"]] },
        { key: "sill_species", label: "Sill species", type: "select", options: SPECIES },
      ], on)),
    ];
  },
  results(r, s) {
    const g = Object.entries(r.cases).map(([lc, cs]) => ({ lc, seg: cs.segments.reduce((a, b) => (b.dcr > a.dcr ? b : a)) })).sort((a, b) => b.seg.dcr - a.seg.dcr)[0];
    const sd = r.cases.seismic && r.cases.seismic.delta, wd = r.cases.wind && r.cases.wind.delta;
    return [
      banner(r.ok, `${s.name}: ${r.sheathing.label}`, `${fmt(r.length, 2)} ft wall, ${fmt(r.height, 2)} ft high · Σbs = ${fmt(r.sum_b, 2)} ft · governing: ${r.governing}`, r.max_dcr),
      card("Key results", h("div", { class: "stat-row", style: { gridTemplateColumns: "repeat(5, 1fr)" } },
        stat("Unit shear", `${f0(g.seg.v)} plf`, `${CASE[g.lc]}, allow. ${f0(g.seg.v_allow)} plf`),
        stat("vn", `${f0(r.sheathing.vn_seismic)} plf`, r.sheathing.Ga ? `Ga ${fmt(r.sheathing.Ga, 1)} kips/in` : "nominal"),
        stat("Holdown T", `${f0(r.T_max)} lb`, `chord C ${f0(r.C_max)} lb`),
        r.drift ? stat("Story drift", `${f2(r.drift.dx)}"`, `δxe ${f3(r.drift.dxe)}" · limit ${f2(r.drift.allow)}"`)
          : stat("Deflection", wd ? `${f3(wd)}"` : "–", wd ? "wind, 0.6W" : "not computed"),
        stat("Anchor bolts", `${f0(Math.floor(r.anchor.s_req))} in`, `max. spacing, ${r.anchor.bolt} in · Z' ${f0(r.anchor.Zp)} lb`))),
      card("Elevation", elevation(r), { hint: sd && wd ? `δ seismic ${f3(sd)}" (strength) · wind ${f3(wd)}" (0.6W)` : "" }),
      card("Segments", segmentTable(r)),
      card("Checks", checksTable(r.checks)),
      card("LRFD comparison", lrfdTable(r), { collapsible: true, hint: "φD = 0.5 seismic, 0.8 wind (not part of the ASD pass/fail)" }),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Wood Shear Wall", ok: r.ok, summary: `${r.sheathing.label} · ${fmt(r.length, 2)} ft × ${fmt(r.height, 2)} ft`, code: "SDPWS-2021 / NDS / ASCE 7-22 (ASD)",
      foot: "Generated by Steel Designer. Allowable stress design per AWC SDPWS-2021 and the NDS with ASCE 7-22 load combinations. The engineer of record is responsible for verifying inputs, assumptions and results.",
      sections: [{ title: "Elevation", node: elevation(r) }, { title: "Segments", node: segmentTable(r) }, { title: "Checks", node: checksTable(r.checks) }, { title: "LRFD comparison", node: lrfdTable(r) },
        { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
