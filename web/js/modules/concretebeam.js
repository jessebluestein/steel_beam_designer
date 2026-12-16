// Reinforced concrete beam, ACI 318-19 strength design.
import { h, api, f1, f2, f3, fmt, toast } from "../core.js";
import { fields, card, rowTable } from "../form.js";
import { banner, checksTable, stepsView, notesList, stat, kv, lineChart } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

const SIZES = ["#3", "#4", "#5", "#6", "#7", "#8", "#9", "#10", "#11"];

function table(heads, rows) {
  return h("div", { class: "scroll-x" }, h("table", { class: "data" },
    h("thead", {}, h("tr", {}, heads.map((t, i) => h("th", { class: i ? "num" : "" }, t)))),
    h("tbody", {}, rows.map(r => h("tr", {}, r.map((c, i) => h("td", { class: i ? "num" : "" }, c)))))));
}

// Cross-section with bars and stirrup drawn to scale.
function sectionSketch(r) {
  const s = r.section, b = r.bars, W = 300, Hh = 280, pad = 34;
  const sc = Math.min((W - 2 * pad) / s.bf, (Hh - 2 * pad) / s.h);
  const cx = W / 2, top = (Hh - s.h * sc) / 2;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${Hh}`, style: { maxHeight: "300px" } });
  const xl = cx - s.bw * sc / 2, xr = cx + s.bw * sc / 2, fl = cx - s.bf * sc / 2, fr = cx + s.bf * sc / 2, yf = top + s.hf * sc, yb = top + s.h * sc;
  const pts = s.tee ? [[fl, top], [fr, top], [fr, yf], [xr, yf], [xr, yb], [xl, yb], [xl, yf], [fl, yf]] : [[xl, top], [xr, top], [xr, yb], [xl, yb]];
  svg.append(h("polygon", { points: pts.map(p => p.join(",")).join(" "), fill: "#e2e8f0", stroke: "#475569", "stroke-width": 1.5 }));
  const c = s.cover * sc, sd = b.st_db * sc;
  svg.append(h("rect", { x: xl + c + sd / 2, y: top + c + sd / 2, width: s.bw * sc - 2 * c - sd, height: s.h * sc - 2 * c - sd, rx: 4, fill: "none", stroke: "#64748b", "stroke-width": Math.max(1.2, sd) }));
  const row = (n, db, y, col) => {
    const x0 = xl + c + sd + db * sc / 2, x1 = xr - c - sd - db * sc / 2;
    for (let i = 0; i < n; i++) svg.append(h("circle", { cx: n > 1 ? x0 + (x1 - x0) * i / (n - 1) : (x0 + x1) / 2, cy: y, r: Math.max(2.5, db * sc / 2), fill: col }));
  };
  row(b.bot_n, b.bot_db, top + s.d * sc, "#1d4ed8");
  if (b.top_n) row(b.top_n, b.top_db, top + (s.h - s.d_top) * sc, "#b91c1c");
  svg.append(h("text", { x: cx, y: yb + 16, "text-anchor": "middle", "font-size": 12, fill: "#1d4ed8", "font-weight": 600 }, `${b.bottom} · bw ${fmt(s.bw, 1)} in`));
  svg.append(h("text", { x: cx, y: top - 8, "text-anchor": "middle", "font-size": 12, fill: "#b91c1c", "font-weight": 600 }, b.top_n ? b.top : ""));
  svg.append(h("text", { x: Math.min(fl, xl) - 6, y: top + s.h * sc / 2, "text-anchor": "middle", "font-size": 12, fill: "#475569", transform: `rotate(-90 ${Math.min(fl, xl) - 6} ${top + s.h * sc / 2})` }, `h ${fmt(s.h, 1)} in`));
  return svg;
}

function charts(r) {
  const d = r.diagrams; if (!d) return null;
  const cap = v => d.x.map(() => v);
  const ser = [{ x: d.x, y: d.M_max.map(v => Math.max(v, 0)), color: "#2563eb", fill: true, label: "Mu+" }, { x: d.x, y: d.M_min.map(v => Math.min(v, 0)), color: "#7c3aed", fill: true, label: "Mu−" },
    { x: d.x, y: cap(d.phiMn_pos), color: "#16a34a", dash: "6 4", label: "φMn+" }];
  if (d.phiMn_neg) ser.push({ x: d.x, y: cap(-d.phiMn_neg), color: "#dc2626", dash: "6 4", label: "φMn−" });
  return h("div", {}, h("div", { class: "ref" }, "Moment envelope and capacity (k-ft), sagging plotted downward"), lineChart(ser, { invertY: true, xLabel: "ft", xUnit: "ft", height: 200 }),
    h("div", { class: "ref", style: { marginTop: "8px" } }, "Shear envelope (kip)"),
    lineChart([{ x: d.x, y: d.V_max, color: "#0891b2", fill: true, label: "Vu max" }, { x: d.x, y: d.V_min, color: "#0d9488", fill: true, label: "Vu min" },
      { x: d.x, y: cap(r.shear.phiVn), color: "#16a34a", dash: "6 4", label: "φVn" }, { x: d.x, y: cap(-r.shear.phiVn), color: "#16a34a", dash: "6 4" }], { xLabel: "ft", xUnit: "ft", height: 170 }));
}

const flexTable = r => table(["", "Mu (k-ft)", "φMn (k-ft)", "As (in²)", "As required (in²)", "As,min (in²)", "c (in)", "εt", "φ"],
  [["Bottom steel (sagging)", r.flexure.pos], ["Top steel (hogging)", r.flexure.neg]].filter(x => x[1]).map(([n, f]) =>
    [n, f1(f.Mu), h("b", {}, f1(f.phiMn)), f2(f.As), f.As_req == null ? "section too small" : f2(f.As_req), f2(f.As_min), f2(f.c), fmt(f.eps_t, 4), f2(f.phi)]));
const deflTable = r => table(["Span", "Length (ft)", "Ie (in⁴)", "Live (in)", "Limit (in)", "Long-term (in)", "Limit (in)"],
  r.deflection.spans.map(s => [`${s.span}${s.cantilever ? " (cantilever)" : ""}`, f1(s.L), fmt(s.Ie, 0), f3(s.d_live), f3(s.live_limit), f3(s.d_long), f3(s.long_limit)]));
const reactTable = r => table(["Support x (ft)", "Type", "Service by load type (kip)", "Ru max (kip)", "Ru min (kip)"],
  r.reactions.map(x => [f2(x.x), x.type, Object.entries(x.by_type).map(([k, v]) => `${k} ${f1(v)}`).join(" · "), h("b", {}, f1(x.Ru)), f1(x.Ru_min)]));

function suggest(s, ctx) {
  const box = h("div", {});
  const btn = h("button", { class: "btn sm", onclick: async () => {
    btn.disabled = true; btn.textContent = "Working…";
    try {
      const d = await api("/api/concrete/beam/design", s);
      const list = (face, key) => d[face].options.length ? h("div", { style: { display: "flex", flexWrap: "wrap", gap: "6px", marginTop: "4px" } }, d[face].options.map(o =>
        h("button", { class: "btn sm", title: "Use this layout", onclick: () => { s[`${key}_n`] = o.n; s[`${key}_size`] = o.size; ctx.changed(true); } },
          `${o.n} ${o.size} · ${f2(o.As)} in²${o.phiMn ? ` · φMn ${f1(o.phiMn)}` : ""}`))) : h("div", { class: "ref" }, "no moment on this face");
      box.replaceChildren(h("div", { class: "ref" }, `Bottom, Mu ${f1(d.bottom.Mu)} k-ft`), list("bottom", "bot"), h("div", { class: "ref", style: { marginTop: "8px" } }, `Top, Mu ${f1(d.top.Mu)} k-ft`), list("top", "top"),
        d.stirrup_spacing ? h("div", { style: { marginTop: "8px" } }, h("button", { class: "btn sm", onclick: () => { s.stirrup_spacing = d.stirrup_spacing; ctx.changed(true); } },
          `Stirrups at ${d.stirrup_spacing} in${d.stirrups_required ? "" : " (not required by Vu)"}`)) : null);
    } catch (e) { toast(e.message || "Could not size the reinforcement."); }
    btn.disabled = false; btn.textContent = "Suggest reinforcement";
  } }, "Suggest reinforcement");
  return h("div", {}, btn, h("div", { style: { marginTop: "10px" } }, box));
}

export const concreteBeam = simpleModule({
  id: "concretebeam", title: "Concrete beam", icon: "cbeam", group: "Concrete", endpoint: "/api/concrete/beam",
  sub: "ACI 318-19: flexure by strain compatibility, shear and stirrups, minimum steel, bar spacing and cracked-section deflection for multi-span beams",
  defaults: () => ({ name: "CB-1", length: 24, shape: "rect", bw: 14, h: 24, bf: 48, hf: 5, fc: 4000, fy: 60, wc: 150, lambda: 1, cover: 1.5,
    bot_n: 4, bot_size: "#8", top_n: 2, top_size: "#5", stirrup_size: "#3", stirrup_legs: 2, stirrup_spacing: 10, self_weight: true, sustained_live: 0.25,
    supports: [{ x: 0, type: "pin" }, { x: 24, type: "pin" }],
    dist_loads: [{ type: "D", w1: 1.0, x1: "", x2: "", desc: "Slab + SDL" }, { type: "L", w1: 1.2, x1: "", x2: "", desc: "Floor live" }], point_loads: [],
    settings: { defl_limit_LL: 360, defl_limit_TL: 240, pattern: ["L"] } }),
  inputs(s, ctx) {
    const on = () => ctx.changed(false), redraw = () => ctx.changed(true);
    s.settings = s.settings || {};
    return [
      card("Beam", [fields(s, [
        { key: "name", label: "Mark", type: "text" }, { key: "length", label: "Total length", type: "num", unit: "ft" },
      ], on), h("div", { class: "ref", style: { margin: "6px 0" } }, "Supports"), rowTable(s.supports, [
        { key: "x", label: "x (ft)", type: "num" }, { key: "type", label: "Type", type: "select", options: [["pin", "Pinned"], ["fixed", "Fixed (ends only)"]] },
      ], on, { addLabel: "Support", newRow: () => ({ x: s.length, type: "pin" }) })]),
      card("Section and materials", fields(s, [
        { key: "shape", label: "Shape", type: "seg", options: [["rect", "Rectangular"], ["tee", "Tee"]], cls: "full" },
        { key: "bw", label: "Web width bw", type: "num", unit: "in" }, { key: "h", label: "Depth h", type: "num", unit: "in" },
        { key: "bf", label: "Flange width bf", type: "num", unit: "in", show: x => x.shape === "tee" }, { key: "hf", label: "Flange thickness hf", type: "num", unit: "in", show: x => x.shape === "tee" },
        { key: "fc", label: "f'c", type: "num", unit: "psi" }, { key: "fy", label: "fy", type: "num", unit: "ksi" },
        { key: "wc", label: "Unit weight", type: "num", unit: "pcf" }, { key: "lambda", label: "λ", type: "num" },
        { key: "cover", label: "Clear cover to stirrup", type: "num", unit: "in" }, { key: "self_weight", label: "Include self weight", type: "check" },
      ], redraw)),
      card("Reinforcement", [fields(s, [
        { key: "bot_n", label: "Bottom bars", type: "num" }, { key: "bot_size", label: "Size", type: "select", options: SIZES },
        { key: "top_n", label: "Top bars", type: "num" }, { key: "top_size", label: "Size", type: "select", options: SIZES },
        { key: "stirrup_size", label: "Stirrups", type: "select", options: ["#3", "#4", "#5"] }, { key: "stirrup_legs", label: "Legs", type: "num" },
        { key: "stirrup_spacing", label: "Stirrup spacing (0 = none)", type: "num", unit: "in", cls: "full" },
      ], on), suggest(s, ctx)]),
      card("Distributed loads", rowTable(s.dist_loads, [
        { key: "type", label: "Type", type: "type" }, { key: "w1", label: "w (klf)", type: "num" },
        { key: "x1", label: "From (ft)", type: "num", placeholder: "0" }, { key: "x2", label: "To (ft)", type: "num", placeholder: "end" }, { key: "desc", label: "Description", type: "text" },
      ], on, { addLabel: "Load", newRow: () => ({ type: "D", w1: 0.5, x1: "", x2: "", desc: "" }) }), { hint: "service loads; self weight is added" }),
      card("Point loads", rowTable(s.point_loads, [
        { key: "type", label: "Type", type: "type" }, { key: "P", label: "P (kip)", type: "num" }, { key: "x", label: "x (ft)", type: "num" }, { key: "desc", label: "Description", type: "text" },
      ], on, { addLabel: "Load", newRow: () => ({ type: "D", P: 5, x: s.length / 2, desc: "" }) })),
      card("Deflection", [fields(s.settings, [
        { key: "defl_limit_LL", label: "Live limit L /", type: "num" }, { key: "defl_limit_TL", label: "Long-term limit L /", type: "num" },
      ], on), fields(s, [{ key: "sustained_live", label: "Sustained fraction of live load", type: "num", cls: "full" }], on)]),
    ];
  },
  results(r, s) {
    const sec = r.section;
    return [
      banner(r.ok, `${s.name}: ${sec.tee ? "tee" : ""} ${fmt(sec.bw, 1)} × ${fmt(sec.h, 1)} in, ${r.bars.bottom} bottom`, `${r.governing} governs · stirrups ${r.bars.stirrups} · self weight ${fmt(sec.plf, 0)} plf`, r.dcr),
      h("div", { class: "cols2" }, card("Section", sectionSketch(r)),
        card("Key results", kv([["φMn bottom / Mu", `${f1(r.flexure.pos.phiMn)} / ${f1(r.flexure.pos.Mu)} k-ft`],
          ...(r.flexure.neg ? [["φMn top / Mu", `${f1(r.flexure.neg.phiMn)} / ${f1(r.flexure.neg.Mu)} k-ft`]] : []),
          ["φVn / Vu", `${f1(r.shear.phiVn)} / ${f1(r.shear.Vu)} kip`], ["Vc / Vs", `${f1(r.shear.Vc)} / ${f1(r.shear.Vs)} kip`],
          ["Stirrup spacing: required / maximum", `${r.shear.s_required ?? "–"} / ${f1(r.shear.s_max)} in`],
          ["d bottom / top", `${f2(sec.d)} / ${f2(sec.d_top)} in`], ["Ig / Icr", `${fmt(r.deflection.Ig, 0)} / ${fmt(r.deflection.Icr_pos, 0)} in⁴`],
          ["Cracking moment", `${f1(r.deflection.Mcr_pos)} k-ft`]]))),
      card("Strength and deflection checks", checksTable(r.checks)),
      card("Detailing limits", checksTable(r.limits)),
      card("Diagrams", charts(r)),
      card("Flexure", flexTable(r)),
      h("div", { class: "cols2" }, card("Deflection", deflTable(r)), card("Reactions", reactTable(r))),
      h("div", { class: "cols2" }, card("Calculation", stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Reinforced Concrete Beam", ok: r.ok, code: "ACI 318-19 · ASCE 7-22",
      summary: `${fmt(r.section.bw, 1)} × ${fmt(r.section.h, 1)} in · ${r.bars.bottom} bottom, ${r.bars.top} top · stirrups ${r.bars.stirrups} · max DCR ${f2(r.dcr)}`,
      foot: "Generated by Steel Designer. Strength design per ACI 318-19. The engineer of record is responsible for verifying inputs, assumptions and results.",
      sections: [{ title: "Section", node: sectionSketch(r) }, { title: "Checks", node: checksTable(r.checks) }, { title: "Detailing limits", node: checksTable(r.limits) },
        { title: "Diagrams", node: charts(r) }, { title: "Flexure", node: flexTable(r) }, { title: "Deflection", node: deflTable(r) }, { title: "Reactions", node: reactTable(r) },
        { title: "Calculation", node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
