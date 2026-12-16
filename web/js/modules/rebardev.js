// Rebar development and splice lengths, ACI 318-19 Chapter 25.
import { h, f1, f2, f3, fmt } from "../core.js";
import { fields, card } from "../form.js";
import { banner, checksTable, stepsView, notesList, kv } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

const SIZES = ["#3", "#4", "#5", "#6", "#7", "#8", "#9", "#10", "#11", "#14", "#18"];
const up = v => (v == null ? "–" : String(Math.ceil(v - 1e-6)));
const cell = v => (v == null ? h("span", { class: "ref" }, "n/a") : h("span", { title: `${fmt(v, 2)} in` }, up(v)));

function lengthsTable(r, onPick) {
  const grp = (t, n) => h("th", { colspan: n, style: { textAlign: "center" } }, t);
  const heads = ["Bar", "Top", "Other", "Top", "Other", "A top", "B top", "A other", "B other", "ldc", "Lap", "ldh", "ldt"];
  return h("div", { class: "scroll-x" }, h("table", { class: "data" },
    h("thead", {},
      h("tr", {}, h("th", {}, ""), grp("ld simplified", 2), grp("ld detailed", 2), grp("Tension lap, Class A / B", 4), grp("Compression", 2), grp("Hook", 1), grp("Head", 1)),
      h("tr", {}, heads.map((t, i) => h("th", { class: i ? "num" : "" }, t)))),
    h("tbody", {}, r.rows.map(x => h("tr", { style: { cursor: onPick ? "pointer" : null, background: x.size === r.selected ? "rgba(37, 99, 235, .09)" : null }, title: onPick ? "Show the calculation for this bar" : "", onclick: onPick ? () => onPick(x.size) : null },
      h("td", {}, h("b", {}, x.size), x.good ? null : h("span", { class: "ref", title: "Simplified table: other cases" }, " †")),
      [x.ld_simple_top, x.ld_simple_other, x.ld_detail_top, x.ld_detail_other, x.lap_a_top, x.lap_b_top, x.lap_a_other, x.lap_b_other, x.ldc, x.lap_c, x.ldh, x.ldt].map(v => h("td", { class: "num" }, cell(v))))))));
}

// Straight, hooked and lapped bars of the selected size drawn to one horizontal scale.
function sketch(r) {
  const x = r.rows.find(b => b.size === r.selected);
  const items = [["Tension ld (detailed, other bars)", x.ld_detail_other, "#1d4ed8", "straight"], ["Class B lap (other bars)", x.lap_b_other, "#7c3aed", "lap"],
    ["Standard hook ldh", x.ldh, "#b91c1c", "hook"], ["Compression ldc", x.ldc, "#0d9488", "straight"]].filter(i => i[1] != null);
  const W = 560, rowH = 50, m = { l: 14, r: 90, t: 8 }, H = m.t + rowH * items.length + 6;
  const max = Math.max(...items.map(i => i[1])), sc = (W - m.l - m.r) / max, t = Math.max(3, Math.min(9, x.db * sc));
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${H}`, style: { maxHeight: `${H}px` } });
  items.forEach(([name, L, col, kind], i) => {
    const y = m.t + i * rowH + 30, x1 = m.l + L * sc;
    svg.append(h("text", { x: m.l, y: y - 16, "font-size": 11, fill: "#475569" }, name));
    if (kind === "lap") {
      svg.append(h("line", { x1: m.l - 10, x2: x1, y1: y - t / 2 - 0.5, y2: y - t / 2 - 0.5, stroke: col, "stroke-width": t, "stroke-linecap": "round" }));
      svg.append(h("line", { x1: m.l, x2: x1 + 30, y1: y + t / 2 + 0.5, y2: y + t / 2 + 0.5, stroke: col, "stroke-width": t, "stroke-linecap": "round", opacity: .55 }));
    } else if (kind === "hook") {
      const rb = Math.max(6, 3 * x.db * sc), tail = Math.min(12, 12 * x.db * sc);
      svg.append(h("path", { d: `M${m.l} ${y}H${x1 - rb}a${rb} ${rb} 0 0 1 ${rb} ${rb}v${tail}`, fill: "none", stroke: col, "stroke-width": t, "stroke-linecap": "round", transform: `translate(0 ${-6})` }));
    } else svg.append(h("line", { x1: m.l, x2: x1, y1: y, y2: y, stroke: col, "stroke-width": t, "stroke-linecap": "round" }));
    svg.append(h("text", { x: x1 + (kind === "lap" ? 36 : 10), y: y + 4, "font-size": 12, "font-weight": 600, fill: col }, `${up(L)} in`));
  });
  return svg;
}

const factorsKv = (r, s) => {
  const x = r.rows.find(b => b.size === r.selected), f = r.factors;
  return kv([["Bar", `${x.size}, db = ${fmt(x.db, 3)} in`], ["λ · ψg · ψe · ψs", `${f2(f.lambda)} · ${f2(f.psi_g)} · ${f2(x.psi_e)} · ${f2(x.psi_s)}`],
    ["Simplified table case", x.good ? "spacing and cover condition met" : "other cases"], ["cb · Ktr · (cb + Ktr)/db", `${f3(x.cb)} in · ${f3(f.Ktr)} in · ${f2(x.conf)}`],
    ["ld top / other, simplified", `${f1(x.ld_simple_top)} / ${f1(x.ld_simple_other)} in`], ["ld top / other, detailed", `${f1(x.ld_detail_top)} / ${f1(x.ld_detail_other)} in`],
    ["Class B lap top / other", x.lap_b_top == null ? "not permitted" : `${f1(x.lap_b_top)} / ${f1(x.lap_b_other)} in`],
    ["ldc · compression lap", `${f1(x.ldc)} in · ${x.lap_c == null ? "not permitted" : f1(x.lap_c) + " in"}`],
    ["Hook ldh (ψr ψo ψc)", `${f1(x.ldh)} in (${f2(x.psi_r)} · ${f2(x.psi_o)} · ${f3(f.psi_c)})`], ["Headed bar ldt", x.ldt == null ? "not applicable" : `${f1(x.ldt)} in`]]);
};

export const rebarDev = simpleModule({
  id: "rebardev", title: "Rebar development", icon: "rebar", group: "Concrete", endpoint: "/api/concrete/rebar-development",
  sub: "ACI 318-19 Chapter 25: tension development (simplified and detailed), Class A and B lap splices, compression development and laps, standard hooks and headed bars for #3 to #18",
  defaults: () => ({ name: "Development lengths", fc: 4000, fy: 60, lightweight: false, coating: "none", cover: 1.5, spacing: 6, min_ties: true, condition: "auto",
    cb: "", Atr: 0, s_tr: 0, n_tr: 1, splice_basis: "detailed", comp_confined: false, hook_confined: false, hook_side_cover: false, head_ties: false, detail_bar: "#5" }),
  inputs(s, ctx) {
    const on = () => ctx.changed(false);
    return [
      card("Materials", fields(s, [
        { key: "name", label: "Title", type: "text", cls: "full" },
        { key: "fc", label: "f'c", type: "num", unit: "psi" }, { key: "fy", label: "Grade (fy)", type: "select", numeric: true, options: [[40, "Grade 40"], [60, "Grade 60"], [80, "Grade 80"], [100, "Grade 100"]] },
        { key: "coating", label: "Coating", type: "seg", options: [["none", "Uncoated / galvanized"], ["epoxy", "Epoxy"]], cls: "full" },
        { key: "lightweight", label: "Lightweight concrete (λ = 0.75)", type: "check", cls: "full" },
      ], on)),
      card("Cover and spacing", fields(s, [
        { key: "cover", label: "Clear cover to the bar", type: "num", unit: "in" }, { key: "spacing", label: "Bar spacing, centre to centre", type: "num", unit: "in" },
        { key: "min_ties", label: "At least minimum ties or stirrups along the length", type: "check", cls: "full" },
        { key: "condition", label: "Simplified table row", type: "select", cls: "full", options: [["auto", "From cover and spacing, per bar size"], ["good", "Cover and spacing condition met"], ["other", "Other cases"]] },
      ], on), { hint: "for a lap splice use the clear spacing of the spliced bars" }),
      card("Detailed equation (25.4.2.4)", fields(s, [
        { key: "cb", label: "cb (blank = from cover and spacing)", type: "num", unit: "in", placeholder: "auto", cls: "full" },
        { key: "Atr", label: "Atr across the splitting plane", type: "num", unit: "in²" }, { key: "s_tr", label: "Spacing s of that steel", type: "num", unit: "in" },
        { key: "n_tr", label: "Bars n being developed", type: "num" },
        { key: "splice_basis", label: "Lap splices based on", type: "select", options: [["detailed", "Detailed ld"], ["simplified", "Simplified ld"]] },
      ], on), { hint: "Ktr = 40 Atr / (s n); zero is permitted" }),
      card("Compression, hooks and heads", fields(s, [
        { key: "comp_confined", label: "Compression bars inside a spiral or closely spaced ties (ψr = 0.75)", type: "check", cls: "full" },
        { key: "hook_confined", label: "Hooks: confining ties Ath ≥ 0.4 Ahs, or bars at ≥ 6db (ψr = 1.0)", type: "check", cls: "full" },
        { key: "hook_side_cover", label: "Hooks and heads: in a column core with side cover ≥ 2.5 in, or side cover ≥ 6db (ψo = 1.0)", type: "check", cls: "full" },
        { key: "head_ties", label: "Heads: parallel ties Att ≥ 0.3 Ahs, or bars at ≥ 6db (ψp = 1.0)", type: "check", cls: "full" },
      ], on)),
      card("Calculation shown for", fields(s, [{ key: "detail_bar", label: "Bar size", type: "select", options: SIZES, cls: "full" }], on), { hint: "or click a row of the table" }),
    ];
  },
  results(r, s, ctx) {
    const x = r.rows.find(b => b.size === r.selected);
    const pick = size => { s.detail_bar = size; ctx.changed(true); };
    return [
      banner(true, `${s.name}: f'c ${fmt(r.inputs.fc, 0)} psi, Grade ${fmt(r.inputs.fy, 0)}`,
        `${r.inputs.lightweight ? "lightweight" : "normalweight"} · ${r.inputs.coating === "epoxy" ? "epoxy-coated" : "uncoated"} · cover ${f2(r.inputs.cover)} in · bars at ${f2(r.inputs.spacing)} in · ${x.size} Class B lap ${x.lap_b_other == null ? "not permitted" : up(x.lap_b_other) + " in"}`,
        0, `${x.size} ld (in)`, { badge: "ACI 318-19", value: up(x.ld_detail_other) }),
      card("Development and splice lengths (in, rounded up)", lengthsTable(r, pick), { hint: "hover for the exact value · † simplified table 'other cases' · lap splices use the " + r.inputs.basis + " ld" }),
      h("div", { class: "cols2" }, card(`${x.size} bar to scale`, sketch(r)), card(`${x.size} summary`, factorsKv(r, s))),
      card(`Cover and spacing, ${x.size}`, checksTable(r.limits)),
      h("div", { class: "cols2" }, card(`Calculation, ${x.size}`, stepsView(r.steps)), card("Notes", notesList(r.notes))),
    ];
  },
  print(r, s) {
    const x = r.rows.find(b => b.size === r.selected);
    printReport({ title: s.name, kind: "Rebar Development and Splice Lengths", ok: true, code: "ACI 318-19 Chapter 25",
      summary: `f'c ${fmt(r.inputs.fc, 0)} psi · Grade ${fmt(r.inputs.fy, 0)} · ${r.inputs.lightweight ? "lightweight" : "normalweight"} concrete · ${r.inputs.coating === "epoxy" ? "epoxy-coated" : "uncoated"} bars · cover ${f2(r.inputs.cover)} in, spacing ${f2(r.inputs.spacing)} in`,
      foot: "Generated by Steel Designer. Development and splice lengths per ACI 318-19 Chapter 25. The engineer of record is responsible for verifying inputs, assumptions and results.",
      sections: [{ title: "Development and splice lengths (in, rounded up)", node: lengthsTable(r) }, { title: `${x.size} bar to scale`, node: sketch(r) }, { title: `${x.size} summary`, node: factorsKv(r, s) },
        { title: `Calculation, ${x.size}`, node: stepsView(r.steps) }, { title: "Notes", node: notesList(r.notes) }] });
  },
});
