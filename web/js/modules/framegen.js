// General 2D frame and truss: free-form joints, members, releases and loads.
import { h, f1, f2, f3, fmt, dcrClass } from "../core.js";
import { fields, card, rowTable } from "../form.js";
import { banner, checksTable, notesList, stat, lineChart } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

const SUP = [["free", "Free"], ["pin", "Pin"], ["roller", "Roller (y held)"], ["fix", "Fixed"], ["rollerx", "Roller (x held)"], ["slide", "Guided (y, rot.)"]];
const YN = [["", "Fixed"], ["1", "Pinned"]];

function table(heads, rows) {
  return h("div", { class: "scroll-x" }, h("table", { class: "data" },
    h("thead", {}, h("tr", {}, heads.map((t, i) => h("th", { class: i ? "num" : "" }, t)))),
    h("tbody", {}, rows.map(r => h("tr", {}, r.map((c, i) => h("td", { class: i ? "num" : "" }, c)))))));
}

// ---- templates
function truss(kind, span, height, panels, chord, web) {
  const n = Math.max(2, Math.round(panels / 2) * 2), dx = span / n;
  const joints = [], members = [];
  for (let k = 0; k <= n; k++) joints.push({ x: +(k * dx).toFixed(4), y: 0, support: k === 0 ? "pin" : k === n ? "roller" : "free" });
  const top = k => n + 1 + k;                               // top joints above bottom joints 1..n-1 (0-based index n+k)
  if (kind === "warren") {
    for (let k = 0; k < n; k++) joints.push({ x: +((k + 0.5) * dx).toFixed(4), y: height, support: "free" });
    const m = (i, j, shape) => members.push({ i: i + 1, j: j + 1, shape, rel_i: "1", rel_j: "1" });
    for (let k = 0; k < n; k++) m(k, k + 1, chord);
    for (let k = 0; k < n - 1; k++) m(n + 1 + k, n + 2 + k, chord);
    for (let k = 0; k < n; k++) { m(k, n + 1 + k, web); m(n + 1 + k, k + 1, web); }
    return { joints, members, topJoints: Array.from({ length: n }, (_, k) => n + 2 + k) };
  }
  for (let k = 1; k < n; k++) joints.push({ x: +(k * dx).toFixed(4), y: height, support: "free" });
  const m = (i, j, shape) => members.push({ i: i + 1, j: j + 1, shape, rel_i: "1", rel_j: "1" });
  for (let k = 0; k < n; k++) m(k, k + 1, chord);
  for (let k = 1; k < n - 1; k++) m(top(k - 1), top(k), chord);
  m(0, top(0), chord); m(top(n - 2), n, chord);            // inclined end posts
  for (let k = 1; k < n; k++) m(k, top(k - 1), web);        // verticals
  for (let k = 1; k < n - 1; k++) {                         // diagonals
    const left = k < n / 2;
    if (kind === "pratt") left ? m(top(k - 1), k + 1, web) : m(k, top(k), web);
    else left ? m(k, top(k), web) : m(top(k - 1), k + 1, web);
  }
  return { joints, members, topJoints: Array.from({ length: n - 1 }, (_, k) => n + 2 + k) };
}
function template(t) {
  const { kind, span, height, panels } = t;
  if (kind === "portal") return {
    joints: [{ x: 0, y: 0, support: "pin" }, { x: 0, y: height, support: "free" }, { x: span, y: height, support: "free" }, { x: span, y: 0, support: "pin" }],
    members: [{ i: 1, j: 2, shape: "W14x90" }, { i: 2, j: 3, shape: "W24x76", Lb: 6 }, { i: 3, j: 4, shape: "W14x90" }],
    joint_loads: [{ joint: 2, type: "W", Fx: 8, Fy: 0, M: 0 }], member_loads: [{ member: 2, type: "D", w: 0.4 }, { member: 2, type: "L", w: 0.5 }] };
  if (kind === "gable") return {
    joints: [{ x: 0, y: 0, support: "pin" }, { x: 0, y: height, support: "free" }, { x: span / 2, y: +(height + span / 8).toFixed(3), support: "free" }, { x: span, y: height, support: "free" }, { x: span, y: 0, support: "pin" }],
    members: [{ i: 1, j: 2, shape: "W14x90" }, { i: 2, j: 3, shape: "W21x62", Lb: 6 }, { i: 3, j: 4, shape: "W21x62", Lb: 6 }, { i: 4, j: 5, shape: "W14x90" }],
    joint_loads: [{ joint: 2, type: "W", Fx: 6, Fy: 0, M: 0 }], member_loads: [{ member: 2, type: "D", w: 0.4 }, { member: 3, type: "D", w: 0.4 }, { member: 2, type: "S", w: 0.6 }, { member: 3, type: "S", w: 0.6 }] };
  const tr = truss(kind, span, height, panels, "HSS6x6x1/4", "HSS4x4x1/4");
  const jl = [];
  tr.topJoints.forEach(j => { jl.push({ joint: j, type: "D", Fx: 0, Fy: -4, M: 0 }); jl.push({ joint: j, type: "S", Fx: 0, Fy: -6, M: 0 }); });
  return { joints: tr.joints, members: tr.members, joint_loads: jl, member_loads: [] };
}

// ---- sketch
function sketch(s, r) {
  const J = (r ? r.joints : (s.joints || []).map((j, k) => ({ id: k + 1, x: Number(j.x) || 0, y: Number(j.y) || 0, support: j.support || "free" })));
  if (J.length < 2) return h("div", { class: "ref" }, "Add joints to see the model.");
  const xs = J.map(j => j.x), ys = J.map(j => j.y);
  const x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys);
  const W = 760, pad = 46, spanX = Math.max(x1 - x0, 1), spanY = Math.max(y1 - y0, 1);
  const sc = Math.min((W - 2 * pad) / spanX, 300 / spanY), H = Math.max(120, spanY * sc + 2 * pad);
  const X = x => pad + (W - 2 * pad - spanX * sc) / 2 + (x - x0) * sc, Y = y => H - pad - (y - y0) * sc;
  const svg = h("svg", { viewBox: `0 0 ${W} ${H}`, style: { width: "100%", maxHeight: "460px" } });
  const add = (tag, a, txt) => { const e = h(tag, a); if (txt != null) e.textContent = txt; svg.append(e); return e; };
  const mems = (s.members || []).map((m, k) => ({ ...m, res: r && r.members[k] }));
  mems.forEach((m, k) => {
    const a = J[m.i - 1], b = J[m.j - 1];
    if (!a || !b) return;
    const res = m.res, net = res ? res.T - res.C : 0;
    const col = !res ? "#475569" : res.ok === false ? "#dc2626" : net > 1e-6 ? "#2563eb" : net < -1e-6 ? "#b45309" : "#475569";
    add("line", { x1: X(a.x), y1: Y(a.y), x2: X(b.x), y2: Y(b.y), stroke: col, "stroke-width": res && res.truss ? 2.5 : 4, "stroke-linecap": "round" });
    const mx = (X(a.x) + X(b.x)) / 2, my = (Y(a.y) + Y(b.y)) / 2;
    add("text", { x: mx + 5, y: my - 5, "font-size": 10.5, fill: "#334155" }, res && res.dcr != null ? `${k + 1} · ${f2(res.dcr)}` : `${k + 1}`);
    [["rel_i", a, b], ["rel_j", b, a]].forEach(([key, p, q]) => {
      if (!m[key] || m[key] === "0") return;
      const L = Math.hypot(X(q.x) - X(p.x), Y(q.y) - Y(p.y)) || 1;
      add("circle", { cx: X(p.x) + (X(q.x) - X(p.x)) * 9 / L, cy: Y(p.y) + (Y(q.y) - Y(p.y)) * 9 / L, r: 3, fill: "#fff", stroke: "#475569", "stroke-width": 1.2 });
    });
  });
  if (r && r.deflected.max > 1e-6) {
    const mag = 0.035 * Math.max(spanX, spanY) * 12 / r.deflected.max;
    r.deflected.shape.forEach(line => add("polyline", { points: line.map(p => `${X(p[0] + p[2] * mag / 12)},${Y(p[1] + p[3] * mag / 12)}`).join(" "), fill: "none", stroke: "#ea580c", "stroke-width": 1.2, "stroke-dasharray": "4 3" }));
  }
  J.forEach(j => {
    const x = X(j.x), y = Y(j.y);
    if (j.support === "pin" || j.support === "roller") add("path", { d: `M${x} ${y}l-8 13h16z`, fill: "#e2e8f0", stroke: "#475569" });
    if (j.support === "roller") add("line", { x1: x - 10, y1: y + 17, x2: x + 10, y2: y + 17, stroke: "#475569" });
    if (j.support === "fix" || j.support === "slide") add("rect", { x: x - 11, y: y, width: 22, height: 7, fill: "#94a3b8" });
    if (j.support === "rollerx") add("path", { d: `M${x} ${y}l-13 -8v16z`, fill: "#e2e8f0", stroke: "#475569" });
    add("circle", { cx: x, cy: y, r: 3.2, fill: "#0f172a" });
    add("text", { x: x - 6, y: y - 8, "font-size": 10.5, "font-weight": 700, fill: "#0f172a", "text-anchor": "end" }, j.id);
  });
  (s.joint_loads || []).forEach(l => {
    const j = J[l.joint - 1]; if (!j) return;
    const x = X(j.x), y = Y(j.y), col = `var(--${l.type}, #64748b)`;
    if (Number(l.Fy)) { const d = Number(l.Fy) < 0 ? -1 : 1; add("path", { d: `M${x} ${y + d * 30}L${x} ${y + d * 6}m-4 ${d * 7}l4 ${-d * 7}l4 ${d * 7}`, stroke: col, fill: "none", "stroke-width": 1.6 }); }
    if (Number(l.Fx)) { const d = Number(l.Fx) > 0 ? -1 : 1; add("path", { d: `M${x + d * 30} ${y}L${x + d * 6} ${y}m${d * 7} -4l${-d * 7} 4l${d * 7} 4`, stroke: col, fill: "none", "stroke-width": 1.6 }); }
  });
  return h("div", {}, svg, r ? h("div", { class: "ref" }, `Labels: member number · DCR. Blue tension, brown compression, red over capacity. Dashed: deflected shape for ${r.deflected.combo} (max ${f3(r.deflected.max)} in, magnified).`) : null);
}

const memberTable = r => table(["Member", "Joints", "Section", "L (ft)", "T (kip)", "C (kip)", "V (kip)", "M+ (k-ft)", "M− (k-ft)", "DCR", "Combination"],
  r.members.map(m => [`${m.id}${m.truss ? " (pinned)" : ""}`, `${m.i}–${m.j}`, m.section, f2(m.L), f1(m.T), f1(m.C), f1(m.V), f1(m.M_pos), f1(m.M_neg),
    m.dcr == null ? "–" : h("b", { class: dcrClass(m.dcr) }, f2(m.dcr)), m.combo || m.diagram.combo]));
const reactTable = r => table(["Joint", "By load type: Rx, Ry (kip)", "Rx min / max", "Ry min / max", "M min / max (k-ft)"],
  r.reactions.map(x => [x.joint, Object.entries(x.cases).map(([k, v]) => `${k} ${f2(v.Rx)}, ${f2(v.Ry)}`).join(" · "), `${f2(x.Rx_min)} / ${f2(x.Rx_max)}`, h("b", {}, `${f2(x.Ry_min)} / ${f2(x.Ry_max)}`), x.restraint[2] ? `${f1(x.M_min)} / ${f1(x.M_max)}` : "–"]));
const dispTable = r => table(["Joint", "Δx (in)", "Δy (in)"], r.displacements.map(d => [d.joint, f3(d.dx), f3(d.dy)]));
const diagrams = r => { const ms = r.members.filter(m => !m.truss && m.diagram.M.some(v => Math.abs(v) > 0.05)).slice(0, 12);
  return ms.length ? h("div", { class: "cols2" }, ms.map(m => h("div", {}, h("div", { class: "ref" }, `Member ${m.id} moment (k-ft), ${m.diagram.combo}`),
    lineChart([{ x: m.diagram.x, y: m.diagram.M, color: "#2563eb", fill: true, label: "M" }], { invertY: true, xLabel: "ft", xUnit: "ft", height: 130 })))) : null; };

export const frameGen = simpleModule({
  id: "frame2d", title: "2D frame & truss", icon: "truss", group: "Analysis", endpoint: "/api/frame2d",
  sub: "Any plane frame or truss: joints, members with end releases, joint and member loads by type; second-order analysis and AISC 360-22 member checks",
  defaults: () => ({ name: "T-1", method: "LRFD", second_order: true, self_weight: true, grade: "", SDS: 1.0, rho: 1.0,
    tpl: { kind: "pratt", span: 48, height: 6, panels: 6 }, ...template({ kind: "pratt", span: 48, height: 6, panels: 6 }) }),
  payload: s => ({ ...s, members: s.members.map(m => ({ ...m, rel_i: !!m.rel_i && m.rel_i !== "0", rel_j: !!m.rel_j && m.rel_j !== "0" })) }),
  preview: s => card("Model", sketch(s, null)),
  inputs(s, ctx) {
    const on = () => ctx.changed(false);
    s.tpl = s.tpl || { kind: "pratt", span: 48, height: 6, panels: 6 };
    return [
      card("Setup", fields(s, [
        { key: "name", label: "Mark", type: "text" }, { key: "method", label: "Method", type: "seg", options: ["LRFD", "ASD"] },
        { key: "second_order", label: "Second-order analysis", type: "check" }, { key: "self_weight", label: "Add steel self weight", type: "check" },
        { key: "SDS", label: "SDS", type: "num" }, { key: "rho", label: "ρ", type: "num" },
      ], on)),
      card("Start from a template", [fields(s.tpl, [
        { key: "kind", label: "Type", type: "select", options: [["pratt", "Pratt truss"], ["howe", "Howe truss"], ["warren", "Warren truss"], ["portal", "Portal frame"], ["gable", "Gable frame"]] },
        { key: "span", label: "Span", type: "num", unit: "ft" }, { key: "height", label: "Height", type: "num", unit: "ft" },
        { key: "panels", label: "Panels (trusses)", type: "num" },
      ], () => ctx.changed(false)),
      h("button", { class: "btn sm", style: { marginTop: "8px" }, onclick: () => { if (!confirm("Replace the joints, members and loads with this template?")) return;
        Object.assign(s, template({ kind: s.tpl.kind, span: Number(s.tpl.span) || 40, height: Number(s.tpl.height) || 6, panels: Number(s.tpl.panels) || 6 })); ctx.changed(true); } }, "Build model")],
        { hint: "replaces the tables below", collapsible: true, key: "frame2d-tpl" }),
      card("Joints", h("div", { class: "scroll-x" }, rowTable(s.joints, [
        { key: "x", label: "x (ft)", type: "num" }, { key: "y", label: "y (ft)", type: "num" }, { key: "support", label: "Support", type: "select", options: SUP },
      ], on, { addLabel: "Joint", newRow: () => ({ x: 0, y: 0, support: "free" }) })), { hint: "numbered 1, 2, 3 … in this order" }),
      card("Members", h("div", { class: "scroll-x wide-rows" }, rowTable(s.members, [
        { key: "i", label: "From", type: "num", width: "52px" }, { key: "j", label: "To", type: "num", width: "52px" },
        { key: "shape", label: "Shape or 'custom'", type: "text" },
        { key: "rel_i", label: "Start", type: "select", options: YN }, { key: "rel_j", label: "End", type: "select", options: YN },
        { key: "Lb", label: "Lb (ft)", type: "num", placeholder: "L" }, { key: "Ky", label: "Ky", type: "num", placeholder: "1" }, { key: "A", label: "A (in²)", type: "num", placeholder: "custom" }, { key: "I", label: "I (in⁴)", type: "num", placeholder: "custom" },
      ], on, { addLabel: "Member", newRow: () => ({ i: 1, j: 2, shape: "W12x26", rel_i: "", rel_j: "" }) })),
        { hint: "any database shape (W, HSS, pipe, C, L, WT, 2L); 'custom' uses the typed A and I and is not designed" }),
      card("Joint loads", h("div", { class: "scroll-x" }, rowTable(s.joint_loads, [
        { key: "joint", label: "Joint", type: "num" }, { key: "type", label: "Type", type: "type" },
        { key: "Fx", label: "Fx (kip)", type: "num" }, { key: "Fy", label: "Fy (kip, up +)", type: "num" }, { key: "M", label: "M (k-ft, ccw +)", type: "num" },
      ], on, { addLabel: "Joint load", newRow: () => ({ joint: 1, type: "D", Fx: 0, Fy: -1, M: 0 }) }))),
      card("Member loads", rowTable(s.member_loads, [
        { key: "member", label: "Member", type: "num" }, { key: "type", label: "Type", type: "type" }, { key: "w", label: "w (klf, down +)", type: "num" },
      ], on, { addLabel: "Member load", newRow: () => ({ member: 1, type: "D", w: 0.5 }) }), { hint: "vertical load per foot of member length" }),
    ];
  },
  results(r, s) {
    const gov = r.members.filter(m => m.dcr != null).sort((a, b) => b.dcr - a.dcr)[0];
    const ry = r.reactions.reduce((a, x) => Math.max(a, Math.abs(x.Ry_max), Math.abs(x.Ry_min)), 0);
    return [
      banner(r.ok, `${s.name}: ${r.members.length} members, ${r.joints.length} joints`, `${r.method} · ${r.second_order ? "second-order" : "first-order"} analysis${gov ? ` · governing: member ${gov.id} ${gov.section} (${gov.combo})` : ""}`, r.max_dcr),
      card("Model and deflected shape", sketch(s, r)),
      card("Key results", h("div", { class: "stat-row", style: { gridTemplateColumns: "repeat(4, 1fr)" } },
        stat("Max tension", f1(Math.max(...r.members.map(m => m.T))), "kip"), stat("Max compression", f1(Math.max(...r.members.map(m => m.C))), "kip"),
        stat("Max deflection", f3(r.deflected.max), `in · ${r.deflected.combo}`), stat("Steel weight", fmt(r.weight, 0), `lb · max reaction ${f1(ry)} kip`))),
      card("Members", memberTable(r)), r.checks.length ? card("Design checks", checksTable(r.checks), { collapsible: true, collapsed: r.checks.length > 14, key: "frame2d-checks" }) : null,
      diagrams(r) ? card("Moment diagrams", diagrams(r)) : null,
      card("Reactions (service combinations)", reactTable(r)), card("Joint displacements (service envelope)", dispTable(r), { collapsible: true, collapsed: r.joints.length > 10, key: "frame2d-disp" }),
      card("Notes", notesList(r.notes)),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "2D Frame Analysis and Member Check", ok: r.ok, summary: `${r.members.length} members · ${r.method} · ${r.second_order ? "second-order" : "first-order"} · max DCR ${f2(r.max_dcr)} · max deflection ${f3(r.deflected.max)} in`,
      sections: [{ title: "Model", node: sketch(s, r) }, { title: "Members", node: memberTable(r) }, r.checks.length ? { title: "Design checks", node: checksTable(r.checks) } : null,
        { title: "Reactions", node: reactTable(r) }, { title: "Joint displacements", node: dispTable(r) }, { title: "Notes", node: notesList(r.notes) }].filter(Boolean) });
  },
});
