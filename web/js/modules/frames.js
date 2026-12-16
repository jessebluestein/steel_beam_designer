// Moment frame and braced frame modules: Direct Analysis Method, AISC 360 member checks, drift.
import { h, api, f1, f2, fmt, icon, toast, dcrClass } from "../core.js";
import { fields, card, rowTable } from "../form.js";
import { banner, checksTable, notesList, stat, kv } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

const DCR_COLOR = { ok: "#16a34a", warn: "#d97706", bad: "#dc2626", neutral: "#64748b" };

function story(h_, col, beam, brace, w, lat, lean = {}) {
  return { height: h_, column: col, beam, brace, wD: w.D || 0, wL: w.L || 0, wLr: w.Lr || 0, wS: w.S || 0,
    W: lat.W || 0, E: lat.E || 0, leanD: lean.D || 0, leanL: lean.L || 0, leanLr: lean.Lr || 0, leanS: lean.S || 0 };
}

function defaults(kind) {
  const moment = kind === "moment";
  return {
    name: moment ? "MF-1" : "BF-1", level: "",
    bays: moment ? "25, 25" : "25, 25, 25", braced_bays: "2",
    stories: moment ? [
      story(14, "W14x48", "W21x50", "", { D: 1.2, L: 1.0 }, { W: 12, E: 0 }),
      story(13, "W14x48", "W18x40", "", { D: 1.0, S: 0.6 }, { W: 8, E: 0 }),
    ] : [
      story(14, "W10x33", "W18x40", "HSS5-1/2x5-1/2x3/16", { D: 1.2, L: 1.0 }, { W: 20, E: 30 }, { D: 100, L: 80 }),
      story(13, "W10x33", "W16x31", "HSS4-1/2x4-1/2x3/16", { D: 1.0, S: 0.6 }, { W: 12, E: 20 }, { D: 80 }),
    ],
    settings: { base: moment ? "fixed" : "pinned", layout: "chevron", SDS: 1.0, rho: 1.3, Cd: moment ? 3 : 5, Ie: 1.0,
      seismic_drift: 0.020, wind_drift_factor: 0.7, wind_drift_limit: 400, beam_Lb: 0, x_brace_half: true, self_weight: true,
      L_companion: 1.0, defl_limit_LL: 360, defl_limit_TL: 240, snow_service_factor: 0.7 },
    view: "dcr", combo: 0,
  };
}

const nums = s => String(s || "").split(/[ ,;]+/).filter(Boolean).map(Number).filter(Number.isFinite);

function payload(kind, s) {
  return {
    kind, name: s.name, level: s.level, bays: nums(s.bays),
    braced_bays: nums(s.braced_bays).map(b => b - 1),
    stories: s.stories.map(r => ({ height: r.height, column: r.column, beam: r.beam, brace: r.brace, W: r.W, E: r.E,
      w: { D: r.wD, L: r.wL, Lr: r.wLr, S: r.wS }, lean: { D: r.leanD, L: r.leanL, Lr: r.leanLr, S: r.leanS } })),
    settings: s.settings,
  };
}

// ---------------------------------------------------------------- elevation
export function frameElevation(r, { view = "dcr", combo = 0, width = 900, print = false } = {}) {
  const g = r.geometry, nodes = g.nodes;
  const xs = g.lines, ys = g.levels;
  const Wft = xs[xs.length - 1] + (g.lean ? 10 : 0), Hft = ys[ys.length - 1];
  const padL = 60, padR = 60, padT = 34, padB = 58;
  const sc = Math.min((width - padL - padR) / Wft, 420 / Hft);
  const W = Wft * sc + padL + padR, H = Hft * sc + padT + padB;
  const X = x => padL + x * sc, Y = y => padT + (Hft - y) * sc;
  const svg = h("svg", { class: "sketch frame-sketch", viewBox: `0 0 ${W} ${H}`, style: { maxHeight: print ? "4.2in" : "560px" } });
  // grid lines and level labels
  for (const [k, y] of ys.entries()) {
    svg.append(h("line", { x1: 14, x2: W - 14, y1: Y(y), y2: Y(y), stroke: "#e2e8f0", "stroke-dasharray": "3 4" }));
    svg.append(h("text", { x: 16, y: Y(y) - 5, "font-size": 11, fill: "#64748b" }, k === 0 ? "Base" : `L${k}`));
  }
  for (const [k, x] of xs.entries()) {
    svg.append(h("circle", { cx: X(x), cy: H - 16, r: 9, fill: "none", stroke: "#94a3b8" }));
    svg.append(h("text", { x: X(x), y: H - 12, "text-anchor": "middle", "font-size": 10, fill: "#475569" }, String(k + 1)));
    if (k > 0) svg.append(h("text", { x: X((x + xs[k - 1]) / 2), y: H - 30, "text-anchor": "middle", "font-size": 11, fill: "#475569" }, `${f1(x - xs[k - 1])}'`));
  }
  const res = {};
  for (const m of r.members) res[m.label] = m;
  const defl = view === "wind" ? r.drift.wind : view === "seismic" ? r.drift.seismic : null;
  // members
  for (const [gi, m] of g.members.entries()) {
    const [x1, y1] = nodes[m.i], [x2, y2] = nodes[m.j];
    const rr = res[m.label], c = rr ? DCR_COLOR[dcrClass(rr.dcr)] : "#334155";
    const base = view === "dcr" ? c : "#94a3b8";
    svg.append(h("line", { x1: X(x1), y1: Y(y1), x2: X(x2), y2: Y(y2), stroke: base, "stroke-width": m.type === "brace" ? 3 : 4.5, "stroke-linecap": "round", opacity: view === "dcr" ? 1 : 0.55 }));
    if (m.rel && m.type !== "column") {
      const L = Math.hypot(x2 - x1, y2 - y1), ux = (x2 - x1) / L, uy = (y2 - y1) / L, o = 0.9;
      for (const [px, py] of [[x1 + ux * o, y1 + uy * o], [x2 - ux * o, y2 - uy * o]])
        svg.append(h("circle", { cx: X(px), cy: Y(py), r: 3.2, fill: "#fff", stroke: base, "stroke-width": 1.5 }));
    }
    if (view === "dcr" && rr) {
      const mx = (x1 + x2) / 2, my = (y1 + y2) / 2;
      const txt = `${rr.shape} · ${f2(rr.dcr)}`;
      if (m.type === "beam") {
        svg.append(h("text", { x: X(mx), y: Y(my) - 7, "text-anchor": "middle", "font-size": 11, "font-weight": 600, fill: "#0f172a" }, m.label + "  " + txt));
      } else if (m.type === "column") {
        svg.append(h("text", { x: X(mx) + 7, y: Y(my), "font-size": 10.5, fill: "#0f172a", transform: `rotate(-90 ${X(mx) + 7} ${Y(my)})`, "text-anchor": "middle", dy: "-0.2em" }, `${m.label} ${txt}`));
      } else {
        const ang = Math.atan2(-(y2 - y1), x2 - x1) * 180 / Math.PI;
        const a = ang > 90 ? ang - 180 : ang < -90 ? ang + 180 : ang;
        svg.append(h("text", { x: X(mx), y: Y(my) - 5, "font-size": 10, fill: "#334155", "text-anchor": "middle", transform: `rotate(${a} ${X(mx)} ${Y(my)})` }, `${m.label} ${txt}`));
      }
    }
    // moment diagram
    if (view === "moment" && r.diagrams) {
      const d = r.diagrams[combo] && r.diagrams[combo][gi];
      if (d) {
        const L = Math.hypot(x2 - x1, y2 - y1), ux = (x2 - x1) / L, uy = (y2 - y1) / L;
        const ly = [-uy, ux];  // local y in model coordinates
        const k = momentScale(r, combo, sc);
        const pts = d.x.map((t, i) => [x1 + ux * t - ly[0] * d.M[i] * k, y1 + uy * t - ly[1] * d.M[i] * k]);
        const path = `M${X(x1)},${Y(y1)} ` + pts.map(p => `L${X(p[0])},${Y(p[1])}`).join(" ") + ` L${X(x2)},${Y(y2)} Z`;
        svg.append(h("path", { d: path, fill: "rgba(37,99,235,.16)", stroke: "#2563eb", "stroke-width": 1.2 }));
        let im = 0;
        d.M.forEach((v, i) => { if (Math.abs(v) > Math.abs(d.M[im])) im = i; });
        if (Math.abs(d.M[im]) > 0.5) {
          const p = pts[im];
          svg.append(h("text", { x: X(p[0]), y: Y(p[1]) + (m.type === "beam" ? (d.M[im] > 0 ? 12 : -4) : 4), "text-anchor": "middle", "font-size": 10, fill: "#1d4ed8", "font-weight": 600 }, f1(Math.abs(d.M[im]))));
        }
      }
    }
  }
  // deflected shape
  if (defl && defl.shape) {
    const umax = Math.max(1e-6, ...defl.shape.map(u => Math.hypot(u[0], u[1])));
    const k = (0.09 * Math.max(Wft, Hft)) / umax;   // ft per inch of displacement
    for (const m of g.members) {
      const path = m.path || [m.i, m.j];
      const d = path.map((n, q) => `${q ? "L" : "M"}${X(nodes[n][0] + defl.shape[n][0] * k)},${Y(nodes[n][1] + defl.shape[n][1] * k)}`).join(" ");
      svg.append(h("path", { d, fill: "none", stroke: "#7c3aed", "stroke-width": 2.2, "stroke-linejoin": "round" }));
    }
    for (const st of defl.stories) {
      const y = ys[st.story];
      svg.append(h("text", { x: W - 16, y: Y(y) - 5, "text-anchor": "end", "font-size": 11, fill: "#6d28d9", "font-weight": 600 },
        view === "wind" ? `Δ ${f2(st.drift)}" (h/${st.ratio ? Math.round(st.ratio) : "∞"})` : `Δ ${f2(st.drift)}" ≤ ${f2(st.allow)}"`));
    }
  }
  // leaning column
  if (g.lean) {
    const xl = xs[xs.length - 1] + 10;
    svg.append(h("line", { x1: X(xl), y1: Y(0), x2: X(xl), y2: Y(Hft), stroke: "#94a3b8", "stroke-dasharray": "6 4", "stroke-width": 2 }));
    for (const y of ys.slice(1)) svg.append(h("line", { x1: X(xs[xs.length - 1]), y1: Y(y), x2: X(xl), y2: Y(y), stroke: "#cbd5e1", "stroke-dasharray": "2 3" }));
    svg.append(h("text", { x: X(xl), y: Y(Hft) - 8, "text-anchor": "middle", "font-size": 10, fill: "#64748b" }, "leaning"));
  }
  // supports
  const fixed = r.model.settings.base === "fixed";
  for (const x of xs) {
    const cx = X(x), cy = Y(0);
    if (fixed) {
      svg.append(h("rect", { x: cx - 12, y: cy, width: 24, height: 6, fill: "#475569" }));
    } else {
      svg.append(h("path", { d: `M${cx},${cy} l-9,12 h18 z`, fill: "#fff", stroke: "#475569", "stroke-width": 1.5 }));
    }
  }
  // lateral loads
  if (view !== "moment") {
    r.model.stories.forEach((s, k) => {
      const Hk = view === "seismic" ? s.E : s.W || s.E;
      if (!Hk) return;
      const y = Y(ys[k + 1]), x0 = X(0);
      svg.append(h("path", { d: `M${x0 - 46},${y} H${x0 - 8} m-7,-5 l7,5 l-7,5`, stroke: "#dc2626", fill: "none", "stroke-width": 2 }));
      svg.append(h("text", { x: x0 - 44, y: y + 15, "font-size": 10.5, fill: "#b91c1c" }, `${view === "seismic" || !s.W ? "E" : "W"} ${f1(Hk)}k`));
    });
  }
  return svg;
}

function momentScale(r, combo, sc) {
  let mx = 1e-6;
  for (const d of r.diagrams[combo] || []) for (const v of d.M) mx = Math.max(mx, Math.abs(v));
  const span = Math.min(...r.geometry.lines.slice(1).map((x, i) => x - r.geometry.lines[i]), ...r.model.stories.map(s => s.height));
  return 0.32 * span / mx;
}

function memberTable(r, onPick, sel) {
  return h("div", { class: "scroll-x" }, h("table", { class: "data frame-members" },
    h("thead", {}, h("tr", {}, ["Member", "Shape", "DCR", "Governing check", ""].map((t, i) => h("th", { class: i === 2 ? "num" : "" }, t)))),
    h("tbody", {}, r.members.map(m => {
      const g = m.checks.reduce((a, b) => (b.dcr > a.dcr ? b : a));
      return h("tr", { class: "clickable" + (sel === m.label ? " sel" : ""), onclick: onPick ? () => onPick(m.label) : null },
        h("td", {}, h("b", {}, m.label), h("span", { class: "ref" }, " " + m.type)), h("td", {}, m.shape),
        h("td", { class: "num" }, h("b", { class: "c-" + dcrClass(m.dcr) }, f2(m.dcr))),
        h("td", {}, g.name), h("td", {}, h("span", { class: "pill " + (m.checks.every(c => c.ok) ? "ok" : "bad") }, m.checks.every(c => c.ok) ? "OK" : "NG")));
    }))));
}

function driftTables(r) {
  const out = [];
  const w = r.drift.wind, e = r.drift.seismic;
  if (w) out.push(card(`Wind drift · ${w.combo}`, h("table", { class: "data" },
    h("thead", {}, h("tr", {}, ["Story", "h (ft)", "Drift (in)", "h / Δ", `Limit h/${w.limit}`, "DCR"].map(t => h("th", { class: "num" }, t)))),
    h("tbody", {}, w.stories.map(s => h("tr", {}, h("td", { class: "num" }, s.story), h("td", { class: "num" }, f1(s.h)), h("td", { class: "num" }, fmt(s.drift, 3)),
      h("td", { class: "num" }, s.ratio ? Math.round(s.ratio) : "∞"), h("td", { class: "num" }, fmt(s.allow, 3)), h("td", { class: "num" }, h("b", { class: "c-" + dcrClass(s.dcr) }, f2(s.dcr)))))))));
  if (e) out.push(card(`Seismic drift · Cd = ${e.Cd}, Ie = ${e.Ie}, Δa = ${e.limit} hsx`, h("table", { class: "data" },
    h("thead", {}, h("tr", {}, ["Story", "δxe (in)", "Δ = Cd δxe / Ie", "Δa (in)", "DCR", "θ", "θmax"].map(t => h("th", { class: "num" }, t)))),
    h("tbody", {}, e.stories.map(s => h("tr", {}, h("td", { class: "num" }, s.story), h("td", { class: "num" }, fmt(s.delta_xe, 3)), h("td", { class: "num" }, fmt(s.drift, 3)),
      h("td", { class: "num" }, fmt(s.allow, 2)), h("td", { class: "num" }, h("b", { class: "c-" + dcrClass(s.dcr) }, f2(s.dcr))),
      h("td", { class: "num" }, fmt(s.theta, 3)), h("td", { class: "num" }, fmt(s.theta_max, 3)))))),
    { hint: "ASCE 7-22 12.8.6; Δ × 1/(1−θ) when θ > 0.10 (12.8.7); Δa per Table 12.12-1" + (r.kind === "moment" ? " ÷ ρ (12.12.1.1)" : "") }));
  return out;
}

function makeModule(kind) {
  const moment = kind === "moment";
  return simpleModule({
    id: moment ? "momentframe" : "bracedframe",
    title: moment ? "Moment frame" : "Braced frame",
    icon: moment ? "mframe" : "bframe", group: "Frames",
    sub: moment
      ? "Multi-bay, multi-story steel moment frame: Direct Analysis Method, AISC 360-22 H1 checks, wind and seismic drift"
      : "Concentrically braced frame (X, chevron or single diagonal): DAM analysis, brace and frame member checks, drift",
    endpoint: "/api/frame/analyze",
    payload: s => payload(kind, s),
    defaults: () => defaults(kind),
    inputs(s, ctx) {
      const on = () => ctx.changed(false);
      const redraw = () => ctx.changed(true);
      const size = async () => {
        toast("Sizing the frame…");
        try {
          const d = await api("/api/frame/design", { model: payload(kind, s) });
          ctx.setExtra(card("Proposed member sizes", h("div", {},
            h("table", { class: "data" }, h("thead", {}, h("tr", {}, ["Story", "Columns", "Beams", moment ? null : "Braces"].filter(Boolean).map(t => h("th", {}, t)))),
              h("tbody", {}, d.stories.map((x, k) => h("tr", {}, h("td", {}, k + 1), h("td", {}, h("b", {}, x.column)), h("td", {}, h("b", {}, x.beam)), moment ? null : h("td", {}, h("b", {}, x.brace)))))),
            h("div", { class: "help", style: { margin: "8px 0" } }, `${d.ok ? "All checks pass" : "Not every check passes"} · max DCR ${f2(d.max_dcr)} · governing ${d.governing}`),
            h("button", { class: "btn sm primary", onclick: () => { d.stories.forEach((x, k) => { s.stories[k].column = x.column; s.stories[k].beam = x.beam; if (!moment) s.stories[k].brace = x.brace; }); ctx.setExtra(null); ctx.changed(true); } }, "Use these sizes")),
            { right: [h("button", { class: "btn sm ghost", onclick: () => ctx.setExtra(null) }, "Close")] }));
        } catch (e) { toast(e.message); }
      };
      const newStory = rows => ({ ...(rows[rows.length - 1] || story(12, "W14x48", "W18x35", "HSS6x6x3/8", {}, {})) });
      const geo = card("Frame geometry", fields(s, [
        { key: "name", label: "Mark", type: "text" },
        { key: "level", label: "Location", type: "text" },
        { key: "bays", label: "Bay widths (ft, comma separated)", type: "text", cls: "full" },
        moment ? { key: "settings.base", label: "Column bases", type: "seg", options: [["fixed", "Fixed"], ["pinned", "Pinned"]] } : null,
        !moment ? { key: "braced_bays", label: "Braced bays (numbers)", type: "text" } : null,
        !moment ? { key: "settings.layout", label: "Brace layout", type: "select", options: [["chevron", "Chevron (inverted V)"], ["X", "X bracing"], ["diagonal", "Single diagonal"]] } : null,
        !moment ? { key: "settings.x_brace_half", label: "X braces connected at crossing (Lc = L/2)", type: "check", cls: "full", show: x => x.settings.layout === "X" } : null,
        { key: "settings.self_weight", label: "Include member self weight", type: "check", cls: "full" },
      ].filter(Boolean), redraw), { right: [h("button", { class: "btn sm primary", onclick: size }, icon("bolt"), "Size it")] });
      const memb = card("Members by story", rowTable(s.stories, [
        { key: "height", label: "h (ft)", type: "num", width: "64px" },
        { key: "column", label: "Columns", type: "text" },
        { key: "beam", label: "Beams", type: "text" },
        !moment ? { key: "brace", label: "Braces", type: "text" } : null,
      ].filter(Boolean), redraw, { addLabel: "Story", newRow: newStory }), { hint: "row 1 is the first story; beams sit at the top of each story" });
      const loads = card("Loads at each level", rowTable(s.stories, [
        { key: "wD", label: "D (klf)", type: "num" }, { key: "wL", label: "L", type: "num" },
        { key: "wLr", label: "Lr", type: "num" }, { key: "wS", label: "S", type: "num" },
        { key: "W", label: "W (k)", type: "num" }, { key: "E", label: "E (k)", type: "num" },
      ], redraw, { addLabel: "Story", newRow: newStory }), { hint: "beam loads klf on every bay; W, E strength-level story forces" });
      const lean = card("Leaning gravity (outside the frame)", rowTable(s.stories, [
        { key: "leanD", label: "D (k)", type: "num" }, { key: "leanL", label: "L (k)", type: "num" },
        { key: "leanLr", label: "Lr (k)", type: "num" }, { key: "leanS", label: "S (k)", type: "num" },
      ], redraw, { addLabel: "Story", newRow: newStory }), { hint: "gravity on columns that rely on this frame for stability (P-Δ)", collapsible: true, collapsed: !s.stories.some(r => r.leanD || r.leanL) });
      const sets = card("Design settings", fields(s, [
        { key: "settings.wind_drift_factor", label: "Wind for drift (× W)", type: "num" },
        { key: "settings.wind_drift_limit", label: "Wind drift limit h /", type: "num" },
        { key: "settings.Cd", label: "Cd", type: "num" }, { key: "settings.Ie", label: "Ie", type: "num" },
        { key: "settings.seismic_drift", label: "Seismic drift Δa / hsx", type: "num" },
        { key: "settings.rho", label: "ρ", type: "num" }, { key: "settings.SDS", label: "SDS", type: "num" },
        { key: "settings.L_companion", label: "Companion L factor", type: "select", options: [[1.0, "1.0"], [0.5, "0.5 (Lo ≤ 100 psf)"]], numeric: true },
        { key: "settings.beam_Lb", label: "Beam bottom flange Lb (0 = span)", type: "num", unit: "ft" },
        { key: "settings.defl_limit_LL", label: "Beam live defl. L /", type: "num" },
        { key: "settings.defl_limit_TL", label: "Beam total defl. L /", type: "num" },
      ], on), { collapsible: true, collapsed: true });
      return [geo, memb, loads, lean, sets,
        h("div", { class: "help", style: { padding: "0 4px 20px" } }, "AISC 360-22 Direct Analysis Method · ASCE 7-22 LRFD combinations · AISC 341 seismic detailing not checked.")];
    },
    results(r, s, ctx) {
      const views = [["dcr", "DCR"], ["moment", "Moments"]];
      if (r.drift.wind) views.push(["wind", "Wind drift"]);
      if (r.drift.seismic) views.push(["seismic", "Seismic drift"]);
      if (!views.some(v => v[0] === s.view)) s.view = "dcr";
      const elev = h("div", {});
      const comboSel = h("select", { onchange: e => { s.combo = Number(e.target.value); drawElev(); } },
        r.combos.map((c, i) => h("option", { value: i, selected: i === s.combo }, c)));
      if (s.combo >= r.combos.length) s.combo = 0;
      const seg = h("div", { class: "seg" }, views.map(([k, t]) => h("button", { type: "button", class: s.view === k ? "on" : "", onclick: e => {
        s.view = k; seg.querySelectorAll("button").forEach(b => b.classList.toggle("on", b === e.currentTarget)); drawElev(); } }, t)));
      function drawElev() {
        comboSel.style.display = s.view === "moment" ? "" : "none";
        elev.replaceChildren(frameElevation(r, { view: s.view, combo: s.combo }));
      }
      drawElev();
      let sel = null;
      const detail = h("div", {});
      const table = h("div", {});
      const pick = label => {
        sel = sel === label ? null : label;
        const m = r.members.find(x => x.label === label);
        detail.replaceChildren(sel && m ? card(`${m.label} · ${m.shape} (${m.type})`, h("div", {}, checksTable(m.checks),
          kv([["Length", `${f2(m.L)} ft`], m.Lc ? ["Lc", `${f2(m.Lc)} ft`] : null, m.phiPn ? ["φPn", `${f1(m.phiPn)} kip`] : null,
            m.phiMn ? ["φMn (governing)", `${f1(m.phiMn)} kip-ft`] : null, ["Governing combination", m.gov_combo]].filter(Boolean))),
          { right: [h("button", { class: "btn sm ghost", onclick: () => pick(label) }, "Close")] }) : "");
        table.replaceChildren(memberTable(r, pick, sel));
      };
      table.replaceChildren(memberTable(r, pick, sel));
      const w = r.drift.wind, e = r.drift.seismic;
      const ndcr = Math.max(...r.members.map(m => m.dcr));
      return [
        banner(r.ok, `${s.name}: ${moment ? "moment frame" : "braced frame"}`, `${r.model.bays.length} bay${r.model.bays.length > 1 ? "s" : ""} · ${r.model.stories.length} stor${r.model.stories.length > 1 ? "ies" : "y"} · governing: ${r.governing}`, r.max_dcr),
        card("Key results", h("div", { class: "stat-row", style: { gridTemplateColumns: "repeat(4, 1fr)" } },
          stat("Members", f2(ndcr), "max DCR"),
          stat("Δ2nd / Δ1st", f2(r.dam.B2_ratio), r.dam.notional_all ? "> 1.7: notional loads in all combos" : "≤ 1.7"),
          stat("Wind drift", w ? f2(w.dcr) : "–", w ? `DCR, limit h/${w.limit}` : "no wind"),
          stat("Seismic drift", e ? f2(e.dcr) : "–", e ? `DCR · θmax ${fmt(e.theta_max, 3)}` : "no seismic"))),
        card("Elevation", h("div", {}, elev), { right: [comboSel, seg] }),
        card("Members", h("div", {}, table, h("div", { class: "help", style: { marginTop: "6px" } }, `Click a member for its checks. ${r.n_combos} load combinations analyzed (second order).`))),
        detail,
        ...driftTables(r),
        card("Notes & assumptions", notesList(r.notes)),
      ];
    },
    print(r, s) {
      const rows = r.members.map(m => ({ ...m.checks.reduce((a, b) => (b.dcr > a.dcr ? b : a)), name: `${m.label} ${m.shape}: ` + m.checks.reduce((a, b) => (b.dcr > a.dcr ? b : a)).name }));
      printReport({
        title: s.name, kind: moment ? "Steel Moment Frame" : "Steel Braced Frame", ok: r.ok, level: s.level,
        summary: `${r.model.bays.length} bays × ${r.model.stories.length} stories · Direct Analysis Method · governing ${r.governing}`,
        sections: [
          { title: "Elevation (members colored by DCR)", node: frameElevation(r, { view: "dcr", width: 760, print: true }) },
          { title: "Loads by level", node: loadsTable(r) },
          { title: "Governing check of each member", node: checksTable(rows) },
          r.drift.wind || r.drift.seismic ? { title: "Drift", node: h("div", {}, ...driftTables(r).map(c => c.querySelector("table").cloneNode(true))) } : null,
          r.drift.wind ? { title: "Deflected shape, wind drift case", node: frameElevation(r, { view: "wind", width: 760, print: true }) } : null,
          { title: "Analysis", node: kv([["Method", "AISC 360-22 Direct Analysis Method, rigorous second order (P-Δ, P-δ)"], ["Δ2nd / Δ1st", f2(r.dam.B2_ratio)],
            ["Notional loads", r.dam.notional_all ? "all combinations" : "gravity-only combinations"], ["Combinations", String(r.n_combos)],
            ["τb < 1", Object.keys(r.dam.tau_b).length ? Object.entries(r.dam.tau_b).map(([k, v]) => `${k} ${v}`).join(", ") : "none"]]) },
          { title: "Notes", node: notesList(r.notes) },
        ],
      });
    },
  });
}

function loadsTable(r) {
  const st = r.model.stories;
  return h("table", {}, h("thead", {}, h("tr", {}, ["Level", "h (ft)", "D", "L", "Lr", "S (klf)", "W (k)", "E (k)", "Leaning D / L / Lr / S (k)"].map(t => h("th", {}, t)))),
    h("tbody", {}, st.map((s, k) => h("tr", {}, h("td", {}, k + 1), h("td", {}, f1(s.height)),
      ...["D", "L", "Lr", "S"].map(t => h("td", {}, fmt(s.w[t], 2))), h("td", {}, fmt(s.W, 1)), h("td", {}, fmt(s.E, 1)),
      h("td", {}, ["D", "L", "Lr", "S"].map(t => fmt(s.lean[t], 0)).join(" / "))))));
}

export const momentFrame = makeModule("moment");
export const bracedFrame = makeModule("braced");
