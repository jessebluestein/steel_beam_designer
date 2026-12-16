// Beam design module (multi-beam project, compatible with the Steel Beam Designer project file).
import { h, api, fmt, f1, f2, clone, store, toast, download, pickFile, icon, debounce, today } from "../core.js";
import { fields, card, rowTable, LOAD_NAMES } from "../form.js";
import { lineChart, banner, dcrBars, kv, stat, notesList, propsTable, checksTable } from "../charts.js";
import { printReport, collect } from "../report.js";
import { addToPackage } from "../package.js";

const FAMILIES = [["W", "W shapes"], ["HSS", "Rectangular HSS"], ["HSSR", "Round HSS"], ["PIPE", "Pipe"], ["C", "C channels"], ["MC", "MC channels"], ["WT", "WT tees"], ["HP", "HP shapes"], ["S", "S shapes"], ["M", "M shapes"]];
const GRADES = { W: ["A992", "A572 Gr. 50", "A913 Gr. 65", "A36"], HP: ["A572 Gr. 50", "A992", "A36"], HSS: ["A500 Gr. C", "A500 Gr. B", "A1085"], HSSR: ["A500 Gr. C", "A500 Gr. B", "A1085"], PIPE: ["A53 Gr. B", "A500 Gr. C"], C: ["A36", "A572 Gr. 50", "A529 Gr. 50"], MC: ["A36", "A572 Gr. 50"], WT: ["A992", "A36"], S: ["A36", "A572 Gr. 50"], M: ["A36", "A572 Gr. 50"] };

export function newBeam(n = 1) {
  return {
    name: `B-${n}`, level: "", family: "W", shape: "W12x26", grade: "A992", length: 20, self_weight: true,
    supports: [{ x: 0, type: "pin" }, { x: 20, type: "pin" }],
    dist: [
      { type: "D", x1: 0, x2: 20, w1: 15, w2: "", unit: "psf", trib: 10, desc: "floor dead" },
      { type: "L", x1: 0, x2: 20, w1: 40, w2: "", unit: "psf", trib: 10, desc: "floor live" },
    ],
    points: [],
    bracing: { top: { mode: "continuous", spacing: "", points: "" }, bottom: { mode: "supports", spacing: "", points: "" } },
    settings: { pattern: ["L"], L_companion: 1.0, SDS: 1.0, seismic_factor: "rho", rho: 1.3, omega0: 2.5, snow_service_factor: 0.7,
      defl_limit_LL: 360, defl_limit_TL: 240, shear_deformation: false, use_Cb: true, axis: "x", bearing_support: 3.5, bearing_point: 3.5,
      check_web: true, orientation: "stem_down" },
  };
}

function loadProject() {
  const p = store.get("beam-project");
  if (p && p.beams && p.beams.length) return p;
  return { project: { project: "", firm: "", engineer: "" }, active: 0, beams: [newBeam(1)] };
}

export default {
  async packageReports(state) {
    const b = state.beam, P = state.P;
    const r = await api("/api/beam/analyze", { ...b, project: P.project.project, firm: P.project.firm, engineer: P.project.engineer });
    return collect(() => printBeam(P, b, r));
  },
  id: "beam", title: "Beam", icon: "beam", group: "Members",
  sub: "Continuous beams with any supports, cantilevers, pattern live load and lateral bracing",
  mount(root, head) {
    const P = loadProject();
    let res = null, err = null, opts = null, busy = false, wood = null, woodErr = null, woodSel = null, woodSeq = 0;
    P.wood = { show: true, wet: false, kinds: ["sawn", "timber", "glulam", "lvl", "psl"], ...(P.wood || {}) };
    const save = () => store.set("beam-project", P);
    const B = () => P.beams[P.active];
    let wres = null, woodCat = null;
    const WOOD_DEF = { kind: "glulam", name: "", custom: false, grade: "DF-L No.2", b: 3.5, d: 11.25, plies: 1, wet: false };
    const isWood = b => b.material === "wood";
    const woodSpec = b => b.wood.custom ? { custom: true, kind: b.wood.kind, grade: b.wood.grade, b: b.wood.b, d: b.wood.d, plies: b.wood.plies } : { name: b.wood.name };
    api("/api/wood/catalog").then(c => { woodCat = c; if (isWood(B())) drawInputs(); }).catch(() => {});
    for (const b of P.beams) { b.settings = { ...newBeam().settings, ...(b.settings || {}) }; b.family = b.family || famOf(b.shape); }

    const inputsEl = h("div", { class: "inputs" });
    const resultsEl = h("div", { class: "results" });
    root.append(h("div", { class: "workspace" }, inputsEl, resultsEl));

    // ---------- header actions: member list, project file, print
    const sel = h("select", { onchange: e => { P.active = Number(e.target.value); opts = null; drawInputs(); run(); } });
    const drawSel = () => sel.replaceChildren(...P.beams.map((b, i) => h("option", { value: i, selected: i === P.active }, b.name || `Beam ${i + 1}`)));
    head.append(h("div", { class: "member-bar" }, sel,
      h("button", { class: "btn sm", title: "Add beam", onclick: () => { P.beams.push(newBeam(P.beams.length + 1)); P.active = P.beams.length - 1; changed(true); } }, icon("plus"), "New"),
      h("button", { class: "btn sm", title: "Duplicate beam", onclick: () => { const c = clone(B()); c.name += " (copy)"; P.beams.splice(P.active + 1, 0, c); P.active++; changed(true); } }, icon("copy")),
      h("button", { class: "btn sm", title: "Delete beam", onclick: () => { if (P.beams.length < 2) return toast("A project needs at least one beam."); if (!confirm(`Delete ${B().name}?`)) return; P.beams.splice(P.active, 1); P.active = Math.max(0, P.active - 1); changed(true); } }, icon("trash"))),
      h("button", { class: "btn sm", onclick: async () => { const t = await pickFile(); if (!t) return; try { const d = JSON.parse(t); if (!d.beams) throw 0; Object.assign(P, { project: d.project || {}, beams: d.beams, active: d.active || 0 }); for (const b of P.beams) { b.settings = { ...newBeam().settings, ...(b.settings || {}) }; b.family = b.family || famOf(b.shape); } changed(true); toast(`Opened ${P.beams.length} beams`); } catch { toast("Not a beam project file."); } } }, icon("open"), "Open"),
      h("button", { class: "btn sm", onclick: () => download(`${P.project.project || "Project"} - Steel Beam Design.json`, JSON.stringify(P, null, 1)) }, icon("save"), "Save"),
      h("button", { class: "btn sm", title: "Add this beam to the calc package", onclick: () => {
        const b = B();
        if (isWood(b)) { if (!wres) return toast("Fix the inputs first."); return addToPackage("wood", `Wood beam: ${b.name} (${wres.name})`, { P: { project: P.project }, beam: clone(b), spec: woodSpec(b), wet: b.wood.wet }); }
        if (!res) return toast("Fix the inputs first."); addToPackage("beam", `Beam: ${b.name}`, { P: { project: P.project, settings: P.settings }, beam: b }); } }, icon("plus"), "Package"),
      h("button", { class: "btn sm primary", onclick: () => { if (isWood(B())) { wres && printWood(P, B(), wres); } else res && printBeam(P, B(), res); } }, icon("print"), "Print calc"));

    function changed(redraw) {
      save();
      if (redraw) { drawSel(); drawInputs(); }
      runSoon();
    }
    const runSoon = debounce(run, 280);

    async function run() {
      busy = true; resultsEl.classList.add("busy");
      const b0 = B();
      if (isWood(b0)) {
        b0.wood = { ...WOOD_DEF, ...(b0.wood || {}) };
        try {
          if (!b0.wood.custom && !b0.wood.name) {      // first switch to wood: start from the lightest passing member
            const alt = await api("/api/wood/alternatives", { model: b0, per_kind: 1 });
            const pick = alt.options.slice().sort((x, y) => x.plf - y.plf)[0];
            b0.wood.name = pick ? pick.name : "5-1/8 × 12 24F-V4 DF GLB"; b0.wood.kind = pick ? pick.kind : "glulam";
            save(); drawInputs();
          }
          wres = await api("/api/wood/check", { model: b0, member: woodSpec(b0), wet: b0.wood.wet }); err = null;
        } catch (e) { err = e.message; wres = null; }
        busy = false; resultsEl.classList.remove("busy");
        drawResults();
        return;
      }
      try { res = await api("/api/beam/analyze", { ...B(), project: P.project.project, firm: P.project.firm, engineer: P.project.engineer }); err = null; }
      catch (e) { err = e.message; }
      busy = false; resultsEl.classList.remove("busy");
      drawResults();
      runWood();
    }

    // wood alternatives (NDS ASD), fetched after the steel results
    async function runWood() {
      const b = B(), seq = ++woodSeq;
      if (!P.wood.show || err || b.settings.axis !== "x") { wood = null; woodSel = null; drawWood(); return; }
      try {
        const w = await api("/api/wood/alternatives", { model: b, wet: P.wood.wet, kinds: P.wood.kinds, per_kind: 2 });
        if (seq !== woodSeq) return;
        wood = w; woodErr = null;
        if (woodSel) {
          const still = w.options.find(o => o.name === woodSel.name);
          woodSel = still ? await api("/api/wood/check", { model: b, member: { name: still.name }, wet: P.wood.wet }) : null;
          if (seq !== woodSeq) return;
        }
      } catch (e) { if (seq !== woodSeq) return; wood = null; woodErr = e.message; }
      drawWood();
    }
    const woodEl = h("div", {});
    function drawWood() { woodEl.replaceChildren(woodCard()); }
    function woodCard() {
      const b = B();
      const toggles = [
        h("label", { class: "chk-inline" }, h("input", { type: "checkbox", checked: P.wood.wet, onchange: e => { P.wood.wet = e.target.checked; save(); runWood(); } }), " Wet service"),
        h("button", { class: "btn sm ghost", onclick: () => { P.wood.show = !P.wood.show; save(); runWood(); } }, P.wood.show ? "Hide" : "Show"),
      ];
      if (!P.wood.show) return card("Wood alternatives", h("div", { class: "help" }, "Hidden. Show to see sawn lumber, glulam, LVL and PSL members that work for these loads (NDS, ASD)."), { right: toggles });
      if (b.settings.axis !== "x") return card("Wood alternatives", h("div", { class: "help" }, "Wood alternatives are offered for strong-axis bending only."), { right: toggles });
      const kindSeg = h("div", { class: "seg" }, [["sawn", "Sawn"], ["timber", "Timber"], ["glulam", "Glulam"], ["lvl", "LVL"], ["psl", "PSL"]].map(([k, t]) =>
        h("button", { type: "button", class: P.wood.kinds.includes(k) ? "on" : "", onclick: () => {
          const i = P.wood.kinds.indexOf(k); if (i >= 0) { if (P.wood.kinds.length > 1) P.wood.kinds.splice(i, 1); } else P.wood.kinds.push(k);
          save(); runWood(); } }, t)));
      let body;
      if (woodErr) body = h("div", { class: "err" }, woodErr);
      else if (!wood) body = h("div", { class: "help" }, "Checking wood members…");
      else if (!wood.options.length) body = h("div", { class: "help" }, "No wood member in the catalog works for these loads. Steel it is.");
      else body = h("div", { class: "opt-list" }, wood.options.map(o =>
        h("div", { class: "opt wood" + (woodSel && woodSel.name === o.name ? " sel" : ""), onclick: async () => {
          try { woodSel = await api("/api/wood/check", { model: b, member: { name: o.name }, wet: P.wood.wet }); } catch (e) { toast(e.message); }
          drawWood(); } },
          h("span", { class: "pill neutral" }, o.kind_label),
          h("div", {}, h("b", {}, o.name), h("div", { class: "m" }, `${f1(o.plf)} plf · max DCR ${f2(o.max_ratio)} · ${o.governing}`)),
          h("span", { class: "btn sm" }, "Details"))));
      return card("Wood alternatives · NDS (ASD)", h("div", {},
        h("div", { class: "wood-bar" }, kindSeg),
        body,
        woodSel ? woodDetail(woodSel, b) : null,
        h("div", { class: "help", style: { marginTop: "8px" } }, "Lightest passing members of each kind for the same spans, supports, loads and bracing. DF-L sawn lumber, 24F-V4/V8 DF glulam and generic 2.0E LVL / 2.2E PSL (verify SCL values with the manufacturer).")),
        { right: toggles });
    }
    function woodDetail(w, b) {
      return h("div", { class: "wood-detail" },
        h("div", { class: "wood-detail-head" }, h("b", {}, w.name), h("span", { class: "pill " + (w.ok ? "ok" : "bad") }, w.ok ? "OK" : "NG"),
          h("span", { style: { flex: 1 } }),
          h("button", { class: "btn sm", onclick: () => addToPackage("wood", `Wood beam: ${b.name} (${w.name})`, { P: { project: P.project }, beam: clone(b), member: w.name, wet: P.wood.wet }) }, icon("plus"), "Package"),
          h("button", { class: "btn sm primary", onclick: () => printWood(P, b, w) }, icon("print"), "Print calc"),
          h("button", { class: "btn sm ghost", onclick: () => { woodSel = null; drawWood(); } }, "Close")),
        checksTable(w.checks),
        h("div", { class: "cols2" },
          kv([["Section", `${fmt(w.b, 3)} × ${fmt(w.d, 3)} in`], ["A / S / I", `${f1(w.props.A)} in² / ${f1(w.props.S)} in³ / ${f1(w.props.I)} in⁴`],
            ["Fb / Fv / Fc⊥", `${w.props.Fb} / ${w.props.Fv} / ${w.props.Fc_perp} psi`], ["E / Emin", `${fmt(w.props.E / 1e6, 2)} / ${fmt(w.props.Emin / 1e6, 3)} ×10⁶ psi`]]),
          kv([["Bending factors", w.bending ? w.bending.factors : "–"], ["Unbraced length lu", w.bending ? (w.bending.lu ? `${f2(w.bending.lu)} ft` : "braced") : "–"],
            ["Shear factors", w.shear.factors], ["Creep (Kcr " + w.Kcr + ")", `+${f2(w.creep_extra)} in long-term`]])),
        notesList(w.notes));
    }

    // ---------- inputs
    function drawInputs() {
      const b = B();
      const onCh = (k) => { if (k === "name") drawSel();
        if (k === "material") { opts = null; wres = null; res = null; }
        if (k === "wood.kind") { const first = woodCat && woodCat.members.find(m => m.kind === b.wood.kind); b.wood.name = first ? first.name : ""; if (woodCat) b.wood.grade = woodCat.grades[b.wood.kind][0]; }
        if (k === "wood.custom" && b.wood.custom && woodCat) {
          const m = woodCat.members.find(x => x.name === b.wood.name);
          if (m) Object.assign(b.wood, { b: m.b, d: m.d, plies: 1, grade: m.grade });
          if (!woodCat.grades[b.wood.kind].includes(b.wood.grade)) b.wood.grade = woodCat.grades[b.wood.kind][0];
        }
        if (k === "material" || k.startsWith("wood.")) { changed(true); return; } if (k === "family") { b.shape = defaultShape(b.family); b.grade = GRADES[b.family][0]; drawInputs(); } if (k === "length") syncLength(b); changed(k === "length" || k === "bracing.top.mode" || k === "bracing.bottom.mode" || k === "settings.axis"); };
      const proj = card("Project", fields(P.project, [
        { key: "project", label: "Project", type: "text", cls: "full" },
        { key: "firm", label: "Firm", type: "text" }, { key: "engineer", label: "Engineer", type: "text" },
      ], () => save()), { collapsible: true, collapsed: !!P.project.project });
      b.material = b.material || "steel";
      b.wood = { ...WOOD_DEF, ...(b.wood || {}) };
      const wd = isWood(b), st_ = () => !isWood(b);
      const KINDS = [["sawn", "Sawn lumber"], ["timber", "Timber (B&S)"], ["glulam", "Glulam"], ["lvl", "LVL"], ["psl", "PSL"]];
      const woodNames = s => { const l = woodCat ? woodCat.members.filter(m => m.kind === s.wood.kind).map(m => m.name) : []; return l.includes(s.wood.name) || !s.wood.name ? l : [s.wood.name, ...l]; };
      const member = card("Member", fields(b, [
        { key: "name", label: "Mark / description", type: "text", cls: "span2" },
        { key: "level", label: "Level", type: "text" },
        { key: "material", label: "Material", type: "seg", options: [["steel", "Steel"], ["wood", "Wood"]], cls: "full" },
        { key: "family", label: "Shape type", type: "select", options: FAMILIES, show: st_ },
        { key: "shape", label: "Shape", type: "shape", families: s => [s.family], show: st_ },
        { key: "grade", label: "Steel", type: "select", options: s => GRADES[s.family] || ["A992"], show: st_ },
        { key: "wood.kind", label: "Product", type: "select", options: KINDS, show: () => wd },
        { key: "wood.name", label: "Member", type: "select", options: woodNames, cls: "span2", show: s => wd && !s.wood.custom },
        { key: "wood.grade", label: "Grade", type: "select", options: s => (woodCat ? woodCat.grades[s.wood.kind] : [s.wood.grade]), show: s => wd && s.wood.custom },
        { key: "wood.b", label: "Width b (one ply)", type: "num", unit: "in", show: s => wd && s.wood.custom },
        { key: "wood.d", label: "Depth d", type: "num", unit: "in", show: s => wd && s.wood.custom },
        { key: "wood.plies", label: "Plies", type: "num", show: s => wd && s.wood.custom },
        { key: "length", label: "Total length", type: "num", unit: "ft" },
        { key: "settings.axis", label: "Bending axis", type: "seg", options: [["x", "Strong"], ["y", "Weak"]], show: st_ },
        { key: "wood.custom", label: "Custom size", type: "check", show: () => wd },
        { key: "wood.wet", label: "Wet service", type: "check", show: () => wd },
        { key: "self_weight", label: "Include self weight", type: "check", cls: "full" },
      ], onCh, 3), { right: [h("button", { class: "btn sm primary", onclick: optimize }, icon("bolt"), "Size it")] });
      const supports = card("Supports", rowTable(b.supports, [
        { key: "x", label: "x (ft)", type: "num" },
        { key: "type", label: "Type", type: "select", options: [["pin", "Pin / roller"], ["fixed", "Fixed"]] },
      ], () => changed(), { addLabel: "Support", newRow: r => ({ x: b.length, type: "pin" }) }), { hint: "length past the last support is a cantilever" });
      const dist = card("Distributed loads", rowTable(b.dist, [
        { key: "type", label: "Type", type: "type", width: "64px" },
        { key: "w1", label: "w1", type: "num" }, { key: "w2", label: "w2", type: "num", placeholder: "=w1" },
        { key: "unit", label: "Unit", type: "select", options: ["psf", "klf"], width: "60px", redraw: true },
        { key: "trib", label: "Trib (ft)", type: "num" },
        { key: "x1", label: "x1", type: "num" }, { key: "x2", label: "x2", type: "num" },
        { key: "desc", label: "Description", type: "text" },
      ], () => changed(), { addLabel: "Distributed load", newRow: () => ({ type: "D", x1: 0, x2: b.length, w1: "", w2: "", unit: "psf", trib: 10, desc: "" }) }),
      { hint: "psf × trib or klf" });
      const pts = card("Point loads & moments", rowTable(b.points, [
        { key: "type", label: "Type", type: "type", width: "64px" },
        { key: "x", label: "x (ft)", type: "num" }, { key: "P", label: "P (kip)", type: "num" }, { key: "M", label: "M (k-ft)", type: "num" },
        { key: "desc", label: "Description", type: "text" },
      ], () => changed(), { addLabel: "Point load", newRow: () => ({ type: "D", x: b.length / 2, P: "", M: "", desc: "" }) }), { hint: "P down +, M counterclockwise +" });
      const modeOpts = [["continuous", "Continuous"], ["supports", "At supports only"], ["spacing", "At spacing"], ["points", "At points"]];
      const brace = card("Lateral bracing", h("div", {},
        fields(b, [
          { key: "bracing.top.mode", label: "Top flange", type: "select", options: modeOpts },
          { key: "bracing.top.spacing", label: "Spacing", type: "num", unit: "ft", show: s => s.bracing.top.mode === "spacing" },
          { key: "bracing.top.points", label: "Locations (ft, comma separated)", type: "text", show: s => s.bracing.top.mode === "points" },
          { key: "bracing.bottom.mode", label: "Bottom flange", type: "select", options: modeOpts, cls: "" },
          { key: "bracing.bottom.spacing", label: "Spacing", type: "num", unit: "ft", show: s => s.bracing.bottom.mode === "spacing" },
          { key: "bracing.bottom.points", label: "Locations (ft, comma separated)", type: "text", show: s => s.bracing.bottom.mode === "points" },
        ], onCh), h("div", { class: "help", style: { marginTop: "8px" } }, "Supports always count as braced. Sheathing or joists fastened to the top flange: continuous. A dropped beam with nothing attached: supports only.")));
      const st = b.settings;
      const setts = card("Design settings", h("div", {},
        fields(b, [
          { key: "settings.defl_limit_LL", label: "Live defl. L /", type: "num" },
          { key: "settings.defl_limit_TL", label: "Total defl. L /", type: "num" },
          { key: "settings.L_companion", label: "Companion L factor", type: "select", options: [[1.0, "1.0"], [0.5, "0.5 (Lo ≤ 100 psf)"]], numeric: true },
          { key: "settings.snow_service_factor", label: "Service snow factor", type: "num" },
          { key: "settings.SDS", label: "SDS", type: "num" },
          { key: "settings.seismic_factor", label: "Seismic factor", type: "select", options: [["rho", "ρ (redundancy)"], ["omega", "Ω0 (overstrength)"]] },
          { key: "settings.rho", label: "ρ", type: "num", show: s => s.settings.seismic_factor === "rho" },
          { key: "settings.omega0", label: "Ω0", type: "num", show: s => s.settings.seismic_factor === "omega" },
          { key: "settings.bearing_support", label: "Bearing length at supports", type: "num", unit: "in" },
          { key: "settings.bearing_point", label: "Bearing length at point loads", type: "num", unit: "in" },
          { key: "settings.orientation", label: "Tee orientation", type: "select", options: [["stem_down", "Stem down"], ["stem_up", "Stem up"]], show: s => ["WT", "MT", "ST"].includes(s.family) },
          { key: "settings.use_Cb", label: "Use Cb > 1.0", type: "check" },
          { key: "settings.shear_deformation", label: "Shear deformation", type: "check" },
          { key: "settings.check_web", label: "Web yielding & crippling (J10)", type: "check", cls: "full" },
        ], onCh),
        h("div", { class: "field full", style: { marginTop: "10px" } }, h("label", {}, "Pattern (skip) load on"),
          h("div", { class: "seg" }, ["L", "Lr", "S"].map(t => h("button", { type: "button", class: st.pattern.includes(t) ? "on" : "", onclick: e => {
            const i = st.pattern.indexOf(t); if (i >= 0) st.pattern.splice(i, 1); else st.pattern.push(t);
            e.currentTarget.classList.toggle("on"); changed();
          } }, t))))), { collapsible: true, collapsed: true });
      inputsEl.replaceChildren(proj, member, supports, dist, pts, brace, setts,
        h("div", { class: "help", style: { padding: "0 4px 20px" } }, "AISC 360-22 LRFD · ASCE 7-22 load combinations · Results update as you type."));
    }

    function syncLength(b) {
      const L = Number(b.length);
      if (!Number.isFinite(L)) return;
      if (b.supports.length === 2 && b.supports[0].x === 0) b.supports[1].x = L;
      for (const d of b.dist) if (Number(d.x2) > L || d._full) d.x2 = L;
    }

    async function optimize() {
      const b = B();
      resultsEl.classList.add("busy");
      if (isWood(b)) {
        try {
          const alt = await api("/api/wood/alternatives", { model: b, wet: b.wood.wet, per_kind: 4 });
          opts = alt.options;
          if (!opts.length) toast("No wood member in the catalog passes.");
        } catch (e) { toast(e.message); }
        resultsEl.classList.remove("busy"); drawResults(); resultsEl.scrollTo({ top: 0, behavior: "smooth" });
        return;
      }
      try {
        opts = await api("/api/beam/design", { model: b, families: [b.family], count: 8 });
        if (!opts.length) toast("No shape in this family passes.");
      } catch (e) { toast(e.message); }
      resultsEl.classList.remove("busy");
      drawResults();
      resultsEl.scrollTo({ top: 0, behavior: "smooth" });
    }

    // ---------- results
    function drawResults() {
      const b = B();
      if (err) { resultsEl.replaceChildren(h("div", { class: "err" }, err), sketchCard(b, null)); return; }
      if (isWood(b)) { drawWoodResults(b); return; }
      if (!res) { resultsEl.replaceChildren(h("div", { class: "help" }, "Calculating…")); return; }
      const r = res, c = r.checks, fx = r.flexure, sh = r.shear, dl = r.deflection;
      const maxd = Math.max(...Object.values(c).map(v => v.dcr));
      const govName = Object.entries(c).sort((a, b) => b[1].dcr - a[1].dcr)[0][0];
      const NAMES = { flexure: "Flexure", shear: "Shear", defl_LL: "Live load deflection", defl_TL: "Total load deflection", web: "Web local yielding/crippling" };
      const ratio = g => g && g.ratio ? `L/${Math.round(g.ratio)}` : "–";
      const top = h("div", {},
        banner(r.ok, `${r.section.name} · ${b.name}`, `${r.section.grade} (Fy = ${r.section.Fy} ksi) · ${f1(b.length)} ft · governed by ${NAMES[govName].toLowerCase()}`, maxd),
        opts ? optionsCard(opts, b) : null,
        h("div", { class: "cols2" },
          card("Demand / capacity", dcrBars([
            ["Flexure", c.flexure.dcr, fx.combo], ["Shear", c.shear.dcr, sh.combo],
            ["Live deflection", c.defl_LL.dcr], ["Total deflection", c.defl_TL.dcr],
            c.web ? ["Web yielding/crippling", c.web.dcr] : null])),
          card("Key results", h("div", { class: "stat-row" },
            stat("Mu", `${f1(fx.Mu)}`, `φMn ${f1(fx.phiMn)} kip-ft`), stat("Vu", `${f1(Math.abs(sh.Vu))}`, `φVn ${f1(sh.phiVn)} kip`),
            stat("Δ live", dl.LL.governing ? `${f2(dl.LL.governing.defl)}"` : "–", ratio(dl.LL.governing)),
            stat("Δ total", dl.TL.governing ? `${f2(dl.TL.governing.defl)}"` : "–", ratio(dl.TL.governing))))),
        woodEl,
        sketchCard(b, r),
        diagramsCard(r),
        h("div", { class: "cols2" }, flexureCard(r), shearDeflCard(r)),
        reactionsCard(r),
        r.web && r.web.length ? card("Web local yielding & crippling (J10)", webTable(r.web)) : null,
        h("div", { class: "cols2" },
          card(`Section · ${r.section.name}`, propsTable(r.section, ["W", "A", "d", "bf", "tw", "tf", "Ht", "B", "tdes", "OD", "Ix", "Zx", "Sx", "Iy", "ry", "rts", "J", "bf/2tf", "h/tw", "b/t", "h/t", "D/t"])),
          card("Notes & assumptions", h("div", {}, notesList([
            `${r.n_strength_combos} strength combinations evaluated (ASCE 7-22 2.3, with pattern live load).`,
            `Lateral bracing: top flange ${b.bracing.top.mode}, bottom flange ${b.bracing.bottom.mode}.`,
            ...r.notes]),
            r.section.I_req_defl ? h("div", { class: "help", style: { marginTop: "8px" } }, `I required for deflection: ${f1(r.section.I_req_defl)} in⁴ (provided ${f1(r.section.I_used)} in⁴).`) : null))));
      resultsEl.replaceChildren(top);
    }

    function drawWoodResults(b) {
      if (!wres) { resultsEl.replaceChildren(h("div", { class: "help" }, "Calculating…")); return; }
      const w = wres, d = w.diagrams;
      const optCard = opts ? card("Lightest passing wood members", opts.length ? h("div", { class: "opt-list" }, opts.map(o =>
        h("div", { class: "opt wood", onclick: () => { b.wood.custom = false; b.wood.kind = o.kind; b.wood.name = o.name; opts = null; changed(true); } },
          h("span", { class: "pill neutral" }, o.kind_label),
          h("div", {}, h("b", {}, o.name), h("div", { class: "m" }, `${f1(o.plf)} plf · max DCR ${f2(o.max_ratio)} · ${o.governing}`)),
          h("span", { class: "btn sm" }, "Use")))) : h("div", { class: "help" }, "No passing member found."),
        { right: [h("button", { class: "btn sm ghost", onclick: () => { opts = null; drawResults(); } }, "Close")] }) : null;
      const short = n => n.replace(/ \(.*$/, "");
      resultsEl.replaceChildren(h("div", {},
        banner(w.ok, `${w.name} · ${b.name}`, `${w.kind_label} · ${f1(b.length)} ft · NDS (ASD) · governed by ${short(w.governing).toLowerCase()}`, w.max_ratio),
        optCard,
        h("div", { class: "cols2" },
          card("Demand / capacity", dcrBars(w.checks.map(c => [short(c.name), c.dcr]))),
          card("Key results", h("div", { class: "stat-row" },
            stat("M", w.bending ? f1(w.bending.M) : "–", w.bending ? `fb ${Math.round(w.bending.fb)} / F'b ${Math.round(w.bending.Fbp)} psi` : ""),
            stat("V", f1(w.shear.V), `fv ${Math.round(w.shear.fv)} / F'v ${Math.round(w.shear.Fvp)} psi`),
            stat("Δ live", w.defl_LL ? `${f2(w.defl_LL.defl)}"` : "–", w.defl_LL ? `limit ${f2(w.defl_LL.allow)}"` : ""),
            stat("Δ total", w.defl_TL ? `${f2(w.defl_TL.defl)}"` : "–", w.defl_TL ? `limit ${f2(w.defl_TL.allow)}"` : "")))),
        card("Loading diagram", beamSketch({ ...b, _label: w.name }, null)),
        d ? card("Moment and shear envelopes (ASD)", h("div", {},
          lineChart([{ x: d.x, y: d.M_max.map(v => Math.max(v, 0)), color: "#2563eb", fill: true, label: "M+" }, { x: d.x, y: d.M_min.map(v => Math.min(v, 0)), color: "#7c3aed", fill: true, label: "M−" }],
            { invertY: true, xName: "x", xUnit: "ft", yUnit: "kip-ft", yDigits: 1, height: 190 }),
          lineChart([{ x: d.x, y: d.V_max, color: "#0891b2", fill: true, label: "V max" }, { x: d.x, y: d.V_min, color: "#0d9488", fill: true, label: "V min" }],
            { xName: "x", xUnit: "ft", yUnit: "kip", yDigits: 1, height: 160 }))) : null,
        card("Checks", checksTable(w.checks)),
        h("div", { class: "cols2" },
          card(`Member · ${w.name}`, kv([["Section", `${fmt(w.b, 3)} × ${fmt(w.d, 3)} in, ${f1(w.plf)} plf`], ["A / S / I", `${f1(w.props.A)} in² / ${f1(w.props.S)} in³ / ${f1(w.props.I)} in⁴`],
            ["Fb / Fv / Fc⊥", `${w.props.Fb} / ${w.props.Fv} / ${w.props.Fc_perp} psi`], ["E / Emin", `${fmt(w.props.E / 1e6, 2)} / ${fmt(w.props.Emin / 1e6, 3)} ×10⁶ psi`],
            ["Bending factors", w.bending ? w.bending.factors : "–"], ["Unbraced length lu", w.bending ? (w.bending.lu ? `${f2(w.bending.lu)} ft` : "braced") : "–"],
            ["Shear factors", w.shear.factors], ["Reactions (ASD max)", w.reactions_lb.map(r => `${fmt(r / 1000, 2)} k`).join(", ")],
            ["Bearing length req'd", w.bearing_req.map(v => `${f2(v)} in`).join(", ")]])),
          card("Notes & assumptions", notesList(w.notes)))));
    }

    function optionsCard(list, b) {
      return card("Lightest passing shapes", list.length ? h("div", { class: "opt-list" }, list.map(o =>
        h("div", { class: "opt", onclick: () => { b.shape = o.shape; opts = null; changed(true); } },
          h("b", {}, o.shape), h("span", { class: "m" }, `${f1(o.W)} plf · flexure ${f2(o.flexure)} · shear ${f2(o.shear)} · Δ ${f2(Math.max(o.defl_LL, o.defl_TL))}${o.web !== undefined ? ` · web ${f2(o.web)}` : ""}`),
          h("span", { class: "btn sm" }, "Use")))) : h("div", { class: "help" }, "No passing shape found."),
        { right: [h("button", { class: "btn sm ghost", onclick: () => { opts = null; drawResults(); } }, "Close")] });
    }

    drawSel(); drawInputs(); run();
  },
};

function famOf(shape) {
  const s = String(shape || "").toUpperCase();
  if (s.startsWith("HSS")) return s.split("X").length === 2 ? "HSSR" : "HSS";
  if (s.startsWith("PIPE")) return "PIPE";
  for (const f of ["MC", "WT", "HP", "C", "S", "M", "W"]) if (s.startsWith(f)) return f;
  return "W";
}
function defaultShape(f) {
  return { W: "W12x26", HSS: "HSS8x4x1/4", HSSR: "HSS6.625x0.250", PIPE: "Pipe6STD", C: "C10x15.3", MC: "MC10x22", WT: "WT6x13", HP: "HP10x42", S: "S10x25.4", M: "M10x9" }[f] || "W12x26";
}

// ----------------------------------------------------------------- beam sketch
export function beamSketch(b, r, { width = 900 } = {}) {
  const L = Number(b.length) || 1;
  const W = width, padL = 40, padR = 40, iw = W - padL - padR;
  const X = x => padL + (x / L) * iw;
  const loads = (b.dist || []).filter(d => d.w1 !== "" && Number(d.w1) !== 0);
  const kl = d => { const k = d.unit === "psf" ? (Number(d.trib) || 0) / 1000 : 1; return [Number(d.w1) * k, (d.w2 === "" || d.w2 === undefined || d.w2 === null ? Number(d.w1) : Number(d.w2)) * k]; };
  const maxw = Math.max(0.001, ...loads.map(d => Math.max(...kl(d).map(Math.abs))));
  const bandH = 26, gap = 4;
  const nb = loads.length;
  const ptop = (b.points || []).some(p => Number(p.P)) ? 46 : 8;
  const beamY = ptop + nb * (bandH + gap) + 18;
  const beamH = 16;
  const H = beamY + beamH + 80;
  const svg = h("svg", { class: "sketch", viewBox: `0 0 ${W} ${H}` });
  svg.append(h("defs", {},
    h("marker", { id: "arr", viewBox: "0 0 10 10", refX: 5, refY: 9, markerWidth: 7, markerHeight: 7, orient: "auto" }, h("path", { d: "M0,0 L10,0 L5,10 z", fill: "#0f172a" })),
    h("pattern", { id: "hatch", width: 6, height: 6, patternUnits: "userSpaceOnUse", patternTransform: "rotate(45)" }, h("line", { x1: 0, y1: 0, x2: 0, y2: 6, stroke: "#475569", "stroke-width": 1.5 }))));
  // distributed loads stacked
  loads.forEach((d, i) => {
    const [w1, w2] = kl(d);
    const y0 = beamY - 10 - i * (bandH + gap);
    const s1 = Math.max(0.55, Math.abs(w1) / maxw), s2 = Math.max(0.55, Math.abs(w2) / maxw);
    const x1 = X(Math.max(0, Number(d.x1) || 0)), x2 = X(Math.min(L, d.x2 === "" ? L : Number(d.x2)));
    const col = `var(--${d.type})`;
    svg.append(h("polygon", { points: `${x1},${y0} ${x1},${y0 - bandH * s1} ${x2},${y0 - bandH * s2} ${x2},${y0}`, fill: col, "fill-opacity": .16, stroke: col, "stroke-width": 1.2 }));
    const txt = `${d.type}  ${fmt(w1, 3)}${Math.abs(w2 - w1) > 1e-9 ? "→" + fmt(w2, 3) : ""} klf${d.desc ? " · " + d.desc : ""}`;
    svg.append(h("text", { x: (x1 + x2) / 2, y: y0 - bandH * Math.max(s1, s2) / 2 + 4, "text-anchor": "middle", "font-size": 11, fill: col, "font-weight": 700, stroke: "var(--panel)", "stroke-width": 3, "paint-order": "stroke" }, txt));
  });
  // beam
  svg.append(h("rect", { x: X(0), y: beamY, width: iw, height: beamH, fill: "#cbd5e1", stroke: "#334155", "stroke-width": 1.2, rx: 1.5 }));
  svg.append(h("line", { x1: X(0), x2: X(L), y1: beamY + 3, y2: beamY + 3, stroke: "#334155", "stroke-width": .8 }));
  svg.append(h("line", { x1: X(0), x2: X(L), y1: beamY + beamH - 3, y2: beamY + beamH - 3, stroke: "#334155", "stroke-width": .8 }));
  svg.append(h("text", { x: X(L / 2), y: beamY + beamH / 2 + 4, "text-anchor": "middle", "font-size": 11, "font-weight": 700, fill: "#0f172a" }, b._label || b.shape));
  // bracing marks
  const brMarks = (fl, yy) => {
    const br = b.bracing[fl];
    let pts = [];
    if (br.mode === "spacing" && Number(br.spacing) > 0) for (let x = 0; x <= L + 1e-9; x += Number(br.spacing)) pts.push(x);
    if (br.mode === "points") pts = String(br.points || "").split(/[,;]/).map(Number).filter(Number.isFinite);
    if (br.mode === "continuous") {
      svg.append(h("line", { x1: X(0), x2: X(L), y1: yy, y2: yy, stroke: "#16a34a", "stroke-width": 3, "stroke-dasharray": "2 3" }));
    }
    pts.forEach(x => svg.append(h("path", { d: `M${X(x) - 4},${yy - 4} l8,8 m0,-8 l-8,8`, stroke: "#16a34a", "stroke-width": 1.8 })));
  };
  brMarks("top", beamY - 3); brMarks("bottom", beamY + beamH + 3);
  // point loads
  (b.points || []).forEach(p => {
    const P = Number(p.P) || 0, M = Number(p.M) || 0;
    const x = X(Math.min(Math.max(Number(p.x) || 0, 0), L));
    const col = `var(--${p.type})`;
    if (P) {
      const y1 = P > 0 ? beamY - 2 - nb * (bandH + gap) - 30 : beamY - 4, y2 = P > 0 ? beamY - 2 : beamY - 2 - nb * (bandH + gap) - 30;
      svg.append(h("line", { x1: x, x2: x, y1, y2, stroke: col, "stroke-width": 2, "marker-end": "url(#arr)" }));
      svg.append(h("text", { x: x + 5, y: Math.min(y1, y2) + 10, "font-size": 11, "font-weight": 600, fill: col }, `${p.type} ${fmt(P, 2)} k`));
    }
    if (M) svg.append(h("path", { d: `M${x - 10},${beamY - 6} a 11 11 0 1 1 20 0`, fill: "none", stroke: col, "stroke-width": 1.8 }),
      h("text", { x: x + 14, y: beamY - 12, "font-size": 11, fill: col }, `${fmt(M, 1)} k-ft`));
  });
  // supports
  const sy = beamY + beamH;
  (b.supports || []).forEach(s => {
    const x = X(Number(s.x) || 0);
    if (s.type === "fixed") {
      const left = Number(s.x) < L / 2;
      svg.append(h("rect", { x: left ? x - 10 : x, y: beamY - 18, width: 10, height: beamH + 36, fill: "url(#hatch)", stroke: "#475569" }));
    } else {
      svg.append(h("polygon", { points: `${x},${sy + 1} ${x - 9},${sy + 16} ${x + 9},${sy + 16}`, fill: "#fff", stroke: "#0f172a", "stroke-width": 1.5 }));
      svg.append(h("line", { x1: x - 12, x2: x + 12, y1: sy + 19, y2: sy + 19, stroke: "#0f172a", "stroke-width": 1.5 }));
    }
  });
  // dimensions
  const xs = [...new Set([0, L, ...(b.supports || []).map(s => Number(s.x))].filter(Number.isFinite))].sort((a, c) => a - c);
  const dy = sy + 40;
  for (let i = 0; i < xs.length - 1; i++) {
    const a = X(xs[i]), c = X(xs[i + 1]);
    svg.append(h("line", { x1: a, x2: c, y1: dy, y2: dy, stroke: "#3b82f6", "stroke-width": 1 }));
    svg.append(h("line", { x1: a, x2: a, y1: dy - 5, y2: dy + 5, stroke: "#3b82f6" }), h("line", { x1: c, x2: c, y1: dy - 5, y2: dy + 5, stroke: "#3b82f6" }));
    svg.append(h("text", { x: (a + c) / 2, y: dy - 5, "text-anchor": "middle", "font-size": 11, fill: "#1d4ed8", "font-weight": 600 }, `${fmt(xs[i + 1] - xs[i], 2).replace(/\.00$/, "")} ft`));
  }
  if (r && r.reactions) r.reactions.forEach(rr => {
    svg.append(h("text", { x: X(rr.x), y: dy + 18, "text-anchor": "middle", "font-size": 10.5, fill: "#475569" }, `R = ${fmt(rr.asd_max, 1)} k (ASD)`));
  });
  return svg;
}

function sketchCard(b, r) {
  return card("Loading diagram", beamSketch(b, r), { hint: "green: braced flange · arrows: point loads" });
}

function diagramsCard(r) {
  const d = r.diagrams;
  const fx = r.flexure, sh = r.shear;
  const tabs = h("div", { class: "tabs" });
  const body = h("div");
  const views = {
    "Moment": () => h("div", {}, lineChart([
      { x: d.x, y: d.M_max.map(v => Math.max(v, 0)), color: "#2563eb", fill: true, label: "M+" },
      { x: d.x, y: d.M_min.map(v => Math.min(v, 0)), color: "#7c3aed", fill: true, label: "M−" }],
      { invertY: true, xName: "x", xUnit: "ft", yUnit: "kip-ft", yDigits: 1, height: 220,
        marks: [{ x: fx.x, y: fx.Mu, label: `Mu = ${f1(fx.Mu)} k-ft` }] }),
      h("div", { class: "legend" }, h("span", {}, h("i", { style: { background: "#2563eb" } }), "Positive envelope"), h("span", {}, h("i", { style: { background: "#7c3aed" } }), "Negative envelope"), h("span", {}, "Factored (LRFD) · drawn on the tension side"))),
    "Shear": () => h("div", {}, lineChart([
      { x: d.x, y: d.V_max, color: "#0891b2", fill: true, label: "V max" },
      { x: d.x, y: d.V_min, color: "#0d9488", fill: true, label: "V min" }],
      { xName: "x", xUnit: "ft", yUnit: "kip", yDigits: 1, height: 220, marks: [{ x: sh.x, y: sh.Vu, label: `Vu = ${f1(sh.Vu)} k` }] }),
      h("div", { class: "legend" }, h("span", {}, "Factored (LRFD) shear envelope"))),
    "Deflection": () => h("div", {}, lineChart([
      ...(d.TL_max.length ? [{ x: d.xn, y: d.TL_max, color: "#f97316", label: "Total (max)" }, { x: d.xn, y: d.TL_min, color: "#f97316", dash: "4 3", label: "Total (min)" }] : []),
      ...(d.LL_max.length ? [{ x: d.xn, y: d.LL_max, color: "#2563eb", label: "Live (max)" }, { x: d.xn, y: d.LL_min, color: "#2563eb", dash: "4 3", label: "Live (min)" }] : [])],
      { invertY: true, xName: "x", xUnit: "ft", yUnit: "in", yDigits: 3, height: 220 }),
      h("div", { class: "legend" }, h("span", {}, h("i", { style: { background: "#f97316" } }), "Total load (ASD)"), h("span", {}, h("i", { style: { background: "#2563eb" } }), "Live load"), h("span", {}, "downward positive, drawn down"))),
  };
  let cur = "Moment";
  const draw = () => {
    tabs.replaceChildren(...Object.keys(views).map(k => h("button", { class: k === cur ? "on" : "", onclick: () => { cur = k; draw(); } }, k)));
    body.replaceChildren(views[cur]());
  };
  draw();
  return card("Diagrams", h("div", {}, tabs, body));
}

function flexureCard(r) {
  const fx = r.flexure, s = r.section;
  return card("Flexure (AISC 360-22 Chapter F)", h("div", {},
    kv([["Governing combination", fx.combo], ["Location", `x = ${f2(fx.x)} ft, ${fx.flange} flange in compression`],
      ["Unbraced length Lb", fx.continuous ? "continuously braced" : `${f2(fx.Lb)} ft (${f2(fx.x1)}–${f2(fx.x2)} ft)`],
      s.Lp !== undefined ? ["Lp / Lr", `${f2(s.Lp)} / ${f2(s.Lr)} ft`] : null,
      ["Cb", `${f2(fx.Cb)} (${fx.cb_method})`], ["Limit state", `${fx.limit_state} (Eq. ${fx.eq})`],
      ["Mu", `${f1(fx.Mu)} kip-ft`], ["φb Mn", `${f1(fx.phiMn)} kip-ft`], ["DCR", h("b", {}, f2(fx.dcr))]]),
    h("details", { style: { marginTop: "10px" } }, h("summary", { class: "help", style: { cursor: "pointer" } }, `All unbraced segments (${r.flexure_segments.length})`),
      h("table", { class: "data", style: { marginTop: "6px" } }, h("thead", {}, h("tr", {}, ["Flange", "Segment (ft)", "Lb", "Cb", "Mu", "φMn", "DCR"].map(t => h("th", {}, t)))),
        h("tbody", {}, r.flexure_segments.map(sg => h("tr", {}, h("td", {}, sg.flange), h("td", {}, `${f1(sg.x1)}–${f1(sg.x2)}`), h("td", {}, f2(sg.Lb)),
          h("td", {}, sg.Cb ? f2(sg.Cb) : "–"), h("td", {}, sg.Mu !== undefined ? f1(sg.Mu) : "–"), h("td", {}, sg.phiMn ? f1(sg.phiMn) : "–"), h("td", {}, f2(sg.dcr)))))))));
}

function shearDeflCard(r) {
  const sh = r.shear, dl = r.deflection;
  const rows = [];
  for (const [k, lab] of [["LL", "Live"], ["TL", "Total"]]) for (const s of dl[k].spans) rows.push(h("tr", {},
    h("td", {}, `${lab}`), h("td", {}, `${s.span}${s.cantilever ? " (cant.)" : ""}`), h("td", { class: "num" }, f2(s.defl)),
    h("td", { class: "num" }, s.ratio ? `L/${Math.round(s.ratio)}` : "–"), h("td", { class: "num" }, `L/${dl[k].limit}${s.cantilever ? "·2" : ""}`), h("td", { class: "num" }, f2(s.dcr))));
  return card("Shear & deflection", h("div", {},
    kv([["Vu", `${f1(sh.Vu)} kip at x = ${f2(sh.x)} ft`], ["Combination", sh.combo], ["φv Vn", `${f1(sh.phiVn)} kip (φ = ${sh.phi}, Cv = ${f2(sh.Cv)}, Eq. ${sh.eq})`], ["DCR", h("b", {}, f2(sh.dcr))]]),
    h("table", { class: "data", style: { marginTop: "10px" } }, h("thead", {}, h("tr", {}, ["Check", "Span", "Δ (in)", "Ratio", "Limit", "DCR"].map(t => h("th", {}, t)))), h("tbody", {}, rows))));
}

function reactionsCard(r) {
  const types = [...new Set(r.reactions.flatMap(x => Object.keys(x.by_type)))];
  const head = h("tr", {}, h("th", {}, "Support"), ...types.map(t => h("th", { class: "num" }, t)),
    h("th", { class: "num" }, "ASD max"), h("th", { class: "num" }, "ASD min"), h("th", { class: "num" }, "LRFD max"), h("th", { class: "num" }, "LRFD min"));
  const rows = r.reactions.map(x => h("tr", {},
    h("td", {}, `x = ${f2(x.x)} ft (${x.type})`),
    ...types.map(t => h("td", { class: "num" }, f2(x.by_type[t] || 0))),
    h("td", { class: "num" }, h("b", {}, f2(x.asd_max))), h("td", { class: "num" }, f2(x.asd_min)),
    h("td", { class: "num" }, f2(x.lrfd_max)), h("td", { class: "num" }, f2(x.lrfd_min))));
  return card("Support reactions (kip, upward +)", h("div", { class: "scroll-x" }, h("table", { class: "data" }, h("thead", {}, head), h("tbody", {}, rows))));
}

export function printWood(P, b, w) {
  printReport({
    title: b.name, kind: "Wood Beam", project: P.project, level: b.level, ok: w.ok,
    summary: `${w.name} · L = ${f2(b.length)} ft`, code: "NDS 2024 (ASD) / ASCE 7-22",
    foot: "Generated by Steel Designer. ASD per the NDS with ASCE 7-22 Section 2.4 load combinations. The engineer of record is responsible for verifying inputs, assumptions and results.",
    sections: [
      { title: "Loading", node: beamSketch({ ...b, _label: w.name }, null, { width: 760 }) },
      { title: "Loads", node: loadsTable(b) },
      { title: "Design checks (NDS, ASD)", node: checksTable(w.checks) },
      { title: "Member and adjustment factors", node: kv([
        ["Member", `${w.name}, ${fmt(w.b, 3)} × ${fmt(w.d, 3)} in, ${f1(w.plf)} plf`],
        ["Section", `A = ${f1(w.props.A)} in², S = ${f1(w.props.S)} in³, I = ${f1(w.props.I)} in⁴`],
        ["Reference values", `Fb = ${w.props.Fb}, Fv = ${w.props.Fv}, Fc⊥ = ${w.props.Fc_perp} psi, E = ${fmt(w.props.E / 1e6, 2)}×10⁶, Emin = ${fmt(w.props.Emin / 1e6, 3)}×10⁶ psi`],
        ["Bending", w.bending ? `M = ${f1(w.bending.M)} k-ft (${w.bending.combo}); F'b = Fb · ${w.bending.factors} = ${Math.round(w.bending.Fbp)} psi` : "–"],
        ["Shear", `V = ${f1(w.shear.V)} k (${w.shear.combo}); F'v = Fv · ${w.shear.factors} = ${Math.round(w.shear.Fvp)} psi`],
        ["Reactions", w.reactions_lb.map((r, i) => `R${i + 1} = ${fmt(r / 1000, 2)} k (bearing ${f2(w.bearing_req[i])} in req'd)`).join(", ")],
      ]) },
      { title: "Notes", node: notesList(w.notes) },
    ],
  });
}

export async function woodPackageReports(state) {
  const w = await api("/api/wood/check", { model: state.beam, member: state.spec || { name: state.member }, wet: state.wet });
  return collect(() => printWood(state.P, state.beam, w));
}

function webTable(web) {
  return h("table", { class: "data" }, h("thead", {}, h("tr", {}, ["Check", "Ru (kip)", "lb (in)", "φRn (kip)", "DCR", "Eq."].map(t => h("th", {}, t)))),
    h("tbody", {}, web.map(w => h("tr", {}, h("td", {}, w.name), h("td", { class: "num" }, f1(w.Ru)), h("td", { class: "num" }, f2(w.lb)), h("td", { class: "num" }, f1(w.phiRn)), h("td", { class: "num" }, f2(w.dcr)), h("td", { class: "ref" }, w.eq)))));
}

function printBeam(P, b, r) {
  const c = r.checks, fx = r.flexure, sh = r.shear, dl = r.deflection;
  const checks = [
    { name: `Flexure (${fx.limit_state}, ${fx.combo})`, demand: fx.Mu, capacity: fx.phiMn, unit: "kip-ft", dcr: c.flexure.dcr, ok: c.flexure.ok, ref: `Eq. ${fx.eq}` },
    { name: `Shear (${sh.combo})`, demand: sh.Vu, capacity: sh.phiVn, unit: "kip", dcr: c.shear.dcr, ok: c.shear.ok, ref: `Eq. ${sh.eq}` },
    dl.LL.governing ? { name: `Live deflection (${dl.LL.governing.combo})`, demand: Math.abs(dl.LL.governing.defl), capacity: dl.LL.governing.allow, unit: "in", dcr: c.defl_LL.dcr, ok: c.defl_LL.ok, ref: `L/${dl.LL.limit}` } : null,
    dl.TL.governing ? { name: `Total deflection (${dl.TL.governing.combo})`, demand: Math.abs(dl.TL.governing.defl), capacity: dl.TL.governing.allow, unit: "in", dcr: c.defl_TL.dcr, ok: c.defl_TL.ok, ref: `L/${dl.TL.limit}` } : null,
    ...(r.web || []).map(w => ({ name: w.name, demand: w.Ru, capacity: w.phiRn, unit: "kip", dcr: w.dcr, ok: w.dcr <= 1, ref: `Eq. ${w.eq}` })),
  ].filter(Boolean);
  const d = r.diagrams;
  printReport({
    title: b.name, kind: "Steel Beam", project: P.project, level: b.level, ok: r.ok,
    summary: `${r.section.name} · ${r.section.grade} · L = ${f2(b.length)} ft`,
    sections: [
      { title: "Loading", node: beamSketch(b, r, { width: 760 }) },
      { title: "Loads", node: loadsTable(b) },
      { title: "Design checks (AISC 360-22 LRFD, ASCE 7-22)", node: checksTable(checks) },
      { title: "Moment and shear envelopes (factored)", node: h("div", {},
        lineChart([{ x: d.x, y: d.M_max.map(v => Math.max(v, 0)), color: "#2563eb", fill: true }, { x: d.x, y: d.M_min.map(v => Math.min(v, 0)), color: "#7c3aed", fill: true }], { invertY: true, height: 150, marks: [{ x: fx.x, y: fx.Mu, label: `Mu = ${f1(fx.Mu)} k-ft` }] }),
        lineChart([{ x: d.x, y: d.V_max, color: "#0891b2", fill: true }, { x: d.x, y: d.V_min, color: "#0d9488", fill: true }], { height: 130, marks: [{ x: sh.x, y: sh.Vu, label: `Vu = ${f1(sh.Vu)} k` }] })) },
      { title: "Flexure details", node: kv([["Lb", fx.continuous ? "continuously braced" : `${f2(fx.Lb)} ft`], ["Cb", `${f2(fx.Cb)} (${fx.cb_method})`], ["Lp / Lr", r.section.Lp !== undefined ? `${f2(r.section.Lp)} / ${f2(r.section.Lr)} ft` : "n/a"], ["Limit state", `${fx.limit_state}, Eq. ${fx.eq}`]]) },
      { title: "Reactions (kip)", node: reactionsCard(r).querySelector("table").cloneNode(true) },
      { title: "Notes", node: notesList([`Bracing: top flange ${b.bracing.top.mode}, bottom flange ${b.bracing.bottom.mode}.`, ...r.notes]) },
    ],
  });
}

function loadsTable(b) {
  const rows = (b.dist || []).map(d => h("tr", {}, h("td", {}, d.type), h("td", {}, "Distributed"),
    h("td", {}, d.unit === "psf" ? `${d.w1}${d.w2 !== "" && d.w2 !== undefined ? "→" + d.w2 : ""} psf × ${d.trib} ft` : `${d.w1}${d.w2 !== "" && d.w2 !== undefined ? "→" + d.w2 : ""} klf`),
    h("td", {}, `${d.x1}–${d.x2} ft`), h("td", {}, d.desc || ""))).concat((b.points || []).map(p => h("tr", {}, h("td", {}, p.type), h("td", {}, "Point"),
    h("td", {}, `${p.P || 0} kip${p.M ? `, ${p.M} kip-ft` : ""}`), h("td", {}, `x = ${p.x} ft`), h("td", {}, p.desc || ""))));
  if (b.self_weight) rows.push(h("tr", {}, h("td", {}, "D"), h("td", {}, "Self weight"), h("td", {}, "from section"), h("td", {}, "full length"), h("td", {}, "")));
  return h("table", {}, h("thead", {}, h("tr", {}, ["Type", "Kind", "Magnitude", "Location", "Description"].map(t => h("th", {}, t)))), h("tbody", {}, rows));
}
