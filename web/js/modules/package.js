// Calc package: cover sheet, index and every saved calc, printed as one document.
import { h, icon, toast, download, pickFile, today } from "../core.js";
import { fields, card } from "../form.js";
import { getPackage, savePackage } from "../package.js";
import { buildReport, printMany } from "../report.js";
import { store } from "../core.js";

import { woodPackageReports } from "./beam.js";

let REGISTRY = [];
export function setRegistry(mods) { REGISTRY = mods; }
const EXTRA = [{ id: "wood", title: "Wood beam", icon: "beam", packageReports: woodPackageReports }];
const findMod = id => REGISTRY.find(m => m.id === id) || EXTRA.find(m => m.id === id);

function cover(p, rows) {
  const pr = p.project;
  const ok = rows.every(r => r.ok);
  return h("div", { class: "rpt cover" },
    h("div", { class: "cv-top" },
      h("div", { class: "cv-firm" }, pr.firm || ""),
      h("h1", {}, "Structural Steel Calculations"),
      h("div", { class: "cv-proj" }, pr.project || "Project"),
      pr.address ? h("div", { class: "cv-line" }, pr.address) : null,
      h("div", { class: "cv-line" }, [pr.number ? `Job ${pr.number}` : null, pr.client ? `for ${pr.client}` : null].filter(Boolean).join(" · ")),
      h("div", { class: "cv-line" }, `${pr.engineer ? "Prepared by " + pr.engineer + " · " : ""}${pr.date || today()}`)),
    h("div", { class: "cv-basis" }, "Design basis: AISC 360-22 (LRFD), AISC Steel Construction Manual 16th Ed., ASCE 7-22 load combinations; AWC NDS (ASD) for wood members; design guides as noted on each sheet."),
    h("h2", {}, "Index"),
    h("table", { class: "data cv-index" },
      h("thead", {}, h("tr", {}, ["#", "Calculation", "Result"].map(t => h("th", {}, t)))),
      h("tbody", {}, rows.map((r, i) => h("tr", {}, h("td", {}, String(i + 1)), h("td", {}, r.title),
        h("td", { class: r.ok ? "c-ok" : "c-bad" }, r.ok ? "OK" : "NG"))))),
    h("div", { class: "cv-sum " + (ok ? "ok" : "bad") }, ok ? `All ${rows.length} calculations pass.` : `${rows.filter(r => !r.ok).length} of ${rows.length} calculations do not pass. See sheets marked NOT ADEQUATE.`));
}

export default {
  id: "package", title: "Calc package", icon: "book", group: "Project",
  sub: "Gather calcs from any module with the Package button, then print them as one set with a cover and index",
  mount(root, head) {
    let P = getPackage();
    const save = () => savePackage(P);
    head.append(
      h("button", { class: "btn sm", onclick: async () => { const t = await pickFile(); if (!t) return; try { const d = JSON.parse(t); if (!Array.isArray(d.items)) throw 0; P = d; save(); draw(); toast(`Opened ${P.items.length} calcs`); } catch { toast("Not a calc package file."); } } }, icon("open"), "Open"),
      h("button", { class: "btn sm", onclick: () => download(`${P.project.project || "Project"} - Calc package.json`, JSON.stringify(P, null, 1)) }, icon("save"), "Save"),
      h("button", { class: "btn sm primary", onclick: () => printAll() }, icon("print"), "Print package"));
    const wrap = h("div", { class: "pkg" });
    root.append(wrap);

    async function printAll() {
      if (!P.items.length) return toast("The package is empty. Use the Package button in any module to add calcs.");
      toast(`Running ${P.items.length} calcs…`);
      const rows = [], nodes = [];
      for (const it of P.items) {
        const mod = findMod(it.module);
        try {
          const reps = await mod.packageReports(it.state);
          for (const rep of reps) {
            rows.push({ title: reps.length > 1 ? `${it.title} (${rep.title})` : it.title, ok: rep.ok });
            nodes.push(buildReport({ ...rep, project: { ...(rep.project || {}), ...nonEmpty(P.project) }, seq: rows.length }));
          }
        } catch (e) {
          rows.push({ title: it.title + " (error: " + e.message + ")", ok: false });
        }
      }
      printMany([cover(P, rows), ...nodes]);
    }

    function move(i, d) { const j = i + d; if (j < 0 || j >= P.items.length) return; [P.items[i], P.items[j]] = [P.items[j], P.items[i]]; save(); draw(); }
    function open(it) {
      if (it.module === "beam" || it.module === "wood") {
        const proj = store.get("beam-project");
        if (proj && !confirm("Open this beam in the Beam module? It is added to the current beam project.")) return;
        const P2 = proj || { project: it.state.P.project, beams: [], active: 0 };
        P2.beams.push(it.state.beam); P2.active = P2.beams.length - 1;
        store.set("beam-project", P2);
      } else {
        store.set("mod:" + it.module, it.state);
      }
      location.hash = "#" + (it.module === "wood" ? "beam" : it.module);
    }

    function draw() {
      const list = P.items.length ? h("div", { class: "pkg-list" }, P.items.map((it, i) => {
        const mod = findMod(it.module);
        return h("div", { class: "pkg-item" },
          h("span", { class: "n" }, String(i + 1)),
          mod ? icon(mod.icon) : null,
          h("input", { class: "t", value: it.title, onchange: e => { it.title = e.target.value; save(); } }),
          h("span", { class: "m" }, mod ? mod.title : it.module),
          h("div", { class: "acts" },
            h("button", { class: "btn sm ghost", title: "Move up", onclick: () => move(i, -1) }, "↑"),
            h("button", { class: "btn sm ghost", title: "Move down", onclick: () => move(i, 1) }, "↓"),
            h("button", { class: "btn sm ghost", title: "Open in its module", onclick: () => open(it) }, "Open"),
            h("button", { class: "btn sm ghost", title: "Remove", onclick: () => { P.items.splice(i, 1); save(); draw(); } }, icon("trash"))));
      })) : h("div", { class: "empty" },
        h("p", {}, "No calcs yet."),
        h("p", { class: "help" }, "Open any module, set it up, and press ", h("b", {}, "Package"), " in the header. Each press saves a snapshot of the inputs; the package re-runs every calc when you print, so the sheets always match the current engine."));
      wrap.replaceChildren(h("div", { class: "workspace" },
        h("div", { class: "inputs" }, card("Project (printed on every sheet)", fields(P.project, [
          { key: "project", label: "Project", type: "text" }, { key: "number", label: "Job number", type: "text" },
          { key: "address", label: "Address", type: "text" }, { key: "client", label: "Client", type: "text" },
          { key: "firm", label: "Firm", type: "text" }, { key: "engineer", label: "Engineer", type: "text" },
          { key: "date", label: "Date", type: "text", placeholder: today() },
        ], () => save()))),
        h("div", { class: "results" }, card(`Calcs in this package (${P.items.length})`, list,
          { right: P.items.length ? [h("button", { class: "btn sm ghost", onclick: () => { if (confirm("Remove every calc from the package?")) { P.items = []; save(); draw(); } } }, "Clear")] : [] }))));
    }
    draw();
  },
};

function nonEmpty(o) { return Object.fromEntries(Object.entries(o || {}).filter(([, v]) => v !== "" && v != null)); }
