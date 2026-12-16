// Factory for single-calculation modules (inputs left, results right, auto-run).
import { h, api, store, debounce, icon, clone, toast, download, pickFile } from "./core.js";

export function simpleModule(def) {
  return {
    ...def,
    mount(root, head) {
      const key = "mod:" + def.id;
      const state = { ...clone(def.defaults()), ...(store.get(key) || {}) };
      let res = null, err = null, extra = null;
      const inputsEl = h("div", { class: "inputs" });
      const resultsEl = h("div", { class: "results" });
      root.append(h("div", { class: "workspace" }, inputsEl, resultsEl));
      const ctx = {
        state,
        changed(redraw) { store.set(key, state); if (redraw) drawInputs(); runSoon(); },
        setExtra(x) { extra = x; drawResults(); },
        rerun() { run(); },
        get res() { return res; },
      };
      head.append(
        h("button", { class: "btn sm ghost", title: "Reset to example", onclick: () => { if (!confirm("Reset inputs to the example?")) return; Object.keys(state).forEach(k => delete state[k]); Object.assign(state, clone(def.defaults())); extra = null; ctx.changed(true); } }, "Reset"),
        h("button", { class: "btn sm", onclick: async () => { const t = await pickFile(); if (!t) return; try { const d = JSON.parse(t); Object.keys(state).forEach(k => delete state[k]); Object.assign(state, d); ctx.changed(true); } catch { toast("Could not read that file."); } } }, icon("open"), "Open"),
        h("button", { class: "btn sm", onclick: () => download(`${def.title} - ${state.name || "calc"}.json`, JSON.stringify(state, null, 1)) }, icon("save"), "Save"),
        def.print ? h("button", { class: "btn sm primary", onclick: () => res && def.print(res, state) }, icon("print"), "Print calc") : null);
      const runSoon = debounce(run, 280);
      async function run() {
        resultsEl.classList.add("busy");
        try { res = await api(def.endpoint, def.payload ? def.payload(state) : state); err = null; }
        catch (e) { err = e.message; }
        resultsEl.classList.remove("busy");
        drawResults();
      }
      function drawInputs() { inputsEl.replaceChildren(...[def.inputs(state, ctx)].flat().filter(Boolean)); }
      function drawResults() {
        const nodes = [];
        if (err) nodes.push(h("div", { class: "err" }, err));
        if (extra) nodes.push(extra);
        if (res && !err) nodes.push(...[def.results(res, state, ctx)].flat().filter(Boolean));
        else if (def.preview) nodes.push(...[def.preview(state)].flat().filter(Boolean));
        resultsEl.replaceChildren(...nodes);
      }
      drawInputs(); run();
    },
  };
}
