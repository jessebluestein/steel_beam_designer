// Declarative form fields bound to a state object.
import { h, icon, cached } from "./core.js";

export const LOAD_TYPES = ["D", "L", "Lr", "S", "R", "W", "E"];
export const LOAD_NAMES = { D: "Dead", L: "Live", Lr: "Roof live", S: "Snow", R: "Rain", W: "Wind", E: "Seismic (QE)" };

function getp(o, path) { return path.split(".").reduce((a, k) => (a == null ? a : a[k]), o); }
function setp(o, path, v) {
  const ks = path.split("."); let a = o;
  for (const k of ks.slice(0, -1)) { if (a[k] == null || typeof a[k] !== "object") a[k] = {}; a = a[k]; }
  a[ks[ks.length - 1]] = v;
}

/** One field. spec: {key, label, type, unit, options, help, cls, step, min, placeholder, show} */
export function field(state, spec, onChange) {
  const val = getp(state, spec.key);
  const id = "f_" + spec.key.replace(/\W/g, "_") + "_" + Math.random().toString(36).slice(2, 6);
  const change = v => { setp(state, spec.key, v); onChange && onChange(spec.key, v); };
  let control;
  if (spec.type === "check") {
    return h("div", { class: "field " + (spec.cls || "") },
      h("label", { class: "check" }, h("input", { type: "checkbox", checked: !!val, onchange: e => change(e.target.checked) }), spec.label));
  }
  if (spec.type === "select") {
    const opts = typeof spec.options === "function" ? spec.options(state) : spec.options;
    control = h("select", { id, onchange: e => change(spec.numeric ? Number(e.target.value) : e.target.value) },
      opts.map(o => {
        const [v, l] = Array.isArray(o) ? o : [o, o];
        return h("option", { value: v, selected: String(v) === String(val ?? "") }, l);
      }));
  } else if (spec.type === "seg") {
    control = h("div", { class: "seg" }, spec.options.map(o => {
      const [v, l] = Array.isArray(o) ? o : [o, o];
      return h("button", { type: "button", class: String(v) === String(val) ? "on" : "", onclick: e => {
        e.currentTarget.parentNode.querySelectorAll("button").forEach(b => b.classList.remove("on"));
        e.currentTarget.classList.add("on"); change(v);
      } }, l);
    }));
  } else if (spec.type === "shape") {
    const listId = id + "_list";
    const dl = h("datalist", { id: listId });
    const fam = typeof spec.families === "function" ? spec.families(state) : spec.families;
    cached("/api/shapes?family=" + encodeURIComponent(fam.join(","))).then(list => {
      dl.replaceChildren(...list.map(s => h("option", { value: s.shape })));
    }).catch(() => {});
    control = h("input", { id, list: listId, value: val ?? "", spellcheck: "false", autocomplete: "off",
      onchange: e => change(e.target.value.trim()) });
    return h("div", { class: "field " + (spec.cls || "") }, h("label", { for: id }, spec.label), h("div", { class: "inp" }, control, dl));
  } else {
    const isNum = spec.type !== "text";
    control = h("input", {
      id, type: "text", inputmode: isNum ? "decimal" : "text", value: val ?? "", placeholder: spec.placeholder || "",
      class: spec.unit ? "has-unit" : "",
      onchange: e => {
        const raw = e.target.value.trim();
        if (!isNum || raw === "") return change(raw);
        const n = Number(raw);
        change(Number.isFinite(n) ? n : raw);
      },
    });
  }
  return h("div", { class: "field " + (spec.cls || ""), title: spec.help || "" },
    h("label", { for: id }, spec.label, spec.unit && spec.type !== "select" ? null : null),
    h("div", { class: "inp" }, control, spec.unit && spec.type !== "select" && spec.type !== "seg" ? h("span", { class: "unit" }, spec.unit) : null),
    spec.help && spec.showHelp ? h("div", { class: "help" }, spec.help) : null);
}

export function fields(state, specs, onChange, cols = 2) {
  return h("div", { class: "grid" + (cols === 3 ? " g3" : cols === 4 ? " g4" : "") },
    specs.filter(s => !s.show || s.show(state)).map(s => field(state, s, onChange)));
}

export function card(title, body, { hint, right, collapsible, collapsed, key } = {}) {
  const c = h("div", { class: "card" + (collapsible ? " collapsible" : "") + (collapsed ? " collapsed" : "") });
  const head = h("div", { class: "card-h" },
    collapsible ? icon("chev", "chev") : null, h("span", {}, title), hint ? h("span", { class: "hint" }, hint) : null,
    right ? h("div", { class: "right", onclick: e => e.stopPropagation() }, right) : null);
  if (collapsible) head.addEventListener("click", () => c.classList.toggle("collapsed"));
  c.append(head, h("div", { class: "card-b" }, body));
  return c;
}

/** Editable rows table. cols: [{key, label, type:'num'|'text'|'type'|'select', options, width}] */
export function rowTable(rows, cols, onChange, { addLabel = "Add", newRow, empty } = {}) {
  const wrap = h("div");
  const draw = () => {
    const tb = h("tbody");
    rows.forEach((r, i) => {
      const tds = cols.map(c => {
        let ctl;
        if (c.type === "type" || c.type === "select") {
          const opts = c.type === "type" ? LOAD_TYPES : c.options;
          ctl = h("select", { class: c.type === "type" ? "type-sel" : "", onchange: e => { r[c.key] = e.target.value; onChange(); if (c.redraw) draw(); } },
            opts.map(o => { const [v, l] = Array.isArray(o) ? o : [o, o]; return h("option", { value: v, selected: String(r[c.key]) === String(v) }, l); }));
          if (c.type === "type") ctl.style.color = `var(--${r[c.key]})`;
        } else {
          ctl = h("input", { value: r[c.key] ?? "", class: c.key === "desc" ? "desc" : "", inputmode: c.type === "num" ? "decimal" : "text",
            placeholder: c.placeholder || "",
            onchange: e => { const raw = e.target.value.trim(); r[c.key] = c.type === "num" && raw !== "" && Number.isFinite(Number(raw)) ? Number(raw) : raw; onChange(); } });
        }
        return h("td", { style: c.width ? { width: c.width } : {} }, ctl);
      });
      tb.append(h("tr", {}, tds, h("td", { style: { width: "26px" } },
        h("button", { class: "icon-btn", title: "Remove", onclick: () => { rows.splice(i, 1); draw(); onChange(); } }, icon("trash")))));
    });
    const table = h("table", { class: "rows" }, h("thead", {}, h("tr", {}, cols.map(c => h("th", {}, c.label)), h("th"))), tb);
    wrap.replaceChildren(
      rows.length ? table : h("div", { class: "empty-row" }, empty || "None"),
      h("button", { class: "btn sm add-row", onclick: () => { rows.push(newRow ? newRow(rows) : {}); draw(); onChange(); } }, icon("plus"), addLabel));
  };
  draw();
  return wrap;
}
