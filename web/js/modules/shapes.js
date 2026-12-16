// AISC shapes database browser.
import { h, api, cached, fmt, store } from "../core.js";
import { card } from "../form.js";
import { propsTable } from "../charts.js";

const FAMS = [["W", "W"], ["HSS", "HSS rect"], ["HSSR", "HSS round"], ["PIPE", "Pipe"], ["C", "C"], ["MC", "MC"], ["WT", "WT"], ["L", "L"], ["2L", "2L"], ["HP", "HP"], ["S", "S"], ["M", "M"], ["MT", "MT"], ["ST", "ST"]];
const COLS = {
  default: ["W", "A", "d", "bf", "tw", "tf", "Ix", "Zx", "Sx", "rx", "Iy", "ry", "J"],
  HSS: ["W", "A", "Ht", "B", "tdes", "Ix", "Zx", "Sx", "rx", "Iy", "Zy", "ry", "J"],
  HSSR: ["W", "A", "OD", "tdes", "Ix", "Zx", "Sx", "rx", "J"],
  PIPE: ["W", "A", "OD", "tdes", "Ix", "Zx", "Sx", "rx", "J"],
  L: ["W", "A", "d", "b", "t", "Ix", "Sx", "rx", "Iy", "ry", "J"],
  "2L": ["W", "A", "d", "b", "t", "Ix", "Sx", "rx", "Iy", "ry"],
};

export default {
  id: "shapes", title: "Shapes", icon: "shapes", group: "Reference",
  sub: "AISC Shapes Database v16.0 — 2,299 shapes",
  mount(root) {
    let fam = store.get("shapes-fam", "W"), q = "", sortKey = null, desc = false, list = [], picked = null;
    const wrap = h("div", { class: "full" });
    root.append(wrap);
    const famBar = h("div", { class: "seg" });
    const search = h("input", { placeholder: "Filter, e.g. W14 or x26 or HSS6x6", oninput: e => { q = e.target.value.trim().toUpperCase(); draw(); } });
    const tableWrap = h("div", { class: "scroll-x", style: { maxHeight: "calc(100vh - 230px)", overflowY: "auto" } });
    const side = h("div");
    wrap.append(h("div", { class: "shape-search" }, famBar, search), h("div", { style: { display: "grid", gridTemplateColumns: "1fr 320px", gap: "14px" } }, card("Shapes", tableWrap), side));
    const drawFam = () => famBar.replaceChildren(...FAMS.map(([v, l]) => h("button", { class: v === fam ? "on" : "", onclick: () => { fam = v; store.set("shapes-fam", v); sortKey = null; load(); drawFam(); } }, l)));
    async function load() { list = await cached("/api/shapes?family=" + fam); draw(); }
    function draw() {
      const cols = COLS[fam] || COLS.default;
      let rows = list.filter(s => !q || s.shape.toUpperCase().replace(/\s/g, "").includes(q.replace(/\s/g, "")));
      if (sortKey) rows = [...rows].sort((a, b) => ((a[sortKey] ?? 0) - (b[sortKey] ?? 0)) * (desc ? -1 : 1));
      tableWrap.replaceChildren(h("table", { class: "data" },
        h("thead", {}, h("tr", {}, h("th", {}, "Shape"), cols.map(c => h("th", { class: "num", style: { cursor: "pointer" }, onclick: () => { if (sortKey === c) desc = !desc; else { sortKey = c; desc = false; } draw(); } }, c + (sortKey === c ? (desc ? " ↓" : " ↑") : ""))))),
        h("tbody", {}, rows.slice(0, 600).map(s => h("tr", { class: "click" + (picked === s.shape ? " hl" : ""), onclick: () => pick(s.shape) }, h("td", {}, h("b", {}, s.shape)), cols.map(c => h("td", { class: "num" }, s[c] === undefined ? "–" : fmt(s[c], Math.abs(s[c]) >= 100 ? 0 : Math.abs(s[c]) >= 10 ? 1 : 3))))))));
    }
    async function pick(name) {
      picked = name; draw();
      const s = await api("/api/shapes/" + encodeURIComponent(name));
      side.replaceChildren(card(s.shape, propsTable(s)), h("div", { class: "help" }, "Source: AISC Shapes Database v16.0."));
    }
    drawFam(); load();
  },
};
