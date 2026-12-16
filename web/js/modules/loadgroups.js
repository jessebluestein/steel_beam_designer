// Load build-ups by load type and line loads on members from tributary widths.
import { h, api, f1, f2, f3, fmt } from "../core.js";
import { fields, card, rowTable } from "../form.js";
import { banner, notesList } from "../charts.js";
import { simpleModule } from "../simple.js";
import { printReport } from "../report.js";

let LIB = null;
const libReady = api("/api/loads/groups/library").then(m => { LIB = m; }).catch(() => {});

function table(heads, rows) {
  return h("div", { class: "scroll-x" }, h("table", { class: "data" },
    h("thead", {}, h("tr", {}, heads.map((t, i) => h("th", { class: i ? "num" : "" }, t)))),
    h("tbody", {}, rows.map(r => h("tr", {}, r.map((c, i) => h("td", { class: i ? "num" : "" }, c)))))));
}
const tot = t => Object.entries(t).map(([k, v]) => `${k} ${f1(v)}`).join(" · ") || "–";
const groupTable = g => table(["Item", "Type", "psf", "×", "On plan (psf)"],
  g.items.map(i => [i.name, i.type, f1(i.psf), fmt(i.mult, 2), f1(i.total)]).concat([[h("b", {}, "Total"), "", "", "", h("b", {}, tot(g.totals))]]));
const memberTable = r => table(["Member", "Load group", "Tributary width (ft)", "Line load by type (klf)", "Sum (klf)", "Length (ft)", "Total by type (kip)"],
  r.members.map(m => [m.name, m.group, f2(m.width), Object.entries(m.klf).map(([k, v]) => `${k} ${f3(v)}`).join(" · "), h("b", {}, f3(m.total_klf)), m.length ? f1(m.length) : "–",
    m.kips ? Object.entries(m.kips).map(([k, v]) => `${k} ${f1(v)}`).join(" · ") : "–"]));

function picker(g, ctx) {
  if (!LIB) return null;
  const sel = h("select", { style: { maxWidth: "100%" } }, h("option", { value: "" }, "Add from library…"),
    LIB.dead.map(c => h("optgroup", { label: `Dead: ${c.category}` }, c.items.map(i => h("option", { value: JSON.stringify({ name: i.name, type: "D", psf: i.psf, mult: 1 }) }, `${i.name} · ${i.psf} psf`)))),
    LIB.live.map(c => h("optgroup", { label: c.category }, c.items.map(i => h("option", { value: JSON.stringify({ name: i.name, type: i.type, psf: i.psf, mult: 1 }) }, `${i.name} · ${i.type} ${i.psf} psf`)))));
  sel.onchange = () => { if (!sel.value) return; g.items.push(JSON.parse(sel.value)); ctx.changed(true); };
  return h("div", { style: { marginTop: "8px" } }, sel);
}

export const loadGroups = simpleModule({
  id: "loadgroups", title: "Load build-up", icon: "layers", group: "Loads", endpoint: "/api/loads/groups",
  sub: "Dead and live load build-ups by assembly with a library of common weights and code minimum live loads; line loads on members from tributary widths",
  defaults: () => ({ name: "Project loads", groups: [
    { name: "Roof", slope: 4, items: [{ name: "Asphalt shingles", type: "D", psf: 2, mult: 1 }, { name: "1/2 in plywood", type: "D", psf: 1.5, mult: 1 }, { name: "Wood trusses at 24 in", type: "D", psf: 3, mult: 1 },
      { name: "Batt insulation", type: "D", psf: 1, mult: 1 }, { name: "5/8 in gypsum board", type: "D", psf: 2.8, mult: 1 }, { name: "Mechanical, electrical, plumbing", type: "D", psf: 3, mult: 1 }, { name: "Ordinary roof", type: "Lr", psf: 20, mult: 1 }] },
    { name: "Floor", slope: 0, items: [{ name: "Hardwood flooring, 3/4 in", type: "D", psf: 4, mult: 1 }, { name: "3/4 in plywood", type: "D", psf: 2.3, mult: 1 }, { name: "2x12 at 16 in", type: "D", psf: 2.9, mult: 1 },
      { name: "5/8 in gypsum board", type: "D", psf: 2.8, mult: 1 }, { name: "Mechanical, electrical, plumbing", type: "D", psf: 3, mult: 1 }, { name: "Residential: all areas except stairs", type: "L", psf: 40, mult: 1 }] }],
    members: [{ name: "Roof beam RB-1", group: "Roof", width: 12, length: 16 }, { name: "Floor beam FB-1", group: "Floor", width: 14, length: 18 }] }),
  inputs(s, ctx) {
    const on = () => ctx.changed(false), redraw = () => ctx.changed(true);
    if (!LIB) libReady.then(() => ctx.changed(true));
    const names = s.groups.map(g => g.name);
    return [
      card("Project", fields(s, [{ key: "name", label: "Mark", type: "text", cls: "full" }], on)),
      ...s.groups.map((g, gi) => card(`Group: ${g.name || gi + 1}`, [fields(g, [{ key: "name", label: "Name", type: "text" }, { key: "slope", label: "Roof slope (rise per 12)", type: "num" }], redraw),
        rowTable(g.items, [{ key: "name", label: "Item", type: "text" }, { key: "type", label: "Type", type: "type" }, { key: "psf", label: "psf", type: "num", width: "64px" }, { key: "mult", label: "×", type: "num", width: "52px" }], on,
          { addLabel: "Item", newRow: () => ({ name: "", type: "D", psf: 1, mult: 1 }) }), picker(g, ctx),
        h("button", { class: "btn sm ghost", style: { marginTop: "8px" }, onclick: () => { if (s.groups.length > 1) { s.groups.splice(gi, 1); ctx.changed(true); } } }, "Remove group")])),
      h("button", { class: "btn sm", onclick: () => { s.groups.push({ name: `Group ${s.groups.length + 1}`, slope: 0, items: [] }); ctx.changed(true); } }, "+ Load group"),
      card("Members", rowTable(s.members, [{ key: "name", label: "Member", type: "text" }, { key: "group", label: "Load group", type: "select", options: names },
        { key: "width", label: "Trib. width (ft)", type: "num" }, { key: "length", label: "Length (ft)", type: "num" }], on,
      { addLabel: "Member", newRow: () => ({ name: "", group: names[0], width: 8, length: 0 }) }), { hint: "line load = group load × tributary width" }),
    ];
  },
  results(r, s) {
    return [
      banner(true, `${s.name}: ${r.groups.length} load group${r.groups.length > 1 ? "s" : ""}`, r.groups.map(g => `${g.name}: ${tot(g.totals)} psf`).join("  |  "), 0, "groups", { badge: "Loads", value: String(r.groups.length) }),
      ...r.groups.map(g => card(`${g.name}${g.slope ? ` · slope ${g.slope}:12 (dead × ${f3(g.slope_factor)})` : ""}`, groupTable(g))),
      r.members.length ? card("Line loads on members", memberTable(r)) : null, card("Notes", notesList(r.notes)),
    ];
  },
  print(r, s) {
    printReport({ title: s.name, kind: "Load Build-up", ok: true, code: "ASCE 7-22 Chapters 3, 4", summary: r.groups.map(g => `${g.name}: ${tot(g.totals)} psf`).join(" | "),
      foot: "Generated by Steel Designer. The engineer of record is responsible for verifying inputs, assumptions and results.",
      sections: [...r.groups.map(g => ({ title: g.name, node: groupTable(g) })), ...(r.members.length ? [{ title: "Line loads on members", node: memberTable(r) }] : []), { title: "Notes", node: notesList(r.notes) }] });
  },
});
