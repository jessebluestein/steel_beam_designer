// App shell: sidebar navigation and module routing.
import { h, icon, store } from "./core.js";
import beam from "./modules/beam.js";
import column from "./modules/column.js";
import composite from "./modules/composite.js";
import vibration from "./modules/vibration.js";
import lintel from "./modules/lintel.js";
import tension from "./modules/tension.js";
import shearTab from "./modules/sheartab.js";
import doubleAngle from "./modules/doubleangle.js";
import momentBfp from "./modules/momentbfp.js";
import { momentFrame, bracedFrame } from "./modules/frames.js";
import boltGroup from "./modules/boltgroup.js";
import weldGroup from "./modules/weldgroup.js";
import basePlate from "./modules/baseplate.js";
import bearingPlate from "./modules/bearingplate.js";
import shapesBrowser from "./modules/shapes.js";
import { seismic, wind } from "./modules/loads.js";
import { diaphragm, wallAnchorage, componentFp, liveReduction } from "./modules/loads2.js";
import { spreadFooting, wallFooting } from "./modules/footing.js";
import poleFooting from "./modules/polefooting.js";
import woodColumn from "./modules/woodcolumn.js";
import woodShearWall from "./modules/woodshearwall.js";
import { pileGroup, slabOnGrade, elasticBeam } from "./modules/foundtools.js";
import { steelTorsion } from "./modules/torsion.js";
import retainingWall from "./modules/retainingwall.js";
import { slenderWall } from "./modules/slenderwall.js";
import { masonryWall } from "./modules/masonrywall.js";
import { concreteShearWall } from "./modules/concreteshearwall.js";
import { masonryShearWall } from "./modules/masonryshearwall.js";
import { loadGroups } from "./modules/loadgroups.js";
import { concreteColumn } from "./modules/concretecolumn.js";
import { rebarDev } from "./modules/rebardev.js";
import { snow } from "./modules/snow.js";
import { windcc } from "./modules/windcc.js";
import { frameGen } from "./modules/framegen.js";
import { flitchBeam } from "./modules/flitch.js";
import { woodLedger } from "./modules/woodledger.js";
import { masonryBeam } from "./modules/masonrybeam.js";
import { generalBeam } from "./modules/genbeam.js";
import { sectionProps } from "./modules/sectionprops.js";
import { concreteBeam } from "./modules/concretebeam.js";
import calcPackage, { setRegistry } from "./modules/package.js";

const MODULES = [loadGroups, seismic, wind, windcc, snow, diaphragm, wallAnchorage, componentFp, liveReduction, beam, composite, vibration, lintel, steelTorsion, column, tension, momentFrame, bracedFrame, concreteBeam, concreteColumn, rebarDev, slenderWall, masonryWall, masonryBeam, concreteShearWall, masonryShearWall, woodColumn, woodShearWall, flitchBeam, woodLedger, shearTab, doubleAngle, momentBfp, boltGroup, weldGroup, basePlate, bearingPlate, spreadFooting, wallFooting, poleFooting, pileGroup, slabOnGrade, elasticBeam, retainingWall, generalBeam, frameGen, sectionProps, shapesBrowser, calcPackage];
setRegistry(MODULES);

const theme = store.get("theme", "light");
document.documentElement.dataset.theme = theme;

function build() {
  const side = h("nav", { class: "sidebar" });
  const ORDER = ["Loads", "Members", "Frames", "Connections", "Concrete", "Walls", "Wood", "Foundations", "Earth retention", "Analysis"];
  const groups = {};
  for (const m of MODULES) (groups[m.group] = groups[m.group] || []).push(m);
  const names = Object.keys(groups).sort((a, b) => (ORDER.indexOf(a) + 1 || 99) - (ORDER.indexOf(b) + 1 || 99));
  const find = h("input", { class: "nav-find", type: "search", placeholder: "Find a calculation…", "aria-label": "Find a calculation", oninput: () => {
    const q = find.value.trim().toLowerCase();
    side.querySelectorAll(".nav-group").forEach(g => {
      let any = false;
      g.querySelectorAll(".nav-item").forEach(a => { const hit = !q || a.dataset.find.includes(q); a.style.display = hit ? "" : "none"; any = any || hit; });
      g.style.display = any ? "" : "none";
    });
  } });
  side.append(find);
  for (const g of names) {
    side.append(h("div", { class: "nav-group" }, h("div", { class: "nav-label" }, g),
      groups[g].map(m => h("a", { class: "nav-item", href: "#" + m.id, "data-id": m.id, "data-find": `${m.title} ${g} ${m.sub || ""}`.toLowerCase() }, icon(m.icon), h("span", {}, m.title)))));
  }
  const main = h("main", { class: "main" });
  const top = h("header", { class: "topbar" },
    h("a", { class: "logo", href: "/" }, h("img", { src: "/img/logo.svg", class: "logo-mark", alt: "" }), "Steel Designer", h("small", {}, "AISC 360-22")),
    h("span", { class: "spacer" }),
    h("span", { class: "code-chip" }, "LRFD · ASCE 7-22"),
    h("button", { class: "tb-btn", title: "Toggle dark mode", onclick: () => {
      const t = document.documentElement.dataset.theme === "dark" ? "light" : "dark";
      document.documentElement.dataset.theme = t; store.set("theme", t);
    } }, icon("moon")),
    h("a", { class: "tb-btn", href: "/docs", target: "_blank" }, icon("book"), "API"));
  const shell = h("div", { class: "shell" }, top, side, main);
  document.body.prepend(shell);

  function route() {
    const id = (location.hash || "#beam").slice(1);
    const m = MODULES.find(x => x.id === id) || MODULES.find(x => x.id === "beam") || MODULES[0];
    side.querySelectorAll(".nav-item").forEach(a => a.classList.toggle("active", a.dataset.id === m.id));
    const actions = h("div", { class: "actions" });
    const head = h("div", { class: "page-head" }, h("div", {}, h("h1", {}, m.title), h("div", { class: "sub" }, m.sub || "")), actions);
    const body = h("div", { style: { flex: 1, overflow: "hidden", display: "flex", flexDirection: "column" } });
    main.replaceChildren(head, body);
    document.title = `${m.title} · Steel Designer`;
    try { m.mount(body, actions); } catch (e) { body.append(h("div", { class: "err", style: { margin: "20px" } }, String(e))); console.error(e); }
  }
  window.addEventListener("hashchange", route);
  route();
}

build();
