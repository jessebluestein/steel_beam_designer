// Calc package: calcs gathered from any module, printed as one document with a cover
// sheet and an index. Stored in localStorage under "sd:package".
import { store, clone, toast } from "./core.js";

const KEY = "package";

export function getPackage() {
  return store.get(KEY, { project: { project: "", number: "", firm: "", engineer: "", client: "", address: "", date: "" }, items: [] });
}

export function savePackage(p) { store.set(KEY, p); }

export function addToPackage(module, title, state, extra = {}) {
  const p = getPackage();
  p.items.push({ id: Date.now().toString(36) + Math.random().toString(36).slice(2, 5), module, title, state: clone(state), added: new Date().toISOString(), ...extra });
  savePackage(p);
  toast(`Added “${title}” to the calc package (${p.items.length} item${p.items.length === 1 ? "" : "s"}).`);
}
