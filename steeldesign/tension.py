"""Tension members, AISC 360-22 Chapter D, with ASCE 7-22 LRFD combinations.

model = {"name": "T-1", "shape": "L4x4x3/8", "grade": null, "length": 12,
         "loads": [{"type": "D", "P": 10}], "U": 0.8,
         "holes": {"n": 1, "dia": 0.875} | null, "An": null, "settings": {...}}
"""
from __future__ import annotations

from .combos import LOAD_TYPES, strength_combos
from .common import DesignError, num, check, summarize, Steps
from .members import Member

SHEAR_LAG = {
    "1": ("All elements connected (welded or bolted) — U = 1.0", 1.0),
    "2_W_flange3": ("W, M, S, HP or tees: flange connected with ≥ 3 bolts per line, bf ≥ 2/3 d — U = 0.90", 0.90),
    "2_W_flange3b": ("W, M, S, HP or tees: flange connected with ≥ 3 bolts per line, bf < 2/3 d — U = 0.85", 0.85),
    "2_W_web4": ("W, M, S, HP: web connected with ≥ 4 bolts per line — U = 0.70", 0.70),
    "8_L4": ("Single and double angles: ≥ 4 bolts per line — U = 0.80", 0.80),
    "8_L3": ("Single and double angles: 3 bolts per line (fewer than 4) — U = 0.60", 0.60),
}


def analyze(model: dict) -> dict:
    steps = Steps()
    mem = Member(model.get("shape") or "L4x4x3/8", model.get("grade"), model.get("Fy"), model.get("Fu"))
    L = num(model.get("length"), "Length", 0.1, 300, default=10) * 12
    loads = model.get("loads") or []
    if not loads:
        raise DesignError("Add at least one tension load.")
    for i, ld in enumerate(loads):
        if (ld.get("type") or "D") not in LOAD_TYPES:
            raise DesignError(f"Load {i + 1}: unknown type.")
    U = num(model.get("U"), "Shear lag factor U", 0.3, 1.0, default=1.0)
    An = model.get("An")
    holes = model.get("holes") or {}
    if An in (None, "") and holes and int(num(holes.get("n"), "holes", 0, 40, default=0)) > 0:
        # holes through the flanges of I-shapes and channels, the wall of HSS, the leg of angles
        t = mem.s.get("tf") if mem.family in ("W", "M", "S", "HP", "C", "MC", "WT", "MT", "ST") \
            else (mem.s.get("tdes") or mem.s.get("t") or mem.s.get("tw"))
        nh = int(num(holes.get("n"), "Holes in the net section", 0, 40))
        dia = num(holes.get("dia"), "Hole diameter", 0.25, 3, default=0.875) + 1 / 16   # B4.3b
        tt = num(holes.get("t"), "Thickness at holes", 0.05, 6, default=t)
        An = mem.A - nh * dia * tt
        steps.add("An = Ag − n(dh + 1/16)t", An, "in²", ref="B4.3b")
    ten = mem.tension(An, U)
    st = model.get("settings") or {}
    present = {l.get("type") or "D" for l in loads}
    rows = []
    for c in strength_combos(present, st):
        P = sum(c["factors"].get(l.get("type") or "D", 0) * num(l.get("P"), "P", default=0) for l in loads)
        rows.append({"combo": c["name"], "ref": c["ref"], "Pu": P})
    gov = max(rows, key=lambda r: r["Pu"])
    r_min = min(v for v in (mem.rx, mem.ry, mem.s.get("rz")) if v)
    steps.head("Tension (Chapter D)")
    steps.add("φt Pn, yielding = 0.90 Fy Ag", ten["phiPn_y"], "kip", ref="Eq. D2-1")
    steps.add("Ae = U An", ten["Ae"], "in²", ref="Eq. D3-1")
    steps.add("φt Pn, rupture = 0.75 Fu Ae", ten["phiPn_r"], "kip", ref="Eq. D2-2")
    checks = [
        check(f"Tensile yielding ({gov['combo']})", gov["Pu"], ten["phiPn_y"], ref="AISC 360-22 D2(a)", unit="kip"),
        check(f"Tensile rupture ({gov['combo']})", gov["Pu"], ten["phiPn_r"], ref="AISC 360-22 D2(b)", unit="kip"),
        {"name": "Slenderness L/r (recommended ≤ 300)", "demand": round(L / r_min, 1), "capacity": 300,
         "unit": "", "dcr": None, "ok": L / r_min <= 300, "ref": "AISC 360-22 D1 User Note", "note": "", "kind": "max"},
    ]
    sm = summarize(checks)
    return {"ok": sm["ok"], "max_dcr": sm["max_dcr"], "governing": sm["governing"], "checks": checks,
            "steps": steps.list(), "combos": rows, "gov": gov, "tension": ten,
            "section": {"name": mem.name, "family": mem.family, "grade": mem.grade, "Fy": mem.Fy, "Fu": mem.Fu,
                        **mem.describe()},
            "notes": ["Block shear at the end connection is checked with the connection (J4.3)."]}
