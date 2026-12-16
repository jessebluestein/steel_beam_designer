"""Columns and beam-columns: AISC 360-22 Chapters E, F, H and Appendix 8 (B1).

Model (lengths ft, forces kip, moments kip-ft):
{
  "name": "C-1", "shape": "W10x33", "grade": null,
  "height": 12,
  "Kx": 1.0, "Ky": 1.0, "Lx": 12, "Ly": 12, "Lz": null,     # unbraced lengths (default = height)
  "Lb": null, "Cb": 1.0,                                      # flexure LTB (default Lb = Ly)
  "loads": [{"type": "D", "P": 40, "Mx_top": 0, "Mx_bot": 0, "My_top": 0, "My_bot": 0,
             "Vx": 0, "Vy": 0, "desc": ""}],
  "settings": {"transverse_x": false, "transverse_y": false, "second_order": "B1",
               "method": "ELM", "L_companion": 1.0, "SDS": 1.0, "seismic_factor": "rho",
               "rho": 1.3, "omega0": 2.5}
}

Moment sign convention: enter end moments as moment-diagram values. Same sign at top and bottom
means single curvature; opposite signs mean reverse curvature.
P is positive in compression, negative in tension.
"""
from __future__ import annotations

import math

from . import shapes as shapedb
from .combos import LOAD_TYPES, strength_combos, service_combos
from .common import E, DesignError, num, check, summarize, Steps
from .members import PHI_B, Member

DEFAULT_SETTINGS = {
    "transverse_x": False, "transverse_y": False, "second_order": "B1", "method": "ELM",
    "L_companion": 1.0, "SDS": 1.0, "seismic_factor": "rho", "rho": 1.3, "omega0": 2.5,
    "angle_conn": "concentric",
}

COLUMN_FAMILIES = ("W", "HP", "HSS", "HSSR", "PIPE", "C", "MC", "WT", "L", "2L", "M", "S")


def normalize(model: dict) -> dict:
    H = num(model.get("height"), "Column height", 0.5, 200)
    m = {
        "name": str(model.get("name") or "Column"),
        "shape": str(model.get("shape") or "W10x33"),
        "grade": model.get("grade") or None, "Fy": model.get("Fy"),
        "height": H,
        "Kx": num(model.get("Kx"), "Kx", 0.5, 5, default=1.0),
        "Ky": num(model.get("Ky"), "Ky", 0.5, 5, default=1.0),
        "Kz": num(model.get("Kz"), "Kz", 0.5, 5, default=1.0),
    }
    for k in ("Lx", "Ly"):
        m[k] = num(model.get(k), k, 0.1, 200, default=H)
    m["Lz"] = num(model.get("Lz"), "Lz", 0.1, 200, default=m["Ly"])
    m["Lb"] = num(model.get("Lb"), "Lb", 0.0, 200, default=m["Ly"])
    m["Cb"] = num(model.get("Cb"), "Cb", 1.0, 3.0, default=1.0)
    loads = []
    for i, ld in enumerate(model.get("loads") or []):
        t = str(ld.get("type") or "D")
        if t not in LOAD_TYPES:
            raise DesignError(f"Load {i + 1}: unknown load type '{t}'.")
        rec = {"type": t, "desc": str(ld.get("desc") or "")}
        for k in ("P", "Mx_top", "Mx_bot", "Mx_mid", "My_top", "My_bot", "My_mid", "Vx", "Vy"):
            rec[k] = num(ld.get(k), f"Load {i + 1} {k}", default=0.0)
        loads.append(rec)
    m["loads"] = loads
    st = dict(DEFAULT_SETTINGS)
    st.update({k: v for k, v in (model.get("settings") or {}).items() if k in DEFAULT_SETTINGS})
    m["settings"] = st
    m["self_weight"] = bool(model.get("self_weight", False))
    return m


def _cm(top, bot, transverse):
    """Appendix 8 Eq. A-8-4 with diagram-value end moments."""
    if transverse:
        return 1.0
    big, small = (top, bot) if abs(top) >= abs(bot) else (bot, top)
    if abs(big) < 1e-12:
        return 1.0
    return 0.6 + 0.4 * (small / big)


def analyze(model: dict) -> dict:
    m = normalize(model)
    st = m["settings"]
    mem = Member(m["shape"], m["grade"], m["Fy"])
    if m["self_weight"]:
        m["loads"].append({"type": "D", "P": mem.W * m["height"] / 1000.0, "Mx_top": 0, "Mx_bot": 0,
                           "Mx_mid": 0, "My_top": 0, "My_bot": 0, "My_mid": 0, "Vx": 0, "Vy": 0,
                           "desc": "self weight"})
    if not m["loads"]:
        raise DesignError("Add at least one load to the column.")
    steps = Steps()
    Lcx = m["Kx"] * m["Lx"] * 12
    Lcy = m["Ky"] * m["Ly"] * 12
    Lcz = m["Kz"] * m["Lz"] * 12
    comp = mem.compression(Lcx, Lcy, Lcz, angle_conn=st["angle_conn"], steps=steps)
    ten = mem.tension()
    has_x = any(abs(l["Mx_top"]) + abs(l["Mx_bot"]) + abs(l["Mx_mid"]) > 0 for l in m["loads"])
    has_y = any(abs(l["My_top"]) + abs(l["My_bot"]) + abs(l["My_mid"]) > 0 for l in m["loads"])
    flex_x = flex_y = None
    if has_x or mem.family not in ("L", "2L"):
        try:
            flex_x = mem.flexure("x", m["Lb"] * 12, m["Cb"], "top")
            if mem.family in ("WT", "MT", "ST"):
                fx2 = mem.flexure("x", m["Lb"] * 12, m["Cb"], "bottom")
                if fx2["phiMn"] < flex_x["phiMn"]:
                    flex_x = fx2
        except DesignError:
            if has_x:
                raise
    if has_y or mem.family not in ("L", "2L"):
        try:
            Mn, eq, stt = mem.flexure_minor()
            flex_y = {"Mn": Mn, "phiMn": PHI_B * Mn, "eq": eq, "limit_state": stt}
        except DesignError:
            if has_y:
                raise
    if (has_x and not flex_x) or (has_y and not flex_y):
        raise DesignError(f"Flexure is not available for {mem.name}.")

    steps.head("Flexure (Chapter F)")
    if flex_x:
        steps.add("φb Mnx", flex_x["phiMn"] / 12, "kip-ft", ref=f"Eq. {flex_x['eq']} ({flex_x['limit_state']})")
    if flex_y:
        steps.add("φb Mny", flex_y["phiMn"] / 12, "kip-ft", ref=f"Eq. {flex_y['eq']} ({flex_y['limit_state']})")

    # second-order amplification (Appendix 8, nonsway B1)
    tau = 0.8 if st["method"] == "DAM" else 1.0
    Pe1x = math.pi ** 2 * tau * E * mem.Ix / (m["Lx"] * 12) ** 2
    Pe1y = math.pi ** 2 * tau * E * mem.Iy / (m["Ly"] * 12) ** 2

    present = {l["type"] for l in m["loads"]}
    combos = strength_combos(present, st)
    rows = []
    for c in combos:
        f = c["factors"]
        P = sum(f.get(l["type"], 0) * l["P"] for l in m["loads"])
        tot = {k: sum(f.get(l["type"], 0) * l[k] for l in m["loads"])
               for k in ("Mx_top", "Mx_bot", "Mx_mid", "My_top", "My_bot", "My_mid", "Vx", "Vy")}
        Mx1 = max(abs(tot["Mx_top"]), abs(tot["Mx_bot"]), abs(tot["Mx_mid"]))
        My1 = max(abs(tot["My_top"]), abs(tot["My_bot"]), abs(tot["My_mid"]))
        Cmx = _cm(tot["Mx_top"], tot["Mx_bot"], st["transverse_x"] or abs(tot["Mx_mid"]) > 0)
        Cmy = _cm(tot["My_top"], tot["My_bot"], st["transverse_y"] or abs(tot["My_mid"]) > 0)
        B1x = B1y = 1.0
        if st["second_order"] == "B1" and P > 0:
            for ax, Pe, Cm in (("x", Pe1x, Cmx), ("y", Pe1y, Cmy)):
                if P >= Pe:
                    raise DesignError(f"Pu exceeds the elastic buckling load Pe1{ax}: the column is unstable.")
                B = max(1.0, Cm / (1 - P / Pe))
                if (Mx1 if ax == "x" else My1) <= 0:
                    B = 1.0
                if ax == "x":
                    B1x = B
                else:
                    B1y = B
        Mrx, Mry = B1x * Mx1 * 12, B1y * My1 * 12
        if P >= 0:
            Pc = comp["phiPn"]
        else:
            Pc = ten["phiPn"]
        ratio_m = 0.0
        if flex_x:
            ratio_m += Mrx / flex_x["phiMn"]
        if flex_y:
            ratio_m += Mry / flex_y["phiMn"]
        pr = abs(P) / Pc if Pc > 0 else 99
        if pr >= 0.2:
            dcr, eq = pr + 8.0 / 9.0 * ratio_m, "H1-1a"
        else:
            dcr, eq = pr / 2 + ratio_m, "H1-1b"
        rows.append({"combo": c["name"], "ref": c["ref"], "Pu": P, "Mux": Mrx / 12, "Muy": Mry / 12,
                     "Mx1": Mx1, "My1": My1, "Cmx": Cmx, "Cmy": Cmy, "B1x": B1x, "B1y": B1y,
                     "Pc": Pc, "Vx": tot["Vx"], "Vy": tot["Vy"], "dcr": dcr, "eq": eq})
    gov = max(rows, key=lambda r: r["dcr"])

    checks = [check(f"Combined axial + flexure ({gov['combo']})", gov["dcr"], 1.0,
                    ref=f"AISC 360-22 Eq. {gov['eq']}", unit="")]
    pmax = max(rows, key=lambda r: r["Pu"])
    if pmax["Pu"] > 0:
        checks.append(check(f"Axial compression ({pmax['combo']})", pmax["Pu"], comp["phiPn"],
                            ref=f"AISC 360-22 {comp['eq_fcr']} ({comp['mode']})", unit="kip"))
    pmin = min(rows, key=lambda r: r["Pu"])
    if pmin["Pu"] < 0:
        checks.append(check(f"Axial tension ({pmin['combo']})", -pmin["Pu"], ten["phiPn"],
                            ref="AISC 360-22 D2", unit="kip"))
    shear_x = shear_y = None
    vxm = max(rows, key=lambda r: abs(r["Vx"]))
    vym = max(rows, key=lambda r: abs(r["Vy"]))
    if abs(vxm["Vx"]) > 0:
        shear_x = mem.shear("x")
        checks.append(check(f"Shear, x-axis bending ({vxm['combo']})", vxm["Vx"], shear_x["phiVn"],
                            ref=f"AISC 360-22 {shear_x['eq']}", unit="kip"))
    if abs(vym["Vy"]) > 0:
        shear_y = mem.shear("y")
        checks.append(check(f"Shear, y-axis bending ({vym['combo']})", vym["Vy"], shear_y["phiVn"],
                            ref=f"AISC 360-22 {shear_y['eq']}", unit="kip"))
    klr = comp["KL_r_max"]
    checks.append({"name": "Slenderness Lc/r (recommended ≤ 200)", "demand": round(klr, 1),
                   "capacity": 200, "unit": "", "dcr": None, "ok": klr <= 200,
                   "ref": "AISC 360-22 E2 User Note", "note": "", "kind": "max"})

    # charts: column curve and P-M interaction
    curve = []
    Hmax = max(m["Lx"] * m["Kx"], m["Ly"] * m["Ky"]) * 1.6 + 4
    n = 40
    for i in range(n + 1):
        L = Hmax * i / n
        Lc = max(L, 0.01) * 12
        try:
            c = mem.compression(Lc * m["Kx"] / max(m["Ky"], 1e-9) * (m["Lx"] / max(m["Ly"], 1e-9)),
                                Lc, Lc * m["Kz"] / m["Ky"] * (m["Lz"] / m["Ly"]), angle_conn=st["angle_conn"])
            curve.append([round(L, 3), round(c["phiPn"], 2)])
        except DesignError:
            break
    pm = []
    if flex_x:
        Pc, Mc = comp["phiPn"], flex_x["phiMn"] / 12
        for i in range(21):
            pr = i / 20
            if pr >= 0.2:
                mr = (1 - pr) * 9 / 8
            else:
                mr = 1 - pr / 2
            pm.append([round(mr * Mc, 2), round(pr * Pc, 2)])
    s = summarize(checks)
    result = {
        "ok": s["ok"], "max_dcr": s["max_dcr"], "governing": s["governing"],
        "model": m, "codes": {"steel": "AISC 360-22 (LRFD)", "loads": "ASCE 7-22"},
        "section": {"name": mem.name, "family": mem.family, "grade": mem.grade, "Fy": mem.Fy, "Fu": mem.Fu,
                    **mem.describe()},
        "compression": {k: v for k, v in comp.items() if k != "elements"},
        "elements": comp["elements"],
        "tension": ten,
        "flexure_x": flex_x and {**flex_x, "phiMn_kft": flex_x["phiMn"] / 12},
        "flexure_y": flex_y and {**flex_y, "phiMn_kft": flex_y["phiMn"] / 12},
        "Pe1x": Pe1x, "Pe1y": Pe1y,
        "combos": rows, "gov": gov, "checks": checks,
        "steps": steps.list(),
        "charts": {"column_curve": curve, "pm": pm,
                   "points": [[round(r["Mux"], 2), round(r["Pu"], 2)] for r in rows]},
        "notes": _notes(m, mem),
    }
    return result


def _notes(m, mem):
    st = m["settings"]
    n = []
    if st["second_order"] == "B1":
        n.append("Moments amplified for member (P-δ) effects with B1 (Appendix 8). Sway (P-Δ) effects "
                 "must be included in the entered moments or the frame analysis.")
    else:
        n.append("Entered moments are taken as second-order (from a second-order analysis).")
    if st["method"] == "DAM":
        n.append("Direct analysis method: K = 1.0 and EI* = 0.8EI for B1.")
    if mem.family == "L":
        n.append("Single angle: " + ("Section E5 effective slenderness, connected through one leg."
                                     if st["angle_conn"] in ("long", "short") else
                                     "concentric loading, buckling about the z-axis."))
    return n


def design(model: dict, families=("W",), min_depth=None, max_depth=None, count=6, square_only=False):
    base = normalize(model)
    out = []
    cands = sorted(shapedb.all_shapes(families), key=lambda s: s["W"])
    for s in cands:
        nd = shapedb.nominal_depth(s)
        if min_depth and nd < float(min_depth):
            continue
        if max_depth and nd > float(max_depth):
            continue
        if square_only and s["family"] == "HSS" and abs(s["Ht"] - s["B"]) > 1e-6:
            continue
        trial = dict(base, shape=s["shape"], grade=None)
        try:
            r = analyze(trial)
        except DesignError:
            continue
        if r["ok"]:
            out.append({"shape": s["shape"], "W": s["W"], "max_dcr": round(r["max_dcr"], 3),
                        "phiPn": round(r["compression"]["phiPn"], 1), "governing": r["governing"]})
            if len(out) >= count:
                break
    return out
