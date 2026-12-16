"""Reinforced concrete masonry lintel (beam), TMS 402-16 strength design, simple span.

A fully grouted CMU lintel over an opening: bottom bars at depth d, optional single-leg stirrups.
Loads: the wall above (45° arching triangle where there is enough masonry above the apex, else
the full height, the same rule as the steel angle lintel module), the lintel's own weight, uniform
floor or roof loads by type and point loads, factored with the ASCE 7-22 strength combinations.

Checks
  flexure      φMn = 0.9·As·fy·(d − a/2), a = As·fy/(0.80·f'm·b)                 9.3.2, 9.1.4.4
  maximum bars steel strain ≥ 1.5·εy at εmu = 0.0025                             9.3.3.2
  minimum      Mn ≥ 1.3·Mcr, or As ≥ 4/3 of that required                        9.3.4.2.2.2, .3
  shear        Vn = Vnm + Vns with Mu/(Vu·dv) = 1.0, φ = 0.8                     9.3.4.1.2
  deflection   Ieff of Eq. 5-1, L/600 when the lintel carries unreinforced masonry  5.2.1.4
  bearing      φ·0.8·f'm·Abr, φ = 0.6                                            9.1.8, 9.1.4.2
  deep beam and lateral support limits                                           5.2.2, 5.2.1.2

Units: kip, inch, ksi internally. Spans in ft, f'm in psi, uniform loads in plf, point loads in kip.

model = {
  "name": "ML-1", "clear_span": 6, "bearing": 8, "width": 8, "courses": 2, "fm": 2000, "fy": 60,
  "bars_n": 2, "bar_size": "#5", "d": null,          # d defaults to h − 3 in
  "mortar": "PCL_MS", "wall_psf": 50, "wall_height": 4, "arching": true,
  "dist_loads": [{"type": "D", "w": 300}, {"type": "L", "w": 400}],
  "point_loads": [{"type": "D", "P": 2.0, "x": 3.0}],
  "stirrup_size": "#3", "stirrup_spacing": 0,        # 0 = no stirrups
  "unreinforced_above": true, "defl_limit": 240
}
"""
from __future__ import annotations

import math

import numpy as np

from .combos import strength_combos, service_combos
from .common import DesignError, num, check, limit, summarize, Steps
from .flitch import span_actions, grid
from .masonrywall import CMU, EMU, MORTAR_NAMES
from .slenderwall import ES, bar

PHI_M, PHI_V, PHI_B = 0.90, 0.80, 0.60          # TMS 402-16 9.1.4.4, 9.1.4.5, 9.1.4.2
TYPES = ("D", "L", "Lr", "S")
# Modulus of rupture, psi, flexural tension parallel to the bed joints in running bond, fully
# grouted masonry (TMS 402-16 Table 9.1.9.2). A lintel spans horizontally, so this is the row used.
FR_PARALLEL = {"PCL_MS": 267.0, "PCL_N": 200.0, "MC_MS": 160.0, "MC_N": 100.0}


def _icr(b, d, As, n):
    """Cracked moment of inertia of a singly reinforced rectangular section, and the neutral axis depth."""
    rn = n * As / (b * d)
    k = math.sqrt(2 * rn + rn * rn) - rn
    kd = k * d
    return b * kd ** 3 / 3 + n * As * (d - kd) ** 2, kd


def _as_required(Mu, fm, fy, b, d):
    """As for φMn = Mu (kip-in); None when the section cannot reach it."""
    k = Mu / (PHI_M * 0.80 * fm * b * d * d)
    disc = 1 - 2 * k
    if disc < 0:
        return None
    return 0.80 * fm * b * d * (1 - math.sqrt(disc)) / fy


def analyze(model: dict) -> dict:
    m = model or {}
    steps = Steps()
    clear = num(m.get("clear_span"), "Clear span", 1, 40, default=6)
    brg = num(m.get("bearing"), "Bearing length", 2, 48, default=8)
    wn = int(num(m.get("width"), "Nominal width", 6, 12, default=8))
    if wn not in CMU:
        raise DesignError("Nominal width must be 6, 8, 10 or 12 in.")
    courses = int(num(m.get("courses"), "Depth in courses", 1, 12, default=2))
    b, h = wn - 0.375, 8.0 * courses
    fm_psi = num(m.get("fm"), "f'm", 1500, 4000, default=2000)
    fm = fm_psi / 1000
    fy = num(m.get("fy"), "fy", 40, 80, default=60)
    nb = int(num(m.get("bars_n"), "Number of bars", 1, 6, default=2))
    size, db, Ab = bar(m.get("bar_size") or "#5", "Bottom bars")
    d = num(m.get("d"), "Effective depth d", 2, h - 1, default=h - 3.0)
    mortar = m.get("mortar") or "PCL_MS"
    if mortar not in FR_PARALLEL:
        raise DesignError("Unknown mortar type.")
    wall_psf = num(m.get("wall_psf"), "Wall weight", 0, 300, default=CMU[wn]["hollow_psf"])
    h_wall = num(m.get("wall_height"), "Masonry height above the lintel", 0, 100, default=4)
    arching = bool(m.get("arching", True))
    unreinf = bool(m.get("unreinforced_above", True))
    lim_other = num(m.get("defl_limit"), "Deflection limit", 60, 2000, default=240)
    s_st = num(m.get("stirrup_spacing"), "Stirrup spacing", 0, 96, default=0)
    st_size, st_db, st_A = bar(m.get("stirrup_size") or "#3", "Stirrups")

    As = nb * Ab
    Em = 0.9 * fm_psi                                   # ksi, Em = 900·f'm (TMS 402-16 4.2.2)
    n = ES / Em
    L_ft = min(clear + h / 12, clear + brg / 12)        # 5.2.1.1.1
    L = L_ft * 12
    dv = h
    sw = CMU[wn]["grouted_psf"] * h / 12                # plf
    steps.head("Geometry and loads")
    steps.add("Section b × h", f"{b:g} × {h:g}", "in", expr=f"{wn} in CMU, {courses} course(s), fully grouted")
    steps.add("Span L = clear span + depth ≤ centre to centre of bearings", L_ft, "ft",
              expr=f"min({clear:g} + {h / 12:.2f}, {clear:g} + {brg / 12:.2f})", ref="TMS 402-16 5.2.1.1.1")
    steps.add("Lintel self weight", sw, "plf", expr=f"{CMU[wn]['grouted_psf']:g} psf × {h / 12:.2f} ft")
    tri_h = L_ft / 2
    use_tri = arching and h_wall >= tri_h + 8 / 12       # triangle plus about 8 in of masonry above its apex
    if use_tri:
        w0 = wall_psf * tri_h                             # plf at midspan
        steps.add("Masonry arching: 45° triangle, height L/2", tri_h, "ft", ref="BIA TN 31B / NCMA TEK 17-1")
        steps.add("Peak wall load at midspan", w0, "plf")
    else:
        w0 = wall_psf * h_wall
        steps.add("Full-height masonry (uniform)", w0, "plf",
                  expr="arching not used" if not arching else "too little masonry above the apex for arching")

    # ---- loads by type: kip/in and kip
    ld = {t: {"w": 0.0, "points": [], "tri": 0.0} for t in TYPES}
    ld["D"]["w"] += sw / 12000
    if use_tri:
        ld["D"]["tri"] = w0 / 12000
    else:
        ld["D"]["w"] += w0 / 12000
    for i, q in enumerate(m.get("dist_loads") or []):
        t = q.get("type") or "D"
        if t not in TYPES:
            raise DesignError(f"Uniform load {i + 1}: load type must be D, L, Lr or S.")
        ld[t]["w"] += num(q.get("w"), f"Uniform load {i + 1}", 0, 1e6, default=0) / 12000
    for i, p in enumerate(m.get("point_loads") or []):
        t = p.get("type") or "D"
        if t not in TYPES:
            raise DesignError(f"Point load {i + 1}: load type must be D, L, Lr or S.")
        P = num(p.get("P"), f"Point load {i + 1}", 0, 1e4, default=0)
        a = num(p.get("x"), f"Point load {i + 1} position", 0, L_ft, default=L_ft / 2) * 12
        if P > 0:
            ld[t]["points"].append((P, a))
    present = {t for t in TYPES if ld[t]["w"] > 0 or ld[t]["points"] or ld[t]["tri"] > 0}
    has_point = any(ld[t]["points"] for t in TYPES)
    xs = grid(L, [p for t in TYPES for p in ld[t]["points"]])
    act = {t: span_actions(L, xs, ld[t]["w"], ld[t]["points"], ld[t]["tri"]) for t in present}

    def comb(f, i):
        return sum(fac * act[t][i] for t, fac in f.items())

    Mu = Vu = 0.0
    cM = cV = ""
    Mu_arr = np.zeros(len(xs))
    for c in strength_combos(present, {}):
        M = comb(c["factors"], 0)
        V = float(max(comb(c["factors"], 2), comb(c["factors"], 3)))
        if float(M.max()) > Mu:
            Mu, cM, Mu_arr = float(M.max()), c["name"], M
        if V > Vu:
            Vu, cV = V, c["name"]
    Ma, cS, R_service = 0.0, "", 0.0
    y_arr = np.zeros(len(xs))
    for c in service_combos(present, {}, gravity_wind_only=True):
        M = float(comb(c["factors"], 0).max())
        R_service = max(R_service, float(max(comb(c["factors"], 2), comb(c["factors"], 3))))
        if M > Ma:
            Ma, cS, y_arr = M, c["name"], comb(c["factors"], 1)
    steps.add(f"Mu ({cM})", Mu / 12, "kip-ft", ref="ASCE 7-22 2.3.1")
    steps.add(f"Vu at the support ({cV})", Vu, "kip")

    # ---- flexure
    a = As * fy / (0.80 * fm * b)
    c_na = a / 0.80
    Mn = As * fy * (d - a / 2)
    eps_y = fy / ES
    eps_s = EMU * (d - c_na) / c_na
    As_max = 0.64 * fm * b * d * (EMU / (EMU + 1.5 * eps_y)) / fy
    fr = FR_PARALLEL[mortar] / 1000
    Sn, In = b * h * h / 6, b * h ** 3 / 12
    Mcr = fr * Sn
    As_req = _as_required(Mu, fm, fy, b, d)
    steps.head("Flexure")
    steps.add(f"As = {nb} {size}", As, "in²", expr=f"d = {d:g} in")
    steps.add("a = As·fy/(0.80·f'm·b)", a, "in", expr=f"{As:.2f} × {fy:g}/(0.80 × {fm:g} × {b:g})", ref="TMS 402-16 9.3.2")
    steps.add("Mn = As·fy·(d − a/2)", Mn / 12, "kip-ft")
    steps.add("φMn = 0.90·Mn", PHI_M * Mn / 12, "kip-ft", ref="TMS 402-16 9.1.4.4")
    steps.add("Steel strain at εmu = 0.0025", eps_s, "", expr=f"c = a/0.80 = {c_na:.2f} in; 1.5·εy = {1.5 * eps_y:.5f}", ref="TMS 402-16 9.3.3.2")
    steps.add("As,max = 0.64·f'm·b·d·εmu/(εmu + 1.5εy)/fy", As_max, "in²", ref="TMS 402-16 9.3.3.2")
    steps.add("Modulus of rupture fr", fr * 1000, "psi", expr=f"{MORTAR_NAMES[mortar]}, parallel to bed joints, fully grouted",
              ref="TMS 402-16 Table 9.1.9.2")
    steps.add("Mcr = fr·Sn", Mcr / 12, "kip-ft", expr=f"Sn = b·h²/6 = {Sn:.0f} in³")
    steps.add("1.3·Mcr", 1.3 * Mcr / 12, "kip-ft", ref="TMS 402-16 9.3.4.2.2.2")
    if As_req is not None:
        steps.add("As required for Mu", As_req, "in²")

    # ---- shear
    sq = math.sqrt(fm_psi) / 1000                        # ksi
    Anv = b * dv
    MVd = 1.0
    Vnm = (4.0 - 1.75 * MVd) * Anv * sq
    stirrups = s_st > 0
    Vns = 0.5 * st_A / s_st * fy * dv if stirrups else 0.0
    Vn_max = 4.0 * Anv * sq                              # Mu/(Vu·dv) ≥ 1.0
    Vn = min(Vnm + Vns, Vn_max)
    steps.head("Shear")
    steps.add("Anv = b·dv", Anv, "in²", expr=f"dv = {dv:g} in")
    steps.add("Vnm = [4.0 − 1.75·Mu/(Vu·dv)]·Anv·√f'm", Vnm, "kip", expr="Mu/(Vu·dv) taken as 1.0", ref="TMS 402-16 9.3.4.1.2.1")
    if stirrups:
        steps.add("Vns = 0.5·(Av/s)·fy·dv", Vns, "kip", expr=f"{st_size} single leg at {s_st:g} in", ref="TMS 402-16 9.3.4.1.2.2")
    steps.add("Upper limit Vn ≤ 4·Anv·√f'm", Vn_max, "kip", ref="TMS 402-16 9.3.4.1.2")
    steps.add("φVn = 0.80·Vn", PHI_V * Vn, "kip", ref="TMS 402-16 9.1.4.5")

    # ---- deflection
    Icr, kd = _icr(b, d, As, n)
    Ieff = In if Ma <= Mcr else min(In, In * (Mcr / Ma) ** 3 + Icr * (1 - (Mcr / Ma) ** 3))
    defl = float(y_arr.max()) / (Em * Ieff)
    d_lim = L / 600 if unreinf else L / lim_other
    lim_txt = "L/600" if unreinf else f"L/{lim_other:g}"
    steps.head("Deflection")
    steps.add("Em = 900·f'm", Em, "ksi", expr=f"n = Es/Em = {n:.1f}", ref="TMS 402-16 4.2.2")
    steps.add("In = b·h³/12", In, "in⁴")
    steps.add("Icr", Icr, "in⁴", expr=f"kd = {kd:.2f} in")
    steps.add(f"Service moment Ma ({cS})", Ma / 12, "kip-ft", expr=f"Mcr = {Mcr / 12:.2f} kip-ft")
    steps.add("Ieff = In·(Mcr/Ma)³ + Icr·[1 − (Mcr/Ma)³] ≤ In", Ieff, "in⁴", ref="TMS 402-16 Eq. 5-1")
    steps.add("Deflection", defl, "in", expr=f"limit {lim_txt} = {d_lim:.3f} in")

    # ---- bearing
    Abr = b * brg
    Cn = 0.8 * fm * Abr
    steps.head("Bearing")
    steps.add("φ·0.8·f'm·Abr", PHI_B * Cn, "kip", expr=f"Abr = {b:g} × {brg:g} = {Abr:.1f} in²", ref="TMS 402-16 9.1.8, 9.1.4.2")

    checks = [
        check(f"Flexure ({cM})", Mu / 12, PHI_M * Mn / 12, ref="TMS 402-16 9.3.2, 9.3.4.2", unit="kip-ft"),
        check(f"Shear ({cV})", Vu, PHI_V * Vn, ref="TMS 402-16 9.3.4.1.2", unit="kip",
              note=("with stirrups" if stirrups else "masonry alone") + ", Mu/(Vu·dv) = 1.0"),
        check(f"Deflection, D + L ({lim_txt})", defl, d_lim, ref="TMS 402-16 5.2.1.4" + (".1" if unreinf else ", IBC Table 1604.3"),
              unit="in", note=f"Ieff = {Ieff:.0f} in⁴ ({cS})"),
        check(f"Bearing at supports ({cV})", Vu, PHI_B * Cn, ref="TMS 402-16 9.1.8", unit="kip"),
    ]
    min_ok_by_43 = As_req is not None and As >= 4.0 / 3.0 * As_req - 1e-9
    lim_min = limit("Minimum reinforcement: Mn ≥ 1.3·Mcr", Mn / 12, 1.3 * Mcr / 12, ref="TMS 402-16 9.3.4.2.2.2", unit="kip-ft")
    if not lim_min["ok"] and min_ok_by_43:
        lim_min = limit("Minimum reinforcement: As ≥ 4/3 of As required", As, 4.0 / 3.0 * As_req, ref="TMS 402-16 9.3.4.2.2.3", unit="in²",
                        note="Mn is below 1.3·Mcr; the 4/3 exception applies")
    limits = [
        limit("Maximum reinforcement As ≤ As,max", As, As_max, ref="TMS 402-16 9.3.3.2", unit="in²", kind="max",
              note=f"steel strain {eps_s:.4f} against 1.5·εy = {1.5 * eps_y:.4f}"),
        lim_min,
        limit("Bar diameter ≤ nominal width / 8", db, wn / 8, ref="TMS 402-16 9.3.3.1", unit="in", kind="max"),
        limit("Bar size ≤ #9", int(size[1:]), 9, ref="TMS 402-16 9.3.3.1", unit="", kind="max"),
        limit("Bearing length ≥ 4 in", brg, 4.0, ref="TMS 402-16 5.2.1.3", unit="in"),
        limit("Not a deep beam: L/dv ≥ 2", L / dv, 2.0, ref="TMS 402-16 5.2.2", unit="",
              note="" if L / dv >= 2 else "deep beam: outside the scope of this check"),
        limit("Lateral support of the compression face: L ≤ 32·b", L, 32 * b, ref="TMS 402-16 5.2.1.2", unit="in", kind="max"),
        limit("Lateral support: L ≤ 120·b²/d", L, 120 * b * b / d, ref="TMS 402-16 5.2.1.2", unit="in", kind="max"),
    ]
    if stirrups:
        limits += [
            limit("Stirrup area Av ≥ 0.0007·b·dv", st_A, 0.0007 * b * dv, ref="TMS 402-16 9.3.4.2.3", unit="in²"),
            limit("Stirrup spacing ≤ min(dv/2, 48 in)", s_st, min(dv / 2, 48.0), ref="TMS 402-16 9.3.4.2.3", unit="in", kind="max"),
        ]
    sm = summarize(checks)
    ok = sm["ok"] and all(x["ok"] for x in limits)
    notes = [
        "Fully grouted lintel, singly reinforced; compression steel and any axial load are ignored. "
        "Rectangular stress block 0.80·f'm over a = 0.80·c with εmu = 0.0025 (TMS 402-16 9.3.2).",
        ("Wall load taken as a 45° triangle of masonry over the span (arching). This needs running bond, enough masonry above the apex "
         "and beside the opening to resist the arch thrust, and no control joint at the jamb.") if use_tri
        else "Wall load taken as the full height of masonry above the lintel.",
        "Uniform floor or roof loads and point loads are applied to the lintel in full, without dispersion or arching."
        + (" A concentrated load within the triangle interferes with arching: consider turning arching off." if use_tri and has_point else ""),
        "Shear uses the largest end reaction with Mu/(Vu·dv) = 1.0 (conservative); the critical section is not moved away from the support.",
        f"Deflection under unfactored dead plus live load with the effective moment of inertia of Eq. 5-1; "
        f"limit {'L/600 because the lintel supports unreinforced masonry (5.2.1.4.1)' if unreinf else lim_txt}. "
        "TMS 402-16 5.2.1.4.3 waives the check when the span does not exceed 8·d"
        + (f" (here 8·d = {8 * d / 12:.2f} ft, so it could be waived)." if L <= 8 * d else "."),
        "Modulus of rupture from Table 9.1.9.2 for tension parallel to the bed joints in running bond, fully grouted.",
        "Bearing uses the f'm of the lintel for the supporting masonry and the full lintel width.",
        "Not checked: bar development and hooks at the supports (9.3.3.3), grout space and bar clearances, "
        "the jambs under the reaction, and out-of-plane loads on the lintel.",
    ]
    if L / dv < 2:
        notes.append("L/dv is less than 2: this is a deep beam (TMS 402-16 5.2.2) and the beam theory used here does not apply.")
    return {
        "ok": bool(ok), "max_dcr": sm["max_dcr"], "governing": sm["governing"], "checks": checks, "limits": limits,
        "steps": steps.list(), "notes": notes, "arching": bool(use_tri), "L": L_ft, "clear": clear, "bearing": brg,
        "section": {"width": wn, "b": b, "h": h, "d": d, "courses": courses, "plf": sw, "fm": fm_psi, "fy": fy, "Em": Em, "n": n},
        "bars": {"n": nb, "size": size, "db": db, "As": As, "label": f"{nb} {size}", "stirrups": f"{st_size} at {s_st:g} in" if stirrups else "none",
                 "st_db": st_db if stirrups else 0.0, "st_s": s_st},
        "flexure": {"Mu": Mu / 12, "combo": cM, "a": a, "c": c_na, "Mn": Mn / 12, "phiMn": PHI_M * Mn / 12, "eps_s": eps_s,
                    "As_max": As_max, "As_req": As_req, "fr": fr * 1000, "Mcr": Mcr / 12},
        "shear": {"Vu": Vu, "combo": cV, "Vnm": Vnm, "Vns": Vns, "Vn": Vn, "Vn_max": Vn_max, "phiVn": PHI_V * Vn,
                  "stirrups_needed": bool(Vu > PHI_V * min(Vnm, Vn_max))},
        "deflection": {"Ma": Ma / 12, "combo": cS, "In": In, "Icr": Icr, "Ieff": Ieff, "defl": defl, "limit": d_lim, "limit_text": lim_txt},
        "bearing_strength": PHI_B * Cn, "R_service": R_service,
        "wall": {"psf": wall_psf, "h": h_wall, "tri_h": tri_h, "w0": w0},
        "diagram": {"x": [round(float(v) / 12, 3) for v in xs[::4]], "Mu": [round(float(v) / 12, 2) for v in Mu_arr[::4]]},
    }
