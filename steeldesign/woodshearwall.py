"""Wood-frame shear wall, segmented method (individual full-height segments), per AWC SDPWS-2021
with NDS 2018/2024 for the chords, sill bearing and anchor bolts. ASD design; LRFD is reported.

SDPWS-2021 tabulates one nominal unit shear capacity vn for wind and seismic:
  ASD  v = vn / 2.8 (seismic), vn / 2.0 (wind);  LRFD  φD·vn with φD = 0.5 (seismic), 0.8 (wind).

model = {
  "length": 24, "height": 9,                 # wall line length and wall height (ft)
  "segments": [{"x": 0, "b": 4}, {"b": 6}],  # full-height segments (ft); x optional
  "V_wind": 4000, "V_seismic": 5000,         # story shear on the wall line (lb), strength level
  "material": "wsp" | "gypsum", "grade": "Sheathing" | "Structural I", "thickness": "7/16",
  "panel": "OSB" | "Plywood", "nail": "8d", "spacing": 4, "sides": "one" | "two" | "gyp",
  "blocked": true, "field_spacing": 12, "stud_spacing": 16, "species": "DF-L",
  "method": "capacity" | "deflection",       # distribution of shear to the segments
  "w_dead": 150, "wall_psf": 10, "w_live": 0, "w_roof": 0, "roof_type": "S", "chord_trib": 1.33,
  "SDS": 1.0, "chord": "(2) 2x6 DF-L No.2", "chord_at_end": true,
  "holdown_cap": 4500, "holdown_defl": 0.125,
  "Cd": 4, "Ie": 1.0, "drift_limit": 0.025, "sdc_def": true, "framing_3x": false,
  "bolt": "5/8", "bolt_spacing": 48, "sill": "2x", "sill_species": "DF-L"
}
"""
from __future__ import annotations

import math

from . import woodcolumn
from .common import DesignError, num, check, limit, summarize, Steps

OMEGA = {"wind": 2.0, "seismic": 2.8}          # ASD reduction factors, SDPWS-2021 4.1.4
PHI = {"wind": 0.8, "seismic": 0.5}            # LRFD resistance factors
ASD_LOAD = {"wind": 0.6, "seismic": 0.7}       # ASCE 7-22 2.4
SPACINGS = (6, 4, 3, 2)

# SDPWS-2021 Table 4.3A, wood structural panel sheathing, blocked. vn (plf) and apparent shear
# stiffness Ga (kips/in) for OSB and 3-ply plywood, by panel edge nail spacing 6, 4, 3, 2 in.
# Only rows whose values are established are listed (5/16 in panels are left out).
WSP = {
    ("Structural I", "3/8", "8d"): {"vn": (645, 1010, 1290, 1710), "osb": (19, 24, 30, 43), "ply": (14, 17, 20, 24)},
    ("Structural I", "7/16", "8d"): {"vn": (715, 1105, 1415, 1875), "osb": (16, 21, 27, 40), "ply": (13, 16, 19, 24)},
    ("Structural I", "15/32", "8d"): {"vn": (785, 1205, 1540, 2045), "osb": (14, 18, 24, 37), "ply": (11, 14, 17, 23)},
    ("Structural I", "15/32", "10d"): {"vn": (950, 1430, 1860, 2435), "osb": (22, 29, 36, 51), "ply": (16, 20, 22, 28)},
    ("Sheathing", "3/8", "6d"): {"vn": (560, 840, 1090, 1430), "osb": (11, 15, 20, 32), "ply": (8.5, 11, 13, 17)},
    ("Sheathing", "3/8", "8d"): {"vn": (615, 895, 1150, 1485), "osb": (17, 25, 31, 45), "ply": (12, 15, 17, 20)},
    ("Sheathing", "7/16", "8d"): {"vn": (670, 980, 1260, 1640), "osb": (15, 22, 28, 42), "ply": (11, 14, 17, 21)},
    ("Sheathing", "15/32", "8d"): {"vn": (730, 1065, 1370, 1790), "osb": (13, 19, 25, 39), "ply": (10, 13, 15, 20)},
    ("Sheathing", "15/32", "10d"): {"vn": (870, 1290, 1680, 2155), "osb": (22, 30, 37, 52), "ply": (14, 17, 19, 23)},
    ("Sheathing", "19/32", "10d"): {"vn": (950, 1430, 1860, 2435), "osb": (19, 26, 33, 48), "ply": (13, 16, 18, 22)},
}
THICK_IN = {"3/8": 0.375, "7/16": 0.4375, "15/32": 0.46875, "19/32": 0.59375}
NAIL_PEN = {"6d": 1.25, "8d": 1.375, "10d": 1.5}          # minimum penetration into framing (in)
# 1/2 in gypsum wallboard, Table 4.3C: vn (plf) by (blocked, stud spacing) and fastener spacing 7 / 4 in.
# Ga for gypsum is not tabulated here, so deflection is not computed for gypsum-only walls.
GYPSUM = {(False, 24): {7: 150, 4: 220}, (False, 16): {7: 200, 4: 250}, (True, 16): {7: 250, 4: 300}}
# Unblocked wood structural panel shear walls: Cub by stud spacing, for 6 in edge nailing
CUB = {6: {12: 1.0, 16: 0.8, 20: 0.6, 24: 0.5}, 12: {12: 0.8, 16: 0.6, 20: 0.5, 24: 0.4}}
SPECIES_G = {"DF-L": 0.50, "Southern Pine": 0.55, "Hem-Fir": 0.43, "SPF": 0.42}
BOLTS = {"1/2": 0.5, "5/8": 0.625}
SILL = {"2x": 1.5, "3x": 2.5}
FYB_BOLT = 45000.0       # psi, bending yield strength of bolts (NDS Table 12A-12I basis)
FE_CONCRETE = 7500.0     # psi, dowel bearing strength of concrete, f'c ≥ 2500 psi (NDS Table 12E basis)


# ---------------------------------------------------------------- sheathing capacity
def sg_factor(species):
    """Specific gravity adjustment factor 1 − (0.5 − G) ≤ 1 (Table 4.3A footnote)."""
    if species not in SPECIES_G:
        raise DesignError(f"Unknown framing species '{species}'.")
    return min(1.0, 1 - (0.5 - SPECIES_G[species]))


def aspect_factor(h, b, method="capacity"):
    """Capacity factor for a wood structural panel segment with h/bs > 2: 2bs/h when shear is
    distributed in proportion to capacity (4.3.3.4.1 Exception), 1.25 − 0.125h/bs with
    deflection compatibility (4.3.3.2)."""
    ar = h / b
    if ar <= 2.0 + 1e-9:
        return 1.0
    return 2 * b / h if method == "capacity" else 1.25 - 0.125 * ar


def sheathing(m: dict) -> dict:
    """Nominal unit shear capacity for wind and seismic (plf), Ga (kips/in) and the limits that go
    with the sheathing. Returns a dict."""
    material = m.get("material") or "wsp"
    blocked = bool(m.get("blocked", True))
    stud = int(num(m.get("stud_spacing"), "Stud spacing", 12, 24, default=16))
    if stud not in (12, 16, 20, 24):
        raise DesignError("Stud spacing must be 12, 16, 20 or 24 in.")
    sides = m.get("sides") or "one"
    if sides not in ("one", "two", "gyp"):
        raise DesignError("Sides must be 'one', 'two' or 'gyp'.")
    spacing = int(num(m.get("spacing"), "Edge nail spacing", 2, 7, default=6))
    out = {"material": material, "blocked": blocked, "sides": sides, "spacing": spacing, "notes": [], "stud": stud}

    def gyp(sp, blocked=blocked):
        key = (blocked, 16 if (blocked or stud <= 16) else 24)
        if blocked and stud > 16:
            raise DesignError("Blocked 1/2 in gypsum wallboard values are for studs at 16 in o.c. or less.")
        if sp not in (7, 4):
            raise DesignError("Gypsum wallboard fastener spacing must be 7 or 4 in.")
        return GYPSUM[key][sp]

    if material == "gypsum":
        if sides == "gyp":
            sides = out["sides"] = "one"
        vn = gyp(spacing) * (2 if sides == "two" else 1)
        out.update(vn_wind=vn, vn_seismic=vn, vn_table=gyp(spacing), Ga=None, max_ar=2.0 if blocked else 1.5,
                   label=f"1/2 in gypsum wallboard{' both sides' if sides == 'two' else ''}, fasteners at {spacing} in, "
                         f"{'blocked' if blocked else 'unblocked'}", ref="SDPWS-2021 Table 4.3C", sg=1.0, cub=1.0)
        out["notes"].append("Gypsum wallboard: 5d cooler nails or equivalent screws; apparent stiffness Ga is not "
                            "tabulated in this program, so deflection and drift are not computed. Gypsum shear walls "
                            "are restricted in the higher seismic design categories (ASCE 7-22 Table 12.2-1).")
        return out
    if material != "wsp":
        raise DesignError("Sheathing material must be 'wsp' or 'gypsum'.")
    grade, thick, nail = m.get("grade") or "Sheathing", m.get("thickness") or "7/16", m.get("nail") or "8d"
    row = WSP.get((grade, thick, nail))
    if row is None:
        raise DesignError(f"{grade} {thick} in with {nail} nails is not a tabulated combination in this program.")
    if spacing not in SPACINGS:
        raise DesignError("Panel edge nail spacing must be 6, 4, 3 or 2 in.")
    panel = m.get("panel") or "OSB"
    if panel not in ("OSB", "Plywood"):
        raise DesignError("Panel type must be OSB or Plywood.")
    species = m.get("species") or "DF-L"
    sg = sg_factor(species)
    k = SPACINGS.index(spacing)
    vn_tab, cub = row["vn"][k], 1.0
    Ga = row["osb" if panel == "OSB" else "ply"][k]
    if not blocked:
        if spacing != 6:
            raise DesignError("Unblocked wood structural panel shear walls are limited to 6 in edge nail spacing.")
        fs = int(num(m.get("field_spacing"), "Field nail spacing", 6, 12, default=12))
        if fs not in CUB:
            raise DesignError("Field nail spacing must be 6 or 12 in.")
        cub = CUB[fs][stud]
        out["notes"].append(f"Unblocked: capacity = Cub × the blocked value for 6 in nailing and studs at 24 in; "
                            f"Cub = {cub:g} for studs at {stud} in and {fs} in field nailing. Height limited to 16 ft; "
                            "deflection uses v/Cub.")
    elif thick in ("3/8", "7/16") and nail == "8d" and stud <= 16:
        inc = WSP[(grade, "15/32", "8d")]["vn"][k]
        out["notes"].append(f"Studs at {stud} in o.c.: vn increased from {vn_tab} to the 15/32 in value of {inc} plf "
                            "(Table 4.3A footnote for 3/8 and 7/16 in panels). Ga is not increased.")
        vn_tab = inc
    vn1 = vn_tab * sg * cub
    n = 2 if sides == "two" else 1
    vn_w = vn_s = vn1 * n
    if sides == "gyp":
        gb = bool(m.get("gyp_blocked", False)) and stud <= 16
        g = gyp(7, gb)
        vn_w = vn1 + g
        out.update(vn_gyp=g, gyp_max_ar=2.0 if gb else 1.5)
        out["notes"].append(f"{'Blocked' if gb else 'Unblocked'} gypsum wallboard on the opposite face adds {g} plf for wind "
                            f"only, on segments with h/bs of {out['gyp_max_ar']:g} or less; for seismic the faces "
                            "are not additive and the wood structural panel face is used alone (SDPWS 4.3.3.3.2).")
    if sides == "two":
        out["notes"].append("Same sheathing and nailing on both faces: vn and Ga are doubled (SDPWS 4.3.3.3.1). "
                            + ("Offset panel joints on the two faces to different framing members, or use 3x framing "
                               "with staggered nailing at adjoining panel edges." if spacing < 6 else ""))
    out.update(vn_wind=vn_w, vn_seismic=vn_s, vn_table=vn_tab, vn_side=vn1, Ga=Ga * n * cub, Ga_table=Ga, sg=sg, cub=cub,
               max_ar=3.5 if blocked else 2.0, grade=grade, thickness=thick, nail=nail, panel=panel, species=species,
               label=f"{thick} in {grade} {panel}{' both sides' if sides == 'two' else ''}, {nail} at {spacing} in o.c. edges"
                     f"{'' if blocked else ', unblocked'}",
               ref="SDPWS-2021 Table 4.3A")
    return out


# ---------------------------------------------------------------- anchor bolts (NDS 12.3)
def bolt_Z(D, ts, G, lm=6.0, Fem=FE_CONCRETE, Fyb=FYB_BOLT):
    """Reference lateral design value Z (lb) of one anchor bolt in single shear, wood sill plate
    (side member, loaded parallel to grain) to concrete (main member), by the yield limit
    equations of NDS Table 12.3.1A with the reduction terms Rd of Table 12.3.1B (Kθ = 1)."""
    Fes = 11200.0 * G                                   # NDS Table 12.3.3, parallel to grain
    Re, Rt = Fem / Fes, lm / ts
    k1 = (math.sqrt(Re + 2 * Re ** 2 * (1 + Rt + Rt ** 2) + Rt ** 2 * Re ** 3) - Re * (1 + Rt)) / (1 + Re)
    k2 = -1 + math.sqrt(2 * (1 + Re) + 2 * Fyb * (1 + 2 * Re) * D ** 2 / (3 * Fem * lm ** 2))
    k3 = -1 + math.sqrt(2 * (1 + Re) / Re + 2 * Fyb * (2 + Re) * D ** 2 / (3 * Fem * ts ** 2))
    modes = {
        "Im": D * lm * Fem / 4.0,
        "Is": D * ts * Fes / 4.0,
        "II": k1 * D * ts * Fes / 3.6,
        "IIIm": k2 * D * lm * Fem / ((1 + 2 * Re) * 3.2),
        "IIIs": k3 * D * ts * Fem / ((2 + Re) * 3.2),
        "IV": D ** 2 / 3.2 * math.sqrt(2 * Fem * Fyb / (3 * (1 + Re))),
    }
    gov = min(modes, key=modes.get)
    return {"Z": modes[gov], "mode": gov, "modes": modes, "Fes": Fes, "Fem": Fem, "Re": Re, "Rt": Rt}


# ---------------------------------------------------------------- segments
def _segments(m, L, h, max_ar):
    raw = m.get("segments")
    if not raw:
        raw = [{"b": L}]
    segs = []
    for i, s in enumerate(raw):
        if not isinstance(s, dict):
            s = {"b": s}
        if s.get("b") in (None, ""):
            continue
        b = num(s.get("b"), f"Segment {i + 1} length", 0.5, 200)
        x = s.get("x")
        segs.append({"b": b, "x": None if x in (None, "") else num(x, f"Segment {i + 1} start", 0, 500)})
    if not segs:
        raise DesignError("Give at least one full-height segment.")
    total = sum(s["b"] for s in segs)
    if total > L + 1e-6:
        raise DesignError(f"The segments add up to {total:g} ft, more than the wall length of {L:g} ft.")
    if any(s["x"] is None for s in segs):          # spread the openings evenly between the segments
        gap = (L - total) / (len(segs) - 1) if len(segs) > 1 else 0.0
        x = 0.0
        for s in segs:
            s["x"] = x
            x += s["b"] + gap
    segs.sort(key=lambda s: s["x"])
    for a, c in zip(segs, segs[1:]):
        if a["x"] + a["b"] > c["x"] + 1e-6:
            raise DesignError("Segments overlap; check the start positions.")
    if segs[-1]["x"] + segs[-1]["b"] > L + 1e-6:
        raise DesignError("A segment extends past the end of the wall.")
    for i, s in enumerate(segs):
        s["id"] = i + 1
        s["ar"] = h / s["b"]
        s["active"] = s["ar"] <= max_ar + 1e-9
    return segs


def _delta(F, b, h, EA, Ga, resist, hd_defl, hd_cap):
    """SDPWS Eq. 4.3-1 for one segment carrying shear F (lb): returns (total, bending, shear, holdown, Δa, T)."""
    v = F / b
    T = max(v * h - resist, 0.0)
    if hd_cap > 0:
        da = hd_defl * T / hd_cap
    else:
        da = hd_defl if T > 0 else 0.0
    d_b = 8 * v * h ** 3 / (EA * b)
    d_s = v * h / (1000 * Ga)
    d_a = h * da / b
    return d_b + d_s + d_a, d_b, d_s, d_a, da, T


def _distribute(V, segs, h, method, factors, EA, Ga, resist, hd_defl, hd_cap):
    """Shear (lb) to each active segment. 'capacity': in proportion to bs × aspect factor.
    'deflection': equal deflection of all segments by Eq. 4.3-1 (bisection)."""
    act = [s for s in segs if s["active"]]
    if method == "capacity" or Ga is None or len(act) == 1:
        tot = sum(s["b"] * f for s, f in zip(act, factors))
        return [V * s["b"] * f / tot for s, f in zip(act, factors)]

    def force_at(s, r, delta):          # shear that produces this deflection in the segment
        lo, hi = 0.0, max(V, 1.0)
        for _ in range(60):
            mid = (lo + hi) / 2
            if _delta(mid, s["b"], h, EA, Ga, r, hd_defl, hd_cap)[0] < delta:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2

    lo, hi = 0.0, max(_delta(V, s["b"], h, EA, Ga, r, hd_defl, hd_cap)[0] for s, r in zip(act, resist))
    for _ in range(60):
        mid = (lo + hi) / 2
        if sum(force_at(s, r, mid) for s, r in zip(act, resist)) < V:
            lo = mid
        else:
            hi = mid
    F = [force_at(s, r, (lo + hi) / 2) for s, r in zip(act, resist)]
    k = V / sum(F) if sum(F) > 0 else 0.0
    return [f * k for f in F]


# ---------------------------------------------------------------- analysis
def analyze(model: dict) -> dict:
    m = model or {}
    steps = Steps()
    L = num(m.get("length"), "Wall length", 2, 300, default=24)
    h = num(m.get("height"), "Wall height", 4, 30, default=9)
    Vw = num(m.get("V_wind"), "Wind shear", 0, 1e7, default=0)
    Ve = num(m.get("V_seismic"), "Seismic shear", 0, 1e7, default=0)
    if Vw <= 0 and Ve <= 0:
        raise DesignError("Enter a wind or seismic story shear on the wall line.")
    sh = sheathing(m)
    if not sh["blocked"] and sh["material"] == "wsp" and h > 16 + 1e-9:
        raise DesignError("Unblocked wood structural panel shear walls are limited to 16 ft in height.")
    method = m.get("method") or "capacity"
    if method not in ("capacity", "deflection"):
        raise DesignError("Distribution method must be 'capacity' or 'deflection'.")
    segs = _segments(m, L, h, sh["max_ar"])
    act = [s for s in segs if s["active"]]
    if not act:
        raise DesignError(f"No segment meets the maximum aspect ratio of {sh['max_ar']:g}:1 for this sheathing.")
    Ga = sh["Ga"]
    if Ga is None:
        method = "capacity"
    wsp = sh["material"] == "wsp"
    for s in segs:
        s["factor"] = aspect_factor(h, s["b"], method) if (wsp and s["active"]) else 1.0
    fac = [s["factor"] for s in act]
    sum_b = sum(s["b"] for s in act)
    sum_eff = sum(s["b"] * s["factor"] for s in act)

    # gravity on the wall and chords
    SDS = num(m.get("SDS"), "SDS", 0, 4, default=1.0)
    wD = num(m.get("w_dead"), "Dead load on wall", 0, 1e5, default=0) + num(m.get("wall_psf"), "Wall weight", 0, 200, default=10) * h
    wL = num(m.get("w_live"), "Live load on wall", 0, 1e5, default=0)
    wR = num(m.get("w_roof"), "Roof load on wall", 0, 1e5, default=0)
    roof_type = m.get("roof_type") or "S"
    if roof_type not in ("S", "Lr"):
        raise DesignError("Roof load type must be S or Lr.")
    trib = num(m.get("chord_trib"), "Chord tributary length", 0, 20, default=1.33)
    chord = woodcolumn.member_from_spec({"member": m.get("chord") or "(2) 2x6 DF-L No.2"})
    EA = chord["ref"]["E"] * chord["A"]
    hd_cap = num(m.get("holdown_cap"), "Holdown capacity", 0, 1e6, default=0)
    hd_defl = num(m.get("holdown_defl"), "Holdown deflection", 0, 2, default=0.125)

    cases = {}
    for lc, V in (("wind", Vw), ("seismic", Ve)):
        if V <= 0:
            continue
        fD_up = 0.6 if lc == "wind" else 0.6 - 0.14 * SDS                      # ASCE 7-22 2.4.1 (7), 2.4.5 (10)
        resist = [fD_up * wD * s["b"] / 2 for s in act]
        V_asd = ASD_LOAD[lc] * V
        F = _distribute(V_asd, segs, h, method, fac, EA, Ga, resist, hd_defl, hd_cap)
        vn = sh["vn_" + lc]
        rows = []
        for s, f, Fi, r in zip(act, fac, F, resist):
            v = Fi / s["b"]
            T = v * h
            PD, PL, PR = wD * trib, wL * trib, wR * trib
            if lc == "wind":
                rf = 0.75 if roof_type == "Lr" else 0.525
                C = max(T + PD, 0.75 * T + PD + 0.75 * PL + rf * PR)           # 2.4.1 (5), (6)
            else:
                C = max(T + (1 + 0.14 * SDS) * PD,                             # 2.4.5 (8), (9)
                        0.75 * T + (1 + 0.105 * SDS) * PD + 0.75 * PL + (0.1 * PR if roof_type == "S" else 0.0))
            vn_s = vn
            if lc == "wind" and sh.get("vn_gyp") and s["ar"] > sh["gyp_max_ar"] + 1e-9:
                vn_s = vn - sh["vn_gyp"]                                       # gypsum face not counted on a narrow segment
            rows.append({"id": s["id"], "b": s["b"], "ar": s["ar"], "factor": f, "F": Fi, "v": v,
                         "v_allow": vn_s * f / OMEGA[lc], "vu": v / ASD_LOAD[lc], "phi_vn": PHI[lc] * vn_s * f,
                         "T_gross": T, "resist": r, "T_net": max(T - r, 0.0), "C": C})
        for r in rows:
            r["dcr"] = r["v"] / r["v_allow"]
        # deflection: seismic at strength level, wind at ASD level
        defl = None
        if Ga is not None:
            lvl = 1.0 if lc == "seismic" else ASD_LOAD[lc]
            fD_d = (0.9 - 0.2 * SDS) if lc == "seismic" else 0.6               # 2.3.6 (7) / 2.4.1 (7)
            res_d = [fD_d * wD * s["b"] / 2 for s in act]
            Fd = _distribute(lvl * V, segs, h, method, fac, EA, Ga, res_d, hd_defl, hd_cap)
            defl = []
            for s, Fi, r in zip(act, Fd, res_d):
                tot, d_b, d_s, d_a, da, T = _delta(Fi, s["b"], h, EA, Ga, r, hd_defl, hd_cap)
                defl.append({"id": s["id"], "v": Fi / s["b"], "total": tot, "bending": d_b, "shear": d_s,
                             "holdown": d_a, "da": da, "T": T})
        cases[lc] = {"V": V, "V_asd": V_asd, "vn": vn, "v_avg": V_asd / sum_b, "segments": rows,
                     "capacity_asd": sum(r["v_allow"] * r["b"] for r in rows),
                     "capacity_lrfd": sum(r["phi_vn"] * r["b"] for r in rows), "deflection": defl,
                     "delta": max(d["total"] for d in defl) if defl else None}

    # ------------------------------------------------------------ checks
    checks, notes = [], list(sh["notes"])

    def add(c, cat):
        c["cat"] = cat
        checks.append(c)

    for s in act:
        add(limit(f"Aspect ratio h/bs, segment {s['id']}", s["ar"], sh["max_ar"], ref="SDPWS-2021 4.3.3 (aspect ratios)",
                  kind="max", note=f"capacity factor {s['factor']:.3f}" if s["factor"] < 1 else ""), "shear")
    for s in segs:
        if not s["active"]:
            notes.append(f"Segment {s['id']} ({s['b']:g} ft, h/bs = {s['ar']:.2f}) exceeds the {sh['max_ar']:g}:1 limit "
                         "and is ignored as a shear wall.")
    lrfd = []
    for lc, cs in cases.items():
        g = max(cs["segments"], key=lambda r: r["dcr"])
        tag = f"{ASD_LOAD[lc]:g}{'W' if lc == 'wind' else 'E'}"
        add(check(f"Unit shear, {lc} ({tag}), segment {g['id']}", g["v"], g["v_allow"],
                  ref=f"{sh['ref']}; SDPWS-2021 4.1.4 (vn/{OMEGA[lc]:g})", unit="plf",
                  note=f"vn = {cs['vn']:.0f} plf" + (f" × {g['factor']:.3f}" if g["factor"] < 1 else "")), "shear")
        gl = max(cs["segments"], key=lambda r: r["vu"] / r["phi_vn"])
        lrfd.append({"case": lc, "vu": gl["vu"], "phi_vn": gl["phi_vn"], "dcr": gl["vu"] / gl["phi_vn"],
                     "ok": gl["vu"] <= gl["phi_vn"] * (1 + 1e-9), "phi": PHI[lc]})
    # chords, holdowns
    Tmax = max((r["T_net"], lc, r["id"]) for lc, cs in cases.items() for r in cs["segments"])
    Cmax = max((r["C"], lc, r["id"]) for lc, cs in cases.items() for r in cs["segments"])
    ccap = woodcolumn.axial_capacity(chord, h * 12, 0.0, cd=1.6)
    add(check(f"Chord compression ({Cmax[1]}, segment {Cmax[2]})", Cmax[0], ccap["P_allow"], ref="SDPWS 4.3.6.1.1; NDS 3.7.1",
              unit="lb", note=f"{chord['name']}, le = {h:g} ft about x, braced by sheathing about y; CD = 1.6, "
                              f"CP = {ccap['CP']:.3f}"), "chord")
    sill_sp = m.get("sill_species") or "DF-L"
    brg = woodcolumn.plate_bearing(chord["b"], chord["d"], sill_sp, near_end=bool(m.get("chord_at_end", True)))
    add(check(f"Chord bearing on {sill_sp} sill plate", Cmax[0], brg["P"], ref="NDS 3.10.2, Eq. 3.10-2", unit="lb",
              note=f"Fc⊥' = {brg['Fcp']:.0f} psi, Cb = {brg['Cb']:.3f}, area {brg['area']:.2f} in²"), "chord")
    if Tmax[0] > 0:
        Ft_p = woodcolumn.Section(chord).tension(1.6)
        add(check(f"Chord tension ({Tmax[1]}, segment {Tmax[2]})", Tmax[0], Ft_p * chord["A"], ref="NDS 3.8.1", unit="lb",
                  note="gross area; deduct holdown bolt holes for the net section"), "chord")
        if hd_cap > 0:
            add(check(f"Holdown ({Tmax[1]}, segment {Tmax[2]})", Tmax[0], hd_cap, ref="SDPWS 4.3.6.4.2", unit="lb",
                      note="net uplift = v·h − dead load resisting moment / bs"), "holdown")
        else:
            notes.append(f"Net chord uplift is {Tmax[0]:,.0f} lb; no holdown capacity was entered, so the holdown is not checked.")
    else:
        notes.append("Dead load offsets the overturning tension in every segment: no net holdown force by calculation.")
    # drift
    Cd = num(m.get("Cd"), "Cd", 1, 8, default=4.0)
    Ie = num(m.get("Ie"), "Ie", 1, 1.5, default=1.0)
    dr = num(m.get("drift_limit"), "Drift limit", 0.005, 0.05, default=0.025)
    drift = None
    if "seismic" in cases and cases["seismic"]["delta"] is not None:
        dxe = cases["seismic"]["delta"]
        drift = {"dxe": dxe, "dx": Cd * dxe / Ie, "allow": dr * h * 12}
        add(check("Seismic story drift, Cd·δxe/Ie", drift["dx"], drift["allow"], ref="ASCE 7-22 12.8.6, Table 12.12-1; SDPWS Eq. 4.3-1",
                  unit="in", note=f"δxe = {dxe:.3f} in at strength-level forces; limit {dr:g}·hsx"), "drift")
    # anchor bolts
    bolt = str(m.get("bolt") or "5/8")
    sill = m.get("sill") or "2x"
    if bolt not in BOLTS or sill not in SILL or sill_sp not in SPECIES_G:
        raise DesignError("Anchor bolts: diameter 1/2 or 5/8 in, sill 2x or 3x, sill species DF-L, Hem-Fir, SPF or Southern Pine.")
    bz = bolt_Z(BOLTS[bolt], SILL[sill], SPECIES_G[sill_sp])
    Zp = bz["Z"] * 1.6
    s_bolt = num(m.get("bolt_spacing"), "Anchor bolt spacing", 6, 96, default=48)
    v_sill = max(r["v"] for cs in cases.values() for r in cs["segments"])
    s_req = min(72.0, Zp / v_sill * 12) if v_sill > 0 else 72.0
    add(check(f"Anchor bolts, {bolt} in at {s_bolt:g} in o.c.", v_sill * s_bolt / 12, Zp, ref="NDS Table 12.3.1A (Z' = Z·CD)",
              unit="lb", note=f"Z = {bz['Z']:.0f} lb (mode {bz['mode']}), CD = 1.6; required spacing {s_req:.0f} in"), "anchor")
    add(limit("Anchor bolt spacing", s_bolt, 72, ref="IBC 2308.3.1 (6 ft max.)", unit="in", kind="max"), "anchor")
    # 3x framing at adjoining panel edges
    reasons = []
    if wsp:
        if sh["spacing"] <= 2:
            reasons.append("panel edge nailing at 2 in o.c.")
        if sh["nail"] == "10d" and sh["spacing"] <= 3:
            reasons.append("10d nails (penetration over 1-1/2 in) at 3 in o.c. or less")
        if bool(m.get("sdc_def", True)) and "seismic" in cases and sh["vn_side"] > 980:
            reasons.append(f"nominal unit shear capacity {sh['vn_side']:.0f} plf per face exceeds 980 plf in SDC D, E or F")
        add(limit("Framing at adjoining panel edges (nominal thickness)", 3 if m.get("framing_3x") else 2, 3 if reasons else 2,
                  ref="SDPWS 4.3.7.1", unit="in", kind="min",
                  note=("3x framing with staggered nailing required: " + "; ".join(reasons)) if reasons else "2x framing permitted"),
            "framing")
    sm = summarize(checks)

    # ------------------------------------------------------------ steps
    steps.head("Sheathing")
    steps.add(sh["label"], sh["vn_table"], "plf", expr="tabulated nominal unit shear capacity vn", ref=sh["ref"])
    if wsp:
        if sh["sg"] < 1:
            steps.add(f"Specific gravity factor 1 − (0.5 − G), {sh['species']}", sh["sg"], "", ref="Table 4.3A footnote")
        if sh["cub"] < 1:
            steps.add("Unblocked factor Cub", sh["cub"], "", ref="SDPWS 4.3.3.2 (unblocked)")
        steps.add("Ga", Ga, "kips/in", expr=f"table {sh['Ga_table']:g}" + (" × 2 faces" if sh["sides"] == "two" else "")
                  + (f" × Cub {sh['cub']:g}" if sh["cub"] < 1 else ""))
    steps.add("Full-height segments Σbs", sum_b, "ft", expr=" + ".join(f"{s['b']:g}" for s in act))
    if sum_eff < sum_b - 1e-9:
        steps.add("Σ(bs × aspect factor)", sum_eff, "ft",
                  expr="2bs/h for h/bs > 2" if method == "capacity" else "1.25 − 0.125h/bs for h/bs > 2")
    for lc, cs in cases.items():
        g = max(cs["segments"], key=lambda r: r["dcr"])
        steps.head(f"{lc.capitalize()} shear")
        steps.add(f"V (ASD) = {ASD_LOAD[lc]:g} × {cs['V']:,.0f}", cs["V_asd"], "lb", ref="ASCE 7-22 2.4")
        steps.add("vn", cs["vn"], "plf")
        steps.add(f"Allowable v = vn/{OMEGA[lc]:g}", cs["vn"] / OMEGA[lc], "plf", ref="SDPWS-2021 4.1.4")
        steps.add(f"Unit shear, segment {g['id']}", g["v"], "plf",
                  expr=f"F = {g['F']:,.0f} lb on {g['b']:g} ft" + (f"; capacity × {g['factor']:.3f}" if g["factor"] < 1 else ""))
        steps.add("Wall capacity (ASD)", cs["capacity_asd"], "lb")
        steps.add(f"LRFD: φD·vn = {PHI[lc]:g}·vn", PHI[lc] * cs["vn"], "plf", expr=f"wall φVn = {cs['capacity_lrfd']:,.0f} lb ≥ Vu = {cs['V']:,.0f} lb")
        steps.add(f"Chord force T = C = v·h, segment {g['id']}", g["T_gross"], "lb", ref="SDPWS 4.3.6.1.1")
        steps.add("Dead load resisting", g["resist"], "lb",
                  expr=f"{'0.6' if lc == 'wind' else f'(0.6 − 0.14·{SDS:g})'}·wD·bs/2, wD = {wD:,.0f} plf")
        steps.add("Net uplift", g["T_net"], "lb")
        steps.add("Chord compression incl. gravity", g["C"], "lb")
        if cs["deflection"]:
            d = max(cs["deflection"], key=lambda r: r["total"])
            lv = "strength-level" if lc == "seismic" else "ASD"
            steps.add(f"Deflection at {lv} v, segment {d['id']}", d["v"], "plf")
            steps.add("Bending 8vh³/(E·A·b)", d["bending"], "in", expr=f"E·A = {EA:,.0f} lb", ref="SDPWS Eq. 4.3-1")
            steps.add("Shear v·h/(1000·Ga)", d["shear"], "in")
            steps.add("Holdown h·Δa/b", d["holdown"], "in", expr=f"Δa = {d['da']:.3f} in at T = {d['T']:,.0f} lb")
            steps.add("δsw", d["total"], "in")
    steps.head("Anchor bolts")
    steps.add("Fes = 11200·G, Fem (concrete)", f"{bz['Fes']:.0f}, {bz['Fem']:.0f}", "psi", ref="NDS Table 12.3.3")
    for k, v in bz["modes"].items():
        steps.add(f"Z, mode {k}", v, "lb", ref="NDS Table 12.3.1A")
    steps.add("Z' = Z·CD (CD = 1.6)", Zp, "lb", expr=f"mode {bz['mode']} governs")
    steps.add("Required spacing = Z'/v", s_req, "in", expr=f"v = {v_sill:.0f} plf, 72 in maximum")

    notes = [
        "Segmented shear wall: each full-height segment has a holdown at each end; openings and walls above/below "
        "openings are ignored. Collectors (drag struts) must deliver the shear to each segment and are not designed here.",
        ("Shear is distributed in proportion to the segment shear capacities, with the 2bs/h factor on segments with "
         "h/bs > 2 (SDPWS-2021 4.3.3.4.1 Exception)." if method == "capacity" else
         "Shear is distributed for equal deflection of all segments by Eq. 4.3-1 (SDPWS-2021 4.3.3.4.1), with the "
         "1.25 − 0.125h/bs factor on the capacity of segments with h/bs > 2."),
        "Story shears are strength level: 0.6W and 0.7E for ASD. The seismic shear should already include ρ; "
        "overstrength is not applied.",
        "Chord forces T = C = v·h act at the segment ends; dead load resists uplift with 0.6D (wind) or "
        "(0.6 − 0.14·SDS)D (seismic). Chord gravity load uses the tributary length entered.",
        "Deflection: SDPWS Eq. 4.3-1 with E·A of the chord, tabulated Ga, and holdown elongation scaled linearly from "
        "the deflection at its allowable load. Seismic deflection uses strength-level forces; wind uses 0.6W.",
        "Anchor bolts: NDS yield limit equations, sill plate loaded parallel to grain, concrete dowel bearing strength "
        "7,500 psi with 6 in embedment (basis of NDS Table 12E), CD = 1.6, CM = Ct = Cg = CΔ = 1. Concrete anchorage "
        "(ACI 318 Chapter 17) and the 3 × 3 × 0.229 in plate washers of SDPWS 4.3.6.4.3 are not checked.",
        "SDPWS section and table numbers follow the 2021 edition; the 980 plf trigger for 3x framing is the 2021-format "
        "equivalent of the earlier 700 plf seismic value. Confirm table values against the adopted edition.",
    ] + notes
    return {
        "ok": sm["ok"], "max_dcr": sm["max_dcr"], "governing": sm["governing"], "checks": checks,
        "steps": steps.list(), "notes": notes, "lrfd": lrfd,
        "length": L, "height": h, "method": method, "sum_b": sum_b, "sum_eff": sum_eff,
        "segments": [{k: s[k] for k in ("id", "x", "b", "ar", "active", "factor")} for s in segs],
        "sheathing": {k: sh.get(k) for k in ("label", "vn_table", "vn_wind", "vn_seismic", "vn_side", "Ga", "sg", "cub", "max_ar", "ref")},
        "cases": cases, "chord": {"name": chord["name"], "A": chord["A"], "E": chord["ref"]["E"], "P_allow": ccap["P_allow"],
                                  "bearing": brg["P"]},
        "T_max": Tmax[0], "C_max": Cmax[0], "drift": drift,
        "anchor": {"Z": bz["Z"], "Zp": Zp, "mode": bz["mode"], "modes": bz["modes"], "s_req": s_req, "v": v_sill,
                   "bolt": bolt, "spacing": s_bolt},
        "framing_3x": {"required": bool(reasons), "reasons": reasons},
    }


def design(model: dict, count=6):
    """Lightest sheathing and nailing that satisfies the shear and drift checks: fewer faces first,
    then wider nail spacing, thinner panel, smaller nail."""
    m = dict(model or {})
    m["material"] = "wsp"
    order = {"6d": 0, "8d": 1, "10d": 2}
    cands = []
    for sides in ("one", "two"):
        for sp in SPACINGS:
            for (grade, thick, nail) in WSP:
                cands.append(((sides == "two", 12 / sp, THICK_IN[thick], order[nail], grade == "Structural I"),
                              {"sides": sides, "spacing": sp, "grade": grade, "thickness": thick, "nail": nail}))
    out = []
    for _, c in sorted(cands, key=lambda t: t[0]):
        try:
            r = analyze(dict(m, **c))
        except DesignError:
            continue
        key = [k for k in r["checks"] if k["cat"] in ("shear", "drift")]
        if all(k["ok"] for k in key):
            out.append(dict(c, label=r["sheathing"]["label"], vn=r["sheathing"]["vn_seismic"],
                            max_dcr=round(max(k["dcr"] for k in key if k["dcr"] is not None), 3),
                            needs_3x=r["framing_3x"]["required"], bolt_spacing=math.floor(r["anchor"]["s_req"])))
            if len(out) >= count:
                break
    return out


def options():
    """Choices for the UI."""
    combos = {}
    for (g, t, n) in WSP:
        combos.setdefault(g, {}).setdefault(t, []).append(n)
    return {"wsp": combos, "spacings": list(SPACINGS), "species": list(SPECIES_G), "bolts": list(BOLTS), "sills": list(SILL),
            "chords": [c["name"] for c in woodcolumn.catalog(("sawn", "timber")) if c["d"] in (3.5, 5.5, 7.25, 7.5)
                       and (c["plies"] >= 2 or c["b"] >= 3.5)]}
