"""Wood columns, studs and posts per the AWC NDS (2018/2024), allowable stress design,
with ASCE 7-22 Section 2.4 combinations. Units: lb, in, psi (lengths entered in ft).

Members
  Dimension lumber studs and posts, 2x and 4x (NDS Supplement Table 4A): Douglas Fir-Larch
    Select Structural / No.1 / No.2 / Stud, Hem-Fir No.2, Spruce-Pine-Fir No.1/No.2.
    Multi-ply built-up columns use the Kf factor of NDS 15.3.
  Posts & Timbers, DF-L (Table 4D): 6x6 … 12x12.
  Glued laminated timber, axial combinations 2 (L2) and 3 (L2D) DF (Table 5B), 4 or more
    laminations, depth to 15 in.
  Generic structural composite lumber columns: 2.0E LVL and 2.2E PSL (typical published
    values, not a product listing).

Axes: d is the dimension for bending about the x axis (normally perpendicular to the wall),
b the dimension for bending about the y axis (along the wall). Built-up plies are
side by side along b.

model = {
  "member": "4x6 DF-L No.2",          # catalog name, or custom: true with kind/grade/b/d/plies
  "height": 10,                        # ft, also the span for lateral load
  "lx": 10, "ly": 0,                   # unbraced length for buckling about x / y (ft); 0 = braced
  "Kex": 1.0, "Key": 1.0, "lu": None,  # lu: unbraced length of the compression edge (ft)
  "P": {"D": 2000, "L": 3000, "S": 0, "Lr": 0, "W": 0, "E": 0},    # lb, + compression
  "ex": 0, "ey": 0,                    # eccentricity of the axial load (in) causing Mx / My
  "wx_psf": 0, "trib_in": 16, "wx_plf": 0, "wx_type": "W",         # lateral load, bending about x
  "wy_plf": 0, "wy_type": "W", "Mx": 0, "Mx_type": "D", "My": 0, "My_type": "D",   # lb-ft
  "wet": false, "temp": "normal", "repetitive": false, "builtup": "nailed",
  "plate": "DF-L" | "none", "plate_end": false, "plate_width": None,
  "self_weight": true, "SDS": 1.0, "rho": 1.0, "defl_limit": 240
}
"""
from __future__ import annotations

import math

from . import wood
from .combos import service_combos
from .common import DesignError, num, check, limit, summarize, Steps, frac

CD = wood.CD
INF = float("inf")

# ---------------------------------------------------------------- reference values (psi)
# NDS Supplement Table 4A, visually graded dimension lumber 2"-4" thick. Fb, Fv, Fc⊥, E, Emin of
# the DF-L grades come from wood.SAWN; Ft and Fc are added here.
SAWN = {
    "DF-L Select Structural": dict(wood.SAWN["DF-L Select Structural"], Ft=1000, Fc=1700, G=0.50),
    "DF-L No.1": dict(wood.SAWN["DF-L No.1"], Ft=675, Fc=1500, G=0.50),
    "DF-L No.2": dict(wood.SAWN["DF-L No.2"], Ft=575, Fc=1350, G=0.50),
    "DF-L Stud": {"Fb": 700, "Ft": 450, "Fv": 180, "Fc_perp": 625, "Fc": 850, "E": 1.4e6, "Emin": 510000,
                  "G": 0.50, "stud": True},
    "Hem-Fir No.2": {"Fb": 850, "Ft": 525, "Fv": 150, "Fc_perp": 405, "Fc": 1300, "E": 1.3e6, "Emin": 470000, "G": 0.43},
    "SPF No.1/No.2": {"Fb": 875, "Ft": 450, "Fv": 135, "Fc_perp": 425, "Fc": 1150, "E": 1.4e6, "Emin": 510000, "G": 0.42},
}
# NDS Supplement Table 4D, DF-L Posts and Timbers (5x5 and larger, width ≤ thickness + 2 in)
TIMBER = {
    "DF-L Select Structural P&T": {"Fb": 1500, "Ft": 1000, "Fv": 170, "Fc_perp": 625, "Fc": 1150, "E": 1.6e6, "Emin": 580000, "G": 0.50},
    "DF-L No.1 P&T": {"Fb": 1200, "Ft": 825, "Fv": 170, "Fc_perp": 625, "Fc": 1000, "E": 1.6e6, "Emin": 580000, "G": 0.50},
    "DF-L No.2 P&T": {"Fb": 750, "Ft": 475, "Fv": 170, "Fc_perp": 625, "Fc": 700, "E": 1.3e6, "Emin": 470000, "G": 0.50},
}
# NDS Supplement Table 5B, members stressed primarily in axial tension or compression, Douglas Fir,
# values for 4 or more laminations (Fbx without special tension laminations, depth to 15 in).
GLULAM = {
    "Comb. 2 DF (L2)": {"Fbx": 1700, "Fby": 1800, "Ft": 1250, "Fv": 265, "Fc_perp": 560, "Fc": 1950, "E": 1.6e6,
                        "Emin": 850000, "G": 0.50},
    "Comb. 3 DF (L2D)": {"Fbx": 2000, "Fby": 2100, "Ft": 1450, "Fv": 265, "Fc_perp": 650, "Fc": 2300, "E": 1.9e6,
                         "Emin": 1000000, "G": 0.50},
}
# Generic SCL: bending, shear, bearing and stiffness from wood.SCL plus typical published Fc and Ft.
SCL = {
    "2.0E LVL": dict(wood.SCL["2.0E LVL"], Fc=2510, Ft=1555, G=0.50),
    "2.2E PSL": dict(wood.SCL["2.2E PSL"], Fc=2900, Ft=2025, G=0.50),
}
GRADES = {"sawn": SAWN, "timber": TIMBER, "glulam": GLULAM, "lvl": {"2.0E LVL": SCL["2.0E LVL"]},
          "psl": {"2.2E PSL": SCL["2.2E PSL"]}}
# economy order used by design() when two grades give the same size
_GRADE_ORDER = ["DF-L Stud", "DF-L No.2", "Hem-Fir No.2", "SPF No.1/No.2", "DF-L No.1", "DF-L Select Structural",
                "DF-L No.2 P&T", "DF-L No.1 P&T", "DF-L Select Structural P&T", "Comb. 2 DF (L2)", "Comb. 3 DF (L2D)"]
KIND_LABEL = {"sawn": "Dimension lumber", "timber": "Posts & Timbers", "glulam": "Glulam", "lvl": "LVL (generic)",
              "psl": "PSL (generic)"}
C_COL = {"sawn": 0.8, "timber": 0.8, "glulam": 0.9, "lvl": 0.9, "psl": 0.9}      # NDS 3.7.1.5
KF = {"nailed": 0.6, "bolted": 0.75}                                              # NDS 15.3.2

# Compression perpendicular to grain of bearing plates (Table 4A) and specific gravity (Table 12.3.3A)
PLATE = {"DF-L": {"Fc_perp": 625, "G": 0.50}, "Hem-Fir": {"Fc_perp": 405, "G": 0.43},
         "SPF": {"Fc_perp": 425, "G": 0.42}, "Southern Pine": {"Fc_perp": 565, "G": 0.55}}

# Table 4A size factors by nominal width: Fb for 2-3 in and 4 in thick, Ft, Fc
_CF_FB = wood._CF_2_3
_CF_FB4 = wood._CF_4
_CF_FC = {4: 1.15, 5: 1.1, 6: 1.1, 8: 1.05, 10: 1.0, 12: 1.0, 14: 0.9, 16: 0.9}
# Table 4A flat use factors by nominal width: 2-3 in thick, 4 in thick
_CFU = {4: (1.1, 1.0), 5: (1.1, 1.05), 6: (1.15, 1.05), 8: (1.15, 1.05), 10: (1.2, 1.1), 12: (1.2, 1.1),
        14: (1.2, 1.1), 16: (1.2, 1.1)}
DRESSED = wood.DRESSED
DRESSED_TIMBER = wood.DRESSED_TIMBER
DENSITY = wood.DENSITY
TEMPS = {"normal": "T ≤ 100°F", "100-125": "100°F < T ≤ 125°F", "125-150": "125°F < T ≤ 150°F"}


def _nominal(x):
    """Nominal size (in) of a dressed dimension-lumber dimension."""
    return min(DRESSED, key=lambda n: abs(DRESSED[n] - x))


def _pre(plies):
    return f"({plies}) " if plies > 1 else ""


# ---------------------------------------------------------------- catalog
def _finish(mem):
    ref = mem["ref"]
    mem.setdefault("plies", 1)
    mem.setdefault("t", mem["b"] / mem["plies"])
    mem["A"] = mem["b"] * mem["d"]
    mem["plf"] = ref.get("pcf", DENSITY) * mem["A"] / 144
    return mem


def catalog(kinds=None):
    """Candidate column members: name, kind, b, d, plies, grade, reference values."""
    kinds = set(kinds or KIND_LABEL)
    out = []
    if "sawn" in kinds:
        for g, ref in SAWN.items():
            for nom in (4, 6, 8, 10, 12):
                if ref.get("stud") and nom > 6:
                    continue                      # Stud grade: 2x4 and 2x6 (wider uses No.3 values)
                for plies in (1, 2, 3, 4):
                    out.append({"kind": "sawn", "name": f"{_pre(plies)}2x{nom} {g}", "b": 1.5 * plies, "d": DRESSED[nom],
                                "plies": plies, "t": 1.5, "grade": g, "ref": ref})
            if ref.get("stud"):
                continue
            for nom in (4, 6, 8, 10, 12):
                out.append({"kind": "sawn", "name": f"4x{nom} {g}", "b": 3.5, "d": DRESSED[nom], "grade": g, "ref": ref})
    if "timber" in kinds:
        for g, ref in TIMBER.items():
            for bn, dn in ((6, 6), (6, 8), (8, 8), (8, 10), (10, 10), (10, 12), (12, 12)):
                out.append({"kind": "timber", "name": f"{bn}x{dn} {g}", "b": DRESSED_TIMBER[bn], "d": DRESSED_TIMBER[dn],
                            "grade": g, "ref": ref})
    if "glulam" in kinds:
        for g, ref in GLULAM.items():
            for b in (3.125, 5.125, 6.75, 8.75):
                for n in range(4, 11):
                    d = 1.5 * n
                    if d < b - 0.8 or d > 2.5 * b:
                        continue
                    out.append({"kind": "glulam", "name": f"{frac(b)} × {frac(d)} {g} GLB", "b": b, "d": d,
                                "grade": g, "ref": ref})
    if "lvl" in kinds:
        for b, d in ((3.5, 3.5), (3.5, 5.5), (3.5, 7.25), (5.25, 5.25), (5.25, 7.25), (7.0, 7.0)):
            out.append({"kind": "lvl", "name": f"{frac(b)} × {frac(d)} 2.0E LVL column", "b": b, "d": d,
                        "grade": "2.0E LVL", "ref": SCL["2.0E LVL"]})
    if "psl" in kinds:
        for b, d in ((3.5, 3.5), (3.5, 5.25), (3.5, 7.0), (5.25, 5.25), (5.25, 7.0), (7.0, 7.0)):
            out.append({"kind": "psl", "name": f"{frac(b)} × {frac(d)} 2.2E PSL column", "b": b, "d": d,
                        "grade": "2.2E PSL", "ref": SCL["2.2E PSL"]})
    return [_finish(m) for m in out]


_BY_NAME = None


def member_from_spec(m: dict) -> dict:
    """A catalog member by name, or a custom rectangular member {custom, kind, grade, b, d, plies}
    where b is the thickness of one ply."""
    global _BY_NAME
    if not m.get("custom"):
        if _BY_NAME is None:
            _BY_NAME = {c["name"]: c for c in catalog()}
        name = m.get("member") or "4x4 DF-L No.2"
        if name not in _BY_NAME:
            raise DesignError(f"Unknown wood column member '{name}'.")
        return dict(_BY_NAME[name])
    kind = m.get("kind") or "sawn"
    if kind not in GRADES:
        raise DesignError(f"Unknown wood product '{kind}'.")
    grade = m.get("grade") or next(iter(GRADES[kind]))
    if grade not in GRADES[kind]:
        raise DesignError(f"Grade '{grade}' is not available for {KIND_LABEL[kind]}.")
    t = num(m.get("b"), "Width b (one ply)", 1.5, 24)
    d = num(m.get("d"), "Depth d", 1.5, 36)
    plies = int(num(m.get("plies"), "Plies", 1, 5, default=1))
    if plies > 1 and kind != "sawn":
        raise DesignError("Built-up (multi-ply) columns are supported for dimension lumber only.")
    if kind == "sawn" and (t > 3.5 + 1e-6 or (plies > 1 and d < t)):
        raise DesignError("Dimension lumber is 2 to 4 in thick (b ≤ 3.5 in per ply, d ≥ b for built-up); "
                          "use Posts & Timbers for larger sections.")
    if kind == "sawn" and GRADES[kind][grade].get("stud") and max(t, d) > 5.5 + 1e-6:
        raise DesignError("Stud grade applies to members up to 6 in nominal width.")
    if kind == "timber" and (min(t, d) < 4.5 or abs(t - d) > 2.0 + 1e-6):
        raise DesignError("Posts & Timbers are 5x5 and larger with the width no more than 2 in greater than the thickness.")
    if kind == "glulam" and (d < 6 - 1e-6 or d > 15 + 1e-6):
        raise DesignError("Glulam columns here use the 4-or-more-lamination values: depth 6 to 15 in.")
    return _finish({"kind": kind, "name": f"{_pre(plies)}{frac(t)} × {frac(d)} {grade}", "b": t * plies, "d": d,
                    "plies": plies, "t": t, "grade": grade, "ref": GRADES[kind][grade], "custom": True})


# ---------------------------------------------------------------- adjustment factors
def temperature_factors(temp="normal", wet=False):
    """Ct of NDS Table 2.3.3: (Ft, E, Emin) and (Fb, Fv, Fc, Fc⊥)."""
    if temp not in TEMPS:
        raise DesignError("Temperature range must be 'normal', '100-125' or '125-150'.")
    if temp == "normal":
        return {"E": 1.0, "F": 1.0}
    hot = temp == "125-150"
    return {"E": 0.9, "F": (0.5 if hot else 0.7) if wet else (0.7 if hot else 0.8)}


def wet_factors(mem, wet, CF_fb=1.0, CF_fc=1.0):
    """CM by property (Supplement Tables 4A, 4D, 5B adjustment factors)."""
    one = {"Fb": 1.0, "Ft": 1.0, "Fc": 1.0, "Fc_perp": 1.0, "E": 1.0}
    if not wet:
        return one
    kind, ref = mem["kind"], mem["ref"]
    if kind in ("lvl", "psl"):
        raise DesignError("Structural composite lumber is not rated for wet service.")
    if kind == "sawn":
        return {"Fb": 1.0 if ref["Fb"] * CF_fb <= 1150 else 0.85, "Ft": 1.0,
                "Fc": 1.0 if ref["Fc"] * CF_fc <= 750 else 0.8, "Fc_perp": 0.67, "E": 0.9}
    if kind == "timber":
        return {"Fb": 1.0, "Ft": 1.0, "Fc": 0.91, "Fc_perp": 0.67, "E": 1.0}
    return {"Fb": 0.8, "Ft": 0.8, "Fc": 0.73, "Fc_perp": 0.53, "E": 0.833}


def size_factors(mem):
    """CF for Fc and Ft, and per bending axis: reference Fb, CF, Cfu and the section modulus."""
    kind, ref, b, d, n, t = mem["kind"], mem["ref"], mem["b"], mem["d"], mem["plies"], mem["t"]
    out = {"Fc": 1.0, "Ft": 1.0}
    Sx, Sy, Ix, Iy = b * d * d / 6, d * b * b / 6, b * d ** 3 / 12, d * b ** 3 / 12
    x = {"Fb": ref.get("Fb"), "CF": 1.0, "Cfu": 1.0, "S": Sx, "I": Ix, "h": d, "w": b}
    y = {"Fb": ref.get("Fb"), "CF": 1.0, "Cfu": 1.0, "S": Sy, "I": Iy, "h": b, "w": d}
    if kind == "sawn":
        wide, thin = _nominal(max(t, d)), _nominal(min(t, d))
        if ref.get("stud"):
            cf_b = cf_t = 1.1 if wide <= 4 else 1.0
            out["Fc"] = 1.05 if wide <= 4 else 1.0
        else:
            wk = max(wide, 4)                 # Table 4A: widths 2, 3 and 4 in share one row
            cf_b = (_CF_FB4 if thin >= 4 else _CF_FB)[wk]
            cf_t = _CF_FB[wk]
            out["Fc"] = _CF_FC[wk]
        out["Ft"] = cf_t
        cfu = _CFU.get(wide, (1.0, 1.0))[1 if thin >= 4 else 0] if wide >= 4 else 1.0
        x["CF"] = y["CF"] = cf_b
        if n > 1:
            # plies side by side: edgewise about x; about y each ply bends flat, not composite
            y.update(Cfu=cfu, S=n * d * t * t / 6, I=n * d * t ** 3 / 12, h=t, noncomposite=True)
        elif d >= b:
            y["Cfu"] = cfu if d > b else 1.0
        else:
            x["Cfu"] = cfu
    elif kind == "timber":
        x["CF"] = (12 / d) ** (1 / 9) if d > 12 else 1.0
        y["CF"] = (12 / b) ** (1 / 9) if b > 12 else 1.0
    elif kind == "glulam":
        x["Fb"], y["Fb"] = ref["Fbx"], ref["Fby"]
        y["Cfu"] = (12 / b) ** (1 / 9) if b < 12 else 1.0            # NDS 5.3.7
    else:
        x["CF"] = (12 / max(d, 3.5)) ** ref["size_exp"]              # typical SCL depth factor
    out["x"], out["y"] = x, y
    return out


def column_stability(Fc_star, Emin_p, slenderness, c):
    """CP of NDS Eq. 3.7-1 and FcE = 0.822·Emin'/(le/d)². Returns (CP, FcE)."""
    if slenderness <= 1e-9:
        return 1.0, INF
    FcE = 0.822 * Emin_p / slenderness ** 2
    a = FcE / Fc_star
    k = (1 + a) / (2 * c)
    return k - math.sqrt(k * k - a / c), FcE


def effective_length_bending(lu, h):
    """le of NDS Table 3.3.3 (general loading), in."""
    if lu / h < 7:
        return 2.06 * lu
    if lu / h <= 14.3:
        return 1.63 * lu + 3 * h
    return 1.84 * lu


def beam_stability(Fb_star, Emin_p, lu, h, w):
    """CL of NDS Eq. 3.3-6. Returns (CL, RB, FbE). CL = 1 when the depth does not exceed the width."""
    if lu <= 1e-9 or h <= w + 1e-9:
        return 1.0, 0.0, INF
    RB = math.sqrt(effective_length_bending(lu, h) * h / w ** 2)
    FbE = 1.20 * Emin_p / RB ** 2
    a = FbE / Fb_star
    k = (1 + a) / 1.9
    return k - math.sqrt(k * k - a / 0.95), RB, FbE


def bearing_factor(lb, near_end=False):
    """Cb of NDS Eq. 3.10-2: bearing shorter than 6 in and at least 3 in from the end of the plate."""
    return (lb + 0.375) / lb if (lb < 6 and not near_end) else 1.0


def plate_bearing(b, d, species="DF-L", wet=False, near_end=False, plate_width=None, Ct=1.0):
    """Allowable bearing of a b × d column on a wood plate (grain of the plate along b).
    Returns dict(Fc_perp, Cb, CM, Fcp, area, P). No load duration factor (NDS Table 4.3.1)."""
    if species not in PLATE:
        raise DesignError(f"Unknown plate species '{species}'.")
    Fcp0 = PLATE[species]["Fc_perp"]
    Cb = bearing_factor(b, near_end)
    CM = 0.67 if wet else 1.0
    area = b * min(d, plate_width or d)
    Fcp = Fcp0 * CM * Ct * Cb
    return {"Fc_perp": Fcp0, "Cb": Cb, "CM": CM, "Fcp": Fcp, "area": area, "P": Fcp * area}


def interaction(fc, Fc_p, a1, a2, FbE):
    """NDS Eq. 15.4-1 (which reduces to Eq. 3.9-3 without eccentricity) and Eq. 15.4-2 / 3.9-4.
    a1 (edgewise) and a2 (flatwise): dicts with fb, Fb_p, FcE and ke = A·e/S, which is 6e/d for a
    solid rectangle. Returns (value, stability, terms)."""
    if fc >= a1["FcE"] or fc >= a2["FcE"]:
        return INF, INF, {}
    ecc1 = fc * a1["ke"]
    ecc2 = fc * a2["ke"]
    r1 = fc / a1["FcE"] if math.isfinite(a1["FcE"]) else 0.0
    r2 = fc / a2["FcE"] if math.isfinite(a2["FcE"]) else 0.0
    rb = ((a1["fb"] + ecc1) / FbE) ** 2 if math.isfinite(FbE) else 0.0
    t0 = (fc / Fc_p) ** 2
    t1 = (a1["fb"] + ecc1 * (1 + 0.234 * r1)) / (a1["Fb_p"] * (1 - r1))
    num2 = a2["fb"] + ecc2 * (1 + 0.234 * r2 + 0.234 * rb)
    den2 = 1 - r2 - rb
    if num2 <= 1e-12:
        t2 = 0.0
    elif den2 <= 0:
        return INF, r2 + rb, {}
    else:
        t2 = num2 / (a2["Fb_p"] * den2)
    return t0 + t1 + t2, r2 + rb, {"axial": t0, "edge": t1, "flat": t2}


# ---------------------------------------------------------------- one member, one duration
class Section:
    """Adjusted design values of a member for given service conditions."""

    def __init__(self, mem, lx=0.0, ly=0.0, lu=None, span=None, wet=False, temp="normal", repetitive=False,
                 builtup="nailed"):
        self.mem = mem
        self.kind, self.ref = mem["kind"], mem["ref"]
        self.b, self.d, self.A = mem["b"], mem["d"], mem["A"]
        self.sf = size_factors(mem)
        self.x, self.y = self.sf["x"], self.sf["y"]
        self.Ct = temperature_factors(temp, wet)
        self.CM = wet_factors(mem, wet, self.x["CF"], self.sf["Fc"])
        self.c = C_COL[self.kind]
        self.Emin_p = self.ref["Emin"] * self.CM["E"] * self.Ct["E"]
        self.E_p = self.ref["E"] * self.CM["E"] * self.Ct["E"]
        self.lex, self.ley = lx, ly                         # effective lengths (in)
        self.sl_x, self.sl_y = lx / self.d, ly / self.b     # le/d for buckling about x and about y
        if builtup not in KF:
            raise DesignError("Built-up connection must be 'nailed' or 'bolted'.")
        self.Kf = KF[builtup] if mem["plies"] > 1 else 1.0
        self.builtup = builtup
        self.Cr = 1.15 if (repetitive and self.kind == "sawn") else 1.0
        # compression edge unbraced length for bending about each axis
        self.lu_x = ly if lu is None else lu
        self.lu_y = lx
        self.CV = 1.0
        if self.kind == "glulam":
            L = max((span or 0.0) / 12, 1.0)
            self.CV = min(1.0, ((21 / L) * (12 / self.d) * (5.125 / self.b)) ** 0.1)     # NDS Eq. 5.3-1, x = 10

    # compression
    def compression(self, cd):
        Fc_star = self.ref["Fc"] * cd * self.CM["Fc"] * self.Ct["F"] * self.sf["Fc"]
        CPx, FcEx = column_stability(Fc_star, self.Emin_p, self.sl_x, self.c)
        CPy, FcEy = column_stability(Fc_star, self.Emin_p, self.sl_y, self.c)
        CPy_solid, lam = CPy, None
        if self.Kf < 1.0 and self.sl_y > 0:
            CPy = self.Kf * CPy_solid                                   # NDS Eq. 15.3-1
            sl_lam = self.ley / self.mem["t"]
            if sl_lam <= 50:                                            # NDS 15.3.2: need not be less than the
                lam = column_stability(Fc_star, self.Emin_p, sl_lam, self.c)[0]   # laminations as solid columns
                CPy = max(CPy, lam)
        CP = min(CPx, CPy)
        return {"Fc_star": Fc_star, "CPx": CPx, "CPy": CPy, "CPy_solid": CPy_solid, "CP_lam": lam, "FcEx": FcEx,
                "FcEy": FcEy, "CP": CP, "Fc_p": Fc_star * CP, "P_allow": Fc_star * CP * self.A,
                "axis": "x" if CPx <= CPy else "y"}

    def tension(self, cd):
        return self.ref["Ft"] * cd * self.CM["Ft"] * self.Ct["E"] * self.sf["Ft"]

    def bending(self, cd, axis):
        """F'b about one axis: dict(Fb_star, CL, RB, FbE, Fb_p, Fb_nostab)."""
        a = self.x if axis == "x" else self.y
        Fb_star = a["Fb"] * cd * self.CM["Fb"] * self.Ct["F"] * a["CF"] * self.Cr
        lu = self.lu_x if axis == "x" else self.lu_y
        if a.get("noncomposite"):
            CL, RB, FbE = 1.0, 0.0, INF
        else:
            CL, RB, FbE = beam_stability(Fb_star, self.Emin_p, lu, a["h"], a["w"])
        CV = self.CV if (self.kind == "glulam" and axis == "x") else 1.0
        Fb_p = Fb_star * min(CL, CV) * a["Cfu"]
        return {"Fb_star": Fb_star, "CL": CL, "RB": RB, "FbE": FbE, "CV": CV, "Cfu": a["Cfu"], "Fb_p": Fb_p,
                "Fb_nostab": Fb_star * CV * a["Cfu"], "Fb_noCV": Fb_star * CL * a["Cfu"]}


def axial_capacity(mem, lx_in=0.0, ly_in=0.0, cd=1.0, wet=False, temp="normal", builtup="nailed"):
    """Concentric allowable compression of a member: dict from Section.compression (P_allow in lb)."""
    return Section(mem, lx_in, ly_in, wet=wet, temp=temp, builtup=builtup).compression(cd)


# ---------------------------------------------------------------- analysis
def _loads(m, mem, H):
    """Per load type: axial P (lb), moments about x and y at the critical section (lb-in) and
    the lateral line loads (plf)."""
    P_in = m.get("P") or {}
    out = {}

    def get(t):
        return out.setdefault(t, {"P": 0.0, "Mx": 0.0, "My": 0.0, "wx": 0.0, "wy": 0.0})

    for t in ("D", "L", "Lr", "S", "W", "E"):
        p = num(P_in.get(t), f"Axial load {t}", -1e7, 1e7, default=0)
        if p:
            get(t)["P"] += p
    if m.get("self_weight", True):
        get("D")["P"] += mem["plf"] * H / 12

    def typ(key, default):
        t = m.get(key) or default
        if t not in CD or t == "R":
            raise DesignError(f"Unknown load type '{t}'.")
        return t

    wx = num(m.get("wx_plf"), "Lateral load (x)", -1e5, 1e5, default=0) + \
        num(m.get("wx_psf"), "Lateral pressure", -1e4, 1e4, default=0) * num(m.get("trib_in"), "Tributary width", 0, 600, default=16) / 12
    wy = num(m.get("wy_plf"), "Lateral load (y)", -1e5, 1e5, default=0)
    for w, key, ax in ((wx, "wx_type", "x"), (wy, "wy_type", "y")):
        if w:
            g = get(typ(key, "W"))
            g["w" + ax] += w
            g["M" + ax] += w / 12 * H ** 2 / 8                 # simple span, lb-in
    for key, ax in (("Mx", "x"), ("My", "y")):
        M = num(m.get(key), f"End moment {key}", -1e7, 1e7, default=0)
        if M:
            get(typ(key + "_type", "D"))["M" + ax] += M * 12
    return {t: v for t, v in out.items() if any(abs(x) > 1e-12 for x in v.values())}


def analyze(model: dict) -> dict:
    m = model or {}
    mem = member_from_spec(m)
    steps = Steps()
    H_ft = num(m.get("height"), "Height", 1, 60, default=10)
    H = H_ft * 12
    lx_ft = num(m.get("lx"), "Unbraced length lx", 0, 60, default=H_ft)
    ly_ft = num(m.get("ly"), "Unbraced length ly", 0, 60, default=H_ft)
    Kex = num(m.get("Kex"), "Ke (x)", 0.5, 2.5, default=1.0)
    Key = num(m.get("Key"), "Ke (y)", 0.5, 2.5, default=1.0)
    lu = m.get("lu")
    lu = None if lu in (None, "") else num(lu, "Compression edge unbraced length", 0, 60) * 12
    wet = bool(m.get("wet"))
    temp = m.get("temp") or "normal"
    ex = abs(num(m.get("ex"), "Eccentricity ex", -24, 24, default=0))
    ey = abs(num(m.get("ey"), "Eccentricity ey", -24, 24, default=0))
    sec = Section(mem, Kex * lx_ft * 12, Key * ly_ft * 12, lu=lu, span=H, wet=wet, temp=temp,
                  repetitive=bool(m.get("repetitive")), builtup=m.get("builtup") or "nailed")
    b, d, A = sec.b, sec.d, sec.A
    loads = _loads(m, mem, H)
    if not loads:
        raise DesignError("No loads on the column.")
    settings = {"SDS": num(m.get("SDS"), "SDS", 0, 4, default=1.0), "rho": num(m.get("rho"), "ρ", 1.0, 1.5, default=1.0)}
    combos = []
    for c in service_combos(set(loads), settings, gravity_wind_only=False):   # wind as entered and reversed
        combos.append(c)
        if c["factors"].get("W"):
            f = {**c["factors"], "W": -c["factors"]["W"]}
            combos.append({**c, "name": c["name"] + " (W reversed)", "factors": f})

    # axis 1 = edgewise (larger section dimension), axis 2 = flatwise
    one, two = ("x", "y") if d >= b else ("y", "x")
    ecc = {"x": ex, "y": ey}
    rows, worst = [], {}

    def keep(key, ratio, **info):
        if key not in worst or ratio > worst[key]["ratio"]:
            worst[key] = dict(info, ratio=ratio)

    for cb in combos:
        f = cb["factors"]
        cd = max(CD[t] for t, v in f.items() if v)
        P = sum(v * loads[t]["P"] for t, v in f.items())
        M = {ax: abs(sum(v * loads[t]["M" + ax] for t, v in f.items())) for ax in ("x", "y")}
        cmp_ = sec.compression(cd)
        bend = {ax: sec.bending(cd, ax) for ax in ("x", "y")}
        S = {"x": sec.x["S"], "y": sec.y["S"]}
        fb = {ax: M[ax] / S[ax] for ax in ("x", "y")}
        row = {"combo": cb["name"], "ref": cb["ref"], "CD": cd, "P": P, "Mx": M["x"] / 12, "My": M["y"] / 12,
               "axial": None, "combined": None}
        for ax in ("x", "y"):
            if fb[ax] > 1e-9:
                keep("bend_" + ax, fb[ax] / bend[ax]["Fb_p"], combo=cb["name"], cd=cd, fb=fb[ax], M=M[ax], **bend[ax])
        if P >= 0:
            fc = P / A
            row["axial"] = fc / cmp_["Fc_p"]
            keep("comp", row["axial"], combo=cb["name"], cd=cd, fc=fc, P=P, **cmp_)
            keep("endgrain", fc / cmp_["Fc_star"], combo=cb["name"], cd=cd, fc=fc, Fc_star=cmp_["Fc_star"])
            has_bending = fb["x"] > 1e-9 or fb["y"] > 1e-9 or (fc > 0 and (ex > 0 or ey > 0))
            if has_bending:
                FcE = {"x": cmp_["FcEx"], "y": cmp_["FcEy"]}
                a1 = {"fb": fb[one], "Fb_p": bend[one]["Fb_p"], "FcE": FcE[one], "e": ecc[one], "ke": A * ecc[one] / S[one]}
                a2 = {"fb": fb[two], "Fb_p": bend[two]["Fb_p"], "FcE": FcE[two], "e": ecc[two], "ke": A * ecc[two] / S[two]}
                val, stab, terms = interaction(fc, cmp_["Fc_p"], a1, a2, bend[one]["FbE"])
                row["combined"] = val if math.isfinite(val) else 99.0
                keep("combined", row["combined"], combo=cb["name"], cd=cd, fc=fc, Fc_p=cmp_["Fc_p"], a1=a1, a2=a2,
                     FbE=bend[one]["FbE"], terms=terms, P=P)
                keep("stab", stab if math.isfinite(stab) else 99.0, combo=cb["name"], fc=fc, FcE2=FcE[two],
                     FbE=bend[one]["FbE"])
        else:
            ft = -P / A
            Ft_p = sec.tension(cd)
            row["axial"] = ft / Ft_p
            keep("tens", row["axial"], combo=cb["name"], cd=cd, ft=ft, Ft_p=Ft_p, T=-P)
            if fb["x"] > 1e-9 or fb["y"] > 1e-9:
                v1 = ft / Ft_p + fb[one] / bend[one]["Fb_nostab"] + fb[two] / bend[two]["Fb_nostab"]   # Eq. 3.9-1
                row["combined"] = v1
                keep("tb1", v1, combo=cb["name"], cd=cd, ft=ft, Ft_p=Ft_p)
                net = fb[one] - ft
                if net > 0:
                    keep("tb2", net / bend[one]["Fb_noCV"], combo=cb["name"], cd=cd, net=net,                 # Eq. 3.9-2
                         Fb=bend[one]["Fb_noCV"])
        rows.append(row)

    # ------------------------------------------------------------ checks
    checks = []
    for ax, sl, le, dim in (("x", sec.sl_x, sec.lex, "d"), ("y", sec.sl_y, sec.ley, "b")):
        if le > 0:
            checks.append(limit(f"Slenderness le/{dim} (buckling about {ax})", sl, 50, ref="NDS 3.7.1.4", kind="max",
                                note=f"le = {le:.0f} in"))
    w = worst
    if "comp" in w:
        c = w["comp"]
        checks.append(check(f"Compression ({c['combo']})", c["fc"], c["Fc_p"], ref="NDS 3.6.3, Eq. 3.7-1", unit="psi",
                            note=f"CD = {c['cd']:g}, CP = {c['CP']:.3f}; P = {c['P']:,.0f} lb ≤ {c['Fc_p'] * A:,.0f} lb"))
    for ax in ("x", "y"):
        if "bend_" + ax in w:
            c = w["bend_" + ax]
            checks.append(check(f"Bending about {ax} ({c['combo']})", c["fb"], c["Fb_p"], ref="NDS 3.3, Eq. 3.3-6",
                                unit="psi", note=f"CD = {c['cd']:g}, CL = {c['CL']:.3f}; M = {c['M'] / 12:,.0f} lb-ft"))
            if c["RB"] > 0:
                checks.append(limit(f"Beam slenderness RB (bending about {ax})", c["RB"], 50, ref="NDS 3.3.3.7", kind="max"))
    if "combined" in w:
        c = w["combined"]
        eccn = ex > 0 or ey > 0
        checks.append(check(f"Combined bending + compression ({c['combo']})", c["ratio"], 1.0,
                            ref="NDS Eq. 15.4-1" if eccn else "NDS Eq. 3.9-3",
                            note=f"CD = {c['cd']:g}; (fc/F'c)² = {c['terms'].get('axial', 0):.3f}, edgewise "
                                 f"{c['terms'].get('edge', 0):.3f}, flatwise {c['terms'].get('flat', 0):.3f}"
                                 if c["terms"] else "fc exceeds the Euler stress FcE"))
        s = w["stab"]
        checks.append(check(f"fc/FcE2 + (fb1/FbE)² ({s['combo']})", s["ratio"], 1.0,
                            ref="NDS Eq. 15.4-2" if eccn else "NDS Eq. 3.9-4"))
    if "tens" in w:
        c = w["tens"]
        checks.append(check(f"Tension ({c['combo']})", c["ft"], c["Ft_p"], ref="NDS 3.8.1", unit="psi",
                            note=f"CD = {c['cd']:g}; T = {c['T']:,.0f} lb on the gross area"))
    if "tb1" in w:
        checks.append(check(f"Combined bending + tension ({w['tb1']['combo']})", w["tb1"]["ratio"], 1.0, ref="NDS Eq. 3.9-1"))
    if "tb2" in w:
        checks.append(check(f"Net compression edge, (fb − ft)/Fb** ({w['tb2']['combo']})", w["tb2"]["ratio"], 1.0,
                            ref="NDS Eq. 3.9-2"))
    notes = []
    Pmax = max([r["P"] for r in rows] + [0.0])
    brg = None
    if "endgrain" in w and Pmax > 0:
        c = w["endgrain"]
        checks.append(check(f"End-grain bearing ({c['combo']})", c["fc"], c["Fc_star"], ref="NDS 3.10.1", unit="psi",
                            note="fc > 0.75·Fc*: bear on a steel plate or equivalent rigid insert (NDS 3.10.1.3)"
                            if c["ratio"] > 0.75 else f"CD = {c['cd']:g}"))
    plate = m.get("plate") or "none"
    if plate != "none" and Pmax > 0:
        pw = m.get("plate_width")
        pw = None if pw in (None, "", 0) else num(pw, "Plate width", 1.5, 24)
        brg = plate_bearing(b, d, plate, wet, bool(m.get("plate_end")), pw, sec.Ct["F"])
        checks.append(check(f"Bearing on {plate} plate (Fc⊥)", Pmax / brg["area"], brg["Fcp"], ref="NDS 3.10.2, Eq. 3.10-2",
                            unit="psi", note=f"Cb = {brg['Cb']:.3f}; P = {Pmax:,.0f} lb ≤ {brg['P']:,.0f} lb"))
    # lateral deflection under the lateral load about x (service wind = 0.42 W, IBC Table 1604.3 note f)
    defl = None
    lim_n = num(m.get("defl_limit"), "Deflection limit L/n", 60, 1000, default=240)
    wsvc = sum((0.42 if t == "W" else 0.7 if t == "E" else 1.0) * v["wx"] for t, v in loads.items())
    if abs(wsvc) > 1e-9:
        dl = 5 * abs(wsvc) / 12 * H ** 4 / (384 * sec.E_p * sec.x["I"])
        defl = {"value": dl, "limit": H / lim_n, "w": abs(wsvc)}
        checks.append(check(f"Lateral deflection (L/{lim_n:g})", dl, H / lim_n, ref="IBC Table 1604.3", unit="in",
                            note="service wind taken as 0.42·W" if "W" in loads and loads["W"]["wx"] else ""))
    sm = summarize(checks)

    # ------------------------------------------------------------ steps
    ref, sf = sec.ref, sec.sf
    steps.head("Section")
    steps.add("b × d", f"{b:g} × {d:g}", "in", expr=mem["name"])
    steps.add("A", A, "in²")
    steps.add("Sx, Sy", f"{sec.x['S']:.2f}, {sec.y['S']:.2f}", "in³",
              expr="Sy: plies act separately (not composite)" if sec.y.get("noncomposite") else "")
    fbtxt = f"Fbx {ref['Fbx']}, Fby {ref['Fby']}" if sec.kind == "glulam" else f"Fb {ref['Fb']}"
    steps.add("Reference values", f"Fc {ref['Fc']}, {fbtxt}, Ft {ref['Ft']}", "psi",
              ref={"sawn": "NDS Supp. Table 4A", "timber": "NDS Supp. Table 4D", "glulam": "NDS Supp. Table 5B"}.get(sec.kind, "generic SCL"))
    steps.add("E, Emin", f"{ref['E']:,.0f}, {ref['Emin']:,.0f}", "psi")
    steps.head("Adjustment factors")
    steps.add("CF: Fc, Fb, Ft", f"{sf['Fc']:.2f}, {sec.x['CF']:.3f}, {sf['Ft']:.2f}", "")
    if sec.x["Cfu"] != 1 or sec.y["Cfu"] != 1:
        steps.add("Cfu (x, y)", f"{sec.x['Cfu']:.3f}, {sec.y['Cfu']:.3f}", "", ref="NDS 4.3.7 / 5.3.7")
    if wet:
        steps.add("CM: Fc, Fb, E", f"{sec.CM['Fc']:g}, {sec.CM['Fb']:g}, {sec.CM['E']:g}", "", expr="wet service")
    if temp != "normal":
        steps.add("Ct: strength, stiffness", f"{sec.Ct['F']:g}, {sec.Ct['E']:g}", "", ref="NDS Table 2.3.3")
    if sec.Cr != 1:
        steps.add("Cr (repetitive member)", sec.Cr, "", ref="NDS 4.3.9")
    if sec.kind == "glulam":
        steps.add("CV (bending about x)", sec.CV, "", ref="NDS Eq. 5.3-1")
    steps.add("Emin'", sec.Emin_p, "psi")
    if "comp" in w:
        c = w["comp"]
        steps.head(f"Column stability, {c['combo']}")
        steps.add("Fc* = Fc·CD·CM·Ct·CF", c["Fc_star"], "psi", expr=f"CD = {c['cd']:g}")
        if sec.lex > 0:
            steps.add("le/d (about x)", sec.sl_x, "", expr=f"{Kex:g}·{lx_ft:g} ft·12 / {d:g}")
            steps.add("FcE,x = 0.822·Emin'/(le/d)²", c["FcEx"], "psi", ref="NDS 3.7.1")
            steps.add(f"CP,x (c = {sec.c:g})", c["CPx"], "", ref="Eq. 3.7-1")
        if sec.ley > 0:
            steps.add("le/b (about y)", sec.sl_y, "", expr=f"{Key:g}·{ly_ft:g} ft·12 / {b:g}")
            steps.add("FcE,y", c["FcEy"], "psi")
            if sec.Kf < 1:
                steps.add(f"CP,y = Kf·CP, Kf = {sec.Kf:g} ({sec.builtup})", sec.Kf * c["CPy_solid"], "", ref="NDS Eq. 15.3-1")
                if c["CP_lam"] is not None:
                    steps.add("CP of one lamination as a solid column", c["CP_lam"], "", ref="NDS 15.3.2")
            steps.add("CP,y", c["CPy"], "")
        steps.add("F'c = Fc*·CP", c["Fc_p"], "psi", expr=f"governed by buckling about {c['axis']}")
        steps.add("fc = P/A", c["fc"], "psi", expr=f"P = {c['P']:,.0f} lb")
    for ax in ("x", "y"):
        if "bend_" + ax in w:
            c = w["bend_" + ax]
            steps.head(f"Bending about {ax}, {c['combo']}")
            steps.add("Fb* ", c["Fb_star"], "psi", expr=f"CD = {c['cd']:g}")
            if c["RB"] > 0:
                steps.add("RB = √(le·d/b²)", c["RB"], "", ref="NDS Eq. 3.3-5")
                steps.add("FbE = 1.20·Emin'/RB²", c["FbE"], "psi")
            steps.add("CL", c["CL"], "", ref="NDS Eq. 3.3-6")
            steps.add("F'b", c["Fb_p"], "psi")
            steps.add("fb = M/S", c["fb"], "psi", expr=f"M = {c['M'] / 12:,.0f} lb-ft")
    if "combined" in w and w["combined"]["terms"]:
        c = w["combined"]
        steps.head(f"Combined loading, {c['combo']}")
        steps.add("fc", c["fc"], "psi", expr=f"P = {c['P']:,.0f} lb")
        steps.add("(fc/F'c)²", c["terms"]["axial"], "")
        steps.add(f"Edgewise term (about {one})", c["terms"]["edge"], "",
                  expr=f"fb1 = {c['a1']['fb']:.0f} psi, e1 = {c['a1']['e']:g} in, F'b1 = {c['a1']['Fb_p']:.0f} psi")
        steps.add(f"Flatwise term (about {two})", c["terms"]["flat"], "",
                  expr=f"fb2 = {c['a2']['fb']:.0f} psi, e2 = {c['a2']['e']:g} in, F'b2 = {c['a2']['Fb_p']:.0f} psi")
        steps.add("Interaction", c["ratio"], "", ref="NDS Eq. 15.4-1 / 3.9-3")
    if brg:
        steps.head("Bearing on the plate")
        steps.add("Cb = (lb + 0.375)/lb", brg["Cb"], "", expr=f"lb = {b:g} in", ref="NDS Eq. 3.10-2")
        steps.add("F'c⊥ = Fc⊥·CM·Ct·Cb", brg["Fcp"], "psi")
        steps.add("Allowable bearing", brg["P"], "lb", expr=f"area {brg['area']:.2f} in²")

    cap10 = sec.compression(1.0)
    notes += [
        "ASD: ASCE 7-22 Section 2.4 combinations; CD is that of the shortest-duration load in each combination (NDS 2.3.2). "
        "W and E are entered at strength level (0.6W, 0.7E in the combinations).",
        "Pinned ends with Ke as entered; lateral load spans simply between the ends and its midheight moment is combined "
        "with the axial load and any end moment (taken as constant over the height).",
        "Axial load, including self weight, is taken over the full height; eccentricity applies to the whole axial load.",
        f"Buckling about x uses le/d with d = {d:g} in; buckling about y uses le/b with b = {b:g} in.",
        "Incising factor Ci = 1.0. Notches, holes and connections (net section) are not checked.",
    ]
    if mem["plies"] > 1:
        notes.append(f"Built-up column of {mem['plies']} plies, {sec.builtup} per NDS 15.3.{'3' if sec.builtup == 'nailed' else '4'}: "
                     f"Kf = {sec.Kf:g} on CP for buckling across the plies (about y); Kf = 1.0 about x. Bending about y "
                     "treats the plies as non-composite. NDS 15.3 does not modify FcE in the interaction equation.")
    if sec.kind == "glulam":
        notes.append("Glulam reference values are NDS Supplement Table 5B (4 or more laminations, no special tension "
                     "laminations, depth to 15 in); confirm the combination with the supplier.")
    if sec.kind in ("lvl", "psl"):
        notes.append("Generic SCL design values (typical published values, same Fb used about both axes with no size "
                     "increase about y); confirm with the product's evaluation report.")
    if sec.kind == "sawn" and sec.Cr != 1:
        notes.append("Cr = 1.15 assumes at least three members at 24 in o.c. or less joined by sheathing (NDS 4.3.9).")
    if plate != "none":
        notes.append("Plate bearing: grain of the plate runs along b; Fc⊥ carries no load duration factor. "
                     "Cb applies when the bearing is at least 3 in from the end of the plate.")
    notes.append("Uplift cases use the gross area in tension; check the net section and the connection separately."
                 if "tens" in w else "No net tension in any combination.")
    return {
        "ok": sm["ok"], "max_dcr": sm["max_dcr"], "governing": sm["governing"], "checks": checks,
        "steps": steps.list(), "notes": notes,
        "member": {"name": mem["name"], "kind": mem["kind"], "kind_label": KIND_LABEL[mem["kind"]], "grade": mem["grade"],
                   "b": b, "d": d, "plies": mem["plies"], "t": mem["t"], "A": A, "plf": mem["plf"]},
        "height": H_ft, "lx": lx_ft, "ly": ly_ft, "sl_x": sec.sl_x, "sl_y": sec.sl_y,
        "P_allow_CD1": cap10["P_allow"], "CP_CD1": cap10["CP"], "Fc_p_CD1": cap10["Fc_p"],
        "P_max": Pmax, "P_min": min(r["P"] for r in rows),
        "M_max": {"x": max(r["Mx"] for r in rows), "y": max(r["My"] for r in rows)},
        "combos": [{k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()} for r in rows],
        "loads": {t: {"P": v["P"], "wx": v["wx"], "wy": v["wy"], "Mx": v["Mx"] / 12, "My": v["My"] / 12} for t, v in loads.items()},
        "ecc": {"x": ex, "y": ey}, "bearing": brg, "deflection": defl,
        "plate": plate,
    }


def design(model: dict, kinds=None, per_kind=2, max_d=None, max_b=None):
    """Lightest passing members of each product family for the model's loads and bracing."""
    m = dict(model or {})
    m.pop("custom", None)
    found = {}
    rank = {g: i for i, g in enumerate(_GRADE_ORDER)}
    for mem in sorted(catalog(kinds), key=lambda c: (round(c["plf"], 3), rank.get(c["grade"], 0), c["d"])):
        if (max_d and mem["d"] > float(max_d) + 1e-9) or (max_b and mem["b"] > float(max_b) + 1e-9):
            continue
        lst = found.setdefault(mem["kind"], [])
        if len(lst) >= per_kind or any(abs(o["b"] - mem["b"]) < 1e-6 and abs(o["d"] - mem["d"]) < 1e-6 for o in lst):
            continue
        try:
            r = analyze(dict(m, member=mem["name"]))
        except DesignError:
            continue
        if r["ok"]:
            lst.append({"member": mem["name"], "kind": mem["kind"], "kind_label": KIND_LABEL[mem["kind"]], "b": mem["b"],
                        "d": mem["d"], "plf": round(mem["plf"], 2), "max_dcr": round(r["max_dcr"], 3),
                        "governing": r["governing"]})
    return [o for k in KIND_LABEL for o in found.get(k, [])]


def catalog_summary():
    """Member names by product family, for the UI."""
    return {"kinds": [[k, v] for k, v in KIND_LABEL.items()],
            "members": [{k: c[k] for k in ("name", "kind", "b", "d", "grade", "plies")} | {"plf": round(c["plf"], 2)}
                        for c in catalog()],
            "grades": {k: list(v) for k, v in GRADES.items()}, "plates": list(PLATE), "temps": [[k, v] for k, v in TEMPS.items()]}
