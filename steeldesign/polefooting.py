"""Pole (flagpole) footing embedded in earth or in concrete in earth: embedment depth for
lateral loads per IBC 2021 Section 1807.3.2 with the presumptive lateral bearing values of
Table 1806.2.

Nonconstrained (no lateral restraint at the ground surface), Eq. 18-1:
    d = 0.5·A·{1 + [1 + 4.36·h/A]^½},   A = 2.34·P / (S1·b)
Constrained at the ground surface (rigid floor or pavement), Eq. 18-2 / 18-3:
    d = [4.25·P·h / (S3·b)]^½ = [4.25·Mg / (S3·b)]^½
S1 is the allowable lateral soil bearing pressure at one-third of the embedment depth and S3
at the full embedment depth; the depth used for the pressure is limited to 12 ft, so the
equations are solved by iteration.

model = {
  "shape": "round" | "square", "size": 24,     # diameter or side of the pole / footing (in)
  "restraint": "free" | "constrained",
  "soil": "sand", "lateral": 150,              # Table 1806.2 class, or "custom" with psf per ft of depth
  "isolated": true,                            # 2 × lateral bearing, 1806.3.4
  "short_term": 1.0,                           # e.g. 1.33 with the alternative combinations (1806.1)
  "load_mode": "ph" | "mv", "P": 1500, "h": 10, "M": 0, "V": 0,    # lb, ft, ft-lb
  "load_factor": 1.0,                          # 1.0 for allowable stress loads, 0.6 for strength-level wind, 0.7 for E
  "depth": 6.0,                                # embedment provided (ft)
  "axial": 0, "bearing": 0, "skin": 0          # lb, psf (0 = Table 1806.2 value), psf
}
"""
from __future__ import annotations

import math

from .common import DesignError, num, check, summarize, Steps

# IBC 2021 Table 1806.2: vertical foundation pressure (psf), lateral bearing (psf per ft below natural grade)
SOILS = {
    "bedrock": {"label": "Crystalline bedrock", "vertical": 12000, "lateral": 1200},
    "rock": {"label": "Sedimentary and foliated rock", "vertical": 4000, "lateral": 400},
    "gravel": {"label": "Sandy gravel or gravel (GW, GP)", "vertical": 3000, "lateral": 200},
    "sand": {"label": "Sand, silty sand, clayey sand, silty gravel, clayey gravel (SW, SP, SM, SC, GM, GC)", "vertical": 2000, "lateral": 150},
    "clay": {"label": "Clay, sandy clay, silty clay, clayey silt, silt, sandy silt (CL, ML, MH, CH)", "vertical": 1500, "lateral": 100},
}
DEPTH_CAP = 12.0          # ft, depth used to compute the lateral pressure (1807.3.2.1)


def _A(P, S, b):
    return 2.34 * P / (S * b)


def nonconstrained_eq(P, M, S1, b):
    """Eq. 18-1 written for a load P and a ground-line moment M = P·h (lb, ft-lb, psf, ft):
    d = 0.5·[A + (A² + 4.36·A·h)^½] with A·h = 2.34·M/(S1·b). Valid for P = 0 (pure moment)."""
    A = _A(P, S1, b)
    return 0.5 * (A + math.sqrt(A * A + 4.36 * 2.34 * M / (S1 * b)))


def required_depth(P, M, s, b, constrained=False):
    """Embedment depth (ft) satisfying IBC Eq. 18-1 (or 18-2/18-3) with the lateral pressure
    evaluated at the depth itself. s: lateral bearing per ft of depth (psf/ft) with all increases."""
    if P <= 0 and M <= 0:
        return 0.0
    if constrained:
        d = (4.25 * M / (s * b)) ** (1 / 3)                  # S3 = s·d
        if d > DEPTH_CAP:
            d = math.sqrt(4.25 * M / (s * DEPTH_CAP * b))
        return d
    f = lambda d: nonconstrained_eq(P, M, s * min(d, DEPTH_CAP) / 3, b) - d      # noqa: E731
    lo, hi = 1e-3, 12.0
    while f(hi) > 0:
        hi *= 2
        if hi > 1e4:
            raise DesignError("The pole footing does not converge; check the loads and soil values.")
    for _ in range(200):
        mid = (lo + hi) / 2
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def _normalize(m):
    m = m or {}
    g = {}
    g["shape"] = m.get("shape") or "round"
    if g["shape"] not in ("round", "square"):
        raise DesignError("Shape must be round or square.")
    g["size"] = num(m.get("size"), "Pole or footing size", 2, 240, default=24)
    g["b"] = g["size"] / 12 * (math.sqrt(2) if g["shape"] == "square" else 1.0)
    g["constrained"] = (m.get("restraint") or "free") == "constrained"
    soil = m.get("soil") or "sand"
    if soil == "custom":
        g["lat"] = num(m.get("lateral"), "Lateral bearing", 10, 5000)
        g["qv"] = num(m.get("bearing"), "Vertical bearing", 0, 100000, default=0)
        g["soil_label"] = "User-defined soil"
    elif soil in SOILS:
        g["lat"] = float(SOILS[soil]["lateral"])
        g["qv"] = num(m.get("bearing"), "Vertical bearing", 0, 100000, default=0) or float(SOILS[soil]["vertical"])
        g["soil_label"] = SOILS[soil]["label"]
    else:
        raise DesignError("Unknown soil class.")
    g["isolated"] = bool(m.get("isolated", False))
    g["short"] = num(m.get("short_term"), "Short-term increase factor", 1.0, 2.0, default=1.0)
    g["s"] = g["lat"] * (2.0 if g["isolated"] else 1.0) * g["short"]
    lf = num(m.get("load_factor"), "Load factor", 0.1, 2.0, default=1.0)
    g["lf"] = lf
    if (m.get("load_mode") or "ph") == "mv":
        V = abs(num(m.get("V"), "Shear V", -1e7, 1e7, default=0))
        M = abs(num(m.get("M"), "Moment M", -1e9, 1e9, default=0))
        g["P"], g["M"] = V * lf, M * lf
    else:
        P = abs(num(m.get("P"), "Lateral load P", -1e7, 1e7, default=0))
        h = num(m.get("h"), "Height of the load h", 0, 500, default=0)
        g["P"], g["M"] = P * lf, P * h * lf
    if g["P"] <= 0 and g["M"] <= 0:
        raise DesignError("Enter a lateral load or a moment.")
    if g["constrained"] and g["M"] <= 0:
        raise DesignError("A constrained pole needs a load applied above the ground (h > 0).")
    g["h"] = g["M"] / g["P"] if g["P"] > 0 else None
    g["depth"] = num(m.get("depth"), "Embedment depth", 0.5, 100, default=6)
    g["axial"] = num(m.get("axial"), "Axial load", 0, 1e8, default=0)
    g["skin"] = num(m.get("skin"), "Skin friction", 0, 5000, default=0)
    return g


def analyze(model: dict) -> dict:
    g = _normalize(model)
    steps, checks = Steps(), []
    P, M, b, s, d = g["P"], g["M"], g["b"], g["s"], g["depth"]
    con = g["constrained"]
    steps.head("Soil and pole")
    steps.add("Lateral bearing, Table 1806.2", g["lat"], "psf/ft", expr=g["soil_label"], ref="IBC Table 1806.2")
    if g["isolated"]:
        steps.add("× 2 for an isolated pole tolerating ½ in of movement", g["lat"] * 2, "psf/ft", ref="IBC 1806.3.4")
    if g["short"] > 1:
        steps.add(f"× {g['short']:g} short-term increase", s, "psf/ft", ref="IBC 1806.1")
    steps.add("b", b, "ft", expr="diameter" if g["shape"] == "round" else f"diagonal of the {g['size']:g} in square = √2 × side",
              ref="IBC 1807.3.2.1")
    steps.add("P (allowable stress level)", P, "lb", expr=f"load factor {g['lf']:g}" if g["lf"] != 1 else "")
    if g["h"] is not None:
        steps.add("h = M / P", g["h"], "ft", expr=f"ground-line moment {M:,.0f} ft-lb")
    else:
        steps.add("Ground-line moment (no shear)", M, "ft-lb")

    d_req = required_depth(P, M, s, b, con)
    dS = min(d_req, DEPTH_CAP)
    steps.head("Required embedment")
    if con:
        S3 = s * dS
        steps.add("S3 = lateral bearing × d (d ≤ 12 ft)", S3, "psf", ref="IBC 1807.3.2.2")
        steps.add("d = √(4.25·P·h / (S3·b))", d_req, "ft", expr="solved with S3 at the required depth", ref="IBC Eq. 18-2 / 18-3")
        Sp = s * min(d, DEPTH_CAP)
        d_at = math.sqrt(4.25 * M / (Sp * b))
        Sreq, Sname, eq = S3, "S3", "IBC 2021 Eq. 18-2"
    else:
        S1 = s * dS / 3
        A = _A(P, S1, b)
        steps.add("S1 = lateral bearing × d/3 (d ≤ 12 ft)", S1, "psf", ref="IBC 1807.3.2.1")
        steps.add("A = 2.34·P / (S1·b)", A, "ft")
        steps.add("d = 0.5·A·{1 + [1 + 4.36·h/A]^½}", d_req, "ft", expr="iterated until d matches the depth used for S1", ref="IBC Eq. 18-1")
        Sp = s * min(d, DEPTH_CAP) / 3
        d_at = nonconstrained_eq(P, M, Sp, b)
        Sreq, Sname, eq = S1, "S1", "IBC 2021 Eq. 18-1"
    steps.head("Depth provided")
    steps.add(f"{Sname} at the depth provided", Sp, "psf", expr=f"d = {d:g} ft")
    steps.add("Depth required by the equation with that pressure", d_at, "ft")
    checks.append(check("Embedment depth", d_req, d, unit="ft", ref=eq,
                        note=("constrained at the ground surface" if con else "nonconstrained") + f"; b = {b:.2f} ft"))
    res_v = None
    if g["axial"] > 0:
        side = g["size"] / 12
        area = math.pi * side ** 2 / 4 if g["shape"] == "round" else side ** 2
        perim = math.pi * side if g["shape"] == "round" else 4 * side
        end = g["qv"] * area
        skin = g["skin"] * perim * d
        steps.head("Vertical load")
        steps.add("End bearing = q × base area", end, "lb", expr=f"{g['qv']:,.0f} psf × {area:.2f} ft²", ref="IBC 1807.3.2.3, Table 1806.2")
        if skin:
            steps.add("Skin friction = f × perimeter × d", skin, "lb", expr=f"{g['skin']:,.0f} psf × {perim:.2f} ft × {d:g} ft")
        checks.append(check("Vertical load", g["axial"], end + skin, unit="lb", ref="IBC 2021 1807.3.2.3",
                            note="end bearing" + (" + skin friction" if skin else "")))
        res_v = {"end": end, "skin": skin, "axial": g["axial"]}
    sm = summarize(checks)
    notes = [
        "IBC 2021 1807.3.2: " + ("constrained at the ground surface by a rigid floor or pavement (Eq. 18-2)." if con else
                                  "no lateral constraint at the ground surface (Eq. 18-1)."),
        "Lateral bearing increases linearly with depth below natural grade (1806.3.3); the depth used to compute the pressure is "
        "limited to 12 ft (1807.3.2.1). " + ("S3 is taken at the full embedment." if con else "S1 is taken at one-third of the embedment."),
        ("b is the diagonal of the square post or footing (1807.3.2.1)." if g["shape"] == "square" else
         "b is the diameter of the round post or footing (1807.3.2.1)."),
        ("Lateral bearing is doubled for an isolated pole (flagpole, sign, or a pole supporting a structure not adversely affected by "
         "½ in of motion at the ground surface under short-term loads), 1806.3.4." if g["isolated"] else
         "Tabular lateral bearing is used without the 2× increase of 1806.3.4."),
        "Loads are allowable stress level (ASCE 7-22 2.4). Enter 0.6 as the load factor for a strength-level wind load, or 0.7 for seismic.",
        "The depth ignores any loose or disturbed soil at the surface; measure the embedment from the level where the soil is competent. "
        "Backfill must be concrete, compacted clean sand, or CLSM per 1807.3.3.",
        "The pole or pier itself (flexure, shear, and the connection to the footing) is not checked here.",
    ]
    if g["axial"] > 0:
        notes.append("Vertical load: end bearing on the base at the Table 1806.2 value (or the value entered); skin friction is added only "
                     "when a value is entered. The weight of the footing concrete is not included.")
    return {"ok": sm["ok"], "max_dcr": sm["max_dcr"], "governing": sm["governing"], "checks": checks, "steps": steps.list(),
            "notes": notes, "d_req": d_req, "depth": d, "S": Sreq, "S_name": Sname, "S_prov": Sp, "b": b, "P": P, "M": M, "h": g["h"],
            "lateral": s, "constrained": con, "shape": g["shape"], "size": g["size"], "vertical": res_v,
            "d_round": math.ceil(d_req * 2 - 1e-6) / 2}


def design(model: dict, count=8) -> list:
    """Required embedment (rounded up to 6 in) for a range of footing sizes."""
    g = _normalize(model)
    out = []
    for size in (12, 16, 18, 24, 30, 36, 42, 48, 60):
        b = size / 12 * (math.sqrt(2) if g["shape"] == "square" else 1.0)
        d = required_depth(g["P"], g["M"], g["s"], b, g["constrained"])
        dr = math.ceil(d * 2 - 1e-6) / 2
        side = size / 12
        area = math.pi * side ** 2 / 4 if g["shape"] == "round" else side ** 2
        if g["axial"] > 0:
            perim = math.pi * side if g["shape"] == "round" else 4 * side
            if g["qv"] * area + g["skin"] * perim * dr < g["axial"]:
                continue
        out.append({"size": size, "depth": dr, "d_req": round(d, 3), "volume": round(area * dr / 27, 2), "ratio": round(dr / side, 2)})
    return out[:count]
