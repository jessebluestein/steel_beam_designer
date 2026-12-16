"""ASCE 7-22 wind pressures on components and cladding of low-rise buildings (Chapter 30,
Part 1, h ≤ 60 ft): walls (Fig. 30.3-1) and flat or gable roofs (Figs. 30.3-2A to 30.3-2D).

p = qh Kd [(GCp) − (GCpi)]  (Eq. 30.3-1), with qh from Chapter 26 using the same velocity
pressure functions as the MWFRS module. Kd is applied in the pressure equation, not in qh.
Pressures are strength level; positive acts toward the surface.

Each GCp curve is stored as (effective wind area ft², GCp) breakpoints. GCp is constant
outside the first and last breakpoint and varies with log10(area) between them.
"""
from __future__ import annotations

import math

from .common import DesignError, Steps, num
from .wind import EXPOSURE, GCPI, ke, kz

P_MIN = 16.0     # psf, 30.2.2
ASD = 0.6        # 2.4.1

# Fig. 30.3-1 walls
WALL = {
    "pos": [(10, 1.0), (500, 0.7)],           # zones 4 and 5
    "4": [(10, -1.1), (500, -0.8)],
    "5": [(10, -1.4), (500, -0.8)],
}
# Roof figures: positive curve for all zones and one negative curve per zone.
ROOF = {
    "2A": {"label": "Fig. 30.3-2A, flat and gable roofs θ ≤ 7°", "lo": -0.001, "hi": 7.0, "verified": True,
           "pos": [(10, 0.3), (100, 0.2)],
           "neg": {"1'": [(100, -0.9), (1000, -0.4)], "1": [(10, -1.7), (500, -1.0)],
                   "2": [(10, -2.3), (500, -1.4)], "3": [(10, -3.2), (500, -1.4)]}},
    "2B": {"label": "Fig. 30.3-2B, gable roofs 7° < θ ≤ 20°", "lo": 7.0, "hi": 20.0, "verified": False,
           "pos": [(10, 0.6), (200, 0.3)],
           "neg": {"1": [(10, -2.0), (300, -0.5)], "2": [(10, -2.7), (200, -1.0)], "3": [(10, -3.6), (100, -1.8)]}},
    "2C": {"label": "Fig. 30.3-2C, gable roofs 20° < θ ≤ 27°", "lo": 20.0, "hi": 27.0, "verified": False,
           "pos": [(10, 0.6), (200, 0.3)],
           "neg": {"1": [(10, -1.5), (200, -0.8)], "2": [(10, -2.5), (100, -1.2)], "3": [(10, -3.0), (100, -1.4)]}},
    "2D": {"label": "Fig. 30.3-2D, gable roofs 27° < θ ≤ 45°", "lo": 27.0, "hi": 45.0, "verified": False,
           "pos": [(10, 0.9), (200, 0.5)],
           "neg": {"1": [(10, -1.8), (200, -0.8)], "2": [(10, -2.0), (200, -1.0)], "3": [(10, -2.5), (200, -1.0)]}},
}
SAMPLE_AREAS = [10, 20, 50, 100, 200, 500, 1000]


def gcp(points, area):
    """Log-linear interpolation of GCp on effective wind area, constant beyond the end points."""
    if area <= points[0][0]:
        return points[0][1]
    if area >= points[-1][0]:
        return points[-1][1]
    for (a0, g0), (a1, g1) in zip(points, points[1:]):
        if area <= a1:
            return g0 + (g1 - g0) * math.log10(area / a0) / math.log10(a1 / a0)
    return points[-1][1]


def roof_figure(theta):
    for key, f in ROOF.items():
        if f["lo"] < theta <= f["hi"]:
            return key
    raise DesignError("Roof slope above 45° is outside Figs. 30.3-2A to 30.3-2D.")


def zone_width(least, h, theta=0.0):
    """Edge distance a: 10% of the least horizontal dimension or 0.4h, whichever is smaller,
    but not less than 4% of the least dimension or 3 ft."""
    a = max(min(0.1 * least, 0.4 * h), 0.04 * least, 3.0)
    if theta <= 7.0 and least > 300.0:
        a = min(a, 0.8 * h)                     # exception in the Fig. 30.3-1 notation
    return a


def effective_area(row, label):
    """Effective wind area: entered directly, or span × width with width not less than span/3 (26.2)."""
    if row.get("area") not in (None, "", 0):
        return num(row.get("area"), f"{label}: effective wind area", 0.01, 1e6), "entered"
    if row.get("span") in (None, ""):
        raise DesignError(f"{label}: enter an effective wind area, or a span and tributary width.")
    L = num(row.get("span"), f"{label}: span", 0.01, 1000)
    w = num(row.get("width"), f"{label}: width", 0, 1000, default=0.0) if row.get("width") not in (None, "") else 0.0
    weff = max(w, L / 3.0)
    return L * weff, f"{L:g} × {weff:.2f}" + (" (width taken as span/3)" if weff > w else "")


def _coefficients(zone, area, fig, theta, parapet):
    """(GCp+, GCp−, surface, remark) for a zone of the chosen roof figure or the walls."""
    rem = []
    if zone in ("4", "5"):
        pos, neg = gcp(WALL["pos"], area), gcp(WALL[zone], area)
        if theta <= 10.0:
            pos, neg = 0.9 * pos, 0.9 * neg
            rem.append("wall values × 0.9 for θ ≤ 10°")
        return pos, neg, "wall", rem
    f = ROOF[fig]
    z = zone
    if z == "1'" and fig != "2A":
        z = "1"
        rem.append("zone 1' exists only for θ ≤ 7°, zone 1 used")
    if z not in f["neg"]:
        raise DesignError(f"Zone {zone} is not a zone of {f['label']}.")
    pos, neg = gcp(f["pos"], area), gcp(f["neg"][z], area)
    if parapet and fig == "2A":
        if z == "3":
            neg = gcp(f["neg"]["2"], area)
            rem.append("parapet ≥ 3 ft: zone 3 suction taken as zone 2")
        if z in ("2", "3"):
            pos = gcp(WALL["pos"], area) * (0.9 if theta <= 10.0 else 1.0)
            rem.append("parapet ≥ 3 ft: positive value from wall zone " + ("4" if z == "2" else "5"))
    return pos, neg, "roof", rem


def _floor(p):
    """30.2.2: design pressure magnitude not less than 16 psf, acting in either direction."""
    return math.copysign(max(abs(p), P_MIN), p)


def analyze(model: dict) -> dict:
    V = num(model.get("V", 115.0), "Basic wind speed V", 60, 300, default=115.0)
    exp = str(model.get("exposure") or "C").upper()
    if exp not in EXPOSURE:
        raise DesignError("Exposure must be B, C or D.")
    Kzt = num(model.get("Kzt", 1.0), "Kzt", 1.0, 5.0, default=1.0)
    Kd = num(model.get("Kd", 0.85), "Kd", 0.5, 1.0, default=0.85)
    elev = num(model.get("elevation", 0.0), "Ground elevation", -500, 15000, default=0.0)
    encl = model.get("enclosure") or "enclosed"
    if encl not in GCPI or encl == "open":
        raise DesignError("Enclosure must be enclosed, partially enclosed or partially open. Open buildings use Section 30.5.")
    gcpi = GCPI[encl]
    h = num(model.get("h", 20.0), "Mean roof height h", 1, 1000, default=20.0)
    if h > 60:
        raise DesignError("Mean roof height exceeds 60 ft. Chapter 30 Part 1 does not apply; use the h > 60 ft provisions (30.4).")
    B = num(model.get("B", 60.0), "Building width B", 4, 5000, default=60.0)
    L = num(model.get("L", 100.0), "Building length L", 4, 5000, default=100.0)
    least = min(B, L)
    if model.get("least_dim") not in (None, ""):
        least = num(model.get("least_dim"), "Least horizontal dimension", 4, 5000)
    roof = str(model.get("roof") or "flat")
    if roof not in ("flat", "gable"):
        raise DesignError("Roof must be flat or gable.")
    theta = 0.0 if roof == "flat" else num(model.get("roof_angle", 0.0), "Roof angle", 0, 45, default=0.0)
    parapet = bool(model.get("parapet", False))
    fig = roof_figure(theta)
    F = ROOF[fig]

    st = Steps()
    st.head("Velocity pressure (26.10)")
    Ke = ke(elev)
    Kh = kz(h, exp)
    qh = 0.00256 * Kh * Kzt * Ke * V ** 2
    st.add("Ke", Ke, "", "e^(−0.0000362 zg)", "Table 26.9-1")
    st.add("Kh", Kh, "", f"2.41 (h/zg)^(2/α), h = {h:g} ft, exposure {exp}", "Table 26.10-1")
    st.add("qh", qh, "psf", f"0.00256 × {Kh:.3f} × {Kzt:g} × {Ke:.3f} × {V:g}²", "Eq. 26.10-1")
    st.add("qh Kd", qh * Kd, "psf", f"{qh:.2f} × {Kd:g}", "Eq. 30.3-1")
    st.add("Internal pressure qh Kd (GCpi)", qh * Kd * gcpi, "psf", f"GCpi = ±{gcpi:g}, {str(encl).replace('_', ' ')}", "Table 26.13-1")
    st.head("Zones")
    a = zone_width(least, h, theta)
    st.add("Edge distance a", a, "ft", f"min(0.1 × {least:g}, 0.4 × {h:g}), not less than max(0.04 × {least:g}, 3)", "Fig. 30.3-1")
    if fig == "2A":
        st.add("Roof edge zone width 0.6h", 0.6 * h, "ft", "zones 2 and 3; zone 1 extends to 1.2h, zone 1' beyond", "Fig. 30.3-2A")
        st.add("Roof corner zone leg 0.2h", 0.2 * h, "ft", "zone 3 is an L of 0.6h legs, 0.2h wide", "Fig. 30.3-2A")
    st.add("Roof figure", fig, "", F["label"], "30.3.2")

    rows_in = model.get("components")
    if rows_in is None:
        rows_in = [{"name": "Roof field", "zone": "1", "area": 10}, {"name": "Roof edge", "zone": "2", "area": 10},
                   {"name": "Roof corner", "zone": "3", "area": 10}, {"name": "Wall", "zone": "4", "area": 10},
                   {"name": "Wall corner", "zone": "5", "area": 10}]
    comps = []
    st.head("Components")
    for k, row in enumerate(rows_in):
        nm = str(row.get("name") or f"Component {k + 1}")
        zone = str(row.get("zone") or "1").strip()
        if zone not in ("1'", "1", "2", "3", "4", "5"):
            raise DesignError(f"{nm}: zone must be 1', 1, 2, 3 (roof), 4 or 5 (wall).")
        A, a_expr = effective_area(row, nm)
        gp, gn, surface, rem = _coefficients(zone, A, fig, theta, parapet)
        p_pos_raw = qh * Kd * (gp + gcpi)
        p_neg_raw = qh * Kd * (gn - gcpi)
        p_pos, p_neg = _floor(p_pos_raw), _floor(p_neg_raw)
        if abs(p_pos) > abs(p_pos_raw) + 1e-9 or abs(p_neg) > abs(p_neg_raw) + 1e-9:
            rem.append("16 psf minimum governs")
        ref = "Fig. 30.3-1" if surface == "wall" else "Fig. 30.3-" + fig
        st.add(f"{nm}: effective wind area", A, "ft²", a_expr, "26.2")
        st.add(f"{nm}: GCp", f"+{gp:.3f} / {gn:.3f}", "", f"zone {zone}, A = {A:.1f} ft²", ref)
        st.add(f"{nm}: p", f"+{p_pos:.1f} / {p_neg:.1f}", "psf", f"{qh * Kd:.2f} × ({gp:.3f} + {gcpi:g}) and {qh * Kd:.2f} × ({gn:.3f} − {gcpi:g})", "Eq. 30.3-1")
        comps.append({"name": nm, "zone": zone, "surface": surface, "area": A, "area_expr": a_expr, "GCp_pos": gp, "GCp_neg": gn,
                      "p_pos_calc": p_pos_raw, "p_neg_calc": p_neg_raw, "p_pos": p_pos, "p_neg": p_neg,
                      "p_pos_asd": ASD * p_pos, "p_neg_asd": ASD * p_neg, "remarks": rem})

    # reference table: every zone at standard areas
    zones = list(F["neg"].keys()) + ["4", "5"]
    table = []
    for z in zones:
        vals = []
        for A in SAMPLE_AREAS:
            gp, gn, _, _ = _coefficients(z, A, fig, theta, parapet)
            vals.append({"area": A, "GCp_pos": gp, "GCp_neg": gn, "p_pos": _floor(qh * Kd * (gp + gcpi)), "p_neg": _floor(qh * Kd * (gn - gcpi))})
        table.append({"zone": z, "surface": "wall" if z in ("4", "5") else "roof", "values": vals})

    curves = [{"table": "Fig. 30.3-1 walls", "verified": True,
               "curves": {"4, 5 positive": WALL["pos"], "4 negative": WALL["4"], "5 negative": WALL["5"]}},
              {"table": F["label"], "verified": F["verified"],
               "curves": {"all zones positive": F["pos"], **{f"{z} negative": pts for z, pts in F["neg"].items()}}}]
    notes = [
        "Low-rise procedure of Chapter 30 Part 1: enclosed, partially enclosed or partially open buildings with h ≤ 60 ft. p = qh Kd [(GCp) − (GCpi)] (Eq. 30.3-1); Kd is applied in the pressure equation, not in qh.",
        "Each component is designed for the largest positive and largest negative pressure. Positive pairs the positive GCp with negative internal pressure; negative pairs the negative GCp with positive internal pressure.",
        f"Design pressures are not less than {P_MIN:g} psf acting in either direction (30.2.2). ASD values are 0.6 times the strength values, including the minimum.",
        "Effective wind area is span times effective width, with the width not less than one third of the span (26.2). For fasteners use the area tributary to one fastener.",
        "h is the mean roof height, except the eave height for θ ≤ 10°. Enter it accordingly.",
        "GCp varies with the logarithm of effective wind area between the breakpoints listed and is constant outside them.",
    ]
    if theta <= 10.0:
        notes.append("Wall GCp values are reduced by 10% because the roof slope is 10° or less (Fig. 30.3-1 note 5).")
    if parapet and fig == "2A":
        notes.append("Perimeter parapet of 3 ft or more with θ ≤ 7°: zone 3 suction is taken as zone 2, and positive values in zones 2 and 3 are taken from wall zones 4 and 5 (Fig. 30.3-2A note 5).")
    if not F["verified"]:
        notes.append(f"UNVERIFIED TABLE: the GCp breakpoints for {F['label']} follow the ASCE 7-22 zone set (zones 1, 2, 3), which differs from ASCE 7-16 (1, 2e, 2n, 2r, 3e, 3r). "
                     "They were taken from secondary sources and have not been checked against the printed figure. Check them before using these roof pressures.")
        notes.append("The roof zone plan for this slope range is schematic (edge, ridge and corner strips of width a). Take the exact zone extents from the figure.")
    notes.append("Not covered: roof overhangs (30.7), parapets (30.6), rooftop equipment and solar panels (Chapter 29, 30.9 on), hip, monoslope, stepped, multispan and sawtooth roofs, buildings over 60 ft (30.4), open buildings (30.5), and tornado loads (Chapter 32).")

    worst = min((c["p_neg"] for c in comps), default=0.0)
    return {
        "ok": True, "name": str(model.get("name") or "Wind C&C"), "V": V, "exposure": exp, "Kzt": Kzt, "Kd": Kd, "Ke": Ke, "Kh": Kh,
        "qh": qh, "qhKd": qh * Kd, "GCpi": gcpi, "p_int": qh * Kd * gcpi, "enclosure": encl, "h": h, "B": B, "L": L, "least": least,
        "roof": roof, "roof_angle": theta, "figure": fig, "figure_label": F["label"], "figure_verified": F["verified"], "parapet": parapet,
        "a": a, "edge_06h": 0.6 * h, "corner_02h": 0.2 * h, "p_min": P_MIN, "asd_factor": ASD,
        "components": comps, "zone_table": table, "sample_areas": SAMPLE_AREAS, "curves": curves, "worst_suction": worst,
        "checks": [], "limits": [], "steps": st.list(), "notes": notes,
    }
