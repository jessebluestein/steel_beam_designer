"""Steel angle lintel over a masonry opening: single-angle flexure (AISC 360-22 F10)
about the horizontal geometric axis, shear (G3), deflection (TMS 402 limit L/600 ≤ 0.3 in)
and bearing length. Simple span; loads are factored with ASCE 7-22 basic combinations.

Orientation: one leg vertical (the "vertical leg"), the other horizontal at the bottom
carrying the masonry, so under gravity the toe of the vertical leg is in compression.

model = {
  "angle": "L6x4x5/16", "grade": "A36", "vertical": "long" | "short",
  "opening": 6.0,            # clear opening (ft)
  "bearing": 4.0,            # bearing length each end (in); span = opening + bearing
  "wall_psf": 40,            # wall weight carried by this angle (psf of wall face)
  "wall_height": 8,          # height of masonry above the lintel (ft)
  "arching": true,           # use a 45° triangle when the masonry above is tall enough
  "dead_plf": 0, "live_plf": 0,   # other uniform loads on the lintel (plf)
  "braced": true,            # continuous lateral-torsional restraint from the masonry
  "seat": 3.5                # masonry bearing width the horizontal leg must provide (in)
}
"""
from __future__ import annotations

import math

from . import materials, shapes
from .common import E, DesignError, num, check, limit, summarize, Steps


def f10_flexure(s, Fy, vertical="long", braced=True, Lb=0.0, Cb=1.0, steps=None):
    """Nominal flexural strength (kip-in) of a single angle bent about the horizontal
    geometric axis with the toe of the vertical leg in compression. Returns dict."""
    long_leg, short_leg = max(s["d"], s["b"]), min(s["d"], s["b"])
    t = s["t"]
    if vertical == "long":
        I, ybar, bv = s["Ix"], s["y"], long_leg       # Ix, y: long leg vertical (AISC convention)
    else:
        I, ybar, bv = s["Iy"], s["x"], short_leg
    S_toe = I / (bv - ybar)                           # to the toe of the vertical leg (compression)
    S_heel = I / ybar
    equal = abs(long_leg - short_leg) < 1e-6
    out = {"S_toe": S_toe, "S_heel": S_heel, "modes": []}
    # (1) yielding, F10-1, My about the geometric axis (0.8 factor when unrestrained, F10.2(b))
    k = 1.0 if braced else 0.8
    My = k * Fy * min(S_toe, S_heel)
    out["modes"].append(("yielding", 1.5 * My, "F10-1"))
    # (2) lateral-torsional buckling
    if not braced:
        if not equal:
            raise DesignError("Unbraced unequal-leg angles bend about the principal axes (F10-4); "
                              "provide continuous restraint or choose an equal-leg angle.")
        b = long_leg
        if Lb <= 0:
            raise DesignError("Give the unbraced length for an unbraced angle.")
        # toe in compression: Eq. F10-5a
        Mcr = 0.58 * E * b ** 4 * t * Cb / Lb ** 2 * (math.sqrt(1 + 0.88 * (Lb * t / b ** 2) ** 2) - 1)
        if My / Mcr <= 1.0:
            Mn = min((1.92 - 1.17 * math.sqrt(My / Mcr)) * My, 1.5 * My)       # F10-2
            eq = "F10-2"
        else:
            Mn = (0.92 - 0.17 * Mcr / My) * Mcr                                  # F10-3
            eq = "F10-3"
        out["Mcr"] = Mcr
        out["modes"].append(("lateral-torsional buckling", Mn, eq))
    # (3) leg local buckling, toe of the vertical leg in compression
    lam = bv / t
    lp = 0.54 * math.sqrt(E / Fy)
    lr = 0.91 * math.sqrt(E / Fy)
    Sc = k * S_toe
    if lam > lp:
        if lam <= lr:
            Mn = Fy * Sc * (2.43 - 1.72 * lam * math.sqrt(Fy / E))                 # F10-6
            eq = "F10-6"
        else:
            Mn = 0.71 * E / lam ** 2 * Sc                                           # F10-7, F10-8
            eq = "F10-7"
        out["modes"].append(("leg local buckling", Mn, eq))
    out["lam"], out["lp"], out["lr"] = lam, lp, lr
    gov = min(out["modes"], key=lambda m: m[1])
    out.update(Mn=gov[1], limit_state=gov[0], eq=gov[2], phiMn=0.9 * gov[1], I=I, My=My, bv=bv)
    return out


def analyze(model: dict) -> dict:
    m = model or {}
    steps = Steps()
    s = shapes.get(m.get("angle") or "L6x4x5/16")
    if s["family"] != "L":
        raise DesignError("Choose a single angle (L).")
    mat = materials.resolve(m.get("grade") or "A36", "L")
    Fy = mat["Fy"]
    vertical = m.get("vertical") or "long"
    opening = num(m.get("opening"), "Opening", 1, 30, default=6)
    brg = num(m.get("bearing"), "Bearing length", 2, 24, default=4)
    L_ft = opening + brg / 12                         # centre of bearing to centre of bearing
    L = L_ft * 12
    wall_psf = num(m.get("wall_psf"), "Wall weight", 0, 200, default=40)
    h_wall = num(m.get("wall_height"), "Masonry height above", 0, 100, default=8)
    arching = bool(m.get("arching", True))
    d_plf = num(m.get("dead_plf"), "Other dead load", 0, 5000, default=0)
    l_plf = num(m.get("live_plf"), "Other live load", 0, 5000, default=0)
    braced = bool(m.get("braced", True))
    Lb = L if not braced else 0.0

    steps.head("Loads")
    steps.add("Span L = opening + bearing", L_ft, "ft")
    tri_h = L_ft / 2                                  # 45° triangle height
    use_tri = arching and h_wall >= tri_h + 8 / 12      # triangle plus ~8 in of masonry above its apex
    if use_tri:
        w0 = wall_psf * tri_h / 1000                  # klf at midspan (peak)
        W_wall = w0 * L_ft / 2
        M_wall = w0 * L_ft ** 2 / 12                  # kip-ft
        D_wall_coef = W_wall * L ** 3 / (60 * E)      # deflection numerator: Δ = W L³/(60EI)
        steps.add("Masonry arching: 45° triangle, height L/2", tri_h, "ft", ref="BIA TN 31B")
        steps.add("Peak wall load at midspan", w0 * 1000, "plf")
    else:
        w0 = wall_psf * h_wall / 1000
        W_wall = w0 * L_ft
        M_wall = w0 * L_ft ** 2 / 8
        D_wall_coef = 5 * W_wall * L ** 3 / (384 * E)
        steps.add("Full-height masonry (uniform)", w0 * 1000, "plf",
                  expr="no arching" if not arching else "too little masonry above for arching")
    sw = s["W"] / 1000
    wD = d_plf / 1000 + sw
    wL = l_plf / 1000
    M_D = M_wall + wD * L_ft ** 2 / 8
    M_L = wL * L_ft ** 2 / 8
    V_D = W_wall / 2 + wD * L_ft / 2
    V_L = wL * L_ft / 2
    Mu = max(1.2 * M_D + 1.6 * M_L, 1.4 * M_D)
    Vu = max(1.2 * V_D + 1.6 * V_L, 1.4 * V_D)
    gov = "1.4D" if 1.4 * M_D >= 1.2 * M_D + 1.6 * M_L else "1.2D + 1.6L"
    steps.add("M_D, M_L", f"{M_D:.2f}, {M_L:.2f}", "kip-ft")
    steps.add(f"Mu ({gov})", Mu, "kip-ft", ref="ASCE 7-22 2.3.1")
    steps.add("Vu", Vu, "kip")

    fl = f10_flexure(s, Fy, vertical, braced, Lb, 1.14 if not braced else 1.0)
    steps.head("Flexure (F10)")
    steps.add("Vertical leg b/t", fl["lam"], "", expr=f"λp = {fl['lp']:.1f}, λr = {fl['lr']:.1f}")
    steps.add("S to toe / heel", f"{fl['S_toe']:.2f} / {fl['S_heel']:.2f}", "in³")
    for name, Mn, eq in fl["modes"]:
        steps.add(f"Mn, {name}", Mn / 12, "kip-ft", ref=f"Eq. {eq}")
    steps.add("φMn = 0.90·Mn", fl["phiMn"] / 12, "kip-ft", expr=fl["limit_state"])
    checks = [check(f"Flexure ({fl['limit_state']})", Mu, fl["phiMn"] / 12, ref=f"AISC 360-22 Eq. {fl['eq']}",
                    unit="kip-ft")]
    # shear in the vertical leg, G3: Vn = 0.6 Fy b t Cv2 (Cv2 = 1 for rolled angles in practice)
    bv = fl["bv"]
    phiVn = 0.9 * 0.6 * Fy * bv * s["t"]
    steps.add("φVn = 0.9·0.6Fy·b·t (vertical leg)", phiVn, "kip", ref="G3")
    checks.append(check("Shear (vertical leg)", Vu, phiVn, ref="AISC 360-22 G3", unit="kip"))
    # deflection under service D + L
    I = fl["I"]
    d_tot = D_wall_coef / I + 5 * (wD + wL) / 12 * L ** 4 / (384 * E * I)
    lim = min(L / 600, 0.3)
    steps.head("Deflection")
    steps.add("I (geometric axis)", I, "in⁴")
    steps.add("Δ (D + L)", d_tot, "in")
    checks.append(check("Deflection (L/600 ≤ 0.3 in)", d_tot, lim, ref="TMS 402 5.2.1.4", unit="in"))
    checks.append(limit("Bearing length each end", brg, 4.0, ref="TMS 402 5.2.1.3 (4 in min.)", unit="in"))
    seat = num(m.get("seat"), "Masonry seat width needed", 0, 12, default=3.5)
    horiz = min(s["d"], s["b"]) if vertical == "long" else max(s["d"], s["b"])
    checks.append(limit("Horizontal leg supports the masonry", horiz, seat, ref="Practice (wythe bearing)", unit="in"))
    sm = summarize(checks)
    R = (W_wall / 2 + (wD + wL) * L_ft / 2)
    notes = [
        "Bending about the horizontal geometric axis; toe of the vertical leg in compression.",
        "Braced: the masonry provides continuous lateral-torsional restraint (F10.2 does not apply)." if braced
        else "Unbraced over the full span (equal-leg angle, Eq. F10-5a with Cb = 1.14).",
        "Torsion from masonry bearing eccentric to the shear center is not checked; keep the brick on the horizontal leg near the heel.",
        "Arching (45° triangle) assumes enough masonry above the opening and no concentrated loads within the triangle." if use_tri
        else "Loads taken as the full masonry height above the lintel.",
    ]
    return {"ok": sm["ok"], "max_dcr": sm["max_dcr"], "governing": sm["governing"], "checks": checks,
            "steps": steps.list(), "notes": notes, "arching": use_tri, "L": L_ft, "Mu": Mu, "Vu": Vu,
            "phiMn": fl["phiMn"] / 12, "defl": d_tot, "lim": lim, "R_service": R,
            "angle": {"name": s["shape"], "grade": mat["grade"], "long": max(s["d"], s["b"]),
                      "short": min(s["d"], s["b"]), "t": s["t"], "vertical": vertical},
            "wall": {"psf": wall_psf, "h": h_wall, "tri_h": tri_h}}


def design(model: dict, count=6):
    """Lightest single angles that work, with either leg vertical."""
    out = []
    for s in sorted(shapes.all_shapes(("L",)), key=lambda s: s["W"]):
        for vert in ("long", "short"):
            if vert == "short" and abs(s["d"] - s["b"]) < 1e-6:
                continue
            try:
                r = analyze(dict(model, angle=s["shape"], vertical=vert))
            except DesignError:
                continue
            if r["ok"]:
                out.append({"angle": s["shape"], "vertical": vert, "W": s["W"], "max_dcr": round(r["max_dcr"], 3),
                            "governing": r["governing"]})
        if len(out) >= count:
            break
    return out[:count]
