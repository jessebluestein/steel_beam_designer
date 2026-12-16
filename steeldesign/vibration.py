"""Floor vibration due to walking, AISC Design Guide 11 (2nd Ed., 2016), Chapter 4.

A rectangular bay: composite beams (joists) spanning Lj at spacing S, framing into
composite girders spanning Lg. Peak acceleration from walking (DG11 Eq. 4-1):

    ap/g = Po·exp(−0.35 fn) / (β·W)  ≤  ao/g

with the combined mode natural frequency fn = 0.18·√(g / (Δj + Δg)) (Eq. 3-4) and the
effective panel weight W from the beam and girder panel modes (Eqs. 4-2 to 4-5).

Composite moments of inertia use full composite action with the dynamic concrete modulus
1.35·Ec and an effective slab width min(0.4·L, spacing) (DG11 Section 3.2).

model = {
  "beam": "W18x35", "Lj": 30, "S": 10,                 # ft
  "girder": "W24x55", "Lg": 30,                         # ft (girder: null for beams on walls)
  "slab": {"tc": 6.25, "hr": 3, "deck": "perpendicular", "fc": 3, "wc": 110, "deck_psf": 2},
  "sdl": 4, "live": 11,                                  # psf actually present (not design values)
  "beta": 0.03, "ao": 0.5,                               # damping ratio, tolerance limit (%g)
  "Cj": 2.0, "Cg": 1.6, "floor_width": 90, "floor_length": 90,   # ft, extent for panel widths
}
Units inside: kip, inch; frequencies in Hz.
"""
from __future__ import annotations

import math

from . import shapes as shapedb
from .common import E, DesignError, num, check, summarize, Steps

G_IN = 386.1          # in/s²
P0 = 0.065            # kip (65 lb), DG11 Table 4-1
OCCUPANCY = {
    "office": {"ao": 0.5, "beta": 0.03, "label": "Office / residence / quiet space"},
    "mall": {"ao": 1.5, "beta": 0.02, "label": "Shopping mall"},
    "footbridge_in": {"ao": 1.5, "beta": 0.01, "label": "Indoor footbridge"},
    "footbridge_out": {"ao": 5.0, "beta": 0.01, "label": "Outdoor footbridge"},
}


def composite_I(s, b, tc, hr, n):
    """Transformed moment of inertia (in^4) of a W-shape with a slab of width b (in) above
    the deck (thickness tc − hr), modular ratio n. Returns (Itr, ybar from top of slab)."""
    tconc = tc - hr
    Ac = b * tconc / n
    yc = tconc / 2
    As, d = s["A"], s["d"]
    ys = tc + d / 2
    ybar = (Ac * yc + As * ys) / (Ac + As)
    Itr = (b / n) * tconc ** 3 / 12 + Ac * (ybar - yc) ** 2 + s["Ix"] + As * (ys - ybar) ** 2
    return Itr, ybar


def analyze(model: dict) -> dict:
    steps = Steps()
    m = model or {}
    sl = m.get("slab") or {}
    bj = shapedb.get(m.get("beam") or "W18x35")
    if bj["family"] != "W":
        raise DesignError("Beams must be W-shapes.")
    Lj = num(m.get("Lj"), "Beam span", 5, 80, default=30)
    S = num(m.get("S"), "Beam spacing", 2, 30, default=10)
    has_g = m.get("girder") not in (None, "", "none")
    tc = num(sl.get("tc"), "Slab thickness", 2.5, 14, default=6.25)
    deck = sl.get("deck") or "perpendicular"
    hr = 0.0 if deck == "none" else num(sl.get("hr"), "Rib height", 0, 6, default=3)
    fc = num(sl.get("fc"), "f'c", 2.5, 10, default=3)
    wc = num(sl.get("wc"), "Concrete weight", 90, 155, default=110)
    wr_ratio = num(sl.get("rib_fill"), "Rib fill ratio", 0, 1, default=0.5)
    deck_psf = num(sl.get("deck_psf"), "Deck weight", 0, 10, default=2) if deck != "none" else 0
    sdl = num(m.get("sdl"), "Superimposed dead load", 0, 200, default=4)
    live = num(m.get("live"), "Live load present", 0, 100, default=11)
    occ = OCCUPANCY.get(m.get("occupancy") or "office", OCCUPANCY["office"])
    beta = num(m.get("beta"), "Damping ratio", 0.005, 0.1, default=occ["beta"])
    ao = num(m.get("ao"), "Tolerance limit ao/g", 0.1, 10, default=occ["ao"])
    Cj = num(m.get("Cj"), "Cj", 1.0, 2.0, default=2.0)
    Cg = num(m.get("Cg"), "Cg", 1.6, 1.8, default=1.6)   # 1.6 beams to girder web, 1.8 joist seats
    fw = num(m.get("floor_width"), "Floor width (across beams)", 5, 1000, default=3 * Lj)
    fl = num(m.get("floor_length"), "Floor length (along beams)", 5, 1000, default=3 * Lj)

    Ec = wc ** 1.5 * math.sqrt(fc)
    n = E / (1.35 * Ec)
    slab_psf = wc * (tc - hr + hr * wr_ratio) / 12 + deck_psf
    w_psf = slab_psf + sdl + live
    steps.head("Slab and loads")
    steps.add("Ec = wc^1.5·√f'c", Ec, "ksi")
    steps.add("n = Es / (1.35·Ec)", n, "", ref="DG11 3.2")
    steps.add("Slab + deck", slab_psf, "psf")
    steps.add("Weight supported w = slab + SDL + live present", w_psf, "psf", ref="DG11 3.2")

    # ---- beam panel mode
    b_j = min(0.4 * Lj, S) * 12
    Ij, _ = composite_I(bj, b_j, tc, hr, n)
    wj = (w_psf * S + bj["W"]) / 1000                       # klf
    dj = 5 * (wj / 12) * (Lj * 12) ** 4 / (384 * E * Ij)
    fj = 0.18 * math.sqrt(G_IN / dj)
    de = tc - hr / 2 if deck == "perpendicular" else tc - hr + hr * wr_ratio
    Ds = 12 * de ** 3 / (12 * n)                            # in^4/ft
    Dj = Ij / S                                             # in^4/ft
    Bj = min(Cj * (Ds / Dj) ** 0.25 * Lj, 2 / 3 * fw)
    Wj = 1.5 * wj * Bj / S * Lj if m.get("continuous_beams") else wj * Bj / S * Lj   # kip (×1.5 if continuous)
    steps.head("Beam panel mode")
    steps.add("Effective width min(0.4Lj, S)", b_j, "in")
    steps.add("Ij (transformed)", Ij, "in⁴")
    steps.add("Δj = 5wL⁴/(384EIj)", dj, "in")
    steps.add("fj = 0.18√(g/Δj)", fj, "Hz", ref="DG11 Eq. 3-3")
    steps.add("Ds = de³/(12n), de = " + f"{de:.2f} in", Ds, "in⁴/ft")
    steps.add("Dj = Ij / S", Dj, "in⁴/ft")
    steps.add("Bj = Cj(Ds/Dj)^¼·Lj ≤ ⅔ floor width", Bj, "ft", ref="DG11 Eq. 4-3a")
    steps.add("Wj = (wj/S)·Bj·Lj", Wj, "kip", ref="DG11 Eq. 4-2")

    if has_g:
        bg_s = shapedb.get(m.get("girder"))
        if bg_s["family"] != "W":
            raise DesignError("Girders must be W-shapes.")
        Lg = num(m.get("Lg"), "Girder span", 5, 80, default=30)
        b_g = min(0.4 * Lg, Lj) * 12
        Ig, _ = composite_I(bg_s, b_g, tc, hr, n)
        # girder line load from the beams framing in (uniform equivalent)
        wg = wj * Lj / S + bg_s["W"] / 1000                  # klf
        dg = 5 * (wg / 12) * (Lg * 12) ** 4 / (384 * E * Ig)
        if Lg < Bj:
            dg *= max(0.5, Lg / Bj)                          # DG11 Eq. 4-5 reduction
        fg = 0.18 * math.sqrt(G_IN / dg)
        Dg = Ig / Lj
        Bg = min(Cg * (Dj / Dg) ** 0.25 * Lg, 2 / 3 * fl)
        Wg = wg / Lj * Bg * Lg
        fn = 0.18 * math.sqrt(G_IN / (dj + dg))
        W = dj / (dj + dg) * Wj + dg / (dj + dg) * Wg
        steps.head("Girder panel mode")
        steps.add("Ig (transformed)", Ig, "in⁴")
        steps.add("Δg", dg, "in")
        steps.add("fg", fg, "Hz")
        steps.add("Bg = Cg(Dj/Dg)^¼·Lg ≤ ⅔ floor length", Bg, "ft", ref="DG11 Eq. 4-3b")
        steps.add("Wg", Wg, "kip")
        steps.head("Combined mode")
        steps.add("fn = 0.18√(g/(Δj + Δg))", fn, "Hz", ref="DG11 Eq. 3-4")
        steps.add("W = Δj/(Δj+Δg)·Wj + Δg/(Δj+Δg)·Wg", W, "kip", ref="DG11 Eq. 4-4")
        girder = {"name": bg_s["shape"], "I": Ig, "defl": dg, "f": fg, "B": Bg, "W": Wg, "L": Lg}
    else:
        fn, W, girder = fj, Wj, None
        steps.head("Combined mode (beams on rigid supports)")
        steps.add("fn = fj", fn, "Hz")
        steps.add("W = Wj", W, "kip")

    ap = P0 * math.exp(-0.35 * fn) / (beta * W) * 100        # %g
    steps.add("ap/g = Po·exp(−0.35fn)/(βW)", ap, "%g", ref="DG11 Eq. 4-1",
              expr=f"Po = 65 lb, β = {beta:g}")
    checks = [check(f"Walking acceleration (ao/g = {ao:g} %)", ap, ao, ref="DG11 Eq. 4-1", unit="%g")]
    checks.append({"name": "Natural frequency ≥ 3 Hz", "demand": round(fn, 3), "capacity": 3.0, "unit": "Hz",
                   "dcr": None, "ok": fn >= 3.0, "ref": "DG11 4.1", "note": "", "kind": "min"})
    sm = summarize(checks)
    notes = [
        f"Occupancy: {occ['label']}; damping β = {beta:g}; tolerance {ao:g} %g.",
        "Weights are the loads actually present in service (DG11 suggests about 11 psf live for offices, "
        "4 psf for ceiling and mechanical).",
        "Full composite action with 1.35·Ec, even for partially composite beams (DG11 3.2).",
        "Concrete in deck ribs is ignored in the transformed sections." if deck == "perpendicular"
        else "Deck parallel: rib concrete is ignored in the transformed sections (conservative).",
    ]
    if fn > 9:
        notes.append("fn > 9 Hz: a high-frequency floor; DG11 Section 4.3 (stiffness criterion) may govern instead.")
    if Bj >= 2 / 3 * fw - 1e-9:
        notes.append("Beam panel width limited to 2/3 of the floor width.")
    # frequency vs acceleration curve for the chart
    curve = [{"f": f / 4, "ap": P0 * math.exp(-0.35 * f / 4) / (beta * W) * 100} for f in range(8, 61)]
    return {
        "ok": sm["ok"], "max_dcr": sm["max_dcr"], "governing": sm["governing"], "checks": checks,
        "steps": steps.list(), "notes": notes, "fn": fn, "W": W, "ap": ap, "ao": ao, "beta": beta,
        "beam": {"name": bj["shape"], "I": Ij, "defl": dj, "f": fj, "B": Bj, "W": Wj, "L": Lj},
        "girder": girder, "w_psf": w_psf, "curve": curve,
    }
